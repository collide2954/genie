use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::thread;

use iced::futures::channel::mpsc::{self, UnboundedSender};
use iced::futures::{SinkExt, StreamExt};
use iced::{Element, Task};

use crate::genome::{self, Genome};
use crate::kept::{self, Wanted};
use crate::location::Location;
use crate::menu::{self, Section};
use crate::prepare::{self, Check};
use crate::reference::Reference;
use crate::settings::size_text;
use crate::track::{self, Source, Track, Typed};

use super::{Download, Genie, Message, Offline};

impl Genie {
    pub(super) fn current_genome(&self) -> Option<Genome> {
        let session = self.session.as_ref()?;
        genome::find(session.reference.genome.as_deref()?)
    }

    pub(super) fn offline(&mut self, offline: Offline) -> Task<Message> {
        match offline {
            Offline::Start => return self.start_download(),
            Offline::Progress(done, size) => {
                if let Some(download) = &mut self.download {
                    (download.done, download.size) = (done, size);
                }
            }
            Offline::Done(result) => {
                let Some(Download { label, many, .. }) = self.download.take() else {
                    return Task::none();
                };
                let are = if many { "are" } else { "is" };
                return match result {
                    Ok(()) => self.inform(format!("{label} {are} now available offline.")),
                    Err(error) if error == genome::STOPPED => self.inform(error),
                    Err(error) => {
                        self.warn(format!("The download of {label} failed. {error}"));
                        Task::none()
                    }
                };
            }
            Offline::Stop => {
                self.close_menus();
                if let Some(download) = &self.download {
                    download.stop.store(true, Ordering::Relaxed);
                }
            }
            Offline::Remove => {
                self.close_menus();
                let (Some(genome), Some(cache)) = (self.current_genome(), self.cache.clone())
                else {
                    return Task::none();
                };
                let folder = genome.folder(&cache);
                if !self.reads(&folder) {
                    return self.remove_copy(&genome, &folder);
                }
                let id = genome.id.clone();
                return Task::perform(
                    async move { genome::online(&genome, &folder).map(Arc::new) },
                    move |result| Message::Offline(Offline::Online(id.clone(), result)),
                );
            }
            Offline::Online(id, result) => return self.online(&id, result),
            Offline::Ask(ids) => return self.measure_tracks(&ids),
            Offline::Measured(result) => {
                self.busy = self.busy.saturating_sub(1);
                self.offer(result);
            }
            Offline::Keep(wanted) => return self.keep(wanted),
            Offline::Kept(source) => self.reread(&source),
            Offline::Leave(id) => return self.leave(id),
            Offline::Left(id, result) => return self.left(id, &result),
            Offline::Clear => {
                self.close_menus();
                let Some(cache) = self.cache.clone() else {
                    return Task::none();
                };
                let used = self.in_use();
                let clear = async move { kept::clear(&cache, &used) };
                return Task::perform(clear, |freed| Message::Offline(Offline::Cleared(freed)));
            }
            Offline::Cleared(freed) => {
                let size = size_text(freed);
                return self.inform(format!("Removed {size} of copies of closed tracks."));
            }
        }
        Task::none()
    }

    /// The open tracks from the web that have no copy.
    fn web_tracks(&self) -> Vec<u64> {
        let tracks = self.session.iter().flat_map(|session| &session.tracks);
        let web = tracks.filter(|track| kept::can_keep(&track.source));
        web.map(|track| track.id).collect()
    }

    fn measure_tracks(&mut self, ids: &[u64]) -> Task<Message> {
        self.close_menus();
        let tracks = self.session.iter().flat_map(|session| &session.tracks);
        let wanted: Vec<_> = tracks
            .filter(|track| ids.contains(&track.id) && kept::can_keep(&track.source))
            .map(|track| {
                let declared = track.declared.as_ref();
                let typed = declared.and_then(|declared| Typed::of(&declared.kind));
                let index = declared.and_then(|declared| declared.index.clone());
                (Arc::clone(&track.source), typed, index)
            })
            .collect();
        if wanted.is_empty() || self.cache.is_none() {
            return Task::none();
        }
        self.busy += 1;
        let measure = async move {
            let sizes = wanted
                .iter()
                .map(|(source, typed, index)| kept::measure(source, *typed, index.as_ref()));
            sizes.collect()
        };
        Task::perform(measure, |result| {
            Message::Offline(Offline::Measured(result))
        })
    }

    /// Tells the size of the copies, with a button that downloads them.
    fn offer(&mut self, result: Result<Vec<Wanted>, String>) {
        let wanted = match result {
            Ok(wanted) => wanted,
            Err(error) => {
                self.warn(format!("genie cannot find the size of the tracks. {error}"));
                return;
            }
        };
        let size = size_text(wanted.iter().map(|wanted| wanted.size).sum());
        let (label, many) = self.label(&wanted);
        let have = if many { "have" } else { "has" };
        let download = Message::Offline(Offline::Keep(wanted));
        let action = Some(("Download".to_owned(), download));
        self.show_with(format!("{label} {have} {size}."), false, action);
    }

    /// The name of a track, or the number of tracks. The second value is true for more than one.
    fn label(&self, wanted: &[Wanted]) -> (String, bool) {
        let [only] = wanted else {
            return (format!("{} tracks", wanted.len()), true);
        };
        let tracks = self.session.iter().flat_map(|session| &session.tracks);
        let track = tracks
            .into_iter()
            .find(|track| track.source.location == only.location);
        let name = track.map_or_else(|| only.location.name(), |track| track.name.clone());
        (name, false)
    }

    fn keep(&mut self, wanted: Vec<Wanted>) -> Task<Message> {
        self.notice = None;
        let Some(cache) = self.cache.clone().filter(|_| self.download.is_none()) else {
            return self.inform("genie is already downloading.".to_owned());
        };
        let (label, many) = self.label(&wanted);
        let stop = Arc::new(AtomicBool::new(false));
        let size = wanted.iter().map(|wanted| wanted.size).sum();
        self.download = Some(Download {
            label,
            many,
            done: 0,
            size,
            stop: Arc::clone(&stop),
        });
        in_background(move |sender| {
            let mut before = 0;
            for wanted in &wanted {
                let mut progress = |done| {
                    let _ = sender.unbounded_send(Offline::Progress(before + done, size));
                };
                let source = kept::keep(wanted, &cache, &stop, &mut progress)?;
                let _ = sender.unbounded_send(Offline::Kept(Arc::new(source)));
                before += wanted.size;
            }
            Ok(())
        })
    }

    /// An open track reads its file from another place. Its data are the same, so they stay.
    fn reread(&mut self, source: &Arc<Source>) {
        let tracks = self
            .session
            .iter_mut()
            .flat_map(|session| &mut session.tracks);
        for track in tracks.filter(|track| track.source == *source) {
            track.source = Arc::clone(source);
        }
    }

    fn leave(&mut self, id: u64) -> Task<Message> {
        self.close_menus();
        let tracks = self.session.iter().flat_map(|session| &session.tracks);
        let Some(track) = tracks.into_iter().find(|track| track.id == id) else {
            return Task::none();
        };
        let location = track.source.location.clone();
        let declared = track.declared.clone();
        let typed = declared
            .as_ref()
            .and_then(|declared| Typed::of(&declared.kind));
        let index = declared.and_then(|declared| declared.index);
        let cache = self.cache.clone();
        self.busy += 1;
        let open = async move {
            let source = match typed {
                Some(typed) => track::open_typed(location, typed, index.as_ref(), None),
                None => match prepare::check(&location, cache.as_deref())? {
                    Check::Ready => track::open(location),
                    Check::Prepared(prepared) => track::open_with(location, Some(prepared)),
                    Check::Needs(_) => Err("The file has no index on the web.".to_owned()),
                },
            };
            source.map(Arc::new)
        };
        Task::perform(open, move |result| {
            Message::Offline(Offline::Left(id, result))
        })
    }

    fn left(&mut self, id: u64, result: &Result<Arc<Source>, String>) -> Task<Message> {
        self.busy = self.busy.saturating_sub(1);
        let tracks = self.session.iter().flat_map(|session| &session.tracks);
        let track = tracks.into_iter().find(|track| track.id == id);
        let (Some(name), Some(cache)) = (track.map(|track| track.name.clone()), &self.cache) else {
            return Task::none();
        };
        let source = match result {
            Ok(source) => source,
            Err(error) => {
                self.warn(format!(
                    "genie cannot read {name} from the web, so it keeps the offline copy. {error}"
                ));
                return Task::none();
            }
        };
        let removed = kept::remove(cache, &source.location);
        self.reread(source);
        match removed {
            Ok(()) => self.inform(format!("Removed the offline copy of {name}.")),
            Err(error) => {
                self.warn(format!("The offline copy could not be removed. {error}"));
                Task::none()
            }
        }
    }

    fn reads(&self, folder: &Path) -> bool {
        let copy = Location::File(folder.join(genome::SEQUENCE));
        self.session
            .as_ref()
            .is_some_and(|session| session.reference.location == copy)
    }

    fn online(&mut self, id: &str, result: Result<Arc<Reference>, String>) -> Task<Message> {
        let (Some(genome), Some(cache)) = (genome::find(id), self.cache.clone()) else {
            return Task::none();
        };
        let reference = match result {
            Ok(reference) => reference,
            Err(error) => {
                self.warn(format!(
                    "genie cannot read {} from UCSC, so it keeps the offline copy. {error}",
                    genome.label
                ));
                return Task::none();
            }
        };
        let folder = genome.folder(&cache);
        let mut again = None;
        if self.reads(&folder)
            && let Some(session) = &mut self.session
        {
            if session.reference.assembly == reference.assembly {
                session.reference = reference;
            } else {
                again = self.saved();
            }
        }
        let removed = self.remove_copy(&genome, &folder);
        match again {
            Some(saved) => Task::batch([removed, self.restore(saved)]),
            None => removed,
        }
    }

    fn remove_copy(&mut self, genome: &Genome, folder: &Path) -> Task<Message> {
        match genome::remove(folder) {
            Ok(()) => self.inform(format!("Removed the offline copy of {}.", genome.label)),
            Err(error) => {
                self.warn(format!("The offline copy could not be removed. {error}"));
                Task::none()
            }
        }
    }

    fn start_download(&mut self) -> Task<Message> {
        self.close_menus();
        let (Some(genome), Some(cache)) = (self.current_genome(), self.cache.clone()) else {
            return Task::none();
        };
        if self.download.is_some() {
            return Task::none();
        }
        let folder = genome.folder(&cache);
        let stop = Arc::new(AtomicBool::new(false));
        self.download = Some(Download {
            label: genome.label.clone(),
            many: false,
            done: 0,
            size: 0,
            stop: Arc::clone(&stop),
        });
        in_background(move |sender| {
            genome::download(&genome, &folder, &stop, |done, size| {
                let _ = sender.unbounded_send(Offline::Progress(done, size));
            })
        })
    }

    pub(super) fn download_text(&self) -> Option<String> {
        let download = self.download.as_ref()?;
        let (label, percent) = (&download.label, download.percent());
        Some(format!("Downloading {label}… {percent} %"))
    }

    pub(super) fn offline_items(&self) -> Vec<Element<'_, Message>> {
        let Some(cache) = &self.cache else {
            return Vec::new();
        };
        let item = |label: String, offline: Offline, enabled: bool| {
            menu::item(label, Message::Offline(offline), false, enabled)
        };
        if let Some(download) = &self.download {
            let text = format!("Downloading… {} %", download.percent());
            return vec![
                item(text, Offline::Stop, false),
                item("Stop download".to_owned(), Offline::Stop, true),
            ];
        }
        let mut items = Vec::new();
        if let Some(genome) = self.current_genome() {
            items.push(if genome::offline(&genome.folder(cache)) {
                item("Remove offline copy".to_owned(), Offline::Remove, true)
            } else {
                let text = format!("Use offline ({} MB)", genome.megabytes);
                item(text, Offline::Start, true)
            });
        }
        let web = self.web_tracks();
        if !web.is_empty() {
            let text = match web.len() {
                1 => "Use 1 track offline…".to_owned(),
                count => format!("Use {count} tracks offline…"),
            };
            items.push(item(text, Offline::Ask(web), true));
        }
        let unused = kept::unused(cache, &self.in_use());
        if unused > 0 {
            let text = format!("Remove copies ({})", size_text(unused));
            items.push(item(text, Offline::Clear, true));
        }
        items
    }
}

/// The item of a track menu for the copy of a track from the web.
pub(super) fn section(track: &Track) -> Option<Section> {
    let (label, offline) = if kept::is_copy(&track.source) {
        ("Remove offline copy", Offline::Leave(track.id))
    } else if kept::can_keep(&track.source) {
        ("Use offline…", Offline::Ask(vec![track.id]))
    } else {
        return None;
    };
    let item = (label.to_owned(), Message::Offline(offline));
    Some(Section::new("File", vec![item]))
}

/// Runs a download in a thread, which sends what it does. The last event has the result.
fn in_background(
    work: impl FnOnce(&UnboundedSender<Offline>) -> Result<(), String> + Send + 'static,
) -> Task<Message> {
    let events = iced::stream::channel(16, async move |mut output| {
        let (sender, mut receiver) = mpsc::unbounded();
        thread::spawn(move || {
            let result = work(&sender);
            let _ = sender.unbounded_send(Offline::Done(result));
        });
        while let Some(event) = receiver.next().await {
            let _ = output.send(event).await;
        }
    });
    Task::run(events, Message::Offline)
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;
    use std::sync::Arc;
    use std::sync::atomic::AtomicBool;

    use iced_test::simulator;

    use super::{Message, Offline, kept};
    use crate::app::Genie;
    use crate::location::Location;
    use crate::scratch::Scratch;
    use crate::server::{Server, serve};
    use crate::track;

    const GENES: &str = "chr1\t100\t200\tone\nchr1\t300\t400\ttwo\n";

    fn cache(scratch: &Scratch) -> PathBuf {
        scratch.file("marker", "").parent().unwrap().join("cache")
    }

    fn at(server: &Server, path: &str) -> Location {
        Location::parse(&server.url(path)).unwrap()
    }

    /// A session with two web tracks and one track of this computer.
    fn genie(scratch: &Scratch) -> (Genie, Server) {
        let server = serve(vec![
            ("/genes.bed".to_owned(), GENES.as_bytes().to_vec()),
            ("/more.bed".to_owned(), GENES.as_bytes().to_vec()),
        ]);
        let mut genie = Genie {
            cache: Some(cache(scratch)),
            ..Genie::default()
        };
        let reference = scratch.reference(&[("chr1", &"A".repeat(1_000))]);
        let _ = genie.update(Message::Opened(Ok(reference)));
        let _ = genie.update(Message::Resized(1_000.0));
        let own = scratch.file("own.bed", GENES).into();
        for location in [at(&server, "/genes.bed"), at(&server, "/more.bed"), own] {
            let source = track::open(location).unwrap();
            let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
        }
        (genie, server)
    }

    fn shows(genie: &Genie, text: &str) -> bool {
        simulator(genie.view()).find(text).is_ok()
    }

    fn click(genie: &mut Genie, text: &str) -> Vec<Message> {
        let mut ui = simulator(genie.view());
        ui.click(text).unwrap();
        let sent: Vec<Message> = ui.into_messages().collect();
        for message in &sent {
            let _ = genie.update(message.clone());
        }
        sent
    }

    fn ids(genie: &Genie) -> Vec<u64> {
        let tracks = &genie.session.as_ref().unwrap().tracks;
        tracks.iter().map(|track| track.id).collect()
    }

    /// The work that genie does in the background after a click on Use offline.
    fn measure(genie: &mut Genie, wanted: &[u64]) -> Vec<kept::Wanted> {
        let tracks = &genie.session.as_ref().unwrap().tracks;
        let tracks = tracks.iter().filter(|track| wanted.contains(&track.id));
        let sizes = tracks.map(|track| kept::measure(&track.source, None, None));
        let sizes: Vec<kept::Wanted> = sizes.collect::<Result<_, _>>().unwrap();
        let _ = genie.update(Message::Offline(Offline::Measured(Ok(sizes.clone()))));
        sizes
    }

    fn keep(genie: &mut Genie, wanted: &[kept::Wanted]) {
        let cache = genie.cache.clone().unwrap();
        for wanted in wanted {
            let stop = AtomicBool::new(false);
            let source = kept::keep(wanted, &cache, &stop, &mut |_| {}).unwrap();
            let _ = genie.update(Message::Offline(Offline::Kept(Arc::new(source))));
        }
        let _ = genie.update(Message::Offline(Offline::Done(Ok(()))));
    }

    #[test]
    fn all_web_tracks_go_offline_from_the_genome_menu() {
        let scratch = Scratch::new("offline-tracks");
        let (mut genie, _server) = genie(&scratch);
        let tracks = ids(&genie);
        let _ = genie.update(Message::GenomeMenu);
        let sent = click(&mut genie, "Use 2 tracks offline…");
        let web = tracks[..2].to_vec();
        assert_eq!(sent, [Message::Offline(Offline::Ask(web.clone()))]);
        let wanted = measure(&mut genie, &web);
        assert!(shows(&genie, "2 tracks have 1 KB."));
        let sent = click(&mut genie, "Download");
        assert_eq!(sent, [Message::Offline(Offline::Keep(wanted.clone()))]);
        let _ = genie.update(Message::Offline(Offline::Progress(23, 92)));
        assert!(shows(&genie, "Downloading 2 tracks… 25 %"));
        let _ = genie.update(Message::GenomeMenu);
        assert!(shows(&genie, "Stop download"));
        assert!(!shows(&genie, "Use 2 tracks offline…"));
        let _ = genie.update(Message::MenuDismissed);
        keep(&mut genie, &wanted);
        assert!(shows(&genie, "2 tracks are now available offline."));
        let session = genie.session.as_ref().unwrap();
        let copies: Vec<bool> = session
            .tracks
            .iter()
            .map(|track| kept::is_copy(&track.source))
            .collect();
        assert_eq!(copies, [true, true, false]);
        let _ = genie.update(Message::GenomeMenu);
        assert!(!shows(&genie, "Use 1 track offline…"));
        assert!(genie.offline_items().is_empty());
    }

    #[test]
    fn a_track_goes_offline_and_back_from_its_menu() {
        let scratch = Scratch::new("offline-track");
        let (mut genie, server) = genie(&scratch);
        let id = ids(&genie)[0];
        let point = iced::Point::new(100.0, 100.0);
        let _ = genie.update(Message::TrackMenu(id, point));
        let sent = click(&mut genie, "Use offline…");
        assert_eq!(sent, [Message::Offline(Offline::Ask(vec![id]))]);
        let wanted = measure(&mut genie, &[id]);
        assert!(shows(&genie, "genes.bed has 1 KB."));
        let _ = genie.update(Message::Offline(Offline::Keep(wanted.clone())));
        keep(&mut genie, &wanted);
        assert!(shows(&genie, "genes.bed is now available offline."));
        let _ = genie.update(Message::TrackMenu(id, point));
        let sent = click(&mut genie, "Remove offline copy");
        assert_eq!(sent, [Message::Offline(Offline::Leave(id))]);
        let away = Err("The server is away.".to_owned());
        let _ = genie.update(Message::Offline(Offline::Left(id, away)));
        let text = "genie cannot read genes.bed from the web, so it keeps the offline copy. \
                    The server is away.";
        assert!(shows(&genie, text));
        let location = at(&server, "/genes.bed");
        let copy = |genie: &Genie| kept::find(genie.cache.as_deref(), &location).is_some();
        assert!(copy(&genie));
        let source = Arc::new(track::open(location.clone()).unwrap());
        let _ = genie.update(Message::Offline(Offline::Left(id, Ok(source))));
        assert!(shows(&genie, "Removed the offline copy of genes.bed."));
        assert!(!copy(&genie));
        let tracks = &genie.session.as_ref().unwrap().tracks;
        assert!(tracks[0].source.data().is_remote());
    }

    #[test]
    fn copies_of_closed_tracks_go_away_together() {
        let scratch = Scratch::new("offline-closed");
        let (mut genie, server) = genie(&scratch);
        let web = ids(&genie)[..2].to_vec();
        let wanted = measure(&mut genie, &web);
        keep(&mut genie, &wanted);
        let _ = genie.update(Message::GenomeMenu);
        assert!(!shows(&genie, "Remove copies (1 KB)"));
        let _ = genie.update(Message::MenuDismissed);
        let _ = genie.update(Message::TrackChanged(web[1], track::Change::Remove));
        let _ = genie.update(Message::GenomeMenu);
        let sent = click(&mut genie, "Remove copies (1 KB)");
        assert_eq!(sent, [Message::Offline(Offline::Clear)]);
        let freed = kept::clear(genie.cache.as_deref().unwrap(), &genie.in_use());
        let _ = genie.update(Message::Offline(Offline::Cleared(freed)));
        assert!(shows(&genie, "Removed 1 KB of copies of closed tracks."));
        let cache = genie.cache.as_deref();
        assert!(kept::find(cache, &at(&server, "/genes.bed")).is_some());
        assert_eq!(kept::find(cache, &at(&server, "/more.bed")), None);
    }

    #[test]
    fn tracks_whose_size_is_not_known_say_so() {
        let scratch = Scratch::new("offline-size");
        let (mut genie, _server) = genie(&scratch);
        let error = Err("The server is away.".to_owned());
        let _ = genie.update(Message::Offline(Offline::Measured(error)));
        let text = "genie cannot find the size of the tracks. The server is away.";
        assert!(shows(&genie, text));
        assert!(!shows(&genie, "Download"));
    }
}
