//! What the profiles do in genie. The settings window shows the changes of a profile before
//! somebody uses it. One Undo takes its settings back and closes the tracks that came with it.

use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::thread;
use std::time::Duration;

use iced::Task;

use crate::location::Location;
use crate::paths::{self, file_name};
use crate::profile::{Profile, Profiles, Wanted, tracks_text};
use crate::settings::profiles::Page;
use crate::settings::window::Note;
use crate::settings::{self, Settings};
use crate::track::{self, Change, Source};
use crate::{kept, timer};

use super::{Genie, Message, Popup};

/// The most tracks of a profile that open at one time.
const AT_ONCE: usize = 8;
/// How long the line with the tracks of the profile in use shows after a genome opens.
const OFFER: Duration = Duration::from_secs(15);

type Opened = (Wanted, Result<Arc<Source>, String>);

#[derive(Debug, Clone, PartialEq)]
pub enum Profiling {
    /// Opens the settings window at the profiles, with the details of one of them.
    Open(Option<String>),
    /// Shows the details of a profile in the settings window, or hides them again.
    Show(String),
    /// Goes on without a profile.
    Skip,
    /// Uses the settings of a profile, and with `true` its tracks for the open genome too.
    Use(String, bool),
    /// Adds the tracks of a profile for the open genome.
    Add(String),
    Opened(Vec<Opened>),
    Undo(Box<Before>),
    /// Goes to a gene of a profile.
    Gene(String),
    /// The typed name of a new profile.
    Name(String),
    /// Saves the settings and the web tracks in use as a profile.
    Save,
    Export(String),
    ExportPicked(String, Option<PathBuf>),
    Delete(String),
    /// Brings back an own profile that somebody deleted or replaced.
    Keep(Box<Profile>),
}

/// What Undo brings back after somebody used a profile.
#[derive(Debug, Clone, PartialEq)]
pub struct Before {
    settings: Settings,
    used: Option<String>,
    /// The places of the tracks that came with the profile.
    tracks: Vec<Location>,
}

/// Opens tracks at the same time, a part of them after another. They keep their order.
fn open(tracks: &[Wanted], cache: Option<&Path>) -> Vec<Opened> {
    let open = |track: &Wanted| {
        let location = track.location.clone();
        let source = match track.typed() {
            Some((typed, index)) => kept::open_typed(location, typed, index.as_ref(), cache),
            None => kept::open(location, cache),
        };
        source.map(Arc::new)
    };
    let mut opened = Vec::with_capacity(tracks.len());
    for part in tracks.chunks(AT_ONCE) {
        thread::scope(|scope| {
            let work: Vec<_> = part
                .iter()
                .map(|track| (track, scope.spawn(move || open(track))))
                .collect();
            for (track, work) in work {
                let source = work
                    .join()
                    .unwrap_or_else(|_| Err(format!("genie cannot open {}.", track.name())));
                opened.push((track.clone(), source));
            }
        });
    }
    opened
}

impl Genie {
    pub(super) fn profiling(&mut self, profiling: Profiling) -> Task<Message> {
        match profiling {
            Profiling::Open(name) => return self.open_profiles(name),
            Profiling::Show(name) => {
                self.preferences.note = None;
                let shown = &mut self.setups.shown;
                *shown = (shown.as_ref() != Some(&name)).then_some(name);
            }
            Profiling::Skip => {
                self.setups.answered = true;
                return self.store_setups();
            }
            Profiling::Use(name, tracks) => return self.use_profile(&name, tracks),
            Profiling::Add(name) => {
                self.close_menus();
                self.notice = None;
                let tracks = self.missing(&name);
                return self.open_tracks(tracks);
            }
            Profiling::Opened(opened) => return self.tracks_opened(opened),
            Profiling::Undo(before) => return self.undo_profile(*before),
            Profiling::Gene(name) => {
                self.close_menus();
                return self.show_locus(name);
            }
            Profiling::Name(name) => self.setups.name = name,
            Profiling::Save => return self.save_setup(),
            Profiling::Export(name) => {
                let Some(profile) = self.setups.find(&name) else {
                    return Task::none();
                };
                return Task::perform(save_as(profile.file_name()), move |path| {
                    Message::Profile(Profiling::ExportPicked(name.clone(), path))
                });
            }
            Profiling::ExportPicked(name, path) => {
                if let Some(path) = path {
                    self.export_profile(&name, &path);
                }
            }
            Profiling::Delete(name) => self.delete_profile(&name),
            Profiling::Keep(profile) => {
                let name = profile.name.clone();
                if self.keep_profile(*profile) {
                    self.preferences.note = None;
                    self.setups.shown = Some(name);
                }
            }
        }
        Task::none()
    }

    /// What the settings window shows about the profiles.
    pub(super) fn setups_page(&self) -> Page<'_> {
        let shown = self.setups.shown.as_deref();
        let shown = shown.and_then(|name| self.setups.find(name));
        let tracks = shown.filter(|_| self.session.is_some());
        let tracks = tracks.map(|profile| profile.tracks(self.genome_id()));
        let tracks = tracks.unwrap_or_default().into_iter().map(|track| {
            let is_there = self.has_track(&track.location);
            (track.name(), is_there)
        });
        Page {
            setups: &self.setups,
            settings: &self.settings,
            shown,
            genome: self.session.as_ref().map(|session| {
                let genome = self.current_genome();
                genome.map_or_else(|| session.reference.name.clone(), |genome| genome.label)
            }),
            tracks: tracks.collect(),
        }
    }

    fn open_profiles(&mut self, name: Option<String>) -> Task<Message> {
        let open = if self.popup == Some(Popup::Settings) {
            Task::none()
        } else {
            self.toggle_settings()
        };
        self.preferences.show_profiles();
        if name.is_some() {
            self.setups.shown = name;
        }
        open
    }

    fn genome_id(&self) -> Option<&str> {
        let session = self.session.as_ref()?;
        session.reference.genome.as_deref()
    }

    /// Whether a track is open, or opens now.
    fn has_track(&self, location: &Location) -> bool {
        let tracks = self.session.iter().flat_map(|session| &session.tracks);
        let mut places = tracks.map(|track| &track.source.location);
        self.setups.opening.contains(location) || places.any(|place| place == location)
    }

    /// The tracks of a profile for the open genome that are not open.
    pub(super) fn missing(&self, name: &str) -> Vec<Wanted> {
        let profile = self.setups.find(name).filter(|_| self.session.is_some());
        let tracks = profile.map(|profile| profile.tracks(self.genome_id()));
        let mut tracks = tracks.unwrap_or_default();
        tracks.retain(|track| !self.has_track(&track.location));
        tracks
    }

    fn use_profile(&mut self, name: &str, with_tracks: bool) -> Task<Message> {
        let Some(profile) = self.setups.find(name).cloned() else {
            return Task::none();
        };
        let tracks = if with_tracks {
            self.missing(name)
        } else {
            Vec::new()
        };
        let before = Before {
            settings: self.settings.clone(),
            used: self.setups.used.replace(profile.name.clone()),
            tracks: tracks.iter().map(|track| track.location.clone()).collect(),
        };
        self.setups.answered = true;
        let change = self.change_settings(|settings| profile.apply(settings));
        self.preferences.note = Some(Note {
            text: format!("The profile {} is in use now.", profile.name),
            undo: Some(Message::Profile(Profiling::Undo(Box::new(before)))),
        });
        Task::batch([change, self.store_setups(), self.open_tracks(tracks)])
    }

    fn undo_profile(&mut self, before: Before) -> Task<Message> {
        self.preferences.note = None;
        self.setups.used = before.used;
        let is_new = |location: &Location| before.tracks.contains(location);
        self.setups.opening.retain(|location| !is_new(location));
        let tracks = self.session.iter().flat_map(|session| &session.tracks);
        let added: Vec<u64> = tracks
            .filter(|track| is_new(&track.source.location))
            .map(|track| track.id)
            .collect();
        let mut tasks = vec![
            self.change_settings(|settings| *settings = before.settings),
            self.store_setups(),
        ];
        for id in added {
            tasks.push(self.change_track(id, Change::Remove));
        }
        Task::batch(tasks)
    }

    /// Adds the tracks that genie makes, and opens the ones from the web.
    fn open_tracks(&mut self, tracks: Vec<Wanted>) -> Task<Message> {
        let is_made = |track: &Wanted| track.made().is_some();
        let (made, web): (Vec<Wanted>, Vec<Wanted>) = tracks.into_iter().partition(is_made);
        let mut tasks: Vec<Task<Message>> = made.iter().map(|track| self.make(track)).collect();
        if !web.is_empty() {
            let places = web.iter().map(|track| track.location.clone());
            self.setups.opening.extend(places);
            self.busy += 1;
            let cache = self.cache.clone();
            let open = async move { open(&web, cache.as_deref()) };
            tasks.push(Task::perform(open, |opened| {
                Message::Profile(Profiling::Opened(opened))
            }));
        }
        Task::batch(tasks)
    }

    fn make(&mut self, wanted: &Wanted) -> Task<Message> {
        let (Some(made), Some(session)) = (wanted.made(), &self.session) else {
            return Task::none();
        };
        let source = Arc::new(track::make(made, Arc::clone(&session.reference)));
        self.add_looking(&source, Some(wanted))
    }

    /// Adds the tracks that opened. A track that nobody waits for now stays away, for example
    /// after Undo or after another genome opened.
    fn tracks_opened(&mut self, opened: Vec<Opened>) -> Task<Message> {
        self.busy = self.busy.saturating_sub(1);
        let (mut tasks, mut errors) = (Vec::new(), Vec::new());
        for (track, source) in opened {
            let opening = &mut self.setups.opening;
            let Some(at) = opening.iter().position(|place| *place == track.location) else {
                continue;
            };
            opening.remove(at);
            match source {
                Ok(source) => tasks.push(self.add_looking(&source, Some(&track))),
                Err(error) => errors.push(error),
            }
        }
        match errors.as_slice() {
            [] => {}
            [error] => self.fail(error.clone()),
            [error, ..] => {
                let count = tracks_text(errors.len());
                self.fail(format!("genie cannot open {count}. {error}"));
            }
        }
        Task::batch(tasks)
    }

    /// Shows a line with the tracks that the profile in use has for a new genome. Nothing comes
    /// from the web before a click.
    pub(super) fn offer_tracks(&mut self) -> Task<Message> {
        if !self.setups.offers || self.busy > 0 || self.restoring.is_some() {
            return Task::none();
        }
        self.setups.offers = false;
        let name = self.setups.in_use().map(|profile| profile.name.clone());
        let Some(name) = name.filter(|_| self.notice.is_none()) else {
            return Task::none();
        };
        let count = self.missing(&name).len();
        if count == 0 {
            return Task::none();
        }
        let text = format!("{name} has {} for this genome.", tracks_text(count));
        let add = Message::Profile(Profiling::Add(name));
        let id = self.show_with(text, true, Some(("Add".to_owned(), add)));
        Task::perform(timer::sleep(OFFER), move |()| Message::NoticeExpired(id))
    }

    /// The open tracks that others can open too, and the number of the other tracks. The genes of
    /// the genome come with the genome, so they do not count.
    fn shared_tracks(&self) -> (Vec<Wanted>, usize) {
        let Some(session) = &self.session else {
            return (Vec::new(), 0);
        };
        let genes = self
            .current_genome()
            .zip(self.cache.as_deref())
            .map(|(genome, cache)| Location::File(genome.genes_in(&genome.folder(cache))));
        let (mut tracks, mut others) = (Vec::new(), 0);
        for track in &session.tracks {
            if Some(&track.source.location) == genes.as_ref() {
                continue;
            }
            let mut saved = self.saved_track(&session.tracks, track);
            saved.name = Some(track.name.clone());
            match Wanted::of(self.genome_id(), &saved) {
                Some(track) => tracks.push(track),
                None => others += 1,
            }
        }
        (tracks, others)
    }

    fn save_setup(&mut self) -> Task<Message> {
        if !Profiles::takes(&self.setups.name) {
            return Task::none();
        }
        let (tracks, others) = self.shared_tracks();
        let mut profile = Profile::of(&self.setups.name, &self.settings, tracks);
        let old = self.setups.find(&profile.name).cloned();
        if let Some(old) = &old {
            profile.about.clone_from(&old.about);
            profile.genes.clone_from(&old.genes);
        }
        let name = profile.name.clone();
        if !self.keep_profile(profile) {
            return Task::none();
        }
        let left = match others {
            0 => String::new(),
            1 => " It leaves out 1 track that others cannot open.".to_owned(),
            _ => format!(" It leaves out {others} tracks that others cannot open."),
        };
        self.preferences.note = Some(Note {
            text: format!("Saved the profile {name}.{left}"),
            undo: old.map(|old| Message::Profile(Profiling::Keep(Box::new(old)))),
        });
        self.setups.name.clear();
        self.setups.shown = Some(name.clone());
        // The settings are already those of the new profile.
        self.setups.used = Some(name);
        self.setups.answered = true;
        self.store_setups()
    }

    /// Keeps an own profile in its file. Returns false, and tells why, when this fails.
    fn keep_profile(&mut self, profile: Profile) -> bool {
        let name = profile.name.clone();
        let kept = self.setups.keep(profile, paths::config_dir().as_deref());
        if let Err(error) = &kept {
            self.tell(format!("genie cannot save the profile {name}. {error}"));
        }
        kept.is_ok()
    }

    fn delete_profile(&mut self, name: &str) {
        match self.setups.remove(name) {
            Err(error) => self.tell(format!("genie cannot delete the profile {name}. {error}")),
            Ok(None) => {}
            Ok(Some(profile)) => {
                self.preferences.note = Some(Note {
                    text: format!("Deleted the profile {}.", profile.name),
                    undo: Some(Message::Profile(Profiling::Keep(Box::new(profile)))),
                });
            }
        }
    }

    fn export_profile(&mut self, name: &str, path: &Path) {
        let Some(profile) = self.setups.find(name) else {
            return;
        };
        let (name, file) = (profile.name.clone(), file_name(path));
        let text = match paths::replace(path, &profile.text()) {
            Ok(()) => format!("Saved the profile {name} in {file}."),
            Err(error) => format!("genie cannot save {file}. {error}"),
        };
        self.tell(text);
    }

    /// Adds the profile of a file to the own ones. Its settings wait for a click on Use.
    pub(super) fn import_profile(&mut self, file: &str, text: &str) {
        let mut profile = match Profile::parse(text) {
            Ok(profile) => profile,
            Err(error) => return self.tell(format!("genie cannot use {file}. {error}")),
        };
        profile.name = self.setups.free_name(&profile.name);
        let name = profile.name.clone();
        self.preferences.show_profiles();
        if self.keep_profile(profile) {
            self.tell(format!("Added the profile {name} from {file}."));
            self.setups.shown = Some(name);
        }
    }

    /// Shows a line at the bottom of the settings window.
    fn tell(&mut self, text: String) {
        self.preferences.note = Some(Note { text, undo: None });
    }

    /// Saves the name of the profile in use in the settings file.
    fn store_setups(&self) -> Task<Message> {
        let Some(folder) = paths::config_dir() else {
            return Task::none();
        };
        let section = self.setups.section();
        Task::future(async move {
            if let Err(error) = settings::store(&folder, section) {
                log::warn!("genie cannot save the profile in use. {error}");
            }
        })
        .discard()
    }
}

async fn save_as(name: String) -> Option<PathBuf> {
    rfd::AsyncFileDialog::new()
        .set_title("Export a profile")
        .set_file_name(name)
        .add_filter("Profiles", &["ini"])
        .save_file()
        .await
        .map(|file| file.path().to_owned())
}

#[cfg(test)]
mod tests {
    use std::fs;
    use std::path::PathBuf;
    use std::sync::Arc;

    use genie_formats::fai::FaiRecord;
    use genie_formats::features::Kind;
    use genie_formats::tabix::Index;
    use iced_test::simulator;

    use super::{Opened, Profiling};
    use crate::app::{Genie, Message, Popup, Preferring};
    use crate::location::Location;
    use crate::profile::is_profile;
    use crate::reference::Reference;
    use crate::scratch::Scratch;
    use crate::settings::starts::TrackKind;
    use crate::track::{FeatureFile, Format, Source};

    const NAME: &str = "Epigenetics";

    fn shows(genie: &Genie, text: &str) -> bool {
        simulator(genie.view()).find(text).is_ok()
    }

    fn click(genie: &mut Genie, words: &str) {
        let mut ui = simulator(genie.view());
        ui.click(words).unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        for message in messages {
            let _ = genie.update(message);
        }
    }

    fn ask(genie: &mut Genie, profiling: Profiling) {
        let _ = genie.update(Message::Profile(profiling));
    }

    fn open(genie: &mut Genie, genome: &str) {
        let record = FaiRecord {
            name: "chr1".to_owned(),
            length: 1_000,
            offset: 6,
            line_bases: 60,
            line_width: 61,
        };
        let mut reference = Reference::fasta(PathBuf::from("ref.fa"), vec![record]).unwrap();
        reference.genome = Some(genome.to_owned());
        let _ = genie.update(Message::Opened(Ok(Arc::new(reference))));
    }

    /// A genie with a human genome.
    fn human() -> Genie {
        let mut genie = Genie::default();
        open(&mut genie, "hg38");
        genie
    }

    fn source(location: Location) -> Arc<Source> {
        Arc::new(Source {
            name: location.name(),
            location,
            data: None,
            format: Format::Features(FeatureFile::Indexed {
                kind: Kind::Bed,
                index: Index::default(),
            }),
        })
    }

    fn names(genie: &Genie) -> Vec<&str> {
        let tracks = genie.session.iter().flat_map(|session| &session.tracks);
        tracks.map(|track| track.name.as_str()).collect()
    }

    /// The tracks of a profile that come from the web, after they opened.
    fn arrived(genie: &Genie, name: &str) -> Vec<Opened> {
        let tracks = genie.setups.find(name).unwrap().tracks(Some("hg38"));
        let web = tracks.into_iter().filter(|track| track.made().is_none());
        web.map(|track| {
            let source = source(track.location.clone());
            (track, Ok(source))
        })
        .collect()
    }

    fn undo(genie: &mut Genie) {
        let note = genie.preferences.note.clone();
        let _ = genie.update(note.and_then(|note| note.undo).unwrap());
    }

    #[test]
    fn undo_takes_back_the_settings_and_tracks_of_a_profile() {
        let mut genie = human();
        let before = genie.settings.clone();
        ask(&mut genie, Profiling::Use(NAME.to_owned(), true));
        let group = genie.settings.starts.value(TrackKind::Reads, "group");
        assert_eq!(group, Some("phase"));
        assert_eq!(names(&genie), ["CpG islands"], "genie makes it at once");
        let web = arrived(&genie, NAME);
        ask(&mut genie, Profiling::Opened(web));
        let all = ["CpG islands", "GENCODE V48", "ENCODE cCREs"];
        assert_eq!(names(&genie), all);
        assert!(genie.setups.opening.is_empty() && genie.missing(NAME).is_empty());
        assert_eq!(genie.setups.used.as_deref(), Some(NAME));
        undo(&mut genie);
        assert_eq!(genie.settings, before);
        assert!(names(&genie).is_empty() && genie.setups.used.is_none());
        assert!(genie.setups.answered, "the start view does not ask again");
    }

    #[test]
    fn a_profile_without_tracks_opens_none() {
        let mut genie = human();
        ask(&mut genie, Profiling::Use(NAME.to_owned(), false));
        assert!(names(&genie).is_empty() && genie.setups.opening.is_empty());
        assert_eq!(genie.missing(NAME).len(), 3);
    }

    #[test]
    fn a_track_that_fails_leaves_the_others() {
        let mut genie = human();
        ask(&mut genie, Profiling::Add(NAME.to_owned()));
        let mut web = arrived(&genie, NAME);
        web[0].1 = Err("The server is away.".to_owned());
        ask(&mut genie, Profiling::Opened(web));
        assert_eq!(names(&genie), ["CpG islands", "ENCODE cCREs"]);
        assert!(shows(&genie, "The server is away."));
        assert_eq!(genie.missing(NAME).len(), 1, "a new try is possible");
    }

    #[test]
    fn tracks_that_nobody_waits_for_stay_away() {
        let mut genie = human();
        ask(&mut genie, Profiling::Use(NAME.to_owned(), true));
        let web = arrived(&genie, NAME);
        undo(&mut genie);
        ask(&mut genie, Profiling::Opened(web.clone()));
        assert_eq!(names(&genie).len(), 0);
        ask(&mut genie, Profiling::Add(NAME.to_owned()));
        open(&mut genie, "mm39");
        ask(&mut genie, Profiling::Opened(web));
        assert!(names(&genie).is_empty(), "they are of another genome");
    }

    /// The profile in use tells which tracks it has for a new genome, and a click adds them.
    #[test]
    fn nothing_comes_from_the_web_before_a_click() {
        let mut genie = Genie::default();
        genie.setups.used = Some(NAME.to_owned());
        open(&mut genie, "hg38");
        let text = "Epigenetics has 3 tracks for this genome.";
        assert!(shows(&genie, text));
        assert!(names(&genie).is_empty() && genie.setups.opening.is_empty());
        let action = genie.notice.as_ref().unwrap().action.clone();
        let _ = genie.update(action.unwrap().1);
        assert_eq!(genie.setups.opening.len(), 2);
        assert!(!shows(&genie, text));
        // Without a profile in use, the line stays away.
        let mut other = human();
        assert!(other.notice.is_none());
        let _ = other.update(Message::LocusEdited("chr1".to_owned()));
        assert!(other.notice.is_none());
    }

    #[test]
    fn the_start_view_offers_the_profiles_one_time() {
        let mut genie = Genie::default();
        assert!(shows(&genie, "Clinical genetics") && shows(&genie, "Microbial genomics"));
        click(&mut genie, "Cancer genomics");
        assert_eq!(genie.popup, Some(Popup::Settings));
        assert!(
            shows(&genie, "Use"),
            "it shows the changes before it uses them"
        );
        assert!(genie.setups.used.is_none());
        let _ = genie.update(Message::MenuDismissed);
        click(&mut genie, "Skip");
        assert!(!shows(&genie, "Clinical genetics"));
        assert!(genie.setups.used.is_none());
    }

    #[test]
    fn the_settings_window_shows_what_a_profile_changes() {
        let mut genie = human();
        let _ = genie.update(Message::ToggleSettings);
        click(&mut genie, "Profiles");
        assert!(!shows(&genie, "Groups (Reads)"));
        click(&mut genie, NAME);
        for text in ["Groups (Reads)", "None", "Phase", "CpG islands", "Export…"] {
            assert!(shows(&genie, text), "{text}");
        }
        assert!(!shows(&genie, "Delete") && !shows(&genie, "Reset this section"));
        click(&mut genie, "Use with 3 tracks");
        let web = arrived(&genie, NAME);
        ask(&mut genie, Profiling::Opened(web));
        assert!(shows(&genie, "In use") && shows(&genie, "Added"));
        assert!(
            !shows(&genie, "Groups (Reads)"),
            "nothing is left to change"
        );
        click(&mut genie, "Undo");
        assert!(shows(&genie, "Use with 3 tracks"));
        click(&mut genie, NAME);
        assert!(!shows(&genie, "Groups (Reads)"));
        // The other sections still open.
        click(&mut genie, "Web services");
        assert!(shows(&genie, "gnomAD") && !shows(&genie, NAME));
    }

    #[test]
    fn the_genes_of_the_profile_in_use_are_actions() {
        let words = |genie: &Genie| {
            let actions = genie.profile_actions();
            actions.into_iter().map(|action| action.label).collect()
        };
        let mut genie = human();
        let before: Vec<String> = words(&genie);
        assert!(before.contains(&"Profile Pharmacogenomics…".to_owned()));
        assert!(!before.contains(&"Go to CYP2D6".to_owned()));
        ask(
            &mut genie,
            Profiling::Use("Pharmacogenomics".to_owned(), false),
        );
        let after: Vec<String> = words(&genie);
        assert!(after.contains(&"Go to CYP2D6".to_owned()));
        ask(&mut genie, Profiling::Gene("chr1:101-200".to_owned()));
        assert!(genie.locus_error.is_none());
    }

    #[test]
    fn the_setup_in_use_becomes_a_profile() {
        let mut genie = human();
        let web = arrived(&genie, NAME).remove(0).1.unwrap();
        let own = source(PathBuf::from("/data/own.bed").into());
        for source in [web, own] {
            let _ = genie.update(Message::TrackOpened(Ok(source)));
        }
        assert!(genie.settings.set("Reads group", "strand"));
        ask(&mut genie, Profiling::Name(NAME.to_owned()));
        ask(&mut genie, Profiling::Save);
        assert!(genie.setups.own().is_empty(), "genie keeps its own names");
        ask(&mut genie, Profiling::Name("Setup of a lab".to_owned()));
        ask(&mut genie, Profiling::Save);
        let note = |genie: &Genie| genie.preferences.note.clone().unwrap().text;
        let text =
            "Saved the profile Setup of a lab. It leaves out 1 track that others cannot open.";
        assert_eq!(note(&genie), text);
        let profile = genie.setups.own()[0].clone();
        assert_eq!(profile.tracks(Some("hg38")).len(), 1);
        assert!(!profile.text().contains("/data"));
        assert_eq!(genie.setups.name, "");
        assert_eq!(genie.setups.used.as_deref(), Some("Setup of a lab"));

        // A profile with the same name takes its place, and Undo brings the old one back.
        assert!(genie.settings.set("Reads group", "phase"));
        ask(&mut genie, Profiling::Name("setup of a lab".to_owned()));
        ask(&mut genie, Profiling::Save);
        assert_eq!(genie.setups.own().len(), 1);
        assert_ne!(genie.setups.own()[0].text(), profile.text());
        undo(&mut genie);
        assert_eq!(genie.setups.own()[0].text(), profile.text());

        ask(&mut genie, Profiling::Delete(profile.name.clone()));
        assert_eq!(genie.setups.own().len(), 0);
        undo(&mut genie);
        assert_eq!(genie.setups.own()[0].text(), profile.text());
        ask(&mut genie, Profiling::Delete(profile.name));
    }

    #[test]
    fn a_profile_goes_to_a_file_and_comes_back() {
        let scratch = Scratch::new("shared-profile");
        let path = scratch.file("lab.ini", "");
        let mut genie = Genie::default();
        let picked = Profiling::ExportPicked(NAME.to_owned(), Some(path.clone()));
        ask(&mut genie, picked);
        assert!(is_profile(&fs::read_to_string(&path).unwrap()));
        let before = genie.settings.clone();
        let import = Preferring::ImportPicked(Some(path));
        let _ = genie.update(Message::Preferences(import));
        assert_eq!(genie.setups.own()[0].name, "Epigenetics 2");
        assert_eq!(genie.setups.shown.as_deref(), Some("Epigenetics 2"));
        assert_eq!(genie.settings, before, "its settings wait for a click");
        ask(&mut genie, Profiling::Delete("Epigenetics 2".to_owned()));
        genie.import_profile("bad.ini", "[profile]\nname =\n");
        let note = genie.preferences.note.clone().unwrap();
        assert!(note.text.contains("genie cannot use bad.ini."));
    }
}
