use std::sync::Arc;

use iced::widget::scrollable::{Direction, Scrollbar};
use iced::widget::{
    Column, center, column, container, opaque, operation, row, scrollable, space, text, text_input,
};
use iced::{Alignment, Element, Length, Padding, Task};

use crate::button::button;
use crate::genome;
use crate::hub::{self, Entry, Hub, Wanted};
use crate::icon::{self, Icon};
use crate::kept;
use crate::location::Location;
use crate::track::{Change, Declared, Source, Typed};
use crate::{font, style};

use super::{Genie, Message, Popup, Status};

pub(super) const SEARCH: &str = "hub-search";
const WIDTH: f32 = 560.0;
/// The most rows that the dialog shows at a time.
const ROWS: usize = 500;
const GENOMES: usize = 100;
const INDENT: f32 = 14.0;
const HEADING: f32 = 23.0;
const LINE: f32 = 23.0;
const DOUBLE: f32 = 38.0;

#[derive(Debug, Clone, PartialEq)]
pub enum Hubbing {
    Ask,
    Open(Location),
    Loaded(Location, bool, Result<Arc<Hub>, String>),
    Show(usize),
    Query(String),
    Toggle(usize),
    Genome(usize),
    Added(Location, Result<Arc<Source>, String>),
}

/// The hub that the dialog shows, and the words to find.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(super) struct View {
    hub: usize,
    query: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum State {
    Off,
    Opening,
    Added,
}

#[derive(Default)]
struct List<'a> {
    rows: Vec<Element<'a, Message>>,
    height: f32,
}

impl<'a> List<'a> {
    fn push(&mut self, row: impl Into<Element<'a, Message>>, height: f32) {
        self.rows.push(row.into());
        self.height += height;
    }
}

impl Genie {
    pub(super) fn hubbing(&mut self, hubbing: Hubbing) -> Task<Message> {
        match hubbing {
            Hubbing::Ask => self.ask_address(true),
            Hubbing::Open(location) => {
                self.close_menus();
                self.open_hub(location, true)
            }
            Hubbing::Loaded(location, show, result) => self.hub_loaded(&location, show, result),
            Hubbing::Show(index) => self.show_hub(index),
            Hubbing::Query(query) => {
                if let Some(view) = &mut self.hub_view {
                    view.query = query;
                }
                Task::none()
            }
            Hubbing::Toggle(index) => self.toggle_hub_track(index),
            Hubbing::Genome(index) => self.open_hub_genome(index),
            Hubbing::Added(data, result) => self.hub_track_added(&data, result),
        }
    }

    pub(super) fn open_hub(&mut self, location: Location, show: bool) -> Task<Message> {
        let reference = self.session.as_ref().map(|session| {
            let reference = &session.reference;
            (reference.genome.clone(), reference.location.clone())
        });
        if self.session.is_none() {
            self.status = Status::Opening(location.name());
        }
        self.busy += 1;
        let at = location.clone();
        Task::perform(
            async move {
                let wanted =
                    reference
                        .as_ref()
                        .map_or_else(Wanted::default, |(genome, location)| Wanted {
                            genome: genome.as_deref(),
                            reference: Some(location),
                        });
                hub::load(&at, wanted).map(Arc::new)
            },
            move |result| Message::Hub(Hubbing::Loaded(location.clone(), show, result)),
        )
    }

    fn hub_loaded(
        &mut self,
        location: &Location,
        show: bool,
        result: Result<Arc<Hub>, String>,
    ) -> Task<Message> {
        self.busy = self.busy.saturating_sub(1);
        let hub = match result {
            Ok(hub) => hub,
            Err(error) => {
                self.fail(error);
                return Task::none();
            }
        };
        if self.session.is_none() {
            self.status = Status::Idle;
        }
        self.known_hubs.add(hub.location.clone(), hub.short.clone());
        let known = self
            .hubs
            .iter()
            .position(|known| known.location == *location);
        let index = if let Some(index) = known {
            self.hubs[index] = hub;
            index
        } else {
            self.hubs.push(hub);
            self.hubs.len() - 1
        };
        let remember = self.remember_hubs();
        if self.assemblies.wanted.as_ref() == Some(location) {
            self.assemblies.wanted = None;
            let shown = self.show_hub(index);
            return Task::batch([shown, self.open_hub_genome(0), remember]);
        }
        if show {
            Task::batch([self.show_hub(index), remember])
        } else {
            remember
        }
    }

    fn show_hub(&mut self, index: usize) -> Task<Message> {
        if index >= self.hubs.len() {
            return Task::none();
        }
        self.close_menus();
        self.popup = Some(Popup::Hub);
        self.hub_view = Some(View {
            hub: index,
            query: String::new(),
        });
        operation::focus(SEARCH)
    }

    fn shown_hub(&self) -> Option<&Arc<Hub>> {
        self.hubs.get(self.hub_view.as_ref()?.hub)
    }

    fn toggle_hub_track(&mut self, index: usize) -> Task<Message> {
        let Some(entry) = self.shown_hub().and_then(|hub| hub.tracks.get(index)) else {
            return Task::none();
        };
        let (Some(data), Some(typed)) = (entry.data.clone(), entry.typed()) else {
            return Task::none();
        };
        let found = entry.index.clone();
        let Some(session) = &self.session else {
            return Task::none();
        };
        let open = session
            .tracks
            .iter()
            .find(|track| track.source.location == data)
            .map(|track| track.id);
        if let Some(id) = open {
            return self.change_track(id, Change::Remove);
        }
        if self.hub_adding.contains(&data) {
            return Task::none();
        }
        self.hub_adding.push(data.clone());
        self.busy += 1;
        let (at, cache) = (data.clone(), self.cache.clone());
        Task::perform(
            async move {
                let opened = kept::open_typed(at, typed, found.as_ref(), cache.as_deref());
                opened.map(Arc::new)
            },
            move |result| Message::Hub(Hubbing::Added(data.clone(), result)),
        )
    }

    fn hub_track_added(
        &mut self,
        data: &Location,
        result: Result<Arc<Source>, String>,
    ) -> Task<Message> {
        self.busy = self.busy.saturating_sub(1);
        self.hub_adding.retain(|known| known != data);
        let source = match result {
            Ok(source) => source,
            Err(error) => {
                self.fail(error);
                return Task::none();
            }
        };
        let entry = self
            .hubs
            .iter()
            .flat_map(|hub| &hub.tracks)
            .find(|entry| entry.data.as_ref() == Some(data))
            .cloned();
        let task = self.add_track(&source);
        if let (Some(entry), Some(session)) = (entry, &mut self.session)
            && let Some(track) = session
                .tracks
                .iter_mut()
                .find(|track| track.source == source)
        {
            track.name = entry.short;
            track.declared = Some(Declared {
                kind: entry.kind,
                index: entry.index,
            });
        }
        task
    }

    /// The type and index that the restored session gives for a track from a hub.
    pub(super) fn restored_type(&self, location: &Location) -> Option<(Typed, Option<Location>)> {
        let saved = self.restoring.as_ref()?;
        let track = saved
            .tracks
            .iter()
            .find(|track| track.location == *location)?;
        let declared = track.declared.as_ref()?;
        Some((Typed::of(&declared.kind)?, declared.index.clone()))
    }

    /// Opens a track of a restored session with the type and index that its hub gave.
    pub(super) fn open_restored(
        &mut self,
        location: Location,
        (typed, index): (Typed, Option<Location>),
    ) -> Task<Message> {
        self.busy += 1;
        let cache = self.cache.clone();
        Task::perform(
            async move {
                let opened = kept::open_typed(location, typed, index.as_ref(), cache.as_deref());
                opened.map(Arc::new)
            },
            Message::TrackOpened,
        )
    }

    fn open_hub_genome(&mut self, index: usize) -> Task<Message> {
        let Some(hub) = self.shown_hub() else {
            return Task::none();
        };
        let Some(chosen) = hub.genomes.get(index) else {
            return Task::none();
        };
        let (location, sequence) = (hub.location.clone(), chosen.sequence.clone());
        let sizes = chosen.sizes.clone();
        let known = genome::find(&chosen.name);
        let task = match (sequence, known) {
            (Some(sequence), _) => {
                self.close_menus();
                self.open_reference(sequence, sizes)
            }
            (None, Some(known)) => self.open_genome(&known.id),
            (None, None) => return Task::none(),
        };
        self.hubs_next = vec![(location, true)];
        task
    }

    /// Forgets the hubs of the last reference, and reads the hubs that wait for this one.
    pub(super) fn reopen_hubs(&mut self) -> Task<Message> {
        self.hubs.clear();
        self.hub_view = None;
        self.hub_adding.clear();
        let next = std::mem::take(&mut self.hubs_next);
        Task::batch(
            next.into_iter()
                .map(|(location, show)| self.open_hub(location, show)),
        )
    }

    fn hub_state(&self, data: &Location) -> State {
        let added = self.session.as_ref().is_some_and(|session| {
            session
                .tracks
                .iter()
                .any(|track| track.source.location == *data)
        });
        if added {
            State::Added
        } else if self.hub_adding.contains(data) {
            State::Opening
        } else {
            State::Off
        }
    }

    pub(super) fn hub_dialog(&self) -> Option<Element<'_, Message>> {
        if self.popup != Some(Popup::Hub) {
            return None;
        }
        let view = self.hub_view.as_ref()?;
        let hub = self.hubs.get(view.hub)?;
        let words: Vec<String> = view
            .query
            .split_whitespace()
            .map(str::to_lowercase)
            .collect();
        let close = button(icon::view(Icon::Close, 10.0))
            .width(20)
            .height(20)
            .padding(0)
            .style(style::ghost)
            .on_press(Message::MenuDismissed);
        let title = row![
            text(hub.short.clone()).font(font::UI_STRONG).size(13),
            space::horizontal(),
            close
        ]
        .align_y(Alignment::Center);
        let mut head = Column::new().spacing(2).push(title);
        if hub.long != hub.short {
            head = head.push(text(hub.long.clone()).size(11).style(style::muted));
        }
        let (about, placeholder, list, full) = if let Some(chosen) = hub.genome() {
            let mut about = format!("Tracks for {}", chosen.name);
            if !chosen.organism.is_empty() {
                about = format!("{about} ({})", chosen.organism);
            }
            let state = |data: &Location| self.hub_state(data);
            let list = track_list(hub, &words, &state);
            let full = track_list(hub, &[], &state).height;
            (Some(about), "Find a track", list, full)
        } else {
            let about = self
                .session
                .as_ref()
                .map(|session| format!("No tracks for {} in this hub", session.reference.label()));
            let (list, full) = (genome_list(hub, &words), genome_list(hub, &[]).height);
            (about, "Find a genome", list, full)
        };
        head = head.push(about.map(|about| text(about).size(11).style(style::muted)));
        let input = text_input(placeholder, &view.query)
            .id(SEARCH)
            .size(12)
            .padding([4, 8])
            .style(style::locus)
            .on_input(|query| Message::Hub(Hubbing::Query(query)));
        let most = (self.window.height - 260.0).clamp(160.0, 560.0);
        // The whole list sets the height, so the dialog keeps its size while somebody types.
        let height = full.clamp(LINE, most);
        let body = scrollable(Column::with_children(list.rows).spacing(1))
            .direction(Direction::Vertical(
                Scrollbar::new().width(6).scroller_width(6).margin(0),
            ))
            .style(style::scrollbar)
            .height(height);
        let card = container(column![head, input, body].spacing(8))
            .id("hub-dialog")
            .width(WIDTH)
            .padding(16)
            .style(style::menu);
        Some(center(opaque(card)).width(Length::Fill).into())
    }
}

fn track_list<'a>(hub: &Hub, words: &[String], state: &dyn Fn(&Location) -> State) -> List<'a> {
    let searching = !words.is_empty();
    let found: Vec<(usize, &Entry)> = hub
        .tracks
        .iter()
        .enumerate()
        .filter(|(_, entry)| !searching || (!entry.container && entry.matches(words)))
        .collect();
    let total = found.iter().filter(|(_, entry)| !entry.container).count();
    let mut list = List::default();
    for (index, entry) in found.into_iter().take(ROWS) {
        if entry.container {
            list.push(heading(entry), HEADING);
        } else {
            let state = entry.data.as_ref().map_or(State::Off, state);
            let (row, height) = track_row(index, entry, searching, state);
            list.push(row, height);
        }
    }
    if total > ROWS {
        list.push(note(format!("The first {ROWS} of {total} tracks")), LINE);
    } else if total == 0 && searching {
        list.push(note("No track has these words.".to_owned()), LINE);
    } else if total == 0 {
        list.push(note("No tracks for this genome".to_owned()), LINE);
    }
    list
}

/// A row of a list with words in place of a track or a genome.
fn note<'a>(words: String) -> Element<'a, Message> {
    container(text(words).size(11).style(style::muted))
        .padding([4, 8])
        .into()
}

fn heading<'a>(entry: &Entry) -> Element<'a, Message> {
    container(
        text(entry.short.clone())
            .size(11)
            .font(font::UI_STRONG)
            .style(style::muted)
            .wrapping(text::Wrapping::None),
    )
    .padding(Padding {
        top: 6.0,
        bottom: 2.0,
        left: 8.0 + entry.depth as f32 * INDENT,
        right: 8.0,
    })
    .clip(true)
    .into()
}

fn track_row<'a>(
    index: usize,
    entry: &Entry,
    searching: bool,
    state: State,
) -> (Element<'a, Message>, f32) {
    let depth = if searching { 0 } else { entry.depth };
    let (status, enabled) = match (&entry.data, entry.typed(), state) {
        (None, _, _) => ("This track has no file.".to_owned(), false),
        (_, None, _) if entry.kind.is_empty() => ("This track has no type.".to_owned(), false),
        (_, None, _) => (format!("genie cannot show {} tracks.", entry.kind), false),
        (_, _, State::Opening) => ("Opening…".to_owned(), false),
        (_, _, State::Added | State::Off) => (entry.kind.clone(), true),
    };
    let title = row![
        text(entry.short.clone())
            .size(12)
            .style(if enabled { text::default } else { style::muted })
            .wrapping(text::Wrapping::None),
        space::horizontal(),
        text(status)
            .size(11)
            .style(style::muted)
            .wrapping(text::Wrapping::None)
    ]
    .spacing(8)
    .align_y(Alignment::Center);
    let about = if searching {
        Some(match &entry.group {
            Some(group) => format!("{group} · {}", entry.long),
            None => entry.long.clone(),
        })
    } else {
        (entry.long != entry.short).then(|| entry.long.clone())
    };
    let height = if about.is_some() { DOUBLE } else { LINE };
    let lines = column![title].spacing(1).push(about.map(|about| {
        text(about)
            .size(11)
            .style(style::muted)
            .wrapping(text::Wrapping::None)
    }));
    let row = button(lines)
        .width(Length::Fill)
        .padding(Padding {
            top: 3.0,
            bottom: 3.0,
            left: 8.0 + depth as f32 * INDENT,
            right: 8.0,
        })
        .clip(true)
        .style(if state == State::Added {
            style::chosen
        } else {
            style::ghost
        })
        .on_press_maybe(enabled.then_some(Message::Hub(Hubbing::Toggle(index))));
    (row.into(), height)
}

fn genome_list<'a>(hub: &Hub, words: &[String]) -> List<'a> {
    let known = genome::all();
    let mut list = List::default();
    let found: Vec<(usize, &hub::Genome)> = hub
        .genomes
        .iter()
        .enumerate()
        .filter(|(_, genome)| {
            let words_of = format!("{} {} {}", genome.name, genome.organism, genome.description)
                .to_lowercase();
            words.iter().all(|word| words_of.contains(word.as_str()))
        })
        .collect();
    let total = found.len();
    for (index, genome) in found.into_iter().take(GENOMES) {
        let named = known.iter().find(|known| known.id == genome.name);
        let label = named.map_or_else(|| genome.name.clone(), |known| known.label.clone());
        let openable = genome.sequence.is_some() || named.is_some();
        let status = (!openable).then_some("genie cannot open this genome.");
        let about: Vec<&str> = [genome.organism.as_str(), genome.description.as_str()]
            .into_iter()
            .filter(|part| !part.is_empty())
            .collect();
        let title = row![
            text(label)
                .size(12)
                .style(if openable {
                    text::default
                } else {
                    style::muted
                })
                .wrapping(text::Wrapping::None),
            space::horizontal(),
        ]
        .push(status.map(|status| {
            text(status)
                .size(11)
                .style(style::muted)
                .wrapping(text::Wrapping::None)
        }))
        .spacing(8)
        .align_y(Alignment::Center);
        let height = if about.is_empty() { LINE } else { DOUBLE };
        let lines = column![title].spacing(1).push((!about.is_empty()).then(|| {
            text(about.join(" · "))
                .size(11)
                .style(style::muted)
                .wrapping(text::Wrapping::None)
        }));
        let row = button(lines)
            .width(Length::Fill)
            .padding([3, 8])
            .clip(true)
            .style(style::ghost)
            .on_press_maybe(openable.then_some(Message::Hub(Hubbing::Genome(index))));
        list.push(row, height);
    }
    if total > GENOMES {
        list.push(
            note(format!("The first {GENOMES} of {total} genomes")),
            LINE,
        );
    } else if total == 0 {
        list.push(note("No genome has these words.".to_owned()), LINE);
    }
    list
}

#[cfg(test)]
mod tests {
    use std::fs;
    use std::path::PathBuf;
    use std::sync::Arc;

    use genie_formats::fai::FaiRecord;
    use iced_test::{selector, simulator};

    use super::Hubbing;
    use crate::app::tests::is_opening;
    use crate::app::{Address, Genie, Message, Paletting};
    use crate::hub::{self, Wanted};
    use crate::location::Location;
    use crate::reference::Reference;
    use crate::scratch::Scratch;
    use crate::shortcuts::Command;
    use crate::track::{self, Typed};

    const HUB: &str = "hub mine\nshortLabel My hub\nlongLabel My long hub\n\
        genomesFile genomes.txt\nemail a@b.c\n";
    const TRACK_DB: &str = "track genes\ntype bigGenePred\nbigDataUrl data/genes\n\
        shortLabel Genes\nlongLabel Genes of the test\n\n\
        track wave\ntype bigWig\nbigDataUrl wave.bw\nshortLabel Wave\n\n\
        track contacts\ntype hic\nbigDataUrl contacts.hic\nshortLabel Contacts\n\n\
        track pairs\ntype longTabix\nbigDataUrl pairs.bed.gz\nshortLabel Pairs\n";

    fn fixture(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../genie-formats/tests/data")
            .join(name)
    }

    fn local_hub(scratch: &Scratch) -> Location {
        let file = scratch.file("hub.txt", HUB);
        let folder = file.parent().unwrap().to_owned();
        fs::create_dir_all(folder.join("ref/data")).unwrap();
        fs::write(
            folder.join("genomes.txt"),
            "genome ref\ntrackDb ref/trackDb.txt\n",
        )
        .unwrap();
        fs::write(folder.join("ref/trackDb.txt"), TRACK_DB).unwrap();
        fs::copy(fixture("genes.bb"), folder.join("ref/data/genes")).unwrap();
        fs::copy(fixture("signal.bw"), folder.join("ref/wave.bw")).unwrap();
        Location::File(file)
    }

    fn reference(path: PathBuf) -> Arc<Reference> {
        let records = vec![FaiRecord {
            name: "chr1".to_owned(),
            length: 3_000_000,
            offset: 6,
            line_bases: 60,
            line_width: 61,
        }];
        Arc::new(Reference::fasta(path, records).unwrap())
    }

    fn shows(genie: &Genie, text: &str) -> bool {
        simulator(genie.view()).find(text).is_ok()
    }

    fn load(genie: &mut Genie, location: &Location, wanted: Wanted<'_>) {
        let loaded = hub::load(location, wanted).map(Arc::new);
        let message = Hubbing::Loaded(location.clone(), true, loaded);
        let _ = genie.update(Message::Hub(message));
    }

    #[test]
    fn hub_tracks_come_and_go_with_a_click() {
        let scratch = Scratch::new("app-hub-tracks");
        let location = local_hub(&scratch);
        let mut genie = Genie::default();
        let fasta = PathBuf::from("ref.fa");
        let _ = genie.update(Message::Opened(Ok(reference(fasta.clone()))));
        let _ = genie.update(Message::Reopen(location.clone()));
        assert_eq!(genie.busy, 1);
        let open = Location::File(fasta);
        let wanted = Wanted {
            genome: None,
            reference: Some(&open),
        };
        load(&mut genie, &location, wanted);
        assert_eq!(genie.busy, 0);
        for text in [
            "My hub",
            "My long hub",
            "Tracks for ref",
            "Genes of the test",
            "bigWig",
            "genie cannot show longTabix tracks.",
        ] {
            assert!(shows(&genie, text), "{text}");
        }
        let mut ui = simulator(genie.view());
        ui.click("Genes").unwrap();
        let toggle = Message::Hub(Hubbing::Toggle(0));
        assert!(ui.into_messages().eq([toggle.clone()]));
        let _ = genie.update(toggle.clone());
        assert!(shows(&genie, "Opening…"));
        let data = genie.hubs[0].tracks[0].data.clone().unwrap();
        let source = track::open_typed(data.clone(), Typed::Big, None, None).map(Arc::new);
        let _ = genie.update(Message::Hub(Hubbing::Added(data, source)));
        let tracks = &genie.session.as_ref().unwrap().tracks;
        assert_eq!(tracks.len(), 1);
        assert_eq!(tracks[0].name, "Genes");
        assert!(!shows(&genie, "Opening…"));
        let _ = genie.update(toggle);
        assert!(genie.session.as_ref().unwrap().tracks.is_empty());
        let _ = genie.update(Message::Hub(Hubbing::Query("WAVE".to_owned())));
        assert!(shows(&genie, "Wave"));
        assert!(!shows(&genie, "Genes"));
        let place = |genie: &Genie| {
            let mut ui = simulator(genie.view());
            ui.find(selector::id("hub-dialog")).unwrap().bounds()
        };
        let before = place(&genie);
        let _ = genie.update(Message::Hub(Hubbing::Query("nothing".to_owned())));
        assert!(shows(&genie, "No track has these words."));
        assert_eq!(place(&genie), before, "the dialog keeps its size");
    }

    #[test]
    fn the_tracks_menu_asks_for_hubs_and_lists_them() {
        let scratch = Scratch::new("app-hub-menu");
        let location = local_hub(&scratch);
        let mut genie = Genie::default();
        let fasta = PathBuf::from("ref.fa");
        let _ = genie.update(Message::Opened(Ok(reference(fasta.clone()))));
        let _ = genie.update(Message::CatalogMenu);
        assert!(shows(&genie, "Track hubs"));
        let mut ui = simulator(genie.view());
        ui.click("Open a track hub…").unwrap();
        let ask = Message::Hub(Hubbing::Ask);
        assert!(ui.into_messages().any(|message| message == ask));
        let _ = genie.update(ask);
        assert!(shows(
            &genie,
            "Open a track hub from the web, or an NCBI assembly by its accession"
        ));
        let address = "https://example.org/x/hub.txt".to_owned();
        let _ = genie.update(Message::Address(Address::Edit(address)));
        let _ = genie.update(Message::Address(Address::Submit));
        assert_eq!(genie.busy, 1);
        assert_eq!(genie.address, None);
        let open = Location::File(fasta);
        let wanted = Wanted {
            genome: None,
            reference: Some(&open),
        };
        load(&mut genie, &location, wanted);
        let _ = genie.update(Message::MenuDismissed);
        let _ = genie.update(Message::CatalogMenu);
        let mut ui = simulator(genie.view());
        ui.click("My hub").unwrap();
        let show = Message::Hub(Hubbing::Show(0));
        assert!(ui.into_messages().any(|message| message == show));
        let _ = genie.update(show);
        assert!(shows(&genie, "Tracks for ref"));
        let _ = genie.update(Message::Command(Command::Palette));
        let _ = genie.update(Message::Palette(Paletting::Query("hub".to_owned())));
        assert!(shows(&genie, "Open a track hub…"));
        assert!(shows(&genie, "Show the hub My hub"));
        let known = genie.known_hubs.entries().to_vec();
        assert_eq!(known, [(location.clone(), "My hub".to_owned())]);
        let _ = genie.update(Message::Opened(Ok(reference(PathBuf::from("ref.fa")))));
        assert_eq!(genie.hubs.len(), 0);
        let _ = genie.update(Message::CatalogMenu);
        let mut ui = simulator(genie.view());
        ui.click("My hub").unwrap();
        let again = Message::Hub(Hubbing::Open(location.clone()));
        assert!(ui.into_messages().any(|message| message == again));
        let _ = genie.update(Message::Command(Command::Palette));
        let _ = genie.update(Message::Palette(Paletting::Query("hub".to_owned())));
        assert!(shows(&genie, "Open the hub My hub"));
        let _ = genie.update(again);
        assert_eq!(genie.busy, 1);
    }

    #[test]
    fn assembly_hubs_open_their_genome_then_the_hub_again() {
        let text = "hub asm\nshortLabel Assembly\nuseOneFile on\nemail a@b.c\n\n\
            genome myAsm\ntwoBitPath myAsm.2bit\norganism Fly\n\n\
            track genes\ntype bigBed\nbigDataUrl genes.bb\nshortLabel Genes\n";
        let scratch = Scratch::new("app-hub-assembly");
        let location = Location::File(scratch.file("hub.txt", text));
        let mut genie = Genie::default();
        let _ = genie.update(Message::Reopen(location.clone()));
        assert!(is_opening(&genie, "hub.txt"));
        load(&mut genie, &location, Wanted::default());
        assert!(shows(&genie, "myAsm"));
        assert!(shows(&genie, "Fly"));
        let _ = genie.update(Message::Hub(Hubbing::Genome(0)));
        assert_eq!(genie.hubs_next, [(location.clone(), true)]);
        assert!(is_opening(&genie, "myAsm.2bit"));
        let Some(Location::File(sequence)) = genie.hubs[0].genomes[0].sequence.clone() else {
            panic!("the genome has a sequence on this computer");
        };
        let _ = genie.update(Message::Opened(Ok(reference(sequence))));
        assert_eq!(genie.hubs_next.len(), 0);
        assert_eq!(genie.hubs.len(), 0);
        assert_eq!(genie.busy, 1);
    }

    #[test]
    fn sessions_keep_the_sizes_file_of_a_hub_genome() {
        let scratch = Scratch::new("app-hub-sizes");
        let fasta = scratch.file("myAsm.fa", ">chr1\nACGT\n");
        let sizes = Location::File(scratch.file("myAsm.sizes", "chr1\t4\n"));
        let reference = crate::reference::open_sized(fasta, &sizes, None, &mut |_| {}).unwrap();
        let mut genie = Genie::default();
        let _ = genie.update(Message::Opened(Ok(Arc::new(reference))));
        assert_eq!(genie.saved().unwrap().sizes, Some(sizes));
    }

    #[test]
    fn sessions_keep_hubs_and_open_hub_tracks_by_their_type() {
        let scratch = Scratch::new("app-hub-session");
        let location = local_hub(&scratch);
        let mut genie = Genie::default();
        let fasta = PathBuf::from("ref.fa");
        let _ = genie.update(Message::Opened(Ok(reference(fasta.clone()))));
        let open = Location::File(fasta.clone());
        let wanted = Wanted {
            genome: None,
            reference: Some(&open),
        };
        load(&mut genie, &location, wanted);
        let _ = genie.update(Message::Hub(Hubbing::Toggle(0)));
        let data = genie.hubs[0].tracks[0].data.clone().unwrap();
        let opened = || track::open_typed(data.clone(), Typed::Big, None, None).map(Arc::new);
        let _ = genie.update(Message::Hub(Hubbing::Added(data.clone(), opened())));
        let saved = genie.saved().unwrap();
        assert_eq!(saved.hubs, std::slice::from_ref(&location));
        let kind = saved.tracks[0]
            .declared
            .as_ref()
            .map(|found| found.kind.clone());
        assert_eq!(kind.as_deref(), Some("bigGenePred"));
        let mut restored = Genie::default();
        let _ = restored.restore(saved);
        assert_eq!(restored.restored_type(&data), Some((Typed::Big, None)));
        let _ = restored.update(Message::Opened(Ok(reference(fasta))));
        assert_eq!(restored.busy, 2);
        let _ = restored.update(Message::TrackOpened(opened()));
        let track = &restored.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.name, "Genes");
        let kind = track.declared.as_ref().map(|found| found.kind.as_str());
        assert_eq!(kind, Some("bigGenePred"));
    }

    #[test]
    fn hubs_without_the_open_genome_offer_their_genomes() {
        let scratch = Scratch::new("app-hub-other");
        let location = local_hub(&scratch);
        let mut genie = Genie::default();
        let fasta = PathBuf::from("other.fa");
        let _ = genie.update(Message::Opened(Ok(reference(fasta.clone()))));
        let open = Location::File(fasta);
        let wanted = Wanted {
            genome: None,
            reference: Some(&open),
        };
        load(&mut genie, &location, wanted);
        assert!(shows(&genie, "No tracks for other.fa in this hub"));
        assert!(shows(&genie, "genie cannot open this genome."));
        let mut ui = simulator(genie.view());
        ui.click("ref").unwrap();
        let mut messages = ui.into_messages();
        assert!(!messages.any(|message| matches!(message, Message::Hub(_))));
    }
}
