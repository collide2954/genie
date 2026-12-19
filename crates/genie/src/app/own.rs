//! The features that somebody adds to a track of their own. A tool draws them, a card copies them
//! from other tracks, and the fields of their open card change them.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use genie_core::{Mark, Model, Place, Region, Strand, ranges_text, read_ranges};
use genie_formats::{bed, gff};
use genie_render::palette::nearest;
use genie_render::scene::Hue;
use iced::widget::{Column, Row, button, container, row, space, text, text_input};
use iced::{Alignment, Element, Length, Point, Task};

use crate::card::{Card, Changes, Detail, Noted};
use crate::escape::Escape;
use crate::icon::{self, Icon};
use crate::location::Location;
use crate::track::{self, Made, Scope, Track, made};
use crate::{paths, style};

use super::labels::Pane;
use super::notes::note_row;
use super::regions::{has_words, swatches};
use super::{Genie, Message, Regions, Session};

const PARTS_HINT: &str = "Write ranges such as 101-200, 301-450.";
const CODING_HINT: &str = "Write a range in the feature, such as 121-400.";
/// The height of a field of the open card, with the space under it.
const ROW_HEIGHT: f32 = 24.0;
const LABEL: f32 = 44.0;

/// What somebody does with own features.
#[derive(Debug, Clone, PartialEq)]
pub enum Owning {
    /// Copies the feature of the open card to a track of own features.
    Copy,
    Name(u64, String),
    /// The type, as in GFF3.
    Kind(u64, String),
    Strand(u64, Strand),
    /// The text of the parts or of the coding part.
    Ranges(u64, Ranges, String),
    Remove(u64),
    /// Asks for the file for the features of a track.
    Export(u64),
    ExportPicked(u64, Option<PathBuf>),
}

/// The ranges of a feature that a field changes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Ranges {
    Parts,
    Coding,
}

/// A typed text of ranges. It stays as it is until the ranges change in another way.
#[derive(Debug)]
struct Draft {
    id: u64,
    which: Ranges,
    text: String,
    /// The ranges of the feature after the typing.
    ranges: Vec<Region>,
    valid: bool,
}

/// The typed texts of the open card.
#[derive(Debug, Default)]
pub(super) struct Drafts(Vec<Draft>);

impl Drafts {
    fn of(&self, mark: &Mark, which: Ranges) -> Option<&Draft> {
        let same = |draft: &&Draft| {
            (draft.id, draft.which) == (mark.id, which) && draft.ranges == ranges_of(mark, which)
        };
        self.0.iter().find(same)
    }

    fn keep(&mut self, draft: Draft) {
        self.0
            .retain(|known| known.id == draft.id && known.which != draft.which);
        self.0.push(draft);
    }
}

/// The ranges that a field of a feature shows. A feature of one piece is its own part.
fn ranges_of(mark: &Mark, which: Ranges) -> Vec<Region> {
    let Place::Feature { model, .. } = &mark.place else {
        return Vec::new();
    };
    match which {
        Ranges::Parts if model.parts.is_empty() => vec![mark.span],
        Ranges::Parts => model.parts.clone(),
        Ranges::Coding => model.coding.into_iter().collect(),
    }
}

/// Gives a feature the ranges of a text. False when the text has no ranges that fit.
fn set_ranges(mark: &mut Mark, which: Ranges, ranges: Option<Vec<Region>>, empty: bool) -> bool {
    let span = mark.span;
    let Place::Feature { model, .. } = &mut mark.place else {
        return false;
    };
    match (which, ranges) {
        (Ranges::Parts, Some(parts)) => {
            mark.span = model.set_parts(parts).unwrap_or(span);
            true
        }
        (Ranges::Coding, Some(ranges)) => {
            let coding = ranges.into_iter().reduce(Region::hull);
            let coding = coding.and_then(|coding| coding.intersection(span));
            model.coding = coding.or(model.coding);
            coding.is_some()
        }
        (Ranges::Coding, None) if empty => {
            model.coding = None;
            true
        }
        (_, None) => false,
    }
}

/// Loads own features. They are in memory, so each change shows at once.
pub(super) fn load(
    track: &mut Track,
    (panel, contig): (usize, usize),
    (name, wanted): (&str, Region),
    (step, length): (u64, u64),
) {
    let scope = Scope {
        step,
        detail: true,
        rules: &track.filter.rules,
        length,
        phased: &[],
        cells: None,
        depths: None,
    };
    let lift = track.lift.as_deref();
    let place = (name, wanted);
    let no_bases = |_: Region| Ok(Vec::new());
    let loaded = track::load_track(&track.source, lift, place, track.options, scope, no_bases);
    track.accept_at(panel, contig, wanted, loaded.map(Arc::new));
}

impl Genie {
    pub(super) fn owning(&mut self, action: Owning) -> Task<Message> {
        match action {
            Owning::Copy => return self.copy_feature(),
            Owning::Name(id, name) => {
                self.on_session(|session| session.marks.change(id, |mark| mark.name = name));
            }
            Owning::Kind(id, kind) => self.change_model(id, |model| model.kind = kind),
            Owning::Strand(id, strand) => self.change_model(id, |model| model.strand = strand),
            Owning::Ranges(id, which, text) => self.type_ranges(id, which, text),
            Owning::Remove(id) => self.on_session(|session| session.marks.remove(id)),
            Owning::Export(id) => {
                return Task::perform(save_features(), move |path| {
                    Message::Own(Owning::ExportPicked(id, path))
                });
            }
            Owning::ExportPicked(id, Some(path)) => return self.export_own(id, path),
            Owning::ExportPicked(_, None) => {}
        }
        Task::none()
    }

    fn change_model(&mut self, id: u64, change: impl FnOnce(&mut Model)) {
        self.on_session(|session| {
            session.marks.change(id, |mark| {
                if let Place::Feature { model, .. } = &mut mark.place {
                    change(model);
                }
            });
        });
    }

    fn type_ranges(&mut self, id: u64, which: Ranges, text: String) {
        let counting = self.settings.show.counting;
        let Some(session) = &mut self.session else {
            return;
        };
        let Some(contig) = session.marks.get(id).map(|mark| mark.contig) else {
            return;
        };
        let length = session.reference.assembly.contigs()[contig].length;
        let ranges = read_ranges(&text, counting, length);
        let empty = text.trim().is_empty();
        let mut valid = false;
        let change = |mark: &mut Mark| valid = set_ranges(mark, which, ranges, empty);
        session.marks.change(id, change);
        if let Some(mark) = session.marks.get(id) {
            self.own.keep(Draft {
                id,
                which,
                text,
                ranges: ranges_of(mark, which),
                valid,
            });
        }
    }

    /// Copies the feature of the open card to a track of own features, and opens the copy.
    fn copy_feature(&mut self) -> Task<Message> {
        let Some(card) = self.pinned.take() else {
            return Task::none();
        };
        let Detail::Feature(feature) = &card.detail else {
            self.pinned = Some(card);
            return Task::none();
        };
        let (track, task) = self.own_track(card.track);
        let (Some(session), Some(track)) = (&mut self.session, track) else {
            return task;
        };
        let Some(contig) = session.reference.assembly.find(&card.contig) else {
            return task;
        };
        let name = match feature.name().trim() {
            "" => "Feature",
            name => name,
        };
        let id = session.marks.insert(Mark {
            id: 0,
            name: name.to_owned(),
            contig,
            span: feature.span(),
            hue: feature.color().and_then(nearest),
            note: String::new(),
            place: Place::Feature {
                track,
                model: Model::of(feature),
            },
        });
        self.pinned = session.own_card(id, card.at);
        task
    }

    /// Adds an empty track for own features.
    pub(super) fn add_own(&mut self) -> Task<Message> {
        let tracks = || self.session.iter().flat_map(|session| &session.tracks);
        let free = |number: &u64| {
            let location = Location::Made(Made::Own(*number).key());
            !tracks().any(|track| track.source.location == location)
        };
        let most = tracks().count() as u64 + 1;
        let number = (1..=most).find(free).unwrap_or(most);
        self.add_made(Made::Own(number))
    }

    /// The track for a new own feature. It is the track at hand, or the first one for own features,
    /// which shows again when it was hidden. Adds one when there is none.
    pub(super) fn own_track(&mut self, at_hand: u64) -> (Option<u64>, Task<Message>) {
        let find = |genie: &mut Self| {
            let tracks = &mut genie.session.as_mut()?.tracks;
            let own = |track: &&mut Track| track.source.own().is_some();
            let mut own: Vec<&mut Track> = tracks.iter_mut().filter(own).collect();
            let at = own.iter().position(|track| track.id == at_hand);
            let track = own.get_mut(at.unwrap_or(0))?;
            track.hidden = false;
            Some(track.id)
        };
        if let Some(id) = find(self) {
            return (Some(id), Task::none());
        }
        let task = self.add_made(Made::Own(1));
        (find(self), task)
    }

    /// Gives the tracks of own features the features of the session after each step that changes
    /// them.
    pub(super) fn refresh_own(&mut self) -> Task<Message> {
        let Some(session) = &mut self.session else {
            return Task::none();
        };
        let mut changed = Vec::new();
        for track in &mut session.tracks {
            let Some(shown) = track.source.own() else {
                continue;
            };
            if session.marks.features(track.id).eq(shown) {
                continue;
            }
            let own = session.marks.features(track.id).cloned().collect();
            if let Some(source) = track.source.with_own(own) {
                track.source = Arc::new(source);
                track.drop_data();
                let names = track::names(&track.source, &session.reference.assembly, None);
                changed.push((track.id, track.options.lift, names.map(Arc::new)));
            }
        }
        let mut tasks = Vec::new();
        for (id, lift, names) in changed {
            tasks.push(self.fetch_tracks(Some(id)));
            self.names_loaded((id, lift), names);
            self.refresh_own_cards(id);
        }
        Task::batch(tasks)
    }

    /// The open card of an own feature shows its new state. It closes when the feature is gone.
    fn refresh_own_cards(&mut self, track: u64) {
        if self.hover.as_ref().is_some_and(|card| card.track == track) {
            self.hover = None;
        }
        if let Some(card) = self.pinned.take_if(|card| card.track == track)
            && let (Detail::Feature(feature), Some(session)) = (&card.detail, &self.session)
        {
            self.pinned = made::own_id(feature).and_then(|id| session.own_card(id, card.at));
        }
    }

    fn export_own(&mut self, track: u64, path: PathBuf) -> Task<Message> {
        let Some(session) = &self.session else {
            return Task::none();
        };
        let (path, is_bed) = with_format(path);
        let saved = session
            .write_own(track, is_bed)
            .and_then(|text| paths::replace(&path, &text));
        match saved {
            Ok(()) => self.inform(format!("Saved {}.", Location::File(path).name())),
            Err(error) => {
                self.warn(format!("The features could not be saved. {error}"));
                Task::none()
            }
        }
    }

    /// The fields of the open card of an own feature.
    pub(super) fn own_editor(&self, mark: &Mark) -> Noted<'_> {
        let Place::Feature { model, .. } = &mark.place else {
            return Noted::Nothing;
        };
        let id = mark.id;
        let usual = Model::of(&model.feature(&mark.name, mark.span)).kind;
        let usual = if usual.is_empty() {
            Model::KIND
        } else {
            usual.as_str()
        };
        let name = move |text| Message::Own(Owning::Name(id, text));
        let kind = move |text| Message::Own(Owning::Kind(id, text));
        let note = move |text| Message::Regions(Regions::Note(id, text));
        let mut rows = vec![
            line("Name", field(("own-name", "Name", &mark.name), name)),
            line("Type", field(("own-type", usual, &model.kind), kind)),
            line("Strand", strands(id, model.strand)),
        ];
        for (words, which, hint) in [
            ("Parts", Ranges::Parts, PARTS_HINT),
            ("Coding", Ranges::Coding, CODING_HINT),
        ] {
            let draft = self.own.of(mark, which);
            rows.push(line(words, self.ranges_field(mark, which, draft)));
            if draft.is_some_and(|draft| !draft.valid) {
                rows.push(text(hint).size(11).style(style::muted).into());
            }
        }
        rows.push(line("Note", field(("own-note", "Note", &mark.note), note)));
        let paint = move |hue| Message::Regions(Regions::Paint(id, hue));
        let remove = button(icon::view(Icon::Trash, 12.0))
            .width(18)
            .height(18)
            .padding(3)
            .style(style::ghost)
            .on_press(Message::Own(Owning::Remove(id)));
        let last = row![
            swatches("own-color", mark.hue, paint),
            space().width(Length::Fill),
            container(remove).id("own-remove")
        ]
        .align_y(Alignment::Center);
        rows.push(last.into());
        let height = ROW_HEIGHT * rows.len() as f32;
        let editor = Column::with_children(rows).spacing(4).padding([3, 0]);
        Noted::Editor(editor.into(), height)
    }

    fn ranges_field(
        &self,
        mark: &Mark,
        which: Ranges,
        draft: Option<&Draft>,
    ) -> Element<'_, Message> {
        let text = draft.map_or_else(
            || ranges_text(&ranges_of(mark, which), self.settings.show.counting),
            |draft| draft.text.clone(),
        );
        let (name, hint) = match which {
            Ranges::Parts => ("own-parts", "101-200, 301-450"),
            Ranges::Coding => ("own-coding", "None"),
        };
        let id = mark.id;
        field((name, hint, &text), move |text| {
            Message::Own(Owning::Ranges(id, which, text))
        })
    }
}

impl Session {
    /// Adds a feature at a place of a panel to a track of own features, and gives its ID.
    pub(super) fn add_feature(&mut self, pane: Pane, track: u64, x: f32, hue: Option<Hue>) -> u64 {
        let (contig, _) = self.view(pane.panel);
        let (length, lane) = self.label_lane(pane);
        let number = self.marks.features(track).count() + 1;
        self.marks.insert(Mark {
            id: 0,
            name: format!("Feature {number}"),
            contig,
            span: lane.base(length, x),
            hue,
            note: String::new(),
            place: Place::Feature {
                track,
                model: Model::new(""),
            },
        })
    }

    /// The own feature that a card shows.
    pub(super) fn own_of(&self, card: &Card) -> Option<&Mark> {
        let Detail::Feature(feature) = &card.detail else {
            return None;
        };
        let track = self.tracks.iter().find(|track| track.id == card.track)?;
        track.source.own()?;
        self.marks.get(made::own_id(feature)?)
    }

    /// The card of an own feature.
    fn own_card(&self, id: u64, at: Point) -> Option<Card> {
        let mark = self.marks.get(id)?;
        let place = mark.place.track();
        let track = self.tracks.iter().find(|track| Some(track.id) == place)?;
        let feature = made::own(mark)?;
        Some(Card {
            track: track.id,
            contig: self.reference.assembly.contigs()[mark.contig].name.clone(),
            fields: track::feature_fields(&track.source, &feature),
            detail: Detail::Feature(feature),
            at,
            samples: Vec::new(),
            effects: Changes::default(),
        })
    }

    /// The rows of the own features in the list of annotations.
    pub(super) fn feature_rows<'a>(
        &'a self,
        query: &str,
        chosen: Option<u64>,
    ) -> Vec<Element<'a, Message>> {
        let row = |mark: &'a Mark| {
            let Place::Feature { track, model } = &mark.place else {
                return None;
            };
            let track = self.tracks.iter().find(|other| other.id == *track)?;
            let words = match model.kind.trim() {
                "" => track.name.clone(),
                kind => format!("{kind}, {}", track.name),
            };
            let place = self.region_text(mark.contig, mark.span);
            let found = has_words(mark, &format!("{place}\n{words}"), query);
            found.then(|| note_row(mark, words, place, chosen == Some(mark.id)))
        };
        self.marks.all().iter().filter_map(row).collect()
    }

    /// The text of a BED or GFF3 file with the features of a track of own features.
    pub(super) fn write_own(&self, track: u64, is_bed: bool) -> std::io::Result<String> {
        let contigs = self.reference.assembly.contigs();
        let mut marks: Vec<&Mark> = self.marks.features(track).collect();
        marks.sort_by_key(|mark| (mark.contig, mark.span.start(), mark.span.end()));
        let features: Vec<_> = marks
            .into_iter()
            .filter_map(|mark| {
                let Place::Feature { model, .. } = &mark.place else {
                    return None;
                };
                let contig = contigs.get(mark.contig)?.name.as_str();
                Some((contig, model.kind.as_str(), made::own(mark)?, &*mark.note))
            })
            .collect();
        let mut bytes = Vec::new();
        if is_bed {
            let rows = features.iter();
            bed::write_features(&mut bytes, rows.map(|(contig, _, one, _)| (*contig, one)))?;
        } else {
            let rows = features
                .iter()
                .map(|(contig, kind, feature, note)| gff::Row {
                    contig,
                    kind,
                    feature,
                    note,
                });
            gff::write(&mut bytes, rows)?;
        }
        Ok(String::from_utf8_lossy(&bytes).into_owned())
    }
}

/// A field of the open card, after its label.
fn line<'a>(label: &'a str, field: Element<'a, Message>) -> Element<'a, Message> {
    let label = text(label).size(11).style(style::muted).width(LABEL);
    row![label, field]
        .spacing(6)
        .align_y(Alignment::Center)
        .into()
}

/// A text field of an own feature. Enter and Escape close the card.
pub(super) fn field<'a>(
    (id, hint, value): (&'static str, &str, &str),
    change: impl Fn(String) -> Message + 'a,
) -> Element<'a, Message> {
    let field = text_input(hint, value)
        .id(id)
        .size(12)
        .padding([2, 6])
        .style(style::locus)
        .on_input(change)
        .on_submit(Message::CardClosed);
    Escape::new(field, Message::CardClosed).into()
}

fn strands<'a>(id: u64, own: Strand) -> Element<'a, Message> {
    let all = [
        (Strand::Forward, "+"),
        (Strand::Reverse, "−"),
        (Strand::Unknown, "None"),
    ];
    let buttons = all.into_iter().enumerate().map(|(at, (strand, words))| {
        let look = if strand == own {
            style::chosen
        } else {
            style::ghost
        };
        let button = button(text(words).size(11))
            .padding([1, 8])
            .style(look)
            .on_press(Message::Own(Owning::Strand(id, strand)));
        container(button).id(format!("own-strand-{at}")).into()
    });
    Row::with_children(buttons).spacing(2).into()
}

/// The file of an export, and true for BED. A file without an extension of one of the two formats
/// gets the one of GFF3.
fn with_format(path: PathBuf) -> (PathBuf, bool) {
    let has = |words: &[&str], path: &Path| {
        let extension = path.extension();
        extension.is_some_and(|own| words.iter().any(|word| own.eq_ignore_ascii_case(word)))
    };
    if has(&["bed"], &path) {
        return (path, true);
    }
    if has(&["gff3", "gff"], &path) {
        return (path, false);
    }
    let mut text = path.into_os_string();
    text.push(".gff3");
    (PathBuf::from(text), false)
}

async fn save_features() -> Option<PathBuf> {
    rfd::AsyncFileDialog::new()
        .set_title("Export features")
        .set_file_name("features.gff3")
        .add_filter("GFF3", &["gff3", "gff"])
        .add_filter("BED", &["bed"])
        .save_file()
        .await
        .map(|file| file.path().to_owned())
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    #[test]
    fn the_extension_picks_the_format() {
        let with = |name: &str| {
            let (path, is_bed) = super::with_format(PathBuf::from(name));
            (path.to_string_lossy().into_owned(), is_bed)
        };
        assert_eq!(with("mine.BED"), ("mine.BED".to_owned(), true));
        assert_eq!(with("mine.gff"), ("mine.gff".to_owned(), false));
        assert_eq!(with("mine.v2"), ("mine.v2.gff3".to_owned(), false));
    }
}
