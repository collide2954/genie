//! The annotations that somebody adds to a reference. A range has a name, a color and a note. A
//! label is a text, an arrow or a bracket on a track. A note belongs to a read or to a variant of
//! a track.

use crate::variant::Variant;
use crate::{Hue, Model, Region};

const PREFIX: &str = "Region ";

/// The form of a label on a track.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Form {
    /// The text alone, at the middle of the span.
    Text,
    /// An arrow with its tip at the middle of the span. Its tail is this many pixels to the right
    /// of the tip and under it, and the text is at the tail.
    Arrow { right: f32, down: f32 },
    /// A bracket over the span, with the text at its middle.
    Bracket,
}

/// The read or the variant of a note.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Item {
    /// The name of a read.
    Read(String),
    /// The reference allele of a variant and its alternate alleles, with commas between them.
    Variant(String, String),
}

impl Item {
    /// The item of a variant, which has its alleles.
    pub fn of(variant: &Variant) -> Self {
        Self::Variant(variant.reference.clone(), variant.alternates.join(","))
    }

    /// The name of a read, or the alleles of a variant.
    pub fn words(&self) -> String {
        match self {
            Self::Read(name) => name.clone(),
            Self::Variant(reference, alternates) => format!("{reference}>{alternates}"),
        }
    }
}

/// Where an annotation shows.
#[derive(Debug, Clone, PartialEq, Default)]
pub enum Place {
    /// In the band under the ruler. A range with a color also shows through all tracks.
    #[default]
    Range,
    /// On a track, at this many pixels from the top of its data.
    Label { track: u64, top: f32, form: Form },
    /// At a read or at a variant of a track.
    Item { track: u64, item: Item },
    /// A feature that somebody adds to a track of their own.
    Feature { track: u64, model: Model },
}

impl Place {
    /// The ID of the track that the annotation is on.
    pub fn track(&self) -> Option<u64> {
        match self {
            Self::Range => None,
            Self::Label { track, .. } | Self::Item { track, .. } | Self::Feature { track, .. } => {
                Some(*track)
            }
        }
    }

    /// The same place on another track.
    #[must_use]
    pub fn on_track(self, other: u64) -> Self {
        match self {
            Self::Range => Self::Range,
            Self::Label { top, form, .. } => Self::Label {
                track: other,
                top,
                form,
            },
            Self::Item { item, .. } => Self::Item { track: other, item },
            Self::Feature { model, .. } => Self::Feature {
                track: other,
                model,
            },
        }
    }
}

/// An annotation.
#[derive(Debug, Clone, PartialEq)]
pub struct Mark {
    pub id: u64,
    /// The name of a range, the text of a label, or the name of the read or variant of a note.
    pub name: String,
    pub contig: usize,
    pub span: Region,
    /// The color. Without one, the annotation is gray.
    pub hue: Option<Hue>,
    /// The text of a note. Empty for none.
    pub note: String,
    pub place: Place,
}

impl Mark {
    /// False for a note without a text, which shows nowhere.
    pub fn shows(&self) -> bool {
        !matches!(self.place, Place::Item { .. }) || !self.note.trim().is_empty()
    }
}

/// The annotations of a session, in the order of their places on the reference.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Marks {
    list: Vec<Mark>,
    last: u64,
}

impl Marks {
    /// Adds a range and gives its ID. A range that is there already stays as it is. Without a
    /// name, the range gets the next free number.
    pub fn add(&mut self, contig: usize, span: Region, name: Option<String>) -> u64 {
        let same = |mark: &&Mark| mark.contig == contig && mark.span == span;
        if let Some(mark) = self.ranges().find(same) {
            return mark.id;
        }
        let name = name
            .map(|name| name.trim().to_owned())
            .filter(|name| !name.is_empty())
            .unwrap_or_else(|| self.fresh_name());
        self.insert(Mark {
            id: 0,
            name,
            contig,
            span,
            hue: None,
            note: String::new(),
            place: Place::Range,
        })
    }

    /// Adds an annotation at its place in the order, and gives its new ID.
    pub fn insert(&mut self, mark: Mark) -> u64 {
        self.last += 1;
        self.put(Mark {
            id: self.last,
            ..mark
        });
        self.last
    }

    fn put(&mut self, mark: Mark) {
        let key = |mark: &Mark| (mark.contig, mark.span.start(), mark.span.end());
        let own = key(&mark);
        let at = self.list.partition_point(|other| key(other) <= own);
        self.list.insert(at, mark);
    }

    pub fn remove(&mut self, id: u64) {
        self.list.retain(|mark| mark.id != id);
    }

    /// Removes the labels and the notes of a track.
    pub fn remove_track(&mut self, track: u64) {
        self.list.retain(|mark| mark.place.track() != Some(track));
    }

    /// Changes an annotation, and moves it to its new place in the order.
    pub fn change(&mut self, id: u64, change: impl FnOnce(&mut Mark)) {
        let Some(at) = self.list.iter().position(|mark| mark.id == id) else {
            return;
        };
        let mut mark = self.list.remove(at);
        change(&mut mark);
        mark.id = id;
        self.put(mark);
    }

    /// Gives an annotation another name. A range and a note need a name, so an empty one changes
    /// nothing there.
    pub fn rename(&mut self, id: u64, name: &str) {
        let name = name.trim();
        self.change(id, |mark| {
            if !name.is_empty() || matches!(mark.place, Place::Label { .. }) {
                name.clone_into(&mut mark.name);
            }
        });
    }

    pub fn get(&self, id: u64) -> Option<&Mark> {
        self.list.iter().find(|mark| mark.id == id)
    }

    pub fn all(&self) -> &[Mark] {
        &self.list
    }

    /// The ranges of the reference, without labels and notes.
    pub fn ranges(&self) -> impl Iterator<Item = &Mark> {
        self.list.iter().filter(|mark| mark.place == Place::Range)
    }

    /// The ranges of a contig.
    pub fn on(&self, contig: usize) -> impl Iterator<Item = &Mark> {
        self.ranges().filter(move |mark| mark.contig == contig)
    }

    /// The labels and the notes of a track on a contig.
    pub fn of_track(&self, track: u64, contig: usize) -> impl Iterator<Item = &Mark> {
        self.list
            .iter()
            .filter(move |mark| mark.place.track() == Some(track) && mark.contig == contig)
    }

    /// The own features of a track, on all contigs.
    pub fn features(&self, track: u64) -> impl Iterator<Item = &Mark> {
        self.list.iter().filter(
            move |mark| matches!(mark.place, Place::Feature { track: own, .. } if own == track),
        )
    }

    /// The note of a read or of a variant of a track, also before it has a text.
    pub fn of_item(
        &self,
        track: u64,
        (contig, span): (usize, Region),
        item: &Item,
    ) -> Option<&Mark> {
        let own = |place: &Place| matches!(place, Place::Item { item: own, .. } if own == item);
        self.of_track(track, contig)
            .find(|mark| mark.span == span && own(&mark.place))
    }

    /// True when no annotation shows.
    pub fn is_empty(&self) -> bool {
        !self.list.iter().any(Mark::shows)
    }

    fn fresh_name(&self) -> String {
        let highest = self
            .list
            .iter()
            .filter_map(|mark| mark.name.strip_prefix(PREFIX)?.parse::<u64>().ok())
            .max()
            .unwrap_or(0);
        format!("{PREFIX}{}", highest + 1)
    }
}

#[cfg(test)]
mod tests {
    use super::{Form, Item, Mark, Marks, Model, Place};
    use crate::{Hue, Region};

    fn names(marks: &Marks) -> Vec<&str> {
        marks.all().iter().map(|mark| mark.name.as_str()).collect()
    }

    /// An annotation of a track at a place.
    fn on_track(track: u64, start: u64, name: &str, place: Place) -> Mark {
        let place = place.on_track(track);
        Mark {
            id: 0,
            name: name.to_owned(),
            contig: 0,
            span: Region::between(start, start + 1),
            hue: None,
            note: String::new(),
            place,
        }
    }

    fn text() -> Place {
        Place::Label {
            track: 0,
            top: 12.0,
            form: Form::Text,
        }
    }

    /// A note without a text is there for the field that writes it, and it shows nowhere.
    #[test]
    fn a_note_shows_when_it_has_a_text() {
        let item = Item::Read("read7".to_owned());
        let place = Place::Item {
            track: 0,
            item: item.clone(),
        };
        let mut marks = Marks::default();
        let id = marks.insert(on_track(3, 10, "read7", place));
        assert!(marks.is_empty());
        let at = (0, Region::between(10, 11));
        assert_eq!(marks.of_item(3, at, &item).map(|mark| mark.id), Some(id));
        marks.change(id, |mark| mark.note = " ".to_owned());
        assert!(marks.is_empty());
        marks.change(id, |mark| mark.note = "a paralog".to_owned());
        assert!(!marks.is_empty());
        // Another track, another place and another read have their own notes.
        assert_eq!(marks.of_item(4, at, &item), None);
        assert_eq!(marks.of_item(3, (0, Region::between(10, 12)), &item), None);
        assert_eq!(marks.of_item(3, at, &Item::Read("read8".to_owned())), None);
    }

    #[test]
    fn marks_stay_sorted_by_contig_and_start() {
        let mut marks = Marks::default();
        let late = marks.add(0, Region::between(500, 600), Some("late".to_owned()));
        let other = marks.add(1, Region::between(10, 20), Some("other".to_owned()));
        let early = marks.add(0, Region::between(100, 200), Some("early".to_owned()));
        assert_eq!(names(&marks), ["early", "late", "other"]);
        assert_ne!(early, late);
        assert_ne!(late, other);
        let on: Vec<&str> = marks.on(0).map(|mark| mark.name.as_str()).collect();
        assert_eq!(on, ["early", "late"]);
        assert_eq!(marks.get(other).unwrap().span, Region::between(10, 20));
    }

    #[test]
    fn unnamed_marks_count_up() {
        let mut marks = Marks::default();
        marks.add(0, Region::between(0, 10), None);
        let second = marks.add(0, Region::between(10, 20), Some("  ".to_owned()));
        marks.add(0, Region::between(20, 30), Some("Region 7".to_owned()));
        marks.add(0, Region::between(30, 40), None);
        assert_eq!(
            names(&marks),
            ["Region 1", "Region 2", "Region 7", "Region 8"]
        );
        marks.remove(second);
        assert_eq!(names(&marks), ["Region 1", "Region 7", "Region 8"]);
    }

    /// A label on the same bases is not the same annotation as a range there.
    #[test]
    fn the_same_span_is_kept_once() {
        let mut marks = Marks::default();
        marks.insert(on_track(3, 0, "label", text()));
        let first = marks.add(0, Region::between(0, 1), None);
        let again = marks.add(0, Region::between(0, 1), Some("again".to_owned()));
        assert_eq!(first, again);
        assert_eq!(names(&marks), ["label", "Region 1"]);
    }

    #[test]
    fn renaming_ignores_empty_names() {
        let mut marks = Marks::default();
        let id = marks.add(0, Region::between(0, 10), None);
        marks.rename(id, " promoter A ");
        assert_eq!(names(&marks), ["promoter A"]);
        marks.rename(id, "   ");
        assert_eq!(names(&marks), ["promoter A"]);
        assert!(!marks.is_empty());
        marks.remove(id);
        assert!(marks.is_empty());
    }

    /// An arrow or a bracket can have no text.
    #[test]
    fn labels_can_lose_their_text() {
        let mut marks = Marks::default();
        let form = Form::Arrow {
            right: 10.0,
            down: -20.0,
        };
        let arrow = Place::Label {
            track: 0,
            top: 5.0,
            form,
        };
        let id = marks.insert(on_track(1, 5, "here", arrow));
        marks.rename(id, " ");
        assert_eq!(names(&marks), [""]);
    }

    #[test]
    fn annotations_have_a_color_and_a_note_and_move() {
        let mut marks = Marks::default();
        let first = marks.add(0, Region::between(10, 20), Some("first".to_owned()));
        marks.add(0, Region::between(30, 40), Some("second".to_owned()));
        marks.change(first, |mark| {
            mark.hue = Some(Hue::Green);
            mark.note = "open in brain".to_owned();
            mark.span = Region::between(50, 60);
        });
        assert_eq!(names(&marks), ["second", "first"]);
        let mark = marks.get(first).unwrap();
        assert_eq!((mark.hue, mark.id), (Some(Hue::Green), first));
        assert_eq!(mark.note, "open in brain");
        marks.change(99, |mark| mark.name.clear());
        assert_eq!(names(&marks), ["second", "first"]);
    }

    #[test]
    fn a_track_takes_its_labels_and_notes_with_it() {
        let mut marks = Marks::default();
        marks.add(0, Region::between(5, 9), Some("range".to_owned()));
        marks.insert(on_track(1, 6, "on one", text()));
        marks.insert(on_track(2, 7, "on two", text()));
        let item = Place::Item {
            track: 0,
            item: Item::Read("read/1".to_owned()),
        };
        marks.insert(on_track(1, 8, "read/1", item));
        let of = |marks: &Marks, track| -> Vec<String> {
            let found = marks.of_track(track, 0);
            found.map(|mark| mark.name.clone()).collect()
        };
        assert_eq!(of(&marks, 1), ["on one", "read/1"]);
        assert_eq!(marks.of_track(1, 1).count(), 0);
        assert_eq!(marks.ranges().count(), 1);
        marks.remove_track(1);
        assert_eq!(names(&marks), ["range", "on two"]);
        assert_eq!(of(&marks, 2), ["on two"]);
    }

    #[test]
    fn notes_have_the_name_of_a_read_or_the_alleles_of_a_variant() {
        assert_eq!(Item::Read("r1/2".to_owned()).words(), "r1/2");
        let variant = Item::Variant("A".to_owned(), "G,T".to_owned());
        assert_eq!(variant.words(), "A>G,T");
    }

    #[test]
    fn a_track_has_its_own_features() {
        let feature = |kind: &str| Place::Feature {
            track: 0,
            model: Model::new(kind),
        };
        let mut marks = Marks::default();
        marks.insert(on_track(3, 10, "exon", feature("exon")));
        marks.insert(on_track(4, 20, "other", feature("gene")));
        marks.insert(on_track(3, 30, "label", text()));
        let names = |track| -> Vec<&str> {
            let features = marks.features(track);
            features.map(|mark| mark.name.as_str()).collect()
        };
        assert_eq!((names(3), names(4)), (vec!["exon"], vec!["other"]));
        assert_eq!(names(5), Vec::<&str>::new());
    }
}
