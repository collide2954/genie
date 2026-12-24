//! How new tracks start. For each kind of track, the settings keep entries as a session has them
//! for a track. "Use for new tracks" in the menu of a track keeps the look of that track here.

use genie_formats::fields::{self, RULE_KEYS};
use genie_formats::ini::{Document, Section};
use genie_render::figure::MIN_HEIGHT;
use genie_render::menu::describe;

use crate::location::Location;
use crate::saved::{self, SavedTrack};
use crate::track::{Format, Source};

type Entry = (String, String);

/// A kind of track whose new tracks can start with a look of their own.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TrackKind {
    Reads,
    Genes,
    Signals,
    Variants,
    Contacts,
}

impl TrackKind {
    pub const ALL: [Self; 5] = [
        Self::Reads,
        Self::Genes,
        Self::Signals,
        Self::Variants,
        Self::Contacts,
    ];

    /// The kind of the track of a file. Tracks that genie makes itself have none.
    pub fn of(source: &Source) -> Option<Self> {
        if matches!(source.location, Location::Made(_)) || source.motifs().is_some() {
            return None;
        }
        match &source.format {
            Format::Reads(_) => Some(Self::Reads),
            Format::Features(_) => Some(Self::Genes),
            Format::Signal(_) => Some(Self::Signals),
            Format::Variants(_) => Some(Self::Variants),
            Format::Contacts(_) => Some(Self::Contacts),
            _ => None,
        }
    }

    /// The section of the settings file for the new tracks of the kind.
    fn section(self) -> &'static str {
        match self {
            Self::Reads => "new reads",
            Self::Genes => "new genes",
            Self::Signals => "new signals",
            Self::Variants => "new variants",
            Self::Contacts => "new hic",
        }
    }

    /// The tracks of the kind, as words of a sentence.
    pub fn words(self) -> &'static str {
        match self {
            Self::Reads => "read tracks",
            Self::Genes => "tracks of genes or other features",
            Self::Signals => "signal tracks",
            Self::Variants => "variant tracks",
            Self::Contacts => "Hi-C tracks",
        }
    }

    /// The entries that new tracks of the kind can take, besides the color and the height.
    fn keys(self) -> &'static [&'static str] {
        match self {
            Self::Reads => &[
                "mode",
                "duplicates",
                "mates",
                "clips",
                "downsample",
                "group",
                "colorby",
                "mapq",
                "secondary",
                "supplementary",
                "failed",
                "scale",
                "pairs",
                "modifications",
                "methylation",
                "methylation difference",
                "consensus",
                "sashimi",
                "junction reads",
                "isoforms",
                "splicing",
            ],
            Self::Genes => &["mode", "colors", "label"],
            Self::Signals => &["style", "scale", "strands", "methylation"],
            Self::Variants => &[
                "mode",
                "graph",
                "label",
                "group samples",
                "sort samples",
                "color samples",
            ],
            Self::Contacts => &["ratio", "normalization"],
        }
    }

    /// Whether new tracks can take an entry. A place on the genome, a table of cell types and
    /// another track belong to the one track that has them.
    pub fn takes(self, key: &str, value: &str) -> bool {
        let filters = matches!(self, Self::Genes | Self::Variants);
        let known = ["color", "height"].contains(&key)
            || self.keys().contains(&key)
            || (filters && RULE_KEYS.contains(&key));
        known
            && match key {
                "group" => value != "cell type" && !value.starts_with("repeat "),
                "splicing" => value == "groups",
                _ => true,
            }
    }
}

/// The entries that new tracks of a kind take, without bad values and without first values.
fn tidy(kind: TrackKind, entries: &[Entry]) -> Vec<Entry> {
    let nowhere = || Location::Made(String::new());
    let mut track = saved::track(entries, nowhere());
    track.height = track
        .height
        .filter(|height| height.is_finite())
        .map(|height| height.round().clamp(MIN_HEIGHT, f32::from(u16::MAX)));
    let first = saved::entries(&SavedTrack::plain(nowhere()));
    saved::entries(&track)
        .into_iter()
        .filter(|entry| kind.takes(&entry.0, &entry.1) && !first.contains(entry))
        .collect()
}

/// The entries that the new tracks of each kind start with.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Starts([Vec<Entry>; TrackKind::ALL.len()]);

impl Starts {
    fn entries(&self, kind: TrackKind) -> &[Entry] {
        &self.0[kind as usize]
    }

    /// The value of an entry, or nothing when new tracks start with the first value.
    pub fn value(&self, kind: TrackKind, key: &str) -> Option<&str> {
        self.entries(kind)
            .iter()
            .find(|(known, _)| known == key)
            .map(|(_, value)| value.as_str())
    }

    /// Whether the new tracks of a kind start in the same way in two setups.
    pub fn is_same(&self, other: &Self, kind: TrackKind) -> bool {
        self.entries(kind) == other.entries(kind)
    }

    /// Gives an entry a value, or takes the entry out.
    pub fn set(&mut self, kind: TrackKind, key: &str, value: Option<&str>) {
        let entries = &mut self.0[kind as usize];
        entries.retain(|(known, _)| known != key);
        entries.extend(value.map(|value| (key.to_owned(), value.to_owned())));
        *entries = tidy(kind, entries);
    }

    /// Takes the look of a track for the new tracks of its kind.
    pub fn keep(&mut self, kind: TrackKind, track: &SavedTrack) {
        self.0[kind as usize] = tidy(kind, &saved::entries(track));
    }

    /// Takes the sections of a document. The kinds that it does not have stay as they are.
    pub fn take(&mut self, document: &Document) {
        for kind in TrackKind::ALL {
            if let Some(section) = document.section(kind.section()) {
                self.0[kind as usize] = tidy(kind, &section.entries);
            }
        }
    }

    /// Whether a document has a section for the new tracks of a kind.
    pub fn is_in(document: &Document) -> bool {
        TrackKind::ALL
            .iter()
            .any(|kind| document.section(kind.section()).is_some())
    }

    pub fn sections(&self) -> impl Iterator<Item = Section> {
        TrackKind::ALL.into_iter().map(|kind| Section {
            name: kind.section().to_owned(),
            entries: self.entries(kind).to_vec(),
        })
    }

    /// The look of a new track of a source, or nothing when it starts with the first values.
    pub fn track(&self, source: &Source) -> Option<SavedTrack> {
        let entries = self.entries(TrackKind::of(source)?);
        (!entries.is_empty()).then(|| saved::track(entries, source.location.clone()))
    }

    pub fn has_filter(&self, kind: TrackKind) -> bool {
        let rule = |(key, _): &Entry| RULE_KEYS.contains(&key.as_str());
        self.entries(kind).iter().any(rule)
    }

    /// The entries that `shown` does not have, as words such as `sashimi, height 240`.
    pub fn rest(&self, kind: TrackKind, shown: impl Fn(&str) -> bool) -> String {
        let words = |(key, value): &Entry| match fields::rule(key, value) {
            Some(rule) => describe(&rule),
            None if value == "on" => key.clone(),
            None => format!("{key} {value}"),
        };
        let rest = self.entries(kind).iter().filter(|(key, _)| !shown(key));
        rest.map(words).collect::<Vec<_>>().join(", ")
    }

    /// Takes out the entries that `shown` does not have.
    pub fn forget(&mut self, kind: TrackKind, shown: impl Fn(&str) -> bool) {
        self.0[kind as usize].retain(|(key, _)| shown(key));
    }
}

#[cfg(test)]
mod tests {
    use genie_core::Region;
    use genie_formats::fields::{Rule, Test};
    use genie_formats::ini;
    use genie_render::features::Mode;
    use genie_render::scene::Hue;
    use genie_render::signal::{Operation, Scale};

    use super::{Entry, Starts, TrackKind};
    use crate::location::Location;
    use crate::saved::SavedTrack;
    use crate::track::{Declared, Grouping, RepeatKey, Splice};

    fn entries(list: &[(&str, &str)]) -> Vec<Entry> {
        list.iter()
            .map(|(key, value)| ((*key).to_owned(), (*value).to_owned()))
            .collect()
    }

    fn track() -> SavedTrack {
        SavedTrack::plain(Location::File("/data/tumor.bam".into()))
    }

    fn kept(kind: TrackKind, track: &SavedTrack) -> Vec<Entry> {
        let mut starts = Starts::default();
        starts.keep(kind, track);
        starts.entries(kind).to_vec()
    }

    #[test]
    fn new_tracks_take_the_look_and_leave_what_belongs_to_one_track() {
        let mut reads = track();
        reads.name = Some("Tumor".to_owned());
        reads.over = Some(1);
        reads.compare = Some((2, Operation::Difference));
        reads.mode = Some(Mode::Squished);
        reads.height = Some(240.4);
        reads.options.mapq = 20;
        reads.options.group = Grouping::Tag(*b"CB");
        reads.plot.consensus = true;
        reads.plot.sashimi = true;
        reads.plot.range = Some(Scale { min: 0.0, max: 9.0 });
        reads.plot.viewpoint = Some(99);
        reads.declared = Some(Declared {
            kind: "bam".to_owned(),
            index: None,
        });
        reads.lift = Some(Location::File("/data/a.chain".into()));
        reads.hidden = true;
        reads.folder = Some("Patient 1".to_owned());
        reads.phase = Some((1, "HG002".to_owned()));
        reads.cells = Some((Location::File("/data/cells.tsv".into()), "type".to_owned()));
        let wanted = entries(&[
            ("mode", "squished"),
            ("height", "240"),
            ("group", "tag CB"),
            ("mapq", "20"),
            ("consensus", "on"),
            ("sashimi", "on"),
        ]);
        assert_eq!(kept(TrackKind::Reads, &reads), wanted);
        assert_eq!(kept(TrackKind::Reads, &track()), Vec::new());
    }

    #[test]
    fn groups_of_one_place_or_one_table_stay_with_their_track() {
        let repeat = RepeatKey::new(Region::between(10, 40), "CAG").unwrap();
        for group in [Grouping::Repeat(repeat), Grouping::Cell] {
            let mut reads = track();
            reads.options.group = group;
            assert_eq!(kept(TrackKind::Reads, &reads), Vec::new(), "{group:?}");
        }
        let mut reads = track();
        reads.splice_with = Some(1);
        assert_eq!(kept(TrackKind::Reads, &reads), Vec::new());
        reads.splice_with = None;
        reads.plot.splicing = Some(Splice::Groups);
        let wanted = entries(&[("splicing", "groups")]);
        assert_eq!(kept(TrackKind::Reads, &reads), wanted);
    }

    #[test]
    fn each_kind_takes_its_own_entries() {
        let mut other = track();
        other.hue = Hue::Purple;
        other.options.contacts.ratio = true;
        other.options.mapq = 20;
        other.filter.rules = vec![Rule {
            label: "IMPACT".to_owned(),
            test: Test::Keep("HIGH".to_owned()),
        }];
        let filter = ("keep", "IMPACT: HIGH");
        let color = ("color", "purple");
        for (kind, wanted) in [
            (TrackKind::Reads, vec![color, ("mapq", "20")]),
            (TrackKind::Genes, vec![color, filter]),
            (TrackKind::Signals, vec![color]),
            (TrackKind::Variants, vec![color, filter]),
            (TrackKind::Contacts, vec![color, ("ratio", "on")]),
        ] {
            assert_eq!(kept(kind, &other), entries(&wanted), "{kind:?}");
        }
    }

    #[test]
    fn the_settings_file_keeps_the_kinds_apart_and_drops_bad_entries() {
        let text = "[new genes]\ncolor = green\nmode = zebra\nheight = NaN\nname = X\n\n\
                    [new signals]\nstyle = line\ncolor = blue\n";
        let mut starts = Starts::default();
        starts.set(TrackKind::Reads, "mapq", Some("10"));
        let document = ini::parse(text).unwrap();
        assert!(Starts::is_in(&document));
        starts.take(&document);
        assert_eq!(
            starts.entries(TrackKind::Genes),
            entries(&[("color", "green")])
        );
        assert_eq!(
            starts.entries(TrackKind::Signals),
            entries(&[("style", "line")])
        );
        assert_eq!(starts.value(TrackKind::Reads, "mapq"), Some("10"));
        let written = ini::Document {
            sections: starts.sections().collect(),
        };
        let mut again = Starts::default();
        again.take(&ini::parse(&ini::write(&written)).unwrap());
        assert_eq!(again, starts);
        // An empty section in an export takes the entries of the other computer out.
        again.take(&ini::parse("[new reads]\n").unwrap());
        assert_eq!(again.value(TrackKind::Reads, "mapq"), None);
    }

    #[test]
    fn an_entry_comes_and_goes_with_its_value() {
        let mut starts = Starts::default();
        let reads = TrackKind::Reads;
        starts.set(reads, "group", Some("phase"));
        starts.set(reads, "group", Some("strand"));
        starts.set(reads, "sashimi", Some("on"));
        assert_eq!(starts.value(reads, "group"), Some("strand"));
        let shown = |key: &str| key == "group";
        assert_eq!(starts.rest(reads, shown), "sashimi");
        starts.forget(reads, shown);
        assert_eq!(starts.entries(reads), entries(&[("group", "strand")]));
        starts.set(reads, "group", None);
        assert_eq!(starts, Starts::default());
    }

    #[test]
    fn the_rest_reads_as_words() {
        let mut variants = track();
        variants.height = Some(90.0);
        variants.choice.group = Some("family".to_owned());
        variants.filter.label = Some("Gene".to_owned());
        variants.filter.rules = vec![Rule {
            label: "AF".to_owned(),
            test: Test::AtMost(0.01),
        }];
        let mut starts = Starts::default();
        starts.keep(TrackKind::Variants, &variants);
        assert!(starts.has_filter(TrackKind::Variants));
        assert!(!starts.has_filter(TrackKind::Genes));
        assert_eq!(
            starts.rest(TrackKind::Variants, |_| false),
            "height 90, AF ≤ 0.01, label Gene, group samples family"
        );
    }
}
