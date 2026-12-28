//! The table of the settings. A new setting needs one row here. The settings file, the settings
//! window, its search and its resets, the export and the import all use this table.

use std::path::{Path, PathBuf};
use std::sync::LazyLock;

use genie_core::Counting;
use genie_core::codon::Code;
use genie_render::scene::Hue;

use crate::saved::{self, HUES};
use crate::theme::Appearance;

use super::starts::TrackKind;
use super::{Density, Drag, NamePlace, Rgb, Scheme, Settings, Start, Wheel};

pub const GNOMAD: &str = "gnomad";
pub const ALPHAMISSENSE: &str = "alphamissense";
pub const GTEX: &str = "gtex";
/// The word for the accent without a hue.
pub const GRAY: &str = "gray";
/// The choice that shows the own colors of the bases.
const OWN: (&str, &str) = ("bases", "own");
/// The choice that gives the names of the tracks a column.
const LEFT: (&str, &str) = ("names", "left");
/// The choice that shows the cards of what is under the pointer.
const CARDS: (&str, &str) = ("cards", "on");
/// The choice that opens a genome at the start.
const GENOME: (&str, &str) = ("start", "genome");
/// The setting of the folder of the cache.
pub const FOLDER: &str = "cache-folder";
/// The genomes of the start view with their labels.
const GENOMES: &[(&str, &str)] = &[
    ("hg38", "hg38"),
    ("hg19", "hg19"),
    ("hs1", "T2T"),
    ("mm39", "mm39"),
    ("mm10", "mm10"),
    ("rn7", "rn7"),
    ("danRer11", "danRer11"),
    ("dm6", "dm6"),
    ("ce11", "ce11"),
    ("sacCer3", "sacCer3"),
];

/// The settings of a new genie.
static FIRST: LazyLock<Settings> = LazyLock::new(Settings::default);

/// A section of the settings window.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Group {
    #[default]
    Look,
    Show,
    Reads,
    Genes,
    Signals,
    Variants,
    Contacts,
    Mouse,
    Keys,
    Files,
    Web,
}

impl Group {
    pub const ALL: [Self; 11] = [
        Self::Look,
        Self::Show,
        Self::Reads,
        Self::Genes,
        Self::Signals,
        Self::Variants,
        Self::Contacts,
        Self::Mouse,
        Self::Keys,
        Self::Files,
        Self::Web,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Self::Look => "Look",
            Self::Show => "View",
            Self::Reads => "Reads",
            Self::Genes => "Genes",
            Self::Signals => "Signals",
            Self::Variants => "Variants",
            Self::Contacts => "Hi-C",
            Self::Mouse => "Mouse",
            Self::Keys => "Keys",
            Self::Files => "Start and files",
            Self::Web => "Web services",
        }
    }

    pub fn rows(self) -> impl Iterator<Item = &'static Row> {
        ROWS.iter().filter(move |row| row.group == self)
    }

    /// True when the labels of the section need its name. The kinds of tracks share their labels,
    /// and the labels of the keys are actions.
    fn is_named(self) -> bool {
        use Group::{Contacts, Genes, Keys, Reads, Signals, Variants};
        matches!(self, Reads | Genes | Signals | Variants | Contacts | Keys)
    }
}

/// The numbers that a setting takes, with the step of its buttons and its unit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Range {
    pub least: u16,
    pub most: u16,
    pub step: u16,
    pub unit: &'static str,
}

impl Range {
    fn has(self, number: u16) -> bool {
        (self.least..=self.most).contains(&number)
    }

    /// The next multiple of the step over or under a number, or nothing at the end of the range.
    pub fn next(self, number: u16, up: bool) -> Option<u16> {
        let next = if up {
            (number / self.step)
                .saturating_add(1)
                .saturating_mul(self.step)
        } else {
            number.saturating_sub(1) / self.step * self.step
        };
        Some(next.clamp(self.least, self.most)).filter(|next| *next != number)
    }
}

/// How the settings window shows a setting, and which values the setting takes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Switch,
    /// One of a few words of the settings file, each with its label.
    Choice(&'static [(&'static str, &'static str)]),
    Number(Range),
    /// One of the colors of tracks.
    Hue,
    /// Gray or one of the colors of tracks.
    Accent,
    /// Any color, as six hex digits.
    Color,
    /// The keys of a command, with the part of the section that has the command.
    Keys(&'static str),
    /// The entries of the new tracks of a kind that have no row, as words.
    Rest,
    /// The folder of the cache, with a button that picks another one.
    Folder,
    /// The size of the cache, with a button that clears it.
    Cache,
    /// The version of genie, with a button that checks for a newer one.
    Version,
}

/// A value of a setting as text, as the settings file has it.
trait Value: Sized {
    fn read(text: &str) -> Option<Self>;
    fn text(&self) -> String;
}

impl Value for bool {
    fn read(text: &str) -> Option<Self> {
        match text {
            "on" => Some(true),
            "off" => Some(false),
            _ => None,
        }
    }

    fn text(&self) -> String {
        if *self { "on" } else { "off" }.to_owned()
    }
}

impl Value for u16 {
    fn read(text: &str) -> Option<Self> {
        text.trim().parse().ok()
    }

    fn text(&self) -> String {
        self.to_string()
    }
}

impl Value for Rgb {
    fn read(text: &str) -> Option<Self> {
        Self::read(text)
    }

    fn text(&self) -> String {
        let [red, green, blue] = self.0;
        format!("{red:02X}{green:02X}{blue:02X}")
    }
}

impl Value for Option<Hue> {
    fn read(text: &str) -> Option<Self> {
        if text == GRAY {
            return Some(None);
        }
        saved::find(&HUES, text).map(Some)
    }

    fn text(&self) -> String {
        self.map_or(GRAY, |hue| saved::name(&HUES, hue)).to_owned()
    }
}

impl Value for Option<PathBuf> {
    fn read(text: &str) -> Option<Self> {
        if text.is_empty() {
            return Some(None);
        }
        let path = Path::new(text);
        path.is_absolute().then(|| Some(path.to_owned()))
    }

    fn text(&self) -> String {
        let path = self.as_ref().map(|path| path.display().to_string());
        path.unwrap_or_default()
    }
}

/// The words of the values of an enum in the settings file.
macro_rules! words {
    ($kind:ty { $($variant:ident => $word:literal),+ $(,)? }) => {
        impl Value for $kind {
            fn read(text: &str) -> Option<Self> {
                match text {
                    $($word => Some(Self::$variant),)+
                    _ => None,
                }
            }

            fn text(&self) -> String {
                match self {
                    $(Self::$variant => $word,)+
                }
                .to_owned()
            }
        }
    };
}

words!(Appearance { System => "system", Light => "light", Dark => "dark" });
words!(Density { Compact => "compact", Comfortable => "comfortable" });
words!(Scheme { Safe => "safe", Igv => "igv", Own => "own" });
words!(NamePlace { Lanes => "lanes", Left => "left", Hidden => "hidden" });
words!(Counting { One => "1", Zero => "0" });
words!(Code {
    Vertebrate => "vertebrate",
    Invertebrate => "invertebrate",
    Yeast => "yeast",
    Standard => "standard",
});
words!(Wheel { Scroll => "scroll", Zoom => "zoom" });
words!(Drag { Move => "move", Select => "select" });
words!(Start { View => "view", Session => "session", Genome => "genome" });

type Read = fn(&Settings) -> String;
type Write = fn(&mut Settings, &str) -> bool;

/// How a row reads and writes a field of the settings.
macro_rules! field {
    ($($name:ident).+) => {
        (
            |settings: &Settings| Value::text(&settings.$($name).+),
            |settings: &mut Settings, text: &str| {
                let value = Value::read(text);
                let known = value.is_some();
                if let Some(value) = value {
                    settings.$($name).+ = value;
                }
                known
            },
        )
    };
}

/// The row of the own color of a base, with its place in the colors.
macro_rules! base {
    ($key:literal, $label:literal, $place:literal) => {
        Row {
            needs: Some(OWN),
            ..row(
                $key,
                Group::Look,
                ($label, "Six hex digits, such as 009E73."),
                Kind::Color,
                (
                    |settings: &Settings| Value::text(&settings.colors.own[$place]),
                    |settings: &mut Settings, text: &str| {
                        let color = Rgb::read(text);
                        if let Some(color) = color {
                            settings.colors.own[$place] = color;
                        }
                        color.is_some()
                    },
                ),
            )
        }
    };
}

/// A row for the keys of a command, in a part of their section.
macro_rules! keys {
    ($key:literal, $part:expr, $label:literal, $about:literal) => {
        row(
            $key,
            Group::Keys,
            ($label, $about),
            Kind::Keys($part),
            (
                |settings: &Settings| settings.keys.value($key),
                |settings: &mut Settings, text: &str| settings.keys.set($key, text),
            ),
        )
    };
}

const MOVES: &str = "Move and zoom";
const PLACES: &str = "Go to";
const PANELS: &str = "Panels and annotations";
const REVIEW: &str = "Review of variants";
const WORK: &str = "Files and work";
const WINDOW: &str = "Window";

/// The settings whose label says enough. The window does not show their words, and the manual does.
const PLAIN: &[&str] = &[
    "theme",
    "ruler",
    "read-height",
    "squished-height",
    "coverage-height",
    "zoom-speed",
    "cache",
    "version",
    "Reads mode",
    "Reads duplicates",
    "Reads clips",
    "Reads secondary",
    "Reads supplementary",
    "Genes mode",
    "Genes color",
    "Signals style",
    "Signals color",
    "Signals height",
    "Variants mode",
    "Contacts height",
];

/// For a row that shows something and has no value.
const NO_VALUE: (Read, Write) = (|_| String::new(), |_, _| false);

/// How the rows of a track show, with the choice of genie first.
const MODES: Kind = Kind::Choice(&[
    ("auto", "Automatic"),
    ("expanded", "Expanded"),
    ("squished", "Squished"),
    ("collapsed", "Collapsed"),
]);

/// The heights of a track.
const HEIGHT: Kind = number(20, 600, 10, "px");

/// A row for an entry of the new tracks of a kind. Its first value is the one of a track
/// without the entry.
macro_rules! start {
    ($kind:ident $key:literal = $first:literal, $label:literal, $about:literal, $control:expr) => {
        Row {
            key: concat!(stringify!($kind), " ", $key),
            group: Group::$kind,
            label: $label,
            about: $about,
            kind: $control,
            entry: Some((TrackKind::$kind, $key)),
            needs: None,
            read: |settings| {
                let value = settings.starts.value(TrackKind::$kind, $key);
                value.unwrap_or($first).to_owned()
            },
            write: |settings, text| {
                let value = (text != $first).then_some(text);
                settings.starts.set(TrackKind::$kind, $key, value);
                true
            },
        }
    };
}

/// The row for the entries of the new tracks of a kind that have no row of their own.
macro_rules! rest {
    ($kind:ident) => {
        Row {
            key: concat!(stringify!($kind), " rest"),
            group: Group::$kind,
            label: "Other settings",
            about: "More that \"Use for new tracks\" in the menu of a track kept.",
            kind: Kind::Rest,
            entry: Some((TrackKind::$kind, "")),
            needs: None,
            read: |settings| {
                let shown = |key: &str| has_row(TrackKind::$kind, key);
                settings.starts.rest(TrackKind::$kind, shown)
            },
            write: |settings, _| {
                let shown = |key: &str| has_row(TrackKind::$kind, key);
                settings.starts.forget(TrackKind::$kind, shown);
                true
            },
        }
    };
}

/// Whether an entry of the new tracks of a kind has a row of its own.
fn has_row(kind: TrackKind, key: &str) -> bool {
    ROWS.iter().any(|row| row.entry == Some((kind, key)))
}

/// A setting, or another row of the settings window.
#[derive(Debug, Clone, Copy)]
pub struct Row {
    /// The name in the settings file.
    pub key: &'static str,
    pub group: Group,
    pub label: &'static str,
    /// What the setting changes.
    pub about: &'static str,
    pub kind: Kind,
    /// The entry that the setting gives new tracks, with their kind. The settings file has these
    /// entries in sections of their own.
    pub entry: Option<(TrackKind, &'static str)>,
    /// The setting and the value that this row needs to show.
    needs: Option<(&'static str, &'static str)>,
    read: Read,
    write: Write,
}

const fn row(
    key: &'static str,
    group: Group,
    (label, about): (&'static str, &'static str),
    kind: Kind,
    (read, write): (Read, Write),
) -> Row {
    Row {
        key,
        group,
        label,
        about,
        kind,
        entry: None,
        needs: None,
        read,
        write,
    }
}

const fn number(least: u16, most: u16, step: u16, unit: &'static str) -> Kind {
    Kind::Number(Range {
        least,
        most,
        step,
        unit,
    })
}

pub const ROWS: &[Row] = &[
    row(
        "theme",
        Group::Look,
        ("Theme", "The colors of the window."),
        Kind::Choice(&[("system", "System"), ("light", "Light"), ("dark", "Dark")]),
        field!(appearance),
    ),
    row(
        "scale",
        Group::Look,
        ("UI scale", "The size of everything in the window."),
        number(70, 200, 10, "%"),
        field!(scale),
    ),
    row(
        "accent",
        Group::Look,
        (
            "Accent color",
            "The color of the main buttons and of selections.",
        ),
        Kind::Accent,
        field!(colors.accent),
    ),
    row(
        OWN.0,
        Group::Look,
        ("Colors of the bases", "The colors of A, C, G, T and N."),
        Kind::Choice(&[
            ("safe", "Color-blind safe"),
            ("igv", "IGV"),
            (OWN.1, "Your own"),
        ]),
        field!(colors.scheme),
    ),
    base!("base-a", "Color of A", 0),
    base!("base-c", "Color of C", 1),
    base!("base-g", "Color of G", 2),
    base!("base-t", "Color of T", 3),
    base!("base-n", "Color of N", 4),
    row(
        "label-size",
        Group::Look,
        (
            "Label size",
            "The size of the names of tracks and features, and of the ranges of values.",
        ),
        number(8, 16, 1, "px"),
        field!(labels.size),
    ),
    row(
        "ruler-size",
        Group::Look,
        ("Ruler text", "The size of the positions on the ruler."),
        number(9, 16, 1, "px"),
        field!(labels.ruler),
    ),
    row(
        LEFT.0,
        Group::Look,
        (
            "Track names",
            "Where the names show. Hidden names show while the pointer is on the track.",
        ),
        Kind::Choice(&[
            ("lanes", "On the tracks"),
            (LEFT.1, "At the left"),
            ("hidden", "Hidden"),
        ]),
        field!(labels.names),
    ),
    Row {
        needs: Some(LEFT),
        ..row(
            "names-width",
            Group::Look,
            (
                "Width of the names",
                "The width of the column of the names at the left.",
            ),
            number(60, 300, 20, "px"),
            field!(labels.column),
        )
    },
    row(
        "density",
        Group::Look,
        ("Density", "The space over and under the data of a track."),
        Kind::Choice(&[("compact", "Compact"), ("comfortable", "Comfortable")]),
        field!(density),
    ),
    row(
        "motion",
        Group::Look,
        (
            "Motion",
            "The view glides when you move and zoom with the keys.",
        ),
        Kind::Switch,
        field!(motion),
    ),
    row(
        "band",
        Group::Show,
        (
            "Chromosome band",
            "The strip at the top with the whole chromosome, its bands and the place of the view.",
        ),
        Kind::Switch,
        field!(show.band),
    ),
    row(
        "ruler",
        Group::Show,
        ("Ruler", "The positions over the tracks."),
        Kind::Switch,
        field!(show.ruler),
    ),
    row(
        "grid",
        Group::Show,
        (
            "Grid lines",
            "Lines through the tracks at the positions of the ruler.",
        ),
        Kind::Switch,
        field!(show.grid),
    ),
    row(
        "center",
        Group::Show,
        (
            "Center line",
            "A line through the tracks at the middle of the view.",
        ),
        Kind::Switch,
        field!(show.center),
    ),
    row(
        CARDS.0,
        Group::Show,
        (
            "Cards under the pointer",
            "What is under the pointer shows in a card. A click opens the card in both cases.",
        ),
        Kind::Switch,
        field!(show.cards),
    ),
    Row {
        needs: Some(CARDS),
        ..row(
            "card-delay",
            Group::Show,
            (
                "Card delay",
                "The time that the pointer stays on something before its card shows.",
            ),
            number(0, 2_000, 100, "ms"),
            field!(show.delay),
        )
    },
    Row {
        needs: Some(CARDS),
        ..row(
            "card-fields",
            Group::Show,
            (
                "Fields in a card",
                "The number of fields in a card under the pointer. An open card has all fields.",
            ),
            number(0, 40, 1, ""),
            field!(show.fields),
        )
    },
    row(
        "count-from",
        Group::Show,
        (
            "First base",
            "The number of the first base of a chromosome in the positions on the screen.",
        ),
        Kind::Choice(&[("1", "1"), ("0", "0")]),
        field!(show.counting),
    ),
    row(
        "mitochondria",
        Group::Show,
        (
            "Mitochondrial code",
            "The genetic code of the genes on the mitochondrial chromosome, such as chrM.",
        ),
        Kind::Choice(&[
            ("vertebrate", "Vertebrate"),
            ("invertebrate", "Invertebrate"),
            ("yeast", "Yeast"),
            ("standard", "Standard"),
        ]),
        field!(show.mitochondria),
    ),
    row(
        "read-span",
        Group::Reads,
        (
            "Widest view",
            "genie loads reads when the view is this wide or less.",
        ),
        number(1, 500, 10, "kb"),
        field!(reads.span),
    ),
    row(
        "coverage-height",
        Group::Reads,
        (
            "Coverage height",
            "The height of the coverage over the reads.",
        ),
        number(16, 200, 4, "px"),
        field!(reads.coverage),
    ),
    row(
        "coverage-share",
        Group::Reads,
        (
            "Colors in the coverage",
            "The share of other bases from which the coverage shows the colors of the bases.",
        ),
        number(1, 50, 5, "%"),
        field!(reads.share),
    ),
    row(
        "read-height",
        Group::Reads,
        ("Row height", "The height of an expanded row of reads."),
        number(4, 24, 1, "px"),
        field!(reads.row),
    ),
    row(
        "squished-height",
        Group::Reads,
        ("Squished height", "The height of a squished row of reads."),
        number(2, 8, 1, "px"),
        field!(reads.squished),
    ),
    row(
        "indel-length",
        Group::Reads,
        (
            "Shortest indel",
            "Insertions and deletions that are shorter do not show.",
        ),
        number(1, 1_000, 5, "bp"),
        field!(reads.indel),
    ),
    start!(Reads "mode" = "auto", "Rows", "How a new track shows its reads.", MODES),
    start!(
        Reads "group" = "none",
        "Groups",
        "What a new track puts its reads in groups by.",
        Kind::Choice(&[("none", "None"), ("phase", "Phase"), ("strand", "Strand")])
    ),
    start!(
        Reads "mapq" = "0",
        "Lowest MAPQ",
        "A new track hides the reads with a lower MAPQ.",
        Kind::Choice(&[("0", "0"), ("1", "1"), ("10", "10"), ("20", "20"), ("30", "30")])
    ),
    start!(Reads "duplicates" = "off", "Duplicates", "A new track shows duplicates.", Kind::Switch),
    start!(Reads "clips" = "off", "Soft clips", "A new track shows soft-clipped bases.", Kind::Switch),
    start!(
        Reads "secondary" = "off",
        "Secondary reads",
        "A new track shows secondary alignments.",
        Kind::Switch
    ),
    start!(
        Reads "supplementary" = "on",
        "Supplementary reads",
        "A new track shows supplementary alignments.",
        Kind::Switch
    ),
    start!(
        Reads "failed" = "off",
        "QC-failed reads",
        "A new track shows reads that failed the quality checks.",
        Kind::Switch
    ),
    start!(
        Reads "downsample" = "on",
        "Down-sample",
        "A new track shows a part of the reads where they are deep.",
        Kind::Switch
    ),
    start!(Reads "mates" = "off", "Pairs", "A new track shows the two reads of a pair in one row.", Kind::Switch),
    start!(
        Reads "pairs" = "on",
        "Unusual pairs",
        "A new track colors pairs with an unusual size or direction.",
        Kind::Switch
    ),
    start!(
        Reads "modifications" = "off",
        "Modified bases",
        "A new track colors the modified bases of the reads, such as 5mC.",
        Kind::Switch
    ),
    rest!(Reads),
    start!(Genes "mode" = "auto", "Rows", "How a new track shows its genes or features.", MODES),
    start!(Genes "color" = "blue", "Color", "The color of a new track.", Kind::Hue),
    start!(
        Genes "colors" = "on",
        "Colors of the file",
        "A new track uses the colors that its file gives.",
        Kind::Switch
    ),
    rest!(Genes),
    start!(
        Signals "style" = "bars",
        "Style",
        "How a new track draws its values.",
        Kind::Choice(&[("bars", "Bars"), ("line", "Line")])
    ),
    start!(Signals "color" = "blue", "Color", "The color of a new track.", Kind::Hue),
    start!(Signals "height" = "48", "Height", "The height of a new track.", HEIGHT),
    start!(
        Signals "scale" = "own",
        "Scale",
        "A new track has its own scale, or the scale of all tracks with a shared scale.",
        Kind::Choice(&[("own", "Own"), ("shared", "Shared")])
    ),
    rest!(Signals),
    start!(Variants "mode" = "auto", "Rows", "How a new track shows its genotypes.", MODES),
    rest!(Variants),
    start!(
        Contacts "ratio" = "off",
        "Observed/expected",
        "A new track shows the contacts over the contacts that their distance predicts.",
        Kind::Switch
    ),
    start!(
        Contacts "normalization" = "auto",
        "Normalization",
        "A new track uses this normalization when its file has it.",
        Kind::Choice(&[
            ("auto", "Automatic"),
            ("NONE", "None"),
            ("VC", "VC"),
            ("VC_SQRT", "VC_SQRT"),
            ("KR", "KR"),
            ("SCALE", "SCALE"),
        ])
    ),
    start!(Contacts "height" = "160", "Height", "The height of a new track.", HEIGHT),
    rest!(Contacts),
    row(
        "wheel",
        Group::Mouse,
        (
            "Wheel",
            "What the wheel does on the tracks. With Ctrl or Cmd it does the other one.",
        ),
        Kind::Choice(&[("scroll", "Scroll"), ("zoom", "Zoom")]),
        field!(mouse.wheel),
    ),
    row(
        "zoom-speed",
        Group::Mouse,
        ("Zoom speed", "How much a turn of the wheel zooms."),
        number(25, 400, 25, "%"),
        field!(mouse.speed),
    ),
    row(
        "drag",
        Group::Mouse,
        (
            "Drag",
            "A drag on the tracks moves the view or zooms to a range. With Ctrl or Cmd it does the other one.",
        ),
        Kind::Choice(&[("move", "Move"), ("select", "Zoom to a range")]),
        field!(mouse.drag),
    ),
    keys!(
        "key-left",
        MOVES,
        "Move left",
        "Moves a quarter of the view to the left."
    ),
    keys!(
        "key-right",
        MOVES,
        "Move right",
        "Moves a quarter of the view to the right."
    ),
    keys!(
        "key-page-left",
        MOVES,
        "Page left",
        "Moves a full view to the left."
    ),
    keys!(
        "key-page-right",
        MOVES,
        "Page right",
        "Moves a full view to the right."
    ),
    keys!("key-zoom-in", MOVES, "Zoom in", "Shows half of the view."),
    keys!(
        "key-zoom-out",
        MOVES,
        "Zoom out",
        "Shows two times as much."
    ),
    keys!(
        "key-chromosome",
        MOVES,
        "Show the whole chromosome",
        "Zooms out to the whole chromosome."
    ),
    keys!(
        "key-genome",
        MOVES,
        "Show the whole genome",
        "Shows all main chromosomes side by side."
    ),
    keys!("key-back", PLACES, "Go back", "Goes back to the last view."),
    keys!(
        "key-forward",
        PLACES,
        "Go forward",
        "Goes forward again after you went back."
    ),
    keys!(
        "key-locus",
        PLACES,
        "Go to a locus or a name",
        "Selects the text of the locus box, so that you can type a place."
    ),
    keys!(
        "key-find",
        PLACES,
        "Find a sequence",
        "Opens the search for a sequence in the reference."
    ),
    keys!(
        "key-next",
        PLACES,
        "Next feature",
        "Goes to the next feature or variant of the track under the pointer."
    ),
    keys!(
        "key-previous",
        PLACES,
        "Previous feature",
        "Goes to the previous feature or variant of the track under the pointer."
    ),
    keys!(
        "key-card",
        PLACES,
        "Open the card in the center",
        "Opens the card of the feature or the variant in the center of the view."
    ),
    keys!(
        "key-add-region",
        PANELS,
        "Add the view to the regions",
        "Keeps the place of the view as a region in the annotations."
    ),
    keys!(
        "key-regions",
        PANELS,
        "Show the annotations",
        "Shows the panel with the annotations, or hides it."
    ),
    keys!(
        "key-annotate",
        PANELS,
        "Add labels to the tracks",
        "Shows the bar for regions, texts, arrows and brackets, or hides it."
    ),
    keys!(
        "key-tracks",
        PANELS,
        "Show the tracks panel",
        "Shows the panel with all tracks, or hides it."
    ),
    keys!(
        "key-true",
        REVIEW,
        "Mark as true",
        "Marks the variant in review as true."
    ),
    keys!(
        "key-false",
        REVIEW,
        "Mark as false",
        "Marks the variant in review as false."
    ),
    keys!(
        "key-unsure",
        REVIEW,
        "Mark as not sure",
        "Marks the variant in review as not sure."
    ),
    keys!(
        "key-next-variant",
        REVIEW,
        "Next variant",
        "Goes to the next variant in review."
    ),
    keys!(
        "key-previous-variant",
        REVIEW,
        "Previous variant",
        "Goes to the previous variant in review."
    ),
    keys!(
        "key-open",
        WORK,
        "Open a file",
        "Opens a file of this computer."
    ),
    keys!(
        "key-open-url",
        WORK,
        "Open a URL",
        "Opens a file of the web."
    ),
    keys!(
        "key-save",
        WORK,
        "Save the session",
        "Saves the tracks and the view in a file."
    ),
    keys!(
        "key-export",
        WORK,
        "Export an image",
        "Saves the view as an image or as a file for the web viewer."
    ),
    keys!(
        "key-copy",
        WORK,
        "Copy",
        "Copies the locus, or the text of an open card."
    ),
    keys!(
        "key-undo",
        WORK,
        "Undo",
        "Undoes the last work on tracks or regions."
    ),
    keys!("key-redo", WORK, "Redo", "Does the last undone work again."),
    keys!(
        "key-palette",
        WINDOW,
        "Find an action",
        "Opens a list of all actions with a search."
    ),
    keys!(
        "key-settings",
        WINDOW,
        "Open the settings",
        "Opens the settings window, or closes it."
    ),
    keys!(
        "key-help",
        WINDOW,
        "Show all keys",
        "Opens the list of keys and mouse actions."
    ),
    keys!(
        "key-grid",
        WINDOW,
        "Show the grid lines",
        "Shows the lines at the positions of the ruler, or hides them."
    ),
    keys!(
        "key-center",
        WINDOW,
        "Show the center line",
        "Shows the line at the middle of the view, or hides it."
    ),
    keys!(
        "key-theme",
        WINDOW,
        "Change the theme",
        "Goes to the next theme."
    ),
    row(
        GENOME.0,
        Group::Files,
        (
            "At the start",
            "What genie opens when you start it without a file.",
        ),
        Kind::Choice(&[
            ("view", "Start view"),
            ("session", "Last session"),
            (GENOME.1, "A genome"),
        ]),
        field!(files.start),
    ),
    Row {
        needs: Some(GENOME),
        ..row(
            "start-genome",
            Group::Files,
            ("Genome", "The genome that opens at the start."),
            Kind::Choice(GENOMES),
            (
                |settings: &Settings| settings.files.genome.to_owned(),
                |settings: &mut Settings, text: &str| {
                    let known = GENOMES.iter().find(|(id, _)| *id == text);
                    if let Some((id, _)) = known {
                        settings.files.genome = id;
                    }
                    known.is_some()
                },
            ),
        )
    },
    row(
        FOLDER,
        Group::Files,
        (
            "Cache folder",
            "Where genie keeps indexes, copies and genomes.",
        ),
        Kind::Folder,
        field!(files.folder),
    ),
    row(
        "cache",
        Group::Files,
        (
            "Cache",
            "The size of the indexes and copies that genie keeps.",
        ),
        Kind::Cache,
        NO_VALUE,
    ),
    row(
        "cache-limit",
        Group::Files,
        (
            "Cache limit",
            "Over this size, genie removes what you used longest ago. 0 is no limit.",
        ),
        number(0, 1_000, 5, "GB"),
        field!(files.limit),
    ),
    row(
        "requests",
        Group::Files,
        (
            "Requests at one time",
            "The number of requests to one server at one time.",
        ),
        number(1, 8, 1, ""),
        field!(files.requests),
    ),
    row(
        GNOMAD,
        Group::Web,
        (
            "gnomAD",
            "An open card asks gnomAD about its variant or its gene.",
        ),
        Kind::Switch,
        field!(gnomad),
    ),
    row(
        ALPHAMISSENSE,
        Group::Web,
        (
            "AlphaMissense",
            "An open card reads the AlphaMissense score of its variant from UCSC.",
        ),
        Kind::Switch,
        field!(missense),
    ),
    row(
        GTEX,
        Group::Web,
        ("GTEx", "An open card asks GTEx where its gene is active."),
        Kind::Switch,
        field!(gtex),
    ),
    row(
        "port",
        Group::Web,
        (
            "Commands",
            "Programs on this computer control genie through port 60151.",
        ),
        Kind::Switch,
        field!(port),
    ),
    row(
        "updates",
        Group::Web,
        (
            "Updates",
            "genie asks GitHub for a newer release at the start, once a day.",
        ),
        Kind::Switch,
        field!(updates),
    ),
    row(
        "version",
        Group::Web,
        ("Version", "The version that you use now."),
        Kind::Version,
        NO_VALUE,
    ),
];

impl Row {
    pub fn value(&self, settings: &Settings) -> String {
        (self.read)(settings)
    }

    /// Gives the setting a value. Returns false, and changes nothing, for text that is no value
    /// of this setting.
    pub fn set(&self, settings: &mut Settings, text: &str) -> bool {
        self.takes(text) && (self.write)(settings, text)
    }

    fn takes(&self, text: &str) -> bool {
        match self.kind {
            Kind::Switch => bool::read(text).is_some(),
            Kind::Choice(choices) => choices.iter().any(|(word, _)| *word == text),
            Kind::Number(range) => u16::read(text).is_some_and(|number| range.has(number)),
            Kind::Hue => HUES.iter().any(|(word, _)| *word == text),
            Kind::Accent => Option::<Hue>::read(text).is_some(),
            Kind::Color => Rgb::read(text).is_some(),
            Kind::Rest => text.is_empty(),
            // These read their text themselves.
            Kind::Keys(_) | Kind::Folder => true,
            Kind::Cache | Kind::Version => false,
        }
    }

    /// True for a row that has a value in the settings file.
    pub fn has_value(&self) -> bool {
        !matches!(self.kind, Kind::Cache | Kind::Version)
    }

    /// True when the window shows the words about the setting under its label.
    pub fn has_words(&self) -> bool {
        !matches!(self.kind, Kind::Keys(_)) && !PLAIN.contains(&self.key)
    }

    /// True when the window shows the row with these settings.
    pub fn is_shown(&self, settings: &Settings) -> bool {
        self.needs.is_none_or(|(key, value)| {
            find(key).is_some_and(|needed| needed.value(settings) == value)
        })
    }

    /// True when the value is different from the value of a new genie.
    pub fn is_changed(&self, settings: &Settings) -> bool {
        self.value(settings) != self.value(&FIRST)
    }

    /// The value in the words of the settings window.
    pub fn words(&self, settings: &Settings) -> String {
        let value = self.value(settings);
        match self.kind {
            Kind::Switch if value == "on" => "On".to_owned(),
            Kind::Switch => "Off".to_owned(),
            Kind::Choice(choices) => {
                let choice = choices.iter().find(|(word, _)| *word == value.as_str());
                choice.map_or(value, |(_, label)| (*label).to_owned())
            }
            Kind::Number(range) => format!("{value} {}", range.unit).trim().to_owned(),
            Kind::Rest if value.is_empty() => "Nothing".to_owned(),
            _ => value,
        }
    }

    /// The label, with the name of the section when the label needs it.
    pub fn name(&self) -> String {
        if self.group.is_named() {
            format!("{} ({})", self.label, self.group.label())
        } else {
            self.label.to_owned()
        }
    }

    /// The words that a search finds.
    fn text(&self, settings: &Settings) -> String {
        let mut words = [self.group.label(), self.label, self.about].join(" ");
        match self.kind {
            Kind::Choice(choices) => {
                for (_, label) in choices {
                    words = format!("{words} {label}");
                }
            }
            Kind::Keys(_) => {
                words = format!("{words} {}", settings.keys.words(self.key).join(" "));
            }
            _ => {}
        }
        words.to_lowercase()
    }
}

pub fn find(key: &str) -> Option<&'static Row> {
    ROWS.iter().find(|row| row.key == key)
}

/// The rows that have each word of a search in their text, their choices, their keys or their
/// section.
pub fn found(query: &str, settings: &Settings) -> Vec<&'static Row> {
    let words: Vec<String> = query.split_whitespace().map(str::to_lowercase).collect();
    ROWS.iter()
        .filter(|row| {
            let text = row.text(settings);
            words.iter().all(|word| text.contains(word.as_str()))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::{GENOMES, Group, HUES, Kind, ROWS, Range, Row, TrackKind, find, found};
    use crate::settings::Settings;
    use crate::shortcuts::SHORTCUTS;

    const MANUAL: &str = include_str!("../../../../README.md");

    /// The value of a new genie as the manual gives it.
    fn first(row: &Row) -> String {
        let value = row.value(&Settings::default());
        match row.kind {
            Kind::Switch if value == "on" => "On".to_owned(),
            Kind::Switch => "Off".to_owned(),
            Kind::Choice(choices) => choices
                .iter()
                .find(|(word, _)| *word == value)
                .map(|(_, label)| (*label).to_owned())
                .unwrap_or_default(),
            Kind::Number(range) => format!("{value} {}", range.unit).trim().to_owned(),
            Kind::Hue => "Blue".to_owned(),
            Kind::Accent => "Gray".to_owned(),
            Kind::Color => value,
            Kind::Keys(_) if value.is_empty() => "None".to_owned(),
            Kind::Keys(_) => value.replace(' ', " or "),
            Kind::Folder => "The cache folder of the system".to_owned(),
            Kind::Rest | Kind::Cache | Kind::Version => "–".to_owned(),
        }
    }

    /// The part of the manual about a section.
    fn table(group: Group) -> String {
        let heading = "| Setting | What it does | First value |\n| --- | --- | --- |";
        let mut lines = vec![format!("### {}\n\n{heading}", group.label())];
        for row in group.rows() {
            let (label, about) = (row.label, row.about.trim_end_matches('.'));
            lines.push(format!("| {label} | {about} | {} |", first(row)));
        }
        lines.join("\n")
    }

    #[test]
    fn the_manual_has_each_setting_with_its_words() {
        let manual = MANUAL.replace("\r\n", "\n");
        let tables = Group::ALL.map(table);
        let wanted = tables.join("\n\n");
        for table in &tables {
            assert!(manual.contains(table), "The manual needs:\n\n{wanted}\n");
        }
    }

    #[test]
    fn the_settings_without_words_in_the_window_are_in_the_table() {
        for key in super::PLAIN {
            assert!(super::find(key).is_some(), "{key}");
        }
    }

    fn keys(query: &str) -> Vec<&'static str> {
        let rows = found(query, &Settings::default());
        rows.into_iter().map(|row| row.key).collect()
    }

    #[test]
    fn each_setting_has_its_own_key_its_words_and_a_good_default() {
        let defaults = Settings::default();
        for (place, row) in ROWS.iter().enumerate() {
            let before = &ROWS[..place];
            assert!(before.iter().all(|other| other.key != row.key), "{row:?}");
            let twin = |other: &&Row| other.group == row.group && other.label == row.label;
            assert!(before.iter().find(twin).is_none(), "{row:?}");
            assert!(row.about.ends_with('.'), "{row:?}");
            if row.has_value() {
                let value = row.value(&defaults);
                assert!(row.set(&mut defaults.clone(), &value), "{row:?} {value}");
                assert!(!row.is_changed(&defaults), "{row:?}");
            }
            assert!(!row.set(&mut defaults.clone(), "no such value"), "{row:?}");
        }
    }

    #[test]
    fn each_section_has_settings_and_the_rows_stand_in_its_order() {
        let groups: Vec<Group> = ROWS.iter().map(|row| row.group).collect();
        let places: Vec<usize> = groups
            .iter()
            .map(|group| Group::ALL.iter().position(|known| known == group).unwrap())
            .collect();
        assert!(places.is_sorted(), "{groups:?}");
        assert!(Group::ALL.iter().all(|group| group.rows().count() > 0));
    }

    #[test]
    fn a_search_needs_each_of_its_words() {
        assert_eq!(keys("ui scale"), ["scale"]);
        assert_eq!(keys("hi-c height"), ["Contacts height"]);
        assert_eq!(keys("DARK"), ["theme"]);
        assert_eq!(keys("web gene"), ["gnomad", "gtex"]);
        assert_eq!(keys("scale zebra"), Vec::<&str>::new());
        assert_eq!(keys(" ").len(), ROWS.len());
        assert_eq!(find("ruler").map(|row| row.label), Some("Ruler"));
        assert!(find("rule").is_none());
    }

    #[test]
    fn a_search_finds_the_keys_that_a_command_has_now() {
        let mut settings = Settings::default();
        let f12 = |settings: &Settings| {
            let rows = found("keys f12", settings);
            rows.iter().map(|row| row.key).collect::<Vec<_>>()
        };
        assert_eq!(f12(&settings), Vec::<&str>::new());
        assert!(settings.set("key-genome", "Shift+F12"));
        assert_eq!(f12(&settings), ["key-genome"]);
        assert!(keys("shift+left").contains(&"key-page-left"));
    }

    /// Each command with keys has a row, and the parts of the section stand together.
    #[test]
    fn the_rows_of_the_keys_follow_the_commands() {
        let rows: Vec<&Row> = Group::Keys.rows().collect();
        let commands = SHORTCUTS.iter().map(|shortcut| shortcut.key);
        assert_eq!(
            rows.iter().map(|row| row.key).collect::<Vec<_>>(),
            commands.collect::<Vec<_>>()
        );
        let mut parts: Vec<Kind> = rows.iter().map(|row| row.kind).collect();
        parts.dedup();
        assert_eq!(parts.len(), 6, "{parts:?}");
        let name = find("key-zoom-in").map(Row::name);
        assert_eq!(name.as_deref(), Some("Zoom in (Keys)"));
    }

    #[test]
    fn the_start_offers_the_genomes_of_the_start_view() {
        let known = crate::genome::all();
        let names = known.iter();
        let names: Vec<(&str, &str)> = names
            .map(|genome| (genome.id.as_str(), genome.label.as_str()))
            .collect();
        assert_eq!(GENOMES, names);
        let mut settings = Settings::default();
        let row = find("start-genome").unwrap();
        assert!(!row.is_shown(&settings));
        assert!(settings.set("start", "genome") && settings.set("start-genome", "dm6"));
        assert!(row.is_shown(&settings) && !settings.set("start-genome", "dm3"));
        assert_eq!(settings.files.genome, "dm6");
    }

    #[test]
    fn the_own_colors_show_with_their_choice_alone() {
        let mut settings = Settings::default();
        let row = find("base-g").unwrap();
        assert!(!row.is_shown(&settings));
        settings.set("bases", "own");
        assert!(row.is_shown(&settings));
        for row in ROWS {
            if let Some((key, value)) = row.needs {
                assert!(find(key).unwrap().takes(value), "{row:?}");
            }
        }
    }

    /// The rows name the entries of a session, so a row with a wrong word would do nothing.
    #[test]
    fn each_choice_for_new_tracks_reads_back() {
        for row in ROWS.iter().filter(|row| row.entry.is_some()) {
            let values: Vec<String> = match row.kind {
                Kind::Switch => vec!["on".to_owned(), "off".to_owned()],
                Kind::Choice(choices) => {
                    choices.iter().map(|(word, _)| (*word).to_owned()).collect()
                }
                Kind::Hue => HUES.iter().map(|(word, _)| (*word).to_owned()).collect(),
                Kind::Number(range) => vec![range.least.to_string(), range.most.to_string()],
                _ => Vec::new(),
            };
            for value in values {
                let mut settings = Settings::default();
                assert!(row.set(&mut settings, &value), "{row:?} {value}");
                assert_eq!(row.value(&settings), value, "{row:?}");
                let mut read = Settings::default();
                let _ = read.import(&settings.export());
                assert_eq!(row.value(&read), value, "{row:?}");
            }
        }
    }

    #[test]
    fn the_other_settings_have_the_entries_without_a_row() {
        let mut settings = Settings::default();
        let reads = TrackKind::Reads;
        settings.starts.set(reads, "mapq", Some("10"));
        settings.starts.set(reads, "sashimi", Some("on"));
        let rest = find("Reads rest").unwrap();
        assert_eq!(rest.value(&settings), "sashimi");
        assert!(rest.is_changed(&settings));
        settings.reset("Reads rest");
        assert_eq!(rest.value(&settings), "");
        assert_eq!(settings.starts.value(reads, "mapq"), Some("10"));
        assert_eq!(rest.name(), "Other settings (Reads)");
        let name = |key| find(key).map(Row::name);
        assert_eq!(name("ruler").as_deref(), Some("Ruler"));
        assert_eq!(name("read-height").as_deref(), Some("Row height (Reads)"));
    }

    #[test]
    fn numbers_step_to_the_next_multiple_and_stop_at_the_ends() {
        let range = Range {
            least: 70,
            most: 200,
            step: 10,
            unit: "%",
        };
        assert_eq!(range.next(100, true), Some(110));
        assert_eq!(range.next(100, false), Some(90));
        assert_eq!(range.next(125, true), Some(130));
        assert_eq!(range.next(125, false), Some(120));
        assert_eq!(range.next(200, true), None);
        assert_eq!(range.next(70, false), None);
        let counts = Range {
            least: 1,
            most: 1_000,
            step: 5,
            unit: "bp",
        };
        assert_eq!(counts.next(1, true), Some(5));
        assert_eq!(counts.next(5, false), Some(1));
        assert_eq!(counts.next(1, false), None);
    }
}
