use genie_core::alignment::{
    Alignment, FIRST, MATE_REVERSE, MATE_UNMAPPED, PAIRED, Part, REVERSE, SECOND,
};
use genie_core::association::Association;
use genie_core::interaction::Interaction;
use genie_core::pileup::Junction;
use genie_core::segment::Segment;
use genie_core::signal::Bin;
use genie_core::variant::{Call, Fraction, Variant};
use genie_core::{Counting, Feature, Locus, Region, Span, Strand, grouped};
use genie_formats::fields::{self, Field};
use genie_formats::gtex::{self, Tissue};
pub use genie_render::card::change;
use genie_render::card::{
    EDGE, FIELD_GAP, ITEM_GAP, ITEM_ROW_GAP, LABEL_WIDTH, OFFSET_X, OFFSET_Y, TEXT_SIZE,
    TITLE_SIZE, WIDE, WIDTH, feature_words, genotype, more, short, strand, variant_words,
};
use iced::widget::scrollable::{Direction, Scrollbar};
use iced::widget::{button, column, container, pin, row, scrollable, space, text};
use iced::{Alignment as Align, Element, Length, Point, Size};

use crate::app::{Choice, Message, Owning, Regions};
use crate::context::Context;
use crate::icon::{self, Icon};
use crate::{font, style};

const PADDING: f32 = 8.0;
const BASE_HEIGHT: f32 = 52.0;
const LINE_HEIGHT: f32 = 16.0;
/// The height of the field of a note with the colors under it.
const NOTE_HEIGHT: f32 = 48.0;
/// The height of the button that copies a feature, with the space under it.
const COPY_HEIGHT: f32 = 20.0;
const COPY: &str = "Copy to My features";
const TIP_WIDTH: f32 = 120.0;
const CHARACTER: f32 = 6.0;
const TITLE_CHARACTER: f32 = 7.0;
const WRAP: text::Wrapping = text::Wrapping::WordOrGlyph;
const PART: &str = "Other part";
const CIGAR_LIMIT: usize = 30;

#[derive(Debug, Clone, PartialEq)]
pub enum Detail {
    Feature(Feature),
    Read {
        read: Alignment,
        mate: Option<String>,
        same: bool,
        /// The insertion under the pointer, with its place on the reference and its length.
        insertion: Option<(u64, u32)>,
        /// The name of the epiallele of the read, when its track groups the reads by epiallele.
        epiallele: Option<String>,
    },
    Junction(Junction),
    /// A junction of a read track that shows a splicing difference. It has the names of the two
    /// groups or tracks, and the difference of the junction.
    Splice {
        junction: Junction,
        groups: (String, String),
        difference: genie_core::splicing::Difference,
    },
    Methylation {
        name: String,
        position: u64,
        group: Option<String>,
        counts: Vec<(String, u32, u32)>,
    },
    /// The methylation difference of two groups at a site. It has the modification, the names of
    /// the groups, and the counts, the difference and the test.
    Difference {
        name: String,
        groups: (String, String),
        difference: genie_core::methylation::Difference,
    },
    /// The B-allele frequency of a sample at a site.
    Fraction {
        sample: String,
        fraction: Fraction,
    },
    /// The LD of two variants, with their names, their r², and the span from the first to the
    /// second.
    Ld {
        first: String,
        second: String,
        r2: Option<f32>,
        span: Region,
    },
    /// The coverage of a lane of cell types in a part of the contig. It has the name of the
    /// lane, its number of cells (none without a cell table), and the mean depth there.
    CellLane {
        name: String,
        cells: usize,
        span: Region,
        depth: f64,
    },
    /// A bin of a depth ratio track, and whether its depths come from the reads, else from the
    /// indexes.
    RatioBin {
        bin: genie_core::depth::Bin,
        reads: bool,
    },
    /// A segment of a depth ratio track.
    RatioSegment(genie_core::depth::Segment),
    Variant {
        variant: Variant,
        sample: Option<(String, Call)>,
        /// Lines about the samples. While a field groups the samples, they give the allele
        /// frequency of each group. For a child, they give what the calls of its parents say
        /// about its call.
        groups: Vec<String>,
    },
    Signal {
        span: Region,
        bin: Bin,
        /// The records that a density counts per Mb, for example "variants".
        unit: Option<&'static str>,
        /// What the value is when it is not a value of the file, for example "Log2 ratio".
        measure: Option<&'static str>,
    },
    Match {
        pattern: String,
        span: Region,
        strand: Strand,
        bases: String,
        wrong: usize,
    },
    /// A PCR product of two primers. Its strand is forward when the forward primer is at its left.
    Product {
        forward: String,
        reverse: String,
        span: Region,
        strand: Strand,
        wrong: usize,
    },
    Link(Interaction),
    Segment {
        sample: String,
        segment: Segment,
        /// The name of the value column of the file, for example seg.mean or log2.
        column: String,
    },
    Contact(Pair),
    /// A row of GWAS summary statistics.
    Association {
        association: Association,
        /// The name of the variant in its row, for example its rsID.
        name: String,
    },
    /// What a species of a multiple alignment has on a part of the reference. It has the name of
    /// the species and the lines of the card.
    Species {
        name: String,
        span: Region,
        lines: Vec<String>,
    },
}

/// The gnomAD part of an open card, with the frequencies of a variant or the constraint of a
/// gene.
#[derive(Debug, Clone, PartialEq)]
pub enum Gnomad {
    /// The gnomAD lookup is off. A button turns it on.
    Off,
    /// genie asks gnomAD.
    Asking,
    /// The answer, with a line for each allele. When the variant has one allele, the answer also
    /// has the frequency of each genetic ancestry group.
    Found {
        lines: Vec<String>,
        groups: Vec<(String, String)>,
    },
    /// Why genie has no answer.
    Failed(String),
}

const ASK_GNOMAD: &str = "Ask gnomAD";
const ASKING: &str = "gnomAD: asking…";
const ASK_GTEX: &str = "Ask GTEx";
const ASKING_GTEX: &str = "GTEx: asking…";
/// The tissues that a card shows first.
const TOP: usize = 8;
/// The widths of the name and the value of a tissue, and the width of the longest bar.
const TISSUE_WIDTH: f32 = 152.0;
const AMOUNT_WIDTH: f32 = 44.0;
const LONGEST_BAR: f32 = 88.0;
const BAR_HEIGHT: f32 = 7.0;

/// A small button in the text of a card.
fn small<'a>(words: String, message: Message) -> Element<'a, Message> {
    button(text(words).size(TEXT_SIZE))
        .padding([1, 6])
        .style(style::ghost)
        .on_press(message)
        .into()
}

fn muted_line<'a>(words: String) -> Element<'a, Message> {
    text(words)
        .size(TEXT_SIZE)
        .style(style::muted)
        .wrapping(WRAP)
        .into()
}

impl Gnomad {
    /// The lines of the part as text, for the height of the card and for its text.
    fn words(&self) -> Vec<String> {
        match self {
            Self::Off => vec![ASK_GNOMAD.to_owned()],
            Self::Asking => vec![ASKING.to_owned()],
            Self::Found { lines, groups } => lines
                .iter()
                .cloned()
                .chain(
                    groups
                        .iter()
                        .map(|(group, value)| format!("{group}: {value}")),
                )
                .collect(),
            Self::Failed(reason) => vec![reason.clone()],
        }
    }

    fn view<'a>(&self) -> Vec<Element<'a, Message>> {
        match self {
            Self::Off => vec![Self::button()],
            Self::Asking => vec![muted_line(ASKING.to_owned())],
            Self::Found { lines, groups } => lines
                .iter()
                .map(|line| text(line.clone()).size(TEXT_SIZE).wrapping(WRAP).into())
                .chain(
                    groups
                        .iter()
                        .map(|(group, value)| field_row(None, group.clone(), value.clone(), false)),
                )
                .collect(),
            Self::Failed(reason) => vec![muted_line(reason.clone())],
        }
    }

    fn button<'a>() -> Element<'a, Message> {
        let turn_on = Message::Gnomad(crate::app::Gnomading::TurnOn);
        small(ASK_GNOMAD.to_owned(), turn_on)
    }
}

/// The GTEx part of an open card, with the expression of a gene.
#[derive(Debug, Clone, PartialEq)]
pub enum Gtex {
    /// The GTEx lookup is off. A button turns it on.
    Off,
    /// genie asks GTEx.
    Asking,
    /// The tissues from high to low, and whether the card shows all of them.
    Found { tissues: Vec<Tissue>, all: bool },
    /// Why genie has no answer.
    Failed(String),
}

impl Gtex {
    /// The line in place of the bars, when there is nothing to draw.
    fn empty(tissues: &[Tissue]) -> Option<String> {
        match tissues.first() {
            None => Some(format!("{}: no data for this gene", gtex::NAME)),
            Some(highest) if highest.median <= 0.0 => Some(format!(
                "{}: median 0 TPM in all {} tissues",
                gtex::NAME,
                tissues.len()
            )),
            Some(_) => None,
        }
    }

    /// The words of the button that changes the number of tissues in the card.
    fn switch(tissues: &[Tissue], all: bool) -> Option<String> {
        (tissues.len() > TOP).then(|| {
            if all {
                format!("Show the top {TOP}")
            } else {
                format!("Show all {} tissues", tissues.len())
            }
        })
    }

    fn shown(tissues: &[Tissue], all: bool) -> &[Tissue] {
        &tissues[..if all {
            tissues.len()
        } else {
            tissues.len().min(TOP)
        }]
    }

    /// The lines of the part as text, for the height of the card.
    fn words(&self) -> Vec<String> {
        match self {
            Self::Off => vec![ASK_GTEX.to_owned()],
            Self::Asking => vec![ASKING_GTEX.to_owned()],
            Self::Found { tissues, all } => match Self::empty(tissues) {
                Some(line) => vec![line],
                None => std::iter::once(gtex::NAME.to_owned())
                    .chain(
                        Self::shown(tissues, *all)
                            .iter()
                            .map(|tissue| tissue.name.clone()),
                    )
                    .chain(Self::switch(tissues, *all))
                    .collect(),
            },
            Self::Failed(reason) => vec![reason.clone()],
        }
    }

    fn view<'a>(&self) -> Vec<Element<'a, Message>> {
        match self {
            Self::Off => vec![Self::button()],
            Self::Asking => vec![muted_line(ASKING_GTEX.to_owned())],
            Self::Found { tissues, all } => {
                if let Some(line) = Self::empty(tissues) {
                    return vec![muted_line(line)];
                }
                let highest = tissues.first().map_or(1.0, |tissue| tissue.median);
                let title = format!("{} · median TPM", gtex::NAME);
                let every = !*all;
                std::iter::once(text(title).size(TEXT_SIZE).into())
                    .chain(
                        Self::shown(tissues, *all)
                            .iter()
                            .map(|tissue| tissue_row(tissue, highest)),
                    )
                    .chain(
                        Self::switch(tissues, *all).map(|words| {
                            small(words, Message::Genes(crate::app::Gening::All(every)))
                        }),
                    )
                    .collect()
            }
            Self::Failed(reason) => vec![muted_line(reason.clone())],
        }
    }

    fn button<'a>() -> Element<'a, Message> {
        let turn_on = Message::Genes(crate::app::Gening::TurnOn);
        small(ASK_GTEX.to_owned(), turn_on)
    }
}

/// A row for a tissue, with its name, a bar and its value. The bar is as long as its part of
/// the highest value.
fn tissue_row<'a>(tissue: &Tissue, highest: f64) -> Element<'a, Message> {
    let part = (tissue.median / highest).clamp(0.0, 1.0) as f32;
    let bar = container(space())
        .width(LONGEST_BAR * part)
        .height(BAR_HEIGHT)
        .style(style::bar);
    row![
        text(tissue.name.clone())
            .size(TEXT_SIZE)
            .style(style::muted)
            .wrapping(text::Wrapping::None)
            .width(TISSUE_WIDTH),
        container(bar).width(Length::Fill),
        text(gtex::amount(tissue.median))
            .size(TEXT_SIZE)
            .align_x(Align::End)
            .width(AMOUNT_WIDTH),
    ]
    .spacing(FIELD_GAP)
    .align_y(Align::Center)
    .into()
}

/// The parts of an open card that web services fill.
#[derive(Debug, Clone, Copy, Default)]
pub struct Services<'a> {
    pub gnomad: Option<&'a Gnomad>,
    pub gtex: Option<&'a Gtex>,
}

impl Services<'_> {
    /// Whether the two services are off. Their buttons then share a line.
    fn off(self) -> bool {
        self.gnomad == Some(&Gnomad::Off) && self.gtex == Some(&Gtex::Off)
    }

    /// The lines of the parts as text, for the height of the card.
    fn words(self) -> Vec<String> {
        if self.off() {
            return vec![ASK_GNOMAD.to_owned()];
        }
        let mut words = self.gnomad.map(Gnomad::words).unwrap_or_default();
        words.extend(self.gtex.map(Gtex::words).unwrap_or_default());
        words
    }

    fn view<'a>(self) -> Vec<Element<'a, Message>> {
        if self.off() {
            let buttons = row![Gnomad::button(), Gtex::button()].spacing(4);
            return vec![buttons.into()];
        }
        let mut parts = self.gnomad.map(Gnomad::view).unwrap_or_default();
        parts.extend(self.gtex.map(Gtex::view).unwrap_or_default());
        parts
    }
}

/// A pair of bins of a Hi-C map.
#[derive(Debug, Clone, PartialEq)]
pub struct Pair {
    pub bins: [Region; 2],
    /// The value of the contact, if the map has one.
    pub value: Option<f32>,
    /// Whether the value is a ratio of observed to expected contacts.
    pub ratio: bool,
    /// The normalization of the value, NONE for counts as they are.
    pub normalization: String,
}

/// What a card shows of the note of its read or of its variant.
pub enum Noted<'a> {
    Nothing,
    /// The text, in a card under the pointer.
    Text(&'a str),
    /// The field and the colors, in an open card.
    Field(Element<'a, Message>),
    /// The button that copies a feature of another track, in its open card.
    Copy,
    /// The fields of an own feature with their height, in its open card.
    Editor(Element<'a, Message>, f32),
}

impl<'a> Noted<'a> {
    fn height(&self, width: f32) -> f32 {
        match self {
            Self::Nothing => 0.0,
            Self::Text(note) => LINE_HEIGHT * wrapped(&noted(note), width, CHARACTER) as f32,
            Self::Field(_) => NOTE_HEIGHT,
            Self::Copy => COPY_HEIGHT,
            Self::Editor(_, height) => *height,
        }
    }

    fn is_editor(&self) -> bool {
        matches!(self, Self::Editor(..))
    }

    /// The lines under the locus. A field shows the coding part of an own feature already.
    fn lines(&self, mut lines: Vec<String>) -> Vec<String> {
        if self.is_editor() {
            lines.truncate(1);
        }
        lines
    }

    /// The fields of the card. An own feature has fields that change it in their place.
    fn rows(&self, card: &Card, pinned: bool, most: usize) -> (Vec<(String, String, bool)>, usize) {
        if self.is_editor() {
            return (Vec::new(), 0);
        }
        shown_fields(card, pinned, most)
    }

    fn view(self) -> Option<Element<'a, Message>> {
        match self {
            Self::Nothing => None,
            Self::Text(note) => Some(text(noted(note)).size(TEXT_SIZE).wrapping(WRAP).into()),
            Self::Copy => Some(
                button(text(COPY).size(TEXT_SIZE))
                    .padding([1, 6])
                    .style(style::ghost)
                    .on_press(Message::Own(Owning::Copy))
                    .into(),
            ),
            Self::Field(field) | Self::Editor(field, _) => Some(field),
        }
    }
}

/// The line of a note in a card and in the copy of a card.
pub fn noted(note: &str) -> String {
    format!("Note: {note}")
}

/// The title of a card.
pub fn title(card: &Card, counting: Counting) -> String {
    content(&card.detail, counting).0
}

#[derive(Debug, Clone, PartialEq)]
pub struct Card {
    pub track: u64,
    pub contig: String,
    pub detail: Detail,
    pub at: Point,
    /// The fields of the sample of the card in the sample table.
    pub samples: Vec<Field>,
    pub fields: Vec<Field>,
    pub effects: Changes,
}

/// The changes of a variant on the transcripts at it.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Changes {
    /// One line for each of the first transcripts.
    pub lines: Vec<String>,
    /// The number of the other transcripts.
    pub others: usize,
}

impl Changes {
    /// The line that counts the other transcripts.
    fn others(&self) -> Option<String> {
        match self.others {
            0 => None,
            1 => Some("+1 more transcript".to_owned()),
            count => Some(format!("+{count} more transcripts")),
        }
    }

    fn all(&self) -> impl Iterator<Item = String> + '_ {
        self.lines.iter().cloned().chain(self.others())
    }
}

/// One line for each of the first annotations of a variant in its file, and the line that
/// counts the other annotations.
fn annotations(detail: &Detail) -> (Vec<String>, Option<String>) {
    let Detail::Variant { variant, .. } = detail else {
        return (Vec::new(), None);
    };
    genie_render::card::annotations(variant)
}

pub fn read_facts(read: &Alignment) -> String {
    let length = if read.bases.is_empty() {
        read.span().len()
    } else {
        read.bases.len() as u64
    };
    let mut facts = vec![format!("{} bp", grouped(length))];
    facts.extend(strand(read.strand()).map(str::to_owned));
    facts.push(format!("MAPQ {}", read.mapq));
    if read.mapq == 0 {
        facts.push("placed in more than one spot".to_owned());
    }
    facts.join(" · ")
}

pub fn cigar(read: &Alignment) -> String {
    let mut ops = String::new();
    for (op, length) in &read.cigar {
        let part = format!("{length}{}", op.letter());
        if ops.len() + part.len() > CIGAR_LIMIT {
            return format!("CIGAR {ops}…");
        }
        ops.push_str(&part);
    }
    format!("CIGAR {ops}")
}

fn mate_line(
    read: &Alignment,
    mate: Option<&str>,
    same: bool,
    counting: Counting,
) -> Option<String> {
    if !read.has(PAIRED) {
        return None;
    }
    if read.has(MATE_UNMAPPED) {
        return Some("Mate unmapped".to_owned());
    }
    let (position, name) = (read.mate?, mate?);
    let mut parts = vec![format!("Mate {name}:{}", counting.place(position.start))];
    if position.insert != 0 {
        parts.push(format!(
            "insert {}",
            grouped(position.insert.unsigned_abs())
        ));
    }
    if same {
        let letter = |reverse| if reverse { 'R' } else { 'F' };
        let (own, other) = (letter(read.has(REVERSE)), letter(read.has(MATE_REVERSE)));
        let (left, right) = if read.start <= position.start {
            (own, other)
        } else {
            (other, own)
        };
        parts.push(format!("{left}{right}"));
    }
    if read.has(FIRST) {
        parts.push("first".to_owned());
    } else if read.has(SECOND) {
        parts.push("second".to_owned());
    }
    Some(parts.join(" · "))
}

pub fn pair_lines(
    read: &Alignment,
    mate: Option<&str>,
    same: bool,
    counting: Counting,
) -> Vec<String> {
    let mut lines: Vec<String> = mate_line(read, mate, same, counting).into_iter().collect();
    let mut tags = Vec::new();
    if let Some(phase) = read.tags.phase {
        tags.push(if read.tags.phase_from_vcf {
            format!("HP {phase} from the VCF")
        } else {
            format!("HP {phase}")
        });
    }
    if let Some(group) = &read.tags.group {
        tags.push(format!("RG {group}"));
    }
    if !tags.is_empty() {
        lines.push(tags.join(" · "));
    }
    lines
}

fn modification_line(read: &Alignment) -> Option<String> {
    let counts = read.tags.mods.counts();
    if counts.is_empty() {
        return None;
    }
    let parts: Vec<String> = counts
        .into_iter()
        .map(|(name, modified, total)| {
            format!(
                "{name} {} of {}",
                grouped(modified as u64),
                grouped(total as u64)
            )
        })
        .collect();
    Some(format!("Modified {}", parts.join(" · ")))
}

fn amount(value: f64) -> String {
    if value != 0.0 && value.abs() < 0.001 {
        return format!("{value:.2e}");
    }
    let text = format!("{value:.3}");
    text.trim_end_matches('0').trim_end_matches('.').to_owned()
}

/// The title of a density, for example "About 520 variants per Mb".
fn density_title(per_megabase: f64, unit: &str) -> String {
    let number = if per_megabase >= 10.0 {
        grouped(per_megabase.round() as u64)
    } else {
        amount(per_megabase)
    };
    format!("About {number} {unit} per Mb")
}

pub fn signal_facts(bin: Bin) -> (String, Option<String>) {
    if bin.max - bin.min <= f32::EPSILON * bin.max.abs().max(1.0) {
        return (format!("Value {}", amount(f64::from(bin.max))), None);
    }
    let range = format!(
        "Min {} · Max {}",
        amount(f64::from(bin.min)),
        amount(f64::from(bin.max))
    );
    (format!("Mean {}", amount(bin.mean())), Some(range))
}

/// The words of an insertion, for example "Insertion of 12 bp after base 1,234". The position is
/// that of the base after the insertion.
pub(crate) fn insertion_words(position: u64, length: u32, counting: Counting) -> String {
    let place = position.checked_sub(1).map_or_else(
        || "before the first base".to_owned(),
        |base| format!("after base {}", counting.place(base)),
    );
    format!("Insertion of {} bp {place}", grouped(u64::from(length)))
}

/// The title, the span and the lines of the card of a read. The lines give its facts, its CIGAR,
/// the insertion under the pointer, its mate and its modifications.
fn read_content(detail: &Detail, counting: Counting) -> (String, Region, Vec<String>) {
    let Detail::Read {
        read,
        mate,
        same,
        insertion,
        epiallele,
    } = detail
    else {
        return (String::new(), Region::between(0, 0), Vec::new());
    };
    let mut lines = vec![read_facts(read), cigar(read)];
    lines.extend(epiallele.clone());
    lines.extend(insertion.map(|(position, length)| insertion_words(position, length, counting)));
    lines.extend(pair_lines(read, mate.as_deref(), *same, counting));
    lines.extend(modification_line(read));
    (read.name.clone(), read.span(), lines)
}

/// The title, the span and the lines of the card of a signal. The signal is a value, a density or
/// a measure such as a log2 ratio.
fn signal_content(detail: &Detail) -> (String, Region, Vec<String>) {
    let Detail::Signal {
        span,
        bin,
        unit,
        measure,
    } = *detail
    else {
        return (String::new(), Region::between(0, 0), Vec::new());
    };
    if let Some(unit) = unit {
        return (density_title(bin.mean(), unit), span, Vec::new());
    }
    if let Some(measure) = measure {
        return (
            format!("{measure} {}", amount(bin.mean())),
            span,
            Vec::new(),
        );
    }
    let (title, range) = signal_facts(bin);
    (title, span, range.into_iter().collect())
}

/// The length, the strand and the mismatches of a sequence match or of a PCR product, for example
/// "6 bp · reverse strand · 1 mismatch". `exact` names a match without mismatches.
fn sequence_facts(span: Region, strand: Strand, (wrong, exact): (usize, &str)) -> String {
    let strands = match strand {
        Strand::Forward => "forward strand",
        Strand::Reverse => "reverse strand",
        Strand::Unknown => "both strands",
    };
    let fit = match wrong {
        0 => exact.to_owned(),
        1 => "1 mismatch".to_owned(),
        count => format!("{count} mismatches"),
    };
    format!("{} bp · {strands} · {fit}", grouped(span.len()))
}

/// A p value as a card shows it, with three decimals, or in powers of ten under 0.001.
pub(crate) fn p_value(p: f64) -> String {
    if p >= 0.001 {
        format!("{p:.3}")
    } else {
        format!("{p:.1e}")
    }
}

/// The card of a methylation difference, with the counts of each group, the difference in
/// percentage points and the p value of Fisher's exact test.
fn difference_content(
    name: &str,
    (first, second): &(String, String),
    difference: &genie_core::methylation::Difference,
) -> (String, Region, Vec<String>) {
    let group = |label: &str, site: genie_core::methylation::Site| {
        let (modified, total) = (site.modified, site.total);
        let percent = (modified * 100 + total / 2) / total.max(1);
        let reads = plural(total, "read");
        format!("{label}: {modified} of {total} {reads} · {percent} %")
    };
    let points = format!("{:+.0}", difference.points).replace('-', "−");
    let p = p_value(difference.p);
    let lines = vec![
        group(first, difference.a),
        group(second, difference.b),
        format!("Difference {points} points · p = {p}"),
    ];
    let position = difference.position;
    (
        format!("{name} difference"),
        Region::between(position, position + 1),
        lines,
    )
}

/// The card of a splice junction, with its reads, its strand and its intron.
fn junction_content(junction: &Junction) -> (String, Region, Vec<String>) {
    let lines = vec![
        junction_facts(junction),
        format!("Intron {} bp", grouped(junction.span.len())),
    ];
    ("Splice junction".to_owned(), junction.span, lines)
}

/// The card of a junction of a splicing difference, with its reads and intron. It gives the reads
/// of the junction and of its sites in each group with the PSI, and the difference with p.
fn splice_content(
    junction: &Junction,
    (first, second): &(String, String),
    difference: &genie_core::splicing::Difference,
) -> (String, Region, Vec<String>) {
    let group = |label: &str, at: usize| {
        let (reads, total) = (difference.reads[at], difference.totals[at]);
        let words = format!(
            "{label}: {} of {} {}",
            grouped(u64::from(reads)),
            grouped(u64::from(total)),
            plural(total, "read")
        );
        match difference.psi(at) {
            Some(psi) => format!("{words} · PSI {psi:.0} %"),
            None => words,
        }
    };
    let mut lines = vec![
        junction_facts(junction),
        format!("Intron {} bp", grouped(junction.span.len())),
        group(first, 0),
        group(second, 1),
    ];
    if let Some(points) = difference.points() {
        let points = format!("{points:+.0}").replace('-', "\u{2212}");
        let p = p_value(difference.p);
        lines.push(format!("Difference {points} points · p = {p}"));
    }
    ("Splice junction".to_owned(), junction.span, lines)
}

/// The card of a site of a lane of B-allele frequencies. It gives the fraction and the reads, and
/// the sample with its call.
fn fraction_content(sample: &str, fraction: &Fraction) -> (String, Region, Vec<String>) {
    let value = format!("Fraction {:.2}", fraction.value);
    let first = match fraction.depth {
        Some(depth) => {
            let reads = plural(depth, "read");
            format!("{value} · {} {reads}", grouped(u64::from(depth)))
        }
        None => value,
    };
    let span = Region::between(fraction.position, fraction.position + 1);
    let lines = vec![first, genotype(sample, fraction.call)];
    ("B-allele frequency".to_owned(), span, lines)
}

/// The card of a variant. Its title is its ID or its change, and it has the call of a sample and
/// the lines about the samples. A variant with no ID has its change as the title, so the change
/// is not a line too.
fn variant_content(
    variant: &Variant,
    sample: Option<&(String, Call)>,
    groups: &[String],
    counting: Counting,
) -> (String, Region, Vec<String>) {
    let (title, change) = variant_words(variant, counting);
    let mut lines: Vec<String> = change.into_iter().collect();
    lines.extend(sample.map(|(name, call)| genotype(name, *call)));
    lines.extend(groups.iter().cloned());
    (title, variant.span, lines)
}

/// The card of a cell of an LD lane, with the two variants and their r².
fn ld_content(
    (first, second): (&str, &str),
    r2: Option<f32>,
    span: Region,
) -> (String, Region, Vec<String>) {
    let value = r2.map_or_else(
        || "No r², because a variant has the same calls in all samples".to_owned(),
        |r2| format!("r² {r2:.2}"),
    );
    (
        "LD".to_owned(),
        span,
        vec![format!("{first} · {second}"), value],
    )
}

/// The card of a lane of cell types, with the mean depth, and the depth per cell with the number
/// of cells.
fn cell_content(
    name: &str,
    cells: usize,
    span: Region,
    depth: f64,
) -> (String, Region, Vec<String>) {
    let mut lines = vec![format!("Coverage {depth:.1}")];
    if cells > 0 {
        let count = u32::try_from(cells).unwrap_or(u32::MAX);
        lines.push(format!(
            "{} {} · {} per cell",
            grouped(cells as u64),
            plural(count, "cell"),
            genie_render::cells::scale_text(depth / cells as f64)
        ));
    }
    (name.to_owned(), span, lines)
}

/// The card of a bin of a depth ratio. It gives the log2 ratio, the depth of each file over its
/// usual depth, and where the depths come from.
fn ratio_content(bin: &genie_core::depth::Bin, reads: bool) -> (String, Region, Vec<String>) {
    let from = if reads {
        "Reads that start in the bin"
    } else {
        "Estimate from the indexes"
    };
    let lines = vec![
        format!("log2 ratio {:.2}", bin.ratio),
        format!("Depth over usual {:.2} / {:.2}", bin.first, bin.second),
        from.to_owned(),
    ];
    ("Depth ratio".to_owned(), bin.span, lines)
}

/// The card of a segment of a depth ratio, with its mean log2 ratio, its bins and its length.
fn segment_ratio_content(segment: &genie_core::depth::Segment) -> (String, Region, Vec<String>) {
    let count = u32::try_from(segment.bins).unwrap_or(u32::MAX);
    let lines = vec![
        format!("Mean log2 ratio {:.2}", segment.mean),
        format!(
            "{} {} · {} bp",
            grouped(segment.bins as u64),
            plural(count, "bin"),
            grouped(segment.span.len())
        ),
    ];
    ("Segment".to_owned(), segment.span, lines)
}

/// The card of a PCR product, with its size, its strand, its mismatches and its primers.
fn product_content(
    (forward, reverse): (&str, &str),
    span: Region,
    (strand, wrong): (Strand, usize),
) -> (String, Region, Vec<String>) {
    let lines = vec![
        sequence_facts(span, strand, (wrong, "exact primers")),
        format!("Forward {forward}"),
        format!("Reverse {reverse}"),
    ];
    ("PCR product".to_owned(), span, lines)
}

fn content(detail: &Detail, counting: Counting) -> (String, Region, Vec<String>) {
    match detail {
        Detail::Signal { .. } => signal_content(detail),
        Detail::Variant {
            variant,
            sample,
            groups,
        } => variant_content(variant, sample.as_ref(), groups, counting),
        Detail::Feature(feature) => {
            let (title, lines) = feature_words(feature, counting);
            (title, feature.span(), lines)
        }
        Detail::Read { .. } => read_content(detail, counting),
        Detail::Junction(junction) => junction_content(junction),
        Detail::Splice {
            junction,
            groups,
            difference,
        } => splice_content(junction, groups, difference),
        Detail::Methylation {
            name,
            position,
            group,
            counts,
        } => {
            let mut lines: Vec<String> = group.iter().cloned().collect();
            for (other, modified, total) in counts {
                let reads = format!("{modified} of {total} {}", plural(*total, "read"));
                if other == name {
                    let percent = (modified * 100 + total / 2) / (*total).max(1);
                    lines.insert(0, format!("Modified {reads} · {percent} %"));
                } else {
                    lines.push(format!("{other} {reads}"));
                }
            }
            (
                name.clone(),
                Region::between(*position, position + 1),
                lines,
            )
        }
        Detail::Difference {
            name,
            groups,
            difference,
        } => difference_content(name, groups, difference),
        Detail::Fraction { sample, fraction } => fraction_content(sample, fraction),
        Detail::Ld {
            first,
            second,
            r2,
            span,
        } => ld_content((first, second), *r2, *span),
        Detail::CellLane {
            name,
            cells,
            span,
            depth,
        } => cell_content(name, *cells, *span, *depth),
        Detail::RatioBin { bin, reads } => ratio_content(bin, *reads),
        Detail::RatioSegment(segment) => segment_ratio_content(segment),
        Detail::Match {
            pattern,
            span,
            strand,
            bases,
            wrong,
        } => {
            let facts = sequence_facts(*span, *strand, (*wrong, "exact match"));
            (pattern.clone(), *span, vec![facts, bases.clone()])
        }
        Detail::Product {
            forward,
            reverse,
            span,
            strand,
            wrong,
        } => product_content((forward, reverse), *span, (*strand, *wrong)),
        Detail::Link(link) => {
            let title = if link.name.is_empty() {
                "Link".to_owned()
            } else {
                link.name.clone()
            };
            (title, link.span(), link_lines(link, counting))
        }
        Detail::Segment {
            sample,
            segment,
            column,
        } => (sample.clone(), segment.span, segment_lines(segment, column)),
        Detail::Contact(pair) => contact_content(pair, counting),
        Detail::Association { association, name } => association_content(association, name),
        Detail::Species { name, span, lines } => (name.clone(), *span, lines.clone()),
    }
}

/// The -log10 p and the p-value of a row of GWAS summary statistics.
fn association_content(association: &Association, name: &str) -> (String, Region, Vec<String>) {
    let value = f64::from(association.value);
    let p = 10_f64.powf(-value);
    let line = format!("-log10 p {} · p {p:.1e}", amount(value));
    let title = if name.is_empty() {
        "Association".to_owned()
    } else {
        name.to_owned()
    };
    let span = Region::between(association.position, association.position + 1);
    (title, span, vec![line])
}

/// The bins, the distance and the value of a pair of bins of a Hi-C map.
fn contact_content(pair: &Pair, counting: Counting) -> (String, Region, Vec<String>) {
    let [first, second] = pair.bins;
    let distance = second.start().abs_diff(first.start());
    let mut lines = vec![
        format!(
            "Bins {} and {}",
            counting.range(first),
            counting.range(second)
        ),
        format!(
            "Distance {} bp · {} bp bins",
            grouped(distance),
            grouped(first.len())
        ),
        match (pair.value, pair.ratio) {
            (None, _) => "No contacts".to_owned(),
            (Some(value), true) => format!("Observed/expected {}", amount(f64::from(value))),
            (Some(value), false) => format!("Contacts {}", amount(f64::from(value))),
        },
    ];
    let normalization = &pair.normalization;
    if normalization != genie_formats::hic::NONE && !normalization.is_empty() {
        lines.push(format!("Normalization {normalization}"));
    }
    ("Contact".to_owned(), first.hull(second), lines)
}

fn segment_lines(segment: &Segment, column: &str) -> Vec<String> {
    let mut facts = vec![format!("{} bp", grouped(segment.span.len()))];
    if let Some(markers) = segment.markers {
        facts.push(format!("{} markers", grouped(u64::from(markers))));
    }
    let value = format!("{column} {}", amount(f64::from(segment.value)));
    vec![facts.join(" · "), value]
}

fn link_lines(link: &Interaction, counting: Counting) -> Vec<String> {
    let place = |region: Region| counting.range(region);
    let mut lines = Vec::new();
    match (&link.elsewhere, link.distance()) {
        (Some(contig), _) => lines.push(format!("Other end {contig}:{}", place(link.far))),
        (None, Some(distance)) => {
            lines.push(format!("Ends {} and {}", place(link.near), place(link.far)));
            lines.push(format!("Distance {} bp", grouped(distance)));
        }
        (None, None) => {}
    }
    if let Some(value) = link.value {
        lines.push(format!("Value {}", amount(value)));
    }
    lines
}

fn plural(count: u32, word: &str) -> String {
    if count == 1 {
        word.to_owned()
    } else {
        format!("{word}s")
    }
}

fn junction_facts(junction: &Junction) -> String {
    let mut facts = vec![if junction.count == 1 {
        "1 read".to_owned()
    } else {
        format!("{} reads", grouped(u64::from(junction.count)))
    }];
    facts.extend(strand(junction.strand).map(str::to_owned));
    facts.join(" · ")
}

fn locus(card: &Card, span: Region) -> Locus {
    Locus {
        name: card.contig.clone(),
        span: Span::Region(span),
    }
}

/// The text of a card, for a copy.
pub fn plain(card: &Card, counting: Counting) -> String {
    let (title, span, lines) = content(&card.detail, counting);
    let fields = card
        .samples
        .iter()
        .chain(&card.fields)
        .map(|field| format!("{}: {}", field.label, field.value));
    let parts = other_parts(&card.detail)
        .iter()
        .map(|part| format!("{PART}: {}", part_words(part, counting)));
    let (notes, others) = annotations(&card.detail);
    [title, counting.write(&locus(card, span))]
        .into_iter()
        .chain(lines)
        .chain(card.effects.all())
        .chain(notes)
        .chain(others)
        .chain(fields)
        .chain(parts)
        .collect::<Vec<_>>()
        .join("\n")
}

fn wrapped(text: &str, width: f32, character: f32) -> usize {
    let per_line = ((width / character).floor() as usize).max(1);
    text.chars().count().div_ceil(per_line).max(1)
}

/// The items of a field value, each with a menu of what genie can do with it. An item without a
/// value has no menu. A field of the sample table is a `sample` field.
fn items<'a>(track: u64, label: &str, value: &str, sample: bool) -> Element<'a, Message> {
    let parts: Vec<String> = fields::items(value).map(str::to_owned).collect();
    if parts.is_empty() {
        return text(value.to_owned())
            .size(TEXT_SIZE)
            .wrapping(WRAP)
            .width(Length::Fill)
            .into();
    }
    let count = parts.len();
    let mut cell = row![].spacing(ITEM_GAP).width(Length::Fill);
    for (index, item) in parts.into_iter().enumerate() {
        let shown = if index + 1 < count {
            format!("{item},")
        } else {
            item.clone()
        };
        let words = text(shown).size(TEXT_SIZE).wrapping(WRAP);
        if item == fields::MISSING {
            cell = cell.push(words.style(style::muted));
            continue;
        }
        let label = label.to_owned();
        cell = cell.push(Context::left(words, move |at| {
            Message::Field(Choice {
                track,
                label: label.clone(),
                item: item.clone(),
                at,
                sample,
            })
        }));
    }
    cell.wrap().vertical_spacing(ITEM_ROW_GAP).into()
}

fn other_parts(detail: &Detail) -> &[Part] {
    match detail {
        Detail::Read { read, .. } => &read.tags.parts,
        _ => &[],
    }
}

fn part_place(part: &Part, counting: Counting) -> String {
    format!("{}:{}", part.contig, counting.place(part.start))
}

fn part_words(part: &Part, counting: Counting) -> String {
    let strand = if part.reverse { '-' } else { '+' };
    let place = part_place(part, counting);
    format!("{place} {strand} · MAPQ {}", part.mapq)
}

fn part_row<'a>(part: &Part, pinned: bool, counting: Counting) -> Element<'a, Message> {
    let words = part_words(part, counting);
    let words = text(words).size(TEXT_SIZE).wrapping(WRAP);
    let cell: Element<'a, Message> = if pinned {
        let locus = part_place(part, counting);
        Context::left(words, move |_| Message::Visit(locus.clone())).into()
    } else {
        words.into()
    };
    row![
        text(PART)
            .size(TEXT_SIZE)
            .style(style::muted)
            .width(LABEL_WIDTH),
        cell,
    ]
    .spacing(FIELD_GAP)
    .into()
}

fn field_row<'a>(
    track: Option<u64>,
    label: String,
    value: String,
    sample: bool,
) -> Element<'a, Message> {
    let cell = match track {
        Some(track) => items(track, &label, &value, sample),
        None => text(value)
            .size(TEXT_SIZE)
            .wrapping(WRAP)
            .width(Length::Fill)
            .into(),
    };
    row![
        text(label)
            .size(TEXT_SIZE)
            .style(style::muted)
            .wrapping(WRAP)
            .width(LABEL_WIDTH),
        cell,
    ]
    .spacing(FIELD_GAP)
    .into()
}

/// The bases and the motif of the tandem repeat of a card. The card must be of a feature with a
/// motif in its name or its fields.
pub(crate) fn repeat_of(detail: &Detail, fields: &[Field]) -> Option<(Region, String)> {
    let Detail::Feature(feature) = detail else {
        return None;
    };
    let motif = crate::track::repeat_motif(feature.name(), fields)?;
    Some((feature.span(), motif))
}

/// The buttons of a pinned card. A read has BLAT, and a read with a mapped mate also has View
/// mate. A variant has Primers, a dot of a GWAS track has Lead, and a tandem repeat has Group
/// reads.
fn buttons(card: &Card) -> (bool, bool, bool, bool, bool) {
    match &card.detail {
        Detail::Read { read, mate, .. } => {
            let mapped = read.has(PAIRED) && !read.has(MATE_UNMAPPED) && read.mate.is_some();
            (true, mapped && mate.is_some(), false, false, false)
        }
        Detail::Variant { .. } => (false, false, true, false, false),
        Detail::Association { .. } => (false, false, false, true, false),
        detail => {
            let repeat = repeat_of(detail, &card.fields).is_some();
            (false, false, false, false, repeat)
        }
    }
}

/// The title of a card. A pinned card has a close button. A pinned read card also has a BLAT
/// button. When its mate is mapped, it has a button that shows the read and its mate side by
/// side. A pinned variant card has a button that designs primers around the variant. Read cards
/// and variant cards without a note have a button that opens the field of one. A pinned
/// GWAS card has a button that makes its dot the lead of the LocusZoom colors. A pinned card of
/// a tandem repeat has a button that groups the reads by the alleles of the repeat.
fn heading<'a>(
    title: String,
    pinned: bool,
    (read, mate, variant, lead, repeat): (bool, bool, bool, bool, bool),
    note: bool,
) -> Element<'a, Message> {
    let mut heading = row![
        text(title)
            .font(font::UI_STRONG)
            .size(TITLE_SIZE)
            .wrapping(WRAP)
            .width(Length::Fill)
    ]
    .spacing(4)
    .align_y(Align::Center);
    if pinned && note {
        heading = heading.push(
            button(text("Note").size(TEXT_SIZE))
                .padding([1, 6])
                .style(style::ghost)
                .on_press(Message::Regions(Regions::Write)),
        );
    }
    if pinned && mate {
        heading = heading.push(
            button(text("View mate").size(TEXT_SIZE))
                .padding([1, 6])
                .style(style::ghost)
                .on_press(Message::ViewMate),
        );
    }
    if pinned && read {
        heading = heading.push(
            button(text("BLAT").size(TEXT_SIZE))
                .padding([1, 6])
                .style(style::ghost)
                .on_press(Message::Blat(crate::app::Blatting::Read)),
        );
    }
    if pinned && variant {
        heading = heading.push(
            button(text("Primers").size(TEXT_SIZE))
                .padding([1, 6])
                .style(style::ghost)
                .on_press(Message::Primers(crate::app::Priming::Card)),
        );
    }
    if pinned && lead {
        heading = heading.push(
            button(text("Lead").size(TEXT_SIZE))
                .padding([1, 6])
                .style(style::ghost)
                .on_press(Message::Lead),
        );
    }
    if pinned && repeat {
        heading = heading.push(
            button(text("Group reads").size(TEXT_SIZE))
                .padding([1, 6])
                .style(style::ghost)
                .on_press(Message::RepeatGroup),
        );
    }
    if pinned {
        heading = heading.push(
            button(icon::view(Icon::Close, 10.0))
                .width(16)
                .height(16)
                .padding(0)
                .style(style::ghost)
                .on_press(Message::CardClosed),
        );
    }
    heading.into()
}

fn scrolled(body: Element<'_, Message>, height: f32) -> Element<'_, Message> {
    scrollable(body)
        .direction(Direction::Vertical(
            Scrollbar::new()
                .width(4)
                .scroller_width(4)
                .margin(0)
                .spacing(2),
        ))
        .style(style::scrollbar)
        .height(height)
        .into()
}

/// How a card shows.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Showing {
    pub window: Size,
    /// The most fields of a card that is not pinned.
    pub fields: usize,
    pub counting: Counting,
}

/// True for a card without fields.
fn is_plain(card: &Card, note: &Noted) -> bool {
    !note.is_editor() && card.fields.is_empty() && card.samples.is_empty()
}

/// The fields of a card that show. A pinned card shows all of them, and other cards show the
/// first ones. The fields of the sample come first, and each row says if it is a field of the
/// sample.
fn shown_fields(card: &Card, pinned: bool, most: usize) -> (Vec<(String, String, bool)>, usize) {
    let all = card.samples.len() + card.fields.len();
    let shown = if pinned { all } else { all.min(most) };
    let samples = card.samples.iter().map(|field| (field, true));
    let rows = samples
        .chain(card.fields.iter().map(|field| (field, false)))
        .take(shown)
        .map(|(field, sample)| {
            let value = if pinned {
                field.value.clone()
            } else {
                short(&field.value)
            };
            (field.label.clone(), value, sample)
        })
        .collect();
    (rows, all - shown)
}

#[cfg(test)]
pub fn view<'a>(card: &Card, pinned: bool, showing: Showing) -> Element<'a, Message> {
    view_with(card, pinned, showing, Services::default(), Noted::Nothing)
}

/// A card, with its note under its place, and with the answers of web services about its variant
/// or its gene under its lines.
pub fn view_with<'a>(
    card: &Card,
    pinned: bool,
    showing: Showing,
    services: Services,
    note: Noted<'a>,
) -> Element<'a, Message> {
    let Showing {
        window,
        fields,
        counting,
    } = showing;
    let (title, span, lines) = content(&card.detail, counting);
    let lines = note.lines(lines);
    let parts = other_parts(&card.detail);
    let plain = is_plain(card, &note) && parts.is_empty();
    let width = if plain && services.gtex.is_none() {
        WIDTH
    } else {
        WIDE
    };
    let (rows, hidden) = note.rows(card, pinned, fields);
    let (notes, others) = annotations(&card.detail);
    let value_width = WIDE - 2.0 * PADDING - LABEL_WIDTH - FIELD_GAP;
    let count = lines.len() + wrapped(&title, width - 2.0 * PADDING, TITLE_CHARACTER) - 1
        + card
            .effects
            .all()
            .chain(notes.iter().cloned())
            .chain(others.iter().cloned())
            .chain(services.words())
            .map(|line| wrapped(&line, width - 2.0 * PADDING, CHARACTER))
            .sum::<usize>()
        + parts.len()
        + usize::from(hidden > 0)
        + rows
            .iter()
            .map(|(label, value, _)| {
                wrapped(label, LABEL_WIDTH, CHARACTER).max(wrapped(value, value_width, CHARACTER))
            })
            .sum::<usize>();
    let room = (window.height - 2.0 * EDGE).max(BASE_HEIGHT);
    let height = BASE_HEIGHT + LINE_HEIGHT * count as f32 + note.height(width - 2.0 * PADDING);
    let item = matches!(card.detail, Detail::Read { .. } | Detail::Variant { .. });
    let open = item && matches!(note, Noted::Nothing);
    let mut body = column![
        heading(title, pinned, buttons(card), open),
        text(counting.write(&locus(card, span)))
            .font(font::MONO)
            .size(TEXT_SIZE)
            .style(style::muted)
            .wrapping(WRAP),
    ]
    .extend(note.view())
    .extend(lines.into_iter().map(|line| {
        text(line)
            .size(TEXT_SIZE)
            .style(style::muted)
            .wrapping(WRAP)
            .into()
    }))
    .extend(
        card.effects
            .lines
            .iter()
            .map(|line| text(line.clone()).size(TEXT_SIZE).wrapping(WRAP).into()),
    )
    .extend(
        card.effects
            .others()
            .map(|line| text(line).size(TEXT_SIZE).style(style::muted).into()),
    )
    .extend(
        notes
            .into_iter()
            .map(|line| text(line).size(TEXT_SIZE).wrapping(WRAP).into()),
    )
    .extend(others.map(|line| text(line).size(TEXT_SIZE).style(style::muted).into()))
    .extend(services.view())
    .extend(rows.into_iter().map(|(label, value, sample)| {
        field_row(pinned.then_some(card.track), label, value, sample)
    }))
    .extend(parts.iter().map(|part| part_row(part, pinned, counting)))
    .spacing(2);
    if hidden > 0 {
        body = body.push(text(more(hidden)).size(TEXT_SIZE).style(style::muted));
    }
    let body: Element<'a, Message> = if height > room {
        scrolled(body.into(), room - 12.0)
    } else {
        body.into()
    };
    let body = container(body)
        .id("card")
        .width(width)
        .padding([6.0, PADDING])
        .style(style::menu);
    let height = height.min(room);
    let x = (card.at.x + OFFSET_X)
        .min(window.width - width - EDGE)
        .max(0.0);
    let y = if card.at.y + OFFSET_Y + height > window.height {
        (card.at.y - height - EDGE).max(0.0)
    } else {
        card.at.y + OFFSET_Y
    };
    pin(body).x(x).y(y).into()
}

pub fn tip<'a>(name: String, at: Point, window: Size) -> Element<'a, Message> {
    let body = container(text(name).size(TEXT_SIZE))
        .padding([3, 6])
        .style(style::menu);
    let (x, align) = if at.x + OFFSET_X + TIP_WIDTH + EDGE > window.width {
        (at.x - OFFSET_X - TIP_WIDTH, Align::End)
    } else {
        (at.x + OFFSET_X, Align::Start)
    };
    pin(container(body).width(TIP_WIDTH).align_x(align))
        .x(x.max(0.0))
        .y(at.y + OFFSET_Y)
        .into()
}

#[cfg(test)]
mod tests {
    use genie_core::alignment::{
        Alignment, FIRST, MATE_REVERSE, MATE_UNMAPPED, Mate, Op, PAIRED, Part, REVERSE, SECOND,
        Tags,
    };
    use genie_core::signal::Bin;
    use genie_core::variant::{Annotation, Annotations, Call, Impact, Structure, Sv, Variant};
    use genie_core::{Counting, Feature, Region, Strand};
    use genie_formats::fields::Field;
    use genie_render::card::HOVER_FIELDS;
    use iced::{Element, Point, Size};
    use iced_test::{selector, simulator};

    use crate::app::Message;

    use super::{
        Card, Changes, Detail, Showing, cigar, insertion_words, read_facts, shown_fields,
        signal_facts,
    };

    fn change(variant: &Variant) -> String {
        super::change(variant, Counting::One)
    }

    fn pair_lines(read: &Alignment, mate: Option<&str>, same: bool) -> Vec<String> {
        super::pair_lines(read, mate, same, Counting::One)
    }

    fn plain(card: &Card) -> String {
        super::plain(card, Counting::One)
    }

    fn view<'a>(card: &Card, pinned: bool, window: Size) -> Element<'a, Message> {
        let showing = Showing {
            window,
            fields: HOVER_FIELDS,
            counting: Counting::One,
        };
        super::view(card, pinned, showing)
    }

    fn region(start: u64, end: u64) -> Region {
        Region::new(start, end).unwrap()
    }

    fn site(reference: &str, alternates: &[&str], quality: Option<f32>, info: &str) -> Variant {
        Variant {
            id: "rs7".to_owned(),
            span: region(99, 100),
            reference: reference.to_owned(),
            alternates: alternates.iter().map(|alt| (*alt).to_owned()).collect(),
            quality,
            filter: "PASS".to_owned(),
            info: info.to_owned(),
            annotations: Annotations::default(),
            structure: None,
            calls: Vec::new(),
        }
    }

    #[test]
    fn match_cards_show_the_strand_the_mismatches_and_the_bases() {
        let card = |strand, bases: &str, wrong| Card {
            track: u64::MAX,
            contig: "chr1".to_owned(),
            detail: Detail::Match {
                pattern: "GGATCC".to_owned(),
                span: region(10, 16),
                strand,
                bases: bases.to_owned(),
                wrong,
            },
            at: Point::ORIGIN,
            fields: Vec::new(),
            effects: Changes::default(),
            samples: Vec::new(),
        };
        assert_eq!(
            plain(&card(Strand::Forward, "GGATCC", 0)),
            "GGATCC\nchr1:11-16\n6 bp · forward strand · exact match\nGGATCC"
        );
        assert_eq!(
            plain(&card(Strand::Reverse, "GGAtCC", 1)),
            "GGATCC\nchr1:11-16\n6 bp · reverse strand · 1 mismatch\nGGAtCC"
        );
        assert_eq!(
            plain(&card(Strand::Unknown, "GcAtCC", 2)),
            "GGATCC\nchr1:11-16\n6 bp · both strands · 2 mismatches\nGcAtCC"
        );
    }

    #[test]
    fn product_cards_give_the_size_the_strand_and_the_primers() {
        let card = |strand, wrong| Card {
            track: u64::MAX,
            contig: "chr1".to_owned(),
            detail: Detail::Product {
                forward: "ACGTTGCAGGTC".to_owned(),
                reverse: "TTGACCGATGCA".to_owned(),
                span: region(10, 102),
                strand,
                wrong,
            },
            at: Point::ORIGIN,
            fields: Vec::new(),
            effects: Changes::default(),
            samples: Vec::new(),
        };
        let primers = "Forward ACGTTGCAGGTC\nReverse TTGACCGATGCA";
        assert_eq!(
            plain(&card(Strand::Forward, 0)),
            format!("PCR product\nchr1:11-102\n92 bp · forward strand · exact primers\n{primers}")
        );
        assert_eq!(
            plain(&card(Strand::Reverse, 2)),
            format!("PCR product\nchr1:11-102\n92 bp · reverse strand · 2 mismatches\n{primers}")
        );
    }

    #[test]
    fn variants_show_their_change() {
        let snv = site("A", &["G", "T"], Some(50.5), "DP=10;AF=0.5;MQ=60;FS=1.2");
        assert_eq!(change(&snv), "A > G, T");
        let long = site(&"ACGT".repeat(10), &["A"], None, ".");
        assert_eq!(change(&long), "ACGTACGT… (40 bp) > A");
    }

    /// A variant with no ID shows its change as the title, and only there.
    #[test]
    fn variants_without_an_id_show_their_change_once() {
        let card = |id: &str| {
            let mut variant = site("C", &["T"], None, ".");
            variant.id = id.to_owned();
            Card {
                track: 1,
                contig: "chr21".to_owned(),
                detail: Detail::Variant {
                    variant,
                    sample: Some(("HG002".to_owned(), Call::Het)),
                    groups: Vec::new(),
                },
                at: Point::ORIGIN,
                fields: vec![field("DP", "10")],
                effects: Changes::default(),
                samples: Vec::new(),
            }
        };
        let text = plain(&card(""));
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines[0], "C > T");
        assert_eq!(lines[2..], ["HG002 · heterozygous", "DP: 10"]);
        let text = plain(&card("rs7"));
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines[0], "rs7");
        assert_eq!(lines[2..], ["C > T", "HG002 · heterozygous", "DP: 10"]);
    }

    #[test]
    fn structural_variants_say_what_they_change() {
        let structure = |kind, length, mate: Option<(&str, u64)>, precise| Structure {
            kind,
            length,
            mate: mate.map(|(contig, position)| (contig.to_owned(), position)),
            around: [None, None],
            precise,
        };
        let mut deletion = site("N", &["<DEL>"], None, ".");
        deletion.structure = Some(structure(Sv::Deletion, Some(2_345), None, false));
        assert_eq!(change(&deletion), "Deletion · 2,345 bp · imprecise");
        let mut breakend = site("G", &["G]chr2:321682]"], None, ".");
        breakend.structure = Some(structure(Sv::Breakend, None, Some(("chr2", 321_681)), true));
        assert_eq!(change(&breakend), "Breakend · other end chr2:321,682");
        let mut copies = site("A", &["<CN0>"], None, ".");
        copies.structure = Some(structure(Sv::CopyNumber, None, None, true));
        assert_eq!(change(&copies), "Copy number change");
    }

    #[test]
    fn signal_cards_show_the_value_or_the_range() {
        let one = Bin {
            count: 10.0,
            min: 2.5,
            max: 2.5,
            sum: 25.0,
        };
        assert_eq!(signal_facts(one), ("Value 2.5".to_owned(), None));
        let many = Bin {
            count: 4.0,
            min: -1.0,
            max: 7.125,
            sum: 13.0,
        };
        assert_eq!(
            signal_facts(many),
            (
                "Mean 3.25".to_owned(),
                Some("Min -1 · Max 7.125".to_owned())
            )
        );
        let tiny = Bin {
            count: 1.0,
            min: 0.000_25,
            max: 0.000_25,
            sum: 0.000_25,
        };
        assert_eq!(signal_facts(tiny).0, "Value 2.50e-4");
    }

    #[test]
    fn density_cards_count_the_records_per_megabase() {
        let card = |mean: f64| {
            let detail = Detail::Signal {
                span: region(0, 2_000_000),
                bin: Bin {
                    count: 2_000_000.0,
                    min: 0.0,
                    max: 30_000.0,
                    sum: mean * 2_000_000.0,
                },
                unit: Some("variants"),
                measure: None,
            };
            let card = Card {
                track: 1,
                contig: "chr1".to_owned(),
                detail,
                at: Point::ORIGIN,
                fields: Vec::new(),
                effects: Changes::default(),
                samples: Vec::new(),
            };
            plain(&card)
        };
        assert_eq!(
            card(12_345.4),
            "About 12,345 variants per Mb\nchr1:1-2,000,000"
        );
        assert_eq!(card(2.25), "About 2.25 variants per Mb\nchr1:1-2,000,000");
    }

    #[test]
    fn pair_lines_show_the_mate_insert_orientation_and_tags() {
        let read = Alignment {
            name: "p1".to_owned(),
            start: 100,
            flags: PAIRED | MATE_REVERSE | FIRST,
            mapq: 60,
            cigar: vec![(Op::Match, 50)],
            bases: Vec::new(),
            qualities: Vec::new(),
            mate: Some(Mate {
                contig: 0,
                start: 4_400,
                insert: 4_350,
            }),
            tags: Tags {
                phase: Some(1),
                group: Some("groupA".to_owned()),
                ..Tags::default()
            },
        };
        assert_eq!(
            pair_lines(&read, Some("chr1"), true),
            [
                "Mate chr1:4,401 · insert 4,350 · FR · first",
                "HP 1 · RG groupA"
            ]
        );
        assert_eq!(
            pair_lines(&read, Some("chr2"), false)[0],
            "Mate chr2:4,401 · insert 4,350 · first"
        );
        let phased = Alignment {
            tags: Tags {
                phase: Some(2),
                phase_from_vcf: true,
                ..Tags::default()
            },
            ..read.clone()
        };
        assert_eq!(
            pair_lines(&phased, Some("chr1"), true)[1],
            "HP 2 from the VCF"
        );
        let outward = Alignment {
            flags: PAIRED | REVERSE | SECOND,
            tags: Tags::default(),
            ..read.clone()
        };
        assert_eq!(
            pair_lines(&outward, Some("chr1"), true),
            ["Mate chr1:4,401 · insert 4,350 · RF · second"]
        );
        let lost = Alignment {
            flags: PAIRED | MATE_UNMAPPED,
            tags: Tags::default(),
            ..read.clone()
        };
        assert_eq!(pair_lines(&lost, None, false), ["Mate unmapped"]);
        let single = Alignment {
            flags: 0,
            mate: None,
            tags: Tags::default(),
            ..read
        };
        assert_eq!(pair_lines(&single, None, false), [] as [String; 0]);
    }

    fn field(label: &str, value: &str) -> Field {
        Field {
            label: label.to_owned(),
            value: value.to_owned(),
        }
    }

    #[test]
    fn card_text_has_one_line_per_field() {
        let feature =
            Feature::new("geneA", region(9, 20), Strand::Forward).with_coding(Some(region(11, 15)));
        let card = Card {
            track: 1,
            contig: "chr1".to_owned(),
            detail: Detail::Feature(feature),
            at: Point::ORIGIN,
            fields: vec![
                field("Class", "pELS"),
                field("Highest DNase Z-score", "2.5"),
            ],
            effects: Changes::default(),
            samples: Vec::new(),
        };
        assert_eq!(
            plain(&card),
            "geneA\nchr1:10-20\n11 bp · forward strand\nCoding 12-15\nClass: pELS\nHighest DNase Z-score: 2.5"
        );
    }

    #[test]
    fn positions_of_cards_can_count_from_zero() {
        let feature = Feature::new("geneA", region(9, 20), Strand::Forward);
        let card = |detail| Card {
            track: 1,
            contig: "chr1".to_owned(),
            detail,
            at: Point::ORIGIN,
            fields: Vec::new(),
            effects: Changes::default(),
            samples: Vec::new(),
        };
        let zero = |detail| super::plain(&card(detail), Counting::Zero);
        let coding = feature.clone().with_coding(Some(region(11, 15)));
        assert_eq!(
            zero(Detail::Feature(coding)),
            "geneA\nchr1:9-20\n11 bp · forward strand\nCoding 11-15"
        );
        let mut read = Alignment {
            name: "p1".to_owned(),
            start: 100,
            flags: PAIRED | MATE_REVERSE | FIRST,
            mapq: 60,
            cigar: vec![(Op::Match, 50)],
            bases: Vec::new(),
            qualities: Vec::new(),
            mate: Some(Mate {
                contig: 0,
                start: 4_400,
                insert: 4_350,
            }),
            tags: Tags::default(),
        };
        read.tags.parts = vec![Part {
            contig: "chr2".to_owned(),
            start: 999,
            reverse: false,
            mapq: 7,
        }];
        let text = zero(Detail::Read {
            read,
            mate: Some("chr1".to_owned()),
            same: true,
            insertion: Some((120, 3)),
            epiallele: None,
        });
        for line in [
            "chr1:100-150",
            "Insertion of 3 bp after base 119",
            "Mate chr1:4,400 · insert 4,350 · FR · first",
            "Other part: chr2:999 + · MAPQ 7",
        ] {
            assert!(text.lines().any(|shown| shown == line), "{line} in {text}");
        }
        assert_eq!(
            insertion_words(120, 3, Counting::One),
            "Insertion of 3 bp after base 120"
        );
        assert_eq!(
            insertion_words(0, 3, Counting::Zero),
            "Insertion of 3 bp before the first base"
        );
    }

    #[test]
    fn the_settings_give_the_fields_of_a_card() {
        let card = Card {
            track: 1,
            contig: "chr1".to_owned(),
            detail: Detail::Feature(Feature::new("geneA", region(9, 20), Strand::Forward)),
            at: Point::ORIGIN,
            fields: (0..10).map(|at| field(&at.to_string(), "x")).collect(),
            effects: Changes::default(),
            samples: vec![field("Sex", "female")],
        };
        let count = |pinned, most| {
            let (rows, hidden) = shown_fields(&card, pinned, most);
            (rows.len(), hidden)
        };
        assert_eq!(count(false, 6), (6, 5));
        assert_eq!(count(false, 0), (0, 11));
        assert_eq!(count(false, 40), (11, 0));
        assert_eq!(count(true, 0), (11, 0), "an open card has all fields");
        assert!(shown_fields(&card, false, 1).0[0].2, "the sample is first");
    }

    #[test]
    fn variant_cards_show_the_effects_on_transcripts() {
        let effects = [
            "BRCA1 p.Arg1699Trp · c.5095C>T",
            "BRCA1 splice site · c.5074+1G>A",
            "+2 more transcripts",
        ];
        let card = Card {
            track: 1,
            contig: "chr17".to_owned(),
            detail: Detail::Variant {
                variant: site("C", &["T"], None, "."),
                sample: None,
                groups: Vec::new(),
            },
            at: Point::new(100.0, 780.0),
            fields: vec![field("DP", "10")],
            effects: Changes {
                lines: effects[..2].iter().map(|line| (*line).to_owned()).collect(),
                others: 2,
            },
            samples: Vec::new(),
        };
        let text = plain(&card);
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(
            lines[2..],
            ["C > T", effects[0], effects[1], effects[2], "DP: 10"]
        );
        let window = Size::new(1280.0, 800.0);
        for pinned in [false, true] {
            let mut ui = simulator(view(&card, pinned, window));
            let edge = ui.find(selector::id("card")).unwrap().bounds();
            assert!(edge.y + edge.height <= card.at.y, "{pinned} {edge:?}");
            for line in effects {
                let shown = ui.find(line).unwrap().bounds();
                assert!(
                    shown.y + shown.height <= edge.y + edge.height,
                    "{line} {pinned}"
                );
            }
        }
        let tall = Card {
            effects: Changes {
                lines: (0..100)
                    .map(|index| format!("T{index} p.Arg3His"))
                    .collect(),
                others: 1,
            },
            at: Point::new(100.0, 100.0),
            ..card
        };
        assert!(plain(&tall).contains("T99 p.Arg3His\n+1 more transcript\nDP: 10"));
        let window = Size::new(1280.0, 400.0);
        let edge = simulator(view(&tall, true, window))
            .find(selector::id("card"))
            .unwrap()
            .bounds();
        assert!(edge.height <= 400.0 - 8.0, "{edge:?}");
    }

    fn annotation(gene: &str, consequence: &str, impact: Impact, changes: [&str; 2]) -> Annotation {
        Annotation {
            allele: "T".to_owned(),
            consequences: consequence.split('&').map(str::to_owned).collect(),
            impact,
            gene: gene.to_owned(),
            transcript: format!("{gene}-201"),
            biotype: "protein_coding".to_owned(),
            coding: changes[0].to_owned(),
            protein: changes[1].to_owned(),
        }
    }

    #[test]
    fn variant_cards_show_the_annotations_of_the_file() {
        let mut variant = site("C", &["T"], None, ".");
        variant.annotations = Annotations {
            first: vec![
                annotation(
                    "BRCA1",
                    "missense_variant",
                    Impact::Moderate,
                    ["c.5095C>T", "p.Arg1699Trp"],
                ),
                annotation(
                    "NBR2",
                    "intron_variant&non_coding_transcript_variant",
                    Impact::Modifier,
                    ["", ""],
                ),
            ],
            others: 3,
            fields: Vec::new(),
        };
        let lines = [
            "BRCA1 · missense_variant · MODERATE · BRCA1-201:c.5095C>T · p.Arg1699Trp",
            "NBR2 · intron_variant, non_coding_transcript_variant · MODIFIER · NBR2-201",
            "+3 more annotations",
        ];
        let card = Card {
            track: 1,
            contig: "chr17".to_owned(),
            detail: Detail::Variant {
                variant,
                sample: None,
                groups: Vec::new(),
            },
            at: Point::new(100.0, 780.0),
            fields: vec![field("DP", "10")],
            effects: Changes::default(),
            samples: Vec::new(),
        };
        let text = plain(&card);
        let shown: Vec<&str> = text.lines().collect();
        assert_eq!(
            shown[2..],
            ["C > T", lines[0], lines[1], lines[2], "DP: 10"]
        );
        let window = Size::new(1280.0, 800.0);
        for pinned in [false, true] {
            let mut ui = simulator(view(&card, pinned, window));
            let edge = ui.find(selector::id("card")).unwrap().bounds();
            assert!(edge.y + edge.height <= card.at.y, "{pinned} {edge:?}");
            for line in lines {
                let found = ui.find(line).unwrap().bounds();
                assert!(
                    found.y + found.height <= edge.y + edge.height,
                    "{line} {pinned}"
                );
            }
        }
        let Detail::Variant { mut variant, .. } = card.detail else {
            unreachable!();
        };
        variant.alternates.push("G".to_owned());
        variant.annotations.others = 1;
        let both = Card {
            detail: Detail::Variant {
                variant,
                sample: None,
                groups: Vec::new(),
            },
            ..card
        };
        let text = plain(&both);
        assert!(
            text.contains("\nAllele T · BRCA1 · missense_variant"),
            "{text}"
        );
        assert!(text.contains("\n+1 more annotation\n"), "{text}");
    }

    #[test]
    fn cards_with_fields_are_wider_and_scroll_when_tall() {
        let feature = Feature::new("geneA", region(9, 20), Strand::Forward);
        let mut card = Card {
            track: 1,
            contig: "chr1".to_owned(),
            detail: Detail::Feature(feature),
            at: Point::ORIGIN,
            fields: Vec::new(),
            effects: Changes::default(),
            samples: Vec::new(),
        };
        let window = Size::new(1280.0, 400.0);
        let bounds = |card: &Card, pinned: bool| {
            simulator(view(card, pinned, window))
                .find(selector::id("card"))
                .unwrap()
                .bounds()
        };
        assert!((bounds(&card, false).width - 240.0).abs() < 0.5);
        card.fields = (0..60)
            .map(|index| field(&format!("Field {index}"), "x"))
            .collect();
        let hover = bounds(&card, false);
        assert!((hover.width - 320.0).abs() < 0.5, "{hover:?}");
        let pinned = bounds(&card, true);
        assert!(pinned.height > hover.height, "{pinned:?} {hover:?}");
        assert!(pinned.height <= 400.0 - 8.0, "{pinned:?}");
    }

    #[test]
    fn long_words_wrap_inside_the_card() {
        let title = "ENST00000357654.9_BRCA1_201_protein_coding_MANE_Select_transcript_of_BRCA1";
        let label = "molecular_consequence_of_the_variant";
        let value = "NM_007294.4(BRCA1):c.673_680delinsCAGTAT";
        let card = Card {
            track: 1,
            contig: "chr17".to_owned(),
            detail: Detail::Feature(Feature::new(title, region(9, 20), Strand::Forward)),
            at: Point::new(100.0, 780.0),
            fields: vec![field(label, value)],
            effects: Changes::default(),
            samples: Vec::new(),
        };
        let window = Size::new(1280.0, 800.0);
        for pinned in [false, true] {
            let mut ui = simulator(view(&card, pinned, window));
            let edge = ui.find(selector::id("card")).unwrap().bounds();
            assert!(edge.y + edge.height <= card.at.y, "{pinned} {edge:?}");
            for words in [title, label, value] {
                let shown = ui.find(words).unwrap().bounds();
                assert!(shown.height > 20.0, "{words} {pinned} {shown:?}");
                assert!(
                    shown.x + shown.width <= edge.x + edge.width,
                    "{words} {pinned} {shown:?} {edge:?}"
                );
            }
        }
    }

    #[test]
    fn reads_show_length_strand_quality_and_cigar() {
        let read = Alignment {
            name: "read7".to_owned(),
            start: 100,
            flags: REVERSE,
            mapq: 42,
            cigar: vec![(Op::Match, 40), (Op::Deletion, 3), (Op::Match, 60)],
            bases: vec![b'A'; 100],
            qualities: Vec::new(),
            mate: None,
            tags: genie_core::alignment::Tags::default(),
        };
        assert_eq!(read_facts(&read), "100 bp · reverse strand · MAPQ 42");
        assert_eq!(cigar(&read), "CIGAR 40M3D60M");
        let repeat = Alignment { mapq: 0, ..read };
        assert_eq!(
            read_facts(&repeat),
            "100 bp · reverse strand · MAPQ 0 · placed in more than one spot"
        );
    }

    #[test]
    fn long_cigars_end_with_an_ellipsis() {
        let ops = [
            (Op::SoftClip, 30),
            (Op::Match, 221),
            (Op::Insertion, 1),
            (Op::Match, 388),
            (Op::Deletion, 1),
            (Op::Match, 20),
            (Op::Deletion, 1),
            (Op::Match, 85),
            (Op::Insertion, 1),
            (Op::Match, 3),
            (Op::Insertion, 1),
            (Op::Match, 140),
            (Op::SoftClip, 26_637),
        ];
        let read = Alignment {
            name: "long".to_owned(),
            start: 100,
            flags: 0,
            mapq: 60,
            cigar: ops.to_vec(),
            bases: Vec::new(),
            qualities: Vec::new(),
            mate: None,
            tags: genie_core::alignment::Tags::default(),
        };
        assert_eq!(cigar(&read), "CIGAR 30S221M1I388M1D20M1D85M1I3M1I…");
    }
}
