use std::borrow::Cow;
use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::sync::{Arc, Mutex, PoisonError};

use genie_core::alignment::{Alignment, Inserts, PAIRED, REVERSE, SECONDARY, SUPPLEMENTARY};
use genie_core::association::Association;
use genie_core::cells::CellMap;
use genie_core::contact::ContactMap;
use genie_core::haplotag::Phased;
use genie_core::hgvs::Hgvs;
use genie_core::interaction::Interaction;
use genie_core::isoform::{Chain, Chains, Isoform};
use genie_core::ld::Matrix;
use genie_core::methylation::{Methylation, Site, Tally};
use genie_core::pileup::{Coverage, Junction, Junctions, Read, Sampler, motif_strand, sort_rows};
use genie_core::review::{Key, Review, Reviews};
use genie_core::samples::{Arrangement, Choice, Table};
use genie_core::segment::Segment;
use genie_core::signal::{Summary, reduce as signal_reduce};
use genie_core::species::Comparison;
use genie_core::trio::{self, Trio};
use genie_core::variant::{Call, Fraction, Variant};
use genie_core::{Assembly, Feature, Named, Names, Region, Strand, Viewport};
use genie_formats::features::Kind;
use genie_formats::fields::{self, Field, Rule};
use genie_formats::{bbi, bed, bedmethyl, genepred, gfa, gff, gzip, htsget, tabix, vcf};
use genie_render::alignments::{self, Look, MethylationLane};
use genie_render::consensus::Lane;
use genie_render::features::Mode;
use genie_render::rows;
use genie_render::samples::Rows;
use genie_render::scene::Hue;
use genie_render::signal::{Operation, Scale, Style};

use crate::location::{Location, Reader};
use crate::reference::Reference;

mod against;
pub mod allelic;
pub mod around;
mod cells;
pub mod circle;
mod columns;
mod consensus;
mod contacts;
pub mod domains;
pub mod exons;
mod features;
mod fragments;
pub mod graphs;
mod gwas;
mod job;
pub mod junctions;
mod lift;
mod links;
pub mod listing;
pub mod made;
pub mod motifs;
pub mod protein;
pub mod ratio;
pub(crate) mod reads;
mod segments;
#[cfg(test)]
mod served;
mod signal;
mod species;
pub mod support;
mod variants;

pub use against::{Rival, can_compare, differences};
pub use cells::{CellLanes, Cells, barcode};
pub use columns::{ColumnFile, Pick};
pub use contacts::{ContactFile, Showing};
pub use domains::DomainFile;
pub use features::FeatureFile;
pub use fragments::FragmentFile;
pub use graphs::GraphFile;
pub use gwas::GwasFile;
pub use job::Job;
pub use junctions::JunctionFile;
pub use lift::{Lift, load_lifted};
pub use links::LinkFile;
pub use made::{Made, MadeFile};
pub use motifs::MotifFile;
pub use ratio::{Depths, RatioFile, Ratios};
pub use reads::{Cut, ReadFile};
pub use segments::SegmentFile;
pub use signal::SignalFile;
pub use species::{Species, SpeciesFile};
pub use variants::VariantFile;
use variants::rule_names;

pub const FEATURE_SPAN: u64 = 10_000_000;
pub const WINDOW: u64 = 50;
const DEPTH: usize = 100;
/// The most reads that genie keeps of a region when it down-samples. This limits the memory of
/// wide regions of deep data.
const MOST_READS: u64 = 400_000;
const READ_GAP: u64 = 2;
pub const PLAIN_LIMIT: u64 = 50 << 20;
const SEARCH: u64 = 1 << 20;
const DENSITY_BUDGET: u64 = 16 << 20;
const SNIFF_LINES: usize = 50;

#[derive(Debug)]
pub enum Format {
    Features(FeatureFile),
    Variants(VariantFile),
    Reads(ReadFile),
    Signal(SignalFile),
    Links(LinkFile),
    Segments(SegmentFile),
    Contacts(ContactFile),
    Columns(ColumnFile),
    Gwas(GwasFile),
    Junctions(JunctionFile),
    Fragments(FragmentFile),
    /// The ratio of the depths of two read tracks, with no file of its own.
    Ratio(RatioFile),
    /// The blocks of a multiple alignment, which have the bases of other species.
    Species(SpeciesFile),
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Prepared {
    pub data: Location,
    pub index: Option<Location>,
}

#[derive(Debug)]
pub struct Source {
    pub location: Location,
    pub data: Option<Location>,
    pub name: String,
    pub format: Format,
}

impl PartialEq for Source {
    fn eq(&self, other: &Self) -> bool {
        self.location == other.location
    }
}

impl Source {
    pub fn data(&self) -> &Location {
        self.data.as_ref().unwrap_or(&self.location)
    }

    /// Whether the track can open its file only with an index.
    pub fn needs_index(&self) -> bool {
        match &self.format {
            Format::Reads(_) => true,
            Format::Variants(file) => {
                matches!(file, VariantFile::Indexed { .. } | VariantFile::Bcf { .. })
            }
            _ => false,
        }
    }

    /// The places where the index of the file can be. A file that has its index inside, or that
    /// genie reads whole, has none.
    pub fn indexes(&self) -> Vec<Location> {
        let ends: &[&str] = match &self.format {
            Format::Reads(file) if file.is_cram() => &["crai"],
            Format::Reads(_) => &["bai", "csi"],
            _ if is_compressed(&self.name) || is_bcf(&self.name) => &["tbi", "csi"],
            _ => &[],
        };
        let beside = ends
            .iter()
            .map(|end| self.location.with_suffix(&format!(".{end}")));
        let instead = ends.iter().map(|end| self.location.with_extension(end));
        beside.chain(instead.filter(|_| self.has_reads())).collect()
    }

    pub fn contigs(&self) -> &[String] {
        match &self.format {
            Format::Features(file) => file.contigs(),
            Format::Variants(file) => file.contigs(),
            Format::Reads(file) => &file.contigs,
            Format::Signal(file) => file.contigs(),
            Format::Links(file) => file.contigs(),
            Format::Segments(file) => file.contigs(),
            Format::Contacts(file) => file.contigs(),
            Format::Columns(file) => file.contigs(),
            Format::Gwas(file) => file.contigs(),
            Format::Junctions(file) => file.contigs(),
            Format::Fragments(file) => file.contigs(),
            Format::Ratio(file) => file.contigs(),
            Format::Species(file) => file.contigs(),
        }
    }

    /// The length of a contig in the header of the file, by its name in the file.
    pub fn length(&self, contig: &str) -> Option<u64> {
        match &self.format {
            Format::Reads(file) => {
                let at = file.contigs.iter().position(|name| name == contig)?;
                file.lengths.get(at).copied()
            }
            Format::Variants(file) => file.length(contig),
            Format::Features(FeatureFile::BigBed { index })
            | Format::Signal(SignalFile::BigWig { index }) => index.length(contig),
            _ => None,
        }
    }

    /// The name in the file of each contig of an assembly.
    pub fn names_on(&self, assembly: &Assembly) -> Vec<Option<String>> {
        match &self.format {
            Format::Gwas(file) => file.names_on(assembly),
            _ => contig_names(self.contigs(), assembly),
        }
    }

    /// True for the ratio of the depths of two read tracks.
    pub fn has_ratio(&self) -> bool {
        matches!(self.format, Format::Ratio(_))
    }

    /// True for a multiple alignment, which shows the bases of other species.
    pub fn has_species(&self) -> bool {
        matches!(self.format, Format::Species(_))
    }

    /// True for a fragment file of single-cell ATAC-seq.
    pub fn has_fragments(&self) -> bool {
        matches!(self.format, Format::Fragments(_))
    }

    pub fn has_associations(&self) -> bool {
        matches!(self.format, Format::Gwas(_))
    }

    pub fn has_contacts(&self) -> bool {
        matches!(self.format, Format::Contacts(_))
    }

    pub fn has_columns(&self) -> bool {
        matches!(self.format, Format::Columns(_))
    }

    /// The normalizations of a Hi-C file, and the place of the one that a choice shows.
    pub fn normalizations(&self, choice: Option<u8>) -> (&[String], usize) {
        match &self.format {
            Format::Contacts(file) => (file.normalizations(), file.normalization(choice)),
            _ => (&[], 0),
        }
    }

    /// The graph of a file with a pangenome.
    pub fn graph(&self) -> Option<&GraphFile> {
        match &self.format {
            Format::Variants(VariantFile::Graph(file)) => Some(file),
            _ => None,
        }
    }

    pub fn is_bigbed(&self) -> bool {
        matches!(self.format, Format::Features(FeatureFile::BigBed { .. }))
    }

    /// The motifs of a track of motif sites.
    pub fn motifs(&self) -> Option<&MotifFile> {
        match &self.format {
            Format::Features(FeatureFile::Motifs(file)) => Some(file),
            _ => None,
        }
    }

    /// What a track made from the reference shows, or nothing for the track of a file.
    pub fn made(&self) -> Option<&Made> {
        match &self.format {
            Format::Features(FeatureFile::Made(file)) | Format::Signal(SignalFile::Gc(file)) => {
                Some(&file.made)
            }
            _ => None,
        }
    }

    pub fn has_lookup(&self) -> bool {
        matches!(&self.format, Format::Features(FeatureFile::BigBed { index }) if index.has_lookup())
    }

    pub fn has_colors(&self) -> bool {
        matches!(&self.format, Format::Features(file) if file.has_colors()) || self.has_links()
    }

    pub fn has_links(&self) -> bool {
        matches!(self.format, Format::Links(_))
    }

    /// True for a file of splice junctions, such as a `SJ.out.tab` file of STAR.
    pub fn has_junctions(&self) -> bool {
        matches!(self.format, Format::Junctions(_))
    }

    pub fn has_features(&self) -> bool {
        matches!(self.format, Format::Features(_))
    }

    /// True for a track of protein domains, which shows the domains of its file on the
    /// transcripts of the other feature tracks.
    pub fn has_domains(&self) -> bool {
        self.domains().is_some()
    }

    /// The domains of a domain file.
    pub fn domains(&self) -> Option<&DomainFile> {
        match &self.format {
            Format::Features(FeatureFile::Domains(file)) => Some(file),
            _ => None,
        }
    }

    /// The own features of a track for them. Other tracks have none.
    pub fn own(&self) -> Option<&[genie_core::Mark]> {
        match &self.format {
            Format::Features(FeatureFile::Made(file)) if file.is_own() => Some(&file.own),
            _ => None,
        }
    }

    /// The same track of own features with other features.
    pub fn with_own(&self, own: Vec<genie_core::Mark>) -> Option<Self> {
        let Format::Features(FeatureFile::Made(file)) = &self.format else {
            return None;
        };
        Some(Self {
            location: self.location.clone(),
            data: self.data.clone(),
            name: self.name.clone(),
            format: Format::Features(FeatureFile::Made(file.with_own(own))),
        })
    }

    pub fn has_segments(&self) -> bool {
        matches!(self.format, Format::Segments(_))
    }

    /// The name of the value column of a segment file, as its header gives it.
    pub fn segment_column(&self) -> &str {
        match &self.format {
            Format::Segments(file) => &file.segments.value,
            _ => "",
        }
    }

    pub fn has_signal(&self) -> bool {
        matches!(self.format, Format::Signal(_))
    }

    pub fn is_bedmethyl(&self) -> bool {
        matches!(&self.format, Format::Signal(file) if file.is_bedmethyl())
    }

    pub fn modifications(&self) -> &[String] {
        match &self.format {
            Format::Signal(file) => file.codes(),
            _ => &[],
        }
    }

    pub fn has_reads(&self) -> bool {
        matches!(self.format, Format::Reads(_))
    }

    pub fn has_variants(&self) -> bool {
        matches!(self.format, Format::Variants(_))
    }

    /// True for the pairwise alignments of a PAF file, which a dot plot can show.
    pub fn is_paf(&self) -> bool {
        matches!(
            self.format,
            Format::Features(
                FeatureFile::Table {
                    kind: Kind::Paf,
                    ..
                } | FeatureFile::Indexed {
                    kind: Kind::Paf,
                    ..
                }
            )
        )
    }

    pub fn can_jump(&self) -> bool {
        matches!(self.format, Format::Features(_) | Format::Variants(_)) && !self.has_domains()
    }

    pub fn samples(&self) -> &[String] {
        match &self.format {
            Format::Variants(file) => file.samples(),
            Format::Segments(file) => file.samples(),
            _ => &[],
        }
    }

    /// The samples of the read groups of a read file (SM of @RG).
    pub fn read_samples(&self) -> &[String] {
        match &self.format {
            Format::Reads(file) => &file.samples,
            _ => &[],
        }
    }

    /// The widest view that shows data.
    pub fn span(&self) -> u64 {
        match &self.format {
            Format::Features(file) => file.span(),
            Format::Variants(file) => file.span(),
            Format::Reads(_) => ReadFile::SPAN,
            Format::Signal(file) => file.span(),
            Format::Links(file) => file.span(),
            Format::Segments(_) | Format::Contacts(_) | Format::Junctions(_) | Format::Ratio(_) => {
                u64::MAX
            }
            Format::Columns(_) => FEATURE_SPAN,
            Format::Gwas(file) => file.span(),
            Format::Fragments(file) => file.span(),
            Format::Species(file) => file.span(),
        }
    }

    /// The widest view that shows the features or the variants of a file. Wider views show
    /// their density, if the file can give one.
    pub fn detail(&self) -> u64 {
        match &self.format {
            Format::Features(_) => FEATURE_SPAN,
            Format::Variants(_) => VariantFile::SPAN,
            _ => u64::MAX,
        }
    }

    pub fn has_density(&self) -> bool {
        self.detail() < self.span()
    }

    /// What a density of the file counts per Mb. A bigBed density shows the depth of the
    /// features instead.
    pub fn unit(&self) -> Option<&'static str> {
        match &self.format {
            Format::Variants(_) => Some("variants"),
            Format::Features(file) if !matches!(file, FeatureFile::BigBed { .. }) => {
                Some("features")
            }
            _ => None,
        }
    }

    /// Whether a view with this number of bases shows the features or the variants, and not their
    /// density.
    pub fn detailed(&self, bases: u64) -> bool {
        bases <= self.detail()
    }
}

/// What a panel shows of a contig.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Frame {
    pub contig: usize,
    pub visible: Region,
    pub step: u64,
    /// The bases of the panel. In the whole-genome view, it is the bases of the longest
    /// chromosome, so that short chromosomes show the same kind of data as long ones.
    pub widest: u64,
}

impl Frame {
    /// The frame of a panel that decides for itself what it shows.
    pub fn new(contig: usize, viewport: Viewport) -> Self {
        let visible = viewport.visible();
        Self {
            contig,
            visible,
            step: step(viewport.scale()),
            widest: visible.len(),
        }
    }

    fn within(self, contig: usize, region: Region) -> bool {
        self.contig == contig
            && region.start() <= self.visible.start()
            && self.visible.end() <= region.end()
    }
}

/// The records of each part of a region, as densities per Mb.
fn density(region: Region, step: u64, starts: impl IntoIterator<Item = u64>) -> Loaded {
    let mut tally = genie_core::signal::Tally::new(region, step);
    for start in starts {
        tally.add(start);
    }
    Loaded::signal(region, tally.summaries(), step)
}

pub use genie_core::signal::step;

#[derive(Debug, PartialEq)]
pub struct Signal {
    pub summaries: Vec<Summary>,
    pub step: u64,
    pub sites: Vec<Site>,
    pub kept: Option<Kept>,
}

/// The features of a zoomed-out bigBed density that the filter keeps, and all of its features.
#[derive(Debug, PartialEq)]
pub struct Kept {
    pub kept: Vec<Region>,
    pub all: Vec<Region>,
}

impl Kept {
    pub fn counts(&self, visible: Region) -> (usize, usize) {
        let count = |spans: &[Region]| {
            spans
                .iter()
                .filter(|span| span.intersection(visible).is_some())
                .count()
        };
        (count(&self.kept), count(&self.all))
    }
}

#[derive(Debug, PartialEq)]
pub struct Calls {
    pub variants: Vec<Variant>,
    pub samples: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Grouping {
    #[default]
    None,
    Phase,
    Strand,
    /// The value of a tag, for example CB for the cell of a read.
    Tag([u8; 2]),
    /// The cell type of the barcode of a read, from the cell table of the track.
    Cell,
    /// The epiallele of a read, which is its pattern of methylation at CpGs, with this number of
    /// epialleles.
    Epiallele(u8),
    /// The allele of a tandem repeat in a read that spans it.
    Repeat(RepeatKey),
}

/// The longest motif of a repeat that reads group by.
const MOST_KEY_MOTIF: usize = 24;

/// A tandem repeat that the reads of a read track group by, with its bases on the reference and
/// its motif.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RepeatKey {
    start: u64,
    end: u64,
    motif: [u8; MOST_KEY_MOTIF],
    size: u8,
}

impl RepeatKey {
    /// A repeat with bases and a motif of 1 to 24 bases of A, C, G and T.
    pub fn new(span: Region, motif: &str) -> Option<Self> {
        let bytes = motif.trim().as_bytes();
        let good = !span.is_empty()
            && (1..=MOST_KEY_MOTIF).contains(&bytes.len())
            && bytes.iter().all(|base| b"ACGTacgt".contains(base));
        if !good {
            return None;
        }
        let mut stored = [0; MOST_KEY_MOTIF];
        for (slot, base) in stored.iter_mut().zip(bytes) {
            *slot = base.to_ascii_uppercase();
        }
        Some(Self {
            start: span.start(),
            end: span.end(),
            motif: stored,
            size: u8::try_from(bytes.len()).ok()?,
        })
    }

    pub fn span(&self) -> Region {
        Region::between(self.start, self.end)
    }

    pub fn motif(&self) -> &str {
        std::str::from_utf8(&self.motif[..usize::from(self.size)]).unwrap_or("")
    }
}

/// The motif of a tandem repeat feature. It is the first motif of a TRGT catalog (MOTIFS=CAG),
/// or a field named motif or sequence, as the simple repeats of UCSC have. It can also be a name
/// of bases such as CAG, (CAG)n or (CAG)21.
pub fn repeat_motif(name: &str, fields: &[Field]) -> Option<String> {
    let bases = |text: &str| {
        let text = text.trim();
        let good = (1..=MOST_KEY_MOTIF).contains(&text.len())
            && text.bytes().all(|base| b"ACGTacgt".contains(&base));
        good.then(|| text.to_ascii_uppercase())
    };
    if let Some(motifs) = name
        .split(';')
        .find_map(|part| part.trim().strip_prefix("MOTIFS="))
    {
        return bases(motifs.split(',').next()?);
    }
    let field = fields.iter().find(|field| {
        field.label.eq_ignore_ascii_case("motif") || field.label.eq_ignore_ascii_case("sequence")
    });
    if let Some(found) = field.and_then(|field| bases(&field.value)) {
        return Some(found);
    }
    let name = name.trim();
    match name.strip_prefix('(').and_then(|rest| rest.split_once(')')) {
        Some((motif, copies)) => {
            let copies = copies.trim();
            let counted = copies.is_empty()
                || copies == "n"
                || copies
                    .bytes()
                    .all(|byte| byte.is_ascii_digit() || byte == b'.');
            counted.then(|| bases(motif)).flatten()
        }
        None => bases(name),
    }
}

/// The numbers of epialleles that a read track can find.
pub const EPIALLELES: [u8; 3] = [2, 3, 4];

/// The most groups of a tag before genie puts the smallest ones together.
const TAG_GROUPS: usize = 30;

/// The name of a tag as text, for example "CB".
pub fn tag_name(name: [u8; 2]) -> String {
    String::from_utf8_lossy(&name).into_owned()
}

/// A tag name of two letters or digits, such as NM or CB.
pub fn tag(text: &str) -> Option<[u8; 2]> {
    let bytes: [u8; 2] = text.trim().as_bytes().try_into().ok()?;
    bytes.iter().all(u8::is_ascii_alphanumeric).then_some(bytes)
}

/// The text values of a tag, each with a number for its group.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Values {
    names: Vec<String>,
    numbers: HashMap<String, i64>,
    /// The group of each read of a pile whose groups come from all its reads, by the place of
    /// the read. The group is its epiallele, or its allele of a repeat.
    members: Vec<Option<u8>>,
    /// The short names of those groups, as HP1 or Allele 2.
    labels: Vec<String>,
    /// The names of the rows of the alleles of a repeat, with their copies and reads.
    headings: Vec<String>,
    /// The calls of each epiallele at each CpG.
    sites: Vec<Vec<Site>>,
    /// The cell type of each read of a pile with epialleles, by the place of the read.
    kinds: Vec<Option<usize>>,
    /// The names of the cell types.
    types: Vec<String>,
}

impl Values {
    fn add(&mut self, text: &str) {
        if !self.numbers.contains_key(text) {
            let number = i64::try_from(self.names.len()).unwrap_or(i64::MAX);
            self.numbers.insert(text.to_owned(), number);
            self.names.push(text.to_owned());
        }
    }

    fn number(&self, text: &str) -> i64 {
        self.numbers.get(text).copied().unwrap_or(-1)
    }

    /// Gives a text the number of a value, as the barcode of a cell the number of its type.
    fn alias(&mut self, text: &str, number: usize) {
        if !self.numbers.contains_key(text) {
            let number = i64::try_from(number).unwrap_or(i64::MAX);
            self.numbers.insert(text.to_owned(), number);
        }
    }

    fn name(&self, number: i64) -> &str {
        usize::try_from(number)
            .ok()
            .and_then(|index| self.names.get(index))
            .map_or("", String::as_str)
    }
}

/// The options that change the data that a track loads. The flags are toggles of the read menu,
/// each on its own, so they stay flags.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[allow(clippy::struct_excessive_bools)]
pub struct Options {
    pub duplicates: bool,
    pub clips: bool,
    pub downsample: bool,
    pub group: Grouping,
    pub methyl: Methyl,
    /// Reads with a lower MAPQ stay hidden.
    pub mapq: u8,
    pub kinds: Kinds,
    /// The tag whose most common values color the reads.
    pub color: Option<[u8; 2]>,
    pub contacts: Showing,
    /// What a table with a tabix index shows.
    pub table: Pick,
    /// A number that changes with the lift, the file and the filter of the track. Data of an
    /// earlier load does not show then.
    pub turn: u16,
    /// Whether the two mates of a pair share a row, with a line between them.
    pub mates: bool,
    /// The sample of a variant track whose B-allele frequency shows in a lane under the sites.
    pub baf: Option<usize>,
    /// The samples whose LD shows in a lane under the sites of a variant track. It is 0 for all
    /// samples, or the key of a group of the samples.
    pub ld: Option<u64>,
    /// The variant track and the sample whose phased SNVs give haplotypes to the reads of a
    /// read track that have no HP tag.
    pub phase: Option<Phase>,
    /// A number that changes each time the cell table of the track or its column changes. Data of
    /// the earlier cell types then does not show.
    pub cells: u16,
    /// The IDs of the two read tracks of a depth ratio track. The ratio is the depth of the first
    /// over the depth of the second.
    pub depths: Option<(u64, u64)>,
    /// The ID of the variant track that a variant track compares its variants with.
    pub against: Option<u64>,
}

/// The phased SNVs of a sample of a variant track, which give haplotypes to reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Phase {
    /// The ID of the variant track.
    pub track: u64,
    /// The sample of the variant track.
    pub sample: usize,
}

/// The kinds of reads that show besides primary reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Kinds {
    pub secondary: bool,
    pub supplementary: bool,
    /// Reads that failed the quality checks of the sequencer (flag 0x200).
    pub failed: bool,
}

impl Default for Kinds {
    fn default() -> Self {
        Self {
            secondary: false,
            supplementary: true,
            failed: false,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Methyl {
    pub code: u8,
    pub separate: bool,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            duplicates: false,
            clips: false,
            downsample: true,
            group: Grouping::None,
            methyl: Methyl::default(),
            mapq: 0,
            kinds: Kinds::default(),
            color: None,
            contacts: Showing::default(),
            table: Pick::default(),
            turn: 0,
            mates: false,
            baf: None,
            ld: None,
            phase: None,
            cells: 0,
            depths: None,
            against: None,
        }
    }
}

/// A comparison of the values of a signal track with the values of another signal track.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Math {
    /// The other track.
    pub other: u64,
    pub operation: Operation,
}

#[derive(Debug, Clone, Copy, PartialEq)]
#[allow(clippy::struct_excessive_bools)]
pub struct Plot {
    pub style: Style,
    pub linked: bool,
    pub look: Look,
    pub colors: bool,
    pub range: Option<Scale>,
    /// Whether a read track shows the consensus of its reads in a lane. Reads in groups have a
    /// lane for each group.
    pub consensus: bool,
    /// Whether a read track shows a Sashimi plot of its coverage and its splice junctions.
    pub sashimi: bool,
    /// Whether a variant track shows its variants as a graph in a lane.
    pub graph: bool,
    /// Whether a read track shows its isoforms, with a row for each chain of splice junctions of
    /// its reads in place of the reads.
    pub isoforms: bool,
    /// Whether a track with a cell table shows a lane with the coverage of each cell type, in
    /// place of the reads.
    pub cells: bool,
    /// The fewest reads of a splice junction that the Sashimi plot of a read track shows.
    pub junction_reads: u32,
    /// The comparison that a signal track shows instead of its own values.
    pub math: Option<Math>,
    /// The place of the viewpoint of the virtual 4C of a Hi-C track.
    pub viewpoint: Option<u64>,
    /// What the splice junctions of a read track compare with.
    pub splicing: Option<Splice>,
}

/// What the splice junctions of a read track compare with, in a splicing difference.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Splice {
    /// The first two groups of the reads of the track.
    Groups,
    /// The reads of another read track.
    Track(u64),
}

/// The splicing difference of a read track, with the names of its two groups or of the two
/// tracks. It has the difference of each junction of the two, in their order on the contig.
pub type SpliceDifference = ((String, String), Vec<genie_core::splicing::Difference>);

impl Default for Plot {
    fn default() -> Self {
        Self {
            style: Style::default(),
            linked: false,
            look: Look {
                pairs: true,
                mods: false,
                difference: false,
            },
            colors: true,
            range: None,
            consensus: false,
            sashimi: false,
            graph: false,
            isoforms: false,
            cells: false,
            junction_reads: 1,
            math: None,
            viewpoint: None,
            splicing: None,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Toggle {
    Duplicates,
    Clips,
    Downsample,
    Join,
    Secondary,
    Supplementary,
    Failed,
    /// The two mates of a pair on one row, with a line between them.
    Mates,
}

impl Options {
    #[must_use]
    pub fn toggled(self, toggle: Toggle) -> Self {
        let mut options = self;
        let flag = match toggle {
            Toggle::Duplicates => &mut options.duplicates,
            Toggle::Clips => &mut options.clips,
            Toggle::Downsample => &mut options.downsample,
            Toggle::Join => &mut options.methyl.separate,
            Toggle::Secondary => &mut options.kinds.secondary,
            Toggle::Supplementary => &mut options.kinds.supplementary,
            Toggle::Failed => &mut options.kinds.failed,
            Toggle::Mates => &mut options.mates,
        };
        *flag = !*flag;
        options
    }

    /// The options after a change of what a Hi-C map or a table shows. A change of the lowest
    /// MAPQ of the reads, or of the tag that colors the reads, also gives new options.
    #[must_use]
    pub fn changed(self, change: Change) -> Self {
        let mut options = self;
        match change {
            Change::Normalization(place) => options.contacts.normalization = Some(place),
            Change::Ratio => options.contacts.ratio = !options.contacts.ratio,
            Change::Column(pick) => options.table = pick,
            Change::Mapq(floor) => options.mapq = floor,
            Change::Baf(sample) => options.baf = sample,
            Change::Phase(phase) => options.phase = phase,
            Change::Color(name) => {
                options.color = if options.color == Some(name) {
                    None
                } else {
                    Some(name)
                };
            }
            _ => {}
        }
        options
    }

    pub fn is_on(self, toggle: Toggle) -> bool {
        match toggle {
            Toggle::Duplicates => self.duplicates,
            Toggle::Clips => self.clips,
            Toggle::Downsample => self.downsample,
            Toggle::Join => !self.methyl.separate,
            Toggle::Secondary => self.kinds.secondary,
            Toggle::Supplementary => self.kinds.supplementary,
            Toggle::Failed => self.kinds.failed,
            Toggle::Mates => self.mates,
        }
    }
}

#[derive(Debug, PartialEq)]
pub struct Annotation {
    pub features: Vec<Feature>,
    pub rows: Vec<usize>,
    pub count: usize,
}

#[derive(Debug, PartialEq)]
pub struct Pile {
    pub coverage: Coverage,
    /// The windows where down-sampling left reads out, with the number of those reads.
    pub left: Vec<(Region, u32)>,
    pub reference: Vec<u8>,
    pub offset: u64,
    pub reads: Vec<Read>,
    pub junctions: Vec<Junction>,
    /// The chains of splice junctions of all reads with the group of each read, also the reads
    /// that down-sampling hides. It also has the first and the last base of each read without a
    /// junction.
    pub chains: (Vec<Chain<GroupKey>>, Vec<Region>),
    /// The isoforms of the chains, which genie finds again only when the introns of the open
    /// transcripts change.
    pub isoforms: Memo<Vec<Isoform<GroupKey>>>,
    /// The splicing difference of the pile, which genie finds again only when what it compares
    /// with changes.
    pub splicing: Memo<Option<Arc<SpliceDifference>>>,
    /// The alleles of a tandem repeat, which genie finds again only for another repeat.
    alleles: Memo<RepeatAlleles>,
    /// The lanes with the consensus of the reads, which genie finds when they first show.
    consensus: Memo<Vec<Lane>>,
    pub methylation: Methylation<GroupKey>,
    pub rows: Vec<usize>,
    pub count: usize,
    pub groups: Vec<(usize, String)>,
    pub grouping: Grouping,
    /// Whether the two mates of a pair share a row.
    pub mates: bool,
    /// The text values of the tag that groups the reads.
    pub values: Values,
    /// The hue of each read when the track colors reads by a tag, or nothing.
    pub hues: Vec<Option<Hue>>,
    /// The coverage of each lane of cell types, when the track has a cell table.
    pub cells: Option<CellLanes>,
}

/// A value that the view finds once and keeps. The view finds it again only when its key changes.
/// Two memos are equal whatever they keep, so that piles stay equal when only a memo differs.
pub struct Memo<T>(Mutex<Option<(u64, Arc<T>)>>);

impl<T> Default for Memo<T> {
    fn default() -> Self {
        Self(Mutex::new(None))
    }
}

impl<T> Memo<T> {
    /// The value for a key. The same key gives the kept value, and another key gives a new value.
    pub fn get_or(&self, key: u64, make: impl FnOnce() -> T) -> Arc<T> {
        let mut kept = self.0.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some((known, value)) = kept.as_ref()
            && *known == key
        {
            return Arc::clone(value);
        }
        let value = Arc::new(make());
        *kept = Some((key, Arc::clone(&value)));
        value
    }
}

impl<T> std::fmt::Debug for Memo<T> {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str("Memo")
    }
}

impl<T> PartialEq for Memo<T> {
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

impl Pile {
    /// The alleles of a tandem repeat in the reads, as `repeat_alleles` finds them.
    pub fn alleles(&self, span: Region, motif: &str) -> Arc<RepeatAlleles> {
        use std::hash::{BuildHasher, BuildHasherDefault, DefaultHasher};
        let key = BuildHasherDefault::<DefaultHasher>::default().hash_one((span, motif));
        self.alleles
            .get_or(key, || repeat_alleles(&self.reads, span, motif))
    }
}

pub type GroupKey = (u8, i64);
/// The group of the reads of the smallest values when a tag has too many values.
const OTHER: GroupKey = (3, 0);

/// The group of the read at a place in the reads of a pile.
fn group_key(reads: &[Read], index: usize, grouping: Grouping, values: &Values) -> GroupKey {
    if matches!(grouping, Grouping::Epiallele(_) | Grouping::Repeat(_)) {
        return member_key(values.members.get(index).copied().flatten());
    }
    alignment_group(&reads[index].alignment, grouping, values)
}

/// The group of an epiallele or an allele of a repeat, from 0, or of the reads without one.
fn member_key(member: Option<u8>) -> GroupKey {
    member.map_or((1, 0), |at| (0, i64::from(at)))
}

/// The name of the row of a group. An epiallele or an allele of a repeat has its name in a list,
/// and other groups have the name of the group.
fn group_heading(
    grouping: Grouping,
    key: GroupKey,
    (values, names): (&Values, &[String]),
) -> String {
    if let (Grouping::Epiallele(_) | Grouping::Repeat(_), (0, at)) = (grouping, key)
        && let Some(name) = usize::try_from(at).ok().and_then(|at| names.get(at))
    {
        return name.clone();
    }
    group_label(grouping, key, values)
}

/// The group of a read. Numbers of a tag come first in their order, then text values, then reads
/// without the tag.
fn alignment_group(alignment: &Alignment, grouping: Grouping, values: &Values) -> GroupKey {
    match grouping {
        Grouping::None => (0, 0),
        Grouping::Phase => alignment.tags.phase.map_or((1, 0), |phase| (0, phase)),
        Grouping::Strand => (u8::from(alignment.has(REVERSE)), 0),
        Grouping::Tag(name) => match alignment.tags.get(name) {
            None => (2, 0),
            Some(text) => text
                .parse::<i64>()
                .map_or_else(|_| (1, values.number(text)), |number| (0, number)),
        },
        Grouping::Cell => barcode(alignment)
            .and_then(|barcode| values.numbers.get(barcode))
            .map_or((2, 0), |&number| (1, number)),
        // A read gets its epiallele or its allele when the pile has all its reads.
        Grouping::Epiallele(_) | Grouping::Repeat(_) => member_key(None),
    }
}

fn group_label(grouping: Grouping, key: (u8, i64), values: &Values) -> String {
    match (grouping, key) {
        (Grouping::Phase, (0, phase)) => alignments::haplotype(Some(phase)),
        (Grouping::Phase, _) => alignments::haplotype(None),
        (Grouping::Strand, (0, _)) => "Forward strand".to_owned(),
        (Grouping::Strand, _) => "Reverse strand".to_owned(),
        (Grouping::Tag(name), (0, number)) => format!("{} {number}", tag_name(name)),
        (Grouping::Tag(name), (1, number)) => {
            format!("{} {}", tag_name(name), values.name(number))
        }
        (Grouping::Tag(name), (3, _)) => format!("Other {} values", tag_name(name)),
        (Grouping::Tag(name), _) => format!("No {}", tag_name(name)),
        (Grouping::Cell, (1, number)) => values.name(number).to_owned(),
        (Grouping::Cell, (3, _)) => "Other cell types".to_owned(),
        (Grouping::Cell, _) => "No cell type".to_owned(),
        (Grouping::Epiallele(_), (0, at)) => format!("Epiallele {}", at + 1),
        (Grouping::Epiallele(_), _) => "No epiallele".to_owned(),
        (Grouping::Repeat(_), (0, at)) => usize::try_from(at)
            .ok()
            .and_then(|at| values.labels.get(at).cloned())
            .unwrap_or_else(|| format!("Allele {}", at + 1)),
        (Grouping::Repeat(_), _) => "Not spanning".to_owned(),
        (Grouping::None, _) => String::new(),
    }
}

/// Puts the reads of all but the largest groups of a tag in one group.
fn fewer(keys: &mut [GroupKey]) {
    let mut sizes: HashMap<GroupKey, usize> = HashMap::new();
    for key in keys.iter() {
        *sizes.entry(*key).or_default() += 1;
    }
    if sizes.len() <= TAG_GROUPS {
        return;
    }
    let mut largest: Vec<(GroupKey, usize)> = sizes.into_iter().collect();
    largest.sort_by(|(a, first), (b, second)| second.cmp(first).then(a.cmp(b)));
    let kept: HashSet<GroupKey> = largest
        .iter()
        .take(TAG_GROUPS - 1)
        .map(|(key, _)| *key)
        .collect();
    for key in keys.iter_mut() {
        if !kept.contains(key) {
            *key = OTHER;
        }
    }
}

/// The rows of some reads. Each read goes in the first free row. With `mates`, the two mates of a
/// pair share a row. It is the first row that is free from the start of one mate to the end of the
/// other.
fn layout(reads: &[Read], chosen: &[usize], mates: bool) -> Vec<usize> {
    let extent = |&index: &usize| reads[index].extent;
    if !mates {
        return rows::pack(chosen, extent, READ_GAP);
    }
    let mut units: Vec<(Region, Vec<usize>)> = Vec::new();
    let mut open: HashMap<&str, usize> = HashMap::new();
    for (place, &index) in chosen.iter().enumerate() {
        let read = &reads[index];
        let alignment = &read.alignment;
        let primary =
            alignment.has(PAIRED) && !alignment.has(SECONDARY) && !alignment.has(SUPPLEMENTARY);
        if primary {
            if let Some(unit) = open.remove(alignment.name.as_str()) {
                units[unit].0 = units[unit].0.hull(read.extent);
                units[unit].1.push(place);
                continue;
            }
            open.insert(&alignment.name, units.len());
        }
        units.push((read.extent, vec![place]));
    }
    let packed = rows::pack(&units, |(span, _)| *span, READ_GAP);
    let mut rows = vec![0; chosen.len()];
    for ((_, places), row) in units.iter().zip(packed) {
        for &place in places {
            rows[place] = row;
        }
    }
    rows
}

/// The group of each of some reads of a pile, and the groups in the order of their rows.
fn groups_of(
    reads: &[Read],
    members: &[usize],
    (grouping, values): (Grouping, &Values),
) -> (Vec<GroupKey>, Vec<GroupKey>) {
    let mut keys: Vec<GroupKey> = members
        .iter()
        .map(|&index| group_key(reads, index, grouping, values))
        .collect();
    let tagged = matches!(grouping, Grouping::Tag(_));
    if tagged {
        fewer(&mut keys);
    }
    let mut order = keys.clone();
    order.sort_unstable();
    order.dedup();
    if tagged {
        order.sort_by(|a, b| {
            a.0.cmp(&b.0).then_with(|| match a.0 {
                1 => values.name(a.1).cmp(values.name(b.1)),
                _ => a.1.cmp(&b.1),
            })
        });
    }
    (keys, order)
}

/// The rows of some reads of a pile, and the first row and the name of each group. The names of
/// epialleles describe these reads and the CpGs of a region.
fn pack(
    reads: &[Read],
    members: &[usize],
    (grouping, values, mates): (Grouping, &Values, bool),
    region: Region,
) -> (Vec<usize>, Vec<(usize, String)>) {
    if grouping == Grouping::None {
        return (layout(reads, members, mates), Vec::new());
    }
    let names: Cow<[String]> = if matches!(grouping, Grouping::Epiallele(_)) {
        epiallele_headings(reads, members, values, region).into()
    } else {
        values.headings.as_slice().into()
    };
    let (keys, order) = groups_of(reads, members, (grouping, values));
    let mut rows = vec![0; members.len()];
    let mut groups = Vec::new();
    let mut next = 0;
    for key in order {
        let places: Vec<usize> = (0..members.len())
            .filter(|&place| keys[place] == key)
            .collect();
        let chosen: Vec<usize> = places.iter().map(|&place| members[place]).collect();
        let stacked = layout(reads, &chosen, mates);
        for (&place, &row) in places.iter().zip(&stacked) {
            rows[place] = next + row;
        }
        groups.push((next, group_heading(grouping, key, (values, &names))));
        next += count(&stacked);
    }
    (rows, groups)
}

/// The hue of each read by its value of a tag. The most common values get the hues of the
/// tracks, and the other reads get none.
fn tag_hues(reads: &[Read], name: [u8; 2]) -> Vec<Option<Hue>> {
    let mut counts: HashMap<&str, usize> = HashMap::new();
    for read in reads {
        if let Some(value) = read.alignment.tags.get(name) {
            *counts.entry(value).or_default() += 1;
        }
    }
    let mut common: Vec<(&str, usize)> = counts.into_iter().collect();
    common.sort_by(|(a, first), (b, second)| second.cmp(first).then(a.cmp(b)));
    let chosen: Vec<&str> = common
        .iter()
        .take(Hue::ALL.len())
        .map(|(value, _)| *value)
        .collect();
    reads
        .iter()
        .map(|read| {
            let value = read.alignment.tags.get(name)?;
            let place = chosen.iter().position(|known| *known == value)?;
            Some(Hue::ALL[place])
        })
        .collect()
}

impl Annotation {
    pub fn packed(&self, visible: Region) -> (Vec<usize>, usize) {
        let shown: Vec<usize> = (0..self.features.len())
            .filter(|&index| {
                let span = self.features[index].span();
                span.start() <= visible.end() && span.end() >= visible.start()
            })
            .collect();
        let packed = rows::pack(&shown, |&index| self.features[index].span(), 0);
        let mut rows = vec![0; self.features.len()];
        for (&index, &row) in shown.iter().zip(&packed) {
            rows[index] = row;
        }
        (rows, count(&packed))
    }
}

/// Gives the reads of a pile their epialleles from their calls at CpGs of the modification with
/// the most calls. Also keeps the calls of each epiallele and the cell type of each read, for the
/// names of the rows. The methylation of the reads is counted again by epiallele, from the reads
/// of the pile.
fn group_epialleles(
    reads: &[Read],
    values: &mut Values,
    methylation: Methylation<GroupKey>,
    (base, coverage): (&dyn Fn(u64) -> Option<u8>, &Coverage),
    (count, cells): (u8, Option<&CellMap>),
) -> Methylation<GroupKey> {
    let Some(name) = methylation.first().map(str::to_owned) else {
        values.members = vec![None; reads.len()];
        return methylation;
    };
    let patterns: Vec<Vec<(u64, bool)>> = reads
        .iter()
        .map(|read| genie_core::epiallele::cpg_calls(&read.alignment, &name, base))
        .collect();
    let found = genie_core::epiallele::epialleles(&patterns, usize::from(count));
    values.members = found
        .of
        .iter()
        .map(|of| of.and_then(|at| u8::try_from(at).ok()))
        .collect();
    values.sites = genie_core::epiallele::sites(&patterns, &found);
    if let Some(map) = cells {
        let kind = |read: &Read| barcode(&read.alignment).and_then(|code| map.type_of(code));
        values.kinds = reads.iter().map(kind).collect();
        values.types.clone_from(&map.types);
    }
    tally_members(reads, &values.members, (base, coverage))
}

/// The methylation of the reads of a pile by their groups from all its reads.
fn tally_members(
    reads: &[Read],
    members: &[Option<u8>],
    (base, coverage): (&dyn Fn(u64) -> Option<u8>, &Coverage),
) -> Methylation<GroupKey> {
    let mut tally = genie_core::methylation::Tally::default();
    for (read, &member) in reads.iter().zip(members) {
        tally.add(&read.alignment, member_key(member));
    }
    tally.finish(base, coverage)
}

/// An allele of a tandem repeat in reads, with its name, as HP1 or Allele 2, and its copies. It
/// also has a line of bars of its reads by copies.
#[derive(Debug, Clone, PartialEq)]
pub struct RepeatAllele {
    pub label: String,
    pub allele: genie_core::repeat::Allele,
    pub histogram: String,
}

impl RepeatAllele {
    /// The name of the row of the allele, as "Allele 1 · 42 CAG · 18 reads (40-44)".
    pub fn heading(&self, motif: &str) -> String {
        let allele = &self.allele;
        let reads = if allele.reads == 1 { "read" } else { "reads" };
        format!(
            "{} · {} {motif} · {} {reads} ({}-{})",
            self.label, allele.copies, allele.reads, allele.least, allele.most
        )
    }

    /// The words of the allele in the card of the repeat, as "42 CAG (40-44) · 18 reads ▂█▃".
    pub fn words(&self, motif: &str) -> String {
        let allele = &self.allele;
        let reads = if allele.reads == 1 { "read" } else { "reads" };
        format!(
            "{} {motif} ({}-{}) · {} {reads} {}",
            allele.copies, allele.least, allele.most, allele.reads, self.histogram
        )
    }
}

/// The alleles of a tandem repeat in reads, and the allele of each read. A read that does not
/// span the repeat with `FLANK` bases on each side has no allele.
#[derive(Debug, Clone, PartialEq)]
pub struct RepeatAlleles {
    pub of: Vec<Option<usize>>,
    pub alleles: Vec<RepeatAllele>,
}

/// The alleles of a tandem repeat in reads. They are by haplotype when 2 spanning reads or more
/// have HP1 and 2 or more have HP2. Then a spanning read without either joins the haplotype with
/// the nearest middle copies. Else there are one or two alleles by their copies, the shorter
/// first.
fn repeat_alleles(reads: &[Read], span: Region, motif: &str) -> RepeatAlleles {
    use genie_core::repeat::{Allele, alleles, histogram, measure};
    let copies: Vec<Option<u32>> = reads
        .iter()
        .map(|read| Some(measure(&read.alignment, span, motif.as_bytes())?.copies))
        .collect();
    let phase = |at: usize| reads[at].alignment.tags.phase;
    let spanning: Vec<usize> = (0..reads.len())
        .filter(|&at| copies[at].is_some())
        .collect();
    let phased = |haplotype: i64| {
        spanning
            .iter()
            .filter(move |&&at| phase(at) == Some(haplotype))
    };
    let summary = |mut values: Vec<u32>| {
        values.sort_unstable();
        Allele {
            copies: values[(values.len() - 1) / 2],
            least: values[0],
            most: values[values.len() - 1],
            reads: values.len(),
        }
    };
    let mut of = vec![None; reads.len()];
    let mut groups: Vec<(String, Vec<u32>)>;
    if phased(1).count() >= 2 && phased(2).count() >= 2 {
        let middles: Vec<u32> = [1, 2]
            .map(|haplotype| {
                summary(phased(haplotype).filter_map(|&at| copies[at]).collect()).copies
            })
            .to_vec();
        groups = vec![
            ("HP1".to_owned(), Vec::new()),
            ("HP2".to_owned(), Vec::new()),
        ];
        for &at in &spanning {
            let value = copies[at].unwrap_or(0);
            let side = match phase(at) {
                Some(1) => 0,
                Some(2) => 1,
                _ => usize::from(value.abs_diff(middles[1]) < value.abs_diff(middles[0])),
            };
            of[at] = Some(side);
            groups[side].1.push(value);
        }
    } else {
        let values: Vec<u32> = spanning.iter().filter_map(|&at| copies[at]).collect();
        let (found, owners) = alleles(&values);
        groups = (0..found.len())
            .map(|at| (format!("Allele {}", at + 1), Vec::new()))
            .collect();
        for ((&at, &value), &owner) in spanning.iter().zip(&values).zip(&owners) {
            of[at] = Some(owner);
            groups[owner].1.push(value);
        }
    }
    let alleles = groups
        .into_iter()
        .filter(|(_, values)| !values.is_empty())
        .map(|(label, values)| {
            let allele = summary(values.clone());
            RepeatAllele {
                histogram: histogram(&values, allele.least, allele.most),
                label,
                allele,
            }
        })
        .collect();
    RepeatAlleles { of, alleles }
}

/// The names of the rows of epialleles for the reads at some places, as those in a view. Each
/// name has the methylation at the CpGs of a region and the number of the reads. When the reads
/// have haplotypes, it has the reads of each haplotype, with the p of Fisher's exact test for two
/// epialleles. It also has the three cell types with the most reads.
fn epiallele_headings(
    reads: &[Read],
    places: &[usize],
    values: &Values,
    region: Region,
) -> Vec<String> {
    use std::fmt::Write as _;
    let members = |at: usize| {
        let own = move |place: &usize| {
            let member = values.members.get(*place).copied().flatten();
            member.map(usize::from) == Some(at)
        };
        places.iter().copied().filter(own)
    };
    let phase = |place: usize| reads[place].alignment.tags.phase;
    let haplotypes: Vec<[u32; 2]> = (0..values.sites.len())
        .map(|at| {
            let mut counts = [0, 0];
            for place in members(at) {
                match phase(place) {
                    Some(1) => counts[0] += 1,
                    Some(2) => counts[1] += 1,
                    _ => {}
                }
            }
            counts
        })
        .collect();
    let phased = places.iter().any(|&place| phase(place).is_some());
    let both = (0..2).all(|side| haplotypes.iter().any(|counts| counts[side] > 0));
    let p = (phased && both && haplotypes.len() == 2)
        .then(|| genie_core::methylation::fisher([haplotypes[0], haplotypes[1]]));
    (0..values.sites.len())
        .map(|at| {
            let mut words = format!("Epiallele {}", at + 1);
            if let Some(share) = genie_core::epiallele::share(&values.sites[at], region) {
                let _ = write!(words, " · {:.0} % methylated", share * 100.0);
            }
            let count = members(at).count();
            let noun = if count == 1 { "read" } else { "reads" };
            let count = genie_core::grouped(count as u64);
            let _ = write!(words, " · {count} {noun}");
            if phased {
                let [one, two] = haplotypes[at];
                let _ = write!(words, " · HP1 {one}, HP2 {two}");
            }
            if let Some(p) = p {
                let _ = write!(words, " · p = {}", crate::card::p_value(p));
            }
            let mut kinds: HashMap<usize, u32> = HashMap::new();
            for place in members(at) {
                if let Some(kind) = values.kinds.get(place).copied().flatten() {
                    *kinds.entry(kind).or_default() += 1;
                }
            }
            let mut kinds: Vec<(usize, u32)> = kinds.into_iter().collect();
            kinds.sort_by(|a, b| {
                let names = values.types[a.0].cmp(&values.types[b.0]);
                b.1.cmp(&a.1).then(names)
            });
            let named: Vec<String> = kinds
                .iter()
                .take(3)
                .map(|&(kind, number)| format!("{} {number}", values.types[kind]))
                .collect();
            if !named.is_empty() {
                let _ = write!(words, " · {}", named.join(", "));
            }
            words
        })
        .collect()
}

/// The splicing difference of the first two groups of the spliced reads of a pile, in the order
/// of the groups. The groups come from a haplotype or a value of the tag.
fn group_splicing(pile: &Pile) -> Option<Arc<SpliceDifference>> {
    if pile.grouping == Grouping::None {
        return None;
    }
    let chains = &pile.chains.0;
    let keys: std::collections::BTreeSet<GroupKey> = chains
        .iter()
        .flat_map(|chain| chain.reads.iter().map(|read| read.group))
        .filter(|&key| pile.group_has_value(key))
        .collect();
    let mut keys = keys.into_iter();
    let (first, second) = (keys.next()?, keys.next()?);
    let reads = |key: GroupKey| genie_core::splicing::group_reads(chains, |known| *known == key);
    let differences = genie_core::splicing::differences(&reads(first), &reads(second));
    let names = (pile.group_name(first), pile.group_name(second));
    Some(Arc::new((names, differences)))
}

impl Pile {
    /// The name of a group of the reads, for example "Haplotype 1".
    pub fn group_name(&self, key: GroupKey) -> String {
        group_label(self.grouping, key, &self.values)
    }

    /// Whether a group has the reads with a haplotype or with a value of the tag, and not the
    /// reads without one.
    pub fn group_has_value(&self, key: GroupKey) -> bool {
        match self.grouping {
            Grouping::None => false,
            Grouping::Phase | Grouping::Epiallele(_) | Grouping::Repeat(_) => key.0 == 0,
            Grouping::Strand => true,
            Grouping::Tag(_) | Grouping::Cell => key.0 != 2,
        }
    }

    /// The name of the epiallele of the read at a place, when the pile groups its reads by
    /// epiallele.
    pub fn epiallele_name(&self, index: usize) -> Option<String> {
        if !matches!(self.grouping, Grouping::Epiallele(_)) {
            return None;
        }
        let key = member_key(self.values.members.get(index).copied().flatten());
        Some(self.group_name(key))
    }

    /// The places of the reads in a view.
    fn shown(&self, visible: Region) -> Vec<usize> {
        (0..self.reads.len())
            .filter(|&index| {
                let span = self.reads[index].extent;
                span.start() <= visible.end() && span.end() >= visible.start()
            })
            .collect()
    }

    /// The first row and the name of each group of the loaded reads, for a view of them. The name
    /// of an epiallele describes the reads and the CpGs in the view, so it follows the view.
    pub fn groups_in(&self, visible: Region) -> Cow<'_, [(usize, String)]> {
        if !matches!(self.grouping, Grouping::Epiallele(_)) {
            return self.groups.as_slice().into();
        }
        let shown = self.shown(visible);
        let names = epiallele_headings(&self.reads, &shown, &self.values, visible);
        let groups = self.groups.iter().enumerate();
        groups
            .map(|(at, (first, name))| (*first, names.get(at).unwrap_or(name).clone()))
            .collect::<Vec<_>>()
            .into()
    }

    pub fn packed(&self, visible: Region) -> (Vec<usize>, usize, Vec<(usize, String)>) {
        let shown = self.shown(visible);
        let options = (self.grouping, &self.values, self.mates);
        let (packed, groups) = pack(&self.reads, &shown, options, visible);
        let mut rows = vec![0; self.reads.len()];
        for (&index, &row) in shown.iter().zip(&packed) {
            rows[index] = row;
        }
        (rows, count(&packed), groups)
    }

    pub fn starts(&self) -> Vec<usize> {
        self.groups.iter().map(|(first, _)| *first).collect()
    }

    pub fn arc_height(&self) -> f32 {
        if self.junctions.is_empty() {
            0.0
        } else {
            alignments::JUNCTION_HEIGHT
        }
    }

    /// The height of the line under the coverage that marks the windows where down-sampling left
    /// reads out.
    pub fn left_height(&self) -> f32 {
        alignments::left_height(&self.left)
    }

    pub fn base(&self, position: u64) -> Option<u8> {
        let index = usize::try_from(position.checked_sub(self.offset)?).ok()?;
        self.reference.get(index).copied()
    }
}

#[derive(Debug, PartialEq)]
pub enum Content {
    Features(Annotation),
    Reads(Box<Pile>),
    Variants(Calls),
    Signal(Signal),
    Links(Vec<Interaction>),
    Segments(Copies),
    Contacts(Contacts),
    Associations(Vec<Association>),
    Junctions(Splices),
    /// The coverage of each lane of cell types of a fragment file.
    Cells(CellLanes),
    /// The log2 ratios of the depths of two read tracks in bins, and their segments.
    Ratio(Ratios),
    /// The bases of other species on the reference.
    Species(Comparison),
}

/// The splice junctions of a junction file in a region, and the fields of each for its card.
#[derive(Debug, PartialEq)]
pub struct Splices {
    pub junctions: Vec<Junction>,
    pub fields: Vec<Vec<Field>>,
}

/// The contacts of a Hi-C map, the step that chose the size of its bins, and the normalization
/// of its values.
#[derive(Debug, PartialEq)]
pub struct Contacts {
    pub map: ContactMap,
    pub step: u64,
    pub normalization: String,
}

/// The copy number segments of a region, and the number of samples of the file.
#[derive(Debug, PartialEq)]
pub struct Copies {
    pub segments: Vec<Segment>,
    pub samples: usize,
}

#[derive(Debug)]
pub struct Gather {
    contig: usize,
    options: Options,
    coverage: Coverage,
    inserts: Inserts,
    junctions: Junctions,
    chains: Chains<GroupKey>,
    methylation: Tally<GroupKey>,
    sampler: Sampler,
    values: Values,
    /// The cell type of each barcode, from the cell table of the track.
    cells: Option<Arc<CellMap>>,
    /// The coverage of each lane of cell types, from all reads.
    lanes: Option<CellLanes>,
}

/// The number of reads that genie keeps of each window of a region when it down-samples.
fn kept_reads(region: Region) -> usize {
    let each = MOST_READS * WINDOW / region.len().max(1);
    usize::try_from(each).unwrap_or(DEPTH).clamp(1, DEPTH)
}

/// The most reads that genie keeps of each window of a load of a region, for the options of a
/// track. A track that does not down-sample keeps all of them.
fn read_limit(options: Options, region: Region) -> usize {
    if options.downsample {
        kept_reads(region)
    } else {
        usize::MAX
    }
}

impl Gather {
    pub fn new(region: Region, contig: usize, options: Options) -> Self {
        let limit = read_limit(options, region);
        Self {
            contig,
            options,
            coverage: Coverage::new(region),
            inserts: Inserts::new(contig),
            junctions: Junctions::default(),
            chains: Chains::default(),
            methylation: Tally::default(),
            sampler: Sampler::new(WINDOW, limit),
            values: Values::default(),
            cells: None,
            lanes: None,
        }
    }

    /// Gives the reads the cell types of their barcodes, from the cell table of the track. Counts
    /// the coverage of each lane of cell types.
    #[must_use]
    pub fn with_cells(mut self, cells: Option<Arc<CellMap>>) -> Self {
        if let Some(map) = &cells {
            if self.options.group == Grouping::Cell {
                for name in &map.types {
                    self.values.add(name);
                }
            }
            self.lanes = Some(CellLanes::new(map, self.coverage.region()));
        }
        self.cells = cells;
        self
    }

    pub fn add(&mut self, alignment: Alignment) {
        self.coverage.add(&alignment);
        self.inserts.add(&alignment);
        self.junctions.add(&alignment);
        if let Some(map) = &self.cells
            && let Some(barcode) = barcode(&alignment)
            && let Some(kind) = map.type_of(barcode)
        {
            if self.options.group == Grouping::Cell {
                self.values.alias(barcode, kind);
            }
            if let Some(lanes) = &mut self.lanes {
                lanes.depths.add_read(map.lane(kind), &alignment);
            }
        }
        if let Grouping::Tag(name) = self.options.group
            && let Some(text) = alignment.tags.get(name)
            && text.parse::<i64>().is_err()
        {
            self.values.add(text);
        }
        let group = alignment_group(&alignment, self.options.group, &self.values);
        self.chains.add(&alignment, group);
        self.methylation.add(&alignment, group);
        self.sampler.push(alignment);
    }
}

/// A load that did not succeed, with the options of its request.
#[derive(Debug, Clone, PartialEq)]
pub struct Failed {
    pub options: Options,
    pub error: String,
}

#[derive(Debug, PartialEq)]
pub struct Loaded {
    pub region: Region,
    pub options: Options,
    pub content: Content,
    /// The B-allele frequencies of the sample of `options.baf` in the region, or nothing when
    /// their data is too large to read.
    pub fractions: Option<Arc<[Fraction]>>,
    /// The r² of each pair of the variants of the region for `options.ld`, or nothing when the
    /// region has more than `LD_LIMIT` variants.
    pub ld: Option<Arc<Matrix>>,
}

impl Loaded {
    pub fn features(region: Region, features: Vec<Feature>) -> Self {
        let rows = rows::pack(&features, Feature::span, 0);
        let count = count(&rows);
        Self {
            region,
            options: Options::default(),
            fractions: None,
            ld: None,
            content: Content::Features(Annotation {
                features,
                rows,
                count,
            }),
        }
    }

    pub fn reads(gather: Gather, reference: Vec<u8>, offset: u64) -> Self {
        let Gather {
            contig,
            options,
            coverage,
            inserts,
            junctions,
            chains,
            methylation,
            sampler,
            mut values,
            cells,
            lanes,
        } = gather;
        let base = |position: u64| {
            let index = usize::try_from(position.checked_sub(offset)?).ok()?;
            reference.get(index).copied()
        };
        let methylation = methylation.finish(base, &coverage);
        let region = coverage.region();
        let range = inserts.expected();
        let (kept, left) = sampler.finish_with_left();
        let reads: Vec<Read> = kept
            .into_iter()
            .map(|alignment| {
                let mut read = Read::new(alignment, &reference, offset, options.clips);
                read.pairing = read.alignment.pairing(contig, range);
                read
            })
            .collect();
        let methylation = match options.group {
            Grouping::Epiallele(count) => {
                let place = (count, cells.as_deref());
                group_epialleles(&reads, &mut values, methylation, (&base, &coverage), place)
            }
            Grouping::Repeat(key) => {
                let found = repeat_alleles(&reads, key.span(), key.motif());
                values.members = found
                    .of
                    .iter()
                    .map(|of| of.and_then(|at| u8::try_from(at).ok()))
                    .collect();
                values.labels = found
                    .alleles
                    .iter()
                    .map(|allele| allele.label.clone())
                    .collect();
                values.headings = found
                    .alleles
                    .iter()
                    .map(|allele| allele.heading(key.motif()))
                    .collect();
                tally_members(&reads, &values.members, (&base, &coverage))
            }
            _ => methylation,
        };
        let members: Vec<usize> = (0..reads.len()).collect();
        let how = (options.group, &values, options.mates);
        let (rows, groups) = pack(&reads, &members, how, region);
        let count = count(&rows);
        let hues = options
            .color
            .map_or_else(Vec::new, |name| tag_hues(&reads, name));
        let junctions = junctions
            .finish()
            .into_iter()
            .map(|mut junction| {
                if junction.strand == Strand::Unknown {
                    junction.strand = motif_strand(&reference, offset, junction.span);
                }
                junction
            })
            .collect();
        Self {
            region,
            options,
            fractions: None,
            ld: None,
            content: Content::Reads(Box::new(Pile {
                coverage,
                left,
                reference,
                offset,
                reads,
                junctions,
                chains: chains.finish(),
                isoforms: Memo::default(),
                splicing: Memo::default(),
                alleles: Memo::default(),
                consensus: Memo::default(),
                methylation,
                rows,
                count,
                groups,
                grouping: options.group,
                mates: options.mates,
                values,
                hues,
                cells: lanes,
            })),
        }
    }

    pub fn variants(region: Region, variants: Vec<Variant>, samples: usize) -> Self {
        Self {
            region,
            options: Options::default(),
            fractions: None,
            ld: None,
            content: Content::Variants(Calls { variants, samples }),
        }
    }

    pub fn links(region: Region, links: Vec<Interaction>) -> Self {
        Self {
            region,
            options: Options::default(),
            fractions: None,
            ld: None,
            content: Content::Links(links),
        }
    }

    pub fn junctions(region: Region, splices: Vec<genie_formats::junctions::Splice>) -> Self {
        let (junctions, fields) = splices
            .into_iter()
            .map(|splice| (splice.junction, splice.fields))
            .unzip();
        Self {
            region,
            options: Options::default(),
            fractions: None,
            ld: None,
            content: Content::Junctions(Splices { junctions, fields }),
        }
    }

    /// The coverage of the lanes of cell types of a fragment file in a region.
    pub fn cells(region: Region, lanes: CellLanes) -> Self {
        Self {
            region,
            options: Options::default(),
            fractions: None,
            ld: None,
            content: Content::Cells(lanes),
        }
    }

    pub fn associations(region: Region, associations: Vec<Association>) -> Self {
        Self {
            region,
            options: Options::default(),
            fractions: None,
            ld: None,
            content: Content::Associations(associations),
        }
    }

    pub fn contacts(region: Region, contacts: Contacts) -> Self {
        Self {
            region,
            options: Options::default(),
            fractions: None,
            ld: None,
            content: Content::Contacts(contacts),
        }
    }

    pub fn segments(region: Region, segments: Vec<Segment>, samples: usize) -> Self {
        Self {
            region,
            options: Options::default(),
            fractions: None,
            ld: None,
            content: Content::Segments(Copies { segments, samples }),
        }
    }

    pub fn signal(region: Region, summaries: Vec<Summary>, step: u64) -> Self {
        Self {
            region,
            options: Options::default(),
            fractions: None,
            ld: None,
            content: Content::Signal(Signal {
                summaries,
                step,
                sites: Vec::new(),
                kept: None,
            }),
        }
    }

    pub fn kept_density(region: Region, kept: Kept, step: u64) -> Self {
        let summaries = signal_reduce(&bbi::depths(kept.kept.iter().copied(), region), step);
        Self {
            region,
            options: Options::default(),
            fractions: None,
            ld: None,
            content: Content::Signal(Signal {
                summaries,
                step,
                sites: Vec::new(),
                kept: Some(kept),
            }),
        }
    }

    /// The sites of a bedMethyl file with their percents in bins of `step` bases. The sites stay
    /// for the methylation difference of groups.
    pub fn methylation(region: Region, sites: Vec<Site>, step: u64) -> Self {
        let summaries = signal_reduce(&bedmethyl::percents(&sites), step);
        Self {
            region,
            options: Options::default(),
            fractions: None,
            ld: None,
            content: Content::Signal(Signal {
                summaries,
                step,
                sites,
                kept: None,
            }),
        }
    }

    pub fn count(&self) -> usize {
        match &self.content {
            Content::Features(annotation) => annotation.count,
            Content::Reads(pile) => pile.count,
            Content::Variants(calls) => calls.samples,
            Content::Segments(copies) => copies.samples,
            Content::Signal(_)
            | Content::Links(_)
            | Content::Contacts(_)
            | Content::Associations(_)
            | Content::Junctions(_)
            | Content::Cells(_)
            | Content::Ratio(_)
            | Content::Species(_) => 0,
        }
    }

    fn step(&self) -> u64 {
        match &self.content {
            Content::Signal(signal) => signal.step,
            Content::Contacts(contacts) => contacts.step,
            Content::Ratio(ratios) => ratios.step,
            Content::Species(comparison) => comparison.step,
            _ => 1,
        }
    }

    /// The bases of other species in a region.
    pub fn species(region: Region, comparison: Comparison) -> Self {
        Self {
            region,
            options: Options::default(),
            fractions: None,
            ld: None,
            content: Content::Species(comparison),
        }
    }

    /// The bins and the segments of a depth ratio in a region.
    pub fn ratios(region: Region, ratios: Ratios) -> Self {
        Self {
            region,
            options: Options::default(),
            fractions: None,
            ld: None,
            content: Content::Ratio(ratios),
        }
    }
}

fn count(rows: &[usize]) -> usize {
    rows.iter().max().map_or(0, |row| row + 1)
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Filter {
    pub rules: Vec<Rule>,
    pub label: Option<String>,
}

impl Filter {
    pub fn is_empty(&self) -> bool {
        self.rules.is_empty() && self.label.is_none()
    }
}

#[derive(Debug, Default)]
pub struct Slot {
    pub loaded: Option<(usize, Arc<Loaded>)>,
    pub shown: Option<Arc<Loaded>>,
    pub wanted: Option<(usize, Region)>,
    pub error: Option<String>,
    pub order: Option<(u64, Vec<usize>)>,
    /// A key of the data of the other tracks that made the data of a domain track.
    pub basis: Option<u64>,
}

static EMPTY: Slot = Slot {
    loaded: None,
    shown: None,
    wanted: None,
    error: None,
    order: None,
    basis: None,
};

impl Slot {
    pub fn data(&self, contig: usize) -> Option<&Loaded> {
        let (loaded, data) = self.loaded.as_ref()?;
        (*loaded == contig).then(|| self.shown.as_deref().unwrap_or(data))
    }

    pub fn rows<'a>(&'a self, pile: &'a Pile) -> &'a [usize] {
        self.order.as_ref().map_or(&pile.rows, |(_, rows)| rows)
    }
}

#[derive(Debug)]
pub struct Track {
    pub id: u64,
    pub source: Arc<Source>,
    pub name: String,
    pub over: Option<u64>,
    /// A hidden track does not show and does not load its data.
    pub hidden: bool,
    /// The folder of the track in the tracks panel. The tracks of a folder follow each other.
    pub folder: Option<String>,
    pub contigs: Vec<Option<String>>,
    pub names: Option<Arc<Names>>,
    pub hue: Hue,
    pub mode: Option<Mode>,
    pub options: Options,
    pub plot: Plot,
    pub height: Option<f32>,
    pub filter: Filter,
    pub modification: Option<String>,
    /// The file type and index that a track hub gave, kept so that sessions open it again.
    pub declared: Option<Declared>,
    /// The fields of the sample table that group, sort and color the samples.
    pub choice: Choice,
    /// The order, the groups and the colors of the samples of the file.
    pub arrangement: Arc<Arrangement>,
    /// The rows of the samples of the file, for genotypes and copy number segments.
    pub rows: Arc<Rows>,
    /// The children of the file whose parents are in the file too, from the sample table.
    pub trios: Arc<[Trio]>,
    /// The chain file that moves the data of the file to the assembly in view.
    pub lift: Option<Arc<Lift>>,
    /// The chain file of a session that genie reads for the track.
    pub lifting: Option<Location>,
    /// The review marks of the variants of the file.
    pub reviews: Arc<Reviews>,
    /// The group of the samples whose LD shows, or nothing for all samples.
    pub ld_group: Option<String>,
    /// The place of the lead variant of the LocusZoom colors of a GWAS track, when somebody
    /// picked one.
    pub lead: Option<u64>,
    /// The cell table that gives the barcodes of the reads or fragments their cell types.
    pub cells: Option<Cells>,
    /// The species of a multiple alignment that the track knows, and the ones that show.
    pub species: Species,
    pub slot: Slot,
    pub extra: Vec<Slot>,
}

/// The file type and index that a track hub gives for a track.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Declared {
    pub kind: String,
    pub index: Option<Location>,
}

/// The number of samples that share a row of a track. It is one for copy number segments, and
/// more for the genotypes of a big cohort.
pub fn row_size(source: &Source) -> usize {
    if source.has_variants() {
        genie_render::variants::group(source.samples().len())
    } else {
        1
    }
}

impl Track {
    pub fn new(id: u64, source: Arc<Source>, assembly: &Assembly) -> Self {
        let contigs = if source.has_domains() {
            let names = assembly.contigs().iter();
            names.map(|contig| Some(contig.name.clone())).collect()
        } else {
            source.names_on(assembly)
        };
        let range = source.is_bedmethyl().then_some(Scale {
            min: 0.0,
            max: 100.0,
        });
        let arrangement = Arrangement::plain(source.samples().len());
        let rows = Arc::new(Rows::new(&arrangement, row_size(&source)));
        let graph = source.graph();
        if let Some(graph) = graph {
            graph.choose(assembly);
        }
        let graph = graph.is_some();
        Self {
            id,
            name: source.name.clone(),
            over: None,
            hidden: false,
            folder: None,
            source,
            contigs,
            names: None,
            hue: Hue::default(),
            mode: None,
            options: Options::default(),
            plot: Plot {
                range,
                graph,
                ..Plot::default()
            },
            height: None,
            filter: Filter::default(),
            modification: None,
            declared: None,
            choice: Choice::default(),
            arrangement: Arc::new(arrangement),
            rows,
            trios: Arc::new([]),
            lift: None,
            lifting: None,
            reviews: Arc::default(),
            ld_group: None,
            lead: None,
            cells: None,
            species: Species::default(),
            slot: Slot::default(),
            extra: Vec::new(),
        }
    }

    /// Gives the barcodes of the track the cell types of a cell table, or forgets the cell
    /// table, and loads the data again. Without a cell table, the reads leave their groups by
    /// cell type.
    pub fn set_cells(&mut self, cells: Option<Cells>) {
        if cells.is_none() && self.options.group == Grouping::Cell {
            self.options.group = Grouping::None;
        }
        self.cells = cells;
        self.options.cells = self.options.cells.wrapping_add(1);
        self.forget();
    }

    /// Shows the LD of a group of the samples, or of all samples without a group, or stops.
    pub fn set_ld(&mut self, on: bool, group: Option<String>) {
        self.options.ld = on.then(|| ld_key(group.as_deref()));
        self.ld_group = group.filter(|_| on);
    }

    /// Shows the LD of all samples (0) or of a group of the arrangement (its place from 1), or
    /// stops.
    fn change_ld(&mut self, choice: Option<u16>) {
        let group = choice.filter(|&place| place > 0).and_then(|place| {
            let groups = &self.arrangement.groups;
            Some(groups.get(usize::from(place) - 1)?.name.clone())
        });
        self.set_ld(choice.is_some(), group);
        self.forget();
    }

    /// The samples of the LD of the track, by their place in the file. Nothing means all samples.
    /// Else they are the samples of the group of the LD in the arrangement of the samples.
    pub fn ld_samples(&self) -> Option<Arc<[usize]>> {
        let name = self.ld_group.as_deref()?;
        let arrangement = &self.arrangement;
        let group = arrangement.groups.iter().find(|group| group.name == name);
        let members = group.map_or(&[][..], |group| {
            let end = (group.first + group.size).min(arrangement.order.len());
            &arrangement.order[group.first.min(end)..end]
        });
        Some(Arc::from(members))
    }

    /// The key of a variant of a contig in view in the review marks. It has the name of the
    /// contig in the file, the start and the alleles.
    pub fn review_key(&self, contig: usize, variant: &Variant) -> Option<Key> {
        let name = self.contigs.get(contig)?.as_deref()?;
        Some(Key::of(name, variant))
    }

    /// The key of a region of a contig in view, for the review of a feature track.
    pub fn region_key(&self, contig: usize, region: Region) -> Option<Key> {
        let name = self.contigs.get(contig)?.as_deref()?;
        Some(Key::region(name, region))
    }

    /// The fields of the review mark of a region of a contig in view.
    pub fn region_review(&self, contig: usize, region: Region) -> Vec<Field> {
        if self.reviews.is_empty() {
            return Vec::new();
        }
        let key = self.region_key(contig, region);
        let Some(review) = key.and_then(|key| self.reviews.get(&key)) else {
            return Vec::new();
        };
        let mut fields = vec![Field {
            label: REVIEW.to_owned(),
            value: review.verdict.region_label().to_owned(),
        }];
        if !review.note.is_empty() {
            fields.push(Field {
                label: REVIEW_NOTE.to_owned(),
                value: review.note.clone(),
            });
        }
        fields
    }

    /// The length of a contig in the file of the track and in the assembly in view, when the two
    /// are not the same. The file is then for another assembly. A lift takes the data from there.
    pub fn odd_length(&self, contig: usize, assembly: &Assembly) -> Option<(u64, u64)> {
        if self.lift.is_some() || self.lifting.is_some() {
            return None;
        }
        let own = self.source.length(self.contigs.get(contig)?.as_deref()?)?;
        let shown = assembly.contigs().get(contig)?.length;
        (own > 0 && own != shown).then_some((own, shown))
    }

    /// The review mark of a variant of a contig in view.
    pub fn review_of(&self, contig: usize, variant: &Variant) -> Option<&Review> {
        if self.reviews.is_empty() {
            return None;
        }
        let name = self.contigs.get(contig)?.as_deref()?;
        self.reviews.of(name, variant)
    }

    /// Moves the data of the track to the assembly in view with a lift, or shows the data as it
    /// is without one. Data and names of the earlier lift do not show again.
    pub fn set_lift(&mut self, lift: Option<Arc<Lift>>, assembly: &Assembly) {
        self.contigs = match &lift {
            Some(lift) => contig_names(&lift.contigs(), assembly),
            None => self.source.names_on(assembly),
        };
        self.lift = lift;
        self.lifting = None;
        self.names = None;
        self.renew();
        self.forget();
    }

    /// Makes the data of all earlier loads old, also of the loads that still run.
    pub fn renew(&mut self) {
        self.options.turn = self.options.turn.wrapping_add(1);
    }

    /// Shows nothing until genie reads the chain file that a session gives the track. False when
    /// genie already reads that file for the track.
    pub fn wait_for_lift(&mut self, location: &Location) -> bool {
        if self.lifting.as_ref() == Some(location) {
            return false;
        }
        self.contigs.fill(None);
        self.lifting = Some(location.clone());
        true
    }

    /// Puts the samples in the order, the groups and the colors that the fields of `choice`
    /// give them in a sample table. Without a table, they keep the order of the file. The
    /// parents in the table give the trios of a variant track. When the trios change, the filter
    /// applies again, because the inheritance of the variants changes with them.
    pub fn arrange(&mut self, table: Option<&Table>) {
        let names = self.source.samples();
        let arrangement = match table {
            Some(table) if !self.choice.is_empty() => {
                genie_core::samples::arrange(names, table, &self.choice)
            }
            _ => Arrangement::plain(names.len()),
        };
        self.rows = Arc::new(Rows::new(&arrangement, row_size(&self.source)));
        self.arrangement = Arc::new(arrangement);
        let trios: Vec<Trio> = match table {
            Some(table) if self.source.has_variants() => trio::trios(names, table),
            _ => Vec::new(),
        };
        if *self.trios != *trios {
            self.trios = trios.into();
            self.refilter();
        }
        if let Some(group) = &self.ld_group {
            let groups = &self.arrangement.groups;
            if table.is_some() && !groups.iter().any(|known| &known.name == group) {
                self.set_ld(true, None);
            }
            // The LD of a group comes from its samples, which can change with the groups.
            self.drop_data();
        }
    }

    pub fn modification_names(&self) -> Vec<String> {
        if self.source.is_bedmethyl() {
            return self.source.modifications().to_vec();
        }
        match self.slot.loaded.as_ref().map(|(_, data)| &data.content) {
            Some(Content::Reads(pile)) => pile.methylation.names().to_vec(),
            _ => Vec::new(),
        }
    }

    pub fn shown_modification(&self) -> Option<String> {
        if self.source.is_bedmethyl() {
            let codes = self.source.modifications();
            return codes
                .get(usize::from(self.options.methyl.code))
                .or_else(|| codes.first())
                .cloned();
        }
        match self.slot.loaded.as_ref().map(|(_, data)| &data.content) {
            Some(Content::Reads(pile)) => self.methylation_name(pile),
            _ => None,
        }
    }

    /// The name of the normalization that somebody chose for a Hi-C map.
    pub fn normalization(&self) -> Option<String> {
        let place = self.options.contacts.normalization?;
        let (names, _) = self.source.normalizations(Some(place));
        names.get(usize::from(place)).cloned()
    }

    /// Chooses a normalization of a Hi-C map by its name, as a session keeps it.
    pub fn set_normalization(&mut self, name: Option<&str>) {
        let (names, _) = self.source.normalizations(None);
        self.options.contacts.normalization = name
            .and_then(|name| names.iter().position(|known| known == name))
            .and_then(|place| u8::try_from(place).ok());
    }

    pub fn set_modification(&mut self, name: Option<String>) {
        let codes = self.source.modifications();
        let code = name
            .as_ref()
            .and_then(|name| codes.iter().position(|code| code == name))
            .and_then(|code| u8::try_from(code).ok());
        if let Some(code) = code {
            self.options.methyl.code = code;
        }
        self.modification = name;
    }

    pub fn methylation_name(&self, pile: &Pile) -> Option<String> {
        let names = pile.methylation.names();
        self.modification
            .clone()
            .filter(|name| names.contains(name))
            .or_else(|| pile.methylation.first().map(str::to_owned))
    }

    /// True when the track shows a methylation difference. It is of the groups of its reads, or
    /// of its bedMethyl group and the group of a track that it compares with.
    pub fn shows_difference(&self) -> bool {
        let compares = self
            .plot
            .math
            .is_some_and(|math| math.operation == genie_render::signal::Operation::Methylation);
        (self.source.has_reads() && self.plot.look.difference) || compares
    }

    /// The methylation difference of the first two groups of reads in view, when the track shows
    /// it. It has the names of the two groups, and the difference at each site.
    pub fn methylation_difference(
        &self,
        pile: &Pile,
    ) -> Option<((String, String), Vec<genie_core::methylation::Difference>)> {
        if !self.plot.look.difference {
            return None;
        }
        let (_, lanes) = self.methylation_lanes(pile);
        let [(Some(first), a), (Some(second), b), ..] = lanes.as_slice() else {
            return None;
        };
        let differences = genie_core::methylation::difference(a, b);
        Some(((first.clone(), second.clone()), differences))
    }

    /// The splicing difference that a read track shows. It is of the first two groups of its
    /// reads with a haplotype or a value of the tag. Else it is of its reads and the reads of
    /// `other`, the read track that it compares with and its pile. The pile keeps it until what it
    /// compares with changes.
    pub fn splicing_difference(
        &self,
        pile: &Pile,
        other: Option<(&Track, &Pile)>,
    ) -> Option<Arc<SpliceDifference>> {
        use std::hash::{Hash as _, Hasher as _};
        let splice = self.plot.splicing?;
        let mut hasher = std::collections::hash_map::DefaultHasher::new();
        match (splice, other) {
            (Splice::Groups, _) => 0_u8.hash(&mut hasher),
            (Splice::Track(id), Some((track, found))) if track.id == id => {
                (1_u8, id, std::ptr::from_ref(found) as usize).hash(&mut hasher);
                (&self.name, &track.name).hash(&mut hasher);
            }
            (Splice::Track(_), _) => return None,
        }
        let found = pile.splicing.get_or(hasher.finish(), || match splice {
            Splice::Groups => group_splicing(pile),
            Splice::Track(_) => {
                let (track, found) = other?;
                let all = |pile: &Pile| genie_core::splicing::group_reads(&pile.chains.0, |_| true);
                let differences = genie_core::splicing::differences(&all(pile), &all(found));
                Some(Arc::new((
                    (self.name.clone(), track.name.clone()),
                    differences,
                )))
            }
        });
        (*found).clone()
    }

    pub fn methylation_lanes(&self, pile: &Pile) -> (Vec<GroupKey>, Vec<MethylationLane>) {
        let name = self.methylation_name(pile).filter(|_| self.plot.look.mods);
        let Some(name) = name else {
            return (Vec::new(), Vec::new());
        };
        pile.methylation
            .groups()
            .into_iter()
            .map(|key| {
                let label = (pile.grouping != Grouping::None)
                    .then(|| group_label(pile.grouping, key, &pile.values));
                (key, (label, pile.methylation.sites(&name, key)))
            })
            .filter(|(_, (_, sites))| !sites.is_empty())
            .unzip()
    }

    /// The lanes with the consensus of the reads, when the track shows them.
    pub fn consensus_lanes(&self, pile: &Pile) -> Arc<Vec<Lane>> {
        if self.plot.consensus {
            pile.consensus()
        } else {
            Arc::default()
        }
    }

    pub fn refilter(&mut self) {
        let shown = self
            .slot
            .loaded
            .as_ref()
            .and_then(|(contig, data)| self.derive(*contig, data));
        self.slot.shown = shown;
        for index in 0..self.extra.len() {
            let shown = self.extra[index]
                .loaded
                .as_ref()
                .and_then(|(contig, data)| self.derive(*contig, data));
            self.extra[index].shown = shown;
        }
    }

    /// The trios that check the variants of a contig in view, as `trio::on` gives them.
    pub fn trios_on(&self, contig: usize) -> Vec<Trio> {
        if self.trios.is_empty() {
            return Vec::new();
        }
        let name = self.contigs.get(contig).and_then(Option::as_deref);
        trio::on(name.unwrap_or_default(), &self.trios)
    }

    /// Reads, a zoomed-out bigBed density and the variants with a long INFO depend on the filter
    /// rules. A change of a rule drops them to load them again. The data of a load from before
    /// the change is old then.
    pub fn forget_kept(&mut self) {
        let depends: fn(&Content) -> bool = match &self.source.format {
            Format::Reads(_) => |_| true,
            Format::Features(FeatureFile::BigBed { .. }) => {
                |content| matches!(content, Content::Signal(_))
            }
            Format::Variants(_) => |content| match content {
                Content::Variants(calls) => calls.variants.iter().any(vcf::is_short),
                _ => false,
            },
            _ => return,
        };
        let mut runs = false;
        for slot in std::iter::once(&mut self.slot).chain(self.extra.iter_mut()) {
            runs |= slot.wanted.is_some();
            let loaded = slot.loaded.as_ref();
            if loaded.is_none_or(|(_, data)| depends(&data.content)) {
                (slot.loaded, slot.shown, slot.wanted) = (None, None, None);
            }
        }
        if runs {
            self.renew();
            self.forget();
        }
    }

    fn derive(&self, contig: usize, data: &Loaded) -> Option<Arc<Loaded>> {
        if self.filter.is_empty() {
            return None;
        }
        let content = match &data.content {
            Content::Features(annotation) => {
                let kept = annotation
                    .features
                    .iter()
                    .filter_map(|feature| self.kept(feature))
                    .collect();
                Loaded::features(data.region, kept).content
            }
            Content::Variants(calls) => {
                let (rules, trios) = (&self.filter.rules, &self.trios_on(contig));
                let variants = calls
                    .variants
                    .iter()
                    .filter(|variant| {
                        let review = self.review_of(contig, variant);
                        let fields = variant_fields(&self.source, variant, trios, review);
                        fields::passes(rules, &fields)
                    })
                    .cloned()
                    .collect();
                Content::Variants(Calls {
                    variants,
                    samples: calls.samples,
                })
            }
            Content::Links(links) => {
                let rules = &self.filter.rules;
                Content::Links(
                    links
                        .iter()
                        .filter(|link| fields::passes(rules, &link_fields(&self.source, link)))
                        .cloned()
                        .collect(),
                )
            }
            Content::Junctions(splices) => {
                let rules = &self.filter.rules;
                let kept: Vec<usize> = (0..splices.junctions.len())
                    .filter(|&at| fields::passes(rules, &splices.fields[at]))
                    .collect();
                Content::Junctions(Splices {
                    junctions: kept.iter().map(|&at| splices.junctions[at]).collect(),
                    fields: kept.iter().map(|&at| splices.fields[at].clone()).collect(),
                })
            }
            Content::Reads(_)
            | Content::Signal(_)
            | Content::Segments(_)
            | Content::Contacts(_)
            | Content::Associations(_)
            | Content::Cells(_)
            | Content::Ratio(_)
            | Content::Species(_) => return None,
        };
        Some(Arc::new(Loaded {
            region: data.region,
            options: data.options,
            content,
            fractions: data.fractions.clone(),
            ld: data.ld.clone(),
        }))
    }

    fn kept(&self, feature: &Feature) -> Option<Feature> {
        let fields = feature_fields(&self.source, feature);
        let label = self.filter.label.as_deref();
        fields::kept(feature, &fields, &self.filter.rules, label)
    }

    pub fn slot(&self, panel: usize) -> &Slot {
        match panel {
            0 => &self.slot,
            _ => self.extra.get(panel - 1).unwrap_or(&EMPTY),
        }
    }

    pub fn slot_mut(&mut self, panel: usize) -> &mut Slot {
        if panel == 0 {
            return &mut self.slot;
        }
        if self.extra.len() < panel {
            self.extra.resize_with(panel, Slot::default);
        }
        &mut self.extra[panel - 1]
    }

    pub fn forget(&mut self) {
        self.slot.wanted = None;
        for slot in &mut self.extra {
            slot.wanted = None;
        }
    }

    /// Shows the track, or hides it and drops its data.
    pub fn set_visible(&mut self, visible: bool) {
        self.hidden = !visible;
        if self.hidden {
            self.drop_data();
        }
    }

    /// Drops the data of every panel, so that a hidden track costs no memory.
    pub fn drop_data(&mut self) {
        for slot in std::iter::once(&mut self.slot).chain(self.extra.iter_mut()) {
            (slot.loaded, slot.shown, slot.wanted) = (None, None, None);
            (slot.error, slot.order, slot.basis) = (None, None, None);
        }
    }

    pub fn data(&self, contig: usize) -> Option<&Loaded> {
        self.slot.data(contig)
    }

    /// The mode of the track in a panel. It is the mode that somebody chose, else the mode that
    /// fits its rows. A feature track that needs too many rows for expanded rows shows squished.
    pub fn mode_at(&self, panel: usize, contig: usize) -> Mode {
        let data = self.slot(panel).data(contig);
        let count = data.map_or(0, Loaded::count);
        let mode = self.mode.unwrap_or_else(|| {
            if self.source.has_reads() {
                alignments::fit(count)
            } else if self.source.has_variants() {
                genie_render::variants::fit(count)
            } else if self.source.has_segments() {
                genie_render::segments::fit(count)
            } else if self.source.has_species() {
                genie_render::species::fit(self.species.count())
            } else {
                Mode::fit(count)
            }
        });
        if data.is_some_and(|data| matches!(data.content, Content::Features(_))) {
            mode.shown(count)
        } else {
            mode
        }
    }

    /// Whether a panel needs new data of the track for a view. A view that is wider than `span`
    /// shows no data.
    pub fn needs_within(&self, panel: usize, frame: Frame, span: u64) -> bool {
        let covers = |(contig, region): (usize, Region)| frame.within(contig, region);
        self.contigs.get(frame.contig).is_some_and(Option::is_some)
            && frame.widest <= span
            && !self.covers(panel, frame)
            && !self.slot(panel).wanted.is_some_and(covers)
    }

    /// Whether the loaded data of a panel shows a view completely, with the options of the track.
    fn covers(&self, panel: usize, frame: Frame) -> bool {
        let fits = |data: &Loaded| {
            !self.source.has_density()
                || matches!(data.content, Content::Features(_) | Content::Variants(_))
                    == self.source.detailed(frame.widest)
        };
        self.slot(panel).data(frame.contig).is_some_and(|data| {
            data.options == self.options
                && data.step() <= frame.step
                && fits(data)
                && frame.within(frame.contig, data.region)
        })
    }

    /// The error of the last load of a panel, when the loaded data does not show the view. A domain
    /// track has its hint beside its data, so the hint always shows.
    pub fn error_at(&self, panel: usize, frame: Frame) -> Option<&str> {
        let error = self.slot(panel).error.as_deref()?;
        (self.source.has_domains() || !self.covers(panel, frame)).then_some(error)
    }

    /// Whether a panel needs new data for a view, with the widest view of the source.
    #[cfg(test)]
    pub fn needs_at(&self, panel: usize, contig: usize, visible: Region, step: u64) -> bool {
        let frame = Frame {
            contig,
            visible,
            step,
            widest: visible.len(),
        };
        self.needs_within(panel, frame, self.source.span())
    }

    pub fn accept_at(
        &mut self,
        panel: usize,
        contig: usize,
        region: Region,
        result: Result<Arc<Loaded>, String>,
    ) {
        let stale = result
            .as_ref()
            .is_ok_and(|data| data.options != self.options);
        if self.slot(panel).wanted != Some((contig, region)) || stale {
            return;
        }
        let shown = result
            .as_ref()
            .ok()
            .and_then(|data| self.derive(contig, data));
        if let Ok(data) = &result
            && let Content::Species(comparison) = &data.content
        {
            self.species.learn(comparison);
        }
        let slot = self.slot_mut(panel);
        slot.wanted = None;
        match result {
            Ok(data) => {
                slot.loaded = Some((contig, data));
                slot.shown = shown;
                slot.error = None;
                slot.order = None;
            }
            Err(error) => slot.error = Some(error),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Change {
    Mode(Mode),
    Hue(Hue),
    Toggle(Toggle),
    Style(Style),
    Link,
    Pairs,
    Mods,
    /// Show the consensus of the reads of a track, or stop.
    Consensus,
    /// Show the reads of a track as a Sashimi plot, or show the reads again.
    Sashimi,
    /// Shows the variants of a track as a graph in a lane, or removes the lane.
    Graph,
    /// Show the isoforms of the reads of a track, or show the reads again.
    Isoforms,
    /// Show a lane with the coverage of each cell type of a track, or show the reads again.
    CellLanes,
    /// The fewest reads of a splice junction that a Sashimi plot shows.
    JunctionReads(u32),
    Modification(usize),
    Colors,
    Sort(usize, u64),
    Group(Grouping),
    /// The lowest MAPQ of the reads that show.
    Mapq(u8),
    /// Show the B-allele frequency of a sample of a variant track in a lane, or remove the lane.
    Baf(Option<usize>),
    /// Show the LD of a variant track in a lane, or remove the lane. The LD is of all samples (0)
    /// or of a group of the samples (its place from 1).
    Ld(Option<u16>),
    /// Give haplotypes to the reads without HP tags of a read track from the phased SNVs of a
    /// sample of a variant track, or stop.
    Phase(Option<Phase>),
    /// Color the reads by the values of a tag, or stop when the tag already colors them.
    Color([u8; 2]),
    /// Normalize a Hi-C map with the normalization at this place in the list of the file.
    Normalization(u8),
    /// Show ratios of observed to expected contacts instead of counts, or go back.
    Ratio,
    /// Show a column of numbers of a table, or its rows.
    Column(Pick),
    Up,
    Down,
    Remove,
    Overlay(u64),
    Separate,
    /// Show the values of a signal track against the values of another signal track, or stop.
    Compare(Option<u64>),
    /// The operation of the comparison of a signal track.
    Operation(Operation),
    /// Compare the variants of a variant track with those of another variant track, or stop.
    Against(Option<u64>),
    /// The viewpoint of the virtual 4C of a Hi-C track, or none to stop it.
    Viewpoint(Option<u64>),
    /// Show the track, or hide it. A hidden track does not show and drops its data.
    Visible(bool),
    /// Show the methylation difference of the first two groups of reads, or stop.
    Difference,
    /// Show the splicing difference of the first two groups of reads, or with another read
    /// track, or stop when the track shows it.
    Splicing(Splice),
    /// Group the reads by epiallele, with this number of epialleles.
    Epialleles(u8),
}

pub fn change(tracks: &mut Vec<Track>, id: u64, change: Change) {
    let Some(position) = tracks.iter().position(|track| track.id == id) else {
        return;
    };
    match change {
        Change::Mode(mode) => tracks[position].mode = Some(mode),
        Change::Hue(hue) => tracks[position].hue = hue,
        Change::Visible(visible) => tracks[position].set_visible(visible),
        Change::Difference
        | Change::Style(_)
        | Change::Link
        | Change::Pairs
        | Change::Mods
        | Change::Consensus
        | Change::Sashimi
        | Change::Graph
        | Change::Isoforms
        | Change::CellLanes
        | Change::Splicing(_)
        | Change::JunctionReads(_) => replot(&mut tracks[position].plot, change),
        Change::Modification(index) => {
            let track = &mut tracks[position];
            if let Some(name) = track.modification_names().get(index).cloned() {
                track.set_modification(Some(name));
                track.forget();
            }
        }
        Change::Colors => {
            let plot = &mut tracks[position].plot;
            plot.colors = !plot.colors;
        }
        Change::Group(grouping) => {
            let track = &mut tracks[position];
            track.options.group = if track.options.group == grouping {
                Grouping::None
            } else {
                grouping
            };
            track.forget();
        }
        Change::Epialleles(count) => {
            let track = &mut tracks[position];
            let count = count.clamp(EPIALLELES[0], EPIALLELES[EPIALLELES.len() - 1]);
            track.options.group = Grouping::Epiallele(count);
            track.forget();
        }
        Change::Sort(panel, at) => {
            let slot = tracks[position].slot_mut(panel);
            slot.order = slot
                .loaded
                .as_ref()
                .and_then(|(_, data)| match &data.content {
                    Content::Reads(pile) => {
                        Some((at, sort_rows(&pile.reads, &pile.rows, &pile.starts(), at)))
                    }
                    _ => None,
                });
        }
        Change::Toggle(toggle) => {
            let track = &mut tracks[position];
            track.options = track.options.toggled(toggle);
            track.forget();
        }
        Change::Mapq(_)
        | Change::Baf(_)
        | Change::Phase(_)
        | Change::Color(_)
        | Change::Normalization(_)
        | Change::Ratio
        | Change::Column(_) => {
            let track = &mut tracks[position];
            track.options = track.options.changed(change);
            track.forget();
        }
        Change::Up if position > 0 => tracks.swap(position, position - 1),
        Change::Down if position + 1 < tracks.len() => tracks.swap(position, position + 1),
        Change::Up | Change::Down => {}
        Change::Remove => {
            tracks.remove(position);
            removed(tracks, id);
        }
        Change::Overlay(base) => overlay(tracks, position, base),
        Change::Separate => {
            if tracks[position].over.take().is_none() {
                free(tracks, id);
            }
        }
        Change::Compare(other) => compare(tracks, position, other),
        Change::Against(other) => against::set(tracks, position, other),
        Change::Operation(operation) => operate(&mut tracks[position], operation),
        Change::Viewpoint(viewpoint) => tracks[position].plot.viewpoint = viewpoint,
        Change::Ld(choice) => tracks[position].change_ld(choice),
    }
}

/// Changes how a track shows its data. It can set the style of a signal, a shared scale, the
/// colors of pairs and modifications, or a Sashimi plot. It can also set the isoforms, the
/// consensus or the methylation difference of the reads.
fn replot(plot: &mut Plot, change: Change) {
    match change {
        Change::Difference => plot.look.difference ^= true,
        Change::Style(style) => plot.style = style,
        Change::Link => {
            plot.linked = !plot.linked;
            if plot.linked {
                plot.range = None;
            }
        }
        Change::Pairs => plot.look.pairs = !plot.look.pairs,
        Change::Mods => plot.look.mods = !plot.look.mods,
        Change::Consensus => plot.consensus = !plot.consensus,
        Change::Graph => plot.graph = !plot.graph,
        Change::Sashimi => {
            plot.sashimi = !plot.sashimi;
            plot.isoforms &= !plot.sashimi;
            plot.cells &= !plot.sashimi;
        }
        Change::Isoforms => {
            plot.isoforms = !plot.isoforms;
            plot.sashimi &= !plot.isoforms;
            plot.cells &= !plot.isoforms;
        }
        Change::CellLanes => {
            plot.cells = !plot.cells;
            plot.sashimi &= !plot.cells;
            plot.isoforms &= !plot.cells;
        }
        Change::JunctionReads(reads) => plot.junction_reads = reads.max(1),
        Change::Splicing(splice) => {
            plot.splicing = (plot.splicing != Some(splice)).then_some(splice);
        }
        _ => {}
    }
}

/// Puts a track at the end of a folder, or takes it out of its folder after the tracks that stay
/// in it. The tracks of each folder then follow each other.
pub fn file(tracks: &mut Vec<Track>, position: usize, folder: Option<String>) {
    let mut track = tracks.remove(position);
    let block = folder.as_ref().or(track.folder.as_ref());
    let last = block.and_then(|name| {
        tracks
            .iter()
            .rposition(|other| other.folder.as_ref() == Some(name))
    });
    track.folder = folder.filter(|name| !name.trim().is_empty());
    let at = last.map_or(position.min(tracks.len()), |last| last + 1);
    tracks.insert(at, track);
}

/// Frees the tracks that overlay a removed track, stops the comparisons with it, and stops the
/// haplotypes that its phased SNVs give to reads.
fn removed(tracks: &mut [Track], id: u64) {
    free(tracks, id);
    for track in tracks
        .iter_mut()
        .filter(|track| track.plot.math.is_some_and(|math| math.other == id))
    {
        track.plot.math = None;
    }
    for track in tracks
        .iter_mut()
        .filter(|track| track.options.phase.is_some_and(|phase| phase.track == id))
    {
        track.options.phase = None;
        track.forget();
    }
    for track in tracks.iter_mut().filter(|track| {
        track
            .options
            .depths
            .is_some_and(|(first, second)| first == id || second == id)
    }) {
        track.options.depths = None;
        track.forget();
    }
    for track in tracks
        .iter_mut()
        .filter(|track| track.plot.splicing == Some(Splice::Track(id)))
    {
        track.plot.splicing = None;
    }
    against::stop(tracks, id);
}

/// Changes the operation of the comparison of a signal track.
fn operate(track: &mut Track, operation: Operation) {
    if let Some(math) = &mut track.plot.math {
        math.operation = operation;
    }
}

/// True for a track that is not in an overlay. It overlays no track, and no track overlays it.
fn alone(tracks: &[Track], track: &Track) -> bool {
    track.over.is_none() && !tracks.iter().any(|other| other.over == Some(track.id))
}

/// Compares a signal track with another signal track, or stops. Its lane shows the log2 ratio of
/// their values until another operation is chosen. A track in an overlay cannot compare.
fn compare(tracks: &mut [Track], position: usize, other: Option<u64>) {
    let Some(other) = other else {
        tracks[position].plot.math = None;
        return;
    };
    let track = &tracks[position];
    let fits = track.source.has_signal()
        && alone(tracks, track)
        && other != track.id
        && tracks
            .iter()
            .any(|known| known.id == other && known.source.has_signal());
    if fits {
        tracks[position].plot.math = Some(Math {
            other,
            operation: Operation::Log2Ratio,
        });
    }
}

fn free(tracks: &mut [Track], base: u64) {
    for track in tracks.iter_mut().filter(|track| track.over == Some(base)) {
        track.over = None;
    }
}

fn overlay(tracks: &mut [Track], position: usize, base: u64) {
    let id = tracks[position].id;
    let fits = tracks[position].source.has_signal()
        && tracks[position].plot.math.is_none()
        && !tracks.iter().any(|track| track.over == Some(id))
        && tracks.iter().any(|track| {
            track.id == base
                && track.id != id
                && track.over.is_none()
                && track.plot.math.is_none()
                && track.source.has_signal()
        });
    if !fits {
        return;
    }
    let used: Vec<Hue> = tracks
        .iter()
        .filter(|track| track.id != id && (track.id == base || track.over == Some(base)))
        .map(|track| track.hue)
        .collect();
    let track = &mut tracks[position];
    track.over = Some(base);
    if used.contains(&track.hue)
        && let Some(free) = Hue::ALL.into_iter().find(|hue| !used.contains(hue))
    {
        track.hue = free;
    }
}

pub fn contig_names(names: &[String], assembly: &Assembly) -> Vec<Option<String>> {
    let mut found = vec![None; assembly.contigs().len()];
    for name in names {
        if let Some(contig) = assembly.find(name) {
            found[contig].get_or_insert_with(|| name.clone());
        }
    }
    found
}

pub fn is_track(location: &Location) -> bool {
    let name = location.name();
    location.htsget().is_some()
        || gfa::is_name(&name)
        || is_bam(&name)
        || is_cram(&name)
        || is_vcf(&name)
        || is_bcf(&name)
        || is_signal(&name)
        || is_bedmethyl(&name)
        || is_bigbed(&name)
        || is_bedpe(&name)
        || is_segments(&name)
        || is_hic(&name)
        || is_gwas_name(&name)
        || genie_formats::junctions::Layout::of(&name).is_some()
        || genie_formats::genbank::is_name(&name)
        || domains::is_name(&name)
        || genie_formats::maf::is_maf(&name)
        || Kind::of(&name).is_some()
}

pub fn is_bedpe(name: &str) -> bool {
    inner_extension(name, &["bedpe"])
}

/// True for the names of the GWAS files of PLINK 2 (`.glm.linear`, `.glm.logistic`, …) and
/// REGENIE (`.regenie`), and for `.sumstats` files, also compressed.
pub fn is_gwas_name(name: &str) -> bool {
    let lower = name.to_ascii_lowercase();
    let stem = lower
        .strip_suffix(".gz")
        .or_else(|| lower.strip_suffix(".bgz"))
        .unwrap_or(&lower);
    stem.contains(".glm.") || stem.ends_with(".regenie") || stem.ends_with(".sumstats")
}

/// True for GWAS summary statistics, by the name of the file or by a header line. The header line
/// names the chromosome, the position and the p-value. For a file on the web, this reads its first
/// lines.
pub fn is_gwas(location: &Location, name: &str) -> bool {
    if is_gwas_name(name) {
        return true;
    }
    Kind::of(name).is_none()
        && head(location, 20)
            .iter()
            .find(|line| !line.trim().is_empty() && !line.starts_with("##"))
            .is_some_and(|line| genie_formats::gwas::Layout::sniff(line).is_some())
}

/// True when a tabix index (`.tbi` or `.csi`) is next to the file. For a file on the web,
/// this asks the server.
pub fn has_index(location: &Location) -> bool {
    [".tbi", ".csi"]
        .into_iter()
        .any(|suffix| location.with_suffix(suffix).open().is_ok())
}

/// True for Hi-C files, which are the `.hic` files of Juicer and cooler files (`.cool`, `.mcool`).
pub fn is_hic(name: &str) -> bool {
    Path::new(name)
        .extension()
        .is_some_and(|extension| extension.eq_ignore_ascii_case("hic"))
        || genie_formats::cool::is_cooler(name)
}

/// True for the copy number segment files of SEG, and the `.cns` and `.cnr` files of `CNVkit`.
pub fn is_segments(name: &str) -> bool {
    inner_extension(name, &["seg", "cns", "cnr"])
}

pub fn is_bam(name: &str) -> bool {
    Path::new(name)
        .extension()
        .is_some_and(|extension| extension.eq_ignore_ascii_case("bam"))
}

pub fn is_cram(name: &str) -> bool {
    Path::new(name)
        .extension()
        .is_some_and(|extension| extension.eq_ignore_ascii_case("cram"))
}

fn inner_extension(name: &str, wanted: &[&str]) -> bool {
    let path = Path::new(name);
    let stem = if is_compressed(name) {
        path.file_stem().map(Path::new)
    } else {
        Some(path)
    };
    stem.and_then(Path::extension).is_some_and(|extension| {
        wanted
            .iter()
            .any(|known| extension.eq_ignore_ascii_case(known))
    })
}

pub fn is_vcf(name: &str) -> bool {
    inner_extension(name, &["vcf"])
}

/// True for BCF, the binary form of VCF.
pub fn is_bcf(name: &str) -> bool {
    Path::new(name)
        .extension()
        .is_some_and(|extension| extension.eq_ignore_ascii_case("bcf"))
}

pub fn is_bigwig(name: &str) -> bool {
    Path::new(name).extension().is_some_and(|extension| {
        extension.eq_ignore_ascii_case("bw") || extension.eq_ignore_ascii_case("bigwig")
    })
}

pub fn is_bigbed(name: &str) -> bool {
    Path::new(name).extension().is_some_and(|extension| {
        let known = ["bb", "bigbed", "bigmaf"];
        known
            .iter()
            .any(|known| extension.eq_ignore_ascii_case(known))
    })
}

pub fn is_bedmethyl(name: &str) -> bool {
    inner_extension(name, &["bedmethyl"])
}

fn is_bed(name: &str) -> bool {
    Kind::of(name) == Some(Kind::Bed)
}

/// The first lines of a text file, plain or compressed, at most `count`. A file that genie
/// cannot read has none.
pub fn head(location: &Location, count: usize) -> Vec<String> {
    let Ok(file) = location.open() else {
        return Vec::new();
    };
    let reader: Box<dyn BufRead> = if is_compressed(&location.name()) {
        Box::new(BufReader::new(gzip::Reader::new(BufReader::new(file))))
    } else {
        Box::new(BufReader::new(file))
    };
    reader.lines().take(count).map_while(Result::ok).collect()
}

/// True for a loop list in a text file, as Juicer and `HiCCUPS` write it. Its first line is a
/// header such as `chr1 x1 x2 chr2 y1 y2 color o`.
pub fn is_loop_list(location: &Location) -> bool {
    inner_extension(&location.name(), &["txt"])
        && head(location, SNIFF_LINES)
            .iter()
            .find(|line| !line.trim().is_empty())
            .is_some_and(|line| genie_formats::bedpe::is_loop_list(line))
}

fn sniffs_methyl(location: &Location) -> bool {
    let Ok(file) = location.open() else {
        return false;
    };
    let reader: Box<dyn BufRead> = if is_compressed(&location.name()) {
        Box::new(BufReader::new(gzip::Reader::new(BufReader::new(file))))
    } else {
        Box::new(BufReader::new(file))
    };
    for line in reader.lines().take(SNIFF_LINES).map_while(Result::ok) {
        match bedmethyl::parse(&line) {
            Ok(None) => {}
            Ok(Some(_)) => return true,
            Err(_) => return false,
        }
    }
    false
}

pub fn is_bedgraph(name: &str) -> bool {
    inner_extension(name, &["bedgraph", "bdg"])
}

pub fn is_signal(name: &str) -> bool {
    is_bigwig(name) || is_bedgraph(name)
}

pub fn is_compressed(name: &str) -> bool {
    Path::new(name).extension().is_some_and(|extension| {
        extension.eq_ignore_ascii_case("gz") || extension.eq_ignore_ascii_case("bgz")
    })
}

fn plain(location: &Location, name: &str) -> Result<BufReader<Reader>, String> {
    fits(name, location.size()?)?;
    location.open().map(BufReader::new)
}

fn tabix_index(
    location: &Location,
    name: &str,
    index: Option<&Location>,
) -> Result<tabix::Index, String> {
    let (file, label) = match index {
        Some(index) => (index.open()?, index.name()),
        None => [".tbi", ".csi"]
            .into_iter()
            .find_map(|suffix| {
                Some((
                    location.with_suffix(suffix).open().ok()?,
                    format!("{name}{suffix}"),
                ))
            })
            .ok_or_else(|| format!("There is no index {name}.tbi. Index the file with tabix."))?,
    };
    tabix::Index::read(file).map_err(|error| format!("The index {label} is not valid. {error}"))
}

pub fn open(location: impl Into<Location>) -> Result<Source, String> {
    open_with(location, None)
}

/// A track of the sites of the picked motifs of a motif file in the reference, at a threshold of
/// p. No picks stand for all motifs of the file.
pub fn motif_sites(
    location: Location,
    set: Arc<genie_formats::motifs::MotifSet>,
    (picks, p): (Vec<usize>, f64),
    reference: Arc<Reference>,
) -> Source {
    let file = MotifFile::new(set, picks, p, reference);
    Source {
        name: file.name(&location.name()),
        location,
        data: None,
        format: Format::Features(FeatureFile::Motifs(file)),
    }
}

/// True for the files of DNA motifs, by their names, or by their first lines for the text files
/// of JASPAR.
pub fn is_motifs(location: &Location) -> bool {
    let name = location.name();
    genie_formats::motifs::is_name(&name)
        || (inner_extension(&name, &["txt"]) && genie_formats::motifs::sniff(&head(location, 4)))
}

/// A depth ratio track on an assembly, with no file and a name such as `depth ratio 7`. Its key
/// starts with `ratio::KEY` and keeps two ratio tracks apart in a session.
pub fn depth_ratio(assembly: &Assembly, name: &str, key: String) -> Source {
    let contigs = assembly
        .contigs()
        .iter()
        .map(|contig| contig.name.clone())
        .collect();
    Source {
        location: Location::Made(key),
        data: None,
        name: name.to_owned(),
        format: Format::Ratio(RatioFile::new(contigs)),
    }
}

/// A track that genie makes from the bases of the reference, with no file.
pub fn make(made: Made, reference: Arc<Reference>) -> Source {
    let (location, name) = (Location::Made(made.key()), made.name());
    let gc = matches!(made, Made::Gc(_));
    let file = MadeFile::new(made, reference);
    let format = if gc {
        Format::Signal(SignalFile::Gc(file))
    } else {
        Format::Features(FeatureFile::Made(file))
    };
    Source {
        location,
        data: None,
        name,
        format,
    }
}

pub fn open_with(
    location: impl Into<Location>,
    prepared: Option<Prepared>,
) -> Result<Source, String> {
    let location = location.into();
    let name = location.name();
    if let Some(source) = location.htsget() {
        let source = source?;
        let format = match source.kind() {
            htsget::Kind::Reads => Format::Reads(ReadFile::open_htsget(source)?),
            htsget::Kind::Variants => Format::Variants(VariantFile::open_htsget(source)?),
        };
        return Ok(Source {
            location,
            data: None,
            name,
            format,
        });
    }
    let (data, index) = match prepared {
        Some(Prepared { data, index }) => (Some(data), index),
        None => (None, None),
    };
    let reading = data.as_ref().unwrap_or(&location);
    let index = index.as_ref();
    let format = if is_bam(&name) || is_cram(&name) {
        Format::Reads(ReadFile::open(reading, &name, index)?)
    } else if genie_formats::genbank::is_name(&name) {
        Format::Features(FeatureFile::records(reading)?)
    } else if is_vcf(&name) || is_bcf(&name) {
        Format::Variants(VariantFile::open(reading, &name, index)?)
    } else if gfa::is_name(&name) {
        let file = GraphFile::open(reading, &name)?;
        Format::Variants(VariantFile::Graph(Box::new(file)))
    } else if is_bigbed(&name) || is_bigwig(&name) {
        open_bbi(reading, &name, crate::catalog::label(&location.to_string()))?
    } else if is_hic(&name) {
        Format::Contacts(ContactFile::open(reading, &name)?)
    } else if genie_formats::maf::is_maf(&name) {
        Format::Species(SpeciesFile::open(reading, &name)?)
    } else if genie_formats::fragments::is_fragments(&name) {
        Format::Fragments(FragmentFile::open(reading, &name, index)?)
    } else if let Some(layout) = junctions::layout(reading, &name) {
        Format::Junctions(JunctionFile::open(reading, &name, layout)?)
    } else if is_bedpe(&name) || is_loop_list(reading) {
        Format::Links(LinkFile::open(reading, &name)?)
    } else if is_segments(&name) {
        Format::Segments(SegmentFile::open(reading, &name)?)
    } else if is_bedmethyl(&name) || (is_bed(&name) && sniffs_methyl(reading)) {
        Format::Signal(SignalFile::open_methyl(reading, &name, index)?)
    } else if is_signal(&name) {
        Format::Signal(SignalFile::open(reading, &name, index)?)
    } else if is_gwas(reading, &name) {
        Format::Gwas(GwasFile::open(reading, &name, index)?)
    } else if let Some(layout) = domains::layout(reading, &name) {
        Format::Features(FeatureFile::Domains(DomainFile::open(
            reading, &name, layout,
        )?))
    } else if Kind::of(&name).is_none()
        && is_compressed(&name)
        && (index.is_some() || has_index(reading))
    {
        Format::Columns(ColumnFile::open(reading, &name, index)?)
    } else {
        Format::Features(FeatureFile::open(reading, &name, index)?)
    };
    Ok(Source {
        location,
        data,
        name,
        format,
    })
}

/// How genie reads a track whose file type a track hub gives, so the file name can be anything.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Typed {
    /// bigBed, bigWig and the other UCSC big formats.
    Big,
    Bam,
    Cram,
    Vcf,
    /// The Hi-C files of Juicer.
    Hic,
}

impl Typed {
    /// The way to read a hub type such as `bigBed`, `bam` or `vcfTabix`, if genie can read it.
    pub fn of(kind: &str) -> Option<Self> {
        match kind {
            "bam" => Some(Self::Bam),
            "cram" => Some(Self::Cram),
            "vcf" | "vcfTabix" | "vcfPhasedTrio" => Some(Self::Vcf),
            "hic" => Some(Self::Hic),
            _ if kind.starts_with("big") => Some(Self::Big),
            _ => None,
        }
    }
}

/// Opens a track with a file type from a track hub, and with the index that the hub names. A copy
/// of the file on this computer comes with its own index.
pub fn open_typed(
    location: Location,
    typed: Typed,
    index: Option<&Location>,
    copy: Option<Prepared>,
) -> Result<Source, String> {
    let name = location.name();
    let (data, own) = copy.map_or((None, None), |copy| (Some(copy.data), copy.index));
    let reading = data.as_ref().unwrap_or(&location);
    let index = if data.is_some() { own.as_ref() } else { index };
    let format = match typed {
        Typed::Big => open_bbi(reading, &name, None)?,
        Typed::Bam => Format::Reads(ReadFile::open_bam(reading, &name, index)?),
        Typed::Cram => Format::Reads(ReadFile::open_cram(reading, &name, index)?),
        Typed::Vcf => Format::Variants(VariantFile::open(reading, &name, index)?),
        Typed::Hic => Format::Contacts(ContactFile::open(reading, &name)?),
    };
    Ok(Source {
        location,
        data,
        name,
        format,
    })
}

fn open_bbi(location: &Location, name: &str, label: Option<&str>) -> Result<Format, String> {
    let mut file = location.open()?;
    let mut index = bbi::Index::read(&mut file)
        .map_err(|error| format!("The file {name} is not valid. {error}"))?;
    if let Some(field) = label {
        index.label_with(field);
    }
    Ok(if index.is_interact() {
        Format::Links(LinkFile::Big { index })
    } else if index.is_maf() {
        let remote = location.is_remote();
        Format::Species(SpeciesFile::Big { index, remote })
    } else if index.is_bed() {
        Format::Features(FeatureFile::BigBed { index })
    } else {
        Format::Signal(SignalFile::BigWig { index })
    })
}

fn fits(name: &str, size: u64) -> Result<(), String> {
    if size > PLAIN_LIMIT {
        return Err(format!(
            "The file {name} is larger than 50 MB. Compress it with bgzip, then index it with tabix."
        ));
    }
    Ok(())
}

pub fn feature_fields(source: &Source, feature: &Feature) -> Vec<Field> {
    match &source.format {
        Format::Features(FeatureFile::BigBed { index }) => index.fields(feature.extra()),
        Format::Features(FeatureFile::Indexed { kind, .. } | FeatureFile::Table { kind, .. }) => {
            match kind {
                // Only the transcripts of a big gene prediction have an ID.
                Kind::Bed if feature.id().is_some() => genepred::fields(feature),
                Kind::Bed => bed::fields(feature.extra()),
                Kind::Gff | Kind::Gtf => gff::fields(feature.extra()),
                Kind::Paf => genie_formats::paf::fields(feature.extra()),
                Kind::Psl => genie_formats::psl::fields(feature.extra()),
            }
        }
        Format::Columns(file) => file.fields(feature.extra()),
        Format::Features(FeatureFile::Made(file)) => file.fields(feature.extra()),
        Format::Features(FeatureFile::Motifs(_)) => MotifFile::fields(feature.extra()),
        Format::Features(FeatureFile::Domains(_)) => DomainFile::fields(feature.extra()),
        Format::Features(FeatureFile::Records { .. }) => {
            genie_formats::genbank::fields(feature.extra())
        }
        _ => Vec::new(),
    }
}

pub use genie_render::card::read_fields;

pub fn link_fields(source: &Source, link: &Interaction) -> Vec<Field> {
    match &source.format {
        Format::Links(file) => file.fields(link),
        _ => Vec::new(),
    }
}

pub use genie_formats::vcf::INHERITANCE;
/// The most variants of a loaded region whose LD genie finds.
pub const LD_LIMIT: usize = 1_000;
/// The word of sessions for the LD of all samples.
pub const ALL_SAMPLES: &str = "all";

/// The key of the samples of the LD of a track in its options. It is 0 for all samples, and a
/// hash of the name of a group.
pub fn ld_key(group: Option<&str>) -> u64 {
    use std::hash::{BuildHasher, BuildHasherDefault, DefaultHasher};
    group.map_or(0, |name| {
        BuildHasherDefault::<DefaultHasher>::default().hash_one(name) | 1
    })
}

/// Loaded variants with the r² of each pair of them over some samples, or over all samples
/// without `samples`. A region with more than `LD_LIMIT` variants gets no r².
pub fn with_ld(loaded: Loaded, samples: Option<&[usize]>) -> Loaded {
    let Content::Variants(calls) = &loaded.content else {
        return loaded;
    };
    if calls.variants.len() > LD_LIMIT {
        return Loaded { ld: None, ..loaded };
    }
    let rows: Vec<&[Call]> = calls
        .variants
        .iter()
        .map(|variant| variant.calls.as_slice())
        .collect();
    let matrix = Matrix::new(&rows, samples);
    Loaded {
        ld: Some(Arc::new(matrix)),
        ..loaded
    }
}

/// The name of the field of the review mark of a variant.
pub const REVIEW: &str = "Review";
/// The name of the field of the review note of a variant.
pub const REVIEW_NOTE: &str = "Review note";
/// The name of the field that shows whether the other file of a comparison has a variant.
pub const COMPARISON: &str = "Comparison";

/// The rules of a filter with the labels of the fields of a track. A rule that names an INFO key
/// of a variant file, as `EUR_AF`, takes the label of the field of that key.
pub fn labeled_rules(source: &Source, rules: &[fields::Rule]) -> Vec<fields::Rule> {
    let infos = match &source.format {
        Format::Variants(file) => file.infos(),
        _ => &[],
    };
    vcf::labeled_rules(rules, infos)
}

/// The fields of a variant for its card, the filters and the variant table. With the trios of
/// the track, the Inheritance field lists what their calls say, as Mendelian error, De novo or
/// Consistent. The review mark of the variant gives the first fields, and the comparison with
/// another file gives the next one.
pub fn variant_fields(
    source: &Source,
    variant: &Variant,
    trios: &[Trio],
    review: Option<&Review>,
) -> Vec<Field> {
    let Format::Variants(file) = &source.format else {
        return Vec::new();
    };
    let mut found = Vec::new();
    if let Some(review) = review {
        found.push(Field {
            label: REVIEW.to_owned(),
            value: review.verdict.label().to_owned(),
        });
        if !review.note.is_empty() {
            found.push(Field {
                label: REVIEW_NOTE.to_owned(),
                value: review.note.clone(),
            });
        }
    }
    if let Some(compared) = &variant.compared {
        found.push(Field {
            label: COMPARISON.to_owned(),
            value: compared.outcome.label().to_owned(),
        });
    }
    found.extend(vcf::variant_fields(variant, file.infos(), trios));
    found
}

#[cfg(test)]
pub fn load(
    source: &Source,
    contig: &str,
    region: Region,
    options: Options,
    step: u64,
    detail: bool,
    reference: impl FnMut(Region) -> Result<Vec<u8>, String>,
) -> Result<Loaded, String> {
    let scope = Scope {
        step,
        detail,
        length: region.end(),
        ..Scope::default()
    };
    load_kept(source, contig, region, options, scope, reference)
}

/// A cut of the reads of a read file in a region for the web viewer, with the options and the
/// rules of its track. The cut keeps the reads that the app keeps of a load of `loaded`. A CRAM
/// file needs the bases of its reference, which `reference` gives for a region of the contig. The
/// contig comes with its name in the file and its name in the page.
pub fn cut(
    source: &Source,
    contig: (&str, &str),
    (region, loaded): (Region, Region),
    (options, rules): (Options, &[Rule]),
    reference: impl FnMut(Region) -> Result<Vec<u8>, String>,
) -> Result<Cut, String> {
    let limit = read_limit(options, loaded);
    let kept = (options, rules);
    match &source.format {
        Format::Reads(file) => file.cut(source.data(), (contig, region, limit), kept, reference),
        _ => Err(format!("{} has no reads.", source.name)),
    }
}

/// The contacts of a Hi-C file in a region for a page of the web viewer. They have the bins of a
/// view with `step` bases for each pixel, and the values that a new track shows.
pub fn cut_contacts(
    source: &Source,
    (contig, region): (&str, Region),
    step: u64,
) -> Result<Contacts, String> {
    let Format::Contacts(file) = &source.format else {
        return Err(format!("{} is not a Hi-C file.", source.name));
    };
    let showing = (step, Showing::default());
    match file.load(source.data(), contig, region, showing)?.content {
        Content::Contacts(found) => Ok(found),
        _ => Err(format!("{} has no contacts.", source.name)),
    }
}

/// The signal of a track in a region for a page of the web viewer. A lifted track gives it at the
/// places of the lift. It has each value when there are few enough of them, else summaries.
pub fn cut_signal(
    source: &Source,
    lift: Option<&Lift>,
    place: (&str, Region),
    options: Options,
) -> Result<Vec<Summary>, String> {
    if let (Format::Signal(file), None) = (&source.format, lift) {
        return file.cut(source.data(), place, options.methyl);
    }
    let scope = Scope {
        step: 1,
        detail: true,
        length: place.1.end(),
        ..Scope::default()
    };
    let none = |_: Region| Err(format!("{} has no bases.", source.name));
    match signal::fitted(load_track(source, lift, place, options, scope, none)?) {
        Some(found) => Ok(found),
        // No chain of the lift goes to the region.
        None if source.has_signal() || lift.is_some() => Ok(Vec::new()),
        None => Err(format!("{} has no signal.", source.name)),
    }
}

/// How to load a region. It has the step of the summaries, whether to load the records or their
/// density, the filter and the length of the contig. It also has the phased SNVs that give
/// haplotypes to reads, in the order of their places, and the cell type of each barcode. A
/// variant track that compares has the other file.
#[derive(Debug, Clone, Copy, Default)]
pub struct Scope<'a> {
    pub step: u64,
    pub detail: bool,
    pub rules: &'a [Rule],
    pub length: u64,
    pub phased: &'a [Phased],
    pub cells: Option<&'a Arc<CellMap>>,
    /// The two read files of a depth ratio track.
    pub depths: Option<&'a Depths>,
    pub rival: Option<&'a Rival>,
}

/// How far out of a region of reads genie reads the phased SNVs, for reads that reach out of it.
const PHASE_MARGIN: u64 = 100_000;

/// The phased SNVs that give haplotypes to the reads of a read track. They come from a variant
/// track, its name of the contig in view, and a sample.
#[derive(Debug, Clone)]
pub struct Phasing {
    pub source: Arc<Source>,
    pub contig: String,
    pub sample: usize,
}

impl Phasing {
    /// The phasing of the reads of a track on a contig, from its options. A track with a lift,
    /// or a variant track with a lift, has none.
    pub fn of(tracks: &[Track], track: &Track, contig: usize) -> Option<Self> {
        let phase = track.options.phase?;
        if track.lift.is_some() || !track.source.has_reads() {
            return None;
        }
        let variants = tracks
            .iter()
            .find(|other| other.id == phase.track && other.lift.is_none())?;
        Some(Self {
            source: Arc::clone(&variants.source),
            contig: variants.contigs.get(contig)?.clone()?,
            sample: phase.sample,
        })
    }

    /// The phased SNVs of the sample in a region and `PHASE_MARGIN` on each side, in the order
    /// of their places. A region whose records are too large to read has none.
    pub fn sites(&self, region: Region) -> Result<Vec<Phased>, String> {
        let Format::Variants(file) = &self.source.format else {
            return Ok(Vec::new());
        };
        let around = Region::between(
            region.start().saturating_sub(PHASE_MARGIN),
            region.end().saturating_add(PHASE_MARGIN),
        );
        let found = file
            .phased(self.source.data(), (&self.contig, around), self.sample)
            .map_err(|error| format!("{}: {error}", self.source.name))?;
        let Some(mut sites) = found else {
            log::info!(
                "The phased SNVs of {} are too large to read.",
                self.source.name
            );
            return Ok(Vec::new());
        };
        sites.sort_by_key(|site| site.position);
        Ok(sites)
    }
}

/// The sample of a variant track whose phased SNVs give haplotypes to the reads of a read
/// track. It is the first sample with the name of a sample of the reads (SM of @RG), else the
/// first sample.
pub fn phase_sample(reads: &Source, variants: &Source) -> usize {
    variants
        .samples()
        .iter()
        .position(|name| reads.read_samples().contains(name))
        .unwrap_or(0)
}

/// True for a track whose phased SNVs can give haplotypes to reads. It must be a variant track
/// with samples, without a lift.
pub fn can_phase(track: &Track) -> bool {
    track.source.has_variants() && track.lift.is_none() && !track.source.samples().is_empty()
}

/// Loads like `load`, and a zoomed-out bigBed density counts only the features that pass the
/// rules when their data is at most `DENSITY_BUDGET` bytes.
pub fn load_kept(
    source: &Source,
    contig: &str,
    region: Region,
    options: Options,
    scope: Scope<'_>,
    mut reference: impl FnMut(Region) -> Result<Vec<u8>, String>,
) -> Result<Loaded, String> {
    let location = source.data();
    let loaded = match &source.format {
        Format::Features(file) => file.load(location, contig, region, scope, DENSITY_BUDGET)?,
        Format::Variants(file) => {
            let loaded = match scope.rival.filter(|_| scope.detail) {
                Some(rival) => {
                    let names = rule_names(scope.rules);
                    let place = (contig, region);
                    let variants = rival.variants(source, place, &names, &mut reference)?;
                    Loaded::variants(region, variants, file.samples().len())
                }
                None => file.load(location, contig, region, scope)?,
            };
            match options.baf {
                Some(sample) => {
                    let found = file.fractions(location, (contig, region), sample)?;
                    Loaded {
                        fractions: found.map(Arc::from),
                        ..loaded
                    }
                }
                None => loaded,
            }
        }
        Format::Reads(file) => file.load(location, contig, region, (options, scope), reference)?,
        Format::Signal(file) => file.load(location, contig, region, scope.step, options.methyl)?,
        Format::Links(file) => file.load(location, contig, region)?,
        Format::Segments(file) => file.load(contig, region),
        Format::Contacts(file) => {
            file.load(location, contig, region, (scope.step, options.contacts))?
        }
        Format::Columns(file) => {
            file.load(location, contig, region, (scope.step, options.table))?
        }
        Format::Gwas(file) => file.load(location, contig, region)?,
        Format::Junctions(file) => file.load(contig, region),
        Format::Fragments(file) => file.load(location, contig, region, scope.cells)?,
        Format::Species(file) => file.load(location, (contig, region), scope.step)?,
        Format::Ratio(file) => {
            let ratios = file.load(scope.depths, region, scope.step, &mut reference)?;
            Loaded::ratios(region, ratios)
        }
    };
    Ok(Loaded { options, ..loaded })
}

/// Loads a region of a contig in view for a track, through its lift when it has one.
pub fn load_track(
    source: &Source,
    lift: Option<&Lift>,
    (contig, region): (&str, Region),
    options: Options,
    scope: Scope<'_>,
    reference: impl FnMut(Region) -> Result<Vec<u8>, String>,
) -> Result<Loaded, String> {
    match lift {
        Some(lift) => load_lifted(source, lift, (contig, region), options, scope),
        None => load_kept(source, contig, region, options, scope, reference),
    }
}

/// The contig in view and the span of a span of a contig of a file, through a lift when the
/// track has one.
fn placed(
    assembly: &Assembly,
    lift: Option<&Lift>,
    contig: &str,
    span: Region,
) -> Option<(usize, Region)> {
    match lift {
        Some(lift) => {
            let (name, span, _) = lift.place(contig, span)?;
            Some((assembly.find(name)?, span))
        }
        None => Some((assembly.find(contig)?, span)),
    }
}

/// The fields of the row of an association for its card.
pub fn association_fields(source: &Source, association: &Association) -> Vec<Field> {
    match (&source.format, &association.row) {
        (Format::Gwas(file), Some(row)) => file.fields(row),
        _ => Vec::new(),
    }
}

/// What decides which features or variants stay in a track. It has the rules of the filter of the
/// track, and the trios and the review marks that give fields to its variants. A filter on the
/// comparison of the variants also has the other file and the reference.
#[derive(Debug, Clone, Default)]
pub struct Keep {
    rules: Vec<Rule>,
    /// The names of fields that the variants keep, besides the ones of the rules.
    names: Vec<String>,
    trios: Arc<[Trio]>,
    reviews: Arc<Reviews>,
    rival: Option<(Rival, Arc<Reference>)>,
}

impl Keep {
    pub fn of(tracks: &[Track], track: &Track, reference: &Arc<Reference>) -> Self {
        let rules = &track.filter.rules;
        let compares = rules.iter().any(|rule| rule.label == COMPARISON);
        let rival = compares.then(|| Rival::of(tracks, track)).flatten();
        Self {
            rules: rules.clone(),
            names: Vec::new(),
            trios: Arc::clone(&track.trios),
            reviews: Arc::clone(&track.reviews),
            rival: rival.map(|rival| (rival, Arc::clone(reference))),
        }
    }

    /// The same, and the variants keep the fields with these names of a long INFO.
    pub fn with_names(self, names: &[String]) -> Self {
        let names = names.to_vec();
        Self { names, ..self }
    }

    /// The rules of the filter.
    pub fn rules(&self) -> &[Rule] {
        &self.rules
    }

    /// The other file of the comparison, when the filter has a rule on its outcome.
    pub fn rival(&self) -> Option<&Rival> {
        self.rival.as_ref().map(|(rival, _)| rival)
    }

    /// The variants of a region of a file, with the result of the comparison for them when the
    /// filter has a rule on it.
    pub(super) fn variants(
        &self,
        source: &Source,
        file: &VariantFile,
        contig: &str,
        region: Region,
    ) -> Result<Vec<Variant>, String> {
        let mut names = rule_names(&self.rules);
        names.extend(self.names.iter().map(String::as_str));
        let Some((rival, reference)) = &self.rival else {
            return file.variants(source.data(), contig, region, &names);
        };
        let assembly = &reference.assembly;
        let place = assembly.find(contig);
        let place = place.ok_or_else(|| format!("The reference has no contig {contig}."))?;
        let length = assembly.contigs()[place].length;
        rival.variants(source, (contig, region), &names, &mut |window| {
            reference.fetch(place, window.clamp_to(length))
        })
    }

    /// Checks whether a variant stays. The contig has its name in the file.
    pub fn judge(&self, source: &Source, contig: &str) -> impl Fn(&Variant) -> bool {
        let trios = trio::on(contig, &self.trios);
        move |variant| {
            let review = self.reviews.of(contig, variant);
            self.rules.is_empty()
                || fields::passes(
                    &self.rules,
                    &variant_fields(source, variant, &trios, review),
                )
        }
    }
}

/// A feature or a variant that a jump goes to.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Item {
    pub span: Region,
    /// The reference allele and the alternate alleles of a variant, as in the key of its review.
    /// Variants of the same place have different alleles.
    pub alleles: Option<(String, String)>,
}

impl From<Region> for Item {
    fn from(span: Region) -> Self {
        let alleles = None;
        Self { span, alleles }
    }
}

impl Item {
    fn of(variant: &Variant) -> Self {
        let alternates = variant.alternates.join(",");
        Self {
            span: variant.span,
            alleles: Some((variant.reference.clone(), alternates)),
        }
    }

    /// Where the item is in the order of a track.
    fn order(&self) -> impl Ord + '_ {
        (self.span.start(), self.span.end(), &self.alleles)
    }

    /// True for the variant of the item. An item without alleles is each variant of its place.
    pub fn is(&self, variant: &Variant) -> bool {
        variant.span.start() == self.span.start()
            && (self.alleles.is_none() || self.alleles == Self::of(variant).alleles)
    }
}

/// The place from which a jump goes on.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Origin {
    /// A jump goes to an item with another start.
    Position(u64),
    /// A jump goes to the item after or before this one, which can have the same start.
    Item(Item),
}

impl Origin {
    /// True for an item on the side of the jump.
    fn precedes(&self, item: &Item, forward: bool) -> bool {
        let side = match self {
            Self::Position(position) => item.span.start().cmp(position),
            Self::Item(from) => item.order().cmp(&from.order()),
        };
        side == if forward {
            Ordering::Greater
        } else {
            Ordering::Less
        }
    }

    fn start(&self) -> u64 {
        match self {
            Self::Position(position) => *position,
            Self::Item(item) => item.span.start(),
        }
    }
}

/// The next or the previous item of a track from a place on a contig, on this contig or on the
/// contigs after or before it.
pub fn neighbor(
    source: &Source,
    names: &[Option<String>],
    assembly: &Assembly,
    contig: usize,
    from: &Origin,
    forward: bool,
    keep: &Keep,
) -> Result<Option<(usize, Item)>, String> {
    let count = assembly.contigs().len().min(names.len());
    if !source.can_jump() || contig >= count {
        return Ok(None);
    }
    let order: Vec<usize> = if forward {
        (contig..count).collect()
    } else {
        (0..=contig).rev().collect()
    };
    for index in order {
        let Some(name) = names[index].as_deref() else {
            continue;
        };
        let length = assembly.contigs()[index].length;
        let from = (index == contig).then_some(from);
        if let Some(item) = nearest(source, name, length, from, forward, keep)? {
            return Ok(Some((index, item)));
        }
    }
    Ok(None)
}

fn nearest(
    source: &Source,
    name: &str,
    length: u64,
    from: Option<&Origin>,
    forward: bool,
    keep: &Keep,
) -> Result<Option<Item>, String> {
    let items = |low: u64, high: u64| -> Result<_, String> {
        let found = kept(source, name, Region::between(low, high), keep)?;
        let is_in = move |item: &Item| (low..high).contains(&item.span.start());
        let is_beyond = move |item: &Item| from.is_none_or(|from| from.precedes(item, forward));
        Ok(found
            .into_iter()
            .filter(move |item| is_in(item) && is_beyond(item)))
    };
    let mut size = SEARCH;
    if forward {
        let mut low = from.map_or(0, Origin::start);
        while low < length {
            let high = low.saturating_add(size).min(length);
            let found = items(low, high)?.min_by(|one, other| one.order().cmp(&other.order()));
            if found.is_some() {
                return Ok(found);
            }
            (low, size) = (high, size.saturating_mul(2));
        }
    } else {
        let mut high = from.map_or(length, |from| from.start() + 1).min(length);
        while high > 0 {
            let low = high.saturating_sub(size);
            let found = items(low, high)?.max_by(|one, other| one.order().cmp(&other.order()));
            if found.is_some() {
                return Ok(found);
            }
            (high, size) = (low, size.saturating_mul(2));
        }
    }
    Ok(None)
}

/// The features or the variants of a region that pass the filter.
fn kept(source: &Source, contig: &str, region: Region, keep: &Keep) -> Result<Vec<Item>, String> {
    let passes = |feature: &&Feature| {
        keep.rules.is_empty() || fields::passes(&keep.rules, &feature_fields(source, feature))
    };
    Ok(match &source.format {
        Format::Features(file) => file
            .features(source.data(), contig, region)?
            .1
            .iter()
            .filter(passes)
            .map(|feature| feature.span().into())
            .collect(),
        Format::Variants(file) => {
            let judge = keep.judge(source, contig);
            keep.variants(source, file, contig, region)?
                .iter()
                .filter(|variant| judge(variant))
                .map(Item::of)
                .collect()
        }
        Format::Reads(_)
        | Format::Signal(_)
        | Format::Links(_)
        | Format::Segments(_)
        | Format::Contacts(_)
        | Format::Columns(_)
        | Format::Gwas(_)
        | Format::Junctions(_)
        | Format::Fragments(_)
        | Format::Ratio(_)
        | Format::Species(_) => Vec::new(),
    })
}

/// True when the track has a feature or a variant with this name at this place and the filter
/// hides all of them.
pub fn hides(source: &Source, contig: &str, span: Region, name: &str, keep: &Keep) -> bool {
    if keep.rules.is_empty() {
        return false;
    }
    let judge = keep.judge(source, contig);
    let same = |other: &str| other.eq_ignore_ascii_case(name);
    let passes: Vec<bool> = match &source.format {
        Format::Features(file) => file
            .features(source.data(), contig, span)
            .map(|(_, features)| {
                features
                    .iter()
                    .filter(|feature| same(feature.name()) && feature.span() == span)
                    .map(|feature| fields::passes(&keep.rules, &feature_fields(source, feature)))
                    .collect()
            })
            .unwrap_or_default(),
        Format::Variants(file) => keep
            .variants(source, file, contig, span)
            .map(|variants| {
                variants
                    .iter()
                    .filter(|variant| same(&variant.id) && variant.span == span)
                    .map(&judge)
                    .collect()
            })
            .unwrap_or_default(),
        Format::Reads(_)
        | Format::Signal(_)
        | Format::Links(_)
        | Format::Segments(_)
        | Format::Contacts(_)
        | Format::Columns(_)
        | Format::Gwas(_)
        | Format::Junctions(_)
        | Format::Fragments(_)
        | Format::Ratio(_)
        | Format::Species(_) => Vec::new(),
    };
    !passes.is_empty() && passes.iter().all(|kept| !kept)
}

/// The first feature of a name in the name indexes of bigBed files, with the lift of its track.
pub fn lookup(
    sources: &[(Arc<Source>, Option<Arc<Lift>>)],
    name: &str,
    assembly: &Assembly,
) -> Option<Named> {
    let name = name.trim();
    sources.iter().find_map(|(source, lift)| {
        let Format::Features(file) = &source.format else {
            return None;
        };
        file.find(source.data(), name)
            .into_iter()
            .find_map(|(contig, feature)| {
                let (contig, span) = placed(assembly, lift.as_deref(), &contig, feature.span())?;
                Some(Named {
                    name: feature.name().to_owned(),
                    contig,
                    span,
                })
            })
    })
}

/// The places of an HGVS name on the transcripts that have its reference as their name. They come
/// from the files with an index of names, which genie reads in parts.
pub fn lookup_variant(
    sources: &[(Arc<Source>, Option<Arc<Lift>>)],
    name: &Hgvs,
    assembly: &Assembly,
) -> Vec<(usize, Region)> {
    let mut found = Vec::new();
    for (source, lift) in sources {
        let Format::Features(file) = &source.format else {
            continue;
        };
        for (contig, feature) in file.find(source.data(), &name.reference) {
            let place = name
                .on(&feature)
                .and_then(|span| placed(assembly, lift.as_deref(), &contig, span));
            found.extend(place);
        }
    }
    found
}

/// The names of the features or variants of a file, on the assembly in view through the lift of
/// the track when it has one.
pub fn names(source: &Source, assembly: &Assembly, lift: Option<&Lift>) -> Result<Names, String> {
    if source.data().is_remote() {
        return Ok(Names::default());
    }
    let entries = match &source.format {
        Format::Features(file) => file.names(source.data())?,
        Format::Variants(file) => file.names(source.data())?,
        Format::Reads(_)
        | Format::Signal(_)
        | Format::Links(_)
        | Format::Segments(_)
        | Format::Contacts(_)
        | Format::Columns(_)
        | Format::Gwas(_)
        | Format::Junctions(_)
        | Format::Fragments(_)
        | Format::Ratio(_)
        | Format::Species(_) => {
            return Ok(Names::default());
        }
    };
    Ok(Names::new(entries.into_iter().filter_map(|entry| {
        let (contig, span) = placed(assembly, lift, &entry.contig, entry.span)?;
        Some(Named {
            contig,
            name: entry.name,
            span,
        })
    })))
}

#[cfg(test)]
mod tests {
    use std::fs;
    use std::path::PathBuf;
    use std::sync::Arc;

    use genie_core::alignment::{
        Alignment, DUPLICATE, MATE_REVERSE, Mate, Op, PAIRED, PROPER, Pairing, QC_FAIL, REVERSE,
        SECONDARY, Tags,
    };
    use genie_core::species::Comparison;
    use genie_core::{Assembly, Contig, Feature, Names, Region, Strand};
    use genie_formats::features::Kind;
    use genie_formats::tabix;
    use genie_render::features::Mode;
    use genie_render::scene::Hue;
    use genie_render::signal::{Scale, Style};

    use super::reads::Reads;
    use super::{
        Change, Contacts, Content, FeatureFile, Format, Gather, Grouping, Job, Keep, Kept, Kinds,
        Loaded, Methyl, Options, Origin, Pick, Plot, Prepared, Scope, Showing, SignalFile, Source,
        Splices, TAG_GROUPS, Toggle, Track, Typed, VariantFile, change, contig_names,
        feature_fields, fits, hides, is_track, junctions, kept, link_fields, load, load_kept,
        lookup, names, open, open_bbi, open_typed, open_with, variant_fields,
    };
    use crate::location::Location;
    use crate::scratch::Scratch;
    use genie_formats::fields::{Rule, Test};

    fn region(start: u64, end: u64) -> Region {
        Region::new(start, end).unwrap()
    }

    fn assembly() -> Assembly {
        Assembly::new(
            ["chr1", "chr2", "chrM"]
                .into_iter()
                .map(|name| Contig {
                    name: name.to_owned(),
                    length: 1_000_000,
                })
                .collect(),
        )
    }

    fn track() -> Track {
        let source = Source {
            location: PathBuf::from("/data/genes.bed.gz").into(),
            name: "genes.bed.gz".to_owned(),
            data: None,
            format: Format::Features(FeatureFile::Indexed {
                kind: Kind::Bed,
                index: tabix::Index::default(),
            }),
        };
        let mut track = Track::new(7, Arc::new(source), &assembly());
        track.contigs = vec![Some("1".to_owned()), None, None];
        track
    }

    fn loaded(region: Region, count: usize) -> Arc<Loaded> {
        let features = (0..count)
            .map(|_| Feature::new("", region, Strand::Forward))
            .collect();
        Arc::new(Loaded::features(region, features))
    }

    fn ids(tracks: &[Track]) -> Vec<u64> {
        tracks.iter().map(|track| track.id).collect()
    }

    fn three() -> Vec<Track> {
        (0..3)
            .map(|id| {
                let mut track = track();
                track.id = id;
                track
            })
            .collect()
    }

    #[test]
    fn changes_set_the_mode_and_the_hue() {
        let mut tracks = three();
        change(&mut tracks, 1, Change::Mode(Mode::Collapsed));
        change(&mut tracks, 1, Change::Hue(Hue::Orange));
        assert_eq!(tracks[1].mode, Some(Mode::Collapsed));
        assert_eq!(tracks[1].hue, Hue::Orange);
    }

    #[test]
    fn changes_set_the_signal_style_and_the_link() {
        let mut tracks = three();
        change(&mut tracks, 1, Change::Style(Style::Line));
        change(&mut tracks, 1, Change::Link);
        assert_eq!(
            tracks[1].plot,
            Plot {
                style: Style::Line,
                linked: true,
                ..Plot::default()
            }
        );
        change(&mut tracks, 1, Change::Link);
        assert!(!tracks[1].plot.linked);
    }

    #[test]
    fn changes_toggle_the_file_colors() {
        let mut tracks = three();
        assert!(tracks[1].plot.colors);
        assert!(tracks[1].source.has_colors());
        change(&mut tracks, 1, Change::Colors);
        assert!(!tracks[1].plot.colors);
    }

    #[test]
    fn changes_toggle_the_pair_colors() {
        let mut tracks = three();
        assert!(tracks[1].plot.look.pairs);
        tracks[1].slot.wanted = Some((0, region(0, 10)));
        change(&mut tracks, 1, Change::Pairs);
        assert!(!tracks[1].plot.look.pairs);
        assert_eq!(tracks[1].slot.wanted, Some((0, region(0, 10))));
    }

    #[test]
    fn changes_toggle_the_modification_colors() {
        let mut tracks = three();
        assert!(!tracks[1].plot.look.mods);
        change(&mut tracks, 1, Change::Mods);
        assert!(tracks[1].plot.look.mods);
        change(&mut tracks, 1, Change::Mods);
        assert!(!tracks[1].plot.look.mods);
    }

    #[test]
    fn grouping_packs_each_group_under_its_label() {
        let phased = |start: u64, phase: Option<i64>| Alignment {
            tags: Tags {
                phase,
                ..Tags::default()
            },
            ..alignment(start, vec![(Op::Match, 10)])
        };
        let reads = vec![
            phased(10, Some(2)),
            phased(10, None),
            phased(12, Some(1)),
            phased(14, Some(2)),
            phased(40, Some(1)),
        ];
        let options = Options {
            group: Grouping::Phase,
            downsample: false,
            ..Options::default()
        };
        let loaded = piled(region(0, 100), reads, options);
        let Content::Reads(pile) = &loaded.content else {
            panic!("expected reads");
        };
        let labels: Vec<(usize, &str)> = pile
            .groups
            .iter()
            .map(|(row, label)| (*row, label.as_str()))
            .collect();
        assert_eq!(
            labels,
            [(0, "Haplotype 1"), (1, "Haplotype 2"), (3, "No haplotype")]
        );
        assert_eq!(pile.rows, [1, 3, 0, 2, 0]);
        assert_eq!(pile.count, 4);
        let (rows, count, groups) = pile.packed(region(30, 100));
        assert_eq!((rows[4], count), (0, 1));
        assert_eq!(groups, [(0, "Haplotype 1".to_owned())]);
    }

    #[test]
    fn read_tracks_turn_into_sashimi_plots() {
        let mut tracks = three();
        assert!(!tracks[1].plot.sashimi);
        assert_eq!(tracks[1].plot.junction_reads, 1);
        change(&mut tracks, 1, Change::Sashimi);
        change(&mut tracks, 1, Change::JunctionReads(5));
        assert!(tracks[1].plot.sashimi);
        assert_eq!(tracks[1].plot.junction_reads, 5);
        change(&mut tracks, 1, Change::Sashimi);
        assert!(!tracks[1].plot.sashimi);
    }

    #[test]
    fn changes_switch_the_grouping_and_reload() {
        let mut tracks = three();
        tracks[1].slot.wanted = Some((0, region(0, 10)));
        change(&mut tracks, 1, Change::Group(Grouping::Phase));
        assert_eq!(tracks[1].options.group, Grouping::Phase);
        assert_eq!(tracks[1].slot.wanted, None);
        change(&mut tracks, 1, Change::Group(Grouping::Strand));
        assert_eq!(tracks[1].options.group, Grouping::Strand);
        change(&mut tracks, 1, Change::Group(Grouping::Strand));
        assert_eq!(tracks[1].options.group, Grouping::None);
    }

    #[test]
    fn strand_groups_put_forward_reads_first() {
        let reads = vec![
            Alignment {
                flags: REVERSE,
                ..alignment(10, vec![(Op::Match, 10)])
            },
            alignment(10, vec![(Op::Match, 10)]),
        ];
        let options = Options {
            group: Grouping::Strand,
            ..Options::default()
        };
        let loaded = piled(region(0, 100), reads, options);
        let Content::Reads(pile) = &loaded.content else {
            panic!("expected reads");
        };
        let labels: Vec<&str> = pile
            .groups
            .iter()
            .map(|(_, label)| label.as_str())
            .collect();
        assert_eq!(labels, ["Forward strand", "Reverse strand"]);
        assert_eq!(pile.rows, [1, 0]);
    }

    fn tagged(start: u64, tags: &[(&[u8; 2], &str)]) -> Alignment {
        let mut read = alignment(start, vec![(Op::Match, 10)]);
        read.tags.all = tags
            .iter()
            .map(|(name, value)| (**name, (*value).to_owned()))
            .collect();
        read
    }

    #[test]
    fn tag_groups_put_numbers_then_text_then_reads_without_the_tag() {
        let reads = vec![
            tagged(10, &[(b"CB", "TTG")]),
            tagged(10, &[(b"CB", "12")]),
            tagged(10, &[]),
            tagged(10, &[(b"CB", "AAC")]),
            tagged(10, &[(b"CB", "3")]),
        ];
        let options = Options {
            group: Grouping::Tag(*b"CB"),
            ..Options::default()
        };
        let loaded = piled(region(0, 100), reads, options);
        let Content::Reads(pile) = &loaded.content else {
            panic!("expected reads");
        };
        let labels: Vec<&str> = pile
            .groups
            .iter()
            .map(|(_, label)| label.as_str())
            .collect();
        assert_eq!(labels, ["CB 3", "CB 12", "CB AAC", "CB TTG", "No CB"]);
        let many: Vec<Alignment> = (0..40)
            .map(|index| tagged(10, &[(b"CB", &format!("cell{index:02}"))]))
            .collect();
        let loaded = piled(region(0, 100), many, options);
        let Content::Reads(pile) = &loaded.content else {
            panic!("expected reads");
        };
        assert_eq!(pile.groups.len(), TAG_GROUPS);
        assert_eq!(pile.groups.last().unwrap().1, "Other CB values");
    }

    #[test]
    fn cell_groups_put_the_reads_by_the_cell_types_of_their_barcodes() {
        let map = Arc::new(genie_core::cells::CellMap::new([
            ("pbmc1_AAACCCAAGAAACACT-1", "B cell"),
            ("pbmc1_AAACCCAAGAAACCAT-1", "T cell"),
            ("pbmc1_AAACCCAAGAAACCCA-1", "T cell"),
        ]));
        let reads = vec![
            tagged(10, &[(b"CB", "AAACCCAAGAAACACT-1")]),
            tagged(10, &[(b"CB", "AAACCCAAGAAACCAT-1")]),
            tagged(10, &[(b"CB", "GGGGGGGGGGGGGGGG-1")]),
            tagged(10, &[]),
            tagged(10, &[(b"XC", "AAACCCAAGAAACCCA")]),
        ];
        let options = Options {
            group: Grouping::Cell,
            ..Options::default()
        };
        let mut gather = Gather::new(region(0, 100), 0, options).with_cells(Some(map));
        for read in reads {
            gather.add(read);
        }
        let loaded = Loaded::reads(gather, vec![b'A'; 100], 0);
        let Content::Reads(pile) = &loaded.content else {
            panic!("expected reads");
        };
        let labels: Vec<&str> = pile
            .groups
            .iter()
            .map(|(_, label)| label.as_str())
            .collect();
        assert_eq!(
            labels,
            ["T cell", "B cell", "No cell type"],
            "the XC barcode is a T cell by its core, and the others have no cell type"
        );
        assert_eq!(pile.group_name((1, 0)), "T cell");
        assert!(!pile.group_has_value((2, 0)));
    }

    #[test]
    fn tag_colors_go_to_the_most_common_values() {
        let mut reads: Vec<Alignment> = Vec::new();
        for (value, count) in [("a", 1), ("b", 6), ("c", 5), ("d", 4), ("e", 3), ("f", 2)] {
            reads.extend((0..count).map(|_| tagged(10, &[(b"XT", value)])));
        }
        reads.push(tagged(10, &[]));
        let options = Options {
            color: Some(*b"XT"),
            downsample: false,
            ..Options::default()
        };
        let loaded = piled(region(0, 100), reads, options);
        let Content::Reads(pile) = &loaded.content else {
            panic!("expected reads");
        };
        let hue = |value: &str| {
            pile.reads
                .iter()
                .zip(&pile.hues)
                .find(|(read, _)| read.alignment.tags.get(*b"XT") == Some(value))
                .and_then(|(_, hue)| *hue)
        };
        assert_eq!(hue("b"), Some(Hue::ALL[0]));
        assert_eq!(hue("c"), Some(Hue::ALL[1]));
        assert_eq!(hue("f"), Some(Hue::ALL[4]));
        assert_eq!(hue("a"), None);
        assert_eq!(pile.hues.len(), pile.reads.len());
        let plain = piled(region(0, 100), vec![tagged(10, &[])], Options::default());
        let Content::Reads(pile) = &plain.content else {
            panic!("expected reads");
        };
        assert_eq!(pile.hues.len(), 0);
    }

    #[test]
    fn sorting_keeps_rows_until_new_reads_load() {
        let mut tracks = three();
        let reads = vec![
            alignment(10, vec![(Op::Match, 10)]),
            alignment(12, vec![(Op::Match, 10)]),
        ];
        let wide = region(0, 100);
        let loaded = piled(wide, reads, Options::default());
        tracks[1].slot.wanted = Some((0, wide));
        tracks[1].accept_at(0, 0, wide, Ok(Arc::new(loaded)));
        change(&mut tracks, 1, Change::Sort(0, 15));
        assert_eq!(tracks[1].slot.order.as_ref().map(|(at, _)| *at), Some(15));
        tracks[1].slot.wanted = Some((0, wide));
        tracks[1].accept_at(0, 0, wide, Ok(loaded_reads(wide)));
        assert_eq!(tracks[1].slot.order, None);
    }

    fn loaded_reads(wide: Region) -> Arc<Loaded> {
        let reads = vec![alignment(30, vec![(Op::Match, 10)])];
        Arc::new(piled(wide, reads, Options::default()))
    }

    #[test]
    fn loaded_reads_count_junctions_of_all_reads() {
        let spliced = |start| {
            alignment(
                start,
                vec![(Op::Match, 10), (Op::Skip, 50), (Op::Match, 10)],
            )
        };
        let mut alignments: Vec<Alignment> = (0..150).map(|_| spliced(10)).collect();
        alignments.push(alignment(30, vec![(Op::Match, 10)]));
        let loaded = piled(region(0, 1_000), alignments, Options::default());
        let Content::Reads(pile) = &loaded.content else {
            panic!("expected reads");
        };
        assert!(pile.reads.len() < 150, "{}", pile.reads.len());
        let found: Vec<(Region, u32)> = pile
            .junctions
            .iter()
            .map(|junction| (junction.span, junction.count))
            .collect();
        assert_eq!(found, [(region(20, 70), 150)]);
    }

    /// Also the reads that genie leaves out of the rows count. The call on the C of one read, where
    /// all other reads have the base of the reference, does not.
    #[test]
    fn loaded_reads_tally_methylation_of_all_reads_per_group() {
        use genie_core::methylation::Site;
        use genie_core::modification::{Call, Code, Modifications};
        let methylated = |phase: i64, at: u32, chance: u8| {
            let mut read = alignment(10, vec![(Op::Match, 10)]);
            read.bases[at as usize] = b'C';
            read.tags.phase = Some(phase);
            read.tags.mods = Modifications {
                codes: vec![Code {
                    base: b'C',
                    code: "m".to_owned(),
                }],
                calls: vec![Call {
                    at,
                    code: 0,
                    chance,
                }],
            };
            read
        };
        let mut alignments: Vec<Alignment> = (0..150).map(|_| methylated(1, 2, 200)).collect();
        alignments.extend((0..30).map(|_| methylated(2, 2, 10)));
        alignments.push(methylated(1, 5, 200));
        let options = Options {
            group: Grouping::Phase,
            ..Options::default()
        };
        let loaded = piled(region(0, 1_000), alignments, options);
        let Content::Reads(pile) = &loaded.content else {
            panic!("expected reads");
        };
        assert!(pile.reads.len() < 181, "{}", pile.reads.len());
        let site = |modified, total| Site {
            position: 12,
            modified,
            total,
        };
        assert_eq!(pile.methylation.sites("5mC", (0, 1)), [site(150, 150)]);
        assert_eq!(pile.methylation.sites("5mC", (0, 2)), [site(0, 30)]);
    }

    #[test]
    fn untagged_junctions_take_the_strand_of_their_motif() {
        use genie_core::Strand;
        let wide = region(0, 200);
        let mut reference = vec![b'A'; 200];
        for (at, text) in [(20, b"GT"), (68, b"AG"), (100, b"GT"), (148, b"AG")] {
            reference[at..at + 2].copy_from_slice(text);
        }
        let spliced = |start| {
            alignment(
                start,
                vec![(Op::Match, 10), (Op::Skip, 50), (Op::Match, 10)],
            )
        };
        let mut tagged = spliced(90);
        tagged.tags.xs = Some(Strand::Reverse);
        let mut gather = Gather::new(wide, 0, Options::default());
        gather.add(spliced(10));
        gather.add(tagged);
        let loaded = Loaded::reads(gather, reference, 0);
        let Content::Reads(pile) = &loaded.content else {
            panic!("expected reads");
        };
        let strands: Vec<Strand> = pile
            .junctions
            .iter()
            .map(|junction| junction.strand)
            .collect();
        assert_eq!(strands, [Strand::Forward, Strand::Reverse]);
    }

    #[test]
    fn wide_regions_keep_fewer_reads_of_each_window() {
        let kept = |length| super::kept_reads(region(0, length));
        assert_eq!([kept(1), kept(90_000), kept(200_000)], [100, 100, 100]);
        assert_eq!([kept(1_500_000), kept(100_000_000)], [13, 1]);
    }

    #[test]
    fn piles_keep_the_windows_where_down_sampling_left_reads_out() {
        let mut gather = Gather::new(region(0, 1_000), 0, Options::default());
        gather.sampler = genie_core::pileup::Sampler::new(super::WINDOW, 1);
        for start in [10, 20, 30, 60] {
            gather.add(alignment(start, vec![(Op::Match, 10)]));
        }
        let loaded = Loaded::reads(gather, vec![b'A'; 1_000], 0);
        let Content::Reads(pile) = &loaded.content else {
            panic!("expected reads");
        };
        assert_eq!(pile.reads.len(), 2);
        assert_eq!(pile.left, [(region(0, 50), 2)]);
        assert!((pile.left_height() - genie_render::alignments::LEFT_HEIGHT).abs() < f32::EPSILON);
    }

    fn piled(region: Region, alignments: Vec<Alignment>, options: Options) -> Loaded {
        let mut gather = Gather::new(region, 0, options);
        for alignment in alignments {
            gather.add(alignment);
        }
        Loaded::reads(gather, vec![b'A'; region.end() as usize], 0)
    }

    #[test]
    fn loaded_reads_mark_unusual_pairs() {
        let pair = |start: u64, contig: usize, mate: u64, insert: i64| Alignment {
            flags: PAIRED | PROPER | MATE_REVERSE,
            mate: Some(Mate {
                contig,
                start: mate,
                insert,
            }),
            ..alignment(start, vec![(Op::Match, 10)])
        };
        let mut alignments: Vec<Alignment> = (0..150)
            .map(|index| pair(index, 0, index + 300, 300 + index.cast_signed() % 50))
            .collect();
        alignments.push(Alignment {
            flags: PAIRED | MATE_REVERSE,
            ..pair(160, 0, 9_000, 8_850)
        });
        alignments.push(pair(170, 1, 500, 0));
        let options = Options {
            downsample: false,
            ..Options::default()
        };
        let loaded = piled(region(0, 1_000), alignments, options);
        let Content::Reads(pile) = &loaded.content else {
            panic!("expected reads");
        };
        let classes: Vec<Pairing> = pile.reads[150..].iter().map(|read| read.pairing).collect();
        assert_eq!(classes, [Pairing::Large, Pairing::Elsewhere]);
        assert_eq!(pile.reads[0].pairing, Pairing::Normal);
    }

    #[test]
    fn changes_move_tracks_inside_the_list() {
        let mut tracks = three();
        change(&mut tracks, 0, Change::Up);
        assert_eq!(ids(&tracks), [0, 1, 2]);
        change(&mut tracks, 0, Change::Down);
        assert_eq!(ids(&tracks), [1, 0, 2]);
        change(&mut tracks, 2, Change::Up);
        assert_eq!(ids(&tracks), [1, 2, 0]);
        change(&mut tracks, 0, Change::Down);
        assert_eq!(ids(&tracks), [1, 2, 0]);
    }

    #[test]
    fn changes_remove_tracks() {
        let mut tracks = three();
        change(&mut tracks, 1, Change::Remove);
        change(&mut tracks, 9, Change::Remove);
        assert_eq!(ids(&tracks), [0, 2]);
    }

    /// The filter of a track with these rules, and with no trios and no review marks.
    fn keeping(rules: &[Rule]) -> Keep {
        Keep {
            rules: rules.to_vec(),
            ..Keep::default()
        }
    }

    fn fixture(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../genie-formats/tests/data")
            .join(name)
    }

    fn no_reference(_: Region) -> Result<Vec<u8>, String> {
        Err("There is no reference.".to_owned())
    }

    #[test]
    fn opens_loads_and_names_tracks_made_by_htslib() {
        let source = open(fixture("genes.gff3.gz")).unwrap();
        assert!(matches!(
            source.format,
            Format::Features(FeatureFile::Indexed {
                kind: Kind::Gff,
                ..
            })
        ));
        let window = region(50_000, 51_000);
        let loaded = load(
            &source,
            "chr1",
            window,
            Options::default(),
            1,
            true,
            no_reference,
        )
        .unwrap();
        assert_eq!(loaded.region, region(50_000, 57_400));
        let Content::Features(annotation) = &loaded.content else {
            panic!("expected features");
        };
        assert!(
            annotation
                .features
                .iter()
                .any(|feature| feature.name() == "GENE1003")
        );
        let names = names(&source, &assembly(), None).unwrap();
        let gene = names.find("gene1003").unwrap();
        assert_eq!((gene.contig, gene.span), (0, region(50_366, 57_400)));
    }

    #[test]
    fn a_label_field_names_big_gene_pred_features() {
        let location = Location::File(fixture("genes.pred.bb"));
        let names = |label: Option<&str>| -> Vec<String> {
            let source = Source {
                location: location.clone(),
                name: "genes.pred.bb".to_owned(),
                data: None,
                format: open_bbi(&location, "genes.pred.bb", label).unwrap(),
            };
            let window = region(0, 10_000);
            let options = Options::default();
            let loaded = load(&source, "chr1", window, options, 1, true, no_reference).unwrap();
            let Content::Features(annotation) = &loaded.content else {
                panic!("expected features");
            };
            let features = annotation.features.iter();
            features.map(|feature| feature.name().to_owned()).collect()
        };
        assert_eq!(names(None), ["GENEA", "GENEB", "GENEC"]);
        assert_eq!(names(Some("geneName")), ["ENSG01", "ENSG02", "ENSG03"]);
    }

    /// A plain VCF file, then the same file with bgzip and a tabix index. The B-allele
    /// frequencies of a sample load with the variants or with their density.
    #[test]
    fn variant_tracks_load_the_b_allele_frequency_of_a_sample() {
        let scratch = Scratch::new("fractions");
        let text = "##fileformat=VCFv4.2\n\
                    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA1\tNA2\n\
                    chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT:AD\t0/1:12,10\t0/0:30,0\n\
                    chr1\t200\t.\tC\tT\t.\tPASS\t.\tGT:AD\t1/1:0,25\t0/1:4,4\n";
        let picked = |sample| Options {
            baf: Some(sample),
            ..Options::default()
        };
        let places = |loaded: &Loaded| -> Vec<(u64, f32)> {
            let found = loaded.fractions.as_deref().unwrap().iter();
            found.map(|site| (site.position, site.value)).collect()
        };
        let plain = open(scratch.file("calls.vcf", text)).unwrap();
        let near = region(0, 1_000);
        let loaded = load(&plain, "chr1", near, picked(1), 1, true, no_reference).unwrap();
        assert_eq!(places(&loaded), [(99, 0.0)]);
        assert_eq!(loaded.options.baf, Some(1));
        let mut writer = genie_formats::bgzf::Writer::new(Vec::new());
        std::io::Write::write_all(&mut writer, text.as_bytes()).unwrap();
        let data = writer.finish().unwrap();
        let index = tabix::build(std::io::Cursor::new(&data), tabix::Layout::VCF, false).unwrap();
        let path = scratch.file("calls.vcf.gz", &data);
        scratch.file("calls.vcf.gz.tbi", &index);
        let indexed = open(path).unwrap();
        let wide = load(&indexed, "chr1", near, picked(0), 1, false, no_reference).unwrap();
        assert!(matches!(wide.content, Content::Signal(_)));
        let found = places(&wide);
        assert_eq!((found[0].0, found[1]), (99, (199, 1.0)));
        assert!((found[0].1 - 10.0 / 22.0).abs() < 1e-6);
        let Format::Variants(file) = &indexed.format else {
            panic!("expected variants");
        };
        let over = file.fractions_within(indexed.data(), ("chr1", near), 0, 0);
        assert_eq!(over, Ok(None));
        let off = load(
            &indexed,
            "chr1",
            near,
            Options::default(),
            1,
            true,
            no_reference,
        );
        assert_eq!(off.unwrap().fractions, None);
    }

    #[test]
    fn opens_bgzip_vcf_with_a_tbi_or_a_csi() {
        for suffix in ["tbi", "csi"] {
            let scratch = Scratch::new(&format!("vcf-{suffix}"));
            let data = std::fs::read(fixture("variants.vcf.gz")).unwrap();
            let path = scratch.file("calls.vcf.gz", data);
            let index = std::fs::read(fixture(&format!("variants.vcf.gz.{suffix}"))).unwrap();
            scratch.file(&format!("calls.vcf.gz.{suffix}"), index);
            let source = open(path).unwrap();
            assert_eq!(source.samples(), ["S1", "S2", "S3"]);
            assert_eq!(source.detail(), 1_000_000);
            let window = region(1_000, 60_000);
            let loaded = load(
                &source,
                "chr1",
                window,
                Options::default(),
                1,
                true,
                no_reference,
            )
            .unwrap();
            let Content::Variants(calls) = &loaded.content else {
                panic!("expected variants");
            };
            assert!(calls.variants.len() > 10, "{}", calls.variants.len());
            assert_eq!(loaded.count(), 3);
            let names = names(&source, &assembly(), None).unwrap();
            assert!(names.find("rs1001").is_some() || names.find("rs1002").is_some());
        }
    }

    fn wide(source: &Source, window: Region, step: u64, length: u64) -> Loaded {
        let scope = Scope {
            step,
            detail: false,
            length,
            ..Scope::default()
        };
        load_kept(
            source,
            "chr1",
            window,
            Options::default(),
            scope,
            no_reference,
        )
        .unwrap()
    }

    /// The records that densities per Mb stand for.
    fn records(summaries: &[genie_core::signal::Summary]) -> f64 {
        summaries
            .iter()
            .map(|summary| f64::from(summary.max) * summary.span.len() as f64 / 1e6)
            .sum()
    }

    #[test]
    fn vcf_files_show_a_density_when_the_view_is_wide() {
        for suffix in ["tbi", "csi"] {
            let scratch = Scratch::new(&format!("vcf-density-{suffix}"));
            let data = std::fs::read(fixture("variants.vcf.gz")).unwrap();
            let path = scratch.file("calls.vcf.gz", data);
            let index = std::fs::read(fixture(&format!("variants.vcf.gz.{suffix}"))).unwrap();
            scratch.file(&format!("calls.vcf.gz.{suffix}"), index);
            let source = open(path).unwrap();
            assert_eq!(source.span(), u64::MAX);
            assert_eq!(source.detail(), 1_000_000);
            assert!(source.has_density());
            let loaded = wide(&source, region(0, 2_000_000), 16_384, 3_000_000);
            let summaries = signal(&loaded);
            let total = records(summaries);
            assert!((total - 700.0).abs() < 1.0, "{suffix} {total}");
            let far: Vec<_> = summaries
                .iter()
                .filter(|summary| summary.span.start() >= 1_100_000)
                .copied()
                .collect();
            assert!(records(&far) < 1.0, "{suffix} {}", records(&far));
        }
        let scratch = Scratch::new("plain-vcf-density");
        let text = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                    chr1\t20\t.\tA\tG\t.\tPASS\t.\n\
                    chr1\t30\t.\tA\tG\t.\tPASS\t.\n\
                    chr1\t2000001\t.\tA\tG\t.\tPASS\t.\n";
        let source = open(scratch.file("calls.vcf", text)).unwrap();
        assert_eq!(source.span(), u64::MAX);
        let loaded = wide(&source, region(0, 4_000_000), 1_000_000, 4_000_000);
        let densities: Vec<f32> = signal(&loaded).iter().map(|summary| summary.max).collect();
        assert_eq!(densities, [2.0, 0.0, 1.0, 0.0]);
    }

    #[test]
    fn feature_files_show_a_density_when_the_view_is_wide() {
        let source = open(fixture("genes.bed.gz")).unwrap();
        assert_eq!((source.span(), source.detail()), (u64::MAX, 10_000_000));
        let window = region(0, 3_000_000);
        let close = load(
            &source,
            "chr1",
            window,
            Options::default(),
            1,
            true,
            no_reference,
        );
        let Content::Features(annotation) = &close.unwrap().content else {
            panic!("expected features");
        };
        let count = annotation.features.len() as f64;
        let total = records(signal(&wide(&source, window, 65_536, 3_000_000)));
        assert!(
            count > 10.0 && (total - count).abs() < 1.0,
            "{count} {total}"
        );
        let scratch = Scratch::new("plain-bed-density");
        let text = "chr1\t10\t20\ta\nchr1\t1500000\t1500100\tb\nchr1\t1600000\t1600100\tc\n";
        let source = open(scratch.file("marks.bed", text)).unwrap();
        let loaded = wide(&source, region(0, 2_000_000), 1_000_000, 2_000_000);
        let densities: Vec<f32> = signal(&loaded).iter().map(|summary| summary.max).collect();
        assert_eq!(densities, [1.0, 2.0]);
    }

    #[test]
    fn opens_small_plain_vcf_files() {
        let scratch = Scratch::new("plain-vcf");
        let text = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\n\
                    chr1\t20\trs9\tA\tG\t.\tPASS\t.\tGT\t0/1\n";
        let source = open(scratch.file("calls.vcf", text)).unwrap();
        assert!(matches!(
            source.format,
            Format::Variants(VariantFile::Table { .. })
        ));
        assert_eq!(source.contigs(), ["chr1"]);
        let window = region(0, 100);
        let loaded = load(
            &source,
            "chr1",
            window,
            Options::default(),
            1,
            true,
            no_reference,
        )
        .unwrap();
        assert_eq!(loaded.count(), 1);
        assert_eq!(
            names(&source, &assembly(), None)
                .unwrap()
                .find("rs9")
                .unwrap()
                .contig,
            0
        );
    }

    fn variant_ids(source: &Source, contig: &str) -> Vec<String> {
        let loaded = load(
            source,
            contig,
            region(0, 10_000),
            Options::default(),
            1,
            true,
            no_reference,
        )
        .unwrap();
        let Content::Variants(calls) = loaded.content else {
            panic!("expected variants");
        };
        calls
            .variants
            .into_iter()
            .map(|variant| variant.id)
            .collect()
    }

    const GWAS: &str = "chromosome\tbase_pair_location\teffect_allele\tother_allele\tbeta\t\
                        p_value\trsid\n\
                        1\t1000\tA\tG\t0.1\t5e-9\trs1\n1\t2000\tC\tT\t-0.02\t0.2\trs2\n\
                        2\t500\tG\tA\t0.3\t1e-4\trs3\n";

    fn associations(source: &Source, contig: &str) -> Vec<(u64, bool, Option<String>)> {
        let loaded = load(
            source,
            contig,
            region(0, 10_000),
            Options::default(),
            1,
            true,
            no_reference,
        )
        .unwrap();
        let Content::Associations(found) = loaded.content else {
            panic!("expected associations");
        };
        found
            .into_iter()
            .map(|found| {
                (
                    found.position,
                    found.value > 7.3,
                    found.row.map(String::from),
                )
            })
            .collect()
    }

    #[test]
    fn gwas_files_open_whole_or_with_their_index() {
        let scratch = Scratch::new("gwas");
        let plain = open(scratch.file("height.tsv", GWAS)).unwrap();
        assert!(plain.has_associations());
        assert_eq!(plain.contigs(), ["1", "2"]);
        let found = associations(&plain, "1");
        assert_eq!(found.len(), 2);
        assert_eq!((found[0].0, found[0].1), (999, true));
        let row = found[0].2.clone().unwrap();
        let association = genie_core::association::Association {
            position: 999,
            value: 8.3,
            row: Some(row.into()),
        };
        let labels: Vec<String> = super::association_fields(&plain, &association)
            .into_iter()
            .map(|field| field.label)
            .collect();
        assert_eq!(
            labels,
            ["effect_allele", "other_allele", "beta", "p_value", "rsid"]
        );
        let mut writer = genie_formats::bgzf::Writer::new(Vec::new());
        std::io::Write::write_all(&mut writer, GWAS.as_bytes()).unwrap();
        let data = writer.finish().unwrap();
        let layout = tabix::Layout::generic([1, 2, 2]).skipping(1);
        let index = tabix::build(std::io::Cursor::new(&data), layout, false).unwrap();
        let path = scratch.file("height.tsv.gz", &data);
        scratch.file("height.tsv.gz.tbi", &index);
        let indexed = open(path).unwrap();
        assert!(matches!(
            indexed.format,
            Format::Gwas(super::GwasFile::Indexed { .. })
        ));
        assert_eq!(associations(&indexed, "2").len(), 1);
        assert!(super::is_track(
            &PathBuf::from("/data/run.glm.linear").into()
        ));
    }

    /// PLINK writes X as 23, its regions that Y shares as 25, and MT as 26. An assembly with a
    /// chromosome 23 has the rows of 23 there.
    #[test]
    fn gwas_files_can_write_chromosomes_as_numbers() {
        let scratch = Scratch::new("gwas-numbers");
        let text = "#CHROM\tPOS\tID\tP\n1\t10\trs1\t0.5\n23\t700\trs2\t1e-9\n\
                    23\t900\trs3\t0.1\n25\t800\trs4\t0.2\n26\t30\trs5\t0.3\n";
        let source = open(scratch.file("run.glm.linear", text)).unwrap();
        let assembly = |names: &[&str]| {
            let contig = |name: &&str| Contig {
                name: (*name).to_owned(),
                length: 1_000,
            };
            Assembly::new(names.iter().map(contig).collect())
        };
        let names = |names: &[&str]| source.names_on(&assembly(names));
        let own = |name: &str| Some(name.to_owned());
        assert_eq!(
            names(&["chr1", "chrX", "chrY", "chrM"]),
            [own("1"), own("23\t25"), None, own("26")]
        );
        assert_eq!(
            names(&["chr23", "chr25", "chrX"]),
            [own("23"), own("25"), None]
        );
        let found = associations(&source, "23\t25");
        let places: Vec<u64> = found.iter().map(|found| found.0).collect();
        assert_eq!(places, [699, 799, 899]);
        // A chain moves the rows of X, which has another name in the file.
        let chain = "chain 1 chrX 1000 + 0 1000 chrX 2000 + 500 1500 1\n1000\n";
        let chains = genie_formats::chain::Chains::read(std::io::Cursor::new(chain));
        let chains = Arc::new(chains.unwrap());
        let location = Location::File(PathBuf::from("a.chain"));
        let lift = super::Lift::of(location, chains, &source);
        let region = Region::between(0, 2_000);
        let scope = super::Scope {
            step: 1,
            detail: true,
            length: 2_000,
            ..super::Scope::default()
        };
        let options = Options::default();
        let place = ("chrX", region);
        let moved = super::load_lifted(&source, &lift, place, options, scope).unwrap();
        let Content::Associations(moved) = moved.content else {
            panic!("expected associations");
        };
        let places: Vec<u64> = moved.iter().map(|found| found.position).collect();
        assert_eq!(places, [1_199, 1_299, 1_399]);
    }

    #[test]
    fn tabix_tables_show_a_column_or_their_rows() {
        let scratch = Scratch::new("tabix-table");
        let text = "#Chrom\tPos\tRef\tAlt\tRawScore\tPHRED\n\
                    1\t101\tT\tA\t0.7\t8.5\n1\t101\tT\tC\t0.8\t9.5\n1\t102\tA\tG\t0.6\t7.5\n";
        let mut writer = genie_formats::bgzf::Writer::new(Vec::new());
        std::io::Write::write_all(&mut writer, text.as_bytes()).unwrap();
        let data = writer.finish().unwrap();
        let layout = tabix::Layout::generic([1, 2, 2]);
        let index = tabix::build(std::io::Cursor::new(&data), layout, false).unwrap();
        let path = scratch.file("scores.tsv.gz", &data);
        scratch.file("scores.tsv.gz.tbi", &index);
        let source = open(path).unwrap();
        assert!(source.has_columns());
        assert_eq!(source.contigs(), ["1"]);
        let shown = |pick| {
            let options = Options {
                table: pick,
                ..Options::default()
            };
            load(
                &source,
                "1",
                region(0, 1_000),
                options,
                1,
                true,
                no_reference,
            )
            .unwrap()
            .content
        };
        let Content::Signal(scores) = shown(Pick::Auto) else {
            panic!("expected a signal");
        };
        let highest: Vec<f32> = scores.summaries.iter().map(|summary| summary.max).collect();
        assert_eq!(highest, [8.5, 9.5, 7.5]);
        let Content::Signal(raw) = shown(Pick::Column(4)) else {
            panic!("expected a signal");
        };
        assert!((raw.summaries[0].max - 0.7).abs() < f32::EPSILON);
        let Content::Features(rows) = shown(Pick::Rows) else {
            panic!("expected features");
        };
        assert_eq!(rows.features.len(), 3);
        assert_eq!(rows.features[0].name(), "T");
        let fields: Vec<(String, String)> = feature_fields(&source, &rows.features[1])
            .into_iter()
            .map(|field| (field.label, field.value))
            .collect();
        let wanted = [
            ("Ref", "T"),
            ("Alt", "C"),
            ("RawScore", "0.8"),
            ("PHRED", "9.5"),
        ];
        assert_eq!(
            fields,
            wanted.map(|(label, value)| (label.to_owned(), value.to_owned()))
        );
    }

    #[test]
    fn bcf_files_open_as_variant_tracks() {
        let source = open(fixture("calls.bcf")).unwrap();
        assert!(matches!(
            source.format,
            Format::Variants(VariantFile::Bcf { .. })
        ));
        assert_eq!(source.contigs(), ["chr1", "chr2"]);
        assert_eq!(source.samples(), ["A", "B"]);
        assert_eq!(variant_ids(&source, "chr1"), ["rs1", "", "sv1"]);
        assert_eq!(variant_ids(&source, "chr2"), ["rs4"]);
        let found = names(&source, &assembly(), None).unwrap();
        assert_eq!(found.find("rs4").unwrap().contig, 1);
        let scratch = Scratch::new("bcf-alone");
        let alone = scratch.file("alone.bcf", fs::read(fixture("calls.bcf")).unwrap());
        let whole = open(alone).unwrap();
        assert!(matches!(
            whole.format,
            Format::Variants(VariantFile::Table { .. })
        ));
        assert_eq!(variant_ids(&whole, "chr1"), ["rs1", "", "sv1"]);
    }

    fn contact_map(source: &Source, step: u64, contacts: Showing) -> Contacts {
        let options = Options {
            contacts,
            ..Options::default()
        };
        let loaded = load(
            source,
            "chr1",
            region(0, 3_000),
            options,
            step,
            true,
            no_reference,
        );
        let Content::Contacts(found) = loaded.unwrap().content else {
            panic!("expected contacts");
        };
        found
    }

    #[test]
    fn hic_files_open_as_contact_maps() {
        let source = open(fixture("contacts.hic")).unwrap();
        assert!(source.has_contacts());
        assert_eq!(source.contigs(), ["chr1", "chr2"]);
        let names = ["NONE".to_owned(), "KR".to_owned(), "SCALE".to_owned()];
        assert_eq!(source.normalizations(None), (&names[..], 2));
        assert_eq!(source.normalizations(Some(1)), (&names[..], 1));
        let best = contact_map(&source, 4, Showing::default());
        assert_eq!((best.map.bin, best.normalization.as_str()), (100, "KR"));
        assert_eq!(best.map.contacts.len(), 9);
        assert_eq!(best.map.value(0, 0), Some(1.0));
        let counts = Showing {
            normalization: Some(0),
            ratio: false,
        };
        assert_eq!(contact_map(&source, 4, counts).map.value(7, 10), Some(11.0));
        let ratios = contact_map(
            &source,
            4,
            Showing {
                ratio: true,
                ..counts
            },
        )
        .map;
        assert!(ratios.ratio);
        assert_eq!(
            (ratios.value(0, 0), ratios.value(7, 10)),
            (Some(0.25), Some(22.0))
        );
        let coarse = contact_map(&source, 64, Showing::default());
        assert_eq!(
            (coarse.map.bin, coarse.normalization.as_str()),
            (1_000, "SCALE")
        );
    }

    #[test]
    fn cooler_files_open_as_contact_maps() {
        let source = open(fixture("contacts.mcool")).unwrap();
        assert!(source.has_contacts());
        assert_eq!(source.contigs(), ["chr1", "chr2"]);
        let names = ["NONE".to_owned(), "weight".to_owned()];
        assert_eq!(source.normalizations(None), (&names[..], 1));
        let best = contact_map(&source, 4, Showing::default());
        assert_eq!(
            (best.map.bin, best.normalization.as_str()),
            (1_000, "weight")
        );
        assert_eq!(best.map.contacts.len(), 3);
        assert_eq!(best.map.value(0, 1), Some(10.0));
        assert_eq!(best.map.value(1, 1), Some(32.0));
        let counts = Showing {
            normalization: Some(0),
            ratio: false,
        };
        assert_eq!(contact_map(&source, 4, counts).map.value(0, 1), Some(5.0));
        let ratios = contact_map(
            &source,
            4,
            Showing {
                ratio: true,
                ..counts
            },
        )
        .map;
        // Of the 3 bins in view, bin 2 has no contact. The mean is 5 / 2 for the 2 pairs next to
        // each other, and 18 / 3 on the diagonal.
        assert_eq!(ratios.value(0, 1), Some(2.0));
        assert_eq!(ratios.value(0, 0), Some(10.0 / 6.0));
        assert_eq!(contact_map(&source, 100, Showing::default()).map.bin, 2_000);
    }

    #[test]
    fn variant_fields_list_the_annotations_for_the_filters() {
        let scratch = Scratch::new("annotated-vcf");
        let text = "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations \
                    from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|SIFT\">\n\
                    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                    chr1\t20\t.\tC\tT\t.\tPASS\tDP=5;CSQ=T|stop_gained|HIGH|GENEA|deleterious(0)\n\
                    chr1\t30\t.\tC\tT\t.\tPASS\tDP=6;CSQ=T|intron_variant|MODIFIER|GENEB|\n";
        let source = open(scratch.file("calls.vcf", text)).unwrap();
        let loaded = load(
            &source,
            "chr1",
            region(0, 100),
            Options::default(),
            1,
            true,
            no_reference,
        )
        .unwrap();
        let Content::Variants(calls) = &loaded.content else {
            panic!("expected variants");
        };
        let shown: Vec<(String, String)> = variant_fields(&source, &calls.variants[0], &[], None)
            .into_iter()
            .map(|field| (field.label, field.value))
            .collect();
        let pairs: Vec<(&str, &str)> = shown
            .iter()
            .map(|(label, value)| (label.as_str(), value.as_str()))
            .collect();
        assert_eq!(
            pairs,
            [
                ("Filter", "PASS"),
                ("Consequence", "stop_gained"),
                ("Impact", "HIGH"),
                ("Gene", "GENEA"),
                ("CSQ SIFT", "deleterious(0)"),
                ("DP", "5"),
            ]
        );
        let high = Rule {
            label: "Impact".to_owned(),
            test: Test::Keep("HIGH".to_owned()),
        };
        let kept: Vec<bool> = calls
            .variants
            .iter()
            .map(|variant| {
                genie_formats::fields::passes(
                    std::slice::from_ref(&high),
                    &variant_fields(&source, variant, &[], None),
                )
            })
            .collect();
        assert_eq!(kept, [true, false]);
    }

    /// A rule can read a field after the start of a long INFO. The next load then has the field,
    /// and the data of a load that began before the rule is old.
    #[test]
    fn filters_read_the_fields_far_into_a_long_info() {
        let scratch = Scratch::new("long-info");
        let long = "x".repeat(400);
        let text = format!(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             chr1\t20\t.\tC\tT\t.\tPASS\tNOTE={long};AF=0.5\n\
             chr1\t30\t.\tC\tT\t.\tPASS\tDP=6;NOTE={long};AF=0.1\n\
             chr1\t40\t.\tC\tT\t.\tPASS\tAF=0.4\n"
        );
        let reference = scratch.reference(&[("chr1", &"A".repeat(1_000))]);
        let source = Arc::new(open(scratch.file("calls.vcf", &text)).unwrap());
        let mut track = Track::new(1, source, &reference.assembly);
        let whole = region(0, 1_000);
        let load = |track: &Track| {
            let place = (&reference.assembly, 0);
            let job = Job::of(std::slice::from_ref(track), track, place, (1_000, 1)).unwrap();
            job.load(&reference, whole).map(Arc::new)
        };
        let count = |track: &Track| match &track.data(0).unwrap().content {
            Content::Variants(calls) => calls.variants.len(),
            _ => panic!("expected variants"),
        };
        track.slot.wanted = Some((0, whole));
        let first = load(&track);
        track.accept_at(0, 0, whole, first);
        assert_eq!(count(&track), 3);
        track.slot.wanted = Some((0, whole));
        let old = load(&track);

        track.filter.rules.push(Rule {
            label: "AF".to_owned(),
            test: Test::AtLeast(0.3),
        });
        track.refilter();
        track.forget_kept();
        assert!(track.slot.loaded.is_none());
        track.slot.wanted = Some((0, whole));
        track.accept_at(0, 0, whole, old);
        assert!(track.slot.loaded.is_none());
        let new = load(&track);
        track.accept_at(0, 0, whole, new);
        assert_eq!(count(&track), 2);
        assert_eq!(track.slot.wanted, None);

        // Variants with short texts need no new load.
        let text = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t20\t.\tC\tT\t.\t.\tAF=1\n";
        track.source = Arc::new(open(scratch.file("short.vcf", text)).unwrap());
        track.slot.wanted = Some((0, whole));
        let short = load(&track);
        track.accept_at(0, 0, whole, short);
        let turn = track.options.turn;
        track.forget_kept();
        assert!(track.slot.loaded.is_some());
        assert_eq!(track.options.turn, turn);
    }

    /// A review mark gives the fields Review and Review note first. A filter on them hides
    /// variants, and Next variant skips the variants that it hides.
    #[test]
    fn review_marks_give_fields_for_filters_and_jumps() {
        use genie_core::review::{Key, Review, Reviews, Verdict};
        let scratch = Scratch::new("reviewed-vcf");
        let text = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                    chr1\t20\trs20\tC\tT\t.\tPASS\tDP=5\n\
                    chr1\t30\t.\tC\tT\t.\tPASS\tDP=6\n\
                    chr1\t40\t.\tG\tA\t.\tPASS\tDP=7\n";
        let source = open(scratch.file("calls.vcf", text)).unwrap();
        let options = Options::default();
        let loaded = load(
            &source,
            "chr1",
            region(0, 100),
            options,
            1,
            true,
            no_reference,
        );
        let loaded = loaded.unwrap();
        let Content::Variants(calls) = &loaded.content else {
            panic!("expected variants");
        };
        let mut reviews = Reviews::default();
        let review = Review {
            verdict: Verdict::False,
            id: String::new(),
            note: "strand bias".to_owned(),
        };
        reviews.set(Key::of("chr1", &calls.variants[1]), Some(review));
        let marked = reviews.of("chr1", &calls.variants[1]);
        let fields: Vec<(String, String)> =
            variant_fields(&source, &calls.variants[1], &[], marked)
                .into_iter()
                .map(|field| (field.label, field.value))
                .collect();
        let review = |label: &str, value: &str| (label.to_owned(), value.to_owned());
        assert_eq!(
            fields[..2],
            [
                review("Review", "false"),
                review("Review note", "strand bias")
            ]
        );
        let plain = variant_fields(&source, &calls.variants[0], &[], None);
        assert!(plain.iter().all(|field| field.label != "Review"));
        let hide = Rule {
            label: "Review".to_owned(),
            test: Test::Hide("false".to_owned()),
        };
        let names = [Some("chr1".to_owned())];
        let assembly = Assembly::new(vec![genie_core::Contig {
            name: "chr1".to_owned(),
            length: 1_000,
        }]);
        let reviews = Arc::new(reviews);
        let next = |rules: &[Rule]| {
            let keep = Keep {
                reviews: Arc::clone(&reviews),
                ..keeping(rules)
            };
            neighbor(&source, &names, &assembly, 0, 19, true, &keep).unwrap()
        };
        assert_eq!(next(std::slice::from_ref(&hide)), Some((0, region(39, 40))));
        assert_eq!(next(&[]), Some((0, region(29, 30))));
    }

    fn signal(loaded: &Loaded) -> &[genie_core::signal::Summary] {
        let Content::Signal(signal) = &loaded.content else {
            panic!("expected signal");
        };
        &signal.summaries
    }

    #[test]
    fn genbank_files_open_as_tracks_of_their_features() {
        let scratch = Scratch::new("genbank-track");
        let text = "\
LOCUS       NC_1          40 bp    DNA     linear   VRL 01-JAN-2020
VERSION     NC_1.1
FEATURES             Location/Qualifiers
     gene            3..20
                     /gene=\"abc\"
     CDS             3..20
                     /gene=\"abc\"
                     /product=\"abc protein\"
     promoter        25..30
                     /label=P1
                     /ApEinfo_fwdcolor=#ff0000
ORIGIN
        1 acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt
//
";
        let path = scratch.file("virus.gbk", text);
        assert!(is_track(&Location::File(path.clone())));
        let source = open(path).unwrap();
        assert_eq!(source.contigs(), ["NC_1.1"]);
        assert!(source.has_colors());
        let no_reference = |_: Region| Err(String::new());
        let options = Options::default();
        let loaded = load(
            &source,
            "NC_1.1",
            region(0, 40),
            options,
            1,
            true,
            no_reference,
        )
        .unwrap();
        let Content::Features(annotation) = &loaded.content else {
            panic!("features");
        };
        let shown: Vec<&str> = annotation.features.iter().map(Feature::name).collect();
        assert_eq!(shown, ["abc", "P1"]);
        let fields: Vec<(String, String)> = feature_fields(&source, &annotation.features[0])
            .into_iter()
            .map(|field| (field.label, field.value))
            .collect();
        assert_eq!(
            fields,
            [
                ("type".to_owned(), "CDS".to_owned()),
                ("gene".to_owned(), "abc".to_owned()),
                ("product".to_owned(), "abc protein".to_owned()),
            ]
        );
        let assembly = Assembly::new(vec![Contig {
            name: "NC_1.1".to_owned(),
            length: 40,
        }]);
        let found = names(&source, &assembly, None).unwrap();
        assert_eq!(
            found.find("P1").map(|named| named.span),
            Some(region(24, 30))
        );
        let density = load(
            &source,
            "NC_1.1",
            region(0, 40),
            options,
            10,
            false,
            no_reference,
        );
        assert!(matches!(density.unwrap().content, Content::Signal(_)));
    }

    #[test]
    fn knows_signal_files_by_name() {
        for name in [
            "a.bw",
            "B.BigWig",
            "c.bedGraph",
            "d.bdg",
            "e.bedgraph.gz",
            "f.bdg.bgz",
        ] {
            assert!(is_track(&PathBuf::from(name).into()), "{name}");
        }
        assert!(!is_track(&PathBuf::from("g.wig").into()));
        assert!(is_track(&PathBuf::from("genes.gtf.gz").into()));
    }

    #[test]
    fn opens_bigwig_and_loads_the_zoom_level_for_the_step() {
        let source = open(fixture("signal.bw")).unwrap();
        assert!(source.has_signal());
        assert_eq!(source.span(), u64::MAX);
        assert!(source.contigs().contains(&"chrX".to_owned()));
        let fine = load(
            &source,
            "chr1",
            region(0, 5_000),
            Options::default(),
            1,
            true,
            no_reference,
        );
        assert_eq!(signal(&fine.unwrap()).len(), 9);
        let whole = region(0, 3_000_000);
        let coarse = load(
            &source,
            "chr1",
            whole,
            Options::default(),
            16_384,
            true,
            no_reference,
        );
        let count = signal(&coarse.unwrap()).len();
        assert!((1..1_000).contains(&count), "{count}");
        assert_eq!(names(&source, &assembly(), None).unwrap(), Names::default());
    }

    #[test]
    fn opens_bigbed_with_features_up_close_and_density_far_out() {
        let source = open(fixture("genes.bb")).unwrap();
        assert!(matches!(
            source.format,
            Format::Features(FeatureFile::BigBed { .. })
        ));
        assert!(source.has_colors() && !source.has_signal());
        assert_eq!(source.span(), u64::MAX);
        let near = region(0, 20_000);
        let close = load(
            &source,
            "chr1",
            near,
            Options::default(),
            1,
            true,
            no_reference,
        )
        .unwrap();
        let Content::Features(annotation) = &close.content else {
            panic!("expected features");
        };
        assert_eq!(annotation.features[0].name(), "chr1_001");
        assert_eq!(annotation.features[0].color(), Some([200, 40, 40]));
        let whole = region(0, 3_000_000);
        let far = load(
            &source,
            "chr1",
            whole,
            Options::default(),
            16_384,
            false,
            no_reference,
        );
        assert_ne!(signal(&far.unwrap()), []);
        assert_eq!(names(&source, &assembly(), None).unwrap(), Names::default());
        assert!(
            is_track(&PathBuf::from("peaks.bb").into())
                && is_track(&PathBuf::from("a.bigBed").into())
        );
    }

    fn three_contigs() -> Assembly {
        let contigs = ["chr1", "chr2", "chrX"].map(|name| Contig {
            name: name.to_owned(),
            length: 3_000_000,
        });
        Assembly::new(contigs.into())
    }

    fn scanned(
        source: &Source,
        names: &[Option<String>],
        contig: usize,
        position: u64,
        forward: bool,
    ) -> Option<(usize, Region)> {
        let order: Vec<usize> = if forward {
            (contig..3).collect()
        } else {
            (0..=contig).rev().collect()
        };
        order.into_iter().find_map(|index| {
            let name = names[index].as_deref()?;
            let all = kept(source, name, region(0, 3_000_000), &Keep::default()).unwrap();
            let after = all.into_iter().map(|item| item.span).filter(|span| {
                index != contig || (span.start() > position) == forward && span.start() != position
            });
            let key = |span: &Region| (span.start(), span.end());
            let best = if forward {
                after.min_by_key(key)
            } else {
                after.max_by_key(key)
            };
            best.map(|span| (index, span))
        })
    }

    /// The place of the next or the previous item from a position.
    pub(super) fn neighbor(
        source: &Source,
        names: &[Option<String>],
        assembly: &Assembly,
        contig: usize,
        position: u64,
        forward: bool,
        keep: &Keep,
    ) -> Result<Option<(usize, Region)>, String> {
        let from = Origin::Position(position);
        let found = super::neighbor(source, names, assembly, contig, &from, forward, keep)?;
        Ok(found.map(|(contig, item)| (contig, item.span)))
    }

    #[test]
    fn neighbors_match_a_scan_of_each_contig() {
        let assembly = three_contigs();
        for file in [
            "genes.bed.gz",
            "genes.gff3.gz",
            "genes.bb",
            "variants.vcf.gz",
        ] {
            let source = open(fixture(file)).unwrap();
            let names = contig_names(source.contigs(), &assembly);
            for contig in 0..3 {
                for position in [0, 1_000, 123_456, 1_500_000, 2_999_999] {
                    for forward in [true, false] {
                        let found = neighbor(
                            &source,
                            &names,
                            &assembly,
                            contig,
                            position,
                            forward,
                            &Keep::default(),
                        )
                        .unwrap();
                        let expected = scanned(&source, &names, contig, position, forward);
                        assert_eq!(found, expected, "{file} {contig} {position} {forward}");
                    }
                }
            }
        }
    }

    /// Steps from item to item give each one, also the items that start at the same base. A
    /// file such as `ClinVar` has more than one variant at many places.
    #[test]
    fn steps_from_an_item_give_the_items_with_the_same_start_too() {
        let scratch = Scratch::new("same-start");
        let calls = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                     chr1\t21\tfirst\tA\tT\t9\t.\t.\nchr1\t21\tsecond\tA\tC,G\t50\t.\t.\n\
                     chr1\t21\tthird\tAC\tA\t50\t.\t.\nchr1\t30\tlast\tC\tT\t50\t.\t.\n\
                     chr2\t21\tother\tA\tT\t50\t.\t.\n";
        let regions = "chr1\t20\t40\nchr1\t20\t30\nchr1\t20\t40\nchr1\t25\t26\nchr2\t20\t30\n";
        let quality = [Rule {
            label: "Quality".to_owned(),
            test: Test::AtLeast(20.0),
        }];
        let assembly = three_contigs();
        let walk = |file: PathBuf, rules: &[Rule], forward: bool| {
            let source = open(file).unwrap();
            let names = contig_names(source.contigs(), &assembly);
            let (mut contig, mut from) = if forward {
                (0, Origin::Position(0))
            } else {
                (2, Origin::Position(2_999_999))
            };
            let mut words = Vec::new();
            while let Some((next, item)) = super::neighbor(
                &source,
                &names,
                &assembly,
                contig,
                &from,
                forward,
                &keeping(rules),
            )
            .unwrap()
            {
                let (start, end) = (item.span.start(), item.span.end());
                let alleles = item.alleles.clone().unwrap_or_default();
                words.push(format!("{next} {start}-{end} {} {}", alleles.0, alleles.1));
                assert!(words.len() < 9, "{words:?}");
                (contig, from) = (next, Origin::Item(item));
            }
            words
        };
        let calls = scratch.file("calls.vcf", calls);
        let regions = scratch.file("regions.bed", regions);
        let variants = [
            "0 20-21 A C,G",
            "0 20-21 A T",
            "0 20-22 AC A",
            "0 29-30 C T",
            "1 20-21 A T",
        ];
        assert_eq!(walk(calls.clone(), &[], true), variants);
        let back: Vec<&str> = variants.into_iter().rev().collect();
        assert_eq!(walk(calls.clone(), &[], false), back);
        let kept = [
            "0 20-21 A C,G",
            "0 20-22 AC A",
            "0 29-30 C T",
            "1 20-21 A T",
        ];
        assert_eq!(walk(calls, &quality, true), kept);
        // Two lines with the same region are one region in the review.
        let places = ["0 20-30  ", "0 20-40  ", "0 25-26  ", "1 20-30  "];
        assert_eq!(walk(regions.clone(), &[], true), places);
        let back: Vec<&str> = places.into_iter().rev().collect();
        assert_eq!(walk(regions, &[], false), back);
    }

    #[test]
    fn neighbors_skip_features_that_the_filter_hides() {
        let scratch = Scratch::new("filtered-neighbors");
        let line = |contig: &str, start: u64, name: &str, mark: &str| {
            let end = start + 100;
            format!(
                "{contig}\t{start}\t{end}\t{name}\t0\t+\t{start}\t{end}\t0\t1\t100,\t0,\t{mark}\n"
            )
        };
        let text = [
            line("chr1", 100, "a", "keep"),
            line("chr1", 300, "b", "drop"),
            line("chr1", 500, "c", "keep"),
            line("chr2", 100, "d", "drop"),
            line("chr2", 300, "e", "keep"),
        ]
        .concat();
        let source = open(scratch.file("marked.bed", text)).unwrap();
        let assembly = three_contigs();
        let names = contig_names(source.contigs(), &assembly);
        let keep = [Rule {
            label: "Column 13".to_owned(),
            test: Test::Keep("keep".to_owned()),
        }];
        let next = |contig, position, forward, rules: &[Rule]| {
            neighbor(
                &source,
                &names,
                &assembly,
                contig,
                position,
                forward,
                &keeping(rules),
            )
            .unwrap()
        };
        assert_eq!(next(0, 150, true, &[]), Some((0, region(300, 400))));
        assert_eq!(next(0, 150, true, &keep), Some((0, region(500, 600))));
        assert_eq!(next(0, 550, true, &keep), Some((1, region(300, 400))));
        assert_eq!(next(1, 350, false, &keep), Some((1, region(300, 400))));
        assert_eq!(next(1, 150, false, &keep), Some((0, region(500, 600))));
        assert_eq!(next(1, 350, true, &keep), None);
    }

    #[test]
    fn zoomed_out_bigbed_density_shows_only_kept_features() {
        let source = open(fixture("ccres.bb")).unwrap();
        let Format::Features(file) = &source.format else {
            panic!("expected features");
        };
        let class = [Rule {
            label: "Class".to_owned(),
            test: Test::Keep("CTCF-only".to_owned()),
        }];
        let whole = region(0, 20_000);
        let density = |rules: &[Rule], budget| {
            let scope = Scope {
                step: 16,
                detail: false,
                rules,
                length: 20_000,
                ..Scope::default()
            };
            let loaded = file
                .load(source.data(), "chr1", whole, scope, budget)
                .unwrap();
            let Content::Signal(signal) = loaded.content else {
                panic!("expected a density");
            };
            signal
        };
        let kept = density(&class, 1 << 24);
        let covered: u64 = kept
            .summaries
            .iter()
            .map(|summary| summary.span.len())
            .sum();
        assert_eq!(covered, 400);
        assert!(
            kept.summaries
                .iter()
                .all(|summary| summary.span.start() >= 500 && summary.span.end() <= 900)
        );
        assert_eq!(
            kept.kept,
            Some(Kept {
                kept: vec![region(500, 900)],
                all: vec![region(100, 400), region(500, 900)],
            })
        );
        assert_eq!(density(&class, 1).kept, None);
        assert_eq!(density(&[], 1 << 24).kept, None);
    }

    #[test]
    fn hidden_names_fail_every_rule_check() {
        let scratch = Scratch::new("hidden-names");
        let text = [
            "chr1\t100\t200\tTP53\t0\t+\t100\t200\t0\t1\t100,\t0,\tdrop\n",
            "chr1\t300\t400\tBRCA1\t0\t+\t300\t400\t0\t1\t100,\t0,\tkeep\n",
        ]
        .concat();
        let source = open(scratch.file("named.bed", text)).unwrap();
        let keep = [Rule {
            label: "Column 13".to_owned(),
            test: Test::Keep("keep".to_owned()),
        }];
        assert!(hides(
            &source,
            "chr1",
            region(100, 200),
            "tp53",
            &keeping(&keep)
        ));
        assert!(!hides(
            &source,
            "chr1",
            region(300, 400),
            "BRCA1",
            &keeping(&keep)
        ));
        assert!(!hides(
            &source,
            "chr1",
            region(100, 200),
            "TP53",
            &Keep::default()
        ));
        assert!(!hides(
            &source,
            "chr1",
            region(500, 600),
            "EGFR",
            &keeping(&keep)
        ));
    }

    #[test]
    fn neighbors_start_after_the_position_and_cross_contigs() {
        let assembly = three_contigs();
        let genes = open(fixture("genes.bed.gz")).unwrap();
        let names = contig_names(genes.contigs(), &assembly);
        let next = |position, forward| {
            neighbor(
                &genes,
                &names,
                &assembly,
                0,
                position,
                forward,
                &Keep::default(),
            )
        };
        assert_eq!(next(0, true).unwrap(), Some((0, region(1_050, 3_208))));
        let after = next(1_050, true).unwrap().unwrap();
        assert_eq!((after.0, after.1.start()), (0, 1_415));
        assert_eq!(next(1_050, false).unwrap(), None);
        let calls = open(fixture("variants.vcf.gz")).unwrap();
        let names = contig_names(calls.contigs(), &assembly);
        let first = neighbor(&calls, &names, &assembly, 0, 0, true, &Keep::default()).unwrap();
        assert_eq!(first, Some((0, region(1_000, 1_001))));
        assert_eq!(
            neighbor(&calls, &names, &assembly, 2, 0, true, &Keep::default()).unwrap(),
            None
        );
        let last = neighbor(&calls, &names, &assembly, 2, 0, false, &Keep::default())
            .unwrap()
            .unwrap();
        assert_eq!(last.0, 1);
        let reads = open(fixture("reads.bam")).unwrap();
        let names = contig_names(reads.contigs(), &assembly);
        assert_eq!(
            neighbor(&reads, &names, &assembly, 0, 0, true, &Keep::default()).unwrap(),
            None
        );
    }

    #[test]
    fn hub_tracks_open_by_their_type_without_known_names() {
        let read = |name: &str| fs::read(fixture(name)).unwrap();
        let files = vec![
            ("/data/1".to_owned(), read("genes.bb")),
            ("/data/2".to_owned(), read("signal.bw")),
            ("/data/3".to_owned(), read("reads.bam")),
            ("/data/3i".to_owned(), read("reads.bam.bai")),
            ("/data/4".to_owned(), read("variants.vcf.gz")),
            ("/data/4i".to_owned(), read("variants.vcf.gz.tbi")),
            ("/data/5".to_owned(), read("cram30.cram")),
            ("/data/5i".to_owned(), read("cram30.cram.crai")),
        ];
        let server = crate::server::serve(files);
        let at = |path: &str| Location::parse(&server.url(path)).unwrap();
        let open = |path: &str, kind: &str, index: Option<&str>| {
            let typed = Typed::of(kind).unwrap();
            open_typed(at(path), typed, index.map(at).as_ref(), None)
        };
        assert!(open("/data/1", "bigGenePred", None).unwrap().is_bigbed());
        assert!(open("/data/2", "bigWig", None).unwrap().has_signal());
        assert!(
            open("/data/3", "bam", Some("/data/3i"))
                .unwrap()
                .has_reads()
        );
        let calls = open("/data/4", "vcfTabix", Some("/data/4i")).unwrap();
        assert!(calls.has_variants());
        let cram = open("/data/5", "cram", Some("/data/5i")).unwrap();
        assert!(matches!(
            &cram.format,
            Format::Reads(file) if matches!(file.index, Reads::Cram(..))
        ));
        assert_eq!(cram.location, at("/data/5"));
        let missing = open("/data/3", "bam", None).unwrap_err();
        assert!(missing.contains("There is no index 3.bai"), "{missing}");
        assert_eq!(Typed::of("hic"), Some(Typed::Hic));
        assert_eq!(Typed::of("longTabix"), None);
        assert_eq!(Typed::of("bigInteract"), Some(Typed::Big));
        assert_eq!(Typed::of("vcfPhasedTrio"), Some(Typed::Vcf));
    }

    #[test]
    fn remote_tracks_load_but_skip_name_scans() {
        let files = ["genes.bed.gz", "genes.bed.gz.tbi"]
            .map(|name| (format!("/{name}"), std::fs::read(fixture(name)).unwrap()))
            .to_vec();
        let server = crate::server::serve(files);
        let remote = open(Location::parse(&server.url("/genes.bed.gz")).unwrap()).unwrap();
        let local = open(fixture("genes.bed.gz")).unwrap();
        let assembly = three_contigs();
        assert_eq!(names(&remote, &assembly, None).unwrap(), Names::default());
        assert_ne!(names(&local, &assembly, None).unwrap(), Names::default());
        let window = region(0, 200_000);
        let load = |source: &Source| {
            let loaded = load(source, "chr1", window, Options::default(), 1, true, |_| {
                Err("There is no reference.".to_owned())
            })
            .unwrap();
            let Content::Features(annotation) = loaded.content else {
                panic!("expected features");
            };
            annotation.features
        };
        assert_ne!(load(&local).len(), 0);
        assert_eq!(load(&remote), load(&local));
    }

    fn links_of(loaded: &Loaded) -> Vec<String> {
        let Content::Links(found) = &loaded.content else {
            panic!("expected links");
        };
        found.iter().map(|link| link.name.clone()).collect()
    }

    #[test]
    fn interaction_files_open_as_link_tracks() {
        let scratch = Scratch::new("track-links");
        let big = open(fixture("interact.bb")).unwrap();
        assert!(big.has_links() && big.has_colors() && !big.can_jump());
        assert_eq!(big.contigs(), ["chr1", "chr2"]);
        let window = region(0, 1_000_000);
        let none = |_: Region| Err("There is no reference.".to_owned());
        let loaded = load(&big, "chr1", window, Options::default(), 1, true, none).unwrap();
        assert_eq!(links_of(&loaded), ["loopA", "loopB", "trans", ""]);
        let Content::Links(found) = &loaded.content else {
            panic!("expected links");
        };
        let labels: Vec<String> = link_fields(&big, &found[0])
            .into_iter()
            .map(|field| field.label)
            .collect();
        assert_eq!(labels[0], "Experiment name");
        let text = "#chr1\tx1\tx2\tchr2\ty1\ty2\tname\tscore\tstrand1\tstrand2\tcolor\tobserved\n\
            chr1\t1000\t2000\tchr1\t90000\t91000\tloop1\t5\t.\t.\t0,0,255\t30\n";
        let path = scratch.file("loops.bedpe", text);
        assert!(is_track(&Location::File(path.clone())));
        assert!(is_track(&Location::File(PathBuf::from(
            "/data/loops.bedpe.gz"
        ))));
        let table = open(path).unwrap();
        assert!(table.has_links());
        let loaded = load(
            &table,
            "chr1",
            region(40_000, 50_000),
            Options::default(),
            1,
            true,
            none,
        )
        .unwrap();
        assert_eq!(links_of(&loaded), ["loop1"]);
        let Content::Links(found) = &loaded.content else {
            panic!("expected links");
        };
        let fields: Vec<(String, String)> = link_fields(&table, &found[0])
            .into_iter()
            .map(|field| (field.label, field.value))
            .collect();
        assert_eq!(fields, [("observed".to_owned(), "30".to_owned())]);
    }

    fn junctions_of(loaded: &Loaded) -> &Splices {
        let Content::Junctions(found) = &loaded.content else {
            panic!("expected junctions");
        };
        found
    }

    #[test]
    fn junction_files_open_as_junction_tracks() {
        let scratch = Scratch::new("track-junctions");
        let none = |_: Region| Err("There is no reference.".to_owned());
        let star = "chr1\t1001\t2000\t1\t1\t1\t12\t3\t40\nchr1\t5001\t9000\t2\t2\t0\t4\t0\t25\n";
        let path = scratch.file("liver.SJ.out.tab", star);
        assert!(is_track(&Location::File(path.clone())));
        let source = open(path).unwrap();
        assert!(source.has_junctions() && !source.has_links() && !source.can_jump());
        assert_eq!(source.contigs(), ["chr1"]);
        let loaded = load(
            &source,
            "chr1",
            region(0, 3_000),
            Options::default(),
            1,
            true,
            none,
        )
        .unwrap();
        let found = junctions_of(&loaded);
        assert_eq!(found.junctions.len(), 1);
        assert_eq!(found.junctions[0].span, region(1_000, 2_000));
        assert_eq!(found.junctions[0].count, 12);
        assert_eq!(found.fields[0][0].label, "Unique reads");
        let bed = "track name=junctions description=\"TopHat junctions\"\n\
            chr2\t100\t400\tJUNC1\t7\t+\t100\t400\t0\t2\t50,50\t0,250\n";
        for name in ["sample_junctions.bed", "spliced.bed"] {
            let source = open(scratch.file(name, bed)).unwrap();
            assert!(source.has_junctions(), "{name}");
            let loaded = load(
                &source,
                "chr2",
                region(0, 1_000),
                Options::default(),
                1,
                true,
                none,
            )
            .unwrap();
            assert_eq!(junctions_of(&loaded).junctions[0].span, region(150, 350));
        }
        let genes = open(scratch.file("genes.bed", "chr2\t100\t400\tGENE1\n")).unwrap();
        assert!(!genes.has_junctions());
    }

    /// A view shows the junctions with the most reads when a file has many junctions in view.
    #[test]
    fn crowded_views_keep_the_junctions_with_the_most_reads() {
        use std::fmt::Write as _;
        let scratch = Scratch::new("track-junctions-many");
        let mut text = String::new();
        for at in 0..(junctions::MOST + 10) {
            let start = 1_000 + at as u64 * 10;
            let _ = writeln!(text, "chr1\t{start}\t{}\t1\t1\t0\t{at}\t0\t30", start + 500);
        }
        let source = open(scratch.file("many.SJ.out.tab", &text)).unwrap();
        let none = |_: Region| Err("There is no reference.".to_owned());
        let window = region(0, 1_000_000);
        let loaded = load(&source, "chr1", window, Options::default(), 1, true, none).unwrap();
        let found = junctions_of(&loaded);
        assert_eq!(found.junctions.len(), junctions::MOST);
        assert!(found.junctions.iter().all(|junction| junction.count >= 10));
        assert!(
            found
                .junctions
                .windows(2)
                .all(|pair| pair[0].span.start() <= pair[1].span.start())
        );
        assert_eq!(found.fields.len(), found.junctions.len());
    }

    #[test]
    fn segment_files_open_as_heatmap_tracks_of_their_samples() {
        let scratch = Scratch::new("track-segments");
        let text = "ID\tchrom\tloc.start\tloc.end\tnum.mark\tseg.mean\n\
            tumor1\tchr1\t1\t1000\t12\t0.85\n\
            tumor2\tchr1\t101\t2000\t8\t-1.2\n";
        let path = scratch.file("cohort.seg", text);
        for name in [
            "/data/cohort.seg",
            "/data/t.cns",
            "/data/t.cnr",
            "/data/x.seg.gz",
        ] {
            assert!(is_track(&Location::File(PathBuf::from(name))), "{name}");
        }
        let source = open(path).unwrap();
        assert!(source.has_segments() && !source.can_jump());
        assert_eq!(source.samples(), ["tumor1", "tumor2"]);
        assert_eq!(source.segment_column(), "seg.mean");
        let none = |_: Region| Err("There is no reference.".to_owned());
        let window = region(500, 600);
        let loaded = load(&source, "chr1", window, Options::default(), 1, true, none).unwrap();
        let Content::Segments(copies) = &loaded.content else {
            panic!("expected segments");
        };
        assert_eq!(copies.samples, 2);
        let values: Vec<f32> = copies
            .segments
            .iter()
            .map(|segment| segment.value)
            .collect();
        assert_eq!(values, [0.85, -1.2]);
        let mut track = Track::new(1, Arc::new(source), &assembly());
        track.slot.wanted = Some((0, window));
        track.accept_at(0, 0, window, Ok(Arc::new(loaded)));
        assert_eq!(track.mode_at(0, 0), Mode::Expanded);
    }

    /// Three species on 12 bases of chr1 from base 101, and a block of chr2.
    const MAF: &str = "##maf version=1 scoring=multiz\n\n\
        a score=10\n\
        s hg38.chr1    100 12 + 1000 ACGTACGTACGT\n\
        s panTro6.chr1 200 12 + 900  ACGTACGTACGT\n\
        s mm39.chr4    40  10 - 500  ACCTA--TACGT\n\
        e galGal6.chr2 5   9  + 700  I\n\n\
        a score=2\n\
        s hg38.chr2    30  4  + 800  ACGT\n\
        s mm39.chr4    60  4  - 500  ACGT\n";

    fn species_of(loaded: &Loaded) -> &Comparison {
        let Content::Species(found) = &loaded.content else {
            panic!("expected species");
        };
        found
    }

    fn lanes_of(loaded: &Loaded) -> Vec<&str> {
        let lanes = species_of(loaded).lanes.iter();
        lanes.map(|lane| lane.species.as_str()).collect()
    }

    #[test]
    fn maf_files_open_as_species_tracks() {
        let scratch = Scratch::new("track-species");
        for name in ["/data/chr7.maf", "/data/chr7.maf.gz", "/data/chr7.MAF"] {
            assert!(is_track(&Location::File(PathBuf::from(name))), "{name}");
        }
        let source = open(scratch.file("small.maf", MAF)).unwrap();
        assert!(source.has_species() && !source.can_jump() && !source.has_features());
        assert_eq!(source.contigs(), ["chr1", "chr2"]);
        assert_eq!(source.span(), u64::MAX);
        let window = region(90, 120);
        let options = Options::default();
        let loaded = load(&source, "chr1", window, options, 1, true, no_reference).unwrap();
        assert_eq!(lanes_of(&loaded), ["panTro6", "mm39", "galGal6"]);
        let found = species_of(&loaded);
        assert_eq!((found.region, found.cell(1, 105)), (window, b'-'));
        assert!(found.same(0, 102) && !found.same(1, 102));
        // Wide views count the bases of bins, and a closer view then needs new data.
        let wide = load(&source, "chr1", window, options, 4, true, no_reference).unwrap();
        assert_eq!(species_of(&wide).step, 4);
        let mut track = Track::new(1, Arc::new(source), &assembly());
        track.slot.wanted = Some((0, window));
        track.accept_at(0, 0, window, Ok(Arc::new(wide)));
        assert!(!track.needs_at(0, 0, window, 4));
        assert!(track.needs_at(0, 0, window, 1));

        let text = "Hugo_Symbol\tChromosome\nTP53\t17\n";
        let error = open(scratch.file("mutations.maf", text)).unwrap_err();
        assert!(error.contains("a table of mutations"), "{error}");
    }

    #[test]
    fn big_maf_files_open_as_species_tracks_also_from_track_hubs() {
        let source = open(fixture("species.bb")).unwrap();
        assert!(source.has_species() && !source.is_bigbed());
        assert_eq!(source.contigs(), ["chr1", "chr2"]);
        assert_eq!(source.span(), 200_000);
        let window = region(1_000, 1_100);
        let options = Options::default();
        let loaded = load(&source, "chr1", window, options, 1, true, no_reference).unwrap();
        assert_eq!(lanes_of(&loaded)[0], "panTro6");
        let typed = Typed::of("bigMaf").unwrap();
        let hub = open_typed(Location::File(fixture("species.bb")), typed, None, None).unwrap();
        assert!(hub.has_species());

        // A bigMaf file can also have an extension of its own.
        let bytes = fs::read(fixture("species.bb")).unwrap();
        let scratch = Scratch::new("track-big-maf");
        let named = scratch.file("species.bigMaf", &bytes);
        assert!(is_track(&named.clone().into()));
        assert!(open(named).unwrap().has_species());

        // Files on the web show smaller views, because their blocks have much data.
        let server = crate::server::serve(vec![("/species.bb".to_owned(), bytes)]);
        let remote = open(Location::parse(&server.url("/species.bb")).unwrap()).unwrap();
        assert_eq!(remote.span(), 30_000);
        let found = load(&remote, "chr1", window, options, 1, true, no_reference).unwrap();
        assert_eq!(species_of(&found), species_of(&loaded));
    }

    /// A track shows its well-known species in the order of the file. The rows stay when the view
    /// goes to a place where no block has one of them.
    #[test]
    fn species_tracks_keep_a_row_for_each_species_that_they_know() {
        let scratch = Scratch::new("track-species-rows");
        let source = Arc::new(open(scratch.file("small.maf", MAF)).unwrap());
        let mut track = Track::new(1, Arc::clone(&source), &assembly());
        assert_eq!(track.species.count(), 0);
        let mut labels = |contig: usize, name: &str| {
            let window = region(0, 200);
            let options = Options::default();
            let loaded = load(&source, name, window, options, 1, true, no_reference).unwrap();
            track.slot.wanted = Some((contig, window));
            track.accept_at(0, contig, window, Ok(Arc::new(loaded)));
            assert_eq!(track.mode_at(0, contig), Mode::Expanded);
            let data = track.data(contig).unwrap();
            let rows = track.species.rows(species_of(data)).into_iter();
            rows.map(|row| (row.label, row.lane)).collect::<Vec<_>>()
        };
        let row = |label: &str, lane: Option<usize>| (label.to_owned(), lane);
        assert_eq!(
            labels(0, "chr1"),
            [
                row("Chimp", Some(0)),
                row("Mouse", Some(1)),
                row("Chicken", Some(2))
            ]
        );
        assert_eq!(
            labels(1, "chr2"),
            [
                row("Chimp", None),
                row("Mouse", Some(0)),
                row("Chicken", None)
            ]
        );
    }

    #[test]
    fn bigbed_names_are_looked_up_in_the_index() {
        let source = Arc::new(open(fixture("genes.bb")).unwrap());
        assert!(source.has_lookup());
        let contigs = ["chr1", "chr2", "chrX"].map(|name| Contig {
            name: name.to_owned(),
            length: 3_000_000,
        });
        let assembly = Assembly::new(contigs.into());
        let sources = [(source, None)];
        let found = lookup(&sources, "chr2_450", &assembly).unwrap();
        assert_eq!((found.contig, found.span), (1, region(281_270, 283_541)));
        let upper = lookup(&sources, "CHR2_450", &assembly).unwrap();
        assert_eq!(upper, found);
        assert_eq!(lookup(&sources, "missing", &assembly), None);
    }

    #[test]
    fn bigbed_tracks_reload_when_the_view_crosses_ten_megabases() {
        let source = open(fixture("genes.bb")).unwrap();
        let mut track = Track::new(5, Arc::new(source), &assembly());
        track.contigs = vec![Some("chr1".to_owned()), None, None];
        let wide = region(0, 1_000_000);
        track.slot.wanted = Some((0, wide));
        let features = Loaded::features(wide, Vec::new());
        track.accept_at(0, 0, wide, Ok(Arc::new(features)));
        assert!(!track.needs_at(0, 0, region(100, 200), 1));
        assert!(!track.needs_at(0, 0, region(0, 900_000), 1));
        let mut far = Track::new(6, Arc::clone(&track.source), &assembly());
        far.contigs = track.contigs.clone();
        far.slot.wanted = Some((0, wide));
        far.accept_at(
            0,
            0,
            wide,
            Ok(Arc::new(Loaded::signal(wide, Vec::new(), 4))),
        );
        assert!(far.needs_at(0, 0, region(100, 200), 4));
    }

    #[test]
    fn opens_plain_and_indexed_bedgraph() {
        let scratch = Scratch::new("bedgraph");
        let text = "track type=bedGraph\nchr1\t0\t10\t1.5\nchr1\t10\t20\t2.5\n";
        let plain = open(scratch.file("coverage.bedGraph", text)).unwrap();
        assert!(matches!(
            plain.format,
            Format::Signal(SignalFile::BedGraphTable { .. })
        ));
        assert_eq!(plain.span(), u64::MAX);
        let window = region(0, 100);
        let raw = load(
            &plain,
            "chr1",
            window,
            Options::default(),
            1,
            true,
            no_reference,
        )
        .unwrap();
        assert_eq!(signal(&raw).len(), 2);
        let reduced = load(
            &plain,
            "chr1",
            window,
            Options::default(),
            16,
            true,
            no_reference,
        )
        .unwrap();
        let spans: Vec<Region> = signal(&reduced)
            .iter()
            .map(|summary| summary.span)
            .collect();
        assert_eq!(spans, [region(0, 16), region(16, 20)]);
        let data = std::fs::read(fixture("plain.bedGraph.gz")).unwrap();
        let path = scratch.file("coverage.bedGraph.gz", data);
        let index = std::fs::read(fixture("plain.bedGraph.gz.tbi")).unwrap();
        scratch.file("coverage.bedGraph.gz.tbi", index);
        let indexed = open(path).unwrap();
        assert!(matches!(
            indexed.format,
            Format::Signal(SignalFile::BedGraph { .. })
        ));
        assert_eq!(indexed.span(), 10_000_000);
        let window = region(0, 10_000);
        let loaded = load(
            &indexed,
            "chr2",
            window,
            Options::default(),
            1,
            true,
            no_reference,
        )
        .unwrap();
        assert_ne!(signal(&loaded), []);
    }

    #[test]
    fn signal_tracks_reload_when_the_step_gets_finer() {
        let source = Source {
            location: PathBuf::from("/data/coverage.bedGraph").into(),
            name: "coverage.bedGraph".to_owned(),
            data: None,
            format: Format::Signal(SignalFile::BedGraphTable {
                table: genie_formats::table::Table::new(Vec::new()),
            }),
        };
        let mut track = Track::new(3, Arc::new(source), &assembly());
        track.contigs = vec![Some("chr1".to_owned()), None, None];
        let wide = region(0, 1_000);
        track.slot.wanted = Some((0, wide));
        track.accept_at(
            0,
            0,
            wide,
            Ok(Arc::new(Loaded::signal(wide, Vec::new(), 16))),
        );
        let shown = region(100, 200);
        assert!(!track.needs_at(0, 0, shown, 16));
        assert!(!track.needs_at(0, 0, shown, 64));
        assert!(track.needs_at(0, 0, shown, 4));
    }

    #[test]
    fn vcf_files_ask_for_an_index() {
        let scratch = Scratch::new("vcf-no-index");
        let data = std::fs::read(fixture("variants.vcf.gz")).unwrap();
        let error = open(scratch.file("calls.vcf.gz", data)).unwrap_err();
        assert_eq!(
            error,
            "There is no index calls.vcf.gz.tbi. Index the file with tabix."
        );
    }

    #[test]
    fn opens_small_plain_feature_files() {
        let scratch = Scratch::new("plain");
        let text = "chr1\t10\t20\tgeneA\t0\t+\nchr2\t5\t9\tgeneB\t0\t-\n";
        let source = open(scratch.file("genes.bed", text)).unwrap();
        assert!(matches!(
            source.format,
            Format::Features(FeatureFile::Table {
                kind: Kind::Bed,
                ..
            })
        ));
        assert_eq!(source.contigs(), ["chr1", "chr2"]);
        let loaded = load(
            &source,
            "chr1",
            region(0, 100),
            Options::default(),
            1,
            true,
            no_reference,
        )
        .unwrap();
        assert_eq!(loaded.count(), 1);
        let names = names(&source, &assembly(), None).unwrap();
        assert_eq!(names.find("geneb").unwrap().contig, 1);
    }

    #[test]
    fn paf_files_show_alignments_with_the_place_on_the_query() {
        let scratch = Scratch::new("paf");
        let text = "contig_9\t9000\t100\t2100\t-\tchr1\t1000\t100\t900\t760\t800\t60\ttp:A:P\tcg:Z:200M100D500M\n";
        let source = open(scratch.file("asm.paf", text)).unwrap();
        assert!(matches!(
            source.format,
            Format::Features(FeatureFile::Table {
                kind: Kind::Paf,
                ..
            })
        ));
        let loaded = load(
            &source,
            "chr1",
            region(0, 1_000),
            Options::default(),
            1,
            true,
            no_reference,
        )
        .unwrap();
        let Content::Features(annotation) = &loaded.content else {
            panic!("no features");
        };
        let feature = &annotation.features[0];
        assert_eq!(feature.name(), "contig_9");
        assert_eq!(feature.blocks(), [region(100, 300), region(400, 900)]);
        let fields = feature_fields(&source, feature);
        assert_eq!(fields[0].value, "contig_9:101-2100");
        assert!(
            fields
                .iter()
                .any(|field| field.label == "Identity (%)" && field.value == "95.0")
        );
        let names = names(&source, &assembly(), None).unwrap();
        assert_eq!(names.find("contig_9").unwrap().contig, 0);
    }

    #[test]
    fn plain_feature_files_need_no_second_read_for_names() {
        let scratch = Scratch::new("plain-names");
        let gff = "chr1\t.\tgene\t11\t20\t.\t+\t.\tID=g1;Name=geneA\n";
        for (name, text) in [("genes.bed", "chr1\t10\t20\tgeneA\n"), ("genes.gff3", gff)] {
            let path = scratch.file(name, text);
            let source = open(path.clone()).unwrap();
            std::fs::remove_file(&path).unwrap();
            let names = names(&source, &assembly(), None).unwrap();
            assert_eq!(names.find("genea").unwrap().contig, 0, "{name}");
        }
    }

    #[test]
    fn large_plain_files_need_tabix() {
        assert_eq!(fits("genes.bed", 50 << 20), Ok(()));
        assert_eq!(
            fits("genes.bed", (50 << 20) + 1),
            Err(
                "The file genes.bed is larger than 50 MB. Compress it with bgzip, then index it with tabix."
                    .to_owned()
            )
        );
    }

    #[test]
    fn plain_files_report_bad_lines() {
        let scratch = Scratch::new("plain-bad");
        let error = open(scratch.file("genes.bed", "chr1\tx\t9\tbad\n")).unwrap_err();
        assert_eq!(
            error,
            "The file genes.bed is not valid. Line 1: a number is not valid."
        );
    }

    #[test]
    fn prepared_files_open_from_their_copy_and_their_index() {
        let scratch = Scratch::new("prepared-copy");
        let copy = scratch.file("copy.gff3.gz", fs::read(fixture("genes.gff3.gz")).unwrap());
        let index = scratch.file("copy.tbi", fs::read(fixture("genes.gff3.gz.tbi")).unwrap());
        let prepared = Prepared {
            data: Location::File(copy),
            index: Some(Location::File(index)),
        };
        let source = open_with(PathBuf::from("/data/genes.gff3"), Some(prepared)).unwrap();
        assert_eq!(source.location, PathBuf::from("/data/genes.gff3").into());
        assert_eq!(source.name, "genes.gff3");
        let window = region(50_000, 51_000);
        let loaded = load(
            &source,
            "chr1",
            window,
            Options::default(),
            1,
            true,
            no_reference,
        );
        let Content::Features(annotation) = &loaded.unwrap().content else {
            panic!("expected features");
        };
        assert!(
            annotation
                .features
                .iter()
                .any(|feature| feature.name() == "GENE1003")
        );
        let names = names(&source, &assembly(), None).unwrap();
        assert!(names.find("gene1003").is_some());
    }

    #[test]
    fn prepared_indexes_can_sit_away_from_the_reads() {
        let scratch = Scratch::new("prepared-index");
        let reads = scratch.file("reads.bam", fs::read(fixture("reads.bam")).unwrap());
        let index = scratch.file("cached.bai", fs::read(fixture("reads.bam.bai")).unwrap());
        assert!(open(reads.clone()).is_err());
        let prepared = Prepared {
            data: Location::File(reads.clone()),
            index: Some(Location::File(index)),
        };
        let source = open_with(reads, Some(prepared)).unwrap();
        let reference = |window: Region| Ok(vec![b'A'; window.len() as usize]);
        let window = region(5_000, 8_000);
        let loaded = load(
            &source,
            "chr1",
            window,
            Options::default(),
            1,
            true,
            reference,
        );
        let Content::Reads(pile) = &loaded.unwrap().content else {
            panic!("expected reads");
        };
        assert!(pile.reads.len() >= 10, "{}", pile.reads.len());
    }

    const METHYL: &str = "chr1\t100\t101\tm\t20\t+\t100\t101\t255,0,0\t20\t75.00\t15\t5\t0\t0\t0\t0\t0\n\
                          chr1\t101\t102\tm\t10\t-\t101\t102\t255,0,0\t10\t50.00\t5\t5\t0\t0\t0\t0\t0\n\
                          chr1\t100\t101\th\t20\t+\t100\t101\t255,0,0\t20\t10.00\t2\t18\t0\t0\t0\t0\t0\n";

    fn methyl_values(source: &Source, options: Options) -> Vec<(u64, f64)> {
        let loaded = load(
            source,
            "chr1",
            region(0, 1_000),
            options,
            1,
            true,
            no_reference,
        );
        let Content::Signal(signal) = &loaded.unwrap().content else {
            panic!("expected signal");
        };
        signal
            .summaries
            .iter()
            .map(|summary| (summary.span.start(), (summary.sum * 10.0).round() / 10.0))
            .collect()
    }

    /// Juicer and `HiCCUPS` write their loops to `.txt` files, so their header line identifies
    /// them.
    #[test]
    fn loop_lists_in_text_files_open_as_links() {
        let scratch = Scratch::new("loop-lists");
        let text = "chr1\tx1\tx2\tchr2\ty1\ty2\tcolor\to\n1\t10\t20\t1\t50\t60\t0,0,255\t5\n";
        let source = open(scratch.file("GM12878_looplist.txt", text)).unwrap();
        assert!(source.has_links());
        assert_eq!(source.contigs(), ["1"]);
        let other = open(scratch.file("notes.txt", "some words\n"));
        assert!(other.is_err());
    }

    #[test]
    fn bedmethyl_files_open_as_percent_signal() {
        let scratch = Scratch::new("bedmethyl");
        let source = open(scratch.file("calls.bedMethyl", METHYL)).unwrap();
        assert!(source.is_bedmethyl());
        assert_eq!(source.modifications(), ["5mC", "5hmC"]);
        assert_eq!(methyl_values(&source, Options::default()), [(100, 66.7)]);
        let separate = Options {
            methyl: Methyl {
                code: 0,
                separate: true,
            },
            ..Options::default()
        };
        assert_eq!(methyl_values(&source, separate), [(100, 75.0), (101, 50.0)]);
        let hydroxy = Options {
            methyl: Methyl {
                code: 1,
                separate: false,
            },
            ..Options::default()
        };
        assert_eq!(methyl_values(&source, hydroxy), [(100, 10.0)]);
        let track = Track::new(1, Arc::new(source), &assembly());
        assert_eq!(
            track.plot.range,
            Some(Scale {
                min: 0.0,
                max: 100.0
            })
        );
        let named_bed = open(scratch.file("calls.bed", METHYL)).unwrap();
        assert!(named_bed.is_bedmethyl());
        let plain_bed = open(scratch.file("genes.bed", "chr1\t10\t20\tgeneA\n")).unwrap();
        assert!(!plain_bed.is_bedmethyl());
        assert!(is_track(&PathBuf::from("/data/calls.bedMethyl.gz").into()));
    }

    #[test]
    fn bedmethyl_tracks_pick_the_modification_and_the_strands() {
        let scratch = Scratch::new("bedmethyl-change");
        let source = Arc::new(open(scratch.file("calls.bedMethyl", METHYL)).unwrap());
        let mut tracks = vec![Track::new(1, source.clone(), &assembly())];
        assert_eq!(tracks[0].modification_names(), ["5mC", "5hmC"]);
        assert_eq!(tracks[0].shown_modification().as_deref(), Some("5mC"));
        change(&mut tracks, 1, Change::Modification(1));
        assert_eq!(tracks[0].options.methyl.code, 1);
        assert_eq!(tracks[0].modification.as_deref(), Some("5hmC"));
        assert_eq!(tracks[0].shown_modification().as_deref(), Some("5hmC"));
        assert!(tracks[0].options.is_on(Toggle::Join));
        change(&mut tracks, 1, Change::Toggle(Toggle::Join));
        assert!(tracks[0].options.methyl.separate);
        assert!(!tracks[0].options.is_on(Toggle::Join));
        let options = tracks[0].options;
        let loaded = load(
            &source,
            "chr1",
            region(0, 1_000),
            options,
            1,
            true,
            no_reference,
        );
        assert_eq!(loaded.unwrap().options, options);
    }

    #[test]
    fn cram_tracks_load_the_same_reads_as_bam() {
        let reference =
            crate::reference::open(fixture("reference.fa.gz"), None, &mut |_| {}).unwrap();
        let cram = open(fixture("cram30.cram")).unwrap();
        let bam = open(fixture("cram.bam")).unwrap();
        assert_eq!(cram.contigs(), ["chr1", "chr2", "chrM"]);
        assert!(is_track(&PathBuf::from("a.cram").into()));
        for (contig, name, start, end) in [(0, "chr1", 10_000, 14_000), (1, "chr2", 0, 3_000)] {
            let window = region(start, end);
            let bases = |window: Region| reference.fetch(contig, window);
            let without_edits = |mut loaded: Loaded| {
                if let Content::Reads(pile) = &mut loaded.content {
                    for read in &mut pile.reads {
                        let tags = &mut read.alignment.tags.all;
                        tags.retain(|(name, _)| !matches!(name, b"NM" | b"MD"));
                        tags.sort();
                    }
                }
                loaded
            };
            let from_cram = load(&cram, name, window, Options::default(), 1, true, bases);
            let from_bam = load(&bam, name, window, Options::default(), 1, true, bases);
            let from_cram = without_edits(from_cram.unwrap());
            assert_eq!(from_cram, without_edits(from_bam.unwrap()), "{name}");
            let Content::Reads(pile) = &from_cram.content else {
                panic!("expected reads");
            };
            assert!(pile.count > 0, "{name}");
        }
    }

    #[test]
    fn cram_files_name_what_genie_cannot_read() {
        let scratch = Scratch::new("cram-errors");
        let bare = scratch.file("bare.cram", fs::read(fixture("cram30.cram")).unwrap());
        let error = open(bare).unwrap_err();
        assert_eq!(
            error,
            "There is no index bare.cram.crai. Index the file with samtools index."
        );
        let reference = |window: Region| Ok(vec![b'A'; window.len() as usize]);
        let cram = open(fixture("cram30.cram")).unwrap();
        let error = load(
            &cram,
            "chr1",
            region(10_000, 14_000),
            Options::default(),
            1,
            true,
            reference,
        )
        .unwrap_err();
        assert_eq!(
            error,
            "The reference is not the reference of the CRAM file here."
        );
        let newer = open(fixture("cram-codecs.cram")).unwrap();
        let error = load(
            &newer,
            "chr1",
            region(10_000, 14_000),
            Options::default(),
            1,
            true,
            reference,
        )
        .unwrap_err();
        assert_eq!(
            error,
            "The file uses CRAM 3.1 arithmetic, fqzcomp or name tokenizer compression, which genie does not read yet."
        );
    }

    #[test]
    fn opens_and_loads_reads_made_by_samtools() {
        let source = open(fixture("reads.bam")).unwrap();
        assert_eq!(source.contigs(), ["chr1", "chr2"]);
        let reference = |window: Region| Ok(vec![b'A'; window.len() as usize]);
        let window = region(5_000, 8_000);
        let loaded = load(
            &source,
            "chr1",
            window,
            Options::default(),
            1,
            true,
            reference,
        )
        .unwrap();
        let Content::Reads(pile) = &loaded.content else {
            panic!("expected reads");
        };
        assert!(pile.reads.len() >= 10, "{}", pile.reads.len());
        assert!(pile.coverage.depth(6_000) > 0);
        assert_eq!(pile.base(6_000), Some(b'A'));
        assert!(
            pile.reads
                .iter()
                .all(|read| !read.alignment.has(DUPLICATE | QC_FAIL | SECONDARY))
        );
    }

    /// A cut for the web viewer has the reads and the depth that the app loads. The contig of the
    /// reads is first in its header, with its name in the page.
    #[test]
    fn cuts_have_the_reads_and_the_depth_that_the_app_loads() {
        let source = open(fixture("reads.bam")).unwrap();
        let window = region(5_000, 8_000);
        let reference = |window: Region| Ok(vec![b'A'; window.len() as usize]);
        let options = Options::default();
        let loaded = load(&source, "chr1", window, options, 1, true, reference).unwrap();
        let Content::Reads(pile) = &loaded.content else {
            panic!("expected reads");
        };
        let place = ("chr1", "NC_1");
        let cut = super::cut(&source, place, (window, window), (options, &[]), reference);
        let cut = cut.unwrap();
        let found = genie_web::data::bam_reads(&cut.bam, "NC_1", window).unwrap();
        assert_eq!(found.names[0], "NC_1");
        let inside = |alignment: &&Alignment| alignment.span().overlaps(window);
        let loaded: Vec<&str> = pile
            .reads
            .iter()
            .map(|read| &read.alignment)
            .filter(inside)
            .map(|alignment| alignment.name.as_str())
            .collect();
        let shown: Vec<&str> = found
            .alignments
            .iter()
            .filter(inside)
            .map(|alignment| alignment.name.as_str())
            .collect();
        assert_eq!(shown, loaded);
        assert!(shown.len() >= 10, "{}", shown.len());
        // A read has its bases in the window, and N in place of the others.
        let own = &pile.reads[0].alignment;
        let small = region(own.start + 10, own.start + 20);
        let part = super::cut(&source, place, (small, small), (options, &[]), reference);
        let few = genie_web::data::bam_reads(&part.unwrap().bam, "NC_1", small).unwrap();
        let read = few.alignments.iter().find(|read| read.name == own.name);
        let read = read.unwrap();
        assert_eq!((&read.cigar, read.start), (&own.cigar, own.start));
        let known = |bases: &[u8]| bases.iter().filter(|base| **base != b'N').count();
        assert_eq!(known(&read.bases), 12);
        assert_eq!(
            (known(&own.bases), read.bases.len()),
            (own.bases.len(), own.bases.len())
        );
        let counts = genie_formats::counts::read(&cut.counts).unwrap();
        assert_eq!(counts.coverage, pile.coverage);
        assert_eq!(counts.left, []);
        let other = ("chrX", "chr1");
        let fault = super::cut(&source, other, (window, window), (options, &[]), reference);
        assert_eq!(fault.unwrap_err(), "The file has no contig chrX.");
    }

    /// A cut of a CRAM file has the reads, the depth and the header of the cut of the same reads
    /// in a BAM file. The CRAM file needs the bases of its reference.
    #[test]
    fn cram_cuts_have_the_reads_of_bam_cuts() {
        let reference =
            crate::reference::open(fixture("reference.fa.gz"), None, &mut |_| {}).unwrap();
        let cram = open(fixture("cram30.cram")).unwrap();
        let bam = open(fixture("cram.bam")).unwrap();
        for (contig, name, start, end) in [(0, "chr1", 10_000, 14_000), (1, "chr2", 0, 3_000)] {
            let window = region(start, end);
            let bases = |window: Region| reference.fetch(contig, window);
            let cut = |source: &Source| {
                let options = (Options::default(), &[][..]);
                let place = (name, name);
                let cut = super::cut(source, place, (window, window), options, bases).unwrap();
                let mut found = genie_web::data::bam_reads(&cut.bam, name, window).unwrap();
                for alignment in &mut found.alignments {
                    let tags = &mut alignment.tags.all;
                    tags.retain(|(tag, _)| !matches!(tag, b"NM" | b"MD"));
                    tags.sort();
                }
                (found.names, found.alignments, cut.counts)
            };
            let from_cram = cut(&cram);
            assert!(from_cram.1.len() >= 10, "{name} {}", from_cram.1.len());
            assert_eq!(from_cram, cut(&bam), "{name}");
        }
        let wrong = |window: Region| Ok(vec![b'A'; window.len() as usize]);
        let options = (Options::default(), &[][..]);
        let window = region(10_000, 14_000);
        let place = ("chr1", "chr1");
        let fault = super::cut(&cram, place, (window, window), options, wrong).unwrap_err();
        assert_eq!(
            fault,
            "The reference is not the reference of the CRAM file here."
        );
    }

    /// A cut keeps the reads that the app keeps of a load. That is up to 100 of the reads that
    /// start in each window of 50 bases, and fewer for a wide load. A track that does not
    /// down-sample keeps all of them. The counts have the windows where the cut left reads out.
    #[test]
    fn cuts_down_sample_the_reads_as_the_app_does() {
        use crate::scratch::{Scratch, read};
        let scratch = Scratch::new("cut-sample");
        let reads: Vec<Alignment> = (0..150)
            .map(|index| read(&format!("r{index}"), 1_010, 40, 0))
            .collect();
        let source = open(scratch.bam("deep.bam", ("chr1", 5_000), &reads)).unwrap();
        let view = region(1_000, 1_100);
        let reference = |window: Region| Ok(vec![b'A'; window.len() as usize]);
        let count = |loaded: Region, options: Options| {
            let place = ("chr1", "chr1");
            let cut = super::cut(&source, place, (view, loaded), (options, &[]), reference);
            let cut = cut.unwrap();
            let found = genie_web::data::bam_reads(&cut.bam, "chr1", view).unwrap();
            let counts = genie_formats::counts::read(&cut.counts).unwrap();
            assert_eq!(counts.coverage.depth(1_020), 150);
            (found.alignments.len(), counts.left)
        };
        let sampled = Options::default();
        let window = region(1_000, 1_050);
        assert_eq!(count(view, sampled), (100, vec![(window, 50)]));
        let all = Options {
            downsample: false,
            ..sampled
        };
        assert_eq!(count(view, all), (150, vec![]));
        // The app keeps 20 reads in each window of a load of 1 Mb.
        assert_eq!(
            count(region(0, 1_000_000), sampled),
            (20, vec![(window, 130)])
        );
    }

    /// The motif of a repeat comes from a TRGT catalog, a motif or sequence field, or a name of
    /// bases. Other names have none.
    #[test]
    fn repeats_find_their_motif() {
        use genie_formats::fields::Field;
        let field = |label: &str, value: &str| Field {
            label: label.to_owned(),
            value: value.to_owned(),
        };
        let motif = |name: &str| super::repeat_motif(name, &[]);
        assert_eq!(
            motif("ID=HTT;MOTIFS=CAG,CCG;STRUC=(CAG)nCAACAG(CCG)n").as_deref(),
            Some("CAG")
        );
        assert_eq!(motif("(CAG)n").as_deref(), Some("CAG"));
        assert_eq!(motif("(gaa)21.5").as_deref(), Some("GAA"));
        assert_eq!(motif("CAG").as_deref(), Some("CAG"));
        for none in ["HTT", "(CAG)x", "ID=X;MOTIFS=NNN", "", "trf"] {
            assert_eq!(motif(none), None, "{none}");
        }
        let simple = [field("period", "2"), field("sequence", "ca")];
        assert_eq!(super::repeat_motif("trf", &simple).as_deref(), Some("CA"));
        let key = super::RepeatKey::new(region(10, 22), "cag").unwrap();
        assert_eq!((key.span(), key.motif()), (region(10, 22), "CAG"));
        assert_eq!(super::RepeatKey::new(region(10, 10), "CAG"), None);
        assert_eq!(super::RepeatKey::new(region(10, 22), "CAX"), None);
    }

    /// The ratio of the depths of reads.bam and pairs.bam on chr1. A wide view takes the depths
    /// from the indexes, with the segments of the whole contig. A view of 1 Mb or less counts the
    /// reads in bins of 4 pixels, and 500 bases at least.
    #[test]
    fn depth_ratios_compare_two_read_files() {
        let assembly = assembly();
        let first = Arc::new(open(fixture("reads.bam")).unwrap());
        let second = Arc::new(open(fixture("pairs.bam")).unwrap());
        let key = "depth ratio 7".to_owned();
        let ratio = Arc::new(super::depth_ratio(&assembly, "reads.bam / pairs.bam", key));
        assert_eq!(ratio.name, "reads.bam / pairs.bam");
        assert!(ratio.has_ratio() && !first.has_ratio());
        assert_eq!(ratio.location, Location::Made("depth ratio 7".to_owned()));
        let mut tracks = vec![
            Track::new(1, first, &assembly),
            Track::new(2, second, &assembly),
            Track::new(3, Arc::clone(&ratio), &assembly),
        ];
        let whole = (&assembly, 0);
        assert!(super::Depths::of(&tracks, &tracks[2], whole, 10).is_none());
        tracks[2].options.depths = Some((1, 2));
        let load = |visible: Region, step: u64| {
            let depths = super::Depths::of(&tracks, &tracks[2], whole, visible.len());
            assert!(depths.is_some());
            let scope = Scope {
                step,
                detail: true,
                length: 1_000_000,
                depths: depths.as_ref(),
                ..Scope::default()
            };
            let bases = |window: Region| Ok(vec![b'A'; window.len() as usize]);
            let loaded =
                load_kept(&ratio, "chr1", visible, Options::default(), scope, bases).unwrap();
            let Content::Ratio(found) = loaded.content else {
                panic!("expected ratios");
            };
            found
        };
        let wide = load(region(0, 1_000_001), 1_024);
        assert!(!wide.reads);
        assert_eq!(wide.step, 1_024);
        let window = super::ratio::WINDOW;
        let spans: Vec<Region> = wide.bins.iter().map(|bin| bin.span).collect();
        assert_eq!(
            spans,
            [
                region(0, window),
                region(window, 2 * window),
                region(2 * window, 3 * window)
            ]
        );
        assert_eq!(wide.segments.len(), 1);
        let mean = wide.bins.iter().map(|bin| bin.ratio).sum::<f64>() / 3.0;
        assert_eq!(wide.segments[0].span, region(0, 3 * window));
        assert!((wide.segments[0].mean - mean).abs() < 1e-9);
        let narrow = load(region(2_000, 8_000), 1);
        assert!(narrow.reads);
        assert_ne!(narrow.bins, []);
        assert!(narrow.bins.iter().all(|bin| {
            bin.span.len() == 500
                && bin.span.start() >= 2_000
                && bin.span.end() <= 8_000
                && bin.ratio.is_finite()
        }));
        let scope = Scope {
            step: 1,
            detail: true,
            length: 1_000_000,
            ..Scope::default()
        };
        let bases = |window: Region| Ok(vec![b'A'; window.len() as usize]);
        let error = load_kept(
            &ratio,
            "chr1",
            region(0, 10),
            Options::default(),
            scope,
            bases,
        )
        .unwrap_err();
        assert_eq!(error, super::ratio::NOT_LINKED);
        change(&mut tracks, 2, Change::Remove);
        assert_eq!(tracks[1].options.depths, None);
    }

    /// The contigs of the BAM and CRAM files with the same reads.
    fn cram_assembly() -> Assembly {
        let contigs = [("chr1", 120_000), ("chr2", 50_003), ("chrM", 16_569)];
        let contig = |(name, length): (&str, u64)| Contig {
            name: name.to_owned(),
            length,
        };
        Assembly::new(contigs.into_iter().map(contig).collect())
    }

    /// The depth ratio of two read files in a view of a contig of `cram_assembly`.
    fn ratio_of(files: [PathBuf; 2], contig: usize, visible: Region, step: u64) -> super::Ratios {
        let assembly = cram_assembly();
        let [first, second] = files.map(|file| Arc::new(open(file).unwrap()));
        let key = "depth ratio 7".to_owned();
        let ratio = Arc::new(super::depth_ratio(&assembly, "a / b", key));
        let mut tracks = vec![
            Track::new(1, first, &assembly),
            Track::new(2, second, &assembly),
            Track::new(3, Arc::clone(&ratio), &assembly),
        ];
        tracks[2].options.depths = Some((1, 2));
        let depths = super::Depths::of(&tracks, &tracks[2], (&assembly, contig), visible.len());
        let scope = Scope {
            step,
            detail: true,
            length: assembly.contigs()[contig].length,
            depths: depths.as_ref(),
            ..Scope::default()
        };
        let name = &assembly.contigs()[contig].name;
        let options = Options::default();
        let loaded = load_kept(&ratio, name, visible, options, scope, no_reference).unwrap();
        let Content::Ratio(found) = loaded.content else {
            panic!("expected ratios");
        };
        found
    }

    /// The usual depth of a file comes from all main chromosomes. So a file with twice the depth
    /// on chr2 has a ratio of 1 on all of chr2, and of 0 on chr1.
    #[test]
    fn depth_ratios_show_the_gain_of_a_whole_chromosome() {
        let scratch = Scratch::new("ratio-gain");
        let reads = std::fs::read(fixture("cram30.cram")).unwrap();
        let window = super::ratio::WINDOW;
        let file = |name: &str, gain: u64| {
            let depths = [(0, 7, 1_000), (1, 3, 1_000 * gain), (2, 1, 1_000)];
            let lines = depths.iter().flat_map(|&(contig, windows, bytes)| {
                (0..windows).map(move |at| {
                    let start = at * window + 1;
                    format!("{contig}\t{start}\t{window}\t603\t432\t{bytes}\n")
                })
            });
            let index = genie_formats::gzip::compress(lines.collect::<String>().as_bytes());
            scratch.file(&format!("{name}.crai"), index);
            scratch.file(name, &reads)
        };
        let wide = region(0, 1_000_001);
        for (contig, bins, ratio) in [(0, 7, 0.0), (1, 3, 1.0), (2, 1, 0.0)] {
            let files = [file("gain.cram", 2), file("usual.cram", 1)];
            let found = ratio_of(files, contig, wide, 4_096);
            assert!(!found.reads);
            assert_eq!((found.bins.len(), found.segments.len()), (bins, 1));
            assert!(
                found
                    .bins
                    .iter()
                    .all(|bin| (bin.ratio - ratio).abs() < 1e-6)
            );
            assert!((found.segments[0].mean - ratio).abs() < 1e-6);
        }
    }

    /// The index of a BAM file gives the depth in reads, and the index of a CRAM file in bytes.
    /// The same reads in both files have the same depth when genie counts them.
    #[test]
    fn counted_reads_of_a_cram_file_have_the_unit_of_its_index() {
        let files = [fixture("cram.bam"), fixture("cram-noref.cram")];
        let found = ratio_of(files, 0, region(0, 120_000), 2_048);
        assert!(found.reads);
        let mean = |value: fn(&genie_core::depth::Bin) -> f64| {
            found.bins.iter().map(value).sum::<f64>() / found.bins.len() as f64
        };
        let depths = (mean(|bin| bin.first), mean(|bin| bin.second));
        let usual = 0.8..1.25;
        assert!(
            usual.contains(&depths.0) && usual.contains(&depths.1),
            "{depths:?}"
        );
    }

    /// The reads of pairs.bam (samples A and B) and a plain VCF with the samples X and B. The
    /// phased SNVs of B have the bases of a read without an HP tag on haplotype 2.
    #[test]
    fn reads_without_hp_tags_take_the_haplotype_of_the_phased_snvs_of_a_variant_track() {
        let scratch = Scratch::new("phased-reads");
        let reads = Arc::new(open(fixture("pairs.bam")).unwrap());
        assert_eq!(reads.read_samples(), ["A", "B"]);
        let window = region(2_000, 8_000);
        let load_with = |phased: &[genie_core::haplotag::Phased]| {
            let scope = Scope {
                step: 1,
                detail: true,
                length: 1_000_000,
                phased,
                ..Scope::default()
            };
            let options = Options {
                downsample: false,
                ..Options::default()
            };
            let bases = |window: Region| Ok(vec![b'A'; window.len() as usize]);
            let loaded = load_kept(&reads, "chr1", window, options, scope, bases).unwrap();
            let Content::Reads(pile) = loaded.content else {
                panic!("expected reads");
            };
            let found: Vec<Alignment> = pile.reads.into_iter().map(|read| read.alignment).collect();
            found
        };
        let plain = load_with(&[]);
        let picked = plain
            .iter()
            .find(|read| {
                read.tags.phase.is_none()
                    && read.start >= window.start()
                    && read
                        .cigar
                        .first()
                        .is_some_and(|&(op, size)| op == Op::Match && size >= 20)
            })
            .unwrap()
            .clone();
        let tagged = plain.iter().find(|read| read.tags.phase.is_some()).unwrap();
        let base = |offset: usize| picked.bases[offset].to_ascii_uppercase();
        let other = |base: u8| if base == b'A' { 'C' } else { 'A' };
        let line = |offset: usize| {
            let at = picked.start + offset as u64 + 1;
            let alt = char::from(base(offset));
            format!(
                "chr1\t{at}\t.\t{}\t{alt}\t.\tPASS\t.\tGT:PS\t0/0:.\t0|1:7\n",
                other(base(offset))
            )
        };
        let text = format!(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\tB\n{}{}",
            line(5),
            line(10)
        );
        let variants = Arc::new(open(scratch.file("phased.vcf", text.as_bytes())).unwrap());
        assert_eq!(super::phase_sample(&reads, &variants), 1);
        let mut tracks = vec![
            Track::new(1, Arc::clone(&reads), &assembly()),
            Track::new(2, variants, &assembly()),
        ];
        assert!(super::can_phase(&tracks[1]) && !super::can_phase(&tracks[0]));
        assert!(super::Phasing::of(&tracks, &tracks[0], 0).is_none());
        let phase = super::Phase {
            track: 2,
            sample: 1,
        };
        change(&mut tracks, 1, Change::Phase(Some(phase)));
        assert_eq!(tracks[0].options.phase, Some(phase));
        let phasing = super::Phasing::of(&tracks, &tracks[0], 0).unwrap();
        let sites = phasing.sites(window).unwrap();
        assert_eq!(sites.len(), 2);
        let phased = load_with(&sites);
        let same = |read: &&Alignment, other: &Alignment| {
            read.name == other.name && read.start == other.start && read.flags == other.flags
        };
        let found = phased.iter().find(|read| same(read, &picked)).unwrap();
        assert_eq!(
            (found.tags.phase, found.tags.phase_from_vcf),
            (Some(2), true)
        );
        let kept = phased.iter().find(|read| same(read, tagged)).unwrap();
        assert_eq!(
            (kept.tags.phase, kept.tags.phase_from_vcf),
            (tagged.tags.phase, false)
        );
        change(&mut tracks, 2, Change::Remove);
        assert_eq!(tracks[0].options.phase, None);
    }

    #[test]
    fn quick_filters_show_or_hide_kinds_of_reads_and_low_mapq() {
        let source = open(fixture("reads.bam")).unwrap();
        let reference = |window: Region| Ok(vec![b'A'; window.len() as usize]);
        let reads = |options: Options| {
            let loaded = load(
                &source,
                "chr1",
                region(0, 50_000),
                options,
                1,
                true,
                reference,
            )
            .unwrap();
            let Content::Reads(pile) = loaded.content else {
                panic!("expected reads");
            };
            pile.reads
        };
        let plain = Options {
            downsample: false,
            ..Options::default()
        };
        let count = |options: Options, flag: u16| {
            reads(options)
                .iter()
                .filter(|read| read.alignment.has(flag))
                .count()
        };
        assert_eq!(count(plain, SECONDARY), 0);
        assert_eq!(count(plain, QC_FAIL), 0);
        let shown = Options {
            kinds: Kinds {
                secondary: true,
                failed: true,
                ..Kinds::default()
            },
            ..plain
        };
        assert!(count(shown, SECONDARY) > 0);
        assert!(count(shown, QC_FAIL) > 0);
        let all = reads(plain).len();
        let floor = |mapq| {
            reads(Options { mapq, ..plain })
                .iter()
                .all(|read| read.alignment.mapq >= mapq)
        };
        assert!(floor(30));
        assert!(reads(Options { mapq: 255, ..plain }).len() < all);
        let without = Options {
            kinds: Kinds {
                supplementary: false,
                ..Kinds::default()
            },
            ..plain
        };
        let supplementary = genie_core::alignment::SUPPLEMENTARY;
        assert_eq!(count(without, supplementary), 0);
    }

    #[test]
    fn read_fields_hold_mapq_the_insert_and_the_tags_and_rules_filter_reads() {
        let mut read = alignment(100, vec![(Op::Match, 50)]);
        read.flags = PAIRED;
        read.mate = Some(Mate {
            contig: 0,
            start: 400,
            insert: -350,
        });
        read.tags.all = vec![(*b"NM", "2".to_owned()), (*b"CB", "AAAC-1".to_owned())];
        let fields: Vec<(String, String)> = super::read_fields(&read)
            .into_iter()
            .map(|field| (field.label, field.value))
            .collect();
        let expected = [
            ("MAPQ", "60"),
            ("Insert size", "350"),
            ("NM", "2"),
            ("CB", "AAAC-1"),
        ];
        let expected: Vec<(String, String)> = expected
            .iter()
            .map(|(label, value)| ((*label).to_owned(), (*value).to_owned()))
            .collect();
        assert_eq!(fields, expected);
        let source = open(fixture("reads.bam")).unwrap();
        let reference = |window: Region| Ok(vec![b'A'; window.len() as usize]);
        let count = |rules: &[Rule]| {
            let scope = Scope {
                step: 1,
                detail: true,
                rules,
                length: 8_000,
                ..Scope::default()
            };
            let loaded = super::load_kept(
                &source,
                "chr1",
                region(5_000, 8_000),
                Options::default(),
                scope,
                reference,
            )
            .unwrap();
            let Content::Reads(pile) = &loaded.content else {
                panic!("expected reads");
            };
            pile.reads.len()
        };
        let all = count(&[]);
        assert!(all >= 10, "{all}");
        let high = Rule {
            label: "MAPQ".to_owned(),
            test: Test::AtLeast(255.0),
        };
        assert_eq!(count(&[high]), 0);
        let low = Rule {
            label: "MAPQ".to_owned(),
            test: Test::AtMost(255.0),
        };
        assert_eq!(count(&[low]), all);
    }

    fn alignment(start: u64, cigar: Vec<(Op, u32)>) -> Alignment {
        let length = cigar
            .iter()
            .filter(|(op, _)| op.consumes_read())
            .map(|(_, length)| *length as usize)
            .sum();
        Alignment {
            name: format!("read{start}"),
            start,
            flags: 0,
            mapq: 60,
            cigar,
            bases: vec![b'A'; length],
            qualities: Vec::new(),
            mate: None,
            tags: genie_core::alignment::Tags::default(),
        }
    }

    #[test]
    fn toggles_flip_options_and_drop_the_request() {
        let mut tracks = three();
        tracks[1].slot.wanted = Some((0, region(0, 300)));
        change(&mut tracks, 1, Change::Toggle(Toggle::Duplicates));
        assert!(tracks[1].options.duplicates);
        assert_eq!(tracks[1].slot.wanted, None);
        change(&mut tracks, 1, Change::Toggle(Toggle::Duplicates));
        assert!(!tracks[1].options.duplicates);
    }

    #[test]
    fn data_for_other_options_is_reloaded_or_dropped() {
        let mut track = track();
        track.slot.wanted = Some((0, region(0, 300)));
        track.accept_at(0, 0, region(0, 300), Ok(loaded(region(0, 300), 1)));
        assert!(!track.needs_at(0, 0, region(100, 200), 1));
        track.options = track.options.toggled(Toggle::Clips);
        assert!(track.needs_at(0, 0, region(100, 200), 1));
        track.slot.wanted = Some((0, region(0, 300)));
        track.accept_at(0, 0, region(0, 300), Ok(loaded(region(0, 300), 2)));
        assert_eq!(track.data(0).unwrap().count(), 1);
        assert_eq!(track.slot.wanted, Some((0, region(0, 300))));
    }

    /// When a read track shows pairs, the two mates of a pair share a row. The pair takes the
    /// room from the start of one mate to the end of the other.
    #[test]
    fn pairs_put_the_two_mates_of_a_pair_on_one_row() {
        let mate = |name: &str, start| Alignment {
            name: name.to_owned(),
            flags: PAIRED,
            ..alignment(start, vec![(Op::Match, 10)])
        };
        let reads = vec![
            mate("A", 10),
            mate("B", 15),
            alignment(30, vec![(Op::Match, 10)]),
            mate("A", 50),
            mate("B", 70),
        ];
        let options = Options {
            mates: true,
            ..Options::default()
        };
        let Content::Reads(pile) = piled(region(0, 100), reads, options).content else {
            panic!("expected reads");
        };
        assert!(pile.mates);
        let rows_of = |rows: &[usize]| {
            let row = |name: &str, start: u64| {
                let place = pile
                    .reads
                    .iter()
                    .position(|read| read.alignment.name == name && read.alignment.start == start);
                rows[place.unwrap()]
            };
            (
                [row("A", 10), row("A", 50)],
                [row("B", 15), row("B", 70)],
                row("read30", 30),
            )
        };
        for rows in [pile.rows.clone(), pile.packed(region(0, 100)).0] {
            let ([a, a_mate], [b, b_mate], single) = rows_of(&rows);
            assert_eq!(a, a_mate);
            assert_eq!(b, b_mate);
            assert!(a != b && single != a && single != b, "{rows:?}");
        }
        assert!(
            Options::default()
                .toggled(Toggle::Mates)
                .is_on(Toggle::Mates)
        );
    }

    #[test]
    fn read_options_shape_the_pile() {
        let deep: Vec<Alignment> = (0..150)
            .map(|index| alignment(10 + index % 10, vec![(Op::SoftClip, 2), (Op::Match, 10)]))
            .collect();
        let pile = |options| {
            let loaded = piled(region(0, 100), deep.clone(), options);
            let Content::Reads(pile) = loaded.content else {
                panic!("expected reads");
            };
            pile
        };
        let fixed = pile(Options::default());
        assert_eq!(fixed.reads.len(), 100);
        assert_eq!(fixed.coverage.depth(19), 150);
        assert_eq!(fixed.reads[0].parts.clips.len(), 0);
        let open = pile(Options {
            clips: true,
            downsample: false,
            ..Options::default()
        });
        assert_eq!(open.reads.len(), 150);
        assert_eq!(open.reads[0].parts.clips.len(), 2);
    }

    #[test]
    fn duplicates_load_when_shown() {
        let source = open(fixture("reads.bam")).unwrap();
        let reference = |window: Region| Ok(vec![b'A'; window.len() as usize]);
        let options = Options {
            duplicates: true,
            ..Options::default()
        };
        let loaded = load(
            &source,
            "chr1",
            region(1_000, 41_000),
            options,
            1,
            true,
            reference,
        )
        .unwrap();
        let Content::Reads(pile) = &loaded.content else {
            panic!("expected reads");
        };
        assert!(pile.reads.iter().any(|read| read.alignment.has(DUPLICATE)));
    }

    #[test]
    fn packing_for_a_view_skips_reads_outside_it() {
        let alignments = [0, 50, 500, 510, 520]
            .map(|start| alignment(start, vec![(Op::Match, 100)]))
            .to_vec();
        let options = Options::default();
        let loaded = piled(region(0, 1_000), alignments, options);
        let Content::Reads(pile) = &loaded.content else {
            panic!("expected reads");
        };
        assert_eq!(pile.count, 3);
        let (rows, count, _) = pile.packed(region(0, 200));
        assert_eq!(count, 2);
        let mut shown: Vec<usize> = pile
            .reads
            .iter()
            .zip(&rows)
            .filter(|(read, _)| read.alignment.start < 200)
            .map(|(_, row)| *row)
            .collect();
        shown.sort_unstable();
        assert_eq!(shown, [0, 1]);
    }

    #[test]
    fn asks_for_a_bam_index_when_it_is_missing() {
        let scratch = Scratch::new("track-bam");
        let error = open(scratch.file("reads.bam", b"")).unwrap_err();
        assert_eq!(
            error,
            "There is no index reads.bam.bai. Index the file with samtools index."
        );
    }

    #[test]
    fn maps_track_contigs_to_reference_contigs() {
        let names = ["1".to_owned(), "MT".to_owned(), "chrUn".to_owned()];
        assert_eq!(
            contig_names(&names, &assembly()),
            [Some("1".to_owned()), None, Some("MT".to_owned())]
        );
    }

    #[test]
    fn needs_data_until_a_request_covers_the_view() {
        let mut track = track();
        assert!(track.needs_at(0, 0, region(100, 200), 1));
        assert!(!track.needs_at(0, 1, region(100, 200), 1));
        assert!(!track.needs_at(0, 0, region(0, 20_000_000), 1));
        track.slot.wanted = Some((0, region(0, 300)));
        assert!(!track.needs_at(0, 0, region(100, 200), 1));
        assert!(track.needs_at(0, 0, region(250, 350), 1));
    }

    #[test]
    fn accepts_only_the_latest_request() {
        let mut track = track();
        track.slot.wanted = Some((0, region(0, 300)));
        track.accept_at(0, 0, region(0, 100), Ok(loaded(region(0, 100), 1)));
        assert!(track.data(0).is_none());
        track.accept_at(0, 0, region(0, 300), Ok(loaded(region(0, 300), 1)));
        assert_eq!(track.data(0).unwrap().region, region(0, 300));
        assert!(!track.needs_at(0, 0, region(100, 200), 1));
        assert!(track.data(1).is_none());
    }

    #[test]
    fn each_panel_keeps_its_own_data() {
        let mut track = track();
        let wanted = region(0, 300);
        track.slot_mut(2).wanted = Some((0, wanted));
        track.accept_at(2, 0, wanted, Ok(loaded(wanted, 3)));
        assert!(track.data(0).is_none());
        assert_eq!(track.slot(2).data(0).unwrap().region, wanted);
        assert!(track.slot(1).data(0).is_none());
        assert!(track.needs_at(1, 0, region(0, 100), 1));
        assert!(!track.needs_at(2, 0, region(0, 100), 1));
        assert!(track.slot(9).data(0).is_none());
        track.slot_mut(1).wanted = Some((0, wanted));
        track.forget();
        assert_eq!(track.slot(1).wanted, None);
    }

    #[test]
    fn keeps_errors_for_the_view() {
        let mut track = track();
        track.slot.wanted = Some((0, region(0, 300)));
        track.accept_at(0, 0, region(0, 300), Err("The file is broken.".to_owned()));
        assert_eq!(track.slot.error.as_deref(), Some("The file is broken."));
    }

    /// The view can come back from a place that failed to a place with data. The data then shows.
    #[test]
    fn errors_stay_at_the_place_that_failed() {
        let mut track = track();
        let (near, far) = (region(0, 300), region(5_000, 5_300));
        let shown = |contig: usize, visible: Region| super::Frame {
            contig,
            visible,
            step: 1,
            widest: visible.len(),
        };
        track.slot.wanted = Some((0, near));
        track.accept_at(0, 0, near, Ok(loaded(near, 1)));
        track.slot.wanted = Some((0, far));
        track.accept_at(0, 0, far, Err("The server is busy.".to_owned()));
        assert_eq!(
            track.error_at(0, shown(0, region(5_100, 5_200))),
            Some("The server is busy.")
        );
        assert_eq!(track.error_at(0, shown(0, region(100, 200))), None);
        assert!(track.error_at(0, shown(1, region(100, 200))).is_some());
        assert_eq!(track.error_at(1, shown(0, region(5_100, 5_200))), None);

        // Data with other options is old, so the error of the new load counts.
        track.options.mapq += 1;
        assert!(track.error_at(0, shown(0, region(100, 200))).is_some());
    }

    #[test]
    fn fits_the_mode_to_the_rows_unless_chosen() {
        let mut track = track();
        track.slot.wanted = Some((0, region(0, 300)));
        track.accept_at(0, 0, region(0, 300), Ok(loaded(region(0, 300), 20)));
        assert_eq!(track.mode_at(0, 0), Mode::Squished);
        track.mode = Some(Mode::Collapsed);
        assert_eq!(track.mode_at(0, 0), Mode::Collapsed);
        track.mode = Some(Mode::Expanded);
        assert_eq!(track.mode_at(0, 0), Mode::Expanded);
        track.slot.wanted = Some((0, region(0, 300)));
        track.accept_at(0, 0, region(0, 300), Ok(loaded(region(0, 300), 101)));
        assert_eq!(track.mode_at(0, 0), Mode::Squished);
        track.mode = Some(Mode::Collapsed);
        assert_eq!(track.mode_at(0, 0), Mode::Collapsed);
    }

    #[test]
    fn rejects_files_that_are_not_tracks() {
        let error = open(PathBuf::from("/data/notes.docx")).unwrap_err();
        assert_eq!(
            error,
            "The file notes.docx is not a BED, GFF3, GTF, bigBed, VCF, BCF, BAM, CRAM, bigWig, \
             bedGraph, bedMethyl, BEDPE, bigInteract, Hi-C or copy number file."
        );
    }

    #[test]
    fn asks_for_an_index_when_it_is_missing() {
        let scratch = Scratch::new("track-index");
        let error = open(scratch.file("genes.bed.gz", b"")).unwrap_err();
        assert_eq!(
            error,
            "There is no index genes.bed.gz.tbi. Index the file with tabix."
        );
    }

    #[test]
    fn reports_broken_indexes() {
        let scratch = Scratch::new("track-broken");
        let _ = scratch.file("genes.gff3.gz.tbi", b"TBI");
        let error = open(scratch.file("genes.gff3.gz", b"")).unwrap_err();
        assert_eq!(
            error,
            "The index genes.gff3.gz.tbi is not valid. The file is not compressed with bgzip."
        );
    }
}
