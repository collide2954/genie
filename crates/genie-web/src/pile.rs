//! The reads of a BAM track of a viewer, as the app shows them. The data of a page is usually a
//! cut of a BAM file. Where the reads are deep, each window of 50 bases keeps up to 100 of the
//! reads that start in it. A line under the coverage marks the windows where reads were left out.

use std::collections::BTreeMap;
use std::sync::OnceLock;

use genie_core::alignment::{Alignment, Filter, Inserts};
use genie_core::pileup::{Coverage, Read, Sampler};
use genie_core::{Counting, Region, Viewport, grouped};
use genie_formats::counts::Counts;
use genie_formats::fields::Field;
use genie_formats::json::Json;
use genie_render::alignments::{self, GROUP_GAP, Look, Sizes};
use genie_render::card::{
    cigar, consensus_lines, insertion_words, modification_line, pair_lines, read_facts, read_fields,
};
use genie_render::consensus::{self, Lane, Under};
use genie_render::features::Mode;
use genie_render::figure::{Body, Shape};
use genie_render::rows;
use genie_render::scene::{LABEL_SIZE, Paint, Primitive};

use crate::data::Reads;
use crate::viewer::choice;

/// Each window of this many bases keeps up to `KEPT` of the reads that start in it.
pub const WINDOW: u64 = 50;
pub const KEPT: usize = 100;
/// The least number of bases between two reads in a row, as in the app.
const READ_GAP: u64 = 2;
/// The height of the line of the windows where reads were left out, and of their marks.
const LEFT_HEIGHT: f32 = 4.0;
const LEFT_MARK: f32 = 3.0;
/// The options of what a read track shows. They have the names of sessions.
const KEYS: [&str; 2] = ["group", "consensus"];
/// The groups of reads by their names in sessions, and true for the groups by haplotype.
const GROUPS: [(&str, bool); 1] = [("phase", true)];

/// What a read track shows of its reads. The options of a page set it at the start, and the menu of
/// the track changes it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Shown {
    /// True when the reads are in groups by haplotype.
    pub phase: bool,
    /// True when lanes under the coverage show the consensus of the reads.
    pub consensus: bool,
}

impl Shown {
    /// What a track shows from its options. Only read tracks take these options.
    pub fn of(options: &Json, kind: &str) -> Result<Self, String> {
        let first = KEYS.iter().find(|key| options.get(key).is_some());
        if !matches!(kind, "bam" | "cram")
            && let Some(key) = first
        {
            return Err(format!("Only BAM and CRAM tracks take {key}."));
        }
        let consensus = match options.get("consensus") {
            None => false,
            Some(Json::Bool(consensus)) => *consensus,
            Some(_) => return Err("The consensus of a track must be true or false.".to_owned()),
        };
        Ok(Self {
            phase: choice(options, "group", &GROUPS)?.unwrap_or_default(),
            consensus,
        })
    }
}

/// The rows of the reads of a pile.
struct Stack {
    /// The row of each read.
    rows: Vec<usize>,
    /// The first row and the name of each group.
    groups: Vec<(usize, String)>,
    count: usize,
}

impl Stack {
    /// The rows of some reads, in groups by haplotype or without groups.
    fn new(reads: &[Read], phase: bool) -> Self {
        let pack = |chosen: &[usize]| rows::pack(chosen, |&index| reads[index].extent, READ_GAP);
        let count = |rows: &[usize]| rows.iter().max().map_or(0, |row| row + 1);
        if !phase {
            let all: Vec<usize> = (0..reads.len()).collect();
            let rows = pack(&all);
            return Self {
                count: count(&rows),
                rows,
                groups: Vec::new(),
            };
        }
        let (mut rows, mut groups, mut next) = (vec![0; reads.len()], Vec::new(), 0);
        for ((_, phase), chosen) in haplotypes(reads) {
            groups.push((next, alignments::haplotype(phase)));
            let own = pack(&chosen);
            for (&index, row) in chosen.iter().zip(&own) {
                rows[index] = next + row;
            }
            next += count(&own);
        }
        Self {
            rows,
            groups,
            count: next,
        }
    }
}

/// The places of the reads of each haplotype, in the order of the haplotypes. The reads without a
/// haplotype are last.
fn haplotypes(reads: &[Read]) -> BTreeMap<(bool, Option<i64>), Vec<usize>> {
    let mut found: BTreeMap<_, Vec<usize>> = BTreeMap::new();
    for (index, read) in reads.iter().enumerate() {
        let phase = read.alignment.tags.phase;
        found
            .entry((phase.is_none(), phase))
            .or_default()
            .push(index);
    }
    found
}

/// The reads of a BAM track and their coverage.
pub struct Pile {
    /// The reads that the track shows, in the order of their starts.
    pub reads: Vec<Read>,
    /// The rows of the reads without groups, and in groups by haplotype. The pile finds each of
    /// them when it first shows.
    stacks: [OnceLock<Stack>; 2],
    /// The lanes of the consensus of the reads without groups, and of each haplotype.
    lanes: [OnceLock<Vec<Lane>>; 2],
    /// The bases of the reference under the coverage, and the position of the first.
    bases: (Vec<u8>, u64),
    /// The depth of all the reads, with the reads that were left out.
    pub coverage: Coverage,
    /// The windows where reads were left out, with the number of those reads.
    pub left: Vec<(Region, u32)>,
    /// The names of the contigs of the data, for the mates of reads.
    pub contigs: Vec<String>,
    /// The place of the contig of the view in `contigs`.
    pub contig: Option<usize>,
}

/// What a point of the lane of a BAM track shows.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Hit {
    /// A read, by its place in the reads, with the insertion under the point.
    Read(usize, Option<(u64, u32)>),
    /// A window where reads were left out, by its place in the windows.
    Left(usize),
    /// A place of a lane of the consensus, by the place of the lane.
    Consensus(usize, Under),
}

impl Pile {
    /// The pile of the reads of BAM data on a piece of a reference, with its bases and the
    /// position of its first base. `counts` gives the depth of all the reads of a cut that genie
    /// made and the windows where the cut left reads out. The reads of a cut are the reads that
    /// the app showed, and the pile keeps them all. Without counts, the depth comes from the reads
    /// of the data. The pile then hides the reads that the app hides first, and it keeps up to
    /// `KEPT` of the reads that start in each window.
    pub fn new(found: Reads, counts: Option<Counts>, (bases, start): (&[u8], u64)) -> Self {
        let Reads {
            names,
            place,
            mut alignments,
        } = found;
        if counts.is_none() {
            let filter = Filter::default();
            alignments.retain(|alignment| filter.keeps(alignment));
        }
        alignments.sort_by_key(|alignment| alignment.start);
        let region = Region::between(start, start + bases.len() as u64);
        let limit = if counts.is_some() { usize::MAX } else { KEPT };
        let mut builder = Builder::new(region, place, limit);
        for alignment in alignments {
            builder.add(alignment);
        }
        builder.finish(names, counts, (bases, start))
    }
}

/// Builds a pile from the reads of a region, which come one after another in the order of their
/// starts. The reads that the pile leaves out take no memory.
pub struct Builder {
    place: Option<usize>,
    coverage: Coverage,
    inserts: Inserts,
    sampler: Sampler,
}

impl Builder {
    /// The pile of a region of a contig, which has a place in the contigs of the file of the
    /// reads. Each window keeps up to `limit` of the reads that start in it.
    pub fn new(region: Region, place: Option<usize>, limit: usize) -> Self {
        Self {
            place,
            coverage: Coverage::new(region),
            inserts: Inserts::new(place.unwrap_or(usize::MAX)),
            sampler: Sampler::new(WINDOW, limit),
        }
    }

    pub fn add(&mut self, alignment: Alignment) {
        self.coverage.add(&alignment);
        self.inserts.add(&alignment);
        self.sampler.push(alignment);
    }

    /// The pile of the reads, with the bases of a piece of the reference and the position of its
    /// first base. `names` are the contigs of the file. `counts` has the depth of all the reads
    /// of a cut, in place of the depth of the reads that came.
    pub fn finish(
        self,
        names: Vec<String>,
        counts: Option<Counts>,
        (bases, start): (&[u8], u64),
    ) -> Pile {
        let place = self.place;
        let contig = place.unwrap_or(usize::MAX);
        let (kept, mut left) = self.sampler.finish_with_left();
        let coverage = match counts {
            Some(counts) => {
                left.extend(counts.left);
                counts.coverage
            }
            None => self.coverage,
        };
        let range = self.inserts.expected();
        let reads: Vec<Read> = kept
            .into_iter()
            .map(|alignment| {
                let mut read = Read::new(alignment, bases, start, false);
                read.pairing = read.alignment.pairing(contig, range);
                read
            })
            .collect();
        let region = coverage.region();
        let within = |position: u64| {
            let index = usize::try_from(position.saturating_sub(start));
            index.map_or(bases.len(), |index| index.min(bases.len()))
        };
        let own = bases[within(region.start())..within(region.end())].to_vec();
        Pile {
            reads,
            stacks: Default::default(),
            lanes: Default::default(),
            bases: (own, region.start().max(start)),
            coverage,
            left: merged(left),
            contigs: names,
            contig: place,
        }
    }
}

impl Pile {
    /// True when a read has a haplotype.
    pub fn has_haplotypes(&self) -> bool {
        let mut reads = self.reads.iter();
        reads.any(|read| read.alignment.tags.phase.is_some())
    }

    /// The base of the reference at a position under the coverage.
    fn base(&self, position: u64) -> Option<u8> {
        let (bases, start) = &self.bases;
        let index = usize::try_from(position.checked_sub(*start)?).ok()?;
        bases.get(index).copied()
    }

    fn stack(&self, shown: Shown) -> &Stack {
        self.stacks[usize::from(shown.phase)].get_or_init(|| Stack::new(&self.reads, shown.phase))
    }

    /// The lanes with the consensus of the reads, when the track shows them. As in the app, reads
    /// in groups have a lane for each haplotype with enough reads.
    fn lanes(&self, shown: Shown) -> &[Lane] {
        if !shown.consensus {
            return &[];
        }
        self.lanes[usize::from(shown.phase)].get_or_init(|| {
            let found = if shown.phase {
                haplotypes(&self.reads)
            } else {
                BTreeMap::new()
            };
            let groups = found.into_iter().filter_map(|((_, phase), chosen)| {
                let own = chosen.iter().map(|&index| &self.reads[index].alignment);
                let own: Vec<&Alignment> = own.collect();
                Some((alignments::haplotype(Some(phase?)), own))
            });
            let all = self.reads.iter().map(|read| &read.alignment);
            let (bases, start) = &self.bases;
            consensus::of_groups(groups, all, self.coverage.region(), (bases, *start))
        })
    }

    /// The mode of the rows of the reads. Without a chosen mode, the reads take the mode that
    /// fits their rows, as in the app.
    pub fn mode(&self, chosen: Option<Mode>, shown: Shown) -> Mode {
        chosen.unwrap_or_else(|| alignments::fit(self.stack(shown).count))
    }

    /// The height of the line of the windows where reads were left out. A pile that keeps all
    /// its reads has no line.
    fn left_height(&self) -> f32 {
        if self.left.is_empty() {
            0.0
        } else {
            LEFT_HEIGHT
        }
    }

    /// The shape of the lane of the reads in a mode. A collapsed lane shows only the coverage and
    /// the consensus.
    pub fn shape(&self, mode: Mode, shown: Shown) -> Shape {
        let sizes = Sizes::default();
        let top = sizes.coverage + self.left_height();
        let lanes = consensus::height(self.lanes(shown).len());
        if mode == Mode::Collapsed {
            return Shape::plain(if lanes > 0.0 { top + 1.0 + lanes } else { top });
        }
        let stack = self.stack(shown);
        let rows = stack.count.max(1);
        let row_height = sizes.row_height(mode);
        let fixed = top + 1.0 + lanes + stack.groups.len() as f32 * GROUP_GAP;
        Shape {
            height: fixed + rows as f32 * row_height,
            rows,
            fixed,
            row_height,
        }
    }

    /// What the lane of the reads shows in a view. The lanes of the consensus are between the
    /// coverage and the reads, as in the app.
    pub fn body(&self, viewport: Viewport, mode: Mode, shown: Shown) -> Body {
        let sizes = Sizes::default();
        let base = |position| self.base(position);
        let mut coverage = alignments::coverage(viewport, &self.coverage, base, sizes);
        coverage.extend(self.left_marks(viewport, sizes.coverage));
        let lanes = self.lanes(shown);
        let mut under = consensus::scene(viewport, lanes, LABEL_SIZE);
        if mode != Mode::Collapsed {
            let look = Look {
                pairs: true,
                ..Look::default()
            };
            let (stack, look) = (self.stack(shown), (look, &[][..], false));
            let (rows, groups) = (&stack.rows, &stack.groups);
            let mode = (mode, sizes);
            let reads = alignments::painted(viewport, &self.reads, rows, groups, mode, look);
            let top = consensus::height(lanes.len());
            under.extend(reads.into_iter().map(|mark| mark.lowered(top)));
        }
        let any = mode != Mode::Collapsed || !lanes.is_empty();
        Body::Reads {
            coverage: (coverage, sizes.coverage + self.left_height()),
            reads: any.then_some(under),
        }
    }

    /// The marks of the windows where reads were left out, in a line at a height.
    fn left_marks(&self, viewport: Viewport, top: f32) -> Vec<Primitive> {
        let width = viewport.width() as f32;
        self.left
            .iter()
            .filter_map(|(window, _)| {
                let (left, right) = edges(viewport, *window);
                let (left, right) = (left.max(-1.0), right.min(width + 1.0));
                (right >= 0.0 && left <= width).then(|| Primitive::Rect {
                    x: left,
                    y: top + (LEFT_HEIGHT - LEFT_MARK) / 2.0,
                    width: (right - left - 1.0).max(1.0),
                    height: LEFT_MARK,
                    paint: Paint::Text,
                })
            })
            .collect()
    }

    /// What is at a point of the lane, in pixels from the top left corner of the lane. The
    /// coverage gives nothing, as in the app.
    pub fn at(
        &self,
        viewport: Viewport,
        (mode, shown): (Mode, Shown),
        (x, y): (f32, f32),
    ) -> Option<Hit> {
        let sizes = Sizes::default();
        let below = y - sizes.coverage;
        if below < 0.0 {
            return None;
        }
        let line = self.left_height();
        if below < line {
            return self
                .left
                .iter()
                .position(|(window, _)| {
                    let (left, right) = edges(viewport, *window);
                    x >= left - 1.0 && x <= right.max(left + 1.0)
                })
                .map(Hit::Left);
        }
        let y = below - line - 1.0;
        let lanes = self.lanes(shown);
        let top = consensus::height(lanes.len());
        if y < top {
            let (place, under) = consensus::hit(viewport, lanes, (x, y))?;
            return Some(Hit::Consensus(place, under));
        }
        if mode == Mode::Collapsed {
            return None;
        }
        let stack = self.stack(shown);
        let (rows, groups) = (&stack.rows, &stack.groups);
        let (mode, point) = ((mode, sizes), (x, y - top));
        let index = alignments::hit(viewport, &self.reads, rows, groups, mode, point)?;
        let insertions = sizes.insertions(&self.reads[index]);
        let insertion = alignments::insertion_hit(viewport, &insertions, x);
        Some(Hit::Read(index, insertion))
    }

    /// The words of the card of a read, as in the app. They are its title, span, lines and fields.
    pub fn read_words(
        &self,
        index: usize,
        insertion: Option<(u64, u32)>,
    ) -> (String, Region, Vec<String>, Vec<Field>) {
        let read = &self.reads[index].alignment;
        let mut lines = vec![read_facts(read), cigar(read)];
        lines.extend(
            insertion.map(|(position, length)| insertion_words(position, length, Counting::One)),
        );
        let mate = read.mate.and_then(|mate| self.contigs.get(mate.contig));
        let same = read
            .mate
            .is_some_and(|mate| Some(mate.contig) == self.contig);
        lines.extend(pair_lines(
            read,
            mate.map(String::as_str),
            same,
            Counting::One,
        ));
        lines.extend(modification_line(read));
        (read.name.clone(), read.span(), lines, read_fields(read))
    }

    /// The title, the span and the lines of the card of a place of a lane of the consensus.
    pub fn consensus_words(
        &self,
        lane: usize,
        under: &Under,
        shown: Shown,
    ) -> (String, Region, Vec<String>) {
        let title = self.lanes(shown)[lane].name();
        let lines = consensus_lines(under, self.base(under.span.start()), Counting::One);
        (title, under.shown(), lines)
    }

    /// The title, the span and the line of the card of a window where reads were left out.
    pub fn left_words(&self, index: usize) -> (String, Region, Vec<String>) {
        let (window, count) = self.left[index];
        let reads = if count == 1 { "read" } else { "reads" };
        let title = format!("{} {reads} left out", grouped(u64::from(count)));
        let line = format!(
            "Where the reads are deep, the page shows a part of the reads that start in each \
             window of {WINDOW} bp."
        );
        (title, window, vec![line])
    }
}

/// The left and the right edge of a region in a view, in pixels.
fn edges(viewport: Viewport, region: Region) -> (f32, f32) {
    let px = |bp: u64| viewport.to_px(bp as f64) as f32;
    (px(region.start()), px(region.end()))
}

/// The windows in the order of their starts, with one count for each window.
fn merged(mut windows: Vec<(Region, u32)>) -> Vec<(Region, u32)> {
    windows.sort_by_key(|(window, _)| (window.start(), window.end()));
    let mut merged: Vec<(Region, u32)> = Vec::with_capacity(windows.len());
    for (window, count) in windows {
        match merged.last_mut() {
            Some((last, total)) if *last == window => *total = total.saturating_add(count),
            _ => merged.push((window, count)),
        }
    }
    merged
}
