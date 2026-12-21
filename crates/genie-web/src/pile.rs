//! The reads of a BAM track of a viewer, as the app shows them. The data of a page is usually a
//! cut of a BAM file. Where the reads are deep, each window of 50 bases keeps up to 100 of the
//! reads that start in it. A line under the coverage marks the windows where reads were left out.

use genie_core::alignment::{Alignment, Filter, Inserts};
use genie_core::pileup::{Coverage, Read, Sampler};
use genie_core::{Counting, Region, Viewport, grouped};
use genie_formats::counts::Counts;
use genie_formats::fields::Field;
use genie_render::alignments::{self, Look, Sizes};
use genie_render::card::{
    cigar, insertion_words, modification_line, pair_lines, read_facts, read_fields,
};
use genie_render::features::Mode;
use genie_render::figure::{Body, Shape};
use genie_render::rows;
use genie_render::scene::{Paint, Primitive};

use crate::data::Reads;

/// Each window of this many bases keeps up to `KEPT` of the reads that start in it.
pub const WINDOW: u64 = 50;
pub const KEPT: usize = 100;
/// The least number of bases between two reads in a row, as in the app.
const READ_GAP: u64 = 2;
/// The height of the line of the windows where reads were left out, and of their marks.
const LEFT_HEIGHT: f32 = 4.0;
const LEFT_MARK: f32 = 3.0;

/// The reads of a BAM track and their coverage.
pub struct Pile {
    /// The reads that the track shows, in the order of their starts.
    pub reads: Vec<Read>,
    /// The row of each read.
    pub rows: Vec<usize>,
    pub count: usize,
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
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Hit {
    /// A read, by its place in the reads, with the insertion under the point.
    Read(usize, Option<(u64, u32)>),
    /// A window where reads were left out, by its place in the windows.
    Left(usize),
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
        let rows = rows::pack(&reads, |read| read.extent, READ_GAP);
        Pile {
            count: rows.iter().max().map_or(0, |row| row + 1),
            reads,
            rows,
            coverage,
            left: merged(left),
            contigs: names,
            contig: place,
        }
    }
}

impl Pile {
    /// The mode of the rows of the reads. Without a chosen mode, the reads take the mode that
    /// fits their rows, as in the app.
    pub fn mode(&self, chosen: Option<Mode>) -> Mode {
        chosen.unwrap_or_else(|| alignments::fit(self.count))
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

    /// The shape of the lane of the reads in a mode. A collapsed lane shows only the coverage.
    pub fn shape(&self, mode: Mode) -> Shape {
        let sizes = Sizes::default();
        let top = sizes.coverage + self.left_height();
        if mode == Mode::Collapsed {
            return Shape::plain(top);
        }
        let rows = self.count.max(1);
        let row_height = sizes.row_height(mode);
        let fixed = top + 1.0;
        Shape {
            height: fixed + rows as f32 * row_height,
            rows,
            fixed,
            row_height,
        }
    }

    /// What the lane of the reads shows in a view. `base` gives the base of the reference at a
    /// position, for the colors of the coverage.
    pub fn body(&self, viewport: Viewport, mode: Mode, base: impl Fn(u64) -> Option<u8>) -> Body {
        let sizes = Sizes::default();
        let mut coverage = alignments::coverage(viewport, &self.coverage, base, sizes);
        coverage.extend(self.left_marks(viewport, sizes.coverage));
        let reads = (mode != Mode::Collapsed).then(|| {
            let look = Look {
                pairs: true,
                ..Look::default()
            };
            let shown = (mode, sizes);
            alignments::painted(
                viewport,
                &self.reads,
                &self.rows,
                &[],
                shown,
                (look, &[], false),
            )
        });
        Body::Reads {
            coverage: (coverage, sizes.coverage + self.left_height()),
            reads,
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
    pub fn at(&self, viewport: Viewport, mode: Mode, (x, y): (f32, f32)) -> Option<Hit> {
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
        if mode == Mode::Collapsed {
            return None;
        }
        let point = (x, below - line - 1.0);
        let index = alignments::hit(viewport, &self.reads, &self.rows, &[], (mode, sizes), point)?;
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
