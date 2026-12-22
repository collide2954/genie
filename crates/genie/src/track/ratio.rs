//! Depth ratio tracks show the log2 ratio of the depths of two read files in bins, as tumor over
//! normal. Segments join bins of the same ratio. Wide views take the depth of each file from its
//! index alone, as goleft indexcov does. Views of 1 Mb or less count the reads in bins.

use std::collections::HashMap;
use std::io::BufReader;
use std::sync::{Arc, Mutex, PoisonError};

use genie_core::alignment::{Alignment, SECONDARY, SUPPLEMENTARY, UNMAPPED};
use genie_core::depth::{self, Bin, Segment};
use genie_core::{Assembly, Region};
use genie_formats::bam;
use genie_formats::bgzf::Bgzf;

use super::reads::Reads;
use super::{Format, Source, Track};

/// The words that start the key of a depth ratio track in a session.
pub const KEY: &str = "depth ratio";
/// The windows of the linear index of a BAI file, and the bins of wide views.
pub const WINDOW: u64 = 16_384;
/// The widest view whose bins come from the reads.
pub const READS_SPAN: u64 = 1_000_000;
/// The smallest bin of a view whose bins come from the reads.
const LEAST_BIN: u64 = 500;
/// The pixels of a bin of a view whose bins come from the reads.
const BIN_PIXELS: u64 = 4;
/// The most bytes of reads that genie reads for the bins of a view, on the computer and on the
/// web. Past them, the bins come from the indexes.
const BUDGET: (u64, u64) = (32 << 20, 8 << 20);
/// What a ratio track says when its two read tracks are not open.
pub const NOT_LINKED: &str = "The two read tracks of this ratio are not open.";
/// What a ratio track says when an index cannot estimate the depth.
pub const NO_DENSITY: &str = "The index of a read file has no counts of reads, so it cannot give the depth. Make the index with samtools index.";

/// The bins and the segments of a region, and the step of the view that loaded them.
#[derive(Debug, PartialEq)]
pub struct Ratios {
    pub bins: Vec<Bin>,
    pub segments: Vec<Segment>,
    /// Whether the bins come from the reads, else from the indexes.
    pub reads: bool,
    pub step: u64,
}

/// A read file of a ratio on a contig, with the name that the file has for the contig and the
/// length of the contig. The names and lengths of the main chromosomes give the usual depth of the
/// file.
#[derive(Debug, Clone)]
pub struct Input {
    pub source: Arc<Source>,
    pub contig: String,
    pub length: u64,
    pub genome: Vec<(String, u64)>,
}

/// The two read files of a ratio track on the contig in view, and whether the view is narrow
/// enough to count their reads.
#[derive(Debug, Clone)]
pub struct Depths {
    pub inputs: (Input, Input),
    pub narrow: bool,
}

impl Depths {
    /// The read tracks of a ratio track on a contig of an assembly, from its options, for a view
    /// with this number of bases. Read tracks with a lift do not count.
    pub fn of(
        tracks: &[Track],
        track: &Track,
        (assembly, contig): (&Assembly, usize),
        bases: u64,
    ) -> Option<Self> {
        let (first, second) = track.options.depths?;
        let chromosomes = assembly.chromosomes();
        let input = |id: u64| {
            let found = tracks
                .iter()
                .find(|other| other.id == id && other.source.has_reads() && other.lift.is_none())?;
            let named = |index: usize| {
                let name = found.contigs.get(index)?.clone()?;
                Some((name, assembly.contigs().get(index)?.length))
            };
            let (name, length) = named(contig)?;
            Some(Input {
                source: Arc::clone(&found.source),
                contig: name,
                length,
                genome: chromosomes
                    .iter()
                    .filter_map(|&index| named(index))
                    .collect(),
            })
        };
        Some(Self {
            inputs: (input(first)?, input(second)?),
            narrow: bases <= READS_SPAN,
        })
    }
}

/// The bins of the indexes over a whole contig, and the segments of the bins. The usual depth of
/// each file is in the unit of its index.
#[derive(Debug)]
struct Whole {
    bins: Vec<Bin>,
    usual: (f64, f64),
    segments: Vec<Segment>,
}

/// What a ratio track keeps from the indexes. These are the usual depth of each read file, by the
/// address of its source, and the bins of each contig.
#[derive(Debug, Default)]
struct Kept {
    usual: HashMap<usize, Option<f64>>,
    wholes: HashMap<(usize, usize, String), Arc<Whole>>,
}

/// A track of the ratio of the depths of two read tracks. It reads nothing itself, and the read
/// tracks give their files when it loads.
#[derive(Debug)]
pub struct RatioFile {
    contigs: Vec<String>,
    kept: Mutex<Kept>,
}

impl RatioFile {
    /// A ratio on the contigs of an assembly.
    pub fn new(contigs: Vec<String>) -> Self {
        Self {
            contigs,
            kept: Mutex::default(),
        }
    }

    pub fn contigs(&self) -> &[String] {
        &self.contigs
    }

    /// The bins and the segments of a region. Views of `READS_SPAN` or less count the reads in
    /// bins of `BIN_PIXELS` pixels, if their data is within the budget.
    pub fn load(
        &self,
        depths: Option<&Depths>,
        region: Region,
        step: u64,
        bases: &mut dyn FnMut(Region) -> Result<Vec<u8>, String>,
    ) -> Result<Ratios, String> {
        let depths = depths.ok_or(NOT_LINKED)?;
        let (detail, (first, second)) = (depths.narrow, &depths.inputs);
        let whole = self.whole(first, second)?;
        let segments = whole
            .segments
            .iter()
            .filter(|segment| segment.span.intersection(region).is_some())
            .copied()
            .collect();
        let size = (step * BIN_PIXELS).max(LEAST_BIN);
        let counted = if detail {
            counted(first, region, size, bases)?.zip(counted(second, region, size, bases)?)
        } else {
            None
        };
        let (bins, reads) = if let Some(((spans, first), (_, second))) = counted {
            let usual = (
                whole.usual.0 * size as f64 / 1e6,
                whole.usual.1 * size as f64 / 1e6,
            );
            let lengths: Vec<f64> = spans.iter().map(|span| span.len() as f64).collect();
            let scale = |counts: &[f64]| -> Vec<f64> {
                counts
                    .iter()
                    .zip(&lengths)
                    .map(|(count, length)| count * size as f64 / length)
                    .collect()
            };
            let bins = depth::ratios(&spans, (&scale(&first), &scale(&second)), usual);
            (bins, true)
        } else {
            let bins = whole
                .bins
                .iter()
                .filter(|bin| bin.span.intersection(region).is_some())
                .copied()
                .collect();
            (bins, false)
        };
        Ok(Ratios {
            bins,
            segments,
            reads,
            step,
        })
    }

    /// The bins, the usual depths and the segments of the whole contig, from the indexes.
    fn whole(&self, first: &Input, second: &Input) -> Result<Arc<Whole>, String> {
        let address = |input: &Input| Arc::as_ptr(&input.source) as usize;
        let key = (address(first), address(second), first.contig.clone());
        let mut kept = self.kept.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some(found) = kept.wholes.get(&key) {
            return Ok(Arc::clone(found));
        }
        let mut usual = |input: &Input| {
            let known = kept.usual.entry(address(input));
            known
                .or_insert_with(|| usual_depth(input))
                .ok_or(NO_DENSITY)
        };
        let usual = (usual(first)?, usual(second)?);
        let depths = |input: &Input| indexed(&input.source, &input.contig, input.length);
        let bins = match (depths(first), depths(second)) {
            (Some((spans, a)), Some((_, b))) => depth::ratios(&spans, (&a, &b), usual),
            // An index has nothing for a contig without reads.
            _ => Vec::new(),
        };
        let segments = depth::segments(&bins);
        let whole = Arc::new(Whole {
            bins,
            usual,
            segments,
        });
        kept.wholes.insert(key, Arc::clone(&whole));
        Ok(whole)
    }
}

/// The usual depth of a read file, from its index alone. It is the median of the windows with
/// reads of all main chromosomes. So the gain or the loss of a whole chromosome shows.
fn usual_depth(input: &Input) -> Option<f64> {
    let depths: Vec<f64> = input
        .genome
        .iter()
        .filter_map(|(contig, length)| indexed(&input.source, contig, *length))
        .flat_map(|(_, depths)| depths)
        .collect();
    depth::median(&depths)
}

/// The bins of a region and a value for each one.
type Values = (Vec<Region>, Vec<f64>);

/// The windows of a whole contig and the depth of a read file in each one, from its index alone.
/// The depth is in records per Mb for a BAM file, and in bytes per Mb for a CRAM file.
fn indexed(source: &Source, contig: &str, length: u64) -> Option<Values> {
    let Format::Reads(file) = &source.format else {
        return None;
    };
    let reference = file.contigs.iter().position(|name| name == contig)?;
    let region = Region::between(0, length);
    let tally = match &file.index {
        Reads::Bam(index) => index.density(reference, region, WINDOW, length)?,
        Reads::Cram(_, index) => index.density(i32::try_from(reference).ok()?, region, WINDOW)?,
        Reads::Htsget(_) => return None,
    };
    let summaries = tally.summaries();
    let spans = summaries.iter().map(|summary| summary.span).collect();
    let values = summaries
        .iter()
        .map(|summary| f64::from(summary.max))
        .collect();
    Some((spans, values))
}

/// The bins of a region and the reads that start in each one, if the reads of the region are
/// within the budget. Only mapped primary reads count. The values are in the unit of the index.
fn counted(
    input: &Input,
    region: Region,
    size: u64,
    bases: &mut dyn FnMut(Region) -> Result<Vec<u8>, String>,
) -> Result<Option<Values>, String> {
    let Format::Reads(file) = &input.source.format else {
        return Ok(None);
    };
    let Some(reference) = file.contigs.iter().position(|name| *name == input.contig) else {
        return Ok(None);
    };
    let location = input.source.data();
    let budget = if location.is_remote() {
        BUDGET.1
    } else {
        BUDGET.0
    };
    let bytes: u64 = match &file.index {
        Reads::Bam(index) => index
            .chunks(reference, region)
            .iter()
            .map(|chunk| (chunk.end >> 16).saturating_sub(chunk.start >> 16) + (1 << 16))
            .sum(),
        Reads::Cram(_, index) => i32::try_from(reference).map_or(0, |id| index.bytes(id, region)),
        // A server does not tell the depth of a region, so it has no ratio.
        Reads::Htsget(_) => return Ok(None),
    };
    if bytes > budget {
        return Ok(None);
    }
    let count = usize::try_from(region.len().div_ceil(size)).unwrap_or(0);
    let spans: Vec<Region> = (0..count as u64)
        .map(|index| {
            let start = region.start() + index * size;
            Region::between(start, (start + size).min(region.end()))
        })
        .collect();
    let mut counts = vec![0.0; count];
    let mut add = |alignment: Alignment| {
        if alignment.has(UNMAPPED) || alignment.has(SECONDARY) || alignment.has(SUPPLEMENTARY) {
            return;
        }
        if alignment.start < region.start() {
            return;
        }
        let at = usize::try_from((alignment.start - region.start()) / size).unwrap_or(usize::MAX);
        if let Some(found) = counts.get_mut(at) {
            *found += 1.0;
        }
    };
    let mut weight = 1.0;
    match &file.index {
        Reads::Bam(index) => {
            let mut reader = Bgzf::new(location.open()?);
            bam::query(index, &mut reader, reference, region, |alignment| {
                add(alignment);
                Ok(())
            })
            .map_err(|error| error.to_string())?;
        }
        Reads::Cram(cram, index) => {
            let mut reader = BufReader::new(location.open()?);
            let mut fetch = |_: usize, window: Region| bases(window);
            let records = cram
                .query(index, &mut reader, reference, region, &mut fetch, add)
                .map_err(|error| error.to_string())?;
            // The index gives the depth in bytes, so a read counts as the mean bytes of a record.
            weight = bytes as f64 / records.max(1) as f64;
        }
        Reads::Htsget(_) => return Ok(None),
    }
    for value in &mut counts {
        *value *= weight;
    }
    Ok(Some((spans, counts)))
}
