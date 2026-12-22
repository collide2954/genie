//! The depth of the read tracks on the exons of a feature track, for the table of the exons with a
//! low depth. The reading takes the exons of the features that pass the filter of the track. Then
//! threads count the depth of each read track on each exon.

use std::collections::HashSet;
use std::num::NonZeroUsize;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::thread;

use genie_core::{Feature, Region, Strand};
use genie_formats::fields::{self, Rule};

use super::around::{Input, Progress};
use super::{Content, Format, Job as Load, domains, feature_fields};
use crate::reference::Reference;

/// The depths that a base can be under.
pub const CUTOFFS: [u32; 4] = [10, 20, 30, 100];
/// The most exons in a table.
pub const MOST: usize = 5_000;
/// The exons that the threads read between two reports of progress.
const REPORT: usize = 50;
const THREADS: usize = 8;
const STOPPED: &str = "Stopped.";
const FAILED: &str = "A thread that counted a depth stopped with a fault.";

/// An exon of a transcript, or a region of a file without exons.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Exon {
    pub contig: usize,
    pub region: Region,
    /// The name of the feature.
    pub name: String,
    /// The number of the exon in its transcript, from 1.
    pub number: Option<usize>,
}

/// The depth of a read track on an exon.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Depth {
    pub mean: f64,
    /// The bases of the exon under each depth of [`CUTOFFS`].
    pub below: [u64; CUTOFFS.len()],
}

impl Depth {
    /// The depth of bases with these depths. Nothing without a base.
    fn of(depths: impl Iterator<Item = u32>) -> Option<Self> {
        let (mut count, mut sum, mut below) = (0_u64, 0_u64, [0; CUTOFFS.len()]);
        for depth in depths {
            count += 1;
            sum += u64::from(depth);
            for (bases, cutoff) in below.iter_mut().zip(CUTOFFS) {
                *bases += u64::from(depth < cutoff);
            }
        }
        (count > 0).then(|| Self {
            mean: sum as f64 / count as f64,
            below,
        })
    }
}

/// The exons and the depth of each read track on them.
#[derive(Debug, Clone, PartialEq)]
pub struct Depths {
    pub exons: Vec<Exon>,
    /// The number of exons that the reading found. Above [`MOST`] it is more than the rows.
    pub found: usize,
    /// For each exon, the depth of each read track. A track without the contig has none.
    pub rows: Vec<Vec<Option<Depth>>>,
}

/// The features of a track that a table looks at.
#[derive(Debug)]
pub struct Wanted {
    pub features: Input,
    /// The rules of the filter of the feature track.
    pub rules: Vec<Rule>,
    /// The names of the genes or the transcripts to look at, or nothing for all features.
    pub genes: Vec<String>,
}

/// The tracks and the choices of a table.
#[derive(Debug)]
pub struct Job {
    pub wanted: Wanted,
    /// For each read track, the load of each contig of the assembly.
    pub reads: Vec<Vec<Option<Load>>>,
    pub reference: Arc<Reference>,
}

/// The exons of a feature with their numbers. For a transcript with a coding part, they are the
/// coding parts of its exons.
fn exons(feature: &Feature) -> Vec<(Region, Option<usize>)> {
    let blocks = feature.blocks();
    let coding = feature.coding().filter(|coding| *coding != feature.span());
    // A feature without exons has one block, which is all of it.
    if blocks.len() < 2 && coding.is_none() {
        return vec![(feature.span(), None)];
    }
    let count = blocks.len();
    blocks
        .iter()
        .enumerate()
        .filter_map(|(index, block)| {
            let number = match feature.strand() {
                Strand::Reverse => count - index,
                _ => index + 1,
            };
            let region = match coding {
                Some(coding) => block.intersection(coding)?,
                None => *block,
            };
            Some((region, Some(number)))
        })
        .collect()
}

/// Whether a feature is one of the genes or the transcripts. A name without a version fits each
/// version.
fn is_wanted(wanted: &Wanted, feature: &Feature) -> bool {
    if wanted.genes.is_empty() {
        return true;
    }
    let id = domains::transcript_id(feature, &feature_fields(&wanted.features.source, feature));
    let names = [feature.name(), feature.id().unwrap_or_default(), &id];
    wanted.genes.iter().any(|gene| {
        names.iter().any(|name| {
            let bare = name.split_once('.').map_or(*name, |(bare, _)| bare);
            name.eq_ignore_ascii_case(gene) || bare.eq_ignore_ascii_case(gene)
        })
    })
}

/// The features of the track on each contig of the assembly. A file on a server gives the genes by
/// its index of names, so genie does not read all of it.
fn features(
    wanted: &Wanted,
    reference: &Reference,
    stop: &AtomicBool,
) -> Result<Vec<(usize, Vec<Feature>)>, String> {
    let input = &wanted.features;
    let Format::Features(file) = &input.source.format else {
        return Err(format!("{} has no features.", input.source.name));
    };
    let assembly = &reference.assembly;
    if !wanted.genes.is_empty() && input.source.has_lookup() {
        let mut found: Vec<(usize, Vec<Feature>)> = Vec::new();
        for gene in &wanted.genes {
            for (name, feature) in file.find(input.source.data(), gene) {
                if let Some(contig) = assembly.find(&name) {
                    found.push((contig, vec![feature]));
                }
            }
        }
        found.sort_by_key(|(contig, features)| (*contig, features[0].span().start()));
        return Ok(found);
    }
    let mut found = Vec::new();
    for (contig, entry) in assembly.contigs().iter().enumerate() {
        if stop.load(Ordering::Relaxed) {
            return Err(STOPPED.to_owned());
        }
        let Some(name) = input.contigs.get(contig).and_then(Option::as_deref) else {
            continue;
        };
        let whole = Region::between(0, entry.length);
        found.push((contig, file.features(input.source.data(), name, whole)?.1));
    }
    Ok(found)
}

/// The features on each contig of the assembly that have one of the names and pass the filter.
pub(super) fn wanted_features(
    wanted: &Wanted,
    reference: &Reference,
    stop: &AtomicBool,
) -> Result<Vec<(usize, Vec<Feature>)>, String> {
    let mut found = features(wanted, reference, stop)?;
    for (_, features) in &mut found {
        features.retain(|feature| {
            let fields = || feature_fields(&wanted.features.source, feature);
            let passes = || wanted.rules.is_empty() || fields::passes(&wanted.rules, &fields());
            is_wanted(wanted, feature) && passes()
        });
    }
    Ok(found)
}

/// The exons of the features that pass the filter, each region one time, in the order of the
/// assembly. It also gives the number of exons, which can be more than [`MOST`].
fn gather(job: &Job, stop: &AtomicBool) -> Result<(Vec<Exon>, usize), String> {
    let (mut kept, mut found) = (Vec::new(), 0);
    let mut seen = HashSet::new();
    for (contig, features) in wanted_features(&job.wanted, &job.reference, stop)? {
        let mut own = Vec::new();
        for feature in &features {
            for (region, number) in exons(feature) {
                if seen.insert((contig, region)) {
                    own.push(Exon {
                        contig,
                        region,
                        name: feature.name().to_owned(),
                        number,
                    });
                }
            }
        }
        own.sort_by_key(|exon| (exon.region.start(), exon.region.end()));
        found += own.len();
        let room = MOST - kept.len();
        kept.extend(own.into_iter().take(room));
    }
    Ok((kept, found))
}

/// The depth of a read track on an exon, as its coverage shows it.
fn depth(load: &Load, reference: &Reference, exon: &Exon) -> Result<Option<Depth>, String> {
    let loaded = load.load(reference, exon.region)?;
    let Content::Reads(pile) = &loaded.content else {
        return Ok(None);
    };
    let positions = exon.region.start()..exon.region.end();
    Ok(Depth::of(positions.map(|at| pile.coverage.depth(at))))
}

/// Reads the exons and the depth of each read track on them. The progress goes to `report`.
pub fn read(
    job: &Job,
    stop: &AtomicBool,
    report: &(dyn Fn(Progress) + Sync),
) -> Result<Depths, String> {
    let (exons, found) = gather(job, stop)?;
    report(Progress::Found(exons.len(), found));
    let done = AtomicUsize::new(0);
    let row = |exon: &Exon| -> Result<Vec<Option<Depth>>, String> {
        if stop.load(Ordering::Relaxed) {
            return Err(STOPPED.to_owned());
        }
        let depths = job.reads.iter().map(|loads| {
            let load = loads.get(exon.contig).and_then(Option::as_ref);
            load.map_or(Ok(None), |load| depth(load, &job.reference, exon))
        });
        let depths = depths.collect();
        let count = done.fetch_add(1, Ordering::Relaxed) + 1;
        if count.is_multiple_of(REPORT) {
            report(Progress::Read(count));
        }
        depths
    };
    let threads = thread::available_parallelism().map_or(4, NonZeroUsize::get);
    let size = exons.len().div_ceil(threads.min(THREADS)).max(1);
    let row = &row;
    let depths = thread::scope(|scope| {
        let handles: Vec<_> = exons
            .chunks(size)
            .map(|piece| scope.spawn(move || piece.iter().map(row).collect::<Result<Vec<_>, _>>()))
            .collect();
        let mut depths = Vec::with_capacity(exons.len());
        for handle in handles {
            depths.extend(handle.join().unwrap_or_else(|_| Err(FAILED.to_owned()))?);
        }
        Ok::<_, String>(depths)
    })?;
    Ok(Depths {
        exons,
        found,
        rows: depths,
    })
}

#[cfg(test)]
mod tests {
    use genie_core::{Feature, Region, Strand};

    use super::{Depth, exons};

    #[test]
    fn exons_of_a_transcript_are_its_coding_parts() {
        let blocks = vec![
            Region::between(100, 200),
            Region::between(300, 400),
            Region::between(500, 600),
        ];
        let gene = |strand| {
            Feature::new("GENE1", Region::between(100, 600), strand).with_blocks(blocks.clone())
        };
        let coding = |strand| gene(strand).with_coding(Some(Region::between(350, 560)));
        assert_eq!(
            exons(&coding(Strand::Forward)),
            [
                (Region::between(350, 400), Some(2)),
                (Region::between(500, 560), Some(3))
            ]
        );
        assert_eq!(
            exons(&coding(Strand::Reverse)),
            [
                (Region::between(350, 400), Some(2)),
                (Region::between(500, 560), Some(1))
            ]
        );
        let all = gene(Strand::Forward).with_coding(None);
        assert_eq!(exons(&all).len(), 3);
        let plain = Feature::new("target", Region::between(5, 9), Strand::Unknown);
        assert_eq!(exons(&plain), [(Region::between(5, 9), None)]);
    }

    #[test]
    fn depths_count_the_bases_under_each_cutoff() {
        let depth = Depth::of([0, 9, 10, 19, 20, 200].into_iter()).unwrap();
        assert_eq!(depth.below, [2, 4, 5, 5]);
        assert!((depth.mean - 43.0).abs() < 1e-9);
        assert_eq!(Depth::of(std::iter::empty()), None);
    }
}
