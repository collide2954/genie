//! The data of a track for the circular view. A track has a ring with its values or its features.
//! The structural variants of a variant track are links between two places, as the links of a BEDPE
//! file.

use std::collections::HashSet;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};

use genie_core::interaction::Interaction;
use genie_core::signal::Summary;
use genie_core::variant::{Sv, Variant};
use genie_core::{Feature, Hue, Region};
use genie_render::circle::{Bar, Block, Data, Ring};
use genie_render::scene::Paint;

use super::around::Input;
use super::listing::{STOPPED, within};
use super::{Content, Job as Load, Keep};
use crate::reference::Reference;

/// The most features that show with their shapes. More of them show as a density.
const MOST_FEATURES: usize = 3_000;
/// The most links of a track. The strongest or the first ones show.
pub const MOST_LINKS: usize = 2_000;
/// The values around a circle, for the density of features and for the coverage of loaded reads.
const BINS: u64 = 1_000;
/// The bases of a contig that genie looks for structural variants in at one time.
const PIECE: u64 = 20_000_000;
/// The largest file on a server that genie reads for its structural variants.
const REMOTE_LIMIT: u64 = 8 << 20;
/// The share of the values that a ring shows in full height or less. The highest values, for
/// example at a centromere, are cut.
const FULL: f64 = 0.99;

/// A link between two places, with the places in the contigs of the circle.
#[derive(Debug, Clone, PartialEq)]
pub struct Link {
    pub ends: [(usize, u64); 2],
    /// The kind of the link, for example "Deletion", or nothing for a link of a BEDPE file.
    pub kind: Option<&'static str>,
    pub name: String,
    pub paint: Paint,
}

/// What a track gives to the circle.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Part {
    pub ring: Option<Ring>,
    /// The value of a bar of the full height.
    pub top: Option<f32>,
    pub links: Vec<Link>,
    /// Whether the track has more links than the ones here.
    pub more: bool,
}

/// What the reading of a track needs.
#[derive(Debug)]
pub struct Job {
    pub hue: Hue,
    /// The load of each contig of the circle, with the place of the contig in the assembly.
    pub loads: Vec<(usize, Option<Load>)>,
    /// The file and the filter of a variant track.
    pub variants: Option<(Input, Keep)>,
    pub reference: Arc<Reference>,
}

fn bars(contig: usize, summaries: &[Summary]) -> impl Iterator<Item = Bar> {
    let known = summaries.iter().filter(|summary| summary.count > 0);
    known.map(move |summary| Bar {
        contig,
        span: summary.span,
        value: (summary.sum / f64::from(summary.count)) as f32,
    })
}

/// The number of some places in each bin of a contig.
fn density(contig: usize, length: u64, places: impl Iterator<Item = u64>, bin: u64) -> Vec<Bar> {
    let mut counts = vec![0_u32; length.div_ceil(bin).max(1) as usize];
    for place in places {
        let last = counts.len() - 1;
        counts[((place / bin) as usize).min(last)] += 1;
    }
    let counts = counts.into_iter().enumerate();
    counts
        .filter(|(_, count)| *count > 0)
        .map(|(index, count)| {
            let start = index as u64 * bin;
            Bar {
                contig,
                span: Region::between(start, (start + bin).min(length)),
                value: count as f32,
            }
        })
        .collect()
}

/// The features of a contig, one for each name and place. The transcripts of a gene, and the gene
/// and its coding part in a GenBank file, are at one place.
fn blocks(contig: usize, features: &[Feature]) -> Vec<Block> {
    let mut order: Vec<&Feature> = features.iter().collect();
    order.sort_by_key(|feature| std::cmp::Reverse(feature.span().len()));
    let mut found: Vec<(Block, Region)> = Vec::new();
    for feature in order {
        let same = |(block, span): &(Block, Region)| {
            let near = span.overlaps(feature.span()) && block.strand == feature.strand();
            near && block.name == feature.name()
        };
        if !found.iter().any(same) {
            let block = Block {
                contig,
                parts: feature.blocks().to_vec(),
                strand: feature.strand(),
                name: feature.name().to_owned(),
                color: feature.color(),
            };
            found.push((block, feature.span()));
        }
    }
    found.sort_by_key(|(_, span)| span.start());
    found.into_iter().map(|(block, _)| block).collect()
}

/// The structural variants between places of the circle. `slot` gives the place in the circle of a
/// contig by its name. The two records of a pair of breakends are one link.
fn structures<'a>(
    contig: usize,
    variants: impl Iterator<Item = &'a Variant>,
    slot: &dyn Fn(&str) -> Option<usize>,
    seen: &mut HashSet<[(usize, u64); 2]>,
) -> Vec<Link> {
    let mut found = Vec::new();
    for variant in variants {
        let Some(structure) = &variant.structure else {
            continue;
        };
        let own = (contig, variant.span.start());
        let (kind, other, paint) = match structure.kind {
            Sv::Deletion => ("Deletion", None, Paint::Hue(Hue::Blue)),
            Sv::Duplication => ("Duplication", None, Paint::Hue(Hue::Vermillion)),
            Sv::Inversion => ("Inversion", None, Paint::Hue(Hue::Orange)),
            Sv::Breakend => {
                let mate = structure.mate.as_ref();
                let mate = mate.and_then(|(name, position)| Some((slot(name)?, *position)));
                let Some(mate) = mate else {
                    continue;
                };
                ("Breakend", Some(mate), Paint::Hue(Hue::Purple))
            }
            Sv::Insertion | Sv::CopyNumber | Sv::Complex => continue,
        };
        let mut ends = [own, other.unwrap_or((contig, variant.span.end()))];
        ends.sort_unstable();
        if ends[0] != ends[1] && seen.insert(ends) {
            found.push(Link {
                ends,
                kind: Some(kind),
                name: variant.id.clone(),
                paint,
            });
        }
    }
    found
}

/// The links of a BEDPE file from a contig, with their strengths. A link to another contig comes
/// from the contig with the lower number in the circle.
fn interactions(
    contig: usize,
    links: &[Interaction],
    slot: &dyn Fn(&str) -> Option<usize>,
    hue: Hue,
) -> Vec<(f64, Link)> {
    let middle = |region: Region| region.start() + region.len() / 2;
    let found = links.iter().filter_map(|link| {
        let far = match &link.elsewhere {
            None => contig,
            Some(name) => slot(name).filter(|other| *other > contig)?,
        };
        let link_of = Link {
            ends: [(contig, middle(link.near)), (far, middle(link.far))],
            kind: None,
            name: link.name.clone(),
            paint: link.color.map_or(Paint::Hue(hue), Paint::Rgb),
        };
        Some((link.value.unwrap_or(0.0), link_of))
    });
    found.collect()
}

/// Scales the values so that nearly all of them are from 0 to 1, and gives the value of 1.
fn scaled(bars: &mut [Bar]) -> Option<f32> {
    let mut values: Vec<f32> = bars.iter().map(|bar| bar.value.abs()).collect();
    values.sort_by(f32::total_cmp);
    let place = (values.len() as f64 * FULL).ceil() as usize;
    let top = *values.get(place.checked_sub(1)?)?;
    let top = Some(top).filter(|top| *top > 0.0)?;
    for bar in bars {
        bar.value = (bar.value.abs() / top).min(1.0);
    }
    Some(top)
}

/// Reads a track for the contigs of a circle.
pub fn read(job: &Job, stop: &AtomicBool) -> Result<Part, String> {
    let assembly = &job.reference.assembly;
    let lengths: Vec<u64> = (job.loads.iter())
        .map(|(contig, _)| assembly.contigs()[*contig].length)
        .collect();
    let bin = (lengths.iter().sum::<u64>() / BINS).max(1);
    let slot = |name: &str| {
        let found = assembly.find(name)?;
        job.loads.iter().position(|(contig, _)| *contig == found)
    };
    let (mut values, mut features) = (Vec::new(), Vec::new());
    let mut links = Vec::new();
    for (index, (_, load)) in job.loads.iter().enumerate() {
        if stop.load(Ordering::Relaxed) {
            return Err(STOPPED.to_owned());
        }
        let Some(load) = load else {
            continue;
        };
        let length = lengths[index];
        let loaded = load.load(&job.reference, Region::between(0, length))?;
        match &loaded.content {
            Content::Signal(data) => values.extend(bars(index, &data.summaries)),
            Content::Features(annotation) => features.push((index, annotation.features.clone())),
            Content::Variants(calls) => {
                let places = calls.variants.iter().map(|variant| variant.span.start());
                values.extend(density(index, length, places, bin));
            }
            Content::Reads(pile) => {
                let windows = (0..length).step_by(bin as usize);
                values.extend(windows.map(|start| {
                    let end = (start + bin).min(length);
                    let sum: u64 = (start..end)
                        .map(|at| u64::from(pile.coverage.depth(at)))
                        .sum();
                    Bar {
                        contig: index,
                        span: Region::between(start, end),
                        value: (sum as f64 / (end - start) as f64) as f32,
                    }
                }));
            }
            Content::Links(own) => links.extend(interactions(index, own, &slot, job.hue)),
            _ => {}
        }
    }
    let count: usize = features.iter().map(|(_, features)| features.len()).sum();
    let shapes = (1..=MOST_FEATURES).contains(&count) && values.is_empty();
    if !shapes {
        for (index, features) in &features {
            let places = features.iter().map(|feature| feature.span().start());
            values.extend(density(*index, lengths[*index], places, bin));
        }
    }
    let top = scaled(&mut values);
    let data = if shapes {
        let blocks = features.iter().flat_map(|(index, own)| blocks(*index, own));
        Some(Data::Features(blocks.collect()))
    } else {
        top.is_some().then_some(Data::Values(values))
    };
    links.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut links: Vec<Link> = links.into_iter().map(|(_, link)| link).collect();
    links.extend(variant_links(job, &lengths, &slot, stop)?);
    let more = links.len() > MOST_LINKS;
    links.truncate(MOST_LINKS);
    Ok(Part {
        ring: data.map(|data| Ring { hue: job.hue, data }),
        top,
        links,
        more,
    })
}

/// The structural variants of a variant track that pass its filter. A large file on a server is not
/// read.
fn variant_links(
    job: &Job,
    lengths: &[u64],
    slot: &dyn Fn(&str) -> Option<usize>,
    stop: &AtomicBool,
) -> Result<Vec<Link>, String> {
    let Some((input, keep)) = &job.variants else {
        return Ok(Vec::new());
    };
    let data = input.source.data();
    if data.is_remote() && data.size().is_ok_and(|size| size > REMOTE_LIMIT) {
        return Ok(Vec::new());
    }
    let mut seen = HashSet::new();
    let mut found = Vec::new();
    for (index, (contig, _)) in job.loads.iter().enumerate() {
        let mut start = 0;
        while start < lengths[index] {
            if stop.load(Ordering::Relaxed) {
                return Err(STOPPED.to_owned());
            }
            let piece = Region::between(start, (start + PIECE).min(lengths[index]));
            let variants = within((input, keep), *contig, piece)?;
            found.extend(structures(index, variants.iter(), slot, &mut seen));
            if found.len() > MOST_LINKS {
                return Ok(found);
            }
            start = piece.end();
        }
    }
    Ok(found)
}

#[cfg(test)]
mod tests {
    use genie_core::interaction::Interaction;
    use genie_core::signal::Summary;
    use genie_core::{Feature, Hue, Region, Strand};

    use super::{bars, blocks, density, interactions, scaled};

    #[test]
    fn values_are_the_means_and_nearly_all_fit() {
        let summary = |start, count, sum| Summary {
            count,
            sum,
            ..Summary::single(Region::between(start, start + 10), 0.0)
        };
        let summaries = [summary(0, 4, 8.0), summary(10, 0, 0.0), summary(20, 2, 1.0)];
        let found: Vec<(u64, f32)> = bars(0, &summaries)
            .map(|bar| (bar.span.start(), bar.value))
            .collect();
        assert_eq!(found, [(0, 2.0), (20, 0.5)]);
        // One value of 200 is much higher than the others, and it is cut.
        let mut many = density(0, 2_000, (0..200).map(|at| at * 10), 10);
        many[7].value = 1_000.0;
        assert_eq!(scaled(&mut many), Some(1.0));
        assert!(many.iter().all(|bar| (bar.value - 1.0).abs() < 1e-6));
        assert_eq!(scaled(&mut []), None);
    }

    #[test]
    fn a_density_counts_the_places_of_each_bin() {
        let found = density(3, 95, [0, 9, 10, 94, 200].into_iter(), 10);
        let shown: Vec<(u64, u64, f32)> = (found.iter())
            .map(|bar| (bar.span.start(), bar.span.end(), bar.value))
            .collect();
        assert_eq!(shown, [(0, 10, 2.0), (10, 20, 1.0), (90, 95, 2.0)]);
        assert_eq!(found[0].contig, 3);
    }

    /// The gene and its coding part in a GenBank file are one feature, and the longer one shows.
    #[test]
    fn features_with_one_name_at_one_place_show_one_time() {
        let feature = |name: &str, start, end, strand| {
            Feature::new(name, Region::between(start, end), strand)
        };
        let found = blocks(
            0,
            &[
                feature("bla", 110, 190, Strand::Forward),
                feature("bla", 100, 200, Strand::Forward),
                feature("bla", 100, 200, Strand::Reverse),
                feature("bla", 700, 800, Strand::Forward),
                feature("ori", 300, 400, Strand::Unknown),
            ],
        );
        let names: Vec<(&str, u64)> = (found.iter())
            .map(|block| (block.name.as_str(), block.parts[0].start()))
            .collect();
        assert_eq!(
            names,
            [("bla", 100), ("bla", 100), ("ori", 300), ("bla", 700)]
        );
    }

    /// A link between two contigs comes from the contig with the lower number. A link to a contig
    /// that is not in the circle does not show.
    #[test]
    fn links_between_contigs_show_one_time() {
        let link = |elsewhere: Option<&str>| {
            let mut link = Interaction::new(
                Region::between(100, 200),
                Region::between(500, 700),
                elsewhere.map(str::to_owned),
            );
            link.value = Some(3.0);
            link
        };
        let slot = |name: &str| ["chr1", "chr2"].iter().position(|known| *known == name);
        let links = [link(None), link(Some("chr2")), link(Some("chrUn"))];
        let found = interactions(0, &links, &slot, Hue::Green);
        let ends: Vec<[(usize, u64); 2]> = found.iter().map(|(_, link)| link.ends).collect();
        assert_eq!(ends, [[(0, 150), (0, 600)], [(0, 150), (1, 600)]]);
        assert_eq!(
            interactions(1, &[link(Some("chr1"))], &slot, Hue::Green),
            []
        );
    }
}
