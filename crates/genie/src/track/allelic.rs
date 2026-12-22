//! The expression of the two alleles of genes, from the reads of an RNA track and the heterozygous
//! SNVs of a sample. The reading finds the SNVs in the exons of each gene. Then threads count the
//! reads with each allele.

use std::collections::{BTreeMap, HashMap};
use std::num::NonZeroUsize;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::thread;

use genie_core::allelic::{Basis, Counts, LEAST_READS, Site, Tally, adjusted};
use genie_core::variant::{Call, Variant};
use genie_core::{Feature, Region};

use super::around::{Input, Progress};
use super::exons::{Wanted, wanted_features};
use super::listing::{STOPPED, within};
use super::{Content, Format, Job as Load, Keep};
use crate::reference::Reference;

/// The bases of a contig that genie looks for SNVs in at one time.
const PIECE: u64 = 5_000_000;
/// The genes that the threads read between two reports of progress.
const REPORT: usize = 50;
const THREADS: usize = 8;
const FAILED: &str = "A thread that counted reads stopped with a fault.";

/// The tracks and the choices of a table.
#[derive(Debug)]
pub struct Job {
    pub wanted: Wanted,
    pub variants: Input,
    /// The filter of the variant track.
    pub keep: Keep,
    /// The sample of the variant track, by its place in the file.
    pub sample: usize,
    /// The load of the reads for each contig of the assembly.
    pub reads: Vec<Option<Load>>,
    pub reference: Arc<Reference>,
}

/// The reads of the two alleles of a gene.
#[derive(Debug, Clone, PartialEq)]
pub struct Gene {
    pub contig: usize,
    pub span: Region,
    pub name: String,
    /// The number of its heterozygous SNVs that have reads.
    pub snvs: usize,
    /// The place of the SNV that the counts are of. Without one, they are of the two haplotypes.
    pub at: Option<u64>,
    pub counts: Counts,
    pub p: f64,
    /// The p after the correction for the number of genes.
    pub adjusted: f64,
}

/// The reads of the two alleles of a heterozygous SNV.
#[derive(Debug, Clone, PartialEq)]
pub struct Snv {
    pub contig: usize,
    pub position: u64,
    pub id: String,
    pub bases: [u8; 2],
    pub gene: String,
    pub counts: Counts,
    pub p: f64,
}

/// The genes and the SNVs with enough reads.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Expression {
    pub genes: Vec<Gene>,
    pub snvs: Vec<Snv>,
    /// The genes that have a heterozygous SNV in an exon.
    pub found: usize,
    /// The share of the reference allele in all reads over the SNVs. It is near a half when the
    /// aligner treats the two alleles the same.
    pub reference: Option<f64>,
}

/// A gene with the exons of all its transcripts.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Locus {
    name: String,
    span: Region,
    /// The exons without overlaps, in the order of their places.
    exons: Vec<Region>,
}

/// A heterozygous SNV with its ID.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Het {
    site: Site,
    id: String,
}

/// The genes of some features. The features with one name that overlap are one gene.
fn loci(features: &[Feature]) -> Vec<Locus> {
    let mut named: BTreeMap<&str, Vec<&Feature>> = BTreeMap::new();
    for feature in features {
        named.entry(feature.name()).or_default().push(feature);
    }
    let mut found: Vec<Locus> = Vec::new();
    for (name, mut features) in named {
        features.sort_by_key(|feature| feature.span().start());
        let first = found.len();
        for feature in features {
            let own = found[first..].last_mut();
            match own.filter(|locus| locus.span.overlaps(feature.span())) {
                Some(locus) => {
                    locus.span = locus.span.hull(feature.span());
                    locus.exons.extend(feature.blocks());
                }
                None => found.push(Locus {
                    name: name.to_owned(),
                    span: feature.span(),
                    exons: feature.blocks().to_vec(),
                }),
            }
        }
    }
    for locus in &mut found {
        locus.exons.sort_by_key(|exon| exon.start());
        let mut joined: Vec<Region> = Vec::new();
        for exon in &locus.exons {
            match joined.last_mut() {
                Some(last) if exon.start() <= last.end() => *last = last.hull(*exon),
                _ => joined.push(*exon),
            }
        }
        locus.exons = joined;
    }
    found.sort_by_key(|locus| (locus.span.start(), locus.span.end()));
    found
}

/// The bases of a heterozygous SNV of a sample with two alleles, or nothing for other variants.
fn het(variant: &Variant, sample: usize) -> Option<[u8; 2]> {
    let [alternate] = variant.alternates.as_slice() else {
        return None;
    };
    let base = |allele: &str| match allele.as_bytes() {
        [base] => Some(base.to_ascii_uppercase()).filter(|base| b"ACGT".contains(base)),
        _ => None,
    };
    if variant.calls.get(sample) != Some(&Call::Het) {
        return None;
    }
    Some([base(&variant.reference)?, base(alternate)?])
}

/// The parts of a contig to look for SNVs in. With names of genes, they are the genes. Else they
/// are pieces from the first gene to the last one.
fn pieces(loci: &[Locus], named: bool) -> Vec<Region> {
    if named {
        return loci.iter().map(|locus| locus.span).collect();
    }
    let hull = loci.iter().map(|locus| locus.span).reduce(Region::hull);
    let Some(hull) = hull else {
        return Vec::new();
    };
    let count = hull.len().div_ceil(PIECE);
    let starts = (0..count).map(|piece| hull.start() + piece * PIECE);
    starts
        .map(|start| Region::between(start, (start + PIECE).min(hull.end())))
        .collect()
}

/// The heterozygous SNVs of the sample in the parts of a contig, in the order of their places. The
/// SNVs with a phased genotype have their phase set.
fn hets(
    job: &Job,
    contig: usize,
    pieces: &[Region],
    stop: &AtomicBool,
) -> Result<Vec<Het>, String> {
    let source = &job.variants.source;
    let name = job.variants.contigs.get(contig).and_then(Option::as_deref);
    let (Format::Variants(file), Some(name)) = (&source.format, name) else {
        return Ok(Vec::new());
    };
    let mut found: BTreeMap<u64, Het> = BTreeMap::new();
    for piece in pieces {
        if stop.load(Ordering::Relaxed) {
            return Err(STOPPED.to_owned());
        }
        let variants = within((&job.variants, &job.keep), contig, *piece)?;
        let own = variants
            .iter()
            .filter_map(|variant| Some((variant, het(variant, job.sample)?)));
        let mut own = own.peekable();
        if own.peek().is_none() {
            continue;
        }
        let phased = file.phased(source.data(), (name, *piece), job.sample)?;
        let phased = phased.unwrap_or_default().into_iter();
        let phased: HashMap<u64, (u64, [u8; 2])> = phased
            .map(|site| (site.position, (site.set, site.bases)))
            .collect();
        for (variant, bases) in own {
            let position = variant.span.start();
            let phase = phased.get(&position).and_then(|(set, haplotypes)| {
                let same = *haplotypes == bases;
                let other = *haplotypes == [bases[1], bases[0]];
                (same || other).then_some((*set, other))
            });
            let site = Site {
                position,
                bases,
                phase,
            };
            let id = variant.id.clone();
            found.entry(position).or_insert(Het { site, id });
        }
    }
    Ok(found.into_values().collect())
}

/// A gene with its SNVs.
struct Task {
    contig: usize,
    locus: Locus,
    hets: Vec<Het>,
}

/// The genes that have a heterozygous SNV in an exon.
fn gather(job: &Job, stop: &AtomicBool) -> Result<Vec<Task>, String> {
    let named = !job.wanted.genes.is_empty();
    let mut features: BTreeMap<usize, Vec<Feature>> = BTreeMap::new();
    for (contig, own) in wanted_features(&job.wanted, &job.reference, stop)? {
        features.entry(contig).or_default().extend(own);
    }
    let mut found = Vec::new();
    for (contig, features) in features {
        let loci = loci(&features);
        let hets = hets(job, contig, &pieces(&loci, named), stop)?;
        for locus in loci {
            let own: Vec<Het> = locus
                .exons
                .iter()
                .flat_map(|exon| {
                    let from = hets.partition_point(|het| het.site.position < exon.start());
                    let to = hets.partition_point(|het| het.site.position < exon.end());
                    hets[from..to].iter().cloned()
                })
                .collect();
            if !own.is_empty() {
                found.push(Task {
                    contig,
                    locus,
                    hets: own,
                });
            }
        }
    }
    Ok(found)
}

/// Counts the reads of a gene at its SNVs.
fn count(job: &Job, task: &Task, stop: &AtomicBool) -> Result<Tally, String> {
    let mut tally = Tally::new(task.hets.iter().map(|het| het.site).collect());
    let Some(load) = job.reads.get(task.contig).and_then(Option::as_ref) else {
        return Ok(tally);
    };
    for (index, het) in task.hets.iter().enumerate() {
        if stop.load(Ordering::Relaxed) {
            return Err(STOPPED.to_owned());
        }
        let position = het.site.position;
        let place = Region::between(position, position + 1);
        let loaded = load.load(&job.reference, place)?;
        if let Content::Reads(pile) = &loaded.content {
            for read in &pile.reads {
                tally.add(index, &read.alignment);
            }
        }
    }
    Ok(tally)
}

/// The gene and the SNVs of a task from its reads, without the correction of p.
fn results(task: &Task, tally: &Tally) -> (Option<Gene>, Vec<Snv>) {
    let snvs = task.hets.iter().enumerate().map(|(index, het)| {
        let counts = tally.at(index);
        Snv {
            contig: task.contig,
            position: het.site.position,
            id: het.id.clone(),
            bases: het.site.bases,
            gene: task.locus.name.clone(),
            counts,
            p: counts.p(),
        }
    });
    let snvs: Vec<Snv> = snvs.filter(|snv| snv.counts.total() > 0).collect();
    let gene = tally.balance().map(|(basis, counts)| Gene {
        contig: task.contig,
        span: task.locus.span,
        name: task.locus.name.clone(),
        snvs: snvs.len(),
        at: match basis {
            Basis::Haplotypes(..) => None,
            Basis::Site(site) => Some(task.hets[site].site.position),
        },
        counts,
        p: counts.p(),
        adjusted: 1.0,
    });
    (gene, snvs)
}

/// The table from the genes and the SNVs of all tasks.
fn table(results: Vec<(Option<Gene>, Vec<Snv>)>, found: usize) -> Expression {
    let (genes, snvs): (Vec<Option<Gene>>, Vec<Vec<Snv>>) = results.into_iter().unzip();
    let enough = |counts: Counts| counts.total() >= LEAST_READS;
    let mut genes: Vec<Gene> = genes.into_iter().flatten().collect();
    genes.retain(|gene| enough(gene.counts));
    let corrected = adjusted(&genes.iter().map(|gene| gene.p).collect::<Vec<_>>());
    for (gene, value) in genes.iter_mut().zip(corrected) {
        gene.adjusted = value;
    }
    let mut snvs: Vec<Snv> = snvs.into_iter().flatten().collect();
    // An SNV in two genes counts one time for the share of the reference allele.
    let mut places: HashMap<(usize, u64), Counts> = HashMap::new();
    for snv in &snvs {
        places.insert((snv.contig, snv.position), snv.counts);
    }
    let sum = |allele: usize| -> u64 {
        let counts = places.values();
        counts.map(|counts| u64::from(counts.0[allele])).sum()
    };
    let (reference, other) = (sum(0), sum(1));
    let all = reference + other;
    snvs.retain(|snv| enough(snv.counts));
    Expression {
        genes,
        snvs,
        found,
        reference: (all > 0).then(|| reference as f64 / all as f64),
    }
}

/// Finds the genes and counts the reads of their alleles. The progress goes to `report`.
pub fn read(
    job: &Job,
    stop: &AtomicBool,
    report: &(dyn Fn(Progress) + Sync),
) -> Result<Expression, String> {
    let tasks = gather(job, stop)?;
    report(Progress::Found(tasks.len(), tasks.len()));
    let done = AtomicUsize::new(0);
    let work = |task: &Task| -> Result<(Option<Gene>, Vec<Snv>), String> {
        let tally = count(job, task, stop)?;
        let count = done.fetch_add(1, Ordering::Relaxed) + 1;
        if count.is_multiple_of(REPORT) {
            report(Progress::Read(count));
        }
        Ok(results(task, &tally))
    };
    let threads = thread::available_parallelism().map_or(4, NonZeroUsize::get);
    let size = tasks.len().div_ceil(threads.min(THREADS)).max(1);
    let work = &work;
    let results = thread::scope(|scope| {
        let handles: Vec<_> = tasks
            .chunks(size)
            .map(|piece| scope.spawn(move || piece.iter().map(work).collect::<Result<Vec<_>, _>>()))
            .collect();
        let mut found = Vec::with_capacity(tasks.len());
        for handle in handles {
            found.extend(handle.join().unwrap_or_else(|_| Err(FAILED.to_owned()))?);
        }
        Ok::<_, String>(found)
    })?;
    Ok(table(results, tasks.len()))
}

#[cfg(test)]
mod tests {
    use genie_core::{Feature, Region, Strand};

    use super::{PIECE, loci, pieces};

    fn transcript(name: &str, exons: &[(u64, u64)]) -> Feature {
        let blocks: Vec<Region> = (exons.iter())
            .map(|(start, end)| Region::between(*start, *end))
            .collect();
        let span = Region::between(exons[0].0, exons[exons.len() - 1].1);
        Feature::new(name, span, Strand::Forward).with_blocks(blocks)
    }

    /// The transcripts of a gene give one gene with the exons of all of them. A gene of the same
    /// name at another place is a gene of its own.
    #[test]
    fn transcripts_of_a_gene_share_their_exons() {
        let found = loci(&[
            transcript("B", &[(500, 600)]),
            transcript("A", &[(100, 200), (300, 400)]),
            transcript("A", &[(150, 250), (300, 350), (420, 450)]),
            transcript("A", &[(5_000, 5_100)]),
        ]);
        let shown: Vec<(&str, Region, usize)> = (found.iter())
            .map(|locus| (locus.name.as_str(), locus.span, locus.exons.len()))
            .collect();
        assert_eq!(
            shown,
            [
                ("A", Region::between(100, 450), 3),
                ("B", Region::between(500, 600), 1),
                ("A", Region::between(5_000, 5_100), 1),
            ]
        );
        assert_eq!(found[0].exons[0], Region::between(100, 250));
        assert_eq!(pieces(&found, true).len(), 3);
        assert_eq!(pieces(&found, false), [Region::between(100, 5_100)]);
        let far = loci(&[
            transcript("A", &[(0, 10)]),
            transcript("B", &[(PIECE + 5, PIECE + 9)]),
        ]);
        let wanted = [Region::between(0, PIECE), Region::between(PIECE, PIECE + 9)];
        assert_eq!(pieces(&far, false), wanted);
        assert_eq!(pieces(&[], false), []);
    }
}
