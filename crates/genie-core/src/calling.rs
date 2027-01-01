//! Calls of small variants from the reads of a region. Each place gets the genotype that explains
//! its reads best, for a genome with two copies.

use std::collections::{BTreeMap, HashMap};

use crate::Region;
use crate::alignment::{Alignment, Op, REVERSE, partners};

/// The least quality of a base that counts. A read without qualities has this one.
const LEAST_QUALITY: u8 = 10;
pub(crate) const NO_QUALITY: u8 = 20;
/// The largest quality of a base. Errors of the sample and of the mapping make higher ones wrong.
pub(crate) const MOST_QUALITY: u8 = 40;
/// The least reads with another allele, and their least share, that make a place a candidate.
const LEAST_READS: u32 = 3;
const LEAST_SHARE: f64 = 0.12;
/// The largest chance that a base is wrong, which is the one of a base by accident.
pub(crate) const MOST_ERROR: f64 = 0.75;
/// The least chance of a variant in one copy before the reads. Half of it is the chance of the same
/// variant in both copies, and its square is the chance of two different ones.
pub(crate) const ONE_COPY: f64 = 1e-3;
/// The chance of an insertion or a deletion in one copy at a repeat, from its least number of
/// copies on. The first list is for a repeat of one base, the second for longer units. These are the
/// shares of the repeats of chromosome 1 with such a variant in one copy, in the confident regions
/// of the benchmark of HG002 of Genome in a Bottle, version 4.2.1.
const REPEATS: [(u32, &[f64]); 2] = [
    (6, &[0.0018, 0.0059, 0.018, 0.039, 0.075, 0.11, 0.14, 0.16]),
    (
        4,
        &[0.0032, 0.017, 0.042, 0.077, 0.13, 0.18, 0.25, 0.28, 0.30],
    ),
];
/// The chance that a read has a wrong insertion or deletion at a place without a repeat. It grows
/// by a factor for each copy of a repeat, up to the largest chance.
const GAP_ERROR: f64 = 0.01;
const GAP_GROWTH: f64 = 1.35;
pub(crate) const MOST_GAP_ERROR: f64 = 0.35;
/// The longest unit of a repeat that makes gaps more likely.
const UNIT: u64 = 6;
/// The quality and the depth under which a call is weak. In a long repeat, the genotype needs this
/// quality too.
const WEAK_QUALITY: f64 = 20.0;
const WEAK_DEPTH: u32 = 8;
/// The copies of a repeat from which a gap with an unsure genotype is weak.
const LONG_REPEAT: u32 = 9;
/// The chance of the strands of an allele under which they are out of balance.
const STRAND_CHANCE: f64 = 0.001;
/// The least reads of a haplotype, and their least share with one allele, that phase a call.
pub(crate) const PHASE_READS: u32 = 3;
pub(crate) const PHASE_SHARE: f64 = 0.8;

/// A reason to look at a call with care.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Doubt {
    /// The reads explain the reference almost as well.
    Quality,
    /// Few reads are at the place.
    Depth,
    /// The reads with the allele are on one strand, and the others are not.
    Strand,
    /// An insertion or a deletion in a long repeat, where sequencers make such errors, with a
    /// genotype that is not sure.
    Repeat,
}

impl Doubt {
    pub const ALL: [Self; 4] = [Self::Quality, Self::Depth, Self::Strand, Self::Repeat];

    /// The name in the FILTER column of a VCF file, and what it means.
    pub fn words(self) -> (&'static str, &'static str) {
        match self {
            Self::Quality => ("LowQual", "The quality is less than 20"),
            Self::Depth => ("LowDepth", "Fewer than 8 reads are at the place"),
            Self::Strand => ("StrandBias", "The reads with the allele are on one strand"),
            Self::Repeat => (
                "Repeat",
                "An insertion or a deletion in a long repeat, with a genotype quality under 20",
            ),
        }
    }
}

/// The reads with an allele. The two reads of a pair count as one where they overlap.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Count {
    /// On the forward and on the reverse strand.
    pub strands: [u32; 2],
    /// Of haplotype 1 and of haplotype 2.
    pub haplotypes: [u32; 2],
}

impl Count {
    pub fn reads(&self) -> u32 {
        self.strands[0] + self.strands[1]
    }
}

/// A variant with the genotype of the sample.
#[derive(Debug, Clone, PartialEq)]
pub struct Call {
    /// The place of the first base of the reference allele.
    pub position: u64,
    pub reference: String,
    pub alternates: Vec<String>,
    /// The alleles of the two copies, with 0 for the reference. With phased reads, the first one is
    /// of haplotype 1.
    pub genotype: [usize; 2],
    pub is_phased: bool,
    /// How sure the variant is, and how sure its genotype is, as -10 times the logarithm of the
    /// chance that it is wrong.
    pub quality: f64,
    pub genotype_quality: f64,
    /// All reads that show an allele of the call or another one.
    pub depth: u32,
    /// The reads of the reference and of each alternate allele.
    pub counts: Vec<Count>,
    pub doubts: Vec<Doubt>,
}

/// An insertion or a deletion at its leftmost place.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct Gap {
    /// The first base after the insertion, or the first deleted base.
    pub(crate) at: u64,
    pub(crate) deleted: u64,
    pub(crate) inserted: Vec<u8>,
}

/// The bases of the reference around the region.
pub(crate) struct Reference<'a> {
    pub(crate) bases: &'a [u8],
    pub(crate) start: u64,
}

impl Reference<'_> {
    pub(crate) fn base(&self, position: u64) -> Option<u8> {
        let index = usize::try_from(position.checked_sub(self.start)?).ok()?;
        self.bases.get(index).map(u8::to_ascii_uppercase)
    }

    pub(crate) fn text(&self, from: u64, to: u64) -> Option<String> {
        (from..to)
            .map(|position| self.base(position).map(char::from))
            .collect()
    }

    /// The gap at its leftmost place. In a repeat, a gap can stand at more than one place.
    pub(crate) fn leftmost(&self, mut gap: Gap) -> Gap {
        while let Some(before) = gap.at.checked_sub(1).and_then(|place| self.base(place)) {
            let last = match gap.inserted.last() {
                Some(last) => Some(*last),
                None => self.base(gap.at + gap.deleted - 1),
            };
            if last != Some(before) {
                break;
            }
            if let Some(last) = gap.inserted.pop() {
                gap.inserted.insert(0, last);
            }
            gap.at -= 1;
        }
        gap
    }

    /// How far to the right a gap at its leftmost place can move.
    pub(crate) fn reach(&self, gap: &Gap) -> u64 {
        let size = gap.deleted.max(gap.inserted.len() as u64);
        let unit = |index: u64| {
            let index = index % size;
            let inserted = gap.inserted.get(usize::try_from(index).ok()?).copied();
            inserted.or_else(|| self.base(gap.at + index))
        };
        let same = |index: &u64| {
            let base = self.base(gap.at + gap.deleted + index);
            base.is_some() && base == unit(*index)
        };
        (0..self.bases.len() as u64).take_while(same).count() as u64
    }

    /// The copies and the length of the unit of the repeat of short units at a place, for the unit
    /// with the most copies.
    pub(crate) fn repeat(&self, position: u64) -> (u32, u64) {
        let copies = |unit: u64| {
            let same = |index: &u64| {
                let base = self.base(position + index);
                base.is_some() && base == self.base(position + index + unit)
            };
            let run = (0..self.bases.len() as u64).take_while(same).count() as u64;
            u32::try_from(run / unit + 1).unwrap_or(u32::MAX)
        };
        let units = (1..=UNIT).rev().map(|unit| (copies(unit), unit));
        units.max_by_key(|(copies, _)| *copies).unwrap_or((1, 1))
    }
}

/// The chance of an insertion or a deletion in one copy of the genome at a repeat, before the reads.
pub(crate) fn variable((copies, unit): (u32, u64)) -> f64 {
    let (least, chances) = REPEATS[usize::from(unit > 1)];
    let index = copies.checked_sub(least).map(|index| index as usize);
    let chance = index.and_then(|index| chances.get(index).or(chances.last()));
    chance.copied().unwrap_or(ONE_COPY)
}

/// The chance that a read has a wrong insertion or deletion at a repeat of some copies.
pub(crate) fn gap_error(copies: u32) -> f64 {
    GAP_ERROR * GAP_GROWTH.powf(f64::from(copies.saturating_sub(1)))
}

/// The chance of a genotype before the reads, when `one` is the chance of a variant in one copy.
fn before(genotype: [usize; 2], one: f64) -> f64 {
    match genotype {
        [0, 0] => 1.0 - one * 1.5,
        [0, _] => one,
        [own, other] if own == other => one / 2.0,
        _ => one * one,
    }
}

/// What one read shows at a place, with the chance that it is wrong.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Seen {
    /// The place of the allele in the list, or nothing for another allele.
    pub(crate) allele: Option<usize>,
    pub(crate) error: f64,
    pub(crate) is_reverse: bool,
    pub(crate) haplotype: Option<usize>,
}

pub(crate) fn chance(quality: u8) -> f64 {
    10_f64.powf(-f64::from(quality) / 10.0)
}

/// The base of each read at a place, with the number of the read. The numbers go up.
type Pile = Vec<(usize, u8, Seen)>;

/// The other read of the pair of each read. The two show the same molecule, so they count one time
/// at a place that both have.
type Partners<'a> = &'a [Option<usize>];

/// The other read of a pair, when it comes before the read in the list.
fn earlier(partners: Partners<'_>, number: usize) -> Option<usize> {
    partners[number].filter(|other| *other < number)
}

/// Adds the base of a read to a pile. If the other read of the pair has the same base, the better
/// one of the two stays. If it has another base, the pair does not show which one is right, and
/// both go away.
fn put(pile: &mut Pile, (number, partner): (usize, Option<usize>), base: u8, seen: Seen) {
    let other = partner.and_then(|other| pile.binary_search_by_key(&other, |one| one.0).ok());
    match other {
        None => pile.push((number, base, seen)),
        Some(at) if pile[at].1 == base => pile[at].2.error = pile[at].2.error.min(seen.error),
        Some(at) => {
            pile.remove(at);
        }
    }
}

fn haplotype(read: &Alignment) -> Option<usize> {
    match read.tags.phase {
        Some(1) => Some(0),
        Some(2) => Some(1),
        _ => None,
    }
}

/// Whether a quality is too low for a call without care.
pub(crate) fn is_weak(quality: f64) -> bool {
    quality < WEAK_QUALITY
}

/// Goes along a read. `base` gets the place, the base and the quality of each aligned base with
/// enough quality. `gap` gets each insertion and deletion where the aligner put it.
pub(crate) fn walk(read: &Alignment, mut base: impl FnMut(u64, u8, u8), mut gap: impl FnMut(Gap)) {
    let (mut at, mut index) = (read.start, 0_usize);
    for &(op, length) in &read.cigar {
        let (size, count) = (u64::from(length), length as usize);
        match op {
            Op::Match | Op::Equal | Op::Diff => {
                let bases = read.bases.get(index..index + count).unwrap_or_default();
                for (position, (own, place)) in (at..).zip(bases.iter().zip(index..)) {
                    let quality = read.qualities.get(place).copied().unwrap_or(NO_QUALITY);
                    if quality >= LEAST_QUALITY {
                        base(position, own.to_ascii_uppercase(), quality);
                    }
                }
                at += size;
                index += count;
            }
            Op::Insertion => {
                if let Some(bases) = read.bases.get(index..index + count) {
                    gap(Gap {
                        at,
                        deleted: 0,
                        inserted: bases.to_ascii_uppercase(),
                    });
                }
                index += count;
            }
            Op::Deletion => {
                gap(Gap {
                    at,
                    deleted: size,
                    inserted: Vec::new(),
                });
                at += size;
            }
            Op::SoftClip => index += count,
            Op::Skip => at += size,
            Op::HardClip | Op::Padding => {}
        }
    }
}

/// The place of a base in the order A, C, G and T, or 4 for another one.
fn code(base: u8) -> usize {
    b"ACGT".iter().position(|known| *known == base).unwrap_or(4)
}

/// The reads at each place where enough of them have another base than the reference.
fn piles(
    (reads, partners): (&[&Alignment], Partners<'_>),
    reference: &Reference<'_>,
    region: Region,
) -> BTreeMap<u64, Pile> {
    let place = |position: u64| usize::try_from(position.checked_sub(region.start())?).ok();
    let mut counts = vec![[0_u32; 5]; usize::try_from(region.len()).unwrap_or(0)];
    for read in reads {
        let add = |position, base, _| {
            if let Some(count) = place(position).and_then(|place| counts.get_mut(place)) {
                count[code(base)] += 1;
            }
        };
        walk(read, add, |_| {});
    }
    // Pairs count twice here. The depth can then be two times the one of the molecules.
    let times = if partners.iter().any(Option::is_some) {
        2
    } else {
        1
    };
    let differs = |(position, count): &(u64, &[u32; 5])| {
        let own = reference.base(*position).map_or(4, code);
        let depth: u32 = count.iter().sum();
        let others = count[..4]
            .iter()
            .enumerate()
            .filter(|(base, _)| *base != own);
        others
            .map(|(_, count)| *count)
            .any(|count| is_enough(count, depth as usize / times))
    };
    let places = (region.start()..).zip(&counts).filter(differs);
    let mut piles: BTreeMap<u64, Pile> = places
        .map(|(position, _)| (position, Pile::new()))
        .collect();
    let wanted: Vec<u64> = piles.keys().copied().collect();
    for (number, read) in reads.iter().enumerate() {
        let partner = earlier(partners, number);
        let first = wanted.partition_point(|position| *position < read.start);
        let mut next = wanted[first..].iter().copied().peekable();
        let mapped = chance(read.mapq);
        let (is_reverse, haplotype) = (read.has(REVERSE), haplotype(read));
        let add = |position, base, quality: u8| {
            while next.next_if(|wanted| *wanted < position).is_some() {}
            if next.next_if_eq(&position).is_none() {
                return;
            }
            let error = chance(quality.min(MOST_QUALITY)) + mapped;
            let seen = Seen {
                allele: None,
                error: error.min(MOST_ERROR),
                is_reverse,
                haplotype,
            };
            let pile = piles.entry(position).or_default();
            put(pile, (number, partner), base, seen);
        };
        walk(read, add, |_| {});
    }
    piles
}

/// The gaps of each read at their leftmost places, and the number of reads with each gap that is
/// in the region.
fn gaps(
    (reads, partners): (&[&Alignment], Partners<'_>),
    reference: &Reference<'_>,
    region: Region,
) -> (Vec<Vec<Gap>>, BTreeMap<Gap, u32>) {
    let own = reads.iter().map(|read| {
        let mut own = Vec::new();
        walk(read, |_, _, _| {}, |gap| own.push(reference.leftmost(gap)));
        own
    });
    let own: Vec<Vec<Gap>> = own.collect();
    let mut counts: BTreeMap<Gap, u32> = BTreeMap::new();
    for (number, gaps) in own.iter().enumerate() {
        let other = earlier(partners, number).map(|other| &own[other]);
        for gap in gaps {
            let is_counted = other.is_some_and(|other| other.contains(gap));
            if region.start() <= gap.at && gap.at < region.end() && !is_counted {
                *counts.entry(gap.clone()).or_default() += 1;
            }
        }
    }
    (own, counts)
}

/// The chance of what the reads show for a genotype, as a natural logarithm.
pub(crate) fn likelihood(seen: &[Seen], genotype: [usize; 2], others: f64) -> f64 {
    let of = |one: &Seen, allele: usize| match one.allele {
        Some(own) if own == allele => 1.0 - one.error,
        _ => one.error / others,
    };
    let chances = seen.iter().map(|one| {
        let both = genotype.map(|allele| of(one, allele));
        (f64::midpoint(both[0], both[1])).max(1e-12).ln()
    });
    chances.sum()
}

/// The genotype that explains the reads best, with the quality of the variant and of the genotype.
/// `one` is the chance of a variant in one copy before the reads.
fn genotype(seen: &[Seen], alleles: usize, others: f64, one: f64) -> ([usize; 2], f64, f64) {
    let mut all: Vec<([usize; 2], f64)> = Vec::new();
    for first in 0..alleles {
        for second in first..alleles {
            let genotype = [first, second];
            let before = before(genotype, one).ln();
            all.push((genotype, likelihood(seen, genotype, others) + before));
        }
    }
    let most = all.iter().map(|(_, value)| *value).fold(f64::MIN, f64::max);
    let sum: f64 = all.iter().map(|(_, value)| (value - most).exp()).sum();
    let share = |value: f64| (value - most).exp() / sum;
    let quality = |wrong: f64| -10.0 * wrong.max(1e-99).log10();
    let best = all
        .iter()
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .map_or([0, 0], |best| best.0);
    let wrong = all.iter().filter(|(genotype, _)| *genotype != best);
    (
        best,
        quality(share(all[0].1)),
        quality(wrong.map(|(_, value)| share(*value)).sum()),
    )
}

/// The chance that the reads of an allele are on their strands by accident, when the other reads
/// are on theirs. This is the two-sided exact test of Fisher.
pub(crate) fn strands(allele: [u32; 2], other: [u32; 2]) -> f64 {
    use crate::depth::ln_gamma;
    let ln = |count: u32| ln_gamma(f64::from(count) + 1.0);
    let (rows, total) = (
        [allele[0] + allele[1], other[0] + other[1]],
        allele[0] + allele[1] + other[0] + other[1],
    );
    let forward = allele[0] + other[0];
    let fixed = ln(rows[0]) + ln(rows[1]) + ln(forward) + ln(total - forward) - ln(total);
    let of = |count: u32| {
        let rest = forward - count;
        (fixed - ln(count) - ln(rows[0] - count) - ln(rest) - ln(rows[1] - rest)).exp()
    };
    let own = of(allele[0]);
    let least = forward.saturating_sub(rows[1]);
    let all = (least..=forward.min(rows[0])).map(of);
    all.filter(|chance| *chance <= own * (1.0 + 1e-7))
        .sum::<f64>()
        .min(1.0)
}

/// Whether a chance of the strands is too small for an accident.
fn is_rare(chance: f64) -> bool {
    chance < STRAND_CHANCE
}

/// Whether all reads of an allele are on one strand, and the reads of the other alleles are not.
pub(crate) fn is_biased(counts: &[[u32; 2]], allele: usize) -> bool {
    let others = counts.iter().enumerate();
    let others = others.filter(|(other, _)| *other != allele);
    let others = others.fold([0, 0], |sum: [u32; 2], (_, count)| {
        [sum[0] + count[0], sum[1] + count[1]]
    });
    let own = counts[allele];
    own.contains(&0) && is_rare(strands(own, others))
}

/// The place of a call and the texts of its alleles, with the reference first.
struct Place {
    position: u64,
    alleles: Vec<String>,
    /// The copies and the length of the unit of the repeat at an insertion or a deletion.
    repeat: Option<(u32, u64)>,
}

/// Makes a call from what the reads show, when the best genotype has a variant.
fn call(place: &Place, seen: &[Seen], others: f64) -> Option<Call> {
    let one = place.repeat.map_or(ONE_COPY, variable);
    let (genotype, quality, genotype_quality) = genotype(seen, place.alleles.len(), others, one);
    if genotype == [0, 0] {
        return None;
    }
    let mut counts = vec![Count::default(); place.alleles.len()];
    for one in seen {
        if let Some(allele) = one.allele {
            counts[allele].strands[usize::from(one.is_reverse)] += 1;
            if let Some(haplotype) = one.haplotype {
                counts[allele].haplotypes[haplotype] += 1;
            }
        }
    }
    // Alleles that the genotype does not have go away.
    let kept: Vec<usize> = (0..counts.len())
        .filter(|allele| *allele == 0 || genotype.contains(allele))
        .collect();
    let mut genotype =
        genotype.map(|allele| kept.iter().position(|one| *one == allele).unwrap_or(0));
    let counts: Vec<Count> = kept.iter().map(|allele| counts[*allele]).collect();
    let texts: Vec<String> = kept
        .iter()
        .map(|allele| place.alleles[*allele].clone())
        .collect();
    let ordered = phased(&counts, genotype);
    genotype = ordered.unwrap_or(genotype);
    let depth = u32::try_from(seen.len()).unwrap_or(u32::MAX);
    let own: Vec<[u32; 2]> = counts.iter().map(|count| count.strands).collect();
    let has = |doubt: Doubt| match doubt {
        Doubt::Quality => is_weak(quality),
        Doubt::Depth => depth < WEAK_DEPTH,
        Doubt::Strand => (1..own.len()).any(|allele| is_biased(&own, allele)),
        Doubt::Repeat => {
            is_weak(genotype_quality)
                && place
                    .repeat
                    .is_some_and(|(copies, _)| copies >= LONG_REPEAT)
        }
    };
    let doubts = Doubt::ALL.into_iter().filter(|doubt| has(*doubt)).collect();
    let mut texts = texts.into_iter();
    Some(Call {
        position: place.position,
        reference: texts.next()?,
        alternates: texts.collect(),
        genotype,
        is_phased: ordered.is_some(),
        quality,
        genotype_quality,
        depth,
        counts,
        doubts,
    })
}

/// The genotype in the order of the haplotypes, when the reads of each haplotype agree.
fn phased(counts: &[Count], genotype: [usize; 2]) -> Option<[usize; 2]> {
    if genotype[0] == genotype[1] {
        return None;
    }
    let share = |haplotype: usize, allele: usize| {
        let all: u32 = counts.iter().map(|count| count.haplotypes[haplotype]).sum();
        let own = counts[allele].haplotypes[haplotype];
        all >= PHASE_READS && f64::from(own) >= PHASE_SHARE * f64::from(all)
    };
    let [one, other] = genotype;
    [[one, other], [other, one]]
        .into_iter()
        .find(|[first, second]| share(0, *first) && share(1, *second))
}

/// Whether enough reads have an allele for a closer look.
pub(crate) fn is_enough(count: u32, depth: usize) -> bool {
    count >= LEAST_READS && f64::from(count) >= LEAST_SHARE * depth as f64
}

/// The alleles with enough reads, the most frequent ones first. A genome with two copies has two.
pub(crate) fn candidates<T: Clone + Ord>(counts: &[(T, u32)], depth: usize) -> Vec<T> {
    let mut found: Vec<&(T, u32)> = counts
        .iter()
        .filter(|(_, count)| is_enough(*count, depth))
        .collect();
    found.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    found
        .into_iter()
        .take(2)
        .map(|(allele, _)| allele.clone())
        .collect()
}

/// The substitutions at a place.
fn substitution(position: u64, pile: &Pile, reference: &Reference<'_>) -> Option<Call> {
    let own = reference
        .base(position)
        .filter(|base| b"ACGT".contains(base))?;
    let counts = b"ACGT".iter().filter(|base| **base != own).map(|base| {
        let count = pile.iter().filter(|(_, other, _)| other == base).count();
        (*base, u32::try_from(count).unwrap_or(u32::MAX))
    });
    let others = candidates(&counts.collect::<Vec<_>>(), pile.len());
    if others.is_empty() {
        return None;
    }
    let alleles: Vec<u8> = std::iter::once(own).chain(others).collect();
    let seen: Vec<Seen> = pile
        .iter()
        .map(|(_, base, seen)| Seen {
            allele: alleles.iter().position(|allele| allele == base),
            ..*seen
        })
        .collect();
    let place = Place {
        position,
        alleles: alleles
            .iter()
            .map(|base| char::from(*base).to_string())
            .collect(),
        repeat: None,
    };
    call(&place, &seen, 3.0)
}

/// Whether a read has the base before a part of the reference and the base after it, without an
/// intron between them.
pub(crate) fn spans(read: &Alignment, from: u64, to: u64) -> bool {
    if read.start >= from {
        return false;
    }
    let mut at = read.start;
    let is_skipped = read.cigar.iter().any(|(op, length)| {
        let start = at;
        at += if op.consumes_reference() {
            u64::from(*length)
        } else {
            0
        };
        *op == Op::Skip && start <= to && at >= from
    });
    to < at && !is_skipped
}

/// The insertions and deletions at one leftmost place.
fn gap(
    gaps: &[(Gap, u32)],
    (reads, partners, own): (&[&Alignment], Partners<'_>, &[Vec<Gap>]),
    reference: &Reference<'_>,
) -> Option<Call> {
    let at = gaps.first()?.0.at;
    if gaps.iter().all(|(_, count)| *count < LEAST_READS) {
        return None;
    }
    // The read must go over all places where the gaps can stand.
    let end = gaps
        .iter()
        .map(|(gap, _)| gap.at + gap.deleted + reference.reach(gap))
        .max()?;
    let covers = |number: usize| spans(reads[number], at, end);
    let partner = |number: usize| partners[number].filter(|other| covers(*other));
    let covering: Vec<usize> = (0..reads.len())
        .filter(|&number| covers(number) && partner(number).is_none_or(|other| other > number))
        .collect();
    let found = candidates(gaps, covering.len());
    if found.is_empty() {
        return None;
    }
    let repeat = reference.repeat(at);
    let allele = |number: usize| gap_allele(&own[number], &found, (at, end));
    let shown = |&number: &usize| {
        let read = reads[number];
        let error = gap_error(repeat.0) + chance(read.mapq);
        // A pair whose two reads differ does not show which allele is right.
        let own = allele(number);
        let agrees = partner(number).is_none_or(|other| allele(other) == own);
        seen(read, own.filter(|_| agrees), error.min(MOST_GAP_ERROR))
    };
    let seen: Vec<Seen> = covering.iter().map(shown).collect();
    let place = Place {
        position: at.checked_sub(1)?,
        alleles: gap_texts(at, &found, reference)?,
        repeat: Some(repeat),
    };
    call(&place, &seen, 2.0)
}

/// What a read shows, with the chance that it is wrong.
pub(crate) fn seen(read: &Alignment, allele: Option<usize>, error: f64) -> Seen {
    Seen {
        allele,
        error,
        is_reverse: read.has(REVERSE),
        haplotype: haplotype(read),
    }
}

/// The allele of a read that has some gaps, at a place where the gaps `found` can stand: 0 for no
/// gap, and nothing for another gap or for more than one.
pub(crate) fn gap_allele(own: &[Gap], found: &[Gap], (at, end): (u64, u64)) -> Option<usize> {
    let mut near = own
        .iter()
        .filter(|gap| gap.at <= end && gap.at + gap.deleted >= at);
    match (near.next(), near.next()) {
        (None, _) => Some(0),
        (Some(gap), None) => found.iter().position(|one| one == gap).map(|one| one + 1),
        _ => None,
    }
}

/// The texts of the reference and of the gaps at one place. They start with the base before it.
pub(crate) fn gap_texts(at: u64, found: &[Gap], reference: &Reference<'_>) -> Option<Vec<String>> {
    let deleted = found.iter().map(|gap| gap.deleted).max()?;
    let all = reference.text(at.checked_sub(1)?, at + deleted)?;
    let text = |gap: &Gap| -> Option<String> {
        let rest = usize::try_from(gap.deleted).ok()? + 1;
        let inserted: String = gap.inserted.iter().map(|base| char::from(*base)).collect();
        Some(format!("{}{inserted}{}", &all[..1], &all[rest..]))
    };
    let others: Option<Vec<String>> = found.iter().map(text).collect();
    Some(std::iter::once(all.clone()).chain(others?).collect())
}

/// The variants of the reads in a region, in the order of their places. The reference has the bases
/// from `start`, and it must have some bases on each side of the region.
pub fn calls(reads: &[&Alignment], (bases, start): (&[u8], u64), region: Region) -> Vec<Call> {
    let reference = Reference { bases, start };
    let partners = partners(reads);
    let piles = piles((reads, &partners), &reference, region);
    let mut calls: Vec<Call> = (piles.iter())
        .filter_map(|(position, pile)| substitution(*position, pile, &reference))
        .collect();
    let (own, counts) = gaps((reads, &partners), &reference, region);
    let mut places: HashMap<u64, Vec<(Gap, u32)>> = HashMap::new();
    for (gap, count) in counts {
        places.entry(gap.at).or_default().push((gap, count));
    }
    calls.extend(
        places
            .values()
            .filter_map(|gaps| gap(gaps, (reads, &partners, &own), &reference)),
    );
    calls.sort_by(|a, b| (a.position, &a.reference).cmp(&(b.position, &b.reference)));
    calls
}

#[cfg(test)]
mod tests {
    use super::{
        Call, Count, Doubt, Gap, Reference, Seen, before, calls, gap_error, genotype, is_enough,
        is_rare, is_weak, likelihood, partners, piles, spans, strands, variable,
    };
    use crate::Region;
    use crate::alignment::{Alignment, FIRST, Op, PAIRED, REVERSE, SECOND, Tags};

    /// Bases from a seed, so that the tests always have the same ones.
    struct Random(u64);

    impl Random {
        fn below(&mut self, most: u64) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (self.0 >> 33) % most
        }

        fn bases(&mut self, count: usize) -> Vec<u8> {
            (0..count)
                .map(|_| b"ACGT"[self.below(4) as usize])
                .collect()
        }
    }

    fn read(start: u64, cigar: &[(Op, u32)], bases: &[u8], quality: u8) -> Alignment {
        Alignment {
            name: "r".to_owned(),
            start,
            flags: 0,
            mapq: 60,
            cigar: cigar.to_vec(),
            bases: bases.to_vec(),
            qualities: vec![quality; bases.len()],
            mate: None,
            tags: Tags::default(),
        }
    }

    const REFERENCE: &[u8] = b"GATTACAGTCCAAAAAGTCTGACGTCATATATATGCCGTTAGACCTGAACTGGA";

    /// Reads over all of the reference. Each one has an allele from its number, and each second one
    /// is on the reverse strand.
    fn reads(count: usize, allele: impl Fn(usize) -> (Vec<(Op, u32)>, Vec<u8>)) -> Vec<Alignment> {
        (0..count)
            .map(|number| {
                let (cigar, bases) = allele(number);
                let mut read = read(0, &cigar, &bases, 30);
                read.flags = if number % 2 == 0 { 0 } else { REVERSE };
                read
            })
            .collect()
    }

    fn called(reads: &[Alignment]) -> Vec<Call> {
        let reads: Vec<&Alignment> = reads.iter().collect();
        calls(
            &reads,
            (REFERENCE, 0),
            Region::between(1, REFERENCE.len() as u64 - 1),
        )
    }

    /// The place, the alleles and the genotype of each call.
    fn words(calls: &[Call]) -> Vec<String> {
        let words = |call: &Call| {
            let mark = if call.is_phased { '|' } else { '/' };
            let [one, other] = call.genotype;
            let others = call.alternates.join(",");
            format!(
                "{} {}>{others} {one}{mark}{other}",
                call.position, call.reference
            )
        };
        calls.iter().map(words).collect()
    }

    fn whole(change: impl Fn(&mut Vec<u8>)) -> (Vec<(Op, u32)>, Vec<u8>) {
        let mut bases = REFERENCE.to_vec();
        change(&mut bases);
        (vec![(Op::Match, bases.len() as u32)], bases)
    }

    #[test]
    fn substitutions_have_their_genotype() {
        let one = reads(20, |number| {
            whole(|bases| {
                if number % 4 < 2 {
                    bases[7] = b'A';
                }
            })
        });
        let found = called(&one);
        assert_eq!(words(&found), ["7 G>A 0/1"]);
        assert_eq!((found[0].depth, found[0].doubts.as_slice()), (20, &[][..]));
        let count = |strands| Count {
            strands,
            haplotypes: [0, 0],
        };
        assert_eq!(found[0].counts, [count([5, 5]), count([5, 5])]);
        assert_eq!(count([5, 3]).reads(), 8);
        assert!(found[0].quality > 100.0 && found[0].genotype_quality > 50.0);
        let two = reads(20, |_| whole(|bases| bases[7] = b't'));
        assert_eq!(words(&called(&two)), ["7 G>T 1/1"]);
        let both = reads(20, |number| whole(|bases| bases[7] = b"AC"[number / 2 % 2]));
        assert_eq!(words(&called(&both)), ["7 G>A,C 1/2"]);
        // Three of 40 reads with a base are errors, and so are bases of a low quality.
        let few = reads(40, |number| {
            whole(|bases| {
                if number < 3 {
                    bases[7] = b'A';
                }
            })
        });
        assert_eq!(words(&called(&few)), [""; 0]);
        let mut weak = one.clone();
        for read in &mut weak {
            read.qualities[7] = 9;
        }
        assert_eq!(words(&called(&weak)), [""; 0]);
    }

    /// Makes each two reads that follow each other the two reads of a pair.
    fn paired(mut reads: Vec<Alignment>) -> Vec<Alignment> {
        for (number, read) in reads.iter_mut().enumerate() {
            read.name = format!("pair {}", number / 2);
            read.flags |= PAIRED | if number % 2 == 0 { FIRST } else { SECOND };
        }
        reads
    }

    /// The two reads of a pair show one molecule. As two reads, they would make an error of the
    /// sample look like a variant.
    #[test]
    fn the_two_reads_of_a_pair_count_as_one() {
        let changed = |count: usize, has: fn(usize) -> bool| {
            reads(count, |number| {
                whole(|bases| {
                    if has(number) {
                        bases[7] = b'A';
                    }
                })
            })
        };
        let found = called(&paired(changed(40, |number| number % 4 < 2)));
        assert_eq!(words(&found), ["7 G>A 0/1"]);
        assert_eq!(found[0].depth, 20);
        let counts: Vec<u32> = found[0].counts.iter().map(Count::reads).collect();
        assert_eq!(counts, [10, 10]);
        // Two pairs have the base, which is not enough for a closer look.
        let few = changed(12, |number| number < 4);
        assert_eq!(words(&called(&few)), ["7 G>A 0/1"]);
        assert_eq!(words(&called(&paired(few))), [""; 0]);
        // The two reads of each pair differ, so no pair shows the allele of the place.
        let unlike = changed(20, |number| number % 2 == 0);
        assert_eq!(words(&called(&unlike)), ["7 G>A 0/1"]);
        assert_eq!(words(&called(&paired(unlike))), [""; 0]);
    }

    /// Three reads without a mate have the base, and 20 pairs do not. The share of the molecules is
    /// enough for a closer look, and the one of the reads is not.
    #[test]
    fn pairs_do_not_hide_a_variant_of_other_reads() {
        let sure = |mut reads: Vec<Alignment>| {
            for read in &mut reads {
                read.qualities.fill(40);
            }
            reads
        };
        let mut all = paired(sure(reads(40, |_| whole(|_| {}))));
        all.extend(sure(reads(3, |_| whole(|bases| bases[7] = b'A'))));
        let found = called(&all);
        assert_eq!(words(&found), ["7 G>A 0/1"]);
        assert_eq!(found[0].depth, 23);
    }

    /// A closer look at each error of a deep sample would take long.
    #[test]
    fn places_get_a_closer_look_with_enough_reads() {
        let looks = |reads: &[Alignment]| -> Vec<u64> {
            let reads: Vec<&Alignment> = reads.iter().collect();
            let (partners, region) = (partners(&reads), Region::between(1, 50));
            let reference = Reference {
                bases: REFERENCE,
                start: 0,
            };
            let piles = piles((&reads, &partners), &reference, region);
            piles.into_keys().collect()
        };
        let changed = |count: usize, others: usize| {
            reads(count, |number| {
                whole(|bases| {
                    if number < others {
                        bases[7] = b'A';
                    }
                })
            })
        };
        assert_eq!(looks(&changed(30, 3)), [0; 0]);
        assert_eq!(looks(&changed(30, 4)), [7]);
        assert_eq!(looks(&paired(changed(60, 3))), [0; 0]);
        assert_eq!(looks(&paired(changed(60, 4))), [7]);
    }

    /// The better base of the two reads of a pair counts.
    #[test]
    fn a_pair_has_the_quality_of_its_better_read() {
        let quality = |qualities: [u8; 2]| {
            let mut reads = reads(20, |number| {
                whole(|bases| {
                    if number % 4 < 2 {
                        bases[7] = b'A';
                    }
                })
            });
            for (number, read) in reads.iter_mut().enumerate() {
                read.qualities[7] = qualities[number % 2];
            }
            called(&paired(reads))[0].quality
        };
        let best = quality([30, 30]);
        assert!((quality([30, 12]) - best).abs() < 1e-9);
        assert!((quality([12, 30]) - best).abs() < 1e-9);
        assert!(quality([12, 12]) < best - 10.0);
    }

    #[test]
    fn a_pair_counts_one_time_at_a_gap() {
        let gapped = |has: bool| {
            if !has {
                return whole(|_| {});
            }
            let mut bases = REFERENCE.to_vec();
            bases.remove(20);
            let rest = REFERENCE.len() as u32 - 21;
            (
                vec![(Op::Match, 20), (Op::Deletion, 1), (Op::Match, rest)],
                bases,
            )
        };
        let found = called(&paired(reads(32, |number| gapped(number % 4 < 2))));
        assert_eq!(words(&found), ["19 TG>T 0/1"]);
        assert_eq!(found[0].depth, 16);
        let counts: Vec<u32> = found[0].counts.iter().map(Count::reads).collect();
        assert_eq!(counts, [8, 8]);
        let few = reads(12, |number| gapped(number < 4));
        assert_eq!(words(&called(&few)), ["19 TG>T 0/1"]);
        assert_eq!(words(&called(&paired(few))), [""; 0]);
        // Four pairs have the gap. In four more pairs, one of the two reads has it, and they count
        // for no allele.
        let mixed = reads(24, |number| {
            gapped(number < 8 || (number < 16 && number % 2 == 1))
        });
        let found = called(&paired(mixed));
        assert_eq!(words(&found), ["19 TG>T 0/1"]);
        let counts: Vec<u32> = found[0].counts.iter().map(Count::reads).collect();
        assert_eq!((found[0].depth, counts), (12, vec![4, 4]));
        // A mate that ends before the gap does not hide the read that has it.
        let mut short = paired(reads(16, |number| gapped(number % 2 == 1)));
        for read in short.iter_mut().step_by(2) {
            read.cigar = vec![(Op::Match, 10)];
            read.bases.truncate(10);
            read.qualities.truncate(10);
        }
        let found = called(&short);
        assert_eq!(words(&found), ["19 TG>T 1/1"]);
        assert_eq!(found[0].depth, 8);
    }

    /// The bases after a clip or an intron keep their places, and a read can start at the variant.
    #[test]
    fn each_part_of_a_read_has_its_place() {
        let change = |bases: &mut Vec<u8>| bases[40] = b'C';
        let clipped = reads(10, |_| {
            let (mut cigar, bases) = whole(change);
            cigar.insert(0, (Op::SoftClip, 3));
            (cigar, [b"CCC", bases.as_slice()].concat())
        });
        assert_eq!(words(&called(&clipped)), ["40 A>C 1/1"]);
        let spliced = reads(10, |_| {
            let (_, bases) = whole(change);
            let rest = REFERENCE.len() as u32 - 15;
            let cigar = vec![(Op::Match, 5), (Op::Skip, 10), (Op::Match, rest)];
            (cigar, [&bases[..5], &bases[15..]].concat())
        });
        assert_eq!(words(&called(&spliced)), ["40 A>C 1/1"]);
        let (_, bases) = whole(change);
        let late = read(40, &[(Op::Match, 14)], &bases[40..], 30);
        let found = called(&vec![late; 10]);
        assert_eq!(words(&found), ["40 A>C 1/1"]);
        assert_eq!(found[0].depth, 10);
    }

    /// A read that the aligner could put at another place counts less.
    #[test]
    fn reads_with_a_low_mapping_quality_count_less() {
        let base = reads(10, |_| whole(|bases| bases[7] = b'A'));
        let gap = reads(10, |_| {
            let mut bases = REFERENCE.to_vec();
            bases.remove(20);
            let rest = REFERENCE.len() as u32 - 21;
            (
                vec![(Op::Match, 20), (Op::Deletion, 1), (Op::Match, rest)],
                bases,
            )
        });
        for (mut reads, wanted) in [(base, "7 G>A 1/1"), (gap, "19 TG>T 1/1")] {
            let sure = called(&reads);
            assert_eq!(words(&sure), [wanted]);
            for read in &mut reads {
                read.mapq = 10;
            }
            let unsure = called(&reads);
            assert_eq!(words(&unsure), [wanted]);
            assert!(unsure[0].quality < sure[0].quality, "{wanted}");
        }
    }

    /// A region has the gaps that start in it.
    #[test]
    fn regions_have_their_gaps() {
        let reads = reads(10, |_| {
            let mut bases = REFERENCE.to_vec();
            bases.remove(20);
            let rest = REFERENCE.len() as u32 - 21;
            (
                vec![(Op::Match, 20), (Op::Deletion, 1), (Op::Match, rest)],
                bases,
            )
        });
        let reads: Vec<&Alignment> = reads.iter().collect();
        let count = |start: u64, end: u64| {
            let region = Region::between(start, end);
            calls(&reads, (REFERENCE, 0), region).len()
        };
        assert_eq!((count(10, 20), count(10, 21)), (0, 1));
        assert_eq!((count(20, 30), count(21, 30)), (1, 0));
    }

    /// A gap before the first base has no base that its alleles can start with.
    #[test]
    fn a_gap_at_the_first_base_is_no_call() {
        let reads = reads(10, |_| {
            let (mut cigar, bases) = whole(|_| {});
            cigar.insert(0, (Op::Insertion, 1));
            (cigar, [b"C", bases.as_slice()].concat())
        });
        let reads: Vec<&Alignment> = reads.iter().collect();
        assert_eq!(calls(&reads, (REFERENCE, 0), Region::between(0, 10)), []);
    }

    /// The chance of the reads for a genotype is the product over the reads of the mean of the two
    /// copies.
    #[test]
    fn genotypes_explain_the_reads() {
        let seen = |allele| Seen {
            allele,
            error: 0.1,
            is_reverse: false,
            haplotype: None,
        };
        let near = |found: f64, wanted: f64| {
            assert!((found - wanted).abs() < 1e-9, "{found} {wanted}");
        };
        let reads = [seen(Some(0)), seen(Some(1)), seen(None)];
        near(likelihood(&reads[..1], [0, 0], 2.0), 0.9_f64.ln());
        near(likelihood(&reads[..1], [0, 1], 2.0), 0.475_f64.ln());
        let all = 0.9_f64 * 0.05 * 0.05;
        near(likelihood(&reads, [0, 0], 2.0), all.ln());
        // Without reads, the chances before them stay: 0.7, 0.2 and 0.1.
        let (best, quality, genotype_quality) = genotype(&[], 2, 2.0, 0.2);
        assert_eq!(best, [0, 0]);
        near(quality, -10.0 * 0.7_f64.log10());
        near(genotype_quality, -10.0 * 0.3_f64.log10());
    }

    #[test]
    fn a_closer_look_needs_enough_reads() {
        for (count, depth, wanted) in [
            (3, 10, true),
            (2, 2, false),
            (3, 25, true),
            (3, 26, false),
            (12, 100, true),
            (11, 100, false),
        ] {
            assert_eq!(is_enough(count, depth), wanted, "{count} of {depth}");
        }
    }

    /// A deletion and an insertion in a repeat stand at the left of the repeat, whatever place the
    /// aligner gave them.
    #[test]
    fn gaps_go_to_the_left() {
        // One A of the five at 11 to 15 is away. The reads have the gap at three places.
        let deletion = reads(20, |number| {
            let mut bases = REFERENCE.to_vec();
            bases.remove(12);
            let at = 11 + (number % 3) as u32 * 2;
            let rest = REFERENCE.len() as u32 - at - 1;
            (
                vec![(Op::Match, at), (Op::Deletion, 1), (Op::Match, rest)],
                bases,
            )
        });
        assert_eq!(words(&called(&deletion)), ["10 CA>C 1/1"]);
        // Two more bases in the repeat of AT, which is at 26 to 33.
        let insertion = reads(20, |number| {
            if number % 4 < 2 {
                return whole(|_| {});
            }
            let mut bases = REFERENCE.to_vec();
            bases.splice(26..26, *b"AT");
            let at = 26 + (number % 3) as u32 * 2;
            let rest = REFERENCE.len() as u32 - at;
            (
                vec![(Op::Match, at), (Op::Insertion, 2), (Op::Match, rest)],
                bases,
            )
        });
        assert_eq!(words(&called(&insertion)), ["25 C>CAT 0/1"]);
    }

    #[test]
    fn three_reads_are_enough_for_a_gap() {
        let some = |gaps: usize| {
            reads(8, |number| {
                if number >= gaps {
                    return whole(|_| {});
                }
                let mut bases = REFERENCE.to_vec();
                bases.remove(20);
                let rest = REFERENCE.len() as u32 - 21;
                (
                    vec![(Op::Match, 20), (Op::Deletion, 1), (Op::Match, rest)],
                    bases,
                )
            })
        };
        assert_eq!(words(&called(&some(2))), [""; 0]);
        assert_eq!(words(&called(&some(3))), ["19 TG>T 0/1"]);
    }

    /// Two lengths of a repeat are two alleles of one call.
    #[test]
    fn a_place_can_have_two_gaps() {
        let both = reads(24, |number| {
            let mut bases = REFERENCE.to_vec();
            let rest = REFERENCE.len() as u32 - 11;
            if number % 4 < 2 {
                bases.drain(11..13);
                (
                    vec![(Op::Match, 11), (Op::Deletion, 2), (Op::Match, rest - 2)],
                    bases,
                )
            } else {
                bases.insert(11, b'A');
                (
                    vec![(Op::Match, 11), (Op::Insertion, 1), (Op::Match, rest)],
                    bases,
                )
            }
        });
        assert_eq!(words(&called(&both)), ["10 CAA>CAAA,C 1/2"]);
    }

    /// Reads over a repeat of a base. Each number is how many copies a read has more or less than
    /// the 16 of the reference. The aligner puts each gap at the left.
    fn repeats(changes: &[i32]) -> Vec<Call> {
        let (left, right) = (b"GATTACAGTC", b"GTCTGACGTC");
        let bases = |copies: usize| [&left[..], &vec![b'A'; copies], right].concat();
        let reads: Vec<Alignment> = changes
            .iter()
            .enumerate()
            .map(|(number, change)| {
                let own = bases(16_usize.strict_add_signed(*change as isize));
                let (first, rest) = (left.len() as u32, 16 + right.len() as u32);
                let size = change.unsigned_abs();
                let cigar = match change.signum() {
                    -1 => vec![
                        (Op::Match, first),
                        (Op::Deletion, size),
                        (Op::Match, rest - size),
                    ],
                    1 => vec![(Op::Match, first), (Op::Insertion, size), (Op::Match, rest)],
                    _ => vec![(Op::Match, first + rest)],
                };
                let mut read = read(0, &cigar, &own, 30);
                read.flags = if number % 2 == 0 { 0 } else { REVERSE };
                read
            })
            .collect();
        let reads: Vec<&Alignment> = reads.iter().collect();
        let reference = bases(16);
        let region = Region::between(1, reference.len() as u64 - 1);
        calls(&reads, (&reference, 0), region)
    }

    /// The reads of one length of a repeat, with the wrong lengths that sequencers make.
    fn copy(change: i32, right: usize, shorter: usize, longer: usize) -> Vec<i32> {
        let wrong = [vec![change - 1; shorter], vec![change + 1; longer]].concat();
        [vec![change; right], wrong].concat()
    }

    /// In a long repeat, the two copies of a genome often have two lengths that are both not the
    /// one of the reference.
    #[test]
    fn a_long_repeat_can_have_two_new_lengths() {
        let both = [copy(-3, 14, 4, 2), copy(-1, 12, 3, 5)].concat();
        assert_eq!(words(&repeats(&both)), ["9 CAAA>C,CAA 1/2"]);
    }

    /// A new length in a long repeat is no surprise, so reads with some wrong lengths show it.
    #[test]
    fn a_long_repeat_shows_a_new_length_among_wrong_ones() {
        let one = [copy(0, 9, 3, 1), copy(-1, 8, 2, 1)].concat();
        assert_eq!(words(&repeats(&one)), ["9 CA>C 0/1"]);
        // Wrong lengths alone are no variant.
        assert_eq!(words(&repeats(&copy(0, 20, 4, 1))), [""; 0]);
    }

    /// The chance grows with the copies, and a repeat of two bases or more varies earlier.
    #[test]
    fn long_repeats_vary_more_often() {
        for (repeat, wanted) in [
            ((1, 1), 0.001),
            ((5, 1), 0.001),
            ((6, 1), 0.0018),
            ((13, 1), 0.16),
            ((40, 1), 0.16),
            ((3, 2), 0.001),
            ((4, 2), 0.0032),
            ((6, 3), 0.042),
            ((40, 6), 0.30),
        ] {
            let found = variable(repeat);
            assert!((found - wanted).abs() < 1e-9, "{repeat:?} {found}");
        }
    }

    /// A long repeat makes a call weak only when its genotype is not sure.
    #[test]
    fn a_long_repeat_is_a_doubt_when_the_genotype_is_not_sure() {
        let sure = repeats(&[copy(0, 14, 1, 0), copy(-1, 14, 1, 0)].concat());
        assert_eq!(words(&sure), ["9 CA>C 0/1"]);
        assert!(sure[0].genotype_quality >= 20.0);
        assert_eq!(sure[0].doubts, []);
        // Most reads have the new length, and some have the one of the reference.
        let unsure = repeats(&[copy(0, 5, 0, 0), copy(-1, 15, 0, 0)].concat());
        assert!(unsure[0].genotype_quality < 20.0);
        assert_eq!(unsure[0].doubts, [Doubt::Repeat]);
    }

    #[test]
    fn genotypes_have_a_chance_before_the_reads() {
        for (genotype, wanted) in [
            ([0, 0], 0.7),
            ([0, 1], 0.2),
            ([0, 2], 0.2),
            ([1, 1], 0.1),
            ([2, 2], 0.1),
            ([1, 2], 0.04),
        ] {
            let found = before(genotype, 0.2);
            assert!((found - wanted).abs() < 1e-9, "{genotype:?} {found}");
        }
    }

    #[test]
    fn wrong_gaps_grow_with_the_copies() {
        for (copies, wanted) in [(1, 0.01), (2, 0.0135), (3, 0.018_225)] {
            let found = gap_error(copies);
            assert!((found - wanted).abs() < 1e-9, "{copies} {found}");
        }
    }

    /// Reads that stop in the repeat do not show how long it is.
    #[test]
    fn reads_must_go_over_the_repeat() {
        let mut all = reads(12, |_| {
            let mut bases = REFERENCE.to_vec();
            bases.remove(11);
            let rest = REFERENCE.len() as u32 - 12;
            (
                vec![(Op::Match, 11), (Op::Deletion, 1), (Op::Match, rest)],
                bases,
            )
        });
        let short = |number: u64| {
            read(
                number % 3,
                &[(Op::Match, 14 - (number % 3) as u32)],
                &REFERENCE[(number % 3) as usize..14],
                30,
            )
        };
        all.extend((0..12).map(short));
        let found = called(&all);
        assert_eq!(words(&found), ["10 CA>C 1/1"]);
        assert_eq!(found[0].depth, 12);
        // A read with an intron over the place shows nothing either.
        let spliced = read(
            0,
            &[(Op::Match, 5), (Op::Skip, 30), (Op::Match, 10)],
            &REFERENCE[..15],
            30,
        );
        all.push(spliced);
        assert_eq!(called(&all)[0].depth, 12);
    }

    /// A read shows the length of a repeat at 20 to 30 when it has the base before it and the base
    /// after it. An intron right next to the repeat takes one of them away.
    #[test]
    fn a_read_has_a_base_on_each_side_of_a_repeat() {
        let whole = |start: u64, end: u32| (start, vec![(Op::Match, end - start as u32)]);
        let spliced = |first: u32, intron: u32| {
            let cigar = vec![(Op::Match, first), (Op::Skip, intron), (Op::Match, 30)];
            (0, cigar)
        };
        for ((start, cigar), wanted) in [
            (whole(19, 31), true),
            (whole(20, 31), false),
            (whole(19, 30), false),
            (spliced(31, 50), true),
            (spliced(30, 50), false),
            (spliced(25, 2), false),
            (spliced(5, 14), true),
            (spliced(5, 15), false),
        ] {
            let read = read(start, &cigar, b"", 30);
            assert_eq!(spans(&read, 20, 30), wanted, "{start} {cigar:?}");
        }
    }

    #[test]
    fn haplotypes_phase_the_genotype() {
        let mut all = reads(20, |number| {
            whole(|bases| {
                if number % 4 < 2 {
                    bases[7] = b'A';
                }
            })
        });
        for (number, read) in all.iter_mut().enumerate() {
            read.tags.phase = Some(if number % 4 < 2 { 1 } else { 2 });
        }
        let found = called(&all);
        assert_eq!(words(&found), ["7 G>A 1|0"]);
        assert_eq!(found[0].counts[1].haplotypes, [10, 0]);
        for read in &mut all {
            read.tags.phase = read.tags.phase.map(|phase| 3 - phase);
        }
        assert_eq!(words(&called(&all)), ["7 G>A 0|1"]);
        // The reads of one haplotype alone give no phase.
        let mut half = all.clone();
        for read in &mut half {
            read.tags.phase = read.tags.phase.filter(|phase| *phase == 2);
        }
        assert_eq!(words(&called(&half)), ["7 G>A 0/1"]);
        // Haplotypes that do not agree with the alleles give no phase.
        for (number, read) in all.iter_mut().enumerate() {
            read.tags.phase = Some(if number < 10 { 1 } else { 2 });
        }
        assert_eq!(words(&called(&all)), ["7 G>A 0/1"]);
    }

    #[test]
    fn doubts_have_their_reasons() {
        let doubts = |reads: &[Alignment]| called(reads)[0].doubts.clone();
        let one = |count: usize| {
            reads(count, |number| {
                whole(|bases| {
                    if number % 4 < 2 {
                        bases[7] = b'A';
                    }
                })
            })
        };
        assert_eq!(doubts(&one(7)), [Doubt::Depth]);
        assert_eq!(doubts(&one(8)), []);
        // Each second read has the allele, and each second read is on the reverse strand.
        let strand = |side: usize| {
            reads(40, |number| {
                whole(|bases| {
                    if number % 2 == side {
                        bases[7] = b'A';
                    }
                })
            })
        };
        assert_eq!(doubts(&strand(0)), [Doubt::Strand]);
        assert_eq!(doubts(&strand(1)), [Doubt::Strand]);
        // One read with the allele on the other strand is enough.
        let mut both = strand(0);
        both[0].flags = REVERSE;
        assert_eq!(doubts(&both), []);
        assert_eq!([0.000_9, 0.001].map(is_rare), [true, false]);
        // Three of 12 reads have the allele with a low quality.
        let mut weak = reads(12, |number| {
            whole(|bases| {
                if number < 3 {
                    bases[7] = b'A';
                }
            })
        });
        for read in &mut weak {
            read.qualities[7] = 19;
        }
        assert_eq!(
            called(&weak).first().map(|call| call.doubts.clone()),
            Some(vec![Doubt::Quality])
        );
        // A quality of 20 is enough.
        assert_eq!([19.9, 20.0].map(is_weak), [true, false]);
        let names: Vec<&str> = Doubt::ALL.iter().map(|doubt| doubt.words().0).collect();
        assert_eq!(names, ["LowQual", "LowDepth", "StrandBias", "Repeat"]);
    }

    /// The values are exact sums of the chances of each table with the same totals.
    #[test]
    fn the_strand_test_is_the_exact_one() {
        for (allele, other, wanted) in [
            ([10, 10], [10, 10], 1.0),
            ([5, 0], [0, 5], 2.0 / 252.0),
            ([3, 1], [1, 3], 34.0 / 70.0),
            ([4, 0], [2, 2], 30.0 / 70.0),
            ([0, 0], [4, 2], 1.0),
        ] {
            let found = strands(allele, other);
            assert!(
                (found - wanted).abs() < 1e-9,
                "{allele:?} {other:?} {found}"
            );
        }
    }

    #[test]
    fn gaps_know_how_far_they_can_move() {
        let reference = Reference {
            bases: REFERENCE,
            start: 0,
        };
        let deletion = |at, deleted| Gap {
            at,
            deleted,
            inserted: Vec::new(),
        };
        let insertion = |at, text: &str| Gap {
            at,
            deleted: 0,
            inserted: text.as_bytes().to_vec(),
        };
        assert_eq!(reference.leftmost(deletion(15, 1)), deletion(11, 1));
        assert_eq!(reference.reach(&deletion(11, 1)), 4);
        assert_eq!(reference.leftmost(insertion(16, "A")), insertion(11, "A"));
        assert_eq!(reference.reach(&insertion(11, "A")), 5);
        assert_eq!(reference.leftmost(insertion(34, "AT")), insertion(26, "AT"));
        assert_eq!(reference.reach(&insertion(3, "CC")), 0);
        assert_eq!(reference.reach(&deletion(26, 2)), 6);
        assert_eq!(
            (reference.repeat(11), reference.repeat(0)),
            ((5, 1), (1, 1))
        );
        assert_eq!(reference.repeat(26), (4, 2));
    }

    /// A change of a made-up genome at a place. The kind is 0 for a deletion of three bases, 1 for
    /// an insertion of four, and more for a substitution. The last value marks the copies with it.
    type Change = (usize, u64, [bool; 2]);

    /// The bases of a copy of a genome, each with its place on the reference. An inserted base has
    /// none.
    type Copied = Vec<(u8, Option<usize>)>;

    fn copied(reference: &[u8], changes: &[Change], copy: usize) -> Copied {
        let mut bases = Copied::new();
        let mut changes = changes
            .iter()
            .filter(|(.., copies)| copies[copy])
            .peekable();
        let mut at = 0;
        while let Some(own) = reference.get(at) {
            let base = match changes.next_if(|(place, ..)| *place == at) {
                Some((_, 0, _)) => {
                    at += 3;
                    continue;
                }
                Some((_, 1, _)) => {
                    bases.extend(b"GTCA".map(|base| (base, None)));
                    *own
                }
                Some(_) => b"CGTA"[b"ACGT".iter().position(|base| base == own).unwrap()],
                None => *own,
            };
            bases.push((base, Some(at)));
            at += 1;
        }
        bases
    }

    /// The perfect alignment of a part of a copy, with 1 % wrong bases of the quality 20.
    fn sequenced(part: &Copied, random: &mut Random) -> Alignment {
        let mut cigar: Vec<(Op, u32)> = Vec::new();
        let mut add = |op: Op, count: u32| match cigar.last_mut() {
            Some((last, total)) if *last == op => *total += count,
            _ => cigar.push((op, count)),
        };
        let part = &part[part.iter().position(|(_, place)| place.is_some()).unwrap()..];
        let start = part[0].1.unwrap();
        let mut next = start;
        let mut bases = Vec::new();
        for (base, place) in part {
            if let Some(place) = place {
                if *place > next {
                    add(Op::Deletion, (*place - next) as u32);
                }
                next = place + 1;
            }
            add(
                if place.is_some() {
                    Op::Match
                } else {
                    Op::Insertion
                },
                1,
            );
            let is_wrong = random.below(100) == 0;
            bases.push(if is_wrong {
                b"ACGT"[random.below(4) as usize]
            } else {
                *base
            });
        }
        if let Some(last) = cigar.last_mut().filter(|(op, _)| *op == Op::Insertion) {
            last.0 = Op::SoftClip;
        }
        let mut read = read(start as u64, &cigar, &bases, 20);
        read.flags = if random.below(2) == 0 { 0 } else { REVERSE };
        read
    }

    /// Made-up reads of a genome with two copies, with 30 reads at each place. Almost all variants
    /// come out, and no other ones.
    #[test]
    fn made_up_genomes_give_their_variants() {
        let mut random = Random(11);
        let (length, size) = (30_000_usize, 1_000);
        let reference = random.bases(length);
        let places = (300..length - 300).step_by(300);
        let changes: Vec<Change> = places
            .map(|place| {
                let copies = [[true, false], [false, true], [true, true]][random.below(3) as usize];
                (place + random.below(100) as usize, random.below(5), copies)
            })
            .collect();
        let copies = [0, 1].map(|copy| copied(&reference, &changes, copy));
        let reads: Vec<Alignment> = (0..30 * length / size)
            .map(|number| {
                let own = &copies[number % 2];
                let from = random.below((own.len() - size) as u64) as usize;
                sequenced(&own[from..from + size].to_vec(), &mut random)
            })
            .collect();
        let all: Vec<&Alignment> = reads.iter().collect();
        let found = calls(&all, (&reference, 0), Region::between(1_000, 29_000));
        let inside = changes
            .iter()
            .filter(|(place, ..)| (1_010..28_990).contains(place));
        let inside: Vec<&Change> = inside.collect();
        // A gap can move to the left in a repeat.
        let near = |call: &Call, place: usize| (call.position as usize).abs_diff(place) <= 6;
        let is_right = |call: &&Call| {
            let both = call.genotype[0] == call.genotype[1];
            let is_same =
                |change: &&&Change| near(call, change.0) && both == (change.2 == [true; 2]);
            inside.iter().any(|change| is_same(&change))
        };
        let right = found.iter().filter(is_right).count();
        assert!(
            right * 100 >= inside.len() * 97,
            "{right} of {}",
            inside.len()
        );
        assert!(found.len() - right <= 2, "{} wrong", found.len() - right);
    }
}
