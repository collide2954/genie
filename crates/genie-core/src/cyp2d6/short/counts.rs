//! How many copies of the gene and of its pseudogene short reads show, and which copies are
//! hybrids of the two. The depth gives the number of all copies. The bases that differ between the
//! two genes give the part of them that is the gene, at each place.

use std::collections::BTreeMap;

use super::sights::{Columns, Sights, is_useful};
use crate::Region;
use crate::alignment::Alignment;
use crate::tandem::Places;

/// The bases on the left and on the right of the genes that give the depth of a chromosome.
const SIDES: [u64; 2] = [120_000, 150_000];
/// The bases of a part of a side. The median of all parts does not depend on a few of them.
const PART: u64 = 1_000;
/// The least depth of a chromosome that tells the number of copies.
const LEAST_DEPTH: f64 = 4.0;
/// The most copies of both genes together.
const MOST: usize = 10;
/// The depth of a copy of the gene against the sides. More reads fit there.
pub(super) const GENE_DEPTH: f64 = 1.1;
const GENE_SPREAD: f64 = 0.08;
/// The spread of the depth after the gene: the least one, and what each more copy adds.
const AFTER_SPREAD: [f64; 2] = [0.06, 0.04];
/// The bases of a stretch in which a fragment counts once.
const STRETCH: u64 = 100;
/// The chance that a fragment has the bases of the wrong gene.
const WRONG: f64 = 0.01;
/// Reads do not spread evenly, so each fragment counts less than one of a perfect sample.
const WEIGHT: f64 = 0.3;
/// The worst score of a stretch against its best one. So one stretch alone makes no hybrid.
const WORST_STRETCH: f64 = 5.0;
/// The cost of a copy that changes from one gene to the other, and of another number of
/// pseudogenes than two.
const CHANGE: f64 = 6.0;
const UNUSUAL: f64 = 6.0;
/// The worst score of a structure next to the best one that still counts.
const WORSE: f64 = 7.0;

/// A copy that has the bases of one gene on its left and those of the other one on its right.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Hybrid {
    /// The first place that shows the gene of the right side.
    pub(super) at: u64,
    /// True when the left side is the pseudogene.
    pub(super) is_gene_last: bool,
}

/// The copies of both genes.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct Structure {
    /// The copies of the gene.
    pub(super) genes: usize,
    pub(super) pseudogenes: usize,
    pub(super) hybrids: Vec<Hybrid>,
}

impl Structure {
    pub(super) fn copies(&self) -> usize {
        self.genes + self.pseudogenes + self.hybrids.len()
    }
}

/// The depth of the reads against the depth of one chromosome.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Depth {
    pub(super) chromosome: f64,
    /// The depth of the bases after the gene. The pseudogene does not have them.
    pub(super) after: f64,
    /// The depth of the gene and the pseudogene together.
    pub(super) genes: f64,
}

impl Depth {
    /// Nothing for too few reads.
    pub(super) fn new(reads: &[&Alignment], places: &Places) -> Option<Self> {
        let left = Region::between(places.start.saturating_sub(SIDES[0]), places.start);
        let right = Region::between(places.end, places.end + SIDES[1]);
        let all = left.hull(right);
        // The bases of the reads before each place.
        let mut starts = vec![0_i64; all.len() as usize + 1];
        for read in reads.iter().filter(|read| is_useful(read)) {
            if let Some(span) = read.span().intersection(all) {
                starts[(span.start() - all.start()) as usize] += 1;
                starts[(span.end() - all.start()) as usize] -= 1;
            }
        }
        let mut sums = Vec::with_capacity(starts.len());
        let (mut depth, mut sum) = (0, 0);
        for change in starts {
            sums.push(sum);
            depth += change;
            sum += depth;
        }
        let depth = |region: Region| {
            let [from, to] = [region.start(), region.end()].map(|end| (end - all.start()) as usize);
            (sums[to] - sums[from]) as f64 / region.len() as f64
        };
        let parts = [left, right].into_iter().flat_map(|side| {
            let starts = (side.start()..side.end()).step_by(PART as usize);
            starts.map(move |start| Region::between(start, (start + PART).min(side.end())))
        });
        let mut parts: Vec<f64> = parts.map(depth).collect();
        parts.sort_by(f64::total_cmp);
        let chromosome = parts[parts.len() / 2] / 2.0;
        if chromosome < LEAST_DEPTH {
            return None;
        }
        let gene = Region::between(places.gene, places.after);
        let pseudogene = Region::between(places.pseudogene, places.right);
        Some(Self {
            chromosome,
            after: depth(Region::between(places.after, places.second_repeat)) / chromosome,
            genes: (depth(gene) + depth(pseudogene)) / chromosome,
        })
    }

    /// How well a number of copies of both genes explains the depth.
    fn score(&self, copies: usize) -> f64 {
        // Two pseudogenes stand at the end of the chromosomes, without the bases after the gene.
        let whole = copies as f64 - 2.0;
        let spread = AFTER_SPREAD[0] + AFTER_SPREAD[1] * whole;
        let after = (self.after - whole) / spread;
        let genes = (self.genes / copies as f64 - GENE_DEPTH) / GENE_SPREAD;
        -f64::midpoint(after * after, genes * genes) - spread.ln()
    }
}

/// The fragments with the bases of the gene, and with those of the pseudogene, in each stretch.
fn stretches(sights: &Sights, columns: &Columns, telling: &[usize]) -> BTreeMap<u64, [f64; 2]> {
    let mut votes: BTreeMap<(u64, usize), i32> = BTreeMap::new();
    for &column in telling {
        let own = &columns.all[column];
        for sight in &sights.rows[column] {
            let vote = i32::from(sight.text == 0) - i32::from(sight.text == own.other);
            let stretch = own.region.start() / STRETCH * STRETCH;
            *votes.entry((stretch, sight.fragment)).or_default() += vote;
        }
    }
    let mut found: BTreeMap<u64, [f64; 2]> = BTreeMap::new();
    for ((stretch, _), vote) in votes {
        let counts = found.entry(stretch).or_default();
        if vote != 0 {
            counts[usize::from(vote < 0)] += 1.0;
        }
    }
    found
}

/// The number of copies with the bases of the gene in each stretch, as the fragments show it best,
/// for each number at the start and at the end.
fn tracks(stretches: &BTreeMap<u64, [f64; 2]>, copies: usize) -> Vec<(f64, Vec<usize>)> {
    let score = |genes: usize, [own, other]: [f64; 2]| {
        let part = genes as f64 / copies as f64;
        let ln = |part: f64| part.clamp(WRONG, 1.0 - WRONG).ln();
        (own * ln(part) + other * ln(1.0 - part)) * WEIGHT
    };
    let own: Vec<Vec<f64>> = stretches
        .values()
        .map(|counts| {
            let own: Vec<f64> = (0..=copies).map(|genes| score(genes, *counts)).collect();
            let most = own.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let least = most - WORST_STRETCH;
            own.into_iter().map(|one| one.max(least)).collect()
        })
        .collect();
    let mut found = Vec::new();
    for start in 0..=copies {
        let mut scores = vec![f64::NEG_INFINITY; copies + 1];
        scores[start] = 0.0;
        let mut from = Vec::new();
        for (place, own) in own.iter().enumerate() {
            let before: Vec<usize> = (0..=copies)
                .map(|genes| {
                    let cost = |other: usize| scores[other] - CHANGE * genes.abs_diff(other) as f64;
                    let others = (0..=copies).filter(|other| place > 0 || *other == genes);
                    let best = others.max_by(|one, two| {
                        let better = cost(*one).total_cmp(&cost(*two));
                        better.then((*one == genes).cmp(&(*two == genes)))
                    });
                    best.unwrap_or(genes)
                })
                .collect();
            scores = (0..=copies)
                .map(|genes| {
                    let change = CHANGE * genes.abs_diff(before[genes]) as f64;
                    scores[before[genes]] - change + own[genes]
                })
                .collect();
            from.push(before);
        }
        for (end, score) in scores.into_iter().enumerate() {
            let mut genes = end;
            let mut track = Vec::new();
            for before in from.iter().rev() {
                track.push(genes);
                genes = before[genes];
            }
            track.reverse();
            if score.is_finite() {
                found.push((score, track));
            }
        }
    }
    found
}

/// The structures that explain the reads, the best one first, each with its chance. `telling` has
/// the columns that tell one gene from the other.
pub(super) fn structures(
    sights: &Sights,
    columns: &Columns,
    telling: &[usize],
    depth: &Depth,
) -> Vec<(Structure, f64)> {
    let stretches = stretches(sights, columns, telling);
    let first = |stretch: u64| {
        let mut own = telling
            .iter()
            .map(|column| columns.all[*column].region.start());
        own.find(|start| *start >= stretch).unwrap_or(stretch)
    };
    let mut found: Vec<(Structure, f64)> = Vec::new();
    for copies in 2..=MOST {
        for (score, genes) in tracks(&stretches, copies) {
            let mut hybrids = Vec::new();
            let starts = stretches.keys().skip(1);
            for (counts, start) in genes.windows(2).zip(starts) {
                let hybrid = Hybrid {
                    at: first(*start),
                    is_gene_last: counts[1] > counts[0],
                };
                hybrids.extend(std::iter::repeat_n(hybrid, counts[0].abs_diff(counts[1])));
            }
            let up = hybrids.iter().filter(|hybrid| hybrid.is_gene_last).count();
            let last = genes.last().copied().unwrap_or_default();
            let Some(whole) = last.checked_sub(up) else {
                continue;
            };
            let Some(pseudogenes) = copies.checked_sub(whole + hybrids.len()) else {
                continue;
            };
            let unusual = (pseudogenes + hybrids.len() - up).abs_diff(2) as f64;
            let score = score + depth.score(copies) - UNUSUAL * unusual;
            let structure = Structure {
                genes: whole,
                pseudogenes,
                hybrids,
            };
            found.push((structure, score));
        }
    }
    chances(&mut found, WORSE, 1.0);
    found
}

/// Sorts scores and makes them chances. `spread` is how much the scores say too much.
pub(super) fn chances<T>(found: &mut Vec<(T, f64)>, worse: f64, spread: f64) {
    found.sort_by(|one, two| two.1.total_cmp(&one.1));
    let best = found.first().map_or(0.0, |(_, score)| *score);
    found.retain(|(_, score)| score + worse > best);
    let chance = |score: f64| ((score - best) / spread).exp();
    let all: f64 = found.iter().map(|(_, score)| chance(*score)).sum();
    for (_, score) in found {
        *score = chance(*score) / all;
    }
}
