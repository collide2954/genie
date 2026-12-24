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

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use super::super::sights::{Columns, Sights};
    use super::{Depth, Hybrid, Structure, chances, stretches, structures, tracks};
    use crate::alignment::{Alignment, Op};
    use crate::tandem::{Places, made};

    fn is_near(one: f64, two: f64) -> bool {
        (one - two).abs() < 1e-9
    }

    /// Some reads that all have the same bases of the genome.
    fn covered(from: u64, to: u64, depth: usize) -> Vec<Alignment> {
        let mut read = made::read_of("r", Vec::new(), false);
        read.start = from;
        read.cigar = vec![(Op::Match, (to - from) as u32)];
        vec![read; depth]
    }

    fn depth(reads: &[Vec<Alignment>]) -> Option<Depth> {
        let places = Places {
            start: 200_000,
            repeat: 201_000,
            gene: 202_000,
            after: 203_000,
            second_repeat: 203_500,
            spacer: 204_000,
            pseudogene: 205_000,
            right: 206_500,
            end: 207_000,
        };
        let reads: Vec<&Alignment> = reads.iter().flatten().collect();
        Depth::new(&reads, &places)
    }

    #[test]
    fn the_middle_depth_of_the_sides_is_that_of_two_chromosomes() {
        // The parts of the sides have the depths 10, 20 and 40, and 20 is the one in the middle.
        let reads = [
            covered(80_000, 200_000, 10),
            covered(207_000, 282_000, 20),
            covered(282_000, 357_000, 40),
            covered(201_000, 202_000, 7),
            covered(202_000, 203_000, 24),
            covered(203_000, 203_500, 13),
            covered(205_000, 206_500, 18),
            covered(206_500, 207_000, 9),
        ];
        let found = depth(&reads).expect("the depth");
        assert!(is_near(found.chromosome, 10.0), "{found:?}");
        assert!(is_near(found.after, 1.3), "{found:?}");
        assert!(is_near(found.genes, 4.2), "{found:?}");
    }

    #[test]
    fn a_chromosome_needs_four_reads_at_each_place() {
        let sides = |depth| {
            [
                covered(80_000, 200_000, depth),
                covered(207_000, 357_000, depth),
            ]
        };
        let found = depth(&sides(8)).expect("the depth");
        assert!(is_near(found.chromosome, 4.0), "{found:?}");
        assert_eq!(depth(&sides(7)), None);
    }

    #[test]
    fn the_depth_of_the_genes_and_after_them_scores_a_number_of_copies() {
        let depth = Depth {
            chromosome: 10.0,
            after: 1.2,
            genes: 3.6,
        };
        // Three copies are 2 spreads off after the gene, and 1.25 in the genes.
        let three = -(4.0 + 1.5625) / 2.0 - 0.1_f64.ln();
        assert!(is_near(depth.score(3), three), "{}", depth.score(3));
        // Four copies are 40 / 7 spreads off after the gene, and 2.5 in the genes.
        let four = -(1_600.0 / 49.0 + 6.25) / 2.0 - 0.14_f64.ln();
        assert!(is_near(depth.score(4), four), "{}", depth.score(4));
    }

    #[test]
    fn a_fragment_counts_once_in_a_stretch() {
        let texts: &[&str] = &["A", "C", "G"];
        let columns = Columns::made(
            &[
                (1_010, texts, 1),
                (1_090, texts, 1),
                (1_100, texts, 1),
                (1_150, texts, 1),
            ],
            &[],
        );
        let sights = Sights::made(
            &[
                vec![Some(0), Some(0), Some(0), Some(1)],
                vec![Some(1), Some(1), None, Some(1)],
                // The two places of the first stretch do not agree.
                vec![Some(0), Some(1), Some(1), Some(1)],
                // The text of a change tells no gene.
                vec![Some(2), Some(2), Some(2), Some(1)],
                vec![None, None, Some(0), Some(1)],
            ],
            0.01,
        );
        let found = stretches(&sights, &columns, &[0, 1, 2]);
        let expected = BTreeMap::from([(1_000, [1.0, 1.0]), (1_100, [2.0, 1.0])]);
        assert_eq!(found, expected);
    }

    /// The score of a number of genes in a stretch, from the fragments with each gene.
    fn fitted(copies: usize, genes: usize, [own, other]: [f64; 2]) -> f64 {
        let score = |genes: usize| {
            let part = (genes as f64 / copies as f64).clamp(0.01, 0.99);
            0.3 * (own * part.ln() + other * (1.0 - part).ln())
        };
        let most = (0..=copies).map(score).fold(f64::NEG_INFINITY, f64::max);
        score(genes).max(most - 5.0)
    }

    /// The score of a track, where each change of the number of genes costs 6.
    fn sum(copies: usize, counts: &[[f64; 2]], track: &[usize]) -> f64 {
        let own = track.iter().zip(counts);
        let own: f64 = own
            .map(|(genes, counts)| fitted(copies, *genes, *counts))
            .sum();
        let changes = track.windows(2).map(|two| two[0].abs_diff(two[1]));
        own - 6.0 * changes.sum::<usize>() as f64
    }

    #[test]
    fn a_track_is_the_best_way_from_its_start_to_its_end() {
        const COPIES: usize = 4;
        let counts = [[70.0, 20.0], [21.0, 19.0], [9.0, 60.0]];
        let own = BTreeMap::from([(0, counts[0]), (100, counts[1]), (300, counts[2])]);
        let found = tracks(&own, COPIES);
        assert_eq!(found.len(), 25);
        for (place, (score, track)) in found.iter().enumerate() {
            let (start, end) = (place / 5, place % 5);
            assert_eq!((track.len(), track[0], track[2]), (3, start, end));
            assert!(is_near(*score, sum(COPIES, &counts, track)), "{track:?}");
            let ways = (0..=COPIES).map(|middle| sum(COPIES, &counts, &[start, middle, end]));
            let best = ways.fold(f64::NEG_INFINITY, f64::max);
            assert!(is_near(*score, best), "{track:?} {score} {best}");
        }
    }

    #[test]
    fn the_number_of_genes_changes_at_the_first_place_that_is_as_good() {
        // No fragment shows the middle stretch, so the change can stand on each side of it.
        let own = BTreeMap::from([(0, [10.0, 10.0]), (100, [0.0, 0.0]), (200, [20.0, 0.0])]);
        let found = tracks(&own, 2);
        let track = found
            .iter()
            .find(|(_, track)| (track[0], track[2]) == (1, 2));
        assert_eq!(track.expect("the track").1, [1, 2, 2]);
        // The same for a number that goes down.
        let own = BTreeMap::from([(0, [20.0, 0.0]), (100, [0.0, 0.0]), (200, [10.0, 10.0])]);
        let found = tracks(&own, 2);
        let track = found
            .iter()
            .find(|(_, track)| (track[0], track[2]) == (2, 1));
        assert_eq!(track.expect("the track").1, [2, 1, 1]);
    }

    /// Columns at the first tens of some stretches. Of `all` fragments at each column, the given
    /// ones have the base of the gene.
    fn seen(own: &[usize], all: usize) -> (Columns, Sights, Vec<usize>) {
        let columns: Vec<(u64, &[&str], usize)> = (0..own.len() as u64)
            .map(|place| (1_010 + 100 * place, &["A", "C"][..], 1))
            .collect();
        let mut fragments = Vec::new();
        for (column, own) in own.iter().enumerate() {
            for fragment in 0..all {
                let mut texts = vec![None; columns.len()];
                texts[column] = Some(usize::from(fragment >= *own));
                fragments.push(texts);
            }
        }
        let telling = (0..own.len()).collect();
        (
            Columns::made(&columns, &[]),
            Sights::made(&fragments, 0.01),
            telling,
        )
    }

    #[test]
    fn the_depth_and_the_bases_of_the_genes_give_the_copies() {
        let (columns, sights, telling) = seen(&[22], 40);
        let depth = Depth {
            chromosome: 10.0,
            after: 2.5,
            genes: 4.95,
        };
        let found = structures(&sights, &columns, &telling, &depth);
        // One stretch has no hybrid, so each number of copies and genes has one score.
        let mut expected = Vec::new();
        for copies in 2..=10_usize {
            for genes in 0..=copies {
                let pseudogenes = copies - genes;
                let unusual = pseudogenes.abs_diff(2) as f64;
                let score = fitted(copies, genes, [22.0, 18.0]) + depth.score(copies);
                expected.push(((genes, pseudogenes), score - 6.0 * unusual));
            }
        }
        expected.sort_by(|one, two| two.1.total_cmp(&one.1));
        let best = expected[0].1;
        expected.retain(|(_, score)| *score > best - 7.0);
        let all: f64 = expected.iter().map(|(_, score)| (score - best).exp()).sum();
        assert_eq!(found.len(), expected.len(), "{found:?}");
        assert!(found.len() > 2, "{found:?}");
        for ((structure, chance), ((genes, pseudogenes), score)) in found.iter().zip(expected) {
            let known = Structure {
                genes,
                pseudogenes,
                hybrids: Vec::new(),
            };
            assert_eq!(*structure, known);
            assert!(
                is_near(*chance, (score - best).exp() / all),
                "{structure:?}"
            );
        }
    }

    #[test]
    fn a_change_of_the_number_of_genes_is_a_hybrid() {
        let depth = Depth {
            chromosome: 10.0,
            after: 3.0,
            genes: 5.5,
        };
        let best = |own: &[usize]| {
            let (columns, sights, telling) = seen(own, 400);
            structures(&sights, &columns, &telling, &depth)
                .swap_remove(0)
                .0
        };
        let expected = |is_gene_last| Structure {
            genes: 2,
            pseudogenes: 2,
            hybrids: vec![Hybrid {
                at: 1_310,
                is_gene_last,
            }],
        };
        // Two of the five copies have the bases of the gene on the left, and three on the right.
        assert_eq!(best(&[160, 160, 160, 240, 240, 240]), expected(true));
        assert_eq!(best(&[240, 240, 240, 160, 160, 160]), expected(false));
        let without = Structure {
            genes: 3,
            pseudogenes: 2,
            hybrids: Vec::new(),
        };
        assert_eq!(best(&[240; 6]), without);
        assert_eq!(expected(true).copies(), 5);
        assert_eq!(without.copies(), 5);
    }

    #[test]
    fn scores_that_are_too_low_have_no_chance() {
        let mut found = vec![("worse", 1.0), ("best", 5.0), ("bad", -2.0), ("good", 3.0)];
        chances(&mut found, 7.0, 2.0);
        let names: Vec<&str> = found.iter().map(|(name, _)| *name).collect();
        assert_eq!(names, ["best", "good", "worse"]);
        let all = 1.0 + (-1.0_f64).exp() + (-2.0_f64).exp();
        for ((_, chance), score) in found.iter().zip([0.0_f64, -1.0, -2.0]) {
            assert!(is_near(*chance, score.exp() / all), "{found:?}");
        }
    }
}
