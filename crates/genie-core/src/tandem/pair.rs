//! The search for the two chromosomes that explain the reads.

use std::collections::{BTreeMap, HashMap};

use super::Kind;
use super::blocks::{Block, Places};
use super::copy::Chain;
use super::groups::Group;
use crate::typing::is_below;

/// The kinds of the copies on a chromosome, from left to right. The last one stands at the place of
/// the pseudogene.
pub type Row = Vec<usize>;
/// The two chromosomes of a sample.
pub type Pair = [Row; 2];

/// The copies on a usual chromosome: the gene and the pseudogene.
const USUAL: usize = 2;
/// The cost of a chromosome with another number of copies.
const UNUSUAL: f64 = 1.0;
/// The chance of a read that fits nowhere, as a logarithm.
const NOWHERE: f64 = -7.0;
/// The least fit of a copy to a kind.
const LEAST_FIT: f64 = -30.0;
/// How much worse than the best pair a pair can be that leads to others, and the most such pairs.
const WORSE: f64 = 9.0;
const MOST_PAIRS: usize = 400;
/// The most chromosomes from the reads that start the search.
const MOST_ROWS: usize = 6;
/// The least chance of a pair in the answer.
const LEAST_CHANCE: f64 = 1e-4;
/// The least share of the chance of a read that puts its copy into a kind.
const LEAST_SHARE: f64 = 0.05;
/// The least chance of a read that fits somewhere.
const STRANGE: f64 = 0.01;

/// The size of a chromosome, and how often each chain fits in it.
struct Fitted {
    size: f64,
    fits: Vec<f64>,
}

pub(super) struct Search<'a> {
    places: &'a Places,
    chains: &'a [Chain],
    kinds: &'a [Kind],
    /// How well each copy fits each kind, from 0 for the best one.
    fits: Vec<Vec<f64>>,
    known: HashMap<Row, Fitted>,
}

impl<'a> Search<'a> {
    pub(super) fn new(
        places: &'a Places,
        chains: &'a [Chain],
        kinds: &'a [Kind],
        mut fits: Vec<Vec<f64>>,
    ) -> Self {
        for fits in &mut fits {
            let most = fits.iter().copied().fold(f64::MIN, f64::max);
            for fit in fits {
                *fit = (*fit - most).max(LEAST_FIT);
            }
        }
        Self {
            places,
            chains,
            kinds,
            fits,
            known: HashMap::new(),
        }
    }

    fn blocks(&self, row: &[usize]) -> Vec<(Block, Option<usize>)> {
        let mut blocks = vec![(Block::Left, None)];
        for kind in row {
            let own = &self.kinds[*kind];
            blocks.push((Block::Repeat, None));
            if own.is_spaced {
                blocks.push((Block::Spacer, None));
            }
            blocks.push((Block::Gene, Some(*kind)));
            let next = if own.is_last {
                Block::Right
            } else {
                Block::After
            };
            blocks.push((next, None));
        }
        blocks
    }

    /// The chance of the copies of a chain at some blocks of a chromosome.
    fn fit(&self, blocks: &[(Block, Option<usize>)], chain: &Chain) -> f64 {
        let mut sum = 0.0;
        for ((block, kind), (shown, copy)) in blocks.iter().zip(&chain.pieces) {
            if block != shown {
                return 0.0;
            }
            if let (Some(kind), Some(copy)) = (kind, copy) {
                sum += self.fits[*copy][*kind];
            }
        }
        sum.exp()
    }

    fn fitted(&self, row: &[usize]) -> Fitted {
        let blocks = self.blocks(row);
        let sizes = blocks.iter().map(|(block, _)| self.places.size(*block));
        let fits = |chain: &Chain| {
            let windows = blocks.windows(chain.pieces.len());
            windows.map(|window| self.fit(window, chain)).sum::<f64>()
        };
        Fitted {
            size: sizes.sum::<usize>() as f64,
            fits: self.chains.iter().map(fits).collect(),
        }
    }

    /// How well a pair explains the reads. A read starts at each place with the same chance, so a
    /// longer chromosome needs more reads.
    fn score(&mut self, pair: &Pair) -> f64 {
        for row in pair {
            if !self.known.contains_key(row) {
                let fitted = self.fitted(row);
                self.known.insert(row.clone(), fitted);
            }
        }
        let [one, two] = [0, 1].map(|side: usize| &self.known[&pair[side]]);
        let mut sum = 0.0;
        for (chain, (first, second)) in self.chains.iter().zip(one.fits.iter().zip(&two.fits)) {
            let starts = one.size + two.size + 2.0 * chain.size as f64;
            sum += ((first + second + NOWHERE.exp()) / starts).ln();
        }
        let unusual = pair.iter().filter(|row| row.len() != USUAL).count();
        sum - UNUSUAL * unusual as f64
    }

    /// The pairs that differ from a pair by one step.
    fn near(&self, pair: &Pair) -> Vec<Pair> {
        let all = 0..self.kinds.len();
        let (ends, inner): (Row, Row) = all.partition(|kind| self.kinds[*kind].is_last);
        let mut found = Vec::new();
        for (own, other) in [(&pair[0], &pair[1]), (&pair[1], &pair[0])] {
            for at in 0..own.len() {
                for kind in &inner {
                    let mut more = own.clone();
                    more.insert(at, *kind);
                    found.push([more, other.clone()]);
                }
                let is_end = at + 1 == own.len();
                for kind in if is_end { &ends } else { &inner } {
                    let mut turned = own.clone();
                    turned[at] = *kind;
                    found.push([turned, other.clone()]);
                }
                if !is_end {
                    let mut less = own.clone();
                    let kind = less.remove(at);
                    found.push([less.clone(), other.clone()]);
                    for to in 0..other.len() {
                        let mut more = other.clone();
                        more.insert(to, kind);
                        found.push([less.clone(), more]);
                    }
                }
                // The chromosomes change their right parts.
                for to in 0..other.len() {
                    let one = [&own[..at], &other[to..]].concat();
                    let two = [&other[..to], &own[at..]].concat();
                    found.push([one, two]);
                }
            }
        }
        for pair in &mut found {
            pair.sort_unstable();
        }
        found
    }

    /// Chromosomes with the copies that some reads show side by side, the most common ones first.
    /// The last one has the kind `end` alone.
    fn rows(&self, end: usize) -> Vec<Row> {
        let mut rows: BTreeMap<Row, usize> = BTreeMap::new();
        for chain in self.chains {
            let copies = chain.pieces.iter().filter_map(|(_, copy)| *copy);
            let kinds = copies.filter_map(|copy| {
                let fits = self.fits[copy].iter().enumerate();
                let best = fits.max_by(|one, two| one.1.total_cmp(two.1));
                best.map(|(kind, _)| kind)
            });
            let mut row: Row = kinds.collect();
            if row.last().is_none_or(|kind| !self.kinds[*kind].is_last) {
                row.push(end);
            }
            *rows.entry(row).or_default() += 1;
        }
        rows.remove(&vec![end]);
        let mut rows: Vec<(Row, usize)> = rows.into_iter().collect();
        rows.sort_by_key(|(_, count)| std::cmp::Reverse(*count));
        let rows = rows.into_iter().take(MOST_ROWS).map(|(row, _)| row);
        rows.chain([vec![end]]).collect()
    }

    /// The pairs that explain the reads, the best first, with their chances.
    pub(super) fn pairs(&mut self) -> Vec<(Pair, f64)> {
        let Some(end) = self.kinds.iter().position(|kind| kind.is_last) else {
            return Vec::new();
        };
        let rows = self.rows(end);
        let mut best = f64::MIN;
        // The sum of the chances has one order, so the same reads always give the same chances.
        let mut scores = BTreeMap::new();
        for (at, one) in rows.iter().enumerate() {
            for two in &rows[at..] {
                let mut pair = [one.clone(), two.clone()];
                pair.sort_unstable();
                let score = self.score(&pair);
                best = best.max(score);
                scores.insert(pair, score);
            }
        }
        let first = scores.iter();
        let mut open: Vec<(f64, Pair)> =
            first.map(|(pair, score)| (*score, pair.clone())).collect();
        for _ in 0..MOST_PAIRS {
            let next = (0..open.len()).max_by(|one, two| open[*one].0.total_cmp(&open[*two].0));
            let Some((score, pair)) = next.map(|next| open.swap_remove(next)) else {
                break;
            };
            if is_below(score, best - WORSE) {
                break;
            }
            for near in self.near(&pair) {
                if !scores.contains_key(&near) {
                    let score = self.score(&near);
                    best = best.max(score);
                    scores.insert(near.clone(), score);
                    open.push((score, near));
                }
            }
        }
        let sum: f64 = scores.values().map(|score| (score - best).exp()).sum();
        let chances = scores.into_iter();
        let mut chances: Vec<(Pair, f64)> = chances
            .map(|(pair, score)| (pair, (score - best).exp() / sum))
            .filter(|(_, chance)| is_below(LEAST_CHANCE, *chance))
            .collect();
        chances.sort_by(|one, two| two.1.total_cmp(&one.1).then_with(|| one.0.cmp(&two.0)));
        chances
    }

    /// The copies of each kind where the reads fit best on a pair, and the number of reads that fit
    /// nowhere.
    pub(super) fn placed(&self, pair: &Pair) -> (Vec<Group>, usize) {
        let mut groups = vec![Group::new(); self.kinds.len()];
        let mut strange = 0;
        let rows = pair.each_ref().map(|row| self.blocks(row));
        for chain in self.chains {
            let mut shares = vec![BTreeMap::<usize, f64>::new(); chain.pieces.len()];
            let mut all = 0.0;
            for window in rows.iter().flat_map(|row| row.windows(chain.pieces.len())) {
                let chance = self.fit(window, chain);
                all += chance;
                for (share, (_, kind)) in shares.iter_mut().zip(window) {
                    if let Some(kind) = kind {
                        *share.entry(*kind).or_default() += chance;
                    }
                }
            }
            if is_below(all, STRANGE) {
                strange += 1;
                continue;
            }
            for (share, (_, copy)) in shares.iter().zip(&chain.pieces) {
                for (kind, chance) in share {
                    if is_below(all * LEAST_SHARE, *chance) {
                        groups[*kind].extend(copy);
                    }
                }
            }
        }
        for members in &mut groups {
            members.sort_unstable();
        }

        (groups, strange)
    }
}

#[cfg(test)]
mod tests {
    use super::super::Kind;
    use super::super::blocks::{Block, Places};
    use super::super::copy::Chain;
    use super::super::made::Made;
    use super::{Pair, Search};

    fn kind(is_spaced: bool, is_last: bool) -> Kind {
        Kind {
            is_spaced,
            is_last,
            marks: Vec::new(),
            reads: Vec::new(),
        }
    }

    /// The gene, another gene, a copy with a spacer, and the pseudogene.
    fn kinds() -> [Kind; 4] {
        [
            kind(false, false),
            kind(false, false),
            kind(true, false),
            kind(true, true),
        ]
    }

    /// A chain from text such as `L N 0 A N S 3 R`. A number is a copy of this kind.
    fn chain(text: &str, copies: &mut Vec<Vec<f64>>) -> Chain {
        let pieces = text.split(' ').map(|word| match word {
            "L" => (Block::Left, None),
            "N" => (Block::Repeat, None),
            "A" => (Block::After, None),
            "S" => (Block::Spacer, None),
            "R" => (Block::Right, None),
            kind => {
                let kind: usize = kind.parse().unwrap();
                let fits = (0..4).map(|own| if own == kind { -1.0 } else { -13.0 });
                copies.push(fits.collect());
                (Block::Gene, Some(copies.len() - 1))
            }
        });
        Chain {
            pieces: pieces.collect(),
            size: 1_000,
        }
    }

    fn chains(texts: &[(&str, usize)]) -> (Vec<Chain>, Vec<Vec<f64>>) {
        let mut copies = Vec::new();
        let texts = texts.iter().flat_map(|(text, count)| vec![*text; *count]);
        let chains = texts.map(|text| chain(text, &mut copies)).collect();
        (chains, copies)
    }

    fn places() -> Places {
        Made::new().places
    }

    #[test]
    fn a_chromosome_has_the_blocks_of_its_copies() {
        let (places, kinds) = (places(), kinds());
        let search = Search::new(&places, &[], &kinds, Vec::new());
        let blocks = |row: &[usize]| {
            let text = |(block, kind): (Block, Option<usize>)| match kind {
                Some(kind) => kind.to_string(),
                None => format!("{block:?}"),
            };
            let blocks = search.blocks(row).into_iter().map(text);
            blocks.collect::<Vec<_>>().join(" ")
        };
        assert_eq!(blocks(&[3]), "Left Repeat Spacer 3 Right");
        assert_eq!(
            blocks(&[0, 2, 3]),
            "Left Repeat 0 After Repeat Spacer 2 After Repeat Spacer 3 Right"
        );
    }

    #[test]
    fn a_chain_fits_where_its_blocks_are() {
        let (places, kinds) = (places(), kinds());
        let (chains, copies) = chains(&[
            ("N 0 A", 1),
            ("A N", 1),
            ("L N S 3 R", 1),
            ("0 A N 1", 1),
            ("L N 0 A N S 3 R", 1),
            ("L N 0 A N S 3 R", 1),
        ]);
        let search = Search::new(&places, &chains, &kinds, copies);
        let of = |row: &[usize]| search.fitted(row);
        let near = |fits: &[f64], expected: &[f64]| {
            assert_eq!(fits.len(), expected.len());
            for (one, two) in fits.iter().zip(expected) {
                assert!((one - two).abs() < 1e-9, "{fits:?} {expected:?}");
            }
        };
        let worse = (-12.0_f64).exp();
        near(&of(&[0, 3]).fits, &[1.0, 1.0, 0.0, 0.0, 1.0, 1.0]);
        near(&of(&[3]).fits, &[0.0, 0.0, 1.0, 0.0, 0.0, 0.0]);
        near(&of(&[0, 0, 3]).fits, &[2.0, 2.0, 0.0, worse, 0.0, 0.0]);
        near(
            &of(&[1, 1, 3]).fits,
            &[2.0 * worse, 2.0, 0.0, worse, 0.0, 0.0],
        );
        // The sizes of the left side, two repeats, the gene, the bases after it, the spacer, the
        // pseudogene and the right side.
        let size = 600 + 400 + 1_500 + 500 + 400 + 300 + 1_500 + 700;
        near(&[of(&[0, 3]).size], &[f64::from(size)]);
    }

    #[test]
    fn a_bad_fit_has_a_limit() {
        let (places, kinds) = (places(), kinds());
        let fits = vec![vec![-100.0, -5.0, -36.0, -4.0]];
        let search = Search::new(&places, &[], &kinds, fits);
        assert_eq!(search.fits, [[-30.0, -1.0, -30.0, 0.0]]);
    }

    #[test]
    fn a_pair_is_worth_the_chances_of_its_reads() {
        let (places, kinds) = (places(), kinds());
        let (chains, copies) = chains(&[("N 0 A", 1), ("N S 3 R", 1)]);
        let mut search = Search::new(&places, &chains, &kinds, copies);
        let (usual, none) = (5_900.0, 3_500.0);
        let nowhere = (-7.0_f64).exp();
        let score = search.score(&[vec![0, 3], vec![0, 3]]);
        let expected = 2.0 * ((2.0 + nowhere) / (2.0 * usual + 2_000.0_f64)).ln();
        assert!((score - expected).abs() < 1e-9, "{score} {expected}");
        let score = search.score(&[vec![0, 3], vec![3]]);
        let starts: f64 = usual + none + 2_000.0;
        let expected = ((1.0 + nowhere) / starts).ln() + ((2.0 + nowhere) / starts).ln() - 1.0;
        assert!((score - expected).abs() < 1e-9, "{score} {expected}");
        let score = search.score(&[vec![3], vec![3]]);
        let starts: f64 = 2.0 * none + 2_000.0;
        let expected = (nowhere / starts).ln() + ((2.0 + nowhere) / starts).ln() - 2.0;
        assert!((score - expected).abs() < 1e-9, "{score} {expected}");
    }

    #[test]
    fn one_step_changes_a_pair() {
        let places = places();
        let kinds = [kind(false, false), kind(true, false), kind(true, true)];
        let search = Search::new(&places, &[], &kinds, Vec::new());
        let near = |pair: Pair| {
            let mut near = search.near(&pair);
            near.retain(|own| *own != pair);
            near.sort();
            near.dedup();
            near
        };
        assert_eq!(
            near([vec![2], vec![2]]),
            [[vec![0, 2], vec![2]], [vec![1, 2], vec![2]]]
        );
        assert_eq!(
            near([vec![0, 2], vec![1, 2]]),
            [
                // Other copies, one copy more, and one less.
                [vec![0, 0, 2], vec![1, 2]],
                [vec![0, 1, 2], vec![0, 2]],
                [vec![0, 1, 2], vec![1, 2]],
                [vec![0, 1, 2], vec![2]],
                [vec![0, 2], vec![0, 2]],
                [vec![0, 2], vec![1, 0, 2]],
                [vec![0, 2], vec![1, 1, 2]],
                [vec![0, 2], vec![2]],
                [vec![1, 0, 2], vec![1, 2]],
                [vec![1, 0, 2], vec![2]],
                [vec![1, 2], vec![1, 2]],
                [vec![1, 2], vec![2]],
            ]
        );
        // The chromosomes change their right parts, or a copy goes from one to the other.
        let far = near([vec![0, 1, 1, 2], vec![2]]);
        assert!(far.contains(&[vec![0, 1, 2], vec![1, 2]]));
        assert!(far.contains(&[vec![0, 2], vec![1, 1, 2]]));
        let ends = [kind(false, false), kind(true, true), kind(false, true)];
        let search = Search::new(&places, &[], &ends, Vec::new());
        let other = search.near(&[vec![1], vec![1]]);
        assert!(other.contains(&[vec![1], vec![2]]));
        assert!(!other.contains(&[vec![0], vec![1]]));
    }

    #[test]
    fn reads_show_the_first_chromosomes() {
        let (places, kinds) = (places(), kinds());
        let rows = |texts: &[(&str, usize)]| {
            let (chains, copies) = chains(texts);
            Search::new(&places, &chains, &kinds, copies).rows(3)
        };
        assert_eq!(rows(&[]), [[3]]);
        // The most common ones are the first, and the usual end is always there once.
        assert_eq!(
            rows(&[
                ("N 0 A", 1),
                ("N 1 A N S 3 R", 2),
                ("N 1 A", 1),
                ("L N S 3 R", 5),
                ("L N", 5)
            ]),
            [vec![1, 3], vec![0, 3], vec![3]]
        );
        let many = rows(&[
            ("N 0 A", 1),
            ("N 1 A", 2),
            ("N 2 A", 3),
            ("0 A N 0", 4),
            ("0 A N 1", 5),
            ("1 A N 0", 6),
            ("1 A N 1", 7),
        ]);
        assert_eq!(many.len(), 7);
        assert_eq!(many[0], [1, 1, 3]);
        assert!(!many.contains(&vec![0, 3]));
    }

    #[test]
    fn the_best_pair_explains_all_reads() {
        let (places, kinds) = (places(), kinds());
        let pairs = |texts: &[(&str, usize)]| {
            let (chains, copies) = chains(texts);
            let pairs = Search::new(&places, &chains, &kinds, copies).pairs();
            let sum: f64 = pairs.iter().map(|(_, chance)| chance).sum();
            assert!(sum > 0.95 && sum < 1.0 + 1e-9, "{sum}");
            assert!(pairs.is_sorted_by(|one, two| one.1 >= two.1));
            assert!(pairs.iter().all(|(_, chance)| *chance > 1e-4));
            pairs
        };
        let usual = pairs(&[("L N 0 A N S 3 R", 10), ("L N 1 A N S 3 R", 10)]);
        assert_eq!(usual[0].0, [[0, 3], [1, 3]]);
        assert!(usual[0].1 > 0.99);
        let odd = pairs(&[
            ("L N 0 A N 0 A", 5),
            ("0 A N S 2 A N S 3 R", 10),
            ("L N S 3 R", 10),
        ]);
        assert_eq!(odd[0].0, [vec![0, 0, 2, 3], vec![3]], "{odd:?}");
        // Nothing tells which of the two chromosomes has the copy.
        let open = pairs(&[("L N", 10), ("N 0 A", 20), ("N 1 A", 10), ("N S 3 R", 20)]);
        assert!(open[0].1 < 0.9, "{open:?}");
        // No copy stands at the place of the pseudogene.
        let mut search = Search::new(&places, &[], &kinds[..3], Vec::new());
        assert_eq!(search.pairs(), []);
    }

    #[test]
    fn each_copy_goes_where_its_read_fits() {
        let (places, kinds) = (places(), kinds());
        let (chains, copies) = chains(&[
            ("L N 0 A N S 3 R", 1),
            ("N 1 A", 1),
            ("L N S 3 R", 1),
            ("N 0 A N S 2 A", 1),
        ]);
        let mut copies = copies;
        // A copy that fits both genes.
        copies[2] = vec![-1.0, -2.0, -13.0, -13.0];
        let search = Search::new(&places, &chains, &kinds, copies);
        let (groups, strange) = search.placed(&[vec![0, 3], vec![1, 3]]);
        assert_eq!(groups, [vec![0, 2], vec![2], vec![], vec![1]]);
        assert_eq!(strange, 2);
    }
}
