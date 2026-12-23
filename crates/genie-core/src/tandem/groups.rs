//! Groups of copies with the same sequence, and the share of errors at each place.

use super::copy::{Copy, GONE, NONE};
use crate::alignment::REVERSE;
use crate::calling::is_biased;

/// The share of the depth of one chromosome that must show a difference, and the fewest copies.
const LEAST_PART: f64 = 0.3;
const LEAST_COPIES: usize = 3;
/// The least and the most share of errors at a place before the groups show it.
const LEAST_ERROR: f64 = 0.01;
const MOST_ERROR: f64 = 0.06;
/// The share of errors over which one place is not enough to split a group.
const HIGH_ERROR: f64 = 0.02;
/// One missing base in this many makes reads noisy. A gap of one or two bases then says nothing.
const NOISY: usize = 200;
const SHORT: usize = 2;
/// The most equal bases in a row where a missing base counts.
const LONGEST_RUN: usize = 2;
/// The weight of the usual share of errors in the share at a place, as a number of copies, and the
/// most errors at a place.
const PRIOR: f64 = 5.0;
const WORST: f64 = 0.4;
/// What a split must explain better, and what each place where two groups differ must explain
/// better in good and in noisy reads. All values of this kind are logarithms of chances.
const SPLIT: f64 = 10.0;
const SITE: f64 = 7.0;
const NOISY_SITE: f64 = 12.0;
/// What two groups that say the same explain better as one.
const JOIN: f64 = 3.0;
/// The cost of another block beside a copy.
const OTHER_BLOCK: f64 = -9.0;
/// The most places that start a split, and the most steps of a split.
const MOST_SEEDS: usize = 80;
const MOST_STEPS: usize = 6;

/// The copies in a group, in their order.
pub(super) type Group = Vec<usize>;

/// The number of copies with each base and without the base at a place.
fn votes(copies: &[Copy], members: &[usize], site: usize) -> [usize; 5] {
    let mut votes = [0; 5];
    for copy in members {
        if let Some(vote) = votes.get_mut(usize::from(copies[*copy].shown[site])) {
            *vote += 1;
        }
    }
    votes
}

/// The code that most of the copies in a group have at each site.
pub(super) fn consensus(copies: &[Copy], members: &[usize], sites: &[usize]) -> Vec<u8> {
    let one = |site: &usize| {
        let votes = votes(copies, members, *site);
        // The first code of those with the same votes.
        let most = (0..votes.len()).rev().max_by_key(|code| votes[*code]);
        most.filter(|code| votes[*code] > 0)
            .map_or(NONE, |code| code as u8)
    };
    sites.iter().map(one).collect()
}

/// Takes away the gaps of one or two bases when the reads are noisy.
pub(super) fn clean(copies: &mut [Copy]) {
    let is_short = |gap: &[u8]| gap[0] == GONE && gap.len() <= SHORT;
    let mut gaps = 0;
    for copy in &*copies {
        let runs = copy.shown.chunk_by(|one, two| one == two);
        gaps += runs
            .filter(|gap| is_short(gap))
            .map(<[u8]>::len)
            .sum::<usize>();
    }
    let bases: usize = copies.iter().map(|copy| copy.alignment.bases.len()).sum();
    if gaps * NOISY <= bases {
        return;
    }
    for copy in copies {
        for run in copy.shown.chunk_by_mut(|one, two| one == two) {
            if is_short(run) {
                run.fill(NONE);
            }
        }
    }
}

/// The places where copies differ, and how likely an error is at each of them.
pub(super) struct Model<'a> {
    copies: &'a [Copy],
    /// The bases of the gene and of the block after it. The two sites after them tell the blocks
    /// beside a copy.
    unit: usize,
    least: usize,
    error: f64,
    sites: Vec<usize>,
    /// The weights of an equal and of another base at each site.
    weights: Vec<[f64; 2]>,
}

fn weights(error: f64) -> [f64; 2] {
    [(1.0 - error).ln(), (error / 2.0).ln()]
}

impl<'a> Model<'a> {
    /// `unit` are the bases of the gene and of the block after it, and `depth` is the depth of one
    /// chromosome.
    pub(super) fn new(copies: &'a [Copy], unit: &[u8], depth: f64) -> Self {
        let least = ((depth * LEAST_PART).round() as usize).max(LEAST_COPIES);
        let mut sites = Vec::new();
        let (mut all, mut wrong) = (0, 0);
        let mut site = 0;
        for run in unit.chunk_by(|one, two| one == two) {
            for _ in run {
                let votes = clear_votes(copies, site, run.len() <= LONGEST_RUN);
                let mut order = votes;
                order.sort_unstable();
                if order[3] >= least {
                    sites.push(site);
                } else {
                    let shown: usize = votes[..usize::from(GONE)].iter().sum();
                    all += shown;
                    wrong += shown.saturating_sub(order[4]);
                }
                site += 1;
            }
        }
        sites.extend([unit.len(), unit.len() + 1]);
        let error = (wrong as f64 / all.max(1) as f64).clamp(LEAST_ERROR, MOST_ERROR);
        Self {
            copies,
            unit: unit.len(),
            least,
            error,
            weights: vec![weights(error); sites.len()],
            sites,
        }
    }

    /// The copies in groups that differ at some places.
    pub(super) fn groups(&self) -> Vec<Group> {
        let mut open = vec![(0..self.copies.len()).collect::<Group>()];
        let mut groups = Vec::new();
        while let Some(members) = open.pop() {
            match self.split(&members) {
                Some(two) => open.extend(two),
                None if members.len() >= self.least => groups.push(members),
                None => {}
            }
        }
        groups
    }

    pub(super) fn consensus(&self, members: &[usize]) -> Vec<u8> {
        consensus(self.copies, members, &self.sites)
    }

    /// Takes the share of errors at each place from the groups. Many Nanopore reads have the same
    /// error at some places.
    pub(super) fn learn(&mut self, groups: &[Group]) {
        let own: Vec<Vec<u8>> = groups.iter().map(|group| self.consensus(group)).collect();
        for (index, site) in self.sites.iter().enumerate() {
            let (mut wrong, mut all) = (0.0, 0.0);
            for (members, own) in groups.iter().zip(&own) {
                let votes = votes(self.copies, members, *site);
                let shown: usize = votes.iter().sum();
                let right = votes.get(usize::from(own[index])).copied().unwrap_or(0);
                all += shown as f64;
                wrong += (shown - right) as f64;
            }
            let share = (wrong + PRIOR * self.error) / (all + PRIOR);
            self.weights[index] = weights(share.clamp(self.error, WORST));
        }
    }

    /// Joins the groups whose differences can be errors.
    pub(super) fn join(&self, groups: &mut Vec<Group>) {
        loop {
            let pairs = (0..groups.len()).flat_map(|one| (0..one).map(move |two| (one, two)));
            let joined = pairs.map(|(one, two)| {
                let (gain, members) = self.joined(&groups[one], &groups[two]);
                (gain, one, two, members)
            });
            let best = joined.max_by(|one, two| one.0.total_cmp(&two.0));
            let Some((gain, one, two, members)) = best else {
                return;
            };
            if gain <= 0.0 {
                return;
            }
            groups.remove(one);
            groups[two] = members;
        }
    }

    /// Two groups as one, and what that explains better.
    fn joined(&self, one: &[usize], two: &[usize]) -> (f64, Group) {
        let mut members = [one, two].concat();
        members.sort_unstable();
        members.dedup();
        let joined = self.consensus(&members);
        let sides = [one, two].map(|side| (side, self.consensus(side)));
        // Each site where the two groups explain more than one must do so by more than its weight.
        let lost = |index: usize| {
            let of = |(side, own): &(&[usize], Vec<u8>)| {
                let one = |copy: &usize| {
                    self.fit_at(*copy, index, own[index]) - self.fit_at(*copy, index, joined[index])
                };
                side.iter().map(one).sum::<f64>()
            };
            let weight = if self.error > LEAST_ERROR {
                NOISY_SITE
            } else {
                SITE
            };
            (sides.iter().map(of).sum::<f64>() - weight).max(0.0)
        };
        let lost: f64 = (0..self.sites.len()).map(lost).sum();
        (JOIN - lost, members)
    }

    fn fit_at(&self, copy: usize, index: usize, base: u8) -> f64 {
        let site = self.sites[index];
        let own = self.copies[copy].shown[site];
        if own == NONE || base == NONE {
            0.0
        } else if site < self.unit {
            self.weights[index][usize::from(own != base)]
        } else if own == base {
            0.0
        } else {
            OTHER_BLOCK
        }
    }

    /// How well a copy fits a consensus.
    pub(super) fn fit(&self, copy: usize, consensus: &[u8]) -> f64 {
        let bases = consensus.iter().enumerate();
        bases
            .map(|(index, base)| self.fit_at(copy, index, *base))
            .sum()
    }

    /// The two groups that explain some copies best. Nothing when one group explains them as well.
    fn split(&self, members: &[usize]) -> Option<[Group; 2]> {
        // The sites where some copies have a second base, most of them first.
        let mut seeds = Vec::new();
        for (index, site) in self.sites.iter().enumerate() {
            let votes = votes(self.copies, members, *site);
            let mut order = [0, 1, 2, 3, 4];
            order.sort_by_key(|code| std::cmp::Reverse(votes[*code]));
            if votes[order[1]] >= self.least {
                seeds.push((votes[order[1]], index, order[1] as u8));
            }
        }
        seeds.sort_unstable_by(|one, two| two.cmp(one));
        let whole = self.consensus(members);
        let before: f64 = members.iter().map(|copy| self.fit(*copy, &whole)).sum();
        let mut best = None;
        let mut most = SPLIT;
        for (_, index, code) in seeds.into_iter().take(MOST_SEEDS) {
            let shown = |copy: &usize| self.copies[*copy].shown[self.sites[index]];
            let known = members.iter().copied().filter(|copy| shown(copy) != NONE);
            let (one, two) = known.partition(|copy| shown(copy) == code);
            let (after, two) = self.settled(members, [one, two]);
            if after - before > most && self.is_apart(&two) {
                most = after - before;
                best = Some(two);
            }
        }
        best
    }

    /// Puts each copy into the better of two groups until no copy moves, and how well they fit.
    fn settled(&self, members: &[usize], mut two: [Group; 2]) -> (f64, [Group; 2]) {
        let mut after = f64::MIN;
        for _ in 0..MOST_STEPS {
            let own = [0, 1].map(|side: usize| self.consensus(&two[side]));
            let mut next = [Vec::new(), Vec::new()];
            after = 0.0;
            for copy in members {
                let fits = [0, 1].map(|side: usize| self.fit(*copy, &own[side]));
                let side = usize::from(fits[1] >= fits[0]);
                after += fits[side];
                next[side].push(*copy);
            }
            if next == two {
                break;
            }
            two = next;
        }
        (after, two)
    }

    /// Whether two groups are large enough, and differ at enough sites where both agree with
    /// themselves.
    fn is_apart(&self, two: &[Group; 2]) -> bool {
        let pure = |members: &Group, site: usize| {
            let votes = votes(self.copies, members, site);
            let shown: usize = votes.iter().sum();
            let most = (0..votes.len()).rev().max_by_key(|code| votes[*code])?;
            (shown >= self.least && votes[most] * 10 >= shown * 7).then_some(most)
        };
        let weight = |site: &usize| match (pure(&two[0], *site), pure(&two[1], *site)) {
            (Some(one), Some(two)) if one != two => {
                if *site < self.unit {
                    1
                } else {
                    2
                }
            }
            _ => 0,
        };
        let apart: usize = self.sites.iter().map(weight).sum();
        let least = if self.error > HIGH_ERROR { 2 } else { 1 };
        two.iter().all(|members| members.len() >= self.least) && apart >= least
    }
}

/// The votes of all copies at a site without the votes that are often errors.
fn clear_votes(copies: &[Copy], site: usize, can_miss: bool) -> [usize; 5] {
    let mut strands = [[0_u32; 2]; 5];
    for copy in copies {
        if let Some(one) = strands.get_mut(usize::from(copy.shown[site])) {
            one[usize::from(copy.alignment.has(REVERSE))] += 1;
        }
    }
    let mut votes = [0; 5];
    for (code, vote) in votes.iter_mut().enumerate() {
        // Errors of Nanopore reads are often on one strand.
        if !is_biased(&strands, code) && (can_miss || code < usize::from(GONE)) {
            *vote = strands[code].iter().sum::<u32>() as usize;
        }
    }
    votes
}

#[cfg(test)]
mod tests {
    use super::super::copy::{Copy, GONE, NONE};
    use super::super::made::read_of;
    use super::{Model, clean, clear_votes, consensus, votes, weights};

    /// The bases of a made-up gene of 40 bases without a repeat, and with a run of three `A`.
    const UNIT: &[u8] = b"ACGTACGTACGTACGTACGTCAAAGTACGTACGTACGTAC";

    /// A copy as the gene with some other codes. The blocks beside it are not known.
    fn copy(changes: &[(usize, u8)], is_reverse: bool) -> Copy {
        let code = |base: &u8| b"ACGT".iter().position(|one| one == base).unwrap() as u8;
        let mut shown: Vec<u8> = UNIT.iter().map(code).collect();
        shown.extend([NONE, NONE]);
        for (site, code) in changes {
            shown[*site] = *code;
        }
        Copy {
            shown,
            alignment: read_of("r", UNIT.to_vec(), is_reverse),
        }
    }

    /// A number of copies with the same codes at some places.
    type Set<'a> = (usize, &'a [(usize, u8)]);

    /// Copies on both strands in turn, for each set.
    fn copies(sets: &[Set]) -> Vec<Copy> {
        let copies = sets
            .iter()
            .flat_map(|(count, changes)| (0..*count).map(|own| copy(changes, own % 2 == 1)));
        copies.collect()
    }

    fn groups(copies: &[Copy], depth: f64) -> Vec<Vec<usize>> {
        let mut groups = Model::new(copies, UNIT, depth).groups();
        groups.sort();
        groups
    }

    #[test]
    fn most_copies_give_the_consensus() {
        let copies = copies(&[
            (3, &[]),
            (2, &[(0, 1), (1, NONE)]),
            (3, &[(0, 2), (1, GONE)]),
        ]);
        let all: Vec<usize> = (0..8).collect();
        assert_eq!(votes(&copies, &all, 0), [3, 2, 3, 0, 0]);
        assert_eq!(votes(&copies, &all, 1), [0, 3, 0, 0, 3]);
        assert_eq!(votes(&copies, &[3, 4], 1), [0; 5]);
        // The first code of two with the same votes.
        assert_eq!(consensus(&copies, &all, &[0, 1, 2]), [0, 1, 2]);
        assert_eq!(consensus(&copies, &all[3..], &[0, 1]), [2, GONE]);
        assert_eq!(consensus(&copies, &[3, 4], &[1, 3]), [NONE, 3]);
    }

    #[test]
    fn short_gaps_say_nothing_in_noisy_reads() {
        let gaps: &[(usize, u8)] = &[
            (3, GONE),
            (7, GONE),
            (8, GONE),
            (11, GONE),
            (12, GONE),
            (13, GONE),
        ];
        // Three missing bases in short gaps for the 40 bases of a copy. The long gap is no error.
        let noisy = |usual: usize| {
            let mut copies = copies(&[(1, gaps), (usual, &[])]);
            clean(&mut copies);
            let first = copies.swap_remove(0).shown;
            [3, 7, 8, 11, 12, 13].map(|site| first[site])
        };
        assert_eq!(noisy(13), [NONE, NONE, NONE, GONE, GONE, GONE]);
        assert_eq!(noisy(14), [GONE; 6]);
    }

    #[test]
    fn votes_on_one_strand_are_errors() {
        let one: &[(usize, u8)] = &[(5, 3), (6, GONE)];
        let mut all = copies(&[(40, &[]), (24, one)]);
        assert_eq!(clear_votes(&all, 5, true), [0, 40, 0, 24, 0]);
        assert_eq!(clear_votes(&all, 6, true), [0, 0, 40, 0, 24]);
        assert_eq!(clear_votes(&all, 6, false), [0, 0, 40, 0, 0]);
        for own in &mut all[40..] {
            own.alignment.flags = 0;
        }
        assert_eq!(clear_votes(&all, 5, true), [0, 40, 0, 0, 0]);
    }

    #[test]
    fn a_model_has_the_sites_with_two_bases() {
        let sites = |copies: &[Copy], depth: f64| Model::new(copies, UNIT, depth).sites;
        let two: &[(usize, u8)] = &[(5, 3), (22, GONE), (30, GONE)];
        let few = copies(&[(10, &[]), (3, two)]);
        // A missing base in the run of `A` says nothing.
        assert_eq!(sites(&few, 0.0), [5, 30, 40, 41]);
        assert_eq!(sites(&few, 11.0), [5, 30, 40, 41]);
        assert_eq!(sites(&few, 12.0), [40, 41]);
        let error = |copies: &[Copy]| Model::new(copies, UNIT, 10.0).error;
        assert!((error(&few) - 0.01).abs() < 1e-9);
        // Two wrong bases in each copy, at another place in each.
        let wrong = |count: usize| {
            let own = (0..10).map(|number| {
                let sites = (0..count).map(|site| (number + 10 * site, 9));
                copy(&sites.collect::<Vec<_>>(), number % 2 == 1)
            });
            let mut own: Vec<Copy> = own.collect();
            for copy in &mut own {
                for (site, code) in copy.shown.iter_mut().enumerate() {
                    if *code == 9 {
                        let right = b"ACGT".iter().position(|one| *one == UNIT[site]).unwrap();
                        *code = (right as u8 + 1) % 4;
                    }
                }
            }
            own
        };
        assert!((error(&wrong(1)) - 0.025).abs() < 1e-9);
        assert!((error(&wrong(2)) - 0.05).abs() < 1e-9);
        assert!((error(&wrong(3)) - 0.06).abs() < 1e-9);
    }

    #[test]
    fn copies_with_other_bases_are_other_groups() {
        let first = |count: usize| (0..count).collect::<Vec<usize>>();
        let same = copies(&[(8, &[])]);
        assert_eq!(groups(&same, 8.0), [first(8)]);
        let two = copies(&[(8, &[]), (8, &[(5, 3)])]);
        assert_eq!(groups(&two, 8.0), [first(8), (8..16).collect()]);
        // One copy with another base is an error.
        let error = copies(&[(8, &[]), (1, &[(5, 3)])]);
        assert_eq!(groups(&error, 8.0), [first(9)]);
        // Two few copies are no group.
        let few = copies(&[(2, &[])]);
        assert_eq!(groups(&few, 1.0), Vec::<Vec<usize>>::new());
        let three = copies(&[(8, &[]), (8, &[(5, 3)]), (8, &[(5, 3), (9, 0)])]);
        assert_eq!(
            groups(&three, 8.0),
            [first(8), (8..16).collect(), (16..24).collect()]
        );
    }

    #[test]
    fn the_blocks_beside_the_copies_tell_them_apart() {
        let two = copies(&[
            (6, &[(40, 0), (41, 0)]),
            (6, &[(40, 1), (41, 0)]),
            (3, &[(41, 0)]),
        ]);
        let found = groups(&two, 6.0);
        assert_eq!(found.len(), 2);
        assert_eq!(found[1][..6], [6, 7, 8, 9, 10, 11]);
    }

    #[test]
    fn noisy_copies_need_two_places() {
        // One wrong base in 25 at other places.
        let with = |changes: &[(usize, u8)]| {
            let own = (0..32).map(|number| {
                let mut copy = copy(if number < 16 { &[] } else { changes }, number % 2 == 1);
                for site in [number % 5 + 25, number % 7 + 32] {
                    copy.shown[site] = (copy.shown[site] + 1 + (number / 8) as u8 % 3) % 4;
                }
                copy
            });
            own.collect::<Vec<Copy>>()
        };
        let one = with(&[(5, 3)]);
        assert!(Model::new(&one, UNIT, 16.0).error > 0.02);
        assert_eq!(groups(&one, 16.0).len(), 1);
        let two = with(&[(5, 3), (9, 0)]);
        assert_eq!(
            groups(&two, 16.0),
            [(0..16).collect::<Vec<_>>(), (16..32).collect()]
        );
    }

    #[test]
    fn groups_with_the_same_bases_become_one() {
        let all = copies(&[(4, &[]), (4, &[]), (8, &[(5, 3)])]);
        let model = Model::new(&all, UNIT, 8.0);
        let mut groups: Vec<Vec<usize>> =
            vec![(0..5).collect(), (3..8).collect(), (8..16).collect()];
        model.join(&mut groups);
        assert_eq!(groups, [(0..8).collect::<Vec<_>>(), (8..16).collect()]);
    }

    /// A model where a wrong base costs the same at each site.
    fn exact(copies: &[Copy], depth: f64, cost: f64) -> Model<'_> {
        let mut model = Model::new(copies, UNIT, depth);
        model.weights = vec![[0.0, -cost]; model.sites.len()];
        model
    }

    #[test]
    fn a_split_must_explain_enough() {
        let all = copies(&[(4, &[(5, 3)]), (12, &[]), (1, &[(5, NONE)])]);
        let members: Vec<usize> = (0..17).collect();
        let split = |cost: f64| exact(&all, 12.0, cost).split(&members);
        assert_eq!(split(2.5), None);
        // A copy that shows nothing goes to the larger part.
        assert_eq!(split(2.75), Some([(0..4).collect(), (4..17).collect()]));
    }

    #[test]
    fn the_best_split_comes_first() {
        const ONE: &[(usize, u8)] = &[(5, 3)];
        const TWO: &[(usize, u8)] = &[(9, 0), (13, 0)];
        let split = |sets: &[Set]| {
            let all = copies(sets);
            let members: Vec<usize> = (0..all.len()).collect();
            exact(&all, 12.0, 3.0).split(&members).unwrap()[0].clone()
        };
        // The places with more copies are the first ones to look at.
        assert_eq!(split(&[(5, ONE), (4, TWO), (12, &[])]), [5, 6, 7, 8]);
        assert_eq!(split(&[(4, ONE), (5, TWO), (12, &[])]), [4, 5, 6, 7, 8]);
        // The last of two equal places counts.
        let equal = split(&[(4, ONE), (4, &TWO[..1]), (12, &[])]);
        assert_eq!(equal, [4, 5, 6, 7]);
    }

    #[test]
    fn copies_move_until_they_fit_their_group() {
        let three: &[(usize, u8)] = &[(5, 3), (9, 0), (13, 0)];
        let all = copies(&[(5, three), (4, &three[..1]), (12, &[])]);
        let members: Vec<usize> = (0..21).collect();
        let model = exact(&all, 12.0, 3.0);
        let (after, two) = model.settled(&members, [(0..9).collect(), (9..21).collect()]);
        assert_eq!(two, [(0..5).collect::<Vec<_>>(), (5..21).collect()]);
        assert_eq!(after.to_bits(), (-12.0_f64).to_bits());
    }

    #[test]
    fn two_groups_differ_where_both_are_sure() {
        let of = |sets: [&[Set]; 2], error: f64| {
            let [one, two] = sets.map(copies);
            let count = one.len();
            let all = [one, two].concat();
            let groups = [(0..count).collect(), (count..all.len()).collect()];
            let mut model = exact(&all, 10.0, 3.0);
            model.sites = vec![5, 40, 41];
            model.error = error;
            model.is_apart(&groups)
        };
        let other: &[(usize, u8)] = &[(5, 3)];
        let spaced: &[(usize, u8)] = &[(40, 1)];
        let usual: &[Set] = &[(4, &[(40, 0)])];
        assert!(of([usual, &[(4, other)]], 0.02));
        assert!(!of([usual, usual], 0.01));
        // One place is not enough in noisy reads, but another block counts for two.
        assert!(!of([usual, &[(4, other)]], 0.03));
        assert!(of([usual, &[(4, spaced)]], 0.03));
        // Two copies are too few, and so are three of five with the same base.
        assert!(!of([usual, &[(2, other), (2, &[(5, NONE)])]], 0.01));
        assert!(!of([usual, &[(3, other), (2, &[])]], 0.01));
        assert!(of([usual, &[(7, other), (3, &[])]], 0.01));
        assert!(!of([usual, &[(2, other)]], 0.01));
    }

    #[test]
    fn a_join_loses_what_two_groups_explain_better() {
        let all = copies(&[(4, &[]), (3, &[(20, 0)])]);
        let mut model = Model::new(&all, UNIT, 7.0);
        let mut gain = |error: f64| {
            model.error = error;
            model.weights = vec![weights(error); model.sites.len()];
            let (gain, members) = model.joined(&[0, 1, 2, 3], &[4, 5, 6]);
            assert_eq!(members, [0, 1, 2, 3, 4, 5, 6]);
            gain
        };
        // Three copies have another base than most. The two weights are for good and noisy reads.
        let good = 3.0 - (3.0 * (0.99_f64 / 0.005).ln() - 7.0);
        assert!((gain(0.01) - good).abs() < 1e-9);
        let noisy = 3.0 - (3.0 * (0.98_f64 / 0.01).ln() - 12.0);
        assert!((gain(0.02) - noisy).abs() < 1e-9);
        // The two groups explain nothing better than one.
        assert!((gain(0.06) - 3.0).abs() < 1e-9);
    }

    #[test]
    fn a_place_with_many_errors_tells_less() {
        // Half of the copies of both groups have another base at place 9.
        let all = copies(&[
            (10, &[]),
            (10, &[(9, 0)]),
            (10, &[(5, 3)]),
            (10, &[(5, 3), (9, 0)]),
        ]);
        let mut model = Model::new(&all, UNIT, 20.0);
        assert_eq!(model.sites, [5, 9, 40, 41]);
        let before = model.fit(10, &[1, 1, NONE, NONE]);
        assert!(
            (before - (0.99_f64.ln() + 0.005_f64.ln())).abs() < 1e-9,
            "{before}"
        );
        model.learn(&[(0..20).collect(), (20..40).collect()]);
        // The share of errors is 20.05 in 45, but no share is over 0.4.
        let after = model.fit(10, &[1, 1, NONE, NONE]);
        assert!(
            (after - (0.99_f64.ln() + 0.2_f64.ln())).abs() < 1e-9,
            "{after}"
        );
        model.learn(&[(0..10).collect(), (10..12).collect(), (30..40).collect()]);
        let clear = model.fit(10, &[1, 1, NONE, NONE]);
        assert!(
            (clear - (0.99_f64.ln() + 0.005_f64.ln())).abs() < 1e-9,
            "{clear}"
        );
        model.learn(&[(0..15).collect()]);
        // Five copies of 15 have an error.
        let some = model.fit(10, &[1, 1, NONE, NONE]);
        let share = 5.05_f64 / 20.0;
        assert!(
            (some - (0.99_f64.ln() + (share / 2.0).ln())).abs() < 1e-9,
            "{some}"
        );
    }

    #[test]
    fn an_unknown_place_says_nothing() {
        let all = copies(&[(3, &[(40, 1)]), (3, &[(5, 3), (40, 0)])]);
        let model = Model::new(&all, UNIT, 3.0);
        assert_eq!(model.sites, [5, 40, 41]);
        let fit = |own: &[u8]| model.fit(0, own);
        assert_eq!(fit(&[NONE, NONE, 1]), 0.0);
        assert_eq!(fit(&[NONE, 1, 1]), 0.0);
        assert_eq!(fit(&[NONE, 0, 1]), -9.0);
        assert!((fit(&[1, 1, 0]) - 0.99_f64.ln()).abs() < 1e-9);
    }
}
