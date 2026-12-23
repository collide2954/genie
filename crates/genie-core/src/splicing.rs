//! Splicing differences of two groups of reads. The PSI (percent spliced in) of a splice junction
//! is its share of the reads of all junctions that share its start or its end. `LeafCutter` and
//! MAJIQ group junctions in the same way. The difference is the PSI of the first group minus the
//! PSI of the second group, in percentage points. A read or read pair counts one time. Fisher's exact test of the reads of the
//! junction against the reads of the other junctions of its sites gives p.

use std::collections::{BTreeSet, HashMap};

use crate::Region;
use crate::isoform::Chain;
use crate::methylation::fisher;

/// The largest p of a junction that differs.
pub const MOST_P: f64 = 0.05;
/// The least difference of a junction that differs, in percentage points.
pub const LEAST_POINTS: f64 = 10.0;

/// A junction in two groups, with its reads and the p of Fisher's exact test. It also has the reads
/// of the junctions that share its start or its end, with its own reads.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Difference {
    pub span: Region,
    pub reads: [u32; 2],
    pub totals: [u32; 2],
    pub p: f64,
}

impl Difference {
    /// The PSI of the junction in a group (0 or 1) in percent, if the group has reads at its
    /// sites.
    pub fn psi(&self, group: usize) -> Option<f64> {
        let total = *self.totals.get(group)?;
        (total > 0).then(|| f64::from(self.reads[group]) * 100.0 / f64::from(total))
    }

    /// The PSI of the first group minus the PSI of the second group, in percentage points.
    pub fn points(&self) -> Option<f64> {
        Some(self.psi(0)? - self.psi(1)?)
    }

    /// True when p is less than `MOST_P` and the difference is `LEAST_POINTS` or more.
    pub fn differs(&self) -> bool {
        self.p < MOST_P
            && self
                .points()
                .is_some_and(|points| points.abs() >= LEAST_POINTS)
    }
}

/// The reads of a group with the same junctions, in the order of the junctions.
pub type Spliced = (Vec<Region>, u32);

/// The differences of the junctions of two groups of reads, in the order of the junctions on the
/// contig. A read counts one time for a junction, also when it has two of the other junctions at
/// the sites of the junction, one at the start and one at the end.
pub fn differences(first: &[Spliced], second: &[Spliced]) -> Vec<Difference> {
    type Counts<K> = HashMap<K, [u32; 2]>;
    let groups = [first, second];
    let known: BTreeSet<(u64, u64)> = groups
        .iter()
        .flat_map(|reads| reads.iter().flat_map(|(junctions, _)| junctions))
        .map(|junction| (junction.start(), junction.end()))
        .collect();
    let (mut starts, mut ends) = (Counts::<u64>::new(), Counts::<u64>::new());
    let (mut reads, mut both) = (Counts::<(u64, u64)>::new(), Counts::<(u64, u64)>::new());
    for (group, spliced) in groups.into_iter().enumerate() {
        for (junctions, count) in spliced {
            let firsts: BTreeSet<u64> = junctions.iter().map(|region| region.start()).collect();
            let lasts: BTreeSet<u64> = junctions.iter().map(|region| region.end()).collect();
            for start in &firsts {
                starts.entry(*start).or_default()[group] += count;
                for end in &lasts {
                    let sites = (*start, *end);
                    if known.contains(&sites) {
                        both.entry(sites).or_default()[group] += count;
                    }
                }
            }
            for end in lasts {
                ends.entry(end).or_default()[group] += count;
            }
            for junction in junctions {
                let sites = (junction.start(), junction.end());
                reads.entry(sites).or_default()[group] += count;
            }
        }
    }
    known
        .into_iter()
        .map(|(start, end)| {
            let counts = reads[&(start, end)];
            let total = |group: usize| {
                starts[&start][group] + ends[&end][group] - both[&(start, end)][group]
            };
            let totals = [total(0), total(1)];
            Difference {
                span: Region::between(start, end),
                reads: counts,
                totals,
                p: fisher([
                    [counts[0], totals[0] - counts[0]],
                    [counts[1], totals[1] - counts[1]],
                ]),
            }
        })
        .collect()
}

/// The junctions of the reads of a group in chains of junctions. The reads with one name, such as
/// the two mates of a pair, are one read with all their junctions.
pub fn group_reads<G>(chains: &[Chain<G>], keep: impl Fn(&G) -> bool) -> Vec<Spliced> {
    let mut reads: Vec<(u64, usize)> = chains
        .iter()
        .enumerate()
        .flat_map(|(index, chain)| {
            let kept = chain.reads.iter().filter(|read| keep(&read.group));
            kept.map(move |read| (read.name, index))
        })
        .collect();
    reads.sort_unstable();
    reads.dedup();
    // Most reads have one chain, so the reads of the same chains join before their junctions do.
    let mut together: HashMap<Vec<usize>, u32> = HashMap::new();
    for read in reads.chunk_by(|a, b| a.0 == b.0) {
        let indexes = read.iter().map(|&(_, index)| index).collect();
        *together.entry(indexes).or_default() += 1;
    }
    let mut found: HashMap<Vec<Region>, u32> = HashMap::new();
    for (indexes, count) in together {
        let mut junctions: Vec<Region> = indexes
            .into_iter()
            .flat_map(|index| chains[index].junctions.iter().copied())
            .collect();
        junctions.sort_unstable_by_key(|junction| (junction.start(), junction.end()));
        junctions.dedup();
        *found.entry(junctions).or_default() += count;
    }
    found.into_iter().collect()
}

#[cfg(test)]
mod tests {
    use super::{Difference, differences, group_reads};
    use crate::isoform::{Chain, SplicedRead};
    use crate::methylation::fisher;
    use crate::{Region, Strand};

    fn region(start: u64, end: u64) -> Region {
        Region::between(start, end)
    }

    fn near(value: f64, known: f64) -> bool {
        (value - known).abs() < 1e-9
    }

    /// A skipped exon. The skip junction shares its start with the first inclusion junction and
    /// its end with the second one. A read with both inclusion junctions is one read of its sites.
    /// A junction of one group alone has no difference.
    #[test]
    fn junctions_share_the_reads_of_their_sites() {
        let (first, second, skip) = (region(100, 200), region(300, 400), region(100, 400));
        let alone = region(500, 600);
        let a = [
            (vec![first, second], 25),
            (vec![first], 5),
            (vec![second], 3),
            (vec![skip], 6),
            (vec![skip, alone], 4),
            (vec![alone], 4),
        ];
        let b = [(vec![skip], 40), (vec![first, second], 5)];
        let found = differences(&a, &b);
        let spans: Vec<Region> = found.iter().map(|difference| difference.span).collect();
        assert_eq!(spans, [first, skip, second, alone]);
        let skipped = found[1];
        assert_eq!(skipped.reads, [10, 40]);
        assert_eq!(skipped.totals, [43, 45]);
        assert!(near(skipped.psi(0).unwrap(), 1_000.0 / 43.0));
        assert!(near(skipped.psi(1).unwrap(), 4_000.0 / 45.0));
        assert!(near(
            skipped.points().unwrap(),
            1_000.0 / 43.0 - 4_000.0 / 45.0
        ));
        assert!(near(skipped.p, fisher([[10, 33], [40, 5]])));
        assert!(skipped.differs());
        assert_eq!((found[0].reads, found[0].totals), ([30, 5], [40, 45]));
        assert_eq!((found[2].reads, found[2].totals), ([28, 5], [38, 45]));
        assert!(found[0].points().unwrap() > 60.0);
        let lone = found[3];
        assert_eq!((lone.reads, lone.totals), ([8, 0], [8, 0]));
        assert_eq!(lone.psi(1), None);
        assert_eq!(lone.points(), None);
        assert!(!lone.differs());
        let few = [(vec![skip], 6), (vec![first, second], 5)];
        let fewer = [(vec![skip], 3), (vec![first, second], 9)];
        let found = differences(&few, &fewer);
        assert_eq!((found[1].reads, found[1].totals), ([6, 3], [11, 12]));
        assert!(near(found[1].p, fisher([[6, 5], [3, 9]])));
        assert!(found[1].p > 0.1);
    }

    /// A junction differs with p under 0.05 and 10 points or more.
    #[test]
    fn small_or_unsure_changes_do_not_differ() {
        let change = |reads: [u32; 2], totals: [u32; 2], p: f64| Difference {
            span: region(0, 10),
            reads,
            totals,
            p,
        };
        assert!(change([50, 40], [100, 100], 0.001).differs());
        assert!(!change([50, 45], [100, 100], 0.001).differs());
        assert!(!change([50, 40], [100, 100], 0.05).differs());
        assert!(change([40, 50], [100, 100], 0.01).differs());
    }

    /// Two mates of a pair are one read, also when both have the same junction.
    #[test]
    fn groups_count_each_read_pair_one_time() {
        let read = |group: u8, name: u64| SplicedRead {
            span: region(0, 1_000),
            group,
            name,
        };
        let chain = |junctions: &[Region], reads: Vec<SplicedRead<u8>>| Chain {
            junctions: junctions.to_vec(),
            reads,
            strand: Strand::Forward,
        };
        let (first, second, skip) = (region(100, 200), region(300, 400), region(100, 400));
        let chains = [
            chain(&[first, second], vec![read(1, 1), read(1, 2), read(2, 3)]),
            chain(&[skip], vec![read(2, 4), read(1, 5), read(2, 4)]),
            chain(&[second], vec![read(1, 1), read(1, 6), read(2, 7)]),
            chain(&[second, region(500, 600)], vec![read(2, 7)]),
        ];
        let reads = |group: u8| {
            let mut found = group_reads(&chains, |known| *known == group);
            found.sort_by_key(|(junctions, _)| {
                let first = junctions[0];
                (first.start(), first.end(), junctions.len())
            });
            found
        };
        assert_eq!(
            reads(1),
            [(vec![first, second], 2), (vec![skip], 1), (vec![second], 1)]
        );
        assert_eq!(
            reads(2),
            [
                (vec![first, second], 1),
                (vec![skip], 1),
                (vec![second, region(500, 600)], 1)
            ]
        );
        assert_eq!(reads(3), []);
        let all = group_reads(&chains, |_| true);
        assert_eq!(all.iter().map(|(_, count)| count).sum::<u32>(), 7);
    }
}
