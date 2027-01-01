use std::collections::BTreeMap;
use std::iter::successors;

use crate::Region;
use crate::alignment::{Alignment, REVERSE};
use crate::modification::{self, MODIFIED_FROM};
use crate::pileup::Coverage;

pub const PREFERRED: &str = "5mC";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Site {
    pub position: u64,
    pub modified: u32,
    pub total: u32,
}

impl Site {
    pub fn share(self) -> f32 {
        if self.total == 0 {
            0.0
        } else {
            self.modified as f32 / self.total as f32
        }
    }
}

type Counts = (u32, u32);

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Tally<K> {
    names: Vec<String>,
    calls: Vec<u64>,
    /// The counts by the modification, the group, the place, and the base and the strand of the
    /// read.
    counts: BTreeMap<(usize, K, u64, (u8, bool)), Counts>,
}

impl<K> Default for Tally<K> {
    fn default() -> Self {
        Self {
            names: Vec::new(),
            calls: Vec::new(),
            counts: BTreeMap::new(),
        }
    }
}

impl<K: Ord + Copy> Tally<K> {
    pub fn add(&mut self, read: &Alignment, group: K) {
        let reverse = read.has(REVERSE);
        for placed in read.placed_calls() {
            let Some(code) = read.tags.mods.codes.get(usize::from(placed.code)) else {
                continue;
            };
            let name = self.name_index(modification::name(&code.code));
            let entry = self
                .counts
                .entry((name, group, placed.position, (code.base, reverse)))
                .or_default();
            entry.1 += 1;
            if placed.chance >= MODIFIED_FROM {
                entry.0 += 1;
            }
            self.calls[name] += 1;
        }
    }

    /// The sites of all calls. The calls on the G of a CpG join those on its C. A call on a base
    /// that differs from the reference counts only when a fifth of the reads have that base. A
    /// base of fewer reads is probably a misread one, not a variant.
    pub fn finish(self, base: impl Fn(u64) -> Option<u8>, coverage: &Coverage) -> Methylation<K> {
        let upper = |position: u64| base(position).map(|letter| letter.to_ascii_uppercase());
        let misread = |position: u64, letter: u8| {
            letter != b'N'
                && upper(position).is_some_and(|known| known != letter)
                && coverage
                    .count(position, letter)
                    .is_some_and(|count| count * 5 < coverage.depth(position))
        };
        let mut sites: BTreeMap<(usize, K, u64), Counts> = BTreeMap::new();
        for ((name, group, position, (letter, reverse)), (modified, total)) in self.counts {
            if misread(position, modification::aligned(letter, reverse)) {
                continue;
            }
            let flips = reverse && letter == b'C' && upper(position) == Some(b'G');
            let before = position
                .checked_sub(1)
                .filter(|&before| flips && upper(before) == Some(b'C'));
            let at = before.unwrap_or(position);
            let entry = sites.entry((name, group, at)).or_default();
            entry.0 += modified;
            entry.1 += total;
        }
        Methylation {
            names: self.names,
            calls: self.calls,
            sites,
        }
    }

    fn name_index(&mut self, name: String) -> usize {
        if let Some(index) = self.names.iter().position(|known| *known == name) {
            return index;
        }
        self.names.push(name);
        self.calls.push(0);
        self.names.len() - 1
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Methylation<K> {
    names: Vec<String>,
    calls: Vec<u64>,
    sites: BTreeMap<(usize, K, u64), Counts>,
}

impl<K> Default for Methylation<K> {
    fn default() -> Self {
        Self {
            names: Vec::new(),
            calls: Vec::new(),
            sites: BTreeMap::new(),
        }
    }
}

impl<K: Ord + Copy> Methylation<K> {
    pub fn names(&self) -> &[String] {
        &self.names
    }

    /// The modification that shows first. It is 5mC, or else the one with the most calls.
    pub fn first(&self) -> Option<&str> {
        let most = || {
            let index = (0..self.names.len())
                .rev()
                .max_by_key(|&at| self.calls[at])?;
            Some(&self.names[index])
        };
        self.names
            .iter()
            .find(|name| *name == PREFERRED)
            .or_else(most)
            .map(String::as_str)
    }

    pub fn is_empty(&self) -> bool {
        self.sites.is_empty()
    }

    pub fn groups(&self) -> Vec<K> {
        let mut groups: Vec<K> = self.sites.keys().map(|&(_, group, _)| group).collect();
        groups.sort_unstable();
        groups.dedup();
        groups
    }

    pub fn sites(&self, name: &str, group: K) -> Vec<Site> {
        let Some(index) = self.names.iter().position(|known| known == name) else {
            return Vec::new();
        };
        self.sites
            .iter()
            .filter(|((known, owner, _), _)| *known == index && *owner == group)
            .map(|(&(_, _, position), &(modified, total))| Site {
                position,
                modified,
                total,
            })
            .collect()
    }

    pub fn at(&self, group: K, position: u64) -> Vec<(String, u32, u32)> {
        self.names
            .iter()
            .enumerate()
            .filter_map(|(index, name)| {
                let &(modified, total) = self.sites.get(&(index, group, position))?;
                Some((name.clone(), modified, total))
            })
            .collect()
    }
}

/// The methylation of two groups at a site. It has the counts of each group, and the difference
/// of their shares in percentage points (group A minus group B). It also has the p value of
/// Fisher's exact test on the counts.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Difference {
    pub position: u64,
    pub a: Site,
    pub b: Site,
    pub points: f32,
    pub p: f64,
}

/// The sites that both groups have reads for, in the order of the sites of group A.
pub fn difference(a: &[Site], b: &[Site]) -> Vec<Difference> {
    let others: BTreeMap<u64, Site> = b.iter().map(|site| (site.position, *site)).collect();
    a.iter()
        .filter(|site| site.total > 0)
        .filter_map(|&site| {
            let other = *others.get(&site.position).filter(|other| other.total > 0)?;
            Some(Difference {
                position: site.position,
                a: site,
                b: other,
                points: (site.share() - other.share()) * 100.0,
                p: fisher([site, other].map(|site| {
                    let rest = site.total.saturating_sub(site.modified);
                    [site.modified, rest]
                })),
            })
        })
        .collect()
}

/// The rules of a DMR. They give the least sites of a run and the largest p of a site. They also
/// give the least difference of a site in percentage points, and the farthest distance in bases
/// between two sites of a run.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DmrRule {
    pub sites: usize,
    pub p: f64,
    pub points: f32,
    pub gap: u64,
}

impl Default for DmrRule {
    fn default() -> Self {
        Self {
            sites: 3,
            p: 0.05,
            points: 10.0,
            gap: 500,
        }
    }
}

/// A differentially methylated region, which is a run of sites that differ in the same direction.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Dmr {
    /// From the first site of the run to the base after its last site.
    pub span: Region,
    pub sites: usize,
    /// The mean difference of the sites in percentage points, as group A minus group B.
    pub points: f32,
    /// The smallest p of the sites.
    pub p: f64,
}

/// The DMRs of the differences at the sites of a contig, in the order of the sites. A DMR is a
/// run of at least `rule.sites` sites, each with p under `rule.p`. Each site has a difference of
/// at least `rule.points` in the same direction, with at most `rule.gap` bases between two sites.
/// One site that does not keep to the rule does not end a run. It is in the span of the DMR, and
/// the sites and the mean of the DMR leave it out. Two such sites in a row end a run.
pub fn dmrs(differences: &[Difference], rule: DmrRule) -> Vec<Dmr> {
    let mut found = Vec::new();
    let mut run: Vec<&Difference> = Vec::new();
    let mut missed = false;
    let close = |run: &mut Vec<&Difference>, found: &mut Vec<Dmr>| {
        if let (Some(first), Some(last)) = (run.first(), run.last())
            && run.len() >= rule.sites.max(1)
        {
            let points = run.iter().map(|site| site.points).sum::<f32>() / run.len() as f32;
            found.push(Dmr {
                span: Region::between(first.position, last.position + 1),
                sites: run.len(),
                points,
                p: run.iter().map(|site| site.p).fold(1.0, f64::min),
            });
        }
        run.clear();
    };
    for site in differences {
        if site.p >= rule.p || site.points.abs() < rule.points {
            if missed || run.is_empty() {
                close(&mut run, &mut found);
                missed = false;
            } else {
                missed = true;
            }
            continue;
        }
        if let Some(last) = run.last() {
            let turned = (last.points > 0.0) != (site.points > 0.0);
            if turned || site.position.saturating_sub(last.position) > rule.gap {
                close(&mut run, &mut found);
            }
        }
        missed = false;
        run.push(site);
    }
    close(&mut run, &mut found);
    found
}

/// The sites of more than one set added at each position, as the counts of a group of files.
pub fn pooled(sets: &[Vec<Site>]) -> Vec<Site> {
    let mut found: BTreeMap<u64, (u32, u32)> = BTreeMap::new();
    for site in sets.iter().flatten() {
        let counts = found.entry(site.position).or_default();
        counts.0 = counts.0.saturating_add(site.modified);
        counts.1 = counts.1.saturating_add(site.total);
    }
    found
        .into_iter()
        .map(|(position, (modified, total))| Site {
            position,
            modified,
            total,
        })
        .collect()
}

/// The two-sided p value of Fisher's exact test for a table of counts. It is the chance of a
/// table with the same sums of rows and columns that is as likely as this one or less likely.
pub fn fisher(table: [[u32; 2]; 2]) -> f64 {
    let [[first, second], [third, fourth]] = table.map(|row| row.map(u64::from));
    let (row, other, column) = (first + second, third + fourth, first + third);
    let total = row + other;
    if total == 0 {
        return 1.0;
    }
    // The first count of a table sets the other three. The chance of a table follows from the
    // chance of the table with one less. The walk starts at the most likely table and goes to
    // both sides. It ends where no table is, or where a chance is too small for a number. Its work
    // and its memory stay small for all counts that a file can have.
    let grows = move |count: u64| {
        let more = (row - count) as f64 * (column - count) as f64;
        more / ((count + 1) as f64 * (other + count + 1 - column) as f64)
    };
    let most = (u128::from(row) * u128::from(column) / u128::from(total)) as u64;
    let chances = move || {
        let up = successors(Some((most, 1.0_f64)), move |&(count, chance)| {
            let next = chance * grows(count);
            next.is_normal().then_some((count + 1, next))
        });
        let down = successors(Some((most, 1.0_f64)), move |&(count, chance)| {
            let before = count.checked_sub(1)?;
            let next = chance / grows(before);
            next.is_normal().then_some((before, next))
        });
        up.chain(down.skip(1))
    };
    let observed = chances().find(|(count, _)| *count == first);
    let limit = observed.map_or(0.0, |(_, chance)| chance) * (1.0 + 1e-7);
    let (mut all, mut rare) = (0.0, 0.0);
    for (_, chance) in chances() {
        all += chance;
        if limit.total_cmp(&chance).is_ge() {
            rare += chance;
        }
    }
    rare / all
}

#[cfg(test)]
mod tests {
    use super::{Difference, Dmr, DmrRule, Site, Tally, difference, dmrs, fisher, pooled};
    use crate::Region;
    use crate::alignment::{Alignment, Op, REVERSE, Tags};
    use crate::modification::{Call, Code, Modifications};
    use crate::pileup::Coverage;

    fn changed(position: u64, points: f32, p: f64) -> Difference {
        let site = Site {
            position,
            modified: 0,
            total: 1,
        };
        Difference {
            position,
            a: site,
            b: site,
            points,
            p,
        }
    }

    /// Sites up make a DMR, and one site without a difference in the run does not end it. The
    /// site is in the span, and the sites and the mean leave it out. Two such sites in a row, a
    /// turn of direction and a long gap each end a run. Runs of fewer than three sites go.
    #[test]
    fn dmrs_are_runs_of_sites_that_differ_the_same_way() {
        let sites = [
            changed(100, 40.0, 0.01),
            changed(150, 40.0, 0.01),
            changed(200, 30.0, 0.02),
            changed(250, 50.0, 0.001),
            changed(300, 5.0, 0.3),
            changed(400, 30.0, 0.01),
            changed(450, 30.0, 0.01),
            changed(500, -25.0, 0.001),
            changed(550, -25.0, 0.002),
            changed(600, -25.0, 0.003),
            changed(650, -25.0, 0.5),
            changed(700, -2.0, 0.6),
            changed(750, -30.0, 0.001),
            changed(800, -30.0, 0.001),
            changed(1_500, -30.0, 0.001),
        ];
        let found = dmrs(&sites, DmrRule::default());
        let shapes: Vec<(Region, usize, f64)> = found
            .iter()
            .map(|dmr| (dmr.span, dmr.sites, dmr.p))
            .collect();
        assert_eq!(
            shapes,
            [
                (Region::between(100, 451), 6, 0.001),
                (Region::between(500, 601), 3, 0.001),
            ]
        );
        assert!((found[0].points - 220.0 / 6.0).abs() < 1e-4, "{found:?}");
        assert!((found[1].points + 25.0).abs() < 1e-4, "{found:?}");
        let seven = DmrRule {
            sites: 7,
            ..DmrRule::default()
        };
        assert_eq!(dmrs(&sites, seven), [] as [Dmr; 0]);
        assert_eq!(dmrs(&[], DmrRule::default()), [] as [Dmr; 0]);
    }

    #[test]
    fn fisher_tests_give_the_known_two_sided_values() {
        let near = |found: f64, wanted: f64| (found - wanted).abs() < 1e-6;
        let tea = fisher([[3, 1], [1, 3]]);
        assert!(near(tea, 0.485_714), "{tea}");
        let known = fisher([[1, 9], [11, 3]]);
        assert!(near(known, 0.002_759), "{known}");
        assert!(near(fisher([[10, 0], [0, 10]]), 2.0 / 184_756.0));
        assert!(near(fisher([[5, 5], [5, 5]]), 1.0));
        assert!(near(fisher([[0, 0], [0, 0]]), 1.0));
        assert!(near(fisher([[7, 0], [5, 0]]), 1.0));
        assert!(near(fisher([[12, 5], [29, 2]]), 0.080_268_6));
    }

    /// The counts of a damaged file can be as large as their numbers allow.
    #[test]
    fn fisher_tests_take_all_counts() {
        let most = u32::MAX;
        assert!((fisher([[most, most], [most, most]]) - 1.0).abs() < 1e-6);
        assert!(fisher([[most, 0], [0, most]]) < 1e-300);
        assert!(fisher([[0, most], [most, 0]]) < 1e-300);
        let sites = vec![site(10, most, most), site(10, 5, most)];
        assert_eq!(pooled(&[sites]), [site(10, most, most)]);
        let wrong = difference(&[site(10, 9, 5)], &[site(10, 1, 9)]);
        assert!((0.0..=1.0).contains(&wrong[0].p), "{}", wrong[0].p);
    }

    /// The groups differ at the sites with reads in both groups. A minus B, in percentage points.
    #[test]
    fn differences_use_the_sites_of_both_groups() {
        let a = [site(10, 9, 10), site(20, 1, 2), site(30, 0, 0)];
        let b = [site(10, 1, 10), site(25, 1, 2), site(30, 3, 4)];
        let found = difference(&a, &b);
        assert_eq!(found.len(), 1);
        let first = found[0];
        assert_eq!((first.position, first.a, first.b), (10, a[0], b[0]));
        assert!((first.points - 80.0).abs() < 1e-4);
        assert!((first.p - 202.0 / 184_756.0).abs() < 1e-9, "{}", first.p);
    }

    #[test]
    fn groups_add_their_counts() {
        let one = vec![site(10, 2, 4), site(20, 1, 1)];
        let two = vec![site(10, 3, 6)];
        assert_eq!(pooled(&[one, two]), [site(10, 5, 10), site(20, 1, 1)]);
    }

    fn read(start: u64, flags: u16, calls: &[(u32, u8, u8)]) -> Alignment {
        Alignment {
            name: String::new(),
            start,
            flags,
            mapq: 60,
            cigar: vec![(Op::Match, 6)],
            bases: b"ACGTCG".to_vec(),
            qualities: vec![30; 6],
            mate: None,
            tags: Tags {
                mods: Modifications {
                    codes: vec![
                        Code {
                            base: b'C',
                            code: "m".to_owned(),
                        },
                        Code {
                            base: b'C',
                            code: "h".to_owned(),
                        },
                    ],
                    calls: calls
                        .iter()
                        .map(|&(at, code, chance)| Call { at, code, chance })
                        .collect(),
                },
                ..Tags::default()
            },
        }
    }

    fn site(position: u64, modified: u32, total: u32) -> Site {
        Site {
            position,
            modified,
            total,
        }
    }

    const REFERENCE: &[u8] = b"ACGTCGAGG";

    fn base(position: u64) -> Option<u8> {
        REFERENCE
            .get(usize::try_from(position.checked_sub(100)?).ok()?)
            .copied()
    }

    /// Coverage with the bases of the reference.
    fn aligned() -> Coverage {
        let mut coverage = Coverage::new(Region::between(100, 109));
        coverage.add(&Alignment {
            cigar: vec![(Op::Match, 9)],
            bases: REFERENCE.to_vec(),
            ..read(100, 0, &[])
        });
        coverage
    }

    /// Coverage with the counts of A, C, G, T and N at one place.
    fn covered(place: u64, counts: [u32; 5]) -> Coverage {
        Coverage::with_counts(Region::between(place, place + 1), vec![counts]).unwrap()
    }

    #[test]
    fn sites_count_modified_and_called_reads() {
        let mut tally = Tally::default();
        tally.add(&read(100, 0, &[(1, 0, 200), (1, 1, 10)]), 0);
        tally.add(&read(100, 0, &[(1, 0, 40), (4, 0, 128)]), 0);
        let methylation = tally.finish(base, &aligned());
        assert_eq!(methylation.names(), ["5mC", "5hmC"]);
        assert_eq!(methylation.first(), Some("5mC"));
        assert_eq!(
            methylation.sites("5mC", 0),
            [site(101, 1, 2), site(104, 1, 1)]
        );
        assert_eq!(methylation.sites("5hmC", 0), [site(101, 0, 1)]);
        assert_eq!(
            methylation.at(0, 101),
            [("5mC".to_owned(), 1, 2), ("5hmC".to_owned(), 0, 1)]
        );
    }

    #[test]
    fn calls_on_the_g_of_a_cpg_join_its_c() {
        let mut tally = Tally::default();
        tally.add(&read(100, 0, &[(1, 0, 200)]), 0);
        tally.add(
            &read(100, REVERSE, &[(2, 0, 220), (5, 0, 10), (8, 0, 255)]),
            0,
        );
        let methylation = tally.finish(base, &aligned());
        assert_eq!(
            methylation.sites("5mC", 0),
            [site(101, 2, 2), site(104, 0, 1)]
        );
        let mut forward = Tally::default();
        forward.add(&read(100, 0, &[(2, 0, 200)]), 0);
        let variant = covered(102, [0, 9, 9, 0, 0]);
        assert_eq!(
            forward.finish(base, &variant).sites("5mC", 0),
            [site(102, 1, 1)]
        );
    }

    /// A C of the reverse strand that is not in a CpG keeps its place, also at the start of the
    /// contig.
    #[test]
    fn calls_on_other_bases_of_the_reverse_strand_keep_their_place() {
        let found = |start: u64, at: u32, base: &dyn Fn(u64) -> Option<u8>| {
            let mut tally = Tally::default();
            tally.add(&read(start, REVERSE, &[(at, 0, 200)]), 0);
            let place = start + u64::from(at);
            let coverage = covered(place, [0, 0, 1, 0, 0]);
            tally.finish(base, &coverage).sites("5mC", 0)
        };
        assert_eq!(found(102, 5, &base), [site(107, 1, 1)]);
        assert_eq!(found(100, 4, &base), [site(104, 1, 1)]);
        assert_eq!(found(0, 0, &|_| Some(b'G')), [site(0, 1, 1)]);
    }

    /// A C where the reference has another base is a misread base when fewer than a fifth of the
    /// reads have it. Its call does not count. Calls on a G of the other strand do the same.
    #[test]
    fn calls_on_misread_bases_do_not_count() {
        let sites = |at: u32, flags: u16, counts: [u32; 5]| {
            let mut tally = Tally::default();
            tally.add(&read(100, flags, &[(at, 0, 200), (1, 0, 200)]), 0);
            let place = 100 + u64::from(at);
            let found = tally.finish(base, &covered(place, counts));
            found.at(0, place)
        };
        let one = vec![("5mC".to_owned(), 1, 1)];
        assert_eq!(sites(0, 0, [9, 2, 0, 0, 0]), []);
        assert_eq!(sites(0, 0, [8, 2, 0, 0, 0]), one);
        assert_eq!(sites(3, REVERSE, [0, 0, 1, 9, 0]), []);
        assert_eq!(sites(3, REVERSE, [0, 0, 2, 8, 0]), one);
        assert_eq!(sites(3, REVERSE, [0, 5, 1, 9, 0]), []);
        assert_eq!(sites(4, 0, [9, 1, 0, 0, 0]), one);
        assert_eq!(sites(4, REVERSE, [0, 9, 1, 0, 0]), []);
    }

    /// A code of any base has no wrong base, and the U of an RNA read is a T of the reference.
    #[test]
    fn codes_of_any_base_and_of_u_count() {
        let found = |code: u8, at: u32| {
            let mut read = read(100, 0, &[(at, 0, 200)]);
            read.tags.mods.codes[0].base = code;
            let mut tally = Tally::default();
            tally.add(&read, 0);
            tally.finish(base, &aligned()).sites("5mC", 0)
        };
        assert_eq!(found(b'N', 0), [site(100, 1, 1)]);
        assert_eq!(found(b'U', 3), [site(103, 1, 1)]);
        assert_eq!(found(b'U', 2), []);
    }

    /// Without the reference or the coverage of a place, its calls count.
    #[test]
    fn calls_at_unknown_places_count() {
        let mut tally = Tally::default();
        tally.add(&read(100, 0, &[(0, 0, 200)]), 0);
        let found = tally
            .clone()
            .finish(|_| None, &covered(100, [9, 1, 0, 0, 0]));
        assert_eq!(found.sites("5mC", 0), [site(100, 1, 1)]);
        let elsewhere = Coverage::new(Region::between(200, 201));
        let found = tally.finish(base, &elsewhere);
        assert_eq!(found.sites("5mC", 0), [site(100, 1, 1)]);
    }

    /// 5mC comes before a modification with more calls. Without 5mC, the modification with the
    /// most calls comes first, and the first in the file of those with as many.
    #[test]
    fn the_first_modification_is_5mc_or_else_the_one_with_the_most_calls() {
        let first = |codes: [&str; 2], calls: &[(u32, u8, u8)]| {
            let mut read = read(100, 0, calls);
            for (known, code) in read.tags.mods.codes.iter_mut().zip(codes) {
                known.code = code.to_owned();
            }
            let mut tally = Tally::default();
            tally.add(&read, 0);
            tally.finish(base, &aligned()).first().map(str::to_owned)
        };
        let more = [(1, 0, 200), (1, 1, 10), (4, 0, 200)];
        assert_eq!(first(["a", "m"], &more).as_deref(), Some("5mC"));
        assert_eq!(first(["a", "h"], &more).as_deref(), Some("6mA"));
        assert_eq!(first(["h", "a"], &more[..2]).as_deref(), Some("5hmC"));
        let last = [(1, 0, 200), (1, 1, 10), (4, 1, 200)];
        assert_eq!(first(["a", "h"], &last).as_deref(), Some("5hmC"));
        assert_eq!(first(["a", "h"], &[]), None);
    }

    #[test]
    fn groups_keep_their_own_sites() {
        let mut tally = Tally::default();
        tally.add(&read(100, 0, &[(1, 0, 200)]), (0, 1));
        tally.add(&read(100, 0, &[(1, 0, 20)]), (0, 2));
        let methylation = tally.finish(base, &aligned());
        assert_eq!(methylation.groups(), [(0, 1), (0, 2)]);
        assert_eq!(methylation.sites("5mC", (0, 1)), [site(101, 1, 1)]);
        assert_eq!(methylation.sites("5mC", (0, 2)), [site(101, 0, 1)]);
        assert!(!methylation.is_empty());
        assert!(Tally::<u8>::default().finish(base, &aligned()).is_empty());
    }

    /// A site without reads in one group has no share to compare.
    #[test]
    fn sites_without_reads_in_a_group_have_no_difference() {
        let site = |position, modified, total| Site {
            position,
            modified,
            total,
        };
        let a = [site(1, 1, 2), site(2, 0, 0), site(3, 2, 2), site(4, 1, 1)];
        let b = [site(1, 0, 4), site(2, 3, 3), site(3, 0, 0)];
        let found = difference(&a, &b);
        let places: Vec<(u64, f32)> = found.iter().map(|at| (at.position, at.points)).collect();
        assert_eq!(places, [(1, 50.0)]);
    }

    /// A small difference does not count, also when many reads make it certain.
    #[test]
    fn dmrs_leave_out_certain_but_small_differences() {
        let rule = DmrRule {
            points: 10.0,
            ..DmrRule::default()
        };
        let run = |points: f32| {
            let sites: Vec<Difference> = (0..4)
                .map(|at| changed(100 + 10 * at, points, 0.000_1))
                .collect();
            dmrs(&sites, rule).len()
        };
        assert_eq!((run(9.5), run(-9.5)), (0, 0));
        assert_eq!((run(10.0), run(-10.0)), (1, 1));
    }

    /// Two sites with as many bases between them as the gap of the rule are in one DMR.
    #[test]
    fn dmrs_go_on_over_the_gap_of_the_rule() {
        let rule = DmrRule::default();
        let spans = |gap: u64| {
            let sites: Vec<Difference> = (0..4)
                .map(|at| changed(100 + gap * at, 50.0, 0.001))
                .collect();
            let spans = dmrs(&sites, rule).into_iter().map(|dmr| dmr.span);
            spans.collect::<Vec<_>>()
        };
        assert_eq!(spans(rule.gap), [Region::between(100, 101 + 3 * rule.gap)]);
        assert_eq!(spans(rule.gap + 1), []);
    }
}
