//! The expression of the two alleles of a gene. The reads of RNA over the heterozygous SNVs of a
//! sample tell from which allele they come.

use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap};

use crate::alignment::{Alignment, Op};
use crate::depth::ln_gamma;
use crate::haplotag::LEAST_QUALITY;

/// The fewest reads that tell about the balance of two alleles.
pub const LEAST_READS: u32 = 10;
/// The largest p after the correction, and the least share of the larger allele, of a gene whose
/// alleles are out of balance.
const MOST_P: f64 = 0.05;
const LEAST_SHARE: f64 = 0.65;

/// A heterozygous SNV of a sample in an exon.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Site {
    /// The place, from 0.
    pub position: u64,
    /// The base of the reference and the other base, in upper case.
    pub bases: [u8; 2],
    /// The phase set of a phased SNV, and whether haplotype 1 has the other base.
    pub phase: Option<(u64, bool)>,
}

/// The reads of two alleles.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Counts(pub [u32; 2]);

impl Counts {
    pub fn total(self) -> u32 {
        self.0[0] + self.0[1]
    }

    /// The share of the reads that the allele with more reads has. Nothing without a read.
    pub fn larger(self) -> Option<f64> {
        let most = self.0[0].max(self.0[1]);
        (self.total() > 0).then(|| f64::from(most) / f64::from(self.total()))
    }

    /// The p of the two-sided binomial test against two equal alleles. It is the chance of counts
    /// that are as far from the balance as these or farther.
    pub fn p(self) -> f64 {
        let (total, less) = (self.total(), self.0[0].min(self.0[1]));
        let ln_factorial = |count: u32| ln_gamma(f64::from(count) + 1.0);
        let choose = ln_factorial(total) - ln_factorial(less) - ln_factorial(total - less);
        // The chance of the reads themselves, then of each farther count. Each one is the last one
        // times a factor under 1.
        let mut chance = (choose - f64::from(total) * std::f64::consts::LN_2).exp();
        let mut sum = chance;
        for count in (1..=less).rev() {
            chance *= f64::from(count) / f64::from(total - count + 1);
            sum += chance;
        }
        (2.0 * sum).min(1.0)
    }
}

/// Where the counts of a gene come from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Basis {
    /// The reads of the two haplotypes of a phase set, with the number of its SNVs that have reads.
    Haplotypes(u64, usize),
    /// The reads of the reference allele and of the other allele at one SNV, by its place in the
    /// sites.
    Site(usize),
}

/// The base of a read at a place of the reference, when its quality is [`LEAST_QUALITY`] or more.
fn base(read: &Alignment, position: u64) -> Option<u8> {
    let (mut at, mut index) = (read.start, 0_usize);
    for &(op, length) in &read.cigar {
        let size = u64::from(length);
        match op {
            Op::Match | Op::Equal | Op::Diff => {
                if (at..at + size).contains(&position) {
                    let offset = index + (position - at) as usize;
                    let quality = read.qualities.get(offset).copied();
                    let good = quality.unwrap_or(u8::MAX) >= LEAST_QUALITY;
                    return read.bases.get(offset).filter(|_| good).copied();
                }
                at += size;
                index += length as usize;
            }
            Op::Insertion | Op::SoftClip => index += length as usize,
            Op::Deletion | Op::Skip => at += size,
            Op::HardClip | Op::Padding => {}
        }
    }
    None
}

/// The reads at the sites of a gene. The two mates of a pair count as one read.
#[derive(Debug, Clone)]
pub struct Tally {
    sites: Vec<Site>,
    /// For each site, the allele of each read by its name. Two mates that disagree have none.
    alleles: Vec<HashMap<String, Option<usize>>>,
}

impl Tally {
    pub fn new(sites: Vec<Site>) -> Self {
        Self {
            alleles: vec![HashMap::new(); sites.len()],
            sites,
        }
    }

    /// Counts a read at a site. A read without one of the two bases there does not count.
    pub fn add(&mut self, site: usize, read: &Alignment) {
        let Site {
            position, bases, ..
        } = self.sites[site];
        let base = base(read, position).map(|base| base.to_ascii_uppercase());
        let Some(allele) = bases.iter().position(|known| Some(*known) == base) else {
            return;
        };
        self.alleles[site]
            .entry(read.name.clone())
            .and_modify(|known| *known = known.filter(|known| *known == allele))
            .or_insert(Some(allele));
    }

    /// The reads of the reference allele and of the other allele at a site.
    pub fn at(&self, site: usize) -> Counts {
        let mut counts = Counts::default();
        for allele in self.alleles[site].values().flatten() {
            counts.0[*allele] += 1;
        }
        counts
    }

    /// The reads of the two haplotypes in each phase set, with the number of the SNVs that have
    /// reads and the number of all reads. A read over more than one SNV counts one time, for the
    /// haplotype with more of its bases.
    fn haplotypes(&self) -> Vec<(u64, usize, usize, Counts)> {
        let mut sets: BTreeMap<u64, (usize, HashMap<&str, [u32; 2]>)> = BTreeMap::new();
        for (site, alleles) in self.sites.iter().zip(&self.alleles) {
            let Some((set, other_first)) = site.phase else {
                continue;
            };
            let known = alleles
                .iter()
                .filter_map(|(name, allele)| Some((name, (*allele)?)));
            let mut known = known.peekable();
            if known.peek().is_none() {
                continue;
            }
            let (sites, reads) = sets.entry(set).or_default();
            *sites += 1;
            for (name, allele) in known {
                let haplotype = if other_first { 1 - allele } else { allele };
                reads.entry(name).or_default()[haplotype] += 1;
            }
        }
        sets.into_iter()
            .map(|(set, (sites, reads))| {
                let (mut counts, all) = (Counts::default(), reads.len());
                for [first, second] in reads.into_values() {
                    match first.cmp(&second) {
                        Ordering::Greater => counts.0[0] += 1,
                        Ordering::Less => counts.0[1] += 1,
                        Ordering::Equal => {}
                    }
                }
                (set, sites, all, counts)
            })
            .collect()
    }

    /// The counts of the gene. They are of the phase set or of the SNV with the most reads. With
    /// the same number of reads, the haplotypes come first. Nothing without a read.
    pub fn balance(&self) -> Option<(Basis, Counts)> {
        let phased = self.haplotypes().into_iter();
        let phased = phased
            .filter(|(_, sites, ..)| *sites > 1)
            .map(|(set, sites, all, counts)| (all, Basis::Haplotypes(set, sites), counts));
        let single = (0..self.sites.len()).map(|site| {
            let counts = self.at(site);
            (counts.total() as usize, Basis::Site(site), counts)
        });
        let mut best = (0, None);
        for (reads, basis, counts) in phased.chain(single) {
            if reads > best.0 {
                best = (reads, Some((basis, counts)));
            }
        }
        best.1
    }
}
/// The p values after a correction for the number of tests, which keeps the false discovery rate.
/// The share of false finds under a value is at most the value.
pub fn adjusted(values: &[f64]) -> Vec<f64> {
    let mut order: Vec<usize> = (0..values.len()).collect();
    order.sort_by(|a, b| values[*b].total_cmp(&values[*a]));
    let count = values.len() as f64;
    let mut found = vec![1.0; values.len()];
    let mut least = 1.0_f64;
    for (place, index) in order.into_iter().enumerate() {
        let rank = count - place as f64;
        least = least.min(values[index] * count / rank);
        found[index] = least;
    }
    found
}

/// Whether the alleles are out of balance, from their reads and their corrected p.
pub fn is_unbalanced(counts: Counts, adjusted: f64) -> bool {
    let share = counts.larger().unwrap_or(0.0);
    counts.total() >= LEAST_READS && share >= LEAST_SHARE && adjusted < MOST_P
}

#[cfg(test)]
mod tests {
    use super::{Basis, Counts, Site, Tally, adjusted, base, is_unbalanced};
    use crate::alignment::{Alignment, Op, Tags};

    fn read(name: &str, start: u64, cigar: &[(Op, u32)], bases: &str) -> Alignment {
        Alignment {
            name: name.to_owned(),
            start,
            flags: 0,
            mapq: 60,
            cigar: cigar.to_vec(),
            bases: bases.as_bytes().to_vec(),
            qualities: Vec::new(),
            mate: None,
            tags: Tags::default(),
        }
    }

    fn site(position: u64, phase: Option<(u64, bool)>) -> Site {
        Site {
            position,
            bases: *b"AG",
            phase,
        }
    }

    #[test]
    fn the_base_of_a_spliced_read_is_found() {
        let cigar = [
            (Op::SoftClip, 1),
            (Op::Match, 3),
            (Op::Insertion, 1),
            (Op::Match, 1),
            (Op::Skip, 100),
            (Op::Deletion, 2),
            (Op::Equal, 2),
        ];
        let mut read = read("r", 10, &cigar, "nACGtTcA");
        for (position, found) in [
            (9, None),
            (10, Some(b'A')),
            (12, Some(b'G')),
            (13, Some(b'T')),
            (14, None),
            (115, None),
            (116, Some(b'c')),
            (117, Some(b'A')),
            (118, None),
        ] {
            assert_eq!(base(&read, position), found, "{position}");
        }
        read.qualities = vec![30, 20, 19, 30, 30, 30, 30, 30];
        assert_eq!((base(&read, 10), base(&read, 11)), (Some(b'A'), None));
    }

    /// The values are exact sums of binomial coefficients.
    #[test]
    fn the_test_is_the_two_sided_binomial_one() {
        for (counts, p) in [
            ([5, 5], 1.0),
            ([0, 0], 1.0),
            ([4, 6], 0.753_906_25),
            ([10, 0], 0.001_953_125),
            ([0, 10], 0.001_953_125),
            ([9, 41], 5.614_e-6),
            ([499, 501], 0.974_774_98),
            ([1, 0], 1.0),
        ] {
            let found = Counts(counts).p();
            assert!((found - p).abs() <= p * 1e-3, "{counts:?}: {found}");
        }
        let many = Counts([400_000, 600_000]).p();
        assert!((0.0..1e-300).contains(&many), "{many}");
        assert!((Counts([9, 41]).larger().unwrap() - 0.82).abs() < 1e-12);
        assert_eq!(Counts::default().larger(), None);
    }

    /// The value of rank k of n is its p times n / k, or the next larger one when that is less.
    #[test]
    fn the_correction_keeps_the_false_discovery_rate() {
        let found = adjusted(&[0.01, 0.04, 0.03, 0.005, 0.9]);
        for (found, wanted) in found.iter().zip([0.025, 0.05, 0.05, 0.025, 0.9]) {
            assert!((found - wanted).abs() < 1e-12, "{found} {wanted}");
        }
        assert_eq!(adjusted(&[]), [0.0; 0]);
        assert_eq!(adjusted(&[0.2]), [0.2]);
    }

    /// The two mates of a pair count one time at a site, and mates that disagree do not count.
    #[test]
    fn a_pair_counts_as_one_read() {
        let mut tally = Tally::new(vec![site(11, None)]);
        let plain = [(Op::Match, 3)];
        for (name, bases) in [
            ("a", "CAC"),
            ("a", "CAC"),
            ("b", "CGC"),
            ("c", "CGC"),
            ("c", "CAC"),
            ("d", "CTC"),
            ("e", "CgC"),
        ] {
            tally.add(0, &read(name, 10, &plain, bases));
        }
        assert_eq!(tally.at(0), Counts([1, 2]));
        assert_eq!(tally.balance(), Some((Basis::Site(0), Counts([1, 2]))));
        assert_eq!(Tally::new(vec![site(11, None)]).balance(), None);
    }

    /// A phase set with reads at one SNV has no more than that SNV.
    #[test]
    fn one_phased_site_is_no_haplotype() {
        let mut tally = Tally::new(vec![site(11, Some((7, false))), site(50, Some((7, false)))]);
        tally.add(0, &read("a", 11, &[(Op::Match, 1)], "A"));
        assert_eq!(tally.balance(), Some((Basis::Site(0), Counts([1, 0]))));
    }

    /// With phased SNVs, a gene counts each read for its haplotype. A read over two SNVs counts one
    /// time. A read whose bases are of the two haplotypes does not count.
    #[test]
    fn phased_sites_count_the_reads_of_each_haplotype() {
        let sites = vec![
            site(10, Some((7, false))),
            site(12, Some((7, true))),
            site(30, Some((8, false))),
            site(40, None),
        ];
        let mut tally = Tally::new(sites);
        let long = [(Op::Match, 3)];
        // Haplotype 1 has A at 10 and G at 12.
        for (name, bases) in [("a", "ACG"), ("b", "GCA"), ("c", "ACG"), ("mixed", "ACA")] {
            let read = read(name, 10, &long, bases);
            tally.add(0, &read);
            tally.add(1, &read);
        }
        tally.add(1, &read("short", 12, &[(Op::Match, 1)], "G"));
        tally.add(2, &read("x", 30, &[(Op::Match, 1)], "A"));
        let (basis, counts) = tally.balance().unwrap();
        assert_eq!((basis, counts), (Basis::Haplotypes(7, 2), Counts([3, 1])));
        // One SNV with more reads than the haplotypes comes first.
        for name in ["p", "q", "r", "s", "t", "u"] {
            tally.add(3, &read(name, 40, &[(Op::Match, 1)], "G"));
        }
        assert_eq!(tally.balance(), Some((Basis::Site(3), Counts([0, 6]))));
    }

    #[test]
    fn genes_out_of_balance_have_enough_reads_a_large_share_and_a_small_p() {
        assert!(is_unbalanced(Counts([41, 9]), 0.001));
        assert!(!is_unbalanced(Counts([41, 9]), 0.05));
        assert!(!is_unbalanced(Counts([9, 0]), 0.001));
        assert!(is_unbalanced(Counts([0, 10]), 0.001));
        assert!(!is_unbalanced(Counts([640, 360]), 0.001));
        assert!(is_unbalanced(Counts([650, 350]), 0.001));
        assert!(!is_unbalanced(Counts::default(), 0.0));
    }
}
