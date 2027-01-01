//! The reads that have the alleles of a variant, and the comparison of a normal sample with the
//! other samples at the variant.

use std::collections::{HashMap, HashSet};

use crate::Region;
use crate::alignment::{Alignment, Op, partners};

/// The least reads of the normal sample that can show that an allele is not in it.
pub const LEAST_DEPTH: u32 = 8;
/// The least reads with an allele, and their least share, that show the allele in a sample.
pub const LEAST_READS: u32 = 3;
pub const LEAST_SHARE: f64 = 0.05;
/// The most share of the reads of the normal sample that can have an allele by errors.
pub const MOST_ERRORS: f64 = 0.02;
/// The bases on each side of a variant where the aligner can put the same change in another way.
pub const NEAR: u64 = 20;
/// The least share of the reads with one insertion or deletion that shows it in a sample. Reads
/// with errors in a repeat have a smaller share.
pub const GAP_SHARE: f64 = 0.2;

/// The allele of a read at a variant.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Allele {
    Reference,
    Alternate,
    /// Other bases than all alleles of the variant have.
    Other,
}

/// The bases of a read on a span of the reference. The read must have aligned bases or deletions
/// on all of the span. With `after`, the bases also have an insertion right after the span, and
/// the read must go on after it.
fn spelled(read: &Alignment, span: Region, after: bool) -> Option<&[u8]> {
    let end = read.end();
    if read.start > span.start() || end < span.end() || (after && end == span.end()) {
        return None;
    }
    // The bases of the read before the span, and before its end.
    let (mut first, mut last) = (0, 0);
    let mut at = read.start;
    for &(op, length) in &read.cigar {
        let own = length as usize;
        let next = at + u64::from(length);
        match op {
            Op::Match | Op::Equal | Op::Diff => {
                let before = |place: u64| (place.clamp(at, next) - at) as usize;
                first += before(span.start());
                last += before(span.end());
                at = next;
            }
            Op::Insertion | Op::SoftClip => {
                // An insertion before the first base of the span is not a part of the span.
                if at <= span.start() {
                    first += own;
                }
                if at < span.end() || (after && at == span.end() && op == Op::Insertion) {
                    last += own;
                }
            }
            Op::Skip => {
                if Region::between(at, next).overlaps(span) {
                    return None;
                }
                at = next;
            }
            Op::Deletion => at = next,
            Op::HardClip | Op::Padding => {}
        }
    }
    read.bases.get(first..last.max(first))
}

/// Whether an allele of a variant is an insertion or a deletion.
fn has_gap(reference: &str, alternates: &[String]) -> bool {
    alternates
        .iter()
        .any(|other| other.len() != reference.len())
}

/// The allele of a read at a variant, whose reference allele starts at `position`. Nothing for a
/// read that does not have all bases of the place, or that has no sequence.
pub fn allele(
    read: &Alignment,
    position: u64,
    reference: &str,
    alternates: &[String],
) -> Option<Allele> {
    if read.bases.is_empty() || reference.is_empty() {
        return None;
    }
    let span = Region::between(position, position + reference.len() as u64);
    // The bases of an insertion come after the last base of the reference allele.
    let bases = spelled(read, span, has_gap(reference, alternates))?;
    let is = |allele: &str| bases.eq_ignore_ascii_case(allele.as_bytes());
    Some(if is(reference) {
        Allele::Reference
    } else if alternates.iter().any(|other| is(other)) {
        Allele::Alternate
    } else {
        Allele::Other
    })
}

/// The reads of a sample at a variant. The two reads of a pair count as one where both have the
/// place. A pair whose two reads have different alleles does not count.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Support {
    /// The reads that have an alternate allele.
    pub alternate: u32,
    /// All reads that have the bases of the place.
    pub depth: u32,
    /// The most reads with one same insertion or deletion near a variant that is an insertion or
    /// a deletion.
    pub gap: u32,
}

/// The insertions and deletions of a read near a span. Each one has its start and its end on the
/// reference, which are the same for an insertion, and its length.
fn gaps(read: &Alignment, span: Region) -> impl Iterator<Item = (u64, u64, u32)> {
    let near = span.expand(NEAR, u64::MAX);
    let mut at = read.start;
    let all = read.cigar.iter().map(move |&(op, length)| {
        let start = at;
        if op.consumes_reference() {
            at += u64::from(length);
        }
        (start, at, op, length)
    });
    all.filter(move |(start, end, op, _)| {
        matches!(op, Op::Insertion | Op::Deletion) && *start <= near.end() && *end >= near.start()
    })
    .map(|(start, end, _, length)| (start, end, length))
}

impl Support {
    /// Counts the reads of a sample at a variant, whose reference allele starts at `position`.
    pub fn of<'a>(
        reads: impl IntoIterator<Item = &'a Alignment>,
        position: u64,
        reference: &str,
        alternates: &[String],
    ) -> Self {
        let span = Region::between(position, position + reference.len() as u64);
        let is_gap = has_gap(reference, alternates);
        let reads: Vec<&Alignment> = reads.into_iter().collect();
        let partners = partners(&reads);
        let alleles: Vec<Option<Allele>> = reads
            .iter()
            .map(|read| allele(read, position, reference, alternates))
            .collect();
        let mut found = Self::default();
        let mut counts: HashMap<(u64, u64, u32), u32> = HashMap::new();
        for (number, read) in reads.iter().enumerate() {
            let Some(allele) = alleles[number] else {
                continue;
            };
            let partner = partners[number].filter(|other| alleles[*other].is_some());
            if partner.is_some_and(|other| other < number || alleles[other] != Some(allele)) {
                continue;
            }
            found.depth += 1;
            found.alternate += u32::from(allele == Allele::Alternate);
            if is_gap {
                let partner = partner.map(|other| reads[other]);
                let both = std::iter::once(*read).chain(partner);
                let own: HashSet<_> = both.flat_map(|read| gaps(read, span)).collect();
                for gap in own {
                    *counts.entry(gap).or_default() += 1;
                }
            }
        }
        found.gap = counts.into_values().max().unwrap_or(0);
        found
    }

    /// The share of the reads that have an alternate allele. Nothing without a read.
    pub fn share(self) -> Option<f64> {
        (self.depth > 0).then(|| f64::from(self.alternate) / f64::from(self.depth))
    }

    /// Whether the reads show an alternate allele in the sample.
    fn shows(self) -> bool {
        self.alternate >= LEAST_READS && self.share().is_some_and(|share| share >= LEAST_SHARE)
    }

    /// Whether the reads show an insertion or a deletion near the variant.
    fn shows_gap(self) -> bool {
        self.gap >= LEAST_READS && f64::from(self.gap) / f64::from(self.depth) >= GAP_SHARE
    }
}

/// What the normal sample and the other samples say about a variant.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Origin {
    /// Another sample has the variant, and the normal sample does not.
    Somatic,
    /// The normal sample has the variant.
    Germline,
    /// Another sample has the variant, and the normal sample leaves it open. It has fewer than
    /// [`LEAST_DEPTH`] reads, a small share of its reads has the variant, or its reads show another
    /// insertion or deletion near it.
    Unsure,
    /// No sample has enough reads with the variant.
    Unseen,
}

/// Compares the normal sample with the other samples at a variant.
pub fn origin(normal: Support, others: impl IntoIterator<Item = Support>) -> Origin {
    if normal.shows() {
        return Origin::Germline;
    }
    if !others.into_iter().any(Support::shows) {
        return Origin::Unseen;
    }
    let clean = normal.share().is_some_and(|share| share <= MOST_ERRORS);
    if normal.depth >= LEAST_DEPTH && clean && !normal.shows_gap() {
        Origin::Somatic
    } else {
        Origin::Unsure
    }
}

#[cfg(test)]
mod tests {
    use super::{Allele, Origin, Support, allele, origin};
    use crate::alignment::{Alignment, FIRST, Op, PAIRED, SECOND, Tags};

    fn read(start: u64, cigar: &[(Op, u32)], bases: &str) -> Alignment {
        Alignment {
            name: "r".to_owned(),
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

    fn at(read: &Alignment, position: u64, reference: &str, alternates: &[&str]) -> Option<Allele> {
        let alternates: Vec<String> = alternates.iter().map(|other| (*other).to_owned()).collect();
        allele(read, position, reference, &alternates)
    }

    #[test]
    fn substitutions_compare_the_base_of_the_read() {
        // The bases of the read are at 10-15.
        let read = read(10, &[(Op::SoftClip, 2), (Op::Match, 6)], "TTACGtAC");
        assert_eq!(at(&read, 10, "A", &["G"]), Some(Allele::Reference));
        assert_eq!(at(&read, 13, "C", &["T"]), Some(Allele::Alternate));
        assert_eq!(at(&read, 13, "C", &["A", "T"]), Some(Allele::Alternate));
        assert_eq!(at(&read, 12, "C", &["T"]), Some(Allele::Other));
        assert_eq!(at(&read, 11, "CG", &["TT"]), Some(Allele::Reference));
        assert_eq!(at(&read, 15, "C", &["T"]), Some(Allele::Reference));
        for position in [9, 16] {
            assert_eq!(at(&read, position, "C", &["T"]), None, "{position}");
        }
    }

    #[test]
    fn insertions_come_after_the_reference_base() {
        // An insertion of TT after the base at 12.
        let with = read(
            10,
            &[(Op::Match, 3), (Op::Insertion, 2), (Op::Match, 3)],
            "ACGTTTAC",
        );
        let without = read(10, &[(Op::Match, 6)], "ACGTAC");
        assert_eq!(at(&with, 12, "G", &["GTT"]), Some(Allele::Alternate));
        assert_eq!(at(&without, 12, "G", &["GTT"]), Some(Allele::Reference));
        assert_eq!(at(&with, 12, "G", &["GT"]), Some(Allele::Other));
        // The insertion is not a part of the bases next to it.
        assert_eq!(at(&with, 12, "G", &["C"]), Some(Allele::Reference));
        assert_eq!(at(&with, 13, "T", &["C"]), Some(Allele::Reference));
        assert_eq!(at(&with, 13, "T", &["TA"]), Some(Allele::Reference));
        // A read that ends at the base cannot show it, also when it has a clip there.
        let short = read(10, &[(Op::Match, 3), (Op::SoftClip, 2)], "ACGTT");
        assert_eq!(at(&short, 12, "G", &["GTT"]), None);
        assert_eq!(at(&short, 12, "G", &["C"]), Some(Allele::Reference));
    }

    #[test]
    fn deletions_leave_the_first_base() {
        let with = read(
            10,
            &[(Op::Match, 3), (Op::Deletion, 2), (Op::Match, 3)],
            "ACGCAT",
        );
        let without = read(10, &[(Op::Match, 8)], "ACGTTCAT");
        assert_eq!(at(&with, 12, "GTT", &["G"]), Some(Allele::Alternate));
        assert_eq!(at(&without, 12, "GTT", &["G"]), Some(Allele::Reference));
        assert_eq!(at(&with, 12, "GT", &["G"]), Some(Allele::Alternate));
        // A substitution inside a deletion has no base of the read.
        assert_eq!(at(&with, 13, "T", &["C"]), Some(Allele::Other));
    }

    #[test]
    fn introns_and_reads_without_bases_give_nothing() {
        let spliced = read(
            10,
            &[(Op::Match, 3), (Op::Skip, 100), (Op::Match, 3)],
            "ACGCAT",
        );
        assert_eq!(at(&spliced, 50, "A", &["G"]), None);
        assert_eq!(at(&spliced, 113, "C", &["G"]), Some(Allele::Reference));
        let bare = read(10, &[(Op::Match, 3)], "");
        assert_eq!(at(&bare, 11, "C", &["G"]), None);
        let some = read(10, &[(Op::Match, 3)], "ACG");
        assert_eq!(at(&some, 11, "", &["G"]), None);
    }

    fn support(alternate: u32, depth: u32) -> Support {
        Support {
            alternate,
            depth,
            gap: 0,
        }
    }

    #[test]
    fn supports_count_the_reads_with_the_variant() {
        assert_eq!(Support::default().share(), None);
        let bases = ["ACGTAC", "ACTTAC", "ACATAC", "ACTTAC", "ACGTAC"];
        let mut reads: Vec<Alignment> = bases
            .iter()
            .map(|bases| read(10, &[(Op::Match, 6)], bases))
            .collect();
        reads.push(read(13, &[(Op::Match, 6)], "TACGTA"));
        let found = Support::of(&reads, 12, "G", &["T".to_owned()]);
        assert_eq!(found, support(2, 5));
        assert_eq!(found.share(), Some(0.4));
    }

    /// The two reads of a pair, in this order.
    fn pair(mut reads: [Alignment; 2]) -> [Alignment; 2] {
        reads[0].flags = PAIRED | FIRST;
        reads[1].flags = PAIRED | SECOND;
        reads
    }

    /// The two reads of a pair show one molecule, so they count one time.
    #[test]
    fn a_pair_counts_as_one_read() {
        let whole = |bases: &str| read(10, &[(Op::Match, 6)], bases);
        let of = |reads: &[Alignment]| Support::of(reads, 12, "G", &["T".to_owned()]);
        let (with, without) = (whole("ACTTAC"), whole("ACGTAC"));
        assert_eq!(of(&pair([with.clone(), with.clone()])), support(1, 1));
        assert_eq!(of(&pair([without.clone(), without.clone()])), support(0, 1));
        // Two reads that differ do not show which allele is right.
        assert_eq!(of(&pair([with.clone(), without.clone()])), support(0, 0));
        assert_eq!(of(&pair([without, with.clone()])), support(0, 0));
        // One read of the pair does not have the place.
        let late = read(13, &[(Op::Match, 6)], "TACGTA");
        assert_eq!(of(&pair([with.clone(), late.clone()])), support(1, 1));
        assert_eq!(of(&pair([late, with])), support(1, 1));
    }

    #[test]
    fn a_pair_counts_each_of_its_gaps_one_time() {
        let gap = |reads: &[Alignment]| Support::of(reads, 150, "A", &["AC".to_owned()]).gap;
        let (one, other) = (gapped(40, Op::Deletion, 2), gapped(41, Op::Deletion, 2));
        assert_eq!(gap(&pair([one.clone(), one.clone()])), 1);
        let mut reads = vec![other.clone()];
        reads.extend(pair([one, other]));
        assert_eq!(
            gap(&reads),
            2,
            "the second read of the pair has the gap too"
        );
    }

    /// A read from 100 to 200 that has one gap.
    fn gapped(at: u32, op: Op, length: u32) -> Alignment {
        let rest = 100 - at - if op == Op::Deletion { length } else { 0 };
        let cigar = [(Op::Match, at), (op, length), (Op::Match, rest)];
        let bases = "A".repeat(200);
        read(100, &cigar, &bases)
    }

    #[test]
    fn supports_count_the_most_frequent_gap_near_the_variant() {
        let gap = |reads: &[Alignment], reference: &str, alternate: &str| {
            Support::of(reads, 150, reference, &[alternate.to_owned()]).gap
        };
        // The reads with the same gap count together.
        let reads = [
            gapped(40, Op::Deletion, 2),
            gapped(40, Op::Deletion, 2),
            gapped(40, Op::Deletion, 3),
            gapped(41, Op::Deletion, 2),
            gapped(40, Op::Insertion, 2),
        ];
        assert_eq!(gap(&reads, "A", "AC"), 2);
        assert_eq!(gap(&reads, "A", "C"), 0, "a substitution");
        assert_eq!(gap(&[], "A", "AC"), 0);
        // The place is 20 bases or fewer from the variant, which is at 150 to 152.
        for (read, found) in [
            (gapped(29, Op::Insertion, 2), 0),
            (gapped(30, Op::Insertion, 2), 1),
            (gapped(72, Op::Insertion, 2), 1),
            (gapped(73, Op::Insertion, 2), 0),
            (gapped(26, Op::Deletion, 3), 0),
            (gapped(27, Op::Deletion, 3), 1),
            (gapped(72, Op::Deletion, 3), 1),
            (gapped(73, Op::Deletion, 3), 0),
            (gapped(40, Op::Match, 3), 0),
        ] {
            assert_eq!(
                gap(std::slice::from_ref(&read), "AC", "A"),
                found,
                "{:?}",
                read.cigar
            );
        }
        // A read that does not have the bases of the place does not count.
        let short = read(100, &[(Op::Match, 30), (Op::Deletion, 2)], &"A".repeat(30));
        assert_eq!(gap(&[short], "A", "AC"), 0);
    }

    #[test]
    fn a_normal_sample_with_another_gap_near_the_variant_cannot_tell() {
        let normal = |gap: u32, depth: u32| Support {
            gap,
            ..support(0, depth)
        };
        for (normal, found) in [
            (normal(3, 15), Origin::Unsure),
            (normal(3, 16), Origin::Somatic),
            (normal(2, 10), Origin::Somatic),
            (normal(49, 64), Origin::Unsure),
        ] {
            assert_eq!(origin(normal, [support(12, 40)]), found, "{normal:?}");
        }
        let both = Support {
            gap: 20,
            ..support(20, 40)
        };
        assert_eq!(origin(both, [support(12, 40)]), Origin::Germline);
        assert_eq!(origin(normal(30, 40), []), Origin::Unseen);
    }

    #[test]
    fn the_normal_sample_tells_where_a_variant_comes_from() {
        let tumor = support(12, 40);
        for (normal, found) in [
            (support(0, 8), Origin::Somatic),
            (support(1, 50), Origin::Somatic),
            (support(0, 7), Origin::Unsure),
            (support(1, 49), Origin::Unsure),
            (support(2, 60), Origin::Unsure),
            (support(3, 60), Origin::Germline),
            (support(3, 61), Origin::Unsure),
            (support(20, 40), Origin::Germline),
            (support(0, 0), Origin::Unsure),
        ] {
            assert_eq!(origin(normal, [support(0, 9), tumor]), found, "{normal:?}");
        }
        for weak in [support(2, 4), support(3, 61), support(0, 0)] {
            assert_eq!(origin(support(0, 30), [weak]), Origin::Unseen, "{weak:?}");
        }
        assert_eq!(origin(support(9, 10), []), Origin::Germline);
    }
}
