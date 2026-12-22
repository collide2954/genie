//! The reads that have the alleles of a variant, and the comparison of a normal sample with the
//! other samples at the variant.

use crate::Region;
use crate::alignment::{Alignment, Op};

/// The least reads of the normal sample that can tell that an allele is not in it.
pub const LEAST_DEPTH: u32 = 8;
/// The least reads with an allele, and their least share, that show the allele in a sample.
pub const LEAST_READS: u32 = 3;
pub const LEAST_SHARE: f64 = 0.05;
/// The most share of the reads of the normal sample that can have an allele by errors.
pub const MOST_ERRORS: f64 = 0.02;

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
    let after = alternates
        .iter()
        .any(|other| other.len() != reference.len());
    let bases = spelled(read, span, after)?;
    let is = |allele: &str| bases.eq_ignore_ascii_case(allele.as_bytes());
    Some(if is(reference) {
        Allele::Reference
    } else if alternates.iter().any(|other| is(other)) {
        Allele::Alternate
    } else {
        Allele::Other
    })
}

/// The reads of a sample at a variant.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Support {
    /// The reads that have an alternate allele.
    pub alternate: u32,
    /// All reads that have the bases of the place.
    pub depth: u32,
}

impl Support {
    pub fn add(&mut self, allele: Allele) {
        self.depth += 1;
        self.alternate += u32::from(allele == Allele::Alternate);
    }

    /// The share of the reads that have an alternate allele. Nothing without a read.
    pub fn share(self) -> Option<f64> {
        (self.depth > 0).then(|| f64::from(self.alternate) / f64::from(self.depth))
    }

    /// Whether the reads show an alternate allele in the sample.
    fn shows(self) -> bool {
        self.alternate >= LEAST_READS && self.share().is_some_and(|share| share >= LEAST_SHARE)
    }
}

/// What the normal sample and the other samples say about a variant.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Origin {
    /// Another sample has the variant, and the normal sample does not.
    Somatic,
    /// The normal sample has the variant.
    Germline,
    /// Another sample has the variant, and the normal sample cannot tell. It has fewer than
    /// [`LEAST_DEPTH`] reads, or a small share of its reads has the variant.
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
    if normal.depth >= LEAST_DEPTH && clean {
        Origin::Somatic
    } else {
        Origin::Unsure
    }
}

#[cfg(test)]
mod tests {
    use super::{Allele, Origin, Support, allele, origin};
    use crate::alignment::{Alignment, Op, Tags};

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
        // A read that ends at the base cannot tell, also when it has a clip there.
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
        Support { alternate, depth }
    }

    #[test]
    fn supports_count_the_reads_with_the_variant() {
        let mut found = Support::default();
        assert_eq!(found.share(), None);
        for allele in [
            Allele::Reference,
            Allele::Alternate,
            Allele::Other,
            Allele::Alternate,
            Allele::Reference,
        ] {
            found.add(allele);
        }
        assert_eq!(found, support(2, 5));
        assert_eq!(found.share(), Some(0.4));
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
