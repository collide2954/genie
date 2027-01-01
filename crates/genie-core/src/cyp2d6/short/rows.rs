//! How the copies of a gene stand on the two chromosomes. Short reads do not show it, so this knows
//! how often a chromosome has each kind of row.

/// What a copy is.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum Part {
    /// A whole copy of the gene.
    Usual,
    /// A copy with the last exon of the pseudogene.
    Converted,
    /// A hybrid that ends as the gene, or that starts as it.
    Hybrid { is_gene_last: bool },
}

/// A copy with its number. Copies with the same name have the same one.
pub(super) type Own = (Part, usize);

/// How many chromosomes have no copy of the gene, against those with one.
const DELETED: f64 = 0.045;
/// How many have the same allele once more, or a copy of another allele.
const SAME: f64 = 0.03;
const OTHER: f64 = 0.001;
/// How many have a converted copy beside the same allele without the conversion, or alone. Then how
/// many of the first ones have one more of them.
const TANDEM: f64 = 0.5;
const ALONE: f64 = 0.1;
const MORE: f64 = 0.15;
/// How many have a hybrid that starts as the gene, or that ends as it.
const STARTS_AS_GENE: f64 = 0.1;
const ENDS_AS_GENE: f64 = 0.002;
/// How much more seldom such a copy stands beside an allele with other changes.
const UNLIKE: f64 = 0.01;
/// How many chromosomes have one allele, about.
const SHARE: f64 = 0.1;

/// How often a chromosome has a row of copies, against a usual one. `is_like` checks whether a copy
/// with a part of the pseudogene has the same changes as another copy.
fn weight(row: &[usize], parts: &[Own], is_like: &dyn Fn(usize, usize) -> bool) -> f64 {
    let is_usual = |copy: &&usize| parts[**copy].0 == Part::Usual;
    let usual: Vec<usize> = row.iter().filter(is_usual).copied().collect();
    let others: Vec<usize> = row.iter().filter(|copy| !is_usual(copy)).copied().collect();
    if row.is_empty() {
        return DELETED;
    }
    let mut weight = 1.0;
    for (place, copy) in usual.iter().enumerate() {
        let mut before = usual[..place].iter();
        weight *= match place {
            0 => SHARE,
            _ if before.any(|one| parts[*one].1 == parts[*copy].1) => SAME,
            _ => OTHER,
        };
    }
    let mut converted = 0;
    for copy in &others {
        let part = parts[*copy].0;
        let same = |one: &usize| is_like(*copy, *one);
        let is_ending = part
            == Part::Hybrid {
                is_gene_last: false,
            };
        if !usual.is_empty() && !usual.iter().any(same) && !is_ending {
            weight *= UNLIKE;
        }
        weight *= match part {
            Part::Hybrid { is_gene_last: true } => STARTS_AS_GENE,
            Part::Hybrid { .. } => ENDS_AS_GENE,
            _ => {
                converted += 1;
                match (converted, usual.is_empty()) {
                    (1, true) => ALONE * SHARE,
                    (1, false) => TANDEM,
                    _ => MORE,
                }
            }
        };
    }
    weight
}

/// All ways to put some copies on two chromosomes, the most usual one first, each with its weight.
/// The numbers are places in the copies.
pub(super) fn rows(
    parts: &[Own],
    is_like: &dyn Fn(usize, usize) -> bool,
) -> Vec<([Vec<usize>; 2], f64)> {
    let mut found: Vec<([Vec<usize>; 2], f64)> = Vec::new();
    let mut known: Vec<[Vec<Own>; 2]> = Vec::new();
    for set in 0..1_usize << parts.len() {
        let side = |is_second: usize| {
            let copies = 0..parts.len();
            let own = copies.filter(|copy| set >> copy & 1 == is_second);
            own.collect::<Vec<usize>>()
        };
        let sides = [side(0), side(1)];
        let mut kinds = sides.each_ref().map(|side| {
            let mut kinds: Vec<Own> = side.iter().map(|copy| parts[*copy]).collect();
            kinds.sort();
            kinds
        });
        kinds.sort();
        if known.contains(&kinds) {
            continue;
        }
        let both = if kinds[0] == kinds[1] { 1.0 } else { 2.0 };
        let [one, two] = sides.each_ref().map(|side| weight(side, parts, is_like));
        found.push((sides, both * one * two));
        known.push(kinds);
    }
    found.sort_by(|one, two| two.1.total_cmp(&one.1));
    found
}

#[cfg(test)]
mod tests {
    use super::{Own, Part, rows};

    const USUAL: Part = Part::Usual;
    const CONVERTED: Part = Part::Converted;
    const STARTS_AS_GENE: Part = Part::Hybrid { is_gene_last: true };
    const ENDS_AS_GENE: Part = Part::Hybrid {
        is_gene_last: false,
    };

    /// Checks all rows of some copies, each with its weight. `like` has the pairs of copies with the
    /// same changes.
    fn check(parts: &[Own], like: &[(usize, usize)], expected: &[(&[usize], &[usize], f64)]) {
        let is_like = |one: usize, two: usize| like.contains(&(one, two));
        let found = rows(parts, &is_like);
        assert_eq!(found.len(), expected.len(), "{found:?}");
        for (([one, two], weight), (left, right, known)) in found.iter().zip(expected) {
            assert_eq!((&one[..], &two[..]), (*left, *right), "{found:?}");
            assert!((weight / known - 1.0).abs() < 1e-9, "{weight} {known}");
        }
    }

    #[test]
    fn two_alleles_stand_on_two_chromosomes_most_often() {
        let expected: [(&[usize], &[usize], f64); 2] = [
            (&[1], &[0], 2.0 * 0.1 * 0.1),
            (&[0, 1], &[], 2.0 * (0.1 * 0.001) * 0.045),
        ];
        check(&[(USUAL, 0), (USUAL, 1)], &[], &expected);
    }

    #[test]
    fn the_same_allele_stands_twice_on_a_chromosome_more_often_than_another_one() {
        // Two equal chromosomes count once.
        let expected: [(&[usize], &[usize], f64); 2] = [
            (&[1], &[0], 0.1 * 0.1),
            (&[0, 1], &[], 2.0 * (0.1 * 0.03) * 0.045),
        ];
        check(&[(USUAL, 0), (USUAL, 0)], &[], &expected);
        let expected: [(&[usize], &[usize], f64); 3] = [
            (&[2], &[0, 1], 2.0 * 0.1 * (0.1 * 0.03)),
            (&[1, 2], &[0], 2.0 * (0.1 * 0.001) * 0.1),
            (&[0, 1, 2], &[], 2.0 * (0.1 * 0.03 * 0.001) * 0.045),
        ];
        check(&[(USUAL, 0), (USUAL, 0), (USUAL, 1)], &[], &expected);
    }

    #[test]
    fn a_converted_copy_stands_beside_the_allele_with_its_changes() {
        let expected: [(&[usize], &[usize], f64); 4] = [
            (&[2], &[0, 1], 2.0 * 0.1 * (0.1 * 0.5)),
            (&[0, 2], &[1], 2.0 * (0.1 * 0.5 * 0.01) * 0.1),
            (&[0, 1, 2], &[], 2.0 * (0.1 * 0.001 * 0.5) * 0.045),
            (&[1, 2], &[0], 2.0 * (0.1 * 0.001) * (0.1 * 0.1)),
        ];
        check(
            &[(CONVERTED, 0), (USUAL, 1), (USUAL, 2)],
            &[(0, 1)],
            &expected,
        );
    }

    #[test]
    fn a_second_converted_copy_stands_beside_the_first_one() {
        let expected: [(&[usize], &[usize], f64); 3] = [
            (&[1, 2], &[0], 2.0 * (0.1 * 0.5) * (0.1 * 0.1)),
            (&[0, 1, 2], &[], 2.0 * (0.1 * 0.5 * 0.15) * 0.045),
            (&[2], &[0, 1], 2.0 * 0.1 * (0.1 * 0.1 * 0.15)),
        ];
        check(
            &[(CONVERTED, 0), (CONVERTED, 0), (USUAL, 1)],
            &[(0, 2), (1, 2)],
            &expected,
        );
    }

    #[test]
    fn a_hybrid_that_starts_as_the_gene_stands_beside_the_allele_with_its_changes() {
        let expected: [(&[usize], &[usize], f64); 2] = [
            (&[1], &[0], 2.0 * 0.1 * 0.1),
            (&[0, 1], &[], 2.0 * (0.1 * 0.1) * 0.045),
        ];
        check(&[(STARTS_AS_GENE, 0), (USUAL, 1)], &[(0, 1)], &expected);
        let expected: [(&[usize], &[usize], f64); 2] = [
            (&[1], &[0], 2.0 * 0.1 * 0.1),
            (&[0, 1], &[], 2.0 * (0.1 * 0.1 * 0.01) * 0.045),
        ];
        check(&[(STARTS_AS_GENE, 0), (USUAL, 1)], &[], &expected);
    }

    #[test]
    fn a_hybrid_that_ends_as_the_gene_is_rare_beside_each_allele() {
        let expected: [(&[usize], &[usize], f64); 2] = [
            (&[1], &[0], 2.0 * 0.1 * 0.002),
            (&[0, 1], &[], 2.0 * (0.1 * 0.002) * 0.045),
        ];
        check(&[(ENDS_AS_GENE, 0), (USUAL, 1)], &[], &expected);
        check(&[(ENDS_AS_GENE, 0), (USUAL, 1)], &[(0, 1)], &expected);
    }

    #[test]
    fn no_copies_have_one_row_with_two_empty_chromosomes() {
        check(&[], &[], &[(&[], &[], 0.045 * 0.045)]);
    }
}
