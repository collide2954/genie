//! The copies of a gene that has a pseudogene beside it, from long reads. `CYP2D6` is such a gene.
//! A chromosome can have no `CYP2D6`, one copy, or some copies in a row, and a copy can start or
//! end as the pseudogene `CYP2D7`. An aligner puts all of these on the two places of the genome.
//! So this module takes the reads apart again. It finds the blocks of each read, compares the
//! copies of the gene, and looks for the two chromosomes that explain all the reads.

mod blocks;
mod copy;
mod groups;
#[cfg(test)]
pub(crate) mod made;
mod pair;

use blocks::Index;
use copy::{Copy, Cut};
use groups::{Group, Model, consensus};
use pair::Search;

pub use blocks::Places;
pub use pair::{Pair, Row};

use crate::alignment::Alignment;
use crate::calling::Reference;
use crate::consensus::Step;

/// The most times that the pair of chromosomes makes the groups of copies better.
const ROUNDS: usize = 6;

/// A base that differs between the gene and the pseudogene.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Mark {
    pub position: u64,
    /// Whether the copy has the base of the pseudogene.
    pub is_other: bool,
}

/// Copies of the gene with the same sequence and the same blocks beside them.
#[derive(Debug, Clone, PartialEq)]
pub struct Kind {
    /// Whether a spacer stands before the copies, as before the pseudogene.
    pub is_spaced: bool,
    /// Whether the copies stand at the place of the pseudogene.
    pub is_last: bool,
    /// The marks where the copies have the base of the gene or of the pseudogene.
    pub marks: Vec<Mark>,
    /// The copies in the reads, aligned to the gene.
    pub reads: Vec<Alignment>,
}

/// The copies in the reads of a sample.
#[derive(Debug, Clone, PartialEq)]
pub struct Found {
    pub kinds: Vec<Kind>,
    /// The pairs of chromosomes that explain the reads, the best first, with their chances. There is
    /// one or more.
    pub pairs: Vec<(Pair, f64)>,
    pub reads: usize,
    /// The reads that do not fit the best pair.
    pub strange: usize,
}

fn kind(copies: &[Copy], members: &Group, index: &Index, places: &Places) -> Kind {
    let unit = index.unit.len();
    let beside = consensus(copies, members, &[unit, unit + 1]);
    let sites: Vec<usize> = index.differences.iter().map(|one| one.place).collect();
    let bases = consensus(copies, members, &sites);
    let marks = index.differences.iter().zip(bases);
    let marks = marks.filter_map(|(difference, code)| {
        let base = *b"ACGT".get(usize::from(code))?;
        let is_other = base == difference.other;
        (is_other || base == difference.own).then_some(Mark {
            position: places.gene + difference.place as u64,
            is_other,
        })
    });
    let reads = members.iter().map(|copy| copies[*copy].alignment.clone());
    Kind {
        is_spaced: beside[0] == 1,
        is_last: beside[1] == 1,
        marks: marks.collect(),
        reads: reads.collect(),
    }
}

/// The place in the pseudogene of each base of the gene. A base that the pseudogene lacks has none.
pub(crate) fn twin(genome: &Reference<'_>, places: &Places) -> Option<Vec<Option<u64>>> {
    let text = |from, to| Some(genome.text(from, to)?.into_bytes());
    let gene = text(places.gene, places.after)?;
    let pseudogene = text(places.pseudogene, places.right)?;
    let mut next = places.pseudogene;
    let mut found = Vec::new();
    for step in blocks::steps(&gene, &pseudogene)? {
        match step {
            Step::Pair => found.push(Some(next)),
            Step::Missing => found.push(None),
            Step::Extra => {}
        }
        next += u64::from(step != Step::Missing);
    }
    Some(found)
}

/// The copies of the gene in some reads. `bases` are the bases of the genome from `start`, with all
/// of the places. More bases on both sides help to recognize another gene of the family. Nothing
/// for too few reads.
pub fn copies(
    reads: &[&Alignment],
    (bases, start): (&[u8], u64),
    places: &Places,
) -> Option<Found> {
    let index = Index::new(&Reference { bases, start }, places)?;
    let mut cut = Cut::new(reads, &index, places);
    groups::clean(&mut cut.copies);
    let mut model = Model::new(&cut.copies, &index.unit, cut.depth);
    let mut groups = model.groups();
    let mut last = Vec::new();
    let mut found = None;
    for _ in 0..ROUNDS {
        if groups == last {
            break;
        }

        model.learn(&groups);
        model.join(&mut groups);
        groups.sort();
        let kinds = groups.iter();
        let kinds: Vec<Kind> = kinds
            .map(|members| kind(&cut.copies, members, &index, places))
            .collect();
        let own: Vec<Vec<u8>> = groups.iter().map(|group| model.consensus(group)).collect();
        let fits = |copy| own.iter().map(|own| model.fit(copy, own)).collect();
        let fits = (0..cut.copies.len()).map(fits).collect();
        let mut search = Search::new(places, &cut.chains, &kinds, fits);
        let pairs = search.pairs();
        let (pair, _) = pairs.first()?;
        let (mut next, strange) = search.placed(pair);
        // The next round has the kinds of the best pair alone.
        let mut place = 0..;
        next.retain(|_| {
            let place = place.next();
            pair.iter().flatten().any(|kind| Some(*kind) == place)
        });
        next.sort();
        found = Some(Found {
            kinds,
            pairs,
            reads: cut.reads,
            strange,
        });
        last = std::mem::replace(&mut groups, next);
    }
    found
}

#[cfg(test)]
mod tests {
    use super::made::{GENE, Made, best, read_of, reads};
    use super::{Found, copies};
    use crate::alignment::{Alignment, DUPLICATE, QC_FAIL, SECONDARY};

    /// The usual gene and the usual pseudogene as text.
    const USUAL: &str = "g50 -p50|";

    fn found(made: &Made, reads: &[Alignment]) -> Option<Found> {
        let reads: Vec<&Alignment> = reads.iter().collect();
        copies(&reads, made.genome(), &made.places)
    }

    /// The best pair for reads from two chromosomes, without errors and with one error in 25
    /// bases.
    fn both(made: &Made, chromosomes: [&[u8]; 2]) -> [String; 2] {
        [(15, 0), (30, 25)].map(|(depth, errors)| {
            let found = found(made, &reads(&chromosomes, depth, errors)).unwrap();
            assert!(found.pairs[0].1 > 0.9, "{:?}", found.pairs);
            assert_eq!(found.strange, 0);
            best(&found)
        })
    }

    #[test]
    fn a_usual_sample_has_one_kind_for_each_gene() {
        let made = Made::new();
        let usual = made.usual(&[(&made.gene, false)]);
        let reads = reads(&[&usual, &usual], 12, 0);
        let found = found(&made, &reads).unwrap();
        assert_eq!(best(&found), format!("{USUAL} / {USUAL}"));
        assert_eq!(found.kinds.len(), 2);
        assert_eq!((found.reads, found.strange), (reads.len(), 0));
        assert_eq!(
            both(&made, [&usual, &usual])[1],
            format!("{USUAL} / {USUAL}")
        );
    }

    #[test]
    fn a_chromosome_can_lack_the_gene() {
        let made = Made::new();
        let usual = made.usual(&[(&made.gene, false)]);
        let none = made.usual(&[]);
        let one = format!("-p50| / {USUAL}");
        assert_eq!(both(&made, [&none, &usual]), [&*one; 2]);
        assert_eq!(both(&made, [&none, &none]), ["-p50| / -p50|"; 2]);
    }

    #[test]
    fn a_chromosome_can_have_more_copies() {
        let made = Made::new();
        let usual = made.usual(&[(&made.gene, false)]);
        let gene = (&made.gene[..], false);
        let two = made.usual(&[gene, gene]);
        let text = format!("{USUAL} / g50 {USUAL}");
        assert_eq!(both(&made, [&two, &usual]), [&*text; 2]);
        let text = format!("-p50| / g50 {USUAL}");
        assert_eq!(both(&made, [&two, &made.usual(&[])]), [&*text; 2]);
    }

    #[test]
    fn copies_that_differ_are_two_kinds() {
        let made = Made::new();
        let usual = made.usual(&[(&made.gene, false)]);
        let other = made.gene_with(&[555, 801]);
        let other = made.usual(&[(&other, false)]);
        let text = format!("{USUAL} / {USUAL}");
        for (depth, errors) in [(15, 0), (30, 25)] {
            let reads = reads(&[&usual, &other], depth, errors);
            let found = found(&made, &reads).unwrap();
            assert_eq!(best(&found), text);
            assert_eq!(found.kinds.len(), 3);
            let [one, two] = &found.pairs[0].0;
            assert_ne!(one[0], two[0]);
            assert_eq!(one[1], two[1]);
        }
    }

    #[test]
    fn a_copy_can_start_or_end_as_the_pseudogene() {
        let made = Made::new();
        let usual = made.usual(&[(&made.gene, false)]);
        let gene = (&made.gene[..], false);
        // A copy with the right end of the gene, before the usual one.
        let ends = made.ends_as_other(200);
        let two = made.usual(&[gene, (&ends, true)]);
        let text = format!("{USUAL} / g50 -p6g44 -p50|");
        assert_eq!(both(&made, [&two, &usual]), [&*text; 2]);
        // One copy with the right end of the pseudogene in place of both genes.
        let starts = made.starts_as_other(400);
        let one = made.chromosome(&[(&starts, false)]);
        let text = format!("g13p37| / {USUAL}");
        assert_eq!(both(&made, [&one, &usual]), [&*text; 2]);
        let two = made.chromosome(&[gene, (&starts, false)]);
        let text = format!("{USUAL} / g50 g13p37|");
        assert_eq!(both(&made, [&two, &usual]), [&*text; 2]);
    }

    #[test]
    fn another_gene_of_the_family_is_no_copy() {
        let made = Made::new();
        let usual = made.usual(&[(&made.gene, false)]);
        // One base in 12 is not the one of the gene.
        let places: Vec<usize> = (5..GENE).step_by(12).collect();
        let family = made.gene_with(&places);
        let with = [&usual[..], &family, &usual[..3_000]].concat();
        let text = format!("{USUAL} / {USUAL}");
        assert_eq!(both(&made, [&with, &usual]), [&*text; 2]);
    }

    #[test]
    fn the_copies_are_aligned_to_the_gene() {
        let made = Made::new();
        let usual = made.usual(&[(&made.gene, false)]);
        let found = found(&made, &reads(&[&usual, &usual], 12, 0)).unwrap();
        let gene = &found.kinds[found.pairs[0].0[0][0]];
        assert!(gene.reads.len() > 8);
        for read in &gene.reads {
            let (at, start) = made.genome();
            let from = (read.start - start) as usize;
            assert_eq!(at[from..from + read.bases.len()], read.bases[..]);
            assert_eq!(read.cigar.len(), 1);
            assert_eq!(read.qualities.len(), read.bases.len());
        }
        let last = &found.kinds[found.pairs[0].0[0][1]];
        assert!(last.reads.iter().any(|read| read.cigar.len() == 5));
        let marks: Vec<u64> = gene.marks.iter().map(|mark| mark.position).collect();
        let places = (20..GENE as u64).step_by(30);
        assert!(
            marks
                .into_iter()
                .eq(places.map(|place| made.places.gene + place))
        );
    }

    #[test]
    fn each_read_counts_once() {
        let made = Made::new();
        let usual = made.usual(&[(&made.gene, false)]);
        let own = reads(&[&usual, &usual], 12, 0);
        let mut more = own.clone();
        // A part of a read, and reads that say nothing.
        for (at, flags) in [(3, 0), (4, SECONDARY), (5, DUPLICATE), (6, QC_FAIL)] {
            let mut read = own[at].clone();
            read.flags = flags;
            if flags == 0 {
                read.bases.truncate(500);
                read.qualities.truncate(500);
            } else {
                read.name = format!("other{at}");
            }
            more.push(read);
        }
        assert_eq!(found(&made, &more), found(&made, &own));
    }

    #[test]
    fn a_read_can_fit_nowhere() {
        let made = Made::new();
        let usual = made.usual(&[(&made.gene, false)]);
        let mut reads = reads(&[&usual, &usual], 12, 0);
        // The gene stands directly before the right side.
        let odd = made.chromosome(&[(&made.gene, false)]);
        reads.push(read_of("odd", odd[3_000..6_200].to_vec(), false));
        let found = found(&made, &reads).unwrap();
        assert_eq!(best(&found), format!("{USUAL} / {USUAL}"));
        assert_eq!((found.reads, found.strange), (reads.len(), 1));
    }

    #[test]
    fn few_reads_have_no_copies() {
        let made = Made::new();
        let usual = made.usual(&[(&made.gene, false)]);
        assert_eq!(found(&made, &[]), None);
        assert_eq!(found(&made, &reads(&[&usual], 1, 0)), None);
        // The genome lacks the right side.
        let reads = reads(&[&usual, &usual], 12, 0);
        let reads: Vec<&Alignment> = reads.iter().collect();
        let (bases, start) = made.genome();
        let end = (made.places.end - start) as usize;
        assert!(copies(&reads, (&bases[..end], start), &made.places).is_some());
        assert!(copies(&reads, (&bases[..end - 1], start), &made.places).is_none());
    }
}
