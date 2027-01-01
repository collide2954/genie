//! The comparison of the variants of two files, for example of two call sets of the same sample.
//! Two variants are the same when they change the reference sequence in the same way. The files
//! can write them at other places or with other alleles. Large structural variants are the same
//! when their types, places and lengths are close, as in Truvari.

use std::collections::{BTreeMap, HashMap};

use crate::variant::{Call, Sv, Variant};
use crate::{Region, same_contig};

/// The most bases between two forms of the same insertion or deletion in a repeat. The other form
/// of a variant of a region can be this far out of the region.
pub const REACH: u64 = 1_000;
/// The most bases between the starts of two structural variants that are the same, and between
/// the other ends of two breakends.
const APART: u64 = 500;
/// The fewest bases that an insertion or a deletion adds or removes to be a structural variant.
const LARGE: u64 = 50;
/// The most samples with another genotype that a variant lists.
pub const LISTED: usize = 3;

/// What the other file has for a variant.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Outcome {
    /// Both files have the variant, and no sample has another genotype.
    Shared,
    /// Both files have the variant, and a sample has another genotype.
    Genotype,
    /// The other file does not have the variant.
    Only,
}

impl Outcome {
    pub const ALL: [Self; 3] = [Self::Shared, Self::Genotype, Self::Only];

    /// The outcome as people read it.
    pub fn label(self) -> &'static str {
        match self {
            Self::Shared => "In both files",
            Self::Genotype => "Other genotype",
            Self::Only => "Only here",
        }
    }
}

/// The least and the most copies of an allele that the genotype of a sample can have.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Copies {
    pub least: u8,
    pub most: u8,
}

impl Copies {
    /// The copies of an alternate allele in a sample, or of all alternate alleles.
    fn of(variant: &Variant, sample: usize, allele: Option<u8>) -> Self {
        let wanted = |number: &u8| allele.map_or(*number > 0, |allele| *number == allele);
        if let Some(numbers) = variant.genotypes.get(sample) {
            let known = numbers.iter().flatten();
            let missing = numbers.iter().filter(|number| number.is_none()).count();
            let least = known.filter(|number| wanted(number)).count();
            return Self {
                least: least as u8,
                most: (least + missing) as u8,
            };
        }
        let (least, most) = match variant.calls.get(sample) {
            Some(Call::Reference) => (0, 0),
            Some(Call::Half) => (1, 2),
            Some(Call::Het) => (1, 1),
            Some(Call::Alternate) => (2, 2),
            Some(Call::Missing) | None => (0, 2),
        };
        Self { least, most }
    }

    /// Checks if two genotypes can have the same number of copies.
    fn fits(self, other: Self) -> bool {
        self.least <= other.most && other.least <= self.most
    }
}

/// A sample with another genotype in the other file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Difference {
    /// The place of the sample among the samples of the file.
    pub sample: usize,
    /// The number of the alternate allele from 1, or nothing for all alternate alleles.
    pub allele: Option<u8>,
    pub here: Copies,
    pub there: Copies,
}

/// The result of the comparison for a variant.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Found {
    pub outcome: Outcome,
    /// The first samples with another genotype, when both files have the variant.
    pub samples: Vec<Difference>,
    /// The number of the other samples with another genotype.
    pub others: usize,
}

/// The samples of two files that compare, by their places. These are the samples with the same
/// name. When each file has one sample, they compare whatever their names are.
pub fn pairs(mine: &[String], theirs: &[String]) -> Vec<(usize, usize)> {
    if let ([_], [_]) = (mine, theirs) {
        return vec![(0, 0)];
    }
    let places: HashMap<&String, usize> = theirs.iter().zip(0..).collect();
    let mine = mine.iter().zip(0..);
    mine.filter_map(|(name, own)| Some((own, *places.get(name)?)))
        .collect()
}

/// A change of the reference sequence. The removed bases start at `start`, and the inserted bases
/// take their place.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
struct Edit {
    start: u64,
    removed: Vec<u8>,
    inserted: Vec<u8>,
}

impl Edit {
    /// The lengths of an edit, then its place and its bases. In this order, insertions of the same
    /// length follow each other from left to right, and deletions too.
    fn order(&self) -> (usize, usize, u64, &[u8], &[u8]) {
        let (removed, inserted) = (&self.removed, &self.inserted);
        (removed.len(), inserted.len(), self.start, removed, inserted)
    }

    /// The bases of an insertion or a deletion, or nothing for an edit that does both.
    fn bases(&self) -> Option<&[u8]> {
        match (&self.removed[..], &self.inserted[..]) {
            ([], bases) | (bases, []) => Some(bases),
            _ => None,
        }
    }
}

/// The changes that an alternate allele makes to the reference bases from `start`. An allele of
/// the same length makes a change at each base that differs. Another allele makes one change,
/// without the bases that both have at the end and at the start.
fn changes(start: u64, reference: &[u8], alternate: &[u8]) -> Vec<Edit> {
    if reference.len() == alternate.len() {
        let bases = reference.iter().zip(alternate).zip(start..);
        return bases
            .filter(|((old, new), _)| old != new)
            .map(|((old, new), start)| Edit {
                start,
                removed: vec![*old],
                inserted: vec![*new],
            })
            .collect();
    }
    let pairs = reference.iter().rev().zip(alternate.iter().rev());
    let after = pairs.take_while(|(old, new)| old == new).count();
    let reference = &reference[..reference.len() - after];
    let alternate = &alternate[..alternate.len() - after];
    let pairs = reference.iter().zip(alternate);
    let before = pairs.take_while(|(old, new)| old == new).count();
    vec![Edit {
        start: start + before as u64,
        removed: reference[before..].to_vec(),
        inserted: alternate[before..].to_vec(),
    }]
}

/// The changes of the alternate alleles of a variant, each with the number of its allele from 1.
/// An allele that is not a sequence of bases, such as `<DEL>` or `*`, has none.
fn edits(variant: &Variant) -> Vec<(u8, Edit)> {
    let reference = variant.reference.to_ascii_uppercase();
    let mut found = Vec::new();
    for (number, alternate) in (1..=u8::MAX).zip(&variant.alternates) {
        if alternate.bytes().all(|base| base.is_ascii_alphabetic()) {
            let alternate = alternate.to_ascii_uppercase();
            let start = variant.span.start();
            let made = changes(start, reference.as_bytes(), alternate.as_bytes());
            found.extend(made.into_iter().map(|edit| (number, edit)));
        }
    }
    found
}

/// Reads the bases of a region of the reference, or nothing when that fails.
pub type Bases<'a> = &'a mut dyn FnMut(Region) -> Option<Vec<u8>>;

/// Checks if two insertions or two deletions of the same length give the same sequence. The first
/// one is not after the second one. They do so when the reference bases between them repeat the
/// bases of the first one. The bases of the second one then continue the repeat.
fn same(first: &Edit, second: &Edit, bases: Bases<'_>) -> bool {
    let (Some(one), Some(two)) = (first.bases(), second.bases()) else {
        return false;
    };
    let between = second.start - first.start;
    let turn = (between % one.len() as u64) as usize;
    if !two.iter().eq(one[turn..].iter().chain(&one[..turn])) {
        return false;
    }
    let read = bases(Region::between(first.start, second.start));
    read.is_some_and(|read| {
        let read = read.iter().map(u8::to_ascii_uppercase);
        read.eq(one.iter().copied().cycle().take(between as usize))
    })
}

/// The number of the change of each edit. Edits that give the same sequence have the same number.
/// The edits are in their order, and each one is there once.
fn numbers(edits: &[&Edit], bases: Bases<'_>) -> Vec<usize> {
    let mut found: Vec<usize> = Vec::with_capacity(edits.len());
    for (at, edit) in edits.iter().enumerate() {
        let lengths = (edit.removed.len(), edit.inserted.len());
        let near = |other: &Edit| {
            other.bases().is_some()
                && (other.removed.len(), other.inserted.len()) == lengths
                && edit.start - other.start <= REACH
        };
        let before = edits[..at].iter().zip(&found).rev();
        let number = before
            .take_while(|(other, _)| near(other))
            .find(|(other, _)| same(other, edit, bases))
            .map(|(_, number)| *number);
        found.push(number.unwrap_or(at));
    }
    found
}

/// A structural variant as the comparison sees it.
struct Large<'a> {
    kind: Sv,
    start: u64,
    length: Option<u64>,
    mate: Option<&'a (String, u64)>,
}

impl<'a> Large<'a> {
    /// The structural variant of a record, or nothing for a small variant. An insertion or a
    /// deletion with all its bases is one when it changes the length by `LARGE` bases or more.
    fn of(variant: &'a Variant, edits: &[(u8, Edit)]) -> Option<Self> {
        let edit = edits.first().map(|(_, edit)| edit);
        let sizes = edit.map(|edit| (edit.removed.len() as u64, edit.inserted.len() as u64));
        let length = sizes.map(|(removed, inserted)| removed.abs_diff(inserted));
        if length.is_some_and(|length| length < LARGE) {
            return None;
        }
        if let Some(structure) = &variant.structure {
            return Some(Self {
                kind: structure.kind,
                start: variant.span.start(),
                length: structure.length,
                mate: structure.mate.as_ref(),
            });
        }
        let (removed, inserted) = sizes?;
        Some(Self {
            kind: match removed.saturating_sub(inserted) {
                0 => Sv::Insertion,
                _ => Sv::Deletion,
            },
            start: variant.span.start(),
            length,
            mate: None,
        })
    }

    /// Checks if two structural variants with near starts are the same one. They have the same
    /// type, and the shorter one has 70 % or more of the length of the longer one. The other ends
    /// of two breakends are near too.
    fn fits(&self, other: &Self) -> bool {
        let ends = match (self.mate, other.mate) {
            (Some((one, first)), Some((two, second))) => {
                same_contig(one, two) && first.abs_diff(*second) <= APART
            }
            (one, two) => one.is_none() && two.is_none(),
        };
        let lengths = self.length.zip(other.length);
        let lengths = lengths
            .is_none_or(|(one, two)| u128::from(one.min(two)) * 10 >= u128::from(one.max(two)) * 7);
        self.kind == other.kind && ends && lengths
    }
}

/// An alternate allele of a file. It has the place of its record and the number of the allele from
/// 1, or no number for all alternate alleles of the record.
type Allele = (usize, Option<u8>);

/// The alleles of two files that make the same change, the ones of this file first. The allele of
/// the record in question comes before them.
type Pair<'a> = (Option<u8>, &'a [Allele], &'a [Allele]);

/// Two files and their samples that compare.
struct Files<'a> {
    mine: &'a [Variant],
    theirs: &'a [Variant],
    samples: &'a [(usize, usize)],
}

impl Files<'_> {
    /// The result for the changes of a record. Nothing for a record that the other file does not
    /// have when no sample has its alleles.
    fn judge(&self, pairs: &[Pair<'_>]) -> Option<Found> {
        let shared = pairs.iter().any(|(_, _, theirs)| !theirs.is_empty());
        let mut differences = self.samples.iter().filter_map(|&(own, other)| {
            pairs.iter().find_map(|&(allele, mine, theirs)| {
                let difference = Difference {
                    sample: own,
                    allele,
                    here: copies(self.mine, mine, own),
                    there: copies(self.theirs, theirs, other),
                };
                let fits = difference.here.fits(difference.there);
                (!fits).then_some(difference)
            })
        });
        let samples: Vec<Difference> = differences.by_ref().take(LISTED).collect();
        let others = differences.count();
        if shared {
            let outcome = if samples.is_empty() {
                Outcome::Shared
            } else {
                Outcome::Genotype
            };
            return Some(Found {
                outcome,
                samples,
                others,
            });
        }
        let carried = self.samples.is_empty() || !samples.is_empty();
        carried.then(|| Found {
            outcome: Outcome::Only,
            samples: Vec::new(),
            others: 0,
        })
    }
}

/// How often a sample has the alleles of some records. Records with the same change add up, for
/// example when one of them has the change of one chromosome copy.
fn copies(variants: &[Variant], alleles: &[Allele], sample: usize) -> Copies {
    alleles
        .iter()
        .map(|&(record, allele)| Copies::of(&variants[record], sample, allele))
        .fold(Copies::default(), |sum, one| Copies {
            least: (sum.least + one.least).min(2),
            most: (sum.most + one.most).min(2),
        })
}

/// Compares the variants of a file with the variants of another file, and gives each variant what
/// it finds. The `samples` are the pairs of samples that compare. Without them, only the alleles
/// compare. A record without an alternate allele gets nothing.
pub fn mark(
    mine: &mut [Variant],
    theirs: &[Variant],
    samples: &[(usize, usize)],
    bases: Bases<'_>,
) {
    let found = compare(
        &Files {
            mine,
            theirs,
            samples,
        },
        bases,
    );
    for (variant, found) in mine.iter_mut().zip(found) {
        variant.compared = found.map(Box::new);
    }
}

/// The result of the comparison for each variant of the first file.
fn compare(files: &Files<'_>, bases: Bases<'_>) -> Vec<Option<Found>> {
    let own: Vec<Vec<(u8, Edit)>> = files.mine.iter().map(edits).collect();
    let other: Vec<Vec<(u8, Edit)>> = files.theirs.iter().map(edits).collect();
    let all = own.iter().chain(&other).flatten();
    let mut all: Vec<&Edit> = all.map(|(_, edit)| edit).collect();
    all.sort_by(|one, two| one.order().cmp(&two.order()));
    all.dedup();
    let numbers = numbers(&all, bases);
    let numbers: HashMap<&Edit, usize> = all.iter().copied().zip(numbers).collect();
    let alleles = |edits: &[Vec<(u8, Edit)>]| {
        let mut found: HashMap<usize, Vec<Allele>> = HashMap::new();
        for (edits, record) in edits.iter().zip(0..) {
            for (allele, edit) in edits {
                let alleles = found.entry(numbers[edit]).or_default();
                alleles.push((record, Some(*allele)));
            }
        }
        found
    };
    let (own_alleles, other_alleles) = (alleles(&own), alleles(&other));
    let records = files.theirs.iter().zip(&other).zip(0_usize..);
    let large: BTreeMap<(u64, usize), Large<'_>> = records
        .filter_map(|((variant, edits), record)| {
            let large = Large::of(variant, edits)?;
            Some(((large.start, record), large))
        })
        .collect();
    let records = files.mine.iter().zip(&own).zip(0_usize..);
    records
        .map(|((variant, edits), record)| {
            let any: [Allele; 1] = [(record, None)];
            let mut pairs: Vec<Pair<'_>> = edits
                .iter()
                .map(|(allele, edit)| {
                    let number = numbers[edit];
                    let theirs = other_alleles.get(&number);
                    let theirs = theirs.map_or(&[][..], Vec::as_slice);
                    (Some(*allele), own_alleles[&number].as_slice(), theirs)
                })
                .collect();
            if pairs.iter().all(|(_, _, theirs)| theirs.is_empty())
                && let Some(own) = Large::of(variant, edits)
            {
                if let Some(found) = nearest(files, &own, &any, &large) {
                    return Some(found);
                }
                if pairs.is_empty() {
                    pairs.push((None, &any, &[]));
                }
            }
            if pairs.is_empty() {
                return None;
            }
            files.judge(&pairs)
        })
        .collect()
}

/// The result for a structural variant from those near it in the other file. The nearest one
/// with the same genotypes comes first, then the nearest one.
fn nearest(
    files: &Files<'_>,
    own: &Large<'_>,
    any: &[Allele],
    large: &BTreeMap<(u64, usize), Large<'_>>,
) -> Option<Found> {
    let first = own.start.saturating_sub(APART);
    let last = own.start.saturating_add(APART);
    large
        .range((first, 0)..=(last, usize::MAX))
        .filter(|(_, other)| own.fits(other))
        .filter_map(|((start, record), _)| {
            let found = files.judge(&[(None, any, &[(*record, None)])])?;
            Some((start.abs_diff(own.start), found))
        })
        .min_by_key(|(distance, found)| (found.outcome != Outcome::Shared, *distance))
        .map(|(_, found)| found)
}

#[cfg(test)]
mod tests {
    use super::{Copies, Difference, Outcome, mark, pairs};
    use crate::Region;
    use crate::variant::{Annotations, Structure, Sv, Variant, genotypes};

    /// Bases with a repeat of CA from 3 to 11.
    const REFERENCE: &str = "TTGCACACACAGGTTACGTACGTAAAAAAAA";

    /// A variant with the genotypes of its samples, which have spaces between them.
    fn variant(start: u64, reference: &str, alternates: &str, samples: &str) -> Variant {
        let alternates: Vec<String> = alternates.split(',').map(str::to_owned).collect();
        let several = alternates.len() > 1;
        let (calls, numbers) = genotypes(samples.split_whitespace(), several);
        Variant {
            id: String::new(),
            span: Region::between(start, start + reference.len() as u64),
            reference: reference.to_owned(),
            alternates,
            quality: None,
            filter: "PASS".to_owned(),
            info: String::new(),
            annotations: Annotations::default(),
            structure: None,
            calls,
            genotypes: numbers,
            compared: None,
        }
    }

    /// A structural variant with a symbolic allele.
    fn symbolic(start: u64, kind: Sv, length: Option<u64>, samples: &str) -> Variant {
        Variant {
            structure: Some(Structure {
                kind,
                length,
                mate: None,
                around: [None; 2],
                precise: true,
            }),
            ..variant(start, "N", "<SV>", samples)
        }
    }

    fn breakend(start: u64, contig: &str, position: u64) -> Variant {
        let mut found = symbolic(start, Sv::Breakend, None, "0/1");
        let structure = found.structure.as_mut().unwrap();
        structure.mate = Some((contig.to_owned(), position));
        found
    }

    /// The variants of a file after the comparison with another file over bases.
    fn marked(mine: &[Variant], theirs: &[Variant], reference: &str) -> Vec<Variant> {
        let samples = mine.first().map_or(0, |variant| variant.calls.len());
        let samples: Vec<(usize, usize)> = (0..samples).map(|sample| (sample, sample)).collect();
        let mut found = mine.to_vec();
        mark(&mut found, theirs, &samples, &mut |region| {
            let (start, end) = (region.start() as usize, region.end() as usize);
            Some(reference.as_bytes().get(start..end)?.to_vec())
        });
        found
    }

    fn outcomes(variants: &[Variant]) -> Vec<Option<Outcome>> {
        let compared = variants.iter().map(|variant| variant.compared.as_ref());
        compared
            .map(|found| found.map(|found| found.outcome))
            .collect()
    }

    /// The outcomes of the variants of two files, each compared with the other.
    fn both(mine: &[Variant], theirs: &[Variant]) -> [Vec<Option<Outcome>>; 2] {
        [(mine, theirs), (theirs, mine)].map(|(one, two)| outcomes(&marked(one, two, REFERENCE)))
    }

    const SHARED: Option<Outcome> = Some(Outcome::Shared);
    const GENOTYPE: Option<Outcome> = Some(Outcome::Genotype);
    const ONLY: Option<Outcome> = Some(Outcome::Only);

    #[test]
    fn variants_are_in_both_files_or_only_in_one() {
        let mine = [
            variant(1, "T", "G", "0/1"),
            variant(12, "G", "C", "1/1"),
            variant(15, "A", "T", "0/1"),
            variant(16, "C", "T", "0/0"),
            variant(17, "G", "T", "./."),
        ];
        let theirs = [
            variant(1, "t", "g", "1|0"),
            variant(12, "G", "C", "0/1"),
            variant(15, "A", "C", "0/1"),
        ];
        assert_eq!(
            both(&mine, &theirs),
            [
                vec![SHARED, GENOTYPE, ONLY, None, None],
                vec![SHARED, GENOTYPE, ONLY]
            ]
        );
        let labels = Outcome::ALL.map(Outcome::label);
        assert_eq!(labels, ["In both files", "Other genotype", "Only here"]);
    }

    #[test]
    fn without_samples_only_the_alleles_compare() {
        let mine = [variant(1, "T", "G", ""), variant(12, "G", "C", "")];
        let theirs = [variant(1, "T", "G,C", "")];
        let found = both(&mine, &theirs);
        assert_eq!(found, [vec![SHARED, ONLY], vec![SHARED]]);
        let blocks = [variant(1, "T", "<NON_REF>", ""), variant(2, "G", ".", "")];
        assert_eq!(both(&blocks, &theirs), [vec![None, None], vec![ONLY]]);
    }

    #[test]
    fn samples_compare_by_their_names() {
        let names =
            |text: &str| -> Vec<String> { text.split_whitespace().map(str::to_owned).collect() };
        let trio = names("HG002 HG003 HG004");
        assert_eq!(pairs(&trio, &names("HG004 NA1 HG002")), [(0, 2), (2, 0)]);
        assert_eq!(pairs(&names("HG002"), &names("default")), [(0, 0)]);
        assert_eq!(pairs(&trio, &names("default")), []);
        assert_eq!(pairs(&names("HG004"), &trio), [(0, 2)]);
        assert_eq!(pairs(&trio, &[]), []);
    }

    #[test]
    fn a_variant_lists_the_samples_with_another_genotype() {
        let mine = [variant(1, "T", "G", "0/1 0/1 1/1 0/0 0/1 0/1")];
        let theirs = [variant(1, "T", "G", "0/1 1/1 0/1 0/1 0/0 1/1")];
        let found = marked(&mine, &theirs, REFERENCE);
        let found = found[0].compared.as_ref().unwrap();
        let exact = |copies| Copies {
            least: copies,
            most: copies,
        };
        let difference = |sample, own, other| Difference {
            sample,
            allele: Some(1),
            here: exact(own),
            there: exact(other),
        };
        assert_eq!(found.outcome, Outcome::Genotype);
        assert_eq!(
            found.samples,
            [
                difference(1, 1, 2),
                difference(2, 2, 1),
                difference(3, 0, 1)
            ]
        );
        assert_eq!(found.others, 2);
        let only = marked(&mine, &[], REFERENCE);
        let only = only[0].compared.as_ref().unwrap();
        assert_eq!((only.samples.len(), only.others), (0, 0));
    }

    #[test]
    fn bases_together_are_the_same_as_bases_alone() {
        let mine = [variant(15, "ACG", "GCT", "0/1")];
        let theirs = [
            variant(15, "A", "G", "0/1"),
            variant(16, "C", "T", "0/1"),
            variant(17, "G", "T", "0/1"),
        ];
        assert_eq!(
            both(&mine, &theirs),
            [vec![SHARED], vec![SHARED, ONLY, SHARED]]
        );
        let part = &theirs[..1];
        assert_eq!(both(&mine, part), [vec![GENOTYPE], vec![SHARED]]);
        let mine = [
            variant(15, "ACG", "GCT", "0/1"),
            variant(15, "A", "G", "1/0"),
        ];
        let theirs = [variant(15, "A", "G", "1/1"), variant(17, "G", "T", "0/1")];
        assert_eq!(both(&mine, &theirs), [[SHARED; 2], [SHARED; 2]]);
        let twice = [variant(1, "T", "G", "1/1"), variant(1, "T", "G", "1/1")];
        let once = [variant(1, "T", "G", "1/1")];
        assert_eq!(both(&twice, &once), [vec![SHARED; 2], vec![SHARED]]);
    }

    #[test]
    fn alleles_of_one_record_are_the_same_as_records_of_their_own() {
        let mine = [variant(15, "A", "G,T", "1/2")];
        let split = [variant(15, "A", "G", "1/0"), variant(15, "A", "T", "0/1")];
        assert_eq!(both(&mine, &split), [vec![SHARED], vec![SHARED; 2]]);
        let missing = [variant(15, "A", "G", "1/."), variant(15, "A", "T", "./1")];
        assert_eq!(both(&mine, &missing), [vec![SHARED], vec![SHARED; 2]]);
        let one = [variant(15, "A", "G", "0/1")];
        assert_eq!(both(&mine, &one), [vec![GENOTYPE], vec![SHARED]]);
        let found = marked(&mine, &one, REFERENCE);
        let found = &found[0].compared.as_ref().unwrap().samples[0];
        assert_eq!((found.allele, found.here.least), (Some(2), 1));
        let star = [variant(15, "A", "G,*", "1/2")];
        assert_eq!(both(&star, &one), [[SHARED], [SHARED]]);
        let unlike = [variant(15, "A", "G", "0/."), variant(1, "T", "G", "0/1")];
        let twice = [variant(15, "A", "G", "1/1")];
        assert_eq!(
            both(&unlike, &twice),
            [vec![GENOTYPE, ONLY], vec![GENOTYPE]]
        );
        let half = [variant(15, "A", "G", "1/.")];
        assert_eq!(both(&half, &twice), [[SHARED], [SHARED]]);
    }

    #[test]
    fn insertions_and_deletions_in_a_repeat_can_have_other_places() {
        let left = [variant(2, "GCA", "G", "0/1")];
        let right = [variant(8, "ACA", "A", "0/1")];
        assert_eq!(both(&left, &right), [[SHARED], [SHARED]]);
        let left = [variant(2, "G", "GCA", "0/1")];
        let right = [variant(10, "A", "ACA", "0/1")];
        assert_eq!(both(&left, &right), [[SHARED], [SHARED]]);
        let wide = [variant(1, "TGCA", "TGCACA", "0/1")];
        assert_eq!(both(&wide, &right), [[SHARED], [SHARED]]);
        let other = [variant(10, "A", "ACT", "0/1")];
        assert_eq!(both(&left, &other), [[ONLY], [ONLY]]);
        let apart = [variant(0, "T", "TA", "0/1")];
        let far = [variant(24, "A", "AA", "0/1")];
        assert_eq!(both(&apart, &far), [[ONLY], [ONLY]]);
        let deletion = [variant(2, "GCA", "G", "0/1")];
        assert_eq!(both(&deletion, &left), [[ONLY], [ONLY]]);
        let mixed = [variant(2, "GCA", "GT", "0/1")];
        let shifted = [variant(4, "ACA", "AT", "0/1")];
        assert_eq!(both(&mixed, &shifted), [[ONLY], [ONLY]]);
        assert_eq!(both(&mixed, &mixed), [[SHARED], [SHARED]]);
    }

    #[test]
    fn forms_in_a_long_repeat_are_near_each_other() {
        let reference = "a".repeat(2_000);
        let first = [variant(0, "A", "AA", "0/1")];
        let near = [variant(1_000, "A", "AA", "0/1")];
        let far = [variant(1_001, "A", "AA", "0/1")];
        assert_eq!(outcomes(&marked(&first, &near, &reference)), [SHARED]);
        assert_eq!(outcomes(&marked(&near, &first, &reference)), [SHARED]);
        assert_eq!(outcomes(&marked(&first, &far, &reference)), [ONLY]);
        // The bases do not come, so nobody knows if the forms are the same.
        assert_eq!(outcomes(&marked(&first, &near, "")), [ONLY]);
        let steps = [
            variant(0, "A", "AT", "0/1"),
            variant(0, "A", "ACC", "0/1"),
            variant(500, "A", "AG", "0/1"),
            variant(700, "A", "AA", "0/1"),
        ];
        let found = marked(&steps, &first, &reference);
        assert_eq!(outcomes(&found), [ONLY, ONLY, ONLY, SHARED]);
    }

    #[test]
    fn structural_variants_are_the_same_when_they_are_close() {
        let one = |kind, start, length| [symbolic(start, kind, length, "0/1")];
        let own = one(Sv::Deletion, 5_000, Some(1_000));
        let cases = [
            (one(Sv::Deletion, 5_500, Some(1_000)), SHARED),
            (one(Sv::Deletion, 4_500, Some(1_000)), SHARED),
            (one(Sv::Deletion, 5_501, Some(1_000)), ONLY),
            (one(Sv::Deletion, 4_499, Some(1_000)), ONLY),
            (one(Sv::Deletion, 5_000, Some(700)), SHARED),
            (one(Sv::Deletion, 5_000, Some(699)), ONLY),
            (one(Sv::Deletion, 5_000, None), SHARED),
            (one(Sv::Duplication, 5_000, Some(1_000)), ONLY),
        ];
        for (other, outcome) in cases {
            assert_eq!(both(&own, &other), [[outcome], [outcome]], "{other:?}");
        }
        let none = [symbolic(5_000, Sv::Deletion, Some(1_000), "0/0")];
        assert_eq!(outcomes(&marked(&none, &[], REFERENCE)), [None]);
        let short = one(Sv::Deletion, 5_000, Some(20));
        assert_eq!(both(&short, &short), [[SHARED], [SHARED]]);
    }

    #[test]
    fn breakends_are_the_same_when_both_ends_are_close() {
        let own = [breakend(5_000, "chr2", 9_000)];
        let cases = [
            (breakend(5_100, "2", 9_500), SHARED),
            (breakend(5_100, "chr2", 8_500), SHARED),
            (breakend(5_100, "chr2", 9_501), ONLY),
            (breakend(5_100, "chr3", 9_000), ONLY),
            (symbolic(5_100, Sv::Breakend, None, "0/1"), ONLY),
        ];
        for (other, outcome) in cases {
            let found = both(&own, std::slice::from_ref(&other));
            assert_eq!(found, [[outcome], [outcome]], "{other:?}");
        }
    }

    #[test]
    fn long_alleles_are_the_same_as_symbolic_ones() {
        let bases = |count| format!("G{}", "ACGTT".repeat(count));
        let long = [variant(5_000, &bases(10), "G", "0/1")];
        let deletion = [symbolic(5_000, Sv::Deletion, Some(60), "0/1")];
        let insertion = [symbolic(5_000, Sv::Insertion, Some(60), "0/1")];
        assert_eq!(both(&long, &deletion), [[SHARED], [SHARED]]);
        assert_eq!(both(&long, &insertion), [[ONLY], [ONLY]]);
        let added = [variant(5_000, "G", &bases(10), "0/1")];
        assert_eq!(both(&added, &insertion), [[SHARED], [SHARED]]);
        assert_eq!(both(&added, &deletion), [[ONLY], [ONLY]]);
        // The sequences of two long insertions can differ in a few bases.
        let other = [variant(5_100, "G", &bases(11), "0/1")];
        assert_eq!(both(&added, &other), [[SHARED], [SHARED]]);
        let small = [variant(5_000, "G", &bases(9), "0/1")];
        assert_eq!(both(&small, &insertion), [[ONLY], [ONLY]]);
        // A type in the INFO column does not make a small insertion a structural variant.
        let mut named = small.clone();
        named[0].structure = insertion[0].structure.clone();
        assert_eq!(both(&named, &insertion), [[ONLY], [ONLY]]);
    }

    #[test]
    fn the_nearest_structural_variant_with_the_same_genotype_counts() {
        let one = |start, samples| symbolic(start, Sv::Deletion, Some(1_000), samples);
        let own = [one(5_000, "0/1")];
        let theirs = [
            one(4_800, "0/0"),
            one(5_100, "1/1"),
            one(5_300, "0/1"),
            one(5_400, "0/1"),
        ];
        assert_eq!(outcomes(&marked(&own, &theirs, REFERENCE)), [SHARED]);
        let found = marked(&own, &theirs[..2], REFERENCE);
        let found = found[0].compared.as_ref().unwrap();
        assert_eq!(found.outcome, Outcome::Genotype);
        let copies = (found.samples[0].allele, found.samples[0].there.least);
        assert_eq!(copies, (None, 2));
        // A record with two alternate alleles counts all of them.
        for (text, other) in [("1/2", 1), ("0/2", 2)] {
            let mut several = one(5_000, text);
            several.alternates.push("<DUP>".to_owned());
            (several.calls, several.genotypes) = genotypes([text].into_iter(), true);
            let found = marked(&[several], &theirs[other..=other], REFERENCE);
            assert_eq!(outcomes(&found), [SHARED], "{text}");
        }
        let missing = [one(5_000, "./.")];
        assert_eq!(outcomes(&marked(&missing, &theirs, REFERENCE)), [SHARED]);
    }
}
