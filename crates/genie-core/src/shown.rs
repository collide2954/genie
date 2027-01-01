//! What the records of a VCF file show of the changes of a gene, for the names of its alleles in
//! [`crate::star`]. Most files list only the places where a sample differs from the genome. So a
//! place without a record is unknown, and never counts as the genome.
//!
//! Callers write the same change in different ways. The records and the changes of the gene both
//! come to one form here, with each change as short and as far left as possible.

use crate::calling::Reference;
use crate::codon::Code;
use crate::effect;
use crate::star::{Change, Gene, Phase, Sample, Seen, Stray};
use crate::{Feature, Region, same_contig};

/// A file can write another base for one of these, such as N.
fn is_known(base: u8) -> bool {
    b"ACGT".contains(&base.to_ascii_uppercase())
}

/// True when two texts of the genome can be the same.
fn is_same(one: &str, other: &str) -> bool {
    let mut pairs = one.bytes().zip(other.bytes());
    one.len() == other.len()
        && pairs.all(|(a, b)| a.eq_ignore_ascii_case(&b) || !is_known(a) || !is_known(b))
}

/// The least quality of a genotype that counts. One in 100 such genotypes is wrong.
pub const LEAST_QUALITY: f32 = 20.0;

/// The reason that a sample has no data of a change.
#[derive(Debug, Clone, PartialEq)]
pub enum Doubt {
    /// The file has no record of the place.
    Unlisted,
    /// The record has no genotype for a copy.
    NoCall,
    /// The record did not pass this filter.
    Filter(String),
    /// The genotype has a quality below [`LEAST_QUALITY`].
    Quality(f32),
    /// The sample has no reads at the place.
    NoReads,
    /// The sample has only this many reads at the place.
    Few(u32),
    /// Only this many of all the reads at the place show an allele of the genotype. Two alleles of
    /// two copies have about half of the reads each.
    Share(u32, u32),
    /// Another variant lies over the place, and the file does not have its bases there.
    Covered,
    /// The gene has one copy, and the genotype has two different alleles.
    Mixed,
    /// A record of the gene has other bases for the genome than the genome that is open.
    Genome,
}

/// The genotype of a sample in a record.
#[derive(Debug, Clone, PartialEq)]
pub struct Record {
    /// The bases of the genome that the record is about. A block of a gVCF file has many.
    pub region: Region,
    pub reference: String,
    pub alternates: Vec<String>,
    /// The number of the allele of each copy, 0 for the genome. Nothing for a missing allele.
    pub alleles: Vec<Option<usize>>,
    /// The phase set of a genotype with a phase.
    pub set: Option<u64>,
    /// The reason that the genotype does not count.
    pub doubt: Option<Doubt>,
}

impl Record {
    /// A record without a genotype.
    pub fn new(region: Region, reference: &str, alternates: Vec<String>) -> Self {
        Self {
            region,
            reference: reference.to_owned(),
            alternates,
            alleles: Vec::new(),
            set: None,
            doubt: None,
        }
    }
}

/// What a file shows of a gene in a sample.
#[derive(Debug, Clone, PartialEq)]
pub struct Shown {
    /// The copies of the gene.
    pub copies: u8,
    /// What the sample shows of each change of the gene, in their order.
    pub seen: Vec<Seen>,
    /// The reason for each change that has no data for all copies.
    pub doubts: Vec<Option<Doubt>>,
    /// The changes of the protein that no allele of the gene has.
    pub strays: Vec<Stray>,
    /// More such changes, whose genotype has a doubt. They do not count for the names.
    pub unsure: Vec<(String, Doubt)>,
}

impl Shown {
    pub fn sample(&self) -> Sample<'_> {
        Sample {
            copies: self.copies,
            seen: &self.seen,
            strays: &self.strays,
        }
    }
}

/// A stretch of a contig in half bases, where the base 5 is 10 and the space after it is 11. So an
/// insertion has a place of its own between two bases.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Stretch {
    start: u64,
    end: u64,
}

impl Stretch {
    fn of(region: Region) -> Self {
        Self {
            start: 2 * region.start(),
            end: 2 * region.end(),
        }
    }

    fn has(self, half: u64) -> bool {
        (self.start..self.end).contains(&half)
    }

    fn meets(self, other: Self) -> bool {
        self.start < other.end && other.start < self.end
    }
}

/// The form of a change.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Form {
    Base,
    Insertion,
    Deletion,
    /// Bases that go, and another number of bases that come.
    Mixed,
}

pub(crate) fn form(change: &Change) -> Form {
    let (old, new) = (change.reference.as_bytes(), change.alternate.as_bytes());
    match (old.len(), new.len()) {
        (1, 1) => Form::Base,
        (1, _) if old[0] == new[0] => Form::Insertion,
        (_, 1) if old[0] == new[0] => Form::Deletion,
        _ => Form::Mixed,
    }
}

/// Where a change lies. The base before an insertion or a deletion is not a part of it.
fn stretch(change: &Change) -> Stretch {
    let start = 2 * change.position;
    let end = start + 2 * change.reference.len() as u64;
    let (start, end) = match form(change) {
        Form::Base => (start, start + 1),
        Form::Insertion => (start + 1, start + 2),
        Form::Deletion => (start + 2, end - 1),
        Form::Mixed => (start, end),
    };
    Stretch { start, end }
}

/// The smallest changes that put bases in the place of a region. Nothing when the region is not in
/// the bases of the genome.
pub(crate) fn parts(genome: &Reference, region: Region, new: &str) -> Option<Vec<Change>> {
    genome.text(region.start(), region.end())?;
    let Some(whole) = Change::of(genome.bases, genome.start, region, new) else {
        return Some(Vec::new());
    };
    if whole.reference.len() != whole.alternate.len() {
        return Some(vec![whole]);
    }
    let bases = whole.reference.chars().zip(whole.alternate.chars());
    let changed = (whole.position..).zip(bases).filter(|(_, (a, b))| a != b);
    let single = |(position, (old, new)): (u64, (char, char))| Change {
        position,
        reference: old.to_string(),
        alternate: new.to_string(),
    };
    Some(changed.map(single).collect())
}

/// An alternate allele of a record.
#[derive(Debug)]
enum Spelled {
    Parts(Vec<Change>),
    /// Another record takes the bases away (`*`).
    Gone,
    /// The record does not have the bases, as for `<DEL>`.
    Open,
}

/// What a copy shows of a change at a place.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Sight {
    Has,
    Lacks,
    /// The copy lacks the change, because it has another one there.
    Other,
    /// The record is about the change, and does not show if the copy has it.
    Unknown,
    /// The record is not about the change.
    Nothing,
}

/// A record with its alleles in the form of the changes of the gene.
struct Checked<'a> {
    record: &'a Record,
    stretch: Stretch,
    alternates: Vec<Spelled>,
    /// True for a record that describes each allele at its place, as a block of a gVCF file.
    is_whole: bool,
    doubt: Option<Doubt>,
}

/// True for the alternate allele of a gVCF file that stands for all other alleles.
fn is_any(alternate: &str) -> bool {
    matches!(alternate, "<*>" | "<NON_REF>" | "<X>" | "<M>")
}

impl<'a> Checked<'a> {
    fn new(record: &'a Record, genome: &Reference) -> Self {
        let start = record.region.start();
        let own = Region::between(start, start + record.reference.len() as u64);
        // A long block starts far from the gene, where nobody has the bases to compare.
        let known = genome.text(own.start(), own.end());
        let is_same = known.is_none_or(|known| is_same(&known, &record.reference));
        let spell = |alternate: &String| {
            if alternate == "*" {
                return Spelled::Gone;
            }
            let is_bases = alternate.bytes().all(is_known);
            let parts = is_bases.then(|| parts(genome, own, alternate)).flatten();
            parts.map_or(Spelled::Open, Spelled::Parts)
        };
        let is_whole = record.alternates.is_empty();
        Self {
            record,
            stretch: Stretch::of(record.region),
            alternates: record.alternates.iter().map(spell).collect(),
            is_whole: is_whole || record.alternates.iter().any(|one| is_any(one)),
            doubt: if is_same {
                record.doubt.clone()
            } else {
                Some(Doubt::Genome)
            },
        }
    }

    /// True for a record that shows if an allele without a change has this one. A block does so for
    /// all changes in it. Another record does so for the change of a base when it has another
    /// change of the same base, and for a gap when it has another gap at the same place.
    fn tells(&self, change: &Change, half: u64) -> bool {
        let is_like = |other: &Change| {
            let gap = |form| matches!(form, Form::Insertion | Form::Deletion);
            let (one, two) = (form(other), form(change));
            other == change
                || other.position == change.position && (one == two || gap(one) && gap(two))
        };
        let is_like = |allele: &Spelled| match allele {
            Spelled::Parts(parts) => parts.iter().any(is_like),
            Spelled::Gone | Spelled::Open => false,
        };
        self.is_whole && self.stretch.has(half) || self.alternates.iter().any(is_like)
    }

    /// What a copy with an allele shows of a change at one place of it.
    fn sight(&self, allele: Option<usize>, change: &Change, half: u64) -> Sight {
        let carried = match allele {
            Some(0) => None,
            Some(number) => self.alternates.get(number - 1),
            None if self.tells(change, half) => return Sight::Unknown,
            None => return Sight::Nothing,
        };
        match carried {
            Some(Spelled::Open) if self.stretch.has(half) => Sight::Unknown,
            Some(Spelled::Gone) if self.stretch.has(half) => Sight::Other,
            Some(Spelled::Parts(parts)) if parts.contains(change) => Sight::Has,
            Some(Spelled::Parts(parts)) => {
                let over = parts.iter().find(|other| stretch(other).has(half));
                match over.map(form) {
                    Some(Form::Mixed) => Sight::Unknown,
                    Some(_) => Sight::Other,
                    None if self.tells(change, half) => Sight::Lacks,
                    None => Sight::Nothing,
                }
            }
            _ if self.tells(change, half) => Sight::Lacks,
            _ => Sight::Nothing,
        }
    }

    /// What each copy of the gene shows of a change at one place of it.
    fn sights(&self, change: &Change, half: u64, copies: u8) -> Vec<Sight> {
        let alleles = self.record.alleles.iter();
        let mut sights: Vec<Sight> = alleles.map(|one| self.sight(*one, change, half)).collect();
        if copies == 1 && sights.windows(2).any(|pair| pair[0] != pair[1]) {
            return vec![Sight::Unknown];
        }
        sights.resize(usize::from(copies), Sight::Nothing);
        sights
    }

    /// The reason that the record leaves a copy unknown.
    fn reason(&self, copies: u8) -> Doubt {
        if let Some(doubt) = &self.doubt {
            doubt.clone()
        } else if self.record.alleles.contains(&None) {
            Doubt::NoCall
        } else if copies == 1 && self.record.alleles.len() > 1 {
            Doubt::Mixed
        } else {
            Doubt::Covered
        }
    }
}

fn count(sights: &[Sight], wanted: &[Sight]) -> u8 {
    let found = sights.iter().filter(|sight| wanted.contains(sight));
    found.count() as u8
}

/// What the records show of one of the smallest changes.
fn seen(records: &[&Checked], change: &Change, copies: u8) -> (Seen, Option<Doubt>) {
    let place = stretch(change);
    let good = || records.iter().filter(|one| one.doubt.is_none());
    let mut found: Option<Seen> = None;
    let mut others = 0;
    for one in good() {
        let sights = one.sights(change, place.start, copies);
        others = others.max(count(&sights, &[Sight::Other]));
        let has = count(&sights, &[Sight::Has]);
        if has == 0 {
            continue;
        }
        let mut own = Seen::new(has, copies - count(&sights, &[Sight::Lacks, Sight::Other]));
        if let (Some(set), [_, second], 1, 1) = (
            one.record.set,
            &sights[..],
            own.copies.least,
            own.copies.most,
        ) {
            let is_second = *second == Sight::Has;
            own.phase = Some(Phase { set, is_second });
        }
        // Two records of the same change can differ.
        found = Some(match found {
            Some(known) if known != own => Seen::new(
                known.copies.least.min(own.copies.least),
                known.copies.most.max(own.copies.most),
            ),
            _ => own,
        });
    }
    let seen = if let Some(mut seen) = found {
        // A file can give each alternate allele of a place its own record.
        seen.copies.most = seen.copies.most.min(copies - others).max(seen.copies.least);
        seen
    } else {
        let lacking = |half: u64| {
            let sights = good().map(|one| one.sights(change, half, copies));
            let lacks = sights.map(|sights| count(&sights, &[Sight::Lacks, Sight::Other]));
            lacks.max().unwrap_or_default()
        };
        let lacks = (place.start..place.end).map(lacking).min();
        Seen::new(0, copies - lacks.unwrap_or_default())
    };
    if seen.copies.least == seen.copies.most {
        return (seen, None);
    }
    // A record with a doubt of its own says more than another one.
    let is_about = |one: &Checked| {
        (place.start..place.end).any(|half| {
            let sights = one.sights(change, half, copies);
            let is_silent = sights.iter().all(|sight| *sight == Sight::Nothing);
            if one.doubt.is_some() {
                one.stretch.has(half) || !is_silent
            } else {
                sights.contains(&Sight::Unknown)
            }
        })
    };
    let reason = |is_doubted: bool| {
        let mut own = records
            .iter()
            .filter(|one| one.doubt.is_some() == is_doubted);
        own.find(|one| is_about(one)).map(|one| one.reason(copies))
    };
    let doubt = reason(true).or_else(|| reason(false));
    let doubt = doubt.unwrap_or(Doubt::Unlisted);
    (seen, Some(doubt))
}

/// What a sample shows of two changes that an allele has both, from what it shows of each one.
fn both(one: Seen, two: Seen, copies: u8) -> Seen {
    if let (Some(first), Some(second)) = (one.phase, two.phase)
        && first.set == second.set
    {
        return if first == second {
            one
        } else {
            Seen::new(0, 0)
        };
    }
    let least = (one.copies.least + two.copies.least).saturating_sub(copies);
    Seen::new(least, one.copies.most.min(two.copies.most))
}

/// The copies of a gene, from the number of alleles in the genotypes. A person has one copy of the
/// mitochondrial genes.
fn copies(contig: &str, records: &[Record]) -> u8 {
    if same_contig(contig, "chrM") {
        return 1;
    }
    let called = records
        .iter()
        .filter(|record| record.alleles.iter().any(Option::is_some));
    let most = called.map(|record| record.alleles.len()).max();
    most.map_or(2, |most| u8::try_from(most).unwrap_or(u8::MAX))
}

/// The region with all changes of a gene, with room to move a change to the left.
pub fn region(gene: &Gene) -> Region {
    const ROOM: u64 = 500;
    let start = gene.changes.iter().map(|change| change.position).min();
    let ends = gene.changes.iter();
    let end = ends.map(|change| change.position + change.reference.len() as u64);
    Region::between(
        start.unwrap_or_default().saturating_sub(ROOM),
        end.max().unwrap_or_default() + ROOM,
    )
}

/// What the records show of a gene in a sample. `bases` are the bases of the genome from `start`,
/// over the [`region`] of the gene and over the transcript. The transcript shows which other
/// changes alter the protein. Without one, the answer has no strays.
pub fn shown(
    gene: &Gene,
    records: &[Record],
    transcript: Option<&Feature>,
    (bases, start): (&[u8], u64),
) -> Shown {
    let genome = Reference { bases, start };
    let copies = copies(&gene.contig, records);
    let mut checked: Vec<Checked> = records
        .iter()
        .map(|record| Checked::new(record, &genome))
        .collect();
    // One in four records of a file for another genome has the right base by chance.
    if checked.iter().any(|one| one.doubt == Some(Doubt::Genome)) {
        for one in &mut checked {
            one.doubt = Some(Doubt::Genome);
        }
    }
    let look = |change: &Change| {
        let place = stretch(change);
        // An insertion or a deletion can stand far from the record that has it.
        let is_near = |one: &&Checked| {
            let has = |allele: &Spelled| {
                matches!(allele, Spelled::Parts(parts)
                    if parts.iter().any(|part| stretch(part).meets(place) || part.position == change.position))
            };
            one.stretch.meets(place) || one.alternates.iter().any(has)
        };
        let near: Vec<&Checked> = checked.iter().filter(is_near).collect();
        seen(&near, change, copies)
    };
    let mut known: Vec<Change> = Vec::new();
    let mut all = Vec::new();
    let mut doubts = Vec::new();
    for change in &gene.changes {
        let end = change.position + change.reference.len() as u64;
        let own = Region::between(change.position, end);
        let parts = parts(&genome, own, &change.alternate).unwrap_or_default();
        let found: Vec<(Seen, Option<Doubt>)> = parts.iter().map(look).collect();
        let whole = found.iter().map(|(seen, _)| *seen);
        let whole = whole.reduce(|one, two| both(one, two, copies));
        let whole = whole.unwrap_or_else(|| Seen::new(0, copies));
        let is_open = whole.copies.least < whole.copies.most;
        let doubt = found.into_iter().find_map(|(_, doubt)| doubt);
        doubts.push(is_open.then(|| doubt.unwrap_or(Doubt::Unlisted)));
        all.push(whole);
        known.extend(parts);
    }
    let mut strays: Vec<Stray> = Vec::new();
    let mut unsure: Vec<(String, Doubt)> = Vec::new();
    let altered = transcript.map(|transcript| altered(&checked, &known, transcript, &genome));
    for (change, name) in altered.into_iter().flatten() {
        let (seen, doubt) = look(&change);
        let is_new = strays.iter().all(|stray| stray.name != name)
            && unsure.iter().all(|(other, _)| *other != name);
        if is_new && seen.copies.least > 0 {
            strays.push(Stray { name, seen });
        } else if is_new && let Some(doubt) = doubt {
            unsure.push((name, doubt));
        }
    }
    Shown {
        copies,
        seen: all,
        doubts,
        strays,
        unsure,
    }
}

/// The name of a change that alters the protein. Nothing for another change.
pub(crate) fn altering(
    transcript: &Feature,
    change: &Change,
    genome: &Reference<'_>,
) -> Option<String> {
    let mut bases = |region: Region| {
        let text = genome.text(region.start(), region.end())?;
        Some(text.into_bytes())
    };
    let (reference, alternate) = (change.reference.as_bytes(), change.alternate.as_bytes());
    let effect = effect::effect(
        transcript,
        (change.position, reference, alternate),
        Code::Standard,
        &mut bases,
    )?;
    match effect.protein?.as_str() {
        "p.?" => effect.coding,
        same if same.ends_with('=') => None,
        protein => Some(protein.to_owned()),
    }
}

/// The changes in the records that alter the protein, without the known ones, each with its name.
fn altered(
    records: &[Checked],
    known: &[Change],
    transcript: &Feature,
    genome: &Reference,
) -> Vec<(Change, String)> {
    let name = |position: u64, reference: &str, alternate: &str| {
        let change = Change {
            position,
            reference: reference.to_owned(),
            alternate: alternate.to_owned(),
        };
        altering(transcript, &change, genome)
    };
    let mut found = Vec::new();
    for one in records {
        for (number, allele) in (1..).zip(&one.alternates) {
            let Spelled::Parts(parts) = allele else {
                continue;
            };
            if !one.record.alleles.contains(&Some(number)) {
                continue;
            }
            let other: Vec<&Change> = parts.iter().filter(|part| !known.contains(part)).collect();
            let Some(first) = other.first() else {
                continue;
            };
            // Changes of one allele in one codon make one amino acid.
            if other.len() == parts.len() {
                let (start, text) = (
                    one.record.region.start(),
                    &one.record.alternates[number - 1],
                );
                let name = name(start, &one.record.reference, text);
                found.extend(name.map(|name| ((*first).clone(), name)));
            } else {
                for change in other {
                    let name = name(change.position, &change.reference, &change.alternate);
                    found.extend(name.map(|name| (change.clone(), name)));
                }
            }
        }
    }
    found
}

#[cfg(test)]
mod tests {
    use super::{Doubt, Form, Record, Shown, form, region, shown, stretch};
    use crate::star::{Allele, Change, Definition, Gene, Phase};
    use crate::{Feature, Region, Strand};

    /// The bases of the genome from place 1000. The gene has a repeat of `CA` from place 1010, and
    /// a coding sequence from place 1030, which is `ATG GAA CGT TTT TAA`.
    const BASES: &[u8] = b"GGTTGGTTGTCACACACATTGGTTGGTTGGATGGAACGTTTTTAAGGTTGGTTGG";
    const START: u64 = 1_000;

    fn change(text: &str) -> Change {
        let mut parts = text.split('-');
        let mut next = || parts.next().unwrap();
        Change {
            position: next().parse().unwrap(),
            reference: next().to_owned(),
            alternate: next().to_owned(),
        }
    }

    fn gene(contig: &str, changes: &[&str]) -> Gene {
        Gene {
            symbol: "GENE".to_owned(),
            contig: contig.to_owned(),
            changes: changes.iter().map(|text| change(text)).collect(),
            silent: Vec::new(),
            alleles: vec![Allele {
                name: "*1".to_owned(),
                function: String::new(),
                definition: Definition::Changes {
                    has: Vec::new(),
                    may: Vec::new(),
                },
            }],
        }
    }

    /// A record from a text such as `1005 G A,T 0/1`. The place can have an end, as `1005:1020`, and
    /// the text can have a phase set at its end. The places count from 0.
    fn record(text: &str) -> Record {
        let mut parts = text.split(' ');
        let mut next = || parts.next().unwrap();
        let (place, reference, alternates, genotype) = (next(), next(), next(), next());
        let (start, end) = place.split_once(':').unwrap_or((place, ""));
        let start: u64 = start.parse().unwrap();
        let end = end.parse().unwrap_or(start + reference.len() as u64);
        let set = parts.next().map_or(0, |set| set.parse().unwrap());
        let alternates = alternates.split(',').filter(|alternate| *alternate != ".");
        let alternates = alternates.map(str::to_owned).collect();
        Record {
            alleles: genotype
                .split(['/', '|'])
                .map(|allele| allele.parse().ok())
                .collect(),
            set: genotype.contains('|').then_some(set),
            ..Record::new(Region::between(start, end), reference, alternates)
        }
    }

    fn records(texts: &[&str]) -> Vec<Record> {
        texts.iter().map(|text| record(text)).collect()
    }

    fn show(gene: &Gene, records: &[Record]) -> Shown {
        shown(gene, records, None, (BASES, START))
    }

    /// The least and the most copies of a change of a gene with two copies.
    fn copies(own: &str, texts: &[&str]) -> (u8, u8) {
        let shown = show(&gene("chr1", &[own]), &records(texts));
        assert_eq!(shown.copies, 2);
        let copies = shown.seen[0].copies;
        assert_eq!(shown.doubts[0].is_some(), copies.least < copies.most);
        (copies.least, copies.most)
    }

    fn doubt(own: &str, texts: &[&str]) -> Option<Doubt> {
        show(&gene("chr1", &[own]), &records(texts)).doubts[0].clone()
    }

    #[test]
    fn changes_have_a_form_and_a_place() {
        for (text, wanted, start, end) in [
            ("5-A-C", Form::Base, 10, 11),
            ("5-A-AC", Form::Insertion, 11, 12),
            ("5-ACG-A", Form::Deletion, 12, 15),
            ("5-A-CC", Form::Mixed, 10, 12),
            ("5-ACG-T", Form::Mixed, 10, 16),
            ("5-AC-GT", Form::Mixed, 10, 14),
        ] {
            let change = change(text);
            assert_eq!(form(&change), wanted, "{text}");
            let place = stretch(&change);
            assert_eq!((place.start, place.end), (start, end), "{text}");
        }
        for (one, two, wanted) in [
            ("5-A-C", "5-A-G", true),
            ("5-A-C", "6-A-C", false),
            ("5-A-C", "5-A-AC", false),
            ("5-ACG-A", "7-G-C", true),
            ("5-ACG-A", "5-A-C", false),
            ("5-ACG-A", "8-T-C", false),
            ("5-ACG-T", "7-G-GT", true),
            ("5-ACG-T", "8-T-C", false),
        ] {
            let [first, second] = [one, two].map(|text| stretch(&change(text)));
            assert_eq!(first.meets(second), wanted, "{one} {two}");
            assert_eq!(second.meets(first), wanted, "{two} {one}");
        }
    }

    #[test]
    fn a_genotype_gives_the_copies_of_a_change() {
        for (genotype, expected) in [
            ("0/0", (0, 0)),
            ("0/1", (1, 1)),
            ("1/0", (1, 1)),
            ("1/1", (2, 2)),
            ("1/2", (1, 1)),
            ("2/2", (0, 0)),
            ("./1", (1, 2)),
            ("./0", (0, 1)),
            ("./2", (0, 1)),
            ("./.", (0, 2)),
        ] {
            let text = format!("1002 T C,G {genotype}");
            assert_eq!(copies("1002-T-C", &[&text]), expected, "{genotype}");
        }
    }

    /// A usual VCF file lists only the variants.
    #[test]
    fn a_place_without_a_record_is_unknown() {
        assert_eq!(copies("1002-T-C", &[]), (0, 2));
        assert_eq!(doubt("1002-T-C", &[]), Some(Doubt::Unlisted));
        let near = ["1001 G A 0/1", "1003 T A 1/1", "1002 TT T 0/0"];
        assert_eq!(copies("1002-T-C", &near), (0, 2));
        assert_eq!(doubt("1002-T-C", &near), Some(Doubt::Unlisted));
        // The record has no genotype, but it is not about the base.
        assert_eq!(doubt("1002-T-C", &["1002 TT T ./."]), Some(Doubt::Unlisted));
        // A deletion takes the base away, so its copy lacks the change.
        assert_eq!(copies("1002-T-C", &["1001 GTT G 0/1"]), (0, 1));
        assert_eq!(copies("1002-T-C", &["1001 GTT G 1/1"]), (0, 0));
        assert_eq!(copies("1001-G-C", &["1001 GTT G 1/1"]), (0, 2));
    }

    /// A gVCF file has blocks of places that are like the genome.
    #[test]
    fn a_block_shows_the_genome() {
        let block = "1000:1020 G <*> 0/0";
        for own in ["1002-T-C", "1009-T-TCA", "1009-TCA-T", "1019-T-A"] {
            assert_eq!(copies(own, &[block]), (0, 0), "{own}");
            assert_eq!(copies(own, &["1000:1020 G . 0/0"]), (0, 0), "{own}");
            assert_eq!(copies(own, &["1000:1020 G <NON_REF> 0/."]), (0, 1), "{own}");
            assert_eq!(copies(own, &["1000:1020 G A 0/0"]), (0, 2), "{own}");
        }
        assert_eq!(copies("1020-G-A", &[block]), (0, 2));
        assert_eq!(copies("1019-TGG-T", &[block]), (0, 2));
        // More than one block can cover a deletion.
        let own = "1009-TCA-T";
        let two = ["1000:1011 G <*> 0/0", "1011:1020 A <*> 0/0"];
        assert_eq!(copies(own, &two), (0, 0));
        assert_eq!(copies(own, &two[..1]), (0, 2));
        assert_eq!(copies(own, &["1000:1010 G <*> 0/0", two[1]]), (0, 2));
        // A variant in between has the other allele of the block.
        let split = [
            "1000:1010 G <*> 0/0",
            "1010 C G,<*> 0/1",
            "1011:1020 A <*> 0/0",
        ];
        assert_eq!(copies(own, &split), (0, 0));
        assert_eq!(copies("1010-C-G", &split), (1, 1));
        assert_eq!(copies("1010-C-A", &split), (0, 0));
    }

    /// Callers put a gap at another place of a repeat, or write more bases around it.
    #[test]
    fn a_gap_has_more_than_one_name() {
        for text in [
            "1009 T TCA 0/1",
            "1011 A ACA 0/1",
            "1017 A ACA 0/1",
            "1009 TCA TCACA 0/1",
            "1009 TCACACACAT TCACACACACAT 0/1",
            "1009 tca T,tcaca 0/2",
        ] {
            assert_eq!(copies("1009-T-TCA", &[text]), (1, 1), "{text}");
            assert_eq!(copies("1009-TCA-T", &[text]), (0, 0), "{text}");
            // The table of a person can have the gap at the right end.
            assert_eq!(copies("1017-A-ACA", &[text]), (1, 1), "{text}");
        }
        assert_eq!(copies("1009-T-TCA", &["1009 T A 0/1"]), (0, 2));
        assert_eq!(copies("1009-T-A", &["1009 T TCA 1/1"]), (0, 2));
    }

    #[test]
    fn a_record_can_have_more_than_one_change() {
        let text = ["1001 GTT ATC 0|1 7"];
        assert_eq!(copies("1001-G-A", &text), (1, 1));
        assert_eq!(copies("1003-T-C", &text), (1, 1));
        assert_eq!(copies("1002-T-C", &text), (0, 2));
        // The table can have the change as a whole.
        let whole = "1001-GTT-ATC";
        assert_eq!(copies(whole, &text), (1, 1));
        assert_eq!(copies(whole, &["1001 G A 1/1", "1003 T C 1/1"]), (2, 2));
        assert_eq!(copies(whole, &["1001 G A 1/1", "1003 T C 0/1"]), (1, 1));
        assert_eq!(copies(whole, &["1001 G A 0/1", "1003 T C 0/1"]), (0, 1));
        assert_eq!(copies(whole, &["1001 G A 0|1", "1003 T C 0|1"]), (1, 1));
        assert_eq!(copies(whole, &["1001 G A 0|1", "1003 T C 1|0"]), (0, 0));
        assert_eq!(copies(whole, &["1001 G A 0|1 5", "1003 T C 1|0 6"]), (0, 1));
        assert_eq!(copies(whole, &["1001 G A 0/0"]), (0, 0));
        // Nobody knows which bases another variant leaves.
        let mixed = ["1001 GTT CA 0/1"];
        assert_eq!(copies("1002-T-A", &mixed), (0, 2));
        assert_eq!(doubt("1002-T-A", &mixed), Some(Doubt::Covered));
        assert_eq!(copies("1001-GTT-CA", &mixed), (1, 1));
        assert_eq!(copies("1002-T-A", &["1001 GTT CA,<*> 0/1"]), (0, 1));
    }

    /// Some programs give each alternate allele a record of its own.
    #[test]
    fn two_records_can_share_a_place() {
        for (first, second) in [("0/1", "1/0"), ("./1", "1/."), ("./1", "0/1")] {
            let texts = [format!("1002 T C {first}"), format!("1002 T G {second}")];
            let texts = [texts[0].as_str(), texts[1].as_str()];
            assert_eq!(copies("1002-T-C", &texts), (1, 1), "{first} {second}");
            assert_eq!(copies("1002-T-G", &texts), (1, 1), "{first} {second}");
        }
        // Two records of one change can differ.
        let texts = ["1002 T C 0/1", "1002 T C 1/1"];
        assert_eq!(copies("1002-T-C", &texts), (1, 2));
        assert_eq!(
            copies("1002-T-C", &["1002 T C 1/1", "1002 T C 1/1"]),
            (2, 2)
        );
    }

    #[test]
    fn some_alleles_have_no_bases() {
        // The star is a base that a deletion in another record takes away.
        assert_eq!(copies("1002-T-C", &["1002 T C,* 1/2"]), (1, 1));
        assert_eq!(copies("1002-T-C", &["1002 T C,* 2/2"]), (0, 0));
        for alternate in ["<DEL>", "<CNV>", "N", "T[chr2:5["] {
            let record = |genotype| format!("1000:1020 G {alternate} {genotype}");
            assert_eq!(copies("1002-T-C", &[&record("0/1")]), (0, 2));
            assert_eq!(doubt("1002-T-C", &[&record("0/1")]), Some(Doubt::Covered));
            assert_eq!(doubt("1002-T-C", &[&record("0/0")]), Some(Doubt::Unlisted));
            assert_eq!(doubt("1030-G-C", &[&record("0/1")]), Some(Doubt::Unlisted));
        }
        // Another record of the place says that one copy has no base there.
        assert_eq!(
            copies("1002-T-C", &["1002 T C ./1", "1002 T G ./1"]),
            (1, 1)
        );
        assert_eq!(
            copies("1002-T-C", &["1002 T C ./1", "1002 T G,* ./2"]),
            (1, 1)
        );
        // The gap of the first allele is at 1009 too, and the other allele starts after it.
        for alternate in ["<DEL>", "*"] {
            let text = format!("1011 A ACA,{alternate} 0/2");
            assert_eq!(copies("1009-T-TCA", &[&text]), (0, 0), "{alternate}");
            let two = ["1009 T TCA ./1", text.as_str()];
            assert_eq!(copies("1009-T-TCA", &two), (1, 2), "{alternate}");
        }
        // A copy with another base that the caller did not name.
        assert_eq!(copies("1002-T-C", &["1002 T C,<*> 0/2"]), (0, 1));
    }

    #[test]
    fn a_phase_gives_the_haplotype() {
        let phase =
            |texts: &[&str]| show(&gene("chr1", &["1002-T-C"]), &records(texts)).seen[0].phase;
        let on = |set, is_second| Some(Phase { set, is_second });
        assert_eq!(phase(&["1002 T C 0|1 7"]), on(7, true));
        assert_eq!(phase(&["1002 T C 1|0 7"]), on(7, false));
        assert_eq!(phase(&["1002 T G,C 1|2"]), on(0, true));
        assert_eq!(phase(&["1002 T C 0/1"]), None);
        assert_eq!(phase(&["1002 T C 1|1"]), None);
        assert_eq!(phase(&["1002 T C .|1"]), None);
        assert_eq!(phase(&["1002 T C 0|1", "1002 T C 1|0"]), None);
        assert_eq!(phase(&["1002 T C 0|1", "1002 T C 0|1"]), on(0, true));
    }

    #[test]
    fn a_genotype_can_have_a_doubt() {
        let own = gene("chr1", &["1002-T-C", "1009-T-TCA"]);
        let doubted = |text: &str, doubt: Doubt| Record {
            doubt: Some(doubt),
            ..record(text)
        };
        let low = || doubted("1002 T C 0/1", Doubt::Quality(3.0));
        let shown = show(&own, &[low()]);
        assert_eq!(
            (shown.seen[0].copies.least, shown.seen[0].copies.most),
            (0, 2)
        );
        assert_eq!(
            shown.doubts,
            [Some(Doubt::Quality(3.0)), Some(Doubt::Unlisted)]
        );
        // Another record can have the answer, or a reason that says less.
        let shown = show(&own, &[low(), record("1002 T C 0/1")]);
        assert_eq!(shown.doubts[0], None);
        let shown = show(&own, &[record("1002 T C ./."), low()]);
        assert_eq!(shown.doubts[0], Some(Doubt::Quality(3.0)));
        assert_eq!(doubt("1002-T-C", &["1002 T C ./."]), Some(Doubt::NoCall));
        assert_eq!(doubt("1002-T-C", &["1002 T C ./1"]), Some(Doubt::NoCall));
        let block = doubted("1000:1020 G <*> 0/0", Doubt::NoReads);
        assert_eq!(
            show(&own, &[block]).doubts,
            [Some(Doubt::NoReads), Some(Doubt::NoReads)]
        );
        let far = doubted("1011 A ACA 0/1", Doubt::Filter("LowQual".to_owned()));
        assert_eq!(
            show(&own, &[far]).doubts[1],
            Some(Doubt::Filter("LowQual".to_owned()))
        );
    }

    /// Such a file belongs to another genome.
    #[test]
    fn a_record_with_other_bases_does_not_count() {
        assert_eq!(copies("1002-T-C", &["1002 G C 1/1"]), (0, 2));
        assert_eq!(doubt("1002-T-C", &["1002 G C 1/1"]), Some(Doubt::Genome));
        assert_eq!(copies("1002-T-C", &["1002 t c 1/1"]), (2, 2));
        // The other records of the file belong to the other genome too.
        let texts = ["1002 T C 1/1", "1040 A G 0/1"];
        assert_eq!(copies("1002-T-C", &texts), (0, 2));
        assert_eq!(doubt("1002-T-C", &texts), Some(Doubt::Genome));
        assert_eq!(doubt("1005-G-C", &texts), Some(Doubt::Unlisted));
        // Some files write N for a base that has a code for more than one base.
        for text in ["1040 N G 0/1", "1040 NT N 0/1"] {
            assert_eq!(copies("1002-T-C", &["1002 T C 1/1", text]), (2, 2));
        }
        assert!(!super::is_same("AC", "A") && super::is_same("aR", "AC"));
        // The bases of a block that starts far away are not there.
        assert_eq!(copies("1002-T-C", &["5:2000 A <*> 0/0"]), (0, 0));
    }

    #[test]
    fn the_genotypes_tell_the_copies_of_the_gene() {
        let shown = |contig, texts: &[&str]| {
            let shown = show(&gene(contig, &["1002-T-C"]), &records(texts));
            let seen = shown.seen[0].copies;
            (shown.copies, seen.least, seen.most, shown.doubts[0].clone())
        };
        assert_eq!(shown("chrX", &["1002 T C 1"]), (1, 1, 1, None));
        assert_eq!(shown("chrX", &["1002 T C 0"]), (1, 0, 0, None));
        assert_eq!(
            shown("chrX", &["1002 T C 1", "1005 G A ./."]),
            (1, 1, 1, None)
        );
        assert_eq!(
            shown("chrX", &["1000:1020 G <DEL> 1"]),
            (1, 0, 1, Some(Doubt::Covered))
        );
        let unlisted = Some(Doubt::Unlisted);
        assert_eq!(
            shown("chrX", &["1002 T C 1", "1005 G A 0/1"]),
            (2, 1, 2, unlisted.clone())
        );
        assert_eq!(
            shown("chrX", &["1002 T C 0", "1005 G A 0/1"]),
            (2, 0, 1, unlisted.clone())
        );
        assert_eq!(
            shown("chr1", &["1002 T C ."]),
            (2, 0, 2, Some(Doubt::NoCall))
        );
        assert_eq!(shown("chr1", &["1002 T C 0/1/1"]), (3, 2, 2, None));
        // Many callers write two alleles for the mitochondrial genome too.
        for contig in ["chrM", "MT"] {
            assert_eq!(shown(contig, &["1002 T C 1/1"]), (1, 1, 1, None));
            assert_eq!(shown(contig, &["1002 T C 0/0"]), (1, 0, 0, None));
            assert_eq!(
                shown(contig, &["1002 T C 0/1"]),
                (1, 0, 1, Some(Doubt::Mixed))
            );
            assert_eq!(shown(contig, &[]), (1, 0, 1, unlisted.clone()));
        }
    }

    #[test]
    fn the_region_has_room_around_the_changes() {
        let own = gene("chr1", &["1009-TCA-T", "1002-T-C"]);
        assert_eq!(region(&own), Region::between(502, 1_512));
        assert_eq!(region(&gene("chr1", &["3-T-C"])), Region::between(0, 504));
    }

    /// The names of the changes of the protein, with their copies.
    fn strays(gene: &Gene, texts: &[&str]) -> Vec<(String, u8)> {
        let transcript = Feature::new("T", Region::between(1_025, 1_050), Strand::Forward)
            .with_coding(Some(Region::between(1_030, 1_045)));
        let shown = shown(gene, &records(texts), Some(&transcript), (BASES, START));
        let strays = shown.sample().strays.iter();
        strays
            .map(|stray| (stray.name.clone(), stray.seen.copies.least))
            .collect()
    }

    #[test]
    fn a_change_of_the_protein_without_an_allele_is_a_stray() {
        let own = gene("chr1", &["1036-C-A"]);
        let one = |name: &str, copies| vec![(name.to_owned(), copies)];
        assert_eq!(strays(&own, &["1037 G A 0/1"]), one("p.Arg3His", 1));
        assert_eq!(strays(&own, &["1037 G A 1/1"]), one("p.Arg3His", 2));
        // The gene has an allele with the change, or the protein stays the same.
        for text in [
            "1036 C A 1/1",
            "1038 T C 1/1",
            "1048 T A 1/1",
            "1037 G A 0/0",
            "1037 G A ./.",
        ] {
            assert_eq!(strays(&own, &[text]), [], "{text}");
        }
        // Two changes of one codon make one amino acid.
        assert_eq!(strays(&own, &["1033 GA CC 0/1"]), one("p.Glu2Pro", 1));
        assert_eq!(strays(&own, &["1036 CG AA 0/1"]), one("p.Arg3His", 1));
        assert_eq!(strays(&own, &["1037 G A 0/1", "1037 G A 0/1"]).len(), 1);
        let two = strays(&own, &["1037 G A,C 1/2"]);
        assert_eq!(
            two,
            [("p.Arg3His".to_owned(), 1), ("p.Arg3Pro".to_owned(), 1)]
        );
        assert_eq!(show(&own, &records(&["1037 G A 0/1"])).strays, []);
    }

    /// The evidence also has the changes of the protein that do not count, with the reason.
    #[test]
    fn a_weak_change_of_the_protein_is_unsure() {
        let own = gene("chr1", &["1036-C-A"]);
        let transcript = Feature::new("T", Region::between(1_025, 1_050), Strand::Forward)
            .with_coding(Some(Region::between(1_030, 1_045)));
        let of = |texts: &[&str], weak: usize| {
            let mut records = records(texts);
            for record in &mut records[..weak] {
                record.doubt = Some(Doubt::Share(3, 30));
            }
            let shown = shown(&own, &records, Some(&transcript), (BASES, START));
            let sure: Vec<String> = shown.strays.into_iter().map(|stray| stray.name).collect();
            (sure, shown.unsure)
        };
        let name = || "p.Arg3His".to_owned();
        let weak = vec![(name(), Doubt::Share(3, 30))];
        assert_eq!(of(&["1037 G A 0/1"], 0), (vec![name()], Vec::new()));
        assert_eq!(of(&["1037 G A 0/1"], 1), (Vec::new(), weak.clone()));
        // Each change comes once, and a good record is enough.
        let twice = ["1037 G A 0/1", "1037 G A 0/1"];
        assert_eq!(of(&twice, 2), (Vec::new(), weak));
        assert_eq!(of(&twice, 1), (vec![name()], Vec::new()));
        assert_eq!(of(&["1036 C A 0/1"], 1), (Vec::new(), Vec::new()));
    }

    /// A change of a splice site has no protein name, so it keeps the name in the transcript.
    #[test]
    fn a_change_of_a_splice_site_is_a_stray() {
        let blocks = vec![Region::between(1_005, 1_010), Region::between(1_029, 1_045)];
        let transcript = Feature::new("T", Region::between(1_005, 1_045), Strand::Forward)
            .with_blocks(blocks)
            .with_coding(Some(Region::between(1_005, 1_045)));
        let records = records(&["1010 C T 0/1", "1014 C T 0/1"]);
        let shown = shown(
            &gene("chr1", &["1002-T-C"]),
            &records,
            Some(&transcript),
            (BASES, START),
        );
        let names: Vec<&str> = shown
            .strays
            .iter()
            .map(|stray| stray.name.as_str())
            .collect();
        assert_eq!(names, ["c.5+1C>T"]);
    }
}
