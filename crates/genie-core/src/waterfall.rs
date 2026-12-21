//! The reads that span a tandem repeat as rows of copies. Copies with the same bases have the same
//! form, so that a row shows where the repeat has other copies than its motif.

use std::cmp::Reverse;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::ops::Range;

use crate::consensus::{LEAST_READS, of_sequences};
use crate::repeat::{Kind, Part, count, parts, places};

/// The most forms, one for each letter from A to P.
pub const MOST_FORMS: usize = 16;
/// The longest form that has a distance to other bases. When the forms are longer, a copy without
/// a form is like the first one.
const LONGEST: usize = 128;

/// The form of a copy. When `same` is false, the copy differs from all forms, and the form is the
/// nearest one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Look {
    pub form: usize,
    pub same: bool,
}

/// The letter of a form, which is A for the first one.
pub fn letter(form: usize) -> char {
    u8::try_from(form)
        .ok()
        .filter(|&form| usize::from(form) < MOST_FORMS)
        .map_or('?', |form| char::from(b'A' + form))
}

/// The bases of a repeat in upper case, with their parts. Each copy, and each part of a copy at an
/// end, has a look.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Strip {
    pub copies: u32,
    pub bases: Vec<u8>,
    pub parts: Vec<Part>,
    pub looks: Vec<Option<Look>>,
}

impl Strip {
    fn new(bases: &[u8], motif: &[u8]) -> Self {
        let bases = bases.to_ascii_uppercase();
        let parts = parts(&bases, motif);
        Self {
            copies: count(&parts, motif.len()),
            looks: vec![None; parts.len()],
            bases,
            parts,
        }
    }

    /// The bases of a part.
    pub fn part(&self, at: usize) -> &[u8] {
        let part = self.parts[at];
        &self.bases[part.start..part.end]
    }

    /// The place of the last copy or part of a copy.
    fn last(&self) -> u32 {
        let mut parts = self.parts.iter().rev();
        parts
            .find(|part| part.kind != Kind::Other)
            .map_or(0, |part| part.place)
    }

    /// The runs of equal copies with their numbers, as `[CAG]19 [CAA]1 [CAG]1`. Bases that are no
    /// whole copy have no brackets.
    pub fn structure(&self) -> String {
        let mut text = String::new();
        let mut at = 0;
        while at < self.parts.len() {
            let bases = self.part(at);
            let copy = |at: usize| matches!(self.parts[at].kind, Kind::Copy(_));
            let mut run = 1;
            while copy(at)
                && at + run < self.parts.len()
                && copy(at + run)
                && self.part(at + run) == bases
            {
                run += 1;
            }
            let bases = String::from_utf8_lossy(bases);
            let space = if text.is_empty() { "" } else { " " };
            let _ = if copy(at) {
                write!(text, "{space}[{bases}]{run}")
            } else {
                write!(text, "{space}{bases}")
            };
            at += run;
        }
        text
    }

    /// The letter of the form of each part. A copy that differs from its form and a part of a copy
    /// have a small letter, and other bases have a dash.
    pub fn letters(&self) -> String {
        self.looks
            .iter()
            .zip(&self.parts)
            .map(|(look, part)| match look {
                Some(look) if look.same && matches!(part.kind, Kind::Copy(_)) => letter(look.form),
                Some(look) => letter(look.form).to_ascii_lowercase(),
                None => '-',
            })
            .collect()
    }
}

/// The strip of a read, with the place of the read in the list of the reads and its allele.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Row {
    pub read: usize,
    pub allele: usize,
    pub strip: Strip,
}

/// The rows of a repeat, by allele and then by copies, with the strip of the reference and the
/// forms of the copies.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Waterfall {
    pub motif: Vec<u8>,
    pub forms: Vec<Vec<u8>>,
    pub reference: Option<Strip>,
    /// The consensus of the reads of each allele with `LEAST_READS` reads or more, after the
    /// number of the allele.
    pub alleles: Vec<(usize, Strip)>,
    pub rows: Vec<Row>,
}

impl Waterfall {
    /// The rows of reads. Each read has a place in the list of the reads, an allele, and the bases
    /// that it has in the repeat.
    pub fn new<'a>(
        motif: &[u8],
        reference: Option<&[u8]>,
        reads: impl IntoIterator<Item = (usize, usize, &'a [u8])>,
    ) -> Self {
        let motif = motif.to_ascii_uppercase();
        let mut reference = reference.map(|bases| Strip::new(bases, &motif));
        let mut rows: Vec<Row> = reads
            .into_iter()
            .map(|(read, allele, bases)| Row {
                read,
                allele,
                strip: Strip::new(bases, &motif),
            })
            .collect();
        rows.sort_by(|a, b| {
            let order = |row: &Row| (row.allele, row.strip.copies, row.strip.bases.len());
            order(a)
                .cmp(&order(b))
                .then_with(|| a.strip.bases.cmp(&b.strip.bases))
                .then(a.read.cmp(&b.read))
        });
        let mut alleles: Vec<(usize, Strip)> = rows
            .chunk_by(|a, b| a.allele == b.allele)
            .filter(|rows| rows.len() >= LEAST_READS as usize)
            .map(|rows| {
                (
                    rows[0].allele,
                    Strip::new(&consensus(rows, motif.len()), &motif),
                )
            })
            .collect();
        let forms = forms(&motif, reference.as_ref(), &rows);
        let mut near = Near {
            forms: &forms,
            patterns: forms.iter().map(|form| Pattern::new(form)).collect(),
            known: HashMap::new(),
        };
        for strip in reference
            .iter_mut()
            .chain(alleles.iter_mut().map(|(_, strip)| strip))
            .chain(rows.iter_mut().map(|row| &mut row.strip))
        {
            strip.looks = near.looks(strip);
        }
        Self {
            motif,
            forms,
            reference,
            alleles,
            rows,
        }
    }

    /// The consensus of the reads of an allele.
    pub fn consensus(&self, allele: usize) -> Option<&Strip> {
        let mut alleles = self.alleles.iter();
        alleles
            .find(|(own, _)| *own == allele)
            .map(|(_, strip)| strip)
    }

    /// The most bases of a strip.
    pub fn longest(&self) -> usize {
        self.reference
            .iter()
            .chain(self.alleles.iter().map(|(_, strip)| strip))
            .chain(self.rows.iter().map(|row| &row.strip))
            .map(|strip| strip.bases.len())
            .max()
            .unwrap_or(0)
    }
}

/// The consensus of the reads of an allele for a motif of `size` bases. It has the middle number of
/// places. At each place it has the consensus of the bases that the reads have there. The places of
/// its first half count from the start of the repeat, and the others from the end. So reads with
/// more or fewer copies still have the other copies near an end of the repeat at one place.
fn consensus(rows: &[Row], size: usize) -> Vec<u8> {
    let own: Vec<(&[u8], Vec<Range<usize>>)> = rows
        .iter()
        .map(|row| (&row.strip.bases[..], places(&row.strip.parts, size)))
        .collect();
    let mut counts: Vec<usize> = own.iter().map(|(_, places)| places.len()).collect();
    counts.sort_unstable();
    let count = counts[(counts.len() - 1) / 2];
    (0..count)
        .flat_map(|place| {
            let reads: Vec<&[u8]> = own
                .iter()
                .filter_map(|(bases, places)| {
                    let at = if 2 * place < count {
                        place
                    } else {
                        (places.len() + place).checked_sub(count)?
                    };
                    places.get(at).map(|range| &bases[range.clone()])
                })
                .collect();
            of_sequences(&reads)
        })
        .collect()
}

/// The forms of the copies in rows and in the reference. The copies of the reference are forms. The
/// other forms are bases that 2 reads or more, and half of the reads of their allele or more, have
/// at one place. A place counts from the start or from the end of the repeat. So an error of a
/// single read is no form. The motif is the first form when a copy has its bases. Then the forms of
/// the reference follow in their order, and then the form of the most copies.
fn forms(motif: &[u8], reference: Option<&Strip>, rows: &[Row]) -> Vec<Vec<u8>> {
    let mut reads: HashMap<usize, usize> = HashMap::new();
    let mut copies: HashMap<&[u8], usize> = HashMap::new();
    let mut places: HashMap<(usize, bool, u32, &[u8]), usize> = HashMap::new();
    let whole = |strip: &Strip| -> Vec<usize> {
        (0..strip.parts.len())
            .filter(|&at| matches!(strip.parts[at].kind, Kind::Copy(_)))
            .collect()
    };
    for row in rows {
        *reads.entry(row.allele).or_default() += 1;
        let last = row.strip.last();
        for at in whole(&row.strip) {
            let (bases, place) = (row.strip.part(at), row.strip.parts[at].place);
            *copies.entry(bases).or_default() += 1;
            for (from_end, place) in [(false, place), (true, last - place)] {
                *places
                    .entry((row.allele, from_end, place, bases))
                    .or_default() += 1;
            }
        }
    }
    let known: Vec<&[u8]> = reference.map_or_else(Vec::new, |strip| {
        whole(strip).into_iter().map(|at| strip.part(at)).collect()
    });
    let mut found: Vec<&[u8]> = places
        .iter()
        .filter(|((allele, ..), count)| **count >= 2.max(reads[allele].div_ceil(2)))
        .map(|((.., bases), _)| *bases)
        .chain(known.iter().copied())
        .chain(copies.contains_key(motif).then_some(motif))
        .collect();
    let most = |bases: &[u8]| Reverse(copies.get(bases).copied().unwrap_or(0));
    found.sort_unstable_by_key(|&bases| (bases != motif, most(bases), bases));
    found.dedup();
    found.truncate(MOST_FORMS);
    found.sort_by_key(|&bases| {
        let first = known.iter().position(|&own| own == bases);
        (bases != motif, first.unwrap_or(usize::MAX), most(bases))
    });
    if found.is_empty() {
        found.push(motif);
    }
    found.into_iter().map(<[u8]>::to_vec).collect()
}

/// The forms, with the looks of the copies that already have one.
struct Near<'a> {
    forms: &'a [Vec<u8>],
    patterns: Vec<Pattern>,
    known: HashMap<Vec<u8>, Look>,
}

impl Near<'_> {
    fn looks(&mut self, strip: &Strip) -> Vec<Option<Look>> {
        (0..strip.parts.len())
            .map(|at| match strip.parts[at].kind {
                Kind::Copy(_) => Some(self.copy(strip.part(at))),
                Kind::Piece(_) => Some(self.piece(strip.part(at), at == 0)),
                Kind::Other => None,
            })
            .collect()
    }

    fn copy(&mut self, bases: &[u8]) -> Look {
        if let Some(&look) = self.known.get(bases) {
            return look;
        }
        let same = self.forms.iter().position(|form| form == bases);
        let form = same.unwrap_or_else(|| {
            (0..self.patterns.len())
                .min_by_key(|&at| self.patterns[at].distance(bases))
                .unwrap_or(0)
        });
        let look = Look {
            form,
            same: same.is_some(),
        };
        self.known.insert(bases.to_vec(), look);
        look
    }

    /// The look of a part of a copy. At the start of a repeat it has the last bases of a form, and
    /// at the end of a repeat the first bases.
    fn piece(&self, bases: &[u8], start: bool) -> Look {
        let same = self.forms.iter().position(|form| {
            if start {
                form.ends_with(bases)
            } else {
                form.starts_with(bases)
            }
        });
        Look {
            form: same.unwrap_or(0),
            same: same.is_some(),
        }
    }
}

/// A form for the search of the nearest one. Each base has the bits of its places in the form.
struct Pattern {
    size: usize,
    places: Vec<u128>,
}

impl Pattern {
    fn new(form: &[u8]) -> Self {
        let mut places = vec![0; 256];
        for (at, &base) in form.iter().enumerate().take(LONGEST) {
            places[usize::from(base)] |= 1 << at;
        }
        Self {
            size: form.len(),
            places,
        }
    }

    /// The fewest bases to change, to add or to remove so that the form has these bases. The bits
    /// of a number hold a column of the table of the costs, as in the algorithm of Myers. A form of
    /// more than `LONGEST` bases has no distance.
    fn distance(&self, bases: &[u8]) -> Option<usize> {
        if self.size == 0 || self.size > LONGEST {
            return None;
        }
        let last = 1_u128 << (self.size - 1);
        let mut cost = self.size;
        // The rows of the column whose cost is one more, or one less, than the row before.
        let (mut more, mut less) = (u128::MAX, 0_u128);
        for &base in bases {
            let same = self.places[usize::from(base)];
            let down = same | less;
            let across = ((same & more).wrapping_add(more) ^ more) | same;
            let grows = less | !(across | more);
            let falls = more & across;
            if grows & last != 0 {
                cost += 1;
            } else if falls & last != 0 {
                cost -= 1;
            }
            let grows = (grows << 1) + 1;
            more = falls << 1 | !(down | grows);
            less = grows & down;
        }
        Some(cost)
    }
}

#[cfg(test)]
mod tests {
    use super::{LONGEST, MOST_FORMS, Pattern, Waterfall, letter};

    fn view(motif: &str, reads: &[(usize, &str)]) -> Waterfall {
        let rows = reads
            .iter()
            .enumerate()
            .map(|(at, (allele, bases))| (at, *allele, bases.as_bytes()));
        Waterfall::new(motif.as_bytes(), None, rows)
    }

    /// The form of each part of a row, and whether the part has the bases of the form.
    fn looks(view: &Waterfall, row: usize) -> Vec<Option<(usize, bool)>> {
        let looks = view.rows[row].strip.looks.iter();
        looks
            .map(|look| look.map(|look| (look.form, look.same)))
            .collect()
    }

    fn forms(view: &Waterfall) -> Vec<&str> {
        view.forms
            .iter()
            .map(|form| std::str::from_utf8(form).unwrap())
            .collect()
    }

    /// The copy CAA is the last but one of each read, so it is a form, although the reads have
    /// different numbers of copies. The copy TAG of one read is an error and no form.
    #[test]
    fn copies_at_one_place_in_most_reads_are_a_form() {
        let found = view(
            "cag",
            &[
                (0, "CAGCAGCAGCAACAG"),
                (0, "CAGCAGCAGCAGCAACAG"),
                (0, "CAGTAGCAGCAGCAGCAACAG"),
                (1, "CAGCAGCCGCAGCAGCAGCAGCAGCAACAG"),
                (1, "CAGCAGCCGCAGCAGCAGCAGCAGCAGCAACAG"),
            ],
        );
        assert_eq!(forms(&found), ["CAG", "CAA", "CCG"]);
        let copies: Vec<u32> = found.rows.iter().map(|row| row.strip.copies).collect();
        assert_eq!(copies, [5, 6, 7, 10, 11]);
        assert_eq!(
            looks(&found, 0),
            [
                Some((0, true)),
                Some((0, true)),
                Some((0, true)),
                Some((1, true)),
                Some((0, true))
            ]
        );
        assert_eq!(
            looks(&found, 2)[..3],
            [Some((0, true)), Some((0, false)), Some((0, true))]
        );
        assert_eq!(looks(&found, 3)[2], Some((2, true)));
        assert_eq!(found.longest(), 33);
    }

    /// Each copy of the reference is a form, so that a read shows when it lost one.
    #[test]
    fn the_copies_of_the_reference_are_forms() {
        let reads = [(0, 0, &b"cggcggcggcggcgg"[..])];
        let found = Waterfall::new(b"CGG", Some(b"cggcggaggcggcggcgg"), reads);
        assert_eq!(forms(&found), ["CGG", "AGG"]);
        let reference = found.reference.as_ref().unwrap();
        assert_eq!(reference.copies, 6);
        assert_eq!(reference.letters(), "AABAAA");
        assert_eq!(looks(&found, 0), [Some((0, true)); 5]);
        assert_eq!(found.longest(), 18);
    }

    /// The forms of the reference have their letters in the order of the reference, after the
    /// motif. The other forms come after them, with the most common one first.
    #[test]
    fn the_letters_follow_the_reference() {
        let reads = [
            (0, 0, &b"CAGCATCATCAGCAACAGCAGCAG"[..]),
            (1, 0, &b"CAGCATCATCAGCAACAGCAGCAG"[..]),
        ];
        let found = Waterfall::new(b"CAG", Some(b"CCGCAGCAACAG"), reads);
        assert_eq!(forms(&found), ["CAG", "CCG", "CAA", "CAT"]);
        assert_eq!(found.reference.unwrap().letters(), "BACA");
    }

    /// The structure has the runs of equal copies. Bases that are no whole copy have no brackets
    /// in the structure and a small letter or a dash in the letters.
    #[test]
    fn the_structure_has_the_runs_of_copies() {
        let read = "AGCAGCAGCAATTTTCAGCACCAGC";
        let found = view("CAG", &[(0, read)]);
        let strip = &found.rows[0].strip;
        assert_eq!(
            strip.structure(),
            "AG [CAG]2 [CAA]1 TTTT [CAG]1 [CAC]1 [CAG]1 C"
        );
        assert_eq!(strip.letters(), "aAAa-AaAa");
        assert_eq!(view("CAG", &[(0, "")]).rows[0].strip.structure(), "");
    }

    /// The rows go by allele, then by copies, then by bases, so that equal rows are together.
    #[test]
    fn rows_go_by_allele_and_then_by_copies() {
        let found = view(
            "CAG",
            &[
                (1, "CAGCAGCAG"),
                (0, "CAGCAACAG"),
                (0, "CAGCAG"),
                (0, "CAGCAGCAG"),
                (0, "CAGCAACAG"),
            ],
        );
        let order: Vec<usize> = found.rows.iter().map(|row| row.read).collect();
        assert_eq!(order, [2, 1, 4, 3, 0]);
    }

    /// The copy of a noisy read is like the nearest form. A part of a copy at an end has the form
    /// that has its bases, and bases that are no copy have no form.
    #[test]
    fn other_copies_are_like_the_nearest_form() {
        let long = "GGCTGTGACCTGGGATG";
        let other = "GGCTGCGACCTGGGGTG";
        let noisy = "GGCTGCGACCTGCGGTG";
        let both = [long, other].concat();
        let found = view(
            long,
            &[
                (0, &both),
                (0, &both),
                (0, &[long, noisy, "TTTTTTTTT"].concat()),
            ],
        );
        assert_eq!(forms(&found), [long, other]);
        assert_eq!(looks(&found, 2), [Some((0, true)), Some((1, false)), None]);
        let start = ["CTGGGATG", long, other].concat();
        let end = [other, long, "GGCTGCGA"].concat();
        let changed = [other, long, "GGCTGAGA"].concat();
        let pieces = view(long, &[(0, &start), (0, &start), (1, &end), (1, &changed)]);
        assert_eq!(forms(&pieces), [long, other]);
        assert_eq!(
            looks(&pieces, 0),
            [Some((0, true)), Some((0, true)), Some((1, true))]
        );
        assert_eq!(
            looks(&pieces, 2),
            [Some((1, true)), Some((0, true)), Some((0, false))]
        );
        assert_eq!(
            looks(&pieces, 3),
            [Some((1, true)), Some((0, true)), Some((1, true))]
        );
    }

    /// The reads of an allele have other numbers of copies and an error each. Their consensus has
    /// the middle number of copies without the errors. The copy CCG is the third one of each read,
    /// and CAA is the last but one. The T before the fifth copy is in each read. An allele with 2
    /// reads has no consensus.
    #[test]
    fn an_allele_has_the_consensus_of_its_reads() {
        let read = |copies: usize| {
            let middle = "CAG".repeat(copies);
            ["CAGCAGCCGCAGTCAG", &middle, "CAACAG"].concat()
        };
        let mut reads: Vec<(usize, String)> = [11, 12, 13, 13, 14, 15, 16]
            .iter()
            .enumerate()
            .map(|(at, &copies)| {
                let mut bases = read(copies);
                bases.remove(20 + 4 * at);
                bases.insert(18 + 2 * at, 'A');
                (0, bases)
            })
            .collect();
        reads[2].1.remove(0);
        reads[3].1.insert(4, 'T');
        reads.extend([(1, read(20)), (1, read(20))]);
        let reads: Vec<(usize, &str)> = reads.iter().map(|(at, bases)| (*at, &bases[..])).collect();
        let found = view("CAG", &reads);
        let allele = found.consensus(0).unwrap();
        assert_eq!(std::str::from_utf8(&allele.bases).unwrap(), read(13));
        assert_eq!(allele.copies, 20);
        assert_eq!(
            allele.structure(),
            "[CAG]2 [CCG]1 [CAG]1 T [CAG]14 [CAA]1 [CAG]1"
        );
        assert_eq!(allele.looks.len(), allele.parts.len());
        assert_eq!(forms(&found)[..3], ["CAG", "CAA", "CCG"]);
        assert_eq!(allele.letters(), "AACA-AAAAAAAAAAAAAABA");
        assert!(found.consensus(1).is_none());
    }

    /// The consensus counts for the most bases.
    #[test]
    fn a_consensus_can_have_the_most_bases() {
        let found = view("CAG", &[(0, "CAGCAGCAG"), (0, "CAGCAGCAG"), (0, "CAGCAG")]);
        assert_eq!(found.consensus(0).unwrap().bases, b"CAGCAGCAG");
        assert_eq!(found.longest(), 9);
        let none = view("CAG", &[(0, "T"), (0, "T"), (0, "")]);
        assert_eq!(none.consensus(0).unwrap().bases, b"");
        // Of four numbers of copies, the second one is the middle.
        let (two, three) = ((0, "CAGCAG"), (0, "CAGCAGCAG"));
        let found = view("CAG", &[two, two, three, three]);
        assert_eq!(found.consensus(0).unwrap().bases, b"CAGCAG");
    }

    /// The first half of the places counts from the start of the repeat, and the others count from
    /// its end. So a copy CAA is in the consensus, although one of the two reads with it has one
    /// more copy.
    #[test]
    fn the_places_of_a_consensus_count_from_the_nearer_end() {
        let consensus = |reads: [&str; 3]| {
            let found = view("CAG", &reads.map(|bases| (0, bases)));
            String::from_utf8(found.consensus(0).unwrap().bases.clone()).unwrap()
        };
        assert_eq!(
            consensus(["CAGCAGCAACAG", "CAGCAGCAGCAG", "CAGCAGCAGCAACAG"]),
            "CAGCAGCAACAG"
        );
        assert_eq!(
            consensus(["CAGCAGCAG", "CAGCAACAG", "CAGCAACAGCAG"]),
            "CAGCAACAG"
        );
    }

    /// One read has no form but the motif. The same bases in two reads are a form, also when no
    /// copy has the bases of the motif.
    #[test]
    fn a_form_needs_two_reads() {
        assert_eq!(forms(&view("CAG", &[(0, "CAACAA")])), ["CAG"]);
        assert_eq!(
            forms(&view("CAG", &[(0, "CAACAA"), (0, "CAACAA")])),
            ["CAA"]
        );
        assert_eq!(
            forms(&view("CAG", &[(0, "CAACAA"), (1, "CAACAA")])),
            ["CAG"]
        );
        assert_eq!(forms(&view("CAG", &[])), ["CAG"]);
        assert_eq!(view("CAG", &[]).longest(), 0);
        // Two of five reads are less than half of them.
        let (plain, other) = ((0, "CAGCAGCAG"), (0, "CAGCAACAG"));
        let five = view("CAG", &[plain, plain, plain, other, other]);
        assert_eq!(forms(&five), ["CAG"]);
    }

    /// The forms are at most as many as the letters. The motif is one of them, although other
    /// bases have as many copies.
    #[test]
    fn the_forms_have_a_letter_each() {
        let motif = "ACGTACGTACGTACGTACGTACGTACGTACGT";
        let mut bases = String::new();
        for at in 0..32 {
            let mut copy = motif.as_bytes().to_vec();
            copy[at] = if copy[at] == b'T' { b'G' } else { b'T' };
            bases.push_str(std::str::from_utf8(&copy).unwrap());
        }
        bases.push_str(motif);
        let found = view(motif, &[(0, &bases), (0, &bases)]);
        assert_eq!(found.rows[0].strip.copies, 33);
        assert_eq!(found.forms.len(), MOST_FORMS);
        assert_eq!(forms(&found)[0], motif);
        assert_eq!((letter(0), letter(MOST_FORMS - 1)), ('A', 'P'));
        assert_eq!(letter(MOST_FORMS), '?');
    }

    #[test]
    fn the_distance_counts_the_fewest_changes() {
        let distance = |form: &[u8], bases: &[u8]| Pattern::new(form).distance(bases);
        assert_eq!(distance(b"CAG", b"CAG"), Some(0));
        assert_eq!(distance(b"CAG", b"CAA"), Some(1));
        assert_eq!(distance(b"CAG", b"CG"), Some(1));
        assert_eq!(distance(b"CAG", b"CAAG"), Some(1));
        assert_eq!(distance(b"CAG", b"TTT"), Some(3));
        assert_eq!(distance(b"CAG", b""), Some(3));
        assert_eq!(distance(b"", b"CAG"), None);
        assert_eq!(distance(b"A", b"AAA"), Some(2));
        assert_eq!(distance(b"GGCTGTGACC", b"GCTGTTGACA"), Some(3));
        let long = b"ACGT".repeat(LONGEST / 4);
        let mut other = long.clone();
        other[LONGEST - 1] = b'A';
        other.remove(3);
        assert_eq!(distance(&long, &other), Some(2));
        let longer = [&long[..], b"A"].concat();
        assert_eq!(distance(&longer, b"ACG"), None);
    }
}
