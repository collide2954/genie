//! What short reads show of the copies of a gene and of its pseudogene. The two are so alike that an
//! aligner can put a read on the wrong one. So the reads of both stand here at the places of the
//! gene, and the two reads of a fragment stand together.

use std::collections::{BTreeMap, HashMap};

use crate::Region;
use crate::alignment::{Alignment, DUPLICATE, QC_FAIL, SECONDARY, SUPPLEMENTARY};
use crate::calling::{Gap, Reference, chance};
use crate::star::Change;
use crate::tandem::{Places, twin};

/// The least quality of a base that counts.
const LEAST_QUALITY: u8 = 12;
/// The least chance that a base is wrong, and the chance of a wrong insertion or deletion.
const LEAST_ERROR: f64 = 0.005;
const GAP_ERROR: f64 = 0.01;
/// The bases on both sides of an insertion or a deletion that a read must show.
const ANCHOR: u64 = 2;

/// True when a region has all bases of another one.
fn holds(region: Region, other: Region) -> bool {
    region.intersection(other) == Some(other)
}

/// A place where copies can differ.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct Column {
    /// The bases of the gene, and the same bases of the pseudogene.
    pub(super) region: Region,
    twin: Option<Region>,
    /// What a copy can have here. The first one is the text of the genome in the gene.
    pub(super) texts: Vec<String>,
    /// The text of the genome in the pseudogene.
    pub(super) other: usize,
}

impl Column {
    /// The text of some bases of a read. A read with an insertion or a deletion can have another
    /// wrong base beside it.
    fn text(&self, found: &[u8]) -> Option<usize> {
        let same = |text: &String| text.as_bytes().eq_ignore_ascii_case(found);
        if let Some(text) = self.texts.iter().position(same) {
            return Some(text);
        }
        let mut long = (0..self.texts.len()).filter(|text| self.texts[*text].len() == found.len());
        let only = long.next().filter(|_| long.next().is_none());
        only.filter(|_| self.has_gap())
    }

    fn has_gap(&self) -> bool {
        self.texts
            .iter()
            .any(|text| text.len() != self.texts[0].len())
    }
}

/// All places where copies can differ, from left to right.
pub(super) struct Columns {
    pub(super) all: Vec<Column>,
    /// The column and the text of each change, in the order of the changes.
    pub(super) changes: Vec<Option<(usize, usize)>>,
}

/// The region of a change with the bases that a read must show, and the text of the changed copy
/// there. A gap in a repeat can stand at any place of the repeat.
fn window(change: &Change, genome: &Reference<'_>) -> Option<(Region, String)> {
    let (old, new) = (change.reference.as_bytes(), change.alternate.as_bytes());
    let same = |one: &mut dyn Iterator<Item = &u8>, two: &mut dyn Iterator<Item = &u8>| {
        one.zip(two).take_while(|(one, two)| one == two).count()
    };
    let end = same(&mut old.iter().rev(), &mut new.iter().rev());
    let (old, new) = (&old[..old.len() - end], &new[..new.len() - end]);
    let front = same(&mut old.iter(), &mut new.iter());
    let (old, new) = (&old[front..], &new[front..]);
    let gap = Gap {
        at: change.position + front as u64,
        deleted: old.len() as u64,
        inserted: new.to_vec(),
    };
    if old.len() == new.len() {
        let region = Region::between(gap.at, gap.at + gap.deleted);
        return Some((region, String::from_utf8(gap.inserted).ok()?));
    }
    let (gap, reach) = if old.is_empty() || new.is_empty() {
        let gap = genome.leftmost(gap);
        let reach = genome.reach(&gap);
        (gap, reach)
    } else {
        (gap, 0)
    };
    let after = gap.at + gap.deleted;
    let region = Region::between(gap.at.checked_sub(ANCHOR)?, after + reach + ANCHOR);
    let before = genome.text(region.start(), gap.at)?;
    let text =
        before + std::str::from_utf8(&gap.inserted).ok()? + &genome.text(after, region.end())?;
    Some((region, text))
}

impl Columns {
    /// The columns of the changes, and of all places where the pseudogene has another base.
    pub(super) fn new(changes: &[Change], genome: &Reference<'_>, places: &Places) -> Option<Self> {
        let twins = twin(genome, places)?;
        let gene = Region::between(places.gene, places.after);
        let place = |position: u64| {
            let place = position.checked_sub(places.gene)?;
            twins.get(usize::try_from(place).ok()?).copied().flatten()
        };
        let mut texts: BTreeMap<(u64, u64), Vec<String>> = BTreeMap::new();
        for (at, twin) in (gene.start()..).zip(&twins) {
            if twin.is_some_and(|twin| genome.base(twin) != genome.base(at)) {
                texts.insert((at, at + 1), Vec::new());
            }
        }
        let windows: Vec<Option<(Region, String)>> = changes
            .iter()
            .map(|change| {
                let window = window(change, genome);
                window.filter(|(region, _)| holds(gene, *region))
            })
            .collect();
        for (region, text) in windows.iter().flatten() {
            let known = texts.entry((region.start(), region.end())).or_default();
            if !known.contains(text) {
                known.push(text.clone());
            }
        }
        let mut all = Vec::new();
        for ((start, end), changed) in texts {
            let mut texts = vec![genome.text(start, end)?];
            texts.extend(changed);
            let twin = place(start).zip(place(end - 1));
            let twin = twin.map(|(from, to)| Region::between(from, to + 1));
            let text = twin.and_then(|twin| genome.text(twin.start(), twin.end()));
            let other = text.map_or(0, |text| {
                let known = texts.iter().position(|known| *known == text);
                known.unwrap_or_else(|| {
                    texts.push(text);
                    texts.len() - 1
                })
            });
            all.push(Column {
                region: Region::between(start, end),
                twin,
                texts,
                other,
            });
        }
        let find = |(region, text): &(Region, String)| {
            let column = all.binary_search_by_key(&(region.start(), region.end()), |column| {
                (column.region.start(), column.region.end())
            });
            let column = column.ok()?;
            let text = all[column].texts.iter().position(|known| known == text)?;
            Some((column, text))
        };
        let changes = windows
            .iter()
            .map(|window| window.as_ref().and_then(find))
            .collect();
        Some(Self { all, changes })
    }
}

/// What a fragment shows at a place.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Sight {
    pub(super) fragment: usize,
    pub(super) text: usize,
    /// The chance that this is wrong.
    pub(super) error: f64,
}

impl Sight {
    /// The chance of the sight when the copy has a text.
    pub(super) fn chance(&self, text: usize) -> f64 {
        if self.text == text {
            1.0 - self.error
        } else {
            self.error / 3.0
        }
    }
}

/// What the fragments show at each column.
pub(super) struct Sights {
    pub(super) fragments: usize,
    pub(super) rows: Vec<Vec<Sight>>,
    /// The chance of each fragment from a copy with all of its texts.
    pub(super) best: Vec<f64>,
}

/// The first base of a read at each place of the genome, and the end of the bases there. The bases
/// of an insertion belong to no place.
fn indices(read: &Alignment) -> Vec<(usize, usize)> {
    let mut found = Vec::new();
    let mut index = 0_usize;
    for &(op, length) in &read.cigar {
        let step = usize::from(op.consumes_read());
        for _ in 0..length {
            if op.consumes_reference() {
                found.push((index, index + step));
            }
            index += step;
        }
    }
    found
}

/// True for a read that counts.
pub(super) fn is_useful(read: &Alignment) -> bool {
    !read.has(DUPLICATE | QC_FAIL | SECONDARY | SUPPLEMENTARY)
}

impl Sights {
    pub(super) fn new(reads: &[&Alignment], columns: &Columns, places: &Places) -> Self {
        let sides = [
            Region::between(places.gene, places.after),
            Region::between(places.pseudogene, places.right),
        ];
        let mut names: HashMap<&str, usize> = HashMap::new();
        let mut rows: Vec<Vec<Sight>> = vec![Vec::new(); columns.all.len()];
        for read in reads.iter().filter(|read| is_useful(read)) {
            let span = read.span();
            let middle = span.start() + span.len() / 2;
            let Some(side) = sides.iter().position(|side| side.contains(middle)) else {
                continue;
            };
            let count = names.len();
            let fragment = *names.entry(&read.name).or_insert(count);
            let indices = indices(read);
            for (column, row) in columns.all.iter().zip(&mut rows) {
                let region = if side == 0 {
                    Some(column.region)
                } else {
                    column.twin
                };
                let Some(region) = region.filter(|region| holds(span, *region)) else {
                    continue;
                };
                let first = indices[(region.start() - span.start()) as usize].0;
                let last = indices[(region.end() - 1 - span.start()) as usize].1;
                let Some(text) = column.text(&read.bases[first..last]) else {
                    continue;
                };
                let quality = read.qualities.get(first..last).unwrap_or_default();
                let quality = quality.iter().copied().min().unwrap_or(0);
                if quality < LEAST_QUALITY {
                    continue;
                }
                let floor = if column.has_gap() {
                    GAP_ERROR
                } else {
                    LEAST_ERROR
                };
                let sight = Sight {
                    fragment,
                    text,
                    error: chance(quality).max(floor),
                };
                // The two reads of a fragment can overlap.
                match row
                    .iter_mut()
                    .rev()
                    .find(|known| known.fragment == fragment)
                {
                    Some(known) if known.text == text => {
                        known.error = known.error.min(sight.error);
                    }
                    Some(known) if known.error > sight.error => *known = sight,
                    Some(_) => {}
                    None => row.push(sight),
                }
            }
        }
        let mut best = vec![1.0; names.len()];
        for sight in rows.iter().flatten() {
            best[sight.fragment] *= 1.0 - sight.error;
        }
        Self {
            fragments: names.len(),
            rows,
            best,
        }
    }
}

#[cfg(test)]
impl Columns {
    /// Columns with a first base, the texts and the place of the text of the pseudogene.
    pub(super) fn made(
        columns: &[(u64, &[&str], usize)],
        changes: &[Option<(usize, usize)>],
    ) -> Self {
        let column = |(start, texts, other): &(u64, &[&str], usize)| Column {
            region: Region::between(*start, start + texts[0].len() as u64),
            twin: None,
            texts: texts.iter().map(|text| (*text).to_owned()).collect(),
            other: *other,
        };
        Self {
            all: columns.iter().map(column).collect(),
            changes: changes.to_vec(),
        }
    }
}

#[cfg(test)]
impl Sights {
    /// Fragments with the text that each one shows at each column. All sights have the same chance
    /// to be wrong.
    pub(super) fn made(fragments: &[Vec<Option<usize>>], error: f64) -> Self {
        let columns = fragments.first().map_or(0, Vec::len);
        let row = |column: usize| {
            let fragments = fragments.iter().enumerate();
            let sights = fragments.filter_map(|(fragment, texts)| {
                texts[column].map(|text| Sight {
                    fragment,
                    text,
                    error,
                })
            });
            sights.collect()
        };
        let best = fragments.iter().map(|texts| {
            let seen = texts.iter().flatten();
            seen.map(|_| 1.0 - error).product()
        });
        Self {
            fragments: fragments.len(),
            rows: (0..columns).map(row).collect(),
            best: best.collect(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Columns, Sight, Sights, indices, is_useful, window};
    use crate::Region;
    use crate::alignment::{Alignment, DUPLICATE, Op, QC_FAIL, REVERSE, SECONDARY, SUPPLEMENTARY};
    use crate::calling::Reference;
    use crate::star::Change;
    use crate::tandem::made::{self, Made};

    #[test]
    fn a_read_counts_unless_a_flag_tells_against_it() {
        let read = |flags: u16| Alignment {
            flags,
            ..made::read_of("r", Vec::new(), false)
        };
        assert!(is_useful(&read(0)));
        assert!(is_useful(&read(REVERSE)));
        for flag in [DUPLICATE, QC_FAIL, SECONDARY, SUPPLEMENTARY] {
            assert!(!is_useful(&read(flag)), "{flag}");
            assert!(!is_useful(&read(flag | REVERSE)), "{flag}");
        }
    }

    #[test]
    fn another_text_has_a_third_of_the_chance_of_an_error() {
        let sight = Sight {
            fragment: 0,
            text: 2,
            error: 0.03,
        };
        assert!((sight.chance(2) - 0.97).abs() < 1e-12);
        assert!((sight.chance(0) - 0.01).abs() < 1e-12);
    }

    #[test]
    fn each_place_of_a_read_has_its_bases() {
        let mut read = made::read_of("r", b"ACGTACG".to_vec(), false);
        read.cigar = vec![
            (Op::SoftClip, 2),
            (Op::Match, 2),
            (Op::Insertion, 1),
            (Op::Match, 1),
            (Op::Deletion, 2),
            (Op::Match, 1),
        ];
        let expected = [(2, 3), (3, 4), (5, 6), (6, 6), (6, 6), (6, 7)];
        assert_eq!(indices(&read), expected);
    }

    /// The window of a change in a genome with a repeat of `CA` from 104 to 110.
    fn shown(position: u64, reference: &str, alternate: &str) -> Option<(u64, u64, String)> {
        let genome = Reference {
            bases: b"GGTTCACACATTGGAC",
            start: 100,
        };
        let change = Change {
            position,
            reference: reference.to_owned(),
            alternate: alternate.to_owned(),
        };
        let found = window(&change, &genome);
        found.map(|(region, text)| (region.start(), region.end(), text))
    }

    #[test]
    fn a_read_must_show_the_bases_around_a_gap() {
        let expected = |from, to, text: &str| Some((from, to, text.to_owned()));
        // Another base needs only its own place, also when the change has more bases.
        assert_eq!(shown(103, "TCA", "TGA"), expected(104, 105, "G"));
        // A gap in a repeat needs the whole repeat, and two bases on each side.
        assert_eq!(shown(105, "ACA", "A"), expected(102, 112, "TTCACATT"));
        assert_eq!(shown(109, "A", "ACA"), expected(102, 112, "TTCACACACATT"));
        // Bases that take the place of others cannot move.
        assert_eq!(shown(111, "TGG", "TA"), expected(110, 116, "TTAAC"));
        // The two bases after the last one of the genome are not known.
        assert_eq!(shown(114, "AC", "A"), None);
    }

    #[test]
    fn a_wrong_base_beside_a_gap_keeps_the_text() {
        let columns = Columns::made(
            &[
                (10, &["ACCT", "ACT"], 0),
                (20, &["ACCT", "ACT", "AGT"], 0),
                (30, &["A", "C"], 0),
            ],
            &[],
        );
        let text = |column: usize, bases: &[u8]| columns.all[column].text(bases);
        assert_eq!(text(0, b"acct"), Some(0));
        assert_eq!(text(0, b"ACT"), Some(1));
        // The number of bases tells the text when only one has that many.
        assert_eq!(text(0, b"GCCT"), Some(0));
        assert_eq!(text(0, b"ACG"), Some(1));
        assert_eq!(text(0, b"AC"), None);
        assert_eq!(text(1, b"ACG"), None);
        assert_eq!(text(1, b"ACCG"), Some(0));
        // Without a gap, another base is no text of the column.
        assert_eq!(text(2, b"G"), None);
    }

    /// What two reads of one fragment show at a change of the gene. Each read has the base of the
    /// gene or of the change, with a quality.
    fn overlap(reads: [(bool, u8); 2]) -> Vec<(usize, f64)> {
        const PLACE: usize = 1_350;
        let made = Made::new();
        let (bases, start) = made.genome();
        let genome = Reference { bases, start };
        let position = made.places.gene + PLACE as u64;
        let change = Change {
            position,
            reference: (made.gene[PLACE] as char).to_string(),
            alternate: (made::turned(made.gene[PLACE]) as char).to_string(),
        };
        let columns = Columns::new(&[change], &genome, &made.places).expect("the columns");
        let reads = reads.map(|(is_changed, quality)| {
            let gene = if is_changed {
                made.gene_with(&[PLACE])
            } else {
                made.gene.clone()
            };
            let mut read = made::read_of("f", gene[PLACE - 50..PLACE + 50].to_vec(), false);
            read.start = position - 50;
            read.cigar = vec![(Op::Match, 100)];
            read.qualities[50] = quality;
            read
        });
        let reads: Vec<&Alignment> = reads.iter().collect();
        let sights = Sights::new(&reads, &columns, &made.places);
        assert_eq!(sights.fragments, 1);
        let (column, _) = columns.changes[0].expect("the column of the change");
        let row = sights.rows[column].iter();
        row.map(|sight| (sight.text, sight.error)).collect()
    }

    #[test]
    fn the_two_reads_of_a_fragment_count_once() {
        let check = |reads: [(bool, u8); 2], text: usize, error: f64| {
            let found = overlap(reads);
            assert_eq!(found.len(), 1, "{reads:?} {found:?}");
            assert_eq!(found[0].0, text, "{reads:?}");
            assert!((found[0].1 - error).abs() < 1e-9, "{reads:?} {found:?}");
        };
        // Reads that agree have the smaller chance of an error.
        check([(false, 20), (false, 15)], 0, 0.01);
        check([(false, 15), (false, 20)], 0, 0.01);
        // Of two reads that do not agree, the better one counts, or the first one.
        check([(false, 15), (true, 20)], 1, 0.01);
        check([(true, 20), (false, 15)], 1, 0.01);
        check([(false, 20), (true, 20)], 0, 0.01);
        // A base of low quality does not count, and no base is surer than one error in 200.
        check([(false, 11), (true, 12)], 1, 10_f64.powf(-1.2));
        check([(false, 40), (true, 11)], 0, 0.005);
    }

    #[test]
    fn a_fragment_that_fits_a_copy_has_the_chance_of_all_its_sights() {
        let sights = Sights::made(&[vec![Some(0), None], vec![Some(1), Some(0)]], 0.1);
        assert_eq!(sights.rows[0].len(), 2);
        assert_eq!(sights.rows[1].len(), 1);
        assert!((sights.best[0] - 0.9).abs() < 1e-12);
        assert!((sights.best[1] - 0.81).abs() < 1e-12);
        // The same from reads: one fragment with two places, each with one error in 200.
        let made = Made::new();
        let (bases, start) = made.genome();
        let genome = Reference { bases, start };
        let columns = Columns::new(&[], &genome, &made.places).expect("the columns");
        let mut read = made::read_of("f", made.gene[15..55].to_vec(), false);
        read.start = made.places.gene + 15;
        read.cigar = vec![(Op::Match, 40)];
        let sights = Sights::new(&[&read], &columns, &made.places);
        assert_eq!(sights.rows.iter().flatten().count(), 2);
        assert!((sights.best[0] - 0.995 * 0.995).abs() < 1e-12);
        let places: Vec<Region> = columns.all[..2]
            .iter()
            .map(|column| column.region)
            .collect();
        let at = |place: u64| {
            let start = made.places.gene + place;
            Region::between(start, start + 1)
        };
        assert_eq!(places, [at(20), at(50)]);
    }
}
