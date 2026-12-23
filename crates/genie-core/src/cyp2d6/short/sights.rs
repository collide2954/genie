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
