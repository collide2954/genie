//! The names of the alleles of a gene, such as `*1/*2` for `CYP2C19`. A table defines each allele
//! by the changes that it has against the genome. The genome can differ from the usual allele of
//! the gene too, as hg38 has `CYP2C19*38`. So the naming compares both the alleles and the sample
//! with the usual allele, and never takes the genome for it.
//!
//! A name needs data at each place that defines an allele. Without data at a place, the naming
//! lists the alleles that it cannot exclude.

use std::cmp::Ordering;
use std::collections::BTreeMap;

use crate::Region;
use crate::calling::{Gap, Reference};
use crate::compare::Copies;

/// A change of the genome, as a VCF file writes it.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Change {
    /// The place of the first base of the reference, from 0.
    pub position: u64,
    pub reference: String,
    pub alternate: String,
}

impl Change {
    /// The change that puts bases in the place of a region, as far left as possible. `bases` are
    /// the bases of the genome from `start`. Nothing when the genome has the new bases already,
    /// or when the region is not in `bases`.
    pub fn of(bases: &[u8], start: u64, region: Region, new: &str) -> Option<Self> {
        let genome = Reference { bases, start };
        let old = genome.text(region.start(), region.end())?;
        let new = new.to_ascii_uppercase();
        if old == new {
            return None;
        }
        let same = |a: &mut dyn Iterator<Item = u8>, b: &mut dyn Iterator<Item = u8>| {
            a.zip(b).take_while(|(one, two)| one == two).count()
        };
        let end = same(&mut old.bytes().rev(), &mut new.bytes().rev());
        let (old, new) = (&old[..old.len() - end], &new[..new.len() - end]);
        let front = same(&mut old.bytes(), &mut new.bytes());
        let (old, new) = (&old[front..], &new[front..]);
        let position = region.start() + front as u64;
        if !old.is_empty() && !new.is_empty() {
            return Some(Self {
                position,
                reference: old.to_owned(),
                alternate: new.to_owned(),
            });
        }
        let gap = genome.leftmost(Gap {
            at: position,
            deleted: old.len() as u64,
            inserted: new.bytes().collect(),
        });
        let position = gap.at.checked_sub(1)?;
        let before = genome.text(position, gap.at)?;
        Some(Self {
            position,
            reference: genome.text(position, gap.at + gap.deleted)?,
            alternate: before + &String::from_utf8(gap.inserted).ok()?,
        })
    }

    /// The change as people read it, for example `g.94781859G>A`.
    pub fn text(&self) -> String {
        let (place, reference) = (self.position + 1, &self.reference);
        format!("g.{place}{reference}>{}", self.alternate)
    }

    /// The change from the bases that it makes back to the bases of the genome.
    fn back(&self) -> Self {
        Self {
            position: self.position,
            reference: self.alternate.clone(),
            alternate: self.reference.clone(),
        }
    }
}

/// What makes an allele.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Definition {
    /// The changes that the allele has, and the changes that it can have or not have. These are
    /// places in the changes of the gene.
    Changes { has: Vec<usize>, may: Vec<usize> },
    /// A deletion, extra copies or a part of another gene. Small variants cannot show it.
    Structure,
    /// The table has the name and no definition for this genome.
    Missing,
}

/// An allele of a table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Allele {
    pub name: String,
    /// The function in the words of the source, or an empty text.
    pub function: String,
    pub definition: Definition,
}

impl Allele {
    fn changes(&self) -> Option<(&[usize], &[usize])> {
        match &self.definition {
            Definition::Changes { has, may } => Some((has, may)),
            Definition::Structure | Definition::Missing => None,
        }
    }
}

/// The main allele of a subvariant, as `*2` for `*2.001`. Nothing for another name.
pub fn main_name(name: &str) -> Option<&str> {
    let (main, number) = name.rsplit_once('.')?;
    let digits = !number.is_empty() && number.bytes().all(|byte| byte.is_ascii_digit());
    (digits && main.starts_with('*')).then_some(main)
}

/// The alleles of a gene on a genome.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Gene {
    pub symbol: String,
    pub contig: String,
    /// The places where the alleles differ, in their order on the contig.
    pub changes: Vec<Change>,
    /// The places of the changes that do not alter the protein, in the words of the source. A
    /// change that breaks the splicing is not one of them.
    pub silent: Vec<usize>,
    /// The alleles in the order of the table, the usual one first.
    pub alleles: Vec<Allele>,
}

impl Gene {
    /// The changes that the usual allele has against the genome.
    fn usual(&self) -> &[usize] {
        let usual = self.alleles.first().and_then(Allele::changes);
        usual.map_or(&[], |(has, _)| has)
    }

    /// The change from the usual allele at a place.
    fn difference(&self, place: usize) -> Change {
        let change = &self.changes[place];
        if self.usual().contains(&place) {
            change.back()
        } else {
            change.clone()
        }
    }

    /// The copies of some changes that alter the protein, and of the ones that do not.
    fn weight(&self, changes: impl Iterator<Item = (usize, Side)>) -> (usize, usize) {
        let mut weight = (0, 0);
        for (place, side) in changes {
            let copies = if side == Side::Both { 2 } else { 1 };
            if self.silent.contains(&place) {
                weight.1 += copies;
            } else {
                weight.0 += copies;
            }
        }
        weight
    }

    /// The alleles that names use. A subvariant is one only when the table lacks its main allele.
    pub(crate) fn mains(&self) -> Vec<usize> {
        let listed = |name: &str| self.alleles.iter().any(|allele| allele.name == name);
        let alleles = (0..self.alleles.len()).zip(&self.alleles);
        alleles
            .filter(|(_, allele)| !main_name(&allele.name).is_some_and(listed))
            .map(|(place, _)| place)
            .collect()
    }

    /// The function of the allele with a name, when the source has one.
    pub(crate) fn function(&self, name: &str) -> Option<&str> {
        let allele = self.alleles.iter().find(|allele| allele.name == name)?;
        (!allele.function.is_empty()).then_some(allele.function.as_str())
    }

    /// Checks if an allele has a change, or can have it.
    pub(crate) fn can_have(&self, allele: usize, change: usize) -> bool {
        let forms = self.subvariants(allele);
        let mut all = std::iter::once(allele).chain(forms);
        all.any(|allele| {
            let changes = self.alleles[allele].changes();
            changes.is_some_and(|(has, may)| has.contains(&change) || may.contains(&change))
        })
    }

    /// The subvariants of an allele.
    pub(crate) fn subvariants(&self, main: usize) -> Vec<usize> {
        let main = Some(self.alleles[main].name.as_str());
        let alleles = (0..self.alleles.len()).zip(&self.alleles);
        alleles
            .filter(|(_, allele)| main_name(&allele.name) == main)
            .map(|(place, _)| place)
            .collect()
    }
}

/// The haplotype of a change that only one copy has.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Phase {
    /// The phase set. The haplotypes of two sets have no connection.
    pub set: u64,
    /// True for haplotype 2.
    pub is_second: bool,
}

/// What a sample shows of a change.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Seen {
    pub copies: Copies,
    pub phase: Option<Phase>,
}

impl Seen {
    pub fn new(least: u8, most: u8) -> Self {
        Self {
            copies: Copies { least, most },
            phase: None,
        }
    }

    /// True when the sample has data for all copies of the gene.
    fn is_known(self) -> bool {
        self.copies.least == self.copies.most
    }

    /// What the sample shows of the change back, for a gene with some copies.
    fn back(self, copies: u8) -> Self {
        Self {
            copies: Copies {
                least: copies.saturating_sub(self.copies.most),
                most: copies.saturating_sub(self.copies.least),
            },
            phase: self.phase.map(|phase| Phase {
                is_second: !phase.is_second,
                ..phase
            }),
        }
    }
}

/// A change in a sample that no allele of the table has, for example one that changes the protein.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Stray {
    /// The name of the change, for example `p.Gly42Arg`.
    pub name: String,
    pub seen: Seen,
}

/// What a sample shows of a gene.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Sample<'a> {
    /// The copies of the gene, 1 or 2.
    pub copies: u8,
    /// What it shows of each change of the gene, in their order.
    pub seen: &'a [Seen],
    pub strays: &'a [Stray],
}

/// The copy of the gene that has an extra change.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    First,
    Second,
    Both,
    /// One of the two copies, and the data does not show which one.
    Either,
}

/// A change from the usual allele that the allele of a name does not have.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Extra {
    /// A place in the changes of the gene.
    Change(usize),
    /// A place in the stray changes of the sample.
    Stray(usize),
}

impl Extra {
    fn text(self, gene: &Gene, strays: &[Stray]) -> String {
        match self {
            Self::Change(place) => gene.difference(place).text(),
            Self::Stray(place) => strays[place].name.clone(),
        }
    }
}

type Extras = Vec<(Extra, Side)>;

/// The alleles that fit a sample, one for each copy of the gene.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Fit {
    /// Places in the alleles of the gene.
    pub alleles: Vec<usize>,
    /// The changes of the sample from the usual allele that these alleles do not have.
    pub extras: Vec<(Extra, Side)>,
    /// The changes that these alleles have where the sample lacks data.
    pub assumed: Vec<usize>,
}

impl Fit {
    /// The function of the allele of a copy, from 0. Nothing when the copy has or can have another
    /// change that alters the protein, because the source does not know that combination.
    pub fn function<'a>(&self, gene: &'a Gene, copy: usize) -> Option<&'a str> {
        let own = if copy == 0 { Side::First } else { Side::Second };
        let changed = |(extra, side): &(Extra, Side)| {
            let is_own = *side == own || matches!(side, Side::Both | Side::Either);
            is_own && !matches!(extra, Extra::Change(place) if gene.silent.contains(place))
        };
        if self.extras.iter().any(changed) {
            return None;
        }
        let function = gene.alleles[self.alleles[copy]].function.as_str();
        (!function.is_empty()).then_some(function)
    }

    /// The name of the allele of a copy, from 0, for example `*1` or `[*2 + p.Gly42Arg]`. A
    /// question mark stands after a change that the other copy can have instead.
    pub fn copy_text(&self, gene: &Gene, strays: &[Stray], copy: usize) -> String {
        self.copy_with(gene, strays, copy, true)
    }

    fn copy_with(&self, gene: &Gene, strays: &[Stray], copy: usize, has_loose: bool) -> String {
        let own = if copy == 0 { Side::First } else { Side::Second };
        let name = &gene.alleles[self.alleles[copy]].name;
        let extras = self.extras.iter().filter_map(|(extra, side)| {
            let is_loose = *side == Side::Either;
            let is_own = *side == own || *side == Side::Both || (is_loose && has_loose);
            let mark = if is_loose { "?" } else { "" };
            is_own.then(|| format!(" + {}{mark}", extra.text(gene, strays)))
        });
        let extras: String = extras.collect();
        if extras.is_empty() {
            name.clone()
        } else {
            format!("[{name}{extras}]")
        }
    }

    /// The names of the alleles, for example `*1/*2` or `*1/[*2 + p.Gly42Arg]`.
    pub fn text(&self, gene: &Gene, strays: &[Stray]) -> String {
        let copies = 0..self.alleles.len();
        let copies: Vec<String> = copies
            .map(|copy| self.copy_with(gene, strays, copy, false))
            .collect();
        let loose = self
            .extras
            .iter()
            .filter(|(_, side)| *side == Side::Either)
            .map(|(extra, _)| format!(", and {} on one copy", extra.text(gene, strays)));
        copies.join("/") + &loose.collect::<String>()
    }
}

/// The names of the alleles of a sample, and what is not sure about them.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Naming {
    /// The alleles that fit equally well, in the order of the table, so names with the usual allele
    /// come first. There are none without data.
    pub fits: Vec<Fit>,
    /// The changes of the alleles for which the sample lacks data of a copy.
    pub unseen: Vec<usize>,
    /// The alleles that the sample can also have, or have on both copies, because of the places
    /// without data.
    pub open: Vec<usize>,
    /// The changes on one copy that no data puts on the same copy or on different copies. The
    /// sample can then have other alleles, or a combination that has no name. Two fits without
    /// such changes come from alleles with the same definition.
    pub apart: Vec<usize>,
    /// The alleles that need more than small variants, or that lack a definition.
    pub unchecked: Vec<usize>,
}

impl Naming {
    /// True for one name that no missing data can change, and no other phase of the changes.
    pub fn is_settled(&self) -> bool {
        let is_one = matches!(&self.fits[..], [fit] if fit.assumed.is_empty());
        is_one && self.open.is_empty() && self.apart.is_empty()
    }
}

/// How well alleles fit a sample.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Score {
    /// The changes that the alleles do not have, first the ones that alter the protein, then the
    /// changes that the alleles need without data.
    cost: ((usize, usize), usize),
    fit: Fit,
}

/// The changes on one copy of two. Changes in the same phase set stand together, and a change
/// without a phase stands alone.
fn groups(seen: &[Seen], changes: &[usize]) -> Vec<Vec<(usize, bool)>> {
    let mut sets: BTreeMap<u64, Vec<(usize, bool)>> = BTreeMap::new();
    let mut alone = Vec::new();
    for &place in changes {
        match seen[place].phase {
            Some(phase) => sets
                .entry(phase.set)
                .or_default()
                .push((place, phase.is_second)),
            None => alone.push(vec![(place, false)]),
        }
    }
    sets.into_values().chain(alone).collect()
}

/// The changes from the usual allele that alleles can explain in a sample.
struct Evidence<'a> {
    gene: &'a Gene,
    strays: &'a [Stray],
    /// What the sample shows of each change from the usual allele.
    seen: Vec<Seen>,
    /// The changes on one copy of two, in groups with a known phase.
    single: Vec<Vec<(usize, bool)>>,
    other: Vec<usize>,
}

impl<'a> Evidence<'a> {
    /// The evidence for some alleles, from the places that define them.
    fn new(gene: &'a Gene, sample: Sample<'a>, alleles: &[usize]) -> Self {
        let usual = gene.usual();
        let seen: Vec<Seen> = (0..gene.changes.len())
            .zip(sample.seen)
            .map(|(place, seen)| {
                if usual.contains(&place) {
                    seen.back(sample.copies)
                } else {
                    *seen
                }
            })
            .collect();
        let mut places: Vec<usize> = alleles
            .iter()
            .filter_map(|place| gene.alleles[*place].changes())
            .flat_map(|(has, may)| has.iter().chain(may).chain(usual).copied())
            .filter(|place| seen[*place].copies.most > 0)
            .collect();
        places.sort_unstable();
        places.dedup();
        let one = Copies { least: 1, most: 1 };
        let is_single = |place: &usize| sample.copies == 2 && seen[*place].copies == one;
        let (single, other): (Vec<usize>, Vec<usize>) = places.into_iter().partition(is_single);
        Self {
            gene,
            strays: sample.strays,
            single: groups(&seen, &single),
            seen,
            other,
        }
    }

    /// The alleles that have no change that the sample lacks.
    fn possible(&self, alleles: &[usize]) -> Vec<usize> {
        let lacks = |place: usize| self.seen[place].copies.most == 0;
        let fits = |allele: &&usize| {
            let mut changes = 0..self.seen.len();
            !changes.any(|place| lacks(place) && self.holds(**allele, place).0)
        };
        alleles.iter().filter(fits).copied().collect()
    }

    /// Checks if an allele has a change from the usual allele, and if it has or can have it.
    fn holds(&self, allele: usize, place: usize) -> (bool, bool) {
        let changes = self.gene.alleles[allele].changes();
        changes.map_or((false, false), |(has, may)| {
            let has = has.contains(&place) != self.gene.usual().contains(&place);
            if may.contains(&place) {
                (false, true)
            } else {
                (has, has)
            }
        })
    }

    /// How well some alleles fit. Nothing when they do not.
    fn score(&self, alleles: &[usize]) -> Option<Score> {
        let (mut extras, mut assumed) = self.counted(alleles)?;
        let mut turns = Turns {
            is_even: alleles.len() == 2 && alleles[0] == alleles[1],
            ..Turns::default()
        };
        for group in &self.single {
            extras.extend(self.placed(group, (alleles[0], alleles[1]), &mut turns)?);
        }
        let left = extras.iter().filter_map(|(extra, side)| match extra {
            Extra::Change(place) => Some((*place, *side)),
            Extra::Stray(_) => None,
        });
        let cost = (self.gene.weight(left), assumed.len());
        for (place, stray) in self.strays.iter().enumerate() {
            let side = match (stray.seen.copies.least, alleles.len()) {
                (0, _) => continue,
                (_, 1) => Side::First,
                (1, _) => turns.side(stray.seen.phase),
                _ => Side::Both,
            };
            extras.push((Extra::Stray(place), side));
        }
        assumed.dedup();
        Some(Score {
            cost,
            fit: Fit {
                alleles: alleles.to_vec(),
                extras,
                assumed,
            },
        })
    }

    /// The changes that are not on one copy of two. It gives the ones that the alleles leave over,
    /// and the ones that the alleles need without data, once for each copy. Nothing when the
    /// alleles have a change more often than the sample.
    fn counted(&self, alleles: &[usize]) -> Option<(Extras, Vec<usize>)> {
        let mut extras = Vec::new();
        let mut assumed = Vec::new();
        for &place in &self.other {
            let copies = self.seen[place].copies;
            let (least, most) = (usize::from(copies.least), usize::from(copies.most));
            let holds = alleles.iter().map(|allele| self.holds(*allele, place));
            let holds: Vec<(bool, bool)> = holds.collect();
            let has = holds.iter().filter(|(has, _)| *has).count();
            let can = holds.iter().filter(|(_, can)| *can).count();
            if has > most {
                return None;
            }
            assumed.extend((least..has).map(|_| place));
            let side = match (least.saturating_sub(can), alleles.len()) {
                (0, _) => continue,
                (_, 1) => Side::First,
                (1, _) if can == 0 => Side::Either,
                (1, _) => side(holds[0].1),
                _ => Side::Both,
            };
            extras.push((Extra::Change(place), side));
        }
        Some((extras, assumed))
    }

    /// The changes of a group that two alleles leave over, in the better one of the two ways to
    /// put the alleles on the haplotypes. Nothing when neither way is possible.
    fn placed(
        &self,
        group: &[(usize, bool)],
        alleles: (usize, usize),
        turns: &mut Turns,
    ) -> Option<Extras> {
        let (left, turned) = match [false, true].map(|turned| self.turn(group, alleles, turned)) {
            [None, None] => return None,
            [Some(one), None] => (one, Some(false)),
            [None, Some(two)] => (two, Some(true)),
            [Some(one), Some(two)] => {
                let [this, other] = [&one, &two].map(|left| self.gene.weight(left.iter().copied()));
                match this.cmp(&other) {
                    Ordering::Less => (one, Some(false)),
                    Ordering::Equal => (one, None),
                    Ordering::Greater => (two, Some(true)),
                }
            }
        };
        // Two copies of the same allele have no order. So the first changes that tell them apart
        // give them one.
        let turned = turned.or_else(|| (!left.is_empty() && turns.start()).then_some(false));
        if let (Some(phase), Some(turned)) = (self.seen[group[0].0].phase, turned) {
            turns.sets.insert(phase.set, turned);
        }
        let side = |side| if turned.is_some() { side } else { Side::Either };
        let left = left.into_iter();
        Some(
            left.map(|(place, own)| (Extra::Change(place), side(own)))
                .collect(),
        )
    }

    /// The changes of a group that two alleles leave over, when the first allele is on haplotype 1
    /// or, with a turn, on haplotype 2. Nothing when an allele has a change that is not on its
    /// haplotype.
    fn turn(
        &self,
        group: &[(usize, bool)],
        (first, second): (usize, usize),
        is_turned: bool,
    ) -> Option<Vec<(usize, Side)>> {
        let mut left = Vec::new();
        for &(place, is_second) in group {
            let on_second = is_second != is_turned;
            let (own, other) = if on_second {
                (second, first)
            } else {
                (first, second)
            };
            if self.holds(other, place).0 {
                return None;
            }
            if !self.holds(own, place).1 {
                left.push((place, side(on_second)));
            }
        }
        Some(left)
    }

    /// The best scores of the alleles of each copy, and the alleles of the other scores that only
    /// need more data. `lists` has the alleles that each copy can have. The scores keep the order
    /// of the table, so names with the usual allele come first.
    fn best(&self, lists: &[Vec<usize>]) -> (Vec<Score>, Vec<usize>) {
        let mut scores = Vec::new();
        if let [first, second] = lists {
            let is_same = first == second;
            for &one in first {
                let others = second.iter().filter(|two| !is_same || **two >= one);
                scores.extend(others.filter_map(|two| self.score(&[one, *two])));
            }
        } else {
            let alleles = lists.iter().flatten();
            scores.extend(alleles.filter_map(|one| self.score(&[*one])));
        }
        let Some(cost) = scores.iter().map(|score| score.cost).min() else {
            return (Vec::new(), Vec::new());
        };
        scores.retain(|score| score.cost.0 == cost.0);
        let (best, rest): (Vec<Score>, Vec<Score>) =
            scores.into_iter().partition(|score| score.cost == cost);
        // An allele is open when another fit has it on more copies than each of the best ones.
        let count = |score: &Score, place: usize| {
            let alleles = score.fit.alleles.iter();
            alleles.filter(|allele| **allele == place).count()
        };
        let most = |scores: &[Score], place: usize| {
            let counts = scores.iter().map(|score| count(score, place));
            counts.max().unwrap_or_default()
        };
        let mut open: Vec<usize> = rest
            .iter()
            .flat_map(|score| score.fit.alleles.iter().copied())
            .collect();
        open.sort_unstable();
        open.dedup();
        open.retain(|place| most(&rest, *place) > most(&best, *place));
        (best, open)
    }
}

/// How two alleles stand on the haplotypes of the phase sets.
#[derive(Debug, Default)]
struct Turns {
    /// True for a set with the first allele on haplotype 2.
    sets: BTreeMap<u64, bool>,
    /// True for two copies of the same allele, as long as nothing separates them.
    is_even: bool,
}

impl Turns {
    /// Checks if two copies of the same allele get their order now.
    fn start(&mut self) -> bool {
        std::mem::take(&mut self.is_even)
    }

    /// The copy of a change with a phase, or without one.
    fn side(&mut self, phase: Option<Phase>) -> Side {
        if let Some(phase) = phase
            && let Some(is_turned) = self.sets.get(&phase.set)
        {
            return side(phase.is_second != *is_turned);
        }
        if !self.start() {
            return Side::Either;
        }
        if let Some(phase) = phase {
            self.sets.insert(phase.set, phase.is_second);
        }
        Side::First
    }
}

fn side(is_second: bool) -> Side {
    if is_second { Side::Second } else { Side::First }
}

/// Names the alleles of a sample. A gene with another number of copies than 1 or 2 gets no names.
pub fn name(gene: &Gene, sample: Sample<'_>) -> Naming {
    let mains = gene.mains();
    let (defined, unchecked): (Vec<usize>, Vec<usize>) = mains
        .into_iter()
        .partition(|place| gene.alleles[*place].changes().is_some());
    let mut places: Vec<usize> = defined
        .iter()
        .filter_map(|place| gene.alleles[*place].changes())
        .flat_map(|(has, _)| has.iter().copied())
        .collect();
    places.sort_unstable();
    places.dedup();
    let has_data = |place: &usize| {
        let Copies { least, most } = sample.seen[*place].copies;
        least > 0 || most < sample.copies
    };
    let is_blank = !places.iter().any(has_data);
    places.retain(|place| !sample.seen[*place].is_known());
    let unseen = places;
    if is_blank || !matches!(sample.copies, 1 | 2) {
        return Naming {
            unseen,
            unchecked,
            ..Naming::default()
        };
    }
    let evidence = Evidence::new(gene, sample, &defined);
    let possible = evidence.possible(&defined);
    let (scores, open) = evidence.best(&vec![possible; usize::from(sample.copies)]);
    let mut apart: Vec<usize> = Vec::new();
    if evidence.single.len() > 1 {
        apart.extend(evidence.single.iter().flatten().map(|(place, _)| *place));
        apart.sort_unstable();
    }
    Naming {
        fits: scores.into_iter().map(|score| score.fit).collect(),
        unseen,
        open,
        apart,
        unchecked,
    }
}

/// The subvariants of the alleles of a fit that fit the sample best. There are none when the table
/// has no subvariants of one of the alleles.
pub fn subvariants(gene: &Gene, fit: &Fit, sample: Sample<'_>) -> Vec<Fit> {
    let lists: Vec<Vec<usize>> = fit
        .alleles
        .iter()
        .map(|main| gene.subvariants(*main))
        .collect();
    let evidence = Evidence::new(gene, sample, &lists.concat());
    let lists: Vec<Vec<usize>> = lists.iter().map(|list| evidence.possible(list)).collect();
    let (scores, _) = evidence.best(&lists);
    scores.into_iter().map(|score| score.fit).collect()
}

#[cfg(test)]
mod tests {
    use super::{
        Allele, Change, Definition, Extra, Gene, Naming, Phase, Sample, Seen, Side, Stray,
        main_name, name, subvariants,
    };
    use crate::Region;

    /// A gene whose changes have one letter each. An allele gives the letters of its changes, with
    /// a question mark after a change that it can have or not have.
    fn gene(alleles: &[(&str, &str)]) -> Gene {
        let mut letters: Vec<char> = alleles
            .iter()
            .filter(|(_, changes)| !changes.starts_with('<'))
            .flat_map(|(_, changes)| changes.chars().filter(char::is_ascii_lowercase))
            .collect();
        letters.sort_unstable();
        letters.dedup();
        let places = |changes: &str, optional: bool| {
            let next = changes.chars().skip(1).chain([' ']);
            let marked = changes.chars().zip(next);
            marked
                .filter(|(letter, next)| *letter != '?' && (*next == '?') == optional)
                .map(|(letter, _)| letters.iter().position(|known| *known == letter).unwrap())
                .collect()
        };
        let alleles = alleles.iter().map(|(name, changes)| Allele {
            name: (*name).to_owned(),
            function: format!("function of {name}"),
            definition: match *changes {
                "<structure>" => Definition::Structure,
                "<missing>" => Definition::Missing,
                changes => Definition::Changes {
                    has: places(changes, false),
                    may: places(changes, true),
                },
            },
        });
        Gene {
            symbol: "GENE".to_owned(),
            contig: "chr1".to_owned(),
            silent: Vec::new(),
            alleles: alleles.collect(),
            changes: (0..letters.len() as u64)
                .map(|place| Change {
                    position: 99 + place,
                    reference: "A".to_owned(),
                    alternate: "G".to_owned(),
                })
                .collect(),
        }
    }

    /// What a sample shows. Each word is for a change, in order: the copies as `0`, `1` or `2`,
    /// `.` without data, `0-1` for a copy without data, and `a1` or `a2` for the haplotypes of
    /// phase set `a`.
    fn seen(text: &str) -> Vec<Seen> {
        text.split_whitespace()
            .map(|word| match word.as_bytes() {
                [copies @ b'0'..=b'2'] => Seen::new(copies - b'0', copies - b'0'),
                [least, b'-', most] => Seen::new(least - b'0', most - b'0'),
                [b'.'] => Seen::new(0, 2),
                [set, side] => Seen {
                    phase: Some(Phase {
                        set: u64::from(*set),
                        is_second: *side == b'2',
                    }),
                    ..Seen::new(1, 1)
                },
                _ => panic!("{word}"),
            })
            .collect()
    }

    fn named(gene: &Gene, copies: u8, text: &str, strays: &[Stray]) -> (Naming, Vec<String>) {
        let seen = seen(text);
        let sample = Sample {
            copies,
            seen: &seen,
            strays,
        };
        let naming = name(gene, sample);
        let texts = naming.fits.iter().map(|fit| fit.text(gene, strays));
        let texts = texts.collect();
        (naming, texts)
    }

    #[test]
    fn the_function_of_an_allele_comes_from_its_name() {
        let mut gene = gene(&[("*1", ""), ("*2", "a"), ("*3", "b")]);
        assert_eq!(gene.function("*2"), Some("function of *2"));
        assert_eq!(gene.function("*9"), None);
        // A source without the function of an allele leaves it empty, and empty is no function.
        gene.alleles[1].function = String::new();
        assert_eq!(gene.function("*2"), None);
    }

    #[test]
    fn an_allele_can_have_the_changes_of_its_subvariants() {
        let gene = gene(&[("*1", ""), ("*2", "a"), ("*2.002", "ab"), ("*4", "c?d")]);
        let allele = |name: &str| {
            gene.alleles
                .iter()
                .position(|one| one.name == name)
                .unwrap()
        };
        let (two, four) = (allele("*2"), allele("*4"));
        assert!(gene.can_have(two, 0), "*2 has its own change");
        assert!(gene.can_have(two, 1), "*2.002 has one change more");
        assert!(!gene.can_have(two, 2), "the change of another allele");
        assert!(
            gene.can_have(four, 2) && gene.can_have(four, 3),
            "a change that *4 may have"
        );
    }

    #[test]
    fn a_copy_has_its_own_changes() {
        let gene = gene(&[("*1", ""), ("*2", "a"), ("*3", "b")]);
        let stray = |name: &str, seen: Seen| Stray {
            name: name.to_owned(),
            seen,
        };
        let strays = [
            stray("p.One", Seen::new(1, 1)),
            stray("p.Two", Seen::new(2, 2)),
        ];
        let (naming, texts) = named(&gene, 2, "x1 x2", &strays);
        assert_eq!(texts[0], "[*2 + p.Two]/[*3 + p.Two], and p.One on one copy");
        let copies = [0, 1].map(|copy| naming.fits[0].copy_text(&gene, &strays, copy));
        assert_eq!(copies, ["[*2 + p.One? + p.Two]", "[*3 + p.One? + p.Two]"]);
        let (naming, _) = named(&gene, 2, "x1 0", &[]);
        let copies = [0, 1].map(|copy| naming.fits[0].copy_text(&gene, &[], copy));
        assert_eq!(copies, ["*1", "*2"]);
    }

    fn texts(gene: &Gene, text: &str) -> Vec<String> {
        named(gene, 2, text, &[]).1
    }

    fn names(gene: &Gene, places: &[usize]) -> String {
        let names = places
            .iter()
            .map(|place| gene.alleles[*place].name.as_str());
        names.collect::<Vec<_>>().join(" ")
    }

    fn stray(name: &str, seen_as: &str) -> Stray {
        Stray {
            name: name.to_owned(),
            seen: seen(seen_as)[0],
        }
    }

    /// The genome has these bases from place 100.
    #[test]
    fn a_change_stands_as_far_left_as_possible() {
        let bases = b"GATTACACAcgg";
        let change = |start, end, new: &str| {
            let region = Region::new(start, end).unwrap();
            let change = Change::of(bases, 100, region, new)?;
            Some(format!(
                "{}-{}-{}",
                change.position, change.reference, change.alternate
            ))
        };
        for (start, end, new, expected) in [
            (101, 102, "G", Some("101-A-G")),
            (101, 102, "a", None),
            (109, 110, "t", Some("109-C-T")),
            // Bases that stay are not a part of the change.
            (101, 104, "ACT", Some("102-T-C")),
            (101, 104, "GTT", Some("101-A-G")),
            (102, 104, "CCC", Some("102-TT-CCC")),
            (106, 108, "", Some("103-TAC-T")),
            (105, 107, "", Some("103-TAC-T")),
            (108, 108, "AC", Some("103-T-TAC")),
            (108, 108, "CA", Some("107-C-CCA")),
            (109, 109, "TT", Some("108-A-ATT")),
            (102, 103, "", Some("101-AT-A")),
            (103, 104, "TT", Some("101-A-AT")),
            // A change at the first base has no base before it.
            (100, 101, "", None),
            (100, 100, "C", None),
            (110, 113, "", None),
            (99, 101, "", None),
        ] {
            assert_eq!(
                change(start, end, new).as_deref(),
                expected,
                "{start} {end} {new}"
            );
        }
    }

    #[test]
    fn a_sample_has_the_alleles_of_its_changes() {
        let gene = gene(&[("*1", ""), ("*2", "a"), ("*3", "b"), ("*4", "bc")]);
        for (sample, expected) in [
            ("0 0 0", "*1/*1"),
            ("1 0 0", "*1/*2"),
            ("2 0 0", "*2/*2"),
            ("a1 a2 0", "*2/*3"),
            ("0 2 1", "*3/*4"),
            ("0 2 2", "*4/*4"),
            ("a2 a1 a1", "*2/*4"),
        ] {
            let (naming, texts) = named(&gene, 2, sample, &[]);
            assert_eq!(texts, [expected], "{sample}");
            assert!(naming.is_settled(), "{sample}");
        }
    }

    /// The genome has `*38` of this gene, as hg38 has `CYP2C19*38`. A sample without changes is
    /// thus not `*1/*1`.
    #[test]
    fn a_genome_can_have_another_allele() {
        let gene = gene(&[("*1", "a"), ("*2", "ab"), ("*38", "")]);
        assert_eq!(texts(&gene, "0 0"), ["*38/*38"]);
        assert_eq!(texts(&gene, "1 0"), ["*1/*38"]);
        assert_eq!(texts(&gene, "2 0"), ["*1/*1"]);
        assert_eq!(texts(&gene, "2 1"), ["*1/*2"]);
    }

    /// hg38 has a silent change in `G6PD` that no allele of the table has alone. A sample with it
    /// has the usual allele and that change, and not an allele without a name.
    #[test]
    fn a_genome_can_have_a_change_that_no_allele_has() {
        let gene = gene(&[("B", "a"), ("A", "ab"), ("M", "c")]);
        assert_eq!(texts(&gene, "2 0 0"), ["B/B"]);
        assert_eq!(texts(&gene, "0 0 1"), ["[B + g.100G>A]/M"]);
        assert_eq!(texts(&gene, "1 0 0"), ["[B + g.100G>A]/B"]);
        assert_eq!(texts(&gene, "a1 a1 0"), ["[B + g.100G>A]/A"]);
        assert_eq!(texts(&gene, "a1 a2 0"), ["B/[A + g.100G>A]"]);
        assert_eq!(texts(&gene, "a1 0 a2"), ["B/M"]);
        assert_eq!(named(&gene, 1, "0 0 0", &[]).1, ["[B + g.100G>A]"]);
        assert_eq!(named(&gene, 1, "1 1 0", &[]).1, ["A"]);
        let (naming, texts) = named(&gene, 2, ". 0 0", &[]);
        assert_eq!((texts, naming.unseen), (vec!["B/B".to_owned()], vec![0]));
    }

    #[test]
    fn changes_without_a_phase_can_fit_more_than_one_pair() {
        let gene = gene(&[("*1", ""), ("*2", "a"), ("*3", "b"), ("*4", "ab")]);
        let (naming, both) = named(&gene, 2, "1 1", &[]);
        assert_eq!(both, ["*1/*4", "*2/*3"]);
        assert_eq!(naming.apart, [0, 1]);
        assert!(!naming.is_settled());
        // Changes of the same phase set are on known copies.
        for (sample, expected) in [
            ("a1 a1", "*1/*4"),
            ("a2 a2", "*1/*4"),
            ("a1 a2", "*2/*3"),
            ("a2 a1", "*2/*3"),
        ] {
            let (naming, texts) = named(&gene, 2, sample, &[]);
            assert_eq!(texts, [expected], "{sample}");
            assert_eq!(naming.apart, [0; 0], "{sample}");
        }
        // Two phase sets have no connection, and a set has none with a change without a phase.
        assert_eq!(texts(&gene, "a1 b1").len(), 2);
        assert_eq!(texts(&gene, "a1 1").len(), 2);
    }

    /// `D1270N` and `R74W` of `CFTR` are such changes. Most people with both have them on one copy.
    #[test]
    fn one_pair_of_names_is_not_settled_when_the_changes_can_stand_on_one_copy() {
        let gene = gene(&[("*1", ""), ("*2", "a"), ("*3", "b")]);
        let (naming, texts) = named(&gene, 2, "1 1", &[]);
        assert_eq!(texts, ["*2/*3"]);
        assert_eq!(
            (naming.apart.as_slice(), naming.is_settled()),
            (&[0, 1][..], false)
        );
        let (naming, texts) = named(&gene, 2, "a1 a2", &[]);
        assert_eq!(texts, ["*2/*3"]);
        assert_eq!((naming.apart.len(), naming.is_settled()), (0, true));
    }

    #[test]
    fn alleles_with_the_same_definition_both_fit() {
        let gene = gene(&[("*1", ""), ("*2", "a"), ("*3", "a")]);
        let (naming, texts) = named(&gene, 2, "1", &[]);
        assert_eq!(texts, ["*1/*2", "*1/*3"]);
        assert_eq!(naming.apart, [0; 0]);
    }

    #[test]
    fn a_place_without_data_leaves_alleles_open() {
        let gene = gene(&[("*1", ""), ("*2", "a"), ("*3", "b"), ("*4", "ac")]);
        let (naming, texts) = named(&gene, 2, "1 . 0", &[]);
        assert_eq!(texts, ["*1/*2"]);
        assert_eq!(
            (names(&gene, &naming.open), naming.unseen.clone()),
            ("*3".to_owned(), vec![1])
        );
        assert!(!naming.is_settled());
        let (naming, texts) = named(&gene, 2, "1 0 .", &[]);
        assert_eq!(texts, ["*1/*2"]);
        assert_eq!(names(&gene, &naming.open), "*4");
        // One copy with data and one without.
        let (naming, texts) = named(&gene, 2, "0 0-1 0", &[]);
        assert_eq!(
            (texts, names(&gene, &naming.open)),
            (vec!["*1/*1".to_owned()], "*3".to_owned())
        );
        let (naming, texts) = named(&gene, 2, "0 1-2 0", &[]);
        assert_eq!(texts, ["*1/*3"]);
        assert_eq!(
            (names(&gene, &naming.open), naming.is_settled()),
            ("*3".to_owned(), false)
        );
    }

    /// The only allele with a change has another change too, at a place without data. The name
    /// then needs that change.
    #[test]
    fn a_name_can_need_a_place_without_data() {
        let gene = gene(&[("*1", ""), ("*17", "ab")]);
        let (naming, texts) = named(&gene, 2, "1 .", &[]);
        assert_eq!(texts, ["*1/*17"]);
        assert_eq!(naming.fits[0].assumed, [1]);
        assert!(!naming.is_settled());
        assert_eq!(texts_of_both(&gene), ["*17/*17"]);
    }

    fn texts_of_both(gene: &Gene) -> Vec<String> {
        let (naming, texts) = named(gene, 2, "2 .", &[]);
        assert_eq!(naming.fits[0].assumed, [1]);
        texts
    }

    #[test]
    fn a_sample_without_data_has_no_name() {
        let gene = gene(&[
            ("*1", ""),
            ("*2", "a"),
            ("*5", "<structure>"),
            ("*6", "<missing>"),
        ]);
        let (naming, texts) = named(&gene, 2, ".", &[]);
        assert_eq!(texts, [""; 0]);
        assert_eq!(naming.unseen, [0]);
        assert_eq!(names(&gene, &naming.unchecked), "*5 *6");
        assert!(!naming.is_settled());
        assert_eq!(
            names(&gene, &named(&gene, 2, "0", &[]).0.unchecked),
            "*5 *6"
        );
        // Data for one copy is enough for a name.
        assert_eq!(named(&gene, 2, "1-2", &[]).1, ["*1/*2"]);
        assert_eq!(named(&gene, 2, "0-1", &[]).1, ["*1/*1"]);
    }

    #[test]
    fn a_combination_without_a_definition_has_a_name_and_a_change() {
        let gene = gene(&[("*1", ""), ("*2", "a"), ("*3", "bc")]);
        let (naming, texts) = named(&gene, 2, "a1 a1 0", &[]);
        assert_eq!(texts, ["*1/[*2 + g.101A>G]"]);
        assert_eq!(naming.fits[0].extras, [(Extra::Change(1), Side::Second)]);
        assert_eq!(named(&gene, 2, "a2 a1 0", &[]).1, ["[*1 + g.101A>G]/*2"]);
        assert_eq!(
            named(&gene, 2, "1 1 0", &[]).1,
            ["*1/*2, and g.101A>G on one copy"]
        );
        assert_eq!(named(&gene, 2, "0 1 0", &[]).1, ["[*1 + g.101A>G]/*1"]);
        assert_eq!(
            named(&gene, 2, "0 2 0", &[]).1,
            ["[*1 + g.101A>G]/[*1 + g.101A>G]"]
        );
        assert_eq!(named(&gene, 2, "0 2 1", &[]).1, ["[*1 + g.101A>G]/*3"]);
        // One copy has it, and the other one has no data.
        assert_eq!(
            named(&gene, 2, "1 1-2 0", &[]).1,
            ["*1/*2, and g.101A>G on one copy"]
        );
        // The two copies of an allele get their order once.
        assert_eq!(
            named(&gene, 2, "2 a1 a2", &[]).1,
            ["[*2 + g.101A>G]/[*2 + g.102A>G]"]
        );
        assert_eq!(named(&gene, 2, "2 a1 b1", &[]).1, ["*2/[*3 + g.100A>G]"]);
    }

    #[test]
    fn a_change_that_no_allele_has_stays_with_its_copy() {
        let gene = gene(&[("*1", ""), ("*2", "a")]);
        for (sample, stray_seen, expected) in [
            ("a2", "a2", "*1/[*2 + p.Gly42Arg]"),
            ("a2", "a1", "[*1 + p.Gly42Arg]/*2"),
            ("a1", "a1", "*1/[*2 + p.Gly42Arg]"),
            ("a1", "b1", "*1/*2, and p.Gly42Arg on one copy"),
            ("1", "1", "*1/*2, and p.Gly42Arg on one copy"),
            ("0", "1", "[*1 + p.Gly42Arg]/*1"),
            ("0", "a2", "[*1 + p.Gly42Arg]/*1"),
            ("1", "2", "[*1 + p.Gly42Arg]/[*2 + p.Gly42Arg]"),
            ("1", ".", "*1/*2"),
        ] {
            let strays = [stray("p.Gly42Arg", stray_seen)];
            assert_eq!(
                named(&gene, 2, sample, &strays).1,
                [expected],
                "{sample} {stray_seen}"
            );
        }
        let two = |one, two| [stray("p.Gly42Arg", one), stray("p.Ala7Val", two)];
        let texts = |strays: &[Stray]| named(&gene, 2, "0", strays).1;
        assert_eq!(
            texts(&two("a2", "a1")),
            ["[*1 + p.Gly42Arg]/[*1 + p.Ala7Val]"]
        );
        assert_eq!(
            texts(&two("a2", "a2")),
            ["[*1 + p.Gly42Arg + p.Ala7Val]/*1"]
        );
        assert_eq!(
            texts(&two("1", "1")),
            ["[*1 + p.Gly42Arg]/*1, and p.Ala7Val on one copy"]
        );
    }

    #[test]
    fn a_function_holds_only_for_the_allele_itself() {
        let gene = gene(&[("*1", ""), ("*2", "a")]);
        let functions = |sample, strays: &[Stray]| {
            let (naming, _) = named(&gene, 2, sample, strays);
            [0, 1].map(|copy| naming.fits[0].function(&gene, copy).map(str::to_owned))
        };
        let (one, two) = ("function of *1".to_owned(), "function of *2".to_owned());
        assert_eq!(functions("1", &[]), [Some(one.clone()), Some(two.clone())]);
        let one_side = [stray("p.Gly42Arg", "a2")];
        assert_eq!(functions("a2", &one_side), [Some(one), None]);
        assert_eq!(functions("a1", &one_side), [None, Some(two)]);
        assert_eq!(functions("1", &one_side), [None, None]);
        assert_eq!(functions("1", &[stray("p.Gly42Arg", "2")]), [None, None]);
        let mut silent = gene.clone();
        silent.alleles[0].function.clear();
        assert_eq!(
            named(&silent, 2, "0", &[]).0.fits[0].function(&silent, 0),
            None
        );
    }

    /// A definition can leave a change open, as `Y` for C or T in the tables of CPIC.
    /// hg38 has such a change in `G6PD`, and one in five people carries it.
    #[test]
    fn a_silent_change_keeps_the_function() {
        // b is silent, and only *4 has it.
        let mut gene = gene(&[("*1", ""), ("*2", "a"), ("*3", "c"), ("*4", "bc")]);
        gene.silent = vec![1];
        let functions = |sample, strays: &[Stray]| {
            let (naming, texts) = named(&gene, 2, sample, strays);
            let fit = &naming.fits[0];
            let known = [0, 1].map(|copy| fit.function(&gene, copy).is_some());
            (texts.join(" | "), known)
        };
        let changed = "[*1 + g.101A>G]";
        for (sample, name, known) in [
            ("0 2 0", format!("{changed}/{changed}"), [true, true]),
            ("0 1 0", format!("{changed}/*1"), [true, true]),
            ("a2 a2 0", "*1/[*2 + g.101A>G]".to_owned(), [true, true]),
            // A change of the protein still leaves the function open.
            (
                "a1 0 a1",
                "*1/[*2 + g.102A>G] | *1/[*3 + g.100A>G]".to_owned(),
                [true, false],
            ),
        ] {
            assert_eq!(functions(sample, &[]), (name, known), "{sample}");
        }
        let strays = [stray("p.Gly42Arg", "a2")];
        assert_eq!(functions("0 a2 0", &strays).1, [true, false]);
    }

    /// The alleles explain the changes of the protein first.
    #[test]
    fn a_silent_change_counts_less_than_another_one() {
        let mut gene = gene(&[("*1", ""), ("*2", "a"), ("*3", "b")]);
        assert_eq!(texts(&gene, "a1 a1").len(), 2);
        gene.silent = vec![1];
        assert_eq!(texts(&gene, "a1 a1"), ["*1/[*2 + g.101A>G]"]);
        assert_eq!(texts(&gene, "2 2"), ["[*2 + g.101A>G]/[*2 + g.101A>G]"]);
        // The two ways to put *2 and *3 on the haplotypes leave a different change.
        let mut gene = super::tests::gene(&[("*1", "d?"), ("*2", "ac?"), ("*3", "ab?")]);
        gene.silent = vec![1];
        assert_eq!(texts(&gene, "2 a1 a2 0"), ["*2/*3"]);
    }

    #[test]
    fn a_change_can_be_optional() {
        let gene = gene(&[("*1", ""), ("*2", "ab?"), ("*3", "b")]);
        assert_eq!(texts(&gene, "2 0"), ["*2/*2"]);
        assert_eq!(texts(&gene, "2 1"), ["*2/*2"]);
        assert_eq!(texts(&gene, "2 2"), ["*2/*2"]);
        assert_eq!(texts(&gene, "a1 a1"), ["*1/*2"]);
        assert_eq!(texts(&gene, "a1 a2"), ["*2/*3"]);
        assert_eq!(texts(&gene, "1 1"), ["*1/*2", "*2/*3"]);
        assert_eq!(texts(&gene, "0 2"), ["*3/*3"]);
        assert_eq!(texts(&gene, "1 2"), ["*2/*3"]);
        // It is no evidence for a missing place.
        assert!(named(&gene, 2, "0 0", &[]).0.is_settled());
        // Without a phase, it goes to the copy that can have it.
        let gene = super::tests::gene(&[("*1", ""), ("*2", "ab?"), ("*3", "c")]);
        assert_eq!(named(&gene, 2, "1 1 1", &[]).1, ["*2/*3"]);
    }

    #[test]
    fn a_gene_can_have_one_copy() {
        let gene = gene(&[("B", ""), ("A-", "ab"), ("A", "b")]);
        assert_eq!(named(&gene, 1, "0 0", &[]).1, ["B"]);
        assert_eq!(named(&gene, 1, "0 1", &[]).1, ["A"]);
        assert_eq!(named(&gene, 1, "1 1", &[]).1, ["A-"]);
        assert_eq!(named(&gene, 1, "1 0", &[]).1, ["[B + g.100A>G]"]);
        let (naming, texts) = named(&gene, 1, "0-1 1", &[stray("p.Gly42Arg", "1")]);
        assert_eq!(texts, ["[A + p.Gly42Arg]"]);
        assert_eq!(names(&gene, &naming.open), "A-");
        assert_eq!(naming.fits[0].function(&gene, 0), None);
    }

    /// A deleted gene or extra copies need more than small variants.
    #[test]
    fn another_number_of_copies_has_no_name() {
        let gene = gene(&[("*1", ""), ("*2", "a")]);
        for copies in [0, 3] {
            let (naming, texts) = named(&gene, copies, "1", &[]);
            assert_eq!((texts.len(), naming.is_settled()), (0, false));
        }
    }

    #[test]
    fn subvariants_have_numbers_after_a_point() {
        assert_eq!(main_name("*2.001"), Some("*2"));
        assert_eq!(main_name("*68+*4.013"), Some("*68+*4"));
        for name in ["*2", "*2.", "*2.A", "c.1905+1", "m.1555", "", "*2.1x"] {
            assert_eq!(main_name(name), None, "{name}");
        }
    }

    #[test]
    fn subvariants_tell_more_about_a_name() {
        let gene = gene(&[
            ("*1", ""),
            ("*1.001", ""),
            ("*1.002", "x"),
            ("*2", "a"),
            ("*2.001", "a"),
            ("*2.002", "ay"),
            ("*2.003", "axy"),
            ("*3", "b"),
        ]);
        let detail = |text: &str| {
            let seen = seen(text);
            let sample = Sample {
                copies: 2,
                seen: &seen,
                strays: &[],
            };
            let naming = name(&gene, sample);
            assert_eq!(naming.fits.len(), 1, "{text}");
            let main = naming.fits[0].text(&gene, &[]);
            let fits = subvariants(&gene, &naming.fits[0], sample);
            let texts: Vec<String> = fits.iter().map(|fit| fit.text(&gene, &[])).collect();
            (main, texts)
        };
        let of = |main: &str, texts: &[&str]| {
            let texts = texts.iter().map(|text| (*text).to_owned()).collect();
            (main.to_owned(), texts)
        };
        // The changes are a, b, x and y.
        assert_eq!(detail("0 0 0 0"), of("*1/*1", &["*1.001/*1.001"]));
        assert_eq!(detail("1 0 0 1"), of("*1/*2", &["*1.001/*2.002"]));
        assert_eq!(
            detail("1 0 1 1"),
            of("*1/*2", &["*1.001/*2.003", "*1.002/*2.002"])
        );
        assert_eq!(detail("a1 0 a2 a1"), of("*1/*2", &["*1.002/*2.002"]));
        // The table has no subvariants of `*3`.
        assert_eq!(detail("0 1 0 0"), of("*1/*3", &[]));
    }

    /// Some tables have a subvariant without its main allele.
    #[test]
    fn a_subvariant_without_a_main_allele_is_a_name() {
        let gene = gene(&[("*1", ""), ("*1.002", "b"), ("*2.001", "a")]);
        assert_eq!(texts(&gene, "1 0"), ["*1/*2.001"]);
        assert_eq!(texts(&gene, "0 1"), ["*1/*1"]);
    }
}
