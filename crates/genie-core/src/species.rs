//! The bases of other species on the reference, from the blocks of a multiple alignment. Each
//! species has a lane. A lane has what the species has on each base of the reference, or the counts
//! of bins of bases in wide views.

use std::collections::HashMap;

use crate::{Region, Strand};

/// No block has the species on this base of the reference.
pub const NONE: u8 = 0;
/// The species has no base on this base of the reference.
pub const GAP: u8 = b'-';
/// The species has bases here that do not align with the reference.
pub const APART: u8 = b'=';

/// What a sequence has in a block.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Bases<'a> {
    /// A letter or a `-` for each column of the block.
    Aligned(&'a [u8]),
    /// No bases between the blocks before and after.
    Gap,
    /// Bases that do not align.
    Apart,
}

/// A sequence of a block of a multiple alignment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Sequence<'a> {
    /// The species or its assembly, such as panTro6.
    pub species: &'a str,
    pub contig: &'a str,
    /// The first base on the strand of the sequence, from 0.
    pub start: u64,
    /// The number of bases in the block.
    pub size: u64,
    pub strand: Strand,
    /// The length of the contig.
    pub length: u64,
    pub bases: Bases<'a>,
}

/// A block of a multiple alignment. Its first sequence is the reference.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Block<'a> {
    pub reference: Sequence<'a>,
    pub others: Vec<Sequence<'a>>,
}

impl Block<'_> {
    /// The bases of the reference in the block.
    pub fn span(&self) -> Region {
        let start = self.reference.start;
        Region::between(start, start.saturating_add(self.reference.size))
    }
}

/// How many bases of the reference align with a species.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Share {
    /// The bases that align with a base of the species.
    pub aligned: u32,
    /// The bases that align with the same base.
    pub same: u32,
    /// The bases where the species has no base, or bases that do not align.
    pub gaps: u32,
}

/// The bases of a species in blocks that follow each other, with their place in the species.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Piece {
    /// The bases of the reference.
    pub span: Region,
    pub contig: String,
    /// The first base on the strand of the sequence, from 0.
    pub start: u64,
    pub size: u64,
    pub strand: Strand,
    /// The length of the contig.
    pub length: u64,
    /// True for bases that do not align with the reference.
    pub apart: bool,
}

/// The bases of one species on a region of the reference.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Lane {
    pub species: String,
    /// What the species has on each base of the region. Wide views have `bins` instead.
    pub cells: Vec<u8>,
    /// The counts of each bin of the region in wide views.
    pub bins: Vec<Share>,
    /// The bases of the species before a base of the reference that have no place on it, with
    /// their number.
    pub insertions: Vec<(u64, u32)>,
    pub pieces: Vec<Piece>,
}

/// The bases of other species on a region of the reference.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Comparison {
    pub region: Region,
    /// The number of bases in a bin. With 1, the lanes have cells and no bins.
    pub step: u64,
    /// The bases of the reference that the blocks give, and `NONE` outside of the blocks.
    pub reference: Vec<u8>,
    /// The lanes in the order of the species in the blocks.
    pub lanes: Vec<Lane>,
}

impl Comparison {
    /// The place of a base of the reference in the cells, when the lanes have cells.
    fn index(&self, position: u64) -> Option<usize> {
        let inside = self.step == 1 && self.region.contains(position);
        inside.then(|| (position - self.region.start()) as usize)
    }

    /// What a species has on a base of the reference, or `NONE`.
    pub fn cell(&self, lane: usize, position: u64) -> u8 {
        let cells = self.lanes.get(lane).map(|lane| &lane.cells);
        self.index(position)
            .zip(cells)
            .and_then(|(index, cells)| cells.get(index).copied())
            .unwrap_or(NONE)
    }

    /// True when a species has the same base as the reference on a base of the reference.
    pub fn same(&self, lane: usize, position: u64) -> bool {
        let base = self
            .index(position)
            .and_then(|index| self.reference.get(index));
        base.is_some_and(|base| alike(*base, self.cell(lane, position)))
    }

    /// How many bases of a part of the region align with a species. In wide views, the counts are
    /// those of the bins that touch the part.
    pub fn share(&self, lane: usize, span: Region) -> Share {
        let part = span
            .intersection(self.region)
            .filter(|part| !part.is_empty());
        let (Some(lane), Some(part)) = (self.lanes.get(lane), part) else {
            return Share::default();
        };
        let from = part.start() - self.region.start();
        let to = part.end() - self.region.start();
        let mut share = Share::default();
        if self.step > 1 {
            let (first, last) = (from / self.step, to.div_ceil(self.step));
            let bins = lane.bins.iter().skip(first as usize);
            for bin in bins.take((last - first) as usize) {
                share.aligned += bin.aligned;
                share.same += bin.same;
                share.gaps += bin.gaps;
            }
            return share;
        }
        let pairs = self.reference.iter().zip(&lane.cells);
        for (&base, &cell) in pairs.skip(from as usize).take((to - from) as usize) {
            share.add(base, cell);
        }
        share
    }

    /// The piece of a species that covers a base of the reference. When a base aligns there, it
    /// also gives the place of that base on the forward strand of the contig of the species.
    pub fn place(&self, lane: usize, position: u64) -> Option<(&Piece, Option<u64>)> {
        let cell = self.cell(lane, position);
        let lane = self.lanes.get(lane)?;
        let after = lane
            .pieces
            .partition_point(|piece| piece.span.start() <= position);
        let piece = lane.pieces.get(after.checked_sub(1)?)?;
        if !piece.span.contains(position) {
            return None;
        }
        if piece.apart || !cell.is_ascii_alphabetic() {
            return Some((piece, None));
        }
        let start = self.index(piece.span.start())?;
        let before = lane.cells.get(start..self.index(position)?)?;
        let letters = before.iter().filter(|cell| cell.is_ascii_alphabetic());
        let inserted: u64 = lane
            .insertions
            .iter()
            .filter(|(at, _)| *at > piece.span.start() && *at <= position)
            .map(|(_, count)| u64::from(*count))
            .sum();
        let base = piece.start + letters.count() as u64 + inserted;
        let base = match piece.strand {
            Strand::Reverse => piece.length.checked_sub(base.saturating_add(1)),
            Strand::Forward | Strand::Unknown => Some(base),
        };
        Some((piece, base))
    }
}

impl Share {
    /// Counts what a species has on a base of the reference.
    fn add(&mut self, base: u8, cell: u8) {
        if cell.is_ascii_alphabetic() {
            self.aligned += 1;
            self.same += u32::from(alike(base, cell));
        } else if cell != NONE {
            self.gaps += 1;
        }
    }
}

/// True for two letters of the same base. A small letter is the same base as its large letter.
fn alike(base: u8, cell: u8) -> bool {
    cell.is_ascii_alphabetic() && base.eq_ignore_ascii_case(&cell)
}

/// Puts the items of a list in a longer list that has most of them. A new item goes before the
/// next item that the longer list has, or else after the item before it.
pub fn merge<T: Clone + PartialEq>(known: &mut Vec<T>, found: &[T]) {
    for (at, item) in found.iter().enumerate() {
        if known.contains(item) {
            continue;
        }
        let place = |item: &T| known.iter().position(|other| other == item);
        let next = found[at + 1..].iter().find_map(place);
        let before = || found[..at].iter().rev().find_map(place).map(|at| at + 1);
        let to = next.or_else(before).unwrap_or(known.len());
        known.insert(to, item.clone());
    }
}

/// Adds an insertion before a base of the reference. Two insertions at one place are one.
fn insert(insertions: &mut Vec<(u64, u32)>, at: u64, count: u32) {
    match insertions.last_mut() {
        Some((last, known)) if *last == at => *known = known.saturating_add(count),
        _ => insertions.push((at, count)),
    }
}

/// What the builder knows of a lane besides its data.
#[derive(Debug, Clone, Copy, Default)]
struct Mark {
    /// The end of the last block of the lane. A later block that starts before it does not count.
    covered: u64,
    /// The number of the last block with aligned bases of the lane, from 1.
    block: usize,
}

/// Collects the lanes of the species from the blocks of a region.
#[derive(Debug)]
pub struct Builder {
    region: Region,
    step: u64,
    reference: Vec<u8>,
    lanes: Vec<Lane>,
    marks: Vec<Mark>,
    places: HashMap<String, usize>,
    /// The number of blocks.
    blocks: usize,
    /// The most species with aligned bases in one block.
    largest: usize,
    /// The lanes of the aligned sequences in their order, from the blocks that tell the order.
    orders: Vec<Vec<usize>>,
}

impl Builder {
    /// A builder for the lanes of a region, with cells for a step of 1 and bins for other steps.
    pub fn new(region: Region, step: u64) -> Self {
        let step = step.max(1);
        let reference = if step == 1 {
            vec![NONE; region.len() as usize]
        } else {
            Vec::new()
        };
        Self {
            region,
            step,
            reference,
            lanes: Vec::new(),
            marks: Vec::new(),
            places: HashMap::new(),
            blocks: 0,
            largest: 0,
            orders: Vec::new(),
        }
    }

    /// Adds the sequences of a block. The blocks come in the order of their starts.
    pub fn add(&mut self, block: &Block<'_>) {
        let Bases::Aligned(reference) = block.reference.bases else {
            return;
        };
        let span = block.span();
        let Some(shown) = span
            .intersection(self.region)
            .filter(|shown| !shown.is_empty())
        else {
            return;
        };
        if self.step == 1 {
            self.write_reference(reference, span, shown);
        }
        self.blocks += 1;
        let (mut order, mut new) = (Vec::new(), false);
        for sequence in &block.others {
            let lane = self.lane(sequence.species);
            let mark = &mut self.marks[lane];
            if matches!(sequence.bases, Bases::Aligned(_)) && mark.block != self.blocks {
                new |= mark.block == 0;
                mark.block = self.blocks;
                order.push(lane);
            }
            if mark.covered > span.start() {
                continue;
            }
            mark.covered = span.end();
            match sequence.bases {
                Bases::Aligned(bases) if self.step == 1 => {
                    self.align(lane, sequence, (reference, bases), (span, shown));
                }
                Bases::Aligned(bases) => self.count(lane, (reference, bases), (span, shown)),
                Bases::Gap => self.fill(lane, shown, GAP),
                Bases::Apart => {
                    self.fill(lane, shown, APART);
                    if self.step == 1 {
                        let piece = piece(sequence, shown, (sequence.start, sequence.size));
                        self.lanes[lane].pieces.push(piece);
                    }
                }
            }
        }
        if new || order.len() > self.largest {
            self.largest = self.largest.max(order.len());
            self.orders.push(order);
        }
    }

    /// The lane of a species, which is new when no block before had the species.
    fn lane(&mut self, species: &str) -> usize {
        if let Some(&lane) = self.places.get(species) {
            return lane;
        }
        let (cells, bins) = if self.step == 1 {
            (self.region.len(), 0)
        } else {
            (0, self.region.len().div_ceil(self.step))
        };
        self.lanes.push(Lane {
            species: species.to_owned(),
            cells: vec![NONE; cells as usize],
            bins: vec![Share::default(); bins as usize],
            ..Lane::default()
        });
        self.marks.push(Mark::default());
        self.places.insert(species.to_owned(), self.lanes.len() - 1);
        self.lanes.len() - 1
    }

    /// Writes the bases of the reference in a block that no block before has.
    fn write_reference(&mut self, reference: &[u8], span: Region, shown: Region) {
        let skipped = (shown.start() - span.start()) as usize;
        let from = (shown.start() - self.region.start()) as usize;
        let bases = reference.iter().filter(|base| **base != GAP).skip(skipped);
        let cells = &mut self.reference[from..from + shown.len() as usize];
        for (cell, base) in cells.iter_mut().zip(bases) {
            if *cell == NONE {
                *cell = *base;
            }
        }
    }

    /// Writes the bases of an aligned sequence, its insertions and its piece.
    fn align(
        &mut self,
        lane: usize,
        sequence: &Sequence<'_>,
        (reference, bases): (&[u8], &[u8]),
        (span, shown): (Region, Region),
    ) {
        let lane = &mut self.lanes[lane];
        // The place on the reference, the bases of the species before it, and those of them that
        // come after the last base of the reference.
        let (mut at, mut own, mut inserted) = (span.start(), 0_u64, 0_u32);
        // The bases of the species before the shown part, and the insertion before the block.
        let mut first = None;
        for (&base, &other) in reference.iter().zip(bases) {
            if base == GAP {
                if other != GAP {
                    own += 1;
                    inserted = inserted.saturating_add(1);
                }
                continue;
            }
            if at >= shown.end() {
                break;
            }
            if at >= shown.start() {
                let head = if at == span.start() { inserted } else { 0 };
                first.get_or_insert((own, u64::from(head)));
                if inserted > 0 && (head > 0 || at > shown.start()) {
                    insert(&mut lane.insertions, at, inserted);
                }
                lane.cells[(at - self.region.start()) as usize] = other;
            }
            inserted = 0;
            own += u64::from(other != GAP);
            at += 1;
        }
        let Some((before, head)) = first else {
            return;
        };
        if inserted > 0 {
            insert(&mut lane.insertions, at, inserted);
        }
        let start = sequence.start.saturating_add(before);
        let size = own - before;
        if let Some(last) = lane.pieces.last_mut() {
            let follows = !last.apart
                && last.contig == sequence.contig
                && last.strand == sequence.strand
                && last.span.end() == shown.start()
                && last.start.checked_add(last.size + head) == Some(start);
            if follows {
                last.span = Region::between(last.span.start(), shown.end());
                last.size += head + size;
                return;
            }
        }
        lane.pieces.push(piece(sequence, shown, (start, size)));
    }

    /// Counts the bases of an aligned sequence in the bins of a wide view.
    fn count(
        &mut self,
        lane: usize,
        (reference, bases): (&[u8], &[u8]),
        (span, shown): (Region, Region),
    ) {
        let bins = &mut self.lanes[lane].bins;
        let mut at = span.start();
        for (&base, &other) in reference.iter().zip(bases) {
            if base == GAP {
                continue;
            }
            if at >= shown.end() {
                break;
            }
            if at >= shown.start() {
                let bin = (at - self.region.start()) / self.step;
                bins[bin as usize].add(base, other);
            }
            at += 1;
        }
    }

    /// Gives all bases of a part of the region the same cell, or counts them as gaps in bins.
    fn fill(&mut self, lane: usize, shown: Region, cell: u8) {
        let lane = &mut self.lanes[lane];
        let from = shown.start() - self.region.start();
        let to = shown.end() - self.region.start();
        if self.step == 1 {
            lane.cells[from as usize..to as usize].fill(cell);
            return;
        }
        for place in from / self.step..to.div_ceil(self.step) {
            let start = from.max(place * self.step);
            let end = to.min((place + 1) * self.step);
            let bin = &mut lane.bins[place as usize];
            let size = u32::try_from(end - start).unwrap_or(u32::MAX);
            bin.gaps = bin.gaps.saturating_add(size);
        }
    }

    /// The lanes in the order of the species in the blocks. The block with the most species gives
    /// most of the order. The other blocks give the places of the species that it does not have.
    pub fn finish(self) -> Comparison {
        let mut orders = self.orders;
        orders.sort_by_key(|order| std::cmp::Reverse(order.len()));
        let mut known = vec![false; self.lanes.len()];
        let mut order = Vec::with_capacity(self.lanes.len());
        for found in &orders {
            if found.iter().any(|lane| !known[*lane]) {
                merge(&mut order, found);
                for lane in found {
                    known[*lane] = true;
                }
            }
        }
        // Species without aligned bases here come last.
        order.extend((0..known.len()).filter(|lane| !known[*lane]));
        let mut lanes: Vec<Option<Lane>> = self.lanes.into_iter().map(Some).collect();
        Comparison {
            region: self.region,
            step: self.step,
            reference: self.reference,
            lanes: order
                .into_iter()
                .filter_map(|lane| lanes.get_mut(lane)?.take())
                .collect(),
        }
    }
}

/// The piece of a sequence on a part of the reference, from its first base and its size there.
fn piece(sequence: &Sequence<'_>, span: Region, (start, size): (u64, u64)) -> Piece {
    Piece {
        span,
        contig: sequence.contig.to_owned(),
        start,
        size,
        strand: sequence.strand,
        length: sequence.length,
        apart: sequence.bases == Bases::Apart,
    }
}
#[cfg(test)]
mod tests {
    use super::{APART, Bases, Block, Builder, Comparison, GAP, NONE, Sequence, Share, merge};
    use crate::{Region, Strand};

    /// A sequence with as many bases as its text has letters.
    fn sequence<'a>(
        (species, contig): (&'a str, &'a str),
        start: u64,
        (strand, length): (Strand, u64),
        text: &'a str,
    ) -> Sequence<'a> {
        Sequence {
            species,
            contig,
            start,
            size: text.bytes().filter(|base| *base != b'-').count() as u64,
            strand,
            length,
            bases: Bases::Aligned(text.as_bytes()),
        }
    }

    fn human(start: u64, text: &str) -> Sequence<'_> {
        sequence(("hg38", "chr7"), start, (Strand::Forward, 1_000), text)
    }

    fn other<'a>(species: &'a str, start: u64, text: &'a str) -> Sequence<'a> {
        sequence((species, "chr1"), start, (Strand::Forward, 5_000), text)
    }

    fn built(region: (u64, u64), step: u64, blocks: &[Block<'_>]) -> Comparison {
        let mut builder = Builder::new(Region::between(region.0, region.1), step);
        for block in blocks {
            builder.add(block);
        }
        builder.finish()
    }

    fn names(comparison: &Comparison) -> Vec<&str> {
        comparison
            .lanes
            .iter()
            .map(|lane| lane.species.as_str())
            .collect()
    }

    fn cells(comparison: &Comparison, lane: usize) -> String {
        comparison.lanes[lane]
            .cells
            .iter()
            .map(|cell| {
                if *cell == NONE {
                    ' '
                } else {
                    char::from(*cell)
                }
            })
            .collect()
    }

    /// Four species on ten bases of the reference, as a MAF block has them.
    fn block() -> Block<'static> {
        Block {
            reference: human(100, "ACG--TACGTAC"),
            others: vec![
                other("panTro6", 40, "ACG--TACGTAC"),
                other("rheMac10", 7, "ACA--TAC--AC"),
                other("mm39", 900, "-cGTTTA-GTACGG"),
            ],
        }
    }

    #[test]
    fn lanes_have_the_base_of_each_species_on_each_base_of_the_reference() {
        let mut short = block();
        short.others[2] = other("mm39", 900, "-cGTTTA-GTAC");
        let found = built((98, 112), 1, &[short]);
        assert_eq!(names(&found), ["panTro6", "rheMac10", "mm39"]);
        assert_eq!(found.reference, b"\0\0ACGTACGTAC\0\0");
        assert_eq!(cells(&found, 0), "  ACGTACGTAC  ");
        assert_eq!(cells(&found, 1), "  ACATAC--AC  ");
        assert_eq!(cells(&found, 2), "  -cGTA-GTAC  ");
        assert_eq!(found.lanes[0].insertions, []);
        assert_eq!(found.lanes[2].insertions, [(103, 2)]);
        assert_eq!((found.cell(1, 102), found.same(1, 102)), (b'A', false));
        assert_eq!((found.cell(2, 101), found.same(2, 101)), (b'c', true));
        assert_eq!((found.cell(2, 100), found.same(2, 100)), (GAP, false));
        assert_eq!((found.cell(2, 98), found.cell(2, 500)), (NONE, NONE));
        assert_eq!((found.cell(9, 100), found.same(9, 100)), (NONE, false));
    }

    /// A damaged block can have sequences of other lengths. The bases without a partner do not
    /// count, and nothing panics.
    #[test]
    fn sequences_of_another_length_stop_at_the_shorter_one() {
        let found = built((98, 112), 1, &[block()]);
        assert_eq!(cells(&found, 2), "  -cGTA-GTAC  ");
        let empty = Block {
            reference: human(u64::MAX - 2, "ACGTACGT"),
            others: vec![other("mm39", u64::MAX, "ACGTACGT")],
        };
        let far = Region::between(u64::MAX - 10, u64::MAX);
        let mut builder = Builder::new(far, 1);
        builder.add(&empty);
        assert_eq!(cells(&builder.finish(), 0), "        AC");
    }

    #[test]
    fn a_region_cuts_the_blocks_and_keeps_the_places_of_the_species() {
        let mut tail = block();
        tail.others[2] = other("mm39", 900, "-cGTTTA-GTAC");
        let found = built((104, 107), 1, &[tail]);
        assert_eq!(found.reference, b"ACG");
        assert_eq!(
            (cells(&found, 0), cells(&found, 1), cells(&found, 2)),
            ("ACG".to_owned(), "AC-".to_owned(), "A-G".to_owned())
        );
        assert_eq!(found.lanes[2].insertions, []);
        let place = |lane, position| {
            let (piece, base) = found.place(lane, position)?;
            Some((piece.span, piece.start, piece.size, base))
        };
        let span = Region::between(104, 107);
        assert_eq!(place(0, 105), Some((span, 44, 3, Some(45))));
        // The mouse has c, G, the inserted TT and T before the A on base 104.
        assert_eq!(place(2, 104), Some((span, 905, 2, Some(905))));
        assert_eq!(place(2, 105), Some((span, 905, 2, None)));
        assert_eq!(place(2, 106), Some((span, 905, 2, Some(906))));
        assert_eq!(place(2, 107), None);
        assert_eq!(place(7, 105), None);
    }

    #[test]
    fn places_count_insertions_and_follow_the_reverse_strand() {
        let blocks = [
            Block {
                reference: human(10, "AC--GT"),
                others: vec![sequence(
                    ("mm39", "chr2"),
                    100,
                    (Strand::Reverse, 1_000),
                    "ACTTGT",
                )],
            },
            Block {
                reference: human(14, "-AAA"),
                others: vec![sequence(
                    ("mm39", "chr2"),
                    106,
                    (Strand::Reverse, 1_000),
                    "GAA-",
                )],
            },
        ];
        let found = built((0, 20), 1, &blocks);
        assert_eq!(found.lanes[0].insertions, [(12, 2), (14, 1)]);
        // The two blocks follow each other in both species, so they are one piece.
        assert_eq!(found.lanes[0].pieces.len(), 1);
        let base = |position| found.place(0, position).and_then(|(_, base)| base);
        assert_eq!(base(10), Some(899));
        assert_eq!(base(11), Some(898));
        assert_eq!(base(12), Some(895));
        assert_eq!(base(13), Some(894));
        assert_eq!(base(14), Some(892));
        assert_eq!(base(16), None);
    }

    #[test]
    fn blocks_without_bases_of_a_species_show_gaps_or_bases_that_do_not_align() {
        let mut deleted = other("panTro6", 50, "");
        deleted.bases = Bases::Gap;
        let mut apart = other("mm39", 60, "");
        (apart.bases, apart.size) = (Bases::Apart, 13);
        let block = Block {
            reference: human(4, "ACGT"),
            others: vec![other("rheMac10", 0, "ACGT"), deleted, apart],
        };
        let found = built((0, 10), 1, &[block]);
        assert_eq!(names(&found), ["rheMac10", "panTro6", "mm39"]);
        assert_eq!(cells(&found, 1), "    ----  ");
        assert_eq!(cells(&found, 2), "    ====  ");
        assert_eq!(found.cell(2, 4), APART);
        let (piece, base) = found.place(2, 5).unwrap();
        assert_eq!((piece.apart, piece.start, piece.size), (true, 60, 13));
        assert_eq!(base, None);
        assert_eq!(found.place(1, 5), None);
    }

    /// Files with duplicated bases can have a species more than one time on a base of the
    /// reference. The first sequence counts.
    #[test]
    fn the_first_sequence_of_a_species_counts() {
        let twice = Block {
            reference: human(0, "ACGT"),
            others: vec![other("mm39", 0, "ACGT"), other("mm39", 800, "TTTT")],
        };
        let again = Block {
            reference: human(2, "GTAA"),
            others: vec![other("mm39", 700, "CCCC"), other("rn7", 5, "GTAA")],
        };
        let found = built((0, 6), 1, &[twice.clone(), again.clone()]);
        assert_eq!(names(&found), ["mm39", "rn7"]);
        assert_eq!(cells(&found, 0), "ACGT  ");
        assert_eq!(cells(&found, 1), "  GTAA");
        let wide = built((0, 8), 4, &[twice, again]);
        assert_eq!(
            wide.lanes[0].bins[0],
            Share {
                aligned: 4,
                same: 4,
                gaps: 0
            }
        );
    }

    #[test]
    fn wide_views_count_the_bases_of_each_bin() {
        let mut short = block();
        short.others[2] = other("mm39", 900, "-cGTTTA-GTAC");
        let found = built((96, 116), 4, &[short]);
        assert_eq!((found.step, found.lanes[0].cells.len()), (4, 0));
        assert_eq!(found.reference, [] as [u8; 0]);
        let share = |aligned, same, gaps| Share {
            aligned,
            same,
            gaps,
        };
        let empty = Share::default();
        assert_eq!(
            found.lanes[1].bins,
            [empty, share(4, 3, 0), share(2, 2, 2), share(2, 2, 0), empty]
        );
        assert_eq!(
            found.lanes[2].bins,
            [empty, share(3, 3, 1), share(3, 3, 1), share(2, 2, 0), empty]
        );
        assert_eq!(
            (found.lanes[2].insertions.len(), found.place(0, 101)),
            (0, None)
        );
        assert_eq!(
            found.share(1, Region::between(101, 106)),
            share(6, 5, 2),
            "the two bins that the part touches"
        );
    }

    #[test]
    fn shares_count_a_part_of_the_region() {
        let mut short = block();
        short.others[2] = other("mm39", 900, "-cGTTTA-GTAC");
        let found = built((98, 112), 1, &[short]);
        let share = |lane, start, end| {
            let found = found.share(lane, Region::between(start, end));
            (found.aligned, found.same, found.gaps)
        };
        assert_eq!(share(1, 98, 112), (8, 7, 2));
        assert_eq!(share(2, 100, 103), (2, 2, 1));
        assert_eq!(share(2, 0, 99), (0, 0, 0));
        assert_eq!(share(5, 100, 103), (0, 0, 0));
    }

    /// Each block can miss some species, so the order of the lanes comes from all blocks.
    #[test]
    fn lanes_follow_the_order_of_the_species_in_the_blocks() {
        let with = |start: u64, species: &[&'static str]| Block {
            reference: human(start, "AC"),
            others: species.iter().map(|name| other(name, 0, "AC")).collect(),
        };
        let found = built(
            (0, 8),
            1,
            &[
                with(0, &["mm39", "danRer11"]),
                with(2, &["ponAbe3", "mm39"]),
                with(4, &["panTro6", "ponAbe3", "galGal6", "danRer11"]),
                with(6, &["xenTro9"]),
            ],
        );
        assert_eq!(
            names(&found),
            [
                "panTro6", "ponAbe3", "galGal6", "mm39", "danRer11", "xenTro9"
            ]
        );
        assert_eq!(cells(&found, 3), "ACAC    ");
    }

    #[test]
    fn merged_lists_keep_the_order_of_both() {
        let merged = |known: &str, found: &str| {
            let mut known: Vec<char> = known.chars().collect();
            let found: Vec<char> = found.chars().collect();
            merge(&mut known, &found);
            known.into_iter().collect::<String>()
        };
        assert_eq!(merged("ACE", "ABCDE"), "ABCDE");
        assert_eq!(merged("ACE", "AB"), "ABCE");
        assert_eq!(merged("ACE", "XC"), "AXCE");
        assert_eq!(merged("ACE", "Z"), "ACEZ");
        assert_eq!(merged("", "AB"), "AB");
        assert_eq!(merged("AC", "CA"), "AC");
    }
}
