//! The blocks around a gene and its pseudogene, and the blocks of a read.

use std::collections::{BTreeMap, HashMap};

use super::copy::aligned;
use crate::Region;
use crate::calling::Reference;
use crate::consensus::Step;

/// The bases of a word that finds the block of a read.
const WORD: usize = 15;
/// The most bases that a gap can have in one piece of a block.
const NEAR: usize = 80;
/// The fewest words and bases of a piece.
const LEAST_HITS: usize = 20;
const LEAST_SPAN: usize = 150;
/// The fewest words for each base of a piece, and the least share of the most words that a piece of
/// the read has. Another gene of the family has some words of the gene, but few.
const LEAST_DENSITY: f64 = 0.04;
const LEAST_SHARE: f64 = 0.25;
/// The most bases between two pieces of one block that a read has around a long insertion, and the
/// most bases of the block that both can have.
const LONGEST: usize = 3_000;
const OVERLAP: usize = 100;
/// The cost of a wrong base in the alignment of the pseudogene to the gene.
const DIFFERENCE: u32 = 2;

/// The blocks of a chromosome around the gene, from left to right.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(super) enum Block {
    Left,
    /// A repeat stands before the gene and before the pseudogene.
    Repeat,
    /// The gene or the pseudogene.
    Gene,
    /// The bases after the gene.
    After,
    /// The bases between the repeat and the pseudogene.
    Spacer,
    Right,
}

const BLOCKS: [Block; 6] = [
    Block::Left,
    Block::Repeat,
    Block::Gene,
    Block::After,
    Block::Spacer,
    Block::Right,
];

impl Block {
    /// Whether a chromosome can have the next block directly after this one.
    pub(super) fn precedes(self, next: Self) -> bool {
        matches!(
            (self, next),
            (Self::Left | Self::After, Self::Repeat)
                | (Self::Repeat, Self::Gene | Self::Spacer)
                | (Self::Spacer, Self::Gene)
                | (Self::Gene, Self::After | Self::Right)
        )
    }
}

/// The places of the blocks on a genome. Each block starts where the one before it ends.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Places {
    /// The left end of the left side.
    pub start: u64,
    pub repeat: u64,
    pub gene: u64,
    pub after: u64,
    pub second_repeat: u64,
    pub spacer: u64,
    pub pseudogene: u64,
    pub right: u64,
    /// The right end of the right side.
    pub end: u64,
}

impl Places {
    /// The bases that a read must overlap to say something about the copies.
    pub fn region(&self) -> Region {
        Region::between(self.start, self.end)
    }

    fn of(&self, block: Block) -> Region {
        let (from, to) = match block {
            Block::Left => (self.start, self.repeat),
            Block::Repeat => (self.repeat, self.gene),
            Block::Gene => (self.gene, self.after),
            Block::After => (self.after, self.second_repeat),
            Block::Spacer => (self.spacer, self.pseudogene),
            Block::Right => (self.right, self.end),
        };
        Region::between(from, to)
    }

    pub(super) fn size(&self, block: Block) -> usize {
        self.of(block).len() as usize
    }

    /// The block at a position, and the place in it. `same` has the place in the gene of each base
    /// of the pseudogene.
    fn find(&self, position: u64, same: &[usize]) -> Option<(Block, usize)> {
        if (self.second_repeat..self.spacer).contains(&position) {
            return Some((Block::Repeat, (position - self.second_repeat) as usize));
        }
        if (self.pseudogene..self.right).contains(&position) {
            return Some((Block::Gene, same[(position - self.pseudogene) as usize]));
        }
        let is_in = |block: &Block| self.of(*block).contains(position);
        let block = BLOCKS.into_iter().find(is_in)?;
        Some((block, (position - self.of(block).start()) as usize))
    }
}

/// A block, or a part of it, in a read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Piece {
    pub(super) block: Block,
    /// The ends in the read.
    pub(super) read: (usize, usize),
    /// The ends in the block.
    pub(super) place: (usize, usize),
    /// The words of the block in the piece, or in its first part.
    hits: usize,
}

impl Piece {
    fn density(&self) -> f64 {
        self.hits as f64 / (self.read.1 - self.read.0) as f64
    }

    /// Whether the next piece is another part of the same block, after an insertion or a gap.
    fn goes_on(&self, next: &Self) -> bool {
        self.block == next.block
            && next.place.0 + OVERLAP > self.place.1
            && next.read.0 < self.read.1 + LONGEST
    }
}

/// The alignment of the pseudogene to the gene.
pub(super) fn steps(gene: &[u8], pseudogene: &[u8]) -> Option<Vec<Step>> {
    aligned(gene, pseudogene, |_, _| DIFFERENCE)
}

/// A base that differs between the gene and the pseudogene.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Difference {
    /// The place in the gene.
    pub(super) place: usize,
    pub(super) own: u8,
    pub(super) other: u8,
}

/// The words of the blocks that stand nowhere else.
pub(super) struct Index {
    words: HashMap<u32, (Block, usize)>,
    pub(super) differences: Vec<Difference>,
    /// The bases of the gene and of the block after it.
    pub(super) unit: Vec<u8>,
    /// The same with the bases of the pseudogene at the differences.
    pub(super) other: Vec<u8>,
    /// The bases of all blocks.
    size: usize,
}

/// The words of a sequence with their places.
fn words(bases: &[u8]) -> impl Iterator<Item = (usize, u32)> {
    let (mut word, mut size) = (0_u32, 0_usize);
    bases.iter().enumerate().filter_map(move |(place, base)| {
        let Some(code) = b"ACGT".iter().position(|one| one == base) else {
            size = 0;
            return None;
        };
        word = ((word << 2) + code as u32) & ((1 << (2 * WORD)) - 1);
        size += 1;
        (size >= WORD).then(|| (place + 1 - WORD, word))
    })
}

impl Index {
    /// Nothing when the bases do not have all of the blocks.
    pub(super) fn new(genome: &Reference<'_>, places: &Places) -> Option<Self> {
        let text = |from, to| Some(genome.text(from, to)?.into_bytes());
        let unit = text(places.gene, places.second_repeat)?;
        let pseudogene = text(places.pseudogene, places.right)?;
        text(places.start, places.end)?;
        let gene = &unit[..places.size(Block::Gene)];
        let mut other = unit.clone();
        let (mut same, mut differences) = (Vec::new(), Vec::new());
        let mut place = 0;
        for step in steps(gene, &pseudogene)? {
            if step != Step::Missing {
                let base = pseudogene[same.len()];
                if step == Step::Pair && gene[place] != base {
                    let own = gene[place];
                    differences.push(Difference {
                        place,
                        own,
                        other: base,
                    });
                    other[place] = base;
                }
                same.push(place);
            }
            place += usize::from(step != Step::Extra);
        }
        let bases = genome.bases.to_ascii_uppercase();
        let mut all: HashMap<u32, Option<(Block, usize)>> = HashMap::new();
        for (place, word) in words(&bases) {
            // A word belongs to a block when its two ends do.
            let first = genome.start + place as u64;
            let ends = [first, first + WORD as u64 - 1].map(|end| places.find(end, &same));
            let found = match ends {
                [Some(one), Some(two)] if one.0 == two.0 => Some(one),
                _ => None,
            };
            let is_same = |known: Option<(Block, usize)>| {
                known.zip(found).is_some_and(|(known, found)| {
                    known.0 == found.0 && known.1.abs_diff(found.1) <= 2
                })
            };
            all.entry(word)
                .and_modify(|known| *known = known.filter(|_| is_same(*known)))
                .or_insert(found);
        }
        let words = all.into_iter();
        Some(Self {
            words: words
                .filter_map(|(word, place)| Some((word, place?)))
                .collect(),
            differences,
            unit,
            other,
            size: places.region().len() as usize,
        })
    }

    /// The blocks of a read, from left to right.
    pub(super) fn pieces(&self, bases: &[u8]) -> Vec<Piece> {
        let mut hits: BTreeMap<Block, Vec<(usize, usize, usize)>> = BTreeMap::new();
        for (at, word) in words(&bases.to_ascii_uppercase()) {
            if let Some((block, place)) = self.words.get(&word) {
                let shift = at + self.size - *place;
                hits.entry(*block).or_default().push((shift, at, *place));
            }
        }
        let mut found = Vec::new();
        for (block, mut hits) in hits {
            hits.sort_unstable();
            for part in hits.chunk_by(|one, two| two.0 - one.0 <= NEAR) {
                found.extend(piece(block, part));
            }
        }
        let most = found.iter().map(Piece::density).fold(0.0, f64::max);
        let least = (most * LEAST_SHARE).max(LEAST_DENSITY);
        found.retain(|piece| piece.density() >= least);
        found.sort_unstable_by_key(|piece| piece.read);
        let mut joined: Vec<Piece> = Vec::new();
        for piece in found {
            match joined.last_mut() {
                Some(open) if open.goes_on(&piece) => {
                    open.read.1 = piece.read.1;
                    open.place.1 = piece.place.1;
                }
                _ => joined.push(piece),
            }
        }
        joined
    }
}

/// The piece of a block from its words, each with its shift, its place in the read and its place in
/// the block. Nothing for too few words.
fn piece(block: Block, hits: &[(usize, usize, usize)]) -> Option<Piece> {
    let (_, first, from) = hits.iter().min_by_key(|(_, at, _)| *at)?;
    let (_, last, to) = hits.iter().max_by_key(|(_, at, _)| *at)?;
    let is_long = hits.len() >= LEAST_HITS && last - first >= LEAST_SPAN && to > from;
    is_long.then_some(Piece {
        block,
        read: (*first, last + WORD),
        place: (*from, to + WORD),
        hits: hits.len(),
    })
}

#[cfg(test)]
mod tests {
    use super::super::made::{APART, FIRST, GENE, Made, turned};
    use super::{BLOCKS, Block, Difference, Index, Piece, piece, words};
    use crate::calling::Reference;

    fn index(made: &Made) -> Index {
        let (bases, start) = made.genome();
        Index::new(&Reference { bases, start }, &made.places).unwrap()
    }

    /// The pieces of a read as text: the block and its ends in the read and in the block.
    fn texts(pieces: &[Piece]) -> Vec<String> {
        let text = |piece: &Piece| {
            let ((first, last), (from, to)) = (piece.read, piece.place);
            format!("{:?} {first}-{last} {from}-{to}", piece.block)
        };
        pieces.iter().map(text).collect()
    }

    #[test]
    fn words_have_the_places_of_their_first_bases() {
        let all = |bases: &[u8]| words(bases).collect::<Vec<_>>();
        assert_eq!(all(b"AAAAAAAAAAAAAA"), []);
        assert_eq!(all(b"AAAAAAAAAAAAACG"), [(0, 0b0110)]);
        assert_eq!(
            all(b"CAAAAAAAAAAAAACGT"),
            [(0, (1 << 28) + 1), (1, 0b0110), (2, 0b01_1011)]
        );
        // No word goes over an unknown base.
        assert_eq!(
            all(b"AAAAAAAAAAAAACNAAAAAAAAAAAAAACG"),
            [(15, 1), (16, 0b0110)]
        );
    }

    #[test]
    fn the_differences_are_the_places_with_another_base() {
        let made = Made::new();
        let index = index(&made);
        let expected = (FIRST..GENE).step_by(APART).map(|place| Difference {
            place,
            own: made.gene[place],
            other: turned(made.gene[place]),
        });
        assert_eq!(index.differences, expected.collect::<Vec<_>>());
        assert_eq!(index.unit.len(), GENE + 500);
        assert_eq!(index.unit[..GENE], made.gene[..]);
        for (place, (own, other)) in index.unit.iter().zip(&index.other).enumerate() {
            let is_known = (FIRST..GENE).step_by(APART).any(|known| known == place);
            assert_eq!(own != other, is_known, "place {place}");
        }
    }

    #[test]
    fn a_chromosome_has_all_blocks() {
        let made = Made::new();
        let usual = made.usual(&[(&made.gene, false)]);
        let index = index(&made);
        let all = [
            "Left 3000-3600 0-600",
            "Repeat 3600-4000 0-400",
            "Gene 4000-5500 0-1500",
            "After 5500-6000 0-500",
            "Repeat 6000-6400 0-400",
            "Spacer 6400-6700 0-300",
            "Gene 6700-8199 0-1500",
            "Right 8199-8899 0-700",
        ];
        assert_eq!(texts(&index.pieces(&usual)), all);
        assert_eq!(texts(&index.pieces(&usual.to_ascii_lowercase())), all);
        let part = index.pieces(&usual[4_100..5_600]);
        assert_eq!(texts(&part), ["Gene 0-1400 100-1500"]);
        // The parts of the genome outside of the places have no blocks.
        assert_eq!(index.pieces(&usual[..3_000]), []);
    }

    #[test]
    fn a_gap_does_not_cut_a_block() {
        let made = Made::new();
        let index = index(&made);
        let gene = &made.gene;
        let far = &made.genome[..700];
        let more = [&gene[..600], far, &gene[600..]].concat();
        assert_eq!(texts(&index.pieces(&more)), ["Gene 0-2200 0-1500"]);
        let less = [&gene[..600], &gene[900..]].concat();
        assert_eq!(texts(&index.pieces(&less)), ["Gene 0-1200 0-1500"]);
        // A part of the block that comes twice is two pieces.
        let twice = [&gene[..900], &gene[600..]].concat();
        assert_eq!(
            texts(&index.pieces(&twice)),
            ["Gene 0-900 0-900", "Gene 900-1800 600-1500"]
        );
    }

    #[test]
    fn pieces_go_on_after_a_gap() {
        let piece = |read, place| Piece {
            block: Block::Gene,
            read,
            place,
            hits: 100,
        };
        let one = piece((0, 1_000), (0, 1_000));
        assert!(one.goes_on(&piece((3_999, 5_000), (1_000, 2_000))));
        assert!(!one.goes_on(&piece((4_000, 5_000), (1_000, 2_000))));
        assert!(one.goes_on(&piece((1_000, 2_000), (901, 2_000))));
        assert!(!one.goes_on(&piece((1_000, 2_000), (900, 2_000))));
        let other = Piece {
            block: Block::Right,
            ..piece((1_000, 2_000), (1_000, 2_000))
        };
        assert!(!one.goes_on(&other));
    }

    #[test]
    fn a_piece_has_enough_words() {
        let hits = |count: usize, step: usize| {
            let hits = (0..count).map(|hit| (0, 10 + hit * step, 30 + hit * step));
            hits.collect::<Vec<_>>()
        };
        let found = piece(Block::Left, &hits(20, 8)).unwrap();
        assert_eq!(texts(&[found]), ["Left 10-177 30-197"]);
        assert_eq!(found.hits, 20);
        assert!((found.density() - 20.0 / 167.0).abs() < 1e-9);
        assert_eq!(piece(Block::Left, &hits(19, 8)), None);
        assert_eq!(piece(Block::Left, &hits(20, 7)), None);
        assert!(piece(Block::Left, &hits(151, 1)).is_some());
        assert_eq!(piece(Block::Left, &hits(150, 1)), None);
        // The words go to the left in the block.
        let turned = (0..151).map(|hit| (0, hit, 500 - hit));
        assert_eq!(piece(Block::Left, &turned.collect::<Vec<_>>()), None);
        let one_place = (0..151).map(|hit| (0, hit, 500));
        assert_eq!(piece(Block::Left, &one_place.collect::<Vec<_>>()), None);

        assert_eq!(piece(Block::Left, &[]), None);
    }

    #[test]
    fn each_block_has_its_next_ones() {
        let next = BLOCKS.map(|one| {
            let next = BLOCKS.into_iter().filter(|two| one.precedes(*two));
            format!("{one:?} {:?}", next.collect::<Vec<_>>())
        });
        assert_eq!(
            next,
            [
                "Left [Repeat]",
                "Repeat [Gene, Spacer]",
                "Gene [After, Right]",
                "After [Repeat]",
                "Spacer [Gene]",
                "Right []",
            ]
        );
    }

    #[test]
    fn a_position_has_its_block() {
        let places = Made::new().places;
        let same: Vec<usize> = (0..GENE).map(|place| place + 7).collect();
        let find = |position| places.find(position, &same);
        assert_eq!(places.region().start(), places.start);
        assert_eq!(places.region().end(), places.end);
        assert_eq!(find(places.start - 1), None);
        assert_eq!(find(places.start), Some((Block::Left, 0)));
        assert_eq!(find(places.repeat - 1), Some((Block::Left, 599)));
        assert_eq!(find(places.repeat), Some((Block::Repeat, 0)));
        assert_eq!(find(places.gene + 3), Some((Block::Gene, 3)));
        assert_eq!(find(places.after), Some((Block::After, 0)));
        assert_eq!(find(places.second_repeat), Some((Block::Repeat, 0)));
        assert_eq!(find(places.spacer - 1), Some((Block::Repeat, 399)));
        assert_eq!(find(places.spacer), Some((Block::Spacer, 0)));
        assert_eq!(find(places.pseudogene), Some((Block::Gene, 7)));
        assert_eq!(find(places.right), Some((Block::Right, 0)));
        assert_eq!(find(places.end - 1), Some((Block::Right, 699)));
        assert_eq!(find(places.end), None);
    }
}
