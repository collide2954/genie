//! The copies of the gene in each read, aligned to the gene.

use std::collections::BTreeMap;

use super::blocks::{Block, Index, Piece, Places};
use crate::alignment::{Alignment, DUPLICATE, Op, QC_FAIL, SECONDARY, Tags};
use crate::consensus::{Step, steps};

/// The most bases by which the place of a block in a read can differ from the end of the one before.
const MOST_GAP: usize = 600;
/// The cost of a wrong base, and of a base that the pseudogene has there.
const MISMATCH: u32 = 6;
const KNOWN: u32 = 1;
/// The cost of a gap, and of each base in it.
const GAP: u32 = 4;
const GAP_BASE: u32 = 3;
/// Equal bases in a row that end a window with differences.
const ANCHOR: usize = 8;
/// The most steps in the alignment of a window.
const LARGEST: usize = 1_000_000;

/// The code of a base that a copy does not have.
pub(super) const GONE: u8 = 4;
/// The code of a place that a read does not show.
pub(super) const NONE: u8 = 255;

/// A copy of the gene or of the pseudogene in a read.
#[derive(Debug, Clone)]
pub(super) struct Copy {
    /// The code of the base at each place of the gene and of the block after it. Then whether a
    /// spacer stands before the copy, and whether the right side stands after it.
    pub(super) shown: Vec<u8>,
    /// The copy as an alignment to the gene.
    pub(super) alignment: Alignment,
}

/// The blocks of a read without a break, each with the place of its copy.
#[derive(Debug, Clone)]
pub(super) struct Chain {
    pub(super) pieces: Vec<(Block, Option<usize>)>,
    /// The bases of the read in these blocks.
    pub(super) size: usize,
}

/// The reads, cut into the copies of the gene.
#[derive(Debug, Default)]
pub(super) struct Cut {
    pub(super) reads: usize,
    pub(super) copies: Vec<Copy>,
    pub(super) chains: Vec<Chain>,
    /// The depth of one chromosome on both sides of the genes.
    pub(super) depth: f64,
}

impl Cut {
    pub(super) fn new(reads: &[&Alignment], index: &Index, places: &Places) -> Self {
        // The record of a read with the most bases has all of them.
        let mut longest: BTreeMap<&str, &Alignment> = BTreeMap::new();
        for read in reads {
            if !read.has(SECONDARY) && !read.has(DUPLICATE) && !read.has(QC_FAIL) {
                let known = longest.entry(&read.name).or_insert(read);
                if read.bases.len() > known.bases.len() {
                    *known = read;
                }
            }
        }
        let mut cut = Self {
            reads: longest.len(),
            ..Self::default()
        };
        for read in longest.values() {
            let pieces = index.pieces(&read.bases);
            for piece in &pieces {
                if matches!(piece.block, Block::Left | Block::Right) {
                    let size = piece.place.1 - piece.place.0;
                    // Two chromosomes have two sides each.
                    cut.depth += size as f64 / places.size(piece.block) as f64 / 4.0;
                }
            }
            for part in pieces.chunk_by(|one, two| follows(places, one, two)) {
                cut.add(read, part, index, places);
            }
        }
        cut
    }

    /// Adds the blocks of a read without a break.
    fn add(&mut self, read: &Alignment, part: &[Piece], index: &Index, places: &Places) {
        let mut pieces = Vec::new();
        for (at, piece) in part.iter().enumerate() {
            let mut copy = None;
            if piece.block == Block::Gene {
                let before = at.checked_sub(1).map(|at| &part[at]);
                let sides = (before, part.get(at + 1));
                if let Some(found) = cut_copy(read, piece, sides, index, places) {
                    copy = Some(self.copies.len());
                    self.copies.push(found);
                }
            }
            pieces.push((piece.block, copy));
        }
        if let (Some(first), Some(last)) = (part.first(), part.last()) {
            let size = last.read.1 - first.read.0;
            self.chains.push(Chain { pieces, size });
        }
    }
}

/// Whether two pieces of a read stand as two blocks of a chromosome without a break.
fn follows(places: &Places, one: &Piece, two: &Piece) -> bool {
    // The place in the read where the first block ends and the second one starts.
    let end = one.read.1 + places.size(one.block) - one.place.1;
    one.block.precedes(two.block) && (end + two.place.0).abs_diff(two.read.0) <= MOST_GAP
}

/// The copy of a piece of the gene, with the block after it.
fn cut_copy(
    read: &Alignment,
    piece: &Piece,
    (before, next): (Option<&Piece>, Option<&Piece>),
    index: &Index,
    places: &Places,
) -> Option<Copy> {
    let (first, from) = (piece.read.0, piece.place.0);
    let after = next.filter(|next| next.block == Block::After);
    let (last, to) = after.map_or((piece.read.1, piece.place.1), |after| {
        (after.read.1, places.size(Block::Gene) + after.place.1)
    });
    let own = read.bases[first..last].to_ascii_uppercase();
    let cost = |place: usize, base: u8| {
        if index.other[from + place] == base {
            KNOWN
        } else {
            MISMATCH
        }
    };
    let steps = aligned(&index.unit[from..to], &own, cost)?;
    let mut shown = vec![NONE; index.unit.len()];
    let mut cigar: Vec<(Op, u32)> = Vec::new();
    let (mut place, mut at) = (from, 0);
    for step in steps {
        let op = match step {
            Step::Pair => {
                let code = b"ACGT".iter().position(|base| *base == own[at]);
                shown[place] = code.map_or(NONE, |code| code as u8);
                Op::Match
            }
            Step::Missing => {
                shown[place] = GONE;
                Op::Deletion
            }
            Step::Extra => Op::Insertion,
        };
        place += usize::from(step != Step::Extra);
        at += usize::from(step != Step::Missing);
        match cigar.last_mut() {
            Some((last, count)) if *last == op => *count += 1,
            _ => cigar.push((op, 1)),
        }
    }
    let is_block =
        |side: Option<&Piece>, block| side.map_or(NONE, |side| u8::from(side.block == block));
    shown.push(is_block(before, Block::Spacer));
    shown.push(is_block(next, Block::Right));
    let qualities = read.qualities.get(first..last).unwrap_or_default();
    Some(Copy {
        shown,
        alignment: Alignment {
            name: read.name.clone(),
            start: places.gene + from as u64,
            flags: read.flags & crate::alignment::REVERSE,
            mapq: 60,
            cigar,
            bases: own,
            qualities: qualities.to_vec(),
            mate: None,
            tags: Tags::default(),
        },
    })
}

/// The alignment of `other` to `own` where a gap costs more than a wrong base. `cost` gives the
/// cost of a wrong base of `other` at a place of `own`. Copies that took a part of the pseudogene
/// then have wrong bases there and no gaps, so all of them show the same.
pub(super) fn aligned(
    own: &[u8],
    other: &[u8],
    cost: impl Fn(usize, u8) -> u32,
) -> Option<Vec<Step>> {
    let mut found: Vec<Step> = Vec::new();
    let (mut place, mut at) = (0, 0);
    // The first step of the open window with its places, and the equal bases after it.
    let mut open = (0, 0, 0);
    let mut equal = ANCHOR;
    let steps = steps(own, other)?;
    let count = steps.len();
    for (step, left) in steps.into_iter().zip((0..count).rev()) {
        let is_equal = step == Step::Pair && own[place] == other[at];
        if !is_equal {
            if equal >= ANCHOR {
                open = (found.len(), place, at);
            }
            equal = 0;
        }
        found.push(step);
        place += usize::from(step != Step::Extra);
        at += usize::from(step != Step::Missing);
        equal += usize::from(is_equal);
        // The window ends after enough equal bases, or with the last step.
        let is_end = equal == ANCHOR.min(equal + left);
        let has_gap = || found[open.0..].iter().any(|step| *step != Step::Pair);
        if is_end && has_gap() && (place - open.1) * (at - open.2) < LARGEST {
            found.truncate(open.0);
            let cost = |place: usize, base: u8| cost(open.1 + place, base);
            found.extend(window(&own[open.1..place], &other[open.2..at], cost));
        }
    }
    Some(found)
}

/// The best alignment of two short sequences.
fn window(own: &[u8], other: &[u8], cost: impl Fn(usize, u8) -> u32) -> Vec<Step> {
    const STEPS: [Step; 3] = [Step::Pair, Step::Missing, Step::Extra];
    const FAR: u32 = u32::MAX / 4;
    let width = other.len() + 1;
    // The cost of the best alignment of the first bases that ends with each step.
    let mut costs = vec![[FAR; 3]; (own.len() + 1) * width];
    costs[0] = [0, FAR, FAR];
    // The least cost before a step, and the step that the alignment has there.
    let before = |costs: &[[u32; 3]], one: usize, two: usize, last: usize| {
        let (one, two, own_cost) = match STEPS[last] {
            Step::Pair => {
                let (one, two) = (one.checked_sub(1)?, two.checked_sub(1)?);
                let is_same = own[one] == other[two];
                (one, two, if is_same { 0 } else { cost(one, other[two]) })
            }
            Step::Missing => (one.checked_sub(1)?, two, GAP_BASE),
            Step::Extra => (one, two.checked_sub(1)?, GAP_BASE),
        };
        let open = |from: usize| if last == 0 || from == last { 0 } else { GAP };
        (0..3)
            .map(|from| (costs[one * width + two][from] + open(from) + own_cost, from))
            .min()
    };
    for one in 0..=own.len() {
        for two in 0..width {
            if one + two > 0 {
                costs[one * width + two] = [0, 1, 2].map(|last| {
                    before(&costs, one, two, last).map_or(FAR, |(cost, _)| cost.min(FAR))
                });
            }
        }
    }
    let (mut one, mut two) = (own.len(), other.len());
    let ends = costs[one * width + two];
    let mut last = (0..3).min_by_key(|last| ends[*last]).unwrap_or(0);
    let mut found = Vec::new();
    while let Some((_, from)) = before(&costs, one, two, last) {
        found.push(STEPS[last]);
        one -= usize::from(STEPS[last] != Step::Extra);
        two -= usize::from(STEPS[last] != Step::Missing);
        last = from;
    }
    found.reverse();
    found
}

#[cfg(test)]
mod tests {
    use super::super::blocks::Index;
    use super::super::made::{Dice, GENE, Made, read_of, reads, turned};
    use super::{Copy, Cut, GONE, NONE, aligned, window};
    use crate::alignment::{Alignment, Op, REVERSE, SUPPLEMENTARY};
    use crate::calling::Reference;
    use crate::consensus::Step;

    fn index(made: &Made) -> Index {
        let (bases, start) = made.genome();
        Index::new(&Reference { bases, start }, &made.places).unwrap()
    }

    fn cut(made: &Made, reads: &[Alignment]) -> Cut {
        let reads: Vec<&Alignment> = reads.iter().collect();
        Cut::new(&reads, &index(made), &made.places)
    }

    /// The copies of one read. The file calls the read a second part of a longer one.
    fn copies(made: &Made, bases: &[u8]) -> Vec<Copy> {
        let mut read = read_of("r", bases.to_vec(), true);
        read.flags |= SUPPLEMENTARY;
        cut(made, &[read]).copies
    }

    /// The steps as text: `=` for a base, `-` for a missing one and `+` for an extra one.
    fn text(steps: &[Step]) -> String {
        let text = |step: &Step| match step {
            Step::Pair => '=',
            Step::Missing => '-',
            Step::Extra => '+',
        };
        steps.iter().map(text).collect()
    }

    #[test]
    fn a_window_has_the_cheapest_steps() {
        let of = |own: &str, other: &str| {
            text(&window(own.as_bytes(), other.as_bytes(), |_, base| {
                // The other gene has a `T` in some places.
                if base == b'T' { 1 } else { 6 }
            }))
        };
        assert_eq!(of("", ""), "");
        assert_eq!(of("ACG", "ACG"), "===");
        assert_eq!(of("ACG", ""), "---");
        assert_eq!(of("", "ACG"), "+++");
        assert_eq!(of("AC", "AG"), "==");
        // One gap costs less than two, and less than two wrong bases.
        assert_eq!(of("AACCGG", "AAGG"), "==--==");
        assert_eq!(of("AAGG", "AACCGG"), "==++==");
        assert_eq!(of("GACACAG", "GCACACG"), "=+====-=");
        // A gap of one base costs 7, and one of six bases costs 22.
        assert_eq!(of("GACCA", "GCCAG"), "=-===+");
        assert_eq!(of("GACCA", "GTTTG"), "=====");
    }

    #[test]
    fn the_cost_can_differ_between_the_places() {
        let of = |at: usize| {
            let steps = window(
                b"GACCA",
                b"GCCAG",
                |place, _| {
                    if place < at { 1 } else { 6 }
                },
            );
            text(&steps)
        };
        assert_eq!(of(0), "=-===+");
        assert_eq!(of(5), "=====");
    }

    #[test]
    fn differences_beside_each_other_have_one_alignment() {
        let left = "ACGTTGCAAGCT";
        let right = "TTGACCGATACG";
        let of = |own: &str, other: &str| {
            let own = format!("{left}{own}{right}");
            let other = format!("{left}{other}{right}");
            let steps = aligned(own.as_bytes(), other.as_bytes(), |place, _| {
                assert!(own.is_char_boundary(place) && place < own.len());
                1
            });
            let text = text(&steps.unwrap());
            assert!(text.starts_with("============"), "{text}");
            assert!(text.ends_with("============"), "{text}");
            text[12..text.len() - 12].to_owned()
        };
        assert_eq!(of("", ""), "");
        assert_eq!(of("GACAC", "CACAG"), "=====");
        // The steps with the fewest differences have two gaps here.
        assert_eq!(of("GACCAG", "CCAGAC"), "======");
        assert_eq!(of("GACCAG", ""), "------");
        assert_eq!(of("", "CATCAT").len(), 6);
    }

    #[test]
    fn a_window_can_be_at_an_end() {
        let own = b"GATCACGTTGCAAGCT";
        let text = |own: &[u8], other: &[u8]| text(&aligned(own, other, |_, _| 1).unwrap());
        assert_eq!(text(own, b"ACGTTGCAAGCT"), "----============");
        assert_eq!(text(own, b"TCACGTTGCAAGCT"), "--==============");
        assert_eq!(text(own, b"GATCACGTTGCA"), "============----");
        assert_eq!(text(own, b"GATCACGTTGCAAGCTCC"), "================++");
        assert_eq!(text(b"GATC", b"GAC"), "==-=");
        // The window has fewer equal bases after it than one inside of the sequence.
        assert_eq!(
            text(b"ACGTTGCAAGCTGACCAGTT", b"ACGTTGCAAGCTCCAGACTT"),
            "=".repeat(20)
        );
    }

    #[test]
    fn a_window_without_a_gap_stays() {
        let steps =
            |own: &[u8], other: &[u8], cost: u32| text(&aligned(own, other, |_, _| cost).unwrap());
        // Four wrong bases are as many differences as two gaps of two bases, but they cost more.
        let (own, other) = (b"ACGTGT", b"GTGTAC");
        assert_eq!(text(&window(own, other, |_, _| 6)), "--====++");
        assert_eq!(steps(own, other, 6), "======");
    }

    #[test]
    fn a_large_window_stays() {
        let mut dice = Dice(3);
        let bases: Vec<u8> = (0..2_000).map(|_| b"ACGT"[dice.below(4)]).collect();
        // The window goes from the first other base to eight equal bases after the last one. Two
        // other bases are never more than seven bases apart.
        let has_gap = |size: usize| {
            let (left, right) = (&bases[..12], &bases[1_900..]);
            let own = &bases[500..500 + size - 8 - 6];
            let mut other = own.to_vec();
            for base in other.iter_mut().rev().step_by(7) {
                *base = turned(*base);
            }
            let own = [left, b"GACCAG", own, right].concat();
            let other = [left, b"CCAGAC", &other, right].concat();
            let steps = aligned(&own, &other, |_, _| 1).unwrap();
            steps.contains(&Step::Missing)
        };
        assert!(!has_gap(999));
        assert!(has_gap(1_000));
    }

    #[test]
    fn a_copy_shows_the_bases_at_each_place() {
        let made = Made::new();
        let mut gene = made.gene_with(&[100]);
        gene.drain(300..310);
        gene.splice(500..500, *b"ACGTACGT");
        let usual = made.usual(&[(&gene, false)]);
        let copies = copies(&made, &usual[3_100..5_900]);
        let [copy] = &copies[..] else {
            panic!("one copy");
        };
        assert_eq!(copy.shown.len(), GENE + 502);
        let code = |base: u8| b"ACGT".iter().position(|one| *one == base).unwrap() as u8;
        for (place, own) in made.gene.iter().enumerate() {
            let expected = match place {
                100 => code(turned(*own)),
                300..310 => GONE,
                _ => code(*own),
            };
            assert_eq!(copy.shown[place], expected, "place {place}");
        }
        // The read ends 98 bases before the end of the block after the gene.
        let after = &copy.shown[GENE..GENE + 500];
        let shown = after.iter().position(|code| *code == NONE);
        assert_eq!(shown, Some(500 - 98));
        assert_eq!(after[500 - 98..], [NONE; 98]);
        assert_eq!(copy.shown[GENE + 500..], [0, 0]);
        let own = &copy.alignment;
        assert_eq!(own.start, made.places.gene);
        let cigar = [(Op::Match, 300), (Op::Deletion, 10), (Op::Match, 200)];
        assert_eq!(own.cigar[..3], cigar);
        assert_eq!(own.cigar[3], (Op::Insertion, 8));
        assert_eq!((own.flags, own.mapq), (REVERSE, 60));
        assert_eq!(own.bases.len(), own.qualities.len());
        assert!(own.bases.starts_with(&gene));
    }

    #[test]
    fn a_copy_shows_the_blocks_beside_it() {
        let made = Made::new();
        let usual = made.usual(&[(&made.gene, false)]);
        let beside = |from: usize, to: usize| {
            let copies = copies(&made, &usual[from..to]);
            let beside = copies.iter().map(|copy| copy.shown[GENE + 500..].to_vec());
            beside.collect::<Vec<_>>()
        };
        assert_eq!(beside(3_000, 9_000), [[0, 0], [1, 1]]);
        assert_eq!(beside(4_100, 5_400), [[NONE, NONE]]);
        assert_eq!(beside(4_100, 8_100), [[NONE, 0], [1, NONE]]);
        // Another block after the gene is no part of the copy.
        let last = &copies(&made, &usual[6_800..9_000])[0];
        assert_eq!(last.shown[GENE..GENE + 500], [NONE; 500]);
        assert_eq!(last.alignment.start, made.places.gene + 100);
    }

    /// The blocks of each chain, with the place of its copy.
    fn chains(cut: &Cut) -> Vec<String> {
        let chain = cut.chains.iter().map(|chain| {
            let pieces = chain.pieces.iter().map(|(block, copy)| match copy {
                Some(copy) => format!("{block:?}{copy}"),
                None => format!("{block:?}"),
            });
            format!("{} {}", pieces.collect::<Vec<_>>().join(" "), chain.size)
        });
        chain.collect()
    }

    #[test]
    fn a_break_cuts_a_read_into_chains() {
        let made = Made::new();
        let usual = made.usual(&[(&made.gene, false)]);
        let of = |bases: Vec<u8>| chains(&cut(&made, &[read_of("r", bases, false)]));
        assert_eq!(
            of(usual.clone()),
            ["Left Repeat Gene0 After Repeat Spacer Gene1 Right 5899"]
        );
        // The gene stands before the repeat.
        let odd = [&usual[3_300..3_600], &usual[4_000..6_400]].concat();
        assert_eq!(of(odd), ["Left 300", "Gene0 After Repeat 2400"]);
        let far = &made.genome;
        for (gap, count) in [(600, 1), (601, 2)] {
            let odd = [&usual[3_300..3_600], &far[..gap], &usual[3_600..6_000]].concat();
            assert_eq!(of(odd).len(), count, "a gap of {gap} bases");
        }
        // The first 200 bases of the repeat are other ones.
        for (gap, count) in [(800, 1), (801, 2)] {
            let odd = [&usual[3_300..3_600], &far[..gap], &usual[3_800..6_000]].concat();
            assert_eq!(of(odd).len(), count, "{gap} other bases");
        }
        // The right end of the gene is gone.
        for (end, count) in [(4_900, 1), (4_899, 2)] {
            let odd = [&usual[3_700..end], &usual[5_500..6_000]].concat();
            assert_eq!(of(odd).len(), count, "the gene to {end}");
        }
    }

    #[test]
    fn the_sides_give_the_depth_of_one_chromosome() {
        let made = Made::new();
        let usual = made.usual(&[(&made.gene, false)]);
        let own = |from: usize, to: usize| {
            let name = format!("{from}");
            read_of(&name, usual[from..to].to_vec(), false)
        };
        let one = cut(&made, &[own(3_000, 9_000)]);
        assert!((one.depth - 0.5).abs() < 1e-9);
        let part = cut(&made, &[own(3_300, 5_000), own(5_000, 8_549)]);
        assert!((part.depth - 0.25).abs() < 1e-9);
        assert_eq!(part.reads, 2);
        let many = cut(&made, &reads(&[&usual, &usual], 30, 0));
        assert!((many.depth - 30.0).abs() < 1.0, "{}", many.depth);
    }
}
