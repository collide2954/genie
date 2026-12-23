//! The structure of a protein from its alpha carbons. It has the helices and the strands, and the
//! chain that has the amino acids of a transcript.

use std::collections::HashMap;

/// The place of an atom in ångström.
pub type Point = [f32; 3];

/// An amino acid with the place of its alpha carbon.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Residue {
    /// The number that the file gives it, and the letter after the number, as in 60A.
    pub number: i32,
    pub code: Option<char>,
    /// The letter of the amino acid, or X.
    pub amino: u8,
    pub at: Point,
    /// The last value of the atom. It is the confidence of a predicted structure, from 0 to 100,
    /// and the B factor of a measured one.
    pub score: f32,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Chain {
    pub name: String,
    pub residues: Vec<Residue>,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Model {
    pub chains: Vec<Chain>,
    /// Whether a program predicted the structure, as `AlphaFold` does.
    pub predicted: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Fold {
    Helix,
    Strand,
    Coil,
}

/// The longest distance of two alpha carbons that are next to each other. A longer one is a gap.
const NEXT: f32 = 4.5;

pub fn distance(a: Point, b: Point) -> f32 {
    let square = |axis: usize| (a[axis] - b[axis]).powi(2);
    (square(0) + square(1) + square(2)).sqrt()
}

/// Whether two amino acids of a list are next to each other in the chain.
pub fn is_next(a: &Residue, b: &Residue) -> bool {
    distance(a.at, b.at) <= NEXT
}

/// The places of two of five alpha carbons in a row, with their distance in a helix and in a
/// strand.
const SHAPE: [(usize, usize, f32, f32); 6] = [
    (0, 2, 5.45, 6.1),
    (1, 3, 5.45, 6.1),
    (2, 4, 5.45, 6.1),
    (0, 3, 5.18, 10.4),
    (1, 4, 5.18, 10.4),
    (0, 4, 6.37, 13.0),
];
/// How far a distance can be from its value.
const HELIX: f32 = 2.1;
const STRAND: f32 = 1.42;

/// The fold of five amino acids in a row, from the distances of their alpha carbons.
fn fold(five: &[Residue]) -> Fold {
    if !five.windows(2).all(|pair| is_next(&pair[0], &pair[1])) {
        return Fold::Coil;
    }
    let is_near = |wanted: fn(&(usize, usize, f32, f32)) -> f32, most: f32| {
        SHAPE.iter().all(|place| {
            let far = distance(five[place.0].at, five[place.1].at);
            let wanted = wanted(place);
            (wanted - most..wanted + most).contains(&far)
        })
    };
    if is_near(|place| place.2, HELIX) {
        Fold::Helix
    } else if is_near(|place| place.3, STRAND) {
        Fold::Strand
    } else {
        Fold::Coil
    }
}

/// The fold of each amino acid. The distances are the ones of the program TM-align. Two amino
/// acids at each end of a helix, and one at each end of a strand, belong to it too.
pub fn folds(residues: &[Residue]) -> Vec<Fold> {
    let mut folds = vec![Fold::Coil; residues.len()];
    for (index, five) in residues.windows(5).enumerate() {
        let (kind, reach) = match fold(five) {
            Fold::Helix => (Fold::Helix, 0..=4),
            Fold::Strand => (Fold::Strand, 1..=3),
            Fold::Coil => continue,
        };
        for fold in &mut folds[index + reach.start()..=index + reach.end()] {
            if *fold == Fold::Coil {
                *fold = kind;
            }
        }
    }
    folds
}

/// A chain that has the amino acids of a protein.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Placed {
    /// The place of the chain in its structure.
    pub chain: usize,
    /// The place of each amino acid of the chain in the protein, from 1. An amino acid of a tag
    /// or of another protein has none.
    pub places: Vec<Option<u32>>,
    /// The amino acids that are the same as in the protein.
    pub same: usize,
}

/// The least amino acids of a chain that match, and the least percent of them.
const SAME: usize = 10;
const SHARE: usize = 70;
/// The same for a chain that also has a part of another protein.
const FUSED: (usize, usize) = (20, 95);
/// The amino acids in a row that a chain and a protein must share at a shift.
const SEED: usize = 4;
/// The most places of a seed in the protein.
const MANY: usize = 200;
/// The most shifts that genie tries for a chain.
const TRIED: usize = 16;
/// What a chain loses when it goes to another shift, and when it goes out of the protein. An amino
/// acid that is the same gives 1, and another one takes 1.
const MOVE: i32 = 5;

/// The place of each amino acid in its chain. The numbers of a file can have letters, as in 60A,
/// and can jump, because they follow the numbers of a related protein. So the next amino acid is
/// the neighbor in space. In a gap, the numbers tell how many amino acids are missing.
fn steps(residues: &[Residue]) -> Vec<i64> {
    let mut found: Vec<i64> = vec![0; residues.len()];
    for (index, pair) in residues.windows(2).enumerate() {
        let jump = i64::from(pair[1].number) - i64::from(pair[0].number);
        let is_gap = !is_next(&pair[0], &pair[1]);
        found[index + 1] = found[index] + if is_gap { jump.max(1) } else { 1 };
    }
    found
}

/// The shifts with the most seeds, which are short pieces that a chain and a protein share. A
/// shift is the place in the protein less the place in the chain. The numbers of the file come
/// first, so that they win against a shift that is as good.
fn shifts(residues: &[Residue], steps: &[i64], seeds: &HashMap<&[u8], Vec<i64>>) -> Vec<i64> {
    let mut votes: HashMap<i64, usize> = HashMap::new();
    for (four, steps) in residues.windows(SEED).zip(steps.windows(SEED)) {
        let aminos: Vec<u8> = four.iter().map(|residue| residue.amino).collect();
        let is_run = steps.windows(2).all(|pair| pair[1] - pair[0] == 1);
        let places = seeds.get(aminos.as_slice()).filter(|_| is_run);
        for place in places.into_iter().flatten() {
            *votes.entry(place - steps[0]).or_default() += 1;
        }
    }
    let mut votes: Vec<(i64, usize)> = votes.into_iter().collect();
    votes.sort_unstable_by_key(|(shift, count)| (std::cmp::Reverse(*count), *shift));
    let own = residues.first().map(|first| i64::from(first.number));
    let best = votes.into_iter().take(TRIED).map(|(shift, _)| shift);
    own.into_iter().chain(best).collect()
}

/// The amino acid of a protein at a place from 1.
fn amino(protein: &[u8], place: i64) -> Option<u8> {
    protein.get(usize::try_from(place - 1).ok()?).copied()
}

/// The best way of a chain through a protein, as the place of each amino acid in the protein. Each
/// amino acid is at one of the shifts, or out of the protein, and the places only go up.
fn way(residues: &[Residue], steps: &[i64], shifts: &[i64], protein: &[u8]) -> Vec<Option<u32>> {
    let out = shifts.len();
    // The score of the best way to each shift and out of the protein, with its last place.
    let mut ways: Vec<Option<(i32, i64)>> = vec![None; out + 1];
    // Where the best way to each of them came from. A way that starts there has nothing.
    let mut came: Vec<Vec<Option<usize>>> = Vec::with_capacity(residues.len());
    let mut best: Option<(i32, usize, usize)> = None;
    for (index, (residue, step)) in residues.iter().zip(steps).enumerate() {
        let before = |to: usize, place: i64| {
            let ways = ways.iter().enumerate().filter_map(|(from, way)| {
                let (score, last) = way.filter(|(_, last)| *last < place)?;
                let score = if from == to { score } else { score - MOVE };
                Some((score, last, from))
            });
            ways.max_by_key(|(score, _, from)| (*score, std::cmp::Reverse(*from)))
        };
        let mut next = vec![None; out + 1];
        let mut from = vec![None; out + 1];
        for (state, shift) in shifts.iter().enumerate() {
            let place = step + shift;
            let Some(amino) = amino(protein, place) else {
                continue;
            };
            let gain = if amino == residue.amino { 1 } else { -1 };
            let way = before(state, place).filter(|(score, ..)| *score > 0);
            let score = way.map_or(0, |(score, ..)| score) + gain;
            from[state] = way.map(|(.., from)| from);
            next[state] = Some((score, place));
            if best.is_none_or(|(most, ..)| score > most) {
                best = Some((score, index, state));
            }
        }
        if let Some((score, last, state)) = before(out, i64::MAX) {
            next[out] = Some((score, last));
            from[out] = Some(state);
        }
        ways = next;
        came.push(from);
    }
    let mut places = vec![None; residues.len()];
    let mut here = best.map(|(_, index, state)| (index, state));
    while let Some((index, state)) = here {
        let shift = shifts.get(state);
        places[index] = shift.and_then(|shift| u32::try_from(steps[index] + shift).ok());
        here = came[index][state].map(|state| (index - 1, state));
    }
    places
}

/// The amino acids that have no place in a protein, although the protein has room for them there.
/// A related protein has many of them, but a tag or a part of another protein can have some too.
fn left_out(places: &[Option<u32>], protein: &[u8]) -> usize {
    let (mut found, mut last, mut out) = (0, 0, 0);
    for place in places.iter().copied().chain([None]) {
        out += 1;
        let Some(place) = place else {
            continue;
        };
        found += (out - 1).min(place as usize - last - 1);
        (last, out) = (place as usize, 0);
    }
    found + (out - 1).min(protein.len() - last)
}

/// The place of the amino acids of a chain in a protein, when they are the ones of the protein.
fn fit(
    residues: &[Residue],
    protein: &[u8],
    seeds: &HashMap<&[u8], Vec<i64>>,
) -> Option<(Vec<Option<u32>>, usize)> {
    let steps = steps(residues);
    let shifts = shifts(residues, &steps, seeds);
    let places = way(residues, &steps, &shifts, protein);
    let own = |place: &Option<u32>| amino(protein, i64::from((*place)?));
    let pairs = residues.iter().zip(&places);
    let same = pairs.filter(|(residue, place)| own(place) == Some(residue.amino));
    let (same, all) = (same.count(), places.iter().flatten().count());
    let is_whole = same >= SAME && 100 * same >= SHARE * (all + left_out(&places, protein));
    let is_part = same >= FUSED.0 && 100 * same >= FUSED.1 * all;
    (is_whole || is_part).then_some((places, same))
}

/// Finds the chain of a structure with the amino acids of a protein. The numbers of the file can
/// differ from the places in the protein, the chain can have a gap or a part of another protein,
/// and some amino acids can be mutated.
pub fn place(model: &Model, protein: &[u8]) -> Option<Placed> {
    let mut seeds: HashMap<&[u8], Vec<i64>> = HashMap::new();
    for (seed, place) in protein.windows(SEED).zip(1..) {
        seeds.entry(seed).or_default().push(place);
    }
    // A piece at more places than this does not show which shift is right.
    seeds.retain(|_, places| places.len() <= MANY);
    let mut best: Option<Placed> = None;
    for (chain, found) in model.chains.iter().enumerate() {
        if let Some((places, same)) = fit(&found.residues, protein, &seeds)
            && best.as_ref().is_none_or(|best| same > best.same)
        {
            best = Some(Placed {
                chain,
                places,
                same,
            });
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::{Chain, Fold, Model, Residue, distance, folds, is_next, left_out, place, steps};

    fn residue(number: i32, amino: u8, at: [f32; 3]) -> Residue {
        Residue {
            number,
            code: None,
            amino,
            at,
            score: 0.0,
        }
    }

    /// The alpha carbons of a helix, which turn 100 degrees and rise 1.5 ångström at each step.
    fn helix(count: usize, at: f32) -> Vec<[f32; 3]> {
        let point = |index: usize| {
            let turn = (index as f32 * 100.0).to_radians();
            [2.3 * turn.cos(), 2.3 * turn.sin(), at + index as f32 * 1.5]
        };
        (0..count).map(point).collect()
    }

    /// The alpha carbons of a strand, which go 3.3 ångström forward and 0.9 to one side and back.
    fn strand(count: usize, at: f32) -> Vec<[f32; 3]> {
        let point = |index: usize| {
            let side = if index.is_multiple_of(2) { 0.9 } else { -0.9 };
            [side, 0.0, at + index as f32 * 3.3]
        };
        (0..count).map(point).collect()
    }

    fn residues(points: Vec<[f32; 3]>) -> Vec<Residue> {
        let points = points.into_iter().zip(1..);
        points
            .map(|(at, number)| residue(number, b'A', at))
            .collect()
    }

    /// The folds of some points, with H for a helix, S for a strand and a dot for a coil.
    fn words(points: Vec<[f32; 3]>) -> String {
        let letter = |fold: &Fold| match fold {
            Fold::Helix => 'H',
            Fold::Strand => 'S',
            Fold::Coil => '.',
        };
        folds(&residues(points)).iter().map(letter).collect()
    }

    #[test]
    fn distances_are_in_space() {
        assert!((distance([1.0, 2.0, 3.0], [3.0, 5.0, 9.0]) - 7.0).abs() < 1e-5);
        let at = |x: f32| residue(1, b'A', [x, 0.0, 0.0]);
        assert!(is_next(&at(0.0), &at(4.5)) && !is_next(&at(0.0), &at(4.6)));
    }

    #[test]
    fn folds_come_from_the_distances() {
        assert_eq!(words(helix(9, 0.0)), "HHHHHHHHH");
        assert_eq!(words(helix(5, 0.0)), "HHHHH");
        assert_eq!(words(helix(4, 0.0)), "....");
        assert_eq!(words(strand(5, 0.0)), ".SSS.");
        assert_eq!(words(strand(8, 0.0)), ".SSSSSS.");
        // A straight line is neither.
        assert_eq!(
            words((0..8).map(|step| [step as f32 * 3.8, 0.0, 0.0]).collect()),
            "........"
        );
        assert_eq!(folds(&[]), []);
    }

    /// A helix and a strand can differ from the perfect ones. With a rise of 1.9, a helix is still
    /// one, and with 2.6 it is none.
    #[test]
    fn folds_can_be_a_little_different() {
        let turn = |degrees: f32, rise: f32| {
            let point = |index: usize| {
                let turn = (index as f32 * degrees).to_radians();
                [2.3 * turn.cos(), 2.3 * turn.sin(), index as f32 * rise]
            };
            words((0..5).map(point).collect())
        };
        assert_eq!(turn(100.0, 1.9), "HHHHH");
        assert_eq!(turn(100.0, 2.6), ".....");
        // The strand goes forward by 3.0 in place of 3.3.
        let flat = |index: usize| {
            let side = if index.is_multiple_of(2) { 1.1 } else { -1.1 };
            [side, 0.0, index as f32 * 3.0]
        };
        assert_eq!(words((0..5).map(flat).collect()), ".SSS.");
    }

    /// A gap ends a helix and a strand.
    #[test]
    fn gaps_end_a_fold() {
        let both = |mut points: Vec<[f32; 3]>, more| {
            points.extend(more);
            words(points)
        };
        assert_eq!(both(helix(7, 0.0), helix(4, 40.0)), "HHHHHHH....");
        assert_eq!(both(helix(4, 0.0), helix(6, 40.0)), "....HHHHHH");
        assert_eq!(both(helix(7, 0.0), strand(7, 40.0)), "HHHHHHH.SSSSS.");
    }

    /// The kind that comes first keeps its amino acids.
    #[test]
    fn folds_do_not_take_from_each_other() {
        let mut points = strand(6, 0.0);
        // The first amino acid of the helix is the last one of the strand.
        let end = points[5];
        let moved = |point: [f32; 3]| [point[0] + end[0] - 2.3, point[1], point[2] + end[2] + 3.5];
        points.extend(helix(6, 0.0).into_iter().map(moved));
        assert_eq!(words(points), ".SSSSSSHHHHH");
    }

    /// A chain with pieces that are apart in space. Each piece has its first number.
    fn chain(pieces: &[(i32, &str)]) -> Chain {
        let mut residues = Vec::new();
        for (piece, (first, aminos)) in pieces.iter().enumerate() {
            let at = [piece as f32 * 50.0, 0.0, 0.0];
            let aminos = aminos.bytes().zip(*first..);
            residues.extend(aminos.map(|(amino, number)| residue(number, amino, at)));
        }
        Chain {
            name: String::new(),
            residues,
        }
    }

    fn model(chains: Vec<Chain>) -> Model {
        Model {
            chains,
            predicted: false,
        }
    }

    /// The places of a chain in a protein, as runs of its amino acids. A run has its first amino
    /// acid in the chain, from 0, its first place in the protein and its length.
    fn runs(chain: Chain, protein: &[u8]) -> Vec<(usize, u32, u32)> {
        let Some(placed) = place(&model(vec![chain]), protein) else {
            return Vec::new();
        };
        let mut found: Vec<(usize, u32, u32)> = Vec::new();
        for (index, place) in placed.places.iter().enumerate() {
            let Some(place) = *place else {
                continue;
            };
            match found.last_mut() {
                Some((start, first, length))
                    if *start + *length as usize == index && *first + *length == place =>
                {
                    *length += 1;
                }
                _ => found.push((index, place, 1)),
            }
        }
        found
    }

    /// The first amino acids of p53.
    const PROTEIN: &[u8] =
        b"MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGPDEAPRMPEAAP";

    fn part(from: usize, to: usize) -> &'static str {
        std::str::from_utf8(&PROTEIN[from - 1..to]).unwrap()
    }

    #[test]
    fn the_chain_of_the_protein_is_found() {
        let whole = place(&model(vec![chain(&[(1, part(1, 70))])]), PROTEIN).unwrap();
        assert_eq!((whole.chain, whole.same), (0, 70));
        assert_eq!(whole.places, (1..=70).map(Some).collect::<Vec<_>>());
        // The second chain has a part of the protein, with other numbers and one mutation. The
        // third one has less of it.
        let parts = model(vec![
            chain(&[(1, "GGGGGGGGGGGGGG")]),
            chain(&[(101, "SDPSVEPPLSAETFSD")]),
            chain(&[(6, part(6, 20))]),
            chain(&[]),
        ]);
        let placed = place(&parts, PROTEIN).unwrap();
        assert_eq!((placed.chain, placed.same), (1, 15));
        assert_eq!(placed.places, (6..=21).map(Some).collect::<Vec<_>>());
        // The chain can have the first or the last amino acids of the protein.
        assert_eq!(runs(chain(&[(50, part(1, 10))]), PROTEIN), [(0, 1, 10)]);
        assert_eq!(runs(chain(&[(-9, part(61, 70))]), PROTEIN), [(0, 61, 10)]);
    }

    /// The numbers follow a related protein, as those of proteases follow chymotrypsin. They have
    /// letters and they jump, but the amino acids are next to each other.
    #[test]
    fn numbers_of_another_protein_do_not_count() {
        let mut own = chain(&[(16, part(11, 50))]);
        for residue in &mut own.residues[20..] {
            residue.number += 7;
        }
        for (residue, code) in own.residues[8..12].iter_mut().zip([' ', 'A', 'B', 'C']) {
            (residue.number, residue.code) = (24, Some(code));
        }
        let found: Vec<i64> = (0..40).collect();
        assert_eq!(steps(&own.residues), found);
        assert_eq!(runs(own, PROTEIN), [(0, 11, 40)]);
        // In a gap, the numbers tell what is missing. There is one step or more.
        let gaps = chain(&[(5, "AA"), (10, "AA"), (3, "A"), (3, "A")]);
        assert_eq!(steps(&gaps.residues), [0, 1, 5, 6, 7, 8]);
        assert_eq!(steps(&[]), []);
    }

    /// The numbers can also tell too many or too few amino acids for a gap.
    #[test]
    fn each_side_of_a_gap_finds_its_place() {
        for second in [28, 31, 34] {
            let own = chain(&[(1, part(1, 20)), (second, part(31, 50))]);
            assert_eq!(runs(own, PROTEIN), [(0, 1, 20), (20, 31, 20)], "{second}");
        }
        // A part of the protein is not in the chain, and its two sides are next to each other.
        let cut = format!("{}{}", part(1, 20), part(43, 62));
        assert_eq!(
            runs(chain(&[(1, &cut)]), PROTEIN),
            [(0, 1, 20), (20, 43, 20)]
        );
        // The second piece needs more than 5 amino acids for its own shift.
        let short = |to: usize| format!("{}{}", part(1, 20), part(43, to));
        assert_eq!(runs(chain(&[(1, &short(47))]), PROTEIN), [(0, 1, 20)]);
        assert_eq!(
            runs(chain(&[(1, &short(48))]), PROTEIN),
            [(0, 1, 20), (20, 43, 6)]
        );
        // The places only go up, so one of two parts in the other order has no place.
        let turned = format!("{}{}", part(41, 70), part(1, 20));
        assert_eq!(runs(chain(&[(1, &turned)]), PROTEIN), [(0, 41, 30)]);
    }

    /// Tags and other proteins are on the same chain in some structures.
    #[test]
    fn other_proteins_of_a_chain_have_no_place() {
        let tag = format!("HHHHHHGSGS{}GKLGKL", part(1, 40));
        assert_eq!(runs(chain(&[(-9, &tag)]), PROTEIN), [(10, 1, 40)]);
        let other = "KIFWKRHYNCTGKKIYWHNRKCTIFYHWHW";
        // The other protein is in the place of a part, or between two amino acids.
        for second in [21, 31] {
            let both = format!("{}{other}{}", part(1, 20), part(second, second + 19));
            assert_eq!(
                runs(chain(&[(1, &both)]), PROTEIN),
                [(0, 1, 20), (50, second as u32, 20)],
                "{second}"
            );
        }
        // An amino acid can be another one without a loss of the ones after it.
        let mut own = part(1, 60).to_owned();
        own.replace_range(20..24, "WWWW");
        assert_eq!(runs(chain(&[(1, &own)]), PROTEIN), [(0, 1, 60)]);
    }

    /// A large structure takes no more time than a small one for each amino acid.
    #[test]
    fn large_structures_are_fast() {
        let letters = b"ACDEFGHIKLMNPQRSTVWY";
        let mut seed = 7_u64;
        let mut protein = |count: usize| -> String {
            let next = |_| {
                seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
                char::from(letters[(seed >> 40) as usize % letters.len()])
            };
            (0..count).map(next).collect()
        };
        let own = protein(30_000);
        let mut chains: Vec<Chain> = (0..20).map(|_| chain(&[(1, &protein(2_000))])).collect();
        chains.push(chain(&[(7, &own[20_000..22_000])]));
        // Without the seeds, this needs more than a billion comparisons.
        let start = std::time::Instant::now();
        let placed = place(&model(chains), own.as_bytes()).unwrap();
        assert_eq!((placed.chain, placed.same), (20, 2_000));
        assert_eq!(placed.places[0], Some(20_001));
        assert!(start.elapsed().as_secs() < 5);
    }

    /// A protein can have a domain two times. The numbers of the file tell which one it is. Else it
    /// is the first one.
    #[test]
    fn repeated_domains_keep_their_numbers() {
        let protein = b"MSDPSVEPPLSQETGGGSDPSVEPPLSQET";
        let own = |first| runs(chain(&[(first, "SDPSVEPPLSQET")]), protein);
        assert_eq!(own(2), [(0, 2, 13)]);
        assert_eq!(own(18), [(0, 18, 13)]);
        assert_eq!(own(100), [(0, 2, 13)]);
    }

    /// A repeat of one amino acid has no seed, so only the numbers of the file tell its place.
    #[test]
    fn seeds_are_at_few_places() {
        let place = |count: usize, first: i32| {
            let same = "K".repeat(count);
            runs(chain(&[(first, &same)]), same.as_bytes())
        };
        assert_eq!(place(300, 1), [(0, 1, 300)]);
        assert_eq!(place(300, 500), []);
        assert_eq!(place(203, 500), [(0, 1, 203)]);
        assert_eq!(place(204, 500), []);
        // A seed does not go over a gap.
        let pieces = [
            (1, "MEE"),
            (104, "PQS"),
            (207, "DPS"),
            (310, "VEP"),
            (413, "PLS"),
        ];
        assert_eq!(runs(chain(&pieces), PROTEIN), []);
    }

    /// Ten amino acids and 70 % of them must be the same.
    #[test]
    fn other_proteins_have_no_place() {
        let own = |aminos: &str| runs(chain(&[(1, aminos)]), PROTEIN);
        assert_eq!(own("MEEPQSDPSVGGGG"), [(0, 1, 10)]);
        assert_eq!(own("MEEPQSDPSVGGGGG"), []);
        assert_eq!(own("MEEPQSDPS"), []);
        assert_eq!(own(""), []);
        assert_eq!(place(&Model::default(), PROTEIN), None);
        assert_eq!(place(&model(vec![chain(&[(1, "MEEPQSDPSV")])]), b""), None);
        // Of a long chain with another protein, 20 and 95 % of them must be the same.
        let long = |own: &str| format!("{own}{}", "GKWCYH".repeat(8));
        assert_eq!(own(&long(part(1, 20))), [(0, 1, 20)]);
        assert_eq!(own(&long(part(1, 19))), []);
        let changed = |count: usize| {
            let mut own = part(1, 40).to_owned();
            for at in 0..count {
                own.replace_range(10 * at + 5..10 * at + 6, "W");
            }
            long(&own)
        };
        assert_eq!(own(&changed(2)), [(0, 1, 40)]);
        assert_eq!(own(&changed(3)), []);
    }

    /// The amino acids that a chain has too much, as far as the protein has room for them.
    #[test]
    fn a_related_protein_leaves_amino_acids_out() {
        let left = |places: &[u32], protein: usize| {
            let places: Vec<Option<u32>> = places
                .iter()
                .map(|place| (*place > 0).then_some(*place))
                .collect();
            left_out(&places, &PROTEIN[..protein])
        };
        assert_eq!(left(&[1, 2, 3], 3), 0);
        assert_eq!(left(&[0, 0, 0, 2, 3], 3), 1);
        assert_eq!(left(&[0, 0, 0, 9, 10], 10), 3);
        assert_eq!(left(&[1, 0, 0, 0, 3], 3), 1);
        assert_eq!(left(&[1, 0, 0, 9, 0, 10], 10), 2);
        assert_eq!(left(&[1, 2, 0, 0, 0], 4), 2);
        assert_eq!(left(&[1, 2, 0, 0, 0], 9), 3);
        assert_eq!(left(&[0, 0], 5), 2);
    }
}
