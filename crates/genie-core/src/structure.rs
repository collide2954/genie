//! The structure of a protein from its alpha carbons. It has the helices and the strands, and the
//! chain that has the amino acids of a transcript.

use std::collections::HashMap;

/// The place of an atom in ångström.
pub type Point = [f32; 3];

/// An amino acid with the place of its alpha carbon.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Residue {
    /// The number that the file gives it.
    pub number: i32,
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
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Placed {
    /// The place of the chain in its structure.
    pub chain: usize,
    /// What to add to the number of an amino acid of the file for its place in the protein.
    pub shift: i32,
    /// The amino acids that are the same, and all that have a place in the protein.
    pub same: usize,
    pub all: usize,
}

/// The least amino acids of a chain that match, and the least percent of them.
const SAME: usize = 10;
const SHARE: usize = 70;

/// The place of a number in a protein with a shift, from 0.
fn index(number: i32, shift: i32) -> Option<usize> {
    usize::try_from(i64::from(number) + i64::from(shift) - 1).ok()
}

/// The number of the amino acids with a shift that are the same as in a protein, and of all that
/// are in it.
fn matches(residues: &[Residue], protein: &[u8], shift: i32) -> (usize, usize) {
    let own = |residue: &Residue| protein.get(index(residue.number, shift)?).copied();
    let found = residues
        .iter()
        .filter_map(|residue| Some(own(residue)? == residue.amino));
    found.fold((0, 0), |(same, all), is_same| {
        (same + usize::from(is_same), all + 1)
    })
}

/// The amino acids in a row that a chain and a protein must share at a shift.
const SEED: usize = 4;
/// The most places of a seed in the protein.
const MANY: usize = 200;
/// The most shifts of a chain that genie compares over all of its amino acids.
const TRIED: usize = 8;

/// The shifts with the most seeds, which are short pieces that a chain and a protein share. The
/// numbers of the file come first, so that they win against a shift that is as good.
fn shifts(residues: &[Residue], seeds: &HashMap<&[u8], Vec<i32>>) -> Vec<i32> {
    let mut votes: HashMap<i32, usize> = HashMap::new();
    for four in residues.windows(SEED) {
        let aminos: Vec<u8> = four.iter().map(|residue| residue.amino).collect();
        let is_run = four
            .windows(2)
            .all(|pair| pair[0].number.checked_add(1) == Some(pair[1].number));
        let places = seeds.get(aminos.as_slice()).filter(|_| is_run);
        for place in places.into_iter().flatten() {
            if let Some(shift) = place.checked_sub(four[0].number) {
                *votes.entry(shift).or_default() += 1;
            }
        }
    }
    let mut votes: Vec<(i32, usize)> = votes.into_iter().collect();
    votes.sort_unstable_by_key(|(shift, count)| (std::cmp::Reverse(*count), *shift));
    let best = votes.into_iter().take(TRIED).map(|(shift, _)| shift);
    std::iter::once(0).chain(best).collect()
}

/// Finds the chain of a structure with the amino acids of a protein. The numbers of a file can
/// start at another place than the protein, and some amino acids can be mutated.
pub fn place(model: &Model, protein: &[u8]) -> Option<Placed> {
    let mut seeds: HashMap<&[u8], Vec<i32>> = HashMap::new();
    for (seed, place) in protein.windows(SEED).zip(1..) {
        seeds.entry(seed).or_default().push(place);
    }
    // A piece at more places than this does not show which shift is right.
    seeds.retain(|_, places| places.len() <= MANY);
    let mut best: Option<Placed> = None;
    for (chain, found) in model.chains.iter().enumerate() {
        for shift in shifts(&found.residues, &seeds) {
            let (same, all) = matches(&found.residues, protein, shift);
            if best.is_none_or(|best| same > best.same) {
                best = Some(Placed {
                    chain,
                    shift,
                    same,
                    all,
                });
            }
        }
    }
    best.filter(|best| best.same >= SAME && best.same * 100 >= best.all * SHARE)
}

#[cfg(test)]
mod tests {
    use super::{Chain, Fold, Model, Placed, Residue, distance, folds, is_next, place};

    fn residue(number: i32, amino: u8, at: [f32; 3]) -> Residue {
        Residue {
            number,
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

    fn chain(name: &str, first: i32, aminos: &str) -> Chain {
        let residues = aminos.bytes().zip(first..);
        let residues = residues.map(|(amino, number)| residue(number, amino, [0.0; 3]));
        Chain {
            name: name.to_owned(),
            residues: residues.collect(),
        }
    }

    fn model(chains: Vec<Chain>) -> Model {
        Model {
            chains,
            predicted: false,
        }
    }

    const PROTEIN: &[u8] = b"MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLP";

    #[test]
    fn the_chain_of_the_protein_is_found() {
        let whole = model(vec![chain("A", 1, "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLP")]);
        let placed = Placed {
            chain: 0,
            shift: 0,
            same: 36,
            all: 36,
        };
        assert_eq!(place(&whole, PROTEIN), Some(placed));
        // The second chain has a part of the protein, with other numbers and one mutation.
        let parts = model(vec![
            chain("A", 1, "GGGGGGGGGGGGGG"),
            chain("B", 101, "SDPSVEPPLSAETFSD"),
            chain("C", 1, ""),
        ]);
        let placed = Placed {
            chain: 1,
            shift: -95,
            same: 15,
            all: 16,
        };
        assert_eq!(place(&parts, PROTEIN), Some(placed));
        // The chain can have the first or the last amino acids of the protein.
        let first = model(vec![chain("A", 50, "MEEPQSDPSV")]);
        assert_eq!(place(&first, PROTEIN).map(|placed| placed.shift), Some(-49));
        let last = model(vec![chain("A", -9, "PENNVLSPLP")]);
        assert_eq!(place(&last, PROTEIN).map(|placed| placed.shift), Some(36));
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
        let mut chains: Vec<Chain> = (0..20).map(|_| chain("X", 1, &protein(2_000))).collect();
        chains.push(chain("Y", 7, &own[20_000..22_000]));
        // Without the seeds, this needs more than a billion comparisons.
        let start = std::time::Instant::now();
        let placed = place(&model(chains), own.as_bytes()).unwrap();
        assert_eq!(
            (placed.chain, placed.shift, placed.same),
            (20, 19_994, 2_000)
        );
        assert!(start.elapsed().as_secs() < 5);
    }

    /// A protein can have a domain two times. The numbers of the file tell which one it is. Else it
    /// is the first one.
    #[test]
    fn repeated_domains_keep_their_numbers() {
        let protein = b"MSDPSVEPPLSQETGGGSDPSVEPPLSQET";
        let shift = |first| {
            let placed = place(&model(vec![chain("A", first, "SDPSVEPPLSQET")]), protein);
            placed.map(|placed| (placed.shift, placed.same))
        };
        assert_eq!(shift(2), Some((0, 13)));
        assert_eq!(shift(18), Some((0, 13)));
        assert_eq!(shift(100), Some((-98, 13)));
    }

    /// A gap in the numbers of a chain is no run, and a repeat of one amino acid has no seed.
    #[test]
    fn seeds_are_runs_of_the_chain() {
        let mut gapped = chain("A", 101, "MEEPQSDPSVEPPLSQ");
        for (residue, number) in gapped.residues.iter_mut().zip((101..).step_by(2)) {
            residue.number = number;
        }
        assert_eq!(place(&model(vec![gapped]), PROTEIN), None);
        let same = "K".repeat(300);
        let own = place(&model(vec![chain("A", 1, &same)]), same.as_bytes());
        assert_eq!(
            own.map(|placed| (placed.shift, placed.same)),
            Some((0, 300))
        );
        let moved = place(&model(vec![chain("A", 500, &same)]), same.as_bytes());
        assert_eq!(moved, None);
    }

    /// Ten amino acids and 70 % of them must be the same.
    #[test]
    fn other_proteins_have_no_place() {
        let of = |aminos: &str| place(&model(vec![chain("A", 1, aminos)]), PROTEIN).is_some();
        assert!(of("MEEPQSDPSVGGGG"));
        assert!(!of("MEEPQSDPSVGGGGG"));
        assert!(!of("MEEPQSDPS"));
        assert!(!of(""));
        assert_eq!(place(&Model::default(), PROTEIN), None);
        assert_eq!(place(&model(vec![chain("A", 1, "MEEPQSDPSV")]), b""), None);
    }
}
