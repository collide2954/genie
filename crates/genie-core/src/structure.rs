//! The structure of a protein from its alpha carbons. It has the helices and the strands, and the
//! chain that has the amino acids of a transcript.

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
    let far = |place: &(usize, usize, f32, f32)| distance(five[place.0].at, five[place.1].at);
    if SHAPE
        .iter()
        .all(|place| (far(place) - place.2).abs() < HELIX)
    {
        Fold::Helix
    } else if SHAPE
        .iter()
        .all(|place| (far(place) - place.3).abs() < STRAND)
    {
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

/// Finds the chain of a structure with the amino acids of a protein. The numbers of a file can
/// start at another place than the protein, and some amino acids can be mutated.
pub fn place(model: &Model, protein: &[u8]) -> Option<Placed> {
    let length = i32::try_from(protein.len()).ok()?;
    let mut best: Option<Placed> = None;
    for (chain, found) in model.chains.iter().enumerate() {
        let numbers = found.residues.iter().map(|residue| residue.number);
        let (Some(first), Some(last)) = (numbers.clone().min(), numbers.max()) else {
            continue;
        };
        // The numbers of the file come first, so that they win against a shift that is as good.
        let shifts = 1_i32.saturating_sub(last)..=length.saturating_sub(first);
        for shift in std::iter::once(0).chain(shifts) {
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
