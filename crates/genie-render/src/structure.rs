//! The scene of a protein structure. A band shows the helices and the strands, a thin line shows
//! the rest, and the variants are dots at their amino acids.

use genie_core::protein::Kind;
use genie_core::structure::{Fold, Model, Placed, Point, Residue, folds, is_next};

use crate::protein::paint;
use crate::scene::{Paint, Primitive};

/// The parts of the band from one amino acid to the next, for short and for long proteins.
const PARTS: [(usize, usize); 3] = [(600, 5), (1_500, 3), (usize::MAX, 2)];
/// Half of the width of a helix, of a strand and of the start of its arrow, in ångström.
const HELIX: f32 = 1.4;
const STRAND: f32 = 1.1;
const ARROW: f32 = 2.0;
/// The width of the thin line and the thickness of a band, in ångström.
const LINE: f32 = 0.7;
const THICK: f32 = 0.35;
/// The size of the dot of a variant in ångström, and its least and its most size in pixels.
const DOT: f32 = 3.2;
const DOTS: (f32, f32) = (7.0, 13.0);
/// The space around the structure.
const EDGE: f32 = 12.0;
/// How far a turn goes for each pixel of the pointer.
const TURN: f32 = 0.01;
const ZOOMS: (f32, f32) = (0.5, 12.0);
/// The gray of a structure without a confidence.
const GRAY: [u8; 3] = [140, 140, 140];
/// The colors that `AlphaFold` gives its confidence, each with its lowest value.
const CONFIDENCE: [(f32, [u8; 3]); 4] = [
    (90.0, [0, 83, 214]),
    (70.0, [101, 203, 243]),
    (50.0, [255, 219, 19]),
    (f32::NEG_INFINITY, [255, 125, 69]),
];
/// How much the farthest part goes to the color of the background, and a part that is not under
/// the pointer.
const FOG: f32 = 0.45;
const PALE: f32 = 0.6;

type Matrix = [Point; 3];

/// A variant at an amino acid of the protein, from 1.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Site {
    pub at: u64,
    pub kind: Kind,
}

/// A part of the band from one point to the next.
#[derive(Debug, Clone, PartialEq)]
struct Part {
    ends: [Point; 2],
    /// Where the band goes to its side, and half of its width there. A thin line has no width.
    sides: [Point; 2],
    halves: [f32; 2],
    /// The place of the amino acid in the list.
    residue: usize,
}

/// The chain of a structure that has the protein, with its middle at zero.
#[derive(Debug, Clone, PartialEq)]
pub struct Structure {
    /// The place of each amino acid in the protein, from 1, with the amino acid. An amino acid of a
    /// tag or of another protein has no place.
    residues: Vec<(Option<u32>, Residue)>,
    parts: Vec<Part>,
    /// The turn that puts the longest side of the structure from left to right.
    turn: Matrix,
    radius: f32,
    pub predicted: bool,
}

/// How the structure stands in front of the reader.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct View {
    turn: Matrix,
    zoom: f32,
}

impl Default for View {
    fn default() -> Self {
        Self {
            turn: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            zoom: 1.0,
        }
    }
}

/// The part of the structure under the pointer. It is a variant or an amino acid, with its place in
/// the list.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Spot {
    Site(usize),
    Residue(usize),
}

fn add(a: Point, b: Point) -> Point {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn times(a: Point, by: f32) -> Point {
    a.map(|value| value * by)
}

fn minus(a: Point, b: Point) -> Point {
    add(a, times(b, -1.0))
}

fn dot(a: Point, b: Point) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// The direction with the length 1, or nothing for no length.
fn unit(a: Point) -> Option<Point> {
    let length = dot(a, a).sqrt();
    (length > 1e-4).then(|| times(a, 1.0 / length))
}

fn apply(matrix: &Matrix, a: Point) -> Point {
    matrix.map(|row| dot(row, a))
}

fn product(a: &Matrix, b: &Matrix) -> Matrix {
    let column = |index: usize| [b[0][index], b[1][index], b[2][index]];
    a.map(|row| [0, 1, 2].map(|index| dot(row, column(index))))
}

/// The turn around two axes of the screen that a move of the pointer makes.
fn turned(right: f32, down: f32) -> Matrix {
    let ((s, c), (t, d)) = (right.sin_cos(), down.sin_cos());
    let around_y = [[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]];
    let around_x = [[1.0, 0.0, 0.0], [0.0, d, -t], [0.0, t, d]];
    product(&around_x, &around_y)
}

impl View {
    /// The view after the pointer pulled the structure by some pixels.
    #[must_use]
    pub fn pulled(self, right: f32, down: f32) -> Self {
        Self {
            turn: product(&turned(right * TURN, down * TURN), &self.turn),
            ..self
        }
    }

    #[must_use]
    pub fn zoomed(self, by: f32) -> Self {
        Self {
            zoom: (self.zoom * by).clamp(ZOOMS.0, ZOOMS.1),
            ..self
        }
    }
}

/// The directions of the longest, the next and the shortest side of some points around zero. Each
/// round of the power method finds one side, without the ones before it.
fn sides(points: &[Point]) -> Matrix {
    let mut found: Vec<Point> = Vec::new();
    for start in [[1.0, 0.3, 0.1], [0.1, 1.0, 0.3]] {
        let mut side = start;
        for _ in 0..60 {
            let sum = points.iter().fold([0.0; 3], |sum, point| {
                add(sum, times(*point, dot(*point, side)))
            });
            let free = found.iter().fold(sum, |sum, other| {
                minus(sum, times(*other, dot(sum, *other)))
            });
            let Some(next) = unit(free) else {
                break;
            };
            side = next;
        }
        found.push(side);
    }
    let first = unit(found[0]).unwrap_or([1.0, 0.0, 0.0]);
    let second = unit(minus(found[1], times(first, dot(found[1], first))));
    let second = second.unwrap_or([-first[1], first[0], 0.0]);
    [first, second, cross(first, second)]
}

/// The point between the second and the third of four points on a round line through all of them.
fn between(points: [Point; 4], t: f32) -> Point {
    let axis = |index: usize| {
        let [before, from, to, after] = points.map(|point| point[index]);
        let bend = 2.0 * before - 5.0 * from + 4.0 * to - after;
        let twist = 3.0 * from - before - 3.0 * to + after;
        0.5 * (2.0 * from + (to - before) * t + bend * t * t + twist * t * t * t)
    };
    [axis(0), axis(1), axis(2)]
}

/// The direction of the width of the band at each amino acid. It is at a right angle to the bend
/// of the chain. A helix is then wide along its axis, and a strand is flat in its sheet.
fn widths(points: &[Point]) -> Vec<Point> {
    let mut last = [0.0, 0.0, 1.0];
    let mut found: Vec<Point> = Vec::with_capacity(points.len());
    for index in 0..points.len() {
        let middle = index.clamp(1, points.len().saturating_sub(2).max(1));
        let side = points.get(middle - 1..=middle + 1).and_then(|three| {
            let (before, after) = (minus(three[1], three[0]), minus(three[2], three[1]));
            unit(cross(before, after))
        });
        // The band does not flip over from one amino acid to the next.
        let side = side.unwrap_or(last);
        last = if dot(side, last) < 0.0 {
            times(side, -1.0)
        } else {
            side
        };
        found.push(last);
    }
    found
}

/// The parts of the band through a run of amino acids without a gap. The list of all amino acids
/// has the first one at `start`.
fn band(residues: &[Residue], folds: &[Fold], start: usize, parts: usize) -> Vec<Part> {
    let mut points: Vec<Point> = residues.iter().map(|residue| residue.at).collect();
    let widths = widths(&points);
    // The points of a strand go from one side to the other, and their middle is flat.
    let own = points.clone();
    for index in 1..points.len().saturating_sub(1) {
        if folds[index] == Fold::Strand {
            let near = add(own[index - 1], own[index + 1]);
            points[index] = add(times(own[index], 0.5), times(near, 0.25));
        }
    }
    let last = points.len() - 1;
    let kind = |index: usize| {
        let same = index < last && folds[index] == folds[index + 1];
        if same { folds[index] } else { Fold::Coil }
    };
    let mut found = Vec::with_capacity(last * parts);
    for index in 0..last {
        let four = [
            index.saturating_sub(1),
            index,
            index + 1,
            (index + 2).min(last),
        ];
        let four = four.map(|index| points[index]);
        let is_arrow = kind(index) == Fold::Strand && kind(index + 1) != Fold::Strand;
        let end = |step: usize| {
            let t = step as f32 / parts as f32;
            let side = add(times(widths[index], 1.0 - t), times(widths[index + 1], t));
            let half = match kind(index) {
                Fold::Helix => HELIX,
                Fold::Strand if is_arrow => ARROW * (1.0 - t),
                Fold::Strand => STRAND,
                Fold::Coil => 0.0,
            };
            (between(four, t), unit(side).unwrap_or(widths[index]), half)
        };
        for step in 0..parts {
            let (from, to) = (end(step), end(step + 1));
            found.push(Part {
                ends: [from.0, to.0],
                sides: [from.1, to.1],
                halves: [from.2, to.2],
                residue: start + index + usize::from(2 * step >= parts),
            });
        }
    }
    found
}

fn mix(color: [u8; 3], other: [u8; 3], share: f32) -> [u8; 3] {
    let channel = |index: usize| {
        let (from, to) = (f32::from(color[index]), f32::from(other[index]));
        (from + (to - from) * share).round().clamp(0.0, 255.0) as u8
    };
    [channel(0), channel(1), channel(2)]
}

/// The place of a point in the scene, with its depth. A larger depth is nearer to the reader.
struct Lens {
    turn: Matrix,
    scale: f32,
    middle: (f32, f32),
}

impl Lens {
    fn of(structure: &Structure, view: &View, (width, height): (f32, f32)) -> Self {
        let room = (width.min(height) / 2.0 - EDGE).max(1.0);
        Self {
            turn: product(&view.turn, &structure.turn),
            scale: room / structure.radius * view.zoom,
            middle: (width / 2.0, height / 2.0),
        }
    }

    fn place(&self, at: Point) -> ((f32, f32), f32) {
        let [x, y, z] = apply(&self.turn, at);
        let (left, top) = self.middle;
        ((left + x * self.scale, top - y * self.scale), z)
    }

    fn dot(&self) -> f32 {
        (DOT * self.scale).clamp(DOTS.0, DOTS.1)
    }
}

fn line(from: (f32, f32), to: (f32, f32), width: f32, paint: Paint) -> Primitive {
    Primitive::Line {
        from,
        to,
        width,
        paint,
    }
}

impl Structure {
    /// The chain of a model that has a protein.
    pub fn new(model: &Model, placed: &Placed) -> Option<Self> {
        let residues = &model.chains.get(placed.chain)?.residues;
        let count = residues.len() as f32;
        let sum = residues
            .iter()
            .fold([0.0; 3], |sum, residue| add(sum, residue.at));
        let middle = times(sum, 1.0 / count.max(1.0));
        let moved = |residue: &Residue| Residue {
            at: minus(residue.at, middle),
            ..*residue
        };
        let residues: Vec<Residue> = residues.iter().map(moved).collect();
        let points: Vec<Point> = residues.iter().map(|residue| residue.at).collect();
        let far = points.iter().map(|point| dot(*point, *point).sqrt());
        let folds = folds(&model.chains, placed.chain);
        let (_, detail) = PARTS
            .into_iter()
            .find(|(most, _)| residues.len() <= *most)?;
        let mut parts = Vec::new();
        let mut start = 0;
        for run in residues.chunk_by(is_next) {
            let end = start + run.len();
            parts.extend(band(run, &folds[start..end], start, detail));
            start = end;
        }
        Some(Self {
            turn: sides(&points),
            radius: far.fold(1.0, f32::max),
            parts,
            residues: placed.places.iter().copied().zip(residues).collect(),
            predicted: model.predicted,
        })
    }

    /// The first and the last amino acid of the protein that the structure has.
    pub fn span(&self) -> Option<(u32, u32)> {
        let places = self.residues.iter().filter_map(|(place, _)| *place);
        Some((places.clone().min()?, places.max()?))
    }

    /// The place of an amino acid of the list in the protein, with the amino acid.
    pub fn residue(&self, index: usize) -> Option<&(Option<u32>, Residue)> {
        self.residues.get(index)
    }

    /// Each variant with its place in space. Of more than one at an amino acid, the gravest shows.
    fn dots(&self, sites: &[Site]) -> Vec<(usize, Point)> {
        let mut found: Vec<(usize, Point)> = Vec::new();
        let mut order: Vec<usize> = (0..sites.len()).collect();
        order.sort_by_key(|index| (sites[*index].at, sites[*index].kind));
        order.dedup_by_key(|index| sites[*index].at);
        for index in order {
            let is_own = |place: Option<u32>| place.map(u64::from) == Some(sites[index].at);
            let residue = self.residues.iter().find(|(place, _)| is_own(*place));
            found.extend(residue.map(|(_, residue)| (index, residue.at)));
        }
        found
    }

    fn color(&self, residue: usize) -> [u8; 3] {
        let score = self.residues[residue].1.score;
        let known = CONFIDENCE.iter().find(|(least, _)| score >= *least);
        known
            .filter(|_| self.predicted)
            .map_or(GRAY, |(_, color)| *color)
    }
}

/// The scene of a structure in an area. The amino acids of `strong` keep their colors while the
/// others are pale, and the part under the pointer has a ring.
pub fn scene(
    structure: &Structure,
    view: &View,
    area: (f32, f32),
    sites: &[Site],
    (strong, chosen): (Option<(u64, u64)>, Option<Spot>),
    background: [u8; 3],
) -> Vec<Primitive> {
    let lens = Lens::of(structure, view, area);
    let is_pale = |place: Option<u32>| {
        let is_in = |(first, last): (u64, u64)| {
            place.is_some_and(|place| (first..=last).contains(&u64::from(place)))
        };
        strong.is_some_and(|strong| !is_in(strong))
    };
    let mut found: Vec<(f32, Vec<Primitive>)> = Vec::with_capacity(structure.parts.len());
    for part in &structure.parts {
        let [(from, near), (to, far)] = part.ends.map(|end| lens.place(end));
        let depth = f32::midpoint(near, far);
        let across = part.sides.map(|side| apply(&lens.turn, side));
        let along = apply(&lens.turn, minus(part.ends[1], part.ends[0]));
        let is_band = part.halves[0] > 0.0 || part.halves[1] > 0.0;
        // A band that faces the reader is light, and its back is darker than its front.
        let face = unit(cross(along, across[0])).map_or(1.0, |face| face[2]);
        let light = match (is_band, face < 0.0) {
            (false, _) => 0.9,
            (true, false) => 0.72 + 0.28 * face,
            (true, true) => 0.6 - 0.22 * face,
        };
        let fog = FOG * (0.5 - depth / (2.0 * structure.radius)).clamp(0.0, 1.0);
        let color = mix([0; 3], structure.color(part.residue), light);
        let color = mix(color, background, fog);
        let place = structure.residues[part.residue].0;
        let color = if is_pale(place) {
            mix(color, background, PALE)
        } else {
            color
        };
        let paint = Paint::Rgb(color);
        if !is_band {
            let width = (LINE * lens.scale).max(1.5);
            found.push((depth, vec![line(from, to, width, paint)]));
            continue;
        }
        let edge = |end: (f32, f32), index: usize, side: f32| {
            let reach = part.halves[index] * lens.scale * side;
            (
                end.0 + across[index][0] * reach,
                end.1 - across[index][1] * reach,
            )
        };
        let corners = [
            edge(from, 0, 1.0),
            edge(to, 1, 1.0),
            edge(to, 1, -1.0),
            edge(from, 0, -1.0),
        ];
        // The lines fill the seam to the next part, and they show a band from its edge.
        let width = (THICK * lens.scale).max(1.0);
        let shape = vec![
            line(corners[0], corners[3], width, paint),
            line(corners[0], corners[1], width, paint),
            line(corners[3], corners[2], width, paint),
            Primitive::Ribbon { corners, paint },
        ];
        found.push((depth, shape));
    }
    let size = lens.dot();
    let mut above = Vec::new();
    for (index, at) in structure.dots(sites) {
        let (place, depth) = lens.place(at);
        let dot = |width, paint| line(place, place, width, paint);
        let own = dot(size, paint(sites[index].kind));
        if chosen == Some(Spot::Site(index)) {
            above.extend([dot(size + 4.0, Paint::Text), own]);
        } else {
            let edge = dot(size + 2.0, Paint::Rgb(background));
            // A dot stands in front of the band that goes through it.
            found.push((depth + HELIX, vec![edge, own]));
        }
    }
    if let Some(Spot::Residue(index)) = chosen
        && let Some((_, residue)) = structure.residues.get(index)
    {
        let (place, _) = lens.place(residue.at);
        above.push(line(place, place, DOTS.0, Paint::Text));
    }
    found.sort_by(|a, b| a.0.total_cmp(&b.0));
    found
        .into_iter()
        .flat_map(|(_, shape)| shape)
        .chain(above)
        .collect()
}

/// The variant or the amino acid at a place of the scene. The one nearest to the reader comes
/// first, and a variant comes before an amino acid.
pub fn spot(
    structure: &Structure,
    view: &View,
    area: (f32, f32),
    sites: &[Site],
    (x, y): (f32, f32),
) -> Option<Spot> {
    let lens = Lens::of(structure, view, area);
    let near = |at: Point, reach: f32| {
        let ((left, top), depth) = lens.place(at);
        ((left - x).hypot(top - y) <= reach).then_some(depth)
    };
    let front = |found: Vec<(usize, f32)>| {
        let first = found.into_iter().max_by(|a, b| a.1.total_cmp(&b.1));
        first.map(|(index, _)| index)
    };
    let reach = lens.dot() / 2.0 + 1.5;
    let dots = structure.dots(sites).into_iter();
    let dots = dots.filter_map(|(index, at)| Some((index, near(at, reach)?)));
    front(dots.collect()).map(Spot::Site).or_else(|| {
        let reach = (HELIX * lens.scale).clamp(4.0, 12.0);
        let all = structure.residues.iter().enumerate();
        let all = all.filter_map(|(index, (_, residue))| Some((index, near(residue.at, reach)?)));
        front(all.collect()).map(Spot::Residue)
    })
}

#[cfg(test)]
mod tests {
    use genie_core::protein::Kind;
    use genie_core::structure::{Chain, Model, Placed, Point, Residue};

    use super::{CONFIDENCE, GRAY, Site, Spot, Structure, View, dot, mix, product, scene, spot};
    use crate::protein::paint;
    use crate::scene::{Paint, Primitive};

    const AREA: (f32, f32) = (300.0, 200.0);
    const WHITE: [u8; 3] = [255; 3];

    /// A helix of some amino acids along the z axis, then a line of three more.
    fn model(helix: usize, predicted: bool) -> Model {
        let turn = |index: usize| {
            let angle = (index as f32 * 100.0).to_radians();
            [2.3 * angle.cos(), 2.3 * angle.sin(), index as f32 * 1.5]
        };
        let mut points: Vec<Point> = (0..helix).map(turn).collect();
        let end = points[helix - 1];
        points.extend((1..=3).map(|step| [end[0], end[1], end[2] + step as f32 * 3.8]));
        let residues = points.into_iter().zip(1..).map(|(at, number)| Residue {
            number,
            code: None,
            amino: b'A',
            at,
            score: if number <= 5 { 95.0 } else { 40.0 },
        });
        Model {
            chains: vec![Chain {
                name: "A".to_owned(),
                residues: residues.collect(),
            }],
            predicted,
        }
    }

    /// The first chain of a model, with its amino acids at the places from `first`.
    fn placed(first: u32, count: u32) -> Placed {
        Placed {
            chain: 0,
            places: (first..first + count).map(Some).collect(),
            same: count as usize,
        }
    }

    fn structure(predicted: bool) -> Structure {
        Structure::new(&model(20, predicted), &placed(101, 23)).unwrap()
    }

    fn drawn(structure: &Structure, sites: &[Site], chosen: Option<Spot>) -> Vec<Primitive> {
        scene(
            structure,
            &View::default(),
            AREA,
            sites,
            (None, chosen),
            WHITE,
        )
    }

    fn site(at: u64, kind: Kind) -> Site {
        Site { at, kind }
    }

    /// The structure fills the area from left to right, and the numbers are those of the protein.
    #[test]
    fn a_structure_fits_its_area() {
        let structure = structure(false);
        assert_eq!(structure.span(), Some((101, 123)));
        assert_eq!(structure.residue(1).unwrap().0, Some(102));
        let mut ends = (f32::MAX, f32::MIN);
        for primitive in drawn(&structure, &[], None) {
            let points = match primitive {
                Primitive::Line { from, to, .. } => vec![from, to],
                Primitive::Ribbon { corners, .. } => corners.to_vec(),
                other => panic!("{other:?}"),
            };
            for (x, y) in points {
                assert!((0.0..=AREA.0).contains(&x) && (0.0..=AREA.1).contains(&y));
                ends = (ends.0.min(x), ends.1.max(x));
            }
        }
        // The height is the shorter side of the area.
        assert!(
            ends.1 - ends.0 > 150.0 && ends.1 - ends.0 < 200.0,
            "{ends:?}"
        );
    }

    /// Helices are bands without their first and last amino acid, and the rest is a line. A gap in
    /// the chain has no part.
    #[test]
    fn helices_are_bands() {
        let bands = |structure: &Structure| {
            let scene = drawn(structure, &[], None);
            let is_band = |primitive: &&Primitive| matches!(primitive, Primitive::Ribbon { .. });
            scene.iter().filter(is_band).count()
        };
        let whole = structure(false);
        assert_eq!((bands(&whole), whole.parts.len()), (17 * 5, 22 * 5));
        let mut cut = model(20, false);
        cut.chains[0].residues.remove(10);
        let cut = Structure::new(&cut, &placed(1, 22)).unwrap();
        assert_eq!(cut.parts.len(), 20 * 5);
        assert_eq!(bands(&cut), (7 + 6) * 5);
    }

    fn colors(scene: &[Primitive]) -> Vec<[u8; 3]> {
        let color = |primitive: &Primitive| match primitive {
            Primitive::Line { paint, .. } | Primitive::Ribbon { paint, .. } => match paint {
                Paint::Rgb(color) => Some(*color),
                _ => None,
            },
            _ => None,
        };
        scene.iter().filter_map(color).collect()
    }

    /// A predicted structure has the colors of its confidence, and a measured one is gray.
    #[test]
    fn confidence_has_colors() {
        let is_gray = |color: &[u8; 3]| color[0] == color[1] && color[1] == color[2];
        assert!(
            colors(&drawn(&structure(false), &[], None))
                .iter()
                .all(is_gray)
        );
        let predicted = structure(true);
        assert_eq!(predicted.color(0), CONFIDENCE[0].1);
        assert_eq!(predicted.color(9), CONFIDENCE[3].1);
        assert_eq!(structure(false).color(0), GRAY);
        let found = colors(&drawn(&predicted, &[], None));
        let blue = |color: &[u8; 3]| i16::from(color[2]) - i16::from(color[0]);
        assert!(found.iter().any(|color| blue(color) > 40));
        assert!(found.iter().any(|color| blue(color) < -40));
    }

    /// The part with the pointer keeps its colors, and the others go to the background.
    #[test]
    fn other_parts_are_pale() {
        let structure = structure(false);
        let mean = |strong| {
            let scene = scene(
                &structure,
                &View::default(),
                AREA,
                &[],
                (strong, None),
                WHITE,
            );
            let colors = colors(&scene);
            colors.iter().map(|color| f32::from(color[0])).sum::<f32>() / colors.len() as f32
        };
        assert!(mean(Some((101, 110))) > mean(None) + 20.0);
        assert!((mean(Some((101, 123))) - mean(None)).abs() < 0.01);
        assert_eq!(mix([0, 100, 200], [100, 100, 0], 0.5), [50, 100, 100]);
    }

    /// An amino acid has one dot, with the gravest of its variants. Variants outside the structure
    /// have none.
    #[test]
    fn variants_are_dots_at_their_amino_acids() {
        let structure = structure(false);
        let sites = [
            site(5, Kind::Missense),
            site(110, Kind::Synonymous),
            site(110, Kind::Truncating),
            site(121, Kind::Missense),
        ];
        let dots = |chosen| {
            let scene = drawn(&structure, &sites, chosen);
            let dot = |primitive: &Primitive| match primitive {
                Primitive::Line {
                    from, to, paint, ..
                } if from == to && !matches!(paint, Paint::Rgb(_)) => Some((*from, *paint)),
                _ => None,
            };
            scene.iter().filter_map(dot).collect::<Vec<_>>()
        };
        let found = dots(None);
        let mut paints: Vec<Paint> = found.iter().map(|(_, paint)| *paint).collect();
        paints.sort_by_key(|own| *own == paint(Kind::Missense));
        assert_eq!(paints, [paint(Kind::Truncating), paint(Kind::Missense)]);
        let at = |kind| found.iter().find(|(_, own)| *own == paint(kind)).unwrap().0;
        let under = |place| spot(&structure, &View::default(), AREA, &sites, place);
        assert_eq!(under(at(Kind::Truncating)), Some(Spot::Site(2)));
        assert_eq!(under(at(Kind::Missense)), Some(Spot::Site(3)));
        assert_eq!(under((2.0, 2.0)), None);
        // The chosen dot has a ring, and it is over all others.
        let chosen = dots(Some(Spot::Site(2)));
        let last: Vec<Paint> = chosen[1..].iter().map(|(_, paint)| *paint).collect();
        assert_eq!(last, [Paint::Text, paint(Kind::Truncating)]);
        // Without a variant, the amino acid itself is under the pointer.
        let bare = spot(&structure, &View::default(), AREA, &[], at(Kind::Missense));
        assert_eq!(bare, Some(Spot::Residue(20)));
        let ring = drawn(&structure, &[], bare);
        assert!(matches!(
            ring.last(),
            Some(Primitive::Line {
                paint: Paint::Text,
                ..
            })
        ));
    }

    /// A pull turns the structure without a change of its shape. A pull back undoes it.
    #[test]
    fn a_pull_turns_the_structure() {
        let view = View::default().pulled(80.0, 0.0);
        let back = view.pulled(-80.0, 0.0);
        for (row, own) in back.turn.iter().zip(View::default().turn) {
            for (value, own) in row.iter().zip(own) {
                assert!((value - own).abs() < 1e-5);
            }
        }
        let view = view.pulled(30.0, -50.0);
        for (index, row) in view.turn.iter().enumerate() {
            for (other, column) in view.turn.iter().enumerate() {
                let wanted = if index == other { 1.0 } else { 0.0 };
                assert!((dot(*row, *column) - wanted).abs() < 1e-5);
            }
        }
        // A pull to the right brings the front to the right, and a pull down brings it down.
        let right = View::default().pulled(20.0, 0.0);
        assert!(super::apply(&right.turn, [0.0, 0.0, 1.0])[0] > 0.1);
        let down = View::default().pulled(0.0, 20.0);
        assert!(super::apply(&down.turn, [0.0, 0.0, 1.0])[1] < -0.1);
        let same = View::default().turn;
        assert_eq!(product(&same, &same), same);
    }

    #[test]
    fn the_zoom_has_limits() {
        let structure = structure(false);
        let wide = |view: View| {
            let scene = scene(&structure, &view, AREA, &[], (None, None), WHITE);
            let x = scene.iter().filter_map(|primitive| match primitive {
                Primitive::Line { from, .. } => Some(from.0),
                _ => None,
            });
            x.clone().fold(f32::MIN, f32::max) - x.fold(f32::MAX, f32::min)
        };
        let whole = wide(View::default());
        assert!((wide(View::default().zoomed(2.0)) / whole - 2.0).abs() < 0.05);
        assert!((wide(View::default().zoomed(1e6)) / whole - 12.0).abs() < 0.2);
        assert!((wide(View::default().zoomed(1e-6)) / whole - 0.5).abs() < 0.05);
    }

    /// A chain of one amino acid, or with all of them at one place, gives no fault.
    #[test]
    fn small_chains_have_a_scene() {
        let one = |count: i32| {
            let residue = |number| Residue {
                number,
                code: None,
                amino: b'A',
                at: [1.0, 1.0, 1.0],
                score: 0.0,
            };
            Model {
                chains: vec![Chain {
                    name: String::new(),
                    residues: (1..=count).map(residue).collect(),
                }],
                predicted: false,
            }
        };
        for count in [0, 1, 2, 5] {
            let structure = Structure::new(&one(count), &placed(1, count as u32)).unwrap();
            let sites = [site(1, Kind::Missense)];
            let scene = drawn(&structure, &sites, Some(Spot::Residue(7)));
            assert_eq!(scene.is_empty(), count == 0);
        }
        assert_eq!(Structure::new(&Model::default(), &placed(1, 0)), None);
    }
}
