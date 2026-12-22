//! The scene of a circular view. The contigs are around a circle, and the data of the tracks is in
//! rings under them. Links between two places are curves in the middle.

use std::f64::consts::TAU;

use genie_core::circle::{Circle, apart};
use genie_core::{Hue, Region, Strand, grouped};

use crate::ruler;
use crate::scene::{Align, Font, Paint, Primitive};

/// The space around the circle, for the names over and under it and at its sides.
const MARGIN: f32 = 26.0;
/// The space at each side for the names of features.
const SIDE: f32 = 130.0;
/// The thickness of the ring of the contigs, of a ring of values and of a ring of features.
const CONTIG: f32 = 8.0;
const VALUES: f32 = 28.0;
const FEATURES: f32 = 20.0;
/// The space between two rings.
const GAP: f32 = 5.0;
/// The space of a number of a position over and under it, and the width of a letter.
const AROUND: f32 = 5.0;
const LETTER: f32 = 5.6;
/// The part of the radius that the rings can have. The rest is for the links.
const MOST_RINGS: f32 = 0.6;
const LABEL: f32 = 10.0;
const LINE: f32 = 13.0;
/// The space from the circle to the names of features.
const LEADER: f32 = 24.0;
/// The steps of an arc and of a curve, as a part of a turn and as a number.
const ARC_STEP: f64 = 1.0 / 240.0;
const CURVE_STEPS: usize = 32;
/// The largest distance of the pointer from a link, in pixels.
const NEAR: f32 = 4.0;
/// The least length of an arrow that has a head, in pixels.
const ARROW: f32 = 7.0;

/// A value of a track over a region, from 0 to 1.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bar {
    pub contig: usize,
    pub span: Region,
    pub value: f32,
}

/// A feature of a track.
#[derive(Debug, Clone, PartialEq)]
pub struct Block {
    pub contig: usize,
    pub parts: Vec<Region>,
    pub strand: Strand,
    pub name: String,
    pub color: Option<[u8; 3]>,
}

impl Block {
    fn span(&self) -> Region {
        let hull = self.parts.iter().copied().reduce(Region::hull);
        hull.unwrap_or(Region::between(0, 0))
    }
}

/// The data of a track in a ring.
#[derive(Debug, Clone, PartialEq)]
pub enum Data {
    Values(Vec<Bar>),
    Features(Vec<Block>),
}

#[derive(Debug, Clone, PartialEq)]
pub struct Ring {
    pub hue: Hue,
    pub data: Data,
}

/// A link between two places.
#[derive(Debug, Clone, PartialEq)]
pub struct Chord {
    pub ends: [(usize, u64); 2],
    pub paint: Paint,
}

/// A line of the legend, with the color of a ring or of a kind of links.
#[derive(Debug, Clone, PartialEq)]
pub struct Entry {
    pub paint: Paint,
    /// Whether the entry is about links. Else it is about a ring.
    pub link: bool,
    pub words: String,
}

/// What the scene shows.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Picture {
    pub circle: Circle,
    /// The name of each contig, and its bands with their stain.
    pub names: Vec<String>,
    pub bands: Vec<Vec<(Region, Paint)>>,
    /// The rings from the outside.
    pub rings: Vec<Ring>,
    pub chords: Vec<Chord>,
    /// The rings show in the upper left corner, and the links in the lower left one.
    pub legend: Vec<Entry>,
}

/// A part of the scene under the pointer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Hit {
    Chord(usize),
    /// A feature of a ring.
    Block(usize, usize),
    /// A position of a contig.
    Place(usize, u64),
}

/// The middle and the radii of the parts of a scene.
struct Layout {
    middle: (f32, f32),
    outer: f32,
    /// The outer and the inner radius of each ring.
    rings: Vec<(f32, f32)>,
    /// The radius of the ends of the links.
    inner: f32,
}

impl Layout {
    fn of(picture: &Picture, (width, height): (f32, f32)) -> Self {
        let side = if picture.has_names() { SIDE } else { MARGIN };
        let outer = (height / 2.0 - MARGIN).min(width / 2.0 - side).max(20.0);
        let thick = |ring: &Ring| match ring.data {
            Data::Values(_) => VALUES,
            Data::Features(_) => FEATURES,
        };
        let numbers = picture
            .numbers()
            .map(|(_, words)| wide(&words) + 2.0 * AROUND);
        let numbers = numbers.fold(0.0, f32::max);
        let wanted: f32 = picture.rings.iter().map(|ring| thick(ring) + GAP).sum();
        // Many rings share the room, so that the links have the rest.
        let room = outer * MOST_RINGS - CONTIG - numbers;
        let scale = (room / wanted.max(1.0)).clamp(0.1, 1.0);
        let mut radius = outer - CONTIG - numbers;
        let rings = picture.rings.iter().map(|ring| {
            let top = radius - GAP * scale;
            radius = top - thick(ring) * scale;
            (top, radius)
        });
        Self {
            middle: (width / 2.0, height / 2.0),
            outer,
            rings: rings.collect(),
            inner: radius - GAP,
        }
    }

    /// The point at a place and a radius.
    fn point(&self, turn: f64, radius: f32) -> (f32, f32) {
        let (sin, cos) = (turn * TAU).sin_cos();
        (
            self.middle.0 + radius * sin as f32,
            self.middle.1 - radius * cos as f32,
        )
    }

    /// The place and the radius of a point.
    fn place(&self, (x, y): (f32, f32)) -> (f64, f32) {
        let (across, down) = (x - self.middle.0, y - self.middle.1);
        let turn = f64::from(across).atan2(f64::from(-down)) / TAU;
        (turn.rem_euclid(1.0), across.hypot(down))
    }

    /// The points of an arc from one place to another.
    fn arc(&self, (from, to): (f64, f64), radius: f32) -> Vec<(f32, f32)> {
        let steps = ((to - from).abs() / ARC_STEP).ceil().max(1.0) as usize;
        let point = |step| from + (to - from) * step as f64 / steps as f64;
        (0..=steps)
            .map(|step| self.point(point(step), radius))
            .collect()
    }

    /// The part of a ring between two places. It is a pixel wide or more.
    fn sector(&self, (from, to): (f64, f64), (top, bottom): (f32, f32), paint: Paint) -> Primitive {
        let least = 1.0 / (TAU * f64::from(top.max(1.0)));
        let to = to.max(from + least);
        let mut points = self.arc((from, to), top);
        points.extend(self.arc((to, from), bottom));
        Primitive::Path {
            points,
            width: None,
            paint,
        }
    }

    /// The points of a link. A link between near places stays near the circle.
    fn curve(&self, circle: &Circle, chord: &Chord) -> Vec<(f32, f32)> {
        let [from, to] = chord
            .ends
            .map(|(contig, position)| circle.turn(contig, position));
        let (start, end) = (self.point(from, self.inner), self.point(to, self.inner));
        let away = apart(from, to);
        // The control point is on the middle of the shorter way. For places that are far from
        // each other, it is near the middle of the circle.
        let middle = if (from - to).abs() <= 0.5 {
            f64::midpoint(from, to)
        } else {
            f64::midpoint(from, to) + 0.5
        };
        let depth = (1.0 - (away * 2.0).sqrt() as f32 * 1.1).max(0.0);
        let control = self.point(middle, self.inner * depth);
        (0..=CURVE_STEPS)
            .map(|step| {
                let t = step as f32 / CURVE_STEPS as f32;
                let (a, b, c) = ((1.0 - t).powi(2), 2.0 * t * (1.0 - t), t * t);
                (
                    a * start.0 + b * control.0 + c * end.0,
                    a * start.1 + b * control.1 + c * end.1,
                )
            })
            .collect()
    }
}

impl Picture {
    /// Whether the features have names around the circle, which is so for a single contig.
    fn has_names(&self) -> bool {
        let named = |ring: &Ring| matches!(ring.data, Data::Features(_));
        self.circle.count() == 1 && self.rings.iter().any(named)
    }

    /// The positions with a number around a single contig, which are 4 to 10.
    fn numbers(&self) -> impl Iterator<Item = (u64, String)> {
        let single = self.circle.count() == 1;
        let length = if single { self.circle.length(0) } else { 0 };
        let step = ruler::major_step(1.0, length as f64 / 10.0).max(1);
        let positions = (0..length).step_by(step as usize);
        let positions = positions.filter(move |position| position + step / 2 < length.max(step));
        positions.map(move |position| (position, ruler::label(position, step)))
    }

    fn turns(&self, contig: usize, region: Region) -> (f64, f64) {
        (
            self.circle.turn(contig, region.start()),
            self.circle.turn(contig, region.end()),
        )
    }
}

fn wide(words: &str) -> f32 {
    words.chars().count() as f32 * LETTER
}

fn label(content: String, (x, y): (f32, f32), paint: Paint, align: Align) -> Primitive {
    Primitive::Text {
        x,
        y,
        content: content.into(),
        size: LABEL,
        paint,
        font: Font::Ui,
        align,
    }
}

/// The ring of the contigs with their bands, and their names around it.
fn contigs(scene: &mut Vec<Primitive>, picture: &Picture, layout: &Layout) {
    let circle = &picture.circle;
    let ring = (layout.outer, layout.outer - CONTIG);
    let several = circle.count() > 1;
    let mut last = f64::NEG_INFINITY;
    for (contig, name) in picture.names.iter().enumerate() {
        let whole = Region::between(0, circle.length(contig));
        let turns = picture.turns(contig, whole);
        scene.push(layout.sector(turns, ring, Paint::Coverage));
        let bands = picture.bands.get(contig).into_iter().flatten();
        for (region, paint) in bands {
            scene.push(layout.sector(picture.turns(contig, *region), ring, *paint));
        }
        // A name shows when it has room after the last one.
        let middle = f64::midpoint(turns.0, turns.1);
        let share = f64::from(wide(name) + 4.0) / (TAU * f64::from(layout.outer));
        if several && middle - share / 2.0 > last {
            let at = layout.point(middle, layout.outer + 11.0);
            scene.push(label(name.clone(), at, Paint::Text, Align::Center));
            last = middle + share / 2.0;
        }
    }
    if let ([name], 1) = (picture.names.as_slice(), circle.count()) {
        let (x, y) = layout.middle;
        let length = format!("{} bp", grouped(circle.length(0)));
        if layout.inner > 40.0 {
            scene.push(label(
                name.clone(),
                (x, y - 7.0),
                Paint::Text,
                Align::Center,
            ));
            scene.push(label(length, (x, y + 7.0), Paint::Muted, Align::Center));
        }
    }
}

/// The numbers of the positions of a single contig, under its ring.
fn numbers(scene: &mut Vec<Primitive>, picture: &Picture, layout: &Layout) {
    let radius = layout.outer - CONTIG;
    for (position, words) in picture.numbers() {
        let turn = picture.circle.turn(0, position);
        scene.push(Primitive::Path {
            points: vec![layout.point(turn, radius), layout.point(turn, radius - 3.0)],
            width: Some(1.0),
            paint: Paint::Muted,
        });
        // A number is wide, so at the sides of the circle its middle is farther from the ring.
        let aside = (turn * TAU).sin().abs() as f32;
        let away = AROUND + LABEL / 2.0 + aside * (wide(&words) - LABEL).max(0.0) / 2.0;
        let at = layout.point(turn, radius - away);
        scene.push(label(words, at, Paint::Muted, Align::Center));
    }
}

/// The legend in the two corners at the left. The words are cut before the circle.
fn legend(scene: &mut Vec<Primitive>, picture: &Picture, layout: &Layout, height: f32) {
    let of = |link: bool| {
        picture
            .legend
            .iter()
            .filter(move |entry| entry.link == link)
    };
    let count = of(true).count() as f32;
    let tops = [LINE, height - LINE * count];
    for (link, top) in [false, true].into_iter().zip(tops) {
        for (index, entry) in of(link).enumerate() {
            let y = top + index as f32 * (LINE + 1.0);
            let away = ((y - layout.middle.1).abs() - LINE).max(0.0);
            let circle = layout.outer + MARGIN;
            let reach = (circle.powi(2) - away.powi(2)).max(0.0).sqrt();
            let room = ((layout.middle.0 - reach - 30.0) / LETTER).max(0.0) as usize;
            let words = &entry.words;
            let words = if words.chars().count() <= room {
                words.clone()
            } else if room >= 4 {
                let start: String = words.chars().take(room - 1).collect();
                format!("{}…", start.trim_end())
            } else {
                continue;
            };
            let (tall, wide) = if link { (2.0, 12.0) } else { (8.0, 8.0) };
            scene.push(Primitive::Rect {
                x: 12.0,
                y: y - tall / 2.0,
                width: wide,
                height: tall,
                paint: entry.paint,
            });
            scene.push(label(words, (28.0, y), Paint::Text, Align::Start));
        }
    }
}

/// The shape of a feature. A feature with a strand has an arrow at its end. The forward strand is
/// in the outer half of the ring, and the reverse strand is in the inner half.
fn block(
    picture: &Picture,
    layout: &Layout,
    block: &Block,
    (top, bottom): (f32, f32),
    paint: Paint,
) -> Vec<Primitive> {
    let middle = f32::midpoint(top, bottom);
    let (top, bottom) = match block.strand {
        Strand::Forward => (top, middle + 0.5),
        Strand::Reverse => (middle - 0.5, bottom),
        Strand::Unknown => (top - 2.0, bottom + 2.0),
    };
    let mut shapes = Vec::new();
    let span = block.span();
    if block.parts.len() > 1 {
        let (from, to) = picture.turns(block.contig, span);
        shapes.push(Primitive::Path {
            points: layout.arc((from, to), f32::midpoint(top, bottom)),
            width: Some(1.0),
            paint,
        });
    }
    let last = match block.strand {
        Strand::Forward => block.parts.iter().map(|part| part.end()).max(),
        Strand::Reverse => block.parts.iter().map(|part| part.start()).min(),
        Strand::Unknown => None,
    };
    for part in &block.parts {
        let (from, to) = picture.turns(block.contig, *part);
        let head = f64::from(ARROW * 0.7 / top.max(1.0)) / TAU;
        let long = (to - from) * TAU * f64::from(top) >= f64::from(ARROW);
        let tip = f32::midpoint(top, bottom);
        let points = match block.strand {
            Strand::Forward if long && Some(part.end()) == last => {
                let mut points = layout.arc((from, to - head), top);
                points.push(layout.point(to, tip));
                points.extend(layout.arc((to - head, from), bottom));
                points
            }
            Strand::Reverse if long && Some(part.start()) == last => {
                let mut points = layout.arc((to, from + head), top);
                points.push(layout.point(from, tip));
                points.extend(layout.arc((from + head, to), bottom));
                points
            }
            _ => {
                shapes.push(layout.sector((from, to), (top, bottom), paint));
                continue;
            }
        };
        shapes.push(Primitive::Path {
            points,
            width: None,
            paint,
        });
    }
    shapes
}

fn block_paint(block: &Block, hue: Hue) -> Paint {
    block.color.map_or(Paint::Hue(hue), Paint::Rgb)
}

fn rings(scene: &mut Vec<Primitive>, picture: &Picture, layout: &Layout, chosen: Option<Hit>) {
    for (index, (ring, (top, bottom))) in picture.rings.iter().zip(&layout.rings).enumerate() {
        match &ring.data {
            Data::Values(bars) => {
                for contig in 0..picture.circle.count() {
                    let whole = Region::between(0, picture.circle.length(contig));
                    let line = (*bottom + 1.0, *bottom);
                    scene.push(layout.sector(picture.turns(contig, whole), line, Paint::Line));
                }
                for bar in bars.iter().filter(|bar| bar.value > 0.0) {
                    let height = (top - bottom) * bar.value.min(1.0);
                    let radii = (bottom + height.max(0.5), *bottom);
                    let turns = picture.turns(bar.contig, bar.span);
                    scene.push(layout.sector(turns, radii, Paint::Hue(ring.hue)));
                }
            }
            Data::Features(blocks) => {
                for (at, one) in blocks.iter().enumerate() {
                    let paint = if chosen == Some(Hit::Block(index, at)) {
                        Paint::Text
                    } else {
                        block_paint(one, ring.hue)
                    };
                    scene.extend(block(picture, layout, one, (*top, *bottom), paint));
                }
            }
        }
    }
}

/// The places of names at one side of the circle, so that they do not overlap. Each name is near
/// the height that it wants, and the names stay in the order of these heights.
fn spread(wanted: &[f32], (top, bottom): (f32, f32)) -> Vec<f32> {
    let mut found = wanted.to_vec();
    let mut least = top;
    for y in &mut found {
        *y = y.max(least);
        least = *y + LINE;
    }
    let mut most = bottom;
    for y in found.iter_mut().rev() {
        *y = y.min(most);
        most = *y - LINE;
    }
    found
}

/// The names of the features of a single contig around the circle, with a line to each feature. The
/// longest features come first when not all names have room.
fn names(scene: &mut Vec<Primitive>, picture: &Picture, layout: &Layout, height: f32) {
    if !picture.has_names() {
        return;
    }
    let (top, bottom) = (LINE / 2.0, height - LINE / 2.0);
    let room = ((bottom - top) / LINE) as usize + 1;
    let blocks = picture.rings.iter().filter_map(|ring| match &ring.data {
        Data::Features(blocks) => Some(blocks),
        Data::Values(_) => None,
    });
    let named = blocks.flatten().filter(|block| !block.name.is_empty());
    let mut sides: [Vec<(&Block, f64)>; 2] = Default::default();
    for block in named {
        let (from, to) = picture.turns(block.contig, block.span());
        let turn = f64::midpoint(from, to);
        sides[usize::from(turn >= 0.5)].push((block, turn));
    }
    for (side, mut found) in sides.into_iter().enumerate() {
        found.sort_by_key(|(block, _)| std::cmp::Reverse(block.span().len()));
        found.truncate(room);
        let wants = |turn: f64| layout.point(turn, layout.outer + LEADER).1;
        found.sort_by(|a, b| wants(a.1).total_cmp(&wants(b.1)));
        let wanted: Vec<f32> = found.iter().map(|(_, turn)| wants(*turn)).collect();
        let places = spread(&wanted, (top, bottom));
        for ((block, turn), y) in found.into_iter().zip(places) {
            // A name near the top or the bottom of the circle can be nearer to its middle line. All
            // of the name is out of the circle.
            let away = ((y - layout.middle.1).abs() - LINE).clamp(0.0, layout.outer);
            let reach = (layout.outer.powi(2) - away.powi(2)).sqrt() + LEADER;
            let way = if side == 0 { 1.0 } else { -1.0 };
            let x = layout.middle.0 + way * reach;
            let points = vec![
                layout.point(turn, layout.outer + 2.0),
                layout.point(turn, layout.outer + 7.0),
                (x - way * 3.0, y),
            ];
            scene.push(Primitive::Path {
                points,
                width: Some(0.75),
                paint: Paint::Coverage,
            });
            let align = if side == 0 { Align::Start } else { Align::End };
            scene.push(label(block.name.clone(), (x, y), Paint::Text, align));
        }
    }
}

/// The scene in a size, with the part under the pointer in a stronger color.
pub fn scene(picture: &Picture, size: (f32, f32), chosen: Option<Hit>) -> Vec<Primitive> {
    let layout = Layout::of(picture, size);
    let mut scene = Vec::new();
    for (index, chord) in picture.chords.iter().enumerate() {
        if chosen != Some(Hit::Chord(index)) {
            scene.push(Primitive::Path {
                points: layout.curve(&picture.circle, chord),
                width: Some(1.0),
                paint: chord.paint,
            });
        }
    }
    if let Some(Hit::Chord(index)) = chosen
        && let Some(chord) = picture.chords.get(index)
    {
        scene.push(Primitive::Path {
            points: layout.curve(&picture.circle, chord),
            width: Some(2.5),
            paint: Paint::Text,
        });
    }
    rings(&mut scene, picture, &layout, chosen);
    contigs(&mut scene, picture, &layout);
    numbers(&mut scene, picture, &layout);
    names(&mut scene, picture, &layout, size.1);
    legend(&mut scene, picture, &layout, size.1);
    scene
}

/// The distance of a point from a line between two points.
fn distance((x, y): (f32, f32), a: (f32, f32), b: (f32, f32)) -> f32 {
    let (across, down) = (b.0 - a.0, b.1 - a.1);
    let long = across * across + down * down;
    let along = ((x - a.0) * across + (y - a.1) * down) / long.max(1e-6);
    let along = along.clamp(0.0, 1.0);
    (x - a.0 - along * across).hypot(y - a.1 - along * down)
}

/// The part of the scene at a point. In the rings, a feature comes first, then the position there.
pub fn hit(picture: &Picture, size: (f32, f32), point: (f32, f32)) -> Option<Hit> {
    let layout = Layout::of(picture, size);
    let (turn, radius) = layout.place(point);
    if radius <= layout.inner {
        let nearest = picture.chords.iter().enumerate().map(|(index, chord)| {
            let points = layout.curve(&picture.circle, chord);
            let parts = points.windows(2);
            let away = parts.map(|part| distance(point, part[0], part[1]));
            (index, away.fold(f32::INFINITY, f32::min))
        });
        let nearest = nearest.filter(|(_, away)| *away <= NEAR);
        let nearest = nearest.min_by(|a, b| a.1.total_cmp(&b.1));
        return nearest.map(|(index, _)| Hit::Chord(index));
    }
    if radius > layout.outer + 2.0 {
        return None;
    }
    let (contig, position) = picture.circle.at(turn)?;
    let ring = (layout.rings.iter()).position(|(top, bottom)| (*bottom..=*top).contains(&radius));
    let feature = ring.and_then(|ring| {
        let Data::Features(blocks) = &picture.rings[ring].data else {
            return None;
        };
        let (top, bottom) = layout.rings[ring];
        let outer = radius >= f32::midpoint(top, bottom);
        // A small feature is two pixels wide or more for the pointer.
        let bases = picture.circle.length(contig) as f64 / (TAU * f64::from(radius.max(1.0)));
        let slack = (bases * 1.5) as u64;
        let is_here = |block: &Block| {
            let on_strand = match block.strand {
                Strand::Forward => outer,
                Strand::Reverse => !outer,
                Strand::Unknown => true,
            };
            let span = block.span().expand(slack, u64::MAX);
            on_strand && block.contig == contig && span.contains(position)
        };
        let shortest = blocks
            .iter()
            .enumerate()
            .filter(|(_, block)| is_here(block));
        let shortest = shortest.min_by_key(|(_, block)| block.span().len());
        shortest.map(|(at, _)| Hit::Block(ring, at))
    });
    Some(feature.unwrap_or(Hit::Place(contig, position)))
}

#[cfg(test)]
mod tests {
    use genie_core::circle::Circle;
    use genie_core::{Hue, Region, Strand};

    use super::{Bar, Block, Chord, Data, Entry, Hit, Layout, Picture, Ring};
    use super::{CONTIG, LINE, MARGIN};
    use super::{distance, hit, scene, spread};
    use crate::scene::{Align, Paint, Primitive};

    const SIZE: (f32, f32) = (800.0, 500.0);

    fn block(start: u64, end: u64, strand: Strand, name: &str) -> Block {
        Block {
            contig: 0,
            parts: vec![Region::between(start, end)],
            strand,
            name: name.to_owned(),
            color: None,
        }
    }

    fn plasmid() -> Picture {
        Picture {
            circle: Circle::new(&[4_000], 0.0),
            names: vec!["pTest".to_owned()],
            bands: Vec::new(),
            rings: vec![
                Ring {
                    hue: Hue::Blue,
                    data: Data::Features(vec![
                        block(500, 1_500, Strand::Forward, "AmpR"),
                        block(2_000, 2_600, Strand::Reverse, "ori"),
                    ]),
                },
                Ring {
                    hue: Hue::Green,
                    data: Data::Values(vec![Bar {
                        contig: 0,
                        span: Region::between(0, 1_000),
                        value: 0.5,
                    }]),
                },
            ],
            chords: vec![Chord {
                ends: [(0, 0), (0, 2_000)],
                paint: Paint::Hue(Hue::Vermillion),
            }],
            legend: Vec::new(),
        }
    }

    fn genome() -> Picture {
        Picture {
            circle: Circle::new(&[1_000, 500, 10], 0.01),
            names: ["1", "2", "M"].map(str::to_owned).to_vec(),
            bands: vec![vec![(Region::between(0, 100), Paint::Stain(50))]],
            ..Picture::default()
        }
    }

    fn texts(scene: &[Primitive]) -> Vec<(String, f32, f32)> {
        let text = |primitive: &Primitive| match primitive {
            Primitive::Text { content, x, y, .. } => Some((content.to_string(), *x, *y)),
            _ => None,
        };
        scene.iter().filter_map(text).collect()
    }

    #[test]
    fn places_go_clockwise_from_the_top() {
        let picture = plasmid();
        let layout = Layout::of(&picture, SIZE);
        assert!((layout.outer - (250.0 - MARGIN)).abs() < 0.01);
        let near = |(x, y): (f32, f32), at: (f32, f32)| (x - at.0).hypot(y - at.1) < 0.01;
        assert!(near(layout.point(0.0, 100.0), (400.0, 150.0)));
        assert!(near(layout.point(0.25, 100.0), (500.0, 250.0)));
        assert!(near(layout.point(0.75, 100.0), (300.0, 250.0)));
        for turn in [0.1, 0.4, 0.6, 0.9] {
            let (found, radius) = layout.place(layout.point(turn, 80.0));
            assert!((found - turn).abs() < 1e-6 && (radius - 80.0).abs() < 1e-3);
        }
        assert!(layout.inner > 0.0 && layout.rings[0].0 < layout.outer - CONTIG);
        assert!(layout.rings[1].0 < layout.rings[0].1);
    }

    /// The names of the features are at the side of their feature, and the contig has its name and
    /// its length in the middle.
    #[test]
    fn a_plasmid_has_the_names_of_its_features() {
        let picture = plasmid();
        let scene = scene(&picture, SIZE, None);
        let texts = texts(&scene);
        let place = |words: &str| {
            let found = texts.iter().find(|(name, ..)| name == words);
            let (_, x, y) = found.unwrap_or_else(|| panic!("{words}"));
            (*x, *y)
        };
        assert!(
            place("AmpR").0 > 600.0,
            "at 1,000 of 4,000, which is at the right"
        );
        assert!(place("ori").0 < 400.0);
        assert_eq!(place("pTest").0, 400.0);
        assert_eq!(place("4,000 bp").0, 400.0);
        assert!(
            texts
                .iter()
                .all(|(_, x, y)| (0.0..=800.0).contains(x) && (0.0..=500.0).contains(y))
        );
        // One stroke for the link, and one for each number and each name.
        let strokes = scene
            .iter()
            .filter(|part| matches!(part, Primitive::Path { width: Some(_), .. }));
        assert_eq!(strokes.count(), 1 + texts.len() - 4 + 2);
    }

    /// No number and no name of a feature is on the ring of the contig, also not at the top and at
    /// the bottom.
    #[test]
    fn words_do_not_touch_the_ring() {
        let mut picture = plasmid();
        let blocks = (0..20).map(|at| {
            let start = at * 200;
            block(start, start + 100, Strand::Forward, "A long name")
        });
        picture.rings[0].data = Data::Features(blocks.collect());
        let layout = Layout::of(&picture, SIZE);
        let scene = scene(&picture, SIZE, None);
        for primitive in &scene {
            let Primitive::Text {
                content,
                x,
                y,
                align,
                ..
            } = primitive
            else {
                continue;
            };
            let long = super::wide(content);
            let left = match align {
                Align::Start => *x,
                Align::Center => x - long / 2.0,
                Align::End => x - long,
            };
            for corner in [
                (left, y - 5.0),
                (left + long, y - 5.0),
                (left, y + 5.0),
                (left + long, y + 5.0),
            ] {
                let (_, radius) = layout.place(corner);
                let outside = radius >= layout.outer;
                assert!(
                    outside || radius <= layout.outer - CONTIG,
                    "{content} at {x}, {y}"
                );
                let named = content == "A long name";
                assert!(outside == named, "{content} at {x}, {y}");
                if !named && content.ends_with("kb") {
                    assert!(radius >= layout.rings[0].0 - 1.0, "{content} at {x}, {y}");
                }
            }
        }
        assert_eq!(
            texts(&scene)
                .iter()
                .filter(|(name, ..)| name == "A long name")
                .count(),
            20
        );
    }

    /// The rings are in the upper corner and the links in the lower one. Long words are cut before
    /// the circle.
    #[test]
    fn the_legend_is_in_the_corners() {
        let mut picture = genome();
        let entry = |link, words: &str| Entry {
            paint: Paint::Hue(Hue::Blue),
            link,
            words: words.to_owned(),
        };
        picture.legend = vec![
            entry(false, "depth 0-50"),
            entry(true, "12 deletions"),
            entry(true, "3 breakends"),
            entry(false, &"long ".repeat(50)),
        ];
        let found = texts(&scene(&picture, SIZE, None));
        let place = |words: &str| {
            let found = found.iter().find(|(name, ..)| name.starts_with(words));
            found.cloned().unwrap()
        };
        assert!(place("depth").2 < place("long").2 && place("long").2 < 60.0);
        assert!(place("12").2 > 440.0 && place("3 b").2 > place("12").2 && place("3 b").2 < 500.0);
        let (words, x, y) = place("long");
        assert!(words.ends_with('…'));
        let layout = Layout::of(&picture, SIZE);
        let (_, radius) = layout.place((x + super::wide(&words), y));
        assert!(radius > layout.outer, "{words}");
        let narrow = texts(&scene(&picture, (200.0, 200.0), None));
        assert!(
            narrow
                .iter()
                .all(|(words, ..)| !words.starts_with("12 deletions"))
        );
    }

    #[test]
    fn names_do_not_overlap() {
        let found = spread(&[10.0, 12.0, 13.0, 100.0], (0.0, 200.0));
        assert_eq!(found, [10.0, 10.0 + LINE, 10.0 + 2.0 * LINE, 100.0]);
        let low = spread(&[190.0, 195.0, 199.0], (0.0, 200.0));
        assert_eq!(low, [200.0 - 2.0 * LINE, 200.0 - LINE, 200.0]);
        assert_eq!(spread(&[], (0.0, 10.0)), [0.0; 0]);
    }

    /// A contig without room for its name has none. The bands lie on the ring of their contig.
    #[test]
    fn a_genome_has_the_names_of_its_contigs() {
        let picture = genome();
        let scene = scene(&picture, SIZE, None);
        let names: Vec<String> = texts(&scene).into_iter().map(|(name, ..)| name).collect();
        assert_eq!(names, ["1", "2", "M"]);
        let bands = scene.iter().filter(|part| {
            matches!(
                part,
                Primitive::Path {
                    paint: Paint::Stain(50),
                    ..
                }
            )
        });
        assert_eq!(bands.count(), 1);
        let small = Picture {
            circle: Circle::new(&[1_000_000, 10, 10, 10], 0.0001),
            names: ["1", "2", "3", "4"].map(str::to_owned).to_vec(),
            ..picture
        };
        let shown = texts(&super::scene(&small, SIZE, None));
        assert_eq!(shown.len(), 2, "{shown:?}");
    }

    #[test]
    fn the_pointer_finds_features_links_and_places() {
        let picture = plasmid();
        let layout = Layout::of(&picture, SIZE);
        let (top, bottom) = layout.rings[0];
        let at =
            |position: f64, radius| hit(&picture, SIZE, layout.point(position / 4_000.0, radius));
        assert_eq!(at(1_000.5, top - 2.0), Some(Hit::Block(0, 0)));
        assert_eq!(
            at(1_000.5, bottom + 2.0),
            Some(Hit::Place(0, 1_000)),
            "the other strand"
        );
        assert_eq!(at(2_300.5, bottom + 2.0), Some(Hit::Block(0, 1)));
        assert_eq!(at(3_000.5, layout.outer - 2.0), Some(Hit::Place(0, 3_000)));
        assert_eq!(at(3_000.5, layout.outer + 5.0), None);
        // The link goes through the middle, from the top to the bottom.
        assert_eq!(hit(&picture, SIZE, (401.0, 300.0)), Some(Hit::Chord(0)));
        assert_eq!(hit(&picture, SIZE, (430.0, 300.0)), None);
        let plain = scene(&picture, SIZE, None);
        for chosen in [Hit::Chord(0), Hit::Block(0, 1)] {
            let found = scene(&picture, SIZE, Some(chosen));
            assert_eq!(found.len(), plain.len());
            assert_ne!(found, plain);
        }
    }

    /// Links between near places stay near the circle, also over the top.
    #[test]
    fn near_places_have_a_flat_link() {
        let picture = plasmid();
        let layout = Layout::of(&picture, SIZE);
        let deepest = |from, to| {
            let chord = Chord {
                ends: [(0, from), (0, to)],
                paint: Paint::Muted,
            };
            let points = layout.curve(&picture.circle, &chord);
            let radii = points.into_iter().map(|point| layout.place(point).1);
            radii.fold(f32::INFINITY, f32::min) / layout.inner
        };
        assert!(deepest(100, 140) > 0.9);
        assert!((deepest(3_980, 20) - deepest(100, 140)).abs() < 0.01);
        assert!(deepest(0, 2_000) < 0.05);
        assert!(deepest(0, 1_000) < deepest(0, 200));
    }

    #[test]
    fn many_rings_leave_room_for_the_links() {
        let mut picture = plasmid();
        picture.rings = vec![picture.rings[1].clone(); 12];
        let layout = Layout::of(&picture, SIZE);
        assert_eq!(layout.rings.len(), 12);
        assert!(layout.inner >= layout.outer * 0.35, "{}", layout.inner);
    }

    #[test]
    fn distances_are_to_the_nearest_point_of_a_line() {
        let (a, b) = ((0.0, 0.0), (10.0, 0.0));
        assert_eq!(distance((5.0, 3.0), a, b), 3.0);
        assert_eq!(distance((14.0, 3.0), a, b), 5.0);
        assert_eq!(distance((3.0, 4.0), a, a), 5.0);
    }
}
