//! The graph lane of a variant track. The reference is a bar of segments at the bottom. Each other
//! allele is a segment over the bar, with a line from its start and a line to its end.

use genie_core::variant::{Call, Variant};
use genie_core::{Region, Viewport};

use crate::scene::{LABEL_SIZE, Paint, Primitive, Shade};
use crate::variants::{allele_paint, cell};

/// The height of the lane, of the bar and of a row of segments over it.
pub const HEIGHT: f32 = 76.0;
const BAR: f32 = 8.0;
const ROW: f32 = 14.0;
const ROWS: usize = 4;
/// The height of a segment, and its least and its most width.
const TALL: f32 = 8.0;
const LEAST: f32 = 4.0;
const MOST: f32 = 160.0;
/// The space between two segments of a row.
const GAP: f32 = 5.0;
/// The steps of the bend of a line.
const BENDS: usize = 8;

/// Another allele in the lane, with the place of its variant.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Way {
    variant: usize,
    /// The ends of the part of the reference that it replaces.
    ends: [f32; 2],
    /// The left edge and the width of its segment. An allele without bases has no width.
    at: f32,
    width: f32,
    row: usize,
    /// The part of the haplotypes that have it.
    share: f32,
}

/// The number of bases of an allele, without the base before it that VCF needs.
fn length(variant: &Variant, allele: usize) -> u64 {
    let Some(text) = variant.alternates.get(allele) else {
        return 0;
    };
    if text.starts_with(['<', '*']) || text.contains(['[', ']']) {
        // The sizes of symbols are the differences from the reference.
        let sizes = variant
            .info
            .split(';')
            .find_map(|entry| entry.strip_prefix("SVLEN="));
        let size = sizes.and_then(|sizes| sizes.split(',').nth(allele)?.parse::<i64>().ok());
        let own = replaced(variant).len();
        return size.map_or(0, |size| own.saturating_add_signed(size));
    }
    let same = (variant.reference.bytes().zip(text.bytes()))
        .take_while(|(one, other)| one == other)
        .count();
    (text.len() - same) as u64
}

/// The part of the genotypes that have an allele, from 0 for the first one that is not the
/// reference.
fn share(variant: &Variant, allele: usize) -> f32 {
    let number = u8::try_from(allele + 1).ok();
    let has = |index: usize, call: &Call| match variant.genotypes.get(index) {
        Some(genotype) => genotype
            .iter()
            .any(|one| *one == number && number.is_some()),
        None => allele == 0 && matches!(call, Call::Half | Call::Het | Call::Alternate),
    };
    let known = variant
        .calls
        .iter()
        .filter(|call| **call != Call::Missing)
        .count();
    let calls = variant.calls.iter().enumerate();
    let own = calls.filter(|(index, call)| has(*index, call)).count();
    if known == 0 {
        0.0
    } else {
        own as f32 / known as f32
    }
}

/// The part of the reference that a variant replaces, without the base before it.
fn replaced(variant: &Variant) -> Region {
    let (start, end) = (variant.span.start(), variant.span.end());
    let bases = variant.reference.bytes();
    let same = |text: &String| bases.clone().next() == text.bytes().next();
    let is_symbol = variant.alternates.iter().any(|text| text.starts_with('<'));
    let is_padded = variant.reference.len() == 1 && is_symbol
        || variant.alternates.iter().all(same) && !variant.alternates.is_empty();
    // A span can start at the base before or after it, as the kind of the record says.
    let first = u64::from(is_padded && end > start);
    Region::between((start + first).min(end), end)
}

impl Way {
    /// The place that the allele needs in its row, with half of the space to the next one.
    fn reach(&self) -> [f32; 2] {
        let left = self.at.min(self.ends[0]) - GAP / 2.0;
        [left, (self.at + self.width).max(self.ends[1]) + GAP / 2.0]
    }

    fn overlaps(&self, other: &Self) -> bool {
        let ([left, right], [from, to]) = (self.reach(), other.reach());
        left < to && from < right
    }
}

/// The alleles of the lane in their rows. A row has room for a limited number of them. The ones
/// with the most bases stay, so a large bubble shows in a wide view too. A bubble around the whole
/// view has only lines in it, so it gets the room that the others leave.
fn ways(viewport: Viewport, variants: &[Variant]) -> Vec<Way> {
    let visible = viewport.visible();
    let px = |bp: u64| viewport.to_px(bp as f64) as f32;
    let scale = px(1) - px(0);
    let mut all: Vec<Way> = Vec::new();
    for (index, variant) in variants.iter().enumerate() {
        let part = replaced(variant);
        if part.start() > visible.end() || part.end() < visible.start() {
            continue;
        }
        let ends = [px(part.start()), px(part.end())];
        all.extend((0..variant.alternates.len()).map(|allele| {
            let bases = length(variant, allele);
            let width = if bases == 0 {
                0.0
            } else {
                (bases as f32 * scale).clamp(LEAST, MOST)
            };
            Way {
                variant: index,
                ends,
                at: f32::midpoint(ends[0], ends[1]) - width / 2.0,
                width,
                row: 0,
                share: share(variant, allele),
            }
        }));
    }
    let size = |way: &Way| {
        let [left, right] = way.reach();
        right - left
    };
    let (first, last) = (px(visible.start()), px(visible.end()));
    let is_around = |way: &Way| way.ends[0] < first && way.ends[1] > last;
    let by_size = |a: &Way, b: &Way| size(b).total_cmp(&size(a));
    all.sort_by(|a, b| is_around(a).cmp(&is_around(b)).then(by_size(a, b)));
    let mut kept: Vec<Way> = Vec::new();
    for way in all {
        if kept.iter().filter(|other| way.overlaps(other)).count() < ROWS {
            kept.push(way);
        }
    }
    // The small ones get their rows first, so that a large bubble goes over the ones inside it.
    kept.sort_by(|a, b| size(a).total_cmp(&size(b)));
    let mut found: Vec<Way> = Vec::with_capacity(kept.len());
    for way in kept {
        let under = found.iter().filter(|other| way.overlaps(other));
        let row = under.map(|other| other.row + 1).max().unwrap_or(0);
        if row < ROWS {
            found.push(Way { row, ..way });
        }
    }
    found
}

fn bar_top() -> f32 {
    HEIGHT - BAR - 4.0
}

/// The middle of the segments of a row.
fn middle(row: usize) -> f32 {
    bar_top() - (row as f32 + 1.0) * ROW + 2.0
}

/// A line that starts and ends level, as the lines between the segments of a graph.
fn bend(from: (f32, f32), to: (f32, f32), width: f32, paint: Paint) -> Primitive {
    let points = (0..=BENDS).map(|step| {
        let t = step as f32 / BENDS as f32;
        let rise = t * t * (3.0 - 2.0 * t);
        (
            from.0 + (to.0 - from.0) * t,
            from.1 + (to.1 - from.1) * rise,
        )
    });
    Primitive::Path {
        points: points.collect(),
        width: Some(width),
        paint,
    }
}

/// The lane of the variants of a view. The bar of the reference has a cut at each end of a bubble.
pub fn lane(viewport: Viewport, variants: &[Variant], size: f32) -> Vec<Primitive> {
    let width = viewport.width() as f32;
    let top = bar_top();
    let mut scene = Vec::new();
    for way in ways(viewport, variants) {
        let variant = &variants[way.variant];
        let paint = allele_paint(variant, Shade::Full);
        let y = middle(way.row);
        let line = 1.0 + 2.0 * way.share;
        // A narrow bubble has lines that spread, so that its two sides are apart.
        let spread = (LEAST - (way.ends[1] - way.ends[0])).max(0.0) / 2.0 + 2.0;
        let (left, right) = (way.ends[0] - spread, way.ends[1] + spread);
        let inner = (way.at, way.at + way.width);
        scene.push(bend((left, top), (inner.0, y), line, Paint::Muted));
        scene.push(bend((inner.1, y), (right, top), line, Paint::Muted));
        if way.width > 0.0 {
            scene.push(Primitive::Rect {
                x: way.at,
                y: y - TALL / 2.0,
                width: way.width,
                height: TALL,
                paint,
            });
        }
    }
    let mut cuts: Vec<f32> = variants
        .iter()
        .map(replaced)
        .flat_map(|part| [part.start(), part.end()])
        .map(|place| viewport.to_px(place as f64) as f32)
        .filter(|x| (0.0..width).contains(x))
        .collect();
    cuts.sort_by(f32::total_cmp);
    let mut left = 0.0;
    for cut in cuts.into_iter().chain([width]) {
        if cut - left >= 3.0 || cut >= width {
            scene.push(Primitive::Rect {
                x: left,
                y: top,
                width: (cut - left - if cut < width { 1.0 } else { 0.0 }).max(0.0),
                height: BAR,
                paint: Paint::Coverage,
            });
            left = cut;
        }
    }
    scene.push(Primitive::Label {
        x: 4.0,
        y: size / 2.0 + 2.0,
        content: "Graph".into(),
        size: size.max(LABEL_SIZE),
        align: crate::scene::Align::Start,
    });
    scene
}

/// The variant of the segment or of the bubble at a place of the lane.
pub fn hit(viewport: Viewport, variants: &[Variant], (x, y): (f32, f32)) -> Option<usize> {
    let found = ways(viewport, variants);
    let is_on = |way: &&Way| {
        let near = (way.at - 3.0..=way.at + way.width + 3.0).contains(&x);
        near && (y - middle(way.row)).abs() <= TALL / 2.0 + 2.0
    };
    if let Some(way) = found.iter().find(is_on) {
        return Some(way.variant);
    }
    let on_bar = (bar_top()..=bar_top() + BAR).contains(&y);
    let covers = |variant: &Variant| {
        let (left, wide) = cell(viewport, replaced(variant));
        on_bar && (left - 1.0..=left + wide + 1.0).contains(&x)
    };
    let mut on = (0..variants.len()).filter(|index| covers(&variants[*index]));
    let first = on.next()?;
    let smallest = |index: &usize| variants[*index].span.len();
    std::iter::once(first).chain(on).min_by_key(smallest)
}

#[cfg(test)]
mod tests {
    use genie_core::variant::Variant;
    use genie_core::{Region, Viewport};

    use super::{HEIGHT, LEAST, MOST, ROWS, Way, hit, lane, length, middle, replaced, share, ways};
    use crate::scene::Primitive;

    fn variant(line: &str) -> Variant {
        let line = line.replace(' ', "\t");
        genie_formats::vcf::parse(&line, &[]).unwrap().unwrap().1
    }

    /// One base has 4 pixels.
    fn view() -> Viewport {
        Viewport::new(250, 1_000.0)
    }

    #[test]
    fn alleles_have_their_length_and_their_share() {
        let snv = variant("c 11 . A G,T . . . GT 0/1 1/1 0/2 ./.");
        assert_eq!(
            (length(&snv, 0), length(&snv, 1), length(&snv, 2)),
            (1, 1, 0)
        );
        assert!((share(&snv, 0) - 2.0 / 3.0).abs() < 1e-6);
        assert!((share(&snv, 1) - 1.0 / 3.0).abs() < 1e-6);
        let one = variant("c 11 . A G . . . GT 0/1 0/0 0/1 1/1");
        assert!((share(&one, 0) - 0.75).abs() < 1e-6);
        assert_eq!(share(&variant("c 11 . A G . . ."), 0).to_bits(), 0);
        let insertion = variant("c 11 . A AGGG . . .");
        assert_eq!(length(&insertion, 0), 3);
        let deletion = variant("c 11 . AGGG A . . .");
        assert_eq!(length(&deletion, 0), 0);
        assert_eq!(
            (replaced(&deletion).start(), replaced(&deletion).end()),
            (11, 14)
        );
        let long = variant("c 11 . A <DEL>,<INS> . . SVTYPE=DEL;SVLEN=-20,30;END=31");
        assert_eq!((length(&long, 0), length(&long, 1)), (0, 50));
        assert_eq!((replaced(&long).start(), replaced(&long).end()), (11, 31));
    }

    fn rows(found: &[Way]) -> Vec<(usize, usize)> {
        let mut rows: Vec<_> = found.iter().map(|way| (way.variant, way.row)).collect();
        rows.sort_unstable();
        rows
    }

    /// The alleles of a bubble are over each other, and a large bubble is over the ones inside it.
    #[test]
    fn bubbles_have_rows() {
        let variants = [
            variant("c 11 . A <DEL> . . SVTYPE=DEL;SVLEN=-60;END=71"),
            variant("c 31 . A G,T . . ."),
            variant("c 51 . A G . . ."),
            variant("c 101 . A C . . ."),
        ];
        let found = ways(view(), &variants);
        assert_eq!(rows(&found), [(0, 2), (1, 0), (1, 1), (2, 0), (3, 0)]);
        let far = Viewport::new(1_000_000, 1_000.0);
        let many: Vec<Variant> = (0..9).map(|_| variant("c 31 . A G . . .")).collect();
        assert_eq!(ways(far, &many).len(), ROWS);
        // The first 50 bases do not have the last variant.
        let start = view().show(Region::between(0, 50));
        assert_eq!(start.visible().end(), 50);
        assert_eq!(ways(start, &variants[3..]), []);
    }

    /// The bubbles around the whole view get the rows that the ones with an end in it leave.
    #[test]
    fn bubbles_around_the_view_come_last() {
        let around = |end: u64| {
            let size = end - 11;
            variant(&format!(
                "c 11 . A <DEL> . . SVTYPE=DEL;SVLEN=-{size};END={end}"
            ))
        };
        let mut variants: Vec<Variant> = (150..155).map(around).collect();
        variants.push(variant("c 61 . A G,T . . ."));
        let near = view().show(Region::between(50, 100));
        assert_eq!(
            rows(&ways(near, &variants)),
            [(3, 2), (4, 3), (5, 0), (5, 1)]
        );
        // The end of the first one is in this view, so it comes before the others.
        let edge = view().show(Region::between(110, 150));
        assert_eq!(edge.visible(), Region::between(110, 150));
        let found = rows(&ways(edge, &variants));
        assert_eq!(found, [(0, 0), (2, 1), (3, 2), (4, 3)]);
    }

    /// A segment is as wide as its bases, between a least and a most width.
    #[test]
    fn segments_show_their_bases() {
        let width = |line: &str, viewport| {
            let found = ways(viewport, &[variant(line)]);
            found[0].width
        };
        assert!((width("c 101 . A AGGGGG . . .", view()) - 20.0).abs() < 1e-3);
        let far = Viewport::new(1_000_000, 1_000.0);
        assert_eq!(width("c 101 . A G . . .", far).to_bits(), LEAST.to_bits());
        let long = "c 101 . A <INS> . . SVTYPE=INS;SVLEN=5000";
        assert_eq!(width(long, view()).to_bits(), MOST.to_bits());
        assert_eq!(width("c 101 . AG A . . .", view()).to_bits(), 0);
    }

    #[test]
    fn the_lane_has_the_reference_and_the_other_ways() {
        let variants = [variant("c 101 . A G . . ."), variant("c 151 . AGG A . . .")];
        let scene = lane(view(), &variants, 10.0);
        let count = |wanted: fn(&Primitive) -> bool| scene.iter().filter(|one| wanted(one)).count();
        // Two lines for each allele. The bar has five parts, and the deletion has no segment.
        assert_eq!(count(|one| matches!(one, Primitive::Path { .. })), 4);
        assert_eq!(count(|one| matches!(one, Primitive::Rect { .. })), 1 + 5);
        for primitive in &scene {
            if let Primitive::Path { points, .. } = primitive {
                assert!(points.iter().all(|(_, y)| (0.0..HEIGHT).contains(y)));
            }
        }
        // Without a variant, the bar is one segment.
        let bare = lane(view(), &[], 10.0);
        assert_eq!(bare.len(), 2);
    }

    #[test]
    fn the_pointer_finds_the_bubble() {
        let variants = [
            variant("c 101 . A <DEL> . . SVTYPE=DEL;SVLEN=-40;END=141"),
            variant("c 121 . A G . . ."),
        ];
        let at = |x: f32, row| hit(view(), &variants, (x, middle(row)));
        assert_eq!(at(482.0, 0), Some(1));
        assert_eq!(at(484.0, 1), Some(0));
        assert_eq!(at(700.0, 0), None);
        let bar = HEIGHT - 8.0;
        assert_eq!(hit(view(), &variants, (482.0, bar)), Some(1));
        assert_eq!(hit(view(), &variants, (420.0, bar)), Some(0));
        assert_eq!(hit(view(), &variants, (200.0, bar)), None);
    }
}
