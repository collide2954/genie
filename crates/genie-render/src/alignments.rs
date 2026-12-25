use std::borrow::Cow;
use std::collections::HashMap;
use std::ops::Range;

use genie_core::alignment::{Alignment, Gap, Mismatch, Op, Pairing};
use genie_core::methylation::Site;
use genie_core::pileup::{Coverage, Junction, Read};
use genie_core::{Region, Strand, Viewport};

use crate::features::Mode;
use crate::ruler::MONO_ADVANCE;
use crate::scene::{Align, Base, Font, Hue, LABEL_INSET, LABEL_SIZE, Paint, Primitive, Shade};

pub const COVERAGE_HEIGHT: f32 = 36.0;
pub const JUNCTION_HEIGHT: f32 = 32.0;
const COUNT_SIZE: f32 = 9.0;
pub const LIMIT: usize = 100;
pub const GROUP_GAP: f32 = 14.0;

const GROUP_SIZE: f32 = 10.0;

/// The name of the group of the reads of a haplotype, or of the reads without a haplotype.
pub fn haplotype(phase: Option<i64>) -> String {
    match phase {
        Some(phase) => format!("Haplotype {phase}"),
        None => "No haplotype".to_owned(),
    }
}

const FADED_BELOW: u8 = 20;
const GAPS_FROM: f64 = 6.0;
const LETTERS_FROM: f64 = 8.0;
/// The smallest and the largest size of the letters of bases that differ from the reference.
const LETTERS: (f32, f32) = (8.0, 12.0);
const REACH: f32 = 2.0;
const BASES: [Base; 5] = [Base::A, Base::C, Base::G, Base::T, Base::N];

pub fn fit(rows: usize) -> Mode {
    if rows <= LIMIT {
        Mode::Expanded
    } else {
        Mode::Squished
    }
}

/// The sizes of the coverage and of the rows of reads, and the small parts that do not show. The
/// first values are the look of genie without settings.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sizes {
    /// The height of the coverage.
    pub coverage: f32,
    /// The least share of other bases that colors a place of the coverage.
    pub share: f32,
    /// The height of an expanded row.
    pub row: f32,
    /// The height of a squished row.
    pub squished: f32,
    /// The length of the shortest insertions and deletions that show.
    pub indel: u32,
}

impl Default for Sizes {
    fn default() -> Self {
        Self {
            coverage: COVERAGE_HEIGHT,
            share: 0.2,
            row: 10.0,
            squished: 3.0,
            indel: 1,
        }
    }
}

impl Sizes {
    pub fn row_height(self, mode: Mode) -> f32 {
        self.shape(mode).0
    }

    /// The height of a row in a mode, the space over its reads, and the height of its reads.
    fn shape(self, mode: Mode) -> (f32, f32, f32) {
        match mode {
            Mode::Squished => (self.squished, 0.0, (self.squished - 1.0).max(1.0)),
            Mode::Expanded | Mode::Collapsed => (self.row, 1.0, (self.row - 2.0).max(1.0)),
        }
    }

    /// The insertions of a read that are long enough to show.
    pub fn insertions(self, read: &Read) -> Cow<'_, [(u64, u32)]> {
        let all = &read.parts.insertions;
        let shows = |(_, length): &(u64, u32)| *length >= self.indel;
        if all.iter().all(shows) {
            Cow::Borrowed(all)
        } else {
            Cow::Owned(all.iter().copied().filter(shows).collect())
        }
    }
}

/// The size of the letters of bases in a cell of a width and a height, when the letters fit.
fn letter_size(width: f32, height: f32) -> Option<f32> {
    let (least, most) = LETTERS;
    (height >= least).then(|| (height - 2.0).min(width / MONO_ADVANCE).clamp(least, most))
}

/// The height of the line under the coverage that marks the windows where reads were left out,
/// and the height of its marks.
pub const LEFT_HEIGHT: f32 = 4.0;
pub const LEFT_MARK: f32 = 3.0;

/// The height of the line of the windows where reads were left out. Reads without such windows
/// have no line.
pub fn left_height(left: &[(Region, u32)]) -> f32 {
    if left.is_empty() { 0.0 } else { LEFT_HEIGHT }
}

/// The marks of the windows where reads were left out, in a line at a height.
pub fn left_marks(viewport: Viewport, left: &[(Region, u32)], top: f32) -> Vec<Primitive> {
    let width = viewport.width() as f32;
    left.iter()
        .filter_map(|(window, _)| {
            let (start, end) = window_edges(viewport, *window);
            let (start, end) = (start.max(-1.0), end.min(width + 1.0));
            (end >= 0.0 && start <= width).then(|| Primitive::Rect {
                x: start,
                y: top + (LEFT_HEIGHT - LEFT_MARK) / 2.0,
                width: (end - start - 1.0).max(1.0),
                height: LEFT_MARK,
                paint: Paint::Text,
            })
        })
        .collect()
}

/// The window where reads were left out at a point of its line, by its place in the windows.
pub fn left_at(viewport: Viewport, left: &[(Region, u32)], x: f32) -> Option<usize> {
    left.iter().position(|(window, _)| {
        let (start, end) = window_edges(viewport, *window);
        x >= start - 1.0 && x <= end.max(start + 1.0)
    })
}

/// The left and the right edge of a window in a view, in pixels.
fn window_edges(viewport: Viewport, window: Region) -> (f32, f32) {
    let px = |bp: u64| viewport.to_px(bp as f64) as f32;
    (px(window.start()), px(window.end()))
}

pub fn coverage(
    viewport: Viewport,
    coverage: &Coverage,
    reference: impl Fn(u64) -> Option<u8>,
    sizes: Sizes,
) -> Vec<Primitive> {
    let Some(shown) = viewport.visible().intersection(coverage.region()) else {
        return Vec::new();
    };
    let positions = shown.start()..shown.end();
    let max = positions
        .clone()
        .map(|at| coverage.depth(at))
        .max()
        .unwrap_or(0);
    if max == 0 {
        return Vec::new();
    }
    let height = sizes.coverage;
    let usable = height - 1.0;
    let scale = |count: u32| count as f32 / max as f32 * usable;
    let pixels = 1.0 / viewport.scale();
    let width = cell(pixels);
    let px = |bp: u64| viewport.to_px(bp as f64) as f32;
    let mut primitives = Vec::new();
    let mut bar = |x: f32, width: f32, depth: u32, counts: Option<[u32; 5]>| {
        let Some(counts) = counts else {
            let size = scale(depth);
            primitives.push(Primitive::Rect {
                x,
                y: height - size,
                width,
                height: size,
                paint: Paint::Coverage,
            });
            return;
        };
        let mut bottom = height;
        for (count, base) in counts.into_iter().zip(BASES) {
            if count > 0 {
                let size = scale(count);
                bottom -= size;
                primitives.push(Primitive::Rect {
                    x,
                    y: bottom,
                    width,
                    height: size,
                    paint: Paint::Base(base),
                });
            }
        }
    };
    let variant = |at: u64| -> Option<[u32; 5]> {
        let counts = coverage.counts(at)?;
        let depth: u32 = counts.iter().sum();
        let own = counts[bucket(reference(at)?)?];
        (depth > 0 && (depth - own) as f32 / depth as f32 >= sizes.share).then_some(counts)
    };
    if pixels >= 1.0 {
        for at in positions {
            let depth = coverage.depth(at);
            if depth > 0 {
                bar(px(at), width, depth, variant(at));
            }
        }
    } else {
        let first = px(shown.start()).floor().max(0.0) as u64;
        let last = px(shown.end()).ceil().min(viewport.width() as f32) as u64;
        for column in first..last {
            let from = viewport.to_bp(column as f64).floor().max(0.0) as u64;
            let to = viewport.to_bp((column + 1) as f64).ceil() as u64;
            let depth = (from.max(shown.start())..to.min(shown.end()))
                .map(|at| coverage.depth(at))
                .max()
                .unwrap_or(0);
            if depth > 0 {
                bar(column as f32, 1.0, depth, None);
            }
        }
        for at in positions {
            if let Some(counts) = variant(at) {
                bar(px(at).floor(), 1.0, coverage.depth(at), Some(counts));
            }
        }
    }
    primitives.push(Primitive::Label {
        x: viewport.width() as f32 - LABEL_INSET,
        y: LABEL_SIZE / 2.0 + 1.0,
        content: Cow::Owned(format!("0-{max}")),
        size: LABEL_SIZE,
        align: Align::End,
    });
    primitives
}

fn pair_hue(pairing: Pairing) -> Option<Hue> {
    match pairing {
        Pairing::Normal => None,
        Pairing::Large => Some(Hue::Vermillion),
        Pairing::Small => Some(Hue::Blue),
        Pairing::SameStrand => Some(Hue::Green),
        Pairing::Outward => Some(Hue::Purple),
        Pairing::Elsewhere => Some(Hue::Orange),
    }
}

pub const METHYLATION_HEIGHT: f32 = 20.0;
const PERCENT_RANGE: &str = "0-100 %";

pub type MethylationLane = (Option<String>, Vec<Site>);

pub fn methylation_height(lanes: usize) -> f32 {
    lanes as f32 * (METHYLATION_HEIGHT + 1.0)
}

pub fn methylation(viewport: Viewport, lanes: &[MethylationLane]) -> Vec<Primitive> {
    let pixels = 1.0 / viewport.scale();
    let px = |bp: u64| viewport.to_px(bp as f64) as f32;
    let mut primitives = Vec::new();
    for (index, (label, sites)) in lanes.iter().enumerate() {
        let top = index as f32 * (METHYLATION_HEIGHT + 1.0);
        let shown = sites.iter().filter(|site| shows(viewport, site.position));
        if pixels >= 1.0 {
            let width = cell(pixels);
            for site in shown {
                share_bar(&mut primitives, top, px(site.position), width, site.share());
            }
        } else {
            let mut column: Option<(i64, f32, f32)> = None;
            for site in shown {
                let here = px(site.position).floor() as i64;
                match &mut column {
                    Some((at, sum, count)) if *at == here => {
                        *sum += site.share();
                        *count += 1.0;
                    }
                    _ => {
                        if let Some((at, sum, count)) = column {
                            share_bar(&mut primitives, top, at as f32, 1.0, sum / count);
                        }
                        column = Some((here, site.share(), 1.0));
                    }
                }
            }
            if let Some((at, sum, count)) = column {
                share_bar(&mut primitives, top, at as f32, 1.0, sum / count);
            }
        }
        if let Some(label) = label {
            primitives.push(Primitive::Label {
                x: 4.0,
                y: top + GROUP_SIZE / 2.0 + 1.0,
                content: Cow::Owned(label.clone()),
                size: GROUP_SIZE,
                align: Align::Start,
            });
        }
    }
    if !lanes.is_empty() {
        primitives.push(Primitive::Label {
            x: viewport.width() as f32 - LABEL_INSET,
            y: LABEL_SIZE / 2.0 + 1.0,
            content: Cow::Borrowed(PERCENT_RANGE),
            size: LABEL_SIZE,
            align: Align::End,
        });
    }
    primitives
}

fn shows(viewport: Viewport, position: u64) -> bool {
    let visible = viewport.visible();
    position >= visible.start() && position < visible.end()
}

fn share_bar(primitives: &mut Vec<Primitive>, top: f32, x: f32, width: f32, share: f32) {
    let usable = METHYLATION_HEIGHT - 1.0;
    let modified = share * usable;
    let rest = usable - modified;
    if rest > 0.0 {
        primitives.push(Primitive::Rect {
            x,
            y: top + 1.0,
            width,
            height: rest,
            paint: Paint::Plain(Shade::Half),
        });
    }
    if modified > 0.0 {
        primitives.push(Primitive::Rect {
            x,
            y: top + 1.0 + rest,
            width,
            height: modified,
            paint: Paint::Modified(u8::MAX),
        });
    }
}

pub fn methylation_hit(
    viewport: Viewport,
    lanes: &[MethylationLane],
    x: f32,
    y: f32,
) -> Option<(usize, Site)> {
    if y < 0.0 {
        return None;
    }
    let index = (y / (METHYLATION_HEIGHT + 1.0)) as usize;
    let (_, sites) = lanes.get(index)?;
    site_at(viewport, sites, x).map(|site| (index, site))
}

pub fn site_at(viewport: Viewport, sites: &[Site], x: f32) -> Option<Site> {
    let found = if 1.0 / viewport.scale() >= 1.0 {
        let at = viewport.to_bp(f64::from(x)).floor().max(0.0) as u64;
        sites.iter().find(|site| site.position == at)
    } else {
        let column = x.floor() as i64;
        sites
            .iter()
            .find(|site| viewport.to_px(site.position as f64).floor() as i64 == column)
    };
    found.copied()
}

fn bands(row: usize, groups: &[(usize, String)]) -> f32 {
    groups.partition_point(|(first, _)| *first <= row) as f32 * GROUP_GAP
}

fn row_at(y: f32, row_height: f32, groups: &[(usize, String)]) -> Option<usize> {
    if y < 0.0 {
        return None;
    }
    if groups.is_empty() {
        return Some((y / row_height) as usize);
    }
    let top = |index: usize| groups[index].0 as f32 * row_height + (index + 1) as f32 * GROUP_GAP;
    let index = (0..groups.len()).rev().find(|&index| y >= top(index))?;
    let row = groups[index].0 + ((y - top(index)) / row_height) as usize;
    let end = groups.get(index + 1).map_or(usize::MAX, |(next, _)| *next);
    (row < end).then_some(row)
}

/// The space under the feet of the arcs of a lane of junctions.
const ARC_FOOT: f32 = 2.0;
/// The space over the highest arc of a lane of junctions.
const ARC_HEAD: f32 = 6.0;
const LOW_RISE: f32 = 6.0;
const COUNT_GAP: f32 = 6.0;

/// The start, the end and the rise of the arc of a junction in a lane of a height.
fn arc_shape(viewport: Viewport, junction: &Junction, most: u32, height: f32) -> (f32, f32, f32) {
    let px = |bp: u64| viewport.to_px(bp as f64) as f32;
    let (from, to) = (px(junction.span.start()), px(junction.span.end()));
    let share = junction.count as f32 / most.max(1) as f32;
    let high = (height - ARC_HEAD).max(LOW_RISE);
    let rise = LOW_RISE + (high - LOW_RISE) * share;
    (from, to, rise.min(((to - from) / 2.0).max(4.0)))
}

fn arc_width(count: u32) -> f32 {
    (1.0 + (count as f32).log2() / 2.0).clamp(1.0, 3.0)
}

fn most(junctions: &[Junction]) -> u32 {
    junctions
        .iter()
        .map(|junction| junction.count)
        .max()
        .unwrap_or(1)
}

/// The arcs of the junctions of a read track, in its junction lane.
pub fn arcs(viewport: Viewport, junctions: &[Junction]) -> Vec<Primitive> {
    arcs_in(viewport, junctions, JUNCTION_HEIGHT)
}

/// The look of the arc of a junction, in place of the color of its strand and the number of its
/// reads. An example is the color and the difference of a splicing difference. Empty words show
/// no label.
#[derive(Debug, Clone, PartialEq)]
pub struct ArcLook {
    pub paint: Paint,
    pub words: String,
}

/// The arcs of junctions in a lane of a height. An arc rises higher for more reads, and has the
/// color of its strand and the number of its reads.
pub fn arcs_in(viewport: Viewport, junctions: &[Junction], height: f32) -> Vec<Primitive> {
    arcs_looked(viewport, junctions, height, &[])
}

fn strand_paint(strand: Strand) -> Paint {
    match strand {
        Strand::Forward => Paint::Hue(Hue::Blue),
        Strand::Reverse => Paint::Hue(Hue::Vermillion),
        Strand::Unknown => Paint::Muted,
    }
}

/// The arcs of junctions in a lane of a height, as `arcs_in` draws them. Each junction with a
/// look in `looks`, at the place of the junction, has that look.
pub fn arcs_looked(
    viewport: Viewport,
    junctions: &[Junction],
    height: f32,
    looks: &[Option<ArcLook>],
) -> Vec<Primitive> {
    let base = height - ARC_FOOT;
    let visible = viewport.visible();
    let most = most(junctions);
    let look = |at: usize| looks.get(at).and_then(Option::as_ref);
    let mut shown: Vec<usize> = (0..junctions.len())
        .filter(|&at| {
            let span = junctions[at].span;
            span.end() >= visible.start() && span.start() <= visible.end()
        })
        .collect();
    shown.sort_by_key(|&at| junctions[at].count);
    let mut primitives: Vec<Primitive> = shown
        .iter()
        .map(|&at| {
            let junction = &junctions[at];
            let (from, to, rise) = arc_shape(viewport, junction, most, height);
            Primitive::Arc {
                from,
                to,
                base,
                rise,
                width: arc_width(junction.count),
                paint: look(at).map_or_else(|| strand_paint(junction.strand), |look| look.paint),
            }
        })
        .collect();
    let mut placed: Vec<(f32, f32, f32)> = Vec::new();
    for at in shown.into_iter().rev() {
        let junction = &junctions[at];
        let (from, to, rise) = arc_shape(viewport, junction, most, height);
        let words = look(at).map_or_else(|| junction.count.to_string(), |look| look.words.clone());
        if words.is_empty() {
            continue;
        }
        let half = words.chars().count() as f32 * COUNT_SIZE * 0.3;
        let peak = base - rise;
        let y = if peak - COUNT_GAP - COUNT_SIZE / 2.0 >= 0.0 {
            peak - COUNT_GAP
        } else {
            peak + COUNT_GAP
        };
        let x = f32::midpoint(from, to);
        let crowded = placed.iter().any(|&(left, top, other)| {
            (left - x).abs() < half + other + 2.0 && (top - y).abs() < COUNT_SIZE
        });
        if crowded || to - from < 2.0 * half + 4.0 {
            continue;
        }
        placed.push((x, y, half));
        primitives.push(Primitive::Text {
            x,
            y,
            content: Cow::Owned(words),
            size: COUNT_SIZE,
            paint: Paint::Text,
            font: Font::Ui,
            align: Align::Center,
        });
    }
    primitives
}

/// The junction of the arc under a point of the junction lane of a read track.
pub fn arc_hit(viewport: Viewport, junctions: &[Junction], x: f32, y: f32) -> Option<usize> {
    arc_hit_in(viewport, junctions, JUNCTION_HEIGHT, x, y)
}

/// The junction of the arc under a point of a lane of junctions of a height.
pub fn arc_hit_in(
    viewport: Viewport,
    junctions: &[Junction],
    height: f32,
    x: f32,
    y: f32,
) -> Option<usize> {
    let base = height - ARC_FOOT;
    let most = most(junctions);
    junctions
        .iter()
        .enumerate()
        .filter_map(|(index, junction)| {
            let (from, to, rise) = arc_shape(viewport, junction, most, height);
            if to <= from || x < from || x > to {
                return None;
            }
            let t = (x - from) / (to - from);
            let curve = base - 4.0 * rise * t * (1.0 - t);
            let distance = (curve - y).abs();
            (distance <= REACH.max(arc_width(junction.count))).then_some((index, distance))
        })
        .min_by(|left, right| left.1.total_cmp(&right.1))
        .map(|(index, _)| index)
}

fn clipped_end(alignment: &Alignment) -> Option<u64> {
    if alignment.tags.parts.is_empty() {
        return None;
    }
    let clip = |ops: &mut dyn Iterator<Item = &(Op, u32)>| -> u32 {
        ops.take_while(|(op, _)| matches!(op, Op::SoftClip | Op::HardClip))
            .map(|(_, length)| *length)
            .sum()
    };
    let left = clip(&mut alignment.cigar.iter());
    let right = clip(&mut alignment.cigar.iter().rev());
    match (left, right) {
        (0, 0) => None,
        (left, right) if right >= left => Some(alignment.end()),
        _ => Some(alignment.start),
    }
}

/// The widest view that shows reads, in bases. The settings of the app can change it.
pub const WIDEST: u64 = 30_000;
/// What the lane of a read track says in a wider view.
pub const HINT: &str = "Zoom in to see the reads";

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Look {
    pub pairs: bool,
    pub mods: bool,
    /// Shows the methylation difference of the first two groups of reads under the
    /// methylation lanes.
    pub difference: bool,
}

/// The color of a read when the track colors reads by a tag.
#[derive(Debug, Clone, Copy)]
enum Tagged {
    Off,
    Hue(Hue),
    /// A read without one of the colored values.
    Other,
}

/// The pixels at each side of a view where a mark of a read can start and still show in the view.
/// The box with the length of a long insertion is the widest one.
const OUTSIDE: f64 = 40.0;

/// The bases of a view, with the bases at its sides whose marks can show in it.
fn reach(viewport: Viewport) -> (u64, u64) {
    let visible = viewport.visible();
    let side = (OUTSIDE * viewport.scale()).ceil() as u64 + 1;
    (
        visible.start().saturating_sub(side),
        visible.end().saturating_add(side),
    )
}

/// The parts of a read from the first to the last base of a reach. The parts are in the order of
/// their places, so a long read costs no more than the part of it that shows. `place` tells the
/// first base of a part, and the base after its last one.
fn within<T>(parts: &[T], (from, to): (u64, u64), place: impl Fn(&T) -> (u64, u64)) -> &[T] {
    let first = parts.partition_point(|part| place(part).1 < from);
    let count = parts[first..].partition_point(|part| place(part).0 <= to);
    &parts[first..first + count]
}

/// The place of one base for `within`.
fn at(position: u64) -> (u64, u64) {
    (position, position + 1)
}

/// The colored cells of the bases of a read that differ from the reference, and their letters
/// when `letters` is true and the letters fit.
fn mismatches(
    viewport: Viewport,
    read: &Read,
    (top, size): (f32, f32),
    letters: bool,
) -> (Vec<Primitive>, Vec<Primitive>) {
    let cell = cell(1.0 / viewport.scale());
    let letters = letter_size(cell, size).filter(|_| letters);
    let (mut cells, mut marks) = (Vec::new(), Vec::new());
    let view = reach(viewport);
    let shown = |bases| within(bases, view, |base: &Mismatch| at(base.position));
    let (own, clips) = (shown(&read.parts.mismatches), shown(&read.parts.clips));
    for mismatch in own.iter().chain(clips) {
        let base = Base::from_byte(mismatch.base);
        let paint = if mismatch.quality < FADED_BELOW {
            Paint::Faded(base)
        } else {
            Paint::Base(base)
        };
        let x = viewport.to_px(mismatch.position as f64) as f32;
        cells.push(Primitive::Rect {
            x,
            y: top,
            width: cell.max(1.0),
            height: size,
            paint,
        });
        if let Some(letters) = letters {
            marks.push(Primitive::Text {
                x: x + cell / 2.0,
                y: top + size / 2.0,
                content: Cow::Owned(char::from(mismatch.base).to_string()),
                size: letters,
                paint: Paint::OnBase(base),
                font: Font::MonoStrong,
                align: Align::Center,
            });
        }
    }
    (cells, marks)
}

fn tagged(hues: &[Option<Hue>], index: usize) -> Tagged {
    if hues.is_empty() {
        return Tagged::Off;
    }
    hues.get(index)
        .copied()
        .flatten()
        .map_or(Tagged::Other, Tagged::Hue)
}

fn tint(read: &Read, look: Look, tagged: Tagged) -> Paint {
    let strand = read.alignment.strand();
    let faint = read.alignment.mapq == 0;
    let plain = Paint::Plain(if faint { Shade::Faded } else { Shade::Full });
    if look.mods {
        return plain;
    }
    match tagged {
        Tagged::Hue(hue) if faint => return Paint::Tint(hue),
        Tagged::Hue(hue) => return Paint::Pair(hue),
        Tagged::Other => return plain,
        Tagged::Off => {}
    }
    if faint {
        return Paint::Faint(strand);
    }
    pair_hue(read.pairing)
        .filter(|_| look.pairs)
        .map_or(Paint::Strand(strand), Paint::Pair)
}

fn modified(viewport: Viewport, read: &Read, (top, size): (f32, f32)) -> Vec<Primitive> {
    let visible = viewport.visible();
    let pixels = 1.0 / viewport.scale();
    let px = |bp: u64| viewport.to_px(bp as f64) as f32;
    let shown = within(&read.parts.modified, reach(viewport), |base| at(base.0))
        .iter()
        .filter(|(position, _)| *position >= visible.start() && *position < visible.end());
    let mark = |x: f32, width: f32, chance: u8| Primitive::Rect {
        x,
        y: top,
        width,
        height: size,
        paint: Paint::Modified(chance),
    };
    if pixels >= 1.0 {
        let width = cell(pixels).max(1.0);
        return shown
            .map(|&(position, chance)| mark(px(position), width, chance))
            .collect();
    }
    let mut columns: Vec<(i64, u32, u32)> = Vec::new();
    for &(position, chance) in shown {
        let column = px(position).floor() as i64;
        match columns.last_mut() {
            Some((at, sum, count)) if *at == column => {
                *sum += u32::from(chance);
                *count += 1;
            }
            _ => columns.push((column, u32::from(chance), 1)),
        }
    }
    columns
        .into_iter()
        .map(|(column, sum, count)| {
            let chance = u8::try_from((sum + count / 2) / count).unwrap_or(u8::MAX);
            mark(column as f32, 1.0, chance)
        })
        .collect()
}

pub fn reads(
    viewport: Viewport,
    reads: &[Read],
    rows: &[usize],
    groups: &[(usize, String)],
    mode: Mode,
    look: Look,
) -> Vec<Primitive> {
    let mode = (mode, Sizes::default());
    let look = (look, &[][..], false);
    painted(viewport, reads, (rows, groups), mode, look, &EVERY_ROW)
}

/// Insertions of this length or longer show their length.
const LONG_INSERTION: u32 = 10;
/// The size of the text of the length of a long insertion.
const INSERTION_SIZE: f32 = 8.0;

/// The width of the label of the length of a long insertion.
fn insertion_width(length: u32) -> f32 {
    length.to_string().len() as f32 * INSERTION_SIZE * 0.6 + 4.0
}

/// The marks of the insertions of a row, and the lengths of the long ones. Each insertion has a
/// thin mark when the view shows single bases. A long insertion has a mark in every view, and a
/// box with its length when the rows have room for `labels`.
pub(crate) fn insertion_marks(
    viewport: Viewport,
    insertions: &[(u64, u32)],
    (top, size): (f32, f32),
    (labels, pixels): (bool, f64),
) -> (Vec<Primitive>, Vec<Primitive>) {
    let (mut boxes, mut lengths) = (Vec::new(), Vec::new());
    for &(position, length) in insertions {
        let x = viewport.to_px(position as f64) as f32;
        let long = length >= LONG_INSERTION;
        if long && labels {
            let width = insertion_width(length);
            boxes.push(Primitive::Rect {
                x: x - width / 2.0,
                y: top,
                width,
                height: size,
                paint: Paint::Insertion,
            });
            lengths.push(Primitive::Text {
                x,
                y: top + size / 2.0,
                content: Cow::Owned(length.to_string()),
                size: INSERTION_SIZE,
                paint: Paint::OnInsertion,
                font: Font::Ui,
                align: Align::Center,
            });
        } else if long || pixels >= 1.0 {
            boxes.push(Primitive::Rect {
                x: x - 1.0,
                y: top,
                width: 2.0,
                height: size,
                paint: Paint::Insertion,
            });
        }
    }
    (boxes, lengths)
}

/// The insertion under a point, with its place on the reference and its length.
pub fn insertion_hit(viewport: Viewport, insertions: &[(u64, u32)], x: f32) -> Option<(u64, u32)> {
    insertions
        .iter()
        .filter_map(|&(position, length)| {
            let distance = (viewport.to_px(position as f64) as f32 - x).abs();
            let reach = if length >= LONG_INSERTION {
                (insertion_width(length) / 2.0).max(REACH)
            } else {
                REACH
            };
            (distance <= reach).then_some(((position, length), distance))
        })
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .map(|(found, _)| found)
}

/// The lines between the two mates of each pair that share a row, at the middle of the row. Only
/// the rows that `shows` takes have lines.
fn mate_lines(
    viewport: Viewport,
    reads: &[Read],
    (rows, groups): (&[usize], &[(usize, String)]),
    (row_height, offset, size): (f32, f32, f32),
    shows: impl Fn(usize) -> bool,
) -> Vec<Primitive> {
    let mut found: HashMap<(&str, usize), Vec<usize>> = HashMap::new();
    for (index, (read, &row)) in reads.iter().zip(rows).enumerate() {
        if !shows(row) {
            continue;
        }
        found
            .entry((read.alignment.name.as_str(), row))
            .or_default()
            .push(index);
    }
    let mut pairs: Vec<(usize, usize, usize)> = found
        .into_iter()
        .filter_map(|((_, row), indices)| match indices[..] {
            [first, second] => Some((row, first, second)),
            _ => None,
        })
        .collect();
    pairs.sort_unstable();
    let px = |bp: u64| viewport.to_px(bp as f64) as f32;
    let width = viewport.width() as f32;
    pairs
        .into_iter()
        .filter_map(|(row, first, second)| {
            let (left, right) = (reads[first].extent, reads[second].extent);
            let (left, right) = if left.start() <= right.start() {
                (left, right)
            } else {
                (right, left)
            };
            let x = px(left.end()).max(-1.0);
            let end = px(right.start()).min(width + 1.0);
            let top = row as f32 * row_height + offset + bands(row, groups);
            (end > x).then_some(Primitive::Rect {
                x,
                y: top + size / 2.0 - 0.5,
                width: end - x,
                height: 1.0,
                paint: Paint::Muted,
            })
        })
        .collect()
}

/// The band of a lane that shows all its rows.
pub const EVERY_ROW: Range<f32> = f32::NEG_INFINITY..f32::INFINITY;

/// The reads like `reads`, with a hue for each read when the track colors reads by a tag. When
/// the track shows `mates`, a line joins the mates of each pair on one row. An empty list of hues
/// keeps the colors of `look`. Only the rows in a band of the lane have marks, from its top to its
/// bottom edge. A deep lane has thousands of rows under the ones that show.
pub fn painted(
    viewport: Viewport,
    reads: &[Read],
    (rows, groups): (&[usize], &[(usize, String)]),
    (mode, sizes): (Mode, Sizes),
    (look, hues, mates): (Look, &[Option<Hue>], bool),
    band: &Range<f32>,
) -> Vec<Primitive> {
    let shape = sizes.shape(mode);
    let (row_height, offset, size) = shape;
    let visible = viewport.visible();
    let width = viewport.width() as f32;
    let pixels = 1.0 / viewport.scale();
    let letters = pixels >= LETTERS_FROM && mode == Mode::Expanded;
    let px = |bp: u64| viewport.to_px(bp as f64) as f32;
    let bar = |region: Region, y: f32, height: f32, paint: Paint| {
        let left = px(region.start()).max(-1.0);
        let right = px(region.end()).min(width + 1.0);
        Primitive::Rect {
            x: left,
            y,
            width: (right - left).max(1.0),
            height,
            paint,
        }
    };
    let place = |row: usize| row as f32 * row_height + offset + bands(row, groups);
    let shows = |row: usize| place(row) <= band.end && place(row) + size >= band.start;
    let mut primitives = if mates {
        mate_lines(viewport, reads, (rows, groups), shape, shows)
    } else {
        Vec::new()
    };
    let mut marks = Vec::new();
    let view = reach(viewport);
    for (index, (read, &row)) in reads.iter().zip(rows).enumerate() {
        let span = read.extent;
        if span.start() > visible.end() || span.end() < visible.start() || !shows(row) {
            continue;
        }
        let top = place(row);
        let tint = tint(read, look, tagged(hues, index));
        let ends = |part: Region| (part.start(), part.end());
        for block in within(&read.parts.blocks, view, |block| ends(*block)) {
            primitives.push(bar(*block, top, size, tint));
        }
        marks.extend(clipped_end(&read.alignment).map(|edge| Primitive::Rect {
            x: px(edge) - 1.0,
            y: top,
            width: 2.0,
            height: size,
            paint: Paint::Text,
        }));
        for (gap, kind) in within(&read.parts.gaps, view, |(gap, _)| ends(*gap)) {
            let middle = top + size / 2.0 - 0.5;
            primitives.push(match kind {
                Gap::Deletion if gap.len() < u64::from(sizes.indel) => bar(*gap, top, size, tint),
                Gap::Deletion => bar(*gap, middle, 1.0, Paint::Text),
                Gap::Skip => bar(*gap, middle, 1.0, Paint::Muted),
            });
        }
        if look.mods {
            primitives.extend(modified(viewport, read, (top, size)));
        }
        let (bases, letters) = mismatches(viewport, read, (top, size), letters);
        primitives.extend(bases);
        marks.extend(letters);
        let labels = mode == Mode::Expanded && size >= INSERTION_SIZE;
        let insertions = sizes.insertions(read);
        let insertions = within(&insertions, view, |(position, _)| at(*position));
        let (boxes, lengths) = insertion_marks(viewport, insertions, (top, size), (labels, pixels));
        primitives.extend(boxes);
        marks.extend(lengths);
    }
    for (index, (first, label)) in groups.iter().enumerate() {
        marks.push(Primitive::Text {
            x: 4.0,
            y: *first as f32 * row_height + index as f32 * GROUP_GAP + GROUP_GAP / 2.0,
            content: Cow::Owned(label.clone()),
            size: GROUP_SIZE,
            paint: Paint::Muted,
            font: Font::Ui,
            align: Align::Start,
        });
    }
    primitives.extend(marks);
    primitives
}

/// The place of the dot of the note of a read, which is at the start of the read in its row. The
/// dot of a read that starts before the view is at the edge. None for a read out of view.
pub fn note_at(
    viewport: Viewport,
    read: &Read,
    row: usize,
    groups: &[(usize, String)],
    (mode, sizes): (Mode, Sizes),
) -> Option<(f32, f32)> {
    let (row_height, offset, size) = sizes.shape(mode);
    let edge = |bp: u64| viewport.to_px(bp as f64) as f32;
    let (left, right) = (edge(read.extent.start()), edge(read.extent.end()));
    let y = row as f32 * row_height + offset + bands(row, groups) + size / 2.0;
    (right >= 0.0 && left <= viewport.width() as f32).then(|| (left.max(0.0), y))
}

pub fn hit(
    viewport: Viewport,
    reads: &[Read],
    rows: &[usize],
    groups: &[(usize, String)],
    (mode, sizes): (Mode, Sizes),
    (x, y): (f32, f32),
) -> Option<usize> {
    let row = row_at(y, sizes.row_height(mode), groups)?;
    let px = |bp: u64| viewport.to_px(bp as f64) as f32;
    reads
        .iter()
        .zip(rows)
        .enumerate()
        .filter(|(_, (_, own))| **own == row)
        .map(|(index, (read, _))| {
            let span = read.extent;
            let distance = (px(span.start()) - x).max(x - px(span.end())).max(0.0);
            (index, distance)
        })
        .filter(|(_, distance)| *distance <= REACH)
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .map(|(index, _)| index)
}

fn cell(pixels: f64) -> f32 {
    if pixels >= GAPS_FROM {
        (pixels - 1.0) as f32
    } else {
        pixels as f32
    }
}

fn bucket(base: u8) -> Option<usize> {
    match base.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use std::ops::Range;

    use genie_core::alignment::{Alignment, Op, PAIRED, Pairing, Part, REVERSE};
    use genie_core::pileup::{Coverage, Junction, Read};
    use genie_core::{Region, Strand, Viewport};

    use genie_core::methylation::Site;

    use super::{
        ArcLook, COVERAGE_HEIGHT, EVERY_ROW, JUNCTION_HEIGHT, LEFT_HEIGHT, LEFT_MARK, LIMIT, Look,
        Sizes, arc_hit, arc_hit_in, arcs, arcs_in, arcs_looked, coverage, fit, hit, insertion_hit,
        left_at, left_height, left_marks, methylation, methylation_height, methylation_hit,
        note_at, painted, reads,
    };
    use crate::features::Mode;
    use crate::scene::{Align, Base, Hue, Paint, Primitive, Shade};

    fn site(position: u64, modified: u32, total: u32) -> Site {
        Site {
            position,
            modified,
            total,
        }
    }

    fn lanes() -> Vec<(Option<String>, Vec<Site>)> {
        vec![
            (
                Some("Haplotype 1".to_owned()),
                vec![site(10, 3, 4), site(20, 0, 2)],
            ),
            (Some("Haplotype 2".to_owned()), vec![site(10, 1, 1)]),
        ]
    }

    #[test]
    fn methylation_lanes_show_the_modified_share_of_each_site() {
        let primitives = methylation(view(0, 100), &lanes());
        assert_eq!(
            rects(&primitives),
            [
                ([10.0, 1.0, 1.0, 4.75], Paint::Plain(Shade::Half)),
                ([10.0, 5.75, 1.0, 14.25], Paint::Modified(255)),
                ([20.0, 1.0, 1.0, 19.0], Paint::Plain(Shade::Half)),
                ([10.0, 22.0, 1.0, 19.0], Paint::Modified(255)),
            ]
        );
        assert_eq!(texts(&primitives), []);
        assert_eq!(
            labels(&primitives),
            [
                ("Haplotype 1".to_owned(), 4.0, Align::Start),
                ("Haplotype 2".to_owned(), 4.0, Align::Start),
                ("0-100 %".to_owned(), 88.0, Align::End)
            ]
        );
        assert!((methylation_height(2) - 42.0).abs() < f32::EPSILON);
    }

    #[test]
    fn methylation_lanes_average_the_sites_of_each_pixel() {
        let lanes = vec![(None, vec![site(10, 3, 4), site(15, 1, 4)])];
        let primitives = methylation(view(0, 1_000), &lanes);
        assert_eq!(
            rects(&primitives),
            [
                ([1.0, 1.0, 1.0, 9.5], Paint::Plain(Shade::Half)),
                ([1.0, 10.5, 1.0, 9.5], Paint::Modified(255)),
            ]
        );
        assert_eq!(texts(&primitives), []);
    }

    #[test]
    fn methylation_sites_are_found_under_the_pointer() {
        let lanes = lanes();
        let at = |x, y| methylation_hit(view(0, 100), &lanes, x, y);
        assert_eq!(at(10.5, 5.0), Some((0, site(10, 3, 4))));
        assert_eq!(at(10.5, 25.0), Some((1, site(10, 1, 1))));
        assert_eq!(at(50.0, 5.0), None);
        assert_eq!(at(10.5, 50.0), None);
    }

    const PAIRS: Look = Look {
        pairs: true,
        mods: false,
        difference: false,
    };

    /// The first sizes, with coverage of a height.
    fn high(coverage: f32) -> Sizes {
        Sizes {
            coverage,
            ..Sizes::default()
        }
    }

    /// Expanded rows with the first sizes.
    fn expanded() -> (Mode, Sizes) {
        (Mode::Expanded, Sizes::default())
    }

    fn region(start: u64, end: u64) -> Region {
        Region::new(start, end).unwrap()
    }

    fn view(start: u64, end: u64) -> Viewport {
        Viewport::new(1_000_000, 100.0).show(region(start, end))
    }

    /// A line under the coverage marks the windows where reads were left out, and a point of the
    /// line finds its window. The second window is right of the first view.
    #[test]
    fn a_line_marks_the_windows_where_reads_were_left_out() {
        let left = [(region(10, 60), 5), (region(150, 200), 2)];
        assert!(left_height(&[]).abs() < f32::EPSILON);
        assert!((left_height(&left) - LEFT_HEIGHT).abs() < f32::EPSILON);
        let mark = Primitive::Rect {
            x: 10.0,
            y: 36.5,
            width: 49.0,
            height: LEFT_MARK,
            paint: Paint::Text,
        };
        assert_eq!(left_marks(view(0, 100), &left, 36.0), [mark]);
        assert_eq!(left_at(view(0, 100), &left, 30.0), Some(0));
        assert_eq!(left_at(view(0, 100), &left, 80.0), None);
        assert_eq!(left_at(view(100, 200), &left, 70.0), Some(1));
    }

    fn alignment(start: u64, flags: u16, cigar: Vec<(Op, u32)>, bases: &[u8]) -> Alignment {
        Alignment {
            name: format!("r{start}"),
            start,
            flags,
            mapq: 60,
            cigar,
            bases: bases.to_vec(),
            qualities: vec![30; bases.len()],
            mate: None,
            tags: genie_core::alignment::Tags::default(),
        }
    }

    fn rects(primitives: &[Primitive]) -> Vec<([f32; 4], Paint)> {
        primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Rect {
                    x,
                    y,
                    width,
                    height,
                    paint,
                } => Some(([*x, *y, *width, *height], *paint)),
                _ => None,
            })
            .collect()
    }

    fn texts(primitives: &[Primitive]) -> Vec<(String, f32)> {
        primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Text { content, x, .. } => Some((content.to_string(), *x)),
                _ => None,
            })
            .collect()
    }

    fn labels(primitives: &[Primitive]) -> Vec<(String, f32, Align)> {
        primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Label {
                    content, x, align, ..
                } => Some((content.to_string(), *x, *align)),
                _ => None,
            })
            .collect()
    }

    #[test]
    fn coverage_bars_scale_to_the_deepest_base() {
        let mut pile = Coverage::new(region(0, 100));
        for start in [10, 10, 30, 30, 30, 30] {
            pile.add(&alignment(start, 0, vec![(Op::Match, 10)], &[b'A'; 10]));
        }
        let primitives = coverage(view(0, 100), &pile, |_| Some(b'A'), high(41.0));
        let bars = rects(&primitives);
        assert_eq!(bars.len(), 20);
        assert_eq!(bars[0], ([10.0, 21.0, 1.0, 20.0], Paint::Coverage));
        assert_eq!(bars[10], ([30.0, 1.0, 1.0, 40.0], Paint::Coverage));
        assert_eq!(labels(&primitives), [("0-4".to_owned(), 88.0, Align::End)]);
        assert_eq!(texts(&primitives), []);
    }

    #[test]
    fn variant_positions_split_into_base_colors() {
        let mut pile = Coverage::new(region(0, 100));
        for base in *b"AAAAAAGGGG" {
            pile.add(&alignment(50, 0, vec![(Op::Match, 1)], &[base]));
        }
        for base in *b"AAAAAAAAAG" {
            pile.add(&alignment(60, 0, vec![(Op::Match, 1)], &[base]));
        }
        let bars = rects(&coverage(view(0, 100), &pile, |_| Some(b'A'), high(41.0)));
        assert_eq!(
            bars,
            [
                ([50.0, 17.0, 1.0, 24.0], Paint::Base(Base::A)),
                ([50.0, 1.0, 1.0, 16.0], Paint::Base(Base::G)),
                ([60.0, 1.0, 1.0, 40.0], Paint::Coverage),
            ]
        );
    }

    #[test]
    fn zoomed_out_columns_show_the_deepest_base() {
        let mut pile = Coverage::new(region(0, 1_000));
        pile.add(&alignment(0, 0, vec![(Op::Match, 5)], &[b'A'; 5]));
        pile.add(&alignment(3, 0, vec![(Op::Match, 5)], &[b'A'; 5]));
        let bars = rects(&coverage(view(0, 1_000), &pile, |_| Some(b'A'), high(41.0)));
        assert_eq!(bars, [([0.0, 1.0, 1.0, 40.0], Paint::Coverage)]);
    }

    fn read(start: u64, flags: u16, cigar: Vec<(Op, u32)>, bases: &[u8]) -> Read {
        Read::new(
            alignment(start, flags, cigar, bases),
            &[b'A'; 100],
            0,
            false,
        )
    }

    #[test]
    fn groups_leave_a_labeled_band_above_their_rows() {
        let shown = [
            read(10, 0, vec![(Op::Match, 10)], &[b'A'; 10]),
            read(10, 0, vec![(Op::Match, 10)], &[b'A'; 10]),
        ];
        let rows = [0, 1];
        let groups = [(0, "Haplotype 1".to_owned()), (1, "Haplotype 2".to_owned())];
        let primitives = reads(view(0, 100), &shown, &rows, &groups, Mode::Expanded, PAIRS);
        let tops: Vec<f32> = rects(&primitives).iter().map(|(rect, _)| rect[1]).collect();
        assert_eq!(tops, [15.0, 39.0]);
        let labels: Vec<(String, f32, f32)> = primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Text { content, x, y, .. } => Some((content.to_string(), *x, *y)),
                _ => None,
            })
            .collect();
        assert_eq!(
            labels,
            [
                ("Haplotype 1".to_owned(), 4.0, 7.0),
                ("Haplotype 2".to_owned(), 4.0, 31.0),
            ]
        );
        let at = |y| hit(view(0, 100), &shown, &rows, &groups, expanded(), (15.0, y));
        assert_eq!(at(20.0), Some(0));
        assert_eq!(at(43.0), Some(1));
        assert_eq!(at(5.0), None);
        assert_eq!(at(30.0), None);
    }

    /// The dot is at the start of its read, and a click on it finds the read.
    #[test]
    fn the_dot_of_a_note_is_on_its_read() {
        let shown = [
            read(10, 0, vec![(Op::Match, 10)], &[b'A'; 10]),
            read(40, 0, vec![(Op::Match, 10)], &[b'A'; 10]),
        ];
        let groups = [(0, "Haplotype 1".to_owned()), (1, "Haplotype 2".to_owned())];
        for (at, read) in shown.iter().enumerate() {
            let dot = note_at(view(0, 100), read, at, &groups, expanded()).unwrap();
            let found = hit(view(0, 100), &shown, &[0, 1], &groups, expanded(), dot);
            assert_eq!(found, Some(at), "{dot:?}");
        }
        // A read that starts before the view has its dot at the edge.
        let (x, _) = note_at(view(15, 115), &shown[0], 0, &[], expanded()).unwrap();
        assert!(x.abs() < 0.01, "{x}");
        assert_eq!(note_at(view(30, 100), &shown[0], 0, &[], expanded()), None);
    }

    #[test]
    fn unusual_pairs_take_their_color() {
        let mut shown: Vec<Read> = [Pairing::Large, Pairing::Small, Pairing::SameStrand]
            .into_iter()
            .chain([Pairing::Outward, Pairing::Elsewhere, Pairing::Normal])
            .enumerate()
            .map(|(index, pairing)| {
                let mut read = read(index as u64 * 15, 0, vec![(Op::Match, 10)], &[b'A'; 10]);
                read.pairing = pairing;
                read
            })
            .collect();
        shown[5].alignment.flags = REVERSE;
        let rows = [0; 6];
        let paints = |pairs| -> Vec<Paint> {
            rects(&reads(
                view(0, 100),
                &shown,
                &rows,
                &[],
                Mode::Expanded,
                Look {
                    pairs,
                    ..Look::default()
                },
            ))
            .into_iter()
            .map(|(_, paint)| paint)
            .collect()
        };
        assert_eq!(
            paints(true),
            [
                Paint::Pair(Hue::Vermillion),
                Paint::Pair(Hue::Blue),
                Paint::Pair(Hue::Green),
                Paint::Pair(Hue::Purple),
                Paint::Pair(Hue::Orange),
                Paint::Strand(Strand::Reverse),
            ]
        );
        let plain = paints(false);
        assert_eq!(plain[0], Paint::Strand(Strand::Forward));
        assert_eq!(plain[5], Paint::Strand(Strand::Reverse));
    }

    #[test]
    fn junctions_draw_arcs_with_their_counts() {
        let junction = |start, end, count, strand| Junction {
            span: region(start, end),
            count,
            strand,
        };
        let junctions = [
            junction(10, 60, 8, Strand::Forward),
            junction(70, 72, 1, Strand::Unknown),
            junction(500, 600, 16, Strand::Reverse),
        ];
        let primitives = arcs(view(0, 100), &junctions);
        let found: Vec<(f32, f32, f32, f32, f32, Paint)> = primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Arc {
                    from,
                    to,
                    base,
                    rise,
                    width,
                    paint,
                } => Some((*from, *to, *base, *rise, *width, *paint)),
                _ => None,
            })
            .collect();
        assert_eq!(
            found,
            [
                (70.0, 72.0, 30.0, 4.0, 1.0, Paint::Muted),
                (10.0, 60.0, 30.0, 16.0, 2.5, Paint::Hue(Hue::Blue)),
            ]
        );
        assert_eq!(texts(&primitives), [("8".to_owned(), 35.0)]);
        let at = |x, y| arc_hit(view(0, 100), &junctions, x, y);
        assert_eq!(at(35.0, 14.0), Some(0));
        assert_eq!(at(71.0, 26.0), Some(1));
        assert_eq!(at(35.0, 30.0), None);
        assert_eq!(at(5.0, 29.0), None);
    }

    /// When a read track shows pairs, a line joins the two mates of a pair on one row.
    #[test]
    fn mates_on_one_row_are_joined_by_a_line() {
        let mate = |start| {
            let mut read = read(start, PAIRED, vec![(Op::Match, 10)], &[b'A'; 10]);
            read.alignment.name = "pair1".to_owned();
            read
        };
        let single = read(30, PAIRED, vec![(Op::Match, 10)], &[b'A'; 10]);
        let reads = [mate(10), mate(60), single];
        let lines = |mates: bool, rows: &[usize]| {
            let look = (Look::default(), &[] as &[Option<Hue>], mates);
            let primitives = painted(
                view(0, 100),
                &reads,
                (rows, &[]),
                expanded(),
                look,
                &EVERY_ROW,
            );
            rects(&primitives)
                .into_iter()
                .filter(|(_, paint)| *paint == Paint::Muted)
                .collect::<Vec<_>>()
        };
        let line = ([20.0, 4.5, 40.0, 1.0], Paint::Muted);
        assert_eq!(lines(true, &[0, 0, 1]), [line]);
        assert_eq!(lines(false, &[0, 0, 1]), []);
        assert_eq!(lines(true, &[0, 1, 2]), []);
    }

    /// A junction track can be taller than the lane of a read track, as its arcs rise higher.
    #[test]
    fn taller_lanes_raise_the_arcs() {
        let junction = |start, end, count| Junction {
            span: region(start, end),
            count,
            strand: Strand::Forward,
        };
        let junctions = [junction(0, 100, 8), junction(500, 600, 16)];
        let primitives = arcs_in(view(0, 100), &junctions, 64.0);
        let arc = primitives.iter().find_map(|primitive| match primitive {
            Primitive::Arc { base, rise, .. } => Some((*base, *rise)),
            _ => None,
        });
        assert_eq!(arc, Some((62.0, 32.0)));
        assert_eq!(
            arc_hit_in(view(0, 100), &junctions, 64.0, 50.0, 30.0),
            Some(0)
        );
        assert_eq!(arc_hit_in(view(0, 100), &junctions, 64.0, 50.0, 60.0), None);
    }

    #[test]
    fn junction_counts_skip_crowded_places() {
        let junction = |start, end, count, strand| Junction {
            span: region(start, end),
            count,
            strand,
        };
        let junctions = [
            junction(0, 40, 10, Strand::Forward),
            junction(0, 40, 5, Strand::Reverse),
            junction(60, 90, 1, Strand::Unknown),
        ];
        let primitives = arcs(view(0, 100), &junctions);
        assert_eq!(
            texts(&primitives),
            [("10".to_owned(), 20.0), ("1".to_owned(), 75.0)]
        );
    }

    /// The looks of a splicing difference replace the colors of the strands and the counts of
    /// reads. Empty words show no label.
    #[test]
    fn looks_replace_the_colors_and_the_counts_of_arcs() {
        let junction = |start, end, count| Junction {
            span: region(start, end),
            count,
            strand: Strand::Forward,
        };
        let junctions = [junction(10, 60, 8), junction(70, 90, 4)];
        let looks = [
            Some(ArcLook {
                paint: Paint::Change(-56),
                words: "\u{2212}56".to_owned(),
            }),
            Some(ArcLook {
                paint: Paint::Muted,
                words: String::new(),
            }),
        ];
        let primitives = arcs_looked(view(0, 100), &junctions, JUNCTION_HEIGHT, &looks);
        let paints: Vec<Paint> = primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Arc { paint, .. } => Some(*paint),
                _ => None,
            })
            .collect();
        assert_eq!(paints, [Paint::Muted, Paint::Change(-56)]);
        assert_eq!(texts(&primitives), [("\u{2212}56".to_owned(), 35.0)]);
        assert_eq!(
            arcs_looked(view(0, 100), &junctions, JUNCTION_HEIGHT, &[]),
            arcs(view(0, 100), &junctions)
        );
    }

    #[test]
    fn split_reads_mark_their_clipped_end() {
        let part = Part {
            contig: "chr2".to_owned(),
            start: 99,
            reverse: false,
            mapq: 60,
        };
        let mut right = read(
            10,
            0,
            vec![(Op::Match, 10), (Op::SoftClip, 30)],
            &[b'A'; 40],
        );
        right.alignment.tags.parts = vec![part.clone()];
        let mut left = read(
            50,
            0,
            vec![(Op::HardClip, 30), (Op::Match, 10)],
            &[b'A'; 10],
        );
        left.alignment.tags.parts = vec![part];
        let plain = read(
            70,
            0,
            vec![(Op::Match, 10), (Op::SoftClip, 30)],
            &[b'A'; 40],
        );
        let found = rects(&reads(
            view(0, 100),
            &[right, left, plain],
            &[0, 0, 0],
            &[],
            Mode::Expanded,
            PAIRS,
        ));
        let marks: Vec<[f32; 4]> = found
            .iter()
            .filter(|(_, paint)| *paint == Paint::Text)
            .map(|(rect, _)| *rect)
            .collect();
        assert_eq!(marks, [[19.0, 1.0, 2.0, 8.0], [49.0, 1.0, 2.0, 8.0]]);
    }

    #[test]
    fn modifications_color_plain_reads() {
        let mut marked = read(10, 0, vec![(Op::Match, 10)], b"ACGTACGTAC");
        marked.parts.modified = vec![(11, 250), (15, 5), (19, 128)];
        let mut repeat = read(30, 0, vec![(Op::Match, 10)], &[b'A'; 10]);
        repeat.alignment.mapq = 0;
        let shown = [marked, repeat];
        let mods = Look {
            pairs: true,
            mods: true,
            difference: false,
        };
        let found = rects(&reads(
            view(0, 100),
            &shown,
            &[0, 1],
            &[],
            Mode::Expanded,
            mods,
        ));
        assert_eq!(
            found[0],
            ([10.0, 1.0, 10.0, 8.0], Paint::Plain(Shade::Full))
        );
        assert!(found.contains(&([30.0, 11.0, 10.0, 8.0], Paint::Plain(Shade::Faded))));
        let marks: Vec<([f32; 4], Paint)> = found
            .iter()
            .filter(|(_, paint)| matches!(paint, Paint::Modified(_)))
            .copied()
            .collect();
        assert_eq!(
            marks,
            [
                ([11.0, 1.0, 1.0, 8.0], Paint::Modified(250)),
                ([15.0, 1.0, 1.0, 8.0], Paint::Modified(5)),
                ([19.0, 1.0, 1.0, 8.0], Paint::Modified(128)),
            ]
        );
        let at_11: Vec<Paint> = found
            .iter()
            .filter(|(rect, _)| (rect[0] - 11.0).abs() < f32::EPSILON)
            .map(|(_, paint)| *paint)
            .collect();
        assert_eq!(at_11, [Paint::Modified(250), Paint::Base(Base::C)]);
        let zoomed = rects(&reads(
            view(0, 1_000),
            &shown,
            &[0, 1],
            &[],
            Mode::Expanded,
            mods,
        ));
        let merged: Vec<([f32; 4], Paint)> = zoomed
            .into_iter()
            .filter(|(_, paint)| matches!(paint, Paint::Modified(_)))
            .collect();
        assert_eq!(merged, [([1.0, 1.0, 1.0, 8.0], Paint::Modified(128))]);
        let plain = rects(&reads(
            view(0, 100),
            &shown,
            &[0, 1],
            &[],
            Mode::Expanded,
            PAIRS,
        ));
        assert!(
            plain
                .iter()
                .all(|(_, paint)| !matches!(paint, Paint::Modified(_)))
        );
        assert_eq!(plain[0].1, Paint::Strand(Strand::Forward));
    }

    #[test]
    fn reads_of_colored_tag_values_take_their_hue_and_others_are_gray() {
        let block = || read(10, 0, vec![(Op::Match, 10)], &[b'A'; 10]);
        let mut repeat = block();
        repeat.alignment.mapq = 0;
        let shown = [block(), block(), repeat];
        let hues = [Some(Hue::Green), None, Some(Hue::Green)];
        let found = rects(&super::painted(
            view(0, 100),
            &shown,
            (&[0, 1, 2], &[]),
            expanded(),
            (PAIRS, &hues, false),
            &EVERY_ROW,
        ));
        let paints: Vec<Paint> = found.into_iter().map(|(_, paint)| paint).collect();
        assert_eq!(
            paints,
            [
                Paint::Pair(Hue::Green),
                Paint::Plain(Shade::Full),
                Paint::Tint(Hue::Green)
            ]
        );
    }

    #[test]
    fn reads_placed_in_more_than_one_spot_are_faint() {
        let mut repeat = read(10, REVERSE, vec![(Op::Match, 10)], &[b'A'; 10]);
        repeat.alignment.mapq = 0;
        repeat.pairing = Pairing::Large;
        let primitives = reads(view(0, 100), &[repeat], &[0], &[], Mode::Expanded, PAIRS);
        assert_eq!(
            rects(&primitives),
            [([10.0, 1.0, 10.0, 8.0], Paint::Faint(Strand::Reverse))]
        );
    }

    #[test]
    fn reads_take_their_strand_tint() {
        let forward = read(10, 0, vec![(Op::Match, 10)], &[b'A'; 10]);
        let reverse = read(10, REVERSE, vec![(Op::Match, 10)], &[b'A'; 10]);
        let primitives = reads(
            view(0, 100),
            &[forward, reverse],
            &[0, 1],
            &[],
            Mode::Expanded,
            PAIRS,
        );
        assert_eq!(
            rects(&primitives),
            [
                ([10.0, 1.0, 10.0, 8.0], Paint::Strand(Strand::Forward)),
                ([10.0, 11.0, 10.0, 8.0], Paint::Strand(Strand::Reverse)),
            ]
        );
    }

    #[test]
    fn gaps_draw_lines_and_insertions_draw_marks() {
        let cigar = vec![
            (Op::Match, 5),
            (Op::Insertion, 2),
            (Op::Match, 5),
            (Op::Deletion, 4),
            (Op::Match, 5),
            (Op::Skip, 20),
            (Op::Match, 5),
        ];
        let spliced = read(10, 0, cigar, &[b'A'; 22]);
        let primitives = reads(view(0, 100), &[spliced], &[0], &[], Mode::Expanded, PAIRS);
        let found = rects(&primitives);
        assert!(found.contains(&([20.0, 4.5, 4.0, 1.0], Paint::Text)));
        assert!(found.contains(&([29.0, 4.5, 20.0, 1.0], Paint::Muted)));
        assert!(found.contains(&([14.0, 1.0, 2.0, 8.0], Paint::Insertion)));
    }

    /// An insertion of 10 bases or more has a label with its length, also in a view too wide for
    /// the marks of short insertions.
    #[test]
    fn long_insertions_show_their_length() {
        let cigar = vec![
            (Op::Match, 5),
            (Op::Insertion, 12),
            (Op::Match, 5),
            (Op::Insertion, 2),
            (Op::Match, 5),
        ];
        let long = read(10, 0, cigar, &[b'A'; 29]);
        let labels = |primitives: &[Primitive]| -> Vec<(String, f32)> {
            primitives
                .iter()
                .filter_map(|primitive| match primitive {
                    Primitive::Text {
                        x,
                        content,
                        paint: Paint::OnInsertion,
                        ..
                    } => Some((content.to_string(), *x)),
                    _ => None,
                })
                .collect()
        };
        let marks = |primitives: &[Primitive]| {
            rects(primitives)
                .into_iter()
                .filter(|(_, paint)| *paint == Paint::Insertion)
                .count()
        };
        let one = std::slice::from_ref(&long);
        let reads = |view| reads(view, one, &[0], &[], Mode::Expanded, PAIRS);
        let near = reads(view(0, 100));
        assert_eq!(labels(&near), [("12".to_owned(), 15.0)]);
        assert_eq!(marks(&near), 2);
        let far = reads(view(0, 10_000));
        assert_eq!(labels(&far).len(), 1);
        assert_eq!(marks(&far), 1);
        let at = |x| insertion_hit(view(0, 100), &long.parts.insertions, x);
        assert_eq!(at(15.5), Some((15, 12)));
        assert_eq!(at(20.5), Some((20, 2)));
        assert_eq!(at(40.0), None);
    }

    #[test]
    fn mismatches_use_base_colors_and_fade_with_low_quality() {
        let mut low = alignment(10, 0, vec![(Op::Match, 4)], b"AGAT");
        low.qualities = vec![30, 30, 30, 10];
        let primitives = reads(
            view(0, 100),
            &[Read::new(low, &[b'A'; 100], 0, false)],
            &[0],
            &[],
            Mode::Expanded,
            PAIRS,
        );
        let found = rects(&primitives);
        assert!(found.contains(&([11.0, 1.0, 1.0, 8.0], Paint::Base(Base::G))));
        assert!(found.contains(&([13.0, 1.0, 1.0, 8.0], Paint::Faded(Base::T))));
        assert_eq!(texts(&primitives), []);
    }

    #[test]
    fn mismatch_letters_appear_when_zoomed_in() {
        let mismatch = read(2, 0, vec![(Op::Match, 4)], b"AGAA");
        let primitives = reads(view(0, 10), &[mismatch], &[0], &[], Mode::Expanded, PAIRS);
        assert_eq!(texts(&primitives), [("G".to_owned(), 34.5)]);
    }

    #[test]
    fn squished_rows_are_three_pixels() {
        let pair = [
            read(10, 0, vec![(Op::Match, 10)], &[b'A'; 10]),
            read(10, 0, vec![(Op::Match, 10)], &[b'A'; 10]),
        ];
        let tops: Vec<f32> = rects(&reads(
            view(0, 100),
            &pair,
            &[0, 1],
            &[],
            Mode::Squished,
            PAIRS,
        ))
        .iter()
        .map(|(rect, _)| rect[1])
        .collect();
        assert_eq!(tops, [0.0, 3.0]);
    }

    #[test]
    fn fit_squishes_deep_piles() {
        assert_eq!(fit(LIMIT), Mode::Expanded);
        assert_eq!(fit(LIMIT + 1), Mode::Squished);
    }

    #[test]
    fn hits_the_read_under_the_pointer() {
        let pair = [
            read(10, 0, vec![(Op::Match, 10)], &[b'A'; 10]),
            read(40, 0, vec![(Op::Match, 10)], &[b'A'; 10]),
        ];
        let at = |sizes: Sizes, x, y| {
            let mode = (Mode::Expanded, sizes);
            hit(view(0, 100), &pair, &[0, 1], &[], mode, (x, y))
        };
        let first = Sizes::default();
        assert_eq!(at(first, 15.0, 5.0), Some(0));
        assert_eq!(at(first, 45.0, 15.0), Some(1));
        assert_eq!(at(first, 45.0, 5.0), None);
        let tall = Sizes { row: 20.0, ..first };
        assert_eq!(at(tall, 15.0, 15.0), Some(0));
        assert_eq!(at(tall, 45.0, 25.0), Some(1));
    }

    /// The bars, the letters and the marks of one read with a base that differs, an insertion of
    /// two bases and a deletion of three.
    fn drawn(mode: Mode, sizes: Sizes) -> Vec<Primitive> {
        let cigar = vec![
            (Op::Match, 4),
            (Op::Insertion, 2),
            (Op::Match, 2),
            (Op::Deletion, 3),
            (Op::Match, 1),
        ];
        let read = read(0, 0, cigar, b"AGAAAAAAA");
        let look = (PAIRS, &[] as &[Option<Hue>], false);
        painted(
            view(0, 10),
            &[read],
            (&[0], &[]),
            (mode, sizes),
            look,
            &EVERY_ROW,
        )
    }

    /// A lane asks for the rows that its scroll area shows. The rows above and below have no
    /// marks, and the rows of the band have the same marks as in the whole lane.
    #[test]
    fn a_band_has_the_marks_of_its_rows_only() {
        let mate = |start, name: &str| {
            let mut read = read(start, PAIRED, vec![(Op::Match, 10)], &[b'C'; 10]);
            read.alignment.name = name.to_owned();
            read
        };
        let names = ["a", "b", "c", "d", "e"];
        let reads: Vec<Read> = names
            .iter()
            .flat_map(|name| [mate(10, name), mate(60, name)])
            .collect();
        let rows: Vec<usize> = (0..10).map(|at| at / 2).collect();
        let groups = [(0, "Haplotype 1".to_owned()), (3, "Haplotype 2".to_owned())];
        let marks = |band: &Range<f32>| {
            let look = (Look::default(), &[] as &[Option<Hue>], true);
            painted(
                view(0, 100),
                &reads,
                (&rows, &groups),
                expanded(),
                look,
                band,
            )
        };
        let tops = |marks: &[Primitive]| -> Vec<f32> {
            let mut tops: Vec<f32> = rects(marks)
                .iter()
                .filter(|(rect, _)| rect[3] > 1.0)
                .map(|(rect, _)| rect[1])
                .collect();
            tops.dedup();
            tops
        };
        // The rows start at 15, 25 and 35, and at 59 and 69 under the second heading.
        let all = marks(&EVERY_ROW);
        assert_eq!(tops(&all), [15.0, 25.0, 35.0, 59.0, 69.0]);
        let some = marks(&(26.0..60.0));
        assert_eq!(tops(&some), [25.0, 35.0, 59.0]);
        assert!(some.iter().all(|mark| all.contains(mark)));
        let lines = |marks: &[Primitive]| {
            let rects = rects(marks).into_iter();
            rects.filter(|(_, paint)| *paint == Paint::Muted).count()
        };
        assert_eq!((lines(&all), lines(&some)), (5, 3));
        // The names of the groups stay, as their number is small.
        let texts = |marks: &[Primitive]| {
            let texts = marks.iter();
            texts
                .filter(|mark| matches!(mark, Primitive::Text { .. }))
                .count()
        };
        assert_eq!((texts(&all), texts(&some)), (2, 2));
    }

    /// A long read costs no more than its part in view. A mark that starts a little outside still
    /// shows, such as the box with the length of an insertion.
    #[test]
    fn the_parts_of_a_read_out_of_view_have_no_marks() {
        let unit = [
            (Op::Diff, 1),
            (Op::Match, 5),
            (Op::Insertion, 12),
            (Op::Match, 2),
            (Op::Deletion, 2),
        ];
        let cigar: Vec<(Op, u32)> = unit.iter().copied().cycle().take(500).collect();
        let long = read(0, 0, cigar, &[b'G'; 2_000]);
        let marks = |from, to| {
            let view = view(from, to);
            let found = reads(
                view,
                std::slice::from_ref(&long),
                &[0],
                &[],
                Mode::Expanded,
                PAIRS,
            );
            (view, rects(&found))
        };
        let (near, few) = marks(400, 500);
        let (far, every) = marks(0, 1_000);
        assert!(few.len() * 3 < every.len(), "{} {}", few.len(), every.len());
        let count = |marks: &[([f32; 4], Paint)], view: Viewport, paint: Paint| {
            let place = |rect: &[f32; 4]| view.to_bp(f64::from(rect[0] + rect[2] / 2.0));
            let marks = marks.iter().filter(|(_, own)| *own == paint);
            marks
                .filter(|(rect, _)| (400.0..500.0).contains(&place(rect)))
                .count()
        };
        for paint in [Paint::Base(Base::G), Paint::Insertion, Paint::Text] {
            let found = count(&few, near, paint);
            assert_eq!(found, count(&every, far, paint), "{paint:?}");
            assert!(found >= 10, "{paint:?} {found}");
        }
        // The insertion before base 506 is outside the view, and its box reaches into it.
        let edge = few.iter().filter(|(rect, paint)| {
            let middle = rect[0] + rect[2] / 2.0;
            *paint == Paint::Insertion && rect[0] < 100.0 && middle > 100.0
        });
        assert_eq!(edge.count(), 1);
    }

    #[test]
    fn sizes_give_the_height_of_rows_and_of_their_letters() {
        let letters = |primitives: &[Primitive]| -> Vec<f32> {
            primitives
                .iter()
                .filter_map(|primitive| match primitive {
                    Primitive::Text { size, .. } => Some(*size),
                    _ => None,
                })
                .collect()
        };
        let first = Sizes::default();
        let bar = |primitives: &[Primitive]| rects(primitives)[0].0;
        let plain = drawn(Mode::Expanded, first);
        assert_eq!(bar(&plain), [0.0, 1.0, 60.0, 8.0]);
        assert_eq!(letters(&plain), [8.0]);
        let tall = drawn(Mode::Expanded, Sizes { row: 15.0, ..first });
        assert_eq!(bar(&tall), [0.0, 1.0, 60.0, 13.0]);
        assert_eq!(letters(&tall), [11.0]);
        let low = drawn(Mode::Expanded, Sizes { row: 6.0, ..first });
        assert_eq!(bar(&low), [0.0, 1.0, 60.0, 4.0]);
        assert_eq!(letters(&low), [], "the letters do not fit in the row");
        let squished = Sizes {
            squished: 5.0,
            ..first
        };
        let shown = drawn(Mode::Squished, squished);
        assert_eq!(bar(&shown), [0.0, 0.0, 60.0, 4.0]);
        let heights = [Mode::Expanded, Mode::Squished].map(|mode| squished.row_height(mode));
        assert_eq!(heights, [10.0, 5.0]);
    }

    #[test]
    fn short_insertions_and_deletions_do_not_show() {
        let found = |indel| {
            let sizes = Sizes {
                indel,
                ..Sizes::default()
            };
            let shown = rects(&drawn(Mode::Expanded, sizes));
            let has = |wanted| shown.iter().any(|(_, paint)| *paint == wanted);
            let whole = ([60.0, 1.0, 30.0, 8.0], Paint::Strand(Strand::Forward));
            (
                has(Paint::Insertion),
                has(Paint::Text),
                shown.contains(&whole),
            )
        };
        assert_eq!(found(1), (true, true, false));
        assert_eq!(found(3), (false, true, false));
        assert_eq!(found(4), (false, false, true), "the read looks whole");
    }

    #[test]
    fn the_share_of_other_bases_that_colors_the_coverage_is_a_choice() {
        let mut pile = Coverage::new(region(0, 100));
        for base in *b"AAAAAAAGGG" {
            pile.add(&alignment(50, 0, vec![(Op::Match, 1)], &[base]));
        }
        let colored = |share| {
            let sizes = Sizes {
                share,
                ..Sizes::default()
            };
            let bars = rects(&coverage(view(0, 100), &pile, |_| Some(b'A'), sizes));
            bars.len() == 2
        };
        assert!(colored(0.2) && colored(0.3));
        assert!(!colored(0.35));
        assert!((Sizes::default().coverage - COVERAGE_HEIGHT).abs() < f32::EPSILON);
    }

    fn clipped(start: u64, cigar: Vec<(Op, u32)>, bases: &[u8]) -> Read {
        Read::new(alignment(start, 0, cigar, bases), &[b'A'; 200], 0, true)
    }

    #[test]
    fn soft_clips_draw_as_bases_beside_the_read() {
        let read = clipped(10, vec![(Op::SoftClip, 2), (Op::Match, 4)], b"GTAAAA");
        let found = rects(&reads(
            view(0, 100),
            &[read],
            &[0],
            &[],
            Mode::Expanded,
            PAIRS,
        ));
        assert!(found.contains(&([8.0, 1.0, 1.0, 8.0], Paint::Base(Base::G))));
        assert!(found.contains(&([9.0, 1.0, 1.0, 8.0], Paint::Base(Base::T))));
    }

    #[test]
    fn soft_clips_count_for_drawing_and_hits() {
        let read = clipped(103, vec![(Op::SoftClip, 6), (Op::Match, 4)], b"GGGGGGAAAA");
        let found = rects(&reads(
            view(0, 100),
            &[read],
            &[0],
            &[],
            Mode::Expanded,
            PAIRS,
        ));
        assert!(found.contains(&([97.0, 1.0, 1.0, 8.0], Paint::Base(Base::G))));
        let read = clipped(50, vec![(Op::SoftClip, 10), (Op::Match, 4)], &[b'C'; 14]);
        let found = hit(view(0, 100), &[read], &[0], &[], expanded(), (42.0, 5.0));
        assert_eq!(found, Some(0));
    }
}
