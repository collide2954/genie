use std::borrow::Cow;

use genie_core::{Feature, Region, Strand, Viewport};

use crate::figure;
use crate::scene::{Align, Font, Hue, LABEL_SIZE, Paint, Primitive};

pub const LIMIT: usize = 10;
/// The most rows that a track shows. An expanded track that needs more rows shows squished, and
/// a note under its rows counts the others.
pub const MOST_ROWS: usize = 100;
/// The height of the note under the rows of a track that needs more than `MOST_ROWS` rows.
pub const NOTE_HEIGHT: f32 = 14.0;

const NOTE_INSET: f32 = 6.0;
const LABEL_GAP: f32 = 6.0;
const GLYPH_WIDTH: f32 = 0.6;
const CHEVRON_SIZE: f32 = 2.5;
const CHEVRON_SPACING: f32 = 24.0;
const CHEVRON_MIN: f32 = 12.0;
const REACH: f32 = 2.0;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Mode {
    Expanded,
    Squished,
    Collapsed,
}

/// The names of the modes in sessions and in the options of web pages.
pub const MODES: [(&str, Mode); 3] = [
    ("expanded", Mode::Expanded),
    ("squished", Mode::Squished),
    ("collapsed", Mode::Collapsed),
];

struct Shape {
    /// The height of a row without the names.
    row: f32,
    tall: (f32, f32),
    short: (f32, f32),
    line: f32,
    marks: bool,
}

const FULL: Shape = Shape {
    row: 10.0,
    tall: (1.0, 9.0),
    short: (3.0, 5.0),
    line: 5.0,
    marks: true,
};

const SQUISHED: Shape = Shape {
    row: 6.0,
    tall: (0.0, 5.0),
    short: (1.0, 3.0),
    line: 2.0,
    marks: false,
};

impl Mode {
    pub fn fit(rows: usize) -> Self {
        if rows <= LIMIT {
            Self::Expanded
        } else {
            Self::Squished
        }
    }

    /// The mode in which a track with this mode and rows shows. A track that needs more than
    /// `MOST_ROWS` rows shows squished in place of expanded.
    #[must_use]
    pub fn shown(self, rows: usize) -> Self {
        if self == Self::Expanded && rows > MOST_ROWS {
            Self::Squished
        } else {
            self
        }
    }

    /// The height of a row with names of a size. Squished rows have no names.
    pub fn row_height(self, label: f32) -> f32 {
        let shape = self.shape();
        shape.row + if shape.marks { label } else { 0.0 }
    }

    fn shape(self) -> &'static Shape {
        match self {
            Self::Expanded | Self::Collapsed => &FULL,
            Self::Squished => &SQUISHED,
        }
    }
}

/// The feature under a point of a lane of features in their rows, with names of a size.
pub fn hit(
    viewport: Viewport,
    features: &[Feature],
    rows: &[usize],
    (mode, label): (Mode, f32),
    x: f32,
    y: f32,
) -> Option<usize> {
    if y < 0.0 {
        return None;
    }
    let row = (y / mode.row_height(label)) as usize;
    if mode != Mode::Collapsed && row >= MOST_ROWS {
        return None;
    }
    let px = |bp: u64| viewport.to_px(bp as f64) as f32;
    features
        .iter()
        .zip(rows)
        .enumerate()
        .filter(|(_, (_, own))| match mode {
            Mode::Collapsed => row == 0,
            Mode::Expanded | Mode::Squished => **own == row,
        })
        .map(|(index, (feature, _))| {
            let span = feature.span();
            let distance = (px(span.start()) - x).max(x - px(span.end())).max(0.0);
            (index, distance)
        })
        .filter(|(_, distance)| *distance <= REACH)
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .map(|(index, _)| index)
}

/// The marks of features in their rows, with names of a size.
pub fn scene(
    viewport: Viewport,
    features: &[Feature],
    rows: &[usize],
    (mode, label): (Mode, f32),
    hue: Hue,
    colors: bool,
) -> Vec<Primitive> {
    let (shape, row_height) = (mode.shape(), mode.row_height(label));
    let visible = viewport.visible();
    let width = viewport.width() as f32;
    let px = |bp: u64| viewport.to_px(bp as f64) as f32;
    let bar = |region: Region, top: f32, (offset, height): (f32, f32), paint: Paint| {
        let left = px(region.start()).max(-1.0);
        let right = px(region.end()).min(width + 1.0);
        Primitive::Rect {
            x: left,
            y: top + offset,
            width: (right - left).max(1.0),
            height,
            paint,
        }
    };
    let mut primitives = Vec::new();
    let mut labels = Labels {
        size: label,
        ..Labels::default()
    };
    let mut narrow = Columns::default();
    for (feature, &row) in features.iter().zip(rows) {
        let span = feature.span();
        if span.start() > visible.end() || span.end() < visible.start() {
            continue;
        }
        if mode != Mode::Collapsed && row >= MOST_ROWS {
            continue;
        }
        let row = if mode == Mode::Collapsed { 0 } else { row };
        let extent = (px(span.start()), px(span.end()));
        if narrow.taken(row, extent) {
            continue;
        }
        let top = row as f32 * row_height;
        let paint = feature
            .color()
            .filter(|_| colors)
            .map_or(Paint::Hue(hue), |color| {
                crate::palette::exact(color).map_or(Paint::Rgb(color), Paint::Hue)
            });
        let blocks = feature.blocks();
        for pair in blocks.windows(2) {
            let (left, right) = (px(pair[0].end()), px(pair[1].start()));
            if right <= left {
                continue;
            }
            if let Some(intron) = Region::new(pair[0].end(), pair[1].start()) {
                primitives.push(bar(intron, top, (shape.line, 1.0), paint));
            }
            if shape.marks && feature.strand() != Strand::Unknown {
                let forward = feature.strand() == Strand::Forward;
                chevrons(
                    &mut primitives,
                    (left, right),
                    width,
                    top + shape.line + 0.5,
                    forward,
                    paint,
                );
            }
        }
        for block in blocks {
            match feature
                .coding()
                .and_then(|coding| coding.intersection(*block))
            {
                Some(coding) => {
                    if let Some(before) =
                        Region::new(block.start(), coding.start()).filter(|part| !part.is_empty())
                    {
                        primitives.push(bar(before, top, shape.short, paint));
                    }
                    primitives.push(bar(coding, top, shape.tall, paint));
                    if let Some(after) =
                        Region::new(coding.end(), block.end()).filter(|part| !part.is_empty())
                    {
                        primitives.push(bar(after, top, shape.short, paint));
                    }
                }
                None => primitives.push(bar(*block, top, shape.short, paint)),
            }
        }
        if shape.marks && !feature.name().is_empty() {
            let y = top + row_height - label / 2.0;
            labels.place(feature.name(), row, extent, (width, y));
        }
    }
    primitives.extend(labels.texts);
    primitives
}

/// The note under the rows of a track that needs more rows than it shows, as "900 more rows ·
/// zoom in or filter". A collapsed track has no note.
pub fn more_rows(rows: usize, (mode, label): (Mode, f32)) -> Option<Primitive> {
    if mode == Mode::Collapsed || rows <= MOST_ROWS {
        return None;
    }
    let hidden = rows - MOST_ROWS;
    let noun = if hidden == 1 { "row" } else { "rows" };
    Some(Primitive::Text {
        x: NOTE_INSET,
        y: MOST_ROWS as f32 * mode.row_height(label) + NOTE_HEIGHT / 2.0,
        content: Cow::Owned(format!(
            "{} more {noun} · zoom in or filter",
            genie_core::grouped(hidden as u64)
        )),
        size: LABEL_SIZE,
        paint: Paint::Muted,
        font: Font::Ui,
        align: Align::Start,
    })
}

/// The shape of a lane of features in their rows and a mode. A collapsed lane has one row. A
/// lane shows at most [`MOST_ROWS`] rows, and a note under them counts the others.
#[must_use]
pub fn shape(rows: usize, (mode, label): (Mode, f32)) -> figure::Shape {
    let rows = if mode == Mode::Collapsed {
        1
    } else {
        rows.max(1)
    };
    let shown = rows.min(MOST_ROWS);
    let note = if rows > shown { NOTE_HEIGHT } else { 0.0 };
    let row_height = mode.row_height(label);
    figure::Shape {
        height: shown as f32 * row_height + note,
        rows: shown,
        fixed: 0.0,
        row_height,
    }
}

#[derive(Default)]
struct Columns(Vec<i64>);

impl Columns {
    fn taken(&mut self, row: usize, (left, right): (f32, f32)) -> bool {
        if right - left >= 1.0 {
            return false;
        }
        if self.0.len() <= row {
            self.0.resize(row + 1, i64::MIN);
        }
        let column = left.floor() as i64;
        let taken = self.0[row] == column;
        self.0[row] = column;
        taken
    }
}

#[derive(Default)]
struct Labels {
    size: f32,
    edges: Vec<f32>,
    texts: Vec<Primitive>,
}

impl Labels {
    fn place(&mut self, name: &str, row: usize, (left, right): (f32, f32), (width, y): (f32, f32)) {
        let half = name.chars().count() as f32 * self.size * GLYPH_WIDTH / 2.0;
        let center = f32::midpoint(left.max(0.0), right.min(width));
        let center = if width > half * 2.0 {
            center.clamp(half, width - half)
        } else {
            center
        };
        if self.edges.len() <= row {
            self.edges.resize(row + 1, f32::NEG_INFINITY);
        }
        if center - half >= self.edges[row] + LABEL_GAP {
            self.edges[row] = center + half;
            self.texts.push(Primitive::Text {
                x: center,
                y,
                content: Cow::Owned(name.to_owned()),
                size: self.size,
                paint: Paint::Text,
                font: Font::Ui,
                align: Align::Center,
            });
        }
    }
}

fn chevrons(
    primitives: &mut Vec<Primitive>,
    (left, right): (f32, f32),
    width: f32,
    y: f32,
    forward: bool,
    paint: Paint,
) {
    let length = right - left;
    if length < CHEVRON_MIN {
        return;
    }
    let count = (length / CHEVRON_SPACING).floor().max(1.0);
    let step = length / count;
    let first = ((-left / step - 0.5).ceil()).max(0.0);
    let last = ((width - left) / step - 0.5).floor().min(count - 1.0);
    let mut index = first;
    while index <= last {
        primitives.push(Primitive::Chevron {
            x: left + step * (index + 0.5),
            y,
            size: CHEVRON_SIZE,
            forward,
            paint,
        });
        index += 1.0;
    }
}

#[cfg(test)]
mod tests {
    use genie_core::{Feature, Region, Strand, Viewport};

    use super::{LIMIT, MOST_ROWS, Mode, NOTE_HEIGHT};
    use crate::figure::Shape;
    use crate::scene::{Hue, LABEL_SIZE, Paint, Primitive};

    fn region(start: u64, end: u64) -> Region {
        Region::new(start, end).unwrap()
    }

    fn view() -> Viewport {
        Viewport::new(1_000_000, 100.0).show(region(0, 100))
    }

    fn named(name: &str, start: u64, end: u64) -> Feature {
        Feature::new(name, region(start, end), Strand::Forward)
    }

    fn transcript(strand: Strand) -> Feature {
        Feature::new("ABC", region(10, 90), strand)
            .with_blocks(vec![region(10, 30), region(70, 90)])
            .with_coding(Some(region(20, 80)))
    }

    fn scene(
        viewport: Viewport,
        features: &[Feature],
        rows: &[usize],
        mode: Mode,
        hue: Hue,
        colors: bool,
    ) -> Vec<Primitive> {
        super::scene(viewport, features, rows, (mode, LABEL_SIZE), hue, colors)
    }

    fn hit(
        viewport: Viewport,
        features: &[Feature],
        rows: &[usize],
        mode: Mode,
        x: f32,
        y: f32,
    ) -> Option<usize> {
        super::hit(viewport, features, rows, (mode, LABEL_SIZE), x, y)
    }

    fn shape(rows: usize, mode: Mode) -> Shape {
        super::shape(rows, (mode, LABEL_SIZE))
    }

    fn more_rows(rows: usize, mode: Mode) -> Option<Primitive> {
        super::more_rows(rows, (mode, LABEL_SIZE))
    }

    fn draw(features: &[Feature], rows: &[usize], mode: Mode) -> Vec<Primitive> {
        scene(view(), features, rows, mode, Hue::Green, true)
    }

    #[test]
    fn narrow_features_share_pixel_columns() {
        let features: Vec<Feature> = (0..10_000)
            .map(|start| Feature::new("", region(start, start + 1), Strand::Unknown))
            .collect();
        let wide = Viewport::new(1_000_000, 100.0).show(region(0, 10_000));
        for (mode, rows) in [
            (Mode::Collapsed, vec![0; 10_000]),
            (Mode::Squished, (0..10_000).map(|index| index % 3).collect()),
        ] {
            let found = scene(wide, &features, &rows, mode, Hue::Green, true);
            assert!(found.len() <= 3 * 101, "{mode:?}: {}", found.len());
        }
        let wider = [named("a", 0, 10_000)];
        assert_eq!(
            scene(wide, &wider, &[0], Mode::Squished, Hue::Green, true).len(),
            1
        );
    }

    #[test]
    fn lanes_have_their_rows_up_to_the_most_rows() {
        assert_eq!(shape(3, Mode::Expanded).height, 60.0);
        assert_eq!(shape(3, Mode::Squished).height, 18.0);
        let collapsed = Shape {
            height: 20.0,
            rows: 1,
            fixed: 0.0,
            row_height: 20.0,
        };
        assert_eq!(shape(3, Mode::Collapsed), collapsed);
        assert_eq!(shape(0, Mode::Expanded).rows, 1);
        let long = shape(MOST_ROWS + 5, Mode::Squished);
        let height = MOST_ROWS as f32 * Mode::Squished.row_height(LABEL_SIZE) + NOTE_HEIGHT;
        assert_eq!((long.rows, long.height), (MOST_ROWS, height));
    }

    #[test]
    fn file_colors_paint_their_features() {
        let colored =
            Feature::new("a", region(10, 20), Strand::Unknown).with_color(Some([1, 2, 3]));
        let plain = Feature::new("b", region(30, 40), Strand::Unknown);
        let paints = |colors| -> Vec<Paint> {
            scene(
                view(),
                &[colored.clone(), plain.clone()],
                &[0, 0],
                Mode::Squished,
                Hue::Blue,
                colors,
            )
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Rect { paint, .. } => Some(*paint),
                _ => None,
            })
            .collect()
        };
        assert_eq!(paints(true), [Paint::Rgb([1, 2, 3]), Paint::Hue(Hue::Blue)]);
        assert_eq!(
            paints(false),
            [Paint::Hue(Hue::Blue), Paint::Hue(Hue::Blue)]
        );
    }

    fn rects(primitives: &[Primitive]) -> Vec<[f32; 4]> {
        let mut rects: Vec<[f32; 4]> = primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Rect {
                    x,
                    y,
                    width,
                    height,
                    ..
                } => Some([*x, *y, *width, *height]),
                _ => None,
            })
            .collect();
        rects.sort_by(|a, b| a.partial_cmp(b).unwrap());
        rects
    }

    fn texts(primitives: &[Primitive]) -> Vec<(String, f32, f32)> {
        primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Text { content, x, y, .. } => Some((content.to_string(), *x, *y)),
                _ => None,
            })
            .collect()
    }

    fn chevrons(primitives: &[Primitive]) -> Vec<(f32, f32, bool)> {
        primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Chevron { x, y, forward, .. } => Some((*x, *y, *forward)),
                _ => None,
            })
            .collect()
    }

    #[test]
    fn hits_the_feature_under_the_pointer() {
        let features = [named("a", 10, 20), named("b", 10, 20), named("c", 50, 60)];
        let rows = [0, 1, 0];
        let at = |mode, x, y| hit(view(), &features, &rows, mode, x, y);
        assert_eq!(at(Mode::Expanded, 15.0, 5.0), Some(0));
        assert_eq!(at(Mode::Expanded, 15.0, 25.0), Some(1));
        assert_eq!(at(Mode::Expanded, 55.0, 5.0), Some(2));
        assert_eq!(at(Mode::Expanded, 35.0, 5.0), None);
        assert_eq!(at(Mode::Squished, 15.0, 7.0), Some(1));
        assert_eq!(at(Mode::Collapsed, 55.0, 5.0), Some(2));
        assert_eq!(at(Mode::Collapsed, 15.0, 25.0), None);
    }

    #[test]
    fn hits_small_features_near_the_pointer() {
        let wide = Viewport::new(1_000_000, 100.0).show(region(0, 10_000));
        let features = [named("a", 1_000, 1_001)];
        assert_eq!(
            hit(wide, &features, &[0], Mode::Expanded, 11.5, 5.0),
            Some(0)
        );
        assert_eq!(hit(wide, &features, &[0], Mode::Expanded, 14.0, 5.0), None);
    }

    #[test]
    fn fit_squishes_rows_past_the_limit() {
        assert_eq!(Mode::fit(LIMIT), Mode::Expanded);
        assert_eq!(Mode::fit(LIMIT + 1), Mode::Squished);
    }

    #[test]
    fn tracks_show_their_first_rows_and_a_note_of_the_others() {
        assert_eq!(Mode::Expanded.shown(MOST_ROWS), Mode::Expanded);
        assert_eq!(Mode::Expanded.shown(MOST_ROWS + 1), Mode::Squished);
        assert_eq!(Mode::Squished.shown(1_000), Mode::Squished);
        assert_eq!(Mode::Collapsed.shown(1_000), Mode::Collapsed);
        let features: Vec<Feature> = (0..150).map(|_| named("", 10, 20)).collect();
        let rows: Vec<usize> = (0..150).collect();
        let found = draw(&features, &rows, Mode::Squished);
        let bottom = MOST_ROWS as f32 * Mode::Squished.row_height(LABEL_SIZE);
        assert_eq!(found.len(), MOST_ROWS);
        assert!(found.iter().all(|primitive| match primitive {
            Primitive::Rect { y, .. } => *y < bottom,
            _ => false,
        }));
        assert_eq!(
            hit(view(), &features, &rows, Mode::Squished, 15.0, bottom - 1.0),
            Some(MOST_ROWS - 1)
        );
        assert_eq!(
            hit(view(), &features, &rows, Mode::Squished, 15.0, bottom + 1.0),
            None
        );
        let Some(Primitive::Text { content, y, .. }) = more_rows(150, Mode::Squished) else {
            panic!("expected a note");
        };
        assert_eq!(content, "50 more rows · zoom in or filter");
        assert!(y > bottom && y < bottom + NOTE_HEIGHT, "{y}");
        let Some(Primitive::Text { content, .. }) = more_rows(MOST_ROWS + 1, Mode::Squished) else {
            panic!("expected a note");
        };
        assert_eq!(content, "1 more row · zoom in or filter");
        assert_eq!(more_rows(MOST_ROWS, Mode::Squished), None);
        assert_eq!(more_rows(1_000, Mode::Collapsed), None);
        assert_eq!(draw(&features, &rows, Mode::Collapsed).len(), 150);
    }

    #[test]
    fn draws_coding_parts_tall_and_untranslated_parts_short() {
        let primitives = draw(&[transcript(Strand::Forward)], &[0], Mode::Expanded);
        assert_eq!(
            rects(&primitives),
            [
                [10.0, 3.0, 10.0, 5.0],
                [20.0, 1.0, 10.0, 9.0],
                [30.0, 5.0, 40.0, 1.0],
                [70.0, 1.0, 10.0, 9.0],
                [80.0, 3.0, 10.0, 5.0],
            ]
        );
    }

    #[test]
    fn paints_glyphs_with_the_track_hue_and_labels_as_text() {
        for primitive in draw(&[transcript(Strand::Forward)], &[0], Mode::Expanded) {
            let paint = match primitive {
                Primitive::Rect { paint, .. } | Primitive::Chevron { paint, .. } => paint,
                Primitive::Text { paint, .. } => {
                    assert_eq!(paint, Paint::Text);
                    continue;
                }
                Primitive::Label { .. }
                | Primitive::Note { .. }
                | Primitive::Arc { .. }
                | Primitive::Line { .. }
                | Primitive::Ribbon { .. }
                | Primitive::Path { .. } => {
                    panic!("features have no range labels, arcs, lines or bands")
                }
            };
            assert_eq!(paint, Paint::Hue(Hue::Green));
        }
    }

    #[test]
    fn writes_labels_below_features() {
        let primitives = draw(&[transcript(Strand::Forward)], &[0], Mode::Expanded);
        assert_eq!(texts(&primitives), [("ABC".to_owned(), 50.0, 15.0)]);
    }

    #[test]
    fn larger_names_make_higher_rows() {
        let features = [named("a", 10, 20), named("b", 10, 20)];
        let large = (Mode::Expanded, 14.0);
        let found = super::scene(view(), &features, &[0, 1], large, Hue::Green, true);
        let names = [("a".to_owned(), 15.0, 17.0), ("b".to_owned(), 15.0, 41.0)];
        assert_eq!(texts(&found), names);
        let tops: Vec<f32> = rects(&found).iter().map(|rect| rect[1]).collect();
        assert_eq!(tops, [1.0, 25.0]);
        assert_eq!(super::shape(2, large).height, 48.0);
        let at = |y| super::hit(view(), &features, &[0, 1], large, 15.0, y);
        assert_eq!((at(22.0), at(26.0)), (Some(0), Some(1)));
        assert_eq!(super::shape(2, (Mode::Squished, 14.0)).height, 12.0);
    }

    #[test]
    fn stacks_rows_by_mode() {
        let features = [named("a", 10, 20), named("b", 10, 20)];
        let tops = |mode| -> Vec<f32> {
            rects(&draw(&features, &[0, 1], mode))
                .iter()
                .map(|rect| rect[1])
                .collect()
        };
        assert_eq!(tops(Mode::Expanded), [1.0, 21.0]);
        assert_eq!(tops(Mode::Squished), [0.0, 6.0]);
        assert_eq!(tops(Mode::Collapsed), [1.0, 1.0]);
    }

    #[test]
    fn squished_rows_have_no_labels_or_chevrons() {
        let primitives = draw(&[transcript(Strand::Forward)], &[0], Mode::Squished);
        assert_eq!(texts(&primitives), []);
        assert_eq!(chevrons(&primitives), []);
    }

    #[test]
    fn skips_labels_that_would_overlap() {
        let features = [
            named("first", 10, 12),
            named("second", 14, 16),
            named("third", 80, 82),
        ];
        let primitives = draw(&features, &[0, 0, 0], Mode::Expanded);
        let names: Vec<String> = texts(&primitives).into_iter().map(|text| text.0).collect();
        assert_eq!(names, ["first", "third"]);
    }

    #[test]
    fn points_chevrons_on_introns_with_the_strand() {
        let forward = draw(&[transcript(Strand::Forward)], &[0], Mode::Expanded);
        assert_eq!(chevrons(&forward), [(50.0, 5.5, true)]);
        let reverse = draw(&[transcript(Strand::Reverse)], &[0], Mode::Expanded);
        assert_eq!(chevrons(&reverse), [(50.0, 5.5, false)]);
        let unknown = draw(&[transcript(Strand::Unknown)], &[0], Mode::Expanded);
        assert_eq!(chevrons(&unknown), []);
    }

    #[test]
    fn skips_features_outside_the_view() {
        let features = [named("a", 10, 20), named("b", 500, 600)];
        assert_eq!(rects(&draw(&features, &[0, 0], Mode::Expanded)).len(), 1);
    }

    #[test]
    fn keeps_small_blocks_one_pixel_wide() {
        let wide = Viewport::new(1_000_000, 100.0).show(region(0, 10_000));
        let features = [named("", 10, 20)];
        let primitives = scene(wide, &features, &[0], Mode::Expanded, Hue::Blue, true);
        assert_eq!(rects(&primitives), [[0.1, 1.0, 1.0, 9.0]]);
    }
}
