//! The marked ranges of a figure, as a band for each range in view, with its name, in rows.

use std::borrow::Cow;

use genie_core::{Region, Viewport};

use crate::scene::{Align, Font, Hue, Paint, Primitive};

/// The height of one row of bands.
pub const ROW_HEIGHT: f32 = 14.0;
const BAND_HEIGHT: f32 = 10.0;
const NAME_SIZE: f32 = 10.0;
const GLYPH_WIDTH: f32 = 0.6;
const INSET: f32 = 3.0;
const GAP: f32 = 6.0;
const LEAST: f32 = 2.0;
const MOST_ROWS: usize = 4;
/// The gray of a band, a quarter of the way from the color of lines to that of text.
const INK: u8 = 25;

/// A marked range of the reference.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Range<'a> {
    pub span: Region,
    pub name: &'a str,
    /// The color of the range. Without one, its band is gray.
    pub hue: Option<Hue>,
}

struct Band<'a> {
    left: f32,
    width: f32,
    name: &'a str,
    paint: Paint,
    /// Where the name goes, its alignment and if it is in the band.
    label: Option<(f32, Align, bool)>,
    /// The pixels that the band and its name use.
    reach: (f32, f32),
}

fn place<'a>(viewport: Viewport, range: &Range<'a>) -> Option<Band<'a>> {
    let Range { span, name, hue } = *range;
    let edge = viewport.width() as f32;
    let left = viewport.to_px(span.start() as f64) as f32;
    let right = viewport.to_px(span.end() as f64) as f32;
    if right < 0.0 || left > edge {
        return None;
    }
    let left = left.max(0.0);
    let width = (right.min(edge) - left).max(LEAST);
    let end = left + width;
    let size = name.chars().count() as f32 * NAME_SIZE * GLYPH_WIDTH;
    let (label, reach) = if name.is_empty() {
        (None, (left, end))
    } else if size + 2.0 * INSET <= width {
        (Some((left + INSET, Align::Start, true)), (left, end))
    } else if end + INSET + size <= edge || left - INSET - size < 0.0 {
        let label = (end + INSET, Align::Start, false);
        (Some(label), (left, end + INSET + size))
    } else {
        let label = (left - INSET, Align::End, false);
        (Some(label), (left - INSET - size, end))
    };
    Some(Band {
        left,
        width,
        name,
        paint: hue.map_or(Paint::Stain(INK), Paint::Tint),
        label,
        reach,
    })
}

/// The first row with room from `start` on. After the last row, the row that ends first.
fn row(edges: &mut Vec<f32>, start: f32) -> usize {
    if let Some(row) = edges.iter().position(|edge| edge + GAP <= start) {
        return row;
    }
    if edges.len() < MOST_ROWS {
        edges.push(f32::NEG_INFINITY);
        return edges.len() - 1;
    }
    (0..edges.len())
        .min_by(|a, b| edges[*a].total_cmp(&edges[*b]))
        .unwrap_or(0)
}

/// The bands in view from the left to the right, and the number of their rows. Each band has the
/// place of its range in the list and its row.
fn placed<'a>(viewport: Viewport, ranges: &[Range<'a>]) -> (Vec<(usize, usize, Band<'a>)>, usize) {
    let mut bands: Vec<(usize, Band)> = ranges
        .iter()
        .enumerate()
        .filter_map(|(at, range)| Some((at, place(viewport, range)?)))
        .collect();
    bands.sort_by(|a, b| a.1.reach.0.total_cmp(&b.1.reach.0));
    let mut edges = Vec::new();
    let bands = bands
        .into_iter()
        .map(|(at, band)| {
            let row = row(&mut edges, band.reach.0);
            edges[row] = edges[row].max(band.reach.1);
            (at, row, band)
        })
        .collect();
    (bands, edges.len())
}

/// The place in the list of the range whose band or name is at a point of the lane of the bands.
pub fn at(viewport: Viewport, ranges: &[Range], (x, y): (f32, f32)) -> Option<usize> {
    let (bands, _) = placed(viewport, ranges);
    let mut bands = bands.iter().rev();
    let found = bands.find(|(_, row, band)| {
        let top = *row as f32 * ROW_HEIGHT;
        (top..top + ROW_HEIGHT).contains(&y) && (band.reach.0..=band.reach.1).contains(&x)
    })?;
    Some(found.0)
}

/// The bands of the ranges in view, in rows so that no two bands or names touch, and the number
/// of rows. The number is 0 when no range is in view. A name goes in its band when it fits, else
/// next to it.
pub fn scene(viewport: Viewport, ranges: &[Range]) -> (Vec<Primitive>, usize) {
    let (bands, rows) = placed(viewport, ranges);
    let mut primitives = Vec::new();
    for (_, row, band) in bands {
        let top = row as f32 * ROW_HEIGHT + (ROW_HEIGHT - BAND_HEIGHT) / 2.0;
        primitives.push(Primitive::Rect {
            x: band.left,
            y: top,
            width: band.width,
            height: BAND_HEIGHT,
            paint: band.paint,
        });
        if let Some((x, align, inside)) = band.label {
            primitives.push(Primitive::Text {
                x,
                y: top + BAND_HEIGHT / 2.0,
                content: Cow::Owned(band.name.to_owned()),
                size: NAME_SIZE,
                paint: if inside { Paint::Text } else { Paint::Muted },
                font: Font::Ui,
                align,
            });
        }
    }
    (primitives, rows)
}

#[cfg(test)]
mod tests {
    use genie_core::{Region, Viewport};

    use super::{ROW_HEIGHT, Range, scene};
    use crate::scene::{Align, Hue, Paint, Primitive};

    fn view() -> Viewport {
        Viewport::new(10_000, 1_000.0).show(Region::between(0, 1_000))
    }

    fn range(start: u64, end: u64, name: &str) -> Range<'_> {
        Range {
            span: Region::between(start, end),
            name,
            hue: None,
        }
    }

    #[test]
    fn colored_ranges_have_bands_of_their_color() {
        let green = Range {
            hue: Some(Hue::Green),
            ..range(100, 300, "Open")
        };
        let (primitives, _) = scene(view(), &[green, range(500, 600, "Plain")]);
        let paints: Vec<Paint> = primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Rect { paint, .. } => Some(*paint),
                _ => None,
            })
            .collect();
        assert_eq!(paints, [Paint::Tint(Hue::Green), Paint::Stain(25)]);
    }

    fn bands(primitives: &[Primitive]) -> Vec<(f32, f32, f32)> {
        primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Rect { x, y, width, .. } => Some((*x, *y, *width)),
                _ => None,
            })
            .collect()
    }

    fn names(primitives: &[Primitive]) -> Vec<(String, f32, Paint, Align)> {
        primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Text {
                    x,
                    content,
                    paint,
                    align,
                    ..
                } => Some((content.to_string(), *x, *paint, *align)),
                _ => None,
            })
            .collect()
    }

    #[test]
    fn regions_in_view_become_bands_with_their_names() {
        let regions = [
            range(100, 300, "Promoter"),
            range(500, 505, "Enhancer"),
            range(5_000, 6_000, "Away"),
        ];
        let (primitives, rows) = scene(view(), &regions);
        assert_eq!(rows, 1);
        assert_eq!(bands(&primitives), [(100.0, 2.0, 200.0), (500.0, 2.0, 5.0)]);
        assert_eq!(
            names(&primitives),
            [
                ("Promoter".to_owned(), 103.0, Paint::Text, Align::Start),
                ("Enhancer".to_owned(), 508.0, Paint::Muted, Align::Start),
            ]
        );
    }

    #[test]
    fn overlapping_regions_take_more_rows() {
        let regions = [
            range(100, 300, "A"),
            range(200, 400, "B"),
            range(600, 700, "C"),
        ];
        let (primitives, rows) = scene(view(), &regions);
        assert_eq!(rows, 2);
        let tops: Vec<f32> = bands(&primitives).iter().map(|band| band.1).collect();
        assert_eq!(tops, [2.0, ROW_HEIGHT + 2.0, 2.0]);
    }

    #[test]
    fn names_at_the_right_edge_go_left_of_their_band() {
        let (primitives, _) = scene(view(), &[range(990, 995, "Last region")]);
        assert_eq!(
            names(&primitives),
            [("Last region".to_owned(), 987.0, Paint::Muted, Align::End)]
        );
    }

    #[test]
    fn tiny_regions_stay_visible_and_long_ones_end_at_the_edges() {
        let regions = [range(2_040, 2_041, ""), range(1_000, 9_000, "Long")];
        let (primitives, rows) = scene(view().show(Region::between(2_000, 6_000)), &regions);
        assert_eq!(rows, 2);
        assert_eq!(
            bands(&primitives),
            [(0.0, 2.0, 1_000.0), (10.0, ROW_HEIGHT + 2.0, 2.0)]
        );
        assert_eq!(names(&primitives).len(), 1);
    }

    #[test]
    fn no_region_in_view_gives_no_rows() {
        let (primitives, rows) = scene(view(), &[range(5_000, 6_000, "Far")]);
        assert_eq!(primitives, []);
        assert_eq!(rows, 0);
    }

    #[test]
    fn rows_stop_at_four() {
        let regions: Vec<Range> = (0..6)
            .map(|index| range(100 + index, 300, "Same"))
            .collect();
        let (primitives, rows) = scene(view(), &regions);
        assert_eq!(rows, 4);
        assert_eq!(bands(&primitives).len(), 6);
    }

    #[test]
    fn a_point_finds_the_band_or_its_name() {
        let viewport = genie_core::Viewport::part(genie_core::Region::between(0, 1_000), 1_000.0);
        let range = |start, end, name| super::Range {
            span: genie_core::Region::between(start, end),
            name,
            hue: None,
        };
        let ranges = [
            range(200, 400, "B"),
            range(100, 300, "A"),
            range(600, 602, "exon"),
        ];
        let at = |x, y| super::at(viewport, &ranges, (x, y));
        assert_eq!((at(150.0, 5.0), at(250.0, 5.0)), (Some(1), Some(1)));
        assert_eq!(at(250.0, super::ROW_HEIGHT + 5.0), Some(0));
        assert_eq!((at(350.0, 5.0), at(500.0, 5.0)), (None, None));
        assert_eq!(at(612.0, 5.0), Some(2), "the name beside a short band");
    }
}
