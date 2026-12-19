//! Lines and colored ranges through all tracks. The grid lines stand at the large ticks of the
//! ruler, and the center lines at the middle of the view.

use genie_core::{Region, Viewport};

use crate::ruler;
use crate::scene::{Hue, Paint};

/// A base of at least this many pixels has a center line at each of its sides.
const WIDE_BASE: f64 = 4.0;
/// The least width of a colored range in pixels.
const LEAST: f32 = 2.0;

/// The colored ranges and the left edges of the lines of a panel. A line is one pixel wide.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Guides {
    /// The ranges with a color. Their fill is under the data, and the lines at their ends are
    /// over the data.
    pub ranges: Vec<Wash>,
    /// The lines under the data.
    pub grid: Vec<f32>,
    /// The lines over the data.
    pub center: Vec<f32>,
}

/// A colored range in a panel.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Wash {
    pub left: f32,
    pub width: f32,
    pub hue: Hue,
}

impl Wash {
    /// The left edges of the lines at its two ends.
    fn edges(self) -> [f32; 2] {
        [self.left, self.left + self.width - 1.0]
    }
}

/// A stripe from the top to the bottom of the tracks, with its left edge, its width and its paint.
pub type Stripe = (f32, f32, Paint);

impl Guides {
    /// The stripes under the data.
    pub fn under(&self) -> Vec<Stripe> {
        let ranges = self.ranges.iter();
        let ranges = ranges.map(|range| (range.left, range.width, Paint::Wash(range.hue)));
        let grid = self.grid.iter().map(|&x| (x, 1.0, Paint::Line));
        ranges.chain(grid).collect()
    }

    /// The stripes over the data.
    pub fn over(&self) -> Vec<Stripe> {
        let edges = self.ranges.iter().flat_map(|range| {
            let line = |x| (x, 1.0, Paint::Tint(range.hue));
            range.edges().map(line)
        });
        let center = self.center.iter().map(|&x| (x, 1.0, Paint::Muted));
        edges.chain(center).collect()
    }
}

/// The colored ranges in view. The end of a range that goes on past the view is a little outside
/// it, so that its line does not show.
pub fn ranges(viewport: Viewport, ranges: impl IntoIterator<Item = (Region, Hue)>) -> Vec<Wash> {
    let edge = viewport.width() as f32;
    let place = |(span, hue): (Region, Hue)| {
        let left = viewport.to_px(span.start() as f64) as f32;
        let right = (viewport.to_px(span.end() as f64) as f32).max(left + LEAST);
        let wash = Wash {
            left: left.max(-LEAST),
            width: right.min(edge + LEAST) - left.max(-LEAST),
            hue,
        };
        (right > 0.0 && left < edge).then_some(wash)
    };
    ranges.into_iter().filter_map(place).collect()
}

/// The lines at the large ticks of a ruler with positions of a size.
pub fn grid(viewport: Viewport, size: f32) -> Vec<f32> {
    let step = ruler::label_step(viewport, size);
    let first = (viewport.start().max(0.0) / step as f64).ceil() as u64;
    let end = viewport.end().min(viewport.length() as f64);
    let last = (end.max(0.0) / step as f64).floor() as u64;
    (first..=last)
        .map(|tick| viewport.to_px((tick * step) as f64) as f32)
        .collect()
}

/// The line at the middle of the view. When the bases are wide, two lines show the base that is
/// there.
pub fn center(viewport: Viewport) -> Vec<f32> {
    let middle = viewport.width() / 2.0;
    let base = viewport.to_bp(middle).floor();
    let (from, to) = (viewport.to_px(base), viewport.to_px(base + 1.0));
    if to - from < WIDE_BASE {
        return vec![middle.floor() as f32];
    }
    vec![from as f32, to as f32]
}

#[cfg(test)]
mod tests {
    use genie_core::{Region, Viewport};

    use super::{Guides, Wash, center, grid, ranges};
    use crate::ruler::{self, LABEL_SIZE};
    use crate::scene::{Hue, Paint, Primitive};

    fn view(start: u64, end: u64) -> Viewport {
        Viewport::new(10_000, 1_000.0).show(Region::between(start, end))
    }

    #[test]
    fn grid_lines_stand_at_the_large_ticks_of_the_ruler() {
        for (viewport, size) in [
            (view(0, 1_000), LABEL_SIZE),
            (view(123, 1_623), LABEL_SIZE),
            (view(9_000, 10_000), 16.0),
            (Viewport::new(300, 1_000.0), LABEL_SIZE),
        ] {
            let ticks: Vec<f32> = ruler::scene(viewport, 20.0, size)
                .into_iter()
                .filter_map(|primitive| match primitive {
                    Primitive::Rect {
                        x,
                        paint: Paint::Muted,
                        ..
                    } => Some(x),
                    _ => None,
                })
                .collect();
            assert!(ticks.len() > 2, "{ticks:?}");
            assert_eq!(grid(viewport, size), ticks);
        }
    }

    #[test]
    fn ranges_in_view_have_a_fill_and_a_line_at_each_end() {
        let spans = [
            (Region::between(100, 300), Hue::Green),
            (Region::between(500, 501), Hue::Blue),
            (Region::between(5_000, 6_000), Hue::Orange),
        ];
        let found = ranges(view(0, 1_000), spans);
        let wash = |left, width, hue| Wash { left, width, hue };
        assert_eq!(
            found,
            [wash(100.0, 200.0, Hue::Green), wash(500.0, 2.0, Hue::Blue)]
        );
        let guides = Guides {
            ranges: found[..1].to_vec(),
            grid: vec![200.0],
            center: vec![500.0],
        };
        assert_eq!(
            guides.under(),
            [
                (100.0, 200.0, Paint::Wash(Hue::Green)),
                (200.0, 1.0, Paint::Line)
            ]
        );
        assert_eq!(
            guides.over(),
            [
                (100.0, 1.0, Paint::Tint(Hue::Green)),
                (299.0, 1.0, Paint::Tint(Hue::Green)),
                (500.0, 1.0, Paint::Muted)
            ]
        );
    }

    /// The whole view is in the range, so no line of an end shows.
    #[test]
    fn a_range_past_the_view_has_its_ends_outside() {
        let found = ranges(view(2_000, 3_000), [(Region::between(0, 9_000), Hue::Blue)]);
        let [range] = found[..] else {
            panic!("{found:?}");
        };
        assert_eq!((range.left, range.width), (-2.0, 1_004.0));
        let [left, right] = range.edges();
        assert!(left + 1.0 <= 0.0 && right >= 1_000.0);
    }

    #[test]
    fn the_center_has_one_line_or_the_two_sides_of_a_wide_base() {
        assert_eq!(center(view(0, 1_000)), [500.0]);
        // 101 bases of about 10 pixels, with base 50 in the middle.
        let found = center(view(0, 101));
        let [from, to] = found[..] else {
            panic!("{found:?}");
        };
        assert!(from < 500.0 && to > 500.0, "{found:?}");
        assert!((to - from - 1_000.0 / 101.0).abs() < 1e-3, "{found:?}");
    }
}
