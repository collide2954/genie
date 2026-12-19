//! Lines through all tracks. The grid lines stand at the large ticks of the ruler, and the center
//! lines at the middle of the view.

use genie_core::Viewport;

use crate::ruler;

/// A base of at least this many pixels has a center line at each of its sides.
const WIDE_BASE: f64 = 4.0;

/// The left edges of the lines of a panel. A line is one pixel wide.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Guides {
    /// The lines under the data.
    pub grid: Vec<f32>,
    /// The lines over the data.
    pub center: Vec<f32>,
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

    use super::{center, grid};
    use crate::ruler::{self, LABEL_SIZE};
    use crate::scene::{Paint, Primitive};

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
