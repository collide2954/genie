//! The gray bars that show in the place of data while it loads. The app and the web viewer show
//! the same bars.

/// The height of a row of bars, which is the height of an expanded row of features.
pub const ROW: f32 = 20.0;
/// The height of a bar.
pub const BAR: f32 = 8.0;
/// The space between a side of the area and its bars.
pub const INSET: f32 = 8.0;
/// The space between two bars of a row.
pub const GAP: f32 = 24.0;
/// The shortest bar. A row ends where a bar has less room.
pub const SHORTEST: f32 = 24.0;
/// The widths of the bars. Each row starts two widths after the row over it.
pub const WIDTHS: [f32; 5] = [220.0, 96.0, 150.0, 300.0, 120.0];
/// The radius of the corners of a bar.
pub const RADIUS: f32 = 2.0;

/// A bar, with its place in the area.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bar {
    pub x: f32,
    pub y: f32,
    pub width: f32,
}

/// The bars of an area. The area always has one row or more, and no bar goes over its right edge.
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
pub fn bars(width: f32, height: f32) -> Vec<Bar> {
    let rows = ((height / ROW) as usize).max(1);
    let top = ((height.min(ROW) - BAR) / 2.0).max(0.0);
    let right = width - INSET;
    let mut bars = Vec::new();
    for row in 0..rows {
        let mut x = INSET;
        for width in WIDTHS.iter().cycle().skip(2 * row) {
            if x + SHORTEST > right {
                break;
            }
            bars.push(Bar {
                x,
                y: top + row as f32 * ROW,
                width: width.min(right - x),
            });
            x += width + GAP;
        }
    }
    bars
}

#[cfg(test)]
mod tests {
    use super::{BAR, INSET, SHORTEST, bars};

    #[test]
    fn the_bars_fill_the_rows_of_an_area_and_stay_in_it() {
        for (width, height, rows) in [(1_000.0, 60.0, 3), (370.0, 48.0, 2), (90.0, 16.0, 1)] {
            let bars = bars(width, height);
            let mut tops: Vec<f32> = bars.iter().map(|bar| bar.y).collect();
            tops.dedup();
            assert_eq!(tops.len(), rows, "{width} x {height}");
            for bar in &bars {
                assert!(
                    bar.x >= INSET && bar.x + bar.width <= width - INSET,
                    "{bar:?}"
                );
                assert!(bar.width >= SHORTEST, "{bar:?}");
                assert!(bar.y >= 0.0 && bar.y + BAR <= height, "{bar:?}");
            }
        }
    }
}
