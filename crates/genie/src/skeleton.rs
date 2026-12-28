//! The gray bars that show in the place of data while it loads. A lane, a list and a panel all
//! show the same bars, with the size of the data that comes.

use iced::advanced::layout::{self, Layout};
use iced::advanced::renderer::{self, Quad};
use iced::advanced::widget::{Id, Operation, Tree, Widget};
use iced::advanced::{Renderer as _, mouse as pointer};
use iced::{Border, Element, Length, Rectangle, Renderer, Size, Theme};

use crate::theme::tokens;

/// The height of a row of bars, which is the height of an expanded row of features.
pub const ROW: f32 = 20.0;
/// The ID of each area of bars.
pub const ID: &str = "skeleton";
const BAR: f32 = 8.0;
const INSET: f32 = 8.0;
const GAP: f32 = 24.0;
/// The shortest bar. A row ends where a bar has less room.
const SHORTEST: f32 = 24.0;
const WIDTHS: [f32; 5] = [220.0, 96.0, 150.0, 300.0, 120.0];

/// The bars of an area. The area always has one row or more, and no bar goes over its right edge.
pub fn bars(size: Size) -> Vec<Rectangle> {
    let rows = ((size.height / ROW) as usize).max(1);
    let top = ((size.height.min(ROW) - BAR) / 2.0).max(0.0);
    let right = size.width - INSET;
    let mut bars = Vec::new();
    for row in 0..rows {
        let mut x = INSET;
        for width in WIDTHS.iter().cycle().skip(2 * row) {
            if x + SHORTEST > right {
                break;
            }
            bars.push(Rectangle {
                x,
                y: top + row as f32 * ROW,
                width: width.min(right - x),
                height: BAR,
            });
            x += width + GAP;
        }
    }
    bars
}

pub struct Skeleton {
    height: Length,
}

pub fn view(height: impl Into<Length>) -> Skeleton {
    Skeleton {
        height: height.into(),
    }
}

impl<Message> Widget<Message, Theme, Renderer> for Skeleton {
    fn size(&self) -> Size<Length> {
        Size::new(Length::Fill, self.height)
    }

    fn layout(
        &mut self,
        _tree: &mut Tree,
        _renderer: &Renderer,
        limits: &layout::Limits,
    ) -> layout::Node {
        layout::atomic(limits, Length::Fill, self.height)
    }

    fn operate(
        &mut self,
        _tree: &mut Tree,
        layout: Layout<'_>,
        _renderer: &Renderer,
        operation: &mut dyn Operation,
    ) {
        operation.container(Some(&Id::new(ID)), layout.bounds());
    }

    fn draw(
        &self,
        _tree: &Tree,
        renderer: &mut Renderer,
        theme: &Theme,
        _style: &renderer::Style,
        layout: Layout<'_>,
        _cursor: pointer::Cursor,
        _viewport: &Rectangle,
    ) {
        let bounds = layout.bounds();
        let color = tokens(theme).line;
        for bar in bars(bounds.size()) {
            let quad = Quad {
                bounds: bar + iced::Vector::new(bounds.x, bounds.y),
                border: Border::default().rounded(2),
                ..Quad::default()
            };
            renderer.fill_quad(quad, color);
        }
    }
}

impl<Message> From<Skeleton> for Element<'_, Message> {
    fn from(skeleton: Skeleton) -> Self {
        Element::new(skeleton)
    }
}

#[cfg(test)]
mod tests {
    use iced::Size;

    use super::{INSET, ROW, SHORTEST, bars};

    #[test]
    fn the_bars_fill_the_rows_of_an_area_and_stay_in_it() {
        for (width, height, rows) in [(1_000.0, 60.0, 3), (370.0, 48.0, 2), (90.0, 16.0, 1)] {
            let bars = bars(Size::new(width, height));
            let mut tops: Vec<f32> = bars.iter().map(|bar| bar.y).collect();
            tops.dedup();
            assert_eq!(tops.len(), rows, "{width} x {height}");
            for bar in &bars {
                assert!(
                    bar.x >= INSET && bar.x + bar.width <= width - INSET,
                    "{bar:?}"
                );
                assert!(bar.width >= SHORTEST, "{bar:?}");
                assert!(bar.y >= 0.0 && bar.y + bar.height <= height, "{bar:?}");
            }
        }
    }

    #[test]
    fn the_first_rows_do_not_change_with_the_height() {
        let (low, high) = (Size::new(500.0, ROW), Size::new(500.0, 5.0 * ROW));
        let low = bars(low);
        assert_eq!(bars(high)[..low.len()], low);
    }
}
