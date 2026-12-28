//! The gray bars that show in the place of data while it loads. A lane, a list and a panel all
//! show the same bars, with the size of the data that comes.

use iced::advanced::layout::{self, Layout};
use iced::advanced::renderer::{self, Quad};
use iced::advanced::widget::{Id, Operation, Tree, Widget};
use iced::advanced::{Renderer as _, mouse as pointer};
use iced::{Border, Element, Length, Rectangle, Renderer, Size, Theme};

use genie_render::skeleton::{BAR, RADIUS, bars};

use crate::theme::tokens;

/// The ID of each area of bars.
pub const ID: &str = "skeleton";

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
        for bar in bars(bounds.width, bounds.height) {
            let quad = Quad {
                bounds: Rectangle {
                    x: bounds.x + bar.x,
                    y: bounds.y + bar.y,
                    width: bar.width,
                    height: BAR,
                },
                border: Border::default().rounded(RADIUS),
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
