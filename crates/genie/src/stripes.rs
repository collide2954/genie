//! Stripes from the top to the bottom of some content, under it or over it.

use genie_render::scene::Paint;
use iced::advanced::layout::{self, Layout};
use iced::advanced::renderer::{self, Quad};
use iced::advanced::widget::{Operation, Tree, Widget, tree};
use iced::advanced::{Clipboard, Renderer as _, Shell, overlay};
use iced::{Element, Event, Length, Rectangle, Renderer, Size, Theme, Vector, mouse};

use crate::scene;
use crate::theme::look;

/// A stripe at a place from the left edge of the content.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Stripe {
    pub x: f32,
    pub width: f32,
    pub paint: Paint,
}

/// Content with stripes. The events and the state are those of the content.
pub struct Stripes<'a, Message> {
    content: Element<'a, Message>,
    under: Vec<Stripe>,
    over: Vec<Stripe>,
}

impl<'a, Message> Stripes<'a, Message> {
    pub fn new(content: impl Into<Element<'a, Message>>) -> Self {
        Self {
            content: content.into(),
            under: Vec::new(),
            over: Vec::new(),
        }
    }

    pub fn under(mut self, stripes: Vec<Stripe>) -> Self {
        self.under = stripes;
        self
    }

    pub fn over(mut self, stripes: Vec<Stripe>) -> Self {
        self.over = stripes;
        self
    }
}

fn paint(renderer: &mut Renderer, stripes: &[Stripe], bounds: Rectangle, theme: &Theme) {
    for stripe in stripes {
        let quad = Quad {
            bounds: Rectangle {
                x: bounds.x + stripe.x,
                y: bounds.y,
                width: stripe.width,
                height: bounds.height,
            },
            ..Quad::default()
        };
        renderer.fill_quad(quad, scene::color(stripe.paint, look(theme)));
    }
}

impl<Message> Widget<Message, Theme, Renderer> for Stripes<'_, Message> {
    fn tag(&self) -> tree::Tag {
        self.content.as_widget().tag()
    }

    fn state(&self) -> tree::State {
        self.content.as_widget().state()
    }

    fn children(&self) -> Vec<Tree> {
        self.content.as_widget().children()
    }

    fn diff(&self, tree: &mut Tree) {
        self.content.as_widget().diff(tree);
    }

    fn size(&self) -> Size<Length> {
        self.content.as_widget().size()
    }

    fn size_hint(&self) -> Size<Length> {
        self.content.as_widget().size_hint()
    }

    fn layout(
        &mut self,
        tree: &mut Tree,
        renderer: &Renderer,
        limits: &layout::Limits,
    ) -> layout::Node {
        self.content.as_widget_mut().layout(tree, renderer, limits)
    }

    fn operate(
        &mut self,
        tree: &mut Tree,
        layout: Layout<'_>,
        renderer: &Renderer,
        operation: &mut dyn Operation,
    ) {
        self.content
            .as_widget_mut()
            .operate(tree, layout, renderer, operation);
    }

    fn update(
        &mut self,
        tree: &mut Tree,
        event: &Event,
        layout: Layout<'_>,
        cursor: mouse::Cursor,
        renderer: &Renderer,
        clipboard: &mut dyn Clipboard,
        shell: &mut Shell<'_, Message>,
        viewport: &Rectangle,
    ) {
        self.content.as_widget_mut().update(
            tree, event, layout, cursor, renderer, clipboard, shell, viewport,
        );
    }

    fn mouse_interaction(
        &self,
        tree: &Tree,
        layout: Layout<'_>,
        cursor: mouse::Cursor,
        viewport: &Rectangle,
        renderer: &Renderer,
    ) -> mouse::Interaction {
        self.content
            .as_widget()
            .mouse_interaction(tree, layout, cursor, viewport, renderer)
    }

    fn draw(
        &self,
        tree: &Tree,
        renderer: &mut Renderer,
        theme: &Theme,
        style: &renderer::Style,
        layout: Layout<'_>,
        cursor: mouse::Cursor,
        viewport: &Rectangle,
    ) {
        let bounds = layout.bounds();
        let shown = bounds.intersection(viewport);
        if shown.is_some() {
            paint(renderer, &self.under, bounds, theme);
        }
        self.content
            .as_widget()
            .draw(tree, renderer, theme, style, layout, cursor, viewport);
        if let Some(shown) = shown.filter(|_| !self.over.is_empty()) {
            renderer.with_layer(shown, |renderer| {
                paint(renderer, &self.over, bounds, theme);
            });
        }
    }

    fn overlay<'b>(
        &'b mut self,
        tree: &'b mut Tree,
        layout: Layout<'b>,
        renderer: &Renderer,
        viewport: &Rectangle,
        translation: Vector,
    ) -> Option<overlay::Element<'b, Message, Theme, Renderer>> {
        self.content
            .as_widget_mut()
            .overlay(tree, layout, renderer, viewport, translation)
    }
}

impl<'a, Message: 'a> From<Stripes<'a, Message>> for Element<'a, Message> {
    fn from(stripes: Stripes<'a, Message>) -> Self {
        Element::new(stripes)
    }
}
