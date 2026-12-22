//! A button that the keyboard can push. It has the look and the methods of the button of iced, and
//! Tab gives it the focus.

use iced::advanced::layout::{self, Layout};
use iced::advanced::widget::{Operation, Tree, Widget, tree};
use iced::advanced::{Clipboard, Shell, overlay, renderer};
use iced::widget::button::{Status, Style};
use iced::{Element, Event, Length, Padding, Rectangle, Renderer, Size, Theme, Vector, mouse};

use crate::focus::Focus;

pub struct Button<'a, Message> {
    button: iced::widget::Button<'a, Message>,
    message: Option<Message>,
}

/// A button with some content. It is off until it gets a message.
pub fn button<'a, Message>(content: impl Into<Element<'a, Message>>) -> Button<'a, Message> {
    Button {
        button: iced::widget::button(content),
        message: None,
    }
}

impl<'a, Message: Clone> Button<'a, Message> {
    fn with(
        mut self,
        change: impl FnOnce(iced::widget::Button<'a, Message>) -> iced::widget::Button<'a, Message>,
    ) -> Self {
        self.button = change(self.button);
        self
    }

    pub fn width(self, width: impl Into<Length>) -> Self {
        self.with(|button| button.width(width))
    }

    pub fn height(self, height: impl Into<Length>) -> Self {
        self.with(|button| button.height(height))
    }

    pub fn padding(self, padding: impl Into<Padding>) -> Self {
        self.with(|button| button.padding(padding))
    }

    pub fn clip(self, clip: bool) -> Self {
        self.with(|button| button.clip(clip))
    }

    pub fn style(self, style: impl Fn(&Theme, Status) -> Style + 'a) -> Self {
        self.with(|button| button.style(style))
    }

    pub fn on_press(self, message: Message) -> Self {
        self.on_press_maybe(Some(message))
    }

    /// The message of a push. Without one, the button is off.
    pub fn on_press_maybe(mut self, message: Option<Message>) -> Self {
        self.message.clone_from(&message);
        self.with(|button| button.on_press_maybe(message))
    }
}

/// The button of iced with the focus around it.
struct Reachable<'a, Message> {
    button: Element<'a, Message>,
    message: Option<Message>,
}

impl<Message: Clone> Widget<Message, Theme, Renderer> for Reachable<'_, Message> {
    fn tag(&self) -> tree::Tag {
        tree::Tag::of::<Focus>()
    }

    fn state(&self) -> tree::State {
        tree::State::new(Focus::default())
    }

    fn children(&self) -> Vec<Tree> {
        vec![Tree::new(&self.button)]
    }

    fn diff(&self, tree: &mut Tree) {
        tree.diff_children(std::slice::from_ref(&self.button));
    }

    fn size(&self) -> Size<Length> {
        self.button.as_widget().size()
    }

    fn layout(
        &mut self,
        tree: &mut Tree,
        renderer: &Renderer,
        limits: &layout::Limits,
    ) -> layout::Node {
        let button = self.button.as_widget_mut();
        button.layout(&mut tree.children[0], renderer, limits)
    }

    fn operate(
        &mut self,
        tree: &mut Tree,
        layout: Layout<'_>,
        renderer: &Renderer,
        operation: &mut dyn Operation,
    ) {
        if self.message.is_some() {
            let focus = tree.state.downcast_mut::<Focus>();
            operation.focusable(None, layout.bounds(), focus);
        }
        let button = self.button.as_widget_mut();
        button.operate(&mut tree.children[0], layout, renderer, operation);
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
        let focus = tree.state.downcast_mut::<Focus>();
        if focus.is_pushed(event, shell)
            && let Some(message) = &self.message
        {
            shell.publish(message.clone());
            shell.capture_event();
            return;
        }
        self.button.as_widget_mut().update(
            &mut tree.children[0],
            event,
            layout,
            cursor,
            renderer,
            clipboard,
            shell,
            viewport,
        );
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
        self.button.as_widget().draw(
            &tree.children[0],
            renderer,
            theme,
            style,
            layout,
            cursor,
            viewport,
        );
        if self.message.is_some() {
            let focus = tree.state.downcast_ref::<Focus>();
            focus.draw(renderer, theme, layout.bounds());
        }
    }

    fn mouse_interaction(
        &self,
        tree: &Tree,
        layout: Layout<'_>,
        cursor: mouse::Cursor,
        viewport: &Rectangle,
        renderer: &Renderer,
    ) -> mouse::Interaction {
        self.button.as_widget().mouse_interaction(
            &tree.children[0],
            layout,
            cursor,
            viewport,
            renderer,
        )
    }

    fn overlay<'b>(
        &'b mut self,
        tree: &'b mut Tree,
        layout: Layout<'b>,
        renderer: &Renderer,
        viewport: &Rectangle,
        translation: Vector,
    ) -> Option<overlay::Element<'b, Message, Theme, Renderer>> {
        self.button.as_widget_mut().overlay(
            &mut tree.children[0],
            layout,
            renderer,
            viewport,
            translation,
        )
    }
}

impl<'a, Message: Clone + 'a> From<Button<'a, Message>> for Element<'a, Message> {
    fn from(Button { button, message }: Button<'a, Message>) -> Self {
        Element::new(Reachable {
            button: button.into(),
            message,
        })
    }
}
