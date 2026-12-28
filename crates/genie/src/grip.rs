use std::time::{Duration, Instant};

use iced::advanced::layout::{self, Layout};
use iced::advanced::renderer::{self, Quad};
use iced::advanced::widget::{self, Tree, Widget, tree};
use iced::advanced::{Clipboard, Renderer as _, Shell};
use iced::{Border, Element, Event, Length, Rectangle, Renderer, Size, Theme, mouse};

use genie_render::menu;

use crate::theme::tokens;

const DOUBLE_CLICK: Duration = Duration::from_millis(400);
/// A press that moves fewer pixels than this is a click.
const CLICK: f32 = 3.0;

pub struct Grip<'a, Message> {
    content: Element<'a, Message>,
    on_drag: Box<dyn Fn(f32) -> Message + 'a>,
    on_release: Message,
    on_double_click: Option<Message>,
    on_click: Option<Message>,
    interaction: mouse::Interaction,
}

#[derive(Debug, Default)]
struct State {
    origin: Option<f32>,
    moved: bool,
    pressed: Option<Instant>,
    hovered: bool,
}

impl<'a, Message> Grip<'a, Message> {
    pub fn new(
        content: impl Into<Element<'a, Message>>,
        on_drag: impl Fn(f32) -> Message + 'a,
        on_release: Message,
    ) -> Self {
        Self {
            content: content.into(),
            on_drag: Box::new(on_drag),
            on_release,
            on_double_click: None,
            on_click: None,
            interaction: mouse::Interaction::Grab,
        }
    }

    pub fn on_double_click(mut self, message: Message) -> Self {
        self.on_double_click = Some(message);
        self
    }

    /// Makes the content a row that a click chooses. The row has the background of a button while
    /// the pointer is on it.
    pub fn on_click(mut self, message: Message) -> Self {
        self.on_click = Some(message);
        self.interaction = mouse::Interaction::Pointer;
        self
    }

    pub fn interaction(mut self, interaction: mouse::Interaction) -> Self {
        self.interaction = interaction;
        self
    }
}

impl<Message: Clone> Widget<Message, Theme, Renderer> for Grip<'_, Message> {
    fn tag(&self) -> tree::Tag {
        tree::Tag::of::<State>()
    }

    fn state(&self) -> tree::State {
        tree::State::new(State::default())
    }

    fn children(&self) -> Vec<Tree> {
        vec![Tree::new(&self.content)]
    }

    fn diff(&self, tree: &mut Tree) {
        tree.diff_children(std::slice::from_ref(&self.content));
    }

    fn size(&self) -> Size<Length> {
        self.content.as_widget().size()
    }

    fn layout(
        &mut self,
        tree: &mut Tree,
        renderer: &Renderer,
        limits: &layout::Limits,
    ) -> layout::Node {
        self.content
            .as_widget_mut()
            .layout(&mut tree.children[0], renderer, limits)
    }

    fn operate(
        &mut self,
        tree: &mut Tree,
        layout: Layout<'_>,
        renderer: &Renderer,
        operation: &mut dyn widget::Operation,
    ) {
        self.content
            .as_widget_mut()
            .operate(&mut tree.children[0], layout, renderer, operation);
    }

    fn update(
        &mut self,
        tree: &mut Tree,
        event: &Event,
        layout: Layout<'_>,
        cursor: mouse::Cursor,
        _renderer: &Renderer,
        _clipboard: &mut dyn Clipboard,
        shell: &mut Shell<'_, Message>,
        _viewport: &Rectangle,
    ) {
        let state = tree.state.downcast_mut::<State>();
        let Event::Mouse(event) = event else {
            return;
        };
        match event {
            mouse::Event::ButtonPressed(mouse::Button::Left) => {
                let Some(position) = cursor.position_over(layout.bounds()) else {
                    return;
                };
                let now = Instant::now();
                let twice = state
                    .pressed
                    .is_some_and(|pressed| now.duration_since(pressed) < DOUBLE_CLICK);
                if let (true, Some(message)) = (twice, &self.on_double_click) {
                    shell.publish(message.clone());
                    state.pressed = None;
                } else {
                    state.pressed = Some(now);
                    state.origin = Some(position.y);
                    state.moved = false;
                }
                shell.capture_event();
            }
            mouse::Event::CursorMoved { .. } => {
                let hovered = cursor.is_over(layout.bounds());
                if self.on_click.is_some() && hovered != state.hovered {
                    state.hovered = hovered;
                    shell.request_redraw();
                }
                if let (Some(origin), Some(position)) = (state.origin, cursor.position()) {
                    state.moved |= (position.y - origin).abs() >= CLICK;
                    if !state.moved {
                        return;
                    }
                    shell.publish((self.on_drag)(position.y - origin));
                    shell.capture_event();
                }
            }
            mouse::Event::ButtonReleased(mouse::Button::Left) if state.origin.take().is_some() => {
                if state.moved {
                    shell.publish(self.on_release.clone());
                } else if let Some(message) = &self.on_click
                    && cursor.is_over(layout.bounds())
                {
                    shell.publish(message.clone());
                }
                shell.capture_event();
            }
            _ => {}
        }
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
        if self.on_click.is_some() && cursor.is_over(layout.bounds()) {
            let quad = Quad {
                bounds: layout.bounds(),
                border: Border::default().rounded(menu::ITEM_RADIUS),
                ..Quad::default()
            };
            renderer.fill_quad(quad, tokens(theme).line);
        }
        self.content.as_widget().draw(
            &tree.children[0],
            renderer,
            theme,
            style,
            layout,
            cursor,
            viewport,
        );
    }

    fn mouse_interaction(
        &self,
        tree: &Tree,
        layout: Layout<'_>,
        cursor: mouse::Cursor,
        _viewport: &Rectangle,
        _renderer: &Renderer,
    ) -> mouse::Interaction {
        let state = tree.state.downcast_ref::<State>();
        if state.origin.is_some() || cursor.is_over(layout.bounds()) {
            self.interaction
        } else {
            mouse::Interaction::None
        }
    }
}

impl<'a, Message: Clone + 'a> From<Grip<'a, Message>> for Element<'a, Message> {
    fn from(grip: Grip<'a, Message>) -> Self {
        Element::new(grip)
    }
}

#[cfg(test)]
mod tests {
    use iced::widget::{column, space};
    use iced::{Element, Event, Length, Point, Settings, mouse};
    use iced_test::Simulator;

    use super::Grip;

    #[derive(Debug, Clone, PartialEq)]
    enum Moved {
        By(f32),
        Released,
        Reset,
        Chosen,
    }

    fn grip<'a>() -> Grip<'a, Moved> {
        Grip::new(
            space().width(Length::Fill).height(10),
            Moved::By,
            Moved::Released,
        )
    }

    fn button(pressed: bool) -> Event {
        let button = mouse::Button::Left;
        Event::Mouse(if pressed {
            mouse::Event::ButtonPressed(button)
        } else {
            mouse::Event::ButtonReleased(button)
        })
    }

    fn run(steps: &[(Point, Option<bool>)]) -> Vec<Moved> {
        run_in(grip().on_double_click(Moved::Reset), steps)
    }

    fn run_in(grip: Grip<'_, Moved>, steps: &[(Point, Option<bool>)]) -> Vec<Moved> {
        let view: Element<'_, Moved> = column![space().height(20), grip].into();
        let mut ui = Simulator::with_size(Settings::default(), (200.0, 100.0), view);
        for (at, press) in steps {
            ui.point_at(*at);
            let event = match press {
                Some(pressed) => button(*pressed),
                None => Event::Mouse(mouse::Event::CursorMoved { position: *at }),
            };
            let _ = ui.simulate([event]);
        }
        ui.into_messages().collect()
    }

    #[test]
    fn drags_report_the_distance_from_the_press() {
        let messages = run(&[
            (Point::new(50.0, 25.0), Some(true)),
            (Point::new(50.0, 60.0), None),
            (Point::new(80.0, 15.0), None),
            (Point::new(80.0, 15.0), Some(false)),
        ]);
        assert_eq!(
            messages,
            [Moved::By(35.0), Moved::By(-10.0), Moved::Released]
        );
    }

    #[test]
    fn presses_elsewhere_and_plain_clicks_do_nothing() {
        let elsewhere = run(&[
            (Point::new(50.0, 5.0), Some(true)),
            (Point::new(50.0, 60.0), None),
            (Point::new(50.0, 60.0), Some(false)),
        ]);
        assert_eq!(elsewhere, []);
        let click = run(&[
            (Point::new(50.0, 25.0), Some(true)),
            (Point::new(50.0, 25.0), Some(false)),
        ]);
        assert_eq!(click, []);
    }

    /// A hand moves the pointer a little during a click. A longer move is a drag.
    #[test]
    fn clicks_choose_a_row_and_drags_move_it() {
        let steps = |far: f32| {
            [
                (Point::new(190.0, 22.0), Some(true)),
                (Point::new(190.0, 22.0 + far), None),
                (Point::new(190.0, 22.0 + far), Some(false)),
            ]
        };
        let row = || grip().on_click(Moved::Chosen);
        assert_eq!(run_in(row(), &steps(2.0)), [Moved::Chosen]);
        assert_eq!(
            run_in(row(), &steps(5.0)),
            [Moved::By(5.0), Moved::Released]
        );
    }

    #[test]
    fn double_clicks_reset() {
        let at = Point::new(50.0, 25.0);
        let messages = run(&[
            (at, Some(true)),
            (at, Some(false)),
            (at, Some(true)),
            (at, Some(false)),
        ]);
        assert_eq!(messages, [Moved::Reset]);
    }
}
