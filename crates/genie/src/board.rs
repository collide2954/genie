//! The labels that somebody added to a track, over its data. The pointer moves them, and it adds a
//! new one while a tool is active. All other presses go to the track.

use std::time::{Duration, Instant};

use genie_render::labels::{Label, Lane, Part};
use iced::advanced::layout::{self, Layout};
use iced::advanced::renderer::{self, Quad};
use iced::advanced::widget::{Tree, Widget, tree};
use iced::advanced::{Clipboard, Renderer as _, Shell};
use iced::{Border, Color, Element, Event, Length, Point, Rectangle, Renderer, Size, Theme, mouse};

use crate::scene::{self, Scene};
use crate::theme::tokens;

/// The longest time between the two presses of a double click.
const DOUBLE_CLICK: Duration = Duration::from_millis(400);
/// The side of the squares at the ends of the chosen label.
const HANDLE: f32 = 6.0;

/// What the pointer does on the labels of a panel. A place is in pixels from the left edge of the
/// panel and from the top of the data.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Touch {
    /// Takes a part of the label with this ID.
    Take(u64, Part, (f32, f32)),
    /// Adds a label.
    Add((f32, f32)),
    /// Moves to a place with the label that it took or added.
    Drag((f32, f32)),
    /// Releases the label.
    Drop,
    /// Opens the label with this ID in the bar.
    Open(u64),
    /// Opens a menu beside all labels.
    Aim((f32, f32)),
    /// Presses beside all labels while one is chosen.
    Leave,
}

pub struct Board<'a, Message> {
    lane: Lane,
    labels: Vec<(u64, Label<'a>)>,
    marks: Scene<'a, Message>,
    chosen: Option<u64>,
    armed: bool,
    on_touch: Box<dyn Fn(Touch) -> Message + 'a>,
}

#[derive(Debug, Default)]
struct State {
    held: bool,
    /// The label of the last press, and the time of the press.
    pressed: Option<(u64, Instant)>,
}

impl<'a, Message> Board<'a, Message> {
    pub fn new(
        lane: Lane,
        labels: Vec<(u64, Label<'a>)>,
        on_touch: impl Fn(Touch) -> Message + 'a,
    ) -> Self {
        let marks = lane.scene(labels.iter().map(|(_, label)| *label));
        Self {
            marks: scene::view(marks, lane.height),
            lane,
            labels,
            chosen: None,
            armed: false,
            on_touch: Box::new(on_touch),
        }
    }

    /// Shows the frame and the ends of this label.
    pub fn chosen(mut self, chosen: Option<u64>) -> Self {
        self.chosen = chosen;
        self
    }

    /// A press adds a label, also on another label.
    pub fn armed(mut self, armed: bool) -> Self {
        self.armed = armed;
        self
    }

    /// The label at a place, and its part there. The chosen label comes first, so that its ends
    /// stay in reach under another label. Then the last label, which is over the others.
    fn label_at(&self, at: (f32, f32)) -> Option<(u64, Part)> {
        let chosen = self
            .labels
            .iter()
            .filter(|(id, _)| Some(*id) == self.chosen);
        chosen
            .chain(self.labels.iter().rev())
            .find_map(|(id, label)| Some((*id, self.lane.place(label)?.part(at)?)))
    }

    /// The touch of a press of the left button, and true when the pointer then holds a label.
    fn press(&self, state: &mut State, at: (f32, f32)) -> Option<(Touch, bool)> {
        if self.armed {
            return Some((Touch::Add(at), true));
        }
        let Some((id, part)) = self.label_at(at) else {
            return self.chosen.map(|_| (Touch::Leave, false));
        };
        let now = Instant::now();
        let twice = state
            .pressed
            .is_some_and(|(last, then)| last == id && now.duration_since(then) < DOUBLE_CLICK);
        if twice {
            state.pressed = None;
            Some((Touch::Open(id), false))
        } else {
            state.pressed = Some((id, now));
            Some((Touch::Take(id, part, at), true))
        }
    }

    /// Draws the frame and the ends of the chosen label.
    fn draw_chosen(&self, renderer: &mut Renderer, theme: &Theme, bounds: Rectangle) {
        let chosen = self.labels.iter().find(|(id, _)| Some(*id) == self.chosen);
        let Some((_, label)) = chosen else {
            return;
        };
        let Some(placed) = self.lane.place(label) else {
            return;
        };
        let tokens = tokens(theme);
        let mut square = |(x, y, width, height): (f32, f32, f32, f32), fill: Color, radius: f32| {
            let quad = Quad {
                bounds: Rectangle {
                    x: bounds.x + x,
                    y: bounds.y + y,
                    width,
                    height,
                },
                border: Border::default()
                    .rounded(radius)
                    .width(1)
                    .color(tokens.text),
                ..Quad::default()
            };
            renderer.fill_quad(quad, fill);
        };
        if !label.text.is_empty() {
            square(placed.chip(), Color::TRANSPARENT, 3.0);
        }
        for (x, y) in placed.ends() {
            let corner = (x - HANDLE / 2.0, y - HANDLE / 2.0);
            square((corner.0, corner.1, HANDLE, HANDLE), tokens.canvas, 1.0);
        }
    }
}

impl<'a, Message: Clone + 'a> From<Board<'a, Message>> for Element<'a, Message> {
    fn from(board: Board<'a, Message>) -> Self {
        Element::new(board)
    }
}

/// A place in the bounds of the board.
fn local(bounds: Rectangle, at: Point) -> (f32, f32) {
    (at.x - bounds.x, at.y - bounds.y)
}

impl<Message: Clone> Widget<Message, Theme, Renderer> for Board<'_, Message> {
    fn tag(&self) -> tree::Tag {
        tree::Tag::of::<State>()
    }

    fn state(&self) -> tree::State {
        tree::State::new(State::default())
    }

    fn size(&self) -> Size<Length> {
        Size::new(Length::Fill, Length::Fixed(self.lane.height))
    }

    fn layout(
        &mut self,
        _tree: &mut Tree,
        _renderer: &Renderer,
        limits: &layout::Limits,
    ) -> layout::Node {
        layout::atomic(limits, Length::Fill, self.lane.height)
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
        let Event::Mouse(event) = event else {
            return;
        };
        let bounds = layout.bounds();
        let state = tree.state.downcast_mut::<State>();
        let over = cursor.position_over(bounds).map(|at| local(bounds, at));
        let (touch, captured) = match event {
            mouse::Event::ButtonPressed(mouse::Button::Left) => {
                let Some((touch, held)) = over.and_then(|at| self.press(state, at)) else {
                    return;
                };
                state.held = held;
                (touch, touch != Touch::Leave)
            }
            mouse::Event::ButtonPressed(mouse::Button::Right) => {
                let Some(at) = over else {
                    return;
                };
                match self.label_at(at) {
                    Some((id, _)) => (Touch::Open(id), true),
                    None => (Touch::Aim(at), false),
                }
            }
            mouse::Event::CursorMoved { position } if state.held => {
                (Touch::Drag(local(bounds, *position)), true)
            }
            mouse::Event::ButtonReleased(mouse::Button::Left) if state.held => {
                state.held = false;
                (Touch::Drop, true)
            }
            _ => return,
        };
        shell.publish((self.on_touch)(touch));
        if captured {
            shell.capture_event();
        }
    }

    fn mouse_interaction(
        &self,
        tree: &Tree,
        layout: Layout<'_>,
        cursor: mouse::Cursor,
        _viewport: &Rectangle,
        _renderer: &Renderer,
    ) -> mouse::Interaction {
        let bounds = layout.bounds();
        let held = tree.state.downcast_ref::<State>().held;
        let over = cursor.position_over(bounds).map(|at| local(bounds, at));
        if self.armed && (held || over.is_some()) {
            mouse::Interaction::Crosshair
        } else if held {
            mouse::Interaction::Grabbing
        } else if over.is_some_and(|at| self.label_at(at).is_some()) {
            mouse::Interaction::Grab
        } else {
            mouse::Interaction::None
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
        let bounds = layout.bounds();
        let marks: &dyn Widget<Message, Theme, Renderer> = &self.marks;
        marks.draw(tree, renderer, theme, style, layout, cursor, viewport);
        if self.chosen.is_some()
            && let Some(shown) = scene::visible(bounds, viewport)
        {
            renderer.with_layer(shown, |renderer| self.draw_chosen(renderer, theme, bounds));
        }
    }
}

#[cfg(test)]
mod tests {
    use genie_core::{Form, Region, Viewport};
    use genie_render::labels::{Label, Lane, Part};
    use iced::widget::{column, space, stack};
    use iced::{Element, Event, Point, Settings, mouse};
    use iced_test::Simulator;

    use super::{Board, Touch};
    use crate::scene;

    #[derive(Debug, Clone, PartialEq)]
    enum Seen {
        Label(Touch),
        Track,
    }

    /// A board under 20 pixels of space and over a track. It has a text at base 100 and a bracket
    /// from 200 to 300, at one pixel for each base.
    fn board<'a>(chosen: Option<u64>, armed: bool) -> Element<'a, Seen> {
        let lane = Lane {
            viewport: Viewport::new(1_000, 400.0).show(Region::between(0, 400)),
            height: 60.0,
            size: 10.0,
            measure: crate::svg::width,
        };
        let label = |start, end, form| Label {
            span: Region::between(start, end),
            text: "here",
            hue: None,
            top: 30.0,
            form,
        };
        let labels = vec![
            (1, label(100, 101, Form::Text)),
            (2, label(200, 300, Form::Bracket)),
        ];
        let board = Board::new(lane, labels, Seen::Label)
            .chosen(chosen)
            .armed(armed);
        let track = scene::view(Vec::new(), 60.0).on_click(|_| Seen::Track);
        column![space().height(20), stack![track, board]].into()
    }

    const DOWN: mouse::Event = mouse::Event::ButtonPressed(mouse::Button::Left);
    const UP: mouse::Event = mouse::Event::ButtonReleased(mouse::Button::Left);
    const MENU: mouse::Event = mouse::Event::ButtonPressed(mouse::Button::Right);

    /// The messages of events at places of the board. Without an event, the pointer moves.
    fn run(
        (chosen, armed): (Option<u64>, bool),
        steps: &[((f32, f32), Option<mouse::Event>)],
    ) -> Vec<Seen> {
        let mut ui =
            Simulator::with_size(Settings::default(), (400.0, 100.0), board(chosen, armed));
        for ((x, y), event) in steps {
            let position = Point::new(*x, y + 20.0);
            ui.point_at(position);
            let event = event.unwrap_or(mouse::Event::CursorMoved { position });
            let _ = ui.simulate([Event::Mouse(event)]);
        }
        ui.into_messages().collect()
    }

    #[test]
    fn the_pointer_takes_a_label_and_moves_it() {
        let steps = [
            ((100.0, 30.0), Some(DOWN)),
            ((130.0, 20.0), None),
            // The pointer can leave the lane with a label.
            ((130.0, -10.0), None),
            ((130.0, -10.0), Some(UP)),
            ((10.0, 30.0), None),
        ];
        let wanted = [
            Touch::Take(1, Part::Whole, (100.0, 30.0)),
            Touch::Drag((130.0, 20.0)),
            Touch::Drag((130.0, -10.0)),
            Touch::Drop,
        ];
        assert_eq!(run((None, false), &steps), wanted.map(Seen::Label));
    }

    #[test]
    fn the_ends_of_a_bracket_move_on_their_own() {
        let take = |x: f32| run((None, false), &[((x, 31.0), Some(DOWN))]);
        let taken = |part, x| [Seen::Label(Touch::Take(2, part, (x, 31.0)))];
        assert_eq!(take(201.0), taken(Part::Start, 201.0));
        assert_eq!(take(299.0), taken(Part::End, 299.0));
        assert_eq!(take(220.0), taken(Part::Whole, 220.0));
    }

    /// A tool adds a label also where there is one already.
    #[test]
    fn a_tool_adds_a_label() {
        let steps = [
            ((100.0, 30.0), Some(DOWN)),
            ((140.0, 10.0), None),
            ((140.0, 10.0), Some(UP)),
        ];
        let wanted = [
            Touch::Add((100.0, 30.0)),
            Touch::Drag((140.0, 10.0)),
            Touch::Drop,
        ];
        assert_eq!(run((None, true), &steps), wanted.map(Seen::Label));
    }

    /// The track gets each press that is not on a label. A chosen label is then no longer chosen.
    #[test]
    fn presses_beside_the_labels_go_to_the_track() {
        let click = [((10.0, 30.0), Some(DOWN)), ((10.0, 30.0), Some(UP))];
        assert_eq!(run((None, false), &click), [Seen::Track]);
        assert_eq!(
            run((Some(1), false), &click),
            [Seen::Label(Touch::Leave), Seen::Track]
        );
        let on_label = [((100.0, 30.0), Some(DOWN)), ((100.0, 30.0), Some(UP))];
        assert!(!run((None, false), &on_label).contains(&Seen::Track));
    }

    #[test]
    fn the_right_button_opens_a_label_or_aims_at_the_track() {
        let menu = |x| run((None, false), &[((x, 30.0), Some(MENU))]);
        assert_eq!(menu(100.0), [Seen::Label(Touch::Open(1))]);
        assert_eq!(menu(10.0), [Seen::Label(Touch::Aim((10.0, 30.0)))]);
    }

    #[test]
    fn a_double_click_opens_a_label() {
        let at = (100.0, 30.0);
        let steps = [
            (at, Some(DOWN)),
            (at, Some(UP)),
            (at, Some(DOWN)),
            (at, Some(UP)),
        ];
        let wanted = [Touch::Take(1, Part::Whole, at), Touch::Drop, Touch::Open(1)];
        assert_eq!(run((None, false), &steps), wanted.map(Seen::Label));
    }
}
