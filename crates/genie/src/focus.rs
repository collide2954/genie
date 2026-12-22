//! The keyboard focus of the window. Tab goes from one button or text field to the next one, and
//! Shift+Tab goes back. While a menu or a dialog is open, the focus stays in it.

use iced::advanced::widget::operation::{
    self, Focusable, Operation, Outcome, Scrollable, scrollable,
};
use iced::advanced::widget::{Id, operate};
use iced::advanced::{Renderer as _, Shell, renderer};
use iced::keyboard::{self, Key, key::Named};
use iced::widget::{container, space};
use iced::{Border, Color, Element, Event, Rectangle, Renderer, Task, Theme, Vector, mouse, touch};

use crate::theme::tokens;

/// The name of the marker under an open menu or dialog. The parts after it are the menu.
const MENU: &str = "menu-focus";
/// The width and the corners of the line around the part with the focus.
const LINE: f32 = 1.0;
const CORNER: f32 = 4.0;

/// The marker that goes in front of an open menu or dialog, so that the focus stays in the menu.
pub fn marker<'a, Message: 'a>() -> Element<'a, Message> {
    container(space()).id(MENU).into()
}

/// Goes to the next part that can have the focus, or to the one before. The first part comes after
/// the last one. A list scrolls to show the part.
pub fn step<Message: Send + 'static>(forward: bool) -> Task<Message> {
    if forward {
        operate(operation::then(Look::default(), |found| {
            Step::to(&found, true)
        }))
    } else {
        operate(operation::then(Look::default(), |found| {
            Step::to(&found, false)
        }))
    }
}

/// A list that scrolls, with the bounds of its window and the way that it is scrolled.
#[derive(Debug, Clone, Copy)]
struct Area {
    bounds: Rectangle,
    shift: Vector,
}

/// What a look at the window found.
#[derive(Debug, Clone, Default)]
struct Found {
    /// The place of the first part of the menu, or 0 without a menu.
    first: usize,
    /// The bounds of each part that can have the focus, and the list around it.
    parts: Vec<(Rectangle, Option<usize>)>,
    areas: Vec<Area>,
    focused: Option<usize>,
}

#[derive(Default)]
struct Look {
    found: Found,
    /// The list whose content comes next.
    next: Option<usize>,
    /// The lists around the current part.
    around: Vec<usize>,
}

impl Operation<Found> for Look {
    fn traverse(&mut self, operate: &mut dyn FnMut(&mut dyn Operation<Found>)) {
        let list = self.next.take();
        self.around.extend(list);
        operate(self);
        if list.is_some() {
            self.around.pop();
        }
    }

    fn container(&mut self, id: Option<&Id>, _bounds: Rectangle) {
        if id == Some(&Id::new(MENU)) {
            self.found.first = self.found.parts.len();
            self.found.focused = None;
        }
    }

    fn scrollable(
        &mut self,
        _id: Option<&Id>,
        bounds: Rectangle,
        _content: Rectangle,
        shift: Vector,
        _state: &mut dyn Scrollable,
    ) {
        self.next = Some(self.found.areas.len());
        self.found.areas.push(Area { bounds, shift });
    }

    fn focusable(&mut self, _id: Option<&Id>, bounds: Rectangle, state: &mut dyn Focusable) {
        if state.is_focused() {
            self.found.focused = Some(self.found.parts.len());
        }
        let around = self.around.last().copied();
        self.found.parts.push((bounds, around));
    }

    fn finish(&self) -> Outcome<Found> {
        Outcome::Some(self.found.clone())
    }
}

/// Gives the focus to one part, and takes it from the other parts of the menu.
struct Step {
    first: usize,
    target: Option<usize>,
    /// The list to scroll, and the new top of its window.
    scroll: Option<(usize, f32)>,
    part: usize,
    area: usize,
}

impl Step {
    fn to(found: &Found, forward: bool) -> Self {
        let (first, end) = (found.first, found.parts.len());
        let target = (first < end).then(|| match (found.focused, forward) {
            (Some(at), true) if at + 1 < end => at + 1,
            (Some(at), false) if at > first => at - 1,
            (_, true) => first,
            (_, false) => end - 1,
        });
        let scroll = target.and_then(|target| {
            let (bounds, area) = found.parts[target];
            let Area {
                bounds: window,
                shift,
            } = found.areas[area?];
            let (top, height) = (bounds.y - window.y, window.height);
            let bottom = top + bounds.height;
            if top < shift.y {
                Some((area?, top))
            } else if bottom > shift.y + height {
                Some((area?, bottom - height))
            } else {
                None
            }
        });
        Self {
            first,
            target,
            scroll,
            part: 0,
            area: 0,
        }
    }
}

impl<T> Operation<T> for Step {
    fn traverse(&mut self, operate: &mut dyn FnMut(&mut dyn Operation<T>)) {
        operate(self);
    }

    fn scrollable(
        &mut self,
        _id: Option<&Id>,
        _bounds: Rectangle,
        _content: Rectangle,
        _shift: Vector,
        state: &mut dyn Scrollable,
    ) {
        if let Some((area, top)) = self.scroll
            && area == self.area
        {
            state.scroll_to(scrollable::AbsoluteOffset {
                x: None,
                y: Some(top),
            });
        }
        self.area += 1;
    }

    fn focusable(&mut self, _id: Option<&Id>, _bounds: Rectangle, state: &mut dyn Focusable) {
        if self.target == Some(self.part) {
            state.focus();
        } else if self.part >= self.first {
            state.unfocus();
        }
        self.part += 1;
    }
}

/// The focus of a part of the window that a key pushes, such as a button.
#[derive(Debug, Default)]
pub struct Focus {
    on: bool,
}

impl Focusable for Focus {
    fn is_focused(&self) -> bool {
        self.on
    }

    fn focus(&mut self) {
        self.on = true;
    }

    fn unfocus(&mut self) {
        self.on = false;
    }
}

impl Focus {
    /// True when an event pushes the part with the focus, which is Enter or the space bar. A press
    /// of the pointer takes the focus away.
    pub fn is_pushed<Message>(&mut self, event: &Event, shell: &mut Shell<'_, Message>) -> bool {
        if !self.on {
            return false;
        }
        match event {
            Event::Mouse(mouse::Event::ButtonPressed(_))
            | Event::Touch(touch::Event::FingerPressed { .. }) => {
                self.on = false;
                shell.request_redraw();
                false
            }
            Event::Keyboard(keyboard::Event::KeyPressed {
                key,
                modifiers,
                repeat: false,
                ..
            }) if modifiers.is_empty() => {
                let space = matches!(key, Key::Character(text) if text == " ");
                space || matches!(key, Key::Named(Named::Enter | Named::Space))
            }
            _ => false,
        }
    }

    /// Draws the line around the part with the focus.
    pub fn draw(&self, renderer: &mut Renderer, theme: &Theme, bounds: Rectangle) {
        if self.on {
            let quad = renderer::Quad {
                bounds,
                border: Border::default()
                    .rounded(CORNER)
                    .width(LINE)
                    .color(tokens(theme).text),
                ..renderer::Quad::default()
            };
            renderer.fill_quad(quad, Color::TRANSPARENT);
        }
    }
}

/// A window without a program around it, for the tests of the keys. It keeps the focus between two
/// views, as the program does.
#[cfg(test)]
pub mod stage {
    use iced::advanced::renderer::Headless;
    use iced::advanced::widget::operation::{self, Operation, Outcome};
    use iced::futures::executor::block_on;
    use iced::keyboard::{self, Key, key};
    use iced::{Element, Event, Pixels, Point, Renderer, Size, mouse};
    use iced_test::core::clipboard;
    use iced_test::runtime::UserInterface;
    use iced_test::runtime::user_interface::Cache;

    use super::{Look, Step};

    /// A thing that somebody does in the window.
    #[derive(Debug, Clone, Copy)]
    pub enum Act {
        /// Goes to the next part, or to the one before.
        Step(bool),
        Enter,
        Click(f32, f32),
    }

    pub struct Stage {
        size: Size,
        renderer: Renderer,
        cache: Cache,
    }

    impl Stage {
        pub fn new(size: Size) -> Self {
            let renderer =
                <Renderer as Headless>::new(crate::font::UI, Pixels(16.0), Some("tiny-skia"));
            Self {
                size,
                renderer: block_on(renderer).unwrap(),
                cache: Cache::default(),
            }
        }

        /// Does some things in a view of the window, and gives the messages.
        pub fn run<Message>(&mut self, view: Element<'_, Message>, acts: &[Act]) -> Vec<Message> {
            let cache = std::mem::take(&mut self.cache);
            let mut window = UserInterface::build(view, self.size, cache, &mut self.renderer);
            let mut messages = Vec::new();
            for act in acts {
                let (events, cursor) = match *act {
                    Act::Step(forward) => {
                        step(&mut window, &self.renderer, forward);
                        continue;
                    }
                    Act::Enter => (vec![enter()], mouse::Cursor::Unavailable),
                    Act::Click(x, y) => {
                        let events = iced_test::simulator::click().collect();
                        (events, mouse::Cursor::Available(Point::new(x, y)))
                    }
                };
                let _ = window.update(
                    &events,
                    cursor,
                    &mut self.renderer,
                    &mut clipboard::Null,
                    &mut messages,
                );
            }
            self.cache = window.into_cache();
            messages
        }
    }

    fn step<Message>(
        window: &mut UserInterface<'_, Message, iced::Theme, Renderer>,
        renderer: &Renderer,
        forward: bool,
    ) {
        let next = if forward {
            |found| Step::to(&found, true)
        } else {
            |found| Step::to(&found, false)
        };
        let mut look: Box<dyn Operation<()>> = Box::new(operation::then(Look::default(), next));
        loop {
            window.operate(renderer, look.as_mut());
            match look.finish() {
                Outcome::Chain(chained) => look = chained,
                _ => break,
            }
        }
    }

    fn enter() -> Event {
        Event::Keyboard(keyboard::Event::KeyPressed {
            key: Key::Named(key::Named::Enter),
            modified_key: Key::Named(key::Named::Enter),
            physical_key: key::Physical::Code(key::Code::Enter),
            location: keyboard::Location::Standard,
            modifiers: keyboard::Modifiers::empty(),
            text: None,
            repeat: false,
        })
    }
}

#[cfg(test)]
mod tests {
    use iced::widget::{column, scrollable, space, stack, text_input};
    use iced::{Element, Size};

    use super::marker;
    use super::stage::{Act, Stage};
    use crate::button::button;
    use crate::context::Context;

    const NEXT: Act = Act::Step(true);
    const BACK: Act = Act::Step(false);

    fn numbered<'a>(numbers: std::ops::Range<u8>) -> Element<'a, u8> {
        let buttons = numbers.map(|number| button("Go").height(30).on_press(number).into());
        column(buttons).into()
    }

    fn run<'a>(view: impl Into<Element<'a, u8>>, acts: &[Act]) -> Vec<u8> {
        Stage::new(Size::new(200.0, 90.0)).run(view.into(), acts)
    }

    /// The messages of a window after some steps of the focus, each with a push of Enter.
    fn pushed<'a>(view: impl Into<Element<'a, u8>>, steps: &[Act]) -> Vec<u8> {
        let acts: Vec<Act> = steps.iter().flat_map(|step| [*step, Act::Enter]).collect();
        run(view, &acts)
    }

    #[test]
    fn the_focus_goes_around_the_buttons() {
        assert_eq!(pushed(numbered(0..3), &[NEXT; 4]), [0, 1, 2, 0]);
        assert_eq!(pushed(numbered(0..3), &[BACK; 4]), [2, 1, 0, 2]);
        assert_eq!(pushed(numbered(0..3), &[NEXT, NEXT, BACK]), [0, 1, 0]);
        assert_eq!(pushed(space(), &[NEXT]), [0_u8; 0]);
    }

    /// A button without a message has no focus, and Enter does nothing before the first step.
    #[test]
    fn the_focus_passes_buttons_that_are_off() {
        let off = button("Off").on_press_maybe(None);
        assert_eq!(pushed(column![off, numbered(4..6)], &[NEXT, NEXT]), [4, 5]);
        assert_eq!(run(numbered(0..2), &[Act::Enter]), [0_u8; 0]);
    }

    #[test]
    fn the_focus_stays_in_an_open_menu() {
        let window = || stack![numbered(0..2), marker(), numbered(7..9)];
        assert_eq!(pushed(window(), &[NEXT; 3]), [7, 8, 7]);
        assert_eq!(pushed(window(), &[BACK; 3]), [8, 7, 8]);
    }

    /// The button that opened a menu has the focus again when the menu closes.
    #[test]
    fn the_focus_goes_back_after_a_menu() {
        let mut stage = Stage::new(Size::new(200.0, 90.0));
        let closed = || stack![numbered(0..3)].into();
        assert_eq!(stage.run(closed(), &[NEXT, NEXT, Act::Enter]), [1]);
        let open = stack![numbered(0..3), marker(), numbered(7..9)];
        assert_eq!(stage.run(open.into(), &[NEXT, Act::Enter]), [7]);
        assert_eq!(stage.run(closed(), &[Act::Enter]), [1]);
    }

    /// A field has the focus of iced, so Tab goes through the fields and the buttons in one order.
    /// The keys open the menu of a row too.
    #[test]
    fn fields_and_rows_are_in_the_same_order() {
        let field = text_input("Name", "").on_submit(9);
        let row = Context::new(space().width(50).height(20), |at| {
            assert_eq!(
                (at.x, at.y > 60.0),
                (0.0, true),
                "the menu goes under the row"
            );
            5
        });
        let window = column![numbered(0..1), field, row.reachable()];
        assert_eq!(pushed(window, &[NEXT; 3]), [0, 9, 5]);
    }

    #[test]
    fn a_press_of_the_pointer_takes_the_focus_away() {
        let acts = [NEXT, Act::Click(150.0, 80.0), Act::Enter];
        assert_eq!(run(numbered(0..2), &acts), [0_u8; 0]);
    }

    /// A list of 10 buttons shows 3 of them. The list scrolls to the button with the focus, so a
    /// click at its place pushes the same button.
    #[test]
    fn a_list_scrolls_to_the_button_with_the_focus() {
        let list = || scrollable(numbered(0..10));
        let down = [NEXT, NEXT, NEXT, NEXT, NEXT, Act::Click(10.0, 75.0)];
        assert_eq!(
            run(list(), &down),
            [4],
            "the button 4 is the last of the three"
        );
        let around = [BACK, NEXT, Act::Click(10.0, 15.0)];
        assert_eq!(
            run(list(), &around),
            [0],
            "the first button comes after the last"
        );
    }
}
