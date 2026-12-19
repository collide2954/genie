use genie_render::controls::{LINE, ZOOM_RATE};
use iced::advanced::layout::{self, Layout};
use iced::advanced::mouse::{self, Click, ScrollDelta, click};
use iced::advanced::widget::{self, Tree, Widget, tree};
use iced::advanced::{Clipboard, Shell, overlay, renderer};
use iced::keyboard::{self, Modifiers};
use iced::{Element, Event, Length, Rectangle, Renderer, Size, Theme, Vector};

use crate::app::Sweep;
use crate::settings::{Drag, MouseSettings, Wheel};

type Callback<'a, Message, T> = Box<dyn Fn(T) -> Message + 'a>;
type Pan<'a, Message> = Box<dyn Fn(usize, f32) -> Message + 'a>;
type Zoom<'a, Message> = Box<dyn Fn(usize, f32, f32) -> Message + 'a>;
type Select<'a, Message> = Box<dyn Fn(usize, Sweep) -> Message + 'a>;

/// A drag of at least this many pixels selects a range. A shorter one is a click.
const SLOP: f32 = 3.0;

pub struct Navigator<'a, Message> {
    content: Element<'a, Message>,
    width: f32,
    /// The space at the left of the data, for the names of the tracks.
    inset: f32,
    panels: (usize, f32),
    mouse: MouseSettings,
    on_pan: Option<Pan<'a, Message>>,
    on_zoom: Option<Zoom<'a, Message>>,
    on_select: Option<Select<'a, Message>>,
    on_resize: Option<Callback<'a, Message, f32>>,
}

/// What the pointer does since the press of the button, in the panel of the press.
#[derive(Debug, Clone, Copy)]
enum Grip {
    /// Moves the view. It has the last place of the pointer.
    Moves(usize, f32),
    /// Selects a range from the place of the press, once the drag is longer than a click.
    Selects {
        panel: usize,
        from: f32,
        started: bool,
    },
}

#[derive(Default)]
struct State {
    modifiers: Modifiers,
    drag: Option<Grip>,
    click: Option<Click>,
}

impl State {
    /// The work of a drag. Ctrl or Cmd gives the other one. None gives the one work of a view
    /// where a drag cannot select.
    fn drag_work(&self, mouse: Option<MouseSettings>) -> Drag {
        let Some(mouse) = mouse else {
            return Drag::Move;
        };
        match (mouse.drag, self.modifiers.command()) {
            (Drag::Move, false) | (Drag::Select, true) => Drag::Move,
            (Drag::Select, false) | (Drag::Move, true) => Drag::Select,
        }
    }

    /// The work of the wheel. Ctrl or Cmd gives the other one.
    fn wheel_work(&self, mouse: MouseSettings) -> Wheel {
        match (mouse.wheel, self.modifiers.command()) {
            (Wheel::Scroll, false) | (Wheel::Zoom, true) => Wheel::Scroll,
            (Wheel::Zoom, false) | (Wheel::Scroll, true) => Wheel::Zoom,
        }
    }
}

impl<'a, Message> Navigator<'a, Message> {
    pub fn new(content: impl Into<Element<'a, Message>>, width: f32) -> Self {
        Self {
            content: content.into(),
            width,
            inset: 0.0,
            panels: (1, 0.0),
            mouse: MouseSettings::default(),
            on_pan: None,
            on_zoom: None,
            on_select: None,
            on_resize: None,
        }
    }

    /// What the wheel and a drag do.
    pub fn mouse(mut self, mouse: MouseSettings) -> Self {
        self.mouse = mouse;
        self
    }

    /// Puts a space at the left of the data.
    pub fn inset(mut self, inset: f32) -> Self {
        self.inset = inset;
        self
    }

    pub fn panels(mut self, count: usize, gap: f32) -> Self {
        self.panels = (count.max(1), gap);
        self
    }

    pub fn on_pan(mut self, on_pan: impl Fn(usize, f32) -> Message + 'a) -> Self {
        self.on_pan = Some(Box::new(on_pan));
        self
    }

    pub fn on_zoom(mut self, on_zoom: impl Fn(usize, f32, f32) -> Message + 'a) -> Self {
        self.on_zoom = Some(Box::new(on_zoom));
        self
    }

    /// The range that a drag selects in a panel, as parts of the width of the panel.
    pub fn on_select(mut self, on_select: impl Fn(usize, Sweep) -> Message + 'a) -> Self {
        self.on_select = Some(Box::new(on_select));
        self
    }

    pub fn on_resize(mut self, on_resize: impl Fn(f32) -> Message + 'a) -> Self {
        self.on_resize = Some(Box::new(on_resize));
        self
    }

    /// The width of a panel.
    fn panel_width(&self, bounds: Rectangle) -> f32 {
        let (count, gap) = self.panels;
        (bounds.width - self.inset - gap * (count - 1) as f32) / count as f32
    }

    /// The panel under a place of the window, and the place in the panel. The space at the left of
    /// the data stands for the left edge of the data.
    fn locate(&self, bounds: Rectangle, x: f32) -> (usize, f32) {
        let x = (x - bounds.x - self.inset).max(0.0);
        let (count, gap) = self.panels;
        if count == 1 {
            return (0, x);
        }
        let step = self.panel_width(bounds) + gap;
        let panel = ((x / step) as usize).min(count - 1);
        (panel, x - panel as f32 * step)
    }

    /// A place of the window as a part of the width of a panel. A place outside the panel stands
    /// for its edge.
    fn share(&self, bounds: Rectangle, panel: usize, x: f32) -> f32 {
        let width = self.panel_width(bounds).max(1.0);
        let left = bounds.x + self.inset + panel as f32 * (width + self.panels.1);
        ((x - left) / width).clamp(0.0, 1.0)
    }

    /// The settings of a drag, when it can select a range.
    fn selects(&self) -> Option<MouseSettings> {
        self.on_select.is_some().then_some(self.mouse)
    }

    fn select(&self, shell: &mut Shell<'_, Message>, panel: usize, sweep: Sweep) {
        if let Some(on_select) = &self.on_select {
            shell.publish(on_select(panel, sweep));
        }
        shell.capture_event();
    }

    /// Moves the view or the end of the selected range with the pointer. False when the pointer
    /// does no drag.
    fn follow(
        &self,
        drag: &mut Option<Grip>,
        shell: &mut Shell<'_, Message>,
        bounds: Rectangle,
        x: f32,
    ) -> bool {
        match drag {
            None => false,
            Some(Grip::Moves(panel, last)) => {
                let (panel, dx) = (*panel, x - std::mem::replace(last, x));
                self.pan(shell, panel, dx);
                true
            }
            Some(Grip::Selects {
                panel,
                from,
                started,
            }) => {
                if !*started && (x - *from).abs() < SLOP {
                    return false;
                }
                if !std::mem::replace(started, true) {
                    let share = self.share(bounds, *panel, *from);
                    self.select(shell, *panel, Sweep::Pressed(share));
                }
                let share = self.share(bounds, *panel, x);
                self.select(shell, *panel, Sweep::Dragged(share));
                true
            }
        }
    }

    fn pan(&self, shell: &mut Shell<'_, Message>, panel: usize, dx: f32) {
        if let Some(on_pan) = &self.on_pan {
            shell.publish(on_pan(panel, dx));
        }
        shell.capture_event();
    }

    fn zoom(&self, shell: &mut Shell<'_, Message>, (panel, anchor): (usize, f32), factor: f32) {
        if let Some(on_zoom) = &self.on_zoom {
            shell.publish(on_zoom(panel, factor, anchor));
        }
        shell.capture_event();
    }
}

impl<Message> Widget<Message, Theme, Renderer> for Navigator<'_, Message> {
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
        renderer: &Renderer,
        clipboard: &mut dyn Clipboard,
        shell: &mut Shell<'_, Message>,
        viewport: &Rectangle,
    ) {
        let bounds = layout.bounds();
        let width = bounds.width - self.inset;
        if (width - self.width).abs() > 0.5
            && let Some(on_resize) = &self.on_resize
        {
            shell.publish(on_resize(width));
        }
        let state = tree.state.downcast_mut::<State>();
        match event {
            Event::Keyboard(keyboard::Event::ModifiersChanged(modifiers)) => {
                state.modifiers = *modifiers;
            }
            Event::Mouse(mouse::Event::WheelScrolled { delta }) => {
                if let Some(position) = cursor.position_over(bounds) {
                    let (dx, dy) = match *delta {
                        ScrollDelta::Lines { x, y } => (x * LINE, y * LINE),
                        ScrollDelta::Pixels { x, y } => (x, y),
                    };
                    let at = self.locate(bounds, position.x);
                    let command = state.modifiers.command();
                    let dx = if state.modifiers.shift() {
                        dy
                    } else if dx.abs() > dy.abs() {
                        dx
                    } else {
                        0.0
                    };
                    if !command && dx.abs() > f32::EPSILON {
                        return self.pan(shell, at.0, dx);
                    }
                    if state.wheel_work(self.mouse) == Wheel::Zoom {
                        let rate = ZOOM_RATE * f32::from(self.mouse.speed) / 100.0;
                        return self.zoom(shell, at, (dy * rate).exp());
                    }
                }
            }
            Event::Mouse(mouse::Event::CursorMoved { position }) => {
                if self.follow(&mut state.drag, shell, bounds, position.x) {
                    return;
                }
            }
            Event::Mouse(mouse::Event::ButtonReleased(mouse::Button::Left)) => {
                if let Some(Grip::Selects {
                    panel,
                    started: true,
                    ..
                }) = state.drag.take()
                {
                    return self.select(shell, panel, Sweep::Released);
                }
            }
            _ => {}
        }
        self.content.as_widget_mut().update(
            &mut tree.children[0],
            event,
            layout,
            cursor,
            renderer,
            clipboard,
            shell,
            viewport,
        );
        if shell.is_event_captured() {
            return;
        }
        if let Event::Mouse(mouse::Event::ButtonPressed(mouse::Button::Left)) = event
            && let Some(position) = cursor.position_over(bounds)
        {
            let state = tree.state.downcast_mut::<State>();
            let click = Click::new(position, mouse::Button::Left, state.click);
            state.click = Some(click);
            let at = self.locate(bounds, position.x);
            if click.kind() == click::Kind::Double {
                return self.zoom(shell, at, 2.0);
            }
            state.drag = Some(match state.drag_work(self.selects()) {
                Drag::Move => Grip::Moves(at.0, position.x),
                Drag::Select => Grip::Selects {
                    panel: at.0,
                    from: position.x,
                    started: false,
                },
            });
            shell.capture_event();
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
        viewport: &Rectangle,
        renderer: &Renderer,
    ) -> mouse::Interaction {
        let state = tree.state.downcast_ref::<State>();
        match state.drag {
            Some(Grip::Moves(..)) => return mouse::Interaction::Grabbing,
            Some(Grip::Selects { .. }) => return mouse::Interaction::Crosshair,
            None => {}
        }
        let interaction = self.content.as_widget().mouse_interaction(
            &tree.children[0],
            layout,
            cursor,
            viewport,
            renderer,
        );
        if interaction != mouse::Interaction::None || !cursor.is_over(layout.bounds()) {
            return interaction;
        }
        match state.drag_work(self.selects()) {
            Drag::Move => mouse::Interaction::Grab,
            Drag::Select => mouse::Interaction::Crosshair,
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
        self.content.as_widget_mut().overlay(
            &mut tree.children[0],
            layout,
            renderer,
            viewport,
            translation,
        )
    }
}

impl<'a, Message: 'a> From<Navigator<'a, Message>> for Element<'a, Message> {
    fn from(navigator: Navigator<'a, Message>) -> Self {
        Element::new(navigator)
    }
}

#[cfg(test)]
mod tests {
    use iced::keyboard::{self, Modifiers};
    use iced::mouse::{self, ScrollDelta};
    use iced::widget::space;
    use iced::{Event, Length, Point, Settings};
    use iced_test::Simulator;

    use super::Navigator;
    use crate::app::Sweep;
    use crate::settings::{Drag, MouseSettings, Wheel};

    #[derive(Debug, Clone, PartialEq)]
    enum Probe {
        Pan(usize, f32),
        Zoom(usize, f32, f32),
        Select(usize, Sweep),
        Resized(f32),
    }

    fn run_as(
        mouse: MouseSettings,
        (panels, width): (usize, f32),
        at: Point,
        events: Vec<Event>,
    ) -> Vec<Probe> {
        let navigator = Navigator::new(space().width(Length::Fill).height(Length::Fill), width)
            .inset(20.0)
            .panels(panels, 1.0)
            .mouse(mouse)
            .on_pan(Probe::Pan)
            .on_zoom(Probe::Zoom)
            .on_select(Probe::Select)
            .on_resize(Probe::Resized);
        let mut ui = Simulator::with_size(Settings::default(), (400.0, 300.0), navigator);
        ui.point_at(at);
        let _ = ui.simulate(events);
        ui.into_messages().collect()
    }

    fn run_with(panels: usize, width: f32, at: Point, events: Vec<Event>) -> Vec<Probe> {
        run_as(MouseSettings::default(), (panels, width), at, events)
    }

    const ZOOMS: MouseSettings = MouseSettings {
        wheel: Wheel::Zoom,
        drag: Drag::Move,
        speed: 100,
    };
    const SELECTS: MouseSettings = MouseSettings {
        wheel: Wheel::Scroll,
        drag: Drag::Select,
        speed: 100,
    };

    fn run(width: f32, at: Point, events: Vec<Event>) -> Vec<Probe> {
        run_with(1, width, at, events)
    }

    #[test]
    fn wheel_and_drag_act_on_the_panel_under_the_pointer() {
        let at = Point::new(310.0, 50.0);
        let zoom = run_with(
            2,
            380.0,
            at,
            vec![modifiers(Modifiers::COMMAND), wheel(1.0)],
        );
        let [Probe::Zoom(panel, _, anchor)] = zoom.as_slice() else {
            panic!("expected one zoom, got {zoom:?}");
        };
        assert_eq!(*panel, 1);
        assert!((anchor - 99.5).abs() < 0.01, "{anchor}");
        let drag = run_with(2, 380.0, at, vec![press(), moved(250.0), release()]);
        assert_eq!(drag, [Probe::Pan(1, -60.0)]);
    }

    fn modifiers(modifiers: Modifiers) -> Event {
        Event::Keyboard(keyboard::Event::ModifiersChanged(modifiers))
    }

    fn wheel(y: f32) -> Event {
        Event::Mouse(mouse::Event::WheelScrolled {
            delta: ScrollDelta::Lines { x: 0.0, y },
        })
    }

    fn press() -> Event {
        Event::Mouse(mouse::Event::ButtonPressed(mouse::Button::Left))
    }

    fn release() -> Event {
        Event::Mouse(mouse::Event::ButtonReleased(mouse::Button::Left))
    }

    #[test]
    fn command_wheel_zooms_at_the_cursor() {
        let messages = run(
            380.0,
            Point::new(110.0, 50.0),
            vec![modifiers(Modifiers::COMMAND), wheel(1.0)],
        );
        let [Probe::Zoom(0, factor, anchor)] = messages.as_slice() else {
            panic!("expected one zoom, got {messages:?}");
        };
        assert!(*factor > 1.0);
        assert!((anchor - 90.0).abs() < f32::EPSILON);
    }

    #[test]
    fn the_space_before_the_data_stands_for_its_left_edge() {
        let events = vec![press(), release(), press(), release()];
        let messages = run(380.0, Point::new(5.0, 50.0), events);
        assert_eq!(messages, [Probe::Zoom(0, 2.0, 0.0)]);
    }

    fn moved(x: f32) -> Event {
        Event::Mouse(mouse::Event::CursorMoved {
            position: Point::new(x, 50.0),
        })
    }

    #[test]
    fn drag_pans_with_the_pointer() {
        let messages = run(
            380.0,
            Point::new(100.0, 50.0),
            vec![press(), moved(150.0), release()],
        );
        assert_eq!(messages, [Probe::Pan(0, 50.0)]);
    }

    #[test]
    fn moving_without_a_press_does_not_pan() {
        let events = vec![
            moved(150.0),
            moved(200.0),
            press(),
            release(),
            moved(250.0),
            moved(300.0),
        ];
        assert_eq!(run(380.0, Point::new(100.0, 50.0), events), []);
    }

    #[test]
    fn plain_wheel_is_left_for_scrolling() {
        assert_eq!(run(380.0, Point::new(100.0, 50.0), vec![wheel(1.0)]), []);
    }

    fn swipe(x: f32, y: f32) -> Event {
        Event::Mouse(mouse::Event::WheelScrolled {
            delta: ScrollDelta::Pixels { x, y },
        })
    }

    #[test]
    fn the_wheel_can_zoom_and_scroll_with_command() {
        let at = Point::new(110.0, 50.0);
        let wheeled = |held, event| {
            let events = vec![modifiers(held), event];
            run_as(ZOOMS, (1, 380.0), at, events)
        };
        let zoomed = wheeled(Modifiers::empty(), wheel(1.0));
        assert!(
            matches!(zoomed[..], [Probe::Zoom(0, factor, _)] if factor > 1.0),
            "{zoomed:?}"
        );
        assert_eq!(wheeled(Modifiers::COMMAND, wheel(1.0)), []);
        let moved = wheeled(Modifiers::SHIFT, wheel(1.0));
        assert!(
            matches!(moved[..], [Probe::Pan(0, dx)] if dx > 0.0),
            "{moved:?}"
        );
        assert_eq!(
            wheeled(Modifiers::empty(), swipe(40.0, 3.0)),
            [Probe::Pan(0, 40.0)]
        );
    }

    #[test]
    fn the_speed_of_the_zoom_is_a_setting() {
        let factor = |speed| {
            let mouse = MouseSettings { speed, ..ZOOMS };
            let zoomed = run_as(mouse, (1, 380.0), Point::new(110.0, 50.0), vec![wheel(1.0)]);
            let [Probe::Zoom(_, factor, _)] = zoomed[..] else {
                panic!("expected one zoom, got {zoomed:?}");
            };
            factor
        };
        let (slow, usual, fast) = (factor(50), factor(100), factor(200));
        assert!((slow * slow - usual).abs() < 0.001, "{slow} {usual}");
        assert!((usual * usual - fast).abs() < 0.001, "{usual} {fast}");
    }

    #[test]
    fn a_drag_can_select_a_range_of_its_panel() {
        // The data starts at 20 px. Each of two panels is 189.5 px wide.
        let at = Point::new(310.0, 50.0);
        let events = || vec![press(), moved(311.0), moved(250.0), moved(100.0), release()];
        let share = |x: f32| (x - 210.5) / 189.5;
        let wanted = [
            Probe::Select(1, Sweep::Pressed(share(310.0))),
            Probe::Select(1, Sweep::Dragged(share(250.0))),
            Probe::Select(1, Sweep::Dragged(0.0)),
            Probe::Select(1, Sweep::Released),
        ];
        assert_eq!(run_as(SELECTS, (2, 380.0), at, events()), wanted);
        let mut held = vec![modifiers(Modifiers::COMMAND)];
        held.extend(events());
        assert_eq!(run_with(2, 380.0, at, held.clone()), wanted);
        let moves = run_as(SELECTS, (2, 380.0), at, held);
        assert_eq!(moves[0], Probe::Pan(1, 1.0), "Ctrl gives the other work");
    }

    #[test]
    fn a_view_without_ranges_moves_with_each_drag() {
        let events = vec![
            modifiers(Modifiers::COMMAND),
            press(),
            moved(150.0),
            release(),
        ];
        let navigator = Navigator::new(space().width(Length::Fill).height(Length::Fill), 400.0)
            .mouse(SELECTS)
            .on_pan(Probe::Pan);
        let mut ui = Simulator::with_size(Settings::default(), (400.0, 300.0), navigator);
        ui.point_at(Point::new(110.0, 50.0));
        let _ = ui.simulate(events);
        let found: Vec<Probe> = ui.into_messages().collect();
        assert_eq!(found, [Probe::Pan(0, 40.0)]);
    }

    #[test]
    fn a_click_selects_nothing() {
        let events = vec![press(), moved(112.0), release(), moved(180.0)];
        assert_eq!(
            run_as(SELECTS, (1, 380.0), Point::new(110.0, 50.0), events),
            []
        );
    }

    #[test]
    fn mostly_vertical_swipes_are_left_for_scrolling() {
        let events = vec![swipe(3.0, 40.0), swipe(-2.0, -30.0)];
        assert_eq!(run(380.0, Point::new(100.0, 50.0), events), []);
    }

    #[test]
    fn mostly_horizontal_swipes_pan() {
        let messages = run(380.0, Point::new(100.0, 50.0), vec![swipe(40.0, 3.0)]);
        assert_eq!(messages, [Probe::Pan(0, 40.0)]);
    }

    #[test]
    fn shift_wheel_pans() {
        let messages = run(
            380.0,
            Point::new(100.0, 50.0),
            vec![modifiers(Modifiers::SHIFT), wheel(1.0)],
        );
        assert_eq!(messages.len(), 1);
        assert!(matches!(messages[0], Probe::Pan(0, dx) if dx > 0.0));
    }

    #[test]
    fn double_click_zooms_in_twice_as_far() {
        let messages = run(
            380.0,
            Point::new(110.0, 50.0),
            vec![press(), release(), press(), release()],
        );
        assert_eq!(messages, [Probe::Zoom(0, 2.0, 90.0)]);
    }

    #[test]
    fn reports_data_width_when_it_differs() {
        let messages = run(100.0, Point::new(100.0, 50.0), vec![release()]);
        assert_eq!(messages, [Probe::Resized(380.0)]);
    }
}
