use std::ops::Range;

use genie_render::palette;
use genie_render::scene::{Align, Font, Paint, Primitive, chip};
use iced::advanced::graphics::geometry::Renderer as _;
use iced::advanced::layout::{self, Layout};
use iced::advanced::renderer::{self, Quad};
use iced::advanced::text::{self, Paragraph as _, Renderer as _, Text};
use iced::advanced::widget::{Tree, Widget, tree};
use iced::advanced::{Clipboard, Renderer as _, Shell};
use iced::widget::canvas::{Frame, LineCap, LineJoin, Path, Stroke};
use iced::{
    Border, Color, Element, Event, Length, Pixels, Point, Rectangle, Renderer, Size, Theme,
    alignment, mouse,
};

use crate::export::on_pixels;
use crate::font;
use crate::theme::{Look, Tokens, ice, look, tokens};

pub use genie_render::scene::{CHIP, CHIP_EDGE};

const GLYPH_REACH: f32 = 0.7;
const CLICK_SLOP: f32 = 3.0;
/// The pixels of a scroll with the fingers that count as one line of a wheel.
const LINE: f32 = 20.0;

/// The bounds of a text that must stay on one line. The text cache of iced 0.14 breaks the lines
/// at the width of the bounds, also with `Wrapping::None`. A text with no limit to its width stays
/// on one line, as in the SVG pictures and the web viewer. The clip of the text still cuts it at
/// the edges of its area.
pub fn one_line(height: f32) -> Size {
    Size::new(f32::INFINITY, height)
}

type Handler<'a, Message> = Box<dyn Fn(f32) -> Message + 'a>;
/// The marks of a band of a scene, from its top to its bottom edge.
type Rows<'a> = Box<dyn Fn(&Range<f32>) -> Vec<Primitive> + 'a>;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pointer {
    pub local: Point,
    pub at: Point,
}

pub struct Scene<'a, Message> {
    primitives: Vec<Primitive>,
    rows: Option<Rows<'a>>,
    height: f32,
    on_press: Option<Handler<'a, Message>>,
    on_drag: Option<Handler<'a, Message>>,
    on_release: Option<Message>,
    on_hover: Option<Box<dyn Fn(Option<Pointer>) -> Message + 'a>>,
    on_click: Option<Box<dyn Fn(Pointer) -> Message + 'a>>,
    on_pull: Option<Box<dyn Fn(f32, f32) -> Message + 'a>>,
    on_wheel: Option<Handler<'a, Message>>,
    crosshair: bool,
}

#[derive(Default)]
struct State {
    dragging: bool,
    /// The last place of a pointer that pulls the scene.
    pull: Option<Point>,
    hovered: bool,
    pressed: Option<Point>,
}

pub fn view<'a, Message>(primitives: Vec<Primitive>, height: f32) -> Scene<'a, Message> {
    Scene {
        primitives,
        rows: None,
        height,
        on_press: None,
        on_drag: None,
        on_release: None,
        on_hover: None,
        on_click: None,
        on_pull: None,
        on_wheel: None,
        crosshair: false,
    }
}

impl<'a, Message> Scene<'a, Message> {
    /// Adds marks over the others that the scene asks for each time it draws, for the band that
    /// shows. A lane of reads can be far taller than its scroll area.
    pub fn rows(mut self, rows: impl Fn(&Range<f32>) -> Vec<Primitive> + 'a) -> Self {
        self.rows = Some(Box::new(rows));
        self
    }

    pub fn on_hover(mut self, on_hover: impl Fn(Option<Pointer>) -> Message + 'a) -> Self {
        self.on_hover = Some(Box::new(on_hover));
        self
    }

    pub fn on_click(mut self, on_click: impl Fn(Pointer) -> Message + 'a) -> Self {
        self.on_click = Some(Box::new(on_click));
        self
    }

    /// Tells how far the pointer moved to the right and down with its button held. A pull starts in
    /// the scene and can go out of it.
    pub fn on_pull(mut self, on_pull: impl Fn(f32, f32) -> Message + 'a) -> Self {
        self.on_pull = Some(Box::new(on_pull));
        self
    }

    /// Tells how many lines the wheel turned over the scene. A turn away from the reader is more
    /// than zero.
    pub fn on_wheel(mut self, on_wheel: impl Fn(f32) -> Message + 'a) -> Self {
        self.on_wheel = Some(Box::new(on_wheel));
        self
    }

    /// Watches the pull and the wheel. A scene without them leaves these events to others.
    fn handle(
        &self,
        state: &mut State,
        event: &Event,
        over: Option<Point>,
        shell: &mut Shell<'_, Message>,
    ) {
        match event {
            Event::Mouse(mouse::Event::ButtonPressed(mouse::Button::Left)) => {
                state.pull = over.filter(|_| self.on_pull.is_some());
            }
            Event::Mouse(mouse::Event::ButtonReleased(mouse::Button::Left)) => state.pull = None,
            Event::Mouse(mouse::Event::CursorMoved { position }) => {
                if let (Some(on_pull), Some(last)) = (&self.on_pull, &mut state.pull) {
                    let moved = *position - *last;
                    *last = *position;
                    shell.publish(on_pull(moved.x, moved.y));
                    shell.capture_event();
                }
            }
            Event::Mouse(mouse::Event::WheelScrolled { delta }) => {
                if let (Some(on_wheel), Some(_)) = (&self.on_wheel, over) {
                    let lines = match delta {
                        mouse::ScrollDelta::Lines { y, .. } => *y,
                        mouse::ScrollDelta::Pixels { y, .. } => y / LINE,
                    };
                    shell.publish(on_wheel(lines));
                    shell.capture_event();
                }
            }
            _ => {}
        }
    }

    fn watch(
        &self,
        state: &mut State,
        event: &Event,
        bounds: Rectangle,
        cursor: mouse::Cursor,
        shell: &mut Shell<'_, Message>,
    ) {
        let pointer = |at: Point| Pointer {
            local: Point::new(at.x - bounds.x, at.y - bounds.y),
            at,
        };
        let over = cursor.position_over(bounds);
        match event {
            Event::Mouse(mouse::Event::CursorMoved { .. } | mouse::Event::CursorLeft) => {
                let Some(on_hover) = &self.on_hover else {
                    return;
                };
                if let Some(at) = over {
                    state.hovered = true;
                    shell.publish(on_hover(Some(pointer(at))));
                } else if state.hovered {
                    state.hovered = false;
                    shell.publish(on_hover(None));
                }
            }
            Event::Mouse(mouse::Event::ButtonPressed(mouse::Button::Left)) => state.pressed = over,
            Event::Mouse(mouse::Event::ButtonReleased(mouse::Button::Left)) => {
                if let Some(on_click) = &self.on_click
                    && let (Some(start), Some(at)) = (state.pressed.take(), over)
                    && start.distance(at) <= CLICK_SLOP
                {
                    shell.publish(on_click(pointer(at)));
                }
            }
            _ => {}
        }
    }
    pub fn on_press(mut self, on_press: impl Fn(f32) -> Message + 'a) -> Self {
        self.on_press = Some(Box::new(on_press));
        self
    }

    pub fn on_drag(mut self, on_drag: impl Fn(f32) -> Message + 'a) -> Self {
        self.on_drag = Some(Box::new(on_drag));
        self
    }

    pub fn on_release(mut self, on_release: Message) -> Self {
        self.on_release = Some(on_release);
        self
    }

    pub fn crosshair(mut self) -> Self {
        self.crosshair = true;
        self
    }
}

impl<'a, Message: Clone + 'a> From<Scene<'a, Message>> for Element<'a, Message> {
    fn from(scene: Scene<'a, Message>) -> Self {
        Element::new(scene)
    }
}

/// The color of a paint in a look of the palette.
pub fn color(paint: Paint, (tokens, data): Look) -> Color {
    ice(palette::color(paint, tokens, data))
}

fn typeface(font: Font) -> iced::Font {
    match font {
        Font::Ui => font::UI,
        Font::Mono => font::MONO,
        Font::MonoStrong => font::MONO_STRONG,
    }
}

impl<Message: Clone> Widget<Message, Theme, Renderer> for Scene<'_, Message> {
    fn tag(&self) -> tree::Tag {
        tree::Tag::of::<State>()
    }

    fn state(&self) -> tree::State {
        tree::State::new(State::default())
    }

    fn size(&self) -> Size<Length> {
        Size::new(Length::Fill, Length::Fixed(self.height))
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
        let bounds = layout.bounds();
        let state = tree.state.downcast_mut::<State>();
        self.watch(state, event, bounds, cursor, shell);
        self.handle(state, event, cursor.position_over(bounds), shell);
        let Some(on_press) = &self.on_press else {
            return;
        };
        let share = |x: f32| ((x - bounds.x) / bounds.width).clamp(0.0, 1.0);
        match event {
            Event::Mouse(mouse::Event::ButtonPressed(mouse::Button::Left)) => {
                if let Some(position) = cursor.position_over(bounds) {
                    state.dragging = true;
                    shell.publish(on_press(share(position.x)));
                    shell.capture_event();
                }
            }
            Event::Mouse(mouse::Event::CursorMoved { position }) if state.dragging => {
                if let Some(on_drag) = &self.on_drag {
                    shell.publish(on_drag(share(position.x)));
                }
                shell.capture_event();
            }
            Event::Mouse(mouse::Event::ButtonReleased(mouse::Button::Left)) if state.dragging => {
                state.dragging = false;
                if let Some(on_release) = &self.on_release {
                    shell.publish(on_release.clone());
                }
                shell.capture_event();
            }
            _ => {}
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
        let state = tree.state.downcast_ref::<State>();
        let dragging = state.dragging;
        if self.on_pull.is_some() && state.pull.is_some() {
            mouse::Interaction::Grabbing
        } else if self.on_pull.is_some() && cursor.is_over(layout.bounds()) {
            mouse::Interaction::Grab
        } else if self.on_press.is_none() {
            mouse::Interaction::None
        } else if self.crosshair && (dragging || cursor.is_over(layout.bounds())) {
            mouse::Interaction::Crosshair
        } else if dragging {
            mouse::Interaction::Grabbing
        } else if cursor.is_over(layout.bounds()) {
            mouse::Interaction::Pointer
        } else {
            mouse::Interaction::None
        }
    }

    fn layout(
        &mut self,
        _tree: &mut Tree,
        _renderer: &Renderer,
        limits: &layout::Limits,
    ) -> layout::Node {
        layout::atomic(limits, Length::Fill, self.height)
    }

    fn draw(
        &self,
        _tree: &Tree,
        renderer: &mut Renderer,
        theme: &Theme,
        _style: &renderer::Style,
        layout: Layout<'_>,
        _cursor: mouse::Cursor,
        viewport: &Rectangle,
    ) {
        let bounds = layout.bounds();
        let Some(shown) = visible(bounds, viewport) else {
            return;
        };
        let (tokens, look) = (tokens(theme), look(theme));
        let band = shown.y - bounds.y..shown.y + shown.height - bounds.y;
        let rows = self.rows.as_ref().map_or_else(Vec::new, |rows| rows(&band));
        let primitives = || {
            let all = self.primitives.iter().chain(&rows);
            all.filter(|primitive| shows(primitive, bounds.width, &band))
        };

        renderer.with_layer(shown, |renderer| {
            let mut marks: Option<Frame> = None;
            for primitive in primitives() {
                match primitive {
                    Primitive::Chevron { .. }
                    | Primitive::Arc { .. }
                    | Primitive::Line { .. }
                    | Primitive::Path { width: Some(_), .. } => {
                        let frame =
                            marks.get_or_insert_with(|| Frame::with_bounds(renderer, bounds));
                        stroke_mark(frame, primitive, bounds, look);
                    }
                    Primitive::Ribbon { corners, paint } => {
                        let frame =
                            marks.get_or_insert_with(|| Frame::with_bounds(renderer, bounds));
                        frame.fill(&outline(corners, bounds, true), color(*paint, look));
                    }
                    Primitive::Path { points, paint, .. } => {
                        let frame =
                            marks.get_or_insert_with(|| Frame::with_bounds(renderer, bounds));
                        frame.fill(&outline(points, bounds, true), color(*paint, look));
                    }
                    Primitive::Rect {
                        x,
                        y,
                        width,
                        height,
                        paint,
                    } => {
                        let area = Rectangle {
                            x: bounds.x + x,
                            y: bounds.y + y,
                            width: *width,
                            height: *height,
                        };
                        let quad = Quad {
                            bounds: on_pixels(renderer, area),
                            ..Quad::default()
                        };
                        renderer.fill_quad(quad, color(*paint, look));
                    }
                    Primitive::Text {
                        x,
                        y,
                        content,
                        size,
                        paint,
                        font,
                        align,
                    } => renderer.fill_text(
                        Text {
                            content: content.to_string(),
                            bounds: one_line(bounds.height),
                            size: Pixels(*size),
                            line_height: text::LineHeight::Relative(1.0),
                            font: typeface(*font),
                            align_x: match align {
                                Align::Start => text::Alignment::Left,
                                Align::Center => text::Alignment::Center,
                                Align::End => text::Alignment::Right,
                            },
                            align_y: alignment::Vertical::Center,
                            shaping: text::Shaping::Basic,
                            wrapping: text::Wrapping::None,
                        },
                        Point::new(bounds.x + x, bounds.y + y),
                        color(*paint, look),
                        text_clip(bounds, *x, content.chars().count() as f32 * size, *align),
                    ),
                    Primitive::Label { .. } | Primitive::Note { .. } => {}
                }
            }
            if let Some(frame) = marks {
                renderer.draw_geometry(frame.into_geometry());
            }
        });
        // In one layer, iced draws text over boxes. The labels have a layer of their own, so that
        // their backgrounds cover the text under them.
        if primitives().any(is_label) {
            renderer.with_layer(shown, |renderer| {
                for primitive in primitives() {
                    label(renderer, bounds, primitive, (tokens, look));
                }
            });
        }
    }
}

/// Whether a mark can show in a scene of a width when a band of it shows. Most marks are boxes and
/// text, and the renderer takes time for each one, also for those out of view. The other marks
/// are few, so they always count.
fn shows(primitive: &Primitive, width: f32, band: &Range<f32>) -> bool {
    let across = |top: f32, bottom: f32| bottom >= band.start - 1.0 && top <= band.end + 1.0;
    match primitive {
        Primitive::Rect {
            x,
            y,
            width: own,
            height,
            ..
        } => across(*y, y + height) && x + own >= -1.0 && *x <= width + 1.0,
        Primitive::Text { y, size, .. }
        | Primitive::Label { y, size, .. }
        | Primitive::Note { y, size, .. } => across(y - size, y + size),
        _ => true,
    }
}

/// The part of the bounds of a scene that shows, inside the viewport. An example is the part of
/// a tall lane that a scroll area shows. None when no part shows.
pub fn visible(bounds: Rectangle, viewport: &Rectangle) -> Option<Rectangle> {
    bounds.intersection(viewport)
}

/// The path through points of a scene. A closed one goes back to its first point.
fn outline(points: &[(f32, f32)], bounds: Rectangle, closed: bool) -> Path {
    Path::new(|builder| {
        for (index, (x, y)) in points.iter().enumerate() {
            let point = Point::new(bounds.x + x, bounds.y + y);
            if index == 0 {
                builder.move_to(point);
            } else {
                builder.line_to(point);
            }
        }
        if closed {
            builder.close();
        }
    })
}

fn stroke_mark(frame: &mut Frame, primitive: &Primitive, bounds: Rectangle, look: Look) {
    let (path, width, paint) = match primitive {
        Primitive::Chevron {
            x,
            y,
            size,
            forward,
            paint,
        } => {
            let reach = if *forward { size / 2.0 } else { -size / 2.0 };
            let (x, y) = (bounds.x + x, bounds.y + y);
            let path = Path::new(|builder| {
                builder.move_to(Point::new(x - reach, y - size));
                builder.line_to(Point::new(x + reach, y));
                builder.line_to(Point::new(x - reach, y + size));
            });
            (path, 1.0, *paint)
        }
        Primitive::Arc {
            from,
            to,
            base,
            rise,
            width,
            paint,
        } => {
            let (from, to, base) = (bounds.x + from, bounds.x + to, bounds.y + base);
            let path = Path::new(|builder| {
                builder.move_to(Point::new(from, base));
                builder.quadratic_curve_to(
                    Point::new(f32::midpoint(from, to), base - 2.0 * rise),
                    Point::new(to, base),
                );
            });
            (path, *width, *paint)
        }
        Primitive::Line {
            from,
            to,
            width,
            paint,
        } => {
            let path = Path::line(
                Point::new(bounds.x + from.0, bounds.y + from.1),
                Point::new(bounds.x + to.0, bounds.y + to.1),
            );
            (path, *width, *paint)
        }
        Primitive::Path {
            points,
            width: Some(width),
            paint,
        } => (outline(points, bounds, false), *width, *paint),
        _ => return,
    };
    let stroke = Stroke::default()
        .with_color(color(paint, look))
        .with_width(width)
        .with_line_cap(LineCap::Round)
        .with_line_join(LineJoin::Round);
    frame.stroke(&path, stroke);
}

fn text_clip(bounds: Rectangle, x: f32, ems: f32, align: Align) -> Rectangle {
    let reach = ems * GLYPH_REACH;
    let (from, to) = match align {
        Align::Start => (x, x + reach),
        Align::Center => (x - reach / 2.0, x + reach / 2.0),
        Align::End => (x - reach, x),
    };
    if from >= 0.0 && to <= bounds.width {
        return bounds;
    }
    Rectangle {
        x: bounds.x - 1.0,
        y: bounds.y - 1.0,
        width: bounds.width + 2.0,
        height: bounds.height + 2.0,
    }
}

fn is_label(primitive: &Primitive) -> bool {
    matches!(primitive, Primitive::Label { .. } | Primitive::Note { .. })
}

/// Draws a label or a note with its background. Other primitives draw nothing here.
fn label(
    renderer: &mut Renderer,
    bounds: Rectangle,
    primitive: &Primitive,
    (tokens, look): (&Tokens, Look),
) {
    let (x, y, content, size, align, hue, ink) = match primitive {
        Primitive::Label {
            x,
            y,
            content,
            size,
            align,
        } => (*x, *y, content, *size, *align, None, tokens.muted),
        Primitive::Note {
            x,
            y,
            content,
            size,
            align,
            hue,
        } => (*x, *y, content, *size, *align, *hue, tokens.text),
        _ => return,
    };
    let content = content.as_ref();
    let align_x = match align {
        Align::Start => text::Alignment::Left,
        Align::Center => text::Alignment::Center,
        Align::End => text::Alignment::Right,
    };
    let text = |content| Text {
        content,
        bounds: one_line(bounds.height),
        size: Pixels(size),
        line_height: text::LineHeight::Relative(1.0),
        font: typeface(Font::Ui),
        align_x,
        align_y: alignment::Vertical::Center,
        shaping: text::Shaping::Basic,
        wrapping: text::Wrapping::None,
    };
    let width = <Renderer as text::Renderer>::Paragraph::with_text(text(content)).min_width();
    let (left, top, width, height) = chip((x, y), align, width, size);
    let chip = Quad {
        bounds: Rectangle {
            x: bounds.x + left,
            y: bounds.y + top,
            width,
            height,
        },
        border: Border::default().rounded(3),
        ..Quad::default()
    };
    renderer.fill_quad(chip, tokens.canvas.scale_alpha(CHIP));
    if let Some(hue) = hue {
        renderer.fill_quad(chip, color(Paint::Tint(hue), look));
    }
    renderer.fill_text(
        text(content).with_content(content.to_owned()),
        Point::new(bounds.x + x, bounds.y + y),
        ink,
        bounds,
    );
}

#[cfg(test)]
mod tests {
    use genie_render::scene::{Base, Hue, Paint};
    use iced::widget::container;
    use iced::{Element, Event, Point, Settings, mouse};
    use iced_test::{Simulator, selector, simulator};

    use super::{Pointer, color, view};
    use crate::theme::{DARK, DARK_DATA, LIGHT_DATA, dark, light, look};

    /// The scenes paint with the colors of the palette of genie-render, in the look of the theme.
    #[test]
    fn paints_take_the_colors_of_the_palette() {
        assert_eq!(color(Paint::Text, look(&dark())), DARK.text);
        assert_eq!(
            color(Paint::Base(Base::G), look(&light())),
            LIGHT_DATA.bases[2]
        );
        assert_eq!(
            color(Paint::Tint(Hue::Green), look(&dark())),
            DARK_DATA.hues[1].scale_alpha(0.35)
        );
    }

    /// At one base in a little more than a pixel, the bars of the coverage meet inside the pixels
    /// of an image. They have one color there, and a thin bar still shows.
    #[test]
    fn bars_that_meet_have_no_lines_between_them_in_images() {
        let bar = |x: f32, width: f32| genie_render::scene::Primitive::Rect {
            x,
            y: 0.3,
            width,
            height: 10.0,
            paint: Paint::Coverage,
        };
        let bars = (0..40).map(|at| bar(at as f32 * 1.07, 1.07));
        let bars: Vec<_> = bars.chain([bar(60.1, 0.1)]).collect();
        let scene = container(view::<()>(bars, 12.0)).width(100);
        let image = crate::export::render(scene.into(), 100.0, &light()).unwrap();
        let row: Vec<&[u8]> = image.rgba.chunks(4).skip(200 * 8).take(200).collect();
        let first = row[0];
        assert!(row[..85].iter().all(|pixel| *pixel == first), "{row:?}");
        let thin = row[90..].iter().filter(|pixel| **pixel == first);
        assert_eq!(thin.count(), 1);
    }

    #[test]
    fn text_stays_inside_its_scene_in_images() {
        crate::font::load();
        let text = genie_render::scene::Primitive::Text {
            x: 60.0,
            y: 10.0,
            content: std::borrow::Cow::Borrowed("OVERFLOWING TEXT"),
            size: 12.0,
            paint: Paint::Text,
            font: genie_render::scene::Font::Ui,
            align: genie_render::scene::Align::Start,
        };
        let scene = container(view::<()>(vec![text], 20.0)).width(100);
        let page = iced::widget::row![scene, iced::widget::space().width(100)];
        let image = crate::export::render(page.into(), 200.0, &crate::theme::light()).unwrap();
        let width = image.width as usize;
        let dark = (0..image.height as usize)
            .flat_map(|y| (204..width).map(move |x| (y * width + x) * 4))
            .filter(|&at| image.rgba[at] < 200)
            .count();
        assert_eq!(dark, 0);
    }

    /// A text that is wider than its scene stays on one line, as in the pictures of genie-render
    /// and in the web viewer. A label with a chip does the same.
    #[test]
    fn long_text_stays_on_one_line() {
        crate::font::load();
        let content = "one two three four five six seven eight nine ten";
        for primitive in [
            genie_render::scene::Primitive::Text {
                x: 50.0,
                y: 10.0,
                content: std::borrow::Cow::Borrowed(content),
                size: 12.0,
                paint: Paint::Text,
                font: genie_render::scene::Font::Ui,
                align: genie_render::scene::Align::Center,
            },
            genie_render::scene::Primitive::Label {
                x: 50.0,
                y: 10.0,
                content: std::borrow::Cow::Borrowed(content),
                size: 12.0,
                align: genie_render::scene::Align::Center,
            },
        ] {
            let scene = container(view::<()>(vec![primitive], 40.0)).width(100);
            let image = crate::export::render(scene.into(), 100.0, &light()).unwrap();
            let width = image.width as usize;
            let under = (36..image.height as usize)
                .flat_map(|y| (0..width).map(move |x| (y * width + x) * 4))
                .filter(|&at| image.rgba[at] < 200)
                .count();
            assert_eq!(under, 0);
        }
    }

    /// The background of a label covers the text under it, as in the pictures of genie-render. An
    /// example is the name of a species over the bases of its row.
    #[test]
    fn labels_cover_the_text_under_them() {
        crate::font::load();
        let text = genie_render::scene::Primitive::Text {
            x: 50.0,
            y: 10.0,
            content: std::borrow::Cow::Borrowed("WW"),
            size: 9.0,
            paint: Paint::Text,
            font: genie_render::scene::Font::MonoStrong,
            align: genie_render::scene::Align::Center,
        };
        let label = genie_render::scene::Primitive::Label {
            x: 50.0,
            y: 10.0,
            content: std::borrow::Cow::Borrowed("Mouse lemur"),
            size: 12.0,
            align: genie_render::scene::Align::Center,
        };
        let darkest = |primitives| {
            let scene = container(view::<()>(primitives, 20.0)).width(100);
            let image = crate::export::render(scene.into(), 100.0, &light()).unwrap();
            image.rgba.chunks(4).map(|pixel| pixel[0]).min().unwrap()
        };
        let alone = darkest(vec![label.clone()]);
        assert!(darkest(vec![text.clone()]) < alone - 20);
        // The label shows on top also when the text comes after it.
        for primitives in [vec![text.clone(), label.clone()], vec![label, text]] {
            let over = darkest(primitives);
            assert!(over + 20 > alone, "{over} {alone}");
        }
    }

    /// The marks of a scene that can show in a band of it. A mark at the edge still counts.
    #[test]
    fn marks_out_of_view_do_not_draw() {
        use genie_render::scene::{Align, Font, Primitive};
        let bar = |x, y| Primitive::Rect {
            x,
            y,
            width: 10.0,
            height: 8.0,
            paint: Paint::Coverage,
        };
        let shows = |mark: &Primitive| super::shows(mark, 100.0, &(50.0..150.0));
        for (x, y) in [(20.0, 60.0), (-9.0, 43.0), (100.0, 150.0)] {
            assert!(shows(&bar(x, y)), "{x} {y}");
        }
        for (x, y) in [(20.0, 40.0), (20.0, 152.0), (-12.0, 60.0), (102.0, 60.0)] {
            assert!(!shows(&bar(x, y)), "{x} {y}");
        }
        let text = |y| Primitive::Text {
            x: 5.0,
            y,
            content: "A".into(),
            size: 10.0,
            paint: Paint::Text,
            font: Font::Ui,
            align: Align::Start,
        };
        assert!(shows(&text(45.0)) && shows(&text(155.0)));
        assert!(!shows(&text(30.0)) && !shows(&text(170.0)));
        let line = Primitive::Line {
            from: (0.0, 0.0),
            to: (1.0, 1.0),
            width: 1.0,
            paint: Paint::Text,
        };
        assert!(shows(&line));
    }

    /// A scene asks for the rows of the band that its scroll area shows, and it draws them.
    #[test]
    fn a_scene_asks_for_the_rows_that_show() {
        let asked = std::cell::RefCell::new(Vec::new());
        let scene = view::<()>(Vec::new(), 400.0).rows(|band| {
            asked.borrow_mut().push(band.clone());
            vec![genie_render::scene::Primitive::Rect {
                x: 0.0,
                y: band.start,
                width: 100.0,
                height: 10.0,
                paint: Paint::Text,
            }]
        });
        let page = container(iced::widget::scrollable(scene).height(80)).width(100);
        let image = crate::export::render(page.into(), 100.0, &light()).unwrap();
        let first = image.rgba[(4 * image.width as usize + 20) * 4];
        assert!(first < 100, "{first}");
        let asked = asked.borrow();
        assert!(!asked.is_empty());
        assert!(asked.iter().all(|band| *band == (0.0..80.0)), "{asked:?}");
    }

    /// A tall lane in a scroll area draws only the part that the scroll area shows. It then does
    /// not paint over a table under the tracks.
    #[test]
    fn scenes_draw_only_the_part_in_view() {
        let bounds = iced::Rectangle {
            x: 0.0,
            y: 0.0,
            width: 100.0,
            height: 400.0,
        };
        let viewport = iced::Rectangle {
            y: 50.0,
            height: 100.0,
            ..bounds
        };
        assert_eq!(super::visible(bounds, &viewport), Some(viewport));
        let below = iced::Rectangle {
            y: 500.0,
            ..viewport
        };
        assert_eq!(super::visible(bounds, &below), None);
    }

    #[test]
    fn keeps_its_height() {
        let mut ui = simulator(container(view::<()>(Vec::new(), 20.0)).id("scene"));
        let scene = ui.find(selector::id("scene")).unwrap();
        assert!((scene.bounds().height - 20.0).abs() < f32::EPSILON);
    }

    #[derive(Debug, Clone, PartialEq)]
    enum Probe {
        Pressed(f32),
        Dragged(f32),
        Released,
    }

    fn interactive<'a>() -> Element<'a, Probe> {
        view(Vec::new(), 12.0)
            .on_press(Probe::Pressed)
            .on_drag(Probe::Dragged)
            .on_release(Probe::Released)
            .into()
    }

    fn run(element: Element<'_, Probe>, at: Point, events: Vec<Event>) -> Vec<Probe> {
        let mut ui = Simulator::with_size(Settings::default(), (400.0, 300.0), element);
        ui.point_at(at);
        let _ = ui.simulate(events);
        ui.into_messages().collect()
    }

    fn press() -> Event {
        Event::Mouse(mouse::Event::ButtonPressed(mouse::Button::Left))
    }

    fn release() -> Event {
        Event::Mouse(mouse::Event::ButtonReleased(mouse::Button::Left))
    }

    fn moved(x: f32, y: f32) -> Event {
        Event::Mouse(mouse::Event::CursorMoved {
            position: Point::new(x, y),
        })
    }

    #[test]
    fn presses_report_their_share_of_the_width() {
        let messages = run(
            interactive(),
            Point::new(100.0, 6.0),
            vec![press(), release()],
        );
        assert_eq!(messages, [Probe::Pressed(0.25), Probe::Released]);
    }

    #[test]
    fn drags_follow_the_pointer_until_release() {
        let events = vec![
            press(),
            moved(200.0, 150.0),
            moved(500.0, 150.0),
            release(),
            moved(300.0, 6.0),
        ];
        assert_eq!(
            run(interactive(), Point::new(100.0, 6.0), events),
            [
                Probe::Pressed(0.25),
                Probe::Dragged(0.5),
                Probe::Dragged(1.0),
                Probe::Released
            ]
        );
    }

    #[test]
    fn presses_outside_the_scene_are_ignored() {
        let messages = run(
            interactive(),
            Point::new(100.0, 100.0),
            vec![press(), release()],
        );
        assert_eq!(messages, []);
    }

    #[derive(Debug, Clone, PartialEq)]
    enum Seen {
        Hovered(Option<Pointer>),
        Clicked(Pointer),
    }

    fn watched(steps: Vec<(Point, Event)>) -> Vec<Seen> {
        let watched = view(Vec::new(), 40.0)
            .on_hover(Seen::Hovered)
            .on_click(Seen::Clicked);
        let element: Element<'_, Seen> =
            iced::widget::column![iced::widget::space().height(10), watched].into();
        let mut ui = Simulator::with_size(Settings::default(), (400.0, 300.0), element);
        for (at, event) in steps {
            ui.point_at(at);
            let _ = ui.simulate([event]);
        }
        ui.into_messages().collect()
    }

    fn step(x: f32, y: f32, event: Event) -> (Point, Event) {
        (Point::new(x, y), event)
    }

    fn pointer(x: f32, y: f32) -> Pointer {
        Pointer {
            local: Point::new(x, y - 10.0),
            at: Point::new(x, y),
        }
    }

    #[test]
    fn hovering_reports_the_pointer_until_it_leaves() {
        let messages = watched(vec![
            step(50.0, 20.0, moved(50.0, 20.0)),
            step(60.0, 100.0, moved(60.0, 100.0)),
            step(70.0, 120.0, moved(70.0, 120.0)),
        ]);
        assert_eq!(
            messages,
            [
                Seen::Hovered(Some(pointer(50.0, 20.0))),
                Seen::Hovered(None)
            ]
        );
    }

    #[test]
    fn clicks_report_the_pointer() {
        let messages = watched(vec![step(50.0, 20.0, press()), step(51.0, 21.0, release())]);
        assert_eq!(messages, [Seen::Clicked(pointer(51.0, 21.0))]);
    }

    #[test]
    fn drags_are_not_clicks() {
        let messages = watched(vec![step(50.0, 20.0, press()), step(90.0, 20.0, release())]);
        assert_eq!(messages, []);
    }

    #[test]
    fn passive_scenes_ignore_the_pointer() {
        let passive: Element<'_, Probe> = view(Vec::new(), 12.0).into();
        let messages = run(passive, Point::new(100.0, 6.0), vec![press(), release()]);
        assert_eq!(messages, []);
    }
}
