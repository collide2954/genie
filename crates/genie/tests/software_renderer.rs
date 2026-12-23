//! Without a graphics card, iced draws only the parts of the window that changed. The window must
//! then look the same as when iced draws all of it.

use std::borrow::Cow;

use iced::advanced::Renderer as _;
use iced::advanced::graphics::{Viewport, text};
use iced::advanced::renderer::Quad;
use iced::alignment::Vertical;
use iced::widget::canvas::{Cache, Frame, Path, Stroke, Text};
use iced::widget::text::Alignment;
use iced::{Color, Font, Pixels, Point, Rectangle, Shadow, Size, Vector};
use iced_tiny_skia::graphics::geometry::Renderer as _;
use iced_tiny_skia::{Layer, Renderer, changed_parts};
use tiny_skia::{Mask, Pixmap, PixmapMut};

const SIZE: Size<u32> = Size::new(400, 300);
const FONT: &[u8] = include_bytes!("../assets/fonts/Inter-Regular.ttf");

struct Window {
    renderer: Renderer,
    pixels: Pixmap,
    /// The pixels of the screen for each pixel of the window.
    scale: f32,
}

impl Window {
    fn new(scale: f32) -> Self {
        let mut fonts = text::font_system().write().unwrap();
        fonts.load_font(Cow::Borrowed(FONT));
        let pixels = |side: u32| (side as f32 * scale) as u32;
        Self {
            renderer: Renderer::new(Font::with_name("Inter"), Pixels(16.0)),
            pixels: Pixmap::new(pixels(SIZE.width), pixels(SIZE.height)).unwrap(),
            scale,
        }
    }

    /// Fills the layers with a new picture and gives those of the last one.
    fn next(&mut self, picture: &dyn Fn(&mut Renderer)) -> Vec<Layer> {
        let last = self.renderer.layers().to_vec();
        self.renderer.reset(whole());
        picture(&mut self.renderer);
        last
    }

    fn draw(&mut self, parts: &[Rectangle]) {
        let size = Size::new(self.pixels.width(), self.pixels.height());
        let mut mask = Mask::new(size.width, size.height).unwrap();
        let viewport = Viewport::with_physical_size(size, self.scale);
        let pixels: &mut PixmapMut = &mut self.pixels.as_mut();
        self.renderer
            .draw(pixels, &mut mask, &viewport, parts, Color::WHITE);
    }
}

fn whole() -> Rectangle {
    Rectangle::with_size(Size::new(SIZE.width as f32, SIZE.height as f32))
}

/// Draws the pictures one after the other, as a window does, and checks each one against a drawing
/// of all of it. It does so at each scale that screens have.
fn check(name: &str, pictures: &[&dyn Fn(&mut Renderer)]) {
    for scale in [1.0, 1.25, 1.5, 2.0] {
        check_at(scale, name, pictures);
    }
}

fn check_at(scale: f32, name: &str, pictures: &[&dyn Fn(&mut Renderer)]) {
    let (mut window, mut fresh) = (Window::new(scale), Window::new(scale));
    let across = window.pixels.width() as usize;
    for (at, picture) in pictures.iter().enumerate() {
        let last = window.next(picture);
        let parts = if at == 0 {
            vec![whole()]
        } else {
            changed_parts(&last, window.renderer.layers(), whole())
        };
        window.draw(&parts);
        fresh.next(picture);
        fresh.draw(&[whole()]);
        let wrong: Vec<(usize, usize)> = (window.pixels.pixels().iter())
            .zip(fresh.pixels.pixels())
            .enumerate()
            .filter(|(_, (one, other))| one != other)
            .map(|(pixel, _)| (pixel % across, pixel / across))
            .collect();
        assert!(
            wrong.is_empty(),
            "{name}, picture {at}, scale {scale}: {} pixels differ, first at {:?}",
            wrong.len(),
            wrong[0]
        );
    }
}

fn square(renderer: &mut Renderer, x: f32, y: f32, side: f32, color: Color) {
    let quad = Quad {
        bounds: Rectangle::new(Point::new(x, y), Size::new(side, side)),
        ..Quad::default()
    };
    renderer.fill_quad(quad, color);
}

/// A card with a shadow, which is 100 pixels wide and high.
fn card(renderer: &mut Renderer, x: f32, y: f32) {
    let quad = Quad {
        bounds: Rectangle::new(Point::new(x, y), Size::new(100.0, 100.0)),
        shadow: Shadow {
            color: Color::from_rgba(0.0, 0.0, 0.0, 0.5),
            offset: Vector::new(0.0, 4.0),
            blur_radius: 16.0,
        },
        ..Quad::default()
    };
    renderer.fill_quad(quad, Color::WHITE);
}

const RED: Color = Color::from_rgb(1.0, 0.0, 0.0);
const BLUE: Color = Color::from_rgb(0.0, 0.0, 1.0);

/// A square under a card changes its color. The part of the window that changed is in the card, over
/// its edge, only over its shadow, or around the card but not around all of its shadow.
#[test]
fn a_change_under_a_card_keeps_its_shadow() {
    let squares = [
        ("in the card", 140.0, 20.0),
        ("over its edge", 190.0, 20.0),
        ("over its shadow", 205.0, 5.0),
        ("around it", 95.0, 110.0),
    ];
    for (name, corner, side) in squares {
        let picture = |color| {
            move |renderer: &mut Renderer| {
                square(renderer, corner, corner, side, color);
                card(renderer, 100.0, 100.0);
            }
        };
        let (red, blue) = (picture(RED), picture(BLUE));
        check(name, &[&red, &blue, &red, &blue]);
    }
}

#[test]
fn a_card_that_moves_or_closes_takes_its_shadow_with_it() {
    let at = |x| move |renderer: &mut Renderer| card(renderer, x, 100.0);
    check("move", &[&at(60.0), &at(200.0)]);
    let none = |_: &mut Renderer| {};
    check("close", &[&at(60.0), &none]);
}

fn label(content: &str, align_x: Alignment, align_y: Vertical) -> Text {
    Text {
        content: content.to_owned(),
        position: Point::new(200.0, 150.0),
        align_x,
        align_y,
        ..Text::default()
    }
}

/// A label in a canvas can be on each side of its position.
#[test]
fn a_new_label_leaves_nothing_of_the_last_one() {
    for align_x in [Alignment::Left, Alignment::Center, Alignment::Right] {
        for align_y in [Vertical::Top, Vertical::Center, Vertical::Bottom] {
            let picture = |content: &'static str| {
                move |renderer: &mut Renderer| {
                    let mut frame = Frame::with_bounds(renderer, whole());
                    frame.fill_text(label(content, align_x, align_y));
                    renderer.draw_geometry(frame.into_geometry());
                }
            };
            let name = format!("{align_x:?} {align_y:?}");
            check(&name, &[&picture("33,947,180"), &picture("120")]);
        }
    }
}

/// A canvas can move with the same labels, as below a track that gets higher.
#[test]
fn a_canvas_that_moves_takes_its_labels_with_it() {
    let cache = Cache::new();
    let text = label("chr11", Alignment::Left, Vertical::Top);
    let moved = |y: f32, cached: bool| {
        let (cache, text) = (&cache, &text);
        move |renderer: &mut Renderer| {
            let geometry = if cached {
                cache.draw(renderer, whole().size(), |frame| {
                    frame.fill_text(text.clone());
                })
            } else {
                let mut frame = Frame::with_bounds(renderer, whole());
                frame.fill_text(text.clone());
                frame.into_geometry()
            };
            renderer.with_translation(Vector::new(0.0, y), |renderer| {
                renderer.draw_geometry(geometry);
            });
        }
    };
    check("live", &[&moved(0.0, false), &moved(60.0, false)]);
    check("cached", &[&moved(0.0, true), &moved(60.0, true)]);
}

/// Bars around a circle, as the circular view has them. The bar of the number has another color.
fn ring(renderer: &mut Renderer, chosen: Option<usize>) {
    let mut frame = Frame::with_bounds(renderer, whole());
    for bar in 0..720 {
        let turn = (bar as f32 / 2.0).to_radians();
        let at = |radius: f32| Point::new(200.0 + radius * turn.cos(), 150.0 + radius * turn.sin());
        let color = if chosen == Some(bar) { BLUE } else { RED };
        let stroke = Stroke::default().with_color(color);
        frame.stroke(&Path::line(at(100.0), at(130.0)), stroke);
    }
    renderer.draw_geometry(frame.into_geometry());
}

/// Each part of the window that changed costs a drawing of all shapes in it. So the parts of a
/// canvas are few, and they are only where a shape changed.
#[test]
fn a_canvas_of_many_shapes_changes_in_few_parts() {
    let changed = |first: Option<usize>, second: Option<usize>| {
        let mut window = Window::new(1.0);
        window.next(&|renderer| ring(renderer, first));
        let last = window.next(&|renderer| ring(renderer, second));
        let parts = changed_parts(&last, window.renderer.layers(), whole());
        let area: f32 = parts.iter().map(|part| part.width * part.height).sum();
        (parts.len(), area / (SIZE.width * SIZE.height) as f32)
    };
    assert_eq!(changed(Some(3), Some(3)).0, 0);
    let (count, area) = changed(None, Some(3));
    assert!(count == 1 && area < 0.02, "{count} {area}");
    let (count, area) = changed(Some(3), Some(363));
    assert!(count <= 2 && area < 0.04, "{count} {area}");
    let mut window = Window::new(1.0);
    window.next(&|renderer| ring(renderer, None));
    let last = window.next(&|renderer| {
        renderer.with_translation(Vector::new(1.0, 0.0), |renderer| ring(renderer, None));
    });
    let parts = changed_parts(&last, window.renderer.layers(), whole());
    let area: f32 = parts.iter().map(|part| part.width * part.height).sum();
    assert!(parts.len() < 5 && area < 1.2 * 400.0 * 300.0, "{parts:?}");
    let pictures = [None, Some(3), Some(363), None];
    let pictures = pictures.map(|bar| move |renderer: &mut Renderer| ring(renderer, bar));
    check(
        "ring",
        &[&pictures[0], &pictures[1], &pictures[2], &pictures[3]],
    );
}

/// A flat line has no height of its own, only the width of its stroke.
#[test]
fn a_flat_line_shows_when_it_comes_and_leaves_nothing_when_it_goes() {
    let line = |width: f32| {
        move |renderer: &mut Renderer| {
            let mut frame = Frame::with_bounds(renderer, whole());
            let path = Path::line(Point::new(50.0, 100.5), Point::new(350.0, 100.5));
            frame.stroke(&path, Stroke::default().with_width(width).with_color(RED));
            renderer.draw_geometry(frame.into_geometry());
        }
    };
    let none = |_: &mut Renderer| {};
    check("thin", &[&none, &line(1.0), &none]);
    check("thick", &[&none, &line(12.0), &line(3.0), &none]);
}
