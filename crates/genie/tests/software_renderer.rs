//! Without a graphics card, iced draws only the parts of the window that changed. The window must
//! then look the same as when iced draws all of it.

use std::borrow::Cow;

use iced::advanced::Renderer as _;
use iced::advanced::graphics::{Viewport, damage, text};
use iced::advanced::renderer::Quad;
use iced::alignment::Vertical;
use iced::widget::canvas::{Cache, Frame, Text};
use iced::widget::text::Alignment;
use iced::{Color, Font, Pixels, Point, Rectangle, Shadow, Size, Vector};
use iced_tiny_skia::graphics::geometry::Renderer as _;
use iced_tiny_skia::{Layer, Renderer};
use tiny_skia::{Mask, Pixmap, PixmapMut};

const SIZE: Size<u32> = Size::new(400, 300);
const FONT: &[u8] = include_bytes!("../assets/fonts/Inter-Regular.ttf");

struct Window {
    renderer: Renderer,
    pixels: Pixmap,
}

impl Window {
    fn new() -> Self {
        let mut fonts = text::font_system().write().unwrap();
        fonts.load_font(Cow::Borrowed(FONT));
        Self {
            renderer: Renderer::new(Font::with_name("Inter"), Pixels(16.0)),
            pixels: Pixmap::new(SIZE.width, SIZE.height).unwrap(),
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
        let mut mask = Mask::new(SIZE.width, SIZE.height).unwrap();
        let viewport = Viewport::with_physical_size(SIZE, 1.0);
        let pixels: &mut PixmapMut = &mut self.pixels.as_mut();
        self.renderer
            .draw(pixels, &mut mask, &viewport, parts, Color::WHITE);
    }
}

fn whole() -> Rectangle {
    Rectangle::with_size(Size::new(SIZE.width as f32, SIZE.height as f32))
}

/// Draws the pictures one after the other, as a window does, and checks each one against a drawing
/// of all of it.
fn check(name: &str, pictures: &[&dyn Fn(&mut Renderer)]) {
    let (mut window, mut fresh) = (Window::new(), Window::new());
    for (at, picture) in pictures.iter().enumerate() {
        let last = window.next(picture);
        let parts = if at == 0 {
            vec![whole()]
        } else {
            let layers = window.renderer.layers();
            let changed = damage::diff(&last, layers, |layer| vec![layer.bounds], Layer::damage);
            damage::group(changed, whole())
        };
        window.draw(&parts);
        fresh.next(picture);
        fresh.draw(&[whole()]);
        let wrong: Vec<(usize, usize)> = (window.pixels.pixels().iter())
            .zip(fresh.pixels.pixels())
            .enumerate()
            .filter(|(_, (one, other))| one != other)
            .map(|(pixel, _)| (pixel % SIZE.width as usize, pixel / SIZE.width as usize))
            .collect();
        assert!(
            wrong.is_empty(),
            "{name}, picture {at}: {} pixels differ, first at {:?}",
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
