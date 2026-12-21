//! Pictures that genie-render gives as marks. The app draws them with iced for PNG files, so a
//! PNG file shows the same page as the SVG file.

use genie_render::scene::Align;
use genie_render::svg::{Mark, Picture};
use iced::advanced::Renderer as _;
use iced::advanced::graphics::geometry::Renderer as _;
use iced::advanced::layout::{self, Layout};
use iced::advanced::renderer::{self, Quad};
use iced::advanced::text::{self, Renderer as _, Text};
use iced::advanced::widget::{Tree, Widget};
use iced::widget::canvas::{Frame, LineCap, LineJoin, Path, Stroke};
use iced::{
    Border, Element, Length, Pixels, Point, Rectangle, Renderer, Size, Theme, alignment, mouse,
};

use crate::export::on_pixels;
use crate::svg;
use crate::theme::ice;

/// A widget that draws a picture in its size.
pub struct Drawing<'a> {
    picture: &'a Picture,
}

impl<'a> Drawing<'a> {
    pub fn new(picture: &'a Picture) -> Self {
        Self { picture }
    }
}

impl<Message> Widget<Message, Theme, Renderer> for Drawing<'_> {
    fn size(&self) -> Size<Length> {
        Size::new(
            Length::Fixed(self.picture.width),
            Length::Fixed(self.picture.height),
        )
    }

    fn layout(
        &mut self,
        _tree: &mut Tree,
        _renderer: &Renderer,
        limits: &layout::Limits,
    ) -> layout::Node {
        layout::atomic(limits, self.picture.width, self.picture.height)
    }

    fn draw(
        &self,
        _tree: &Tree,
        renderer: &mut Renderer,
        _theme: &Theme,
        _style: &renderer::Style,
        layout: Layout<'_>,
        _cursor: mouse::Cursor,
        _viewport: &Rectangle,
    ) {
        let bounds = layout.bounds();
        renderer.with_layer(bounds, |renderer| {
            let quad = Quad {
                bounds,
                ..Quad::default()
            };
            renderer.fill_quad(quad, ice(self.picture.background));
        });
        draw(renderer, bounds, bounds, &self.picture.marks);
    }
}

impl<'a, Message: 'a> From<Drawing<'a>> for Element<'a, Message> {
    fn from(drawing: Drawing<'a>) -> Self {
        Element::new(drawing)
    }
}

/// Draws marks inside a clip. The page is the area of the whole picture. Each run of marks
/// between clips has a layer of its own, so a later run shows over an earlier one as in SVG. In
/// one layer, iced draws text over shapes. So the background of a label starts a new run when it
/// covers text of the run.
fn draw(renderer: &mut Renderer, page: Rectangle, clip: Rectangle, marks: &[Mark]) {
    let mut rest = marks;
    while let Some(first) = rest.first() {
        if let Mark::Clip((x, y, width, height)) = *first {
            let end = closing(rest);
            let area = Rectangle::new(Point::new(page.x + x, page.y + y), Size::new(width, height));
            if let Some(inner) = clip.intersection(&area) {
                draw(renderer, page, inner, &rest[1..end]);
            }
            rest = rest.get(end + 1..).unwrap_or_default();
        } else {
            let end = (0..rest.len())
                .find(|&place| {
                    matches!(rest[place], Mark::Clip(_))
                        || covers_text(&rest[place], &rest[..place])
                })
                .unwrap_or(rest.len());
            renderer.with_layer(clip, |renderer| run(renderer, page, clip, &rest[..end]));
            rest = &rest[end..];
        }
    }
}

/// True for the background of a label over one of these texts. Backgrounds are the only boxes
/// with round corners.
fn covers_text(mark: &Mark, before: &[Mark]) -> bool {
    let Mark::Rect {
        area: (x, y, width, height),
        radius,
        ..
    } = *mark
    else {
        return false;
    };
    let covers = |before: &Mark| {
        let Mark::Text {
            at,
            content,
            size,
            align,
            ..
        } = before
        else {
            return false;
        };
        // No letter is wider than the size of its text.
        let reach = content.chars().count() as f32 * size;
        let start = match align {
            Align::Start => at.0,
            Align::Center => at.0 - reach / 2.0,
            Align::End => at.0 - reach,
        };
        let (across, down) = (
            start < x + width && x < start + reach,
            (at.1 - y - height / 2.0).abs(),
        );
        across && down < f32::midpoint(height, *size)
    };
    radius > 0.0 && before.iter().any(covers)
}

/// The place of the `Unclip` that ends the clip at the start of the marks. It is the end of the
/// marks when no `Unclip` ends the clip.
fn closing(marks: &[Mark]) -> usize {
    let mut depth = 0_usize;
    for (place, mark) in marks.iter().enumerate() {
        match mark {
            Mark::Clip(_) => depth += 1,
            Mark::Unclip => {
                depth = depth.saturating_sub(1);
                if depth == 0 {
                    return place;
                }
            }
            _ => {}
        }
    }
    marks.len()
}

/// Draws a run of marks without clips in the current layer.
fn run(renderer: &mut Renderer, page: Rectangle, clip: Rectangle, marks: &[Mark]) {
    let at = |(x, y): (f32, f32)| Point::new(page.x + x, page.y + y);
    let mut shapes: Option<Frame> = None;
    for mark in marks {
        match mark {
            Mark::Rect {
                area: (x, y, width, height),
                radius,
                color,
            } => {
                let area = Rectangle::new(at((*x, *y)), Size::new(*width, *height));
                let quad = Quad {
                    bounds: on_pixels(renderer, area),
                    border: Border::default().rounded(*radius),
                    ..Quad::default()
                };
                renderer.fill_quad(quad, ice(*color));
            }
            Mark::Text {
                at: point,
                content,
                size,
                face,
                color,
                align,
            } => {
                let text = Text {
                    content: content.clone(),
                    bounds: crate::scene::one_line(page.height),
                    size: Pixels(*size),
                    line_height: text::LineHeight::Relative(1.0),
                    font: svg::font(*face),
                    align_x: match align {
                        Align::Start => text::Alignment::Left,
                        Align::Center => text::Alignment::Center,
                        Align::End => text::Alignment::Right,
                    },
                    align_y: alignment::Vertical::Center,
                    shaping: text::Shaping::Basic,
                    wrapping: text::Wrapping::None,
                };
                renderer.fill_text(text, at(*point), ice(*color), clip);
            }
            Mark::Polygon { points, color } => {
                let frame = shapes.get_or_insert_with(|| Frame::with_bounds(renderer, clip));
                frame.fill(&path(points, at, true), ice(*color));
            }
            Mark::Stroke {
                points,
                color,
                width,
            } => {
                let frame = shapes.get_or_insert_with(|| Frame::with_bounds(renderer, clip));
                let stroke = Stroke::default()
                    .with_color(ice(*color))
                    .with_width(*width)
                    .with_line_cap(LineCap::Round)
                    .with_line_join(LineJoin::Round);
                frame.stroke(&path(points, at, false), stroke);
            }
            Mark::Clip(_) | Mark::Unclip => {}
        }
    }
    if let Some(frame) = shapes {
        renderer.draw_geometry(frame.into_geometry());
    }
}

/// A path through points. A closed path goes back to its first point.
fn path(points: &[(f32, f32)], at: impl Fn((f32, f32)) -> Point, closed: bool) -> Path {
    Path::new(|builder| {
        if let Some((first, rest)) = points.split_first() {
            builder.move_to(at(*first));
            for point in rest {
                builder.line_to(at(*point));
            }
            if closed {
                builder.close();
            }
        }
    })
}

#[cfg(test)]
mod tests {
    use genie_render::palette::Rgba;
    use genie_render::svg::{Mark, Picture};
    use iced::Element;

    use super::Drawing;
    use crate::export::{self, Image};
    use crate::theme;

    const WHITE: Rgba = Rgba::hex(0xFF_FF_FF, 1.0);
    const BLACK: Rgba = Rgba::hex(0x00_00_00, 1.0);
    const RED: Rgba = Rgba::hex(0xD5_5E_00, 1.0);

    fn image(marks: Vec<Mark>) -> Image {
        let picture = Picture {
            width: 20.0,
            height: 10.0,
            background: WHITE,
            marks,
        };
        let element: Element<'_, ()> = Drawing::new(&picture).into();
        export::render(element, 20.0, &theme::light()).unwrap()
    }

    /// The color of a pixel of an image, from its top left corner.
    fn pixel(image: &Image, x: u32, y: u32) -> [u8; 3] {
        let at = 4 * (y * image.width + x) as usize;
        [image.rgba[at], image.rgba[at + 1], image.rgba[at + 2]]
    }

    fn rect(area: (f32, f32, f32, f32), color: Rgba) -> Mark {
        Mark::Rect {
            area,
            radius: 0.0,
            color,
        }
    }

    #[test]
    fn marks_show_at_twice_the_size_inside_their_clips() {
        let image = image(vec![
            Mark::Clip((0.0, 0.0, 10.0, 10.0)),
            rect((0.0, 0.0, 20.0, 10.0), BLACK),
            Mark::Unclip,
        ]);
        assert_eq!((image.width, image.height), (40, 20));
        assert_eq!(pixel(&image, 10, 10), [0, 0, 0]);
        assert_eq!(pixel(&image, 30, 10), [255, 255, 255]);
    }

    #[test]
    fn later_marks_show_over_clipped_marks() {
        let image = image(vec![
            Mark::Clip((0.0, 0.0, 20.0, 10.0)),
            rect((0.0, 0.0, 20.0, 10.0), BLACK),
            Mark::Unclip,
            rect((0.0, 0.0, 5.0, 10.0), RED),
        ]);
        assert_eq!(pixel(&image, 4, 10), [0xD5, 0x5E, 0x00]);
        assert_eq!(pixel(&image, 30, 10), [0, 0, 0]);
    }

    /// Two boxes that meet inside a pixel have no light line between them.
    #[test]
    fn boxes_that_meet_have_no_line_between_them() {
        let image = image(vec![
            rect((0.0, 0.0, 7.3, 10.0), BLACK),
            rect((7.3, 0.0, 12.7, 10.0), BLACK),
        ]);
        assert!((0..40).all(|x| pixel(&image, x, 10) == [0, 0, 0]));
    }

    /// The background of a label covers the text under it, as in the SVG picture.
    #[test]
    fn later_boxes_cover_the_text_under_them() {
        crate::font::load();
        let text = |x: f32| Mark::Text {
            at: (x, 5.0),
            content: "WW".to_owned(),
            size: 9.0,
            face: genie_render::svg::Face::MonoStrong,
            color: BLACK,
            align: genie_render::scene::Align::Center,
        };
        let chip = |area| Mark::Rect {
            area,
            radius: 3.0,
            color: RED,
        };
        let dark = |marks| {
            let image = image(marks);
            image.rgba.chunks(4).any(|pixel| pixel[0] < 100)
        };
        assert!(dark(vec![text(10.0)]));
        assert!(!dark(vec![text(10.0), chip((0.0, 0.0, 20.0, 10.0))]));
        // A text of the label stays over its background.
        assert!(dark(vec![chip((0.0, 0.0, 20.0, 10.0)), text(10.0)]));
        // The second label covers the first one.
        let labels = vec![
            text(10.0),
            chip((0.0, 0.0, 20.0, 10.0)),
            text(10.0),
            chip((0.0, 0.0, 20.0, 10.0)),
        ];
        assert!(!dark(labels));
    }

    /// A text that is wider than the page stays on one line, as in the SVG picture and in the web
    /// viewer. The edges of the page cut it.
    #[test]
    fn long_text_stays_on_one_line() {
        crate::font::load();
        let picture = Picture {
            width: 100.0,
            height: 40.0,
            background: WHITE,
            marks: vec![Mark::Text {
                at: (50.0, 10.0),
                content: "one two three four five six seven eight nine ten".to_owned(),
                size: 12.0,
                face: genie_render::svg::Face::Ui,
                color: BLACK,
                align: genie_render::scene::Align::Center,
            }],
        };
        let element: Element<'_, ()> = Drawing::new(&picture).into();
        let image = export::render(element, 100.0, &theme::light()).unwrap();
        let under = (36..image.height)
            .flat_map(|y| (0..image.width).map(move |x| (x, y)))
            .filter(|&(x, y)| pixel(&image, x, y)[0] < 200)
            .count();
        assert_eq!(under, 0);
    }

    #[test]
    fn strokes_and_shapes_draw_over_rects() {
        let image = image(vec![
            rect((0.0, 0.0, 20.0, 10.0), BLACK),
            Mark::Polygon {
                points: vec![(10.0, 0.0), (20.0, 0.0), (20.0, 10.0), (10.0, 10.0)],
                color: RED,
            },
            Mark::Stroke {
                points: vec![(0.0, 5.0), (8.0, 5.0)],
                color: WHITE,
                width: 2.0,
            },
        ]);
        assert_eq!(pixel(&image, 30, 10), [0xD5, 0x5E, 0x00]);
        assert_eq!(pixel(&image, 8, 10), [255, 255, 255]);
        assert_eq!(pixel(&image, 8, 2), [0, 0, 0]);
    }
}
