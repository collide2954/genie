//! An SVG writer for the pictures of genie. The figures of the app, the web viewer and genie-cli
//! write their pictures with it, so all of them look the same.

use std::fmt::Write as _;

use crate::palette::{self, Look, Rgba};
use crate::scene::{Align, CHIP, Font, Paint, Primitive, chip};

const UI: &str = "Inter, 'Segoe UI', Helvetica, Arial, sans-serif";
const MONO: &str = "'JetBrains Mono', Consolas, Menlo, monospace";
/// How far the baseline of a text is below its middle, as a part of its size.
const DROP: f32 = 0.36;
/// A box of this size or more shows its whole edges also in a copy of half the size.
const WIDE: f32 = 2.0;

/// A font of the text of a picture.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Face {
    Ui,
    UiStrong,
    Mono,
    MonoStrong,
}

impl Face {
    /// The faces, in the order of their numbers.
    const ALL: [Self; 4] = [Self::Ui, Self::UiStrong, Self::Mono, Self::MonoStrong];

    fn attributes(self) -> (&'static str, &'static str) {
        match self {
            Self::Ui => (UI, ""),
            Self::UiStrong => (UI, " font-weight=\"600\""),
            Self::Mono => (MONO, ""),
            Self::MonoStrong => (MONO, " font-weight=\"700\""),
        }
    }

    /// The family and the weight of the font of the face.
    fn font(self) -> (&'static str, u16) {
        match self {
            Self::Ui => ("Inter", 400),
            Self::UiStrong => ("Inter", 600),
            Self::Mono => ("JetBrains Mono", 400),
            Self::MonoStrong => ("JetBrains Mono", 700),
        }
    }

    fn number(self) -> usize {
        self as usize
    }
}

impl From<Font> for Face {
    fn from(font: Font) -> Self {
        match font {
            Font::Ui => Self::Ui,
            Font::Mono => Self::Mono,
            Font::MonoStrong => Self::MonoStrong,
        }
    }
}

/// A part of a line of text, with its words, face, color and size.
pub type Part<'a> = (&'a str, Face, Rgba, f32);

/// Gives the width in pixels of a text at a size in a face. The app measures with its fonts, and
/// the web viewer asks the browser.
pub type Measure = fn(&str, f32, Face) -> f32;

/// Gives the WOFF file of the font of a face. A picture can hold the fonts of its text, so other
/// programs show the text in the fonts of genie.
pub type Fonts = fn(Face) -> &'static [u8];

/// A step of the drawing of a picture. Programs that cannot show SVG draw the marks of a picture
/// in their order.
#[derive(Debug, Clone, PartialEq)]
pub enum Mark {
    /// A rectangle. The radius rounds its corners, and it is 0 for square corners.
    Rect {
        area: (f32, f32, f32, f32),
        radius: f32,
        color: Rgba,
    },
    /// A line of text. The point is at the middle of its height, and at its start, middle or end
    /// by the align.
    Text {
        at: (f32, f32),
        content: String,
        size: f32,
        face: Face,
        color: Rgba,
        align: Align,
    },
    /// A filled shape with corners at the points.
    Polygon {
        points: Vec<(f32, f32)>,
        color: Rgba,
    },
    /// A line through the points, with round ends and joins.
    Stroke {
        points: Vec<(f32, f32)>,
        color: Rgba,
        width: f32,
    },
    /// The marks up to the next `Unclip` show only in this area.
    Clip((f32, f32, f32, f32)),
    Unclip,
}

/// A picture as marks, with its size and the color under them.
#[derive(Debug, Clone, PartialEq)]
pub struct Picture {
    pub width: f32,
    pub height: f32,
    pub background: Rgba,
    pub marks: Vec<Mark>,
}

pub struct Svg {
    width: f32,
    body: String,
    clips: usize,
    measure: Measure,
    /// The faces that the text uses, by their numbers.
    faces: [bool; 4],
    /// The marks of the picture, when the writer records them.
    marks: Option<Vec<Mark>>,
}

impl Svg {
    pub fn new(width: f32, measure: Measure) -> Self {
        Self {
            width,
            body: String::new(),
            clips: 0,
            measure,
            faces: [false; 4],
            marks: None,
        }
    }

    /// Records the marks of the picture from now on, for its picture.
    pub fn record(&mut self) {
        self.marks.get_or_insert_with(Vec::new);
    }

    /// Records a mark if the writer records marks.
    fn mark(&mut self, make: impl FnOnce() -> Mark) {
        if let Some(marks) = &mut self.marks {
            marks.push(make());
        }
    }

    /// The width in pixels of a text at a size in a face.
    pub fn text_width(&self, content: &str, size: f32, face: Face) -> f32 {
        (self.measure)(content, size, face)
    }

    pub fn clip(&mut self, (x, y, width, height): (f32, f32, f32, f32)) {
        self.mark(|| Mark::Clip((x, y, width, height)));
        self.clips += 1;
        let id = self.clips;
        let _ = writeln!(
            self.body,
            "<clipPath id=\"c{id}\"><rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\"/></clipPath>\n<g clip-path=\"url(#c{id})\">",
            number(x),
            number(y),
            number(width),
            number(height)
        );
    }

    pub fn unclip(&mut self) {
        self.mark(|| Mark::Unclip);
        self.body.push_str("</g>\n");
    }

    /// Starts a group of boxes that viewers draw with their edges on whole pixels, or ends it.
    fn crisp(&mut self, start: bool) {
        self.body.push_str(if start {
            "<g shape-rendering=\"crispEdges\">\n"
        } else {
            "</g>\n"
        });
    }

    pub fn rect(&mut self, x: f32, y: f32, width: f32, height: f32, color: Rgba) {
        self.mark(|| Mark::Rect {
            area: (x, y, width, height),
            radius: 0.0,
            color,
        });
        let _ = writeln!(
            self.body,
            "<rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\"{}/>",
            number(x),
            number(y),
            number(width),
            number(height),
            fill(color)
        );
    }

    pub fn rounded(
        &mut self,
        (x, y, width, height): (f32, f32, f32, f32),
        radius: f32,
        color: Rgba,
    ) {
        self.mark(|| Mark::Rect {
            area: (x, y, width, height),
            radius,
            color,
        });
        let _ = writeln!(
            self.body,
            "<rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\" rx=\"{}\"{}/>",
            number(x),
            number(y),
            number(width),
            number(height),
            number(radius),
            fill(color)
        );
    }

    /// A line of parts on one baseline. The baseline is that of the size of the line.
    pub fn spans(&mut self, (x, center): (f32, f32), size: f32, parts: &[Part], gap: f32) {
        if self.marks.is_some() {
            let mut at = x;
            for (content, face, color, part) in parts {
                let middle = center + DROP * (size - part);
                self.mark(|| Mark::Text {
                    at: (at, middle),
                    content: (*content).to_owned(),
                    size: *part,
                    face: *face,
                    color: *color,
                    align: Align::Start,
                });
                at += self.text_width(content, *part, *face) + gap;
            }
        }
        let _ = write!(
            self.body,
            "<text x=\"{}\" y=\"{}\" font-size=\"{}\">",
            number(x),
            number(center + DROP * size),
            number(size)
        );
        for (index, (content, face, color, part)) in parts.iter().enumerate() {
            self.faces[face.number()] = true;
            let shift = if index == 0 {
                String::new()
            } else {
                format!(" dx=\"{}\"", number(gap))
            };
            let (family, weight) = face.attributes();
            let _ = write!(
                self.body,
                "<tspan{shift} font-family=\"{family}\" font-size=\"{}\"{weight}{}>{}</tspan>",
                number(*part),
                fill(*color),
                escape(content)
            );
        }
        self.body.push_str("</text>\n");
    }

    pub fn text(
        &mut self,
        (x, center): (f32, f32),
        content: &str,
        size: f32,
        face: Face,
        color: Rgba,
        align: Align,
    ) {
        self.mark(|| Mark::Text {
            at: (x, center),
            content: content.to_owned(),
            size,
            face,
            color,
            align,
        });
        self.faces[face.number()] = true;
        let (family, weight) = face.attributes();
        let anchor = match align {
            Align::Start => "",
            Align::Center => " text-anchor=\"middle\"",
            Align::End => " text-anchor=\"end\"",
        };
        let _ = writeln!(
            self.body,
            "<text x=\"{}\" y=\"{}\" font-family=\"{family}\" font-size=\"{}\"{weight}{anchor}{}>{}</text>",
            number(x),
            number(center + DROP * size),
            number(size),
            fill(color),
            escape(content)
        );
    }

    /// A filled shape with corners at the points, in their order.
    pub fn polygon(&mut self, points: &[(f32, f32)], color: Rgba) {
        self.mark(|| Mark::Polygon {
            points: points.to_vec(),
            color,
        });
        let points: Vec<String> = points
            .iter()
            .map(|(x, y)| format!("{},{}", number(*x), number(*y)))
            .collect();
        let _ = writeln!(
            self.body,
            "<polygon points=\"{}\"{}/>",
            points.join(" "),
            fill(color)
        );
    }

    pub fn stroke(&mut self, points: &[(f32, f32)], color: Rgba, width: f32) {
        self.mark(|| Mark::Stroke {
            points: points.to_vec(),
            color,
            width,
        });
        let points: Vec<String> = points
            .iter()
            .map(|(x, y)| format!("{},{}", number(*x), number(*y)))
            .collect();
        let [red, green, blue] = color.to_rgb8();
        let opacity = if color.a < 1.0 {
            format!(" stroke-opacity=\"{}\"", number(color.a))
        } else {
            String::new()
        };
        let _ = writeln!(
            self.body,
            "<polyline points=\"{}\" fill=\"none\" stroke=\"#{red:02x}{green:02x}{blue:02x}\"{opacity} stroke-width=\"{}\" stroke-linecap=\"round\" stroke-linejoin=\"round\"/>",
            points.join(" "),
            number(width)
        );
    }

    pub fn finish(self, height: f32, background: Rgba) -> String {
        self.write(height, background, "")
    }

    /// The picture as marks, which end at this height. It has no marks when the writer does not
    /// record them.
    pub fn picture(self, height: f32, background: Rgba) -> Picture {
        Picture {
            width: self.width,
            height,
            background,
            marks: self.marks.unwrap_or_default(),
        }
    }

    /// The SVG text with the fonts of the faces that its text uses.
    pub fn finish_with_fonts(self, height: f32, background: Rgba, fonts: Fonts) -> String {
        let mut style = String::new();
        for face in Face::ALL
            .into_iter()
            .filter(|face| self.faces[face.number()])
        {
            let (family, weight) = face.font();
            let _ = write!(
                style,
                "@font-face{{font-family:\"{family}\";font-weight:{weight};src:url(data:font/woff;base64,{}) format(\"woff\")}}",
                base64(fonts(face))
            );
        }
        let defs = if style.is_empty() {
            style
        } else {
            format!("<defs><style>{style}</style></defs>\n")
        };
        self.write(height, background, &defs)
    }

    fn write(self, height: f32, background: Rgba, defs: &str) -> String {
        let (width, height) = (number(self.width), number(height));
        format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width}\" height=\"{height}\" viewBox=\"0 0 {width} {height}\">\n{defs}<rect width=\"100%\" height=\"100%\"{}/>\n{}</svg>\n",
            fill(background),
            self.body
        )
    }
}

/// The base64 text of bytes, as in RFC 4648.
pub fn base64(bytes: &[u8]) -> String {
    const LETTERS: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut text = String::with_capacity(bytes.len().div_ceil(3) * 4);
    for chunk in bytes.chunks(3) {
        let group = chunk
            .iter()
            .enumerate()
            .fold(0_u32, |group, (index, byte)| {
                group | (u32::from(*byte) << (16 - 8 * index))
            });
        for place in 0..4 {
            if place <= chunk.len() {
                let letter = (group >> (18 - 6 * place)) & 63;
                text.push(char::from(LETTERS[letter as usize]));
            } else {
                text.push('=');
            }
        }
    }
    text
}

/// The left, right, top and bottom edges of a box. None for other primitives.
fn edges(primitive: &Primitive) -> Option<[f32; 4]> {
    let Primitive::Rect {
        x,
        y,
        width,
        height,
        ..
    } = primitive
    else {
        return None;
    };
    Some([*x, x + width, *y, y + height])
}

/// True for two boxes that share an edge.
fn meet(one: [f32; 4], other: [f32; 4]) -> bool {
    let [left, right, top, bottom] = one;
    let near = |a: f32, b: f32| (a - b).abs() < 0.01;
    let beside = near(right, other[0]) || near(other[1], left);
    let stacked = near(bottom, other[2]) || near(other[3], top);
    (beside && top < other[3] && other[2] < bottom)
        || (stacked && left < other[1] && other[0] < right)
}

/// True for a box that viewers draw with its edges on whole pixels. With soft edges, two boxes
/// that meet inside a pixel have a light line between them. A thin box alone keeps its soft
/// edges, because a smaller copy of the picture can lose it.
fn is_crisp(primitives: &[Primitive], place: usize) -> bool {
    let Some(own) = edges(&primitives[place]) else {
        return false;
    };
    let [left, right, top, bottom] = own;
    let meets = |other: Option<&Primitive>| other.and_then(edges).is_some_and(|it| meet(own, it));
    (right - left).min(bottom - top) >= WIDE
        || meets(primitives.get(place + 1))
        || meets(place.checked_sub(1).map(|before| &primitives[before]))
}

/// Draws a label or a note with its background. Other primitives draw nothing here.
fn boxed(svg: &mut Svg, primitive: &Primitive, (left, top): (f32, f32), (tokens, data): Look) {
    let (x, y, content, size, align, tint, ink) = match primitive {
        Primitive::Label {
            x,
            y,
            content,
            size,
            align,
        } => (x, y, content, *size, *align, None, tokens.muted),
        Primitive::Note {
            x,
            y,
            content,
            size,
            align,
            hue,
        } => {
            let tint = hue.map(|hue| palette::color(Paint::Tint(hue), tokens, data));
            (x, y, content, *size, *align, tint, tokens.text)
        }
        _ => return,
    };
    let at = (left + x, top + y);
    let chip = chip(at, align, svg.text_width(content, size, Face::Ui), size);
    svg.rounded(chip, 3.0, tokens.canvas.scale_alpha(CHIP));
    if let Some(tint) = tint {
        svg.rounded(chip, 3.0, tint);
    }
    svg.text(at, content, size, Face::Ui, ink, align);
}

/// Writes primitives with their top left corner at a point.
pub fn draw(svg: &mut Svg, primitives: &[Primitive], (left, top): (f32, f32), look: Look) {
    let (tokens, data) = look;
    let color = |paint| palette::color(paint, tokens, data);
    let mut crisp = false;
    for (place, primitive) in primitives.iter().enumerate() {
        let wanted = is_crisp(primitives, place);
        if std::mem::replace(&mut crisp, wanted) != wanted {
            svg.crisp(wanted);
        }
        match primitive {
            Primitive::Rect {
                x,
                y,
                width,
                height,
                paint,
            } => svg.rect(left + x, top + y, *width, *height, color(*paint)),
            Primitive::Text {
                x,
                y,
                content,
                size,
                paint,
                font,
                align,
            } => svg.text(
                (left + x, top + y),
                content,
                *size,
                Face::from(*font),
                color(*paint),
                *align,
            ),
            Primitive::Chevron {
                x,
                y,
                size,
                forward,
                paint,
            } => {
                let reach = if *forward { size / 2.0 } else { -size / 2.0 };
                let (x, y) = (left + x, top + y);
                let points = [(x - reach, y - size), (x + reach, y), (x - reach, y + size)];
                svg.stroke(&points, color(*paint), 1.0);
            }
            Primitive::Label { .. } | Primitive::Note { .. } => {
                boxed(svg, primitive, (left, top), look);
            }
            Primitive::Arc {
                from,
                to,
                base,
                rise,
                width,
                paint,
            } => {
                let points: Vec<(f32, f32)> = Primitive::arc_points(*from, *to, *base, *rise)
                    .into_iter()
                    .map(|(x, y)| (left + x, top + y))
                    .collect();
                svg.stroke(&points, color(*paint), *width);
            }
            Primitive::Line {
                from,
                to,
                width,
                paint,
            } => {
                let points = [(left + from.0, top + from.1), (left + to.0, top + to.1)];
                svg.stroke(&points, color(*paint), *width);
            }
            Primitive::Ribbon { corners, paint } => {
                let points = corners.map(|(x, y)| (left + x, top + y));
                svg.polygon(&points, color(*paint));
            }
            Primitive::Path {
                points,
                width,
                paint,
            } => {
                let moved = points.iter().map(|(x, y)| (left + x, top + y));
                let points: Vec<(f32, f32)> = moved.collect();
                match width {
                    Some(width) => svg.stroke(&points, color(*paint), *width),
                    None => svg.polygon(&points, color(*paint)),
                }
            }
        }
    }
    if crisp {
        svg.crisp(false);
    }
}

fn number(value: f32) -> String {
    let text = format!("{value:.2}");
    let text = text.trim_end_matches('0').trim_end_matches('.');
    if text == "-0" { "0" } else { text }.to_owned()
}

fn fill(color: Rgba) -> String {
    let [red, green, blue] = color.to_rgb8();
    let mut text = format!(" fill=\"#{red:02x}{green:02x}{blue:02x}\"");
    if color.a < 1.0 {
        let _ = write!(text, " fill-opacity=\"{}\"", number(color.a));
    }
    text
}

fn escape(content: &str) -> String {
    content
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;

    use crate::palette::{self, Rgba};
    use crate::scene::{Align, Hue, Paint, Primitive};

    use super::{Face, Mark, Svg, base64, draw};

    const BLACK: Rgba = Rgba::hex(0x00_00_00, 1.0);
    const WHITE: Rgba = Rgba::hex(0xFF_FF_FF, 1.0);

    /// A width of a text that is near enough for tests.
    fn estimate(content: &str, size: f32, _: Face) -> f32 {
        content.chars().count() as f32 * size * 0.6
    }

    /// A font file for each face, with other bytes for each.
    fn woff(face: Face) -> &'static [u8] {
        match face {
            Face::Ui => b"ui",
            Face::UiStrong => b"strong",
            Face::Mono => b"mono",
            Face::MonoStrong => b"mono strong",
        }
    }

    #[test]
    fn pictures_hold_the_fonts_of_their_text() {
        let mut svg = Svg::new(100.0, estimate);
        let parts = [
            ("Title", Face::UiStrong, BLACK, 12.0),
            ("chr1:1-10", Face::Mono, BLACK, 11.0),
        ];
        svg.spans((8.0, 11.0), 11.0, &parts, 6.0);
        svg.text((1.0, 30.0), "BRCA1", 11.0, Face::Ui, BLACK, Align::Start);
        let text = svg.finish_with_fonts(40.0, WHITE, woff);
        let rule = |family: &str, weight: u16, data: &str| {
            format!(
                "@font-face{{font-family:\"{family}\";font-weight:{weight};src:url(data:font/woff;base64,{data}) format(\"woff\")}}"
            )
        };
        let style = format!(
            "<defs><style>{}{}{}</style></defs>",
            rule("Inter", 400, "dWk="),
            rule("Inter", 600, "c3Ryb25n"),
            rule("JetBrains Mono", 400, "bW9ubw=="),
        );
        assert!(text.contains(&style), "{text}");
        let empty = Svg::new(100.0, estimate).finish_with_fonts(10.0, WHITE, woff);
        assert!(!empty.contains("<defs>"), "{empty}");
    }

    #[test]
    fn pictures_keep_their_marks_in_order() {
        let mut svg = Svg::new(100.0, estimate);
        svg.record();
        svg.clip((0.0, 0.0, 50.0, 20.0));
        svg.rect(1.0, 2.0, 3.0, 4.0, BLACK);
        svg.unclip();
        svg.rounded((0.0, 0.0, 10.0, 13.0), 3.0, WHITE);
        let parts = [
            ("Title", Face::UiStrong, BLACK, 12.0),
            ("chr1", Face::Mono, WHITE, 11.0),
        ];
        svg.spans((8.0, 11.0), 11.0, &parts, 6.0);
        svg.text((5.0, 30.0), "A", 10.0, Face::Ui, BLACK, Align::Center);
        svg.stroke(&[(0.0, 0.0), (2.0, 3.0)], BLACK, 1.5);
        svg.polygon(&[(0.0, 0.0), (4.0, 0.0), (2.0, 3.0)], WHITE);
        let picture = svg.picture(40.0, WHITE);
        assert_eq!(
            (picture.width, picture.height, picture.background),
            (100.0, 40.0, WHITE)
        );
        let text = |at, content: &str, size, face, color, align| Mark::Text {
            at,
            content: content.to_owned(),
            size,
            face,
            color,
            align,
        };
        let title = estimate("Title", 12.0, Face::UiStrong);
        assert_eq!(
            picture.marks,
            [
                Mark::Clip((0.0, 0.0, 50.0, 20.0)),
                Mark::Rect {
                    area: (1.0, 2.0, 3.0, 4.0),
                    radius: 0.0,
                    color: BLACK
                },
                Mark::Unclip,
                Mark::Rect {
                    area: (0.0, 0.0, 10.0, 13.0),
                    radius: 3.0,
                    color: WHITE
                },
                text(
                    (8.0, 11.0 - 0.36),
                    "Title",
                    12.0,
                    Face::UiStrong,
                    BLACK,
                    Align::Start
                ),
                text(
                    (8.0 + title + 6.0, 11.0),
                    "chr1",
                    11.0,
                    Face::Mono,
                    WHITE,
                    Align::Start
                ),
                text((5.0, 30.0), "A", 10.0, Face::Ui, BLACK, Align::Center),
                Mark::Stroke {
                    points: vec![(0.0, 0.0), (2.0, 3.0)],
                    color: BLACK,
                    width: 1.5
                },
                Mark::Polygon {
                    points: vec![(0.0, 0.0), (4.0, 0.0), (2.0, 3.0)],
                    color: WHITE
                },
            ]
        );
        let mut plain = Svg::new(100.0, estimate);
        plain.rect(1.0, 2.0, 3.0, 4.0, BLACK);
        assert_eq!(plain.picture(10.0, WHITE).marks, []);
    }

    #[test]
    fn base64_has_four_letters_for_three_bytes() {
        let encoded: Vec<String> = ["", "f", "fo", "foo", "foobar"]
            .into_iter()
            .map(|text| base64(text.as_bytes()))
            .collect();
        assert_eq!(encoded, ["", "Zg==", "Zm8=", "Zm9v", "Zm9vYmFy"]);
        assert_eq!(base64(&[0xFB, 0xFF]), "+/8=");
    }

    #[test]
    fn shapes_and_text_become_svg_elements() {
        let mut svg = Svg::new(100.0, estimate);
        svg.rect(1.0, 2.0, 30.0, 4.5, Rgba::rgb8([0, 114, 178]));
        svg.rounded((0.0, 0.0, 10.0, 13.0), 3.0, WHITE.scale_alpha(0.85));
        svg.text(
            (8.0, 11.0),
            "a<b & \"c\"",
            11.0,
            Face::Ui,
            BLACK,
            Align::Start,
        );
        svg.text(
            (50.0, 5.0),
            "ACGT",
            10.0,
            Face::MonoStrong,
            BLACK,
            Align::Center,
        );
        svg.stroke(&[(0.0, 0.0), (2.0, 3.0), (0.0, 6.0)], BLACK, 1.0);
        svg.polygon(&[(0.0, 0.0), (4.0, 0.0), (6.0, 9.5), (1.0, 9.5)], BLACK);
        let text = svg.finish(40.0, WHITE);
        assert!(
            text.starts_with(
                "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"100\" height=\"40\" viewBox=\"0 0 100 40\">"
            ),
            "{text}"
        );
        assert!(
            text.contains("<rect x=\"1\" y=\"2\" width=\"30\" height=\"4.5\" fill=\"#0072b2\"/>"),
            "{text}"
        );
        assert!(text.contains("rx=\"3\""), "{text}");
        assert!(text.contains("fill-opacity=\"0.85\""), "{text}");
        assert!(
            text.contains(">a&lt;b &amp; &quot;c&quot;</text>"),
            "{text}"
        );
        assert!(text.contains("text-anchor=\"middle\""), "{text}");
        assert!(text.contains("font-weight=\"700\""), "{text}");
        assert!(text.contains("Inter"), "{text}");
        assert!(text.contains("JetBrains Mono"), "{text}");
        assert!(text.contains("<polyline points=\"0,0 2,3 0,6\""), "{text}");
        assert!(
            text.contains("<polygon points=\"0,0 4,0 6,9.5 1,9.5\" fill=\"#000000\"/>"),
            "{text}"
        );
        assert!(text.trim_end().ends_with("</svg>"), "{text}");
    }

    #[test]
    fn lines_of_parts_flow_in_one_text() {
        let mut svg = Svg::new(100.0, estimate);
        let parts = [
            ("Title", Face::UiStrong, BLACK, 12.0),
            ("ref.fa", Face::Ui, BLACK, 11.0),
            ("·", Face::Ui, WHITE, 11.0),
            ("chr1:1-10", Face::Mono, WHITE, 11.0),
        ];
        svg.spans((8.0, 11.0), 11.0, &parts, 6.0);
        let text = svg.finish(22.0, WHITE);
        assert_eq!(text.matches("<text ").count(), 1, "{text}");
        assert_eq!(text.matches("<tspan").count(), 4, "{text}");
        assert_eq!(text.matches("<tspan dx=\"6\"").count(), 3, "{text}");
        assert!(
            text.contains("font-size=\"12\" font-weight=\"600\""),
            "{text}"
        );
        assert!(text.contains(">chr1:1-10</tspan></text>"), "{text}");
    }

    #[test]
    fn primitives_keep_their_place_and_paint() {
        let mut svg = Svg::new(100.0, estimate);
        let primitives = [
            Primitive::Rect {
                x: 1.0,
                y: 2.0,
                width: 3.0,
                height: 4.0,
                paint: Paint::Hue(Hue::Blue),
            },
            Primitive::Chevron {
                x: 20.0,
                y: 5.0,
                size: 2.0,
                forward: true,
                paint: Paint::Hue(Hue::Blue),
            },
            Primitive::Label {
                x: 96.0,
                y: 6.0,
                content: Cow::Borrowed("0-9"),
                size: 10.0,
                align: Align::End,
            },
            Primitive::Label {
                x: 4.0,
                y: 30.0,
                content: Cow::Borrowed("Haplotype 1"),
                size: 10.0,
                align: Align::Start,
            },
        ];
        draw(&mut svg, &primitives, (0.0, 10.0), palette::look(false));
        let text = svg.finish(50.0, WHITE);
        assert!(
            text.contains("<rect x=\"1\" y=\"12\" width=\"3\" height=\"4\""),
            "{text}"
        );
        assert!(
            text.contains("<polyline points=\"19,13 21,15 19,17\""),
            "{text}"
        );
        assert!(text.contains(">0-9</text>"), "{text}");
        assert!(text.contains("text-anchor=\"end\""), "{text}");
        assert!(text.contains("<rect x=\"0\" y=\"33.5\""), "{text}");
        assert!(text.contains(">Haplotype 1</text>"), "{text}");
    }

    /// Boxes that meet have crisp edges, and so have large ones. A thin box alone and the other
    /// marks keep soft edges.
    #[test]
    fn boxes_that_meet_have_crisp_edges() {
        let rect = |x: f32, y: f32, width: f32, height: f32| Primitive::Rect {
            x,
            y,
            width,
            height,
            paint: Paint::Coverage,
        };
        let groups = |primitives: &[Primitive]| {
            let mut svg = Svg::new(100.0, estimate);
            draw(&mut svg, primitives, (0.0, 0.0), palette::look(false));
            let text = svg.finish(20.0, WHITE);
            assert_eq!(text.matches("<g").count(), text.matches("</g>").count());
            text.matches("<g shape-rendering=\"crispEdges\">").count()
        };
        let beside = [rect(0.0, 2.0, 1.07, 9.0), rect(1.07, 5.0, 1.07, 6.0)];
        assert_eq!(groups(&beside), 1);
        let stacked = [rect(3.0, 5.5, 1.0, 1.2), rect(3.0, 4.2, 1.0, 1.3)];
        assert_eq!(groups(&stacked), 1);
        assert_eq!(
            groups(&[rect(0.0, 2.0, 1.0, 9.0), rect(5.0, 2.0, 1.0, 9.0)]),
            0
        );
        assert_eq!(groups(&[rect(0.5, 2.5, 4.2, 9.0)]), 1);
        let line = Primitive::Line {
            from: (0.0, 1.0),
            to: (9.0, 4.0),
            width: 1.0,
            paint: Paint::Muted,
        };
        let mixed = [rect(0.5, 2.5, 4.2, 9.0), line, rect(8.5, 2.5, 4.2, 9.0)];
        assert_eq!(groups(&mixed), 2);
    }

    #[test]
    fn chips_are_as_wide_as_their_measured_text() {
        let mut svg = Svg::new(100.0, estimate);
        let label = Primitive::Label {
            x: 10.0,
            y: 10.0,
            content: Cow::Borrowed("ab"),
            size: 10.0,
            align: Align::Start,
        };
        draw(&mut svg, &[label], (0.0, 0.0), palette::look(false));
        let text = svg.finish(20.0, WHITE);
        assert!(
            text.contains("<rect x=\"6\" y=\"3.5\" width=\"20\" height=\"13\" rx=\"3\""),
            "{text}"
        );
    }

    /// The text of an added label is in the color of text, over a background with its own color.
    #[test]
    fn notes_have_a_background_in_their_color() {
        let drawn = |hue| {
            let mut svg = Svg::new(100.0, estimate);
            let note = Primitive::Note {
                x: 50.0,
                y: 10.0,
                content: Cow::Borrowed("ab"),
                size: 10.0,
                align: Align::Center,
                hue,
            };
            draw(&mut svg, &[note], (0.0, 0.0), palette::look(false));
            svg.finish(20.0, WHITE)
        };
        let chip = "<rect x=\"40\" y=\"3.5\" width=\"20\" height=\"13\" rx=\"3\"";
        assert_eq!(drawn(None).matches(chip).count(), 1);
        assert_eq!(drawn(Some(Hue::Green)).matches(chip).count(), 2);
    }

    #[test]
    fn arcs_become_curved_lines() {
        let mut svg = Svg::new(100.0, estimate);
        let primitives = [Primitive::Arc {
            from: 10.0,
            to: 50.0,
            base: 30.0,
            rise: 20.0,
            width: 2.0,
            paint: Paint::Muted,
        }];
        draw(&mut svg, &primitives, (0.0, 10.0), palette::look(false));
        let text = svg.finish(50.0, WHITE);
        assert!(text.contains("<polyline points=\"10,40 "), "{text}");
        assert!(text.contains(" 30,20 "), "{text}");
        assert!(text.contains(" 50,40\""), "{text}");
        assert!(text.contains("stroke-width=\"2\""), "{text}");
    }
}
