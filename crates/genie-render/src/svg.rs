//! An SVG writer for the pictures of genie. The figures of the app, the web viewer and genie-cli
//! write their pictures with it, so all of them look the same.

use std::fmt::Write as _;

use crate::palette::{self, Look, Rgba};
use crate::scene::{Align, CHIP, CHIP_LINE, CHIP_PADDING, Font, Primitive};

const UI: &str = "Inter, 'Segoe UI', Helvetica, Arial, sans-serif";
const MONO: &str = "'JetBrains Mono', Consolas, Menlo, monospace";
/// How far the baseline of a text is below its middle, as a part of its size.
const DROP: f32 = 0.36;

/// A font of the text of a picture.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Face {
    Ui,
    UiStrong,
    Mono,
    MonoStrong,
}

impl Face {
    fn attributes(self) -> (&'static str, &'static str) {
        match self {
            Self::Ui => (UI, ""),
            Self::UiStrong => (UI, " font-weight=\"600\""),
            Self::Mono => (MONO, ""),
            Self::MonoStrong => (MONO, " font-weight=\"700\""),
        }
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

pub struct Svg {
    width: f32,
    body: String,
    clips: usize,
    measure: Measure,
}

impl Svg {
    pub fn new(width: f32, measure: Measure) -> Self {
        Self {
            width,
            body: String::new(),
            clips: 0,
            measure,
        }
    }

    /// The width in pixels of a text at a size in a face.
    pub fn text_width(&self, content: &str, size: f32, face: Face) -> f32 {
        (self.measure)(content, size, face)
    }

    pub fn clip(&mut self, (x, y, width, height): (f32, f32, f32, f32)) {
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
        self.body.push_str("</g>\n");
    }

    pub fn rect(&mut self, x: f32, y: f32, width: f32, height: f32, color: Rgba) {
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
        let _ = write!(
            self.body,
            "<text x=\"{}\" y=\"{}\" font-size=\"{}\">",
            number(x),
            number(center + DROP * size),
            number(size)
        );
        for (index, (content, face, color, part)) in parts.iter().enumerate() {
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
        let (width, height) = (number(self.width), number(height));
        format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width}\" height=\"{height}\" viewBox=\"0 0 {width} {height}\">\n<rect width=\"100%\" height=\"100%\"{}/>\n{}</svg>\n",
            fill(background),
            self.body
        )
    }
}

/// Writes primitives with their top left corner at a point.
pub fn draw(svg: &mut Svg, primitives: &[Primitive], (left, top): (f32, f32), look: Look) {
    let (tokens, data) = look;
    let color = |paint| palette::color(paint, tokens, data);
    for primitive in primitives {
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
            Primitive::Label {
                x,
                y,
                content,
                size,
                align,
            } => {
                let width = svg.text_width(content, *size, Face::Ui);
                let height = (size * CHIP_LINE).round();
                let (x, y) = (left + x, top + y);
                let start = match align {
                    Align::Start => x,
                    Align::Center => x - width / 2.0,
                    Align::End => x - width,
                };
                let chip = (
                    start - CHIP_PADDING,
                    y - height / 2.0,
                    width + 2.0 * CHIP_PADDING,
                    height,
                );
                svg.rounded(chip, 3.0, tokens.canvas.scale_alpha(CHIP));
                svg.text((x, y), content, *size, Face::Ui, tokens.muted, *align);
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
        }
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

    use super::{Face, Svg, draw};

    const BLACK: Rgba = Rgba::hex(0x00_00_00, 1.0);
    const WHITE: Rgba = Rgba::hex(0xFF_FF_FF, 1.0);

    /// A width of a text that is near enough for tests.
    fn estimate(content: &str, size: f32, _: Face) -> f32 {
        content.chars().count() as f32 * size * 0.6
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
