//! The SVG pictures of the app. genie-render writes them, and the fonts of the app measure their
//! text.

use genie_render::svg::{Face, Svg};
use iced::advanced::text::{self, Paragraph as _, Text};
use iced::{Pixels, Renderer, Size, alignment};

use crate::font;

/// An empty picture of a width, which measures its text with the fonts of the app.
pub fn picture(width: f32) -> Svg {
    Svg::new(width, self::width)
}

fn width(content: &str, size: f32, face: Face) -> f32 {
    let text = Text {
        content,
        bounds: Size::new(f32::INFINITY, f32::INFINITY),
        size: Pixels(size),
        line_height: text::LineHeight::Relative(1.0),
        font: self::font(face),
        align_x: text::Alignment::Left,
        align_y: alignment::Vertical::Top,
        shaping: text::Shaping::Basic,
        wrapping: text::Wrapping::None,
    };
    <Renderer as text::Renderer>::Paragraph::with_text(text).min_width()
}

fn font(face: Face) -> iced::Font {
    match face {
        Face::Ui => font::UI,
        Face::UiStrong => font::UI_STRONG,
        Face::Mono => font::MONO,
        Face::MonoStrong => font::MONO_STRONG,
    }
}
