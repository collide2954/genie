//! The width of the text of SVG pictures, measured with the fonts of the app. genie-render writes
//! the pictures.

use genie_render::svg::Face;
use iced::advanced::text::{self, Paragraph as _, Text};
use iced::{Pixels, Renderer, Size, alignment};

use crate::font;

pub fn width(content: &str, size: f32, face: Face) -> f32 {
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

/// The font of a face, as the app loads it.
pub fn font(face: Face) -> iced::Font {
    match face {
        Face::Ui => font::UI,
        Face::UiStrong => font::UI_STRONG,
        Face::Mono => font::MONO,
        Face::MonoStrong => font::MONO_STRONG,
    }
}
