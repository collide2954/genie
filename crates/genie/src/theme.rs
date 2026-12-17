use std::sync::LazyLock;

use genie_render::palette::{self, Rgba};
use iced::theme::{Mode, Palette};
use iced::{Color, Theme};
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Appearance {
    #[default]
    System,
    Light,
    Dark,
}

impl Appearance {
    pub fn next(self) -> Self {
        match self {
            Self::System => Self::Light,
            Self::Light => Self::Dark,
            Self::Dark => Self::System,
        }
    }

    pub fn is_dark(self, system: Mode) -> bool {
        match self {
            Self::System => system == Mode::Dark,
            Self::Light => false,
            Self::Dark => true,
        }
    }
}

/// The colors of the parts of the app around the data, as iced colors.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Tokens {
    pub canvas: Color,
    pub surface: Color,
    pub bar: Color,
    pub line: Color,
    pub text: Color,
    pub muted: Color,
    pub accent: Color,
    pub accent_soft: Color,
    pub on_accent: Color,
    pub field: Color,
}

impl Tokens {
    const fn of(tokens: &palette::Tokens) -> Self {
        Self {
            canvas: ice(tokens.canvas),
            surface: ice(tokens.surface),
            bar: ice(tokens.bar),
            line: ice(tokens.line),
            text: ice(tokens.text),
            muted: ice(tokens.muted),
            accent: ice(tokens.accent),
            accent_soft: ice(tokens.accent_soft),
            on_accent: ice(tokens.on_accent),
            field: ice(tokens.field),
        }
    }
}

pub const LIGHT: Tokens = Tokens::of(&palette::LIGHT);
pub const DARK: Tokens = Tokens::of(&palette::DARK);

/// The colors of the data, as iced colors.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DataColors {
    pub bases: [Color; 5],
    pub on_bases: [Color; 5],
    pub hues: [Color; 5],
    /// The colors of the most common values of a sample field, most common first.
    pub categories: [Color; 8],
    pub strands: [Color; 2],
    pub coverage: Color,
    pub insertion: Color,
    /// The color of the length of a long insertion on the insertion color.
    pub on_insertion: Color,
    pub codons: [Color; 2],
}

impl DataColors {
    const fn of(data: &palette::DataColors) -> Self {
        Self {
            bases: ices(data.bases),
            on_bases: ices(data.on_bases),
            hues: ices(data.hues),
            categories: ices(data.categories),
            strands: ices(data.strands),
            coverage: ice(data.coverage),
            insertion: ice(data.insertion),
            on_insertion: ice(data.on_insertion),
            codons: ices(data.codons),
        }
    }
}

pub const LIGHT_DATA: DataColors = DataColors::of(&palette::LIGHT_DATA);
pub const DARK_DATA: DataColors = DataColors::of(&palette::DARK_DATA);

/// The colors of a look in the palette of genie-render, which the scenes paint with.
pub type Look = (&'static palette::Tokens, &'static palette::DataColors);

/// The iced color of a color of the palette.
pub const fn ice(color: Rgba) -> Color {
    Color {
        r: color.r,
        g: color.g,
        b: color.b,
        a: color.a,
    }
}

const fn ices<const N: usize>(colors: [Rgba; N]) -> [Color; N] {
    let mut ices = [Color::TRANSPARENT; N];
    let mut index = 0;
    while index < N {
        ices[index] = ice(colors[index]);
        index += 1;
    }
    ices
}

/// The palette colors of the look of a theme.
pub fn look(theme: &Theme) -> Look {
    palette::look(theme.extended_palette().is_dark)
}

pub fn data(theme: &Theme) -> &'static DataColors {
    if theme.extended_palette().is_dark {
        &DARK_DATA
    } else {
        &LIGHT_DATA
    }
}

pub fn light() -> Theme {
    static THEME: LazyLock<Theme> = LazyLock::new(|| build("genie light", &LIGHT));
    THEME.clone()
}

pub fn dark() -> Theme {
    static THEME: LazyLock<Theme> = LazyLock::new(|| build("genie dark", &DARK));
    THEME.clone()
}

pub fn tokens(theme: &Theme) -> &'static Tokens {
    if theme.extended_palette().is_dark {
        &DARK
    } else {
        &LIGHT
    }
}

fn build(name: &'static str, tokens: &Tokens) -> Theme {
    Theme::custom(
        name,
        Palette {
            background: tokens.canvas,
            text: tokens.text,
            primary: tokens.accent,
            success: tokens.text,
            warning: tokens.text,
            danger: tokens.text,
        },
    )
}

#[cfg(test)]
mod tests {
    use iced::theme::Mode;

    use genie_render::palette;
    use iced::color;

    use super::{Appearance, DARK, DARK_DATA, LIGHT, LIGHT_DATA, dark, light, look, tokens};

    #[test]
    fn themes_report_their_mode() {
        assert!(!light().extended_palette().is_dark);
        assert!(dark().extended_palette().is_dark);
    }

    #[test]
    fn tokens_follow_the_theme() {
        assert_eq!(tokens(&light()).canvas, LIGHT.canvas);
        assert_eq!(tokens(&dark()).canvas, DARK.canvas);
    }

    #[test]
    fn the_look_follows_the_theme() {
        assert_eq!(look(&light()), (&palette::LIGHT, &palette::LIGHT_DATA));
        assert_eq!(look(&dark()), (&palette::DARK, &palette::DARK_DATA));
    }

    /// The colors come from the palette of genie-render and keep their values as iced colors.
    #[test]
    #[expect(clippy::unreadable_literal)]
    fn tokens_keep_their_colors() {
        assert_eq!(LIGHT.canvas, color!(0xF8F8F8));
        assert_eq!(DARK.accent_soft, color!(0xFFFFFF, 0.10));
        assert_eq!(LIGHT_DATA.bases[0], color!(0x009E73));
        assert_eq!(DARK_DATA.categories[7], color!(0xE8E8E8));
        assert_eq!(DARK_DATA.codons[1], color!(0x2D2D2D));
    }

    #[test]
    fn appearance_cycles_system_light_dark() {
        assert_eq!(Appearance::System.next(), Appearance::Light);
        assert_eq!(Appearance::Light.next(), Appearance::Dark);
        assert_eq!(Appearance::Dark.next(), Appearance::System);
    }

    #[test]
    fn only_system_appearance_follows_the_os() {
        assert!(Appearance::System.is_dark(Mode::Dark));
        assert!(!Appearance::System.is_dark(Mode::Light));
        assert!(!Appearance::Light.is_dark(Mode::Dark));
        assert!(Appearance::Dark.is_dark(Mode::Light));
    }
}
