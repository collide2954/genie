use std::collections::HashMap;
use std::sync::{LazyLock, PoisonError, RwLock};

use genie_render::palette::{self, IGV_BASES, Rgba};
use genie_render::scene::Hue;
use iced::theme::{Base, Mode, Palette};
use iced::{Color, Theme};

const LIGHT_NAME: &str = "genie light";
const DARK_NAME: &str = "genie dark";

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

pub use palette::Look;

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

/// The colors of A, C, G, T and N.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Bases {
    /// The colors of genie, which people with color blindness can tell apart.
    #[default]
    Safe,
    Igv,
    /// The red, green and blue parts of own colors.
    Own([[u8; 3]; 5]),
}

/// The colors of a theme that the settings change.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct Colors {
    pub bases: Bases,
    /// The hue of the accent, or nothing for the gray of genie.
    pub accent: Option<Hue>,
}

/// All colors of a theme.
struct Set {
    look: Look,
    tokens: Tokens,
    data: DataColors,
}

static LIGHT_SET: Set = Set {
    look: (&palette::LIGHT, &palette::LIGHT_DATA),
    tokens: LIGHT,
    data: LIGHT_DATA,
};
static DARK_SET: Set = Set {
    look: (&palette::DARK, &palette::DARK_DATA),
    tokens: DARK,
    data: DARK_DATA,
};

/// The themes with colors of the settings, and their colors by the name of the theme. A set of
/// colors stays until genie closes. It takes about 1 KB.
#[derive(Default)]
struct Changed {
    themes: HashMap<(bool, Colors), Theme>,
    sets: HashMap<String, &'static Set>,
}

static CHANGED: LazyLock<RwLock<Changed>> = LazyLock::new(RwLock::default);

/// The light or the dark theme with the colors of the settings.
pub fn with(is_dark: bool, colors: Colors) -> Theme {
    if colors == Colors::default() {
        return if is_dark { dark() } else { light() };
    }
    let key = (is_dark, colors);
    let known = CHANGED.read().unwrap_or_else(PoisonError::into_inner);
    if let Some(theme) = known.themes.get(&key) {
        return theme.clone();
    }
    drop(known);
    let (mut tokens, mut data) = if is_dark {
        (palette::DARK, palette::DARK_DATA)
    } else {
        (palette::LIGHT, palette::LIGHT_DATA)
    };
    match colors.bases {
        Bases::Safe => {}
        Bases::Igv => data = data.with_bases(IGV_BASES[usize::from(is_dark)]),
        Bases::Own(bases) => data = data.with_bases(bases.map(Rgba::rgb8)),
    }
    if let Some(hue) = colors.accent {
        tokens = tokens.with_accent(data.hues[hue as usize]);
    }
    let set = Set {
        tokens: Tokens::of(&tokens),
        data: DataColors::of(&data),
        look: (Box::leak(Box::new(tokens)), Box::leak(Box::new(data))),
    };
    let mut changed = CHANGED.write().unwrap_or_else(PoisonError::into_inner);
    let start = if is_dark { DARK_NAME } else { LIGHT_NAME };
    let name = format!("{start} {}", changed.sets.len() + 1);
    let theme = build(name.clone(), &set.tokens);
    changed.sets.insert(name, Box::leak(Box::new(set)));
    changed.themes.insert(key, theme.clone());
    theme
}

/// The colors of a theme.
fn set(theme: &Theme) -> &'static Set {
    let first = if theme.extended_palette().is_dark {
        &DARK_SET
    } else {
        &LIGHT_SET
    };
    match theme.name() {
        LIGHT_NAME | DARK_NAME => first,
        name => {
            let changed = CHANGED.read().unwrap_or_else(PoisonError::into_inner);
            changed.sets.get(name).copied().unwrap_or(first)
        }
    }
}

/// The palette colors of the look of a theme.
pub fn look(theme: &Theme) -> Look {
    set(theme).look
}

pub fn data(theme: &Theme) -> &'static DataColors {
    &set(theme).data
}

pub fn light() -> Theme {
    static THEME: LazyLock<Theme> = LazyLock::new(|| build(LIGHT_NAME.to_owned(), &LIGHT));
    THEME.clone()
}

pub fn dark() -> Theme {
    static THEME: LazyLock<Theme> = LazyLock::new(|| build(DARK_NAME.to_owned(), &DARK));
    THEME.clone()
}

pub fn tokens(theme: &Theme) -> &'static Tokens {
    &set(theme).tokens
}

fn build(name: String, tokens: &Tokens) -> Theme {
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

    use genie_render::palette::{self, IGV_BASES, Rgba};
    use genie_render::scene::Hue;
    use iced::color;

    use super::{
        Appearance, Bases, Colors, DARK, DARK_DATA, LIGHT, LIGHT_DATA, dark, data, ice, light,
        look, tokens, with,
    };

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

    #[test]
    fn colors_of_the_settings_change_their_part_of_a_theme() {
        assert_eq!(with(true, Colors::default()), dark());
        let igv = Colors {
            bases: Bases::Igv,
            accent: None,
        };
        let theme = with(false, igv);
        assert!(!theme.extended_palette().is_dark);
        assert_eq!(look(&theme).1.bases, IGV_BASES[0]);
        assert_eq!(data(&theme).bases[3], ice(IGV_BASES[0][3]));
        assert_eq!(tokens(&theme), &LIGHT);
        let own = [[1, 2, 3], [4, 5, 6], [7, 8, 9], [10, 11, 12], [13, 14, 15]];
        let mine = Colors {
            bases: Bases::Own(own),
            accent: Some(Hue::Green),
        };
        let theme = with(true, mine);
        assert!(theme.extended_palette().is_dark);
        assert_eq!(look(&theme).1.bases, own.map(Rgba::rgb8));
        assert_eq!(tokens(&theme).accent, DARK_DATA.hues[1]);
        assert_eq!(tokens(&theme).text, DARK.text);
        assert_eq!(with(true, mine), theme, "genie makes each theme once");
        assert_eq!(look(&with(false, igv)).1.bases, IGV_BASES[0]);
        assert_eq!(data(&dark()), &DARK_DATA);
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
        assert!(
            !Appearance::System.is_dark(Mode::None),
            "the light style of GNOME is no preference"
        );
        assert!(!Appearance::Light.is_dark(Mode::Dark));
        assert!(Appearance::Dark.is_dark(Mode::Light));
    }
}
