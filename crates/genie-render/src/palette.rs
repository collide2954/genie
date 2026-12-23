//! The colors of genie in the light and the dark look. The app and the web viewer paint each
//! `Paint` of a scene with these colors, so that the two look the same.
#![expect(clippy::unreadable_literal)]

use genie_core::Strand;

use crate::scene::{Allele, Hue, Paint, Shade};

const FADED: f32 = 0.35;
/// The alpha of a colored range under the data.
const WASH: f32 = 0.16;
const HALF: f32 = 0.5;
const PAIR: f32 = 0.85;
const PLAIN: f32 = 0.6;
const MARK_FLOOR: f32 = 0.25;
/// The share of an accent with a hue in the fill of a selection.
const SELECTION: f32 = 0.2;
/// The share of the text color in the colors after the first eight, for the forms of the copies of
/// a repeat.
const DEEP: f32 = 0.45;
/// The share of the background in such a color when it is near the text color.
const LESS: f32 = 0.3;
const NEAR: f32 = 0.3;
/// The dark and the light text on the colors of the data.
const INK: Rgba = Rgba::hex(0x1A1A1A, 1.0);
const PAPER: Rgba = Rgba::hex(0xFFFFFF, 1.0);

/// A color with red, green, blue and alpha parts from 0 to 1.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rgba {
    pub r: f32,
    pub g: f32,
    pub b: f32,
    pub a: f32,
}

impl Rgba {
    /// The color with the red, green and blue parts of 0xRRGGBB and this alpha.
    pub const fn hex(rgb: u32, a: f32) -> Self {
        Self {
            r: ((rgb >> 16) & 0xFF) as f32 / 255.0,
            g: ((rgb >> 8) & 0xFF) as f32 / 255.0,
            b: (rgb & 0xFF) as f32 / 255.0,
            a,
        }
    }

    /// The color with these red, green and blue parts from 0 to 255.
    pub fn rgb8([red, green, blue]: [u8; 3]) -> Self {
        Self {
            r: f32::from(red) / 255.0,
            g: f32::from(green) / 255.0,
            b: f32::from(blue) / 255.0,
            a: 1.0,
        }
    }

    /// The red, green and blue parts from 0 to 255.
    pub fn to_rgb8(self) -> [u8; 3] {
        let part = |value: f32| (value * 255.0).round().clamp(0.0, 255.0) as u8;
        [part(self.r), part(self.g), part(self.b)]
    }

    /// The same color with its alpha times `factor`.
    #[must_use]
    pub fn scale_alpha(self, factor: f32) -> Self {
        Self {
            a: self.a * factor,
            ..self
        }
    }

    /// The relative luminance of WCAG 2, from 0 for black to 1 for white.
    fn luminance(self) -> f32 {
        let linear = |part: f32| {
            if part <= 0.04045 {
                part / 12.92
            } else {
                ((part + 0.055) / 1.055).powf(2.4)
            }
        };
        0.2126 * linear(self.r) + 0.7152 * linear(self.g) + 0.0722 * linear(self.b)
    }

    /// The distance between the red, green and blue parts of two colors.
    fn distance(self, other: Self) -> f32 {
        let parts = [self.r - other.r, self.g - other.g, self.b - other.b];
        parts.iter().map(|part| part * part).sum::<f32>().sqrt()
    }

    /// The dark or the light text color, whichever has more contrast on this color.
    #[must_use]
    pub fn text_on(self) -> Self {
        let back = self.luminance() + 0.05;
        let dark = back / (INK.luminance() + 0.05);
        let light = (PAPER.luminance() + 0.05) / back;
        if dark >= light { INK } else { PAPER }
    }

    /// The color at `share` of the way from this color to `to`.
    #[must_use]
    pub fn blend(self, to: Self, share: f32) -> Self {
        let step = |a: f32, b: f32| a * (1.0 - share) + b * share;
        Self {
            r: step(self.r, to.r),
            g: step(self.g, to.g),
            b: step(self.b, to.b),
            a: step(self.a, to.a),
        }
    }
}

/// The colors of the parts of the app around the data, as the background and the text.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Tokens {
    pub canvas: Rgba,
    pub surface: Rgba,
    pub bar: Rgba,
    pub line: Rgba,
    pub text: Rgba,
    pub muted: Rgba,
    pub accent: Rgba,
    pub accent_soft: Rgba,
    pub on_accent: Rgba,
    pub field: Rgba,
}

impl Tokens {
    /// The same colors with a different accent.
    #[must_use]
    pub fn with_accent(self, accent: Rgba) -> Self {
        Self {
            accent,
            accent_soft: accent.scale_alpha(SELECTION),
            on_accent: accent.text_on(),
            ..self
        }
    }
}

pub const LIGHT: Tokens = Tokens {
    canvas: Rgba::hex(0xF8F8F8, 1.0),
    surface: Rgba::hex(0xFFFFFF, 1.0),
    bar: Rgba::hex(0xF8F8F8, 1.0),
    line: Rgba::hex(0xE5E5E5, 1.0),
    text: Rgba::hex(0x2B2B2B, 1.0),
    muted: Rgba::hex(0x6E6E6E, 1.0),
    accent: Rgba::hex(0x2B2B2B, 1.0),
    accent_soft: Rgba::hex(0x000000, 0.08),
    on_accent: Rgba::hex(0xFFFFFF, 1.0),
    field: Rgba::hex(0xFFFFFF, 1.0),
};

pub const DARK: Tokens = Tokens {
    canvas: Rgba::hex(0x181818, 1.0),
    surface: Rgba::hex(0x1F1F1F, 1.0),
    bar: Rgba::hex(0x181818, 1.0),
    line: Rgba::hex(0x2B2B2B, 1.0),
    text: Rgba::hex(0xCCCCCC, 1.0),
    muted: Rgba::hex(0x9D9D9D, 1.0),
    accent: Rgba::hex(0xCCCCCC, 1.0),
    accent_soft: Rgba::hex(0xFFFFFF, 0.10),
    on_accent: Rgba::hex(0x181818, 1.0),
    field: Rgba::hex(0x313131, 1.0),
};

/// The look of a box that shows over the view, as a card or a menu.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Raised {
    /// The radius of the corners.
    pub radius: f32,
    /// The color of the shadow under the box.
    pub shadow: Rgba,
    /// The distance of the shadow under the box.
    pub shadow_y: f32,
    /// The blur of the shadow.
    pub blur: f32,
}

pub const RAISED: Raised = Raised {
    radius: 6.0,
    shadow: Rgba::hex(0x000000, 0.18),
    shadow_y: 4.0,
    blur: 12.0,
};

/// The colors of the data, as the bases, the hues of tracks and the strands of reads.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DataColors {
    pub bases: [Rgba; 5],
    pub on_bases: [Rgba; 5],
    pub hues: [Rgba; 5],
    /// The colors of the most common values of a sample field, most common first.
    pub categories: [Rgba; 8],
    pub strands: [Rgba; 2],
    pub coverage: Rgba,
    pub insertion: Rgba,
    /// The color of the length of a long insertion on the insertion color.
    pub on_insertion: Rgba,
    pub codons: [Rgba; 2],
}

impl DataColors {
    /// The same colors with different colors for A, C, G, T and N.
    #[must_use]
    pub fn with_bases(self, bases: [Rgba; 5]) -> Self {
        Self {
            bases,
            on_bases: bases.map(Rgba::text_on),
            ..self
        }
    }
}

const ON_BASES: [Rgba; 5] = [INK, PAPER, INK, INK, INK];
/// The gray of N in the light look is dark, with a light letter. People without green cones can
/// then tell it from the green of A.
const ON_LIGHT_BASES: [Rgba; 5] = [INK, PAPER, INK, INK, PAPER];

/// The colors that IGV gives A, C, G, T and N, for the light look and for the dark look. The dark
/// look has a lighter A and C, because its background is dark.
pub const IGV_BASES: [[Rgba; 5]; 2] = [
    [
        Rgba::hex(0x009600, 1.0),
        Rgba::hex(0x0000FF, 1.0),
        Rgba::hex(0xD17105, 1.0),
        Rgba::hex(0xFF0000, 1.0),
        Rgba::hex(0xB6B6B6, 1.0),
    ],
    [
        Rgba::hex(0x00B400, 1.0),
        Rgba::hex(0x5C5CFF, 1.0),
        Rgba::hex(0xD17105, 1.0),
        Rgba::hex(0xFF3B3B, 1.0),
        Rgba::hex(0xB6B6B6, 1.0),
    ],
];

pub const LIGHT_DATA: DataColors = DataColors {
    bases: [
        Rgba::hex(0x009E73, 1.0),
        Rgba::hex(0x0072B2, 1.0),
        Rgba::hex(0xE69F00, 1.0),
        Rgba::hex(0xD55E00, 1.0),
        Rgba::hex(0x5C5C5C, 1.0),
    ],
    on_bases: ON_LIGHT_BASES,
    hues: [
        Rgba::hex(0x0072B2, 1.0),
        Rgba::hex(0x009E73, 1.0),
        Rgba::hex(0xE69F00, 1.0),
        Rgba::hex(0xD55E00, 1.0),
        Rgba::hex(0xCC79A7, 1.0),
    ],
    categories: [
        Rgba::hex(0x0072B2, 1.0),
        Rgba::hex(0x009E73, 1.0),
        Rgba::hex(0xE69F00, 1.0),
        Rgba::hex(0xD55E00, 1.0),
        Rgba::hex(0xCC79A7, 1.0),
        Rgba::hex(0x56B4E9, 1.0),
        Rgba::hex(0xF0E442, 1.0),
        Rgba::hex(0x1A1A1A, 1.0),
    ],
    strands: [Rgba::hex(0xBACBE3, 1.0), Rgba::hex(0xE5BEC4, 1.0)],
    coverage: Rgba::hex(0xB0B0B0, 1.0),
    insertion: Rgba::hex(0x7B3FA0, 1.0),
    on_insertion: Rgba::hex(0xFFFFFF, 1.0),
    codons: [Rgba::hex(0xE3E3E3, 1.0), Rgba::hex(0xD2D2D2, 1.0)],
};

pub const DARK_DATA: DataColors = DataColors {
    bases: [
        Rgba::hex(0x1AAE84, 1.0),
        Rgba::hex(0x2E86C9, 1.0),
        Rgba::hex(0xE69F00, 1.0),
        Rgba::hex(0xE06A1A, 1.0),
        Rgba::hex(0x7A7A7A, 1.0),
    ],
    on_bases: ON_BASES,
    hues: [
        Rgba::hex(0x56B4E9, 1.0),
        Rgba::hex(0x1AAE84, 1.0),
        Rgba::hex(0xE69F00, 1.0),
        Rgba::hex(0xE06A1A, 1.0),
        Rgba::hex(0xD58CB6, 1.0),
    ],
    categories: [
        Rgba::hex(0x56B4E9, 1.0),
        Rgba::hex(0x1AAE84, 1.0),
        Rgba::hex(0xE69F00, 1.0),
        Rgba::hex(0xE06A1A, 1.0),
        Rgba::hex(0xD58CB6, 1.0),
        Rgba::hex(0x0072B2, 1.0),
        Rgba::hex(0xF0E442, 1.0),
        Rgba::hex(0xE8E8E8, 1.0),
    ],
    strands: [Rgba::hex(0x405873, 1.0), Rgba::hex(0x6E4850, 1.0)],
    coverage: Rgba::hex(0x5E5E5E, 1.0),
    insertion: Rgba::hex(0xB784E0, 1.0),
    on_insertion: Rgba::hex(0x1A1A1A, 1.0),
    codons: [Rgba::hex(0x3A3A3A, 1.0), Rgba::hex(0x2D2D2D, 1.0)],
};

/// The colors of a look, for the parts around the data and for the data.
pub type Look = (&'static Tokens, &'static DataColors);

/// The colors of the light look, or of the dark look.
pub fn look(dark: bool) -> Look {
    if dark {
        (&DARK, &DARK_DATA)
    } else {
        (&LIGHT, &LIGHT_DATA)
    }
}

/// The least difference between the parts of a color that is not a gray.
const COLORFUL: u8 = 24;

/// The hue that has exactly a color of a file. It has the right shade in each theme.
pub fn exact(color: [u8; 3]) -> Option<Hue> {
    let same = |hue: &Hue| LIGHT_DATA.hues[*hue as usize].to_rgb8() == color;
    Hue::ALL.into_iter().find(same)
}

/// The hue that is nearest to a color of a file. A gray has none.
pub fn nearest(color: [u8; 3]) -> Option<Hue> {
    let (least, most) = (color.iter().min()?, color.iter().max()?);
    if most - least < COLORFUL {
        return None;
    }
    Hue::ALL.into_iter().min_by_key(|hue| {
        let own = LIGHT_DATA.hues[*hue as usize].to_rgb8();
        let parts = own.iter().zip(color);
        let squares = parts.map(|(own, part)| u32::from(own.abs_diff(part)).pow(2));
        squares.sum::<u32>()
    })
}

/// A color in a shade.
fn shaded(color: Rgba, shade: Shade) -> Rgba {
    match shade {
        Shade::Full => color,
        Shade::Half => color.scale_alpha(HALF),
        Shade::Faded => color.scale_alpha(FADED),
    }
}

/// The color of a form of the copies of a tandem repeat. The first forms have the colors of sample
/// values. The next forms have the same colors nearer to the color of the text. A color that is
/// already near it goes nearer to the background instead.
fn form(place: u8, tokens: &Tokens, data: &DataColors) -> Rgba {
    let (place, count) = (usize::from(place), data.categories.len());
    let own = data.categories[place % count];
    if place < count {
        return own;
    }
    if own.distance(tokens.text) < NEAR {
        own.blend(tokens.canvas, LESS)
    } else {
        own.blend(tokens.text, DEEP)
    }
}

/// The color of a paint in a look.
pub fn color(paint: Paint, tokens: &Tokens, data: &DataColors) -> Rgba {
    match paint {
        Paint::Allele(allele, shade) => {
            let color = match allele {
                Allele::Base(base) => data.bases[base as usize],
                Allele::Insertion => data.insertion,
                Allele::Deletion => tokens.muted,
                Allele::Duplication => data.hues[Hue::Vermillion as usize],
                Allele::Inversion => data.hues[Hue::Green as usize],
                Allele::Other => tokens.text,
            };
            shaded(color, shade)
        }
        Paint::Value(place, shade) => {
            let color = place.map_or(tokens.muted, |place| {
                data.categories[usize::from(place) % data.categories.len()]
            });
            shaded(color, shade)
        }
        Paint::Form(place, true) => form(place, tokens, data),
        Paint::Form(place, false) => form(place, tokens, data).scale_alpha(HALF),
        Paint::OnForm(place) => form(place, tokens, data).text_on(),
        Paint::HomRef => data.codons[1],
        Paint::Base(base) => data.bases[base as usize],
        Paint::OnBase(base) => data.on_bases[base as usize],
        Paint::Faded(base) => data.bases[base as usize].scale_alpha(FADED),
        Paint::Hue(hue) => data.hues[hue as usize],
        Paint::Tint(hue) => data.hues[hue as usize].scale_alpha(FADED),
        Paint::Wash(hue) => data.hues[hue as usize].scale_alpha(WASH),
        Paint::Pair(hue) => data.hues[hue as usize].scale_alpha(PAIR),
        Paint::Share(hue, share) => {
            data.hues[hue as usize].scale_alpha(f32::from(share.min(100)) / 100.0)
        }
        Paint::Rgb(rgb) => Rgba::rgb8(rgb),
        Paint::Strand(Strand::Reverse) => data.strands[1],
        Paint::Strand(Strand::Forward | Strand::Unknown) => data.strands[0],
        Paint::Faint(Strand::Reverse) => data.strands[1].scale_alpha(FADED),
        Paint::Faint(Strand::Forward | Strand::Unknown) => data.strands[0].scale_alpha(FADED),
        Paint::Plain(shade) => data.coverage.scale_alpha(match shade {
            Shade::Full => PLAIN,
            Shade::Half => PLAIN * HALF,
            Shade::Faded => PLAIN * FADED,
        }),
        Paint::Modified(chance) => {
            let share = (f32::from(chance) + 0.5) / 256.0;
            let hue = if share >= 0.5 {
                Hue::Vermillion
            } else {
                Hue::Blue
            };
            let strength = (2.0 * share - 1.0).abs();
            data.hues[hue as usize].scale_alpha(MARK_FLOOR + (1.0 - MARK_FLOOR) * strength)
        }
        Paint::Change(share) => {
            let hue = if share < 0 {
                Hue::Blue
            } else {
                Hue::Vermillion
            };
            let strength = f32::from(share.unsigned_abs().min(100)) / 100.0;
            tokens.line.blend(data.hues[hue as usize], strength)
        }
        Paint::Coverage => data.coverage,
        Paint::Insertion => data.insertion,
        Paint::OnInsertion => data.on_insertion,
        Paint::Codon(even) => data.codons[usize::from(!even)],
        Paint::Text => tokens.text,
        Paint::Muted => tokens.muted,
        Paint::Line => tokens.line,
        Paint::Accent => tokens.accent,
        Paint::Selection => tokens.accent_soft,
        Paint::Stain(ink) => tokens
            .line
            .blend(tokens.text, f32::from(ink.min(100)) / 100.0),
        Paint::Category(place) => data.categories[usize::from(place) % data.categories.len()],
        Paint::Level(level) => tokens.line.blend(
            data.hues[Hue::Blue as usize],
            f32::from(level.min(100)) / 100.0,
        ),
    }
}

#[cfg(test)]
mod tests {
    use genie_core::Strand;

    use super::{
        DARK, DARK_DATA, IGV_BASES, INK, LIGHT, LIGHT_DATA, PAPER, Rgba, color, look, nearest,
    };
    use crate::scene::{Base, Hue, Paint, Shade};

    #[test]
    fn hex_colors_have_their_parts() {
        let color = Rgba::hex(0x336699, 0.5);
        assert_eq!((color.r, color.g, color.b), (0.2, 0.4, 0.6));
        assert!((color.a - 0.5).abs() < f32::EPSILON);
        assert_eq!(Rgba::rgb8([0x33, 0x66, 0x99]), Rgba::hex(0x336699, 1.0));
        assert_eq!(Rgba::hex(0x0072B2, 0.4).to_rgb8(), [0x00, 0x72, 0xB2]);
        let past = Rgba {
            r: 1.5,
            g: -0.5,
            b: 0.5,
            a: 1.0,
        };
        assert_eq!(past.to_rgb8(), [255, 0, 128]);
    }

    /// The colors of a BED file become the hues that look like them, and each hue finds itself.
    #[test]
    fn colors_of_files_take_the_nearest_hue() {
        for hue in Hue::ALL {
            assert_eq!(nearest(LIGHT_DATA.hues[hue as usize].to_rgb8()), Some(hue));
        }
        for (color, hue) in [
            ([255, 0, 0], Some(Hue::Vermillion)),
            ([0, 0, 255], Some(Hue::Blue)),
            ([0, 200, 0], Some(Hue::Green)),
            ([255, 255, 0], Some(Hue::Orange)),
            ([255, 0, 255], Some(Hue::Purple)),
            ([0, 0, 0], None),
            ([120, 125, 130], None),
        ] {
            assert_eq!(nearest(color), hue, "{color:?}");
        }
    }

    #[test]
    fn the_look_picks_its_colors() {
        assert_eq!(look(false), (&LIGHT, &LIGHT_DATA));
        assert_eq!(look(true), (&DARK, &DARK_DATA));
    }

    #[test]
    fn text_on_a_color_has_the_better_contrast() {
        for (back, text) in [
            (0xFFFFFF, INK),
            (0x000000, PAPER),
            (0xF0E442, INK),
            (0x0000FF, PAPER),
            (0xD55E00, INK),
            (0x7B3FA0, PAPER),
        ] {
            assert_eq!(Rgba::hex(back, 1.0).text_on(), text, "{back:06X}");
        }
    }

    /// A color as a person sees it who has no red, no green or no blue cones. The matrices are from
    /// the paper with the DOI 10.1109/TVCG.2009.113. The result has a lightness and two parts for
    /// the hue. The distance of two colors is near the difference that people see.
    fn seen(color: Rgba, matrix: &[[f32; 3]; 3]) -> [f32; 3] {
        let linear = [color.r, color.g, color.b].map(|part| {
            if part <= 0.04045 {
                part / 12.92
            } else {
                ((part + 0.055) / 1.055).powf(2.4)
            }
        });
        let times = |row: &[f32; 3], by: &[f32; 3]| -> f32 {
            row.iter().zip(by).map(|(one, other)| one * other).sum()
        };
        let part = |row: &[f32; 3]| times(row, &linear).clamp(0.0, 1.0);
        let light = [part(&matrix[0]), part(&matrix[1]), part(&matrix[2])];
        let cone = |row: [f32; 3]| times(&row, &light).cbrt();
        let cones = [
            cone([0.412_22, 0.536_33, 0.051_45]),
            cone([0.211_90, 0.680_70, 0.107_40]),
            cone([0.088_30, 0.281_72, 0.629_98]),
        ];
        [
            times(&[0.210_45, 0.793_62, -0.004_07], &cones),
            times(&[1.978_00, -2.428_59, 0.450_59], &cones),
            times(&[0.025_90, 0.782_77, -0.808_68], &cones),
        ]
    }

    /// The colors of the data stay apart for people with a color blindness. A difference of 0.02 is
    /// the least that people see.
    #[test]
    fn colors_of_the_data_differ_for_people_with_a_color_blindness() {
        let kinds = [
            (
                "all cones",
                [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            ),
            (
                "no red",
                [
                    [0.152_29, 1.052_58, -0.204_87],
                    [0.114_50, 0.786_28, 0.099_22],
                    [-0.003_88, -0.048_12, 1.052_00],
                ],
            ),
            (
                "no green",
                [
                    [0.367_32, 0.860_65, -0.227_97],
                    [0.280_09, 0.672_50, 0.047_41],
                    [-0.011_82, 0.042_94, 0.968_88],
                ],
            ),
            (
                "no blue",
                [
                    [1.255_53, -0.076_75, -0.178_78],
                    [-0.078_41, 0.930_81, 0.147_60],
                    [0.004_73, 0.691_37, 0.303_90],
                ],
            ),
        ];
        for (look, data) in [("light", &LIGHT_DATA), ("dark", &DARK_DATA)] {
            for (kind, matrix) in &kinds {
                for (name, colors, least) in [
                    ("bases", &data.bases[..], 0.07),
                    ("hues", &data.hues[..], 0.05),
                    ("categories", &data.categories[..], 0.05),
                    ("strands", &data.strands[..], 0.04),
                ] {
                    for (at, first) in colors.iter().enumerate() {
                        for (place, second) in colors.iter().enumerate().skip(at + 1) {
                            let (a, b) = (seen(*first, matrix), seen(*second, matrix));
                            let squares = a.iter().zip(b).map(|(a, b)| (a - b).powi(2));
                            let apart = squares.sum::<f32>().sqrt();
                            let which = format!("{look} {name} {at} and {place}, {kind}");
                            assert!(apart > least, "{which}: {apart}");
                        }
                    }
                }
            }
        }
    }

    /// Text has the contrast of 4.5 that WCAG 2 asks for on each background of the window.
    #[test]
    fn text_has_the_contrast_of_wcag() {
        for tokens in [LIGHT, DARK] {
            for back in [tokens.canvas, tokens.surface, tokens.bar, tokens.field] {
                for color in [tokens.text, tokens.muted] {
                    let (a, b) = (back.luminance() + 0.05, color.luminance() + 0.05);
                    assert!(a.max(b) / a.min(b) >= 4.5, "{color:?} on {back:?}");
                }
            }
        }
    }

    #[test]
    fn other_bases_and_accents_leave_the_rest_of_the_look() {
        let [light, dark] = IGV_BASES;
        let data = LIGHT_DATA.with_bases(light);
        assert_eq!(data.bases, light);
        assert_eq!(data.on_bases[1], PAPER, "C is a dark blue");
        assert_eq!(data.with_bases(LIGHT_DATA.bases), LIGHT_DATA);
        for (canvas, bases) in [(LIGHT.surface, light), (DARK.surface, dark)] {
            let contrast = |base: &Rgba| {
                let (a, b) = (canvas.luminance() + 0.05, base.luminance() + 0.05);
                a.max(b) / a.min(b)
            };
            assert!(bases.iter().all(|base| contrast(base) > 1.9), "{bases:?}");
        }
        let blue = LIGHT_DATA.hues[0];
        let tokens = LIGHT.with_accent(blue);
        assert_eq!((tokens.accent, tokens.on_accent), (blue, PAPER));
        assert_eq!(tokens.accent_soft, blue.scale_alpha(0.2));
        assert_eq!(tokens.text, LIGHT.text);
    }

    #[test]
    fn chrome_is_monochrome() {
        for tokens in [LIGHT, DARK] {
            for color in [
                tokens.canvas,
                tokens.surface,
                tokens.bar,
                tokens.line,
                tokens.field,
                tokens.text,
                tokens.muted,
                tokens.accent,
                tokens.accent_soft,
                tokens.on_accent,
            ] {
                assert!(
                    (color.r - color.g).abs() < 1e-6 && (color.g - color.b).abs() < 1e-6,
                    "{color:?} has a hue"
                );
            }
        }
    }

    #[test]
    fn base_paints_use_data_colors() {
        assert_eq!(
            color(Paint::Base(Base::G), &LIGHT, &LIGHT_DATA),
            LIGHT_DATA.bases[2]
        );
        assert_eq!(
            color(Paint::OnBase(Base::T), &DARK, &DARK_DATA),
            DARK_DATA.on_bases[3]
        );
    }

    #[test]
    fn modification_paints_fade_near_one_half() {
        let paint = |chance| color(Paint::Modified(chance), &LIGHT, &LIGHT_DATA);
        let (sure, unsure, not) = (paint(255), paint(128), paint(0));
        let rgb = |color: Rgba| (color.r, color.g, color.b);
        assert_eq!(rgb(sure), rgb(LIGHT_DATA.hues[Hue::Vermillion as usize]));
        assert_eq!(rgb(not), rgb(LIGHT_DATA.hues[Hue::Blue as usize]));
        assert!(sure.a > 0.99 && not.a > 0.99, "{sure:?} {not:?}");
        assert_eq!(rgb(unsure), rgb(LIGHT_DATA.hues[Hue::Vermillion as usize]));
        assert!(unsure.a < 0.3, "{unsure:?}");
        let plain = color(Paint::Plain(Shade::Full), &DARK, &DARK_DATA);
        let faded = color(Paint::Plain(Shade::Faded), &DARK, &DARK_DATA);
        assert_eq!(rgb(plain), rgb(DARK_DATA.coverage));
        assert!(faded.a < plain.a, "{faded:?} {plain:?}");
    }

    #[test]
    fn copy_number_changes_go_from_gray_to_blue_or_vermillion() {
        let paint = |share| color(Paint::Change(share), &DARK, &DARK_DATA);
        assert_eq!(paint(0), DARK.line);
        assert_eq!(paint(-100), DARK_DATA.hues[Hue::Blue as usize]);
        assert_eq!(paint(100), DARK_DATA.hues[Hue::Vermillion as usize]);
        let half = paint(50);
        let (gray, red) = (DARK.line, DARK_DATA.hues[Hue::Vermillion as usize]);
        assert!(
            (half.r - f32::midpoint(gray.r, red.r)).abs() < 0.001,
            "{half:?}"
        );
    }

    #[test]
    fn hue_paints_use_data_colors() {
        assert_eq!(
            color(Paint::Hue(Hue::Blue), &LIGHT, &LIGHT_DATA),
            LIGHT_DATA.hues[0]
        );
        assert_eq!(
            color(Paint::Hue(Hue::Purple), &DARK, &DARK_DATA),
            DARK_DATA.hues[4]
        );
        assert_eq!(
            color(Paint::Tint(Hue::Green), &LIGHT, &LIGHT_DATA),
            LIGHT_DATA.hues[1].scale_alpha(0.35)
        );
        assert_eq!(
            color(Paint::Pair(Hue::Vermillion), &DARK, &DARK_DATA),
            DARK_DATA.hues[3].scale_alpha(0.85)
        );
        assert_eq!(
            color(Paint::Wash(Hue::Orange), &DARK, &DARK_DATA),
            DARK_DATA.hues[2].scale_alpha(0.16)
        );
    }

    /// The values of a field that colors variants take the colors of the values of sample fields.
    /// Variants that fail their filters are faded, and variants without a value are muted.
    #[test]
    fn values_take_the_colors_of_sample_values_with_the_shade_of_the_variant() {
        for (tokens, data) in [(&LIGHT, &LIGHT_DATA), (&DARK, &DARK_DATA)] {
            let value = |place, shade| color(Paint::Value(place, shade), tokens, data);
            assert_eq!(value(Some(3), Shade::Full), data.categories[3]);
            assert_eq!(value(Some(9), Shade::Full), data.categories[1]);
            assert_eq!(value(None, Shade::Full), tokens.muted);
            assert_eq!(
                value(Some(0), Shade::Faded),
                data.categories[0].scale_alpha(0.35)
            );
            assert_eq!(value(None, Shade::Half), tokens.muted.scale_alpha(0.5));
        }
    }

    /// The 16 forms of the copies of a repeat have 16 colors, and the text on each color has a good
    /// contrast. A copy that differs from its form is pale.
    #[test]
    fn forms_of_copies_have_a_color_each() {
        for (tokens, data) in [(&LIGHT, &LIGHT_DATA), (&DARK, &DARK_DATA)] {
            let paint = |paint| color(paint, tokens, data);
            let forms: Vec<Rgba> = (0..16).map(|at| paint(Paint::Form(at, true))).collect();
            assert_eq!(forms[..8], data.categories);
            for (at, first) in forms.iter().enumerate() {
                let pale = |other: &Rgba| other.blend(tokens.canvas, 0.5);
                for (place, second) in forms.iter().enumerate() {
                    let apart = first.distance(*second);
                    assert!(place == at || apart > 0.12, "{at} {place} {apart}");
                    let apart = first.distance(pale(second));
                    assert!(apart > 0.12, "{at} and the pale {place} {apart}");
                }
                let place = u8::try_from(at).unwrap();
                let (a, b) = (
                    first.luminance() + 0.05,
                    paint(Paint::OnForm(place)).luminance() + 0.05,
                );
                assert!(a.max(b) / a.min(b) > 4.0, "{first:?}");
                assert_eq!(paint(Paint::Form(place, false)), first.scale_alpha(0.5));
            }
        }
    }

    #[test]
    fn sample_paints_take_eight_colors_or_a_ramp_to_blue() {
        for (tokens, data) in [(&LIGHT, &LIGHT_DATA), (&DARK, &DARK_DATA)] {
            assert_eq!(color(Paint::Category(0), tokens, data), data.categories[0]);
            assert_eq!(color(Paint::Category(7), tokens, data), data.categories[7]);
            assert_eq!(color(Paint::Category(9), tokens, data), data.categories[1]);
            assert_eq!(color(Paint::Level(0), tokens, data), tokens.line);
            let blue = data.hues[Hue::Blue as usize];
            assert_eq!(color(Paint::Level(100), tokens, data), blue);
            let half = color(Paint::Level(50), tokens, data);
            assert!((half.b - f32::midpoint(tokens.line.b, blue.b)).abs() < 1e-6);
            for (index, first) in data.categories.iter().enumerate() {
                for second in &data.categories[index + 1..] {
                    assert_ne!(first, second);
                }
            }
        }
    }

    #[test]
    fn stains_blend_from_the_line_gray_to_the_text_gray() {
        for (tokens, data) in [(&LIGHT, &LIGHT_DATA), (&DARK, &DARK_DATA)] {
            assert_eq!(color(Paint::Stain(0), tokens, data), tokens.line);
            assert_eq!(color(Paint::Stain(100), tokens, data), tokens.text);
            let half = color(Paint::Stain(50), tokens, data);
            assert!((half.r - f32::midpoint(tokens.line.r, tokens.text.r)).abs() < 1e-6);
            assert!((half.r - half.g).abs() < 0.02 && (half.g - half.b).abs() < 0.02);
        }
    }

    #[test]
    fn read_paints_use_data_colors() {
        assert_eq!(
            color(Paint::Strand(Strand::Forward), &LIGHT, &LIGHT_DATA),
            LIGHT_DATA.strands[0]
        );
        assert_eq!(
            color(Paint::Strand(Strand::Reverse), &DARK, &DARK_DATA),
            DARK_DATA.strands[1]
        );
        assert_eq!(
            color(Paint::Coverage, &DARK, &DARK_DATA),
            DARK_DATA.coverage
        );
        assert_eq!(
            color(Paint::Insertion, &LIGHT, &LIGHT_DATA),
            LIGHT_DATA.insertion
        );
        assert_eq!(
            color(Paint::Faded(Base::C), &LIGHT, &LIGHT_DATA),
            LIGHT_DATA.bases[1].scale_alpha(0.35)
        );
        let share = |share| color(Paint::Share(Hue::Green, share), &LIGHT, &LIGHT_DATA);
        let green = LIGHT_DATA.hues[Hue::Green as usize];
        assert_eq!([share(100), share(200)], [green; 2]);
        assert_eq!(share(20), green.scale_alpha(0.2));
    }

    #[test]
    fn chrome_paints_use_theme_tokens() {
        assert_eq!(color(Paint::Text, &DARK, &DARK_DATA), DARK.text);
        assert_eq!(color(Paint::Muted, &LIGHT, &LIGHT_DATA), LIGHT.muted);
        assert_eq!(color(Paint::Line, &DARK, &DARK_DATA), DARK.line);
        assert_eq!(color(Paint::Accent, &DARK, &DARK_DATA), DARK.accent);
        assert_eq!(
            color(Paint::Selection, &LIGHT, &LIGHT_DATA),
            LIGHT.accent_soft
        );
    }

    #[test]
    fn rgb_paints_keep_their_color() {
        assert_eq!(
            color(Paint::Rgb([255, 0, 0]), &DARK, &DARK_DATA),
            Rgba::hex(0xFF0000, 1.0)
        );
    }

    #[test]
    fn exact_colors_have_their_hue() {
        let own = LIGHT_DATA.hues[Hue::ALL[1] as usize].to_rgb8();
        assert_eq!(super::exact(own), Some(Hue::ALL[1]));
        assert_eq!(super::exact([1, 2, 3]), None);
    }
}
