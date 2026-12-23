use std::borrow::Cow;

pub use genie_core::Hue;
use genie_core::Strand;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Base {
    A,
    C,
    G,
    T,
    N,
}

impl Base {
    pub fn from_byte(byte: u8) -> Self {
        match byte.to_ascii_uppercase() {
            b'A' => Self::A,
            b'C' => Self::C,
            b'G' => Self::G,
            b'T' => Self::T,
            _ => Self::N,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Allele {
    Base(Base),
    Insertion,
    Deletion,
    Duplication,
    Inversion,
    Other,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Shade {
    Full,
    Half,
    Faded,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Paint {
    Allele(Allele, Shade),
    HomRef,
    Base(Base),
    OnBase(Base),
    Faded(Base),
    Hue(Hue),
    Tint(Hue),
    /// The fill of a colored range, under the data of all tracks.
    Wash(Hue),
    Pair(Hue),
    /// A hue for a share, from 0 for clear to 100 for the full color.
    Share(Hue, u8),
    Rgb([u8; 3]),
    Strand(Strand),
    Faint(Strand),
    Plain(Shade),
    Modified(u8),
    /// A change of copy number, from -100 for a full loss to 100 for a full gain.
    Change(i8),
    Coverage,
    Insertion,
    /// Text on the color of an insertion.
    OnInsertion,
    Codon(bool),
    Text,
    Muted,
    Line,
    Accent,
    Selection,
    Stain(u8),
    /// One of the colors of the most common values of a sample field, from 0.
    Category(u8),
    /// A number of a sample field, from 0 for the smallest to 100 for the largest.
    Level(u8),
    /// The color of the value of a field that colors the sites of variants, with the shade of the
    /// site. The place picks one of the colors of sample values. A site without a value is muted.
    Value(Option<u8>, Shade),
    /// A form of the copies of a tandem repeat, from 0 for the first one. A copy that differs from
    /// the form is pale, with `false`.
    Form(u8, bool),
    /// Text on the color of a form.
    OnForm(u8),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Font {
    Ui,
    Mono,
    MonoStrong,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Align {
    Start,
    Center,
    End,
}

#[derive(Debug, Clone, PartialEq)]
pub enum Primitive {
    Rect {
        x: f32,
        y: f32,
        width: f32,
        height: f32,
        paint: Paint,
    },
    Text {
        x: f32,
        y: f32,
        content: Cow<'static, str>,
        size: f32,
        paint: Paint,
        font: Font,
        align: Align,
    },
    Chevron {
        x: f32,
        y: f32,
        size: f32,
        forward: bool,
        paint: Paint,
    },
    Label {
        x: f32,
        y: f32,
        content: Cow<'static, str>,
        size: f32,
        align: Align,
    },
    /// The text of a label that somebody adds. Its background has a little of its color.
    Note {
        x: f32,
        y: f32,
        content: Cow<'static, str>,
        size: f32,
        align: Align,
        hue: Option<Hue>,
    },
    Arc {
        from: f32,
        to: f32,
        base: f32,
        rise: f32,
        width: f32,
        paint: Paint,
    },
    /// A straight line from one point to another, with round ends. A line that is shorter than
    /// its width shows as a dot.
    Line {
        from: (f32, f32),
        to: (f32, f32),
        width: f32,
        paint: Paint,
    },
    /// A filled band with four corners in the order of its sides. A band whose sides cross
    /// fills the two halves.
    Ribbon {
        corners: [(f32, f32); 4],
        paint: Paint,
    },
    /// A line through points when it has a width, else a filled outline with corners at the points.
    Path {
        points: Vec<(f32, f32)>,
        width: Option<f32>,
        paint: Paint,
    },
}

impl Primitive {
    pub fn arc_points(from: f32, to: f32, base: f32, rise: f32) -> Vec<(f32, f32)> {
        (0..=ARC_STEPS)
            .map(|step| {
                let t = step as f32 / ARC_STEPS as f32;
                (from + (to - from) * t, base - 4.0 * rise * t * (1.0 - t))
            })
            .collect()
    }

    /// The height of the place of a primitive, which `lowered` moves. It is the top of a box, the
    /// middle of a text or the base of an arc. For a line or a band, it is the highest end.
    pub fn anchor(&self) -> f32 {
        match self {
            Self::Rect { y, .. }
            | Self::Text { y, .. }
            | Self::Chevron { y, .. }
            | Self::Label { y, .. }
            | Self::Note { y, .. } => *y,
            Self::Arc { base, .. } => *base,
            Self::Line { from, to, .. } => from.1.min(to.1),
            Self::Ribbon { corners, .. } => top(corners),
            Self::Path { points, .. } => top(points),
        }
    }

    #[must_use]
    pub fn lowered(mut self, by: f32) -> Self {
        match &mut self {
            Self::Rect { y, .. }
            | Self::Text { y, .. }
            | Self::Chevron { y, .. }
            | Self::Label { y, .. }
            | Self::Note { y, .. } => *y += by,
            Self::Arc { base, .. } => *base += by,
            Self::Line { from, to, .. } => {
                from.1 += by;
                to.1 += by;
            }
            Self::Ribbon { corners, .. } => {
                for corner in corners {
                    corner.1 += by;
                }
            }
            Self::Path { points, .. } => {
                for point in points {
                    point.1 += by;
                }
            }
        }
        self
    }
}

/// The height of the highest of some points.
fn top(points: &[(f32, f32)]) -> f32 {
    points
        .iter()
        .map(|point| point.1)
        .fold(f32::INFINITY, f32::min)
}

/// The marks of a lane of this height with another size for the ranges of values at its right. A
/// range has [`LABEL_SIZE`] at first. It grows away from the nearer edge of the lane, so it stays
/// inside.
#[must_use]
pub fn relabeled(mut primitives: Vec<Primitive>, height: f32, size: f32) -> Vec<Primitive> {
    let grown = (size - LABEL_SIZE) / 2.0;
    for primitive in &mut primitives {
        if let Primitive::Label {
            y,
            size: own,
            align: Align::End,
            ..
        } = primitive
            && (*own - LABEL_SIZE).abs() < 0.01
        {
            *own = size;
            *y += if *y < height / 2.0 { grown } else { -grown };
        }
    }
    primitives
}

const ARC_STEPS: usize = 24;
/// The first size of the labels of lanes, as the names of tracks and the ranges of values.
pub const LABEL_SIZE: f32 = 10.0;
pub const LABEL_INSET: f32 = 12.0;
/// The alpha of the background of a label. A little of the data shows through the background.
pub const CHIP: f32 = 0.85;
/// The space between the text of a label and the edge of its background.
pub const CHIP_PADDING: f32 = 4.0;
/// The space between the background of a label at the end of a lane and the end of the lane.
pub const CHIP_EDGE: f32 = LABEL_INSET - CHIP_PADDING;
/// The height of the background of a label, as a part of the size of its text.
pub const CHIP_LINE: f32 = 1.3;

/// The box behind a text at a place, with its left edge, top, width and height.
pub fn chip((x, y): (f32, f32), align: Align, width: f32, size: f32) -> (f32, f32, f32, f32) {
    let start = match align {
        Align::Start => x,
        Align::Center => x - width / 2.0,
        Align::End => x - width,
    };
    let height = (size * CHIP_LINE).round();
    let left = start - CHIP_PADDING;
    (left, y - height / 2.0, width + 2.0 * CHIP_PADDING, height)
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;

    use super::{Align, Font, Hue, LABEL_SIZE, Paint, Primitive, chip, relabeled};

    #[test]
    fn larger_ranges_stay_inside_their_lane() {
        let at = |align, y, size| Primitive::Label {
            x: 1.0,
            y,
            content: Cow::Borrowed("0-9"),
            size,
            align,
        };
        let range = |y, size| at(Align::End, y, size);
        let name = at(Align::Start, 6.0, LABEL_SIZE);
        let marks = vec![
            range(6.0, LABEL_SIZE),
            range(74.0, LABEL_SIZE),
            range(6.0, 9.0),
            name.clone(),
        ];
        let wanted = [range(8.0, 14.0), range(72.0, 14.0), range(6.0, 9.0), name];
        assert_eq!(relabeled(marks.clone(), 80.0, 14.0), wanted);
        assert_eq!(relabeled(marks.clone(), 80.0, LABEL_SIZE), marks);
    }

    #[test]
    fn lowered_primitives_move_down() {
        let primitives = [
            Primitive::Rect {
                x: 1.0,
                y: 2.0,
                width: 3.0,
                height: 4.0,
                paint: Paint::Muted,
            },
            Primitive::Text {
                x: 1.0,
                y: 2.0,
                content: Cow::Borrowed("a"),
                size: 9.0,
                paint: Paint::Text,
                font: Font::Ui,
                align: Align::Start,
            },
            Primitive::Chevron {
                x: 1.0,
                y: 2.0,
                size: 2.0,
                forward: true,
                paint: Paint::Muted,
            },
            Primitive::Label {
                x: 1.0,
                y: 2.0,
                content: Cow::Borrowed("b"),
                size: 9.0,
                align: Align::End,
            },
            Primitive::Note {
                x: 1.0,
                y: 2.0,
                content: Cow::Borrowed("c"),
                size: 9.0,
                align: Align::Center,
                hue: Some(Hue::Green),
            },
            Primitive::Arc {
                from: 1.0,
                to: 9.0,
                base: 2.0,
                rise: 2.0,
                width: 1.0,
                paint: Paint::Muted,
            },
            Primitive::Line {
                from: (1.0, 2.0),
                to: (5.0, 2.0),
                width: 1.0,
                paint: Paint::Muted,
            },
            Primitive::Ribbon {
                corners: [(1.0, 2.0), (3.0, 2.0), (3.0, 2.0), (1.0, 2.0)],
                paint: Paint::Muted,
            },
            Primitive::Path {
                points: vec![(1.0, 7.0), (3.0, 2.0), (3.0, 5.0)],
                width: None,
                paint: Paint::Muted,
            },
        ];
        assert_eq!(
            primitives.clone().map(|primitive| primitive.anchor()),
            [2.0; 9]
        );
        let tops = primitives.map(|primitive| primitive.lowered(10.0).anchor());
        assert_eq!(tops, [12.0; 9]);
    }

    #[test]
    fn the_box_behind_a_text_follows_its_alignment() {
        let at = |align| chip((50.0, 20.0), align, 30.0, 10.0);
        assert_eq!(at(Align::Start), (46.0, 13.5, 38.0, 13.0));
        assert_eq!(at(Align::Center), (31.0, 13.5, 38.0, 13.0));
        assert_eq!(at(Align::End), (16.0, 13.5, 38.0, 13.0));
    }
}
