use std::borrow::Cow;

use genie_core::signal::{Bin, Summary, slice};
use genie_core::{Region, Viewport};

use crate::scene::{Align, Hue, LABEL_INSET, LABEL_SIZE, Paint, Primitive};

pub const HEIGHT: f32 = 48.0;

const LINE: f32 = 2.0;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Style {
    #[default]
    Bars,
    Line,
}

/// The names of the styles in sessions and in the options of web pages.
pub const STYLES: [(&str, Style); 2] = [("bars", Style::Bars), ("line", Style::Line)];

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Scale {
    pub min: f32,
    pub max: f32,
}

impl Scale {
    /// The range from one number to a higher one, or nothing for other numbers.
    pub fn between(min: f32, max: f32) -> Option<Self> {
        (min.is_finite() && max.is_finite() && max > min).then_some(Self { min, max })
    }

    /// The two numbers of the range as text, for the fields of a menu.
    pub fn texts(self) -> (String, String) {
        (number(self.min), number(self.max))
    }

    #[must_use]
    pub fn union(self, other: Self) -> Self {
        Self {
            min: self.min.min(other.min),
            max: self.max.max(other.max),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Column {
    pub x: f32,
    pub width: f32,
    pub span: Region,
    pub bin: Bin,
}

fn same(a: &Column, b: Bin, span: Region) -> bool {
    let near = |x: f64, y: f64| (x - y).abs() <= 1e-9 * x.abs().max(1.0);
    let cover = |bin: Bin, span: Region| bin.count / span.len() as f64;
    a.bin.min.to_bits() == b.min.to_bits()
        && a.bin.max.to_bits() == b.max.to_bits()
        && near(a.bin.mean(), b.mean())
        && near(cover(a.bin, a.span), cover(b, span))
}

pub fn columns(viewport: Viewport, summaries: &[Summary]) -> Vec<Column> {
    let visible = viewport.visible();
    let left = viewport.to_px(visible.start() as f64).floor().max(0.0) as u64;
    let right = viewport
        .to_px(visible.end() as f64)
        .ceil()
        .min(viewport.width()) as u64;
    let mut found: Vec<Column> = Vec::new();
    let mut first = 0;
    for pixel in left..right {
        let from = viewport.to_bp(pixel as f64).floor().max(0.0) as u64;
        let to = (viewport.to_bp((pixel + 1) as f64).floor() as u64).max(from + 1);
        while summaries
            .get(first)
            .is_some_and(|summary| summary.span.end() <= from)
        {
            first += 1;
        }
        let span = Region::between(from, to);
        let Some(bin) = slice(&summaries[first..], span) else {
            continue;
        };
        let x = pixel as f32;
        match found.last_mut() {
            Some(last) if same(last, bin, span) && (last.x + last.width - x).abs() < 0.5 => {
                last.width += 1.0;
                if span.start() >= last.span.end() {
                    last.bin.count += bin.count;
                    last.bin.sum += bin.sum;
                }
                last.span = last.span.hull(span);
            }
            _ => found.push(Column {
                x,
                width: 1.0,
                span,
                bin,
            }),
        }
    }
    found
}

pub fn density(columns: Vec<Column>) -> Vec<Column> {
    columns
        .into_iter()
        .map(|mut column| {
            let bases = column.span.len() as f64;
            let mean = (column.bin.sum / bases) as f32;
            column.bin = Bin {
                count: bases,
                min: mean,
                max: mean,
                sum: column.bin.sum,
            };
            column
        })
        .collect()
}

/// How a signal track shows its values against the values of another signal track. A ratio adds
/// 1 to each value, so that a value of 0 gives no infinity.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Operation {
    /// The log2 of the ratio of the two values, each plus 1.
    Log2Ratio,
    /// The ratio of the two values, each plus 1.
    Ratio,
    /// The first value less the second value.
    Difference,
    /// For two bedMethyl tracks, the methylation difference of their groups at each site, with
    /// the read counts and a test. Pixels of values show the difference of the values.
    Methylation,
}

impl Operation {
    pub const ALL: [Self; 4] = [
        Self::Log2Ratio,
        Self::Ratio,
        Self::Difference,
        Self::Methylation,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Self::Log2Ratio => "log2 ratio",
            Self::Ratio => "ratio",
            Self::Difference => "difference",
            Self::Methylation => "methylation difference",
        }
    }

    /// The label with a capital letter, for the start of a line.
    pub fn title(self) -> &'static str {
        match self {
            Self::Log2Ratio => "Log2 ratio",
            Self::Ratio => "Ratio",
            Self::Difference => "Difference",
            Self::Methylation => "Methylation difference",
        }
    }

    fn apply(self, own: f64, other: f64) -> f64 {
        match self {
            Self::Log2Ratio => ((own + 1.0) / (other + 1.0)).log2(),
            Self::Ratio => (own + 1.0) / (other + 1.0),
            Self::Difference | Self::Methylation => own - other,
        }
    }
}

/// The columns of a track against the columns of another track in the same view. Each stretch
/// of pixels where both have a value gets the operation of their two means.
pub fn compare(
    viewport: Viewport,
    own: &[Column],
    other: &[Column],
    operation: Operation,
) -> Vec<Column> {
    let mut found: Vec<Column> = Vec::new();
    let mut theirs = 0;
    for column in own {
        let end = column.x + column.width;
        let mut x = column.x;
        while x < end {
            while other
                .get(theirs)
                .is_some_and(|their| their.x + their.width <= x)
            {
                theirs += 1;
            }
            let Some(their) = other.get(theirs).filter(|their| their.x < end) else {
                break;
            };
            let (from, to) = (x.max(their.x), end.min(their.x + their.width));
            let value = operation.apply(column.bin.mean(), their.bin.mean());
            if value.is_finite() {
                push_value(&mut found, viewport, (from, to), value);
            }
            x = to;
        }
    }
    found
}

/// Adds a stretch of pixels with a value as a column of its own. When the last column ends there
/// with the same value, the stretch becomes a part of that column.
fn push_value(found: &mut Vec<Column>, viewport: Viewport, (from, to): (f32, f32), value: f64) {
    let base = |x: f32| viewport.to_bp(f64::from(x)).floor().max(0.0) as u64;
    let span = Region::between(base(from), base(to).max(base(from) + 1));
    let level = value as f32;
    if let Some(last) = found.last_mut()
        && (last.x + last.width - from).abs() < 0.5
        && last.bin.min.to_bits() == level.to_bits()
    {
        last.width = to - last.x;
        last.span = last.span.hull(span);
        return;
    }
    found.push(Column {
        x: from,
        width: to - from,
        span,
        bin: Bin {
            count: 1.0,
            min: level,
            max: level,
            sum: value,
        },
    });
}

pub fn range(columns: &[Column]) -> Option<Scale> {
    let first = columns.first()?;
    let (min, max) = columns
        .iter()
        .fold((first.bin.min, first.bin.max), |(min, max), column| {
            (min.min(column.bin.min), max.max(column.bin.max))
        });
    let (min, max) = (min.min(0.0), max.max(0.0));
    Some(if max > min {
        Scale { min, max }
    } else {
        Scale { min: 0.0, max: 1.0 }
    })
}

pub fn number(value: f32) -> String {
    let size = value.abs();
    let digits = if size >= 100.0 {
        0
    } else if size >= 10.0 {
        1
    } else if size >= 1.0 {
        2
    } else {
        3
    };
    let text = format!("{value:.digits$}");
    if text.contains('.') {
        text.trim_end_matches('0').trim_end_matches('.').to_owned()
    } else {
        text
    }
}

/// The number that somebody typed in a field of a range. It can have commas.
pub fn typed(text: &str) -> Option<f32> {
    let number = text.trim().replace(',', "").parse::<f32>().ok()?;
    number.is_finite().then_some(number)
}

/// The range of a scale as text, for example "0-30.9".
pub fn label(scale: Scale) -> String {
    if scale.min == 0.0 {
        format!("0-{}", number(scale.max))
    } else {
        format!("{} to {}", number(scale.min), number(scale.max))
    }
}

pub fn scene(
    columns: &[Column],
    scale: Scale,
    style: Style,
    hue: Hue,
    height: f32,
    width: f32,
) -> Vec<Primitive> {
    let usable = height - 1.0;
    let y = |value: f32| to_y(scale, usable, value);
    let bar = |x: f32, width: f32, from: f32, to: f32, paint: Paint| {
        let (top, bottom) = (y(from.max(to)), y(from.min(to)));
        (bottom > top).then_some(Primitive::Rect {
            x,
            y: top,
            width,
            height: bottom - top,
            paint,
        })
    };
    let mut primitives = Vec::new();
    let mut previous: Option<(f32, f32)> = None;
    for column in columns {
        let mean = column.bin.mean() as f32;
        let (x, size) = (column.x, column.width);
        if style == Style::Bars {
            let (low, high) = (column.bin.min.min(0.0), column.bin.max.max(0.0));
            primitives.extend(bar(x, size, low, high, Paint::Tint(hue)));
            primitives.extend(bar(x, size, 0.0, mean, Paint::Hue(hue)));
            continue;
        }
        primitives.extend(bar(x, size, 0.0, mean, Paint::Tint(hue)));
        line(&mut primitives, column, (scale, usable), hue, &mut previous);
    }
    primitives.push(range_label(scale, width));
    primitives
}

pub fn traces(
    layers: &[(&[Column], Hue)],
    scale: Scale,
    height: f32,
    width: f32,
) -> Vec<Primitive> {
    let usable = height - 1.0;
    let mut primitives = Vec::new();
    for (columns, hue) in layers {
        let mut previous = None;
        for column in *columns {
            line(
                &mut primitives,
                column,
                (scale, usable),
                *hue,
                &mut previous,
            );
        }
    }
    primitives.push(range_label(scale, width));
    primitives
}

fn to_y(scale: Scale, usable: f32, value: f32) -> f32 {
    (scale.max - value.clamp(scale.min, scale.max)) / (scale.max - scale.min) * usable
}

fn line(
    primitives: &mut Vec<Primitive>,
    column: &Column,
    (scale, usable): (Scale, f32),
    hue: Hue,
    previous: &mut Option<(f32, f32)>,
) {
    let mean = column.bin.mean() as f32;
    let (x, size) = (column.x, column.width);
    let top = (to_y(scale, usable, mean) - LINE / 2.0).clamp(0.0, (usable - LINE).max(0.0));
    primitives.push(Primitive::Rect {
        x,
        y: top,
        width: size,
        height: LINE,
        paint: Paint::Hue(hue),
    });
    if let Some((right, last)) = *previous
        && (right - x).abs() < 0.5
    {
        primitives.push(Primitive::Rect {
            x: x - 0.5,
            y: last.min(top),
            width: 1.0,
            height: (last - top).abs() + LINE,
            paint: Paint::Hue(hue),
        });
    }
    *previous = Some((x + size, top));
}

fn range_label(scale: Scale, width: f32) -> Primitive {
    Primitive::Label {
        x: width - LABEL_INSET,
        y: LABEL_SIZE / 2.0 + 1.0,
        content: Cow::Owned(label(scale)),
        size: LABEL_SIZE,
        align: Align::End,
    }
}

pub fn hit(columns: &[Column], x: f32) -> Option<Column> {
    columns
        .iter()
        .find(|column| column.x <= x && x < column.x + column.width)
        .copied()
}

#[cfg(test)]
mod tests {
    use genie_core::signal::{Bin, Summary};
    use genie_core::{Region, Viewport};

    use super::{
        Column, Operation, Scale, Style, columns, compare, density, hit, range, scene, traces,
        typed,
    };
    use crate::scene::{Hue, Paint, Primitive};

    fn view(start: u64, end: u64) -> Viewport {
        Viewport::new(1_000_000, 100.0).show(Region::between(start, end))
    }

    fn wide(x: f32, width: f32, mean: f32) -> Column {
        Column {
            width,
            ..column(x, mean, mean, mean)
        }
    }

    #[test]
    fn compared_columns_take_the_operation_of_the_two_means_where_both_have_values() {
        let own = [wide(0.0, 4.0, 3.0), wide(6.0, 1.0, 7.0)];
        let other = [
            wide(0.0, 2.0, 1.0),
            wide(2.0, 2.0, 3.0),
            wide(7.0, 1.0, 9.0),
        ];
        let shown = |own: &[Column], other: &[Column], operation| -> Vec<(f32, f32, f64, Region)> {
            compare(view(0, 100), own, other, operation)
                .iter()
                .map(|column| (column.x, column.width, column.bin.mean(), column.span))
                .collect()
        };
        let (left, right) = (Region::between(0, 2), Region::between(2, 4));
        assert_eq!(
            shown(&own, &other, Operation::Log2Ratio),
            [(0.0, 2.0, 1.0, left), (2.0, 2.0, 0.0, right)]
        );
        assert_eq!(
            shown(&own, &other, Operation::Ratio),
            [(0.0, 2.0, 2.0, left), (2.0, 2.0, 1.0, right)]
        );
        assert_eq!(
            shown(&own, &other, Operation::Difference),
            [(0.0, 2.0, 2.0, left), (2.0, 2.0, 0.0, right)]
        );
        let same = [wide(0.0, 2.0, 3.0), wide(2.0, 2.0, 3.0)];
        assert_eq!(
            shown(&own[..1], &same, Operation::Difference),
            [(0.0, 4.0, 0.0, Region::between(0, 4))]
        );
        assert_eq!(shown(&own, &[], Operation::Ratio), []);
        assert_eq!(Operation::Log2Ratio.label(), "log2 ratio");
    }

    fn value(start: u64, end: u64, value: f32) -> Summary {
        Summary::single(Region::between(start, end), value)
    }

    fn column(x: f32, mean: f32, min: f32, max: f32) -> Column {
        Column {
            x,
            width: 1.0,
            span: Region::between(0, 1),
            bin: Bin {
                count: 1.0,
                min,
                max,
                sum: f64::from(mean),
            },
        }
    }

    fn rects(primitives: &[Primitive]) -> Vec<([f32; 4], Paint)> {
        primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Rect {
                    x,
                    y,
                    width,
                    height,
                    paint,
                } => Some(([*x, *y, *width, *height], *paint)),
                _ => None,
            })
            .collect()
    }

    fn labels(primitives: &[Primitive]) -> Vec<(String, f32)> {
        primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Label { content, x, .. } => Some((content.to_string(), *x)),
                _ => None,
            })
            .collect()
    }

    #[test]
    fn columns_average_the_bases_under_each_pixel() {
        let summaries = [
            value(0, 100, 1.0),
            value(100, 150, 3.0),
            value(150, 200, 5.0),
        ];
        let found = columns(view(0, 200), &summaries);
        let shape: Vec<(f32, f32, f64)> = found
            .iter()
            .map(|column| (column.x, column.width, column.bin.mean()))
            .collect();
        assert_eq!(
            shape,
            [(0.0, 50.0, 1.0), (50.0, 25.0, 3.0), (75.0, 25.0, 5.0)]
        );
        assert_eq!(found[1].span, Region::between(100, 150));
        let zoomed = columns(view(10, 20), &[value(12, 13, 2.0)]);
        assert_eq!(zoomed.len(), 1);
        assert_eq!((zoomed[0].x, zoomed[0].width), (20.0, 10.0));
    }

    #[test]
    fn pixels_with_the_same_value_make_one_column() {
        let found = columns(view(0, 150), &[value(30, 60, 2.0), value(60, 90, 2.5)]);
        let shape: Vec<(f32, f32, Region)> = found
            .iter()
            .map(|column| (column.x, column.width, column.span))
            .collect();
        assert_eq!(
            shape,
            [
                (20.0, 20.0, Region::between(30, 60)),
                (40.0, 20.0, Region::between(60, 90)),
            ]
        );
        assert!((found[0].bin.mean() - 2.0).abs() < 1e-9);
        assert!((found[0].bin.count - 30.0).abs() < 1e-9);
    }

    #[test]
    fn density_counts_every_base_of_the_pixel() {
        let shown = density(columns(
            view(0, 10_000),
            &[value(0, 10, 1.0), value(5, 10, 1.0)],
        ));
        assert_eq!(shown.len(), 1);
        let bin = shown[0].bin;
        assert!((bin.mean() - 0.15).abs() < 1e-9, "{}", bin.mean());
        assert!((f64::from(bin.max) - 0.15).abs() < 1e-6);
        assert!((f64::from(bin.min) - 0.15).abs() < 1e-6);
        let sparse = [value(0, 10, 1.0), value(100, 150, 1.0)];
        let shown = density(columns(view(0, 10_000), &sparse));
        let means: Vec<f64> = shown.iter().map(|column| column.bin.mean()).collect();
        assert_eq!(means.len(), 2);
        assert!(
            (means[0] - 0.1).abs() < 1e-9 && (means[1] - 0.5).abs() < 1e-9,
            "{means:?}"
        );
    }

    #[test]
    fn bars_reach_the_mean_and_the_tint_reaches_the_max() {
        let scale = Scale { min: 0.0, max: 4.0 };
        let found = rects(&scene(
            &[column(5.0, 2.0, 1.0, 4.0)],
            scale,
            Style::Bars,
            Hue::Green,
            41.0,
            100.0,
        ));
        assert_eq!(
            found,
            [
                ([5.0, 0.0, 1.0, 40.0], Paint::Tint(Hue::Green)),
                ([5.0, 20.0, 1.0, 20.0], Paint::Hue(Hue::Green)),
            ]
        );
    }

    #[test]
    fn negative_values_hang_from_the_zero_line() {
        let scale = Scale {
            min: -2.0,
            max: 2.0,
        };
        let found = rects(&scene(
            &[column(0.0, -1.0, -2.0, 0.0)],
            scale,
            Style::Bars,
            Hue::Blue,
            41.0,
            100.0,
        ));
        assert_eq!(
            found,
            [
                ([0.0, 20.0, 1.0, 20.0], Paint::Tint(Hue::Blue)),
                ([0.0, 20.0, 1.0, 10.0], Paint::Hue(Hue::Blue)),
            ]
        );
    }

    #[test]
    fn lines_follow_the_mean() {
        let scale = Scale { min: 0.0, max: 4.0 };
        let shown = [column(0.0, 2.0, 2.0, 2.0), column(1.0, 4.0, 4.0, 4.0)];
        let found = rects(&scene(&shown, scale, Style::Line, Hue::Blue, 41.0, 100.0));
        let lines: Vec<[f32; 4]> = found
            .iter()
            .filter(|(_, paint)| *paint == Paint::Hue(Hue::Blue))
            .map(|(rect, _)| *rect)
            .collect();
        assert_eq!(lines[0], [0.0, 19.0, 1.0, 2.0]);
        assert_eq!(lines[1], [1.0, 0.0, 1.0, 2.0]);
        assert_eq!(lines[2], [0.5, 0.0, 1.0, 21.0]);
        assert!(found.contains(&([0.0, 20.0, 1.0, 20.0], Paint::Tint(Hue::Blue))));
    }

    #[test]
    fn traces_draw_a_line_for_each_layer_and_one_range() {
        let scale = Scale { min: 0.0, max: 4.0 };
        let low = [column(0.0, 2.0, 2.0, 2.0)];
        let high = [column(0.0, 4.0, 4.0, 4.0)];
        let shown = traces(
            &[(&low[..], Hue::Blue), (&high[..], Hue::Green)],
            scale,
            41.0,
            100.0,
        );
        assert_eq!(
            rects(&shown),
            [
                ([0.0, 19.0, 1.0, 2.0], Paint::Hue(Hue::Blue)),
                ([0.0, 0.0, 1.0, 2.0], Paint::Hue(Hue::Green)),
            ]
        );
        assert_eq!(labels(&shown), [("0-4".to_owned(), 88.0)]);
    }

    #[test]
    fn the_range_covers_zero_and_the_highest_max() {
        assert_eq!(range(&[]), None);
        let positive = [column(0.0, 2.0, 1.0, 5.0), column(1.0, 3.0, 2.0, 4.0)];
        assert_eq!(range(&positive), Some(Scale { min: 0.0, max: 5.0 }));
        let mixed = [column(0.0, -1.0, -3.0, 0.5), column(1.0, 3.0, 2.0, 4.0)];
        assert_eq!(
            range(&mixed),
            Some(Scale {
                min: -3.0,
                max: 4.0
            })
        );
        let flat = [column(0.0, 0.0, 0.0, 0.0)];
        assert_eq!(range(&flat), Some(Scale { min: 0.0, max: 1.0 }));
        let linked = Scale { min: 0.0, max: 5.0 }.union(Scale {
            min: -3.0,
            max: 4.0,
        });
        assert_eq!(
            linked,
            Scale {
                min: -3.0,
                max: 5.0
            }
        );
    }

    /// The fields of a range show its two numbers. Typed numbers can have commas.
    #[test]
    fn typed_ranges_need_two_numbers_with_the_higher_last() {
        assert_eq!(typed(" 1,250.5 "), Some(1250.5));
        assert_eq!(typed("-2"), Some(-2.0));
        for wrong in ["", "many", "inf", "NaN"] {
            assert_eq!(typed(wrong), None, "{wrong}");
        }
        let scale = Scale {
            min: -3.25,
            max: 1250.0,
        };
        assert_eq!(Scale::between(-3.25, 1250.0), Some(scale));
        assert_eq!(scale.texts(), ("-3.25".to_owned(), "1250".to_owned()));
        for (min, max) in [
            (4.0, 4.0),
            (4.0, 2.0),
            (0.0, f32::INFINITY),
            (f32::NAN, 1.0),
        ] {
            assert_eq!(Scale::between(min, max), None, "{min} {max}");
        }
    }

    #[test]
    fn labels_show_the_range_at_the_right() {
        let shown = [column(0.0, 1.0, 1.0, 1.0)];
        let label = |scale| labels(&scene(&shown, scale, Style::Bars, Hue::Blue, 41.0, 100.0));
        assert_eq!(
            label(Scale {
                min: 0.0,
                max: 12.5
            }),
            [("0-12.5".to_owned(), 88.0)]
        );
        assert_eq!(
            label(Scale {
                min: -3.25,
                max: 1250.0
            }),
            [("-3.25 to 1250".to_owned(), 88.0)]
        );
        assert_eq!(
            label(Scale {
                min: 0.0,
                max: 0.0312
            }),
            [("0-0.031".to_owned(), 88.0)]
        );
    }

    #[test]
    fn hits_find_the_column_under_the_pointer() {
        let shown = [column(0.0, 1.0, 1.0, 1.0), column(5.0, 2.0, 2.0, 2.0)];
        assert_eq!(hit(&shown, 5.5), Some(shown[1]));
        assert_eq!(hit(&shown, 3.0), None);
    }
}
