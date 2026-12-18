//! Species tracks have a row for each species of a multiple alignment, under the reference. Views
//! of single bases show the bases that differ from the reference. In wide views, greys show how
//! many bases align and how many of them are the same.

use std::borrow::Cow;

use genie_core::species::{APART, Comparison, GAP, Lane, NONE};
use genie_core::{Region, Viewport};

use crate::alignments::insertion_marks;
use crate::features::Mode;
use crate::scene::{Align, Base, Font, Paint, Primitive, Shade};
pub use crate::segments::{fit, row_height};

const GAPS_FROM: f64 = 6.0;
const LETTERS_FROM: f64 = 8.0;
const LETTER_SIZE: f32 = 9.0;
/// The size of the dot of a base that is the same as the base of the reference.
const DOT: f32 = 2.0;
const NAME_SIZE: f32 = 9.0;
const NAME_INSET: f32 = 4.0;
/// The most columns of all rows of a wide view. Many rows get wider columns.
const COLUMNS: f64 = 60_000.0;
/// The grey of aligned bases that are all the same as the reference.
const DARKEST: f32 = 75.0;
/// The grey of aligned bases that are no more like the reference than other bases.
const LIGHTEST: f32 = 10.0;
/// The share of the same bases that gets the lightest grey.
const UNLIKE: f32 = 0.4;
/// Greys go in steps of this size, so that neighbor columns can be one bar.
const STEP: f32 = 5.0;
/// The fewest bases that tell how like the reference a species is. A column with fewer bases also
/// counts the bases near it.
const NEAR: u64 = 20;

/// A row of the track, with the name of its species and its lane in the loaded data.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Row {
    pub label: String,
    pub lane: Option<usize>,
}

/// What a wide view shows in a column of a row.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Column {
    Empty,
    /// Only bases of the reference that the species does not have.
    Gaps,
    /// The grey of the aligned bases.
    Bar(u8),
}

/// The rows of the species in the view. Expanded rows have the names of the species.
pub fn scene(
    viewport: Viewport,
    comparison: &Comparison,
    rows: &[Row],
    mode: Mode,
) -> Vec<Primitive> {
    let height = row_height(mode, rows.len());
    let size = bar_size(height);
    let single = comparison.step == 1 && viewport.scale() <= 1.0;
    let (mut primitives, mut marks) = (Vec::new(), Vec::new());
    let shown = viewport.visible().intersection(comparison.region);
    if let Some(shown) = shown.filter(|shown| !shown.is_empty()) {
        for (place, row) in rows.iter().enumerate() {
            let Some(lane) = row.lane else {
                continue;
            };
            let space = (place as f32 * height, size);
            if single {
                bases(
                    viewport,
                    comparison,
                    (lane, shown),
                    space,
                    (&mut primitives, &mut marks),
                );
            } else {
                primitives.extend(greys(viewport, comparison, (lane, rows.len()), space));
            }
        }
    }
    primitives.extend(marks);
    if mode == Mode::Expanded {
        let right = viewport.width() as f32 - NAME_INSET;
        primitives.extend(
            rows.iter()
                .enumerate()
                .map(|(place, row)| Primitive::Label {
                    x: right,
                    y: place as f32 * height + size / 2.0,
                    content: Cow::Owned(row.label.clone()),
                    size: NAME_SIZE,
                    align: Align::End,
                }),
        );
    }
    primitives
}

/// The height of the bar of a row. High rows have a space between them.
fn bar_size(height: f32) -> f32 {
    if height >= 4.0 { height - 1.0 } else { height }
}

/// What a row of single bases draws for a base of the reference.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    Nothing,
    Aligned,
    Gap,
    Apart,
}

impl Kind {
    fn of(cell: u8) -> Self {
        match cell {
            NONE => Self::Nothing,
            GAP => Self::Gap,
            APART => Self::Apart,
            _ => Self::Aligned,
        }
    }
}

/// The row of a species in a view of single bases. The aligned bases are a bar, where a dot marks
/// the same base and a colored letter marks another base. One line is a gap of the species, and two
/// lines are bases that do not align.
fn bases(
    viewport: Viewport,
    comparison: &Comparison,
    (lane, shown): (usize, Region),
    (top, size): (f32, f32),
    (primitives, marks): (&mut Vec<Primitive>, &mut Vec<Primitive>),
) {
    let pixels = 1.0 / viewport.scale();
    let width = if pixels >= GAPS_FROM {
        pixels - 1.0
    } else {
        pixels
    } as f32;
    let letters = pixels >= LETTERS_FROM && size > LETTER_SIZE;
    let px = |position: u64| viewport.to_px(position as f64) as f32;
    let bar = |(start, end): (u64, u64), y: f32, height: f32, paint: Paint| Primitive::Rect {
        x: px(start),
        y,
        width: px(end) - px(start),
        height,
        paint,
    };
    let middle = top + size / 2.0;
    let mut start = shown.start();
    while start < shown.end() {
        let kind = Kind::of(comparison.cell(lane, start));
        let end = (start + 1..shown.end())
            .find(|position| Kind::of(comparison.cell(lane, *position)) != kind)
            .unwrap_or(shown.end());
        let run = (start, end);
        match kind {
            Kind::Nothing => {}
            Kind::Aligned => {
                primitives.push(bar(run, top, size, Paint::Plain(Shade::Full)));
                for position in start..end {
                    let x = px(position);
                    let center = x + width / 2.0;
                    if comparison.same(lane, position) {
                        if letters {
                            marks.push(Primitive::Rect {
                                x: center - DOT / 2.0,
                                y: middle - DOT / 2.0,
                                width: DOT,
                                height: DOT,
                                paint: Paint::Muted,
                            });
                        }
                        continue;
                    }
                    let cell = comparison.cell(lane, position);
                    let base = Base::from_byte(cell);
                    primitives.push(Primitive::Rect {
                        x,
                        y: top,
                        width: width.max(1.0),
                        height: size,
                        paint: Paint::Base(base),
                    });
                    if letters {
                        marks.push(Primitive::Text {
                            x: center,
                            y: middle,
                            content: Cow::Owned(char::from(cell).to_string()),
                            size: LETTER_SIZE,
                            paint: Paint::OnBase(base),
                            font: Font::MonoStrong,
                            align: Align::Center,
                        });
                    }
                }
            }
            Kind::Gap => primitives.push(bar(run, middle - 0.5, 1.0, Paint::Text)),
            Kind::Apart if size >= 4.0 => {
                primitives.push(bar(run, middle - 1.5, 1.0, Paint::Muted));
                primitives.push(bar(run, middle + 0.5, 1.0, Paint::Muted));
            }
            Kind::Apart => primitives.push(bar(run, middle - 0.5, 1.0, Paint::Muted)),
        }
        start = end;
    }
    let (boxes, lengths) = insertion_marks(
        viewport,
        inserted(&comparison.lanes[lane], shown),
        (top, size),
        (size > LETTER_SIZE, pixels),
    );
    primitives.extend(boxes);
    marks.extend(lengths);
}

/// The insertions of a lane on a part of the reference, also at its end.
fn inserted(lane: &Lane, shown: Region) -> &[(u64, u32)] {
    let first = lane
        .insertions
        .partition_point(|(at, _)| *at < shown.start());
    let last = lane
        .insertions
        .partition_point(|(at, _)| *at <= shown.end());
    &lane.insertions[first..last.max(first)]
}

/// The bars of a species in a wide view. A bar is darker when more bases of the reference align,
/// and when more of them are the same.
fn greys(
    viewport: Viewport,
    comparison: &Comparison,
    (lane, rows): (usize, usize),
    (top, size): (f32, f32),
) -> Vec<Primitive> {
    let width = viewport.width();
    let wide = (rows as f64 * width / COLUMNS).ceil().max(1.0);
    let mut primitives = Vec::new();
    let (mut last, mut from) = (Column::Empty, 0.0);
    let mut close = |column: Column, from: f64, to: f64| {
        let rect = |y: f32, height: f32, paint: Paint| Primitive::Rect {
            x: from as f32,
            y,
            width: (to - from) as f32,
            height,
            paint,
        };
        match column {
            Column::Empty => {}
            Column::Gaps => {
                primitives.push(rect(top + size / 2.0 - 0.5, 1.0, Paint::Muted));
            }
            Column::Bar(ink) => primitives.push(rect(top, size, Paint::Stain(ink))),
        }
    };
    for number in 0..(width / wide).ceil() as u64 {
        let x = number as f64 * wide;
        let column = span(viewport, (x, x + wide))
            .map_or(Column::Empty, |span| column(comparison, lane, span, size));
        if column != last {
            close(last, from, x);
            (last, from) = (column, x);
        }
    }
    close(last, from, width);
    primitives
}

/// The bases of the reference between two places of the view, with at least one base.
fn span(viewport: Viewport, (from, to): (f64, f64)) -> Option<Region> {
    let length = viewport.length() as f64;
    let start = viewport.to_bp(from).floor();
    let end = viewport.to_bp(to).floor().max(start + 1.0);
    let (start, end) = (start.max(0.0), end.min(length));
    (start < end).then(|| Region::between(start as u64, end as u64))
}

/// What a wide view shows for the bases of a column.
fn column(comparison: &Comparison, lane: usize, span: Region, size: f32) -> Column {
    let share = comparison.share(lane, span);
    if share.aligned == 0 {
        return if share.gaps > 0 && size >= 4.0 {
            Column::Gaps
        } else {
            Column::Empty
        };
    }
    let whole = comparison.counted(span).map_or(0, Region::len).max(1);
    let part = (share.aligned as f32 / whole as f32).min(1.0);
    let near = comparison.share(lane, around(span));
    let same = near.same as f32 / near.aligned.max(1) as f32;
    let alike = (same - UNLIKE).max(0.0) / (1.0 - UNLIKE);
    let ink = part * (LIGHTEST + alike * (DARKEST - LIGHTEST));
    Column::Bar(((ink / STEP).round().max(1.0) * STEP) as u8)
}

/// The bases of a column, with the bases near them when the column has only a few.
fn around(span: Region) -> Region {
    let more = NEAR.saturating_sub(span.len());
    let start = span.start().saturating_sub(more / 2);
    Region::between(start, span.end().saturating_add(more.div_ceil(2)))
}

/// The row under a point, and the bases of the reference there. A wide view gives the bases of a
/// few pixels.
pub fn hit(
    viewport: Viewport,
    rows: usize,
    mode: Mode,
    (x, y): (f32, f32),
) -> Option<(usize, Region)> {
    if y < 0.0 {
        return None;
    }
    let row = (y / row_height(mode, rows)).floor() as usize;
    let reach = if viewport.scale() <= 1.0 { 0.0 } else { 1.0 };
    let x = f64::from(x);
    let span = span(viewport, (x - reach, x + reach))?;
    (row < rows).then_some((row, span))
}

#[cfg(test)]
mod tests {
    use genie_core::species::{Bases, Block, Builder, Comparison, Sequence};
    use genie_core::{Region, Strand, Viewport};

    use super::{Row, hit, scene};
    use crate::features::Mode;
    use crate::scene::{Base, Paint, Primitive, Shade};

    fn sequence<'a>(species: &'a str, start: u64, bases: Bases<'a>) -> Sequence<'a> {
        let size = match bases {
            Bases::Aligned(text) => text.iter().filter(|base| **base != b'-').count() as u64,
            Bases::Gap => 0,
            Bases::Apart => 12,
        };
        Sequence {
            species,
            contig: "chr1",
            start,
            size,
            strand: Strand::Forward,
            length: 10_000,
            bases,
        }
    }

    /// Ten bases of the reference from 100, with five species.
    fn compared(region: Region, step: u64) -> Comparison {
        let mut builder = Builder::new(region, step);
        builder.add(&Block {
            reference: sequence("hg38", 100, Bases::Aligned(b"ACGT--ACGTAC")),
            others: vec![
                sequence("panTro6", 500, Bases::Aligned(b"ACGT--ACGTAC")),
                sequence("mm39", 800, Bases::Aligned(b"ACTTGG--GTAA")),
                sequence("galGal6", 900, Bases::Gap),
                sequence("danRer11", 40, Bases::Apart),
            ],
        });
        builder.finish()
    }

    fn rows(lanes: &[Option<usize>]) -> Vec<Row> {
        lanes
            .iter()
            .enumerate()
            .map(|(place, lane)| Row {
                label: format!("species {place}"),
                lane: *lane,
            })
            .collect()
    }

    fn view(start: u64, end: u64, width: f64) -> Viewport {
        Viewport::new(100_000, width).show(Region::between(start, end))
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

    fn words(primitives: &[Primitive]) -> Vec<(String, f32, f32)> {
        primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Text { content, x, y, .. } | Primitive::Label { content, x, y, .. } => {
                    Some((content.to_string(), *x, *y))
                }
                _ => None,
            })
            .collect()
    }

    /// A view of 10 px for each base has the bars, the dots, the letters and the lines.
    #[test]
    fn single_bases_show_what_differs_from_the_reference() {
        let region = Region::between(100, 110);
        let comparison = compared(region, 1);
        let drawn = scene(
            view(100, 110, 100.0),
            &comparison,
            &rows(&[Some(0), Some(1), Some(2), Some(3), None]),
            Mode::Expanded,
        );
        let found = rects(&drawn);
        let plain = Paint::Plain(Shade::Full);
        let bars: Vec<[f32; 4]> = found
            .iter()
            .filter(|(_, paint)| *paint == plain)
            .map(|(place, _)| *place)
            .collect();
        assert_eq!(
            bars,
            [
                [0.0, 0.0, 100.0, 11.0],
                [0.0, 12.0, 40.0, 11.0],
                [60.0, 12.0, 40.0, 11.0]
            ]
        );
        // The mouse has T for G and A for C, and two bases more before the fifth base.
        assert!(found.contains(&([20.0, 12.0, 9.0, 11.0], Paint::Base(Base::T))));
        assert!(found.contains(&([90.0, 12.0, 9.0, 11.0], Paint::Base(Base::A))));
        assert!(found.contains(&([39.0, 12.0, 2.0, 11.0], Paint::Insertion)));
        assert!(found.contains(&([40.0, 17.0, 20.0, 1.0], Paint::Text)));
        // The chicken has no bases, and the bases of the zebrafish do not align.
        assert!(found.contains(&([0.0, 29.0, 100.0, 1.0], Paint::Text)));
        let lines: Vec<f32> = found
            .iter()
            .filter(|([_, y, width, _], paint)| {
                *paint == Paint::Muted && *width > 50.0 && *y > 36.0
            })
            .map(|([_, y, ..], _)| *y)
            .collect();
        assert_eq!(lines, [40.0, 42.0]);
        let dots = found
            .iter()
            .filter(|([.., height], paint)| *paint == Paint::Muted && *height > 1.0)
            .count();
        assert_eq!(dots, 10 + 6);
        let words = words(&drawn);
        let letters: Vec<&str> = words
            .iter()
            .map(|(word, ..)| word.as_str())
            .take(2)
            .collect();
        assert_eq!(letters, ["T", "A"]);
        // A species without data in the view keeps its row and its name.
        assert_eq!(words[6], ("species 4".to_owned(), 96.0, 53.5));
        assert_eq!(words.len(), 2 + 5);
    }

    #[test]
    fn small_bases_have_no_dots_or_letters_and_squished_rows_have_no_names() {
        let comparison = compared(Region::between(100, 110), 1);
        let drawn = scene(
            view(100, 120, 40.0),
            &comparison,
            &rows(&[Some(0), Some(1)]),
            Mode::Squished,
        );
        assert_eq!(words(&drawn), []);
        let found = rects(&drawn);
        assert!(found.contains(&([4.0, 6.0, 2.0, 5.0], Paint::Base(Base::T))));
        assert!(found.iter().all(|(_, paint)| *paint != Paint::Muted));
    }

    /// In a wide view, a column of 1 px has several bases of the reference. Each of the two columns
    /// of the mouse has 4 of 5 bases that align, or 4 of 6 with bins of 2 bases. Near them, 8 bases
    /// align, and 6 of those are the same.
    #[test]
    fn wide_views_show_greys_for_the_bases_that_align() {
        let region = Region::between(100, 110);
        for (step, ink) in [(1, 40), (2, 30)] {
            let drawn = scene(
                view(100, 120, 4.0),
                &compared(region, step),
                &rows(&[Some(0), Some(1), Some(2)]),
                Mode::Expanded,
            );
            // The chimp has all bases, and the gaps of the chicken are a line.
            assert_eq!(
                rects(&drawn),
                [
                    ([0.0, 0.0, 2.0, 11.0], Paint::Stain(75)),
                    ([0.0, 12.0, 2.0, 11.0], Paint::Stain(ink)),
                    ([0.0, 29.0, 2.0, 1.0], Paint::Muted)
                ],
                "step {step}"
            );
        }
    }

    /// One base that differs does not make a light column in a row that is the same around it.
    #[test]
    fn single_differences_do_not_show_as_stripes_in_wide_views() {
        let reference = vec![b'A'; 400];
        let mut near = reference.clone();
        near[200] = b'C';
        let mut builder = Builder::new(Region::between(0, 400), 1);
        builder.add(&Block {
            reference: sequence("hg38", 0, Bases::Aligned(&reference)),
            others: vec![sequence("panTro6", 0, Bases::Aligned(&near))],
        });
        let drawn = scene(
            view(0, 400, 200.0),
            &builder.finish(),
            &rows(&[Some(0)]),
            Mode::Squished,
        );
        let greys: Vec<Paint> = rects(&drawn).into_iter().map(|(_, paint)| paint).collect();
        assert_eq!(
            greys,
            [Paint::Stain(75), Paint::Stain(70), Paint::Stain(75)]
        );
    }

    #[test]
    fn equal_columns_are_one_bar_and_many_rows_have_wide_columns() {
        let text = vec![b'A'; 4_000];
        let mut builder = Builder::new(Region::between(0, 4_000), 1);
        builder.add(&Block {
            reference: sequence("hg38", 0, Bases::Aligned(&text)),
            others: vec![sequence("panTro6", 0, Bases::Aligned(&text))],
        });
        let comparison = builder.finish();
        let draw = |count: usize| {
            scene(
                view(0, 4_000, 1_000.0),
                &comparison,
                &rows(&vec![Some(0); count]),
                Mode::Squished,
            )
        };
        assert_eq!(draw(1).len(), 1);
        assert_eq!(draw(200).len(), 200);
    }

    #[test]
    fn points_give_the_row_and_the_bases_there() {
        let single = view(100, 110, 100.0);
        let at = |x, y| hit(single, 3, Mode::Expanded, (x, y));
        assert_eq!(at(25.0, 13.0), Some((1, Region::between(102, 103))));
        assert_eq!(at(25.0, 36.5), None);
        assert_eq!(at(25.0, -1.0), None);
        let wide = view(0, 10_000, 1_000.0);
        assert_eq!(
            hit(wide, 3, Mode::Expanded, (50.0, 1.0)),
            Some((0, Region::between(490, 510)))
        );
        assert_eq!(hit(wide, 3, Mode::Expanded, (-5.0, 1.0)), None);
    }
}
