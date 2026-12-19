//! The labels that somebody adds to a track. A label is a text, an arrow with a text at its tail,
//! or a bracket with a text over it.

use std::borrow::Cow;

use genie_core::{Form, Region, Viewport};

use crate::scene::{Align, CHIP_LINE, CHIP_PADDING, Hue, Paint, Primitive, chip};
use crate::svg::{Face, Measure};

/// The width of the line of an arrow and of a bracket.
const LINE: f32 = 1.5;
/// The length of the head of an arrow, and half of its width.
const HEAD: (f32, f32) = (7.0, 3.5);
/// The height of the two ends of a bracket.
const END: f32 = 5.0;
/// The space between a mark and its text.
const GAP: f32 = 4.0;
/// The distance from a mark at which the pointer still takes it.
const REACH: f32 = 5.0;
/// The width of the dot of a note, and the width with the ring around it.
const DOT: f32 = 6.0;
const RING: f32 = 9.0;
/// An image shows at most this number of characters of a note.
const LONGEST: usize = 60;
/// The space between the text at the edge of a panel and the edge.
const EDGE: f32 = 1.0;
/// The first size of an arrow from its tip to its tail, for somebody who clicks and does not drag.
const ARROW: (f32, f32) = (40.0, 24.0);
/// The first width of a bracket, for somebody who clicks and does not drag.
const BRACKET: f32 = 60.0;

/// A label of a track.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Label<'a> {
    pub span: Region,
    pub text: &'a str,
    pub hue: Option<Hue>,
    /// The distance from the top of the data in pixels.
    pub top: f32,
    pub form: Form,
}

/// The lane of some labels in a panel.
#[derive(Debug, Clone, Copy)]
pub struct Lane {
    pub viewport: Viewport,
    pub height: f32,
    /// The size of the text.
    pub size: f32,
    pub measure: Measure,
}

/// The part of a label that the pointer takes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Part {
    /// The text, or the line between the two ends.
    Whole,
    /// The tip of an arrow, or the left end of a bracket.
    Start,
    /// The tail of an arrow with its text, or the right end of a bracket.
    End,
}

/// A label at its place in a panel.
#[derive(Debug, Clone)]
pub struct Placed<'a> {
    label: Label<'a>,
    /// The tip and the tail of an arrow, or the left and the right end of a bracket. They are the
    /// same place for a text.
    ends: [(f32, f32); 2],
    /// The place of the text, with its alignment.
    text: (f32, f32, Align),
    /// The size of the text, and its width.
    size: f32,
    width: f32,
}

impl Lane {
    /// Puts a label in the panel. None when the label is not in view.
    pub fn place<'a>(&self, label: &Label<'a>) -> Option<Placed<'a>> {
        let (viewport, height, size) = (self.viewport, self.height, self.size);
        let edge = viewport.width() as f32;
        let left = viewport.to_px(label.span.start() as f64) as f32;
        let right = viewport.to_px(label.span.end() as f64) as f32;
        if right < 0.0 || left > edge {
            return None;
        }
        let half = size * CHIP_LINE / 2.0;
        let inside = |y: f32| y.clamp(0.0, height.max(0.0));
        let (ends, text) = match label.form {
            Form::Text => {
                let at = (f32::midpoint(left, right), inside(label.top));
                ([at, at], (at.0, at.1, Align::Center))
            }
            Form::Arrow { right: dx, down } => {
                let tip = (f32::midpoint(left, right), inside(label.top));
                let tail = (tip.0 + dx, inside(tip.1 + down));
                let text = if dx.abs() >= down.abs() {
                    let away = if dx < 0.0 { -1.0 } else { 1.0 };
                    let align = if dx < 0.0 { Align::End } else { Align::Start };
                    (tail.0 + away * (GAP + CHIP_PADDING), tail.1, align)
                } else {
                    let away = if down < 0.0 { -1.0 } else { 1.0 };
                    (tail.0, tail.1 + away * (half + 1.0), Align::Center)
                };
                ([tip, tail], text)
            }
            Form::Bracket => {
                let top = inside(label.top);
                let middle = f32::midpoint(left.max(0.0), right.min(edge));
                // At the top of a lane, the text has no room over the line. So it goes under it.
                let over = top - half - 1.0;
                let y = if over < half { top + END + half } else { over };
                ([(left, top), (right, top)], (middle, y, Align::Center))
            }
        };
        let mut placed = Placed {
            label: *label,
            ends,
            text,
            size,
            width: (self.measure)(label.text, size, Face::Ui),
        };
        placed.keep_inside(edge, height);
        Some(placed)
    }

    /// The marks of some labels.
    pub fn scene<'a>(&self, labels: impl IntoIterator<Item = Label<'a>>) -> Vec<Primitive> {
        let mut marks = Vec::new();
        for label in labels {
            if let Some(placed) = self.place(&label) {
                placed.marks(&mut marks);
            }
        }
        marks
    }

    /// The dot of the note of a read or of a variant. With a text, as in an image, the text is
    /// beside the dot on the side with more room. A dot under the lane does not show.
    pub fn note(
        &self,
        (x, y): (f32, f32),
        hue: Option<Hue>,
        text: Option<&str>,
        marks: &mut Vec<Primitive>,
    ) {
        if y > self.height {
            return;
        }
        let edge = self.viewport.width() as f32;
        let x = x.min(edge - RING / 2.0).max(RING / 2.0);
        let dot = |width, paint| Primitive::Line {
            from: (x, y),
            to: (x, y),
            width,
            paint,
        };
        marks.push(dot(RING, Paint::Text));
        marks.push(dot(DOT, hue.map_or(Paint::Muted, Paint::Hue)));
        let Some(text) = text else {
            return;
        };
        let cut = text.chars().count() > LONGEST;
        let end = cut.then_some('…');
        let away = RING / 2.0 + 1.0 + CHIP_PADDING;
        let (x, align) = if x > edge / 2.0 {
            (x - away, Align::End)
        } else {
            (x + away, Align::Start)
        };
        let half = self.size * CHIP_LINE / 2.0;
        marks.push(Primitive::Note {
            x,
            y: y.min(self.height - half).max(half),
            content: Cow::Owned(text.chars().take(LONGEST).chain(end).collect()),
            size: self.size,
            align,
            hue,
        });
    }

    /// A label after the pointer took a part of it from one place of the panel to another. The
    /// contig has this length.
    pub fn moved<'a>(
        &self,
        length: u64,
        label: Label<'a>,
        part: Part,
        (from, to): ((f32, f32), (f32, f32)),
    ) -> Label<'a> {
        let (dx, dy) = (to.0 - from.0, to.1 - from.1);
        let (span, viewport) = (label.span, self.viewport);
        let top = (label.top + dy).clamp(0.0, self.height.max(0.0));
        let middle = |span: Region| {
            let (left, right) = (span.start() as f64, span.end() as f64);
            f64::midpoint(viewport.to_px(left), viewport.to_px(right))
        };
        match (label.form, part) {
            (Form::Arrow { right, down }, Part::Start) => {
                // The tail stays where it is.
                let span = self.base(length, middle(span) as f32 + dx);
                let shift = (middle(span) - middle(label.span)) as f32;
                let form = Form::Arrow {
                    right: right - shift,
                    down: down - (top - label.top),
                };
                Label {
                    span,
                    top,
                    form,
                    ..label
                }
            }
            (Form::Arrow { right, down }, Part::End) => Label {
                form: Form::Arrow {
                    right: right + dx,
                    down: down + dy,
                },
                ..label
            },
            (Form::Bracket, Part::Start | Part::End) => {
                let (fixed, loose) = if part == Part::Start {
                    (span.end(), span.start())
                } else {
                    (span.start(), span.end())
                };
                let loose = viewport.to_px(loose as f64) + f64::from(dx);
                let loose = (viewport.to_bp(loose).round().max(0.0) as u64).min(length);
                let (start, end) = (fixed.min(loose), fixed.max(loose));
                let start = start.min(length.saturating_sub(1));
                Label {
                    span: Region::between(start, end.max(start + 1)),
                    ..label
                }
            }
            _ => {
                let bases = span.len().min(length);
                let start = viewport.to_px(span.start() as f64) + f64::from(dx);
                let start = viewport.to_bp(start).round().max(0.0) as u64;
                let start = start.min(length - bases);
                Label {
                    span: Region::between(start, start + bases),
                    top,
                    ..label
                }
            }
        }
    }

    /// The base at a place of the panel, as a span.
    pub fn base(&self, length: u64, x: f32) -> Region {
        let base = self.viewport.to_bp(f64::from(x)).floor().max(0.0) as u64;
        let base = base.min(length.saturating_sub(1));
        Region::between(base, base + 1)
    }

    /// A new label with its first size, for somebody who clicks and does not drag.
    pub fn sized<'a>(&self, length: u64, label: Label<'a>) -> Label<'a> {
        match label.form {
            Form::Text => label,
            Form::Arrow { .. } => {
                let (right, rise) = ARROW;
                let down = if label.top < rise + 2.0 * self.size {
                    rise
                } else {
                    -rise
                };
                Label {
                    form: Form::Arrow { right, down },
                    ..label
                }
            }
            Form::Bracket => {
                let middle = self.viewport.to_px(label.span.start() as f64) as f32;
                let start = self.base(length, middle - BRACKET / 2.0).start();
                let end = self.base(length, middle + BRACKET / 2.0).end();
                Label {
                    span: Region::between(start, end),
                    ..label
                }
            }
        }
    }
}

impl Placed<'_> {
    /// Moves the text of a label in view to the inside of its panel, as far as it fits.
    fn keep_inside(&mut self, edge: f32, height: f32) {
        let (x, y, width, tall) = self.chip();
        if x + width > 0.0 && x < edge {
            let right = (x + width + EDGE - edge).max(0.0);
            self.text.0 -= right.min(x - EDGE).max(0.0);
            self.text.0 += (EDGE - x).max(0.0);
        }
        let down = (EDGE - y).max(0.0);
        let up = (y + tall + EDGE - height).max(0.0);
        self.text.1 += if down > 0.0 {
            down
        } else {
            -up.min((y - EDGE).max(0.0))
        };
    }

    /// The box of the text, with its left edge, its top, its width and its height.
    pub fn chip(&self) -> (f32, f32, f32, f32) {
        let (x, y, align) = self.text;
        chip((x, y), align, self.width, self.size)
    }

    /// The places that the pointer can move on their own. An arrow has its tip and its tail, and a
    /// bracket has its two ends. A text has none.
    pub fn ends(&self) -> &[(f32, f32)] {
        match self.label.form {
            Form::Text => &[],
            Form::Arrow { .. } | Form::Bracket => &self.ends,
        }
    }

    /// The part of the label at a place of the panel.
    pub fn part(&self, (x, y): (f32, f32)) -> Option<Part> {
        let near = |(at, top): (f32, f32)| (x - at).hypot(y - top) <= REACH + 1.0;
        let (left, top, width, tall) = self.chip();
        let in_text = !self.label.text.is_empty()
            && (left..=left + width).contains(&x)
            && (top..=top + tall).contains(&y);
        let on_line = || distance((x, y), self.ends) <= REACH;
        match self.label.form {
            Form::Text => in_text.then_some(Part::Whole),
            _ if near(self.ends[0]) => Some(Part::Start),
            _ if near(self.ends[1]) => Some(Part::End),
            Form::Arrow { .. } if in_text => Some(Part::End),
            _ => (in_text || on_line()).then_some(Part::Whole),
        }
    }

    /// The marks of the label. An arrow and a bracket are in the color of the label, or in the
    /// color of text when it has none.
    pub fn marks(&self, marks: &mut Vec<Primitive>) {
        let paint = self.label.hue.map_or(Paint::Text, Paint::Hue);
        match self.label.form {
            Form::Text => {}
            Form::Arrow { .. } => arrow(self.ends, paint, marks),
            Form::Bracket => {
                let [(left, top), (right, _)] = self.ends;
                let rect = |x, width, height| Primitive::Rect {
                    x,
                    y: top,
                    width,
                    height,
                    paint,
                };
                marks.push(rect(left, (right - left).max(LINE), LINE));
                marks.push(rect(left, LINE, END));
                marks.push(rect((right - LINE).max(left), LINE, END));
            }
        }
        if !self.label.text.is_empty() {
            marks.push(Primitive::Note {
                x: self.text.0,
                y: self.text.1,
                content: Cow::Owned(self.label.text.to_owned()),
                size: self.size,
                align: self.text.2,
                hue: self.label.hue,
            });
        }
    }
}

/// The distance from a place to the line between two ends.
fn distance((x, y): (f32, f32), [(ax, ay), (bx, by)]: [(f32, f32); 2]) -> f32 {
    let (dx, dy) = (bx - ax, by - ay);
    let length = dx * dx + dy * dy;
    let share = if length > 0.0 {
        (((x - ax) * dx + (y - ay) * dy) / length).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (x - ax - share * dx).hypot(y - ay - share * dy)
}

/// An arrow from its tail to its tip. A short arrow is only a head.
fn arrow([tip, tail]: [(f32, f32); 2], paint: Paint, marks: &mut Vec<Primitive>) {
    let (dx, dy) = (tail.0 - tip.0, tail.1 - tip.1);
    let length = dx.hypot(dy);
    let (ux, uy) = if length > 0.0 {
        (dx / length, dy / length)
    } else {
        (0.0, -1.0)
    };
    let (reach, half) = HEAD;
    let neck = (tip.0 + ux * reach, tip.1 + uy * reach);
    if length > reach {
        marks.push(Primitive::Line {
            from: neck,
            to: tail,
            width: LINE,
            paint,
        });
    }
    let side = (-uy * half, ux * half);
    marks.push(Primitive::Ribbon {
        corners: [
            tip,
            (neck.0 + side.0, neck.1 + side.1),
            (neck.0 - side.0, neck.1 - side.1),
            tip,
        ],
        paint,
    });
}

#[cfg(test)]
mod tests {
    use genie_core::{Form, Region, Viewport};

    use super::{Label, Lane, Part};
    use crate::scene::{Align, Hue, Paint, Primitive};
    use crate::svg::Face;

    const LENGTH: u64 = 10_000;

    /// A lane of 100 pixels in a view of 1,000 bases at one pixel each.
    fn lane() -> Lane {
        let measure = |text: &str, size: f32, _: Face| text.chars().count() as f32 * size * 0.5;
        Lane {
            viewport: Viewport::new(LENGTH, 1_000.0).show(Region::between(0, 1_000)),
            height: 100.0,
            size: 10.0,
            measure,
        }
    }

    const STEEP: Form = Form::Arrow {
        right: 0.0,
        down: 30.0,
    };
    const FLAT: Form = Form::Arrow {
        right: 60.0,
        down: -20.0,
    };

    /// The text of a note is beside its dot, on the side with more room.
    #[test]
    fn a_note_is_a_dot_with_its_text_beside_it() {
        let note = |at, text| {
            let mut marks = Vec::new();
            lane().note(at, Some(Hue::Green), text, &mut marks);
            marks
        };
        let dot = |at, width, paint| Primitive::Line {
            from: at,
            to: at,
            width,
            paint,
        };
        let ring = |at| {
            vec![
                dot(at, 9.0, Paint::Text),
                dot(at, 6.0, Paint::Hue(Hue::Green)),
            ]
        };
        assert_eq!(note((300.0, 40.0), None), ring((300.0, 40.0)));
        // The dot stays inside the lane at its left and its right, and it does not move up.
        assert_eq!(note((0.0, 40.0), None), ring((4.5, 40.0)));
        assert_eq!(note((1_000.0, 40.0), None), ring((995.5, 40.0)));
        assert_eq!(note((300.0, 140.0), None), []);
        let text = |at, text| match note(at, Some(text)).pop() {
            Some(Primitive::Note {
                x, align, content, ..
            }) => (x > at.0, align, content.into_owned()),
            other => panic!("{other:?}"),
        };
        assert_eq!(
            text((300.0, 40.0), "here"),
            (true, Align::Start, "here".to_owned())
        );
        assert_eq!(
            text((700.0, 40.0), "here"),
            (false, Align::End, "here".to_owned())
        );
        let (_, _, cut) = text((300.0, 40.0), &"a".repeat(80));
        assert_eq!(cut, format!("{}…", "a".repeat(60)));
    }

    fn label(start: u64, end: u64, form: Form) -> Label<'static> {
        Label {
            span: Region::between(start, end),
            text: "here",
            hue: Some(Hue::Green),
            top: 40.0,
            form,
        }
    }

    fn texts(marks: &[Primitive]) -> Vec<(String, f32, f32, Align)> {
        let texts = marks.iter().filter_map(|mark| match mark {
            Primitive::Note {
                content,
                x,
                y,
                align,
                ..
            } => Some((content.to_string(), *x, *y, *align)),
            _ => None,
        });
        texts.collect()
    }

    fn words(x: f32, y: f32, align: Align) -> Vec<(String, f32, f32, Align)> {
        vec![("here".to_owned(), x, y, align)]
    }

    #[test]
    fn a_text_stands_at_the_middle_of_its_bases() {
        let marks = lane().scene([label(500, 501, Form::Text)]);
        assert_eq!(texts(&marks), words(500.5, 40.0, Align::Center));
        assert_eq!(marks.len(), 1);
        assert_eq!(lane().scene([label(5_000, 5_001, Form::Text)]), []);
    }

    /// The text is beside the tail of a flat arrow, and over or under the tail of a steep one.
    #[test]
    fn an_arrow_has_its_head_at_the_base_and_its_text_at_the_tail() {
        let marks = lane().scene([label(500, 501, FLAT)]);
        let [line, head, _] = &marks[..] else {
            panic!("{marks:?}");
        };
        let Primitive::Line { to, paint, .. } = line else {
            panic!("{line:?}");
        };
        assert_eq!((*to, *paint), ((560.5, 20.0), Paint::Hue(Hue::Green)));
        let Primitive::Ribbon { corners, .. } = head else {
            panic!("{head:?}");
        };
        assert_eq!(corners[0], (500.5, 40.0));
        assert_eq!(texts(&marks), words(568.5, 20.0, Align::Start));
        let marks = lane().scene([label(500, 501, STEEP)]);
        assert_eq!(texts(&marks), words(500.5, 77.5, Align::Center));
    }

    #[test]
    fn a_bracket_spans_its_bases() {
        let plain = Label {
            hue: None,
            ..label(100, 300, Form::Bracket)
        };
        let marks = lane().scene([plain]);
        let rects: Vec<(f32, f32, f32, Paint)> = marks
            .iter()
            .filter_map(|mark| match mark {
                Primitive::Rect {
                    x,
                    width,
                    height,
                    paint,
                    ..
                } => Some((*x, *width, *height, *paint)),
                _ => None,
            })
            .collect();
        assert_eq!(
            rects,
            [
                (100.0, 200.0, 1.5, Paint::Text),
                (100.0, 1.5, 5.0, Paint::Text),
                (298.5, 1.5, 5.0, Paint::Text),
            ]
        );
        assert_eq!(texts(&marks), words(200.0, 32.5, Align::Center));
        // At the top of a lane, the text is under the line.
        let high = Label { top: 2.0, ..plain };
        let marks = lane().scene([high]);
        assert_eq!(texts(&marks), words(200.0, 13.5, Align::Center));
    }

    /// A label near an edge of the panel keeps its whole text in the panel.
    #[test]
    fn texts_stay_inside_the_panel() {
        let long = |start, top| Label {
            text: "a long text",
            top,
            ..label(start, start + 1, Form::Text)
        };
        for (start, top) in [(0, 0.0), (999, 99.0), (3, 500.0)] {
            let placed = lane().place(&long(start, top)).unwrap();
            let (x, y, width, tall) = placed.chip();
            assert!(x >= 0.0 && x + width <= 1_000.0, "{start}: {x} {width}");
            assert!(y >= 0.0 && y + tall <= 100.0, "{top}: {y} {tall}");
        }
    }

    #[test]
    fn the_pointer_takes_the_parts_of_a_label() {
        let arrow = label(500, 501, FLAT);
        let arrow = lane().place(&arrow).unwrap();
        assert_eq!(arrow.part((501.0, 41.0)), Some(Part::Start));
        assert_eq!(arrow.part((560.0, 20.0)), Some(Part::End));
        assert_eq!(arrow.part((575.0, 22.0)), Some(Part::End), "its text");
        assert_eq!(arrow.part((530.0, 30.0)), Some(Part::Whole));
        assert_eq!(arrow.part((530.0, 60.0)), None);
        assert_eq!(arrow.ends(), [(500.5, 40.0), (560.5, 20.0)]);
        let bracket = label(100, 300, Form::Bracket);
        let bracket = lane().place(&bracket).unwrap();
        assert_eq!(bracket.part((101.0, 42.0)), Some(Part::Start));
        assert_eq!(bracket.part((299.0, 40.0)), Some(Part::End));
        assert_eq!(bracket.part((250.0, 41.0)), Some(Part::Whole));
        assert_eq!(bracket.part((200.0, 33.0)), Some(Part::Whole), "its text");
        assert_eq!(bracket.part((200.0, 80.0)), None);
        let text = label(500, 501, Form::Text);
        let text = lane().place(&text).unwrap();
        assert_eq!(text.part((505.0, 40.0)), Some(Part::Whole));
        assert_eq!(text.part((560.0, 40.0)), None);
        assert_eq!(text.ends(), []);
    }

    /// The span, the top and the form of a label after a move by some pixels.
    fn after(label: Label<'static>, part: Part, by: (f32, f32)) -> (u64, u64, f32, Form) {
        let moved = lane().moved(LENGTH, label, part, ((0.0, 0.0), by));
        let span = moved.span;
        (span.start(), span.end(), moved.top, moved.form)
    }

    #[test]
    fn a_whole_label_moves_with_the_pointer() {
        let bracket = label(100, 300, Form::Bracket);
        let move_by = |by| after(bracket, Part::Whole, by);
        assert_eq!(move_by((50.0, -10.0)), (150, 350, 30.0, Form::Bracket));
        // It stays on the contig and in the lane.
        assert_eq!(move_by((-500.0, -90.0)), (0, 200, 0.0, Form::Bracket));
        assert_eq!(
            move_by((99_999.0, 900.0)),
            (9_800, 10_000, 100.0, Form::Bracket)
        );
    }

    /// The other end of an arrow or of a bracket stays in its place.
    #[test]
    fn the_ends_of_a_label_move_on_their_own() {
        let arrow = label(500, 501, FLAT);
        let tail = |right, down| Form::Arrow { right, down };
        assert_eq!(
            after(arrow, Part::Start, (10.0, 5.0)),
            (510, 511, 45.0, tail(50.0, -25.0))
        );
        assert_eq!(
            after(arrow, Part::End, (10.0, 5.0)),
            (500, 501, 40.0, tail(70.0, -15.0))
        );
        let bracket = label(100, 300, Form::Bracket);
        let move_by = |part, dx| {
            let (start, end, ..) = after(bracket, part, (dx, 9.0));
            (start, end)
        };
        assert_eq!(move_by(Part::Start, 20.0), (120, 300));
        assert_eq!(move_by(Part::End, 20.0), (100, 320));
        // An end can go past the other one, and one base always stays.
        assert_eq!(move_by(Part::Start, 250.0), (300, 350));
        assert_eq!(move_by(Part::End, -200.0), (100, 101));
        assert_eq!(move_by(Part::End, -900.0), (0, 100));
    }

    #[test]
    fn a_click_gives_a_new_label_its_first_size() {
        let sized = |label| {
            let label = lane().sized(LENGTH, label);
            (label.span.start(), label.span.end(), label.form)
        };
        let up = Form::Arrow {
            right: 40.0,
            down: -24.0,
        };
        let down = Form::Arrow {
            right: 40.0,
            down: 24.0,
        };
        let arrow = Label {
            top: 60.0,
            ..label(500, 501, STEEP)
        };
        assert_eq!(sized(arrow), (500, 501, up));
        assert_eq!(sized(Label { top: 5.0, ..arrow }), (500, 501, down));
        assert_eq!(
            sized(label(500, 501, Form::Bracket)),
            (470, 531, Form::Bracket)
        );
        assert_eq!(sized(label(10, 11, Form::Bracket)), (0, 41, Form::Bracket));
    }
}
