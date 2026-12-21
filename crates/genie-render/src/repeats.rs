//! The picture of the copies of a tandem repeat in reads. The reference and each read that spans
//! the repeat are rows of boxes, with a box for each copy of the motif. Each form of the copies
//! has a color and a letter.

use std::borrow::Cow;

use genie_core::grouped;
use genie_core::repeat::{Kind, MOST_MOTIF};
use genie_core::waterfall::{Look, Strip, Waterfall, letter};

use crate::ruler::MONO_ADVANCE;
use crate::scene::{Align, Font, Paint, Primitive};

/// The space at the left and at the right of the rows.
const INSET: f32 = 12.0;
const TEXT: f32 = 10.0;
/// The size of the bases and letters in the boxes.
const BOX_TEXT: f32 = 9.0;
/// The most pixels of a base.
const MOST_SCALE: f32 = 8.0;
/// The least width of a copy with a space after its box.
const APART: f32 = 4.0;
/// The least width of a box with the letter of its form.
const LETTER_ROOM: f32 = 8.0;
/// The height of a line of the legend, the size of its boxes, and the spaces after a box and
/// after its words.
const LEGEND: f32 = 16.0;
const SWATCH: f32 = 11.0;
const WORDS_GAP: f32 = 5.0;
const ENTRY_GAP: f32 = 16.0;
/// The height of the numbers of copies over the rows, with the ticks under them.
const AXIS: f32 = 20.0;
const TICK: f32 = 4.0;
/// The least space between two ticks.
const TICK_SPACE: f32 = 40.0;
/// The height of the name of an allele, and the space over the first name.
const HEADING: f32 = 18.0;
/// The height of a row and of its boxes when all the rows have space for their numbers.
const TALL: (f32, f32) = (12.0, 10.0);
/// The space between the end of a row and the number of its copies.
const NUMBER_GAP: f32 = 6.0;
/// The space between the consensus of an allele and its reads.
const CONSENSUS_GAP: f32 = 2.0;
const COPIES: &str = "copies";

/// The height of a row and of its boxes for a number of reads. More reads have lower rows, so that
/// more of them show at the same time.
fn heights(reads: usize) -> (f32, f32) {
    match reads {
        0..=60 => TALL,
        61..=200 => (6.0, 5.0),
        _ => (3.0, 3.0),
    }
}

/// The boxes of a row.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Boxes {
    Reference,
    /// The consensus of the reads of an allele.
    Consensus(usize),
    /// A read, by its place in the rows.
    Read(usize),
}

/// A line of the rows. It is the name of an allele, the name of the reference, or boxes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Line {
    Heading(Option<usize>),
    Row(Boxes),
}

/// The words of a part of the legend. They are the bases of a form, or a text.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Words {
    Form(usize),
    Text(&'static str),
}

/// A box of the legend with its words, and the place of the box.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Entry {
    at: (f32, f32),
    paint: Paint,
    words: Words,
}

/// What a point of the rows shows.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Hit {
    pub row: Boxes,
    /// The place of the part under the point.
    pub part: Option<usize>,
}

/// The places of the parts of the picture for a width. The head has the legend and the numbers of
/// copies. The body has the rows.
pub struct Plan<'a> {
    view: &'a Waterfall,
    /// The name of each allele, as "HP1 · 17 CAG · 12 reads (16-18)".
    headings: &'a [String],
    width: f32,
    /// The pixels of a base.
    scale: f32,
    rows: (f32, f32),
    legend: Vec<Entry>,
    head: f32,
    lines: Vec<(f32, Line)>,
    body: f32,
}

/// The width of a text in the font for bases and numbers.
fn wide(letters: usize, size: f32) -> f32 {
    letters as f32 * MONO_ADVANCE * size
}

fn paint(look: Option<Look>) -> Paint {
    look.map_or(Paint::Plain(crate::scene::Shade::Full), |look| {
        Paint::Form(place(look.form), look.same)
    })
}

fn place(form: usize) -> u8 {
    u8::try_from(form).unwrap_or(u8::MAX)
}

fn text(
    (x, y): (f32, f32),
    content: impl Into<Cow<'static, str>>,
    paint: Paint,
    font: Font,
    align: Align,
) -> Primitive {
    Primitive::Text {
        x,
        y,
        content: content.into(),
        size: TEXT,
        paint,
        font,
        align,
    }
}

fn line(x: f32, top: f32, height: f32, paint: Paint) -> Primitive {
    Primitive::Rect {
        x: x - 0.5,
        y: top,
        width: 1.0,
        height,
        paint,
    }
}

impl<'a> Plan<'a> {
    /// The places for a picture of a width. `headings` has the name of each allele.
    pub fn new(view: &'a Waterfall, headings: &'a [String], width: f32) -> Self {
        let rows = heights(view.rows.len());
        let strips = view.rows.iter().map(|row| &row.strip);
        let strips = strips.chain(view.alleles.iter().map(|(_, strip)| strip));
        let copies = strips.chain(&view.reference).map(|strip| strip.copies);
        let digits = copies.max().unwrap_or(0).to_string().len();
        let numbers = (wide(digits, TEXT) + NUMBER_GAP).max(wide(COPIES.len(), TEXT));
        let room = (width - 2.0 * INSET - numbers).max(1.0);
        let scale = (room / view.longest().max(1) as f32).min(MOST_SCALE);
        let mut plan = Self {
            view,
            headings,
            width,
            scale,
            rows,
            legend: Vec::new(),
            head: 0.0,
            lines: Vec::new(),
            body: 0.0,
        };
        plan.place_legend();
        plan.place_lines();
        plan
    }

    /// The boxes of the legend from left to right, in as many lines as they need.
    fn place_legend(&mut self) {
        let forms = (0..self.view.forms.len())
            .map(|form| (Paint::Form(place(form), true), Words::Form(form)));
        let looks = || {
            let strips = self.view.rows.iter().map(|row| &row.strip);
            strips
                .chain(&self.view.reference)
                .flat_map(|strip| &strip.looks)
        };
        let unlike = looks().any(|look| look.is_some_and(|look| !look.same));
        let others = looks().any(Option::is_none);
        let more = [
            unlike.then_some((Paint::Form(0, false), Words::Text("other copies"))),
            others.then_some((paint(None), Words::Text("other bases"))),
        ];
        let entries: Vec<(Paint, Words)> = forms.chain(more.into_iter().flatten()).collect();
        let (mut x, mut y) = (INSET, 0.0);
        let mut legend = Vec::with_capacity(entries.len());
        for (paint, words) in entries {
            let letters = match words {
                Words::Form(form) => self.spelled(form).chars().count(),
                Words::Text(text) => text.chars().count(),
            };
            let room = SWATCH + WORDS_GAP + wide(letters, TEXT);
            if x > INSET && x + room > self.width - INSET {
                (x, y) = (INSET, y + LEGEND);
            }
            legend.push(Entry {
                at: (x, y),
                paint,
                words,
            });
            x += room + ENTRY_GAP;
        }
        self.legend = legend;
        self.head = y + LEGEND + AXIS;
    }

    fn place_lines(&mut self) {
        let mut top = 0.0;
        let mut add = |line: Line, height: f32| {
            self.lines.push((top, line));
            top += height;
        };
        if self.view.reference.is_some() {
            add(Line::Heading(None), HEADING);
            add(Line::Row(Boxes::Reference), TALL.0);
        }
        let mut last = None;
        for (at, row) in self.view.rows.iter().enumerate() {
            if last != Some(row.allele) {
                last = Some(row.allele);
                add(Line::Heading(last), HEADING);
                if self.view.consensus(row.allele).is_some() {
                    let boxes = Boxes::Consensus(row.allele);
                    add(Line::Row(boxes), TALL.0 + CONSENSUS_GAP);
                }
            }
            add(Line::Row(Boxes::Read(at)), self.rows.0);
        }
        self.body = top;
    }

    /// The bases of a form, cut with "…" when they are longer than a line of the legend.
    fn spelled(&self, form: usize) -> String {
        let bases = String::from_utf8_lossy(&self.view.forms[form]);
        let room = self.width - 2.0 * INSET - SWATCH - WORDS_GAP;
        let most = (room / wide(1, TEXT)).max(1.0) as usize;
        if bases.chars().count() <= most {
            return bases.into_owned();
        }
        let kept: String = bases.chars().take(most - 1).collect();
        format!("{kept}…")
    }

    /// The height of the legend and of the numbers of copies.
    pub fn head_height(&self) -> f32 {
        self.head
    }

    /// The height of all the rows.
    pub fn body_height(&self) -> f32 {
        self.body
    }

    /// The copies between two ticks. A step is 1, 2 or 5 times a power of ten.
    fn step(&self) -> usize {
        let copy = self.view.motif.len().max(1) as f32 * self.scale;
        (0..9)
            .flat_map(|power| [1, 2, 5].map(|step| step * 10_usize.pow(power)))
            .find(|&step| step as f32 * copy >= TICK_SPACE)
            .unwrap_or(usize::MAX)
    }

    /// The ticks up to the longest row, with their copies and their places.
    fn ticks(&self) -> Vec<(usize, f32)> {
        let (step, size) = (self.step(), self.view.motif.len().max(1));
        let most = self.view.longest() / size;
        (1..=most / step)
            .map(|at| {
                let copies = at * step;
                (copies, self.x(copies * size))
            })
            .collect()
    }

    fn x(&self, base: usize) -> f32 {
        INSET + base as f32 * self.scale
    }

    /// The legend, with the numbers of copies under it.
    pub fn head(&self) -> Vec<Primitive> {
        let mut found = Vec::new();
        for entry in &self.legend {
            let (x, y) = entry.at;
            let middle = y + LEGEND / 2.0;
            found.push(Primitive::Rect {
                x,
                y: middle - SWATCH / 2.0,
                width: SWATCH,
                height: SWATCH,
                paint: entry.paint,
            });
            let words = (x + SWATCH + WORDS_GAP, middle);
            match entry.words {
                Words::Text(content) => {
                    found.push(text(words, content, Paint::Muted, Font::Ui, Align::Start));
                }
                Words::Form(form) => {
                    if self.view.forms.len() > 1 {
                        found.push(mark((x + SWATCH / 2.0, middle), form, true));
                    }
                    self.bases(words, form, &mut found);
                }
            }
        }
        let bottom = self.head;
        let middle = bottom - TICK - (AXIS - TICK) / 2.0;
        let end = self.width - INSET;
        found.push(text(
            (end, middle),
            COPIES,
            Paint::Muted,
            Font::Ui,
            Align::End,
        ));
        for (copies, x) in self.ticks() {
            found.push(line(x, bottom - TICK, TICK, Paint::Muted));
            let number = grouped(copies as u64);
            let reach = wide(number.len(), TEXT) / 2.0;
            if x + reach + NUMBER_GAP <= end - wide(COPIES.len(), TEXT) {
                let at = (x, middle);
                found.push(text(at, number, Paint::Muted, Font::Mono, Align::Center));
            }
        }
        found
    }

    /// The bases of a form in the legend. In a form with the length of the first form, the bases
    /// that differ from the first form are strong, and the others are gray.
    fn bases(&self, (x, y): (f32, f32), form: usize, found: &mut Vec<Primitive>) {
        let (first, bases) = (&self.view.forms[0], self.spelled(form));
        if form == 0 || self.view.forms[form].len() != first.len() {
            let at = (x, y);
            found.push(text(at, bases, Paint::Text, Font::Mono, Align::Start));
            return;
        }
        let letters: Vec<char> = bases.chars().collect();
        let same = |at: usize| {
            first
                .get(at)
                .is_some_and(|&base| char::from(base) == letters[at])
        };
        let mut start = 0;
        while start < letters.len() {
            let own = same(start);
            let end = (start + 1..letters.len())
                .find(|&at| same(at) != own)
                .unwrap_or(letters.len());
            let (paint, font) = if own {
                (Paint::Muted, Font::Mono)
            } else {
                (Paint::Text, Font::MonoStrong)
            };
            let run: String = letters[start..end].iter().collect();
            let at = (x + wide(start, TEXT), y);
            found.push(text(at, run, paint, font, Align::Start));
            start = end;
        }
    }

    /// The top and the height of the rows under each name.
    fn blocks(&self) -> Vec<(f32, f32)> {
        let headings: Vec<f32> = self
            .lines
            .iter()
            .filter(|(_, line)| matches!(line, Line::Heading(_)))
            .map(|(top, _)| *top)
            .collect();
        let ends = headings.iter().skip(1).chain([&self.body]);
        headings
            .iter()
            .zip(ends)
            .map(|(top, end)| (top + HEADING, end - top - HEADING))
            .collect()
    }

    /// Whether the number of the copies of a row is at a place across the picture.
    fn numbered(&self, row: Boxes, x: f32) -> bool {
        self.size(row) == TALL
            && self.strip(row).is_some_and(|strip| {
                let from = self.x(strip.bases.len()) + NUMBER_GAP;
                let digits = grouped(u64::from(strip.copies)).len();
                x > from - 2.0 && x < from + wide(digits, TEXT) + 2.0
            })
    }

    /// The parts of a line under the rows of a name, with the top and the height of each. The line
    /// has a gap at each row that has its number there.
    fn segments(&self, x: f32, (top, height): (f32, f32)) -> Vec<(f32, f32)> {
        let end = top + height;
        let mut found = Vec::new();
        let mut from = top;
        for (at, &(start, line)) in self.lines.iter().enumerate() {
            let Line::Row(row) = line else {
                continue;
            };
            if start < top || start >= end || !self.numbered(row, x) {
                continue;
            }
            if start > from {
                found.push((from, start - from));
            }
            from = self
                .lines
                .get(at + 1)
                .map_or(end, |(next, _)| next.min(end));
        }
        if end > from {
            found.push((from, end - from));
        }
        found
    }

    /// The names of the alleles and the rows. Lines under the rows show the ticks and the end of
    /// the reference.
    pub fn body(&self) -> Vec<Primitive> {
        let mut lines: Vec<(f32, Paint)> = self
            .ticks()
            .into_iter()
            .map(|(_, x)| (x, Paint::Line))
            .collect();
        if let Some(strip) = &self.view.reference {
            lines.push((self.x(strip.bases.len()), Paint::Muted));
        }
        let mut found = Vec::new();
        for block in self.blocks() {
            for &(x, paint) in &lines {
                let parts = self.segments(x, block);
                found.extend(
                    parts
                        .into_iter()
                        .map(|(top, height)| line(x, top, height, paint)),
                );
            }
        }
        for &(top, own) in &self.lines {
            match own {
                Line::Heading(allele) => {
                    let words = match (allele, &self.view.reference) {
                        (Some(allele), _) => self.headings.get(allele).cloned(),
                        (None, strip) => strip.as_ref().map(|strip| {
                            format!("Reference · {} · {}", copies(strip), length(strip))
                        }),
                    };
                    let at = (INSET, top + HEADING / 2.0 + 1.0);
                    let words = words.unwrap_or_default();
                    found.push(text(at, words, Paint::Text, Font::Ui, Align::Start));
                }
                Line::Row(row) => self.row(top, row, &mut found),
            }
        }
        found
    }

    fn strip(&self, row: Boxes) -> Option<&Strip> {
        match row {
            Boxes::Reference => self.view.reference.as_ref(),
            Boxes::Consensus(allele) => self.view.consensus(allele),
            Boxes::Read(row) => self.view.rows.get(row).map(|row| &row.strip),
        }
    }

    /// The height of a row and of its boxes. The reference and a consensus always have tall rows.
    fn size(&self, row: Boxes) -> (f32, f32) {
        if matches!(row, Boxes::Read(_)) {
            self.rows
        } else {
            TALL
        }
    }

    /// The boxes of a row, with the number of its copies after them. Copies without space between
    /// their boxes make one box when they look the same.
    fn row(&self, top: f32, row: Boxes, found: &mut Vec<Primitive>) {
        let Some(strip) = self.strip(row) else {
            return;
        };
        let (height, tall) = self.size(row);
        let gap = if self.view.motif.len() as f32 * self.scale >= APART {
            1.0
        } else {
            0.0
        };
        let y = top + (height - tall) / 2.0;
        let mut at = 0;
        while at < strip.parts.len() {
            let look = strip.looks[at];
            let mut next = at + 1;
            while gap == 0.0 && next < strip.parts.len() && strip.looks[next] == look {
                next += 1;
            }
            let (left, right) = (
                self.x(strip.parts[at].start),
                self.x(strip.parts[next - 1].end),
            );
            let width = (right - left - gap).max(0.1);
            found.push(Primitive::Rect {
                x: left,
                y,
                width,
                height: tall,
                paint: paint(look),
            });
            let middle = (left + width / 2.0, y + tall / 2.0);
            if (height, tall) == TALL && gap > 0.0 {
                let read = matches!(row, Boxes::Read(_));
                found.extend(self.words_in((strip, at), read, middle, width));
            }
            at = next;
        }
        if (height, tall) == TALL {
            let at = (self.x(strip.bases.len()) + NUMBER_GAP, top + height / 2.0);
            let number = grouped(u64::from(strip.copies));
            found.push(text(at, number, Paint::Muted, Font::Mono, Align::Start));
        }
    }

    /// The words in the box of a part. They are its bases when there is space for them, or else
    /// the letter of its form. In reads, the first form of a short motif has none, so that the
    /// other copies stand out.
    fn words_in(
        &self,
        (strip, at): (&Strip, usize),
        read: bool,
        middle: (f32, f32),
        width: f32,
    ) -> Option<Primitive> {
        let look = strip.looks[at]?;
        let first = look.same && look.form == 0;
        if first && read && self.view.motif.len() <= MOST_MOTIF {
            return None;
        }
        let bases = strip.part(at);
        if wide(bases.len(), BOX_TEXT) + 2.0 <= width {
            return Some(Primitive::Text {
                x: middle.0,
                y: middle.1,
                content: Cow::Owned(String::from_utf8_lossy(bases).into_owned()),
                size: BOX_TEXT,
                paint: if look.same {
                    Paint::OnForm(place(look.form))
                } else {
                    Paint::Text
                },
                font: Font::Mono,
                align: Align::Center,
            });
        }
        let whole = matches!(strip.parts[at].kind, Kind::Copy(_));
        (whole && self.view.forms.len() > 1 && width >= LETTER_ROOM)
            .then(|| mark(middle, look.form, look.same))
    }

    /// The row and the part at a point of the body. The point can also be at the right of the
    /// boxes.
    pub fn hit(&self, x: f32, y: f32) -> Option<Hit> {
        let at = self
            .lines
            .partition_point(|(top, _)| *top <= y)
            .checked_sub(1)?;
        let (top, Line::Row(row)) = self.lines[at] else {
            return None;
        };
        if y >= top + self.size(row).0 {
            return None;
        }
        let part = self
            .strip(row)?
            .parts
            .iter()
            .position(|part| x >= self.x(part.start) && x < self.x(part.end));
        Some(Hit { row, part })
    }

    /// The background of the row of a point, for a scene that draws it before the body.
    pub fn under(&self, hit: Option<Hit>) -> Vec<Primitive> {
        let row = hit.map(|hit| Line::Row(hit.row));
        let own = self.lines.iter().find(|(_, line)| Some(*line) == row);
        own.zip(hit)
            .map(|((top, _), hit)| Primitive::Rect {
                x: 0.0,
                y: *top,
                width: self.width,
                height: self.size(hit.row).0,
                paint: Paint::Selection,
            })
            .into_iter()
            .collect()
    }

    /// What a point shows, as "copy 3 CAA · 5 copies · 15 bp · `[CAG]3 [CAA]1 [CAG]1`".
    pub fn words(&self, hit: Hit) -> Option<String> {
        let strip = self.strip(hit.row)?;
        let part = hit.part.filter(|&part| part < strip.parts.len());
        let part = part.map_or_else(String::new, |part| {
            let bases = String::from_utf8_lossy(strip.part(part));
            if matches!(strip.parts[part].kind, Kind::Copy(_)) {
                let before = strip.parts[..=part]
                    .iter()
                    .filter(|part| matches!(part.kind, Kind::Copy(_)));
                format!("copy {} {bases} · ", before.count())
            } else {
                format!("{bases} · ")
            }
        });
        Some(format!(
            "{part}{} · {} · {}",
            copies(strip),
            length(strip),
            strip.structure()
        ))
    }
}

/// The letter of a form in the middle of its box. It is small when the copy has other bases.
fn mark((x, y): (f32, f32), form: usize, same: bool) -> Primitive {
    let letter = letter(form);
    let (content, paint) = if same {
        (letter, Paint::OnForm(place(form)))
    } else {
        (letter.to_ascii_lowercase(), Paint::Text)
    };
    Primitive::Text {
        x,
        y,
        content: Cow::Owned(content.to_string()),
        size: BOX_TEXT,
        paint,
        font: Font::Mono,
        align: Align::Center,
    }
}

/// The copies of a strip in words, as "1 copy" or "17 copies".
fn copies(strip: &Strip) -> String {
    match strip.copies {
        1 => "1 copy".to_owned(),
        copies => format!("{} copies", grouped(u64::from(copies))),
    }
}

fn length(strip: &Strip) -> String {
    format!("{} bp", grouped(strip.bases.len() as u64))
}

#[cfg(test)]
mod tests {
    use genie_core::waterfall::Waterfall;

    use super::{Boxes, CONSENSUS_GAP, HEADING, Hit, INSET, LEGEND, MOST_SCALE, Plan, TALL};
    use crate::scene::{Font, Paint, Primitive, Shade};

    fn view(motif: &str, reference: &str, reads: &[(usize, &str)]) -> Waterfall {
        let rows = reads
            .iter()
            .enumerate()
            .map(|(at, (allele, bases))| (at, *allele, bases.as_bytes()));
        let reference = Some(reference.as_bytes()).filter(|bases| !bases.is_empty());
        Waterfall::new(motif.as_bytes(), reference, rows)
    }

    fn headings(count: usize) -> Vec<String> {
        (1..=count).map(|at| format!("Allele {at}")).collect()
    }

    /// The left edge, top, width and paint of the boxes with a height.
    fn boxes(primitives: &[Primitive], tall: f32) -> Vec<(f32, f32, f32, Paint)> {
        primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Rect {
                    x,
                    y,
                    width,
                    height,
                    paint,
                } if (height - tall).abs() < 0.01 => Some((*x, *y, *width, *paint)),
                _ => None,
            })
            .collect()
    }

    fn texts(primitives: &[Primitive]) -> Vec<(&str, Paint)> {
        primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Text { content, paint, .. } => Some((&**content, *paint)),
                _ => None,
            })
            .collect()
    }

    /// Each copy has a box with the color of its form and a space after it. The bases show in the
    /// boxes of the reference, and in the boxes of the reads that are not the first form.
    #[test]
    fn copies_are_boxes_with_the_color_of_their_form() {
        let found = view(
            "CAG",
            "CAGCAACAG",
            &[(0, "CAGCAGCAACAG"), (0, "CAGCTGCAACAG")],
        );
        let names = headings(1);
        let plan = Plan::new(&found, &names, 600.0);
        let body = plan.body();
        let copy = 3.0 * MOST_SCALE;
        let (first, unlike) = (Paint::Form(0, true), Paint::Form(0, false));
        let other = Paint::Form(1, true);
        let top = HEADING + 1.0;
        let read = 2.0 * HEADING + TALL.0 + 1.0;
        let at = |place: usize| INSET + place as f32 * copy;
        assert_eq!(
            boxes(&body, TALL.1),
            [
                (at(0), top, copy - 1.0, first),
                (at(1), top, copy - 1.0, other),
                (at(2), top, copy - 1.0, first),
                (at(0), read, copy - 1.0, first),
                (at(1), read, copy - 1.0, first),
                (at(2), read, copy - 1.0, other),
                (at(3), read, copy - 1.0, first),
                (at(0), read + TALL.0, copy - 1.0, first),
                (at(1), read + TALL.0, copy - 1.0, unlike),
                (at(2), read + TALL.0, copy - 1.0, other),
                (at(3), read + TALL.0, copy - 1.0, first),
            ]
        );
        let (ink, other) = (Paint::OnForm(0), Paint::OnForm(1));
        assert_eq!(
            texts(&body),
            [
                ("Reference · 3 copies · 9 bp", Paint::Text),
                ("CAG", ink),
                ("CAA", other),
                ("CAG", ink),
                ("3", Paint::Muted),
                ("Allele 1", Paint::Text),
                ("CAA", other),
                ("4", Paint::Muted),
                ("CTG", Paint::Text),
                ("CAA", other),
                ("4", Paint::Muted),
            ]
        );
        let height = 2.0 * HEADING + 3.0 * TALL.0;
        assert!((plan.body_height() - height).abs() < 0.01);
    }

    /// The legend has a box for each form, with the bases that differ from the first form in
    /// strong letters. The copies that differ from all forms, and other bases, have a box when a
    /// row has them. The boxes go on in a next line when a line is full.
    #[test]
    fn the_legend_shows_where_the_forms_differ() {
        let reads = [
            (0, "CAGCAGCAACAG"),
            (0, "CAGCTGCAACAG"),
            (0, "CAGTTTTTTCAG"),
        ];
        let found = view("CAG", "CAGCAACAG", &reads);
        let names = headings(1);
        let plan = Plan::new(&found, &names, 600.0);
        let head = plan.head();
        assert_eq!(
            texts(&head)[..8],
            [
                ("A", Paint::OnForm(0)),
                ("CAG", Paint::Text),
                ("B", Paint::OnForm(1)),
                ("CA", Paint::Muted),
                ("A", Paint::Text),
                ("other copies", Paint::Muted),
                ("other bases", Paint::Muted),
                ("copies", Paint::Muted),
            ]
        );
        let strong = head.iter().any(|primitive| {
            matches!(primitive, Primitive::Text { content, font: Font::MonoStrong, .. } if content == "A")
        });
        assert!(strong, "{head:?}");
        let swatches: Vec<Paint> = boxes(&head, super::SWATCH)
            .into_iter()
            .map(|(.., paint)| paint)
            .collect();
        assert_eq!(
            swatches,
            [
                Paint::Form(0, true),
                Paint::Form(1, true),
                Paint::Form(0, false),
                Paint::Plain(Shade::Full),
            ]
        );
        let narrow = Plan::new(&found, &names, 130.0);
        assert!((narrow.head_height() - plan.head_height() - 2.0 * LEGEND).abs() < 0.01);
        let one = view("CAG", "", &[(0, "CAGCAG")]);
        let legend = Plan::new(&one, &names, 600.0).head();
        assert_eq!(
            texts(&legend)[0],
            ("CAG", Paint::Text),
            "one form has no letter"
        );
    }

    /// The numbers of copies stand at round steps, and a line goes from each tick through the rows.
    #[test]
    fn ticks_have_round_numbers_of_copies() {
        let long = "CAG".repeat(42);
        let found = view("CAG", &"CAG".repeat(19), &[(0, &long)]);
        let names = headings(1);
        let plan = Plan::new(&found, &names, 400.0);
        let head = plan.head();
        let numbers: Vec<&str> = texts(&head)
            .into_iter()
            .map(|(words, _)| words)
            .filter(|words| words.parse::<u32>().is_ok())
            .collect();
        assert_eq!(numbers, ["5", "10", "15", "20", "25", "30", "35", "40"]);
        let body = plan.body();
        let lines = boxes(&body, TALL.0);
        assert_eq!(
            lines.len(),
            2 * 9 - 1,
            "the reference and one allele have a row each, and the number 19 hides one line"
        );
        let copy = (lines[1].0 - lines[0].0) / 5.0;
        assert!((lines[0].0 + 0.5 - INSET - 5.0 * copy).abs() < 0.01);
        let ends: Vec<(f32, f32)> = lines
            .iter()
            .filter(|(.., paint)| *paint == Paint::Muted)
            .map(|(x, y, ..)| (*x, *y))
            .collect();
        let tops = [HEADING, 2.0 * HEADING + TALL.0];
        for ((x, y), top) in ends.iter().zip(tops) {
            assert!((x + 0.5 - INSET - 19.0 * copy).abs() < 0.01, "{x} {copy}");
            assert!((y - top).abs() < 0.01, "{y}");
        }
        assert_eq!(ends.len(), 2);
    }

    /// A line has a gap where the number of a row is, so that the number stays clear.
    #[test]
    fn lines_have_gaps_at_the_numbers() {
        let long = "CAG".repeat(21);
        let reads = [
            (0, "CAG".repeat(19)),
            (0, "CAG".repeat(12)),
            (0, "CAG".repeat(19)),
            (0, long.clone()),
        ];
        let reads: Vec<(usize, &str)> = reads.iter().map(|(at, bases)| (*at, &bases[..])).collect();
        let found = view("CAG", "", &reads);
        let names = headings(1);
        let plan = Plan::new(&found, &names, 330.0);
        let (_, x) = *plan.ticks().last().unwrap();
        let first = HEADING;
        let row = |at: usize| HEADING + TALL.0 + CONSENSUS_GAP + at as f32 * TALL.0;
        let block = (first, plan.body_height() - first);
        // The consensus and the second and the third read have 19 copies.
        assert_eq!(
            plan.segments(x, block),
            [(row(0), TALL.0), (row(3), TALL.0)]
        );
        assert_eq!(plan.segments(0.0, block), [block]);
    }

    /// Copies that are too narrow for a space make one box when they look the same. Many reads
    /// have lower rows without numbers.
    #[test]
    fn narrow_copies_and_many_reads_have_less_detail() {
        let long = ["CAG".repeat(900), "CAACAG".to_owned()].concat();
        let reads: Vec<(usize, &str)> = (0..70).map(|_| (0, &long[..])).collect();
        let found = view("CAG", "", &reads);
        let names = headings(1);
        let plan = Plan::new(&found, &names, 800.0);
        let body = plan.body();
        let shown = boxes(&body, 5.0);
        assert_eq!(shown.len(), 3 * 70);
        assert_eq!(shown[0].3, Paint::Form(0, true));
        assert_eq!(shown[1].3, Paint::Form(1, true));
        assert_eq!(
            texts(&body),
            [("Allele 1", Paint::Text), ("902", Paint::Muted)],
            "only the consensus has a number"
        );
        let first = HEADING + TALL.0 + CONSENSUS_GAP;
        assert!((plan.body_height() - first - 70.0 * 6.0).abs() < 0.01);
        assert_eq!(super::heights(201), (3.0, 3.0));
    }

    /// The boxes of a long motif have the letters of their forms, also of the first one.
    #[test]
    fn long_motifs_have_the_letters_of_their_forms() {
        let (long, other) = ("GGCTGTGACCTGGGATG", "GGCTGCGACCTGGGGTG");
        let read = [long, other, long, long, other, long, long, long].concat();
        let noisy = [long, "GGCTGCGTCCTGGGGTG", long, long, other, long].concat();
        let found = view(long, "", &[(0, &read), (0, &read), (0, &noisy)]);
        let names = headings(1);
        let plan = Plan::new(&found, &names, 300.0);
        let body = plan.body();
        let letters: Vec<&str> = texts(&body)
            .into_iter()
            .map(|(words, _)| words)
            .filter(|words| words.len() == 1 && !words.starts_with(char::is_numeric))
            .collect();
        assert_eq!(letters[..8].concat(), "ABAABAAA", "the consensus");
        assert_eq!(letters[8..14].concat(), "AbAABA");
        assert_eq!(letters.len(), 30);
        let wide = Plan::new(&found, &names, 1_400.0);
        assert!(texts(&wide.body()).iter().any(|(words, _)| *words == other));
    }

    /// A point gives its row and its part, with words for them. The names and the space under the
    /// last row give none.
    #[test]
    fn a_point_gives_its_row_and_its_copy() {
        let found = view("CAG", "CAGCAACAG", &[(0, "CAGCAGTTTTTTCAACAG")]);
        let names = headings(1);
        let plan = Plan::new(&found, &names, 600.0);
        let read = 2.0 * HEADING + TALL.0 + 6.0;
        let hit = |row, part| Some(Hit { row, part });
        assert_eq!(
            plan.hit(INSET + 30.0, HEADING + 6.0),
            hit(Boxes::Reference, Some(1))
        );
        assert_eq!(plan.hit(INSET + 100.0, read), hit(Boxes::Read(0), Some(3)));
        assert_eq!(plan.hit(500.0, read), hit(Boxes::Read(0), None));
        assert_eq!(plan.hit(INSET, 4.0), None);
        assert_eq!(plan.hit(INSET, plan.body_height() + 1.0), None);
        let under = plan.under(hit(Boxes::Read(0), None));
        let top = 2.0 * HEADING + TALL.0;
        assert_eq!(boxes(&under, TALL.0), [(0.0, top, 600.0, Paint::Selection)]);
        assert_eq!(plan.under(None), []);
        let words = |row, part| plan.words(Hit { row, part }).unwrap();
        assert_eq!(
            words(Boxes::Reference, Some(1)),
            "copy 2 CAA · 3 copies · 9 bp · [CAG]1 [CAA]1 [CAG]1"
        );
        assert_eq!(
            words(Boxes::Read(0), Some(3)),
            "copy 3 CAA · 4 copies · 18 bp · [CAG]2 TTTTTT [CAA]1 [CAG]1"
        );
        assert!(words(Boxes::Read(0), Some(2)).starts_with("TTTTTT · 4 copies"));
        assert!(words(Boxes::Read(0), None).starts_with("4 copies · 18 bp"));
    }

    /// An allele with 3 reads or more starts with the consensus of its reads. The consensus has a
    /// tall row with the bases of all copies, as the reference has.
    #[test]
    fn the_first_row_of_an_allele_is_its_consensus() {
        let reads = [
            (0, "CAGCAGCAACAG"),
            (0, "CAGCAGCAACAG"),
            (0, "CAGCTGCAACAG"),
            (1, "CAGCAG"),
        ];
        let found = view("CAG", "", &reads);
        let names = headings(2);
        let plan = Plan::new(&found, &names, 600.0);
        let hit = plan.hit(INSET, HEADING + 6.0).unwrap();
        let expected = Hit {
            row: Boxes::Consensus(0),
            part: Some(0),
        };
        assert_eq!(hit, expected);
        assert_eq!(
            plan.words(hit).unwrap(),
            "copy 1 CAG · 4 copies · 12 bp · [CAG]2 [CAA]1 [CAG]1"
        );
        let body = plan.body();
        let words: Vec<&str> = texts(&body).into_iter().map(|(words, _)| words).collect();
        assert_eq!(words[..6], ["Allele 1", "CAG", "CAG", "CAA", "CAG", "4"]);
        let height = 2.0 * HEADING + 5.0 * TALL.0 + CONSENSUS_GAP;
        assert!((plan.body_height() - height).abs() < 0.01);
    }

    /// A picture without rows has a legend with the motif and no height for its rows.
    #[test]
    fn no_reads_give_an_empty_body() {
        let found = view("CAG", "", &[]);
        let plan = Plan::new(&found, &[], 0.0);
        assert_eq!(plan.body(), []);
        assert!(plan.body_height().abs() < f32::EPSILON);
        assert!(plan.head_height() > 0.0);
    }
}
