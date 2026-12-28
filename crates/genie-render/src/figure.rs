//! The page of a figure, as an SVG picture. It has a caption, the ruler, the sequence and a lane
//! for each track. The figures of the app, the web viewer and genie-cli draw the same page.

use genie_core::Viewport;

use crate::guides::Guides;
use crate::palette::{Look, Rgba};
use crate::scene::{Align, CHIP, CHIP_EDGE, LABEL_SIZE, Primitive};
use crate::svg::{Face, Fonts, Measure, Part, Picture, Svg, draw};
use crate::{ruler, sequence, skeleton, translation};

/// The height of the first line of a figure, with the title, reference and locus.
pub const CAPTION_HEIGHT: f32 = 22.0;
/// The size of the text of the first line.
pub const CAPTION_SIZE: f32 = 11.0;
/// The size of the title of a figure.
pub const TITLE_SIZE: f32 = 12.0;
/// The mark between the words of the first line.
const DOT: &str = "·";
/// The space between the end of a scale bar and the end of its row.
const BAR_INSET: f32 = 8.0;
/// The height of the line over each panel, with the locus of the panel.
pub const HEADER_HEIGHT: f32 = 20.0;
/// The height of the ruler with positions of the first size.
const RULER_HEIGHT: f32 = 20.0;
/// The height of the bases of the sequence.
pub const BASE_HEIGHT: f32 = 16.0;
/// The height of a lane with no data.
pub const EMPTY_HEIGHT: f32 = 20.0;
/// The width of the line between two panels.
pub const PANEL_GAP: f32 = 1.0;
/// The space at each side of the names in the column at the left of the data.
pub const NAME_INSET: f32 = 6.0;
/// The height of a line of a label, as a part of the size of its text.
pub const LINE_HEIGHT: f32 = 1.3;
const HINT_SIZE: f32 = 11.0;
const GAP: f32 = 6.0;
const LOCUS_INSET: f32 = 10.0;
/// The space at the start of the first line.
pub const CAPTION_INSET: f32 = 8.0;
/// The least space between the words of a line and its scale bar.
const BAR_SPACE: f32 = 12.0;

/// Where the names of the lanes show.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum Names {
    /// On the lanes, over the data.
    #[default]
    Lanes,
    /// In a column of this width at the left of the data.
    Side(f32),
    Hidden,
}

/// The sizes of the text of a page, and the place of the names of its lanes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Labels {
    /// The size of the names of tracks and features, and of the ranges of values.
    pub size: f32,
    /// The size of the positions on the ruler.
    pub ruler: f32,
    pub names: Names,
}

impl Default for Labels {
    fn default() -> Self {
        Self {
            size: LABEL_SIZE,
            ruler: ruler::LABEL_SIZE,
            names: Names::Lanes,
        }
    }
}

impl Labels {
    pub fn ruler_height(self) -> f32 {
        RULER_HEIGHT + self.ruler - ruler::LABEL_SIZE
    }

    /// The width of the names at the left of the data.
    pub fn column(self) -> f32 {
        match self.names {
            Names::Side(width) => width,
            Names::Lanes | Names::Hidden => 0.0,
        }
    }

    /// The number of whole lines of a name that a height shows. It is at least one.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    pub fn lines(self, height: f32) -> usize {
        (height / (self.size * LINE_HEIGHT)).floor().max(1.0) as usize
    }

    /// The start of a panel that the name chip of a lane takes, with the space after the chip. The
    /// chip is at the start of the first panel when the names are on the lanes. `measure` gives
    /// the width of a text.
    pub fn taken<'a>(
        self,
        panel: usize,
        names: impl IntoIterator<Item = &'a str>,
        measure: impl Fn(&str, f32, Face) -> f32,
    ) -> f32 {
        if panel > 0 || self.names != Names::Lanes {
            return 0.0;
        }
        let widths: Vec<f32> = names
            .into_iter()
            .map(|name| measure(name, self.size, Face::Ui))
            .collect();
        chip_width(&widths) + GAP
    }
}

/// The middle of a hint, a line of text in place of the data, in a panel of a width. `half` is
/// half the width of the hint, and `taken` is the start of the panel that the name chip of the
/// lane takes. The hint stays in the middle when the chip leaves room for it. If not, the hint
/// starts after the chip, or it ends at the end of a panel without room for both.
pub fn hint_middle(column: f32, taken: f32, half: f32) -> f32 {
    (column / 2.0).max((taken + half).min(column - half))
}

/// The width of the name chip of a lane, from the widths of its names.
fn chip_width(widths: &[f32]) -> f32 {
    let gaps = GAP * widths.len().saturating_sub(1) as f32;
    widths.iter().sum::<f32>() + gaps + 8.0
}

/// What the first line of a figure says.
pub struct Caption<'a> {
    pub title: Option<&'a str>,
    /// The name of the reference.
    pub reference: Option<&'a str>,
    /// The locus of a figure with one panel. A figure with more panels gives the locus of each
    /// panel in its header.
    pub locus: Option<&'a str>,
    /// The view that the scale bar measures, when the figure has a scale bar.
    pub scale: Option<Viewport>,
}

impl Caption<'_> {
    /// The words of the line in their order, with their faces and sizes.
    fn words(&self) -> impl Iterator<Item = (&str, Face, f32)> {
        [
            self.title.map(|title| (title, Face::UiStrong, TITLE_SIZE)),
            self.reference
                .map(|reference| (reference, Face::Ui, CAPTION_SIZE)),
            self.locus.map(|locus| (locus, Face::Mono, CAPTION_SIZE)),
        ]
        .into_iter()
        .flatten()
    }

    /// The scale bar of a line of a width, if it has room after the words. `measure` gives the
    /// width of a text.
    pub fn bar(
        &self,
        width: f32,
        measure: impl Fn(&str, f32, Face) -> f32,
    ) -> Option<Vec<Primitive>> {
        let between = 2.0 * GAP + measure(DOT, CAPTION_SIZE, Face::Ui);
        let words: f32 = self
            .words()
            .map(|(word, face, size)| measure(word, size, face) + between)
            .sum();
        let taken = CAPTION_INSET + (words - between).max(0.0);
        bar_after(self.scale?, (width, CAPTION_HEIGHT), taken, measure)
    }
}

/// The header of a panel, with its locus and the view of its scale bar.
pub struct Header {
    pub locus: String,
    pub scale: Option<Viewport>,
}

impl Header {
    /// The scale bar of a header of a width, if it has room after the locus. `measure` gives the
    /// width of a text.
    pub fn bar(
        &self,
        width: f32,
        measure: impl Fn(&str, f32, Face) -> f32,
    ) -> Option<Vec<Primitive>> {
        let taken = LOCUS_INSET + measure(&self.locus, CAPTION_SIZE, Face::Mono);
        bar_after(self.scale?, (width, HEADER_HEIGHT), taken, measure)
    }
}

/// The scale bar at the end of a line, if it has room after the words, which end at `taken`.
fn bar_after(
    viewport: Viewport,
    (width, height): (f32, f32),
    taken: f32,
    measure: impl Fn(&str, f32, Face) -> f32,
) -> Option<Vec<Primitive>> {
    let bar = ruler::scale_bar(viewport, width - BAR_INSET, height / 2.0);
    let left = bar
        .iter()
        .filter_map(|primitive| match primitive {
            Primitive::Rect { x, .. } => Some(*x),
            Primitive::Text {
                x, content, size, ..
            } => Some(x - measure(content, *size, Face::Ui)),
            _ => None,
        })
        .fold(width, f32::min);
    (taken + BAR_SPACE <= left).then_some(bar)
}

/// The ruler of a panel. For the whole genome, it is the name of the chromosome of the panel, when
/// the name fits.
pub enum Ruler {
    Ticks(Viewport),
    Name(Option<String>),
}

/// What a lane shows in a panel.
pub enum Body {
    /// A line of text in place of the data, such as "Zoom in to see the reads".
    Hint(String),
    Space,
    /// The gray bars of a lane whose data loads.
    Loading,
    Scene(Vec<Primitive>),
    /// The coverage of reads with its height, and the reads under it.
    Reads {
        coverage: (Vec<Primitive>, f32),
        reads: Option<Vec<Primitive>>,
    },
}

/// The lane of a track.
pub struct Lane<'a> {
    /// The names on the label of the lane, with their colors. A lane with overlays has a name for
    /// each track.
    pub names: Vec<(&'a str, Rgba)>,
    pub height: f32,
    /// What the lane shows in each panel.
    pub bodies: Vec<Body>,
    /// The marks of the labels that somebody added, for each panel. They go over the data.
    pub notes: Vec<Vec<Primitive>>,
    /// The number of rows that the height of the lane does not show.
    pub hidden: usize,
}

/// The least height of a lane that somebody sets.
pub const MIN_HEIGHT: f32 = 10.0;

/// The size of the data of a lane in a panel. A fixed part comes first, then rows of one height.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Shape {
    pub height: f32,
    pub rows: usize,
    pub fixed: f32,
    pub row_height: f32,
}

impl Shape {
    /// The shape of data without rows.
    pub const fn plain(height: f32) -> Self {
        Self {
            height,
            rows: 0,
            fixed: height,
            row_height: 0.0,
        }
    }

    /// The number of rows that a lane of this height does not show.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    pub fn hidden(self, height: f32) -> usize {
        if self.row_height <= 0.0 {
            return 0;
        }
        let shown = ((height - self.fixed).max(0.0) / self.row_height).floor() as usize;
        self.rows.saturating_sub(shown)
    }
}

pub struct Page {
    svg: Svg,
    width: f32,
    /// The left edge and the width of each panel.
    panels: Vec<(f32, f32)>,
    /// The lines through the lanes of each panel.
    guides: Vec<Guides>,
    labels: Labels,
    look: Look,
}

impl Page {
    /// A page for data of a width, with panels of these widths side by side. Names at the left of
    /// the data make the page wider.
    pub fn new(width: f32, widths: &[f32], labels: Labels, look: Look, measure: Measure) -> Self {
        let mut left = labels.column();
        let width = width + left;
        let panels = widths
            .iter()
            .map(|width| {
                let panel = (left, *width);
                left += width + PANEL_GAP;
                panel
            })
            .collect();
        Self {
            svg: Svg::new(width, measure),
            width,
            panels,
            guides: Vec::new(),
            labels,
            look,
        }
    }

    /// Gives the lanes of each panel lines through them.
    pub fn guides(&mut self, guides: Vec<Guides>) {
        self.guides = guides;
    }

    /// The first line, with the title, reference, locus and scale bar, and the hairline under it.
    /// A narrow page has no room for the bar. Gives the top of the next part, as the other parts
    /// do.
    pub fn caption(&mut self, caption: &Caption) -> f32 {
        let tokens = self.look.0;
        let mut parts: Vec<Part> = Vec::new();
        for (word, face, size) in caption.words() {
            if !parts.is_empty() {
                parts.push((DOT, Face::Ui, tokens.muted, CAPTION_SIZE));
            }
            let color = if face == Face::Mono {
                tokens.muted
            } else {
                tokens.text
            };
            parts.push((word, face, color, size));
        }
        let start = (CAPTION_INSET, CAPTION_HEIGHT / 2.0);
        self.svg.spans(start, CAPTION_SIZE, &parts, GAP);
        let measure = |text: &str, size, face| self.svg.text_width(text, size, face);
        if let Some(bar) = caption.bar(self.width, measure) {
            self.draw(&bar, (0.0, 0.0));
        }
        self.hairline(CAPTION_HEIGHT);
        CAPTION_HEIGHT + 1.0
    }

    /// The header of each panel, with its locus and its scale bar.
    pub fn headers(&mut self, y: f32, headers: &[Header]) -> f32 {
        let text = self.look.0.text;
        for (panel, header) in headers.iter().enumerate() {
            let (left, width) = self.panels[panel];
            let at = (left + LOCUS_INSET, y + HEADER_HEIGHT / 2.0);
            self.svg.text(
                at,
                &header.locus,
                CAPTION_SIZE,
                Face::Mono,
                text,
                Align::Start,
            );
            let measure = |text: &str, size, face| self.svg.text_width(text, size, face);
            if let Some(bar) = header.bar(width, measure) {
                self.draw_in(panel, (y, HEADER_HEIGHT), &[(&bar, y)]);
            }
        }
        self.gaps(y, HEADER_HEIGHT);
        self.hairline(y + HEADER_HEIGHT);
        y + HEADER_HEIGHT + 1.0
    }

    /// The ruler of each panel.
    pub fn rulers(&mut self, y: f32, rulers: &[Ruler]) -> f32 {
        let muted = self.look.0.muted;
        let (size, height) = (self.labels.ruler, self.labels.ruler_height());
        for (panel, shown) in rulers.iter().enumerate() {
            match shown {
                Ruler::Ticks(viewport) => {
                    let ticks = ruler::scene(*viewport, height, size);
                    self.draw_in(panel, (y, height), &[(&ticks, y)]);
                }
                Ruler::Name(Some(name)) => {
                    let (left, width) = self.panels[panel];
                    let at = (left + width / 2.0, y + height / 2.0);
                    self.svg
                        .text(at, name, size, Face::Ui, muted, Align::Center);
                }
                Ruler::Name(None) => {}
            }
        }
        self.gaps(y, height);
        self.hairline(y + height);
        y + height + 1.0
    }

    /// The bands of the regions in each panel, in rows of this height in all.
    pub fn bands(&mut self, y: f32, height: f32, bands: &[Vec<Primitive>]) -> f32 {
        for (panel, primitives) in bands.iter().enumerate() {
            self.draw_in(panel, (y, height), &[(primitives, y)]);
        }
        self.gaps(y, height);
        self.hairline(y + height);
        y + height + 1.0
    }

    /// The sequence of each panel, with its label. A panel has its bases, and the amino acids of
    /// the reading frames under them.
    pub fn sequence(
        &mut self,
        y: f32,
        padding: f32,
        sequences: &[(Vec<Primitive>, Vec<Primitive>)],
        frames: usize,
    ) -> f32 {
        let block = BASE_HEIGHT + frames as f32 * translation::ROW_HEIGHT;
        let top = y + padding;
        let bottom = y + block + 2.0 * padding;
        let names = [("Sequence", self.look.0.muted)];
        self.lines((y, bottom), false);
        for (panel, (bases, codons)) in sequences.iter().enumerate() {
            let measure = |text: &str, size, face| self.svg.text_width(text, size, face);
            let taken = self
                .labels
                .taken(panel, names.map(|(name, _)| name), measure);
            let hint = sequence::moved_hint(bases, self.panels[panel].1, taken, measure);
            let bases = hint.as_ref().map_or(&bases[..], std::slice::from_ref);
            let parts = [(bases, top), (&codons[..], top + BASE_HEIGHT)];
            self.draw_in(panel, (top, block), &parts);
        }
        self.lines((y, bottom), true);
        self.gaps(top, block);
        self.names((y, bottom), padding, &names);
        self.hairline(bottom);
        bottom + 1.0
    }

    /// The words for the rows that a lane does not show, and their box, as left, top, width and
    /// height. The box is at the right of the bottom of the lane.
    pub fn rows_note(&self, bottom: f32, hidden: usize) -> (String, (f32, f32, f32, f32)) {
        let words = if hidden == 1 {
            "+1 row".to_owned()
        } else {
            format!("+{hidden} rows")
        };
        let size = self.labels.size;
        let width = self.svg.text_width(&words, size, Face::Ui) + 8.0;
        let height = size * LINE_HEIGHT;
        let left = self.width - CHIP_EDGE - width;
        (words, (left, bottom - 1.0 - height, width, height))
    }

    /// The lane of a track, with its label.
    pub fn lane(&mut self, y: f32, padding: f32, lane: &Lane) -> f32 {
        let muted = self.look.0.muted;
        let top = y + padding;
        let bottom = y + lane.height + 2.0 * padding;
        self.lines((y, bottom), false);
        for (panel, body) in lane.bodies.iter().enumerate() {
            let (x, column) = self.panels[panel];
            self.svg.clip((x, y, column, lane.height + 2.0 * padding));
            match body {
                Body::Hint(words) => {
                    let measure = |text: &str, size, face| self.svg.text_width(text, size, face);
                    let names = lane.names.iter().map(|(name, _)| *name);
                    let taken = self.labels.taken(panel, names, measure);
                    let half = measure(words, HINT_SIZE, Face::Ui) / 2.0;
                    let at = (
                        x + hint_middle(column, taken, half),
                        top + EMPTY_HEIGHT / 2.0,
                    );
                    self.svg
                        .text(at, words, HINT_SIZE, Face::Ui, muted, Align::Center);
                }
                Body::Space => {}
                Body::Loading => {
                    for bar in skeleton::bars(column, lane.height) {
                        let area = (x + bar.x, top + bar.y, bar.width, skeleton::BAR);
                        self.svg.rounded(area, skeleton::RADIUS, self.look.0.line);
                    }
                }
                Body::Scene(primitives) => self.draw(primitives, (x, top)),
                Body::Reads {
                    coverage: (coverage, height),
                    reads,
                } => {
                    self.draw(coverage, (x, top));
                    if let Some(primitives) = reads {
                        self.draw(primitives, (x, top + height + 1.0));
                    }
                }
            }
            if let Some(notes) = lane.notes.get(panel) {
                self.draw(notes, (x, top));
            }
            self.svg.unclip();
        }
        self.lines((y, bottom), true);
        self.gaps(top, lane.height);
        self.names((y, bottom), padding, &lane.names);
        if lane.hidden > 0 {
            let (words, (left, top, ..)) = self.rows_note(bottom, lane.hidden);
            self.chip((left, top), &[(&words, muted)]);
        }
        self.hairline(bottom);
        bottom + 1.0
    }

    /// A scene of a height over the whole width of the page.
    pub fn scene(&mut self, y: f32, height: f32, primitives: &[Primitive]) -> f32 {
        self.svg.clip((0.0, y, self.width, height));
        self.draw(primitives, (0.0, y));
        self.svg.unclip();
        y + height
    }

    /// Records the marks of the page from now on, for its picture.
    pub fn record(&mut self) {
        self.svg.record();
    }

    /// The page as marks, which end at this height, for programs that cannot show SVG.
    pub fn picture(self, height: f32) -> Picture {
        self.svg.picture(height, self.look.0.canvas)
    }

    /// The SVG text of the page, which ends at this height.
    pub fn finish(self, height: f32) -> String {
        self.svg.finish(height, self.look.0.canvas)
    }

    /// The SVG text of the page with the fonts of its text, for pictures that other programs
    /// show.
    pub fn finish_with_fonts(self, height: f32, fonts: Fonts) -> String {
        self.svg
            .finish_with_fonts(height, self.look.0.canvas, fonts)
    }

    /// The ranges and the lines through a lane between two heights, over the data or under it.
    fn lines(&mut self, (top, bottom): (f32, f32), over: bool) {
        for panel in 0..self.panels.len() {
            let Some(guides) = self.guides.get(panel) else {
                return;
            };
            let stripes = if over { guides.over() } else { guides.under() };
            let lines: Vec<Primitive> = stripes
                .into_iter()
                .map(|(x, width, paint)| Primitive::Rect {
                    x,
                    y: 0.0,
                    width,
                    height: bottom - top,
                    paint,
                })
                .collect();
            if !lines.is_empty() {
                self.draw_in(panel, (top, bottom - top), &[(&lines, top)]);
            }
        }
    }

    fn hairline(&mut self, y: f32) {
        self.svg.rect(0.0, y, self.width, 1.0, self.look.0.line);
    }

    fn gaps(&mut self, y: f32, height: f32) {
        for panel in 1..self.panels.len() {
            let x = self.panels[panel].0 - PANEL_GAP;
            self.svg.rect(x, y, PANEL_GAP, height, self.look.0.line);
        }
    }

    /// The names of a lane between two heights, on the lane or at its left.
    fn names(&mut self, (top, bottom): (f32, f32), padding: f32, names: &[(&str, Rgba)]) {
        let width = match self.labels.names {
            Names::Lanes => return self.chip((0.0, top), names),
            Names::Hidden => return,
            Names::Side(width) => width,
        };
        let size = self.labels.size;
        let line = size * LINE_HEIGHT;
        let room = width - 1.0 - 2.0 * NAME_INSET;
        let lines: Vec<(String, Rgba)> = names
            .iter()
            .flat_map(|(name, color)| {
                let lines = wrapped(name, room, |text| self.svg.text_width(text, size, Face::Ui));
                lines.into_iter().map(|line| (line, *color))
            })
            .take(self.labels.lines(bottom - top - 2.0 * padding))
            .collect();
        self.svg.clip((0.0, top, width, bottom - top));
        let mut y = top + padding + line / 2.0;
        for (words, color) in lines {
            let at = (NAME_INSET, y);
            self.svg
                .text(at, &words, size, Face::Ui, color, Align::Start);
            y += line;
        }
        self.svg.unclip();
        let edge = (width - 1.0, top, 1.0, bottom - top);
        self.svg
            .rect(edge.0, edge.1, edge.2, edge.3, self.look.0.line);
    }

    /// The box of the label of a lane that starts at a height, as `lane` draws it on the lane. A
    /// page can find the label under the pointer with it.
    pub fn label_box(&self, y: f32, names: &[(&str, Rgba)]) -> (f32, f32, f32, f32) {
        let (_, width) = self.chip_widths(names);
        (0.0, y, width, self.labels.size * LINE_HEIGHT)
    }

    /// The width of each name of a chip, and the width of the chip.
    fn chip_widths(&self, names: &[(&str, Rgba)]) -> (Vec<f32>, f32) {
        let widths: Vec<f32> = names
            .iter()
            .map(|(name, _)| self.svg.text_width(name, self.labels.size, Face::Ui))
            .collect();
        let width = chip_width(&widths);
        (widths, width)
    }

    fn chip(&mut self, (x, y): (f32, f32), names: &[(&str, Rgba)]) {
        let (widths, width) = self.chip_widths(names);
        let text = self.labels.size;
        let height = text * LINE_HEIGHT;
        let fill = self.look.0.canvas.scale_alpha(CHIP);
        self.svg.rounded((x, y, width, height), 3.0, fill);
        let mut at = x + 4.0;
        for ((name, color), size) in names.iter().zip(widths) {
            let center = (at, y + height / 2.0);
            self.svg
                .text(center, name, text, Face::Ui, *color, Align::Start);
            at += size + GAP;
        }
    }

    fn draw(&mut self, primitives: &[Primitive], at: (f32, f32)) {
        draw(&mut self.svg, primitives, at, self.look);
    }

    fn draw_in(&mut self, panel: usize, (y, height): (f32, f32), parts: &[(&[Primitive], f32)]) {
        let (x, width) = self.panels[panel];
        self.svg.clip((x, y, width, height));
        for (primitives, top) in parts {
            self.draw(primitives, (x, *top));
        }
        self.svg.unclip();
    }
}

/// The lines of a name in a column of a width. A line ends at a space, or at any letter when it has
/// no space, because names of files have none.
fn wrapped(name: &str, width: f32, measure: impl Fn(&str) -> f32) -> Vec<String> {
    let mut lines = Vec::new();
    let mut rest = name.trim();
    while !rest.is_empty() {
        let fits = rest
            .char_indices()
            .map(|(at, letter)| at + letter.len_utf8())
            .take_while(|end| measure(&rest[..*end]) <= width)
            .last();
        let first = rest.chars().next().map_or(0, char::len_utf8);
        let mut end = fits.unwrap_or(first);
        if end < rest.len()
            && !rest[end..].starts_with(' ')
            && let Some(space) = rest[..end].rfind(' ')
        {
            end = space;
        }
        lines.push(rest[..end].trim_end().to_owned());
        rest = rest[end..].trim_start();
    }
    lines
}

#[cfg(test)]
mod tests {
    use genie_core::{Region, Viewport};

    use crate::guides::Guides;
    use crate::palette;
    use crate::scene::{Align, Hue, Paint, Primitive};
    use crate::sequence;
    use crate::svg::{Face, Mark};

    use super::{
        BASE_HEIGHT, Body, Caption, Header, Labels, Lane, Names, Page, Ruler, Shape, hint_middle,
        wrapped,
    };

    #[test]
    fn shapes_count_the_rows_that_a_height_hides() {
        let shape = Shape {
            height: 70.0,
            rows: 3,
            fixed: 10.0,
            row_height: 20.0,
        };
        assert_eq!(shape.hidden(70.0), 0);
        assert_eq!(shape.hidden(35.0), 2);
        assert_eq!(shape.hidden(5.0), 3);
        assert_eq!(Shape::plain(20.0).hidden(5.0), 0);
    }

    fn estimate(content: &str, size: f32, _: Face) -> f32 {
        content.chars().count() as f32 * size * 0.6
    }

    /// A light page with one panel of 200 pixels.
    fn page(labels: Labels) -> Page {
        Page::new(200.0, &[200.0], labels, palette::look(false), estimate)
    }

    fn view() -> Viewport {
        Viewport::part(Region::new(1_000, 1_100).unwrap(), 200.0)
    }

    fn block() -> Vec<Primitive> {
        vec![Primitive::Rect {
            x: 10.0,
            y: 2.0,
            width: 50.0,
            height: 8.0,
            paint: Paint::Hue(Hue::Blue),
        }]
    }

    #[test]
    fn pages_can_give_their_marks() {
        let look = palette::look(false);
        let mut page = Page::new(200.0, &[200.0], Labels::default(), look, estimate);
        page.record();
        let y = page.caption(&Caption {
            title: Some("BRCA1"),
            reference: None,
            locus: Some("chr17:1-10"),
            scale: None,
        });
        let picture = page.picture(y);
        assert_eq!(
            (picture.width, picture.height, picture.background),
            (200.0, y, look.0.canvas)
        );
        let words: Vec<&str> = picture
            .marks
            .iter()
            .filter_map(|mark| match mark {
                Mark::Text { content, .. } => Some(content.as_str()),
                _ => None,
            })
            .collect();
        assert_eq!(words, ["BRCA1", "·", "chr17:1-10"]);
    }

    #[test]
    fn a_page_has_a_caption_a_ruler_the_sequence_and_lanes() {
        let (tokens, _) = palette::look(false);
        let mut page = page(Labels::default());
        let mut y = page.caption(&Caption {
            title: Some("BRCA1"),
            reference: Some("GRCh38"),
            locus: Some("chr17:1,001-1,100"),
            scale: Some(view()),
        });
        assert_eq!(y, 23.0);
        y = page.rulers(y, &[Ruler::Ticks(view())]);
        assert_eq!(y, 44.0);
        y = page.sequence(y, 2.0, &[(Vec::new(), Vec::new())], 0);
        assert_eq!(y, 65.0);
        let lane = Lane {
            names: vec![("genes.bed", tokens.muted)],
            height: 30.0,
            bodies: vec![Body::Scene(block())],
            notes: Vec::new(),
            hidden: 2,
        };
        y = page.lane(y, 2.0, &lane);
        assert_eq!(y, 100.0);
        let svg = page.finish(y);
        for text in [
            "height=\"100\"",
            ">BRCA1</tspan>",
            ">GRCh38</tspan>",
            ">chr17:1,001-1,100</tspan>",
            ">Sequence</text>",
            ">genes.bed</text>",
            ">+2 rows</text>",
            "<rect x=\"10\" y=\"69\" width=\"50\" height=\"8\"",
            "<rect x=\"0\" y=\"22\" width=\"200\" height=\"1\"",
            "<rect x=\"0\" y=\"99\" width=\"200\" height=\"1\"",
        ] {
            assert!(svg.contains(text), "{text}\n{svg}");
        }
    }

    /// The boxes of a page with a lane of data from 10 to 60 in each of two panels.
    fn boxes(guides: Vec<Guides>) -> Vec<(f32, f32, f32, f32)> {
        let look = palette::look(false);
        let mut page = Page::new(201.0, &[100.0, 100.0], Labels::default(), look, estimate);
        page.record();
        page.guides(guides);
        let lane = Lane {
            names: Vec::new(),
            height: 12.0,
            bodies: vec![Body::Scene(block()), Body::Scene(block())],
            notes: Vec::new(),
            hidden: 0,
        };
        let y = page.lane(5.0, 2.0, &lane);
        page.picture(y)
            .marks
            .iter()
            .filter_map(|mark| match mark {
                Mark::Rect { area, radius, .. } if *radius == 0.0 => Some(*area),
                _ => None,
            })
            .collect()
    }

    /// The grid is under the data, and the center line is over it.
    #[test]
    fn guides_go_through_the_whole_height_of_a_lane() {
        let guides = Guides {
            grid: vec![20.0, 40.0],
            center: vec![50.0],
            ..Guides::default()
        };
        let found = boxes(vec![guides, Guides::default()]);
        let data = |left: f32| (left + 10.0, 9.0, 50.0, 8.0);
        let wanted = [
            (20.0, 5.0, 1.0, 16.0),
            (40.0, 5.0, 1.0, 16.0),
            data(0.0),
            data(101.0),
            (50.0, 5.0, 1.0, 16.0),
        ];
        assert_eq!(found[..5], wanted);
        assert_eq!(boxes(Vec::new())[..2], [data(0.0), data(101.0)]);
    }

    #[test]
    fn a_caption_shows_only_the_parts_that_it_has() {
        let mut page = page(Labels::default());
        let caption = Caption {
            title: None,
            reference: None,
            locus: Some("chr17:1-10"),
            scale: None,
        };
        let y = page.caption(&caption);
        let svg = page.finish(y);
        assert!(svg.contains(">chr17:1-10</tspan></text>"), "{svg}");
        assert_eq!(svg.matches("<tspan").count(), 1, "{svg}");
    }

    /// The words of a narrow figure can reach the place of the scale bar.
    #[test]
    fn a_scale_bar_shows_only_where_it_has_room() {
        /// Draws a line of a page and gives its height.
        type Line<'a> = &'a dyn Fn(&mut Page, Viewport) -> f32;

        let locus = "chr17:43,044,295-43,125,364";
        let region = Region::new(43_044_294, 43_125_364).unwrap();
        let caption = |page: &mut Page, view| {
            page.caption(&Caption {
                title: Some("BRCA1"),
                reference: Some("hg38"),
                locus: Some(locus),
                scale: Some(view),
            })
        };
        let header = |page: &mut Page, view| {
            let locus = locus.to_owned();
            let scale = Some(view);
            page.headers(0.0, &[Header { locus, scale }])
        };
        let lines: [Line; 2] = [&caption, &header];
        for line in lines {
            // The space between the words and the bar of a page, or None for a page without a bar.
            let space = |width: f32| {
                let look = palette::look(false);
                let mut page = Page::new(width, &[width], Labels::default(), look, estimate);
                page.record();
                let height = line(&mut page, Viewport::part(region, width.into()));
                let (mut words, mut bar) = (0.0, None);
                for mark in page.picture(height).marks {
                    let Mark::Text {
                        at: (x, _),
                        content,
                        size,
                        face,
                        align,
                        ..
                    } = mark
                    else {
                        continue;
                    };
                    let long = estimate(&content, size, face);
                    if align == Align::End {
                        bar = Some(x - long);
                    } else {
                        words = f32::max(words, x + long);
                    }
                }
                bar.map(|bar| bar - words)
            };
            let spaces: Vec<Option<f32>> = (10..=80_u8)
                .map(|tens| space(f32::from(tens) * 10.0))
                .collect();
            assert_eq!(spaces[0], None, "a page of 100 pixels has no room");
            assert!(spaces[70].is_some(), "a page of 800 pixels has room");
            let narrow = spaces.iter().flatten().copied().fold(f32::MAX, f32::min);
            assert!((12.0..40.0).contains(&narrow), "{narrow}");
        }
    }

    #[test]
    fn panels_have_headers_and_lines_between_them() {
        let mut page = Page::new(
            201.0,
            &[100.0, 100.0],
            Labels::default(),
            palette::look(true),
            estimate,
        );
        let headers = [
            Header {
                locus: "chr1:1-10".to_owned(),
                scale: None,
            },
            Header {
                locus: "chr2:1-10".to_owned(),
                scale: None,
            },
        ];
        let y = page.headers(0.0, &headers);
        assert_eq!(y, 21.0);
        let y = page.rulers(
            y,
            &[Ruler::Name(Some("chr1".to_owned())), Ruler::Name(None)],
        );
        let svg = page.finish(y);
        assert!(
            svg.contains("<rect x=\"100\" y=\"0\" width=\"1\" height=\"20\""),
            "{svg}"
        );
        assert!(svg.contains("<text x=\"111\""), "{svg}");
        assert!(svg.contains(">chr2:1-10</text>"), "{svg}");
        assert!(svg.contains(">chr1</text>"), "{svg}");
        assert!(svg.contains("fill=\"#181818\""), "{svg}");
    }

    #[test]
    fn lanes_show_hints_and_name_each_track_of_an_overlay() {
        let (_, data) = palette::look(false);
        let mut page = page(Labels::default());
        let lane = Lane {
            names: vec![("a.bw", data.hues[0]), ("b.bw", data.hues[1])],
            height: 20.0,
            bodies: vec![Body::Hint("Zoom in to see the signal".to_owned())],
            notes: Vec::new(),
            hidden: 0,
        };
        let y = page.lane(0.0, 2.0, &lane);
        let svg = page.finish(y);
        assert!(svg.contains(">Zoom in to see the signal</text>"), "{svg}");
        assert!(svg.contains(">a.bw</text>"), "{svg}");
        assert!(svg.contains(">b.bw</text>"), "{svg}");
        assert!(!svg.contains("rows</text>"), "{svg}");
    }

    /// The three tests of `hint_middle` use a hint of 100 pixels and a name chip of 70 pixels.
    #[test]
    fn a_hint_in_a_narrow_panel_starts_after_the_name_chip() {
        assert_eq!(hint_middle(220.0, 70.0, 50.0), 120.0);
    }

    #[test]
    fn a_hint_in_a_wide_panel_stays_in_the_middle() {
        assert_eq!(hint_middle(1_000.0, 70.0, 50.0), 500.0);
        assert_eq!(
            hint_middle(220.0, 0.0, 50.0),
            110.0,
            "a panel without a chip"
        );
    }

    #[test]
    fn a_panel_too_narrow_for_both_keeps_the_hint_inside() {
        assert_eq!(
            hint_middle(160.0, 70.0, 50.0),
            110.0,
            "the hint ends at the end"
        );
        assert_eq!(
            hint_middle(80.0, 70.0, 50.0),
            40.0,
            "a hint wider than the panel"
        );
    }

    /// In the first of two narrow panels, the hints start after the name chips of their lanes.
    /// The second panel has no chip, so its hints stay in its middle.
    #[test]
    fn hints_of_narrow_panels_start_after_the_name_chip() {
        const READS: &str = "Zoom in to see the reads";
        let look = palette::look(false);
        let mut page = Page::new(601.0, &[300.0, 300.0], Labels::default(), look, estimate);
        page.record();
        let zoomed_out = Viewport::new(1_000_000, 300.0);
        let bases = || {
            let hint = sequence::scene(zoomed_out, [(0, &b"ACGT"[..])], BASE_HEIGHT, false);
            (hint, Vec::new())
        };
        let mut y = page.sequence(0.0, 2.0, &[bases(), bases()], 0);
        let lane = Lane {
            names: vec![("HG002_SNRPN.bam", look.0.muted)],
            height: 20.0,
            bodies: vec![Body::Hint(READS.to_owned()), Body::Hint(READS.to_owned())],
            notes: Vec::new(),
            hidden: 0,
        };
        y = page.lane(y, 2.0, &lane);
        let hints: Vec<(String, f32)> = page
            .picture(y)
            .marks
            .into_iter()
            .filter_map(|mark| match mark {
                Mark::Text { content, at, .. } if content.starts_with("Zoom") => {
                    Some((content, at.0))
                }
                _ => None,
            })
            .collect();
        // A letter is 0.6 of its size wide. The chip of the sequence takes 56 pixels and the chip
        // of the reads takes 98 pixels, with 6 pixels after each chip.
        let wanted = [
            (sequence::HINT, 62.0 + 97.2),
            (sequence::HINT, 301.0 + 150.0),
            (READS, 104.0 + 79.2),
            (READS, 301.0 + 150.0),
        ];
        assert_eq!(hints.len(), wanted.len(), "{hints:?}");
        for ((words, x), (hint, middle)) in hints.iter().zip(wanted) {
            assert_eq!(words, hint);
            assert!((x - middle).abs() < 0.01, "{words} at {x}, not at {middle}");
        }
    }

    /// A text with its place.
    type Words = (String, (f32, f32));

    /// The width of a page with two lanes, and its texts.
    fn texts(labels: Labels) -> (f32, Vec<Words>) {
        let muted = palette::look(false).0.muted;
        let mut page = page(labels);
        page.record();
        let mut y = page.rulers(0.0, &[Ruler::Name(Some("chr1".to_owned()))]);
        y = page.sequence(y, 2.0, &[(Vec::new(), Vec::new())], 0);
        for (name, height) in [("genes.bed", 16.0), ("HG002_SNRPN.bam", 60.0)] {
            let lane = Lane {
                names: vec![(name, muted)],
                height,
                bodies: vec![Body::Scene(block())],
                notes: Vec::new(),
                hidden: 0,
            };
            y = page.lane(y, 2.0, &lane);
        }
        let picture = page.picture(y);
        let texts = picture.marks.iter().filter_map(|mark| match mark {
            Mark::Text { content, at, .. } => Some((content.clone(), *at)),
            _ => None,
        });
        (picture.width, texts.collect())
    }

    #[test]
    fn names_show_on_the_lanes_at_their_left_or_not_at_all() {
        let words = |labels| -> Vec<String> {
            texts(labels)
                .1
                .into_iter()
                .map(|(words, _)| words)
                .collect()
        };
        let named = |names| Labels {
            names,
            ..Labels::default()
        };
        let lanes = ["chr1", "Sequence", "genes.bed", "HG002_SNRPN.bam"];
        assert_eq!(words(named(Names::Lanes)), lanes);
        assert_eq!(words(named(Names::Hidden)), ["chr1"]);
        let (width, side) = texts(named(Names::Side(74.0)));
        assert_eq!(width, 274.0);
        let shown: Vec<&str> = side.iter().map(|(words, _)| words.as_str()).collect();
        let wanted = ["chr1", "Sequence", "genes.bed", "HG002_SNRP", "N.bam"];
        assert_eq!(shown, wanted);
        assert_eq!(side[0].1.0, 174.0, "the data starts after the names");
        let places: Vec<f32> = side[1..].iter().map(|(_, at)| at.0).collect();
        assert_eq!(places, [6.0; 4]);
    }

    #[test]
    fn larger_text_makes_a_higher_ruler() {
        let large = Labels {
            size: 13.0,
            ruler: 15.0,
            names: Names::Lanes,
        };
        assert_eq!(page(large).rulers(0.0, &[Ruler::Name(None)]), 25.0);
        let (_, _, _, height) = page(large).label_box(0.0, &[]);
        assert!((height - 16.9).abs() < 1e-3, "{height}");
        assert_eq!((large.lines(40.0), large.lines(5.0)), (2, 1));
    }

    #[test]
    fn long_names_wrap_at_spaces_or_at_any_letter() {
        let lines = |name: &str| wrapped(name, 5.0, |text| text.chars().count() as f32);
        assert_eq!(lines("two words"), ["two", "words"]);
        assert_eq!(lines("a b c d"), ["a b c", "d"]);
        assert_eq!(lines("abcdefgh.bam"), ["abcde", "fgh.b", "am"]);
        assert_eq!(lines("µµµµµµ"), ["µµµµµ", "µ"]);
        assert_eq!(lines(" "), [""; 0]);
        assert_eq!(
            wrapped("abc", 0.5, |text| text.len() as f32),
            ["a", "b", "c"]
        );
    }

    /// The box of the label of a lane is the chip that the lane draws, so a page can find the
    /// label under the pointer.
    #[test]
    fn label_boxes_are_the_chips_of_lanes() {
        let (_, data) = palette::look(false);
        let mut page = page(Labels::default());
        page.record();
        let names = vec![("a.bw", data.hues[0]), ("b.bw", data.hues[1])];
        let label = page.label_box(30.0, &names);
        assert_eq!(label, (0.0, 30.0, 62.0, 13.0));
        let lane = Lane {
            names,
            height: 20.0,
            bodies: vec![Body::Space],
            notes: Vec::new(),
            hidden: 0,
        };
        let y = page.lane(30.0, 2.0, &lane);
        let chips: Vec<(f32, f32, f32, f32)> = page
            .picture(y)
            .marks
            .iter()
            .filter_map(|mark| match mark {
                Mark::Rect { area, radius, .. } if *radius > 0.0 => Some(*area),
                _ => None,
            })
            .collect();
        assert_eq!(chips, [label]);
    }
}
