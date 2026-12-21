//! The profile and the heatmap of each signal around a set of features, side by side. The profile
//! is a line through the mean of each bin. The heatmap has a band for each group of rows, with the
//! highest rows at the top.

use std::borrow::Cow;
use std::cmp::Ordering;

use genie_core::around::{Anchor, BIN, BODY, FLANK};
use genie_core::grouped;

use crate::scene::{Align, Font, Hue, LABEL_INSET, LABEL_SIZE, Paint, Primitive};
use crate::signal::{self, Scale};

/// The height of the drawing.
pub const HEIGHT: f32 = 256.0;
/// The height of the heatmap. Each band of rows is one pixel high or more.
pub const HEAT: f32 = 160.0;
/// The space at the left and at the right of the drawing.
const MARGIN: f32 = 8.0;
/// The space between two signals.
const GAP: f32 = 16.0;
/// The width of each signal when the panel is too narrow for all of them.
const NARROWEST: f32 = 140.0;
const NAME_SIZE: f32 = 11.0;
const CHART_TOP: f32 = 20.0;
/// The height of the profile.
const CHART: f32 = 56.0;
const HEAT_TOP: f32 = 80.0;
const AXIS_SIZE: f32 = 10.0;
/// The width of the line of a profile.
const LINE: f32 = 1.5;
/// The number of bins of a flank.
const SIDE: usize = (FLANK / BIN) as usize;
/// The width of a character of a name, in parts of the size of its font.
const EM: f32 = 0.6;

/// A signal as the drawing needs it.
#[derive(Debug, Clone, Copy)]
pub struct Heatmap<'a> {
    pub name: &'a str,
    pub hue: Hue,
    /// The mean of each bin.
    pub profile: &'a [Option<f32>],
    /// The levels of the colors of each band of rows, from the top.
    pub bands: &'a [Vec<Option<i8>>],
}

/// The place of the pointer in the drawing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Hit {
    pub signal: usize,
    pub column: usize,
    /// The row under the pointer, or nothing over a profile.
    pub row: Option<usize>,
}

/// The places of the parts of the drawing.
#[derive(Debug, Clone, PartialEq)]
pub struct Plan {
    anchor: Anchor,
    signals: usize,
    columns: usize,
    rows: usize,
    /// The width of each signal.
    each: f32,
}

impl Plan {
    /// The signals share the width of the panel, and each one gets `NARROWEST` pixels or more.
    pub fn new(anchor: Anchor, signals: usize, rows: usize, width: f32) -> Self {
        let room = width - 2.0 * MARGIN - GAP * signals.saturating_sub(1) as f32;
        Self {
            anchor,
            signals,
            columns: anchor.columns(),
            rows,
            each: (room / signals.max(1) as f32).max(NARROWEST),
        }
    }

    /// The width of the whole drawing. It is wider than the panel when the signals need more room.
    pub fn width(&self) -> f32 {
        let gaps = GAP * self.signals.saturating_sub(1) as f32;
        2.0 * MARGIN + self.each * self.signals as f32 + gaps
    }

    fn left(&self, signal: usize) -> f32 {
        MARGIN + signal as f32 * (self.each + GAP)
    }

    fn cell(&self) -> f32 {
        self.each / self.columns as f32
    }

    /// The signal, the bin and the row under a point.
    pub fn hit(&self, x: f32, y: f32) -> Option<Hit> {
        if !(CHART_TOP..HEAT_TOP + HEAT).contains(&y) || x < MARGIN {
            return None;
        }
        let signal = ((x - MARGIN) / (self.each + GAP)) as usize;
        let inside = x - self.left(signal);
        if signal >= self.signals || inside >= self.each {
            return None;
        }
        let column = ((inside / self.cell()) as usize).min(self.columns - 1);
        let row = (y >= HEAT_TOP && self.rows > 0).then(|| {
            let row = (y - HEAT_TOP) / HEAT * self.rows as f32;
            (row as usize).min(self.rows - 1)
        });
        Some(Hit {
            signal,
            column,
            row,
        })
    }

    /// The drawing of each signal, with a line down the bin and across the row of a hit.
    pub fn scene(&self, heatmaps: &[Heatmap<'_>], hit: Option<Hit>) -> Vec<Primitive> {
        let mut primitives = Vec::new();
        for (signal, heatmap) in heatmaps.iter().enumerate() {
            let left = self.left(signal);
            primitives.push(Primitive::Text {
                x: left,
                y: NAME_SIZE / 2.0 + 3.0,
                content: Cow::Owned(fitted(heatmap.name, self.each, NAME_SIZE)),
                size: NAME_SIZE,
                paint: Paint::Text,
                font: Font::Ui,
                align: Align::Start,
            });
            self.heat(&mut primitives, left, heatmap.bands);
            self.chart(&mut primitives, left, heatmap);
            self.axis(&mut primitives, left);
            if let Some(hit) = hit {
                self.marks(&mut primitives, left, hit);
            }
        }
        primitives
    }

    /// The places of the anchor in each signal, as parts of its width, with their names.
    fn anchors(&self) -> Vec<(f32, &'static str)> {
        let share = |bins: usize| bins as f32 / self.columns as f32;
        match self.anchor {
            Anchor::Body => vec![(share(SIDE), "Start"), (share(SIDE + BODY), "End")],
            anchor => vec![(0.5, anchor.label())],
        }
    }

    /// A box for each run of bins with one level in each band. Bins without values have no box.
    fn heat(&self, primitives: &mut Vec<Primitive>, left: f32, bands: &[Vec<Option<i8>>]) {
        let height = HEAT / bands.len().max(1) as f32;
        let cell = self.cell();
        for (band, levels) in bands.iter().enumerate() {
            let y = HEAT_TOP + band as f32 * height;
            let mut column = 0;
            for run in levels.chunk_by(|a, b| a == b) {
                if let Some(level) = run[0] {
                    primitives.push(Primitive::Rect {
                        x: left + column as f32 * cell,
                        y,
                        width: run.len() as f32 * cell,
                        height,
                        paint: Paint::Change(level),
                    });
                }
                column += run.len();
            }
        }
    }

    /// The line of a profile from zero, or from its lowest mean under zero, to its highest mean.
    /// A bin without a value breaks the line.
    fn chart(&self, primitives: &mut Vec<Primitive>, left: f32, heatmap: &Heatmap<'_>) {
        let bottom = CHART_TOP + CHART;
        primitives.push(rule(left, bottom, self.each));
        for (share, _) in self.anchors() {
            primitives.push(Primitive::Rect {
                x: left + share * self.each,
                y: CHART_TOP,
                width: 1.0,
                height: CHART,
                paint: Paint::Line,
            });
        }
        let (low, high) = heatmap
            .profile
            .iter()
            .flatten()
            .fold((0.0_f32, f32::NEG_INFINITY), |(low, high), value| {
                (low.min(*value), high.max(*value))
            });
        if !high.is_finite() {
            return;
        }
        let high = if high > low { high } else { low + 1.0 };
        let y = |value: f32| bottom - (value - low) / (high - low) * CHART;
        if low < 0.0 {
            primitives.push(rule(left, y(0.0), self.each));
        }
        let cell = self.cell();
        let mut previous = None;
        for (column, value) in heatmap.profile.iter().enumerate() {
            let point = value.map(|value| (left + (column as f32 + 0.5) * cell, y(value)));
            if let (Some(from), Some(to)) = (previous, point) {
                primitives.push(Primitive::Line {
                    from,
                    to,
                    width: LINE,
                    paint: Paint::Hue(heatmap.hue),
                });
            }
            previous = point;
        }
        primitives.push(Primitive::Label {
            x: left + self.each - LABEL_INSET,
            y: CHART_TOP + LABEL_SIZE / 2.0 + 1.0,
            content: Cow::Owned(signal::label(Scale {
                min: low,
                max: high,
            })),
            size: LABEL_SIZE,
            align: Align::End,
        });
    }

    /// The flanks at the ends of a signal and the anchors between them.
    fn axis(&self, primitives: &mut Vec<Primitive>, left: f32) {
        let flank = FLANK / 1_000;
        let mut labels = vec![
            (0.0, format!("-{flank} kb"), Align::Start),
            (1.0, format!("+{flank} kb"), Align::End),
        ];
        let anchors = self.anchors().into_iter();
        labels.extend(anchors.map(|(share, name)| (share, name.to_owned(), Align::Center)));
        for (share, content, align) in labels {
            primitives.push(Primitive::Text {
                x: left + share * self.each,
                y: HEAT_TOP + HEAT + AXIS_SIZE / 2.0 + 3.0,
                content: Cow::Owned(content),
                size: AXIS_SIZE,
                paint: Paint::Muted,
                font: Font::Ui,
                align,
            });
        }
    }

    /// A line down the bin under the pointer, and a line across the row under it.
    fn marks(&self, primitives: &mut Vec<Primitive>, left: f32, hit: Hit) {
        primitives.push(Primitive::Rect {
            x: left + (hit.column as f32 + 0.5) * self.cell() - 0.5,
            y: CHART_TOP,
            width: 1.0,
            height: HEAT_TOP + HEAT - CHART_TOP,
            paint: Paint::Text,
        });
        if let Some(row) = hit.row {
            let y = HEAT_TOP + (row as f32 + 0.5) / self.rows.max(1) as f32 * HEAT;
            primitives.push(Primitive::Rect {
                x: left,
                y: y - 0.5,
                width: self.each,
                height: 1.0,
                paint: Paint::Text,
            });
        }
    }
}

/// A line across a signal.
fn rule(left: f32, y: f32, width: f32) -> Primitive {
    Primitive::Rect {
        x: left,
        y,
        width,
        height: 1.0,
        paint: Paint::Line,
    }
}

/// A name that fits a width, with an ellipsis at the end when it is too long.
fn fitted(name: &str, width: f32, size: f32) -> String {
    let most = (width / (size * EM)).floor().max(1.0) as usize;
    if name.chars().count() <= most {
        return name.to_owned();
    }
    let mut short: String = name.chars().take(most - 1).collect();
    short.push('…');
    short
}

/// The bases of a bin around its anchor, in words.
pub fn offset(anchor: Anchor, column: usize) -> String {
    let bases = |bin: usize, from: &str| {
        let start = bin as u64 * BIN;
        format!(
            "{} to {} bp from the {from}",
            signed(start),
            signed(start + BIN)
        )
    };
    match anchor {
        Anchor::Start => bases(column, "start"),
        Anchor::Center => bases(column, "center"),
        Anchor::Body if column < SIDE => bases(column, "start"),
        Anchor::Body if column < SIDE + BODY => {
            let part = column - SIDE;
            let share = |part: usize| part * 100 / BODY;
            format!("{} to {} % of the feature", share(part), share(part + 1))
        }
        Anchor::Body => bases(column - BODY, "end"),
    }
}

/// The first base of a bin around its anchor, for the columns of a table. The bins of a body have
/// their share of the feature.
pub fn bin(anchor: Anchor, column: usize) -> String {
    match anchor {
        Anchor::Start | Anchor::Center => signed(column as u64 * BIN).replace(',', ""),
        Anchor::Body if column < SIDE => format!("start-{}", FLANK - column as u64 * BIN),
        Anchor::Body if column < SIDE + BODY => format!("{}%", (column - SIDE) * 100 / BODY),
        Anchor::Body => format!("end+{}", (column - SIDE - BODY) as u64 * BIN),
    }
}

/// The place of a base of a window around its anchor, with its sign. The window starts `FLANK`
/// bases before the anchor.
fn signed(bases: u64) -> String {
    match bases.cmp(&FLANK) {
        Ordering::Less => format!("-{}", grouped(FLANK - bases)),
        Ordering::Equal => "0".to_owned(),
        Ordering::Greater => format!("+{}", grouped(bases - FLANK)),
    }
}

#[cfg(test)]
mod tests {
    use genie_core::around::Anchor;

    use super::{HEAT, Heatmap, Hit, Plan, bin, fitted, offset};
    use crate::scene::{Align, Hue, Paint, Primitive};

    fn heatmap<'a>(profile: &'a [Option<f32>], bands: &'a [Vec<Option<i8>>]) -> Heatmap<'a> {
        Heatmap {
            name: "H3K4me3",
            hue: Hue::Blue,
            profile,
            bands,
        }
    }

    fn texts(primitives: &[Primitive]) -> Vec<(String, f32, Align)> {
        primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Text {
                    content, x, align, ..
                } => Some((content.to_string(), *x, *align)),
                _ => None,
            })
            .collect()
    }

    #[test]
    fn signals_share_the_width_of_the_panel() {
        let plan = Plan::new(Anchor::Start, 2, 10, 600.0);
        assert_eq!((plan.each, plan.width()), (284.0, 600.0));
        let narrow = Plan::new(Anchor::Start, 4, 10, 400.0);
        assert_eq!((narrow.each, narrow.width()), (140.0, 624.0));
        assert_eq!(Plan::new(Anchor::Body, 1, 3, 400.0).columns, 150);
    }

    #[test]
    fn hits_find_the_signal_the_bin_and_the_row() {
        let plan = Plan::new(Anchor::Start, 2, 10, 600.0);
        let hit = |x, y| plan.hit(x, y);
        let profile = Hit {
            signal: 0,
            column: 0,
            row: None,
        };
        assert_eq!(hit(9.0, 30.0), Some(profile));
        let row = Hit {
            signal: 1,
            column: 50,
            row: Some(5),
        };
        assert_eq!(hit(452.0, 160.0), Some(row));
        assert_eq!(
            hit(450.0, 80.0 + HEAT - 0.01).and_then(|hit| hit.row),
            Some(9)
        );
        assert_eq!(
            [hit(297.0, 100.0), hit(5.0, 100.0), hit(600.0, 100.0)],
            [None; 3]
        );
        assert_eq!([hit(100.0, 19.0), hit(100.0, 80.0 + HEAT)], [None; 2]);
    }

    #[test]
    fn heatmaps_join_the_bins_of_one_level() {
        let plan = Plan::new(Anchor::Start, 1, 2, 316.0);
        let mut first = vec![Some(10); 50];
        first.extend([None; 20]);
        first.extend([Some(10); 30]);
        let bands = [first, vec![Some(-5); 100]];
        let primitives = plan.scene(&[heatmap(&[], &bands)], None);
        let boxes: Vec<_> = primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Rect {
                    x,
                    y,
                    width,
                    height,
                    paint: Paint::Change(level),
                } => Some((*x, *y, *width, *height, *level)),
                _ => None,
            })
            .collect();
        assert_eq!(
            boxes,
            [
                (8.0, 80.0, 150.0, 80.0, 10),
                (218.0, 80.0, 90.0, 80.0, 10),
                (8.0, 160.0, 300.0, 80.0, -5)
            ]
        );
    }

    #[test]
    fn profiles_draw_a_line_between_bins_with_values() {
        let plan = Plan::new(Anchor::Start, 1, 1, 216.0);
        let mut profile = vec![None; 100];
        profile[..5].copy_from_slice(&[Some(0.0), Some(2.0), None, Some(4.0), Some(4.0)]);
        let primitives = plan.scene(&[heatmap(&profile, &[])], None);
        let lines: Vec<_> = primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Line { from, to, .. } => Some((*from, *to)),
                _ => None,
            })
            .collect();
        assert_eq!(
            lines,
            [((9.0, 76.0), (11.0, 48.0)), ((15.0, 20.0), (17.0, 20.0))]
        );
        let label = primitives.iter().find_map(|primitive| match primitive {
            Primitive::Label { content, .. } => Some(content.to_string()),
            _ => None,
        });
        assert_eq!(label.as_deref(), Some("0-4"));
        let empty = plan.scene(&[heatmap(&[None; 100], &[])], None);
        assert!(
            !empty
                .iter()
                .any(|primitive| matches!(primitive, Primitive::Label { .. }))
        );
    }

    #[test]
    fn axes_name_the_flanks_and_the_anchors() {
        let start = Plan::new(Anchor::Start, 1, 1, 316.0);
        let labels = texts(&start.scene(&[heatmap(&[], &[])], None));
        assert_eq!(
            labels[1..],
            [
                ("-2 kb".to_owned(), 8.0, Align::Start),
                ("+2 kb".to_owned(), 308.0, Align::End),
                ("Start".to_owned(), 158.0, Align::Center),
            ]
        );
        let body = Plan::new(Anchor::Body, 1, 1, 316.0);
        let labels = texts(&body.scene(&[heatmap(&[], &[])], None));
        let anchors: Vec<_> = labels[3..]
            .iter()
            .map(|(name, x, _)| (name.as_str(), *x))
            .collect();
        assert_eq!(anchors, [("Start", 108.0), ("End", 208.0)]);
    }

    #[test]
    fn offsets_name_the_bases_of_each_bin() {
        assert_eq!(
            offset(Anchor::Start, 0),
            "-2,000 to -1,960 bp from the start"
        );
        assert_eq!(offset(Anchor::Center, 50), "0 to +40 bp from the center");
        assert_eq!(offset(Anchor::Body, 49), "-40 to 0 bp from the start");
        assert_eq!(offset(Anchor::Body, 50), "0 to 2 % of the feature");
        assert_eq!(offset(Anchor::Body, 99), "98 to 100 % of the feature");
        assert_eq!(offset(Anchor::Body, 100), "0 to +40 bp from the end");
        assert_eq!(
            offset(Anchor::Body, 149),
            "+1,960 to +2,000 bp from the end"
        );
    }

    #[test]
    fn bins_have_short_names_for_the_columns_of_tables() {
        let names = |anchor, columns: &[usize]| {
            let names = columns.iter().map(|&column| bin(anchor, column));
            names.collect::<Vec<_>>()
        };
        let start = names(Anchor::Start, &[0, 49, 50, 99]);
        assert_eq!(start, ["-2000", "-40", "0", "+1960"]);
        let body = names(Anchor::Body, &[0, 49, 50, 99, 100, 149]);
        let ends = ["start-2000", "start-40", "0%", "98%", "end+0", "end+1960"];
        assert_eq!(body, ends);
    }

    #[test]
    fn long_names_end_with_an_ellipsis() {
        assert_eq!(fitted("H3K27ac of the liver", 70.0, 11.0), "H3K27ac o…");
        assert_eq!(fitted("H3K27ac", 70.0, 11.0), "H3K27ac");
        assert_eq!(fitted("H3K27ac", 1.0, 11.0), "…");
    }
}
