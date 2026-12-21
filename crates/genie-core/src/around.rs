//! The signal around a set of features, as `computeMatrix` and `plotHeatmap` of `deepTools` show
//! it. Each feature gets a row of bins around one of its points. Each signal gets a matrix of these
//! rows. The mean of each column is the profile of the signal, and the rows make the heatmap.

use std::cmp::Ordering;

use crate::signal::{self, Summary};
use crate::{Region, Strand};

/// The bases on each side of the point of a feature, and before and after its body.
pub const FLANK: u64 = 2_000;
/// The bases of each bin of a flank.
pub const BIN: u64 = 40;
/// The number of bins of the body of a feature. A long and a short feature have the same number.
pub const BODY: usize = 50;
/// The most rows of a matrix. A larger set of features gives a sample of evenly spaced ones.
pub const MOST: usize = 20_000;
/// The number of bins of a flank.
const SIDE: usize = (FLANK / BIN) as usize;
/// The share of the values that are under the value with the full color.
const SHARE: f64 = 0.98;

/// The point of each feature that the rows line up on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Anchor {
    /// The start of each feature on its strand, as a transcription start site.
    #[default]
    Start,
    /// The middle of each feature, as the summit of a peak.
    Center,
    /// The whole feature, in the same number of bins for each length, with a flank on each side.
    Body,
}

impl Anchor {
    pub const ALL: [Self; 3] = [Self::Start, Self::Center, Self::Body];

    pub fn label(self) -> &'static str {
        match self {
            Self::Start => "Start",
            Self::Center => "Center",
            Self::Body => "Body",
        }
    }

    /// The number of bins of each row.
    pub fn columns(self) -> usize {
        match self {
            Self::Start | Self::Center => 2 * SIDE,
            Self::Body => 2 * SIDE + BODY,
        }
    }
}

/// Bins of one size in the window of a feature, in the order of the contig.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Part {
    /// The number of bins at the start that begin before the contig. They have no bases.
    pub missing: usize,
    /// The bases of the other bins, which split them into equal parts. A part without such bins
    /// has no bases.
    pub region: Option<Region>,
    /// The number of all bins.
    pub count: usize,
}

impl Part {
    /// A number of bins of `BIN` bases. The first bin starts `FLANK` bases before a place.
    fn flank(at: u64, count: usize) -> Self {
        let missing = (FLANK.saturating_sub(at).div_ceil(BIN) as usize).min(count);
        let bins = count - missing;
        let region = (bins > 0).then(|| {
            let start = at + missing as u64 * BIN - FLANK;
            Region::between(start, start + bins as u64 * BIN)
        });
        Self {
            missing,
            region,
            count,
        }
    }

    /// `BODY` bins that split the bases of a feature. A feature without bases gets the base at its
    /// start.
    fn body(span: Region) -> Self {
        let end = span.end().max(span.start() + 1);
        Self {
            missing: 0,
            region: Some(Region::between(span.start(), end)),
            count: BODY,
        }
    }

    /// The bases of each bin that has bases. They set the detail of the signal to read.
    pub fn size(&self) -> u64 {
        let bins = (self.count - self.missing) as u64;
        self.region
            .map_or(BIN, |region| region.len().checked_div(bins).unwrap_or(BIN))
            .max(1)
    }

    /// The mean of the signal in each bin, or `NaN` for a bin without data. The summaries are in
    /// the order of the contig.
    fn values(&self, summaries: &[Summary]) -> Vec<f32> {
        let found = self.region.map_or_else(Vec::new, |region| {
            signal::bins(summaries, region, self.count - self.missing)
        });
        let mut values = vec![f32::NAN; self.missing];
        values.extend(
            found
                .into_iter()
                .map(|bin| bin.map_or(f32::NAN, |bin| bin.mean() as f32)),
        );
        values
    }
}

/// The bins around a feature. Two features with the same window have the same row.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Window {
    /// The parts in the order of the contig.
    pub parts: Vec<Part>,
    /// Whether the feature is on the reverse strand. Its row then starts at the end of the window.
    pub reverse: bool,
}

impl Window {
    pub fn new(span: Region, strand: Strand, anchor: Anchor) -> Self {
        let reverse = strand == Strand::Reverse;
        let parts = match anchor {
            Anchor::Start if reverse => vec![Part::flank(span.end(), 2 * SIDE)],
            Anchor::Start => vec![Part::flank(span.start(), 2 * SIDE)],
            Anchor::Center => vec![Part::flank(span.start() + span.len() / 2, 2 * SIDE)],
            Anchor::Body => vec![
                Part::flank(span.start(), SIDE),
                Part::body(span),
                Part::flank(span.end() + FLANK, SIDE),
            ],
        };
        Self { parts, reverse }
    }

    /// The value of each bin, from the upstream end of the window. `read` gives the signal of a
    /// region in the order of the contig, for bins of a number of bases.
    pub fn row<E>(
        &self,
        mut read: impl FnMut(Region, u64) -> Result<Vec<Summary>, E>,
    ) -> Result<Vec<f32>, E> {
        let mut row = Vec::new();
        for part in &self.parts {
            let summaries = match part.region {
                Some(region) => read(region, part.size())?,
                None => Vec::new(),
            };
            row.extend(part.values(&summaries));
        }
        if self.reverse {
            row.reverse();
        }
        Ok(row)
    }
}

/// The values of one signal around each feature, row by row.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Matrix {
    pub columns: usize,
    /// The values, row by row. `NaN` marks a bin without data.
    pub values: Vec<f32>,
}

impl Matrix {
    pub fn rows(&self) -> usize {
        self.values.len().checked_div(self.columns).unwrap_or(0)
    }

    pub fn row(&self, row: usize) -> &[f32] {
        &self.values[row * self.columns..(row + 1) * self.columns]
    }

    /// The mean of the values of a row, or nothing for a row without values.
    pub fn mean(&self, row: usize) -> Option<f32> {
        mean(self.row(row).iter().copied())
    }

    /// The mean of each column in some rows, or nothing for a column without values in them.
    pub fn band(&self, rows: &[usize]) -> Vec<Option<f32>> {
        (0..self.columns)
            .map(|column| {
                mean(
                    rows.iter()
                        .map(|row| self.values[row * self.columns + column]),
                )
            })
            .collect()
    }

    /// The mean of each column in all rows.
    pub fn profile(&self) -> Vec<Option<f32>> {
        self.band(&(0..self.rows()).collect::<Vec<_>>())
    }
}

/// The mean of the values that are not `NaN`, or nothing without such values.
fn mean(values: impl Iterator<Item = f32>) -> Option<f32> {
    let (sum, count) = values
        .filter(|value| !value.is_nan())
        .fold((0.0, 0_u32), |(sum, count), value| {
            (sum + f64::from(value), count + 1)
        });
    (count > 0).then(|| (sum / f64::from(count)) as f32)
}

/// The order of the rows of a matrix, from the highest mean. Rows without values go last, and rows
/// with the same mean keep their order.
pub fn order(matrix: &Matrix) -> Vec<usize> {
    let means: Vec<Option<f32>> = (0..matrix.rows()).map(|row| matrix.mean(row)).collect();
    let mut order: Vec<usize> = (0..means.len()).collect();
    order.sort_by(|&a, &b| match (means[a], means[b]) {
        (Some(a), Some(b)) => b.total_cmp(&a),
        (Some(_), None) => Ordering::Less,
        (None, Some(_)) => Ordering::Greater,
        (None, None) => Ordering::Equal,
    });
    order
}

/// The places of evenly spaced items, at most `most` of them, from a number of items. The first
/// item is always there.
pub fn sample(count: usize, most: usize) -> Vec<usize> {
    let taken = count.min(most) as u64;
    (0..taken)
        .map(|index| (index * count as u64 / taken) as usize)
        .collect()
}

/// The colors of the values of a matrix.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Scale {
    /// The value with the full color. Higher values get the full color too.
    pub full: f32,
    /// Whether values under zero get colors from the other end of the colors.
    pub signed: bool,
}

impl Scale {
    /// The full color goes to the value that is higher than 98 % of the values. When the value
    /// that is lower than 98 % of them is under zero, the colors are signed. The full color then
    /// goes to the larger size of these two values.
    pub fn new(values: &[f32]) -> Self {
        let mut found: Vec<f32> = values
            .iter()
            .copied()
            .filter(|value| !value.is_nan())
            .collect();
        let Some(last) = found.len().checked_sub(1) else {
            return Self {
                full: 0.0,
                signed: false,
            };
        };
        let mut at = |share: f64| {
            let place = (last as f64 * share).round() as usize;
            *found.select_nth_unstable_by(place, f32::total_cmp).1
        };
        let (high, low) = (at(SHARE), at(1.0 - SHARE));
        let signed = low < 0.0;
        let full = if signed { high.max(-low) } else { high };
        Self { full, signed }
    }

    /// The level of the color of a value, from -100 to 100, or nothing for a value that is
    /// missing.
    pub fn level(self, value: f32) -> Option<i8> {
        if value.is_nan() {
            return None;
        }
        if self.full <= 0.0 {
            return Some(0);
        }
        let low = if self.signed { -1.0 } else { 0.0 };
        Some(((value / self.full).clamp(low, 1.0) * 100.0).round() as i8)
    }
}

#[cfg(test)]
mod tests {
    use super::{Anchor, Matrix, Part, Scale, Window, order, sample};
    use crate::signal::Summary;
    use crate::{Region, Strand};

    fn summary(start: u64, end: u64, value: f32) -> Summary {
        Summary::single(Region::between(start, end), value)
    }

    fn part(missing: usize, region: Option<(u64, u64)>, count: usize) -> Part {
        Part {
            missing,
            region: region.map(|(start, end)| Region::between(start, end)),
            count,
        }
    }

    #[test]
    fn anchors_have_labels_and_a_number_of_columns() {
        assert_eq!(Anchor::ALL.map(Anchor::label), ["Start", "Center", "Body"]);
        assert_eq!(Anchor::ALL.map(Anchor::columns), [100, 100, 150]);
        assert_eq!(Anchor::default(), Anchor::Start);
    }

    #[test]
    fn windows_line_up_on_the_start_of_each_strand() {
        let span = Region::between(5_000, 6_000);
        let forward = Window::new(span, Strand::Forward, Anchor::Start);
        assert_eq!(forward.parts, [part(0, Some((3_000, 7_000)), 100)]);
        assert!(!forward.reverse);
        assert_eq!(Window::new(span, Strand::Unknown, Anchor::Start), forward);
        let reverse = Window::new(span, Strand::Reverse, Anchor::Start);
        assert_eq!(reverse.parts, [part(0, Some((4_000, 8_000)), 100)]);
        assert!(reverse.reverse);
    }

    #[test]
    fn windows_line_up_on_the_middle_or_on_the_whole_body() {
        let span = Region::between(5_000, 6_001);
        let center = Window::new(span, Strand::Reverse, Anchor::Center);
        assert_eq!(center.parts, [part(0, Some((3_500, 7_500)), 100)]);
        assert!(center.reverse);
        let body = Window::new(
            Region::between(10_000, 12_345),
            Strand::Forward,
            Anchor::Body,
        );
        assert_eq!(
            body.parts,
            [
                part(0, Some((8_000, 10_000)), 50),
                part(0, Some((10_000, 12_345)), 50),
                part(0, Some((12_345, 14_345)), 50),
            ]
        );
        assert_eq!(
            body.parts.iter().map(Part::size).collect::<Vec<_>>(),
            [40, 46, 40]
        );
    }

    #[test]
    fn bins_before_the_contig_are_missing() {
        let short = Window::new(Region::between(100, 110), Strand::Forward, Anchor::Body);
        assert_eq!(
            short.parts,
            [
                part(48, Some((20, 100)), 50),
                part(0, Some((100, 110)), 50),
                part(0, Some((110, 2_110)), 50),
            ]
        );
        assert_eq!(
            short.parts.iter().map(Part::size).collect::<Vec<_>>(),
            [40, 1, 40]
        );
        let empty = Window::new(Region::between(0, 0), Strand::Forward, Anchor::Body);
        assert_eq!(
            empty.parts[..2],
            [part(50, None, 50), part(0, Some((0, 1)), 50)]
        );
        assert_eq!(empty.parts[0].size(), 40);
        let starts = [1_999, 2_000]
            .map(|at| Window::new(Region::between(at, at), Strand::Forward, Anchor::Start).parts);
        assert_eq!(
            starts,
            [
                [part(1, Some((39, 3_999)), 100)],
                [part(0, Some((0, 4_000)), 100)]
            ]
        );
    }

    #[test]
    fn rows_have_the_mean_of_each_bin_from_the_upstream_end() {
        let summaries = vec![
            summary(0, 20, 2.0),
            summary(20, 60, 4.0),
            summary(3_960, 4_000, 7.0),
        ];
        let mut asked = Vec::new();
        let mut read = |region: Region, size: u64| {
            asked.push((region, size));
            Ok::<_, ()>(summaries.clone())
        };
        let forward = Window::new(
            Region::between(2_000, 2_500),
            Strand::Forward,
            Anchor::Start,
        );
        let reverse = Window::new(Region::between(0, 2_000), Strand::Reverse, Anchor::Start);
        let row = forward.row(&mut read).unwrap();
        let back = reverse.row(&mut read).unwrap();
        assert_eq!(asked, [(Region::between(0, 4_000), 40); 2]);
        assert_eq!((row.len(), row[0], row[1], row[99]), (100, 3.0, 4.0, 7.0));
        assert!(row[2..99].iter().all(|value| value.is_nan()));
        assert_eq!((back[0], back[98], back[99]), (7.0, 4.0, 3.0));
        let failed = forward.row(|_, _| Err("The file is gone."));
        assert_eq!(failed, Err("The file is gone."));
    }

    #[test]
    fn parts_without_bases_read_nothing() {
        let mut asked = Vec::new();
        let window = Window::new(Region::between(0, 0), Strand::Forward, Anchor::Body);
        let row = window
            .row(|region: Region, size: u64| {
                asked.push((region, size));
                Ok::<_, ()>(vec![summary(0, 1, 5.0)])
            })
            .unwrap();
        assert_eq!(
            asked,
            [(Region::between(0, 1), 1), (Region::between(0, 2_000), 40)]
        );
        assert_eq!(row.len(), 150);
        assert!(row[..50].iter().all(|value| value.is_nan()));
        assert_eq!(row[50..101], [5.0; 51]);
        assert!(row[101..].iter().all(|value| value.is_nan()));
        let near = Window::new(
            Region::between(1_999, 1_999),
            Strand::Forward,
            Anchor::Start,
        );
        let row = near
            .row(|_, _| Ok::<_, ()>(vec![summary(39, 79, 6.0)]))
            .unwrap();
        assert_eq!((row.len(), row[1]), (100, 6.0));
        assert!(row[0].is_nan() && row[2].is_nan());
    }

    #[test]
    fn matrices_give_profiles_bands_and_means() {
        let matrix = Matrix {
            columns: 2,
            values: vec![1.0, f32::NAN, 3.0, 4.0, f32::NAN, f32::NAN],
        };
        assert_eq!((matrix.rows(), matrix.row(1)), (3, &[3.0, 4.0][..]));
        assert_eq!(matrix.profile(), [Some(2.0), Some(4.0)]);
        assert_eq!(matrix.band(&[0, 2]), [Some(1.0), None]);
        assert_eq!(matrix.band(&[2, 1]), [Some(3.0), Some(4.0)]);
        let means = [0, 1, 2].map(|row| matrix.mean(row));
        assert_eq!(means, [Some(1.0), Some(3.5), None]);
        assert_eq!(Matrix::default().rows(), 0);
    }

    #[test]
    fn rows_go_from_the_highest_mean_to_the_rows_without_values() {
        let matrix = Matrix {
            columns: 1,
            values: vec![1.0, f32::NAN, 5.0, 1.0, 3.0],
        };
        assert_eq!(order(&matrix), [2, 4, 0, 3, 1]);
        let missing = Matrix {
            columns: 1,
            values: vec![f32::NAN, 2.0],
        };
        assert_eq!(order(&missing), [1, 0]);
    }

    #[test]
    fn samples_spread_over_all_items() {
        assert_eq!(sample(3, 5), [0, 1, 2]);
        assert_eq!(sample(4, 4), [0, 1, 2, 3]);
        assert_eq!(sample(10, 4), [0, 2, 5, 7]);
        assert_eq!(sample(0, 4), []);
    }

    #[test]
    fn the_full_color_goes_to_the_value_over_98_percent_of_the_values() {
        let mut values: Vec<f32> = (1..=100).map(|value| value as f32).collect();
        values.push(f32::NAN);
        let scale = Scale::new(&values);
        assert_eq!(
            scale,
            Scale {
                full: 98.0,
                signed: false
            }
        );
        let levels = [0.0, 49.0, 98.0, 500.0, -5.0, f32::NAN].map(|value| scale.level(value));
        assert_eq!(
            levels,
            [Some(0), Some(50), Some(100), Some(100), Some(0), None]
        );
        let mut zeros = vec![0.0; 10];
        zeros.push(5.0);
        assert_eq!(
            Scale::new(&zeros),
            Scale {
                full: 5.0,
                signed: false
            }
        );
    }

    #[test]
    fn values_under_zero_get_colors_of_their_own() {
        let values: Vec<f32> = (-100..=50).map(|value| value as f32).collect();
        let scale = Scale::new(&values);
        assert_eq!(
            scale,
            Scale {
                full: 97.0,
                signed: true
            }
        );
        let levels = [-48.5, -200.0, 24.25, 97.0].map(|value| scale.level(value));
        assert_eq!(levels, [Some(-50), Some(-100), Some(25), Some(100)]);
    }

    #[test]
    fn matrices_without_values_get_no_color() {
        let empty = Scale::new(&[f32::NAN]);
        assert_eq!(
            empty,
            Scale {
                full: 0.0,
                signed: false
            }
        );
        assert_eq!(Scale::new(&[0.0, 0.0]).level(3.0), Some(0));
    }
}
