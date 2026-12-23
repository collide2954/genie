//! The depth ratio of two read files, as tumor over normal. Each bin has the depth of each file
//! over its usual depth, and the log2 of the first over the second. Segments of bins with the
//! same ratio come from circular binary segmentation (CBS).

use std::iter;

use crate::Region;
use crate::alignment::{Alignment, Op};

/// The fewest bins of a segment.
pub const LEAST_BINS: usize = 5;
/// The largest p of the split of a segment, after the correction for the number of places where
/// the split could be.
pub const SPLIT_P: f64 = 0.001;
/// The usual difference between bins next to each other, in log2, under which bins do not join.
pub const SMOOTH: f64 = 0.3;
/// The fewest bins that can join. Fewer bins do not show how much noise they have.
const LEAST_JOINED: usize = 10;
/// The most windows of an index that join to one bin.
pub const MOST_JOINED: usize = 64;

/// A bin, with its span, the depth of each file over its usual depth, and the log2 of their
/// ratio.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bin {
    pub span: Region,
    pub first: f64,
    pub second: f64,
    pub ratio: f64,
}

/// Bins next to each other with the same ratio, with their span, their number and their mean
/// ratio.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Segment {
    pub span: Region,
    pub bins: usize,
    pub mean: f64,
}

/// The median of values, or nothing without values.
pub fn median(values: impl IntoIterator<Item = f64>) -> Option<f64> {
    let mut found: Vec<f64> = values.into_iter().collect();
    if found.is_empty() {
        return None;
    }
    found.sort_by(f64::total_cmp);
    let middle = found.len() / 2;
    Some(if found.len().is_multiple_of(2) {
        f64::midpoint(found[middle - 1], found[middle])
    } else {
        found[middle]
    })
}

/// The bins of two files with reads in both, with each depth over the usual depth of its file
/// and the log2 of their ratio. A bin without reads in a file has no ratio.
pub fn ratios(spans: &[Region], depths: (&[f64], &[f64]), usual: (f64, f64)) -> Vec<Bin> {
    if usual.0 <= 0.0 || usual.1 <= 0.0 {
        return Vec::new();
    }
    spans
        .iter()
        .zip(depths.0.iter().zip(depths.1))
        .filter(|(_, (first, second))| **first > 0.0 && **second > 0.0)
        .map(|(span, (first, second))| {
            let (first, second) = (first / usual.0, second / usual.1);
            Bin {
                span: *span,
                first,
                second,
                ratio: (first / second).log2(),
            }
        })
        .collect()
}

/// The bins of two files as `ratios` gives them, for dots. Bins with much noise join in twos,
/// again and again, until the bins next to each other are almost the same. An index gives the
/// depth of long reads only roughly in each window, but well in larger parts.
pub fn joined(spans: &[Region], depths: (&[f64], &[f64]), usual: (f64, f64)) -> Vec<Bin> {
    let mut size = 1;
    loop {
        let mean = |values: &[f64]| -> Vec<f64> {
            values
                .chunks(size)
                .map(|part| part.iter().sum::<f64>() / part.len() as f64)
                .collect()
        };
        let wide: Vec<Region> = spans
            .chunks(size)
            .map(|part| part[0].hull(part[part.len() - 1]))
            .collect();
        let bins = ratios(&wide, (&mean(depths.0), &mean(depths.1)), usual);
        let steps = bins
            .windows(2)
            .map(|pair| (pair[1].ratio - pair[0].ratio).abs());
        let noisy = median(steps).is_some_and(|step| step > SMOOTH);
        if !noisy || bins.len() < LEAST_JOINED || size == MOST_JOINED {
            return bins;
        }
        size *= 2;
    }
}

/// Counts the reads of a region in bins. Each read is one record in total, and its bases are in
/// all the bins that it covers.
#[derive(Debug, Clone)]
pub struct Counter {
    region: Region,
    size: u64,
    bases: Vec<u64>,
    records: f64,
}

impl Counter {
    pub fn new(region: Region, size: u64) -> Self {
        Self {
            region,
            size,
            bases: vec![0; region.len().div_ceil(size) as usize],
            records: 0.0,
        }
    }

    pub fn add(&mut self, alignment: &Alignment) {
        let mut position = alignment.start;
        let (mut all, mut inside) = (0, 0);
        for &(op, length) in &alignment.cigar {
            let next = position + u64::from(length);
            if matches!(op, Op::Match | Op::Equal | Op::Diff) {
                all += u64::from(length);
                let mut from = position.max(self.region.start());
                let to = next.min(self.region.end());
                while from < to {
                    let bin = (from - self.region.start()) / self.size;
                    let end = (self.region.start() + (bin + 1) * self.size).min(to);
                    self.bases[bin as usize] += end - from;
                    inside += end - from;
                    from = end;
                }
            }
            if op.consumes_reference() {
                position = next;
            }
        }
        if inside > 0 {
            self.records += inside as f64 / all as f64;
        }
    }

    /// The bins, and the records per Mb in each one. The bases of a bin give its records with the
    /// usual number of bases of a record.
    pub fn finish(self) -> (Vec<Region>, Vec<f64>) {
        let bases: u64 = self.bases.iter().sum();
        let each = self.records / bases.max(1) as f64;
        self.bases
            .iter()
            .zip(0..)
            .map(|(bases, index)| {
                let start = self.region.start() + index * self.size;
                let span = Region::between(start, (start + self.size).min(self.region.end()));
                (span, *bases as f64 * each / span.len() as f64 * 1e6)
            })
            .unzip()
    }
}

/// The segments of bins in order. A run of bins splits at the ends of the part that differs most
/// from the rest of the run, as in the circular binary segmentation of `DNAcopy`. Then each new
/// run splits again.
pub fn segments(bins: &[Bin]) -> Vec<Segment> {
    let values: Vec<f64> = bins.iter().map(|bin| bin.ratio).collect();
    let mut cuts = vec![0, values.len()];
    let mut runs = vec![(0, values.len())];
    while let Some((start, end)) = runs.pop() {
        if let Some((from, to)) = split(&values[start..end]) {
            let ends = [start, start + from, start + to, end];
            cuts.extend(&ends[1..3]);
            runs.extend(ends.windows(2).map(|pair| (pair[0], pair[1])));
        }
    }
    cuts.sort_unstable();
    cuts.dedup();
    cuts.windows(2)
        .map(|pair| {
            let (start, end) = (pair[0], pair[1]);
            Segment {
                span: bins[start].span.hull(bins[end - 1].span),
                bins: end - start,
                mean: values[start..end].iter().sum::<f64>() / (end - start) as f64,
            }
        })
        .collect()
}

/// The part of a run of bins whose mean differs most from the mean of the other bins, if the
/// difference is not by chance. The part is at the start of the run or in its middle, and all
/// parts have `LEAST_BINS` bins or more. The p of the t-test of the part against the other bins,
/// times the number of parts that it could be, must be under `SPLIT_P`.
fn split(values: &[f64]) -> Option<(usize, usize)> {
    let count = values.len();
    if count < 2 * LEAST_BINS {
        return None;
    }
    let last = count - LEAST_BINS;
    let n = count as f64;
    let mean = values.iter().sum::<f64>() / n;
    let mut spread = 0.0;
    let mut sums = vec![0.0];
    for (index, value) in values.iter().enumerate() {
        spread += (value - mean).powi(2);
        sums.push(sums[index] + value - mean);
    }
    // Bins of one ratio have only the spread of their rounding.
    let rounding = n * 1e-18;
    if rounding > spread {
        return None;
    }
    // The spread between a part and the other bins is the square of the sum of the part, times a
    // weight that follows from its size.
    let weights: Vec<f64> = (LEAST_BINS..=last)
        .map(|size| n / (size as f64 * (count - size) as f64))
        .collect();
    let (mut between, mut found, mut parts) = (0.0, (0, 0), 0);
    for from in iter::once(0).chain(LEAST_BINS..=last - LEAST_BINS) {
        let ends = &sums[from + LEAST_BINS..=last];
        parts += ends.len();
        for (size, (sum, weight)) in ends.iter().zip(&weights).enumerate() {
            let here = (sum - sums[from]).powi(2) * weight;
            if here > between {
                between = here;
                found = (from, from + LEAST_BINS + size);
            }
        }
    }
    let freedom = n - 2.0;
    let t = (between / ((spread - between).max(0.0) / freedom)).sqrt();
    let chance = two_sided(t, freedom) * parts as f64;
    if chance > SPLIT_P { None } else { Some(found) }
}

/// The two-sided p of a t with `freedom` degrees of freedom. Up to a t of 2 it is 1, because the
/// p is then over 0.045, which is by chance. The p is the regularized incomplete beta function of
/// freedom / (freedom + t²), with the parameters freedom / 2 and 1 / 2.
fn two_sided(t: f64, freedom: f64) -> f64 {
    if !t.is_finite() {
        return 0.0;
    }
    if t < 2.0 {
        return 1.0;
    }
    let (a, x) = (freedom / 2.0, freedom / (freedom + t * t));
    let gammas = ln_gamma(a + 0.5) - ln_gamma(a) - ln_gamma(0.5);
    let front = (gammas + a * x.ln() + 0.5 * (1.0 - x).ln()).exp();
    front * fraction(a, 0.5, x) / a
}

/// The continued fraction of the incomplete beta function of `x` with the parameters `a` and
/// `b`, by the method of Lentz. With an `x` under 1 no divisor is 0. For the `x` of a t from 2,
/// 30 terms give 12 digits.
fn fraction(a: f64, b: f64, x: f64) -> f64 {
    let mut upper = 1.0;
    let mut lower = 1.0 / (1.0 - (a + b) * x / (a + 1.0));
    let mut value = lower;
    for term in 1..=30 {
        let term = f64::from(term);
        let even = term * (b - term) * x / ((a + 2.0 * term - 1.0) * (a + 2.0 * term));
        let odd = -(a + term) * (a + b + term) * x / ((a + 2.0 * term) * (a + 2.0 * term + 1.0));
        for step in [even, odd] {
            lower = 1.0 / (1.0 + step * lower);
            upper = 1.0 + step / upper;
            value *= lower * upper;
        }
    }
    value
}

/// The log of the gamma function, by the approximation of Lanczos.
pub(crate) fn ln_gamma(x: f64) -> f64 {
    const COEFFICIENTS: [f64; 6] = [
        76.180_091_729_471_46,
        -86.505_320_329_416_77,
        24.014_098_240_830_91,
        -1.231_739_572_450_155,
        0.001_208_650_973_866_179,
        -0.000_005_395_239_384_953,
    ];
    let mut y = x;
    let tmp = x + 5.5;
    let tmp = tmp - (x + 0.5) * tmp.ln();
    let mut series = 1.000_000_000_190_015;
    for coefficient in COEFFICIENTS {
        y += 1.0;
        series += coefficient / y;
    }
    -tmp + (2.506_628_274_631_000_5 * series / x).ln()
}

#[cfg(test)]
mod tests {
    use super::{Bin, Counter, LEAST_BINS, joined, median, ratios, segments, two_sided};
    use crate::Region;
    use crate::alignment::{Alignment, Op, Tags};

    fn bins(values: &[f64]) -> Vec<Bin> {
        values
            .iter()
            .enumerate()
            .map(|(index, ratio)| {
                let start = index as u64 * 1_000;
                Bin {
                    span: Region::between(start, start + 1_000),
                    first: 1.0,
                    second: 1.0,
                    ratio: *ratio,
                }
            })
            .collect()
    }

    fn read(start: u64, cigar: Vec<(Op, u32)>) -> Alignment {
        Alignment {
            name: String::new(),
            start,
            flags: 0,
            mapq: 60,
            cigar,
            bases: Vec::new(),
            qualities: Vec::new(),
            mate: None,
            tags: Tags::default(),
        }
    }

    /// A small noise that repeats, so that the tests do not need random numbers.
    fn noise(index: usize) -> f64 {
        [
            0.11, -0.07, 0.03, -0.12, 0.08, -0.02, 0.05, -0.09, 0.01, 0.04,
        ][index % 10]
    }

    #[test]
    fn t_tests_give_the_p_of_student() {
        for (t, freedom, p) in [
            (2.0, 8.0, 0.080_516_237_957_260),
            (2.0, 1_000_000.0, 0.045_500_533_826_211),
            (3.0, 10.0, 0.013_343_655_022_568),
            (4.0, 3.0, 0.028_008_456_010_146),
            (5.0, 20.0, 0.000_068_730_285_795),
        ] {
            let found = two_sided(t, freedom);
            assert!((found / p - 1.0).abs() < 1e-7, "{t} {freedom} {found}");
        }
        assert!((two_sided(1.99, 5.0) - 1.0).abs() < 1e-9);
        assert!(two_sided(f64::INFINITY, 5.0) < 1e-12);
    }

    #[test]
    fn depths_go_over_the_median_of_their_file() {
        assert_eq!(median([4.0, 1.0, 9.0]), Some(4.0));
        assert_eq!(median([3.0, 1.0]), Some(2.0));
        assert_eq!(median([]), None);
        let spans = [
            Region::between(0, 10),
            Region::between(10, 20),
            Region::between(20, 30),
        ];
        let found = ratios(
            &spans,
            (&[40.0, 20.0, 0.0], &[10.0, 10.0, 5.0]),
            (20.0, 10.0),
        );
        assert_eq!(found.len(), 2);
        let missing = ratios(&spans, (&[1.0; 3], &[1.0, 0.0, 1.0]), (1.0, 1.0));
        assert_eq!(missing.len(), 2);
        assert!((found[0].ratio - 1.0).abs() < 1e-12);
        assert!(found[1].ratio.abs() < 1e-12);
        assert!((found[0].first - 2.0).abs() < 1e-12);
        assert_eq!(ratios(&spans, (&[1.0; 3], &[1.0; 3]), (0.0, 1.0)), []);
    }

    /// Depths over their usual depth, as `ratios` takes them, for bins of 1 kb.
    fn joined_bins(first: &[f64], second: &[f64]) -> Vec<Bin> {
        let spans: Vec<Region> = bins(first).iter().map(|bin| bin.span).collect();
        joined(&spans, (first, second), (1.0, 1.0))
    }

    /// The index of a file of long reads gives most reads to some of the windows. The bins join
    /// until the bins next to each other are almost the same. Also the windows without reads
    /// count in the joined bins.
    #[test]
    fn bins_with_much_noise_join() {
        let first: Vec<f64> = (0..64)
            .map(|index| [0.125, 1.0, 0.5, 2.375][index % 4])
            .collect();
        let second: Vec<f64> = (0..64)
            .map(|index| [1.5, 0.0, 0.375, 0.125][index % 4])
            .collect();
        let found = joined_bins(&first, &second);
        assert_eq!(found.len(), 16);
        assert_eq!(found[1].span, Region::between(4_000, 8_000));
        for bin in found {
            assert_eq!((bin.first, bin.second, bin.ratio), (1.0, 0.5, 1.0));
        }
    }

    /// Short reads have little noise, so each bin stays. A step between two ratios is not noise.
    #[test]
    fn bins_with_little_noise_stay() {
        let first: Vec<f64> = (0..101)
            .map(|index| (noise(index) + if index < 40 { 0.0 } else { 1.0 }).exp2())
            .collect();
        let found = joined_bins(&first, &[1.0; 101]);
        assert_eq!(found.len(), 101);
        assert_eq!(joined_bins(&[2.0; 9], &[1.0; 9]).len(), 9);
        assert_eq!(joined_bins(&[], &[]), []);
    }

    /// A few bins do not show their noise.
    #[test]
    fn a_few_bins_do_not_join() {
        let first = [1.0, 8.0, 2.0, 16.0, 1.0, 4.0, 1.0, 9.0, 1.0, 4.0];
        assert_eq!(joined_bins(&first[..9], &[1.0; 9]).len(), 9);
        assert_eq!(joined_bins(&first, &[1.0; 10]).len(), 5);
    }

    /// Bins that stay noisy at all sizes join up to 64 windows. The last bin can have fewer.
    #[test]
    fn joined_bins_have_a_largest_size() {
        let first: Vec<f64> = (0_i32..1_300)
            .map(|index| 1.5_f64.powi(index.count_ones().cast_signed()))
            .collect();
        let found = joined_bins(&first, &[1.0; 1_300]);
        assert_eq!(found.len(), 21);
        assert_eq!(found[20].span, Region::between(1_280_000, 1_300_000));
    }

    /// A read counts as one record. Its bases are in all the bins that it covers, not only in the
    /// bin where it starts.
    #[test]
    fn counters_give_the_bases_of_each_bin() {
        let mut counter = Counter::new(Region::between(100, 125), 10);
        // Bases 90 to 110, then a gap of 5 bases and bases 115 to 135.
        counter.add(&read(
            90,
            vec![(Op::Match, 20), (Op::Deletion, 5), (Op::Match, 20)],
        ));
        counter.add(&read(0, vec![(Op::Match, 50)]));
        counter.add(&read(200, vec![(Op::Match, 50)]));
        counter.add(&read(110, vec![(Op::SoftClip, 50)]));
        let (spans, depths) = counter.finish();
        let lengths: Vec<u64> = spans.iter().map(|span| span.len()).collect();
        assert_eq!(lengths, [10, 10, 5]);
        assert_eq!(spans[2], Region::between(120, 125));
        // The read has 20 of its 40 bases in the region, so it is half a record there.
        let each = |bases: f64, length: f64| bases * (0.5 / 20.0) / length * 1e6;
        assert_eq!(depths, [each(10.0, 10.0), each(5.0, 10.0), each(5.0, 5.0)]);
    }

    /// The depth is in reads per Mb, as an index gives it, for reads of all lengths.
    #[test]
    fn counters_give_the_number_of_reads() {
        for length in [50, 400, 5_000] {
            let mut counter = Counter::new(Region::between(10_000, 20_000), 500);
            for start in (0..30_000).step_by(100) {
                counter.add(&read(start, vec![(Op::Match, length)]));
            }
            let (spans, depths) = counter.finish();
            assert_eq!((spans.len(), depths.len()), (20, 20));
            for depth in depths {
                assert!((depth - 10_000.0).abs() < 1e-6, "{length} {depth}");
            }
        }
        let empty = Counter::new(Region::between(0, 10), 5);
        assert_eq!(empty.finish().1, [0.0, 0.0]);
    }

    /// A gain of one copy of three in the middle bins of a run gives log2(3/2).
    #[test]
    fn segments_find_the_steps_of_the_ratio_and_not_the_noise() {
        let gain = (1.5_f64).log2();
        let values: Vec<f64> = (0..90)
            .map(|index| noise(index) + if (30..60).contains(&index) { gain } else { 0.0 })
            .collect();
        let found = segments(&bins(&values));
        assert_eq!(found.len(), 3, "{found:?}");
        let (first, second) = (found[1].span.start(), found[1].span.end());
        assert!(first.abs_diff(30_000) <= 1_000, "{found:?}");
        assert!(second.abs_diff(60_000) <= 1_000, "{found:?}");
        assert_eq!(found.iter().map(|segment| segment.bins).sum::<usize>(), 90);
        assert!((found[1].mean - gain).abs() < 0.03, "{}", found[1].mean);
        let flat: Vec<f64> = (0..500).map(noise).collect();
        assert_eq!(segments(&bins(&flat)).len(), 1);
        let short: Vec<f64> = (0..2 * LEAST_BINS - 1)
            .map(|index| if index < LEAST_BINS { 0.0 } else { 1.0 })
            .collect();
        assert_eq!(segments(&bins(&short)).len(), 1);
        assert_eq!(segments(&[]), []);
    }

    /// A gain of 8 bins in a run of 2,000 is a segment. A cut at one of its ends alone would not
    /// show it, because the parts on the two sides of the cut are almost the same.
    #[test]
    fn segments_find_a_short_part_in_the_middle_of_a_long_run() {
        let values: Vec<f64> = (0..2_000)
            .map(|index| noise(index) + f64::from((700..708).contains(&index)))
            .collect();
        let found = segments(&bins(&values));
        let sizes: Vec<usize> = found.iter().map(|part| part.bins).collect();
        assert_eq!(sizes, [700, 8, 1_292]);
        assert_eq!(found[1].span, Region::between(700_000, 708_000));
    }

    /// The parts of a run are `LEAST_BINS` bins or longer, at the two ends and in the middle.
    #[test]
    fn segments_have_five_bins_or_more() {
        let sizes = |starts: &[usize]| -> Vec<usize> {
            let mut values: Vec<f64> = (0..100).map(noise).collect();
            for &start in starts {
                for value in &mut values[start..start + 5] {
                    *value += 3.0;
                }
            }
            let found = segments(&bins(&values));
            found.iter().map(|part| part.bins).collect()
        };
        assert_eq!(sizes(&[0]), [5, 95]);
        assert_eq!(sizes(&[95]), [95, 5]);
        assert_eq!(sizes(&[50]), [50, 5, 45]);
        assert_eq!(sizes(&[5]), [5, 5, 90]);
        assert_eq!(sizes(&[90]), [90, 5, 5]);
        assert_eq!(sizes(&[40, 50]), [40, 5, 5, 5, 45]);
    }

    /// Ten bins can be two segments and nine cannot. The step must be large enough for the noise of
    /// ten bins. With 8 degrees of freedom, a p under 0.001 needs a t over 5.04. The t here is
    /// 4.74 for the smaller step, and 5.53 for the larger one.
    #[test]
    fn segments_need_a_step_that_is_not_by_chance() {
        let halves = |step: f64| -> Vec<f64> {
            let low = [10.0, -10.0, 10.0, -10.0, 0.0];
            low.into_iter()
                .chain(low.map(|value| value + step))
                .collect()
        };
        assert_eq!(segments(&bins(&halves(30.0))).len(), 1);
        assert_eq!(segments(&bins(&halves(35.0))).len(), 2);
        assert_eq!(segments(&bins(&halves(35_000.0)[1..])).len(), 1);
    }

    /// The last bins of a run have another ratio, and more noise. They do not hide a step in the
    /// bins before them.
    #[test]
    fn segments_find_a_step_before_a_few_bins_with_more_noise() {
        let values: Vec<f64> = (0..400)
            .map(|index| match index {
                0..250 => noise(index),
                250..395 => 0.1 + noise(index),
                _ => 3.0 * noise(index) - 1.5,
            })
            .collect();
        let found = segments(&bins(&values));
        let sizes: Vec<usize> = found.iter().map(|part| part.bins).collect();
        assert_eq!(sizes, [250, 145, 5]);
    }

    /// Bins without noise have no spread. Bins of one ratio are one segment, and a step between
    /// two ratios divides them.
    #[test]
    fn segments_of_bins_without_noise_follow_their_ratios() {
        for ratio in [0.5, 0.1, 1.0 / 3.0] {
            assert_eq!(segments(&bins(&[ratio; 2_000])).len(), 1, "{ratio}");
        }
        let step = [[0.5; 10], [1.5; 10]].concat();
        let found = segments(&bins(&step));
        let facts: Vec<(usize, f64)> = found.iter().map(|part| (part.bins, part.mean)).collect();
        assert_eq!(facts, [(10, 0.5), (10, 1.5)]);
    }
}
