//! Linkage disequilibrium of the variants of a region. It is the r² of the allele counts of each
//! pair of variants over a set of samples. PLINK computes the same r² from genotypes without
//! phase.

use crate::variant::Call;

/// The byte of a pair without r².
const NONE: u8 = 255;
/// The byte of an r² of 1.
const SCALE: f32 = 250.0;

/// The calls of a variant as bits, one for each sample. They tell which samples have a call, which
/// have an alternate allele, and which have two. PLINK counts bits in the same way, and it takes
/// a small part of the time of a look at each call.
struct Bits {
    called: Vec<u64>,
    one: Vec<u64>,
    two: Vec<u64>,
}

impl Bits {
    fn new(calls: impl ExactSizeIterator<Item = Call>) -> Self {
        let empty = vec![0; calls.len().div_ceil(64)];
        let mut bits = Self {
            called: empty.clone(),
            one: empty.clone(),
            two: empty,
        };
        for (at, call) in calls.enumerate() {
            let (word, bit) = (at / 64, 1 << (at % 64));
            if !matches!(call, Call::Missing | Call::Half) {
                bits.called[word] |= bit;
            }
            if matches!(call, Call::Het | Call::Alternate) {
                bits.one[word] |= bit;
            }
            if call == Call::Alternate {
                bits.two[word] |= bit;
            }
        }
        bits
    }

    /// The sum of the allele counts of the samples with a call at another variant, and the sum of
    /// their squares. A count of 2 is one bit in each list, and its square is 1 + 3.
    fn sums(&self, other: &Self) -> (f64, f64) {
        let (one, two) = (
            both(&self.one, &other.called),
            both(&self.two, &other.called),
        );
        (one + two, one + 3.0 * two)
    }
}

/// The number of the samples that are in two lists of bits.
fn both(a: &[u64], b: &[u64]) -> f64 {
    let count: u32 = a.iter().zip(b).map(|(a, b)| (a & b).count_ones()).sum();
    f64::from(count)
}

/// The r² of each pair of a run of variants, as a triangle.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Matrix {
    count: usize,
    /// The r² of each pair (i, j) with i < j, in the order of i then j, as bytes of `SCALE`. A
    /// pair without r² has `NONE`.
    values: Vec<u8>,
}

/// The sums of the allele counts of the samples of one variant, of a second variant, and of
/// their products, over `n` samples. They are n, the sum and the sum of squares of each, and the
/// sum of the products.
fn squared(n: f64, (sum_a, squares_a): (f64, f64), (sum_b, squares_b): (f64, f64), dot: f64) -> u8 {
    let spread_a = n * squares_a - sum_a * sum_a;
    let spread_b = n * squares_b - sum_b * sum_b;
    if spread_a <= 0.0 || spread_b <= 0.0 {
        return NONE;
    }
    let covariance = n * dot - sum_a * sum_b;
    let r2 = (covariance * covariance / (spread_a * spread_b)).clamp(0.0, 1.0);
    (r2 as f32 * SCALE).round() as u8
}

impl Matrix {
    /// The r² of each pair of variants, from the calls of each variant. With `samples`, only
    /// those samples count, by their place in the calls.
    pub fn new(calls: &[&[Call]], samples: Option<&[usize]>) -> Self {
        let rows: Vec<Bits> = calls
            .iter()
            .map(|row| match samples {
                Some(samples) => {
                    let call = |&at: &usize| row.get(at).copied().unwrap_or(Call::Missing);
                    Bits::new(samples.iter().map(call))
                }
                None => Bits::new(row.iter().copied()),
            })
            .collect();
        let count = rows.len();
        let mut values = Vec::with_capacity(count * count.saturating_sub(1) / 2);
        for (at, a) in rows.iter().enumerate() {
            for b in &rows[at + 1..] {
                let dot = both(&a.one, &b.one)
                    + both(&a.one, &b.two)
                    + both(&a.two, &b.one)
                    + both(&a.two, &b.two);
                let samples = both(&a.called, &b.called);
                values.push(squared(samples, a.sums(b), b.sums(a), dot));
            }
        }
        Self { count, values }
    }

    /// The number of the variants.
    pub fn len(&self) -> usize {
        self.count
    }

    pub fn is_empty(&self) -> bool {
        self.count == 0
    }

    /// The r² of two variants. It is 1 for a variant with itself. It is nothing when one of the two
    /// has the same count in all the samples with calls at both.
    pub fn get(&self, a: usize, b: usize) -> Option<f32> {
        if a >= self.count || b >= self.count {
            return None;
        }
        if a == b {
            return Some(1.0);
        }
        let (low, high) = (a.min(b), a.max(b));
        let at = low * (2 * self.count - low - 1) / 2 + (high - low - 1);
        let value = *self.values.get(at)?;
        (value != NONE).then(|| f32::from(value) / SCALE)
    }
}

#[cfg(test)]
mod tests {
    use super::Matrix;
    use crate::variant::Call::{self, Alternate, Half, Het, Missing, Reference};

    /// The calls of 200 samples, without an order.
    fn row(mut state: u32) -> Vec<Call> {
        let calls = [Reference, Reference, Het, Alternate, Missing];
        let next = || {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            calls[(state >> 16) as usize % calls.len()]
        };
        std::iter::repeat_with(next).take(200).collect()
    }

    #[test]
    fn pairs_of_variants_have_the_r2_of_their_allele_counts() {
        let a = [Reference, Het, Alternate, Het];
        let same = [Reference, Het, Alternate, Het];
        let flipped = [Alternate, Het, Reference, Het];
        let flat = [Het, Het, Het, Het];
        let half = [Reference, Reference, Alternate, Alternate];
        let matrix = Matrix::new(&[&a, &same, &flipped, &flat, &half], None);
        assert_eq!(matrix.len(), 5);
        assert_eq!(matrix.get(0, 1), Some(1.0));
        assert_eq!(matrix.get(1, 0), Some(1.0));
        assert_eq!(matrix.get(0, 2), Some(1.0));
        assert_eq!(matrix.get(0, 3), None);
        assert_eq!(matrix.get(0, 4), Some(0.5));
        assert_eq!(matrix.get(2, 2), Some(1.0));
        assert_eq!((matrix.get(0, 5), matrix.get(5, 0)), (None, None));
        assert_eq!(Matrix::new(&[&a[..1], &a[..1]], None).get(0, 1), None);
        assert_eq!(Matrix::new(&[&a[..0], &a[..0]], None).get(0, 1), None);
        assert!(!matrix.is_empty() && Matrix::new(&[], None).is_empty());
        // The copies of a call with a missing allele are unknown, so its sample does not count.
        let part = [Reference, Het, Alternate, Half];
        let other = [Reference, Het, Alternate, Reference];
        assert_eq!(Matrix::new(&[&part, &other], None).get(0, 1), Some(1.0));
    }

    #[test]
    fn missing_calls_leave_out_the_sample_and_groups_pick_samples() {
        let a = [Reference, Het, Alternate, Missing, Het];
        let b = [Reference, Het, Alternate, Alternate, Reference];
        let matrix = Matrix::new(&[&a, &b], None);
        let r2 = matrix.get(0, 1).unwrap();
        assert!((r2 - 64.0 / 88.0).abs() < 0.005, "{r2}");
        let group = Matrix::new(&[&a, &b], Some(&[0, 1, 2]));
        assert_eq!(group.get(0, 1), Some(1.0));
        let short = Matrix::new(&[&a, &b[..3]], Some(&[0, 1, 2, 4]));
        assert_eq!(short.get(0, 1), Some(1.0));
    }

    /// Each pair of many variants has its own place.
    #[test]
    fn each_pair_has_the_r2_of_its_two_variants() {
        let rows: Vec<Vec<Call>> = (0..7_u8)
            .map(|at| {
                let same = 60 + usize::from(at) * 20;
                [&row(7)[..same], &row(8 + u32::from(at))[same..]].concat()
            })
            .collect();
        let rows: Vec<&[Call]> = rows.iter().map(Vec::as_slice).collect();
        let matrix = Matrix::new(&rows, None);
        let mut values = Vec::new();
        for a in 0..7 {
            for b in a + 1..7 {
                let alone = Matrix::new(&[rows[a], rows[b]], None).get(0, 1);
                assert_eq!(matrix.get(a, b), alone, "{a} {b}");
                assert_eq!(matrix.get(b, a), alone, "{a} {b}");
                values.push(alone.map(f32::to_bits));
            }
        }
        values.sort_unstable();
        values.dedup();
        assert!(values.len() > 10, "{values:?}");
    }

    /// The r² of 200 samples is the same as that of a look at the calls one after the other.
    #[test]
    fn many_samples_count_as_each_sample_alone() {
        let (a, mut b) = (row(7), row(8));
        b[..90].copy_from_slice(&a[..90]);
        let count = |call: &Call| match call {
            Reference => Some(0.0),
            Het => Some(1.0),
            Alternate => Some(2.0),
            Missing | Call::Half => None,
        };
        let pairs: Vec<(f64, f64)> = a
            .iter()
            .zip(&b)
            .filter_map(|(a, b)| Some((count(a)?, count(b)?)))
            .collect();
        let mean =
            |of: fn(&(f64, f64)) -> f64| pairs.iter().map(of).sum::<f64>() / pairs.len() as f64;
        let (x, y) = (mean(|pair| pair.0), mean(|pair| pair.1));
        let covariance = mean(|pair| pair.0 * pair.1) - x * y;
        let spread_x = mean(|pair| pair.0 * pair.0) - x * x;
        let spread_y = mean(|pair| pair.1 * pair.1) - y * y;
        let wanted = covariance * covariance / (spread_x * spread_y);
        let found = Matrix::new(&[&a, &b], None).get(0, 1).unwrap();
        assert!(wanted > 0.1 && wanted < 0.9, "{wanted}");
        assert!(
            (f64::from(found) - wanted).abs() < 0.003,
            "{found} {wanted}"
        );
    }
}
