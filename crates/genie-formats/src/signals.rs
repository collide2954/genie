//! The signal of a region, such as the values of a bigWig file. It goes in a small file that genie
//! writes with a cut of a signal file for the web viewer. A cut has each value of its region when
//! there are at most 100,000. Else it has at most 50,000 summaries of longer spans. So a page with
//! the cut stays small.
//!
//! The file is gzip data. It starts with `GNS` and the byte 1. Then it has these whole numbers,
//! each as unsigned LEB128.
//!
//! - The bytes of the name of the contig, and then the name.
//! - The number of values or summaries.
//! - 0 for values, or 1 for summaries.
//! - The bases from the end of each to the start of the next, as zigzag numbers. The first counts
//!   from the start of the contig.
//! - The length of each.
//! - For summaries, the bases of each that have a value.
//!
//! The rest is 32-bit floating point numbers, with the lowest byte first. Values have one for each.
//! Summaries have the lowest value of each, then the highest of each, then the mean of each.

use genie_core::Region;
use genie_core::signal::Summary;

use crate::leb128::{push, take};
use crate::{Error, Reason, gzip};

/// The most values and the most summaries of a cut. They take less than 1 MB of a page, also with
/// numbers that do not compress. A summary has three numbers.
pub const MOST: (usize, usize) = (100_000, 50_000);

const MAGIC: &[u8; 4] = b"GNS\x01";
/// The most bytes of a signal that genie reads.
const LIMIT: usize = 64 << 20;
/// The bytes of a floating point number.
const NUMBER: usize = 4;

/// The signal of a region of a contig.
#[derive(Debug, Clone, PartialEq)]
pub struct Signals {
    pub contig: String,
    pub summaries: Vec<Summary>,
}

/// True for a summary that is one value at all bases of its span.
fn is_value(summary: &Summary) -> bool {
    *summary == Summary::single(summary.span, summary.min)
}

fn mean(summary: &Summary) -> f32 {
    if summary.count == 0 {
        return 0.0;
    }
    (summary.sum / f64::from(summary.count)) as f32
}

/// The file of the signal of a region of a contig.
pub fn write(contig: &str, summaries: &[Summary]) -> Vec<u8> {
    let mut plain = MAGIC.to_vec();
    push(&mut plain, contig.len() as u64);
    plain.extend(contig.as_bytes());
    push(&mut plain, summaries.len() as u64);
    let values = summaries.iter().all(is_value);
    push(&mut plain, u64::from(!values));
    let mut end = 0_u64;
    for summary in summaries {
        let gap = summary.span.start().wrapping_sub(end).cast_signed();
        push(&mut plain, ((gap << 1) ^ (gap >> 63)).cast_unsigned());
        end = summary.span.end();
    }
    for summary in summaries {
        push(&mut plain, summary.span.len());
    }
    let columns: &[fn(&Summary) -> f32] = if values {
        &[|summary| summary.min]
    } else {
        for summary in summaries {
            push(&mut plain, u64::from(summary.count));
        }
        &[|summary| summary.min, |summary| summary.max, mean]
    };
    for number in columns {
        let bytes = summaries
            .iter()
            .map(|summary| number(summary).to_le_bytes());
        plain.extend(bytes.flatten());
    }
    gzip::compress(&plain)
}

/// The signal of a file that `write` wrote.
pub fn read(bytes: &[u8]) -> Result<Signals, Error> {
    let plain = gzip::inflate_within(bytes, LIMIT)?;
    signals(&plain).ok_or(Error::Invalid(Reason::BadSignals))
}

fn signals(plain: &[u8]) -> Option<Signals> {
    let mut rest = plain.strip_prefix(MAGIC)?;
    let length = usize::try_from(take(&mut rest)?).ok()?;
    let (name, after) = rest.split_at_checked(length)?;
    rest = after;
    let contig = str::from_utf8(name).ok()?.to_owned();
    let count = usize::try_from(take(&mut rest)?).ok()?;
    let values = match take(&mut rest)? {
        0 => true,
        1 => false,
        _ => return None,
    };
    // The first number that is missing ends a list, so a damaged count takes no memory.
    let mut whole = || -> Option<Vec<u64>> { (0..count).map(|_| take(&mut rest)).collect() };
    let (gaps, lengths) = (whole()?, whole()?);
    let counts = if values { Vec::new() } else { whole()? };
    let mut end = 0_u64;
    let mut spans = Vec::with_capacity(count);
    for (gap, length) in gaps.into_iter().zip(lengths) {
        let gap = (gap >> 1).cast_signed() ^ -(gap & 1).cast_signed();
        let start = end.checked_add_signed(gap)?;
        end = start.checked_add(length)?;
        spans.push(Region::new(start, end)?);
    }
    let numbers: Vec<f32> = match rest.as_chunks::<NUMBER>() {
        (numbers, []) => numbers
            .iter()
            .map(|bytes| f32::from_le_bytes(*bytes))
            .collect(),
        _ => return None,
    };
    if numbers.len() != if values { count } else { 3 * count } {
        return None;
    }
    let summaries = if values {
        let values = spans.into_iter().zip(numbers);
        values
            .map(|(span, value)| Summary::single(span, value))
            .collect()
    } else {
        let whole = spans.into_iter().zip(counts).enumerate();
        whole
            .map(|(at, (span, bases))| {
                let bases = u32::try_from(bases).ok()?;
                Some(Summary {
                    span,
                    count: bases,
                    min: numbers[at],
                    max: numbers[count + at],
                    sum: f64::from(numbers[2 * count + at]) * f64::from(bases),
                })
            })
            .collect::<Option<_>>()?
    };
    Some(Signals { contig, summaries })
}

/// Collects the signal of a region for a cut, in the order of its places. It keeps each value while
/// there are few enough of them. Then it joins neighbors to summaries, which get longer until there
/// are few enough of those.
#[derive(Debug)]
pub struct Fit {
    /// The most values and the most summaries.
    most: (usize, usize),
    /// The most bases of a summary that joins neighbors, or 0 while none are joined.
    step: u64,
    /// True after a summary that is not one value, which takes the room of three.
    mixed: bool,
    kept: Vec<Summary>,
}

impl Fit {
    /// A collector for at most so many values or so many summaries. A cut has at most `MOST`.
    pub fn new(most: (usize, usize)) -> Self {
        Self {
            most,
            step: 0,
            mixed: false,
            kept: Vec::new(),
        }
    }

    pub fn push(&mut self, summary: Summary) {
        self.mixed |= !is_value(&summary);
        join(&mut self.kept, summary, self.step);
        while self.kept.len() > self.most().max(1) {
            self.step = self.step.saturating_mul(2).max(2);
            for summary in std::mem::take(&mut self.kept) {
                join(&mut self.kept, summary, self.step);
            }
        }
    }

    fn most(&self) -> usize {
        if self.step == 0 && !self.mixed {
            self.most.0
        } else {
            self.most.1
        }
    }

    pub fn finish(self) -> Vec<Summary> {
        self.kept
    }
}

impl Extend<Summary> for Fit {
    fn extend<T: IntoIterator<Item = Summary>>(&mut self, summaries: T) {
        for summary in summaries {
            self.push(summary);
        }
    }
}

/// Adds a summary to a list. It joins the last summary of the list when both together cover at
/// most `step` bases. So a long span with one value stays as it is.
fn join(kept: &mut Vec<Summary>, summary: Summary, step: u64) {
    if let Some(last) = kept.last_mut() {
        let hull = last.span.hull(summary.span);
        if hull.len() <= step {
            last.span = hull;
            last.count = last.count.saturating_add(summary.count);
            last.min = last.min.min(summary.min);
            last.max = last.max.max(summary.max);
            last.sum += summary.sum;
            return;
        }
    }
    kept.push(summary);
}

#[cfg(test)]
mod tests {
    use genie_core::Region;
    use genie_core::signal::{Summary, bins};

    use super::{Fit, MOST, Signals, read, write};
    use crate::gzip;

    const VALUES: usize = MOST.0;
    const SUMMARIES: usize = MOST.1;

    fn value(start: u64, end: u64, value: f32) -> Summary {
        Summary::single(Region::between(start, end), value)
    }

    /// Numbers that look random and are the same in each run.
    struct Random(u32);

    impl Random {
        fn below(&mut self, most: u32) -> u32 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 17;
            self.0 ^= self.0 << 5;
            self.0 % most
        }

        /// A number whose bytes do not compress.
        fn number(&mut self) -> f32 {
            f32::from_bits(0x4000_0000 | (self.below(u32::MAX) & 0x80FF_FFFF))
        }
    }

    fn back(contig: &str, summaries: &[Summary]) -> Vec<Summary> {
        let bytes = write(contig, summaries);
        assert!(bytes.starts_with(&[0x1F, 0x8B]));
        let Signals {
            contig: name,
            summaries,
        } = read(&bytes).unwrap();
        assert_eq!(name, contig);
        summaries
    }

    /// The records of a bedGraph file can overlap, and a value can have no bases.
    #[test]
    fn signals_give_back_their_values() {
        let values = [
            value(43_044_295, 43_044_296, 0.1),
            value(43_044_296, 43_044_400, -3.25),
            value(43_044_390, 43_044_395, 1e30),
            value(43_044_500, 43_044_500, 0.0),
            value(248_956_000, 248_956_422, 7.0),
        ];
        assert_eq!(back("chr17", &values), values);
        assert_eq!(back("", &[]), []);
    }

    #[test]
    fn signals_give_back_their_summaries() {
        let summary = |start, end, count, (min, max, mean): (f32, f32, f32)| Summary {
            span: Region::between(start, end),
            count,
            min,
            max,
            sum: f64::from(mean) * f64::from(count),
        };
        let summaries = [
            summary(1_000, 2_024, 1_000, (-1.5, 4.0, 0.3)),
            summary(2_024, 3_048, 0, (0.0, 0.0, 0.0)),
            // The joined records of a bedGraph file can overlap, with more values than bases.
            summary(5_000, 5_100, 170, (2.0, 2.0, 2.0)),
        ];
        assert_eq!(back("chr1", &summaries), summaries);
        // One summary makes them all summaries.
        let mixed = [value(0, 10, 2.0), summaries[0]];
        assert_eq!(back("chr1", &mixed), mixed);
    }

    /// A page has the file as base64 text, which takes a third more bytes. These numbers do not
    /// compress, and one span of ten has a gap before it.
    #[test]
    fn full_cuts_take_less_than_a_megabyte_of_a_page() {
        let mut random = Random(7);
        let mut start = 0;
        let mut next = |random: &mut Random| {
            if random.below(10) == 0 {
                start += u64::from(random.below(200));
            }
            let span = Region::between(start, start + 1 + u64::from(random.below(5_000)));
            start = span.end();
            span
        };
        let values: Vec<Summary> = (0..VALUES)
            .map(|_| Summary::single(next(&mut random), random.number()))
            .collect();
        let summaries: Vec<Summary> = (0..SUMMARIES)
            .map(|_| {
                let span = next(&mut random);
                Summary {
                    span,
                    count: 1 + random.below(span.len() as u32),
                    min: random.number(),
                    max: random.number(),
                    sum: f64::from(random.number()) * 1_000.0,
                }
            })
            .collect();
        let sizes = [values, summaries].map(|cut| write("chr1", &cut).len().div_ceil(3) * 4);
        assert!(sizes.iter().all(|size| *size < 1_000_000), "{sizes:?}");
        assert!(sizes.iter().all(|size| *size > 700_000), "{sizes:?}");
    }

    #[test]
    fn damaged_signals_are_errors() {
        let words = "The values of the signal are not valid.";
        let damaged = |plain: &[u8]| match read(&gzip::compress(plain)) {
            Ok(signals) => format!("{signals:?}"),
            Err(error) => error.to_string(),
        };
        let mean = Summary {
            count: 3,
            ..value(5, 10, 1.0)
        };
        for summaries in [[value(5, 10, 1.0), value(12, 13, 2.0)], [mean; 2]] {
            let good = gzip::inflate(&write("chr1", &summaries)).unwrap();
            for end in 0..good.len() {
                assert_eq!(damaged(&good[..end]), words, "{end}");
            }
            assert_eq!(damaged(&[good.as_slice(), &[0]].concat()), words);
        }
        let faults: [&[u8]; 6] = [
            // The next version, and a name that is not UTF-8.
            b"GNS\x02\x01A\x00\x00",
            b"GNS\x01\x01\xFF\x00\x00",
            // A kind that is not values or summaries.
            b"GNS\x01\x01A\x00\x02",
            // More values than the bytes can hold.
            b"GNS\x01\x01A\xFF\xFF\xFF\xFF\x0F\x00\x00\x01\x00\x00\x00\x00",
            // A value before the start of the contig, and one after the last place.
            b"GNS\x01\x01A\x01\x00\x01\x01\x00\x00\x00\x00",
            b"GNS\x01\x01A\x01\x00\x02\xFF\xFF\xFF\xFF\xFF\xFF\xFF\xFF\xFF\x01\x00\x00\x00\x00",
        ];
        for plain in faults {
            assert_eq!(damaged(plain), words, "{plain:?}");
        }
        assert!(read(b"GNS\x01").is_err());
    }

    /// Up to 100,000 values stay as they are. More values become summaries of the same signal.
    #[test]
    fn long_signals_become_summaries_of_joined_neighbors() {
        let mut random = Random(11);
        let mut values = Vec::new();
        for start in (0..=VALUES as u64).map(|index| index * 10) {
            values.push(value(start, start + 6, random.below(100) as f32));
        }
        let fitted = |values: &[Summary]| {
            let mut fit = Fit::new(MOST);
            fit.extend(values.iter().copied());
            fit.finish()
        };
        assert_eq!(fitted(&values[1..]), values[1..]);
        let summaries = fitted(&values);
        assert!(summaries.len() <= SUMMARIES, "{}", summaries.len());
        assert!(summaries.len() > SUMMARIES / 4, "{}", summaries.len());
        let region = Region::between(0, 1_000_000);
        let (all, fewer) = (bins(&values, region, 100), bins(&summaries, region, 100));
        for (all, fewer) in all.iter().zip(&fewer) {
            let (all, fewer) = (all.unwrap(), fewer.unwrap());
            assert!((all.mean() - fewer.mean()).abs() < 0.5);
            assert!((all.count - fewer.count).abs() < 20.0);
        }
    }

    /// The limit for summaries counts from the first summary that is not one value.
    #[test]
    fn a_summary_before_values_sets_the_limit_for_summaries() {
        let mut fit = Fit::new((4, 2));
        fit.push(Summary {
            count: 3,
            ..value(0, 10, 1.0)
        });
        fit.extend([value(10, 20, 1.0), value(1_000, 1_010, 1.0)]);
        assert_eq!(fit.finish().len(), 2);
    }

    /// One summary has no neighbor to join, so it stays with a limit of 0.
    #[test]
    fn one_summary_stays_with_any_limit() {
        let mut fit = Fit::new((0, 0));
        for start in [0, 10, u64::MAX - 1] {
            fit.push(value(start, start + 1, 1.0));
        }
        let summaries = fit.finish();
        assert_eq!(summaries.len(), 1);
        assert_eq!(summaries[0].span, Region::between(0, u64::MAX));
        assert_eq!(summaries[0].count, 3);
    }

    /// A long span with one value does not join its neighbors, so the signal keeps its shape.
    #[test]
    fn long_spans_stay_as_they_are_in_summaries() {
        let mut fit = Fit::new(MOST);
        let long = value(0, 5_000_000, 3.0);
        fit.push(long);
        for start in (0..VALUES as u64).map(|index| 5_000_000 + index * 2) {
            fit.push(value(start, start + 2, 50.0));
        }
        let summaries = fit.finish();
        assert_eq!(summaries[0], long);
        assert!((2..=SUMMARIES).contains(&summaries.len()));
        let last = summaries.last().unwrap();
        assert_eq!((last.min, last.max), (50.0, 50.0));
        assert_eq!(last.span.end(), 5_000_000 + 2 * VALUES as u64);
        assert_eq!(u64::from(last.count), last.span.len());
    }
}
