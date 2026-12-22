//! The quality of the reads of a region, as histograms of their insert sizes, lengths, mapping
//! qualities and base qualities.

use std::collections::{BTreeMap, HashSet};

use crate::Region;
use crate::alignment::{Alignment, DUPLICATE, REVERSE};

/// The most bars of a histogram.
const BARS: u64 = 40;
/// The quality of a base whose quality the file does not have.
const MISSING: u8 = 0xFF;

/// What a histogram counts.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Measure {
    /// The bases of a fragment, from one end of a read pair to the other.
    Insert,
    /// The bases of a read.
    Length,
    /// The mapping quality of a read.
    Mapq,
    /// The quality of a base.
    Base,
}

impl Measure {
    pub const ALL: [Self; 4] = [Self::Insert, Self::Length, Self::Mapq, Self::Base];
}

/// The number of values in each of some ranges of the same width.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Histogram {
    /// The first value of the first bar.
    pub start: u64,
    /// The number of values that a bar has room for.
    pub step: u64,
    /// The values in each bar. The last bar also has the values after it, which are at most one
    /// in 100.
    pub bars: Vec<u64>,
    pub median: u64,
    /// The largest value.
    pub most: u64,
    pub total: u64,
}

impl Histogram {
    /// The histogram of values with their counts. Nothing without a value.
    fn of(values: &BTreeMap<u64, u64>) -> Option<Self> {
        let total: u64 = values.values().sum();
        let (low, most) = (*values.keys().next()?, *values.keys().next_back()?);
        // The least value that a share of all values is not over.
        let at = |share: f64| {
            let wanted = (total as f64 * share).ceil() as u64;
            let mut seen = 0;
            values
                .iter()
                .find(|(_, count)| {
                    seen += **count;
                    seen >= wanted
                })
                .map_or(low, |(value, _)| *value)
        };
        let high = at(0.99);
        let step = step(high - low);
        let start = low / step * step;
        let last = (high - start) / step;
        let mut bars = vec![0; last as usize + 1];
        for (value, count) in values {
            bars[((value - start) / step).min(last) as usize] += count;
        }
        Some(Self {
            start,
            step,
            bars,
            median: at(0.5),
            most,
            total,
        })
    }

    /// The first and the last value of a bar. The last value is not over the largest one. The
    /// last bar can also have values after its last value.
    pub fn range(&self, bar: usize) -> (u64, u64) {
        let first = self.start + bar as u64 * self.step;
        (first, (first + self.step - 1).min(self.most))
    }

    /// Whether the last bar has values after its last value.
    pub fn has_more(&self) -> bool {
        self.start + self.bars.len() as u64 * self.step <= self.most
    }
}

/// The least width of a bar for values this far from each other, so that at most [`BARS`] bars
/// are necessary. The width is 1, 2 or 5 times a power of ten.
fn step(span: u64) -> u64 {
    let mut ten = 1;
    loop {
        for step in [ten, 2 * ten, 5 * ten] {
            // One more bar can be necessary, because the first bar starts at a round number.
            if span / step + 2 <= BARS {
                return step;
            }
        }
        ten *= 10;
    }
}

/// The quality of the reads of a region.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Quality {
    pub reads: usize,
    /// The reads on the forward strand.
    pub forward: usize,
    pub duplicates: usize,
    /// The reads with the mapping quality 0, which align to more than one place.
    pub unsure: usize,
    /// The histogram of each measure, in the order of [`Measure::ALL`]. A measure without values
    /// has none.
    histograms: [Option<Histogram>; 4],
}

impl Quality {
    /// The quality of the reads that overlap a region. A pair counts one time for the insert sizes.
    pub fn of<'a>(reads: impl IntoIterator<Item = &'a Alignment>, region: Region) -> Self {
        let mut found = Self::default();
        let mut values: [BTreeMap<u64, u64>; 4] = Default::default();
        let mut pairs = HashSet::new();
        for read in reads {
            if !read.span().overlaps(region) {
                continue;
            }
            found.reads += 1;
            found.forward += usize::from(read.flags & REVERSE == 0);
            found.duplicates += usize::from(read.flags & DUPLICATE != 0);
            found.unsure += usize::from(read.mapq == 0);
            let [inserts, lengths, mapqs, bases] = &mut values;
            let insert = read.mate.map_or(0, |mate| mate.insert.unsigned_abs());
            if insert > 0 && pairs.insert(read.name.as_str()) {
                *inserts.entry(insert).or_default() += 1;
            }
            if !read.bases.is_empty() {
                *lengths.entry(read.bases.len() as u64).or_default() += 1;
            }
            *mapqs.entry(u64::from(read.mapq)).or_default() += 1;
            for quality in read.qualities.iter().filter(|quality| **quality != MISSING) {
                *bases.entry(u64::from(*quality)).or_default() += 1;
            }
        }
        found.histograms = values.map(|values| Histogram::of(&values));
        found
    }

    pub fn histogram(&self, measure: Measure) -> Option<&Histogram> {
        self.histograms[measure as usize].as_ref()
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use super::{Histogram, Measure, Quality, step};
    use crate::Region;
    use crate::alignment::{Alignment, DUPLICATE, Mate, Op, REVERSE, Tags};

    fn histogram(values: &[(u64, u64)]) -> Option<Histogram> {
        Histogram::of(&values.iter().copied().collect::<BTreeMap<_, _>>())
    }

    #[test]
    fn bars_have_round_widths() {
        for (span, width) in [
            (0, 1),
            (38, 1),
            (39, 2),
            (77, 2),
            (78, 5),
            (194, 5),
            (195, 10),
            (389, 10),
            (390, 20),
            (100_000, 5_000),
        ] {
            assert_eq!(step(span), width, "{span}");
        }
    }

    #[test]
    fn histograms_count_values_from_a_round_start() {
        let found = histogram(&[(203, 4), (209, 1), (215, 2), (395, 3)]).unwrap();
        assert_eq!((found.start, found.step, found.bars.len()), (200, 5, 40));
        assert_eq!((found.bars[0], found.bars[1], found.bars[3]), (4, 1, 2));
        assert_eq!(found.bars[39], 3);
        assert_eq!((found.total, found.median), (10, 209));
        assert_eq!(found.range(0), (200, 204));
        assert_eq!((found.range(39), found.most), ((395, 395), 395));
        assert!(!found.has_more());
        assert_eq!(histogram(&[]), None);
        let one = histogram(&[(60, 7)]).unwrap();
        assert_eq!((one.start, one.step, one.median), (60, 1, 60));
        assert_eq!(one.bars, [7]);
    }

    /// Large values that are at most one in 100 do not make the other bars thin. They count in
    /// the last bar.
    #[test]
    fn the_last_bar_has_the_largest_values() {
        let found = histogram(&[(100, 500), (110, 494), (90_000, 6)]).unwrap();
        assert_eq!((found.start, found.step), (100, 1));
        assert_eq!(found.bars.len(), 11);
        assert_eq!(found.bars[10], 500);
        assert_eq!((found.range(10), found.most), ((110, 110), 90_000));
        assert!(found.has_more());
        assert_eq!(found.bars.iter().sum::<u64>(), found.total);
        let far = histogram(&[(1_000, 500), (1_010, 494), (2_000, 6)]).unwrap();
        assert_eq!((far.start, far.bars.len()), (1_000, 11));
        assert!(far.has_more());
    }

    fn read(name: &str, start: u64, flags: u16, mapq: u8, insert: Option<i64>) -> Alignment {
        Alignment {
            name: name.to_owned(),
            start,
            flags,
            mapq,
            cigar: vec![(Op::Match, 10)],
            bases: vec![b'A'; 10],
            qualities: vec![30, 30, 20, 0xFF, 30, 30, 30, 30, 30, 30],
            mate: insert.map(|insert| Mate {
                contig: 0,
                start: 0,
                insert,
            }),
            tags: Tags::default(),
        }
    }

    #[test]
    fn reads_of_a_region_give_their_quality() {
        let reads = [
            read("a", 100, 0, 60, Some(300)),
            read("a", 390, REVERSE, 60, Some(-300)),
            read("b", 120, REVERSE | DUPLICATE, 0, Some(-250)),
            read("c", 130, 0, 7, None),
            read("d", 5_000, 0, 60, Some(400)),
        ];
        let found = Quality::of(&reads, Region::between(105, 400));
        assert_eq!((found.reads, found.forward), (4, 2));
        assert_eq!((found.duplicates, found.unsure), (1, 1));
        let inserts = found.histogram(Measure::Insert).unwrap();
        assert_eq!((inserts.total, inserts.median), (2, 250));
        let lengths = found.histogram(Measure::Length).unwrap();
        assert_eq!((lengths.total, lengths.median), (4, 10));
        let mapqs = found.histogram(Measure::Mapq).unwrap();
        assert_eq!((mapqs.total, mapqs.median), (4, 7));
        let bases = found.histogram(Measure::Base).unwrap();
        assert_eq!((bases.total, bases.median, bases.start), (36, 30, 20));
        assert_eq!((bases.bars[0], bases.bars[10]), (4, 32));
        let none = Quality::of(&reads, Region::between(1_000, 2_000));
        assert_eq!(none, Quality::default());
        assert!(
            Measure::ALL
                .iter()
                .all(|measure| none.histogram(*measure).is_none())
        );
    }

    /// A read without its sequence and its qualities counts for its mapping quality.
    #[test]
    fn reads_without_bases_have_no_length() {
        let bare = Alignment {
            bases: Vec::new(),
            qualities: Vec::new(),
            ..read("a", 0, 0, 60, None)
        };
        let found = Quality::of([&bare], Region::between(0, 10));
        assert_eq!(found.histogram(Measure::Length), None);
        assert_eq!(found.histogram(Measure::Base), None);
        assert_eq!(found.histogram(Measure::Mapq).unwrap().total, 1);
        assert_eq!((found.forward, found.duplicates, found.unsure), (1, 0, 0));
    }
}
