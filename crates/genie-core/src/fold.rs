//! An axis with short introns, for a view of the exons of a gene. The exons keep their bases. Each
//! part between them gets a small number of places, and each of these places stands for the same
//! number of bases.

use crate::pileup::{Coverage, Junction};
use crate::{Feature, Region};

/// The share of the exons that all introns together can take, as a divisor.
const SHARE: u64 = 4;
/// The least places of an intron that has them.
const LEAST: u64 = 10;

/// A part of the axis, which is an exon or the bases between two exons.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Part {
    bases: Region,
    /// The first place of the part on the axis, and the number of its places.
    start: u64,
    length: u64,
}

/// The axis of a region.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Fold {
    parts: Vec<Part>,
}

/// Regions without overlaps, in their order.
fn joined(mut regions: Vec<Region>) -> Vec<Region> {
    regions.sort_unstable_by_key(|region| (region.start(), region.end()));
    let mut found: Vec<Region> = Vec::new();
    for region in regions {
        match found.last_mut() {
            Some(last) if region.start() <= last.end() => *last = last.hull(region),
            _ => found.push(region),
        }
    }
    found
}

impl Fold {
    /// The axis of a region with these exons. Nothing when the region has no exon.
    pub fn new(region: Region, exons: impl IntoIterator<Item = Region>) -> Option<Self> {
        let inside = exons
            .into_iter()
            .filter_map(|exon| exon.intersection(region))
            .filter(|exon| !exon.is_empty());
        let exons = joined(inside.collect());
        let kept: u64 = exons.iter().map(|exon| exon.len()).sum();
        let gaps = exons.len() as u64 + 1;
        if kept == 0 {
            return None;
        }
        let room = (kept / (SHARE * gaps)).max(LEAST);
        let mut fold = Self { parts: Vec::new() };
        let mut at = region.start();
        for exon in exons {
            fold.push(Region::between(at, exon.start()), room);
            fold.push(exon, exon.len());
            at = exon.end();
        }
        fold.push(Region::between(at, region.end()), room);
        Some(fold)
    }

    /// Adds a part of the region after the other parts, with at most `room` places.
    fn push(&mut self, bases: Region, room: u64) {
        if !bases.is_empty() {
            let start = self.length();
            let length = bases.len().min(room);
            self.parts.push(Part {
                bases,
                start,
                length,
            });
        }
    }

    /// The number of the places of the axis.
    pub fn length(&self) -> u64 {
        self.parts.last().map_or(0, |last| last.start + last.length)
    }

    /// The region of the axis.
    pub fn region(&self) -> Region {
        let first = self.parts.first().map_or(0, |part| part.bases.start());
        let last = self.parts.last().map_or(0, |part| part.bases.end());
        Region::between(first, last)
    }

    /// The place of a base on the axis. A base before or after the region is at an end of it.
    pub fn place(&self, base: u64) -> u64 {
        let index = self.parts.partition_point(|part| part.bases.end() <= base);
        let Some(part) = self.parts.get(index) else {
            return self.length();
        };
        let into = base.saturating_sub(part.bases.start());
        part.start + into * part.length / part.bases.len()
    }

    /// The first base of a place of the axis.
    pub fn base(&self, place: u64) -> u64 {
        let index = self
            .parts
            .partition_point(|part| part.start + part.length <= place);
        let Some(part) = self.parts.get(index) else {
            return self.region().end();
        };
        let into = place - part.start;
        part.bases.start() + (into * part.bases.len()).div_ceil(part.length)
    }

    /// The exon at a place of the axis, or the bases between two exons.
    pub fn part(&self, place: u64) -> Option<Region> {
        let mut parts = self.parts.iter();
        let part = parts.find(|part| place < part.start + part.length)?;
        Some(part.bases)
    }

    fn span(&self, region: Region) -> Region {
        Region::between(self.place(region.start()), self.place(region.end()))
    }

    /// The coverage on the axis. A place that stands for more than one base has their mean depth.
    pub fn coverage(&self, coverage: &Coverage) -> Coverage {
        let counts = (0..self.length())
            .map(|place| {
                let bases = self.base(place)..self.base(place + 1);
                let count = (bases.end - bases.start).max(1);
                let mut sums = [0_u64; 5];
                for base in bases {
                    let depths = coverage.counts(base).unwrap_or_default();
                    for (sum, depth) in sums.iter_mut().zip(depths) {
                        *sum += u64::from(depth);
                    }
                }
                sums.map(|sum| u32::try_from(sum / count).unwrap_or(u32::MAX))
            })
            .collect();
        let axis = Region::between(0, self.length());
        Coverage::with_counts(axis, counts).unwrap_or_else(|| Coverage::new(axis))
    }

    /// The junctions inside the region, at their places on the axis.
    pub fn junctions(&self, junctions: &[Junction]) -> Vec<Junction> {
        let region = self.region();
        junctions
            .iter()
            .filter(|junction| {
                junction.span.start() >= region.start() && junction.span.end() <= region.end()
            })
            .map(|junction| Junction {
                span: self.span(junction.span),
                ..*junction
            })
            .collect()
    }

    /// A transcript at its places on the axis.
    pub fn feature(&self, feature: &Feature) -> Feature {
        let blocks = feature.blocks().iter().map(|block| self.span(*block));
        Feature::new(feature.name(), self.span(feature.span()), feature.strand())
            .with_blocks(blocks.filter(|block| !block.is_empty()).collect())
            .with_coding(feature.coding().map(|coding| self.span(coding)))
            .with_frame(u64::from(feature.frame()))
            .with_color(feature.color())
    }
}

#[cfg(test)]
mod tests {
    use super::Fold;
    use crate::pileup::{Coverage, Junction};
    use crate::{Feature, Region, Strand};

    fn region(start: u64, end: u64) -> Region {
        Region::between(start, end)
    }

    /// Exons at 1,100-1,300 and 5,000-5,200, in the region 1,000-6,000. The 400 bases of the
    /// exons give each of the three other parts 400 / 12 = 33 places.
    fn fold() -> Fold {
        let exons = [
            region(5_000, 5_200),
            region(1_100, 1_250),
            region(1_200, 1_300),
        ];
        Fold::new(region(1_000, 6_000), exons).unwrap()
    }

    #[test]
    fn exons_keep_their_bases_and_introns_get_short() {
        let fold = fold();
        assert_eq!(fold.length(), 33 + 200 + 33 + 200 + 33);
        assert_eq!(fold.region(), region(1_000, 6_000));
        for (base, place) in [
            (0, 0),
            (1_000, 0),
            (1_050, 16),
            (1_100, 33),
            (1_299, 232),
            (1_300, 233),
            (4_999, 265),
            (5_000, 266),
            (5_200, 466),
            (6_000, 499),
            (9_000, 499),
        ] {
            assert_eq!(fold.place(base), place, "{base}");
        }
        assert_eq!(fold.part(33), Some(region(1_100, 1_300)));
        assert_eq!(fold.part(265), Some(region(1_300, 5_000)));
        assert_eq!(fold.part(499), None);
    }

    /// Each place leads to a base that leads back to the place.
    #[test]
    fn places_lead_to_their_first_base() {
        let fold = fold();
        for place in 0..fold.length() {
            let base = fold.base(place);
            assert_eq!(fold.place(base), place, "{place}");
            assert!(base == 1_000 || fold.place(base - 1) < place, "{place}");
        }
        assert_eq!(fold.base(499), 6_000);
        assert_eq!(fold.base(33), 1_100);
    }

    #[test]
    fn short_introns_keep_their_bases() {
        let exons = [region(100, 200), region(205, 300)];
        let fold = Fold::new(region(100, 300), exons).unwrap();
        assert_eq!(fold.length(), 200);
        assert_eq!(fold.place(204), 104);
        assert_eq!(Fold::new(region(0, 50), exons), None);
        assert_eq!(Fold::new(region(0, 50), []), None);
        // An exon at the edge of the region counts with the part in the region.
        let edge = Fold::new(region(150, 400), exons).unwrap();
        assert_eq!(edge.part(0), Some(region(150, 200)));
        assert_eq!(edge.length(), 50 + 5 + 95 + 12);
    }

    #[test]
    fn coverage_has_the_mean_depth_of_the_bases_of_a_place() {
        let fold = fold();
        let whole = region(1_000, 6_000);
        let counts = (0..5_000_u32)
            .map(|at| {
                let depth = match at {
                    100..300 => 7,
                    300..4_000 => 2,
                    _ => 0,
                };
                [depth, 0, 0, 1, 0]
            })
            .collect();
        let folded = fold.coverage(&Coverage::with_counts(whole, counts).unwrap());
        assert_eq!(folded.region(), region(0, 499));
        assert_eq!(folded.counts(33), Some([7, 0, 0, 1, 0]));
        assert_eq!(folded.counts(250), Some([2, 0, 0, 1, 0]));
        assert_eq!(folded.counts(300), Some([0, 0, 0, 1, 0]));
        // A part of the coverage that genie did not load has no depth.
        let short = fold.coverage(&Coverage::new(region(1_000, 1_200)));
        assert_eq!(short.counts(498), Some([0; 5]));
    }

    #[test]
    fn junctions_and_transcripts_move_to_the_axis() {
        let fold = fold();
        let junction = |start, end| Junction {
            span: region(start, end),
            count: 5,
            strand: Strand::Forward,
        };
        let found = fold.junctions(&[
            junction(900, 5_000),
            junction(1_300, 5_000),
            junction(5_100, 6_001),
        ]);
        assert_eq!(found, [junction(233, 266)]);
        let gene = Feature::new("GENE1", region(1_100, 5_200), Strand::Reverse)
            .with_blocks(vec![region(1_100, 1_300), region(5_000, 5_200)])
            .with_coding(Some(region(1_150, 5_100)));
        let moved = fold.feature(&gene);
        assert_eq!(moved.span(), region(33, 466));
        assert_eq!(moved.blocks(), [region(33, 233), region(266, 466)]);
        assert_eq!(moved.coding(), Some(region(83, 366)));
        assert_eq!((moved.name(), moved.strand()), ("GENE1", Strand::Reverse));
    }
}
