//! The consensus of the reads of a track as a lane, or as a lane for each group of the reads. A
//! lane shows what differs from the reference, as a row of reads does.

use std::borrow::Cow;

use genie_core::alignment::Alignment;
use genie_core::consensus::{Consensus, Difference, LEAST_READS, Place};
use genie_core::pileup::Read;
use genie_core::{Region, Viewport};

use crate::alignments::{EVERY_ROW, Look, Sizes, insertion_hit, painted};
use crate::features::Mode;
use crate::scene::{Align, Primitive};

/// The height of a lane.
pub const HEIGHT: f32 = 16.0;
/// The name of the lane of all reads.
const NAME: &str = "Consensus";
/// The most pixels from a point to the change of the reference that it shows. It is for views with
/// less than a pixel for each base.
const REACH: f32 = 2.0;

/// The consensus of some reads, with what it changes in the reference.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Lane {
    /// The name of the group of the reads. The lane of all reads has none.
    pub group: Option<String>,
    pub consensus: Consensus,
    pub differences: Vec<Difference>,
    rows: Vec<Read>,
}

/// What a lane shows at a point.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Under {
    /// The bases of the reference. The span of an insertion is empty.
    pub span: Region,
    /// The votes of the reads, for a single base of the reference.
    pub place: Option<Place>,
    /// What the consensus changes there.
    pub difference: Option<Difference>,
}

impl Under {
    /// The bases that a card names. An insertion is between two bases, so its card has both.
    pub fn shown(&self) -> Region {
        if self.span.is_empty() {
            let place = self.span.start();
            Region::between(place.saturating_sub(1), place + 1)
        } else {
            self.span
        }
    }
}

/// A lane for each group of reads that has `LEAST_READS` reads or more. When there is no such
/// group, it is one lane with the consensus of all reads. A group has its name and its reads.
pub fn of_groups<'a>(
    groups: impl IntoIterator<Item = (String, Vec<&'a Alignment>)>,
    all: impl IntoIterator<Item = &'a Alignment>,
    region: Region,
    bases: (&[u8], u64),
) -> Vec<Lane> {
    let mut lanes: Vec<Lane> = groups
        .into_iter()
        .filter(|(_, reads)| reads.len() >= LEAST_READS as usize)
        .map(|(name, reads)| Lane::new(Some(name), reads, region, bases))
        .collect();
    if lanes.is_empty() {
        lanes.push(Lane::new(None, all, region, bases));
    }
    lanes
}

impl Lane {
    /// The consensus of reads in a region. The bases of the reference start at `offset`.
    pub fn new<'a>(
        group: Option<String>,
        reads: impl IntoIterator<Item = &'a Alignment>,
        region: Region,
        (reference, offset): (&[u8], u64),
    ) -> Self {
        let consensus = Consensus::new(reads, region);
        let differences = consensus.differences(reference, offset);
        let parts = consensus.alignments(NAME).into_iter();
        let rows = parts
            .map(|part| Read::new(part, reference, offset, false))
            .collect();
        Self {
            group,
            consensus,
            differences,
            rows,
        }
    }

    /// The name of the lane, as "Consensus · Haplotype 1".
    pub fn name(&self) -> String {
        match &self.group {
            Some(group) => format!("{NAME} · {group}"),
            None => NAME.to_owned(),
        }
    }

    /// The votes of the reads at a place of the reference that has reads.
    fn place(&self, position: u64) -> Option<Place> {
        let at = position.checked_sub(self.consensus.region.start())?;
        let place = *self.consensus.places.get(usize::try_from(at).ok()?)?;
        (place.reads() > 0).then_some(place)
    }

    fn changed(&self, difference: &Difference) -> Under {
        let span = difference.span;
        Under {
            span,
            place: (span.len() == 1)
                .then(|| self.place(span.start()))
                .flatten(),
            difference: Some(difference.clone()),
        }
    }

    fn under(&self, viewport: Viewport, x: f32) -> Option<Under> {
        let px = |bp: u64| viewport.to_px(bp as f64) as f32;
        if viewport.scale() > 1.0 {
            return self
                .differences
                .iter()
                .map(|difference| {
                    let (left, right) = (px(difference.span.start()), px(difference.span.end()));
                    (difference, (left - x).max(x - right).max(0.0))
                })
                .filter(|(_, distance)| *distance <= REACH)
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .map(|(difference, _)| self.changed(difference));
        }
        let rows = self.rows.iter();
        let insertions: Vec<(u64, u32)> = rows
            .flat_map(|row| row.parts.insertions.iter().copied())
            .collect();
        let inserted = insertion_hit(viewport, &insertions, x);
        let at = viewport.to_bp(f64::from(x)).floor().max(0.0) as u64;
        let difference = self.differences.iter().find(|difference| match inserted {
            Some((position, _)) => {
                difference.span.is_empty() && difference.span.start() == position
            }
            None => difference.span.contains(at),
        });
        if let Some(difference) = difference {
            return Some(self.changed(difference));
        }
        self.place(at).map(|place| Under {
            span: Region::between(at, at + 1),
            place: Some(place),
            difference: None,
        })
    }
}

/// The height of a number of lanes.
pub fn height(lanes: usize) -> f32 {
    lanes as f32 * (HEIGHT + 1.0)
}

/// The lanes, one under the other, with their names in letters of a size.
pub fn scene(viewport: Viewport, lanes: &[Lane], size: f32) -> Vec<Primitive> {
    let sizes = Sizes {
        row: HEIGHT,
        ..Sizes::default()
    };
    let mut found = Vec::new();
    for (index, lane) in lanes.iter().enumerate() {
        let top = height(index);
        let (rows, hues) = (vec![0; lane.rows.len()], vec![None; lane.rows.len()]);
        // A list of hues without a hue gives gray reads.
        let look = (Look::default(), hues.as_slice(), false);
        let mode = (Mode::Expanded, sizes);
        let marks = painted(viewport, &lane.rows, (&rows, &[]), mode, look, &EVERY_ROW);
        found.extend(marks.into_iter().map(|mark| mark.lowered(top)));
        found.push(Primitive::Label {
            x: 4.0,
            y: top + HEIGHT / 2.0,
            content: Cow::Owned(lane.name()),
            size,
            align: Align::Start,
        });
    }
    found
}

/// The lane under a point, and what it shows there.
pub fn hit(viewport: Viewport, lanes: &[Lane], (x, y): (f32, f32)) -> Option<(usize, Under)> {
    if y < 0.0 {
        return None;
    }
    let index = (y / height(1)) as usize;
    let under = lanes.get(index)?.under(viewport, x)?;
    Some((index, under))
}

#[cfg(test)]
mod tests {
    use genie_core::alignment::{Alignment, Op, Tags};
    use genie_core::consensus::Place;
    use genie_core::{Region, Viewport};

    use super::{HEIGHT, Lane, Under, height, hit, of_groups, scene};
    use crate::scene::{Base, LABEL_SIZE, Paint, Primitive, Shade};

    fn read(start: u64, cigar: &[(Op, u32)], bases: &[u8]) -> Alignment {
        Alignment {
            name: String::new(),
            start,
            flags: 0,
            mapq: 60,
            cigar: cigar.to_vec(),
            bases: bases.to_vec(),
            qualities: Vec::new(),
            mate: None,
            tags: Tags::default(),
        }
    }

    const REFERENCE: &[u8] = b"ACGTACGTAC";

    /// Reads with TT before the third base, A in place of the fourth base, and without the fifth
    /// and the sixth base.
    fn changed() -> Lane {
        let cigar = [
            (Op::Match, 2),
            (Op::Insertion, 2),
            (Op::Match, 2),
            (Op::Deletion, 2),
            (Op::Match, 4),
        ];
        let reads = vec![read(0, &cigar, b"ACTTGAGTAC"); 3];
        let group = Some("Haplotype 1".to_owned());
        Lane::new(group, &reads, Region::between(0, 12), (REFERENCE, 0))
    }

    /// The boxes of the lanes with their left edge, top, width, height and paint.
    fn boxes(primitives: &[Primitive]) -> Vec<([f32; 4], Paint)> {
        let boxes = primitives.iter().filter_map(|primitive| match primitive {
            Primitive::Rect {
                x,
                y,
                width,
                height,
                paint,
            } => Some(([*x, *y, *width, *height], *paint)),
            _ => None,
        });
        boxes.collect()
    }

    fn labels(primitives: &[Primitive]) -> Vec<(String, f32)> {
        let labels = primitives.iter().filter_map(|primitive| match primitive {
            Primitive::Label { content, y, .. } => Some((content.to_string(), *y)),
            _ => None,
        });
        labels.collect()
    }

    /// At 10 pixels a base, the lane is gray where it is as the reference. It has a line for the
    /// deletion, a mark for the insertion and the color of the other base.
    #[test]
    fn a_lane_shows_the_changes_of_the_reference() {
        let viewport = Viewport::new(1_000, 100.0).show(Region::between(0, 10));
        let found = scene(viewport, &[changed()], LABEL_SIZE);
        assert_eq!(
            boxes(&found),
            [
                ([0.0, 1.0, 40.0, 14.0], Paint::Plain(Shade::Full)),
                ([60.0, 1.0, 40.0, 14.0], Paint::Plain(Shade::Full)),
                ([40.0, 7.5, 20.0, 1.0], Paint::Text),
                ([30.0, 1.0, 9.0, 14.0], Paint::Base(Base::A)),
                ([19.0, 1.0, 2.0, 14.0], Paint::Insertion),
            ]
        );
        assert_eq!(
            labels(&found),
            [("Consensus · Haplotype 1".to_owned(), HEIGHT / 2.0)]
        );
    }

    #[test]
    fn lanes_are_under_each_other() {
        let viewport = Viewport::new(1_000, 100.0).show(Region::between(0, 10));
        let all = Lane {
            group: None,
            ..changed()
        };
        let found = scene(viewport, &[changed(), all], LABEL_SIZE);
        let names = labels(&found);
        assert_eq!(names[1], ("Consensus".to_owned(), 17.0 + HEIGHT / 2.0));
        let boxes = boxes(&found);
        assert_eq!(boxes.len(), 10);
        assert_eq!(boxes[5].0, [0.0, 18.0, 40.0, 14.0]);
        assert!((height(2) - 34.0).abs() < 1e-6);
    }

    /// Three of five reads have T. Fewer than three quarters of the reads give a pale base.
    #[test]
    fn unsure_bases_are_pale() {
        let viewport = Viewport::new(1_000, 100.0).show(Region::between(0, 10));
        let reads =
            [b"AT", b"AT", b"AT", b"AC", b"AC"].map(|bases| read(0, &[(Op::Match, 2)], bases));
        let lane = Lane::new(None, &reads, Region::between(0, 4), (REFERENCE, 0));
        let found = boxes(&scene(viewport, &[lane], LABEL_SIZE));
        assert_eq!(found.len(), 2);
        assert_eq!(found[1], ([10.0, 1.0, 9.0, 14.0], Paint::Faded(Base::T)));
    }

    /// The changes of the reference and the votes under points of the lanes.
    #[test]
    fn points_show_changes_or_votes() {
        let viewport = Viewport::new(1_000, 100.0).show(Region::between(0, 10));
        let lanes = [changed(), changed()];
        let at = |x: f32, y: f32| {
            hit(viewport, &lanes, (x, y)).map(|(lane, under)| {
                let bases = under.difference.map(|difference| difference.bases);
                let place = under.place.map(|place| place.votes);
                (lane, (under.span.start(), under.span.end()), bases, place)
            })
        };
        let same = Some((0, (0, 1), None, Some([3, 0, 0, 0, 0])));
        assert_eq!(at(5.0, 8.0), same);
        let other = Some((0, (3, 4), Some(b"A".to_vec()), Some([3, 0, 0, 0, 0])));
        assert_eq!(at(35.0, 8.0), other);
        assert_eq!(at(21.0, 8.0), Some((0, (2, 2), Some(b"TT".to_vec()), None)));
        assert_eq!(at(55.0, 20.0), Some((1, (4, 6), Some(Vec::new()), None)));
        assert_eq!(at(5.0, 40.0), None);
        assert_eq!(at(5.0, -1.0), None);
        // The region of the lane has no reads at 10.
        let end = viewport.show(Region::between(5, 15));
        assert_eq!(hit(end, &lanes, (55.0, 8.0)), None);
        assert!(hit(end, &lanes, (45.0, 8.0)).is_some());
    }

    #[test]
    fn insertions_name_the_bases_at_both_sides() {
        let shown = |start, end| {
            let under = Under {
                span: Region::between(start, end),
                place: None,
                difference: None,
            };
            under.shown()
        };
        assert_eq!(shown(2, 2), Region::between(1, 3));
        assert_eq!(shown(0, 0), Region::between(0, 1));
        assert_eq!(shown(4, 6), Region::between(4, 6));
    }

    /// A group of three reads or more has a lane. When no group has so many, one lane has all
    /// reads.
    #[test]
    fn large_groups_have_lanes() {
        let reads = vec![read(0, &[(Op::Match, 4)], b"ACGT"); 5];
        let named = |sizes: &[usize]| -> Vec<String> {
            let groups = sizes.iter().enumerate().map(|(index, &size)| {
                let own: Vec<&Alignment> = reads[..size].iter().collect();
                (format!("Group {index}"), own)
            });
            let lanes = of_groups(groups, &reads, Region::between(0, 4), (REFERENCE, 0));
            lanes.iter().map(Lane::name).collect()
        };
        let large = ["Consensus · Group 0", "Consensus · Group 2"];
        assert_eq!(named(&[3, 2, 4]), large);
        assert_eq!(named(&[2, 2]), ["Consensus"]);
        assert_eq!(named(&[]), ["Consensus"]);
    }

    /// With 10 bases for each pixel, a point has the nearest change that is 2 pixels from it or
    /// less.
    #[test]
    fn points_of_a_wide_view_show_the_nearest_change() {
        let viewport = Viewport::new(1_000, 100.0).show(Region::between(0, 1_000));
        let mut bases = vec![b'A'; 1_000];
        (bases[500], bases[540]) = (b'T', b'G');
        let reads = vec![read(0, &[(Op::Match, 1_000)], &bases); 3];
        let reference = vec![b'A'; 1_000];
        let lane = Lane::new(None, &reads, Region::between(0, 1_000), (&reference, 0));
        let at = |x: f32| {
            let (_, under) = hit(viewport, std::slice::from_ref(&lane), (x, 8.0))?;
            assert_eq!(under.place.map(Place::reads), Some(3));
            under.difference.map(|difference| difference.span.start())
        };
        assert_eq!(at(51.5), Some(500));
        assert_eq!(at(52.5), Some(540));
        assert_eq!(at(48.5), Some(500));
        assert_eq!(at(47.0), None);
        assert_eq!(at(60.0), None);
    }
}
