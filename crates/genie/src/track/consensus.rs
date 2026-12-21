//! The consensus of the reads of a pile. It is a lane for each group of the reads, or one lane.

use std::sync::Arc;

use genie_core::alignment::Alignment;
use genie_core::consensus::LEAST_READS;
use genie_render::consensus::Lane;

use super::{OTHER, Pile, groups_of};

impl Pile {
    /// The consensus of each group of reads that has a name and `LEAST_READS` reads or more. When
    /// there is no such group, it is the consensus of all reads. The pile finds it one time.
    pub fn consensus(&self) -> Arc<Vec<Lane>> {
        self.consensus.get_or(0, || self.find_consensus())
    }

    fn find_consensus(&self) -> Vec<Lane> {
        let region = self.coverage.region();
        let bases = (self.reference.as_slice(), self.offset);
        let members: Vec<usize> = (0..self.reads.len()).collect();
        let (keys, order) = groups_of(&self.reads, &members, (self.grouping, &self.values));
        let mut lanes = Vec::new();
        for key in order {
            if key == OTHER || !self.group_has_value(key) {
                continue;
            }
            let own = self.reads.iter().zip(&keys).filter(|(_, own)| **own == key);
            let own: Vec<&Alignment> = own.map(|(read, _)| &read.alignment).collect();
            if own.len() >= LEAST_READS as usize {
                lanes.push(Lane::new(Some(self.group_name(key)), own, region, bases));
            }
        }
        if lanes.is_empty() {
            let all = self.reads.iter().map(|read| &read.alignment);
            lanes.push(Lane::new(None, all, region, bases));
        }
        lanes
    }
}

#[cfg(test)]
mod tests {
    use std::fmt::Write as _;
    use std::sync::Arc;

    use genie_core::Region;
    use genie_core::alignment::{Alignment, Op, Tags};

    use crate::track::{Content, Gather, Grouping, Loaded, Options, Pile, TAG_GROUPS};

    /// Reads from 10 to 20 of a reference of A, with one other base each.
    fn reads(count: usize, (position, base): (usize, u8), tags: &Tags) -> Vec<Alignment> {
        let mut bases = vec![b'A'; 10];
        bases[position - 10] = base;
        let read = Alignment {
            name: String::new(),
            start: 10,
            flags: 0,
            mapq: 60,
            cigar: vec![(Op::Match, 10)],
            bases,
            qualities: Vec::new(),
            mate: None,
            tags: tags.clone(),
        };
        vec![read; count]
    }

    fn phase(phase: Option<i64>) -> Tags {
        Tags {
            phase,
            ..Tags::default()
        }
    }

    fn pile(reads: Vec<Alignment>, group: Grouping) -> Box<Pile> {
        let options = Options {
            group,
            ..Options::default()
        };
        let mut gather = Gather::new(Region::between(0, 100), 0, options);
        for read in reads {
            gather.add(read);
        }
        let Content::Reads(pile) = Loaded::reads(gather, vec![b'A'; 100], 0).content else {
            panic!("expected reads");
        };
        pile
    }

    /// The name of each lane with what differs from the reference, as "Consensus: 12 T 3 of 3".
    fn lanes(pile: &Pile) -> Vec<String> {
        let lanes = pile.consensus();
        lanes
            .iter()
            .map(|lane| {
                let mut words = lane.name() + ":";
                for found in &lane.differences {
                    let (at, bases) = (found.span.start(), String::from_utf8_lossy(&found.bases));
                    let _ = write!(words, " {at} {bases} {} of {}", found.agree, found.reads);
                }
                words
            })
            .collect()
    }

    /// Haplotype 3 has too few reads, and the reads without a haplotype have no lane. Without
    /// groups, one lane has the consensus of all reads.
    #[test]
    fn each_haplotype_has_a_lane() {
        let phased = [
            reads(3, (12, b'T'), &phase(Some(1))),
            reads(3, (15, b'G'), &phase(Some(2))),
            reads(2, (17, b'C'), &phase(Some(3))),
            reads(3, (17, b'C'), &phase(None)),
        ]
        .concat();
        let grouped = pile(phased.clone(), Grouping::Phase);
        assert_eq!(
            lanes(&grouped),
            [
                "Consensus · Haplotype 1: 12 T 3 of 3",
                "Consensus · Haplotype 2: 15 G 3 of 3"
            ]
        );
        assert!(Arc::ptr_eq(&grouped.consensus(), &grouped.consensus()));
        assert_eq!(lanes(&pile(phased, Grouping::None)), ["Consensus:"]);
    }

    /// Two groups of two reads have too few reads each, but enough together.
    #[test]
    fn small_groups_have_one_lane_together() {
        let phased = [
            reads(2, (12, b'T'), &phase(Some(1))),
            reads(2, (12, b'T'), &phase(Some(2))),
        ]
        .concat();
        assert_eq!(
            lanes(&pile(phased, Grouping::Phase)),
            ["Consensus: 12 T 4 of 4"]
        );
        assert_eq!(lanes(&pile(Vec::new(), Grouping::Phase)), ["Consensus:"]);
    }

    /// The reads of the values of a tag that share a group have no lane.
    #[test]
    fn a_tag_with_too_many_values_has_lanes_for_the_common_ones() {
        let mut tagged = Vec::new();
        for value in 0..=TAG_GROUPS {
            let tags = Tags {
                all: vec![(*b"XY", format!("v{value}"))],
                ..Tags::default()
            };
            tagged.extend(reads(3, (12, b'T'), &tags));
        }
        let found = lanes(&pile(tagged, Grouping::Tag(*b"XY")));
        assert_eq!(found.len(), TAG_GROUPS - 1);
        assert_eq!(found[0], "Consensus · XY v0: 12 T 3 of 3");
        assert!(!found.iter().any(|lane| lane.contains("Other")));
    }
}
