use std::slice;

use crate::Region;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Strand {
    Forward,
    Reverse,
    Unknown,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Feature {
    name: String,
    span: Region,
    strand: Strand,
    blocks: Vec<Region>,
    coding: Option<Region>,
    color: Option<[u8; 3]>,
    extra: String,
    id: Option<String>,
    frame: u8,
    lost: usize,
}

impl Feature {
    pub fn new(name: impl Into<String>, span: Region, strand: Strand) -> Self {
        Self {
            name: name.into(),
            span,
            strand,
            blocks: Vec::new(),
            coding: Some(span),
            color: None,
            extra: String::new(),
            id: None,
            frame: 0,
            lost: 0,
        }
    }

    #[must_use]
    pub fn with_name(mut self, name: impl Into<String>) -> Self {
        self.name = name.into();
        self
    }

    /// Shows a label, as a gene name, in place of the name. The name stays as the ID of the
    /// feature, as the ID of a transcript.
    #[must_use]
    pub fn with_label(mut self, label: impl Into<String>) -> Self {
        let name = std::mem::replace(&mut self.name, label.into());
        self.id = Some(name);
        self
    }

    /// The name in the file of a feature that shows a label in place of it.
    pub fn id(&self) -> Option<&str> {
        self.id.as_deref()
    }

    #[must_use]
    pub fn with_color(mut self, color: Option<[u8; 3]>) -> Self {
        self.color = color;
        self
    }

    pub fn color(&self) -> Option<[u8; 3]> {
        self.color
    }

    #[must_use]
    pub fn with_extra(mut self, extra: impl Into<String>) -> Self {
        self.extra = extra.into();
        self
    }

    pub fn extra(&self) -> &str {
        &self.extra
    }

    #[must_use]
    pub fn with_blocks(mut self, blocks: Vec<Region>) -> Self {
        let span = self.span;
        self.blocks = blocks
            .into_iter()
            .filter_map(|block| block.intersection(span))
            .collect();
        self.blocks.sort_unstable_by_key(|block| block.start());
        self
    }

    #[must_use]
    pub fn with_coding(mut self, coding: Option<Region>) -> Self {
        self.coding = coding.and_then(|coding| coding.intersection(self.span));
        self
    }

    /// Sets how many bases of its first codon a transcript lacks. A transcript without its start
    /// can begin in a codon.
    #[must_use]
    pub fn with_frame(mut self, frame: u64) -> Self {
        self.frame = (frame % 3) as u8;
        self
    }

    /// Moves a feature to another place, without its blocks and its coding part. It keeps all
    /// that does not depend on the place.
    #[must_use]
    pub fn moved(mut self, span: Region, strand: Strand) -> Self {
        self.span = span;
        self.strand = strand;
        self.blocks = Vec::new();
        self.coding = Some(span);
        self
    }

    /// Sets the number of blocks that a lift to another assembly found no place for.
    #[must_use]
    pub fn with_lost(mut self, lost: usize) -> Self {
        self.lost = lost;
        self
    }

    pub fn lost(&self) -> usize {
        self.lost
    }

    /// The bases of the first codon that the transcript lacks, from 0 to 2.
    pub fn frame(&self) -> u8 {
        self.frame
    }

    pub fn name(&self) -> &str {
        &self.name
    }

    pub fn span(&self) -> Region {
        self.span
    }

    pub fn strand(&self) -> Strand {
        self.strand
    }

    pub fn blocks(&self) -> &[Region] {
        if self.blocks.is_empty() {
            slice::from_ref(&self.span)
        } else {
            &self.blocks
        }
    }

    pub fn coding(&self) -> Option<Region> {
        self.coding
    }

    /// Whether the file gives the blocks of the feature, for example its exons.
    pub(crate) fn has_blocks(&self) -> bool {
        !self.blocks.is_empty()
    }
}

#[cfg(test)]
mod tests {
    use super::{Feature, Strand};
    use crate::Region;

    fn region(start: u64, end: u64) -> Region {
        Region::new(start, end).unwrap()
    }

    #[test]
    fn a_moved_feature_keeps_what_does_not_depend_on_its_place() {
        let gene = Feature::new("T1", region(10, 50), Strand::Forward)
            .with_label("GENE1")
            .with_blocks(vec![region(10, 20), region(40, 50)])
            .with_coding(Some(region(15, 45)))
            .with_frame(2)
            .with_color(Some([1, 2, 3]))
            .with_extra("x\ty");
        let moved = gene.moved(region(100, 140), Strand::Reverse).with_lost(1);
        assert_eq!((moved.name(), moved.id()), ("GENE1", Some("T1")));
        assert_eq!(
            (moved.span(), moved.strand()),
            (region(100, 140), Strand::Reverse)
        );
        assert_eq!(moved.blocks(), [region(100, 140)]);
        assert_eq!(moved.coding(), Some(region(100, 140)));
        assert_eq!((moved.frame(), moved.color()), (2, Some([1, 2, 3])));
        assert_eq!((moved.extra(), moved.lost()), ("x\ty", 1));
    }

    #[test]
    fn a_new_feature_is_one_coding_block() {
        let feature = Feature::new("a", region(10, 20), Strand::Forward);
        assert_eq!(feature.name(), "a");
        assert_eq!(feature.blocks(), [region(10, 20)]);
        assert_eq!(feature.coding(), Some(region(10, 20)));
    }

    #[test]
    fn blocks_are_sorted_and_kept_inside_the_span() {
        let feature = Feature::new("a", region(10, 50), Strand::Reverse).with_blocks(vec![
            region(40, 60),
            region(60, 70),
            region(0, 15),
        ]);
        assert_eq!(feature.blocks(), [region(10, 15), region(40, 50)]);
    }

    #[test]
    fn names_can_change() {
        let feature = Feature::new("NM_1", region(10, 20), Strand::Forward).with_name("ABC1");
        assert_eq!(feature.name(), "ABC1");
        assert_eq!(feature.span(), region(10, 20));
        assert_eq!(feature.id(), None);
    }

    #[test]
    fn a_label_keeps_the_name_of_the_file_as_the_id() {
        let feature = Feature::new("ENST01.1", region(10, 20), Strand::Forward).with_label("ABC1");
        assert_eq!(feature.name(), "ABC1");
        assert_eq!(feature.id(), Some("ENST01.1"));
    }

    #[test]
    fn features_keep_a_file_color() {
        let feature = Feature::new("a", region(10, 50), Strand::Unknown);
        assert_eq!(feature.color(), None);
        assert_eq!(
            feature.with_color(Some([200, 10, 0])).color(),
            Some([200, 10, 0])
        );
    }

    #[test]
    fn features_keep_the_text_of_their_other_fields() {
        let feature = Feature::new("a", region(10, 50), Strand::Unknown);
        assert_eq!(feature.extra(), "");
        assert_eq!(feature.with_extra("pELS\t2.5").extra(), "pELS\t2.5");
    }

    #[test]
    fn a_transcript_can_lack_one_or_two_bases_of_its_first_codon() {
        let feature = Feature::new("a", region(10, 50), Strand::Forward);
        assert_eq!(feature.frame(), 0);
        let frames = [1, 2, 3].map(|frame| feature.clone().with_frame(frame).frame());
        assert_eq!(frames, [1, 2, 0]);
    }

    #[test]
    fn coding_is_kept_inside_the_span() {
        let feature = Feature::new("a", region(10, 50), Strand::Unknown);
        assert_eq!(
            feature.clone().with_coding(Some(region(5, 30))).coding(),
            Some(region(10, 30))
        );
        assert_eq!(feature.with_coding(None).coding(), None);
    }
}
