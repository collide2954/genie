//! The features that somebody adds, as gene models on a track of their own.

use crate::{Counting, Feature, Region, Span, Strand};

/// The most ranges that a text can have.
const MOST: usize = 10_000;

/// What an own feature has beside its name, bases and color.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Model {
    /// The type as in GFF3, for example `gene` or `enhancer`. It can be empty.
    pub kind: String,
    pub strand: Strand,
    /// The parts, as the exons of a transcript. A feature of one piece has none.
    pub parts: Vec<Region>,
    /// The part that makes the protein. Without one, the whole feature has the same height.
    pub coding: Option<Region>,
}

impl Model {
    /// The type in GFF3 of a feature without one.
    pub const KIND: &'static str = "sequence_feature";

    /// A feature of one piece without a strand.
    pub fn new(kind: &str) -> Self {
        Self {
            kind: kind.to_owned(),
            strand: Strand::Unknown,
            parts: Vec::new(),
            coding: None,
        }
    }

    /// The model of a feature of another track. Tracks do not keep the type, so it comes from the
    /// parts. A feature of one piece has none.
    pub fn of(feature: &Feature) -> Self {
        let span = feature.span();
        let mut parts = feature.blocks().to_vec();
        if parts == [span] {
            parts.clear();
        }
        // Some files give a feature without parts a coding part of the same size.
        let coding = feature
            .coding()
            .filter(|coding| *coding != span || !parts.is_empty());
        let kind = match (parts.is_empty(), coding) {
            (_, Some(_)) => "mRNA",
            (false, None) => "transcript",
            (true, None) => "",
        };
        Self {
            kind: kind.to_owned(),
            strand: feature.strand(),
            parts,
            coding,
        }
    }

    /// The feature with a name at its bases.
    pub fn feature(&self, name: &str, span: Region) -> Feature {
        let mut feature = Feature::new(name, span, self.strand);
        if !self.parts.is_empty() {
            feature = feature.with_blocks(self.parts.clone());
        }
        // A feature of one piece without a coding part has its full height, as in a BED file.
        if self.parts.is_empty() && self.coding.is_none() {
            return feature;
        }
        feature.with_coding(self.coding)
    }

    /// Gives the feature other parts, and returns its new bases. One part is the whole feature.
    pub fn set_parts(&mut self, mut parts: Vec<Region>) -> Option<Region> {
        let span = parts.iter().copied().reduce(Region::hull)?;
        if parts.len() == 1 {
            parts.clear();
        }
        self.parts = parts;
        self.coding = self.coding.and_then(|coding| coding.intersection(span));
        Some(span)
    }
}

/// The text of ranges, for example "1,001-1,200, 1,501-1,800".
pub fn ranges_text(ranges: &[Region], counting: Counting) -> String {
    let texts: Vec<String> = ranges.iter().map(|range| counting.range(*range)).collect();
    texts.join(", ")
}

/// The ranges of a text in their order, on a contig of this length. Ranges that overlap or meet
/// are one range. None when the text has no range, or words that are no range of the contig.
pub fn read_ranges(text: &str, counting: Counting, length: u64) -> Option<Vec<Region>> {
    let text = text.replace(['\u{2013}', '\u{2212}'], "-");
    let tight: Vec<&str> = text.split('-').map(str::trim).collect();
    let tight = tight.join("-");
    let mut ranges = Vec::new();
    for word in tight.split(|letter: char| letter.is_whitespace() || letter == ';') {
        let word = word.trim_matches(',');
        if word.is_empty() {
            continue;
        }
        // Without a space after it, a comma can be a part of a number or the end of a range.
        if word.matches('-').count() > 1 {
            for piece in word.split(',') {
                ranges.push(range(piece, counting).filter(|_| piece.contains('-'))?);
            }
        } else {
            ranges.push(range(word, counting)?);
        }
    }
    let fits = |range: &Region| !range.is_empty() && range.end() <= length;
    if ranges.is_empty() || ranges.len() > MOST || !ranges.iter().all(fits) {
        return None;
    }
    ranges.sort_unstable_by_key(|range| range.start());
    let mut joined: Vec<Region> = Vec::with_capacity(ranges.len());
    for range in ranges {
        match joined.last_mut().filter(|last| range.start() <= last.end()) {
            Some(last) => *last = last.hull(range),
            None => joined.push(range),
        }
    }
    Some(joined)
}

fn range(word: &str, counting: Counting) -> Option<Region> {
    match counting.read(&format!("contig:{word}")).ok()?.span {
        Span::Region(region) => Some(region),
        Span::Position(position) => Some(Region::between(position, position.saturating_add(1))),
        Span::Whole => None,
    }
}

#[cfg(test)]
mod tests {
    use super::{Model, ranges_text, read_ranges};
    use crate::{Counting, Feature, Region, Strand};

    fn read(text: &str) -> Option<Vec<(u64, u64)>> {
        let ranges = read_ranges(text, Counting::One, 10_000)?;
        let ends = ranges.iter().map(|range| (range.start(), range.end()));
        Some(ends.collect())
    }

    #[test]
    fn ranges_read_as_people_type_them() {
        let two = Some(vec![(100, 200), (300, 450)]);
        for text in [
            "101-200, 301-450",
            "101-200,301-450",
            "301 \u{2013} 450; 101 - 200",
            " 101-150 151-200  301-400 350-450,",
        ] {
            assert_eq!(read(text), two, "{text}");
        }
        let large = Some(vec![(1_000, 1_200), (1_500, 1_501)]);
        assert_eq!(read("1,001-1,200, 1,501"), large);
        for wrong in [
            "",
            " , ",
            "101-",
            "gene",
            "101-200, x",
            "9,000-10,001",
            "1-2-3",
        ] {
            assert_eq!(read(wrong), None, "{wrong}");
        }
    }

    #[test]
    fn the_text_of_ranges_reads_back() {
        let ranges = [Region::between(1_000, 1_200), Region::between(1_500, 1_800)];
        for counting in [Counting::One, Counting::Zero] {
            let text = ranges_text(&ranges, counting);
            let back = read_ranges(&text, counting, 10_000);
            assert_eq!(back.as_deref(), Some(&ranges[..]), "{text}");
        }
        assert_eq!(
            ranges_text(&ranges, Counting::One),
            "1,001-1,200, 1,501-1,800"
        );
    }

    #[test]
    fn a_model_keeps_what_a_feature_shows() {
        let region = Region::between;
        let transcript = Feature::new("tx", region(100, 900), Strand::Reverse)
            .with_blocks(vec![region(100, 200), region(700, 900)])
            .with_coding(Some(region(150, 800)));
        let model = Model::of(&transcript);
        assert_eq!(model.kind, "mRNA");
        assert_eq!(model.feature("tx", region(100, 900)), transcript);
        let silent = transcript.with_coding(None);
        let copy = Model::of(&silent);
        assert_eq!(copy.kind, "transcript");
        assert_eq!(copy.feature("tx", region(100, 900)), silent);
        let plain = Feature::new("peak", region(5, 9), Strand::Unknown);
        assert_eq!(Model::of(&plain), Model::new(""));
        assert_eq!(Model::of(&plain).feature("peak", region(5, 9)), plain);
        // A coding part of the same size counts only beside other parts.
        let coding = |feature: &Feature, coding| {
            let model = Model::of(&feature.clone().with_coding(Some(coding)));
            (model.kind, model.coding)
        };
        let (part, whole) = (region(6, 8), region(5, 9));
        assert_eq!(coding(&plain, part), ("mRNA".to_owned(), Some(part)));
        assert_eq!(coding(&plain, whole), (String::new(), None));
        let whole = region(100, 900);
        assert_eq!(coding(&silent, whole), ("mRNA".to_owned(), Some(whole)));
    }

    #[test]
    fn the_parts_give_the_bases_of_a_feature() {
        let region = Region::between;
        let mut model = Model::new("gene");
        model.coding = Some(region(150, 450));
        let span = model.set_parts(vec![region(100, 200), region(300, 400)]);
        assert_eq!(span, Some(region(100, 400)));
        assert_eq!(model.parts.len(), 2);
        assert_eq!(model.coding, Some(region(150, 400)));
        // One part is the whole feature, and a coding part out of it goes away.
        assert_eq!(model.set_parts(vec![region(0, 50)]), Some(region(0, 50)));
        assert_eq!((model.parts.len(), model.coding), (0, None));
        assert_eq!(model.set_parts(Vec::new()), None);
    }

    /// A text can have 10,000 ranges. They are joined after the count.
    #[test]
    fn texts_have_a_limit_of_ranges() {
        let text = |count: usize| {
            let numbers: Vec<String> = (1..=count).map(|number| number.to_string()).collect();
            read_ranges(&numbers.join(" "), Counting::One, 20_000)
        };
        assert_eq!(text(super::MOST), Some(vec![Region::between(0, 10_000)]));
        assert_eq!(text(super::MOST + 1), None);
    }
}
