//! The words of the cards of genie. The app and the web viewer give a feature or a variant the
//! same title, lines and fields.

use genie_core::variant::{Annotation, Call, Structure, Sv, Variant};
use genie_core::{Feature, Strand, grouped};

use crate::variants;

/// The most fields that a card shows before somebody keeps it open.
pub const HOVER_FIELDS: usize = 6;
/// The width of a card.
pub const WIDTH: f32 = 240.0;
/// The width of a card with fields.
pub const WIDE: f32 = 320.0;
/// A card shows this many pixels to the right of the pointer.
pub const OFFSET_X: f32 = 12.0;
/// A card shows this many pixels under the pointer.
pub const OFFSET_Y: f32 = 16.0;
/// The least room between a card and the edges of the window.
pub const EDGE: f32 = 4.0;
/// The width of the label of a field.
pub const LABEL_WIDTH: f32 = 110.0;
/// The room between the label and the value of a field.
pub const FIELD_GAP: f32 = 6.0;
/// The size of the text of a card.
pub const TEXT_SIZE: f32 = 11.0;
/// The size of the title of a card.
pub const TITLE_SIZE: f32 = 12.0;
/// The most characters of a value in a card that is not kept open.
const VALUE_LIMIT: usize = 160;
/// An allele longer than this shows its first bases and its length.
const ALLELE_LIMIT: usize = 12;
const ALLELE_KEEP: usize = 8;

/// The strand in words, or nothing for an unknown strand.
pub fn strand(strand: Strand) -> Option<&'static str> {
    match strand {
        Strand::Forward => Some("forward strand"),
        Strand::Reverse => Some("reverse strand"),
        Strand::Unknown => None,
    }
}

pub fn facts(feature: &Feature) -> String {
    let mut facts = vec![format!("{} bp", grouped(feature.span().len()))];
    facts.extend(strand(feature.strand()).map(str::to_owned));
    let blocks = feature.blocks().len();
    if blocks > 1 {
        facts.push(format!("{blocks} exons"));
    }
    facts.join(" · ")
}

pub fn coding(feature: &Feature) -> Option<String> {
    let coding = feature
        .coding()
        .filter(|coding| *coding != feature.span())?;
    Some(format!(
        "Coding {}-{}",
        grouped(coding.start() + 1),
        grouped(coding.end())
    ))
}

/// The title and the lines of the card of a feature.
pub fn feature_words(feature: &Feature) -> (String, Vec<String>) {
    let title = if feature.name().is_empty() {
        "Feature".to_owned()
    } else {
        feature.name().to_owned()
    };
    let mut lines = vec![facts(feature)];
    lines.extend(coding(feature));
    (title, lines)
}

fn allele(text: &str) -> String {
    if text.len() <= ALLELE_LIMIT {
        return text.to_owned();
    }
    let start: String = text.chars().take(ALLELE_KEEP).collect();
    format!("{start}… ({} bp)", grouped(text.len() as u64))
}

/// What a structural variant does, for example "Deletion · 490 bp" or "Breakend · other end
/// chr2:321,682".
fn structure_line(structure: &Structure) -> String {
    let kind = match structure.kind {
        Sv::Deletion => "Deletion",
        Sv::Duplication => "Duplication",
        Sv::Inversion => "Inversion",
        Sv::Insertion => "Insertion",
        Sv::CopyNumber => "Copy number change",
        Sv::Breakend => "Breakend",
        Sv::Complex => "Complex rearrangement",
    };
    let mut parts = vec![kind.to_owned()];
    if let Some(length) = structure.length {
        parts.push(format!("{} bp", grouped(length)));
    }
    if let Some((contig, position)) = &structure.mate {
        parts.push(format!("other end {contig}:{}", grouped(position + 1)));
    }
    if !structure.precise {
        parts.push("imprecise".to_owned());
    }
    parts.join(" · ")
}

pub fn change(variant: &Variant) -> String {
    if let Some(structure) = &variant.structure {
        return structure_line(structure);
    }
    let alternates: Vec<String> = variant
        .alternates
        .iter()
        .map(|alternate| allele(alternate))
        .collect();
    format!("{} > {}", allele(&variant.reference), alternates.join(", "))
}

/// The title of the card of a variant and the line of its change. A variant with an ID has the ID
/// as its title. Else the change is the title and there is no line.
pub fn variant_words(variant: &Variant) -> (String, Option<String>) {
    if variant.id.is_empty() {
        (change(variant), None)
    } else {
        (variant.id.clone(), Some(change(variant)))
    }
}

/// One line for each of the first annotations of a variant in its file, and the line that
/// counts the other annotations.
pub fn annotations(variant: &Variant) -> (Vec<String>, Option<String>) {
    let alleles = variant.alternates.len() > 1;
    let lines = variant
        .annotations
        .first
        .iter()
        .map(|annotation| annotation_line(annotation, alleles))
        .collect();
    let others = match variant.annotations.others {
        0 => None,
        1 => Some("+1 more annotation".to_owned()),
        count => Some(format!("+{count} more annotations")),
    };
    (lines, others)
}

/// The gene, the consequences, the impact and the changes of an annotation, for example
/// `BRCA1 · missense_variant · MODERATE · ENST00000357654.9:c.5095C>T · p.Arg1699Trp`.
fn annotation_line(annotation: &Annotation, allele: bool) -> String {
    let mut parts = Vec::new();
    if allele && !annotation.allele.is_empty() {
        parts.push(format!("Allele {}", annotation.allele));
    }
    if !annotation.gene.is_empty() {
        parts.push(annotation.gene.clone());
    }
    parts.push(annotation.consequences.join(", "));
    parts.push(annotation.impact.word().to_owned());
    let change: Vec<&str> = [annotation.transcript.as_str(), annotation.coding.as_str()]
        .into_iter()
        .filter(|part| !part.is_empty())
        .collect();
    if !change.is_empty() {
        parts.push(change.join(":"));
    }
    if !annotation.protein.is_empty() {
        parts.push(annotation.protein.clone());
    }
    parts.join(" · ")
}

/// The call of a sample in words, as "NA1 · heterozygous".
pub fn genotype(name: &str, call: Call) -> String {
    format!("{name} · {}", call_words(call))
}

/// A call in words, as "heterozygous".
pub fn call_words(call: Call) -> &'static str {
    match call {
        Call::Missing => "no call",
        Call::Reference => "homozygous reference",
        Call::Het => "heterozygous",
        Call::Alternate => "homozygous alternate",
    }
}

/// The name of a row of samples and its call at a variant, for the card of the row. A row of one
/// sample has the name of the sample. A row of more samples has the names of its first and last
/// samples and their number, as "NA1 to NA9 (9 samples)". The call of a row is the strongest call
/// of its samples.
pub fn row_call(names: &[String], members: &[usize], variant: &Variant) -> Option<(String, Call)> {
    let call = variants::strongest(
        members
            .iter()
            .filter_map(|&sample| variant.calls.get(sample).copied()),
    );
    let label = match members {
        [one] => names.get(*one)?.clone(),
        [first, .., last] => format!(
            "{} to {} ({} samples)",
            names.get(*first)?,
            names.get(*last)?,
            members.len()
        ),
        [] => return None,
    };
    Some((label, call))
}

/// The line under the fields of a card that shows only some of them.
pub fn more(count: usize) -> String {
    format!("+{count} fields: click to see all")
}

/// A value of a field, cut for a card that is not kept open.
pub fn short(value: &str) -> String {
    if value.chars().count() <= VALUE_LIMIT {
        return value.to_owned();
    }
    let mut short: String = value.chars().take(VALUE_LIMIT - 1).collect();
    short.push('…');
    short
}

#[cfg(test)]
mod tests {
    use genie_core::variant::{Annotation, Annotations, Call, Impact, Variant};
    use genie_core::{Feature, Region, Strand};

    use super::{
        annotations, call_words, coding, facts, feature_words, genotype, more, row_call, short,
        variant_words,
    };

    fn region(start: u64, end: u64) -> Region {
        Region::new(start, end).unwrap()
    }

    fn site(id: &str) -> Variant {
        Variant {
            id: id.to_owned(),
            span: region(99, 100),
            reference: "A".to_owned(),
            alternates: vec!["G".to_owned()],
            quality: None,
            filter: "PASS".to_owned(),
            info: ".".to_owned(),
            annotations: Annotations::default(),
            structure: None,
            calls: Vec::new(),
        }
    }

    #[test]
    fn facts_give_length_strand_and_exons() {
        let transcript = Feature::new("a", region(0, 80_000), Strand::Reverse).with_blocks(vec![
            region(0, 10),
            region(100, 200),
            region(79_000, 80_000),
        ]);
        assert_eq!(facts(&transcript), "80,000 bp · reverse strand · 3 exons");
        let simple = Feature::new("b", region(5, 15), Strand::Unknown);
        assert_eq!(facts(&simple), "10 bp");
    }

    #[test]
    fn coding_shows_only_a_partial_coding_part() {
        let transcript =
            Feature::new("a", region(0, 100), Strand::Forward).with_coding(Some(region(9, 90)));
        assert_eq!(coding(&transcript).as_deref(), Some("Coding 10-90"));
        let simple = Feature::new("b", region(0, 100), Strand::Forward);
        assert_eq!(coding(&simple), None);
    }
    #[test]
    fn features_have_their_name_facts_and_coding_part() {
        let transcript = Feature::new("BRCA1-201", region(0, 100), Strand::Reverse)
            .with_coding(Some(region(9, 90)));
        let (title, lines) = feature_words(&transcript);
        assert_eq!(title, "BRCA1-201");
        assert_eq!(lines, ["100 bp · reverse strand", "Coding 10-90"]);
        let (title, _) = feature_words(&Feature::new("", region(0, 5), Strand::Unknown));
        assert_eq!(title, "Feature");
    }

    #[test]
    fn variants_with_an_id_show_their_change_under_it() {
        assert_eq!(
            variant_words(&site("rs7")),
            ("rs7".to_owned(), Some("A > G".to_owned()))
        );
        assert_eq!(variant_words(&site("")), ("A > G".to_owned(), None));
    }

    #[test]
    fn annotations_give_a_line_each_and_count_the_others() {
        let mut variant = site("rs7");
        variant.annotations = Annotations {
            first: vec![Annotation {
                allele: "G".to_owned(),
                gene: "BRCA1".to_owned(),
                consequences: vec!["missense_variant".to_owned()],
                impact: Impact::Moderate,
                transcript: "ENST00000357654.9".to_owned(),
                biotype: "protein_coding".to_owned(),
                coding: "c.5095C>T".to_owned(),
                protein: "p.Arg1699Trp".to_owned(),
            }],
            others: 2,
            fields: Vec::new(),
        };
        let line =
            "BRCA1 · missense_variant · MODERATE · ENST00000357654.9:c.5095C>T · p.Arg1699Trp";
        assert_eq!(
            annotations(&variant),
            (
                vec![line.to_owned()],
                Some("+2 more annotations".to_owned())
            )
        );
    }

    #[test]
    fn calls_have_words_and_rows_have_the_names_of_their_samples() {
        assert_eq!(genotype("NA1", Call::Het), "NA1 · heterozygous");
        assert_eq!(call_words(Call::Missing), "no call");
        let names = ["NA1", "NA2", "NA3"].map(str::to_owned);
        let mut variant = site("rs7");
        variant.calls = vec![Call::Het, Call::Alternate, Call::Missing];
        let row = |members: &[usize]| row_call(&names, members, &variant);
        assert_eq!(row(&[0]), Some(("NA1".to_owned(), Call::Het)));
        assert_eq!(row(&[2]), Some(("NA3".to_owned(), Call::Missing)));
        assert_eq!(
            row(&[0, 1, 2]),
            Some(("NA1 to NA3 (3 samples)".to_owned(), Call::Alternate))
        );
        assert_eq!(row(&[]), None);
        assert_eq!(row(&[7]), None);
    }

    #[test]
    fn long_values_are_cut_in_cards_that_are_not_kept_open() {
        assert_eq!(short("AF"), "AF");
        let long = "x".repeat(200);
        assert_eq!(short(&long).chars().count(), 160);
        assert!(short(&long).ends_with('…'));
        assert_eq!(more(3), "+3 fields: click to see all");
    }
}
