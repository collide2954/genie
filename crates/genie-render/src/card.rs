//! The words of the cards of genie. The app and the web viewer give a feature, a variant, a read
//! or a signal the same title, lines and fields.

use genie_core::alignment::{
    Alignment, FIRST, MATE_REVERSE, MATE_UNMAPPED, PAIRED, REVERSE, SECOND,
};
use genie_core::compare::Copies;
use genie_core::consensus::{self, LEAST_READS, Place};
use genie_core::interaction::Interaction;
use genie_core::samples::Arrangement;
use genie_core::signal::Bin;
use genie_core::trio::{self, Trio};
use genie_core::variant::{Annotation, Call, Structure, Sv, Variant};
use genie_core::{Counting, Feature, Region, Strand, grouped};
use genie_formats::fields::Field;

use crate::consensus::Under;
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
/// The space between two items of a value in a kept card, and between two lines of items.
pub const ITEM_GAP: f32 = 4.0;
pub const ITEM_ROW_GAP: f32 = 2.0;
/// The most characters of a value in a card that is not kept open.
const VALUE_LIMIT: usize = 160;
/// The most groups that a variant card shows, before a line that counts the others.
const GROUP_LINES: usize = 10;
/// An allele longer than this shows its first bases and its length.
const ALLELE_LIMIT: usize = 12;
const ALLELE_KEEP: usize = 8;
/// The most characters of the operations of a CIGAR in a card.
const CIGAR_LIMIT: usize = 30;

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

pub fn coding(feature: &Feature, counting: Counting) -> Option<String> {
    let coding = feature
        .coding()
        .filter(|coding| *coding != feature.span())?;
    Some(format!("Coding {}", counting.range(coding)))
}

/// The line of a feature that a lift did not move as a whole.
fn lost(feature: &Feature) -> Option<String> {
    let blocks = feature.blocks().len();
    let all = blocks + feature.lost();
    (feature.lost() > 0).then(|| format!("The lift moved {blocks} of {all} exons"))
}

/// The title and the lines of the card of a feature.
pub fn feature_words(feature: &Feature, counting: Counting) -> (String, Vec<String>) {
    let title = if feature.name().is_empty() {
        "Feature".to_owned()
    } else {
        feature.name().to_owned()
    };
    let mut lines = vec![facts(feature)];
    lines.extend(coding(feature, counting));
    lines.extend(lost(feature));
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
fn structure_line(structure: &Structure, counting: Counting) -> String {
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
        parts.push(format!("other end {contig}:{}", counting.place(*position)));
    }
    if !structure.precise {
        parts.push("imprecise".to_owned());
    }
    parts.join(" · ")
}

pub fn change(variant: &Variant, counting: Counting) -> String {
    if let Some(structure) = &variant.structure {
        return structure_line(structure, counting);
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
pub fn variant_words(variant: &Variant, counting: Counting) -> (String, Option<String>) {
    if variant.id.is_empty() {
        (change(variant, counting), None)
    } else {
        (variant.id.clone(), Some(change(variant, counting)))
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

/// The gene of an annotation with its consequences, impact and changes, for example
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
        Call::Half => "one alternate allele, one missing",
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

/// The lines of a variant card for the groups of the samples. Each line gives the frequency of
/// the other alleles in a group and the number of called alleles. A line reads as
/// "EUR · AF 0.12 · 1,006 alleles".
/// A call counts as two alleles, or as one when the other allele is missing.
pub fn group_lines(arrangement: &Arrangement, variant: &Variant) -> Vec<String> {
    let groups = &arrangement.groups;
    let mut lines: Vec<String> = groups
        .iter()
        .take(GROUP_LINES)
        .map(|group| {
            let end = (group.first + group.size).min(arrangement.order.len());
            let (mut other, mut alleles) = (0_u64, 0_u64);
            for &sample in &arrangement.order[group.first.min(end)..end] {
                let (own, known) = match variant.genotypes.get(sample) {
                    Some(numbers) => {
                        let known = numbers.iter().flatten();
                        let own = known.clone().filter(|number| **number > 0);
                        (own.count() as u64, known.count() as u64)
                    }
                    None => match variant.calls.get(sample) {
                        Some(Call::Reference) => (0, 2),
                        Some(Call::Half) => (1, 1),
                        Some(Call::Het) => (1, 2),
                        Some(Call::Alternate) => (2, 2),
                        Some(Call::Missing) | None => (0, 0),
                    },
                };
                other += own;
                alleles += known;
            }
            if alleles == 0 {
                format!("{} · no calls", group.name)
            } else {
                let share = frequency(other, alleles);
                format!("{} · AF {share} · {} alleles", group.name, grouped(alleles))
            }
        })
        .collect();
    match groups.len().saturating_sub(GROUP_LINES) {
        0 => {}
        1 => lines.push("+1 more group".to_owned()),
        more => lines.push(format!("+{more} more groups")),
    }
    lines
}

/// The lines of the card of a child in a trio. Each tells what the calls of its parents say about
/// its call, as "De novo: father homozygous reference, mother homozygous reference". A row of more
/// than one sample has no lines.
pub fn trio_lines(trios: &[Trio], members: &[usize], variant: &Variant) -> Vec<String> {
    let [sample] = members else {
        return Vec::new();
    };
    let call = |sample: usize| variant.calls.get(sample).copied().unwrap_or(Call::Missing);
    let biallelic = variant.alternates.len() <= 1;
    trios
        .iter()
        .filter(|trio| trio.child == *sample)
        .filter_map(|trio| {
            let (father, mother) = (call(trio.father), call(trio.mother));
            let kind = trio::check(call(trio.child), father, mother, biallelic)?;
            Some(format!(
                "{}: father {}, mother {}",
                kind.word(),
                call_words(father),
                call_words(mother)
            ))
        })
        .collect()
}

/// The lines of a variant card for the samples that have another genotype in the other file of a
/// comparison. An example is "HG002: 1 copy here, 2 copies in truth.vcf.gz". The row of some
/// samples has only the lines of its samples. The site also counts the samples without a line.
pub fn comparison_lines(
    variant: &Variant,
    names: &[String],
    other: &str,
    members: Option<&[usize]>,
) -> Vec<String> {
    let Some(found) = &variant.compared else {
        return Vec::new();
    };
    let mut lines: Vec<String> = found
        .samples
        .iter()
        .filter(|difference| members.is_none_or(|members| members.contains(&difference.sample)))
        .filter_map(|difference| {
            let name = names.get(difference.sample)?;
            let allele = difference
                .allele
                .filter(|_| variant.alternates.len() > 1)
                .map_or_else(String::new, |allele| format!(", allele {allele}"));
            let (here, there) = (copies(difference.here), copies(difference.there));
            Some(format!("{name}{allele}: {here} here, {there} in {other}"))
        })
        .collect();
    if members.is_none() {
        match found.others {
            0 => {}
            1 => lines.push("+1 more sample".to_owned()),
            more => lines.push(format!("+{} more samples", grouped(more as u64))),
        }
    }
    lines
}

/// The words for how often a genotype has an allele, as "1 copy" or "0 to 2 copies". A genotype
/// with a missing allele gives a range.
fn copies(count: Copies) -> String {
    match (count.least, count.most) {
        (1, 1) => "1 copy".to_owned(),
        (least, most) if least == most => format!("{least} copies"),
        (least, most) if least + 1 == most => format!("{least} or {most} copies"),
        (least, most) => format!("{least} to {most} copies"),
    }
}

/// A share of alleles with at most three decimals, or in scientific form when it is small.
fn frequency(other: u64, alleles: u64) -> String {
    let share = other as f64 / alleles.max(1) as f64;
    if share > 0.0 && share < 0.001 {
        return format!("{share:.1e}");
    }
    let text = format!("{share:.3}");
    text.trim_end_matches('0').trim_end_matches('.').to_owned()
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

/// The length, the strand and the MAPQ of a read, for example "100 bp · reverse strand · MAPQ
/// 42". A read without bases has the length of its span.
pub fn read_facts(read: &Alignment) -> String {
    let length = if read.bases.is_empty() {
        read.span().len()
    } else {
        read.bases.len() as u64
    };
    let mut facts = vec![format!("{} bp", grouped(length))];
    facts.extend(strand(read.strand()).map(str::to_owned));
    facts.push(format!("MAPQ {}", read.mapq));
    if read.mapq == 0 {
        facts.push("placed in more than one spot".to_owned());
    }
    facts.join(" · ")
}

/// The CIGAR of a read. A long CIGAR shows its first operations.
pub fn cigar(read: &Alignment) -> String {
    let mut ops = String::new();
    for (op, length) in &read.cigar {
        let part = format!("{length}{}", op.letter());
        if ops.len() + part.len() > CIGAR_LIMIT {
            return format!("CIGAR {ops}…");
        }
        ops.push_str(&part);
    }
    format!("CIGAR {ops}")
}

fn mate_line(
    read: &Alignment,
    mate: Option<&str>,
    same: bool,
    counting: Counting,
) -> Option<String> {
    if !read.has(PAIRED) {
        return None;
    }
    if read.has(MATE_UNMAPPED) {
        return Some("Mate unmapped".to_owned());
    }
    let (position, name) = (read.mate?, mate?);
    let mut parts = vec![format!("Mate {name}:{}", counting.place(position.start))];
    if position.insert != 0 {
        parts.push(format!(
            "insert {}",
            grouped(position.insert.unsigned_abs())
        ));
    }
    if same {
        let letter = |reverse| if reverse { 'R' } else { 'F' };
        let (own, other) = (letter(read.has(REVERSE)), letter(read.has(MATE_REVERSE)));
        let (left, right) = if read.start <= position.start {
            (own, other)
        } else {
            (other, own)
        };
        parts.push(format!("{left}{right}"));
    }
    if read.has(FIRST) {
        parts.push("first".to_owned());
    } else if read.has(SECOND) {
        parts.push("second".to_owned());
    }
    Some(parts.join(" · "))
}

/// The line of the mate of a read and the line of its HP and RG tags. `mate` names the contig of
/// the mate, and `same` is true when the mate is on the contig of the read.
pub fn pair_lines(
    read: &Alignment,
    mate: Option<&str>,
    same: bool,
    counting: Counting,
) -> Vec<String> {
    let mut lines: Vec<String> = mate_line(read, mate, same, counting).into_iter().collect();
    let mut tags = Vec::new();
    if let Some(phase) = read.tags.phase {
        tags.push(if read.tags.phase_from_vcf {
            format!("HP {phase} from the VCF")
        } else {
            format!("HP {phase}")
        });
    }
    if let Some(group) = &read.tags.group {
        tags.push(format!("RG {group}"));
    }
    if !tags.is_empty() {
        lines.push(tags.join(" · "));
    }
    lines
}

/// The line of the modified bases of a read, for example "Modified 5mC 12 of 40".
pub fn modification_line(read: &Alignment) -> Option<String> {
    let counts = read.tags.mods.counts();
    if counts.is_empty() {
        return None;
    }
    let parts: Vec<String> = counts
        .into_iter()
        .map(|(name, modified, total)| {
            format!(
                "{name} {} of {}",
                grouped(modified as u64),
                grouped(total as u64)
            )
        })
        .collect();
    Some(format!("Modified {}", parts.join(" · ")))
}

/// The words of an insertion, for example "Insertion of 12 bp after base 1,234". The position is
/// that of the base after the insertion.
pub fn insertion_words(position: u64, length: u32, counting: Counting) -> String {
    let place = position.checked_sub(1).map_or_else(
        || "before the first base".to_owned(),
        |base| format!("after base {}", counting.place(base)),
    );
    format!("Insertion of {} bp {place}", grouped(u64::from(length)))
}

/// A number of reads with its noun.
fn reads(count: u32) -> String {
    let noun = if count == 1 { "read" } else { "reads" };
    format!("{} {noun}", grouped(count.into()))
}

/// The reads of a place by what they have there, with the most common first, as "T 13 · C 1".
/// Nothing when all reads have the same.
fn votes(place: Place) -> Option<String> {
    let names = ["A", "C", "G", "T", "deletion"];
    let mut own: Vec<(u32, &str)> = place.votes.into_iter().zip(names).collect();
    own.retain(|&(count, _)| count > 0);
    own.sort_by_key(|&(count, _)| std::cmp::Reverse(count));
    let words: Vec<String> = own
        .iter()
        .map(|(count, name)| format!("{name} {count}"))
        .collect();
    (words.len() > 1).then(|| words.join(" · "))
}

/// The lines of the card of a consensus at a place. They give the change of the reference with the
/// reads that have it, and what the other reads have. `reference` is the base of the reference.
pub fn consensus_lines(under: &Under, reference: Option<u8>, counting: Counting) -> Vec<String> {
    let reference = reference.map(|base| char::from(base.to_ascii_uppercase()));
    let mut lines = Vec::new();
    let share = |agree: u32, all: u32| format!("{} of {}", grouped(agree.into()), reads(all));
    if let Some(difference) = &under.difference {
        let bases = String::from_utf8_lossy(&difference.bases);
        let share = share(difference.agree, difference.reads);
        if difference.span.is_empty() {
            let length = u32::try_from(bases.len()).unwrap_or(u32::MAX);
            let position = difference.span.start();
            lines.push(insertion_words(position, length, counting));
            lines.push(format!("{} · {share}", short(&bases)));
        } else if bases.is_empty() {
            let length = grouped(difference.span.len());
            lines.push(format!("Deletion of {length} bp · {share}"));
        } else {
            lines.push(format!("{} > {bases} · {share}", reference.unwrap_or('N')));
        }
    } else if let Some(place) = under.place {
        let all = place.reads();
        lines.push(match place.call {
            consensus::Call::Base(base) => {
                let base = char::from(base);
                let same = if reference == Some(base) {
                    ", as in the reference"
                } else {
                    ""
                };
                format!("{base}{same} · {}", share(place.agree(), all))
            }
            _ if all < LEAST_READS => format!("{}, too few for a consensus", reads(all)),
            _ => format!("No base is in more than half of the {}", reads(all)),
        });
    }
    lines.extend(under.place.and_then(votes));
    lines
}

/// The title, the place and the lines of the card of a pair of bins of a Hi-C map. The value comes
/// with whether it is a ratio of observed to expected contacts.
pub fn contact_words(
    [first, second]: [Region; 2],
    value: Option<(f32, bool)>,
    normalization: &str,
    counting: Counting,
) -> (String, Region, Vec<String>) {
    let distance = second.start().abs_diff(first.start());
    let mut lines = vec![
        format!(
            "Bins {} and {}",
            counting.range(first),
            counting.range(second)
        ),
        format!(
            "Distance {} bp · {} bp bins",
            grouped(distance),
            grouped(first.len())
        ),
        match value {
            None => "No contacts".to_owned(),
            Some((value, true)) => format!("Observed/expected {}", amount(f64::from(value))),
            Some((value, false)) => format!("Contacts {}", amount(f64::from(value))),
        },
    ];
    if !matches!(normalization, "" | "NONE") {
        lines.push(format!("Normalization {normalization}"));
    }
    ("Contact".to_owned(), first.hull(second), lines)
}

/// The title and the lines of the card of a link between two regions.
pub fn link_words(link: &Interaction, counting: Counting) -> (String, Vec<String>) {
    let title = if link.name.is_empty() {
        "Link".to_owned()
    } else {
        link.name.clone()
    };
    let place = |region: Region| counting.range(region);
    let mut lines = Vec::new();
    match (&link.elsewhere, link.distance()) {
        (Some(contig), _) => lines.push(format!("Other end {contig}:{}", place(link.far))),
        (None, Some(distance)) => {
            lines.push(format!("Ends {} and {}", place(link.near), place(link.far)));
            lines.push(format!("Distance {} bp", grouped(distance)));
        }
        (None, None) => {}
    }
    if let Some(value) = link.value {
        lines.push(format!("Value {}", amount(value)));
    }
    (title, lines)
}

/// A number of a card with three digits after the point, or in powers of ten when it is small.
pub fn amount(value: f64) -> String {
    if value != 0.0 && value.abs() < 0.001 {
        return format!("{value:.2e}");
    }
    let text = format!("{value:.3}");
    text.trim_end_matches('0').trim_end_matches('.').to_owned()
}

/// The title and the line of the card of a signal. They give the value, or the mean with the
/// lowest and the highest value.
pub fn signal_facts(bin: Bin) -> (String, Option<String>) {
    if bin.max - bin.min <= f32::EPSILON * bin.max.abs().max(1.0) {
        return (format!("Value {}", amount(f64::from(bin.max))), None);
    }
    let range = format!(
        "Min {} · Max {}",
        amount(f64::from(bin.min)),
        amount(f64::from(bin.max))
    );
    (format!("Mean {}", amount(bin.mean())), Some(range))
}

/// The fields of a read for its card and its filters. They are MAPQ, the insert size of a pair,
/// and the small tags.
pub fn read_fields(read: &Alignment) -> Vec<Field> {
    let mut found = vec![Field {
        label: "MAPQ".to_owned(),
        value: read.mapq.to_string(),
    }];
    if let Some(mate) = read
        .mate
        .filter(|mate| read.has(PAIRED) && mate.insert != 0)
    {
        found.push(Field {
            label: "Insert size".to_owned(),
            value: mate.insert.unsigned_abs().to_string(),
        });
    }
    found.extend(read.tags.all.iter().map(|(name, value)| Field {
        label: String::from_utf8_lossy(name).into_owned(),
        value: value.clone(),
    }));
    found
}

#[cfg(test)]
mod tests {
    use genie_core::compare::{self, Copies, Found, Outcome};
    use genie_core::consensus::{self, Difference, Place};
    use genie_core::samples::{Arrangement, Group};
    use genie_core::signal::Bin;
    use genie_core::trio::{Sex, Trio};
    use genie_core::variant::{Annotation, Annotations, Call, Impact, Structure, Sv, Variant};
    use genie_core::{Counting, Feature, Region, Strand};

    use super::{
        annotations, call_words, coding, comparison_lines, consensus_lines, facts, feature_words,
        genotype, group_lines, more, row_call, short, signal_facts, trio_lines, variant_words,
    };
    use crate::consensus::Under;

    fn region(start: u64, end: u64) -> Region {
        Region::new(start, end).unwrap()
    }

    /// What a consensus lane shows at base 42 of the contig without a change of the reference.
    fn voted(call: consensus::Call, votes: consensus::Votes) -> Under {
        Under {
            span: region(41, 42),
            place: Some(Place { call, votes }),
            difference: None,
        }
    }

    #[test]
    fn consensus_cards_tell_what_most_reads_have() {
        use consensus::Call;
        let lines = |under: &Under| consensus_lines(under, Some(b'c'), Counting::One);
        let same = voted(Call::Base(b'C'), [0, 14, 0, 0, 0]);
        assert_eq!(lines(&same), ["C, as in the reference · 14 of 14 reads"]);
        assert_eq!(
            consensus_lines(&same, None, Counting::One),
            ["C · 14 of 14 reads"]
        );
        let unsure = voted(Call::Unknown, [7, 0, 6, 0, 1]);
        assert_eq!(
            lines(&unsure),
            [
                "No base is in more than half of the 14 reads",
                "A 7 · G 6 · deletion 1"
            ]
        );
        let few = voted(Call::Unknown, [0, 2, 0, 0, 0]);
        assert_eq!(lines(&few), ["2 reads, too few for a consensus"]);
        let one = voted(Call::Unknown, [0, 1, 0, 0, 0]);
        assert_eq!(lines(&one), ["1 read, too few for a consensus"]);
        let none = Under { place: None, ..one };
        assert_eq!(lines(&none), [""; 0]);
    }

    #[test]
    fn consensus_cards_tell_what_differs_from_the_reference() {
        let changed = |span: Region, bases: &[u8], agree: u32| Difference {
            span,
            bases: bases.to_vec(),
            agree,
            reads: 14,
        };
        let lines = |difference: Difference, place: Option<Place>| {
            let under = Under {
                span: difference.span,
                place,
                difference: Some(difference),
            };
            consensus_lines(&under, Some(b'c'), Counting::One)
        };
        let votes = voted(consensus::Call::Base(b'T'), [0, 1, 0, 13, 0]).place;
        assert_eq!(
            lines(changed(region(41, 42), b"T", 13), votes),
            ["C > T · 13 of 14 reads", "T 13 · C 1"]
        );
        assert_eq!(
            lines(changed(region(41, 44), b"", 12), None),
            ["Deletion of 3 bp · 12 of 14 reads"]
        );
        assert_eq!(
            lines(changed(region(41, 41), b"ACG", 9), None),
            ["Insertion of 3 bp after base 41", "ACG · 9 of 14 reads"]
        );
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
            genotypes: Vec::new(),
            compared: None,
        }
    }

    #[test]
    fn signal_cards_show_the_value_or_the_range() {
        let one = Bin {
            count: 10.0,
            min: 2.5,
            max: 2.5,
            sum: 25.0,
        };
        assert_eq!(signal_facts(one), ("Value 2.5".to_owned(), None));
        let many = Bin {
            count: 4.0,
            min: -1.0,
            max: 7.125,
            sum: 13.0,
        };
        assert_eq!(
            signal_facts(many),
            (
                "Mean 3.25".to_owned(),
                Some("Min -1 · Max 7.125".to_owned())
            )
        );
        let tiny = Bin {
            count: 1.0,
            min: 0.000_25,
            max: 0.000_25,
            sum: 0.000_25,
        };
        assert_eq!(signal_facts(tiny).0, "Value 2.50e-4");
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
        let words = coding(&transcript, Counting::One);
        assert_eq!(words.as_deref(), Some("Coding 10-90"));
        let words = coding(&transcript, Counting::Zero);
        assert_eq!(words.as_deref(), Some("Coding 9-90"));
        let simple = Feature::new("b", region(0, 100), Strand::Forward);
        assert_eq!(coding(&simple, Counting::One), None);
    }

    #[test]
    fn features_have_their_name_facts_and_coding_part() {
        let transcript = Feature::new("BRCA1-201", region(0, 100), Strand::Reverse)
            .with_coding(Some(region(9, 90)));
        let (title, lines) = feature_words(&transcript, Counting::One);
        assert_eq!(title, "BRCA1-201");
        assert_eq!(lines, ["100 bp · reverse strand", "Coding 10-90"]);
        let nameless = Feature::new("", region(0, 5), Strand::Unknown);
        let (title, _) = feature_words(&nameless, Counting::One);
        assert_eq!(title, "Feature");
    }

    #[test]
    fn variants_with_an_id_show_their_change_under_it() {
        let words = |id| variant_words(&site(id), Counting::One);
        assert_eq!(words("rs7"), ("rs7".to_owned(), Some("A > G".to_owned())));
        assert_eq!(words(""), ("A > G".to_owned(), None));
    }

    #[test]
    fn the_other_end_of_a_breakend_counts_as_the_other_positions() {
        let mut breakend = site("");
        breakend.structure = Some(Structure {
            kind: Sv::Breakend,
            length: None,
            mate: Some(("chr2".to_owned(), 321_681)),
            around: [None, None],
            precise: true,
        });
        let words = |counting| variant_words(&breakend, counting).0;
        assert_eq!(words(Counting::One), "Breakend · other end chr2:321,682");
        assert_eq!(words(Counting::Zero), "Breakend · other end chr2:321,681");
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
    fn group_lines_give_the_allele_frequency_of_each_group() {
        let group = |name: &str, first, size| Group {
            name: name.to_owned(),
            first,
            size,
        };
        let arrangement = Arrangement {
            order: vec![0, 2, 1, 3, 4],
            groups: vec![group("AFR", 0, 2), group("EUR", 2, 2), group("SAS", 4, 1)],
            tints: Vec::new(),
        };
        let mut variant = site("rs7");
        variant.calls = vec![
            Call::Het,
            Call::Reference,
            Call::Alternate,
            Call::Het,
            Call::Missing,
        ];
        assert_eq!(
            group_lines(&arrangement, &variant),
            [
                "AFR · AF 0.75 · 4 alleles",
                "EUR · AF 0.25 · 4 alleles",
                "SAS · no calls"
            ]
        );
        // 1/2 has two other alleles. Of ./1, 0/. and ./., only the known alleles count.
        variant.genotypes = vec![
            [Some(1), Some(2)],
            [None, Some(1)],
            [Some(0), Some(0)],
            [Some(0), None],
            [None; 2],
        ];
        assert_eq!(
            group_lines(&arrangement, &variant),
            [
                "AFR · AF 0.5 · 4 alleles",
                "EUR · AF 0.5 · 2 alleles",
                "SAS · no calls"
            ]
        );
        variant.genotypes = Vec::new();
        variant.calls[1] = Call::Half;
        assert_eq!(
            group_lines(&arrangement, &variant)[1],
            "EUR · AF 0.667 · 3 alleles"
        );
        let many = Arrangement {
            order: (0..12).collect(),
            groups: (0..12)
                .map(|index| group(&format!("G{index}"), index, 1))
                .collect(),
            tints: Vec::new(),
        };
        variant.calls = vec![Call::Reference; 12];
        let lines = group_lines(&many, &variant);
        assert_eq!(lines.len(), 11);
        assert_eq!(lines[0], "G0 · AF 0 · 2 alleles");
        assert_eq!(lines[10], "+2 more groups");
        assert_eq!(
            group_lines(&Arrangement::plain(12), &variant),
            [] as [String; 0]
        );
        variant.calls = vec![Call::Het; 1];
        variant.calls.extend(vec![Call::Reference; 999]);
        let rare = Arrangement {
            order: (0..1000).collect(),
            groups: vec![group("ALL", 0, 1000)],
            tints: Vec::new(),
        };
        assert_eq!(
            group_lines(&rare, &variant),
            ["ALL · AF 5.0e-4 · 2,000 alleles"]
        );
    }

    /// The card of a child tells what the calls of its parents say about its call. A row of more
    /// than one sample has no such lines.
    #[test]
    fn trio_lines_tell_the_calls_of_the_parents() {
        let trio = Trio {
            child: 0,
            father: 1,
            mother: 2,
            sex: Sex::Unknown,
        };
        let mut variant = site("rs7");
        variant.calls = vec![Call::Het, Call::Reference, Call::Reference];
        assert_eq!(
            trio_lines(&[trio], &[0], &variant),
            ["De novo: father homozygous reference, mother homozygous reference"]
        );
        variant.calls = vec![Call::Reference, Call::Alternate, Call::Het];
        assert_eq!(
            trio_lines(&[trio], &[0], &variant),
            ["Mendelian error: father homozygous alternate, mother heterozygous"]
        );
        assert_eq!(trio_lines(&[trio], &[1], &variant), [] as [String; 0]);
        assert_eq!(trio_lines(&[trio], &[0, 1], &variant), [] as [String; 0]);
    }

    #[test]
    fn comparison_lines_count_the_copies_of_an_allele_in_both_files() {
        let names = ["kid", "dad", "mum"].map(str::to_owned);
        let difference = |sample, allele, here: (u8, u8), there: (u8, u8)| {
            let copies = |(least, most)| Copies { least, most };
            compare::Difference {
                sample,
                allele,
                here: copies(here),
                there: copies(there),
            }
        };
        let mut variant = site("rs7");
        let lines = |variant: &Variant, members: Option<&[usize]>| {
            comparison_lines(variant, &names, "truth.vcf", members)
        };
        assert_eq!(lines(&variant, None), [""; 0]);
        let mut found = Found {
            outcome: Outcome::Genotype,
            samples: vec![
                difference(0, Some(1), (1, 1), (2, 2)),
                difference(2, Some(1), (0, 0), (0, 1)),
            ],
            others: 0,
        };
        variant.compared = Some(Box::new(found.clone()));
        assert_eq!(
            lines(&variant, None),
            [
                "kid: 1 copy here, 2 copies in truth.vcf",
                "mum: 0 copies here, 0 or 1 copies in truth.vcf"
            ]
        );
        assert_eq!(
            lines(&variant, Some(&[2])),
            ["mum: 0 copies here, 0 or 1 copies in truth.vcf"]
        );
        assert_eq!(lines(&variant, Some(&[1])), [""; 0]);
        variant.alternates.push("T".to_owned());
        found.samples = vec![difference(1, Some(2), (0, 2), (1, 1))];
        found.others = 1;
        variant.compared = Some(Box::new(found.clone()));
        let line = "dad, allele 2: 0 to 2 copies here, 1 copy in truth.vcf";
        assert_eq!(lines(&variant, None), [line, "+1 more sample"]);
        assert_eq!(lines(&variant, Some(&[1])), [line]);
        found.others = 1_200;
        variant.compared = Some(Box::new(found));
        assert_eq!(lines(&variant, None), [line, "+1,200 more samples"]);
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
