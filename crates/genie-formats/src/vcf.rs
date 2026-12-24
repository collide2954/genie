use std::io::{BufRead, Read, Seek, Write};
use std::str::{FromStr, Split};

use genie_core::Region;
use genie_core::haplotag::{Phased, phase_set};
use genie_core::review::{Key, Reviews};
use genie_core::trio::{self, Trio};
use genie_core::variant::{self, Call, Fraction, Reads, Variant};

use crate::annotations::{self, Columns, Layout};
use crate::bgzf::Bgzf;
use crate::features::Entry;
use crate::fields::{self, Field, Rule};
use crate::sv;
use crate::tabix::Index;
use crate::table::Table;
use crate::text::lines;
use crate::{Error, Reason};

const INFO_LIMIT: usize = 400;
const MORE: &str = "…";

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Header {
    pub samples: Vec<String>,
    pub infos: Vec<(String, String)>,
    /// The names and the lengths of the contigs with a `length`.
    pub contigs: Vec<(String, u64)>,
}

/// The short label of the description of each INFO key of a header.
fn labels(infos: &[(String, String)]) -> Vec<String> {
    infos
        .iter()
        .map(|(id, about)| fields::label(about, id))
        .collect()
}

/// The label of the field of the INFO key at a place of the header. It is the short label of its
/// description, or the key when another key has the same label.
fn label_at(at: usize, key: &str, labels: &[String]) -> String {
    let label = &labels[at];
    let shared = labels
        .iter()
        .enumerate()
        .any(|(other, text)| other != at && text == label);
    if shared {
        key.to_owned()
    } else {
        label.clone()
    }
}

/// The rules of a filter with the labels of the fields of a variant file. A rule that names an
/// INFO key, as `EUR_AF`, takes the label of the field of that key.
pub fn labeled_rules(rules: &[Rule], infos: &[(String, String)]) -> Vec<Rule> {
    rules
        .iter()
        .map(|rule| match info_label(&rule.label, infos) {
            Some(label) => Rule {
                label,
                test: rule.test.clone(),
            },
            None => rule.clone(),
        })
        .collect()
}

/// The INFO keys of the fields with some names. A name is the label of a field or the key itself.
pub fn info_keys(names: &[&str], infos: &[(String, String)]) -> Vec<String> {
    if names.is_empty() {
        return Vec::new();
    }
    let labels = labels(infos);
    let named = |name: &&str| {
        let own = |(at, (id, _)): &(usize, &(String, String))| {
            id == name || (labels[*at] == **name && label_at(*at, id, &labels) == **name)
        };
        let found = infos.iter().enumerate().find(own);
        found.map_or_else(|| (*name).to_owned(), |(_, (id, _))| id.clone())
    };
    names.iter().map(named).collect()
}

/// The label of the field of an INFO key, as `fields` gives it, or nothing for a key that the
/// header does not have.
pub fn info_label(key: &str, infos: &[(String, String)]) -> Option<String> {
    let at = infos.iter().position(|(id, _)| id == key)?;
    Some(label_at(at, key, &labels(infos)))
}

pub fn fields(info: &str, infos: &[(String, String)]) -> Vec<Field> {
    let labels = labels(infos);
    let label_of = |key: &str| {
        infos
            .iter()
            .position(|(id, _)| id == key)
            .map_or_else(|| key.to_owned(), |at| label_at(at, key, &labels))
    };
    let mut found = Vec::new();
    for entry in info.split(';') {
        if entry == MORE {
            found.push(Field {
                label: "More INFO".to_owned(),
                value: format!("Cut at {INFO_LIMIT} characters"),
            });
            continue;
        }
        let (key, value) = entry.split_once('=').unwrap_or((entry, "yes"));
        if matches!(key, "" | ".") || !fields::shown(value) {
            continue;
        }
        found.push(Field {
            label: label_of(key),
            value: fields::plain(value),
        });
    }
    found
}

/// The quality and the filter of a variant. They are the first fields of its card.
pub fn site_fields(variant: &Variant) -> Vec<Field> {
    let mut found = Vec::new();
    if let Some(quality) = variant.quality {
        found.push(Field {
            label: "Quality".to_owned(),
            value: quality.to_string(),
        });
    }
    if fields::shown(&variant.filter) {
        found.push(Field {
            label: "Filter".to_owned(),
            value: variant.filter.clone(),
        });
    }
    found
}

/// The fields of the annotations and of the INFO column of a variant. They are the last fields of
/// its card.
pub fn info_fields(variant: &Variant, infos: &[(String, String)]) -> Vec<Field> {
    let mut found: Vec<Field> = variant
        .annotations
        .fields
        .iter()
        .map(|(label, value)| Field {
            label: label.clone(),
            value: value.clone(),
        })
        .collect();
    found.extend(fields(&variant.info, infos));
    found
}

/// The label of the field that tells the inheritance of a variant in the trios of its samples.
pub const INHERITANCE: &str = "Inheritance";

/// The fields of a variant for its card and its filter. They are the fields of its site, its
/// inheritance in the trios of its samples, and its INFO fields.
pub fn variant_fields(variant: &Variant, infos: &[(String, String)], trios: &[Trio]) -> Vec<Field> {
    let mut found = site_fields(variant);
    let biallelic = variant.alternates.len() <= 1;
    let inheritance = trio::words(&variant.calls, trios, biallelic);
    if !inheritance.is_empty() {
        found.push(Field {
            label: INHERITANCE.to_owned(),
            value: inheritance.join(", "),
        });
    }
    found.extend(info_fields(variant, infos));
    found
}

/// The fields of the INFO keys that a page names, in the order of the keys. A key that the INFO
/// column does not have, or that has no value, gives no field.
pub fn named_fields(info: &str, infos: &[(String, String)], keys: &[String]) -> Vec<Field> {
    let entries: Vec<(&str, &str)> = info
        .split(';')
        .map(|entry| entry.split_once('=').unwrap_or((entry, "yes")))
        .collect();
    keys.iter()
        .filter_map(|key| {
            let (_, value) = entries.iter().find(|(name, _)| name == key)?;
            fields::shown(value).then(|| Field {
                label: info_label(key, infos).unwrap_or_else(|| key.clone()),
                value: fields::plain(value),
            })
        })
        .collect()
}
/// The name and the length of the contig of a header line, as `##contig=<ID=chr1,length=100>`.
fn contig_line(line: &str) -> Option<(String, u64)> {
    let body = line.strip_prefix("##contig=<")?;
    let value = |key: &str| {
        let mut entries = body.split([',', '>']);
        entries.find_map(|entry| entry.strip_prefix(key)?.strip_prefix('='))
    };
    Some((value("ID")?.to_owned(), value("length")?.parse().ok()?))
}

fn info_line(line: &str) -> Option<(String, String)> {
    let body = line.strip_prefix("##INFO=<")?;
    let id = body
        .strip_prefix("ID=")
        .or_else(|| body.split_once(",ID=").map(|(_, rest)| rest))?;
    let id = id.split([',', '>']).next()?.to_owned();
    let about = body
        .split_once("Description=\"")
        .map_or_else(String::new, |(_, rest)| quoted(rest));
    Some((id, about))
}

fn quoted(text: &str) -> String {
    let mut found = String::new();
    let mut characters = text.chars();
    while let Some(character) = characters.next() {
        match character {
            '\\' => found.extend(characters.next()),
            '"' => break,
            _ => found.push(character),
        }
    }
    found
}

pub fn header(mut reader: impl BufRead) -> Result<Header, Error> {
    let mut bytes = Vec::new();
    let mut found = Header::default();
    loop {
        bytes.clear();
        if reader.read_until(b'\n', &mut bytes)? == 0 {
            return Ok(found);
        }
        let text = String::from_utf8_lossy(&bytes);
        let line = text.trim_end_matches(['\n', '\r']);
        if line.starts_with("##") {
            found.infos.extend(info_line(line));
            found.contigs.extend(contig_line(line));
            continue;
        }
        if let Some(columns) = line.strip_prefix('#') {
            found.samples = columns.split('\t').skip(9).map(str::to_owned).collect();
        }
        return Ok(found);
    }
}

/// The contig and the variant of a record. The annotations of the `layouts` leave the INFO and
/// go into the variant.
pub fn parse<'a>(line: &'a str, layouts: &[Layout]) -> Result<Option<(&'a str, Variant)>, Reason> {
    if line.is_empty() || line.starts_with('#') {
        return Ok(None);
    }
    let mut fields = line.split('\t');
    let contig = field(&mut fields)?;
    let position: u64 = field(&mut fields)?.parse().map_err(|_| Reason::BadNumber)?;
    let id = field(&mut fields)?;
    let reference = field(&mut fields)?;
    let alternates = field(&mut fields)?;
    let quality = match field(&mut fields)? {
        "." => None,
        text => Some(
            text.parse::<f32>()
                .ok()
                .filter(|quality| quality.is_finite())
                .ok_or(Reason::BadNumber)?,
        ),
    };
    let filter = field(&mut fields)?;
    let info = field(&mut fields)?;
    let (calls, genotypes) = match fields.next() {
        Some(format) => {
            let at = format.split(':').position(|key| key == "GT");
            let texts = fields.map(|sample| {
                let text = at.and_then(|at| sample.split(':').nth(at));
                text.unwrap_or_default()
            });
            variant::genotypes(texts, alternates.contains(','))
        }
        None => (Vec::new(), Vec::new()),
    };
    let start = position.saturating_sub(1);
    let first = alternates.split(',').next().unwrap_or_default();
    let span = if sv::is_breakend(first, info) {
        Region::between(start, start + (reference.len() as u64).max(1))
    } else {
        extent(start, reference, info)
    };
    let (annotations, kept) = annotations::split(info, layouts);
    Ok(Some((
        contig,
        Variant {
            id: if id == "." {
                String::new()
            } else {
                id.to_owned()
            },
            span,
            reference: reference.to_owned(),
            alternates: alternates.split(',').map(str::to_owned).collect(),
            quality,
            filter: filter.to_owned(),
            info: kept.into_owned(),
            annotations,
            structure: sv::structure(reference, first, info, span),
            calls,
            genotypes,
            compared: None,
        },
    )))
}

/// The variants of a region, through the index of the file. A long INFO keeps its start and the
/// fields of the `keys`, as `shortened` gives it.
pub fn query<R: Read + Seek>(
    index: &Index,
    reader: &mut Bgzf<R>,
    contig: &str,
    region: Region,
    (layouts, keys): (&[Layout], &[String]),
) -> Result<Vec<Variant>, Error> {
    let mut variants = Vec::new();
    index.query(reader, contig, region, |line| {
        if let Some((_, variant)) = parse(line, layouts).map_err(Error::Invalid)? {
            variants.push(short(variant, keys));
        }
        Ok(())
    })?;
    Ok(variants)
}

/// The contig of a record and the B-allele frequency of one of its samples. The frequency comes
/// from the GT of the sample and its AD, DP, VAF, AF or BAF values. Nothing for a header line,
/// for a record without the sample, or for a site that gives no fraction.
pub fn fraction(line: &str, sample: usize) -> Option<(&str, Fraction)> {
    let mut fields = line.split('\t');
    let contig = fields
        .next()
        .filter(|contig| !contig.is_empty() && !contig.starts_with('#'))?;
    let position: u64 = fields.next()?.parse().ok()?;
    let format = fields.nth(6)?;
    let values = fields.nth(sample)?;
    let mut call = Call::Missing;
    let mut reads = Reads::default();
    for (key, value) in format.split(':').zip(values.split(':')) {
        match key {
            "GT" => call = Call::parse(value),
            "AD" => reads.alleles = numbers(value),
            "DP" => reads.depth = value.parse().ok(),
            "VAF" | "AF" | "BAF" if reads.fractions.is_empty() => reads.fractions = numbers(value),
            _ => {}
        }
    }
    let fraction = Fraction::new(position.saturating_sub(1), call, &reads)?;
    Some((contig, fraction))
}

/// The numbers of a list of values, with nothing for a missing value.
fn numbers<T: FromStr>(value: &str) -> Vec<Option<T>> {
    value.split(',').map(|item| item.parse().ok()).collect()
}

/// The B-allele frequencies of a sample in a region, through the index of the file.
pub fn fractions<R: Read + Seek>(
    index: &Index,
    reader: &mut Bgzf<R>,
    (contig, region): (&str, Region),
    sample: usize,
) -> Result<Vec<Fraction>, Error> {
    let mut found = Vec::new();
    index.query(reader, contig, region, |line| {
        found.extend(fraction(line, sample).map(|(_, fraction)| fraction));
        Ok(())
    })?;
    Ok(found)
}

/// The B-allele frequencies of a sample in all of a file without an index.
pub fn read_fractions(reader: impl BufRead, sample: usize) -> Result<Table<Fraction>, Error> {
    let mut rows = Vec::new();
    lines(reader, |_, line| {
        if let Some((contig, fraction)) = fraction(line, sample) {
            let span = Region::between(fraction.position, fraction.position + 1);
            rows.push((contig.to_owned(), span, fraction));
        }
        Ok(())
    })?;
    Ok(Table::new(rows))
}

/// The contig of a record and the phased heterozygous SNV of one of its samples. The SNV has the
/// base of each haplotype from a GT with | and the phase set from PS. Nothing for a record
/// without the sample, for a call that is not phased or not heterozygous, or for alleles that
/// are not one base.
pub fn phased(line: &str, sample: usize) -> Option<(&str, Phased)> {
    let mut fields = line.split('\t');
    let contig = fields
        .next()
        .filter(|contig| !contig.is_empty() && !contig.starts_with('#'))?;
    let position: u64 = fields.next()?.parse().ok()?;
    let reference = fields.nth(1)?;
    let alternates = fields.next()?;
    let format = fields.nth(3)?;
    let values = fields.nth(sample)?;
    let mut genotype = None;
    let mut set = 0;
    for (key, value) in format.split(':').zip(values.split(':')) {
        match key {
            "GT" => genotype = Some(value),
            "PS" => set = phase_set(value),
            _ => {}
        }
    }
    let (first, second) = genotype?.split_once('|')?;
    let allele = |text: &str| -> Option<u8> {
        let index: usize = text.parse().ok()?;
        let allele = match index {
            0 => reference,
            _ => alternates.split(',').nth(index - 1)?,
        };
        let base = allele.as_bytes().first()?.to_ascii_uppercase();
        (allele.len() == 1 && b"ACGT".contains(&base)).then_some(base)
    };
    let bases = [allele(first)?, allele(second)?];
    (bases[0] != bases[1]).then_some((
        contig,
        Phased {
            position: position.saturating_sub(1),
            bases,
            set,
        },
    ))
}

/// The phased heterozygous SNVs of a sample in a region, through the index of the file.
pub fn phased_sites<R: Read + Seek>(
    index: &Index,
    reader: &mut Bgzf<R>,
    (contig, region): (&str, Region),
    sample: usize,
) -> Result<Vec<Phased>, Error> {
    let mut found = Vec::new();
    index.query(reader, contig, region, |line| {
        found.extend(phased(line, sample).map(|(_, site)| site));
        Ok(())
    })?;
    Ok(found)
}

/// The phased heterozygous SNVs of a sample in all of a file without an index.
pub fn read_phased(reader: impl BufRead, sample: usize) -> Result<Table<Phased>, Error> {
    let mut rows = Vec::new();
    lines(reader, |_, line| {
        if let Some((contig, site)) = phased(line, sample) {
            let span = Region::between(site.position, site.position + 1);
            rows.push((contig.to_owned(), span, site));
        }
        Ok(())
    })?;
    Ok(Table::new(rows))
}

/// The INFO field of the verdict of a variant in a reviewed copy.
pub const REVIEW: &str = "REVIEW";
/// The INFO field of the note of a variant in a reviewed copy.
pub const REVIEW_NOTE: &str = "REVIEW_NOTE";
const REVIEW_LINES: [&str; 2] = [
    "##INFO=<ID=REVIEW,Number=1,Type=String,Description=\"Review mark from genie: true, false or \
     unsure\">",
    "##INFO=<ID=REVIEW_NOTE,Number=1,Type=String,Description=\"Review note from genie\">",
];

/// Writes a copy of a VCF file with the review of its variants. The header gets INFO lines for
/// `REVIEW` and `REVIEW_NOTE` before the line of the columns. Each marked record gets its verdict
/// and its note in its INFO, in place of the ones that it had. Gives the number of the marked
/// records.
pub fn reviewed(
    reader: impl BufRead,
    mut writer: impl Write,
    reviews: &Reviews,
) -> Result<usize, Error> {
    let mut marked = 0;
    lines(reader, |_, line| {
        let old = [REVIEW, REVIEW_NOTE]
            .iter()
            .any(|id| line.starts_with(&format!("##INFO=<ID={id},")));
        if old {
            return Ok(());
        }
        if line.starts_with("#CHROM") {
            for header in REVIEW_LINES {
                writeln!(writer, "{header}")?;
            }
        }
        let mut fields: Vec<&str> = line.split('\t').collect();
        let review = fields.get(..8).and_then(|columns| {
            let position = columns[1].parse::<u64>().ok().filter(|at| *at > 0)?;
            reviews.get(&Key {
                contig: columns[0].to_owned(),
                position: position - 1,
                reference: columns[3].to_owned(),
                alternates: columns[4].to_owned(),
            })
        });
        if line.starts_with('#') || fields.len() < 8 {
            writeln!(writer, "{line}")?;
            return Ok(());
        }
        let mut entries: Vec<String> = fields[7]
            .split(';')
            .filter(|entry| {
                let key = entry.split('=').next().unwrap_or_default();
                !matches!(key, "" | "." | REVIEW | REVIEW_NOTE)
            })
            .map(str::to_owned)
            .collect();
        if let Some(review) = review {
            marked += 1;
            entries.push(format!("{REVIEW}={}", review.verdict.word()));
            let note = review.note.trim();
            if !note.is_empty() {
                entries.push(format!("{REVIEW_NOTE}={}", encoded(note)));
            }
        }
        let info = if entries.is_empty() {
            ".".to_owned()
        } else {
            entries.join(";")
        };
        fields[7] = &info;
        writeln!(writer, "{}", fields.join("\t"))?;
        Ok(())
    })?;
    writer.flush()?;
    Ok(marked)
}

/// A text with the percent encoding of VCF for the characters that an INFO value cannot hold.
fn encoded(text: &str) -> String {
    let mut found = String::with_capacity(text.len());
    for character in text.chars() {
        match character {
            '%' => found.push_str("%25"),
            ';' => found.push_str("%3B"),
            '=' => found.push_str("%3D"),
            ',' => found.push_str("%2C"),
            ':' => found.push_str("%3A"),
            ' ' => found.push_str("%20"),
            '\t' => found.push_str("%09"),
            '\n' => found.push_str("%0A"),
            '\r' => found.push_str("%0D"),
            other => found.push(other),
        }
    }
    found
}

pub fn read_table(reader: impl BufRead) -> Result<(Header, Table<Variant>), Error> {
    let mut header = Header::default();
    let mut layouts = None;
    let mut rows = Vec::new();
    lines(reader, |number, line| {
        if line.starts_with("##") {
            header.infos.extend(info_line(line));
            header.contigs.extend(contig_line(line));
            return Ok(());
        }
        if line.starts_with('#') {
            header.samples = line.split('\t').skip(9).map(str::to_owned).collect();
            return Ok(());
        }
        let layouts = layouts.get_or_insert_with(|| annotations::layouts(&header.infos));
        let parsed = parse(line, layouts).map_err(|reason| Error::Format {
            line: number,
            reason,
        })?;
        if let Some((contig, variant)) = parsed {
            rows.push((contig.to_owned(), variant.span, variant));
        }
        Ok(())
    })?;
    Ok((header, Table::new(rows)))
}

pub fn names(reader: impl BufRead) -> Result<Vec<Entry>, Error> {
    let mut entries = Vec::new();
    lines(reader, |_, line| {
        if line.starts_with('#') {
            return Ok(());
        }
        let mut fields = line.split('\t');
        let (Some(contig), Some(position), Some(ids), Some(reference)) =
            (fields.next(), fields.next(), fields.next(), fields.next())
        else {
            return Ok(());
        };
        let Ok(position) = position.parse::<u64>() else {
            return Ok(());
        };
        let start = position.saturating_sub(1);
        let span = Region::between(start, start + (reference.len() as u64).max(1));
        for id in ids.split(';').filter(|id| !id.is_empty() && *id != ".") {
            entries.push(Entry {
                name: id.to_owned(),
                contig: contig.to_owned(),
                span,
            });
        }
        Ok(())
    })?;
    Ok(entries)
}

pub(crate) fn extent(start: u64, reference: &str, info: &str) -> Region {
    let end = info
        .split(';')
        .find_map(|entry| entry.strip_prefix("END="))
        .and_then(|value| value.parse::<u64>().ok());
    let end = match end {
        Some(end) if end > start => end,
        Some(_) => start + 1,
        None => start + (reference.len() as u64).max(1),
    };
    Region::between(start, end)
}

/// The INFO key for the number of the annotations that a written file does not have.
const OTHERS: &str = "OTHER_ANNOTATIONS";

/// Writes variants of a contig as a VCF file, with the samples and the INFO fields of their file.
/// The file has what genie keeps. These are the genotypes of the samples without their phase, the
/// start of a long INFO text, and the most severe annotations.
pub fn write(
    mut writer: impl Write,
    (samples, infos): (&[String], &[(String, String)]),
    contig: &str,
    variants: &[&Variant],
) -> std::io::Result<()> {
    let layouts = annotations::layouts(infos);
    let annotated = |id: &str| layouts.iter().any(|layout| layout.id() == id);
    writeln!(writer, "##fileformat=VCFv4.2")?;
    for (id, about) in infos.iter().filter(|(id, _)| !annotated(id)) {
        let about = about.replace('\\', "\\\\").replace('"', "\\\"");
        writeln!(
            writer,
            "##INFO=<ID={id},Number=.,Type=String,Description=\"{about}\">"
        )?;
    }
    let mut noted = variants.iter().map(|variant| &variant.annotations);
    let columns = Columns::of(infos, noted.clone());
    if let Some(columns) = &columns {
        writeln!(writer, "{}", columns.line())?;
    }
    if noted.any(|annotations| annotations.others > 0) {
        writeln!(
            writer,
            "##INFO=<ID={OTHERS},Number=1,Type=Integer,Description=\"The number of the other \
             annotations\">"
        )?;
    }
    write!(writer, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")?;
    if !samples.is_empty() {
        write!(writer, "\tFORMAT\t{}", samples.join("\t"))?;
    }
    writeln!(writer)?;
    for variant in variants {
        let quality = variant.quality.map(|quality| quality.to_string());
        write!(
            writer,
            "{contig}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            variant.span.start() + 1,
            or_dot(&variant.id),
            variant.reference,
            or_dot(&variant.alternates.join(",")),
            or_dot(&quality.unwrap_or_default()),
            or_dot(&variant.filter),
            or_dot(&info_text(variant, columns.as_ref())),
        )?;
        if !samples.is_empty() {
            write!(writer, "\tGT")?;
        }
        for sample in 0..samples.len() {
            if let Some(&[first, second]) = variant.genotypes.get(sample) {
                let number = |allele: Option<u8>| {
                    allele.map_or_else(|| ".".to_owned(), |allele| allele.to_string())
                };
                write!(writer, "\t{}/{}", number(first), number(second))?;
                continue;
            }
            let call = match variant.calls.get(sample) {
                None | Some(Call::Missing) => "./.",
                Some(Call::Reference) => "0/0",
                Some(Call::Half) => "./1",
                Some(Call::Het) => "0/1",
                Some(Call::Alternate) => "1/1",
            };
            write!(writer, "\t{call}")?;
        }
        writeln!(writer)?;
    }
    writer.flush()
}

/// A text of a column, or the dot of an empty column.
fn or_dot(text: &str) -> &str {
    if text.is_empty() { "." } else { text }
}

/// The INFO text of a variant in a written file. For a long text, of which genie keeps only the
/// start, it begins with the type and the end of a structural variant.
fn info_text(variant: &Variant, columns: Option<&Columns>) -> String {
    let own = variant.info.split(';');
    let own: Vec<&str> = own.filter(|entry| !matches!(*entry, "" | ".")).collect();
    let mut entries = Vec::new();
    if own.last() == Some(&MORE) {
        let key = |entry: &str| entry.split('=').next().map(str::to_owned);
        let lost = |entry: &String| own.iter().all(|one| key(one) != key(entry));
        entries.extend(sv::entries(variant).into_iter().filter(lost));
    }
    entries.extend(columns.and_then(|columns| columns.entry(&variant.annotations)));
    if variant.annotations.others > 0 {
        entries.push(format!("{OTHERS}={}", variant.annotations.others));
    }
    entries.extend(own.into_iter().map(str::to_owned));
    entries.join(";")
}

fn field<'a>(fields: &mut Split<'a, char>) -> Result<&'a str, Reason> {
    fields.next().ok_or(Reason::MissingField)
}

/// The INFO text that a view keeps of a variant. It is the start of a long text, up to 400
/// characters, and the fields of some keys, which can be the ones of a filter. A mark at the end
/// tells that the text had more.
pub fn shortened(info: &str, keys: &[String]) -> String {
    if info.len() <= INFO_LIMIT {
        return info.to_owned();
    }
    let named = |entry: &str| {
        let key = entry.split('=').next().unwrap_or(entry);
        keys.iter().any(|one| one == key)
    };
    let start = &info.as_bytes()[..INFO_LIMIT];
    let first = info.split(';').next().unwrap_or_default();
    let end = match start.iter().rposition(|byte| *byte == b';') {
        Some(at) => at,
        None if named(first) => first.len(),
        None => (0..=INFO_LIMIT)
            .rfind(|at| info.is_char_boundary(*at))
            .unwrap_or(0),
    };
    let mut text = info[..end].to_owned();
    for entry in info[end..].split(';').skip(1).filter(|entry| named(entry)) {
        text.push(';');
        text.push_str(entry);
    }
    text.push(';');
    text.push_str(MORE);
    text
}

/// A variant with the INFO text that a view keeps, as `shortened` gives it.
pub fn short(variant: Variant, keys: &[String]) -> Variant {
    if variant.info.len() <= INFO_LIMIT {
        return variant;
    }
    let info = shortened(&variant.info, keys);
    Variant { info, ..variant }
}

/// True for a variant whose INFO text is not whole.
pub fn is_short(variant: &Variant) -> bool {
    variant.info.ends_with(MORE)
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;

    use genie_core::Region;
    use genie_core::trio::{Sex, Trio};
    use genie_core::variant::{Call, Sv, Variant};

    use super::{
        extent, fields, fraction, fractions, header, info_fields, info_keys, info_label, is_short,
        named_fields, names, parse, phased, phased_sites, query, read_fractions, read_phased,
        read_table, reviewed, short, shortened, site_fields, variant_fields,
    };
    use crate::bgzf::Bgzf;
    use crate::bgzf::tests::{block, file};
    use crate::fields::Field;
    use crate::tabix::tests::{Bins, VCF, index};
    use crate::{Error, Reason};

    #[test]
    fn parses_sites_with_genotypes() {
        let line = "chr1\t100\trs1\tA\tG,T\t50.5\tPASS\tDP=10;AF=0.5\tDP:GT\t12:0/1\t9:1/1\t0:./.";
        let (contig, variant) = parse(line, &[]).unwrap().unwrap();
        assert_eq!(contig, "chr1");
        assert_eq!(variant.span, Region::between(99, 100));
        assert_eq!(variant.id, "rs1");
        assert_eq!(variant.reference, "A");
        assert_eq!(variant.alternates, ["G", "T"]);
        assert_eq!(variant.quality, Some(50.5));
        assert_eq!(variant.filter, "PASS");
        assert_eq!(variant.info, "DP=10;AF=0.5");
        assert_eq!(variant.calls, [Call::Het, Call::Alternate, Call::Missing]);
        assert_eq!(
            variant.genotypes,
            [[Some(0), Some(1)], [Some(1); 2], [None; 2]]
        );
        let line = "chr1\t100\trs1\tA\tG\t50.5\tPASS\t.\tDP:GT\t12:0/1\t9";
        let (_, variant) = parse(line, &[]).unwrap().unwrap();
        assert_eq!(variant.calls, [Call::Het, Call::Missing]);
        assert_eq!(variant.genotypes.len(), 0);
    }

    /// The fields of a variant start with the fields of its site. The inheritance in trios comes
    /// after them, and the INFO fields come last.
    #[test]
    fn variant_fields_tell_the_inheritance_in_trios() {
        let infos = [("AF".to_owned(), "Allele frequency".to_owned())];
        let line = "chr1\t100\trs1\tA\tG\t50\tPASS\tAF=0.5\tGT\t0/1\t0/0\t0/0";
        let (_, variant) = parse(line, &[]).unwrap().unwrap();
        let trio = Trio {
            child: 0,
            father: 1,
            mother: 2,
            sex: Sex::Unknown,
        };
        let found: Vec<(String, String)> = variant_fields(&variant, &infos, &[trio])
            .into_iter()
            .map(|field| (field.label, field.value))
            .collect();
        let expected = [
            ("Quality", "50"),
            ("Filter", "PASS"),
            ("Inheritance", "Mendelian error, De novo"),
            ("Allele frequency", "0.5"),
        ]
        .map(|(label, value)| (label.to_owned(), value.to_owned()));
        assert_eq!(found, expected);
        assert_eq!(variant_fields(&variant, &infos, &[]).len(), 3);
    }

    #[test]
    fn sites_without_samples_or_values() {
        let (_, variant) = parse("chr2\t5\t.\tC\tT\t.\t.\t.", &[]).unwrap().unwrap();
        assert_eq!(variant.id, "");
        assert_eq!(variant.quality, None);
        assert_eq!(variant.calls, []);
    }

    #[test]
    fn deletions_and_symbolic_alleles_span_their_length() {
        assert_eq!(extent(9, "ACGT", "."), Region::between(9, 13));
        assert_eq!(
            extent(9, "A", "SVTYPE=DEL;END=500"),
            Region::between(9, 500)
        );
        assert_eq!(extent(9, "A", "END=3"), Region::between(9, 10));
        let (_, variant) = parse("chr1\t10\t.\tA\t<DEL>\t.\t.\tEND=500", &[])
            .unwrap()
            .unwrap();
        assert_eq!(variant.span, Region::between(9, 500));
        let structure = variant.structure.unwrap();
        assert_eq!(
            (structure.kind, structure.length),
            (Sv::Deletion, Some(490))
        );
    }

    #[test]
    fn breakends_span_one_base_whatever_their_end() {
        let other = "chr21\t20142765\tb1\tN\t<BND>\t.\tPASS\tSVTYPE=BND;CHR2=chrX;END=46396555";
        let (_, variant) = parse(other, &[]).unwrap().unwrap();
        assert_eq!(variant.span, Region::between(20_142_764, 20_142_765));
        let bracket = "chr1\t100\tb2\tG\tG]chr2:500]\t.\tPASS\tSVTYPE=BND;END=900";
        let (_, variant) = parse(bracket, &[]).unwrap().unwrap();
        assert_eq!(variant.span, Region::between(99, 100));
    }

    #[test]
    fn skips_headers_and_reports_bad_lines() {
        assert_eq!(parse("#CHROM\tPOS", &[]), Ok(None));
        assert_eq!(parse("", &[]), Ok(None));
        assert_eq!(
            parse("chr1\tx\t.\tA\tG\t.\t.\t.", &[]),
            Err(Reason::BadNumber)
        );
        for quality in ["low", "nan", "NaN", "inf", "-infinity"] {
            let line = format!("chr1\t10\t.\tA\tG\t{quality}\t.\t.");
            assert_eq!(parse(&line, &[]), Err(Reason::BadNumber), "{quality}");
        }
        assert_eq!(parse("chr1\t10\t.\tA", &[]), Err(Reason::MissingField));
    }

    #[test]
    fn annotations_leave_the_info_and_go_into_the_variant() {
        let csq = "C|intron_variant|MODIFIER|GENEB,".repeat(30);
        let text = format!(
            "##fileformat=VCFv4.2\n\
             ##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from \
             Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             chr1\t10\t.\tT\tC\t.\tPASS\tDP=4;CSQ={csq}C|stop_gained|HIGH|GENEA;AF=0.5\n"
        );
        let (header, table) = read_table(Cursor::new(text.as_bytes())).unwrap();
        let found = table.query("chr1", Region::between(0, 100));
        let variant = &found[0];
        assert_eq!(variant.info, "DP=4;AF=0.5");
        let first = &variant.annotations.first;
        assert_eq!((first[0].gene.as_str(), first.len()), ("GENEA", 3));
        assert_eq!(variant.annotations.others, 28);
        let layouts = crate::annotations::layouts(&header.infos);
        let line = text.lines().last().unwrap();
        let (_, parsed) = parse(line, &layouts).unwrap().unwrap();
        assert_eq!(&parsed, variant);
        let (_, bare) = parse(line, &[]).unwrap().unwrap();
        assert_eq!(shortened(&bare.info, &[]), "DP=4;…");
        assert_eq!(bare.annotations.first, []);
    }

    #[test]
    fn long_info_is_cut_at_a_field() {
        let info = (0..200)
            .map(|index| format!("K{index}=1"))
            .collect::<Vec<_>>()
            .join(";");
        let line = format!("chr1\t10\t.\tA\tG\t.\t.\t{info}");
        let (_, whole) = parse(&line, &[]).unwrap().unwrap();
        assert_eq!(whole.info, info);
        assert!(!is_short(&whole));
        let variant = short(whole.clone(), &[]);
        assert!(is_short(&variant));
        assert_eq!(
            Variant {
                info: info.clone(),
                ..variant.clone()
            },
            whole
        );
        let kept = variant.info.strip_suffix(";…").unwrap();
        assert!(kept.len() <= 400, "{}", kept.len());
        assert!(kept.ends_with('1'), "{kept}");
        assert!(kept.starts_with("K0=1;K1=1"));
        let shown = pairs(fields(&variant.info, &[]));
        assert_eq!(
            shown.last().unwrap(),
            &("More INFO".to_owned(), "Cut at 400 characters".to_owned())
        );
    }

    /// A filter needs the value of its field in each variant, wherever the field is in the INFO.
    /// The fields of its keys stay after the start of a long text.
    #[test]
    fn a_short_info_keeps_the_fields_of_its_keys() {
        let keys = |names: &[&str]| -> Vec<String> {
            names.iter().map(|name| (*name).to_owned()).collect()
        };
        let long = "x".repeat(390);
        let info = format!("DP=9;NOTE={long};AF_EUR=0.02;DB;AF=0.5");
        assert_eq!(shortened(&info, &[]), "DP=9;…");
        let wanted = keys(&["AF", "DP", "DB", "GONE"]);
        assert_eq!(shortened(&info, &wanted), "DP=9;DB;AF=0.5;…");
        let note = shortened(&info, &keys(&["NOTE"]));
        assert_eq!(note, format!("DP=9;NOTE={long};…"));

        // The first entry can be longer than the limit.
        let info = format!("NOTE={long}é{long};AF=0.5");
        let cut = shortened(&info, &keys(&["AF"]));
        assert_eq!(cut, format!("NOTE={long}é{};AF=0.5;…", "x".repeat(3)));
        let whole = shortened(&info, &keys(&["NOTE"]));
        assert_eq!(whole, format!("NOTE={long}é{long};…"));
        let info = format!("NOTE={long}xxxxé");
        assert_eq!(shortened(&info, &[]), format!("NOTE={long}xxxx;…"));

        // A text at the limit is whole, and one more character makes it long.
        let info = format!("{};B", "x".repeat(398));
        assert_eq!(info.len(), 400);
        assert_eq!(shortened(&info, &[]), info);
        let cut = shortened(&format!("{info}C"), &[]);
        assert_eq!(cut, format!("{};…", "x".repeat(398)));
    }

    /// A rule of a filter names the label of a field. Two keys with the same label have their
    /// keys as labels.
    #[test]
    fn fields_have_their_info_keys() {
        let infos = owned(&[
            ("DP", "Total depth"),
            ("AF_EUR", "Frequency in Europe"),
            ("AF_X", "Frequency in Europe"),
        ]);
        let label = info_label("DP", &infos).unwrap();
        let names = [label.as_str(), "AF_X", "AF_EUR", "Impact", "DP"];
        assert_eq!(
            info_keys(&names, &infos),
            ["DP", "AF_X", "AF_EUR", "Impact", "DP"]
        );
        let same = crate::fields::label("Frequency in Europe", "AF_EUR");
        assert_eq!(info_keys(&[same.as_str()], &infos), [same.as_str()]);
        assert_eq!(info_keys(&[], &infos), [] as [String; 0]);
    }

    fn owned(pairs: &[(&str, &str)]) -> Vec<(String, String)> {
        pairs
            .iter()
            .map(|(label, value)| ((*label).to_owned(), (*value).to_owned()))
            .collect()
    }

    /// The card of a variant shows its quality and filter, then the fields of its annotations and
    /// its INFO column. A page can name the INFO keys that its cards show.
    #[test]
    fn variants_give_their_site_info_and_named_fields() {
        let line = "chr1\t100\trs1\tA\tG\t50.5\tq10\tDP=14;AF=0.5;DB;XX=.";
        let (_, mut variant) = parse(line, &[]).unwrap().unwrap();
        variant.annotations.fields = vec![("Impact".to_owned(), "HIGH".to_owned())];
        let infos = vec![
            ("DP".to_owned(), "Total depth".to_owned()),
            ("AF".to_owned(), "Allele frequency".to_owned()),
        ];
        assert_eq!(
            pairs(site_fields(&variant)),
            owned(&[("Quality", "50.5"), ("Filter", "q10")])
        );
        assert_eq!(
            pairs(info_fields(&variant, &infos)),
            owned(&[
                ("Impact", "HIGH"),
                ("Total depth", "14"),
                ("Allele frequency", "0.5"),
                ("DB", "yes"),
            ])
        );
        let keys = ["AF", "YY", "XX", "DB", "DP"].map(str::to_owned);
        assert_eq!(
            pairs(named_fields(&variant.info, &infos, &keys)),
            owned(&[
                ("Allele frequency", "0.5"),
                ("DB", "yes"),
                ("Total depth", "14")
            ])
        );
        variant.quality = None;
        variant.filter = ".".to_owned();
        assert_eq!(site_fields(&variant), []);
    }
    fn pairs(fields: Vec<Field>) -> Vec<(String, String)> {
        fields
            .into_iter()
            .map(|field| (field.label, field.value))
            .collect()
    }

    const INFOS: &str = "##fileformat=VCFv4.2\n\
        ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total depth, all samples\">\n\
        ##INFO=<ID=DB,Number=0,Type=Flag,Description=\"dbSNP membership\">\n\
        ##INFO=<ID=NOTE,Number=1,Type=String,Description=\"Note with \\\"quotes\\\"\",Source=\"x\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
        chr1\t5\t.\tC\tT\t.\tPASS\tDP=14;DB\n";

    #[test]
    fn info_fields_take_their_labels_from_the_header() {
        let expected = [
            ("DP", "Total depth, all samples"),
            ("DB", "dbSNP membership"),
            ("NOTE", "Note with \"quotes\""),
        ];
        let expected: Vec<(String, String)> = expected
            .iter()
            .map(|(id, about)| ((*id).to_owned(), (*about).to_owned()))
            .collect();
        let found = header(INFOS.as_bytes()).unwrap();
        assert_eq!(found.infos, expected);
        let (table_header, _) = read_table(INFOS.as_bytes()).unwrap();
        assert_eq!(table_header.infos, expected);
        let shown = pairs(fields("DP=14;DB;AF=.;XX=1;.", &found.infos));
        let wanted = [
            ("Total depth", "14"),
            ("dbSNP membership", "yes"),
            ("XX", "1"),
        ];
        let wanted: Vec<(String, String)> = wanted
            .iter()
            .map(|(label, value)| ((*label).to_owned(), (*value).to_owned()))
            .collect();
        assert_eq!(shown, wanted);
    }

    /// Long descriptions can give two fields the same short label, as in the INFO of the 1000
    /// Genomes Project. Those fields show their ID, in each card the same.
    #[test]
    fn info_fields_with_the_same_short_label_show_their_ids() {
        let infos: Vec<(String, String)> = [
            ("AF_EUR", "Allele frequency in EUR"),
            (
                "AF_EUR_unrel",
                "Allele frequency in EUR (2504 unrelated samples)",
            ),
            (
                "AN_EAS",
                "Total number of alleles in called genotypes in EAS",
            ),
            (
                "AN_AMR",
                "Total number of alleles in called genotypes in AMR",
            ),
            ("DP", "Read depth"),
        ]
        .iter()
        .map(|(id, about)| ((*id).to_owned(), (*about).to_owned()))
        .collect();
        let shown = pairs(fields("AF_EUR=0.1;AF_EUR_unrel=0.2;AN_EAS=10;DP=5", &infos));
        let wanted = [
            ("AF_EUR", "0.1"),
            ("AF_EUR_unrel", "0.2"),
            ("AN_EAS", "10"),
            ("Read depth", "5"),
        ];
        let wanted: Vec<(String, String)> = wanted
            .iter()
            .map(|(label, value)| ((*label).to_owned(), (*value).to_owned()))
            .collect();
        assert_eq!(shown, wanted);
        for key in ["AF_EUR", "AN_EAS", "DP"] {
            let shown = fields(&format!("{key}=1"), &infos);
            assert_eq!(
                info_label(key, &infos),
                Some(shown[0].label.clone()),
                "{key}"
            );
        }
        assert_eq!(info_label("DP", &infos).as_deref(), Some("Read depth"));
        assert_eq!(info_label("XX", &infos), None);
    }

    const TEXT: &str = "##fileformat=VCFv4.2\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA1\n\
        chr1\t50\trs5\tA\tG\t.\tPASS\t.\tGT\t0/1\n\
        chr1\t10\trs1;rs2\tACGT\tA\t.\tPASS\t.\tGT\t1/1\n\
        chr2\t5\t.\tC\tT\t.\tPASS\t.\tGT\t0/0\n";

    #[test]
    fn tables_hold_variants_and_samples() {
        let (header, table) = read_table(TEXT.as_bytes()).unwrap();
        assert_eq!(header.samples, ["NA1"]);
        assert_eq!(table.contigs(), ["chr1", "chr2"]);
        let found = table.query("chr1", Region::between(11, 60));
        let ids: Vec<&str> = found.iter().map(|variant| variant.id.as_str()).collect();
        assert_eq!(ids, ["rs1;rs2", "rs5"]);
        let bad = format!("{TEXT}chr2\tx\t.\tC\tT\t.\t.\t.\n");
        assert!(matches!(
            read_table(bad.as_bytes()),
            Err(Error::Format { line: 6, .. })
        ));
    }

    #[test]
    fn names_list_variant_ids() {
        let entries = names(TEXT.as_bytes()).unwrap();
        let found: Vec<(&str, &str, Region)> = entries
            .iter()
            .map(|entry| (entry.name.as_str(), entry.contig.as_str(), entry.span))
            .collect();
        assert_eq!(
            found,
            [
                ("rs5", "chr1", Region::between(49, 50)),
                ("rs1", "chr1", Region::between(9, 13)),
                ("rs2", "chr1", Region::between(9, 13)),
            ]
        );
    }

    #[test]
    fn queries_variants_through_an_index() {
        let data = TEXT.lines().skip(2).filter(|line| line.starts_with("chr1"));
        let mut sorted: Vec<&str> = data.collect();
        sorted.reverse();
        let text: String = sorted.iter().flat_map(|line| [*line, "\n"]).collect();
        let end = (block(text.as_bytes()).len() as u64) << 16;
        let bins: Bins = &[(4681, &[(0, end)])];
        let index = index(VCF, &["chr1"], &[(bins, &[0])]);
        let mut reader = Bgzf::new(Cursor::new(file(&[text.as_bytes()])));
        let near = Region::between(12, 20);
        let found = query(&index, &mut reader, "chr1", near, (&[], &[])).unwrap();
        assert_eq!(found.len(), 1);
        assert_eq!(found[0].span, Region::between(9, 13));
    }

    #[test]
    fn records_give_the_b_allele_frequency_of_a_sample() {
        let gatk = "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:AD:DP:GQ:PL\t\
                    0/1:12,10:25:99:0,30,300\t1/1:0,31:31:90:300,90,0";
        let (contig, first) = fraction(gatk, 0).unwrap();
        let facts = (contig, first.position, first.depth, first.call);
        assert_eq!(facts, ("chr1", 99, Some(22), Call::Het));
        assert!((first.value - 10.0 / 22.0).abs() < 1e-6);
        let (_, second) = fraction(gatk, 1).unwrap();
        assert_eq!((second.value, second.call), (1.0, Call::Alternate));
        assert_eq!(fraction(gatk, 2), None);
        let deepvariant = "chr1\t7\t.\tC\tT\t40\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t\
                           0/1:40:30:16,14:0.466667:40,0,50";
        let (_, found) = fraction(deepvariant, 0).unwrap();
        assert_eq!(found.depth, Some(30));
        assert!((found.value - 14.0 / 30.0).abs() < 1e-6);
        let array = "chr2\t5\trs9\tG\tA\t.\t.\t.\tGT:BAF:LRR\t1/1:0.97:0.12";
        let (_, found) = fraction(array, 0).unwrap();
        assert_eq!((found.value, found.depth), (0.97, None));
        for line in [
            "chr1\t9\t.\tA\tG\t.\t.\t.\tGT:AD\t./.:0,20",
            "chr1\t9\t.\tA\tG\t.\t.\t.\tGT:AD\t0/1:3,4",
            "chr1\t9\t.\tA\tG\t.\t.\t.\tGT:AD:DP\t0/1",
            "chr1\t9\t.\tA\tG\t.\t.\t.",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA1",
        ] {
            assert_eq!(fraction(line, 0), None, "{line}");
        }
    }

    #[test]
    fn fractions_come_through_an_index_or_from_all_of_a_file() {
        let text = "##fileformat=VCFv4.2\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA1\n\
            chr1\t10\t.\tA\tG\t.\tPASS\t.\tGT:AD\t0/1:10,10\n\
            chr1\t50\t.\tC\tT\t.\tPASS\t.\tGT:AD\t0/1:1,1\n\
            chr1\t90\t.\tG\tA\t.\tPASS\t.\tGT:AD\t1/1:0,12\n\
            chr2\t5\t.\tT\tC\t.\tPASS\t.\tGT:AD\t0/0:15,0\n";
        let all = read_fractions(text.as_bytes(), 0).unwrap();
        let found: Vec<(u64, f32)> = all
            .query("chr1", Region::between(0, 100))
            .iter()
            .map(|site| (site.position, site.value))
            .collect();
        assert_eq!(found, [(9, 0.5), (89, 1.0)]);
        assert_eq!(all.query("chr2", Region::between(0, 10)).len(), 1);
        let data: String = text
            .lines()
            .skip(2)
            .filter(|line| line.starts_with("chr1"))
            .flat_map(|line| [line, "\n"])
            .collect();
        let end = (block(data.as_bytes()).len() as u64) << 16;
        let bins: Bins = &[(4681, &[(0, end)])];
        let index = index(VCF, &["chr1"], &[(bins, &[0])]);
        let mut reader = Bgzf::new(Cursor::new(file(&[data.as_bytes()])));
        let region = ("chr1", Region::between(40, 100));
        let found = fractions(&index, &mut reader, region, 0).unwrap();
        let places: Vec<u64> = found.iter().map(|site| site.position).collect();
        assert_eq!(places, [89]);
    }

    #[test]
    fn records_give_the_phased_snvs_of_a_sample() {
        use genie_core::haplotag::Phased;
        let phased_site = |bases: [u8; 2], set| Phased {
            position: 99,
            bases,
            set,
        };
        let line = "chr1\t100\t.\tA\tG,T\t.\tPASS\t.\tGT:PS\t0|1:5000\t1/2:.\t2|1:.";
        let first = phased_site(*b"AG", 5_000);
        assert_eq!(phased(line, 0), Some(("chr1", first)));
        assert_eq!(phased(line, 1), None);
        assert_eq!(phased(line, 2), Some(("chr1", phased_site(*b"TG", 0))));
        // The phase sets of some files have names, as "PATMAT" in the files of GIAB.
        let set = |name: &str| {
            let line = format!("chr1\t100\t.\tA\tG\t.\t.\t.\tGT:PS\t0|1:{name}");
            phased(&line, 0).unwrap().1.set
        };
        assert_eq!(set("PATMAT"), set("PATMAT"));
        assert_ne!(set("PATMAT"), set("99_A_T"));
        assert!(![0, 99].contains(&set("PATMAT")) && ![0, 99].contains(&set("99_A_T")));
        for other in [
            "chr1\t100\t.\tA\tG\t.\t.\t.\tGT\t1|1",
            "chr1\t100\t.\tA\tGT\t.\t.\t.\tGT\t0|1",
            "chr1\t100\t.\tA\tN\t.\t.\t.\tGT\t0|1",
            "chr1\t100\t.\tA\tG\t.\t.\t.\tGT\t.|1",
            "chr1\t100\t.\tA\tG\t.\t.\t.",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA1",
        ] {
            assert_eq!(phased(other, 0), None, "{other}");
        }
        let text = "##fileformat=VCFv4.2\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA1\n\
            chr1\t10\t.\tA\tG\t.\tPASS\t.\tGT\t0|1\n\
            chr1\t50\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\n\
            chr1\t90\t.\tG\tA\t.\tPASS\t.\tGT\t1|0\n";
        let all = read_phased(text.as_bytes(), 0).unwrap();
        let found: Vec<(u64, [u8; 2])> = all
            .query("chr1", Region::between(0, 100))
            .iter()
            .map(|site| (site.position, site.bases))
            .collect();
        assert_eq!(found, [(9, *b"AG"), (89, *b"AG")]);
        assert_eq!(all.query("chr1", Region::between(9, 10)).len(), 1);
        assert_eq!(all.query("chr1", Region::between(8, 9)).len(), 0);
        let data: String = text.lines().skip(2).flat_map(|line| [line, "\n"]).collect();
        let end = (block(data.as_bytes()).len() as u64) << 16;
        let bins: Bins = &[(4681, &[(0, end)])];
        let index = index(VCF, &["chr1"], &[(bins, &[0])]);
        let mut reader = Bgzf::new(Cursor::new(file(&[data.as_bytes()])));
        let region = ("chr1", Region::between(40, 100));
        let found = phased_sites(&index, &mut reader, region, 0).unwrap();
        assert_eq!(found.len(), 1);
        assert_eq!(found[0].position, 89);
    }

    /// The copy has INFO lines for the review, and each marked record has its mark and note in
    /// place of the old ones. An unmarked record loses an old mark.
    #[test]
    fn reviewed_copies_carry_the_marks_in_their_info() {
        use genie_core::review::{Key, Review, Reviews, Verdict};
        let text = "##fileformat=VCFv4.2\n\
            ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
            ##INFO=<ID=REVIEW,Number=1,Type=String,Description=\"Old\">\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA1\n\
            chr1\t10\trs1\tA\tG\t.\tPASS\tDP=4;REVIEW=false\tGT\t0/1\n\
            chr1\t20\t.\tC\tT,CA\t.\tPASS\t.\tGT\t1/2\n\
            chr1\t30\t.\tG\tA\t.\tPASS\tDP=9;REVIEW=true;REVIEW_NOTE=old\tGT\t0/1\n";
        let key = |position: u64, reference: &str, alternates: &str| Key {
            contig: "chr1".to_owned(),
            position,
            reference: reference.to_owned(),
            alternates: alternates.to_owned(),
        };
        let review = |verdict, note: &str| {
            Some(Review {
                verdict,
                id: String::new(),
                note: note.to_owned(),
            })
        };
        let mut reviews = Reviews::default();
        reviews.set(key(9, "A", "G"), review(Verdict::True, "30 reads; clean"));
        reviews.set(key(19, "C", "T,CA"), review(Verdict::Unsure, ""));
        let mut copy = Vec::new();
        assert_eq!(reviewed(text.as_bytes(), &mut copy, &reviews).unwrap(), 2);
        let copy = String::from_utf8(copy).unwrap();
        let lines: Vec<&str> = copy.lines().collect();
        assert_eq!(
            lines,
            [
                "##fileformat=VCFv4.2",
                "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
                "##INFO=<ID=REVIEW,Number=1,Type=String,Description=\"Review mark from genie: \
                 true, false or unsure\">",
                "##INFO=<ID=REVIEW_NOTE,Number=1,Type=String,Description=\"Review note from \
                 genie\">",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA1",
                "chr1\t10\trs1\tA\tG\t.\tPASS\tDP=4;REVIEW=true;REVIEW_NOTE=30%20reads%3B%20clean\t\
                 GT\t0/1",
                "chr1\t20\t.\tC\tT,CA\t.\tPASS\tREVIEW=unsure\tGT\t1/2",
                "chr1\t30\t.\tG\tA\t.\tPASS\tDP=9\tGT\t0/1",
            ]
        );
    }

    /// The lengths of the contigs tell whether a file is for the genome in view.
    #[test]
    fn headers_have_the_lengths_of_their_contigs() {
        let text = "##fileformat=VCFv4.2\n\
                    ##contig=<ID=chr1,length=249250621,assembly=hg19>\n\
                    ##contig=<length=50,ID=chr2>\n\
                    ##contig=<ID=chr3>\n\
                    ##contig=<ID=chr4,length=long>\n\
                    ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
                    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                    chr1\t1\t.\tA\tG\t.\t.\t.\n";
        let wanted = [("chr1".to_owned(), 249_250_621), ("chr2".to_owned(), 50)];
        assert_eq!(header(text.as_bytes()).unwrap().contigs, wanted);
        let (found, table) = read_table(text.as_bytes()).unwrap();
        assert_eq!(found.contigs, wanted);
        assert_eq!(found.infos.len(), 1);
        assert_eq!(table.query("chr1", Region::between(0, 10)).len(), 1);
    }

    #[test]
    fn header_lists_samples() {
        let text = "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n\
                    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA1\tNA2\n\
                    chr1\t1\t.\tA\tG\t.\t.\t.\tGT\t0/1\t0/0\n";
        assert_eq!(header(text.as_bytes()).unwrap().samples, ["NA1", "NA2"]);
        let sites = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        assert_eq!(header(sites.as_bytes()).unwrap().samples, [] as [String; 0]);
    }

    /// A written file gives the same variants again, also with their annotations.
    #[test]
    fn written_variants_read_back() {
        let item = "|missense_variant&splice_region_variant|MODERATE|BRCA1|ENSG1|ENST1|\
                    protein_coding|ENST1:c.5C>T|ENSP1:p.Arg2%3D|tolerated(0.3)&low";
        let long = "x".repeat(super::INFO_LIMIT - 8);
        let text = format!(
            "##fileformat=VCFv4.2\n\
             ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"The \\\"depth\\\"\">\n\
             ##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Annotations from VEP. Format: \
             Allele|Consequence|IMPACT|SYMBOL|Gene|Feature|BIOTYPE|HGVSc|HGVSp|SIFT\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA1\tNA2\n\
             chr1\t150\trs1\tA\tG,T\t29.5\tPASS\tDP=9;CSQ=G{item}\tGT:DP\t1|2:4\t./.:0\n\
             chr1\t300\t.\tN\t<DEL>\t.\tq10\tSVTYPE=DEL;SVLEN=-100\tGT\t./1\t0/.\n\
             chr1\t500\t.\tC\tT\t.\t.\tCSQ=T{item},T{item},T{item},T{item},T{item}\tGT\t0/0\t0/1\n\
             chr1\t600\t.\tN\t<DUP>\t.\t.\tNOTE={long};END=700;CIPOS=-5,5;IMPRECISE\tGT\t0/1\t0/0\n"
        );
        let region = Region::between(0, 1_000);
        let (header, table) = super::read_table(text.as_bytes()).unwrap();
        let mut variants = table.query("chr1", region);
        let last = variants.pop().unwrap();
        variants.push(short(last, &[]));
        let shown: Vec<&super::Variant> = variants.iter().collect();
        let mut bytes = Vec::new();
        let names = (&header.samples[..], &header.infos[..]);
        super::write(&mut bytes, names, "chr1", &shown).unwrap();
        let written = String::from_utf8(bytes).unwrap();
        let (again, table) = super::read_table(written.as_bytes()).unwrap();
        assert_eq!(again.samples, header.samples);
        assert_eq!(again.infos[0], header.infos[0]);
        let read = table.query("chr1", region);
        assert!(written.contains("\tGT\t1/2\t./.\n"), "{written}");
        assert!(written.contains("\tGT\t./1\t0/.\n"), "{written}");
        assert_eq!(read[0], variants[0], "{written}");
        assert_eq!(read[1], variants[1]);
        let place = |variant: &super::Variant| (variant.span, variant.calls.clone());
        // genie keeps three of the five annotations, and the file has the number of the others.
        assert_eq!(read[2].annotations.first, variants[2].annotations.first);
        assert_eq!(read[2].info, "OTHER_ANNOTATIONS=2");
        assert_eq!(place(&read[2]), place(&variants[2]));
        // genie keeps only the note of the long text, and the file has the end again.
        assert_eq!(variants[3].info, format!("NOTE={long};{}", super::MORE));
        assert_eq!(read[3].structure, variants[3].structure);
        assert_eq!(place(&read[3]), place(&variants[3]));
    }
}
