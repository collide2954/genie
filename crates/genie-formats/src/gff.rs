use std::collections::HashMap;
use std::fmt::Write as _;
use std::io::{self, Write};

use genie_core::{Feature, Model, Region, Strand};

use crate::fields::{self, Field};
use crate::genbank::note_name;
use crate::{
    Reason,
    bed::{number, strand},
};

const COLUMNS: usize = 9;
/// The kinds of the lines that are a part of a transcript. UCSC writes "5UTR" and "3UTR", GENCODE
/// marks the codons of selenocysteine, and gene finders such as AUGUSTUS write the introns.
const PARTS: [&str; 14] = [
    "exon",
    "CDS",
    "five_prime_UTR",
    "three_prime_UTR",
    "five_prime_utr",
    "three_prime_utr",
    "5UTR",
    "3UTR",
    "UTR",
    "start_codon",
    "stop_codon",
    "Selenocysteine",
    "stop_codon_redefined_as_selenocysteine",
    "intron",
];
/// The kinds that a gene or a transcript can have before its ID.
const KINDS: [&str; 2] = ["gene", "transcript"];
/// The start of the ID that NCBI makes from the place of a feature without a name.
const MADE: &str = "id-";
/// The kinds of the lines for a whole sequence.
const SEQUENCES: [&str; 4] = ["chromosome", "scaffold", "supercontig", "contig"];
const EXONS: [&str; 1] = ["exon"];
const STOP: [&str; 1] = ["stop_codon"];
const CODING: [&str; 1] = ["CDS"];
const PIECES: [&str; 8] = [
    "CDS",
    "five_prime_UTR",
    "three_prime_UTR",
    "five_prime_utr",
    "three_prime_utr",
    "5UTR",
    "3UTR",
    "UTR",
];

pub(crate) struct Columns<'a> {
    pub contig: &'a str,
    pub kind: &'a str,
    pub span: Region,
    pub strand: Strand,
    pub phase: Option<u8>,
    pub attributes: &'a str,
}

pub(crate) fn columns(line: &str) -> Result<Option<Columns<'_>>, Reason> {
    if line.is_empty() || line.starts_with('#') {
        return Ok(None);
    }
    let mut fields = [""; COLUMNS];
    let mut count = 0;
    for (slot, field) in fields.iter_mut().zip(line.splitn(COLUMNS, '\t')) {
        *slot = field;
        count += 1;
    }
    if count < COLUMNS {
        return Err(Reason::MissingField);
    }
    let start = number(fields[3])?;
    let span = Region::new(start.saturating_sub(1), number(fields[4])?).ok_or(Reason::BadSpan)?;
    Ok(Some(Columns {
        contig: fields[0],
        kind: fields[2],
        span,
        strand: strand(fields[6])?,
        phase: fields[7].trim().parse().ok().filter(|phase| *phase < 3),
        attributes: fields[8],
    }))
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Record {
    pub contig: String,
    pub kind: String,
    pub span: Region,
    pub strand: Strand,
    /// The number of bases at the start of a CDS line that belong to the codon before it.
    pub phase: Option<u8>,
    pub parents: Vec<String>,
    pub attributes: Vec<(String, String)>,
    pub text: String,
}

impl Record {
    pub fn get(&self, key: &str) -> Option<&str> {
        self.attributes
            .iter()
            .find(|(name, _)| name == key)
            .map(|(_, value)| value.as_str())
    }
}

pub fn is_part(kind: &str) -> bool {
    PARTS.contains(&kind)
}

pub fn parse(line: &str) -> Result<Option<Record>, Reason> {
    let Some(columns) = columns(line)? else {
        return Ok(None);
    };
    let mut parents = Vec::new();
    let mut attributes = Vec::new();
    for pair in columns.attributes.split(';') {
        let Some((key, value)) = pair.trim().split_once('=') else {
            continue;
        };
        if key == "Parent" {
            parents.extend(value.split(',').map(decode));
        }
        attributes.push((decode(key), decode(value)));
    }
    let record = Record {
        contig: columns.contig.to_owned(),
        kind: columns.kind.to_owned(),
        span: columns.span,
        strand: columns.strand,
        phase: columns.phase,
        parents,
        text: text(&attributes),
        attributes,
    };
    Ok((!is_sequence(&record)).then_some(record))
}

/// A feature for a GFF3 file, with its type and its note.
#[derive(Debug, Clone, Copy)]
pub struct Row<'a> {
    pub contig: &'a str,
    pub kind: &'a str,
    pub feature: &'a Feature,
    pub note: &'a str,
}

/// Writes features as GFF3. A feature with parts has a line for each part, as an exon. A feature
/// with a coding part also has a line for each piece of it.
pub fn write<'a>(
    mut writer: impl Write,
    rows: impl IntoIterator<Item = Row<'a>>,
) -> io::Result<()> {
    writeln!(writer, "##gff-version 3")?;
    for (at, row) in rows.into_iter().enumerate() {
        let (feature, id) = (row.feature, at + 1);
        let span = feature.span();
        let strand = match feature.strand() {
            Strand::Forward => '+',
            Strand::Reverse => '-',
            Strand::Unknown => '.',
        };
        let mut line = |kind: &str, span: Region, phase: &str, attributes: &str| {
            let (contig, start, end) = (row.contig, span.start() + 1, span.end());
            writeln!(
                writer,
                "{contig}\tgenie\t{kind}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attributes}"
            )
        };
        let model = Model::of(feature);
        let kind = match (row.kind.trim(), model.kind.as_str()) {
            ("", "") => Model::KIND.to_owned(),
            ("", usual) => usual.to_owned(),
            (kind, _) => encode(kind),
        };
        line(&kind, span, ".", &attributes(row, id))?;
        let coding = model.coding;
        if model.parts.is_empty() && coding.is_none() {
            continue;
        }
        let parent = format!("Parent=feature{id}");
        for part in feature.blocks() {
            line("exon", *part, ".", &parent)?;
        }
        let pieces = feature.blocks().iter();
        let pieces: Vec<Region> = pieces
            .filter_map(|part| part.intersection(coding?))
            .collect();
        for (piece, phase) in pieces.iter().zip(phases(&pieces, feature)) {
            line("CDS", *piece, &phase.to_string(), &parent)?;
        }
    }
    writer.flush()
}

fn attributes(row: Row, id: usize) -> String {
    let mut text = format!("ID=feature{id}");
    for (key, value) in [("Name", row.feature.name()), ("Note", row.note)] {
        if !value.trim().is_empty() {
            let _ = write!(text, ";{key}={}", encode(value.trim()));
        }
    }
    if let Some([red, green, blue]) = row.feature.color() {
        let _ = write!(text, ";color=#{red:02x}{green:02x}{blue:02x}");
    }
    text
}

/// The phase of each coding piece of a transcript. This is the number of bases at its start, in
/// the direction of the strand, that belong to a codon of the piece before it.
fn phases(pieces: &[Region], transcript: &Feature) -> Vec<u64> {
    let mut phases = vec![0; pieces.len()];
    let mut before = u64::from(transcript.frame());
    for step in 0..pieces.len() {
        let at = match transcript.strand() {
            Strand::Reverse => pieces.len() - 1 - step,
            Strand::Forward | Strand::Unknown => step,
        };
        phases[at] = (3 - before % 3) % 3;
        before += pieces[at].len();
    }
    phases
}

/// A text with the characters that GFF3 uses for itself as numbers.
fn encode(text: &str) -> String {
    let mut encoded = String::with_capacity(text.len());
    for letter in text.chars() {
        if letter.is_ascii_control() || matches!(letter, '%' | ';' | '=' | '&' | ',') {
            let _ = write!(encoded, "%{:02X}", letter as u32);
        } else {
            encoded.push(letter);
        }
    }
    encoded
}

pub(crate) fn text(pairs: &[(String, String)]) -> String {
    let pairs: Vec<String> = pairs
        .iter()
        .map(|(key, value)| format!("{key}={}", value.replace('\t', " ")))
        .collect();
    pairs.join("\t")
}

pub fn assemble(records: &[Record]) -> Vec<Feature> {
    let ids: HashMap<&str, usize> = records
        .iter()
        .enumerate()
        .filter_map(|(index, record)| Some((record.get("ID")?, index)))
        .collect();
    let mut parts = vec![Vec::new(); records.len()];
    let mut parents = vec![None; records.len()];
    let mut grouping = vec![false; records.len()];
    let mut consumed = vec![false; records.len()];
    for (index, record) in records.iter().enumerate() {
        let found = record
            .parents
            .iter()
            .filter_map(|parent| ids.get(parent.as_str()));
        for &parent in found {
            parents[index].get_or_insert(parent);
            if is_part(&record.kind) {
                parts[parent].push(index);
                consumed[index] = true;
            } else {
                grouping[parent] = true;
            }
        }
    }
    records
        .iter()
        .enumerate()
        .filter(|(index, _)| !consumed[*index] && (!parts[*index].is_empty() || !grouping[*index]))
        .flat_map(|(index, record)| {
            let children: Vec<&Record> = parts[index].iter().map(|at| &records[*at]).collect();
            if let Some(proteins) = proteins(record, &children) {
                return proteins;
            }
            let parent = parents[index].map(|parent| &records[parent]);
            let mut extra = record.text.clone();
            if record.get("protein_id").is_none()
                && let Some(protein) = children
                    .iter()
                    .filter(|child| CODING.contains(&child.kind.as_str()))
                    .find_map(|child| child.get("protein_id"))
            {
                if !extra.is_empty() {
                    extra.push('\t');
                }
                extra.push_str("protein_id=");
                extra.push_str(&protein.replace('\t', " "));
            }
            let feature = named(record, parent).with_extra(extra);
            if children.is_empty() {
                return vec![feature];
            }
            let spans = |kinds: &[&str]| spans(&children, kinds);
            // The CDS lines of GTF leave the stop codon out.
            let stop = spans(&STOP);
            let mut blocks = spans(&EXONS);
            if blocks.is_empty() {
                blocks = spans(&PIECES);
                for part in &stop {
                    add(&mut blocks, *part);
                }
            }
            let coding = spans(&CODING).into_iter().reduce(Region::hull);
            let coding = coding.map(|coding| stop.into_iter().fold(coding, Region::hull));
            let frame = frame(record.strand, &children);
            let feature = feature.with_blocks(blocks).with_coding(coding);
            vec![feature.with_frame(frame)]
        })
        .collect()
}

/// The bases of its first codon that a transcript lacks, from the phase of its first CDS line.
fn frame(strand: Strand, children: &[&Record]) -> u64 {
    let pieces = children.iter().filter(|child| child.kind == "CDS");
    let first = if strand == Strand::Reverse {
        pieces.max_by_key(|piece| piece.span.end())
    } else {
        pieces.min_by_key(|piece| piece.span.start())
    };
    3 - u64::from(first.and_then(|piece| piece.phase).unwrap_or(0))
}

/// Adds a part to the block that it touches. A part that touches no block is a block.
fn add(blocks: &mut Vec<Region>, part: Region) {
    let touches = |block: &&mut Region| block.start() <= part.end() && part.start() <= block.end();
    match blocks.iter_mut().find(touches) {
        Some(block) => *block = block.hull(part),
        None => blocks.push(part),
    }
}

/// The places of the parts of some kinds.
fn spans(children: &[&Record], kinds: &[&str]) -> Vec<Region> {
    let kept = children
        .iter()
        .filter(|child| kinds.contains(&child.kind.as_str()));
    kept.map(|child| child.span).collect()
}

/// The features of the proteins of a gene, one for each ID of its CDS lines. Only a gene without
/// exons whose proteins overlap has them. Pieces that do not overlap can be of one protein, as
/// some programs give each piece its own ID.
fn proteins(gene: &Record, children: &[&Record]) -> Option<Vec<Feature>> {
    if !spans(children, &EXONS).is_empty() {
        return None;
    }
    let mut proteins: Vec<(&str, Vec<&Record>)> = Vec::new();
    for child in children.iter().filter(|child| child.kind == "CDS") {
        let id = child.get("ID")?;
        match proteins.iter_mut().find(|(known, _)| *known == id) {
            Some((_, pieces)) => pieces.push(child),
            None => proteins.push((id, vec![child])),
        }
    }
    let overlap = |(at, (_, one)): (usize, &(&str, Vec<&Record>))| {
        let mut others = proteins[at + 1..].iter().flat_map(|(_, other)| other);
        others.any(|other| one.iter().any(|piece| piece.span.overlaps(other.span)))
    };
    if !proteins.iter().enumerate().any(overlap) {
        return None;
    }
    let features = proteins.into_iter().filter_map(|(id, pieces)| {
        let blocks = spans(&pieces, &CODING);
        let hull = blocks.iter().copied().reduce(Region::hull)?;
        let own = pieces[0].get("protein_id").unwrap_or(id);
        let feature = Feature::new(own, hull, gene.strand)
            .with_label(label(gene, None))
            .with_extra(pieces[0].text.clone())
            .with_blocks(blocks)
            .with_frame(frame(gene.strand, &pieces));
        Some(feature.with_coding(Some(hull)))
    });
    Some(features.collect())
}

pub fn fields(extra: &str) -> Vec<Field> {
    extra
        .split('\t')
        .filter_map(|pair| pair.split_once('='))
        .filter(|(_, value)| fields::shown(value))
        .map(|(key, value)| Field {
            label: key.to_owned(),
            value: fields::plain(value),
        })
        .collect()
}

/// The own ID of the feature of a record. It is the transcript ID, else the ID of the line.
pub fn own_id(record: &Record) -> Option<&str> {
    let transcript = record.get("transcript_id").filter(|id| !id.is_empty());
    let own = || record.get("ID").filter(|id| !id.starts_with(MADE));
    transcript.or_else(|| own().map(bare))
}

/// An ID without its kind. Ensembl and `WormBase` write the kind before the ID of a gene or of a
/// transcript, as in "transcript:ENST00000269305".
fn bare(id: &str) -> &str {
    match id.split_once(':') {
        Some((kind, rest)) if KINDS.iter().any(|known| kind.eq_ignore_ascii_case(known)) => rest,
        _ => id,
    }
}

/// Whether a record is a whole sequence, as NCBI and Ensembl write one for each contig.
fn is_sequence(record: &Record) -> bool {
    let is_whole = SEQUENCES.contains(&record.kind.as_str())
        || (record.kind == "region" && record.get("gbkey") == Some("Src"));
    is_whole && record.span.start() == 0
}

/// The feature of a record with the name of its gene, and with its own ID if that is another one.
fn named(record: &Record, parent: Option<&Record>) -> Feature {
    let label = label(record, parent);
    let feature = |name: &str| Feature::new(name, record.span, record.strand);
    match own_id(record) {
        Some(id) if id != label => feature(id).with_label(label),
        _ => feature(&label),
    }
}

fn label(record: &Record, parent: Option<&Record>) -> String {
    let known = parent
        .and_then(|parent| {
            parent
                .get("Name")
                .or_else(|| parent.get("gene_name"))
                .or_else(|| parent.get("ID").map(bare))
        })
        .or_else(|| record.get("gene_name"))
        .or_else(|| record.get("gene"))
        .or_else(|| record.get("Name"));
    let made = || record.get("ID").is_some_and(|id| id.starts_with(MADE));
    match known {
        Some(name) => name.to_owned(),
        None if made() => record
            .get("Note")
            .map_or_else(|| record.kind.clone(), note_name),
        None => record.get("ID").map(bare).unwrap_or_default().to_owned(),
    }
}

fn decode(text: &str) -> String {
    if !text.contains('%') {
        return text.to_owned();
    }
    let bytes = text.as_bytes();
    let mut decoded = Vec::with_capacity(bytes.len());
    let mut index = 0;
    while index < bytes.len() {
        if let [b'%', high, low, ..] = &bytes[index..]
            && let (Some(high), Some(low)) = (hex(*high), hex(*low))
        {
            decoded.push(high << 4 | low);
            index += 3;
        } else {
            decoded.push(bytes[index]);
            index += 1;
        }
    }
    String::from_utf8_lossy(&decoded).into_owned()
}

fn hex(digit: u8) -> Option<u8> {
    char::from(digit).to_digit(16).map(|value| value as u8)
}

#[cfg(test)]
mod tests {
    use genie_core::{Feature, Region, Strand};

    use super::{Record, assemble, fields, parse};
    use crate::Reason;
    use crate::features::Kind;
    use crate::fields::Field;

    #[test]
    fn transcripts_keep_the_attributes_of_their_line() {
        let mrna = "chr1\tsrc\tmRNA\t1001\t2000\t.\t+\t.\tID=t1;Parent=g1;Name=ABC-201;tag=basic%2CCCDS;Note=.";
        let features = features(&[GENE, mrna, EXONS[0], EXONS[1]]);
        assert_eq!(
            features[0].extra(),
            "ID=t1\tParent=g1\tName=ABC-201\ttag=basic,CCDS\tNote=."
        );
        let field = |label: &str, value: &str| Field {
            label: label.to_owned(),
            value: value.to_owned(),
        };
        assert_eq!(
            fields(features[0].extra()),
            [
                field("ID", "t1"),
                field("Parent", "g1"),
                field("Name", "ABC-201"),
                field("tag", "basic,CCDS")
            ]
        );
    }

    const GENE: &str = "chr1\tsrc\tgene\t1001\t2000\t.\t+\t.\tID=g1;Name=ABC";
    const MRNA: &str = "chr1\tsrc\tmRNA\t1001\t2000\t.\t+\t.\tID=t1;Parent=g1;Name=ABC-201";
    const EXONS: [&str; 2] = [
        "chr1\tsrc\texon\t1001\t1200\t.\t+\t.\tParent=t1",
        "chr1\tsrc\texon\t1801\t2000\t.\t+\t.\tParent=t1",
    ];
    const CDS: [&str; 2] = [
        "chr1\tsrc\tCDS\t1101\t1200\t.\t+\t0\tID=c1;Parent=t1",
        "chr1\tsrc\tCDS\t1801\t1900\t.\t+\t2\tID=c1;Parent=t1",
    ];

    fn region(start: u64, end: u64) -> Region {
        Region::new(start, end).unwrap()
    }

    fn record(line: &str) -> Record {
        parse(line).unwrap().unwrap()
    }

    fn features(lines: &[&str]) -> Vec<Feature> {
        let records: Vec<Record> = lines.iter().map(|line| record(line)).collect();
        assemble(&records)
    }

    #[test]
    fn parses_columns_and_attributes() {
        let record = record("chr1\tsrc\tgene\t1001\t2000\t.\t-\t.\tID=g1;Name=A%3Bb; Note=x");
        assert_eq!(record.contig, "chr1");
        assert_eq!(record.kind, "gene");
        assert_eq!(record.span, region(1000, 2000));
        assert_eq!(record.strand, Strand::Reverse);
        assert_eq!(record.get("Name"), Some("A;b"));
        assert_eq!(record.get("Note"), Some("x"));
        assert_eq!(record.get("Dbxref"), None);
    }

    /// The first CDS line of a transcript without its start can begin in a codon. Its phase is the
    /// number of the bases before the next codon.
    #[test]
    fn the_phase_of_the_first_cds_line_stays() {
        let frame = |strand: &str, phases: [&str; 2]| {
            let lines = [MRNA, EXONS[0], EXONS[1], CDS[0], CDS[1]].map(|line| {
                let line = line.replace("\t+\t", &format!("\t{strand}\t"));
                let phase = if line.contains("\t1101\t") {
                    phases[0]
                } else {
                    phases[1]
                };
                let mut fields: Vec<&str> = line.split('\t').collect();
                if fields[2] == "CDS" {
                    fields[7] = phase;
                }
                fields.join("\t")
            });
            let lines: Vec<&str> = lines.iter().map(String::as_str).collect();
            features(&lines)[0].frame()
        };
        assert_eq!(frame("+", ["0", "1"]), 0);
        assert_eq!(frame("+", ["1", "0"]), 2);
        assert_eq!(frame("+", ["2", "0"]), 1);
        assert_eq!(frame("-", ["1", "0"]), 0);
        assert_eq!(frame("-", ["0", "1"]), 2);
        assert_eq!(frame("+", [".", "1"]), 0);
        assert_eq!(frame("+", ["3", "1"]), 0);
        let phase = |phase: u8| {
            let line = format!("chr1\t.\tCDS\t1\t10\t.\t+\t{phase}\tID=a");
            record(&line).phase
        };
        assert_eq!([0, 2, 3].map(phase), [Some(0), Some(2), None]);
    }

    #[test]
    fn splits_parents_before_decoding() {
        let record = record("chr1\t.\texon\t1\t10\t.\t+\t.\tParent=t1,t%2C2");
        assert_eq!(record.parents, ["t1", "t,2"]);
    }

    #[test]
    fn skips_directives_and_comments() {
        for line in ["##gff-version 3", "###", "#note", ""] {
            assert_eq!(parse(line), Ok(None), "{line}");
        }
    }

    #[test]
    fn rejects_bad_lines() {
        for (line, reason) in [
            ("chr1\t.\tgene\t1\t10", Reason::MissingField),
            ("chr1\t.\tgene\tx\t10\t.\t+\t.\t.", Reason::BadNumber),
            ("chr1\t.\tgene\t20\t10\t.\t+\t.\t.", Reason::BadSpan),
            ("chr1\t.\tgene\t1\t10\t.\tx\t.\t.", Reason::BadStrand),
        ] {
            assert_eq!(parse(line), Err(reason), "{line}");
        }
    }

    #[test]
    fn assembles_transcripts_from_exons_and_cds() {
        let expected = Feature::new("t1", region(1000, 2000), Strand::Forward)
            .with_label("ABC")
            .with_blocks(vec![region(1000, 1200), region(1800, 2000)])
            .with_coding(Some(region(1100, 1900)))
            .with_extra("ID=t1\tParent=g1\tName=ABC-201");
        let lines = [GENE, MRNA, EXONS[0], EXONS[1], CDS[0], CDS[1]];
        assert_eq!(features(&lines), [expected]);
    }

    /// A transcript without a protein ID takes the protein ID of its CDS lines, as in the GFF3
    /// and GTF files of Ensembl and RefSeq.
    #[test]
    fn transcripts_take_the_protein_id_of_their_cds() {
        let cds = [
            "chr1\tsrc\tCDS\t1101\t1200\t.\t+\t0\tID=CDS:P1;Parent=t1;protein_id=P1.2",
            "chr1\tsrc\tCDS\t1801\t1900\t.\t+\t2\tID=CDS:P1;Parent=t1;protein_id=P1.2",
        ];
        let lines = [GENE, MRNA, EXONS[0], EXONS[1], cds[0], cds[1]];
        assert_eq!(
            features(&lines)[0].extra(),
            "ID=t1\tParent=g1\tName=ABC-201\tprotein_id=P1.2"
        );
        let own = "chr1\tsrc\tmRNA\t1001\t2000\t.\t+\t.\tID=t1;Parent=g1;protein_id=P9";
        assert_eq!(
            features(&[GENE, own, EXONS[0], cds[0]])[0].extra(),
            "ID=t1\tParent=g1\tprotein_id=P9"
        );
        assert_eq!(
            features(&[GENE, MRNA, EXONS[0], CDS[0]])[0].extra(),
            "ID=t1\tParent=g1\tName=ABC-201"
        );
    }

    /// UCSC, GENCODE and AUGUSTUS have more words for the parts of a transcript. A part is no
    /// feature of its own, and an untranslated part is a block of a transcript without exons.
    #[test]
    fn the_parts_of_a_transcript_are_no_features() {
        let part = |kind: &str, (start, end): (u32, u32)| {
            format!("chr1\tsrc\t{kind}\t{start}\t{end}\t.\t+\t.\tParent=t1")
        };
        let words = [
            "Selenocysteine",
            "stop_codon_redefined_as_selenocysteine",
            "intron",
        ];
        let mut lines = vec![part("5UTR", (1001, 1100)), part("3UTR", (1901, 2000))];
        lines.extend(words.map(|kind| part(kind, (1301, 1303))));
        let lines: Vec<&str> = lines.iter().map(String::as_str).collect();
        let with = |more: &[&str]| features(&[&[GENE, MRNA], &lines[..], more].concat());
        let blocks = |start, end| vec![region(1000, start), region(end, 2000)];
        let whole = with(&EXONS);
        assert_eq!(
            (whole.len(), whole[0].blocks()),
            (1, &blocks(1200, 1800)[..])
        );
        let bare = with(&[]);
        assert_eq!((bare.len(), bare[0].blocks()), (1, &blocks(1100, 1900)[..]));
    }

    /// Ensembl and `WormBase` write the kind of a gene before its ID, which is no part of a name.
    /// Another colon in an ID stays.
    #[test]
    fn a_gene_without_a_name_shows_its_id() {
        let of = |gene: &str, own: &str| {
            let gene = format!("chr1\tsrc\tgene\t1001\t2000\t.\t+\t.\tID={gene}");
            let own = format!("chr1\tsrc\tmRNA\t1001\t2000\t.\t+\t.\tID={own};Parent=");
            let own = own + gene.rsplit('=').next().unwrap();
            let found = features(&[&gene, &own]);
            (
                found[0].name().to_owned(),
                found[0].id().unwrap().to_owned(),
            )
        };
        let named = |name: &str, id: &str| (name.to_owned(), id.to_owned());
        assert_eq!(of("gene:G1", "transcript:T1"), named("G1", "T1"));
        assert_eq!(of("Gene:G1", "Transcript:T1"), named("G1", "T1"));
        assert_eq!(of("MGI:G1", "MGI:T1"), named("MGI:G1", "MGI:T1"));
    }

    /// As the gene mrcB of E. coli, with two proteins that start at different places.
    #[test]
    fn proteins_of_a_gene_that_overlap_are_features_of_their_own() {
        let line = |kind: &str, start: u32, end: u32, more: &str| {
            format!("chr1\tRefSeq\t{kind}\t{start}\t{end}\t.\t+\t0\t{more}")
        };
        let cds = |start, end, id: &str| {
            let more = format!("ID=cds-{id};Parent=gene-b1;protein_id={id};product=enzyme");
            line("CDS", start, end, &more)
        };
        let gene = line("gene", 1001, 2000, "ID=gene-b1;Name=mrcB");
        let of = |cds: &[&str]| {
            let lines: Vec<&str> = [gene.as_str()]
                .into_iter()
                .chain(cds.iter().copied())
                .collect();
            let found = features(&lines).into_iter().map(|feature| {
                let blocks: Vec<(u64, u64)> = feature
                    .blocks()
                    .iter()
                    .map(|block| (block.start(), block.end()))
                    .collect();
                assert_eq!(feature.name(), "mrcB");
                assert_eq!(feature.coding(), Some(feature.span()));
                (feature.id().unwrap().to_owned(), blocks)
            });
            found.collect::<Vec<_>>()
        };
        let id = |id: &str, blocks: &[(u64, u64)]| (id.to_owned(), blocks.to_vec());
        let (long, short) = (cds(1001, 2000, "NP_1.1"), cds(1101, 2000, "YP_2.1"));
        assert_eq!(
            of(&[&long, &short]),
            [id("NP_1.1", &[(1000, 2000)]), id("YP_2.1", &[(1100, 2000)])]
        );
        // A protein can have more than one piece.
        let (one, two) = (cds(1001, 1100, "YP_2.1"), cds(1201, 2000, "YP_2.1"));
        assert_eq!(
            of(&[&long, &one, &two]),
            [
                id("NP_1.1", &[(1000, 2000)]),
                id("YP_2.1", &[(1000, 1100), (1200, 2000)])
            ]
        );
        assert_eq!(
            of(&[&one, &two]),
            [id("gene-b1", &[(1000, 1100), (1200, 2000)])]
        );
        // Some programs give each piece of a protein its own ID.
        let next = cds(1201, 2000, "NP_1.2");
        assert_eq!(
            of(&[&one, &next]),
            [id("gene-b1", &[(1000, 1100), (1200, 2000)])]
        );
    }

    /// NCBI makes an ID from the place of a feature without a name.
    #[test]
    fn features_without_a_name_show_their_note_or_their_kind() {
        let of = |more: &str| {
            let line = format!("chr1\tRefSeq\ttelomere\t1\t801\t.\t-\t.\t{more}");
            let found = features(&[&line]);
            assert_eq!(found[0].id(), None);
            found[0].name().to_owned()
        };
        assert_eq!(of("ID=id-NC_1.9:1..801;Note=TEL01L"), "TEL01L");
        assert_eq!(of("ID=id-NC_1.9:1..801"), "telomere");
        assert_eq!(of("ID=id-NC_1.9:1..801;gene=ABC"), "ABC");
        assert_eq!(of("ID=TEL;Note=TEL01L"), "TEL");
        let long = "TEL01L; Telomeric region on the left arm of Chromosome I";
        assert_eq!(
            of(&format!("ID=id-NC_1.9:1..801;Note={long}").replace("; ", "%3B ")),
            "TEL01L; Telomeric region on the left arm…"
        );
    }

    /// NCBI and Ensembl have a line for each whole sequence. It is no feature.
    #[test]
    fn whole_sequences_are_no_features() {
        let line = |kind: &str, start: u32, attributes: &str| {
            format!("chr1\tsrc\t{kind}\t{start}\t9000\t.\t.\t.\t{attributes}")
        };
        let count = |line: String| {
            let (table, names) = crate::features::read_table(Kind::Gff, line.as_bytes()).unwrap();
            assert_eq!(table.items().count(), names.len());
            names.len()
        };
        for kind in ["chromosome", "scaffold", "supercontig", "contig"] {
            assert_eq!(count(line(kind, 1, "ID=chromosome:1")), 0, "{kind}");
            assert_eq!(count(line(kind, 2, "ID=chromosome:1")), 1, "{kind}");
        }
        assert_eq!(count(line("region", 1, "ID=NC_1.1:1..9000;gbkey=Src")), 0);
        assert_eq!(count(line("region", 1, "ID=r1")), 1);
        assert_eq!(count(line("region", 5, "ID=r1;gbkey=Src")), 1);
        assert_eq!(count(line("gene", 1, "ID=g1;gbkey=Src")), 1);
    }

    #[test]
    fn labels_each_isoform_with_the_gene_name() {
        let other = "chr1\tsrc\tmRNA\t1001\t1500\t.\t+\t.\tID=t2;Parent=g1;Name=ABC-202";
        let features = features(&[GENE, MRNA, other]);
        let names: Vec<&str> = features.iter().map(Feature::name).collect();
        assert_eq!(names, ["ABC", "ABC"]);
    }

    /// The ID of a transcript is its transcript ID, or the ID of its line without the kind that
    /// Ensembl puts before it.
    #[test]
    fn features_with_the_name_of_a_gene_keep_their_own_id() {
        let of = |attributes: &str| {
            let line = format!("chr1\tsrc\tmRNA\t1001\t2000\t.\t+\t.\t{attributes}");
            let gene = attributes.contains("Parent").then_some(GENE);
            let lines: Vec<&str> = gene.into_iter().chain([line.as_str()]).collect();
            let found = features(&lines);
            (found[0].name().to_owned(), found[0].id().map(str::to_owned))
        };
        let named = |name: &str, id: &str| (name.to_owned(), Some(id.to_owned()));
        assert_eq!(of("ID=t1;Parent=g1;Name=ABC-201"), named("ABC", "t1"));
        assert_eq!(of("ID=transcript:t1;Parent=g1"), named("ABC", "t1"));
        assert_eq!(
            of("ID=rna-NM_1.2;Parent=g1;transcript_id=NM_1.2"),
            named("ABC", "NM_1.2")
        );
        assert_eq!(of("ID=t1"), ("t1".to_owned(), None));
        assert_eq!(of("Name=ABC-201"), ("ABC-201".to_owned(), None));
    }

    #[test]
    fn prefers_the_gene_name_attribute_without_a_gene_line() {
        let line = "chr1\tsrc\ttranscript\t1\t100\t.\t+\t.\tID=t9;gene_name=XYZ;Name=XYZ-201";
        assert_eq!(features(&[line])[0].name(), "XYZ");
    }

    #[test]
    fn transcripts_without_cds_are_not_coding() {
        let features = features(&[MRNA, EXONS[0], EXONS[1]]);
        assert_eq!(features[0].name(), "ABC-201");
        assert_eq!(features[0].coding(), None);
    }

    #[test]
    fn uses_cds_as_blocks_without_exons() {
        let gene = "chr1\tsrc\tgene\t101\t400\t.\t-\t.\tID=g2;Name=dnaA";
        let cds = "chr1\tsrc\tCDS\t101\t400\t.\t-\t0\tParent=g2";
        let expected = Feature::new("g2", region(100, 400), Strand::Reverse)
            .with_label("dnaA")
            .with_blocks(vec![region(100, 400)])
            .with_extra("ID=g2\tName=dnaA");
        assert_eq!(features(&[gene, cds]), [expected]);
    }

    #[test]
    fn keeps_features_without_children_or_parents() {
        let repeat = "chr1\tsrc\trepeat_region\t11\t20\t.\t.\t.\tID=r1";
        assert_eq!(
            features(&[repeat, EXONS[0]]),
            [
                Feature::new("r1", region(10, 20), Strand::Unknown).with_extra("ID=r1"),
                Feature::new("", region(1000, 1200), Strand::Forward).with_extra("Parent=t1"),
            ]
        );
    }
    /// The rows read back with genie's own reader.
    #[test]
    fn written_features_read_back() {
        let region = Region::between;
        let plain = Feature::new("5-HTTLPR; long = L", region(100, 200), Strand::Reverse)
            .with_color(Some([0, 114, 178]));
        let model = Feature::new("tx, first", region(300, 900), Strand::Forward)
            .with_blocks(vec![region(300, 400), region(500, 651), region(800, 900)])
            .with_coding(Some(region(350, 850)));
        let row = |contig, kind, feature, note| super::Row {
            contig,
            kind,
            feature,
            note,
        };
        let rows = [
            row("chr1", "repeat_region", &plain, "14 % of\treaders"),
            row("chr2", "mRNA", &model, ""),
        ];
        let mut bytes = Vec::new();
        super::write(&mut bytes, rows).unwrap();
        let text = String::from_utf8(bytes).unwrap();
        let lines = text.lines().map(|line| super::parse(line).unwrap());
        let records: Vec<super::Record> = lines.flatten().collect();
        assert_eq!(records[0].get("Note"), Some("14 % of\treaders"), "{text}");
        assert_eq!(records[0].get("color"), Some("#0072b2"));
        assert_eq!(records[0].kind, "repeat_region");
        let back = super::assemble(&records);
        let shown = |feature: &Feature| {
            let blocks = feature.blocks().to_vec();
            let name = feature.name().to_owned();
            (name, feature.span(), feature.strand(), blocks)
        };
        assert_eq!(back.len(), 2);
        assert_eq!(shown(&back[0]), shown(&plain));
        assert_eq!(shown(&back[1]), shown(&model));
        assert_eq!(back[1].coding(), model.coding());
        // The first exon has 50 coding bases. So the second exon starts with the last base of a
        // codon, and the third exon starts with a codon.
        for line in [
            "351\t400\t.\t+\t0",
            "501\t651\t.\t+\t1",
            "801\t850\t.\t+\t0",
        ] {
            let line = format!("chr2\tgenie\tCDS\t{line}\tParent=feature2\n");
            assert!(text.contains(&line), "{line}{text}");
        }
    }

    #[test]
    fn phases_follow_the_strand() {
        let pieces = [Region::between(0, 10), Region::between(20, 25)];
        let transcript = |strand| Feature::new("T", region(0, 1_000), strand);
        assert_eq!(super::phases(&pieces, &transcript(Strand::Forward)), [0, 2]);
        assert_eq!(super::phases(&pieces, &transcript(Strand::Reverse)), [1, 0]);
        let cut = transcript(Strand::Forward).with_frame(2);
        assert_eq!(super::phases(&pieces, &cut), [1, 0]);
    }
}
