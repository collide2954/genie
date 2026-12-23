use std::collections::{HashMap, HashSet};
use std::io::{BufRead, Read, Seek};

use genie_core::{Feature, Region};

pub use crate::table::Table;
use crate::{Error, Reason, bgzf::Bgzf, genepred, gff, gtf, paf, psl, tabix::Index};

const PASSES: usize = 4;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Entry {
    pub name: String,
    pub contig: String,
    pub span: Region,
}

pub fn names(kind: Kind, mut reader: impl BufRead) -> Result<Vec<Entry>, Error> {
    let mut found = Vec::new();
    let mut bytes = Vec::new();
    loop {
        bytes.clear();
        if reader.read_until(b'\n', &mut bytes)? == 0 {
            break;
        }
        let text = String::from_utf8_lossy(&bytes);
        let line = text.trim_end_matches(['\n', '\r']);
        if line.starts_with("##FASTA") {
            break;
        }
        match kind.lines() {
            Some(parse) => {
                if let Ok(Some((contig, feature))) = parse(line) {
                    found.extend(entries(contig, &feature));
                }
            }
            None => {
                if let Ok(Some(record)) = kind.records()(line) {
                    found.extend(record_entries(&record));
                }
            }
        }
    }
    Ok(found)
}

/// The names that find a feature. They are its name, its own ID, as the ID of a transcript, and
/// the locus tag of its gene.
pub fn entries(contig: &str, feature: &Feature) -> Vec<Entry> {
    let mut fields = feature.extra().split('\t');
    let tag = fields.find_map(|field| field.strip_prefix("locus_tag="));
    let names = [Some(feature.name()), feature.id(), tag];
    named(contig, feature.span(), names)
}

fn record_entries(record: &gff::Record) -> Vec<Entry> {
    if gff::is_part(&record.kind) {
        return Vec::new();
    }
    let name = ["Name", "gene_name", "gene"]
        .iter()
        .find_map(|key| record.get(key));
    let names = [name, gff::own_id(record), record.get("locus_tag")];
    named(&record.contig, record.span, names)
}

/// An entry for each name, without the empty ones and the ones that are there already.
fn named(contig: &str, span: Region, names: [Option<&str>; 3]) -> Vec<Entry> {
    let mut found: Vec<Entry> = Vec::new();
    for name in names.into_iter().flatten() {
        if !name.is_empty() && found.iter().all(|entry| entry.name != name) {
            found.push(Entry {
                name: name.to_owned(),
                contig: contig.to_owned(),
                span,
            });
        }
    }
    found
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Kind {
    Bed,
    Gff,
    Gtf,
    /// The pairwise alignments of minimap2 and other aligners, on their target.
    Paf,
    /// The alignments of BLAT, on their target.
    Psl,
}

type Parse = fn(&str) -> Result<Option<gff::Record>, Reason>;
/// A parser of a line with one feature, which gives the contig and the feature.
type Line = fn(&str) -> Result<Option<(&str, Feature)>, Reason>;

impl Kind {
    pub fn of(name: &str) -> Option<Self> {
        let name = name.to_ascii_lowercase();
        let stem = name
            .strip_suffix(".gz")
            .or_else(|| name.strip_suffix(".bgz"))
            .unwrap_or(&name);
        match stem.rsplit_once('.')?.1 {
            "bed" => Some(Self::Bed),
            "gff" | "gff3" => Some(Self::Gff),
            "gtf" => Some(Self::Gtf),
            "paf" => Some(Self::Paf),
            "psl" => Some(Self::Psl),
            _ => None,
        }
    }

    /// The parser of BED, PAF and PSL, the kinds with one feature on each line. GFF and GTF files
    /// join several lines into a feature.
    fn lines(self) -> Option<Line> {
        match self {
            Self::Bed => Some(genepred::bed),
            Self::Paf => Some(paf::parse),
            Self::Psl => Some(psl::parse),
            Self::Gff | Self::Gtf => None,
        }
    }

    fn records(self) -> Parse {
        if self == Self::Gtf {
            gtf::parse
        } else {
            gff::parse
        }
    }

    fn assemble(self, mut records: Vec<gff::Record>) -> Vec<Feature> {
        if self == Self::Gtf {
            gtf::complete(&mut records);
        }
        gff::assemble(&records)
    }
}

pub fn read_table(
    kind: Kind,
    mut reader: impl BufRead,
) -> Result<(Table<Feature>, Vec<Entry>), Error> {
    let mut rows = Vec::new();
    let mut names = Vec::new();
    let mut groups: Vec<(String, Vec<gff::Record>)> = Vec::new();
    let mut slots = HashMap::new();
    let mut bytes = Vec::new();
    let mut number = 0;
    loop {
        bytes.clear();
        if reader.read_until(b'\n', &mut bytes)? == 0 {
            break;
        }
        number += 1;
        let text = String::from_utf8_lossy(&bytes);
        let line = text.trim_end_matches(['\n', '\r']);
        if line.starts_with("##FASTA") {
            break;
        }
        let failed = |reason| Error::Format {
            line: number,
            reason,
        };
        match kind.lines() {
            Some(parse) => {
                if let Some((contig, feature)) = parse(line).map_err(failed)? {
                    names.extend(entries(contig, &feature));
                    rows.push((contig.to_owned(), feature.span(), feature));
                }
            }
            None => {
                if let Some(record) = kind.records()(line).map_err(failed)? {
                    names.extend(record_entries(&record));
                    let slot = *slots.entry(record.contig.clone()).or_insert_with(|| {
                        groups.push((record.contig.clone(), Vec::new()));
                        groups.len() - 1
                    });
                    groups[slot].1.push(record);
                }
            }
        }
    }
    for (contig, records) in groups {
        for feature in kind.assemble(records) {
            rows.push((contig.clone(), feature.span(), feature));
        }
    }
    Ok((Table::new(rows), names))
}

/// The lines of GFF3 or GTF text that a part of a contig needs, as a page of the web viewer takes
/// them. They are the lines of the features that overlap the part, and all parts of their
/// transcripts, also the exons outside the part. Comments, other contigs and the sequences after
/// `##FASTA` stay out.
pub fn cut(
    kind: Kind,
    mut reader: impl BufRead,
    on: &dyn Fn(&str) -> bool,
    part: Region,
) -> Result<String, Error> {
    let mut found: Vec<(String, gff::Record)> = Vec::new();
    let mut bytes = Vec::new();
    let mut number = 0;
    loop {
        bytes.clear();
        if reader.read_until(b'\n', &mut bytes)? == 0 {
            break;
        }
        number += 1;
        let text = String::from_utf8_lossy(&bytes);
        let line = text.trim_end_matches(['\n', '\r']);
        if line.starts_with("##FASTA") {
            break;
        }
        let record = kind.records()(line).map_err(|reason| Error::Format {
            line: number,
            reason,
        })?;
        if let Some(record) = record.filter(|record| on(&record.contig)) {
            found.push((line.to_owned(), record));
        }
    }
    let mut hulls: HashMap<&str, Region> = HashMap::new();
    for (_, record) in &found {
        for parent in &record.parents {
            let hull = hulls.entry(parent.as_str()).or_insert(record.span);
            *hull = hull.hull(record.span);
        }
    }
    let ids = found
        .iter()
        .filter(|(_, record)| record.span.overlaps(part))
        .filter_map(|(_, record)| record.get("ID"));
    let kept: HashSet<&str> = hulls
        .iter()
        .filter(|(_, hull)| hull.overlaps(part))
        .map(|(parent, _)| *parent)
        .chain(ids)
        .collect();
    let mut lines = String::new();
    for (line, record) in &found {
        let joined = gff::is_part(&record.kind)
            && record
                .parents
                .iter()
                .any(|parent| kept.contains(parent.as_str()));
        if record.span.overlaps(part) || joined {
            lines.push_str(line);
            lines.push('\n');
        }
    }
    Ok(lines)
}

pub fn query<R: Read + Seek>(
    kind: Kind,
    index: &Index,
    reader: &mut Bgzf<R>,
    contig: &str,
    region: Region,
) -> Result<(Region, Vec<Feature>), Error> {
    if let Some(parse) = kind.lines() {
        let mut features = Vec::new();
        index.query(reader, contig, region, |line| {
            if let Some((_, feature)) = parse(line).map_err(Error::Invalid)? {
                features.push(feature);
            }
            Ok(())
        })?;
        return Ok((region, features));
    }
    let mut wanted = region;
    for pass in 1.. {
        let mut records = Vec::new();
        index.query(reader, contig, wanted, |line| {
            if let Some(record) = kind.records()(line).map_err(Error::Invalid)? {
                records.push(record);
            }
            Ok(())
        })?;
        let hull = records
            .iter()
            .fold(wanted, |hull, record| hull.hull(record.span));
        if hull == wanted || pass == PASSES {
            return Ok((wanted, kind.assemble(records)));
        }
        wanted = hull;
    }
    unreachable!()
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;

    use genie_core::{Feature, Region, Strand};

    use super::{Entry, Kind, Table, cut, entries, names, query, read_table};
    use crate::Error;
    use crate::{
        bgzf::{
            Bgzf,
            tests::{block, file},
        },
        tabix::tests::{BED, Bins, GFF, PAF, PSL, index},
    };

    /// A cut has the lines of the features that overlap the part, with all lines of the parts of
    /// their transcripts. A GTF file without transcript lines keeps a transcript whose exons are
    /// on the two sides of the part.
    #[test]
    fn cuts_keep_the_lines_of_the_transcripts_in_a_part() {
        let near = [
            "chr1\tsrc\tgene\t1001\t5000\t.\t+\t.\tID=g1;Name=ABC",
            "chr1\tsrc\tmRNA\t1001\t5000\t.\t+\t.\tID=t1;Parent=g1",
            "chr1\tsrc\texon\t1001\t1200\t.\t+\t.\tParent=t1",
            "chr1\tsrc\texon\t4801\t5000\t.\t+\t.\tParent=t1",
        ];
        let gff = format!(
            "##gff-version 3\n{}\r\n{}\n{}\n{}\n\
             chr1\tsrc\tmRNA\t4001\t5000\t.\t+\t.\tID=t2;Parent=g1\n\
             chr1\tsrc\texon\t4001\t5000\t.\t+\t.\tParent=t2\n\
             chr1\tsrc\tgene\t9001\t9500\t.\t-\t.\tID=g2\n\
             2\tsrc\tgene\t1001\t2000\t.\t+\t.\tID=g3\n##FASTA\n>chr1\nACGT\n",
            near[0], near[1], near[2], near[3]
        );
        let on = |name: &str| name == "chr1";
        let part = Region::between(1_500, 2_000);
        let lines = cut(Kind::Gff, gff.as_bytes(), &on, part).unwrap();
        assert_eq!(lines, format!("{}\n", near.join("\n")));
        let exons = "chr1\tsrc\texon\t1001\t1200\t.\t-\t.\tgene_id \"g1\"; transcript_id \"t1\";\n\
            chr1\tsrc\texon\t2501\t2600\t.\t-\t.\tgene_id \"g1\"; transcript_id \"t1\";\n";
        let other = "chr1\tsrc\texon\t3001\t3100\t.\t-\t.\tgene_id \"g2\"; transcript_id \"t2\";\n";
        let gtf = format!("{exons}{other}");
        assert_eq!(cut(Kind::Gtf, gtf.as_bytes(), &on, part).unwrap(), exons);
        let broken =
            "chr1\tsrc\tgene\t1\t10\t.\t+\t.\tID=a\nchr1\tsrc\tgene\tten\t20\t.\t+\t.\tID=b\n";
        let error = cut(Kind::Gff, broken.as_bytes(), &on, part).unwrap_err();
        assert!(matches!(error, Error::Format { line: 2, .. }), "{error:?}");
    }

    fn region(start: u64, end: u64) -> Region {
        Region::new(start, end).unwrap()
    }

    fn run(kind: Kind, lines: &[&str], wanted: Region) -> (Region, Vec<Feature>) {
        let text: String = lines.iter().flat_map(|line| [*line, "\n"]).collect();
        let end = (block(text.as_bytes()).len() as u64) << 16;
        let bins: Bins = &[(0, &[(0, end)])];
        let preset = match kind {
            Kind::Bed => BED,
            Kind::Gff | Kind::Gtf => GFF,
            Kind::Paf => PAF,
            Kind::Psl => PSL,
        };
        let index = index(preset, &["chr1"], &[(bins, &[0])]);
        let mut reader = Bgzf::new(Cursor::new(file(&[text.as_bytes()])));
        query(kind, &index, &mut reader, "chr1", wanted).unwrap()
    }

    fn entry(name: &str, contig: &str, start: u64, end: u64) -> Entry {
        Entry {
            name: name.to_owned(),
            contig: contig.to_owned(),
            span: region(start, end),
        }
    }

    #[test]
    fn reads_names_from_bed_lines() {
        let text =
            "#chrom\nchr1\t10\t20\tgeneA\nchr1\t30\t40\nchr1\tx\t9\tbad\nchr2\t5\t9\tgeneB\r\n";
        assert_eq!(
            names(Kind::Bed, text.as_bytes()).unwrap(),
            [entry("geneA", "chr1", 10, 20), entry("geneB", "chr2", 5, 9)]
        );
        let gene = "chr1\t10\t20\tNM_1.2\t0\t+\t10\t20\t0\t1\t10,\t0,\tgeneA\tcmpl\tcmpl\t0,";
        assert_eq!(
            names(Kind::Bed, gene.as_bytes()).unwrap(),
            [
                entry("geneA", "chr1", 10, 20),
                entry("NM_1.2", "chr1", 10, 20)
            ]
        );
    }

    #[test]
    fn reads_gene_and_transcript_names_from_gff_lines() {
        let text = [
            "##gff-version 3",
            "chr1\t.\tgene\t1001\t2000\t.\t+\t.\tID=g1;Name=ABC",
            "chr1\t.\tmRNA\t1001\t2000\t.\t+\t.\tID=t1;Parent=g1;Name=ABC-201",
            "chr1\t.\texon\t1001\t1200\t.\t+\t.\tParent=t1;Name=exon1",
            "chr1\t.\tlnc_RNA\t3001\t4000\t.\t-\t.\tID=t2;gene_name=XYZ",
            "##FASTA",
            ">chr1",
            "ACGT",
        ]
        .join("\n");
        assert_eq!(
            names(Kind::Gff, text.as_bytes()).unwrap(),
            [
                entry("ABC", "chr1", 1_000, 2_000),
                entry("g1", "chr1", 1_000, 2_000),
                entry("ABC-201", "chr1", 1_000, 2_000),
                entry("t1", "chr1", 1_000, 2_000),
                entry("XYZ", "chr1", 3_000, 4_000),
                entry("t2", "chr1", 3_000, 4_000),
            ]
        );
        let transcript = "chr1\t.\ttranscript\t1001\t2000\t.\t+\t.\tgene_id \"g1\"; transcript_id \"NM_1.2\"; gene_name \"ABC\";";
        assert_eq!(
            names(Kind::Gtf, transcript.as_bytes()).unwrap(),
            [
                entry("ABC", "chr1", 1_000, 2_000),
                entry("NM_1.2", "chr1", 1_000, 2_000),
            ]
        );
    }

    /// People know the genes of bacteria by their locus tags, as b0149 for mrcB of E. coli.
    #[test]
    fn locus_tags_are_names() {
        let line = |attributes: &str| {
            let line = format!("chr1\t.\tgene\t1001\t2000\t.\t+\t.\t{attributes}");
            let found = names(Kind::Gff, line.as_bytes()).unwrap();
            assert!(
                found
                    .iter()
                    .all(|found| found.span == Region::between(1_000, 2_000))
            );
            found
                .into_iter()
                .map(|found| found.name)
                .collect::<Vec<_>>()
        };
        assert_eq!(
            line("ID=gene-b0149;Name=mrcB;locus_tag=b0149"),
            ["mrcB", "gene-b0149", "b0149"]
        );
        assert_eq!(
            line("ID=gene-YOL153C;Name=YOL153C;locus_tag=YOL153C"),
            ["YOL153C", "gene-YOL153C"]
        );
        let feature = |extra: &str| {
            let feature = Feature::new("NP_1.1", Region::between(1_000, 2_000), Strand::Forward)
                .with_label("mrcB")
                .with_extra(extra);
            let found = entries("chr1", &feature);
            found
                .into_iter()
                .map(|found| found.name)
                .collect::<Vec<_>>()
        };
        let extra = "type=CDS\tgene=mrcB\tlocus_tag=b0149\tcodon_start=1";
        assert_eq!(feature(extra), ["mrcB", "NP_1.1", "b0149"]);
        assert_eq!(feature("type=CDS\told_locus_tag=x"), ["mrcB", "NP_1.1"]);
    }

    #[test]
    fn knows_kinds_by_name() {
        assert_eq!(Kind::of("genes.bed.gz"), Some(Kind::Bed));
        assert_eq!(Kind::of("Genes.BED"), Some(Kind::Bed));
        assert_eq!(Kind::of("gencode.gff3.gz"), Some(Kind::Gff));
        assert_eq!(Kind::of("refseq.gff.bgz"), Some(Kind::Gff));
        assert_eq!(Kind::of("asm.paf.gz"), Some(Kind::Paf));
        assert_eq!(Kind::of("calls.vcf.gz"), None);
    }

    #[test]
    fn paf_files_give_alignments_on_their_target_with_the_query_names() {
        let lines = [
            "q1\t500\t0\t100\t+\tchr1\t1000\t10\t110\t95\t100\t60",
            "q2\t500\t0\t100\t-\tchr1\t1000\t300\t400\t99\t100\t60",
            "q3\t500\t0\t100\t+\tchr2\t1000\t10\t110\t99\t100\t60",
        ];
        let text: String = lines.iter().flat_map(|line| [*line, "\n"]).collect();
        let (table, found) = read_table(Kind::Paf, text.as_bytes()).unwrap();
        assert_eq!(
            found,
            [
                entry("q1", "chr1", 10, 110),
                entry("q2", "chr1", 300, 400),
                entry("q3", "chr2", 10, 110)
            ]
        );
        let near = table.query("chr1", region(250, 350));
        assert_eq!(near.len(), 1);
        assert_eq!(near[0].name(), "q2");
        let (_, indexed) = run(Kind::Paf, &lines[..2], region(0, 200));
        assert_eq!(indexed.len(), 1);
        assert_eq!(indexed[0].name(), "q1");
    }

    #[test]
    fn queries_bed_features_in_a_region() {
        let lines = ["chr1\t10\t20\ta", "chr1\t30\t40\tb", "chr1\t50\t60\tc"];
        let (loaded, features) = run(Kind::Bed, &lines, region(25, 45));
        assert_eq!(loaded, region(25, 45));
        assert_eq!(
            features,
            [Feature::new("b", region(30, 40), Strand::Unknown)]
        );
    }

    fn table(kind: Kind, lines: &[&str]) -> Result<Table<Feature>, Error> {
        let text: String = lines.iter().flat_map(|line| [*line, "\n"]).collect();
        read_table(kind, text.as_bytes()).map(|(table, _)| table)
    }

    #[test]
    fn tables_give_the_names_of_the_same_read() {
        let bed = "#chrom\nchr1\t10\t20\tgeneA\nchr1\t30\t40\nchr2\t5\t9\tgeneB\n";
        let gff = [
            "##gff-version 3",
            "chr1\t.\tgene\t1001\t2000\t.\t+\t.\tID=g1;Name=ABC",
            "chr1\t.\tmRNA\t1001\t2000\t.\t+\t.\tID=t1;Parent=g1;Name=ABC-201",
            "chr1\t.\texon\t1001\t1200\t.\t+\t.\tParent=t1;Name=exon1",
            "chr1\t.\tlnc_RNA\t3001\t4000\t.\t-\t.\tID=t2;gene_name=XYZ",
            "",
        ]
        .join("\n");
        for (kind, text) in [(Kind::Bed, bed), (Kind::Gff, gff.as_str())] {
            let (_, found) = read_table(kind, text.as_bytes()).unwrap();
            assert_eq!(found, names(kind, text.as_bytes()).unwrap());
            assert!(found.len() >= 2);
        }
    }

    fn named(features: &[Feature]) -> Vec<&str> {
        features.iter().map(Feature::name).collect()
    }

    #[test]
    fn tables_hold_bed_features_by_contig() {
        let lines = [
            "track name=genes",
            "chr2\t5\t9\tz",
            "chr1\t30\t40\tb",
            "chr1\t0\t1000\tlong",
            "chr1\t10\t20\ta",
        ];
        let table = table(Kind::Bed, &lines).unwrap();
        assert_eq!(table.contigs(), ["chr2", "chr1"]);
        assert_eq!(named(&table.query("chr1", region(25, 45))), ["long", "b"]);
        assert_eq!(named(&table.query("chr1", region(500, 600))), ["long"]);
        assert_eq!(table.query("chrX", region(0, 10)), []);
    }

    #[test]
    fn tables_assemble_gff_transcripts() {
        let lines = [
            "##gff-version 3",
            "chr1\t.\tgene\t1001\t9000\t.\t+\t.\tID=g1;Name=ABC",
            "chr1\t.\tmRNA\t1001\t9000\t.\t+\t.\tID=t1;Parent=g1",
            "chr1\t.\texon\t1001\t1200\t.\t+\t.\tParent=t1",
            "chr1\t.\texon\t8801\t9000\t.\t+\t.\tParent=t1",
            "##FASTA",
            ">chr1",
        ];
        let table = table(Kind::Gff, &lines).unwrap();
        let expected = Feature::new("t1", region(1_000, 9_000), Strand::Forward)
            .with_label("ABC")
            .with_blocks(vec![region(1_000, 1_200), region(8_800, 9_000)])
            .with_coding(None)
            .with_extra("ID=t1\tParent=g1");
        assert_eq!(table.query("chr1", region(4_000, 5_000)), [expected]);
    }

    #[test]
    fn tables_name_the_bad_line() {
        let lines = ["chr1\t10\t20\ta", "chr1\tx\t9\tbad"];
        assert!(matches!(
            table(Kind::Bed, &lines),
            Err(Error::Format { line: 2, .. })
        ));
    }

    #[test]
    fn widens_gff_queries_to_whole_transcripts() {
        let lines = [
            "chr1\t.\tgene\t1001\t9000\t.\t+\t.\tID=g1;Name=ABC",
            "chr1\t.\tmRNA\t1001\t9000\t.\t+\t.\tID=t1;Parent=g1",
            "chr1\t.\texon\t1001\t1200\t.\t+\t.\tParent=t1",
            "chr1\t.\texon\t8801\t9000\t.\t+\t.\tParent=t1",
        ];
        let (loaded, features) = run(Kind::Gff, &lines, region(4_000, 5_000));
        assert_eq!(loaded, region(1_000, 9_000));
        let expected = Feature::new("t1", region(1_000, 9_000), Strand::Forward)
            .with_label("ABC")
            .with_blocks(vec![region(1_000, 1_200), region(8_800, 9_000)])
            .with_coding(None)
            .with_extra("ID=t1\tParent=g1");
        assert_eq!(features, [expected]);
    }
}
