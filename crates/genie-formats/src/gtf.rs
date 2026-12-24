use std::collections::{HashMap, HashSet};

use crate::Reason;
use crate::gff::{self, Record, columns};

pub fn parse(line: &str) -> Result<Option<Record>, Reason> {
    let Some(columns) = columns(line)? else {
        return Ok(None);
    };
    let mut attributes: Vec<(String, String)> = columns
        .attributes
        .split(';')
        .filter_map(|pair| {
            let (key, value) = pair.trim().split_once(char::is_whitespace)?;
            Some((key.to_owned(), value.trim().trim_matches('"').to_owned()))
        })
        .collect();
    let get = |key: &str| {
        attributes
            .iter()
            .find(|(name, _)| name == key)
            .map(|(_, value)| value.clone())
    };
    let (gene, transcript) = (get("gene_id"), get("transcript_id"));
    let text = gff::text(&attributes);
    let mut parents = Vec::new();
    match columns.kind {
        "gene" => {
            // NCBI has the name in "gene".
            let name = get("gene_name").or_else(|| get("gene"));
            attributes.extend(gene.map(|gene| ("ID".to_owned(), format!("gene:{gene}"))));
            attributes.extend(name.map(|name| ("Name".to_owned(), name)));
        }
        "transcript" => {
            let name = get("transcript_name");
            let id = transcript.map(|transcript| format!("transcript:{transcript}"));
            attributes.extend(id.map(|id| ("ID".to_owned(), id)));
            attributes.extend(name.map(|name| ("Name".to_owned(), name)));
            parents.extend(gene.map(|gene| format!("gene:{gene}")));
        }
        _ => match transcript {
            Some(transcript) => parents.push(format!("transcript:{transcript}")),
            None => parents.extend(gene.map(|gene| format!("gene:{gene}"))),
        },
    }
    Ok(Some(Record {
        contig: columns.contig.to_owned(),
        kind: columns.kind.to_owned(),
        span: columns.span,
        strand: columns.strand,
        phase: columns.phase,
        parents,
        attributes,
        text,
    }))
}

pub fn complete(records: &mut Vec<Record>) {
    let known: HashSet<String> = records
        .iter()
        .filter_map(|record| record.get("ID").map(str::to_owned))
        .collect();
    let mut added: Vec<Record> = Vec::new();
    let mut slots: HashMap<String, usize> = HashMap::new();
    for record in records.iter() {
        let Some(parent) = record
            .parents
            .iter()
            .find(|parent| parent.starts_with("transcript:") && !known.contains(*parent))
        else {
            continue;
        };
        if let Some(&slot) = slots.get(parent) {
            added[slot].span = added[slot].span.hull(record.span);
            continue;
        }
        let gene = record
            .get("gene_id")
            .map(|gene| format!("gene:{gene}"))
            .filter(|gene| known.contains(gene));
        let mut attributes = vec![("ID".to_owned(), parent.clone())];
        attributes.extend(
            record
                .get("gene_name")
                .or_else(|| record.get("gene"))
                .map(|name| ("gene_name".to_owned(), name.to_owned())),
        );
        let text: Vec<&str> = record
            .text
            .split('\t')
            .filter(|pair| !pair.starts_with("exon_"))
            .collect();
        slots.insert(parent.clone(), added.len());
        added.push(Record {
            contig: record.contig.clone(),
            kind: "transcript".to_owned(),
            span: record.span,
            strand: record.strand,
            phase: None,
            parents: gene.into_iter().collect(),
            attributes,
            text: text.join("\t"),
        });
    }
    records.extend(added);
}

#[cfg(test)]
mod tests {
    use genie_core::{Feature, Region, Strand};

    use super::{complete, parse};
    use crate::gff::{Record, assemble};

    const GENE: &str = "chr1\tsrc\tgene\t1001\t2000\t.\t+\t.\tgene_id \"g1\"; gene_name \"ABC\";";
    const TRANSCRIPT: &str = "chr1\tsrc\ttranscript\t1001\t2000\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\"; gene_name \"ABC\"; transcript_name \"ABC-201\";";
    const PARTS: [&str; 5] = [
        "chr1\tsrc\texon\t1001\t1200\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\"; gene_name \"ABC\"; exon_number 1;",
        "chr1\tsrc\texon\t1801\t2000\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\"; gene_name \"ABC\"; exon_number 2;",
        "chr1\tsrc\tCDS\t1101\t1200\t.\t+\t0\tgene_id \"g1\"; transcript_id \"t1\"; gene_name \"ABC\";",
        "chr1\tsrc\tCDS\t1801\t1900\t.\t+\t2\tgene_id \"g1\"; transcript_id \"t1\"; gene_name \"ABC\";",
        "chr1\tsrc\tfive_prime_utr\t1001\t1100\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";",
    ];

    fn region(start: u64, end: u64) -> Region {
        Region::new(start, end).unwrap()
    }

    fn features(lines: &[&str]) -> Vec<Feature> {
        let mut records: Vec<Record> = lines
            .iter()
            .map(|line| parse(line).unwrap().unwrap())
            .collect();
        complete(&mut records);
        assemble(&records)
    }

    fn transcript() -> Feature {
        Feature::new("t1", region(1000, 2000), Strand::Forward)
            .with_label("ABC")
            .with_blocks(vec![region(1000, 1200), region(1800, 2000)])
            .with_coding(Some(region(1100, 1900)))
    }

    #[test]
    fn reads_quoted_and_bare_attributes() {
        let record = parse(PARTS[0]).unwrap().unwrap();
        assert_eq!(record.get("gene_name"), Some("ABC"));
        assert_eq!(record.get("exon_number"), Some("1"));
        assert_eq!(record.parents, ["transcript:t1"]);
        let gene = parse(GENE).unwrap().unwrap();
        assert_eq!(
            (gene.get("ID"), gene.get("Name")),
            (Some("gene:g1"), Some("ABC"))
        );
        assert_eq!(parse("#!genome-build GRCh38"), Ok(None));
    }

    #[test]
    fn assembles_genes_with_transcript_lines() {
        let mut lines = vec![GENE, TRANSCRIPT];
        lines.extend(PARTS);
        let text = "gene_id=g1\ttranscript_id=t1\tgene_name=ABC\ttranscript_name=ABC-201";
        assert_eq!(features(&lines), [transcript().with_extra(text)]);
    }

    #[test]
    fn transcripts_keep_the_attributes_of_the_file() {
        let mut lines = vec![GENE, TRANSCRIPT];
        lines.extend(PARTS);
        assert_eq!(
            features(&lines)[0].extra(),
            "gene_id=g1\ttranscript_id=t1\tgene_name=ABC\ttranscript_name=ABC-201"
        );
        assert_eq!(
            features(&PARTS)[0].extra(),
            "gene_id=g1\ttranscript_id=t1\tgene_name=ABC"
        );
    }

    /// The CDS lines of GTF leave the stop codon out, and the ones of GFF3 have it. An intron can
    /// split a stop codon into two lines.
    #[test]
    fn the_coding_part_has_the_stop_codon() {
        let line = |kind: &str, start: u64, end: u64, strand: char| {
            let ids = "gene_id \"g1\"; transcript_id \"t1\";";
            format!("chr1\tsrc\t{kind}\t{start}\t{end}\t.\t{strand}\t.\t{ids}")
        };
        let coding = |lines: &[String]| {
            let lines: Vec<&str> = lines.iter().map(String::as_str).collect();
            features(&lines)[0].coding().unwrap()
        };
        let exons = |strand| {
            [
                line("exon", 101, 200, strand),
                line("exon", 301, 400, strand),
            ]
        };
        let with = |strand, more: &[(&str, u64, u64)]| {
            let more = more
                .iter()
                .map(|&(kind, start, end)| line(kind, start, end, strand));
            coding(&exons(strand).into_iter().chain(more).collect::<Vec<_>>())
        };
        let (cds, stop) = ("CDS", "stop_codon");
        let found = with('+', &[(cds, 151, 200), (cds, 301, 350), (stop, 351, 353)]);
        assert_eq!(found, Region::between(150, 353));
        let found = with('+', &[(cds, 151, 198), (stop, 199, 200), (stop, 301, 301)]);
        assert_eq!(found, Region::between(150, 301));
        let found = with('-', &[(cds, 154, 200), (cds, 301, 350), (stop, 151, 153)]);
        assert_eq!(found, Region::between(150, 350));
        let inside = "stop_codon_redefined_as_selenocysteine";
        let found = with('+', &[(cds, 151, 200), (cds, 301, 350), (inside, 311, 313)]);
        assert_eq!(found, Region::between(150, 350));
    }

    /// The genes of bacteria have no exon lines in the files of NCBI.
    #[test]
    fn genes_without_exons_have_the_stop_codon_in_their_blocks() {
        let blocks = |strand: char, lines: &[(&str, u64, u64)]| {
            let line = |&(kind, start, end): &(&str, u64, u64)| {
                let ids = "gene_id \"g1\"; transcript_id \"t1\";";
                format!("chr1\tsrc\t{kind}\t{start}\t{end}\t.\t{strand}\t.\t{ids}")
            };
            let lines: Vec<String> = lines.iter().map(line).collect();
            let found = features(&lines.iter().map(String::as_str).collect::<Vec<_>>());
            let ends = |block: &Region| (block.start(), block.end());
            assert_eq!(found[0].coding(), Some(found[0].span()));
            found[0].blocks().iter().map(ends).collect::<Vec<_>>()
        };
        let (cds, stop) = ("CDS", "stop_codon");
        let found = blocks('+', &[(cds, 101, 200), (stop, 201, 203)]);
        assert_eq!(found, [(100, 203)]);
        let found = blocks('-', &[(cds, 104, 200), (stop, 101, 103)]);
        assert_eq!(found, [(100, 200)]);
        // The stop codon can be in two exons, or in an exon of its own.
        let found = blocks('+', &[(cds, 101, 198), (stop, 199, 200), (stop, 301, 301)]);
        assert_eq!(found, [(100, 200), (300, 301)]);
        let found = blocks('-', &[(cds, 301, 400), (stop, 101, 103)]);
        assert_eq!(found, [(100, 103), (300, 400)]);
        // The two parts of a protein whose frame shifts overlap, and they stay two parts.
        let found = blocks('-', &[(cds, 176, 400), (cds, 104, 176), (stop, 101, 103)]);
        assert_eq!(found, [(100, 176), (175, 400)]);
    }

    /// NCBI has the name of a gene in `gene`, and its gene lines have an empty transcript ID.
    #[test]
    fn genes_of_ncbi_have_their_name() {
        let line = |kind: &str, transcript: &str| {
            format!(
                "chr1\tRefSeq\t{kind}\t1001\t2000\t.\t+\t.\tgene_id \"L1\"; transcript_id \"{transcript}\"; gene \"ABC\"; gbkey \"Gene\";"
            )
        };
        let gene = line("gene", "");
        let of = |lines: &[&str]| {
            let (table, names) = crate::features::read_table(
                crate::features::Kind::Gtf,
                lines.join("\n").as_bytes(),
            )
            .unwrap();
            let words =
                |feature: &Feature| (feature.name().to_owned(), feature.id().map(str::to_owned));
            let features: Vec<_> = table.items().map(words).collect();
            let names: Vec<String> = names.into_iter().map(|entry| entry.name).collect();
            (features, names)
        };
        let with = |id: &str| vec![("ABC".to_owned(), Some(id.to_owned()))];
        assert_eq!(of(&[&gene]).0, with("L1"));
        let (features, names) = of(&[
            &gene,
            &line("transcript", "NM_1.1"),
            &line("exon", "NM_1.1"),
        ]);
        assert_eq!(features, with("NM_1.1"));
        assert_eq!(names, ["ABC", "L1", "ABC", "NM_1.1"]);
        assert_eq!(of(&[&line("exon", "NM_1.1")]).0, with("NM_1.1"));
    }

    #[test]
    fn makes_transcripts_that_have_no_line() {
        let text = "gene_id=g1\ttranscript_id=t1\tgene_name=ABC";
        assert_eq!(features(&PARTS), [transcript().with_extra(text)]);
    }
}
