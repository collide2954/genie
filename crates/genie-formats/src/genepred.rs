use std::io::{self, BufRead, Write};

use genie_core::{Feature, Region, Strand};

use crate::bed::{self, number, strand};
use crate::fields::Field;
use crate::text::lines;
use crate::{Error, Reason};

const FIELDS: usize = 10;
const NAME2: usize = 11;
const FRAMES: usize = 14;
const BIG_NAME2: usize = 12;
const BIG_FRAMES: usize = 15;
/// The states of the ends of the coding part of a transcript.
const STATES: [&str; 4] = ["none", "unk", "incmpl", "cmpl"];
/// The names of the columns of a big gene prediction after the name of the gene.
const COLUMNS: [&str; 7] = [
    "cdsStartStat",
    "cdsEndStat",
    "exonFrames",
    "type",
    "geneName",
    "geneName2",
    "geneType",
];

pub fn parse(line: &str) -> Result<Option<(&str, Feature)>, Reason> {
    if line.is_empty() || line.starts_with('#') {
        return Ok(None);
    }
    let all: Vec<&str> = line.split('\t').collect();
    let binned = all.len() > 3 && !is_strand(all[2]) && is_strand(all[3]);
    let fields = &all[usize::from(binned)..];
    if fields.len() < FIELDS {
        return Err(Reason::MissingField);
    }
    let strand = strand(fields[2])?;
    let span = Region::new(number(fields[3])?, number(fields[4])?).ok_or(Reason::BadSpan)?;
    let coding = Region::new(number(fields[5])?, number(fields[6])?).ok_or(Reason::BadSpan)?;
    let count = number(fields[7])?;
    let (starts, ends) = (list(fields[8])?, list(fields[9])?);
    if starts.len() as u64 != count || ends.len() != starts.len() {
        return Err(Reason::BadBlocks);
    }
    let exons = starts
        .into_iter()
        .zip(ends)
        .map(|(start, end)| Region::new(start, end).ok_or(Reason::BadSpan))
        .collect::<Result<Vec<_>, _>>()?;
    let feature = Feature::new(fields[0], span, strand)
        .with_blocks(exons)
        .with_coding((!coding.is_empty()).then_some(coding))
        .with_frame(frame(strand, fields.get(FRAMES)));
    Ok(Some((fields[1], labeled(feature, fields.get(NAME2)))))
}

/// The bases of its first codon that a transcript lacks, from the frames of its exons in the order
/// of the genome. The frame of an exon without coding bases is -1.
fn frame(strand: Strand, frames: Option<&&str>) -> u64 {
    let frames = frames.into_iter().flat_map(|text| text.split(','));
    let mut known = frames.filter_map(|frame| frame.trim().parse::<u64>().ok());
    let first = if strand == Strand::Reverse {
        known.next_back()
    } else {
        known.next()
    };
    first.unwrap_or(0)
}

/// The frames of the exons of a transcript in the order of the genome. Nothing for a transcript
/// that starts with a whole codon, as readers take that without a frame.
fn frames(feature: &Feature) -> String {
    let coding = feature.coding().filter(|_| feature.frame() > 0);
    let Some(coding) = coding else {
        return String::new();
    };
    let blocks = feature.blocks();
    let mut frames = vec![None; blocks.len()];
    let mut before = u64::from(feature.frame());
    for step in 0..blocks.len() {
        let at = match feature.strand() {
            Strand::Reverse => blocks.len() - 1 - step,
            Strand::Forward | Strand::Unknown => step,
        };
        let shared = blocks[at].intersection(coding);
        if let Some(part) = shared.filter(|part| !part.is_empty()) {
            frames[at] = Some(before % 3);
            before += part.len();
        }
    }
    let texts = frames.into_iter().map(|frame| match frame {
        Some(frame) => format!("{frame},"),
        None => "-1,".to_owned(),
    });
    texts.collect::<Vec<_>>().concat()
}

/// The feature of a transcript with the name of its gene. The ID of the transcript stays.
fn labeled(feature: Feature, gene: Option<&&str>) -> Feature {
    match gene.filter(|name| !name.is_empty()) {
        Some(name) => feature.with_label(*name),
        None => feature,
    }
}

pub fn big(line: &str) -> Result<Option<(&str, Feature)>, Reason> {
    Ok(bed::parse(line)?.map(|(contig, feature)| {
        let gene = line.split('\t').nth(BIG_NAME2);
        let frames = line.split('\t').nth(BIG_FRAMES);
        let frame = frame(feature.strand(), frames.as_ref());
        (contig, labeled(feature, gene.as_ref()).with_frame(frame))
    }))
}

/// Reads a BED line, which can have the columns of a big gene prediction after the twelfth.
pub fn bed(line: &str) -> Result<Option<(&str, Feature)>, Reason> {
    let parsed = bed::parse(line)?;
    let is_gene = parsed.as_ref().is_some_and(|(_, feature)| {
        let mut states = feature.extra().split('\t').skip(1);
        [states.next(), states.next()]
            .iter()
            .all(|state| state.is_some_and(|state| STATES.contains(&state)))
    });
    if is_gene { big(line) } else { Ok(parsed) }
}

/// Writes a feature as a BED line, with the ID of a transcript as the name. The name of its gene
/// and the frames of its exons then go in the columns of a big gene prediction.
pub fn write(mut writer: impl Write, contig: &str, feature: &Feature) -> io::Result<()> {
    let (id, gene) = match feature.id() {
        Some(id) => (id, feature.name()),
        None if feature.frame() > 0 => (feature.name(), ""),
        None => return bed::write_features(writer, [(contig, feature)]),
    };
    let mut line = Vec::new();
    bed::write_features(&mut line, [(contig, &feature.clone().with_name(id))])?;
    writer.write_all(line.trim_ascii_end())?;
    let gene = gene.replace(['\t', '\r', '\n'], " ");
    writeln!(writer, "\t{gene}\tnone\tnone\t{}\t\t\t\t", frames(feature))
}

/// The fields of a transcript of a big gene prediction. They are its ID and the columns after the
/// name of the gene, which the feature has as its name.
pub fn fields(feature: &Feature) -> Vec<Field> {
    let id = feature.id().map(|id| Field {
        label: "transcript_id".to_owned(),
        value: id.to_owned(),
    });
    let (_, rest) = feature.extra().split_once('\t').unwrap_or_default();
    let columns = bed::named_fields(rest, &COLUMNS.map(str::to_owned));
    id.into_iter().chain(columns).collect()
}

pub fn read(reader: impl BufRead) -> Result<Vec<(String, Feature)>, Error> {
    let mut rows = Vec::new();
    lines(reader, |number, line| {
        let parsed = parse(line).map_err(|reason| Error::Format {
            line: number,
            reason,
        })?;
        if let Some((contig, feature)) = parsed {
            rows.push((contig.to_owned(), feature));
        }
        Ok(())
    })?;
    Ok(rows)
}

fn is_strand(field: &str) -> bool {
    matches!(field, "+" | "-")
}

fn list(field: &str) -> Result<Vec<u64>, Reason> {
    field
        .split(',')
        .filter(|value| !value.trim().is_empty())
        .map(number)
        .collect()
}

#[cfg(test)]
mod tests {
    use genie_core::{Feature, Region, Strand};

    use super::{bed, big, fields, parse, read, write};
    use crate::fields::Field;
    use crate::{Error, Reason};

    fn region(start: u64, end: u64) -> Region {
        Region::new(start, end).unwrap()
    }

    const SELECT: &str = "585\tNM_001005484.2\tchr1\t+\t65418\t71585\t65564\t70008\t3\t65418,65519,69036,\t65433,65573,71585,\t0\tOR4F5\tcmpl\tcmpl\t-1,0,0,";

    #[test]
    fn reads_ucsc_dumps_with_a_bin_column() {
        let (contig, feature) = parse(SELECT).unwrap().unwrap();
        assert_eq!(contig, "chr1");
        assert_eq!(
            feature,
            Feature::new("NM_001005484.2", region(65_418, 71_585), Strand::Forward)
                .with_label("OR4F5")
                .with_blocks(vec![
                    region(65_418, 65_433),
                    region(65_519, 65_573),
                    region(69_036, 71_585)
                ])
                .with_coding(Some(region(65_564, 70_008)))
        );
    }

    #[test]
    fn reads_plain_gene_predictions_and_keeps_the_name() {
        let line =
            "NR_046018.2\tchr1\t-\t11873\t14409\t14409\t14409\t2\t11873,12612,\t12227,14409,";
        let (contig, feature) = parse(line).unwrap().unwrap();
        assert_eq!(contig, "chr1");
        assert_eq!((feature.name(), feature.id()), ("NR_046018.2", None));
        assert_eq!(feature.strand(), Strand::Reverse);
        assert_eq!(feature.coding(), None);
        assert_eq!(
            feature.blocks(),
            [region(11_873, 12_227), region(12_612, 14_409)]
        );
    }

    #[test]
    fn rejects_bad_lines() {
        for (line, reason) in [
            ("NM_1\tchr1\t+\t10", Reason::MissingField),
            (
                "NM_1\tchr1\t*\t10\t20\t10\t20\t1\t10,\t20,",
                Reason::BadStrand,
            ),
            (
                "NM_1\tchr1\t+\t10\tx\t10\t20\t1\t10,\t20,",
                Reason::BadNumber,
            ),
            (
                "NM_1\tchr1\t+\t30\t20\t20\t20\t1\t20,\t30,",
                Reason::BadSpan,
            ),
            (
                "NM_1\tchr1\t+\t10\t20\t10\t20\t2\t10,\t20,",
                Reason::BadBlocks,
            ),
        ] {
            assert_eq!(parse(line), Err(reason), "{line}");
        }
        assert_eq!(parse("#bin\tname"), Ok(None));
    }

    #[test]
    fn big_gene_predictions_use_the_gene_name() {
        let line = "CP068277.2\t65418\t71585\tNM_001005484.2\t0\t+\t65564\t70008\t0\t3\t15,54,2549,\t0,101,3618,\tOR4F5\tcmpl\tcmpl\t-1,0,0,\tprotein_coding\tOR4F5\tOR4F5\tnone";
        let (contig, feature) = big(line).unwrap().unwrap();
        assert_eq!(contig, "CP068277.2");
        let names = (feature.name(), feature.id());
        assert_eq!(names, ("OR4F5", Some("NM_001005484.2")));
        assert_eq!(feature.blocks().len(), 3);
        assert_eq!(feature.coding(), Some(region(65_564, 70_008)));
        let bare = "chr1\t10\t20\tNM_1\t0\t+\t10\t20\t0\t1\t10,\t0,";
        assert_eq!(big(bare).unwrap().unwrap().1.name(), "NM_1");
    }

    /// The file of the genes of a genome has the ID of each transcript and the name of its gene.
    #[test]
    fn bed_lines_can_have_the_columns_of_gene_predictions() {
        let (contig, feature) = parse(SELECT).unwrap().unwrap();
        let mut bytes = Vec::new();
        write(&mut bytes, contig, &feature).unwrap();
        let line = String::from_utf8(bytes).unwrap();
        assert_eq!(
            line,
            "chr1\t65418\t71585\tNM_001005484.2\t0\t+\t65564\t70008\t0\t3\t15,54,2549,\t0,101,3618,\tOR4F5\tnone\tnone\t\t\t\t\t\n"
        );
        let (_, back) = bed(line.trim_end_matches('\n')).unwrap().unwrap();
        assert_eq!(back.clone().with_extra(""), feature);
        assert_eq!(fields(&back), [field("transcript_id", "NM_001005484.2")]);
        let whole = line.replace("none\tnone\t\t", "cmpl\tincmpl\t0,1,\tcoding");
        let (_, whole) = bed(whole.trim_end_matches('\n')).unwrap().unwrap();
        assert_eq!(
            fields(&whole)[1..],
            [
                field("cdsStartStat", "cmpl"),
                field("cdsEndStat", "incmpl"),
                field("exonFrames", "0,1,"),
                field("type", "coding"),
            ]
        );
        // A transcript without the name of a gene is a line of twelve columns.
        let bare = "chr1\t10\t20\tNM_1\t0\t+\t10\t20\t0\t1\t10,\t0,";
        let (_, feature) = bed(bare).unwrap().unwrap();
        let mut bytes = Vec::new();
        write(&mut bytes, "chr1", &feature).unwrap();
        assert_eq!(String::from_utf8(bytes).unwrap(), format!("{bare}\n"));
        assert_eq!(bed("# note"), Ok(None));
        assert_eq!(bed("chr1\t10"), Err(Reason::MissingField));
    }

    /// A transcript without its start can begin in a codon. The frame of its first coding exon
    /// has the number of the bases that the codon lacks.
    #[test]
    fn the_frame_of_the_first_coding_exon_stays() {
        let line = |strand: &str, frames: &str| {
            format!(
                "NM_1\tchr1\t{strand}\t10\t90\t35\t85\t3\t10,30,70,\t20,50,90,\t0\tGENE1\tincmpl\tcmpl\t{frames}"
            )
        };
        for (strand, frames, wanted) in [
            ("+", "-1,2,2,", 2),
            ("-", "-1,1,1,", 1),
            ("+", "-1,0,0,", 0),
            ("+", "", 0),
            ("-", "-1,-1,-1,", 0),
        ] {
            let line = line(strand, frames);
            let (contig, feature) = parse(&line).unwrap().unwrap();
            assert_eq!(feature.frame(), wanted, "{strand} {frames}");
            for feature in [feature.clone(), feature.clone().with_name("NM_1")] {
                let mut bytes = Vec::new();
                write(&mut bytes, contig, &feature).unwrap();
                let text = String::from_utf8(bytes).unwrap();
                if wanted > 0 {
                    assert!(text.contains(&format!("\t{frames}\t")), "{text}");
                }
                let (_, back) = bed(text.trim_end_matches('\n')).unwrap().unwrap();
                assert_eq!(back.with_extra(""), feature);
            }
        }
        let ends = [Strand::Forward, Strand::Reverse, Strand::Unknown];
        let ends = ends.map(|strand| super::frame(strand, Some(&"-1,2,1,-1,")));
        assert_eq!(ends, [2, 1, 2]);
        let bare = parse(&line("+", "-1,2,2,")).unwrap().unwrap().1;
        let bare = Feature::new("NM_1", bare.span(), bare.strand())
            .with_blocks(bare.blocks().to_vec())
            .with_coding(bare.coding())
            .with_frame(2);
        let mut bytes = Vec::new();
        write(&mut bytes, "chr1", &bare).unwrap();
        let text = String::from_utf8(bytes).unwrap();
        let (_, back) = bed(text.trim_end_matches('\n')).unwrap().unwrap();
        assert_eq!(back.with_extra(""), bare);
    }

    /// The columns after the twelfth can mean anything. The two states show a gene prediction.
    #[test]
    fn other_bed_lines_keep_their_name() {
        let names = |rest: &str| {
            let line = format!("chr1\t10\t20\tNM_1\t0\t+\t10\t20\t0\t1\t10,\t0,{rest}");
            let (_, feature) = bed(&line).unwrap().unwrap();
            (feature.name().to_owned(), feature.id().map(str::to_owned))
        };
        let gene = ("GENE1".to_owned(), Some("NM_1".to_owned()));
        for states in ["cmpl\tcmpl", "incmpl\tnone", "unk\tunk"] {
            assert_eq!(names(&format!("\tGENE1\t{states}\t0")), gene);
        }
        let own = ("NM_1".to_owned(), None);
        for rest in [
            "",
            "\tGENE1",
            "\tGENE1\tcmpl",
            "\tGENE1\tcmpl\t5",
            "\tGENE1\t5\tcmpl",
            "\t\tcmpl\tcmpl",
        ] {
            assert_eq!(names(rest), own, "{rest}");
        }
    }

    fn field(label: &str, value: &str) -> Field {
        Field {
            label: label.to_owned(),
            value: value.to_owned(),
        }
    }

    #[test]
    fn tables_read_with_line_numbers() {
        let text = format!("{SELECT}\n{SELECT}\n");
        let rows = read(text.as_bytes()).unwrap();
        assert_eq!(rows.len(), 2);
        assert_eq!(rows[1].0, "chr1");
        let error = read("NM_1\tchr1\t+\n".as_bytes()).unwrap_err();
        assert!(matches!(error, Error::Format { line: 1, .. }));
    }
}
