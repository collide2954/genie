//! The data of the tracks of a viewer. A page gives each track as bytes, plain or compressed with
//! gzip. The viewer reads the part of a file on the contig of its view.

use std::io::Cursor;

use genie_core::alignment::Alignment;
use genie_core::contact::ContactMap;
use genie_core::interaction::Interaction;
use genie_core::signal::Summary;
use genie_core::variant::Variant;
use genie_core::{Feature, Region, same_contig};
use genie_formats::features::{self, Kind};
use genie_formats::{Error, bam, bbi, bed, bedgraph, bedpe, contacts, gzip, signals, vcf};

/// The most bytes of the reads of a track that the viewer inflates.
const MOST_READS: usize = 256 << 20;

/// The text of the bytes of a track. Bytes that start as a gzip file are inflated first.
pub fn text(bytes: &[u8]) -> Result<String, String> {
    let plain = if bytes.starts_with(&[0x1F, 0x8B]) {
        gzip::inflate(bytes).map_err(|error| format!("The gzip data cannot be read. {error}"))?
    } else {
        bytes.to_vec()
    };
    String::from_utf8(plain).map_err(|_| "The data is not UTF-8 text.".to_owned())
}

/// The bytes of data that a page gives as text or as a data URL. A data URL holds base64 or
/// percent-encoded bytes, as in the script of the viewer. Faults name the data by the words of
/// `what`.
pub fn bytes_of(data: &str, what: &str) -> Result<Vec<u8>, String> {
    let Some(rest) = data.strip_prefix("data:") else {
        return Ok(data.as_bytes().to_vec());
    };
    let (header, body) = rest
        .split_once(',')
        .ok_or_else(|| format!("The data URL of {what} has no comma."))?;
    if header.to_ascii_lowercase().ends_with(";base64") {
        unbase64(body).ok_or_else(|| format!("The data URL of {what} is not base64."))
    } else {
        Ok(unpercent(body))
    }
}

/// The bytes of base64 text. Spaces and line ends do not count. Nothing when the text is not
/// base64.
fn unbase64(text: &str) -> Option<Vec<u8>> {
    let letters: Vec<u8> = text
        .bytes()
        .filter(|byte| !byte.is_ascii_whitespace())
        .collect();
    let body = letters
        .strip_suffix(b"==")
        .or_else(|| letters.strip_suffix(b"="))
        .unwrap_or(&letters);
    if body.len() % 4 == 1 {
        return None;
    }
    let mut bytes = Vec::with_capacity(body.len() / 4 * 3 + 2);
    for chunk in body.chunks(4) {
        let mut group = 0_u32;
        for letter in chunk {
            let value = match letter {
                b'A'..=b'Z' => letter - b'A',
                b'a'..=b'z' => letter - b'a' + 26,
                b'0'..=b'9' => letter - b'0' + 52,
                b'+' => 62,
                b'/' => 63,
                _ => return None,
            };
            group = (group << 6) | u32::from(value);
        }
        group <<= 6 * (4 - chunk.len());
        let [_, first, second, third] = group.to_be_bytes();
        bytes.extend_from_slice(&[first, second, third][..chunk.len() - 1]);
    }
    Some(bytes)
}

/// The bytes of percent-encoded text. A percent sign and two hex digits give one byte, and other
/// text stays as it is.
fn unpercent(text: &str) -> Vec<u8> {
    let bytes = text.as_bytes();
    let digit = |at: usize| {
        bytes
            .get(at)
            .and_then(|byte| char::from(*byte).to_digit(16))
    };
    let mut plain = Vec::with_capacity(bytes.len());
    let mut at = 0;
    while at < bytes.len() {
        if bytes[at] == b'%'
            && let (Some(high), Some(low)) = (digit(at + 1), digit(at + 2))
        {
            plain.push((high * 16 + low) as u8);
            at += 3;
        } else {
            plain.push(bytes[at]);
            at += 1;
        }
    }
    plain
}

/// The features of BED text on a contig.
pub fn bed_features(text: &str, contig: &str) -> Result<Vec<Feature>, String> {
    let mut features = Vec::new();
    for (index, line) in text.lines().enumerate() {
        match bed::parse(line.trim_end_matches('\r')) {
            Ok(Some((name, feature))) if same_contig(name, contig) => features.push(feature),
            Ok(_) => {}
            Err(reason) => {
                return Err(format!(
                    "Line {} of the BED data cannot be read. {reason}",
                    index + 1
                ));
            }
        }
    }
    Ok(features)
}

/// The features of GFF3 or GTF text on a contig. The lines of a transcript make one feature, as in
/// the app.
pub fn gff_features(text: &str, contig: &str, kind: Kind) -> Result<Vec<Feature>, String> {
    let format = if kind == Kind::Gtf { "GTF" } else { "GFF3" };
    let (table, _) = features::read_table(kind, text.as_bytes()).map_err(|error| match error {
        Error::Format { line, reason } => {
            format!("Line {line} of the {format} data cannot be read. {reason}")
        }
        error => format!("The {format} data cannot be read. {error}"),
    })?;
    let whole = Region::between(0, u64::MAX);
    Ok(table
        .contigs()
        .iter()
        .filter(|name| same_contig(name, contig))
        .flat_map(|name| table.query(name, whole))
        .collect())
}

/// The header of VCF text and its variants on a contig.
pub fn vcf_variants(text: &str, contig: &str) -> Result<(vcf::Header, Vec<Variant>), String> {
    let (header, table) = vcf::read_table(text.as_bytes())
        .map_err(|error| format!("The VCF data cannot be read. {error}"))?;
    let everything = Region::new(0, u64::MAX).unwrap_or_else(|| unreachable!());
    let variants = table
        .contigs()
        .iter()
        .find(|name| same_contig(name, contig))
        .map(|name| table.query(name, everything))
        .unwrap_or_default();
    Ok((header, variants))
}

/// The signal of bedGraph text on a contig in a part of it.
pub fn bedgraph_signal(text: &str, contig: &str, part: Region) -> Result<Vec<Summary>, String> {
    let table = bedgraph::read_table(text.as_bytes())
        .map_err(|error| format!("The bedGraph data cannot be read. {error}"))?;
    let names = table.contigs();
    let name = names.iter().find(|name| same_contig(name, contig));
    Ok(name.map_or_else(Vec::new, |name| table.query(name, part)))
}

/// The signal of bigWig data on a contig in a part of it. The data is a cut of a signal that
/// genie-cli or the app makes, or a bigWig file. A cut is gzip data, and a bigWig file is not.
pub fn bigwig_signal(bytes: &[u8], contig: &str, part: Region) -> Result<Vec<Summary>, String> {
    let fault = |error| format!("The bigWig data cannot be read. {error}");
    if bytes.starts_with(&[0x1F, 0x8B]) {
        let cut = signals::read(bytes).map_err(fault)?;
        let found = same_contig(&cut.contig, contig);
        return Ok(if found { cut.summaries } else { Vec::new() });
    }
    let mut reader = Cursor::new(bytes);
    let index = bbi::Index::read(&mut reader).map_err(fault)?;
    let names = index.names();
    let name = names.iter().find(|name| same_contig(name, contig));
    index
        .cut(
            &mut reader,
            name.map_or(contig, String::as_str),
            part,
            signals::MOST,
        )
        .map_err(fault)
}

/// A Hi-C map and the normalization of its values, from a cut of a map that genie-cli or the app
/// makes. The viewer cannot read the file of a map.
pub fn contact_map(bytes: &[u8]) -> Result<(ContactMap, String), String> {
    // The file of a map is no text, so a fault of its bytes also tells how to make a cut.
    let text = text(bytes).map_err(|_| contacts::NOT_A_CUT.to_owned())?;
    contacts::read(&text).ok_or_else(|| contacts::NOT_A_CUT.to_owned())
}

/// The links of BEDPE text with an end on a contig in a part of it, and the names of the columns
/// after column 10. A link over the part comes too.
pub fn bedpe_links(
    text: &str,
    contig: &str,
    part: Region,
) -> Result<(Vec<Interaction>, Vec<String>), String> {
    let found = bedpe::read_table(text.as_bytes())
        .map_err(|error| format!("The BEDPE data cannot be read. {error}"))?;
    let names = found.table.contigs();
    let name = names.iter().find(|name| same_contig(name, contig));
    let links = name.map_or_else(Vec::new, |name| found.table.query(name, part));
    Ok((links, found.columns))
}

/// The reads of BAM data, such as a cut of a BAM file that genie-cli makes. They are the reads on
/// a contig in a part of it or at its edges, as in the images of the app. The data also gives the
/// names of its contigs, for the mates of reads, and the place of the contig in them. The data is
/// plain or compressed with BGZF.
pub fn bam_reads(bytes: &[u8], contig: &str, part: Region) -> Result<Reads, String> {
    let fault = |error| format!("The BAM data cannot be read. {error}");
    let plain = if bytes.starts_with(&[0x1F, 0x8B]) {
        gzip::inflate_within(bytes, MOST_READS).map_err(fault)?
    } else {
        bytes.to_vec()
    };
    let mut reader = plain.as_slice();
    let header = bam::header(&mut reader).map_err(fault)?;
    let names: Vec<String> = header
        .references
        .into_iter()
        .map(|(name, _)| name)
        .collect();
    let place = names.iter().position(|name| same_contig(name, contig));
    let mut alignments = Vec::new();
    let mut buffer = Vec::new();
    while let Some((id, alignment)) = bam::record(&mut reader, &mut buffer).map_err(fault)? {
        let span = alignment.span();
        if place.is_some()
            && usize::try_from(id).ok() == place
            && span.start() <= part.end()
            && span.end() >= part.start()
        {
            alignments.push(alignment);
        }
    }
    Ok(Reads {
        names,
        place,
        alignments,
    })
}

/// The reads of BAM data on the contig of a view.
#[derive(Debug, PartialEq)]
pub struct Reads {
    /// The names of the contigs of the data.
    pub names: Vec<String>,
    /// The place of the contig of the view in `names`, if the data has it.
    pub place: Option<usize>,
    pub alignments: Vec<Alignment>,
}

#[cfg(test)]
pub(crate) mod tests {
    use genie_core::alignment::{Alignment, Op, Tags};
    use genie_core::signal::Summary;
    use genie_core::{Region, Strand};
    use genie_formats::features::Kind;
    use genie_formats::{bam, bgzf, gzip, signals};

    use super::{
        bam_reads, bed_features, bedgraph_signal, bigwig_signal, bytes_of, gff_features, text,
        vcf_variants,
    };

    #[test]
    fn gzip_bytes_are_inflated() {
        let plain = "chr17\t10\t20\n";
        assert_eq!(text(&gzip::compress(plain.as_bytes())).unwrap(), plain);
        assert_eq!(text(plain.as_bytes()).unwrap(), plain);
        assert!(text(&[0xFF, 0xFE]).is_err());
    }

    /// GFF3 and GTF lines give the transcripts of the contig with their exons, as in the app. A
    /// GTF file without transcript lines gives the transcripts of its exons.
    #[test]
    fn gff_and_gtf_lines_give_the_transcripts_of_the_contig() {
        let gff = "##gff-version 3\n\
            chr17\tsrc\tmRNA\t1001\t2000\t.\t-\t.\tID=t1;Name=BRCA1-201\n\
            chr17\tsrc\texon\t1001\t1200\t.\t-\t.\tParent=t1\n\
            chr17\tsrc\texon\t1801\t2000\t.\t-\t.\tParent=t1\n\
            chr1\tsrc\tmRNA\t1\t100\t.\t+\t.\tID=t2\n";
        let exon = |start: u64, end: u64| {
            format!(
                "17\tsrc\texon\t{start}\t{end}\t.\t-\t.\tgene_id \"g1\"; transcript_id \"t1\"; \
                 gene_name \"BRCA1\";\n"
            )
        };
        let gtf = format!("{}{}", exon(1001, 1200), exon(1801, 2000));
        let blocks = [Region::between(1_000, 1_200), Region::between(1_800, 2_000)];
        for (lines, kind, name) in [(gff, Kind::Gff, "BRCA1-201"), (&*gtf, Kind::Gtf, "BRCA1")] {
            let found = gff_features(lines, "chr17", kind).unwrap();
            assert_eq!(found.len(), 1, "{kind:?}");
            let feature = &found[0];
            let whole = Region::between(1_000, 2_000);
            assert_eq!(
                (feature.name(), feature.span(), feature.blocks()),
                (name, whole, &blocks[..])
            );
        }
        assert_eq!(
            gff_features(gff, "chr2", Kind::Gff).map(|found| found.len()),
            Ok(0)
        );
        let broken =
            "chr17\tsrc\tgene\t1\t10\t.\t+\t.\tID=a\nchr17\tsrc\tgene\tten\t20\t.\t+\t.\tID=b\n";
        let error = gff_features(broken, "chr17", Kind::Gff).unwrap_err();
        assert!(
            error.starts_with("Line 2 of the GFF3 data cannot be read."),
            "{error}"
        );
        let broken = "17\tsrc\texon\tten\t20\t.\t-\t.\tgene_id \"g1\";\n";
        let error = gff_features(broken, "chr17", Kind::Gtf).unwrap_err();
        assert!(
            error.starts_with("Line 1 of the GTF data cannot be read."),
            "{error}"
        );
    }

    #[test]
    fn data_urls_give_their_bytes() {
        let what = "track 1";
        let decoded = |data: &str| bytes_of(data, what).unwrap();
        assert_eq!(decoded("chr17\t1\t2\n"), b"chr17\t1\t2\n");
        assert_eq!(
            decoded("data:text/plain,chr17%091%09%4A%2"),
            b"chr17\t1\tJ%2"
        );
        assert_eq!(decoded("data:;base64,Zm9v\nYmFy"), b"foobar");
        assert_eq!(decoded("data:application/gzip;BASE64,Zg=="), b"f");
        assert_eq!(decoded("data:;base64,Zm8"), b"fo");
        let faults = [
            ("data:text/plain", "The data URL of track 1 has no comma."),
            (
                "data:;base64,Zm9v!",
                "The data URL of track 1 is not base64.",
            ),
            (
                "data:;base64,Zm9vY",
                "The data URL of track 1 is not base64.",
            ),
        ];
        for (data, fault) in faults {
            assert_eq!(bytes_of(data, what).unwrap_err(), fault);
        }
    }

    #[test]
    fn bed_lines_give_the_features_of_the_contig() {
        let bed = "track name=genes\n\
            # a comment\n\
            chr17\t100\t900\tBRCA1-201\t0\t-\t150\t800\t0\t2\t200,300,\t0,500,\r\n\
            chr1\t5\t10\tother\n\
            17\t1000\t1100\ttarget\n";
        let features = bed_features(bed, "chr17").unwrap();
        assert_eq!(features.len(), 2);
        let transcript = &features[0];
        assert_eq!(transcript.name(), "BRCA1-201");
        assert_eq!(transcript.strand(), Strand::Reverse);
        assert_eq!(
            transcript.blocks(),
            [
                Region::new(100, 300).unwrap(),
                Region::new(600, 900).unwrap()
            ]
        );
        assert_eq!(transcript.coding(), Region::new(150, 800));
        assert_eq!(features[1].name(), "target");
    }

    #[test]
    fn bad_bed_lines_tell_their_number() {
        let error = bed_features("chr17\t10\t20\nchr17\tten\t20\n", "chr17").unwrap_err();
        assert!(error.starts_with("Line 2 of the BED data"), "{error}");
    }

    #[test]
    fn vcf_records_give_the_variants_of_the_contig() {
        let vcf = "##fileformat=VCFv4.2\n\
            ##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
            chr17\t43045712\trs1\tA\tG\t.\tPASS\tAF=0.25;IMPACT=HIGH\n\
            chr1\t100\t.\tC\tT\t.\tPASS\tAF=0.5\n\
            chr17\t43045800\t.\tAT\tA\t.\tq10\tAF=0.01\n";
        let (header, variants) = vcf_variants(vcf, "chr17").unwrap();
        assert_eq!(variants.len(), 2);
        assert_eq!(variants[0].id, "rs1");
        assert_eq!(
            variants[0].span,
            Region::new(43_045_711, 43_045_712).unwrap()
        );
        assert!(variants[0].info.contains("IMPACT=HIGH"));
        assert!(!variants[1].passes());
        assert_eq!(header.infos[0].0, "AF");
    }

    pub fn read(name: &str, start: u64) -> Alignment {
        Alignment {
            name: name.to_owned(),
            start,
            flags: 0,
            mapq: 60,
            cigar: vec![(Op::Match, 4)],
            bases: b"ACGT".to_vec(),
            qualities: vec![30; 4],
            mate: None,
            tags: Tags::default(),
        }
    }

    /// BAM data with two contigs and a read at each start on the contig at each place. A read with
    /// a haplotype has it in its HP tag.
    pub fn bam_data(reads: &[(usize, Alignment)]) -> Vec<u8> {
        let mut plain = Vec::new();
        let contigs = [("1".to_owned(), 5_000), ("chr17".to_owned(), 5_000)];
        bam::write_header(&mut plain, "@HD\tVN:1.6\tSO:coordinate\n", &contigs).unwrap();
        for (place, alignment) in reads {
            let phase = alignment.tags.phase.map(|phase| phase.to_le_bytes()[0]);
            let tag = phase.map_or_else(Vec::new, |phase| vec![b'H', b'P', b'C', phase]);
            let record = bam::encode(Some(*place), alignment, &tag).unwrap();
            bam::write_record(&mut plain, &record).unwrap();
        }
        let mut writer = bgzf::Writer::new(Vec::new());
        std::io::Write::write_all(&mut writer, &plain).unwrap();
        writer.finish().unwrap()
    }

    fn value(start: u64, end: u64, value: f32) -> Summary {
        Summary::single(Region::between(start, end), value)
    }

    #[test]
    fn bedgraph_lines_give_the_signal_of_the_contig_in_the_part() {
        let lines = "track type=bedGraph\nchr1\t5\t10\t9\n17\t0\t100\t1\n17\t100\t150\t2.5\n\
            17\t150\t300\t-3\n17\t300\t400\t4\n";
        let part = Region::between(100, 300);
        let found = bedgraph_signal(lines, "chr17", part).unwrap();
        assert_eq!(found, [value(100, 150, 2.5), value(150, 300, -3.0)]);
        assert_eq!(bedgraph_signal(lines, "chr2", part), Ok(Vec::new()));
        let error = bedgraph_signal("chr17\t1\t2\t3\nchr17\t5\tten\t1\n", "chr17", part);
        let error = error.unwrap_err();
        assert!(
            error.starts_with("The bedGraph data cannot be read. Line 2"),
            "{error}"
        );
    }

    /// The data of a bigWig track is a cut of genie, or a whole bigWig file. The test file has
    /// 4,000 values on chr1 and 820 on chr2.
    #[test]
    fn bigwig_data_gives_the_signal_of_the_contig_in_the_part() {
        let values = [value(100, 150, 2.5), value(150, 300, -3.0)];
        let cut = signals::write("17", &values);
        let part = Region::between(100, 300);
        assert_eq!(bigwig_signal(&cut, "chr17", part).unwrap(), values);
        assert_eq!(bigwig_signal(&cut, "chr2", part), Ok(Vec::new()));
        let file = include_bytes!("../../genie-formats/tests/data/signal.bw");
        let whole = Region::between(0, 3_000_000);
        for name in ["chr1", "1"] {
            let found = bigwig_signal(file, name, whole).unwrap();
            assert_eq!(found.len(), 4_000, "{name}");
            let some = Region::between(100_000, 110_000);
            let part = bigwig_signal(file, name, some).unwrap();
            assert!(!part.is_empty() && part.len() < 100, "{}", part.len());
            // The first and the last value end at the edges of the part.
            let inner = &part[1..part.len() - 1];
            assert!(inner.iter().all(|summary| found.contains(summary)));
        }
        assert_eq!(bigwig_signal(file, "chr17", whole), Ok(Vec::new()));
        let faults: [(&[u8], &str); 3] = [
            (b"chr17\t1\t2\t3\n", "The bigWig data cannot be read."),
            (&cut[..20], "The bigWig data cannot be read."),
            (
                include_bytes!("../../genie-formats/tests/data/genes.bb"),
                "The bigWig data cannot be read. The file is a bigBed file, which has features",
            ),
        ];
        for (bytes, fault) in faults {
            let error = bigwig_signal(bytes, "chr1", whole).unwrap_err();
            assert!(error.starts_with(fault), "{error}");
        }
    }

    #[test]
    fn bam_data_gives_the_reads_of_the_contig_in_the_part() {
        let reads = [
            (0, read("other", 1_100)),
            (1, read("out", 995)),
            (1, read("touch", 996)),
            (1, read("before", 998)),
            (1, read("in", 1_100)),
            (1, read("edge", 1_200)),
            (1, read("after", 1_201)),
        ];
        let part = Region::new(1_000, 1_200).unwrap();
        let found = bam_reads(&bam_data(&reads), "17", part).unwrap();
        assert_eq!(found.names, ["1", "chr17"]);
        assert_eq!(found.place, Some(1));
        let names: Vec<&str> = found
            .alignments
            .iter()
            .map(|read| read.name.as_str())
            .collect();
        assert_eq!(names, ["touch", "before", "in", "edge"]);
        let none = bam_reads(&bam_data(&reads), "chr2", part).unwrap();
        assert_eq!((none.place, none.alignments.len()), (None, 0));
        let error = bam_reads(b"BAM", "chr17", part).unwrap_err();
        assert!(error.starts_with("The BAM data cannot be read."), "{error}");
        let error = bam_reads(&gzip::compress(b"VCF\x01"), "chr17", part).unwrap_err();
        assert_eq!(
            error,
            "The BAM data cannot be read. The file is not a BAM file."
        );
    }
}
