//! Tests that keep the web viewer up to date with the app. Each format of track in the app is
//! here, with the types of file that the web viewer shows for it.

use std::path::PathBuf;

use genie_web::viewer::TYPES;

use crate::scratch::{Scratch, read};
use crate::track::{self, Format};

/// The types of file that the web viewer shows for a format of the app. A format with no types
/// shows only in the app. The match has no catch-all arm, so a new format stops the build until
/// somebody puts it here.
fn shown_on_the_web(format: &Format) -> &'static [&'static str] {
    match format {
        Format::Features(_) => &["bed", "gff3", "gtf"],
        Format::Variants(_) => &["vcf"],
        Format::Reads(_) => &["bam"],
        Format::Signal(_) => &["bigwig", "bedgraph"],
        Format::Contacts(_) => &["hic"],
        Format::Links(_) => &["bedpe"],
        Format::Segments(_)
        | Format::Columns(_)
        | Format::Gwas(_)
        | Format::Junctions(_)
        | Format::Fragments(_)
        | Format::Ratio(_)
        | Format::Species(_) => &[],
    }
}

/// A small file of each type that the web viewer shows, in the order of its types.
const SAMPLES: [&str; 9] = [
    "bed", "gff3", "gtf", "vcf", "bam", "bigwig", "bedgraph", "hic", "bedpe",
];

/// Writes the small file of a type.
fn sample(scratch: &Scratch, kind: &str) -> PathBuf {
    let name = format!("sample.{kind}");
    match kind {
        "bed" => scratch.file(&name, "chr1\t100\t400\tgeneA\t0\t+\n"),
        "gff3" => scratch.file(
            &name,
            "chr1\tsrc\tgene\t101\t400\t.\t+\t.\tID=g1;Name=geneA\n",
        ),
        "gtf" => scratch.file(
            &name,
            "chr1\tsrc\texon\t101\t400\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\n",
        ),
        "vcf" => scratch.file(
            &name,
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             chr1\t150\trs1\tA\tG\t.\tPASS\t.\n",
        ),
        "bam" => scratch.bam(&name, ("chr1", 1_000), &[read("r1", 100, 50, 0)]),
        "bigwig" => scratch.file(
            &name,
            include_bytes!("../../genie-formats/tests/data/signal.bw"),
        ),
        "bedgraph" => scratch.file(&name, "chr1\t100\t400\t2.5\n"),
        "hic" => scratch.file(
            &name,
            include_bytes!("../../genie-formats/tests/data/contacts.hic"),
        ),
        "bedpe" => scratch.file(&name, "chr1\t100\t200\tchr1\t700\t800\n"),
        _ => panic!("no sample of type {kind}"),
    }
}

/// Each type of file that the web viewer shows opens in the app, and the format that the app
/// gives it lists the type.
#[test]
fn each_type_of_the_web_viewer_has_a_format_of_the_app() {
    assert_eq!(
        SAMPLES, TYPES,
        "each type of the web viewer needs a sample here"
    );
    let scratch = Scratch::new("web-types");
    for kind in SAMPLES {
        let path = sample(&scratch, kind);
        let source = track::open(path).unwrap_or_else(|error| panic!("{kind}: {error}"));
        assert!(
            shown_on_the_web(&source.format).contains(&kind),
            "the format of a {kind} file does not list {kind}"
        );
    }
}
