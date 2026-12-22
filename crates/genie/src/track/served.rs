//! Tests of the tracks of an `htsget` server.

use std::sync::Arc;

use genie_core::Region;

use super::{Content, Format, Job, Track, VariantFile, is_track, open};
use crate::location::Location;
use crate::prepare::{self, Check};
use crate::scratch::{Scratch, read};
use crate::server::{Server, serve};

const CALLS: &str = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=4000>\n##contig=<length=5,ID=chr2>\n\
    ##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n\
    ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"G\">\n\
    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n\
    chr1\t101\trs1\tA\tG\t.\tPASS\tAF=0.5\tGT\t0|1\n\
    chr1\t2001\trs2\tA\tT\t.\tPASS\tAF=0.1\tGT\t0/1\n";

/// A server with the reads and the variants of a sample. It gives all of them for each region, as a
/// server can do.
fn server(scratch: &Scratch) -> Server {
    let reads = [
        read("one", 100, 50, 0),
        read("two", 120, 50, 0),
        read("far", 3_000, 50, 0),
    ];
    let bam = std::fs::read(scratch.bam("reads.bam", ("chr1", 4_000), &reads)).unwrap();
    let ticket = |path: &str| {
        let text = format!(r#"{{"htsget": {{"urls": [{{"url": "{path}"}}]}}}}"#);
        text.into_bytes()
    };
    serve(vec![
        ("/reads/s1".to_owned(), ticket("/data.bam")),
        ("/variants/s1".to_owned(), ticket("/data.vcf")),
        ("/data.bam".to_owned(), bam),
        ("/data.vcf".to_owned(), CALLS.as_bytes().to_vec()),
    ])
}

fn location(server: &Server, path: &str) -> Location {
    let address = server.url(path).replace("http://", "htsget+http://");
    Location::parse(&address).unwrap()
}

/// The reads of a server open as a track without an index and without a file in the cache. A region
/// has its own reads.
#[test]
fn reads_come_from_an_htsget_server() {
    let scratch = Scratch::new("served-reads");
    let server = server(&scratch);
    let place = location(&server, "/reads/s1");
    assert!(is_track(&place));
    assert!(matches!(prepare::check(&place, None), Ok(Check::Ready)));
    let source = Arc::new(open(place.clone()).unwrap());
    assert_eq!((source.name.as_str(), &source.location), ("s1", &place));
    assert_eq!(source.contigs(), ["chr1"]);
    let reference = scratch.reference(&[("chr1", &"A".repeat(4_000))]);
    let track = Track::new(1, Arc::clone(&source), &reference.assembly);
    let names = |start, end| -> Vec<String> {
        let job = Job::of(&[], &track, (&reference.assembly, 0), (end - start, 1)).unwrap();
        let loaded = job.load(&reference, Region::between(start, end)).unwrap();
        let Content::Reads(pile) = &loaded.content else {
            panic!("expected reads");
        };
        let mut names: Vec<String> = pile
            .reads
            .iter()
            .map(|read| read.alignment.name.clone())
            .collect();
        names.sort();
        names
    };
    assert_eq!(names(0, 200), ["one", "two"]);
    assert_eq!(names(2_900, 3_100), ["far"]);
    assert_eq!(names(500, 600), [""; 0]);
    let gone = open(location(&server, "/reads/none")).err().unwrap();
    assert!(gone.contains("answered 404"), "{gone}");
}

#[test]
fn variants_come_from_an_htsget_server() {
    let scratch = Scratch::new("served-variants");
    let server = server(&scratch);
    let source = Arc::new(open(location(&server, "/variants/s1")).unwrap());
    assert_eq!(source.contigs(), ["chr1", "chr2"]);
    assert_eq!(source.samples(), ["s1"]);
    let reference = scratch.reference(&[("chr1", &"A".repeat(4_000))]);
    let mut track = Track::new(1, Arc::clone(&source), &reference.assembly);
    let load = |track: &Track, start, end| {
        let job = Job::of(&[], track, (&reference.assembly, 0), (end - start, 1)).unwrap();
        job.load(&reference, Region::between(start, end)).unwrap()
    };
    let loaded = load(&track, 0, 1_000);
    let Content::Variants(calls) = &loaded.content else {
        panic!("expected variants");
    };
    let ids: Vec<&str> = calls
        .variants
        .iter()
        .map(|variant| variant.id.as_str())
        .collect();
    assert_eq!(ids, ["rs1"]);
    track.options.baf = Some(0);
    assert!(load(&track, 0, 1_000).fractions.is_some());
    // The server gives no counts, so a view wider than 1 Mb tells to zoom in.
    let Format::Variants(file) = &source.format else {
        panic!("expected variants");
    };
    assert_eq!(file.span(), VariantFile::SPAN);
}
