//! Times the parts of genie that take the most time, with the same data in each run. It fails when
//! a part takes more than twice the time of its first day.
//!
//! ```bash
//! cargo bench -p genie-web --bench speed
//! ```
//!
//! A time counts as a share of the time of a plain loop on the same computer. So the limits hold
//! for slow and fast computers. `speed.txt` has the shares of the first day. When a change must
//! take more time, `-- --write` at the end of the command writes new shares.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::hint::black_box;
use std::io::Cursor;
use std::path::Path;
use std::process::ExitCode;
use std::time::{Duration, Instant};

use genie_core::Region;
use genie_core::alignment::{Alignment, Op, Tags};
use genie_formats::bgzf::{self, Bgzf};
use genie_formats::cram::Cram;
use genie_formats::{bai, bam, bbi, gzip, vcf};
use genie_render::svg::Face;
use genie_web::data;
use genie_web::viewer::Viewer;

/// The number of times that each part runs. The shortest time counts, because other programs only
/// make a run longer.
const ROUNDS: usize = 7;
/// The most time that a part can take, as a multiple of its time on the first day.
const LIMIT: f64 = 2.0;
/// The length of the contig of the data that this program makes.
const CONTIG: u64 = 60_000;
/// 40 reads of 150 bases over each base of the contig.
const READS: u64 = 16_000;
const READ: u64 = 150;

/// A part of genie, with its name and its work.
type Part = (&'static str, Box<dyn FnMut()>);

/// Numbers in no order that are the same in each run.
struct Numbers(u64);

impl Numbers {
    /// The next number, which is less than the limit.
    fn below(&mut self, limit: u64) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0 % limit
    }

    fn base(&mut self) -> u8 {
        b"ACGT"[self.below(4) as usize]
    }
}

/// The plain loop that the other times are compared with.
fn plain() {
    let mut numbers = Numbers(1);
    let sum: u64 = (0..4_000_000).fold(0, |sum, _| sum ^ numbers.below(1_000_003));
    black_box(sum);
}

/// The reads of a contig in the order of their starts. One base of 200 differs from the contig.
/// Some reads have an insertion or a deletion.
fn reads(contig: &[u8], numbers: &mut Numbers) -> Vec<Alignment> {
    (0..READS)
        .map(|number| {
            let start = number * (CONTIG - 2 * READ) / READS;
            let (cigar, gap) = match number % 40 {
                7 => (vec![(Op::Match, 75), (Op::Deletion, 3), (Op::Match, 75)], 3),
                21 => (
                    vec![(Op::Match, 73), (Op::Insertion, 2), (Op::Match, 75)],
                    0,
                ),
                _ => (vec![(Op::Match, READ as u32)], 0),
            };
            let bases = (0..READ)
                .map(|at| {
                    let place = start + at + if at < 75 { 0 } else { gap };
                    if numbers.below(200) == 0 {
                        numbers.base()
                    } else {
                        contig[place as usize]
                    }
                })
                .collect();
            Alignment {
                name: format!("read{number}"),
                start,
                flags: if number % 2 == 0 { 0 } else { 16 },
                mapq: 60,
                cigar,
                bases,
                qualities: vec![37; READ as usize],
                mate: None,
                tags: Tags::default(),
            }
        })
        .collect()
}

fn bam_of(reads: &[Alignment]) -> Vec<u8> {
    let mut out = bgzf::Writer::new(Vec::new());
    let contigs = [("chr1".to_owned(), CONTIG)];
    bam::write_header(&mut out, "@HD\tVN:1.6\tSO:coordinate\n", &contigs).unwrap();
    for read in reads {
        let record = bam::encode(Some(0), read, &[]).unwrap();
        bam::write_record(&mut out, &record).unwrap();
    }
    out.finish().unwrap()
}

/// A VCF file with a variant at each third base and four samples.
fn vcf_of(contig: &[u8], numbers: &mut Numbers) -> String {
    let mut text = "##fileformat=VCFv4.3\n\
                    ##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n\
                    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tone\ttwo\tthree\tfour\n"
        .to_owned();
    for at in (0..CONTIG).step_by(3) {
        let base = contig[at as usize];
        let other = if base == b'A' { 'G' } else { 'A' };
        let share = numbers.below(1_000);
        let _ = write!(
            text,
            "chr1\t{}\trs{at}\t{}\t{other}\t50\tPASS\tAF=0.{share:03}\tGT:DP",
            at + 1,
            char::from(base),
        );
        for _ in 0..4 {
            let call = ["0/0", "0/1", "1/1", "0|1"][numbers.below(4) as usize];
            let _ = write!(text, "\t{call}:{}", 20 + numbers.below(20));
        }
        text.push('\n');
    }
    text
}

/// A BED file with 6,000 transcripts of five exons.
fn bed_of(numbers: &mut Numbers) -> String {
    let mut text = String::new();
    for number in 0..6_000 {
        let start = number * (CONTIG - 2_000) / 6_000;
        let strand = if numbers.below(2) == 0 { '+' } else { '-' };
        let _ = writeln!(
            text,
            "chr1\t{start}\t{end}\tgene{number}\t0\t{strand}\t{start}\t{end}\t0\t5\t\
             100,100,100,100,100,\t0,250,500,750,1000,",
            end = start + 1_100,
        );
    }
    text
}

/// A test file of genie-formats.
fn fixture(name: &str) -> Vec<u8> {
    let folder = Path::new(env!("CARGO_MANIFEST_DIR")).join("../genie-formats/tests/data");
    fs::read(folder.join(name)).unwrap()
}

/// The sequences of a FASTA file.
fn sequences(fasta: &[u8]) -> Vec<Vec<u8>> {
    let text = String::from_utf8(gzip::inflate(fasta).unwrap()).unwrap();
    text.split('>')
        .skip(1)
        .map(|record| record.lines().skip(1).flat_map(str::bytes).collect())
        .collect()
}

fn width(text: &str, size: f32, _: Face) -> f32 {
    text.chars().count() as f32 * size * 0.6
}

/// A page with a track, which shows a locus.
fn page(contig: &[u8], track: (&str, &[u8]), locus: &str) -> Viewer {
    let options = r#"{"reference": {"name": "chr1"}, "width": 1200}"#;
    let mut viewer = Viewer::open_with(options, Some(contig)).unwrap();
    viewer.add(track.0, track.1).unwrap();
    viewer.goto(locus).unwrap();
    viewer
}

/// Draws a page again and again while it moves to the right and back.
fn moves(mut viewer: Viewer) -> impl FnMut() {
    move || {
        for step in 0..8 {
            viewer.pan(if step < 4 { 60.0 } else { -60.0 });
            black_box(viewer.svg(false, width));
        }
    }
}

fn parts() -> Vec<Part> {
    let mut numbers = Numbers(0x9E37_79B9_7F4A_7C15);
    let contig: Vec<u8> = (0..CONTIG).map(|_| numbers.base()).collect();
    let bam = bam_of(&reads(&contig, &mut numbers));
    let index = bai::build(&bam[..]).unwrap();
    let vcf = vcf_of(&contig, &mut numbers);
    let bed = bed_of(&mut numbers);
    let (cram, bases) = (
        fixture("cram30.cram"),
        sequences(&fixture("reference.fa.gz")),
    );
    let signal = fixture("signal.bw");
    let whole = Region::new(0, CONTIG).unwrap();
    let tracks = [
        (r#"{"type": "bam", "name": "reads"}"#, bam.clone()),
        (r#"{"type": "vcf", "name": "variants"}"#, vcf.clone().into()),
        (r#"{"type": "bed", "name": "genes"}"#, bed.clone().into()),
    ];
    let shows = |place: usize, locus| page(&contig, (tracks[place].0, &tracks[place].1), locus);
    vec![
        (
            "draw reads",
            Box::new(moves(shows(0, "chr1:20,001-22,000"))),
        ),
        (
            "draw variants",
            Box::new(moves(shows(1, "chr1:20,001-24,000"))),
        ),
        (
            "draw genes",
            Box::new(moves(shows(2, "chr1:20,001-24,000"))),
        ),
        ("index a BAM file", {
            let bam = bam.clone();
            Box::new(move || {
                black_box(bai::build(&bam[..]).unwrap());
            })
        }),
        ("read the reads of a region", {
            let bam = bam.clone();
            Box::new(move || {
                let index = bai::Index::read(&index[..]).unwrap();
                let mut reader = Bgzf::new(Cursor::new(&bam[..]));
                let mut count = 0;
                bam::query(&index, &mut reader, 0, whole, |read| {
                    count += read.bases.len();
                    Ok(())
                })
                .unwrap();
                black_box(count);
            })
        }),
        ("pile up reads for a page", {
            let part = Region::new(0, CONTIG).unwrap();
            Box::new(move || {
                black_box(data::bam_reads(&bam, "chr1", part).unwrap());
            })
        }),
        (
            "read a CRAM file",
            Box::new(move || {
                let mut reader = Cursor::new(&cram[..]);
                let file = Cram::read(&mut reader).unwrap();
                let mut fetch = |contig: usize, region: Region| {
                    let (start, end) = (region.start() as usize, region.end() as usize);
                    let bases = &bases[contig];
                    Ok(bases[start.min(bases.len())..end.min(bases.len())].to_vec())
                };
                let mut count = 0;
                file.records(&mut reader, &mut fetch, |_, read| count += read.bases.len())
                    .unwrap();
                black_box(count);
            }),
        ),
        (
            "read a VCF file",
            Box::new(move || {
                black_box(vcf::read_table(vcf.as_bytes()).unwrap());
            }),
        ),
        (
            "read a BED file",
            Box::new(move || {
                black_box(data::bed_features(&bed, "chr1").unwrap());
            }),
        ),
        (
            "read a bigWig file",
            Box::new(move || {
                let mut reader = Cursor::new(&signal[..]);
                let index = bbi::Index::read(&mut reader).unwrap();
                let names = index.names().to_vec();
                for name in names {
                    let whole = Region::new(0, 1 << 28).unwrap();
                    black_box(index.summaries(&mut reader, &name, whole, 0).unwrap());
                }
            }),
        ),
    ]
}

fn time(work: &mut dyn FnMut()) -> Duration {
    let start = Instant::now();
    work();
    start.elapsed()
}

/// The shares in the text of `speed.txt`, by the names of the parts.
fn shares(text: &str) -> BTreeMap<&str, f64> {
    text.lines()
        .filter(|line| !line.starts_with('#'))
        .filter_map(|line| line.split_once('\t'))
        .filter_map(|(name, share)| Some((name, share.parse().ok()?)))
        .collect()
}

fn main() -> ExitCode {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("benches/speed.txt");
    let mut parts = parts();
    let mut loops = Duration::MAX;
    let mut times = vec![Duration::MAX; parts.len()];
    for _ in 0..ROUNDS {
        loops = loops.min(time(&mut plain));
        for (best, (_, work)) in times.iter_mut().zip(&mut parts) {
            *best = (*best).min(time(work));
        }
    }
    let share = |time: Duration| time.as_secs_f64() / loops.as_secs_f64();
    if std::env::args().any(|argument| argument == "--write") {
        let mut text = "# The time of each part as a share of the time of a plain loop. speed.rs \
                        writes this file with --write.\n"
            .to_owned();
        for (time, (name, _)) in times.iter().zip(&parts) {
            let _ = writeln!(text, "{name}\t{:.3}", share(*time));
        }
        fs::write(&path, text).unwrap();
    }
    let text = fs::read_to_string(&path).unwrap_or_default();
    let first = shares(&text);
    let mut slow = 0;
    println!("{:<28} {:>10}   part of the first day", "", "time");
    for (time, (name, _)) in times.iter().zip(&parts) {
        let part = first.get(name).map(|first| share(*time) / first);
        let fits = part.is_some_and(|part| part <= LIMIT);
        slow += usize::from(!fits);
        println!(
            "{name:<28} {:>7.1} ms   {}{}",
            time.as_secs_f64() * 1_000.0,
            part.map_or("not known".to_owned(), |part| format!(
                "{:.0} %",
                part * 100.0
            )),
            if fits { "" } else { "  TOO SLOW" },
        );
    }
    if slow == 0 {
        return ExitCode::SUCCESS;
    }
    println!("{slow} parts take more than {LIMIT} times the time of the first day.");
    ExitCode::FAILURE
}
