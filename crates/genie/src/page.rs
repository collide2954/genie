//! The page command. It writes the options of a page of the web viewer with the data of their
//! files in them. So the page works from a file and without a server.
//!
//! A BAM or CRAM track gets a cut of its file, as a BAM file. The cut has the reads of the
//! reference of the page. A bigWig or bedGraph track gets the values of its file there, and a Hi-C
//! track gets the contacts there. A GFF3 or GTF track gets the lines of the features there. A page
//! whose name ends in `.html` is a web page with the web viewer in it.

use std::ffi::OsString;
use std::fs;
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use genie_core::{Region, same_contig};
use genie_formats::features::{self, Kind};
use genie_formats::json::{self, Json};
use genie_formats::{contacts, gzip, signals};
use genie_render::svg::base64;
use genie_web::viewer::{Viewer, kind_of};

use crate::reference::{self, Reference};
use crate::track::{self, Options, ReadFile};

pub const USAGE: &str = "Usage: genie page OPTIONS [PAGE]";

const NO_GENOME: &str = "The reads of a CRAM file need the genome. Name its FASTA file with \
    \"genome\" in the reference.";

/// The width of a page in pixels that sets the size of the bins of a Hi-C map.
const PIXELS: u64 = 1_000;

/// Reads the bytes of a file that the options name.
type Read<'a> = &'a dyn Fn(&str) -> Result<Vec<u8>, String>;

pub fn command(arguments: &[OsString]) -> ExitCode {
    let (options, page) = match parse(arguments) {
        Ok(paths) => paths,
        Err(error) => {
            eprintln!("{error}");
            return ExitCode::from(2);
        }
    };
    match run(&options, page.as_deref()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}

/// Writes the page of a file of options to a file, or to the output without a file. A file whose
/// name ends in `.html` gets a web page with the web viewer in it.
fn run(options: &Path, page: Option<&Path>) -> Result<(), String> {
    if let Some(page) = page {
        check(options, page)?;
    }
    let text = fs::read_to_string(options)
        .map_err(|error| format!("genie cannot read {}. {error}", options.display()))?;
    let folder = options.parent().unwrap_or(Path::new(""));
    let mut found = embedded(&text, folder)?;
    if let Some(page) = page.filter(|page| is_html(page)) {
        let title = title(&text).unwrap_or_else(|| {
            let stem = page.file_stem().unwrap_or_default();
            stem.to_string_lossy().into_owned()
        });
        found = crate::webpage::html(&found, &title)?;
    }
    let text = found;
    match page {
        Some(page) => {
            fs::write(page, text)
                .map_err(|error| format!("The page could not be saved. {error}"))?;
            println!("Saved {}", page.display());
        }
        None => std::io::stdout()
            .write_all(text.as_bytes())
            .map_err(|error| format!("The page could not be written. {error}"))?,
    }
    Ok(())
}

/// The JSON file of options and the file for the page, if the command has one.
fn parse(arguments: &[OsString]) -> Result<(PathBuf, Option<PathBuf>), String> {
    let wrong = |message: &str| format!("{message}\n{USAGE}");
    let option = arguments
        .iter()
        .filter_map(|argument| argument.to_str())
        .find(|argument| argument.starts_with("--"));
    if let Some(option) = option {
        return Err(wrong(&format!("genie does not know the option {option}.")));
    }
    let mut files = arguments.iter().map(PathBuf::from);
    match (files.next(), files.next(), files.next()) {
        (Some(options), page, None) => Ok((options, page)),
        _ => Err(wrong(
            "Give a JSON file of options. A second file is optional and gets the page.",
        )),
    }
}

/// Stops a page that would replace the options or a file of data.
fn check(options: &Path, page: &Path) -> Result<(), String> {
    let same = match (options.canonicalize(), page.canonicalize()) {
        (Ok(options), Ok(page)) => options == page,
        _ => false,
    };
    if same {
        return Err(format!(
            "{} has the options. Give the page another name.",
            page.display()
        ));
    }
    if page.exists() && !is_html(page) && !ends(page, "json") {
        return Err(format!(
            "genie does not write over {}. The name of a page ends in .html or .json.",
            page.display()
        ));
    }
    Ok(())
}

fn ends(path: &Path, end: &str) -> bool {
    let own = path.extension().and_then(|own| own.to_str());
    own.is_some_and(|own| own.eq_ignore_ascii_case(end))
}

/// True for the name of a web page, which ends in `.html` or `.htm`.
pub fn is_html(path: &Path) -> bool {
    ends(path, "html") || ends(path, "htm")
}

/// The title in a text of options, if it has one.
fn title(options: &str) -> Option<String> {
    json::parse(options).ok()?.get("title").and_then(Json::text)
}

/// The options of a page with the data of the files that they name in them, as data URLs. The
/// paths of the files are relative to `folder`. A BAM or CRAM track gets a cut of the reads of
/// its file in the piece of the reference, with their depth. The reads of a CRAM file need the
/// bases of the genome, which the reference can name with the key "genome". A bigWig or bedGraph
/// track gets a cut of the values of its file. A GFF3 or GTF track gets the lines of the features
/// in the piece, with all lines of their transcripts.
pub fn embedded(options: &str, folder: &Path) -> Result<String, String> {
    let mut options =
        json::parse(options).map_err(|error| format!("The options are not JSON. {error}"))?;
    let read = |name: &str| {
        fs::read(folder.join(name)).map_err(|error| format!("genie cannot read {name}. {error}"))
    };
    let mut genome = Genome {
        path: None,
        folder,
        opened: None,
    };
    let Json::Object(pairs) = &mut options else {
        return Err("The options must be a JSON object.".to_owned());
    };
    for (key, value) in pairs.iter_mut() {
        match key.as_str() {
            "reference" => {
                genome.path = take_genome(value);
                embed(value, "sequence", &read)?;
            }
            "samples" => embed(value, "data", &read)?,
            _ => {}
        }
    }
    let tracks = options.get("tracks").and_then(Json::list).unwrap_or(&[]);
    let piece = if tracks.iter().any(is_cut) {
        Some(piece_of(&options)?)
    } else {
        None
    };
    let Json::Object(pairs) = &mut options else {
        return Err("The options must be a JSON object.".to_owned());
    };
    let tracks = pairs.iter_mut().find(|(key, _)| key == "tracks");
    if let Some((_, Json::List(tracks))) = tracks {
        for track in tracks {
            match &piece {
                Some(piece) if is_cut(track) => cut(track, folder, piece, &mut genome)?,
                _ => embed(track, "data", &read)?,
            }
        }
    }
    Ok(options.write())
}

/// True for a type of track with the reads of a file.
fn has_reads(kind: &str) -> bool {
    matches!(kind, "bam" | "cram")
}

/// True for a track that gets a cut of its file, with reads, a signal or the lines of features.
/// Other tracks get all of their file.
fn is_cut(track: &Json) -> bool {
    let kind = kind_of(track);
    has_reads(&kind)
        || matches!(kind.as_str(), "bigwig" | "bedgraph" | "hic")
        || lines_of(&kind).is_some()
}

/// The kind of the lines of a GFF3 or GTF track.
fn lines_of(kind: &str) -> Option<Kind> {
    match kind {
        "gff3" => Some(Kind::Gff),
        "gtf" => Some(Kind::Gtf),
        _ => None,
    }
}

/// The genome of the reads of CRAM files. Some CRAM files hold the bases of their reads or need
/// none. So genie opens the genome when the first file needs bases.
struct Genome<'a> {
    /// The path of the genome, which the reference of a page names with "genome".
    path: Option<String>,
    folder: &'a Path,
    /// The genome, with the number and the length of the contig of the page in it.
    opened: Option<(Reference, usize, u64)>,
}

impl Genome<'_> {
    /// The bases of a region of the contig of a page.
    fn bases(&mut self, contig: &str, region: Region) -> Result<Vec<u8>, String> {
        let path = self.path.as_deref().ok_or(NO_GENOME)?;
        let (reference, at, length) = match &mut self.opened {
            Some(opened) => opened,
            closed => {
                let reference = reference::open(self.folder.join(path), None, &mut |_| {})?;
                let contigs = reference.assembly.contigs();
                let at = contigs
                    .iter()
                    .position(|found| same_contig(&found.name, contig))
                    .ok_or_else(|| format!("{path} has no contig {contig}."))?;
                let length = contigs[at].length;
                closed.insert((reference, at, length))
            }
        };
        reference.fetch(*at, region.clamp_to(*length))
    }
}

/// Takes the path of the genome out of the reference of a page. The genome is only for the reads
/// of CRAM files, so a page does not keep it.
fn take_genome(reference: &mut Json) -> Option<String> {
    let Json::Object(pairs) = reference else {
        return None;
    };
    let at = pairs.iter().position(|(name, _)| name == "genome")?;
    match pairs.remove(at).1 {
        Json::Text(path) => Some(path),
        _ => None,
    }
}

/// The name of the contig of the reference of a page, and the bases of the contig that it holds.
fn piece_of(options: &Json) -> Result<(String, Region), String> {
    let reference = options
        .get("reference")
        .ok_or("The options have no reference.")?;
    let only = Json::Object(vec![("reference".to_owned(), reference.clone())]);
    let none = |name: &str| Err(format!("genie cannot read {name}."));
    let viewer = Viewer::from_page(&only.write(), &none)?;
    let reference = viewer.reference();
    Ok((reference.name.clone(), reference.part()))
}

/// Puts the bytes of the file that an object names by its path in the object, as a data URL under
/// a key. An object without a path stays as it is.
fn embed(object: &mut Json, key: &str, read: Read<'_>) -> Result<(), String> {
    let Json::Object(pairs) = object else {
        return Ok(());
    };
    let Some(at) = pairs.iter().position(|(name, _)| name == "path") else {
        return Ok(());
    };
    let Json::Text(path) = &pairs[at].1 else {
        return Ok(());
    };
    let bytes = read(path)?;
    pairs.remove(at);
    pairs.retain(|(name, _)| name != key);
    pairs.push((key.to_owned(), data_url(&bytes)));
    Ok(())
}

/// Puts a cut of the file of a track in the track. A cut of a Hi-C map has the contacts in bins
/// that fit a page of [`PIXELS`] pixels. A cut of reads has the reads that the app shows
/// with the defaults of new tracks, and the depth of all reads. It is a BAM file, so the track of
/// a CRAM file gets the type of a BAM track. A cut of a signal has its values, or summaries when
/// there are too many values. It is the data of a bigWig track, also for a bedGraph file.
fn cut(
    track: &mut Json,
    folder: &Path,
    (contig, part): &(String, Region),
    genome: &mut Genome<'_>,
) -> Result<(), String> {
    if let Some(kind) = lines_of(&kind_of(track)) {
        return cut_lines(track, folder, kind, (contig.as_str(), *part));
    }
    let (reads, map) = (has_reads(&kind_of(track)), kind_of(track) == "hic");
    let Json::Object(pairs) = track else {
        return Ok(());
    };
    let Some(at) = pairs.iter().position(|(name, _)| name == "path") else {
        return Ok(());
    };
    let Json::Text(path) = &pairs[at].1 else {
        return Ok(());
    };
    if reads && part.len() > ReadFile::SPAN {
        return Err(format!(
            "A page shows the reads of {path} only with a reference of 30,000 bases or less."
        ));
    }
    let source = track::open(folder.join(path))?;
    let name = source
        .contigs()
        .iter()
        .find(|name| same_contig(name, contig))
        .ok_or_else(|| format!("{path} has no contig {contig}."))?;
    let options = Options::default();
    let (kind, data) = if reads {
        let bases = |region: Region| genome.bases(contig, region);
        let cut = track::cut(
            &source,
            (name, contig),
            (*part, *part),
            (options, &[]),
            bases,
        )?;
        let coverage = ("coverage", data_url(&cut.counts));
        ("bam", vec![coverage, ("data", data_url(&cut.bam))])
    } else if map {
        let step = part.len().div_ceil(PIXELS);
        let found = track::cut_contacts(&source, (name, *part), step)?;
        let data = data_url(&contacts::write(&found.map, &found.normalization));
        ("hic", vec![("data", data)])
    } else {
        let found = track::cut_signal(&source, None, (name, *part), options)?;
        let data = data_url(&signals::write(contig, &found));
        ("bigwig", vec![("data", data)])
    };
    pairs.remove(at);
    pairs.retain(|(key, _)| !matches!(key.as_str(), "type" | "data" | "coverage"));
    let kind = ("type", Json::Text(kind.to_owned()));
    let new = std::iter::once(kind).chain(data);
    pairs.extend(new.map(|(key, value)| (key.to_owned(), value)));
    Ok(())
}

/// Puts the lines of a GFF3 or GTF file that the piece of the reference needs in the track, as
/// plain text. They are the lines of the features in the piece, with all lines of their
/// transcripts. The command reads the file line by line and keeps only the lines of the contig.
fn cut_lines(
    track: &mut Json,
    folder: &Path,
    kind: Kind,
    (contig, part): (&str, Region),
) -> Result<(), String> {
    let Json::Object(pairs) = track else {
        return Ok(());
    };
    let Some(at) = pairs.iter().position(|(name, _)| name == "path") else {
        return Ok(());
    };
    let Json::Text(path) = &pairs[at].1 else {
        return Ok(());
    };
    let fault = |error: &dyn std::fmt::Display| format!("genie cannot read {path}. {error}");
    let file = fs::File::open(folder.join(path)).map_err(|error| fault(&error))?;
    let mut reader = BufReader::new(file);
    let head = reader.fill_buf().map_err(|error| fault(&error))?;
    let zipped = head.starts_with(&[0x1F, 0x8B]);
    let on = |name: &str| same_contig(name, contig);
    let found = if zipped {
        features::cut(kind, gzip::Reader::new(reader), &on, part)
    } else {
        features::cut(kind, reader, &on, part)
    };
    let lines = found.map_err(|error| fault(&error))?;
    pairs.remove(at);
    pairs.retain(|(key, _)| key != "data");
    pairs.push(("data".to_owned(), data_url(lines.as_bytes())));
    Ok(())
}

/// A data URL with some bytes, as the web viewer reads it.
pub fn data_url(bytes: &[u8]) -> Json {
    Json::Text(format!(
        "data:application/octet-stream;base64,{}",
        base64(bytes)
    ))
}

#[cfg(test)]
mod tests {
    use std::ffi::OsString;
    use std::path::{Path, PathBuf};

    use genie_core::Region;
    use genie_core::signal::Summary;
    use genie_formats::json::{self, Json};
    use genie_web::data::{bam_reads, bigwig_signal, bytes_of};
    use genie_web::viewer::Viewer;

    use super::{USAGE, embedded, is_cut, is_html, parse, run, title};
    use crate::scratch::{Scratch, read};
    use crate::track::{self, Options};

    /// A page of 200 bases from chr1:101, with a sample table, genes and reads.
    const OPTIONS: &str = r#"{"reference": {"name": "chr1", "start": 101, "path": "piece.fa"},
        "samples": {"name": "groups.tsv", "path": "groups.tsv"},
        "tracks": [{"name": "genes.bed", "path": "genes.bed"},
            {"name": "Reads", "type": "bam", "path": "reads.bam"}]}"#;

    fn words(text: &str) -> Vec<OsString> {
        text.split_whitespace().map(OsString::from).collect()
    }

    /// The Quarto extension asks genie-cli for the page of the same tracks that genie cuts.
    #[test]
    fn the_quarto_extension_knows_the_tracks_that_get_a_cut() {
        let shortcode = include_str!("../../../quarto/_extensions/genie/genie.lua");
        let (_, table) = shortcode.split_once("local CUT = {").unwrap();
        let (table, _) = table.split_once('}').unwrap();
        let kinds: Vec<&str> = table
            .split(',')
            .filter_map(|entry| entry.trim().strip_suffix(" = true"))
            .collect();
        for kind in [
            "bam", "cram", "bigwig", "bw", "bedgraph", "bdg", "hic", "cool", "mcool", "gff3",
            "gff", "gtf", "bed", "vcf", "bedpe", "fa",
        ] {
            let track = json::parse(&format!(r#"{{"type": "{kind}"}}"#)).unwrap();
            assert_eq!(kinds.contains(&kind), is_cut(&track), "{kind}");
        }
    }

    /// A page whose name ends in .html is a web page with the web viewer in it. Its title comes
    /// from the options, or from the name of the file. A build without the web viewer says so.
    #[test]
    fn pages_named_html_are_web_pages() {
        let names = [
            ("view.html", true),
            ("view.HTM", true),
            ("view.json", false),
            ("view", false),
        ];
        for (name, web) in names {
            assert_eq!(is_html(Path::new(name)), web, "{name}");
        }
        assert_eq!(
            title(r#"{"title": "TP53 promoter"}"#).as_deref(),
            Some("TP53 promoter")
        );
        assert_eq!(title(r#"{"reference": {}}"#), None);
        let scratch = Scratch::new("page-html");
        let options = r#"{"reference": {"name": "chr1", "start": 1, "sequence": "ACGT"},
            "tracks": []}"#;
        let options = scratch.file("view.json", options);
        let page = options.with_file_name("view.html");
        let found = run(&options, Some(page.as_path()));
        if crate::webpage::has_viewer() {
            let text = std::fs::read_to_string(&page).unwrap();
            assert!(text.contains("<title>view</title>"), "{found:?}");
        } else {
            assert_eq!(found, Err(crate::webpage::MISSING.to_owned()));
        }
    }

    /// A Hi-C track gets a cut of its map in bins that fit the page. The reference of a wide page
    /// can have a length in place of its bases.
    #[test]
    fn hic_tracks_get_a_cut_of_their_map() {
        let scratch = Scratch::new("page-hic");
        let map = include_bytes!("../../genie-formats/tests/data/contacts.hic");
        let file = scratch.file("map.hic", map);
        let options = r#"{"reference": {"name": "chr1", "start": 1, "length": 3000},
            "tracks": [{"name": "map.hic", "path": "map.hic", "range": [0, 20]}]}"#;
        let page = json::parse(&embedded(options, file.parent().unwrap()).unwrap()).unwrap();
        let track = &page.get("tracks").and_then(Json::list).unwrap()[0];
        assert_eq!(
            track.get("type").and_then(Json::text).as_deref(),
            Some("hic")
        );
        assert!(track.get("path").is_none() && track.get("range").is_some());
        let data = track.get("data").and_then(Json::text).unwrap();
        let bytes = bytes_of(&data, "the map").unwrap();
        let (map, normalization) = genie_web::data::contact_map(&bytes).unwrap();
        assert_eq!((map.bin, normalization.as_str()), (100, "KR"));
        assert_eq!(map.value(0, 0), Some(1.0));
        assert!(Viewer::from_page(&page.write(), &|_| Err(String::new())).is_ok());
        let wrong = options.replace("map.hic\", \"range", "none.hic\", \"range");
        assert!(embedded(&wrong, file.parent().unwrap()).is_err());
    }

    #[test]
    fn the_command_takes_options_and_a_file_for_the_page() {
        assert_eq!(
            parse(&words("page.json")).unwrap(),
            (PathBuf::from("page.json"), None)
        );
        assert_eq!(
            parse(&words("page.json out.json")).unwrap(),
            (PathBuf::from("page.json"), Some(PathBuf::from("out.json")))
        );
        let faults = [
            (
                "",
                "Give a JSON file of options. A second file is optional and gets the page.",
            ),
            (
                "a b c",
                "Give a JSON file of options. A second file is optional and gets the page.",
            ),
            (
                "page.json --width 400",
                "genie does not know the option --width.",
            ),
        ];
        for (arguments, fault) in faults {
            let error = parse(&words(arguments)).unwrap_err();
            assert!(error.starts_with(fault), "{arguments}: {error}");
            assert!(error.ends_with(USAGE), "{error}");
        }
    }

    /// The bytes of a data URL in the options of a page.
    fn data(options: &Json, key: &str) -> Vec<u8> {
        let text = options.get(key).and_then(Json::text).unwrap();
        assert!(text.starts_with("data:"), "{key}: {text}");
        bytes_of(&text, key).unwrap()
    }

    /// The page has the bytes of each file and a cut of the reads of the BAM file in the piece of
    /// the reference. A read at an edge of the piece is in the cut.
    #[test]
    fn pages_hold_the_data_of_their_files_and_the_reads_of_the_reference() {
        let scratch = Scratch::new("page");
        let piece = format!(">chr1\n{}\n", "ACGT".repeat(50));
        scratch.file("piece.fa", &piece);
        scratch.file("groups.tsv", "sample\tpop\nNA1\tEUR\n");
        scratch.file("genes.bed", "chr1\t120\t260\tgeneA\t0\t+\n");
        let reads = [
            read("before", 20, 60, 0),
            read("in", 150, 60, 0),
            read("edge", 300, 60, 0),
        ];
        let bam = scratch.bam("reads.bam", ("chr1", 1_000), &reads);
        let folder = bam.parent().unwrap();
        let page = embedded(OPTIONS, folder).unwrap();
        assert!(!page.contains("\"path\""), "{page}");
        let options = json::parse(&page).unwrap();
        let reference = options.get("reference").unwrap();
        assert_eq!(data(reference, "sequence"), piece.as_bytes());
        let samples = options.get("samples").unwrap();
        assert_eq!(data(samples, "data"), b"sample\tpop\nNA1\tEUR\n");
        let tracks = options.get("tracks").and_then(Json::list).unwrap();
        assert_eq!(data(&tracks[0], "data"), b"chr1\t120\t260\tgeneA\t0\t+\n");
        let part = Region::between(100, 300);
        let found = bam_reads(&data(&tracks[1], "data"), "chr1", part).unwrap();
        let names: Vec<&str> = found
            .alignments
            .iter()
            .map(|read| read.name.as_str())
            .collect();
        assert_eq!(names, ["in", "edge"]);
        let counts = genie_formats::counts::read(&data(&tracks[1], "coverage")).unwrap();
        assert_eq!(counts.coverage.depth(160), 1);
        let none = |name: &str| Err(format!("{name} is not in the page"));
        assert!(Viewer::from_page(&page, &none).is_ok());
        let file = scratch.file("page.json", OPTIONS);
        let out = file.with_file_name("out.json");
        for _ in 0..2 {
            run(&file, Some(&out)).unwrap();
            assert_eq!(std::fs::read_to_string(&out).unwrap(), page);
        }
        // A file in the wrong place of the command keeps its data.
        for wrong in ["page.json", "reads.bam"] {
            let wrong = file.with_file_name(wrong);
            let before = std::fs::read(&wrong).unwrap();
            assert!(run(&file, Some(&wrong)).is_err(), "{}", wrong.display());
            assert_eq!(std::fs::read(&wrong).unwrap(), before);
        }
    }

    /// A GFF3 or GTF track gets the lines of its file that the piece of the reference needs. A
    /// transcript that crosses the piece keeps all of its lines, also in a file compressed with
    /// gzip.
    #[test]
    fn pages_hold_the_lines_of_the_transcripts_in_the_piece() {
        let scratch = Scratch::new("page-gff");
        scratch.file("piece.fa", format!(">chr1\n{}\n", "ACGT".repeat(50)));
        let near = [
            "chr1\tsrc\tmRNA\t51\t450\t.\t+\t.\tID=t1\n",
            "chr1\tsrc\texon\t51\t80\t.\t+\t.\tParent=t1\n",
            "chr1\tsrc\texon\t401\t450\t.\t+\t.\tParent=t1\n",
        ]
        .concat();
        let far = "chr1\tsrc\tmRNA\t601\t700\t.\t+\t.\tID=t2\n\
            chr1\tsrc\texon\t601\t700\t.\t+\t.\tParent=t2\n";
        scratch.file("genes.gff3", format!("##gff-version 3\n{near}{far}"));
        let exon = |start: u64, end: u64, id: &str| {
            format!(
                "1\tsrc\texon\t{start}\t{end}\t.\t-\t.\tgene_id \"{id}\"; transcript_id \"{id}\";\n"
            )
        };
        let exons = format!("{}{}", exon(51, 80, "t1"), exon(401, 450, "t1"));
        let all = format!("{exons}{}", exon(601, 700, "t2"));
        let path = scratch.file(
            "genes.gtf.gz",
            genie_formats::gzip::compress(all.as_bytes()),
        );
        let options = r#"{"reference": {"name": "chr1", "start": 101, "path": "piece.fa"},
            "tracks": [{"name": "genes.gff3", "path": "genes.gff3"},
                {"name": "genes.gtf.gz", "path": "genes.gtf.gz"}]}"#;
        let page = embedded(options, path.parent().unwrap()).unwrap();
        let parsed = json::parse(&page).unwrap();
        let tracks = parsed.get("tracks").and_then(Json::list).unwrap();
        assert_eq!(data(&tracks[0], "data"), near.as_bytes());
        assert_eq!(data(&tracks[1], "data"), exons.as_bytes());
        let none = |name: &str| Err(format!("{name} is not in the page"));
        assert!(Viewer::from_page(&page, &none).is_ok());
    }

    fn fixture(name: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../genie-formats/tests/data")
            .join(name)
    }

    /// The page has the reads of a CRAM file as a BAM file. Their bases come from the genome that
    /// the reference names. The genome does not stay in the page.
    #[test]
    fn pages_hold_the_reads_of_cram_files() {
        let scratch = Scratch::new("page-cram");
        let genome = crate::reference::open(fixture("reference.fa.gz"), None, &mut |_| {}).unwrap();
        let part = Region::between(10_000, 14_000);
        let bases = String::from_utf8(genome.fetch(0, part).unwrap()).unwrap();
        let piece = scratch.file("piece.fa", format!(">chr1\n{bases}\n"));
        let folder = piece.parent().unwrap();
        let path = |name: &str| Json::Text(fixture(name).display().to_string()).write();
        let options = |genome: &str| {
            format!(
                r#"{{"reference": {{"name": "chr1", "start": 10001, "path": "piece.fa"{genome}}},
                "tracks": [{{"name": "reads.cram", "path": {}}}]}}"#,
                path("cram30.cram")
            )
        };
        let whole = format!(r#", "genome": {}"#, path("reference.fa.gz"));
        let page = json::parse(&embedded(&options(&whole), folder).unwrap()).unwrap();
        assert!(page.get("reference").unwrap().get("genome").is_none());
        let track = &page.get("tracks").and_then(Json::list).unwrap()[0];
        assert_eq!(
            track.get("type").and_then(Json::text).as_deref(),
            Some("bam")
        );
        assert!(track.get("path").is_none());
        let bam = track::open(fixture("cram.bam")).unwrap();
        let no_bases = |_: Region| Err("A BAM file needs no bases.".to_owned());
        let options_of_reads = (Options::default(), &[][..]);
        let place = ("chr1", "chr1");
        let cut = track::cut(&bam, place, (part, part), options_of_reads, no_bases).unwrap();
        let names = |bytes: &[u8]| -> Vec<String> {
            let found = bam_reads(bytes, "chr1", part).unwrap();
            found
                .alignments
                .iter()
                .map(|read| read.name.clone())
                .collect()
        };
        let found = names(&data(track, "data"));
        assert!(found.len() >= 10, "{found:?}");
        assert_eq!(found, names(&cut.bam));
        let none = |name: &str| Err(format!("{name} is not in the page"));
        assert!(Viewer::from_page(&page.write(), &none).is_ok());

        scratch.file("small.fa", ">chr2\nACGT\n");
        let faults = [
            (
                String::new(),
                "The reads of a CRAM file need the genome. Name its FASTA file with \"genome\" \
                 in the reference.",
            ),
            (
                r#", "genome": "small.fa""#.to_owned(),
                "small.fa has no contig chr1.",
            ),
        ];
        for (genome, fault) in faults {
            assert_eq!(embedded(&options(&genome), folder).unwrap_err(), fault);
        }
    }

    /// The page has the values of a bigWig or a bedGraph file in the piece of the reference, as
    /// the data of a bigWig track. A page with signals can have a longer reference than a page with
    /// reads.
    #[test]
    fn pages_hold_the_signals_of_their_files() {
        let scratch = Scratch::new("page-signals");
        let piece = scratch.file("piece.fa", format!(">chr1\n{}\n", "ACGT".repeat(10_000)));
        let lines = "chr1\t0\t200\t1\nchr1\t200\t300\t2.5\nchr1\t39000\t41000\t4\n\
            chr1\t50000\t50010\t9\nchr2\t0\t10\t1\n";
        scratch.file("depth.bedGraph", lines);
        let folder = piece.parent().unwrap();
        let options = format!(
            r#"{{"reference": {{"name": "chr1", "start": 101, "path": "piece.fa"}},
            "tracks": [{{"name": "depth.bedGraph", "path": "depth.bedGraph", "style": "line"}},
                {{"name": "Signal", "type": "bw", "path": {}}}]}}"#,
            Json::Text(fixture("signal.bw").display().to_string()).write()
        );
        let page = json::parse(&embedded(&options, folder).unwrap()).unwrap();
        let tracks = page.get("tracks").and_then(Json::list).unwrap();
        for track in tracks {
            let kind = track.get("type").and_then(Json::text);
            assert_eq!(kind.as_deref(), Some("bigwig"));
            assert!(track.get("path").is_none());
        }
        let style = tracks[0].get("style").and_then(Json::text);
        assert_eq!(style.as_deref(), Some("line"));
        let part = Region::between(100, 40_100);
        let found = |track: &Json| bigwig_signal(&data(track, "data"), "chr1", part).unwrap();
        let value = |start, end, value| Summary::single(Region::between(start, end), value);
        let depth = [
            value(0, 200, 1.0),
            value(200, 300, 2.5),
            value(39_000, 41_000, 4.0),
        ];
        assert_eq!(found(&tracks[0]), depth);
        let file = std::fs::read(fixture("signal.bw")).unwrap();
        let values = bigwig_signal(&file, "chr1", part).unwrap();
        assert!(values.len() > 20, "{}", values.len());
        assert_eq!(found(&tracks[1]), values);
        let none = |name: &str| Err(format!("{name} is not in the page"));
        assert!(Viewer::from_page(&page.write(), &none).is_ok());

        let other = options.replace("chr1", "chr3");
        scratch.file("piece.fa", ">chr3\nACGT\n");
        let fault = "depth.bedGraph has no contig chr3.";
        assert_eq!(embedded(&other, folder).unwrap_err(), fault);
    }

    /// A track with the address of its file stays as it is, also beside a track with a cut. The
    /// browser reads the file from its server.
    #[test]
    fn pages_keep_the_addresses_of_files_on_servers() {
        let scratch = Scratch::new("page-server");
        let bam = scratch.bam("reads.bam", ("chr1", 1_000), &[read("in", 150, 60, 0)]);
        let served = [
            r#"{"name":"HG002","url":"https://example.org/hg002.bam","index":"hg002.bai"}"#,
            r#"{"url":"data/depth.bw","style":"line"}"#,
        ];
        let options = OPTIONS.replace(
            r#"{"name": "genes.bed", "path": "genes.bed"}"#,
            &served.join(", "),
        );
        scratch.file("piece.fa", format!(">chr1\n{}\n", "ACGT".repeat(50)));
        scratch.file("groups.tsv", "sample\tpop\n");
        let page = json::parse(&embedded(&options, bam.parent().unwrap()).unwrap()).unwrap();
        let tracks = page.get("tracks").and_then(Json::list).unwrap();
        assert_eq!(tracks[0], json::parse(served[0]).unwrap());
        assert_eq!(tracks[1], json::parse(served[1]).unwrap());
        assert!(tracks[2].get("path").is_none());
    }

    #[test]
    fn pages_name_the_files_that_they_cannot_use() {
        let scratch = Scratch::new("page-faults");
        scratch.file("piece.fa", format!(">chr1\n{}\n", "ACGT".repeat(50)));
        scratch.file("long.fa", format!(">chr1\n{}\n", "ACGT".repeat(7_501)));
        let bam = scratch.bam("reads.bam", ("chr1", 100_000), &[read("in", 150, 60, 0)]);
        scratch.file("plain.bam", std::fs::read(&bam).unwrap());
        let folder = bam.parent().unwrap();
        let page = |reference: &str, track: &str| {
            format!(
                r#"{{"reference": {{"name": "{reference}", "start": 101, "path": "piece.fa"}},
                "tracks": [{track}]}}"#
            )
        };
        let reads = r#"{"name": "reads.bam", "path": "reads.bam"}"#;
        let faults = [
            (
                page("chr1", r#"{"name": "none.bed", "path": "none.bed"}"#),
                "genie cannot read none.bed.",
            ),
            (page("chr2", reads), "reads.bam has no contig chr2."),
            (
                page("chr1", reads).replace("piece.fa", "long.fa"),
                "A page shows the reads of reads.bam only with a reference of 30,000 bases or \
                 less.",
            ),
            (
                page("chr1", r#"{"name": "plain.bam", "path": "plain.bam"}"#),
                "There is no index plain.bam.bai. Index the file with samtools index.",
            ),
        ];
        for (options, fault) in faults {
            let error = embedded(&options, folder).unwrap_err();
            assert!(error.starts_with(fault), "{fault}: {error}");
        }
    }
}
