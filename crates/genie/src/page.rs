//! The page command. It writes the options of a page of the web viewer with the data of their
//! files in them. So the page works from a file and without a server. A BAM or CRAM track gets a
//! cut of its file, as a BAM file. The cut has the reads of the reference of the page.

use std::ffi::OsString;
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use genie_core::Region;
use genie_formats::json::{self, Json};
use genie_render::svg::base64;
use genie_web::data::same_contig;
use genie_web::viewer::{Viewer, kind_of};

use crate::reference::{self, Reference};
use crate::track::{self, Options, ReadFile};

pub const USAGE: &str = "Usage: genie page OPTIONS [PAGE]";

const NO_GENOME: &str = "The reads of a CRAM file need the genome. Name its FASTA file with \
    \"genome\" in the reference.";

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

/// Writes the page of a file of options to a file, or to the output without a file.
fn run(options: &Path, page: Option<&Path>) -> Result<(), String> {
    let text = fs::read_to_string(options)
        .map_err(|error| format!("genie cannot read {}. {error}", options.display()))?;
    let folder = options.parent().unwrap_or(Path::new(""));
    let text = embedded(&text, folder)?;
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

/// The options of a page with the data of the files that they name in them, as data URLs. The
/// paths of the files are relative to `folder`. A BAM or CRAM track gets a cut of the reads of
/// its file in the piece of the reference, with their depth. The reads of a CRAM file need the
/// bases of the genome, which the reference can name with the key "genome".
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
    let piece = if tracks.iter().any(has_reads) {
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
                Some(piece) if has_reads(track) => cut(track, folder, piece, &mut genome)?,
                _ => embed(track, "data", &read)?,
            }
        }
    }
    Ok(options.write())
}

/// The kind of a track in lower case, which the type of the track or the name of its file gives.
fn kind(track: &Json) -> String {
    let name = || kind_of(&track.get("name").and_then(Json::text).unwrap_or_default());
    let kind = track.get("type").and_then(Json::text).unwrap_or_else(name);
    kind.to_ascii_lowercase()
}

/// True for a track of the reads of a BAM or CRAM file.
fn has_reads(track: &Json) -> bool {
    matches!(kind(track).as_str(), "bam" | "cram")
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

/// Puts a cut of the reads of the BAM or CRAM file of a track in the track, with the depth of
/// all its reads. The cut has the reads that the app shows with the defaults of new tracks. It is
/// a BAM file, so the track of a CRAM file gets the type of a BAM track.
fn cut(
    track: &mut Json,
    folder: &Path,
    (contig, part): &(String, Region),
    genome: &mut Genome<'_>,
) -> Result<(), String> {
    let is_bam = kind(track) == "bam";
    let Json::Object(pairs) = track else {
        return Ok(());
    };
    let Some(at) = pairs.iter().position(|(name, _)| name == "path") else {
        return Ok(());
    };
    let Json::Text(path) = &pairs[at].1 else {
        return Ok(());
    };
    if part.len() > ReadFile::SPAN {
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
    let bases = |region: Region| genome.bases(contig, region);
    let cut = track::cut(
        &source,
        name,
        (*part, *part),
        (Options::default(), &[]),
        bases,
    )?;
    pairs.remove(at);
    pairs.retain(|(name, _)| name != "data" && name != "coverage" && (is_bam || name != "type"));
    if !is_bam {
        pairs.push(("type".to_owned(), Json::Text("bam".to_owned())));
    }
    pairs.push(("coverage".to_owned(), data_url(&cut.counts)));
    pairs.push(("data".to_owned(), data_url(&cut.bam)));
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
    use genie_formats::json::{self, Json};
    use genie_web::data::{bam_reads, bytes_of};
    use genie_web::viewer::Viewer;

    use super::{USAGE, embedded, parse, run};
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
        run(&file, Some(&out)).unwrap();
        assert_eq!(std::fs::read_to_string(&out).unwrap(), page);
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
        let cut = track::cut(&bam, "chr1", (part, part), options_of_reads, no_bases).unwrap();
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
