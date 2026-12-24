use std::collections::HashSet;
use std::ffi::OsString;
use std::fs::{self, File};
use std::io::BufReader;
use std::ops::RangeInclusive;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::sync::Arc;
use std::sync::atomic::AtomicBool;
use std::time::SystemTime;

use genie_core::{Locus, Span, Target};
use genie_formats::features::Entry;
use genie_formats::{bed, http};

use crate::export;
use crate::font;
use crate::genome;
use crate::kept;
use crate::location::Location;
use crate::paths::{self, file_name};
use crate::prepare::{self, Check, Step};
use crate::reference;
use crate::saved::Saved;
use crate::settings::Settings;
use crate::theme::Appearance;
use crate::tiles::TILING;
use crate::track;

use super::sessions::local;
use super::{Celling, Genie, Message, Motifing, Sampling};

pub(super) const USAGE: &str = "Usage: genie snapshot SESSION REGIONS FOLDER [--width POINTS] [--theme light|dark] [--format png|svg]";
const WIDTH: f32 = 1280.0;
const WIDTHS: RangeInclusive<f32> = 200.0..=4096.0;

#[derive(Debug, Clone, PartialEq)]
pub(super) struct Request {
    pub(super) session: PathBuf,
    pub(super) regions: PathBuf,
    pub(super) folder: PathBuf,
    pub(super) width: f32,
    pub(super) dark: bool,
    pub(super) svg: bool,
}

impl Request {
    pub(super) fn parse(arguments: &[OsString]) -> Result<Self, String> {
        let wrong = |message: &str| format!("{message}\n{USAGE}");
        let mut files = Vec::new();
        let (mut width, mut dark, mut svg) = (WIDTH, false, false);
        let mut rest = arguments.iter();
        while let Some(argument) = rest.next() {
            match argument.to_str() {
                Some("--width") => {
                    width = rest
                        .next()
                        .and_then(|value| value.to_str()?.parse::<f32>().ok())
                        .filter(|value| WIDTHS.contains(value))
                        .ok_or_else(|| wrong("The width must be a number from 200 to 4,096."))?;
                }
                Some("--theme") => {
                    dark = match rest.next().and_then(|value| value.to_str()) {
                        Some("light") => false,
                        Some("dark") => true,
                        _ => return Err(wrong("The theme must be light or dark.")),
                    };
                }
                Some("--format") => {
                    svg = match rest.next().and_then(|value| value.to_str()) {
                        Some("png") => false,
                        Some("svg") => true,
                        _ => return Err(wrong("The format must be png or svg.")),
                    };
                }
                Some(option) if option.starts_with("--") => {
                    return Err(wrong(&format!("genie does not know the option {option}.")));
                }
                _ => files.push(PathBuf::from(argument)),
            }
        }
        let [session, regions, folder] = <[PathBuf; 3]>::try_from(files)
            .map_err(|_| wrong("Give a session file, a BED file of regions and a folder."))?;
        Ok(Self {
            session,
            regions,
            folder,
            width,
            dark,
            svg,
        })
    }
}

pub fn command(arguments: &[OsString]) -> ExitCode {
    let request = match Request::parse(arguments) {
        Ok(request) => request,
        Err(error) => {
            eprintln!("{error}");
            return ExitCode::from(2);
        }
    };
    font::load();
    let files = paths::config_dir()
        .map(|folder| Settings::load(&folder).files)
        .unwrap_or_default();
    http::allow_at_once(files.requests.into());
    match run(&request, files.cache(), &mut |line| println!("{line}")) {
        Ok(0) => ExitCode::SUCCESS,
        Ok(_) => ExitCode::FAILURE,
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}

pub(super) fn image_names(entries: &[Entry], extension: &str) -> Vec<String> {
    let mut used = HashSet::new();
    entries
        .iter()
        .map(|entry| {
            let stem = if entry.name.is_empty() {
                export::stem(&entry.contig, entry.span)
            } else {
                export::safe(&entry.name)
            };
            let mut name = format!("{stem}.{extension}");
            let mut copy = 1;
            while !used.insert(name.to_lowercase()) {
                copy += 1;
                name = format!("{stem}-{copy}.{extension}");
            }
            name
        })
        .collect()
}

/// Saves the images of a request, with the indexes and copies in a cache folder. The result is the
/// number of the images and the files that are missing.
pub(super) fn run(
    request: &Request,
    cache: Option<PathBuf>,
    report: &mut dyn FnMut(String),
) -> Result<usize, String> {
    let session = file_name(&request.session);
    let saved = Saved::load(&request.session)
        .map_err(|error| format!("genie cannot open the session {session}. {error}"))?;
    let regions = read_regions(&request.regions)?;
    let mut genie = Genie {
        cache,
        ..Genie::default()
    };
    genie.settings.motion = false;
    genie.settings.appearance = if request.dark {
        Appearance::Dark
    } else {
        Appearance::Light
    };
    let mut failed = genie.open_now(saved, report)?;
    let _ = genie.update(Message::Resized(request.width));
    fs::create_dir_all(&request.folder).map_err(|error| {
        format!(
            "genie cannot make the folder {}. {error}",
            request.folder.display()
        )
    })?;
    let count = regions.len();
    let extension = if request.svg { "svg" } else { "png" };
    let names = image_names(&regions, extension);
    let title = genie
        .session
        .as_ref()
        .map(|session| session.figure.title.clone())
        .unwrap_or_default();
    for (index, (entry, name)) in regions.iter().zip(names).enumerate() {
        let number = index + 1;
        let path = request.folder.join(&name);
        let shown = if entry.name.is_empty() {
            title.clone()
        } else {
            entry.name.clone()
        };
        genie.on_session(|session| session.figure.title = shown);
        let result = genie
            .visit(entry)
            .and_then(|()| genie.save(path, request.svg));
        match result {
            Ok(()) => report(format!("Saved {name} ({number} of {count}).")),
            Err(error) => {
                failed += 1;
                let locus = Locus {
                    name: entry.contig.clone(),
                    span: Span::Region(entry.span),
                };
                report(format!("No image for region {number} ({locus}). {error}"));
            }
        }
    }
    Ok(failed)
}

fn read_regions(path: &Path) -> Result<Vec<Entry>, String> {
    let name = file_name(path);
    let file = File::open(path).map_err(|error| format!("genie cannot open {name}. {error}"))?;
    let regions = bed::regions(BufReader::new(file))
        .map_err(|error| format!("The file {name} is not valid. {error}"))?;
    Ok(regions.into_iter().map(|(entry, _)| entry).collect())
}

impl Genie {
    /// Opens a session with all of its files, before anything else goes on. The result is the
    /// number of its files that did not open. The report has a line about each of them.
    pub(super) fn open_now(
        &mut self,
        mut saved: Saved,
        report: &mut dyn FnMut(String),
    ) -> Result<usize, String> {
        let mut failed = 0;
        let genome = saved.genome.as_deref().and_then(genome::find);
        let folder = genome
            .as_ref()
            .zip(self.cache.as_ref())
            .map(|(genome, cache)| genome.folder(cache));
        for track in &mut saved.tracks {
            track.location = local(&track.location, genome.as_ref(), folder.as_deref());
        }
        let tracks = saved.tracks.iter().map(|track| track.location.clone());
        let tracks: Vec<Location> = tracks.collect();
        let cache = self.cache.clone();
        let reference = match (&genome, &folder, &saved.sizes) {
            (Some(genome), Some(folder), _) => genome::open(genome, folder, SystemTime::now())?,
            (_, _, Some(sizes)) => {
                let location = saved.reference.clone();
                reference::open_sized(location, sizes, cache.as_deref(), &mut |_| {})?
            }
            _ => reference::open(saved.reference.clone(), cache.as_deref(), &mut |_| {})?,
        };
        let samples = saved.samples.clone();
        let cell_tables: Vec<(Location, Location, String)> = saved
            .tracks
            .iter()
            .zip(&tracks)
            .filter_map(|(found, track)| {
                let (table, column) = found.cells.clone()?;
                Some((track.clone(), table, column))
            })
            .collect();
        self.pending.clone_from(&tracks);
        self.restoring = Some(saved);
        let _ = self.update(Message::Opened(Ok(Arc::new(reference))));
        for location in tracks {
            if matches!(location, Location::Made(_)) {
                continue;
            }
            if track::is_motifs(&location) {
                let set = super::motifs::read(&location).map(Arc::new);
                if let Err(error) = &set {
                    failed += 1;
                    report(super::cannot_open(
                        &format!("the motifs {}", location.name()),
                        error,
                    ));
                }
                let _ = self.update(Message::Motifs(Motifing::Read(location, set)));
                continue;
            }
            let name = location.name();
            let result = self.open_track_now(location, report).map(Arc::new);
            if let Err(error) = &result {
                failed += 1;
                report(super::cannot_open(&format!("the track {name}"), error));
            }
            let _ = self.update(Message::TrackOpened(result));
        }
        if let Some(location) = samples {
            let result = super::samples::read(&location).map(Arc::new);
            if let Err(error) = &result {
                failed += 1;
                report(error.clone());
            }
            let opened = Sampling::Opened(location, result);
            let _ = self.update(Message::Samples(opened));
        }
        for (track, table, column) in cell_tables {
            let id = self.session.as_ref().and_then(|session| {
                let found = session.tracks.iter();
                found
                    .map(|known| (known.id, &known.source.location))
                    .find(|(_, location)| **location == track)
                    .map(|(id, _)| id)
            });
            let Some(id) = id else {
                continue;
            };
            let result = super::cells::read(&table).map(Arc::new);
            if let Err(error) = &result {
                failed += 1;
                report(error.clone());
            }
            let opened = Celling::Opened(id, table, result, Some(column));
            let _ = self.update(Message::Cells(opened));
        }
        Ok(failed)
    }

    fn open_track_now(
        &self,
        location: Location,
        report: &mut dyn FnMut(String),
    ) -> Result<track::Source, String> {
        if let Some(copy) = kept::find(self.cache.as_deref(), &location) {
            return track::open_with(location, Some(copy));
        }
        match prepare::check(&location, self.cache.as_deref())? {
            Check::Ready => track::open(location),
            Check::Prepared(prepared) => track::open_with(location, Some(prepared)),
            Check::Needs(work) => {
                let cache = self.cache.as_deref().ok_or(prepare::NO_CACHE)?;
                let mut last = None;
                let mut progress = |step: Step, _| {
                    if last != Some(step) {
                        last = Some(step);
                        report(format!("{} {}…", step.verb(), work.name));
                    }
                };
                let prepared = prepare::run(&work, cache, &mut progress, &AtomicBool::new(false))?;
                track::open_with(location, Some(prepared))
            }
        }
    }

    pub(super) fn visit(&mut self, entry: &Entry) -> Result<(), String> {
        let contig = self
            .session
            .as_ref()
            .and_then(|session| session.reference.assembly.find(&entry.contig))
            .ok_or_else(|| format!("The reference has no contig {}.", entry.contig))?;
        let width = self.width;
        self.on_session(|session| session.join(width));
        let _ = self.go_to(Target {
            contig,
            span: Span::Region(entry.span),
        });
        self.load_now();
        Ok(())
    }

    pub(super) fn save(&self, path: PathBuf, svg: bool) -> Result<(), String> {
        let session = self
            .session
            .as_ref()
            .ok_or_else(|| "There is no reference.".to_owned())?;
        if svg {
            return fs::write(path, self.figure(session))
                .map_err(|error| format!("The image could not be saved. {error}"));
        }
        let width = self.main_width(session);
        let image = export::render(self.export_view(session), width, &self.theme())
            .ok_or_else(|| "The view could not be drawn.".to_owned())?;
        export::save(path, &image).map(|_| ())
    }

    pub(super) fn load_now(&mut self) {
        let Some(session) = &self.session else {
            return;
        };
        let (contig, viewport) = (session.contig, session.viewport);
        let reference = Arc::clone(&session.reference);
        let visible = viewport.visible();
        let view = (visible.len(), track::step(viewport.scale()));
        let jobs: Vec<_> = session
            .tracks
            .iter()
            .filter_map(|track| {
                let (contig, region) = track.slot.wanted?;
                let place = (&reference.assembly, contig);
                let job = track::Job::of(&session.tracks, track, place, view)?;
                Some((track.id, (contig, region), job))
            })
            .collect();
        if viewport.scale() <= 1.0 {
            self.tiles.clear();
            let wanted = visible.expand(visible.len(), viewport.length());
            for key in self.tiles.request(contig, wanted) {
                let bases = reference.fetch(key.contig, TILING.span(key.index));
                self.tile_loaded(self.generation, key, bases.map(Arc::from));
            }
        }
        for (id, (contig, region), job) in jobs {
            let result = job.load(&reference, region).map(Arc::new);
            self.on_session(|session| session.accept((id, 0), contig, region, result));
        }
        self.on_session(|session| {
            track::domains::refresh(&mut session.tracks, 0, (contig, viewport));
        });
    }
}

#[cfg(test)]
mod tests {
    use std::ffi::OsString;
    use std::fs;
    use std::path::{Path, PathBuf};
    use std::sync::Arc;

    use genie_core::Region;
    use genie_core::compare::Outcome;
    use genie_formats::features::Entry;

    use genie_web::viewer::Viewer;

    use super::{Genie, Message, Request, USAGE, image_names};
    use crate::saved::Saved;
    use crate::scratch::{Scratch, read};
    use crate::theme::Appearance;
    use crate::{export, font, paths, reference, svg, track};

    /// The index of the 1,000 bases of the test reference, so that the tests make no index in
    /// the cache folder of this computer.
    const FAI: &str = "chr1\t1000\t6\t1000\t1001\n";

    fn args(words: &[&str]) -> Vec<OsString> {
        words.iter().map(OsString::from).collect()
    }

    /// Saves the images of a request with the cache folder of the system, as with first settings.
    fn run(request: &Request, report: &mut dyn FnMut(String)) -> Result<usize, String> {
        super::run(request, paths::cache_dir(), report)
    }

    #[test]
    fn requests_take_a_session_regions_a_folder_and_options() {
        let request = Request::parse(&args(&["work.genie", "regions.bed", "out"])).unwrap();
        assert_eq!(
            request,
            Request {
                session: PathBuf::from("work.genie"),
                regions: PathBuf::from("regions.bed"),
                folder: PathBuf::from("out"),
                width: 1280.0,
                dark: false,
                svg: false,
            }
        );
        let words = [
            "--width",
            "800",
            "work.genie",
            "--theme",
            "dark",
            "regions.bed",
            "--format",
            "svg",
            "out",
        ];
        let request = Request::parse(&args(&words)).unwrap();
        assert_eq!(
            (request.width, request.dark, request.svg),
            (800.0, true, true)
        );
        let wrong: [&[&str]; 7] = [
            &["a", "b", "c", "--format", "gif"],
            &["work.genie", "regions.bed"],
            &["a", "b", "c", "d"],
            &["a", "b", "c", "--width"],
            &["a", "b", "c", "--width", "50"],
            &["a", "b", "c", "--theme", "blue"],
            &["a", "b", "c", "--size", "9"],
        ];
        for words in wrong {
            let error = Request::parse(&args(words)).unwrap_err();
            assert!(error.ends_with(USAGE), "{error}");
        }
    }

    fn entry(name: &str, contig: &str, start: u64, end: u64) -> Entry {
        Entry {
            name: name.to_owned(),
            contig: contig.to_owned(),
            span: Region::between(start, end),
        }
    }

    #[test]
    fn images_take_the_region_name_or_the_locus() {
        let entries = [
            entry("BRCA1", "chr17", 10, 20),
            entry("", "chr1", 99, 200),
            entry("BRCA1", "chr17", 30, 40),
            entry("a/b c", "chr2", 0, 5),
        ];
        assert_eq!(
            image_names(&entries, "png"),
            ["BRCA1.png", "chr1_100-200.png", "BRCA1-2.png", "a_b_c.png"]
        );
        assert_eq!(image_names(&entries[..1], "svg"), ["BRCA1.svg"]);
    }

    #[test]
    fn snapshots_save_one_image_per_region() {
        let scratch = Scratch::new("snapshot");
        let bases = "ACGT".repeat(250);
        scratch.file("ref.fa", format!(">chr1\n{bases}\n"));
        scratch.file("ref.fa.fai", FAI);
        scratch.file("genes.bed", "chr1\t100\t400\tgeneA\t0\t+\n");
        let session = scratch.file(
            "work.genie",
            "[session]\nreference = ref.fa\nlocus = chr1:1-1000\n[track]\nfile = genes.bed\n",
        );
        let regions = scratch.file(
            "regions.bed",
            "chr1\t100\t400\tgeneA\nchr1\t0\t50\nchrZ\t0\t10\tlost\n",
        );
        let folder = session.with_file_name("pictures");
        let request = Request {
            session,
            regions,
            folder: folder.clone(),
            width: 400.0,
            dark: true,
            svg: false,
        };
        let mut lines = Vec::new();
        let failed = run(&request, &mut |line| lines.push(line)).unwrap();
        assert_eq!(failed, 1);
        assert_eq!(
            lines,
            [
                "Saved geneA.png (1 of 3).",
                "Saved chr1_1-50.png (2 of 3).",
                "No image for region 3 (chrZ:1-10). The reference has no contig chrZ."
            ]
        );
        let png = fs::read(folder.join("geneA.png")).unwrap();
        assert_eq!(png[16..20], 800_u32.to_be_bytes());
        assert!(folder.join("chr1_1-50.png").is_file());
        let request = Request {
            svg: true,
            ..request
        };
        assert_eq!(run(&request, &mut |_| {}), Ok(1));
        let svg = fs::read_to_string(folder.join("geneA.svg")).unwrap();
        assert!(
            svg.starts_with("<svg") && svg.contains(">geneA</text>"),
            "{svg}"
        );
    }

    /// The images without a track are saved, but the exit code tells that something is missing.
    #[test]
    fn snapshots_without_a_track_count_it() {
        let scratch = Scratch::new("snapshot-missing");
        scratch.file("ref.fa", format!(">chr1\n{}\n", "ACGT".repeat(250)));
        scratch.file("ref.fa.fai", FAI);
        let session = scratch.file(
            "work.genie",
            "[session]\nreference = ref.fa\n[track]\nfile = none.bed\n",
        );
        let regions = scratch.file("regions.bed", "chr1\t0\t50\n");
        let folder = session.with_file_name("pictures");
        let request = Request {
            session,
            regions,
            folder: folder.clone(),
            width: 400.0,
            dark: false,
            svg: true,
        };
        let mut lines = Vec::new();
        assert_eq!(run(&request, &mut |line| lines.push(line)), Ok(1));
        assert!(lines[0].starts_with("genie cannot open"), "{lines:?}");
        assert!(lines[0].contains("none.bed"), "{lines:?}");
        assert_eq!(lines[1..], ["Saved chr1_1-50.svg (1 of 1)."]);
        assert!(folder.join("chr1_1-50.svg").is_file());
    }

    #[test]
    fn snapshots_take_the_region_name_as_the_title() {
        let scratch = Scratch::new("snapshot-titles");
        scratch.file("ref.fa", format!(">chr1\n{}\n", "ACGT".repeat(250)));
        scratch.file("ref.fa.fai", FAI);
        let session = scratch.file(
            "work.genie",
            "[session]\nreference = ref.fa\n[figure]\ntitle = Study A\n",
        );
        let regions = scratch.file("regions.bed", "chr1\t100\t400\tgeneA\nchr1\t0\t50\n");
        let folder = session.with_file_name("pictures");
        let request = Request {
            session,
            regions,
            folder: folder.clone(),
            width: 400.0,
            dark: false,
            svg: true,
        };
        assert_eq!(run(&request, &mut |_| {}), Ok(0));
        let named = fs::read_to_string(folder.join("geneA.svg")).unwrap();
        assert!(named.contains(">geneA</tspan>"), "{named}");
        assert!(!named.contains("Study A"), "{named}");
        let plain = fs::read_to_string(folder.join("chr1_1-50.svg")).unwrap();
        assert!(plain.contains(">Study A</tspan>"), "{plain}");
    }

    #[test]
    fn snapshots_make_the_tracks_of_the_reference() {
        let scratch = Scratch::new("snapshot-made");
        let bases = format!("{}GAATTC{}", "A".repeat(500), "A".repeat(494));
        scratch.file("ref.fa", format!(">chr1\n{bases}\n"));
        scratch.file("ref.fa.fai", FAI);
        let session = scratch.file(
            "work.genie",
            "[session]\nreference = ref.fa\n[track]\nmade = sites EcoRI\n",
        );
        let regions = scratch.file("regions.bed", "chr1\t450\t560\tsite\n");
        let folder = session.with_file_name("pictures");
        let request = Request {
            session,
            regions,
            folder: folder.clone(),
            width: 400.0,
            dark: false,
            svg: true,
        };
        let mut lines = Vec::new();
        assert_eq!(run(&request, &mut |line| lines.push(line)), Ok(0));
        assert_eq!(lines, ["Saved site.svg (1 of 1)."]);
        let svg = fs::read_to_string(folder.join("site.svg")).unwrap();
        assert!(svg.contains(">EcoRI sites<"), "{svg}");
        assert!(svg.contains(">EcoRI<"), "{svg}");
    }

    #[test]
    fn snapshots_show_the_sites_of_motif_tracks() {
        let scratch = Scratch::new("snapshot-motifs");
        let bases = format!("{}GATTACA{}", "T".repeat(500), "T".repeat(493));
        scratch.file("ref.fa", format!(">chr1\n{bases}\n"));
        scratch.file("ref.fa.fai", FAI);
        let rows = [
            "0.01 0.01 0.97 0.01",
            "0.97 0.01 0.01 0.01",
            "0.01 0.01 0.01 0.97",
            "0.01 0.01 0.01 0.97",
            "0.97 0.01 0.01 0.01",
            "0.01 0.97 0.01 0.01",
            "0.97 0.01 0.01 0.01",
        ];
        scratch.file(
            "gata.meme",
            format!(
                "MEME version 4\n\nMOTIF M1 GATA\nletter-probability matrix: w= 7\n{}\n",
                rows.join("\n")
            ),
        );
        let session = scratch.file(
            "work.genie",
            "[session]\nreference = ref.fa\n[track]\nfile = gata.meme\nmotifs = M1\np = 0.0001\n",
        );
        let regions = scratch.file("regions.bed", "chr1\t480\t540\tsite\n");
        let folder = session.with_file_name("pictures");
        let request = Request {
            session,
            regions,
            folder: folder.clone(),
            width: 400.0,
            dark: false,
            svg: true,
        };
        let mut lines = Vec::new();
        assert_eq!(run(&request, &mut |line| lines.push(line)), Ok(0));
        assert_eq!(lines, ["Saved site.svg (1 of 1)."]);
        let svg = fs::read_to_string(folder.join("site.svg")).unwrap();
        assert!(svg.contains(">GATA motifs<"), "{svg}");
        assert!(svg.contains(">GATA<"), "{svg}");
    }

    #[test]
    fn snapshots_show_the_species_of_a_multiple_alignment() {
        let scratch = Scratch::new("snapshot-species");
        let bases = "ACGT".repeat(250);
        scratch.file("ref.fa", format!(">chr1\n{bases}\n"));
        scratch.file("ref.fa.fai", FAI);
        scratch.file(
            "small.maf",
            "a\ns hg38.chr1 100 20 + 1000 ACGTACGTACGTACGTACGT\n\
             s panTro6.chr1 200 20 + 900 ACGTACGTACGTACGTACGT\n\
             s mm39.chr4 40 18 - 500 ACCTACG--CGTACGTACGT\n",
        );
        let session = scratch.file(
            "work.genie",
            "[session]\nreference = ref.fa\n[track]\nfile = small.maf\n",
        );
        let regions = scratch.file("regions.bed", "chr1\t95\t125\tblock\n");
        let folder = session.with_file_name("pictures");
        let request = Request {
            session,
            regions,
            folder: folder.clone(),
            width: 400.0,
            dark: false,
            svg: true,
        };
        let mut lines = Vec::new();
        assert_eq!(run(&request, &mut |line| lines.push(line)), Ok(0));
        assert_eq!(lines, ["Saved block.svg (1 of 1)."]);
        let svg = fs::read_to_string(folder.join("block.svg")).unwrap();
        for words in [">small.maf<", ">Chimp<", ">Mouse<"] {
            assert!(svg.contains(words), "{words} {svg}");
        }
    }

    #[test]
    fn snapshots_show_one_region_from_sessions_with_panels() {
        let scratch = Scratch::new("snapshot-panels");
        scratch.file("ref.fa", format!(">chr1\n{}\n", "ACGT".repeat(250)));
        scratch.file("ref.fa.fai", FAI);
        let session = scratch.file(
            "work.genie",
            "[session]\nreference = ref.fa\nlocus = chr1:1-500 chr1:501-1000\n",
        );
        let regions = scratch.file("regions.bed", "chr1\t100\t400\tgeneA\n");
        let folder = session.with_file_name("pictures");
        let request = Request {
            session,
            regions,
            folder: folder.clone(),
            width: 400.0,
            dark: false,
            svg: true,
        };
        assert_eq!(run(&request, &mut |_| {}), Ok(0));
        let svg = fs::read_to_string(folder.join("geneA.svg")).unwrap();
        assert!(svg.contains(">chr1:101-400<"), "{svg}");
    }

    #[test]
    fn missing_files_stop_the_snapshots() {
        let scratch = Scratch::new("snapshot-missing");
        let session = scratch.file("work.genie", "[session]\nreference = gone.fa\n");
        let regions = scratch.file("regions.bed", "chr1\t0\t10\n");
        let request = Request {
            session: session.clone(),
            regions,
            folder: session.with_file_name("out"),
            width: 400.0,
            dark: false,
            svg: false,
        };
        assert!(run(&request, &mut |_| {}).is_err());
        let request = Request {
            regions: session.with_file_name("none.bed"),
            ..request
        };
        assert!(run(&request, &mut |_| {}).is_err());
    }
    /// The variants of the page that the app and the web viewer both draw, with the calls of three
    /// samples.
    const CALLS: &str = "##fileformat=VCFv4.2\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA1\tNA2\tNA3\n\
        chr1\t150\trs1\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1\t0/0\n\
        chr1\t250\trs2\tC\tT\t.\tPASS\t.\tGT\t./.\t0/1\t0/1\n\
        chr1\t330\trs3\tG\tA\t.\tPASS\t.\tGT\t1/1\t0/0\t0|1\n";

    /// The breakends of the page. Two of them join each other, and one goes to another contig.
    const BREAKS: &str = "##fileformat=VCFv4.2\n\
        ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
        chr1\t120\tbnd_1\tA\tA[chr1:380[\t.\tPASS\tSVTYPE=BND\n\
        chr1\t300\tbnd_3\tG\tG]chr2:500]\t.\tPASS\tSVTYPE=BND\n\
        chr1\t380\tbnd_2\tC\t]chr1:120]C\t.\tPASS\tSVTYPE=BND\n";

    /// The options of the web viewer for the page of the session in the test.
    const PAGE: &str = r#"{"reference": {"name": "chr1", "path": "ref.fa"}, "width": 800,
        "title": "geneA", "label": "ref.fa", "locus": "chr1:51-450",
        "samples": {"name": "groups.tsv", "path": "groups.tsv"},
        "tracks": [{"name": "genes.bed", "path": "genes.bed"},
            {"name": "calls.vcf", "path": "calls.vcf", "groupSamples": "pop",
            "colorSamples": "pop"},
            {"name": "breaks.vcf", "path": "breaks.vcf"}]}"#;

    /// The most pixels in a thousand that can differ between the PNG of the app and the PNG of
    /// the web viewer. The caption of the app puts its text up to a pixel away from the text of
    /// the page. Nothing else differs.
    const TEXT_PIXELS: usize = 5;

    /// A session with a page of features, variants and breakends. `more` has other sections.
    fn page_session(scratch: &Scratch, more: &str) -> PathBuf {
        let bases = "ACGT".repeat(250);
        scratch.file("ref.fa", format!(">chr1\n{bases}\n"));
        scratch.file("ref.fa.fai", FAI);
        scratch.file(
            "genes.bed",
            "chr1\t100\t400\tgeneA\t0\t+\t150\t350\t0\t2\t100,100,\t0,200,\n",
        );
        scratch.file("calls.vcf", CALLS);
        scratch.file("breaks.vcf", BREAKS);
        let groups =
            "sample\tpop\tFather\tMother\nNA1\tEUR\tNA2\tNA3\nNA2\tAFR\t\t\nNA3\tEUR\t\t\n";
        scratch.file("groups.tsv", groups);
        let session = format!(
            "[session]\nreference = ref.fa\nlocus = chr1:1-1000\n[samples]\nfile = groups.tsv\n\
             [track]\nfile = genes.bed\n[track]\nfile = calls.vcf\ngroup samples = pop\n\
             color samples = pop\n[track]\nfile = breaks.vcf\n{more}"
        );
        scratch.file("work.genie", session)
    }

    /// The app with the page of a session, in the light or the dark look.
    fn page_view(session: &Path, dark: bool) -> Genie {
        view_of(session, dark, (50, 450))
    }

    /// The app with a region of chr1 of a session, in the light or the dark look.
    fn view_of(session: &Path, dark: bool, (start, end): (u64, u64)) -> Genie {
        let mut genie = Genie::default();
        genie.settings.motion = false;
        genie.settings.appearance = if dark {
            Appearance::Dark
        } else {
            Appearance::Light
        };
        genie
            .open_now(Saved::load(session).unwrap(), &mut |_| {})
            .unwrap();
        let _ = genie.update(Message::Resized(800.0));
        genie.on_session(|session| session.figure.title = "geneA".to_owned());
        genie.visit(&entry("geneA", "chr1", start, end)).unwrap();
        genie
    }

    /// A session with two variant files that compare loads what the other file has for each
    /// variant, so the images show it too.
    #[test]
    fn snapshots_compare_the_variants_of_two_files() {
        let scratch = Scratch::new("snapshot-compare");
        scratch.file("ref.fa", format!(">chr1\n{}\n", "ACGT".repeat(250)));
        scratch.file("ref.fa.fai", FAI);
        let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let row = |place: u64, id: &str| format!("chr1\t{place}\t{id}\tA\tG\t.\tPASS\t.\n");
        let calls = [header, &row(101, "both"), &row(201, "alone")].concat();
        scratch.file("calls.vcf", calls);
        scratch.file("truth.vcf", [header, &row(101, "truth")].concat());
        let session = "[session]\nreference = ref.fa\nlocus = chr1:1-1000\n\
                       [track]\nfile = calls.vcf\nagainst = 2\nhide = Comparison: In both files\n\
                       [track]\nfile = truth.vcf\n";
        let genie = page_view(&scratch.file("work.genie", session), true);
        let tracks = &genie.session.as_ref().unwrap().tracks;
        let found = |track: &track::Track| -> Vec<(String, Option<Outcome>)> {
            let track::Content::Variants(calls) = &track.data(0).unwrap().content else {
                panic!("expected variants");
            };
            let variants = calls.variants.iter();
            variants
                .map(|variant| {
                    let compared = variant.compared.as_ref();
                    (variant.id.clone(), compared.map(|found| found.outcome))
                })
                .collect()
        };
        let one = |id: &str, outcome: Outcome| [(id.to_owned(), Some(outcome))];
        assert_eq!(found(&tracks[0]), one("alone", Outcome::Only));
        assert_eq!(found(&tracks[1]), one("truth", Outcome::Shared));
    }

    /// Checks that the two pages have the same marks. The app draws its PNG with its own widgets.
    /// That PNG differs from the PNG of the web viewer only in a few pixels of text.
    fn same_pages(genie: &Genie, viewer: &mut Viewer, dark: bool) {
        let shown = genie.session.as_ref().unwrap();
        let (ours, theirs) = (genie.figure_marks(shown), viewer.picture(dark, svg::width));
        assert_eq!(
            (ours.width, ours.height, ours.background),
            (theirs.width, theirs.height, theirs.background)
        );
        let first = ours
            .marks
            .iter()
            .zip(&theirs.marks)
            .position(|(a, b)| a != b);
        let differ = first.map(|at| (&ours.marks[at], &theirs.marks[at]));
        assert_eq!(differ, None, "the first mark that differs, dark {dark}");
        assert_eq!(ours.marks.len(), theirs.marks.len(), "dark {dark}");
        let app = export::render(genie.export_view(shown), genie.width, &genie.theme()).unwrap();
        let web = crate::image::png(viewer, dark).unwrap();
        assert_eq!((app.width, app.height), (web.width, web.height));
        let far = app
            .rgba
            .chunks(4)
            .zip(web.rgba.chunks(4))
            .filter(|(a, b)| a.iter().zip(*b).any(|(x, y)| x.abs_diff(*y) > 32))
            .count();
        let all = app.rgba.len() / 4;
        assert!(
            far * 1000 <= all * TEXT_PIXELS,
            "{far} of {all} pixels differ, dark {dark}"
        );
    }

    /// The web viewer draws the page of the app. Both draw one page from the same files, in the
    /// light and the dark look.
    #[test]
    fn the_web_viewer_draws_the_page_of_the_app() {
        font::load();
        let scratch = Scratch::new("parity");
        let session = page_session(&scratch, "");
        let folder = session.parent().unwrap().to_owned();
        let read = |name: &str| fs::read(folder.join(name)).map_err(|error| error.to_string());
        for dark in [false, true] {
            let genie = page_view(&session, dark);
            let mut viewer = Viewer::from_page(PAGE, &read).unwrap();
            same_pages(&genie, &mut viewer, dark);
        }
    }

    /// A fourth track and annotations for the page. One region starts before the page.
    const ANNOTATED: &str = "[track]\nfile = genes.gff3\ncolor = green\n\
        [region]\nlocus = chr1:21-80\nname = Promoter\ncolor = blue\n\
        [region]\nlocus = chr1:101-180\nname = Exon 1\ncolor = orange\nnote = The first exon\n\
        [region]\nlocus = chr1:301-420\nname = Exon 2\n\
        [label]\ntrack = 1\nlocus = chr1:200-300\nshape = bracket\ntop = 2\ntext = Intron\n\
        color = purple\n\
        [label]\ntrack = 2\nlocus = chr1:240-240\nshape = arrow\ntop = 6\ntail = -60, 30\n\
        text = A rare variant\n\
        [label]\ntrack = 4\nlocus = chr1:320-330\nshape = text\ntop = 0\ntext = Last exon\n\
        [note]\ntrack = 2\nlocus = chr1:250-250\nvariant = C>T\ntext = Check the reads\n\
        color = vermillion\n";

    const GENES: &str = "##gff-version 3\n\
        chr1\ttest\tgene\t101\t400\t.\t-\t.\tID=g1;Name=GENE1;biotype=protein_coding\n\
        chr1\ttest\tmRNA\t101\t400\t.\t-\t.\tID=t1;Parent=g1;Name=GENE1-1;level=2\n\
        chr1\ttest\texon\t101\t200\t.\t-\t.\tID=e1;Parent=t1\n\
        chr1\ttest\tCDS\t151\t200\t.\t-\t0\tID=c1;Parent=t1\n\
        chr1\ttest\texon\t301\t400\t.\t-\t.\tID=e2;Parent=t1\n\
        chr1\ttest\tCDS\t301\t350\t.\t-\t1\tID=c1;Parent=t1\n";

    /// The file for the web viewer gives the page of the app. The session has annotations and the
    /// features of a GFF3 file.
    #[test]
    fn written_pages_draw_the_page_of_the_app() {
        font::load();
        let scratch = Scratch::new("written-page");
        let session = page_session(&scratch, ANNOTATED);
        scratch.file("genes.gff3", GENES);
        for dark in [false, true] {
            let genie = page_view(&session, dark);
            let shown = genie.session.as_ref().unwrap();
            let page = shown.page().unwrap();
            assert_eq!(page.note, "");
            let text = page.text(&shown.reference).unwrap();
            for part in [
                "\"start\": 51",
                "\"locus\": \"chr1:101-180\"",
                "\"tail\": [-60, 30]",
                "\"variant\": \"C>T\"",
                "\"columns\": [",
            ] {
                assert!(text.contains(part), "{part} is not in\n{text}");
            }
            let text = text.replacen('{', "{\"width\": 800,", 1);
            let none = |name: &str| Err(format!("{name} is not in the page"));
            let mut viewer = Viewer::from_page(&text, &none).unwrap();
            same_pages(&genie, &mut viewer, dark);
        }
    }

    /// The file for the web viewer has the reads of a BAM file in view, and the web viewer draws
    /// them as the app does. The reads match the reference. One read ends at the first base of
    /// the page, two go out of the page, and one is far from it.
    #[test]
    fn written_pages_draw_the_reads_of_the_app() {
        use genie_core::alignment::REVERSE;
        font::load();
        let scratch = Scratch::new("reads-page");
        let reads = [
            read("edge", 10, 40, 0),
            read("early", 30, 60, 0),
            read("a", 100, 60, 0),
            read("b", 120, 60, REVERSE),
            read("c", 200, 80, 0),
            read("d", 300, 60, REVERSE),
            read("late", 420, 60, 0),
            read("far", 600, 60, 0),
        ];
        scratch.bam("reads.bam", ("chr1", 1_000), &reads);
        let session = page_session(&scratch, "[track]\nfile = reads.bam\n");
        for dark in [false, true] {
            let genie = page_view(&session, dark);
            let shown = genie.session.as_ref().unwrap();
            let page = shown.page().unwrap();
            assert_eq!(page.note, "");
            let text = page.text(&shown.reference).unwrap();
            for part in [
                "\"type\": \"bam\"",
                "\"mode\": \"expanded\"",
                "\"coverage\": \"data:application/octet-stream;base64,",
            ] {
                assert!(text.contains(part), "{part} is not in\n{text}");
            }
            let text = text.replacen('{', "{\"width\": 800,", 1);
            let none = |name: &str| Err(format!("{name} is not in the page"));
            let mut viewer = Viewer::from_page(&text, &none).unwrap();
            same_pages(&genie, &mut viewer, dark);
        }
    }

    /// The file for the web viewer has the reads of a CRAM file as a BAM file. The web viewer
    /// draws them as the app does. No read goes over an edge of the region, because the page has
    /// no bases there to find mismatches. No read near the region is spliced, because the web
    /// viewer has no junction arcs.
    #[test]
    fn written_pages_draw_the_reads_of_cram_files() {
        font::load();
        let scratch = Scratch::new("cram-page");
        let data = |name: &str| {
            Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../genie-formats/tests/data")
                .join(name)
        };
        let session = format!(
            "[session]\nreference = {}\nlocus = chr1:114371-114770\n[track]\nfile = {}\n",
            data("reference.fa.gz").display(),
            data("cram30.cram").display()
        );
        let session = scratch.file("work.genie", session);
        for dark in [false, true] {
            let genie = view_of(&session, dark, (114_370, 114_770));
            let shown = genie.session.as_ref().unwrap();
            let page = shown.page().unwrap();
            assert_eq!(page.note, "");
            let text = page.text(&shown.reference).unwrap();
            assert!(text.contains("\"type\": \"bam\""), "{text}");
            let text = text.replacen('{', "{\"width\": 800,", 1);
            let none = |name: &str| Err(format!("{name} is not in the page"));
            let mut viewer = Viewer::from_page(&text, &none).unwrap();
            same_pages(&genie, &mut viewer, dark);
        }
    }

    /// The file for the web viewer has the values of the signals in view, and the web viewer draws
    /// them as the app does. Two tracks share a scale. A bigWig track is a line in a fixed range,
    /// and a bedMethyl track has the range of its percentages.
    #[test]
    fn written_pages_draw_the_signals_of_the_app() {
        font::load();
        let scratch = Scratch::new("signal-page");
        let data = |name: &str| {
            Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../genie-formats/tests/data")
                .join(name)
        };
        let depth: Vec<String> = (0..200)
            .map(|place| {
                let start = 10_000 + place * 25;
                let value = f64::from((place * 37) % 90 - 20) / 4.0;
                format!("chr1\t{start}\t{}\t{value}\n", start + 20)
            })
            .collect();
        scratch.file("depth.bedGraph", depth.concat());
        scratch.file(
            "high.bedGraph",
            "chr1\t9000\t12000\t30.5\nchr1\t13000\t13001\t44\n",
        );
        let sites: Vec<String> = (0..60)
            .map(|place| {
                let start = 10_010 + place * 61;
                let share = (place * 29) % 101;
                format!(
                    "chr1\t{start}\t{}\tm\t20\t+\t{start}\t{}\t255,0,0\t20\t{share}.00\t{}\t{}\t0\t0\t\
                     0\t0\t0\n",
                    start + 1,
                    start + 1,
                    share / 5,
                    20 - share / 5
                )
            })
            .collect();
        scratch.file("calls.bedMethyl", sites.concat());
        let session = format!(
            "[session]\nreference = {}\nlocus = chr1:10001-14000\n\
             [track]\nfile = depth.bedGraph\nscale = shared\ncolor = green\n\
             [track]\nfile = high.bedGraph\nscale = shared\nheight = 30\n\
             [track]\nfile = {}\nstyle = line\nrange = 0.1 3.5\ncolor = purple\n\
             [track]\nfile = calls.bedMethyl\nrange = 0 100\n\
             [label]\ntrack = 1\nlocus = chr1:11000-11200\nshape = bracket\ntop = 2\ntext = Peak\n",
            data("reference.fa.gz").display(),
            data("signal.bw").display()
        );
        let session = scratch.file("work.genie", session);
        for dark in [false, true] {
            let genie = view_of(&session, dark, (10_000, 14_000));
            let shown = genie.session.as_ref().unwrap();
            let page = shown.page().unwrap();
            assert_eq!(page.note, "");
            let text = page.text(&shown.reference).unwrap();
            for part in [
                "\"type\": \"bigwig\"",
                "\"scale\": \"shared\"",
                "\"style\": \"line\"",
                "\"range\": [0.1, 3.5]",
                "\"range\": [0, 100]",
            ] {
                assert!(text.contains(part), "{part} is not in\n{text}");
            }
            let text = text.replacen('{', "{\"width\": 800,", 1);
            let none = |name: &str| Err(format!("{name} is not in the page"));
            let mut viewer = Viewer::from_page(&text, &none).unwrap();
            same_pages(&genie, &mut viewer, dark);
        }
    }

    /// The names of contigs in a file can come from a table of other names. The cuts of a page
    /// have the names of the reference, so the web viewer finds the reads and the signals.
    #[test]
    fn pages_name_the_contigs_of_their_cuts_as_the_reference_does() {
        let scratch = Scratch::new("alias-page");
        let bases = scratch.file("ref.fa", format!(">chr1\n{}\n", "ACGT".repeat(250)));
        scratch.file("ref.fa.fai", FAI);
        let names = vec![vec!["chr1".to_owned(), "NC_1".to_owned()]];
        let reference = reference::open(bases, None, &mut |_| {}).unwrap();
        let mut genie = Genie::default();
        let _ = genie.update(Message::Opened(Ok(Arc::new(
            reference.with_aliases(&names),
        ))));
        for path in [
            scratch.bam("reads.bam", ("NC_1", 1_000), &[read("a", 100, 60, 0)]),
            scratch.file("depth.bedGraph", "NC_1\t100\t200\t3\n"),
        ] {
            let source = track::open(path).unwrap();
            let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
        }
        let _ = genie.update(Message::Resized(800.0));
        genie.visit(&entry("geneA", "chr1", 50, 450)).unwrap();
        let shown = genie.session.as_ref().unwrap();
        let text = shown.page().unwrap().text(&shown.reference).unwrap();
        let none = |name: &str| Err(format!("{name} is not in the page"));
        let mut viewer = Viewer::from_page(&text, &none).unwrap();
        let drawn = viewer.page(false, svg::width);
        for part in [">0-1<", ">0-3<"] {
            assert!(drawn.contains(part), "{part} is not in\n{drawn}");
        }
    }
}
