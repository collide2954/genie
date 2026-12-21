//! The image command. It draws the page of a web viewer from its options as an SVG or PNG file.
//! A book can then show in print the picture of its web pages.

use std::ffi::OsString;
use std::fs::{self, File};
use std::io::{Read, Seek, SeekFrom};
use std::ops::RangeInclusive;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::thread;

use genie_formats::http::{self, Url};
use genie_formats::json::{self, Json};
use genie_formats::{Error, url};
use genie_web::remote::{self, Answer};
use genie_web::viewer::Viewer;
use iced::Element;

use crate::export::{self, Image};
use crate::font;
use crate::picture::Drawing;
use crate::svg;
use crate::theme;

pub const USAGE: &str = "Usage: genie image OPTIONS IMAGE [--width POINTS] [--theme light|dark]";
const WIDTHS: RangeInclusive<f32> = 200.0..=4096.0;

#[derive(Debug, Clone, PartialEq)]
struct Request {
    /// The JSON file with the options of the viewer.
    options: PathBuf,
    /// The image file, which ends in .svg or .png.
    image: PathBuf,
    width: Option<f32>,
    dark: bool,
}

impl Request {
    fn parse(arguments: &[OsString]) -> Result<Self, String> {
        let wrong = |message: &str| format!("{message}\n{USAGE}");
        let mut files = Vec::new();
        let (mut width, mut dark) = (None, false);
        let mut rest = arguments.iter();
        while let Some(argument) = rest.next() {
            match argument.to_str() {
                Some("--width") => {
                    let value = rest
                        .next()
                        .and_then(|value| value.to_str()?.parse::<f32>().ok())
                        .filter(|value| WIDTHS.contains(value))
                        .ok_or_else(|| wrong("The width must be a number from 200 to 4,096."))?;
                    width = Some(value);
                }
                Some("--theme") => {
                    dark = match rest.next().and_then(|value| value.to_str()) {
                        Some("light") => false,
                        Some("dark") => true,
                        _ => return Err(wrong("The theme must be light or dark.")),
                    };
                }
                Some(option) if option.starts_with("--") => {
                    return Err(wrong(&format!("genie does not know the option {option}.")));
                }
                _ => files.push(PathBuf::from(argument)),
            }
        }
        let [options, image] = <[PathBuf; 2]>::try_from(files)
            .map_err(|_| wrong("Give a JSON file of options and an image file."))?;
        if svg_file(&image).is_none() {
            return Err(wrong("The image file must end in .svg or .png."));
        }
        Ok(Self {
            options,
            image,
            width,
            dark,
        })
    }
}

/// True for a file that ends in .svg and false for one that ends in .png. Nothing for others.
fn svg_file(path: &Path) -> Option<bool> {
    let extension = path.extension()?.to_str()?.to_ascii_lowercase();
    match extension.as_str() {
        "svg" => Some(true),
        "png" => Some(false),
        _ => None,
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
    match run(&request) {
        Ok(lines) => {
            for line in lines {
                println!("{line}");
            }
            ExitCode::SUCCESS
        }
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}

/// Makes the image of a request. It gives the lines that tell what genie made.
fn run(request: &Request) -> Result<Vec<String>, String> {
    let mut viewer = viewer(request)?;
    let path = request.image.clone();
    if svg_file(&path) == Some(true) {
        fs::write(&path, viewer.svg(request.dark, svg::width))
            .map_err(|error| format!("The image could not be saved. {error}"))?;
        return Ok(vec![format!("Saved {}", path.display())]);
    }
    let image = png(&mut viewer, request.dark).ok_or("genie cannot draw the image.")?;
    let path = export::save(path, &image)?;
    let mut lines = vec![format!(
        "Saved {} ({}x{})",
        path.display(),
        image.width,
        image.height
    )];
    if image.cut {
        lines.push(
            "The page is taller than 8,192 points, so the image shows only its top.".to_owned(),
        );
    }
    Ok(lines)
}

/// The viewer of the page of a request, with the data of its files.
fn viewer(request: &Request) -> Result<Viewer, String> {
    let mut options = fs::read_to_string(&request.options)
        .map_err(|error| format!("genie cannot read {}. {error}", request.options.display()))?;
    if let Some(width) = request.width {
        options = with_width(&options, width)?;
    }
    let folder = request.options.parent().unwrap_or(Path::new(""));
    // The page has the data of its files, with the reads of BAM and CRAM files in the reference.
    let page = crate::page::embedded(&options, folder)?;
    let none = |name: &str| Err(format!("genie cannot read {name}."));
    let mut viewer = Viewer::from_page(&page, &none)?;
    viewer.settle(&|requests| answers(requests, folder))?;
    Ok(viewer)
}

/// The answers to the requests of a page for the files of its tracks on servers.
fn answers(requests: &[remote::Request], folder: &Path) -> Vec<Answer> {
    let answer = |request: &remote::Request| {
        let found = if Url::is_url(&request.url) {
            from_server(request)
        } else {
            from_folder(request, folder)
        };
        found.unwrap_or_else(|error| Answer::Fault(error.to_string()))
    };
    thread::scope(|scope| {
        let work = requests
            .iter()
            .map(|request| scope.spawn(|| answer(request)));
        let work: Vec<_> = work.collect();
        let found = work.into_iter().map(thread::ScopedJoinHandle::join);
        found
            .map(|found| found.unwrap_or(Answer::Status(0)))
            .collect()
    })
}

fn from_server(request: &remote::Request) -> Result<Answer, Error> {
    let (start, end) = request.part.unwrap_or((0, request.most));
    let found = http::fetch(&Url::parse(&request.url)?, start, end)?;
    Ok(answer(request, found.bytes, found.size))
}

/// Reads a file with a relative address, which is relative to the folder of the options.
fn from_folder(request: &remote::Request, folder: &Path) -> Result<Answer, Error> {
    let path = url::relative(&request.url)
        .ok_or_else(|| Error::Remote("Its address does not name the server.".to_owned()))?;
    let (start, end) = request.part.unwrap_or((0, request.most));
    let mut file = File::open(folder.join(path))?;
    let size = file.metadata()?.len();
    file.seek(SeekFrom::Start(start))?;
    let mut bytes = Vec::new();
    file.take(end - start).read_to_end(&mut bytes)?;
    Ok(answer(request, bytes, size))
}

/// The answer to a request, from the bytes that it gave and the size of the file.
fn answer(request: &remote::Request, bytes: Vec<u8>, size: u64) -> Answer {
    match request.part {
        Some(_) => Answer::Part(bytes),
        None if size > request.most => Answer::Status(413),
        None => Answer::Whole(bytes),
    }
}

/// The options with a width in place of their own width. So the image shows the bases that a
/// page of that width shows.
fn with_width(options: &str, width: f32) -> Result<String, String> {
    let mut options =
        json::parse(options).map_err(|error| format!("The options are not JSON. {error}"))?;
    let Json::Object(pairs) = &mut options else {
        return Err("The options must be a JSON object.".to_owned());
    };
    pairs.retain(|(key, _)| key != "width");
    pairs.push(("width".to_owned(), Json::Number(f64::from(width))));
    Ok(options.write())
}

/// The page of a viewer as an image at twice its size, as the images of the app are.
pub(crate) fn png(viewer: &mut Viewer, dark: bool) -> Option<Image> {
    let picture = viewer.picture(dark, svg::width);
    let theme = if dark { theme::dark() } else { theme::light() };
    let element: Element<'_, ()> = Drawing::new(&picture).into();
    export::render(element, picture.width, &theme)
}

#[cfg(test)]
mod tests {
    use std::ffi::OsString;
    use std::fs;
    use std::path::PathBuf;

    use super::{Request, png, run, viewer};
    use crate::font;
    use crate::scratch::Scratch;
    use crate::server::serve;
    use crate::svg;
    use genie_web::viewer::Viewer;

    const OPTIONS: &str = r#"{
        "reference": {"name": "chr17", "start": 1001, "path": "piece.fa"},
        "width": 400,
        "title": "BRCA1",
        "tracks": [{"name": "genes.bed", "path": "genes.bed"}]
    }"#;

    fn words(text: &str) -> Vec<OsString> {
        text.split_whitespace().map(OsString::from).collect()
    }

    #[test]
    fn requests_need_options_and_an_image_file() {
        let request = Request::parse(&words("page.json out.png --width 640 --theme dark")).unwrap();
        assert_eq!(
            request,
            Request {
                options: PathBuf::from("page.json"),
                image: PathBuf::from("out.png"),
                width: Some(640.0),
                dark: true,
            }
        );
        let faults = [
            (
                "page.json",
                "Give a JSON file of options and an image file.",
            ),
            (
                "page.json out.jpg",
                "The image file must end in .svg or .png.",
            ),
            (
                "page.json out.svg --width 10",
                "The width must be a number from 200 to 4,096.",
            ),
            (
                "page.json out.svg --theme blue",
                "The theme must be light or dark.",
            ),
            (
                "page.json out.svg --scale 2",
                "genie does not know the option --scale.",
            ),
        ];
        for (arguments, fault) in faults {
            let error = Request::parse(&words(arguments)).unwrap_err();
            assert!(error.starts_with(fault), "{arguments}: {error}");
            assert!(error.ends_with(super::USAGE), "{error}");
        }
    }

    #[test]
    fn images_show_the_page_of_the_options() {
        let scratch = Scratch::new("image");
        scratch.file("piece.fa", format!(">chr17\n{}\n", "ACGT".repeat(50)));
        scratch.file("genes.bed", "chr17\t1010\t1150\tBRCA1-201\t0\t-\n");
        let options = scratch.file("page.json", OPTIONS);
        let svg = options.with_file_name("page.svg");
        let request = |image: &PathBuf, dark| Request {
            options: options.clone(),
            image: image.clone(),
            width: None,
            dark,
        };
        let lines = run(&request(&svg, false)).unwrap();
        assert_eq!(lines, [format!("Saved {}", svg.display())]);
        let text = fs::read_to_string(&svg).unwrap();
        assert!(text.contains(">BRCA1-201<"), "{text}");
        assert!(text.contains("@font-face{font-family:\"Inter\""));
        let png = options.with_file_name("page.png");
        let lines = run(&request(&png, true)).unwrap();
        assert!(
            lines[0].starts_with(&format!("Saved {} (800x", png.display())),
            "{lines:?}"
        );
        assert!(fs::read(&png).unwrap().starts_with(b"\x89PNG"));
        let missing = Request {
            options: scratch.file(
                "missing.json",
                r#"{"reference": {"name": "chr1", "path": "none.fa"}}"#,
            ),
            ..request(&svg, false)
        };
        let error = run(&missing).unwrap_err();
        assert!(error.starts_with("genie cannot read none.fa."), "{error}");
    }

    /// A track can name its file on a server, or with an address that is relative to the
    /// options. The image is then the image of the same file in the page.
    #[test]
    fn images_show_the_files_of_servers() {
        let scratch = Scratch::new("image-server");
        let folder = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../genie-formats/tests/data");
        let data = |name: &str| fs::read(folder.join(name)).unwrap();
        let names = [
            "cram.bam",
            "cram.bam.bai",
            "cram30.cram",
            "cram30.cram.crai",
        ];
        let server = serve(
            names
                .iter()
                .map(|name| (format!("/{name}"), data(name)))
                .collect(),
        );
        for name in names {
            scratch.file(name, data(name));
        }
        scratch.file("my signal.bw", data("signal.bw"));
        scratch.file("genome.fa.gz", data("reference.fa.gz"));
        let bases = genie_formats::gzip::inflate(&data("reference.fa.gz")).unwrap();
        let bases = String::from_utf8(bases).unwrap();
        let bases: String = bases
            .lines()
            .skip(1)
            .take_while(|line| !line.starts_with('>'))
            .collect();
        scratch.file("piece.fa", format!(">chr1\n{}\n", &bases[40_000..60_000]));
        let page = |tracks: &str| {
            let options = scratch.file(
                "page.json",
                format!(
                    r#"{{"reference": {{"name": "chr1", "start": 40001, "path": "piece.fa",
                        "genome": "genome.fa.gz"}}, "tracks": [{tracks}]}}"#
                ),
            );
            viewer(&Request {
                options,
                image: PathBuf::from("page.svg"),
                width: None,
                dark: false,
            })
        };
        let shown = |tracks: &str| page(tracks).unwrap().page(false, svg::width);
        for (name, address) in [
            ("cram.bam", server.url("/cram.bam")),
            ("cram30.cram", server.url("/cram30.cram")),
            ("my signal.bw", "my%20signal.bw".to_owned()),
        ] {
            let found = shown(&format!(r#"{{"name": "a", "url": "{address}"}}"#));
            let same = shown(&format!(
                r#"{{"name": "a", "type": "{}", "path": "{name}"}}"#,
                name.rsplit('.').next().unwrap().replace("bw", "bigwig")
            ));
            assert!(found == same, "{name}");
        }
        for (address, words) in [
            (
                server.url("/none.bam"),
                "The file of the track none.bam cannot be read. The server",
            ),
            (
                "none.bw".to_owned(),
                "The file of the track none.bw cannot be read. ",
            ),
            (
                "/none.bw".to_owned(),
                "The file of the track none.bw cannot be read. Its address does not name the server.",
            ),
        ] {
            let error = page(&format!(r#"{{"url": "{address}"}}"#)).err().unwrap();
            assert!(error.starts_with(words), "{error}");
        }
    }

    #[test]
    fn images_of_a_width_show_the_locus_of_the_options() {
        let scratch = Scratch::new("image-width");
        scratch.file("piece.fa", format!(">chr17\n{}\n", "ACGT".repeat(50)));
        let options = scratch.file(
            "page.json",
            r#"{"reference": {"name": "chr17", "start": 1001, "path": "piece.fa"},
                "width": 400, "locus": "chr17:1,051-1,150"}"#,
        );
        let request = Request {
            options,
            image: PathBuf::from("page.svg"),
            width: Some(800.0),
            dark: false,
        };
        let mut viewer = viewer(&request).unwrap();
        assert_eq!(viewer.locus(), "chr17:1,051-1,150");
        let page = viewer.page(false, svg::width);
        let root = &page[..page.find('>').unwrap()];
        assert!(root.contains(r#" width="800""#), "{root}");
    }

    #[test]
    fn png_images_show_the_tracks_in_the_colors_of_the_app() {
        font::load();
        let read = |name: &str| match name {
            "piece.fa" => Ok("ACGT".repeat(50).into_bytes()),
            "genes.bed" => Ok(b"chr17\t1010\t1150\tBRCA1-201\t0\t-\n".to_vec()),
            _ => Err(format!("no {name}")),
        };
        let mut viewer = Viewer::from_page(OPTIONS, &read).unwrap();
        let image = png(&mut viewer, false).unwrap();
        assert_eq!(image.width, 800);
        let pixel = |x: u32, y: u32| {
            let at = 4 * (y * image.width + x) as usize;
            [image.rgba[at], image.rgba[at + 1], image.rgba[at + 2]]
        };
        assert_eq!(pixel(2, 2), [0xF8, 0xF8, 0xF8]);
        let blue = (0..image.height).any(|y| pixel(300, y) == [0x00, 0x72, 0xB2]);
        assert!(blue, "the gene has no blue pixel in the column");
    }
}
