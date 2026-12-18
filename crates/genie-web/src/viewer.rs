//! A viewer of a web page. It has a piece of a reference, a view of it and its tracks. Its page
//! is the figure page of the app.

use genie_core::variant::Variant;
use genie_core::{Feature, Locus, Region, Span, Viewport};
use genie_formats::json::{self, Json};
use genie_formats::vcf::Header;
use genie_render::features::{self, Mode};
use genie_render::figure::{BASE_HEIGHT, Body, Caption, Lane, Page, Ruler};
use genie_render::palette;
use genie_render::samples::Rows;
use genie_render::scene::Hue;
use genie_render::svg::Measure;
use genie_render::{rows, sequence, variants};

use crate::data;

/// The space above and under the data of a lane, as in the compact layout of the app.
const PADDING: f32 = 2.0;

/// The piece of a contig that a viewer shows.
pub struct Reference {
    pub name: String,
    /// The position of the first base, from 0.
    pub start: u64,
    pub bases: Vec<u8>,
}

impl Reference {
    fn part(&self) -> Region {
        Region::between(self.start, self.start + self.bases.len() as u64)
    }
}

pub enum Data {
    Features(Vec<Feature>),
    Variants {
        header: Header,
        variants: Vec<Variant>,
    },
}

pub struct Track {
    pub name: String,
    pub data: Data,
    pub hue: Hue,
}

pub struct Viewer {
    reference: Reference,
    viewport: Viewport,
    tracks: Vec<Track>,
    title: Option<String>,
    /// The name of the reference in the caption, such as `GRCh38`.
    label: Option<String>,
    /// False when the page has no caption.
    caption: bool,
}

impl Viewer {
    /// A viewer from the options of a page, in JSON. The reference has a name, the position of its
    /// first base from 1, as in a locus, and its sequence.
    pub fn open(options: &str) -> Result<Self, String> {
        Self::open_with(options, None)
    }

    /// A viewer from the options of a page and the bytes of the sequence of the reference. The
    /// bytes are plain or gzip, and they hold letters or one FASTA record. They take the place of
    /// a sequence in the options.
    pub fn open_with(options: &str, sequence: Option<&[u8]>) -> Result<Self, String> {
        let options =
            json::parse(options).map_err(|error| format!("The options are not JSON. {error}"))?;
        let reference = options
            .get("reference")
            .ok_or("The options have no reference.")?;
        let name = reference
            .get("name")
            .and_then(Json::text)
            .ok_or("The reference has no name.")?;
        let first = match reference.get("start") {
            None => 1,
            Some(Json::Number(start)) if *start >= 1.0 && start.fract() == 0.0 => *start as u64,
            Some(_) => {
                return Err("The start of the reference is not a position from 1.".to_owned());
            }
        };
        let text = match sequence {
            Some(bytes) => data::text(bytes)?,
            None => reference
                .get("sequence")
                .and_then(Json::text)
                .ok_or("The reference has no sequence.")?,
        };
        let bases = bases(&text)?;
        if bases.is_empty() {
            return Err("The sequence of the reference is empty.".to_owned());
        }
        let width = match options.get("width") {
            Some(Json::Number(width)) => *width,
            _ => 800.0,
        };
        let reference = Reference {
            name,
            start: first - 1,
            bases,
        };
        let viewport = Viewport::part(reference.part(), width);
        let mut viewer = Self {
            reference,
            viewport,
            tracks: Vec::new(),
            title: options.get("title").and_then(Json::text),
            label: options.get("label").and_then(Json::text),
            caption: !matches!(options.get("caption"), Some(Json::Bool(false))),
        };
        if let Some(locus) = options.get("locus").and_then(Json::text) {
            viewer.goto(&locus)?;
        }
        Ok(viewer)
    }

    /// Adds a track from its options in JSON and the bytes of its file, plain or gzip.
    pub fn add(&mut self, options: &str, bytes: &[u8]) -> Result<(), String> {
        let options = json::parse(options)
            .map_err(|error| format!("The options of the track are not JSON. {error}"))?;
        let name = options.get("name").and_then(Json::text).unwrap_or_default();
        let kind = options
            .get("type")
            .and_then(Json::text)
            .unwrap_or_else(|| kind_of(&name));
        if kind.is_empty() {
            return Err("The track needs a type, bed or vcf.".to_owned());
        }
        let text = data::text(bytes)?;
        let contig = &self.reference.name;
        let data = match kind.to_ascii_lowercase().as_str() {
            "bed" => Data::Features(data::bed_features(&text, contig)?),
            "vcf" => {
                let (header, variants) = data::vcf_variants(&text, contig)?;
                Data::Variants { header, variants }
            }
            _ => {
                return Err(format!(
                    "genie cannot show tracks of type \"{kind}\". It shows bed and vcf."
                ));
            }
        };
        let hue = match options.get("color").and_then(Json::text) {
            None => Hue::Blue,
            Some(color) => hue(&color).ok_or_else(|| format!("\"{color}\" is not a color. The colors are blue, green, orange, vermillion and purple."))?,
        };
        self.tracks.push(Track { name, data, hue });
        Ok(())
    }

    /// Shows a locus of the contig of the reference.
    pub fn goto(&mut self, locus: &str) -> Result<(), String> {
        let locus: Locus = locus.parse().map_err(|error| format!("{error}"))?;
        if !data::same_contig(&locus.name, &self.reference.name) {
            return Err(format!("The reference has only {}.", self.reference.name));
        }
        self.viewport = self.viewport.jump(locus.span);
        Ok(())
    }

    /// Moves the view by a number of pixels. A positive number moves the data to the right.
    pub fn pan(&mut self, pixels: f64) {
        self.viewport = self.viewport.pan(pixels);
    }

    /// Zooms in by a factor, or out by a factor under 1, around a point of the view.
    pub fn zoom(&mut self, factor: f64, at: f64) {
        self.viewport = self.viewport.zoom(factor, at);
    }

    pub fn resize(&mut self, width: f64) {
        self.viewport = self.viewport.resize(width);
    }

    /// The locus of the view, such as chr17:43,044,295-43,125,483.
    pub fn locus(&self) -> String {
        Locus {
            name: self.reference.name.clone(),
            span: Span::Region(self.viewport.visible()),
        }
        .to_string()
    }

    /// The page of the viewer as SVG, in the light or the dark look.
    pub fn page(&self, dark: bool, measure: Measure) -> String {
        let look = palette::look(dark);
        let width = self.viewport.width() as f32;
        let mut page = Page::new(width, &[width], look, measure);
        let locus = self.locus();
        let mut y = 0.0;
        if self.caption {
            y = page.caption(&Caption {
                title: self.title.as_deref(),
                reference: self.label.as_deref(),
                locus: Some(&locus),
                scale: Some(self.viewport),
            });
        }
        y = page.rulers(y, &[Ruler::Ticks(self.viewport)]);
        let piece = [(self.reference.start, &self.reference.bases[..])];
        let bases = sequence::scene(self.viewport, piece, BASE_HEIGHT, false);
        y = page.sequence(y, PADDING, &[(bases, Vec::new())], 0);
        let muted = look.0.muted;
        for track in &self.tracks {
            let (height, body, hidden) = self.lane(track);
            let lane = Lane {
                names: vec![(track.name.as_str(), muted)],
                height,
                bodies: vec![body],
                hidden,
            };
            y = page.lane(y, PADDING, &lane);
        }
        page.finish(y)
    }

    /// The height of the lane of a track, what it shows and the number of rows that do not show.
    fn lane(&self, track: &Track) -> (f32, Body, usize) {
        let viewport = self.viewport;
        match &track.data {
            Data::Features(found) => {
                let (rows, count) = packed(found, viewport.visible());
                let mode = Mode::fit(count).shown(count);
                let shown = count.clamp(1, features::MOST_ROWS);
                let note = if count > shown {
                    features::NOTE_HEIGHT
                } else {
                    0.0
                };
                let height = shown as f32 * mode.row_height() + note;
                let mut primitives =
                    features::scene(viewport, found, &rows, mode, track.hue, false);
                primitives.extend(features::more_rows(count, mode));
                (height, Body::Scene(primitives), count.saturating_sub(shown))
            }
            Data::Variants {
                variants: found, ..
            } => {
                let primitives = variants::scene(viewport, found, Mode::Expanded, &Rows::default());
                (variants::SITE_HEIGHT, Body::Scene(primitives), 0)
            }
        }
    }
}

/// The rows of the features in view, packed for the view, and the number of rows.
fn packed(features: &[Feature], visible: Region) -> (Vec<usize>, usize) {
    let shown: Vec<usize> = (0..features.len())
        .filter(|&index| {
            let span = features[index].span();
            span.start() <= visible.end() && span.end() >= visible.start()
        })
        .collect();
    let packed = rows::pack(&shown, |&index| features[index].span(), 0);
    let mut rows = vec![0; features.len()];
    for (&index, &row) in shown.iter().zip(&packed) {
        rows[index] = row;
    }
    let count = packed.iter().max().map_or(0, |row| row + 1);
    (rows, count)
}

/// The bases of a sequence in text, as letters or as one FASTA record. Line ends and spaces do not
/// count.
fn bases(text: &str) -> Result<Vec<u8>, String> {
    let letters = match text.trim_start().strip_prefix('>') {
        Some(record) => record.split_once('\n').map_or("", |(_, lines)| lines),
        None => text,
    };
    if letters.lines().any(|line| line.starts_with('>')) {
        return Err("The sequence has more than one FASTA record.".to_owned());
    }
    let mut bases = Vec::with_capacity(letters.len());
    for letter in letters.chars().filter(|letter| !letter.is_whitespace()) {
        if !letter.is_ascii_alphabetic() {
            return Err(format!(
                "The sequence has a character that is not a base: {letter}"
            ));
        }
        bases.push(letter as u8);
    }
    Ok(bases)
}

/// The type of a track from the name of its file, such as genes.bed.gz.
fn kind_of(name: &str) -> String {
    let name = name.to_ascii_lowercase();
    let name = name.strip_suffix(".gz").unwrap_or(&name);
    name.rsplit_once('.')
        .map_or_else(String::new, |(_, extension)| extension.to_owned())
}

fn hue(name: &str) -> Option<Hue> {
    Some(match name.to_ascii_lowercase().as_str() {
        "blue" => Hue::Blue,
        "green" => Hue::Green,
        "orange" => Hue::Orange,
        "vermillion" => Hue::Vermillion,
        "purple" => Hue::Purple,
        _ => return None,
    })
}

#[cfg(test)]
mod tests {
    use genie_core::Region;
    use genie_render::svg::Face;

    use super::Viewer;

    fn estimate(content: &str, size: f32, _: Face) -> f32 {
        content.chars().count() as f32 * size * 0.6
    }

    fn viewer() -> Viewer {
        let sequence = "ACGT".repeat(50);
        let options = format!(
            r#"{{"reference": {{"name": "chr17", "start": 1001, "sequence": "{sequence}"}},
            "width": 400, "title": "BRCA1", "label": "GRCh38"}}"#
        );
        Viewer::open(&options).unwrap()
    }

    #[test]
    fn a_reference_with_a_start_keeps_the_positions_of_its_contig() {
        let mut viewer = viewer();
        assert_eq!(viewer.locus(), "chr17:1,001-1,200");
        viewer.goto("chr17:1,051-1,100").unwrap();
        assert_eq!(viewer.locus(), "chr17:1,051-1,100");
        viewer.goto("17:1-5,000").unwrap();
        assert_eq!(viewer.locus(), "chr17:1,001-1,200");
        assert!(viewer.goto("chr1:1-10").is_err());
        assert!(viewer.goto("chr17:abc").is_err());
    }

    #[test]
    fn pans_and_zooms_stay_in_the_reference() {
        let mut viewer = viewer();
        viewer.zoom(2.0, 0.0);
        assert_eq!(viewer.locus(), "chr17:1,001-1,100");
        viewer.pan(-1e6);
        assert_eq!(viewer.locus(), "chr17:1,101-1,200");
        viewer.zoom(0.001, 200.0);
        assert_eq!(viewer.locus(), "chr17:1,001-1,200");
    }

    #[test]
    fn options_must_give_a_reference() {
        for (options, error) in [
            ("[", "The options are not JSON."),
            ("{}", "The options have no reference."),
            (
                r#"{"reference": {"sequence": "ACGT"}}"#,
                "The reference has no name.",
            ),
            (
                r#"{"reference": {"name": "chr1"}}"#,
                "The reference has no sequence.",
            ),
            (
                r#"{"reference": {"name": "chr1", "start": 0, "sequence": "A"}}"#,
                "The start of the reference is not a position from 1.",
            ),
        ] {
            let found = Viewer::open(options).err().unwrap_or_default();
            assert!(found.starts_with(error), "{found}");
        }
    }

    #[test]
    fn the_sequence_can_come_as_bytes_in_letters_or_fasta() {
        let options = r#"{"reference": {"name": "chr2", "start": 11}, "width": 400}"#;
        let fasta = b">chr2 a piece\r\nACGTACGTAC\r\nGTACGTACGT\r\n";
        let viewer = Viewer::open_with(options, Some(fasta)).unwrap();
        assert_eq!(viewer.reference.bases, b"ACGTACGTACGTACGTACGT");
        assert_eq!(viewer.locus(), "chr2:11-30");
        let viewer = Viewer::open_with(options, Some(b"acgtn\nACGTN")).unwrap();
        assert_eq!(viewer.reference.bases, b"acgtnACGTN");
        let options = r#"{"reference": {"name": "chr2", "sequence": "AC GT\nAC"}}"#;
        assert_eq!(Viewer::open(options).unwrap().reference.bases, b"ACGTAC");
        for (bytes, error) in [
            (
                &b">a\nAC\n>b\nGT\n"[..],
                "The sequence has more than one FASTA record.",
            ),
            (
                b"ACGT1",
                "The sequence has a character that is not a base: 1",
            ),
            (b">a\n\n", "The sequence of the reference is empty."),
            (&[0x1F, 0x8B, 0], "The gzip data cannot be read."),
        ] {
            let found = Viewer::open_with(options, Some(bytes))
                .err()
                .unwrap_or_default();
            assert!(found.starts_with(error), "{found}");
        }
    }

    #[test]
    fn the_page_has_the_caption_the_ruler_the_sequence_and_the_tracks() {
        let mut viewer = viewer();
        let bed = "chr17\t1002\t1012\tBRCA1-201\t0\t-\n";
        viewer
            .add(r#"{"name": "genes.bed"}"#, bed.as_bytes())
            .unwrap();
        let vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr17\t1005\trs1\tA\tG\t.\tPASS\t.\n";
        viewer
            .add(
                r#"{"name": "calls.vcf", "color": "vermillion"}"#,
                vcf.as_bytes(),
            )
            .unwrap();
        let svg = viewer.page(false, estimate);
        for text in [
            ">BRCA1</tspan>",
            ">GRCh38</tspan>",
            ">chr17:1,001-1,200</tspan>",
            ">Sequence</text>",
            ">genes.bed</text>",
            ">calls.vcf</text>",
            ">BRCA1-201</text>",
            "fill=\"#f8f8f8\"",
        ] {
            assert!(svg.contains(text), "{text}\n{svg}");
        }
        assert!(viewer.page(true, estimate).contains("fill=\"#181818\""));
    }

    #[test]
    fn tracks_need_a_known_type_and_color() {
        let mut viewer = viewer();
        let error = viewer.add("{}", b"").err().unwrap_or_default();
        assert_eq!(error, "The track needs a type, bed or vcf.");
        let error = viewer
            .add(r#"{"name": "a.bam"}"#, b"x")
            .err()
            .unwrap_or_default();
        assert!(error.contains("bed"), "{error}");
        let error = viewer
            .add(r#"{"name": "a.bed", "type": "bam"}"#, b"")
            .err()
            .unwrap_or_default();
        assert!(
            error.starts_with("genie cannot show tracks of type \"bam\""),
            "{error}"
        );
        let error = viewer
            .add(r#"{"name": "a.bed", "color": "red"}"#, b"")
            .err()
            .unwrap_or_default();
        assert!(error.starts_with("\"red\" is not a color."), "{error}");
        assert!(
            viewer
                .add(r#"{"name": "a.vcf.gz"}"#, &[0x1F, 0x8B, 0])
                .is_err()
        );
        assert!(viewer.add(r#"{"name": "a.bed"}"#, b"").is_ok());
        let part = Region::new(1_000, 1_200).unwrap();
        assert_eq!(viewer.viewport.visible(), part);
    }
}
