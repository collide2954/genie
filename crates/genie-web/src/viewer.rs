//! A viewer of a web page. It has a piece of a reference, a view of it and its tracks. Its page
//! is the figure page of the app.

pub mod server;

use std::collections::{BTreeMap, HashMap};
use std::sync::Arc;

use genie_core::contact::ContactMap;
use genie_core::interaction::Interaction;
use genie_core::samples::{Arrangement, Choice, Table};
use genie_core::signal::Summary;
use genie_core::trio::{self, Trio};
use genie_core::variant::Variant;
use genie_core::{Counting, Feature, Locus, Marks, Region, Span, Viewport, same_contig};
use genie_formats::features::Kind as FeatureKind;
use genie_formats::fields::{Field, Rule};
use genie_formats::json::{self, Json};
use genie_formats::vcf::{self, Header};
use genie_formats::{bed, bedpe, counts, fields, genepred, gff, url};
use genie_render::card::{
    annotations, contact_words, feature_words, genotype, group_lines, link_words, row_call,
    signal_facts, trio_lines, variant_words,
};
use genie_render::features::{self, Mode};
use genie_render::figure::{
    BASE_HEIGHT, Body, Caption, EMPTY_HEIGHT, Labels, Lane, MIN_HEIGHT, Page, Ruler, Shape,
};
use genie_render::guides::Guides;
use genie_render::menu::{self as shared, Act, Item};
use genie_render::palette;
use genie_render::samples::Rows;
use genie_render::scene::{Hue, LABEL_SIZE, Primitive};
use genie_render::signal::{self, Column, Scale};
use genie_render::svg::{Measure, Picture};
use genie_render::{
    alignments, bands, contacts, guides, labels, links, rows, sequence, skeleton, variants,
};

use crate::card::Card;
use crate::menu::Menu;
use crate::pile::{Builder, Hit, KEPT, Pile, Shown};
use crate::plot::Plot;
use crate::remote::{self, Remote, What};
use crate::{data, fonts, marks};

/// The types of track files that the viewer shows. A test of the app checks that each type has a
/// format of track there.
pub const TYPES: [&str; 9] = [
    "bed", "gff3", "gtf", "vcf", "bam", "bigwig", "bedgraph", "hic", "bedpe",
];
/// The height of a lane of features of a file on a server, which has three rows.
const FEATURES: f32 = 3.0 * skeleton::ROW;
/// The height of a lane of reads of a file on a server, with the coverage.
const READS: f32 = alignments::COVERAGE_HEIGHT + alignments::LEFT_HEIGHT + 101.0;
/// The space above and under the data of a lane, as in the compact layout of the app.
/// The most pixels under the top of a lane where the card of an item goes.
const ITEM_DROP: f32 = 40.0;
const PADDING: f32 = 2.0;
/// The number of the colors of sample values, which color the most common values of a key.
const VALUE_COLORS: usize = 8;
/// The keys of the options of a VCF track that name the fields of the sample table that group,
/// sort and color its samples. They are the keys of sessions, in the case of JavaScript.
const CHOICES: [&str; 3] = ["groupSamples", "sortSamples", "colorSamples"];

/// The INFO key that colors the sites of a track, and the hues that its options name for values.
type Coloring = (String, Option<Vec<(String, u8)>>);

/// The piece of a contig that a viewer shows.
pub struct Reference {
    pub name: String,
    /// The position of the first base, from 0.
    pub start: u64,
    pub length: u64,
    /// The bases of the piece, or none for a wide piece whose page has only its length.
    pub bases: Vec<u8>,
}

impl Reference {
    /// The bases of the contig that the piece holds.
    pub fn part(&self) -> Region {
        Region::between(self.start, self.start + self.length)
    }

    /// The bases of the part of a region that the piece holds.
    pub fn within(&self, region: Region) -> &[u8] {
        let place = |position: u64| {
            let index = position.saturating_sub(self.start);
            usize::try_from(index).map_or(self.bases.len(), |index| index.min(self.bases.len()))
        };
        &self.bases[place(region.start())..place(region.end())]
    }
}

#[derive(Clone)]
pub enum Data {
    Features(Vec<Feature>),
    Variants {
        header: Header,
        variants: Vec<Variant>,
    },
    Reads(Arc<Pile>),
    /// The values of a signal, in the order of their places.
    Signal(Arc<Vec<Summary>>),
    /// The contacts of a Hi-C map, and the normalization of their values.
    Contacts(Arc<(ContactMap, String)>),
    /// The links between two regions, and the names of the columns after column 10.
    Links(Vec<Interaction>, Vec<String>),
}

/// A feature, a variant, a read or a link in view, for the keys of the viewer.
#[derive(Debug, Clone, PartialEq)]
pub struct Stop {
    pub card: Card,
    /// The point of the page where the card goes, in pixels.
    pub at: (f32, f32),
    /// The number of items of the track in view.
    pub count: usize,
}

pub struct Track {
    pub name: String,
    /// The type of the file of the track, in lower case.
    kind: String,
    /// The file of the track on a web server, when the page reads it from there.
    remote: Option<Remote>,
    /// What the lane says in place of data, such as a fault of a server.
    words: Option<String>,
    /// True until the first data of a file on a server is here.
    waits: bool,
    /// True after a click on the words for the rows that the lane does not show. The lane then
    /// fits its data.
    full: bool,
    /// All the data of the file of the track.
    pub all: Data,
    /// The data that the filter of the track keeps.
    pub data: Data,
    pub hue: Hue,
    /// The INFO keys that the cards of a VCF track show. With none, its cards show all fields.
    pub fields: Option<Vec<String>>,
    /// The names of the columns after the twelfth of a BED track.
    pub columns: Vec<String>,
    /// The place of the color of the value of each variant, when an INFO key colors the sites.
    pub values: Option<Vec<Option<u8>>>,
    /// The mode of the rows of the track. Without one, the track takes the mode that fits its
    /// rows, as in the app.
    pub mode: Option<Mode>,
    /// The height of the lane of the track. Without one, the lane fits its data.
    pub height: Option<f32>,
    /// True when features show the colors of their file, as in the app.
    pub colors: bool,
    /// The rules of the filter of the track.
    pub rules: Vec<Rule>,
    /// The label of the field whose values name the features, as in the app.
    pub label: Option<String>,
    /// The INFO key that colors the sites, and the hues of some of its values.
    coloring: Option<Coloring>,
    /// The fields of the sample table that group, sort and color the rows of the samples.
    pub choice: Choice,
    /// The order, the groups and the colors of the samples of a VCF track.
    pub arrangement: Arrangement,
    /// The rows of the calls of the samples of a VCF track.
    pub rows: Rows,
    /// The trios of the samples of a VCF track that the contig of the reference checks. They come
    /// from the parents in the sample table.
    pub trios: Vec<Trio>,
    /// How the track shows the values of a signal.
    pub plot: Plot,
    /// What the track shows of its reads.
    pub reads: Shown,
}

impl Track {
    /// The height that the lane of a file on a server keeps, so that the lanes under it stay in
    /// their places when its data comes. It is the height of such a lane in the app. The rows of a
    /// VCF file come with its header, so its lane keeps a height only until then.
    fn kept_height(&self) -> Option<f32> {
        let remote = self.remote.as_ref().filter(|_| !self.full)?;
        if self.words.is_some() && remote.fault().is_none() {
            return None;
        }
        let is_collapsed = self.mode == Some(Mode::Collapsed);
        match &self.data {
            Data::Features(_) if is_collapsed => Some(skeleton::ROW),
            Data::Features(_) => Some(FEATURES),
            Data::Reads(_) if is_collapsed => None,
            Data::Reads(_) => Some(READS),
            Data::Signal(_) => Some(signal::HEIGHT),
            Data::Contacts(_) => Some(contacts::HEIGHT),
            Data::Links(..) => Some(links::HEIGHT),
            Data::Variants { .. } => {
                (self.waits && self.words.is_none()).then_some(variants::SITE_HEIGHT)
            }
        }
    }

    /// The fields of a feature of the track. GFF3 and GTF features have their attributes, and BED
    /// features the columns after the twelfth, as in the app.
    fn feature_fields(&self, feature: &Feature) -> Vec<Field> {
        if matches!(self.kind.as_str(), "gff3" | "gtf") {
            gff::fields(feature.extra())
        } else if self.columns.is_empty() && feature.id().is_some() {
            genepred::fields(feature)
        } else {
            bed::named_fields(feature.extra(), &self.columns)
        }
    }

    /// Makes the data of the track again from all the data of its file, for its filter and its
    /// colors by a field.
    fn derive(&mut self) {
        self.data = match &self.all {
            Data::Features(found) => Data::Features(
                found
                    .iter()
                    .filter_map(|feature| {
                        let found = self.feature_fields(feature);
                        fields::kept(feature, &found, &self.rules, self.label.as_deref())
                    })
                    .collect(),
            ),
            Data::Variants { header, variants } => {
                let rules = vcf::labeled_rules(&self.rules, &header.infos);
                let kept = variants
                    .iter()
                    .filter(|variant| {
                        let found = vcf::variant_fields(variant, &header.infos, &self.trios);
                        fields::passes(&rules, &found)
                    })
                    .cloned()
                    .collect();
                Data::Variants {
                    header: header.clone(),
                    variants: kept,
                }
            }
            Data::Reads(pile) => Data::Reads(Arc::clone(pile)),
            Data::Signal(values) => Data::Signal(Arc::clone(values)),
            Data::Contacts(found) => Data::Contacts(Arc::clone(found)),
            Data::Links(found, columns) => {
                let passes = |link: &&Interaction| {
                    fields::passes(&self.rules, &bedpe::link_fields(link, columns))
                };
                let kept = found.iter().filter(passes).cloned().collect();
                Data::Links(kept, columns.clone())
            }
        };
        self.values = match (&self.coloring, &self.data) {
            (Some((key, table)), Data::Variants { variants, .. }) => {
                Some(values_of(variants, key, table.as_deref()))
            }
            _ => None,
        };
    }

    /// Arranges the samples of a VCF track as in the app. The fields of its choice in a sample
    /// table give the samples their order, groups and colors. Without a table, the samples keep
    /// the order of the file.
    fn arrange(&mut self, table: Option<&Table>, contig: &str) {
        let Data::Variants { header, .. } = &self.all else {
            return;
        };
        let names = &header.samples;
        self.arrangement = match table {
            Some(table) if !self.choice.is_empty() => {
                genie_core::samples::arrange(names, table, &self.choice)
            }
            _ => Arrangement::plain(names.len()),
        };
        self.rows = Rows::new(&self.arrangement, variants::group(names.len()));
        self.trios = match table {
            Some(table) => trio::on(contig, &trio::trios(names, table)),
            None => Vec::new(),
        };
    }

    /// The mode of the features of the track for their rows in view.
    fn feature_mode(&self, rows: usize) -> Mode {
        self.mode.unwrap_or_else(|| Mode::fit(rows)).shown(rows)
    }

    /// The mode of the rows of the calls of a VCF track, for its number of samples.
    fn variant_mode(&self, samples: usize) -> Mode {
        self.mode.unwrap_or_else(|| variants::fit(samples))
    }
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
    /// The top of the data of each track and its height, in pixels from the top of the page, as
    /// the page was last drawn.
    lanes: Vec<(f32, f32)>,
    /// The box of the label of each track, as the page was last drawn.
    names: Vec<(f32, f32, f32, f32)>,
    /// The sample table, with facts about the samples of VCF tracks.
    table: Option<Table>,
    /// The annotations of the page. The track of a label or of a note is its place in `tracks`.
    marks: Marks,
    /// The box of the words for the rows that each lane does not show, as left, top, width and
    /// height. It is nothing for a lane that shows all its rows.
    more: Vec<Option<(f32, f32, f32, f32)>>,
    /// The top and the height of the bands of the ranges, as the page was last drawn.
    bands: Option<(f32, f32)>,
    /// The requests to servers that have no answer yet, by their numbers. Each has the place of
    /// its track and what it asks for.
    asked: BTreeMap<u32, (usize, What)>,
    /// The number of the last request.
    numbers: u32,
    /// True when an answer gave a track new data since the last `load`.
    changed: bool,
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
        Self::opened(&options, sequence)
    }

    /// A viewer from the options of a page with the data of its reference and tracks in them, as
    /// genie-cli reads them from a file. A sequence or the data of a track is text or a data URL.
    /// A path names a file, and `read` gives its bytes.
    pub fn from_page(
        options: &str,
        read: &dyn Fn(&str) -> Result<Vec<u8>, String>,
    ) -> Result<Self, String> {
        let options =
            json::parse(options).map_err(|error| format!("The options are not JSON. {error}"))?;
        let reference = options
            .get("reference")
            .ok_or("The options have no reference.")?;
        let sequence = match (reference.get("path"), reference.get("sequence")) {
            (Some(Json::Text(path)), _) => Some(read(path)?),
            (Some(_), _) => return Err("The path of the reference must be text.".to_owned()),
            (None, Some(Json::Text(sequence))) => Some(data::bytes_of(sequence, "the reference")?),
            (None, _) => None,
        };
        let mut viewer = Self::opened(&options, sequence.as_deref())?;
        if let Some(samples) = options.get("samples") {
            let what = "the sample table";
            let bytes = match (samples.get("path"), samples.get("data")) {
                (Some(Json::Text(path)), _) => read(path)?,
                (Some(_), _) => return Err(format!("The path of {what} must be text.")),
                (None, Some(Json::Text(data))) => data::bytes_of(data, what)?,
                (None, _) => return Err(format!("The data of {what} must be text or a data URL.")),
            };
            viewer.set_samples(samples, &bytes)?;
        }
        let tracks = match options.get("tracks") {
            None => &[][..],
            Some(tracks) => tracks
                .list()
                .ok_or("The tracks of the options must be a list.")?,
        };
        for (index, track) in tracks.iter().enumerate() {
            let what = format!("track {}", index + 1);
            let bytes = match (track.get("path"), track.get("data")) {
                (Some(Json::Text(path)), _) => read(path)?,
                (Some(_), _) => return Err(format!("The path of {what} must be text.")),
                (None, Some(Json::Text(data))) => data::bytes_of(data, &what)?,
                (None, Some(_)) => {
                    return Err(format!("The data of {what} must be text or a data URL."));
                }
                (None, None) => Vec::new(),
            };
            viewer.add_track(track, &bytes)?;
        }
        Ok(viewer)
    }

    fn opened(options: &Json, sequence: Option<&[u8]>) -> Result<Self, String> {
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
            Some(bytes) => Some(data::text(bytes)?),
            None => reference.get("sequence").and_then(Json::text),
        };
        let (bases, length) = match (text, reference.get("length")) {
            (Some(text), _) => {
                let bases = bases(&text)?;
                if bases.is_empty() {
                    return Err("The sequence of the reference is empty.".to_owned());
                }
                let length = bases.len() as u64;
                (bases, length)
            }
            (None, Some(Json::Number(length))) if *length >= 1.0 && length.fract() == 0.0 => {
                (Vec::new(), *length as u64)
            }
            (None, Some(_)) => {
                return Err("The length of the reference is not a number of bases.".to_owned());
            }
            (None, None) => return Err("The reference has no sequence and no length.".to_owned()),
        };
        let width = match options.get("width") {
            Some(Json::Number(width)) => *width,
            _ => 800.0,
        };
        let reference = Reference {
            name,
            start: first - 1,
            length,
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
            lanes: Vec::new(),
            names: Vec::new(),
            more: Vec::new(),
            table: None,
            marks: Marks::default(),
            bands: None,
            asked: BTreeMap::new(),
            numbers: 0,
            changed: false,
        };
        for range in marks::ranges(options, &|locus| viewer.span_of(locus))? {
            viewer.marks.insert(range);
        }
        let views = views_of(options)?;
        for (index, locus) in views.iter().enumerate() {
            viewer
                .place_of(locus)
                .map_err(|error| format!("The locus of view {} is wrong. {error}", index + 1))?;
        }
        // A page with views starts at the first view.
        let start = views.into_iter().next();
        if let Some(locus) = start.or_else(|| options.get("locus").and_then(Json::text)) {
            viewer.goto(&locus)?;
        }
        Ok(viewer)
    }

    /// The piece of the contig that the viewer shows.
    pub fn reference(&self) -> &Reference {
        &self.reference
    }

    /// Sets the sample table of the viewer from its options in JSON and the bytes of its file,
    /// plain or gzip. The name of the file separates a PLINK file from a table with a header, as in
    /// the app.
    pub fn samples(&mut self, options: &str, bytes: &[u8]) -> Result<(), String> {
        let options = json::parse(options)
            .map_err(|error| format!("The options of the sample table are not JSON. {error}"))?;
        self.set_samples(&options, bytes)
    }

    fn set_samples(&mut self, options: &Json, bytes: &[u8]) -> Result<(), String> {
        let name = options.get("name").and_then(Json::text).unwrap_or_default();
        let text = data::text(bytes)?;
        let table = genie_formats::samples::read(text.as_bytes(), &name)
            .map_err(|error| format!("The sample table cannot be read. {error}"))?;
        for track in &mut self.tracks {
            track.arrange(Some(&table), &self.reference.name);
            track.derive();
        }
        self.table = Some(table);
        Ok(())
    }

    /// Adds a track from its options in JSON and the bytes of its file, plain or gzip.
    pub fn add(&mut self, options: &str, bytes: &[u8]) -> Result<(), String> {
        let options = json::parse(options)
            .map_err(|error| format!("The options of the track are not JSON. {error}"))?;
        self.add_track(&options, bytes)
    }

    fn add_track(&mut self, options: &Json, bytes: &[u8]) -> Result<(), String> {
        let address = address_of(options, bytes)?;
        let kind = kind_of(options);
        let plain = matches!(&*kind, "bigwig" | "bedgraph" | "hic" | "bedpe");
        if kind.is_empty() {
            let types = address.map_or(&TYPES[..], |_| &remote::TYPES);
            return Err(format!("The track needs a type, {}.", listed(types, "or")));
        }
        let remote = address.map(|address| remote_of(&kind, address));
        let remote = remote.transpose()?;
        let name = options.get("name").and_then(Json::text);
        let own = || remote.as_ref().map(|remote| remote.name().to_owned());
        let name = name.or_else(own).unwrap_or_default();
        let wrong = "The fields of a track must be a list of INFO keys.";
        let fields = named(options, "fields", wrong)?;
        let wrong = "The columns of a track must be a list of names.";
        let columns = named(options, "columns", wrong)?.unwrap_or_default();
        if !columns.is_empty() && kind != "bed" {
            return Err("Only BED tracks take columns.".to_owned());
        }
        if fields.is_some() && kind != "vcf" {
            return Err("Only VCF tracks take fields.".to_owned());
        }
        let coloring = coloring(options)?;
        let mode = choice(options, "mode", &features::MODES)?;
        if mode.is_some() && plain {
            return Err("Only BED, GFF3, GTF, VCF and BAM tracks take mode.".to_owned());
        }
        let (height, plot) = (height_of(options)?, Plot::of(options, &kind)?);
        let reads = Shown::of(options, &kind)?;
        let colors = match options.get("colors") {
            None => true,
            Some(Json::Bool(colors)) if matches!(&*kind, "bed" | "bedpe") => *colors,
            Some(Json::Bool(_)) => {
                return Err("Only BED and BEDPE tracks take colors.".to_owned());
            }
            Some(_) => return Err("The colors of a track must be true or false.".to_owned()),
        };
        let rules = rules_of(options)?;
        let choice = self.choice_of(options, &kind)?;
        let label = match options.get("label") {
            None => None,
            Some(Json::Text(label)) if matches!(&*kind, "bed" | "gff3" | "gtf") => {
                Some(label.clone())
            }
            Some(Json::Text(_)) => {
                return Err("Only BED, GFF3 and GTF tracks take label.".to_owned());
            }
            Some(_) => return Err("The label of a track must be the name of a field.".to_owned()),
        };
        if coloring.is_some() && kind != "vcf" {
            return Err("Only VCF tracks take colorBy.".to_owned());
        }
        let counts = counts_of(options, &kind)?;
        let place = self.tracks.len() as u64;
        let found = marks::of_track(options, (place, &kind), &|locus| self.span_of(locus))?;
        let data = match &remote {
            Some(_) => self.nothing(&kind),
            None => self.read(&kind, bytes, counts)?,
        };
        let hue = match options.get("color").and_then(Json::text) {
            None => Hue::Blue,
            Some(color) => hue(&color).ok_or_else(|| not_a_color(&color))?,
        };
        let mut track = Track {
            name,
            kind,
            waits: remote.is_some(),
            full: false,
            remote,
            words: None,
            data: data.clone(),
            all: data,
            hue,
            fields,
            columns,
            values: None,
            mode,
            height,
            colors,
            rules,
            label,
            coloring,
            choice,
            arrangement: Arrangement::default(),
            rows: Rows::default(),
            trios: Vec::new(),
            plot,
            reads,
        };
        track.arrange(self.table.as_ref(), &self.reference.name);
        track.derive();
        self.tracks.push(track);
        for mark in found {
            self.marks.insert(mark);
        }
        Ok(())
    }

    /// The data of a track of a type whose file is on a server, before any of it is here.
    fn nothing(&self, kind: &str) -> Data {
        match kind {
            "bed" | "gff3" | "gtf" => Data::Features(Vec::new()),
            "vcf" => Data::Variants {
                header: Header::default(),
                variants: Vec::new(),
            },
            "bam" | "cram" => {
                let (bases, start) = (&self.reference.bases[..], self.reference.start);
                let none = Builder::new(Region::between(start, start), None, KEPT);
                Data::Reads(Arc::new(none.finish(Vec::new(), None, (bases, start))))
            }
            _ => Data::Signal(Arc::default()),
        }
    }

    /// The data of a track of a type, from the bytes of its file. The counts are of all the reads
    /// of a BAM track.
    fn read(
        &self,
        kind: &str,
        bytes: &[u8],
        counts: Option<counts::Counts>,
    ) -> Result<Data, String> {
        let (contig, part) = (&self.reference.name, self.reference.part());
        Ok(match kind {
            "bed" => Data::Features(data::bed_features(&data::text(bytes)?, contig)?),
            "gff3" | "gtf" => {
                let lines = if kind == "gtf" {
                    FeatureKind::Gtf
                } else {
                    FeatureKind::Gff
                };
                Data::Features(data::gff_features(&data::text(bytes)?, contig, lines)?)
            }
            "vcf" => {
                let (header, variants) = data::vcf_variants(&data::text(bytes)?, contig)?;
                Data::Variants { header, variants }
            }
            "bam" => {
                let found = data::bam_reads(bytes, contig, part)?;
                let piece = (&self.reference.bases[..], self.reference.start);
                Data::Reads(Arc::new(Pile::new(found, counts, piece)))
            }
            "bigwig" => Data::Signal(Arc::new(data::bigwig_signal(bytes, contig, part)?)),
            "bedgraph" => {
                let text = data::text(bytes)?;
                Data::Signal(Arc::new(data::bedgraph_signal(&text, contig, part)?))
            }
            "hic" => Data::Contacts(Arc::new(data::contact_map(bytes)?)),
            "bedpe" => {
                let (links, columns) = data::bedpe_links(&data::text(bytes)?, contig, part)?;
                Data::Links(links, columns)
            }
            _ => {
                return Err(format!(
                    "genie cannot show tracks of type \"{kind}\". It shows {}.",
                    listed(&TYPES, "and")
                ));
            }
        })
    }

    /// The fields of the sample table that the options of a track name to group, sort and color
    /// its samples. Each must be a field of the sample table of the viewer.
    fn choice_of(&self, options: &Json, kind: &str) -> Result<Choice, String> {
        let mut fields: [Option<String>; 3] = Default::default();
        for (key, slot) in CHOICES.iter().zip(&mut fields) {
            let Some(value) = options.get(key) else {
                continue;
            };
            if kind != "vcf" {
                return Err(format!("Only VCF tracks take {key}."));
            }
            let Json::Text(field) = value else {
                return Err(format!(
                    "The {key} of a track must be the name of a field of the sample table."
                ));
            };
            let Some(table) = &self.table else {
                return Err(format!(
                    "The {key} of a track needs a sample table in the options."
                ));
            };
            if table.column(field).is_none() {
                let names: Vec<&str> = table.columns.iter().map(String::as_str).collect();
                return Err(format!(
                    "The sample table has no field \"{field}\". Its fields are {}.",
                    listed(&names, "and")
                ));
            }
            *slot = Some(field.clone());
        }
        let [group, sort, color] = fields;
        Ok(Choice { group, sort, color })
    }

    /// The bases of a locus of the contig of the reference.
    fn span_of(&self, locus: &str) -> Result<Region, String> {
        Ok(match self.place_of(locus)? {
            Span::Whole => self.reference.part(),
            Span::Position(position) => Region::between(position, position + 1),
            Span::Region(region) => region,
        })
    }

    /// The place of a locus on the contig of the reference.
    fn place_of(&self, locus: &str) -> Result<Span, String> {
        let locus: Locus = locus.parse().map_err(|error| format!("{error}"))?;
        if !same_contig(&locus.name, &self.reference.name) {
            return Err(format!("The reference has only {}.", self.reference.name));
        }
        Ok(locus.span)
    }

    /// Shows a locus of the contig of the reference.
    pub fn goto(&mut self, locus: &str) -> Result<(), String> {
        self.viewport = self.viewport.jump(self.place_of(locus)?);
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
        locus(&self.reference.name, self.viewport.visible())
    }

    /// The page of the viewer as SVG, in the light or the dark look. The viewer keeps where its
    /// tracks are on the page, for their cards.
    pub fn page(&mut self, dark: bool, measure: Measure) -> String {
        let (page, height) = self.draw(dark, measure, false);
        page.finish(height)
    }

    /// The page as an SVG file with the fonts of its text, so other programs show it as the
    /// viewer does.
    pub fn svg(&mut self, dark: bool, measure: Measure) -> String {
        let (page, height) = self.draw(dark, measure, false);
        page.finish_with_fonts(height, fonts::woff)
    }

    /// The page as marks, for programs that cannot show SVG.
    pub fn picture(&mut self, dark: bool, measure: Measure) -> Picture {
        let (page, height) = self.draw(dark, measure, true);
        page.picture(height)
    }

    /// Draws the page and gives it with its height. A page that records keeps its marks.
    fn draw(&mut self, dark: bool, measure: Measure, record: bool) -> (Page, f32) {
        let look = palette::look(dark);
        let width = self.viewport.width() as f32;
        let mut page = Page::new(width, &[width], Labels::default(), look, measure);
        if record {
            page.record();
        }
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
        let colored = self.marks.ranges();
        let colored = colored.filter_map(|mark| Some((mark.span, mark.hue?)));
        page.guides(vec![Guides {
            ranges: guides::ranges(self.viewport, colored),
            ..Guides::default()
        }]);
        let (shown, rows) = bands::scene(self.viewport, &self.ranges());
        let height = rows as f32 * bands::ROW_HEIGHT;
        let band = (rows > 0).then_some((y, height));
        if band.is_some() {
            y = page.bands(y, height, &[shown]);
        }
        if !self.reference.bases.is_empty() {
            let piece = [(self.reference.start, &self.reference.bases[..])];
            let bases = sequence::scene(self.viewport, piece, BASE_HEIGHT, false);
            y = page.sequence(y, PADDING, &[(bases, Vec::new())], 0);
        }
        let muted = look.0.muted;
        let mut lanes = Vec::with_capacity(self.tracks.len());
        let mut names = Vec::with_capacity(self.tracks.len());
        let mut more = Vec::with_capacity(self.tracks.len());
        let shared = self.shared_range();
        for (place, track) in self.tracks.iter().enumerate() {
            let (shape, body) = self.lane(track, shared);
            let height = track.height.or_else(|| track.kept_height());
            let height = height.unwrap_or(shape.height);
            let hidden = shape.hidden(height);
            lanes.push((y + PADDING, height));
            let lane = Lane {
                names: vec![(track.name.as_str(), muted)],
                height,
                bodies: vec![body],
                notes: vec![self.notes((place, track), (height, measure))],
                hidden,
            };
            names.push(page.label_box(y, &lane.names));
            y = page.lane(y, PADDING, &lane);
            let has_more = hidden > 0 && track.height.is_none();
            more.push(has_more.then(|| page.rows_note(y - 1.0, hidden).1));
        }
        self.lanes = lanes;
        self.names = names;
        self.more = more;
        self.bands = band;
        (page, y)
    }

    /// The track whose name is at a point of the page, as the page was last drawn.
    pub fn name_at(&self, x: f32, y: f32) -> Option<usize> {
        self.names.iter().position(|&(left, top, width, height)| {
            x >= left && x < left + width && y >= top && y < top + height
        })
    }

    /// The track whose words for more rows are at a point of the page, as the page was last drawn.
    pub fn more_at(&self, x: f32, y: f32) -> Option<usize> {
        self.more.iter().position(|note| {
            note.is_some_and(|(left, top, width, height)| {
                x >= left && x < left + width && y >= top && y < top + height
            })
        })
    }

    /// Shows all the rows of a track.
    pub fn show_all(&mut self, place: usize) {
        if let Some(track) = self.tracks.get_mut(place) {
            track.full = true;
        }
    }

    /// The names of the tracks. Each has its box on the page, as left, top, width and height. The
    /// page is as it was last drawn.
    pub fn names(&self) -> impl Iterator<Item = (&str, (f32, f32, f32, f32))> {
        let names = self.tracks.iter().map(|track| track.name.as_str());
        names.zip(self.names.iter().copied())
    }

    /// An item of a track in view. The items count from 0 at the left of the view. The signals and
    /// the maps have none.
    pub fn item(&self, place: usize, at: usize) -> Option<Stop> {
        let track = self.tracks.get(place)?;
        let track = Some(track).filter(|track| track.words.is_none())?;
        let &(top, height) = self.lanes.get(place)?;
        let spans: Vec<Region> = match &track.data {
            Data::Features(found) => found.iter().map(Feature::span).collect(),
            Data::Variants { variants, .. } => variants.iter().map(|each| each.span).collect(),
            Data::Reads(pile) => pile
                .reads
                .iter()
                .map(|read| read.alignment.span())
                .collect(),
            Data::Links(found, _) => found.iter().map(Interaction::span).collect(),
            Data::Signal(_) | Data::Contacts(_) => return None,
        };
        let visible = self.viewport.visible();
        let mut shown: Vec<usize> = (0..spans.len())
            .filter(|&index| overlaps(spans[index], visible))
            .collect();
        shown.sort_by_key(|&index| spans[index].start());
        let &index = shown.get(at)?;
        let card = match &track.data {
            Data::Features(found) => self.feature_card(track, place, &found[index]),
            Data::Variants { header, variants } => {
                self.card_of((header, &variants[index]), (track, place), None)
            }
            Data::Reads(pile) => {
                let (title, span, lines, fields) = pile.read_words(index, None);
                let words = (title, locus(&self.reference.name, span), lines);
                plain_card(words, fields, place)
            }
            Data::Links(found, columns) => self.link_card(&found[index], columns, place),
            Data::Signal(_) | Data::Contacts(_) => return None,
        };
        let left = self.viewport.to_px(spans[index].start() as f64) as f32;
        Some(Stop {
            card,
            at: (left.max(0.0), top + height.min(ITEM_DROP)),
            count: shown.len(),
        })
    }

    /// The track whose lane is at a height of the page, as the page was last drawn. A lane has
    /// the space above and under its data.
    pub fn lane_at(&self, y: f32) -> Option<usize> {
        self.lanes
            .iter()
            .position(|&(top, height)| y >= top - PADDING && y < top + height + PADDING)
    }

    /// The menu of a track, with the items of the menu of the app that a page can use. They set
    /// the mode, the colors and the filter of the track, and the fields that arrange its samples.
    /// For a signal, they set the style and the range.
    pub fn menu(&self, place: usize) -> Option<Menu> {
        let track = self.tracks.get(place)?;
        let mut items = match &track.data {
            Data::Features(found) => {
                let (_, count) = packed(found, self.viewport.visible());
                let mode = track.feature_mode(count);
                [
                    shared::modes(mode),
                    shared::colors(Some(track.colors), track.hue),
                ]
                .concat()
            }
            Data::Variants { header, .. } => {
                let mode = track.variant_mode(header.samples.len());
                [shared::modes(mode), shared::arranged(&track.choice)].concat()
            }
            Data::Reads(pile) => {
                let Shown { phase, consensus } = track.reads;
                let groups = (phase || pile.has_haplotypes()).then_some(phase);
                [
                    shared::modes(pile.mode(track.mode, track.reads)),
                    shared::reads(groups, consensus),
                ]
                .concat()
            }
            Data::Signal(values) => {
                let columns = signal::columns(self.viewport, values);
                let range = range_of(track, &columns, self.shared_range());
                let texts = range.map(Scale::texts).unwrap_or_default();
                let range = (texts, track.plot.range.is_some());
                [
                    shared::signal(track.plot.style, track.plot.linked, range),
                    shared::colors(None, track.hue),
                ]
                .concat()
            }
            // A map has the colors of its values, so its track has nothing to choose.
            Data::Contacts(_) => return None,
            Data::Links(..) => shared::colors(Some(track.colors), track.hue),
        };
        let filter = shared::filter(&track.rules, track.label.as_deref());
        let width = if filter.is_empty() {
            shared::WIDTH
        } else {
            shared::FILTER_WIDTH
        };
        items.extend(filter);
        if items.last() == Some(&Item::Separator) {
            items.pop();
        }
        Some(Menu {
            width,
            items,
            clip: false,
        })
    }

    /// The menu of an item of the value of a field in a kept card of a track, as in the app. A
    /// field of the sample table arranges the samples, and another field filters the track. The
    /// fields of reads have no menu, and the cards of signals and of maps have no fields.
    pub fn field_menu(&self, place: usize, label: &str, item: &str, sample: bool) -> Option<Menu> {
        let track = self.tracks.get(place)?;
        if matches!(
            track.data,
            Data::Reads(_) | Data::Signal(_) | Data::Contacts(_)
        ) {
            return None;
        }
        let items = if sample {
            shared::sample_field(label, &track.choice)
        } else {
            let features = matches!(track.data, Data::Features(_));
            shared::field(label, item, features, track.label.as_deref())
        };
        Some(Menu {
            width: shared::FIELD_WIDTH,
            items,
            clip: true,
        })
    }

    /// Does the act of an item of a menu on a track, as the app does.
    pub fn act(&mut self, place: usize, act: Act) -> Result<(), String> {
        let Some(track) = self.tracks.get_mut(place) else {
            return Err(format!("No track has the place {place}."));
        };
        match act {
            Act::Mode(mode) => track.mode = Some(mode),
            Act::Colors => track.colors = !track.colors,
            Act::Hue(hue) => track.hue = hue,
            Act::Add(rule) => {
                if !track.rules.contains(&rule) {
                    track.rules.push(rule);
                }
                track.derive();
            }
            Act::Remove(index) => {
                if index < track.rules.len() {
                    track.rules.remove(index);
                    track.derive();
                }
            }
            Act::Label(label) => {
                track.label = label;
                track.derive();
            }
            Act::Arrange(arranging) => {
                track.choice.toggle(arranging);
                track.arrange(self.table.as_ref(), &self.reference.name);
                track.derive();
            }
            Act::Style(style) => track.plot.style = style,
            Act::Link => track.plot.link(),
            Act::Range(range) => track.plot.fix(range),
            Act::Phase => track.reads.phase = !track.reads.phase,
            Act::Consensus => track.reads.consensus = !track.reads.consensus,
        }
        Ok(())
    }

    /// The ranges of the page, in the order of `marks`.
    fn ranges(&self) -> Vec<bands::Range<'_>> {
        let ranges = self.marks.ranges().map(|mark| bands::Range {
            span: mark.span,
            name: &mark.name,
            hue: mark.hue,
        });
        ranges.collect()
    }

    /// The notes of the variants of a track and its labels, as in the images of the app.
    fn notes(
        &self,
        (place, track): (usize, &Track),
        (height, measure): (f32, Measure),
    ) -> Vec<Primitive> {
        let viewport = self.viewport;
        let lane = labels::Lane {
            viewport,
            height,
            size: LABEL_SIZE,
            measure,
        };
        let own = || self.marks.of_track(place as u64, 0);
        let mut primitives = Vec::new();
        if let Data::Variants {
            variants: found, ..
        } = &track.data
        {
            let (arcs, visible) = (variants::breakend_height(found), viewport.visible());
            let in_view =
                |span: Region| span.start() <= visible.end() && span.end() >= visible.start();
            for mark in own().filter(|mark| mark.shows()) {
                let mut variants = found.iter();
                let noted = variants.find(|one| marks::is_of(mark, one) && in_view(one.span));
                let at = noted.and_then(|one| variants::note_at(viewport, one.span));
                if let Some((x, y)) = at {
                    let text = Some(mark.note.trim());
                    lane.note((x, y + arcs), mark.hue, text, &mut primitives);
                }
            }
        }
        primitives.extend(lane.scene(own().filter_map(marks::label)));
        primitives
    }

    /// The card of the range whose band or name is at a point of the page.
    fn range_at(&self, x: f32, y: f32) -> Option<Card> {
        let (top, height) = self.bands?;
        if y < top || y >= top + height {
            return None;
        }
        let at = bands::at(self.viewport, &self.ranges(), (x, y - top))?;
        let mark = self.marks.ranges().nth(at)?;
        let note = (!mark.note.is_empty()).then(|| mark.note.clone());
        Some(Card {
            title: mark.name.clone(),
            locus: locus(&self.reference.name, mark.span),
            lines: Vec::new(),
            notes: note.into_iter().collect(),
            others: None,
            fields: Vec::new(),
            samples: 0,
            track: 0,
        })
    }

    /// The range of the values in view of all tracks with a shared scale.
    fn shared_range(&self) -> Option<Scale> {
        let shown = |track: &&Track| track.plot.linked && track.words.is_none();
        let linked = self.tracks.iter().filter(shown);
        let ranges = linked.filter_map(|track| match &track.data {
            Data::Signal(values) => signal::range(&signal::columns(self.viewport, values)),
            _ => None,
        });
        ranges.reduce(Scale::union)
    }

    /// The shape of the data of a track, and what the data shows. A signal can have the shared
    /// range. A track without data has the lane that it has in the app.
    fn lane(&self, track: &Track, shared: Option<Scale>) -> (Shape, Body) {
        if let Some(words) = &track.words {
            return (Shape::plain(EMPTY_HEIGHT), Body::Hint(words.clone()));
        }
        if track.waits {
            return (Shape::plain(EMPTY_HEIGHT), Body::Loading);
        }
        let viewport = self.viewport;
        match &track.data {
            Data::Features(found) => {
                let (rows, count) = packed(found, viewport.visible());
                let mode = track.feature_mode(count);
                let shown = (mode, LABEL_SIZE);
                let mut primitives =
                    features::scene(viewport, found, &rows, shown, track.hue, track.colors);
                primitives.extend(features::more_rows(count, shown));
                (features::shape(count, shown), Body::Scene(primitives))
            }
            Data::Variants {
                header,
                variants: found,
            } => {
                let (mode, rows) = (track.variant_mode(header.samples.len()), &track.rows);
                // The arcs of the breakends are above the sites, as in the app.
                let arcs = variants::breakend_height(found);
                let mut primitives = if arcs > 0.0 {
                    variants::Breakends::new(found, &self.reference.name).scene(viewport, track.hue)
                } else {
                    Vec::new()
                };
                let mut marks = variants::trio_marks(viewport, found, mode, rows, &track.trios);
                marks.extend(match &track.values {
                    Some(values) => variants::colored(viewport, found, mode, rows, values),
                    None => variants::scene(viewport, found, mode, rows),
                });
                primitives.extend(marks.into_iter().map(|mark| mark.lowered(arcs)));
                let shape = variants::shape(arcs + variants::SITE_HEIGHT, mode, rows);
                (shape, Body::Scene(primitives))
            }
            Data::Reads(pile) => {
                let shown = track.reads;
                let mode = pile.mode(track.mode, shown);
                (pile.shape(mode, shown), pile.body(viewport, mode, shown))
            }
            Data::Signal(values) => {
                let columns = signal::columns(viewport, values);
                let (height, width) = (
                    track.height.unwrap_or(signal::HEIGHT),
                    viewport.width() as f32,
                );
                let (style, hue) = (track.plot.style, track.hue);
                let body = range_of(track, &columns, shared).map_or(Body::Space, |range| {
                    Body::Scene(signal::scene(&columns, range, style, hue, height, width))
                });
                (Shape::plain(signal::HEIGHT), body)
            }
            Data::Contacts(found) => {
                let height = track.height.unwrap_or(contacts::HEIGHT);
                let full = track.plot.range.map(|range| range.max);
                let map = contacts::scene(viewport, &found.0, height, full);
                (Shape::plain(contacts::HEIGHT), Body::Scene(map))
            }
            Data::Links(found, _) => {
                let height = track.height.unwrap_or(links::HEIGHT);
                let look = (track.hue, track.colors);
                let arcs = links::scene(viewport, found, look, height);
                (Shape::plain(links::HEIGHT), Body::Scene(arcs))
            }
        }
    }

    /// The card of the feature, variant, read, value or range at a point of the page. The page is
    /// as it was last drawn, and the point is in pixels from its top left corner.
    pub fn card_at(&self, x: f32, y: f32) -> Option<Card> {
        if let Some(card) = self.range_at(x, y) {
            return Some(card);
        }
        let place = self
            .lanes
            .iter()
            .position(|&(top, height)| y >= top && y < top + height)?;
        let (top, height) = self.lanes[place];
        let track = self
            .tracks
            .get(place)
            .filter(|track| track.words.is_none())?;
        let viewport = self.viewport;
        let contig = &self.reference.name;
        match &track.data {
            Data::Features(found) => {
                let (rows, count) = packed(found, viewport.visible());
                let mode = track.feature_mode(count);
                let shown = (mode, LABEL_SIZE);
                let feature = &found[features::hit(viewport, found, &rows, shown, x, y - top)?];
                Some(self.feature_card(track, place, feature))
            }
            Data::Variants { header, variants } => {
                self.variant_card((header, variants), track, place, (x, y - top))
            }
            Data::Reads(pile) => self.read_card(pile, track, place, (x, y - top)),
            Data::Signal(values) => {
                let column = signal::hit(&signal::columns(viewport, values), x)?;
                let (title, range) = signal_facts(column.bin);
                Some(Card {
                    title,
                    locus: locus(contig, column.span),
                    lines: range.into_iter().collect(),
                    notes: Vec::new(),
                    others: None,
                    fields: Vec::new(),
                    samples: 0,
                    track: place,
                })
            }
            Data::Contacts(found) => {
                let (map, normalization) = &**found;
                let (first, second) = contacts::hit(viewport, map, height, x, y - top)?;
                let bins = [first, second].map(|bin| {
                    let start = u64::from(bin) * map.bin;
                    Region::between(start, start + map.bin)
                });
                let value = map.value(first, second).map(|value| (value, map.ratio));
                let (title, span, lines) = contact_words(bins, value, normalization, Counting::One);
                Some(plain_card(
                    (title, locus(contig, span), lines),
                    Vec::new(),
                    place,
                ))
            }
            Data::Links(found, columns) => {
                let link = &found[links::hit(viewport, found, height, x, y - top)?];
                Some(self.link_card(link, columns, place))
            }
        }
    }

    fn feature_card(&self, track: &Track, place: usize, feature: &Feature) -> Card {
        let (title, lines) = feature_words(feature, Counting::One);
        let words = (title, locus(&self.reference.name, feature.span()), lines);
        plain_card(words, track.feature_fields(feature), place)
    }

    fn link_card(&self, link: &Interaction, columns: &[String], place: usize) -> Card {
        let (title, lines) = link_words(link, Counting::One);
        let words = (title, locus(&self.reference.name, link.span()), lines);
        plain_card(words, bedpe::link_fields(link, columns), place)
    }

    /// The card of a variant at a point of the lane of a VCF track. The point is in pixels from the
    /// top left corner of the lane.
    fn variant_card(
        &self,
        (header, found): (&Header, &[Variant]),
        track: &Track,
        place: usize,
        (x, y): (f32, f32),
    ) -> Option<Card> {
        let mode = track.variant_mode(header.samples.len());
        let arcs = variants::breakend_height(found);
        let (index, line) = if y < arcs {
            let breakends = variants::Breakends::new(found, &self.reference.name);
            (breakends.hit(self.viewport, x, y)?, None)
        } else {
            variants::hit(self.viewport, found, mode, &track.rows, x, y - arcs)?
        };
        Some(self.card_of((header, &found[index]), (track, place), line))
    }

    /// The card of a variant of a VCF track. The card of a row of the lane has the call of its
    /// sample.
    fn card_of(
        &self,
        (header, variant): (&Header, &Variant),
        (track, place): (&Track, usize),
        line: Option<usize>,
    ) -> Card {
        let rows = &track.rows;
        let (title, change) = variant_words(variant, Counting::One);
        let mut lines: Vec<String> = change.into_iter().collect();
        let sample =
            line.and_then(|line| row_call(&header.samples, rows.members.get(line)?, variant));
        // The card of a row has the fields of its sample first, as in the app.
        let mut fields: Vec<Field> = match (&self.table, &sample) {
            (Some(table), Some((name, _))) => table
                .fields(name)
                .into_iter()
                .map(|(label, value)| Field { label, value })
                .collect(),
            _ => Vec::new(),
        };
        let samples = fields.len();
        lines.extend(sample.map(|(name, call)| genotype(&name, call)));
        lines.extend(match line {
            None => group_lines(&track.arrangement, variant),
            Some(line) => rows.members.get(line).map_or_else(Vec::new, |members| {
                trio_lines(&track.trios, members, variant)
            }),
        });
        let (mut notes, others) = annotations(variant);
        let mut own = self.marks.of_track(place as u64, 0);
        let note = own.find(|mark| mark.shows() && marks::is_of(mark, variant));
        if let Some(mark) = note {
            notes.insert(0, mark.note.trim().to_owned());
        }
        if let Some(keys) = &track.fields {
            fields.extend(vcf::named_fields(&variant.info, &header.infos, keys));
        } else {
            let names: Vec<&str> = track.rules.iter().map(|rule| rule.label.as_str()).collect();
            let variant = vcf::short(variant.clone(), &vcf::info_keys(&names, &header.infos));
            fields.extend(vcf::variant_fields(&variant, &header.infos, &track.trios));
        }
        Card {
            title,
            locus: locus(&self.reference.name, variant.span),
            lines,
            notes,
            others,
            fields,
            samples,
            track: place,
        }
    }

    /// The card at a point of the lane of a BAM track. It is of a read, of the consensus, or of a
    /// window where reads were left out. The point is in pixels from the top left corner.
    fn read_card(
        &self,
        pile: &Pile,
        track: &Track,
        place: usize,
        point: (f32, f32),
    ) -> Option<Card> {
        let shown = track.reads;
        let mode = pile.mode(track.mode, shown);
        let hit = pile.at(self.viewport, (mode, shown), point)?;
        let ((title, span, lines), fields) = match hit {
            Hit::Read(index, insertion) => {
                let (title, span, lines, fields) = pile.read_words(index, insertion);
                ((title, span, lines), fields)
            }
            Hit::Left(index) => (pile.left_words(index), Vec::new()),
            Hit::Consensus(lane, under) => (pile.consensus_words(lane, &under, shown), Vec::new()),
        };
        Some(Card {
            title,
            locus: locus(&self.reference.name, span),
            lines,
            notes: Vec::new(),
            others: None,
            fields,
            samples: 0,
            track: place,
        })
    }
}

/// A card with a title, a locus, lines and fields, and without notes.
fn plain_card(
    (title, locus, lines): (String, String, Vec<String>),
    fields: Vec<Field>,
    track: usize,
) -> Card {
    Card {
        title,
        locus,
        lines,
        notes: Vec::new(),
        others: None,
        fields,
        samples: 0,
        track,
    }
}

/// The range that a signal track shows. A range that somebody set comes first. Then comes the range
/// of all tracks with a shared scale, and last the range of the values of the track in view.
fn range_of(track: &Track, columns: &[Column], shared: Option<Scale>) -> Option<Scale> {
    track.plot.range.or_else(|| {
        if track.plot.linked {
            shared
        } else {
            signal::range(columns)
        }
    })
}

/// A region of a contig as a locus, such as chr17:43,044,295-43,125,483.
fn locus(contig: &str, region: Region) -> String {
    Locus {
        name: contig.to_owned(),
        span: Span::Region(region),
    }
    .to_string()
}

/// A list of names in the options of a track. `wrong` is the fault of other values.
fn named(options: &Json, key: &str, wrong: &str) -> Result<Option<Vec<String>>, String> {
    let Some(names) = options.get(key) else {
        return Ok(None);
    };
    let names = names.list().ok_or(wrong)?;
    let read = |name: &Json| match name {
        Json::Text(name) => Ok(name.clone()),
        _ => Err(wrong.to_owned()),
    };
    names.iter().map(read).collect::<Result<_, _>>().map(Some)
}

/// The coloring that the options of a track give, if any.
fn coloring(options: &Json) -> Result<Option<Coloring>, String> {
    const WRONG: &str = "The colorTable of a track must give a color for each value.";
    let table = options.get("colorTable");
    let Some(key) = options.get("colorBy") else {
        return match table {
            Some(_) => Err("A colorTable needs a colorBy.".to_owned()),
            None => Ok(None),
        };
    };
    let Json::Text(key) = key else {
        return Err("The colorBy of a track must be an INFO key.".to_owned());
    };
    let table = match table {
        None => None,
        Some(Json::Object(entries)) => Some(
            entries
                .iter()
                .map(|(value, color)| {
                    let Json::Text(name) = color else {
                        return Err(WRONG.to_owned());
                    };
                    let hue = hue(name).ok_or_else(|| not_a_color(name))?;
                    Ok((value.clone(), hue as u8))
                })
                .collect::<Result<Vec<(String, u8)>, String>>()?,
        ),
        Some(_) => return Err(WRONG.to_owned()),
    };
    Ok(Some((key.clone(), table)))
}

/// The place of the color of the value of an INFO key for each variant. With a table, a value
/// takes the hue that the table names, and other values have no color. Without a table, the most
/// common values take the colors of sample values, the most common first.
fn values_of(variants: &[Variant], key: &str, table: Option<&[(String, u8)]>) -> Vec<Option<u8>> {
    let found: Vec<Option<&str>> = variants
        .iter()
        .map(|variant| info_value(&variant.info, key))
        .collect();
    let places: HashMap<&str, u8> = if let Some(table) = table {
        table
            .iter()
            .map(|(value, place)| (value.as_str(), *place))
            .collect()
    } else {
        let mut counts: HashMap<&str, (usize, usize)> = HashMap::new();
        for (index, value) in found.iter().enumerate() {
            if let Some(value) = value {
                counts.entry(value).or_insert((0, index)).0 += 1;
            }
        }
        let mut ranked: Vec<(&str, (usize, usize))> = counts.into_iter().collect();
        ranked.sort_by(|(_, (count, first)), (_, (other, later))| {
            other.cmp(count).then(first.cmp(later))
        });
        ranked
            .into_iter()
            .take(VALUE_COLORS)
            .enumerate()
            .map(|(place, (value, _))| (value, place as u8))
            .collect()
    };
    found
        .iter()
        .map(|value| value.and_then(|value| places.get(value).copied()))
        .collect()
}

/// The value of an INFO key. It is nothing for a missing key and for a key without a value. A flag
/// has the value yes, as in cards.
fn info_value<'a>(info: &'a str, key: &str) -> Option<&'a str> {
    info.split(';')
        .map(|entry| entry.split_once('=').unwrap_or((entry, "yes")))
        .find(|(name, _)| *name == key)
        .map(|(_, value)| value)
        .filter(|value| fields::shown(value))
}

pub(crate) fn not_a_color(name: &str) -> String {
    format!("\"{name}\" is not a color. The colors are blue, green, orange, vermillion and purple.")
}
/// Checks if a region is in view or at an edge of the view.
fn overlaps(span: Region, visible: Region) -> bool {
    span.start() <= visible.end() && span.end() >= visible.start()
}

/// The rows of the features in view, packed for the view, and the number of rows.
fn packed(features: &[Feature], visible: Region) -> (Vec<usize>, usize) {
    let shown: Vec<usize> = (0..features.len())
        .filter(|&index| overlaps(features[index].span(), visible))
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

/// Names in a list, as `bed or vcf` with the word `or`.
fn listed(names: &[&str], word: &str) -> String {
    match names.split_last() {
        Some((last, rest)) if !rest.is_empty() => format!("{} {word} {last}", rest.join(", ")),
        _ => names.concat(),
    }
}

/// The rules of the filter of a track from its options. Each of keep, hide, least and most takes
/// a rule or a list of rules, as "IMPACT: HIGH", with the keys of sessions.
fn rules_of(options: &Json) -> Result<Vec<Rule>, String> {
    let mut rules = Vec::new();
    for key in fields::RULE_KEYS {
        let entries: Vec<&Json> = match options.get(key) {
            None => continue,
            Some(Json::List(items)) => items.iter().collect(),
            Some(entry) => vec![entry],
        };
        for entry in entries {
            let Json::Text(text) = entry else {
                return Err(format!(
                    "The {key} of a track must be a rule or a list of rules."
                ));
            };
            let rule = fields::rule(key, text).ok_or_else(|| {
                let example = if matches!(key, "least" | "most") {
                    "a number, as \"AF: 0.01\""
                } else {
                    "a value, as \"IMPACT: HIGH\""
                };
                format!("\"{text}\" is not a rule. Write a field and {example}.")
            })?;
            rules.push(rule);
        }
    }
    Ok(rules)
}

/// The counts of the reads of a BAM track, from its option `coverage`. Only the tracks
/// with fields take the rules of the filter, so a rule of another track is an error.
fn counts_of(options: &Json, kind: &str) -> Result<Option<counts::Counts>, String> {
    if matches!(kind, "bam" | "cram" | "bigwig" | "bedgraph" | "hic")
        && let Some(key) = fields::RULE_KEYS
            .iter()
            .find(|key| options.get(key).is_some())
    {
        return Err(format!("Only BED, BEDPE and VCF tracks take {key}."));
    }
    match options.get("coverage") {
        None => Ok(None),
        Some(_) if kind != "bam" => Err("Only BAM tracks take coverage.".to_owned()),
        Some(Json::Text(coverage)) => {
            let bytes = data::bytes_of(coverage, "the coverage")?;
            counts::read(&bytes)
                .map(Some)
                .map_err(|error| format!("The coverage of the track cannot be read. {error}"))
        }
        Some(_) => Err("The coverage of a track must be a data URL.".to_owned()),
    }
}

/// The value of an option of a track that has a name for each of its values. The names are those
/// of sessions.
pub(crate) fn choice<T: Copy>(
    options: &Json,
    key: &str,
    choices: &[(&str, T)],
) -> Result<Option<T>, String> {
    let Some(value) = options.get(key) else {
        return Ok(None);
    };
    let name = value.text().unwrap_or_default();
    choices
        .iter()
        .find(|(known, _)| known.eq_ignore_ascii_case(&name))
        .map(|&(_, value)| Some(value))
        .ok_or_else(|| {
            let known: Vec<&str> = choices.iter().map(|&(known, _)| known).collect();
            let all = match known[..] {
                [one] => format!("The only {key} is {one}."),
                _ => format!("The {key}s are {}.", listed(&known, "and")),
            };
            format!("\"{name}\" is not a {key}. {all}")
        })
}

/// The height of the lane of a track from its options. A lane is at least as high as in the app.
#[allow(clippy::cast_possible_truncation)]
fn height_of(options: &Json) -> Result<Option<f32>, String> {
    match options.get("height") {
        None => Ok(None),
        Some(Json::Number(height)) if height.is_finite() => {
            Ok(Some((*height as f32).max(MIN_HEIGHT)))
        }
        Some(_) => Err("The height of a track must be a number of pixels.".to_owned()),
    }
}

/// The address of the file of a track on a web server, and the address of its index.
type Address<'a> = (&'a str, Option<&'a str>);

/// The address in the options of a track, when they have the key `url`.
fn address_of<'a>(options: &'a Json, bytes: &[u8]) -> Result<Option<Address<'a>>, String> {
    let text = |key: &str| match options.get(key) {
        None => Ok(None),
        Some(Json::Text(text)) => Ok(Some(text.as_str())),
        Some(_) => Err(format!("The {key} of a track must be text.")),
    };
    let (address, index) = (text("url")?, text("index")?);
    let Some(address) = address else {
        return match index {
            Some(_) => Err("Only a track with a url takes index.".to_owned()),
            None => Ok(None),
        };
    };
    if !bytes.is_empty() || options.get("data").is_some() || options.get("path").is_some() {
        return Err("A track with a url takes no data.".to_owned());
    }
    if options.get("coverage").is_some() {
        return Err("A track with a url takes no coverage.".to_owned());
    }
    Ok(Some((address, index)))
}

/// The file of a type at an address on a web server.
fn remote_of(kind: &str, (address, index): Address<'_>) -> Result<Remote, String> {
    if !remote::TYPES.contains(&kind) {
        return Err(format!(
            "genie cannot show files of type \"{kind}\" from a server. It shows {}.",
            listed(&remote::TYPES, "and")
        ));
    }
    if index.is_some() && !matches!(kind, "bam" | "cram") {
        return Err("Only BAM and CRAM tracks take index.".to_owned());
    }
    Remote::new(kind, address, index)
}

/// The type of a track in lower case. Its options give the type, or the address or the name of a
/// file with an extension, such as genes.bed.gz. The short extensions of signal files are names of
/// their types, as in the app.
pub fn kind_of(options: &Json) -> String {
    let text = |key| options.get(key).and_then(Json::text);
    let extension = |name: String| {
        let name = name.to_ascii_lowercase();
        let name = name.strip_suffix(".gz").unwrap_or(&name);
        name.rsplit_once('.')
            .map(|(_, extension)| extension.to_owned())
    };
    let kind = text("type").unwrap_or_else(|| {
        let file = text("url").and_then(|address| url::file_name(&address));
        let name = file.and_then(extension);
        name.or_else(|| extension(text("name")?))
            .unwrap_or_default()
    });
    match kind.to_ascii_lowercase().as_str() {
        "bw" => "bigwig".to_owned(),
        "bdg" => "bedgraph".to_owned(),
        "gff" => "gff3".to_owned(),
        "cool" | "mcool" => "hic".to_owned(),
        kind => kind.to_owned(),
    }
}

pub(crate) fn hue(name: &str) -> Option<Hue> {
    Hue::ALL
        .into_iter()
        .find(|hue| name.eq_ignore_ascii_case(hue.name()))
}

/// The loci of the views in the options of a page. Each view has a locus, and the script of the
/// page shows its caption.
fn views_of(options: &Json) -> Result<Vec<String>, String> {
    let Some(views) = options.get("views") else {
        return Ok(Vec::new());
    };
    let views = views
        .list()
        .ok_or("The views of the options must be a list.")?;
    views
        .iter()
        .enumerate()
        .map(|(index, view)| {
            view.get("locus")
                .and_then(Json::text)
                .ok_or_else(|| format!("View {} has no locus.", index + 1))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use genie_core::Region;
    use genie_core::alignment::{
        Alignment, DUPLICATE, FIRST, MATE_REVERSE, MATE_UNMAPPED, Mate, PAIRED, SECOND,
    };
    use genie_core::contact::ContactMap;
    use genie_core::pileup::Coverage;
    use genie_core::samples::Arranging;
    use genie_formats::fields::{Rule, Test};
    use genie_formats::{counts, gzip, signals};
    use genie_render::features::Mode;
    use genie_render::figure::Body;
    use genie_render::menu::{Act, Item};
    use genie_render::samples::GROUP_GAP;
    use genie_render::scene::{Hue, Paint, Primitive, Shade};
    use genie_render::signal::{Scale, Style};
    use genie_render::svg::{Face, Mark};
    use genie_render::variants::{BREAKEND_HEIGHT, SITE_HEIGHT};

    use super::{Data, PADDING, TYPES, Viewer};
    use crate::card::Card;
    use crate::data;
    use crate::data::tests::{bam_data, read};
    use crate::menu::Menu;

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
    fn pages_can_name_files_for_their_data() {
        let options = r#"{"reference": {"name": "chr17", "start": 1001, "path": "piece.fa"},
            "width": 400, "tracks": [{"name": "genes.bed", "path": "genes.bed"},
            {"name": "targets.bed", "data": "data:,chr17%091020%091030%09exon"}]}"#;
        let read = |name: &str| match name {
            "piece.fa" => Ok(format!(">chr17\n{}\n", "ACGT".repeat(50)).into_bytes()),
            "genes.bed" => Ok(b"chr17\t1010\t1150\tBRCA1-201\t0\t-\n".to_vec()),
            _ => Err(format!("genie cannot read {name}.")),
        };
        let mut viewer = Viewer::from_page(options, &read).unwrap();
        assert_eq!(viewer.locus(), "chr17:1,001-1,200");
        let page = viewer.page(false, estimate);
        for name in [">BRCA1-201<", ">genes.bed<", ">targets.bed<"] {
            assert!(page.contains(name), "{name} {page}");
        }
        let picture = viewer.picture(false, estimate);
        assert_eq!(picture.width, 400.0);
        let named =
            |mark: &Mark| matches!(mark, Mark::Text { content, .. } if content == "BRCA1-201");
        assert!(picture.marks.iter().any(named), "{:?}", picture.marks);
        let faults = [
            (
                r#"{"reference": {"name": "chr17", "path": "none.fa"}}"#,
                "genie cannot read none.fa.",
            ),
            (
                r#"{"reference": {"name": "chr17", "sequence": "ACGT"}, "tracks": [{"name": "a.bed", "data": 7}]}"#,
                "The data of track 1 must be text or a data URL.",
            ),
            (
                r#"{"reference": {"name": "chr17", "sequence": "ACGT"}, "tracks": {"name": "a.bed"}}"#,
                "The tracks of the options must be a list.",
            ),
        ];
        for (options, fault) in faults {
            assert_eq!(
                Viewer::from_page(options, &read).err().as_deref(),
                Some(fault)
            );
        }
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
                "The reference has no sequence and no length.",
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

    /// The script shows the page before the module is there, so it has the numbers itself.
    #[test]
    fn the_script_has_the_bars_and_the_heights_of_the_module() {
        use super::{BASE_HEIGHT, FEATURES, MIN_HEIGHT, PADDING, READS};
        use genie_render::skeleton::{BAR, GAP, INSET, RADIUS, ROW, SHORTEST, WIDTHS};
        use genie_render::{bands, contacts, links, signal, variants};
        let line = 1.0 + 2.0 * PADDING;
        let [first, second, third, fourth, fifth] = WIDTHS;
        let numbers = [
            format!(
                "const BARS = {{ row: {ROW}, bar: {BAR}, inset: {INSET}, gap: {GAP}, \
                 shortest: {SHORTEST}, radius: {RADIUS} }};"
            ),
            format!("const BAR_WIDTHS = [{first}, {second}, {third}, {fourth}, {fifth}];"),
            format!(
                "const LANES = {{ features: {FEATURES}, reads: {READS}, variants: {}, \
                 signal: {}, contacts: {}, links: {} }};",
                variants::SITE_HEIGHT,
                signal::HEIGHT,
                contacts::HEIGHT,
                links::HEIGHT
            ),
            format!(
                "sequence: {}, bands: {}, lane: {line}, least: {MIN_HEIGHT} }};",
                BASE_HEIGHT + line,
                bands::ROW_HEIGHT + 1.0
            ),
        ];
        let script = include_str!("../js/genie.js");
        for numbers in numbers {
            assert!(script.contains(&numbers), "{numbers}");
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

    const VCF: &str = "##fileformat=VCFv4.2\n\
        ##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n\
        ##INFO=<ID=IMPACT,Number=1,Type=String,Description=\"Impact of the change\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
        chr17\t1005\trs1\tA\tG\t.\tPASS\tAF=0.5;IMPACT=HIGH\n";

    fn pairs(card: &Card) -> Vec<(&str, &str)> {
        card.fields
            .iter()
            .map(|field| (field.label.as_str(), field.value.as_str()))
            .collect()
    }

    /// The card at a point has the words of the card of the app. A VCF track can name the INFO
    /// keys of its cards.
    #[test]
    fn cards_show_the_feature_or_the_variant_at_a_point() {
        let mut viewer = viewer();
        let bed = b"chr17\t1002\t1012\tBRCA1-201\t0\t-\n";
        viewer.add(r#"{"name": "genes.bed"}"#, bed).unwrap();
        viewer
            .add(r#"{"name": "calls.vcf"}"#, VCF.as_bytes())
            .unwrap();
        let picked = r#"{"name": "picked.vcf", "fields": ["IMPACT", "XX", "AF"]}"#;
        viewer.add(picked, VCF.as_bytes()).unwrap();
        assert_eq!(viewer.card_at(10.0, 100.0), None);
        viewer.page(false, estimate);
        let top = |track: usize| viewer.lanes[track].0 + 2.0;
        let gene = viewer.card_at(10.0, top(0)).unwrap();
        assert_eq!(gene.title, "BRCA1-201");
        assert_eq!(gene.locus, "chr17:1,003-1,012");
        assert_eq!(gene.lines, ["10 bp · reverse strand"]);
        let site = viewer.card_at(9.0, top(1)).unwrap();
        assert_eq!(site.title, "rs1");
        assert_eq!(site.locus, "chr17:1,005-1,005");
        assert_eq!(site.lines, ["A > G"]);
        assert_eq!(
            pairs(&site),
            [
                ("Filter", "PASS"),
                ("Allele frequency", "0.5"),
                ("Impact of the change", "HIGH"),
            ]
        );
        let site = viewer.card_at(9.0, top(2)).unwrap();
        assert_eq!(
            pairs(&site),
            [
                ("Impact of the change", "HIGH"),
                ("Allele frequency", "0.5")
            ]
        );
        assert_eq!(viewer.card_at(300.0, top(1)), None);
        assert_eq!(viewer.card_at(9.0, 0.0), None);
    }

    /// A site and three breakends. The first two join each other, and the third goes to chr2.
    const BREAKENDS: &str = "##fileformat=VCFv4.2\n\
        ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
        chr17\t1005\trs1\tA\tG\t.\tPASS\t.\n\
        chr17\t1020\tbnd_1\tA\tA[chr17:1150[\t.\tPASS\tSVTYPE=BND\n\
        chr17\t1100\tbnd_3\tG\tG]chr2:500]\t.\tPASS\tSVTYPE=BND\n\
        chr17\t1150\tbnd_2\tC\t]chr17:1020]C\t.\tPASS\tSVTYPE=BND\n";

    /// A VCF track with breakends has the lane of their arcs above its sites, as in the app. Two
    /// breakends that join each other give one arc, and a breakend to another contig gives a
    /// stub. The ends of an arc and the stubs give the cards of their breakends.
    #[test]
    fn breakends_draw_arcs_above_the_sites() {
        let mut viewer = viewer();
        viewer
            .add(r#"{"name": "calls.vcf"}"#, BREAKENDS.as_bytes())
            .unwrap();
        assert_eq!(lane_height(&mut viewer), BREAKEND_HEIGHT + SITE_HEIGHT);
        let (_, Body::Scene(primitives)) = viewer.lane(&viewer.tracks[0], None) else {
            panic!("a VCF track draws a scene");
        };
        let arcs = primitives
            .iter()
            .filter(|primitive| matches!(primitive, Primitive::Arc { .. }))
            .count();
        assert_eq!(arcs, 1);
        let top = viewer.lanes[0].0;
        let arc = viewer.card_at(39.0, top + BREAKEND_HEIGHT - 1.0).unwrap();
        assert_eq!(arc.title, "bnd_1");
        assert_eq!(arc.lines, ["Breakend · other end chr17:1,150"]);
        let stub = viewer.card_at(199.0, top + BREAKEND_HEIGHT - 8.0).unwrap();
        assert_eq!(stub.title, "bnd_3");
        assert_eq!(stub.lines, ["Breakend · other end chr2:500"]);
        let site = viewer.card_at(9.0, top + BREAKEND_HEIGHT + 2.0).unwrap();
        assert_eq!(site.title, "rs1");
        assert_eq!(viewer.card_at(9.0, top + 2.0), None);
    }

    /// The calls of three samples at two sites.
    const SAMPLES: &str = "##fileformat=VCFv4.2\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA1\tNA2\tNA3\n\
        chr17\t1005\tv1\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1\t0/0\n\
        chr17\t1009\tv2\tA\tT\t.\tPASS\t.\tGT\t./.\t0/1\t0/1\n";

    /// A VCF track with samples has a row for the calls of each sample, as in the app. The mode
    /// sets the height of the rows, and the card of a row shows the call of its sample.
    #[test]
    fn variant_tracks_show_a_row_for_the_calls_of_each_sample() {
        let mut calls = viewer();
        calls
            .add(r#"{"name": "calls.vcf"}"#, SAMPLES.as_bytes())
            .unwrap();
        let (shape, _) = calls.lane(&calls.tracks[0], None);
        assert_eq!((shape.height, shape.rows), (SITE_HEIGHT + 31.0, 3));
        let paints = site_paints(&calls, 0);
        assert_eq!(paints.len(), 7, "{paints:?}");
        assert!(paints.contains(&Paint::HomRef), "{paints:?}");
        calls.page(false, estimate);
        let top = calls.lanes[0].0;
        let row = |index: f32| top + SITE_HEIGHT + 1.0 + index * 10.0 + 5.0;
        let card = calls.card_at(9.0, row(1.0)).unwrap();
        assert_eq!(card.title, "v1");
        assert_eq!(card.lines, ["A > G", "NA2 · homozygous alternate"]);
        let card = calls.card_at(17.0, row(0.0)).unwrap();
        assert_eq!(card.lines, ["A > T", "NA1 · no call"]);
        let site = calls.card_at(9.0, top + 2.0).unwrap();
        assert_eq!(site.lines, ["A > G"]);
        for (mode, height) in [("squished", SITE_HEIGHT + 10.0), ("collapsed", SITE_HEIGHT)] {
            let mut moded = viewer();
            let options = format!(r#"{{"name": "calls.vcf", "mode": "{mode}"}}"#);
            moded.add(&options, SAMPLES.as_bytes()).unwrap();
            let (shape, _) = moded.lane(&moded.tracks[0], None);
            assert_eq!(shape.height, height, "{mode}");
        }
    }

    /// A sample table with the population and the age of each sample.
    const TABLE: &str = "sample\tpop\tage\nNA1\tEUR\t30\nNA2\tAFR\t40\nNA3\tEUR\t20\n";

    /// A sample table puts the rows of the samples of a VCF track in groups, sorts them and
    /// colors them, as in the app. The card of a site gives the allele frequency of each group,
    /// and the card of a row gives the fields of its sample first.
    #[test]
    fn sample_tables_group_sort_and_color_the_rows_of_samples() {
        let mut calls = viewer();
        calls
            .samples(r#"{"name": "groups.tsv"}"#, TABLE.as_bytes())
            .unwrap();
        let options = r#"{"name": "calls.vcf", "groupSamples": "pop", "sortSamples": "age",
            "colorSamples": "pop"}"#;
        calls.add(options, SAMPLES.as_bytes()).unwrap();
        let track = &calls.tracks[0];
        let labels: Vec<&str> = track
            .rows
            .groups
            .iter()
            .map(|(_, label)| label.as_str())
            .collect();
        assert_eq!(labels, ["AFR · 1 sample", "EUR · 2 samples"]);
        assert_eq!(track.rows.members, [[1], [2], [0]]);
        assert_eq!(track.rows.strip.len(), 3);
        let (shape, _) = calls.lane(track, None);
        assert_eq!(shape.height, SITE_HEIGHT + 1.0 + 2.0 * GROUP_GAP + 30.0);
        calls.page(false, estimate);
        let top = calls.lanes[0].0;
        let site = calls.card_at(9.0, top + 2.0).unwrap();
        assert_eq!(
            site.lines,
            [
                "A > G",
                "AFR · AF 1 · 2 alleles",
                "EUR · AF 0.25 · 4 alleles"
            ]
        );
        let first = top + SITE_HEIGHT + 1.0 + GROUP_GAP + 5.0;
        let row = calls.card_at(9.0, first).unwrap();
        assert_eq!(row.lines, ["A > G", "NA2 · homozygous alternate"]);
        assert_eq!(pairs(&row)[..2], [("pop", "AFR"), ("age", "40")]);
        let page = r#"{"reference": {"name": "chr17", "start": 1001, "sequence": "ACGT"},
            "samples": {"name": "groups.tsv", "path": "groups.tsv"},
            "tracks": [{"name": "calls.vcf", "path": "calls.vcf", "groupSamples": "pop"}]}"#;
        let read = |name: &str| match name {
            "groups.tsv" => Ok(TABLE.as_bytes().to_vec()),
            _ => Ok(SAMPLES.as_bytes().to_vec()),
        };
        let paged = Viewer::from_page(page, &read).unwrap();
        assert_eq!(paged.tracks[0].rows.groups.len(), 2);
    }

    #[test]
    fn sample_choices_need_a_sample_table_with_their_fields() {
        let mut plain = viewer();
        let error = plain
            .add(r#"{"name": "a.vcf", "colorSamples": "pop"}"#, b"")
            .err()
            .unwrap_or_default();
        assert_eq!(
            error,
            "The colorSamples of a track needs a sample table in the options."
        );
        plain
            .samples(r#"{"name": "groups.tsv"}"#, TABLE.as_bytes())
            .unwrap();
        for (options, fault) in [
            (
                r#"{"name": "a.bed", "groupSamples": "pop"}"#,
                "Only VCF tracks take groupSamples.",
            ),
            (
                r#"{"name": "a.vcf", "groupSamples": 3}"#,
                "The groupSamples of a track must be the name of a field of the sample table.",
            ),
            (
                r#"{"name": "a.vcf", "sortSamples": "height"}"#,
                "The sample table has no field \"height\". Its fields are pop and age.",
            ),
        ] {
            assert_eq!(plain.add(options, b"").err().unwrap_or_default(), fault);
        }
        let error = plain
            .samples(r#"{"name": "groups.tsv"}"#, &[0x1F, 0x8B, 0])
            .err()
            .unwrap_or_default();
        assert!(
            error.starts_with("The gzip data cannot be read."),
            "{error}"
        );
    }

    /// The calls of a child, NA1, and its parents at two sites. The child has a new allele at the
    /// second site.
    const FAMILY: &str = "##fileformat=VCFv4.2\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA1\tNA2\tNA3\n\
        chr17\t1005\tv1\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1\t0/0\n\
        chr17\t1009\tv2\tA\tT\t.\tPASS\t.\tGT\t0/1\t0/0\t0/0\n";

    /// A sample table that names the parents of NA1.
    const PARENTS: &str = "sample\tFather\tMother\nNA1\tNA2\tNA3\nNA2\t\t\nNA3\t\t\n";

    /// The parents in a sample table give the trios of a VCF track, as in the app. A frame shows
    /// around a call that the parents cannot give, the cards show the inheritance, and a filter
    /// can keep the de novo variants.
    #[test]
    fn sample_tables_with_parents_check_the_calls_of_children() {
        let mut family = viewer();
        family
            .samples(r#"{"name": "family.tsv"}"#, PARENTS.as_bytes())
            .unwrap();
        family
            .add(r#"{"name": "family.vcf"}"#, FAMILY.as_bytes())
            .unwrap();
        let paints = site_paints(&family, 0);
        let frames = paints.iter().filter(|paint| **paint == Paint::Text).count();
        assert_eq!(frames, 4, "{paints:?}");
        family.page(false, estimate);
        let top = family.lanes[0].0;
        let site = family.card_at(17.0, top + 2.0).unwrap();
        let found = pairs(&site);
        assert!(
            found.contains(&("Inheritance", "Mendelian error, De novo")),
            "{found:?}"
        );
        let child = family.card_at(17.0, top + SITE_HEIGHT + 6.0).unwrap();
        assert_eq!(
            child.lines[2],
            "De novo: father homozygous reference, mother homozygous reference"
        );
        let mut kept = viewer();
        kept.samples(r#"{"name": "family.tsv"}"#, PARENTS.as_bytes())
            .unwrap();
        let options = r#"{"name": "family.vcf", "keep": "Inheritance: De novo"}"#;
        kept.add(options, FAMILY.as_bytes()).unwrap();
        assert_eq!(shown(&kept), ["v2"]);
    }

    #[test]
    fn only_vcf_tracks_name_fields() {
        let mut viewer = viewer();
        for (options, error) in [
            (
                r#"{"name": "a.bed", "fields": ["AF"]}"#,
                "Only VCF tracks take fields.",
            ),
            (
                r#"{"name": "a.vcf", "fields": "AF"}"#,
                "The fields of a track must be a list of INFO keys.",
            ),
            (
                r#"{"name": "a.vcf", "fields": ["AF", 1]}"#,
                "The fields of a track must be a list of INFO keys.",
            ),
        ] {
            assert_eq!(viewer.add(options, b"").err().unwrap_or_default(), error);
        }
    }

    /// The paints of the sites in the lane of a track.
    fn site_paints(viewer: &Viewer, track: usize) -> Vec<Paint> {
        let (_, body) = viewer.lane(&viewer.tracks[track], None);
        let Body::Scene(primitives) = body else {
            return Vec::new();
        };
        primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Rect { paint, .. } => Some(*paint),
                _ => None,
            })
            .collect()
    }

    /// A VCF track can color its sites by the values of an INFO key. A table names the hues of
    /// some values. Without one, the most common values take the colors of sample values.
    #[test]
    fn an_info_key_can_color_the_sites() {
        let vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
            chr17\t1005\trs1\tA\tG\t.\tPASS\tIMPACT=HIGH\n\
            chr17\t1010\trs2\tA\tG\t.\tPASS\tDP=3;IMPACT=LOW\n\
            chr17\t1015\trs3\tA\tG\t.\tq10\tIMPACT=LOW\n\
            chr17\t1020\trs4\tA\tG\t.\tPASS\tIMPACT=.\n";
        let mut viewer = viewer();
        let table =
            r#"{"name": "a.vcf", "colorBy": "IMPACT", "colorTable": {"HIGH": "vermillion"}}"#;
        viewer.add(table, vcf.as_bytes()).unwrap();
        viewer
            .add(r#"{"name": "b.vcf", "colorBy": "IMPACT"}"#, vcf.as_bytes())
            .unwrap();
        viewer.add(r#"{"name": "c.vcf"}"#, vcf.as_bytes()).unwrap();
        let value = |place, shade| Paint::Value(place, shade);
        assert_eq!(
            site_paints(&viewer, 0),
            [
                value(Some(3), Shade::Full),
                value(None, Shade::Full),
                value(None, Shade::Faded),
                value(None, Shade::Full),
            ]
        );
        assert_eq!(
            site_paints(&viewer, 1),
            [
                value(Some(1), Shade::Full),
                value(Some(0), Shade::Full),
                value(Some(0), Shade::Faded),
                value(None, Shade::Full),
            ]
        );
        assert!(
            site_paints(&viewer, 2)
                .iter()
                .all(|paint| matches!(paint, Paint::Allele(..)))
        );
    }

    #[test]
    fn colors_by_a_key_need_a_vcf_track_and_known_hues() {
        let mut viewer = viewer();
        for (options, error) in [
            (
                r#"{"name": "a.bed", "colorBy": "IMPACT"}"#,
                "Only VCF tracks take colorBy.",
            ),
            (
                r#"{"name": "a.vcf", "colorTable": {"HIGH": "blue"}}"#,
                "A colorTable needs a colorBy.",
            ),
            (
                r#"{"name": "a.vcf", "colorBy": 1}"#,
                "The colorBy of a track must be an INFO key.",
            ),
            (
                r#"{"name": "a.vcf", "colorBy": "IMPACT", "colorTable": ["HIGH"]}"#,
                "The colorTable of a track must give a color for each value.",
            ),
            (
                r#"{"name": "a.vcf", "colorBy": "IMPACT", "colorTable": {"HIGH": "red"}}"#,
                "\"red\" is not a color. The colors are blue, green, orange, vermillion and purple.",
            ),
        ] {
            assert_eq!(viewer.add(options, b"").err().unwrap_or_default(), error);
        }
    }

    /// A page with views starts at the first view, also with a locus in its options. A view
    /// without a locus, or with a locus off the reference, is a fault.
    #[test]
    fn pages_with_views_start_at_the_first_view() {
        let options = r#"{"reference": {"name": "chr17", "start": 1001,
            "sequence": "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"}, "width": 400,
            "locus": "chr17:1,001-1,020",
            "views": [{"locus": "chr17:1,011-1,030", "caption": "The middle"},
                {"locus": "chr17:1,021-1,040"}]}"#;
        let viewer = Viewer::open(options).unwrap();
        assert_eq!(viewer.locus(), "chr17:1,011-1,030");
        let fault = |text: &str| Viewer::open(text).err().unwrap_or_default();
        let wrong = options.replace("chr17:1,021-1,040", "chr9:1-20");
        let found = fault(&wrong);
        assert_eq!(
            found,
            "The locus of view 2 is wrong. The reference has only chr17."
        );
        let missing = options.replace(r#"{"locus": "chr17:1,021-1,040"}"#, "{}");
        assert_eq!(fault(&missing), "View 2 has no locus.");
        let number = options.replace(r#""views": ["#, r#""views": 3, "other": ["#);
        assert_eq!(fault(&number), "The views of the options must be a list.");
    }

    #[test]
    fn the_viewer_shows_each_of_its_types() {
        let bam = bam_data(&[(1, read("r1", 1_008))]);
        let cut = signals::write("chr17", &[]);
        let samples: [(&str, &[u8]); 9] = [
            ("bed", b"chr17\t1010\t1150\tBRCA1-201\t0\t-\n"),
            (
                "gff3",
                b"chr17\tsrc\tgene\t1011\t1150\t.\t-\t.\tID=g1;Name=BRCA1\n",
            ),
            (
                "gtf",
                b"chr17\tsrc\texon\t1011\t1150\t.\t-\t.\tgene_id \"g1\"; transcript_id \"t1\";\n",
            ),
            ("vcf", VCF.as_bytes()),
            ("bam", &bam),
            ("bigwig", &cut),
            ("bedgraph", SIGNAL.as_bytes()),
            ("hic", b"#genie contacts\t10\tcounts\tKR\n101\t2\t9\n"),
            ("bedpe", b"chr17\t1010\t1020\tchr17\t1050\t1060\n"),
        ];
        assert_eq!(samples.map(|(kind, _)| kind), TYPES);
        for (kind, bytes) in samples {
            let mut viewer = viewer();
            let options = format!(r#"{{"name": "a.{kind}"}}"#);
            viewer.add(&options, bytes).unwrap();
        }
    }

    /// The options of a BAM track with the data of its reads, and its counts as a data URL.
    fn with_counts(counts: &[u8]) -> String {
        let url = format!("data:;base64,{}", genie_render::svg::base64(counts));
        format!(r#"{{"name": "a.bam", "coverage": "{url}"}}"#)
    }

    /// The words of the cards of a BAM track at points of its lane.
    fn read_cards(viewer: &mut Viewer, points: &[(f32, f32)]) -> Vec<Option<(String, String)>> {
        viewer.picture(false, estimate);
        let top = viewer.lanes[0].0;
        points
            .iter()
            .map(|&(x, y)| {
                let card = viewer.card_at(x, top + y)?;
                Some((card.title, card.locus))
            })
            .collect()
    }

    /// A BAM track shows the coverage and the reads under it, as the app does. The card of a read
    /// has the words of the app, and the coverage has no card.
    #[test]
    fn bam_tracks_show_the_coverage_and_the_reads() {
        let mut first = read("r1", 1_008);
        first.flags = PAIRED | FIRST | MATE_REVERSE;
        first.mate = Some(Mate {
            contig: 1,
            start: 1_012,
            insert: 8,
        });
        let mut other = read("r2", 1_008);
        other.flags = PAIRED | SECOND | MATE_UNMAPPED;
        let hidden = Alignment {
            flags: DUPLICATE,
            ..read("dup", 1_008)
        };
        let reads = [(1, first), (1, other), (1, hidden), (0, read("far", 1_008))];
        let mut viewer = viewer();
        viewer
            .add(r#"{"name": "a.bam"}"#, &bam_data(&reads))
            .unwrap();
        // Two reads in two rows of 10 pixels, under the coverage of 36 pixels and a line.
        assert_eq!(lane_height(&mut viewer), 36.0 + 1.0 + 20.0);
        let page = viewer.page(false, estimate);
        assert!(page.contains(">0-2<"), "{page}");
        // The view has 2 pixels for each base from position 1,000.
        let cards = read_cards(&mut viewer, &[(17.0, 40.0), (17.0, 50.0), (17.0, 20.0)]);
        let locus = "chr17:1,009-1,012".to_owned();
        assert_eq!(
            cards,
            [
                Some(("r1".to_owned(), locus.clone())),
                Some(("r2".to_owned(), locus)),
                None
            ]
        );
        let top = viewer.lanes[0].0;
        let card = viewer.card_at(17.0, top + 40.0).unwrap();
        let lines = [
            "4 bp · forward strand · MAPQ 60",
            "CIGAR 4M",
            "Mate chr17:1,013 · insert 8 · FR · first",
        ];
        assert_eq!(card.lines, lines);
        assert_eq!(pairs(&card), [("MAPQ", "60"), ("Insert size", "8")]);
        let card = viewer.card_at(17.0, top + 50.0).unwrap();
        assert_eq!(card.lines[2], "Mate unmapped");
        let menu = viewer.menu(0).unwrap();
        let words = ["Expanded *", "Squished", "Collapsed", "-", "Consensus"];
        assert_eq!(menu_words(&menu), words);
        assert_eq!(viewer.field_menu(0, "MAPQ", "60", false), None);
        viewer.act(0, Act::Mode(Mode::Collapsed)).unwrap();
        assert_eq!(lane_height(&mut viewer), 36.0);
        assert_eq!(read_cards(&mut viewer, &[(17.0, 40.0)]), [None]);
    }

    /// Three reads of haplotype 1 with T at base 1,010, and three of haplotype 2 with the bases of
    /// the reference. A last read has no haplotype.
    fn phased() -> Vec<u8> {
        let mut reads = Vec::new();
        for at in 0..3 {
            for (phase, second) in [(2, b'C'), (1, b'T')] {
                let mut one = read(&format!("h{phase}-{at}"), 1_008);
                one.bases[1] = second;
                one.tags.phase = Some(phase);
                reads.push((1, one));
            }
        }
        reads.push((1, read("plain", 1_008)));
        bam_data(&reads)
    }

    /// The menu puts the reads in groups by haplotype and shows the consensus in lanes under the
    /// coverage, as in the app.
    #[test]
    fn read_tracks_show_haplotypes_and_their_consensus() {
        let mut viewer = viewer();
        viewer.add(r#"{"name": "a.bam"}"#, &phased()).unwrap();
        assert_eq!(lane_height(&mut viewer), 36.0 + 1.0 + 70.0);
        let mut words = vec!["Expanded *", "Squished", "Collapsed", "-"];
        words.extend(["Group by phase", "Consensus"]);
        assert_eq!(menu_words(&viewer.menu(0).unwrap()), words);
        // Four of the seven reads have the base of the reference.
        viewer.act(0, Act::Consensus).unwrap();
        assert_eq!(lane_height(&mut viewer), 36.0 + 1.0 + 17.0 + 70.0);
        let top = viewer.lanes[0].0;
        let card = viewer.card_at(19.0, top + 45.0).unwrap();
        assert_eq!(card.title, "Consensus");
        let lines = ["C, as in the reference · 4 of 7 reads", "C 4 · T 3"];
        assert_eq!(card.lines, lines);
        // Three groups with names of 14 pixels are under the lanes of two haplotypes.
        viewer.act(0, Act::Phase).unwrap();
        assert_eq!(
            lane_height(&mut viewer),
            36.0 + 1.0 + 34.0 + 3.0 * 14.0 + 70.0
        );
        let points = [(19.0, 45.0), (19.0, 62.0), (19.0, 90.0), (19.0, 134.0)];
        let base = "chr17:1,010-1,010".to_owned();
        let locus = "chr17:1,009-1,012".to_owned();
        assert_eq!(
            read_cards(&mut viewer, &points),
            [
                Some(("Consensus · Haplotype 1".to_owned(), base.clone())),
                Some(("Consensus · Haplotype 2".to_owned(), base)),
                Some(("h1-0".to_owned(), locus.clone())),
                Some(("h2-0".to_owned(), locus)),
            ]
        );
        let card = viewer.card_at(19.0, top + 45.0).unwrap();
        assert_eq!(card.lines, ["C > T · 3 of 3 reads"]);
        let page = viewer.page(false, estimate);
        for text in [
            "Haplotype 1",
            "Haplotype 2",
            "No haplotype",
            "Consensus · Haplotype 1",
        ] {
            assert!(page.contains(&format!(">{text}<")), "{text}\n{page}");
        }
        viewer.act(0, Act::Mode(Mode::Collapsed)).unwrap();
        assert_eq!(lane_height(&mut viewer), 36.0 + 1.0 + 34.0);
        assert!(read_cards(&mut viewer, &points[..1])[0].is_some());
    }

    /// The options of a page can group the reads and show the consensus at the start.
    #[test]
    fn options_group_reads_and_show_their_consensus() {
        let mut viewer = viewer();
        let options = r#"{"name": "a.bam", "group": "phase", "consensus": true}"#;
        viewer.add(options, &phased()).unwrap();
        let words = menu_words(&viewer.menu(0).unwrap());
        assert_eq!(words[4..], ["Group by phase *", "Consensus *"]);
        assert_eq!(
            lane_height(&mut viewer),
            36.0 + 1.0 + 34.0 + 3.0 * 14.0 + 70.0
        );
        // The item that ends the groups shows also when no read has a haplotype.
        let plain = bam_data(&[(1, read("r1", 1_008))]);
        viewer.add(options, &plain).unwrap();
        let words = menu_words(&viewer.menu(1).unwrap());
        assert_eq!(words[4], "Group by phase *");
        for (options, fault) in [
            (
                r#"{"name": "a.bed", "group": "phase"}"#,
                "Only BAM and CRAM tracks take group.",
            ),
            (
                r#"{"name": "a.bw", "consensus": true}"#,
                "Only BAM and CRAM tracks take consensus.",
            ),
            (
                r#"{"name": "a.bam", "group": "strand"}"#,
                "\"strand\" is not a group. The only group is phase.",
            ),
            (
                r#"{"name": "a.bam", "consensus": 1}"#,
                "The consensus of a track must be true or false.",
            ),
        ] {
            let error = viewer.add(options, &plain).err();
            assert_eq!(error.as_deref(), Some(fault), "{options}");
        }
    }

    /// A BAM track keeps up to 100 of the reads that start in each window of 50 bases, as IGV and
    /// the app do. A line under the coverage marks the windows where reads were left out, and its
    /// cards count them.
    #[test]
    fn bam_tracks_keep_up_to_100_reads_in_each_window() {
        let reads: Vec<(usize, Alignment)> = (0..150)
            .map(|index| (1, read(&format!("r{index}"), 1_008)))
            .collect();
        let mut viewer = viewer();
        viewer
            .add(r#"{"name": "a.bam"}"#, &bam_data(&reads))
            .unwrap();
        // The 100 reads in 100 rows of 10 pixels are under the coverage and the line.
        assert_eq!(lane_height(&mut viewer), 36.0 + 4.0 + 1.0 + 100.0 * 10.0);
        let page = viewer.page(false, estimate);
        assert!(page.contains(">0-150<"), "{page}");
        let cards = read_cards(&mut viewer, &[(17.0, 38.0), (150.0, 38.0)]);
        let left = (
            "50 reads left out".to_owned(),
            "chr17:1,001-1,050".to_owned(),
        );
        assert_eq!(cards, [Some(left), None]);
        let top = viewer.lanes[0].0;
        let card = viewer.card_at(17.0, top + 38.0).unwrap();
        let line = "Where the reads are deep, the page shows a part of the reads that start in each \
             window of 50 bp.";
        assert_eq!(card.lines, [line]);
    }

    /// The page shows all the reads of a cut of genie, which left out the reads that the app
    /// left out. Here a window has more than 100 of them.
    #[test]
    fn pages_show_all_the_reads_of_a_cut() {
        let reads: Vec<(usize, Alignment)> = (0..150)
            .map(|index| (1, read(&format!("r{index}"), 1_008)))
            .collect();
        let mut depth = Coverage::new(Region::new(1_000, 1_100).unwrap());
        for (_, alignment) in &reads {
            depth.add(alignment);
        }
        let options = with_counts(&counts::write(&depth, &[]));
        let mut viewer = viewer();
        viewer.add(&options, &bam_data(&reads)).unwrap();
        // 150 rows are too many to expand, so they are squished rows of 3 pixels.
        assert_eq!(lane_height(&mut viewer), 36.0 + 1.0 + 150.0 * 3.0);
    }

    /// The counts of a cut of genie-cli give the depth of all the reads and the windows where the
    /// cut left reads out. The reads of the cut are the reads that the app showed.
    #[test]
    fn coverage_options_give_the_depth_of_all_the_reads_of_a_cut() {
        let kept = Alignment {
            flags: DUPLICATE,
            ..read("shown", 1_008)
        };
        let mut depth = Coverage::new(Region::new(1_000, 1_100).unwrap());
        for _ in 0..7 {
            depth.add(&read("any", 1_008));
        }
        let window = Region::new(1_000, 1_050).unwrap();
        let options = with_counts(&counts::write(&depth, &[(window, 20)]));
        let mut viewer = viewer();
        viewer.add(&options, &bam_data(&[(1, kept)])).unwrap();
        let page = viewer.page(false, estimate);
        assert!(page.contains(">0-7<"), "{page}");
        let cards = read_cards(&mut viewer, &[(17.0, 38.0), (17.0, 45.0)]);
        let locus = "chr17:1,009-1,012".to_owned();
        let left = (
            "20 reads left out".to_owned(),
            "chr17:1,001-1,050".to_owned(),
        );
        assert_eq!(cards, [Some(left), Some(("shown".to_owned(), locus))]);
        let faults = [
            (
                r#"{"name": "a.bed", "coverage": "data:,"}"#,
                "Only BAM tracks take coverage.",
            ),
            (
                r#"{"name": "a.bam", "coverage": 7}"#,
                "The coverage of a track must be a data URL.",
            ),
            (
                r#"{"name": "a.bam", "coverage": "data:,GNC"}"#,
                "The coverage of the track cannot be read. The file is not compressed with gzip.",
            ),
            (
                r#"{"name": "a.bam", "least": "MAPQ: 20"}"#,
                "Only BED, BEDPE and VCF tracks take least.",
            ),
        ];
        for (options, fault) in faults {
            let error = viewer.add(options, &bam_data(&[])).err();
            assert_eq!(error.as_deref(), Some(fault), "{options}");
        }
    }

    /// The values of three stretches of 50 bases. The third is negative, after a gap.
    const SIGNAL: &str = "track type=bedGraph\nchr17\t1000\t1050\t2\nchr17\t1050\t1100\t4\n\
        chr17\t1150\t1200\t-1\nchr1\t1000\t1200\t90\n";

    /// The bars of the means in the lane of a track. Each has its left edge, top, width and height
    /// in tenths of a pixel.
    fn bars(viewer: &Viewer, track: usize) -> Vec<[i32; 4]> {
        let (_, body) = viewer.lane(&viewer.tracks[track], viewer.shared_range());
        let Body::Scene(primitives) = body else {
            return Vec::new();
        };
        let bar = |primitive: &Primitive| match primitive {
            Primitive::Rect {
                x,
                y,
                width,
                height,
                paint: Paint::Hue(_),
            } => Some([*x, *y, *width, *height].map(|side| (side * 10.0).round() as i32)),
            _ => None,
        };
        primitives.iter().filter_map(bar).collect()
    }

    /// The range that a page shows in the lane of a track, such as "0-4".
    fn range_text(viewer: &Viewer, track: usize) -> Option<String> {
        let (_, body) = viewer.lane(&viewer.tracks[track], viewer.shared_range());
        let Body::Scene(primitives) = body else {
            return None;
        };
        primitives.iter().find_map(|primitive| match primitive {
            Primitive::Label { content, .. } => Some(content.to_string()),
            _ => None,
        })
    }

    /// A signal track shows its values as bars, in the range of the values in view, as the app
    /// does. Text of a bedGraph file and a cut of genie give the same lane. The card of a bar has
    /// its value.
    #[test]
    fn signal_tracks_show_the_values_in_view() {
        let part = Region::between(1_000, 1_200);
        let values = data::bedgraph_signal(SIGNAL, "chr17", part).unwrap();
        let cut = signals::write("17", &values);
        let packed = gzip::compress(SIGNAL.as_bytes());
        let tracks: [(&str, &[u8]); 5] = [
            (r#"{"name": "a.bedGraph"}"#, SIGNAL.as_bytes()),
            (r#"{"name": "a.bdg.gz"}"#, &packed),
            (
                r#"{"name": "a.txt", "type": "bedGraph"}"#,
                SIGNAL.as_bytes(),
            ),
            (r#"{"name": "a.bw"}"#, &cut),
            (r#"{"name": "a.txt", "type": "bigWig"}"#, &cut),
        ];
        for (options, bytes) in tracks {
            let mut viewer = viewer();
            viewer.add(options, bytes).unwrap();
            assert_eq!(lane_height(&mut viewer), 48.0, "{options}");
            // The range of 5 has 47 pixels, and the view has 2 pixels for each base.
            let expected = [
                [0, 188, 1_000, 188],
                [1_000, 0, 1_000, 376],
                [3_000, 376, 1_000, 94],
            ];
            assert_eq!(bars(&viewer, 0), expected, "{options}");
            assert_eq!(range_text(&viewer, 0).as_deref(), Some("-1 to 4"));
            let top = viewer.lanes[0].0;
            let card = viewer.card_at(50.0, top + 40.0).unwrap();
            assert_eq!(
                (&*card.title, &*card.locus),
                ("Value 2", "chr17:1,001-1,050")
            );
            assert_eq!((card.lines, card.fields), (Vec::new(), Vec::new()));
            assert_eq!(viewer.card_at(250.0, top + 40.0), None);
            viewer.goto("chr17:1,051-1,100").unwrap();
            assert_eq!(range_text(&viewer, 0).as_deref(), Some("0-4"));
            viewer.goto("chr17:1,101-1,150").unwrap();
            assert_eq!(range_text(&viewer, 0), None, "no values are in view");
        }
    }

    /// A pixel with more than one value has a bar for their mean and a paler one for the highest.
    /// Its card gives the mean, the lowest and the highest value.
    /// A page of 40 kb at 100 kb without a sequence, with a map of bins of 5 kb and two links.
    fn wide_page(track: &str) -> Result<Viewer, String> {
        let options = r#"{"reference": {"name": "chr1", "start": 100001, "length": 40000}}"#;
        let mut viewer = Viewer::open(options)?;
        let map = ContactMap {
            bin: 5_000,
            contacts: vec![(20, 20, 40.0), (21, 24, 8.0), (27, 27, 30.0)],
            ratio: false,
        };
        let cut = genie_formats::contacts::write(&map, "KR");
        viewer.add(track, &cut)?;
        let links = "#c1\ts1\te1\tc2\ts2\te2\tname\tscore\tst1\tst2\tcolor\tFDR\n\
                     chr1\t105000\t110000\tchr1\t125000\t130000\tloop\t9\t.\t.\t.\t0.01\n\
                     chr1\t100000\t101000\tchr1\t139000\t140000\t.\t2\t.\t.\t255,0,0\t0.5\n";
        viewer.add(r#"{"name": "loops.bedpe"}"#, links.as_bytes())?;
        viewer.page(false, estimate);
        Ok(viewer)
    }

    /// The first card of a track that some points of its lane give, with the title and the lines.
    fn first_card(viewer: &Viewer, track: usize, title: &str) -> Option<Card> {
        let (top, height) = viewer.lanes[track];
        let points = (0..height as u32).flat_map(|y| (0..800).step_by(4).map(move |x| (x, y)));
        points
            .filter_map(|(x, y)| viewer.card_at(x as f32, top + y as f32 + 0.5))
            .find(|card| card.title == title && card.lines[0] != "Bins 1-5,000 and 1-5,000")
    }

    #[test]
    fn hic_tracks_show_the_contacts_of_a_cut() {
        let viewer = wide_page(r#"{"name": "map.mcool"}"#).unwrap();
        assert!((viewer.lanes[0].1 - genie_render::contacts::HEIGHT).abs() < 0.01);
        // The bin 20 is the first eighth of the page, and its contact with itself is at the bottom.
        let (top, height) = viewer.lanes[0];
        let card = viewer.card_at(50.0, top + height - 2.0).unwrap();
        assert_eq!((card.title.as_str(), card.track), ("Contact", 0));
        assert_eq!(card.locus, "chr1:100,001-105,000");
        assert_eq!(card.lines[2..], ["Contacts 40", "Normalization KR"]);
        assert!(viewer.menu(0).is_none(), "a map has nothing to choose");
        let typed = wide_page(r#"{"type": "hic", "range": [0, 10], "height": 90}"#).unwrap();
        assert!((typed.lanes[0].1 - 90.0).abs() < 0.01);
    }

    /// The keys go through the items of a track in view from left to right. Each item has the card
    /// that a click on it gives.
    #[test]
    fn items_of_a_track_come_in_order_with_their_cards() {
        let genes = b"chr17\t1150\t1190\tlate\t0\t+\nchr17\t1010\t1100\tearly\t0\t-\n";
        let mut viewer = viewer();
        viewer.add(r#"{"name": "genes.bed"}"#, genes).unwrap();
        viewer
            .add(r#"{"name": "calls.vcf"}"#, VCF.as_bytes())
            .unwrap();
        let reads = bam_data(&[(1, read("r1", 1_008))]);
        viewer.add(r#"{"name": "reads.bam"}"#, &reads).unwrap();
        viewer
            .add(r#"{"name": "depth.bedgraph"}"#, SIGNAL.as_bytes())
            .unwrap();
        assert!(viewer.item(0, 0).is_none(), "the page is not drawn");
        viewer.page(false, estimate);
        let titles = |viewer: &Viewer, track| -> Vec<String> {
            let items = (0..).map_while(|at| viewer.item(track, at));
            items.map(|item| item.card.title).collect()
        };
        assert_eq!(titles(&viewer, 0), ["early", "late"]);
        assert_eq!(titles(&viewer, 2), ["r1"]);
        assert_ne!(titles(&viewer, 1), [""; 0]);
        assert_eq!(titles(&viewer, 3), [""; 0], "a signal has no items");
        assert_eq!(titles(&viewer, 9), [""; 0]);
        for track in 0..3 {
            let item = viewer.item(track, 0).unwrap();
            let (top, height) = viewer.lanes[track];
            assert_eq!(
                (item.card.track, item.count),
                (track, titles(&viewer, track).len())
            );
            assert!(item.at.0 >= 0.0 && item.at.1 > top && item.at.1 <= top + height);
            // The same card shows at some point of the lane.
            let points = (0..height as u32).flat_map(|y| (0..800).map(move |x| (x, y)));
            let mut cards =
                points.filter_map(|(x, y)| viewer.card_at(x as f32, top + y as f32 + 0.5));
            assert!(cards.any(|card| card == item.card), "{:?}", item.card);
        }
        // An item that starts to the left of the view has its card at the left edge.
        viewer.goto("chr17:1,050-1,120").unwrap();
        viewer.page(false, estimate);
        let item = viewer.item(0, 0).unwrap();
        assert_eq!(
            (item.card.title.as_str(), item.at.0, item.count),
            ("early", 0.0, 1)
        );
        let names: Vec<&str> = viewer.names().map(|(name, _)| name).collect();
        assert_eq!(
            names,
            ["genes.bed", "calls.vcf", "reads.bam", "depth.bedgraph"]
        );
        for (place, (_, (left, top, width, height))) in viewer.names().enumerate() {
            assert_eq!(
                viewer.name_at(left + width / 2.0, top + height / 2.0),
                Some(place)
            );
        }
    }

    #[test]
    fn hic_tracks_need_a_cut() {
        let options = r#"{"reference": {"name": "chr1", "length": 100}}"#;
        let mut viewer = Viewer::open(options).unwrap();
        for bytes in [&b"HIC\0\x08\0\0\0"[..], b"chr1\t5\t9\n", b"\xff\xfe"] {
            let error = viewer.add(r#"{"name": "map.hic"}"#, bytes).unwrap_err();
            assert_eq!(error, genie_formats::contacts::NOT_A_CUT);
        }
        for (option, error) in [
            (
                "\"style\": \"line\"",
                "Only bigWig and bedGraph tracks take style.",
            ),
            (
                "\"mode\": \"squished\"",
                "Only BED, GFF3, GTF, VCF and BAM tracks take mode.",
            ),
        ] {
            let options = format!("{{\"name\": \"map.hic\", {option}}}");
            assert_eq!(viewer.add(&options, b"").unwrap_err(), error);
        }
        let error = viewer.add(r#"{"name": "genes.bed", "range": [0, 1]}"#, b"");
        assert_eq!(
            error.unwrap_err(),
            "Only bigWig, bedGraph and Hi-C tracks take range."
        );
    }

    #[test]
    fn bedpe_tracks_show_their_links_as_arcs() {
        let mut viewer = wide_page(r#"{"name": "map.hic"}"#).unwrap();
        let card = first_card(&viewer, 1, "loop").unwrap();
        assert_eq!(card.locus, "chr1:105,001-130,000");
        assert_eq!(
            card.lines,
            [
                "Ends 105,001-110,000 and 125,001-130,000",
                "Distance 20,000 bp",
                "Value 9"
            ]
        );
        assert_eq!(pairs(&card), [("FDR", "0.01")]);
        assert!(first_card(&viewer, 1, "Link").is_some());
        // A rule of the filter keeps the link whose field passes.
        let rule = genie_formats::fields::rule("most", "FDR: 0.1").unwrap();
        viewer.act(1, Act::Add(rule)).unwrap();
        viewer.page(false, estimate);
        assert!(first_card(&viewer, 1, "Link").is_none());
        assert!(first_card(&viewer, 1, "loop").is_some());
        assert!(
            menu_words(&viewer.menu(1).unwrap())
                .iter()
                .any(|words| words.contains("colors"))
        );
    }

    #[test]
    fn a_wide_reference_can_have_a_length_in_place_of_its_bases() {
        let viewer = wide_page(r#"{"name": "map.hic"}"#).unwrap();
        assert_eq!(viewer.reference().part(), Region::between(100_000, 140_000));
        assert_eq!(viewer.locus(), "chr1:100,001-140,000");
        for (reference, error) in [
            (
                r#"{"name": "chr1"}"#,
                "The reference has no sequence and no length.",
            ),
            (
                r#"{"name": "chr1", "length": 0}"#,
                "The length of the reference is not a number of bases.",
            ),
            (
                r#"{"name": "chr1", "length": "9"}"#,
                "The length of the reference is not a number of bases.",
            ),
        ] {
            let options = format!("{{\"reference\": {reference}}}");
            assert_eq!(Viewer::open(&options).err().as_deref(), Some(error));
        }
    }

    #[test]
    fn cards_of_signals_give_the_range_of_a_pixel_with_many_values() {
        let mut viewer = viewer();
        viewer.resize(100.0);
        viewer.goto("chr17:1,001-1,200").unwrap();
        let lines = "chr17\t1000\t1001\t2\nchr17\t1001\t1002\t4.5\n";
        viewer
            .add(r#"{"name": "a.bdg"}"#, lines.as_bytes())
            .unwrap();
        viewer.page(false, estimate);
        let card = viewer.card_at(0.5, viewer.lanes[0].0 + 5.0).unwrap();
        assert_eq!(card.title, "Mean 3.25");
        assert_eq!(card.lines, ["Min 2 · Max 4.5"]);
        assert_eq!(card.locus, "chr17:1,001-1,002");
    }

    /// The options of a signal track have the names of sessions. A fixed range comes before the
    /// range of the values, and tracks with a shared scale show the range of them all.
    #[test]
    fn signal_tracks_take_the_style_the_range_and_the_scale_of_their_options() {
        let high = "chr17\t1000\t1010\t90\n";
        let mut page = viewer();
        for (options, bytes) in [
            (r#"{"name": "a.bdg", "scale": "shared"}"#, SIGNAL),
            (r#"{"name": "b.bdg", "scale": "Shared"}"#, high),
            (r#"{"name": "c.bdg", "scale": "own"}"#, high),
            (r#"{"name": "d.bdg", "range": [-2, 10.5]}"#, high),
            (
                r#"{"name": "e.bdg", "range": [0, 5], "scale": "shared"}"#,
                "chr17\t1000\t1010\t120\n",
            ),
        ] {
            page.add(options, bytes.as_bytes()).unwrap();
        }
        let ranges: Vec<Option<String>> = (0..5).map(|track| range_text(&page, track)).collect();
        let ranges: Vec<&str> = ranges.iter().flatten().map(String::as_str).collect();
        // The values of a track with a fixed range count for the shared scale, as in the app.
        assert_eq!(
            ranges,
            ["-1 to 120", "-1 to 120", "0-90", "-2 to 10.5", "0-5"]
        );
        let mut line = viewer();
        let options = r#"{"name": "a.bdg", "style": "line", "height": 30, "color": "green"}"#;
        line.add(options, SIGNAL.as_bytes()).unwrap();
        assert_eq!(lane_height(&mut line), 30.0);
        let paints = site_paints(&line, 0);
        assert!(paints.contains(&Paint::Tint(Hue::Green)), "{paints:?}");
        assert!(
            bars(&line, 0).contains(&[1_000, 0, 1_000, 20]),
            "a line of 2 pixels"
        );
    }

    #[test]
    fn signal_options_need_a_signal_track_and_known_values() {
        let range =
            "The range of a track must be a list of two numbers, with the lower number first.";
        for (options, fault) in [
            (
                r#"{"name": "a.bed", "style": "line"}"#,
                "Only bigWig and bedGraph tracks take style.",
            ),
            (
                r#"{"name": "a.bam", "range": [0, 4]}"#,
                "Only bigWig, bedGraph and Hi-C tracks take range.",
            ),
            (
                r#"{"name": "a.vcf", "scale": "shared"}"#,
                "Only bigWig and bedGraph tracks take scale.",
            ),
            (
                r#"{"name": "a.bw", "style": "dots"}"#,
                "\"dots\" is not a style. The styles are bars and line.",
            ),
            (
                r#"{"name": "a.bw", "scale": "log"}"#,
                "\"log\" is not a scale. The scales are own and shared.",
            ),
            (r#"{"name": "a.bw", "range": [4, 4]}"#, range),
            (r#"{"name": "a.bw", "range": [0]}"#, range),
            (r#"{"name": "a.bw", "range": "0-4"}"#, range),
            (
                r#"{"name": "a.bw", "mode": "squished"}"#,
                "Only BED, GFF3, GTF, VCF and BAM tracks take mode.",
            ),
            (
                r#"{"name": "a.bw", "keep": "Score: 1"}"#,
                "Only BED, BEDPE and VCF tracks take keep.",
            ),
            (
                r#"{"name": "a.bw", "coverage": "data:,"}"#,
                "Only BAM tracks take coverage.",
            ),
        ] {
            let error = viewer().add(options, b"").err();
            assert_eq!(error.as_deref(), Some(fault), "{options}");
        }
    }

    /// The menu of a signal track is that of the app. Its fields start with the range in view. A
    /// shared scale ends a fixed range, and a fixed range ends a shared scale.
    #[test]
    fn signal_menus_change_the_style_and_the_range_of_a_track() {
        let mut page = viewer();
        for name in ["a", "b"] {
            let options = format!(r#"{{"name": "{name}.bdg"}}"#);
            page.add(&options, SIGNAL.as_bytes()).unwrap();
        }
        let words = [
            "Bars *",
            "Line",
            "-",
            "Shared scale",
            "-1 to 4 range",
            "Auto range *",
            "-",
            "Blue swatches",
        ];
        assert_eq!(menu_words(&page.menu(0).unwrap()), words);
        assert_eq!(page.field_menu(0, "Value", "2", false), None);
        for act in [
            Act::Style(Style::Line),
            Act::Hue(Hue::Orange),
            Act::Link,
            Act::Range(Scale::between(0.0, 2.5)),
        ] {
            page.act(0, act).unwrap();
        }
        let words = [
            "Bars",
            "Line *",
            "-",
            "Shared scale",
            "0 to 2.5 range",
            "Auto range",
            "-",
            "Orange swatches",
        ];
        assert_eq!(menu_words(&page.menu(0).unwrap()), words);
        page.act(0, Act::Link).unwrap();
        let shown = menu_words(&page.menu(0).unwrap());
        assert_eq!(
            shown[3..6],
            ["Shared scale *", "-1 to 4 range", "Auto range *"]
        );
        page.act(0, Act::Range(Scale::between(0.0, 9.0))).unwrap();
        page.act(0, Act::Range(None)).unwrap();
        let shown = menu_words(&page.menu(0).unwrap());
        assert_eq!(
            shown[3..6],
            ["Shared scale", "-1 to 4 range", "Auto range *"]
        );
        page.goto("chr17:1,101-1,150").unwrap();
        let shown = menu_words(&page.menu(0).unwrap());
        assert_eq!(shown[4], " to  range", "no values are in view");
    }

    /// Three features that overlap, so that they need three rows.
    const STACKED: &str = "chr17\t1010\t1100\tA\nchr17\t1020\t1110\tB\nchr17\t1030\t1120\tC\n";

    /// The height of the lane of the first track, after the viewer draws its page.
    fn lane_height(viewer: &mut Viewer) -> f32 {
        viewer.picture(false, estimate);
        viewer.lanes[0].1
    }

    #[test]
    fn tracks_take_the_mode_and_the_height_of_their_options() {
        let cases = [
            (r#"{"name": "a.bed"}"#, 60.0),
            (r#"{"name": "a.bed", "mode": "squished"}"#, 18.0),
            (r#"{"name": "a.bed", "mode": "collapsed"}"#, 20.0),
            (r#"{"name": "a.bed", "mode": "Expanded"}"#, 60.0),
            (r#"{"name": "a.bed", "height": 30}"#, 30.0),
            (r#"{"name": "a.bed", "height": 2}"#, 10.0),
        ];
        for (options, height) in cases {
            let mut viewer = viewer();
            viewer.add(options, STACKED.as_bytes()).unwrap();
            assert_eq!(lane_height(&mut viewer), height, "{options}");
        }
        let mut short = viewer();
        short
            .add(r#"{"name": "a.bed", "height": 30}"#, STACKED.as_bytes())
            .unwrap();
        let picture = short.picture(false, estimate);
        let note = |mark: &Mark| matches!(mark, Mark::Text { content, .. } if content == "+2 rows");
        assert!(picture.marks.iter().any(note), "{:?}", picture.marks);
        let mut sites = viewer();
        sites
            .add(r#"{"name": "a.vcf", "height": 40}"#, VCF.as_bytes())
            .unwrap();
        assert_eq!(lane_height(&mut sites), 40.0);
    }

    #[test]
    fn a_collapsed_track_gives_the_cards_of_its_one_row() {
        let mut viewer = viewer();
        viewer
            .add(
                r#"{"name": "a.bed", "mode": "collapsed"}"#,
                STACKED.as_bytes(),
            )
            .unwrap();
        lane_height(&mut viewer);
        let top = viewer.lanes[0].0;
        // Position 1,115 is only in feature C, which is in the third row when the rows expand.
        let card = viewer.card_at(229.0, top + 10.0).map(|card| card.title);
        assert_eq!(card.as_deref(), Some("C"));
    }

    #[test]
    fn modes_and_heights_need_known_values() {
        let mut viewer = viewer();
        let error = viewer
            .add(r#"{"name": "a.bed", "mode": "tall"}"#, b"")
            .err()
            .unwrap_or_default();
        assert_eq!(
            error,
            "\"tall\" is not a mode. The modes are expanded, squished and collapsed."
        );
        let error = viewer
            .add(r#"{"name": "a.bed", "height": "big"}"#, b"")
            .err()
            .unwrap_or_default();
        assert_eq!(error, "The height of a track must be a number of pixels.");
    }

    #[test]
    fn features_take_the_colors_of_their_file_unless_the_options_turn_them_off() {
        let bed = "chr17\t1010\t1100\tA\t0\t+\t1010\t1100\t200,0,0\n";
        let mut colored = viewer();
        colored.add(r#"{"name": "a.bed"}"#, bed.as_bytes()).unwrap();
        assert!(site_paints(&colored, 0).contains(&Paint::Rgb([200, 0, 0])));
        let mut plain = viewer();
        plain
            .add(r#"{"name": "a.bed", "colors": false}"#, bed.as_bytes())
            .unwrap();
        assert!(!site_paints(&plain, 0).contains(&Paint::Rgb([200, 0, 0])));
    }

    /// Three variants, each with an AF and an IMPACT.
    const IMPACTS: &str = "##fileformat=VCFv4.2\n\
        ##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n\
        ##INFO=<ID=IMPACT,Number=1,Type=String,Description=\"Impact of the change\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
        chr17\t1005\tv1\tA\tG\t.\tPASS\tAF=0.5;IMPACT=HIGH\n\
        chr17\t1010\tv2\tA\tG\t.\tPASS\tAF=0.01;IMPACT=LOW\n\
        chr17\t1020\tv3\tA\tG\t.\tPASS\tAF=0.2;IMPACT=HIGH\n";

    /// Two BED12 features with a 13th column that shows whether they code.
    const CODING: &str = "chr17\t1010\t1100\tA\t0\t+\t1010\t1100\t0\t1\t90,\t0,\tcoding\n\
        chr17\t1020\t1110\tB\t0\t+\t1020\t1110\t0\t1\t90,\t0,\tnoncoding\n";

    /// The names of the features, the IDs of the variants or the names of the reads that the
    /// first track shows.
    fn shown(viewer: &Viewer) -> Vec<String> {
        match &viewer.tracks[0].data {
            Data::Features(features) => features
                .iter()
                .map(|feature| feature.name().to_owned())
                .collect(),
            Data::Variants { variants, .. } => {
                variants.iter().map(|variant| variant.id.clone()).collect()
            }
            Data::Reads(pile) => pile
                .reads
                .iter()
                .map(|read| read.alignment.name.clone())
                .collect(),
            Data::Signal(_) | Data::Contacts(_) => Vec::new(),
            Data::Links(links, _) => links.iter().map(|link| link.name.clone()).collect(),
        }
    }

    #[test]
    fn filters_keep_the_features_and_the_variants_whose_fields_pass() {
        let cases = [
            (
                r#"{"name": "a.vcf", "keep": "IMPACT: HIGH"}"#,
                vec!["v1", "v3"],
            ),
            (
                r#"{"name": "a.vcf", "hide": "Impact of the change: HIGH"}"#,
                vec!["v2"],
            ),
            (
                r#"{"name": "a.vcf", "least": ["AF: 0.1"], "most": "AF: 0.3"}"#,
                vec!["v3"],
            ),
        ];
        for (options, ids) in cases {
            let mut viewer = viewer();
            viewer.add(options, IMPACTS.as_bytes()).unwrap();
            assert_eq!(shown(&viewer), ids, "{options}");
        }
        let mut colored = viewer();
        let options = r#"{"name": "a.vcf", "keep": "IMPACT: HIGH", "colorBy": "IMPACT"}"#;
        colored.add(options, IMPACTS.as_bytes()).unwrap();
        assert_eq!(colored.tracks[0].values.as_ref().map(Vec::len), Some(2));
        let mut features = viewer();
        features
            .add(
                r#"{"name": "a.bed", "keep": "Column 13: coding"}"#,
                CODING.as_bytes(),
            )
            .unwrap();
        assert_eq!(shown(&features), ["A"]);
    }

    #[test]
    fn features_take_their_names_from_the_field_of_their_label() {
        let mut labeled = viewer();
        labeled
            .add(
                r#"{"name": "a.bed", "label": "Column 13"}"#,
                CODING.as_bytes(),
            )
            .unwrap();
        assert_eq!(shown(&labeled), ["coding", "noncoding"]);
        let picture = labeled.picture(false, estimate);
        let named = |mark: &Mark| matches!(mark, Mark::Text { content, .. } if content == "coding");
        assert!(picture.marks.iter().any(named), "{:?}", picture.marks);
        let cases = [
            (
                r#"{"name": "a.vcf", "label": "AF"}"#,
                "Only BED, GFF3 and GTF tracks take label.",
            ),
            (
                r#"{"name": "a.bed", "label": 13}"#,
                "The label of a track must be the name of a field.",
            ),
        ];
        for (options, fault) in cases {
            let error = labeled.add(options, b"").err().unwrap_or_default();
            assert_eq!(error, fault);
        }
    }

    #[test]
    fn filters_need_a_field_and_a_value() {
        let cases = [
            (
                r#"{"name": "a.vcf", "keep": "HIGH"}"#,
                "\"HIGH\" is not a rule. Write a field and a value, as \"IMPACT: HIGH\".",
            ),
            (
                r#"{"name": "a.vcf", "least": "AF: some"}"#,
                "\"AF: some\" is not a rule. Write a field and a number, as \"AF: 0.01\".",
            ),
            (
                r#"{"name": "a.vcf", "keep": 7}"#,
                "The keep of a track must be a rule or a list of rules.",
            ),
        ];
        for (options, error) in cases {
            let mut viewer = viewer();
            let found = viewer.add(options, IMPACTS.as_bytes()).err();
            assert_eq!(found.unwrap_or_default(), error, "{options}");
        }
    }

    #[test]
    fn tracks_need_a_known_type_and_color() {
        let mut viewer = viewer();
        let error = viewer.add("{}", b"").err().unwrap_or_default();
        let types =
            "The track needs a type, bed, gff3, gtf, vcf, bam, bigwig, bedgraph, hic or bedpe.";
        assert_eq!(error, types);
        let error = viewer
            .add(r#"{"name": "a.xyz"}"#, b"x")
            .err()
            .unwrap_or_default();
        let shown = "genie cannot show tracks of type \"xyz\". It shows bed, gff3, gtf, vcf, bam, \
             bigwig, bedgraph, hic and bedpe.";
        assert_eq!(error, shown);
        let error = viewer
            .add(r#"{"name": "a.bed", "type": "sam"}"#, b"")
            .err()
            .unwrap_or_default();
        assert!(
            error.starts_with("genie cannot show tracks of type \"sam\""),
            "{error}"
        );
        let error = viewer
            .add(r#"{"name": "a.bam"}"#, b"x")
            .err()
            .unwrap_or_default();
        assert!(error.starts_with("The BAM data cannot be read."), "{error}");
        let error = viewer
            .add(r#"{"name": "a.bed", "color": "red"}"#, b"")
            .err()
            .unwrap_or_default();
        assert!(error.starts_with("\"red\" is not a color."), "{error}");
        for (options, fault) in [
            (
                r#"{"name": "a.vcf", "colors": false}"#,
                "Only BED and BEDPE tracks take colors.",
            ),
            (
                r#"{"name": "a.bed", "colors": "no"}"#,
                "The colors of a track must be true or false.",
            ),
        ] {
            let error = viewer.add(options, b"").err().unwrap_or_default();
            assert_eq!(error, fault);
        }
        assert!(
            viewer
                .add(r#"{"name": "a.vcf.gz"}"#, &[0x1F, 0x8B, 0])
                .is_err()
        );
        assert!(viewer.add(r#"{"name": "a.bed"}"#, b"").is_ok());
        let part = Region::new(1_000, 1_200).unwrap();
        assert_eq!(viewer.viewport.visible(), part);
    }

    /// The words of the items of a menu, with a star on chosen items and a dash for a separator.
    fn menu_words(menu: &Menu) -> Vec<String> {
        menu.items
            .iter()
            .map(|item| match item {
                Item::Choice {
                    words,
                    chosen: true,
                    ..
                } => format!("{words} *"),
                Item::Choice { words, .. } | Item::Heading(words) | Item::Rule { words, .. } => {
                    words.clone()
                }
                Item::Swatches(hue) => format!("{hue:?} swatches"),
                Item::Bounds { value, .. } => format!("{value} bounds"),
                Item::Range { min, max } => format!("{min} to {max} range"),
                Item::Separator => "-".to_owned(),
            })
            .collect()
    }

    /// A click on the name of a track or a right click on its lane opens the menu of the app for
    /// the track. Its items change the mode, the colors and the filter of the track.
    #[test]
    fn track_menus_change_the_modes_colors_and_filters_of_tracks() {
        let mut genes = viewer();
        let options = r#"{"name": "genes.bed", "keep": "Column 13: coding", "label": "Column 13"}"#;
        genes.add(options, CODING.as_bytes()).unwrap();
        assert_eq!(genes.name_at(3.0, 3.0), None, "the page is not drawn yet");
        genes.page(false, estimate);
        let top = genes.lanes[0].0 - PADDING;
        assert_eq!(genes.name_at(3.0, top + 3.0), Some(0));
        assert_eq!(genes.name_at(300.0, top + 3.0), None);
        assert_eq!(genes.lane_at(top + 1.0), Some(0));
        assert_eq!(genes.lane_at(top - 2.0), None);
        let menu = genes.menu(0).unwrap();
        assert_eq!(menu.width, genie_render::menu::FILTER_WIDTH);
        assert!(!menu.clip);
        let words = [
            "Expanded *",
            "Squished",
            "Collapsed",
            "-",
            "Use file colors *",
            "Blue swatches",
            "-",
            "Filter",
            "Column 13 = coding",
            "Label with name",
        ];
        assert_eq!(menu_words(&menu), words);
        for act in [
            Act::Mode(Mode::Collapsed),
            Act::Colors,
            Act::Hue(Hue::Orange),
            Act::Remove(0),
            Act::Label(None),
        ] {
            genes.act(0, act).unwrap();
        }
        assert_eq!(shown(&genes), ["A", "B"]);
        let menu = genes.menu(0).unwrap();
        let words = [
            "Expanded",
            "Squished",
            "Collapsed *",
            "-",
            "Use file colors",
            "Orange swatches",
        ];
        assert_eq!(menu_words(&menu), words);
        assert_eq!(menu.width, genie_render::menu::WIDTH);
        let hide = Rule {
            label: "Column 13".to_owned(),
            test: Test::Hide("coding".to_owned()),
        };
        genes.act(0, Act::Add(hide.clone())).unwrap();
        genes.act(0, Act::Add(hide)).unwrap();
        assert_eq!(genes.tracks[0].rules.len(), 1, "a rule shows once");
        assert_eq!(shown(&genes), ["B"]);
        assert_eq!(genes.menu(3), None);
        let fault = "No track has the place 3.".to_owned();
        assert_eq!(genes.act(3, Act::Colors), Err(fault));
    }

    /// A click on an item of a value in a kept card opens the menu of its field, as in the app.
    /// Fields of the sample table arrange the samples, and other fields filter and label.
    #[test]
    fn field_menus_filter_and_label_tracks_and_arrange_samples() {
        let mut genes = viewer();
        genes
            .add(r#"{"name": "genes.bed"}"#, CODING.as_bytes())
            .unwrap();
        let menu = genes.field_menu(0, "Column 13", "coding", false).unwrap();
        assert_eq!(menu.width, genie_render::menu::FIELD_WIDTH);
        assert!(menu.clip);
        let words = [
            "Column 13",
            "Keep only coding",
            "Hide coding",
            "-",
            "Label with this field",
        ];
        assert_eq!(menu_words(&menu), words);
        let Item::Choice { act, .. } = menu.items[4].clone() else {
            panic!("{menu:?}");
        };
        genes.act(0, act).unwrap();
        assert_eq!(shown(&genes), ["coding", "noncoding"]);
        let number = genes.field_menu(0, "Column 13", "500", false).unwrap();
        assert!(menu_words(&number).contains(&"500 bounds".to_owned()));
        let mut calls = viewer();
        calls
            .samples(r#"{"name": "groups.tsv"}"#, TABLE.as_bytes())
            .unwrap();
        let options = r#"{"name": "calls.vcf", "groupSamples": "pop"}"#;
        calls.add(options, SAMPLES.as_bytes()).unwrap();
        let words = [
            "Expanded *",
            "Squished",
            "Collapsed",
            "-",
            "Group samples by pop *",
        ];
        assert_eq!(menu_words(&calls.menu(0).unwrap()), words);
        let pop = calls.field_menu(0, "pop", "EUR", true).unwrap();
        let words = [
            "pop",
            "Group by this field *",
            "Sort by this field",
            "Color by this field",
        ];
        assert_eq!(menu_words(&pop), words);
        let group = Act::Arrange(Arranging::Group("pop".to_owned()));
        calls.act(0, group).unwrap();
        assert_eq!(calls.tracks[0].rows.groups, Vec::<(usize, String)>::new());
        let words = ["Expanded *", "Squished", "Collapsed"];
        assert_eq!(menu_words(&calls.menu(0).unwrap()), words);
    }

    /// A kept card knows its track, and the fields of the sample table come first in the card of
    /// a row.
    #[test]
    fn cards_know_their_track_and_the_fields_of_the_sample_table() {
        let mut calls = viewer();
        calls
            .samples(r#"{"name": "groups.tsv"}"#, TABLE.as_bytes())
            .unwrap();
        calls
            .add(r#"{"name": "calls.vcf"}"#, SAMPLES.as_bytes())
            .unwrap();
        calls
            .add(r#"{"name": "genes.bed"}"#, CODING.as_bytes())
            .unwrap();
        calls.page(false, estimate);
        let top = calls.lanes[0].0;
        let row = calls.card_at(9.0, top + SITE_HEIGHT + 6.0).unwrap();
        assert_eq!((row.track, row.samples), (0, 2));
        let kept = row.json(true);
        assert!(
            kept.contains(r#"["pop","EUR",true,[["EUR",true]]]"#),
            "{kept}"
        );
        let site = calls.card_at(9.0, top + 2.0).unwrap();
        assert_eq!((site.track, site.samples), (0, 0));
        let gene = calls.card_at(40.0, calls.lanes[1].0 + 2.0).unwrap();
        assert_eq!((gene.track, gene.samples), (1, 0));
    }

    #[test]
    fn columns_name_the_fields_of_features() {
        let data = b"chr17\t1010\t1150\tA\t0\t+\t1010\t1150\t0\t1\t140,\t0,\tcoding\t2\t7\n\
                     chr17\t1020\t1160\tB\t0\t+\t1020\t1160\t0\t1\t140,\t0,\tlncRNA\t1\t7\n";
        let options = r#"{"name": "genes.bed", "columns": ["Gene type", "Level"],
            "keep": "Gene type: coding"}"#;
        let mut viewer = viewer();
        viewer.add(options, data).unwrap();
        viewer.page(false, estimate);
        let card = viewer.card_at(60.0, viewer.lanes[0].0 + 5.0).unwrap();
        assert_eq!(card.title, "A");
        let fields = card.fields.iter();
        let fields: Vec<(&str, &str)> = fields.map(|one| (&*one.label, &*one.value)).collect();
        assert_eq!(
            fields,
            [("Gene type", "coding"), ("Level", "2"), ("Column 15", "7")]
        );
        for (options, fault) in [
            (
                r#"{"name": "genes.bed", "columns": [7]}"#,
                "The columns of a track must be a list of names.",
            ),
            (
                r#"{"name": "calls.vcf", "columns": ["Level"]}"#,
                "Only BED tracks take columns.",
            ),
        ] {
            assert_eq!(viewer.add(options, data).err().as_deref(), Some(fault));
        }
    }

    /// GFF3 and GTF files show their transcripts with their exons, as in the app. Their attributes
    /// are the fields of the cards, and the filter and the label use them.
    #[test]
    fn gff3_and_gtf_tracks_show_transcripts_with_their_attributes() {
        let gff = "##gff-version 3\n\
            chr17\tsrc\tgene\t1011\t1160\t.\t+\t.\tID=g1;Name=ABC\n\
            chr17\tsrc\tmRNA\t1011\t1150\t.\t+\t.\tID=t1;Parent=g1;transcript_type=coding\n\
            chr17\tsrc\texon\t1011\t1050\t.\t+\t.\tParent=t1\n\
            chr17\tsrc\texon\t1101\t1150\t.\t+\t.\tParent=t1\n\
            chr17\tsrc\tmRNA\t1021\t1160\t.\t+\t.\tID=t2;Parent=g1;transcript_type=noncoding\n\
            chr17\tsrc\texon\t1021\t1160\t.\t+\t.\tParent=t2\n";
        let exon = |start: u64, end: u64| {
            format!(
                "17\tsrc\texon\t{start}\t{end}\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\n"
            )
        };
        let gtf = gzip::compress(format!("{}{}", exon(1011, 1050), exon(1101, 1150)).as_bytes());
        let mut genes = viewer();
        genes
            .add(r#"{"name": "genes.gff"}"#, gff.as_bytes())
            .unwrap();
        genes.add(r#"{"name": "genes.gtf.gz"}"#, &gtf).unwrap();
        let blocks = |place: usize| -> Vec<usize> {
            let Data::Features(found) = &genes.tracks[place].data else {
                panic!("track {place} has no features");
            };
            found.iter().map(|feature| feature.blocks().len()).collect()
        };
        assert_eq!((blocks(0), blocks(1)), (vec![2, 1], vec![2]));
        genes.page(false, estimate);
        let card = genes.card_at(60.0, genes.lanes[0].0 + 5.0).unwrap();
        assert_eq!(card.title, "ABC");
        let fields = card.fields.iter();
        let fields: Vec<(&str, &str)> = fields.map(|one| (&*one.label, &*one.value)).collect();
        let attributes = [
            ("ID", "t1"),
            ("Parent", "g1"),
            ("transcript_type", "coding"),
        ];
        assert_eq!(fields, attributes);
        let mut coding = viewer();
        let options = r#"{"name": "genes.gff3", "keep": "transcript_type: coding",
            "label": "transcript_type"}"#;
        coding.add(options, gff.as_bytes()).unwrap();
        assert_eq!(shown(&coding), ["coding"]);
        let error = coding.add(r#"{"name": "genes.gtf", "columns": ["Level"]}"#, b"");
        assert_eq!(
            error.err().as_deref(),
            Some("Only BED tracks take columns.")
        );
    }
}
