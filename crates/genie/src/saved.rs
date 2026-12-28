use std::fs;
use std::io;
use std::path::{Path, PathBuf};

use genie_core::review::Reviews;
use genie_core::samples::Choice;
use genie_core::{
    Counting, Form, Item, Mark, Model, Place, Region, Span, Strand, ranges_text, read_ranges,
};
use genie_formats::fields;
use genie_formats::http::Url;
use genie_formats::ini::{self, Document, Section};

use genie_render::alignments::Look;
use genie_render::features::{MODES, Mode};
use genie_render::scene::Hue;
use genie_render::signal::{Operation, Scale, Style};

use crate::export::Figure;
use crate::location::Location;
use crate::reading::{Frames, Reading};
use crate::track::{
    Declared, EPIALLELES, Filter, Grouping, Kinds, Methyl, Options, Pick, Plot, Showing, Splice,
    tag, tag_name,
};

pub const EXTENSION: &str = "genie";
/// The farthest that a label can be from the top of its track, and its tail from its tip, in
/// pixels.
const FARTHEST: f32 = 100_000.0;
const GROUPS: [(&str, Grouping); 3] = [
    ("phase", Grouping::Phase),
    ("strand", Grouping::Strand),
    ("cell type", Grouping::Cell),
];
pub const HUES: [(&str, Hue); 5] = [
    ("blue", Hue::Blue),
    ("green", Hue::Green),
    ("orange", Hue::Orange),
    ("vermillion", Hue::Vermillion),
    ("purple", Hue::Purple),
];

#[derive(Debug, Clone, PartialEq)]
pub struct Saved {
    pub reference: Location,
    /// The file of the contig sizes of the reference, as the `chromSizes` file of a hub genome.
    pub sizes: Option<Location>,
    pub genome: Option<String>,
    pub locus: Option<String>,
    pub reading: Reading,
    pub tracks: Vec<SavedTrack>,
    pub regions: Vec<SavedRegion>,
    pub labels: Vec<SavedLabel>,
    /// The notes on reads and variants.
    pub notes: Vec<SavedNote>,
    pub features: Vec<SavedFeature>,
    /// The track hubs that the session shows in the Tracks menu.
    pub hubs: Vec<Location>,
    /// The sample table of the session.
    pub samples: Option<Location>,
    /// The title and the parts of exported images.
    pub figure: Figure,
}

#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct SavedRegion {
    pub name: String,
    pub locus: String,
    pub hue: Option<Hue>,
    pub note: String,
}

/// A text, an arrow or a bracket on a track.
#[derive(Debug, Clone, PartialEq)]
pub struct SavedLabel {
    /// The place of the track in the list of the tracks.
    pub track: usize,
    pub locus: String,
    pub text: String,
    pub hue: Option<Hue>,
    /// The distance from the top of the data in pixels.
    pub top: f32,
    pub form: Form,
}

impl SavedLabel {
    /// The label at its bases. Its track comes later, when the track is open.
    pub fn mark(&self, (contig, span): (usize, Region)) -> Mark {
        Mark {
            id: 0,
            name: self.text.clone(),
            contig,
            span,
            hue: self.hue,
            note: String::new(),
            place: Place::Label {
                track: 0,
                top: self.top,
                form: self.form,
            },
        }
    }
}

/// The note of a read or of a variant.
#[derive(Debug, Clone, PartialEq)]
pub struct SavedNote {
    /// The place of the track in the list of the tracks.
    pub track: usize,
    pub item: Item,
    /// The words for the item in the list of annotations.
    pub name: String,
    pub locus: String,
    pub text: String,
    pub hue: Option<Hue>,
}

impl SavedNote {
    /// The note at its bases. Its track comes later, when the track is open.
    pub fn mark(&self, (contig, span): (usize, Region)) -> Mark {
        Mark {
            id: 0,
            name: self.name.clone(),
            contig,
            span,
            hue: self.hue,
            note: self.text.clone(),
            place: Place::Item {
                track: 0,
                item: self.item.clone(),
            },
        }
    }
}

/// A feature of a track of own features.
#[derive(Debug, Clone, PartialEq)]
pub struct SavedFeature {
    /// The place of the track in the list of the tracks.
    pub track: usize,
    pub locus: String,
    pub name: String,
    pub model: Model,
    pub hue: Option<Hue>,
    pub note: String,
}

impl SavedFeature {
    /// The feature at its bases. Its track comes later, when the track is open.
    pub fn mark(&self, (contig, span): (usize, Region)) -> Mark {
        let inside = |part: &Region| part.intersection(span);
        let model = Model {
            parts: self.model.parts.iter().filter_map(inside).collect(),
            coding: self.model.coding.as_ref().and_then(inside),
            ..self.model.clone()
        };
        Mark {
            id: 0,
            name: self.name.clone(),
            contig,
            span,
            hue: self.hue,
            note: self.note.clone(),
            place: Place::Feature { track: 0, model },
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct SavedTrack {
    pub location: Location,
    pub name: Option<String>,
    pub over: Option<usize>,
    /// The place of the other track of the comparison of a signal track, and the operation.
    pub compare: Option<(usize, Operation)>,
    pub mode: Option<Mode>,
    pub hue: Hue,
    pub height: Option<f32>,
    pub options: Options,
    pub plot: Plot,
    pub filter: Filter,
    pub modification: Option<String>,
    /// The normalization that somebody chose for a Hi-C map.
    pub normalization: Option<String>,
    pub declared: Option<Declared>,
    /// The fields of the sample table that group, sort and color the samples of the track.
    pub choice: Choice,
    /// The chain file that moves the data of the track to the assembly in view.
    pub lift: Option<Location>,
    /// A hidden track does not show and does not load its data.
    pub hidden: bool,
    /// The folder of the track in the tracks panel.
    pub folder: Option<String>,
    /// The IDs of the picked motifs of a motif track (none for all motifs) and its threshold
    /// of p.
    pub motifs: Option<(Vec<String>, f64)>,
    /// The sample of the lane of B-allele frequencies of a variant track.
    pub baf: Option<String>,
    /// The review marks of the variants of a variant track.
    pub reviews: Reviews,
    /// The LD of a variant track: `all` for all samples, or the name of a group.
    pub ld: Option<String>,
    /// The place of the lead variant of the LocusZoom colors of a GWAS track.
    pub lead: Option<u64>,
    /// The place of the variant track whose phased SNVs give haplotypes to the reads of a read
    /// track, and the name of the sample.
    pub phase: Option<(usize, String)>,
    /// The cell table of a single-cell track and the name of the column of the cell types.
    pub cells: Option<(Location, String)>,
    /// The places of the two read tracks of a depth ratio track. The ratio is the depth of the
    /// first over the depth of the second.
    pub depths: Option<(usize, usize)>,
    /// The place of the read track that a read track compares its splicing with.
    pub splice_with: Option<usize>,
    /// The place of the variant track that a variant track compares its variants with.
    pub against: Option<usize>,
    /// The picked species of a track of a multiple alignment, by their names in its file.
    pub species: Option<Vec<String>>,
}

impl SavedTrack {
    pub fn plain(location: Location) -> Self {
        Self {
            location,
            name: None,
            over: None,
            compare: None,
            mode: None,
            hue: Hue::default(),
            height: None,
            options: Options::default(),
            plot: Plot::default(),
            filter: Filter::default(),
            modification: None,
            normalization: None,
            declared: None,
            choice: Choice::default(),
            lift: None,
            hidden: false,
            folder: None,
            motifs: None,
            baf: None,
            reviews: Reviews::default(),
            ld: None,
            lead: None,
            phase: None,
            cells: None,
            depths: None,
            splice_with: None,
            against: None,
            species: None,
        }
    }

    /// The track with its links at the new places of the other tracks. A link to a track without
    /// a new place goes.
    pub fn linked(mut self, place: impl Fn(usize) -> Option<usize>) -> Self {
        self.over = self.over.and_then(&place);
        self.compare = (self.compare).and_then(|(at, operation)| Some((place(at)?, operation)));
        self.phase = (self.phase).and_then(|(at, sample)| Some((place(at)?, sample)));
        self.depths = (self.depths).and_then(|(one, other)| Some((place(one)?, place(other)?)));
        self.splice_with = self.splice_with.and_then(&place);
        self.against = self.against.and_then(&place);
        self
    }

    /// Takes the links of another state of the track where this state has none.
    pub fn take_links(&mut self, other: Self) {
        self.over = self.over.or(other.over);
        self.compare = self.compare.or(other.compare);
        self.phase = self.phase.take().or(other.phase);
        self.depths = self.depths.or(other.depths);
        self.against = self.against.or(other.against);
        if self.plot.splicing.is_none() {
            self.splice_with = self.splice_with.or(other.splice_with);
        }
    }
}

/// The keys of the parts of exported images that somebody can turn off.
const SCALE_BAR: &str = "scale bar";
const REGION_BANDS: &str = "region bands";

/// The key of a review mark of a variant of a track.
const REVIEW: &str = "review";

/// The keys of the fields that group, sort and color the samples of a track.
const GROUP_SAMPLES: &str = "group samples";
const SORT_SAMPLES: &str = "sort samples";
const COLOR_SAMPLES: &str = "color samples";

impl Saved {
    /// The place of a track in the session, from its file.
    pub fn at(&self, location: &Location) -> Option<usize> {
        let mut tracks = self.tracks.iter();
        tracks.position(|track| track.location == *location)
    }

    /// The bases of the narrowest view of the session. The width of a view of a whole contig is
    /// not known before the reference is open, so it counts as the widest.
    pub fn bases(&self) -> u64 {
        let loci = self.locus.iter().flat_map(|loci| loci.split_whitespace());
        loci.filter_map(|locus| match Counting::One.read(locus).ok()?.span {
            Span::Region(region) => Some(region.len()),
            Span::Whole | Span::Position(_) => None,
        })
        .min()
        .unwrap_or(u64::MAX)
    }

    /// A session with a reference, and with tracks that nobody changed.
    pub fn plain(
        (reference, genome): (Location, Option<String>),
        tracks: impl Iterator<Item = Location>,
    ) -> Self {
        Self {
            reference,
            sizes: None,
            genome,
            locus: None,
            reading: Reading::default(),
            tracks: tracks.map(SavedTrack::plain).collect(),
            regions: Vec::new(),
            labels: Vec::new(),
            notes: Vec::new(),
            features: Vec::new(),
            hubs: Vec::new(),
            samples: None,
            figure: Figure::default(),
        }
    }

    pub fn parse(text: &str, base: &Path) -> Result<Self, String> {
        let document =
            ini::parse(text).map_err(|error| format!("The session file is not valid. {error}"))?;
        let session = document.section("session");
        let value = |key| session.and_then(|section| section.value(key));
        let reference = value("reference")
            .ok_or_else(|| "The session file has no reference sequence.".to_owned())?;
        let reading = Reading {
            reverse: value("strand") == Some("reverse"),
            frames: match value("frames") {
                Some("3") => Frames::Three,
                Some("6") => Frames::Six,
                _ => Frames::Off,
            },
        };
        let tracks = document
            .sections("track")
            .filter_map(|section| saved_track(section, base))
            .collect();
        let hubs = document
            .sections("hub")
            .filter_map(|section| section.value("file").map(|text| read(text, base)))
            .collect();
        let regions = document
            .sections("region")
            .filter_map(|section| {
                Some(SavedRegion {
                    locus: section.value("locus")?.to_owned(),
                    name: section.value("name").unwrap_or_default().to_owned(),
                    hue: section.value("color").and_then(|name| find(&HUES, name)),
                    note: section.value("note").unwrap_or_default().to_owned(),
                })
            })
            .collect();
        let labels = document.sections("label").filter_map(saved_label).collect();
        let notes = document.sections("note").filter_map(saved_note).collect();
        let features = document.sections("feature");
        let features = features.filter_map(saved_feature).collect();
        let samples = document
            .section("samples")
            .and_then(|section| section.value("file"))
            .map(|text| read(text, base));
        let figure = document.section("figure");
        let figure_value = |key| figure.and_then(|section| section.value(key));
        Ok(Self {
            reference: read(reference, base),
            sizes: value("sizes").map(|text| read(text, base)),
            genome: value("genome").map(str::to_owned),
            locus: value("locus").map(str::to_owned),
            reading,
            tracks,
            regions,
            labels,
            notes,
            features,
            hubs,
            samples,
            figure: Figure {
                title: figure_value("title").unwrap_or_default().to_owned(),
                scale: figure_value(SCALE_BAR) != Some("off"),
                bands: figure_value(REGION_BANDS) != Some("off"),
            },
        })
    }

    pub fn text(&self, base: &Path) -> String {
        let mut session = vec![("reference", written(&self.reference, base))];
        if let Some(sizes) = &self.sizes {
            session.push(("sizes", written(sizes, base)));
        }
        if let Some(genome) = &self.genome {
            session.push(("genome", genome.clone()));
        }
        if let Some(locus) = &self.locus {
            session.push(("locus", locus.clone()));
        }
        if self.reading.reverse {
            session.push(("strand", "reverse".to_owned()));
        }
        match self.reading.frames {
            Frames::Off => {}
            Frames::Three => session.push(("frames", "3".to_owned())),
            Frames::Six => session.push(("frames", "6".to_owned())),
        }
        let mut sections = vec![section("session", session)];
        for track in &self.tracks {
            sections.push(section("track", track_entries(track, base)));
        }
        for region in &self.regions {
            let mut entries = vec![
                ("locus", region.locus.clone()),
                ("name", region.name.clone()),
            ];
            if let Some(hue) = region.hue {
                entries.push(("color", name(&HUES, hue).to_owned()));
            }
            if !region.note.is_empty() {
                entries.push(("note", region.note.clone()));
            }
            sections.push(section("region", entries));
        }
        for label in &self.labels {
            sections.push(section("label", label_entries(label)));
        }
        for note in &self.notes {
            sections.push(section("note", note_entries(note)));
        }
        for feature in &self.features {
            sections.push(section("feature", feature_entries(feature)));
        }
        for hub in &self.hubs {
            sections.push(section("hub", vec![("file", written(hub, base))]));
        }
        if let Some(samples) = &self.samples {
            sections.push(section("samples", vec![("file", written(samples, base))]));
        }
        let mut figure = Vec::new();
        if let Some(title) = self.figure.title() {
            figure.push(("title", title.to_owned()));
        }
        if !self.figure.scale {
            figure.push((SCALE_BAR, "off".to_owned()));
        }
        if !self.figure.bands {
            figure.push((REGION_BANDS, "off".to_owned()));
        }
        if !figure.is_empty() {
            sections.push(section("figure", figure));
        }
        ini::write(&Document { sections })
    }

    pub fn load(path: &Path) -> Result<Self, String> {
        let text = fs::read_to_string(path).map_err(|error| error.to_string())?;
        Self::parse(&text, path.parent().unwrap_or(Path::new("")))
    }

    pub fn save(&self, path: &Path) -> io::Result<()> {
        crate::paths::replace(path, &self.text(path.parent().unwrap_or(Path::new(""))))
    }
}

pub fn is_session(path: &Path) -> bool {
    path.extension()
        .is_some_and(|extension| extension.eq_ignore_ascii_case(EXTENSION))
}

/// The look of a track. A comparison with another track is not a part of it in a file, because
/// it needs the place of the other track.
fn plot(section: &Section) -> Plot {
    Plot {
        style: if section.value("style") == Some("line") {
            Style::Line
        } else {
            Style::Bars
        },
        linked: section.value("scale") == Some("shared"),
        look: Look {
            pairs: section.value("pairs") != Some("off"),
            mods: section.value("modifications") == Some("on"),
            difference: section.value("methylation difference") == Some("on"),
        },
        colors: section.value("colors") != Some("off"),
        range: section.value("range").and_then(range),
        consensus: section.value("consensus") == Some("on"),
        sashimi: section.value("sashimi") == Some("on"),
        graph: section.value("graph") == Some("on"),
        isoforms: section.value("isoforms") == Some("on"),
        cells: section.value("cell lanes") == Some("on"),
        junction_reads: section
            .value("junction reads")
            .and_then(|text| text.parse().ok())
            .unwrap_or(1),
        math: None,
        viewpoint: section
            .value("viewpoint")
            .and_then(|text| text.parse::<u64>().ok())
            .and_then(|place| place.checked_sub(1)),
        splicing: (section.value("splicing") == Some("groups")).then_some(Splice::Groups),
    }
}

/// The place of the other track that a key of a track names, counted from 1 in the file.
fn place_of(section: &Section, key: &str) -> Option<usize> {
    section.value(key)?.parse::<usize>().ok()?.checked_sub(1)
}

/// The entries of the picked motifs of a motif track and of its threshold of p.
fn motif_entries(motifs: Option<&(Vec<String>, f64)>) -> Vec<(&'static str, String)> {
    let Some((ids, p)) = motifs else {
        return Vec::new();
    };
    let picked = if ids.is_empty() {
        "all".to_owned()
    } else {
        ids.join(" ")
    };
    vec![("motifs", picked), ("p", p.to_string())]
}

/// The picked species of a track of a multiple alignment, as `species = panTro6 mm39`.
fn species(section: &Section) -> Option<Vec<String>> {
    let names = section.value("species")?.split_whitespace();
    let names: Vec<String> = names.map(str::to_owned).collect();
    (!names.is_empty()).then_some(names)
}

/// The picked motifs of a motif track and its threshold of p: `motifs = all` for all motifs.
fn motif_picks(section: &Section) -> Option<(Vec<String>, f64)> {
    let ids = section
        .value("motifs")?
        .split_whitespace()
        .filter(|id| *id != "all")
        .map(str::to_owned)
        .collect();
    let p = section
        .value("p")
        .and_then(|text| text.parse().ok())
        .unwrap_or(crate::track::motifs::P);
    Some((ids, p))
}

/// The comparison of a signal track. It has the place of the other track, counted from 1 in the
/// file, and the operation, by default the log2 ratio.
fn comparison(section: &Section) -> Option<(usize, Operation)> {
    let other = section
        .value("compare")?
        .parse::<usize>()
        .ok()?
        .checked_sub(1)?;
    let operation = section
        .value("math")
        .and_then(|name| {
            Operation::ALL
                .into_iter()
                .find(|operation| operation.label() == name)
        })
        .unwrap_or(Operation::Log2Ratio);
    Some((other, operation))
}

/// The track of a section of a session, or nothing without a file.
fn saved_track(section: &Section, base: &Path) -> Option<SavedTrack> {
    let location = match section.value("made") {
        Some(key) => Location::Made(key.to_owned()),
        None => read(section.value("file")?, base),
    };
    Some(read_track(section, base, location))
}

/// A track with a file and the entries that a session has for it.
pub fn track(entries: &[(String, String)], location: Location) -> SavedTrack {
    let section = Section {
        name: "track".to_owned(),
        entries: entries.to_vec(),
    };
    read_track(&section, Path::new(""), location)
}

/// The entries that a session has for a track.
pub fn entries(track: &SavedTrack) -> Vec<(String, String)> {
    section("track", track_entries(track, Path::new(""))).entries
}

/// The track of a section of a session, with its file.
fn read_track(section: &Section, base: &Path, location: Location) -> SavedTrack {
    SavedTrack {
        location,
        name: section.value("name").map(str::to_owned),
        over: place_of(section, "overlay"),
        compare: comparison(section),
        mode: section.value("mode").and_then(|name| find(&MODES, name)),
        hue: section
            .value("color")
            .and_then(|name| find(&HUES, name))
            .unwrap_or_default(),
        height: section.value("height").and_then(|text| text.parse().ok()),
        options: options(section),
        plot: plot(section),
        filter: Filter {
            rules: section
                .entries
                .iter()
                .filter_map(|(key, value)| fields::rule(key, value))
                .collect(),
            label: section.value("label").map(str::to_owned),
        },
        modification: section.value("methylation").map(str::to_owned),
        normalization: section.value("normalization").map(str::to_owned),
        declared: section.value("type").map(|kind| Declared {
            kind: kind.to_owned(),
            index: section.value("index").map(|text| read(text, base)),
        }),
        choice: Choice {
            group: section.value(GROUP_SAMPLES).map(str::to_owned),
            sort: section.value(SORT_SAMPLES).map(str::to_owned),
            color: section.value(COLOR_SAMPLES).map(str::to_owned),
        },
        lift: section.value("lift").map(|text| read(text, base)),
        hidden: section.value("hidden") == Some("on"),
        folder: section.value("folder").map(str::to_owned),
        motifs: motif_picks(section),
        baf: section.value("baf").map(str::to_owned),
        reviews: Reviews::from_lines(section.values(REVIEW)),
        ld: section.value("ld").map(str::to_owned),
        lead: section
            .value("lead")
            .and_then(|text| text.parse::<u64>().ok())
            .and_then(|place| place.checked_sub(1)),
        phase: phase(section),
        cells: section
            .value("cells")
            .zip(section.value("cell types"))
            .map(|(table, column)| (read(table, base), column.to_owned())),
        depths: depths(section),
        splice_with: place_of(section, "splicing"),
        against: place_of(section, "against"),
        species: species(section),
    }
}

/// The grouping by the alleles of a tandem repeat, with its start from 0, end and motif, as
/// `group = repeat 3074876 3074933 CAG`.
fn repeat_group(name: &str) -> Option<Grouping> {
    let mut words = name.strip_prefix("repeat ")?.split_whitespace();
    let start: u64 = words.next()?.parse().ok()?;
    let end: u64 = words.next()?.parse().ok()?;
    let motif = words.next()?;
    if end <= start || words.next().is_some() {
        return None;
    }
    let key = crate::track::RepeatKey::new(genie_core::Region::between(start, end), motif)?;
    Some(Grouping::Repeat(key))
}

/// The places of the two read tracks of a depth ratio track, counted from 1 in the file, as
/// `depths = 2 3`.
fn depths(section: &Section) -> Option<(usize, usize)> {
    let (first, second) = section.value("depths")?.trim().split_once(' ')?;
    let place = |text: &str| text.trim().parse::<usize>().ok()?.checked_sub(1);
    Some((place(first)?, place(second)?))
}

/// The phase of a read track. It has the place of the variant track, counted from 1 in the file,
/// and the name of the sample, as `phase = 2 HG002`.
fn phase(section: &Section) -> Option<(usize, String)> {
    let (place, sample) = section.value("phase")?.trim().split_once(' ')?;
    let place = place.parse::<usize>().ok()?.checked_sub(1)?;
    let sample = sample.trim();
    (!sample.is_empty()).then(|| (place, sample.to_owned()))
}

/// The entries of how a track shows its data that differ from the defaults, except the colors
/// of the file.
fn plot_entries(plot: &Plot) -> Vec<(&'static str, String)> {
    let on = || "on".to_owned();
    let mut entries = Vec::new();
    if plot.style == Style::Line {
        entries.push(("style", "line".to_owned()));
    }
    if plot.linked {
        entries.push(("scale", "shared".to_owned()));
    }
    if let Some(range) = plot.range {
        entries.push(("range", format!("{} {}", range.min, range.max)));
    }
    if !plot.look.pairs {
        entries.push(("pairs", "off".to_owned()));
    }
    if plot.look.mods {
        entries.push(("modifications", on()));
    }
    if plot.look.difference {
        entries.push(("methylation difference", on()));
    }
    if plot.consensus {
        entries.push(("consensus", on()));
    }
    if plot.graph {
        entries.push(("graph", on()));
    }
    if plot.sashimi {
        entries.push(("sashimi", on()));
    }
    if plot.isoforms {
        entries.push(("isoforms", on()));
    }
    if plot.cells {
        entries.push(("cell lanes", on()));
    }
    if plot.junction_reads > 1 {
        entries.push(("junction reads", plot.junction_reads.to_string()));
    }
    if let Some(viewpoint) = plot.viewpoint {
        entries.push(("viewpoint", (viewpoint + 1).to_string()));
    }
    if plot.splicing == Some(Splice::Groups) {
        entries.push(("splicing", "groups".to_owned()));
    }
    entries
}

/// The entries of the section of a track.
fn track_entries(track: &SavedTrack, base: &Path) -> Vec<(&'static str, String)> {
    let mut entries = match &track.location {
        Location::Made(key) => vec![("made", key.clone())],
        location => vec![("file", written(location, base))],
    };
    if let Some(name) = &track.name {
        entries.push(("name", name.clone()));
    }
    if let Some(over) = track.over {
        entries.push(("overlay", (over + 1).to_string()));
    }
    if let Some((other, operation)) = track.compare {
        entries.push(("compare", (other + 1).to_string()));
        entries.push(("math", operation.label().to_owned()));
    }
    if let Some(mode) = track.mode {
        entries.push(("mode", name(&MODES, mode).to_owned()));
    }
    entries.push(("color", name(&HUES, track.hue).to_owned()));
    if let Some(height) = track.height {
        entries.push(("height", height.to_string()));
    }
    if track.hidden {
        entries.push(("hidden", "on".to_owned()));
    }
    if let Some(folder) = &track.folder {
        entries.push(("folder", folder.clone()));
    }
    entries.extend(motif_entries(track.motifs.as_ref()));
    if let Some(names) = &track.species {
        entries.push(("species", names.join(" ")));
    }
    entries.extend(option_entries(track.options));
    entries.extend(plot_entries(&track.plot));
    if let Some(name) = &track.modification {
        entries.push(("methylation", name.clone()));
    }
    if let Some(name) = &track.baf {
        entries.push(("baf", name.clone()));
    }
    if let Some(group) = &track.ld {
        entries.push(("ld", group.clone()));
    }
    if let Some(lead) = track.lead {
        entries.push(("lead", (lead + 1).to_string()));
    }
    if let Some((place, sample)) = &track.phase {
        entries.push(("phase", format!("{} {sample}", place + 1)));
    }
    if let Some((first, second)) = track.depths {
        entries.push(("depths", format!("{} {}", first + 1, second + 1)));
    }
    if let Some(other) = track.splice_with {
        entries.push(("splicing", (other + 1).to_string()));
    }
    if let Some(other) = track.against {
        entries.push(("against", (other + 1).to_string()));
    }
    if let Some(name) = &track.normalization {
        entries.push(("normalization", name.clone()));
    }
    if !track.plot.colors {
        entries.push(("colors", "off".to_owned()));
    }
    entries.extend(track.filter.rules.iter().map(fields::entry));
    if let Some(label) = &track.filter.label {
        entries.push(("label", label.clone()));
    }
    entries.extend(track.reviews.lines().into_iter().map(|line| (REVIEW, line)));
    if let Some(declared) = &track.declared {
        entries.push(("type", declared.kind.clone()));
        if let Some(index) = &declared.index {
            entries.push(("index", written(index, base)));
        }
    }
    if let Some(lift) = &track.lift {
        entries.push(("lift", written(lift, base)));
    }
    if let Some((table, column)) = &track.cells {
        entries.push(("cells", written(table, base)));
        entries.push(("cell types", column.clone()));
    }
    let choice = &track.choice;
    for (key, field) in [
        (GROUP_SAMPLES, &choice.group),
        (SORT_SAMPLES, &choice.sort),
        (COLOR_SAMPLES, &choice.color),
    ] {
        if let Some(field) = field {
            entries.push((key, field.clone()));
        }
    }
    entries
}

/// A label of a session file. A label without a track or with a wrong place stays away.
fn saved_label(section: &Section) -> Option<SavedLabel> {
    let number = |text: &str| {
        let number = text.trim().parse::<f32>().ok();
        number.filter(|number| number.abs() <= FARTHEST)
    };
    let form = match section.value("shape")? {
        "text" => Form::Text,
        "arrow" => {
            let (right, down) = section.value("tail")?.split_once(',')?;
            Form::Arrow {
                right: number(right)?,
                down: number(down)?,
            }
        }
        "bracket" => Form::Bracket,
        _ => return None,
    };
    let track = section.value("track")?.parse::<usize>().ok()?;
    Some(SavedLabel {
        track: track.checked_sub(1)?,
        locus: section.value("locus")?.to_owned(),
        text: section.value("text").unwrap_or_default().to_owned(),
        hue: section.value("color").and_then(|name| find(&HUES, name)),
        top: number(section.value("top")?)?.max(0.0),
        form,
    })
}

fn label_entries(label: &SavedLabel) -> Vec<(&'static str, String)> {
    let mut entries = vec![
        ("track", (label.track + 1).to_string()),
        ("locus", label.locus.clone()),
    ];
    let shape = match label.form {
        Form::Text => "text",
        Form::Arrow { .. } => "arrow",
        Form::Bracket => "bracket",
    };
    entries.push(("shape", shape.to_owned()));
    entries.push(("top", label.top.to_string()));
    if let Form::Arrow { right, down } = label.form {
        entries.push(("tail", format!("{right}, {down}")));
    }
    if !label.text.is_empty() {
        entries.push(("text", label.text.clone()));
    }
    if let Some(hue) = label.hue {
        entries.push(("color", name(&HUES, hue).to_owned()));
    }
    entries
}

/// A note of a session file. A note without a track, without a text, or without a read or a variant
/// stays away.
fn saved_note(section: &Section) -> Option<SavedNote> {
    let item = match (section.value("read"), section.value("variant")) {
        (Some(name), _) => Item::Read(name.to_owned()),
        (None, Some(alleles)) => {
            let (reference, alternates) = alleles.split_once('>')?;
            Item::Variant(reference.to_owned(), alternates.to_owned())
        }
        (None, None) => return None,
    };
    let track = section.value("track")?.parse::<usize>().ok()?;
    Some(SavedNote {
        track: track.checked_sub(1)?,
        name: section
            .value("name")
            .map_or_else(|| item.words(), str::to_owned),
        item,
        locus: section.value("locus")?.to_owned(),
        text: section.value("text")?.to_owned(),
        hue: section.value("color").and_then(|name| find(&HUES, name)),
    })
}

fn note_entries(note: &SavedNote) -> Vec<(&'static str, String)> {
    let key = match note.item {
        Item::Read(_) => "read",
        Item::Variant(..) => "variant",
    };
    let words = note.item.words();
    let name_differs = note.name != words;
    let mut entries = vec![
        ("track", (note.track + 1).to_string()),
        ("locus", note.locus.clone()),
        (key, words),
    ];
    if name_differs {
        entries.push(("name", note.name.clone()));
    }
    entries.push(("text", note.text.clone()));
    if let Some(hue) = note.hue {
        entries.push(("color", name(&HUES, hue).to_owned()));
    }
    entries
}

/// An own feature of a session file. A feature without a track or a place stays away.
fn saved_feature(section: &Section) -> Option<SavedFeature> {
    let track = section.value("track")?.parse::<usize>().ok()?;
    let text = |key| section.value(key).unwrap_or_default().to_owned();
    let ranges = |key| read_ranges(section.value(key)?, Counting::One, u64::MAX);
    Some(SavedFeature {
        track: track.checked_sub(1)?,
        locus: section.value("locus")?.to_owned(),
        name: text("name"),
        model: Model {
            kind: text("type"),
            strand: match section.value("strand") {
                Some("forward") => Strand::Forward,
                Some("reverse") => Strand::Reverse,
                _ => Strand::Unknown,
            },
            parts: ranges("parts").unwrap_or_default(),
            coding: ranges("coding").and_then(|coding| coding.into_iter().reduce(Region::hull)),
        },
        hue: section.value("color").and_then(|name| find(&HUES, name)),
        note: text("note"),
    })
}

fn feature_entries(feature: &SavedFeature) -> Vec<(&'static str, String)> {
    let model = &feature.model;
    let strand = match model.strand {
        Strand::Forward => "forward",
        Strand::Reverse => "reverse",
        Strand::Unknown => "",
    };
    let coding = model.coding.as_slice();
    let hue = feature.hue.map(|hue| name(&HUES, hue));
    let entries = vec![
        ("track", (feature.track + 1).to_string()),
        ("locus", feature.locus.clone()),
        ("name", feature.name.clone()),
        ("type", model.kind.clone()),
        ("strand", strand.to_owned()),
        ("parts", ranges_text(&model.parts, Counting::One)),
        ("coding", ranges_text(coding, Counting::One)),
        ("note", feature.note.clone()),
        ("color", hue.unwrap_or_default().to_owned()),
    ];
    let filled = |entry: &(&str, String)| !entry.1.is_empty();
    entries.into_iter().filter(filled).collect()
}

fn section(name: &str, entries: Vec<(&str, String)>) -> Section {
    Section {
        name: name.to_owned(),
        entries: entries
            .into_iter()
            .map(|(key, value)| (key.to_owned(), value))
            .collect(),
    }
}

fn read(text: &str, base: &Path) -> Location {
    if Url::is_url(text)
        && let Ok(url) = Url::parse(text)
    {
        return Location::Url(url);
    }
    Location::File(absolute(text, base))
}

fn written(location: &Location, base: &Path) -> String {
    match location {
        Location::File(path) => relative(path, base),
        Location::Url(url) => url.to_string(),
        Location::Made(key) => key.clone(),
    }
}

fn relative(path: &Path, base: &Path) -> String {
    match path.strip_prefix(base) {
        Ok(inside) => inside
            .components()
            .map(|part| part.as_os_str().to_string_lossy())
            .collect::<Vec<_>>()
            .join("/"),
        Err(_) => path.display().to_string(),
    }
}

fn absolute(text: &str, base: &Path) -> PathBuf {
    let path = PathBuf::from(text);
    if path.is_absolute() || path.has_root() {
        path
    } else {
        base.join(path)
    }
}

pub fn name<T: Copy + PartialEq>(table: &[(&'static str, T)], value: T) -> &'static str {
    table
        .iter()
        .find(|(_, known)| *known == value)
        .map_or("", |(name, _)| name)
}

pub fn find<T: Copy>(table: &[(&str, T)], name: &str) -> Option<T> {
    table
        .iter()
        .find(|(known, _)| *known == name)
        .map(|(_, value)| *value)
}

/// The read and methylation options of a track section.
fn options(section: &Section) -> Options {
    let on = |key| section.value(key) == Some("on");
    Options {
        duplicates: on("duplicates"),
        clips: on("clips"),
        downsample: section.value("downsample") != Some("off"),
        group: section
            .value("group")
            .and_then(|name| {
                find(&GROUPS, name)
                    .or_else(|| Some(Grouping::Tag(tag(name.strip_prefix("tag ")?)?)))
                    .or_else(|| {
                        let count = name.strip_prefix("epiallele ")?.trim().parse().ok()?;
                        EPIALLELES
                            .contains(&count)
                            .then_some(Grouping::Epiallele(count))
                    })
                    .or_else(|| repeat_group(name))
            })
            .unwrap_or_default(),
        methyl: Methyl {
            code: 0,
            separate: section.value("strands") == Some("separate"),
        },
        mapq: section
            .value("mapq")
            .and_then(|text| text.parse().ok())
            .unwrap_or(0),
        kinds: Kinds {
            secondary: on("secondary"),
            supplementary: section.value("supplementary") != Some("off"),
            failed: on("failed"),
        },
        color: section.value("colorby").and_then(tag),
        contacts: Showing {
            normalization: None,
            ratio: on("ratio"),
        },
        table: match section.value("column") {
            Some("rows") => Pick::Rows,
            Some(text) => text
                .parse::<u16>()
                .ok()
                .and_then(|column| column.checked_sub(1))
                .map_or(Pick::Auto, Pick::Column),
            None => Pick::Auto,
        },
        turn: 0,
        mates: on("mates"),
        baf: None,
        ld: None,
        phase: None,
        cells: 0,
        depths: None,
        against: None,
    }
}

/// The entries of the read and methylation options that differ from the defaults.
fn option_entries(options: Options) -> Vec<(&'static str, String)> {
    let on = || "on".to_owned();
    let mut entries = Vec::new();
    if options.duplicates {
        entries.push(("duplicates", on()));
    }
    if options.mates {
        entries.push(("mates", on()));
    }
    if options.clips {
        entries.push(("clips", on()));
    }
    if !options.downsample {
        entries.push(("downsample", "off".to_owned()));
    }
    match options.group {
        Grouping::None => {}
        Grouping::Tag(tag) => entries.push(("group", format!("tag {}", tag_name(tag)))),
        Grouping::Epiallele(count) => entries.push(("group", format!("epiallele {count}"))),
        Grouping::Repeat(key) => {
            let span = key.span();
            let words = format!("repeat {} {} {}", span.start(), span.end(), key.motif());
            entries.push(("group", words));
        }
        group => entries.push(("group", name(&GROUPS, group).to_owned())),
    }
    if let Some(tag) = options.color {
        entries.push(("colorby", tag_name(tag)));
    }
    if options.contacts.ratio {
        entries.push(("ratio", on()));
    }
    match options.table {
        Pick::Auto => {}
        Pick::Column(column) => entries.push(("column", (u32::from(column) + 1).to_string())),
        Pick::Rows => entries.push(("column", "rows".to_owned())),
    }
    if options.methyl.separate {
        entries.push(("strands", "separate".to_owned()));
    }
    if options.mapq > 0 {
        entries.push(("mapq", options.mapq.to_string()));
    }
    if options.kinds.secondary {
        entries.push(("secondary", on()));
    }
    if !options.kinds.supplementary {
        entries.push(("supplementary", "off".to_owned()));
    }
    if options.kinds.failed {
        entries.push(("failed", on()));
    }
    entries
}

fn range(text: &str) -> Option<Scale> {
    let mut numbers = text.split_whitespace().map(|word| word.parse::<f32>().ok());
    let (Some(Some(min)), Some(Some(max)), None) = (numbers.next(), numbers.next(), numbers.next())
    else {
        return None;
    };
    Scale::between(min, max)
}

#[cfg(test)]
mod tests {
    use genie_core::{Model, Region, Strand};
    use std::path::{Path, PathBuf};

    use genie_render::alignments::Look;
    use genie_render::features::Mode;
    use genie_render::scene::Hue;
    use genie_render::signal::{Operation, Scale, Style};

    use genie_formats::fields::{Rule, Test};

    use genie_core::samples::Choice;

    use genie_core::Form;

    use super::{
        Saved, SavedFeature, SavedLabel, SavedNote, SavedRegion, SavedTrack, is_session,
        saved_label, saved_note,
    };
    use crate::export::Figure;
    use crate::location::Location;
    use crate::reading::{Frames, Reading};
    use crate::track::{Declared, Filter, Grouping, Kinds, Methyl, Options, Pick, Plot, Showing};

    fn base() -> PathBuf {
        PathBuf::from("/work/project")
    }

    fn rule(label: &str, test: Test) -> Rule {
        Rule {
            label: label.to_owned(),
            test,
        }
    }

    #[test]
    fn tracks_keep_their_filter_and_label() {
        let text = saved().text(&base());
        for line in [
            "keep = Clinical significance: Pathogenic",
            "least = Minor allele frequency: 0.05",
            "hide = Gene type: lncRNA",
            "most = Quality: 30",
            "label = Gene symbol",
        ] {
            assert!(text.contains(line), "{line}\n{text}");
        }
        assert_eq!(text.matches("keep =").count(), 1, "{text}");
    }

    fn ratios() -> Options {
        Options {
            contacts: Showing {
                normalization: None,
                ratio: true,
            },
            table: Pick::Column(5),
            ..Options::default()
        }
    }

    fn read_options() -> Options {
        Options {
            duplicates: true,
            clips: true,
            downsample: false,
            group: Grouping::Phase,
            methyl: Methyl {
                code: 0,
                separate: true,
            },
            mapq: 20,
            kinds: Kinds {
                secondary: true,
                supplementary: false,
                failed: true,
            },
            color: Some(*b"NM"),
            contacts: Showing::default(),
            table: Pick::Rows,
            turn: 0,
            mates: true,
            baf: None,
            ld: None,
            phase: None,
            cells: 0,
            depths: None,
            against: None,
        }
    }

    #[test]
    fn read_tracks_keep_their_tag_group_and_tag_colors() {
        let text = saved().text(&base());
        assert!(text.contains("colorby = NM"), "{text}");
        let mut tagged = saved();
        tagged.tracks[0].options.group = Grouping::Tag(*b"CB");
        let text = tagged.text(&base());
        assert!(text.contains("group = tag CB"), "{text}");
        assert_eq!(Saved::parse(&text, &base()), Ok(tagged));
    }

    fn labels() -> Vec<SavedLabel> {
        vec![
            SavedLabel {
                track: 1,
                locus: "chr1:1,201-1,201".to_owned(),
                text: "Peak = open".to_owned(),
                hue: Some(Hue::Purple),
                top: 12.5,
                form: Form::Arrow {
                    right: 40.0,
                    down: -20.25,
                },
            },
            SavedLabel {
                track: 0,
                locus: "chr2:11-20".to_owned(),
                text: String::new(),
                hue: None,
                top: 0.0,
                form: Form::Bracket,
            },
        ]
    }

    fn features() -> Vec<SavedFeature> {
        let region = Region::between;
        let model = Model {
            kind: "mRNA".to_owned(),
            strand: Strand::Reverse,
            parts: vec![region(1_000, 1_200), region(1_500, 1_800)],
            coding: Some(region(1_100, 1_700)),
        };
        let feature = |name: &str, model, hue, note: &str| SavedFeature {
            track: 1,
            locus: "chr1:1,001-1,800".to_owned(),
            name: name.to_owned(),
            model,
            hue,
            note: note.to_owned(),
        };
        vec![
            feature("tx = 1; a # b", model, Some(Hue::ALL[2]), "from the paper"),
            feature("peak", Model::new(""), None, ""),
        ]
    }

    fn notes() -> Vec<SavedNote> {
        vec![
            SavedNote {
                track: 0,
                item: genie_core::Item::Read("read7".to_owned()),
                name: "read7".to_owned(),
                locus: "chr1:11-20".to_owned(),
                text: "A paralog".to_owned(),
                hue: None,
            },
            SavedNote {
                track: 1,
                item: genie_core::Item::Variant("A".to_owned(), "<DEL>,G".to_owned()),
                name: "rs20".to_owned(),
                locus: "chr1:21-21".to_owned(),
                text: "Check = the parents".to_owned(),
                hue: Some(Hue::Green),
            },
        ]
    }

    fn saved() -> Saved {
        let chains = Location::File(base().join("chains").join("hg19ToHg38.over.chain.gz"));
        Saved {
            reference: Location::File(base().join("data").join("ref.fa.gz")),
            sizes: None,
            genome: None,
            locus: Some("chr1:51,971-52,030".to_owned()),
            reading: Reading {
                reverse: true,
                frames: Frames::Six,
            },
            tracks: vec![
                SavedTrack {
                    name: Some("Tumor A".to_owned()),
                    mode: Some(Mode::Squished),
                    hue: Hue::Blue,
                    height: Some(90.0),
                    options: read_options(),
                    plot: Plot {
                        look: Look {
                            mods: true,
                            difference: true,
                            ..Look::default()
                        },
                        ..Plot::default()
                    },
                    modification: Some("5hmC".to_owned()),
                    declared: Some(Declared {
                        kind: "bam".to_owned(),
                        index: Some(Location::File(base().join("index").join("reads.bai"))),
                    }),
                    ..SavedTrack::plain(Location::File(base().join("reads.bam")))
                },
                SavedTrack {
                    hue: Hue::Vermillion,
                    options: ratios(),
                    filter: Filter {
                        rules: vec![
                            rule("Clinical significance", Test::Keep("Pathogenic".to_owned())),
                            rule("Minor allele frequency", Test::AtLeast(0.05)),
                            rule("Gene type", Test::Hide("lncRNA".to_owned())),
                            rule("Quality", Test::AtMost(30.0)),
                        ],
                        label: Some("Gene symbol".to_owned()),
                    },
                    normalization: Some("KR".to_owned()),
                    choice: Choice {
                        group: Some("super_pop".to_owned()),
                        sort: Some("age".to_owned()),
                        color: Some("sex".to_owned()),
                    },
                    lift: Some(chains),
                    hidden: true,
                    ..SavedTrack::plain(Location::File(PathBuf::from("/elsewhere/genes.bed.gz")))
                },
                SavedTrack {
                    over: Some(0),
                    hue: Hue::Green,
                    height: Some(64.0),
                    plot: Plot {
                        style: Style::Line,
                        linked: true,
                        colors: false,
                        range: Some(Scale {
                            min: -1.5,
                            max: 50.0,
                        }),
                        ..Plot::default()
                    },
                    declared: Some(Declared {
                        kind: "bigWig".to_owned(),
                        index: None,
                    }),
                    folder: Some("Signals".to_owned()),
                    ..SavedTrack::plain(Location::File(base().join("coverage.bw")))
                },
            ],
            regions: vec![
                SavedRegion {
                    name: "promoter A".to_owned(),
                    locus: "chr1:1,201-1,450".to_owned(),
                    hue: Some(Hue::Green),
                    note: "open in brain, see Fig. 2".to_owned(),
                },
                SavedRegion {
                    name: "Region 2".to_owned(),
                    locus: "chr2:11-20".to_owned(),
                    ..SavedRegion::default()
                },
            ],
            labels: labels(),
            notes: notes(),
            features: Vec::new(),
            hubs: vec![
                Location::File(base().join("hubs").join("hub.txt")),
                Location::parse("https://example.org/hub.txt").unwrap(),
            ],
            samples: Some(Location::File(base().join("groups.tsv"))),
            figure: Figure::default(),
        }
    }

    #[test]
    fn links_follow_the_tracks_to_their_new_places() {
        let track = || SavedTrack {
            over: Some(0),
            compare: Some((1, Operation::Difference)),
            phase: Some((2, "NA1".to_owned())),
            depths: Some((0, 3)),
            splice_with: Some(3),
            against: Some(1),
            ..SavedTrack::plain(Location::File(PathBuf::from("a.bw")))
        };
        let moved = track().linked(|at| (at != 1).then_some(at + 10));
        let wanted = SavedTrack {
            over: Some(10),
            compare: None,
            phase: Some((12, "NA1".to_owned())),
            depths: Some((10, 13)),
            splice_with: Some(13),
            against: None,
            ..track()
        };
        assert_eq!(moved, wanted);
        assert_eq!(track().linked(|at| (at != 3).then_some(at)).depths, None);
        assert_eq!(track().linked(|at| (at != 0).then_some(at)).depths, None);

        let mut kept = moved;
        kept.take_links(track());
        let both = SavedTrack {
            compare: Some((1, Operation::Difference)),
            against: Some(1),
            ..wanted
        };
        assert_eq!(kept, both);
        let mut plain = SavedTrack::plain(track().location);
        plain.take_links(track());
        assert_eq!(plain, track());
        let mut groups = SavedTrack::plain(track().location);
        groups.plot.splicing = Some(crate::track::Splice::Groups);
        groups.take_links(track());
        assert_eq!(groups.splice_with, None);
    }

    #[test]
    fn sessions_keep_the_title_and_the_parts_of_figures() {
        let text = saved().text(&base());
        assert!(!text.contains("[figure]"), "{text}");
        let mut titled = saved();
        titled.figure = Figure {
            title: "TP53 promoter".to_owned(),
            scale: false,
            bands: false,
        };
        let text = titled.text(&base());
        for line in [
            "[figure]",
            "title = TP53 promoter",
            "scale bar = off",
            "region bands = off",
        ] {
            assert!(text.contains(line), "{line}\n{text}");
        }
        assert_eq!(Saved::parse(&text, &base()), Ok(titled));
    }

    #[test]
    fn sessions_keep_the_sample_table_and_the_sample_fields_of_tracks() {
        let text = saved().text(&base());
        for line in [
            "[samples]",
            "file = groups.tsv",
            "group samples = super_pop",
            "sort samples = age",
            "color samples = sex",
        ] {
            assert!(text.contains(line), "{line}\n{text}");
        }
        assert_eq!(Saved::parse(&text, &base()), Ok(saved()));
        let mut plain = saved();
        plain.samples = None;
        plain.tracks[1].choice = Choice::default();
        let text = plain.text(&base());
        assert!(!text.contains("samples"), "{text}");
        assert_eq!(Saved::parse(&text, &base()), Ok(plain));
    }

    #[test]
    fn hub_tracks_keep_their_type_and_sessions_keep_their_hubs() {
        let text = saved().text(&base());
        for line in [
            "type = bam",
            "index = index/reads.bai",
            "type = bigWig",
            "file = hubs/hub.txt",
            "file = https://example.org/hub.txt",
        ] {
            assert!(text.contains(line), "{line}\n{text}");
        }
        assert_eq!(text.matches("[hub]").count(), 2, "{text}");
        assert_eq!(text.matches("index =").count(), 1, "{text}");
    }

    #[test]
    fn read_tracks_keep_their_sashimi_plots() {
        let mut sashimi = saved();
        sashimi.tracks[0].plot.sashimi = true;
        sashimi.tracks[0].plot.junction_reads = 5;
        let text = sashimi.text(&base());
        assert!(text.contains("sashimi = on"), "{text}");
        assert!(text.contains("junction reads = 5"), "{text}");
        assert_eq!(Saved::parse(&text, &base()), Ok(sashimi));
        assert!(!saved().text(&base()).contains("sashimi"));
        let mut graph = saved();
        graph.tracks[0].plot.graph = true;
        let text = graph.text(&base());
        assert!(text.contains("graph = on"), "{text}");
        assert_eq!(Saved::parse(&text, &base()), Ok(graph));
    }

    #[test]
    fn read_tracks_keep_their_consensus() {
        let mut consensus = saved();
        consensus.tracks[0].plot.consensus = true;
        let text = consensus.text(&base());
        assert!(text.contains("consensus = on"), "{text}");
        assert_eq!(Saved::parse(&text, &base()), Ok(consensus));
        assert!(!saved().text(&base()).contains("consensus"));
    }

    #[test]
    fn read_tracks_keep_their_isoforms() {
        let mut isoforms = saved();
        isoforms.tracks[0].plot.isoforms = true;
        let text = isoforms.text(&base());
        assert!(text.contains("isoforms = on"), "{text}");
        assert_eq!(Saved::parse(&text, &base()), Ok(isoforms));
        assert!(!saved().text(&base()).contains("isoforms"));
    }

    #[test]
    fn motif_tracks_keep_their_motifs_and_their_p() {
        let mut motifs = saved();
        motifs.tracks[0].motifs = Some((vec!["MA0139.1".to_owned(), "MA0102.4".to_owned()], 0.001));
        motifs.tracks[1].motifs = Some((Vec::new(), 0.0001));
        let text = motifs.text(&base());
        assert!(text.contains("motifs = MA0139.1 MA0102.4"), "{text}");
        assert!(text.contains("p = 0.001\n"), "{text}");
        assert!(text.contains("motifs = all"), "{text}");
        assert_eq!(Saved::parse(&text, &base()), Ok(motifs));
        assert!(!saved().text(&base()).contains("motifs ="));
    }

    #[test]
    fn species_tracks_keep_their_picked_species() {
        let mut species = saved();
        species.tracks[0].species = Some(vec!["panTro6".to_owned(), "mm39".to_owned()]);
        let text = species.text(&base());
        assert!(text.contains("species = panTro6 mm39\n"), "{text}");
        assert_eq!(Saved::parse(&text, &base()), Ok(species));
        assert!(!saved().text(&base()).contains("species"));
        let text = "[session]\nreference = ref.fa\n[track]\nfile = a.maf\nspecies = \n";
        let parsed = Saved::parse(text, &base()).unwrap();
        assert_eq!(parsed.tracks[0].species, None);
    }

    #[test]
    fn variant_tracks_keep_their_review_marks() {
        use genie_core::review::{Key, Review, Verdict};
        let mut reviewed = saved();
        let key = Key {
            contig: "chr1".to_owned(),
            position: 20,
            reference: "A".to_owned(),
            alternates: "G".to_owned(),
        };
        let review = Review {
            verdict: Verdict::Unsure,
            id: "rs21".to_owned(),
            note: "low MAPQ; look at = signs".to_owned(),
        };
        reviewed.tracks[1].reviews.set(key, Some(review));
        let text = reviewed.text(&base());
        let line = "review = unsure chr1 21 A G rs21 low MAPQ; look at = signs";
        assert!(text.contains(line), "{text}");
        assert_eq!(Saved::parse(&text, &base()), Ok(reviewed));
        assert!(!saved().text(&base()).contains("review ="));
    }

    #[test]
    fn tracks_made_from_the_reference_keep_what_they_show() {
        let mut made = saved();
        made.tracks[0].location = Location::Made("sites EcoRI G^AATTC".to_owned());
        made.tracks[1].location = Location::Made("gc 100".to_owned());
        let text = made.text(&base());
        assert!(text.contains("made = sites EcoRI G^AATTC"), "{text}");
        assert!(text.contains("made = gc 100"), "{text}");
        assert!(!text.contains("file = gc 100"), "{text}");
        assert_eq!(Saved::parse(&text, &base()), Ok(made));
    }

    #[test]
    fn depth_ratio_tracks_keep_the_places_of_their_read_tracks() {
        let mut ratio = saved();
        ratio.tracks[1].location = Location::Made("depth ratio 7".to_owned());
        ratio.tracks[1].depths = Some((0, 2));
        let text = ratio.text(&base());
        assert!(text.contains("made = depth ratio 7"), "{text}");
        assert!(text.contains("depths = 1 3"), "{text}");
        assert_eq!(Saved::parse(&text, &base()), Ok(ratio));
        for broken in ["depths = 1", "depths = 0 2", "depths = a b"] {
            let text =
                format!("[session]\nreference = ref.fa\n[track]\nmade = depth ratio 1\n{broken}\n");
            let parsed = Saved::parse(&text, &base()).unwrap();
            assert_eq!(parsed.tracks[0].depths, None, "{broken}");
        }
    }

    /// A read track grouped by the alleles of a tandem repeat keeps the place and the motif of
    /// the repeat.
    #[test]
    fn read_tracks_keep_the_repeat_of_their_alleles() {
        use crate::track::RepeatKey;
        let mut repeat = saved();
        let span = genie_core::Region::between(3_074_876, 3_074_933);
        let key = RepeatKey::new(span, "CAG").unwrap();
        repeat.tracks[0].options.group = Grouping::Repeat(key);
        let text = repeat.text(&base());
        assert!(
            text.contains("group = repeat 3074876 3074933 CAG"),
            "{text}"
        );
        assert_eq!(Saved::parse(&text, &base()), Ok(repeat));
        for broken in [
            "repeat 10 5 CAG",
            "repeat 1 9 XYZ",
            "repeat 1 9",
            "repeat a b CAG",
        ] {
            let text =
                format!("[session]\nreference = ref.fa\n[track]\nfile = a.bam\ngroup = {broken}\n");
            let parsed = Saved::parse(&text, &base()).unwrap();
            assert_eq!(parsed.tracks[0].options.group, Grouping::None, "{broken}");
        }
    }

    /// A read track grouped by epiallele keeps the number of its epialleles, from 2 to 4.
    #[test]
    fn read_tracks_keep_their_epialleles() {
        let mut epialleles = saved();
        epialleles.tracks[0].options.group = Grouping::Epiallele(3);
        let text = epialleles.text(&base());
        assert!(text.contains("group = epiallele 3"), "{text}");
        assert_eq!(Saved::parse(&text, &base()), Ok(epialleles));
        for broken in ["epiallele 1", "epiallele 9", "epiallele"] {
            let text =
                format!("[session]\nreference = ref.fa\n[track]\nfile = a.bam\ngroup = {broken}\n");
            let parsed = Saved::parse(&text, &base()).unwrap();
            assert_eq!(parsed.tracks[0].options.group, Grouping::None, "{broken}");
        }
    }

    /// A read track keeps the splicing difference of its groups, or the place of the read
    /// track that it compares its splicing with.
    #[test]
    fn read_tracks_keep_their_splicing_differences() {
        let mut groups = saved();
        groups.tracks[0].plot.splicing = Some(crate::track::Splice::Groups);
        let text = groups.text(&base());
        assert!(text.contains("splicing = groups"), "{text}");
        assert_eq!(Saved::parse(&text, &base()), Ok(groups));
        let mut other = saved();
        other.tracks[0].splice_with = Some(1);
        let text = other.text(&base());
        assert!(text.contains("splicing = 2"), "{text}");
        assert_eq!(Saved::parse(&text, &base()), Ok(other));
        assert!(!saved().text(&base()).contains("splicing"));
        for broken in ["splicing = 0", "splicing = all"] {
            let text = format!("[session]\nreference = ref.fa\n[track]\nfile = a.bam\n{broken}\n");
            let parsed = Saved::parse(&text, &base()).unwrap();
            assert_eq!(parsed.tracks[0].splice_with, None, "{broken}");
            assert_eq!(parsed.tracks[0].plot.splicing, None, "{broken}");
        }
    }

    #[test]
    fn variant_tracks_keep_the_track_that_they_compare_with() {
        let mut compared = saved();
        compared.tracks[0].against = Some(1);
        compared.tracks[1].against = Some(0);
        let text = compared.text(&base());
        for line in ["against = 2", "against = 1"] {
            assert!(text.contains(line), "{text}");
        }
        assert_eq!(Saved::parse(&text, &base()), Ok(compared));
        assert!(!saved().text(&base()).contains("against"));
        for broken in ["against = 0", "against = b.vcf"] {
            let text = format!("[session]\nreference = ref.fa\n[track]\nfile = a.vcf\n{broken}\n");
            let parsed = Saved::parse(&text, &base()).unwrap();
            assert_eq!(parsed.tracks[0].against, None, "{broken}");
        }
    }

    #[test]
    fn read_tracks_keep_their_cell_table_and_its_column() {
        let mut cells = saved();
        let table = Location::File(base().join("pbmc").join("meta.csv"));
        cells.tracks[0].cells = Some((table, "cell_type".to_owned()));
        cells.tracks[0].options.group = Grouping::Cell;
        cells.tracks[0].plot.cells = true;
        let text = cells.text(&base());
        assert!(text.contains("cells = pbmc/meta.csv"), "{text}");
        assert!(text.contains("cell types = cell_type"), "{text}");
        assert!(text.contains("group = cell type"), "{text}");
        assert!(text.contains("cell lanes = on"), "{text}");
        assert_eq!(Saved::parse(&text, &base()), Ok(cells));
    }

    #[test]
    fn lifted_tracks_keep_their_chain_file() {
        let text = saved().text(&base());
        assert!(
            text.contains("lift = chains/hg19ToHg38.over.chain.gz"),
            "{text}"
        );
        assert_eq!(text.matches("lift =").count(), 1, "{text}");
        assert_eq!(text.matches("hidden = on").count(), 1, "{text}");
        assert_eq!(text.matches("folder = Signals").count(), 1, "{text}");
        assert_eq!(Saved::parse(&text, &base()), Ok(saved()));
    }

    #[test]
    fn sessions_keep_addresses_as_written() {
        let mut saved = saved();
        saved.reference = Location::parse("https://example.org/hg38.2bit").unwrap();
        saved.sizes = Location::parse("https://example.org/hg38.chrom.sizes.txt").ok();
        saved.tracks[0].location = Location::parse("https://example.org/a.bam?k=1").unwrap();
        let text = saved.text(&base());
        assert!(
            text.contains("reference = https://example.org/hg38.2bit"),
            "{text}"
        );
        assert!(
            text.contains("sizes = https://example.org/hg38.chrom.sizes.txt"),
            "{text}"
        );
        assert!(
            text.contains("file = https://example.org/a.bam?k=1"),
            "{text}"
        );
        assert_eq!(Saved::parse(&text, &base()), Ok(saved));
    }

    #[test]
    fn sessions_keep_the_genome() {
        let mut saved = saved();
        saved.genome = Some("hg38".to_owned());
        let text = saved.text(&base());
        assert!(text.contains("genome = hg38"), "{text}");
        assert_eq!(Saved::parse(&text, &base()), Ok(saved));
        assert!(!self::saved().text(&base()).contains("genome ="));
    }

    #[test]
    fn regions_are_sections_with_a_locus_and_a_name() {
        let text = saved().text(&base());
        assert_eq!(text.matches("[region]").count(), 2, "{text}");
        assert!(text.contains("locus = chr1:1,201-1,450"), "{text}");
        assert!(text.contains("name = promoter A"), "{text}");
        assert!(
            text.contains("color = green\nnote = open in brain, see Fig. 2"),
            "{text}"
        );
        assert_eq!(text.matches("note = ").count(), 1, "{text}");
    }

    /// The other tests read this session again and compare all of it.
    #[test]
    fn labels_are_sections_with_a_track_a_shape_and_a_place() {
        let text = saved().text(&base());
        let arrow = "[label]\ntrack = 2\nlocus = chr1:1,201-1,201\nshape = arrow\ntop = 12.5\n\
                     tail = 40, -20.25\ntext = Peak = open\ncolor = purple\n";
        assert!(text.contains(arrow), "{text}");
        let label = |entries: &[(&str, &str)]| {
            let entries = entries
                .iter()
                .map(|(key, value)| (*key, (*value).to_owned()));
            saved_label(&super::section("label", entries.collect()))
        };
        let place = [("track", "1"), ("locus", "chr1:5-6"), ("top", "3")];
        let with = |more: &[(&'static str, &'static str)]| label(&[&place[..], more].concat());
        assert!(with(&[("shape", "text")]).is_some());
        assert!(with(&[("shape", "arrow"), ("tail", "1, 2")]).is_some());
        // A label that nobody can place does not come back.
        assert_eq!(with(&[("shape", "arrow")]), None);
        assert_eq!(with(&[("shape", "arrow"), ("tail", "1, inf")]), None);
        assert_eq!(with(&[("shape", "star")]), None);
        assert_eq!(
            label(&[
                ("track", "0"),
                ("locus", "chr1:5-6"),
                ("top", "3"),
                ("shape", "text")
            ]),
            None
        );
    }

    #[test]
    fn notes_are_sections_with_their_read_or_their_variant() {
        let text = saved().text(&base());
        let read = "[note]\ntrack = 1\nlocus = chr1:11-20\nread = read7\ntext = A paralog\n";
        assert!(text.contains(read), "{text}");
        let variant = "[note]\ntrack = 2\nlocus = chr1:21-21\nvariant = A><DEL>,G\nname = rs20\n\
                       text = Check = the parents\ncolor = green\n";
        assert!(text.contains(variant), "{text}");
        let with = |more: &[(&str, &str)]| {
            let place = [("track", "1"), ("locus", "chr1:5-6"), ("text", "a note")];
            let entries = place.iter().chain(more);
            let entries = entries.map(|(key, value)| (*key, (*value).to_owned()));
            saved_note(&super::section("note", entries.collect()))
        };
        assert!(with(&[("read", "read7")]).is_some());
        // Without a name, the note has the words of its variant.
        let name = with(&[("variant", "A>G")]).map(|note| note.name);
        assert_eq!(name.as_deref(), Some("A>G"));
        // Without a read and a variant, the note does not come back.
        assert_eq!(with(&[]), None);
        assert_eq!(with(&[("variant", "A")]), None);
    }

    #[test]
    fn tracks_keep_a_new_name() {
        let text = saved().text(&base());
        assert!(text.contains("name = Tumor A"), "{text}");
        assert_eq!(text.matches("name = ").count(), 4, "{text}");
    }

    #[test]
    fn sessions_read_back_what_they_write() {
        let saved = saved();
        assert_eq!(Saved::parse(&saved.text(&base()), &base()), Ok(saved));
    }

    #[test]
    fn read_tracks_keep_their_quick_filters() {
        let text = saved().text(&base());
        for line in [
            "mapq = 20",
            "secondary = on",
            "supplementary = off",
            "failed = on",
        ] {
            assert!(text.contains(line), "{line}\n{text}");
        }
        assert_eq!(text.matches("mapq =").count(), 1, "{text}");
    }

    #[test]
    fn signal_tracks_keep_their_style_and_shared_scale() {
        let text = saved().text(&base());
        assert!(text.contains("style = line"), "{text}");
        assert!(text.contains("scale = shared"), "{text}");
        assert!(text.contains("range = -1.5 50"), "{text}");
        assert!(text.contains("overlay = 1"), "{text}");
        assert_eq!(text.matches("style =").count(), 1, "{text}");
        assert_eq!(text.matches("pairs = off").count(), 1, "{text}");
        assert_eq!(text.matches("modifications = on").count(), 1, "{text}");
        assert_eq!(text.matches("group = phase").count(), 1, "{text}");
        assert_eq!(text.matches("colors = off").count(), 1, "{text}");
    }

    #[test]
    fn files_beside_the_session_are_relative() {
        let text = saved().text(&base());
        assert!(text.contains("reference = data/ref.fa.gz"), "{text}");
        assert!(text.contains("file = reads.bam"), "{text}");
        assert!(text.contains("file = /elsewhere/genes.bed.gz"), "{text}");
        let moved = Saved::parse(&text, Path::new("/moved")).unwrap();
        let moved_reference = Location::File(Path::new("/moved").join("data/ref.fa.gz"));
        assert_eq!(moved.reference, moved_reference);
    }

    #[test]
    fn sessions_need_a_reference() {
        let error = Saved::parse("[session]\nlocus = chr1\n", &base()).unwrap_err();
        assert_eq!(error, "The session file has no reference sequence.");
    }

    #[test]
    fn knows_session_files_by_name() {
        assert!(is_session(Path::new("/a/b.genie")));
        assert!(is_session(Path::new("B.GENIE")));
        assert!(!is_session(Path::new("b.fa")));
    }

    #[test]
    fn own_features_are_sections() {
        let saved = Saved {
            features: features(),
            ..saved()
        };
        let base = Path::new("data");
        let text = saved.text(base);
        let parts = "parts = 1,001-1,200, 1,501-1,800\ncoding = 1,101-1,700\n";
        assert!(text.contains(parts), "{text}");
        let back = Saved::parse(&text, base).unwrap();
        assert_eq!(back.features, saved.features);
    }
}
