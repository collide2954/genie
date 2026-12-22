//! The file of the web viewer. The export dialog writes it from the view, for a web page or for a
//! document of Quarto.

use std::collections::HashSet;
use std::path::PathBuf;
use std::sync::Arc;

use genie_core::contact::ContactMap;
use genie_core::interaction::Interaction;
use genie_core::variant::Variant;
use genie_core::{Counting, Feature, Form, Hue, Item, Locus, Mark, Place, Region, Span};
use genie_formats::fields::{Field, Rule};
use genie_formats::json::Json;
use genie_formats::{bed, bedpe, contacts, signals, vcf};
use genie_render::features::MODES;
use genie_render::signal::Style;
use iced::Task;

use crate::page::data_url;
use crate::paths::file_name;
use crate::reference::Reference;
use crate::saved::HUES;
use crate::track::{self, Content, Format, Grouping, Lift, Loaded, Source, Track, feature_fields};
use crate::webpage;

use super::{Genie, Message, Output, Session};

/// The most bases of a page. Each base is a letter of the file. A wider page has the length of its
/// piece of the reference and no bases.
const MOST: u64 = 1_000_000;
const TOO_WIDE: &str =
    "The web viewer cannot show the whole genome. Go to a locus, then export again.";
const VIEWPOINTS: &str = "The file does not have the virtual 4C of a Hi-C track.";
const FIRST: &str = "The file has only the first locus.";
const OVERLAID: &str = "The overlaid tracks have lanes of their own in the file, because the web \
    viewer has no overlays.";
const COMPARED: &str = "The tracks with a comparison show only their own data in the file, because \
    the web viewer has no comparisons.";

/// The keys and the values of an object of the file.
type Options = Vec<(&'static str, Json)>;

/// A page of the web viewer, still without the bases of its reference, the reads of its read
/// tracks and the values of its signals.
#[derive(Debug)]
pub(super) struct Page {
    contig: usize,
    name: String,
    region: Region,
    options: Options,
    /// The options of each track, with the data that a track still needs from its file.
    pub(super) tracks: Vec<(Options, Option<Pending>)>,
    /// What the page does not have, in sentences for the user.
    pub(super) note: String,
}

/// The data that a page cuts from the file of a track, with the options of the track.
#[derive(Debug)]
pub(super) struct Pending {
    source: Arc<Source>,
    /// The name of the contig of the page in the file.
    contig: String,
    options: track::Options,
    kind: Kind,
}

#[derive(Debug)]
enum Kind {
    /// The reads that pass the rules of a read track. The region of the reads that the app loaded
    /// sets how many reads it keeps.
    Reads { loaded: Region, rules: Vec<Rule> },
    /// The values of a signal, through the lift of the track.
    Signal(Option<Arc<Lift>>),
}

impl Pending {
    /// The options with the data of the track in a region of the contig of a page. The contig has
    /// its name in the page. `bases` gives the bases of a region, which a CRAM file needs.
    fn cut(
        &self,
        (name, region): (&str, Region),
        bases: impl FnMut(Region) -> Result<Vec<u8>, String>,
    ) -> Result<Options, String> {
        let (source, contig) = (&self.source, self.contig.as_str());
        let found = match &self.kind {
            Kind::Reads { loaded, rules } => {
                let kept = (self.options, &rules[..]);
                let cut = track::cut(source, (contig, name), (region, *loaded), kept, bases);
                cut.map(|cut| {
                    vec![
                        ("coverage", data_url(&cut.counts)),
                        ("data", data_url(&cut.bam)),
                    ]
                })
            }
            Kind::Signal(lift) => {
                let place = (contig, region);
                let found = track::cut_signal(source, lift.as_deref(), place, self.options);
                found.map(|found| vec![("data", data_url(&signals::write(name, &found)))])
            }
        };
        found.map_err(|error| format!("{}: {error}", source.name))
    }
}

impl Page {
    /// The text of the file, with the bases from the reference, and the reads and the values from
    /// the files of the tracks.
    pub(super) fn text(self, reference: &Reference) -> Result<String, String> {
        let mut piece = vec![
            ("name", words(&self.name)),
            ("start", Json::Number((self.region.start() + 1) as f64)),
        ];
        if self.region.len() > MOST {
            piece.push(("length", Json::Number(self.region.len() as f64)));
        } else {
            let bases = reference.fetch(self.contig, self.region)?;
            piece.push(("sequence", words(&String::from_utf8_lossy(&bases))));
        }
        let piece = object(piece);
        let mut options = self.options;
        options.insert(0, ("reference", piece));
        let length = reference.assembly.contigs()[self.contig].length;
        let bases = |window: Region| reference.fetch(self.contig, window.clamp_to(length));
        let mut tracks = Vec::with_capacity(self.tracks.len());
        for (mut track, pending) in self.tracks {
            if let Some(pending) = pending {
                track.extend(pending.cut((&self.name, self.region), bases)?);
            }
            tracks.push(object(track));
        }
        options.push(("tracks", Json::List(tracks)));
        Ok(object(options).write())
    }

    /// The page with a part of it in view at the start, and without its first line. The page of a
    /// report has its words in the table.
    pub(super) fn close_up(mut self, part: Region) -> Self {
        let locus = Locus {
            name: self.name.clone(),
            span: Span::Region(part),
        };
        let locus = Json::Text(Counting::One.write(&locus));
        self.options.retain(|(key, _)| *key != "title");
        self.options
            .extend([("locus", locus), ("caption", Json::Bool(false))]);
        self
    }

    fn save(self, reference: &Reference, path: PathBuf) -> Result<PathBuf, String> {
        std::fs::write(&path, self.text(reference)?)
            .map_err(|error| format!("The file could not be saved. {error}"))?;
        Ok(path)
    }

    /// Saves the web page of the view, with the web viewer in it.
    fn save_page(self, reference: &Reference, path: PathBuf) -> Result<PathBuf, String> {
        let title = self.title();
        let page = webpage::html(&self.text(reference)?, &title)?;
        std::fs::write(&path, page)
            .map_err(|error| format!("The web page could not be saved. {error}"))?;
        Ok(path)
    }

    /// The title of the web page of the view. It is the title of the figure, or the locus.
    pub(super) fn title(&self) -> String {
        let title = self
            .options
            .iter()
            .find_map(|(key, value)| match (*key, value) {
                ("title", Json::Text(title)) => Some(title.clone()),
                _ => None,
            });
        title.unwrap_or_else(|| {
            let locus = Locus {
                name: self.name.clone(),
                span: Span::Region(self.region),
            };
            locus.to_string()
        })
    }
}

impl Genie {
    /// Writes the view to a web page, or to a file for the web viewer.
    pub(super) fn export_page(&mut self, path: Option<PathBuf>) -> Task<Message> {
        let (Some(path), Some(session)) = (path, &self.session) else {
            return Task::none();
        };
        let reference = Arc::clone(&session.reference);
        let web = self.output == Output::Page;
        match session.page() {
            Ok(mut page) => {
                let note = std::mem::take(&mut page.note);
                Task::perform(
                    async move {
                        if web {
                            page.save_page(&reference, with_end(path, "html"))
                        } else {
                            page.save(&reference, with_end(path, "json"))
                        }
                    },
                    move |result| Message::PageExported(result, note.clone()),
                )
            }
            Err(fault) => {
                self.warn(fault);
                Task::none()
            }
        }
    }

    pub(super) fn page_exported(
        &mut self,
        result: Result<PathBuf, String>,
        note: &str,
    ) -> Task<Message> {
        match result {
            Ok(path) if note.is_empty() => {
                return self.inform(format!("Saved {}.", file_name(&path)));
            }
            Ok(path) => self.warn(format!("Saved {}. {note}", file_name(&path))),
            Err(fault) => self.warn(fault),
        }
        Task::none()
    }
}

impl Session {
    /// The page of the view for the web viewer. With more than one locus side by side, it has the
    /// first.
    pub(super) fn page(&self) -> Result<Page, String> {
        let view = View {
            session: self,
            contig: self.contig,
            name: &self.reference.assembly.contigs()[self.contig].name,
            region: self.viewport.visible(),
        };
        if self.genome {
            return Err(TOO_WIDE.to_owned());
        }
        // An overlay on a hidden track does not show.
        let hidden = |id: u64| {
            let mut tracks = self.tracks.iter();
            tracks.any(|track| track.id == id && track.hidden)
        };
        let shown = || {
            let tracks = self.tracks.iter();
            tracks.filter(|track| !track.hidden && !track.over.is_some_and(hidden))
        };
        let samples = view.samples(shown());
        let (mut tracks, mut wide) = (Vec::new(), 0);
        for track in shown() {
            if is_signal(track) {
                tracks.push(view.signal(track)?);
            } else if !track.source.has_reads() {
                let options = view.track(track, samples.is_some())?;
                tracks.extend(options.map(|options| (options, None)));
            } else if view.region.len() > self.drawing.span(track) {
                wide += 1;
            } else {
                tracks.extend(view.reads(track)?);
            }
        }
        let mut notes = Vec::new();
        notes.extend(
            left_out(shown().count() - tracks.len() - wide, "track").map(|left| {
                format!(
                    "{left} not in the file, because the web viewer shows only features, variants, \
                 reads, signals, Hi-C maps and links."
                )
            }),
        );
        notes.extend(left_out(wide, "read track").map(|left| {
            format!("{left} not in the file, because the view is too wide for reads.")
        }));
        let overlaid = shown().any(|track| track.over.is_some());
        let compared =
            shown().any(|track| track.plot.math.is_some() || track.options.against.is_some());
        notes.extend(overlaid.then(|| OVERLAID.to_owned()));
        notes.extend(compared.then(|| COMPARED.to_owned()));
        let viewpoint = shown().any(|track| track.plot.viewpoint.is_some());
        notes.extend(viewpoint.then(|| VIEWPOINTS.to_owned()));
        notes.extend((self.count() > 1).then(|| FIRST.to_owned()));
        let mut options = Vec::new();
        options.extend(self.figure.title().map(|title| ("title", words(title))));
        options.push(("label", words(&self.reference.label())));
        options.extend(view.regions());
        options.extend(samples.map(|samples| ("samples", samples)));
        Ok(Page {
            contig: view.contig,
            name: view.name.to_owned(),
            region: view.region,
            options,
            tracks,
            note: notes.join(" "),
        })
    }
}

/// The start of the sentence about some tracks that a page leaves out, such as "2 tracks are".
/// Nothing when it leaves none out.
fn left_out(count: usize, kind: &str) -> Option<String> {
    match count {
        0 => None,
        1 => Some(format!("1 {kind} is")),
        count => Some(format!("{count} {kind}s are")),
    }
}

/// True for a track of a signal. It is a file of values, or a table that shows a column of
/// numbers.
fn is_signal(track: &Track) -> bool {
    match &track.source.format {
        Format::Signal(_) => true,
        Format::Columns(file) => file.shown(track.options.table).is_some(),
        _ => false,
    }
}

/// The part of a session that goes in a page.
struct View<'a> {
    session: &'a Session,
    contig: usize,
    name: &'a str,
    region: Region,
}

impl View<'_> {
    /// True for bases in view or at an edge of the view, as in the images of the app.
    fn has(&self, span: Region) -> bool {
        span.start() <= self.region.end() && span.end() >= self.region.start()
    }

    /// Some bases as a locus from 1, as the web viewer reads it.
    fn locus(&self, span: Region) -> (&'static str, Json) {
        let locus = Locus {
            name: self.name.to_owned(),
            span: Span::Region(span),
        };
        ("locus", Json::Text(Counting::One.write(&locus)))
    }

    /// An option with the annotations that `read` gives, or nothing without annotations in view.
    fn marks<'m>(
        &self,
        key: &'static str,
        marks: impl Iterator<Item = &'m Mark>,
        read: impl Fn(&Mark) -> Option<Options>,
    ) -> Option<(&'static str, Json)> {
        if !self.session.figure.bands {
            return None;
        }
        let shown = marks.filter(|mark| mark.shows() && self.has(mark.span));
        let list: Vec<Json> = shown
            .filter_map(|mark| {
                let mut options = vec![self.locus(mark.span)];
                options.extend(read(mark)?);
                options.extend(mark.hue.map(color));
                Some(object(options))
            })
            .collect();
        (!list.is_empty()).then_some((key, Json::List(list)))
    }

    fn regions(&self) -> Option<(&'static str, Json)> {
        let marks = self.session.marks.on(self.contig);
        self.marks("regions", marks, |mark| {
            let mut options = vec![("name", words(&mark.name))];
            options.extend((!mark.note.is_empty()).then(|| ("note", words(&mark.note))));
            Some(options)
        })
    }

    /// The sample table for the samples of some tracks. None when no sample is in the table.
    fn samples<'t>(&self, tracks: impl Iterator<Item = &'t Track>) -> Option<Json> {
        let table = &self.session.samples.as_ref()?.table;
        let mut data = format!("sample\t{}\n", table.columns.join("\t"));
        let head = data.len();
        let mut known = HashSet::new();
        for sample in tracks.flat_map(|track| track.source.samples()) {
            let values = (0..table.columns.len()).map(|column| table.value(sample, column));
            let values: Vec<Option<&str>> = values.collect();
            if known.insert(sample) && values.iter().any(Option::is_some) {
                let values = values.into_iter().map(Option::unwrap_or_default);
                let line: Vec<String> =
                    std::iter::once(&**sample).chain(values).map(cell).collect();
                data.push_str(&line.join("\t"));
                data.push('\n');
            }
        }
        (data.len() > head).then(|| {
            object(vec![
                ("name", words("samples.tsv")),
                ("data", Json::Text(data)),
            ])
        })
    }

    /// The options of a track, or nothing when the web viewer cannot show the track. `table` is
    /// true when the page has a sample table.
    fn track(&self, track: &Track, table: bool) -> Result<Option<Options>, String> {
        let shown = matches!(
            track.source.format,
            Format::Features(_) | Format::Variants(_) | Format::Contacts(_) | Format::Links(_)
        );
        if !shown {
            return Ok(None);
        }
        let data = self.data(track)?;
        let mut options = vec![("name", words(&track.name))];
        if !matches!(track.source.format, Format::Contacts(_)) {
            options.push(color(track.hue));
        }
        let mode = MODES.iter().find(|(_, mode)| Some(*mode) == track.mode);
        options.extend(mode.map(|(name, _)| ("mode", words(name))));
        options.extend(track.height.map(|height| ("height", pixels(height))));
        options.extend(match &data.content {
            Content::Features(annotation) => self.features(track, &annotation.features),
            Content::Variants(calls) => self.variants(track, &calls.variants, table),
            Content::Contacts(found) => self.contacts(track, found),
            Content::Links(found) => self.links(track, found),
            _ => return Ok(None),
        });
        Ok(Some(options))
    }

    /// The data of a track for all of the view.
    fn data<'t>(&self, track: &'t Track) -> Result<&'t Loaded, String> {
        let whole = |region: Region| {
            region.start() <= self.region.start() && region.end() >= self.region.end()
        };
        let data = track.slot(0).data(self.contig);
        data.filter(|data| whole(data.region)).ok_or_else(|| {
            format!(
                "{} has no data for this view. Wait for its data, zoom in or hide the track. Then \
                 export again.",
                track.name
            )
        })
    }

    /// The options of a read track, with the reads that the page cuts from the file of the
    /// track. Nothing for a file without the contig of the page. The page gets a BAM file with
    /// the reads, also for a CRAM file.
    fn reads(&self, track: &Track) -> Result<Option<(Options, Option<Pending>)>, String> {
        let contig = track.contigs.get(self.contig).cloned().flatten();
        let (Format::Reads(_), Some(contig)) = (&track.source.format, contig) else {
            return Ok(None);
        };
        let loaded = self.data(track)?.region;
        let mut options = vec![("name", words(&track.name)), ("type", words("bam"))];
        // The page has the mode of the app, which depends on all the loaded reads.
        let mode = track.mode_at(0, self.contig);
        let mode = MODES.iter().find(|(_, one)| *one == mode);
        options.extend(mode.map(|(name, _)| ("mode", words(name))));
        options.extend(track.height.map(|height| ("height", pixels(height))));
        // The file has the haplotypes of the HP tags, but not those of a variant track.
        let phased = track.options.group == Grouping::Phase && track.options.phase.is_none();
        options.extend(phased.then(|| ("group", words("phase"))));
        let consensus = track.plot.consensus;
        options.extend(consensus.then_some(("consensus", Json::Bool(true))));
        options.extend(self.labels(track));
        let pending = Pending {
            source: Arc::clone(&track.source),
            contig,
            options: track.options,
            kind: Kind::Reads {
                loaded,
                rules: track.filter.rules.clone(),
            },
        };
        Ok(Some((options, Some(pending))))
    }

    /// The options of a track of a signal, with the values that the page cuts from the file of the
    /// track. The page gets the data of a bigWig track, also for other files. A file without the
    /// contig of the page gives an empty lane, as in the app.
    fn signal(&self, track: &Track) -> Result<(Options, Option<Pending>), String> {
        let contig = track.contigs.get(self.contig).cloned().flatten();
        if contig.is_some() || track.lifting.is_some() {
            self.data(track)?;
        }
        let plot = &track.plot;
        let mut options = vec![
            ("name", words(&track.name)),
            ("type", words("bigwig")),
            color(track.hue),
        ];
        options.extend((plot.style == Style::Line).then(|| ("style", words("line"))));
        options.extend(plot.linked.then(|| ("scale", words("shared"))));
        options.extend(plot.range.map(|range| {
            let ends = [range.min, range.max].map(shortest);
            ("range", Json::List(ends.to_vec()))
        }));
        options.extend(track.height.map(|height| ("height", pixels(height))));
        options.extend(self.labels(track));
        let pending = Pending {
            source: Arc::clone(&track.source),
            contig: contig.unwrap_or_else(|| self.name.to_owned()),
            options: track.options,
            kind: Kind::Signal(track.lift.clone()),
        };
        Ok((options, Some(pending)))
    }

    /// The options of a Hi-C track, with the contacts of the bins in view. A range that somebody
    /// set gives the value with the full color.
    fn contacts(&self, track: &Track, found: &track::Contacts) -> Options {
        let map = &found.map;
        let bins = |position: u64| position.checked_div(map.bin).unwrap_or(0);
        let shown = bins(self.region.start())..=bins(self.region.end().saturating_sub(1));
        let kept = map.contacts.iter().filter(|(first, second, _)| {
            shown.contains(&u64::from(*first)) && shown.contains(&u64::from(*second))
        });
        let map = ContactMap {
            contacts: kept.copied().collect(),
            ..*map
        };
        let mut options = vec![("type", words("hic"))];
        options.extend(track.plot.range.map(|range| {
            let ends = [range.min, range.max].map(shortest);
            ("range", Json::List(ends.to_vec()))
        }));
        options.extend(self.labels(track));
        let cut = contacts::write(&map, &found.normalization);
        options.push(("data", data_url(&cut)));
        options
    }

    /// The options of a track of links, with the links in view as BEDPE lines.
    fn links(&self, track: &Track, found: &[Interaction]) -> Options {
        let shown: Vec<(&Interaction, Vec<Field>)> = found
            .iter()
            .filter(|link| self.has(link.span()))
            .map(|link| (link, track::link_fields(&track.source, link)))
            .collect();
        let mut options = vec![("type", words("bedpe"))];
        options.extend((!track.plot.colors).then_some(("colors", Json::Bool(false))));
        options.extend(self.labels(track));
        options.push(("data", Json::Text(bedpe::write(self.name, &shown))));
        options
    }

    /// The options of a track of features, with the features in view as BED lines. The columns
    /// after the twelfth have the fields of their cards.
    fn features(&self, track: &Track, features: &[Feature]) -> Options {
        let shown: Vec<(&Feature, Vec<Field>)> = features
            .iter()
            .filter(|feature| self.has(feature.span()))
            .map(|feature| (feature, feature_fields(&track.source, feature)))
            .collect();
        let mut columns: Vec<&str> = Vec::new();
        for field in shown.iter().flat_map(|(_, fields)| fields) {
            if !columns.contains(&&*field.label) {
                columns.push(&field.label);
            }
        }
        let mut data = String::new();
        for (feature, fields) in &shown {
            let mut line = Vec::new();
            // A write to memory has no faults.
            let _ = bed::write_features(&mut line, [(self.name, *feature)]);
            data.push_str(String::from_utf8_lossy(&line).trim_end_matches('\n'));
            for column in &columns {
                let values = fields.iter().filter(|field| field.label == **column);
                let values: Vec<&str> = values.map(|field| &*field.value).collect();
                data.push('\t');
                data.push_str(&cell(&values.join(", ")));
            }
            data.push('\n');
        }
        let mut options = vec![("type", words("bed"))];
        options.extend((!track.plot.colors).then_some(("colors", Json::Bool(false))));
        if !columns.is_empty() {
            let columns = columns.into_iter().map(words).collect();
            options.push(("columns", Json::List(columns)));
        }
        options.extend(self.labels(track));
        options.push(("data", Json::Text(data)));
        options
    }

    /// The options of a track of variants, with the variants in view as a VCF file. An arc can go
    /// over the view from a breakend on each side of it, so the file has all breakends at hand.
    fn variants(&self, track: &Track, variants: &[Variant], table: bool) -> Options {
        let arcs = |one: &Variant| one.structure.as_ref().is_some_and(|sv| sv.mate.is_some());
        let shown = variants.iter();
        let shown: Vec<&Variant> = shown
            .filter(|variant| self.has(variant.span) || arcs(variant))
            .collect();
        let infos = match &track.source.format {
            Format::Variants(file) => file.infos(),
            _ => &[],
        };
        let mut data = Vec::new();
        // A write to memory has no faults.
        let _ = vcf::write(
            &mut data,
            (track.source.samples(), infos),
            self.name,
            &shown,
        );
        let mut options = vec![("type", words("vcf"))];
        let choice = &track.choice;
        let fields = [
            ("groupSamples", &choice.group),
            ("sortSamples", &choice.sort),
            ("colorSamples", &choice.color),
        ];
        for (key, field) in fields.into_iter().filter(|_| table) {
            options.extend(field.as_deref().map(|field| (key, words(field))));
        }
        options.extend(self.labels(track));
        let marks = self.session.marks.of_track(track.id, self.contig);
        options.extend(self.marks("notes", marks, |mark| match &mark.place {
            Place::Item { item, .. } if matches!(item, Item::Variant(..)) => Some(vec![
                ("variant", words(&item.words())),
                ("text", words(mark.note.trim())),
            ]),
            _ => None,
        }));
        options.push(("data", words(&String::from_utf8_lossy(&data))));
        options
    }

    fn labels(&self, track: &Track) -> Option<(&'static str, Json)> {
        let marks = self.session.marks.of_track(track.id, self.contig);
        self.marks("labels", marks, |mark| {
            let Place::Label { top, form, .. } = &mark.place else {
                return None;
            };
            let mut options = vec![("text", words(&mark.name))];
            match form {
                Form::Text => {}
                Form::Arrow { right, down } => {
                    let tail = Json::List(vec![pixels(*right), pixels(*down)]);
                    options.extend([("shape", words("arrow")), ("tail", tail)]);
                }
                Form::Bracket => options.push(("shape", words("bracket"))),
            }
            options.push(("top", pixels(*top)));
            Some(options)
        })
    }
}

fn words(text: &str) -> Json {
    Json::Text(text.to_owned())
}

fn object(options: Options) -> Json {
    let options = options.into_iter();
    Json::Object(
        options
            .map(|(key, value)| (key.to_owned(), value))
            .collect(),
    )
}

/// A number of pixels, to a tenth of a pixel.
fn pixels(value: f32) -> Json {
    Json::Number((f64::from(value) * 10.0).round() / 10.0)
}

/// A number with the fewest digits that give it back, such as 0.1.
fn shortest(value: f32) -> Json {
    let digits = value.to_string().parse();
    Json::Number(digits.unwrap_or_else(|_| f64::from(value)))
}

fn color(hue: Hue) -> (&'static str, Json) {
    let name = HUES.iter().find(|(_, one)| *one == hue);
    ("color", words(name.map_or("blue", |&(name, _)| name)))
}

/// A value in a cell of a table.
fn cell(value: &str) -> String {
    value.replace(['\t', '\r', '\n'], " ")
}

/// The path of a file with an end, such as `json`. A path with another end gets this end.
fn with_end(path: PathBuf, end: &str) -> PathBuf {
    let extension = path.extension();
    if extension.is_some_and(|extension| extension.eq_ignore_ascii_case(end)) {
        return path;
    }
    let mut name = path.into_os_string();
    name.push(".");
    name.push(end);
    name.into()
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use super::with_end;

    #[test]
    fn files_of_the_web_viewer_and_web_pages_end_with_their_kind() {
        for (name, end, file) in [
            ("view.json", "json", "view.json"),
            ("view.JSON", "json", "view.JSON"),
            ("view", "json", "view.json"),
            ("chr1.2", "json", "chr1.2.json"),
            ("view.html", "html", "view.html"),
            ("view.json", "html", "view.json.html"),
        ] {
            assert_eq!(with_end(PathBuf::from(name), end), PathBuf::from(file));
        }
    }
}
