//! The file of the web viewer. The export dialog writes it from the view, for a web page or for a
//! document of Quarto.

use std::collections::HashSet;
use std::path::PathBuf;
use std::sync::Arc;

use genie_core::variant::Variant;
use genie_core::{Counting, Feature, Form, Hue, Item, Locus, Mark, Place, Region, Span};
use genie_formats::fields::Field;
use genie_formats::json::Json;
use genie_formats::{bed, vcf};
use genie_render::features::MODES;
use iced::Task;

use crate::paths::file_name;
use crate::reference::Reference;
use crate::saved::HUES;
use crate::track::{Content, Format, Track, feature_fields};

use super::{Genie, Message, Session};

/// The most bases of a page. Each base is a letter of the file.
const MOST: u64 = 1_000_000;
const TOO_WIDE: &str = "The web viewer shows 1 Mb or less. Zoom in, then export again.";
const FIRST: &str = "The file has only the first locus.";

/// The keys and the values of an object of the file.
type Options = Vec<(&'static str, Json)>;

/// A page of the web viewer, still without the bases of its reference.
#[derive(Debug)]
pub(super) struct Page {
    contig: usize,
    name: String,
    region: Region,
    options: Options,
    /// What the page does not have, in sentences for the user.
    pub(super) note: String,
}

impl Page {
    /// The text of the file, with the bases from the reference.
    pub(super) fn text(self, reference: &Reference) -> Result<String, String> {
        let bases = reference.fetch(self.contig, self.region)?;
        let piece = object(vec![
            ("name", words(&self.name)),
            ("start", Json::Number((self.region.start() + 1) as f64)),
            ("sequence", words(&String::from_utf8_lossy(&bases))),
        ]);
        let mut options = self.options;
        options.insert(0, ("reference", piece));
        Ok(object(options).write())
    }

    fn save(self, reference: &Reference, path: PathBuf) -> Result<PathBuf, String> {
        std::fs::write(&path, self.text(reference)?)
            .map_err(|error| format!("The file could not be saved. {error}"))?;
        Ok(path)
    }
}

impl Genie {
    /// Writes the view to a file for the web viewer.
    pub(super) fn export_page(&mut self, path: Option<PathBuf>) -> Task<Message> {
        let (Some(path), Some(session)) = (path, &self.session) else {
            return Task::none();
        };
        let reference = Arc::clone(&session.reference);
        match session.page() {
            Ok(mut page) => {
                let note = std::mem::take(&mut page.note);
                Task::perform(
                    async move { page.save(&reference, with_json(path)) },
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
        if self.genome || view.region.len() > MOST {
            return Err(TOO_WIDE.to_owned());
        }
        let shown = || self.tracks.iter().filter(|track| !track.hidden);
        let samples = view.samples(shown());
        let mut tracks = Vec::new();
        for track in shown() {
            tracks.extend(view.track(track, samples.is_some())?.map(object));
        }
        let mut notes = Vec::new();
        let left = match shown().count() - tracks.len() {
            0 => None,
            1 => Some("1 track is".to_owned()),
            left => Some(format!("{left} tracks are")),
        };
        notes.extend(left.map(|left| {
            format!("{left} not in the file, because the web viewer shows features and variants.")
        }));
        notes.extend((self.count() > 1).then(|| FIRST.to_owned()));
        let mut options = Vec::new();
        options.extend(self.figure.title().map(|title| ("title", words(title))));
        options.push(("label", words(&self.reference.label())));
        options.extend(view.regions());
        options.extend(samples.map(|samples| ("samples", samples)));
        options.push(("tracks", Json::List(tracks)));
        Ok(Page {
            contig: view.contig,
            name: view.name.to_owned(),
            region: view.region,
            options,
            note: notes.join(" "),
        })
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
        if !track.source.has_features() && !track.source.has_variants() {
            return Ok(None);
        }
        let whole = |region: Region| {
            region.start() <= self.region.start() && region.end() >= self.region.end()
        };
        let data = track.slot(0).data(self.contig);
        let Some(data) = data.filter(|data| whole(data.region)) else {
            return Err(format!(
                "{} has no data for this view. Wait for its data, zoom in or hide the track. Then \
                 export again.",
                track.name
            ));
        };
        let mut options = vec![("name", words(&track.name)), color(track.hue)];
        let mode = MODES.iter().find(|(_, mode)| Some(*mode) == track.mode);
        options.extend(mode.map(|(name, _)| ("mode", words(name))));
        options.extend(track.height.map(|height| ("height", pixels(height))));
        options.extend(match &data.content {
            Content::Features(annotation) => self.features(track, &annotation.features),
            Content::Variants(calls) => self.variants(track, &calls.variants, table),
            _ => return Ok(None),
        });
        Ok(Some(options))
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

fn color(hue: Hue) -> (&'static str, Json) {
    let name = HUES.iter().find(|(_, one)| *one == hue);
    ("color", words(name.map_or("blue", |&(name, _)| name)))
}

/// A value in a cell of a table.
fn cell(value: &str) -> String {
    value.replace(['\t', '\r', '\n'], " ")
}

/// The path of a JSON file. A path with another end gets `.json`.
fn with_json(path: PathBuf) -> PathBuf {
    let extension = path.extension();
    if extension.is_some_and(|extension| extension.eq_ignore_ascii_case("json")) {
        return path;
    }
    let mut name = path.into_os_string();
    name.push(".json");
    name.into()
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use super::with_json;

    #[test]
    fn files_of_the_web_viewer_end_with_json() {
        for (name, file) in [
            ("view.json", "view.json"),
            ("view.JSON", "view.JSON"),
            ("view", "view.json"),
            ("chr1.2", "chr1.2.json"),
        ] {
            assert_eq!(with_json(PathBuf::from(name)), PathBuf::from(file));
        }
    }
}
