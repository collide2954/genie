//! The signal of the signal tracks around the features of a feature track, under the tracks. Each
//! signal has a profile of its means and a heatmap with a row for each feature, as the
//! `plotHeatmap` command of `deepTools` draws them.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::thread;

use genie_core::around::{Anchor, FLANK, MOST};
use genie_core::{Span, Strand, Target, grouped};
use genie_formats::fields::Rule;
use genie_render::around::{self as drawing, HEAT, Heatmap, Hit, Plan};
use genie_render::figure::{Caption, Labels, Page};
use genie_render::signal::number;
use iced::futures::channel::mpsc;
use iced::futures::{SinkExt, StreamExt};
use iced::widget::scrollable::{Direction, Scrollbar};
use iced::widget::text::Wrapping;
use iced::widget::{column, container, row, scrollable, space, text};
use iced::{Alignment, Element, Length, Task};

use super::export::is_svg;
use super::view::hairline;
use super::{Genie, Message, Session};
use crate::button::button;
use crate::icon::{self, Icon};
use crate::paths::{self, file_name, has_extension};
use crate::picture::Drawing;
use crate::theme::{look, tokens};
use crate::track::around::{Input, Job, Profile, Progress, can_profile, is_signal, read};
use crate::track::{Methyl, Track};
use crate::{export, font, scene, skeleton, style, svg};

/// The height of the panel, with its bar.
const HEIGHT: f32 = 300.0;
/// The space over and under the drawing in an image.
const GAP: f32 = 6.0;
const NO_SIGNAL: &str = "Open a bigWig or bedGraph track to see its signal around the features.";
const NO_FEATURES: &str = "No feature of the track passes its filter.";
const DRAW_FAILED: &str = "The signal could not be drawn.";

/// The numbers of the readings, so that the rows of an earlier reading do not come into a panel.
static READINGS: AtomicU64 = AtomicU64::new(0);

#[derive(Debug, Clone, PartialEq)]
pub enum Surrounding {
    /// Shows the signal around the features of a track, or closes the panel when it shows them.
    Open(u64),
    Close,
    /// Lines up the bins on another point of each feature.
    Anchor(Anchor),
    /// The progress of the reading with a number.
    Progress(u64, Progress),
    /// The rows of the reading with a number.
    Read(u64, Result<Arc<Profile>, String>),
    /// The place of the pointer in the drawing.
    Hover(Option<(f32, f32)>),
    /// Goes to the feature of the row under a point.
    Go(f32, f32),
    Export,
    ExportPicked(Option<PathBuf>),
}

/// The panel with the signal around the features of a track.
#[derive(Debug)]
pub(super) struct ProfilePanel {
    pub track: u64,
    anchor: Anchor,
    /// The number of the reading of the rows.
    pub(super) number: u64,
    stop: Arc<AtomicBool>,
    inputs: Option<Inputs>,
    /// The number of rows and the number of features that pass the filter, as the reading finds
    /// them.
    found: Option<(usize, usize)>,
    /// The rows that the reading has read, over all signals.
    done: usize,
    profile: Option<Result<Arc<Profile>, String>>,
    hover: Option<(f32, f32)>,
}

impl Drop for ProfilePanel {
    /// Stops the reading of a panel that closes.
    fn drop(&mut self) {
        self.stop.store(true, Ordering::Relaxed);
    }
}

/// The sources of the rows of a panel. They are the rules of the filter of the feature track,
/// each signal track with its options of methylation, and the anchor.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Inputs {
    rules: Vec<Rule>,
    signals: Vec<(u64, Methyl)>,
    anchor: Anchor,
}

impl ProfilePanel {
    fn new(track: u64) -> Self {
        Self {
            track,
            anchor: Anchor::default(),
            number: 0,
            stop: Arc::new(AtomicBool::new(false)),
            inputs: None,
            found: None,
            done: 0,
            profile: None,
            hover: None,
        }
    }

    /// The rows, when the reading found some.
    fn shown(&self) -> Option<&Profile> {
        match &self.profile {
            Some(Ok(profile)) if !profile.features.is_empty() => Some(profile),
            _ => None,
        }
    }
}

/// The work that reads the rows of a panel, with what the rows come from. A panel whose feature
/// track is gone, or cannot have the signal around its features, has none.
pub(super) fn job(session: &Session, panel: &ProfilePanel) -> Option<(Inputs, Job)> {
    let tracks = &session.tracks;
    let track = (tracks.iter()).find(|track| track.id == panel.track && can_profile(track))?;
    let signals: Vec<&Track> = tracks.iter().filter(|track| is_signal(track)).collect();
    let inputs = Inputs {
        rules: track.filter.rules.clone(),
        signals: signals
            .iter()
            .map(|track| (track.id, track.options.methyl))
            .collect(),
        anchor: panel.anchor,
    };
    let contigs = session.reference.assembly.contigs().iter();
    let job = Job {
        features: Input::of(track),
        rules: inputs.rules.clone(),
        signals: signals
            .iter()
            .map(|track| (Input::of(track), track.options.methyl))
            .collect(),
        lengths: contigs.map(|contig| contig.length).collect(),
        anchor: panel.anchor,
        most: MOST,
        bands: HEAT as usize,
    };
    Some((inputs, job))
}

/// The places of the parts of the drawing of the rows, in a panel of a width.
fn plan_of(profile: &Profile, width: f32) -> Plan {
    let rows = profile.features.len();
    Plan::new(profile.anchor, profile.signals.len(), rows, width)
}

/// The signal tracks of a panel, in the order of its signals.
fn signal_tracks<'a>(panel: &ProfilePanel, session: &'a Session) -> Vec<&'a Track> {
    let ids = panel.inputs.iter().flat_map(|inputs| &inputs.signals);
    let track = |id: u64| session.tracks.iter().find(|track| track.id == id);
    ids.filter_map(|(id, _)| track(*id)).collect()
}

/// The profiles and the heatmaps of the rows, with the names and the colors of their tracks.
fn heatmaps<'a>(profile: &'a Profile, tracks: &[&'a Track]) -> Vec<Heatmap<'a>> {
    let signals = profile.signals.iter().zip(tracks);
    signals
        .map(|(signal, track)| Heatmap {
            name: &track.name,
            hue: track.hue,
            profile: &signal.profile,
            bands: &signal.bands,
        })
        .collect()
}

/// The number of rows, with the number of features above the most rows.
fn feature_count(rows: usize, found: usize) -> String {
    match (rows, found) {
        (1, 1) => "1 feature".to_owned(),
        (rows, found) if rows == found => format!("{} features", grouped(rows as u64)),
        (rows, found) => format!(
            "{} of {} features",
            grouped(rows as u64),
            grouped(found as u64)
        ),
    }
}

/// The bins of an anchor in words.
fn anchored(anchor: Anchor) -> &'static str {
    match anchor {
        Anchor::Start => "2 kb on each side of the start of each feature",
        Anchor::Center => "2 kb on each side of the center of each feature",
        Anchor::Body => "each feature with 2 kb on each side",
    }
}

/// The words of the bar. They give the progress of the reading, the number of rows, or the row
/// and the bin under the pointer.
fn words(panel: &ProfilePanel, session: &Session, tracks: &[&Track], hit: Option<Hit>) -> String {
    if (panel.inputs.as_ref()).is_some_and(|inputs| inputs.signals.is_empty()) {
        return NO_SIGNAL.to_owned();
    }
    match (&panel.profile, panel.found) {
        (Some(Err(error)), _) => error.clone(),
        (Some(Ok(profile)), _) if profile.features.is_empty() => NO_FEATURES.to_owned(),
        (Some(Ok(profile)), _) => hit.map_or_else(
            || feature_count(profile.features.len(), profile.found),
            |hit| hovered(profile, session, tracks, hit),
        ),
        (None, Some((rows, found))) => {
            let all = rows * tracks.len();
            let share = (panel.done * 100).checked_div(all).unwrap_or(0);
            let features = feature_count(rows, found);
            format!("{features} · {share} %")
        }
        (None, None) => String::new(),
    }
}

/// The feature of the row and the value of the bin under the pointer, or the mean of the bin over
/// a profile.
fn hovered(profile: &Profile, session: &Session, tracks: &[&Track], hit: Hit) -> String {
    let signal = &profile.signals[hit.signal];
    let name = tracks
        .get(hit.signal)
        .map_or("", |track| track.name.as_str());
    let bases = drawing::offset(profile.anchor, hit.column);
    let Some(row) = hit.row else {
        let mean = signal.profile[hit.column].map_or_else(|| "no value".to_owned(), number);
        return format!("{bases} · mean of {name} {mean}");
    };
    let feature = &profile.features[row];
    let value = signal.matrix.row(row)[hit.column];
    let value = if value.is_nan() {
        "no value".to_owned()
    } else {
        number(value)
    };
    let place = session.region_text(feature.contig, feature.span);
    let strand = match feature.strand {
        Strand::Forward => " +",
        Strand::Reverse => " −",
        Strand::Unknown => "",
    };
    let label = match feature.name.as_str() {
        "" | "." => String::new(),
        label => format!("{label} · "),
    };
    format!("{label}{place}{strand} · {bases} · {name} {value}")
}

/// The rows as tab-separated values. Each row has the place of its feature and then the value of
/// each bin of each signal. A bin without a value is empty.
fn tsv(profile: &Profile, tracks: &[&Track], session: &Session) -> String {
    let mut text = String::from("Contig\tStart\tEnd\tName\tStrand");
    for track in tracks {
        let name = track.name.replace('\t', " ");
        for column in 0..profile.anchor.columns() {
            let _ = write!(text, "\t{name} {}", drawing::bin(profile.anchor, column));
        }
    }
    text.push('\n');
    let contigs = session.reference.assembly.contigs();
    for (row, feature) in profile.features.iter().enumerate() {
        let strand = match feature.strand {
            Strand::Forward => "+",
            Strand::Reverse => "-",
            Strand::Unknown => ".",
        };
        let (contig, span) = (&contigs[feature.contig].name, feature.span);
        let name = feature.name.replace('\t', " ");
        let (start, end) = (span.start(), span.end());
        let _ = write!(text, "{contig}\t{start}\t{end}\t{name}\t{strand}");
        for signal in &profile.signals {
            for value in signal.matrix.row(row) {
                text.push('\t');
                if !value.is_nan() {
                    let _ = write!(text, "{value}");
                }
            }
        }
        text.push('\n');
    }
    text
}

/// The formats of the files with the signal.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Format {
    Png,
    Svg,
    Tsv,
}

/// The format of a file from its extension. A file with another extension is a PNG image, and
/// the code that writes the image adds the extension.
fn format(path: &Path) -> Format {
    if has_extension(path, &["tsv"]) {
        Format::Tsv
    } else if is_svg(path) {
        Format::Svg
    } else {
        Format::Png
    }
}

async fn save_profiles(name: String) -> Option<PathBuf> {
    rfd::AsyncFileDialog::new()
        .set_title("Export the signal around the features")
        .set_file_name(name)
        .add_filter("PNG image", &["png"])
        .add_filter("SVG image", &["svg"])
        .add_filter("Tab-separated values", &["tsv"])
        .save_file()
        .await
        .map(|file| file.path().to_owned())
}

impl Genie {
    pub(super) fn surrounding(&mut self, surrounding: Surrounding) -> Task<Message> {
        match surrounding {
            Surrounding::Open(id) => {
                self.close_menus();
                let open = (self.profiles.as_ref()).is_some_and(|panel| panel.track == id);
                self.close_panels();
                self.profiles = (!open).then(|| ProfilePanel::new(id));
            }
            Surrounding::Close => self.profiles = None,
            Surrounding::Anchor(anchor) => {
                if let Some(panel) = &mut self.profiles {
                    panel.anchor = anchor;
                }
            }
            Surrounding::Progress(number, progress) => {
                if let Some(panel) = self.profile_reading(number) {
                    match progress {
                        Progress::Found(rows, found) => panel.found = Some((rows, found)),
                        Progress::Read(done) => panel.done = done,
                    }
                }
            }
            Surrounding::Read(number, result) => {
                if let Some(panel) = self.profile_reading(number) {
                    panel.profile = Some(result);
                }
            }
            Surrounding::Hover(at) => {
                if let Some(panel) = &mut self.profiles {
                    panel.hover = at;
                }
            }
            Surrounding::Go(x, y) => return self.go_to_feature_row(x, y),
            Surrounding::Export => {
                let name = (self.profiles.as_ref())
                    .and_then(|panel| self.track_named(panel.track))
                    .unwrap_or_default();
                return Task::perform(save_profiles(format!("Signal around {name}.png")), |path| {
                    Message::Around(Surrounding::ExportPicked(path))
                });
            }
            Surrounding::ExportPicked(Some(path)) => return self.export_profiles(path),
            Surrounding::ExportPicked(None) => {}
        }
        Task::none()
    }

    /// The panel, when the reading with a number is its own.
    fn profile_reading(&mut self, number: u64) -> Option<&mut ProfilePanel> {
        self.profiles
            .as_mut()
            .filter(|panel| panel.number == number)
    }

    /// Goes to the feature of the row under a point, with the bases on each side of it.
    fn go_to_feature_row(&mut self, x: f32, y: f32) -> Task<Message> {
        let (Some(panel), Some(session)) = (&self.profiles, &self.session) else {
            return Task::none();
        };
        let Some(profile) = panel.shown() else {
            return Task::none();
        };
        let plan = plan_of(profile, self.main_width(session));
        let Some(row) = plan.hit(x, y).and_then(|hit| hit.row) else {
            return Task::none();
        };
        let feature = &profile.features[row];
        let target = Target {
            contig: feature.contig,
            span: Span::Region(feature.span.expand(FLANK, u64::MAX)),
        };
        self.go_to(target)
    }

    /// Reads the rows again when the filter of the feature track, the signal tracks or the anchor
    /// changed. The panel closes when its track closes.
    pub(super) fn refresh_around(&mut self) -> Task<Message> {
        let (Some(panel), Some(session)) = (&mut self.profiles, &self.session) else {
            self.profiles = None;
            return Task::none();
        };
        let Some((inputs, job)) = job(session, panel) else {
            self.profiles = None;
            return Task::none();
        };
        if panel.inputs.as_ref() == Some(&inputs) {
            return Task::none();
        }
        panel.stop.store(true, Ordering::Relaxed);
        panel.stop = Arc::new(AtomicBool::new(false));
        panel.number = READINGS.fetch_add(1, Ordering::Relaxed) + 1;
        (panel.found, panel.done, panel.profile, panel.hover) = (None, 0, None, None);
        let empty = inputs.signals.is_empty();
        panel.inputs = Some(inputs);
        if empty {
            return Task::none();
        }
        let (number, stop) = (panel.number, Arc::clone(&panel.stop));
        let events = iced::stream::channel(16, async move |mut output| {
            let (sender, mut receiver) = mpsc::unbounded();
            thread::spawn(move || {
                let progress = sender.clone();
                let report = move |step| {
                    let _ = progress.unbounded_send(Surrounding::Progress(number, step));
                };
                let result = read(&job, &stop, &report).map(Arc::new);
                let _ = sender.unbounded_send(Surrounding::Read(number, result));
            });
            while let Some(event) = receiver.next().await {
                let _ = output.send(event).await;
            }
        });
        Task::run(events, Message::Around)
    }

    pub(super) fn profile_view<'a>(&'a self, session: &'a Session) -> Option<Element<'a, Message>> {
        let panel = self.profiles.as_ref()?;
        let track = session
            .tracks
            .iter()
            .find(|track| track.id == panel.track)?;
        let tracks = signal_tracks(panel, session);
        let shown = panel.shown();
        let plan = shown.map(|profile| plan_of(profile, self.main_width(session)));
        let hit = (plan.as_ref().zip(panel.hover)).and_then(|(plan, (x, y))| plan.hit(x, y));
        let words = words(panel, session, &tracks, hit);
        let header = bar(panel, &track.name, words, shown.is_some());
        let body: Element<'a, Message> = match (shown, plan) {
            (Some(profile), Some(plan)) => {
                let primitives = plan.scene(&heatmaps(profile, &tracks), hit);
                let canvas = scene::view(primitives, drawing::HEIGHT)
                    .on_hover(|pointer| {
                        let at = pointer.map(|pointer| (pointer.local.x, pointer.local.y));
                        Message::Around(Surrounding::Hover(at))
                    })
                    .on_click(|pointer| {
                        let (x, y) = (pointer.local.x, pointer.local.y);
                        Message::Around(Surrounding::Go(x, y))
                    });
                let bar = Scrollbar::new().width(6).scroller_width(6).margin(0);
                scrollable(container(canvas).width(plan.width()))
                    .direction(Direction::Horizontal(bar))
                    .style(style::scrollbar)
                    .width(Length::Fill)
                    .height(Length::Fill)
                    .into()
            }
            _ if panel.profile.is_none() => skeleton::view(Length::Fill).into(),
            _ => space().height(Length::Fill).into(),
        };
        Some(
            container(column![hairline(), header, body])
                .id("profile-panel")
                .width(Length::Fill)
                .height(HEIGHT)
                .style(|theme| container::background(tokens(theme).bar))
                .into(),
        )
    }

    /// The figure of the signal, as wide as its drawing, and its height.
    fn profiles_page(
        &self,
        session: &Session,
        profile: &Profile,
        tracks: &[&Track],
    ) -> (Page, f32) {
        let plan = plan_of(profile, self.main_width(session));
        let width = plan.width();
        let look = look(&self.theme());
        let mut page = Page::new(width, &[width], Labels::default(), look, svg::width);
        page.record();
        let name = (self.profiles.as_ref())
            .and_then(|panel| self.track_named(panel.track))
            .unwrap_or_default();
        let title = format!("Signal around {name}");
        let features = feature_count(profile.features.len(), profile.found);
        let locus = format!("{features} · {}", anchored(profile.anchor));
        let y = page.caption(&Caption {
            title: Some(&title),
            reference: Some(&session.reference.label()),
            locus: Some(&locus),
            scale: None,
        });
        let primitives = plan.scene(&heatmaps(profile, tracks), None);
        let y = page.scene(y + GAP, drawing::HEIGHT, &primitives);
        (page, y + GAP)
    }

    fn export_profiles(&mut self, path: PathBuf) -> Task<Message> {
        let result = {
            let (Some(panel), Some(session)) = (&self.profiles, &self.session) else {
                return Task::none();
            };
            let Some(profile) = panel.shown() else {
                return Task::none();
            };
            let tracks = signal_tracks(panel, session);
            match format(&path) {
                Format::Tsv => paths::replace(&path, &tsv(profile, &tracks, session))
                    .map_err(|error| format!("The signal could not be saved. {error}")),
                Format::Svg => {
                    let (page, height) = self.profiles_page(session, profile, &tracks);
                    std::fs::write(&path, page.finish(height))
                        .map_err(|error| format!("The image could not be saved. {error}"))
                }
                Format::Png => {
                    let (page, height) = self.profiles_page(session, profile, &tracks);
                    let picture = page.picture(height);
                    let drawing: Element<'_, Message> = Drawing::new(&picture).into();
                    let Some(image) = export::render(drawing, picture.width, &self.theme()) else {
                        self.warn(DRAW_FAILED.to_owned());
                        return Task::none();
                    };
                    let cut = image.cut;
                    return Task::perform(
                        async move { export::save(path, &image) },
                        move |result| Message::Exported(result, cut),
                    );
                }
            }
        };
        match result {
            Ok(()) => self.inform(format!("Saved {}.", file_name(&path))),
            Err(error) => {
                self.warn(error);
                Task::none()
            }
        }
    }
}

/// The bar of the panel, with the name of the feature track, the anchors, the words and the
/// buttons.
fn bar<'a>(panel: &ProfilePanel, name: &str, words: String, some: bool) -> Element<'a, Message> {
    let anchors = Anchor::ALL.map(|anchor| {
        button(text(anchor.label()).size(12))
            .padding([3, 8])
            .style(if anchor == panel.anchor {
                style::chosen
            } else {
                style::ghost
            })
            .on_press(Message::Around(Surrounding::Anchor(anchor)))
            .into()
    });
    row![
        text(format!("Signal around {name}"))
            .font(font::UI_STRONG)
            .size(12)
            .wrapping(Wrapping::None),
        row(anchors).spacing(2),
        container(
            text(words)
                .size(11)
                .style(style::muted)
                .wrapping(Wrapping::None)
        )
        .width(Length::Fill)
        .clip(true),
        button(text("Export…").size(12))
            .padding([3, 8])
            .style(style::ghost)
            .on_press_maybe(some.then_some(Message::Around(Surrounding::Export))),
        button(icon::view(Icon::Close, 12.0))
            .width(20)
            .height(20)
            .padding(0)
            .style(style::ghost)
            .on_press(Message::Around(Surrounding::Close)),
    ]
    .spacing(8)
    .align_y(Alignment::Center)
    .padding([4, 8])
    .into()
}
