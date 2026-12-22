//! The annotations of the view. A panel lists them with a search, and the regions show as bands
//! under the ruler. A region with a color also shows through all tracks.

use std::fs::{self, File};
use std::io::BufReader;
use std::path::{Path, PathBuf};

use genie_core::{Mark, Place, Region, Span, Target, Viewport, grouped};
use genie_formats::bed::{self, Colored};
use genie_formats::features::Entry;
use genie_render::palette::{self, LIGHT_DATA};
use genie_render::scene::Hue;
use iced::time::Instant;
use iced::widget::scrollable::{Direction, Scrollbar};
use iced::widget::{
    Column, Row, Stack, column, container, mouse_area, operation, pin, row, scrollable, space,
    text, text_input, tooltip,
};
use iced::{Alignment, Border, Element, Length, Task, Theme, mouse};

use crate::button::button;
use crate::chrome;
use crate::context::Context;
use crate::icon::{self, Icon};
use crate::motion;
use crate::paths::{self, file_name};
use crate::shortcuts::Command;
use crate::theme::{data, tokens};
use crate::{font, style};

use super::find::small;
use super::notes::around;
use super::{Genie, Labeling, Lifting, Message, Regions, Session, Sidebar};

pub(super) const SIDEBAR_WIDTH: f32 = 220.0;
const NAME: &str = "region-name";
const FIND: &str = "annotation-find";
const CLOSE_SIZE: f32 = 20.0;
const CLOSE_ICON: f32 = 12.0;
const LIMIT: u64 = 50 << 20;
const BAND_HEIGHT: f32 = 6.0;
const BAND_MIN: f32 = 2.0;
/// The side of the square with the color of an annotation in the list.
pub(super) const SQUARE: f32 = 8.0;
/// The side of a square that gives the chosen annotation its color.
const SWATCH: f32 = 14.0;

impl Genie {
    pub(super) fn regions(&mut self, action: Regions) -> Task<Message> {
        match action {
            Regions::Toggle => self.show_sidebar(self.sidebar.is_none()),
            Regions::Add => {
                if let Some(visit) = self.session.as_ref().map(Session::visit) {
                    return self.mark_region(visit.contig, visit.region);
                }
            }
            Regions::Choose(id) => {
                let mark = self.mark(id);
                if let Some(mark) = mark {
                    self.let_go();
                    if let Some(sidebar) = &mut self.sidebar {
                        sidebar.chosen = Some(id);
                        sidebar.editing = sidebar.editing.take().filter(|(at, _)| *at == id);
                    }
                    let span = match (&mark.place, &self.session) {
                        (Place::Item { .. } | Place::Feature { .. }, Some(session)) => {
                            around(session.viewport.visible().len(), mark.span)
                        }
                        _ => Span::Region(mark.span),
                    };
                    return self.go_to(Target {
                        contig: mark.contig,
                        span,
                    });
                }
            }
            Regions::Edit(id) => {
                self.let_go();
                let mark = self.mark(id);
                if let (Some(sidebar), Some(mark)) = (&mut self.sidebar, mark) {
                    sidebar.chosen = Some(id);
                    sidebar.editing = Some((id, mark.name));
                    return Task::batch([operation::focus(NAME), operation::select_all(NAME)]);
                }
            }
            Regions::Draft(text) => {
                if let Some((_, draft)) = self.editing_mut() {
                    *draft = text;
                }
            }
            Regions::Rename => {
                let editing = self
                    .sidebar
                    .as_mut()
                    .and_then(|sidebar| sidebar.editing.take());
                if let (Some(session), Some((id, name))) = (&mut self.session, editing) {
                    session.marks.rename(id, &name);
                }
            }
            Regions::Paint(id, hue) => {
                self.on_session(|session| session.marks.change(id, |mark| mark.hue = hue));
            }
            Regions::Note(id, note) => {
                self.on_session(|session| session.marks.change(id, |mark| mark.note = note));
            }
            Regions::Write => return self.write_note(),
            Regions::Find(query) => {
                if let Some(sidebar) = &mut self.sidebar {
                    sidebar.query = query;
                }
            }
            Regions::Remove => {
                if let (Some(session), Some(sidebar)) = (&mut self.session, &mut self.sidebar)
                    && let Some(id) = sidebar.chosen.take()
                {
                    session.marks.remove(id);
                    sidebar.editing = None;
                }
            }
            Regions::Import => {
                return Task::perform(pick_bed(), |path| {
                    Message::Regions(Regions::ImportPicked(path))
                });
            }
            Regions::ImportPicked(Some(path)) => {
                return Task::perform(async move { read(&path) }, |result| {
                    Message::Regions(Regions::Imported(result))
                });
            }
            Regions::ImportPicked(None) | Regions::ExportPicked(None) => {}
            Regions::Imported(Ok(entries)) => return self.import(entries),
            Regions::Imported(Err(error)) => self.warn(error),
            Regions::Export => {
                return Task::perform(save_bed(), |path| {
                    Message::Regions(Regions::ExportPicked(path))
                });
            }
            Regions::ExportPicked(Some(path)) => return self.export_regions(&with_bed(path)),
        }
        Task::none()
    }

    pub(super) fn mark_region(&mut self, contig: usize, region: Region) -> Task<Message> {
        if let Some(session) = &mut self.session {
            let id = session.marks.add(contig, region, None);
            self.show_sidebar(true);
            let sidebar = self.sidebar.get_or_insert_default();
            sidebar.chosen = Some(id);
            // The new region shows, also when it does not have the words of the search.
            sidebar.query.clear();
        }
        Task::none()
    }

    fn import(&mut self, entries: Vec<Colored>) -> Task<Message> {
        let Some(session) = &mut self.session else {
            return Task::none();
        };
        let assembly = &session.reference.assembly;
        let (mut added, mut missing) = (0, 0);
        for (entry, color) in entries {
            let found = assembly.find(&entry.contig).map(|contig| {
                let length = assembly.contigs()[contig].length;
                (contig, entry.span.clamp_to(length))
            });
            match found {
                Some((contig, span)) if !span.is_empty() => {
                    let id = session.marks.add(contig, span, Some(entry.name));
                    if let Some(hue) = color.and_then(palette::nearest) {
                        session.marks.change(id, |mark| mark.hue = Some(hue));
                    }
                    added += 1;
                }
                _ => missing += 1,
            }
        }
        self.show_sidebar(true);
        let imported = format!("Imported {}.", count(added));
        let text = if missing == 0 {
            imported
        } else {
            let verb = if missing == 1 { "is" } else { "are" };
            let missing = count(missing);
            format!("{imported} {missing} {verb} not on a contig of the reference.")
        };
        self.inform(text)
    }

    fn export_regions(&mut self, path: &Path) -> Task<Message> {
        let Some(session) = &self.session else {
            return Task::none();
        };
        let contigs = session.reference.assembly.contigs();
        let entries: Vec<Colored> = session
            .marks
            .ranges()
            .map(|mark| {
                let entry = Entry {
                    name: mark.name.clone(),
                    contig: contigs[mark.contig].name.clone(),
                    span: mark.span,
                };
                let color = |hue: Hue| LIGHT_DATA.hues[hue as usize].to_rgb8();
                (entry, mark.hue.map(color))
            })
            .collect();
        let mut bytes = Vec::new();
        let saved = bed::write(&mut bytes, &entries)
            .and_then(|()| paths::replace(path, &String::from_utf8_lossy(&bytes)));
        match saved {
            Ok(()) => self.inform(format!("Saved {}.", file_name(path))),
            Err(error) => {
                self.warn(format!("The regions could not be saved. {error}"));
                Task::none()
            }
        }
    }

    fn show_sidebar(&mut self, open: bool) {
        if open == self.sidebar.is_some() {
            return;
        }
        self.sidebar = open.then(Sidebar::default);
        self.now = Instant::now().max(self.now);
        if self.settings.motion {
            self.slide.go_mut(open, self.now);
        } else {
            self.slide = motion::slide(open);
        }
    }

    pub(super) fn bands<'a>(&self, session: &'a Session) -> Option<Element<'a, Message>> {
        let viewport = session.viewport;
        let chosen = self.sidebar.as_ref().and_then(|sidebar| sidebar.chosen);
        let bars: Vec<Element<'a, Message>> = session
            .marks
            .on(session.contig)
            .filter_map(|mark| {
                let (x, width) = place(viewport, mark.span)?;
                let (hue, picked) = (mark.hue, chosen == Some(mark.id));
                let bar = container(space())
                    .width(width)
                    .height(BAND_HEIGHT)
                    .style(move |theme| band_style(theme, hue, picked));
                let bar = mouse_area(bar)
                    .on_press(Message::Regions(Regions::Choose(mark.id)))
                    .interaction(mouse::Interaction::Pointer);
                let bar = container(chrome::tip(bar, about(mark), tooltip::Position::Bottom))
                    .id(format!("band-{}", mark.id));
                Some(pin(bar).x(x).into())
            })
            .collect();
        let any = session.marks.on(session.contig).next().is_some();
        any.then(|| {
            Stack::with_children(bars)
                .width(Length::Fill)
                .height(BAND_HEIGHT)
                .into()
        })
    }

    pub(super) fn sidebar_width(&self) -> f32 {
        self.slide.interpolate(0.0, SIDEBAR_WIDTH, self.now)
    }

    fn mark(&self, id: u64) -> Option<Mark> {
        self.session.as_ref()?.marks.get(id).cloned()
    }

    fn editing_mut(&mut self) -> Option<&mut (u64, String)> {
        self.sidebar.as_mut()?.editing.as_mut()
    }

    pub(super) fn sidebar_view<'a>(&'a self, session: &'a Session) -> Element<'a, Message> {
        let close = button(icon::view(Icon::Close, CLOSE_ICON))
            .width(CLOSE_SIZE)
            .height(CLOSE_SIZE)
            .padding(0)
            .style(style::ghost)
            .on_press(Message::Regions(Regions::Toggle));
        let header = row![
            text("Annotations").font(font::UI_STRONG).size(12),
            space::horizontal(),
            chrome::tip(
                small(Icon::Plus, Message::Label(Labeling::Toggle)),
                "Add labels to the tracks",
                tooltip::Position::Bottom
            ),
            close
        ]
        .align_y(Alignment::Center)
        .padding([6, 8]);
        let chosen = self.sidebar.as_ref().and_then(|sidebar| sidebar.chosen);
        let action = |label: &'a str, message: Option<Message>| {
            button(text(label).size(12))
                .padding([3, 8])
                .style(style::ghost)
                .on_press_maybe(message)
        };
        let filled = session.marks.ranges().next().is_some();
        let footer = column![
            row![
                action("Add view", Some(Message::Regions(Regions::Add))),
                action("Remove", chosen.map(|_| Message::Regions(Regions::Remove))),
                action(
                    "Lift…",
                    filled.then_some(Message::Lift(Lifting::Pick(None)))
                ),
            ]
            .spacing(4),
            row![
                action("Import BED", Some(Message::Regions(Regions::Import))),
                action(
                    "Export BED",
                    filled.then_some(Message::Regions(Regions::Export))
                ),
            ]
            .spacing(4),
        ]
        .spacing(2)
        .padding([6, 4]);
        container(column![header, self.annotations(session), footer])
            .width(SIDEBAR_WIDTH)
            .height(Length::Fill)
            .style(|theme| container::background(tokens(theme).bar))
            .into()
    }

    /// The search and the list of the annotations that have its words.
    fn annotations<'a>(&'a self, session: &'a Session) -> Element<'a, Message> {
        let (query, chosen) = self.sidebar.as_ref().map_or(("", None), |sidebar| {
            (sidebar.query.as_str(), sidebar.chosen)
        });
        let regions: Vec<Element<'a, Message>> = session
            .marks
            .ranges()
            .filter_map(|mark| {
                let place = session.region_text(mark.contig, mark.span);
                has_words(mark, &place, query).then(|| self.region_row(mark, place))
            })
            .collect();
        let labels = session.label_rows(query, self.labels.chosen());
        let notes = session.note_rows(query, chosen);
        let features = session.feature_rows(query, chosen);
        let parts = [
            ("Regions", regions),
            ("Labels", labels),
            ("Features", features),
            ("Notes", notes),
        ];
        let filled = parts.iter().filter(|(_, rows)| !rows.is_empty()).count();
        if filled == 0 && session.marks.is_empty() {
            return self.no_annotations();
        }
        let find = text_input("Find", query)
            .id(FIND)
            .size(12)
            .padding([2, 6])
            .style(style::locus)
            .on_input(|text| Message::Regions(Regions::Find(text)));
        let find = container(find).padding([0, 8]);
        let words = |words| text(words).size(11).style(style::muted);
        if filled == 0 {
            let hint = container(words("No annotation has these words."))
                .padding([4, 8])
                .height(Length::Fill);
            return column![find, hint].spacing(4).into();
        }
        let rows = parts.into_iter().flat_map(|(part, rows)| {
            let heading = (filled > 1 && !rows.is_empty())
                .then(|| container(words(part)).padding([4, 8]).into());
            heading.into_iter().chain(rows)
        });
        let list = scrollable(Column::with_children(rows).spacing(1).padding([0, 4]))
            .direction(Direction::Vertical(
                Scrollbar::new().width(6).scroller_width(6).margin(0),
            ))
            .style(style::scrollbar)
            .height(Length::Fill);
        column![find, list].spacing(4).into()
    }

    /// How to add each kind of annotation, for a list without one.
    fn no_annotations(&self) -> Element<'_, Message> {
        let keys = self.settings.keys.hint(Command::AddRegion);
        let region = if keys.is_empty() {
            "Hold Shift and drag on the ruler to add a region.".to_owned()
        } else {
            format!("Push {keys} to add the view to the regions.")
        };
        let lines = [
            region,
            "Right-click a track to add a label or a feature.".to_owned(),
            "Click a read or a variant, and then Note, to add a note.".to_owned(),
        ];
        let lines = lines.map(|words| text(words).size(11).style(style::muted).into());
        container(Column::with_children(lines).spacing(8))
            .padding([4, 8])
            .height(Length::Fill)
            .into()
    }

    /// A region in the list. The chosen region has its colors and the field of its note.
    fn region_row<'a>(&self, mark: &'a Mark, place: String) -> Element<'a, Message> {
        let (id, hue) = (mark.id, mark.hue);
        let size = format!("{} bp", grouped(mark.span.len()));
        let sidebar = self.sidebar.as_ref();
        let chosen = sidebar.and_then(|sidebar| sidebar.chosen) == Some(id);
        let editing = sidebar
            .and_then(|sidebar| sidebar.editing.as_ref())
            .filter(|(at, _)| *at == id);
        let name: Element<'a, Message> = match editing {
            Some((_, draft)) => text_input("Name", draft)
                .id(NAME)
                .size(12)
                .padding([1, 4])
                .style(style::locus)
                .on_input(|text| Message::Regions(Regions::Draft(text)))
                .on_submit(Message::Regions(Regions::Rename))
                .into(),
            None => text(mark.name.as_str())
                .size(12)
                .width(Length::Fill)
                .wrapping(text::Wrapping::WordOrGlyph)
                .into(),
        };
        let square = container(space())
            .width(SQUARE)
            .height(SQUARE)
            .style(move |theme| style::square(color(theme, hue)));
        let first = row![square, name, text(size).size(11).style(style::muted)]
            .spacing(6)
            .align_y(Alignment::Center);
        let locus = text(place).size(11).font(font::MONO).style(style::muted);
        let lines = column![first, locus].push(note_part(mark, chosen));
        let content = container(lines.spacing(1))
            .width(Length::Fill)
            .padding([4, 8])
            .style(move |theme| row_style(theme, chosen));
        let row = mouse_area(content)
            .on_press(Message::Regions(Regions::Choose(id)))
            .on_double_click(Message::Regions(Regions::Edit(id)))
            .interaction(mouse::Interaction::Pointer);
        Context::new(row, move |at| Message::CopyMenu(Some(id), at)).into()
    }
}

/// The colors and the field of the note of the chosen annotation, or the note of another one.
pub(super) fn note_part(mark: &Mark, chosen: bool) -> Option<Element<'_, Message>> {
    let id = mark.id;
    if !chosen {
        let note = text(mark.note.as_str()).size(11).style(style::muted);
        return (!mark.note.is_empty()).then(|| note.into());
    }
    let note = text_input("Note", &mark.note)
        .id(format!("note-{id}"))
        .size(11)
        .padding([2, 6])
        .style(style::locus)
        .on_input(move |text| Message::Regions(Regions::Note(id, text)));
    let paint = move |hue| Message::Regions(Regions::Paint(id, hue));
    let colors = swatches(&format!("color-{id}"), mark.hue, paint);
    Some(column![colors, note].spacing(5).padding([4, 0]).into())
}

/// The colors that an annotation can have, as squares. The first square is for no color.
pub(super) fn swatches<'a>(
    key: &str,
    own: Option<Hue>,
    paint: impl Fn(Option<Hue>) -> Message,
) -> Element<'a, Message> {
    let hues = std::iter::once(None).chain(Hue::ALL.map(Some));
    let squares = hues.enumerate().map(|(at, hue)| {
        let chosen = hue == own;
        let square = button(space())
            .width(SWATCH)
            .height(SWATCH)
            .padding(0)
            .style(move |theme, status| style::filled(theme, status, color(theme, hue), chosen))
            .on_press(paint(hue));
        container(square).id(format!("{key}-{at}")).into()
    });
    Row::with_children(squares).spacing(6).into()
}

/// The color of an annotation in the panel and under the ruler. It is gray without a hue.
pub(super) fn color(theme: &Theme, hue: Option<Hue>) -> iced::Color {
    hue.map_or(tokens(theme).muted, |hue| data(theme).hues[hue as usize])
}

/// What the tip of an annotation says, which is its name and its note.
fn about(mark: &Mark) -> String {
    if mark.note.is_empty() {
        mark.name.clone()
    } else {
        format!("{}\n{}", mark.name, mark.note)
    }
}

/// True when the name, the note or the place of an annotation have each word of a search.
pub(super) fn has_words(mark: &Mark, place: &str, query: &str) -> bool {
    let text = format!("{}\n{place}", about(mark)).to_lowercase();
    query
        .to_lowercase()
        .split_whitespace()
        .all(|word| text.contains(word))
}

fn place(viewport: Viewport, span: Region) -> Option<(f32, f32)> {
    let (left, right) = (
        viewport.to_px(span.start() as f64),
        viewport.to_px(span.end() as f64),
    );
    if right < 0.0 || left > viewport.width() {
        return None;
    }
    let (left, right) = (left.max(0.0), right.min(viewport.width()));
    Some((left as f32, ((right - left) as f32).max(BAND_MIN)))
}

/// The look of a band. The chosen band without a color gets the color of text, and the chosen
/// band with a color gets a line around it.
fn band_style(theme: &Theme, hue: Option<Hue>, chosen: bool) -> container::Style {
    let text = tokens(theme).text;
    match hue {
        None if chosen => container::background(text),
        Some(_) if chosen => container::Style {
            border: Border::default().width(1).color(text),
            ..container::background(color(theme, hue))
        },
        _ => container::background(color(theme, hue)),
    }
}

pub(super) fn read(path: &Path) -> Result<Vec<Colored>, String> {
    let name = file_name(path);
    let size = fs::metadata(path).map_err(|error| error.to_string())?.len();
    if size > LIMIT {
        return Err(format!("The file {name} is larger than 50 MB."));
    }
    let file = File::open(path).map_err(|error| error.to_string())?;
    bed::regions(BufReader::new(file))
        .map_err(|error| format!("The file {name} is not valid. {error}"))
}

fn with_bed(path: PathBuf) -> PathBuf {
    let is_bed = path
        .extension()
        .is_some_and(|extension| extension.eq_ignore_ascii_case("bed"));
    if is_bed {
        return path;
    }
    let mut text = path.into_os_string();
    text.push(".bed");
    PathBuf::from(text)
}

fn count(regions: usize) -> String {
    if regions == 1 {
        "1 region".to_owned()
    } else {
        format!("{regions} regions")
    }
}

async fn pick_bed() -> Option<PathBuf> {
    rfd::AsyncFileDialog::new()
        .set_title("Import regions")
        .add_filter("BED", &["bed", "txt"])
        .pick_file()
        .await
        .map(|file| file.path().to_owned())
}

async fn save_bed() -> Option<PathBuf> {
    rfd::AsyncFileDialog::new()
        .set_title("Export regions")
        .set_file_name("regions.bed")
        .add_filter("BED", &["bed"])
        .save_file()
        .await
        .map(|file| file.path().to_owned())
}

pub(super) fn row_style(theme: &Theme, chosen: bool) -> container::Style {
    container::Style {
        background: chosen.then(|| tokens(theme).line.into()),
        border: Border::default().rounded(4),
        ..container::Style::default()
    }
}
