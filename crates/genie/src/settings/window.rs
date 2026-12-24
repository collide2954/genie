//! The settings window. It has the sections at its left and the settings of one section at its
//! right. A search shows the settings of all sections that have its words.

use genie_render::scene::Hue;
use iced::widget::scrollable::{Direction, Scrollbar};
use iced::widget::{
    Column, Row as Line, TextInput, center, column, container, opaque, row, scrollable, space,
    text, text_input, tooltip,
};
use iced::{Alignment, Color, Element, Length, Padding, Size};

use crate::app::{Caching, Message, Preferring, Profiling, Updating};
use crate::button::button;
use crate::escape::Escape;
use crate::icon::{self, Icon};
use crate::saved::HUES;
use crate::theme::tokens;
use crate::{chrome, font, style};

use super::profiles::Page;
use super::rows::{GRAY, Group, Kind, Range, Row, found};
use super::{Rgb, Settings, Store, size_text};

/// The ID of the search field.
pub const SEARCH: &str = "settings-search";
const WIDTH: f32 = 720.0;
const HEIGHT: f32 = 520.0;
/// The least space between the window of the settings and the edges of the window of genie.
const MARGIN: f32 = 40.0;
const SECTIONS: f32 = 132.0;
const FIELD: f32 = 48.0;
/// The width of a field for a color.
const COLOR_FIELD: f32 = 64.0;
/// The width of the unit of a number, so that the fields stand in one column.
const UNIT: f32 = 16.0;
const SMALL_BUTTON: f32 = 20.0;
const SWATCH: f32 = 18.0;
/// The widest text of the entries of new tracks without a row.
const REST: f32 = 240.0;
/// The most choices in one line. More choices share this width over some lines.
const IN_LINE: usize = 6;
const CHOICES: f32 = 300.0;
/// The space over the heading of a part of the keys.
const PART: f32 = 8.0;

/// A line at the bottom of the window about the last change.
#[derive(Debug, Clone, PartialEq)]
pub struct Note {
    pub text: String,
    /// What the Undo button sends.
    pub undo: Option<Message>,
}

/// What the settings window shows. genie keeps the section when the window closes.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct State {
    pub group: Group,
    /// True while the window shows the profiles in place of a section.
    pub profiles: bool,
    pub query: String,
    /// The text of the number field that somebody types in, with the key of its setting.
    pub draft: Option<(&'static str, String)>,
    /// The setting that waits for new keys, with the place of these keys among its keys.
    pub waiting: Option<(&'static str, usize)>,
    pub note: Option<Note>,
}

impl State {
    /// Gets the window ready to open.
    pub fn open(&mut self) {
        *self = Self {
            group: self.group,
            profiles: self.profiles,
            ..Self::default()
        };
    }

    /// Goes to the profiles.
    pub fn show_profiles(&mut self) {
        self.profiles = true;
        self.open();
    }
}

pub struct View<'a> {
    pub settings: &'a Settings,
    pub state: &'a State,
    pub profiles: Page<'a>,
    pub store: Store,
    /// The version of genie and what genie knows about a newer release.
    pub version: String,
    /// True when a newer release exists.
    pub newer: bool,
    /// The size of the window of genie.
    pub window: Size,
}

/// The ID of the row of a setting.
pub fn id(key: &str) -> String {
    format!("setting-{key}")
}

fn set(key: &'static str, value: impl Into<String>) -> Message {
    Message::Preferences(Preferring::Set(key, value.into()))
}

pub(super) fn action<'a>(
    words: impl text::IntoFragment<'a>,
    message: Option<Message>,
) -> Element<'a, Message> {
    button(text(words).size(12).wrapping(text::Wrapping::None))
        .padding([3, 8])
        .style(style::ghost)
        .on_press_maybe(message)
        .into()
}

fn option<'a>(
    words: impl text::IntoFragment<'a>,
    message: Message,
    chosen: bool,
) -> Element<'a, Message> {
    button(text(words).size(12).wrapping(text::Wrapping::None))
        .padding([3, 8])
        .style(if chosen { style::chosen } else { style::ghost })
        .on_press(message)
        .into()
}

pub(super) fn line<'a>(
    width: impl Into<Length>,
    height: impl Into<Length>,
) -> Element<'a, Message> {
    container(space())
        .width(width)
        .height(height)
        .style(|theme| container::background(tokens(theme).line))
        .into()
}

/// The words of a setting, with a button for each. A track can give a value that is not one of
/// the choices, such as a group by a tag. It shows as a choice of its own.
fn choices<'a>(
    key: &'static str,
    value: &str,
    choices: &[(&'static str, &'static str)],
) -> Element<'a, Message> {
    let known = choices.iter().any(|(word, _)| *word == value);
    let other = (!known).then(|| option(value.to_owned(), set(key, value), true));
    let buttons = choices.iter().map(|(word, label)| {
        let label = (*label).to_owned();
        option(label, set(key, *word), value == *word)
    });
    let line = Line::new().extend(other).extend(buttons).spacing(2);
    if choices.len() > IN_LINE {
        container(line.wrap()).max_width(CHOICES).into()
    } else {
        line.into()
    }
}

/// Keys of a command as a button. A click on it waits for new keys, and one more click stops this.
fn chord<'a>(key: &'static str, at: usize, words: String, waits: bool) -> Element<'a, Message> {
    let words = if waits {
        "Push the keys…".to_owned()
    } else {
        words
    };
    let place = (!waits).then_some((key, at));
    let chord = button(text(words).size(11).wrapping(text::Wrapping::None))
        .padding([2, 7])
        .style(move |theme, status| style::key(theme, status, waits))
        .on_press(Message::Preferences(Preferring::Wait(place)));
    container(chord).id(format!("{key}-{at}")).into()
}

/// The colors of tracks as squares, with a gray square before them for the accent.
fn swatches<'a>(key: &'static str, value: &str, has_gray: bool) -> Element<'a, Message> {
    let square = |word: &'static str, hue: Option<Hue>| {
        let chosen = word == value;
        button(space())
            .width(SWATCH)
            .height(SWATCH)
            .padding(0)
            .style(move |theme, status| match hue {
                Some(hue) => style::swatch(theme, status, hue, chosen),
                None => style::gray_swatch(theme, status, chosen),
            })
            .on_press(set(key, word))
            .into()
    };
    let gray = has_gray.then(|| square(GRAY, None));
    let hues = HUES.map(|(word, hue)| square(word, Some(hue)));
    Line::new().extend(gray).extend(hues).spacing(6).into()
}

/// A field in which somebody types a value.
fn typed<'a>(key: &'static str, value: &str, width: f32) -> TextInput<'a, Message> {
    text_input("", value)
        .id(format!("field-{key}"))
        .font(font::MONO)
        .size(12)
        .padding([2, 4])
        .width(width)
        .align_x(Alignment::Center)
        .style(style::locus)
        .on_input(move |text| Message::Preferences(Preferring::Draft(key, text)))
        .on_submit(Message::Preferences(Preferring::Done))
}

/// The field of a color after a square that has the color.
fn color<'a>(key: &'static str, value: &str, draft: Option<&str>) -> Element<'a, Message> {
    let Rgb([red, green, blue]) = Rgb::read(value).unwrap_or(Rgb([0; 3]));
    let fill = Color::from_rgb8(red, green, blue);
    let square = container(space())
        .width(SWATCH)
        .height(SWATCH)
        .style(move |_| style::square(fill));
    row![square, typed(key, draft.unwrap_or(value), COLOR_FIELD)]
        .spacing(6)
        .align_y(Alignment::Center)
        .into()
}

/// The field of a number with a button at each side.
fn number<'a>(
    key: &'static str,
    range: Range,
    value: &str,
    draft: Option<&str>,
) -> Element<'a, Message> {
    let current = value.parse::<u16>().unwrap_or(range.least);
    let step = |words: &'a str, up: bool| {
        let next = range.next(current, up);
        action(words, next.map(|next| set(key, next.to_string())))
    };
    row![
        step("−", false),
        typed(key, draft.unwrap_or(value), FIELD),
        text(range.unit).size(11).width(UNIT).style(style::muted),
        step("+", true)
    ]
    .spacing(4)
    .align_y(Alignment::Center)
    .into()
}

impl<'a> View<'a> {
    /// The text in the field of a setting, when somebody types in it.
    fn draft(&self, setting: &Row) -> Option<&'a str> {
        let (key, text) = self.state.draft.as_ref()?;
        (*key == setting.key).then_some(text.as_str())
    }

    /// The keys of a command, with a button that adds keys after them.
    fn keys(&self, key: &'static str) -> Element<'a, Message> {
        let words = self.settings.keys.words(key);
        let count = words.len();
        let waits = |at: usize| self.state.waiting == Some((key, at));
        let mut cells = Line::new().spacing(4).align_y(Alignment::Center);
        for (at, words) in words.into_iter().enumerate() {
            cells = cells.push(chord(key, at, words, waits(at)));
            if waits(at) {
                let remove = Message::Preferences(Preferring::Unbind(key, at));
                cells = cells.push(action("Remove", Some(remove)));
            }
        }
        if waits(count) {
            return cells.push(chord(key, count, String::new(), true)).into();
        }
        let add = button(icon::view(Icon::Plus, 10.0))
            .width(SMALL_BUTTON)
            .height(SMALL_BUTTON)
            .padding(0)
            .style(style::ghost)
            .on_press(Message::Preferences(Preferring::Wait(Some((key, count)))));
        let add = container(add).id(format!("{key}-add"));
        cells
            .push(chrome::tip(add, "Add keys", tooltip::Position::Left))
            .into()
    }

    fn control(&self, setting: &'static Row) -> Element<'a, Message> {
        let (key, value) = (setting.key, setting.value(self.settings));
        match setting.kind {
            Kind::Switch => row![
                option("On", set(key, "on"), value == "on"),
                option("Off", set(key, "off"), value == "off")
            ]
            .spacing(2)
            .into(),
            Kind::Choice(list) => choices(key, &value, list),
            Kind::Number(range) => number(key, range, &value, self.draft(setting)),
            Kind::Hue | Kind::Accent => swatches(key, &value, setting.kind == Kind::Accent),
            Kind::Color => color(key, &value, self.draft(setting)),
            Kind::Keys(_) => self.keys(key),
            Kind::Rest => {
                let words = if value.is_empty() {
                    "Nothing".to_owned()
                } else {
                    value
                };
                container(text(words).size(11).style(style::muted))
                    .max_width(REST)
                    .into()
            }
            Kind::Folder => {
                let folder = self.store.folder.as_ref();
                let words = folder.map(|folder| folder.display().to_string());
                let words = text(words.unwrap_or_default())
                    .size(11)
                    .font(font::MONO)
                    .wrapping(text::Wrapping::WordOrGlyph);
                let pick = Message::Preferences(Preferring::PickFolder);
                let pick = self.store.can_move.then_some(pick);
                row![container(words).max_width(REST), action("Change…", pick)]
                    .spacing(4)
                    .align_y(Alignment::Center)
                    .into()
            }
            Kind::Cache => {
                let size = self.store.size.map_or_else(|| "…".to_owned(), size_text);
                let clear = self.store.can_clear;
                row![
                    text(size).size(12).font(font::MONO),
                    action("Clear", clear.then_some(Message::Cache(Caching::Clear)))
                ]
                .spacing(4)
                .align_y(Alignment::Center)
                .into()
            }
            Kind::Version => {
                let download = self.newer.then(|| {
                    button(text("Download").size(12))
                        .padding([2, 8])
                        .style(style::primary)
                        .on_press(Message::Update(Updating::Open))
                });
                row![text(self.version.clone()).size(11).style(style::muted)]
                    .push(download)
                    .push(action("Check now", Some(Message::Update(Updating::Check))))
                    .spacing(4)
                    .align_y(Alignment::Center)
                    .into()
            }
        }
    }

    /// The button that gives a changed setting its first value again. A setting with its first
    /// value has an empty place there, so the controls stay in one column.
    fn reset(&self, setting: &'static Row) -> Element<'a, Message> {
        if !setting.has_value() || !setting.is_changed(self.settings) {
            return space().width(SMALL_BUTTON).into();
        }
        let reset = button(icon::view(Icon::Reset, 11.0))
            .width(SMALL_BUTTON)
            .height(SMALL_BUTTON)
            .padding(0)
            .style(style::ghost)
            .on_press(Message::Preferences(Preferring::Reset(setting.key)));
        let reset = container(reset).id(format!("reset-{}", setting.key));
        chrome::tip(reset, "Reset this setting", tooltip::Position::Left)
    }

    /// The label of a setting with the words about it. The label of keys says enough alone.
    fn words(&self, setting: &'static Row) -> Element<'a, Message> {
        let label = text(setting.label).size(12);
        if matches!(setting.kind, Kind::Keys(_)) {
            return label.width(Length::Fill).into();
        }
        let wrong = |text: &str| !setting.set(&mut self.settings.clone(), text);
        let about = match (setting.kind, self.draft(setting)) {
            (Kind::Number(range), Some(text)) if wrong(text) => {
                format!("Type a number from {} to {}.", range.least, range.most)
            }
            (Kind::Color, Some(text)) if wrong(text) => "Type six hex digits.".to_owned(),
            _ => setting.about.to_owned(),
        };
        column![label, text(about).size(11).style(style::muted)]
            .spacing(1)
            .width(Length::Fill)
            .into()
    }

    fn setting(&self, setting: &'static Row) -> Element<'a, Message> {
        let content = row![
            self.words(setting),
            self.control(setting),
            self.reset(setting)
        ]
        .spacing(8)
        .align_y(Alignment::Center);
        container(content).id(id(setting.key)).into()
    }

    /// The commands with their keys, with a heading over each part.
    fn commands(&self) -> Column<'a, Message> {
        let mut rows = Column::new().spacing(4);
        let mut last = None;
        for setting in Group::Keys.rows() {
            let Kind::Keys(part) = setting.kind else {
                continue;
            };
            if last != Some(part) {
                let space = if last.is_none() { 0.0 } else { PART };
                let heading = text(part).size(11).style(style::muted);
                rows = rows.push(container(heading).padding(Padding::ZERO.top(space)));
                last = Some(part);
            }
            rows = rows.push(self.setting(setting));
        }
        rows
    }

    /// The settings at the right side, which are the rows of the section or of the search. The
    /// rows of a search have the name of their section over them. A section with settings of all
    /// tracks and settings of new tracks has a heading over each part.
    fn settings(&self) -> Column<'a, Message> {
        let heading = |words: &'static str| text(words).size(11).style(style::muted);
        let mut rows = Column::new().spacing(10);
        if self.is_search() {
            let found = self.found();
            if found.is_empty() {
                return rows.push(text("Nothing found").size(12).style(style::muted));
            }
            let mut last = None;
            for setting in found {
                if last != Some(setting.group) {
                    rows = rows.push(heading(setting.group.label()));
                    last = Some(setting.group);
                }
                rows = rows.push(self.setting(setting));
            }
            return rows;
        }
        if self.state.profiles {
            return self.profiles.view();
        }
        if self.state.group == Group::Keys {
            return self.commands();
        }
        let (new, all): (Vec<&'static Row>, Vec<&'static Row>) = self
            .state
            .group
            .rows()
            .filter(|setting| setting.is_shown(self.settings))
            .partition(|setting| setting.entry.is_some());
        let parted = !new.is_empty() && !all.is_empty();
        for (words, part) in [("All tracks", all), ("New tracks", new)] {
            rows = rows
                .push(parted.then(|| heading(words)))
                .extend(part.into_iter().map(|setting| self.setting(setting)));
        }
        rows
    }

    /// The rows that the search finds and that the window can show.
    fn found(&self) -> Vec<&'static Row> {
        let mut found = found(&self.state.query, self.settings);
        found.retain(|setting| setting.is_shown(self.settings));
        found
    }

    fn is_search(&self) -> bool {
        !self.state.query.trim().is_empty()
    }

    fn sections(&self) -> Column<'a, Message> {
        let found = self.found();
        let search = self.is_search();
        let is_chosen = !search && self.state.profiles;
        let profiles = button(text("Profiles").size(12))
            .width(Length::Fill)
            .padding([4, 8])
            .style(if is_chosen {
                style::chosen
            } else {
                style::ghost
            })
            .on_press(Message::Profile(Profiling::Open(None)));
        let sections = Group::ALL.map(|group| {
            let has = found.iter().any(|setting| setting.group == group);
            let chosen = !search && !self.state.profiles && group == self.state.group;
            button(text(group.label()).size(12))
                .width(Length::Fill)
                .padding([4, 8])
                .style(if chosen { style::chosen } else { style::ghost })
                .on_press_maybe(has.then_some(Message::Preferences(Preferring::Show(group))))
                .into()
        });
        Column::new()
            .push(profiles)
            .push(container(line(Length::Fill, 1)).padding([3, 0]))
            .extend(sections)
            .spacing(1)
            .width(SECTIONS)
    }

    fn header(&self) -> Element<'a, Message> {
        let search = text_input("Find a setting…", &self.state.query)
            .id(SEARCH)
            .size(12)
            .padding([3, 8])
            .style(style::locus)
            .on_input(|query| Message::Preferences(Preferring::Query(query)));
        let close = button(icon::view(Icon::Close, 10.0))
            .width(SMALL_BUTTON)
            .height(SMALL_BUTTON)
            .padding(0)
            .style(style::ghost)
            .on_press(Message::MenuDismissed);
        let ask = |preferring| Some(Message::Preferences(preferring));
        row![
            container(text("Settings").font(font::UI_STRONG).size(13)).width(SECTIONS + 1.0),
            search,
            action("Import…", ask(Preferring::Import)),
            action("Export…", ask(Preferring::Export)),
            container(close).id("settings-close")
        ]
        .spacing(8)
        .align_y(Alignment::Center)
        .into()
    }

    /// The line at the bottom, with the note about the last change at its left and the reset of
    /// the section at its right.
    fn footer(&self) -> Element<'a, Message> {
        let group = self.state.group;
        let changed = !self.is_search()
            && !self.state.profiles
            && group
                .rows()
                .any(|setting| setting.has_value() && setting.is_changed(self.settings));
        let reset = Message::Preferences(Preferring::ResetGroup(group));
        let note = self.state.note.as_ref().map(|note| {
            let undo = note.undo.clone().map(|undo| action("Undo", Some(undo)));
            row![text(note.text.as_str()).size(11).style(style::muted)]
                .push(undo)
                .spacing(4)
                .align_y(Alignment::Center)
        });
        row![]
            .push(note)
            .push(space::horizontal())
            .push(changed.then(|| action("Reset this section", Some(reset))))
            .height(22)
            .align_y(Alignment::Center)
            .into()
    }

    pub fn view(&self) -> Element<'a, Message> {
        let rows = scrollable(container(self.settings()).padding([0, 12]))
            .direction(Direction::Vertical(
                Scrollbar::new().width(6).scroller_width(6).margin(0),
            ))
            .style(style::scrollbar)
            .height(Length::Fill);
        let body = row![
            container(self.sections()).padding([0, 8]),
            line(1, Length::Fill),
            column![rows, container(self.footer()).padding([0, 12])].spacing(6)
        ]
        .height(Length::Fill);
        let card = container(
            column![
                container(self.header()).padding([0, 12]),
                line(Length::Fill, 1),
                body
            ]
            .spacing(10),
        )
        .id("settings-window")
        .max_width(WIDTH)
        .height((self.window.height - 2.0 * MARGIN).clamp(1.0, HEIGHT))
        .padding([10, 0])
        .style(style::menu);
        // While a command waits for keys, Escape stops this and the window stays open.
        let escape = if self.state.waiting.is_some() {
            Message::Preferences(Preferring::Wait(None))
        } else {
            Message::MenuDismissed
        };
        center(opaque(Escape::new(card, escape)))
            .padding([0, 8])
            .into()
    }
}
