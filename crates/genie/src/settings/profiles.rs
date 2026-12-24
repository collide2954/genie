//! The profiles in the settings window. A click on a profile shows what it changes, its tracks for
//! the open genome and its genes.

use iced::widget::{Column, column, container, row, space, text, text_input};
use iced::{Alignment, Element, Length, Padding};

use crate::app::{Message, Profiling};
use crate::button::button;
use crate::profile::{Change, Profile, Profiles, built_in, changes, tracks_text};
use crate::style;

use super::Settings;
use super::window::{action, line};

/// The space at the left of the details of a profile.
const INDENT: f32 = 8.0;
/// The width of the columns with the values of a setting.
const VALUE: f32 = 110.0;
/// The widest field for the name of a new profile.
const FIELD: f32 = 240.0;

/// What the window shows about the profiles.
pub struct Page<'a> {
    pub setups: &'a Profiles,
    pub settings: &'a Settings,
    /// The profile that shows its details.
    pub shown: Option<&'a Profile>,
    /// The name of the open genome.
    pub genome: Option<String>,
    /// The tracks of the shown profile for the open genome. True for the ones that are open.
    pub tracks: Vec<(String, bool)>,
    /// The servers that the tracks come from.
    pub places: Option<String>,
}

fn heading<'a>(words: impl text::IntoFragment<'a>) -> Element<'a, Message> {
    text(words).size(11).style(style::muted).into()
}

fn main_action<'a>(words: String, profiling: Profiling) -> Element<'a, Message> {
    button(text(words).size(12))
        .padding([3, 10])
        .style(style::primary)
        .on_press(Message::Profile(profiling))
        .into()
}

/// A part of the details that starts below the name of the profile. Buttons without a color have
/// this space in them.
fn inset<'a>(part: impl Into<Element<'a, Message>>) -> Element<'a, Message> {
    container(part).padding(Padding::ZERO.left(INDENT)).into()
}

/// A setting that the profile changes, with its value now and its value in the profile.
fn change<'a>(change: Change) -> Element<'a, Message> {
    let cell = |words: String| text(words).size(12).width(VALUE);
    row![
        text(change.name).size(12).width(Length::Fill),
        cell(change.before).style(style::muted),
        cell(change.after)
    ]
    .spacing(8)
    .into()
}

impl<'a> Page<'a> {
    pub fn view(&self) -> Column<'a, Message> {
        let own = self.setups.own().iter();
        column![]
            .extend(built_in().iter().map(|profile| self.profile(profile)))
            .push(container(heading("Your own")).padding(Padding::ZERO.top(8).left(8)))
            .extend(own.map(|profile| self.profile(profile)))
            .push(self.field())
            .spacing(2)
    }

    fn is_used(&self, profile: &Profile) -> bool {
        self.setups.is_used(&profile.name)
    }

    fn profile(&self, profile: &'a Profile) -> Element<'a, Message> {
        let is_shown = self
            .shown
            .is_some_and(|shown| shown.is_named(&profile.name));
        let used = self.is_used(profile).then(|| heading("In use"));
        let title = row![text(profile.name.as_str()).size(12), space::horizontal()]
            .push(used)
            .align_y(Alignment::Center);
        let about = (!profile.about.is_empty())
            .then(|| text(profile.about.as_str()).size(11).style(style::muted));
        let show = Profiling::Show(profile.name.clone());
        let title = button(column![title].push(about).spacing(1))
            .width(Length::Fill)
            .padding([4, 8])
            .style(if is_shown {
                style::chosen
            } else {
                style::ghost
            })
            .on_press(Message::Profile(show));
        column![title]
            .push(is_shown.then(|| self.details(profile)))
            .into()
    }

    fn details(&self, profile: &'a Profile) -> Element<'a, Message> {
        let (after, _) = self.setups.with(profile, self.settings);
        let changes = changes(self.settings, &after);
        let has_changes = !changes.is_empty();
        let table = has_changes.then(|| {
            let value = |words| container(heading(words)).width(VALUE);
            let names = row![
                container(heading("Setting")).width(Length::Fill),
                value("Now"),
                value("Profile")
            ];
            column![names.spacing(8)]
                .extend(changes.into_iter().map(change))
                .spacing(3)
        });
        let content = column![]
            .push(table.map(inset))
            .push(self.track_list(profile).map(inset))
            .push(self.genes(profile))
            .push(self.actions(profile, has_changes))
            .push(inset(line(Length::Fill, 1)))
            .spacing(10);
        let sides = Padding::ZERO.right(INDENT);
        container(content).padding(sides.top(6).bottom(6)).into()
    }

    /// The tracks for the open genome. Without a genome, the genomes that have tracks. The heading
    /// names the servers, because genie reads from them after a click.
    fn track_list(&self, profile: &'a Profile) -> Option<Element<'a, Message>> {
        let from = self.places.as_ref();
        let from = from.map_or_else(String::new, |places| format!(" from {places}"));
        let Some(genome) = &self.genome else {
            let genomes = profile.genomes();
            let words = format!("Tracks for {}{from}", genomes.join(", "));
            return (!genomes.is_empty()).then(|| heading(words));
        };
        if self.tracks.is_empty() {
            return Some(heading(format!("No tracks for {genome}")));
        }
        let tracks = self.tracks.iter().map(|(name, is_there)| {
            let there = is_there.then(|| heading("Added"));
            row![text(name.clone()).size(12), space::horizontal()]
                .push(there)
                .align_y(Alignment::Center)
                .into()
        });
        let list = column![heading(format!("Tracks for {genome}{from}"))]
            .extend(tracks)
            .spacing(3);
        Some(list.into())
    }

    fn genes(&self, profile: &'a Profile) -> Option<Element<'a, Message>> {
        if profile.genes.is_empty() {
            return None;
        }
        let genes = profile.genes.iter().map(|gene| {
            let go = Message::Profile(Profiling::Gene(gene.clone()));
            action(gene.as_str(), self.genome.is_some().then_some(go))
        });
        let genes = row![].extend(genes).spacing(2).wrap();
        Some(column![inset(heading("Genes")), genes].spacing(3).into())
    }

    fn actions(&self, profile: &'a Profile, has_changes: bool) -> Element<'a, Message> {
        let name = || profile.name.clone();
        let missing = self.tracks.iter().filter(|(_, is_there)| !is_there).count();
        let tracks = tracks_text(missing);
        let is_used = self.is_used(profile);
        let is_new = has_changes || !is_used;
        let (first, second) = match (is_new, missing) {
            (true, 0) => (
                Some(main_action("Use".to_owned(), Profiling::Use(name(), false))),
                None,
            ),
            (true, _) => (
                Some(main_action(
                    format!("Use with {tracks}"),
                    Profiling::Use(name(), true),
                )),
                Some(action(
                    "Use without tracks",
                    Some(Message::Profile(Profiling::Use(name(), false))),
                )),
            ),
            (false, 0) => (None, None),
            (false, _) => (
                Some(main_action(format!("Add {tracks}"), Profiling::Add(name()))),
                None,
            ),
        };
        let own = self.setups.own();
        let is_own = own.iter().any(|own| own.is_named(&profile.name));
        let stop = Message::Profile(Profiling::Stop);
        let stop = is_used.then(|| action("Stop using", Some(stop)));
        let delete = Message::Profile(Profiling::Delete(name()));
        let delete = (is_own && !is_used).then(|| action("Delete", Some(delete)));
        let export = Message::Profile(Profiling::Export(name()));
        let left = if first.is_some() { INDENT } else { 0.0 };
        row![]
            .push(first)
            .push(second)
            .push(stop)
            .push(action("Export…", Some(export)))
            .push(delete)
            .spacing(4)
            .padding(Padding::ZERO.left(left))
            .align_y(Alignment::Center)
            .into()
    }

    /// The field for the name of a new profile, with the button that saves it.
    fn field(&self) -> Element<'a, Message> {
        let name = self.setups.name.as_str();
        let takes = Profiles::takes(name);
        let words = if takes && self.setups.find(name).is_some() {
            "Replace"
        } else {
            "Save the settings and web tracks"
        };
        let input = text_input("Name of a new profile", name)
            .size(12)
            .padding([3, 8])
            .width(FIELD)
            .style(style::locus)
            .on_input(|name| Message::Profile(Profiling::Name(name)))
            .on_submit_maybe(takes.then_some(Message::Profile(Profiling::Save)));
        let save = takes.then_some(Message::Profile(Profiling::Save));
        container(
            row![input, action(words, save)]
                .spacing(4)
                .align_y(Alignment::Center),
        )
        .padding([4, 8])
        .into()
    }
}
