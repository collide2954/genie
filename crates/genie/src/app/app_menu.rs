use iced::widget::{Column, mouse_area, row, space, stack, text};
use iced::{Alignment, Element, Length, Point};

use crate::button::{Button, button};
use crate::chrome::{self, Controls};
use crate::genome;
use crate::menu;
use crate::recent::Entry;
use crate::shortcuts::Command;
use crate::style;

use super::hubs::Hubbing;
use super::{Genie, Making, Message, Popup, Updating, additions};
use crate::track::Made;

const WIDTH: f32 = 216.0;
const RECENT_WIDTH: f32 = 280.0;
const MADE_WIDTH: f32 = 168.0;
const ROW: f32 = 24.0;
const ROWS: f32 = 12.0;
/// The place of the Recent row in the menu, from the top.
const RECENT_ROW: f32 = 3.0;
/// The place of the row of the tracks made from the reference, under one separator.
const MADE_ROW: f32 = 7.0;
const SEPARATORS: f32 = 2.0;
const SEPARATOR: f32 = 8.0;
const PADDING: f32 = 4.0;
const OVERLAP: f32 = 4.0;

fn hover(item: Element<'static, Message>, recent: bool) -> Element<'static, Message> {
    mouse_area(item)
        .on_enter(Message::RecentMenu(recent))
        .into()
}

/// The tracks that genie makes from the reference, for the list beside the genie menu.
fn made_items() -> Vec<Element<'static, Message>> {
    additions()
        .into_iter()
        .map(|(label, message)| menu::item(label, message, false, true))
        .collect()
}

/// A row of the genie menu that opens a list beside the menu.
fn opener(label: &'static str, open: bool, message: Option<Message>) -> Button<'static, Message> {
    button(
        row![
            text(label).size(12),
            space::horizontal(),
            text("›").size(12).style(style::muted)
        ]
        .align_y(Alignment::Center),
    )
    .width(Length::Fill)
    .padding([3, 8])
    .style(if open { style::chosen } else { style::ghost })
    .on_press_maybe(message)
}

impl Genie {
    pub(super) fn toggle_app_menu(&mut self) {
        if matches!(
            self.popup,
            Some(Popup::App | Popup::AppRecent | Popup::AppMade)
        ) {
            self.close_menus();
        } else {
            self.toggle(Popup::App);
        }
    }

    pub(super) fn show_recent(&mut self, open: bool) {
        if matches!(
            self.popup,
            Some(Popup::App | Popup::AppRecent | Popup::AppMade)
        ) {
            let recent = open && !self.recent.entries().is_empty();
            self.popup = Some(if recent { Popup::AppRecent } else { Popup::App });
        }
    }

    /// Shows the list of the tracks made from the reference beside the genie menu, or hides it.
    pub(super) fn show_made(&mut self, open: bool) {
        if matches!(
            self.popup,
            Some(Popup::App | Popup::AppRecent | Popup::AppMade)
        ) {
            let made = open && self.session.is_some();
            self.popup = Some(if made { Popup::AppMade } else { Popup::App });
        }
    }

    pub(super) fn app_menu(&self) -> Option<Element<'_, Message>> {
        if !matches!(
            self.popup,
            Some(Popup::App | Popup::AppRecent | Popup::AppMade)
        ) {
            return None;
        }
        let at = Point::new(chrome::brand_x(Controls::CURRENT), chrome::BAR_HEIGHT + 1.0);
        let height = ROWS * ROW + SEPARATORS * SEPARATOR + 2.0 * PADDING;
        let main = menu::sized(self.app_items(), at, self.window, (WIDTH, height));
        let (items, beside, extent) = match self.popup {
            Some(Popup::AppRecent) => {
                let count = self.recent.entries().len() as f32;
                let beside = Point::new(at.x + WIDTH - OVERLAP, at.y + PADDING + RECENT_ROW * ROW);
                (
                    self.recent_items(),
                    beside,
                    (RECENT_WIDTH, count * ROW + 2.0 * PADDING),
                )
            }
            Some(Popup::AppMade) => {
                let top = at.y + PADDING + MADE_ROW * ROW + SEPARATOR;
                let count = made_items().len() as f32;
                (
                    Column::new().spacing(1).extend(made_items()),
                    Point::new(at.x + WIDTH - OVERLAP, top),
                    (MADE_WIDTH, count * ROW + 2.0 * PADDING),
                )
            }
            _ => return Some(main),
        };
        let submenu = menu::sized(items, beside, self.window, extent);
        Some(stack![main, submenu].into())
    }

    /// An item that runs a command, with the keys of the command.
    fn command_item(
        &self,
        label: &'static str,
        command: Command,
        enabled: bool,
    ) -> Element<'static, Message> {
        let keys = self.settings.keys.hint(command);
        let item = menu::keyed(label, keys, Message::Command(command), enabled);
        hover(item, false)
    }

    fn app_items(&self) -> Column<'_, Message> {
        let session = self.session.is_some();
        let any = !self.recent.entries().is_empty();
        let recent = opener(
            "Recent",
            self.popup == Some(Popup::AppRecent),
            any.then_some(Message::RecentMenu(true)),
        );
        let made = opener(
            "Reference tracks",
            self.popup == Some(Popup::AppMade),
            session.then_some(Message::MadeMenu(true)),
        );
        let own = Message::Made(Making::Add(Made::Own(1)));
        Column::new()
            .spacing(1)
            .push(self.command_item("Open file…", Command::Open, true))
            .push(self.command_item("Open URL…", Command::OpenUrl, true))
            .push(hover(
                menu::item("Open a track hub…", Message::Hub(Hubbing::Ask), false, true),
                false,
            ))
            .push(hover(recent.into(), true))
            .push(menu::separator())
            .push(self.command_item("Save session", Command::SaveSession, session))
            .push(self.command_item("Export view…", Command::Export, session))
            .push(self.command_item("Find a sequence…", Command::Find, session))
            .push(mouse_area(made).on_enter(Message::MadeMenu(true)))
            .push(hover(
                menu::item("New feature track", own, false, session),
                false,
            ))
            .push(self.command_item("Show the whole genome", Command::Genome, session))
            .push(menu::separator())
            .push(self.command_item("Keys and mouse…", Command::Help, true))
            .push(self.command_item("Settings…", Command::Settings, true))
            .push(hover(
                menu::item(
                    "Check for updates…",
                    Message::Update(Updating::Check),
                    false,
                    true,
                ),
                false,
            ))
    }

    fn recent_items(&self) -> Column<'_, Message> {
        let items = self.recent.entries().iter().filter_map(|entry| {
            let (name, place, message) = match entry {
                Entry::Location(location) => (
                    location.name(),
                    location.place(),
                    Message::Reopen(location.clone()),
                ),
                Entry::Genome(id) => {
                    let genome = genome::find(id)?;
                    (
                        genome.label,
                        format!("{} {}", genome.species, genome.assembly),
                        Message::Genome(genome.id),
                    )
                }
            };
            let line = row![
                text(name).size(12).wrapping(text::Wrapping::None),
                text(place)
                    .size(11)
                    .style(style::muted)
                    .wrapping(text::Wrapping::None)
            ]
            .spacing(8)
            .align_y(Alignment::Center);
            Some(
                button(line)
                    .width(Length::Fill)
                    .padding([3, 8])
                    .clip(true)
                    .style(style::ghost)
                    .on_press(message)
                    .into(),
            )
        });
        Column::new().spacing(1).extend(items)
    }
}
