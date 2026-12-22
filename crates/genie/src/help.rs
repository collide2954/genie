use iced::widget::{Column, center, column, container, opaque, row, space, text};
use iced::{Alignment, Element, Length};

use crate::app::{Message, Preferring};
use crate::button::button;
use crate::chrome;
use crate::icon::{self, Icon};
use crate::settings::rows::TIPS;
use crate::settings::{Drag, Settings, Wheel};
use crate::shortcuts::{Command, modifier};
use crate::{font, style};
use genie_core::review::Verdict;
use genie_render::controls::{PAGE, STEP, ZOOM};

const WIDTH: f32 = 720.0;

/// A mouse action with Ctrl or Cmd, for example "Ctrl+wheel".
fn held(action: &str) -> String {
    format!("{}+{action}", modifier())
}

/// The main mouse actions and the keys of the help, as the settings have them.
pub fn tips(settings: &Settings) -> String {
    let mouse = settings.mouse;
    let drag = match mouse.drag {
        Drag::Move => "Drag to move",
        Drag::Select => "Drag to zoom to a range",
    };
    let wheel = match mouse.wheel {
        Wheel::Scroll => held("wheel"),
        Wheel::Zoom => "Wheel".to_owned(),
    };
    let tips = format!("{drag} · {wheel} to zoom · Right-click a track for its menu");
    let help = settings.keys.hint(Command::Help);
    if help.is_empty() {
        tips
    } else {
        format!("{tips} · {help} for all keys")
    }
}

pub fn strip<'a>(settings: &Settings) -> Element<'a, Message> {
    let close = container(
        button(icon::view(Icon::Close, 9.0))
            .width(16)
            .height(16)
            .padding(0)
            .style(style::ghost)
            .on_press(Message::Preferences(Preferring::Set(
                TIPS,
                "off".to_owned(),
            ))),
    )
    .id("tips-close");
    row![
        text(tips(settings)).size(11).style(style::muted),
        space::horizontal(),
        chrome::tip(
            close,
            "Hide the tips",
            iced::widget::tooltip::Position::Left
        )
    ]
    .padding([2, 8])
    .align_y(Alignment::Center)
    .into()
}

pub struct Group {
    pub title: &'static str,
    pub rows: Vec<(String, &'static str)>,
}

/// The keys and mouse actions in groups, for the two columns of the list. A command without keys
/// has no row.
pub fn columns(settings: &Settings) -> [Vec<Group>; 2] {
    let left = [moving(settings), zooming(settings)]
        .into_iter()
        .chain([regions(settings), looks(settings)]);
    let right = [tracks(settings), files(settings), help(settings)];
    let has_rows = |group: &Group| !group.rows.is_empty();
    [
        left.filter(has_rows).collect(),
        right.into_iter().filter(has_rows).collect(),
    ]
}

/// The rows that have keys or a mouse action, in a group.
fn group<const ROWS: usize>(title: &'static str, rows: [(String, &'static str); ROWS]) -> Group {
    let rows = rows.into_iter().filter(|(keys, _)| !keys.is_empty());
    Group {
        title,
        rows: rows.collect(),
    }
}

/// A mouse action with the keys that do the same.
fn or_keys(action: &str, keys: &str) -> String {
    if keys.is_empty() {
        action.to_owned()
    } else {
        format!("{action}, {keys}")
    }
}

fn moving(settings: &Settings) -> Group {
    let keys = &settings.keys;
    let drags = match settings.mouse.drag {
        Drag::Move => "Drag the tracks".to_owned(),
        Drag::Select => held("drag the tracks"),
    };
    let scrolls = match settings.mouse.wheel {
        Wheel::Scroll => "Wheel".to_owned(),
        Wheel::Zoom => held("wheel"),
    };
    let quarter = [Command::Pan(STEP), Command::Pan(-STEP)];
    let page = [Command::Pan(PAGE), Command::Pan(-PAGE)];
    group(
        "Move",
        [
            (format!("{drags}, Shift+wheel"), "Move along the sequence"),
            (scrolls, "Scroll the tracks"),
            (keys.hints(&quarter, ", "), "Move a quarter view"),
            (keys.hints(&page, ", "), "Move a full view"),
            (
                keys.hints(&[Command::Back, Command::Forward], ", "),
                "Go back or forward",
            ),
            (keys.all(Command::FocusLocus), "Go to a locus or a name"),
            (keys.all(Command::Find), "Find a sequence"),
            ("Enter, Shift+Enter".to_owned(), "Next or previous match"),
        ],
    )
}

fn zooming(settings: &Settings) -> Group {
    let keys = &settings.keys;
    let wheel = match settings.mouse.wheel {
        Wheel::Scroll => held("wheel"),
        Wheel::Zoom => "Wheel".to_owned(),
    };
    let selects = match settings.mouse.drag {
        Drag::Move => held("drag the tracks"),
        Drag::Select => "Drag the tracks".to_owned(),
    };
    let zoom = [Command::Zoom(ZOOM), Command::Zoom(1.0 / ZOOM)];
    group(
        "Zoom",
        [
            (
                or_keys(&wheel, &keys.hints(&zoom, " or ")),
                "Zoom in or out",
            ),
            ("Double-click the tracks".to_owned(), "Zoom in"),
            (format!("Drag on the ruler, {selects}"), "Zoom to a range"),
            (keys.all(Command::Whole), "Show the whole chromosome"),
            (keys.all(Command::Genome), "Show the whole genome"),
        ],
    )
}

fn regions(settings: &Settings) -> Group {
    let keys = &settings.keys;
    group(
        "Annotations",
        [
            (keys.all(Command::AddRegion), "Add the view as a region"),
            ("Shift+drag on the ruler".to_owned(), "Add a region"),
            (keys.all(Command::Regions), "Show the annotations"),
            (keys.all(Command::Annotate), "Add labels to the tracks"),
        ],
    )
}

/// The commands that change the look. They have no keys in a new genie.
fn looks(settings: &Settings) -> Group {
    let keys = &settings.keys;
    group(
        "Look",
        [
            (keys.all(Command::Flip("grid")), "Show the grid lines"),
            (keys.all(Command::Flip("center")), "Show the center line"),
            (keys.all(Command::Theme), "Change the theme"),
        ],
    )
}

fn tracks(settings: &Settings) -> Group {
    let keys = &settings.keys;
    let marks = [Verdict::True, Verdict::False, Verdict::Unsure].map(Command::Mark);
    group(
        "Tracks",
        [
            ("Right-click a track".to_owned(), "Track menu"),
            (keys.all(Command::TrackList), "Show the tracks panel"),
            ("Drag its name".to_owned(), "Move a track"),
            ("Double-click its name".to_owned(), "Rename a track"),
            ("Drag the bottom edge".to_owned(), "Set the height"),
            ("Double-click the edge".to_owned(), "Show all rows"),
            (
                keys.hints(&[Command::NextFeature, Command::PreviousFeature], ", "),
                "Next or previous feature",
            ),
            (keys.hints(&marks, ", "), "Mark a variant in review"),
            (
                keys.hints(&[Command::Step(true), Command::Step(false)], ", "),
                "Next or previous variant in review",
            ),
            ("Click the card".to_owned(), "Keep a card open"),
            (keys.all(Command::Card), "Open the card in the center"),
            ("Right-click the sequence".to_owned(), "Strand and frames"),
        ],
    )
}

fn files(settings: &Settings) -> Group {
    let keys = &settings.keys;
    group(
        "Files and images",
        [
            (keys.all(Command::Open), "Open a file"),
            ("Drop them on genie".to_owned(), "Open files"),
            (keys.all(Command::OpenUrl), "Open a URL"),
            (keys.all(Command::SaveSession), "Save the session"),
            (keys.all(Command::Export), "Export an image"),
            (keys.all(Command::Copy), "Copy the locus or a card"),
            ("Right-click the ruler".to_owned(), "Copy the sequence"),
            (keys.all(Command::Undo), "Undo the last work on tracks"),
            (keys.all(Command::Redo), "Redo"),
        ],
    )
}

fn help(settings: &Settings) -> Group {
    let keys = &settings.keys;
    group(
        "Help",
        [
            (keys.all(Command::Palette), "Find an action"),
            (keys.all(Command::Settings), "Open the settings"),
            (keys.all(Command::Help), "Show this list"),
            ("Tab, Shift+Tab".to_owned(), "Go through the buttons"),
            ("Enter".to_owned(), "Push the button or open the menu"),
            ("Escape".to_owned(), "Close menus and cards"),
        ],
    )
}
fn section<'a>(group: Group) -> Column<'a, Message> {
    let rows = group.rows.into_iter().map(|(keys, action)| {
        row![
            text(action).size(12).width(Length::Fill),
            text(keys).size(11).style(style::muted),
        ]
        .spacing(12)
        .align_y(Alignment::Center)
        .into()
    });
    column![text(group.title).size(11).style(style::muted)]
        .extend(rows)
        .spacing(4)
}

pub fn view<'a>(settings: &Settings) -> Element<'a, Message> {
    let close = container(
        button(icon::view(Icon::Close, 10.0))
            .width(20)
            .height(20)
            .padding(0)
            .style(style::ghost)
            .on_press(Message::Command(Command::Help)),
    )
    .id("help-close");
    let title = row![
        text("Keys and mouse").font(font::UI_STRONG).size(13),
        space::horizontal(),
        close
    ]
    .align_y(Alignment::Center);
    let columns = columns(settings).map(|groups| {
        let sections = groups.into_iter().map(|group| section(group).into());
        Column::with_children(sections)
            .spacing(14)
            .width(Length::FillPortion(1))
            .into()
    });
    let body = row(columns).spacing(32);
    let card = container(column![title, body].spacing(14))
        .id("help-dialog")
        .width(WIDTH)
        .padding(16)
        .style(style::menu);
    center(opaque(card)).into()
}

#[cfg(test)]
mod tests {
    use super::{columns, tips};
    use crate::settings::{Drag, MouseSettings, Settings, Wheel};
    use crate::shortcuts::modifier;

    fn rows(settings: &Settings) -> Vec<(String, &'static str)> {
        columns(settings)
            .into_iter()
            .flatten()
            .flat_map(|group| group.rows)
            .collect()
    }

    /// The keys of an action. The text is empty for an action that the list does not have.
    fn keys(settings: &Settings, action: &str) -> String {
        let found = rows(settings)
            .into_iter()
            .find(|(_, about)| *about == action);
        found.map(|(keys, _)| keys).unwrap_or_default()
    }

    /// Settings with the two other actions of the mouse.
    fn other() -> Settings {
        Settings {
            mouse: MouseSettings {
                wheel: Wheel::Zoom,
                drag: Drag::Select,
                speed: 100,
            },
            ..Settings::default()
        }
    }

    #[test]
    fn the_list_names_each_key_once() {
        for settings in [Settings::default(), other()] {
            let rows = rows(&settings);
            let mut unique: Vec<&String> = rows.iter().map(|(keys, _)| keys).collect();
            unique.sort();
            unique.dedup();
            assert_eq!(unique.len(), rows.len());
            assert_eq!(
                keys(&settings, "Add the view as a region"),
                format!("{}+D", modifier())
            );
        }
    }

    #[test]
    fn the_help_follows_the_mouse_settings() {
        let (usual, other, held) = (Settings::default(), other(), modifier());
        let wheel = format!("{held}+wheel");
        assert_eq!(keys(&usual, "Scroll the tracks"), "Wheel");
        assert_eq!(keys(&other, "Scroll the tracks"), wheel);
        assert_eq!(keys(&usual, "Zoom in or out"), format!("{wheel}, + or -"));
        assert_eq!(keys(&other, "Zoom in or out"), "Wheel, + or -");
        assert_eq!(
            keys(&usual, "Zoom to a range"),
            format!("Drag on the ruler, {held}+drag the tracks")
        );
        assert_eq!(
            keys(&other, "Zoom to a range"),
            "Drag on the ruler, Drag the tracks"
        );
        let first = tips(&usual);
        assert!(first.starts_with(&format!("Drag to move · {wheel} to zoom · ")));
        assert!(first.ends_with(" · F1 for all keys"), "{first}");
        assert!(tips(&other).starts_with("Drag to zoom to a range · Wheel to zoom · "));
    }

    /// An action shows with the keys that it has now. A group without keys does not show.
    #[test]
    fn the_help_follows_the_keys_of_the_settings() {
        let mut settings = Settings::default();
        let has_look = |settings: &Settings| {
            let groups = columns(settings).into_iter().flatten();
            groups.map(|group| group.title).any(|title| title == "Look")
        };
        assert!(!has_look(&settings));
        assert_eq!(keys(&settings, "Move a quarter view"), "Left, Right");
        assert_eq!(keys(&settings, "Mark a variant in review"), "T, F, U");
        let redo = format!("{0}+Y, {0}+Shift+Z", modifier());
        assert_eq!(keys(&settings, "Redo"), redo);
        for (key, text) in [
            ("key-grid", "G"),
            ("key-left", "H"),
            ("key-right", ""),
            ("key-zoom-in", ""),
            ("key-zoom-out", ""),
            ("key-open", "F9 F10"),
            ("key-find", ""),
            ("key-help", ""),
        ] {
            assert!(settings.set(key, text), "{key}");
        }
        assert!(has_look(&settings));
        assert_eq!(keys(&settings, "Show the grid lines"), "G");
        assert_eq!(keys(&settings, "Move a quarter view"), "H");
        assert_eq!(
            keys(&settings, "Zoom in or out"),
            format!("{}+wheel", modifier())
        );
        assert_eq!(keys(&settings, "Open a file"), "F9, F10");
        assert_eq!(keys(&settings, "Find a sequence"), "");
        assert!(tips(&settings).ends_with(" · Right-click a track for its menu"));
    }
}
