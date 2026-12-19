use iced::widget::{Column, button, center, column, container, opaque, row, space, text};
use iced::{Alignment, Element, Length};

use crate::app::{Message, Preferring};
use crate::chrome::{self, keys, modifier, shift_keys};
use crate::icon::{self, Icon};
use crate::settings::rows::TIPS;
use crate::settings::{Drag, MouseSettings, Settings, Wheel};
use crate::shortcuts::Command;
use crate::{font, style};

const WIDTH: f32 = 720.0;

/// A mouse action with Ctrl or Cmd, for example "Ctrl+wheel".
fn held(action: &str) -> String {
    format!("{}+{action}", modifier())
}

/// The main mouse actions, as the settings have them.
pub fn tips(mouse: MouseSettings) -> String {
    let drag = match mouse.drag {
        Drag::Move => "Drag to move",
        Drag::Select => "Drag to zoom to a range",
    };
    let wheel = match mouse.wheel {
        Wheel::Scroll => held("wheel"),
        Wheel::Zoom => "Wheel".to_owned(),
    };
    format!("{drag} · {wheel} to zoom · Right-click a track for its menu · F1 for all keys")
}

pub fn strip<'a>(mouse: MouseSettings) -> Element<'a, Message> {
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
        text(tips(mouse)).size(11).style(style::muted),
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

fn group(title: &'static str, rows: Vec<(String, &'static str)>) -> Group {
    Group { title, rows }
}

/// All keys and mouse actions in groups. The settings change what the mouse does.
pub fn groups(mouse: MouseSettings) -> [Group; 6] {
    let (back, forward) = if cfg!(target_os = "macos") {
        ("Cmd+[", "Cmd+]")
    } else {
        ("Alt+Left", "Alt+Right")
    };
    let (moves, selects) = match mouse.drag {
        Drag::Move => ("Drag the tracks".to_owned(), held("drag the tracks")),
        Drag::Select => (held("drag the tracks"), "Drag the tracks".to_owned()),
    };
    let (scrolls, zooms) = match mouse.wheel {
        Wheel::Scroll => ("Wheel".to_owned(), held("wheel")),
        Wheel::Zoom => (held("wheel"), "Wheel".to_owned()),
    };
    [
        group(
            "Move",
            vec![
                (format!("{moves}, Shift+wheel"), "Move along the sequence"),
                (scrolls, "Scroll the tracks"),
                ("Left, Right".to_owned(), "Move a quarter view"),
                ("Shift+Left, Shift+Right".to_owned(), "Move a full view"),
                (format!("{back}, {forward}"), "Go back or forward"),
                (keys('L'), "Go to a locus or a name"),
                (shift_keys('F'), "Find a sequence"),
                ("Enter, Shift+Enter".to_owned(), "Next or previous match"),
            ],
        ),
        group(
            "Zoom",
            vec![
                (format!("{zooms}, + or -"), "Zoom in or out"),
                ("Double-click the tracks".to_owned(), "Zoom in"),
                (format!("Drag on the ruler, {selects}"), "Zoom to a range"),
            ],
        ),
        group(
            "Regions",
            vec![
                (keys('D'), "Add the view"),
                ("Shift+drag on the ruler".to_owned(), "Add a range"),
            ],
        ),
        group(
            "Tracks",
            vec![
                ("Right-click a track".to_owned(), "Track menu"),
                (shift_keys('T'), "Show the tracks panel"),
                ("Drag its name".to_owned(), "Move a track"),
                ("Double-click its name".to_owned(), "Rename a track"),
                ("Drag the bottom edge".to_owned(), "Set the height"),
                ("Double-click the edge".to_owned(), "Show all rows"),
                (
                    format!("{}, {}", keys('F'), keys('B')),
                    "Next or previous feature",
                ),
                ("T, F, U".to_owned(), "Mark a variant in review"),
                ("N, P".to_owned(), "Next or previous variant in review"),
                ("Click the card".to_owned(), "Keep a card open"),
                ("Right-click the sequence".to_owned(), "Strand and frames"),
            ],
        ),
        group(
            "Files and images",
            vec![
                (keys('O'), "Open a file"),
                ("Drop them on genie".to_owned(), "Open files"),
                (keys('U'), "Open a URL"),
                (keys('S'), "Save the session"),
                (keys('E'), "Export an image"),
                (keys('C'), "Copy the locus or a card"),
                ("Right-click the ruler".to_owned(), "Copy the sequence"),
                (keys('Z'), "Undo the last work on tracks"),
                (
                    format!("{}, {}", keys('Y'), crate::chrome::shift_keys('Z')),
                    "Redo",
                ),
            ],
        ),
        group(
            "Help",
            vec![
                (keys('K'), "Find an action"),
                (keys(','), "Open the settings"),
                ("F1".to_owned(), "Show this list"),
                ("Escape".to_owned(), "Close menus and cards"),
            ],
        ),
    ]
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
    let [moving, zoom, regions, tracks, files, help] = groups(settings.mouse);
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
    let left = column![section(moving), section(zoom), section(regions)].spacing(14);
    let right = column![section(tracks), section(files), section(help)].spacing(14);
    let body = row![
        left.width(Length::FillPortion(1)),
        right.width(Length::FillPortion(1))
    ]
    .spacing(32);
    let card = container(column![title, body].spacing(14))
        .id("help-dialog")
        .width(WIDTH)
        .padding(16)
        .style(style::menu);
    center(opaque(card)).into()
}

#[cfg(test)]
mod tests {
    use super::{groups, tips};
    use crate::chrome::{keys, modifier};
    use crate::settings::{Drag, MouseSettings, Wheel};

    fn rows(mouse: MouseSettings) -> Vec<(String, &'static str)> {
        groups(mouse)
            .into_iter()
            .flat_map(|group| group.rows)
            .collect()
    }

    const OTHER: MouseSettings = MouseSettings {
        wheel: Wheel::Zoom,
        drag: Drag::Select,
        speed: 100,
    };

    #[test]
    fn groups_name_each_key_once() {
        for mouse in [MouseSettings::default(), OTHER] {
            let rows: Vec<String> = rows(mouse).into_iter().map(|(keys, _)| keys).collect();
            let mut unique = rows.clone();
            unique.sort();
            unique.dedup();
            assert_eq!(unique.len(), rows.len());
            assert!(rows.contains(&keys('D')));
        }
    }

    #[test]
    fn the_help_follows_the_mouse_settings() {
        let keys = |mouse, action| {
            let found = rows(mouse).into_iter().find(|(_, about)| *about == action);
            found.map(|(keys, _)| keys).unwrap_or_default()
        };
        let (usual, held) = (MouseSettings::default(), modifier());
        let wheel = format!("{held}+wheel");
        assert_eq!(keys(usual, "Scroll the tracks"), "Wheel");
        assert_eq!(keys(OTHER, "Scroll the tracks"), wheel);
        assert_eq!(keys(usual, "Zoom in or out"), format!("{wheel}, + or -"));
        assert_eq!(keys(OTHER, "Zoom in or out"), "Wheel, + or -");
        assert_eq!(
            keys(usual, "Zoom to a range"),
            format!("Drag on the ruler, {held}+drag the tracks")
        );
        assert_eq!(
            keys(OTHER, "Zoom to a range"),
            "Drag on the ruler, Drag the tracks"
        );
        assert!(tips(usual).starts_with(&format!("Drag to move · {wheel} to zoom · ")));
        assert!(tips(OTHER).starts_with("Drag to zoom to a range · Wheel to zoom · "));
    }
}
