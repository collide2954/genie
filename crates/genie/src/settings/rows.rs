//! The table of the settings. A new setting needs one row here. The settings file, the settings
//! window, its search and its resets, the export and the import all use this table.

use crate::theme::Appearance;

use super::{Density, Settings};

pub const GNOMAD: &str = "gnomad";
pub const GTEX: &str = "gtex";
pub const TIPS: &str = "tips";

/// A section of the settings window.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Group {
    #[default]
    Look,
    Files,
    Web,
}

impl Group {
    pub const ALL: [Self; 3] = [Self::Look, Self::Files, Self::Web];

    pub fn label(self) -> &'static str {
        match self {
            Self::Look => "Look",
            Self::Files => "Start and files",
            Self::Web => "Web services",
        }
    }

    pub fn rows(self) -> impl Iterator<Item = &'static Row> {
        ROWS.iter().filter(move |row| row.group == self)
    }
}

/// The numbers that a setting takes, with the step of its buttons and its unit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Range {
    pub least: u16,
    pub most: u16,
    pub step: u16,
    pub unit: &'static str,
}

impl Range {
    fn has(self, number: u16) -> bool {
        (self.least..=self.most).contains(&number)
    }

    /// The next multiple of the step over or under a number, or nothing at the end of the range.
    pub fn next(self, number: u16, up: bool) -> Option<u16> {
        let next = if up {
            (number / self.step)
                .saturating_add(1)
                .saturating_mul(self.step)
        } else {
            number.saturating_sub(1) / self.step * self.step
        };
        Some(next.clamp(self.least, self.most)).filter(|next| *next != number)
    }
}

/// How the settings window shows a setting, and which values the setting takes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Switch,
    /// One of a few words of the settings file, each with its label.
    Choice(&'static [(&'static str, &'static str)]),
    Number(Range),
    /// The size of the cache, with a button that clears it.
    Cache,
    /// The version of genie, with a button that checks for a newer one.
    Version,
}

/// A value of a setting as text, as the settings file has it.
trait Value: Sized {
    fn read(text: &str) -> Option<Self>;
    fn text(&self) -> String;
}

impl Value for bool {
    fn read(text: &str) -> Option<Self> {
        match text {
            "on" => Some(true),
            "off" => Some(false),
            _ => None,
        }
    }

    fn text(&self) -> String {
        if *self { "on" } else { "off" }.to_owned()
    }
}

impl Value for u16 {
    fn read(text: &str) -> Option<Self> {
        text.trim().parse().ok()
    }

    fn text(&self) -> String {
        self.to_string()
    }
}

/// The words of the values of an enum in the settings file.
macro_rules! words {
    ($kind:ty { $($variant:ident => $word:literal),+ $(,)? }) => {
        impl Value for $kind {
            fn read(text: &str) -> Option<Self> {
                match text {
                    $($word => Some(Self::$variant),)+
                    _ => None,
                }
            }

            fn text(&self) -> String {
                match self {
                    $(Self::$variant => $word,)+
                }
                .to_owned()
            }
        }
    };
}

words!(Appearance { System => "system", Light => "light", Dark => "dark" });
words!(Density { Compact => "compact", Comfortable => "comfortable" });

type Read = fn(&Settings) -> String;
type Write = fn(&mut Settings, &str) -> bool;

/// How a row reads and writes a field of the settings.
macro_rules! field {
    ($name:ident) => {
        (
            |settings: &Settings| Value::text(&settings.$name),
            |settings: &mut Settings, text: &str| {
                let value = Value::read(text);
                let known = value.is_some();
                if let Some(value) = value {
                    settings.$name = value;
                }
                known
            },
        )
    };
}

/// For a row that shows something and has no value.
const NO_VALUE: (Read, Write) = (|_| String::new(), |_, _| false);

/// A setting, or another row of the settings window.
#[derive(Debug)]
pub struct Row {
    /// The name in the settings file.
    pub key: &'static str,
    pub group: Group,
    pub label: &'static str,
    /// What the setting changes.
    pub about: &'static str,
    pub kind: Kind,
    read: Read,
    write: Write,
}

const fn row(
    key: &'static str,
    group: Group,
    (label, about): (&'static str, &'static str),
    kind: Kind,
    (read, write): (Read, Write),
) -> Row {
    Row {
        key,
        group,
        label,
        about,
        kind,
        read,
        write,
    }
}

const fn number(least: u16, most: u16, step: u16, unit: &'static str) -> Kind {
    Kind::Number(Range {
        least,
        most,
        step,
        unit,
    })
}

pub const ROWS: &[Row] = &[
    row(
        "theme",
        Group::Look,
        ("Theme", "The colors of the window."),
        Kind::Choice(&[("system", "System"), ("light", "Light"), ("dark", "Dark")]),
        field!(appearance),
    ),
    row(
        "scale",
        Group::Look,
        ("UI scale", "The size of everything in the window."),
        number(70, 200, 10, "%"),
        field!(scale),
    ),
    row(
        "density",
        Group::Look,
        ("Density", "The space over and under the data of a track."),
        Kind::Choice(&[("compact", "Compact"), ("comfortable", "Comfortable")]),
        field!(density),
    ),
    row(
        "motion",
        Group::Look,
        (
            "Motion",
            "The view glides when you move and zoom with the keys.",
        ),
        Kind::Switch,
        field!(motion),
    ),
    row(
        TIPS,
        Group::Look,
        (
            "Tips",
            "The line under the tracks with the main mouse actions.",
        ),
        Kind::Switch,
        field!(tips),
    ),
    row(
        "cache",
        Group::Files,
        (
            "Cache",
            "The size of the indexes and copies that genie keeps.",
        ),
        Kind::Cache,
        NO_VALUE,
    ),
    row(
        GNOMAD,
        Group::Web,
        (
            "gnomAD",
            "An open card asks gnomAD about its variant or its gene.",
        ),
        Kind::Switch,
        field!(gnomad),
    ),
    row(
        GTEX,
        Group::Web,
        ("GTEx", "An open card asks GTEx where its gene is active."),
        Kind::Switch,
        field!(gtex),
    ),
    row(
        "port",
        Group::Web,
        (
            "Commands",
            "Programs on this computer control genie through port 60151.",
        ),
        Kind::Switch,
        field!(port),
    ),
    row(
        "updates",
        Group::Web,
        (
            "Updates",
            "genie asks GitHub for a newer release at the start, once a day.",
        ),
        Kind::Switch,
        field!(updates),
    ),
    row(
        "version",
        Group::Web,
        ("Version", "The version that you use now."),
        Kind::Version,
        NO_VALUE,
    ),
];

impl Row {
    pub fn value(&self, settings: &Settings) -> String {
        (self.read)(settings)
    }

    /// Gives the setting a value. Returns false, and changes nothing, for text that is no value
    /// of this setting.
    pub fn set(&self, settings: &mut Settings, text: &str) -> bool {
        self.takes(text) && (self.write)(settings, text)
    }

    fn takes(&self, text: &str) -> bool {
        match self.kind {
            Kind::Switch => bool::read(text).is_some(),
            Kind::Choice(choices) => choices.iter().any(|(word, _)| *word == text),
            Kind::Number(range) => u16::read(text).is_some_and(|number| range.has(number)),
            Kind::Cache | Kind::Version => false,
        }
    }

    /// True for a row that has a value in the settings file.
    pub fn has_value(&self) -> bool {
        !matches!(self.kind, Kind::Cache | Kind::Version)
    }

    /// True when the value is different from the value of a new genie.
    pub fn is_changed(&self, settings: &Settings) -> bool {
        self.value(settings) != self.value(&Settings::default())
    }

    fn text(&self) -> String {
        let mut words = vec![self.group.label(), self.label, self.about];
        if let Kind::Choice(choices) = self.kind {
            words.extend(choices.iter().map(|(_, label)| *label));
        }
        words.join(" ").to_lowercase()
    }
}

pub fn find(key: &str) -> Option<&'static Row> {
    ROWS.iter().find(|row| row.key == key)
}

/// The rows that have each word of a search in their text, their choices or their section.
pub fn found(query: &str) -> Vec<&'static Row> {
    let words: Vec<String> = query.split_whitespace().map(str::to_lowercase).collect();
    ROWS.iter()
        .filter(|row| {
            let text = row.text();
            words.iter().all(|word| text.contains(word.as_str()))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::{Group, Kind, ROWS, Range, Row, find, found};
    use crate::settings::Settings;

    const MANUAL: &str = include_str!("../../../../README.md");

    /// The value of a new genie as the manual gives it.
    fn first(row: &Row) -> String {
        let value = row.value(&Settings::default());
        match row.kind {
            Kind::Switch if value == "on" => "On".to_owned(),
            Kind::Switch => "Off".to_owned(),
            Kind::Choice(choices) => choices
                .iter()
                .find(|(word, _)| *word == value)
                .map(|(_, label)| (*label).to_owned())
                .unwrap_or_default(),
            Kind::Number(range) => format!("{value} {}", range.unit).trim().to_owned(),
            Kind::Cache | Kind::Version => "–".to_owned(),
        }
    }

    /// The part of the manual about a section.
    fn table(group: Group) -> String {
        let heading = "| Setting | What it does | First value |\n| --- | --- | --- |";
        let mut lines = vec![format!("### {}\n\n{heading}", group.label())];
        for row in group.rows() {
            let (label, about) = (row.label, row.about.trim_end_matches('.'));
            lines.push(format!("| {label} | {about} | {} |", first(row)));
        }
        lines.join("\n")
    }

    #[test]
    fn the_manual_has_each_setting_with_its_words() {
        let manual = MANUAL.replace("\r\n", "\n");
        let tables = Group::ALL.map(table);
        let wanted = tables.join("\n\n");
        for table in &tables {
            assert!(manual.contains(table), "The manual needs:\n\n{wanted}\n");
        }
    }

    fn keys(query: &str) -> Vec<&'static str> {
        found(query).into_iter().map(|row| row.key).collect()
    }

    #[test]
    fn each_setting_has_its_own_key_its_words_and_a_good_default() {
        let defaults = Settings::default();
        for (place, row) in ROWS.iter().enumerate() {
            let before = &ROWS[..place];
            assert!(before.iter().all(|other| other.key != row.key), "{row:?}");
            let twin = |other: &&Row| other.group == row.group && other.label == row.label;
            assert!(before.iter().find(twin).is_none(), "{row:?}");
            assert!(row.about.ends_with('.'), "{row:?}");
            if row.has_value() {
                let value = row.value(&defaults);
                assert!(row.set(&mut defaults.clone(), &value), "{row:?} {value}");
                assert!(!row.is_changed(&defaults), "{row:?}");
            }
            assert!(!row.set(&mut defaults.clone(), "no such value"), "{row:?}");
        }
    }

    #[test]
    fn each_section_has_settings_and_the_rows_stand_in_its_order() {
        let groups: Vec<Group> = ROWS.iter().map(|row| row.group).collect();
        let places: Vec<usize> = groups
            .iter()
            .map(|group| Group::ALL.iter().position(|known| known == group).unwrap())
            .collect();
        assert!(places.is_sorted(), "{groups:?}");
        assert!(Group::ALL.iter().all(|group| group.rows().count() > 0));
    }

    #[test]
    fn a_search_needs_each_of_its_words() {
        assert_eq!(keys("scale"), ["scale"]);
        assert_eq!(keys("DARK"), ["theme"]);
        assert_eq!(keys("web gene"), ["gnomad", "gtex"]);
        assert_eq!(keys("scale zebra"), Vec::<&str>::new());
        assert_eq!(keys(" ").len(), ROWS.len());
        assert_eq!(find("tips").map(|row| row.label), Some("Tips"));
        assert!(find("tip").is_none());
    }

    #[test]
    fn numbers_step_to_the_next_multiple_and_stop_at_the_ends() {
        let range = Range {
            least: 70,
            most: 200,
            step: 10,
            unit: "%",
        };
        assert_eq!(range.next(100, true), Some(110));
        assert_eq!(range.next(100, false), Some(90));
        assert_eq!(range.next(125, true), Some(130));
        assert_eq!(range.next(125, false), Some(120));
        assert_eq!(range.next(200, true), None);
        assert_eq!(range.next(70, false), None);
        let counts = Range {
            least: 1,
            most: 1_000,
            step: 5,
            unit: "bp",
        };
        assert_eq!(counts.next(1, true), Some(5));
        assert_eq!(counts.next(5, false), Some(1));
        assert_eq!(counts.next(1, false), None);
    }
}
