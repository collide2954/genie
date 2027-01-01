//! The items of the track menu and of the menu of a field in a card. The app and the web viewer
//! show the same items with the same words, in menus of the same size.

use genie_core::samples::{Arranging, Choice};
use genie_formats::fields::{self, Rule, Test};

use crate::features::Mode;
use crate::scene::Hue;
use crate::signal::{Scale, Style};

/// The width of a track menu.
pub const WIDTH: f32 = 168.0;
/// The width of a track menu with a filter. It has room for the words of the rules.
pub const FILTER_WIDTH: f32 = 260.0;
/// The width of the menu of a field.
pub const FIELD_WIDTH: f32 = 240.0;
/// The height of a heading, with the space under it.
pub const HEADING_HEIGHT: f32 = 21.0;
/// The height of an item, with the space under it.
pub const LINK_HEIGHT: f32 = 22.6;
/// The height of a separator, with the space under it.
pub const SEPARATOR_HEIGHT: f32 = 8.0;
/// The height of the row of the two fields of a range, with the space under it.
pub const RANGE_HEIGHT: f32 = 25.6;
/// The height of the row of swatches.
pub const SWATCHES_HEIGHT: f32 = 24.0;
/// The space between a menu and the edges of the window.
pub const EDGE: f32 = 4.0;
/// The space between the edge of a menu and its items.
pub const PADDING: f32 = 4.0;
/// The space between two items.
pub const GAP: f32 = 1.0;
/// The size of the words of an item.
pub const TEXT_SIZE: f32 = 12.0;
/// The size of the words of a heading.
pub const HEADING_SIZE: f32 = 11.0;
/// The space above and under the words of an item, and the space at their sides.
pub const ITEM_PADDING: [f32; 2] = [3.0, 8.0];
/// The side of a swatch, and the space between two swatches.
pub const SWATCH: f32 = 18.0;
pub const SWATCH_GAP: f32 = 6.0;
/// The ring of the chosen swatch, and the ring of a swatch under the pointer.
pub const SWATCH_RING: f32 = 2.0;
pub const SWATCH_HOVER_RING: f32 = 1.0;
/// The corners of an item under the pointer, and of a chosen item and a swatch.
pub const ITEM_RADIUS: f32 = 6.0;
pub const CHOSEN_RADIUS: f32 = 4.0;
/// The room of the scrollbar of a menu that is taller than the window.
pub const SCROLLBAR: f32 = 8.0;
/// The space above and under the line of a separator, and at its ends.
pub const SEPARATOR_PADDING: [f32; 2] = [3.0, 4.0];
/// The space between the words of a rule and its remove button, and the side of the button.
pub const RULE_GAP: f32 = 4.0;
pub const REMOVE: f32 = 16.0;
/// The space between the number field and the buttons of the bounds, and the space around them.
pub const BOUNDS_GAP: f32 = 2.0;
pub const BOUNDS_PADDING: [f32; 2] = [0.0, 4.0];
/// The space between the fields of a range and the word between them, and the space around the
/// text of the fields.
pub const RANGE_GAP: f32 = 6.0;
pub const RANGE_FIELD_PADDING: [f32; 2] = [2.0, 4.0];
/// The space around the text of a text field, and its corners.
pub const FIELD_PADDING: [f32; 2] = [3.0, 6.0];
pub const FIELD_RADIUS: f32 = 6.0;

/// The modes of a track, with their words.
pub const MODES: [(&str, Mode); 3] = [
    ("Expanded", Mode::Expanded),
    ("Squished", Mode::Squished),
    ("Collapsed", Mode::Collapsed),
];
/// The styles of a signal track, with their words.
pub const STYLES: [(&str, Style); 2] = [("Bars", Style::Bars), ("Line", Style::Line)];
/// The words of the items of the range of a signal track.
pub const SHARED_SCALE: &str = "Shared scale";
pub const AUTO_RANGE: &str = "Auto range";
/// The hints of the fields of a range, and the word between them.
pub const MIN: &str = "Min";
pub const MAX: &str = "Max";
pub const TO: &str = "to";
/// The words about typed numbers that do not make a range.
pub const BAD_RANGE: &str = "Type two numbers, with the maximum larger than the minimum.";
/// The words of the items of a read track. They put its reads in groups by haplotype, and they show
/// the consensus of its reads.
pub const PHASE: &str = "Group by phase";
pub const CONSENSUS: &str = "Consensus";
/// The words of the item that shows the colors of the file of a track.
pub const FILE_COLORS: &str = "Use file colors";
/// The heading of the rules of a filter.
pub const FILTER: &str = "Filter";
/// The words of the item that names features by their names again.
pub const LABEL_WITH_NAME: &str = "Label with name";
/// The words of the item that names features by the values of a field.
pub const LABEL_WITH_FIELD: &str = "Label with this field";
/// The hint of the number field of the menu of a field, and the words of its buttons.
pub const NUMBER: &str = "Number";
pub const AT_LEAST: &str = "At least";
pub const AT_MOST: &str = "At most";

/// An item of a menu.
#[derive(Debug, Clone, PartialEq)]
pub enum Item {
    /// Words that do something, in the style of a chosen item when `chosen`.
    Choice {
        words: String,
        act: Act,
        chosen: bool,
    },
    /// The swatches of the colors of a track, with the color of the track.
    Swatches(Hue),
    /// Muted words over the items under them.
    Heading(String),
    /// A rule of the filter of a track, with a button that removes it.
    Rule {
        words: String,
        index: usize,
    },
    /// A number field with buttons that keep the values of a field that are at least or at most
    /// the number. The field starts with the value of the card.
    Bounds {
        label: String,
        value: String,
    },
    /// Two fields for the lowest and the highest value that a signal track shows. They start with
    /// the range in view, and Enter fixes the typed range.
    Range {
        min: String,
        max: String,
    },
    Separator,
}

/// What an item of a menu does to a track.
#[derive(Debug, Clone, PartialEq)]
pub enum Act {
    Mode(Mode),
    /// Shows the colors of the file of the track, or stops.
    Colors,
    Hue(Hue),
    /// Adds a rule to the filter of the track.
    Add(Rule),
    /// Removes the rule at this place in the filter of the track.
    Remove(usize),
    /// Names the features by the values of a field, or by their names.
    Label(Option<String>),
    /// Groups, sorts or colors the samples of the track by a field. The same act again stops it.
    Arrange(Arranging),
    /// Shows a signal as bars or as a line.
    Style(Style),
    /// Gives a signal track the range of all tracks with a shared scale, or stops.
    Link,
    /// Fixes the range of a signal track. Without a range, the track takes the range in view.
    Range(Option<Scale>),
    /// Puts the reads of a track in groups by haplotype, or stops.
    Phase,
    /// Shows the consensus of the reads of a track, or stops.
    Consensus,
}

/// The modes of a track with its mode chosen, and a separator.
pub fn modes(mode: Mode) -> Vec<Item> {
    let mut items: Vec<Item> = MODES
        .iter()
        .map(|&(words, choice)| Item::Choice {
            words: words.to_owned(),
            act: Act::Mode(choice),
            chosen: choice == mode,
        })
        .collect();
    items.push(Item::Separator);
    items
}

/// The styles of a signal track, the shared scale and the range, and a separator. The fields of the
/// range start with two texts, and `fixed` is true for a range that the user set.
pub fn signal(
    style: Style,
    linked: bool,
    ((min, max), fixed): ((String, String), bool),
) -> Vec<Item> {
    let choice = |words: &str, act, chosen| Item::Choice {
        words: words.to_owned(),
        act,
        chosen,
    };
    let styles = STYLES.map(|(words, each)| choice(words, Act::Style(each), each == style));
    let mut items = styles.to_vec();
    items.extend([
        Item::Separator,
        choice(SHARED_SCALE, Act::Link, linked),
        Item::Range { min, max },
        choice(AUTO_RANGE, Act::Range(None), !fixed),
        Item::Separator,
    ]);
    items
}

/// The groups and the consensus of a read track, and a separator. `phase` shows if the reads are in
/// groups by haplotype. Reads without haplotypes have no item for groups.
pub fn reads(phase: Option<bool>, consensus: bool) -> Vec<Item> {
    let choice = |words: &str, act, chosen| Item::Choice {
        words: words.to_owned(),
        act,
        chosen,
    };
    let phase = phase.map(|chosen| choice(PHASE, Act::Phase, chosen));
    let mut items: Vec<Item> = phase.into_iter().collect();
    items.extend([
        choice(CONSENSUS, Act::Consensus, consensus),
        Item::Separator,
    ]);
    items
}

/// The fields that group, sort and color the samples of a track now, to turn them off, and a
/// separator. A track without them has no items.
pub fn arranged(choice: &Choice) -> Vec<Item> {
    let mut items: Vec<Item> = choice
        .active()
        .into_iter()
        .map(|arranging| Item::Choice {
            words: arranging_words(&arranging),
            act: Act::Arrange(arranging),
            chosen: true,
        })
        .collect();
    if !items.is_empty() {
        items.push(Item::Separator);
    }
    items
}

/// The colors of a track, and a separator. A track whose file has colors can show them, and
/// `file` shows if it does.
pub fn colors(file: Option<bool>, hue: Hue) -> Vec<Item> {
    let mut items = Vec::new();
    if let Some(chosen) = file {
        items.push(Item::Choice {
            words: FILE_COLORS.to_owned(),
            act: Act::Colors,
            chosen,
        });
    }
    items.extend([Item::Swatches(hue), Item::Separator]);
    items
}

/// The rules of the filter of a track, each with a button that removes it, and a separator. When
/// a field names the features, an item names them by their names again. A track without a filter
/// has no items.
pub fn filter(rules: &[Rule], label: Option<&str>) -> Vec<Item> {
    if rules.is_empty() && label.is_none() {
        return Vec::new();
    }
    let mut items = vec![Item::Heading(FILTER.to_owned())];
    items.extend(rules.iter().enumerate().map(|(index, rule)| Item::Rule {
        words: describe(rule),
        index,
    }));
    if label.is_some() {
        items.push(Item::Choice {
            words: LABEL_WITH_NAME.to_owned(),
            act: Act::Label(None),
            chosen: false,
        });
    }
    items.push(Item::Separator);
    items
}

/// The menu of an item of the value of a field in a card. It keeps or hides the item, and a
/// number has a field with bounds. A field of features can name them, and `named_by` is the field
/// that names them now.
pub fn field(label: &str, item: &str, features: bool, named_by: Option<&str>) -> Vec<Item> {
    let add = |test| {
        Act::Add(Rule {
            label: label.to_owned(),
            test,
        })
    };
    let mut items = vec![
        Item::Heading(label.to_owned()),
        Item::Choice {
            words: format!("Keep only {item}"),
            act: add(Test::Keep(item.to_owned())),
            chosen: false,
        },
        Item::Choice {
            words: format!("Hide {item}"),
            act: add(Test::Hide(item.to_owned())),
            chosen: false,
        },
    ];
    if fields::number(item).is_some() {
        items.push(Item::Bounds {
            label: label.to_owned(),
            value: item.to_owned(),
        });
    }
    if features {
        items.extend([
            Item::Separator,
            Item::Choice {
                words: LABEL_WITH_FIELD.to_owned(),
                act: Act::Label(Some(label.to_owned())),
                chosen: named_by == Some(label),
            },
        ]);
    }
    items
}

/// The menu of a field of the sample table in a card. It groups, sorts or colors the samples of
/// the track by the field. The same item again stops it.
pub fn sample_field(field: &str, choice: &Choice) -> Vec<Item> {
    let is = |slot: &Option<String>| slot.as_deref() == Some(field);
    let rows = [
        (
            "Group by this field",
            Arranging::Group(field.to_owned()),
            is(&choice.group),
        ),
        (
            "Sort by this field",
            Arranging::Sort(field.to_owned()),
            is(&choice.sort),
        ),
        (
            "Color by this field",
            Arranging::Color(field.to_owned()),
            is(&choice.color),
        ),
    ];
    let mut items = vec![Item::Heading(field.to_owned())];
    items.extend(
        rows.into_iter()
            .map(|(words, arranging, chosen)| Item::Choice {
                words: words.to_owned(),
                act: Act::Arrange(arranging),
                chosen,
            }),
    );
    items
}

/// The height of a menu with these items.
pub fn height(items: &[Item]) -> f32 {
    let rows: f32 = items
        .iter()
        .map(|item| match item {
            Item::Heading(_) => HEADING_HEIGHT,
            Item::Choice { .. } | Item::Rule { .. } | Item::Bounds { .. } => LINK_HEIGHT,
            Item::Swatches(_) => SWATCHES_HEIGHT + GAP,
            Item::Range { .. } => RANGE_HEIGHT,
            Item::Separator => SEPARATOR_HEIGHT,
        })
        .sum();
    rows + 2.0 * PADDING
}

/// The words of a rule of a filter, such as "IMPACT = HIGH".
pub fn describe(rule: &Rule) -> String {
    let label = &rule.label;
    match &rule.test {
        Test::Keep(value) => format!("{label} = {value}"),
        Test::Hide(value) => format!("{label} ≠ {value}"),
        Test::AtLeast(bound) => format!("{label} ≥ {bound}"),
        Test::AtMost(bound) => format!("{label} ≤ {bound}"),
    }
}

/// The words of a field that groups, sorts or colors samples, for menus and the palette.
pub fn arranging_words(arranging: &Arranging) -> String {
    match arranging {
        Arranging::Group(field) => format!("Group samples by {field}"),
        Arranging::Sort(field) => format!("Sort samples by {field}"),
        Arranging::Color(field) => format!("Color samples by {field}"),
    }
}

#[cfg(test)]
mod tests {
    use genie_core::samples::{Arranging, Choice};
    use genie_formats::fields::{Rule, Test};

    use super::{
        Act, Item, arranged, colors, describe, field, filter, height, modes, sample_field, signal,
    };
    use crate::features::Mode;
    use crate::scene::Hue;
    use crate::signal::Style;

    /// The words of the items, with a star on chosen items, a dash for a separator and marks for
    /// the other kinds of items.
    fn words(items: &[Item]) -> Vec<String> {
        items
            .iter()
            .map(|item| match item {
                Item::Choice {
                    words,
                    chosen: true,
                    ..
                } => format!("{words} *"),
                Item::Choice { words, .. } => words.clone(),
                Item::Swatches(hue) => format!("swatches {hue:?}"),
                Item::Heading(words) => format!("# {words}"),
                Item::Rule { words, index } => format!("{words} x{index}"),
                Item::Bounds { label, value } => format!("{label} {value} bounds"),
                Item::Range { min, max } => format!("{min} to {max} range"),
                Item::Separator => "-".to_owned(),
            })
            .collect()
    }

    fn rule(label: &str, test: Test) -> Rule {
        Rule {
            label: label.to_owned(),
            test,
        }
    }

    #[test]
    fn track_menus_have_the_modes_colors_samples_and_filter_of_a_track() {
        assert_eq!(
            words(&modes(Mode::Squished)),
            ["Expanded", "Squished *", "Collapsed", "-"]
        );
        assert_eq!(
            words(&colors(Some(false), Hue::Orange)),
            ["Use file colors", "swatches Orange", "-"]
        );
        assert_eq!(words(&colors(None, Hue::Blue)), ["swatches Blue", "-"]);
        let mut choice = Choice::default();
        assert_eq!(arranged(&choice), Vec::<Item>::new());
        choice.toggle(Arranging::Group("pop".to_owned()));
        choice.toggle(Arranging::Color("sex".to_owned()));
        assert_eq!(
            words(&arranged(&choice)),
            ["Group samples by pop *", "Color samples by sex *", "-"]
        );
        assert_eq!(filter(&[], None), Vec::<Item>::new());
        let rules = [
            rule("IMPACT", Test::Keep("HIGH".to_owned())),
            rule("AF", Test::AtLeast(0.5)),
        ];
        assert_eq!(
            words(&filter(&rules, Some("Column 13"))),
            [
                "# Filter",
                "IMPACT = HIGH x0",
                "AF ≥ 0.5 x1",
                "Label with name",
                "-"
            ]
        );
        assert_eq!(
            words(&filter(&[], Some("Column 13"))),
            ["# Filter", "Label with name", "-"]
        );
    }

    /// A signal track shows bars or a line. The range is its own, a typed one, or that of all
    /// tracks with a shared scale.
    #[test]
    fn signal_menus_have_the_styles_and_the_range_of_a_track() {
        let texts = |min: &str, max: &str| (min.to_owned(), max.to_owned());
        assert_eq!(
            words(&signal(Style::Line, false, (texts("0", "12.5"), false))),
            [
                "Bars",
                "Line *",
                "-",
                "Shared scale",
                "0 to 12.5 range",
                "Auto range *",
                "-"
            ]
        );
        let fixed = signal(Style::Bars, true, (texts("-1", "4"), true));
        assert_eq!(
            words(&fixed),
            [
                "Bars *",
                "Line",
                "-",
                "Shared scale *",
                "-1 to 4 range",
                "Auto range",
                "-"
            ]
        );
        // Four rows, the row of the range, two separators, and the padding of the menu.
        let expected = 4.0 * 22.6 + 25.6 + 2.0 * 8.0 + 8.0;
        assert!((height(&fixed) - expected).abs() < 1e-3);
    }

    #[test]
    fn rules_read_as_the_tests_of_their_fields() {
        let hide = rule("IMPACT", Test::Hide("LOW".to_owned()));
        assert_eq!(describe(&hide), "IMPACT ≠ LOW");
        assert_eq!(describe(&rule("AF", Test::AtMost(0.01))), "AF ≤ 0.01");
    }

    #[test]
    fn field_menus_keep_hide_and_bound_the_values_of_a_field() {
        assert_eq!(
            words(&field("IMPACT", "HIGH", false, None)),
            ["# IMPACT", "Keep only HIGH", "Hide HIGH"]
        );
        assert_eq!(
            words(&field("Score", "500", true, Some("Score"))),
            [
                "# Score",
                "Keep only 500",
                "Hide 500",
                "Score 500 bounds",
                "-",
                "Label with this field *"
            ]
        );
        let items = field("IMPACT", "HIGH", false, None);
        let Item::Choice { act, .. } = &items[1] else {
            panic!("{items:?}");
        };
        let keep = rule("IMPACT", Test::Keep("HIGH".to_owned()));
        assert_eq!(*act, Act::Add(keep));
        let mut choice = Choice::default();
        choice.toggle(Arranging::Sort("age".to_owned()));
        assert_eq!(
            words(&sample_field("age", &choice)),
            [
                "# age",
                "Group by this field",
                "Sort by this field *",
                "Color by this field"
            ]
        );
    }

    #[test]
    fn menus_are_as_high_as_their_items() {
        let items = field("Score", "500", true, None);
        // A heading, three rows, a separator, one more row, and the padding of the menu.
        let expected = 21.0 + 3.0 * 22.6 + 8.0 + 22.6 + 8.0;
        assert!(
            (height(&items) - expected).abs() < 1e-3,
            "{}",
            height(&items)
        );
    }
}
