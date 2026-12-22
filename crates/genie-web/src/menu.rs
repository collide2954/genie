//! The menus of the viewer, as JSON for the script. The items and their words come from
//! genie-render, as in the app. The script shows them in the look of the app and gives back the
//! act of the item that somebody clicks.

use std::fmt::Write as _;

use genie_core::samples::Arranging;
use genie_formats::fields::{self, Rule, Test};
use genie_formats::json::{self, Json};
use genie_render::features;
use genie_render::menu::{self, Act, Item};
use genie_render::scene::Hue;
use genie_render::signal::{self, Scale};

use crate::card::quoted;

/// A menu of the viewer.
#[derive(Debug, Clone, PartialEq)]
pub struct Menu {
    pub width: f32,
    pub items: Vec<Item>,
    /// True when the items cut their words at the edge of the menu, as in the menus of fields.
    /// Else long words go on to the next line.
    pub clip: bool,
}

impl Menu {
    /// The menu as JSON for the script. Each item has a kind, and an item that does something
    /// has its act.
    pub fn json(&self) -> String {
        let mut out = format!(
            "{{\"width\":{},\"clip\":{},\"items\":[",
            self.width, self.clip
        );
        for (index, item) in self.items.iter().enumerate() {
            if index > 0 {
                out.push(',');
            }
            item_json(&mut out, item);
        }
        out.push_str("]}");
        out
    }
}

fn item_json(out: &mut String, item: &Item) {
    match item {
        Item::Choice { words, act, chosen } => {
            out.push_str("{\"kind\":\"choice\",\"words\":");
            quoted(out, words);
            let _ = write!(out, ",\"chosen\":{chosen},\"act\":");
            act_json(out, act);
            out.push('}');
        }
        Item::Swatches(hue) => {
            let chosen = Hue::ALL.iter().position(|each| each == hue).unwrap_or(0);
            let names = Hue::ALL
                .map(|each| format!("\"{}\"", each.name()))
                .join(",");
            let _ = write!(
                out,
                "{{\"kind\":\"swatches\",\"names\":[{names}],\"chosen\":{chosen}}}"
            );
        }
        Item::Heading(words) => {
            out.push_str("{\"kind\":\"heading\",\"words\":");
            quoted(out, words);
            out.push('}');
        }
        Item::Rule { words, index } => {
            out.push_str("{\"kind\":\"rule\",\"words\":");
            quoted(out, words);
            let _ = write!(out, ",\"act\":{{\"remove\":{index}}}}}");
        }
        Item::Bounds { label, value } => {
            out.push_str("{\"kind\":\"bounds\",\"label\":");
            quoted(out, label);
            for (key, words) in [
                ("value", value.as_str()),
                ("hint", menu::NUMBER),
                ("least", menu::AT_LEAST),
                ("most", menu::AT_MOST),
            ] {
                let _ = write!(out, ",\"{key}\":");
                quoted(out, words);
            }
            out.push('}');
        }
        Item::Range { min, max } => {
            out.push_str("{\"kind\":\"range\",\"min\":");
            quoted(out, min);
            for (key, words) in [
                ("max", max.as_str()),
                ("lowest", menu::MIN),
                ("highest", menu::MAX),
                ("to", menu::TO),
            ] {
                let _ = write!(out, ",\"{key}\":");
                quoted(out, words);
            }
            out.push('}');
        }
        Item::Separator => out.push_str("{\"kind\":\"separator\"}"),
    }
}

/// An act as JSON. The script gives it back as it is.
fn act_json(out: &mut String, act: &Act) {
    match act {
        Act::Mode(mode) => {
            let name = features::MODES
                .iter()
                .find(|(_, each)| each == mode)
                .map_or("", |(name, _)| name);
            out.push_str("{\"mode\":");
            quoted(out, name);
            out.push('}');
        }
        Act::Colors => out.push_str("{\"colors\":true}"),
        Act::Hue(hue) => {
            let place = Hue::ALL.iter().position(|each| each == hue).unwrap_or(0);
            let _ = write!(out, "{{\"hue\":{place}}}");
        }
        Act::Add(rule) => {
            out.push_str("{\"add\":{\"label\":");
            quoted(out, &rule.label);
            match &rule.test {
                Test::Keep(value) => {
                    out.push_str(",\"keep\":");
                    quoted(out, value);
                }
                Test::Hide(value) => {
                    out.push_str(",\"hide\":");
                    quoted(out, value);
                }
                Test::AtLeast(bound) => {
                    let _ = write!(out, ",\"least\":{bound}");
                }
                Test::AtMost(bound) => {
                    let _ = write!(out, ",\"most\":{bound}");
                }
            }
            out.push_str("}}");
        }
        Act::Remove(index) => {
            let _ = write!(out, "{{\"remove\":{index}}}");
        }
        Act::Label(label) => {
            out.push_str("{\"label\":");
            match label {
                Some(label) => quoted(out, label),
                None => out.push_str("null"),
            }
            out.push('}');
        }
        Act::Arrange(arranging) => {
            let (key, field) = match arranging {
                Arranging::Group(field) => ("group", field),
                Arranging::Sort(field) => ("sort", field),
                Arranging::Color(field) => ("color", field),
            };
            let _ = write!(out, "{{\"{key}\":");
            quoted(out, field);
            out.push('}');
        }
        Act::Style(style) => {
            let name = signal::STYLES
                .iter()
                .find(|(_, each)| each == style)
                .map_or("", |(name, _)| name);
            out.push_str("{\"style\":");
            quoted(out, name);
            out.push('}');
        }
        Act::Link => out.push_str("{\"link\":true}"),
        Act::Phase => out.push_str("{\"phase\":true}"),
        Act::Consensus => out.push_str("{\"consensus\":true}"),
        Act::Range(None) => out.push_str("{\"range\":null}"),
        Act::Range(Some(range)) => {
            let _ = write!(out, "{{\"range\":[{},{}]}}", range.min, range.max);
        }
    }
}

/// The act that the script gives back, from its JSON. A bound and the numbers of a range can be the
/// text that somebody typed in a field.
pub fn act(text: &str) -> Result<Act, String> {
    let value = json::parse(text).map_err(|error| format!("The act is not JSON. {error}"))?;
    let unknown = || format!("genie does not know the act {text}.");
    let place = |key: &str| match value.get(key) {
        Some(Json::Number(number)) => whole(*number).ok_or_else(unknown),
        _ => Err(unknown()),
    };
    if let Some(Json::Text(name)) = value.get("mode") {
        return features::MODES
            .iter()
            .find(|(known, _)| *known == name.as_str())
            .map(|&(_, mode)| Act::Mode(mode))
            .ok_or_else(unknown);
    }
    if let Some(Json::Text(name)) = value.get("style") {
        return signal::STYLES
            .iter()
            .find(|(known, _)| *known == name.as_str())
            .map(|&(_, style)| Act::Style(style))
            .ok_or_else(unknown);
    }
    for (key, act) in [
        ("colors", Act::Colors),
        ("link", Act::Link),
        ("phase", Act::Phase),
        ("consensus", Act::Consensus),
    ] {
        if value.get(key).is_some() {
            return Ok(act);
        }
    }
    if let Some(range) = value.get("range") {
        return match range {
            Json::Null => Ok(Act::Range(None)),
            _ => range_of(range)
                .map(|range| Act::Range(Some(range)))
                .ok_or_else(|| menu::BAD_RANGE.to_owned()),
        };
    }
    if value.get("hue").is_some() {
        let hue = Hue::ALL.get(place("hue")?).copied().ok_or_else(unknown)?;
        return Ok(Act::Hue(hue));
    }
    if value.get("remove").is_some() {
        return Ok(Act::Remove(place("remove")?));
    }
    if let Some(label) = value.get("label") {
        return match label {
            Json::Null => Ok(Act::Label(None)),
            Json::Text(label) => Ok(Act::Label(Some(label.clone()))),
            _ => Err(unknown()),
        };
    }
    if let Some(add) = value.get("add") {
        let Some(Json::Text(label)) = add.get("label") else {
            return Err(unknown());
        };
        return Ok(Act::Add(Rule {
            label: label.clone(),
            test: test(add).ok_or_else(unknown)?,
        }));
    }
    for (key, make) in [
        ("group", Arranging::Group as fn(String) -> Arranging),
        ("sort", Arranging::Sort),
        ("color", Arranging::Color),
    ] {
        if let Some(Json::Text(field)) = value.get(key) {
            return Ok(Act::Arrange(make(field.clone())));
        }
    }
    Err(unknown())
}

/// The test of a rule that the script adds. A bound is a number, or text that is a number.
fn test(add: &Json) -> Option<Test> {
    let bound = |key: &str| match add.get(key)? {
        Json::Number(number) => Some(*number).filter(|number| number.is_finite()),
        Json::Text(text) => fields::number(text),
        _ => None,
    };
    match (add.get("keep"), add.get("hide")) {
        (Some(Json::Text(value)), _) => Some(Test::Keep(value.clone())),
        (_, Some(Json::Text(value))) => Some(Test::Hide(value.clone())),
        _ => bound("least")
            .map(Test::AtLeast)
            .or_else(|| bound("most").map(Test::AtMost)),
    }
}

/// The range of a list of two numbers. Each is a number, or the text of a field.
fn range_of(range: &Json) -> Option<Scale> {
    let number = |value: &Json| match value {
        Json::Number(number) => Some(*number as f32),
        Json::Text(text) => signal::typed(text),
        _ => None,
    };
    let [min, max] = range.list()? else {
        return None;
    };
    Scale::between(number(min)?, number(max)?)
}

/// A whole number from 0 as a place, or nothing for another number.
fn whole(number: f64) -> Option<usize> {
    (number >= 0.0 && number.fract() == 0.0 && number < 1e9).then_some(number as usize)
}

/// The label and the item of the field of a card that somebody clicked, and true for a field of
/// the sample table.
pub fn field(text: &str) -> Result<(String, String, bool), String> {
    let value = json::parse(text).map_err(|error| format!("The field is not JSON. {error}"))?;
    match (value.get("label"), value.get("item")) {
        (Some(Json::Text(label)), Some(Json::Text(item))) => {
            let sample = matches!(value.get("sample"), Some(Json::Bool(true)));
            Ok((label.clone(), item.clone(), sample))
        }
        _ => Err("The field of a card needs a label and an item.".to_owned()),
    }
}

#[cfg(test)]
mod tests {
    use genie_core::samples::Arranging;
    use genie_formats::fields::{Rule, Test};
    use genie_render::features::Mode;
    use genie_render::menu::{self as shared, Act};
    use genie_render::scene::Hue;
    use genie_render::signal::{Scale, Style};

    use super::{Menu, act, act_json, field};

    fn rule(label: &str, test: Test) -> Rule {
        Rule {
            label: label.to_owned(),
            test,
        }
    }

    #[test]
    fn menus_are_json_with_the_acts_of_their_items() {
        let items = [
            shared::modes(Mode::Squished),
            shared::colors(Some(true), Hue::Green),
        ];
        let menu = Menu {
            width: shared::WIDTH,
            items: items.concat(),
            clip: false,
        };
        assert_eq!(
            menu.json(),
            concat!(
                r#"{"width":168,"clip":false,"items":["#,
                r#"{"kind":"choice","words":"Expanded","chosen":false,"act":{"mode":"expanded"}},"#,
                r#"{"kind":"choice","words":"Squished","chosen":true,"act":{"mode":"squished"}},"#,
                r#"{"kind":"choice","words":"Collapsed","chosen":false,"act":{"mode":"collapsed"}},"#,
                r#"{"kind":"separator"},"#,
                r#"{"kind":"choice","words":"Use file colors","chosen":true,"act":{"colors":true}},"#,
                r#"{"kind":"swatches","names":["blue","green","orange","vermillion","purple"],"chosen":1},"#,
                r#"{"kind":"separator"}]}"#
            )
        );
        let rules = [rule("AF", Test::AtLeast(0.5))];
        let filter = Menu {
            width: shared::FILTER_WIDTH,
            items: shared::filter(&rules, Some("Column 13")),
            clip: false,
        }
        .json();
        let removes = r#"{"kind":"rule","words":"AF ≥ 0.5","act":{"remove":0}}"#;
        assert!(filter.contains(removes), "{filter}");
        let named = r#""words":"Label with name","chosen":false,"act":{"label":null}}"#;
        assert!(filter.contains(named), "{filter}");
        let bounds = Menu {
            width: shared::FIELD_WIDTH,
            items: shared::field("AF", "0.5", false, None),
            clip: true,
        }
        .json();
        let row = concat!(
            r#"{"kind":"bounds","label":"AF","value":"0.5","hint":"Number","#,
            r#""least":"At least","most":"At most"}"#
        );
        assert!(bounds.contains(row), "{bounds}");
        assert!(
            bounds.starts_with(r#"{"width":240,"clip":true,"#),
            "{bounds}"
        );
        let texts = ("0".to_owned(), "12.5".to_owned());
        let signal = Menu {
            width: shared::WIDTH,
            items: shared::signal(Style::Line, false, (texts, true)),
            clip: false,
        };
        assert_eq!(
            signal.json(),
            concat!(
                r#"{"width":168,"clip":false,"items":["#,
                r#"{"kind":"choice","words":"Bars","chosen":false,"act":{"style":"bars"}},"#,
                r#"{"kind":"choice","words":"Line","chosen":true,"act":{"style":"line"}},"#,
                r#"{"kind":"separator"},"#,
                r#"{"kind":"choice","words":"Shared scale","chosen":false,"act":{"link":true}},"#,
                r#"{"kind":"range","min":"0","max":"12.5","lowest":"Min","highest":"Max","to":"to"},"#,
                r#"{"kind":"choice","words":"Auto range","chosen":false,"act":{"range":null}},"#,
                r#"{"kind":"separator"}]}"#
            )
        );
        let reads = Menu {
            width: shared::WIDTH,
            items: shared::reads(Some(true), false),
            clip: false,
        };
        assert_eq!(
            reads.json(),
            concat!(
                r#"{"width":168,"clip":false,"items":["#,
                r#"{"kind":"choice","words":"Group by phase","chosen":true,"act":{"phase":true}},"#,
                r#"{"kind":"choice","words":"Consensus","chosen":false,"act":{"consensus":true}},"#,
                r#"{"kind":"separator"}]}"#
            )
        );
    }

    /// The script gives back the acts of items as they were. A number field gives its bound as
    /// the text that somebody typed.
    #[test]
    fn acts_come_back_from_their_json() {
        let acts = [
            Act::Mode(Mode::Collapsed),
            Act::Colors,
            Act::Hue(Hue::Purple),
            Act::Add(rule("IMPACT", Test::Keep("HIGH".to_owned()))),
            Act::Add(rule("IMPACT", Test::Hide("LOW".to_owned()))),
            Act::Add(rule("AF", Test::AtLeast(0.25))),
            Act::Add(rule("AF", Test::AtMost(1e-3))),
            Act::Remove(2),
            Act::Label(None),
            Act::Label(Some("Column 13".to_owned())),
            Act::Arrange(Arranging::Group("pop".to_owned())),
            Act::Arrange(Arranging::Sort("age".to_owned())),
            Act::Arrange(Arranging::Color("pop".to_owned())),
            Act::Style(Style::Bars),
            Act::Style(Style::Line),
            Act::Link,
            Act::Range(None),
            Act::Range(Scale::between(-1.5, 1e-3)),
            Act::Phase,
            Act::Consensus,
        ];
        for each in acts {
            let mut text = String::new();
            act_json(&mut text, &each);
            assert_eq!(act(&text), Ok(each), "{text}");
        }
        let typed = r#"{"add": {"label": "AF", "least": " 12.5 "}}"#;
        let least = Act::Add(rule("AF", Test::AtLeast(12.5)));
        assert_eq!(act(typed), Ok(least));
        let typed = r#"{"range": [" -2", "1,250.5"]}"#;
        assert_eq!(act(typed), Ok(Act::Range(Scale::between(-2.0, 1250.5))));
        for wrong in [
            r#"{"range": ["4", "4"]}"#,
            r#"{"range": ["", "4"]}"#,
            r#"{"range": [0]}"#,
            r#"{"range": [0, 1, 2]}"#,
            r#"{"range": 4}"#,
        ] {
            assert_eq!(act(wrong), Err(shared::BAD_RANGE.to_owned()), "{wrong}");
        }
        for wrong in [
            r#"{"hue": 9}"#,
            r#"{"remove": -1}"#,
            r#"{"add": {"label": "AF", "least": "many"}}"#,
            r#"{"mode": "tall"}"#,
            r#"{"style": "dots"}"#,
            "{}",
        ] {
            let fault = format!("genie does not know the act {wrong}.");
            assert_eq!(act(wrong), Err(fault));
        }
        assert!(act("[").unwrap_err().starts_with("The act is not JSON."));
    }

    #[test]
    fn fields_of_cards_come_from_their_json() {
        let picked = r#"{"label": "pop", "item": "EUR", "sample": true}"#;
        let pop = ("pop".to_owned(), "EUR".to_owned(), true);
        assert_eq!(field(picked), Ok(pop));
        let af = ("AF".to_owned(), "0.5".to_owned(), false);
        assert_eq!(field(r#"{"label": "AF", "item": "0.5"}"#), Ok(af));
        let fault = "The field of a card needs a label and an item.".to_owned();
        assert_eq!(field(r#"{"item": "0.5"}"#), Err(fault));
    }
}
