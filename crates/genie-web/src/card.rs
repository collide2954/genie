//! The cards of the viewer. A card has the words of the card of the app for the same feature or
//! variant. The script of the viewer shows it in the look of the app.

use std::fmt::Write as _;

use genie_formats::fields::{self, Field};
use genie_render::card::{HOVER_FIELDS, more, short};

/// The words of a card.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Card {
    pub title: String,
    pub locus: String,
    /// The lines under the locus, in the muted color.
    pub lines: Vec<String>,
    /// The lines of the annotations of a variant, in the color of text.
    pub notes: Vec<String>,
    /// The line that counts the other annotations, in the muted color.
    pub others: Option<String>,
    pub fields: Vec<Field>,
    /// The number of the first fields that come from the sample table.
    pub samples: usize,
    /// The place of the track of the card in the viewer.
    pub track: usize,
}

impl Card {
    /// The card as JSON for the script of the viewer. A card that somebody keeps open shows all
    /// fields in full. Other cards show the first fields with short values, and a line that counts
    /// the others. A kept card also gives its track and the items of each value, as the app shows
    /// them. A click on an item opens the menu of its field.
    pub fn json(&self, kept: bool) -> String {
        let shown = if kept {
            self.fields.len()
        } else {
            self.fields.len().min(HOVER_FIELDS)
        };
        let mut out = String::from("{\"title\":");
        quoted(&mut out, &self.title);
        out.push_str(",\"locus\":");
        quoted(&mut out, &self.locus);
        out.push_str(",\"lines\":");
        list(&mut out, &self.lines);
        out.push_str(",\"notes\":");
        list(&mut out, &self.notes);
        out.push_str(",\"others\":");
        match &self.others {
            Some(others) => quoted(&mut out, others),
            None => out.push_str("null"),
        }
        out.push_str(",\"fields\":[");
        for (index, field) in self.fields.iter().take(shown).enumerate() {
            if index > 0 {
                out.push(',');
            }
            out.push('[');
            quoted(&mut out, &field.label);
            out.push(',');
            if kept {
                quoted(&mut out, &field.value);
                let _ = write!(out, ",{},", index < self.samples);
                items(&mut out, &field.value);
            } else {
                quoted(&mut out, &short(&field.value));
            }
            out.push(']');
        }
        out.push_str("],\"more\":");
        if shown < self.fields.len() {
            quoted(&mut out, &more(self.fields.len() - shown));
        } else {
            out.push_str("null");
        }
        if kept {
            let _ = write!(out, ",\"track\":{}", self.track);
        }
        out.push('}');
        out
    }
}

/// The items of a value, each with true when a click on it opens a menu. A missing item opens
/// none, as in the app.
fn items(out: &mut String, value: &str) {
    out.push('[');
    for (index, item) in fields::items(value).enumerate() {
        if index > 0 {
            out.push(',');
        }
        out.push('[');
        quoted(out, item);
        let _ = write!(out, ",{}]", item != fields::MISSING);
    }
    out.push(']');
}

fn list(out: &mut String, lines: &[String]) {
    out.push('[');
    for (index, line) in lines.iter().enumerate() {
        if index > 0 {
            out.push(',');
        }
        quoted(out, line);
    }
    out.push(']');
}

/// Writes a text as a string of JSON.
pub(crate) fn quoted(out: &mut String, text: &str) {
    out.push('"');
    for character in text.chars() {
        match character {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            control if u32::from(control) < 0x20 => {
                let _ = write!(out, "\\u{:04x}", u32::from(control));
            }
            other => out.push(other),
        }
    }
    out.push('"');
}

#[cfg(test)]
mod tests {
    use genie_formats::fields::Field;

    use super::Card;

    fn card(fields: usize) -> Card {
        Card {
            title: "rs7 \"x\"".to_owned(),
            locus: "chr17:1,005".to_owned(),
            lines: vec!["A > G".to_owned()],
            notes: vec!["BRCA1 · missense_variant".to_owned()],
            others: Some("+1 more annotation".to_owned()),
            fields: (1..=fields)
                .map(|number| Field {
                    label: format!("Field {number}"),
                    value: if number == 1 {
                        "x".repeat(200)
                    } else {
                        format!("{number}\t\\")
                    },
                })
                .collect(),
            samples: 0,
            track: 0,
        }
    }

    fn field(label: &str, value: &str) -> Field {
        Field {
            label: label.to_owned(),
            value: value.to_owned(),
        }
    }

    /// A kept card gives its track and the items of the value of each field. An item opens the
    /// menu of its field, but a missing item opens none. The fields of the sample table come
    /// first.
    #[test]
    fn kept_cards_give_the_items_of_their_fields() {
        let mut card = card(0);
        card.track = 2;
        card.samples = 1;
        card.fields = vec![field("pop", "EUR"), field("AF", "0.5, –")];
        let kept = card.json(true);
        assert!(kept.ends_with(r#","track":2}"#), "{kept}");
        assert!(
            kept.contains(r#"["pop","EUR",true,[["EUR",true]]]"#),
            "{kept}"
        );
        let items = r#"["AF","0.5, –",false,[["0.5",true],["–",false]]]"#;
        assert!(kept.contains(items), "{kept}");
        let hover = card.json(false);
        assert!(
            hover.contains(r#"["pop","EUR"],["AF","0.5, –"]"#),
            "{hover}"
        );
        assert!(!hover.contains("track"), "{hover}");
    }

    #[test]
    fn cards_are_json_with_the_words_of_the_app() {
        let json = card(0).json(false);
        assert_eq!(
            json,
            "{\"title\":\"rs7 \\\"x\\\"\",\"locus\":\"chr17:1,005\",\"lines\":[\"A > G\"],\
             \"notes\":[\"BRCA1 · missense_variant\"],\"others\":\"+1 more annotation\",\
             \"fields\":[],\"more\":null}"
        );
    }

    #[test]
    fn kept_cards_show_all_fields_in_full() {
        let hover = card(8).json(false);
        assert!(hover.contains("\"Field 6\""), "{hover}");
        assert!(!hover.contains("\"Field 7\""), "{hover}");
        assert!(
            hover.contains(&format!("\"{}…\"", "x".repeat(159))),
            "{hover}"
        );
        assert!(
            hover.ends_with("\"more\":\"+2 fields: click to see all\"}"),
            "{hover}"
        );
        assert!(hover.contains("[\"Field 2\",\"2\\t\\\\\"]"), "{hover}");
        let kept = card(8).json(true);
        assert!(kept.contains("\"Field 8\""), "{kept}");
        assert!(kept.contains(&format!("\"{}\"", "x".repeat(200))), "{kept}");
        assert!(kept.ends_with("\"more\":null,\"track\":0}"), "{kept}");
    }
}
