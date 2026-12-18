//! The look and the controls of the app, for the script of the web viewer. The script gets them
//! from the module, so the viewer moves, zooms and shows its cards as the app does. The values
//! have one copy, in genie-render.

use genie_render::palette::{DARK, LIGHT, RAISED, Rgba, Tokens};
use genie_render::{card, controls};

/// The numbers of the controls, the places of the cards and the style of the script, as JSON.
/// The style has the CSS properties that both looks share, and the colors of each look.
pub fn json() -> String {
    format!(
        concat!(
            r#"{{"zoom": {}, "step": {}, "page": {}, "line": {}, "zoomRate": {}, "#,
            r#""card": {{"width": {}, "wide": {}, "x": {}, "y": {}, "edge": {}}}, "#,
            r#""style": {{"common": "{}", "light": "{}", "dark": "{}"}}}}"#
        ),
        controls::ZOOM,
        controls::STEP,
        controls::PAGE,
        controls::LINE,
        controls::ZOOM_RATE,
        card::WIDTH,
        card::WIDE,
        card::OFFSET_X,
        card::OFFSET_Y,
        card::EDGE,
        common(),
        colors(&LIGHT),
        colors(&DARK),
    )
}

/// The CSS properties that both looks share, as the sizes of the cards and their shadow.
fn common() -> String {
    let sizes = [
        ("label", card::LABEL_WIDTH),
        ("field-gap", card::FIELD_GAP),
        ("text-size", card::TEXT_SIZE),
        ("title-size", card::TITLE_SIZE),
        ("radius", RAISED.radius),
        ("shadow-y", RAISED.shadow_y),
        ("blur", RAISED.blur),
    ];
    let mut text: Vec<String> = sizes
        .iter()
        .map(|(name, pixels)| format!("--{name}: {pixels}px;"))
        .collect();
    text.push(format!("--shadow: {};", css(RAISED.shadow)));
    text.join(" ")
}

/// The CSS properties of the colors of a look.
fn colors(tokens: &Tokens) -> String {
    let named = [
        ("canvas", tokens.canvas),
        ("surface", tokens.surface),
        ("bar", tokens.bar),
        ("line", tokens.line),
        ("text", tokens.text),
        ("muted", tokens.muted),
        ("accent", tokens.accent),
        ("accent-soft", tokens.accent_soft),
        ("on-accent", tokens.on_accent),
        ("field", tokens.field),
    ];
    let text: Vec<String> = named
        .iter()
        .map(|(name, color)| format!("--{name}: {};", css(*color)))
        .collect();
    text.join(" ")
}

/// A color in CSS.
fn css(color: Rgba) -> String {
    let [red, green, blue] = color.to_rgb8();
    if color.a < 1.0 {
        format!("rgba({red}, {green}, {blue}, {})", color.a)
    } else {
        format!("#{red:02x}{green:02x}{blue:02x}")
    }
}

#[cfg(test)]
mod tests {
    use super::json;
    use genie_formats::json::{self, Json};
    use genie_render::{card, controls};

    /// A number of the look, as the f32 of genie-render. The JSON has the shortest text of the f32,
    /// so the f32 comes back the same.
    #[allow(clippy::cast_possible_truncation)]
    fn number(look: &Json, path: &[&str]) -> f32 {
        let mut value = look;
        for key in path {
            value = value
                .get(key)
                .unwrap_or_else(|| panic!("the look has no {path:?}"));
        }
        match value {
            Json::Number(number) => *number as f32,
            _ => panic!("{path:?} is not a number"),
        }
    }

    fn style(look: &Json, name: &str) -> String {
        look.get("style")
            .and_then(|style| style.get(name))
            .and_then(Json::text)
            .unwrap()
    }

    #[test]
    fn the_look_has_the_controls_cards_and_colors_of_the_app() {
        let look = json::parse(&json()).unwrap();
        assert_eq!(number(&look, &["zoom"]), controls::ZOOM);
        assert_eq!(number(&look, &["step"]), controls::STEP);
        assert_eq!(number(&look, &["page"]), controls::PAGE);
        assert_eq!(number(&look, &["line"]), controls::LINE);
        assert_eq!(number(&look, &["zoomRate"]), controls::ZOOM_RATE);
        assert_eq!(number(&look, &["card", "width"]), card::WIDTH);
        assert_eq!(number(&look, &["card", "wide"]), card::WIDE);
        assert_eq!(number(&look, &["card", "x"]), card::OFFSET_X);
        assert_eq!(number(&look, &["card", "y"]), card::OFFSET_Y);
        assert_eq!(number(&look, &["card", "edge"]), card::EDGE);
        let common = style(&look, "common");
        assert!(common.contains("--label: 110px;"), "{common}");
        assert!(common.contains("--text-size: 11px;"), "{common}");
        assert!(
            common.contains("--shadow: rgba(0, 0, 0, 0.18);"),
            "{common}"
        );
        let light = style(&look, "light");
        assert!(light.contains("--surface: #ffffff;"), "{light}");
        assert!(light.contains("--muted: #6e6e6e;"), "{light}");
        let dark = style(&look, "dark");
        assert!(dark.contains("--surface: #1f1f1f;"), "{dark}");
        assert!(
            dark.contains("--accent-soft: rgba(255, 255, 255, 0.1);"),
            "{dark}"
        );
    }

    /// The script takes its colors and the numbers of its controls from the module. A copy in the
    /// script could stay behind when the app changes.
    #[test]
    fn the_script_has_no_copies_of_the_look_of_the_app() {
        let script = include_str!("../js/genie.js");
        let color = script
            .as_bytes()
            .windows(7)
            .position(|window| window[0] == b'#' && window[1..].iter().all(u8::is_ascii_hexdigit));
        assert_eq!(color, None, "js/genie.js has a color of its own");
        for name in [
            "ZOOM",
            "STEP",
            "PAGE",
            "LINE",
            "ZOOM_RATE",
            "CARD",
            "WIDE_CARD",
            "CARD_X",
            "CARD_Y",
            "EDGE",
        ] {
            assert!(
                !script.contains(&format!("const {name} =")),
                "js/genie.js has its own {name}"
            );
        }
    }
}
