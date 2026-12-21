//! The look and the controls of the app, for the script of the web viewer. The script gets them
//! from the module, so the viewer moves, zooms and shows its cards as the app does. The values
//! have one copy, in genie-render.

use genie_render::palette::{DARK, DARK_DATA, DataColors, LIGHT, LIGHT_DATA, RAISED, Rgba, Tokens};
use genie_render::{card, controls, figure, menu};

/// The numbers of the controls, the places of the cards and the menus, and the style of the
/// script, as JSON. The style has the CSS properties that both looks share, and the colors of
/// each look.
pub fn json() -> String {
    format!(
        concat!(
            r#"{{"zoom": {}, "step": {}, "page": {}, "line": {}, "zoomRate": {}, "#,
            r#""card": {{"width": {}, "wide": {}, "x": {}, "y": {}, "edge": {}}}, "#,
            r#""menu": {{"edge": {}, "scrollbar": {}}}, "#,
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
        menu::EDGE,
        menu::SCROLLBAR,
        common(),
        colors(&LIGHT, &LIGHT_DATA),
        colors(&DARK, &DARK_DATA),
    )
}

/// The CSS properties that both looks share, as the sizes of the cards, the menus and the first
/// line, and the shadow of both.
fn common() -> String {
    let sizes = [
        ("label", card::LABEL_WIDTH),
        ("field-gap", card::FIELD_GAP),
        ("text-size", card::TEXT_SIZE),
        ("title-size", card::TITLE_SIZE),
        ("item-gap", card::ITEM_GAP),
        ("item-row-gap", card::ITEM_ROW_GAP),
        ("radius", RAISED.radius),
        ("shadow-y", RAISED.shadow_y),
        ("blur", RAISED.blur),
        ("menu-padding", menu::PADDING),
        ("menu-gap", menu::GAP),
        ("menu-text", menu::TEXT_SIZE),
        ("menu-heading", menu::HEADING_SIZE),
        ("heading-height", menu::HEADING_HEIGHT - menu::GAP),
        ("item-y", menu::ITEM_PADDING[0]),
        ("item-x", menu::ITEM_PADDING[1]),
        ("item-radius", menu::ITEM_RADIUS),
        ("chosen-radius", menu::CHOSEN_RADIUS),
        ("swatch", menu::SWATCH),
        ("swatch-gap", menu::SWATCH_GAP),
        ("swatch-ring", menu::SWATCH_RING),
        ("swatch-hover", menu::SWATCH_HOVER_RING),
        ("separator-y", menu::SEPARATOR_PADDING[0]),
        ("separator-x", menu::SEPARATOR_PADDING[1]),
        ("rule-gap", menu::RULE_GAP),
        ("remove", menu::REMOVE),
        ("bounds-gap", menu::BOUNDS_GAP),
        ("bounds-y", menu::BOUNDS_PADDING[0]),
        ("bounds-x", menu::BOUNDS_PADDING[1]),
        ("range-gap", menu::RANGE_GAP),
        ("range-y", menu::RANGE_FIELD_PADDING[0]),
        ("range-x", menu::RANGE_FIELD_PADDING[1]),
        ("field-y", menu::FIELD_PADDING[0]),
        ("field-x", menu::FIELD_PADDING[1]),
        ("field-radius", menu::FIELD_RADIUS),
        ("caption-height", figure::CAPTION_HEIGHT),
        ("caption-size", figure::CAPTION_SIZE),
        ("caption-inset", figure::CAPTION_INSET),
    ];
    let mut text: Vec<String> = sizes
        .iter()
        .map(|(name, pixels)| format!("--{name}: {pixels}px;"))
        .collect();
    text.push(format!("--shadow: {};", css(RAISED.shadow)));
    text.join(" ")
}

/// The CSS properties of the colors of a look, with the colors of tracks for the swatches of
/// menus.
fn colors(tokens: &Tokens, data: &DataColors) -> String {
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
    let mut text: Vec<String> = named
        .iter()
        .map(|(name, color)| format!("--{name}: {};", css(*color)))
        .collect();
    text.extend(
        data.hues
            .iter()
            .enumerate()
            .map(|(place, hue)| format!("--hue-{place}: {};", css(*hue))),
    );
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
    use genie_render::palette::{DARK_DATA, LIGHT_DATA};
    use genie_render::{card, controls, menu};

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

    /// The menus of the script have the sizes of the menus of the app, and their swatches have
    /// the colors of tracks in each look.
    #[test]
    fn the_look_has_the_sizes_of_menus_and_the_colors_of_tracks() {
        let look = json::parse(&json()).unwrap();
        assert_eq!(number(&look, &["menu", "edge"]), menu::EDGE);
        assert_eq!(number(&look, &["menu", "scrollbar"]), menu::SCROLLBAR);
        let common = style(&look, "common");
        for size in [
            "--menu-padding: 4px;",
            "--menu-gap: 1px;",
            "--menu-text: 12px;",
            "--menu-heading: 11px;",
            "--heading-height: 20px;",
            "--item-y: 3px;",
            "--item-x: 8px;",
            "--item-radius: 6px;",
            "--chosen-radius: 4px;",
            "--swatch: 18px;",
            "--swatch-gap: 6px;",
            "--swatch-ring: 2px;",
            "--swatch-hover: 1px;",
            "--separator-y: 3px;",
            "--separator-x: 4px;",
            "--rule-gap: 4px;",
            "--remove: 16px;",
            "--bounds-gap: 2px;",
            "--bounds-y: 0px;",
            "--bounds-x: 4px;",
            "--range-gap: 6px;",
            "--range-y: 2px;",
            "--range-x: 4px;",
            "--field-y: 3px;",
            "--field-x: 6px;",
            "--field-radius: 6px;",
            "--item-gap: 4px;",
            "--item-row-gap: 2px;",
        ] {
            assert!(common.contains(size), "{size} {common}");
        }
        for (name, data) in [("light", LIGHT_DATA), ("dark", DARK_DATA)] {
            let colors = style(&look, name);
            for (place, hue) in data.hues.iter().enumerate() {
                let property = format!("--hue-{place}: {};", super::css(*hue));
                assert!(colors.contains(&property), "{property} {colors}");
            }
        }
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
            "MENU",
            "SWATCH",
            "SCROLLBAR",
        ] {
            assert!(
                !script.contains(&format!("const {name} =")),
                "js/genie.js has its own {name}"
            );
        }
    }
}
