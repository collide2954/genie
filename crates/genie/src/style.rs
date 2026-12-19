use genie_render::menu;
use genie_render::palette::RAISED;
use genie_render::scene::Hue;
use iced::widget::scrollable::{self, Rail, Scroller};
use iced::widget::{button, container, text, text_input};
use iced::{Border, Color, Shadow, Theme, Vector};

use crate::theme::{DARK, LIGHT, data, ice, tokens};

pub fn muted(theme: &Theme) -> text::Style {
    text::Style {
        color: Some(tokens(theme).muted),
    }
}

pub fn locus(theme: &Theme, status: text_input::Status) -> text_input::Style {
    let tokens = tokens(theme);
    let border = match status {
        text_input::Status::Focused { .. } => tokens.muted,
        _ => tokens.line,
    };
    text_input::Style {
        background: tokens.field.into(),
        border: Border::default()
            .rounded(menu::FIELD_RADIUS)
            .width(1)
            .color(border),
        icon: tokens.muted,
        placeholder: tokens.muted,
        value: tokens.text,
        selection: tokens.accent_soft,
    }
}

pub fn primary(theme: &Theme, status: button::Status) -> button::Style {
    let tokens = tokens(theme);
    let (background, text_color) = match status {
        button::Status::Disabled => (tokens.line, tokens.muted),
        _ if is_active(status) => (tokens.accent.scale_alpha(0.88), tokens.on_accent),
        _ => (tokens.accent, tokens.on_accent),
    };
    button::Style {
        background: Some(background.into()),
        text_color,
        border: Border::default().rounded(6),
        ..button::Style::default()
    }
}

pub fn ghost(theme: &Theme, status: button::Status) -> button::Style {
    let tokens = tokens(theme);
    button::Style {
        background: is_active(status).then(|| tokens.line.into()),
        text_color: if status == button::Status::Disabled {
            tokens.muted
        } else {
            tokens.text
        },
        border: Border::default().rounded(menu::ITEM_RADIUS),
        ..button::Style::default()
    }
}

/// A button with the keys of a command. Its border has the accent while it waits for new keys.
pub fn key(theme: &Theme, status: button::Status, waits: bool) -> button::Style {
    let tokens = tokens(theme);
    let border = if waits {
        tokens.accent
    } else if is_active(status) {
        tokens.muted
    } else {
        tokens.line
    };
    button::Style {
        background: Some(tokens.field.into()),
        text_color: if waits { tokens.muted } else { tokens.text },
        border: Border::default()
            .rounded(menu::FIELD_RADIUS)
            .width(1)
            .color(border),
        ..button::Style::default()
    }
}

/// A small round mark in the color of a track.
pub fn dot(theme: &Theme, hue: Hue) -> container::Style {
    container::Style {
        background: Some(data(theme).hues[hue as usize].into()),
        border: Border::default().rounded(4),
        ..container::Style::default()
    }
}

/// A bar of a small chart in a card.
pub fn bar(theme: &Theme) -> container::Style {
    container::background(data(theme).hues[Hue::Blue as usize])
}

/// A square of one color.
pub fn square(fill: Color) -> container::Style {
    container::Style {
        background: Some(fill.into()),
        border: Border::default().rounded(menu::CHOSEN_RADIUS),
        ..container::Style::default()
    }
}

/// A button with the color of a hue.
pub fn swatch(theme: &Theme, status: button::Status, hue: Hue, chosen: bool) -> button::Style {
    filled(theme, status, data(theme).hues[hue as usize], chosen)
}

/// A button with the gray that the accent has at first.
pub fn gray_swatch(theme: &Theme, status: button::Status, chosen: bool) -> button::Style {
    let first = if theme.extended_palette().is_dark {
        DARK.accent
    } else {
        LIGHT.accent
    };
    filled(theme, status, first, chosen)
}

/// A button that is a square of a color, with a ring when it is chosen.
pub fn filled(theme: &Theme, status: button::Status, fill: Color, chosen: bool) -> button::Style {
    let tokens = tokens(theme);
    let ring = if chosen {
        Border::default()
            .width(menu::SWATCH_RING)
            .color(tokens.text)
    } else if is_active(status) {
        Border::default()
            .width(menu::SWATCH_HOVER_RING)
            .color(tokens.muted)
    } else {
        Border::default()
    };
    button::Style {
        background: Some(fill.into()),
        border: ring.rounded(menu::CHOSEN_RADIUS),
        ..button::Style::default()
    }
}

pub fn chosen(theme: &Theme, _status: button::Status) -> button::Style {
    let tokens = tokens(theme);
    button::Style {
        background: Some(tokens.line.into()),
        text_color: tokens.text,
        border: Border::default().rounded(menu::CHOSEN_RADIUS),
        ..button::Style::default()
    }
}

pub fn menu(theme: &Theme) -> container::Style {
    let tokens = tokens(theme);
    container::Style {
        background: Some(tokens.surface.into()),
        text_color: Some(tokens.text),
        border: Border::default()
            .rounded(RAISED.radius)
            .width(1)
            .color(tokens.line),
        shadow: Shadow {
            color: ice(RAISED.shadow),
            offset: Vector::new(0.0, RAISED.shadow_y),
            blur_radius: RAISED.blur,
        },
        ..container::Style::default()
    }
}

pub fn scrollbar(theme: &Theme, status: scrollable::Status) -> scrollable::Style {
    let tokens = tokens(theme);
    let active = matches!(
        status,
        scrollable::Status::Hovered {
            is_vertical_scrollbar_hovered: true,
            ..
        } | scrollable::Status::Dragged {
            is_vertical_scrollbar_dragged: true,
            ..
        }
    );
    let rail = Rail {
        background: None,
        border: Border::default(),
        scroller: Scroller {
            background: if active { tokens.muted } else { tokens.line }.into(),
            border: Border::default().rounded(3),
        },
    };
    scrollable::Style {
        vertical_rail: rail,
        horizontal_rail: rail,
        ..scrollable::default(theme, status)
    }
}

pub fn chip_button(theme: &Theme, status: button::Status) -> button::Style {
    let tokens = tokens(theme);
    let background = if is_active(status) {
        tokens.line
    } else {
        tokens.canvas.scale_alpha(crate::scene::CHIP)
    };
    button::Style {
        background: Some(background.into()),
        text_color: tokens.text,
        border: Border::default().rounded(3),
        ..button::Style::default()
    }
}

pub fn window_control(theme: &Theme, status: button::Status) -> button::Style {
    let tokens = tokens(theme);
    button::Style {
        background: is_active(status).then(|| tokens.line.into()),
        text_color: tokens.text,
        ..button::Style::default()
    }
}

fn is_active(status: button::Status) -> bool {
    matches!(status, button::Status::Hovered | button::Status::Pressed)
}

#[cfg(test)]
mod tests {
    use iced::widget::button::Status;

    use super::primary;
    use crate::theme::{dark, light, tokens};

    #[test]
    fn disabled_primary_buttons_look_off() {
        for theme in [light(), dark()] {
            let on = primary(&theme, Status::Active);
            let off = primary(&theme, Status::Disabled);
            assert_ne!(off.background, on.background);
            assert_eq!(off.text_color, tokens(&theme).muted);
        }
    }
}
