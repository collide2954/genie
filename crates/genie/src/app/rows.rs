//! The rows of a table under the tracks, under a row of column names that sort them.

use genie_core::grouped;
use iced::widget::scrollable::{Direction, Scrollbar};
use iced::widget::text::Wrapping;
use iced::widget::{Column, column, container, row, scrollable, text};
use iced::{Element, Length};

use super::Message;
use crate::button::button;
use crate::{font, skeleton, style};

const HEIGHT: f32 = 20.0;

/// A row of a table, with its cells and what a click on it does.
pub(super) struct Line {
    pub cells: Vec<String>,
    pub chosen: bool,
    pub go: Message,
}

/// The table for columns with their names and widths. The rows fill the width of the panel, and a
/// scroll bar moves them to the side when the columns are wider. `sort` has the column that sorts
/// the rows, and whether its largest value comes first.
pub(super) fn grid<'a>(
    columns: Vec<(String, f32)>,
    lines: impl Iterator<Item = Line>,
    panel: f32,
    sort: Option<(usize, bool)>,
    sorts: impl Fn(usize) -> Message,
) -> Element<'a, Message> {
    let widths: Vec<f32> = columns.iter().map(|(_, width)| *width).collect();
    let total = widths.iter().sum::<f32>().max(panel);
    let head = row(columns.into_iter().enumerate().map(|(at, (name, width))| {
        let arrow = match sort {
            Some((column, false)) if column == at => " ▲",
            Some((column, true)) if column == at => " ▼",
            _ => "",
        };
        let words = text(format!("{name}{arrow}"))
            .font(font::UI_STRONG)
            .size(11)
            .wrapping(Wrapping::None);
        button(words)
            .width(width)
            .height(HEIGHT)
            .padding([2, 6])
            .clip(true)
            .style(style::ghost)
            .on_press(sorts(at))
            .into()
    }));
    let lines = lines.map(|line| {
        let cells = row(line.cells.into_iter().zip(&widths).map(|(cell, width)| {
            container(text(cell).size(11).wrapping(Wrapping::None))
                .width(*width)
                .height(HEIGHT)
                .padding([2, 6])
                .clip(true)
                .into()
        }));
        button(cells)
            .width(Length::Fill)
            .padding(0)
            .style(if line.chosen {
                style::chosen
            } else {
                style::ghost
            })
            .on_press(line.go)
            .into()
    });
    let bar = || Scrollbar::new().width(6).scroller_width(6).margin(0);
    let body = scrollable(Column::with_children(lines).width(total))
        .direction(Direction::Vertical(bar()))
        .style(style::scrollbar)
        .width(total)
        .height(Length::Fill);
    scrollable(column![head, body].width(total).height(Length::Fill))
        .direction(Direction::Horizontal(bar()))
        .style(style::scrollbar)
        .width(Length::Fill)
        .height(Length::Fill)
        .into()
}

/// The next sort of a table after a click on the name of a column. The largest value comes first,
/// then the smallest one. The third click gives the order without a sort again.
pub(super) fn next_sort(sort: Option<(usize, bool)>, column: usize) -> Option<(usize, bool)> {
    match sort {
        Some((sorted, true)) if sorted == column => Some((column, false)),
        Some((sorted, false)) if sorted == column => None,
        _ => Some((column, true)),
    }
}

/// The part of the work on a table that is done, for example "12 of 340 genes". The text is empty
/// before the number of all rows is known.
pub(super) fn progress(done: usize, all: Option<usize>, rows: &str) -> String {
    let count = |count: usize| grouped(count as u64);
    all.map_or_else(String::new, |all| {
        format!("{} of {} {rows}", count(done), count(all))
    })
}

/// The place of the rows of a table without rows. It has words, or the bars of rows that are on
/// their way.
pub(super) fn empty<'a>(words: Option<String>) -> Element<'a, Message> {
    let Some(words) = words else {
        return skeleton::view(Length::Fill).into();
    };
    container(text(words).size(11).style(style::muted))
        .padding([4, 8])
        .height(Length::Fill)
        .into()
}

/// A p value, for example "0.031" or "5.6e-6".
pub(super) fn chance(p: f64) -> String {
    if p < 1e-300 {
        "< 1e-300".to_owned()
    } else if p < 0.001 {
        format!("{p:.1e}")
    } else {
        format!("{p:.3}")
    }
}

/// A share as a percentage, for example "12.3 %". A share that would round to 0 says so.
pub(super) fn percent(share: f64) -> String {
    let share = share * 100.0;
    if share > 0.0 && share < 0.1 {
        "< 0.1 %".to_owned()
    } else {
        format!("{share:.1} %")
    }
}

#[cfg(test)]
mod tests {
    use super::{chance, next_sort, percent};

    #[test]
    fn clicks_on_a_column_sort_down_then_up_then_not() {
        let first = next_sort(None, 2);
        assert_eq!(first, Some((2, true)));
        let second = next_sort(first, 2);
        assert_eq!(second, Some((2, false)));
        assert_eq!(next_sort(second, 2), None);
        assert_eq!(next_sort(second, 1), Some((1, true)));
    }

    #[test]
    fn small_p_values_show_their_power_of_ten() {
        assert_eq!(
            [1.0, 0.0314, 0.001].map(chance),
            ["1.000", "0.031", "0.001"]
        );
        assert_eq!(
            [0.000_999, 5.614e-6, 0.0].map(chance),
            ["1.0e-3", "5.6e-6", "< 1e-300"]
        );
    }

    #[test]
    fn small_shares_do_not_look_like_none() {
        assert_eq!(percent(0.0), "0.0 %");
        assert_eq!(percent(0.0004), "< 0.1 %");
        assert_eq!(percent(0.1234), "12.3 %");
    }
}
