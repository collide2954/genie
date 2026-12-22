use genie_core::{Counting, grouped};
use genie_formats::fields::{self, Rule, Test};
use genie_render::features::Mode;
use genie_render::menu::{
    self as shared, Act, EDGE, HEADING_HEIGHT, Item, LINK_HEIGHT, RANGE_HEIGHT, SEPARATOR_HEIGHT,
    SWATCHES_HEIGHT,
};
pub use genie_render::menu::{FILTER_WIDTH, MODES, STYLES, WIDTH};
use genie_render::scene::Hue;
use iced::widget::scrollable::{Direction, Scrollbar};
use iced::widget::{
    Column, column, container, opaque, pin, row, scrollable, space, text, text_input,
};
use iced::{Alignment, Element, Length, Point, Size};

use crate::app::{
    Agreeing, Balancing, Calling, Celling, Dmring, Exoning, Filtering, Isoforming, Judging,
    Lifting, Making, Message, Motifing, Picking, Plotting, Preferring, Proteining, Ranging,
    Renaming, Reviewing, Sampling, Splicing, Surrounding, Tabling,
};
use crate::app::{Folding, Reporting, Supporting};
use crate::button::button;
use crate::icon::{self, Icon};
use crate::settings::starts::TrackKind;
use crate::theme::tokens;
use crate::track::made::WINDOWS;
use crate::track::motifs::THRESHOLDS;
use crate::track::{
    Change, EPIALLELES, Format, Grouping, Made, Pick, Splice, Toggle, Track, tag_name,
};
use crate::{font, style};

const FEATURES_HEIGHT: f32 = 267.5;
const COLORED_HEIGHT: f32 = 290.5;
const READS_HEIGHT: f32 = 522.7;
const VARIANTS_HEIGHT: f32 = 234.5;
const SIGNAL_HEIGHT: f32 = 271.5;
/// The kind items of a track without modes, swatches or jumps to the next feature, each with its
/// separator. Every track menu has these items.
const PLAIN_HEIGHT: f32 =
    FEATURES_HEIGHT - 5.0 * LINK_HEIGHT - 3.0 * SEPARATOR_HEIGHT - SWATCHES_HEIGHT;
/// The jumps to the next and the previous feature, with their separator.
const JUMPS_HEIGHT: f32 = 2.0 * LINK_HEIGHT + SEPARATOR_HEIGHT;
/// The row of swatches with the space of the menu under it.
const SWATCH_ROW: f32 = SWATCHES_HEIGHT + 1.0;
/// The swatches and their separator.
const COLORS_HEIGHT: f32 = SWATCH_ROW + SEPARATOR_HEIGHT;
/// The three modes and their separator.
const MODES_HEIGHT: f32 = 3.0 * LINK_HEIGHT + SEPARATOR_HEIGHT;
pub const GROUPS: [(&str, Grouping); 2] = [
    (shared::PHASE, Grouping::Phase),
    ("Group by strand", Grouping::Strand),
];
pub const TOGGLES: [(&str, Toggle); 6] = [
    ("Show duplicates", Toggle::Duplicates),
    ("Show soft clips", Toggle::Clips),
    ("Down-sample", Toggle::Downsample),
    ("Show secondary reads", Toggle::Secondary),
    ("Show supplementary reads", Toggle::Supplementary),
    ("Show QC-failed reads", Toggle::Failed),
];
/// The words of the item that makes new tracks start with the look of a track.
pub const FOR_NEW: &str = "Use for new tracks";
/// The lowest MAPQ that a read track can ask for.
pub const MAPQ_FLOORS: [(&str, u8); 5] = [("0", 0), ("1", 1), ("10", 10), ("20", 20), ("30", 30)];

/// A row that sets the lowest MAPQ of the reads that show.
pub fn mapq_row<'a>(track: &Track) -> Element<'a, Message> {
    let (id, floor) = (track.id, track.options.mapq);
    let choices = MAPQ_FLOORS.map(|(label, value)| {
        button(text(label).size(12).wrapping(text::Wrapping::None))
            .padding([3, 4])
            .style(if value == floor {
                style::chosen
            } else {
                style::ghost
            })
            .on_press(Message::TrackChanged(id, Change::Mapq(value)))
            .into()
    });
    row![text("MAPQ ≥").size(12).wrapping(text::Wrapping::None)]
        .push(space::horizontal())
        .extend(choices)
        .spacing(1)
        .padding(iced::Padding {
            left: 8.0,
            ..iced::Padding::ZERO
        })
        .align_y(Alignment::Center)
        .into()
}

/// The fewest reads of the splice junctions that a Sashimi plot shows as arcs.
pub const JUNCTION_FLOORS: [(&str, u32); 5] =
    [("1", 1), ("2", 2), ("5", 5), ("10", 10), ("50", 50)];

/// A row that sets the fewest reads of the junctions that a Sashimi plot shows.
fn junction_row<'a>(track: &Track) -> Element<'a, Message> {
    let (id, floor) = (track.id, track.plot.junction_reads);
    let choices = JUNCTION_FLOORS.map(|(label, value)| {
        button(text(label).size(12).wrapping(text::Wrapping::None))
            .padding([3, 4])
            .style(if value == floor {
                style::chosen
            } else {
                style::ghost
            })
            .on_press(Message::TrackChanged(id, Change::JunctionReads(value)))
            .into()
    });
    row![text("Arcs ≥").size(12).wrapping(text::Wrapping::None)]
        .push(space::horizontal())
        .extend(choices)
        .spacing(1)
        .padding(iced::Padding {
            left: 8.0,
            ..iced::Padding::ZERO
        })
        .align_y(Alignment::Center)
        .into()
}

/// A row that sets the number of epialleles of a read track grouped by epiallele.
fn epiallele_row<'a>(id: u64, count: u8) -> Element<'a, Message> {
    let choices = EPIALLELES.map(|value| {
        button(
            text(value.to_string())
                .size(12)
                .wrapping(text::Wrapping::None),
        )
        .padding([3, 6])
        .style(if value == count {
            style::chosen
        } else {
            style::ghost
        })
        .on_press(Message::TrackChanged(id, Change::Epialleles(value)))
        .into()
    });
    row![text("Epialleles").size(12).wrapping(text::Wrapping::None)]
        .push(space::horizontal())
        .extend(choices)
        .spacing(1)
        .padding(iced::Padding {
            left: 8.0,
            ..iced::Padding::ZERO
        })
        .align_y(Alignment::Center)
        .into()
}

/// Items of a track menu under a heading, such as the other tracks to overlay or to compare with.
pub struct Section {
    pub heading: &'static str,
    pub items: Vec<(String, Message)>,
    /// The places in `items` of the chosen items.
    pub chosen: Vec<usize>,
    /// The places in `items` of the items that show indented. They are the choices of the item
    /// over them.
    pub indented: Vec<usize>,
}

impl Section {
    pub fn new(heading: &'static str, items: Vec<(String, Message)>) -> Self {
        Self {
            heading,
            items,
            chosen: Vec::new(),
            indented: Vec::new(),
        }
    }
}

pub fn height(track: &Track, sections: &[Section]) -> f32 {
    let extra: f32 = sections
        .iter()
        .filter(|section| !section.items.is_empty())
        .map(|section| HEADING_HEIGHT + section.items.len() as f32 * LINK_HEIGHT + SEPARATOR_HEIGHT)
        .sum();
    let filter = &track.filter;
    let rules = if filter.is_empty() {
        0.0
    } else {
        let rows = filter.rules.len() + usize::from(filter.label.is_some());
        HEADING_HEIGHT + rows as f32 * LINK_HEIGHT + SEPARATOR_HEIGHT
    };
    let arranged = track.choice.active().len();
    let samples = if arranged == 0 {
        0.0
    } else {
        arranged as f32 * LINK_HEIGHT + SEPARATOR_HEIGHT
    };
    let table = if track.source.has_variants() {
        3.0 * LINK_HEIGHT
    } else if track.source.is_paf() {
        LINK_HEIGHT
    } else {
        0.0
    } + if can_review(track) { LINK_HEIGHT } else { 0.0 }
        + if track.shows_difference() {
            LINK_HEIGHT
        } else {
            0.0
        }
        + if track.source.has_reads() {
            let splices = f32::from(u8::from(track.plot.splicing.is_some()));
            let consensus = f32::from(u8::from(track.plot.consensus));
            (4.0 + splices + consensus) * LINK_HEIGHT
        } else if track.source.has_fragments() || track.source.has_species() {
            LINK_HEIGHT
        } else {
            0.0
        }
        + if has_enzymes(track) { LINK_HEIGHT } else { 0.0 }
        + if crate::track::around::can_profile(track) {
            4.0 * LINK_HEIGHT
        } else {
            0.0
        }
        + if track.source.motifs().is_some() {
            2.0 * LINK_HEIGHT
        } else {
            0.0
        };
    let start = f32::from(u8::from(TrackKind::of(&track.source).is_some()));
    (2.0 + start) * LINK_HEIGHT
        + table
        + SEPARATOR_HEIGHT
        + kind_height(track)
        + lift_height(track)
        + extra
        + rules
        + samples
}

/// The fields that group, sort and color the samples of a track, to turn them off.
fn sample_items<'a>(track: &Track) -> Vec<Element<'a, Message>> {
    shown(track.id, shared::arranged(&track.choice), plain)
}

pub fn heading<'a>(words: impl text::IntoFragment<'a>) -> Element<'a, Message> {
    container(text(words).size(shared::HEADING_SIZE).style(style::muted))
        .padding(shared::ITEM_PADDING)
        .height(HEADING_HEIGHT - 1.0)
        .into()
}

pub fn filter_items<'a>(track: &Track) -> Vec<Element<'a, Message>> {
    let filter = &track.filter;
    let items = shared::filter(&filter.rules, filter.label.as_deref());
    shown(track.id, items, link)
}

fn rule_row<'a>(id: u64, index: usize, words: String) -> Element<'a, Message> {
    let words = container(
        text(words)
            .size(shared::TEXT_SIZE)
            .wrapping(text::Wrapping::None),
    )
    .width(Length::Fill)
    .clip(true);
    let remove = container(
        button(icon::view(Icon::Close, 10.0))
            .width(shared::REMOVE)
            .height(shared::REMOVE)
            .padding(0)
            .style(style::ghost)
            .on_press(Message::Filter(id, Filtering::Remove(index))),
    )
    .id(format!("rule-{index}"));
    row![words, remove]
        .spacing(shared::RULE_GAP)
        .padding(shared::ITEM_PADDING)
        .align_y(Alignment::Center)
        .into()
}

/// An item on one line, cut at the edge of the menu.
pub(crate) fn link<'a>(label: String, message: Message, chosen: bool) -> Element<'a, Message> {
    button(
        text(label)
            .size(shared::TEXT_SIZE)
            .wrapping(text::Wrapping::None),
    )
    .width(Length::Fill)
    .padding(shared::ITEM_PADDING)
    .clip(true)
    .style(if chosen { style::chosen } else { style::ghost })
    .on_press(message)
    .into()
}

fn modification_choices(track: &Track) -> Vec<String> {
    let names = track.modification_names();
    let wanted = track.source.is_bedmethyl() || track.plot.look.mods;
    if wanted && names.len() > 1 {
        names
    } else {
        Vec::new()
    }
}

pub fn modification_items<'a>(track: &Track) -> Vec<Element<'a, Message>> {
    let shown = track.shown_modification();
    modification_choices(track)
        .into_iter()
        .enumerate()
        .map(|(index, name)| {
            let chosen = shown.as_ref() == Some(&name);
            item(
                format!("Show {name}"),
                Message::TrackChanged(track.id, Change::Modification(index)),
                chosen,
                true,
            )
        })
        .collect()
}

/// The range of a depth ratio track, typed in a box. It holds the log2 ratios from minus the
/// number to the number. The default range goes back to ±2.
pub fn ratio_range<'a>(track: &Track, range: Option<&(String, String)>) -> Column<'a, Message> {
    let id = track.id;
    let max = range.map_or("", |(_, max)| max.as_str());
    let field = text_input("log2", max)
        .size(12)
        .padding([2, 4])
        .style(style::locus)
        .on_input(move |text| Message::Range(id, Ranging::Max(text)))
        .on_submit(Message::Range(id, Ranging::Fix));
    let typed = container(
        row![text("Range ±").size(12).style(style::muted), field]
            .spacing(6)
            .align_y(Alignment::Center),
    )
    .padding([3, 8]);
    column![
        typed,
        item(
            "Default range (±2)",
            Message::Range(id, Ranging::Auto),
            track.plot.range.is_none(),
            true
        ),
    ]
    .spacing(1)
}

/// The count that gets the full color of a Hi-C map, typed in a box, and the automatic range.
pub fn contact_range<'a>(track: &Track, range: Option<&(String, String)>) -> Column<'a, Message> {
    let id = track.id;
    let max = range.map_or("", |(_, max)| max.as_str());
    let field = text_input("Count", max)
        .size(12)
        .padding([2, 4])
        .style(style::locus)
        .on_input(move |text| Message::Range(id, Ranging::Max(text)))
        .on_submit(Message::Range(id, Ranging::Fix));
    let typed = container(
        row![text("Full color at").size(12).style(style::muted), field]
            .spacing(6)
            .align_y(Alignment::Center),
    )
    .padding([3, 8]);
    column![
        typed,
        item(
            "Auto range",
            Message::Range(id, Ranging::Auto),
            track.plot.range.is_none(),
            true
        ),
    ]
    .spacing(1)
}

/// The normalizations of a Hi-C map, observed/expected ratios, the count of the full color, and
/// the virtual 4C from the base under the pointer.
pub fn contact_items<'a>(
    track: &Track,
    base: u64,
    range: Option<&(String, String)>,
) -> Vec<Element<'a, Message>> {
    let (names, place) = track
        .source
        .normalizations(track.options.contacts.normalization);
    let mut items: Vec<Element<'a, Message>> = names
        .iter()
        .enumerate()
        .filter_map(|(index, name)| {
            let label = if name == genie_formats::hic::NONE {
                "No normalization".to_owned()
            } else {
                format!("{name} normalization")
            };
            let change = Change::Normalization(u8::try_from(index).ok()?);
            Some(item(
                label,
                Message::TrackChanged(track.id, change),
                index == place,
                true,
            ))
        })
        .collect();
    items.push(item(
        "Observed/expected",
        Message::TrackChanged(track.id, Change::Ratio),
        track.options.contacts.ratio,
        true,
    ));
    if !track.options.contacts.ratio {
        items.push(separator());
        items.push(contact_range(track, range).into());
    }
    let (label, viewpoint) = if track.plot.viewpoint.is_some() {
        ("Stop virtual 4C", None)
    } else {
        ("Virtual 4C from here", Some(base))
    };
    items.push(item(
        label,
        Message::TrackChanged(track.id, Change::Viewpoint(viewpoint)),
        false,
        true,
    ));
    items.push(separator());
    items
}

/// The columns of numbers of a table with a tabix index, and its rows.
pub fn column_items<'a>(track: &Track) -> Vec<Element<'a, Message>> {
    let Format::Columns(file) = &track.source.format else {
        return Vec::new();
    };
    let shown = file.shown(track.options.table);
    let change = |pick| Message::TrackChanged(track.id, Change::Column(pick));
    let mut items: Vec<Element<'a, Message>> = file
        .columns
        .numbers
        .iter()
        .filter_map(|&column| {
            let name = file.columns.names.get(column)?;
            let pick = Pick::Column(u16::try_from(column).ok()?);
            Some(item(
                format!("Show {name}"),
                change(pick),
                shown == Some(column),
                true,
            ))
        })
        .collect();
    items.push(item("Show rows", change(Pick::Rows), shown.is_none(), true));
    items.push(separator());
    items
}

/// The number of the column items of a table.
fn column_choices(track: &Track) -> usize {
    match &track.source.format {
        Format::Columns(file) => file.columns.numbers.len() + 1,
        _ => 0,
    }
}

pub fn methyl_items<'a>(track: &Track) -> Vec<Element<'a, Message>> {
    let mut items = modification_items(track);
    items.push(item(
        "Join CpG strands",
        Message::TrackChanged(track.id, Change::Toggle(Toggle::Join)),
        track.options.is_on(Toggle::Join),
        true,
    ));
    items.push(separator());
    items
}

/// True when the read menu offers the methylation difference of the groups of reads. The reads
/// must show their modifications and be in groups.
fn compares_groups(track: &Track) -> bool {
    track.plot.look.mods && track.options.group != Grouping::None
}

fn kind_height(track: &Track) -> f32 {
    let choices = modification_choices(track).len() as f32 * LINK_HEIGHT;
    if track.source.has_reads() {
        // The consensus, the Sashimi plot, its two rows when it shows, Isoforms, and the lanes of
        // cell types.
        let sashimi =
            if track.plot.sashimi { 5.0 } else { 3.0 } + f32::from(u8::from(track.cells.is_some()));
        // Group by epiallele, with the row of the number of epialleles when it is chosen.
        let epialleles = 1.0
            + f32::from(u8::from(matches!(
                track.options.group,
                Grouping::Epiallele(_) | Grouping::Repeat(_)
            )));
        let difference = f32::from(u8::from(compares_groups(track)))
            + f32::from(u8::from(track.options.group != Grouping::None))
            + epialleles;
        READS_HEIGHT + choices + (tag_items(track) as f32 + sashimi + difference) * LINK_HEIGHT
    } else if track.source.has_variants() {
        let lanes: f32 = [fraction_rows(track), ld_rows(track)]
            .iter()
            .filter(|rows| **rows > 0)
            .map(|rows| *rows as f32 * LINK_HEIGHT + SEPARATOR_HEIGHT)
            .sum();
        VARIANTS_HEIGHT + LINK_HEIGHT + SEPARATOR_HEIGHT + lanes
    } else if track.source.is_bedmethyl() {
        SIGNAL_HEIGHT + choices + LINK_HEIGHT + SEPARATOR_HEIGHT
    } else if matches!(track.source.made(), Some(Made::Gc(_))) {
        SIGNAL_HEIGHT + HEADING_HEIGHT + LINK_HEIGHT + SEPARATOR_HEIGHT
    } else if track.source.has_signal() {
        SIGNAL_HEIGHT
    } else if track.source.has_links() {
        // The file colors and the swatches.
        PLAIN_HEIGHT + LINK_HEIGHT + COLORS_HEIGHT
    } else if track.source.has_junctions() || track.source.has_fragments() {
        PLAIN_HEIGHT
    } else if track.source.has_contacts() {
        // The normalizations and observed/expected, with their separator, in a column of their
        // own that has one space less.
        // The normalizations, observed/expected and the virtual 4C, and for counts the full
        // color and the automatic range after a separator.
        let choices = track.source.normalizations(None).0.len() as f32 + 2.0;
        let range = if track.options.contacts.ratio {
            0.0
        } else {
            SEPARATOR_HEIGHT + RANGE_HEIGHT + LINK_HEIGHT + 1.0
        };
        PLAIN_HEIGHT + choices * LINK_HEIGHT + SEPARATOR_HEIGHT - 1.0 + range
    } else if track.source.has_columns() {
        // The columns and the rows, with their separator, in a column of their own that has one
        // space less.
        let choices = column_choices(track) as f32 * LINK_HEIGHT + SEPARATOR_HEIGHT - 1.0;
        PLAIN_HEIGHT + choices + MODES_HEIGHT + COLORS_HEIGHT
    } else if track.source.has_segments() {
        // The range and the default range, with their separator.
        let range = RANGE_HEIGHT + LINK_HEIGHT + SEPARATOR_HEIGHT;
        PLAIN_HEIGHT + MODES_HEIGHT + range + COLORS_HEIGHT
    } else if track.source.has_species() {
        // The modes, in a column of their own that has one space less.
        PLAIN_HEIGHT + MODES_HEIGHT - 1.0
    } else if track.source.has_ratio() {
        // The typed range and the default range, with their separator.
        PLAIN_HEIGHT + RANGE_HEIGHT + LINK_HEIGHT + SEPARATOR_HEIGHT
    } else if track.source.has_domains() {
        // A feature track without the jumps, which domain tracks do not have.
        let features = if track.source.has_colors() {
            COLORED_HEIGHT
        } else {
            FEATURES_HEIGHT
        };
        features - JUMPS_HEIGHT
    } else if track.source.has_colors() {
        COLORED_HEIGHT
    } else {
        FEATURES_HEIGHT
    }
}

pub struct Place {
    pub position: usize,
    pub count: usize,
    pub at: Point,
    pub window: Size,
    pub panel: usize,
    pub base: u64,
    pub counting: Counting,
    /// The keys that go to the next and the previous feature of a track, as words.
    pub jumps: [String; 2],
}

pub fn item<'a>(
    label: impl text::IntoFragment<'a>,
    message: Message,
    chosen: bool,
    enabled: bool,
) -> Element<'a, Message> {
    button(text(label).size(shared::TEXT_SIZE))
        .width(Length::Fill)
        .padding(shared::ITEM_PADDING)
        .style(if chosen { style::chosen } else { style::ghost })
        .on_press_maybe(enabled.then_some(message))
        .into()
}

pub fn keyed<'a>(
    label: impl text::IntoFragment<'a>,
    keys: String,
    message: Message,
    enabled: bool,
) -> Element<'a, Message> {
    let content = row![
        text(label).size(12),
        space::horizontal(),
        text(keys).size(11).style(style::muted)
    ]
    .spacing(12)
    .align_y(Alignment::Center);
    button(content)
        .width(Length::Fill)
        .padding([3, 8])
        .style(style::ghost)
        .on_press_maybe(enabled.then_some(message))
        .into()
}

pub fn card(
    content: Column<'_, Message>,
    at: Point,
    window: Size,
    height: f32,
) -> Element<'_, Message> {
    sized(content, at, window, (WIDTH, height))
}

/// The most height of a menu in a window. A higher menu scrolls.
pub fn room(window: Size) -> f32 {
    (window.height - 2.0 * EDGE).max(0.0)
}

pub fn sized(
    content: Column<'_, Message>,
    at: Point,
    window: Size,
    (width, height): (f32, f32),
) -> Element<'_, Message> {
    let room = room(window);
    let tall = height > room;
    // A menu that scrolls is wider by its scrollbar, so that its items keep their width.
    let (body, width): (Element<'_, Message>, f32) = if tall {
        let body = scrollable(content)
            .direction(Direction::Vertical(
                Scrollbar::new()
                    .width(6)
                    .scroller_width(6)
                    .margin(0)
                    .spacing(2),
            ))
            .style(style::scrollbar)
            .width(Length::Fill)
            .height(room - 2.0 * shared::PADDING);
        (body.into(), width + shared::SCROLLBAR)
    } else {
        (content.into(), width)
    };
    let card = container(body)
        .id("menu")
        .width(width)
        .padding(shared::PADDING)
        .style(style::menu);
    let x = at.x.min(window.width - width - EDGE).max(0.0);
    let y = if tall {
        EDGE
    } else if at.y + height > window.height {
        (at.y - height).max(0.0)
    } else {
        at.y
    };
    pin(opaque(card)).x(x).y(y).into()
}

pub fn range_fields<'a>(id: u64, range: Option<&(String, String)>) -> Element<'a, Message> {
    let (min, max) = range.map_or(("", ""), |(min, max)| (min.as_str(), max.as_str()));
    let field = |placeholder: &str, value: &str, edit: fn(String) -> Ranging| {
        text_input(placeholder, value)
            .size(shared::TEXT_SIZE)
            .padding(shared::RANGE_FIELD_PADDING)
            .style(style::locus)
            .on_input(move |text| Message::Range(id, edit(text)))
            .on_submit(Message::Range(id, Ranging::Fix))
    };
    container(
        row![
            field(shared::MIN, min, Ranging::Min),
            text(shared::TO).size(shared::TEXT_SIZE).style(style::muted),
            field(shared::MAX, max, Ranging::Max),
        ]
        .spacing(shared::RANGE_GAP)
        .align_y(Alignment::Center),
    )
    .padding(shared::ITEM_PADDING)
    .into()
}

fn signal_items<'a>(track: &Track, range: Option<&(String, String)>) -> Column<'a, Message> {
    let plot = track.plot;
    let range = (range.cloned().unwrap_or_default(), plot.range.is_some());
    let items = shared::signal(plot.style, plot.linked, range);
    column(shown(track.id, items, plain)).spacing(shared::GAP)
}

/// The sizes of the windows of a GC track, with the size that it shows.
fn window_items<'a>(id: u64, window: u64) -> Vec<Element<'a, Message>> {
    let choices = WINDOWS.map(|size| {
        button(text(grouped(size)).size(12).wrapping(text::Wrapping::None))
            .padding([3, 4])
            .style(if size == window {
                style::chosen
            } else {
                style::ghost
            })
            .on_press(Message::Made(Making::Window(id, size)))
            .into()
    });
    vec![
        heading("Window (bp)"),
        row(choices)
            .spacing(1)
            .padding(iced::Padding {
                left: 4.0,
                ..iced::Padding::ZERO
            })
            .into(),
        separator(),
    ]
}

/// The range of a segment track, as the log2 values that get the full blue and red.
pub fn segment_items<'a>(track: &Track, range: Option<&(String, String)>) -> Column<'a, Message> {
    let id = track.id;
    column![
        range_fields(id, range),
        item(
            "Default range (±1.5)",
            Message::Range(id, Ranging::Auto),
            track.plot.range.is_none(),
            true
        ),
    ]
    .spacing(1)
}

fn read_items<'a>(track: &Track, place: &Place) -> Vec<Element<'a, Message>> {
    let (id, options, look) = (track.id, track.options, track.plot.look);
    let item = |label: &'a str, change: Change, chosen: bool| {
        item(label, Message::TrackChanged(id, change), chosen, true)
    };
    let mut items: Vec<Element<'a, Message>> = TOGGLES
        .map(|(label, toggle)| item(label, Change::Toggle(toggle), options.is_on(toggle)))
        .into_iter()
        .collect();
    items.push(mapq_row(track));
    items.push(separator());
    items.push(item("Color unusual pairs", Change::Pairs, look.pairs));
    items.push(item(
        "View as pairs",
        Change::Toggle(Toggle::Mates),
        options.is_on(Toggle::Mates),
    ));
    items.push(item("Color by modification", Change::Mods, look.mods));
    items.extend(modification_items(track));
    if compares_groups(track) {
        let difference = look.difference;
        items.push(item(
            "Methylation difference",
            Change::Difference,
            difference,
        ));
    }
    let consensus = track.plot.consensus;
    items.push(item(shared::CONSENSUS, Change::Consensus, consensus));
    items.push(item("Sashimi plot", Change::Sashimi, track.plot.sashimi));
    if track.plot.sashimi {
        items.push(junction_row(track));
        items.push(item("Shared scale", Change::Link, track.plot.linked));
    }
    items.push(item("Isoforms", Change::Isoforms, track.plot.isoforms));
    if track.cells.is_some() {
        let cells = track.plot.cells;
        items.push(item("Coverage by cell type", Change::CellLanes, cells));
    }
    if options.group != Grouping::None {
        let splice = Splice::Groups;
        let chosen = track.plot.splicing == Some(splice);
        items.push(item(
            "Splicing difference",
            Change::Splicing(splice),
            chosen,
        ));
    }
    items.push(separator());
    items.push(self::item(
        format!("Sort by base at {}", place.counting.place(place.base)),
        Message::TrackChanged(id, Change::Sort(place.panel, place.base)),
        false,
        true,
    ));
    items.push(separator());
    items.extend(
        GROUPS.map(|(label, grouping)| {
            item(label, Change::Group(grouping), options.group == grouping)
        }),
    );
    if track.cells.is_some() {
        let chosen = options.group == Grouping::Cell;
        items.push(item(
            "Group by cell type",
            Change::Group(Grouping::Cell),
            chosen,
        ));
    }
    if let Grouping::Repeat(key) = options.group {
        let words = format!("Group by repeat ({})", key.motif());
        let change = Message::TrackChanged(id, Change::Group(options.group));
        items.push(self::item(words, change, true, true));
    }
    if let Grouping::Epiallele(count) = options.group {
        let change = Change::Group(Grouping::Epiallele(count));
        items.push(item("Group by epiallele", change, true));
        items.push(epiallele_row(id, count));
    } else {
        let change = Change::Group(Grouping::Epiallele(EPIALLELES[0]));
        items.push(item("Group by epiallele", change, false));
    }
    if let Grouping::Tag(name) = options.group {
        let change = Change::Group(Grouping::Tag(name));
        let words = format!("Group by {}", tag_name(name));
        items.push(self::item(
            words,
            Message::TrackChanged(id, change),
            true,
            true,
        ));
    }
    if let Some(name) = options.color {
        let words = format!("Color by {}", tag_name(name));
        let change = Message::TrackChanged(id, Change::Color(name));
        items.push(self::item(words, change, true, true));
    }
    items.push(separator());
    items
}

/// The most samples that the menu of a variant track lists for the lane of B-allele
/// frequencies.
const FRACTION_SAMPLES: usize = 8;

/// The samples that a menu lists, for example for the lane of B-allele frequencies. It lists up
/// to `FRACTION_SAMPLES` around the sample that shows.
pub fn sample_choices(count: usize, shown: usize) -> std::ops::Range<usize> {
    let start = shown
        .saturating_sub(FRACTION_SAMPLES / 2)
        .min(count.saturating_sub(FRACTION_SAMPLES));
    start..(start + FRACTION_SAMPLES).min(count)
}

/// The number of the items of the lane of B-allele frequencies in the menu of a variant track.
/// They are the item that adds or removes the lane, and the samples while it shows.
fn fraction_rows(track: &Track) -> usize {
    let count = track.source.samples().len();
    match track.options.baf {
        _ if count == 0 => 0,
        Some(shown) if count > 1 => 1 + sample_choices(count, shown).len(),
        _ => 1,
    }
}

/// The item that adds or removes the lane of B-allele frequencies of a variant track. While the
/// lane shows, the samples that it can show come after it.
fn fraction_items<'a>(track: &Track) -> Vec<Element<'a, Message>> {
    let samples = track.source.samples();
    if samples.is_empty() {
        return Vec::new();
    }
    let (id, shown) = (track.id, track.options.baf);
    let change = Change::Baf(if shown.is_some() { None } else { Some(0) });
    let message = Message::TrackChanged(id, change);
    let mut items = vec![item("B-allele frequency", message, shown.is_some(), true)];
    if let Some(shown) = shown
        && samples.len() > 1
    {
        items.extend(sample_choices(samples.len(), shown).map(|index| {
            let message = Message::TrackChanged(id, Change::Baf(Some(index)));
            choice(samples[index].clone(), message, index == shown)
        }));
    }
    items.push(separator());
    items
}

/// The most groups of samples that the menu of a variant track lists for its LD.
const LD_GROUPS: usize = 12;

/// The number of the items of the LD lane in the menu of a variant track. They are the item that
/// adds or removes the lane and, while it shows, all samples and the groups of the samples.
fn ld_rows(track: &Track) -> usize {
    if track.source.samples().len() < 2 {
        return 0;
    }
    let groups = track.arrangement.groups.len().min(LD_GROUPS);
    if track.options.ld.is_some() && groups > 0 {
        2 + groups
    } else {
        1
    }
}

/// The item that adds or removes the LD lane of a variant track. While the lane shows and the
/// samples are in groups, items choose the samples whose LD it shows, all samples or one group.
fn ld_items<'a>(track: &Track) -> Vec<Element<'a, Message>> {
    if track.source.samples().len() < 2 {
        return Vec::new();
    }
    let (id, on) = (track.id, track.options.ld.is_some());
    let change = |choice| Message::TrackChanged(id, Change::Ld(choice));
    let mut items = vec![item(
        "LD",
        change(if on { None } else { Some(0) }),
        on,
        true,
    )];
    let groups = &track.arrangement.groups;
    if on && !groups.is_empty() {
        let all = track.ld_group.is_none();
        items.push(choice("All samples".to_owned(), change(Some(0)), all));
        for (place, group) in (1..).zip(groups.iter().take(LD_GROUPS)) {
            let chosen = track.ld_group.as_deref() == Some(group.name.as_str());
            items.push(choice(group.name.clone(), change(Some(place)), chosen));
        }
    }
    items.push(separator());
    items
}

/// An indented item on one line, cut at the edge of the menu, in the style of a chosen item
/// when it is chosen.
fn choice<'a>(label: String, message: Message, chosen: bool) -> Element<'a, Message> {
    button(text(label).size(12).wrapping(text::Wrapping::None))
        .width(Length::Fill)
        .padding(iced::Padding {
            top: 3.0,
            right: 8.0,
            bottom: 3.0,
            left: 16.0,
        })
        .clip(true)
        .style(if chosen { style::chosen } else { style::ghost })
        .on_press(message)
        .into()
}

/// The number of menu items for a tag that groups or colors the reads of a track, and for the
/// groups by cell type.
fn tag_items(track: &Track) -> usize {
    usize::from(matches!(track.options.group, Grouping::Tag(_)))
        + usize::from(track.options.color.is_some())
        + usize::from(track.cells.is_some())
}

/// The items of the kind of a track. They are its modes, the style of a signal or the
/// normalizations of a Hi-C map. Other items are the columns of a table, the range of a copy
/// number track, and the B-allele frequency lane of a variant track.
fn kind_items<'a>(
    track: &Track,
    mode: Mode,
    place: &Place,
    range: Option<&(String, String)>,
) -> Column<'a, Message> {
    let id = track.id;
    let modes = shown(id, shared::modes(mode), plain);
    if track.source.is_bedmethyl() {
        signal_items(track, range).extend(methyl_items(track))
    } else if let Some(Made::Gc(window)) = track.source.made() {
        signal_items(track, range).extend(window_items(id, *window))
    } else if track.source.has_signal() {
        signal_items(track, range)
    } else if track.source.has_links()
        || track.source.has_junctions()
        || track.source.has_fragments()
    {
        column![]
    } else if track.source.has_contacts() {
        column(contact_items(track, place.base, range)).spacing(1)
    } else if track.source.has_columns() {
        column(column_items(track)).extend(modes).spacing(1)
    } else if track.source.has_segments() {
        column(modes)
            .push(segment_items(track, range))
            .push(separator())
            .spacing(1)
    } else if track.source.has_variants() {
        let graph = Message::TrackChanged(id, Change::Graph);
        column(modes)
            .spacing(1)
            .push(item("Graph", graph, track.plot.graph, true))
            .push(separator())
            .extend(fraction_items(track))
            .extend(ld_items(track))
    } else if track.source.has_ratio() {
        column![ratio_range(track, range), separator()].spacing(1)
    } else {
        column(modes).spacing(1)
    }
}

pub fn view<'a>(
    track: &Track,
    mode: Mode,
    place: &Place,
    range: Option<&(String, String)>,
    sections: Vec<Section>,
) -> Element<'a, Message> {
    let id = track.id;
    let size = height(track, &sections);
    let item = |label: &'a str, change: Change, chosen: bool, enabled: bool| {
        item(label, Message::TrackChanged(id, change), chosen, enabled)
    };
    let kind = kind_items(track, mode, place, range);
    let start = TrackKind::of(&track.source).map(|_| {
        let start = Message::Preferences(Preferring::Start(id));
        self::item(FOR_NEW, start, false, true)
    });
    let mut content = top_items(track).push(kind).extend(sample_items(track));
    if track.source.has_reads() {
        content = content.extend(read_items(track, place));
    } else if !track.source.has_variants()
        && !track.source.has_contacts()
        && !track.source.has_junctions()
        && !track.source.has_ratio()
        && !track.source.has_species()
    {
        let file = track.source.has_colors().then_some(track.plot.colors);
        content = content.extend(shown(id, shared::colors(file, track.hue), plain));
    }
    for section in sections
        .into_iter()
        .filter(|section| !section.items.is_empty())
    {
        let Section {
            heading,
            items,
            chosen,
            indented,
        } = section;
        let items = items
            .into_iter()
            .enumerate()
            .map(|(place, (label, message))| {
                let on = chosen.contains(&place);
                if indented.contains(&place) {
                    choice(label, message, on)
                } else {
                    link(label, message, on)
                }
            });
        content = content
            .push(self::heading(heading))
            .extend(items)
            .push(separator());
    }
    let content = content
        .extend(filter_items(track))
        .extend(jumps(track, &place.jumps))
        .extend(lift_items(track))
        .push(self::item(
            "Rename",
            Message::Rename(Renaming::Start(id)),
            false,
            true,
        ))
        .push(start)
        .extend([
            item("Move up", Change::Up, false, place.position > 0),
            item(
                "Move down",
                Change::Down,
                false,
                place.position + 1 < place.count,
            ),
            separator(),
            item("Hide", Change::Visible(false), false, true),
            item("Remove", Change::Remove, false, true),
        ]);
    let width = if track.filter.is_empty() {
        WIDTH
    } else {
        FILTER_WIDTH
    };
    sized(content, place.at, place.window, (width, size))
}

/// The items at the top of the track menu, which are the settings dialog and the variant table
/// of a variant track.
fn top_items<'a>(track: &Track) -> Column<'a, Message> {
    let id = track.id;
    let settings = item("Track settings…", Message::TrackSettings(id), false, true);
    let mut items = column![settings].spacing(1);
    if track.source.has_variants() {
        let open = Message::Table(Tabling::Open(id));
        items = items.push(item("Variant table", open, false, true));
        let open = Message::Support(Supporting::Open(id));
        items = items.push(item("Variant reads", open, false, true));
        let open = Message::Report(Reporting::Open(id));
        items = items.push(item("Save a report…", open, false, true));
    }
    if can_review(track) {
        let review = Message::Review(Reviewing::Open(id));
        let words = if track.source.has_variants() {
            "Review variants…"
        } else {
            "Review regions…"
        };
        items = items.push(item(words, review, false, true));
    }
    if track.source.is_paf() {
        let open = Message::Plot(Plotting::Open(id));
        items = items.push(item("Dot plot", open, false, true));
    }
    if crate::track::around::can_profile(track) {
        let open = Message::Around(Surrounding::Open(id));
        items = items.push(item("Signal around features", open, false, true));
        let open = Message::Folded(Folding::Open(id));
        items = items.push(item("Exon view", open, false, true));
        let open = Message::Protein(Proteining::Open(id));
        items = items.push(item("Protein view", open, false, true));
        let open = Message::Exons(Exoning::Open(id));
        items = items.push(item("Exon depth", open, false, true));
    }
    if track.shows_difference() {
        let open = Message::Dmrs(Dmring::Open(id));
        items = items.push(item("DMR table", open, false, true));
    }
    if track.source.has_reads() {
        let open = Message::Isoforms(Isoforming::Open(id));
        items = items.push(item("Isoform table", open, false, true));
        let open = Message::Quality(Judging::Open(id));
        items = items.push(item("Read quality", open, false, true));
        let call = Message::Calling(Calling::Start(id));
        items = items.push(item("Call variants", call, false, true));
        let open = Message::Alleles(Balancing::Open(id));
        items = items.push(item("Allele expression", open, false, true));
    }
    if track.source.has_reads() && track.plot.splicing.is_some() {
        let open = Message::Splicing(Splicing::Open(id));
        items = items.push(item("Splicing table", open, false, true));
    }
    if track.source.has_reads() && track.plot.consensus {
        let save = Message::Consensus(Agreeing::Save(id));
        items = items.push(item("Save the consensus…", save, false, true));
    }
    if track.source.has_reads() || track.source.has_fragments() {
        let pick = Message::Cells(Celling::Pick(id));
        items = items.push(item("Cell types…", pick, false, true));
    }
    if track.source.has_species() {
        let open = Message::Species(Picking::Open(id));
        items = items.push(item("Species…", open, false, true));
    }
    if has_enzymes(track) {
        let open = Message::Made(Making::Enzymes(Some(id)));
        items = items.push(item("Enzymes…", open, false, true));
    }
    if let Some(file) = track.source.motifs() {
        let open = Message::Motifs(Motifing::Pick(id));
        items = items
            .push(item("Motifs…", open, false, true))
            .push(threshold_row(id, file.p));
    }
    items.push(separator())
}

/// A row that sets the threshold of p of the sites of a motif track.
fn threshold_row<'a>(id: u64, p: f64) -> Element<'a, Message> {
    let choices = THRESHOLDS.map(|choice| {
        button(
            text(format!("{choice:e}"))
                .size(12)
                .wrapping(text::Wrapping::None),
        )
        .padding([3, 4])
        .style(if (choice - p).abs() < choice / 100.0 {
            style::chosen
        } else {
            style::ghost
        })
        .on_press(Message::Motifs(Motifing::Threshold(id, choice)))
        .into()
    });
    row![text("p <").size(12).wrapping(text::Wrapping::None)]
        .push(space::horizontal())
        .extend(choices)
        .spacing(1)
        .padding(iced::Padding {
            left: 8.0,
            ..iced::Padding::ZERO
        })
        .align_y(Alignment::Center)
        .into()
}

/// Whether genie can review the variants or the regions of a track. It can for a variant track or
/// a feature track without a lift.
pub fn can_review(track: &Track) -> bool {
    track.source.can_jump() && track.lift.is_none()
}

/// True for a track of the cuts of restriction enzymes, which can change its enzymes.
fn has_enzymes(track: &Track) -> bool {
    matches!(track.source.made(), Some(Made::Sites(_)))
}

/// Whether genie can move the data of a track from another assembly to the assembly in view.
/// A track made from the reference is always on the assembly in view.
pub fn can_lift(track: &Track) -> bool {
    let source = &track.source;
    !source.has_reads()
        && !source.has_contacts()
        && !source.has_species()
        && source.made().is_none()
        && source.motifs().is_none()
}

fn lift_items<'a>(track: &Track) -> Vec<Element<'a, Message>> {
    if !can_lift(track) {
        return Vec::new();
    }
    let (label, lifting) = if track.lift.is_some() {
        ("Remove lift", Lifting::Stop(track.id))
    } else {
        ("Lift over…", Lifting::Pick(Some(track.id)))
    };
    vec![
        item(label, Message::Lift(lifting), false, true),
        separator(),
    ]
}

/// The height of the lift items of a track, less the items to go to the next feature that a
/// lift takes away.
fn lift_height(track: &Track) -> f32 {
    if !can_lift(track) {
        return 0.0;
    }
    let jumps = if track.lift.is_some() && track.source.can_jump() {
        JUMPS_HEIGHT
    } else {
        0.0
    };
    LINK_HEIGHT + SEPARATOR_HEIGHT - jumps
}

fn jumps<'a>(track: &Track, [next, previous]: &[String; 2]) -> Vec<Element<'a, Message>> {
    if !track.source.can_jump() || track.lift.is_some() {
        return Vec::new();
    }
    let noun = if track.source.has_variants() {
        "variant"
    } else {
        "feature"
    };
    vec![
        keyed(
            format!("Next {noun}"),
            next.clone(),
            Message::Jump(track.id, true),
            true,
        ),
        keyed(
            format!("Previous {noun}"),
            previous.clone(),
            Message::Jump(track.id, false),
            true,
        ),
        separator(),
    ]
}

/// An item that wraps its words. It always takes clicks.
fn plain<'a>(label: String, message: Message, chosen: bool) -> Element<'a, Message> {
    item(label, message, chosen, true)
}

/// The elements of shared menu items for a track. An item that does something shows as `choice`
/// makes it.
pub(crate) fn shown<'a>(
    id: u64,
    items: Vec<Item>,
    choice: fn(String, Message, bool) -> Element<'a, Message>,
) -> Vec<Element<'a, Message>> {
    items
        .into_iter()
        .map(|item| element(id, item, choice, None))
        .collect()
}

/// The element of a shared menu item for a track. A number field shows the draft of the field
/// menu, else the value of the card.
pub(crate) fn element<'a>(
    id: u64,
    item: Item,
    choice: fn(String, Message, bool) -> Element<'a, Message>,
    draft: Option<&str>,
) -> Element<'a, Message> {
    match item {
        Item::Choice { words, act, chosen } => choice(words, message(id, act), chosen),
        Item::Swatches(hue) => swatches(id, hue),
        Item::Heading(words) => heading(words),
        Item::Rule { words, index } => rule_row(id, index, words),
        Item::Bounds { label, value } => bounds(id, &label, draft.unwrap_or(&value)),
        Item::Range { min, max } => range_fields(id, Some(&(min, max))),
        Item::Separator => separator(),
    }
}

/// The message of what a shared menu item does to a track.
fn message(id: u64, act: Act) -> Message {
    match act {
        Act::Mode(mode) => Message::TrackChanged(id, Change::Mode(mode)),
        Act::Colors => Message::TrackChanged(id, Change::Colors),
        Act::Hue(hue) => Message::TrackChanged(id, Change::Hue(hue)),
        Act::Add(rule) => Message::Filter(id, Filtering::Add(rule)),
        Act::Remove(index) => Message::Filter(id, Filtering::Remove(index)),
        Act::Label(label) => Message::Filter(id, Filtering::Label(label)),
        Act::Arrange(arranging) => Message::Samples(Sampling::Arrange(id, arranging)),
        Act::Style(style) => Message::TrackChanged(id, Change::Style(style)),
        Act::Link => Message::TrackChanged(id, Change::Link),
        Act::Range(range) => Message::Range(id, range.map_or(Ranging::Auto, Ranging::Set)),
        Act::Phase => Message::TrackChanged(id, Change::Group(Grouping::Phase)),
        Act::Consensus => Message::TrackChanged(id, Change::Consensus),
    }
}

/// The swatches of the colors of a track, with its color chosen.
fn swatches<'a>(id: u64, current: Hue) -> Element<'a, Message> {
    let swatches = Hue::ALL.map(|hue| {
        button(space())
            .width(shared::SWATCH)
            .height(shared::SWATCH)
            .padding(0)
            .style(move |theme, status| style::swatch(theme, status, hue, hue == current))
            .on_press(Message::TrackChanged(id, Change::Hue(hue)))
            .into()
    });
    container(
        row(swatches)
            .spacing(shared::SWATCH_GAP)
            .padding(shared::ITEM_PADDING),
    )
    .id("swatches")
    .into()
}

/// The id of the number field of the menu of a field.
pub(crate) const NUMBER: &str = "field-number";

/// A number field with buttons that keep the values of a field that are at least or at most the
/// number.
fn bounds<'a>(id: u64, label: &str, draft: &str) -> Element<'a, Message> {
    let typed = fields::number(draft);
    let input = text_input(shared::NUMBER, draft)
        .id(NUMBER)
        .font(font::MONO)
        .size(shared::TEXT_SIZE)
        .padding(shared::FIELD_PADDING)
        .width(Length::Fill)
        .style(style::locus)
        .on_input(move |text| Message::Filter(id, Filtering::Draft(text)));
    let bound = |words: &'static str, test: fn(f64) -> Test| {
        let add = typed.map(|number| {
            let rule = Rule {
                label: label.to_owned(),
                test: test(number),
            };
            Message::Filter(id, Filtering::Add(rule))
        });
        button(
            text(words)
                .size(shared::TEXT_SIZE)
                .wrapping(text::Wrapping::None),
        )
        .padding(shared::ITEM_PADDING)
        .style(style::ghost)
        .on_press_maybe(add)
    };
    row![
        input,
        bound(shared::AT_LEAST, Test::AtLeast),
        bound(shared::AT_MOST, Test::AtMost)
    ]
    .spacing(shared::BOUNDS_GAP)
    .padding(shared::BOUNDS_PADDING)
    .align_y(Alignment::Center)
    .into()
}

pub fn separator<'a>() -> Element<'a, Message> {
    container(
        container(space())
            .width(Length::Fill)
            .height(1)
            .style(|theme| container::background(tokens(theme).line)),
    )
    .padding(shared::SEPARATOR_PADDING)
    .into()
}
