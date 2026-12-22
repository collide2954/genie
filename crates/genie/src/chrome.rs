use std::time::Duration;

use iced::widget::{button, column, container, mouse_area, row, space, text, text_input, tooltip};
use iced::{Alignment, Element, Length, Padding, Size, Task, mouse, window};

use crate::app::{Message, Regions};
use crate::icon::{self, Icon};
use crate::shortcuts::{Command, Keys};
use crate::theme::tokens;
use crate::{brand, font, style};

pub const BAR_HEIGHT: f32 = 32.0;
pub const LOCUS_WIDTH: f32 = 240.0;
const LOCUS_MAX_WIDTH: f32 = 480.0;
const LOCUS_SIZE: f32 = 12.0;
const LOCUS_PADDING: f32 = 8.0;
const MONO_ADVANCE: f32 = 0.6;
const TOOL_SIZE: f32 = 24.0;
const TOOL_GAP: f32 = 2.0;
const TOOL_ICON: f32 = 14.0;
const WINDOW_BUTTON_WIDTH: f32 = 46.0;
const WINDOW_ICON: f32 = 16.0;
const GRIP: f32 = 6.0;
const BRAND_WIDTH: f32 = 76.0;
const CHEVRON: f32 = 10.0;
const LOGO: f32 = 14.0;
const BRAND_GAP: f32 = 12.0;
const NAVIGATION_GAP: f32 = 6.0;
const END_GAP: f32 = 6.0;
const TIP_DELAY: Duration = Duration::from_millis(400);
/// The most width of a tip. A longer text goes on in the next line.
const TIP_WIDTH: f32 = 280.0;

const fn inset(controls: Controls) -> f32 {
    match controls {
        Controls::Native => 76.0,
        Controls::Custom => 10.0,
    }
}

pub const fn brand_x(controls: Controls) -> f32 {
    inset(controls)
}

pub const fn locus_x(controls: Controls) -> f32 {
    genome_x(controls) + GENOME_WIDTH + NAVIGATION_GAP
}

pub const fn genome_x(controls: Controls) -> f32 {
    let files = 3.0 * TOOL_SIZE + 2.0 * TOOL_GAP;
    let pair = 2.0 * TOOL_SIZE + TOOL_GAP;
    inset(controls) + BRAND_WIDTH + BRAND_GAP + files + NAVIGATION_GAP + pair + NAVIGATION_GAP
}

pub const fn catalog_x(controls: Controls) -> f32 {
    inset(controls) + BRAND_WIDTH + BRAND_GAP + 2.0 * (TOOL_SIZE + TOOL_GAP)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Controls {
    Native,
    Custom,
}

impl Controls {
    pub const CURRENT: Self = if cfg!(target_os = "macos") {
        Self::Native
    } else {
        Self::Custom
    };
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Action {
    Drag,
    Resize(Edge),
    Minimize,
    ToggleMaximize,
    Close,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Edge {
    North,
    South,
    East,
    West,
    NorthEast,
    NorthWest,
    SouthEast,
    SouthWest,
}

impl Edge {
    fn direction(self) -> window::Direction {
        match self {
            Self::North => window::Direction::North,
            Self::South => window::Direction::South,
            Self::East => window::Direction::East,
            Self::West => window::Direction::West,
            Self::NorthEast => window::Direction::NorthEast,
            Self::NorthWest => window::Direction::NorthWest,
            Self::SouthEast => window::Direction::SouthEast,
            Self::SouthWest => window::Direction::SouthWest,
        }
    }

    fn interaction(self) -> mouse::Interaction {
        match self {
            Self::North | Self::South => mouse::Interaction::ResizingVertically,
            Self::East | Self::West => mouse::Interaction::ResizingHorizontally,
            Self::NorthWest | Self::SouthEast => mouse::Interaction::ResizingDiagonallyDown,
            Self::NorthEast | Self::SouthWest => mouse::Interaction::ResizingDiagonallyUp,
        }
    }
}

pub fn perform(action: Action) -> Task<Message> {
    window::latest().and_then(move |id| match action {
        Action::Drag => window::drag(id),
        Action::Resize(edge) => window::drag_resize(id, edge.direction()),
        Action::Minimize => window::minimize(id, true),
        Action::ToggleMaximize => window::toggle_maximize(id),
        Action::Close => window::close(id),
    })
}

pub const WINDOW: Size = Size::new(1280.0, 800.0);
const ICON: &[u8] = include_bytes!("../assets/icon/window.rgba");
const ICON_SIZE: u32 = 64;

pub fn settings() -> window::Settings {
    window::Settings {
        size: WINDOW,
        min_size: Some(Size::new(720.0, 480.0)),
        decorations: Controls::CURRENT == Controls::Native,
        exit_on_close_request: false,
        icon: window::icon::from_rgba(ICON.to_vec(), ICON_SIZE, ICON_SIZE).ok(),
        platform_specific: platform(),
        ..window::Settings::default()
    }
}

#[cfg(target_os = "macos")]
fn platform() -> window::settings::PlatformSpecific {
    window::settings::PlatformSpecific {
        title_hidden: true,
        titlebar_transparent: true,
        fullsize_content_view: true,
    }
}

#[cfg(target_os = "windows")]
fn platform() -> window::settings::PlatformSpecific {
    window::settings::PlatformSpecific {
        undecorated_shadow: true,
        corner_preference: window::settings::platform::CornerPreference::Round,
        ..window::settings::PlatformSpecific::default()
    }
}

#[cfg(not(any(target_os = "macos", target_os = "windows")))]
fn platform() -> window::settings::PlatformSpecific {
    window::settings::PlatformSpecific::default()
}

pub const LOCUS: &str = "locus";

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LocusField {
    pub value: String,
    pub error: Option<String>,
    /// Whether a button after the error asks Ensembl for the variant in the box.
    pub ask: bool,
    pub back: bool,
    pub forward: bool,
    pub genome: String,
    pub about: String,
    /// The widest the box can be, in pixels. It is the room that the tools and the window
    /// buttons at its right leave in the window.
    pub room: u16,
    /// The number of the spare buttons that the bar hides, because the window is narrow.
    pub hidden: usize,
}

/// The width of the zoom buttons after the locus box, with the gap before them.
const ZOOM_WIDTH: f32 = 8.0 + 4.0 * TOOL_SIZE + 3.0 * TOOL_GAP;
/// The width of the tools at the right of the bar, which are tracks, regions, save, export,
/// help, settings and look.
const TOOLS_WIDTH: f32 = 7.0 * TOOL_SIZE + 6.0 * TOOL_GAP;
/// The narrowest locus box, when the window has less room.
const LOCUS_MIN_WIDTH: f32 = 120.0;
/// The buttons that a narrow window hides, in the order in which they go. The genie menu also has
/// them.
const SPARE: [&str; 5] = ["help", "whole-genome", "settings", "export", "save"];

/// Whether the bar shows a button when it hides this number of its spare buttons.
fn shows(id: &str, hidden: usize) -> bool {
    !SPARE.iter().take(hidden).any(|spare| *spare == id)
}

/// The room that all buttons after the locus box leave for it in a window of this width.
fn free(controls: Controls, window: f32) -> f32 {
    let buttons = match controls {
        Controls::Native => 0.0,
        Controls::Custom => 3.0 * WINDOW_BUTTON_WIDTH,
    };
    window - locus_x(controls) - ZOOM_WIDTH - TOOLS_WIDTH - END_GAP - buttons
}

/// The number of the spare buttons that a window of this width hides, so that the locus box shows
/// a whole locus.
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
pub fn hidden(controls: Controls, window: f32) -> usize {
    let missing = LOCUS_WIDTH - free(controls, window);
    // The number is from 0 to 5, so the cast keeps its value.
    (missing / (TOOL_SIZE + TOOL_GAP))
        .ceil()
        .clamp(0.0, SPARE.len() as f32) as usize
}

/// The room that the buttons after the locus box leave for it in a window of this width.
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
pub fn locus_room(controls: Controls, window: f32) -> u16 {
    let gone = hidden(controls, window) as f32 * (TOOL_SIZE + TOOL_GAP);
    let room = free(controls, window) + gone;
    // The room is clamped to the range of u16 first, so the cast keeps its value.
    room.clamp(0.0, f32::from(u16::MAX)).floor() as u16
}

pub const GENOME: &str = "genome";
pub const GENOME_WIDTH: f32 = 80.0;

fn genome_label<'a>(name: String, about: String) -> Element<'a, Message> {
    let label = button(text(name).size(12).wrapping(text::Wrapping::None))
        .width(GENOME_WIDTH)
        .padding([2, 8])
        .style(style::ghost)
        .on_press(Message::GenomeMenu);
    container(tip(label, about, tooltip::Position::Bottom))
        .id(GENOME)
        .clip(true)
        .into()
}

fn brand_button<'a>() -> Element<'a, Message> {
    let logo = brand::view(LOGO, None);
    let chevron = container(icon::view(Icon::Down, CHEVRON))
        .width(CHEVRON)
        .height(CHEVRON);
    let menu = button(
        row![logo, text("genie").font(font::UI_STRONG).size(12), chevron]
            .spacing(5)
            .align_y(Alignment::Center),
    )
    .padding([3, 4])
    .style(style::ghost)
    .on_press(Message::AppMenu);
    container(tip(menu, "Menu", tooltip::Position::Bottom))
        .id("app-menu")
        .width(BRAND_WIDTH)
        .into()
}

/// The tools at the right of the bar. A narrow window hides some of them, and the tools for a
/// session show only while a session is open.
fn tools<'a>(appearance: Icon, open: bool, hidden: usize, keys: &Keys) -> Element<'a, Message> {
    let tracks = open.then(|| {
        tool(
            Icon::List,
            "tracks",
            keys.tip("Tracks", Command::TrackList),
            Message::TrackList(crate::app::Listing::Toggle),
        )
    });
    let regions = open.then(|| {
        tool(
            Icon::Bookmark,
            "regions",
            keys.tip("Annotations", Command::Regions),
            Message::Regions(Regions::Toggle),
        )
    });
    let save = (open && shows("save", hidden)).then(|| {
        let words = keys.tip("Save session", Command::SaveSession);
        tool(
            Icon::Save,
            "save",
            words,
            Message::Command(Command::SaveSession),
        )
    });
    let export = (open && shows("export", hidden)).then(|| {
        let words = keys.tip("Export PNG", Command::Export);
        tool(
            Icon::Camera,
            "export",
            words,
            Message::Command(Command::Export),
        )
    });
    let help = shows("help", hidden).then(|| {
        tool(
            Icon::Help,
            "help",
            keys.tip("Keys and mouse", Command::Help),
            Message::Command(Command::Help),
        )
    });
    let settings = shows("settings", hidden).then(|| {
        let words = keys.tip("Settings", Command::Settings);
        tool(Icon::Gear, "settings", words, Message::ToggleSettings)
    });
    let theme = match appearance {
        Icon::Sun => "Theme: light",
        Icon::Moon => "Theme: dark",
        _ => "Theme: system",
    };
    let theme = keys.tip(theme, Command::Theme);
    row![
        tracks,
        regions,
        save,
        export,
        help,
        settings,
        tool(
            appearance,
            "appearance",
            theme,
            Message::Command(Command::Theme)
        )
    ]
    .spacing(TOOL_GAP)
    .align_y(Alignment::Center)
    .into()
}

/// The bar at the top. The tips of its buttons show the keys of their commands.
pub fn title_bar<'a>(
    controls: Controls,
    appearance: Icon,
    locus: Option<LocusField>,
    keys: &Keys,
) -> Element<'a, Message> {
    let brand = brand_button();
    let hidden = locus.as_ref().map_or(0, |field| field.hidden);
    let tools = tools(appearance, locus.is_some(), hidden, keys);
    let navigation = row![files(locus.is_some(), keys)]
        .push(
            locus
                .as_ref()
                .map(|field| history(field.back, field.forward, keys)),
        )
        .push(
            locus
                .as_ref()
                .map(|field| genome_label(field.genome.clone(), field.about.clone())),
        )
        .push(locus.map(|field| locus_box(field, keys)))
        .spacing(NAVIGATION_GAP)
        .align_y(Alignment::Center);
    let mut bar = row![
        brand,
        space().width(BRAND_GAP),
        navigation,
        space::horizontal(),
        tools,
        space().width(END_GAP)
    ]
    .align_y(Alignment::Center)
    .height(BAR_HEIGHT)
    .padding(Padding {
        left: inset(controls),
        ..Padding::ZERO
    });
    if controls == Controls::Custom {
        bar = bar
            .push(window_button(Icon::Minimize, "minimize", Action::Minimize))
            .push(window_button(
                Icon::Maximize,
                "maximize",
                Action::ToggleMaximize,
            ))
            .push(window_button(Icon::Close, "close", Action::Close));
    }
    let bar = mouse_area(container(bar).style(|theme| container::background(tokens(theme).bar)))
        .on_press(Message::Window(Action::Drag))
        .on_double_click(Message::Window(Action::ToggleMaximize));
    let hairline = container(space())
        .width(Length::Fill)
        .height(1)
        .style(|theme| container::background(tokens(theme).line));
    column![bar, hairline].into()
}

pub fn resize_handles<'a>() -> Element<'a, Message> {
    let grip = |edge: Edge, width: Length, height: Length| -> Element<'a, Message> {
        mouse_area(space().width(width).height(height))
            .interaction(edge.interaction())
            .on_press(Message::Window(Action::Resize(edge)))
            .into()
    };
    let size = Length::Fixed(GRIP);
    column![
        row![
            grip(Edge::NorthWest, size, size),
            grip(Edge::North, Length::Fill, size),
            grip(Edge::NorthEast, size, size),
        ],
        row![
            grip(Edge::West, size, Length::Fill),
            space::horizontal(),
            grip(Edge::East, size, Length::Fill),
        ]
        .height(Length::Fill),
        row![
            grip(Edge::SouthWest, size, size),
            grip(Edge::South, Length::Fill, size),
            grip(Edge::SouthEast, size, size),
        ],
    ]
    .into()
}

fn locus_width(value: &str, room: u16) -> f32 {
    let text = value.chars().count() as f32 * MONO_ADVANCE * LOCUS_SIZE;
    let wanted = (text + 2.0 * LOCUS_PADDING + LOCUS_SIZE).clamp(LOCUS_WIDTH, LOCUS_MAX_WIDTH);
    wanted.min(f32::from(room).max(LOCUS_MIN_WIDTH))
}

fn locus_box<'a>(field: LocusField, keys: &Keys) -> Element<'a, Message> {
    let input = text_input("Locus", &field.value)
        .id(LOCUS)
        .font(font::MONO)
        .size(LOCUS_SIZE)
        .padding([2.0, LOCUS_PADDING])
        .width(locus_width(&field.value, field.room))
        .style(style::locus)
        .on_input(Message::LocusEdited)
        .on_submit(Message::LocusSubmitted);
    let words = keys.tip("Go to a locus, a name or a variant ID", Command::FocusLocus);
    row![
        tip(input, words, tooltip::Position::Bottom),
        zoom(field.hidden, keys)
    ]
    .push(
        field
            .error
            .map(|error| text(error).size(11).style(style::muted)),
    )
    .push(field.ask.then(|| {
        button(text("Ask Ensembl").size(11))
            .padding([1, 6])
            .style(style::ghost)
            .on_press(Message::VariantAsked)
    }))
    .spacing(8)
    .align_y(Alignment::Center)
    .into()
}

/// The zoom buttons, and the button for the whole genome if the window has room for it.
fn zoom<'a>(hidden: usize, keys: &Keys) -> Element<'a, Message> {
    let genome = shows("whole-genome", hidden).then(|| {
        let hint = keys.hint(Command::Genome);
        let words = if hint.is_empty() {
            "Show the whole genome (type All)".to_owned()
        } else {
            format!("Show the whole genome ({hint}, or type All)")
        };
        tool(
            Icon::Genome,
            "whole-genome",
            words,
            Message::Command(Command::Genome),
        )
    });
    row![
        tool(
            Icon::Minus,
            "zoom-out",
            keys.tip("Zoom out", Command::Zoom(0.5)),
            Message::Command(Command::Zoom(0.5))
        ),
        tool(
            Icon::Plus,
            "zoom-in",
            keys.tip("Zoom in", Command::Zoom(2.0)),
            Message::Command(Command::Zoom(2.0))
        ),
        tool(
            Icon::Whole,
            "whole",
            keys.tip("Show the whole chromosome", Command::Whole),
            Message::Command(Command::Whole)
        ),
        genome,
    ]
    .spacing(TOOL_GAP)
    .into()
}

pub fn tip<'a>(
    content: impl Into<Element<'a, Message>>,
    words: impl Into<String>,
    position: tooltip::Position,
) -> Element<'a, Message> {
    let card = container(text(words.into()).size(11))
        .padding([3, 6])
        .max_width(TIP_WIDTH)
        .style(style::menu);
    tooltip(content, card, position)
        .gap(4)
        .delay(TIP_DELAY)
        .into()
}

fn tool<'a>(
    icon: Icon,
    id: &'static str,
    words: impl Into<String>,
    message: Message,
) -> Element<'a, Message> {
    let button = button(icon::view(icon, TOOL_ICON))
        .width(TOOL_SIZE)
        .height(TOOL_SIZE)
        .padding(0)
        .style(style::ghost)
        .on_press(message);
    container(tip(button, words, tooltip::Position::Bottom))
        .id(id)
        .into()
}

fn files<'a>(open: bool, keys: &Keys) -> Element<'a, Message> {
    let words = if open {
        "Add tracks from UCSC or a track hub"
    } else {
        "Open a reference to add tracks"
    };
    row![
        tool(
            Icon::Open,
            "open",
            keys.tip("Open a file", Command::Open),
            Message::Open
        ),
        tool(
            Icon::Link,
            "open-url",
            keys.tip("Open a URL", Command::OpenUrl),
            Message::Command(Command::OpenUrl)
        ),
        step(
            Icon::Layers,
            "catalog",
            words.to_owned(),
            Message::CatalogMenu,
            open
        ),
    ]
    .spacing(TOOL_GAP)
    .into()
}

fn history<'a>(back: bool, forward: bool, keys: &Keys) -> Element<'a, Message> {
    row![
        step(
            Icon::Back,
            "back",
            keys.tip("Back", Command::Back),
            Message::Command(Command::Back),
            back
        ),
        step(
            Icon::Forward,
            "forward",
            keys.tip("Forward", Command::Forward),
            Message::Command(Command::Forward),
            forward
        ),
    ]
    .spacing(TOOL_GAP)
    .into()
}

fn step<'a>(
    icon: Icon,
    id: &'static str,
    words: String,
    message: Message,
    enabled: bool,
) -> Element<'a, Message> {
    let glyph = if enabled {
        icon::view(icon, TOOL_ICON)
    } else {
        icon::dim(icon, TOOL_ICON)
    };
    let button = button(glyph)
        .width(TOOL_SIZE)
        .height(TOOL_SIZE)
        .padding(0)
        .style(style::ghost)
        .on_press_maybe(enabled.then_some(message));
    container(tip(button, words, tooltip::Position::Bottom))
        .id(id)
        .into()
}

fn window_button<'a>(icon: Icon, id: &'static str, action: Action) -> Element<'a, Message> {
    let words = match action {
        Action::Minimize => "Minimize",
        Action::ToggleMaximize => "Maximize or restore",
        _ => "Close",
    };
    let button = button(icon::view(icon, WINDOW_ICON))
        .width(WINDOW_BUTTON_WIDTH)
        .height(BAR_HEIGHT)
        .padding(0)
        .style(style::window_control)
        .on_press(Message::Window(action));
    container(tip(button, words, tooltip::Position::Bottom))
        .id(id)
        .into()
}

#[cfg(test)]
mod tests {
    use iced::Point;
    use iced::keyboard::key::Named;
    use iced_test::selector;
    use iced_test::simulator::{self, simulator};

    use super::{
        Action, Controls, Edge, GENOME, LOCUS, LOCUS_MIN_WIDTH, LOCUS_PADDING, LOCUS_SIZE,
        LOCUS_WIDTH, LocusField, MONO_ADVANCE, SPARE, WINDOW_BUTTON_WIDTH, genome_x, hidden,
        locus_room, locus_x, resize_handles,
    };
    use crate::app::{Message, Regions};
    use crate::icon::Icon;
    use crate::shortcuts::{Command, Keys};

    /// The bar with the keys of a new genie.
    fn title_bar<'a>(
        controls: Controls,
        appearance: Icon,
        locus: Option<LocusField>,
    ) -> iced::Element<'a, Message> {
        super::title_bar(controls, appearance, locus, &Keys::default())
    }

    fn press_at(element: iced::Element<'_, Message>, point: Point) -> Vec<Message> {
        let mut ui =
            iced_test::Simulator::with_size(iced::Settings::default(), (400.0, 300.0), element);
        ui.point_at(point);
        let _ = ui.simulate(simulator::click());
        ui.into_messages().collect()
    }

    #[test]
    fn window_buttons_send_window_actions() {
        for (id, action) in [
            ("minimize", Action::Minimize),
            ("maximize", Action::ToggleMaximize),
            ("close", Action::Close),
        ] {
            let mut ui = simulator(title_bar(Controls::Custom, Icon::Monitor, None));
            ui.click(selector::id(id)).unwrap();
            assert_eq!(
                ui.into_messages().collect::<Vec<_>>(),
                [Message::Window(action)]
            );
        }
    }

    #[test]
    fn bar_is_thirty_two_pixels_tall() {
        let mut ui = simulator(title_bar(Controls::Custom, Icon::Monitor, None));
        let close = ui.find(selector::id("close")).unwrap();
        assert!((close.bounds().height - 32.0).abs() < 0.5);
    }

    #[test]
    fn open_button_asks_for_a_file() {
        let mut ui = simulator(title_bar(Controls::Custom, Icon::Monitor, None));
        ui.click(selector::id("open")).unwrap();
        assert_eq!(ui.into_messages().collect::<Vec<_>>(), [Message::Open]);
    }

    #[test]
    fn link_button_asks_for_an_address() {
        let mut ui = simulator(title_bar(Controls::Custom, Icon::Monitor, None));
        ui.click(selector::id("open-url")).unwrap();
        assert_eq!(
            ui.into_messages().collect::<Vec<_>>(),
            [Message::Command(Command::OpenUrl)]
        );
    }

    fn field(value: &str, error: Option<&str>) -> LocusField {
        LocusField {
            ask: false,
            value: value.to_owned(),
            error: error.map(str::to_owned),
            back: false,
            forward: false,
            genome: "hg38".to_owned(),
            about: "Human GRCh38".to_owned(),
            room: u16::MAX,
            hidden: 0,
        }
    }

    #[test]
    fn the_genome_label_opens_the_genome_menu() {
        let mut ui = simulator(title_bar(
            Controls::Custom,
            Icon::Monitor,
            Some(field("chr1:1-4", None)),
        ));
        let label = ui.find(selector::id(GENOME)).unwrap().bounds();
        let locus = ui.find(selector::id(LOCUS)).unwrap().bounds();
        assert!(label.x + label.width <= locus.x, "{label:?} {locus:?}");
        assert!((label.x - genome_x(Controls::Custom)).abs() < 0.5);
        ui.click("hg38").unwrap();
        assert_eq!(
            ui.into_messages().collect::<Vec<_>>(),
            [Message::GenomeMenu]
        );
    }

    #[test]
    fn back_and_forward_buttons_work_when_there_are_steps() {
        let steps = LocusField {
            ask: false,
            back: true,
            forward: true,
            ..field("chr1:1-4", None)
        };
        for (id, command) in [("back", Command::Back), ("forward", Command::Forward)] {
            let mut ui = simulator(title_bar(
                Controls::Custom,
                Icon::Monitor,
                Some(steps.clone()),
            ));
            ui.click(selector::id(id)).unwrap();
            assert_eq!(
                ui.into_messages().collect::<Vec<_>>(),
                [Message::Command(command)]
            );
            let mut ui = simulator(title_bar(
                Controls::Custom,
                Icon::Monitor,
                Some(field("chr1:1-4", None)),
            ));
            ui.click(selector::id(id)).unwrap();
            let messages: Vec<Message> = ui.into_messages().collect();
            assert!(
                !messages.contains(&Message::Command(command)),
                "{messages:?}"
            );
        }
    }

    #[test]
    fn the_brand_opens_the_app_menu() {
        for locus in [None, Some(field("chr1:1-4", None))] {
            let mut ui = simulator(title_bar(Controls::Custom, Icon::Monitor, locus));
            ui.click(selector::id("app-menu")).unwrap();
            assert_eq!(ui.into_messages().collect::<Vec<_>>(), [Message::AppMenu]);
        }
    }

    #[test]
    fn the_help_button_shows_the_keys_and_mouse_list() {
        for locus in [None, Some(field("chr1:1-4", None))] {
            let mut ui = simulator(title_bar(Controls::Custom, Icon::Monitor, locus));
            ui.click(selector::id("help")).unwrap();
            assert_eq!(
                ui.into_messages().collect::<Vec<_>>(),
                [Message::Command(Command::Help)]
            );
        }
    }

    #[test]
    fn zoom_buttons_zoom_and_show_the_whole_chromosome() {
        for (id, command) in [
            ("zoom-out", Command::Zoom(0.5)),
            ("zoom-in", Command::Zoom(2.0)),
            ("whole", Command::Whole),
            ("whole-genome", Command::Genome),
        ] {
            let mut ui = simulator(title_bar(
                Controls::Custom,
                Icon::Monitor,
                Some(field("chr1:1-4", None)),
            ));
            ui.click(selector::id(id)).unwrap();
            assert_eq!(
                ui.into_messages().collect::<Vec<_>>(),
                [Message::Command(command)]
            );
        }
        let mut ui = simulator(title_bar(Controls::Custom, Icon::Monitor, None));
        assert!(ui.find(selector::id("zoom-in")).is_err());
    }

    #[test]
    fn shows_the_locus_when_there_is_one() {
        let mut ui = simulator(title_bar(
            Controls::Custom,
            Icon::Monitor,
            Some(field("chr1:1-4", None)),
        ));
        assert!(ui.find("chr1:1-4").is_ok());
    }

    #[test]
    fn the_tracks_button_opens_the_track_menu_once_a_reference_is_open() {
        let open = Some(field("chr1:1-4", None));
        let mut ui = simulator(title_bar(Controls::Custom, Icon::Monitor, open));
        ui.click(selector::id("catalog")).unwrap();
        assert_eq!(
            ui.into_messages().collect::<Vec<_>>(),
            [Message::CatalogMenu]
        );
        let mut ui = simulator(title_bar(Controls::Custom, Icon::Monitor, None));
        ui.click(selector::id("catalog")).unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(!messages.contains(&Message::CatalogMenu), "{messages:?}");
    }

    #[test]
    fn the_locus_box_grows_to_show_several_loci() {
        let width = |value: &str| {
            let bar = title_bar(Controls::Custom, Icon::Monitor, Some(field(value, None)));
            let mut ui =
                iced_test::Simulator::with_size(iced::Settings::default(), (1280.0, 300.0), bar);
            ui.find(selector::id(LOCUS)).unwrap().bounds().width
        };
        assert!((width("chr1:1-4") - 240.0).abs() < 0.5);
        let two = width("chr17:43,041,001-43,128,600 chr13:32,312,901-32,402,900");
        assert!(two >= 55.0 * 7.2 + 16.0, "{two}");
        assert!((width(&"chr1:1-4 ".repeat(20)) - 480.0).abs() < 0.5);
    }

    /// Several loci in a narrow window do not push the window buttons out of it. The box takes
    /// only the room that the tools leave, and its text scrolls.
    #[test]
    fn the_locus_box_keeps_the_window_buttons_in_the_window() {
        let two = "chr17:43,044,295-43,125,364 chr13:32,315,508-32,400,268";
        let window = 1024.0;
        let locus = LocusField {
            ask: false,
            room: locus_room(Controls::Custom, window),
            ..field(two, None)
        };
        let bar = title_bar(Controls::Custom, Icon::Monitor, Some(locus));
        let mut ui =
            iced_test::Simulator::with_size(iced::Settings::default(), (window, 300.0), bar);
        for id in ["minimize", "maximize", "close"] {
            let button = ui.find(selector::id(id)).unwrap().bounds();
            assert!(
                (button.width - WINDOW_BUTTON_WIDTH).abs() < 0.5
                    && button.x + button.width <= window + 0.5,
                "{id} {button:?}"
            );
        }
        let width = ui.find(selector::id(LOCUS)).unwrap().bounds().width;
        assert!(width >= LOCUS_WIDTH, "{width}");
    }

    /// A window on half of a common screen is 960 pixels wide.
    #[test]
    fn a_whole_locus_shows_in_a_window_on_half_a_screen() {
        let one = "chr17:43,044,295-43,125,364";
        let text = one.len() as f32 * MONO_ADVANCE * LOCUS_SIZE + 2.0 * LOCUS_PADDING;
        for controls in [Controls::Custom, Controls::Native] {
            for window in [880.0, 960.0, 1_000.0, 1_280.0] {
                let locus = LocusField {
                    ask: false,
                    room: locus_room(controls, window),
                    hidden: hidden(controls, window),
                    ..field(one, None)
                };
                let bar = title_bar(controls, Icon::Monitor, Some(locus));
                let mut ui = iced_test::Simulator::with_size(
                    iced::Settings::default(),
                    (window, 300.0),
                    bar,
                );
                let width = ui.find(selector::id(LOCUS)).unwrap().bounds().width;
                assert!(width >= text, "{controls:?} {window} {width}");
                let end = ui.find(selector::id("appearance")).unwrap().bounds();
                assert!(end.x + end.width <= window, "{controls:?} {window} {end:?}");
            }
        }
    }

    #[test]
    fn the_bar_hides_only_the_buttons_that_are_in_the_way() {
        let count = |window| hidden(Controls::Custom, window);
        assert_eq!([count(1_280.0), count(996.0), count(995.0)], [0, 0, 1]);
        assert_eq!([count(960.0), count(720.0)], [2, 5]);
        let locus = LocusField {
            ask: false,
            room: locus_room(Controls::Custom, 960.0),
            hidden: count(960.0),
            ..field("chr17:43,044,295-43,125,364", None)
        };
        let bar = title_bar(Controls::Custom, Icon::Monitor, Some(locus));
        let mut ui =
            iced_test::Simulator::with_size(iced::Settings::default(), (960.0, 300.0), bar);
        for (place, id) in SPARE.into_iter().enumerate() {
            assert_eq!(ui.find(selector::id(id)).is_err(), place < 2, "{id}");
        }
        let end = ui.find(selector::id("close")).unwrap().bounds();
        assert!(end.x + end.width <= 960.5, "{end:?}");
    }

    /// In the narrowest window, the bar hides the buttons that the genie menu also has. The
    /// other buttons stay in the window, and the locus box keeps its narrowest width.
    #[test]
    fn the_bar_fits_the_narrowest_window() {
        let window = super::settings().min_size.unwrap().width;
        let one = "chr1:1,000-2,000";
        let two = "chr17:43,044,295-43,125,364 chr13:32,315,508-32,400,268";
        for (controls, last) in [
            (Controls::Custom, "close"),
            (Controls::Native, "appearance"),
        ] {
            assert_eq!(hidden(controls, window), SPARE.len(), "{controls:?}");
            assert_eq!(hidden(controls, 1280.0), 0, "{controls:?}");
            for value in [one, two] {
                let locus = LocusField {
                    ask: false,
                    room: locus_room(controls, window),
                    hidden: hidden(controls, window),
                    ..field(value, None)
                };
                let bar = title_bar(controls, Icon::Monitor, Some(locus));
                let mut ui = iced_test::Simulator::with_size(
                    iced::Settings::default(),
                    (window, 300.0),
                    bar,
                );
                let end = ui.find(selector::id(last)).unwrap().bounds();
                assert!(end.x + end.width <= window + 0.5, "{controls:?} {end:?}");
                let width = ui.find(selector::id(LOCUS)).unwrap().bounds().width;
                assert!(width >= LOCUS_MIN_WIDTH - 0.5, "{controls:?} {width}");
                for id in SPARE {
                    assert!(ui.find(selector::id(id)).is_err(), "{controls:?} {id}");
                }
                for id in ["regions", "zoom-in", "whole", "appearance"] {
                    assert!(ui.find(selector::id(id)).is_ok(), "{controls:?} {id}");
                }
            }
        }
    }

    #[test]
    fn locus_field_starts_at_the_exported_position() {
        for controls in [Controls::Custom, Controls::Native] {
            let mut ui = simulator(title_bar(
                controls,
                Icon::Monitor,
                Some(field("chr1", None)),
            ));
            let bounds = ui.find(selector::id(LOCUS)).unwrap().bounds();
            assert!((bounds.x - locus_x(controls)).abs() < 0.5, "{controls:?}");
        }
    }

    #[test]
    fn locus_box_reports_edits_and_submits() {
        let mut ui = simulator(title_bar(
            Controls::Custom,
            Icon::Monitor,
            Some(field("chr1:1-4", None)),
        ));
        ui.click(selector::id(LOCUS)).unwrap();
        let _ = ui.typewrite("0");
        let _ = ui.tap_key(Named::Enter);
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(
            messages
                .iter()
                .any(|message| matches!(message, Message::LocusEdited(_)))
        );
        assert_eq!(messages.last(), Some(&Message::LocusSubmitted));
    }

    #[test]
    fn locus_errors_show_beside_the_box() {
        let error = "The assembly has no contig \"chr9\".";
        let mut ui = simulator(title_bar(
            Controls::Custom,
            Icon::Monitor,
            Some(field("chr9", Some(error))),
        ));
        assert!(ui.find(error).is_ok());
    }

    #[test]
    fn save_button_shows_with_a_locus() {
        let mut ui = simulator(title_bar(
            Controls::Custom,
            Icon::Monitor,
            Some(field("chr1:1-4", None)),
        ));
        ui.click(selector::id("save")).unwrap();
        assert_eq!(
            ui.into_messages().collect::<Vec<_>>(),
            [Message::Command(Command::SaveSession)]
        );
        let mut ui = simulator(title_bar(Controls::Custom, Icon::Monitor, None));
        assert!(ui.find(selector::id("save")).is_err());
    }

    #[test]
    fn regions_button_shows_with_a_locus() {
        let mut ui = simulator(title_bar(
            Controls::Custom,
            Icon::Monitor,
            Some(field("chr1:1-4", None)),
        ));
        ui.click(selector::id("regions")).unwrap();
        assert_eq!(
            ui.into_messages().collect::<Vec<_>>(),
            [Message::Regions(Regions::Toggle)]
        );
        let mut ui = simulator(title_bar(Controls::Custom, Icon::Monitor, None));
        assert!(ui.find(selector::id("regions")).is_err());
    }

    #[test]
    fn the_window_has_the_app_icon() {
        assert!(super::settings().icon.is_some());
    }

    #[test]
    fn settings_button_toggles_the_panel() {
        let mut ui = simulator(title_bar(Controls::Custom, Icon::Monitor, None));
        ui.click(selector::id("settings")).unwrap();
        assert_eq!(
            ui.into_messages().collect::<Vec<_>>(),
            [Message::ToggleSettings]
        );
    }

    #[test]
    fn export_button_shows_with_a_locus() {
        let mut ui = simulator(title_bar(
            Controls::Custom,
            Icon::Monitor,
            Some(field("chr1:1-4", None)),
        ));
        ui.click(selector::id("export")).unwrap();
        assert_eq!(
            ui.into_messages().collect::<Vec<_>>(),
            [Message::Command(Command::Export)]
        );
        let mut ui = simulator(title_bar(Controls::Custom, Icon::Monitor, None));
        assert!(ui.find(selector::id("export")).is_err());
    }

    #[test]
    fn native_controls_have_no_window_buttons() {
        let mut ui = simulator(title_bar(Controls::Native, Icon::Monitor, None));
        assert!(ui.find(selector::id("close")).is_err());
    }

    #[test]
    fn pressing_empty_bar_space_drags_the_window() {
        let bar = title_bar(Controls::Custom, Icon::Monitor, None);
        let mut ui =
            iced_test::Simulator::with_size(iced::Settings::default(), (800.0, 300.0), bar);
        ui.point_at(Point::new(400.0, 20.0));
        let _ = ui.simulate(simulator::click());
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(messages.contains(&Message::Window(Action::Drag)));
    }

    #[test]
    fn edges_and_corners_resize_the_window() {
        for (point, edge) in [
            (Point::new(200.0, 2.0), Edge::North),
            (Point::new(2.0, 150.0), Edge::West),
            (Point::new(398.0, 298.0), Edge::SouthEast),
        ] {
            assert_eq!(
                press_at(resize_handles(), point),
                [Message::Window(Action::Resize(edge))]
            );
        }
        assert_eq!(press_at(resize_handles(), Point::new(200.0, 150.0)), []);
    }
}
