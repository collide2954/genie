//! The labels that somebody adds to tracks. A small bar under the ruler has the tools, the colors
//! and the text of the chosen label.

use genie_core::{Form, Mark, Marks, Place, Region, Span, Target};
use genie_render::labels::{Label, Lane, Part};
use genie_render::scene::{Hue, Primitive};
use iced::widget::text::Wrapping;
use iced::widget::{
    Row, column, container, mouse_area, operation, row, space, stack, text, text_input, tooltip,
};
use iced::{Alignment, Element, Length, Task, mouse};

use crate::board::{Board, Touch};
use crate::button::button;
use crate::escape::Escape;
use crate::icon::{self, Icon};
use crate::menu::Section;
use crate::{chrome, font, style};

use super::find::{BAR_HEIGHT, small};
use super::regions::{SQUARE, color, has_words, row_style, swatches};
use super::{Genie, Message, Session};

/// The field with the text of the chosen label.
const FIELD: &str = "label-text";
const FIELD_WIDTH: f32 = 220.0;
/// The side of the icons of the tools.
const ICON: f32 = 14.0;
/// The text of a new label.
const FIRST_TEXT: &str = "Label";
/// The distance that the pointer can move in a click, before a label moves with it.
const SLOP: f32 = 3.0;

/// What a press on a track adds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Tool {
    Region,
    /// A feature on a track of own features.
    Feature,
    Text,
    Arrow,
    Bracket,
}

impl Tool {
    const ALL: [Self; 5] = [
        Self::Region,
        Self::Feature,
        Self::Text,
        Self::Arrow,
        Self::Bracket,
    ];

    fn word(self) -> &'static str {
        match self {
            Self::Region => "Region",
            Self::Feature => "Feature",
            Self::Text => "Text",
            Self::Arrow => "Arrow",
            Self::Bracket => "Bracket",
        }
    }

    fn icon(self) -> Icon {
        match self {
            Self::Region => Icon::Span,
            Self::Feature => Icon::Feature,
            Self::Text => Icon::Text,
            Self::Arrow => Icon::Arrow,
            Self::Bracket => Icon::Bracket,
        }
    }

    /// What to do with the pointer while the tool is active.
    fn hint(self) -> &'static str {
        match self {
            Self::Region => "Drag over the bases of the region.",
            Self::Feature => "Drag over the bases of the feature.",
            Self::Text => "Click where the text goes.",
            Self::Arrow => "Drag from the tip of the arrow to its text.",
            Self::Bracket => "Drag over the bases of the bracket.",
        }
    }

    /// The first form of a new label. A region has none, because it is on no track. A feature has
    /// none, because its track draws it.
    fn form(self) -> Option<Form> {
        match self {
            Self::Region | Self::Feature => None,
            Self::Text => Some(Form::Text),
            Self::Arrow => Some(Form::Arrow {
                right: 0.0,
                down: 0.0,
            }),
            Self::Bracket => Some(Form::Bracket),
        }
    }
}

/// A panel of a track, with the height of its data.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pane {
    pub track: u64,
    pub panel: usize,
    pub height: f32,
}

/// What somebody does with the labels of tracks.
#[derive(Debug, Clone, PartialEq)]
pub enum Labeling {
    /// Shows the bar, or hides it.
    Toggle,
    /// Takes a tool, or puts it away when it is active.
    Tool(Tool),
    Paint(Option<Hue>),
    /// Changes the text of the chosen label.
    Text(String),
    Remove,
    /// Ends the choice of a label.
    Done,
    /// Goes to a label of the list and chooses it.
    Show(u64),
    Touch(Pane, Touch),
    /// Adds a label where the menu of a track opened.
    Here(Tool),
}

/// The bar for labels, and what the pointer holds.
#[derive(Debug, Default)]
pub(super) struct Bar {
    shown: bool,
    tool: Option<Tool>,
    /// The color of the chosen label and of the next new one.
    hue: Option<Hue>,
    chosen: Option<u64>,
    held: Option<Held>,
    /// The place of the last press of the right button.
    aim: Option<(Pane, (f32, f32))>,
}

/// A label that the pointer holds.
#[derive(Debug)]
struct Held {
    part: Part,
    from: (f32, f32),
    /// The label as it was at the press.
    mark: Mark,
    /// True for a label that the press added.
    new: bool,
    moved: bool,
    /// The panel where somebody draws a feature.
    panel: usize,
}

/// What the tracks show of the bar.
#[derive(Debug, Clone, Copy)]
pub(super) struct Pen {
    chosen: Option<u64>,
    armed: bool,
    shown: bool,
    /// The notes on reads and variants show their texts in an image.
    image: bool,
}

impl Pen {
    /// What an image shows, which is the labels without the frame of the chosen one.
    pub(super) fn image(session: &Session) -> Self {
        Self {
            chosen: None,
            armed: false,
            image: true,
            shown: session.figure.bands,
        }
    }
}

impl Bar {
    pub(super) fn chosen(&self) -> Option<u64> {
        self.chosen
    }

    pub(super) fn pen(&self) -> Pen {
        Pen {
            chosen: self.chosen,
            armed: self.tool.is_some(),
            image: false,
            shown: true,
        }
    }

    /// Forgets what the pointer holds, and the chosen label when it is gone.
    pub(super) fn keep(&mut self, marks: &Marks) {
        self.held = None;
        self.chosen = self.chosen.filter(|id| marks.get(*id).is_some());
    }

    /// The panel and the bases of an own feature while somebody draws it.
    pub(super) fn drawn(&self, marks: &Marks) -> Option<(usize, f64, f64)> {
        let held = self.held.as_ref().filter(|held| held.new && held.moved)?;
        let mark = marks.get(held.mark.id)?;
        let (start, end) = (mark.span.start() as f64, mark.span.end() as f64);
        matches!(mark.place, Place::Feature { .. }).then_some((held.panel, start, end))
    }
}

impl Genie {
    pub(super) fn labeling(&mut self, action: Labeling) -> Task<Message> {
        match action {
            Labeling::Toggle => return self.toggle_labels(),
            Labeling::Tool(tool) => {
                self.let_go();
                self.labels.tool = (self.labels.tool != Some(tool)).then_some(tool);
            }
            Labeling::Paint(hue) => {
                self.labels.hue = hue;
                self.change_label(|mark| mark.hue = hue);
            }
            Labeling::Text(text) => self.change_label(|mark| mark.name = text),
            Labeling::Remove => {
                let chosen = self.labels.chosen.take();
                if let (Some(session), Some(id)) = (&mut self.session, chosen) {
                    session.marks.remove(id);
                }
            }
            Labeling::Done => self.let_go(),
            Labeling::Show(id) => {
                self.choose_label(id);
                let mark = self
                    .session
                    .as_ref()
                    .and_then(|session| session.marks.get(id));
                if let Some((contig, span)) = mark.map(|mark| (mark.contig, mark.span)) {
                    let middle = span.start() + span.len() / 2;
                    let span = Span::Position(middle);
                    return self.go_to(Target { contig, span });
                }
            }
            Labeling::Touch(pane, touch) => return self.touch_label(pane, touch),
            Labeling::Here(tool) => {
                self.close_menus();
                if let Some((pane, at)) = self.labels.aim.take() {
                    self.labels.tool = Some(tool);
                    let added = self.touch_label(pane, Touch::Add(at));
                    return Task::batch([added, self.touch_label(pane, Touch::Drop)]);
                }
            }
        }
        Task::none()
    }

    fn toggle_labels(&mut self) -> Task<Message> {
        if self.labels.shown {
            self.labels.tool = None;
            self.dismiss_labels();
            return Task::none();
        }
        match &self.session {
            Some(session) if session.genome => {
                let words = "The whole genome has no labels. Go to a chromosome first.";
                self.inform(words.to_owned())
            }
            Some(_) => {
                self.labels.shown = true;
                Task::none()
            }
            None => Task::none(),
        }
    }

    /// Puts the tool away. Without a tool, it ends the choice of a label and closes the bar.
    pub(super) fn dismiss_labels(&mut self) {
        if self.labels.tool.take().is_none() {
            self.let_go();
            self.labels.shown = false;
        }
    }

    fn change_label(&mut self, change: impl FnOnce(&mut Mark)) {
        if let (Some(session), Some(id)) = (&mut self.session, self.labels.chosen) {
            session.marks.change(id, change);
        }
    }

    /// Ends the choice of a label. A text without words shows nothing, so it goes away. A region
    /// without a name gets one again.
    pub(super) fn let_go(&mut self) {
        self.labels.held = None;
        let (Some(session), Some(id)) = (&mut self.session, self.labels.chosen.take()) else {
            return;
        };
        let empty = |mark: &&Mark| mark.name.trim().is_empty();
        match session.marks.get(id).filter(empty).map(|mark| &mark.place) {
            Some(Place::Label {
                form: Form::Text, ..
            }) => session.marks.remove(id),
            Some(Place::Range) => session
                .marks
                .change(id, |mark| "Region".clone_into(&mut mark.name)),
            Some(Place::Feature { .. }) => session
                .marks
                .change(id, |mark| "Feature".clone_into(&mut mark.name)),
            _ => {}
        }
    }

    fn touch_label(&mut self, pane: Pane, touch: Touch) -> Task<Message> {
        match touch {
            Touch::Take(id, part, from) => {
                if self.labels.chosen != Some(id) {
                    self.let_go();
                }
                self.hold(id, part, from, false);
            }
            Touch::Add(from) => {
                self.let_go();
                if self.labels.tool == Some(Tool::Feature) {
                    return self.draw_feature(pane, from);
                }
                let (Some(session), Some(tool)) = (&mut self.session, self.labels.tool) else {
                    return Task::none();
                };
                let id = session.add_label(pane, tool, from, self.labels.hue);
                self.hold(id, Part::End, from, true);
            }
            Touch::Drag(to) => self.drag_label(pane, to),
            Touch::Drop => return self.drop_label(pane),
            Touch::Open(id) => {
                self.choose_label(id);
                return focus();
            }
            Touch::Aim(at) => self.labels.aim = Some((pane, at)),
            Touch::Leave => self.let_go(),
        }
        Task::none()
    }

    /// Adds a feature to a track of own features, and gives its end to the pointer.
    fn draw_feature(&mut self, pane: Pane, from: (f32, f32)) -> Task<Message> {
        let (track, task) = self.own_track(pane.track);
        if let (Some(session), Some(track)) = (&mut self.session, track) {
            let id = session.add_feature(pane, track, from.0, self.labels.hue);
            self.hold(id, Part::End, from, true);
            if let Some(held) = &mut self.labels.held {
                held.panel = pane.panel;
            }
        }
        task
    }

    /// Chooses a label and gives a part of it to the pointer.
    fn hold(&mut self, id: u64, part: Part, from: (f32, f32), new: bool) {
        let session = self.session.as_ref();
        let Some(mark) = session.and_then(|session| session.marks.get(id)).cloned() else {
            return;
        };
        // The panel shows one choice, which is a region, an own feature or a label.
        if let Some(sidebar) = &mut self.sidebar {
            let listed = matches!(mark.place, Place::Range | Place::Feature { .. });
            sidebar.chosen = listed.then_some(id);
            sidebar.editing = None;
        }
        self.labels.chosen = Some(id);
        self.labels.hue = mark.hue;
        self.labels.held = Some(Held {
            part,
            from,
            mark,
            new,
            moved: false,
            panel: 0,
        });
    }

    /// Chooses a label and shows the bar.
    fn choose_label(&mut self, id: u64) {
        self.let_go();
        self.hold(id, Part::Whole, (0.0, 0.0), false);
        self.labels.held = None;
        self.labels.shown = true;
    }

    fn drag_label(&mut self, pane: Pane, to: (f32, f32)) {
        let (Some(session), Some(held)) = (&mut self.session, &mut self.labels.held) else {
            return;
        };
        let from = held.from;
        held.moved |= (to.0 - from.0).hypot(to.1 - from.1) > SLOP;
        if held.moved {
            let (length, lane) = session.label_lane(pane);
            let moved = lane.moved(length, label(&held.mark), held.part, (from, to));
            let (span, place) = (moved.span, (moved.top, moved.form));
            session
                .marks
                .change(held.mark.id, |mark| put(mark, span, place));
        }
    }

    /// Releases what the pointer holds. The bar shows only now, because it moves the tracks down.
    fn drop_label(&mut self, pane: Pane) -> Task<Message> {
        let (Some(session), Some(held)) = (&mut self.session, self.labels.held.take()) else {
            return Task::none();
        };
        self.labels.shown = true;
        if !held.new {
            return Task::none();
        }
        self.labels.tool = None;
        if !held.moved {
            let (length, lane) = session.label_lane(pane);
            let sized = lane.sized(length, label(&held.mark));
            let (span, place) = (sized.span, (sized.top, sized.form));
            session
                .marks
                .change(held.mark.id, |mark| put(mark, span, place));
        }
        focus()
    }

    pub(super) fn label_bar(&self) -> Option<Element<'_, Message>> {
        let session = self.session.as_ref().filter(|session| !session.genome)?;
        if !self.labels.shown {
            return None;
        }
        let below = tooltip::Position::Bottom;
        let tools = Tool::ALL.map(|tool| {
            let look = if self.labels.tool == Some(tool) {
                style::chosen
            } else {
                style::ghost
            };
            let shape = container(icon::view(tool.icon(), ICON))
                .width(ICON)
                .height(ICON);
            let content = row![shape, text(tool.word()).size(11)]
                .spacing(4)
                .align_y(Alignment::Center);
            button(content)
                .padding([2, 7])
                .style(look)
                .on_press(Message::Label(Labeling::Tool(tool)))
                .into()
        });
        let paint = |hue| Message::Label(Labeling::Paint(hue));
        let squares = swatches("label-color", self.labels.hue, paint);
        let chosen = self.labels.chosen.and_then(|id| session.marks.get(id));
        let mut bar = row![Row::with_children(tools).spacing(2), squares]
            .spacing(8)
            .height(Length::Fill)
            .align_y(Alignment::Center);
        if let Some(mark) = chosen {
            let field = text_input("Text", &mark.name)
                .id(FIELD)
                .size(12)
                .padding([3, 8])
                .width(FIELD_WIDTH)
                .style(style::locus)
                .on_input(|text| Message::Label(Labeling::Text(text)))
                .on_submit(Message::Label(Labeling::Done));
            let remove = small(Icon::Trash, Message::Label(Labeling::Remove));
            bar = bar
                .push(Escape::new(field, Message::Label(Labeling::Done)))
                .push(chrome::tip(remove, "Remove", below))
                .push(space().width(Length::Fill));
        } else {
            let hint = self
                .labels
                .tool
                .map_or("Take a tool, or click a label to change it.", Tool::hint);
            let hint = text(hint).size(11).style(style::muted);
            bar = bar.push(hint.width(Length::Fill));
        }
        let close = small(Icon::Close, Message::Label(Labeling::Toggle));
        let bar = bar.push(chrome::tip(close, "Close (Escape)", below));
        Some(
            container(bar)
                .id("label-bar")
                .padding([0, 8])
                .height(BAR_HEIGHT)
                .into(),
        )
    }
}

impl Session {
    /// The rows of the labels in the panel that have the words of a search. A row has the text of
    /// the label, its track and its place.
    pub(super) fn label_rows<'a>(
        &'a self,
        query: &str,
        chosen: Option<u64>,
    ) -> Vec<Element<'a, Message>> {
        let row = |mark: &'a Mark| {
            let Mark { name, place, .. } = mark;
            let Place::Label { track, form, .. } = place else {
                return None;
            };
            let track = self.tracks.iter().find(|other| other.id == *track)?;
            let locus = self.region_text(mark.contig, mark.span);
            let words = if name.trim().is_empty() {
                word(*form)
            } else {
                name
            };
            has_words(mark, &format!("{words}\n{locus}\n{}", track.name), query)
                .then(|| label_row(mark, [words, &track.name], locus, chosen == Some(mark.id)))
        };
        self.marks.all().iter().filter_map(row).collect()
    }

    /// The lane of the labels in a panel, and the length of the contig there.
    pub(super) fn label_lane(&self, pane: Pane) -> (u64, Lane) {
        let (contig, viewport) = self.view(pane.panel);
        let lane = Lane {
            viewport,
            height: pane.height,
            size: self.drawing.labels.size,
            measure: crate::svg::width,
        };
        (self.reference.assembly.contigs()[contig].length, lane)
    }

    /// The labels of a track in a panel.
    fn labels_of(&self, pane: Pane) -> impl Iterator<Item = (u64, Label<'_>)> {
        let (contig, _) = self.view(pane.panel);
        let marks = self.marks.of_track(pane.track, contig);
        marks
            .filter(|mark| matches!(mark.place, Place::Label { .. }))
            .map(|mark| (mark.id, label(mark)))
    }

    /// The marks of the labels and the notes in a panel, for an image. The whole genome shows none
    /// of them.
    pub(super) fn label_marks(&self, pane: Pane) -> Vec<Primitive> {
        if self.genome || !self.figure.bands {
            return Vec::new();
        }
        let (_, lane) = self.label_lane(pane);
        let mut marks = self.note_marks(pane, true);
        marks.extend(lane.scene(self.labels_of(pane).map(|(_, label)| label)));
        marks
    }

    /// Adds a label at a place of a panel, and gives its ID.
    fn add_label(&mut self, pane: Pane, tool: Tool, at: (f32, f32), hue: Option<Hue>) -> u64 {
        let (contig, _) = self.view(pane.panel);
        let (length, lane) = self.label_lane(pane);
        let span = lane.base(length, at.0);
        let Some(form) = tool.form() else {
            let id = self.marks.add(contig, span, None);
            self.marks.change(id, |mark| mark.hue = hue);
            return id;
        };
        self.marks.insert(Mark {
            id: 0,
            name: FIRST_TEXT.to_owned(),
            contig,
            span,
            hue,
            note: String::new(),
            place: Place::Label {
                track: pane.track,
                top: at.1,
                form,
            },
        })
    }
}

/// The body of a track in a panel, with its notes and its labels over it.
pub(super) fn over<'a>(
    session: &'a Session,
    (pane, pen): (Pane, Pen),
    body: Element<'a, Message>,
) -> Element<'a, Message> {
    let (_, lane) = session.label_lane(pane);
    let touch = move |touch| Message::Label(Labeling::Touch(pane, touch));
    let labels = session.labels_of(pane).filter(|_| pen.shown).collect();
    let board = Board::new(lane, labels, touch)
        .chosen(pen.chosen)
        .armed(pen.armed);
    let mut layers = stack![container(body).height(pane.height)];
    let notes = if pen.shown {
        session.note_marks(pane, pen.image)
    } else {
        Vec::new()
    };
    if !notes.is_empty() {
        layers = layers.push(crate::scene::view(notes, pane.height));
    }
    layers.push(board).into()
}

/// The items of the menu of a track that add a label at the place of the menu.
pub(super) fn section() -> Section {
    let items = [
        ("Add a label here…", Tool::Text),
        ("Add an arrow here…", Tool::Arrow),
        ("Add a bracket here…", Tool::Bracket),
        ("Add a feature here…", Tool::Feature),
    ];
    let item = |(words, tool): (&str, Tool)| {
        let message = Message::Label(Labeling::Here(tool));
        (words.to_owned(), message)
    };
    Section::new("Annotate", items.map(item).into())
}

/// The word for a label without a text.
fn word(form: Form) -> &'static str {
    match form {
        Form::Text => Tool::Text.word(),
        Form::Arrow { .. } => Tool::Arrow.word(),
        Form::Bracket => Tool::Bracket.word(),
    }
}

/// A label in the list of the annotations. A click goes to it.
fn label_row<'a>(
    mark: &Mark,
    [words, track]: [&'a str; 2],
    locus: String,
    chosen: bool,
) -> Element<'a, Message> {
    let hue = mark.hue;
    let square = container(space())
        .width(SQUARE)
        .height(SQUARE)
        .style(move |theme| style::square(color(theme, hue)));
    // A long name of a file has no place between words to break.
    let whole = |words: &'a str, size| text(words).size(size).wrapping(Wrapping::WordOrGlyph);
    let first = row![square, whole(words, 12).width(Length::Fill)]
        .spacing(6)
        .align_y(Alignment::Center);
    let locus = text(locus).size(11).font(font::MONO).style(style::muted);
    let track = whole(track, 11).style(style::muted);
    let content = container(column![first, locus, track].spacing(1))
        .width(Length::Fill)
        .padding([4, 8])
        .style(move |theme| row_style(theme, chosen));
    mouse_area(content)
        .on_press(Message::Label(Labeling::Show(mark.id)))
        .interaction(mouse::Interaction::Pointer)
        .into()
}

/// Puts the pointer of the keyboard in the field for the text, with all of the text selected.
fn focus() -> Task<Message> {
    Task::batch([operation::focus(FIELD), operation::select_all(FIELD)])
}

/// The label of an annotation. A region moves as a bracket does.
fn label(mark: &Mark) -> Label<'_> {
    let (top, form) = match mark.place {
        Place::Label { top, form, .. } => (top, form),
        Place::Range | Place::Item { .. } | Place::Feature { .. } => (0.0, Form::Bracket),
    };
    Label {
        span: mark.span,
        text: &mark.name,
        hue: mark.hue,
        top,
        form,
    }
}

/// Gives an annotation another span. A label also gets its top and its form.
fn put(mark: &mut Mark, span: Region, place: (f32, Form)) {
    mark.span = span;
    if let Place::Label { top, form, .. } = &mut mark.place {
        (*top, *form) = place;
    }
}
