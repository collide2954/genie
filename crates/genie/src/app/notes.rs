//! The notes on reads and variants. The open card has the field and the colors of its note. A dot
//! marks the read or the variant in its track, and an exported image has the text beside the dot.

use genie_core::{Item, Mark, Place, Region, Span};
use genie_render::features::Mode;
use genie_render::scene::Primitive;
use genie_render::{alignments, variants};
use iced::widget::text::Wrapping;
use iced::widget::{column, container, mouse_area, operation, row, space, text, text_input};
use iced::{Alignment, Element, Length, Task, mouse};

use crate::card::{self, Card, Detail, Noted};
use crate::escape::Escape;
use crate::track::Content;
use crate::{font, style};

use super::labels::Pane;
use super::regions::{SQUARE, color, has_words, note_part, row_style, swatches};
use super::view::{lanes_height, read_rows, strips};
use super::{Genie, Message, Owning, Regions, Session};

/// The field of the note in the open card.
const FIELD: &str = "card-note";

/// The read or the variant of a card, with its bases. None for a card of something else.
fn item(detail: &Detail) -> Option<(Item, Region)> {
    match detail {
        Detail::Read { read, .. } => {
            let span = Region::between(read.start, read.end());
            Some((Item::Read(read.name.clone()), span))
        }
        Detail::Variant { variant, .. } => Some((Item::of(variant), variant.span)),
        _ => None,
    }
}

impl Genie {
    /// Opens the field of the note of the open card.
    pub(super) fn write_note(&mut self) -> Task<Message> {
        let counting = self.settings.show.counting;
        let (Some(session), Some(card)) = (&mut self.session, &self.pinned) else {
            return Task::none();
        };
        let contig = session.reference.assembly.find(&card.contig);
        let (Some(contig), Some((item, span))) = (contig, item(&card.detail)) else {
            return Task::none();
        };
        if session.note_of(card).is_none() {
            session.marks.insert(Mark {
                id: 0,
                name: card::title(card, counting),
                contig,
                span,
                hue: None,
                note: String::new(),
                place: Place::Item {
                    track: card.track,
                    item,
                },
            });
        }
        operation::focus(FIELD)
    }

    /// What a card shows of its note. The open card has the field and the colors.
    pub(super) fn noted(&self, card: &Card, open: bool) -> Noted<'_> {
        let session = self.session.as_ref();
        if let Some(mark) = session.and_then(|session| session.own_of(card)) {
            return if open {
                self.own_editor(mark)
            } else {
                Noted::Nothing
            };
        }
        match session.and_then(|session| session.note_of(card)) {
            Some(mark) if open => Noted::Field(field(mark)),
            Some(mark) if mark.shows() => Noted::Text(&mark.note),
            _ if open && matches!(card.detail, Detail::Feature(_)) => Noted::Copy,
            _ => Noted::Nothing,
        }
    }
}

impl Session {
    /// The note of the read or of the variant of a card, also before it has a text.
    pub(super) fn note_of(&self, card: &Card) -> Option<&Mark> {
        let (item, span) = item(&card.detail)?;
        let contig = self.reference.assembly.find(&card.contig)?;
        self.marks.of_item(card.track, (contig, span), &item)
    }

    /// The rows of the notes in the panel that have the words of a search. The chosen note stays in
    /// the list without a text, so that somebody can write another one.
    pub(super) fn note_rows<'a>(
        &'a self,
        query: &str,
        chosen: Option<u64>,
    ) -> Vec<Element<'a, Message>> {
        let row = |mark: &'a Mark| {
            let Place::Item { track, .. } = &mark.place else {
                return None;
            };
            let chosen = chosen == Some(mark.id);
            let track = self.tracks.iter().find(|other| other.id == *track)?;
            let place = self.region_text(mark.contig, mark.span);
            let found = has_words(mark, &format!("{place}\n{}", track.name), query);
            (found && (chosen || mark.shows()))
                .then(|| note_row(mark, track.name.clone(), place, chosen))
        };
        self.marks.all().iter().filter_map(row).collect()
    }

    /// The dots of the notes of a track in a panel. In an image, each dot has the text of its note
    /// beside it.
    pub(super) fn note_marks(&self, pane: Pane, image: bool) -> Vec<Primitive> {
        let (contig, _) = self.view(pane.panel);
        let notes = self.marks.of_track(pane.track, contig);
        let mut notes = notes.filter(|mark| mark.shows()).peekable();
        let mut marks = Vec::new();
        if notes.peek().is_none() {
            return marks;
        }
        let (_, lane) = self.label_lane(pane);
        for mark in notes {
            if let Some(at) = self.note_at(pane, mark, image) {
                lane.note(at, mark.hue, image.then_some(mark.note.trim()), &mut marks);
            }
        }
        marks
    }

    /// The place of the dot of a note in a panel. None when the panel does not draw the item.
    fn note_at(&self, pane: Pane, mark: &Mark, image: bool) -> Option<(f32, f32)> {
        let Place::Item { item, .. } = &mark.place else {
            return None;
        };
        let track = self.tracks.iter().find(|track| track.id == pane.track)?;
        let (contig, viewport) = self.view(pane.panel);
        let visible = viewport.visible();
        if mark.span.start() > visible.end() || mark.span.end() < visible.start() {
            return None;
        }
        match (&track.slot(pane.panel).data(contig)?.content, item) {
            (Content::Reads(pile), Item::Read(name)) => {
                let plot = &track.plot;
                let cells = plot.cells && pile.cells.is_some();
                let (mode, sizes) = (track.mode_at(pane.panel, contig), self.drawing.reads);
                if plot.sashimi || plot.isoforms || cells || mode == Mode::Collapsed {
                    return None;
                }
                let (start, end) = (mark.span.start(), mark.span.end());
                let at = pile.reads.iter().position(|read| {
                    let own = &read.alignment;
                    own.start == start && own.name == *name && own.end() == end
                })?;
                let (rows, groups) = read_rows((track, pane.panel), pile, (visible, image));
                let (read, row) = (&pile.reads[at], *rows.get(at)?);
                let (x, y) = alignments::note_at(viewport, read, row, &groups, (mode, sizes))?;
                // The rows are under the coverage, the line of left-out reads, a space of one
                // pixel and the lanes.
                let above = sizes.coverage
                    + pile.left_height()
                    + 1.0
                    + lanes_height(track, pile)
                    + pile.arc_height();
                Some((x, y + above))
            }
            (Content::Variants(calls), Item::Variant(..)) => {
                let same = |span, variant| span == mark.span && Item::of(variant) == *item;
                let mut found = calls.variants.iter();
                let found = found.find(|variant| same(variant.span, *variant))?;
                let (x, y) = variants::note_at(viewport, found.span)?;
                let top = variants::breakend_height(&calls.variants) + strips(track);
                Some((x, y + top))
            }
            _ => None,
        }
    }
}

/// A note in the list of annotations, with its read or variant, place and track.
pub(super) fn note_row<'a>(
    mark: &'a Mark,
    track: String,
    place: String,
    chosen: bool,
) -> Element<'a, Message> {
    let (id, hue) = (mark.id, mark.hue);
    let square = container(space())
        .width(SQUARE)
        .height(SQUARE)
        .style(move |theme| style::square(color(theme, hue)));
    let name: Element<'a, Message> = if chosen && matches!(mark.place, Place::Feature { .. }) {
        let change = move |text| Message::Own(Owning::Name(id, text));
        super::own::field(("feature-name", "Name", &mark.name), change)
    } else {
        text(mark.name.as_str())
            .size(12)
            .width(Length::Fill)
            .wrapping(Wrapping::WordOrGlyph)
            .into()
    };
    let first = row![square, name].spacing(6).align_y(Alignment::Center);
    let track = text(track)
        .size(11)
        .style(style::muted)
        .wrapping(Wrapping::WordOrGlyph);
    let locus = text(place).size(11).font(font::MONO).style(style::muted);
    let lines = column![first, locus, track].push(note_part(mark, chosen));
    let content = container(lines.spacing(1))
        .width(Length::Fill)
        .padding([4, 8])
        .style(move |theme| row_style(theme, chosen));
    mouse_area(content)
        .on_press(Message::Regions(Regions::Choose(id)))
        .interaction(mouse::Interaction::Pointer)
        .into()
}

/// The view that shows an item in its middle. The zoom stays when the item is large enough to see
/// there. Else the item gets a third of the view, or less when it is shorter than 1,000 bases.
pub(super) fn around(view: u64, item: Region) -> Span {
    let length = item.len();
    if length <= view && view <= (100 * length).max(20_000) {
        return Span::Position(item.start() + length / 2);
    }
    let side = length.max(1_000);
    let start = item.start().saturating_sub(side);
    Span::Region(Region::between(start, item.end() + side))
}

/// The field and the colors of a note. Enter and Escape close the card.
fn field(mark: &Mark) -> Element<'_, Message> {
    let id = mark.id;
    let field = text_input("Note", &mark.note)
        .id(FIELD)
        .size(12)
        .padding([2, 6])
        .style(style::locus)
        .on_input(move |text| Message::Regions(Regions::Note(id, text)))
        .on_submit(Message::CardClosed);
    let paint = move |hue| Message::Regions(Regions::Paint(id, hue));
    column![
        Escape::new(field, Message::CardClosed),
        swatches("note-color", mark.hue, paint)
    ]
    .spacing(5)
    .padding([3, 0])
    .into()
}
