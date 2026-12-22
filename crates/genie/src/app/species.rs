//! The list and the cards of the species of a multiple alignment. The list is a dialog with the
//! species that genie knows of the file, and the track shows a row for each picked species.

use genie_core::species::{APART, Comparison, GAP, NONE, Share};
use genie_core::{Counting, Region, Viewport, grouped};
use genie_render::card::strand;
use genie_render::features::Mode;
use genie_render::species as render;
use iced::widget::scrollable::{Direction, Scrollbar};
use iced::widget::{
    Column, center, column, container, opaque, operation, row, scrollable, space, text, text_input,
};
use iced::{Alignment, Element, Length, Task};

use crate::button::button;
use crate::card::{self, Detail};
use crate::icon::{self, Icon};
use crate::track::Track;
use crate::{font, style};

use super::{Genie, Message, Popup};

const FIELD: &str = "species-search";
const WIDTH: f32 = 480.0;
const LIST_HEIGHT: f32 = 360.0;
/// What the dialog says about its list.
const KNOWN: &str = "The list has the species of the parts of the file that genie read.";
const EMPTY: &str = "The list is empty until the track loads its data.";
const NO_ALIGNMENT: &str = "No alignment here";

#[derive(Debug, Clone, PartialEq)]
pub enum Picking {
    /// Opens the list for the species track with this ID.
    Open(u64),
    /// The words of the search of the dialog.
    Query(String),
    /// Picks the species with this name in the file, or drops it.
    Tick(String),
    /// Picks all species that the search finds.
    All,
    /// Drops all species that the search finds.
    Clear,
    /// Goes back to the well-known species of the file.
    Usual,
    /// Shows the picked species in the track.
    Show,
}

/// The dialog of the species of a track, with the picks and the search.
#[derive(Debug)]
pub(super) struct SpeciesDialog {
    track: u64,
    picked: Vec<String>,
    query: String,
}

impl SpeciesDialog {
    /// The species of the track that the search finds. Each has its name in the file and its name
    /// for people.
    fn found<'a>(&self, track: &'a Track) -> Vec<(&'a str, &'a str)> {
        let query = self.query.trim().to_lowercase();
        let finds = |words: &str| words.to_lowercase().contains(&query);
        let known = track.species.known();
        known
            .filter(|(name, label)| finds(name) || finds(label))
            .collect()
    }

    /// True when the picks are these species, in any order.
    fn picks(&self, names: &[String]) -> bool {
        names.len() == self.picked.len() && names.iter().all(|name| self.picked.contains(name))
    }
}

impl Genie {
    pub(super) fn picking(&mut self, picking: Picking) -> Task<Message> {
        if let Picking::Open(id) = picking {
            return self.open_species(id);
        }
        let Some(mut dialog) = self.species_dialog.take() else {
            return Task::none();
        };
        let track = self.session.as_mut().and_then(|session| {
            let mut tracks = session.tracks.iter_mut();
            tracks.find(|track| track.id == dialog.track)
        });
        let Some(track) = track else {
            return Task::none();
        };
        match picking {
            Picking::Open(_) => {}
            Picking::Query(query) => dialog.query = query,
            Picking::Tick(name) => match dialog.picked.iter().position(|known| *known == name) {
                Some(at) => {
                    dialog.picked.remove(at);
                }
                None => dialog.picked.push(name),
            },
            Picking::All => {
                for (name, _) in dialog.found(track) {
                    if !dialog.picked.iter().any(|known| known == name) {
                        dialog.picked.push(name.to_owned());
                    }
                }
            }
            Picking::Clear => {
                let found = dialog.found(track);
                let drops = |name: &String| found.iter().any(|(known, _)| known == name);
                dialog.picked.retain(|name| !drops(name));
            }
            Picking::Usual => dialog.picked = track.species.usual(),
            Picking::Show => {
                if !dialog.picks(&track.species.showing()) {
                    let usual = dialog.picks(&track.species.usual());
                    track.species.pick((!usual).then_some(dialog.picked));
                }
                self.close_menus();
                return Task::none();
            }
        }
        self.species_dialog = Some(dialog);
        Task::none()
    }

    /// Opens the list of the species of a track, where the species that show are picked.
    fn open_species(&mut self, id: u64) -> Task<Message> {
        let track = self
            .session
            .as_ref()
            .and_then(|session| session.tracks.iter().find(|track| track.id == id))
            .filter(|track| track.source.has_species());
        let Some(track) = track else {
            return Task::none();
        };
        let dialog = SpeciesDialog {
            track: id,
            picked: track.species.showing(),
            query: String::new(),
        };
        self.close_menus();
        self.species_dialog = Some(dialog);
        self.popup = Some(Popup::Species);
        operation::focus(FIELD)
    }

    pub(super) fn species_dialog_view(&self) -> Option<Element<'_, Message>> {
        if self.popup != Some(Popup::Species) {
            return None;
        }
        let dialog = self.species_dialog.as_ref()?;
        let tracks = &self.session.as_ref()?.tracks;
        let track = tracks.iter().find(|track| track.id == dialog.track)?;
        let close = button(icon::view(Icon::Close, 10.0))
            .width(20)
            .height(20)
            .padding(0)
            .style(style::ghost)
            .on_press(Message::MenuDismissed);
        let heading = row![
            text(format!("Species of {}", track.name))
                .font(font::UI_STRONG)
                .size(13),
            space::horizontal(),
            close
        ]
        .align_y(Alignment::Center);
        let field = text_input("Find a species", &dialog.query)
            .id(FIELD)
            .size(12)
            .padding([3, 8])
            .style(style::locus)
            .on_input(|query| Message::Species(Picking::Query(query)));
        let choice = |words, picking| {
            button(text(words).size(12))
                .padding([3, 8])
                .style(style::ghost)
                .on_press(Message::Species(picking))
        };
        let choices = row![
            choice("All", Picking::All),
            choice("None", Picking::Clear),
            choice("Well-known", Picking::Usual)
        ]
        .spacing(2);
        let list = scrollable(species_rows(dialog, track))
            .direction(Direction::Vertical(
                Scrollbar::new().width(6).scroller_width(6).margin(0),
            ))
            .style(style::scrollbar)
            .height(Length::Shrink);
        let count = track.species.known().count();
        let picked = match dialog.picked.len() {
            0 => "With no pick, the well-known species show.".to_owned(),
            picks => format!("{picks} of {count} species picked"),
        };
        let show = button(text("Show").size(12))
            .padding([4, 12])
            .style(style::primary)
            .on_press(Message::Species(Picking::Show));
        let actions = row![
            text(picked).size(11).style(style::muted),
            space::horizontal(),
            show
        ]
        .align_y(Alignment::Center);
        let note = if count == 0 { EMPTY } else { KNOWN };
        let body = column![
            heading,
            field,
            choices,
            container(list).max_height(LIST_HEIGHT),
            text(note).size(11).style(style::muted),
            actions
        ]
        .spacing(10);
        let card = container(body)
            .id("species-dialog")
            .width(Length::Fill)
            .max_width(WIDTH)
            .padding(16)
            .style(style::menu);
        Some(center(opaque(card)).width(Length::Fill).into())
    }
}

/// The rows of the species that the search finds, with picked ones in the color of a choice. A row
/// has the name for people and the name in the file.
fn species_rows(dialog: &SpeciesDialog, track: &Track) -> Column<'static, Message> {
    let mut rows = Column::new().spacing(1);
    for (name, label) in dialog.found(track) {
        let mut content = row![
            text(label.to_owned())
                .size(12)
                .wrapping(text::Wrapping::None)
        ];
        if label != name {
            content = content.push(space::horizontal()).push(
                text(name.to_owned())
                    .size(11)
                    .style(style::muted)
                    .wrapping(text::Wrapping::None),
            );
        }
        let style = if dialog.picked.iter().any(|picked| picked == name) {
            style::chosen
        } else {
            style::ghost
        };
        rows = rows.push(
            button(content.spacing(8).align_y(Alignment::Center))
                .width(Length::Fill)
                .padding([2, 8])
                .clip(true)
                .style(style)
                .on_press(Message::Species(Picking::Tick(name.to_owned()))),
        );
    }
    rows
}

/// The card of a species at a point of its track. It tells what the species has there, and how
/// much of the view aligns.
pub(super) fn detail(
    track: &Track,
    found: &Comparison,
    (viewport, mode): (Viewport, Mode),
    (x, y): (f32, f32),
    counting: Counting,
) -> Option<Detail> {
    let rows = track.species.rows(found);
    let (row, span) = render::hit(viewport, rows.len(), mode, (x, y))?;
    let (name, label) = track.species.at(row)?;
    let title = if label.contains(name) || label == name.replace('_', " ") {
        label.to_owned()
    } else {
        format!("{label} ({name})")
    };
    let single = found.step == 1 && viewport.scale() <= 1.0;
    let mut lines = match rows[row].lane {
        Some(lane) if single => base_lines(found, lane, span.start(), counting),
        Some(lane) => vec![part_line(found.share(lane, span))],
        None => vec![NO_ALIGNMENT.to_owned()],
    };
    if let Some(lane) = rows[row].lane {
        if single {
            let insertions = &found.lanes[lane].insertions;
            let inserted = genie_render::alignments::insertion_hit(viewport, insertions, x);
            let words = |(position, length)| card::insertion_words(position, length, counting);
            lines.extend(inserted.map(words));
        }
        lines.extend(view_lines(found, lane, viewport.visible()));
    }
    let span = if single {
        span
    } else {
        found.counted(span).unwrap_or(span)
    };
    Some(Detail::Species {
        name: title,
        span,
        lines,
    })
}

/// What a species has on a base of the reference, with the place of that base in the species.
fn base_lines(found: &Comparison, lane: usize, position: u64, counting: Counting) -> Vec<String> {
    let cell = found.cell(lane, position);
    let place = found.place(lane, position);
    match cell {
        NONE => return vec![NO_ALIGNMENT.to_owned()],
        GAP => return vec!["Gap, where the species has no base".to_owned()],
        APART => {
            return vec![place.map_or_else(
                || "Bases that do not align".to_owned(),
                |(piece, _)| {
                    format!(
                        "{} bases of {} that do not align",
                        grouped(piece.size),
                        piece.contig
                    )
                },
            )];
        }
        _ => {}
    }
    let base = position
        .checked_sub(found.region.start())
        .and_then(|place| found.reference.get(place as usize));
    let letter = |byte: u8| char::from(byte.to_ascii_uppercase());
    let same = found.same(lane, position);
    let mut lines = vec![match base {
        Some(&base) if !same => format!("{}, with {} in the reference", letter(cell), letter(base)),
        _ => format!("{}, the same as the reference", letter(cell)),
    }];
    if let Some((piece, Some(base))) = place {
        let place = format!("{}:{}", piece.contig, counting.place(base));
        let strand = strand(piece.strand).map_or_else(String::new, |words| format!(" · {words}"));
        lines.push(format!("{place}{strand}"));
    }
    lines
}

/// The counts of the bases of the reference at the pointer in a wide view.
fn part_line(share: Share) -> String {
    let whole = share.aligned + share.gaps;
    if whole == 0 {
        return NO_ALIGNMENT.to_owned();
    }
    format!(
        "{} of {} bases align · {} are the same",
        grouped(u64::from(share.aligned)),
        grouped(u64::from(whole)),
        grouped(u64::from(share.same))
    )
}

/// How much of the view aligns with a species, and how much of that is the same.
fn view_lines(found: &Comparison, lane: usize, visible: Region) -> Vec<String> {
    let share = found.share(lane, visible);
    let whole = found.counted(visible).map_or(0, Region::len);
    if share.aligned == 0 {
        return vec!["No base in the view aligns".to_owned()];
    }
    let aligned = u64::from(share.aligned);
    vec![
        format!("{} of the view aligns", percent(aligned, whole)),
        format!(
            "{} of the aligned bases are the same",
            percent(u64::from(share.same), aligned)
        ),
    ]
}

/// A part of a whole as a percentage with one decimal. Only the whole gives 100, and only nothing
/// gives 0.
fn percent(part: u64, whole: u64) -> String {
    if part >= whole || part == 0 {
        return if part == 0 { "0 %" } else { "100 %" }.to_owned();
    }
    let tenths = ((part * 1_000 + whole / 2) / whole).clamp(1, 999);
    format!("{}.{} %", tenths / 10, tenths % 10)
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use iced::Point;
    use iced_test::simulator;

    use super::{Picking, percent};
    use crate::app::{Genie, Message, Paletting};
    use crate::card::plain;
    use crate::saved::Saved;
    use crate::scene::Pointer;
    use crate::scratch::Scratch;
    use crate::shortcuts::Command;

    /// Three species on 20 bases of chr1 from base 101. The mouse has a G less, two gaps and an
    /// insertion of 12 bases, and the chicken has 9 bases that do not align.
    const MAF: &str = "a\n\
        s hg38.chr1    100 20 + 1000 ACGTACGTACGT------------ACGTACGT\n\
        s panTro6.chr1 200 20 + 900  ACGTACGTACGT------------ACGTACGT\n\
        s mm39.chr4    40  30 - 500  ACCTACG--CGTAAAAAAAAAAAAACGTACGT\n\
        e galGal6.chr2 5   9  + 700  I\n";

    /// A genie with the species track on a reference of 1,000 bases.
    fn genie(name: &str) -> (Scratch, Genie) {
        let scratch = Scratch::new(name);
        let fasta = scratch.file("ref.fa", format!(">chr1\n{}\n", "ACGT".repeat(250)));
        let reference = crate::reference::open(fasta, None, &mut |_| {}).unwrap();
        let mut genie = Genie::default();
        let _ = genie.update(Message::Opened(Ok(Arc::new(reference))));
        open(&mut genie, &scratch);
        (scratch, genie)
    }

    fn open(genie: &mut Genie, scratch: &Scratch) {
        let source = crate::track::open(scratch.file("small.maf", MAF)).unwrap();
        let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
    }

    fn shows(genie: &Genie, words: &str) -> bool {
        simulator(genie.view()).find(words).is_ok()
    }

    fn pick(genie: &mut Genie, picking: Picking) {
        let _ = genie.update(Message::Species(picking));
    }

    fn showing(genie: &Genie) -> Vec<String> {
        genie.session.as_ref().unwrap().tracks[0].species.showing()
    }

    #[test]
    fn the_list_picks_the_species_of_the_track() {
        let (_scratch, mut genie) = genie("species-dialog");
        pick(&mut genie, Picking::Open(0));
        assert!(shows(
            &genie,
            "The list is empty until the track loads its data."
        ));
        genie.load_now();
        pick(&mut genie, Picking::Open(0));
        for words in [
            "Species of small.maf",
            "Chimp",
            "panTro6",
            "Mouse",
            "Chicken",
            "3 of 3 species picked",
        ] {
            assert!(shows(&genie, words), "{words}");
        }
        pick(&mut genie, Picking::Tick("mm39".to_owned()));
        assert!(shows(&genie, "2 of 3 species picked"));
        pick(&mut genie, Picking::Show);
        assert!(!shows(&genie, "Species of small.maf"));
        assert_eq!(showing(&genie), ["panTro6", "galGal6"]);
        // The picks are a step to undo.
        let _ = genie.update(Message::Command(Command::Undo));
        assert_eq!(showing(&genie), ["panTro6", "mm39", "galGal6"]);
        let _ = genie.update(Message::Command(Command::Redo));
        assert_eq!(showing(&genie), ["panTro6", "galGal6"]);
        // Only the species that the search finds get or lose their pick.
        pick(&mut genie, Picking::Open(0));
        pick(&mut genie, Picking::Query("mou".to_owned()));
        assert!(!shows(&genie, "Chicken"));
        pick(&mut genie, Picking::All);
        assert!(shows(&genie, "3 of 3 species picked"));
        pick(&mut genie, Picking::Clear);
        pick(&mut genie, Picking::Query(String::new()));
        assert!(shows(&genie, "2 of 3 species picked"));
        pick(&mut genie, Picking::Clear);
        assert!(shows(&genie, "With no pick, the well-known species show."));
        pick(&mut genie, Picking::Show);
        assert_eq!(showing(&genie), ["panTro6", "mm39", "galGal6"]);
    }

    /// The same species as before are no pick, so species of later data still come.
    #[test]
    fn the_usual_species_are_no_picks() {
        let (_scratch, mut genie) = genie("species-usual");
        genie.load_now();
        let picked = |genie: &Genie| {
            let track = &genie.session.as_ref().unwrap().tracks[0];
            track.species.picked().map(<[String]>::to_vec)
        };
        pick(&mut genie, Picking::Open(0));
        pick(&mut genie, Picking::Show);
        assert_eq!(picked(&genie), None);
        pick(&mut genie, Picking::Open(0));
        pick(&mut genie, Picking::Tick("panTro6".to_owned()));
        pick(&mut genie, Picking::Show);
        assert_eq!(picked(&genie).unwrap(), ["mm39", "galGal6"]);
        pick(&mut genie, Picking::Open(0));
        pick(&mut genie, Picking::Usual);
        pick(&mut genie, Picking::Show);
        assert_eq!(picked(&genie), None);
    }

    #[test]
    fn the_track_menu_and_the_palette_open_the_list() {
        let (_scratch, mut genie) = genie("species-menu");
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 100.0)));
        let mut ui = simulator(genie.view());
        ui.click("Species…").unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        let open = Message::Species(Picking::Open(0));
        assert!(messages.contains(&open), "{messages:?}");
        let _ = genie.update(Message::Command(Command::Palette));
        let _ = genie.update(Message::Palette(Paletting::Query("species".to_owned())));
        assert!(shows(&genie, "Choose the species…"));
    }

    #[test]
    fn sessions_keep_the_picked_species() {
        let (scratch, mut first) = genie("species-session");
        first.load_now();
        let base = scratch.file("view.genie", "");
        let folder = base.parent().unwrap();
        assert!(!first.saved().unwrap().text(folder).contains("species ="));
        pick(&mut first, Picking::Open(0));
        pick(&mut first, Picking::Tick("panTro6".to_owned()));
        pick(&mut first, Picking::Show);
        let text = first.saved().unwrap().text(folder);
        assert!(text.contains("species = mm39 galGal6"), "{text}");
        let reference = Arc::clone(&first.session.as_ref().unwrap().reference);
        let mut again = Genie::default();
        let _ = again.restore(Saved::parse(&text, folder).unwrap());
        let _ = again.update(Message::Opened(Ok(reference)));
        open(&mut again, &scratch);
        assert_eq!(showing(&again), ["mm39", "galGal6"]);
        again.load_now();
        assert_eq!(showing(&again), ["mm39", "galGal6"]);
    }

    /// The text of the card at a place of the view of 1,000 bases and a row of 12 px.
    fn card(genie: &Genie, x: f32, row: u8) -> Vec<String> {
        let at = Point::new(x, f32::from(row) * 12.0 + 5.0);
        let pointer = Pointer { local: at, at };
        let Some(card) = genie.card(0, 0, pointer) else {
            return Vec::new();
        };
        plain(&card, genie_core::Counting::One)
            .lines()
            .map(str::to_owned)
            .collect()
    }

    #[test]
    fn cards_tell_what_a_species_has() {
        let (_scratch, mut genie) = genie("species-card");
        genie.load_now();
        assert_eq!(
            card(&genie, 102.5, 0),
            [
                "Chimp (panTro6)",
                "chr1:103-103",
                "G, the same as the reference",
                "chr1:203 · forward strand",
                "2.0 % of the view aligns",
                "100 % of the aligned bases are the same",
            ]
        );
        assert_eq!(
            card(&genie, 102.5, 1),
            [
                "Mouse (mm39)",
                "chr1:103-103",
                "C, with G in the reference",
                "chr4:458 · reverse strand",
                "1.8 % of the view aligns",
                "94.4 % of the aligned bases are the same",
            ]
        );
        assert_eq!(
            card(&genie, 107.5, 1)[2],
            "Gap, where the species has no base"
        );
        let inserted = card(&genie, 112.0, 1);
        let words = "Insertion of 12 bp after base 112".to_owned();
        assert!(inserted.contains(&words), "{inserted:?}");
        assert_eq!(
            card(&genie, 105.5, 2)[1..],
            [
                "chr1:106-106",
                "9 bases of chr2 that do not align",
                "No base in the view aligns",
            ]
        );
        assert_eq!(card(&genie, 500.0, 0)[2], "No alignment here");
        assert_eq!(card(&genie, 500.0, 3), [] as [&str; 0]);
    }

    /// In a wide view, a card counts the bases under the pointer.
    #[test]
    fn cards_of_wide_views_count_the_bases() {
        let (_scratch, mut genie) = genie("species-wide-card");
        let _ = genie.update(Message::Resized(250.0));
        let _ = genie.update(Message::Zoom(0, 0.25, 0.0));
        genie.load_now();
        assert_eq!(
            card(&genie, 26.5, 1),
            [
                "Mouse (mm39)",
                "chr1:103-110",
                "6 of 8 bases align · 5 are the same",
                "1.8 % of the view aligns",
                "94.4 % of the aligned bases are the same",
            ]
        );
        assert_eq!(card(&genie, 200.0, 1)[2], "No alignment here");
    }

    #[test]
    fn percentages_are_100_or_0_only_for_all_or_nothing() {
        assert_eq!(percent(0, 10), "0 %");
        assert_eq!(percent(10, 10), "100 %");
        assert_eq!(percent(9_999, 10_000), "99.9 %");
        assert_eq!(percent(1, 10_000), "0.1 %");
        assert_eq!(percent(17, 18), "94.4 %");
        assert_eq!(percent(1, 4), "25.0 %");
    }
}
