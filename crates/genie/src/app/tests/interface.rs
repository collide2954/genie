//! The rules for the interface that a program can measure. A part of the window does not move
//! when its content loads, all of a row is a button, the same bars show in the place of data that
//! loads, and one window shows at a time.

use iced::{Point, Size};
use iced_test::{selector, simulator};

use super::screens::{arrive, loading};
use super::{bounds_of, is_loading, opened, reference, shows, source, with_recent};
use crate::app::{Change, Genie, Lane, Message, Popup, assemblies};
use crate::saved::{Saved, SavedTrack};
use crate::shortcuts::Command;

fn text_top(genie: &Genie, text: &str) -> f32 {
    let mut ui = simulator(genie.view());
    ui.find(text).expect(text).bounds().y
}

#[test]
fn lanes_stay_in_their_places_when_their_data_arrives() {
    let lanes = ["sequence", "lane-0", "lane-1", "lane-2", "lane-3"];
    let mut genie = loading();
    let before = lanes.map(|id| bounds_of(&genie, id));
    assert!(is_loading(&genie));
    arrive(&mut genie);
    assert_eq!(lanes.map(|id| bounds_of(&genie, id)), before);
    assert!(!is_loading(&genie));
}

/// The lanes of reads have a part of the window, so a taller window has taller lanes.
#[test]
fn lanes_of_reads_grow_with_the_window() {
    let mut genie = loading();
    let _ = genie.update(Message::WindowResized(Size::new(1_000.0, 700.0)));
    let low = bounds_of(&genie, "lane-1").height;
    let _ = genie.update(Message::WindowResized(Size::new(1_000.0, 1_200.0)));
    let high = bounds_of(&genie, "lane-1").height;
    assert!((high - low - 200.0).abs() < 1.0, "{low} {high}");
}

/// A session with four tracks. The third has a height that somebody set.
fn session() -> Saved {
    let mut saved = opened().saved().unwrap();
    let files = ["a.bed.gz", "b.bed.gz", "c.bed.gz", "d.bed.gz"];
    saved.locus = Some("chr1:1-500".to_owned());
    saved.tracks = files
        .iter()
        .map(|name| SavedTrack::plain(source(name).location.clone()))
        .collect();
    saved.tracks[2].height = Some(90.0);
    saved
}

/// The tracks of a session open in the order in which their files answer. Each one takes the
/// place that waits for it, from the moment the session starts to open.
#[test]
fn the_tracks_of_a_session_open_in_their_places() {
    let files = ["a.bed.gz", "b.bed.gz", "c.bed.gz", "d.bed.gz"];
    let mut genie = Genie::default();
    let _ = genie.restore(session());
    let places = |genie: &Genie| files.map(|name| text_top(genie, name));
    let before = places(&genie);
    assert!(is_loading(&genie));
    let _ = genie.update(Message::Opened(Ok(reference())));
    assert_eq!(places(&genie), before);
    for name in ["d.bed.gz", "b.bed.gz", "a.bed.gz", "c.bed.gz"] {
        let _ = genie.update(Message::TrackOpened(Ok(source(name))));
        assert_eq!(places(&genie), before, "after {name}");
    }
    assert!(genie.restoring.is_none());
}

/// A drag of a lane finds its place also while lanes of other files wait between the tracks.
#[test]
fn a_drag_counts_the_lanes_that_wait() {
    let mut genie = Genie::default();
    let _ = genie.restore(session());
    let _ = genie.update(Message::Opened(Ok(reference())));
    let _ = genie.update(Message::TrackOpened(Ok(source("a.bed.gz"))));
    let _ = genie.update(Message::TrackOpened(Ok(source("d.bed.gz"))));
    let (first, last) = (text_top(&genie, "a.bed.gz"), text_top(&genie, "d.bed.gz"));
    let _ = genie.update(Message::Lane(0, Lane::Moved(last - first - 40.0)));
    assert_eq!(genie.drop_target(), Some((0, 1)));
    let _ = genie.update(Message::Lane(0, Lane::Moved(last - first + 60.0)));
    assert_eq!(genie.drop_target(), Some((0, 2)));
}

/// A click at the empty end of a row of the start view does the same as a click on its words.
#[test]
fn the_rows_of_the_start_view_are_buttons_from_end_to_end() {
    let genie = with_recent(&["/data/hg38.2bit"]);
    for (words, reach) in [("Yeast", 230.0), ("hg38.2bit", 230.0), ("Skip", 130.0)] {
        let mut ui = simulator(genie.view());
        let place = ui.find(words).unwrap().bounds();
        ui.point_at(Point::new(place.x + reach, place.center_y()));
        let _ = ui.simulate(iced_test::simulator::click());
        let has_answer = ui.into_messages().any(|message| {
            matches!(
                message,
                Message::Genome(_) | Message::Reopen(_) | Message::Profile(_)
            )
        });
        assert!(has_answer, "{words}");
    }
}

/// The start view gives its place to the bars of the browser while a reference opens. A reference
/// that does not open brings the same start view back, with the error in the corner.
#[test]
fn an_error_does_not_move_the_start_view() {
    let mut genie = Genie::default();
    let before = text_top(&genie, "Genomes");
    let _ = genie.update(Message::Genome("hg38".to_owned()));
    assert!(is_loading(&genie));
    let _ = genie.update(Message::Opened(Err("The file is gone.".to_owned())));
    assert!(shows(&genie, "The file is gone."));
    assert_eq!(text_top(&genie, "Genomes").to_bits(), before.to_bits());
}

/// The look of the website, of the web viewer and of the reports has no line at the left side of
/// an item. A chosen item has a background.
#[test]
fn no_item_of_a_web_page_has_a_line_at_its_left() {
    let looks = [
        include_str!("../../../../../site/style.css"),
        include_str!("../../../../genie-web/js/genie.js"),
        crate::webpage::TABLE,
    ];
    for look in looks {
        for part in ["border-left", "border-inline-start", "border-width: 0 0 0"] {
            assert!(!look.contains(part), "{part}");
        }
    }
}

/// A click at the empty end of a row of the track list hides its track, as the eye does.
#[test]
fn the_rows_of_the_track_list_are_buttons_from_end_to_end() {
    let mut genie = loading();
    let _ = genie.update(Message::Command(Command::TrackList));
    let id = genie.session.as_ref().unwrap().tracks[0].id;
    let mut ui = simulator(genie.view());
    let row = ui.find(selector::id(format!("row-{id}"))).unwrap().bounds();
    ui.point_at(Point::new(row.x + row.width - 4.0, row.center_y()));
    let _ = ui.simulate(iced_test::simulator::click());
    let hides = Message::TrackChanged(id, Change::Visible(false));
    assert!(ui.into_messages().any(|message| message == hides));
}

/// Each window, menu and field takes the place of the one before it.
#[test]
fn one_window_shows_at_a_time() {
    let at = Point::new(200.0, 160.0);
    let opens = || {
        [
            Message::Command(Command::Settings),
            Message::Command(Command::Help),
            Message::Command(Command::Palette),
            Message::Command(Command::OpenUrl),
            Message::Command(Command::Export),
            Message::CatalogMenu,
            Message::Assemblies(assemblies::Assembling::Open),
            Message::TrackMenu(1, at),
            Message::SequenceMenu(at),
            Message::CopyMenu(None, at),
        ]
    };
    for first in opens() {
        for second in opens().into_iter().filter(|second| *second != first) {
            let mut genie = loading();
            let _ = genie.update(first.clone());
            let _ = genie.update(second.clone());
            let open = [
                genie.popup.is_some(),
                genie.address.is_some(),
                genie.menu.is_some(),
                genie.sequence_menu.is_some(),
                genie.copy_menu.is_some(),
            ];
            let count = open.into_iter().filter(|open| *open).count();
            assert_eq!(count, 1, "{first:?}, then {second:?}: {open:?}");
        }
    }
}

/// A normal state has no mark. The lists and the windows show words only for what is different,
/// such as a fault.
#[test]
fn no_mark_shows_for_a_normal_state() {
    let mut loaded = loading();
    arrive(&mut loaded);
    let _ = loaded.update(Message::Command(Command::TrackList));
    let marks = [
        "Added", "In use", "New", "Active", "Current", "Loaded", "Ready", "Done", "OK",
    ];
    let popups = [
        Popup::Catalog,
        Popup::Genomes,
        Popup::Settings,
        Popup::Export,
    ];
    let check = |genie: &mut Genie| {
        for popup in std::iter::once(None).chain(popups.map(Some)) {
            genie.popup = popup;
            for mark in marks {
                assert!(!shows(genie, mark), "{mark} in {popup:?}");
            }
        }
    };
    check(&mut with_recent(&["/data/hg38.2bit"]));
    check(&mut loaded);
}
