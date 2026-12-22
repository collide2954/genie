//! Tests of the window with the keys alone.

use iced::Size;
use iced::keyboard::{self, Key, Location, Modifiers, key};

use std::sync::Arc;

use crate::app::{Genie, Message, shortcut};
use crate::focus::stage::{Act, Stage};
use crate::scratch::Scratch;

/// A window with a track of two genes.
fn with_genes(name: &str) -> Genie {
    let scratch = Scratch::new(name);
    let mut genie = Genie::default();
    genie.settings.motion = false;
    let reference = scratch.reference(&[("chr1", &"ACGT".repeat(500))]);
    let _ = genie.update(Message::Opened(Ok(reference)));
    let _ = genie.update(Message::Resized(1_000.0));
    let genes = "chr1\t200\t400\tALPHA\nchr1\t1500\t1700\tBETA\n";
    let source = crate::track::open(scratch.file("genes.bed", genes)).unwrap();
    let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
    genie.load_now();
    genie
}

/// Pushes a key in the window, as somebody does while nothing has the focus.
fn push(genie: &mut Genie, named: key::Named) {
    push_with(genie, Key::Named(named), Modifiers::empty());
}

fn push_with(genie: &mut Genie, key: Key, modifiers: Modifiers) {
    let event = keyboard::Event::KeyPressed {
        modified_key: key.clone(),
        key,
        physical_key: key::Physical::Code(key::Code::Tab),
        location: Location::Standard,
        modifiers,
        text: None,
        repeat: false,
    };
    let _ = genie.update(shortcut(event).unwrap());
}

/// Tab gets to the name of a track, and Enter opens the menu of the track there. The arrow keys
/// then go through the items of the menu.
#[test]
fn the_keys_open_the_menu_of_a_track_and_push_its_items() {
    let mut genie = with_genes("reach-menu");
    let mut stage = Stage::new(Size::new(1_000.0, 700.0));
    let mut opened = None;
    for _ in 0..60 {
        let messages = stage.run(genie.view(), &[Act::Step(true)]);
        assert_eq!(messages.len(), 0, "a step of the focus changes nothing");
        // Enter on a part gives its message, and the test looks for the one of the menu.
        let messages = stage.run(genie.view(), &[Act::Enter]);
        if let Some(Message::TrackMenu(id, at)) = messages.first() {
            opened = Some((*id, *at));
            break;
        }
    }
    let (id, at) = opened.expect("Tab gets to the name of the track");
    assert!(at.y > 40.0, "the menu opens under the name, at {at:?}");
    let _ = genie.update(Message::TrackMenu(id, at));
    assert!(genie.has_menu());
    let messages = stage.run(genie.view(), &[Act::Step(true), Act::Enter]);
    assert_eq!(messages, [Message::TrackSettings(id)], "the first item");
    let messages = stage.run(genie.view(), &[Act::Step(false), Act::Enter]);
    assert_eq!(
        messages.len(),
        1,
        "the item before the first is the last one"
    );
    assert_ne!(messages, [Message::TrackSettings(id)]);
    push(&mut genie, key::Named::Escape);
    assert!(!genie.has_menu());
}

/// Ctrl+Enter opens the card of the feature in the center. The pointer does not need to be on the
/// track.
#[test]
fn a_key_opens_the_card_in_the_center() {
    let mut genie = with_genes("reach-card");
    assert!(genie.pointed.is_none());
    let _ = genie.update(Message::LocusEdited("chr1:201-400".to_owned()));
    let _ = genie.update(Message::LocusSubmitted);
    genie.load_now();
    let command = Modifiers::COMMAND;
    push_with(&mut genie, Key::Named(key::Named::Enter), command);
    let card = genie.pinned.as_ref().expect("a card is open");
    assert!(format!("{:?}", card.detail).contains("ALPHA"), "{card:?}");
    push(&mut genie, key::Named::Escape);
    assert!(genie.pinned.is_none());
    // Far from the genes, a message says that nothing is there.
    let _ = genie.update(Message::LocusEdited("chr1:801-1000".to_owned()));
    let _ = genie.update(Message::LocusSubmitted);
    genie.load_now();
    push_with(&mut genie, Key::Named(key::Named::Enter), command);
    assert!(genie.pinned.is_none() && genie.notice.is_some());
}
