//! Tests of the graph lane of a variant track in the app.

use std::sync::Arc;

use iced::Point;

use super::{Genie, Message};
use crate::scene::Pointer;
use crate::scratch::Scratch;
use crate::track::graphs::tests::GRAPH;
use crate::track::{Change, open};

/// The segment of an allele in the graph lane has the card of its bubble.
#[test]
fn the_graph_lane_has_cards() {
    let scratch = Scratch::new("graph-card");
    let mut genie = Genie::default();
    genie.settings.motion = false;
    let reference = scratch.reference(&[("chr1", &"A".repeat(60))]);
    let _ = genie.update(Message::Opened(Ok(reference)));
    let _ = genie.update(Message::Resized(1_200.0));
    let source = Arc::new(open(scratch.file("genomes.gfa", GRAPH)).unwrap());
    let _ = genie.update(Message::TrackOpened(Ok(source)));
    genie.load_now();
    // The bubble is at 20 to 23 of 60 bases. The middle of its lowest allele is 52 under the sites.
    let shows = |genie: &mut Genie, x: f32| {
        let pointer = Pointer {
            local: Point::new(x, 12.0 + 52.0),
            at: Point::new(x, 200.0),
        };
        let _ = genie.update(Message::TrackHovered(0, 0, Some(pointer)));
        iced_test::simulator(genie.view()).find(">1>4").is_ok()
    };
    assert!(shows(&mut genie, 430.0));
    assert!(!shows(&mut genie, 700.0));
    let _ = genie.update(Message::TrackChanged(0, Change::Graph));
    assert!(!shows(&mut genie, 430.0));
}
