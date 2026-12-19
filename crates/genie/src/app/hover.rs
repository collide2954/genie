//! The card of what is under the pointer. The settings turn it off, or give the time that the
//! pointer stays on something before its card shows.

use std::time::Duration;

use iced::Task;

use crate::card::Card;
use crate::timer;

use super::{Genie, Message};

/// A card that waits for its time.
#[derive(Debug)]
pub(super) struct Coming {
    card: Card,
    panel: usize,
    /// The number of the wait. A newer wait has a larger number.
    number: u64,
}

fn is_same(one: &Card, other: &Card) -> bool {
    one.track == other.track && one.contig == other.contig && one.detail == other.detail
}

impl Genie {
    /// Shows the card of what is under the pointer in a panel, at once or after the delay. A card
    /// that shows follows the pointer.
    pub(super) fn point_at(&mut self, panel: usize, card: Option<Card>) -> Task<Message> {
        let show = self.settings.show;
        let Some(card) = card.filter(|_| show.cards && self.sweep.is_none()) else {
            self.drop_hover();
            return Task::none();
        };
        let known = |shown: &Card| is_same(shown, &card);
        if show.delay == 0 || self.hover.as_ref().is_some_and(known) {
            self.coming = None;
            self.hover = Some(card);
            return self.find_effects(panel, false);
        }
        self.hover = None;
        if let Some(coming) = &mut self.coming
            && is_same(&coming.card, &card)
        {
            coming.card = card;
            return Task::none();
        }
        self.waits += 1;
        let number = self.waits;
        self.coming = Some(Coming {
            card,
            panel,
            number,
        });
        let delay = Duration::from_millis(u64::from(show.delay));
        Task::perform(timer::sleep(delay), move |()| Message::CardDue(number))
    }

    /// Shows the card that waited, when the pointer is still on the same thing.
    pub(super) fn card_due(&mut self, number: u64) -> Task<Message> {
        let Some(coming) = self.coming.take_if(|coming| coming.number == number) else {
            return Task::none();
        };
        self.hover = Some(coming.card);
        self.find_effects(coming.panel, false)
    }

    /// Takes the card under the pointer away, also when it waits for its time.
    pub(super) fn drop_hover(&mut self) {
        (self.hover, self.coming) = (None, None);
    }

    /// Takes the card under the pointer and the open card away.
    pub(super) fn drop_cards(&mut self) {
        self.drop_hover();
        self.pinned = None;
    }

    /// Takes the cards of a track away.
    pub(super) fn drop_cards_of(&mut self, track: u64) {
        self.hover.take_if(|card| card.track == track);
        self.coming.take_if(|coming| coming.card.track == track);
        self.pinned.take_if(|card| card.track == track);
    }
}
