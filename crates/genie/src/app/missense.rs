//! The AlphaMissense scores in the open card of a variant. When the setting is on, genie reads the
//! score of each allele from the files of UCSC and keeps it.

use std::collections::HashMap;
use std::sync::Arc;

use iced::Task;

use super::gnomad::{ALLELES, Key, genome_of, variant_of};
use super::{Genie, Message};
use crate::card::{Card, Missense};
use crate::missense::{self, Scores};

/// The scores of the new bases of a variant.
pub type Answers = Vec<(char, Result<Option<f64>, String>)>;

#[derive(Debug, Clone, PartialEq)]
pub enum Missensing {
    /// Turns the setting on, and reads the scores of the variant of the open card.
    TurnOn,
    /// The scores of the variant of a question, with the number of the question.
    Answered(u64, Answers),
}

/// The AlphaMissense part of the open card, with its variant and the folder of the scores. It
/// also has the alleles with their new bases, and what the part shows.
#[derive(Debug, Clone)]
struct Shown {
    key: Key,
    folder: &'static str,
    alleles: Vec<(String, char)>,
    part: Missense,
}

/// The scores that genie has, and the AlphaMissense part of the open card.
#[derive(Debug, Default)]
pub(super) struct Lookups {
    /// The files of the last genome.
    files: Option<(&'static str, Arc<Scores>)>,
    /// The score of each change, by its place in the files of a genome and its new base.
    answers: HashMap<(&'static str, String, u64, char), Option<f64>>,
    /// The number of the last question.
    asked: u64,
    shown: Option<Shown>,
}

impl Lookups {
    /// The AlphaMissense part of an open card, when the card shows the variant of the last
    /// question.
    pub(super) fn part(&self, card: &Card) -> Option<&Missense> {
        let (key, _) = variant_of(card)?;
        self.shown
            .as_ref()
            .filter(|shown| shown.key == key)
            .map(|shown| &shown.part)
    }

    fn answer(&self, shown: &Shown, base: char) -> Option<&Option<f64>> {
        let (contig, position, _) = &shown.key;
        self.answers
            .get(&(shown.folder, contig.clone(), *position, base))
    }

    /// The part of a card from the scores that genie has, or nothing when one is missing.
    fn found(&self, shown: &Shown) -> Option<Missense> {
        let several = shown.alleles.len() > 1;
        let lines: Option<Vec<String>> = shown
            .alleles
            .iter()
            .map(|(allele, base)| {
                let name = if several {
                    format!("{} {allele}", missense::NAME)
                } else {
                    missense::NAME.to_owned()
                };
                Some(missense::line(&name, *self.answer(shown, *base)?))
            })
            .collect();
        lines.map(Missense::Found)
    }

    /// The files of a folder. genie keeps the ones of the last genome open.
    fn files(&mut self, folder: &'static str) -> Arc<Scores> {
        match &self.files {
            Some((open, scores)) if *open == folder => Arc::clone(scores),
            _ => {
                let scores = Arc::new(Scores::new(folder));
                self.files = Some((folder, Arc::clone(&scores)));
                scores
            }
        }
    }
}

impl Genie {
    pub(super) fn missensing(&mut self, missensing: Missensing) -> Task<Message> {
        match missensing {
            Missensing::TurnOn => {
                self.settings.missense = true;
                Task::batch([self.save_settings(), self.ask_services()])
            }
            Missensing::Answered(number, answers) => {
                self.missense_answered(number, answers);
                Task::none()
            }
        }
    }

    /// Reads the scores of the variant of the open card. The variant must change one base of a
    /// genome with scores, and the setting must be on. With the setting off, the card shows a
    /// button that turns it on.
    pub(super) fn ask_missense(&mut self) -> Task<Message> {
        let lookups = &mut self.missense;
        lookups.shown = None;
        let (Some(card), Some(session)) = (&self.pinned, &self.session) else {
            return Task::none();
        };
        let folder = genome_of(&session.reference).and_then(missense::folder);
        let (Some((key, variant)), Some(folder)) = (variant_of(card), folder) else {
            return Task::none();
        };
        let alleles: Vec<(String, char)> = variant
            .alternates
            .iter()
            .take(ALLELES)
            .filter_map(|allele| {
                let base = missense::new_base(&variant.reference, allele)?;
                Some((allele.clone(), base))
            })
            .collect();
        if alleles.is_empty() {
            return Task::none();
        }
        let mut shown = Shown {
            key,
            folder,
            alleles,
            part: Missense::Off,
        };
        if !self.settings.missense {
            lookups.shown = Some(shown);
            return Task::none();
        }
        if let Some(found) = lookups.found(&shown) {
            shown.part = found;
            lookups.shown = Some(shown);
            return Task::none();
        }
        lookups.asked += 1;
        let number = lookups.asked;
        let missing: Vec<char> = shown
            .alleles
            .iter()
            .map(|(_, base)| *base)
            .filter(|base| lookups.answer(&shown, *base).is_none())
            .collect();
        let (contig, position, _) = shown.key.clone();
        shown.part = Missense::Asking;
        lookups.shown = Some(shown);
        let scores = lookups.files(folder);
        Task::perform(
            async move {
                missing
                    .into_iter()
                    .map(|base| (base, scores.score(&contig, position, base)))
                    .collect()
            },
            move |answers| Message::Missense(Missensing::Answered(number, answers)),
        )
    }

    fn missense_answered(&mut self, number: u64, answers: Answers) {
        let lookups = &mut self.missense;
        // The scores of an older question belong to a variant that no card shows any more.
        if number != lookups.asked {
            return;
        }
        let Some(mut shown) = lookups.shown.take() else {
            return;
        };
        let mut failure = None;
        for (base, answer) in answers {
            match answer {
                Ok(score) => {
                    let (contig, position, _) = &shown.key;
                    let change = (shown.folder, contig.clone(), *position, base);
                    lookups.answers.insert(change, score);
                }
                Err(reason) => {
                    failure.get_or_insert(reason);
                }
            }
        }
        shown.part = match failure {
            Some(reason) => Missense::Failed(reason),
            None => lookups
                .found(&shown)
                .unwrap_or_else(|| Missense::Failed("UCSC gave no score.".to_owned())),
        };
        lookups.shown = Some(shown);
    }
}

#[cfg(test)]
mod tests {
    use iced_test::simulator;

    use super::super::gnomad::tests::{genie, pin};
    use super::Missensing;
    use crate::app::{Genie, Message};

    const GRCH38: u64 = 248_956_422;

    fn shows(genie: &Genie, words: &str) -> bool {
        simulator(genie.view()).find(words).is_ok()
    }

    fn open(genie: &mut Genie, alternates: &[&str]) {
        pin(genie, alternates);
        let _ = genie.ask_services();
    }

    fn answer(genie: &mut Genie, answers: Vec<(char, Result<Option<f64>, String>)>) {
        let number = genie.missense.asked;
        let _ = genie.update(Message::Missense(Missensing::Answered(number, answers)));
    }

    #[test]
    fn an_open_variant_card_reads_its_score_once_the_setting_is_on() {
        let mut genie = genie(GRCH38);
        open(&mut genie, &["G"]);
        assert_eq!(
            genie.missense.asked, 0,
            "genie reads nothing while the setting is off"
        );
        let mut ui = simulator(genie.view());
        ui.click("Ask AlphaMissense").unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(messages.contains(&Message::Missense(Missensing::TurnOn)));
        assert!(shows(&genie, "Ask gnomAD"), "the buttons share a line");
        let _ = genie.update(Message::Missense(Missensing::TurnOn));
        assert!(genie.settings.missense && !genie.settings.gnomad);
        assert!(shows(&genie, "AlphaMissense: asking…"));
        assert!(shows(&genie, "Ask gnomAD"));
        answer(&mut genie, vec![('g', Ok(Some(0.831)))]);
        let line = "AlphaMissense: 0.831 · likely pathogenic";
        assert!(shows(&genie, line));
        let asked = genie.missense.asked;
        open(&mut genie, &["G"]);
        assert_eq!(genie.missense.asked, asked, "genie keeps the score");
        assert!(shows(&genie, line));
    }

    #[test]
    fn each_allele_has_a_line_and_failures_say_why() {
        let mut genie = genie(GRCH38);
        genie.settings.missense = true;
        open(&mut genie, &["G", "T"]);
        answer(&mut genie, vec![('g', Ok(Some(0.12))), ('t', Ok(None))]);
        assert!(shows(&genie, "AlphaMissense G: 0.120 · likely benign"));
        assert!(shows(&genie, "AlphaMissense T: no score for this change"));
        open(&mut genie, &["C"]);
        // An answer for the card before comes too late.
        let _ = genie.update(Message::Missense(Missensing::Answered(
            1,
            vec![('c', Ok(Some(0.9)))],
        )));
        assert!(shows(&genie, "AlphaMissense: asking…"));
        let busy = "The server of hgdownload.soe.ucsc.edu is busy (503 Unavailable).";
        answer(&mut genie, vec![('c', Err(busy.to_owned()))]);
        assert!(shows(&genie, busy));
    }

    #[test]
    fn other_changes_and_genomes_have_no_score() {
        let mut genie = genie(GRCH38);
        genie.settings.missense = true;
        for alternates in [["<DEL>"], ["GT"], ["A"]] {
            open(&mut genie, &alternates);
            assert!(genie.missense.shown.is_none(), "{alternates:?}");
        }
        let mut other = self::genie(1_000);
        other.settings.missense = true;
        open(&mut other, &["G"]);
        assert!(other.missense.shown.is_none());
        assert_eq!(other.missense.asked, 0);
    }
}
