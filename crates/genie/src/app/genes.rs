//! What gnomAD and GTEx know about the gene of the open card. A question goes out only when the
//! setting of the service is on, and genie keeps the answers.

use std::collections::HashMap;

use genie_core::gene::Gene;
use genie_core::grouped;
use genie_formats::gnomad::{self, Constraint, Genes};
use genie_formats::gtex::{self, Tissue};
use iced::Task;

use super::gnomad::genome_of;
use super::{Genie, Message};
use crate::card::{Card, Detail, Gnomad, Gtex};
use crate::settings::Setting;

#[derive(Debug, Clone, PartialEq)]
pub enum Gening {
    /// Turns the GTEx setting on, and asks about the gene of the open card.
    TurnOn,
    /// The answer of gnomAD about a gene of a genome.
    Constraint(&'static str, Gene, Result<Option<Constraint>, String>),
    /// The answer of GTEx about a gene.
    Expression(Gene, Result<Option<Vec<Tissue>>, String>),
    /// Shows all tissues in the open card, or only the first ones.
    All(bool),
}

/// The gene of the open card, the gnomAD data for its genome, and the two parts of the card.
#[derive(Debug, Clone)]
struct Shown {
    gene: Gene,
    data: Genes,
    gnomad: Gnomad,
    gtex: Gtex,
}

/// The answers about genes that genie has, and the parts of the open card.
#[derive(Debug, Default)]
pub(super) struct Lookups {
    constraints: HashMap<(&'static str, Gene), Option<Constraint>>,
    expressions: HashMap<Gene, Option<Vec<Tissue>>>,
    shown: Option<Shown>,
}

fn gene_of(card: &Card) -> Option<Gene> {
    match &card.detail {
        Detail::Feature(feature) => Gene::of(feature),
        _ => None,
    }
}

/// A number with one digit after the point, for example "1,331.1".
fn tenths(value: f64) -> String {
    let tenths = (value.max(0.0) * 10.0).round() as u64;
    format!("{}.{}", grouped(tenths / 10), tenths % 10)
}

/// The lines about the constraint of a gene. The last line says when the gene does not tolerate
/// a loss of function, or what gnomAD finds unusual about the gene.
fn constraint_lines(data: Genes, found: Option<&Constraint>) -> Vec<String> {
    let Some(found) = found else {
        return vec![format!("{}: no constraint for this gene", data.name)];
    };
    let mut head = vec![data.name.to_owned()];
    head.extend(found.loeuf.map(|value| format!("LOEUF {value:.2}")));
    head.extend(found.pli.map(|value| format!("pLI {value:.2}")));
    let mut lines = vec![head.join(" · ")];
    lines.extend(found.missense.map(|value| {
        let rounded = (value * 10.0).round() / 10.0;
        format!("Missense Z {:.1}", rounded + 0.0)
    }));
    if let (Some(observed), Some(expected)) = (found.observed, found.expected) {
        lines.push(format!(
            "{} of {} expected loss-of-function variants",
            grouped(observed.max(0.0).round() as u64),
            tenths(expected)
        ));
    }
    if !found.flags.is_empty() {
        let flags = found.flags.join(", ").replace('_', " ");
        lines.push(format!("gnomAD flags the gene: {flags}"));
    } else if found.loeuf.is_some_and(|loeuf| loeuf < data.limit) {
        lines.push("Intolerant to loss of function".to_owned());
    }
    lines
}

fn constraint_part(data: Genes, found: Option<&Constraint>) -> Gnomad {
    Gnomad::Found {
        lines: constraint_lines(data, found),
        groups: Vec::new(),
    }
}

fn expression_part(found: Option<&Vec<Tissue>>, all: bool) -> Gtex {
    Gtex::Found {
        tissues: found.cloned().unwrap_or_default(),
        all,
    }
}

impl Lookups {
    /// The gnomAD part and the GTEx part of an open card, when the card shows the gene of the
    /// last questions.
    pub(super) fn parts(&self, card: &Card) -> Option<(&Gnomad, &Gtex)> {
        let shown = self.shown.as_ref()?;
        (gene_of(card)? == shown.gene).then_some((&shown.gnomad, &shown.gtex))
    }
}

impl Genie {
    pub(super) fn gening(&mut self, gening: Gening) -> Task<Message> {
        match gening {
            Gening::TurnOn => {
                self.settings = self.settings.apply(Setting::Gtex(true));
                return Task::batch([self.save_settings(), self.ask_services()]);
            }
            Gening::Constraint(genome, gene, answer) => {
                self.constraint_answered(genome, gene, answer);
            }
            Gening::Expression(gene, answer) => self.expression_answered(gene, answer),
            Gening::All(every) => {
                if let Some(shown) = &mut self.genes.shown
                    && let Gtex::Found { all, .. } = &mut shown.gtex
                {
                    *all = every;
                }
            }
        }
        Task::none()
    }

    /// Asks the web services that are on about the variant or the gene of the open card.
    pub(super) fn ask_services(&mut self) -> Task<Message> {
        Task::batch([self.ask_gnomad(), self.ask_genes()])
    }

    /// Asks gnomAD and GTEx about the gene of the open card, when the reference is a human
    /// genome. No question goes out for an answer that genie has or waits for. For a service whose
    /// setting is off, the card shows a button that turns it on.
    fn ask_genes(&mut self) -> Task<Message> {
        let lookups = &mut self.genes;
        let before = lookups.shown.take();
        let (Some(card), Some(session)) = (&self.pinned, &self.session) else {
            return Task::none();
        };
        let data = genome_of(&session.reference).and_then(gnomad::genes);
        let (Some(gene), Some(data)) = (gene_of(card), data) else {
            return Task::none();
        };
        let before = before.filter(|shown| shown.gene == gene && shown.data == data);
        let mut questions = Vec::new();
        let constraint = lookups.constraints.get(&(data.genome, gene.clone()));
        let gnomad = if !self.settings.gnomad {
            Gnomad::Off
        } else if let Some(found) = constraint {
            constraint_part(data, found.as_ref())
        } else {
            if before
                .as_ref()
                .is_none_or(|shown| shown.gnomad != Gnomad::Asking)
            {
                let gene = gene.clone();
                questions.push(Task::perform(
                    async move {
                        let answer = gnomad::ask_gene(&gene, data.genome);
                        (gene, answer)
                    },
                    move |(gene, answer)| {
                        Message::Genes(Gening::Constraint(data.genome, gene, answer))
                    },
                ));
            }
            Gnomad::Asking
        };
        let gtex = if !self.settings.gtex {
            Gtex::Off
        } else if let Some(found) = lookups.expressions.get(&gene) {
            let all = before
                .as_ref()
                .is_some_and(|shown| matches!(shown.gtex, Gtex::Found { all: true, .. }));
            expression_part(found.as_ref(), all)
        } else {
            if before
                .as_ref()
                .is_none_or(|shown| shown.gtex != Gtex::Asking)
            {
                let gene = gene.clone();
                questions.push(Task::perform(
                    async move {
                        let answer = gtex::ask(&gene);
                        (gene, answer)
                    },
                    |(gene, answer)| Message::Genes(Gening::Expression(gene, answer)),
                ));
            }
            Gtex::Asking
        };
        lookups.shown = Some(Shown {
            gene,
            data,
            gnomad,
            gtex,
        });
        Task::batch(questions)
    }

    fn constraint_answered(
        &mut self,
        genome: &'static str,
        gene: Gene,
        answer: Result<Option<Constraint>, String>,
    ) {
        let lookups = &mut self.genes;
        let waiting = lookups.shown.as_mut().filter(|shown| {
            shown.gene == gene && shown.data.genome == genome && shown.gnomad == Gnomad::Asking
        });
        match answer {
            Ok(found) => {
                if let Some(shown) = waiting {
                    shown.gnomad = constraint_part(shown.data, found.as_ref());
                }
                lookups.constraints.insert((genome, gene), found);
            }
            Err(reason) => {
                if let Some(shown) = waiting {
                    shown.gnomad = Gnomad::Failed(reason);
                }
            }
        }
    }

    fn expression_answered(&mut self, gene: Gene, answer: Result<Option<Vec<Tissue>>, String>) {
        let lookups = &mut self.genes;
        let waiting = lookups
            .shown
            .as_mut()
            .filter(|shown| shown.gene == gene && shown.gtex == Gtex::Asking);
        match answer {
            Ok(found) => {
                if let Some(shown) = waiting {
                    shown.gtex = expression_part(found.as_ref(), false);
                }
                lookups.expressions.insert(gene, found);
            }
            Err(reason) => {
                if let Some(shown) = waiting {
                    shown.gtex = Gtex::Failed(reason);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;
    use std::sync::Arc;

    use genie_core::gene::Gene;
    use genie_core::{Feature, Region, Strand};
    use genie_formats::fai::FaiRecord;
    use genie_formats::gnomad::{Constraint, genes};
    use genie_formats::gtex::Tissue;
    use iced::Point;
    use iced_test::simulator;

    use super::{Gening, constraint_lines};
    use crate::app::{Genie, Gnomading, Message};
    use crate::card::{Card, Changes, Detail, Gnomad, Gtex};
    use crate::reference::Reference;

    const GRCH38: u64 = 248_956_422;

    /// A genie with a reference whose chromosome 1 has a length, as hg38 for 248,956,422.
    fn genie(length: u64) -> Genie {
        let record = FaiRecord {
            name: "chr1".to_owned(),
            length,
            offset: 6,
            line_bases: 60,
            line_width: 61,
        };
        let reference = Arc::new(Reference::fasta(PathBuf::from("ref.fa"), vec![record]).unwrap());
        let mut genie = Genie::default();
        let _ = genie.update(Message::Opened(Ok(reference)));
        genie
    }

    /// The open card of a transcript of a gene.
    fn pin(genie: &mut Genie, symbol: &str) {
        let feature =
            Feature::new("NM_1.1", Region::between(99, 900), Strand::Forward).with_label(symbol);
        genie.pinned = Some(Card {
            track: 0,
            contig: "chr1".to_owned(),
            detail: Detail::Feature(feature),
            at: Point::new(100.0, 100.0),
            samples: Vec::new(),
            fields: Vec::new(),
            effects: Changes::default(),
        });
        let _ = genie.ask_services();
    }

    fn gene(symbol: &str) -> Gene {
        Gene::Symbol(symbol.to_owned())
    }

    fn constraint() -> Constraint {
        Constraint {
            loeuf: Some(0.418),
            pli: Some(0.9996),
            missense: Some(1.12),
            observed: Some(12.0),
            expected: Some(46.47),
            flags: Vec::new(),
        }
    }

    /// Tissues with the medians 100, 99, 98 and so on.
    fn tissues(count: usize) -> Vec<Tissue> {
        (0..count)
            .map(|index| Tissue {
                name: format!("Tissue {}", index + 1),
                median: 100.0 - index as f64,
            })
            .collect()
    }

    fn shows(genie: &Genie, words: &str) -> bool {
        simulator(genie.view()).find(words).is_ok()
    }

    fn click(genie: &mut Genie, words: &str) {
        let mut ui = simulator(genie.view());
        ui.click(words).unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        for message in messages {
            let _ = genie.update(message);
        }
    }

    #[test]
    fn an_open_gene_card_asks_each_service_after_a_click() {
        let mut genie = genie(GRCH38);
        pin(&mut genie, "TP53");
        assert!(shows(&genie, "Ask gnomAD"));
        click(&mut genie, "Ask GTEx");
        assert!(genie.settings.gtex && !genie.settings.gnomad);
        assert!(shows(&genie, "GTEx: asking…"));
        let answer = Gening::Expression(gene("TP53"), Ok(Some(tissues(3))));
        let _ = genie.update(Message::Genes(answer));
        assert!(shows(&genie, "GTEx v10 · median TPM"));
        assert!(shows(&genie, "Tissue 3"));
        assert!(shows(&genie, "98.0"));
        click(&mut genie, "Ask gnomAD");
        assert!(genie.settings.gnomad);
        assert!(shows(&genie, "gnomAD: asking…"));
        assert!(shows(&genie, "Tissue 3"), "the answer of GTEx stays");
        let answer = Gening::Constraint("GRCh38", gene("TP53"), Ok(Some(constraint())));
        let _ = genie.update(Message::Genes(answer));
        assert!(shows(&genie, "gnomAD v4.1 · LOEUF 0.42 · pLI 1.00"));
        assert!(shows(&genie, "Intolerant to loss of function"));
    }

    #[test]
    fn genie_keeps_the_answers_about_a_gene() {
        let mut genie = genie(GRCH38);
        genie.settings.gnomad = true;
        genie.settings.gtex = true;
        pin(&mut genie, "TP53");
        pin(&mut genie, "BRCA1");
        let answer = Gening::Constraint("GRCh38", gene("TP53"), Ok(Some(constraint())));
        let _ = genie.update(Message::Genes(answer));
        let answer = Gening::Expression(gene("TP53"), Ok(Some(tissues(3))));
        let _ = genie.update(Message::Genes(answer));
        assert!(shows(&genie, "gnomAD: asking…"), "the answer is for TP53");
        assert!(shows(&genie, "GTEx: asking…"));
        pin(&mut genie, "TP53");
        assert!(shows(&genie, "gnomAD v4.1 · LOEUF 0.42 · pLI 1.00"));
        assert!(shows(&genie, "Tissue 1"));
    }

    #[test]
    fn a_card_shows_the_top_tissues_and_then_all() {
        let mut genie = genie(GRCH38);
        genie.settings.gtex = true;
        pin(&mut genie, "TP53");
        let answer = Gening::Expression(gene("TP53"), Ok(Some(tissues(10))));
        let _ = genie.update(Message::Genes(answer));
        assert!(shows(&genie, "Tissue 8") && !shows(&genie, "Tissue 9"));
        click(&mut genie, "Show all 10 tissues");
        assert!(shows(&genie, "Tissue 9") && shows(&genie, "Tissue 10"));
        click(&mut genie, "Show the top 8");
        assert!(!shows(&genie, "Tissue 9"));
        let mut few = self::genie(GRCH38);
        few.settings.gtex = true;
        pin(&mut few, "TP53");
        let answer = Gening::Expression(gene("TP53"), Ok(Some(tissues(8))));
        let _ = few.update(Message::Genes(answer));
        assert!(
            !shows(&few, "Show all 8 tissues"),
            "the card shows them all"
        );
    }

    #[test]
    fn genes_without_data_and_failures_say_so() {
        let mut genie = genie(GRCH38);
        genie.settings.gnomad = true;
        genie.settings.gtex = true;
        pin(&mut genie, "XIST");
        let answer = Gening::Constraint("GRCh38", gene("XIST"), Ok(None));
        let _ = genie.update(Message::Genes(answer));
        let _ = genie.update(Message::Genes(Gening::Expression(gene("XIST"), Ok(None))));
        assert!(shows(&genie, "gnomAD v4.1: no constraint for this gene"));
        assert!(shows(&genie, "GTEx v10: no data for this gene"));
        pin(&mut genie, "ZERO1");
        let silent: Vec<Tissue> = tissues(5)
            .into_iter()
            .map(|tissue| Tissue {
                median: 0.0,
                ..tissue
            })
            .collect();
        let answer = Gening::Expression(gene("ZERO1"), Ok(Some(silent)));
        let _ = genie.update(Message::Genes(answer));
        assert!(shows(&genie, "GTEx v10: median 0 TPM in all 5 tissues"));
        let busy = "The server of gtexportal.org is busy (503 Service Unavailable).";
        pin(&mut genie, "BRCA1");
        let answer = Gening::Expression(gene("BRCA1"), Err(busy.to_owned()));
        let _ = genie.update(Message::Genes(answer));
        assert!(shows(&genie, busy));
        pin(&mut genie, "BRCA1");
        assert!(shows(&genie, "GTEx: asking…"), "genie asks again");
    }

    #[test]
    fn other_genomes_and_other_features_have_no_gene_part() {
        let mut mouse = genie(195_154_279);
        pin(&mut mouse, "TP53");
        assert!(mouse.genes.shown.is_none());
        let mut human = genie(GRCH38);
        pin(&mut human, "my region");
        assert!(human.genes.shown.is_none());
        assert!(!shows(&human, "Ask GTEx"));
        let mut older = genie(249_250_621);
        older.settings.gnomad = true;
        pin(&mut older, "TP53");
        let answer = Gening::Constraint("GRCh37", gene("TP53"), Ok(Some(constraint())));
        let _ = older.update(Message::Genes(answer));
        assert!(shows(&older, "gnomAD v2.1.1 · LOEUF 0.42 · pLI 1.00"));
        assert!(
            !shows(&older, "Intolerant to loss of function"),
            "the limit of v2.1.1 is 0.35"
        );
    }

    #[test]
    fn turning_a_service_off_brings_its_button_back() {
        let mut genie = genie(GRCH38);
        pin(&mut genie, "TP53");
        let _ = genie.update(Message::Gnomad(Gnomading::TurnOn));
        let _ = genie.update(Message::Genes(Gening::TurnOn));
        let shown = genie.genes.shown.as_ref().unwrap();
        assert_eq!(
            (&shown.gnomad, &shown.gtex),
            (&Gnomad::Asking, &Gtex::Asking)
        );
        let off = crate::settings::Setting::Gtex(false);
        let _ = genie.update(Message::SettingChanged(off));
        assert!(shows(&genie, "Ask GTEx") && shows(&genie, "gnomAD: asking…"));
    }

    #[test]
    fn the_constraint_of_a_gene_shows_in_words() {
        let data = genes("hg38").unwrap();
        let long = Constraint {
            loeuf: Some(0.927),
            pli: Some(5.5e-38),
            missense: Some(-0.04),
            observed: Some(1_400.0),
            expected: Some(1_736.58),
            flags: Vec::new(),
        };
        assert_eq!(
            constraint_lines(data, Some(&long)),
            [
                "gnomAD v4.1 · LOEUF 0.93 · pLI 0.00",
                "Missense Z 0.0",
                "1,400 of 1,736.6 expected loss-of-function variants",
            ]
        );
        let flagged = Constraint {
            loeuf: Some(0.1),
            flags: vec!["outlier_syn".to_owned(), "no_exp_lof".to_owned()],
            ..Constraint::default()
        };
        assert_eq!(
            constraint_lines(data, Some(&flagged)),
            [
                "gnomAD v4.1 · LOEUF 0.10",
                "gnomAD flags the gene: outlier syn, no exp lof",
            ],
            "a gene with a flag gets no verdict"
        );
    }
}
