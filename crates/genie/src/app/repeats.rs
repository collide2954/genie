//! The copies of a tandem repeat under the tracks. Each read that spans the repeat is a row of
//! boxes, by its allele and then by its copies.

use std::fmt::Write as _;
use std::path::PathBuf;
use std::sync::Arc;

use genie_core::repeat::within;
use genie_core::waterfall::{Strip, Waterfall};
use genie_core::{Region, grouped};
use genie_formats::fasta;
use genie_render::figure::{Caption, Labels, Page};
use genie_render::repeats::{Boxes, Plan};
use iced::widget::scrollable::{Direction, Scrollbar};
use iced::widget::text::Wrapping;
use iced::widget::{button, column, container, row, scrollable, text};
use iced::{Alignment, Element, Length, Task};

use super::export::is_svg;
use super::view::hairline;
use super::{Genie, Message, Session};
use crate::icon::{self, Icon};
use crate::paths::{self, file_name};
use crate::picture::Drawing;
use crate::theme::{look, tokens};
use crate::track::{Content, Pile, RepeatKey, Track};
use crate::{export, font, scene, style, svg};

/// The height of the panel, with its bar.
const HEIGHT: f32 = 300.0;
/// The space over the legend and under the last row.
const GAP: f32 = 6.0;
const NO_READS: &str = "No read in view spans the repeat with 20 bases on each side.";
const DRAW_FAILED: &str = "The copies could not be drawn.";

#[derive(Debug, Clone, PartialEq)]
pub enum Repeating {
    /// Shows the copies of the tandem repeat of the pinned card, or closes the panel when it
    /// shows them.
    Open,
    Close,
    /// The bases of the reference in the repeat of the panel with a number.
    Fetched(u64, Result<Arc<[u8]>, String>),
    /// The place of the pointer in the rows.
    Hover(Option<(f32, f32)>),
    Export,
    ExportPicked(Option<PathBuf>),
}

/// The panel with the copies of a tandem repeat in the reads of all read tracks.
#[derive(Debug)]
pub(super) struct RepeatPanel {
    /// The number of the panel, so that the bases of another repeat do not come into it.
    number: u64,
    contig: usize,
    key: RepeatKey,
    reference: Option<Arc<[u8]>>,
    hover: Option<(f32, f32)>,
    /// The rows with the data that they come from.
    found: Option<(Inputs, Found)>,
}

/// The address and the number of reads of each pile over the repeat, and whether the bases of the
/// reference are there.
type Inputs = (Vec<(usize, usize)>, bool);

/// The rows of the reads, with the name of each allele and of each read.
#[derive(Debug)]
struct Found {
    view: Waterfall,
    headings: Vec<String>,
    reads: Vec<Named>,
}

/// A read with its track and its allele.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Named {
    track: String,
    allele: String,
    name: String,
}

/// A tandem repeat in words, as (CAG)n.
fn title(motif: &str) -> String {
    format!("({motif})n")
}

/// The reads of each read track that has loaded the bases of a repeat, with the address of its
/// data.
fn piles(session: &Session, contig: usize, span: Region) -> Vec<(&Track, &Pile, usize)> {
    let inside = |region: Region| region.start() <= span.start() && region.end() >= span.end();
    session
        .tracks
        .iter()
        .filter(|track| track.lift.is_none())
        .filter_map(|track| {
            (0..session.count()).find_map(|panel| {
                let data = track.slot(panel).data(contig)?;
                match &data.content {
                    Content::Reads(pile) if inside(data.region) => {
                        Some((track, &**pile, std::ptr::from_ref(data) as usize))
                    }
                    _ => None,
                }
            })
        })
        .collect()
}

impl Found {
    fn new(key: &RepeatKey, reference: Option<&[u8]>, piles: &[(&Track, &Pile, usize)]) -> Self {
        let (span, motif) = (key.span(), key.motif());
        let (mut headings, mut reads, mut rows) = (Vec::new(), Vec::new(), Vec::new());
        for (track, pile, _) in piles {
            let first = headings.len();
            let found = pile.alleles(span, motif);
            headings.extend(found.alleles.iter().map(|allele| {
                let heading = allele.heading(motif);
                if piles.len() > 1 {
                    format!("{} · {heading}", track.name)
                } else {
                    heading
                }
            }));
            for (read, owner) in pile.reads.iter().zip(&found.of) {
                let bases = within(&read.alignment, span, motif.len());
                let (Some(owner), Some(bases)) = (*owner, bases) else {
                    continue;
                };
                rows.push((reads.len(), first + owner, bases));
                reads.push(Named {
                    track: track.name.clone(),
                    allele: found.alleles[owner].label.clone(),
                    name: read.alignment.name.clone(),
                });
            }
        }
        Self {
            view: Waterfall::new(motif.as_bytes(), reference, rows),
            headings,
            reads,
        }
    }

    /// The read of the first row of each allele that has a consensus, with the consensus.
    fn alleles(&self) -> impl Iterator<Item = (&Named, &Strip)> {
        self.view.alleles.iter().filter_map(|(allele, strip)| {
            let row = self.view.rows.iter().find(|row| row.allele == *allele)?;
            Some((&self.reads[row.read], strip))
        })
    }

    /// The bases of the reference and the consensus of each allele as FASTA records.
    fn fasta(&self, place: &str) -> String {
        let motif = String::from_utf8_lossy(&self.view.motif);
        let reference = self.view.reference.iter();
        let (names, strips): (Vec<String>, Vec<&Strip>) = reference
            .map(|strip| (format!("Reference {place}"), strip))
            .chain(self.alleles().map(|(read, strip)| {
                let name = format!("{} {} {place}", read.track, read.allele);
                (name, strip)
            }))
            .unzip();
        let mut text = String::new();
        for (name, strip) in fasta::unique(&names).iter().zip(strips) {
            let header = format!("{name} {} {motif}", strip.copies);
            text.push_str(&fasta::record(&header, &strip.bases));
        }
        text
    }

    /// The name of a row, which is the name of its read, or says that it is a consensus.
    fn name(&self, row: Boxes) -> String {
        match row {
            Boxes::Reference => "Reference".to_owned(),
            Boxes::Consensus(allele) => {
                let read = self.view.rows.iter().find(|row| row.allele == allele);
                let read = read.map(|row| &self.reads[row.read]);
                let name = read.map_or("", |read| read.allele.as_str());
                format!("Consensus of {name}")
            }
            Boxes::Read(row) => self.reads[self.view.rows[row].read].name.clone(),
        }
    }

    /// The rows as tab-separated values. Each row has its copies in a short form and the letters
    /// of their forms. The reference comes first, and then the consensus of each allele.
    fn tsv(&self) -> String {
        let mut text =
            String::from("Track\tAllele\tRead\tCopies\tLength\tStructure\tForms\tSequence\n");
        let mut line = |[track, allele, name]: [&str; 3], strip: &Strip| {
            let _ = writeln!(
                text,
                "{}\t{allele}\t{name}\t{}\t{}\t{}\t{}\t{}",
                track.replace('\t', " "),
                strip.copies,
                strip.bases.len(),
                strip.structure(),
                strip.letters(),
                String::from_utf8_lossy(&strip.bases)
            );
        };
        if let Some(strip) = &self.view.reference {
            line(["Reference", "", ""], strip);
        }
        for (read, strip) in self.alleles() {
            line([&read.track, &read.allele, "consensus"], strip);
        }
        for row in &self.view.rows {
            let read = &self.reads[row.read];
            line([&read.track, &read.allele, &read.name], &row.strip);
        }
        text
    }

    fn count(&self) -> String {
        match self.view.rows.len() {
            1 => "1 read".to_owned(),
            count => format!("{} reads", grouped(count as u64)),
        }
    }
}

/// The formats of the files with the copies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Format {
    Png,
    Svg,
    Tsv,
    Fasta,
}

/// The format of a file from its extension. A file with another extension is a PNG image, and
/// the code that writes the image adds the extension.
fn format(path: &std::path::Path) -> Format {
    let is = |known: &[&str]| {
        path.extension().is_some_and(|extension| {
            known
                .iter()
                .any(|known| extension.eq_ignore_ascii_case(known))
        })
    };
    if is(&["tsv"]) {
        Format::Tsv
    } else if is(&["fa", "fasta"]) {
        Format::Fasta
    } else if is_svg(path) {
        Format::Svg
    } else {
        Format::Png
    }
}

async fn save_copies(name: String) -> Option<PathBuf> {
    rfd::AsyncFileDialog::new()
        .set_title("Export the copies of the repeat")
        .set_file_name(name)
        .add_filter("PNG image", &["png"])
        .add_filter("SVG image", &["svg"])
        .add_filter("Tab-separated values", &["tsv"])
        .add_filter("FASTA of the consensus", &["fa", "fasta"])
        .save_file()
        .await
        .map(|file| file.path().to_owned())
}

impl Genie {
    pub(super) fn repeating(&mut self, repeating: Repeating) -> Task<Message> {
        match repeating {
            Repeating::Open => return self.open_repeat(),
            Repeating::Close => self.repeats = None,
            Repeating::Fetched(number, result) => {
                if let Some(panel) = &mut self.repeats
                    && panel.number == number
                {
                    match result {
                        Ok(bases) => panel.reference = Some(bases),
                        Err(error) => log::warn!("The bases of a repeat are missing. {error}"),
                    }
                }
            }
            Repeating::Hover(at) => {
                if let Some(panel) = &mut self.repeats {
                    panel.hover = at;
                }
            }
            Repeating::Export => {
                let (Some(panel), Some(session)) = (&self.repeats, &self.session) else {
                    return Task::none();
                };
                let contig = &session.reference.assembly.contigs()[panel.contig].name;
                let stem = export::stem(contig, panel.key.span());
                let name = format!("{stem}_{}.png", panel.key.motif());
                return Task::perform(save_copies(name), |path| {
                    Message::Repeats(Repeating::ExportPicked(path))
                });
            }
            Repeating::ExportPicked(Some(path)) => return self.export_copies(path),
            Repeating::ExportPicked(None) => {}
        }
        Task::none()
    }

    /// Opens the panel for the tandem repeat of the pinned card, and reads the bases of the
    /// reference in it.
    fn open_repeat(&mut self) -> Task<Message> {
        let (Some(card), Some(session)) = (&self.pinned, &self.session) else {
            return Task::none();
        };
        let Some((span, motif)) = crate::card::repeat_of(&card.detail, &card.fields) else {
            return Task::none();
        };
        let (Some(key), Some(contig)) = (
            RepeatKey::new(span, &motif),
            session.reference.assembly.find(&card.contig),
        ) else {
            return Task::none();
        };
        let known = self.repeats.as_ref();
        if known.is_some_and(|panel| panel.key == key && panel.contig == contig) {
            self.repeats = None;
            return Task::none();
        }
        let number = known.map_or(0, |panel| panel.number + 1);
        let reference = Arc::clone(&session.reference);
        self.close_panels();
        self.repeats = Some(RepeatPanel {
            number,
            contig,
            key,
            reference: None,
            hover: None,
            found: None,
        });
        Task::perform(
            async move { reference.fetch(contig, span).map(Arc::from) },
            move |result| Message::Repeats(Repeating::Fetched(number, result)),
        )
    }

    /// Finds the rows again when the data of the tracks changed. The rows stay when the view goes
    /// away from the repeat.
    pub(super) fn refresh_repeats(&mut self) {
        let (Some(panel), Some(session)) = (&mut self.repeats, &self.session) else {
            self.repeats = None;
            return;
        };
        let piles = piles(session, panel.contig, panel.key.span());
        if piles.is_empty() && panel.found.is_some() {
            return;
        }
        let inputs = (
            piles
                .iter()
                .map(|(_, pile, address)| (*address, pile.reads.len()))
                .collect(),
            panel.reference.is_some(),
        );
        if panel
            .found
            .as_ref()
            .is_some_and(|(known, _)| *known == inputs)
        {
            return;
        }
        let found = Found::new(&panel.key, panel.reference.as_deref(), &piles);
        panel.found = Some((inputs, found));
    }

    pub(super) fn repeat_view<'a>(&'a self, session: &'a Session) -> Option<Element<'a, Message>> {
        let panel = self.repeats.as_ref()?;
        let shown = panel
            .found
            .as_ref()
            .map(|(_, found)| found)
            .filter(|found| !found.view.rows.is_empty());
        let plan =
            shown.map(|found| Plan::new(&found.view, &found.headings, self.main_width(session)));
        let hit = plan
            .as_ref()
            .zip(panel.hover)
            .and_then(|(plan, (x, y))| plan.hit(x, y));
        let words = match (shown, &plan, hit) {
            (Some(found), Some(plan), Some(hit)) => {
                let words = plan.words(hit).unwrap_or_default();
                format!("{} · {words}", found.name(hit.row))
            }
            (Some(found), ..) => found.count(),
            _ => String::new(),
        };
        let place = session.region_text(panel.contig, panel.key.span());
        let header = bar(panel, place, words, shown.is_some());
        let body: Element<'a, Message> = if let Some(plan) = plan {
            let mut rows = plan.under(hit);
            rows.extend(plan.body());
            let rows = scene::view(rows, plan.body_height() + GAP).on_hover(|pointer| {
                let at = pointer.map(|pointer| (pointer.local.x, pointer.local.y));
                Message::Repeats(Repeating::Hover(at))
            });
            let bar = Scrollbar::new().width(6).scroller_width(6).margin(0);
            let rows = scrollable(rows)
                .direction(Direction::Vertical(bar))
                .style(style::scrollbar)
                .width(Length::Fill)
                .height(Length::Fill);
            column![scene::view(plan.head(), plan.head_height()), rows].into()
        } else {
            container(text(NO_READS).size(11).style(style::muted))
                .padding([4, 8])
                .height(Length::Fill)
                .into()
        };
        Some(
            container(column![hairline(), header, body])
                .width(Length::Fill)
                .height(HEIGHT)
                .style(|theme| container::background(tokens(theme).bar))
                .into(),
        )
    }

    /// The figure of the copies, as wide as the panel, and its height.
    fn copies_page(&self, session: &Session, panel: &RepeatPanel, found: &Found) -> (Page, f32) {
        let width = self.main_width(session);
        let plan = Plan::new(&found.view, &found.headings, width);
        let mut page = Page::new(
            width,
            &[width],
            Labels::default(),
            look(&self.theme()),
            svg::width,
        );
        page.record();
        let y = page.caption(&Caption {
            title: Some(&title(panel.key.motif())),
            reference: Some(&session.reference.label()),
            locus: Some(&session.region_text(panel.contig, panel.key.span())),
            scale: None,
        });
        let y = page.scene(y + GAP, plan.head_height(), &plan.head());
        let y = page.scene(y, plan.body_height(), &plan.body());
        (page, y + GAP)
    }

    fn export_copies(&mut self, path: PathBuf) -> Task<Message> {
        let result = {
            let (Some(panel), Some(session)) = (&self.repeats, &self.session) else {
                return Task::none();
            };
            let Some((_, found)) = &panel.found else {
                return Task::none();
            };
            match format(&path) {
                Format::Tsv | Format::Fasta => {
                    let text = if format(&path) == Format::Tsv {
                        found.tsv()
                    } else {
                        found.fasta(&session.region_text(panel.contig, panel.key.span()))
                    };
                    paths::replace(&path, &text)
                        .map_err(|error| format!("The copies could not be saved. {error}"))
                }
                Format::Svg => {
                    let (page, height) = self.copies_page(session, panel, found);
                    std::fs::write(&path, page.finish(height))
                        .map_err(|error| format!("The image could not be saved. {error}"))
                }
                Format::Png => {
                    let (page, height) = self.copies_page(session, panel, found);
                    let picture = page.picture(height);
                    let drawing: Element<'_, Message> = Drawing::new(&picture).into();
                    let Some(image) = export::render(drawing, picture.width, &self.theme()) else {
                        self.warn(DRAW_FAILED.to_owned());
                        return Task::none();
                    };
                    let cut = image.cut;
                    return Task::perform(
                        async move { export::save(path, &image) },
                        move |result| Message::Exported(result, cut),
                    );
                }
            }
        };
        match result {
            Ok(()) => self.inform(format!("Saved {}.", file_name(&path))),
            Err(error) => {
                self.warn(error);
                Task::none()
            }
        }
    }
}

/// The bar of the panel, with the repeat and its place. It also has the words of the row under the
/// pointer or the number of reads, and the buttons.
fn bar<'a>(panel: &RepeatPanel, place: String, words: String, some: bool) -> Element<'a, Message> {
    let small = |words: String| {
        text(words)
            .size(11)
            .style(style::muted)
            .wrapping(Wrapping::None)
    };
    row![
        text(title(panel.key.motif()))
            .font(font::UI_STRONG)
            .size(12)
            .wrapping(Wrapping::None),
        small(place),
        container(small(words)).width(Length::Fill).clip(true),
        button(text("Export…").size(12))
            .padding([3, 8])
            .style(style::ghost)
            .on_press_maybe(some.then_some(Message::Repeats(Repeating::Export))),
        button(icon::view(Icon::Close, 12.0))
            .width(20)
            .height(20)
            .padding(0)
            .style(style::ghost)
            .on_press(Message::Repeats(Repeating::Close)),
    ]
    .spacing(8)
    .align_y(Alignment::Center)
    .padding([4, 8])
    .into()
}
