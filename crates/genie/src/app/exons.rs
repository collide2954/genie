//! The table of the exons of a feature track with the depth of each read track on them, under the
//! tracks. The exons with the most bases under a depth come first.

use std::fmt::Write as _;
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering as Atomic};
use std::thread;

use genie_core::{Span, Target, grouped};
use genie_formats::fields::Rule;
use iced::futures::channel::mpsc;
use iced::futures::{SinkExt, StreamExt};
use iced::widget::scrollable::{Direction, Scrollbar};
use iced::widget::text::Wrapping;
use iced::widget::{Column, button, column, container, row, scrollable, text, text_input};
use iced::{Alignment, Element, Length, Task};

use super::view::hairline;
use super::{Genie, Message, Session};
use crate::icon::{self, Icon};
use crate::paths::{self, file_name};
use crate::theme::tokens;
use crate::track::around::{Input, Progress, can_profile};
use crate::track::exons::{CUTOFFS, Depths, Exon, Job, MOST, read};
use crate::track::{self, Options, Track};
use crate::{font, style};

const NO_READS: &str = "Open a BAM or CRAM file to see its depth on the exons.";
const NO_EXONS: &str = "No feature of the track has one of the names, or none passes its filter.";
const NONE_LOW: &str = "All bases of the exons have this depth or more.";
const TYPE_GENES: &str = "Type the names of genes, with spaces between them, and push Enter.";
/// The most rows that the table shows. The file of an export has all of them.
const SHOWN: usize = 500;
const ROW_HEIGHT: f32 = 20.0;
const COLUMNS: [(&str, f32); 3] = [("Exon", 190.0), ("Place", 230.0), ("Length", 84.0)];
const TRACK_WIDTH: f32 = 168.0;
const GENES_WIDTH: f32 = 220.0;

/// The numbers of the readings, so that the rows of an earlier reading do not come into a table.
static READINGS: AtomicU64 = AtomicU64::new(0);

#[derive(Debug, Clone, PartialEq)]
pub enum Exoning {
    /// Shows the exons of a track, or closes the table when it shows them.
    Open(u64),
    Close,
    /// The text of the field with the genes.
    Genes(String),
    /// Reads the exons of the genes in the field.
    Apply,
    /// Counts the bases under another depth, by its place in [`CUTOFFS`].
    Cutoff(usize),
    /// Shows all exons, or only the ones with a base under the depth.
    All,
    Sort(usize),
    Go(usize),
    Progress(u64, Progress),
    Read(u64, Result<Arc<Depths>, String>),
    Export,
    ExportPicked(Option<PathBuf>),
}

/// The sources of the rows of a table. They are the rules of the filter of the feature track, the
/// genes, and each read track with its options and its rules.
#[derive(Debug, Clone, PartialEq)]
struct Inputs {
    rules: Vec<Rule>,
    genes: Vec<String>,
    reads: Vec<(u64, Options, Vec<Rule>)>,
}

/// The table for a feature track.
#[derive(Debug)]
pub(super) struct ExonTable {
    track: u64,
    /// The text of the field with the genes, and the genes of the rows.
    draft: String,
    genes: Vec<String>,
    cutoff: usize,
    all: bool,
    /// The column that sorts the rows, and whether its largest value comes first.
    sort: Option<(usize, bool)>,
    chosen: Option<usize>,
    number: u64,
    stop: Arc<AtomicBool>,
    inputs: Option<Inputs>,
    found: Option<(usize, usize)>,
    done: usize,
    depths: Option<Result<Arc<Depths>, String>>,
}

impl Drop for ExonTable {
    /// Stops the reading of a table that closes.
    fn drop(&mut self) {
        self.stop.store(true, Atomic::Relaxed);
    }
}

impl ExonTable {
    fn new(track: u64) -> Self {
        Self {
            track,
            draft: String::new(),
            genes: Vec::new(),
            cutoff: 1,
            all: false,
            sort: None,
            chosen: None,
            number: 0,
            stop: Arc::new(AtomicBool::new(false)),
            inputs: None,
            found: None,
            done: 0,
            depths: None,
        }
    }

    fn shown(&self) -> Option<&Depths> {
        self.depths.as_ref()?.as_ref().ok().map(Arc::as_ref)
    }

    /// The share of the bases of an exon under the depth of the table, in a read track.
    fn low(&self, depths: &Depths, row: usize, track: usize) -> Option<f64> {
        let depth = depths.rows[row].get(track)?.as_ref()?;
        let length = depths.exons[row].region.len().max(1);
        Some(depth.below[self.cutoff] as f64 / length as f64)
    }

    /// The largest share of the bases under the depth in any read track.
    fn worst(&self, depths: &Depths, row: usize) -> f64 {
        (0..depths.rows[row].len())
            .filter_map(|track| self.low(depths, row, track))
            .fold(0.0, f64::max)
    }

    /// The rows in their order. Without a sort column, the exon with the most bases under the
    /// depth comes first.
    fn rows(&self, depths: &Depths) -> Vec<usize> {
        let mut rows: Vec<usize> = (0..depths.exons.len())
            .filter(|row| self.all || self.worst(depths, *row) > 0.0)
            .collect();
        let place = |row: usize| (depths.exons[row].contig, depths.exons[row].region.start());
        let share = |row: usize, track| self.low(depths, row, track).unwrap_or(-1.0);
        match self.sort {
            None => rows.sort_by(|a, b| {
                let order = self.worst(depths, *b).total_cmp(&self.worst(depths, *a));
                order.then_with(|| place(*a).cmp(&place(*b)))
            }),
            Some((column, down)) => rows.sort_by(|a, b| {
                let (one, other) = (&depths.exons[*a], &depths.exons[*b]);
                let order = match column {
                    0 => (&one.name, one.number).cmp(&(&other.name, other.number)),
                    1 => place(*a).cmp(&place(*b)),
                    2 => one.region.len().cmp(&other.region.len()),
                    _ => share(*a, column - 3).total_cmp(&share(*b, column - 3)),
                };
                if down { order.reverse() } else { order }
            }),
        }
        rows
    }
}

fn read_tracks(session: &Session) -> impl Iterator<Item = &Track> {
    let tracks = session.tracks.iter();
    tracks.filter(|track| track.source.has_reads() && !track.hidden && track.lift.is_none())
}

/// What the rows of a table come from. A table whose track is gone has nothing.
fn inputs(session: &Session, table: &ExonTable) -> Option<Inputs> {
    let mut tracks = session.tracks.iter();
    let track = tracks.find(|track| track.id == table.track && can_profile(track))?;
    Some(Inputs {
        rules: track.filter.rules.clone(),
        genes: table.genes.clone(),
        reads: read_tracks(session)
            .map(|track| (track.id, track.options, track.filter.rules.clone()))
            .collect(),
    })
}

fn job(session: &Session, table: &ExonTable, inputs: &Inputs) -> Option<Job> {
    let track = session
        .tracks
        .iter()
        .find(|track| track.id == table.track)?;
    let assembly = &session.reference.assembly;
    let reads = read_tracks(session)
        .map(|track| {
            (0..assembly.contigs().len())
                .map(|contig| track::Job::of(&session.tracks, track, (assembly, contig), (1, 1)))
                .collect()
        })
        .collect();
    Some(Job {
        features: Input::of(track),
        rules: inputs.rules.clone(),
        genes: inputs.genes.clone(),
        reads,
        reference: Arc::clone(&session.reference),
    })
}

/// The name of an exon, for example "BRCA1 exon 11".
fn exon_name(exon: &Exon) -> String {
    match exon.number {
        Some(number) => format!("{} exon {number}", exon.name),
        None => exon.name.clone(),
    }
}

fn percent(share: f64) -> String {
    let share = share * 100.0;
    if share > 0.0 && share < 0.1 {
        "< 0.1 %".to_owned()
    } else {
        format!("{share:.1} %")
    }
}

impl Genie {
    pub(super) fn exoning(&mut self, exoning: Exoning) -> Task<Message> {
        match exoning {
            Exoning::Open(id) => {
                self.close_menus();
                let open = (self.exons.as_ref()).is_some_and(|table| table.track == id);
                self.close_panels();
                self.exons = (!open).then(|| ExonTable::new(id));
            }
            Exoning::Close => self.exons = None,
            Exoning::Go(row) => return self.go_to_exon(row),
            Exoning::Export => return self.pick_exon_file(),
            Exoning::ExportPicked(Some(path)) => return self.export_exons(&path),
            Exoning::ExportPicked(None) => {}
            other => {
                if let Some(table) = &mut self.exons {
                    change(table, other);
                }
            }
        }
        Task::none()
    }

    /// Reads the exons again when the filter, the genes or the read tracks changed. The table
    /// closes when its track closes.
    pub(super) fn refresh_exons(&mut self) -> Task<Message> {
        let (Some(table), Some(session)) = (&mut self.exons, &self.session) else {
            self.exons = None;
            return Task::none();
        };
        let Some(inputs) = inputs(session, table) else {
            self.exons = None;
            return Task::none();
        };
        if table.inputs.as_ref() == Some(&inputs) {
            return Task::none();
        }
        table.stop.store(true, Atomic::Relaxed);
        table.stop = Arc::new(AtomicBool::new(false));
        table.number = READINGS.fetch_add(1, Atomic::Relaxed) + 1;
        (table.found, table.done, table.depths, table.chosen) = (None, 0, None, None);
        let job = job(session, table, &inputs);
        // A file on a server can be large, so genie reads only the genes that somebody types.
        let waits = inputs.reads.is_empty() || needs_genes(session, table);
        table.inputs = Some(inputs);
        let Some(job) = job.filter(|_| !waits) else {
            return Task::none();
        };
        let (number, stop) = (table.number, Arc::clone(&table.stop));
        let events = iced::stream::channel(16, async move |mut output| {
            let (sender, mut receiver) = mpsc::unbounded();
            thread::spawn(move || {
                let progress = sender.clone();
                let report = move |step| {
                    let _ = progress.unbounded_send(Exoning::Progress(number, step));
                };
                let result = read(&job, &stop, &report).map(Arc::new);
                let _ = sender.unbounded_send(Exoning::Read(number, result));
            });
            while let Some(event) = receiver.next().await {
                let _ = output.send(event).await;
            }
        });
        Task::run(events, Message::Exons)
    }

    fn go_to_exon(&mut self, row: usize) -> Task<Message> {
        let Some(table) = &mut self.exons else {
            return Task::none();
        };
        let exon = table.shown().and_then(|depths| depths.exons.get(row));
        let Some(exon) = exon.cloned() else {
            return Task::none();
        };
        table.chosen = Some(row);
        let around = exon.region.len() / 2 + 20;
        self.go_to(Target {
            contig: exon.contig,
            span: Span::Region(exon.region.expand(around, u64::MAX)),
        })
    }

    fn pick_exon_file(&mut self) -> Task<Message> {
        let name = (self.exons.as_ref())
            .and_then(|table| self.track_named(table.track))
            .unwrap_or_default();
        let dialog = rfd::AsyncFileDialog::new()
            .set_title("Export the depth of the exons")
            .set_file_name(format!("{name} depth.tsv"))
            .add_filter("Tab-separated values", &["tsv"]);
        let pick = async move { dialog.save_file().await.map(|file| file.path().to_owned()) };
        Task::perform(pick, |path| Message::Exons(Exoning::ExportPicked(path)))
    }

    /// Writes the rows of the table to a file, in the order of the table.
    fn export_exons(&mut self, path: &std::path::Path) -> Task<Message> {
        let (Some(table), Some(session)) = (&self.exons, &self.session) else {
            return Task::none();
        };
        let Some(depths) = table.shown() else {
            return Task::none();
        };
        let text = tsv(table, depths, session);
        match paths::replace(path, &text) {
            Ok(()) => self.inform(format!("Saved {}.", file_name(path))),
            Err(error) => {
                self.warn(format!("The table could not be saved. {error}"));
                Task::none()
            }
        }
    }

    pub(super) fn exon_view<'a>(&'a self, session: &'a Session) -> Option<Element<'a, Message>> {
        let table = self.exons.as_ref()?;
        let track = session
            .tracks
            .iter()
            .find(|track| track.id == table.track)?;
        let rows = table.shown().map(|depths| table.rows(depths));
        let body = match (table.shown(), &rows) {
            (Some(depths), Some(rows)) if !rows.is_empty() => {
                grid(table, session, depths, rows, self.main_width(session))
            }
            _ => container(text(hint(table, session)).size(11).style(style::muted))
                .padding([4, 8])
                .height(Length::Fill)
                .into(),
        };
        let header = bar(table, &track.name, rows.as_deref().unwrap_or_default());
        Some(
            container(column![hairline(), header, body])
                .id("exon-table")
                .width(Length::Fill)
                .height(super::table::HEIGHT)
                .style(|theme| container::background(tokens(theme).bar))
                .into(),
        )
    }
}

/// Changes a table with a message that needs no other part of genie.
fn change(table: &mut ExonTable, exoning: Exoning) {
    match exoning {
        Exoning::Genes(text) => table.draft = text,
        Exoning::Apply => {
            let words = table
                .draft
                .split(|sign: char| sign.is_whitespace() || sign == ',' || sign == ';');
            table.genes = words
                .filter(|word| !word.is_empty())
                .map(str::to_owned)
                .collect();
        }
        Exoning::Cutoff(cutoff) => table.cutoff = cutoff.min(CUTOFFS.len() - 1),
        Exoning::All => table.all = !table.all,
        Exoning::Sort(column) => {
            table.sort = match table.sort {
                Some((sorted, false)) if sorted == column => None,
                Some((sorted, true)) if sorted == column => Some((column, false)),
                _ => Some((column, true)),
            };
        }
        Exoning::Progress(number, progress) if number == table.number => match progress {
            Progress::Found(rows, found) => table.found = Some((rows, found)),
            Progress::Read(done) => table.done = done,
        },
        Exoning::Read(number, result) if number == table.number => table.depths = Some(result),
        _ => {}
    }
}

/// Whether the table waits for the names of genes, because its track is a file on a server.
fn needs_genes(session: &Session, table: &ExonTable) -> bool {
    let mut tracks = session.tracks.iter();
    let track = tracks.find(|track| track.id == table.track);
    table.genes.is_empty() && track.is_some_and(|track| track.source.data().is_remote())
}

/// The words in place of the rows.
fn hint(table: &ExonTable, session: &Session) -> String {
    if read_tracks(session).next().is_none() {
        return NO_READS.to_owned();
    }
    if needs_genes(session, table) {
        return TYPE_GENES.to_owned();
    }
    match (&table.depths, table.found) {
        (Some(Err(error)), _) => error.clone(),
        (Some(Ok(depths)), _) if depths.exons.is_empty() => NO_EXONS.to_owned(),
        (Some(Ok(_)), _) => NONE_LOW.to_owned(),
        (None, Some((rows, _))) => format!(
            "Counting the depth… {} of {} exons",
            grouped(table.done as u64),
            grouped(rows as u64)
        ),
        (None, None) => "Finding the exons…".to_owned(),
    }
}

/// The table as tab-separated text, with the mean depth and the share of the bases under the
/// depth for each read track. The positions count from 1.
fn tsv(table: &ExonTable, depths: &Depths, session: &Session) -> String {
    let mut out = String::from("chrom\tstart\tend\tname\texon");
    let cutoff = CUTOFFS[table.cutoff];
    for track in read_tracks(session) {
        let name = track.name.replace(['\t', '\n', '\r'], " ");
        let _ = write!(out, "\t{name} mean depth\t{name} % under {cutoff}");
    }
    out.push('\n');
    for row in table.rows(depths) {
        let exon = &depths.exons[row];
        let contig = &session.reference.assembly.contigs()[exon.contig].name;
        let number = exon.number.map(|number| number.to_string());
        let _ = write!(
            out,
            "{contig}\t{}\t{}\t{}\t{}",
            exon.region.start() + 1,
            exon.region.end(),
            exon.name.replace(['\t', '\n', '\r'], " "),
            number.as_deref().unwrap_or("."),
        );
        for (track, depth) in depths.rows[row].iter().enumerate() {
            match (depth, table.low(depths, row, track)) {
                (Some(depth), Some(low)) => {
                    let _ = write!(out, "\t{:.1}\t{:.2}", depth.mean, low * 100.0);
                }
                _ => out.push_str("\t.\t."),
            }
        }
        out.push('\n');
    }
    out
}

/// The bar of the table, with the field for genes, the choice of the depth and the buttons.
fn bar<'a>(table: &'a ExonTable, name: &str, rows: &[usize]) -> Element<'a, Message> {
    let cutoffs = CUTOFFS.iter().enumerate().map(|(index, cutoff)| {
        button(text(format!("{cutoff}×")).size(12))
            .padding([3, 7])
            .style(if index == table.cutoff {
                style::chosen
            } else {
                style::ghost
            })
            .on_press(Message::Exons(Exoning::Cutoff(index)))
            .into()
    });
    let words = table.shown().map_or_else(String::new, |depths| {
        let all = depths.exons.len();
        let mut words = if table.all {
            format!("{} exons", grouped(all as u64))
        } else {
            format!(
                "{} of {} exons with bases under {}×",
                grouped(rows.len() as u64),
                grouped(all as u64),
                CUTOFFS[table.cutoff]
            )
        };
        if depths.found > MOST {
            let _ = write!(words, " · the first of {}", grouped(depths.found as u64));
        }
        if rows.len() > SHOWN {
            let _ = write!(words, " · {SHOWN} show");
        }
        words
    });
    let genes = text_input("Genes", &table.draft)
        .size(12)
        .padding([3, 8])
        .width(GENES_WIDTH)
        .style(style::locus)
        .on_input(|text| Message::Exons(Exoning::Genes(text)))
        .on_submit(Message::Exons(Exoning::Apply));
    row![
        text(format!("Exon depth · {name}"))
            .font(font::UI_STRONG)
            .size(12)
            .wrapping(Wrapping::None),
        genes,
        row(cutoffs).spacing(2),
        container(
            text(words)
                .size(11)
                .style(style::muted)
                .wrapping(Wrapping::None)
        )
        .width(Length::Fill)
        .clip(true),
        button(text("Show all").size(12))
            .padding([3, 8])
            .style(if table.all {
                style::chosen
            } else {
                style::ghost
            })
            .on_press(Message::Exons(Exoning::All)),
        button(text("Export…").size(12))
            .padding([3, 8])
            .style(style::ghost)
            .on_press_maybe((!rows.is_empty()).then_some(Message::Exons(Exoning::Export))),
        button(icon::view(Icon::Close, 12.0))
            .width(20)
            .height(20)
            .padding(0)
            .style(style::ghost)
            .on_press(Message::Exons(Exoning::Close)),
    ]
    .spacing(8)
    .align_y(Alignment::Center)
    .padding([4, 8])
    .into()
}

/// The rows of the table under a row of column names that sort them.
fn grid<'a>(
    table: &'a ExonTable,
    session: &'a Session,
    depths: &'a Depths,
    rows: &[usize],
    panel: f32,
) -> Element<'a, Message> {
    let mut columns: Vec<(String, f32)> = COLUMNS
        .iter()
        .map(|(name, width)| ((*name).to_owned(), *width))
        .collect();
    columns.extend(read_tracks(session).map(|track| (track.name.clone(), TRACK_WIDTH)));
    let widths: Vec<f32> = columns.iter().map(|(_, width)| *width).collect();
    let total = widths.iter().sum::<f32>().max(panel);
    let head = row(columns.into_iter().enumerate().map(|(at, (name, width))| {
        let arrow = match table.sort {
            Some((column, false)) if column == at => " ▲",
            Some((column, true)) if column == at => " ▼",
            _ => "",
        };
        let words = text(format!("{name}{arrow}"))
            .font(font::UI_STRONG)
            .size(11)
            .wrapping(Wrapping::None);
        button(words)
            .width(width)
            .height(ROW_HEIGHT)
            .padding([2, 6])
            .clip(true)
            .style(style::ghost)
            .on_press(Message::Exons(Exoning::Sort(at)))
            .into()
    }));
    let counting = session.counting();
    let lines = rows.iter().take(SHOWN).map(|&index| {
        let exon = &depths.exons[index];
        let contig = &session.reference.assembly.contigs()[exon.contig].name;
        let mut cells = vec![
            exon_name(exon),
            format!("{contig}:{}", counting.range(exon.region)),
            format!("{} bp", grouped(exon.region.len())),
        ];
        cells.extend(depths.rows[index].iter().enumerate().map(|(track, depth)| {
            match (depth, table.low(depths, index, track)) {
                (Some(depth), Some(low)) => {
                    format!("{:.0}× · {} low", depth.mean, percent(low))
                }
                _ => "–".to_owned(),
            }
        }));
        let cells = row(cells.into_iter().zip(&widths).map(|(cell, width)| {
            container(text(cell).size(11).wrapping(Wrapping::None))
                .width(*width)
                .height(ROW_HEIGHT)
                .padding([2, 6])
                .clip(true)
                .into()
        }));
        let chosen = table.chosen == Some(index);
        button(cells)
            .width(Length::Fill)
            .padding(0)
            .style(if chosen { style::chosen } else { style::ghost })
            .on_press(Message::Exons(Exoning::Go(index)))
            .into()
    });
    let bar = || Scrollbar::new().width(6).scroller_width(6).margin(0);
    let body = scrollable(Column::with_children(lines).width(total))
        .direction(Direction::Vertical(bar()))
        .style(style::scrollbar)
        .width(total)
        .height(Length::Fill);
    scrollable(column![head, body].width(total).height(Length::Fill))
        .direction(Direction::Horizontal(bar()))
        .style(style::scrollbar)
        .width(Length::Fill)
        .height(Length::Fill)
        .into()
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;
    use std::sync::atomic::AtomicBool;

    use iced_test::simulator;

    use super::{CUTOFFS, Exoning, inputs, job, read};
    use crate::app::{Change, Filtering, Genie, Message};
    use crate::scratch::{Scratch, read as aligned};

    /// GENEA has two exons, and its coding part leaves out the first 20 bases of the first one.
    /// GENEB has one exon.
    const GENES: &str = "chr1\t100\t500\tGENEA\t0\t+\t120\t500\t0\t2\t100,100,\t0,300,\n\
                         chr1\t700\t800\tGENEB\t0\t-\t700\t800\t0\t1\t100,\t0,\n";

    fn genie(scratch: &Scratch) -> Genie {
        let mut genie = Genie::default();
        genie.settings.motion = false;
        let bases = "ACGTTGCA".repeat(125);
        let reference = scratch.reference(&[("chr1", &bases)]);
        let _ = genie.update(Message::Opened(Ok(reference)));
        let _ = genie.update(Message::Resized(1_000.0));
        // 25 reads on the first exon of GENEA and 5 reads on its second exon.
        let mut reads: Vec<_> = (0..25)
            .map(|at| aligned(&format!("a{at}"), 90, 120, 0))
            .collect();
        reads.extend((0..5).map(|at| aligned(&format!("b{at}"), 390, 120, 0)));
        let bam = scratch.bam("sample.bam", ("chr1", 1_000), &reads);
        for file in [scratch.file("genes.bed", GENES), bam] {
            let source = crate::track::open(file).unwrap();
            let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
        }
        genie
    }

    /// Reads the rows of the table at once, as the task of the table would.
    fn read_now(genie: &mut Genie) {
        let (session, table) = (
            genie.session.as_ref().unwrap(),
            genie.exons.as_ref().unwrap(),
        );
        let inputs = inputs(session, table).unwrap();
        let job = job(session, table, &inputs).unwrap();
        let result = read(&job, &AtomicBool::new(false), &|_| {}).map(Arc::new);
        let number = table.number;
        let _ = genie.update(Message::Exons(Exoning::Read(number, result)));
    }

    fn shows(genie: &Genie, words: &str) -> bool {
        simulator(genie.view()).find(words).is_ok()
    }

    fn send(genie: &mut Genie, exoning: Exoning) {
        let _ = genie.update(Message::Exons(exoning));
    }

    #[test]
    fn the_exons_with_a_low_depth_come_first() {
        let scratch = Scratch::new("exons-low");
        let mut genie = genie(&scratch);
        let _ = genie.update(Message::TrackMenu(0, iced::Point::new(100.0, 40.0)));
        assert!(shows(&genie, "Exon depth"));
        send(&mut genie, Exoning::Open(0));
        assert!(shows(&genie, "Finding the exons…"));
        read_now(&mut genie);
        assert!(shows(&genie, "Exon depth · genes.bed"));
        assert!(shows(&genie, "2 of 3 exons with bases under 20×"));
        // The first exon has its coding part at 121-200, with 25 reads.
        assert!(shows(&genie, "GENEA exon 2") && shows(&genie, "GENEB"));
        assert!(!shows(&genie, "GENEA exon 1"));
        assert!(shows(&genie, "5× · 100.0 % low") && shows(&genie, "0× · 100.0 % low"));
        send(&mut genie, Exoning::All);
        assert!(shows(&genie, "chr1:121-200") && shows(&genie, "25× · 0.0 % low"));
        let low = CUTOFFS.iter().position(|cutoff| *cutoff == 30).unwrap();
        send(&mut genie, Exoning::Cutoff(low));
        assert!(shows(&genie, "25× · 100.0 % low"));
        send(&mut genie, Exoning::Go(1));
        let view = genie.session.as_ref().unwrap().view(0).1.visible();
        assert_eq!((view.start(), view.end()), (330, 570));
    }

    #[test]
    fn genes_and_filters_pick_the_exons() {
        let scratch = Scratch::new("exons-genes");
        let mut genie = genie(&scratch);
        send(&mut genie, Exoning::Open(0));
        send(&mut genie, Exoning::Genes("geneb, GENEC".to_owned()));
        send(&mut genie, Exoning::Apply);
        read_now(&mut genie);
        assert!(shows(&genie, "1 of 1 exons with bases under 20×"));
        send(&mut genie, Exoning::Genes("GENEC".to_owned()));
        send(&mut genie, Exoning::Apply);
        read_now(&mut genie);
        assert!(shows(&genie, super::NO_EXONS));
        // The table reads again when a read track closes, and it closes with its own track.
        let _ = genie.update(Message::TrackChanged(1, Change::Remove));
        assert!(shows(&genie, super::NO_READS));
        let _ = genie.update(Message::TrackChanged(0, Change::Remove));
        assert!(genie.exons.is_none());
    }

    #[test]
    fn the_table_exports_its_rows() {
        let scratch = Scratch::new("exons-export");
        let mut genie = genie(&scratch);
        send(&mut genie, Exoning::Open(0));
        read_now(&mut genie);
        send(&mut genie, Exoning::All);
        send(&mut genie, Exoning::Sort(1));
        send(&mut genie, Exoning::Sort(1));
        let path = scratch.file("depth.tsv", "");
        send(&mut genie, Exoning::ExportPicked(Some(path.clone())));
        assert_eq!(
            std::fs::read_to_string(&path).unwrap(),
            "chrom\tstart\tend\tname\texon\tsample.bam mean depth\tsample.bam % under 20\n\
             chr1\t121\t200\tGENEA\t1\t25.0\t0.00\n\
             chr1\t401\t500\tGENEA\t2\t5.0\t100.00\n\
             chr1\t701\t800\tGENEB\t.\t0.0\t100.00\n"
        );
    }

    /// The filter of the feature track also picks the exons.
    #[test]
    fn a_new_filter_reads_the_exons_again() {
        let scratch = Scratch::new("exons-filter");
        let mut genie = genie(&scratch);
        send(&mut genie, Exoning::Open(0));
        let before = genie.exons.as_ref().unwrap().number;
        let rule = genie_formats::fields::Rule {
            label: "Name".to_owned(),
            test: genie_formats::fields::Test::Keep("GENEB".to_owned()),
        };
        let _ = genie.update(Message::Filter(0, Filtering::Add(rule)));
        assert_ne!(genie.exons.as_ref().unwrap().number, before);
    }
}
