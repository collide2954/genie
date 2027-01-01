//! The table of the reads that have each variant of a variant track, under the tracks. Each read
//! track has a column. With a track of a normal sample, the table shows which variants are only in
//! the other samples, as in a tumor.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::thread;

use genie_core::support::{Origin, Support, origin};
use genie_core::{Span, Target, grouped};
use genie_formats::fields::Rule;
use iced::futures::channel::mpsc;
use iced::futures::{SinkExt, StreamExt};
use iced::widget::text::Wrapping;
use iced::widget::{column, container, row, text};
use iced::{Alignment, Element, Length, Task};

use super::exons::read_tracks;
use super::rows::{self, Line};
use super::view::hairline;
use super::{Genie, Message, Session};
use crate::button::button;
use crate::icon::{self, Icon};
use crate::paths::{self, file_name};
use crate::theme::tokens;
use crate::track::around::{Input, Progress};
use crate::track::support::{Job, MOST, Row, Table, read};
use crate::track::{self, Keep, Options, Track};
use crate::{font, style};

const NO_READS: &str = "Open a BAM or CRAM file to see its reads at the variants.";
const NO_VARIANTS: &str = "The file has no variant with bases that passes the filter.";
const NONE_ONLY: &str = "No variant is only in the other samples.";
/// The words in the name of a track that mark the normal sample.
const NORMAL_WORDS: [&str; 4] = ["normal", "germline", "control", "blood"];
/// The most tracks that the bar has a button for.
const CHOICES: usize = 4;
/// The most rows that the table shows. The file of an export has all of them.
const SHOWN: usize = 500;
const COLUMNS: [(&str, f32); 3] = [("Place", 170.0), ("Change", 150.0), ("ID", 110.0)];
const TRACK_WIDTH: f32 = 160.0;
const ORIGIN_WIDTH: f32 = 110.0;

/// The numbers of the readings, so that the rows of an earlier reading do not come into a table.
static READINGS: AtomicU64 = AtomicU64::new(0);

#[derive(Debug, Clone, PartialEq)]
pub enum Supporting {
    /// Shows the reads at the variants of a track, or closes the table when it shows them.
    Open(u64),
    Close,
    /// Takes a read track as the normal sample, or takes none when it is that track.
    Normal(u64),
    /// Shows the variants that are only in the other samples, or all variants.
    Only,
    Sort(usize),
    Go(usize),
    Progress(u64, Progress),
    Read(u64, Result<Arc<Table>, String>),
    Export,
    ExportPicked(Option<PathBuf>),
}

/// The sources of the rows of a table. They are the rules of the filter of the variant track, and
/// each read track with its options and its rules.
#[derive(Debug, Clone, PartialEq)]
struct Inputs {
    rules: Vec<Rule>,
    reads: Vec<(u64, Options, Vec<Rule>)>,
}

/// The table for a variant track.
#[derive(Debug)]
pub(super) struct SupportTable {
    track: u64,
    normal: Option<u64>,
    only: bool,
    sort: Option<(usize, bool)>,
    chosen: Option<usize>,
    number: u64,
    stop: Arc<AtomicBool>,
    inputs: Option<Inputs>,
    found: Option<usize>,
    done: usize,
    table: Option<Result<Arc<Table>, String>>,
}

impl Drop for SupportTable {
    /// Stops the reading of a table that closes.
    fn drop(&mut self) {
        self.stop.store(true, Ordering::Relaxed);
    }
}

/// The read track whose name shows that it is of a normal sample.
fn guess(session: &Session) -> Option<u64> {
    let normal = |track: &&Track| {
        let name = track.name.to_lowercase();
        NORMAL_WORDS.iter().any(|word| name.contains(word))
    };
    read_tracks(session).find(normal).map(|track| track.id)
}

impl SupportTable {
    fn new(track: u64, normal: Option<u64>) -> Self {
        Self {
            track,
            normal,
            only: false,
            sort: None,
            chosen: None,
            number: 0,
            stop: Arc::new(AtomicBool::new(false)),
            inputs: None,
            found: None,
            done: 0,
            table: None,
        }
    }

    fn shown(&self) -> Option<&Table> {
        self.table.as_ref()?.as_ref().ok().map(Arc::as_ref)
    }

    /// The place of the normal track in the columns of the read tracks.
    fn normal_column(&self, session: &Session) -> Option<usize> {
        let normal = self.normal?;
        let mut tracks = read_tracks(session);
        let place = tracks.position(|track| track.id == normal)?;
        // Without another track, there is nothing to compare with.
        (read_tracks(session).count() > 1).then_some(place)
    }

    /// The rows in their order, for the rows that show.
    fn rows(&self, table: &Table, normal: Option<usize>) -> Vec<usize> {
        let rows = &table.rows;
        let mut order: Vec<usize> = (0..rows.len())
            .filter(|row| {
                !self.only || normal.is_none() || from(&rows[*row], normal) == Some(Origin::Somatic)
            })
            .collect();
        let share = |row: usize, track: usize| {
            let support = rows[row].support.get(track).copied().flatten();
            support.and_then(Support::share).unwrap_or(-1.0)
        };
        let Some((column, down)) = self.sort else {
            return order;
        };
        let tracks = rows.first().map_or(0, |row| row.support.len());
        order.sort_by(|a, b| {
            let (one, other) = (&rows[*a], &rows[*b]);
            let order = match column {
                0 => (one.contig, one.span.start()).cmp(&(other.contig, other.span.start())),
                1 => change(one).cmp(&change(other)),
                2 => one.id.cmp(&other.id),
                _ if column - 3 < tracks => share(*a, column - 3).total_cmp(&share(*b, column - 3)),
                _ => from(other, normal).cmp(&from(one, normal)),
            };
            if down { order.reverse() } else { order }
        });
        order
    }
}

/// Where a variant comes from, when the table has a normal track.
fn from(row: &Row, normal: Option<usize>) -> Option<Origin> {
    let normal = normal?;
    let own = row
        .support
        .get(normal)
        .copied()
        .flatten()
        .unwrap_or_default();
    let others = row.support.iter().enumerate();
    let others = others.filter_map(|(track, support)| support.filter(|_| track != normal));
    Some(origin(own, others))
}

fn origin_words(origin: Origin) -> &'static str {
    match origin {
        Origin::Somatic => "Only in others",
        Origin::Germline => "In normal",
        Origin::Unsure => "Not sure",
        Origin::Unseen => "Few reads",
    }
}

/// The alleles of a variant, for example "A > G,T".
fn change(row: &Row) -> String {
    format!("{} > {}", row.reference, row.alternates.join(","))
}

/// The words about the reads of a track at a variant, for example "38.3 % · 23 of 60".
fn support_words(support: Option<Support>) -> String {
    match support.and_then(|support| Some((support, support.share()?))) {
        Some((support, share)) => format!(
            "{} · {} of {}",
            rows::percent(share),
            grouped(u64::from(support.alternate)),
            grouped(u64::from(support.depth))
        ),
        None => "no reads".to_owned(),
    }
}

fn inputs(session: &Session, table: &SupportTable) -> Option<Inputs> {
    let mut tracks = session.tracks.iter();
    let track = tracks.find(|track| track.id == table.track)?;
    if !track.source.has_variants() || track.lift.is_some() {
        return None;
    }
    Some(Inputs {
        rules: track.filter.rules.clone(),
        reads: read_tracks(session)
            .map(|track| (track.id, track.options, track.filter.rules.clone()))
            .collect(),
    })
}

fn job(session: &Session, table: &SupportTable) -> Option<Job> {
    let track = session
        .tracks
        .iter()
        .find(|track| track.id == table.track)?;
    let assembly = &session.reference.assembly;
    let reads = read_tracks(session)
        .map(|track| {
            (0..assembly.contigs().len())
                .map(|contig| {
                    let place = (assembly, contig);
                    let job = track::Job::of(&session.tracks, track, place, (1, 1))?;
                    Some(job.with_all_reads())
                })
                .collect()
        })
        .collect();
    Some(Job {
        variants: Input::of(track),
        keep: Keep::of(&session.tracks, track, &session.reference),
        reads,
        reference: Arc::clone(&session.reference),
    })
}

impl Genie {
    pub(super) fn supporting(&mut self, supporting: Supporting) -> Task<Message> {
        match supporting {
            Supporting::Open(id) => {
                self.close_menus();
                let open = (self.support.as_ref()).is_some_and(|table| table.track == id);
                self.close_panels();
                let normal = self.session.as_ref().and_then(guess);
                self.support = (!open).then(|| SupportTable::new(id, normal));
            }
            Supporting::Close => self.support = None,
            Supporting::Go(row) => return self.go_to_supported(row),
            Supporting::Export => return self.pick_support_file(),
            Supporting::ExportPicked(Some(path)) => return self.export_support(&path),
            Supporting::ExportPicked(None) => {}
            other => {
                if let Some(table) = &mut self.support {
                    update(table, other);
                }
            }
        }
        Task::none()
    }

    /// Counts the reads again when the filter or the read tracks changed. The table closes when
    /// its track closes.
    pub(super) fn refresh_support(&mut self) -> Task<Message> {
        let (Some(table), Some(session)) = (&mut self.support, &self.session) else {
            self.support = None;
            return Task::none();
        };
        let Some(inputs) = inputs(session, table) else {
            self.support = None;
            return Task::none();
        };
        if table.inputs.as_ref() == Some(&inputs) {
            return Task::none();
        }
        table.stop.store(true, Ordering::Relaxed);
        table.stop = Arc::new(AtomicBool::new(false));
        table.number = READINGS.fetch_add(1, Ordering::Relaxed) + 1;
        (table.found, table.done, table.table, table.chosen) = (None, 0, None, None);
        let waits = inputs.reads.is_empty();
        table.inputs = Some(inputs);
        let Some(job) = job(session, table).filter(|_| !waits) else {
            return Task::none();
        };
        let (number, stop) = (table.number, Arc::clone(&table.stop));
        let events = iced::stream::channel(16, async move |mut output| {
            let (sender, mut receiver) = mpsc::unbounded();
            thread::spawn(move || {
                let progress = sender.clone();
                let report = move |step| {
                    let _ = progress.unbounded_send(Supporting::Progress(number, step));
                };
                let result = read(&job, &stop, &report).map(Arc::new);
                let _ = sender.unbounded_send(Supporting::Read(number, result));
            });
            while let Some(event) = receiver.next().await {
                let _ = output.send(event).await;
            }
        });
        Task::run(events, Message::Support)
    }

    fn go_to_supported(&mut self, row: usize) -> Task<Message> {
        let Some(table) = &mut self.support else {
            return Task::none();
        };
        let found = table.shown().and_then(|table| table.rows.get(row));
        let Some((contig, span)) = found.map(|row| (row.contig, row.span)) else {
            return Task::none();
        };
        table.chosen = Some(row);
        self.go_to(Target {
            contig,
            span: Span::Region(span.expand(50, u64::MAX)),
        })
    }

    fn pick_support_file(&mut self) -> Task<Message> {
        let name = (self.support.as_ref())
            .and_then(|table| self.track_named(table.track))
            .unwrap_or_default();
        let dialog = rfd::AsyncFileDialog::new()
            .set_title("Export the reads at the variants")
            .set_file_name(format!("{name} reads.tsv"))
            .add_filter("Tab-separated values", &["tsv"]);
        let pick = async move { dialog.save_file().await.map(|file| file.path().to_owned()) };
        Task::perform(pick, |path| {
            Message::Support(Supporting::ExportPicked(path))
        })
    }

    /// Writes the rows that show to a file, in the order of the table.
    fn export_support(&mut self, path: &Path) -> Task<Message> {
        let (Some(panel), Some(session)) = (&self.support, &self.session) else {
            return Task::none();
        };
        let Some(table) = panel.shown() else {
            return Task::none();
        };
        let text = tsv(panel, table, session);
        match paths::replace(path, &text) {
            Ok(()) => self.inform(format!("Saved {}.", file_name(path))),
            Err(error) => {
                self.warn(format!("The table could not be saved. {error}"));
                Task::none()
            }
        }
    }

    pub(super) fn support_view<'a>(&'a self, session: &'a Session) -> Option<Element<'a, Message>> {
        let panel = self.support.as_ref()?;
        let track = session
            .tracks
            .iter()
            .find(|track| track.id == panel.track)?;
        let normal = panel.normal_column(session);
        let order = (panel.shown()).map_or_else(Vec::new, |table| panel.rows(table, normal));
        let body = match panel.shown() {
            Some(table) if !order.is_empty() => grid(
                panel,
                session,
                (table, &order),
                normal,
                self.main_width(session),
            ),
            _ => rows::empty(hint(panel, session)),
        };
        let header = bar(panel, session, &track.name, (order.len(), normal));
        Some(
            container(column![hairline(), header, body])
                .id("support-table")
                .width(Length::Fill)
                .height(super::table::HEIGHT)
                .style(|theme| container::background(tokens(theme).bar))
                .into(),
        )
    }
}

/// Changes a table with a message that needs no other part of genie.
fn update(table: &mut SupportTable, supporting: Supporting) {
    match supporting {
        Supporting::Normal(id) => table.normal = (table.normal != Some(id)).then_some(id),
        Supporting::Only => table.only = !table.only,
        Supporting::Sort(column) => table.sort = rows::next_sort(table.sort, column),
        Supporting::Progress(number, progress) if number == table.number => match progress {
            Progress::Found(rows, _) => table.found = Some(rows),
            Progress::Read(done) => table.done = done,
        },
        Supporting::Read(number, result) if number == table.number => table.table = Some(result),
        _ => {}
    }
}

/// The words in place of the rows, or nothing while the rows are on their way.
fn hint(panel: &SupportTable, session: &Session) -> Option<String> {
    if read_tracks(session).next().is_none() {
        return Some(NO_READS.to_owned());
    }
    let words = match panel.table.as_ref()? {
        Err(error) => error.clone(),
        Ok(table) if table.rows.is_empty() => NO_VARIANTS.to_owned(),
        Ok(_) => NONE_ONLY.to_owned(),
    };
    Some(words)
}

/// The table as tab-separated text, with the reads of each read track that have the variant, all
/// its reads there and the share. The positions count from 1.
fn tsv(panel: &SupportTable, table: &Table, session: &Session) -> String {
    let normal = panel.normal_column(session);
    let mut out = String::from("chrom\tpos\tid\tref\talt");
    for track in read_tracks(session) {
        let name = track.name.replace(['\t', '\n', '\r'], " ");
        let _ = write!(out, "\t{name} alt reads\t{name} reads\t{name} %");
    }
    if normal.is_some() {
        out.push_str("\tcompared with normal");
    }
    out.push('\n');
    for index in panel.rows(table, normal) {
        let row = &table.rows[index];
        let contig = &session.reference.assembly.contigs()[row.contig].name;
        let id = if row.id.is_empty() { "." } else { &row.id };
        let _ = write!(
            out,
            "{contig}\t{}\t{id}\t{}\t{}",
            row.span.start() + 1,
            row.reference,
            row.alternates.join(","),
        );
        for support in &row.support {
            match support.and_then(|support| Some((support, support.share()?))) {
                Some((support, share)) => {
                    let (alternate, depth) = (support.alternate, support.depth);
                    let _ = write!(out, "\t{alternate}\t{depth}\t{:.2}", share * 100.0);
                }
                None => out.push_str("\t0\t0\t."),
            }
        }
        if let Some(origin) = from(row, normal) {
            let _ = write!(out, "\t{}", origin_words(origin).to_lowercase());
        }
        out.push('\n');
    }
    out
}

/// The bar of the table, with the choice of the normal track, the counts and the buttons.
fn bar<'a>(
    panel: &'a SupportTable,
    session: &'a Session,
    name: &str,
    (count, normal): (usize, Option<usize>),
) -> Element<'a, Message> {
    let choices = read_tracks(session).take(CHOICES).map(|track| {
        button(text(track.name.as_str()).size(12).wrapping(Wrapping::None))
            .padding([3, 7])
            .style(if panel.normal == Some(track.id) {
                style::chosen
            } else {
                style::ghost
            })
            .on_press(Message::Support(Supporting::Normal(track.id)))
            .into()
    });
    let several = read_tracks(session).count() > 1;
    let normals = several.then(|| {
        row![
            text("Normal").size(11).style(style::muted),
            row(choices).spacing(2)
        ]
        .spacing(4)
        .align_y(Alignment::Center)
    });
    let waits = || rows::progress(panel.done, panel.found, "variants");
    let words = panel.shown().map_or_else(waits, |table| {
        let all = grouped(table.rows.len() as u64);
        let mut words = if panel.only && normal.is_some() {
            format!("{} of {all} variants", grouped(count as u64))
        } else {
            format!("{all} variants")
        };
        if table.more {
            let _ = write!(words, " · the first {} of the file", grouped(MOST as u64));
        }
        if count > SHOWN {
            let _ = write!(words, " · {SHOWN} show");
        }
        words
    });
    let only = normal.map(|_| {
        button(text("Only in others").size(12))
            .padding([3, 8])
            .style(if panel.only {
                style::chosen
            } else {
                style::ghost
            })
            .on_press(Message::Support(Supporting::Only))
    });
    row![
        text(format!("Variant reads · {name}"))
            .font(font::UI_STRONG)
            .size(12)
            .wrapping(Wrapping::None),
    ]
    .push(normals)
    .push(
        container(
            text(words)
                .size(11)
                .style(style::muted)
                .wrapping(Wrapping::None),
        )
        .width(Length::Fill)
        .clip(true),
    )
    .push(only)
    .push(
        button(text("Export…").size(12))
            .padding([3, 8])
            .style(style::ghost)
            .on_press_maybe((count > 0).then_some(Message::Support(Supporting::Export))),
    )
    .push(
        button(icon::view(Icon::Close, 12.0))
            .width(20)
            .height(20)
            .padding(0)
            .style(style::ghost)
            .on_press(Message::Support(Supporting::Close)),
    )
    .spacing(8)
    .align_y(Alignment::Center)
    .padding([4, 8])
    .into()
}

/// The rows of the table, with a column for each read track, and one for the comparison with the
/// normal track.
fn grid<'a>(
    panel: &'a SupportTable,
    session: &'a Session,
    (table, order): (&'a Table, &[usize]),
    normal: Option<usize>,
    width: f32,
) -> Element<'a, Message> {
    let mut columns: Vec<(String, f32)> = COLUMNS
        .iter()
        .map(|(name, width)| ((*name).to_owned(), *width))
        .collect();
    columns.extend(read_tracks(session).map(|track| (track.name.clone(), TRACK_WIDTH)));
    if normal.is_some() {
        columns.push(("Found".to_owned(), ORIGIN_WIDTH));
    }
    let counting = session.counting();
    let lines = order.iter().take(SHOWN).map(|&index| {
        let row = &table.rows[index];
        let contig = &session.reference.assembly.contigs()[row.contig].name;
        let mut cells = vec![
            format!("{contig}:{}", counting.place(row.span.start())),
            change(row),
            row.id.clone(),
        ];
        cells.extend(row.support.iter().copied().map(support_words));
        cells.extend(from(row, normal).map(|origin| origin_words(origin).to_owned()));
        Line {
            cells,
            chosen: panel.chosen == Some(index),
            go: Message::Support(Supporting::Go(index)),
        }
    });
    let sorts = |column| Message::Support(Supporting::Sort(column));
    rows::grid(columns, lines, width, panel.sort, sorts)
}

#[cfg(test)]
pub(super) mod tests {
    use std::sync::Arc;
    use std::sync::atomic::AtomicBool;

    use genie_core::alignment::Op;
    use iced_test::simulator;

    use super::{Supporting, job, read};
    use crate::app::tests::{bounds_of, is_loading_in};
    use crate::app::{Change, Genie, Message};
    use crate::scratch::{Scratch, read as aligned};

    const VCF: &str = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n\
                       #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                       chr1\t101\trs1\tA\tG\t.\tPASS\t.\n\
                       chr1\t151\t.\tA\tG\t.\tPASS\t.\n\
                       chr1\t201\t.\tA\tATT\t.\tPASS\t.\n\
                       chr1\t301\t.\tA\t<DEL>\t.\tPASS\tEND=400;SVTYPE=DEL\n";

    /// The reads of a sample over the variants. Some reads have the G at 101, some the G at 151 and
    /// some the insertion after 201.
    fn sample(
        count: usize,
        first: usize,
        second: usize,
        inserted: usize,
    ) -> Vec<genie_core::alignment::Alignment> {
        (0..count)
            .map(|index| {
                let mut read = aligned(&format!("r{index}"), 90, 200, 0);
                read.bases = vec![b'A'; 200];
                if index < first {
                    read.bases[10] = b'G';
                }
                if index < second {
                    read.bases[60] = b'G';
                }
                if index < inserted {
                    read.cigar = vec![(Op::Match, 111), (Op::Insertion, 2), (Op::Match, 89)];
                    read.bases.splice(111..111, *b"TT");
                }
                read
            })
            .collect()
    }

    pub(in crate::app) fn genie(scratch: &Scratch) -> Genie {
        let mut genie = Genie::default();
        genie.settings.motion = false;
        let reference = scratch.reference(&[("chr1", &"A".repeat(1_000))]);
        let _ = genie.update(Message::Opened(Ok(reference)));
        let _ = genie.update(Message::Resized(1_000.0));
        // The first variant is only in the tumor, and the second one is in both samples.
        let tumor = scratch.bam("tumor.bam", ("chr1", 1_000), &sample(20, 8, 10, 5));
        let normal = scratch.bam("normal.bam", ("chr1", 1_000), &sample(12, 0, 6, 0));
        for file in [scratch.file("calls.vcf", VCF), tumor, normal] {
            let source = crate::track::open(file).unwrap();
            let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
        }
        genie
    }

    /// Counts the reads at once, as the task of the table would.
    pub(in crate::app) fn read_now(genie: &mut Genie) {
        let (session, panel) = (
            genie.session.as_ref().unwrap(),
            genie.support.as_ref().unwrap(),
        );
        let job = job(session, panel).unwrap();
        let result = read(&job, &AtomicBool::new(false), &|_| {}).map(Arc::new);
        let number = panel.number;
        send(genie, Supporting::Read(number, result));
    }

    fn send(genie: &mut Genie, supporting: Supporting) {
        let _ = genie.update(Message::Support(supporting));
    }

    fn shows(genie: &Genie, words: &str) -> bool {
        simulator(genie.view()).find(words).is_ok()
    }

    #[test]
    fn the_table_compares_the_tumor_with_the_normal_sample() {
        let scratch = Scratch::new("support-table");
        let mut genie = genie(&scratch);
        let _ = genie.update(Message::TrackMenu(0, iced::Point::new(100.0, 40.0)));
        assert!(shows(&genie, "Variant reads"));
        send(&mut genie, Supporting::Open(0));
        assert!(is_loading_in(&genie, "support-table"));
        let place = bounds_of(&genie, "support-table");
        read_now(&mut genie);
        assert!(!is_loading_in(&genie, "support-table"));
        assert_eq!(bounds_of(&genie, "support-table"), place);
        // The symbolic deletion has no bases to compare.
        assert!(shows(&genie, "Variant reads · calls.vcf") && shows(&genie, "3 variants"));
        for words in [
            "chr1:101",
            "A > G",
            "rs1",
            "40.0 % · 8 of 20",
            "0.0 % · 0 of 12",
        ] {
            assert!(shows(&genie, words), "{words}");
        }
        for words in [
            "50.0 % · 10 of 20",
            "50.0 % · 6 of 12",
            "25.0 % · 5 of 20",
            "In normal",
        ] {
            assert!(shows(&genie, words), "{words}");
        }
        send(&mut genie, Supporting::Only);
        assert!(shows(&genie, "2 of 3 variants") && !shows(&genie, "In normal"));
        // Without a normal track, the table has no comparison and shows all variants.
        let normal = genie.support.as_ref().unwrap().normal.unwrap();
        send(&mut genie, Supporting::Normal(normal));
        assert!(!shows(&genie, "In normal") && shows(&genie, "3 variants"));
        send(&mut genie, Supporting::Go(0));
        let view = genie.session.as_ref().unwrap().view(0).1.visible();
        assert_eq!((view.start(), view.end()), (50, 151));
    }

    #[test]
    fn the_table_exports_the_reads_of_each_sample() {
        let scratch = Scratch::new("support-export");
        let mut genie = genie(&scratch);
        send(&mut genie, Supporting::Open(0));
        read_now(&mut genie);
        // The column of the tumor sorts the largest share first.
        send(&mut genie, Supporting::Sort(3));
        let path = scratch.file("reads.tsv", "");
        send(&mut genie, Supporting::ExportPicked(Some(path.clone())));
        let text = std::fs::read_to_string(&path).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(
            lines[0],
            "chrom\tpos\tid\tref\talt\ttumor.bam alt reads\ttumor.bam reads\ttumor.bam %\t\
             normal.bam alt reads\tnormal.bam reads\tnormal.bam %\tcompared with normal"
        );
        assert_eq!(
            lines[1],
            "chr1\t151\t.\tA\tG\t10\t20\t50.00\t6\t12\t50.00\tin normal"
        );
        assert_eq!(
            lines[2],
            "chr1\t101\trs1\tA\tG\t8\t20\t40.00\t0\t12\t0.00\tonly in others"
        );
        assert_eq!(
            lines[3],
            "chr1\t201\t.\tA\tATT\t5\t20\t25.00\t0\t12\t0.00\tonly in others"
        );
        assert_eq!(lines.len(), 4);
    }

    #[test]
    fn the_table_follows_its_tracks() {
        let scratch = Scratch::new("support-tracks");
        let mut genie = genie(&scratch);
        send(&mut genie, Supporting::Open(0));
        let before = genie.support.as_ref().unwrap().number;
        for track in [1, 2] {
            let _ = genie.update(Message::TrackChanged(track, Change::Remove));
        }
        assert_ne!(genie.support.as_ref().unwrap().number, before);
        assert!(shows(&genie, super::NO_READS));
        let _ = genie.update(Message::TrackChanged(0, Change::Remove));
        assert!(genie.support.is_none());
    }
}
