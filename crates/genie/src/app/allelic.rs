//! The table of the expression of the two alleles of each gene, under the tracks. The reads of an
//! RNA track over the heterozygous SNVs of a sample tell which allele they come from.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering as Atomic};
use std::thread;

use genie_core::allelic::{Counts, LEAST_READS, is_unbalanced};
use genie_core::{Region, Span, Target, grouped};
use genie_formats::fields::Rule;
use iced::futures::channel::mpsc;
use iced::futures::{SinkExt, StreamExt};
use iced::widget::text::Wrapping;
use iced::widget::{column, container, row, text, text_input};
use iced::{Alignment, Element, Length, Task};

use super::exons::names;
use super::rows::{self, Line};
use super::view::hairline;
use super::{Genie, Message, Session};
use crate::button::button;
use crate::icon::{self, Icon};
use crate::paths::{self, file_name};
use crate::theme::tokens;
use crate::track::allelic::{Expression, Gene, Job, Snv, read};
use crate::track::around::{Input, Progress, can_profile};
use crate::track::exons::Wanted;
use crate::track::{self, Content, Keep, Options, Track, can_phase, phase_sample};
use crate::{font, style};

const NO_VARIANTS: &str = "Open a VCF file with the genotypes of the sample.";
const NO_GENES: &str = "Open a gene track, such as GENCODE, to count the reads of each gene.";
const TYPE_GENES: &str =
    "A file is on a server. Type the names of genes, with spaces between them, and push Enter.";
const NO_HETS: &str = "No gene has a heterozygous SNV of the sample in an exon.";
const NONE_UNBALANCED: &str = "No gene has alleles out of balance.";
/// The most rows that the table shows. The file of an export has all of them.
const SHOWN: usize = 500;
/// The most samples that the bar has a button for.
const CHOICES: usize = 4;
const GENES_WIDTH: f32 = 160.0;
const GENE_COLUMNS: [(&str, f32); 8] = [
    ("Gene", 130.0),
    ("Place", 210.0),
    ("SNVs", 60.0),
    ("Reads of", 170.0),
    ("Reads", 110.0),
    ("Larger allele", 100.0),
    ("p", 80.0),
    ("Corrected p", 100.0),
];
const SNV_COLUMNS: [(&str, f32); 7] = [
    ("Place", 170.0),
    ("ID", 120.0),
    ("Gene", 130.0),
    ("Change", 80.0),
    ("Reads", 110.0),
    ("Reference", 90.0),
    ("p", 80.0),
];

/// The numbers of the readings, so that the rows of an earlier reading do not come into a table.
static READINGS: AtomicU64 = AtomicU64::new(0);

#[derive(Debug, Clone, PartialEq)]
pub enum Balancing {
    /// Shows the alleles in the reads of a track, or closes the table when it shows them.
    Open(u64),
    Close,
    /// The text of the field with the genes.
    Genes(String),
    /// Reads the genes in the field.
    Apply,
    /// Takes another sample of the variant track, by its place in the file.
    Sample(usize),
    /// Shows the SNVs in place of the genes, or the genes again.
    Snvs,
    /// Shows only the genes out of balance, or all genes.
    Unbalanced,
    Sort(usize),
    Go(usize),
    Progress(u64, Progress),
    Read(u64, Result<Arc<Expression>, String>),
    Export,
    ExportPicked(Option<PathBuf>),
}

/// The sources of the rows of a table.
#[derive(Debug, Clone, PartialEq)]
struct Inputs {
    reads: (Options, Vec<Rule>),
    /// The variant track with its filter and the sample.
    variants: Option<(u64, Vec<Rule>, usize)>,
    /// The gene track with its filter, and the names of the genes.
    genes: Option<(u64, Vec<Rule>)>,
    names: Vec<String>,
}

/// The table for a read track.
#[derive(Debug)]
pub(super) struct AlleleTable {
    track: u64,
    draft: String,
    names: Vec<String>,
    /// The sample that somebody picked. Without one, it is the sample of the reads.
    sample: Option<usize>,
    snvs: bool,
    unbalanced: bool,
    /// The column that sorts the rows, and whether its largest value comes first.
    sort: Option<(usize, bool)>,
    chosen: Option<usize>,
    number: u64,
    stop: Arc<AtomicBool>,
    inputs: Option<Inputs>,
    found: Option<usize>,
    done: usize,
    result: Option<Result<Arc<Expression>, String>>,
}

impl Drop for AlleleTable {
    /// Stops the reading of a table that closes.
    fn drop(&mut self) {
        self.stop.store(true, Atomic::Relaxed);
    }
}

/// The variant track with the genotypes, which is the first shown one with samples.
fn variant_track(session: &Session) -> Option<&Track> {
    let mut tracks = session.tracks.iter().filter(|track| !track.hidden);
    tracks.find(|track| can_phase(track))
}

/// The gene track, which is the first shown one with exons in view. Without one, it is the first
/// track that can have genes.
fn gene_track(session: &Session) -> Option<&Track> {
    let tracks = || {
        let shown = session.tracks.iter().filter(|track| !track.hidden);
        shown.filter(|track| can_profile(track))
    };
    let (contig, _) = session.view(0);
    let has_exons = |track: &&Track| {
        let data = track.slot(0).data(contig).map(|data| &data.content);
        let Some(Content::Features(annotation)) = data else {
            return false;
        };
        let mut features = annotation.features.iter();
        features.any(|feature| feature.blocks().len() > 1)
    };
    tracks().find(has_exons).or_else(|| tracks().next())
}

fn unbalanced(gene: &Gene) -> bool {
    is_unbalanced(gene.counts, gene.adjusted)
}

/// The share of the reference allele in the reads of an SNV.
fn reference(counts: Counts) -> f64 {
    f64::from(counts.0[0]) / f64::from(counts.total().max(1))
}

impl AlleleTable {
    fn new(track: u64) -> Self {
        Self {
            track,
            draft: String::new(),
            names: Vec::new(),
            sample: None,
            snvs: false,
            unbalanced: false,
            sort: None,
            chosen: None,
            number: 0,
            stop: Arc::new(AtomicBool::new(false)),
            inputs: None,
            found: None,
            done: 0,
            result: None,
        }
    }

    fn shown(&self) -> Option<&Expression> {
        self.result.as_ref()?.as_ref().ok().map(Arc::as_ref)
    }

    fn reads<'a>(&self, session: &'a Session) -> Option<&'a Track> {
        let mut tracks = session.tracks.iter();
        tracks.find(|track| track.id == self.track && track.lift.is_none())
    }

    /// The sample of the variant track whose heterozygous SNVs count.
    fn sample(&self, reads: &Track, variants: &Track) -> usize {
        let guess = || phase_sample(&reads.source, &variants.source);
        let count = variants.source.samples().len();
        let picked = self.sample.filter(|sample| *sample < count);
        picked.unwrap_or_else(guess)
    }

    fn inputs(&self, session: &Session) -> Option<Inputs> {
        let reads = self.reads(session)?;
        let variants = variant_track(session);
        Some(Inputs {
            reads: (reads.options, reads.filter.rules.clone()),
            variants: variants.map(|track| {
                let sample = self.sample(reads, track);
                (track.id, track.filter.rules.clone(), sample)
            }),
            genes: gene_track(session).map(|track| (track.id, track.filter.rules.clone())),
            names: self.names.clone(),
        })
    }

    /// Whether the table waits for the names of genes, because one of its files is on a server.
    fn needs_names(&self, session: &Session) -> bool {
        let tracks = [
            self.reads(session),
            variant_track(session),
            gene_track(session),
        ];
        let mut tracks = tracks.into_iter().flatten();
        self.names.is_empty() && tracks.any(|track| track.source.data().is_remote())
    }

    /// The rows in their order. Without a sort column, the smallest p comes first.
    fn rows(&self, found: &Expression) -> Vec<usize> {
        if self.snvs {
            return self.snv_rows(&found.snvs);
        }
        let genes = &found.genes;
        let mut order: Vec<usize> = (0..genes.len())
            .filter(|row| !self.unbalanced || unbalanced(&genes[*row]))
            .collect();
        let (column, down) = self.sort.unwrap_or((7, false));
        order.sort_by(|a, b| {
            let (one, other) = (&genes[*a], &genes[*b]);
            let place = |gene: &Gene| (gene.contig, gene.span.start());
            let larger = |gene: &Gene| gene.counts.larger().unwrap_or(0.0);
            let order = match column {
                0 => one.name.cmp(&other.name),
                1 => place(one).cmp(&place(other)),
                2 => one.snvs.cmp(&other.snvs),
                3 => one.at.is_some().cmp(&other.at.is_some()),
                4 => one.counts.total().cmp(&other.counts.total()),
                5 => larger(one).total_cmp(&larger(other)),
                _ => one.p.total_cmp(&other.p),
            };
            let order = if down { order.reverse() } else { order };
            order.then_with(|| place(one).cmp(&place(other)))
        });
        order
    }

    fn snv_rows(&self, snvs: &[Snv]) -> Vec<usize> {
        let mut order: Vec<usize> = (0..snvs.len()).collect();
        let (column, down) = self.sort.unwrap_or((6, false));
        order.sort_by(|a, b| {
            let (one, other) = (&snvs[*a], &snvs[*b]);
            let place = |snv: &Snv| (snv.contig, snv.position);
            let order = match column {
                0 => place(one).cmp(&place(other)),
                1 => one.id.cmp(&other.id),
                2 => one.gene.cmp(&other.gene),
                3 => one.bases.cmp(&other.bases),
                4 => one.counts.total().cmp(&other.counts.total()),
                5 => reference(one.counts).total_cmp(&reference(other.counts)),
                _ => one.p.total_cmp(&other.p),
            };
            let order = if down { order.reverse() } else { order };
            order.then_with(|| place(one).cmp(&place(other)))
        });
        order
    }
}

fn job(session: &Session, table: &AlleleTable, inputs: &Inputs) -> Option<Job> {
    let (reads, variants, genes) = (
        table.reads(session)?,
        variant_track(session)?,
        gene_track(session)?,
    );
    let assembly = &session.reference.assembly;
    let load = |contig| {
        let job = track::Job::of(&session.tracks, reads, (assembly, contig), (1, 1))?;
        Some(job.with_all_reads())
    };
    Some(Job {
        wanted: Wanted {
            features: Input::of(genes),
            rules: genes.filter.rules.clone(),
            genes: inputs.names.clone(),
        },
        variants: Input::of(variants),
        keep: Keep::of(&session.tracks, variants, &session.reference),
        sample: table.sample(reads, variants),
        reads: (0..assembly.contigs().len()).map(load).collect(),
        reference: Arc::clone(&session.reference),
    })
}

impl Genie {
    pub(super) fn balancing(&mut self, balancing: Balancing) -> Task<Message> {
        match balancing {
            Balancing::Open(id) => {
                self.close_menus();
                let open = (self.alleles.as_ref()).is_some_and(|table| table.track == id);
                self.close_panels();
                self.alleles = (!open).then(|| AlleleTable::new(id));
            }
            Balancing::Close => self.alleles = None,
            Balancing::Go(row) => return self.go_to_allele(row),
            Balancing::Export => return self.pick_allele_file(),
            Balancing::ExportPicked(Some(path)) => return self.export_alleles(&path),
            Balancing::ExportPicked(None) => {}
            other => {
                if let Some(table) = &mut self.alleles {
                    change(table, other);
                }
            }
        }
        Task::none()
    }

    /// Reads the genes again when a track, its filter, the sample or the names changed. The table
    /// closes when its read track closes.
    pub(super) fn refresh_alleles(&mut self) -> Task<Message> {
        let (Some(table), Some(session)) = (&mut self.alleles, &self.session) else {
            self.alleles = None;
            return Task::none();
        };
        let Some(inputs) = table.inputs(session) else {
            self.alleles = None;
            return Task::none();
        };
        if table.inputs.as_ref() == Some(&inputs) {
            return Task::none();
        }
        table.stop.store(true, Atomic::Relaxed);
        table.stop = Arc::new(AtomicBool::new(false));
        table.number = READINGS.fetch_add(1, Atomic::Relaxed) + 1;
        (table.found, table.done, table.result, table.chosen) = (None, 0, None, None);
        let waits = table.needs_names(session);
        let job = job(session, table, &inputs).filter(|_| !waits);
        table.inputs = Some(inputs);
        let Some(job) = job else {
            return Task::none();
        };
        let (number, stop) = (table.number, Arc::clone(&table.stop));
        let events = iced::stream::channel(16, async move |mut output| {
            let (sender, mut receiver) = mpsc::unbounded();
            thread::spawn(move || {
                let progress = sender.clone();
                let report = move |step| {
                    let _ = progress.unbounded_send(Balancing::Progress(number, step));
                };
                let result = read(&job, &stop, &report).map(Arc::new);
                let _ = sender.unbounded_send(Balancing::Read(number, result));
            });
            while let Some(event) = receiver.next().await {
                let _ = output.send(event).await;
            }
        });
        Task::run(events, Message::Alleles)
    }

    fn go_to_allele(&mut self, row: usize) -> Task<Message> {
        let Some(table) = &mut self.alleles else {
            return Task::none();
        };
        let place = table.shown().and_then(|found| {
            if table.snvs {
                let snv = found.snvs.get(row)?;
                let base = Region::between(snv.position, snv.position + 1);
                return Some((snv.contig, base.expand(50, u64::MAX)));
            }
            let gene = found.genes.get(row)?;
            Some((
                gene.contig,
                gene.span.expand(gene.span.len() / 20, u64::MAX),
            ))
        });
        let Some((contig, region)) = place else {
            return Task::none();
        };
        table.chosen = Some(row);
        self.go_to(Target {
            contig,
            span: Span::Region(region),
        })
    }

    fn pick_allele_file(&mut self) -> Task<Message> {
        let name = (self.alleles.as_ref())
            .and_then(|table| self.track_named(table.track))
            .unwrap_or_default();
        let dialog = rfd::AsyncFileDialog::new()
            .set_title("Export the expression of the alleles")
            .set_file_name(format!("{name} alleles.tsv"))
            .add_filter("Tab-separated values", &["tsv"]);
        let pick = async move { dialog.save_file().await.map(|file| file.path().to_owned()) };
        Task::perform(pick, |path| Message::Alleles(Balancing::ExportPicked(path)))
    }

    /// Writes the rows of the table to a file, in the order of the table.
    fn export_alleles(&mut self, path: &Path) -> Task<Message> {
        let (Some(table), Some(session)) = (&self.alleles, &self.session) else {
            return Task::none();
        };
        let Some(found) = table.shown() else {
            return Task::none();
        };
        let text = tsv(table, found, session);
        match paths::replace(path, &text) {
            Ok(()) => self.inform(format!("Saved {}.", file_name(path))),
            Err(error) => {
                self.warn(format!("The table could not be saved. {error}"));
                Task::none()
            }
        }
    }

    pub(super) fn allele_view<'a>(&'a self, session: &'a Session) -> Option<Element<'a, Message>> {
        let table = self.alleles.as_ref()?;
        let track = table.reads(session)?;
        let order = table.shown().map(|found| table.rows(found));
        let order = order.unwrap_or_default();
        let body = match table.shown() {
            Some(found) if !order.is_empty() => {
                grid(table, session, (found, &order), self.main_width(session))
            }
            _ => container(text(hint(table, session)).size(11).style(style::muted))
                .padding([4, 8])
                .height(Length::Fill)
                .into(),
        };
        let header = bar(table, session, track, order.len());
        Some(
            container(column![hairline(), header, body])
                .id("allele-table")
                .width(Length::Fill)
                .height(super::table::HEIGHT)
                .style(|theme| container::background(tokens(theme).bar))
                .into(),
        )
    }
}

/// Changes a table with a message that needs no other part of genie.
fn change(table: &mut AlleleTable, balancing: Balancing) {
    match balancing {
        Balancing::Genes(text) => table.draft = text,
        Balancing::Apply => table.names = names(&table.draft),
        Balancing::Sample(sample) => table.sample = Some(sample),
        Balancing::Snvs => {
            table.snvs = !table.snvs;
            (table.sort, table.chosen) = (None, None);
        }
        Balancing::Unbalanced => table.unbalanced = !table.unbalanced,
        Balancing::Sort(column) => table.sort = rows::next_sort(table.sort, column),
        Balancing::Progress(number, progress) if number == table.number => match progress {
            Progress::Found(genes, _) => table.found = Some(genes),
            Progress::Read(done) => table.done = done,
        },
        Balancing::Read(number, result) if number == table.number => table.result = Some(result),
        _ => {}
    }
}

/// The words in place of the rows.
fn hint(table: &AlleleTable, session: &Session) -> String {
    if variant_track(session).is_none() {
        return NO_VARIANTS.to_owned();
    }
    if gene_track(session).is_none() {
        return NO_GENES.to_owned();
    }
    if table.needs_names(session) {
        return TYPE_GENES.to_owned();
    }
    match (&table.result, table.found) {
        (Some(Err(error)), _) => error.clone(),
        (Some(Ok(found)), _) if found.found == 0 => NO_HETS.to_owned(),
        (Some(Ok(found)), _) if found.genes.is_empty() => {
            format!("No gene has {LEAST_READS} reads or more over a heterozygous SNV.")
        }
        (Some(Ok(_)), _) => NONE_UNBALANCED.to_owned(),
        (None, Some(genes)) => format!(
            "Counting the reads… {} of {} genes",
            grouped(table.done as u64),
            grouped(genes as u64)
        ),
        (None, None) => "Finding the heterozygous SNVs…".to_owned(),
    }
}

/// The words about the reads that a gene counts.
fn basis(gene: &Gene, session: &Session) -> String {
    match gene.at {
        Some(position) => format!("SNV at {}", session.counting().place(position)),
        None => "2 haplotypes".to_owned(),
    }
}

fn change_words(snv: &Snv) -> String {
    let [reference, other] = snv.bases.map(char::from);
    format!("{reference} > {other}")
}

fn pair(counts: Counts) -> String {
    let [first, second] = counts.0.map(|count| grouped(u64::from(count)));
    format!("{first} : {second}")
}

/// The table as tab-separated text. The positions count from 1.
fn tsv(table: &AlleleTable, found: &Expression, session: &Session) -> String {
    let contig = |contig: usize| &session.reference.assembly.contigs()[contig].name;
    let order = table.rows(found);
    if table.snvs {
        let mut out = String::from("chrom\tpos\tid\tref\talt\tgene\tref reads\talt reads\tp\n");
        for snv in order.into_iter().map(|row| &found.snvs[row]) {
            let ([first, second], [reference, other]) = (snv.counts.0, snv.bases.map(char::from));
            let id = if snv.id.is_empty() { "." } else { &snv.id };
            let _ = writeln!(
                out,
                "{}\t{}\t{id}\t{reference}\t{other}\t{}\t{first}\t{second}\t{:e}",
                contig(snv.contig),
                snv.position + 1,
                snv.gene,
                snv.p
            );
        }
        return out;
    }
    let mut out = String::from(
        "gene\tchrom\tstart\tend\tSNVs\tcounted\treads 1\treads 2\tlarger share\tp\tcorrected p\n",
    );
    for gene in order.into_iter().map(|row| &found.genes[row]) {
        let [first, second] = gene.counts.0;
        let counted = match gene.at {
            Some(position) => format!("ref and alt at {}", position + 1),
            None => "haplotypes 1 and 2".to_owned(),
        };
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{counted}\t{first}\t{second}\t{:.4}\t{:e}\t{:e}",
            gene.name,
            contig(gene.contig),
            gene.span.start() + 1,
            gene.span.end(),
            gene.snvs,
            gene.counts.larger().unwrap_or(0.0),
            gene.p,
            gene.adjusted
        );
    }
    out
}

/// The words about the whole table.
fn summary(table: &AlleleTable, found: &Expression, rows: usize) -> String {
    let mut words = if table.snvs {
        format!("{} SNVs", grouped(found.snvs.len() as u64))
    } else {
        let some = found.genes.iter().filter(|gene| unbalanced(gene)).count();
        format!(
            "{} genes · {} out of balance",
            grouped(found.genes.len() as u64),
            grouped(some as u64)
        )
    };
    if let Some(share) = found.reference {
        let _ = write!(words, " · reference allele {}", rows::percent(share));
    }
    if rows > SHOWN {
        let _ = write!(words, " · {SHOWN} show");
    }
    words
}

fn toggle(label: &str, on: bool, message: Balancing) -> Element<'_, Message> {
    button(text(label).size(12).wrapping(Wrapping::None))
        .padding([3, 8])
        .style(if on { style::chosen } else { style::ghost })
        .on_press(Message::Alleles(message))
        .into()
}

/// The bar of the table, with the field for genes, the samples, the words and the buttons.
fn bar<'a>(
    table: &'a AlleleTable,
    session: &'a Session,
    track: &Track,
    count: usize,
) -> Element<'a, Message> {
    let variants = variant_track(session);
    let samples = variants.map(|variants| {
        let names = variants.source.samples();
        let chosen = table.sample(track, variants);
        // The buttons are of the samples around the chosen one.
        let first = chosen.saturating_sub(CHOICES / 2);
        let first = first.min(names.len().saturating_sub(CHOICES));
        let shown = names.iter().enumerate().skip(first).take(CHOICES);
        row(shown.map(|(sample, name)| toggle(name, sample == chosen, Balancing::Sample(sample))))
            .spacing(2)
    });
    let genes = text_input("Genes", &table.draft)
        .size(12)
        .padding([3, 8])
        .width(GENES_WIDTH)
        .style(style::locus)
        .on_input(|text| Message::Alleles(Balancing::Genes(text)))
        .on_submit(Message::Alleles(Balancing::Apply));
    let words = table
        .shown()
        .map_or_else(String::new, |found| summary(table, found, count));
    let filter =
        (!table.snvs).then(|| toggle("Out of balance", table.unbalanced, Balancing::Unbalanced));
    row![
        text(format!("Allele expression · {}", track.name))
            .font(font::UI_STRONG)
            .size(12)
            .wrapping(Wrapping::None),
        genes,
    ]
    .push(samples)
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
    .push(filter)
    .push(toggle("SNVs", table.snvs, Balancing::Snvs))
    .push(
        button(text("Export…").size(12))
            .padding([3, 8])
            .style(style::ghost)
            .on_press_maybe((count > 0).then_some(Message::Alleles(Balancing::Export))),
    )
    .push(
        button(icon::view(Icon::Close, 12.0))
            .width(20)
            .height(20)
            .padding(0)
            .style(style::ghost)
            .on_press(Message::Alleles(Balancing::Close)),
    )
    .spacing(8)
    .align_y(Alignment::Center)
    .padding([4, 8])
    .into()
}

/// The cells of the row of a gene or of an SNV.
fn cells(table: &AlleleTable, session: &Session, found: &Expression, row: usize) -> Vec<String> {
    let counting = session.counting();
    let contig = |contig: usize| &session.reference.assembly.contigs()[contig].name;
    if table.snvs {
        let snv = &found.snvs[row];
        return vec![
            format!("{}:{}", contig(snv.contig), counting.place(snv.position)),
            snv.id.clone(),
            snv.gene.clone(),
            change_words(snv),
            pair(snv.counts),
            rows::percent(reference(snv.counts)),
            rows::chance(snv.p),
        ];
    }
    let gene = &found.genes[row];
    vec![
        gene.name.clone(),
        format!("{}:{}", contig(gene.contig), counting.range(gene.span)),
        grouped(gene.snvs as u64),
        basis(gene, session),
        pair(gene.counts),
        rows::percent(gene.counts.larger().unwrap_or(0.0)),
        rows::chance(gene.p),
        rows::chance(gene.adjusted),
    ]
}

fn grid<'a>(
    table: &'a AlleleTable,
    session: &'a Session,
    (found, order): (&'a Expression, &[usize]),
    width: f32,
) -> Element<'a, Message> {
    let columns = if table.snvs {
        &SNV_COLUMNS[..]
    } else {
        &GENE_COLUMNS[..]
    };
    let columns = columns
        .iter()
        .map(|(name, width)| ((*name).to_owned(), *width));
    let lines = order.iter().take(SHOWN).map(|&index| Line {
        cells: cells(table, session, found, index),
        chosen: table.chosen == Some(index),
        go: Message::Alleles(Balancing::Go(index)),
    });
    let sorts = |column| Message::Alleles(Balancing::Sort(column));
    rows::grid(columns.collect(), lines, width, table.sort, sorts)
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;
    use std::sync::atomic::AtomicBool;

    use genie_core::alignment::{Alignment, Op};
    use iced_test::simulator;

    use super::{Balancing, job, read};
    use crate::app::{Change, Genie, Message};
    use crate::scratch::{Scratch, read as aligned};

    /// GENEA has exons at 1,000-1,200 and 2,000-2,200, and GENEB one at 5,000-5,300. GENEC has no
    /// SNV.
    const GENES: &str = "chr1\t1000\t2200\tGENEA\t0\t+\t1000\t2200\t0\t2\t200,200,\t0,1000,\n\
                         chr1\t5000\t5300\tGENEB\t0\t-\t5000\t5300\t0\t1\t300,\t0,\n\
                         chr1\t7000\t7300\tGENEC\t0\t-\t7000\t7300\t0\t1\t300,\t0,\n";
    /// Two phased SNVs in GENEA, one in its intron, and two SNVs in GENEB. The second sample is
    /// homozygous.
    const CALLS: &str = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=8000>\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"G\">\n\
        ##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"P\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n\
        chr1\t1101\trs1\tA\tG\t.\tPASS\t.\tGT:PS\t0|1:1101\t1/1:.\n\
        chr1\t1501\trs2\tA\tG\t.\tPASS\t.\tGT:PS\t0|1:1101\t1/1:.\n\
        chr1\t2101\trs3\tA\tG\t.\tPASS\t.\tGT:PS\t1|0:1101\t1/1:.\n\
        chr1\t5101\trs4\tA\tG\t.\tPASS\t.\tGT:PS\t0/1:.\t0/0:.\n\
        chr1\t5201\trs5\tA\tG\t.\tq10\t.\tGT:PS\t0/1:.\t0/1:.\n";

    /// A read of 50 bases with a G at a place, or with only A.
    fn plain(name: &str, start: u64, other: Option<u64>) -> Alignment {
        let mut read = aligned(name, start, 50, 0);
        read.bases = vec![b'A'; 50];
        if let Some(position) = other {
            read.bases[(position - start) as usize] = b'G';
        }
        read
    }

    /// Haplotype 1 of GENEA has 24 reads and haplotype 2 has 4. Eight reads go over the two SNVs.
    /// GENEB has 6 reads of each allele.
    fn reads() -> Vec<Alignment> {
        let mut reads: Vec<Alignment> = Vec::new();
        for number in 0..8 {
            let mut read = aligned(&format!("both{number}"), 1_080, 50, 0);
            read.cigar = vec![(Op::Match, 25), (Op::Skip, 975), (Op::Match, 25)];
            read.bases = vec![b'A'; 50];
            // The first SNV is at 20 in the read, and the second one is at 45.
            read.bases[45] = b'G';
            reads.push(read);
        }
        for number in 0..16 {
            reads.push(plain(&format!("one{number}"), 1_090, None));
        }
        for number in 0..4 {
            reads.push(plain(&format!("two{number}"), 1_095, Some(1_100)));
        }
        for number in 0..6 {
            reads.push(plain(&format!("ref{number}"), 5_090, None));
            reads.push(plain(&format!("alt{number}"), 5_091, Some(5_100)));
        }
        reads.sort_by_key(|read| read.start);
        reads
    }

    fn genie(scratch: &Scratch) -> Genie {
        let mut genie = Genie::default();
        genie.settings.motion = false;
        let reference = scratch.reference(&[("chr1", &"A".repeat(8_000))]);
        let _ = genie.update(Message::Opened(Ok(reference)));
        let _ = genie.update(Message::Resized(1_400.0));
        let files = [
            scratch.bam("rna.bam", ("chr1", 8_000), &reads()),
            scratch.file("genes.bed", GENES),
            scratch.file("calls.vcf", CALLS),
        ];
        for file in files {
            let source = crate::track::open(file).unwrap();
            let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
        }
        genie.load_now();
        genie
    }

    fn send(genie: &mut Genie, balancing: Balancing) {
        let _ = genie.update(Message::Alleles(balancing));
    }

    /// Counts the reads now, as the thread of the table does.
    fn read_now(genie: &mut Genie) {
        let session = genie.session.as_ref().unwrap();
        let table = genie.alleles.as_ref().unwrap();
        let job = job(session, table, table.inputs.as_ref().unwrap()).unwrap();
        let result = read(&job, &AtomicBool::new(false), &|_| {}).map(Arc::new);
        let number = table.number;
        send(genie, Balancing::Read(number, result));
    }

    fn shows(genie: &Genie, words: &str) -> bool {
        simulator(genie.view()).find(words).is_ok()
    }

    /// A gene with phased SNVs counts the reads of its haplotypes, and each read one time. The gene
    /// with the smallest p comes first.
    #[test]
    fn genes_count_the_reads_of_their_alleles() {
        let scratch = Scratch::new("allelic-genes");
        let mut genie = genie(&scratch);
        let _ = genie.update(Message::TrackMenu(0, iced::Point::new(100.0, 40.0)));
        assert!(shows(&genie, "Allele expression"));
        send(&mut genie, Balancing::Open(0));
        assert!(shows(&genie, "Allele expression · rna.bam"));
        assert!(shows(&genie, "Finding the heterozygous SNVs…"));
        read_now(&mut genie);
        let table = genie.alleles.as_ref().unwrap();
        let found = table.shown().unwrap();
        assert_eq!(found.found, 2);
        let rows: Vec<(&str, usize, Option<u64>, [u32; 2])> = (table.rows(found).iter())
            .map(|row| &found.genes[*row])
            .map(|gene| (gene.name.as_str(), gene.snvs, gene.at, gene.counts.0))
            .collect();
        assert_eq!(
            rows,
            [
                ("GENEA", 2, None, [24, 4]),
                ("GENEB", 1, Some(5_100), [6, 6])
            ]
        );
        for words in [
            "24 : 4",
            "2 haplotypes",
            "85.7 %",
            "SNV at 5,101",
            "6 : 6",
            "50.0 %",
        ] {
            assert!(shows(&genie, words), "{words}");
        }
        // 24 of 28 reads at rs1 and none of 8 at rs3 have the reference allele, and 6 of 12 at rs4.
        assert!(shows(
            &genie,
            "2 genes · 1 out of balance · reference allele 62.5 %"
        ));
        send(&mut genie, Balancing::Unbalanced);
        assert!(shows(&genie, "24 : 4") && !shows(&genie, "6 : 6"));
        send(&mut genie, Balancing::Go(0));
        let visible = genie.session.as_ref().unwrap().viewport.visible();
        assert!(visible.start() < 1_000 && visible.end() > 2_200 && visible.len() < 1_500);
    }

    /// The SNVs show the reads of each of them. An SNV with fewer than 10 reads has no row.
    #[test]
    fn the_snvs_show_the_reads_of_the_reference_and_the_other_allele() {
        let scratch = Scratch::new("allelic-snvs");
        let mut genie = genie(&scratch);
        send(&mut genie, Balancing::Open(0));
        read_now(&mut genie);
        send(&mut genie, Balancing::Snvs);
        for words in ["rs1", "24 : 4", "chr1:1,101", "A > G", "rs4", "6 : 6"] {
            assert!(shows(&genie, words), "{words}");
        }
        assert!(!shows(&genie, "rs3"), "8 reads are too few");
        assert!(shows(&genie, "2 SNVs · reference allele 62.5 %"));
        send(&mut genie, Balancing::Sort(5));
        let table = genie.alleles.as_ref().unwrap();
        assert_eq!(table.rows(table.shown().unwrap()), [0, 1]);
        let file = scratch.file("out.tsv", "");
        send(&mut genie, Balancing::ExportPicked(Some(file.clone())));
        let text = std::fs::read_to_string(&file).unwrap();
        let mut lines = text.lines();
        assert_eq!(
            lines.next(),
            Some("chrom\tpos\tid\tref\talt\tgene\tref reads\talt reads\tp")
        );
        let first = lines.next().unwrap();
        assert!(
            first.starts_with("chr1\t1101\trs1\tA\tG\tGENEA\t24\t4\t"),
            "{first}"
        );
        send(&mut genie, Balancing::Snvs);
        send(&mut genie, Balancing::ExportPicked(Some(file.clone())));
        let text = std::fs::read_to_string(&file).unwrap();
        let wanted = "GENEA\tchr1\t1001\t2200\t2\thaplotypes 1 and 2\t24\t4\t0.8571\t";
        assert!(text.contains(wanted), "{text}");
        assert!(text.contains("\tref and alt at 5101\t6\t6\t"), "{text}");
    }

    /// Another sample, the names of genes or another filter count the reads again. The words tell
    /// what is missing.
    #[test]
    fn the_sample_and_the_names_change_the_rows() {
        let scratch = Scratch::new("allelic-inputs");
        let mut genie = genie(&scratch);
        send(&mut genie, Balancing::Open(0));
        read_now(&mut genie);
        send(&mut genie, Balancing::Genes("geneb, x".to_owned()));
        assert!(shows(&genie, "24 : 4"), "the names wait for Enter");
        send(&mut genie, Balancing::Apply);
        assert!(shows(&genie, "Finding the heterozygous SNVs…"));
        read_now(&mut genie);
        assert!(!shows(&genie, "24 : 4") && shows(&genie, "6 : 6"));
        send(&mut genie, Balancing::Genes(String::new()));
        send(&mut genie, Balancing::Apply);
        send(&mut genie, Balancing::Sample(1));
        read_now(&mut genie);
        let words = "No gene has 10 reads or more over a heterozygous SNV.";
        assert!(shows(&genie, words), "s2 is heterozygous at rs5 alone");
        let rule = genie_formats::fields::rule("keep", "Filter: PASS").unwrap();
        genie.session.as_mut().unwrap().tracks[2]
            .filter
            .rules
            .push(rule);
        let _ = genie.update(Message::Resized(1_400.0));
        read_now(&mut genie);
        assert!(shows(&genie, super::NO_HETS));
        let _ = genie.update(Message::TrackChanged(1, Change::Remove));
        assert!(shows(&genie, super::NO_GENES));
        let _ = genie.update(Message::TrackChanged(2, Change::Remove));
        assert!(shows(&genie, super::NO_VARIANTS));
        let _ = genie.update(Message::TrackChanged(0, Change::Remove));
        assert!(genie.alleles.is_none(), "the table closes with its track");
    }
}
