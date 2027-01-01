//! The report of the variants of a file, as one web page. The page has a table with a row for each
//! variant, and the web viewer shows the tracks at the variant of the chosen row. A genie without a
//! window goes to each variant and gives the page of its view. The report command runs it, and
//! the app runs it on a thread of its own.

use std::ffi::OsString;
use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;
use std::process::ExitCode;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::thread;

use genie_core::variant::{Call, Variant};
use genie_core::{Counting, Region};
use genie_formats::features::Entry;
use genie_formats::fields::{Field, plain};
use genie_formats::{http, vcf};
use iced::Task;
use iced::futures::channel::mpsc;
use iced::futures::{SinkExt, StreamExt};

use super::{Genie, Message, Session};
use crate::card;
use crate::genome;
use crate::location::Location;
use crate::paths::{self, file_name};
use crate::reference::Reference;
use crate::saved::Saved;
use crate::settings::Settings;
use crate::track::around::Input;
use crate::track::listing::{self, STOPPED};
use crate::track::{self, COMPARISON, Format, Keep, REVIEW, REVIEW_NOTE, Track};
use crate::webpage::{self, Report, Row};

pub(super) const USAGE: &str = "Usage: genie report VARIANTS PAGE [TRACK...] \
    (--genome GENOME | --session SESSION) [--around BASES] [--most ROWS] [--fields NAMES] \
    [--title TEXT]";
/// The bases on each side of a variant that its page has, and the ones in view at the start.
const AROUND: u64 = 200;
const CLOSE: u64 = 40;
/// The longest variant that shows with all its bases. For a longer one, the page has its start.
const LONGEST: u64 = 5_000;
/// The most rows of a report. The page has the reads of each row, so it grows with them.
const MOST: usize = 1_000;
/// The width of the views, which sets how genie packs the reads.
const WIDTH: f32 = 1_280.0;
/// The most samples whose calls have a column each.
const SAMPLES: usize = 4;

/// What a report has.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Order {
    pub saved: Saved,
    /// The place of the variant track in the tracks of the session.
    pub track: usize,
    pub page: PathBuf,
    pub around: u64,
    pub most: usize,
    /// The INFO keys or the names of the fields that get a column too.
    pub fields: Vec<String>,
    pub title: Option<String>,
}

impl Order {
    pub(super) fn new(saved: Saved, track: usize, page: PathBuf) -> Self {
        Self {
            saved,
            track,
            page,
            around: AROUND,
            most: MOST,
            fields: Vec::new(),
            title: None,
        }
    }
}

/// What the report says while it works.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Step {
    /// A sentence about the files.
    Said(String),
    /// The rows that are done, and all rows.
    Rows(usize, usize),
}

/// The words of a command, without the files that it opens.
#[derive(Debug, Clone, PartialEq)]
struct Request {
    files: Vec<PathBuf>,
    genome: Option<String>,
    session: Option<PathBuf>,
    around: u64,
    most: usize,
    fields: Vec<String>,
    title: Option<String>,
}

impl Request {
    fn parse(arguments: &[OsString]) -> Result<Self, String> {
        let wrong = |message: &str| format!("{message}\n{USAGE}");
        let mut found = Self {
            files: Vec::new(),
            genome: None,
            session: None,
            around: AROUND,
            most: MOST,
            fields: Vec::new(),
            title: None,
        };
        let mut rest = arguments.iter();
        while let Some(argument) = rest.next() {
            let Some(option) = argument.to_str().filter(|word| word.starts_with("--")) else {
                found.files.push(PathBuf::from(argument));
                continue;
            };
            let value = rest.next();
            let text = value.and_then(|value| value.to_str());
            let number = |least: u64, most: u64| {
                let number = text.and_then(|text| text.parse::<u64>().ok());
                let number = number.filter(|number| (least..=most).contains(number));
                number.ok_or_else(|| {
                    wrong(&format!(
                        "Give a number from {least} to {most} after {option}."
                    ))
                })
            };
            let words = || {
                let words = text.map(str::to_owned);
                words.ok_or_else(|| wrong(&format!("Give a value after {option}.")))
            };
            match option {
                "--genome" => found.genome = Some(words()?),
                "--title" => found.title = Some(words()?),
                "--session" => {
                    let file = value.map(PathBuf::from);
                    found.session = Some(file.ok_or_else(|| wrong("Give a session file."))?);
                }
                "--around" => found.around = number(20, 10_000)?,
                "--most" => found.most = usize::try_from(number(1, 100_000)?).unwrap_or(MOST),
                "--fields" => {
                    let names = words()?;
                    let names = names.split(',').map(str::trim);
                    let names = names.filter(|name| !name.is_empty());
                    found.fields = names.map(str::to_owned).collect();
                }
                _ => return Err(wrong(&format!("genie does not know the option {option}."))),
            }
        }
        if found.files.len() < 2 {
            return Err(wrong("Give a VCF or BCF file and the name of the page."));
        }
        // The page would replace a file of reads whose name stands in its place.
        if !crate::page::is_html(&found.files[1]) {
            let name = file_name(&found.files[1]);
            return Err(wrong(&format!(
                "The second file is the page, but {name} does not end in .html."
            )));
        }
        if found.genome.is_some() == found.session.is_some() {
            return Err(wrong("Give a genome or a session."));
        }
        Ok(found)
    }

    /// The order of the request. The tracks of a session come first. When the session has the
    /// variant file, its track keeps its filter.
    fn order(self) -> Result<Order, String> {
        let mut files = self.files.into_iter();
        let (Some(variants), Some(page)) = (files.next(), files.next()) else {
            return Err(USAGE.to_owned());
        };
        let variants = Location::File(variants);
        let mut saved = match (&self.session, &self.genome) {
            (Some(session), _) => Saved::load(session).map_err(|error| {
                let name = file_name(session);
                format!("genie cannot open the session {name}. {error}")
            })?,
            (None, genome) => {
                let name = genome.clone().unwrap_or_default();
                Saved::plain(genome_named(&name)?, std::iter::empty())
            }
        };
        let same = |location: &Location| match (location, &variants) {
            (Location::File(one), Location::File(other)) => {
                one == other
                    || matches!((one.canonicalize(), other.canonicalize()), (Ok(a), Ok(b)) if a == b)
            }
            _ => false,
        };
        let known = saved.tracks.iter().position(|track| same(&track.location));
        let track = known.unwrap_or_else(|| {
            let new = crate::saved::SavedTrack::plain(variants.clone());
            saved.tracks.push(new);
            saved.tracks.len() - 1
        });
        let others = files.map(|file| crate::saved::SavedTrack::plain(Location::File(file)));
        saved.tracks.extend(others);
        Ok(Order {
            around: self.around,
            most: self.most,
            fields: self.fields,
            title: self.title,
            ..Order::new(saved, track, page)
        })
    }
}

/// The reference for the name of a genome that genie knows, such as `hg38`, or for a FASTA or
/// 2bit file.
fn genome_named(name: &str) -> Result<(Location, Option<String>), String> {
    match genome::find(name) {
        Some(genome) => Ok((Location::parse(&genome.sequence)?, Some(name.to_owned()))),
        None => Ok((Location::parse(name)?, None)),
    }
}

pub fn command(arguments: &[OsString]) -> ExitCode {
    let request = match Request::parse(arguments) {
        Ok(request) => request,
        Err(error) => {
            eprintln!("{error}");
            return ExitCode::from(2);
        }
    };
    let files = paths::config_dir()
        .map(|folder| Settings::load(&folder).files)
        .unwrap_or_default();
    http::allow_at_once(files.requests.into());
    let result = request.order().and_then(|order| {
        let mut say = |step| match step {
            Step::Said(words) => println!("{words}"),
            Step::Rows(done, all) if done == all || done % 50 == 0 => {
                println!("{done} of {all} variants");
            }
            Step::Rows(..) => {}
        };
        run(&order, files.cache(), &AtomicBool::new(false), &mut say)
    });
    match result {
        Ok(words) => {
            println!("{words}");
            ExitCode::SUCCESS
        }
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}

/// Writes the page of an order, and gives the words about it.
pub(super) fn run(
    order: &Order,
    cache: Option<PathBuf>,
    stop: &AtomicBool,
    say: &mut dyn FnMut(Step),
) -> Result<String, String> {
    if !webpage::has_viewer() {
        return Err(webpage::MISSING.to_owned());
    }
    let (report, more) = gather(order, cache, stop, say)?;
    let count = report.rows.len();
    let faults = report.rows.iter().filter(|row| row.page.is_err()).count();
    let page = webpage::report(&report)?;
    fs::write(&order.page, &page)
        .map_err(|error| format!("The report could not be saved. {error}"))?;
    let name = file_name(&order.page);
    let size = page.len() as f64 / 1e6;
    let variants = if count == 1 { "variant" } else { "variants" };
    let mut words = format!("Saved {name} with {count} {variants} ({size:.1} MB).");
    if more {
        words.push_str(" The file has more variants. Filter them, or give more rows.");
    }
    if faults > 0 {
        let _ = write!(
            words,
            " Rows without a view: {faults}. The page shows the reason."
        );
    }
    Ok(words)
}

/// The rows of a report with their pages, and whether the file has more variants than the report.
pub(super) fn gather(
    order: &Order,
    cache: Option<PathBuf>,
    stop: &AtomicBool,
    say: &mut dyn FnMut(Step),
) -> Result<(Report, bool), String> {
    let mut genie = Genie {
        cache,
        ..Genie::default()
    };
    genie.settings.motion = false;
    let location = order.saved.tracks[order.track].location.clone();
    genie.open_now(order.saved.clone(), &mut |line| say(Step::Said(line)))?;
    let _ = genie.update(Message::Resized(WIDTH));
    let session = genie.session.as_ref();
    let session = session.ok_or("The reference could not be opened.")?;
    let mut tracks = session.tracks.iter();
    let track = tracks.find(|track| track.source.location == location);
    let track = track.ok_or_else(|| format!("genie cannot open {}.", location.name()))?;
    if !track.source.has_variants() {
        return Err(format!("{} is not a VCF or BCF file.", track.name));
    }
    let title = order.title.clone().unwrap_or_else(|| track.name.clone());
    let label = session.reference.label();
    let (columns, found, more) = table(session, track, order, stop)?;
    let reference = Arc::clone(&session.reference);
    let mut rows = Vec::with_capacity(found.len());
    let all = found.len();
    for (place, cells) in found {
        if stop.load(Ordering::Relaxed) {
            return Err(STOPPED.to_owned());
        }
        let page = view(&mut genie, &reference, &place, order.around);
        rows.push(Row {
            contig: place.contig,
            span: place.span.expand(order.around, u64::MAX),
            cells,
            page,
        });
        say(Step::Rows(rows.len(), all));
    }
    let report = Report {
        title,
        label,
        columns,
        rows,
    };
    Ok((report, more))
}

/// The options of the web viewer for the tracks at a variant.
fn view(
    genie: &mut Genie,
    reference: &Reference,
    place: &Entry,
    around: u64,
) -> Result<String, String> {
    let contig = reference.assembly.find(&place.contig);
    let length = contig.map_or(0, |contig| reference.assembly.contigs()[contig].length);
    let wide = |bases: u64| place.span.expand(bases, length);
    genie.visit(&Entry {
        span: wide(around),
        ..place.clone()
    })?;
    let session = genie.session.as_ref();
    let session = session.ok_or("The reference could not be opened.")?;
    session.page()?.close_up(wide(CLOSE)).text(reference)
}

/// The names of the columns, the place and the cells of each row, and whether the file has more
/// variants. A column without a value in a row is left out.
type Table = (Vec<String>, Vec<(Entry, Vec<String>)>, bool);

fn table(
    session: &Session,
    track: &Track,
    order: &Order,
    stop: &AtomicBool,
) -> Result<Table, String> {
    let assembly = &session.reference.assembly;
    let keep = Keep::of(&session.tracks, track, &session.reference).with_names(&order.fields);
    let input = Input::of(track);
    let mut found: Vec<(Entry, Vec<Field>)> = Vec::new();
    let more = listing::each(
        (&input, &keep),
        &session.reference,
        stop,
        &mut |contig, variant| {
            if found.len() == order.most {
                return false;
            }
            let start = variant.span.start();
            let span = if variant.span.len() > LONGEST {
                Region::between(start, start + 1)
            } else {
                variant.span
            };
            let place = Entry {
                name: variant.id.clone(),
                contig: assembly.contigs()[contig].name.clone(),
                span,
            };
            let fields = fields(session, track, (contig, &variant), &order.fields);
            found.push((place, fields));
            true
        },
    )?;
    let mut columns: Vec<String> = Vec::new();
    for field in found.iter().flat_map(|(_, fields)| fields) {
        if !columns.contains(&field.label) {
            columns.push(field.label.clone());
        }
    }
    // The first row can lack a field that comes before the others. The order is the one of the
    // row with the most fields.
    if let Some((_, most)) = found.iter().max_by_key(|(_, fields)| fields.len()) {
        let place = |name: &String| {
            let mut fields = most.iter();
            fields
                .position(|field| field.label == *name)
                .unwrap_or(usize::MAX)
        };
        columns.sort_by_key(place);
    }
    let rows = found
        .into_iter()
        .map(|(place, fields)| {
            let cell = |name: &String| {
                let mut fields = fields.iter();
                let field = fields.find(|field| field.label == *name);
                field.map_or_else(String::new, |field| field.value.clone())
            };
            (place, columns.iter().map(cell).collect())
        })
        .collect();
    Ok((columns, rows, more))
}

/// The cells of a variant with the names of their columns. The place comes first. The first
/// annotation, the calls of at most [`SAMPLES`] samples and some of the fields come after it.
fn fields(
    session: &Session,
    track: &Track,
    (contig, variant): (usize, &Variant),
    wanted: &[String],
) -> Vec<Field> {
    let assembly = &session.reference.assembly;
    let name = &assembly.contigs()[contig].name;
    let place = Counting::One.place(variant.span.start());
    let mut found: Vec<(String, String)> = vec![
        ("Place".to_owned(), format!("{name}:{place}")),
        ("Change".to_owned(), card::change(variant, Counting::One)),
    ];
    let mut add = |label: &str, value: String| {
        if !value.is_empty() && value != "." {
            found.push((label.to_owned(), value));
        }
    };
    add("ID", variant.id.clone());
    if let Some(first) = variant.annotations.first.first() {
        add("Gene", first.gene.clone());
        let effects: Vec<String> = first.consequences.iter().map(|one| plain(one)).collect();
        add("Effect", effects.join(", "));
        let change = [&first.protein, &first.coding];
        let change = change.into_iter().find(|change| !change.is_empty());
        add(
            "Protein or coding change",
            change.cloned().unwrap_or_default(),
        );
    }
    let samples = track.source.samples();
    if samples.len() <= SAMPLES {
        for (sample, call) in samples.iter().zip(&variant.calls) {
            add(sample, call_word(*call).to_owned());
        }
    }
    let infos = match &track.source.format {
        Format::Variants(file) => file.infos(),
        _ => &[],
    };
    let wanted: Vec<String> = wanted
        .iter()
        .map(|name| vcf::info_label(name, infos).unwrap_or_else(|| name.clone()))
        .collect();
    let review = track.review_of(contig, variant);
    let trios = track.trios_on(contig);
    for field in track::variant_fields(&track.source, variant, &trios, review) {
        let first = [
            REVIEW,
            REVIEW_NOTE,
            COMPARISON,
            "Quality",
            "Filter",
            vcf::INHERITANCE,
        ];
        let label = field.label.as_str();
        let own = wanted.iter().any(|name| name.eq_ignore_ascii_case(label));
        if first.contains(&label) || own {
            add(label, field.value.clone());
        }
    }
    found
        .into_iter()
        .map(|(label, value)| Field { label, value })
        .collect()
}

/// The numbers of the reports, so that the words of an earlier report do not show.
static REPORTS: AtomicU64 = AtomicU64::new(0);

#[derive(Debug, Clone, PartialEq)]
pub enum Reporting {
    /// Asks for the name of the page for the variants of a track.
    Open(u64),
    /// Writes the report of the variants of a track.
    Picked(u64, Option<PathBuf>),
    /// What the report with a number says while it works.
    Step(u64, Step),
    Done(u64, Result<String, String>),
    Stop,
}

/// The report that the app writes.
#[derive(Debug)]
pub(super) struct Reporter {
    number: u64,
    stop: Arc<AtomicBool>,
}

impl Drop for Reporter {
    fn drop(&mut self) {
        self.stop.store(true, Ordering::Relaxed);
    }
}

async fn pick_page(name: String) -> Option<PathBuf> {
    rfd::AsyncFileDialog::new()
        .set_title("Save a report of the variants")
        .set_file_name(name)
        .add_filter("Web page", &["html"])
        .save_file()
        .await
        .map(|file| file.path().to_owned())
}

impl Genie {
    pub(super) fn reporting(&mut self, reporting: Reporting) -> Task<Message> {
        match reporting {
            Reporting::Open(id) => {
                self.close_menus();
                if !webpage::has_viewer() {
                    self.warn(webpage::MISSING.to_owned());
                    return Task::none();
                }
                let name = self.track_named(id).unwrap_or_default();
                let pick = pick_page(format!("{name} report.html"));
                return Task::perform(pick, move |path| {
                    Message::Report(Reporting::Picked(id, path))
                });
            }
            Reporting::Picked(id, Some(path)) => return self.write_report(id, path),
            Reporting::Picked(_, None) => {}
            Reporting::Step(number, step) => {
                let current = self.reporter.as_ref();
                if let Step::Rows(done, all) = step
                    && current.is_some_and(|report| report.number == number)
                {
                    self.tell_report(format!("Writing the report… {done} of {all} variants"));
                }
            }
            Reporting::Done(number, result) => {
                if self
                    .reporter
                    .take_if(|report| report.number == number)
                    .is_some()
                {
                    match result {
                        Ok(words) => return self.inform(words),
                        Err(error) => self.warn(error),
                    }
                }
            }
            Reporting::Stop => {
                self.reporter = None;
                return self.inform("Stopped the report.".to_owned());
            }
        }
        Task::none()
    }

    /// Shows how far the report is, with an action that stops it.
    fn tell_report(&mut self, words: String) {
        let stop = ("Stop".to_owned(), Message::Report(Reporting::Stop));
        self.show_with(words, false, Some(stop));
    }

    /// Starts the report of a variant track with all shown tracks of the session.
    fn write_report(&mut self, id: u64, path: PathBuf) -> Task<Message> {
        let place = self.session.as_ref().and_then(|session| {
            let mut tracks = session.tracks.iter();
            tracks.position(|track| track.id == id)
        });
        let (Some(track), Some(saved)) = (place, self.saved()) else {
            return Task::none();
        };
        let number = REPORTS.fetch_add(1, Ordering::Relaxed) + 1;
        let stop = Arc::new(AtomicBool::new(false));
        self.reporter = Some(Reporter {
            number,
            stop: Arc::clone(&stop),
        });
        self.tell_report("Finding the variants…".to_owned());
        let (order, cache) = (Order::new(saved, track, path), self.cache.clone());
        let events = iced::stream::channel(16, async move |mut output| {
            let (sender, mut receiver) = mpsc::unbounded();
            thread::spawn(move || {
                let steps = sender.clone();
                let mut say = move |step| {
                    let _ = steps.unbounded_send(Reporting::Step(number, step));
                };
                let result = run(&order, cache, &stop, &mut say);
                let _ = sender.unbounded_send(Reporting::Done(number, result));
            });
            while let Some(event) = receiver.next().await {
                let _ = output.send(event).await;
            }
        });
        Task::run(events, Message::Report)
    }
}

/// The call of a sample in a word. A sample without a call has none.
fn call_word(call: Call) -> &'static str {
    match call {
        Call::Missing => "",
        Call::Reference => "ref",
        Call::Half => "half",
        Call::Het => "het",
        Call::Alternate => "hom",
    }
}

#[cfg(test)]
mod tests {
    use std::ffi::OsString;
    use std::path::PathBuf;
    use std::sync::atomic::AtomicBool;

    use genie_formats::json::{self, Json};

    use iced_test::simulator;

    use super::{Reporter, Reporting, Request, Step, USAGE, gather};
    use crate::app::{Genie, Message};
    use crate::scratch::{Scratch, read};

    const VCF: &str = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=8000>\n\
         ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total depth\">\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
         ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA1\n\
         chr1\t501\trs1\tC\tG\t50\tPASS\tDP=31\tGT\t0/1\n\
         chr1\t701\t.\tC\tT\t.\tlow\tDP=4\tGT\t1/1\n\
         chr1\t1001\tsv1\tA\t<DEL>\t.\tPASS\tEND=7000;SVTYPE=DEL\tGT\t0/1\n";

    fn request(words: &[&str]) -> Result<Request, String> {
        let words: Vec<OsString> = words.iter().map(OsString::from).collect();
        Request::parse(&words)
    }

    #[test]
    fn requests_take_a_genome_or_a_session() {
        let words = [
            "calls.vcf",
            "report.html",
            "--genome",
            "hg38",
            "reads.bam",
            "--around",
            "500",
            "--most",
            "20",
            "--fields",
            "DP, AF,",
            "--title",
            "Case 7",
            "genes.gtf",
        ];
        let found = request(&words).unwrap();
        let files = ["calls.vcf", "report.html", "reads.bam", "genes.gtf"].map(PathBuf::from);
        assert_eq!(found.files, files);
        assert_eq!((found.around, found.most), (500, 20));
        assert_eq!(found.fields, ["DP", "AF"]);
        assert_eq!(found.title.as_deref(), Some("Case 7"));
        let order = found.order().unwrap();
        assert_eq!(order.saved.genome.as_deref(), Some("hg38"));
        assert_eq!((order.track, order.saved.tracks.len()), (0, 3));
        for words in [
            &["calls.vcf", "report.html"][..],
            &["calls.vcf", "--genome", "hg38"],
            &["a", "b.html", "--genome", "hg38", "--session", "work.genie"],
            &["a", "b.html", "--genome"],
            &["a", "b.html", "--genome", "hg38", "--around", "5"],
            &["a", "b.html", "--genome", "hg38", "--most", "none"],
            &["a", "b.html", "--genome", "hg38", "--color", "red"],
            &["calls.vcf", "reads.bam", "--genome", "hg38"],
        ] {
            assert!(request(words).unwrap_err().ends_with(USAGE), "{words:?}");
        }
        let error = request(&["calls.vcf", "reads.bam", "--genome", "hg38"]).unwrap_err();
        let words = "The second file is the page, but reads.bam does not end in .html.";
        assert!(error.starts_with(words), "{error}");
    }

    /// The report has a row for each variant that passes the filter of its track. The page of a
    /// row has the bases, the variant and the reads there.
    #[test]
    fn reports_have_a_page_for_each_variant() {
        let scratch = Scratch::new("report-rows");
        scratch.file("ref.fa", format!(">chr1\n{}\n", "ACGT".repeat(2_000)));
        scratch.file("ref.fa.fai", "chr1\t8000\t6\t8000\t8001\n");
        let calls = scratch.file("calls.vcf", VCF);
        let reads: Vec<_> = (0..9)
            .map(|at| read(&format!("r{at}"), 480 + at, 100, 0))
            .collect();
        let bam = scratch.bam("reads.bam", ("chr1", 8_000), &reads);
        let session = scratch.file(
            "work.genie",
            "[session]\nreference = ref.fa\n[track]\nfile = calls.vcf\nhide = Filter: low\n",
        );
        let words = [
            calls.to_str().unwrap(),
            "report.html",
            bam.to_str().unwrap(),
            "--session",
            session.to_str().unwrap(),
            "--fields",
            "dp,DP",
        ];
        let order = request(&words).unwrap().order().unwrap();
        assert_eq!((order.track, order.saved.tracks.len()), (0, 2));
        let mut steps = Vec::new();
        let stop = AtomicBool::new(false);
        let (report, more) = gather(&order, None, &stop, &mut |step| steps.push(step)).unwrap();
        assert!(!more);
        assert_eq!(report.title, "calls.vcf");
        let columns = [
            "Place",
            "Change",
            "ID",
            "NA1",
            "Quality",
            "Filter",
            "Total depth",
        ];
        assert_eq!(report.columns, columns);
        assert_eq!(report.rows.len(), 2);
        let first = ["chr1:501", "C > G", "rs1", "het", "50", "PASS", "31"];
        assert_eq!(report.rows[0].cells, first);
        assert_eq!(report.rows[1].cells[0], "chr1:1,001");
        assert_eq!(steps.last(), Some(&Step::Rows(2, 2)));

        let page = json::parse(report.rows[0].page.as_ref().unwrap()).unwrap();
        let text = |key: &str| page.get(key).and_then(Json::text);
        assert_eq!(text("locus").as_deref(), Some("chr1:461-541"));
        let reference = page.get("reference").unwrap();
        assert_eq!(reference.get("start"), Some(&Json::Number(301.0)));
        let tracks = page.get("tracks").and_then(Json::list).unwrap();
        let names: Vec<_> = tracks
            .iter()
            .filter_map(|track| track.get("name")?.text())
            .collect();
        assert_eq!(names, ["calls.vcf", "reads.bam"]);
        let data = |at: usize| tracks[at].get("data").and_then(Json::text).unwrap();
        assert!(data(0).contains("chr1\t501\trs1\tC\tG"));
        assert!(data(1).starts_with("data:application/octet-stream;base64,"));
        // The page of the long deletion has the bases at its start.
        let page = json::parse(report.rows[1].page.as_ref().unwrap()).unwrap();
        assert_eq!(
            page.get("locus").and_then(Json::text).as_deref(),
            Some("chr1:961-1,041")
        );
    }

    /// A notice shows how far a report is, and its action stops the report. Words of an earlier
    /// report do not show.
    #[test]
    fn a_notice_shows_the_progress_of_a_report() {
        let shows = |genie: &Genie, words: &str| simulator(genie.view()).find(words).is_ok();
        let send = |genie: &mut Genie, reporting| {
            let _ = genie.update(Message::Report(reporting));
        };
        let stop = std::sync::Arc::new(AtomicBool::new(false));
        let reporter = |number| Reporter {
            number,
            stop: std::sync::Arc::clone(&stop),
        };
        let mut genie = Genie {
            reporter: Some(reporter(7)),
            ..Genie::default()
        };
        send(&mut genie, Reporting::Step(7, Step::Rows(12, 60)));
        assert!(shows(&genie, "Writing the report… 12 of 60 variants"));
        send(&mut genie, Reporting::Step(6, Step::Rows(50, 60)));
        send(
            &mut genie,
            Reporting::Done(6, Ok("Saved old.html.".to_owned())),
        );
        assert!(shows(&genie, "Writing the report… 12 of 60 variants"));
        let mut ui = simulator(genie.view());
        ui.click("Stop").unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(messages.contains(&Message::Report(Reporting::Stop)));
        send(&mut genie, Reporting::Stop);
        assert!(stop.load(std::sync::atomic::Ordering::Relaxed));
        assert!(genie.reporter.is_none() && shows(&genie, "Stopped the report."));
        genie.reporter = Some(reporter(8));
        send(
            &mut genie,
            Reporting::Done(8, Ok("Saved new.html.".to_owned())),
        );
        assert!(genie.reporter.is_none() && shows(&genie, "Saved new.html."));
    }

    #[test]
    fn reports_stop_at_their_most_rows_and_when_somebody_stops_them() {
        let scratch = Scratch::new("report-most");
        scratch.file("ref.fa", format!(">chr1\n{}\n", "ACGT".repeat(2_000)));
        scratch.file("ref.fa.fai", "chr1\t8000\t6\t8000\t8001\n");
        let calls = scratch.file("calls.vcf", VCF);
        let genome = calls.with_file_name("ref.fa");
        let words = [
            calls.to_str().unwrap(),
            "x.html",
            "--genome",
            genome.to_str().unwrap(),
        ];
        let mut order = request(&words).unwrap().order().unwrap();
        order.most = 1;
        let run = |stop| gather(&order, None, &AtomicBool::new(stop), &mut |_| {});
        let (report, more) = run(false).unwrap();
        assert!(more);
        assert_eq!(report.rows.len(), 1);
        assert_eq!(run(true).unwrap_err(), super::STOPPED);
        // The genes are not a file of variants.
        let bed = scratch.file("genes.bed", "chr1\t10\t20\tA\n");
        let words = [
            bed.to_str().unwrap(),
            "x.html",
            "--genome",
            genome.to_str().unwrap(),
        ];
        let order = request(&words).unwrap().order().unwrap();
        let error = gather(&order, None, &AtomicBool::new(false), &mut |_| {}).unwrap_err();
        assert_eq!(error, "genes.bed is not a VCF or BCF file.");
    }
}
