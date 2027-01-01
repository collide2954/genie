//! The files of tracks that a page reads from web servers. A BAM, CRAM or bigWig file comes in
//! parts, for the view of the page and the bases beside it, as in the app. A text file comes
//! whole. This module decides which requests to send, and it reads their answers. The script sends
//! the requests of a page, and genie-cli sends those of an image.

use std::sync::Arc;

use genie_core::alignment::Filter;
use genie_core::{Region, Viewport, same_contig, signal};
use genie_formats::bgzf::Bgzf;
use genie_formats::cram::{Cram, crai};
use genie_formats::{Error, Reason, bai, bam, bbi, url};
use genie_render::alignments::{HINT, WIDEST};

use crate::parts::{Part, Parts, Reader};
use crate::pile::{Builder, KEPT};
use crate::viewer::{Data, Reference};

/// The types of files that a page reads from a server.
pub const TYPES: [&str; 8] = [
    "bed", "gff3", "gtf", "vcf", "bam", "cram", "bigwig", "bedgraph",
];
/// The most bytes of a text file or of an index that a page reads.
const WHOLE: u64 = 32 << 20;
/// The most bytes of the parts of a file that one view reads.
const PARTS: u64 = 32 << 20;
/// The most bytes of the answer to a request for a part. A server that does not send parts
/// answers with the whole file, which is good for a small file.
const PART: u64 = 4 << 20;
/// What the lane of a signal says when a view has too many values.
const SIGNAL_HINT: &str = "Zoom in to see the signal";

/// A request to a server.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Request {
    pub url: String,
    /// The part of the file, or nothing for the whole file.
    pub part: Option<Part>,
    /// The most bytes of an answer that the page takes.
    pub most: u64,
}

/// What a request asks for.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum What {
    Part(Part),
    Index,
    /// The whole file.
    File,
}

/// The answer to a request.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Answer {
    /// The bytes of the part. They are fewer than the page asked for when the file ends there.
    Part(Vec<u8>),
    /// All bytes of the file.
    Whole(Vec<u8>),
    /// An answer without the bytes. The status is 0 when no answer came, and 413 when the answer
    /// has more bytes than the page takes.
    Status(u16),
    /// What went wrong, in words.
    Fault(String),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    Bam,
    Cram,
    Signal,
    Text,
}

/// The first part of a file, with the names of its contigs.
enum Header {
    Bam(Vec<String>),
    Cram(Box<Cram>, Vec<String>),
    Signal(Box<bbi::Index>),
}

impl Header {
    fn read(kind: Kind, reader: &mut Reader<'_>, known: Region) -> Result<Self, Error> {
        let names = |references: Vec<(String, u64)>| -> Vec<String> {
            references.into_iter().map(|(name, _)| name).collect()
        };
        Ok(match kind {
            Kind::Cram => {
                let mut cram = Cram::read(reader)?;
                cram.known = Some(known);
                let names = names(cram.references.clone());
                Self::Cram(Box::new(cram), names)
            }
            Kind::Signal => {
                let index = bbi::Index::read(reader)?;
                if index.is_bed() {
                    return Err(Error::Invalid(Reason::BigBed));
                }
                Self::Signal(Box::new(index))
            }
            _ => Self::Bam(names(bam::header(&mut Bgzf::new(reader))?.references)),
        })
    }

    fn names(&self) -> &[String] {
        match self {
            Self::Bam(names) | Self::Cram(_, names) => names,
            Self::Signal(index) => index.names(),
        }
    }
}

enum Index {
    Bam(bai::Index),
    Cram(crai::Index),
}

/// A part of the reference whose data the page asks for. Each summary of a signal in it covers at
/// most `step` bases.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Window {
    region: Region,
    step: u64,
}

impl Window {
    /// True when the data of the window is enough for a view of a region at a step.
    fn serves(self, view: Window) -> bool {
        self.region.start() <= view.region.start()
            && view.region.end() <= self.region.end()
            && self.step <= view.step
    }
}

/// Why the page has no data for a window.
struct Fault {
    window: Window,
    words: String,
    /// True when the window has too much data. A view with less data then tries again.
    crowded: bool,
}

impl Fault {
    /// True when a view has this fault too, so the page does not ask again.
    fn holds(&self, view: Window) -> bool {
        if self.crowded {
            self.window == view
        } else {
            self.window.serves(view)
        }
    }
}

/// A file on a server and what the page has of it.
pub struct Remote {
    /// The name of the file, for the words of faults.
    name: String,
    url: String,
    kind: Kind,
    /// The addresses where the index can be, in the order in which the page tries them.
    indexes: Vec<String>,
    /// The place in `indexes` of the address that the page tries.
    turn: usize,
    /// True when a view needed the file, so the page can ask for it.
    needed: bool,
    /// True when a request asked for the index, or for the whole file.
    asked: bool,
    header: Option<Header>,
    index: Option<Index>,
    /// The place of the contig of the page in the names of the file.
    place: Option<usize>,
    parts: Parts,
    /// The most bytes of the parts that the page asks for at once.
    pub limit: u64,
    /// The window that the page reads now, and whether the page knows its parts.
    wanted: Option<(Window, bool)>,
    loaded: Option<Window>,
    /// The fault of the last window, until the view leaves it.
    fault: Option<Fault>,
    /// The fault of the file or of its index, which stays.
    broken: Option<String>,
    /// What the lane says in place of data, for the last view.
    words: Option<String>,
}

impl Remote {
    /// A file of a type at an address. The address of the index comes from the options of the
    /// track, or it is beside the file, as samtools names it.
    pub fn new(kind: &str, address: &str, index: Option<&str>) -> Result<Self, String> {
        let fault = |error: Error| error.to_string();
        let url = url::of_page(address).map_err(fault)?;
        let kind = match kind {
            "bam" => Kind::Bam,
            "cram" => Kind::Cram,
            "bigwig" => Kind::Signal,
            _ => Kind::Text,
        };
        let indexes = match (kind, index) {
            (Kind::Bam | Kind::Cram, Some(index)) => vec![url::of_page(index).map_err(fault)?],
            (Kind::Bam, None) => vec![
                url::with_suffix(&url, ".bai"),
                url::with_extension(&url, "bai"),
                url::with_suffix(&url, ".csi"),
            ],
            (Kind::Cram, None) => vec![
                url::with_suffix(&url, ".crai"),
                url::with_extension(&url, "crai"),
            ],
            _ => Vec::new(),
        };
        Ok(Self {
            name: named(&url),
            url,
            kind,
            indexes,
            turn: 0,
            needed: false,
            asked: false,
            header: None,
            index: None,
            place: None,
            parts: Parts::default(),
            limit: PARTS,
            wanted: None,
            loaded: None,
            fault: None,
            broken: None,
            words: None,
        })
    }

    /// The name of the file.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// What the lane says in place of data, for the view that the page last loaded.
    pub fn words(&self) -> Option<&str> {
        self.words.as_deref()
    }

    /// The words of the lane when they are a fault, and not a hint to zoom in.
    pub fn fault(&self) -> Option<&str> {
        self.words()
            .filter(|words| !matches!(*words, HINT | SIGNAL_HINT))
    }

    /// Keeps the fault of a text file that the viewer cannot read.
    pub fn fail(&mut self, words: String) {
        self.broken = Some(words);
    }

    /// Goes on with the file for a view of the reference. Gives the data of a window as soon as
    /// the page has all its parts.
    pub fn load(&mut self, viewport: Viewport, reference: &Reference) -> Option<Data> {
        let region = viewport.visible();
        let step = match self.kind {
            Kind::Signal => signal::step(viewport.scale()),
            _ => 1,
        };
        let view = Window { region, step };
        self.fault = self.fault.take().filter(|fault| fault.holds(view));
        let wide = matches!(self.kind, Kind::Bam | Kind::Cram) && region.len() > WIDEST;
        let served = self.loaded.is_some_and(|window| window.serves(view));
        let mut found = None;
        if wide || served {
            self.stop();
        } else {
            found = self.go_on(view, reference);
        }
        self.words = match (&self.broken, &self.fault) {
            (Some(words), _) => Some(words.clone()),
            _ if wide => Some(HINT.to_owned()),
            (None, Some(fault)) if !served => Some(fault.words.clone()),
            _ => None,
        };
        found
    }

    /// Drops the window that the page reads. The answers that still come stay in the parts.
    fn stop(&mut self) {
        if self.wanted.take().is_some() {
            self.parts.start();
        }
    }

    fn go_on(&mut self, view: Window, reference: &Reference) -> Option<Data> {
        self.needed = true;
        let here = self.kind != Kind::Text && self.broken.is_none() && self.opened(reference);
        if !here || self.fault.is_some() {
            return None;
        }
        if !self.wanted.is_some_and(|(window, _)| window.serves(view)) {
            let around = view.region.expand(view.region.len(), u64::MAX);
            let region = around.intersection(reference.part()).unwrap_or(view.region);
            self.want(Window { region, ..view });
        }
        self.read(view, reference)
    }

    /// Reads the header of the file when the page has it. True when the page also has the index.
    fn opened(&mut self, reference: &Reference) -> bool {
        if self.header.is_none() && self.parts.ready() {
            let (kind, known) = (self.kind, reference.part());
            match self.parts.read(|reader| Header::read(kind, reader, known)) {
                None => {}
                Some(Err(error)) => self.broken = Some(error.to_string()),
                Some(Ok(header)) => {
                    let mut names = header.names().iter();
                    self.place = names.position(|name| same_contig(name, &reference.name));
                    self.header = Some(header);
                }
            }
        }
        self.header.is_some() && (self.indexes.is_empty() || self.index.is_some())
    }

    fn want(&mut self, window: Window) {
        self.parts.start();
        self.wanted = Some((window, false));
    }

    /// Stops the read of a window, with the words of its fault.
    fn give_up(&mut self, window: Window, words: String) {
        self.stop();
        self.fault = Some(Fault {
            window,
            words,
            crowded: false,
        });
    }

    /// Stops the read of a window that has too much data for a page.
    fn give_hint(&mut self, window: Window) {
        let hint = match self.kind {
            Kind::Signal => SIGNAL_HINT,
            _ => HINT,
        };
        self.stop();
        self.fault = Some(Fault {
            window,
            words: hint.to_owned(),
            crowded: true,
        });
    }

    /// Reads the window that the page wants when all its parts are here. A window with too much
    /// data shrinks to the view, and a view with too much data gives a hint.
    fn read(&mut self, view: Window, reference: &Reference) -> Option<Data> {
        while let Some((window, planned)) = self.wanted
            && self.parts.ready()
        {
            let found = if planned {
                self.data(window, reference)?.map(Some)
            } else {
                self.plan(window, reference)?.map(|parts| {
                    self.ask(parts, window, view);
                    None
                })
            };
            match found {
                Ok(None) => {}
                Ok(Some(data)) => {
                    self.stop();
                    self.loaded = Some(window);
                    return Some(data);
                }
                Err(_) if self.parts.full() => self.give_hint(window),
                Err(error) => self.give_up(window, error.to_string()),
            }
        }
        None
    }

    /// Asks for the parts of a window. The index of a deep BAM file can name much more than the
    /// data of a view. The page then asks for the file block after block, and the reads after the
    /// end of the view stop it.
    fn ask(&mut self, parts: Vec<Part>, window: Window, view: Window) {
        if size(&parts) <= self.limit {
            for part in parts {
                self.parts.need(part);
            }
        } else if window != view {
            return self.want(view);
        } else if self.kind != Kind::Bam {
            return self.give_hint(window);
        }
        self.wanted = Some((window, true));
    }

    /// The parts of the file with the data of a window. Nothing when the page first needs more of
    /// the places in the file.
    fn plan(&mut self, window: Window, reference: &Reference) -> Option<Result<Vec<Part>, Error>> {
        let (region, step) = (window.region, window.step);
        let Some(place) = self.place else {
            return Some(Ok(Vec::new()));
        };
        match (&self.header, &self.index) {
            (_, Some(Index::Bam(index))) => Some(Ok(index.parts(place, region))),
            (_, Some(Index::Cram(index))) => {
                let id = i32::try_from(place).unwrap_or(i32::MAX);
                Some(Ok(index.parts(id, region)))
            }
            (Some(Header::Signal(index)), None) => {
                let contig = index.names().get(place).unwrap_or(&reference.name);
                self.parts
                    .read(|reader| index.parts(reader, contig, region, step))
            }
            _ => Some(Ok(Vec::new())),
        }
    }

    /// The data of a window. Nothing when the page first needs more parts of the file.
    fn data(&mut self, window: Window, reference: &Reference) -> Option<Result<Data, Error>> {
        let (region, place) = (window.region, self.place);
        let piece = (&reference.bases[..], reference.start);
        let filter = Filter::default();
        let mut builder = Builder::new(region, place, KEPT);
        let mut add = |alignment| {
            if filter.keeps(&alignment) {
                builder.add(alignment);
            }
        };
        let names = match (&self.header, &self.index) {
            (Some(Header::Bam(names)), Some(Index::Bam(index))) => {
                let found = self.parts.read(|reader| match place {
                    Some(id) => bam::query(index, &mut Bgzf::new(reader), id, region, |read| {
                        add(read);
                        Ok(())
                    }),
                    None => Ok(()),
                });
                if let Err(error) = found? {
                    return Some(Err(error));
                }
                names
            }
            (Some(Header::Cram(cram, names)), Some(Index::Cram(index))) => {
                let mut fetch = |_: usize, wanted: Region| Ok(reference.within(wanted).to_vec());
                let found = self.parts.read(|reader| match place {
                    Some(id) => cram
                        .query(index, reader, id, region, &mut fetch, add)
                        .map(|_| ()),
                    None => Ok(()),
                });
                if let Err(error) = found? {
                    return Some(Err(error));
                }
                names
            }
            (Some(Header::Signal(index)), _) => {
                let contig = place.and_then(|place| index.names().get(place));
                let contig = contig.unwrap_or(&reference.name);
                let found = self
                    .parts
                    .read(|reader| index.summaries(reader, contig, region, window.step));
                return found.map(|found| found.map(|values| Data::Signal(Arc::new(values))));
            }
            _ => return None,
        };
        let pile = builder.finish(names.clone(), None, piece);
        Some(Ok(Data::Reads(Arc::new(pile))))
    }

    /// The requests that the page needs now. Each comes one time.
    pub fn requests(&mut self) -> Vec<(What, Request)> {
        if !self.needed || self.broken.is_some() {
            return Vec::new();
        }
        let mut found = Vec::new();
        for part in self.parts.requests() {
            let request = Request {
                url: self.url.clone(),
                part: Some(part),
                most: PART,
            };
            found.push((What::Part(part), request));
        }
        let whole = match self.kind {
            Kind::Text => Some((What::File, &self.url)),
            _ if self.index.is_some() => None,
            _ => self.indexes.get(self.turn).map(|url| (What::Index, url)),
        };
        if let Some((what, url)) = whole
            && !self.asked
        {
            self.asked = true;
            let request = Request {
                url: url.clone(),
                part: None,
                most: WHOLE,
            };
            found.push((what, request));
        }
        found
    }

    /// True when the page still needs the answer to a request that waits for its turn. If not, the
    /// page takes the request back.
    pub fn wanted(&mut self, what: What) -> bool {
        match what {
            What::Part(part) if self.broken.is_some() || !self.parts.needs(part) => {
                self.parts.close(part);
                false
            }
            _ => self.broken.is_none(),
        }
    }

    /// Takes the answer to a request. Gives the bytes of a text file, which the viewer reads.
    pub fn give(&mut self, what: What, answer: Answer) -> Option<Vec<u8>> {
        match what {
            What::File => match answer {
                Answer::Whole(bytes) | Answer::Part(bytes) => return Some(bytes),
                Answer::Status(status) => self.broken = Some(refused(&self.url, status, false)),
                Answer::Fault(words) => self.broken = Some(words),
            },
            What::Index => match self.index_of(answer) {
                Ok(index) => self.index = Some(index),
                Err(_) if self.turn + 1 < self.indexes.len() => {
                    self.turn += 1;
                    self.asked = false;
                }
                Err(words) => self.broken = self.broken.take().or(Some(words)),
            },
            What::Part(part) => {
                let words = match answer {
                    Answer::Part(bytes) => {
                        self.parts.give(part, &bytes);
                        return None;
                    }
                    Answer::Whole(bytes) => {
                        self.parts.give_whole(&bytes);
                        return None;
                    }
                    // The part starts after the end of the file.
                    Answer::Status(416) => {
                        self.parts.give(part, &[]);
                        return None;
                    }
                    Answer::Status(status) => refused(&self.url, status, true),
                    Answer::Fault(words) => words,
                };
                if self.parts.fail(part) {
                    match self.wanted {
                        Some((window, _)) => self.give_up(window, words),
                        None => self.broken = Some(words),
                    }
                }
            }
        }
        None
    }

    /// The index of an answer, or a fault in words. A server that has no index at an address that
    /// the page only guessed can give any answer there.
    fn index_of(&self, answer: Answer) -> Result<Index, String> {
        let url = &self.indexes[self.turn];
        let guessed = self.indexes.len() > 1;
        let bytes = match answer {
            Answer::Whole(bytes) | Answer::Part(bytes) => bytes,
            Answer::Status(status) if !guessed || matches!(status, 0 | 413) => {
                return Err(refused(url, status, false));
            }
            Answer::Fault(words) if !guessed => return Err(words),
            Answer::Status(_) | Answer::Fault(_) => {
                let name = named(&self.indexes[0]);
                return Err(format!(
                    "There is no index {name}. Index the file with samtools index."
                ));
            }
        };
        let index = match self.kind {
            Kind::Cram => crai::Index::read(&bytes[..]).map(Index::Cram),
            _ => bai::Index::read(&bytes[..]).map(Index::Bam),
        };
        index.map_err(|error| format!("The index {} is not valid. {error}", named(url)))
    }
}

/// The name of the file of an address.
fn named(address: &str) -> String {
    url::file_name(address).unwrap_or_else(|| address.to_owned())
}

/// What an answer without the bytes says about a file. The words do not show its address, which
/// can hold a secret.
fn refused(address: &str, status: u16, part: bool) -> String {
    let name = named(address);
    match (status, url::host(address)) {
        (0, Some(host)) => format!("This page cannot read {name} from {host}."),
        (0, None) => format!("This page cannot read {name}."),
        (413, _) if part => format!("The server of {name} does not send parts of files."),
        (413, _) => format!("{name} is too large for a page."),
        (429 | 503, _) => format!("The server of {name} is busy. Try again later."),
        _ => format!("The server answered {status} for {name}."),
    }
}

/// The number of bytes of parts of a file.
fn size(parts: &[Part]) -> u64 {
    let sizes = parts.iter().map(|(start, end)| end.saturating_sub(*start));
    sizes.fold(0, u64::saturating_add)
}
