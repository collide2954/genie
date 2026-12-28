//! The circular view in place of the tracks. It shows the main chromosomes of the genome, or a
//! single contig such as a plasmid. The tracks are rings, and structural variants are links.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};

use genie_core::circle::Circle;
use genie_core::{Region, Span, Target, Viewport, grouped};
use genie_formats::fields::Rule;
use genie_render::circle::{self as drawing, Chord, Data, Entry, Hit, Picture};
use genie_render::overview;
use genie_render::scene::Paint;
use iced::widget::text::Wrapping;
use iced::widget::{column, container, responsive, row, text};
use iced::{Alignment, Element, Length, Task};

use super::export::save_image;
use super::view::hairline;
use super::{Genie, Message, Session};
use crate::button::button;
use crate::icon::{self, Icon};
use crate::theme::tokens;
use crate::track::around::Input;
use crate::track::circle::{Job, Link, MOST_LINKS, Part, read};
use crate::track::{self, Frame, Keep, Options, Track};
use crate::{font, scene, skeleton, style};

/// The longest contig that opens alone. A longer one opens with the other chromosomes.
const SMALL: u64 = 20_000_000;
/// The gap between two chromosomes, as a part of a turn.
const APART: f64 = 0.004;
/// The pixels around the circle that decide how much detail genie loads.
const AROUND: f64 = 1_600.0;
/// The bases that a click on a place of a contig shows, as a part of the contig.
const PLACE_SHARE: u64 = 100;
const LEAST_PLACE: u64 = 200;
/// Two ends of a link that are nearer than this show in one view. Others show side by side.
const TOGETHER: u64 = 100_000;
const END_SIDE: u64 = 500;
/// The shape of an exported image, and the most height of it.
const SHAPE: f32 = 0.75;
const HIGHEST: f32 = 1_200.0;

/// The numbers of the readings, so that the data of an earlier reading does not come into a view.
static READINGS: AtomicU64 = AtomicU64::new(0);

#[derive(Debug, Clone, PartialEq)]
pub enum Circling {
    /// Opens the view, or closes it when it is open.
    Toggle,
    /// Shows all main chromosomes, or the contig of the tracks alone.
    Whole(bool),
    Hover(Option<Hit>),
    /// Shows a part of the circle in the tracks.
    Go(Hit),
    Read(u64, u64, Result<Arc<Part>, String>),
    Export,
    ExportPicked(Option<PathBuf>),
}

/// What the rings come from, which is each shown track with its options and its filter.
type Inputs = Vec<(u64, Options, Vec<Rule>, genie_core::Hue)>;

/// The circular view.
#[derive(Debug)]
pub(super) struct CircleView {
    /// Whether the circle has all main chromosomes.
    whole: bool,
    contigs: Vec<usize>,
    number: u64,
    stop: Arc<AtomicBool>,
    inputs: Option<Inputs>,
    parts: BTreeMap<u64, Result<Arc<Part>, String>>,
    picture: Arc<Picture>,
    /// The links of the picture, each with the ID of its track.
    links: Vec<(u64, Link)>,
    hover: Option<Hit>,
}

impl Drop for CircleView {
    /// Stops the reading of a view that closes.
    fn drop(&mut self) {
        self.stop.store(true, Ordering::Relaxed);
    }
}

fn shown_tracks(session: &Session) -> impl Iterator<Item = &Track> {
    let tracks = session.tracks.iter();
    tracks.filter(|track| !track.hidden && !track.source.has_domains())
}

/// The name of a chromosome without `chr`.
fn short(name: &str) -> &str {
    let bare = name.strip_prefix("chr").unwrap_or(name);
    if bare.is_empty() { name } else { bare }
}

impl CircleView {
    fn new(session: &Session, whole: bool) -> Self {
        let assembly = &session.reference.assembly;
        let contigs = if whole {
            assembly.chromosomes()
        } else {
            vec![session.contig]
        };
        let mut view = Self {
            whole,
            contigs,
            number: 0,
            stop: Arc::new(AtomicBool::new(false)),
            inputs: None,
            parts: BTreeMap::new(),
            picture: Arc::default(),
            links: Vec::new(),
            hover: None,
        };
        view.draw(session);
        view
    }

    /// Makes the picture again from the parts that are here, in the order of the tracks.
    fn draw(&mut self, session: &Session) {
        let entries = session.reference.assembly.contigs();
        let lengths: Vec<u64> = (self.contigs.iter())
            .map(|contig| entries[*contig].length)
            .collect();
        let circle = Circle::new(&lengths, APART);
        let several = self.contigs.len() > 1;
        let name = |contig: &usize| {
            let name = entries[*contig].name.as_str();
            if several { short(name) } else { name }.to_owned()
        };
        let bands = |contig: &usize| {
            let bands = session.reference.bands(*contig).iter();
            let paint = |band: &genie_core::Band| (band.span, overview::stain(band.stain));
            bands.map(paint).collect()
        };
        let parts = shown_tracks(session)
            .filter_map(|track| Some((track, self.parts.get(&track.id)?.as_ref().ok()?)));
        let parts: Vec<(&Track, &Arc<Part>)> = parts.collect();
        let rings = parts.iter().filter_map(|(_, part)| part.ring.clone());
        // A short link of a whole genome is a dot, so it does not show.
        let long = |link: &&Link| {
            let [from, to] = link.ends.map(|(contig, at)| circle.turn(contig, at));
            !several || genie_core::circle::apart(from, to) > APART / 4.0
        };
        let links = parts.iter().flat_map(|(track, part)| {
            let links = part.links.iter().filter(long).cloned();
            links.map(|link| (track.id, link))
        });
        let links: Vec<(u64, Link)> = links.collect();
        self.picture = Arc::new(Picture {
            names: self.contigs.iter().map(name).collect(),
            bands: self.contigs.iter().map(bands).collect(),
            rings: rings.collect(),
            chords: links
                .iter()
                .map(|(_, link)| Chord {
                    ends: link.ends,
                    paint: link.paint,
                })
                .collect(),
            legend: legend(&parts, &links),
            circle,
        });
        self.links = links;
        self.hover = None;
    }

    /// The words about a part of the circle.
    fn words(&self, session: &Session, hit: Hit) -> Option<String> {
        let entries = session.reference.assembly.contigs();
        let counting = session.counting();
        let place = |(contig, position): (usize, u64)| {
            let name = &entries[self.contigs[contig]].name;
            format!("{name}:{}", counting.place(position))
        };
        Some(match hit {
            Hit::Place(contig, position) => place((contig, position)),
            Hit::Block(ring, index) => {
                let Data::Features(blocks) = &self.picture.rings.get(ring)?.data else {
                    return None;
                };
                let block = blocks.get(index)?;
                let span = block.parts.iter().copied().reduce(Region::hull)?;
                let name = &entries[self.contigs[block.contig]].name;
                format!("{} · {name}:{}", block.name, counting.range(span))
            }
            Hit::Chord(index) => {
                let (track, link) = self.links.get(index)?;
                let mut words = String::new();
                for part in [link.kind.unwrap_or_default(), &link.name] {
                    if !part.is_empty() && part != "." {
                        let _ = write!(words, "{part} · ");
                    }
                }
                let [from, to] = link.ends.map(place);
                let _ = write!(words, "{from} to {to}");
                let mut tracks = session.tracks.iter();
                if let Some(track) = tracks.find(|own| own.id == *track) {
                    let _ = write!(words, " · {}", track.name);
                }
                words
            }
        })
    }

    /// Whether a track is on its way. Each ring takes a part of the circle, so the circle waits for
    /// all of them.
    fn is_waiting(&self, session: &Session) -> bool {
        shown_tracks(session).any(|track| !self.parts.contains_key(&track.id))
    }

    /// The words about the tracks with a fault, and about links that do not show.
    fn state(&self, session: &Session) -> String {
        let mut words = Vec::new();
        for track in shown_tracks(session) {
            if let Some(Err(error)) = self.parts.get(&track.id) {
                words.push(format!("{}: {error}", track.name));
            }
        }
        if self.parts.values().flatten().any(|part| part.more) {
            words.push(format!(
                "Up to {} links of a track show",
                grouped(MOST_LINKS as u64)
            ));
        }
        words.join(" · ")
    }
}

/// The legend of the rings with the range of their values, and of the links with their number for
/// each kind.
fn legend(tracks: &[(&Track, &Arc<Part>)], links: &[(u64, Link)]) -> Vec<Entry> {
    let rings = tracks.iter().filter_map(|(track, part)| {
        let ring = part.ring.as_ref()?;
        let words = match part.top {
            Some(top) => format!("{} 0-{}", track.name, rounded(top)),
            None => track.name.clone(),
        };
        Some(Entry {
            paint: Paint::Hue(ring.hue),
            link: false,
            words,
        })
    });
    let mut counts: Vec<(Paint, String, usize)> = Vec::new();
    for (id, link) in links {
        let name = || {
            let track = tracks.iter().find(|(track, _)| track.id == *id);
            track.map_or("", |(track, _)| &track.name).to_owned()
        };
        let name = link.kind.map_or_else(name, str::to_owned);
        let paint = if link.kind.is_some() {
            link.paint
        } else {
            let track = tracks.iter().find(|(track, _)| track.id == *id);
            track.map_or(link.paint, |(track, _)| Paint::Hue(track.hue))
        };
        match counts.iter_mut().find(|(_, known, _)| *known == name) {
            Some((.., count)) => *count += 1,
            None => counts.push((paint, name, 1)),
        }
    }
    let links = counts.into_iter().map(|(paint, name, count)| Entry {
        paint,
        link: true,
        words: format!("{name} · {}", grouped(count as u64)),
    });
    rings.chain(links).collect()
}

/// A value with three digits, for example 50.2.
fn rounded(value: f32) -> String {
    let value = f64::from(value);
    let digits = 2 - value.abs().max(1e-9).log10().floor() as i32;
    let scale = 10_f64.powi(digits);
    genie_render::card::amount((value * scale).round() / scale)
}

fn job(session: &Session, contigs: &[usize], track: &Track) -> Job {
    let assembly = &session.reference.assembly;
    let lengths: Vec<u64> = (contigs.iter())
        .map(|contig| assembly.contigs()[*contig].length)
        .collect();
    let (total, widest) = (
        lengths.iter().sum::<u64>().max(1),
        lengths.iter().copied().max().unwrap_or(1),
    );
    let loads = contigs.iter().zip(&lengths).map(|(contig, length)| {
        let width = (*length as f64 / total as f64 * AROUND).max(1.0);
        let step = Frame::new(*contig, Viewport::new((*length).max(1), width)).step;
        let place = (assembly, *contig);
        let load = track::Job::of(&session.tracks, track, place, (widest, step));
        (*contig, load)
    });
    let variants = track.source.has_variants() && track.lift.is_none();
    Job {
        hue: track.hue,
        loads: loads.collect(),
        variants: variants.then(|| {
            let keep = Keep::of(&session.tracks, track, &session.reference);
            (Input::of(track), keep)
        }),
        reference: Arc::clone(&session.reference),
    }
}

impl Genie {
    pub(super) fn circling(&mut self, circling: Circling) -> Task<Message> {
        match circling {
            Circling::Toggle => self.toggle_circle(),
            Circling::Whole(whole) => {
                self.circle = self
                    .session
                    .as_ref()
                    .map(|session| CircleView::new(session, whole));
            }
            Circling::Hover(hit) => {
                if let Some(view) = &mut self.circle {
                    view.hover = hit;
                }
            }
            Circling::Go(hit) => return self.go_from_circle(hit),
            Circling::Read(number, track, result) => {
                if let (Some(view), Some(session)) = (&mut self.circle, &self.session)
                    && view.number == number
                {
                    view.parts.insert(track, result);
                    view.draw(session);
                }
            }
            Circling::Export => {
                let pick = save_image("Export the circle", "circle.png".to_owned());
                return Task::perform(pick, |path| Message::Circle(Circling::ExportPicked(path)));
            }
            Circling::ExportPicked(Some(path)) => return self.export_circle(path),
            Circling::ExportPicked(None) => {}
        }
        Task::none()
    }

    fn toggle_circle(&mut self) {
        self.close_menus();
        if self.circle.take().is_some() {
            return;
        }
        self.drop_cards();
        self.folded = None;
        self.on_session(Session::hide_plot);
        let Some(session) = &self.session else {
            return;
        };
        let assembly = &session.reference.assembly;
        let length = assembly.contigs()[session.contig].length;
        let several = assembly.chromosomes().len() > 1;
        let whole = several && (session.genome || length > SMALL);
        self.circle = Some(CircleView::new(session, whole));
    }

    /// Reads the tracks again when one of them changed.
    pub(super) fn refresh_circle(&mut self) -> Task<Message> {
        let (Some(view), Some(session)) = (&mut self.circle, &self.session) else {
            self.circle = None;
            return Task::none();
        };
        let inputs: Inputs = shown_tracks(session)
            .map(|track| {
                let rules = track.filter.rules.clone();
                (track.id, track.options, rules, track.hue)
            })
            .collect();
        if view.inputs.as_ref() == Some(&inputs) {
            return Task::none();
        }
        view.stop.store(true, Ordering::Relaxed);
        view.stop = Arc::new(AtomicBool::new(false));
        view.number = READINGS.fetch_add(1, Ordering::Relaxed) + 1;
        view.inputs = Some(inputs);
        view.parts.clear();
        view.draw(session);
        let tasks = shown_tracks(session).map(|track| {
            let job = job(session, &view.contigs, track);
            let (number, id, stop) = (view.number, track.id, Arc::clone(&view.stop));
            Task::perform(
                async move { read(&job, &stop).map(Arc::new) },
                move |result| Message::Circle(Circling::Read(number, id, result)),
            )
        });
        Task::batch(tasks)
    }

    /// Shows a part of the circle in the tracks. The two ends of a long link show side by side.
    fn go_from_circle(&mut self, hit: Hit) -> Task<Message> {
        let width = self.width;
        let (Some(view), Some(session)) = (&self.circle, &mut self.session) else {
            return Task::none();
        };
        let entries = session.reference.assembly.contigs();
        let around = |contig: usize, position: u64, side: u64| {
            let contig = view.contigs[contig];
            let base = Region::between(position, position + 1);
            Target {
                contig,
                span: Span::Region(base.expand(side, entries[contig].length)),
            }
        };
        let target = match hit {
            Hit::Place(contig, position) => {
                let length = view.picture.circle.length(contig);
                around(
                    contig,
                    position,
                    (length / PLACE_SHARE / 2).max(LEAST_PLACE / 2),
                )
            }
            Hit::Block(ring, index) => {
                let ring = view.picture.rings.get(ring).map(|ring| &ring.data);
                let block = match ring {
                    Some(Data::Features(blocks)) => blocks.get(index),
                    _ => None,
                };
                let span = block.and_then(|block| {
                    let span = block.parts.iter().copied().reduce(Region::hull)?;
                    Some((view.contigs[block.contig], span))
                });
                let Some((contig, span)) = span else {
                    return Task::none();
                };
                Target {
                    contig,
                    span: Span::Region(span.expand(span.len() / 10 + 10, entries[contig].length)),
                }
            }
            Hit::Chord(index) => {
                let Some((_, link)) = view.links.get(index) else {
                    return Task::none();
                };
                let [from, to] = link.ends;
                let near = from.0 == to.0 && to.1.abs_diff(from.1) <= TOGETHER;
                if !near {
                    let targets = [from, to].map(|(contig, at)| around(contig, at, END_SIDE));
                    self.circle = None;
                    session.split(&targets, width);
                    return self.fetch();
                }
                let (first, last) = (from.1.min(to.1), from.1.max(to.1));
                let contig = view.contigs[from.0];
                let span = Region::between(first, last + 1);
                let side = span.len() / 5 + 50;
                Target {
                    contig,
                    span: Span::Region(span.expand(side, entries[contig].length)),
                }
            }
        };
        self.circle = None;
        self.go_to(target)
    }

    fn export_circle(&mut self, path: PathBuf) -> Task<Message> {
        let (Some(view), Some(session)) = (&self.circle, &self.session) else {
            return Task::none();
        };
        let width = self.main_width(session);
        let height = (width * SHAPE).min(HIGHEST);
        let scene = drawing::scene(&view.picture, (width, height), None);
        let title = title(view, session);
        self.save_scene(path, (&title, ""), (scene, height))
    }

    pub(super) fn circle_view<'a>(&'a self, session: &'a Session) -> Option<Element<'a, Message>> {
        let view = self.circle.as_ref()?;
        let words = view
            .hover
            .and_then(|hit| view.words(session, hit))
            .unwrap_or_else(|| view.state(session));
        if view.is_waiting(session) {
            let bars = skeleton::view(Length::Fill);
            let view = column![header(view, session, words), hairline(), bars];
            return Some(container(view).id("circle").into());
        }
        let body = responsive(move |size| {
            let size = (size.width, size.height);
            let (hovered, clicked) = (Arc::clone(&view.picture), Arc::clone(&view.picture));
            scene::view(drawing::scene(&view.picture, size, view.hover), size.1)
                .on_hover(move |pointer| {
                    let hit = pointer.and_then(|pointer| {
                        drawing::hit(&hovered, size, (pointer.local.x, pointer.local.y))
                    });
                    Message::Circle(Circling::Hover(hit))
                })
                .on_click(move |pointer| {
                    let at = (pointer.local.x, pointer.local.y);
                    let hit = drawing::hit(&clicked, size, at);
                    hit.map_or(Message::Circle(Circling::Hover(None)), |hit| {
                        Message::Circle(Circling::Go(hit))
                    })
                })
                .into()
        });
        let view = column![header(view, session, words), hairline(), body];
        Some(container(view).id("circle").into())
    }
}

/// The name of the genome or of the contig in the circle.
fn title(view: &CircleView, session: &Session) -> String {
    if view.whole {
        session.reference.label()
    } else {
        let entries = session.reference.assembly.contigs();
        entries[view.contigs[0]].name.clone()
    }
}

/// The bar over the view, with the choice of the genome or the contig, the words and the buttons.
fn header<'a>(view: &CircleView, session: &Session, words: String) -> Element<'a, Message> {
    let assembly = &session.reference.assembly;
    let several = assembly.chromosomes().len() > 1;
    let choice = |label: String, whole: bool| {
        button(text(label).size(12).wrapping(Wrapping::None))
            .padding([3, 8])
            .style(if view.whole == whole {
                style::chosen
            } else {
                style::ghost
            })
            .on_press(Message::Circle(Circling::Whole(whole)))
    };
    let contig = assembly.contigs()[session.contig].name.clone();
    let choices =
        several.then(|| row![choice("Genome".to_owned(), true), choice(contig, false)].spacing(2));
    let row = row![
        text(format!("Circle · {}", title(view, session)))
            .font(font::UI_STRONG)
            .size(12)
            .wrapping(Wrapping::None),
    ]
    .push(choices)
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
    .push(
        button(text("Export…").size(12))
            .padding([3, 8])
            .style(style::ghost)
            .on_press(Message::Circle(Circling::Export)),
    )
    .push(
        button(icon::view(Icon::Close, 12.0))
            .width(20)
            .height(20)
            .padding(0)
            .style(style::ghost)
            .on_press(Message::Circle(Circling::Toggle)),
    )
    .spacing(8)
    .align_y(Alignment::Center)
    .padding([4, 8]);
    container(row)
        .width(Length::Fill)
        .style(|theme| container::background(tokens(theme).bar))
        .into()
}

#[cfg(test)]
pub(super) mod tests {
    use std::sync::Arc;
    use std::sync::atomic::AtomicBool;

    use genie_render::circle::{Data, Hit};
    use iced_test::simulator;

    use super::{Circling, job, read, shown_tracks};
    use crate::app::tests::{bounds_of, is_loading_in};
    use crate::app::{Change, Genie, Message};
    use crate::scratch::Scratch;

    /// A deletion, a pair of breakends between two contigs, a breakend to a contig that is not a
    /// main chromosome, and an SNV.
    const CALLS: &str = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=4000>\n\
        ##contig=<ID=chr2,length=2000>\n##contig=<ID=chrUn_x,length=500>\n\
        ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"T\">\n\
        ##INFO=<ID=END,Number=1,Type=Integer,Description=\"E\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
        chr1\t501\tdel1\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=1500\n\
        chr1\t2001\tbnd1\tA\tA[chr2:1001[\t.\tPASS\tSVTYPE=BND\n\
        chr1\t2501\tbnd3\tA\tA[chrUn_x:101[\t.\tPASS\tSVTYPE=BND\n\
        chr1\t3001\trs1\tA\tG\t.\tPASS\t.\n\
        chr2\t1001\tbnd2\tA\t]chr1:2001]A\t.\tPASS\tSVTYPE=BND\n";
    const GENES: &str = "chr1\t100\t900\tAmpR\t0\t+\nchr1\t1500\t2100\tori\t0\t-\n\
                         chr2\t100\t300\trep\t0\t+\n";
    const SIGNAL: &str = "chr1\t0\t2000\t10\nchr1\t2000\t4000\t5\nchr2\t0\t2000\t1\n";

    pub(in crate::app) fn genie(scratch: &Scratch) -> Genie {
        let mut genie = Genie::default();
        genie.settings.motion = false;
        let contigs = [
            ("chr1", "A".repeat(4_000)),
            ("chr2", "A".repeat(2_000)),
            ("chrUn_x", "A".repeat(500)),
        ];
        let contigs = [0, 1, 2].map(|at| (contigs[at].0, contigs[at].1.as_str()));
        let _ = genie.update(Message::Opened(Ok(scratch.reference(&contigs))));
        let _ = genie.update(Message::Resized(1_000.0));
        let files = [
            ("genes.bed", GENES),
            ("depth.bedgraph", SIGNAL),
            ("calls.vcf", CALLS),
        ];
        for (name, words) in files {
            let source = crate::track::open(scratch.file(name, words)).unwrap();
            let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
        }
        genie.load_now();
        genie
    }

    fn send(genie: &mut Genie, circling: Circling) {
        let _ = genie.update(Message::Circle(circling));
    }

    /// Reads the tracks now, as the tasks of the view do.
    pub(in crate::app) fn read_now(genie: &mut Genie) {
        let (session, view) = (
            genie.session.as_ref().unwrap(),
            genie.circle.as_ref().unwrap(),
        );
        let read = shown_tracks(session).map(|track| {
            let job = job(session, &view.contigs, track);
            let result = read(&job, &AtomicBool::new(false)).map(Arc::new);
            Circling::Read(view.number, track.id, result)
        });
        let messages: Vec<Circling> = read.collect();
        for message in messages {
            send(genie, message);
        }
    }

    fn shows(genie: &Genie, words: &str) -> bool {
        simulator(genie.view()).find(words).is_ok()
    }

    fn visible(genie: &Genie) -> (usize, u64, u64) {
        let session = genie.session.as_ref().unwrap();
        let region = session.viewport.visible();
        (session.contig, region.start(), region.end())
    }

    /// The circle of a contig has the features and the values of the tracks as rings, and the
    /// deletion as a link. The breakends to other contigs do not show there.
    #[test]
    fn a_contig_shows_its_tracks_as_rings() {
        let scratch = Scratch::new("circle-contig");
        let mut genie = genie(&scratch);
        let _ = genie.update(Message::CopyMenu(None, iced::Point::new(100.0, 40.0)));
        assert!(shows(&genie, "Circular view"));
        send(&mut genie, Circling::Toggle);
        assert!(shows(&genie, "Circle · chr1"));
        assert!(is_loading_in(&genie, "circle"));
        let place = bounds_of(&genie, "circle");
        read_now(&mut genie);
        assert!(!is_loading_in(&genie, "circle"));
        assert_eq!(bounds_of(&genie, "circle"), place);
        let view = genie.circle.as_ref().unwrap();
        assert_eq!((view.picture.rings.len(), view.links.len()), (3, 1));
        let words: Vec<&str> = (view.picture.legend.iter())
            .map(|entry| entry.words.as_str())
            .collect();
        assert_eq!(
            words,
            [
                "genes.bed",
                "depth.bedgraph 0-10",
                "calls.vcf 0-1",
                "Deletion · 1"
            ]
        );
        assert_eq!(view.state(genie.session.as_ref().unwrap()), "");
        assert!(matches!(&view.picture.rings[0].data, Data::Features(blocks) if blocks.len() == 2));
        assert!(matches!(&view.picture.rings[1].data, Data::Values(_)));
        send(&mut genie, Circling::Hover(Some(Hit::Chord(0))));
        assert!(shows(
            &genie,
            "Deletion · del1 · chr1:501 to chr1:1,501 · calls.vcf"
        ));
        send(&mut genie, Circling::Hover(Some(Hit::Block(0, 1))));
        assert!(shows(&genie, "ori · chr1:1,501-2,100"));
        send(&mut genie, Circling::Go(Hit::Block(0, 1)));
        assert!(genie.circle.is_none());
        let (contig, start, end) = visible(&genie);
        assert!(contig == 0 && start < 1_500 && end > 2_100 && end - start < 800);
    }

    /// The circle of the genome has the main chromosomes. The two records of a pair of breakends
    /// are one link, and a click on it shows its two ends side by side.
    #[test]
    fn a_genome_shows_the_links_between_its_chromosomes() {
        let scratch = Scratch::new("circle-genome");
        let mut genie = genie(&scratch);
        send(&mut genie, Circling::Toggle);
        send(&mut genie, Circling::Whole(true));
        read_now(&mut genie);
        let view = genie.circle.as_ref().unwrap();
        assert_eq!(view.picture.names, ["1", "2"]);
        let ends: Vec<[(usize, u64); 2]> = view.links.iter().map(|(_, link)| link.ends).collect();
        assert_eq!(ends, [[(0, 500), (0, 1_500)], [(0, 2_000), (1, 1_000)]]);
        send(&mut genie, Circling::Hover(Some(Hit::Chord(1))));
        assert!(shows(
            &genie,
            "Breakend · bnd1 · chr1:2,001 to chr2:1,001 · calls.vcf"
        ));
        send(&mut genie, Circling::Go(Hit::Chord(1)));
        let session = genie.session.as_ref().unwrap();
        assert_eq!(session.count(), 2, "the two ends show side by side");
        let middle = |panel| session.view(panel).1.visible();
        assert!(middle(0).contains(2_000) && middle(1).contains(1_000));
        assert_eq!((session.view(0).0, session.view(1).0), (0, 1));
        send(&mut genie, Circling::Toggle);
        assert!(genie.circle.is_some());
        send(&mut genie, Circling::Go(Hit::Place(0, 3_000)));
        let (contig, start, end) = visible(&genie);
        assert_eq!((contig, end - start), (0, 201));
        assert!(start < 3_000 && end > 3_000);
    }

    #[test]
    fn values_have_three_digits() {
        let words = [50.188, 0.123_45, 1_234.0, 7.0].map(super::rounded);
        assert_eq!(words, ["50.2", "0.123", "1230", "7"]);
    }

    /// A track that closes takes its ring away, and an old reading does not come into the view.
    #[test]
    fn the_rings_follow_the_tracks() {
        let scratch = Scratch::new("circle-tracks");
        let mut genie = genie(&scratch);
        send(&mut genie, Circling::Toggle);
        read_now(&mut genie);
        let number = genie.circle.as_ref().unwrap().number;
        let _ = genie.update(Message::TrackChanged(2, Change::Remove));
        let view = genie.circle.as_ref().unwrap();
        assert!(view.number > number && view.parts.is_empty());
        send(&mut genie, Circling::Read(number, 0, Err("old".to_owned())));
        assert!(genie.circle.as_ref().unwrap().parts.is_empty());
        read_now(&mut genie);
        let view = genie.circle.as_ref().unwrap();
        assert_eq!((view.picture.rings.len(), view.links.len()), (2, 0));
        let path = scratch.file("circle.svg", "");
        send(&mut genie, Circling::ExportPicked(Some(path.clone())));
        let text = std::fs::read_to_string(path).unwrap();
        for words in ["AmpR", "ori", "4,000 bp", "chr1", "depth.bedgraph 0-10"] {
            assert!(text.contains(words), "{words}");
        }
        send(&mut genie, Circling::Toggle);
        assert!(genie.circle.is_none());
    }
}
