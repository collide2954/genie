//! The exon view of a gene in place of the tracks. The introns are short, so the exons of all its
//! transcripts fill the width. Under them, each read track has its coverage and its junctions.

use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use genie_core::fold::Fold;
use genie_core::{Feature, Region, Span, Target, grouped};
use genie_formats::fields::Rule;
use genie_render::folded::{self as drawing, Lane};
use genie_render::scene::Primitive;
use iced::widget::scrollable::{Direction, Scrollbar};
use iced::widget::text::Wrapping;
use iced::widget::{column, container, row, scrollable, text};
use iced::{Alignment, Element, Length, Task};

use super::exons::read_tracks;
use super::export::save_image;
use super::view::hairline;
use super::{Genie, Message, Session};
use crate::button::button;
use crate::icon::{self, Icon};
use crate::reference::Reference;
use crate::theme::tokens;
use crate::track::{Content, Job, Options, Track};
use crate::{font, scene, skeleton, style};

/// The longest gene that the view shows, in bases, because genie reads all its reads.
const LONGEST: u64 = 3_000_000;
/// The bases on each side of the gene.
const AROUND: u64 = 200;
const NO_GENE: &str = "No transcript of the track is in view. Go to a gene first.";
const TOO_LONG: &str = "The gene is longer than 3 Mb, so genie cannot read all its reads.";

/// The numbers of the readings, so that the lanes of an earlier reading do not come into a view.
static READINGS: AtomicU64 = AtomicU64::new(0);

#[derive(Debug, Clone, PartialEq)]
pub enum Folding {
    /// Shows the exons of the gene of a feature track that is in view.
    Open(u64),
    Close,
    /// The lanes of the reading with a number.
    Read(u64, Result<Arc<Vec<Lane>>, String>),
    /// Shows the exon at a place of the view, in pixels, in the tracks.
    Go(f32),
    Export,
    ExportPicked(Option<PathBuf>),
}

/// The read tracks that the lanes come from, with their options, their rules and the least reads
/// of a junction.
type Inputs = Vec<(u64, Options, Vec<Rule>, u32)>;

/// The exon view of a gene.
#[derive(Debug)]
pub(super) struct ExonView {
    gene: String,
    contig: usize,
    fold: Arc<Fold>,
    transcripts: Vec<Feature>,
    number: u64,
    inputs: Option<Inputs>,
    lanes: Option<Result<Arc<Vec<Lane>>, String>>,
}

/// The loaded transcripts of the gene of a track that is nearest to the middle of the view. A
/// feature without introns is no transcript here.
fn gene_in_view(session: &Session, track: &Track) -> Option<(usize, Vec<Feature>)> {
    nearest_gene(session, track, &|feature| feature.blocks().len() > 1)
}

/// The loaded transcripts of the gene of a track that is nearest to the middle of the view.
/// `is_transcript` picks the features that are transcripts.
pub(super) fn nearest_gene(
    session: &Session,
    track: &Track,
    is_transcript: &dyn Fn(&Feature) -> bool,
) -> Option<(usize, Vec<Feature>)> {
    let (contig, viewport) = session.view(0);
    let Content::Features(annotation) = &track.slot(0).data(contig)?.content else {
        return None;
    };
    let (visible, middle) = (viewport.visible(), viewport.center());
    let distance = |feature: &Feature| {
        let span = feature.span();
        let before = span.start() as f64 - middle;
        let after = middle - span.end() as f64;
        before.max(after).max(0.0)
    };
    let nearest = annotation
        .features
        .iter()
        .filter(|feature| is_transcript(feature))
        .filter(|feature| feature.span().overlaps(visible))
        .min_by(|a, b| distance(a).total_cmp(&distance(b)))?;
    let same = |feature: &&Feature| {
        let near = feature.span().overlaps(nearest.span());
        near && feature.name() == nearest.name() && is_transcript(feature)
    };
    let found = annotation.features.iter().filter(same).cloned();
    Some((contig, found.collect()))
}

/// The coverage and the junctions of a read track in a region, on the axis of the view.
fn lane(
    job: &Job,
    reference: &Reference,
    fold: &Fold,
    (name, hue, least): (String, genie_core::Hue, u32),
) -> Result<Option<Lane>, String> {
    let loaded = job.load(reference, fold.region())?;
    let Content::Reads(pile) = &loaded.content else {
        return Ok(None);
    };
    Ok(Some(Lane {
        name,
        hue,
        coverage: fold.coverage(&pile.coverage),
        junctions: fold.junctions(&pile.junctions),
        least,
    }))
}

impl ExonView {
    fn inputs(session: &Session) -> Inputs {
        read_tracks(session)
            .map(|track| {
                let least = track.plot.junction_reads;
                (track.id, track.options, track.filter.rules.clone(), least)
            })
            .collect()
    }

    fn lanes(&self) -> &[Lane] {
        match &self.lanes {
            Some(Ok(lanes)) => lanes,
            _ => &[],
        }
    }

    /// The drawing of the view for a width, and its height.
    fn scene(&self, width: f32, label: f32) -> (Vec<Primitive>, f32) {
        let axis = (self.fold.length(), width);
        drawing::scene(axis, &self.transcripts, self.lanes(), label)
    }
}

impl Genie {
    pub(super) fn folding(&mut self, folding: Folding) -> Task<Message> {
        match folding {
            Folding::Open(track) => self.open_folded(track),
            Folding::Close => self.folded = None,
            Folding::Read(number, result) => {
                if let Some(view) = self.folded.as_mut().filter(|view| view.number == number) {
                    view.lanes = Some(result);
                }
            }
            Folding::Go(x) => return self.go_to_fold(x),
            Folding::Export => {
                let name = (self.folded.as_ref()).map(|view| format!("{} exons.png", view.gene));
                let pick = save_image("Export the exon view", name.unwrap_or_default());
                return Task::perform(pick, |path| Message::Folded(Folding::ExportPicked(path)));
            }
            Folding::ExportPicked(Some(path)) => return self.export_folded(path),
            Folding::ExportPicked(None) => {}
        }
        Task::none()
    }

    fn open_folded(&mut self, id: u64) {
        self.close_menus();
        let Some(session) = &self.session else {
            return;
        };
        let track = session.tracks.iter().find(|track| track.id == id);
        let Some((contig, transcripts)) = track.and_then(|track| gene_in_view(session, track))
        else {
            self.warn(NO_GENE.to_owned());
            return;
        };
        let spans = transcripts.iter().map(Feature::span);
        let Some(gene) = spans.reduce(Region::hull) else {
            return;
        };
        if gene.len() > LONGEST {
            self.warn(TOO_LONG.to_owned());
            return;
        }
        let length = session.reference.assembly.contigs()[contig].length;
        let region = gene.expand(AROUND, length);
        let exons = transcripts.iter().flat_map(Feature::blocks).copied();
        let Some(fold) = Fold::new(region, exons) else {
            return;
        };
        let transcripts: Vec<Feature> = transcripts
            .iter()
            .map(|transcript| {
                // The view is about one gene, so each transcript shows its own ID.
                let name = transcript.id().unwrap_or(transcript.name()).to_owned();
                fold.feature(transcript).with_name(name)
            })
            .collect();
        let gene = session
            .tracks
            .iter()
            .find(|track| track.id == id)
            .and_then(|track| gene_in_view(session, track))
            .and_then(|(_, features)| Some(features.first()?.name().to_owned()))
            .unwrap_or_default();
        self.drop_cards();
        self.folded = Some(ExonView {
            gene,
            contig,
            fold: Arc::new(fold),
            transcripts,
            number: 0,
            inputs: None,
            lanes: None,
        });
    }

    /// Reads the lanes again when the read tracks changed.
    pub(super) fn refresh_folded(&mut self) -> Task<Message> {
        let (Some(view), Some(session)) = (&mut self.folded, &self.session) else {
            self.folded = None;
            return Task::none();
        };
        let inputs = ExonView::inputs(session);
        if view.inputs.as_ref() == Some(&inputs) {
            return Task::none();
        }
        view.number = READINGS.fetch_add(1, Ordering::Relaxed) + 1;
        view.inputs = Some(inputs);
        view.lanes = None;
        let jobs = jobs(session, view.contig);
        let (number, fold) = (view.number, Arc::clone(&view.fold));
        let reference = Arc::clone(&session.reference);
        Task::perform(
            async move { read_lanes(jobs, &reference, &fold).map(Arc::new) },
            move |result| Message::Folded(Folding::Read(number, result)),
        )
    }

    /// Shows the exon or the intron at a place of the view in the tracks.
    fn go_to_fold(&mut self, x: f32) -> Task<Message> {
        let (Some(view), Some(session)) = (&self.folded, &self.session) else {
            return Task::none();
        };
        let share = f64::from(x / self.main_width(session)).clamp(0.0, 1.0);
        let place = (share * view.fold.length() as f64) as u64;
        let Some(part) = view.fold.part(place) else {
            return Task::none();
        };
        let contig = view.contig;
        self.folded = None;
        self.go_to(Target {
            contig,
            span: Span::Region(part.expand(part.len() / 10 + 20, u64::MAX)),
        })
    }

    fn export_folded(&mut self, path: PathBuf) -> Task<Message> {
        let (Some(view), Some(session)) = (&self.folded, &self.session) else {
            return Task::none();
        };
        let width = self.main_width(session);
        let title = format!("Exons of {}", view.gene);
        let locus = session.region_text(view.contig, view.fold.region());
        let scene = view.scene(width, session.drawing.labels.size);
        self.save_scene(path, (&title, &locus), scene)
    }

    pub(super) fn folded_view<'a>(&'a self, session: &'a Session) -> Option<Element<'a, Message>> {
        let view = self.folded.as_ref()?;
        let width = self.main_width(session);
        let (primitives, height) = view.scene(width, session.drawing.labels.size);
        let canvas = scene::view(primitives, height)
            .on_click(|pointer| Message::Folded(Folding::Go(pointer.local.x)));
        // The lanes of the reads come under the transcripts.
        let lanes = read_tracks(session).count();
        if view.lanes.is_none() && lanes > 0 {
            let bars = skeleton::view(lanes as f32 * drawing::LANE);
            return Some(column![header(view, session), hairline(), canvas, bars].into());
        }
        let bar = Scrollbar::new().width(6).scroller_width(6).margin(0);
        let body = scrollable(canvas)
            .direction(Direction::Vertical(bar))
            .style(style::scrollbar)
            .width(Length::Fill)
            .height(Length::Fill);
        Some(column![header(view, session), hairline(), body].into())
    }
}

/// The name, the color and the least junction reads of each read track, with its load.
type Jobs = Vec<(Job, (String, genie_core::Hue, u32))>;

fn jobs(session: &Session, contig: usize) -> Jobs {
    let assembly = &session.reference.assembly;
    read_tracks(session)
        .filter_map(|track| {
            let job = Job::of(&session.tracks, track, (assembly, contig), (1, 1))?;
            let about = (track.name.clone(), track.hue, track.plot.junction_reads);
            Some((job, about))
        })
        .collect()
}

fn read_lanes(jobs: Jobs, reference: &Reference, fold: &Fold) -> Result<Vec<Lane>, String> {
    let lanes = jobs.into_iter().map(|(job, about)| {
        let found = lane(&job, reference, fold, about);
        found.transpose()
    });
    lanes.flatten().collect()
}

/// The bar over the view, with the gene, what the view does and the buttons.
fn header<'a>(view: &ExonView, session: &Session) -> Element<'a, Message> {
    let count = view.transcripts.len();
    let transcripts = match count {
        1 => "1 transcript".to_owned(),
        _ => format!("{} transcripts", grouped(count as u64)),
    };
    let place = session.region_text(view.contig, view.fold.region());
    let mut words = format!("{place} · {transcripts}");
    if let Some(Err(error)) = &view.lanes {
        words.push_str(" · ");
        words.push_str(error);
    }
    let row = row![
        text(format!("Exons · {}", view.gene))
            .font(font::UI_STRONG)
            .size(12)
            .wrapping(Wrapping::None),
        container(
            text(words)
                .size(11)
                .style(style::muted)
                .wrapping(Wrapping::None)
        )
        .width(Length::Fill)
        .clip(true),
        button(text("Export…").size(12))
            .padding([3, 8])
            .style(style::ghost)
            .on_press(Message::Folded(Folding::Export)),
        button(icon::view(Icon::Close, 12.0))
            .width(20)
            .height(20)
            .padding(0)
            .style(style::ghost)
            .on_press(Message::Folded(Folding::Close)),
    ]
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

    use genie_core::Feature;
    use genie_core::alignment::{Alignment, Op};
    use iced_test::simulator;

    use super::{Folding, jobs, read_lanes};
    use crate::app::tests::is_loading;
    use crate::app::{Change, Genie, Message};
    use crate::scratch::{Scratch, read as aligned};

    /// Two transcripts of GENEA with exons at 1,000, 5,000 and 9,000. The second one skips the exon
    /// in the middle. GENEB has no intron.
    const GENES: &str = "chr1\t1000\t9300\tGENEA\t0\t+\t1050\t9200\t0\t3\t200,150,300,\t0,4000,8000,\n\
                         chr1\t1000\t9300\tGENEA\t0\t+\t1050\t9200\t0\t2\t200,300,\t0,8000,\n\
                         chr1\t9500\t9900\tGENEB\t0\t+\t9500\t9900\t0\t1\t400,\t0,\n";

    /// Reads of 100 bases across the junctions of GENEA.
    fn spliced(count: usize, start: u64, skip: u32) -> Vec<Alignment> {
        (0..count)
            .map(|index| {
                let mut read = aligned(&format!("s{start}-{index}"), start, 100, 0);
                read.cigar = vec![(Op::Match, 50), (Op::Skip, skip), (Op::Match, 50)];
                read
            })
            .collect()
    }

    pub(in crate::app) fn genie(scratch: &Scratch) -> Genie {
        let mut genie = Genie::default();
        genie.settings.motion = false;
        let reference = scratch.reference(&[("chr1", &"ACGTTGCA".repeat(1_250))]);
        let _ = genie.update(Message::Opened(Ok(reference)));
        let _ = genie.update(Message::Resized(1_000.0));
        let mut reads: Vec<Alignment> = (0..40)
            .map(|at| aligned(&format!("a{at}"), 1_000 + at * 2, 100, 0))
            .collect();
        reads.extend(spliced(12, 1_150, 3_800));
        reads.extend(spliced(4, 1_151, 7_799));
        reads.extend((0..30).map(|at| aligned(&format!("c{at}"), 9_000 + at * 5, 100, 0)));
        reads.sort_by_key(|read| read.start);
        let bam = scratch.bam("liver.bam", ("chr1", 10_000), &reads);
        for file in [scratch.file("genes.bed", GENES), bam] {
            let source = crate::track::open(file).unwrap();
            let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
        }
        load_genes(&mut genie);
        genie
    }

    /// Loads the genes at once, as the task of the track would.
    fn load_genes(genie: &mut Genie) {
        let session = genie.session.as_mut().unwrap();
        let whole = genie_core::Region::between(0, 10_000);
        let assembly = &session.reference.assembly;
        let job = crate::track::Job::of(&session.tracks, &session.tracks[0], (assembly, 0), (1, 1));
        let loaded = job.unwrap().load(&session.reference, whole).unwrap();
        session.tracks[0].slot.wanted = Some((0, whole));
        session.tracks[0].accept_at(0, 0, whole, Ok(Arc::new(loaded)));
    }

    /// Reads the lanes at once, as the task of the view would.
    pub(in crate::app) fn read_now(genie: &mut Genie) {
        let (session, view) = (
            genie.session.as_ref().unwrap(),
            genie.folded.as_ref().unwrap(),
        );
        let lanes = read_lanes(jobs(session, view.contig), &session.reference, &view.fold);
        let number = view.number;
        send(genie, Folding::Read(number, lanes.map(Arc::new)));
    }

    fn send(genie: &mut Genie, folding: Folding) {
        let _ = genie.update(Message::Folded(folding));
    }

    fn shows(genie: &Genie, words: &str) -> bool {
        simulator(genie.view()).find(words).is_ok()
    }

    #[test]
    fn the_exons_of_a_gene_fill_the_view() {
        let scratch = Scratch::new("folded-view");
        let mut genie = genie(&scratch);
        let _ = genie.update(Message::TrackMenu(0, iced::Point::new(100.0, 40.0)));
        assert!(shows(&genie, "Exon view"));
        send(&mut genie, Folding::Open(0));
        let place = "chr1:801-9,500 · 2 transcripts";
        assert!(shows(&genie, "Exons · GENEA"));
        assert!(shows(&genie, place) && is_loading(&genie));
        read_now(&mut genie);
        assert!(shows(&genie, place));
        let view = genie.folded.as_ref().unwrap();
        // The exons have 650 bases, and each of the four other parts has 650 / 16 = 40 places.
        assert_eq!(view.fold.length(), 650 + 4 * 40);
        let lane = &view.lanes()[0];
        let counts: Vec<u32> = lane
            .junctions
            .iter()
            .map(|junction| junction.count)
            .collect();
        assert_eq!((lane.name.as_str(), counts), ("liver.bam", vec![12, 4]));
        // The second exon is at the places 280-430 of 810.
        let width = genie.main_width(genie.session.as_ref().unwrap());
        send(&mut genie, Folding::Go(width * 300.0 / 810.0));
        assert!(genie.folded.is_none());
        let view = genie.session.as_ref().unwrap().view(0).1.visible();
        assert_eq!((view.start(), view.end()), (4_965, 5_185));
    }

    /// A GTF file has the name of the gene and the ID of each transcript.
    #[test]
    fn each_transcript_shows_its_id() {
        let scratch = Scratch::new("folded-ids");
        let mut genie = Genie::default();
        let reference = scratch.reference(&[("chr1", &"ACGTTGCA".repeat(1_250))]);
        let _ = genie.update(Message::Opened(Ok(reference)));
        let _ = genie.update(Message::Resized(1_000.0));
        let exon = |id: &str, start: u32| {
            let end = start + 99;
            format!(
                "chr1\tx\texon\t{start}\t{end}\t.\t+\t.\tgene_id \"G1\"; transcript_id \"{id}\"; gene_name \"GENEA\";\n"
            )
        };
        let lines = [
            ("NM_1.1", 1_001),
            ("NM_1.1", 5_001),
            ("NM_2.1", 1_001),
            ("NM_2.1", 9_001),
        ];
        let text: String = lines.map(|(id, start)| exon(id, start)).concat();
        let source = crate::track::open(scratch.file("genes.gtf", &text)).unwrap();
        let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
        load_genes(&mut genie);
        send(&mut genie, Folding::Open(0));
        let view = genie.folded.as_ref().unwrap();
        let names: Vec<&str> = view.transcripts.iter().map(Feature::name).collect();
        assert_eq!(
            (view.gene.as_str(), names),
            ("GENEA", vec!["NM_1.1", "NM_2.1"])
        );
    }

    #[test]
    fn the_view_follows_the_read_tracks() {
        let scratch = Scratch::new("folded-tracks");
        let mut genie = genie(&scratch);
        send(&mut genie, Folding::Open(0));
        read_now(&mut genie);
        let before = genie.folded.as_ref().unwrap().number;
        let _ = genie.update(Message::TrackChanged(1, Change::Remove));
        assert_ne!(genie.folded.as_ref().unwrap().number, before);
        send(&mut genie, Folding::Close);
        assert!(genie.folded.is_none());
        // Without a transcript in view, the view does not open and says why.
        let _ = genie.update(Message::LocusEdited("chr1:9,600-9,800".to_owned()));
        let _ = genie.update(Message::LocusSubmitted);
        load_genes(&mut genie);
        send(&mut genie, Folding::Open(0));
        assert!(genie.folded.is_none() && shows(&genie, super::NO_GENE));
    }

    #[test]
    fn the_view_exports_an_image() {
        let scratch = Scratch::new("folded-export");
        let mut genie = genie(&scratch);
        send(&mut genie, Folding::Open(0));
        read_now(&mut genie);
        let path = scratch.file("exons.svg", "");
        send(&mut genie, Folding::ExportPicked(Some(path.clone())));
        let svg = std::fs::read_to_string(&path).unwrap();
        for words in ["Exons of GENEA", "liver.bam", "chr1:801-9,500"] {
            assert!(svg.contains(words), "{words}");
        }
    }
}
