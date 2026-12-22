//! The protein of a gene under the tracks. The variants of the variant tracks stand on it as pins,
//! and the domains of the domain tracks are under it.

use std::fmt::Write as _;
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};

use genie_core::protein::Kind;
use genie_core::{Feature, Region, Span, Target, effect, grouped};
use genie_formats::fields::{Field, Rule};
use genie_render::protein::{self as drawing, Domain, Hit};
use iced::widget::scrollable::{Direction, Scrollbar};
use iced::widget::text::Wrapping;
use iced::widget::{column, container, row, scrollable, space, text};
use iced::{Alignment, Element, Length, Task};

use super::effects::is_uniprot;
use super::folded::nearest_gene;
use super::view::hairline;
use super::{Genie, Message, Session};
use crate::button::button;
use crate::icon::{self, Icon};
use crate::theme::{data, tokens};
use crate::track::around::Input;
use crate::track::protein::{Found, Job, MOST, read};
use crate::track::{self, Keep, Track, domains};
use crate::{font, scene, style};

const NO_GENE: &str = "No transcript with a coding part is in view. Go to a gene first.";
const NO_TRACK: &str = "Open a VCF file to see its variants on the protein.";
/// The height of the bar, and the most height of the panel.
const BAR: f32 = 28.0;
const HIGHEST: f32 = 300.0;
/// The bases on each side of a variant that a click on its pin shows.
const AROUND: u64 = 30;

/// The numbers of the readings, so that the variants of an earlier reading do not come into a
/// panel.
static READINGS: AtomicU64 = AtomicU64::new(0);

#[derive(Debug, Clone, PartialEq)]
pub enum Proteining {
    /// Shows the protein of the gene of a feature track that is in view, or closes it.
    Open(u64),
    Close,
    /// Shows the next or the previous transcript of the gene.
    Step(bool),
    /// Hides the variants of a kind, or shows them again.
    Kind(Kind),
    /// The place of the pointer in the scene.
    Hover(Option<(f32, f32)>),
    /// Shows the variant or the domain at a place of the scene in the tracks.
    Go(f32, f32),
    Read(u64, Result<Arc<Found>, String>),
    Export,
    ExportPicked(Option<PathBuf>),
}

/// What the variants and the domains come from. It has the place of the transcript, the filter of
/// each variant track and the IDs of the domain tracks.
type Inputs = (usize, Vec<(u64, Vec<Rule>)>, Vec<u64>);

/// A transcript of the gene, with the fields of its file and its ID.
#[derive(Debug)]
struct Transcript {
    feature: Feature,
    fields: Vec<Field>,
    id: String,
}

/// The protein of a transcript of a gene.
#[derive(Debug)]
pub(super) struct ProteinPanel {
    track: u64,
    contig: usize,
    gene: String,
    transcripts: Vec<Transcript>,
    at: usize,
    hidden: Vec<Kind>,
    hover: Option<(f32, f32)>,
    number: u64,
    stop: Arc<AtomicBool>,
    inputs: Option<Inputs>,
    /// The domains of the domain files, and the variants and the domains of the other files.
    domains: Vec<Domain>,
    found: Option<Result<Arc<Found>, String>>,
}

impl Drop for ProteinPanel {
    /// Stops the reading of a panel that closes.
    fn drop(&mut self) {
        self.stop.store(true, Ordering::Relaxed);
    }
}

/// The order of the transcripts of a gene. The one that MANE or Ensembl picked for the gene comes
/// first, then the one with the longest protein.
fn rank(transcript: &Transcript) -> (u8, std::cmp::Reverse<u64>) {
    let has = |tag: &str| {
        let mut values = transcript.fields.iter().map(|field| &field.value);
        values.any(|value| value.replace(' ', "_").contains(tag))
    };
    let picked = if has("MANE_Select") {
        0
    } else if has("Ensembl_canonical") {
        1
    } else {
        2
    };
    let length = effect::coding_length(&transcript.feature).unwrap_or(0);
    (picked, std::cmp::Reverse(length))
}

fn variant_tracks(session: &Session) -> impl Iterator<Item = &Track> {
    let shown = |track: &&Track| track.source.has_variants() && !track.hidden;
    let plain = |track: &&Track| track.lift.is_none();
    session.tracks.iter().filter(shown).filter(plain)
}

/// The name, the file and the filter of each variant track.
fn files(session: &Session) -> Vec<(String, Input, Keep)> {
    variant_tracks(session)
        .map(|track| {
            let keep = Keep::of(&session.tracks, track, &session.reference);
            (track.name.clone(), Input::of(track), keep)
        })
        .collect()
}

fn domain_tracks(session: &Session) -> impl Iterator<Item = &Track> {
    let has = |track: &&Track| track.source.has_domains() || is_uniprot(&track.source);
    session.tracks.iter().filter(has)
}

impl ProteinPanel {
    fn transcript(&self) -> &Transcript {
        &self.transcripts[self.at]
    }

    fn inputs(&self, session: &Session) -> Inputs {
        let variants = variant_tracks(session);
        let variants = variants.map(|track| (track.id, track.filter.rules.clone()));
        let domains = domain_tracks(session).map(|track| track.id);
        (self.at, variants.collect(), domains.collect())
    }

    fn found(&self) -> Option<&Found> {
        self.found.as_ref()?.as_ref().ok().map(Arc::as_ref)
    }

    /// The protein for the drawing, and the place of each of its sites in the variants.
    fn drawn(&self, session: &Session) -> (drawing::Protein, Vec<usize>) {
        let transcript = &self.transcript().feature;
        let found = self.found();
        let sites = found.map_or(&[][..], |found| &found.sites);
        let kept: Vec<usize> = (0..sites.len())
            .filter(|index| !self.hidden.contains(&sites[*index].kind))
            .collect();
        let mut domains = self.domains.clone();
        domains.extend(found.into_iter().flat_map(|found| found.domains.clone()));
        domains.sort_by_key(|domain| (domain.first, std::cmp::Reverse(domain.last)));
        let (contig, viewport) = session.view(0);
        let visible = (contig == self.contig).then(|| viewport.visible());
        let splices = effect::splices(transcript);
        let codons = effect::coding_length(transcript).unwrap_or(0) / 3;
        let stop = u64::from(found.is_some_and(|found| found.stop));
        let protein = drawing::Protein {
            length: codons.saturating_sub(stop),
            splices: splices.iter().map(|base| *base as f32 / 3.0).collect(),
            domains,
            sites: kept
                .iter()
                .map(|index| drawing::Site {
                    at: sites[*index].at,
                    kind: sites[*index].kind,
                    name: sites[*index].name(),
                })
                .collect(),
            view: visible
                .and_then(|region| effect::amino_acids(transcript, region))
                .map(|(first, last)| (first, last.min(codons - stop).max(first))),
        };
        (protein, kept)
    }

    /// The words about the part under the pointer, or about the whole protein.
    fn words(
        &self,
        session: &Session,
        (protein, kept): &(drawing::Protein, Vec<usize>),
        hit: Option<Hit>,
    ) -> String {
        match (hit, self.found()) {
            (Some(Hit::Site(site)), Some(found)) => return found.sites[kept[site]].words(),
            (Some(Hit::Domain(domain)), _) => {
                let Domain {
                    first, last, name, ..
                } = &protein.domains[domain];
                return format!("{name} · aa {}-{}", grouped(*first), grouped(*last));
            }
            _ => {}
        }
        if variant_tracks(session).next().is_none() {
            return NO_TRACK.to_owned();
        }
        match &self.found {
            None => "Reading the variants…".to_owned(),
            Some(Err(error)) => error.clone(),
            Some(Ok(found)) if found.more => {
                format!("The first {} variants show.", grouped(MOST as u64))
            }
            Some(Ok(found)) if found.sites.is_empty() => {
                "No variant changes this protein.".to_owned()
            }
            Some(Ok(_)) => String::new(),
        }
    }
}

impl Genie {
    pub(super) fn proteining(&mut self, proteining: Proteining) -> Task<Message> {
        match proteining {
            Proteining::Open(track) => self.open_protein(track),
            Proteining::Close => self.protein = None,
            Proteining::Go(x, y) => return self.go_to_protein((x, y)),
            Proteining::Export => return self.pick_protein_file(),
            Proteining::ExportPicked(Some(path)) => return self.export_protein(path),
            Proteining::ExportPicked(None) => {}
            other => {
                if let Some(panel) = &mut self.protein {
                    update(panel, other);
                }
            }
        }
        Task::none()
    }

    fn open_protein(&mut self, id: u64) {
        self.close_menus();
        let Some(session) = &self.session else {
            return;
        };
        let track = session.tracks.iter().find(|track| track.id == id);
        let gene = track.and_then(|track| {
            let (contig, features) = nearest_gene(session, track, &effect::readable)?;
            Some((track, contig, features))
        });
        let Some((track, contig, features)) = gene else {
            self.warn(NO_GENE.to_owned());
            return;
        };
        let mut transcripts: Vec<Transcript> = features
            .into_iter()
            .map(|feature| {
                let fields = track::feature_fields(&track.source, &feature);
                let id = domains::transcript_id(&feature, &fields);
                Transcript {
                    feature,
                    fields,
                    id,
                }
            })
            .collect();
        transcripts.sort_by_key(rank);
        let gene = transcripts[0].feature.name().to_owned();
        let open = self.protein.as_ref();
        let open = open.is_some_and(|panel| panel.track == id && panel.gene == gene);
        self.close_panels();
        self.protein = (!open).then(|| ProteinPanel {
            track: id,
            contig,
            gene,
            transcripts,
            at: 0,
            hidden: Vec::new(),
            hover: None,
            number: 0,
            stop: Arc::new(AtomicBool::new(false)),
            inputs: None,
            domains: Vec::new(),
            found: None,
        });
    }

    /// Reads the variants again when the transcript or the tracks changed. The panel closes when
    /// its track closes.
    pub(super) fn refresh_protein(&mut self) -> Task<Message> {
        let (Some(panel), Some(session)) = (&mut self.protein, &self.session) else {
            self.protein = None;
            return Task::none();
        };
        if !session.tracks.iter().any(|track| track.id == panel.track) {
            self.protein = None;
            return Task::none();
        }
        let inputs = panel.inputs(session);
        if panel.inputs.as_ref() == Some(&inputs) {
            return Task::none();
        }
        panel.stop.store(true, Ordering::Relaxed);
        panel.stop = Arc::new(AtomicBool::new(false));
        panel.number = READINGS.fetch_add(1, Ordering::Relaxed) + 1;
        (panel.inputs, panel.found) = (Some(inputs), None);
        let transcript = panel.transcript();
        let domain_files = session
            .tracks
            .iter()
            .filter_map(|track| track.source.domains());
        let placed = domain_files.flat_map(|file| file.on(&transcript.feature, &transcript.fields));
        panel.domains = placed.collect();
        let load = |track: &Track| {
            let place = (&session.reference.assembly, panel.contig);
            track::Job::of(&session.tracks, track, place, (1, 1))
        };
        let on_genome = domain_tracks(session).filter(|track| !track.source.has_domains());
        let job = Job {
            transcript: panel.transcript().feature.clone(),
            contig: panel.contig,
            variants: files(session),
            domains: on_genome.filter_map(load).collect(),
            reference: Arc::clone(&session.reference),
        };
        let (number, stop) = (panel.number, Arc::clone(&panel.stop));
        Task::perform(
            async move { read(&job, &stop).map(Arc::new) },
            move |result| Message::Protein(Proteining::Read(number, result)),
        )
    }

    /// Shows the variant or the domain at a place of the scene in the tracks.
    fn go_to_protein(&mut self, at: (f32, f32)) -> Task<Message> {
        let (Some(panel), Some(session)) = (&self.protein, &self.session) else {
            return Task::none();
        };
        let (protein, kept) = panel.drawn(session);
        let region = match drawing::hit(&protein, self.main_width(session), at) {
            Some(Hit::Site(site)) => panel
                .found()
                .map(|found| found.sites[kept[site]].span.expand(AROUND, u64::MAX)),
            Some(Hit::Domain(domain)) => {
                let Domain { first, last, .. } = protein.domains[domain];
                let blocks = effect::protein_blocks(&panel.transcript().feature, (first, last));
                blocks.and_then(|blocks| blocks.into_iter().reduce(Region::hull))
            }
            None => None,
        };
        let contig = panel.contig;
        region.map_or_else(Task::none, |region| {
            self.go_to(Target {
                contig,
                span: Span::Region(region),
            })
        })
    }

    fn pick_protein_file(&mut self) -> Task<Message> {
        let gene = self.protein.as_ref().map(|panel| panel.gene.clone());
        let name = format!("{} protein.png", gene.unwrap_or_default());
        let pick = super::export::save_image("Export the protein", name);
        Task::perform(pick, |path| {
            Message::Protein(Proteining::ExportPicked(path))
        })
    }

    fn export_protein(&mut self, path: PathBuf) -> Task<Message> {
        let (Some(panel), Some(session)) = (&self.protein, &self.session) else {
            return Task::none();
        };
        let width = self.main_width(session);
        let (mut protein, _) = panel.drawn(session);
        protein.view = None;
        let scene = drawing::scene(&protein, width, None);
        let transcript = panel.transcript();
        let title = format!("{} · {}", panel.gene, transcript.id);
        let locus = session.region_text(panel.contig, transcript.feature.span());
        self.save_scene(path, (&title, &locus), scene)
    }

    pub(super) fn protein_view<'a>(&'a self, session: &'a Session) -> Option<Element<'a, Message>> {
        let panel = self.protein.as_ref()?;
        let width = self.main_width(session);
        let drawn = panel.drawn(session);
        let hit = panel.hover.and_then(|at| drawing::hit(&drawn.0, width, at));
        let words = panel.words(session, &drawn, hit);
        let (primitives, height) = drawing::scene(&drawn.0, width, hit);
        let canvas = scene::view(primitives, height)
            .on_hover(|pointer| {
                let at = pointer.map(|pointer| (pointer.local.x, pointer.local.y));
                Message::Protein(Proteining::Hover(at))
            })
            .on_click(|pointer| Message::Protein(Proteining::Go(pointer.local.x, pointer.local.y)));
        let bar = Scrollbar::new().width(6).scroller_width(6).margin(0);
        let body = scrollable(canvas)
            .direction(Direction::Vertical(bar))
            .style(style::scrollbar)
            .width(Length::Fill)
            .height(Length::Fill);
        Some(
            container(column![
                hairline(),
                header(panel, drawn.0.length, words),
                body
            ])
            .id("protein-panel")
            .width(Length::Fill)
            .height((BAR + 1.0 + height).min(HIGHEST))
            .style(|theme| container::background(tokens(theme).bar))
            .into(),
        )
    }
}

/// Changes a panel with a message that needs no other part of genie.
fn update(panel: &mut ProteinPanel, proteining: Proteining) {
    match proteining {
        Proteining::Step(forward) => {
            let count = panel.transcripts.len();
            let step = if forward { 1 } else { count - 1 };
            panel.at = (panel.at + step) % count;
        }
        Proteining::Kind(kind) => {
            let before = panel.hidden.len();
            panel.hidden.retain(|hidden| *hidden != kind);
            if panel.hidden.len() == before {
                panel.hidden.push(kind);
            }
        }
        Proteining::Hover(at) => panel.hover = at,
        Proteining::Read(number, result) if number == panel.number => panel.found = Some(result),
        _ => {}
    }
}

/// The number of the variants of a kind with its color. A push hides them.
fn kind_button<'a>(kind: Kind, count: usize, hidden: bool) -> Element<'a, Message> {
    let dot = container(space()).width(8).height(8).style(move |theme| {
        let color = match drawing::paint(kind) {
            genie_render::scene::Paint::Hue(hue) => data(theme).hues[hue as usize],
            _ => tokens(theme).muted,
        };
        container::Style {
            border: iced::Border::default().rounded(4),
            ..container::background(if hidden { tokens(theme).line } else { color })
        }
    });
    let words = text(format!("{} {}", grouped(count as u64), kind.words()))
        .size(12)
        .wrapping(Wrapping::None)
        .style(if hidden { style::muted } else { text::default });
    button(row![dot, words].spacing(5).align_y(Alignment::Center))
        .padding([3, 6])
        .style(style::ghost)
        .on_press(Message::Protein(Proteining::Kind(kind)))
        .into()
}

fn arrow<'a>(icon: Icon, forward: bool) -> Element<'a, Message> {
    button(icon::view(icon, 11.0))
        .width(18)
        .height(18)
        .padding(0)
        .style(style::ghost)
        .on_press(Message::Protein(Proteining::Step(forward)))
        .into()
}

/// The bar of the panel, with the transcript, the kinds of the variants, the words and the buttons.
fn header<'a>(panel: &ProteinPanel, length: u64, words: String) -> Element<'a, Message> {
    let count = panel.transcripts.len();
    let mut about = format!("{} · {} aa", panel.transcript().id, grouped(length));
    if count > 1 {
        let _ = write!(about, " · {} of {count}", panel.at + 1);
    }
    let muted = |words: String| {
        text(words)
            .size(11)
            .style(style::muted)
            .wrapping(Wrapping::None)
    };
    let steps =
        (count > 1).then(|| row![arrow(Icon::Back, false), arrow(Icon::Forward, true)].spacing(1));
    let sites = panel.found().map_or(&[][..], |found| &found.sites);
    let kinds = Kind::ALL.into_iter().filter_map(|kind| {
        let count = sites.iter().filter(|site| site.kind == kind).count();
        (count > 0).then(|| kind_button(kind, count, panel.hidden.contains(&kind)))
    });
    let title = text(format!("Protein · {}", panel.gene))
        .font(font::UI_STRONG)
        .size(12)
        .wrapping(Wrapping::None);
    row![title, muted(about)]
        .push(steps)
        .push(row(kinds))
        .push(container(muted(words)).width(Length::Fill).clip(true))
        .push(
            button(text("Export…").size(12))
                .padding([3, 8])
                .style(style::ghost)
                .on_press(Message::Protein(Proteining::Export)),
        )
        .push(
            button(icon::view(Icon::Close, 12.0))
                .width(20)
                .height(20)
                .padding(0)
                .style(style::ghost)
                .on_press(Message::Protein(Proteining::Close)),
        )
        .spacing(8)
        .align_y(Alignment::Center)
        .padding([3, 8])
        .height(BAR)
        .into()
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use genie_core::protein::Kind;
    use genie_render::protein::{self as drawing, Hit};
    use iced_test::simulator;

    use super::{Proteining, read};
    use crate::app::{Change, Genie, Message};
    use crate::scratch::Scratch;
    use crate::track::protein::Job;

    /// Two transcripts of GENEA. The coding part of the first one is ATGGCAGCATAA with an intron
    /// after 6 bases. The second one stops before the intron.
    const GENES: &str = "chr1\tx\ttranscript\t1001\t2008\t.\t+\t.\tgene_id \"A\"; gene_name \"GENEA\"; transcript_id \"TA1.2\"; protein_id \"PA1.1\";\n\
        chr1\tx\texon\t1001\t1008\t.\t+\t.\tgene_id \"A\"; gene_name \"GENEA\"; transcript_id \"TA1.2\"; protein_id \"PA1.1\";\n\
        chr1\tx\texon\t2001\t2008\t.\t+\t.\tgene_id \"A\"; gene_name \"GENEA\"; transcript_id \"TA1.2\"; protein_id \"PA1.1\";\n\
        chr1\tx\tCDS\t1003\t1008\t.\t+\t0\tgene_id \"A\"; gene_name \"GENEA\"; transcript_id \"TA1.2\"; protein_id \"PA1.1\";\n\
        chr1\tx\tCDS\t2001\t2006\t.\t+\t0\tgene_id \"A\"; gene_name \"GENEA\"; transcript_id \"TA1.2\"; protein_id \"PA1.1\";\n\
        chr1\tx\ttranscript\t1001\t1100\t.\t+\t.\tgene_id \"A\"; gene_name \"GENEA\"; transcript_id \"TA2.1\";\n\
        chr1\tx\texon\t1001\t1100\t.\t+\t.\tgene_id \"A\"; gene_name \"GENEA\"; transcript_id \"TA2.1\";\n\
        chr1\tx\tCDS\t1003\t1011\t.\t+\t0\tgene_id \"A\"; gene_name \"GENEA\"; transcript_id \"TA2.1\";\n";
    const CALLS: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
        chr1\t1007\trs1\tC\tT\t.\tPASS\t.\n\
        chr1\t1008\trs2\tA\tG\t.\tq10\t.\n\
        chr1\t2001\t.\tG\tGA\t.\tPASS\t.\n";
    const DOMAINS: &str = "PA1.1\tmd5\t3\tPfam\tPF00001\tKinase\t2\t3\t1E-9\tT\t01-01-2026\n";

    fn genie(scratch: &Scratch, files: &[(&str, &str)]) -> Genie {
        let mut genie = Genie::default();
        genie.settings.motion = false;
        let mut bases = vec![b'A'; 4_000];
        bases[1_000..1_010].copy_from_slice(b"CCATGGCAGT");
        bases[1_998..2_008].copy_from_slice(b"AGGCATAACC");
        let bases = String::from_utf8(bases).unwrap();
        let _ = genie.update(Message::Opened(Ok(scratch.reference(&[("chr1", &bases)]))));
        let _ = genie.update(Message::Resized(1_000.0));
        for (name, text) in files {
            let source = crate::track::open(scratch.file(name, text)).unwrap();
            let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
        }
        genie.load_now();
        genie
    }

    fn send(genie: &mut Genie, proteining: Proteining) {
        let _ = genie.update(Message::Protein(proteining));
    }

    /// Reads the variants now, as the task of the panel does.
    fn read_now(genie: &mut Genie) {
        let (panel, session) = (
            genie.protein.as_ref().unwrap(),
            genie.session.as_ref().unwrap(),
        );
        let job = Job {
            transcript: panel.transcript().feature.clone(),
            contig: panel.contig,
            variants: super::files(session),
            domains: Vec::new(),
            reference: Arc::clone(&session.reference),
        };
        let found = read(&job, &panel.stop).map(Arc::new);
        let number = panel.number;
        send(genie, Proteining::Read(number, found));
    }

    fn shows(genie: &Genie, words: &str) -> bool {
        simulator(genie.view()).find(words).is_ok()
    }

    /// The panel shows the longest protein of the gene in view with its variants and domains, and
    /// the count of each kind. A push on a kind hides its variants.
    #[test]
    fn a_gene_shows_its_protein_with_the_variants_and_the_domains() {
        let scratch = Scratch::new("protein-panel");
        let files = [
            ("genes.gtf", GENES),
            ("calls.vcf", CALLS),
            ("domains.tsv", DOMAINS),
        ];
        let mut genie = genie(&scratch, &files);
        let _ = genie.update(Message::TrackMenu(0, iced::Point::new(100.0, 40.0)));
        assert!(shows(&genie, "Protein view"));
        send(&mut genie, Proteining::Open(0));
        assert!(shows(&genie, "Protein · GENEA"));
        assert!(shows(&genie, "TA1.2 · 4 aa · 1 of 2"));
        assert!(shows(&genie, "Reading the variants…"));
        read_now(&mut genie);
        for words in ["1 missense", "1 synonymous", "1 truncating"] {
            assert!(shows(&genie, words), "{words}");
        }
        let session = genie.session.as_ref().unwrap();
        let (protein, _) = genie.protein.as_ref().unwrap().drawn(session);
        let names: Vec<&str> = protein
            .sites
            .iter()
            .map(|site| site.name.as_str())
            .collect();
        assert_eq!(names, ["A2V", "A2=", "A3fs"]);
        assert_eq!(
            (protein.length, protein.splices.as_slice()),
            (3, &[2.0][..])
        );
        let domain = &protein.domains[0];
        assert_eq!(
            (domain.first, domain.last, domain.name.as_str()),
            (2, 3, "Kinase (PF00001)")
        );
        assert_eq!(protein.view, Some((1, 3)));
        send(&mut genie, Proteining::Kind(Kind::Synonymous));
        let session = genie.session.as_ref().unwrap();
        let (protein, kept) = genie.protein.as_ref().unwrap().drawn(session);
        assert_eq!((protein.sites.len(), kept), (2, vec![0, 2]));
        assert!(
            shows(&genie, "1 synonymous"),
            "the count stays, to show them again"
        );
        send(&mut genie, Proteining::Kind(Kind::Synonymous));
        // The panel is for one gene, and the same item closes it.
        send(&mut genie, Proteining::Open(0));
        assert!(genie.protein.is_none());
    }

    /// The other transcripts of the gene come with the arrows. A change of the filter reads the
    /// variants again, and an old reading does not come into the panel.
    #[test]
    fn the_transcript_and_the_filter_read_the_variants_again() {
        let scratch = Scratch::new("protein-again");
        let mut genie = genie(&scratch, &[("genes.gtf", GENES), ("calls.vcf", CALLS)]);
        send(&mut genie, Proteining::Open(0));
        read_now(&mut genie);
        let first = genie.protein.as_ref().unwrap().number;
        send(&mut genie, Proteining::Step(true));
        assert!(shows(&genie, "TA2.1 · 3 aa · 2 of 2"));
        assert!(shows(&genie, "Reading the variants…"));
        send(&mut genie, Proteining::Read(first, Err("old".to_owned())));
        assert!(shows(&genie, "Reading the variants…"));
        send(&mut genie, Proteining::Step(true));
        read_now(&mut genie);
        assert!(shows(&genie, "1 synonymous"));
        let rule = genie_formats::fields::rule("keep", "Filter: PASS").unwrap();
        genie.session.as_mut().unwrap().tracks[1]
            .filter
            .rules
            .push(rule);
        let _ = genie.update(Message::Resized(1_000.0));
        assert!(shows(&genie, "Reading the variants…"));
        read_now(&mut genie);
        assert!(!shows(&genie, "1 synonymous") && shows(&genie, "1 missense"));
        let _ = genie.update(Message::TrackChanged(1, Change::Remove));
        assert!(shows(&genie, super::NO_TRACK));
        let _ = genie.update(Message::TrackChanged(0, Change::Remove));
        assert!(genie.protein.is_none(), "the panel closes with its track");
    }

    /// A click on a pin goes to the variant, and a click on a domain to its bases. The words about
    /// the part under the pointer show in the bar.
    #[test]
    fn pins_and_domains_lead_to_the_tracks() {
        let scratch = Scratch::new("protein-go");
        let files = [
            ("genes.gtf", GENES),
            ("calls.vcf", CALLS),
            ("domains.tsv", DOMAINS),
        ];
        let mut genie = genie(&scratch, &files);
        send(&mut genie, Proteining::Open(0));
        read_now(&mut genie);
        let place = |genie: &Genie, wanted: Hit| {
            let session = genie.session.as_ref().unwrap();
            let (protein, _) = genie.protein.as_ref().unwrap().drawn(session);
            let width = genie.main_width(session);
            let points = (0..200).flat_map(|y| (0..width as u32).step_by(2).map(move |x| (x, y)));
            points
                .map(|(x, y)| (x as f32, y as f32))
                .find(|at| drawing::hit(&protein, width, *at) == Some(wanted))
                .unwrap()
        };
        let visible = |genie: &Genie| genie.session.as_ref().unwrap().viewport.visible();
        let (x, y) = place(&genie, Hit::Site(2));
        send(&mut genie, Proteining::Hover(Some((x, y))));
        assert!(shows(&genie, "p.Ala3fs · c.7_8insA · calls.vcf"));
        send(&mut genie, Proteining::Go(x, y));
        assert!(visible(&genie).start() > 1_950 && visible(&genie).end() < 2_050);
        let (x, y) = place(&genie, Hit::Domain(0));
        send(&mut genie, Proteining::Hover(Some((x, y))));
        assert!(shows(&genie, "Kinase (PF00001) · aa 2-3"));
        send(&mut genie, Proteining::Go(x, y));
        let region = visible(&genie);
        assert!(region.start() <= 1_005 && region.end() >= 2_003 && region.len() < 1_200);
        send(&mut genie, Proteining::Hover(None));
        send(&mut genie, Proteining::Go(0.0, 0.0));
        assert_eq!(visible(&genie), region, "an empty place goes nowhere");
        let path = scratch.file("protein.svg", "").with_file_name("saved.svg");
        send(&mut genie, Proteining::ExportPicked(Some(path.clone())));
        let text = std::fs::read_to_string(path).unwrap();
        for words in ["GENEA · TA1.2", "A3fs", "Kinase (PF00001)", "3 aa"] {
            assert!(text.contains(words), "{words}");
        }
    }

    #[test]
    fn a_track_without_coding_genes_tells_what_to_do() {
        let scratch = Scratch::new("protein-none");
        let mut genie = genie(&scratch, &[("peaks.bed", "chr1\t100\t200\tpeak\n")]);
        send(&mut genie, Proteining::Open(0));
        assert!(genie.protein.is_none());
        assert!(shows(&genie, super::NO_GENE));
    }
}
