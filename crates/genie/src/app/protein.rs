//! The protein of a gene under the tracks. The variants of the variant tracks stand on it as pins,
//! and the domains of the domain tracks are under it.

use std::fmt::Write as _;
use std::io::Read as _;
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};

use genie_core::codon::Code;
use genie_core::protein::Kind;
use genie_core::structure::{self, Model};
use genie_core::{Feature, Region, Span, Target, effect, grouped};
use genie_formats::fields::{Field, Rule};
use genie_render::protein::{self as drawing, Domain, Hit};
use genie_render::structure::{self as shapes, Site as Dot, Spot, Structure, View};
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
use crate::location::Location;
use crate::theme::{data, tokens};
use crate::track::around::Input;
use crate::track::protein::{Found, Job, MOST, read};
use crate::track::{self, Keep, Track, domains};
use crate::{font, scene, skeleton, style};

const NO_GENE: &str = "No transcript with a coding part is in view. Go to a gene first.";
const NO_TRACK: &str = "Open a VCF file to see its variants on the protein.";
/// The height of the bar, and the most height of the panel.
const BAR: f32 = 28.0;
/// The height of a protein with the most rows of variants and one row of domains.
const USUAL: f32 = 190.0;
const NO_PROTEIN: &str = "Open the protein view of a gene, then open the structure.";
/// The height of a structure in the panel and in a picture.
const TALL: f32 = 270.0;
const FIGURE: f32 = 420.0;
/// The part of the width of the panel that the structure has, with its least and its most pixels.
const SHARE: f32 = 0.38;
const NARROWEST: f32 = 240.0;
const WIDEST: f32 = 480.0;
/// How much larger the structure is after one line of the wheel.
const STEP: f32 = 1.15;
/// The largest file of a structure.
const LARGEST: u64 = 200 << 20;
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
    /// Asks for the file of a structure, or closes the structure.
    Structure,
    StructurePicked(Option<PathBuf>),
    StructureRead(String, Result<Arc<Model>, String>),
    /// Turns the structure as far as the pointer pulled it.
    Turn(f32, f32),
    Zoom(f32),
    /// The place of the pointer in the structure.
    Point(Option<(f32, f32)>),
    /// Shows the variant or the amino acid at a place of the structure in the tracks.
    Find(f32, f32),
}

/// What the variants and the domains come from. It has the place of the transcript, the filter of
/// each variant track, the IDs of the domain tracks and the genetic code.
type Inputs = (usize, Vec<(u64, Vec<Rule>)>, Vec<u64>, Code);

/// A transcript of the gene, with the fields of its file and its ID.
#[derive(Debug)]
struct Transcript {
    feature: Feature,
    fields: Vec<Field>,
    id: String,
}

/// The structure of a file. It draws the chain with the amino acids of the transcript.
#[derive(Debug)]
struct Shape {
    name: String,
    model: Arc<Model>,
    /// The chain and how it stands, when the model has the protein.
    drawn: Option<(usize, Structure)>,
    view: View,
    hover: Option<(f32, f32)>,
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
    shape: Option<Shape>,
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
        let code = session.code(self.contig);
        (self.at, variants.collect(), domains.collect(), code)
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

    /// The width of the protein and of its structure in the panel.
    fn widths(&self, width: f32) -> (f32, f32) {
        if self.shape.is_none() {
            return (width, 0.0);
        }
        let own = (width * SHARE)
            .clamp(NARROWEST, WIDEST)
            .min(width / 2.0)
            .round();
        (width - own - 1.0, own)
    }

    /// Finds the chain of the structure that has the protein. A transcript with other amino acids
    /// can have none.
    fn fit(&mut self) {
        let found = self
            .found
            .as_ref()
            .and_then(|found| found.as_ref().ok())
            .cloned();
        if let (Some(shape), Some(found)) = (&mut self.shape, found) {
            let placed = structure::place(&shape.model, &found.sequence);
            shape.drawn = placed
                .and_then(|placed| Some((placed.chain, Structure::new(&shape.model, &placed)?)));
            shape.hover = None;
        }
    }

    /// The part of the structure under the pointer.
    fn spot(&self, protein: &drawing::Protein, width: f32) -> Option<Spot> {
        let shape = self.shape.as_ref()?;
        let (_, structure) = shape.drawn.as_ref()?;
        let area = (self.widths(width).1, TALL);
        shapes::spot(structure, &shape.view, area, &dots(protein), shape.hover?)
    }

    /// The words about an amino acid of the structure.
    fn residue_words(&self, index: usize) -> Option<String> {
        let (_, structure) = self.shape.as_ref()?.drawn.as_ref()?;
        let (place, residue) = structure.residue(index)?;
        let own = residue.code.map(String::from).unwrap_or_default();
        let own = format!("{}{own}", residue.number);
        let amino = char::from(residue.amino);
        let mut words = match place.map(|place| place.to_string()) {
            Some(place) if place == own => format!("{amino}{place}"),
            Some(place) => format!("{amino}{place} · {own} in the file"),
            None => format!("{amino}{own} of the file · not in this protein"),
        };
        if structure.predicted {
            let _ = write!(words, " · confidence {:.0}", residue.score);
        }
        Some(words)
    }

    /// The words about the file of the structure and its chain.
    fn shape_words(&self) -> Option<String> {
        let shape = self.shape.as_ref()?;
        let Some((chain, structure)) = &shape.drawn else {
            return Some(shape.name.clone());
        };
        let chain = &shape.model.chains[*chain].name;
        let (first, last) = structure.span()?;
        Some(format!(
            "{} · chain {chain} · aa {first}-{last}",
            shape.name
        ))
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
            None => String::new(),
            Some(Err(error)) => error.clone(),
            Some(Ok(found)) if found.more => {
                format!("The first {} variants show.", grouped(MOST as u64))
            }
            Some(Ok(found)) if found.sites.is_empty() => {
                "No variant changes this protein.".to_owned()
            }
            Some(Ok(_)) => self.shape_words().unwrap_or_default(),
        }
    }
}

/// The variants of a protein for its structure.
fn dots(protein: &drawing::Protein) -> Vec<Dot> {
    let dot = |site: &drawing::Site| Dot {
        at: site.at,
        kind: site.kind,
    };
    protein.sites.iter().map(dot).collect()
}

impl Genie {
    pub(super) fn proteining(&mut self, proteining: Proteining) -> Task<Message> {
        match proteining {
            Proteining::Open(track) => self.open_protein(track),
            Proteining::Close => self.protein = None,
            Proteining::Go(x, y) => return self.go_to_protein((x, y)),
            Proteining::Export => return self.pick_protein_file(),
            Proteining::ExportPicked(Some(path)) => return self.export_protein(path),
            Proteining::Structure => return self.pick_structure(),
            Proteining::StructurePicked(Some(path)) => return self.open_structure(path.into()),
            Proteining::StructureRead(name, result) => self.structure_read(name, result),
            Proteining::Find(x, y) => return self.go_to_spot((x, y)),
            Proteining::ExportPicked(None) | Proteining::StructurePicked(None) => {}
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
            shape: None,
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
            code: session.code(panel.contig),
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

    /// Asks for the file of a structure. A structure that is open closes.
    fn pick_structure(&mut self) -> Task<Message> {
        if let Some(panel) = &mut self.protein
            && panel.shape.take().is_some()
        {
            return Task::none();
        }
        let dialog = rfd::AsyncFileDialog::new()
            .set_title("Open a protein structure")
            .add_filter("PDB and mmCIF files", &["pdb", "ent", "cif", "mmcif", "gz"]);
        Task::perform(dialog.pick_file(), |file| {
            let path = file.map(|file| file.path().to_owned());
            Message::Protein(Proteining::StructurePicked(path))
        })
    }

    /// Reads a structure for the open protein in the background.
    pub(super) fn open_structure(&mut self, location: Location) -> Task<Message> {
        if self.protein.is_none() {
            self.fail(NO_PROTEIN.to_owned());
            return Task::none();
        }
        self.busy += 1;
        let name = location.name();
        Task::perform(
            async move { model(&location).map(Arc::new) },
            move |result| Message::Protein(Proteining::StructureRead(name.clone(), result)),
        )
    }

    fn structure_read(&mut self, name: String, result: Result<Arc<Model>, String>) {
        self.busy = self.busy.saturating_sub(1);
        match (result, &mut self.protein) {
            (Ok(model), Some(panel)) => {
                panel.shape = Some(Shape {
                    name,
                    model,
                    drawn: None,
                    view: View::default(),
                    hover: None,
                });
                panel.fit();
            }
            (Err(error), _) => self.warn(format!("genie cannot read {name}. {error}")),
            (Ok(_), None) => {}
        }
    }

    /// Shows the variant or the amino acid at a place of the structure in the tracks.
    fn go_to_spot(&mut self, at: (f32, f32)) -> Task<Message> {
        let shape = self.protein.as_mut().and_then(|panel| panel.shape.as_mut());
        if let Some(shape) = shape {
            shape.hover = Some(at);
        }
        let (Some(panel), Some(session)) = (&self.protein, &self.session) else {
            return Task::none();
        };
        let (protein, kept) = panel.drawn(session);
        let spot = panel.spot(&protein, self.main_width(session));
        let region = spot.and_then(|spot| match spot {
            Spot::Site(site) => {
                let found = panel.found()?;
                Some(found.sites[kept[site]].span.expand(AROUND, u64::MAX))
            }
            Spot::Residue(index) => {
                let (_, structure) = panel.shape.as_ref()?.drawn.as_ref()?;
                let place = u64::from(structure.residue(index)?.0?);
                let blocks = effect::protein_blocks(&panel.transcript().feature, (place, place))?;
                let codon = blocks.into_iter().reduce(Region::hull)?;
                Some(codon.expand(AROUND, u64::MAX))
            }
        });
        let contig = panel.contig;
        region.map_or_else(Task::none, |region| {
            self.go_to(Target {
                contig,
                span: Span::Region(region),
            })
        })
    }

    /// Shows the variant or the domain at a place of the scene in the tracks.
    fn go_to_protein(&mut self, at: (f32, f32)) -> Task<Message> {
        let (Some(panel), Some(session)) = (&self.protein, &self.session) else {
            return Task::none();
        };
        let (protein, kept) = panel.drawn(session);
        let (width, _) = panel.widths(self.main_width(session));
        let region = match drawing::hit(&protein, width, at) {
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
        let mut scene = drawing::scene(&protein, width, None);
        if let Some(shape) = &panel.shape
            && let Some((_, structure)) = &shape.drawn
        {
            // The structure is under the protein in a picture, where it has more room.
            let (area, sites) = ((width, FIGURE), dots(&protein));
            let back = shade(tokens(&self.theme()).canvas);
            let drawn = shapes::scene(structure, &shape.view, area, &sites, (None, None), back);
            scene
                .0
                .extend(drawn.into_iter().map(|part| part.lowered(scene.1)));
            scene.1 += FIGURE;
        }
        let transcript = panel.transcript();
        let title = format!("{} · {}", panel.gene, transcript.id);
        let locus = session.region_text(panel.contig, transcript.feature.span());
        self.save_scene(path, (&title, &locus), scene)
    }

    pub(super) fn protein_view<'a>(&'a self, session: &'a Session) -> Option<Element<'a, Message>> {
        let panel = self.protein.as_ref()?;
        let drawn = panel.drawn(session);
        let spot = panel.spot(&drawn.0, self.main_width(session));
        let (width, own) = panel.widths(self.main_width(session));
        let hit = match spot {
            Some(Spot::Site(site)) => Some(Hit::Site(site)),
            _ => panel.hover.and_then(|at| drawing::hit(&drawn.0, width, at)),
        };
        let words = match spot {
            Some(Spot::Residue(index)) => panel.residue_words(index).unwrap_or_default(),
            _ => panel.words(session, &drawn, hit),
        };
        let (primitives, height) = drawing::scene(&drawn.0, width, hit);
        let canvas = scene::view(primitives, height)
            .on_hover(|pointer| {
                let at = pointer.map(|pointer| (pointer.local.x, pointer.local.y));
                Message::Protein(Proteining::Hover(at))
            })
            .on_click(|pointer| Message::Protein(Proteining::Go(pointer.local.x, pointer.local.y)));
        let bar = Scrollbar::new().width(6).scroller_width(6).margin(0);
        // The protein is at the bottom, and the variants stand on it. A protein with few variants
        // has an empty space over them.
        let over = space().height((USUAL - height).max(0.0));
        let body = scrollable(column![over, canvas])
            .direction(Direction::Vertical(bar))
            .style(style::scrollbar)
            .width(Length::Fill)
            .height(Length::Fill);
        let is_waiting = panel.found.is_none() && variant_tracks(session).next().is_some();
        let mut parts = if is_waiting {
            row![skeleton::view(Length::Fill)]
        } else {
            row![body]
        };
        let mut height = USUAL;
        if let Some(shape) = &panel.shape {
            let line = container(space())
                .width(1)
                .height(Length::Fill)
                .style(|theme| container::background(tokens(theme).line));
            let part = shape_view(
                shape,
                &drawn.0,
                (own, shade(tokens(&self.theme()).bar)),
                hit,
                spot,
            );
            parts = parts
                .push(line)
                .push(container(part).width(own).height(TALL));
            height = height.max(TALL);
        }
        Some(
            container(column![
                hairline(),
                header(panel, drawn.0.length, words),
                parts
            ])
            .id("protein-panel")
            .width(Length::Fill)
            .height(BAR + 1.0 + height)
            .style(|theme| container::background(tokens(theme).bar))
            .into(),
        )
    }
}

/// A color without its alpha.
fn shade(color: iced::Color) -> [u8; 3] {
    let [red, green, blue, _] = color.into_rgba8();
    [red, green, blue]
}

fn model(location: &Location) -> Result<Model, String> {
    let size = location.size()?;
    if size > LARGEST {
        return Err("The file is larger than 200 MB.".to_owned());
    }
    let mut bytes = Vec::new();
    let mut reader = location.open()?.take(LARGEST);
    reader
        .read_to_end(&mut bytes)
        .map_err(|error| error.to_string())?;
    genie_formats::structure::read(&bytes).map_err(|error| error.to_string())
}

/// The structure at the right of the protein. The variant or the domain under the pointer in the
/// protein stands out in it.
fn shape_view<'a>(
    shape: &'a Shape,
    protein: &drawing::Protein,
    (width, back): (f32, [u8; 3]),
    hit: Option<Hit>,
    spot: Option<Spot>,
) -> Element<'a, Message> {
    let Some((_, structure)) = &shape.drawn else {
        let words = format!("{} has no chain of this protein.", shape.name);
        let words = text(words).size(12).style(style::muted).center();
        return container(words).padding(12).center(Length::Fill).into();
    };
    let domain = |hit| match hit {
        Hit::Domain(domain) => {
            let domain = &protein.domains[domain];
            Some((domain.first, domain.last))
        }
        Hit::Site(_) => None,
    };
    let chosen = match hit {
        Some(Hit::Site(site)) => Some(Spot::Site(site)),
        _ => spot,
    };
    let parts = (hit.and_then(domain), chosen);
    let sites = dots(protein);
    let scene = shapes::scene(structure, &shape.view, (width, TALL), &sites, parts, back);
    let at = |pointer: scene::Pointer| (pointer.local.x, pointer.local.y);
    scene::view(scene, TALL)
        .on_hover(move |pointer| Message::Protein(Proteining::Point(pointer.map(at))))
        .on_pull(|right, down| Message::Protein(Proteining::Turn(right, down)))
        .on_wheel(|lines| Message::Protein(Proteining::Zoom(lines)))
        .on_click(move |pointer| {
            let (x, y) = at(pointer);
            Message::Protein(Proteining::Find(x, y))
        })
        .into()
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
        Proteining::Read(number, result) if number == panel.number => {
            panel.found = Some(result);
            panel.fit();
        }
        other => {
            if let Some(shape) = &mut panel.shape {
                match other {
                    Proteining::Turn(right, down) => shape.view = shape.view.pulled(right, down),
                    Proteining::Zoom(lines) => {
                        shape.view = shape.view.zoomed(STEP.powf(lines.clamp(-5.0, 5.0)));
                    }
                    Proteining::Point(at) => shape.hover = at,
                    _ => {}
                }
            }
        }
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
            button(
                text(if panel.shape.is_some() {
                    "Close structure"
                } else {
                    "Structure…"
                })
                .size(12),
            )
            .padding([3, 8])
            .style(style::ghost)
            .on_press(Message::Protein(Proteining::Structure)),
        )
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
pub(super) mod tests {
    use std::fmt::Write as _;
    use std::sync::Arc;

    use genie_core::protein::Kind;
    use genie_render::protein::{self as drawing, Hit};
    use genie_render::structure::Spot;
    use iced_test::simulator;

    use super::{Proteining, read};
    use crate::app::tests::{bounds_of, is_loading_in};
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

    pub(in crate::app) fn genie(scratch: &Scratch, files: &[(&str, &str)]) -> Genie {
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
    /// A session with a gene and its variants.
    pub(in crate::app) fn with_variants(scratch: &Scratch) -> Genie {
        let files = [
            ("genes.gtf", GENES),
            ("calls.vcf", CALLS),
            ("domains.tsv", DOMAINS),
        ];
        genie(scratch, &files)
    }

    pub(in crate::app) fn read_now(genie: &mut Genie) {
        let (panel, session) = (
            genie.protein.as_ref().unwrap(),
            genie.session.as_ref().unwrap(),
        );
        let job = Job {
            transcript: panel.transcript().feature.clone(),
            contig: panel.contig,
            code: session.code(panel.contig),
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
        let mut genie = with_variants(&scratch);
        let _ = genie.update(Message::TrackMenu(0, iced::Point::new(100.0, 40.0)));
        assert!(shows(&genie, "Protein view"));
        send(&mut genie, Proteining::Open(0));
        assert!(shows(&genie, "Protein · GENEA"));
        assert!(shows(&genie, "TA1.2 · 4 aa · 1 of 2"));
        assert!(is_loading_in(&genie, "protein-panel"));
        let place = bounds_of(&genie, "protein-panel");
        read_now(&mut genie);
        assert!(!is_loading_in(&genie, "protein-panel"));
        assert_eq!(bounds_of(&genie, "protein-panel"), place);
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
        assert!(is_loading_in(&genie, "protein-panel"));
        send(&mut genie, Proteining::Read(first, Err("old".to_owned())));
        assert!(is_loading_in(&genie, "protein-panel"));
        send(&mut genie, Proteining::Step(true));
        read_now(&mut genie);
        assert!(shows(&genie, "1 synonymous"));
        let rule = genie_formats::fields::rule("keep", "Filter: PASS").unwrap();
        genie.session.as_mut().unwrap().tracks[1]
            .filter
            .rules
            .push(rule);
        let _ = genie.update(Message::Resized(1_000.0));
        assert!(is_loading_in(&genie, "protein-panel"));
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

    /// The lines of a PDB file with a helix. Each amino acid has a letter code and its number.
    fn pdb(aminos: &[&str]) -> String {
        numbered(1, aminos)
    }

    /// A helix whose first amino acid has a number.
    fn numbered(first: usize, aminos: &[&str]) -> String {
        let mut text = String::new();
        for (index, amino) in aminos.iter().enumerate() {
            let turn = (index as f32 * 100.0).to_radians();
            let (x, y, z) = (2.3 * turn.cos(), 2.3 * turn.sin(), index as f32 * 1.5);
            let number = index + first;
            let _ = writeln!(
                text,
                "ATOM  {number:>5}  CA  {amino} A{number:>4}    {x:8.3}{y:8.3}{z:8.3}  1.00 88.00"
            );
        }
        text
    }

    /// GENEB has one exon with 14 lysines, and a variant is at the third one.
    const LONG: &str = "chr1\t3000\t3042\tGENEB\t0\t+\t3000\t3042\t0\t1\t42,\t0,\n";
    const CHANGE: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
        chr1\t3008\trs9\tA\tC\t.\tPASS\t.\n";

    fn folded(scratch: &Scratch, aminos: &[&str]) -> Genie {
        folded_as(scratch, pdb(aminos))
    }

    fn folded_as(scratch: &Scratch, structure: String) -> Genie {
        let mut genie = genie(scratch, &[("genes.bed", LONG), ("calls.vcf", CHANGE)]);
        let _ = genie.go_to(genie_core::Target {
            contig: 0,
            span: genie_core::Span::Region(genie_core::Region::between(2_990, 3_060)),
        });
        genie.load_now();
        send(&mut genie, Proteining::Open(0));
        read_now(&mut genie);
        let file = scratch.file("model.pdb", structure);
        let read = super::model(&file.into()).map(Arc::new);
        send(
            &mut genie,
            Proteining::StructureRead("model.pdb".to_owned(), read),
        );
        genie
    }

    /// A place of the structure with a part that the test wants.
    fn spot(genie: &Genie, wanted: fn(&Spot) -> bool) -> (f32, f32) {
        let session = genie.session.as_ref().unwrap();
        let panel = genie.protein.as_ref().unwrap();
        let (protein, _) = panel.drawn(session);
        let shape = panel.shape.as_ref().unwrap();
        let (_, structure) = shape.drawn.as_ref().unwrap();
        let area = (panel.widths(genie.main_width(session)).1, super::TALL);
        let points = (0..90).flat_map(|y| (0..160).map(move |x| (x, y)));
        let points = points.map(|(x, y)| (x as f32 * 3.0, y as f32 * 3.0));
        let dots = super::dots(&protein);
        let mut points = points.filter(|(x, _)| *x < area.0);
        points
            .find(|at| {
                let spot = super::shapes::spot(structure, &shape.view, area, &dots, *at);
                spot.as_ref().is_some_and(wanted)
            })
            .unwrap()
    }

    /// The numbers of a file can differ from the places in the protein, and a tag has no place.
    #[test]
    fn a_structure_can_have_other_numbers() {
        let scratch = Scratch::new("protein-numbers");
        let aminos = [["TRP"; 3].as_slice(), &["LYS"; 14]].concat();
        let mut genie = folded_as(&scratch, numbered(101, &aminos));
        assert!(shows(&genie, "model.pdb · chain A · aa 1-14"));
        let at = spot(&genie, |spot| *spot == Spot::Residue(16));
        send(&mut genie, Proteining::Point(Some(at)));
        assert!(shows(&genie, "K14 · 117 in the file"));
        let at = spot(&genie, |spot| *spot == Spot::Residue(0));
        send(&mut genie, Proteining::Point(Some(at)));
        assert!(shows(&genie, "W101 of the file · not in this protein"));
        let visible = genie.session.as_ref().unwrap().viewport.visible();
        send(&mut genie, Proteining::Find(at.0, at.1));
        assert_eq!(genie.session.as_ref().unwrap().viewport.visible(), visible);
    }

    /// A structure stands at the right of the protein, with the variants at their amino acids. The
    /// part under the pointer has its words in the bar, and a click goes to its bases.
    #[test]
    fn a_structure_has_the_variants_of_the_protein() {
        let scratch = Scratch::new("protein-structure");
        let mut genie = folded(&scratch, &["LYS"; 14]);
        assert!(shows(&genie, "model.pdb · chain A · aa 1-14"));
        let at = spot(&genie, |spot| matches!(spot, Spot::Site(_)));
        send(&mut genie, Proteining::Point(Some(at)));
        assert!(shows(&genie, "p.Lys3Thr · c.8A>C · rs9 · calls.vcf"));
        send(&mut genie, Proteining::Find(at.0, at.1));
        let visible = |genie: &Genie| genie.session.as_ref().unwrap().viewport.visible();
        assert!(visible(&genie).start() < 3_007 && visible(&genie).len() <= 70);
        let at = spot(&genie, |spot| *spot == Spot::Residue(13));
        send(&mut genie, Proteining::Point(Some(at)));
        assert!(shows(&genie, "K14"));
        send(&mut genie, Proteining::Find(at.0, at.1));
        assert!(visible(&genie).start() > 3_000);
        send(&mut genie, Proteining::Point(None));
        let view = |genie: &Genie| genie.protein.as_ref().unwrap().shape.as_ref().unwrap().view;
        let before = view(&genie);
        send(&mut genie, Proteining::Turn(30.0, 10.0));
        assert_ne!(view(&genie), before);
        send(&mut genie, Proteining::Turn(-30.0, 0.0));
        let before = view(&genie);
        send(&mut genie, Proteining::Zoom(2.0));
        assert_ne!(view(&genie), before);
        let path = scratch.file("shape.svg", "").with_file_name("saved.svg");
        send(&mut genie, Proteining::ExportPicked(Some(path.clone())));
        let text = std::fs::read_to_string(path).unwrap();
        assert!(
            text.contains("K3T")
                && text.matches("<path").count() + text.matches("<poly").count() > 40
        );
        // The same button closes the structure.
        assert!(shows(&genie, "Close structure"));
        send(&mut genie, Proteining::Structure);
        assert!(shows(&genie, "Structure…"));
        assert!(!shows(&genie, "model.pdb · chain A · aa 1-14"));
    }

    #[test]
    fn a_structure_of_another_protein_says_so() {
        let scratch = Scratch::new("protein-other");
        let genie = folded(&scratch, &["TRP"; 14]);
        assert!(shows(&genie, "model.pdb has no chain of this protein."));
        let mut bare = super::super::Genie::default();
        let _ = bare.update(Message::Opened(Ok(scratch.reference(&[("chr1", "ACGT")]))));
        let file = scratch.file("model.pdb", pdb(&["TRP"]));
        let _ = bare.open(file.into());
        assert!(shows(&bare, super::NO_PROTEIN));
        let mut genie = genie;
        let error = super::model(&scratch.file("bad.cif", "data_x\n").into());
        let error = error.map(Arc::new);
        send(
            &mut genie,
            Proteining::StructureRead("bad.cif".to_owned(), error),
        );
        let words = "genie cannot read bad.cif. The file has no alpha carbon of a protein.";
        assert!(shows(&genie, words));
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
