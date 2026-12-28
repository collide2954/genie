use std::cell::Cell;
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::Duration;

use genie_core::codon::Code;
use genie_core::{
    Counting, History, Locus, Mark, Marks, Named, Names, Region, Span, Target, Viewport, Visit,
};
use genie_formats::bed::Colored;
use genie_formats::fields::Rule;
use genie_formats::http::{self, Url};
use genie_render::figure::PANEL_GAP;
use genie_render::scene::Hue;
use genie_render::signal::Scale;
use iced::theme::Mode;
use iced::time::Instant;
use iced::{
    Animation, Event, Point, Size, Subscription, Task, Theme, event, keyboard, mouse, system,
    window,
};

use crate::card::{Card, Changes};
use crate::chrome::{self, Action};
use crate::export::Figure;
use crate::hub::Hub;
use crate::kept::Wanted;
use crate::location::Location;
use crate::motion::{self, Transition};
use crate::port::{Order, Reply};
use crate::prepare::{Step, Work};
use crate::reading::{self, Reading};
use crate::recent::{self, Hubs, Recent};
use crate::reference::Reference;
use crate::saved::Saved;
use crate::scene::Pointer;
use crate::settings::drawing::Drawing;
use crate::settings::{self, Settings};
use crate::shortcuts::{Command, Press};
use crate::theme;
use crate::tiles::{Key, Tiles};
use crate::track::{self, Change, Failed, Loaded, Prepared, Source, Track};
use crate::{font, paths, profile, timer, update};

mod address;
mod allelic;
mod app_menu;
mod around;
mod assemblies;
mod blat;
mod caching;
mod calling;
mod cells;
mod circle;
#[cfg(test)]
mod clips;
mod consensus;
mod copy;
mod dmrs;
mod dotplot;
mod effects;
mod exons;
mod export;
mod figure;
mod filters;
mod find;
mod folded;
mod genes;
mod gnomad;
#[cfg(test)]
mod graphs;
mod guides;
mod heights;
mod hover;
mod hubs;
mod isoforms;
mod labels;
mod lift;
mod made;
mod missense;
mod motifs;
mod navigation;
mod notes;
mod offline;
mod orders;
mod own;
mod palette;
mod preferences;
mod primers;
mod profiles;
mod protein;
mod quality;
#[cfg(test)]
mod reach;
mod regions;
mod repeats;
pub mod report;
mod review;
mod rows;
mod samples;
mod sessions;
pub mod snapshot;
mod species;
mod splices;
mod support;
mod table;
mod track_list;
mod track_settings;
mod tracks;
mod ucsc;
mod undo;
mod updates;
mod variant_names;
mod view;
mod web;
mod whole;

pub(crate) use allelic::Balancing;
pub(crate) use around::Surrounding;
pub(crate) use assemblies::Assembling;
pub(crate) use blat::Blatting;
pub(crate) use calling::Calling;
pub(crate) use cells::Celling;
pub(crate) use circle::Circling;
pub(crate) use consensus::Agreeing;
pub(crate) use dmrs::Dmring;
pub(crate) use dotplot::Plotting;
pub(crate) use exons::Exoning;
pub(crate) use export::{Figuring, Output};
pub(crate) use folded::Folding;
pub(crate) use genes::Gening;
pub(crate) use genie_core::samples::Arranging;
pub(crate) use genie_render::menu::arranging_words;
pub(crate) use gnomad::Gnomading;
pub(crate) use isoforms::Isoforming;
use labels::Labeling;
pub(crate) use lift::Lifting;
pub(crate) use made::{Making, additions};
pub(crate) use missense::Missensing;
pub(crate) use motifs::Motifing;
use orders::Answer;
pub(crate) use own::Owning;
pub(crate) use preferences::Preferring;
pub(crate) use primers::Priming;
pub(crate) use profiles::Profiling;
pub(crate) use protein::Proteining;
pub(crate) use quality::Judging;
pub(crate) use repeats::Repeating;
pub(crate) use report::Reporting;
pub(crate) use review::Reviewing;
pub(crate) use samples::Sampling;
pub(crate) use sessions::Missed;
pub(crate) use species::Picking;
pub(crate) use splices::Splicing;
pub(crate) use support::Supporting;
pub(crate) use table::Tabling;
pub(crate) use track_list::Listing;
use tracks::pick;
pub(crate) use updates::Updating;

const INITIAL_WIDTH: f32 = 1_000.0;
const FADE: Duration = Duration::from_secs(4);
const LAST: &str = "last.genie";

#[derive(Debug)]
pub struct Genie {
    settings: Settings,
    /// The order of the saves of the settings.
    saves: Arc<settings::Saves>,
    /// The order of the saves of the profile in use.
    setup_saves: Arc<settings::Saves>,
    /// What the settings window shows.
    preferences: settings::window::State,
    /// The profiles, which are setups of genie for kinds of work.
    setups: crate::profile::Profiles,
    popup: Option<Popup>,
    /// What the export dialog writes.
    output: Output,
    system: Mode,
    status: Status,
    session: Option<Session>,
    width: f32,
    tiles: Tiles,
    generation: u64,
    draft: Option<String>,
    locus_error: Option<String>,
    lookup: Option<variant_names::Lookup>,
    recent: Recent,
    hovering: bool,
    highlight: Option<usize>,
    next_track: u64,
    notice: Option<Notice>,
    notices: u64,
    indexing: Option<(String, u8)>,
    restoring: Option<Saved>,
    waiting: usize,
    last: Option<Saved>,
    diagnostics: bool,
    stats: Stats,
    menu: Option<(u64, Point)>,
    sequence_menu: Option<Point>,
    copy_menu: Option<(Option<u64>, Point)>,
    /// The menu of a folder of the tracks panel, and where it opens.
    folder_menu: Option<(String, Point)>,
    resize: Option<(u64, f32)>,
    moving: Option<(u64, f32)>,
    lane_hover: Option<u64>,
    scroll: f32,
    window: Size,
    /// The card of what is under the pointer.
    hover: Option<Card>,
    /// The card that waits for its time, and the number of the last wait.
    coming: Option<hover::Coming>,
    waits: u64,
    pinned: Option<Card>,
    field: Option<Choice>,
    pending: Vec<Location>,
    sweep: Option<(usize, f64, f64)>,
    pointed: Option<u64>,
    anchor: Option<(Visit, u64)>,
    sidebar: Option<Sidebar>,
    slide: Animation<bool>,
    now: Instant,
    modifiers: keyboard::Modifiers,
    address: Option<AddressField>,
    strip: Option<Pointer>,
    cache: Option<PathBuf>,
    cache_size: Option<u64>,
    download: Option<Download>,
    busy: usize,
    answers: Vec<(Answer, Reply)>,
    looking: Option<Reply>,
    folder: Option<PathBuf>,
    renaming: Option<(u64, String)>,
    range_draft: Option<(String, String)>,
    track_draft: Option<crate::track_dialog::Draft>,
    palette: Option<crate::palette::State>,
    finder: Option<find::Finder>,
    labels: labels::Bar,
    /// The typed ranges of own features.
    own: own::Drafts,
    table: Option<table::VariantTable>,
    /// The table of the DMRs of the methylation difference of a track.
    dmrs: Option<dmrs::DmrTable>,
    /// The table of the isoforms in view of a read track.
    isoforms: Option<isoforms::IsoformTable>,
    /// The table of the splice junctions in view of the splicing difference of a read track.
    splices: Option<splices::SpliceTable>,
    /// The copies of a tandem repeat in the reads.
    repeats: Option<repeats::RepeatPanel>,
    /// The signal of the signal tracks around the features of a track.
    profiles: Option<around::ProfilePanel>,
    /// The quality of the reads in view of a read track.
    quality: Option<quality::QualityPanel>,
    /// The protein of a gene with its variants.
    protein: Option<protein::ProteinPanel>,
    /// The expression of the two alleles of each gene.
    alleles: Option<allelic::AlleleTable>,
    /// The circular view in place of the tracks.
    circle: Option<circle::CircleView>,
    /// The depth of the read tracks on the exons of a feature track.
    exons: Option<exons::ExonTable>,
    /// The reads with each variant of a variant track.
    support: Option<support::SupportTable>,
    /// The exon view of a gene, in place of the tracks.
    folded: Option<folded::ExonView>,
    /// The report that a thread writes.
    reporter: Option<report::Reporter>,
    field_draft: Option<String>,
    hubs: Vec<Arc<Hub>>,
    hub_view: Option<hubs::View>,
    hub_adding: Vec<Location>,
    /// The hubs to read once the next reference opens, and whether to show each one.
    hubs_next: Vec<(Location, bool)>,
    known_hubs: Hubs,
    checks: update::Checks,
    release: update::State,
    effects: effects::Effects,
    assemblies: assemblies::Assemblies,
    blat: blat::Blat,
    /// The tracks panel at the left of the tracks, when it is open.
    track_list: Option<track_list::TrackList>,
    /// The gnomAD answers, and the gnomAD part of the open variant card.
    gnomad: gnomad::Lookups,
    missense: missense::Lookups,
    /// The answers of gnomAD and GTEx about genes, and the gene of the open card.
    genes: genes::Lookups,
    /// The dialog of the restriction enzymes of a track made from the reference.
    enzymes: made::Enzymes,
    /// The dialog of the motifs of a motif file, when it is open.
    motif_dialog: Option<motifs::MotifDialog>,
    /// The list of the species of a multiple alignment, when it is open.
    species_dialog: Option<species::SpeciesDialog>,
    /// The dialog of primer design and its work.
    primers: Option<primers::PrimerDialog>,
    /// The review of the variants of a track.
    review: Option<review::Reviewer>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Popup {
    Settings,
    Genomes,
    Catalog,
    Help,
    App,
    AppRecent,
    /// The genie menu with its list of the tracks that genie makes from the reference.
    AppMade,
    Track(u64),
    Palette,
    Hub,
    Export,
    Assemblies,
    Blat,
    /// The dialog of the restriction enzymes.
    Enzymes,
    /// The dialog of the motifs of a motif file.
    Motifs,
    /// The list of the species of a multiple alignment.
    Species,
    /// The dialog of primer design.
    Primers,
}

#[derive(Debug, Clone, Default, PartialEq)]
struct Sidebar {
    chosen: Option<u64>,
    editing: Option<(u64, String)>,
    /// The words of the search. The list shows the annotations that have all of them.
    query: String,
}

impl Default for Genie {
    #[allow(clippy::too_many_lines)]
    fn default() -> Self {
        Self {
            settings: Settings::default(),
            saves: Arc::default(),
            setup_saves: Arc::default(),
            preferences: settings::window::State::default(),
            setups: crate::profile::Profiles::default(),
            popup: None,
            output: Output::Image,
            system: Mode::default(),
            status: Status::default(),
            session: None,
            width: INITIAL_WIDTH,
            tiles: Tiles::default(),
            generation: 0,
            draft: None,
            locus_error: None,
            lookup: None,
            recent: Recent::default(),
            hovering: false,
            highlight: None,
            next_track: 0,
            notice: None,
            notices: 0,
            indexing: None,
            restoring: None,
            waiting: 0,
            last: None,
            diagnostics: false,
            stats: Stats::default(),
            menu: None,
            sequence_menu: None,
            copy_menu: None,
            folder_menu: None,
            resize: None,
            moving: None,
            lane_hover: None,
            scroll: 0.0,
            window: chrome::WINDOW,
            hover: None,
            coming: None,
            waits: 0,
            pinned: None,
            field: None,
            pending: Vec::new(),
            sweep: None,
            pointed: None,
            anchor: None,
            sidebar: None,
            slide: motion::slide(false),
            now: Instant::now(),
            modifiers: keyboard::Modifiers::default(),
            address: None,
            strip: None,
            cache: paths::cache_dir(),
            cache_size: None,
            download: None,
            busy: 0,
            answers: Vec::new(),
            looking: None,
            folder: None,
            renaming: None,
            range_draft: None,
            track_draft: None,
            palette: None,
            finder: None,
            labels: labels::Bar::default(),
            own: own::Drafts::default(),
            table: None,
            dmrs: None,
            isoforms: None,
            splices: None,
            repeats: None,
            profiles: None,
            quality: None,
            protein: None,
            alleles: None,
            circle: None,
            exons: None,
            support: None,
            folded: None,
            reporter: None,
            field_draft: None,
            hubs: Vec::new(),
            hub_view: None,
            hub_adding: Vec::new(),
            hubs_next: Vec::new(),
            known_hubs: Hubs::default(),
            checks: update::Checks::default(),
            release: update::State::default(),
            effects: effects::Effects::default(),
            assemblies: assemblies::Assemblies::default(),
            blat: blat::Blat::default(),
            track_list: None,
            gnomad: gnomad::Lookups::default(),
            missense: missense::Lookups::default(),
            genes: genes::Lookups::default(),
            enzymes: made::Enzymes::default(),
            motif_dialog: None,
            species_dialog: None,
            primers: None,
            review: None,
        }
    }
}

#[derive(Debug, Default)]
struct Stats {
    update: Duration,
    view: Cell<Duration>,
    frame: Option<Duration>,
    last_frame: Option<Instant>,
}

#[derive(Debug, Clone, PartialEq)]
struct Notice {
    id: u64,
    text: String,
    fades: bool,
    /// A button next to the text, with its label and its message.
    action: Option<(String, Message)>,
}

#[derive(Debug, Default)]
enum Status {
    #[default]
    Idle,
    Opening(String),
    Failed(String),
}

const MAX_PANELS: usize = 4;

#[derive(Debug, Clone)]
struct Panel {
    contig: usize,
    viewport: Viewport,
    transition: Option<Transition>,
}

impl Panel {
    fn destination(&self) -> Viewport {
        self.transition
            .as_ref()
            .map_or(self.viewport, Transition::target)
    }
}

#[derive(Debug)]
struct Session {
    /// The ID of the genome, or an ID from the chromosomes of a reference that genie does not
    /// know.
    id: String,
    reference: Arc<Reference>,
    contig: usize,
    viewport: Viewport,
    transition: Option<Transition>,
    grip: Option<f64>,
    tracks: Vec<Track>,
    reading: Reading,
    history: History,
    marks: Marks,
    /// The labels and the notes of a session whose tracks are not open yet, with the places of
    /// these tracks.
    unplaced: Vec<(Location, Mark)>,
    panels: Vec<Panel>,
    preparing: Vec<Preparing>,
    /// The tracks of the restored session that are not open.
    missing: Option<sessions::Missing>,
    /// The whole-genome view. Its panels show the main chromosomes, each by its length.
    genome: bool,
    /// The sample table that groups, sorts and colors the samples of the tracks.
    samples: Option<samples::Samples>,
    /// The title and the parts of exported images.
    figure: Figure,
    /// The steps of the work on tracks and annotations, to undo and to redo.
    steps: undo::Steps,
    /// The dot plot of a PAF track, which shows in place of the tracks.
    plot: Option<Box<dotplot::DotPlot>>,
    /// The settings for the tracks.
    drawing: Drawing,
    /// The height of the window. The lanes of reads have a share of it.
    screen: f32,
}

/// A file that gets its index. `saved` is the session that opened it, for its settings, its place
/// and its links to the other tracks.
#[derive(Debug)]
struct Preparing {
    id: u64,
    location: Location,
    name: String,
    step: Step,
    share: f32,
    stop: Arc<AtomicBool>,
    saved: Option<Saved>,
    /// The track of a profile, with its name and its look.
    wanted: Option<profile::Wanted>,
    reply: Option<(Reply, Option<String>)>,
}

impl Drop for Preparing {
    fn drop(&mut self) {
        self.stop.store(true, Ordering::Relaxed);
    }
}

fn panel_width(width: f32, count: usize) -> f32 {
    let gaps = PANEL_GAP * count.saturating_sub(1) as f32;
    ((width - gaps) / count.max(1) as f32).max(1.0)
}

fn cannot_open(name: &str, reason: &str) -> String {
    if reason.starts_with("genie cannot open") {
        reason.to_owned()
    } else {
        format!("genie cannot open {name}. {reason}")
    }
}

impl Session {
    fn new(reference: Arc<Reference>, width: f32) -> Self {
        let length = reference.assembly.contigs()[0].length;
        let known = reference.genome.clone();
        Self {
            id: known.unwrap_or_else(|| profile::reference_id(&reference.assembly)),
            reference,
            contig: 0,
            viewport: Viewport::new(length, f64::from(width)),
            transition: None,
            grip: None,
            tracks: Vec::new(),
            reading: Reading::default(),
            history: History::default(),
            marks: Marks::default(),
            unplaced: Vec::new(),
            panels: Vec::new(),
            preparing: Vec::new(),
            missing: None,
            genome: false,
            samples: None,
            figure: Figure::default(),
            steps: undo::Steps::default(),
            plot: None,
            drawing: Drawing::default(),
            screen: chrome::WINDOW.height,
        }
    }

    fn count(&self) -> usize {
        1 + self.panels.len()
    }

    fn frame(&self, panel: usize) -> (usize, Viewport) {
        match panel
            .checked_sub(1)
            .and_then(|index| self.panels.get(index))
        {
            Some(extra) => (extra.contig, extra.destination()),
            None => (self.contig, self.destination()),
        }
    }

    fn locate(&self, x: f32, width: f32) -> (usize, f32) {
        let widths = self.widths(width);
        let mut left = 0.0;
        for (panel, width) in widths.iter().enumerate() {
            if x < left + width + PANEL_GAP || panel + 1 == widths.len() {
                return (panel, x - left);
            }
            left += width + PANEL_GAP;
        }
        (0, x)
    }

    fn motion(&mut self, panel: usize) -> Option<(&mut Viewport, &mut Option<Transition>)> {
        if self.genome {
            return None;
        }
        if panel == 0 {
            return Some((&mut self.viewport, &mut self.transition));
        }
        let extra = self.panels.get_mut(panel - 1)?;
        Some((&mut extra.viewport, &mut extra.transition))
    }

    fn shift(&mut self, panel: usize, change: impl FnOnce(Viewport) -> Viewport) {
        if let Some((viewport, transition)) = self.motion(panel) {
            *transition = None;
            *viewport = change(*viewport);
        }
    }

    fn steer(&mut self, panel: usize, change: impl FnOnce(Viewport) -> Viewport, motion: bool) {
        if let Some((viewport, transition)) = self.motion(panel) {
            let to = change(transition.as_ref().map_or(*viewport, Transition::target));
            if motion {
                *transition = Some(Transition::new(*viewport, to, Instant::now()));
            } else {
                *transition = None;
                *viewport = to;
            }
        }
    }

    fn is_moving(&self) -> bool {
        self.transition.is_some() || self.panels.iter().any(|extra| extra.transition.is_some())
    }

    fn view(&self, panel: usize) -> (usize, Viewport) {
        match panel
            .checked_sub(1)
            .and_then(|index| self.panels.get(index))
        {
            Some(extra) => (extra.contig, extra.viewport),
            None => (self.contig, self.viewport),
        }
    }

    fn only(&mut self, panel: usize, width: f32) {
        if let Some((contig, visible)) = panel
            .checked_sub(1)
            .and_then(|index| self.panels.get(index))
            .map(|extra| (extra.contig, extra.destination().visible()))
        {
            let length = self.reference.assembly.contigs()[contig].length;
            self.transition = None;
            self.contig = contig;
            self.viewport = self.viewport.retarget(length).jump(Span::Region(visible));
            for track in &mut self.tracks {
                if panel <= track.extra.len() {
                    track.slot = track.extra.remove(panel - 1);
                }
            }
        }
        self.join(width);
    }

    fn close(&mut self, panel: usize, width: f32) {
        if panel == 0 {
            if !self.panels.is_empty() {
                let next = self.panels.remove(0);
                self.transition = None;
                self.contig = next.contig;
                self.viewport = next.destination();
                for track in &mut self.tracks {
                    track.slot = if track.extra.is_empty() {
                        crate::track::Slot::default()
                    } else {
                        track.extra.remove(0)
                    };
                }
            }
        } else if panel <= self.panels.len() {
            self.panels.remove(panel - 1);
            for track in &mut self.tracks {
                if panel <= track.extra.len() {
                    track.extra.remove(panel - 1);
                }
            }
        }
        self.refit(width);
    }

    fn split(&mut self, targets: &[Target], width: f32) {
        self.genome = false;
        let width = f64::from(panel_width(width, targets.len()));
        let lengths: Vec<u64> = targets
            .iter()
            .map(|target| self.reference.assembly.contigs()[target.contig].length)
            .collect();
        self.transition = None;
        self.contig = targets[0].contig;
        self.viewport = self
            .viewport
            .retarget(lengths[0])
            .resize(width)
            .jump(targets[0].span);
        self.panels = targets[1..]
            .iter()
            .zip(&lengths[1..])
            .map(|(target, length)| Panel {
                contig: target.contig,
                viewport: Viewport::new(*length, width).jump(target.span),
                transition: None,
            })
            .collect();
        for track in &mut self.tracks {
            track.extra.clear();
        }
    }

    fn join(&mut self, width: f32) {
        if self.genome || self.panels.is_empty() {
            return;
        }
        self.panels.clear();
        for track in &mut self.tracks {
            track.extra.clear();
        }
        self.refit(width);
    }

    fn refit(&mut self, width: f32) {
        if self.genome {
            return self.fit_genome(width);
        }
        let width = f64::from(panel_width(width, self.count()));
        self.transition = None;
        let visible = self.viewport.visible();
        self.viewport = self.viewport.resize(width).show(visible);
        for panel in &mut self.panels {
            let visible = panel.destination().visible();
            panel.transition = None;
            panel.viewport = panel.viewport.resize(width).show(visible);
        }
    }

    fn resize(&mut self, width: f32) {
        if self.genome {
            return self.fit_genome(width);
        }
        let width = f64::from(panel_width(width, self.count()));
        self.transition = None;
        self.viewport = self.viewport.resize(width);
        for panel in &mut self.panels {
            panel.viewport = panel.destination().resize(width);
            panel.transition = None;
        }
    }

    fn visit(&self) -> Visit {
        Visit {
            contig: self.contig,
            region: self.destination().visible(),
            genome: self.genome,
            plot: self.plot.as_ref().and_then(|plot| plot.shown()),
        }
    }

    fn show(&mut self, target: Target, motion: bool) {
        if target.contig == self.contig {
            let to = self.destination().jump(target.span);
            if motion {
                self.glide(to);
            } else {
                self.transition = None;
                self.viewport = to;
            }
        } else {
            let length = self.reference.assembly.contigs()[target.contig].length;
            self.transition = None;
            self.contig = target.contig;
            self.viewport = self.viewport.retarget(length).jump(target.span);
        }
    }

    fn grab(&mut self, share: f32) {
        if self.genome {
            return;
        }
        self.transition = None;
        let position = f64::from(share) * self.viewport.length() as f64;
        if position >= self.viewport.start() && position <= self.viewport.end() {
            self.grip = Some(position - self.viewport.center());
        } else {
            self.viewport = self.viewport.center_on(position);
            self.grip = Some(0.0);
        }
    }

    fn slide(&mut self, share: f32) {
        if let Some(grip) = self.grip {
            let position = f64::from(share) * self.viewport.length() as f64;
            self.viewport = self.viewport.center_on(position - grip);
        }
    }

    fn advance(&mut self, now: Instant) {
        for panel in 0..self.count() {
            if let Some((viewport, transition)) = self.motion(panel)
                && let Some(running) = transition.as_ref()
            {
                *viewport = running.at(now);
                if running.is_done(now) {
                    *transition = None;
                }
            }
        }
    }

    fn accept(
        &mut self,
        (id, panel): (u64, usize),
        contig: usize,
        region: Region,
        result: Result<Arc<Loaded>, String>,
    ) {
        if let Some(track) = self.tracks.iter_mut().find(|track| track.id == id) {
            track.accept_at(panel, contig, region, result);
        }
    }

    /// Keeps the names of a track, when its lift did not change since genie read them.
    fn name(&mut self, (id, lift): (u64, u16), names: Arc<Names>) {
        if let Some(track) = self
            .tracks
            .iter_mut()
            .find(|track| track.id == id && track.options.turn == lift)
        {
            track.names = Some(names);
        }
    }

    /// The number of the first base in the positions on the screen.
    fn counting(&self) -> Counting {
        self.drawing.show.counting
    }

    /// The genetic code of the genes on a contig.
    fn code(&self, contig: usize) -> Code {
        let name = &self.reference.assembly.contigs()[contig].name;
        Code::of(name, self.drawing.show.mitochondria)
    }

    fn locus_in(&self, contig: usize, span: Region) -> Locus {
        Locus {
            name: self.reference.assembly.contigs()[contig].name.clone(),
            span: Span::Region(span),
        }
    }

    /// The text of a region on the screen, for example "chr1:1,000-2,000".
    fn region_text(&self, contig: usize, span: Region) -> String {
        self.counting().write(&self.locus_in(contig, span))
    }

    /// The text of a region in the name of a FASTA record, for example "chr1:1000-2000". It counts
    /// from 1 and has no commas, so that other programs can read it.
    fn record_text(&self, contig: usize, span: Region) -> String {
        let name = &self.reference.assembly.contigs()[contig].name;
        format!("{name}:{}-{}", span.start() + 1, span.end())
    }

    fn destination(&self) -> Viewport {
        self.transition
            .as_ref()
            .map_or(self.viewport, Transition::target)
    }

    fn glide(&mut self, to: Viewport) {
        self.transition = Some(Transition::new(self.viewport, to, Instant::now()));
    }

    fn locus_at(&self, panel: usize) -> String {
        let (contig, viewport) = self.view(panel);
        self.region_text(contig, viewport.visible())
    }

    /// The loci in view as the screen shows them.
    fn locus(&self) -> String {
        self.loci(self.counting())
    }

    /// The loci in view with the positions of a way to count. Files count from 1.
    fn loci(&self, counting: Counting) -> String {
        if self.genome {
            return "All".to_owned();
        }
        (0..self.count())
            .map(|panel| {
                let (contig, viewport) = self.view(panel);
                counting.write(&self.locus_in(contig, viewport.visible()))
            })
            .collect::<Vec<_>>()
            .join(" ")
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum Message {
    SystemModeChanged(Mode),
    Window(chrome::Action),
    Open,
    Picked(Option<PathBuf>),
    Reopen(Location),
    Opened(Result<Arc<Reference>, String>),
    Pan(usize, f32),
    Zoom(usize, f32, f32),
    Resized(f32),
    TileLoaded(u64, Key, Result<Arc<[u8]>, String>),
    LocusEdited(String),
    LocusSubmitted,
    Command(Command),
    /// A key that somebody pushed. The settings have the command of each key.
    Pressed(Press),
    Frame(Instant),
    Overview(Sweep),
    Ruler(usize, Sweep),
    FileHovered,
    FileHoverEnded,
    FileDropped(PathBuf),
    SuggestionChosen(usize),
    TrackOpened(Result<Arc<Source>, String>),
    Prepare(Work),
    Preparing(u64, Preparation),
    /// A track of the restored session that did not open, by its place in the session.
    Missing(usize, Missed),
    TrackLoaded(u64, usize, usize, Region, Result<Arc<Loaded>, Box<Failed>>),
    NoticeDismissed,
    TrackMenu(u64, Point),
    TrackChanged(u64, Change),
    MenuDismissed,
    Scrolled(f32),
    WindowResized(Size),
    TrackHovered(u64, usize, Option<Pointer>),
    TrackClicked(u64, usize, Pointer),
    /// The card of what is under the pointer waited long enough. It has the number of its wait.
    CardDue(u64),
    /// The changes of the variant of a card, with the number of the request.
    Effects(u64, Changes),
    Jump(u64, bool),
    Jumped(u64, bool, Result<Option<(usize, track::Item)>, String>),
    Regions(Regions),
    Label(Labeling),
    Lift(Lifting),
    Table(Tabling),
    Address(Address),
    Modifiers(keyboard::Modifiers),
    CardClosed,
    /// Shows the read of the pinned card and its mate side by side.
    ViewMate,
    /// The names of the features of a track, with the number of the lift of the track.
    NamesLoaded((u64, u16), Result<Arc<Names>, String>),
    Looked(Option<Named>, String),
    /// The places of an HGVS name on the open transcripts, with the text of the locus box.
    VariantPlaced(String, Vec<(usize, Region)>),
    /// Asks Ensembl for the variant in the locus box.
    VariantAsked,
    VariantAnswered(String, Result<Vec<genie_formats::ensembl::Site>, String>),
    Figure(Figuring),
    ExportPicked(Option<PathBuf>),
    /// The path for the file of the web viewer.
    PagePicked(Option<PathBuf>),
    SessionPicked(Option<PathBuf>),
    Exported(Result<PathBuf, String>, bool),
    /// The path of a written file for the web viewer, and what the file does not have.
    PageExported(Result<PathBuf, String>, String),
    NoticeExpired(u64),
    Indexing(String, u8),
    SequenceMenu(Point),
    SequenceChanged(reading::Change),
    ToggleSettings,
    /// Changes, resets, exports or imports settings.
    Preferences(Preferring),
    /// Shows, uses, saves or exports a profile.
    Profile(Profiling),
    Lane(u64, Lane),
    RestoreLast,
    Strip(Option<Pointer>),
    Genome(String),
    GenomeMenu,
    CatalogMenu,
    AppMenu,
    RecentMenu(bool),
    TrackSettings(u64),
    TrackDraft(Drafting),
    Palette(Paletting),
    Catalog(usize),
    CatalogOpened(usize, Result<Arc<Source>, String>),
    Offline(Offline),
    CopyMenu(Option<u64>, Point),
    Copy(Copying),
    Port(Port),
    Rename(Renaming),
    Range(u64, Ranging),
    Panel(usize, Paneling),
    Filter(u64, Filtering),
    Field(Choice),
    Visit(String),
    Cache(Caching),
    Find(find::Finding),
    Hub(hubs::Hubbing),
    Update(updates::Updating),
    Samples(Sampling),
    Assemblies(Assembling),
    Blat(Blatting),
    TrackList(track_list::Listing),
    /// Shows, hides, renames or removes a folder of the tracks panel.
    Folder(String, track_list::Foldering),
    /// Opens the menu of a folder of the tracks panel at a place.
    FolderMenu(String, Point),
    /// The dot plot of a PAF track, in place of the tracks.
    Plot(Plotting),
    /// The gnomAD frequencies of the variant of the open card.
    Gnomad(Gnomading),
    Missense(Missensing),
    /// What gnomAD and GTEx know about the gene of the open card.
    Genes(Gening),
    /// The table of the DMRs of a methylation difference.
    Dmrs(Dmring),
    /// The table of the isoforms of a read track.
    Isoforms(Isoforming),
    /// The table of the splice junctions of the splicing difference of a read track.
    Splicing(Splicing),
    /// The copies of a tandem repeat in the reads.
    Repeats(Repeating),
    /// The signal of the signal tracks around the features of a track.
    Around(Surrounding),
    /// The quality of the reads in view of a read track.
    Quality(Judging),
    /// The protein of a gene with its variants.
    Protein(Proteining),
    /// The expression of the two alleles of each gene.
    Alleles(Balancing),
    Calling(Calling),
    /// The circular view of the genome or of a contig.
    Circle(Circling),
    /// The depth of the read tracks on the exons of a feature track.
    Exons(Exoning),
    /// The reads with each variant of a variant track.
    Support(Supporting),
    /// The exon view of a gene, in place of the tracks.
    Folded(Folding),
    /// The report of the variants of a track, as a web page.
    Report(Reporting),
    /// Saves the consensus of the reads of a track.
    Consensus(Agreeing),
    /// The cell table of a single-cell track.
    Cells(Celling),
    /// Adds or changes a track that genie makes from the reference.
    Made(Making),
    Own(Owning),
    /// Picks the motifs of a motif track, or changes its threshold.
    Motifs(Motifing),
    /// Picks the species of a track of a multiple alignment.
    Species(Picking),
    /// Designs primers around a target.
    Primers(Priming),
    /// Reviews the variants of a track.
    Review(Reviewing),
    /// Adds the track of the depth ratio of the first read track over the second one. Removes it
    /// when it is open.
    Depth(u64, u64),
    /// Makes the dot of the pinned card the lead of the LocusZoom colors of its GWAS track.
    Lead,
    /// Groups the reads of the read tracks by the alleles of the tandem repeat of the pinned
    /// card, or stops.
    RepeatGroup,
    /// The sequence and the track of a GenBank or EMBL file.
    RecordsOpened(
        Location,
        Result<Arc<Reference>, String>,
        Result<Arc<Source>, String>,
    ),
    /// Shows the list of the tracks that genie makes from the reference beside the genie menu,
    /// or hides it.
    MadeMenu(bool),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Caching {
    Measured(u64),
    Clear,
    Cleared(u64),
    /// The bytes that genie removed because the cache was over its limit.
    Trimmed(u64),
}

#[derive(Debug, Clone, PartialEq)]
pub struct Choice {
    pub track: u64,
    pub label: String,
    pub item: String,
    pub at: Point,
    /// True for a field of the sample table, false for a field of the file of the track.
    pub sample: bool,
}

#[derive(Debug, Clone, PartialEq)]
pub enum Filtering {
    Add(Rule),
    Remove(usize),
    Label(Option<String>),
    Draft(String),
    Checked(String, bool),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Paneling {
    Only,
    Close,
}

#[derive(Debug, Clone, PartialEq)]
pub enum Ranging {
    Min(String),
    Max(String),
    /// Fixes the range that the fields have.
    Fix,
    Set(Scale),
    Auto,
}

#[derive(Debug, Clone, PartialEq)]
pub enum Renaming {
    Start(u64),
    Draft(String),
    Done,
    Cancel,
}

#[derive(Debug, Clone, PartialEq)]
pub enum Port {
    Order(Order, Reply),
    Loaded(Result<Arc<Source>, String>, Option<String>, Reply),
    Prepare(Work, Option<String>, Reply),
    Failed(String),
}

#[derive(Debug, Clone, PartialEq)]
pub enum Preparation {
    Progress(Step, f32),
    Done(Result<Prepared, String>),
    Opened(Result<Arc<Source>, String>),
    Stop,
}

#[derive(Debug, Clone, PartialEq)]
pub enum Copying {
    Locus(Option<u64>),
    Sequence(Option<u64>),
    Fetched(Result<(String, u64), String>),
}

#[derive(Debug, Clone, PartialEq)]
pub enum Offline {
    Start,
    Progress(u64, u64),
    Done(Result<(), String>),
    Stop,
    Remove,
    Online(String, Result<Arc<Reference>, String>),
    /// Asks for the size of the files of these web tracks.
    Ask(Vec<u64>),
    Measured(Result<Vec<Wanted>, String>),
    /// Copies the files of tracks to this computer.
    Keep(Vec<Wanted>),
    Kept(Arc<Source>),
    /// Opens a track from the web again, then removes its copy.
    Leave(u64),
    Left(u64, Result<Arc<Source>, String>),
    /// Removes the copies that no open track reads.
    Clear,
    Cleared(u64),
}

#[derive(Debug)]
struct Download {
    /// What genie downloads, as the name of a genome or of a track.
    label: String,
    /// More than one track.
    many: bool,
    done: u64,
    size: u64,
    stop: Arc<AtomicBool>,
}

impl Download {
    fn percent(&self) -> u64 {
        (self.done * 100).checked_div(self.size).unwrap_or(0)
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum Address {
    Edit(String),
    Submit,
}

#[derive(Debug, Clone, Default, PartialEq)]
struct AddressField {
    text: String,
    error: Option<String>,
    hub: bool,
}

#[derive(Debug, Clone, PartialEq)]
pub enum Regions {
    Toggle,
    Add,
    Choose(u64),
    Edit(u64),
    Draft(String),
    Rename,
    /// Gives an annotation a color, or takes its color away.
    Paint(u64, Option<Hue>),
    /// The new text of the note of an annotation.
    Note(u64, String),
    /// Opens the field of the note of the read or of the variant of the open card.
    Write,
    /// The new words of the search of the panel.
    Find(String),
    Remove,
    Import,
    ImportPicked(Option<PathBuf>),
    Imported(Result<Vec<Colored>, String>),
    Export,
    ExportPicked(Option<PathBuf>),
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Sweep {
    Pressed(f32),
    Dragged(f32),
    Released,
}

#[derive(Debug, Clone, PartialEq)]
pub enum Paletting {
    Query(String),
    Choose(usize),
    Run,
}

#[derive(Debug, Clone, PartialEq)]
pub enum Drafting {
    Name(String),
    Height(String),
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Lane {
    Resized(f32),
    Released,
    Fit,
    Moved(f32),
    Dropped,
    Entered,
    Left,
}

enum Opening {
    Progress(f32),
    Done(Result<Arc<Reference>, String>),
}

#[derive(Debug, Clone, PartialEq)]
enum Suggestion {
    Contig(usize),
    Feature(Named),
}

impl Genie {
    fn boot() -> (Self, Task<Message>) {
        let folder = paths::config_dir();
        let settings = folder.as_deref().map(Settings::load).unwrap_or_default();
        http::allow_at_once(settings.files.requests.into());
        let mut genie = Self {
            recent: folder.as_deref().map(Recent::load).unwrap_or_default(),
            setups: folder
                .as_deref()
                .map(crate::profile::Profiles::load)
                .unwrap_or_default(),
            known_hubs: folder.as_deref().map(Hubs::load).unwrap_or_default(),
            checks: folder
                .as_deref()
                .map(update::Checks::load)
                .unwrap_or_default(),
            cache: settings.files.cache(),
            settings,
            blat: blat::Blat::keyed(folder.as_deref().map(blat::load_key).unwrap_or_default()),
            last: folder
                .as_deref()
                .and_then(|folder| Saved::load(&folder.join(LAST)).ok()),
            ..Self::default()
        };
        genie.check_folder();
        if let Some(words) = folder.as_deref().and_then(settings::damage) {
            genie.warn(words);
        }
        let files: Vec<Location> = std::env::args_os()
            .skip(1)
            .map(|argument| match argument.to_str() {
                Some(text) if Url::is_url(text) => {
                    Location::parse(text).unwrap_or_else(|_| Location::File(PathBuf::from(text)))
                }
                _ => Location::File(PathBuf::from(argument)),
            })
            .collect();
        let open = if files.is_empty() {
            genie.start()
        } else {
            genie.launch(files)
        };
        let check = if genie.settings.updates && genie.checks.due(update::now()) {
            genie.check_updates(false)
        } else {
            Task::none()
        };
        (
            genie,
            Task::batch([system::theme().map(Message::SystemModeChanged), open, check]),
        )
    }

    /// Opens the files of the command line, first the reference and then the tracks. Without a
    /// reference, a GenBank or EMBL file gives the reference.
    fn launch(&mut self, files: Vec<Location>) -> Task<Message> {
        let (mut tracks, references): (Vec<Location>, Vec<Location>) =
            files.into_iter().partition(track::is_track);
        let records = tracks
            .iter()
            .position(|location| genie_formats::genbank::is_name(&location.name()));
        if let Some(reference) = references
            .into_iter()
            .next()
            .or_else(|| records.map(|at| tracks.remove(at)))
        {
            self.pending = tracks;
            return self.open(reference);
        }
        let tasks: Vec<Task<Message>> = tracks
            .into_iter()
            .map(|location| self.open(location))
            .collect();
        Task::batch(tasks)
    }

    fn opened(&mut self, result: Result<Arc<Reference>, String>) -> Task<Message> {
        self.busy = self.busy.saturating_sub(1);
        self.indexing = None;
        let reference = match result {
            Ok(reference) => reference,
            Err(error) => {
                self.pending.clear();
                self.hubs_next.clear();
                self.restoring = None;
                self.fail(error);
                return Task::none();
            }
        };
        self.status = Status::Idle;
        self.generation += 1;
        self.tiles.clear();
        self.recent.add(match &reference.genome {
            Some(id) => recent::Entry::Genome(id.clone()),
            None => reference.location.clone().into(),
        });
        self.drop_cards();
        (self.anchor, self.sweep) = (None, None);
        if let Some(sidebar) = &mut self.sidebar {
            *sidebar = Sidebar::default();
        }
        self.labels = labels::Bar::default();
        (self.repeats, self.profiles) = (None, None);
        self.forget_matches();
        self.setups.opening.clear();
        self.setups.offers = true;
        self.session = Some(Session {
            drawing: Drawing::of(&self.settings),
            screen: self.window.height,
            ..Session::new(reference, self.width)
        });
        self.resume();
        let samples = self
            .restoring
            .as_ref()
            .and_then(|saved| saved.samples.clone());
        let mut tasks = vec![self.fetch(), self.remember(), self.reopen_hubs()];
        let pending = std::mem::take(&mut self.pending);
        self.waiting = pending.len();
        if self.waiting == 0 {
            self.restoring = None;
        }
        for location in pending {
            tasks.push(self.open(location));
        }
        if let Some(location) = samples {
            tasks.push(self.open_samples(location));
        }
        Task::batch(tasks)
    }

    fn update(&mut self, message: Message) -> Task<Message> {
        let started = Instant::now();
        let before = self.undo_point(&message);
        let task = self.handle(message);
        self.keep_step(before);
        let own = self.refresh_own();
        self.refresh_table();
        self.refresh_dmrs();
        self.refresh_isoforms();
        self.refresh_splices();
        self.refresh_repeats();
        self.refresh_quality();
        let plot = self.refresh_plot();
        let around = self.refresh_around();
        let exons = self.refresh_exons();
        let support = self.refresh_support();
        let folded = self.refresh_folded();
        let protein = self.refresh_protein();
        let alleles = self.refresh_alleles();
        let circle = self.refresh_circle();
        let offer = self.offer_tracks();
        self.answer();
        self.stats.update = started.elapsed();
        Task::batch([
            task, own, plot, around, exons, support, folded, protein, alleles, circle, offer,
        ])
    }

    /// Sends each message to the work that it asks for, with one arm for each kind of message.
    #[allow(clippy::too_many_lines)]
    fn handle(&mut self, message: Message) -> Task<Message> {
        match message {
            Message::SystemModeChanged(mode) => self.system = mode,
            Message::Window(action) => return self.window(action),
            Message::Open => return Task::perform(pick(self.session.is_some()), Message::Picked),
            Message::Picked(Some(path)) => return self.open(Location::File(path)),
            Message::Reopen(location) => return self.open(location),
            Message::Picked(None) => {}
            Message::NamesLoaded(id, names) => self.names_loaded(id, names),
            Message::Looked(found, error) => return self.looked(found, error),
            Message::VariantPlaced(text, places) => return self.variant_placed(text, &places),
            Message::VariantAsked => return self.ask_ensembl(),
            Message::VariantAnswered(name, answer) => {
                return self.ensembl_answered(name, answer);
            }
            Message::FileHovered => self.hovering = true,
            Message::FileHoverEnded => self.hovering = false,
            Message::FileDropped(path) => {
                self.hovering = false;
                return self.open(Location::File(path));
            }
            Message::Opened(result) => return self.opened(result),
            Message::Indexing(name, percent) => self.indexing = Some((name, percent)),
            Message::TrackOpened(result) => return self.track_opened(result),
            Message::Prepare(work) => return self.prepare(work, None),
            Message::Preparing(id, event) => return self.preparing(id, event),
            Message::Missing(at, missed) => return self.missed(at, missed),
            Message::TrackLoaded(id, panel, contig, region, result) => {
                return self.track_loaded((id, panel), contig, region, result);
            }
            Message::NoticeDismissed => self.notice = None,
            Message::TrackMenu(id, at) => self.open_menu(id, at),
            Message::TrackChanged(id, change) => return self.change_track(id, change),
            Message::TrackHovered(id, panel, pointer) => return self.hovered(id, panel, pointer),
            Message::TrackClicked(id, panel, pointer) => return self.clicked(id, panel, pointer),
            Message::CardDue(number) => return self.card_due(number),
            Message::Effects(..)
            | Message::Gnomad(_)
            | Message::Missense(_)
            | Message::Genes(_) => {
                return self.card_message(message);
            }
            Message::Jump(id, forward) => return self.jump(id, forward),
            Message::Jumped(id, forward, result) => return self.jumped(id, forward, result),
            Message::Regions(action) => return self.regions(action),
            Message::Own(action) => return self.owning(action),
            Message::Label(action) => return self.labeling(action),
            Message::Lift(lifting) => return self.lift(lifting),
            Message::Table(_)
            | Message::Plot(_)
            | Message::Dmrs(_)
            | Message::Isoforms(_)
            | Message::Splicing(_)
            | Message::Repeats(_)
            | Message::Around(_)
            | Message::Quality(_)
            | Message::Protein(_)
            | Message::Alleles(_)
            | Message::Calling(_)
            | Message::Circle(_)
            | Message::Exons(_)
            | Message::Support(_)
            | Message::Folded(_)
            | Message::Report(_)
            | Message::Consensus(_)
            | Message::Cells(_) => {
                return self.pane_message(message);
            }
            Message::Address(action) => return self.address(action),
            Message::Modifiers(modifiers) => self.modifiers = modifiers,
            Message::CardClosed => self.pinned = None,
            Message::ViewMate => return self.view_mate(),
            Message::Filter(id, filtering) => return self.filter(id, filtering),
            Message::Field(choice) => self.choose_field(choice),
            Message::Visit(locus) => return self.show_locus(locus),
            Message::MenuDismissed => self.close_menus(),
            Message::Scrolled(offset) => self.scrolled(offset),
            Message::SequenceMenu(at) => self.open_sequence_menu(at),
            Message::SequenceChanged(change) => self.change_reading(change),
            Message::ToggleSettings => return self.toggle_settings(),
            Message::Cache(event) => return self.caching(event),
            Message::Find(finding) => return self.find(finding),
            Message::Hub(hubbing) => return self.hubbing(hubbing),
            Message::Assemblies(assembling) => return self.assembling(assembling),
            Message::Blat(blatting) => return self.blatting(blatting),
            Message::Made(making) => return self.making(making),
            Message::Motifs(motifing) => return self.motifing(motifing),
            Message::Species(picking) => return self.picking(picking),
            Message::Primers(priming) => return self.priming(priming),
            Message::Review(reviewing) => return self.reviewing(reviewing),
            Message::Depth(first, second) => return self.compare_depths(first, second),
            Message::Lead => self.make_lead(),
            Message::RepeatGroup => return self.group_by_repeat(),
            Message::RecordsOpened(location, reference, source) => {
                return self.records_opened(&location, reference, source);
            }
            Message::MadeMenu(open) => self.show_made(open),
            Message::TrackList(_) | Message::Folder(..) | Message::FolderMenu(..) => {
                return self.panel_message(message);
            }
            Message::Update(updating) => return self.updating(updating),
            Message::Samples(sampling) => return self.sampling(sampling),
            Message::Lane(id, lane) => self.lane(id, lane),
            Message::RestoreLast => return self.restore_last(),
            Message::Strip(pointer) => self.strip = pointer,
            Message::Genome(id) => return self.open_genome(&id),
            Message::GenomeMenu => self.toggle(Popup::Genomes),
            Message::CatalogMenu => self.toggle(Popup::Catalog),
            Message::AppMenu => self.toggle_app_menu(),
            Message::RecentMenu(open) => self.show_recent(open),
            Message::TrackSettings(id) => self.open_track_settings(id),
            Message::TrackDraft(drafting) => self.draft_track(drafting),
            Message::Palette(paletting) => return self.palette_message(paletting),
            Message::Catalog(index) => return self.open_catalog(index),
            Message::CatalogOpened(index, result) => return self.catalog_opened(index, result),
            Message::Offline(offline) => return self.offline(offline),
            Message::CopyMenu(region, at) => self.open_copy_menu(region, at),
            Message::Copy(copying) => return self.copying(copying),
            Message::Port(event) => return self.port(event),
            Message::Rename(renaming) => return self.rename(renaming),
            Message::Range(id, ranging) => self.range(id, ranging),
            Message::Panel(panel, paneling) => return self.panel(panel, paneling),
            Message::Preferences(preferring) => return self.preferring(preferring),
            Message::Profile(profiling) => return self.profiling(profiling),
            Message::WindowResized(size) => {
                self.window = size;
                self.on_session(|session| session.screen = size.height);
            }
            Message::Pan(panel, dx) => return self.pan(panel, dx),
            Message::Zoom(panel, factor, anchor) => return self.zoom(panel, factor, anchor),
            Message::Resized(width) => return self.resize(width),
            Message::TileLoaded(at, key, result) => self.tile_loaded(at, key, result),
            Message::LocusEdited(text) => self.edit_locus(text),
            Message::LocusSubmitted => return self.submit_locus(),
            Message::SuggestionChosen(position) => return self.choose(position),
            Message::Command(command) => return self.command(command),
            Message::Pressed(press) => return self.pressed(&press),
            Message::Frame(now) => self.frame(now),
            Message::Overview(sweep) => return self.sweep_overview(sweep),
            Message::Ruler(panel, sweep) => return self.sweep_ruler(panel, sweep),
            Message::Figure(figuring) => return self.figuring(figuring),
            Message::ExportPicked(path) => return self.export_to(path),
            Message::PagePicked(path) => return self.export_page(path),
            Message::SessionPicked(path) => return self.session_picked(path),
            Message::Exported(result, cut) => return self.exported(result, cut),
            Message::PageExported(result, note) => return self.page_exported(result, &note),
            Message::NoticeExpired(id) => self.expire(id),
        }
        Task::none()
    }

    /// The messages that add to the open card of a variant or a gene. A variant gets its changes
    /// on transcripts, its gnomAD frequencies and its score. A gene gets its constraint and its
    /// expression.
    fn card_message(&mut self, message: Message) -> Task<Message> {
        match message {
            Message::Effects(generation, lines) => {
                self.effects_found(generation, lines);
                Task::none()
            }
            Message::Gnomad(gnomading) => self.gnomading(gnomading),
            Message::Missense(missensing) => self.missensing(missensing),
            Message::Genes(gening) => self.gening(gening),
            _ => Task::none(),
        }
    }

    /// Closes the table or the panel under the tracks. Only one of them shows at a time.
    fn close_panels(&mut self) {
        (self.table, self.dmrs, self.isoforms) = (None, None, None);
        (self.splices, self.repeats, self.profiles) = (None, None, None);
        (self.quality, self.exons, self.support) = (None, None, None);
        (self.protein, self.alleles) = (None, None);
    }

    /// The messages of the dot plot, and of the tables and the panels under the tracks.
    fn pane_message(&mut self, message: Message) -> Task<Message> {
        match message {
            Message::Table(tabling) => self.tabling(tabling),
            Message::Plot(plotting) => self.plotting(plotting),
            Message::Dmrs(dmring) => self.dmring(dmring),
            Message::Isoforms(isoforming) => self.isoforming(isoforming),
            Message::Splicing(splicing) => self.splicing_table(splicing),
            Message::Repeats(repeating) => self.repeating(repeating),
            Message::Around(surrounding) => self.surrounding(surrounding),
            Message::Exons(exoning) => self.exoning(exoning),
            Message::Support(supporting) => self.supporting(supporting),
            Message::Folded(folding) => self.folding(folding),
            Message::Protein(proteining) => self.proteining(proteining),
            Message::Alleles(balancing) => self.balancing(balancing),
            Message::Calling(calling) => self.calling(calling),
            Message::Circle(circling) => self.circling(circling),
            Message::Report(reporting) => self.reporting(reporting),
            Message::Quality(judging) => {
                self.judging(judging);
                Task::none()
            }
            Message::Consensus(agreeing) => self.agreeing(agreeing),
            Message::Cells(celling) => self.celling(celling),
            _ => Task::none(),
        }
    }

    fn scrolled(&mut self, offset: f32) {
        self.scroll = offset;
        self.close_menus();
    }

    fn open_sequence_menu(&mut self, at: Point) {
        self.sequence_menu = Some(Point::new(at.x, at.y - self.scroll));
    }

    fn names_loaded(&mut self, key: (u64, u16), names: Result<Arc<Names>, String>) {
        let names = names.unwrap_or_default();
        self.on_session(|session| session.name(key, names));
    }

    fn on_session(&mut self, change: impl FnOnce(&mut Session)) {
        if let Some(session) = &mut self.session {
            change(session);
        }
    }

    fn frame(&mut self, now: Instant) {
        if let Some(last) = self.stats.last_frame {
            let interval = now.saturating_duration_since(last);
            if interval < Duration::from_secs(1) {
                self.stats.frame = Some(interval);
            }
        }
        self.stats.last_frame = Some(now);
        self.now = now;
        self.on_session(|session| session.advance(now));
    }

    fn is_animating(&self) -> bool {
        self.slide.is_animating(self.now) || self.session.as_ref().is_some_and(Session::is_moving)
    }

    fn toggle(&mut self, popup: Popup) {
        let open = self.popup != Some(popup);
        self.close_menus();
        self.popup = open.then_some(popup);
    }

    fn band_tip(&self) -> Option<String> {
        let (x, session) = (self.strip?.local.x, self.session.as_ref()?);
        let viewport = session.viewport;
        if viewport.width() <= 0.0 {
            return None;
        }
        let position = (f64::from(x) / viewport.width() * viewport.length() as f64) as u64;
        let band = session
            .reference
            .bands(session.contig)
            .iter()
            .find(|band| band.span.start() <= position && position < band.span.end())
            .filter(|band| !band.name.is_empty())?;
        let contig = &session.reference.assembly.contigs()[session.contig].name;
        Some(if band.name.starts_with(['p', 'q']) {
            format!(
                "{}{}",
                contig.strip_prefix("chr").unwrap_or(contig),
                band.name
            )
        } else {
            format!("{contig} {}", band.name)
        })
    }

    fn fail(&mut self, error: String) {
        log::warn!("{error}");
        self.warn(error.clone());
        if self.session.is_none() {
            self.status = Status::Failed(error);
        }
    }

    fn show(&mut self, text: String, fades: bool) -> u64 {
        self.show_with(text, fades, None)
    }

    fn show_with(&mut self, text: String, fades: bool, action: Option<(String, Message)>) -> u64 {
        self.notices += 1;
        self.notice = Some(Notice {
            id: self.notices,
            text,
            fades,
            action,
        });
        self.notices
    }

    fn inform(&mut self, text: String) -> Task<Message> {
        let id = self.show(text, true);
        Task::perform(timer::sleep(FADE), move |()| Message::NoticeExpired(id))
    }

    fn warn(&mut self, text: String) {
        self.show(text, false);
    }

    fn expire(&mut self, id: u64) {
        if self
            .notice
            .as_ref()
            .is_some_and(|notice| notice.id == id && notice.fades)
        {
            self.notice = None;
        }
    }

    fn window(&self, action: Action) -> Task<Message> {
        if action == Action::Close {
            let close = self.save_last().chain(self.trim());
            return close.chain(chrome::perform(action));
        }
        chrome::perform(action)
    }

    fn title(&self) -> String {
        match &self.session {
            Some(session) => format!("{} · genie", session.reference.name),
            None => "genie".to_owned(),
        }
    }

    fn scale_factor(&self) -> f32 {
        f32::from(self.settings.scale) / 100.0
    }

    fn theme(&self) -> Theme {
        let is_dark = self.settings.appearance.is_dark(self.system);
        theme::with(is_dark, self.settings.colors.theme())
    }

    fn subscription(&self) -> Subscription<Message> {
        let frames = if self.is_animating() {
            window::frames().map(Message::Frame)
        } else {
            Subscription::none()
        };
        Subscription::batch([
            system::theme_changes().map(Message::SystemModeChanged),
            keyboard::listen().filter_map(shortcut),
            event::listen().filter_map(|event| mouse_button(&event)),
            window::events().filter_map(window_event),
            frames,
            self.port_events(),
        ])
    }
}

fn window_event((_, event): (window::Id, window::Event)) -> Option<Message> {
    match event {
        window::Event::FileHovered(_) => Some(Message::FileHovered),
        window::Event::FilesHoveredLeft => Some(Message::FileHoverEnded),
        window::Event::CloseRequested => Some(Message::Window(Action::Close)),
        window::Event::FileDropped(path) => Some(Message::FileDropped(path)),
        window::Event::Opened { size, .. } | window::Event::Resized(size) => {
            Some(Message::WindowResized(size))
        }
        _ => None,
    }
}

fn mouse_button(event: &Event) -> Option<Message> {
    match event {
        Event::Mouse(mouse::Event::ButtonPressed(mouse::Button::Back)) => {
            Some(Message::Command(Command::Back))
        }
        Event::Mouse(mouse::Event::ButtonPressed(mouse::Button::Forward)) => {
            Some(Message::Command(Command::Forward))
        }
        _ => None,
    }
}

fn shortcut(event: keyboard::Event) -> Option<Message> {
    if let keyboard::Event::ModifiersChanged(modifiers) = event {
        return Some(Message::Modifiers(modifiers));
    }
    Press::of(event).map(Message::Pressed)
}

pub fn run() -> iced::Result {
    font::FILES
        .into_iter()
        .fold(
            iced::application(Genie::boot, Genie::update, Genie::view),
            |application, (bytes, _)| application.font(bytes),
        )
        .default_font(font::UI)
        .title(Genie::title)
        .window(chrome::settings())
        .scale_factor(Genie::scale_factor)
        .theme(Genie::theme)
        .subscription(Genie::subscription)
        .run()
}

#[cfg(test)]
mod tests {
    mod interface;
    mod screens;

    use std::path::PathBuf;
    use std::sync::Arc;
    use std::sync::atomic::{AtomicBool, Ordering};

    use genie_core::samples::Table;
    use genie_core::signal::Summary;
    use genie_core::variant::{Annotations, Call, Structure, Sv, Variant};
    use genie_core::{Band, Feature, Names, Region, Stain, Strand};
    use genie_formats::bed::Colored;
    use genie_formats::fai::FaiRecord;
    use genie_formats::features::Kind;
    use genie_formats::tabix::Index;
    use genie_render::features::Mode as Rows;
    use genie_render::scene::{Hue, Paint};
    use genie_render::signal::{Scale, Style};
    use iced::keyboard::{self, key::Named};
    use iced::theme::Mode;
    use iced::time::{Duration, Instant};
    use iced_test::{selector, simulator};

    use iced::{Event, Point, Size, mouse};

    use super::tracks::{NO_REFERENCE, REMOTE_SESSION};
    use super::view::{DROP_HINT, SIGNAL_HINT, VARIANT_HINT, ZOOM_HINT};
    use super::{
        Address, Agreeing, Arranging, Caching, Celling, Copying, Drafting, Figuring, Filtering,
        Genie, Isoforming, Lane, Lifting, Message, Missed, Offline, Output, Paletting, Paneling,
        Port, Preparation, Ranging, Regions, Renaming, Repeating, Reviewing, Sampling, Splicing,
        Status, Surrounding, Sweep, Tabling, mouse_button, shortcut, window_event,
    };
    use crate::card::Changes;
    use crate::export;
    use crate::location::Location;
    use crate::menu;
    use crate::prepare::{self, Check, Step, Work};
    use crate::reading::{self, Frames};
    use crate::recent::Entry;
    use crate::reference::Reference;
    use crate::saved::SavedTrack;
    use crate::scene::Pointer;
    use crate::scratch::Scratch;
    use crate::settings::Density;
    use crate::shortcuts::Command;
    use crate::theme::Appearance;
    use crate::tiles::Key;
    use crate::track::{
        Change, Content, FeatureFile, Format, Grouping, LinkFile, Loaded, Options, ReadFile,
        SegmentFile, SignalFile, Source, Toggle, VariantFile,
    };
    use genie_formats::fields::{Rule, Test};

    fn source(name: &str) -> Arc<Source> {
        Arc::new(Source {
            location: PathBuf::from(format!("/data/{name}")).into(),
            name: name.to_owned(),
            data: None,
            format: Format::Features(FeatureFile::Indexed {
                kind: Kind::Bed,
                index: Index::default(),
            }),
        })
    }

    fn with_track() -> Genie {
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(source("genes.bed.gz"))));
        genie.session.as_mut().unwrap().tracks[0].contigs = vec![Some("1".to_owned()), None];
        genie
    }

    /// Chains that move chr1 of another assembly 100 bases to the right on chr1.
    fn shift() -> Arc<genie_formats::chain::Chains> {
        let text = "chain 1 chr1 2000 + 0 900 chr1 1000 + 100 1000 1\n900\n";
        Arc::new(genie_formats::chain::Chains::read(std::io::Cursor::new(text)).unwrap())
    }

    fn shift_file() -> Location {
        Location::File(PathBuf::from("/data/shift.chain"))
    }

    fn with_lifted() -> Genie {
        let mut genie = with_track();
        let read = Lifting::Read(Some(0), shift_file(), Ok(shift()));
        let _ = genie.update(Message::Lift(read));
        genie
    }

    fn palette_shows(genie: &mut Genie, query: &str, words: &str) -> bool {
        let _ = genie.update(Message::Command(Command::Palette));
        let _ = genie.update(Message::Palette(Paletting::Query(query.to_owned())));
        let found = shows(genie, words);
        let _ = genie.update(Message::Command(Command::Dismiss));
        found
    }

    #[test]
    fn the_palette_lifts_tracks_and_regions() {
        let mut genie = with_track();
        assert!(palette_shows(&mut genie, "lift over", "Lift over…"));
        assert!(!palette_shows(
            &mut genie,
            "lift regions",
            "Lift the regions…"
        ));
        let _ = genie.update(Message::Command(Command::AddRegion));
        assert!(palette_shows(
            &mut genie,
            "lift regions",
            "Lift the regions…"
        ));
        let read = Lifting::Read(Some(0), shift_file(), Ok(shift()));
        let _ = genie.update(Message::Lift(read));
        assert!(palette_shows(&mut genie, "remove lift", "Remove lift"));
        assert!(!palette_shows(&mut genie, "next feature", "Next feature"));
    }

    #[test]
    fn tracks_lift_over_and_back_with_chain_files() {
        let mut genie = with_track();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        assert!(shows(&genie, "Lift over…"));
        assert!(shows(&genie, "Next feature"));
        let read = Lifting::Read(Some(0), shift_file(), Ok(shift()));
        let _ = genie.update(Message::Lift(read));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert!(track.lift.is_some());
        assert_eq!(track.contigs, [Some("chr1".to_owned()), None]);
        assert_eq!(track.options.turn, 1);
        assert_eq!(track.slot.wanted, Some((0, Region::between(0, 1_000))));
        assert_eq!(genie.saved().unwrap().tracks[0].lift, Some(shift_file()));
        assert_eq!(genie.saved().unwrap().tracks[0].options, Options::default());
        let names = Arc::new(genie_core::Names::new([genie_core::Named {
            name: "BRCA1".to_owned(),
            contig: 0,
            span: Region::between(100, 200),
        }]));
        let _ = genie.update(Message::NamesLoaded((0, 0), Ok(Arc::clone(&names))));
        assert!(genie.session.as_ref().unwrap().tracks[0].names.is_none());
        let _ = genie.update(Message::NamesLoaded((0, 1), Ok(names)));
        assert!(genie.session.as_ref().unwrap().tracks[0].names.is_some());
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        assert!(shows(&genie, "Remove lift"));
        assert!(!shows(&genie, "Next feature"));
        let _ = genie.update(Message::Jump(0, true));
        assert!(shows(
            &genie,
            "genie cannot go to the next feature of a lifted track."
        ));
        let _ = genie.update(Message::Lift(Lifting::Stop(0)));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert!(track.lift.is_none() && track.names.is_none());
        assert_eq!(track.contigs, [None, None]);
        assert_eq!(track.options.turn, 2);
        assert_eq!(genie.saved().unwrap().tracks[0].lift, None);
    }

    #[test]
    fn sessions_lift_tracks_again_before_they_load() {
        let saved = with_lifted().saved().unwrap();
        let mut restored = Genie::default();
        let _ = restored.restore(saved);
        let _ = restored.update(Message::Opened(Ok(reference())));
        let _ = restored.update(Message::TrackOpened(Ok(source("genes.bed.gz"))));
        let track = &restored.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.lifting, Some(shift_file()));
        assert!(track.contigs.iter().all(Option::is_none));
        assert_eq!(track.slot.wanted, None);
        assert_eq!(restored.saved().unwrap().tracks[0].lift, Some(shift_file()));
        let read = Lifting::Read(Some(track.id), shift_file(), Ok(shift()));
        let _ = restored.update(Message::Lift(read));
        let track = &restored.session.as_ref().unwrap().tracks[0];
        assert!(track.lift.is_some() && track.lifting.is_none());
        assert_eq!(track.contigs, [Some("chr1".to_owned()), None]);
        let gone = Lifting::Read(Some(track.id), shift_file(), Err("gone".to_owned()));
        let _ = restored.update(Message::Lift(gone));
        assert!(shows(&restored, "gone"));
    }

    #[test]
    fn the_region_list_lifts_over_with_chain_files() {
        let mut genie = opened();
        for locus in ["chr1:101-200", "chr2:1-50"] {
            go(&mut genie, locus);
            settle(&mut genie);
            let _ = genie.update(Message::Command(Command::AddRegion));
            settle(&mut genie);
        }
        assert!(shows(&genie, "Lift…"));
        let elsewhere = "chain 1 chr9 2000 + 0 900 chr1 1000 + 100 1000 1\n900\n";
        let elsewhere = genie_formats::chain::Chains::read(std::io::Cursor::new(elsewhere));
        let read = Lifting::Read(None, shift_file(), Ok(Arc::new(elsewhere.unwrap())));
        let _ = genie.update(Message::Lift(read));
        assert!(shows(
            &genie,
            "The chain file shift.chain moves none of the regions. The list did not change."
        ));
        assert_eq!(marks(&genie).len(), 2);
        let read = Lifting::Read(None, shift_file(), Ok(shift()));
        let _ = genie.update(Message::Lift(read));
        let moved: Vec<(String, usize, Region)> = marks(&genie)
            .into_iter()
            .map(|mark| (mark.name, mark.contig, mark.span))
            .collect();
        assert_eq!(
            moved,
            [("Region 1".to_owned(), 0, Region::between(200, 300))]
        );
        assert!(shows(
            &genie,
            "Lifted 1 of 2 regions. 1 had no place on this assembly."
        ));
    }

    #[test]
    fn command_line_files_open_the_reference_then_the_tracks() {
        let mut genie = Genie::default();
        let track = Location::File(PathBuf::from("/data/genes.bed.gz"));
        let _ = genie.launch(vec![track.clone(), PathBuf::from("/data/ref.fa").into()]);
        assert!(is_opening(&genie, "ref.fa"));
        assert_eq!(genie.pending, [track]);
        let _ = genie.update(Message::Opened(Ok(reference())));
        assert_eq!(genie.pending, [] as [Location; 0]);
    }

    const VIRUS: &str = "\
LOCUS       NC_1          40 bp    DNA     linear   VRL 01-JAN-2020
VERSION     NC_1.1
FEATURES             Location/Qualifiers
     CDS             3..20
                     /gene=\"abc\"
ORIGIN
        1 acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt
//
";

    /// What the work of opening a GenBank file gives, which is its sequence and its track.
    fn records_opened(location: &Location) -> Message {
        let reference = crate::reference::open(location.clone(), None, &mut |_| {});
        let source = crate::track::open(location.clone());
        Message::RecordsOpened(
            location.clone(),
            reference.map(Arc::new),
            source.map(Arc::new),
        )
    }

    fn reference_name(genie: &Genie) -> String {
        genie.session.as_ref().unwrap().reference.name.clone()
    }

    #[test]
    fn genbank_files_open_their_sequence_and_their_track() {
        let scratch = Scratch::new("genbank-open");
        let gbk = Location::File(scratch.file("virus.gbk", VIRUS));
        let mut genie = Genie::default();
        let _ = genie.update(Message::Reopen(gbk.clone()));
        assert!(is_opening(&genie, "virus.gbk"));
        let _ = genie.update(records_opened(&gbk));
        assert_eq!(reference_name(&genie), "virus.gbk");
        assert_eq!(track_name(&genie), "virus.gbk");
        let _ = genie.update(records_opened(&gbk));
        assert!(shows(&genie, "The track virus.gbk is already open."));
        let fasta = scratch.file("virus.fa", format!(">NC_1.1\n{}\n", "ACGT".repeat(10)));
        let mut same = Genie::default();
        let reference = crate::reference::open(fasta, None, &mut |_| {}).unwrap();
        let _ = same.update(Message::Opened(Ok(Arc::new(reference))));
        let _ = same.update(records_opened(&gbk));
        assert_eq!(reference_name(&same), "virus.fa");
        assert_eq!(track_name(&same), "virus.gbk");
        let mut other = opened();
        let _ = other.update(records_opened(&gbk));
        assert_eq!(reference_name(&other), "virus.gbk");
        assert_eq!(track_name(&other), "virus.gbk");
        assert_eq!(other.busy, 0);
    }

    #[test]
    fn sessions_of_genbank_files_open_the_track_once() {
        let scratch = Scratch::new("genbank-session");
        let gbk = Location::File(scratch.file("virus.gbk", VIRUS));
        let mut genie = Genie::default();
        let _ = genie.update(records_opened(&gbk));
        let _ = genie.update(Message::TrackChanged(0, Change::Hue(Hue::Orange)));
        let folder = scratch.file("view.genie", "");
        let folder = folder.parent().unwrap();
        let text = genie.saved().unwrap().text(folder);
        let mut again = Genie::default();
        let _ = again.restore(crate::saved::Saved::parse(&text, folder).unwrap());
        let _ = again.update(records_opened(&gbk));
        assert_eq!(again.session.as_ref().unwrap().tracks.len(), 0);
        let _ = again.update(records_opened(&gbk));
        let tracks = &again.session.as_ref().unwrap().tracks;
        assert_eq!(tracks.len(), 1);
        assert_eq!(tracks[0].hue, Hue::Orange);
        assert!(again.restoring.is_none());
    }

    #[test]
    fn command_line_genbank_files_open_as_the_reference() {
        let mut genie = Genie::default();
        let reads = Location::File(PathBuf::from("/data/reads.bam"));
        let gbk = Location::File(PathBuf::from("/data/virus.gbk"));
        let _ = genie.launch(vec![reads.clone(), gbk]);
        assert!(is_opening(&genie, "virus.gbk"));
        assert_eq!(genie.pending, [reads]);
    }

    #[test]
    fn indexing_progress_shows_while_opening() {
        let mut genie = Genie::default();
        let _ = genie.launch(vec![PathBuf::from("/data/genome.fa.gz").into()]);
        let _ = genie.update(Message::Indexing("genome.fa.gz".to_owned(), 45));
        assert!(shows(&genie, "Indexing genome.fa.gz… 45 %"));
        let _ = genie.update(Message::Opened(Ok(reference())));
        assert_eq!(genie.indexing, None);
    }

    #[test]
    fn indexing_another_reference_shows_a_toast() {
        let mut genie = opened();
        let _ = genie.update(Message::Indexing("genome.fa.gz".to_owned(), 7));
        assert!(shows(&genie, "Indexing genome.fa.gz… 7 %"));
        let _ = genie.update(Message::Opened(
            Err("The file has no sequences.".to_owned()),
        ));
        assert!(!shows(&genie, "Indexing genome.fa.gz… 7 %"));
        assert!(shows(&genie, "The file has no sequences."));
    }

    #[test]
    fn command_line_tracks_need_a_reference() {
        let mut genie = Genie::default();
        let _ = genie.launch(vec![PathBuf::from("/data/genes.bed.gz").into()]);
        assert!(shows(&genie, NO_REFERENCE));
    }

    #[test]
    fn choosing_a_genome_opens_it_with_its_gene_track() {
        let mut genie = Genie::default();
        let _ = genie.update(Message::Genome("hg38".to_owned()));
        assert!(is_opening(&genie, "hg38"));
        let folder = genie.cache.clone().unwrap().join("genomes").join("hg38");
        assert_eq!(
            genie.pending,
            [Location::File(folder.join("RefSeq Select.bed"))]
        );
        let mut other = Genie::default();
        let _ = other.update(Message::Genome("nope".to_owned()));
        assert_eq!(other.pending, Vec::<Location>::new());
    }

    #[test]
    fn the_gene_track_of_a_genome_shows_the_track_name() {
        let mut genie = Genie::default();
        let folder = genie.cache.clone().unwrap().join("genomes").join("hg38");
        let mut human = Arc::try_unwrap(reference()).unwrap();
        human.genome = Some("hg38".to_owned());
        let _ = genie.update(Message::Opened(Ok(Arc::new(human))));
        let genes = Source {
            location: Location::File(folder.join("RefSeq Select.bed")),
            name: "RefSeq Select.bed".to_owned(),
            data: None,
            format: Format::Features(FeatureFile::Indexed {
                kind: Kind::Bed,
                index: Index::default(),
            }),
        };
        let _ = genie.update(Message::TrackOpened(Ok(Arc::new(genes))));
        let _ = genie.update(Message::TrackOpened(Ok(source("genes.bed.gz"))));
        assert!(shows(&genie, "RefSeq Select"));
        assert!(!shows(&genie, "RefSeq Select.bed"));
        assert!(shows(&genie, "genes.bed.gz"));
    }

    #[test]
    fn the_genome_menu_switches_genomes() {
        let mut genie = opened();
        assert!(shows(&genie, "ref.fa"));
        let _ = genie.update(Message::GenomeMenu);
        let mut ui = simulator(genie.view());
        ui.click("mm10 · Mouse").unwrap();
        ui.click("Open reference…").unwrap();
        assert_eq!(
            ui.into_messages().collect::<Vec<_>>(),
            [Message::Genome("mm10".to_owned()), Message::Open]
        );
        let _ = genie.update(Message::MenuDismissed);
        assert!(!shows(&genie, "mm10 · Mouse"));
        let _ = genie.update(Message::GenomeMenu);
        let _ = genie.update(Message::GenomeMenu);
        assert!(!shows(&genie, "mm10 · Mouse"));
        let mut human = Arc::try_unwrap(reference()).unwrap();
        human.genome = Some("hg38".to_owned());
        let _ = genie.update(Message::Opened(Ok(Arc::new(human))));
        assert!(shows(&genie, "hg38"));
        assert!(!shows(&genie, "ref.fa"));
    }

    #[test]
    fn offline_copies_download_with_progress_and_can_go_away() {
        let scratch = crate::scratch::Scratch::new("offline");
        let cache = scratch.file("marker", "").parent().unwrap().to_owned();
        let folder = cache.join("genomes").join("hg38");
        let mut genie = Genie {
            cache: Some(cache),
            ..Genie::default()
        };
        let mut human = Arc::try_unwrap(reference()).unwrap();
        human.genome = Some("hg38".to_owned());
        let _ = genie.update(Message::Opened(Ok(Arc::new(human))));
        let _ = genie.update(Message::GenomeMenu);
        assert!(shows(&genie, "Use offline (835 MB)"));
        let _ = genie.update(Message::Offline(Offline::Start));
        let _ = genie.update(Message::Offline(Offline::Progress(400, 1_000)));
        assert!(shows(&genie, "Downloading hg38… 40 %"));
        let _ = genie.update(Message::GenomeMenu);
        assert!(shows(&genie, "Stop download"));
        let _ = genie.update(Message::Offline(Offline::Stop));
        let stop = &genie.download.as_ref().unwrap().stop;
        assert!(stop.load(std::sync::atomic::Ordering::Relaxed));
        let stopped = Err(crate::genome::STOPPED.to_owned());
        let _ = genie.update(Message::Offline(Offline::Done(stopped)));
        assert!(shows(&genie, crate::genome::STOPPED));
        let _ = genie.update(Message::Offline(Offline::Start));
        std::fs::create_dir_all(&folder).unwrap();
        std::fs::write(folder.join("sequence.2bit"), b"2bit").unwrap();
        let _ = genie.update(Message::Offline(Offline::Done(Ok(()))));
        assert!(shows(&genie, "hg38 is now available offline."));
        let _ = genie.update(Message::GenomeMenu);
        assert!(shows(&genie, "Remove offline copy"));
        let _ = genie.update(Message::Offline(Offline::Remove));
        assert!(!folder.join("sequence.2bit").exists());
        assert!(shows(&genie, "Removed the offline copy of hg38."));
    }

    fn reading_offline(name: &str) -> (Genie, PathBuf, crate::scratch::Scratch) {
        let scratch = crate::scratch::Scratch::new(name);
        let cache = scratch.file("marker", "").parent().unwrap().to_owned();
        let folder = cache.join("genomes").join("hg38");
        std::fs::create_dir_all(&folder).unwrap();
        let copy = folder.join("sequence.2bit");
        std::fs::write(&copy, b"2bit").unwrap();
        let mut genie = Genie {
            cache: Some(cache),
            ..Genie::default()
        };
        let reference = human(Location::File(copy.clone()), reference());
        let _ = genie.update(Message::Opened(Ok(reference)));
        (genie, copy, scratch)
    }

    fn human(location: Location, reference: Arc<Reference>) -> Arc<Reference> {
        let mut human = Arc::try_unwrap(reference).unwrap();
        human.genome = Some("hg38".to_owned());
        human.location = location;
        Arc::new(human)
    }

    fn ucsc() -> Location {
        Location::parse("https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit")
            .unwrap()
    }

    #[test]
    fn offline_copies_in_use_go_away_once_the_genome_reads_from_ucsc() {
        let (mut genie, copy, _scratch) = reading_offline("offline-in-use");
        let _ = genie.update(Message::GenomeMenu);
        assert!(shows(&genie, "Remove offline copy"));
        let _ = genie.update(Message::Offline(Offline::Remove));
        assert!(copy.exists());
        let away = Err("The server answered 503 Service Unavailable.".to_owned());
        let _ = genie.update(Message::Offline(Offline::Online("hg38".to_owned(), away)));
        assert!(copy.exists());
        assert!(shows(
            &genie,
            "genie cannot read hg38 from UCSC, so it keeps the offline copy. \
             The server answered 503 Service Unavailable."
        ));
        let remote = Ok(human(ucsc(), reference()));
        let _ = genie.update(Message::Offline(Offline::Online("hg38".to_owned(), remote)));
        assert!(!copy.exists());
        assert!(shows(&genie, "Removed the offline copy of hg38."));
        assert_eq!(genie.session.as_ref().unwrap().reference.location, ucsc());
        assert_eq!(genie.restoring, None);
    }

    #[test]
    fn a_changed_genome_on_ucsc_opens_again_after_the_removal() {
        let (mut genie, copy, _scratch) = reading_offline("offline-changed");
        let _ = genie.update(Message::Offline(Offline::Remove));
        let records = vec![FaiRecord {
            name: "chr1".to_owned(),
            length: 900,
            offset: 6,
            line_bases: 60,
            line_width: 61,
        }];
        let changed = Arc::new(Reference::fasta(PathBuf::from("ref.fa"), records).unwrap());
        let remote = Ok(human(ucsc(), changed));
        let _ = genie.update(Message::Offline(Offline::Online("hg38".to_owned(), remote)));
        assert!(!copy.exists());
        assert!(genie.restoring.is_some());
    }

    #[test]
    fn genome_sessions_open_the_genome_and_find_its_gene_track() {
        let scratch = crate::scratch::Scratch::new("genome-session");
        let text = "[session]\n\
                    reference = https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit\n\
                    genome = hg38\nlocus = chr1:101-200\n\
                    [track]\nfile = /other/cache/genomes/hg38/RefSeq Select.bed\n\
                    [track]\nfile = genes.bed.gz\n";
        let file = scratch.file("work.genie", text);
        let folder = file.parent().unwrap().to_owned();
        let mut genie = Genie::default();
        let cache = genie.cache.clone().unwrap();
        let _ = genie.update(Message::Picked(Some(file)));
        assert!(is_opening(&genie, "hg38"));
        assert_eq!(
            genie.pending,
            [
                Location::File(cache.join("genomes/hg38/RefSeq Select.bed")),
                Location::File(folder.join("genes.bed.gz")),
            ]
        );
        let mut human = Arc::try_unwrap(reference()).unwrap();
        human.genome = Some("hg38".to_owned());
        let _ = genie.update(Message::Opened(Ok(Arc::new(human))));
        assert!(shows(&genie, "chr1:101-200"));
    }

    #[test]
    fn sessions_open_only_from_this_computer() {
        let mut genie = Genie::default();
        let location = Location::parse("http://127.0.0.1:9/view.genie").unwrap();
        let _ = genie.update(Message::Reopen(location));
        assert!(shows(&genie, REMOTE_SESSION));
    }

    #[test]
    fn tracks_need_a_reference_first() {
        let mut genie = Genie::default();
        let _ = genie.update(Message::Picked(Some(PathBuf::from("/data/genes.bed.gz"))));
        assert!(shows(&genie, NO_REFERENCE));
    }

    #[test]
    fn opened_tracks_show_their_name() {
        assert!(shows(&with_track(), "genes.bed.gz"));
    }

    #[test]
    fn opening_a_track_twice_says_so() {
        let mut genie = with_track();
        let _ = genie.update(Message::TrackOpened(Ok(source("genes.bed.gz"))));
        assert!(shows(&genie, "The track genes.bed.gz is already open."));
        assert_eq!(genie.session.as_ref().unwrap().tracks.len(), 1);
    }

    #[test]
    fn errors_with_a_reference_open_become_notices() {
        let error = "There is no index genes.bed.gz.tbi. Index the file with tabix.";
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Err(error.to_owned())));
        assert!(shows(&genie, error));
        let _ = genie.update(Message::NoticeDismissed);
        assert!(!shows(&genie, error));
    }

    #[test]
    fn navigating_requests_features_around_the_view() {
        let mut genie = with_track();
        let _ = genie.update(Message::Zoom(0, 2.0, 0.0));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.slot.wanted, Some((0, Region::between(0, 1_000))));
    }

    #[test]
    fn loaded_features_fill_the_track() {
        let mut genie = with_track();
        let _ = genie.update(Message::Zoom(0, 2.0, 0.0));
        let region = Region::between(0, 1_000);
        let feature = Feature::new("a", Region::between(10, 20), Strand::Forward);
        let loaded = Arc::new(Loaded::features(region, vec![feature; 12]));
        let _ = genie.update(Message::TrackLoaded(0, 0, 0, region, Ok(loaded)));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.data(0).unwrap().count(), 12);
        assert_eq!(track.mode_at(0, 0), Rows::Squished);
    }

    #[test]
    fn load_errors_show_inside_the_track() {
        let mut genie = with_track();
        let _ = genie.update(Message::Zoom(0, 2.0, 0.0));
        let error = "The strand is not +, - or ..".to_owned();
        let region = Region::between(0, 1_000);
        let failed = crate::track::Failed {
            options: genie.session.as_ref().unwrap().tracks[0].options,
            error: error.clone(),
        };
        let failed = Err(Box::new(failed));
        let _ = genie.update(Message::TrackLoaded(0, 0, 0, region, failed));
        assert!(shows(&genie, &error));
    }

    #[test]
    fn errors_of_other_places_do_not_hide_the_data() {
        let mut genie = with_features();
        let error = "The server is busy.".to_owned();
        genie.session.as_mut().unwrap().tracks[0].slot.error = Some(error.clone());
        assert!(!shows(&genie, &error));
    }

    #[test]
    fn zoomed_out_tracks_ask_to_zoom_in() {
        let records = vec![FaiRecord {
            name: "chr1".to_owned(),
            length: 50_000_000,
            offset: 6,
            line_bases: 60,
            line_width: 61,
        }];
        let reference = Reference::fasta(PathBuf::from("big.fa"), records).unwrap();
        let mut genie = Genie::default();
        let _ = genie.update(Message::Opened(Ok(Arc::new(reference))));
        let _ = genie.update(Message::TrackOpened(Ok(source("genes.bed.gz"))));
        assert!(shows(&genie, ZOOM_HINT));
        let _ = genie.update(Message::TrackOpened(Ok(variant_source())));
        assert!(!shows(&genie, VARIANT_HINT));
        let uncounted = Arc::new(Source {
            location: PathBuf::from("/data/calls.vcf.gz").into(),
            name: "calls.vcf.gz".to_owned(),
            data: None,
            format: Format::Variants(VariantFile::Indexed {
                index: Index::default(),
                samples: Vec::new(),
                infos: Vec::new(),
                lengths: Vec::new(),
                layouts: Vec::new(),
            }),
        });
        let _ = genie.update(Message::TrackOpened(Ok(uncounted)));
        assert!(shows(&genie, VARIANT_HINT));
        let indexed = Format::Signal(SignalFile::BedGraph {
            index: Index::default(),
        });
        let _ = genie.update(Message::TrackOpened(Ok(signal_source(indexed))));
        assert!(shows(&genie, SIGNAL_HINT));
    }

    /// In four panels side by side, the hint of the first panel starts after the name chip.
    #[test]
    fn hints_of_narrow_panels_start_after_the_name_chip() {
        crate::font::load();
        let records = vec![FaiRecord {
            name: "chr1".to_owned(),
            length: 50_000_000,
            offset: 6,
            line_bases: 60,
            line_width: 61,
        }];
        let reference = Reference::fasta(PathBuf::from("big.fa"), records).unwrap();
        let mut genie = Genie::default();
        let _ = genie.update(Message::Opened(Ok(Arc::new(reference))));
        let _ = genie.update(Message::TrackOpened(Ok(source("genes.bed.gz"))));
        go(&mut genie, &["chr1:1-50000000"; 4].join(" "));
        assert_eq!(genie.session.as_ref().unwrap().count(), 4);
        let mut ui = simulator(genie.view());
        let name = ui.find("genes.bed.gz").unwrap().bounds();
        let hint = ui.find(ZOOM_HINT).unwrap().bounds();
        let chip = name.x + name.width + genie_render::scene::CHIP_PADDING;
        assert!(
            hint.x >= chip,
            "the hint starts at {}, before {chip}",
            hint.x
        );
    }

    /// A density that lands after a zoom to a narrow view gives the narrow view its features.
    #[test]
    fn a_density_that_lands_after_a_zoom_asks_for_the_features() {
        let records = vec![FaiRecord {
            name: "chr1".to_owned(),
            length: 50_000_000,
            offset: 6,
            line_bases: 60,
            line_width: 61,
        }];
        let reference = Reference::fasta(PathBuf::from("big.fa"), records).unwrap();
        let mut genie = Genie::default();
        genie.settings.motion = false;
        let _ = genie.update(Message::Opened(Ok(Arc::new(reference))));
        let table = Arc::new(Source {
            location: PathBuf::from("/data/genes.bed").into(),
            name: "genes.bed".to_owned(),
            data: None,
            format: Format::Features(FeatureFile::Table {
                kind: Kind::Bed,
                table: genie_formats::features::Table::new([(
                    "chr1".to_owned(),
                    Region::between(20_000_100, 20_000_400),
                    Feature::new(
                        "geneA",
                        Region::between(20_000_100, 20_000_400),
                        Strand::Forward,
                    ),
                )]),
                names: Vec::new(),
            }),
        });
        let _ = genie.update(Message::TrackOpened(Ok(table)));
        let wanted = |genie: &Genie| genie.session.as_ref().unwrap().tracks[0].slot(0).wanted;
        let (contig, wide) = wanted(&genie).unwrap();
        assert!(wide.len() > 10_000_000, "{wide:?}");
        go(&mut genie, "chr1:20,000,001-20,001,000");
        assert_eq!(wanted(&genie), Some((contig, wide)));
        let id = genie.session.as_ref().unwrap().tracks[0].id;
        let density = Arc::new(Loaded::signal(wide, Vec::new(), 1_024));
        let _ = genie.update(Message::TrackLoaded(id, 0, contig, wide, Ok(density)));
        assert_eq!(
            wanted(&genie),
            Some((contig, Region::between(19_999_000, 20_002_000)))
        );
    }

    fn reference() -> Arc<Reference> {
        let records = vec![
            FaiRecord {
                name: "chr1".to_owned(),
                length: 1_000,
                offset: 6,
                line_bases: 60,
                line_width: 61,
            },
            FaiRecord {
                name: "chr2".to_owned(),
                length: 500,
                offset: 1_029,
                line_bases: 60,
                line_width: 61,
            },
        ];
        Arc::new(Reference::fasta(PathBuf::from("ref.fa"), records).unwrap())
    }

    fn go(genie: &mut Genie, locus: &str) {
        let _ = genie.update(Message::LocusEdited(locus.to_owned()));
        let _ = genie.update(Message::LocusSubmitted);
    }

    #[test]
    fn command_c_copies_the_pinned_card_or_else_the_locus() {
        let mut genie = opened();
        assert_eq!(genie.copy_text().as_deref(), Some("chr1:1-1,000"));
        let _ = genie.update(Message::Command(Command::Copy));
        assert!(shows(&genie, "Copied chr1:1-1,000."));
        let feature = Feature::new("geneA", Region::between(9, 20), Strand::Forward);
        genie.pinned = Some(crate::card::Card {
            track: 1,
            contig: "chr1".to_owned(),
            detail: crate::card::Detail::Feature(feature),
            at: Point::ORIGIN,
            samples: Vec::new(),
            fields: Vec::new(),
            effects: crate::card::Changes::default(),
        });
        assert_eq!(
            genie.copy_text().as_deref(),
            Some("geneA\nchr1:10-20\n11 bp · forward strand")
        );
        let _ = genie.update(Message::Command(Command::Copy));
        assert!(shows(&genie, "Copied the card text."));
        assert_eq!(Genie::default().copy_text(), None);
    }

    #[test]
    fn the_copy_menu_copies_the_locus_or_the_bases() {
        let mut genie = opened();
        let _ = genie.update(Message::CopyMenu(None, Point::new(300.0, 60.0)));
        assert!(shows(&genie, "Copy sequence"));
        let _ = genie.update(Message::Copy(Copying::Locus(None)));
        assert!(!shows(&genie, "Copy sequence"));
        assert!(shows(&genie, "Copied chr1:1-1,000."));
        let fasta = Ok((">chr1:1-4\nACGT\n".to_owned(), 4));
        let _ = genie.update(Message::Copy(Copying::Fetched(fasta)));
        assert!(shows(&genie, "Copied 4 bp as FASTA."));
        let failed = Err("The file is gone.".to_owned());
        let _ = genie.update(Message::Copy(Copying::Fetched(failed)));
        assert!(shows(
            &genie,
            "genie cannot read the sequence. The file is gone."
        ));
    }

    #[test]
    fn the_copy_menu_knows_its_height() {
        let mut genie = opened();
        let _ = genie.update(Message::CopyMenu(None, Point::new(300.0, 60.0)));
        let mut ui = simulator(genie.view());
        let height = ui.find(selector::id("menu")).unwrap().bounds().height;
        let expected = super::copy::MENU_HEIGHT;
        assert!(height <= expected && expected - height < 1.0, "{height}");
    }

    #[test]
    fn regions_copy_their_own_locus() {
        let mut genie = opened();
        go(&mut genie, "chr1:101-200");
        settle(&mut genie);
        let _ = genie.update(Message::Command(Command::AddRegion));
        settle(&mut genie);
        let id = marks(&genie)[0].id;
        go(&mut genie, "chr2:1-50");
        settle(&mut genie);
        let _ = genie.update(Message::Copy(Copying::Locus(Some(id))));
        assert!(shows(&genie, "Copied chr1:101-200."));
    }

    #[test]
    fn long_views_are_too_long_to_copy() {
        let records = vec![FaiRecord {
            name: "chr1".to_owned(),
            length: 2_000_000,
            offset: 6,
            line_bases: 60,
            line_width: 61,
        }];
        let big = Reference::fasta(PathBuf::from("big.fa"), records).unwrap();
        let mut genie = Genie::default();
        let _ = genie.update(Message::Opened(Ok(Arc::new(big))));
        let _ = genie.update(Message::Copy(Copying::Sequence(None)));
        assert!(shows(
            &genie,
            "genie copies up to 1 Mb of sequence. Zoom in, or choose a smaller region."
        ));
    }

    /// Presses the left button at a point, moves the pointer to another point and releases the
    /// button. The widgets keep their state from view to view, as in a window.
    fn drag(genie: &mut Genie, (from, to): (Point, Point)) {
        use iced::advanced::{clipboard, renderer::Headless};
        use iced_test::runtime::user_interface::{Cache, UserInterface};

        let size = Size::new(1_024.0, 768.0);
        let text = (crate::font::UI, iced::Pixels(16.0));
        let renderer = <iced::Renderer as Headless>::new(text.0, text.1, Some("tiny-skia"));
        let mut renderer = iced::futures::executor::block_on(renderer).unwrap();
        let mut cache = Cache::new();
        let half = Point::new(f32::midpoint(from.x, to.x), f32::midpoint(from.y, to.y));
        let moved = |position| (mouse::Event::CursorMoved { position }, position);
        let events = [
            moved(from),
            (mouse::Event::ButtonPressed(mouse::Button::Left), from),
            moved(half),
            moved(to),
            (mouse::Event::ButtonReleased(mouse::Button::Left), to),
        ];
        for (event, at) in events {
            let mut messages = Vec::new();
            let mut ui = UserInterface::build(genie.view(), size, cache, &mut renderer);
            let _ = ui.update(
                &[Event::Mouse(event)],
                mouse::Cursor::Available(at),
                &mut renderer,
                &mut clipboard::Null,
                &mut messages,
            );
            cache = ui.into_cache();
            for message in messages {
                let _ = genie.update(message);
            }
        }
    }

    fn left_click(ui: &mut iced_test::Simulator<'_, Message>, at: Point) {
        ui.point_at(at);
        let _ = ui.simulate(vec![
            Event::Mouse(mouse::Event::ButtonPressed(mouse::Button::Left)),
            Event::Mouse(mouse::Event::ButtonReleased(mouse::Button::Left)),
        ]);
    }

    /// The tracks panel lists the tracks. The eye of a row hides or shows its track, and the
    /// field finds tracks by name. A right-click on a row opens the track menu.
    #[test]
    fn the_tracks_panel_lists_tracks_with_an_eye_and_a_search() {
        use super::track_list::{self, Listing};

        let mut genie = opened();
        for name in ["a.bed.gz", "b.bed.gz"] {
            let _ = genie.update(Message::TrackOpened(Ok(source(name))));
        }
        let first = genie.session.as_ref().unwrap().tracks[0].id;
        let mut ui = simulator(genie.view());
        let button = ui.find(selector::id("tracks")).unwrap().bounds().center();
        left_click(&mut ui, button);
        let toggle = Message::TrackList(Listing::Toggle);
        assert!(ui.into_messages().any(|message| message == toggle));
        let _ = genie.update(toggle);
        assert!(shows(&genie, "2 tracks"));
        let mut ui = simulator(genie.view());
        let eye = ui.find(selector::id(format!("eye-{first}"))).unwrap();
        left_click(&mut ui, eye.bounds().center());
        let row = ui.find(selector::id(format!("row-{first}"))).unwrap();
        let row = row.bounds().center();
        right_click(&mut ui, row);
        let messages: Vec<Message> = ui.into_messages().collect();
        let hide = Message::TrackChanged(first, Change::Visible(false));
        assert!(messages.contains(&hide), "{messages:?}");
        assert!(
            messages.contains(&Message::TrackMenu(first, row)),
            "{messages:?}"
        );
        let _ = genie.update(hide);
        assert_eq!(panel_items(&genie), ["a.bed.gz hidden", "b.bed.gz"]);
        let _ = genie.update(Message::TrackList(Listing::Query(" B.BED ".to_owned())));
        assert_eq!(panel_items(&genie), ["b.bed.gz"]);
        let _ = genie.update(Message::Command(Command::TrackList));
        assert!(!shows(&genie, "2 tracks"));
        assert_eq!(
            track_list::items(genie.session.as_ref().unwrap(), None).len(),
            2
        );
    }

    /// The rows of the tracks panel as words. A folder has the number of its tracks, and a track
    /// in a folder comes after two spaces.
    fn panel_items(genie: &Genie) -> Vec<String> {
        use super::track_list::{self, Item};

        let session = genie.session.as_ref().unwrap();
        let mark = |on: bool, word: &str| {
            if on {
                format!(" {word}")
            } else {
                String::new()
            }
        };
        track_list::items(session, genie.track_list.as_ref())
            .into_iter()
            .map(|item| match item {
                Item::Folder {
                    name,
                    count,
                    hidden,
                    folded,
                } => format!(
                    "{name} ({count}){}{}",
                    mark(hidden, "hidden"),
                    mark(folded, "folded")
                ),
                Item::Track(row) => format!(
                    "{}{}{}",
                    if row.inside { "  " } else { "" },
                    row.name,
                    mark(row.hidden, "hidden")
                ),
            })
            .collect()
    }

    /// A drag of a row moves a loose track or a folder among the loose tracks and the folders.
    /// It moves a track of a folder among the tracks of its folder. Each drop is one step to undo.
    #[test]
    fn rows_of_the_panel_move_by_drag() {
        use super::track_list::{Foldering, Grab, Listing, ROW_STEP};

        let mut genie = opened();
        for name in ["a.bed.gz", "b.bed.gz", "c.bed.gz", "d.bed.gz"] {
            let _ = genie.update(Message::TrackOpened(Ok(source(name))));
        }
        let ids: Vec<u64> = genie
            .session
            .as_ref()
            .unwrap()
            .tracks
            .iter()
            .map(|track| track.id)
            .collect();
        let _ = genie.update(Message::Command(Command::TrackList));
        for id in [ids[2], ids[3]] {
            let _ = genie.update(Message::Folder("F".to_owned(), Foldering::Add(id)));
        }
        let drag = |genie: &mut Genie, grab: Grab, rows: f32| {
            let _ = genie.update(Message::TrackList(Listing::Moved(grab, rows * ROW_STEP)));
            let _ = genie.update(Message::TrackList(Listing::Dropped));
        };
        drag(&mut genie, Grab::Track(ids[0]), 1.6);
        assert_eq!(
            panel_items(&genie),
            ["b.bed.gz", "a.bed.gz", "F (2)", "  c.bed.gz", "  d.bed.gz"]
        );
        drag(&mut genie, Grab::Folder("F".to_owned()), -2.2);
        assert_eq!(
            panel_items(&genie),
            ["F (2)", "  c.bed.gz", "  d.bed.gz", "b.bed.gz", "a.bed.gz"]
        );
        drag(&mut genie, Grab::Track(ids[3]), -1.6);
        assert_eq!(
            panel_items(&genie),
            ["F (2)", "  d.bed.gz", "  c.bed.gz", "b.bed.gz", "a.bed.gz"]
        );
        drag(&mut genie, Grab::Track(ids[1]), -2.6);
        assert_eq!(
            panel_items(&genie),
            ["b.bed.gz", "F (2)", "  d.bed.gz", "  c.bed.gz", "a.bed.gz"]
        );
        let _ = genie.update(Message::Command(Command::Undo));
        assert_eq!(
            panel_items(&genie),
            ["F (2)", "  d.bed.gz", "  c.bed.gz", "b.bed.gz", "a.bed.gz"]
        );
    }

    /// Folders group tracks in the panel. A track joins a folder at its end. The eye of a folder
    /// hides or shows all its tracks in one step, and a folder folds its rows.
    #[test]
    fn folders_group_tracks_in_the_panel() {
        use super::track_list::{Foldering, Listing};

        let mut genie = opened();
        for name in ["a.bed.gz", "b.bed.gz", "c.bed.gz"] {
            let _ = genie.update(Message::TrackOpened(Ok(source(name))));
        }
        let ids: Vec<u64> = genie
            .session
            .as_ref()
            .unwrap()
            .tracks
            .iter()
            .map(|track| track.id)
            .collect();
        let _ = genie.update(Message::TrackMenu(ids[2], Point::ORIGIN));
        assert!(shows(&genie, "New folder…"));
        let _ = genie.update(Message::TrackList(Listing::Name(ids[2])));
        assert!(shows(&genie, "Name of the new folder"));
        let _ = genie.update(Message::TrackList(Listing::Draft("Signals".to_owned())));
        let _ = genie.update(Message::TrackList(Listing::Named));
        let _ = genie.update(Message::TrackList(Listing::Toggle));
        let _ = genie.update(Message::TrackMenu(ids[0], Point::ORIGIN));
        assert!(shows(&genie, "Signals"));
        let _ = genie.update(Message::MenuDismissed);
        let _ = genie.update(Message::TrackList(Listing::Toggle));
        let folder = |foldering| Message::Folder("Signals".to_owned(), foldering);
        let _ = genie.update(folder(Foldering::Add(ids[0])));
        assert_eq!(
            panel_items(&genie),
            ["b.bed.gz", "Signals (2)", "  c.bed.gz", "  a.bed.gz"]
        );
        let _ = genie.update(folder(Foldering::Visible(false)));
        assert_eq!(
            panel_items(&genie),
            [
                "b.bed.gz",
                "Signals (2) hidden",
                "  c.bed.gz hidden",
                "  a.bed.gz hidden"
            ]
        );
        let _ = genie.update(Message::Command(Command::Undo));
        assert_eq!(panel_items(&genie)[1], "Signals (2)");
        let _ = genie.update(Message::TrackList(Listing::Fold("Signals".to_owned())));
        assert_eq!(panel_items(&genie), ["b.bed.gz", "Signals (2) folded"]);
        let _ = genie.update(Message::TrackList(Listing::Fold("Signals".to_owned())));
        let _ = genie.update(folder(Foldering::Take(ids[2])));
        assert_eq!(
            panel_items(&genie),
            ["b.bed.gz", "Signals (1)", "  a.bed.gz", "c.bed.gz"]
        );
        let _ = genie.update(folder(Foldering::Rename("Coverage".to_owned())));
        assert_eq!(panel_items(&genie)[1], "Coverage (1)");
        let gone = Message::Folder("Coverage".to_owned(), Foldering::Remove);
        let _ = genie.update(gone);
        assert_eq!(panel_items(&genie), ["b.bed.gz", "a.bed.gz", "c.bed.gz"]);
    }

    fn right_click(ui: &mut iced_test::Simulator<'_, Message>, at: Point) {
        ui.point_at(at);
        let _ = ui.simulate(vec![
            iced::Event::Mouse(iced::mouse::Event::ButtonPressed(
                iced::mouse::Button::Right,
            )),
            iced::Event::Mouse(iced::mouse::Event::ButtonReleased(
                iced::mouse::Button::Right,
            )),
        ]);
    }

    #[test]
    fn right_clicks_on_the_ruler_and_on_regions_open_the_copy_menu() {
        let mut genie = opened();
        let _ = genie.update(Message::Command(Command::AddRegion));
        settle(&mut genie);
        let id = marks(&genie)[0].id;
        let mut ui = simulator(genie.view());
        let ruler = ui.find(selector::id("ruler")).unwrap().bounds().center();
        right_click(&mut ui, ruler);
        let row = ui.find("Region 1").unwrap().bounds().center();
        right_click(&mut ui, row);
        let menus: Vec<Message> = ui
            .into_messages()
            .filter(|message| matches!(message, Message::CopyMenu(..)))
            .collect();
        assert_eq!(
            menus,
            [
                Message::CopyMenu(None, ruler),
                Message::CopyMenu(Some(id), row)
            ]
        );
    }

    fn ask(genie: &mut Genie, line: &str) -> std::sync::mpsc::Receiver<String> {
        let order = crate::port::parse(line).unwrap();
        let (reply, answer) = crate::port::Reply::new();
        let _ = genie.update(Message::Port(Port::Order(order, reply)));
        answer
    }

    fn told(answer: &std::sync::mpsc::Receiver<String>) -> Option<String> {
        answer.try_recv().ok()
    }

    fn load_tiles(genie: &mut Genie) {
        for key in genie.tiles.waiting() {
            let bases: Arc<[u8]> = vec![b'A'; 4_096].into();
            let _ = genie.update(Message::TileLoaded(genie.generation, key, Ok(bases)));
        }
    }

    #[test]
    fn orders_wait_until_genie_is_idle() {
        let mut genie = opened();
        let answer = ask(&mut genie, "goto chr1:101-200");
        assert_eq!(told(&answer), None);
        settle(&mut genie);
        load_tiles(&mut genie);
        assert_eq!(told(&answer).as_deref(), Some("OK"));
        assert!(shows(&genie, "chr1:101-200"));
        let wrong = ask(&mut genie, "goto chr9:1-10");
        assert!(told(&wrong).is_some_and(|text| text != "OK"));
        assert_eq!(genie.draft, None);
        let both = ask(&mut genie, "goto chr1:101-200 chr2:1-50");
        settle(&mut genie);
        load_tiles(&mut genie);
        assert_eq!(told(&both).as_deref(), Some("OK"));
        let locus = genie.session.as_ref().unwrap().locus();
        assert_eq!(locus, "chr1:101-200 chr2:1-50");
        let many = ask(&mut genie, "goto chr1 chr1 chr1 chr1 chr1");
        assert_eq!(told(&many).as_deref(), Some("genie shows up to 4 loci."));
        assert_eq!(genie.draft, None);
        let alone = ask(&mut Genie::default(), "goto chr1");
        assert_eq!(
            told(&alone).as_deref(),
            Some("Open a genome or a reference first.")
        );
    }

    #[test]
    fn orders_wait_until_every_panel_stops() {
        let mut genie = opened();
        go(&mut genie, "chr1:101-200 chr2:1-100");
        settle(&mut genie);
        load_tiles(&mut genie);
        let _ = genie.update(Message::Command(Command::Pan(-1.0)));
        load_tiles(&mut genie);
        genie.session.as_mut().unwrap().transition = None;
        assert!(
            genie.session.as_ref().unwrap().panels[0]
                .transition
                .is_some()
        );
        let (reply, answer) = crate::port::Reply::new();
        genie.answers.push((super::Answer::Done, reply));
        let _ = genie.update(Message::Modifiers(keyboard::Modifiers::default()));
        assert_eq!(told(&answer), None);
        settle(&mut genie);
        assert_eq!(told(&answer).as_deref(), Some("OK"));
    }

    #[test]
    fn orders_add_regions_set_rows_and_start_again() {
        let mut genie = with_track();
        let answer = ask(&mut genie, "region chr1 101 200 promoter");
        assert_eq!(told(&answer).as_deref(), Some("OK"));
        assert_eq!(
            (marks(&genie)[0].span, marks(&genie)[0].name.as_str()),
            (Region::between(100, 200), "promoter")
        );
        let lost = ask(&mut genie, "region chrQ 1 10");
        assert_eq!(
            told(&lost).as_deref(),
            Some("The reference has no contig chrQ.")
        );
        assert_eq!(
            told(&ask(&mut genie, "squish genes.bed.gz")).as_deref(),
            Some("OK")
        );
        assert_eq!(
            genie.session.as_ref().unwrap().tracks[0].mode,
            Some(Rows::Squished)
        );
        let other = ask(&mut genie, "collapse other.bed");
        assert_eq!(
            told(&other).as_deref(),
            Some("There is no track other.bed.")
        );
        assert_eq!(told(&ask(&mut genie, "new")).as_deref(), Some("OK"));
        assert!(genie.session.as_ref().unwrap().tracks.is_empty());
        assert_eq!(marks(&genie), [] as [genie_core::Mark; 0]);
    }

    #[test]
    fn snapshot_orders_save_the_view_in_the_folder() {
        let scratch = crate::scratch::Scratch::new("port-snapshot");
        let folder = scratch.file("marker", "").parent().unwrap().to_owned();
        let mut genie = opened();
        load_tiles(&mut genie);
        assert_eq!(
            told(&ask(&mut genie, "snapshot")).as_deref(),
            Some("Give a folder with snapshotDirectory first.")
        );
        let line = format!("snapshotDirectory \"{}\"", folder.display());
        assert_eq!(told(&ask(&mut genie, &line)).as_deref(), Some("OK"));
        assert_eq!(
            told(&ask(&mut genie, "snapshot first.png")).as_deref(),
            Some("OK")
        );
        assert!(folder.join("first.png").is_file());
        assert_eq!(told(&ask(&mut genie, "snapshot")).as_deref(), Some("OK"));
        assert!(folder.join("chr1_1-1000.png").is_file());
    }

    #[test]
    fn load_orders_add_a_named_track_and_wait_for_its_names() {
        let mut genie = opened();
        load_tiles(&mut genie);
        let (reply, answer) = crate::port::Reply::new();
        let name = Some("Tumor".to_owned());
        let loaded = Port::Loaded(Ok(source("genes.bed.gz")), name, reply);
        let _ = genie.update(Message::Port(loaded));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.name, "Tumor");
        assert_eq!(told(&answer), None);
        let id = track.id;
        let _ = genie.update(Message::NamesLoaded((id, 0), Err("no names".to_owned())));
        assert_eq!(told(&answer).as_deref(), Some("OK"));
        let (reply, answer) = crate::port::Reply::new();
        let failed = Port::Loaded(Err("The file is gone.".to_owned()), None, reply);
        let _ = genie.update(Message::Port(failed));
        assert_eq!(told(&answer).as_deref(), Some("The file is gone."));
        assert_eq!(
            told(&ask(&mut genie, "load /data/ref.fa")).as_deref(),
            Some("ref.fa is not a track. To open a reference, use genome.")
        );
    }

    #[test]
    fn genome_orders_answer_once_the_genome_is_open() {
        let mut genie = Genie::default();
        let answer = ask(&mut genie, "genome hg38");
        assert_eq!(told(&answer), None);
        let mut human = Arc::try_unwrap(reference()).unwrap();
        human.genome = Some("hg38".to_owned());
        let _ = genie.update(Message::Opened(Ok(Arc::new(human))));
        assert_eq!(told(&answer), None);
        let _ = genie.update(Message::TrackOpened(Err("No genes.".to_owned())));
        load_tiles(&mut genie);
        assert_eq!(told(&answer).as_deref(), Some("OK"));
        let missing = ask(&mut genie, "genome /data/missing.fa");
        let _ = genie.update(Message::Opened(Err("The file is gone.".to_owned())));
        load_tiles(&mut genie);
        assert_eq!(
            told(&missing).as_deref(),
            Some("genie cannot open /data/missing.fa. The file is gone.")
        );
        let named = ask(&mut genie, "genome /data/gone.fa");
        let error = "genie cannot open gone.fa. The file is gone.";
        let _ = genie.update(Message::Opened(Err(error.to_owned())));
        load_tiles(&mut genie);
        assert_eq!(told(&named).as_deref(), Some(error));
    }

    fn track_name(genie: &Genie) -> String {
        genie.session.as_ref().unwrap().tracks[0].name.clone()
    }

    fn rename(genie: &mut Genie, id: u64, text: &str) {
        let _ = genie.update(Message::Rename(Renaming::Start(id)));
        let _ = genie.update(Message::Rename(Renaming::Draft(text.to_owned())));
        let _ = genie.update(Message::Rename(Renaming::Done));
    }

    #[test]
    fn tracks_take_a_new_name() {
        let mut genie = with_track();
        let id = genie.session.as_ref().unwrap().tracks[0].id;
        let _ = genie.update(Message::Rename(Renaming::Start(id)));
        assert!(
            simulator(genie.view())
                .find(selector::id("track-name"))
                .is_ok()
        );
        let _ = genie.update(Message::Rename(Renaming::Draft("Tumor\tA ".to_owned())));
        let _ = genie.update(Message::Rename(Renaming::Done));
        assert_eq!(track_name(&genie), "Tumor A");
        assert!(shows(&genie, "Tumor A"));
        rename(&mut genie, id, "  ");
        assert_eq!(track_name(&genie), "genes.bed.gz");
        let _ = genie.update(Message::Rename(Renaming::Start(id)));
        let _ = genie.update(Message::Rename(Renaming::Draft("Other".to_owned())));
        let _ = genie.update(Message::Rename(Renaming::Cancel));
        assert_eq!(track_name(&genie), "genes.bed.gz");
        assert!(
            simulator(genie.view())
                .find(selector::id("track-name"))
                .is_err()
        );
    }

    #[test]
    fn double_clicks_and_the_menu_start_a_rename_and_escape_ends_it() {
        let mut genie = with_track();
        let id = genie.session.as_ref().unwrap().tracks[0].id;
        let mut ui = simulator(genie.view());
        let label = ui.find("genes.bed.gz").unwrap().bounds().center();
        ui.point_at(label);
        let left = iced::mouse::Button::Left;
        for _ in 0..2 {
            let _ = ui.simulate([
                iced::Event::Mouse(iced::mouse::Event::ButtonPressed(left)),
                iced::Event::Mouse(iced::mouse::Event::ButtonReleased(left)),
            ]);
        }
        let started: Vec<Message> = ui
            .into_messages()
            .filter(|message| matches!(message, Message::Rename(_)))
            .collect();
        assert_eq!(started, [Message::Rename(Renaming::Start(id))]);
        let _ = genie.update(Message::TrackMenu(id, Point::new(100.0, 200.0)));
        let mut ui = simulator(genie.view());
        ui.click("Rename").unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(messages.contains(&Message::Rename(Renaming::Start(id))));
        let _ = genie.update(Message::Rename(Renaming::Start(id)));
        let mut ui = simulator(genie.view());
        let escape = keyboard::Event::KeyPressed {
            key: keyboard::Key::Named(Named::Escape),
            modified_key: keyboard::Key::Named(Named::Escape),
            physical_key: keyboard::key::Physical::Code(keyboard::key::Code::Escape),
            location: keyboard::Location::Standard,
            modifiers: keyboard::Modifiers::empty(),
            text: None,
            repeat: false,
        };
        let _ = ui.simulate([iced::Event::Keyboard(escape)]);
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(messages.contains(&Message::Rename(Renaming::Cancel)));
    }

    #[test]
    fn sessions_keep_new_track_names() {
        let mut genie = with_track();
        let id = genie.session.as_ref().unwrap().tracks[0].id;
        rename(&mut genie, id, "Tumor");
        let saved = genie.saved().unwrap();
        assert_eq!(saved.tracks[0].name.as_deref(), Some("Tumor"));
        let mut other = opened();
        other.restoring = Some(saved);
        other.waiting = 1;
        let _ = other.update(Message::TrackOpened(Ok(source("genes.bed.gz"))));
        assert_eq!(track_name(&other), "Tumor");
        rename(&mut genie, id, "");
        assert_eq!(genie.saved().unwrap().tracks[0].name, None);
    }

    #[test]
    fn a_port_in_use_shows_a_notice() {
        let mut genie = Genie::default();
        let failed = Port::Failed("The address is in use.".to_owned());
        let _ = genie.update(Message::Port(failed));
        assert!(shows(
            &genie,
            "genie cannot take commands on port 60151. The address is in use."
        ));
    }

    #[test]
    fn several_loci_open_side_by_side_panels() {
        let mut genie = opened();
        go(&mut genie, "chr1:101-200 chr2:1-50");
        let session = genie.session.as_ref().unwrap();
        assert_eq!(session.count(), 2);
        let (contig, viewport) = session.frame(1);
        assert_eq!((contig, viewport.visible()), (1, Region::between(0, 50)));
        assert!(
            (viewport.width() - 499.5).abs() < 0.01,
            "{}",
            viewport.width()
        );
        assert_eq!(session.locus(), "chr1:101-200 chr2:1-50");
        assert!(shows(&genie, "chr1:101-200 chr2:1-50"));
        go(&mut genie, "chr2:11-20");
        settle(&mut genie);
        let session = genie.session.as_ref().unwrap();
        assert_eq!(session.count(), 1);
        assert!((session.viewport.width() - 1_000.0).abs() < 0.01);
        go(&mut genie, "chr1 chr1 chr1 chr1 chr1");
        assert_eq!(
            genie.locus_error.as_deref(),
            Some("genie shows up to 4 loci.")
        );
        go(&mut genie, "chr1 chrZ");
        assert_eq!(
            genie.locus_error.as_deref(),
            Some("genie cannot find chrZ.")
        );
        assert_eq!(genie.session.as_ref().unwrap().count(), 1);
    }

    /// A pinned read card has a button that shows the read and its mate side by side. Each gets a
    /// panel of the width of the view. The mate can be far away or on another chromosome.
    #[test]
    fn the_mate_of_a_pinned_read_opens_in_a_second_panel() {
        use crate::card::{Card, Detail};
        use genie_core::alignment::{Alignment, MATE_UNMAPPED, Mate, Op, PAIRED, Tags};

        let mut genie = opened();
        go(&mut genie, "chr1:101-300");
        settle(&mut genie);
        let read = |flags| Alignment {
            name: "pair7".to_owned(),
            start: 150,
            flags,
            mapq: 60,
            cigar: vec![(Op::Match, 100)],
            bases: vec![b'A'; 100],
            qualities: Vec::new(),
            mate: Some(Mate {
                contig: 1,
                start: 400,
                insert: 0,
            }),
            tags: Tags::default(),
        };
        let pin = |genie: &mut Genie, read: Alignment| {
            genie.pinned = Some(Card {
                track: 0,
                contig: "chr1".to_owned(),
                samples: Vec::new(),
                detail: Detail::Read {
                    read,
                    mate: Some("chr2".to_owned()),
                    same: false,
                    insertion: None,
                    epiallele: None,
                },
                at: Point::ORIGIN,
                fields: Vec::new(),
                effects: Changes::default(),
            });
        };
        pin(&mut genie, read(PAIRED));
        let mut ui = simulator(genie.view());
        ui.click("View mate").unwrap();
        assert!(
            ui.into_messages()
                .any(|message| message == Message::ViewMate)
        );
        let _ = genie.update(Message::ViewMate);
        settle(&mut genie);
        let session = genie.session.as_ref().unwrap();
        assert_eq!(session.locus(), "chr1:101-300 chr2:301-500");
        assert!(genie.pinned.is_none());
        pin(&mut genie, read(PAIRED | MATE_UNMAPPED));
        assert!(!shows(&genie, "View mate"));
    }

    /// A spliced read and its mate show their starts. The panels leave out the introns of the
    /// read when they find its middle, as in RNA-seq reads.
    #[test]
    fn spliced_reads_and_their_mates_show_their_starts() {
        use crate::card::{Card, Detail};
        use genie_core::alignment::{Alignment, Mate, Op, PAIRED, Tags};

        let mut genie = opened();
        go(&mut genie, "chr1:101-300");
        settle(&mut genie);
        let read = Alignment {
            name: "spliced".to_owned(),
            start: 150,
            flags: PAIRED,
            mapq: 60,
            cigar: vec![(Op::Match, 50), (Op::Skip, 600), (Op::Match, 50)],
            bases: vec![b'A'; 100],
            qualities: Vec::new(),
            mate: Some(Mate {
                contig: 0,
                start: 700,
                insert: 0,
            }),
            tags: Tags::default(),
        };
        genie.pinned = Some(Card {
            track: 0,
            contig: "chr1".to_owned(),
            samples: Vec::new(),
            detail: Detail::Read {
                read,
                mate: Some("chr1".to_owned()),
                same: true,
                insertion: None,
                epiallele: None,
            },
            at: Point::ORIGIN,
            fields: Vec::new(),
            effects: Changes::default(),
        });
        let _ = genie.update(Message::ViewMate);
        settle(&mut genie);
        let session = genie.session.as_ref().unwrap();
        assert_eq!(session.locus(), "chr1:101-300 chr1:651-850");
    }

    #[test]
    fn loci_that_fail_keep_every_panel() {
        let mut genie = opened();
        let locus = |genie: &Genie| genie.session.as_ref().unwrap().locus();
        go(&mut genie, "chr1:101-200 chr2:1-50");
        go(&mut genie, "chrZ:1-10");
        assert_eq!(locus(&genie), "chr1:101-200 chr2:1-50");
        go(&mut genie, "chr1:5,000-6,000");
        assert_eq!(locus(&genie), "chr1:101-200 chr2:1-50");
        let found = genie_core::Named {
            name: "geneA".to_owned(),
            contig: 1,
            span: Region::between(100, 300),
        };
        let _ = genie.update(Message::Looked(Some(found), String::new()));
        settle(&mut genie);
        assert_eq!(locus(&genie), "chr2:101-300");
    }

    #[test]
    fn panel_headers_show_one_locus_or_close_a_panel() {
        let mut genie = opened();
        let locus = |genie: &Genie| genie.session.as_ref().unwrap().locus();
        go(&mut genie, "chr1:101-200 chr2:1-50 chr1:501-600");
        let _ = genie.update(Message::Panel(2, Paneling::Close));
        assert_eq!(locus(&genie), "chr1:101-200 chr2:1-50");
        let _ = genie.update(Message::Panel(1, Paneling::Only));
        assert_eq!(locus(&genie), "chr2:1-50");
        go(&mut genie, "chr1:101-200 chr2:1-50");
        let _ = genie.update(Message::Panel(0, Paneling::Close));
        assert_eq!(locus(&genie), "chr2:1-50");
        assert!((genie.session.as_ref().unwrap().viewport.width() - 1_000.0).abs() < 0.01);
        go(&mut genie, "chr1:101-200 chr2:1-50");
        let mut ui = simulator(genie.view());
        assert!(ui.find(selector::id("overview")).is_err());
        assert!(ui.find(selector::id("ruler-1")).is_ok());
        ui.click("chr2:1-50").unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(messages.contains(&Message::Panel(1, Paneling::Only)));
    }

    #[test]
    fn panels_load_their_own_track_data() {
        let mut genie = with_track();
        go(&mut genie, "chr1:101-200 chr1:801-900");
        let track = &genie.session.as_ref().unwrap().tracks[0];
        let (contig, region) = track.slot(1).wanted.unwrap();
        assert_eq!(contig, 0);
        assert!(region.start() <= 800 && region.end() >= 900, "{region:?}");
        let id = track.id;
        let loaded = Arc::new(Loaded::features(region, Vec::new()));
        let _ = genie.update(Message::TrackLoaded(id, 1, 0, region, Ok(loaded)));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert!(track.slot(1).data(0).is_some());
        assert!(track.data(0).is_none());
    }

    #[test]
    fn pointer_moves_change_one_panel_and_keys_change_all() {
        let mut genie = opened();
        let locus = |genie: &Genie| genie.session.as_ref().unwrap().locus();
        go(&mut genie, "chr1:101-200 chr2:1-100");
        let _ = genie.update(Message::Pan(1, -499.5));
        assert_eq!(locus(&genie), "chr1:101-200 chr2:101-200");
        let _ = genie.update(Message::Zoom(0, 2.0, 0.0));
        assert_eq!(locus(&genie), "chr1:101-150 chr2:101-200");
        let _ = genie.update(Message::Command(Command::Pan(-1.0)));
        settle(&mut genie);
        assert_eq!(locus(&genie), "chr1:151-200 chr2:201-300");
        let _ = genie.update(Message::Command(Command::Zoom(2.0)));
        settle(&mut genie);
        assert!(
            locus(&genie).ends_with(" chr2:226-275"),
            "{}",
            locus(&genie)
        );
        let _ = genie.update(Message::Pan(3, -100.0));
        assert!(locus(&genie).ends_with(" chr2:226-275"));
    }

    #[test]
    fn image_captions_name_the_genome() {
        let mut genie = Genie::default();
        let mut human = Arc::try_unwrap(reference()).unwrap();
        human.genome = Some("hg38".to_owned());
        let _ = genie.update(Message::Opened(Ok(Arc::new(human))));
        let session = genie.session.as_ref().unwrap();
        assert!(simulator(genie.export_view(session)).find("hg38").is_ok());
        assert!(genie.figure(session).contains(">hg38</tspan>"));
    }

    #[test]
    fn the_catalog_adds_ucsc_tracks_with_their_names() {
        let mut genie = Genie::default();
        let mut human = Arc::try_unwrap(reference()).unwrap();
        human.genome = Some("hg38".to_owned());
        let _ = genie.update(Message::Opened(Ok(Arc::new(human))));
        let _ = genie.update(Message::CatalogMenu);
        assert!(shows(&genie, "MANE Select"));
        assert!(shows(&genie, "Conservation"));
        let entries = crate::catalog::entries("hg38");
        let index = entries
            .iter()
            .position(|entry| entry.name == "ClinVar")
            .unwrap();
        let busy = genie.busy;
        let _ = genie.update(Message::Catalog(index));
        assert!(!shows(&genie, "MANE Select"));
        assert_eq!(genie.busy, busy + 1);
        let url = genie_formats::http::Url::parse(&entries[index].url()).unwrap();
        let source = Arc::new(Source {
            location: Location::Url(url),
            name: "clinvarMain.bb".to_owned(),
            data: None,
            format: Format::Features(FeatureFile::Indexed {
                kind: Kind::Bed,
                index: Index::default(),
            }),
        });
        let _ = genie.update(Message::CatalogOpened(index, Ok(source)));
        assert_eq!(genie.busy, busy);
        assert_eq!(track_name(&genie), "ClinVar");
        let _ = genie.update(Message::CatalogMenu);
        let mut ui = simulator(genie.view());
        ui.click(entries[index].about).unwrap();
        let adds = |message| matches!(message, Message::Catalog(_));
        assert!(!ui.into_messages().any(adds), "the track is there");
    }

    /// A collapsed track draws all its features in one row.
    #[test]
    fn tracks_with_too_much_to_draw_show_a_hint() {
        let mut genie = with_track();
        let region = Region::between(0, 1_000);
        let features: Vec<Feature> = (0..200_500_u64)
            .map(|index| {
                let start = (index % 500) * 2;
                Feature::new("", Region::between(start, start + 2), Strand::Unknown)
            })
            .collect();
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.mode = Some(Rows::Collapsed);
        track.slot.wanted = Some((0, region));
        track.accept_at(
            0,
            0,
            region,
            Ok(Arc::new(Loaded::features(region, features))),
        );
        assert!(shows(&genie, "There is too much to draw here. Zoom in."));
    }

    #[test]
    fn images_pack_only_the_features_in_view() {
        let mut genie = with_track();
        go(&mut genie, "chr1:481-620");
        settle(&mut genie);
        let region = Region::between(0, 1_000);
        let feature = |name: &str, start, end| {
            Feature::new(name, Region::between(start, end), Strand::Forward)
        };
        let features = vec![
            feature("A", 0, 100),
            feature("B", 50, 150),
            feature("C", 500, 600),
        ];
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        track.accept_at(
            0,
            0,
            region,
            Ok(Arc::new(Loaded::features(region, features))),
        );
        let session = genie.session.as_ref().unwrap();
        let (_, live) = super::view::shapes(session, &session.tracks[0], false);
        let (_, image) = super::view::shapes(session, &session.tracks[0], true);
        assert!(
            image.height < live.height,
            "{} {}",
            image.height,
            live.height
        );
    }

    /// The JASPAR track of UCSC can have hundreds of sites on one place.
    #[test]
    fn feature_tracks_show_their_first_rows_and_a_note_of_the_others() {
        let mut genie = with_track();
        go(&mut genie, "chr1:481-620");
        settle(&mut genie);
        let region = Region::between(0, 1_000);
        let features = (0..150)
            .map(|_| Feature::new("site", Region::between(500, 510), Strand::Forward))
            .collect();
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.mode = Some(Rows::Expanded);
        track.slot.wanted = Some((0, region));
        track.accept_at(
            0,
            0,
            region,
            Ok(Arc::new(Loaded::features(region, features))),
        );
        let session = genie.session.as_ref().unwrap();
        assert_eq!(session.tracks[0].mode_at(0, 0), Rows::Squished);
        let (shapes, _) = super::view::shapes(session, &session.tracks[0], false);
        let label = genie_render::scene::LABEL_SIZE;
        let rows = genie_render::features::MOST_ROWS as f32 * Rows::Squished.row_height(label);
        assert!(
            (shapes[0].height - rows - genie_render::features::NOTE_HEIGHT).abs() < 0.01,
            "{}",
            shapes[0].height
        );
    }

    #[test]
    fn exports_draw_every_panel() {
        let mut genie = opened();
        go(&mut genie, "chr1:101-200 chr2:1-50");
        let session = genie.session.as_ref().unwrap();
        let mut ui = simulator(genie.export_view(session));
        assert!(ui.find("chr1:101-200").is_ok());
        assert!(ui.find("chr2:1-50").is_ok());
        assert!(ui.find("chr1:101-200 chr2:1-50").is_err());
        assert!(ui.find(selector::id("ruler-1")).is_ok());
    }

    #[test]
    fn keys_and_ruler_drags_glide_every_panel() {
        let mut genie = opened();
        go(&mut genie, "chr1:101-200 chr2:1-100");
        let _ = genie.update(Message::Command(Command::Pan(-1.0)));
        assert!(genie.is_animating());
        let session = genie.session.as_ref().unwrap();
        assert_eq!(session.view(1).1.visible(), Region::between(0, 100));
        assert_eq!(session.frame(1).1.visible(), Region::between(100, 200));
        settle(&mut genie);
        assert!(!genie.is_animating());
        let session = genie.session.as_ref().unwrap();
        assert_eq!(session.locus(), "chr1:201-300 chr2:101-200");
        let _ = genie.update(Message::Ruler(1, Sweep::Pressed(0.2)));
        let _ = genie.update(Message::Ruler(1, Sweep::Dragged(0.4)));
        let _ = genie.update(Message::Ruler(1, Sweep::Released));
        assert!(genie.is_animating());
        let _ = genie.update(Message::Pan(1, 0.0));
        assert!(!genie.is_animating());
    }

    #[test]
    fn cards_read_the_panel_under_the_pointer() {
        let mut genie = with_track();
        go(&mut genie, "chr1:101-200 chr1:801-900");
        let track = &genie.session.as_ref().unwrap().tracks[0];
        let (id, (_, region)) = (track.id, track.slot(1).wanted.unwrap());
        let feature = Feature::new("TP53", Region::between(850, 860), Strand::Forward);
        let loaded = Arc::new(Loaded::features(region, vec![feature]));
        let _ = genie.update(Message::TrackLoaded(id, 1, 0, region, Ok(loaded)));
        let x = 55.0 * 499.5 / 100.0;
        let _ = genie.update(Message::TrackHovered(id, 0, Some(over(x, 5.0))));
        assert!(genie.hover.is_none());
        let _ = genie.update(Message::TrackHovered(id, 1, Some(over(x, 5.0))));
        assert!(shows(&genie, "TP53"));
        assert!(shows(&genie, "chr1:851-860"));
        let _ = genie.update(Message::TrackClicked(id, 1, over(x, 5.0)));
        assert!(genie.pinned.is_some());
        let mut ui = simulator(genie.view());
        let label = ui.find("genes.bed.gz").unwrap().bounds().center();
        let position = Point::new(1_000.0, label.y);
        ui.point_at(position);
        let _ = ui.simulate([iced::Event::Mouse(iced::mouse::Event::CursorMoved {
            position,
        })]);
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(
            messages
                .iter()
                .any(|message| matches!(message, Message::TrackHovered(_, 1, Some(_)))),
            "{messages:?}"
        );
    }

    #[test]
    fn ruler_drags_zoom_their_own_panel() {
        let mut genie = opened();
        go(&mut genie, "chr1:1-1000 chr2:1-500");
        let _ = genie.update(Message::Ruler(1, Sweep::Pressed(0.2)));
        let _ = genie.update(Message::Ruler(1, Sweep::Dragged(0.4)));
        assert_eq!(genie.sweep.map(|(panel, ..)| panel), Some(1));
        let _ = genie.update(Message::Ruler(1, Sweep::Released));
        settle(&mut genie);
        let locus = genie.session.as_ref().unwrap().locus();
        assert_eq!(locus, "chr1:1-1,000 chr2:101-200");
        let mut ui = simulator(genie.view());
        let ruler = ui.find(selector::id("ruler-1")).unwrap().bounds().center();
        ui.point_at(ruler);
        let left = iced::mouse::Button::Left;
        let _ = ui.simulate([iced::Event::Mouse(iced::mouse::Event::ButtonPressed(left))]);
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(
            messages
                .iter()
                .any(|message| matches!(message, Message::Ruler(1, Sweep::Pressed(_)))),
            "{messages:?}"
        );
    }

    #[test]
    fn submitting_a_locus_jumps_there() {
        let mut genie = opened();
        go(&mut genie, "chr1:101-200");
        settle(&mut genie);
        assert!(shows(&genie, "chr1:101-200"));
    }

    #[test]
    fn back_and_forward_step_through_jumps_but_not_pans() {
        let mut genie = opened();
        go(&mut genie, "chr1:101-200");
        go(&mut genie, "chr2:51-150");
        settle(&mut genie);
        let _ = genie.update(Message::Pan(0, -100.0));
        let _ = genie.update(Message::Command(Command::Back));
        settle(&mut genie);
        assert!(shows(&genie, "chr1:101-200"));
        let _ = genie.update(Message::Command(Command::Forward));
        settle(&mut genie);
        assert!(shows(&genie, "chr2:61-160"));
        let _ = genie.update(Message::Command(Command::Forward));
        settle(&mut genie);
        assert!(shows(&genie, "chr2:61-160"));
    }

    #[test]
    fn the_palette_finds_and_runs_actions() {
        let mut genie = with_reads();
        let _ = genie.update(Message::Command(Command::Palette));
        assert!(has_id(&genie, "palette"));
        let query = Message::Palette(Paletting::Query("phase group".to_owned()));
        let _ = genie.update(query);
        {
            let mut ui = simulator(genie.view());
            assert!(ui.find("Group by phase").is_ok());
            assert!(ui.find("Show duplicates").is_err());
        }
        let _ = genie.update(Message::Palette(Paletting::Run));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.options.group, Grouping::Phase);
        assert!(!has_id(&genie, "palette"));
    }

    #[test]
    fn the_palette_moves_its_choice_and_finds_recent_files() {
        let mut genie = opened();
        let file = Location::File(PathBuf::from("/data/hg38.2bit"));
        genie.recent.add(file.clone().into());
        let _ = genie.update(Message::Command(Command::Palette));
        let _ = genie.update(Message::Palette(Paletting::Query("zoom".to_owned())));
        let _ = genie.update(Message::Command(Command::NextSuggestion));
        assert_eq!(genie.palette.as_ref().map(|state| state.selected), Some(1));
        let _ = genie.update(Message::Command(Command::PreviousSuggestion));
        assert_eq!(genie.palette.as_ref().map(|state| state.selected), Some(0));
        let _ = genie.update(Message::Palette(Paletting::Query("hg38".to_owned())));
        let mut ui = simulator(genie.view());
        ui.click("Open hg38.2bit").unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        let choose = Message::Palette(Paletting::Choose(0));
        assert!(messages.contains(&choose), "{messages:?}");
        let _ = genie.update(Message::Command(Command::Dismiss));
        assert!(!has_id(&genie, "palette"));
    }

    #[test]
    fn track_settings_open_from_the_menu_and_apply_at_once() {
        let mut genie = with_track();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        let mut ui = simulator(genie.view());
        ui.click("Track settings…").unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(
            messages.contains(&Message::TrackSettings(0)),
            "{messages:?}"
        );
        let _ = genie.update(Message::TrackSettings(0));
        let mut ui = simulator(genie.view());
        for line in [
            "Name", "Color", "Rows", "Expanded", "Squished", "Height", "Fit rows",
        ] {
            assert!(ui.find(line).is_ok(), "{line}");
        }
        ui.click("Squished").unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        let squish = Message::TrackChanged(0, Change::Mode(Rows::Squished));
        assert!(messages.contains(&squish), "{messages:?}");
        let _ = genie.update(squish);
        let _ = genie.update(Message::TrackDraft(Drafting::Name("Genes".to_owned())));
        let _ = genie.update(Message::TrackDraft(Drafting::Height("120".to_owned())));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.mode, Some(Rows::Squished));
        assert_eq!(track.name, "Genes");
        assert_eq!(track.height, Some(120.0));
        assert!(has_id(&genie, "track-dialog"));
        let _ = genie.update(Message::TrackDraft(Drafting::Name(String::new())));
        let _ = genie.update(Message::TrackDraft(Drafting::Height(String::new())));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.name, track.source.name);
        assert_eq!(track.height, None);
        let _ = genie.update(Message::Command(Command::Dismiss));
        assert!(!has_id(&genie, "track-dialog"));
    }

    #[test]
    fn track_settings_show_the_settings_of_each_kind() {
        /// A genie with a track of one kind, and the lines of the settings of the kind.
        type Kind = (fn() -> Genie, &'static [&'static str]);
        let kinds: [Kind; 4] = [
            (
                with_reads,
                &[
                    "Show duplicates",
                    "Group by phase",
                    "Color unusual pairs",
                    "Color by modification",
                ],
            ),
            (with_signal, &["Bars", "Line", "Shared scale", "Auto range"]),
            (with_filtered, &["Filter"]),
            (with_contact_map, &["Full color at", "Auto range"]),
        ];
        for (make, lines) in kinds {
            let mut genie = make();
            let _ = genie.update(Message::TrackSettings(0));
            let mut ui = simulator(genie.view());
            for line in lines {
                assert!(ui.find(*line).is_ok(), "{line}");
            }
        }
    }

    #[test]
    fn the_app_menu_lists_actions_with_their_keys() {
        let mut genie = opened();
        prefer(&mut genie, "key-genome", "Ctrl+G");
        let _ = genie.update(Message::AppMenu);
        let mut ui = simulator(genie.view());
        assert!(ui.find("Recent").is_ok());
        for command in [
            Command::Open,
            Command::OpenUrl,
            Command::SaveSession,
            Command::Export,
            Command::Genome,
            Command::Help,
        ] {
            let keys = genie.settings.keys.hint(command);
            assert!(!keys.is_empty() && ui.find(keys.as_str()).is_ok(), "{keys}");
        }
        let items = [
            ("Open file…", Message::Command(Command::Open)),
            ("Open URL…", Message::Command(Command::OpenUrl)),
            ("Open a track hub…", Message::Hub(super::hubs::Hubbing::Ask)),
            ("Save session", Message::Command(Command::SaveSession)),
            ("Export view…", Message::Command(Command::Export)),
            ("Keys and mouse…", Message::Command(Command::Help)),
            ("Settings…", Message::Command(Command::Settings)),
            (
                "Check for updates…",
                Message::Update(super::Updating::Check),
            ),
        ];
        for (label, _) in &items {
            ui.click(*label).unwrap();
        }
        let messages: Vec<Message> = ui.into_messages().collect();
        for (label, message) in items {
            assert!(messages.contains(&message), "{label} {messages:?}");
        }
        let _ = genie.update(Message::Command(Command::Dismiss));
        assert!(!shows(&genie, "Open file…"));
    }

    /// The keys of an item have the room that they need, so they do not go over the edge of the
    /// menu. Ctrl+Shift+F of the search for a sequence is the longest one.
    #[test]
    fn the_keys_of_the_app_menu_stay_inside_it() {
        let mut genie = opened();
        let _ = genie.update(Message::AppMenu);
        let mut ui = simulator(genie.view());
        for command in [Command::Open, Command::Export, Command::Find, Command::Help] {
            let keys = genie.settings.keys.hint(command);
            let room = ui.find(keys.as_str()).unwrap().bounds().width;
            let words: iced::Element<'_, Message> =
                iced::widget::text(keys.clone()).size(11).into();
            let mut alone = simulator(words);
            let need = alone.find(keys.as_str()).unwrap().bounds().width;
            assert!(room > need - 0.5, "{keys}: {room} of {need}");
        }
    }

    #[test]
    fn the_app_menu_lists_recent_files() {
        let mut genie = opened();
        let file = Location::File(PathBuf::from("/data/hg38.2bit"));
        genie.recent.add(file.clone().into());
        let _ = genie.update(Message::AppMenu);
        assert!(!shows(&genie, "hg38.2bit"));
        let _ = genie.update(Message::RecentMenu(true));
        assert!(shows(&genie, "hg38.2bit"));
        let mut ui = simulator(genie.view());
        ui.click("hg38.2bit").unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(messages.contains(&Message::Reopen(file)), "{messages:?}");
        let _ = genie.update(Message::RecentMenu(false));
        assert!(!shows(&genie, "hg38.2bit"));
        assert!(shows(&genie, "Open file…"));
    }

    #[test]
    fn the_help_dialog_lists_keys_and_mouse_actions() {
        let mut genie = opened();
        assert!(!shows(&genie, "Keys and mouse"));
        let _ = genie.update(Message::Command(Command::Help));
        for line in [
            "Keys and mouse",
            "Scroll the tracks",
            "Zoom to a range",
            "Shift+drag on the ruler",
            &genie.settings.keys.hint(Command::AddRegion),
        ] {
            assert!(shows(&genie, line), "{line}");
        }
        let _ = genie.update(Message::Command(Command::Dismiss));
        assert!(!shows(&genie, "Keys and mouse"));
        let _ = genie.update(Message::Command(Command::Help));
        let closed = click_id(&genie, "help-close");
        assert!(
            closed.contains(&Message::Command(Command::Help)),
            "{closed:?}"
        );
        let inside = click_id(&genie, "help-dialog");
        assert!(!inside.contains(&Message::MenuDismissed), "{inside:?}");
    }

    #[test]
    fn the_whole_command_shows_the_whole_chromosome() {
        let mut genie = opened();
        go(&mut genie, "chr2:51-150");
        settle(&mut genie);
        let _ = genie.update(Message::Command(Command::Whole));
        settle(&mut genie);
        let session = genie.session.as_ref().unwrap();
        let length = session.reference.assembly.contigs()[session.contig].length;
        let whole = format!("chr2:1-{}", genie_core::grouped(length));
        assert!(shows(&genie, &whole), "{whole}");
        let _ = genie.update(Message::Command(Command::Back));
        settle(&mut genie);
        assert!(shows(&genie, "chr2:51-150"));
    }

    #[test]
    fn dragging_on_the_ruler_zooms_to_the_range() {
        let mut genie = opened();
        let _ = genie.update(Message::Ruler(0, Sweep::Pressed(0.3)));
        let _ = genie.update(Message::Ruler(0, Sweep::Dragged(0.2)));
        let _ = genie.update(Message::Ruler(0, Sweep::Dragged(0.1)));
        let (_, start, end) = genie.sweep.unwrap();
        assert!((start - 300.0).abs() < 0.01 && (end - 100.0).abs() < 0.01);
        let _ = genie.update(Message::Ruler(0, Sweep::Released));
        settle(&mut genie);
        assert!(shows(&genie, "chr1:101-300"));
        assert_eq!(genie.sweep, None);
        let _ = genie.update(Message::Command(Command::Back));
        settle(&mut genie);
        assert!(shows(&genie, "chr1:1-1,000"));
    }

    #[test]
    fn short_ruler_drags_and_escape_keep_the_view() {
        let mut genie = opened();
        let _ = genie.update(Message::Ruler(0, Sweep::Pressed(0.1)));
        let _ = genie.update(Message::Ruler(0, Sweep::Dragged(0.101)));
        let _ = genie.update(Message::Ruler(0, Sweep::Released));
        let _ = genie.update(Message::Ruler(0, Sweep::Pressed(0.1)));
        let _ = genie.update(Message::Ruler(0, Sweep::Dragged(0.5)));
        let _ = genie.update(Message::Command(Command::Dismiss));
        assert_eq!(genie.sweep, None);
        let _ = genie.update(Message::Ruler(0, Sweep::Released));
        settle(&mut genie);
        assert!(shows(&genie, "chr1:1-1,000"));
    }

    #[test]
    fn feature_jumps_center_short_features_and_fit_wide_ones() {
        let mut genie = with_track();
        go(&mut genie, "chr1:101-200");
        settle(&mut genie);
        let near = Ok(Some((0, Region::between(500, 520).into())));
        let _ = genie.update(Message::Jumped(0, true, near));
        settle(&mut genie);
        assert!(shows(&genie, "chr1:461-561"));
        let wide = Ok(Some((1, Region::between(100, 400).into())));
        let _ = genie.update(Message::Jumped(0, true, wide));
        settle(&mut genie);
        assert!(shows(&genie, "chr2:101-400"));
        let _ = genie.update(Message::Command(Command::Back));
        settle(&mut genie);
        assert!(shows(&genie, "chr1:461-561"));
    }

    #[test]
    fn missing_neighbors_say_so() {
        let mut genie = with_track();
        let _ = genie.update(Message::Jumped(0, true, Ok(None)));
        assert!(shows(&genie, "There is no next feature in genes.bed.gz."));
        let mut genie = with_variants();
        let _ = genie.update(Message::Jumped(0, false, Ok(None)));
        assert!(shows(&genie, "There is no previous variant in calls.vcf."));
        genie.session.as_mut().unwrap().tracks[0].filter.rules = vec![Rule {
            label: "Quality".to_owned(),
            test: Test::AtLeast(30.0),
        }];
        let _ = genie.update(Message::Jumped(0, true, Ok(None)));
        assert!(shows(
            &genie,
            "There is no next variant in calls.vcf that passes the filter."
        ));
    }

    #[test]
    fn feature_jumps_go_on_from_the_last_feature_until_the_view_moves() {
        let mut genie = with_track();
        go(&mut genie, "chr1:101-200");
        settle(&mut genie);
        assert_eq!(genie.jump_from(), Some(150));
        let near = Ok(Some((0, Region::between(500, 520).into())));
        let _ = genie.update(Message::Jumped(0, true, near));
        settle(&mut genie);
        assert_eq!(genie.jump_from(), Some(500));
        let _ = genie.update(Message::Pan(0, -100.0));
        assert_eq!(genie.jump_from(), Some(520));
    }

    #[test]
    fn hovering_or_a_menu_points_at_a_track() {
        let mut genie = with_track();
        assert_eq!(genie.pointed, None);
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(10.0, 10.0))));
        assert_eq!(genie.pointed, Some(0));
        genie.pointed = None;
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        assert_eq!(genie.pointed, Some(0));
    }

    /// A tooltip under the pointer goes away too, so it does not hide the first item of the menu.
    #[test]
    fn an_open_menu_keeps_the_pointer_from_what_is_under_it() {
        let hovers = |genie: &Genie| {
            let mut ui = simulator(genie.view());
            let name = ui.find("genes.bed.gz").unwrap().bounds();
            let at = Point::new(900.0, name.center().y);
            ui.point_at(at);
            let _ = ui.simulate(vec![Event::Mouse(mouse::Event::CursorMoved {
                position: at,
            })]);
            ui.into_messages()
                .any(|message| matches!(message, Message::TrackHovered(0, _, Some(_))))
        };
        let mut genie = with_track();
        go(&mut genie, "chr1:101-200");
        let track = &genie.session.as_ref().unwrap().tracks[0];
        let (id, (_, region)) = (track.id, track.slot(0).wanted.unwrap());
        let loaded = Arc::new(Loaded::features(region, Vec::new()));
        let _ = genie.update(Message::TrackLoaded(id, 0, 0, region, Ok(loaded)));
        assert!(hovers(&genie));
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        assert!(!hovers(&genie));
        let _ = genie.update(Message::MenuDismissed);
        assert!(hovers(&genie));
    }

    #[test]
    fn feature_and_variant_menus_offer_jumps() {
        let mut genie = with_track();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        let mut ui = simulator(genie.view());
        ui.click("Next feature").unwrap();
        assert!(
            ui.into_messages()
                .any(|message| message == Message::Jump(0, true))
        );
        let mut genie = with_variants();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        assert!(shows(&genie, "Previous variant"));
        let mut genie = with_reads();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        assert!(!shows(&genie, "Next feature"));
    }

    fn click_id(genie: &Genie, id: &str) -> Vec<Message> {
        let mut ui = simulator(genie.view());
        let at = ui
            .find(selector::id(id.to_owned()))
            .unwrap()
            .bounds()
            .center();
        ui.point_at(at);
        let _ = ui.simulate(vec![
            Event::Mouse(mouse::Event::ButtonPressed(mouse::Button::Left)),
            Event::Mouse(mouse::Event::ButtonReleased(mouse::Button::Left)),
        ]);
        ui.into_messages().collect()
    }

    fn has_id(genie: &Genie, id: &str) -> bool {
        simulator(genie.view())
            .find(selector::id(id.to_owned()))
            .is_ok()
    }

    #[test]
    fn track_buttons_show_while_the_pointer_is_on_the_track() {
        let mut genie = with_track();
        assert!(!has_id(&genie, "more-0"));
        let _ = genie.update(Message::Lane(0, Lane::Entered));
        assert!(has_id(&genie, "more-0") && has_id(&genie, "remove-0"));
        let opened = click_id(&genie, "more-0");
        assert!(
            opened
                .iter()
                .any(|message| matches!(message, Message::TrackMenu(0, _))),
            "{opened:?}"
        );
        let removed = click_id(&genie, "remove-0");
        assert!(
            removed.contains(&Message::TrackChanged(0, Change::Remove)),
            "{removed:?}"
        );
        let _ = genie.update(Message::Lane(0, Lane::Left));
        assert!(!has_id(&genie, "more-0"));
    }

    #[test]
    fn moving_over_a_track_reports_it() {
        let genie = with_track();
        let mut ui = simulator(genie.view());
        let at = ui.find(selector::id("lane-0")).unwrap().bounds().center();
        ui.point_at(at);
        let _ = ui.simulate(vec![Event::Mouse(mouse::Event::CursorMoved {
            position: at,
        })]);
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(
            messages.contains(&Message::Lane(0, Lane::Entered)),
            "{messages:?}"
        );
    }

    #[test]
    fn menus_show_the_keys_of_their_items() {
        let mut genie = with_track();
        prefer(&mut genie, "key-next", "F7");
        let keys = |genie: &Genie, command| genie.settings.keys.hint(command);
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        assert!(shows(&genie, "F7"));
        assert!(shows(&genie, &keys(&genie, Command::PreviousFeature)));
        let _ = genie.update(Message::Command(Command::Dismiss));
        let _ = genie.update(Message::CopyMenu(None, Point::new(100.0, 50.0)));
        let copy = keys(&genie, Command::Copy);
        assert!(shows(&genie, &copy));
        let _ = genie.update(Message::Command(Command::Dismiss));
        let _ = genie.update(Message::CopyMenu(Some(1), Point::new(100.0, 50.0)));
        assert!(shows(&genie, "Copy locus"));
        assert!(!shows(&genie, &copy));
    }

    fn chosen(genie: &Genie) -> Option<u64> {
        genie.sidebar.as_ref().and_then(|sidebar| sidebar.chosen)
    }

    fn marks(genie: &Genie) -> Vec<genie_core::Mark> {
        genie.session.as_ref().unwrap().marks.all().to_vec()
    }

    /// Ctrl+Z undoes the work on tracks and annotations step by step, and Ctrl+Y does it again.
    /// A message that changes nothing is not a step, and new work drops the steps to redo.
    #[test]
    fn undo_and_redo_step_through_the_work_on_tracks() {
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(source("a.bed.gz"))));
        let _ = genie.update(Message::TrackOpened(Ok(source("b.bed.gz"))));
        let names = |genie: &Genie| -> Vec<String> {
            let tracks = &genie.session.as_ref().unwrap().tracks;
            tracks.iter().map(|track| track.name.clone()).collect()
        };
        let hue = |genie: &Genie| genie.session.as_ref().unwrap().tracks[0].hue;
        let (first, plain) = (genie.session.as_ref().unwrap().tracks[0].id, hue(&genie));
        let undo = || Message::Command(Command::Undo);
        let redo = || Message::Command(Command::Redo);
        let _ = genie.update(Message::TrackChanged(first, Change::Hue(Hue::Purple)));
        let _ = genie.update(Message::TrackChanged(first, Change::Hue(Hue::Purple)));
        let _ = genie.update(Message::TrackChanged(first, Change::Remove));
        assert_eq!(names(&genie), ["b.bed.gz"]);
        let _ = genie.update(undo());
        assert_eq!(names(&genie), ["a.bed.gz", "b.bed.gz"]);
        assert_eq!(hue(&genie), Hue::Purple);
        let _ = genie.update(undo());
        assert_eq!(hue(&genie), plain);
        let _ = genie.update(undo());
        assert_eq!(names(&genie), ["a.bed.gz"]);
        for _ in 0..3 {
            let _ = genie.update(redo());
        }
        assert_eq!(names(&genie), ["b.bed.gz"]);
        let _ = genie.update(redo());
        assert!(shows(&genie, "Nothing to redo."));
        let _ = genie.update(undo());
        let _ = genie.update(Message::TrackChanged(first, Change::Hue(Hue::Orange)));
        let _ = genie.update(redo());
        assert!(shows(&genie, "Nothing to redo."));
        assert_eq!(hue(&genie), Hue::Orange);
    }

    /// A hidden track leaves the view and loads nothing. Shown again, it loads and shows again.
    #[test]
    fn hidden_tracks_leave_the_view_and_load_nothing() {
        let mut genie = opened();
        for name in ["a.bed.gz", "b.bed.gz"] {
            let _ = genie.update(Message::TrackOpened(Ok(source(name))));
        }
        for track in &mut genie.session.as_mut().unwrap().tracks {
            track.contigs = vec![Some("1".to_owned()), None];
        }
        let first = genie.session.as_ref().unwrap().tracks[0].id;
        let wanted = |genie: &Genie, at: usize| {
            genie.session.as_ref().unwrap().tracks[at]
                .slot
                .wanted
                .is_some()
        };
        let _ = genie.update(Message::TrackChanged(first, Change::Visible(false)));
        go(&mut genie, "chr1:101-200");
        assert_eq!((wanted(&genie, 0), wanted(&genie, 1)), (false, true));
        assert!(!shows(&genie, "a.bed.gz"));
        assert!(shows(&genie, "b.bed.gz"));
        let _ = genie.update(Message::TrackChanged(first, Change::Visible(true)));
        assert!(wanted(&genie, 0));
        assert!(shows(&genie, "a.bed.gz"));
        let _ = genie.update(Message::Command(Command::Undo));
        assert!(genie.session.as_ref().unwrap().tracks[0].hidden);
    }

    /// A drag of the bottom edge of a lane sends many messages, and makes one step.
    #[test]
    fn a_drag_of_a_lane_is_one_step() {
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(source("a.bed.gz"))));
        let id = genie.session.as_ref().unwrap().tracks[0].id;
        let height = |genie: &Genie| genie.session.as_ref().unwrap().tracks[0].height;
        for delta in [10.0, 20.0, 30.0] {
            let _ = genie.update(Message::Lane(id, Lane::Resized(delta)));
        }
        let _ = genie.update(Message::Lane(id, Lane::Released));
        assert!(height(&genie).is_some());
        let _ = genie.update(Message::Command(Command::Undo));
        assert_eq!(height(&genie), None);
        assert_eq!(genie.session.as_ref().unwrap().tracks.len(), 1);
    }

    #[test]
    fn undo_takes_back_a_region_mark() {
        let mut genie = opened();
        go(&mut genie, "chr1:101-200");
        let _ = genie.update(Message::Command(Command::AddRegion));
        assert_eq!(marks(&genie).len(), 1);
        let _ = genie.update(Message::Command(Command::Undo));
        assert_eq!(marks(&genie).len(), 0);
        let _ = genie.update(Message::Command(Command::Redo));
        assert_eq!(marks(&genie).len(), 1);
        let _ = genie.update(Message::Command(Command::Undo));
        let _ = genie.update(Message::Command(Command::Undo));
        assert!(shows(&genie, "Nothing to undo."));
    }

    #[test]
    fn adding_the_view_opens_the_region_list() {
        let mut genie = opened();
        go(&mut genie, "chr1:101-200");
        settle(&mut genie);
        let _ = genie.update(Message::Command(Command::AddRegion));
        settle(&mut genie);
        assert!(genie.sidebar.is_some());
        let added = marks(&genie);
        assert_eq!(added.len(), 1);
        assert_eq!(
            (added[0].contig, added[0].span),
            (0, Region::between(100, 200))
        );
        assert_eq!(chosen(&genie), Some(added[0].id));
        assert!(shows(&genie, "Region 1"));
        go(&mut genie, "chr2:1-100");
        settle(&mut genie);
        assert!(shows(&genie, "100 bp"));
        assert!(shows(&genie, "chr1:101-200"));
        let _ = genie.update(Message::Regions(Regions::Toggle));
        settle(&mut genie);
        assert!(genie.sidebar.is_none());
        assert!(!shows(&genie, "Region 1"));
    }

    #[test]
    fn choosing_a_region_jumps_to_it() {
        let mut genie = opened();
        go(&mut genie, "chr2:51-150");
        let _ = genie.update(Message::Command(Command::AddRegion));
        go(&mut genie, "chr1:101-200");
        settle(&mut genie);
        let id = marks(&genie)[0].id;
        genie.sidebar.as_mut().unwrap().chosen = None;
        let _ = genie.update(Message::Regions(Regions::Choose(id)));
        settle(&mut genie);
        assert!(shows(&genie, "chr2:51-150"));
        assert_eq!(chosen(&genie), Some(id));
        let _ = genie.update(Message::Command(Command::Back));
        settle(&mut genie);
        assert!(shows(&genie, "chr1:101-200"));
    }

    #[test]
    fn regions_can_be_renamed_and_removed() {
        let mut genie = opened();
        let _ = genie.update(Message::Command(Command::AddRegion));
        settle(&mut genie);
        let id = marks(&genie)[0].id;
        let _ = genie.update(Message::Regions(Regions::Edit(id)));
        let draft = Regions::Draft("promoter A".to_owned());
        let _ = genie.update(Message::Regions(draft));
        assert!(shows(&genie, "promoter A"));
        let _ = genie.update(Message::Regions(Regions::Rename));
        assert_eq!(marks(&genie)[0].name, "promoter A");
        assert!(shows(&genie, "promoter A"));
        let _ = genie.update(Message::Regions(Regions::Remove));
        assert_eq!(marks(&genie).len(), 0);
        assert_eq!(chosen(&genie), None);
    }

    #[test]
    fn double_clicking_a_region_starts_a_rename() {
        let mut genie = opened();
        let _ = genie.update(Message::Command(Command::AddRegion));
        settle(&mut genie);
        let id = marks(&genie)[0].id;
        let mut ui = simulator(genie.view());
        ui.click("Region 1").unwrap();
        ui.click("Region 1").unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(messages.contains(&Message::Regions(Regions::Choose(id))));
        assert!(messages.contains(&Message::Regions(Regions::Edit(id))));
    }

    fn bed_entry(name: &str, contig: &str, start: u64, end: u64) -> Colored {
        let entry = genie_formats::features::Entry {
            name: name.to_owned(),
            contig: contig.to_owned(),
            span: Region::between(start, end),
        };
        (entry, None)
    }

    /// A genie with the regions "Open" at 101-200 and "Closed" at 401-500 of chr1, and the whole
    /// contig in view.
    fn with_regions() -> Genie {
        let mut genie = opened();
        let entries = vec![
            bed_entry("Open", "chr1", 100, 200),
            bed_entry("Closed", "chr1", 400, 500),
        ];
        let _ = genie.update(Message::Regions(Regions::Imported(Ok(entries))));
        settle(&mut genie);
        genie
    }

    /// The chosen region has squares for its color and a field for its note. The color goes
    /// through all tracks, and the list shows the note.
    #[test]
    fn regions_take_a_color_and_a_note() {
        let mut genie = with_regions();
        let id = marks(&genie)[0].id;
        assert!(!has_id(&genie, &format!("color-{id}-2")));
        let _ = genie.update(Message::Regions(Regions::Choose(id)));
        settle(&mut genie);
        for message in click_id(&genie, &format!("color-{id}-2")) {
            let _ = genie.update(message);
        }
        assert_eq!(marks(&genie)[0].hue, Some(Hue::Green));
        go(&mut genie, "chr1:1-1000");
        settle(&mut genie);
        let session = genie.session.as_ref().unwrap();
        let (under, over) = session.stripes(genie.width, None);
        assert_eq!(under.len(), 1);
        assert_eq!(under[0].paint, Paint::Wash(Hue::Green));
        assert!(
            (under[0].width - genie.width / 10.0).abs() < 0.5,
            "{under:?}"
        );
        assert_eq!(over.len(), 2);
        for text in ["o", "op", "open in brain"] {
            let note = Regions::Note(id, text.to_owned());
            let _ = genie.update(Message::Regions(note));
        }
        assert_eq!(marks(&genie)[0].note, "open in brain");
        let other = marks(&genie)[1].id;
        let _ = genie.update(Message::Regions(Regions::Choose(other)));
        settle(&mut genie);
        assert!(shows(&genie, "open in brain"));
        // The typing is one step, and the color is the step before it.
        let _ = genie.update(Message::Command(Command::Undo));
        assert_eq!(marks(&genie)[0].note, "");
        assert_eq!(marks(&genie)[0].hue, Some(Hue::Green));
        let _ = genie.update(Message::Command(Command::Undo));
        assert_eq!(marks(&genie)[0].hue, None);
    }

    /// The notes on the reads and the variants of a track.
    mod own {
        use genie_core::{Mark, Model, Place};

        use crate::app::labels::{Labeling, Pane, Tool};
        use crate::app::own::Ranges;
        use crate::app::{Owning, Popup, Regions};
        use crate::board::Touch;
        use crate::card::Detail;
        use crate::track::{Content, Track};

        use super::*;

        const PANE: Pane = Pane {
            track: 0,
            panel: 0,
            height: 60.0,
        };
        const HINT: &str = "Draw a feature with the Feature tool, or copy one from its card.";

        fn features(genie: &Genie) -> Vec<Mark> {
            let marks = genie.session.as_ref().unwrap().marks.all().iter();
            let own = |mark: &&Mark| matches!(mark.place, Place::Feature { .. });
            marks.filter(own).cloned().collect()
        }

        fn model(genie: &Genie) -> Model {
            match &features(genie)[0].place {
                Place::Feature { model, .. } => model.clone(),
                place => panic!("{place:?}"),
            }
        }

        fn own_track(genie: &Genie) -> &Track {
            let mut tracks = genie.session.as_ref().unwrap().tracks.iter();
            tracks.find(|track| track.source.own().is_some()).unwrap()
        }

        /// The names of the features in the lane of the own track.
        fn lane(genie: &Genie) -> Vec<String> {
            match own_track(genie).slot(0).data(0).map(|data| &data.content) {
                Some(Content::Features(annotation)) => {
                    let features = annotation.features.iter();
                    features.map(|feature| feature.name().to_owned()).collect()
                }
                _ => Vec::new(),
            }
        }

        fn touch(genie: &mut Genie, touches: &[Touch]) {
            for touch in touches {
                let _ = genie.update(Message::Label(Labeling::Touch(PANE, *touch)));
            }
        }

        /// Draws a feature over the bases 101 to 300 with the tool, and gives it a name.
        fn draw(genie: &mut Genie, name: &str) -> u64 {
            let _ = genie.update(Message::Label(Labeling::Tool(Tool::Feature)));
            let (from, to) = ((100.0, 20.0), (300.0, 24.0));
            touch(genie, &[Touch::Add(from), Touch::Drag(to), Touch::Drop]);
            let _ = genie.update(Message::Label(Labeling::Text(name.to_owned())));
            features(genie).last().unwrap().id
        }

        fn change(genie: &mut Genie, owning: Owning) {
            let _ = genie.update(Message::Own(owning));
        }

        #[test]
        fn a_drawn_feature_shows_on_a_track_of_its_own() {
            let mut genie = with_features();
            let _ = genie.update(Message::Label(Labeling::Tool(Tool::Feature)));
            touch(
                &mut genie,
                &[Touch::Add((100.0, 20.0)), Touch::Drag((300.0, 24.0))],
            );
            // Its bases show through all tracks while somebody draws it.
            let drawn = |genie: &Genie| genie.labels.drawn(&genie.session.as_ref().unwrap().marks);
            let (panel, start, end) = drawn(&genie).unwrap();
            assert!(panel == 0 && (99.0..=101.0).contains(&start));
            assert!((299.0..=301.0).contains(&end), "{end}");
            touch(&mut genie, &[Touch::Drop]);
            assert_eq!(drawn(&genie), None);
            assert_eq!(lane(&genie), ["Feature 1"]);
            let _ = genie.update(Message::Label(Labeling::Text("enhancer".to_owned())));
            assert_eq!(lane(&genie), ["enhancer"]);
            draw(&mut genie, "second");
            let tracks = &genie.session.as_ref().unwrap().tracks;
            assert_eq!((tracks.len(), &*tracks[1].name), (2, "My features"));
            assert_eq!(lane(&genie), ["enhancer", "second"]);
            // The search of the locus bar knows the names.
            go(&mut genie, "second");
            settle(&mut genie);
            let (_, viewport) = genie.session.as_ref().unwrap().view(0);
            assert!(viewport.visible().len() < 900, "{viewport:?}");
        }

        #[test]
        fn the_open_card_changes_a_feature() {
            let mut genie = with_features();
            let id = draw(&mut genie, "tx");
            let track = own_track(&genie).id;
            let _ = genie.update(Message::TrackClicked(track, 0, over(200.0, 5.0)));
            assert!(has_id(&genie, "own-name") && has_id(&genie, "own-parts"));
            assert!(!shows(&genie, "Copy to My features"));
            change(&mut genie, Owning::Kind(id, "mRNA".to_owned()));
            for message in click_id(&genie, "own-strand-1") {
                let _ = genie.update(message);
            }
            let typed = |text: &str, which| Owning::Ranges(id, which, text.to_owned());
            change(&mut genie, typed("101-150, 201-400", Ranges::Parts));
            change(&mut genie, typed("121-250", Ranges::Coding));
            let region = Region::between;
            let wanted = Model {
                kind: "mRNA".to_owned(),
                strand: Strand::Reverse,
                parts: vec![region(100, 150), region(200, 400)],
                coding: Some(region(120, 250)),
            };
            assert_eq!(model(&genie), wanted);
            assert_eq!(features(&genie)[0].span, region(100, 400));
            let Some(Detail::Feature(feature)) = genie.pinned.as_ref().map(|card| &card.detail)
            else {
                panic!("The card closed.");
            };
            assert_eq!(feature.blocks(), [region(100, 150), region(200, 400)]);
            assert!(shows(&genie, "300 bp \u{b7} reverse strand \u{b7} 2 exons"));
            assert!(!shows(&genie, "Coding 121-250"));
            // A text that is not ready changes nothing. It stays in the field, with a hint.
            change(&mut genie, typed("101-150, 201-", Ranges::Parts));
            assert!(shows(&genie, "Write ranges such as 101-200, 301-450."));
            change(&mut genie, typed("900-950", Ranges::Coding));
            assert_eq!(model(&genie), wanted);
            change(&mut genie, typed("", Ranges::Coding));
            assert_eq!(model(&genie).coding, None);
            for message in click_id(&genie, "own-remove") {
                let _ = genie.update(message);
            }
            assert!(genie.pinned.is_none() && features(&genie).is_empty());
            assert!(shows(&genie, HINT));
        }

        #[test]
        fn a_card_copies_its_feature() {
            let mut genie = with_features();
            let _ = genie.update(Message::TrackClicked(0, 0, over(15.0, 5.0)));
            press(&mut genie, "Copy to My features");
            let copy = &features(&genie)[0];
            assert_eq!((&*copy.name, copy.span), ("BRCA1", Region::between(10, 20)));
            assert_eq!(model(&genie).strand, Strand::Reverse);
            assert_eq!(lane(&genie), ["BRCA1"]);
            // The card of the copy is open, with its fields.
            let track = own_track(&genie).id;
            assert_eq!(genie.pinned.as_ref().unwrap().track, track);
            assert!(has_id(&genie, "own-name"));
        }

        #[test]
        fn undo_takes_back_own_features() {
            let mut genie = with_features();
            let id = draw(&mut genie, "a");
            for name in ["ab", "abc"] {
                change(&mut genie, Owning::Name(id, name.to_owned()));
            }
            let undo = |genie: &mut Genie| {
                let _ = genie.update(Message::Command(Command::Undo));
            };
            undo(&mut genie);
            assert_eq!(lane(&genie), ["a"]);
            let _ = genie.update(Message::Command(Command::Redo));
            assert_eq!(lane(&genie), ["abc"]);
            for _ in 0..3 {
                undo(&mut genie);
            }
            assert_eq!(genie.session.as_ref().unwrap().tracks.len(), 1);
            assert_eq!(features(&genie), []);
        }

        #[test]
        fn sessions_and_files_keep_own_features() {
            let mut genie = with_features();
            let id = draw(&mut genie, "tx");
            let parts = "101-150, 201-300".to_owned();
            change(&mut genie, Owning::Ranges(id, Ranges::Parts, parts));
            let note = Regions::Note(id, "from a paper".to_owned());
            let _ = genie.update(Message::Regions(note));
            let saved = genie.saved().unwrap();
            let mut restored = Genie::default();
            let _ = restored.restore(saved.clone());
            let _ = restored.update(Message::Opened(Ok(reference())));
            assert_eq!(lane(&restored), ["tx"]);
            let (one, two) = (&features(&genie)[0], &features(&restored)[0]);
            assert_eq!((one.span, &one.note), (two.span, &two.note));
            assert_eq!(model(&genie), model(&restored));

            let session = genie.session.as_ref().unwrap();
            let track = own_track(&genie).id;
            let text = session.write_own(track, false).unwrap();
            let line =
                "\tgenie\ttranscript\t101\t300\t.\t.\t.\tID=feature1;Name=tx;Note=from a paper\n";
            assert!(
                text.contains(line) && text.contains("\texon\t201\t300\t"),
                "{text}"
            );
            let text = session.write_own(track, true).unwrap();
            assert!(
                text.contains("\t100\t300\ttx\t0\t.\t100\t100\t0\t2\t50,100,\t0,100,\n"),
                "{text}"
            );
        }

        #[test]
        fn the_panel_lists_own_features() {
            let mut genie = with_features();
            let id = draw(&mut genie, "near the gene");
            change(&mut genie, Owning::Kind(id, "enhancer".to_owned()));
            let _ = genie.update(Message::Label(Labeling::Done));
            let _ = genie.update(Message::Regions(Regions::Toggle));
            settle(&mut genie);
            assert!(shows(&genie, "near the gene") && shows(&genie, "enhancer, My features"));
            let _ = genie.update(Message::Regions(Regions::Find("silencer".to_owned())));
            assert!(!shows(&genie, "near the gene"));
            let _ = genie.update(Message::Regions(Regions::Find("ENHANCER".to_owned())));
            let _ = genie.update(Message::Regions(Regions::Choose(id)));
            assert!(has_id(&genie, "feature-name"));
            let _ = genie.update(Message::Regions(Regions::Paint(id, Some(Hue::ALL[1]))));
            assert!(own_track(&genie).source.has_colors());
            let _ = genie.update(Message::Regions(Regions::Remove));
            assert_eq!(features(&genie), []);
        }

        #[test]
        fn own_tracks_can_be_empty_or_hidden() {
            let mut genie = with_features();
            for name in ["My features", "My features 2"] {
                genie.popup = Some(Popup::AppMade);
                press(&mut genie, "New feature track");
                let tracks = &genie.session.as_ref().unwrap().tracks;
                assert_eq!(tracks.last().unwrap().name, name);
            }
            assert!(shows(&genie, HINT));
            genie.session.as_mut().unwrap().tracks[1].hidden = true;
            draw(&mut genie, "tx");
            assert!(!own_track(&genie).hidden);
            assert_eq!(lane(&genie), ["tx"]);
        }
    }
    mod notes {
        use std::sync::Arc;

        use genie_core::{Region, Span};
        use genie_render::scene::{Hue, Paint, Primitive};

        use super::{
            Genie, Message, Regions, add_reads, click_id, go, has_id, opened, over, read,
            reference, settle, shows, simulator, with_reads, with_variants,
        };
        use crate::app::Figuring;
        use crate::app::labels::Pane;
        use crate::app::notes::around;
        use crate::shortcuts::Command;

        /// Opens the card at a place of the first track.
        fn open(genie: &mut Genie, (x, y): (f32, f32)) {
            let _ = genie.update(Message::TrackClicked(0, 0, over(x, y)));
        }

        fn click(genie: &mut Genie, words: &str) {
            let mut ui = simulator(genie.view());
            ui.click(words).unwrap();
            for message in ui.into_messages() {
                let _ = genie.update(message);
            }
        }

        /// The ID of the note of the only read or the only variant.
        fn note(genie: &Genie) -> u64 {
            let mut marks = genie.session.as_ref().unwrap().marks.all().iter();
            marks.find(|mark| mark.place.track().is_some()).unwrap().id
        }

        fn typed(genie: &mut Genie, text: &str) {
            let text = Regions::Note(note(genie), text.to_owned());
            let _ = genie.update(Message::Regions(text));
        }

        /// Writes a note in the card at a place of the first track.
        fn write(genie: &mut Genie, at: (f32, f32), text: &str) {
            open(genie, at);
            assert!(!has_id(genie, "card-note"));
            click(genie, "Note");
            assert!(has_id(genie, "card-note"));
            typed(genie, text);
        }

        /// The dots of the notes of the first track, with their colors.
        fn dots(genie: &Genie) -> Vec<((f32, f32), Paint)> {
            let session = genie.session.as_ref().unwrap();
            let pane = Pane {
                track: session.tracks[0].id,
                panel: 0,
                height: 100.0,
            };
            let marks = session.note_marks(pane, false);
            let dot = |pair: &[Primitive]| match pair {
                [_, Primitive::Line { from, paint, .. }] => (*from, *paint),
                other => panic!("a dot has a ring: {other:?}"),
            };
            marks.chunks(2).map(dot).collect()
        }

        #[test]
        fn a_read_takes_a_note_in_its_card() {
            let mut genie = with_reads();
            write(&mut genie, (15.0, 5.0), "A paralog");
            let copied = genie.copy_text().unwrap();
            assert!(copied.ends_with("\nNote: A paralog"), "{copied}");
            let _ = genie.update(Message::CardClosed);
            let [(at, paint)] = dots(&genie)[..] else {
                panic!("one dot");
            };
            assert_eq!((at.0, paint), (10.0, Paint::Muted));
            // The reads are under their coverage. A click on the dot there opens the card again.
            let coverage = genie.session.as_ref().unwrap().drawing.reads.coverage;
            assert!(coverage > 10.0);
            open(&mut genie, (at.0, at.1 - coverage - 1.0));
            assert!(has_id(&genie, "card-note"));
            let _ = genie.update(Message::CardClosed);
            let _ = genie.update(Message::TrackHovered(0, 0, Some(over(15.0, 5.0))));
            assert!(shows(&genie, "Note: A paralog"));
        }

        /// An image packs the reads again for its view, and the dot goes with its read.
        #[test]
        fn the_dot_follows_its_read_to_another_row() {
            let mut genie = opened();
            add_reads(&mut genie, vec![read("read7", 10), read("read8", 20)]);
            write(&mut genie, (30.0, 14.0), "Second row");
            let session = genie.session.as_ref().unwrap();
            assert_eq!(session.marks.get(note(&genie)).unwrap().name, "read8");
            let height = |genie: &Genie, image| {
                let session = genie.session.as_ref().unwrap();
                let pane = Pane {
                    track: session.tracks[0].id,
                    panel: 0,
                    height: 100.0,
                };
                match session.note_marks(pane, image).first() {
                    Some(Primitive::Line { from, .. }) => from.1,
                    other => panic!("a dot: {other:?}"),
                }
            };
            let second = height(&genie, false);
            assert!((height(&genie, true) - second).abs() < 0.01);
            // Only the end of read8 stays in view, so it moves up to the first row of the image.
            go(&mut genie, "chr1:56-1000");
            settle(&mut genie);
            assert!((height(&genie, false) - second).abs() < 0.01);
            assert!(height(&genie, true) < second - 5.0);
        }

        #[test]
        fn a_variant_takes_a_note_and_a_color() {
            let mut genie = with_variants();
            write(&mut genie, (20.5, 5.0), "Check the parents");
            for message in click_id(&genie, "note-color-1") {
                let _ = genie.update(message);
            }
            let _ = genie.update(Message::CardClosed);
            let [(at, paint)] = dots(&genie)[..] else {
                panic!("one dot");
            };
            assert_eq!(paint, Paint::Hue(Hue::ALL[0]));
            open(&mut genie, at);
            assert!(has_id(&genie, "card-note"));
            // A note without a text has no dot.
            typed(&mut genie, "");
            assert_eq!(dots(&genie), []);
        }

        #[test]
        fn the_letters_of_a_note_are_one_step() {
            let mut genie = with_reads();
            write(&mut genie, (15.0, 5.0), "A");
            typed(&mut genie, "A p");
            typed(&mut genie, "A paralog");
            assert_eq!(dots(&genie).len(), 1);
            let _ = genie.update(Message::Command(Command::Undo));
            assert_eq!(dots(&genie), []);
            assert_eq!(genie.session.as_ref().unwrap().tracks.len(), 1);
            let _ = genie.update(Message::Command(Command::Redo));
            assert_eq!(dots(&genie).len(), 1);
        }

        /// A click on a note in the panel goes to its read and opens its field.
        #[test]
        fn the_panel_lists_the_notes() {
            let mut genie = with_reads();
            write(&mut genie, (15.0, 5.0), "A paralog");
            let _ = genie.update(Message::CardClosed);
            let _ = genie.update(Message::Command(Command::Regions));
            settle(&mut genie);
            assert!(shows(&genie, "read7") && shows(&genie, "A paralog"));
            assert!(!shows(&genie, "Notes"), "one kind needs no heading");
            let _ = genie.update(Message::Command(Command::AddRegion));
            assert!(shows(&genie, "Regions") && shows(&genie, "Notes"));
            let find = Regions::Find("paralog".to_owned());
            let _ = genie.update(Message::Regions(find));
            assert!(shows(&genie, "read7") && !shows(&genie, "Region 1"));

            go(&mut genie, "chr2");
            click(&mut genie, "read7");
            settle(&mut genie);
            let (contig, viewport) = genie.session.as_ref().unwrap().view(0);
            assert_eq!(contig, 0);
            assert!((0.0..1000.0).contains(&viewport.to_px(15.0)));
            assert!(has_id(&genie, &format!("note-{}", note(&genie))));
            // The chosen note stays without a text, so that somebody can write another one.
            let _ = genie.update(Message::Regions(Regions::Find(String::new())));
            typed(&mut genie, "");
            assert!(shows(&genie, "read7"));
            let _ = genie.update(Message::Regions(Regions::Remove));
            assert!(!shows(&genie, "read7") && shows(&genie, "Region 1"));
        }

        #[test]
        fn sessions_keep_the_notes_on_their_tracks() {
            let mut genie = with_reads();
            write(&mut genie, (15.0, 5.0), "A paralog");
            let saved = genie.saved().unwrap();
            assert_eq!(saved.notes.len(), 1);
            let mut restored = Genie::default();
            let _ = restored.restore(saved.clone());
            let _ = restored.update(Message::Opened(Ok(reference())));
            assert!(restored.session.as_ref().unwrap().marks.is_empty());
            let source = Arc::clone(&genie.session.as_ref().unwrap().tracks[0].source);
            let _ = restored.update(Message::TrackOpened(Ok(source)));
            assert_eq!(restored.saved().unwrap().notes, saved.notes);
            // The reads are not there yet, so the note has no place.
            assert_eq!(dots(&restored), []);
        }

        #[test]
        fn images_show_the_texts_of_the_notes() {
            let mut genie = with_reads();
            write(&mut genie, (15.0, 5.0), "A paralog");
            let svg = |genie: &Genie| genie.figure(genie.session.as_ref().unwrap());
            assert!(svg(&genie).contains(">A paralog</text>"), "{}", svg(&genie));
            let _ = genie.update(Message::Figure(Figuring::Bands));
            assert!(!svg(&genie).contains("A paralog"));
        }

        #[test]
        fn the_zoom_stays_when_the_item_is_large_enough() {
            let site = Region::between(5_000, 5_001);
            assert_eq!(around(20_000, site), Span::Position(5_000));
            let close = Span::Region(Region::between(4_000, 6_001));
            assert_eq!(around(20_001, site), close);
            let read = Region::between(10_000, 20_000);
            assert_eq!(around(1_000_000, read), Span::Position(15_000));
            let close = Span::Region(Region::between(0, 30_000));
            assert_eq!(around(9_999, read), close);
        }
    }

    /// The labels on tracks, with their bar.
    mod labels {
        use std::sync::Arc;

        use genie_core::{Form, Mark, Place};
        use genie_render::labels::Part;
        use genie_render::scene::Hue;
        use iced::Point;

        use super::{
            AtomicBool, Genie, Message, Preparation, Regions, bounds, drag, go, has_id, prepare,
            preparing_genie, preparing_id, reference, settle, shows, simulator, source,
            with_features,
        };
        use crate::app::Figuring;
        use crate::app::labels::{Labeling, Pane, Tool};
        use crate::board::Touch;
        use crate::saved::{SavedLabel, SavedTrack};
        use crate::shortcuts::Command;
        use crate::track::Change;

        /// The first track in the first panel, with 100 pixels of data.
        fn pane(genie: &Genie) -> Pane {
            Pane {
                track: genie.session.as_ref().unwrap().tracks[0].id,
                panel: 0,
                height: 100.0,
            }
        }

        fn send(genie: &mut Genie, actions: impl IntoIterator<Item = Labeling>) {
            for action in actions {
                let _ = genie.update(Message::Label(action));
            }
        }

        /// What the pointer does on the labels of the first track.
        fn touch(genie: &mut Genie, touches: &[Touch]) {
            let pane = pane(genie);
            send(
                genie,
                touches.iter().map(|touch| Labeling::Touch(pane, *touch)),
            );
        }

        /// Adds a label with a click at a place of the first track.
        fn add(genie: &mut Genie, tool: Tool, at: (f32, f32)) {
            send(genie, [Labeling::Tool(tool)]);
            touch(genie, &[Touch::Add(at), Touch::Drop]);
        }

        /// The text and the span of an annotation. A label also has its top and its form.
        type Added = (String, (u64, u64), Option<(f32, Form)>);

        fn added(genie: &Genie) -> Vec<Added> {
            let marks = genie.session.as_ref().unwrap().marks.all().iter();
            let added = marks.map(|mark| {
                let place = match mark.place {
                    Place::Label { top, form, .. } => Some((top, form)),
                    _ => None,
                };
                let span = (mark.span.start(), mark.span.end());
                (mark.name.clone(), span, place)
            });
            added.collect()
        }

        fn hue(genie: &Genie) -> Option<Hue> {
            genie.session.as_ref().unwrap().marks.all()[0].hue
        }

        #[test]
        fn a_tool_puts_a_label_on_a_track() {
            let mut genie = with_features();
            send(&mut genie, [Labeling::Toggle]);
            assert!(shows(&genie, "Take a tool, or click a label to change it."));
            send(&mut genie, [Labeling::Tool(Tool::Arrow)]);
            assert!(shows(&genie, "Drag from the tip of the arrow to its text."));
            let drag = [
                Touch::Add((100.0, 40.0)),
                Touch::Drag((130.0, 30.0)),
                Touch::Drag((140.0, 20.0)),
                Touch::Drop,
            ];
            touch(&mut genie, &drag);
            let form = Form::Arrow {
                right: 40.0,
                down: -20.0,
            };
            let arrow = |text: &str| vec![(text.to_owned(), (100, 101), Some((40.0, form)))];
            assert_eq!(added(&genie), arrow("Label"));
            // The tool is away, and the bar has the text of the new label.
            assert!(has_id(&genie, "label-text"));
            touch(&mut genie, &[Touch::Add((300.0, 40.0))]);
            assert_eq!(added(&genie).len(), 1);

            let id = genie.session.as_ref().unwrap().marks.all()[0].id;
            touch(&mut genie, &[Touch::Open(id)]);
            let typed = |text: &str| Labeling::Text(text.to_owned());
            send(&mut genie, [typed("P"), typed("Peak")]);
            send(&mut genie, [Labeling::Paint(Some(Hue::Green))]);
            assert_eq!(added(&genie), arrow("Peak"));
            assert_eq!(hue(&genie), Some(Hue::Green));

            // The color, the typing and the drag are one step each.
            let _ = genie.update(Message::Command(Command::Undo));
            assert_eq!(hue(&genie), None);
            let _ = genie.update(Message::Command(Command::Undo));
            assert_eq!(added(&genie), arrow("Label"));
            let _ = genie.update(Message::Command(Command::Undo));
            assert_eq!(added(&genie), []);
            assert!(!has_id(&genie, "label-text"));
        }

        /// A click gives a label its first size. A click on the label then does not move it.
        #[test]
        fn the_pointer_moves_a_label() {
            let mut genie = with_features();
            add(&mut genie, Tool::Bracket, (200.0, 50.0));
            let bracket = |span, top| vec![("Label".to_owned(), span, Some((top, Form::Bracket)))];
            assert_eq!(added(&genie), bracket((170, 231), 50.0));
            let id = genie.session.as_ref().unwrap().marks.all()[0].id;
            let take = Touch::Take(id, Part::Whole, (200.0, 50.0));
            touch(&mut genie, &[take, Touch::Drag((201.0, 51.0)), Touch::Drop]);
            assert_eq!(added(&genie), bracket((170, 231), 50.0));
            touch(&mut genie, &[take, Touch::Drag((300.0, 40.0)), Touch::Drop]);
            assert_eq!(added(&genie), bracket((270, 331), 40.0));
            assert!(has_id(&genie, "label-text"));
            touch(&mut genie, &[Touch::Leave]);
            assert!(!has_id(&genie, "label-text"));
            touch(&mut genie, &[Touch::Open(id)]);
            send(&mut genie, [Labeling::Remove]);
            assert_eq!(added(&genie), []);
        }

        #[test]
        fn the_menu_of_a_track_adds_a_label_at_its_place() {
            let mut genie = with_features();
            touch(&mut genie, &[Touch::Aim((300.0, 30.0))]);
            let track = pane(&genie).track;
            let _ = genie.update(Message::TrackMenu(track, Point::new(300.0, 200.0)));
            assert!(shows(&genie, "Add a label here…"));
            send(&mut genie, [Labeling::Here(Tool::Text)]);
            assert!(!shows(&genie, "Add a label here…"));
            let text = ("Label".to_owned(), (300, 301), Some((30.0, Form::Text)));
            assert_eq!(added(&genie), [text]);
            assert!(has_id(&genie, "label-text"));
        }

        /// A text without words shows nothing, so it does not stay in the list.
        #[test]
        fn a_text_without_words_goes_away() {
            let mut genie = with_features();
            add(&mut genie, Tool::Text, (300.0, 30.0));
            send(&mut genie, [Labeling::Text(String::new()), Labeling::Done]);
            assert_eq!(added(&genie), []);
        }

        #[test]
        fn a_tool_makes_a_region_in_its_color() {
            let mut genie = with_features();
            send(
                &mut genie,
                [
                    Labeling::Paint(Some(Hue::Orange)),
                    Labeling::Tool(Tool::Region),
                ],
            );
            let drag = [
                Touch::Add((100.0, 40.0)),
                Touch::Drag((200.0, 10.0)),
                Touch::Drop,
            ];
            touch(&mut genie, &drag);
            let (_, span, place) = added(&genie).remove(0);
            assert_eq!((span, place), ((100, 201), None));
            assert_eq!(hue(&genie), Some(Hue::Orange));
        }

        /// The first region of a view adds its band over the tracks. The pointer keeps its hold.
        #[test]
        fn a_drag_on_a_track_makes_the_first_region_of_a_view() {
            for tool in [Tool::Region, Tool::Feature, Tool::Bracket] {
                let mut genie = with_features();
                send(&mut genie, [Labeling::Tool(tool)]);
                let lane = format!("lane-{}", pane(&genie).track);
                let lane = bounds(&genie, &lane);
                let from = Point::new(lane.x + 200.0, lane.center_y());
                drag(&mut genie, (from, Point::new(from.x + 300.0, from.y)));
                let viewport = genie.session.as_ref().unwrap().viewport;
                let base = |x: f32| viewport.to_bp(f64::from(x - lane.x)) as u64;
                let (_, span, _) = added(&genie).remove(0);
                assert_eq!(span, (base(from.x), base(from.x + 300.0) + 1), "{tool:?}");
            }
        }

        #[test]
        fn a_closed_track_takes_its_labels_along() {
            let mut genie = with_features();
            add(&mut genie, Tool::Text, (300.0, 30.0));
            let track = pane(&genie).track;
            let _ = genie.update(Message::TrackChanged(track, Change::Remove));
            assert_eq!(added(&genie), []);
            let _ = genie.update(Message::Command(Command::Undo));
            assert_eq!(added(&genie).len(), 1);
        }

        #[test]
        fn escape_puts_the_tool_away_and_then_the_bar() {
            let mut genie = with_features();
            let _ = genie.update(Message::Command(Command::Annotate));
            send(&mut genie, [Labeling::Tool(Tool::Text)]);
            let _ = genie.update(Message::Command(Command::Dismiss));
            assert!(shows(&genie, "Take a tool, or click a label to change it."));
            let _ = genie.update(Message::Command(Command::Dismiss));
            assert!(!has_id(&genie, "label-bar"));
        }

        /// The names of the files of the tracks that have the labels.
        fn owners(genie: &Genie) -> Vec<String> {
            let session = genie.session.as_ref().unwrap();
            let owner = |mark: &Mark| {
                let Place::Label { track, .. } = mark.place else {
                    return None;
                };
                let track = session.tracks.iter().find(|other| other.id == track)?;
                Some(track.source.name.clone())
            };
            session.marks.all().iter().filter_map(owner).collect()
        }

        /// The tracks can open in a different order than in the session.
        #[test]
        fn sessions_keep_the_labels_on_their_tracks() {
            let mut genie = with_features();
            let _ = genie.update(Message::TrackOpened(Ok(source("other.gff3.gz"))));
            add(&mut genie, Tool::Bracket, (200.0, 50.0));
            let other = Pane {
                track: genie.session.as_ref().unwrap().tracks[1].id,
                ..pane(&genie)
            };
            let drag = [
                Touch::Add((100.0, 40.0)),
                Touch::Drag((140.0, 20.0)),
                Touch::Drop,
            ];
            send(&mut genie, [Labeling::Tool(Tool::Arrow)]);
            send(&mut genie, drag.map(|touch| Labeling::Touch(other, touch)));
            send(&mut genie, [Labeling::Paint(Some(Hue::Orange))]);
            let labels = added(&genie);
            assert_eq!(labels.len(), 2);
            assert_eq!(owners(&genie)[0], "other.gff3.gz");

            let mut restored = Genie::default();
            let _ = restored.restore(genie.saved().unwrap());
            let _ = restored.update(Message::Opened(Ok(reference())));
            assert_eq!(added(&restored), []);
            for track in genie.session.as_ref().unwrap().tracks.iter().rev() {
                let _ = restored.update(Message::TrackOpened(Ok(Arc::clone(&track.source))));
            }
            assert_eq!(added(&restored), labels);
            assert_eq!(owners(&restored), owners(&genie));
            assert_eq!(hue(&restored), Some(Hue::Orange));
        }

        /// A session that genie saves before the index of a track is ready keeps the labels too.
        #[test]
        fn labels_wait_for_a_track_that_genie_prepares() {
            let (mut genie, _scratch, work) = preparing_genie("app-prepare-labels");
            let location = work.location.clone();
            let cache = genie.cache.clone().unwrap();
            let prepared = prepare::run(&work, &cache, &mut |_, _| {}, &AtomicBool::new(false));
            let label = SavedLabel {
                track: 0,
                locus: "chr1:101-200".to_owned(),
                text: "Peak".to_owned(),
                hue: None,
                top: 20.0,
                form: Form::Bracket,
            };
            let mut saved = genie.saved().unwrap();
            saved.tracks = vec![SavedTrack::plain(location.clone())];
            saved.labels = vec![label.clone()];
            genie.restoring = Some(saved);
            genie.waiting = 1;
            genie.resume();
            let _ = genie.update(Message::Prepare(work));
            assert_eq!(added(&genie), []);
            let kept = std::slice::from_ref(&label);
            assert_eq!(genie.saved().unwrap().labels, kept);

            let id = preparing_id(&genie);
            let source = crate::track::open_with(location, Some(prepared.unwrap())).map(Arc::new);
            let _ = genie.update(Message::Preparing(id, Preparation::Opened(source)));
            assert_eq!(added(&genie).len(), 1);
            assert_eq!(genie.saved().unwrap().labels, kept);
        }

        #[test]
        fn images_show_the_labels() {
            let mut genie = with_features();
            add(&mut genie, Tool::Text, (300.0, 30.0));
            send(&mut genie, [Labeling::Text("Peak".to_owned())]);
            let svg = |genie: &Genie| genie.figure(genie.session.as_ref().unwrap());
            assert!(svg(&genie).contains(">Peak</text>"), "{}", svg(&genie));
            let _ = genie.update(Message::Figure(Figuring::Bands));
            assert!(!svg(&genie).contains("Peak"));
        }

        /// A click on a label in the panel goes to it and opens it in the bar.
        #[test]
        fn the_panel_lists_the_labels() {
            let mut genie = with_features();
            add(&mut genie, Tool::Text, (300.0, 30.0));
            let peak = Labeling::Text("Peak".to_owned());
            send(&mut genie, [peak, Labeling::Done, Labeling::Toggle]);
            assert!(!has_id(&genie, "label-bar"));
            let _ = genie.update(Message::Command(Command::Regions));
            settle(&mut genie);
            assert!(shows(&genie, "Peak") && !shows(&genie, "Labels"));
            let _ = genie.update(Message::Command(Command::AddRegion));
            assert!(shows(&genie, "Regions") && shows(&genie, "Labels"));
            go(&mut genie, "chr2");
            let mut ui = simulator(genie.view());
            ui.click("Peak").unwrap();
            for message in ui.into_messages() {
                let _ = genie.update(message);
            }
            settle(&mut genie);
            let session = genie.session.as_ref().unwrap();
            let (contig, viewport) = session.view(0);
            assert_eq!(contig, 0);
            assert!((0.0..1000.0).contains(&viewport.to_px(300.0)));
            assert!(has_id(&genie, "label-text"));

            // The panel has one choice, which is the label and then the region.
            let region = session.marks.ranges().next().unwrap().id;
            assert_eq!(genie.sidebar.as_ref().unwrap().chosen, None);
            let _ = genie.update(Message::Regions(Regions::Choose(region)));
            assert!(!has_id(&genie, "label-text"));
            assert_eq!(genie.sidebar.as_ref().unwrap().chosen, Some(region));
        }
    }

    #[test]
    fn the_panel_finds_annotations_by_their_words() {
        let mut genie = with_regions();
        let id = marks(&genie)[1].id;
        let note = Regions::Note(id, "See Figure 2".to_owned());
        let _ = genie.update(Message::Regions(note));
        let mut find = |words: &str| {
            let _ = genie.update(Message::Regions(Regions::Find(words.to_owned())));
            (shows(&genie, "Open"), shows(&genie, "Closed"))
        };
        assert_eq!(find(""), (true, true));
        assert_eq!(find("op"), (true, false));
        assert_eq!(find("figure closed"), (false, true));
        assert_eq!(find("chr1:101"), (true, false));
        assert_eq!(find("nothing"), (false, false));
        assert!(shows(&genie, "No annotation has these words."));
        let _ = genie.update(Message::Command(Command::AddRegion));
        settle(&mut genie);
        assert!(shows(&genie, "Open") && shows(&genie, "Region 1"));
    }

    /// A file with colors gives the regions the nearest colors of genie, and an export keeps them.
    #[test]
    fn regions_keep_their_colors_in_bed_files() {
        let scratch = Scratch::new("region-colors");
        let text = "chr1\t100\t200\tOpen\t0\t.\t100\t200\t255,0,0\nchr1\t400\t500\tClosed\n";
        let entries = super::regions::read(&scratch.file("colors.bed", text)).unwrap();
        let mut genie = opened();
        let _ = genie.update(Message::Regions(Regions::Imported(Ok(entries))));
        let hues: Vec<Option<Hue>> = marks(&genie).iter().map(|mark| mark.hue).collect();
        assert_eq!(hues, [Some(Hue::Vermillion), None]);
        let path = scratch.file("out.bed", "");
        let _ = genie.update(Message::Regions(Regions::ExportPicked(Some(path.clone()))));
        assert_eq!(
            std::fs::read_to_string(&path).unwrap(),
            "chr1\t100\t200\tOpen\t0\t.\t100\t200\t213,94,0\n\
             chr1\t400\t500\tClosed\t0\t.\t400\t500\t0\n"
        );
        let again = super::regions::read(&path).unwrap();
        let mut genie = opened();
        let _ = genie.update(Message::Regions(Regions::Imported(Ok(again))));
        let hues: Vec<Option<Hue>> = marks(&genie).iter().map(|mark| mark.hue).collect();
        assert_eq!(hues, [Some(Hue::Vermillion), None]);
    }

    #[test]
    fn imported_regions_join_the_list() {
        let mut genie = opened();
        let entries = vec![
            bed_entry("promoter", "chr1", 10, 20),
            bed_entry("", "2", 5, 9),
            bed_entry("lost", "chr9", 0, 5),
            bed_entry("past the end", "chr1", 2_000, 3_000),
        ];
        let _ = genie.update(Message::Regions(Regions::Imported(Ok(entries))));
        settle(&mut genie);
        let found: Vec<(String, usize, Region)> = marks(&genie)
            .into_iter()
            .map(|mark| (mark.name, mark.contig, mark.span))
            .collect();
        assert_eq!(
            found,
            [
                ("promoter".to_owned(), 0, Region::between(10, 20)),
                ("Region 1".to_owned(), 1, Region::between(5, 9)),
            ]
        );
        assert!(genie.sidebar.is_some());
        let notice = "Imported 2 regions. 2 regions are not on a contig of the reference.";
        assert!(shows(&genie, notice));
        let _ = genie.update(Message::Regions(Regions::Imported(Err("bad".to_owned()))));
        assert!(shows(&genie, "bad"));
    }

    #[test]
    fn exported_regions_are_bed() {
        let scratch = crate::scratch::Scratch::new("regions");
        let marker = scratch.file("marker", "");
        let mut genie = opened();
        go(&mut genie, "chr2:51-150");
        let _ = genie.update(Message::Command(Command::AddRegion));
        go(&mut genie, "chr1:101-200");
        let _ = genie.update(Message::Command(Command::AddRegion));
        settle(&mut genie);
        let path = marker.with_file_name("mine");
        let _ = genie.update(Message::Regions(Regions::ExportPicked(Some(path.clone()))));
        let saved = std::fs::read_to_string(path.with_file_name("mine.bed")).unwrap();
        assert_eq!(saved, "chr1\t100\t200\tRegion 2\nchr2\t50\t150\tRegion 1\n");
        assert!(shows(&genie, "Saved mine.bed."));
    }

    #[test]
    fn region_files_are_read_as_bed() {
        let scratch = crate::scratch::Scratch::new("region-files");
        let good = scratch.file("good.bed", "chr1\t10\t20\tA\n");
        let entries = super::regions::read(&good).unwrap();
        assert_eq!(entries, [bed_entry("A", "chr1", 10, 20)]);
        let bad = scratch.file("bad.bed", "chr1\tx\t20\n");
        let error = super::regions::read(&bad).unwrap_err();
        assert!(
            error.starts_with("The file bad.bed is not valid."),
            "{error}"
        );
    }

    #[test]
    fn shift_drags_on_the_ruler_add_a_region() {
        let mut genie = opened();
        let _ = genie.update(Message::Modifiers(iced::keyboard::Modifiers::SHIFT));
        let _ = genie.update(Message::Ruler(0, Sweep::Pressed(0.1)));
        let _ = genie.update(Message::Ruler(0, Sweep::Dragged(0.3)));
        let _ = genie.update(Message::Ruler(0, Sweep::Released));
        settle(&mut genie);
        let added = marks(&genie);
        assert_eq!(added.len(), 1);
        assert_eq!(added[0].span, Region::between(100, 300));
        assert_eq!(chosen(&genie), Some(added[0].id));
        assert!(shows(&genie, "chr1:1-1,000"));
        let _ = genie.update(Message::Modifiers(iced::keyboard::Modifiers::empty()));
        let _ = genie.update(Message::Ruler(0, Sweep::Pressed(0.1)));
        let _ = genie.update(Message::Ruler(0, Sweep::Dragged(0.3)));
        let _ = genie.update(Message::Ruler(0, Sweep::Released));
        settle(&mut genie);
        assert_eq!(marks(&genie).len(), 1);
        assert!(shows(&genie, "chr1:101-300"));
    }

    #[test]
    fn region_bands_sit_under_the_ruler_and_fit_on_a_click() {
        let mut genie = opened();
        go(&mut genie, "chr1:101-200");
        let _ = genie.update(Message::Command(Command::AddRegion));
        let _ = genie.update(Message::Regions(Regions::Toggle));
        go(&mut genie, "chr1:1-1000");
        settle(&mut genie);
        let id = marks(&genie)[0].id;
        let band = || iced_test::selector::id(format!("band-{id}"));
        let mut ui = simulator(genie.view());
        let bounds = ui.find(band()).unwrap().bounds();
        assert!((bounds.x - 100.0).abs() < 0.5 && (bounds.width - 100.0).abs() < 0.5);
        assert!((bounds.height - 6.0).abs() < 0.5);
        ui.click(band()).unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(messages.contains(&Message::Regions(Regions::Choose(id))));
        go(&mut genie, "chr2");
        settle(&mut genie);
        assert!(simulator(genie.view()).find(band()).is_err());
    }

    #[test]
    fn the_sidebar_slides_in_and_out() {
        let later = |genie: &Genie| Message::Frame(genie.now + Duration::from_secs(1));
        let mut genie = opened();
        let _ = genie.update(Message::Regions(Regions::Toggle));
        assert!(genie.is_animating());
        assert!(genie.sidebar_width() < 1.0);
        let _ = genie.update(later(&genie));
        assert!(!genie.is_animating());
        assert!((genie.sidebar_width() - 220.0).abs() < 0.01);
        let _ = genie.update(Message::Regions(Regions::Toggle));
        assert!(genie.sidebar.is_none());
        assert!(genie.sidebar_width() > 219.0);
        let _ = genie.update(later(&genie));
        assert!(genie.sidebar_width() < 0.01);
        genie.settings.motion = false;
        let _ = genie.update(Message::Regions(Regions::Toggle));
        assert!(!genie.is_animating());
        assert!((genie.sidebar_width() - 220.0).abs() < 0.01);
    }

    #[test]
    fn an_empty_region_list_says_how_to_add_regions() {
        let mut genie = opened();
        let _ = genie.update(Message::Regions(Regions::Toggle));
        settle(&mut genie);
        let keys = genie.settings.keys.hint(Command::AddRegion);
        assert!(shows(
            &genie,
            &format!("Push {keys} to add the view to the regions.")
        ));
        prefer(&mut genie, "key-add-region", "");
        let words = "Hold Shift and drag on the ruler to add a region.";
        assert!(shows(&genie, words));
    }

    #[test]
    fn the_address_field_opens_urls() {
        let mut genie = Genie::default();
        let _ = genie.update(Message::Command(Command::OpenUrl));
        assert!(shows(
            &genie,
            "Open a file from the web, or an NCBI assembly by its accession"
        ));
        let text = "http://127.0.0.1:9/data/hg38.2bit".to_owned();
        let _ = genie.update(Message::Address(Address::Edit(text)));
        let _ = genie.update(Message::Address(Address::Submit));
        assert_eq!(genie.address, None);
        assert!(is_opening(&genie, "hg38.2bit"));
    }

    #[test]
    fn bad_addresses_stay_with_an_error() {
        let mut genie = Genie::default();
        let _ = genie.update(Message::Command(Command::OpenUrl));
        let text = "data/genes.bed".to_owned();
        let _ = genie.update(Message::Address(Address::Edit(text)));
        let _ = genie.update(Message::Address(Address::Submit));
        let error = "The address data/genes.bed does not start with https://, http://, s3://, gs:// or htsget://.";
        assert!(shows(&genie, error));
        let _ = genie.update(Message::Command(Command::Dismiss));
        assert_eq!(genie.address, None);
        let _ = genie.update(Message::Command(Command::OpenUrl));
        let _ = genie.update(Message::MenuDismissed);
        assert_eq!(genie.address, None);
    }

    #[test]
    fn mouse_side_buttons_step_through_history() {
        let press = |button| iced::Event::Mouse(iced::mouse::Event::ButtonPressed(button));
        assert_eq!(
            mouse_button(&press(iced::mouse::Button::Back)),
            Some(Message::Command(Command::Back))
        );
        assert_eq!(
            mouse_button(&press(iced::mouse::Button::Forward)),
            Some(Message::Command(Command::Forward))
        );
        assert_eq!(mouse_button(&press(iced::mouse::Button::Left)), None);
    }

    #[test]
    fn submitting_another_contig_switches_to_it() {
        let mut genie = opened();
        go(&mut genie, "2");
        assert!(shows(&genie, "chr2:1-500"));
    }

    #[test]
    fn bad_loci_keep_the_draft_and_explain() {
        let mut genie = opened();
        go(&mut genie, "chr9:1-10");
        assert!(shows(&genie, "chr9:1-10"));
        assert!(shows(&genie, "The assembly has no contig \"chr9\"."));
    }

    #[test]
    fn arrow_keys_pan_a_quarter_view() {
        let mut genie = opened();
        let _ = genie.update(Message::Zoom(0, 2.0, 0.0));
        let _ = genie.update(Message::Command(Command::Pan(-0.25)));
        settle(&mut genie);
        assert!(shows(&genie, "chr1:126-625"));
    }

    #[test]
    fn plus_zooms_in_around_the_center() {
        let mut genie = opened();
        let _ = genie.update(Message::Command(Command::Zoom(2.0)));
        settle(&mut genie);
        assert!(shows(&genie, "chr1:251-750"));
    }

    #[test]
    fn without_motion_keys_jump_at_once() {
        let mut genie = opened();
        genie.settings.motion = false;
        let _ = genie.update(Message::Command(Command::Zoom(2.0)));
        assert!(genie.session.as_ref().unwrap().transition.is_none());
        assert!(shows(&genie, "chr1:251-750"));
    }

    #[test]
    fn without_motion_jumps_land_at_once() {
        let mut genie = opened();
        genie.settings.motion = false;
        go(&mut genie, "chr1:101-200");
        assert!(!genie.is_animating());
        assert!(shows(&genie, "chr1:101-200"));
        let _ = genie.update(Message::Command(Command::Back));
        assert!(!genie.is_animating());
        assert!(shows(&genie, "chr1:1-1,000"));
    }

    #[test]
    fn a_new_reference_forgets_the_region_choice_and_jump_anchor() {
        let mut genie = opened();
        let _ = genie.update(Message::Command(Command::AddRegion));
        genie.anchor = genie.session.as_ref().map(|session| (session.visit(), 10));
        let _ = genie.update(Message::Opened(Ok(reference())));
        assert_eq!(chosen(&genie), None);
        assert_eq!(genie.anchor, None);
        assert_eq!(marks(&genie).len(), 0);
        assert!(genie.sidebar.is_some());
    }

    #[test]
    fn comfortable_density_pads_tracks() {
        let mut genie = opened();
        genie.settings.density = Density::Comfortable;
        let mut ui = simulator(genie.view());
        let bounds = ui.find(selector::id("sequence")).unwrap().bounds();
        assert!((bounds.height - 28.0).abs() < 0.5, "{}", bounds.height);
    }

    #[test]
    fn scale_factor_follows_the_setting() {
        let mut genie = Genie::default();
        assert!((genie.scale_factor() - 1.0).abs() < f32::EPSILON);
        genie.settings.scale = 125;
        assert!((genie.scale_factor() - 1.25).abs() < f32::EPSILON);
    }

    fn settle(genie: &mut Genie) {
        let later = genie.now.max(Instant::now()) + Duration::from_secs(1);
        let _ = genie.update(Message::Frame(later));
    }

    #[test]
    fn keyboard_zoom_starts_from_the_current_view() {
        let mut genie = opened();
        let _ = genie.update(Message::Command(Command::Zoom(2.0)));
        assert!(shows(&genie, "chr1:1-1,000"));
        assert!(genie.is_animating());
        settle(&mut genie);
        assert!(!genie.is_animating());
    }

    #[test]
    fn repeated_keys_build_on_the_destination() {
        let mut genie = opened();
        let _ = genie.update(Message::Command(Command::Zoom(2.0)));
        let _ = genie.update(Message::Command(Command::Zoom(2.0)));
        settle(&mut genie);
        assert!(shows(&genie, "chr1:376-625"));
    }

    #[test]
    fn dragging_cancels_a_running_transition() {
        let mut genie = opened();
        let _ = genie.update(Message::Zoom(0, 2.0, 0.0));
        let _ = genie.update(Message::Command(Command::Zoom(2.0)));
        let _ = genie.update(Message::Pan(0, -100.0));
        settle(&mut genie);
        assert!(shows(&genie, "chr1:51-550"));
    }

    #[test]
    fn key_presses_become_commands() {
        let press = keyboard::Event::KeyPressed {
            key: keyboard::Key::Named(Named::ArrowLeft),
            modified_key: keyboard::Key::Named(Named::ArrowLeft),
            physical_key: keyboard::key::Physical::Code(keyboard::key::Code::ArrowLeft),
            location: keyboard::Location::Standard,
            modifiers: keyboard::Modifiers::empty(),
            text: None,
            repeat: false,
        };
        let Some(Message::Pressed(press)) = shortcut(press) else {
            panic!("no press");
        };
        let mut genie = opened();
        go(&mut genie, "chr1:401-600");
        settle(&mut genie);
        let _ = genie.update(Message::Pressed(press));
        settle(&mut genie);
        assert!(shows(&genie, "chr1:351-550"));
        assert_eq!(
            shortcut(keyboard::Event::ModifiersChanged(
                keyboard::Modifiers::SHIFT
            )),
            Some(Message::Modifiers(keyboard::Modifiers::SHIFT))
        );
    }

    #[test]
    fn navigating_drops_an_unsubmitted_draft() {
        let mut genie = opened();
        let _ = genie.update(Message::LocusEdited("chr1:5".to_owned()));
        let _ = genie.update(Message::Zoom(0, 2.0, 0.0));
        assert!(shows(&genie, "chr1:1-500"));
    }

    #[test]
    fn opened_reference_shows_its_first_contig() {
        let mut genie = Genie::default();
        let _ = genie.update(Message::Opened(Ok(reference())));
        let mut ui = simulator(genie.view());
        assert!(ui.find("chr1:1-1,000").is_ok());
    }

    fn shows(genie: &Genie, text: &str) -> bool {
        simulator(genie.view()).find(text).is_ok()
    }

    #[test]
    fn zoom_and_pan_move_the_locus() {
        let mut genie = Genie::default();
        let _ = genie.update(Message::Opened(Ok(reference())));
        let _ = genie.update(Message::Zoom(0, 2.0, 0.0));
        assert!(shows(&genie, "chr1:1-500"));
        let _ = genie.update(Message::Pan(0, -100.0));
        assert!(shows(&genie, "chr1:51-550"));
    }

    #[test]
    fn resizing_keeps_the_scale() {
        let mut genie = Genie::default();
        let _ = genie.update(Message::Opened(Ok(reference())));
        let _ = genie.update(Message::Resized(500.0));
        assert!(shows(&genie, "chr1:1-500"));
    }

    /// Whether the bars of the browser show in the place of a reference that opens.
    pub(super) fn is_opening(genie: &Genie, name: &str) -> bool {
        let mut ui = simulator(genie.view());
        ui.find(selector::id("opening")).is_ok() && shows(genie, name)
    }

    /// The place and the size of a part of the window.
    pub(super) fn bounds_of(genie: &Genie, id: &'static str) -> iced::Rectangle {
        let mut ui = simulator(genie.view());
        ui.find(selector::id(id)).expect(id).bounds()
    }

    /// Whether the bars of data that loads show in a panel.
    pub(super) fn is_loading_in(genie: &Genie, panel: &'static str) -> bool {
        let panel = bounds_of(genie, panel);
        let mut ui = simulator(genie.view());
        let bars = iced::widget::Id::new(crate::skeleton::ID);
        ui.find(move |found: selector::Candidate<'_>| {
            let place = found.visible_bounds()?;
            let is_there = found.id() == Some(&bars) && panel.contains(place.center());
            is_there.then_some(())
        })
        .is_ok()
    }

    fn opened() -> Genie {
        let mut genie = Genie::default();
        let _ = genie.update(Message::Opened(Ok(reference())));
        genie
    }

    #[test]
    fn opening_requests_the_visible_tiles() {
        let mut genie = opened();
        assert_eq!(genie.tiles.request(0, Region::between(0, 1_000)), []);
    }

    #[test]
    fn loaded_tiles_feed_the_sequence() {
        let mut genie = opened();
        let tile = Key {
            contig: 0,
            index: 0,
        };
        let bases: Arc<[u8]> = Arc::from(vec![b'A'; 1_000]);
        let _ = genie.update(Message::TileLoaded(genie.generation, tile, Ok(bases)));
        assert_eq!(genie.tiles.chunks(0, Region::between(0, 10)).count(), 1);
    }

    #[test]
    fn tiles_from_an_older_reference_are_ignored() {
        let mut genie = opened();
        let tile = Key {
            contig: 0,
            index: 0,
        };
        let bases: Arc<[u8]> = Arc::from(vec![b'A'; 1_000]);
        let _ = genie.update(Message::TileLoaded(genie.generation - 1, tile, Ok(bases)));
        assert_eq!(genie.tiles.chunks(0, Region::between(0, 10)).count(), 0);
    }

    #[test]
    fn browser_shows_a_labelled_sequence_track() {
        let genie = opened();
        let mut ui = simulator(genie.view());
        let bounds = ui.find(selector::id("sequence")).unwrap().bounds();
        assert!((bounds.height - 20.0).abs() < f32::EPSILON);
        assert!(ui.find("Sequence").is_ok());
    }

    #[test]
    fn browser_stacks_a_thin_overview_and_ruler() {
        let mut genie = Genie::default();
        let _ = genie.update(Message::Opened(Ok(reference())));
        let mut ui = simulator(genie.view());
        for (id, height) in [("overview", 12.0), ("ruler", 20.0)] {
            let bounds = ui.find(selector::id(id)).unwrap().bounds();
            assert!((bounds.height - height).abs() < f32::EPSILON, "{id}");
        }
    }

    #[test]
    fn failed_open_shows_the_error() {
        let mut genie = Genie::default();
        let _ = genie.update(Message::Opened(Err(
            "Line 1: a field is missing.".to_owned()
        )));
        let mut ui = simulator(genie.view());
        assert!(ui.find("Line 1: a field is missing.").is_ok());
    }

    #[test]
    fn picking_no_file_keeps_the_welcome_view() {
        let mut genie = Genie::default();
        let _ = genie.update(Message::Picked(None));
        let mut ui = simulator(genie.view());
        assert!(ui.find("Open reference").is_ok());
    }

    #[test]
    fn dragging_the_overview_window_moves_the_view() {
        let mut genie = opened();
        let _ = genie.update(Message::Zoom(0, 4.0, 0.0));
        let _ = genie.update(Message::Overview(Sweep::Pressed(0.0625)));
        let _ = genie.update(Message::Overview(Sweep::Dragged(0.5)));
        let _ = genie.update(Message::Overview(Sweep::Released));
        assert!(shows(&genie, "chr1:438-688"));
    }

    #[test]
    fn pressing_the_overview_outside_the_window_centers_there() {
        let mut genie = opened();
        let _ = genie.update(Message::Zoom(0, 4.0, 0.0));
        let _ = genie.update(Message::Overview(Sweep::Pressed(0.75)));
        assert!(shows(&genie, "chr1:626-875"));
    }

    #[test]
    fn overview_drags_stop_at_release() {
        let mut genie = opened();
        let _ = genie.update(Message::Zoom(0, 4.0, 0.0));
        let _ = genie.update(Message::Overview(Sweep::Pressed(0.1)));
        let _ = genie.update(Message::Overview(Sweep::Released));
        let _ = genie.update(Message::Overview(Sweep::Dragged(0.9)));
        assert!(shows(&genie, "chr1:1-250"));
    }

    fn banded() -> Genie {
        let band = |start, end, name: &str| {
            (
                "chr1".to_owned(),
                Band {
                    span: Region::between(start, end),
                    name: name.to_owned(),
                    stain: Stain::Gneg,
                },
            )
        };
        let rows = [
            band(0, 500, "p11"),
            band(500, 1_000, "q11"),
            band(1_000, 1_000, ""),
        ];
        let banded = Arc::try_unwrap(reference()).unwrap().with_bands(&rows);
        let mut genie = Genie::default();
        let _ = genie.update(Message::Opened(Ok(Arc::new(banded))));
        genie
    }

    fn point_at_strip(genie: &mut Genie, local: f32, x: f32) -> Point {
        let at = Point::new(x, crate::chrome::BAR_HEIGHT + 6.0);
        let local = Point::new(local, 6.0);
        let _ = genie.update(Message::Strip(Some(Pointer { local, at })));
        at
    }

    #[test]
    fn hovering_the_overview_names_the_band() {
        let mut genie = banded();
        let width = genie.session.as_ref().unwrap().viewport.width() as f32;
        point_at_strip(&mut genie, width * 0.75, width * 0.75);
        assert_eq!(genie.band_tip().as_deref(), Some("1q11"));
        point_at_strip(&mut genie, width * 0.1, width * 0.1);
        assert_eq!(genie.band_tip().as_deref(), Some("1p11"));
        let _ = genie.update(Message::Strip(None));
        assert_eq!(genie.band_tip(), None);
        let _ = genie.update(Message::Opened(Ok(reference())));
        point_at_strip(&mut genie, width * 0.75, width * 0.75);
        assert_eq!(genie.band_tip(), None);
    }

    #[test]
    fn the_band_name_shows_under_the_strip_beside_the_pointer() {
        let mut genie = banded();
        let width = genie.session.as_ref().unwrap().viewport.width() as f32;
        let at = point_at_strip(&mut genie, width * 0.75, width * 0.75);
        {
            let mut ui = simulator(genie.view());
            let strip = ui.find(selector::id("overview")).unwrap().bounds();
            let name = ui.find("1q11").unwrap().bounds();
            assert!(name.y >= strip.y + strip.height, "{name:?} {strip:?}");
            assert!(name.x > at.x, "{name:?} {at:?}");
        }
        let _ = genie.update(Message::Strip(None));
        assert!(!shows(&genie, "1q11"));
    }

    #[test]
    fn near_the_right_edge_the_band_name_turns_left() {
        let mut genie = banded();
        let width = genie.session.as_ref().unwrap().viewport.width() as f32;
        let window = genie.window;
        let at = point_at_strip(&mut genie, width - 2.0, window.width - 4.0);
        let mut ui =
            iced_test::Simulator::with_size(iced::Settings::default(), window, genie.view());
        let name = ui.find("1q11").unwrap().bounds();
        assert!(name.x + name.width < at.x, "{name:?} {at:?}");
    }

    fn with_recent(entries: &[&str]) -> Genie {
        let mut genie = Genie::default();
        for entry in entries.iter().rev() {
            genie.recent.add(Location::parse(entry).unwrap().into());
        }
        genie
    }

    #[test]
    fn welcome_lists_recent_files_and_addresses() {
        let genie = with_recent(&[
            "/data/hg38.2bit",
            "/data/demo.fa",
            "https://example.org/data/remote.2bit",
        ]);
        let mut ui = simulator(genie.view());
        assert!(ui.find("hg38.2bit").is_ok());
        assert!(ui.find("demo.fa").is_ok());
        assert!(ui.find("remote.2bit").is_ok());
        assert!(ui.find("example.org").is_ok());
    }

    #[test]
    fn the_start_view_lists_genomes_to_open() {
        let genie = with_recent(&["/data/demo.fa"]);
        let mut ui = simulator(genie.view());
        assert!(ui.find("Open reference").is_ok());
        for text in [
            "Genomes",
            "Human",
            "GRCh38",
            "T2T-CHM13v2.0",
            "Zebrafish",
            "sacCer3",
        ] {
            assert!(ui.find(text).is_ok(), "{text}");
        }
        assert!(ui.find("demo.fa").is_ok());
        ui.click("hg38").unwrap();
        ui.click("T2T").unwrap();
        assert_eq!(
            ui.into_messages().collect::<Vec<_>>(),
            [
                Message::Genome("hg38".to_owned()),
                Message::Genome("hs1".to_owned())
            ]
        );
    }

    #[test]
    fn clicking_a_recent_entry_opens_it() {
        let address = "https://example.org/data/remote.2bit";
        let genie = with_recent(&["/data/hg38.2bit", address]);
        let mut ui = simulator(genie.view());
        ui.click("hg38.2bit").unwrap();
        ui.click("remote.2bit").unwrap();
        assert_eq!(
            ui.into_messages().collect::<Vec<_>>(),
            [
                Message::Reopen(Location::File(PathBuf::from("/data/hg38.2bit"))),
                Message::Reopen(Location::parse(address).unwrap()),
            ]
        );
    }

    #[test]
    fn picking_a_file_shows_that_it_is_opening() {
        let mut genie = Genie::default();
        let _ = genie.update(Message::Picked(Some(PathBuf::from("/data/ref.fa"))));
        assert!(is_opening(&genie, "ref.fa"));
    }

    #[test]
    fn dropping_a_file_opens_it() {
        let mut genie = Genie::default();
        let _ = genie.update(Message::FileHovered);
        let _ = genie.update(Message::FileDropped(PathBuf::from("/data/ref.fa")));
        assert!(is_opening(&genie, "ref.fa"));
        assert!(!shows(&genie, DROP_HINT));
    }

    #[test]
    fn hovering_a_file_shows_the_drop_hint() {
        let mut genie = opened();
        let _ = genie.update(Message::FileHovered);
        assert!(shows(&genie, DROP_HINT));
        let _ = genie.update(Message::FileHoverEnded);
        assert!(!shows(&genie, DROP_HINT));
    }

    #[test]
    fn window_events_become_messages() {
        let id = iced::window::Id::unique();
        let path = PathBuf::from("/data/ref.fa");
        assert_eq!(
            window_event((id, iced::window::Event::FileDropped(path.clone()))),
            Some(Message::FileDropped(path))
        );
        assert_eq!(
            window_event((id, iced::window::Event::FilesHoveredLeft)),
            Some(Message::FileHoverEnded)
        );
        let size = Size::new(900.0, 600.0);
        assert_eq!(
            window_event((id, iced::window::Event::Resized(size))),
            Some(Message::WindowResized(size))
        );
        assert_eq!(window_event((id, iced::window::Event::Focused)), None);
        assert_eq!(
            window_event((id, iced::window::Event::CloseRequested)),
            Some(Message::Window(crate::chrome::Action::Close))
        );
    }

    #[test]
    fn tracks_opened_after_a_restore_keep_their_moves() {
        let saved_track = |name: &str| crate::saved::SavedTrack {
            hue: Hue::Blue,
            ..crate::saved::SavedTrack::plain(PathBuf::from(format!("/data/{name}")).into())
        };
        let saved = crate::saved::Saved {
            reference: PathBuf::from("ref.fa").into(),
            sizes: None,
            genome: None,
            locus: None,
            reading: crate::reading::Reading::default(),
            tracks: vec![saved_track("a.bed.gz"), saved_track("b.bed.gz")],
            regions: Vec::new(),
            labels: Vec::new(),
            notes: Vec::new(),
            features: Vec::new(),
            hubs: Vec::new(),
            samples: None,
            figure: crate::export::Figure::default(),
        };
        let mut genie = Genie::default();
        let _ = genie.restore(saved);
        let _ = genie.update(Message::Opened(Ok(reference())));
        let _ = genie.update(Message::TrackOpened(Ok(source("b.bed.gz"))));
        let _ = genie.update(Message::TrackOpened(Ok(source("a.bed.gz"))));
        let names = |genie: &Genie| -> Vec<String> {
            let session = genie.session.as_ref().unwrap();
            session
                .tracks
                .iter()
                .map(|track| track.source.name.clone())
                .collect()
        };
        assert_eq!(names(&genie), ["a.bed.gz", "b.bed.gz"]);
        let b = genie.session.as_ref().unwrap().tracks[1].id;
        let _ = genie.update(Message::TrackChanged(b, Change::Up));
        let _ = genie.update(Message::TrackOpened(Ok(source("c.bed.gz"))));
        assert_eq!(names(&genie), ["b.bed.gz", "a.bed.gz", "c.bed.gz"]);
        assert!(genie.restoring.is_none());
    }

    /// A track whose drive is away stays in the session with its name, links and labels.
    /// Its lane opens it again or removes it.
    #[test]
    fn sessions_keep_the_tracks_that_do_not_open() {
        let file = |name: &str| source(name).location.clone();
        let mut saved = opened().saved().unwrap();
        saved.tracks = ["away.bed.gz", "a.bed.gz", "gone.bed.gz"]
            .map(|name| SavedTrack::plain(file(name)))
            .to_vec();
        saved.tracks[0].name = Some("Tumor".to_owned());
        saved.tracks[1].over = Some(0);
        saved.tracks[2].over = Some(1);
        saved.labels = vec![crate::saved::SavedLabel {
            track: 2,
            locus: "chr1:11-20".to_owned(),
            text: "a peak".to_owned(),
            hue: None,
            top: 0.0,
            form: genie_core::Form::Bracket,
        }];
        let mut genie = Genie::default();
        let _ = genie.restore(saved);
        let _ = genie.update(Message::Opened(Ok(reference())));
        let places = |genie: &Genie| -> Vec<usize> {
            let session = genie.session.as_ref().unwrap();
            session.not_open().map(|(at, _)| at).collect()
        };
        assert_eq!(places(&genie), [0, 1, 2]);
        assert!(
            !shows(&genie, "genie cannot open Tumor."),
            "it can still open"
        );
        let _ = genie.update(Message::TrackOpened(Err("The drive is away.".to_owned())));
        let _ = genie.update(Message::TrackOpened(Ok(source("a.bed.gz"))));
        let _ = genie.update(Message::TrackOpened(Err("The drive is away.".to_owned())));
        assert!(genie.restoring.is_none());
        assert_eq!(places(&genie), [0, 2]);
        assert!(shows(&genie, "genie cannot open Tumor."));
        assert!(shows(&genie, "genie cannot open gone.bed.gz."));

        let kept = genie.saved().unwrap();
        let tracks: Vec<_> = (kept.tracks.iter())
            .map(|track| (track.location.clone(), track.over))
            .collect();
        let wanted = [
            (file("a.bed.gz"), Some(1)),
            (file("away.bed.gz"), None),
            (file("gone.bed.gz"), Some(0)),
        ];
        assert_eq!(tracks, wanted);
        assert_eq!(kept.tracks[1].name.as_deref(), Some("Tumor"));
        assert_eq!((kept.labels.len(), kept.labels[0].track), (1, 2));

        let mut ui = simulator(genie.view());
        ui.click("Try again").unwrap();
        let retry = Message::Missing(0, Missed::Retry);
        assert!(ui.into_messages().any(|message| message == retry));
        let _ = genie.update(Message::Missing(0, Missed::Retry));
        assert!(genie.restoring.is_some() && !shows(&genie, "Try again"));
        let _ = genie.update(Message::TrackOpened(Ok(source("away.bed.gz"))));
        let names: Vec<_> = (genie.session.as_ref().unwrap().tracks.iter())
            .map(|track| track.name.clone())
            .collect();
        assert_eq!(names, ["Tumor", "a.bed.gz"]);
        assert_eq!(places(&genie), [2]);
        let _ = genie.update(Message::Missing(2, Missed::Remove));
        assert_eq!(places(&genie), [] as [usize; 0]);
        assert!(!shows(&genie, "Try again"));
        let kept = genie.saved().unwrap();
        assert_eq!((kept.tracks.len(), kept.labels.len()), (2, 0));
    }

    /// A file that somebody opens by hand gets the settings that the session has for it.
    #[test]
    fn a_track_that_did_not_open_keeps_its_settings_for_later() {
        let mut saved = opened().saved().unwrap();
        saved.tracks = vec![SavedTrack {
            hue: Hue::Orange,
            ..SavedTrack::plain(source("a.bed.gz").location.clone())
        }];
        let mut genie = Genie::default();
        let _ = genie.restore(saved);
        let _ = genie.update(Message::Opened(Ok(reference())));
        let _ = genie.update(Message::TrackOpened(Err("The drive is away.".to_owned())));
        let _ = genie.update(Message::TrackOpened(Ok(source("a.bed.gz"))));
        let session = genie.session.as_ref().unwrap();
        assert_eq!(session.tracks[0].hue, Hue::Orange);
        assert_eq!(session.not_open().count(), 0);
    }

    /// The settings of a session whose reference did not open do not go to the next files.
    #[test]
    fn a_reference_that_does_not_open_ends_the_session() {
        let saved = opened().saved().unwrap();
        let mut genie = Genie::default();
        let _ = genie.restore(saved);
        assert!(genie.restoring.is_some());
        let _ = genie.update(Message::Opened(Err("The file is gone.".to_owned())));
        assert!(genie.restoring.is_none());
    }

    #[test]
    fn sessions_keep_the_regions() {
        let mut genie = opened();
        go(&mut genie, "chr2:51-150");
        let _ = genie.update(Message::Command(Command::AddRegion));
        settle(&mut genie);
        let id = marks(&genie)[0].id;
        let _ = genie.update(Message::Regions(Regions::Paint(id, Some(Hue::Orange))));
        let note = Regions::Note(id, "a note".to_owned());
        let _ = genie.update(Message::Regions(note));
        let saved = genie.saved().unwrap();
        let region = crate::saved::SavedRegion {
            name: "Region 1".to_owned(),
            locus: "chr2:51-150".to_owned(),
            hue: Some(Hue::Orange),
            note: "a note".to_owned(),
        };
        assert_eq!(saved.regions, [region]);
        let mut restored = Genie::default();
        let _ = restored.restore(saved);
        let _ = restored.update(Message::Opened(Ok(reference())));
        let back: Vec<(String, usize, Region)> = marks(&restored)
            .into_iter()
            .map(|mark| (mark.name, mark.contig, mark.span))
            .collect();
        assert_eq!(back, [("Region 1".to_owned(), 1, Region::between(50, 150))]);
        let mark = &marks(&restored)[0];
        assert_eq!(
            (mark.hue, mark.note.as_str()),
            (Some(Hue::Orange), "a note")
        );
    }

    #[test]
    fn sessions_keep_every_panel() {
        let mut genie = opened();
        go(&mut genie, "chr1:101-200 chr2:51-150");
        let saved = genie.saved().unwrap();
        assert_eq!(saved.locus.as_deref(), Some("chr1:101-200 chr2:51-150"));
        let mut restored = Genie::default();
        let _ = restored.restore(saved);
        let _ = restored.update(Message::Opened(Ok(reference())));
        let session = restored.session.as_ref().unwrap();
        assert_eq!(session.locus(), "chr1:101-200 chr2:51-150");
        assert!((session.viewport.width() - 499.5).abs() < 0.01);
    }

    /// Without files, genie opens what the settings have for the start.
    #[test]
    fn the_start_follows_the_settings() {
        let mut genie = Genie::default();
        let _ = genie.start();
        assert!(matches!(genie.status, Status::Idle) && genie.pending.is_empty());
        prefer(&mut genie, "start", "session");
        let _ = genie.start();
        assert!(genie.restoring.is_none(), "there is no last session");
        let saved = opened().saved().unwrap();
        genie.last = Some(saved);
        let _ = genie.start();
        assert!(genie.restoring.is_some());
        let mut genie = Genie::default();
        prefer(&mut genie, "start", "genome");
        prefer(&mut genie, "start-genome", "sacCer3");
        let _ = genie.start();
        assert!(is_opening(&genie, "sacCer3"));
    }

    #[test]
    fn welcome_offers_to_restore_the_last_session() {
        let last = crate::saved::Saved {
            reference: PathBuf::from("/data/hg38.fa").into(),
            sizes: None,
            genome: None,
            locus: Some("chr1:1,000-2,000".to_owned()),
            reading: crate::reading::Reading::default(),
            tracks: vec![crate::saved::SavedTrack {
                hue: Hue::Blue,
                ..crate::saved::SavedTrack::plain(PathBuf::from("/data/reads.bam").into())
            }],
            regions: Vec::new(),
            labels: Vec::new(),
            notes: Vec::new(),
            features: Vec::new(),
            hubs: Vec::new(),
            samples: None,
            figure: crate::export::Figure::default(),
        };
        let mut genie = Genie {
            last: Some(last),
            ..Genie::default()
        };
        let mut ui = simulator(genie.view());
        assert!(ui.find("hg38.fa · chr1:1,000-2,000 · 1 track").is_ok());
        ui.click("Restore last session").unwrap();
        for message in ui.into_messages() {
            let _ = genie.update(message);
        }
        let reads = Location::File(PathBuf::from("/data/reads.bam"));
        assert_eq!(genie.pending, [reads]);
        assert!(genie.restoring.is_some());
        let mut genome = genie.restoring.clone().unwrap();
        genome.genome = Some("hg38".to_owned());
        genome.tracks.clear();
        let genie = Genie {
            last: Some(genome),
            ..Genie::default()
        };
        assert!(shows(&genie, "hg38 · chr1:1,000-2,000"));
    }

    fn with_menu() -> Genie {
        let mut genie = with_track();
        let _ = genie.update(Message::TrackOpened(Ok(source("other.gff3.gz"))));
        let _ = genie.update(Message::TrackMenu(1, Point::new(100.0, 200.0)));
        genie
    }

    fn ids(genie: &Genie) -> Vec<u64> {
        let tracks = &genie.session.as_ref().unwrap().tracks;
        tracks.iter().map(|track| track.id).collect()
    }

    #[test]
    fn empty_tracks_keep_their_label() {
        let genie = with_menu();
        let mut ui = simulator(genie.view());
        let label = ui.find("other.gff3.gz").unwrap();
        assert!(label.bounds().width > 40.0);
    }

    #[test]
    fn right_clicking_a_track_opens_its_menu() {
        let genie = with_menu();
        for item in ["Expanded", "Squished", "Collapsed", "Move up", "Remove"] {
            assert!(shows(&genie, item), "{item}");
        }
    }

    #[test]
    fn choosing_a_mode_sets_it_and_closes_the_menu() {
        let mut genie = with_menu();
        let mut ui = simulator(genie.view());
        ui.click("Collapsed").unwrap();
        for message in ui.into_messages() {
            let _ = genie.update(message);
        }
        let track = &genie.session.as_ref().unwrap().tracks[1];
        assert_eq!(track.mode, Some(Rows::Collapsed));
        assert!(!shows(&genie, "Squished"));
    }

    #[test]
    fn menu_items_move_and_remove_tracks() {
        let mut genie = with_menu();
        let _ = genie.update(Message::TrackChanged(1, Change::Up));
        assert_eq!(ids(&genie), [1, 0]);
        let _ = genie.update(Message::TrackChanged(0, Change::Remove));
        assert_eq!(ids(&genie), [1]);
    }

    #[test]
    fn menus_close_on_escape_or_outside_presses() {
        let mut genie = with_menu();
        let _ = genie.update(Message::Command(Command::Dismiss));
        assert!(!shows(&genie, "Squished"));
        let _ = genie.update(Message::TrackMenu(1, Point::new(100.0, 200.0)));
        let _ = genie.update(Message::MenuDismissed);
        assert!(!shows(&genie, "Squished"));
    }

    fn with_features() -> Genie {
        let mut genie = with_track();
        let region = Region::between(0, 1_000);
        let feature = Feature::new("BRCA1", Region::between(10, 20), Strand::Reverse);
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        track.accept_at(
            0,
            0,
            region,
            Ok(Arc::new(Loaded::features(region, vec![feature]))),
        );
        genie
    }

    fn with_rows(count: usize) -> Genie {
        let mut genie = with_track();
        let region = Region::between(0, 1_000);
        let features = (0..count)
            .map(|index| {
                Feature::new(
                    format!("f{index}"),
                    Region::between(10, 20),
                    Strand::Forward,
                )
            })
            .collect();
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        track.accept_at(
            0,
            0,
            region,
            Ok(Arc::new(Loaded::features(region, features))),
        );
        genie
    }

    fn first_height(genie: &Genie) -> Option<f32> {
        genie.session.as_ref().unwrap().tracks[0].height
    }

    fn reference_at(path: PathBuf) -> Arc<Reference> {
        let records = vec![FaiRecord {
            name: "chr1".to_owned(),
            length: 1_000,
            offset: 6,
            line_bases: 60,
            line_width: 61,
        }];
        Arc::new(Reference::fasta(path, records).unwrap())
    }

    #[test]
    fn opening_a_session_restores_the_view_and_tracks() {
        let scratch = crate::scratch::Scratch::new("restore");
        let text = "[session]\nreference = ref.fa\nlocus = chr1:101-200\nframes = 3\n\
                    [track]\nfile = genes.bed.gz\ncolor = orange\nheight = 50\n";
        let file = scratch.file("work.genie", text);
        let folder = file.parent().unwrap().to_owned();
        let mut genie = Genie::default();
        let _ = genie.update(Message::Picked(Some(file.clone())));
        assert_eq!(genie.pending, [Location::File(folder.join("genes.bed.gz"))]);
        assert_eq!(genie.recent.entries()[0], Location::File(file).into());
        let _ = genie.update(Message::Opened(Ok(reference_at(folder.join("ref.fa")))));
        assert!(shows(&genie, "chr1:101-200"));
        let source = Arc::new(Source {
            location: folder.join("genes.bed.gz").into(),
            name: "genes.bed.gz".to_owned(),
            data: None,
            format: Format::Features(FeatureFile::Indexed {
                kind: Kind::Bed,
                index: Index::default(),
            }),
        });
        let _ = genie.update(Message::TrackOpened(Ok(source)));
        let session = genie.session.as_ref().unwrap();
        assert_eq!(session.reading.frames, Frames::Three);
        assert_eq!(session.tracks[0].hue, Hue::Orange);
        assert_eq!(session.tracks[0].height, Some(50.0));
    }

    #[test]
    fn the_saved_view_lists_the_reference_and_tracks() {
        let genie = with_track();
        let saved = genie.saved().unwrap();
        assert_eq!(saved.reference, Location::File(PathBuf::from("ref.fa")));
        assert_eq!(saved.locus.as_deref(), Some("chr1:1-1,000"));
        let locations: Vec<Location> = saved
            .tracks
            .iter()
            .map(|track| track.location.clone())
            .collect();
        assert_eq!(
            locations,
            [Location::File(PathBuf::from("/data/genes.bed.gz"))]
        );
    }

    #[test]
    fn saved_sessions_are_announced() {
        let scratch = crate::scratch::Scratch::new("save-session");
        let file = scratch.file("view", "");
        let mut genie = with_track();
        let _ = genie.update(Message::SessionPicked(Some(file.clone())));
        assert!(shows(&genie, "Saved view.genie."));
        let written = std::fs::read_to_string(file.with_file_name("view.genie")).unwrap();
        assert!(written.contains("file = /data/genes.bed.gz"), "{written}");
    }

    #[test]
    fn dragging_a_label_moves_the_track() {
        let mut genie = with_menu();
        let _ = genie.update(Message::MenuDismissed);
        let _ = genie.update(Message::Lane(1, Lane::Moved(-45.0)));
        assert!(simulator(genie.view()).find(selector::id("drop")).is_ok());
        let _ = genie.update(Message::Lane(1, Lane::Dropped));
        assert_eq!(ids(&genie), [1, 0]);
        assert!(simulator(genie.view()).find(selector::id("drop")).is_err());
    }

    #[test]
    fn short_label_drags_keep_the_order() {
        let mut genie = with_menu();
        let _ = genie.update(Message::Lane(0, Lane::Moved(5.0)));
        let _ = genie.update(Message::Lane(0, Lane::Dropped));
        assert_eq!(ids(&genie), [0, 1]);
        let _ = genie.update(Message::Lane(0, Lane::Moved(100.0)));
        let _ = genie.update(Message::Lane(0, Lane::Dropped));
        assert_eq!(ids(&genie), [1, 0]);
    }

    #[test]
    fn dragging_the_edge_cuts_rows_and_double_clicks_fit_them() {
        let mut genie = with_rows(3);
        let _ = genie.update(Message::Lane(0, Lane::Resized(-25.0)));
        let _ = genie.update(Message::Lane(0, Lane::Resized(-30.0)));
        let _ = genie.update(Message::Lane(0, Lane::Released));
        assert_eq!(first_height(&genie), Some(30.0));
        assert!(shows(&genie, "+2 rows"));
        let _ = genie.update(Message::Lane(0, Lane::Fit));
        assert_eq!(first_height(&genie), None);
        assert!(!shows(&genie, "+2 rows"));
    }

    /// A lane has room for three rows of features. A click on the number of the other rows shows
    /// them, and a double click on the edge takes the lane back.
    #[test]
    fn a_click_on_the_hidden_rows_shows_them_all() {
        let mut genie = with_rows(7);
        let mut ui = simulator(genie.view());
        ui.click(selector::id("rows-0")).unwrap();
        assert!(
            ui.into_messages()
                .any(|message| message == Message::Lane(0, Lane::Fit))
        );
        let _ = genie.update(Message::Lane(0, Lane::Fit));
        assert_eq!(first_height(&genie), Some(7.0 * 20.0));
        assert!(!shows(&genie, "+4 rows"));
        let _ = genie.update(Message::Lane(0, Lane::Fit));
        assert_eq!(first_height(&genie), None);
        assert!(shows(&genie, "+4 rows"));
    }

    #[test]
    fn lanes_have_the_height_the_app_expects() {
        let makers: [fn() -> Genie; 5] = [
            || with_rows(3),
            with_reads,
            with_variants,
            with_signal,
            with_species,
        ];
        for make in makers {
            let genie = make();
            let session = genie.session.as_ref().unwrap();
            let expected = super::heights::body_height(session, &session.tracks[0]) + 4.0;
            let mut ui = simulator(genie.view());
            let bounds = ui.find(selector::id("lane-0")).unwrap().bounds();
            assert!(
                (bounds.height - expected).abs() < 0.5,
                "{bounds:?} {expected}"
            );
        }
    }

    fn over(x: f32, y: f32) -> Pointer {
        Pointer {
            local: Point::new(x, y),
            at: Point::new(x, y + 100.0),
        }
    }

    /// A segment track of two samples with one segment each on chr1.
    fn with_segments() -> Genie {
        use genie_core::segment::Segment;
        use genie_formats::seg::Segments;
        let mut genie = opened();
        let segments = Segments {
            samples: vec!["tumor1".to_owned(), "tumor2".to_owned()],
            value: "seg.mean".to_owned(),
            ..Segments::default()
        };
        let source = Arc::new(Source {
            location: PathBuf::from("/data/cohort.seg").into(),
            name: "cohort.seg".to_owned(),
            data: None,
            format: Format::Segments(SegmentFile { segments }),
        });
        let _ = genie.update(Message::TrackOpened(Ok(source)));
        let region = Region::between(0, 1_000);
        let segment = |sample, start, end| Segment {
            span: Region::between(start, end),
            sample,
            value: 0.5,
            markers: None,
        };
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        let found = vec![segment(0, 0, 400), segment(1, 100, 900)];
        track.accept_at(
            0,
            0,
            region,
            Ok(Arc::new(Loaded::segments(region, found, 2))),
        );
        genie
    }

    /// A track of a table with a tabix index and two columns of numbers, without data in view.
    fn with_table() -> Genie {
        let scratch = crate::scratch::Scratch::new("app-table");
        let text = "#Chrom\tPos\tRef\tAlt\tRawScore\tPHRED\n1\t101\tT\tA\t0.7\t8.5\n";
        let mut writer = genie_formats::bgzf::Writer::new(Vec::new());
        std::io::Write::write_all(&mut writer, text.as_bytes()).unwrap();
        let data = writer.finish().unwrap();
        let layout = genie_formats::tabix::Layout::generic([1, 2, 2]);
        let index =
            genie_formats::tabix::build(std::io::Cursor::new(&data), layout, false).unwrap();
        let path = scratch.file("scores.tsv.gz", &data);
        scratch.file("scores.tsv.gz.tbi", &index);
        let source = Arc::new(crate::track::open(path).unwrap());
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(source)));
        genie
    }

    /// A track of a MAF file with three species on 20 bases of chr1 from base 101.
    fn with_species() -> Genie {
        let scratch = crate::scratch::Scratch::new("app-species");
        let text = "a\n\
            s hg38.chr1    100 20 + 1000 ACGTACGTACGTACGTACGT\n\
            s panTro6.chr1 200 20 + 900  ACGTACGTACGTACGTACGT\n\
            s mm39.chr4    40  18 - 500  ACCTACG--CGTACGTACGT\n\
            e galGal6.chr2 5   9  + 700  I\n";
        let source = crate::track::open(scratch.file("small.maf", text)).unwrap();
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
        genie.load_now();
        genie
    }

    /// A track of a multiple alignment has a row of 12 px for each species. The menu and the
    /// settings have the modes of the rows, and no color, lift or jump.
    #[test]
    fn species_tracks_show_a_row_per_species() {
        let mut genie = with_species();
        let session = genie.session.as_ref().unwrap();
        let (_, all) = super::view::shapes(session, &session.tracks[0], false);
        assert!((all.height - 36.0).abs() < 0.5, "{}", all.height);
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        assert!(shows(&genie, "Squished"));
        for item in ["Lift over\u{2026}", "Next feature"] {
            assert!(!shows(&genie, item), "{item}");
        }
        let _ = genie.update(Message::TrackSettings(0));
        assert!(shows(&genie, "Rows"));
        assert!(!shows(&genie, "Color"));
    }

    /// A Hi-C track of the test file of genie-formats, without data in view.
    fn with_contacts() -> Genie {
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../genie-formats/tests/data/contacts.hic");
        let source = Arc::new(crate::track::open(path).unwrap());
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(source)));
        genie
    }

    /// A Hi-C track with a small map on chr1, with bins of 100 bases.
    fn with_contact_map() -> Genie {
        use genie_core::contact::ContactMap;
        let mut genie = with_contacts();
        let region = Region::between(0, 1_000);
        let map = ContactMap {
            bin: 100,
            contacts: vec![
                (2, 2, 10.0),
                (2, 5, 4.0),
                (5, 5, 8.0),
                (5, 7, 6.0),
                (7, 7, 9.0),
            ],
            ratio: false,
        };
        let contacts = crate::track::Contacts {
            map,
            step: 4,
            normalization: "KR".to_owned(),
        };
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        let loaded = Loaded::contacts(region, contacts);
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        genie
    }

    /// The menu of a Hi-C map takes the count that gets the full color. The box starts with the
    /// count of the automatic range, from the contacts 2 bins or more from the diagonal.
    #[test]
    fn hic_tracks_take_a_typed_count_for_the_full_color() {
        let mut genie = with_contact_map();
        let _ = genie.update(Message::TrackMenu(0, Point::new(550.0, 40.0)));
        assert!(shows(&genie, "Full color at"));
        assert_eq!(
            genie.range_draft.as_ref().map(|(_, max)| max.as_str()),
            Some("6")
        );
        let _ = genie.update(Message::Range(0, Ranging::Max("50".to_owned())));
        let _ = genie.update(Message::Range(0, Ranging::Fix));
        let typed = Some(genie_render::signal::Scale {
            min: 0.0,
            max: 50.0,
        });
        assert_eq!(genie.session.as_ref().unwrap().tracks[0].plot.range, typed);
        assert_eq!(genie.saved().unwrap().tracks[0].plot.range, typed);
        let _ = genie.update(Message::Range(0, Ranging::Auto));
        assert_eq!(genie.session.as_ref().unwrap().tracks[0].plot.range, None);
        let _ = genie.update(Message::TrackChanged(0, Change::Ratio));
        let _ = genie.update(Message::TrackMenu(0, Point::new(550.0, 40.0)));
        assert!(!shows(&genie, "Full color at"));
    }

    #[test]
    fn hic_tracks_show_the_contacts_of_a_viewpoint_under_the_map() {
        let height = |genie: &Genie| {
            let session = genie.session.as_ref().unwrap();
            super::heights::body_height(session, &session.tracks[0])
        };
        let mut genie = with_contact_map();
        assert!((height(&genie) - 160.0).abs() < 0.5);
        let _ = genie.update(Message::TrackMenu(0, Point::new(550.0, 40.0)));
        let mut ui = simulator(genie.view());
        ui.click("Virtual 4C from here").unwrap();
        let picked = ui.into_messages().any(|message| {
            matches!(
                message,
                Message::TrackChanged(0, Change::Viewpoint(Some(_)))
            )
        });
        assert!(picked);
        let _ = genie.update(Message::TrackChanged(0, Change::Viewpoint(Some(550))));
        assert!((height(&genie) - 209.0).abs() < 0.5);
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(750.0, 190.0))));
        assert!(shows(&genie, "Contacts with the viewpoint 6"));
        let _ = genie.update(Message::TrackHovered(0, 0, None));
        let _ = genie.update(Message::TrackMenu(0, Point::new(550.0, 40.0)));
        assert!(shows(&genie, "Stop virtual 4C"));
        let saved = genie.saved().unwrap();
        assert_eq!(saved.tracks[0].plot.viewpoint, Some(550));
        let text = saved.text(std::path::Path::new("/data"));
        assert!(text.contains("viewpoint = 551"), "{text}");
        let _ = genie.update(Message::TrackChanged(0, Change::Viewpoint(None)));
        assert!((height(&genie) - 160.0).abs() < 0.5);
    }

    #[test]
    fn segment_tracks_show_a_row_per_sample_and_a_range_in_the_menu() {
        use genie_core::segment::Segment;
        use genie_formats::seg::Segments;
        let mut genie = opened();
        let segments = Segments {
            samples: vec!["tumor1".to_owned(), "tumor2".to_owned()],
            value: "seg.mean".to_owned(),
            ..Segments::default()
        };
        let source = Arc::new(Source {
            location: PathBuf::from("/data/cohort.seg").into(),
            name: "cohort.seg".to_owned(),
            data: None,
            format: Format::Segments(SegmentFile { segments }),
        });
        let _ = genie.update(Message::TrackOpened(Ok(source)));
        let region = Region::between(0, 1_000);
        let segment = |sample, start, end, value, markers| Segment {
            span: Region::between(start, end),
            sample,
            value,
            markers,
        };
        let found = vec![
            segment(0, 0, 400, 0.85, Some(12)),
            segment(1, 100, 900, -1.2, None),
        ];
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.contigs = vec![Some("chr1".to_owned()), None];
        track.slot.wanted = Some((0, region));
        let loaded = Loaded::segments(region, found, 2);
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        assert_eq!(track.mode_at(0, 0), Rows::Expanded);
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(200.0, 5.0))));
        for text in ["chr1:1-400", "400 bp · 12 markers", "seg.mean 0.85"] {
            assert!(shows(&genie, text), "{text}");
        }
        let _ = genie.update(Message::TrackHovered(0, 0, None));
        let _ = genie.update(Message::TrackMenu(0, Point::new(10.0, 10.0)));
        assert!(shows(&genie, "Default range (±1.5)"));
        let _ = genie.update(Message::Range(0, Ranging::Min("-1".to_owned())));
        let _ = genie.update(Message::Range(0, Ranging::Max("1".to_owned())));
        let _ = genie.update(Message::Range(0, Ranging::Fix));
        let range = genie.session.as_ref().unwrap().tracks[0]
            .plot
            .range
            .unwrap();
        assert_eq!((range.min, range.max), (-1.0, 1.0));
    }

    #[test]
    fn link_tracks_draw_arcs_and_their_cards_name_both_ends() {
        use genie_core::interaction::Interaction;
        let mut genie = opened();
        let source = Arc::new(Source {
            location: PathBuf::from("/data/loops.bedpe").into(),
            name: "loops.bedpe".to_owned(),
            data: None,
            format: Format::Links(LinkFile::Table {
                bedpe: genie_formats::bedpe::Bedpe::default(),
            }),
        });
        let _ = genie.update(Message::TrackOpened(Ok(source)));
        let region = Region::between(0, 1_000);
        let link = Interaction {
            name: "loopA".to_owned(),
            value: Some(5.0),
            ..Interaction::new(Region::between(100, 120), Region::between(700, 720), None)
        };
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.contigs = vec![Some("chr1".to_owned()), None];
        track.slot.wanted = Some((0, region));
        let loaded = Loaded::links(region, vec![link]);
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(410.0, 4.0))));
        for text in [
            "loopA",
            "chr1:101-720",
            "Ends 101-120 and 701-720",
            "Distance 600 bp",
            "Value 5",
        ] {
            assert!(shows(&genie, text), "{text}");
        }
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(410.0, 40.0))));
        assert!(!shows(&genie, "loopA"));
    }

    /// A link track of a BEDPE file with one loop on chr1.
    fn with_links() -> Genie {
        use genie_core::interaction::Interaction;
        let mut genie = opened();
        let source = Arc::new(Source {
            location: PathBuf::from("/data/loops.bedpe").into(),
            name: "loops.bedpe".to_owned(),
            data: None,
            format: Format::Links(LinkFile::Table {
                bedpe: genie_formats::bedpe::Bedpe::default(),
            }),
        });
        let _ = genie.update(Message::TrackOpened(Ok(source)));
        let region = Region::between(0, 1_000);
        let link = Interaction::new(Region::between(100, 120), Region::between(700, 720), None);
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        track.accept_at(
            0,
            0,
            region,
            Ok(Arc::new(Loaded::links(region, vec![link]))),
        );
        genie
    }

    fn last(genie: &Genie) -> &crate::track::Track {
        genie.session.as_ref().unwrap().tracks.last().unwrap()
    }

    /// Gives a setting a value, as the settings window does.
    fn prefer(genie: &mut Genie, key: &'static str, value: &str) {
        let change = super::Preferring::Set(key, value.to_owned());
        let _ = genie.update(Message::Preferences(change));
    }

    /// The place of a part of the window with this ID.
    fn bounds(genie: &Genie, id: &str) -> iced::Rectangle {
        let id = iced::widget::Id::from(id.to_owned());
        let mut ui = simulator(genie.view());
        ui.find(selector::id(id)).unwrap().bounds()
    }

    #[test]
    fn track_names_show_on_the_tracks_at_their_left_or_under_the_pointer() {
        let mut genie = with_track();
        let name = genie.session.as_ref().unwrap().tracks[0].name.clone();
        let place = |genie: &Genie| {
            let mut ui = simulator(genie.view());
            ui.find(name.as_str()).unwrap().bounds()
        };
        assert_eq!(
            (bounds(&genie, "ruler").x, bounds(&genie, "overview").x),
            (0.0, 0.0)
        );
        prefer(&mut genie, "names", "left");
        prefer(&mut genie, "names-width", "140");
        assert_eq!(
            (bounds(&genie, "ruler").x, bounds(&genie, "overview").x),
            (140.0, 140.0)
        );
        let (lane, found) = (bounds(&genie, "lane-0"), place(&genie));
        assert!(lane.x == 0.0 && found.x >= lane.x && found.x + found.width < 140.0);
        assert!(shows(&genie, "Sequence"));
        prefer(&mut genie, "names", "hidden");
        assert!(!shows(&genie, &name) && !shows(&genie, "Sequence"));
        assert_eq!(bounds(&genie, "ruler").x, 0.0);
        let _ = genie.update(Message::Lane(0, Lane::Entered));
        assert!(shows(&genie, &name));
    }

    /// The menu acts on the base under the pointer, also when the tracks panel or the names take
    /// the left of the window.
    #[test]
    fn the_track_menu_finds_its_base_beside_the_tracks_panel_and_the_names() {
        let mut genie = with_reads();
        let open = |genie: &mut Genie, x: f32| {
            let _ = genie.update(Message::TrackMenu(0, Point::new(x, 200.0)));
        };
        open(&mut genie, 300.0);
        assert!(shows(&genie, "Sort by base at 301"));
        let _ = genie.update(Message::TrackList(super::Listing::Toggle));
        open(&mut genie, 541.0);
        assert!(shows(&genie, "Sort by base at 301"));
        prefer(&mut genie, "names", "left");
        open(&mut genie, 661.0);
        assert!(shows(&genie, "Sort by base at 301"));
        open(&mut genie, 250.0);
        assert!(
            shows(&genie, "Sort by base at 1"),
            "the names stand for the first base"
        );
    }

    /// The positions on the screen count from 0 when the settings say so. Sessions and the
    /// commands of other programs count from 1 in both cases.
    #[test]
    fn positions_on_the_screen_can_count_from_zero() {
        let mut genie = with_reads();
        prefer(&mut genie, "count-from", "0");
        assert!(shows(&genie, "chr1:0-1,000"));
        let _ = genie.update(Message::TrackMenu(0, Point::new(300.0, 200.0)));
        assert!(shows(&genie, "Sort by base at 300"));
        let _ = genie.update(Message::MenuDismissed);
        go(&mut genie, "chr1:100-200");
        settle(&mut genie);
        assert_eq!(genie.copy_text().as_deref(), Some("chr1:100-200"));
        let saved = |genie: &Genie| genie.saved().unwrap().locus;
        assert_eq!(saved(&genie).as_deref(), Some("chr1:101-200"));
        let _ = ask(&mut genie, "goto chr1:301-400 chr2:1-50");
        settle(&mut genie);
        assert_eq!(genie.copy_text().as_deref(), Some("chr1:300-400 chr2:0-50"));
        assert_eq!(saved(&genie).as_deref(), Some("chr1:301-400 chr2:1-50"));
        prefer(&mut genie, "count-from", "1");
        assert!(shows(&genie, "chr1:301-400"));
    }

    #[test]
    fn cards_wait_for_their_delay_and_can_stay_away() {
        let mut genie = with_features();
        let point = |genie: &mut Genie, x: f32| {
            let _ = genie.update(Message::TrackHovered(0, 0, Some(over(x, 10.0))));
        };
        let place = |genie: &Genie| genie.hover.as_ref().map(|card| card.at.x);
        point(&mut genie, 15.0);
        assert_eq!(place(&genie), Some(15.0), "without a delay");
        prefer(&mut genie, "card-delay", "300");
        point(&mut genie, 15.0);
        let first = genie.waits;
        assert_eq!(place(&genie), None);
        point(&mut genie, 16.0);
        assert_eq!(genie.waits, first, "the same feature keeps its wait");
        let _ = genie.update(Message::CardDue(first));
        assert_eq!(place(&genie), Some(16.0));
        point(&mut genie, 17.0);
        assert_eq!(place(&genie), Some(17.0), "a card follows the pointer");
        point(&mut genie, 500.0);
        assert_eq!(place(&genie), None);
        point(&mut genie, 15.0);
        point(&mut genie, 500.0);
        let _ = genie.update(Message::CardDue(genie.waits));
        assert_eq!(place(&genie), None, "the pointer went away");
        prefer(&mut genie, "cards", "off");
        point(&mut genie, 15.0);
        assert!(genie.hover.is_none() && genie.coming.is_none());
        let _ = genie.update(Message::TrackClicked(0, 0, over(15.0, 10.0)));
        assert!(genie.pinned.is_some(), "a click still opens the card");
    }

    #[test]
    fn the_band_and_the_ruler_can_go_away() {
        let mut genie = opened();
        for (key, id) in [("band", "overview"), ("ruler", "ruler")] {
            assert!(has_id(&genie, id), "{id}");
            prefer(&mut genie, key, "off");
            assert!(!has_id(&genie, id), "{id}");
        }
        let rows = |genie: &Genie| {
            let figure = genie.figure(genie.session.as_ref().unwrap());
            figure.matches("<text").count()
        };
        let without = rows(&genie);
        prefer(&mut genie, "ruler", "on");
        assert!(rows(&genie) > without, "images follow the setting");
        prefer(&mut genie, "ruler", "off");
        let _ = genie.update(Message::Command(Command::Genome));
        assert!(has_id(&genie, "ruler-0"), "the ruler names the chromosomes");
    }

    #[test]
    fn grid_and_center_lines_go_through_the_tracks_of_each_panel() {
        use genie_render::scene::Paint;
        let mut genie = with_features();
        let stripes = |genie: &Genie, range| {
            let session = genie.session.as_ref().unwrap();
            session.stripes(genie.width, range)
        };
        assert_eq!(stripes(&genie, None), (Vec::new(), Vec::new()));
        prefer(&mut genie, "grid", "on");
        prefer(&mut genie, "center", "on");
        let (grid, center) = stripes(&genie, None);
        assert!(grid.len() > 2 && grid.iter().all(|line| line.paint == Paint::Line));
        assert_eq!((center.len(), center[0].x), (1, 500.0));
        let (_, over) = stripes(&genie, Some((0, 400.0, 200.0)));
        assert_eq!(
            (over[0].x, over[0].width, over[0].paint),
            (200.0, 200.0, Paint::Selection)
        );
        prefer(&mut genie, "names", "left");
        assert_eq!(stripes(&genie, None).1[0].x, 620.0);
        prefer(&mut genie, "names", "lanes");
        go(&mut genie, "chr1 chr2");
        settle(&mut genie);
        let (_, center) = stripes(&genie, None);
        assert_eq!(center.len(), 2);
        assert!(center[0].x < 500.0 && center[1].x > 500.0, "{center:?}");
        let _ = genie.update(Message::Command(Command::Genome));
        assert_eq!(stripes(&genie, None), (Vec::new(), Vec::new()));
    }

    /// The lines of an image stand at the places that the settings ask for, and they change no
    /// other pixel.
    #[test]
    fn images_show_the_lines_through_the_tracks() {
        let mut genie = with_track();
        let image = |genie: &Genie| {
            let session = genie.session.as_ref().unwrap();
            export::render(genie.export_view(session), genie.width, &genie.theme()).unwrap()
        };
        let figure = |genie: &Genie| genie.figure(genie.session.as_ref().unwrap());
        let (before, drawn) = (image(&genie), figure(&genie));
        prefer(&mut genie, "center", "on");
        let after = image(&genie);
        assert_eq!((before.width, before.height), (after.width, after.height));
        let width = before.width as usize;
        let mut columns: Vec<usize> = before
            .rgba
            .chunks(4)
            .zip(after.rgba.chunks(4))
            .enumerate()
            .filter(|(_, (one, other))| one != other)
            .map(|(at, _)| at % width)
            .collect();
        columns.sort_unstable();
        columns.dedup();
        assert_eq!(columns, [1_000, 1_001], "two pixels for each point");
        assert!(figure(&genie).len() > drawn.len());
    }

    #[test]
    fn a_drag_over_the_tracks_can_zoom_to_its_range() {
        let mut genie = with_features();
        prefer(&mut genie, "drag", "select");
        let lane = bounds(&genie, "lane-0");
        let at = |share: f32| Point::new(share * lane.width, lane.center_y());
        let messages: Vec<Message> = {
            let mut ui = simulator(genie.view());
            ui.point_at(at(0.2));
            let moved = |share| {
                let position = at(share);
                Event::Mouse(mouse::Event::CursorMoved { position })
            };
            let _ = ui.simulate(vec![
                Event::Mouse(mouse::Event::ButtonPressed(mouse::Button::Left)),
                moved(0.3),
                moved(0.4),
            ]);
            ui.into_messages().collect()
        };
        for message in messages {
            let _ = genie.update(message);
        }
        let (panel, from, to) = genie.sweep.unwrap();
        assert!(
            panel == 0 && (from - 200.0).abs() < 0.1 && (to - 400.0).abs() < 0.1,
            "{from} {to}"
        );
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(15.0, 10.0))));
        assert!(genie.hover.is_none(), "no card shows during a drag");
        let _ = genie.update(Message::Ruler(0, super::Sweep::Released));
        settle(&mut genie);
        assert!(shows(&genie, "chr1:201-400"));
    }

    #[test]
    fn larger_labels_give_the_rows_of_features_more_height() {
        let mut genie = with_two_features();
        let height = |genie: &Genie| {
            let session = genie.session.as_ref().unwrap();
            super::heights::body_height(session, &session.tracks[0])
        };
        let before = height(&genie);
        prefer(&mut genie, "label-size", "14");
        assert!(height(&genie) > before, "{before}");
        let ruler = bounds(&genie, "ruler").height;
        prefer(&mut genie, "ruler-size", "15");
        assert_eq!(bounds(&genie, "ruler").height, ruler + 4.0);
    }

    #[test]
    fn images_have_the_names_at_the_left_as_the_view_does() {
        let mut genie = with_track();
        let sizes = |genie: &Genie| {
            let session = genie.session.as_ref().unwrap();
            let width = genie.main_width(session);
            let image = export::render(genie.export_view(session), width, &genie.theme());
            (genie.figure_marks(session).width, image.unwrap().width)
        };
        let (marks, pixels) = sizes(&genie);
        prefer(&mut genie, "names", "left");
        let wide = sizes(&genie);
        assert_eq!(wide.0, marks + 120.0);
        assert!(wide.1 > pixels, "{wide:?} {pixels}");
    }

    #[test]
    fn new_tracks_start_like_the_track_that_somebody_picked() {
        let mut genie = with_reads();
        for change in [
            Change::Mapq(20),
            Change::Sashimi,
            Change::Mode(Rows::Squished),
        ] {
            let _ = genie.update(Message::TrackChanged(0, change));
        }
        let _ = genie.update(Message::Preferences(super::Preferring::Start(0)));
        assert!(shows(&genie, "New read tracks start like reads.bam now."));
        let _ = genie.update(Message::TrackOpened(Ok(read_source("other.bam"))));
        let track = last(&genie);
        assert_eq!(track.name, "other.bam");
        assert_eq!((track.options.mapq, track.plot.sashimi), (20, true));
        assert_eq!(track.mode, Some(Rows::Squished));
        let _ = genie.update(Message::TrackOpened(Ok(source("genes.bed.gz"))));
        assert_eq!(last(&genie).mode, None, "other kinds start as before");
        let _ = genie.update(Message::ToggleSettings);
        let reads = super::Preferring::Show(crate::settings::rows::Group::Reads);
        let _ = genie.update(Message::Preferences(reads));
        assert!(shows(&genie, "sashimi"), "the settings show the rest");
    }

    #[test]
    fn the_track_menu_makes_new_tracks_start_like_a_track() {
        let mut genie = with_filtered();
        let _ = genie.update(Message::TrackChanged(0, Change::Hue(Hue::Green)));
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        press(&mut genie, menu::FOR_NEW);
        assert!(genie.menu.is_none());
        let name = &last(&genie).name;
        let words = format!(
            "New tracks of genes or other features start like {name} now, with its filter."
        );
        assert!(shows(&genie, &words), "{words}");
        let filter = last(&genie).filter.clone();
        let _ = genie.update(Message::TrackOpened(Ok(source("more.bed.gz"))));
        assert_eq!(last(&genie).hue, Hue::Green);
        assert_eq!(last(&genie).filter, filter);
        assert!(palette_shows(&mut genie, "new tracks", menu::FOR_NEW));
    }

    #[test]
    fn links_have_no_look_for_new_tracks() {
        let mut genie = with_links();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        assert!(shows(&genie, "Move up") && !shows(&genie, menu::FOR_NEW));
        let before = genie.settings.clone();
        let _ = genie.update(Message::Preferences(super::Preferring::Start(0)));
        assert_eq!(genie.settings, before);
    }

    #[test]
    fn tracks_of_a_session_and_tracks_that_genie_makes_have_their_own_look() {
        use crate::settings::starts::TrackKind;
        let mut genie = with_track();
        let saved = genie.saved().unwrap();
        let green = |genie: &mut Genie| {
            let starts = &mut genie.settings.starts;
            starts.set(TrackKind::Genes, "color", Some("green"));
            starts.set(TrackKind::Signals, "color", Some("green"));
        };
        genie = opened();
        green(&mut genie);
        genie.restoring = Some(saved);
        let _ = genie.update(Message::TrackOpened(Ok(source("genes.bed.gz"))));
        assert_eq!(last(&genie).hue, Hue::Blue);
        let _ = genie.update(Message::TrackOpened(Ok(source("new.bed.gz"))));
        assert_eq!(last(&genie).hue, Hue::Green);
        let gc = crate::track::Made::Gc(crate::track::made::WINDOW);
        let _ = genie.update(Message::Made(super::Making::Add(gc)));
        assert!(last(&genie).source.made().is_some());
        assert_eq!(last(&genie).hue, Hue::Blue);
    }

    #[test]
    fn new_bedmethyl_tracks_keep_the_range_of_percentages() {
        use crate::settings::starts::TrackKind;
        let range = last(&with_bedmethyl()).plot.range;
        assert!(range.is_some());
        let mut genie = opened();
        let starts = &mut genie.settings.starts;
        starts.set(TrackKind::Signals, "style", Some("line"));
        let _ = genie.update(Message::TrackOpened(Ok(methyl_source())));
        assert_eq!(last(&genie).plot.style, Style::Line);
        assert_eq!(last(&genie).plot.range, range);
    }

    /// A junction track of a STAR file with two junctions on chr1. They are 101-300 with 12 reads
    /// and 401-800 with 4 reads.
    fn with_junctions() -> Genie {
        let scratch = crate::scratch::Scratch::new("app-junctions");
        let text = "chr1\t101\t300\t1\t1\t1\t12\t3\t40\nchr1\t401\t800\t2\t2\t0\t4\t0\t25\n";
        let source = Arc::new(crate::track::open(scratch.file("liver.SJ.out.tab", text)).unwrap());
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(Arc::clone(&source))));
        let region = Region::between(0, 1_000);
        let none = |_: Region| Err("There is no reference.".to_owned());
        let options = crate::track::Options::default();
        let loaded = crate::track::load(&source, "chr1", region, options, 1, true, none).unwrap();
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        genie
    }

    #[test]
    fn junction_tracks_draw_arcs_and_their_cards_show_the_fields_of_the_file() {
        let mut genie = with_junctions();
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(200.0, 4.0))));
        for text in [
            "Intron 200 bp",
            "Unique reads",
            "Multi-mapping reads",
            "GT/AG",
            "40 bp",
        ] {
            assert!(shows(&genie, text), "{text}");
        }
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(200.0, 28.0))));
        assert!(!shows(&genie, "Intron 200 bp"));
    }

    #[test]
    fn hovering_a_feature_shows_its_card() {
        let mut genie = with_features();
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(15.0, 5.0))));
        assert!(shows(&genie, "BRCA1"));
        assert!(shows(&genie, "chr1:11-20"));
        assert!(shows(&genie, "10 bp · reverse strand"));
        let _ = genie.update(Message::TrackHovered(0, 0, None));
        assert!(!shows(&genie, "chr1:11-20"));
    }

    fn with_names() -> Genie {
        let mut genie = with_track();
        let names = Names::new([genie_core::Named {
            name: "BRCA1".to_owned(),
            contig: 0,
            span: Region::between(100, 200),
        }]);
        let _ = genie.update(Message::NamesLoaded((0, 0), Ok(Arc::new(names))));
        genie
    }

    #[test]
    fn typing_a_feature_name_suggests_it() {
        let mut genie = with_names();
        let _ = genie.update(Message::LocusEdited("brc".to_owned()));
        assert!(shows(&genie, "BRCA1"));
        assert!(shows(&genie, "chr1:101"));
    }

    #[test]
    fn choosing_a_feature_suggestion_jumps_to_it() {
        let mut genie = with_names();
        let _ = genie.update(Message::LocusEdited("brc".to_owned()));
        let mut ui = simulator(genie.view());
        ui.click("BRCA1").unwrap();
        for message in ui.into_messages() {
            let _ = genie.update(message);
        }
        settle(&mut genie);
        assert!(shows(&genie, "chr1:101-200"));
    }

    #[test]
    fn submitting_a_feature_name_jumps_to_it() {
        let mut genie = with_names();
        go(&mut genie, "brca1");
        settle(&mut genie);
        assert!(shows(&genie, "chr1:101-200"));
    }

    #[test]
    fn navigating_hides_the_hover_card() {
        let mut genie = with_features();
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(15.0, 5.0))));
        let _ = genie.update(Message::Pan(0, -40.0));
        assert!(genie.hover.is_none());
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(15.0, 5.0))));
        let _ = genie.update(Message::Command(Command::Zoom(2.0)));
        assert!(genie.hover.is_none());
        let mut genie = with_features();
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(15.0, 5.0))));
        assert!(genie.hover.is_some());
        go(&mut genie, "chr1:301-400");
        assert!(
            genie.hover.is_none(),
            "a jump leaves no card of the old place"
        );
    }

    #[test]
    fn a_change_of_a_track_hides_the_hover_card() {
        let mut genie = with_features();
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(15.0, 5.0))));
        assert!(genie.hover.is_some());
        let _ = genie.update(Message::TrackChanged(0, Change::Mode(Rows::Squished)));
        assert!(
            genie.hover.is_none(),
            "the feature may be in a different place"
        );
    }

    fn read(name: &str, start: u64) -> genie_core::alignment::Alignment {
        genie_core::alignment::Alignment {
            name: name.to_owned(),
            start,
            flags: 0,
            mapq: 60,
            cigar: vec![(genie_core::alignment::Op::Match, 40)],
            bases: vec![b'A'; 40],
            qualities: Vec::new(),
            mate: None,
            tags: genie_core::alignment::Tags::default(),
        }
    }

    fn add_reads(genie: &mut Genie, reads: Vec<genie_core::alignment::Alignment>) {
        add_named_reads(genie, "reads.bam", reads);
    }

    fn add_named_reads(
        genie: &mut Genie,
        name: &str,
        reads: Vec<genie_core::alignment::Alignment>,
    ) {
        add_grouped_reads(genie, name, Grouping::None, reads);
    }

    fn add_grouped_reads(
        genie: &mut Genie,
        name: &str,
        group: Grouping,
        reads: Vec<genie_core::alignment::Alignment>,
    ) {
        let _ = genie.update(Message::TrackOpened(Ok(read_source(name))));
        let region = Region::between(0, 1_000);
        let track = genie.session.as_mut().unwrap().tracks.last_mut().unwrap();
        track.options.group = group;
        track.slot.wanted = Some((0, region));
        let mut gather = crate::track::Gather::new(region, 0, track.options);
        for read in reads {
            gather.add(read);
        }
        let loaded = Loaded::reads(gather, vec![b'A'; 1_000], 0);
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
    }

    #[test]
    fn the_settings_give_the_sizes_of_the_reads() {
        let mut genie = with_reads();
        let sizes = |genie: &Genie| {
            let session = genie.session.as_ref().unwrap();
            let (shapes, _) = super::view::shapes(session, &session.tracks[0], false);
            (shapes[0].fixed, shapes[0].row_height)
        };
        assert_eq!(sizes(&genie), (37.0, 10.0));
        let low = Message::TrackHovered(0, 0, Some(over(15.0, 14.0)));
        let _ = genie.update(low.clone());
        assert!(genie.hover.is_none(), "the pointer is under the row");
        for (key, value) in [("coverage-height", "60"), ("read-height", "16")] {
            let set = super::Preferring::Set(key, value.to_owned());
            let _ = genie.update(Message::Preferences(set));
        }
        assert_eq!(sizes(&genie), (61.0, 16.0));
        let _ = genie.update(low);
        assert!(genie.hover.is_some(), "the pointer is in the taller row");
        let drawing = genie.session.as_ref().unwrap().drawing;
        let _ = genie.update(Message::Opened(Ok(reference())));
        let session = genie.session.as_ref().unwrap();
        assert_eq!(session.drawing, drawing, "a new reference keeps the sizes");
    }

    /// A read track on a contig of 50 Mb, with a view of 100 kb. That is too wide for reads.
    fn with_a_wide_view() -> Genie {
        let records = vec![FaiRecord {
            name: "chr1".to_owned(),
            length: 50_000_000,
            offset: 6,
            line_bases: 60,
            line_width: 61,
        }];
        let reference = Reference::fasta(PathBuf::from("big.fa"), records).unwrap();
        let mut genie = Genie::default();
        genie.settings.motion = false;
        let _ = genie.update(Message::Opened(Ok(Arc::new(reference))));
        let _ = genie.update(Message::TrackOpened(Ok(read_source("reads.bam"))));
        go(&mut genie, "chr1:100,001-200,000");
        genie
    }

    #[test]
    fn tables_of_reads_ask_to_zoom_in_when_the_view_is_too_wide() {
        let mut genie = with_a_wide_view();
        for (open, words) in [
            (Message::Isoforms(Isoforming::Open(0)), "isoforms"),
            (Message::Splicing(Splicing::Open(0)), "splice junctions"),
        ] {
            let _ = genie.update(open);
            let words = format!("Zoom in to see the {words}.");
            assert!(shows(&genie, &words), "{words}");
        }
        go(&mut genie, "chr1:100,001-101,000");
        assert!(shows(&genie, "No splice junctions in view."));
        let _ = genie.update(Message::Isoforms(Isoforming::Open(0)));
        assert!(shows(&genie, "No spliced reads in view."));
    }

    #[test]
    fn the_widest_view_that_loads_reads_is_a_setting() {
        let mut genie = with_a_wide_view();
        let loads = |genie: &Genie| last(genie).slot.wanted.is_some();
        assert!(shows(&genie, "Zoom in to see the reads") && !loads(&genie));
        let set = super::Preferring::Set("read-span", "100".to_owned());
        let _ = genie.update(Message::Preferences(set));
        assert!(!shows(&genie, "Zoom in to see the reads") && loads(&genie));
    }

    #[test]
    fn reads_that_are_too_many_to_draw_keep_their_coverage() {
        use super::view::{Body, limited};
        use genie_render::scene::Primitive;
        let bars = |count: usize| {
            let bar = Primitive::Rect {
                x: 0.0,
                y: 0.0,
                width: 1.0,
                height: 1.0,
                paint: Paint::Coverage,
            };
            vec![bar; count]
        };
        let body = |coverage, reads| Body::Reads {
            coverage: (bars(coverage), 36.0),
            reads: Some((bars(reads), 90.0)),
        };
        let reads = |body| match limited(body, 100.0, 10) {
            Body::Reads {
                coverage: (coverage, _),
                reads: Some((reads, height)),
            } => Some((coverage.len(), reads.len(), height)),
            _ => None,
        };
        assert_eq!(reads(body(4, 6)), Some((4, 6, 90.0)));
        assert_eq!(reads(body(4, 7)), Some((4, 1, 90.0)), "a line of text");
        assert_eq!(reads(body(11, 0)), None);
        let scene = |count| limited(Body::Scene(bars(count), 20.0), 100.0, 10);
        assert!(matches!(scene(10), Body::Scene(..)));
        assert!(matches!(scene(11), Body::Hint(_)));
    }

    #[test]
    fn marks_under_the_coverage_tell_how_many_reads_down_sampling_left_out() {
        let mut genie = opened();
        let deep = (0..150)
            .map(|index| read(&format!("deep{index}"), 0))
            .collect();
        add_reads(&mut genie, deep);
        let x = genie.session.as_ref().unwrap().viewport.to_px(25.0) as f32;
        // The coverage gives places above the reads, under 0. Its line is right above the reads.
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(x, -3.0))));
        assert!(shows(&genie, "50 reads left out"));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(x, -20.0))));
        assert!(!shows(&genie, "50 reads left out"));
    }

    #[test]
    fn read_cards_show_the_bases_of_the_insertion_under_the_pointer() {
        use genie_core::alignment::Op;
        let mut genie = opened();
        let mut bases = vec![b'A'; 20];
        bases.extend([b'C'; 15]);
        bases.extend([b'A'; 20]);
        let long = genie_core::alignment::Alignment {
            cigar: vec![(Op::Match, 20), (Op::Insertion, 15), (Op::Match, 20)],
            bases,
            ..read("long1", 0)
        };
        add_reads(&mut genie, vec![long]);
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.5, 5.0))));
        assert!(shows(&genie, "Insertion of 15 bp after base 20"));
        let _ = genie.update(Message::TrackClicked(0, 0, over(20.5, 5.0)));
        let card = genie.pinned.as_ref().unwrap();
        assert_eq!(card.fields[0].label, "Inserted bases");
        assert_eq!(card.fields[0].value, "C".repeat(15));
        let _ = genie.update(Message::CardClosed);
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(35.0, 5.0))));
        assert!(shows(&genie, "long1"));
        assert!(!shows(&genie, "Insertion of 15 bp after base 20"));
    }

    #[test]
    fn right_clicking_the_sequence_opens_its_menu() {
        let mut genie = opened();
        let _ = genie.update(Message::SequenceMenu(Point::new(100.0, 120.0)));
        for item in [
            "Forward strand",
            "Reverse strand",
            "No translation",
            "3 frames",
            "6 frames",
        ] {
            assert!(shows(&genie, item), "{item}");
        }
    }

    #[test]
    fn six_frames_grow_the_sequence_track() {
        let mut genie = opened();
        let _ = genie.update(Message::SequenceMenu(Point::new(100.0, 120.0)));
        let change = reading::Change::Frames(Frames::Six);
        let _ = genie.update(Message::SequenceChanged(change));
        assert_eq!(genie.sequence_menu, None);
        let mut ui = simulator(genie.view());
        let bounds = ui.find(selector::id("sequence")).unwrap().bounds();
        assert!((bounds.height - 104.0).abs() < 0.5, "{}", bounds.height);
    }

    #[test]
    fn sequence_menu_knows_its_height() {
        let mut genie = opened();
        let _ = genie.update(Message::SequenceMenu(Point::new(100.0, 120.0)));
        let mut ui = simulator(genie.view());
        let height = ui.find(selector::id("menu")).unwrap().bounds().height;
        let expected = reading::MENU_HEIGHT;
        assert!(height <= expected && expected - height < 1.0, "{height}");
    }

    #[test]
    fn f12_toggles_the_diagnostics_panel() {
        let mut genie = with_reads();
        let _ = genie.update(Message::Command(Command::Diagnostics));
        assert!(
            simulator(genie.view())
                .find(selector::id("diagnostics"))
                .is_ok()
        );
        let figures = genie.figures();
        assert!(figures.contains(&("reads", "1".to_owned())), "{figures:?}");
        assert!(figures.contains(&("tiles", "0 of 64".to_owned())));
        let _ = genie.update(Message::Command(Command::Diagnostics));
        assert!(
            simulator(genie.view())
                .find(selector::id("diagnostics"))
                .is_err()
        );
    }

    #[test]
    fn frames_report_their_interval() {
        let mut genie = opened();
        let now = Instant::now();
        let _ = genie.update(Message::Frame(now));
        let _ = genie.update(Message::Frame(now + Duration::from_millis(16)));
        assert!(genie.figures().contains(&("frame", "16.00 ms".to_owned())));
    }

    #[test]
    fn read_menus_offer_filter_toggles() {
        let mut genie = with_reads();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        for item in ["Show duplicates", "Show soft clips", "Down-sample"] {
            assert!(shows(&genie, item), "{item}");
        }
    }

    /// A genie with the lengths of hg38 for chromosome 1, and without tracks.
    fn human_genome() -> Genie {
        let record = FaiRecord {
            name: "chr1".to_owned(),
            length: 248_956_422,
            offset: 6,
            line_bases: 60,
            line_width: 61,
        };
        let reference = Reference::fasta(PathBuf::from("ref.fa"), vec![record]).unwrap();
        let mut genie = Genie::default();
        let _ = genie.update(Message::Opened(Ok(Arc::new(reference))));
        genie
    }

    fn typed(genie: &mut Genie, text: &str) {
        let _ = genie.update(Message::LocusEdited(text.to_owned()));
        let _ = genie.update(Message::LocusSubmitted);
    }

    /// The positions at the two edges of the view, at the end of its glide.
    fn span(genie: &Genie) -> (u64, u64) {
        let viewport = genie.session.as_ref().unwrap().destination();
        (viewport.start() as u64, viewport.end() as u64)
    }

    /// Whether the view shows a position close up.
    fn looks_at(genie: &Genie, position: u64) -> bool {
        let (start, end) = span(genie);
        (start..end).contains(&position) && end - start < 10_000
    }

    /// A message shows in the list under the box. So a long message takes no room from the buttons
    /// of the title bar.
    #[test]
    fn locus_messages_show_under_the_box() {
        let mut genie = human_genome();
        for name in ["NM_000546.6:c.215C>G", "chr9"] {
            typed(&mut genie, name);
            let error = genie.locus_error.clone().unwrap();
            assert!(shows(&genie, &error), "{error}");
            let menu = bounds(&genie, "locus-menu");
            assert!(menu.y >= crate::chrome::BAR_HEIGHT, "{menu:?}");
            assert!(menu.width <= crate::chrome::LOCUS_WIDTH, "{menu:?}");
        }
        let _ = genie.update(Message::LocusEdited(String::new()));
        assert!(genie.locus_error.is_none());
    }

    /// The name goes out after a click on the button, and a new text in the box takes the button
    /// away.
    #[test]
    fn variants_without_a_track_offer_to_ask_ensembl() {
        let mut genie = human_genome();
        for name in ["rs6265", "NM_000546.6:c.215C>G", "TP53:p.Pro72Arg"] {
            typed(&mut genie, name);
            assert!(shows(&genie, &format!("No open track has {name}.")));
            assert!(shows(&genie, "Ask Ensembl"), "{name}");
        }
        let _ = genie.update(Message::LocusEdited("TP5".to_owned()));
        assert!(!shows(&genie, "Ask Ensembl"));
        typed(&mut genie, "TP53");
        assert!(!shows(&genie, "Ask Ensembl"));
        // The reference of `opened` is not a human genome.
        let mut other = opened();
        typed(&mut other, "rs6265");
        assert!(shows(&other, "No open track has rs6265."));
        assert!(!shows(&other, "Ask Ensembl"));
    }

    #[test]
    fn answers_of_ensembl_move_the_view_or_explain() {
        let site = |start: u64| genie_formats::ensembl::Site {
            contig: "chr1".to_owned(),
            region: Region::between(start, start + 1),
        };
        let answered = |answer| Message::VariantAnswered("rs6265".to_owned(), answer);
        let mut genie = human_genome();
        typed(&mut genie, "rs6265");
        // An answer without a question changes nothing.
        let _ = genie.update(answered(Ok(vec![site(5_000)])));
        assert!(shows(&genie, "Ask Ensembl"));
        let _ = genie.update(Message::VariantAsked);
        assert!(shows(&genie, "Ensembl: asking…"));
        assert!(!shows(&genie, "Ask Ensembl"));
        let _ = genie.update(answered(Err("Ensembl answered 503.".to_owned())));
        assert!(shows(&genie, "Ensembl answered 503."));
        assert!(shows(&genie, "Ask Ensembl"));
        let _ = genie.update(Message::VariantAsked);
        let _ = genie.update(answered(Ok(Vec::new())));
        assert!(shows(
            &genie,
            "Ensembl has no place for rs6265 on this genome."
        ));
        typed(&mut genie, "rs6265");
        let _ = genie.update(Message::VariantAsked);
        let _ = genie.update(answered(Ok(vec![site(5_000), site(9_000)])));
        assert!(shows(
            &genie,
            "Ensembl has 2 places for rs6265. Type the name of a transcript."
        ));
        typed(&mut genie, "rs6265");
        let _ = genie.update(Message::VariantAsked);
        let _ = genie.update(answered(Ok(vec![site(5_000)])));
        assert!(genie.locus_error.is_none());
        assert!(looks_at(&genie, 5_000), "{:?}", span(&genie));
    }

    /// An answer comes too late when the box has another text by then.
    #[test]
    fn late_answers_of_ensembl_do_not_move_the_view() {
        let mut genie = human_genome();
        typed(&mut genie, "rs6265");
        let _ = genie.update(Message::VariantAsked);
        let _ = genie.update(Message::LocusEdited("chr1:5".to_owned()));
        let before = span(&genie);
        let late = genie_formats::ensembl::Site {
            contig: "chr1".to_owned(),
            region: Region::between(5_000, 5_001),
        };
        let _ = genie.update(Message::VariantAnswered(
            "rs6265".to_owned(),
            Ok(vec![late]),
        ));
        assert_eq!(span(&genie), before);
        assert_eq!(genie.draft.as_deref(), Some("chr1:5"));
    }

    #[test]
    fn links_to_a_view_of_a_page_move_the_view() {
        let mut genie = human_genome();
        typed(
            &mut genie,
            "https://example.org/page.html#genie2=chr1:7000-7100",
        );
        assert!(genie.locus_error.is_none());
        assert!(looks_at(&genie, 7_050), "{:?}", span(&genie));
    }

    #[test]
    fn genomic_names_and_open_transcripts_move_the_view() {
        let mut genie = human_genome();
        typed(&mut genie, "chr1:g.7000A>G");
        assert!(genie.locus_error.is_none());
        assert!(looks_at(&genie, 6_999), "{:?}", span(&genie));
        let name = "GENE1:c.5C>G".to_owned();
        typed(&mut genie, &name);
        let places = vec![(0, Region::between(90, 91)), (0, Region::between(120, 121))];
        let _ = genie.update(Message::VariantPlaced(name.clone(), places));
        assert!(shows(
            &genie,
            "The open transcripts have 2 places for GENE1:c.5C>G. Type the name of a transcript."
        ));
        let place = vec![(0, Region::between(9_000, 9_001))];
        let _ = genie.update(Message::VariantPlaced(name, place));
        assert!(looks_at(&genie, 9_000), "{:?}", span(&genie));
    }

    #[test]
    fn looked_up_names_move_the_view_or_explain() {
        let mut genie = opened();
        let named = genie_core::Named {
            name: "chr2_450".to_owned(),
            contig: 1,
            span: Region::between(100, 200),
        };
        let _ = genie.update(Message::Looked(Some(named), String::new()));
        assert!(shows(&genie, "chr2:101-200"));
        let error = "The name x is not a locus or a feature.".to_owned();
        let _ = genie.update(Message::Looked(None, error.clone()));
        assert!(shows(&genie, &error));
    }

    #[test]
    fn bed_menus_turn_file_colors_off() {
        let mut genie = with_track();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        assert!(shows(&genie, "Use file colors"));
        let _ = genie.update(Message::TrackChanged(0, Change::Colors));
        assert!(!genie.session.as_ref().unwrap().tracks[0].plot.colors);
    }

    #[test]
    fn hovering_a_paired_read_shows_its_mate() {
        use genie_core::alignment::{FIRST, MATE_REVERSE, Mate, PAIRED};
        let mut genie = opened();
        let paired = genie_core::alignment::Alignment {
            flags: PAIRED | MATE_REVERSE | FIRST,
            mate: Some(Mate {
                contig: 0,
                start: 300,
                insert: 330,
            }),
            ..read("pair1", 10)
        };
        add_reads(&mut genie, vec![paired]);
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.0, 5.0))));
        assert!(shows(&genie, "Mate chr1:301 · insert 330 · FR · first"));
    }

    fn spliced(name: &str) -> genie_core::alignment::Alignment {
        use genie_core::alignment::{Op, Tags};
        genie_core::alignment::Alignment {
            cigar: vec![(Op::Match, 10), (Op::Skip, 50), (Op::Match, 10)],
            bases: vec![b'A'; 20],
            tags: Tags {
                xs: Some(Strand::Forward),
                ..Tags::default()
            },
            ..read(name, 10)
        }
    }

    fn with_spliced() -> Genie {
        let mut genie = opened();
        add_reads(&mut genie, vec![spliced("one"), spliced("two")]);
        genie
    }

    fn with_sashimi() -> Genie {
        let mut genie = with_spliced();
        let _ = genie.update(Message::TrackChanged(0, Change::Sashimi));
        genie
    }

    #[test]
    fn hovering_a_junction_shows_its_reads() {
        let mut genie = with_spliced();
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(45.0, 5.0))));
        for line in [
            "Splice junction",
            "chr1:21-70",
            "2 reads · forward strand",
            "Intron 50 bp",
        ] {
            assert!(shows(&genie, line), "{line}");
        }
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(15.0, 5.0))));
        assert!(!shows(&genie, "Splice junction"));
        assert!(!shows(&genie, "CIGAR 10M50N10M"));
        let below = genie_render::alignments::JUNCTION_HEIGHT + 5.0;
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(15.0, below))));
        assert!(shows(&genie, "CIGAR 10M50N10M"));
    }

    /// The labels and the arcs of the Sashimi plot of a track.
    fn sashimi(genie: &Genie, at: usize) -> (Vec<String>, usize, f32) {
        use genie_render::scene::Primitive;
        let session = genie.session.as_ref().unwrap();
        let track = &session.tracks[at];
        let (shapes, _) = super::view::shapes(session, track, false);
        let super::view::Body::Scene(primitives, height) =
            super::view::body(session, track, 0, shapes[0], false)
        else {
            panic!("expected a Sashimi plot");
        };
        let words = primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Label { content, .. } | Primitive::Text { content, .. } => {
                    Some(content.to_string())
                }
                _ => None,
            })
            .collect();
        let arcs = primitives
            .iter()
            .filter(|primitive| matches!(primitive, Primitive::Arc { .. }))
            .count();
        (words, arcs, height.max(shapes[0].height))
    }

    #[test]
    fn sashimi_plots_show_coverage_and_junction_counts() {
        use genie_render::sashimi::{ARCS, HEIGHT};
        let mut genie = with_spliced();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        assert!(shows(&genie, "Sashimi plot"));
        assert!(!shows(&genie, "Arcs ≥"));
        let _ = genie.update(Message::TrackChanged(0, Change::Sashimi));
        assert_eq!(
            sashimi(&genie, 0),
            (vec!["0-2".to_owned(), "2".to_owned()], 1, HEIGHT)
        );
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(45.0, ARCS - 24.0))));
        for line in ["Splice junction", "2 reads · forward strand"] {
            assert!(shows(&genie, line), "{line}");
        }
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        assert!(shows(&genie, "Arcs ≥"));
        assert!(shows(&genie, "Shared scale"));
        let words = "Show the arcs with 5 or more reads";
        assert!(palette_shows(&mut genie, "arcs 5 more", words));
        let _ = genie.update(Message::TrackChanged(0, Change::JunctionReads(5)));
        assert_eq!(sashimi(&genie, 0), (vec!["0-2".to_owned()], 0, HEIGHT));
    }

    /// Long reads with the same splice junctions, within 5 bp, are one isoform. Its row has the
    /// name of the transcript with the same introns, or "novel", and the reads.
    #[test]
    fn isoforms_join_the_reads_of_one_chain_of_junctions() {
        use genie_core::alignment::{Alignment, Op};
        use genie_core::{Feature, Strand};

        let mut genie = opened();
        let spliced = |name: &str, start, cigar: &[(Op, u32)]| Alignment {
            cigar: cigar.to_vec(),
            ..read(name, start)
        };
        let (m, n) = (Op::Match, Op::Skip);
        add_reads(
            &mut genie,
            vec![
                spliced("a1", 60, &[(m, 40), (n, 200), (m, 100)]),
                spliced("a2", 70, &[(m, 30), (n, 200), (m, 50)]),
                spliced("a3", 52, &[(m, 50), (n, 198), (m, 60)]),
                spliced("b1", 60, &[(m, 40), (n, 200), (m, 50), (n, 70), (m, 30)]),
                spliced("b2", 80, &[(m, 20), (n, 200), (m, 50), (n, 70), (m, 30)]),
                spliced("c1", 450, &[(m, 50), (n, 100), (m, 50)]),
                spliced("u1", 700, &[(m, 50)]),
            ],
        );
        let source = Arc::new(Source {
            location: PathBuf::from("/data/genes.bed").into(),
            name: "genes.bed".to_owned(),
            data: None,
            format: Format::Features(FeatureFile::Table {
                kind: Kind::Bed,
                table: genie_formats::table::Table::new(Vec::new()),
                names: Vec::new(),
            }),
        });
        let _ = genie.update(Message::TrackOpened(Ok(source)));
        let region = Region::between(0, 1_000);
        let transcript = Feature::new("ENST1.2", Region::between(50, 450), Strand::Forward)
            .with_blocks(vec![Region::between(50, 100), Region::between(300, 450)])
            .with_label("TX1");
        let genes = genie.session.as_mut().unwrap().tracks.last_mut().unwrap();
        genes.slot.wanted = Some((0, region));
        let loaded = Loaded::features(region, vec![transcript]);
        genes.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        let mut ui = simulator(genie.view());
        ui.click("Isoforms").unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(messages.contains(&Message::TrackChanged(0, Change::Isoforms)));
        let _ = genie.update(Message::TrackChanged(0, Change::Isoforms));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(200.5, 5.0))));
        assert!(shows(&genie, "TX1 ENST1.2 · 3 reads"));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(200.5, 25.0))));
        assert!(
            shows(&genie, "TX1 novel 1 · 2 reads"),
            "a novel isoform takes the gene of a transcript with one of its junctions"
        );
        let session = genie.session.as_ref().unwrap();
        let Some(Content::Reads(pile)) = session.tracks[0].data(0).map(|data| &data.content) else {
            panic!("expected reads");
        };
        let shown = super::view::isoforms(session, 0, pile);
        assert_eq!(shown.features.len(), 2);
        assert_eq!(
            shown.others,
            "1 more isoform with 1 read · 1 read without a splice junction"
        );
        let _ = genie.update(Message::TrackChanged(0, Change::Sashimi));
        let plot = genie.session.as_ref().unwrap().tracks[0].plot;
        assert!(
            plot.sashimi && !plot.isoforms,
            "a Sashimi plot ends the isoforms"
        );
    }

    /// Adds a feature track with features on chr1 from 0 to 1,000.
    fn add_features(genie: &mut Genie, name: &str, features: Vec<genie_core::Feature>) {
        let source = Arc::new(Source {
            location: PathBuf::from(format!("/data/{name}")).into(),
            name: name.to_owned(),
            data: None,
            format: Format::Features(FeatureFile::Table {
                kind: Kind::Bed,
                table: genie_formats::table::Table::new(Vec::new()),
                names: Vec::new(),
            }),
        });
        let _ = genie.update(Message::TrackOpened(Ok(source)));
        let region = Region::between(0, 1_000);
        let track = genie.session.as_mut().unwrap().tracks.last_mut().unwrap();
        track.slot.wanted = Some((0, region));
        track.accept_at(
            0,
            0,
            region,
            Ok(Arc::new(Loaded::features(region, features))),
        );
    }

    /// Isoform rows show the isoforms in view with 1 % or more of the spliced reads in view. Their
    /// junctions first snap to the introns of the open transcripts within 20 bp. A transcript with
    /// an ID names a row before a transcript without one.
    #[test]
    fn isoform_rows_show_the_isoforms_in_view_with_enough_reads() {
        use genie_core::alignment::{Alignment, Op};
        use genie_core::{Feature, Strand};

        let mut genie = opened();
        let (m, n) = (Op::Match, Op::Skip);
        let chain = |name: &str, count: usize, start: u64, cigar: &[(Op, u32)]| {
            (0..count)
                .map(|index| Alignment {
                    cigar: cigar.to_vec(),
                    ..read(&format!("{name}{index}"), start)
                })
                .collect::<Vec<_>>()
        };
        let mut reads = chain("a", 200, 60, &[(m, 40), (n, 200), (m, 100)]);
        reads.extend(chain("s", 2, 60, &[(m, 52), (n, 188), (m, 100)]));
        let two = [(m, 40), (n, 200), (m, 50), (n, 70), (m, 30)];
        reads.extend(chain("c", 3, 60, &two));
        reads.extend(chain("d", 2, 450, &[(m, 50), (n, 100), (m, 50)]));
        reads.extend(chain("e", 4, 700, &[(m, 50), (n, 100), (m, 50)]));
        add_reads(&mut genie, reads);
        let blocks = vec![Region::between(50, 100), Region::between(300, 450)];
        let span = Region::between(50, 450);
        let plain = Feature::new("TX1", span, Strand::Forward).with_blocks(blocks.clone());
        add_features(&mut genie, "refseq.bed", vec![plain]);
        let labeled = Feature::new("ENST1.2", span, Strand::Forward)
            .with_blocks(blocks)
            .with_label("TX1");
        add_features(&mut genie, "gencode.bb", vec![labeled]);
        let _ = genie.update(Message::TrackChanged(0, Change::Isoforms));
        let shown = |genie: &Genie| {
            let session = genie.session.as_ref().unwrap();
            let Some(Content::Reads(pile)) = session.tracks[0].data(0).map(|data| &data.content)
            else {
                panic!("expected reads");
            };
            let shown = super::view::isoforms(session, 0, pile);
            let names: Vec<String> = shown
                .features
                .iter()
                .map(|feature| feature.name().to_owned())
                .collect();
            (names, shown.others)
        };
        assert_eq!(
            shown(&genie),
            (
                vec![
                    "TX1 ENST1.2 · 202 reads".to_owned(),
                    "novel 1 · 4 reads".to_owned(),
                    "TX1 novel 1 · 3 reads".to_owned(),
                ],
                "1 more isoform with 2 reads".to_owned()
            ),
            "2 reads with a junction 12 bp off join TX1, and 2 reads are under 1 % of 211"
        );
        go(&mut genie, "chr1:1-660");
        settle(&mut genie);
        assert_eq!(
            shown(&genie),
            (
                vec![
                    "TX1 ENST1.2 · 202 reads".to_owned(),
                    "TX1 novel 1 · 3 reads".to_owned(),
                ],
                "1 more isoform with 2 reads".to_owned()
            ),
            "the 4 reads after 700 are out of view"
        );
    }

    /// Adds a read track with reads on chr1 from 0 to 1,000 that load with some options.
    fn add_reads_with(
        genie: &mut Genie,
        reads: Vec<genie_core::alignment::Alignment>,
        options: Options,
    ) {
        let _ = genie.update(Message::TrackOpened(Ok(read_source("reads.bam"))));
        let region = Region::between(0, 1_000);
        let track = genie.session.as_mut().unwrap().tracks.last_mut().unwrap();
        track.options = options;
        track.slot.wanted = Some((0, region));
        let mut gather = crate::track::Gather::new(region, 0, options);
        for read in reads {
            gather.add(read);
        }
        let loaded = Loaded::reads(gather, vec![b'A'; 1_000], 0);
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
    }

    /// Long reads in groups by phase, and the transcript TX1 (ENST1.2) with the intron 100-300.
    /// There are 6 reads of TX1, 4 of haplotype 1 and 2 of haplotype 2. 3 reads of haplotype 2
    /// have one more junction that no transcript has. 2 reads of haplotype 1 have a junction of no
    /// transcript, and 1 read has no haplotype.
    fn with_isoform_reads() -> Genie {
        use genie_core::alignment::{Alignment, Op};
        let mut genie = opened();
        let (m, n) = (Op::Match, Op::Skip);
        let mut reads = Vec::new();
        for (name, start, cigar, phases) in [
            (
                "a",
                60,
                vec![(m, 40), (n, 200), (m, 100)],
                vec![Some(1), Some(1), Some(1), Some(1), Some(2), Some(2)],
            ),
            (
                "b",
                60,
                vec![(m, 40), (n, 200), (m, 50), (n, 70), (m, 30)],
                vec![Some(2); 3],
            ),
            ("c", 450, vec![(m, 50), (n, 100), (m, 50)], vec![Some(1); 2]),
            ("d", 700, vec![(m, 50), (n, 100), (m, 50)], vec![None]),
        ] {
            for (index, phase) in phases.into_iter().enumerate() {
                let mut alignment = Alignment {
                    cigar: cigar.clone(),
                    ..read(&format!("{name}{index}"), start)
                };
                alignment.tags.phase = phase;
                reads.push(alignment);
            }
        }
        let options = Options {
            group: Grouping::Phase,
            ..Options::default()
        };
        add_reads_with(&mut genie, reads, options);
        let transcript = Feature::new("ENST1.2", Region::between(50, 450), Strand::Forward)
            .with_blocks(vec![Region::between(50, 100), Region::between(300, 450)])
            .with_label("TX1");
        add_features(&mut genie, "genes.bb", vec![transcript]);
        genie
    }

    #[test]
    fn isoform_tables_list_the_isoforms_in_view_with_the_reads_of_each_group() {
        let mut genie = with_isoform_reads();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        let mut ui = simulator(genie.view());
        ui.click("Isoform table").unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(messages.contains(&Message::Isoforms(Isoforming::Open(0))));
        assert!(palette_shows(
            &mut genie,
            "isoform table",
            "Show the isoform table"
        ));
        let _ = genie.update(Message::Isoforms(Isoforming::Open(0)));
        for words in [
            "Isoforms · reads.bam",
            "3 isoforms in view · 1 with fewer reads",
            "TX1 ENST1.2",
            "known",
            "chr1:61-400",
            "50.0 %",
            "140 bp",
            "TX1 novel 1",
            "new junction",
            "novel 1",
            "Haplotype 1",
            "No haplotype",
            "4 · 66.7 %",
            "2 · 40.0 %",
        ] {
            assert!(shows(&genie, words), "{words}");
        }
        let p = crate::card::p_value(genie_core::methylation::fisher([[0, 6], [3, 2]]));
        assert!(shows(&genie, &p), "the p of TX1 novel 1: {p}");
        assert!(!shows(&genie, "novel 2"));
        let _ = genie.update(Message::Isoforms(Isoforming::All));
        assert!(shows(&genie, "4 isoforms in view"));
        assert!(shows(&genie, "novel 2"));
    }

    /// Reads that start late or stop early show nothing new, so "novel" is not in their name.
    #[test]
    fn an_isoform_that_is_part_of_a_transcript_is_not_novel() {
        let mut genie = with_isoform_reads();
        let transcript = Feature::new("ENST2.1", Region::between(450, 1_000), Strand::Forward)
            .with_blocks(vec![
                Region::between(450, 500),
                Region::between(600, 750),
                Region::between(850, 900),
                Region::between(950, 1_000),
            ])
            .with_label("TX2");
        add_features(&mut genie, "more.bb", vec![transcript]);
        let _ = genie.update(Message::Isoforms(Isoforming::Open(0)));
        let _ = genie.update(Message::Isoforms(Isoforming::All));
        for words in ["TX1 novel 1", "TX2 part 1", "TX2 part 2", "part of a known"] {
            assert!(shows(&genie, words), "{words}");
        }
        assert!(!shows(&genie, "TX2 novel 1"));
    }

    #[test]
    fn isoform_tables_sort_go_to_the_isoforms_and_export_them() {
        let mut genie = with_isoform_reads();
        let _ = genie.update(Message::Isoforms(Isoforming::Open(0)));
        let _ = genie.update(Message::Isoforms(Isoforming::All));
        let _ = genie.update(Message::Isoforms(Isoforming::Sort(3)));
        assert!(shows(&genie, "Reads ▲"));
        let scratch = Scratch::new("isoform-table");
        let path = scratch.file("isoforms", "");
        let export = |genie: &mut Genie, extension: &str| {
            let file = path.with_extension(extension);
            let picked = Isoforming::ExportPicked(Some(file.clone()));
            let _ = genie.update(Message::Isoforms(picked));
            std::fs::read_to_string(file).unwrap()
        };
        let tsv = export(&mut genie, "tsv");
        let mut lines = tsv.lines();
        assert_eq!(
            lines.next(),
            Some(
                "Name\tKind\tChrom\tStart\tEnd\tStrand\tReads\tShare\tExons\tLength\t\
                 Haplotype 1 reads\tHaplotype 1 share\tHaplotype 2 reads\tHaplotype 2 share\t\
                 No haplotype reads\tNo haplotype share\tp"
            )
        );
        let names: Vec<&str> = lines.map(|line| line.split('\t').next().unwrap()).collect();
        assert_eq!(
            names,
            ["novel 2", "novel 1", "TX1 novel 1", "TX1 ENST1.2"],
            "the fewest reads first"
        );
        let bed = export(&mut genie, "bed");
        assert!(
            bed.contains("chr1\t60\t400\tENST1.2\t6\t+\t60\t60\t0\t2\t40,100,\t0,240,\n"),
            "{bed}"
        );
        let gtf = export(&mut genie, "gtf");
        for line in [
            "chr1\tgenie\ttranscript\t61\t400\t.\t+\t.\tgene_id \"TX1\"; transcript_id \
             \"ENST1.2\"; reads \"6\"; kind \"known\";",
            "chr1\tgenie\texon\t301\t400\t.\t+\t.\tgene_id \"TX1\"; transcript_id \"ENST1.2\"; \
             exon_number \"2\";",
            "chr1\tgenie\ttranscript\t451\t650\t.\t.\t.\tgene_id \"novel_1\"; transcript_id \
             \"novel_1\"; reads \"2\"; kind \"new junction\";",
        ] {
            assert!(gtf.lines().any(|known| known == line), "{line}\n{gtf}");
        }
        for _ in 0..2 {
            let _ = genie.update(Message::Isoforms(Isoforming::Sort(3)));
        }
        let _ = genie.update(Message::Isoforms(Isoforming::Go(0)));
        settle(&mut genie);
        assert!(
            shows(&genie, "chr1:27-434"),
            "TX1 ENST1.2 with a tenth of its length at each side"
        );
        let _ = genie.update(Message::TrackChanged(0, Change::Remove));
        assert!(genie.isoforms.is_none());
    }

    /// A cell table of three cells with the columns `orig.ident`, `seurat_clusters` and
    /// `cell_type`.
    fn cell_table() -> Arc<genie_core::samples::Table> {
        let row = |barcode: &str, values: [&str; 3]| {
            (barcode.to_owned(), values.map(str::to_owned).to_vec())
        };
        Arc::new(genie_core::samples::Table::new(
            ["orig.ident", "seurat_clusters", "cell_type"]
                .map(str::to_owned)
                .to_vec(),
            vec![
                row("AAACCCAAGAAACACT-1", ["pbmc", "0", "CD4 T"]),
                row("AAACCCAAGAAACCAT-1", ["pbmc", "2", "B"]),
                row("AAACCCAAGAAACCCA-1", ["pbmc", "0", "CD4 T"]),
            ],
        ))
    }

    /// A read track with the cell table of `cell_table`. Each CD4 T cell has 2 reads, and the B
    /// cell and a barcode that is not a cell have 1 read each. All reads are from 100 to 140.
    fn with_cell_reads() -> Genie {
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(read_source("reads.bam"))));
        let location: Location = PathBuf::from("/data/meta.csv").into();
        let opened = Celling::Opened(0, location, Ok(cell_table()), None);
        let _ = genie.update(Message::Cells(opened));
        let region = Region::between(0, 1_000);
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        let cells = track.cells.as_ref().map(|cells| Arc::clone(&cells.map));
        let mut gather = crate::track::Gather::new(region, 0, track.options).with_cells(cells);
        for (index, barcode) in [
            "AAACCCAAGAAACACT-1",
            "AAACCCAAGAAACACT-1",
            "AAACCCAAGAAACCCA-1",
            "AAACCCAAGAAACCCA-1",
            "AAACCCAAGAAACCAT-1",
            "TTTTTTTTTTTTTTTT-1",
        ]
        .into_iter()
        .enumerate()
        {
            let mut alignment = read(&format!("c{index}"), 100);
            alignment.tags.all.push((*b"CB", barcode.to_owned()));
            gather.add(alignment);
        }
        let loaded = Loaded::reads(gather, vec![b'A'; 1_000], 0);
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        genie
    }

    #[test]
    fn coverage_by_cell_type_shows_a_lane_for_each_cell_type() {
        use genie_render::cells::LANE_HEIGHT;
        use genie_render::scene::Primitive;
        let mut genie = with_cell_reads();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        let mut ui = simulator(genie.view());
        ui.click("Coverage by cell type").unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(messages.contains(&Message::TrackChanged(0, Change::CellLanes)));
        let _ = genie.update(Message::TrackChanged(0, Change::CellLanes));
        let session = genie.session.as_ref().unwrap();
        let track = &session.tracks[0];
        let (shapes, _) = super::view::shapes(session, track, false);
        let super::view::Body::Reads {
            reads: Some((primitives, height)),
            ..
        } = super::view::body(session, track, 0, shapes[0], false)
        else {
            panic!("expected the lanes of the cell types");
        };
        let texts: Vec<String> = primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Text { content, .. } => Some(content.to_string()),
                _ => None,
            })
            .collect();
        assert_eq!(
            texts,
            ["CD4 T · 2 cells", "B · 1 cell", "0-2.0"],
            "4 reads of 2 CD4 T cells are 2 per cell, and the read of no cell does not count"
        );
        assert!((height - 2.0 * LANE_HEIGHT).abs() < 0.5);
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(120.5, 5.0))));
        for line in ["CD4 T", "Coverage 4.0", "2 cells · 2.0 per cell"] {
            assert!(shows(&genie, line), "{line}");
        }
        assert!(palette_shows(
            &mut genie,
            "coverage by cell type",
            "Coverage by cell type"
        ));
        let _ = genie.update(Message::TrackChanged(0, Change::Isoforms));
        let plot = genie.session.as_ref().unwrap().tracks[0].plot;
        assert!(plot.isoforms && !plot.cells, "isoforms end the lanes");
    }

    #[test]
    fn fragment_files_show_the_coverage_of_each_cell_type() {
        use genie_render::scene::Primitive;
        let scratch = Scratch::new("fragments");
        let text = "# id=pbmc\nchr1\t100\t300\tAAACCCAAGAAACACT-1\t1\n\
            chr1\t150\t250\tAAACCCAAGAAACCAT-1\t2\nchr1\t200\t400\tGGGGGGGGGGGGGGGG-1\t1\n";
        let path = scratch.file("pbmc_atac_fragments.tsv", text);
        let source = crate::track::open(path).unwrap();
        assert!(source.has_fragments());
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
        let texts = |genie: &mut Genie| {
            genie.load_now();
            let session = genie.session.as_ref().unwrap();
            let track = &session.tracks[0];
            let (shapes, _) = super::view::shapes(session, track, false);
            let super::view::Body::Scene(primitives, _) =
                super::view::body(session, track, 0, shapes[0], false)
            else {
                panic!("expected the lanes of the fragments");
            };
            primitives
                .iter()
                .filter_map(|primitive| match primitive {
                    Primitive::Text { content, .. } => Some(content.to_string()),
                    _ => None,
                })
                .collect::<Vec<String>>()
        };
        assert_eq!(
            texts(&mut genie),
            ["Fragments", "0-3.0"],
            "one lane of all fragments without a cell table"
        );
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        assert!(shows(&genie, "Cell types…"));
        let _ = genie.update(Message::MenuDismissed);
        let location: Location = PathBuf::from("/data/meta.csv").into();
        let opened = Celling::Opened(0, location, Ok(cell_table()), None);
        let _ = genie.update(Message::Cells(opened));
        assert_eq!(
            texts(&mut genie),
            ["CD4 T · 2 cells", "B · 1 cell", "0-1.0"],
            "the fragment of a barcode that is not a cell does not count"
        );
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(160.5, 5.0))));
        assert!(
            !shows(&genie, "Coverage 1.0"),
            "the name of the track has a row of its own over the lanes"
        );
        let first = genie_render::cells::HEADER + 5.0;
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(160.5, first))));
        for line in ["CD4 T", "Coverage 1.0", "2 cells · 0.50 per cell"] {
            assert!(shows(&genie, line), "{line}");
        }
    }

    /// A track that comes back has its cell table, and a step back also takes back a change of
    /// the table.
    #[test]
    fn undo_brings_back_the_cell_table_of_a_track() {
        let mut genie = with_cell_reads();
        let _ = genie.update(Message::TrackChanged(0, Change::Group(Grouping::Cell)));
        let state = |genie: &Genie| {
            let tracks = &genie.session.as_ref().unwrap().tracks;
            tracks.first().map(|track| {
                let column = track.cells.as_ref().map(|cells| cells.column);
                (column, track.options.group)
            })
        };
        let whole = Some((Some(2), Grouping::Cell));
        assert_eq!(state(&genie), whole);
        let steps = [
            (Message::TrackChanged(0, Change::Remove), None),
            (
                Message::Cells(Celling::Remove(0)),
                Some((None, Grouping::None)),
            ),
            (
                Message::Cells(Celling::Column(0, 1)),
                Some((Some(1), Grouping::Cell)),
            ),
        ];
        for (message, wanted) in steps {
            let turn = |genie: &Genie| {
                let tracks = &genie.session.as_ref().unwrap().tracks;
                tracks.first().map(|track| track.options.turn)
            };
            let _ = genie.update(message);
            assert_eq!(state(&genie), wanted);
            let before = turn(&genie);
            let _ = genie.update(Message::Command(Command::Undo));
            assert_eq!(state(&genie), whole);
            assert_ne!(turn(&genie), before, "earlier loads are old");
            let _ = genie.update(Message::Command(Command::Redo));
            assert_eq!(state(&genie), wanted);
            let _ = genie.update(Message::Command(Command::Undo));
            assert_eq!(state(&genie), whole);
        }
    }

    #[test]
    fn read_menus_open_a_cell_table_and_group_the_reads_by_cell_type() {
        let mut genie = opened();
        add_reads(&mut genie, vec![read("r1", 10)]);
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        let mut ui = simulator(genie.view());
        ui.click("Cell types…").unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(messages.contains(&Message::Cells(Celling::Pick(0))));
        let location: Location = PathBuf::from("/data/meta.csv").into();
        let opened = Celling::Opened(0, location.clone(), Ok(cell_table()), None);
        let _ = genie.update(Message::Cells(opened));
        let cells = |genie: &Genie| {
            let track = &genie.session.as_ref().unwrap().tracks[0];
            let column = track
                .cells
                .as_ref()
                .map(|cells| cells.column_name().to_owned());
            (column, track.options.cells, track.options.group)
        };
        assert_eq!(
            cells(&genie),
            (Some("cell_type".to_owned()), 1, Grouping::None)
        );
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        for words in [
            "Cell types by",
            "seurat_clusters",
            "cell_type",
            "Group by cell type",
        ] {
            assert!(shows(&genie, words), "{words}");
        }
        let _ = genie.update(Message::Cells(Celling::Column(0, 1)));
        assert_eq!(
            cells(&genie),
            (Some("seurat_clusters".to_owned()), 2, Grouping::None)
        );
        let _ = genie.update(Message::TrackChanged(0, Change::Group(Grouping::Cell)));
        assert_eq!(cells(&genie).2, Grouping::Cell);
        assert!(palette_shows(
            &mut genie,
            "cell types cell_type",
            "Cell types by cell_type"
        ));
        assert!(palette_shows(
            &mut genie,
            "remove cell table",
            "Remove the cell table"
        ));
        let named = Some("cell_type".to_owned());
        let session = Celling::Opened(0, location, Ok(cell_table()), named);
        let _ = genie.update(Message::Cells(session));
        assert_eq!(
            cells(&genie).0.as_deref(),
            Some("cell_type"),
            "a session gives the column by its name"
        );
        let _ = genie.update(Message::Cells(Celling::Remove(0)));
        assert_eq!(
            cells(&genie),
            (None, 4, Grouping::None),
            "the reads leave their groups by cell type"
        );
    }

    #[test]
    fn sashimi_plots_can_share_one_scale() {
        let mut genie = opened();
        add_reads(&mut genie, vec![spliced("one"), spliced("two")]);
        let deep = ["a", "b", "c", "d"].map(|name| read(name, 10)).to_vec();
        add_named_reads(&mut genie, "deep.bam", deep);
        for id in [0, 1] {
            let _ = genie.update(Message::TrackChanged(id, Change::Sashimi));
        }
        assert_eq!(sashimi(&genie, 0).0[0], "0-2");
        assert_eq!(sashimi(&genie, 1).0[0], "0-4");
        for id in [0, 1] {
            let _ = genie.update(Message::TrackChanged(id, Change::Link));
        }
        assert_eq!(sashimi(&genie, 0).0[0], "0-4");
        assert_eq!(sashimi(&genie, 1).0[0], "0-4");
    }

    #[test]
    fn junction_arcs_sit_above_the_reads() {
        use genie_render::alignments::{COVERAGE_HEIGHT, JUNCTION_HEIGHT};
        use genie_render::scene::Primitive;
        let mut genie = with_spliced();
        for (mode, rows) in [(Rows::Expanded, 2.0), (Rows::Collapsed, 0.0)] {
            genie.session.as_mut().unwrap().tracks[0].mode = Some(mode);
            let session = genie.session.as_ref().unwrap();
            let track = &session.tracks[0];
            let (shapes, _) = super::view::shapes(session, track, false);
            let lane = JUNCTION_HEIGHT + rows * 10.0;
            assert_eq!(shapes[0].height, COVERAGE_HEIGHT + 1.0 + lane, "{mode:?}");
            let super::view::Body::Reads {
                reads: Some((primitives, height)),
                ..
            } = super::view::body(session, track, 0, shapes[0], false)
            else {
                panic!("expected reads in {mode:?}");
            };
            assert_eq!(height, lane, "{mode:?}");
            let arcs = primitives
                .iter()
                .filter(|primitive| matches!(primitive, Primitive::Arc { .. }))
                .count();
            assert_eq!(arcs, 1, "{mode:?}");
            let top = primitives
                .iter()
                .filter_map(|primitive| match primitive {
                    Primitive::Rect { y, .. } => Some(*y),
                    _ => None,
                })
                .fold(f32::MAX, f32::min);
            assert!(top >= JUNCTION_HEIGHT, "{mode:?} {top}");
        }
    }

    fn methylated(name: &str) -> genie_core::alignment::Alignment {
        use genie_core::modification::{Call, Code, Modifications};
        let code = |code: &str| Code {
            base: b'C',
            code: code.to_owned(),
        };
        let call = |at, code, chance| Call { at, code, chance };
        let mut read = read(name, 10);
        (read.bases[5], read.bases[9]) = (b'C', b'C');
        read.tags.mods = Modifications {
            codes: vec![code("m"), code("h")],
            calls: vec![call(5, 0, 250), call(5, 1, 3), call(9, 0, 20)],
        };
        read
    }

    /// The profile for epigenetics colors the modified bases of new tracks. Reads without such
    /// data, as from a short-read sequencer, stay in the colors of their strands.
    #[test]
    fn reads_without_modification_data_keep_their_colors() {
        use genie_render::scene::{Paint, Primitive};
        let strands = |reads: Vec<genie_core::alignment::Alignment>| {
            let mut genie = opened();
            add_reads(&mut genie, reads);
            let _ = genie.update(Message::TrackChanged(0, Change::Mods));
            let session = genie.session.as_ref().unwrap();
            let track = &session.tracks[0];
            assert!(track.plot.look.mods);
            let (shapes, _) = super::view::shapes(session, track, false);
            let super::view::Body::Reads {
                reads: Some((primitives, _)),
                ..
            } = super::view::body(session, track, 0, shapes[0], false)
            else {
                panic!("expected reads");
            };
            let is_strand = |primitive: &Primitive| {
                matches!(
                    primitive,
                    Primitive::Rect {
                        paint: Paint::Strand(_),
                        ..
                    }
                )
            };
            primitives.iter().any(is_strand)
        };
        assert!(strands(vec![read("plain", 10)]));
        let one_of_two = vec![methylated("meth1"), read("plain", 10)];
        assert!(!strands(one_of_two), "gray shows the reads without data");
    }

    #[test]
    fn reads_show_modification_counts_and_colors() {
        use genie_render::scene::{Paint, Primitive};
        let mut genie = opened();
        add_reads(&mut genie, vec![methylated("meth1")]);
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.0, 5.0))));
        assert!(shows(&genie, "Modified 5mC 1 of 2 · 5hmC 0 of 1"));
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        assert!(shows(&genie, "Color by modification"));
        let _ = genie.update(Message::TrackChanged(0, Change::Mods));
        let session = genie.session.as_ref().unwrap();
        let track = &session.tracks[0];
        assert!(track.plot.look.mods);
        let (shapes, _) = super::view::shapes(session, track, false);
        let super::view::Body::Reads {
            reads: Some((primitives, _)),
            ..
        } = super::view::body(session, track, 0, shapes[0], false)
        else {
            panic!("expected reads");
        };
        let lanes = genie_render::alignments::methylation_height(1);
        let marks: Vec<Paint> = primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Rect {
                    paint: paint @ Paint::Modified(_),
                    y,
                    ..
                } if *y >= lanes => Some(*paint),
                _ => None,
            })
            .collect();
        assert_eq!(marks, [Paint::Modified(253), Paint::Modified(20)]);
    }

    fn with_methylation() -> Genie {
        let mut genie = opened();
        add_reads(&mut genie, vec![methylated("meth1"), methylated("meth2")]);
        let _ = genie.update(Message::TrackChanged(0, Change::Mods));
        genie
    }

    /// With the reads grouped by phase, the methylation difference shows haplotype 1 against
    /// haplotype 2 at each site under the methylation lanes. The card gives the test.
    #[test]
    fn methylation_differences_compare_the_first_two_groups() {
        use genie_render::alignments::methylation_height;

        let phased = |name: String, phase: i64, chance: u8| {
            let mut read = methylated(&name);
            read.tags.phase = Some(phase);
            read.tags.mods.calls[0].chance = chance;
            read
        };
        let mut reads: Vec<_> = (0..8).map(|at| phased(format!("a{at}"), 1, 250)).collect();
        reads.extend((0..8).map(|at| phased(format!("b{at}"), 2, 10)));
        let mut genie = opened();
        add_grouped_reads(&mut genie, "reads.bam", Grouping::Phase, reads);
        let _ = genie.update(Message::TrackChanged(0, Change::Mods));
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        assert!(shows(&genie, "Methylation difference"));
        let _ = genie.update(Message::TrackChanged(0, Change::Difference));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        let Some(Content::Reads(pile)) = track.data(0).map(|data| &data.content) else {
            panic!("expected reads");
        };
        let (groups, differences) = track.methylation_difference(pile).unwrap();
        assert_eq!(groups, ("Haplotype 1".to_owned(), "Haplotype 2".to_owned()));
        let first = differences[0];
        assert!((first.points - 100.0).abs() < 1e-4, "{first:?}");
        assert!((first.p - 2.0 / 12_870.0).abs() < 1e-9, "{first:?}");
        let y = methylation_height(2) + 10.0;
        let x = first.position as f32 + 0.5;
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(x, y))));
        for line in [
            "5mC difference",
            "Haplotype 1: 8 of 8 reads · 100 %",
            "Haplotype 2: 0 of 8 reads · 0 %",
            "Difference +100 points · p = 1.6e-4",
        ] {
            assert!(shows(&genie, line), "{line}");
        }
    }

    /// A read track with three reads of haplotype 1 and three of haplotype 2 from base 11 to base
    /// 50. The first have T at base 21, and the others lack the bases 26 to 28. The track shows
    /// the consensus of each haplotype.
    fn with_consensus() -> Genie {
        let mut genie = opened();
        add_consensus(&mut genie);
        genie
    }

    fn add_consensus(genie: &mut Genie) {
        use genie_core::alignment::Op;
        let mut reads = Vec::new();
        for at in 0..3 {
            let mut first = read(&format!("a{at}"), 10);
            first.bases[10] = b'T';
            first.tags.phase = Some(1);
            let mut second = read(&format!("b{at}"), 10);
            second.cigar = vec![(Op::Match, 15), (Op::Deletion, 3), (Op::Match, 22)];
            second.bases.truncate(37);
            second.tags.phase = Some(2);
            reads.extend([first, second]);
        }
        add_grouped_reads(genie, "reads.bam", Grouping::Phase, reads);
        let _ = genie.update(Message::TrackChanged(0, Change::Consensus));
    }

    /// The consensus of each haplotype has a lane between the coverage and the reads. The card of
    /// a lane tells what most reads of the haplotype have.
    #[test]
    fn each_haplotype_shows_its_consensus_in_a_lane() {
        let mut genie = with_consensus();
        for (x, y, lines) in [
            (
                20.5,
                8.0,
                ["Consensus · Haplotype 1", "A > T · 3 of 3 reads"],
            ),
            (
                26.5,
                25.0,
                ["Consensus · Haplotype 2", "Deletion of 3 bp · 3 of 3 reads"],
            ),
            (
                30.5,
                25.0,
                [
                    "Consensus · Haplotype 2",
                    "A, as in the reference · 3 of 3 reads",
                ],
            ),
            (20.5, 53.0, ["a0", "40 bp · forward strand · MAPQ 60"]),
        ] {
            let _ = genie.update(Message::TrackHovered(0, 0, Some(over(x, y))));
            for line in lines {
                assert!(shows(&genie, line), "{line} at {x}, {y}");
            }
        }
        let fixed = |genie: &Genie| {
            let session = genie.session.as_ref().unwrap();
            let (shapes, _) = super::view::shapes(session, &session.tracks[0], false);
            shapes[0].fixed
        };
        let with = fixed(&genie);
        let _ = genie.update(Message::TrackChanged(0, Change::Consensus));
        assert!((with - fixed(&genie) - 34.0).abs() < 1e-3);
    }

    /// The menu and the palette save the consensus in view while the lanes show. A FASTA file has
    /// the bases of each haplotype. A table has what they change in the reference.
    #[test]
    fn the_consensus_in_view_goes_to_files() {
        let mut genie = with_consensus();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        let mut ui = simulator(genie.view());
        ui.click("Save the consensus…").unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(messages.contains(&Message::Consensus(Agreeing::Save(0))));
        let words = "Save the consensus…";
        assert!(palette_shows(&mut genie, "save the consensus", words));

        let scratch = Scratch::new("app-consensus");
        let save = |genie: &mut Genie, name: &str, saved: &str| {
            let path = scratch.file(name, "");
            let picked = Agreeing::Picked(0, Some(path.clone()));
            let _ = genie.update(Message::Consensus(picked));
            assert!(shows(genie, &format!("Saved {saved}.")), "{saved}");
            std::fs::read_to_string(path.with_file_name(saved)).unwrap()
        };
        go(&mut genie, "chr1:11-50");
        let (first, second) = (
            format!("{}T{}", "A".repeat(10), "A".repeat(29)),
            "A".repeat(37),
        );
        let records = format!(
            ">reads.bam_Haplotype_1_chr1:11-50\n{first}\n\
             >reads.bam_Haplotype_2_chr1:11-50\n{second}\n"
        );
        assert_eq!(save(&mut genie, "both.FA", "both.FA"), records);
        assert_eq!(save(&mut genie, "both", "both.fa"), records);
        let head = "Track\tGroup\tChrom\tPosition\tReference\tConsensus\tReads\tAll reads\n";
        let base = "reads.bam\tHaplotype 1\tchr1\t21\tA\tT\t3\t3\n";
        let gap = "reads.bam\tHaplotype 2\tchr1\t25\tAAAA\tA\t3\t3\n";
        assert_eq!(
            save(&mut genie, "both.tsv", "both.tsv"),
            format!("{head}{base}{gap}")
        );
        go(&mut genie, "chr1:22-61");
        assert_eq!(
            save(&mut genie, "gap.tsv", "gap.tsv"),
            format!("{head}{gap}")
        );
    }

    const NO_CONSENSUS: &str =
        "There is no consensus in view. Zoom in until the reads show, then save it again.";

    #[test]
    fn a_view_without_reads_has_no_consensus_to_save() {
        let mut genie = with_consensus();
        let _ = genie.update(Message::Consensus(Agreeing::Save(0)));
        assert!(genie.notice.is_none());
        let scratch = Scratch::new("app-no-consensus");
        let path = scratch.file("reads.fa", "old");
        go(&mut genie, "chr1:301-400");
        for agreeing in [Agreeing::Save(0), Agreeing::Picked(0, Some(path.clone()))] {
            genie.notice = None;
            let _ = genie.update(Message::Consensus(agreeing));
            assert!(shows(&genie, NO_CONSENSUS));
        }
        assert_eq!(std::fs::read_to_string(&path).unwrap(), "old");
        genie.notice = None;
        let _ = genie.update(Message::Consensus(Agreeing::Picked(0, None)));
        assert!(genie.notice.is_none());
    }

    /// The reads of the last view stay in memory when a wide view hides them.
    #[test]
    fn a_view_that_hides_the_reads_has_no_consensus_to_save() {
        let records = vec![FaiRecord {
            name: "chr1".to_owned(),
            length: 50_000_000,
            offset: 6,
            line_bases: 60,
            line_width: 61,
        }];
        let reference = Reference::fasta(PathBuf::from("big.fa"), records).unwrap();
        let mut genie = Genie::default();
        let _ = genie.update(Message::Opened(Ok(Arc::new(reference))));
        add_consensus(&mut genie);
        // The chr1 of the read file is shorter, and genie tells so.
        genie.notice = None;
        go(&mut genie, "chr1:1-30,000");
        let _ = genie.update(Message::Consensus(Agreeing::Save(0)));
        assert!(genie.notice.is_none());
        go(&mut genie, "chr1:1-30,001");
        let _ = genie.update(Message::Consensus(Agreeing::Save(0)));
        assert!(shows(&genie, NO_CONSENSUS));
    }

    #[test]
    fn the_names_of_records_have_no_commas() {
        let genie = opened();
        let session = genie.session.as_ref().unwrap();
        let last = Region::between(999, 1_000);
        assert_eq!(session.record_text(0, last), "chr1:1000-1000");
        assert_eq!(session.region_text(0, last), "chr1:1,000-1,000");
    }

    /// A read from 100 that spans a repeat of 4 CAG at 120-132 with 20 bases on each side. It has
    /// `extra` more copies as an insertion, and a haplotype when it has one.
    fn repeat_read(name: &str, extra: u32, phase: Option<i64>) -> genie_core::alignment::Alignment {
        use genie_core::alignment::{Op, Tags};
        let mut bases = b"TTGACTTGACTTGACTTGAC".to_vec();
        bases.extend(b"CAG".repeat(4 + extra as usize));
        bases.extend(b"GTTCAGTTCAGTTCAGTTCA");
        let cigar = if extra == 0 {
            vec![(Op::Match, 52)]
        } else {
            vec![(Op::Match, 26), (Op::Insertion, 3 * extra), (Op::Match, 26)]
        };
        genie_core::alignment::Alignment {
            cigar,
            bases,
            tags: Tags {
                phase,
                ..Tags::default()
            },
            ..read(name, 100)
        }
    }

    /// Pins the card of a repeat of CAG.
    fn pin_repeat(genie: &mut Genie, span: Region) {
        let repeat = genie_core::Feature::new("(CAG)4", span, Strand::Unknown);
        genie.pinned = Some(crate::card::Card {
            track: 0,
            contig: "chr1".to_owned(),
            samples: Vec::new(),
            detail: crate::card::Detail::Feature(repeat),
            at: Point::ORIGIN,
            fields: Vec::new(),
            effects: Changes::default(),
        });
    }

    /// The Show copies button on the card of a tandem repeat opens a panel with a row for each
    /// read, by allele. The panel names the read and the copy under the pointer, and it saves the
    /// rows as a table and as an image. It keeps its rows when the view goes away, and closes with
    /// a second click or with a new reference.
    #[test]
    fn the_copies_of_a_repeat_show_in_a_panel() {
        let mut genie = opened();
        let mut reads: Vec<_> = (0..3)
            .map(|at| repeat_read(&format!("a{at}"), 0, Some(1)))
            .collect();
        reads.extend((0..3).map(|at| repeat_read(&format!("b{at}"), 2, Some(2))));
        reads.push(read("far", 500));
        add_named_reads(&mut genie, "reads.bam", reads);
        pin_repeat(&mut genie, Region::between(120, 132));
        let mut ui = simulator(genie.view());
        ui.click("Show copies").unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(messages.contains(&Message::Repeats(Repeating::Open)));
        let _ = genie.update(Message::Repeats(Repeating::Open));
        for words in ["(CAG)n", "chr1:121-132", "6 reads", "Export…"] {
            assert!(shows(&genie, words), "{words}");
        }
        let fetched = |number, bases: &[u8]| {
            Message::Repeats(Repeating::Fetched(number, Ok(Arc::from(bases))))
        };
        let hover = |x, y| Message::Repeats(Repeating::Hover(Some((x, y))));
        let _ = genie.update(fetched(7, b"TTTTTTTTTTTT"));
        let _ = genie.update(hover(20.0, 34.0));
        let first = "a0 · copy 1 CAG · 4 copies · 12 bp · [CAG]4";
        assert!(shows(&genie, first), "there is no row for the reference");
        let _ = genie.update(fetched(0, b"cagcagcaacag"));
        let _ = genie.update(hover(20.0, 20.0));
        let own = "Reference · copy 1 CAG · 4 copies · 12 bp · [CAG]2 [CAA]1 [CAG]1";
        assert!(shows(&genie, own));
        let _ = genie.update(hover(20.0, 50.0));
        let consensus = "Consensus of HP1 · copy 1 CAG · 4 copies · 12 bp · [CAG]4";
        assert!(shows(&genie, consensus));
        let _ = genie.update(hover(20.0, 64.0));
        assert!(shows(&genie, first));
        let _ = genie.update(Message::Repeats(Repeating::Hover(None)));

        let scratch = crate::scratch::Scratch::new("app-repeats");
        let save = |genie: &mut Genie, name: &str| {
            let path = scratch.file(name, "");
            let export = Repeating::ExportPicked(Some(path.clone()));
            let _ = genie.update(Message::Repeats(export));
            std::fs::read_to_string(&path).unwrap()
        };
        let table = save(&mut genie, "copies.tsv");
        let lines: Vec<&str> = table.lines().collect();
        assert_eq!(lines.len(), 10, "{table}");
        assert_eq!(
            lines[1],
            "Reference\t\t\t4\t12\t[CAG]2 [CAA]1 [CAG]1\tAABA\tCAGCAGCAACAG"
        );
        assert_eq!(
            lines[3],
            "reads.bam\tHP2\tconsensus\t6\t18\t[CAG]6\tAAAAAA\tCAGCAGCAGCAGCAGCAG"
        );
        assert_eq!(
            lines[7],
            "reads.bam\tHP2\tb0\t6\t18\t[CAG]6\tAAAAAA\tCAGCAGCAGCAGCAGCAG"
        );
        assert_eq!(
            save(&mut genie, "copies.fa"),
            ">Reference_chr1:121-132 4 CAG\nCAGCAGCAACAG\n\
             >reads.bam_HP1_chr1:121-132 4 CAG\nCAGCAGCAGCAG\n\
             >reads.bam_HP2_chr1:121-132 6 CAG\nCAGCAGCAGCAGCAGCAG\n"
        );
        let picture = save(&mut genie, "copies.svg");
        for words in ["(CAG)n", "HP2 · 6 CAG · 3 reads (6-6)", "chr1:121-132"] {
            assert!(picture.contains(words), "{words}");
        }

        genie.session.as_mut().unwrap().tracks[0].drop_data();
        let _ = genie.update(Message::MenuDismissed);
        assert!(shows(&genie, "6 reads"), "the rows stay");
        let _ = genie.update(Message::Table(Tabling::Open(0)));
        assert!(genie.repeats.is_none(), "one panel shows at a time");
        pin_repeat(&mut genie, Region::between(120, 132));
        let _ = genie.update(Message::Repeats(Repeating::Open));
        assert!(shows(
            &genie,
            "No read in view spans the repeat with 20 bases on each side."
        ));
        let _ = genie.update(Message::Repeats(Repeating::Open));
        assert!(genie.repeats.is_none());
        let _ = genie.update(Message::Repeats(Repeating::Open));
        let _ = genie.update(Message::Opened(Ok(reference())));
        assert!(
            genie.repeats.is_none(),
            "another reference closes the panel"
        );
    }

    /// With reads of more than one track, the name of each allele has the name of its track.
    #[test]
    fn the_copies_of_two_tracks_show_together() {
        let mut genie = opened();
        for (name, extra) in [("child.bam", 3), ("mother.bam", 0)] {
            let reads = (0..2).map(|at| repeat_read(&format!("{name}{at}"), extra, None));
            add_named_reads(&mut genie, name, reads.collect());
        }
        pin_repeat(&mut genie, Region::between(120, 132));
        let _ = genie.update(Message::Repeats(Repeating::Open));
        assert!(shows(&genie, "4 reads"));
        let scratch = crate::scratch::Scratch::new("app-repeat-tracks");
        let path = scratch.file("copies.svg", "");
        let export = Repeating::ExportPicked(Some(path.clone()));
        let _ = genie.update(Message::Repeats(export));
        let picture = std::fs::read_to_string(&path).unwrap();
        for words in [
            "child.bam · Allele 1 · 7 CAG · 2 reads (7-7)",
            "mother.bam · Allele 1 · 4 CAG · 2 reads (4-4)",
        ] {
            assert!(picture.contains(words), "{words}");
        }
    }

    /// The card of a tandem repeat gives the alleles of the reads of each read track, with a
    /// histogram. When the reads have HP tags, it gives them by haplotype. Its Group reads button
    /// groups the reads of the read tracks by the alleles, and a second click stops it.
    #[test]
    fn reads_group_by_the_alleles_of_a_repeat() {
        use crate::track::RepeatKey;

        let mut genie = opened();
        let mut reads: Vec<_> = (0..3)
            .map(|at| repeat_read(&format!("a{at}"), 0, Some(1)))
            .collect();
        reads.extend((0..3).map(|at| repeat_read(&format!("b{at}"), 2, Some(2))));
        reads.push(read("far", 500));
        add_named_reads(&mut genie, "reads.bam", reads.clone());
        let span = Region::between(120, 132);
        let session = genie.session.as_ref().unwrap();
        let fields = super::tracks::repeat_fields(session, 0, span, "CAG");
        let pairs: Vec<(&str, &str)> = fields
            .iter()
            .map(|field| (field.label.as_str(), field.value.as_str()))
            .collect();
        assert_eq!(
            pairs,
            [
                ("Reference", "4 CAG · 12 bp"),
                ("HP1", "4 CAG (4-4) · 3 reads █"),
                ("HP2", "6 CAG (6-6) · 3 reads █"),
            ]
        );
        pin_repeat(&mut genie, span);
        let mut ui = simulator(genie.view());
        ui.click("Group reads").unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(messages.contains(&Message::RepeatGroup));
        let _ = genie.update(Message::RepeatGroup);
        let key = RepeatKey::new(span, "CAG").unwrap();
        let group = |genie: &Genie| genie.session.as_ref().unwrap().tracks[0].options.group;
        assert_eq!(group(&genie), Grouping::Repeat(key));
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        let region = Region::between(0, 1_000);
        track.slot.wanted = Some((0, region));
        let mut gather = crate::track::Gather::new(region, 0, track.options);
        for read in reads {
            gather.add(read);
        }
        let loaded = Loaded::reads(gather, vec![b'A'; 1_000], 0);
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        let Some(Content::Reads(pile)) = track.data(0).map(|data| &data.content) else {
            panic!("expected reads");
        };
        let names: Vec<&str> = pile.groups.iter().map(|(_, name)| name.as_str()).collect();
        assert_eq!(
            names,
            [
                "HP1 · 4 CAG · 3 reads (4-4)",
                "HP2 · 6 CAG · 3 reads (6-6)",
                "Not spanning"
            ]
        );
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        assert!(shows(&genie, "Group by repeat (CAG)"));
        let _ = genie.update(Message::RepeatGroup);
        assert_eq!(group(&genie), Grouping::None);
    }

    /// A reference with a CpG at 1, 5, 9 and so on.
    fn cpg_reference() -> Vec<u8> {
        b"ACGT".repeat(250)
    }

    /// A read of 40 bases from 0 on `cpg_reference` with 5mC calls at the CpGs 1, 5, 9 and 13.
    /// The calls are all methylated or all unmethylated. The read can have a haplotype.
    fn cpg_read(
        name: &str,
        methylated: bool,
        phase: Option<i64>,
    ) -> genie_core::alignment::Alignment {
        use genie_core::alignment::{Op, Tags};
        use genie_core::modification::{Call, Code, Modifications};
        let chance = if methylated { 250 } else { 10 };
        genie_core::alignment::Alignment {
            cigar: vec![(Op::Match, 40)],
            bases: cpg_reference()[..40].to_vec(),
            tags: Tags {
                phase,
                mods: Modifications {
                    codes: vec![Code {
                        base: b'C',
                        code: "m".to_owned(),
                    }],
                    calls: [1, 5, 9, 13]
                        .map(|at| Call {
                            at,
                            code: 0,
                            chance,
                        })
                        .to_vec(),
                },
                ..Tags::default()
            },
            ..read(name, 0)
        }
    }

    /// The names of epialleles tell about the reads and the CpGs in view. Four reads have
    /// methylated calls at the CpGs 1 and 5 only. One of the four ends before the CpG 13.
    #[test]
    fn names_of_epialleles_follow_the_view() {
        use genie_core::alignment::Op;
        let region = Region::between(0, 1_000);
        let options = crate::track::Options {
            group: Grouping::Epiallele(2),
            ..Default::default()
        };
        let mut gather = crate::track::Gather::new(region, 0, options);
        let half = |name: &str| {
            let mut read = cpg_read(name, true, None);
            for call in &mut read.tags.mods.calls[2..] {
                call.chance = 10;
            }
            read
        };
        for at in 0..3 {
            gather.add(half(&format!("h{at}")));
            gather.add(cpg_read(&format!("u{at}"), false, None));
        }
        let mut short = half("short");
        (short.cigar, short.bases) = (vec![(Op::Match, 12)], cpg_reference()[..12].to_vec());
        short.tags.mods.calls.pop();
        gather.add(short);
        let loaded = Loaded::reads(gather, cpg_reference(), 0);
        let Content::Reads(pile) = &loaded.content else {
            panic!("expected reads");
        };
        let first = |start, end| {
            let view = Region::between(start, end);
            let names = |groups: &[(usize, String)]| -> Vec<String> {
                groups.iter().map(|(_, name)| name.clone()).collect()
            };
            // An image packs the reads of its view again, and its names are the same.
            let (shown, drawn) = (names(&pile.groups_in(view)), names(&pile.packed(view).2));
            assert_eq!(shown.len(), 2);
            assert!(drawn.is_empty() || drawn == shown, "{shown:?} {drawn:?}");
            shown[0].clone()
        };
        assert_eq!(pile.groups[0].1, "Epiallele 1 · 53 % methylated · 4 reads");
        assert_eq!(first(0, 1_000), pile.groups[0].1);
        assert_eq!(first(0, 8), "Epiallele 1 · 100 % methylated · 4 reads");
        assert_eq!(first(13, 30), "Epiallele 1 · 0 % methylated · 3 reads");
        assert_eq!(first(30, 40), "Epiallele 1 · 3 reads");
        assert_eq!(first(500, 600), "Epiallele 1 · 0 reads");
    }

    /// Group by epiallele puts the reads in rows by their CpG pattern, the most methylated first.
    /// The names of the rows give the reads of each haplotype and Fisher's exact test. The
    /// methylation lanes compare the epialleles, and a read card gives the epiallele of the read.
    /// The menu and the palette set the number of epialleles.
    #[test]
    fn reads_group_by_epiallele_with_their_haplotypes() {
        use genie_core::alignment::Op;
        use genie_core::methylation::fisher;
        use genie_render::alignments::{GROUP_GAP, methylation_height};

        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(read_source("reads.bam"))));
        let _ = genie.update(Message::TrackChanged(0, Change::Mods));
        let track = genie.session.as_mut().unwrap().tracks.last_mut().unwrap();
        track.options.group = Grouping::Epiallele(2);
        let region = Region::between(0, 1_000);
        track.slot.wanted = Some((0, region));
        let mut gather = crate::track::Gather::new(region, 0, track.options);
        let methylated = (0..6).map(|at| cpg_read(&format!("m{at}"), true, Some(1)));
        let mut reads: Vec<_> = methylated.collect();
        reads.push(cpg_read("m6", true, Some(2)));
        reads.extend((0..6).map(|at| cpg_read(&format!("u{at}"), false, Some(2))));
        let mut short = cpg_read("short", true, None);
        (short.cigar, short.bases) = (vec![(Op::Match, 4)], cpg_reference()[..4].to_vec());
        reads.push(short);
        for read in reads {
            gather.add(read);
        }
        let loaded = Loaded::reads(gather, cpg_reference(), 0);
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        let Some(Content::Reads(pile)) = track.data(0).map(|data| &data.content) else {
            panic!("expected reads");
        };
        let p = crate::card::p_value(fisher([[6, 1], [0, 6]]));
        let names: Vec<String> = pile.groups.iter().map(|(_, name)| name.clone()).collect();
        assert_eq!(
            names,
            [
                format!("Epiallele 1 · 100 % methylated · 7 reads · HP1 6, HP2 1 · p = {p}"),
                format!("Epiallele 2 · 0 % methylated · 6 reads · HP1 0, HP2 6 · p = {p}"),
                "No epiallele".to_owned(),
            ]
        );
        let (_, lanes) = track.methylation_lanes(pile);
        let labels: Vec<Option<&str>> = lanes.iter().map(|(label, _)| label.as_deref()).collect();
        let names = ["Epiallele 1", "Epiallele 2", "No epiallele"];
        assert_eq!(labels, names.map(Some));
        let y = methylation_height(3) + GROUP_GAP + 2.0;
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.0, y))));
        assert!(shows(&genie, "Epiallele 1"));
        let _ = genie.update(Message::TrackHovered(0, 0, None));
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        assert!(shows(&genie, "Group by epiallele"));
        assert!(shows(&genie, "Epialleles"));
        let _ = genie.update(Message::TrackChanged(0, Change::Epialleles(3)));
        let group = |genie: &Genie| genie.session.as_ref().unwrap().tracks[0].options.group;
        assert_eq!(group(&genie), Grouping::Epiallele(3));
        assert!(palette_shows(
            &mut genie,
            "4 epialleles",
            "Show 4 epialleles"
        ));
        let _ = genie.update(Message::TrackChanged(
            0,
            Change::Group(Grouping::Epiallele(3)),
        ));
        assert_eq!(group(&genie), Grouping::None);
    }

    /// A read of a skipped exon from 10 to 100, with the junctions 20-50 and 60-90. When it skips
    /// the exon, it has the junction 20-90. The read can have a haplotype.
    fn exon_read(name: &str, skip: bool, phase: Option<i64>) -> genie_core::alignment::Alignment {
        use genie_core::alignment::{Op, Tags};
        let cigar = if skip {
            vec![(Op::Match, 10), (Op::Skip, 70), (Op::Match, 10)]
        } else {
            vec![
                (Op::Match, 10),
                (Op::Skip, 30),
                (Op::Match, 10),
                (Op::Skip, 30),
                (Op::Match, 10),
            ]
        };
        let bases = if skip { 20 } else { 30 };
        genie_core::alignment::Alignment {
            cigar,
            bases: vec![b'A'; bases],
            tags: Tags {
                xs: Some(Strand::Forward),
                phase,
                ..Tags::default()
            },
            ..read(name, 10)
        }
    }

    /// 8 reads with the exon and 2 without it, or with `swap` 2 with it and 8 without it.
    fn exon_reads(
        prefix: &str,
        swap: bool,
        phase: Option<i64>,
    ) -> Vec<genie_core::alignment::Alignment> {
        let (with, without) = if swap { (2, 8) } else { (8, 2) };
        let with = (0..with).map(|at| exon_read(&format!("{prefix}in{at}"), false, phase));
        let without = (0..without).map(|at| exon_read(&format!("{prefix}out{at}"), true, phase));
        with.chain(without).collect()
    }

    /// A read track grouped by phase. Haplotype 1 has the reads of `exon_reads`, and haplotype 2
    /// has the swapped reads.
    fn with_exon_groups() -> Genie {
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(read_source("reads.bam"))));
        let track = genie.session.as_mut().unwrap().tracks.last_mut().unwrap();
        track.options.group = Grouping::Phase;
        let region = Region::between(0, 1_000);
        track.slot.wanted = Some((0, region));
        let mut gather = crate::track::Gather::new(region, 0, track.options);
        let mut reads = exon_reads("a", false, Some(1));
        reads.extend(exon_reads("b", true, Some(2)));
        for read in reads {
            gather.add(read);
        }
        let loaded = Loaded::reads(gather, vec![b'A'; 1_000], 0);
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        genie
    }

    /// With the reads grouped by phase, the splicing difference compares haplotype 1 with
    /// haplotype 2 at each junction. The arcs take the colors of the difference, and the card
    /// shows the PSI of each group and p. The splicing table lists the junctions in view.
    #[test]
    fn splicing_differences_compare_the_first_two_groups() {
        use crate::track::Splice;
        use genie_core::methylation::fisher;
        use genie_render::alignments::ArcLook;
        use genie_render::scene::Paint;

        let mut genie = with_exon_groups();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        assert!(shows(&genie, "Splicing difference"));
        assert!(!shows(&genie, "Splicing table"));
        let _ = genie.update(Message::TrackChanged(0, Change::Splicing(Splice::Groups)));
        let session = genie.session.as_ref().unwrap();
        let shown = super::view::shown_splicing(session, &session.tracks[0], 0).unwrap();
        let (groups, differences) = &*shown;
        assert_eq!(
            *groups,
            ("Haplotype 1".to_owned(), "Haplotype 2".to_owned())
        );
        let spans: Vec<Region> = differences.iter().map(|change| change.span).collect();
        let skip = Region::between(20, 90);
        assert_eq!(
            spans,
            [Region::between(20, 50), skip, Region::between(60, 90)]
        );
        assert_eq!(
            (differences[1].reads, differences[1].totals),
            ([2, 8], [10, 10])
        );
        let Some(Content::Reads(pile)) = session.tracks[0].data(0).map(|data| &data.content) else {
            panic!("expected reads");
        };
        let looks = super::view::splice_looks(&pile.junctions, differences);
        let look = |paint, words: &str| {
            Some(ArcLook {
                paint,
                words: words.to_owned(),
            })
        };
        assert_eq!(
            looks,
            [
                look(Paint::Change(60), "+60"),
                look(Paint::Change(-60), "\u{2212}60"),
                look(Paint::Change(60), "+60")
            ]
        );
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(55.0, 4.0))));
        let p = crate::card::p_value(fisher([[2, 8], [8, 2]]));
        for line in [
            "Splice junction",
            "10 reads · forward strand",
            "Haplotype 1: 2 of 10 reads · PSI 20 %",
            "Haplotype 2: 8 of 10 reads · PSI 80 %",
            &format!("Difference \u{2212}60 points · p = {p}"),
        ] {
            assert!(shows(&genie, line), "{line}");
        }
        let _ = genie.update(Message::TrackHovered(0, 0, None));
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        assert!(shows(&genie, "Splicing table"));
        let _ = genie.update(Message::Splicing(Splicing::Open(0)));
        for words in [
            "Splicing · reads.bam",
            "3 junctions · 3 differ",
            "Haplotype 1 − Haplotype 2",
            "chr1:21-50",
            "8 of 10",
            "80.0 %",
            "+60.0",
            "chr1:21-90",
            "2 of 10",
        ] {
            assert!(shows(&genie, words), "{words}");
        }
        let scratch = crate::scratch::Scratch::new("app-splices");
        let path = scratch.file("splices.tsv", "");
        let _ = genie.update(Message::Splicing(Splicing::ExportPicked(Some(
            path.clone(),
        ))));
        let text = std::fs::read_to_string(&path).unwrap();
        let head = "Chrom\tStart\tEnd\tStrand\tHaplotype 1 reads\tHaplotype 1 site reads\t";
        assert!(text.starts_with(head), "{text}");
        assert!(
            text.contains("chr1\t21\t90\t+\t2\t10\t20.00\t8\t10\t80.00\t-60.0\t"),
            "{text}"
        );
        let saved = genie.saved().unwrap();
        assert_eq!(saved.tracks[0].plot.splicing, Some(Splice::Groups));
        let _ = genie.update(Message::TrackChanged(0, Change::Splicing(Splice::Groups)));
        assert_eq!(
            genie.session.as_ref().unwrap().tracks[0].plot.splicing,
            None
        );
    }

    /// A read track compares its splicing with another read track. The card names the two
    /// tracks, the palette offers it, and sessions keep the other track. The comparison ends
    /// when the other track closes.
    #[test]
    fn read_tracks_compare_their_splicing_with_another_track() {
        use crate::track::Splice;

        let mut genie = opened();
        add_named_reads(&mut genie, "tumor.bam", exon_reads("t", false, None));
        add_named_reads(&mut genie, "normal.bam", exon_reads("n", true, None));
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        assert!(shows(&genie, "Compare splicing with"));
        assert!(!shows(&genie, "Splicing difference"));
        let words = "Compare the splicing with normal.bam";
        assert!(palette_shows(&mut genie, "compare splicing normal", words));
        let _ = genie.update(Message::TrackChanged(0, Change::Splicing(Splice::Track(1))));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(55.0, 19.0))));
        for line in [
            "2 reads · forward strand",
            "tumor.bam: 2 of 10 reads · PSI 20 %",
            "normal.bam: 8 of 10 reads · PSI 80 %",
        ] {
            assert!(shows(&genie, line), "{line}");
        }
        let _ = genie.update(Message::TrackHovered(0, 0, None));
        let words = "Stop comparing the splicing with normal.bam";
        assert!(palette_shows(&mut genie, "stop splicing normal", words));
        let saved = genie.saved().unwrap();
        assert_eq!(saved.tracks[0].splice_with, Some(1));
        assert_eq!(saved.tracks[0].plot.splicing, None);
        let mut restored = Genie::default();
        let _ = restored.restore(saved);
        let _ = restored.update(Message::Opened(Ok(reference())));
        for name in ["tumor.bam", "normal.bam"] {
            let _ = restored.update(Message::TrackOpened(Ok(read_source(name))));
        }
        let session = restored.session.as_ref().unwrap();
        let normal = session.tracks[1].id;
        assert_eq!(session.tracks[0].plot.splicing, Some(Splice::Track(normal)));
        let _ = genie.update(Message::TrackChanged(1, Change::Remove));
        assert_eq!(
            genie.session.as_ref().unwrap().tracks[0].plot.splicing,
            None
        );
    }

    /// The menu of a read track compares its depth with another read track. The ratio track
    /// comes after the first one, and its card shows a bin or a segment. Sessions keep its two
    /// read tracks, and the menu removes it again.
    #[test]
    fn read_tracks_compare_their_depth_in_a_ratio_track() {
        use genie_core::depth::{Bin, Segment};
        let mut genie = opened();
        for name in ["tumor.bam", "normal.bam"] {
            let _ = genie.update(Message::TrackOpened(Ok(read_source(name))));
        }
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        assert!(shows(&genie, "Compare depth with"));
        assert!(shows(&genie, "normal.bam"));
        let words = "Compare the depth with normal.bam";
        assert!(palette_shows(&mut genie, "compare depth normal", words));
        let _ = genie.update(Message::Depth(0, 1));
        let words = "Remove the depth ratio with normal.bam";
        assert!(palette_shows(
            &mut genie,
            "remove depth ratio normal",
            words
        ));
        let names = |genie: &Genie| -> Vec<String> {
            let session = genie.session.as_ref().unwrap();
            session
                .tracks
                .iter()
                .map(|track| track.name.clone())
                .collect()
        };
        assert_eq!(
            names(&genie),
            ["tumor.bam", "tumor.bam / normal.bam", "normal.bam"]
        );
        let ratio = &genie.session.as_ref().unwrap().tracks[1];
        let id = ratio.id;
        assert_eq!(ratio.options.depths, Some((0, 1)));
        let region = Region::between(0, 1_000);
        let bin = Bin {
            span: Region::between(100, 200),
            first: 1.5,
            second: 1.0,
            ratio: 1.5_f64.log2(),
        };
        let segment = Segment {
            span: region,
            bins: 10,
            mean: 0.0,
        };
        let ratios = crate::track::Ratios {
            bins: vec![bin],
            segments: vec![segment],
            reads: true,
            step: 1,
        };
        let track = &mut genie.session.as_mut().unwrap().tracks[1];
        track.slot.wanted = Some((0, region));
        let loaded = Loaded {
            options: track.options,
            ..Loaded::ratios(region, ratios)
        };
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        let x = genie.session.as_ref().unwrap().viewport.to_px(150.0) as f32;
        let _ = genie.update(Message::TrackHovered(id, 0, Some(over(x, 44.2))));
        for line in [
            "Depth ratio",
            "log2 ratio 0.58",
            "Depth over usual 1.50 / 1.00",
            "Reads that start in the bin",
        ] {
            assert!(shows(&genie, line), "{line}");
        }
        let _ = genie.update(Message::TrackHovered(id, 0, Some(over(x * 3.0, 60.0))));
        for line in ["Segment", "Mean log2 ratio 0.00", "10 bins · 1,000 bp"] {
            assert!(shows(&genie, line), "{line}");
        }
        let _ = genie.update(Message::TrackHovered(id, 0, None));
        let saved = genie.saved().unwrap();
        assert_eq!(saved.tracks[1].depths, Some((0, 2)));
        assert_eq!(
            saved.tracks[1].name.as_deref(),
            Some("tumor.bam / normal.bam")
        );
        let mut restored = Genie::default();
        let _ = restored.restore(saved);
        let _ = restored.update(Message::Opened(Ok(reference())));
        for name in ["tumor.bam", "normal.bam"] {
            let _ = restored.update(Message::TrackOpened(Ok(read_source(name))));
        }
        assert_eq!(
            names(&restored),
            ["tumor.bam", "tumor.bam / normal.bam", "normal.bam"]
        );
        let session = restored.session.as_ref().unwrap();
        let (tumor, normal) = (session.tracks[0].id, session.tracks[2].id);
        assert_eq!(session.tracks[1].options.depths, Some((tumor, normal)));
        let _ = genie.update(Message::Depth(0, 1));
        assert_eq!(names(&genie), ["tumor.bam", "normal.bam"]);
        let _ = genie.update(Message::Depth(0, 1));
        let _ = genie.update(Message::TrackChanged(1, Change::Remove));
        let ratio = &genie.session.as_ref().unwrap().tracks[1];
        assert_eq!(ratio.options.depths, None);
    }

    /// A depth ratio track first, with the read tracks tumor.bam and normal.bam after it.
    fn with_ratio() -> Genie {
        let mut genie = opened();
        let assembly = &genie.session.as_ref().unwrap().reference.assembly;
        let key = "depth ratio 0".to_owned();
        let ratio = crate::track::depth_ratio(assembly, "tumor.bam / normal.bam", key);
        let _ = genie.update(Message::TrackOpened(Ok(Arc::new(ratio))));
        for name in ["tumor.bam", "normal.bam"] {
            let _ = genie.update(Message::TrackOpened(Ok(read_source(name))));
        }
        genie.session.as_mut().unwrap().tracks[0].options.depths = Some((1, 2));
        genie
    }

    /// The menu of a depth ratio track takes a typed range of log2 ratios, from minus the number
    /// to the number. The default range is ±2.
    #[test]
    fn ratio_menus_take_a_typed_range() {
        let mut genie = with_ratio();
        let at = Point::new(100.0, 40.0);
        let range = |genie: &Genie| genie.session.as_ref().unwrap().tracks[0].plot.range;
        let _ = genie.update(Message::TrackMenu(0, at));
        assert_eq!(genie.range_draft, Some(("-2".to_owned(), "2".to_owned())));
        assert!(shows(&genie, "Range ±"));
        assert!(shows(&genie, "Default range (±2)"));
        let _ = genie.update(Message::Range(0, Ranging::Max("3".to_owned())));
        let _ = genie.update(Message::Range(0, Ranging::Fix));
        let fixed = Scale {
            min: -3.0,
            max: 3.0,
        };
        assert_eq!(range(&genie), Some(fixed));
        let _ = genie.update(Message::TrackMenu(0, at));
        assert_eq!(genie.range_draft, Some(("-3".to_owned(), "3".to_owned())));
        let _ = genie.update(Message::Range(0, Ranging::Max("-1".to_owned())));
        let _ = genie.update(Message::Range(0, Ranging::Fix));
        assert!(shows(&genie, "Type a number larger than 0."));
        assert_eq!(range(&genie), Some(fixed));
        let _ = genie.update(Message::TrackMenu(0, at));
        let _ = genie.update(Message::Range(0, Ranging::Auto));
        assert_eq!(range(&genie), None);
        let _ = genie.update(Message::TrackSettings(0));
        assert!(shows(&genie, "Range ±"));
    }

    fn read_source(name: &str) -> Arc<Source> {
        Arc::new(Source {
            location: PathBuf::from(format!("/data/{name}")).into(),
            name: name.to_owned(),
            data: None,
            format: Format::Reads(ReadFile {
                index: crate::track::reads::Reads::Bam(genie_formats::bai::Index::default()),
                contigs: vec!["chr1".to_owned()],
                lengths: vec![1_000],
                samples: Vec::new(),
            }),
        })
    }

    /// A file for another genome has other lengths of the contigs. Its data would show at wrong
    /// places without a sign of that.
    #[test]
    fn a_file_for_another_genome_shows_the_two_lengths() {
        let reads = |length: u64| {
            let mut source = Arc::into_inner(read_source("reads.bam")).unwrap();
            if let Format::Reads(file) = &mut source.format {
                file.lengths = vec![length];
            }
            Arc::new(source)
        };
        let chip = |own: &str| format!("chr1 has {own} bases in this file and 1,000 here");
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(reads(1_000))));
        assert!(genie.notice.is_none());
        assert!(!shows(&genie, &chip("1,000")));

        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(reads(1_200))));
        assert!(shows(&genie, &chip("1,200")));
        let words = &genie.notice.as_ref().unwrap().text;
        assert_eq!(
            words,
            "reads.bam can be for another genome, with its data at wrong places here. Its chr1 \
             has 1,200 bases, and chr1 of the open genome has 1,000."
        );
        // Without a length in the file, genie cannot tell.
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(reads(0))));
        assert!(genie.notice.is_none());
        go(&mut genie, "chr2:1-100");
        assert!(!shows(&genie, &chip("0")));
    }

    #[test]
    fn the_read_menu_picks_the_modification_of_the_lane() {
        let mut genie = with_methylation();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        for item in ["Show 5mC", "Show 5hmC"] {
            assert!(shows(&genie, item), "{item}");
        }
        let _ = genie.update(Message::TrackChanged(0, Change::Modification(1)));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.modification.as_deref(), Some("5hmC"));
        let saved = genie.saved().unwrap();
        assert_eq!(saved.tracks[0].modification.as_deref(), Some("5hmC"));
        let mut restored = opened();
        restored.restoring = Some(saved);
        restored.waiting = 1;
        add_reads(&mut restored, vec![methylated("meth1")]);
        let track = &restored.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.modification.as_deref(), Some("5hmC"));
        assert!(track.plot.look.mods);
    }

    #[test]
    fn methylation_lanes_sit_above_the_reads_and_give_site_cards() {
        use genie_render::alignments::methylation_height;
        let mut genie = opened();
        add_reads(&mut genie, vec![methylated("meth1"), methylated("meth2")]);
        let height = |genie: &Genie| {
            let session = genie.session.as_ref().unwrap();
            super::view::shapes(session, &session.tracks[0], false)
                .1
                .height
        };
        let plain = height(&genie);
        let _ = genie.update(Message::TrackChanged(0, Change::Mods));
        assert!((height(&genie) - plain - methylation_height(1)).abs() < 0.01);
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(15.5, 5.0))));
        for line in ["5mC", "Modified 2 of 2 reads · 100 %", "5hmC 0 of 2 reads"] {
            assert!(shows(&genie, line), "{line}");
        }
        let below = methylation_height(1) + 5.0;
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.0, below))));
        assert!(shows(&genie, "CIGAR 40M"));
    }

    #[test]
    fn read_menus_group_by_phase_or_strand() {
        let mut genie = with_reads();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        for item in ["Group by phase", "Group by strand"] {
            assert!(shows(&genie, item), "{item}");
        }
        let _ = genie.update(Message::TrackChanged(0, Change::Group(Grouping::Strand)));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.options.group, Grouping::Strand);
    }

    #[test]
    fn read_menus_set_a_mapq_floor_and_show_more_kinds_of_reads() {
        let mut genie = with_reads();
        let _ = genie.update(Message::TrackMenu(0, Point::new(20.5, 200.0)));
        for text in [
            "MAPQ ≥",
            "Show secondary reads",
            "Show supplementary reads",
            "Show QC-failed reads",
        ] {
            assert!(shows(&genie, text), "{text}");
        }
        let mut ui = simulator(genie.view());
        ui.click("20").unwrap();
        let floor = Message::TrackChanged(0, Change::Mapq(20));
        assert!(ui.into_messages().any(|message| message == floor));
        let _ = genie.update(floor);
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.options.mapq, 20);
    }

    #[test]
    fn read_menus_sort_at_the_clicked_base() {
        let mut genie = with_reads();
        let _ = genie.update(Message::TrackMenu(0, Point::new(20.5, 200.0)));
        assert!(shows(&genie, "Sort by base at 21"));
        let _ = genie.update(Message::TrackChanged(0, Change::Sort(0, 20)));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.slot.order.as_ref().map(|(at, _)| *at), Some(20));
    }

    #[test]
    fn read_menus_sort_the_panel_under_the_pointer() {
        let mut genie = with_reads();
        go(&mut genie, "chr1:1-100 chr1:501-600");
        let region = Region::between(0, 1_000);
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot_mut(1).wanted = Some((0, region));
        let mut gather = crate::track::Gather::new(region, 0, Options::default());
        gather.add(read("read9", 510));
        let loaded = Loaded::reads(gather, vec![b'A'; 1_000], 0);
        track.accept_at(1, 0, region, Ok(Arc::new(loaded)));
        let x = 500.5 + 20.0 * 4.995 + 2.5;
        let _ = genie.update(Message::TrackMenu(0, Point::new(x, 200.0)));
        assert!(shows(&genie, "Sort by base at 521"));
        let _ = genie.update(Message::TrackChanged(0, Change::Sort(1, 520)));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.slot(1).order.as_ref().map(|(at, _)| *at), Some(520));
        assert!(track.slot.order.is_none());
    }

    #[test]
    fn read_menus_turn_pair_colors_off_and_on() {
        let mut genie = with_reads();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        assert!(shows(&genie, "Color unusual pairs"));
        let _ = genie.update(Message::TrackChanged(0, Change::Pairs));
        assert!(!genie.session.as_ref().unwrap().tracks[0].plot.look.pairs);
    }

    #[test]
    fn read_menus_view_the_mates_of_a_pair_on_one_row() {
        let mut genie = with_reads();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        let mut ui = simulator(genie.view());
        ui.click("View as pairs").unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(messages.contains(&Message::TrackChanged(0, Change::Toggle(Toggle::Mates))));
        let _ = genie.update(Message::TrackChanged(0, Change::Toggle(Toggle::Mates)));
        assert!(genie.session.as_ref().unwrap().tracks[0].options.mates);
    }

    #[test]
    fn toggling_a_filter_reloads_the_reads() {
        let mut genie = with_reads();
        let _ = genie.update(Message::TrackChanged(0, Change::Toggle(Toggle::Duplicates)));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert!(track.options.duplicates);
        assert!(track.slot.wanted.is_some());
    }

    fn with_gff() -> Genie {
        let mut genie = opened();
        let source = Arc::new(Source {
            location: PathBuf::from("/data/genes.gff3.gz").into(),
            name: "genes.gff3.gz".to_owned(),
            data: None,
            format: Format::Features(FeatureFile::Indexed {
                kind: Kind::Gff,
                index: Index::default(),
            }),
        });
        let _ = genie.update(Message::TrackOpened(Ok(source)));
        genie
    }

    fn methyl_source() -> Arc<Source> {
        Arc::new(Source {
            location: PathBuf::from("/data/calls.bedMethyl").into(),
            name: "calls.bedMethyl".to_owned(),
            data: None,
            format: Format::Signal(SignalFile::BedMethylTable {
                table: genie_formats::table::Table::new(Vec::new()),
                codes: vec!["5mC".to_owned(), "5hmC".to_owned()],
            }),
        })
    }

    fn methyl_named(name: &str) -> Arc<Source> {
        Arc::new(Source {
            location: PathBuf::from(format!("/data/{name}")).into(),
            name: name.to_owned(),
            data: None,
            format: Format::Signal(SignalFile::BedMethylTable {
                table: genie_formats::table::Table::new(Vec::new()),
                codes: vec!["5mC".to_owned()],
            }),
        })
    }

    /// Two folders of bedMethyl tracks compare as two groups. The counts of the tracks of each
    /// folder add up at each site, also in views of more than one base for a pixel.
    #[test]
    fn bedmethyl_folders_compare_as_two_groups() {
        use super::track_list::Foldering;
        use genie_core::methylation::Site;
        use genie_render::signal::Operation;

        let mut genie = opened();
        for name in ["t1.bedMethyl", "t2.bedMethyl", "n1.bedMethyl"] {
            let _ = genie.update(Message::TrackOpened(Ok(methyl_named(name))));
        }
        let ids: Vec<u64> = genie
            .session
            .as_ref()
            .unwrap()
            .tracks
            .iter()
            .map(|track| track.id)
            .collect();
        for (id, folder) in [(ids[0], "Tumor"), (ids[1], "Tumor"), (ids[2], "Normal")] {
            let _ = genie.update(Message::Folder(folder.to_owned(), Foldering::Add(id)));
        }
        let region = Region::between(0, 1_000);
        for (id, modified, total) in [(ids[0], 9, 10), (ids[1], 6, 10), (ids[2], 2, 20)] {
            let tracks = &mut genie.session.as_mut().unwrap().tracks;
            let track = tracks.iter_mut().find(|track| track.id == id).unwrap();
            track.slot.wanted = Some((0, region));
            let sites = vec![Site {
                position: 20,
                modified,
                total,
            }];
            let loaded = Loaded::methylation(region, sites, 4);
            track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        }
        let _ = genie.update(Message::TrackChanged(ids[0], Change::Compare(Some(ids[2]))));
        let _ = genie.update(Message::TrackMenu(ids[0], Point::new(100.0, 200.0)));
        assert!(shows(&genie, "Methylation difference"));
        let _ = genie.update(Message::MenuDismissed);
        let methylation = Change::Operation(Operation::Methylation);
        let _ = genie.update(Message::TrackChanged(ids[0], methylation));
        let session = genie.session.as_ref().unwrap();
        let tumor = session
            .tracks
            .iter()
            .find(|track| track.id == ids[0])
            .unwrap();
        let (groups, differences) = super::view::group_difference(session, tumor, 0).unwrap();
        assert_eq!(groups, ("Tumor".to_owned(), "Normal".to_owned()));
        assert!((differences[0].points - 65.0).abs() < 1e-4);
        let p = crate::card::p_value(differences[0].p);
        let _ = genie.update(Message::TrackHovered(ids[0], 0, Some(over(20.5, 10.0))));
        for line in [
            "5mC difference".to_owned(),
            "Tumor: 15 of 20 reads · 75 %".to_owned(),
            "Normal: 2 of 20 reads · 10 %".to_owned(),
            format!("Difference +65 points · p = {p}"),
        ] {
            assert!(shows(&genie, &line), "{line}");
        }
    }

    fn with_bedmethyl() -> Genie {
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(methyl_source())));
        genie
    }

    #[test]
    fn bedmethyl_menus_pick_the_modification_and_join_strands() {
        let mut genie = with_bedmethyl();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        for item in ["Show 5mC", "Show 5hmC", "Join CpG strands"] {
            assert!(shows(&genie, item), "{item}");
        }
        let _ = genie.update(Message::TrackChanged(0, Change::Modification(1)));
        let _ = genie.update(Message::TrackChanged(0, Change::Toggle(Toggle::Join)));
        let methyl = genie.session.as_ref().unwrap().tracks[0].options.methyl;
        assert_eq!(
            methyl,
            crate::track::Methyl {
                code: 1,
                separate: true
            }
        );
        let saved = genie.saved().unwrap();
        let mut restored = opened();
        restored.restoring = Some(saved);
        restored.waiting = 1;
        let _ = restored.update(Message::TrackOpened(Ok(methyl_source())));
        let track = &restored.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.options.methyl, methyl);
        assert_eq!(track.shown_modification().as_deref(), Some("5hmC"));
    }

    #[test]
    fn bedmethyl_cards_count_the_reads_of_a_site() {
        use genie_core::methylation::Site;
        let mut genie = with_bedmethyl();
        let region = Region::between(0, 1_000);
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        let sites = vec![Site {
            position: 20,
            modified: 20,
            total: 30,
        }];
        let loaded = Loaded::methylation(region, sites, 1);
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.5, 10.0))));
        for line in ["5mC", "Modified 20 of 30 reads · 67 %"] {
            assert!(shows(&genie, line), "{line}");
        }
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(30.5, 10.0))));
        assert!(!shows(&genie, "Modified 20 of 30 reads · 67 %"));
    }

    #[test]
    fn menus_know_their_height() {
        let tracks = vec![
            with_track(),
            with_gff(),
            with_reads(),
            with_methylation(),
            with_variants(),
            with_signal(),
            with_two_signals(),
            with_bedmethyl(),
            with_filtered(),
            with_lifted(),
            with_sashimi(),
            with_junctions(),
            with_links(),
            with_segments(),
            with_contacts(),
            with_table(),
            with_family(),
            with_fractions(),
            with_phased_reads(),
            with_ratio(),
            with_spliced_groups(),
            with_consensus(),
            with_epialleles(),
            with_repeat_alleles(),
            with_domains(),
            with_species(),
        ];
        for mut genie in tracks {
            let _ = genie.update(Message::WindowResized(Size::new(1024.0, 768.0)));
            let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
            let session = genie.session.as_ref().unwrap();
            let sections = super::view::sections(session, &session.tracks[0]);
            let full = menu::height(&session.tracks[0], &sections);
            let expected = full.min(menu::room(genie.window));
            let mut ui = simulator(genie.view());
            let bounds = ui.find(selector::id("menu")).unwrap().bounds();
            let height = bounds.height;
            assert!(
                height <= expected && expected - height < 1.0,
                "{height} {expected}"
            );
            // A menu that scrolls is wider by its scrollbar.
            let width = if session.tracks[0].filter.is_empty() {
                menu::WIDTH
            } else {
                menu::FILTER_WIDTH
            };
            let tall = full > menu::room(genie.window);
            assert_eq!(bounds.width > width + 1.0, tall, "{bounds:?}");
        }
    }

    fn with_reads() -> Genie {
        let mut genie = opened();
        add_reads(&mut genie, vec![read("read7", 10)]);
        genie
    }

    fn site(start: u64, calls: Vec<Call>) -> Variant {
        Variant {
            id: format!("rs{start}"),
            span: Region::between(start, start + 1),
            reference: "A".to_owned(),
            alternates: vec!["G".to_owned()],
            quality: Some(50.0),
            filter: "PASS".to_owned(),
            info: "DP=12".to_owned(),
            annotations: Annotations::default(),
            structure: None,
            calls,
            genotypes: Vec::new(),
            compared: None,
        }
    }

    fn variant_source() -> Arc<Source> {
        variants_named("calls.vcf")
    }

    /// A variant file with the samples NA1 and NA2, and without records.
    fn variants_named(name: &str) -> Arc<Source> {
        Arc::new(Source {
            location: PathBuf::from(format!("/data/{name}")).into(),
            name: name.to_owned(),
            data: None,
            format: Format::Variants(VariantFile::Table {
                table: genie_formats::features::Table::new(Vec::new()),
                samples: vec!["NA1".to_owned(), "NA2".to_owned()],
                infos: vec![("DP".to_owned(), "Read depth".to_owned())],
                lengths: Vec::new(),
                fractions: crate::track::Memo::default(),
                phased: crate::track::Memo::default(),
            }),
        })
    }

    fn with_variants() -> Genie {
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(variant_source())));
        let region = Region::between(0, 1_000);
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        let variants = vec![site(20, vec![Call::Het, Call::Alternate])];
        let loaded = Loaded::variants(region, variants, 2);
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        genie
    }

    /// A variant track with the B-allele frequency lane of NA2. The lane has a dot at rs20, at
    /// 0.5 of 30 reads.
    fn with_fractions() -> Genie {
        use genie_core::variant::Fraction;
        let mut genie = with_variants();
        let _ = genie.update(Message::TrackChanged(0, Change::Baf(Some(1))));
        let region = Region::between(0, 1_000);
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        let dot = Fraction {
            position: 20,
            value: 0.5,
            depth: Some(30),
            call: Call::Het,
        };
        let variants = vec![site(20, vec![Call::Het, Call::Alternate])];
        let loaded = Loaded {
            options: track.options,
            fractions: Some(Arc::from([dot])),
            ..Loaded::variants(region, variants, 2)
        };
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        genie
    }

    /// The lane of the B-allele frequency of a sample goes between the sites and the rows of
    /// the samples, and sessions keep its sample.
    #[test]
    fn variant_tracks_show_the_b_allele_frequency_of_a_sample() {
        let height = |genie: &Genie| {
            let session = genie.session.as_ref().unwrap();
            super::heights::body_height(session, &session.tracks[0])
        };
        let mut genie = with_variants();
        let plain = height(&genie);
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        let mut ui = simulator(genie.view());
        ui.click("B-allele frequency").unwrap();
        let on = Message::TrackChanged(0, Change::Baf(Some(0)));
        assert!(ui.into_messages().any(|message| message == on));
        let _ = genie.update(on);
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        assert!(shows(&genie, "NA2"));
        assert!(palette_shows(
            &mut genie,
            "allele NA2",
            "Show the B-allele frequency of NA2"
        ));
        let mut genie = with_fractions();
        assert!((height(&genie) - plain - genie_render::fractions::HEIGHT).abs() < 0.01);
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.5, 32.0))));
        for line in [
            "B-allele frequency",
            "Fraction 0.50 · 30 reads",
            "NA2 · heterozygous",
        ] {
            assert!(shows(&genie, line), "{line}");
        }
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.5, 68.0))));
        assert!(shows(&genie, "NA2 · homozygous alternate"));
        let text = genie.saved().unwrap().text(std::path::Path::new("/data"));
        assert!(text.contains("baf = NA2"), "{text}");
        let base = std::path::Path::new("/data");
        let mut restored = opened();
        restored.restoring = Some(crate::saved::Saved::parse(&text, base).unwrap());
        restored.waiting = 1;
        let _ = restored.update(Message::TrackOpened(Ok(variant_source())));
        let track = &restored.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.options.baf, Some(1));
        let _ = genie.update(Message::TrackChanged(0, Change::Baf(None)));
        assert_eq!(genie.session.as_ref().unwrap().tracks[0].options.baf, None);
    }

    /// A domain track of InterProScan for the protein of the transcript ENST1 of a gene track.
    fn domain_source() -> Arc<Source> {
        let domain = genie_formats::domains::Domain {
            protein: "ENST1.1".to_owned(),
            first: 1,
            last: 6,
            length: Some(16),
            database: "Pfam".to_owned(),
            accession: "PF00001".to_owned(),
            name: "Kinase".to_owned(),
            description: "Kinase".to_owned(),
            interpro: None,
        };
        let file = crate::track::DomainFile::new(vec![domain]);
        Arc::new(Source {
            location: PathBuf::from("/data/proteins.tsv").into(),
            name: "proteins.tsv".to_owned(),
            data: None,
            format: Format::Features(FeatureFile::Domains(file)),
        })
    }

    /// A domain track over a gene track.
    fn with_domains() -> Genie {
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(domain_source())));
        let _ = genie.update(Message::TrackOpened(Ok(source("genes.bed.gz"))));
        genie.session.as_mut().unwrap().tracks[1].contigs = vec![Some("1".to_owned()), None];
        genie
    }

    /// A domain track puts the domains of its file on the transcripts of the gene tracks in
    /// view. It tells when no gene track is open, and when no transcript in view has a protein
    /// of its file.
    #[test]
    fn domain_tracks_follow_the_transcripts_of_the_gene_tracks() {
        use crate::track::domains::{NO_GENES, NO_MATCH};
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(domain_source())));
        assert!(shows(&genie, NO_GENES));
        let _ = genie.update(Message::TrackOpened(Ok(source("genes.bed.gz"))));
        genie.session.as_mut().unwrap().tracks[1].contigs = vec![Some("1".to_owned()), None];
        let _ = genie.update(Message::Zoom(0, 2.0, 0.0));
        let (contig, region) = genie.session.as_ref().unwrap().tracks[1]
            .slot(0)
            .wanted
            .unwrap();
        let land = |genie: &mut Genie, name: &str| {
            let transcript = Feature::new(name, Region::between(100, 260), Strand::Forward)
                .with_blocks(vec![Region::between(100, 130), Region::between(200, 260)])
                .with_coding(Some(Region::between(112, 230)));
            let genes = &mut genie.session.as_mut().unwrap().tracks[1];
            genes.slot_mut(0).wanted = Some((contig, region));
            let loaded = Arc::new(Loaded::features(region, vec![transcript]));
            let _ = genie.update(Message::TrackLoaded(1, 0, contig, region, Ok(loaded)));
        };
        let names = |genie: &Genie| -> Vec<String> {
            let track = &genie.session.as_ref().unwrap().tracks[0];
            match track.data(contig).map(|data| &data.content) {
                Some(Content::Features(annotation)) => annotation
                    .features
                    .iter()
                    .map(|feature| feature.name().to_owned())
                    .collect(),
                _ => Vec::new(),
            }
        };
        land(&mut genie, "ENST7.1");
        assert!(shows(&genie, NO_MATCH));
        assert_eq!(names(&genie), Vec::<String>::new());
        land(&mut genie, "ENST1.2");
        assert!(!shows(&genie, NO_MATCH) && !shows(&genie, NO_GENES));
        assert_eq!(names(&genie), ["Kinase (PF00001)"]);
        let _ = genie.update(Message::TrackChanged(1, Change::Visible(false)));
        assert!(shows(&genie, NO_GENES));
        assert_eq!(names(&genie), Vec::<String>::new());
    }

    /// A read track grouped by the alleles of a repeat of CAG.
    fn with_repeat_alleles() -> Genie {
        let mut genie = with_reads();
        let key = crate::track::RepeatKey::new(Region::between(120, 132), "CAG").unwrap();
        genie.session.as_mut().unwrap().tracks[0].options.group = Grouping::Repeat(key);
        genie
    }

    /// A read track grouped by 3 epialleles.
    fn with_epialleles() -> Genie {
        let mut genie = with_reads();
        let _ = genie.update(Message::TrackChanged(0, Change::Epialleles(3)));
        genie
    }

    /// A read track grouped by phase that shows the splicing difference of its groups.
    fn with_spliced_groups() -> Genie {
        let mut genie = with_reads();
        let _ = genie.update(Message::TrackChanged(0, Change::Group(Grouping::Phase)));
        let splice = Change::Splicing(crate::track::Splice::Groups);
        let _ = genie.update(Message::TrackChanged(0, splice));
        genie
    }

    /// A read track whose reads take haplotypes from the phased SNVs of NA1 of calls.vcf.
    fn with_phased_reads() -> Genie {
        let mut genie = with_reads();
        let _ = genie.update(Message::TrackOpened(Ok(variant_source())));
        let phase = crate::track::Phase {
            track: 1,
            sample: 0,
        };
        let _ = genie.update(Message::TrackChanged(0, Change::Phase(Some(phase))));
        genie
    }

    /// The messages of a click on an item under a heading of the open menu, the first item at 0.
    /// The names of tracks are also the labels of their lanes, so the place finds the item.
    fn click_under(genie: &Genie, heading: &str, place: f32) -> Vec<Message> {
        let window = Size::new(1024.0, 1200.0);
        let settings = iced::Settings::default();
        let mut ui = iced_test::Simulator::with_size(settings, window, genie.view());
        let heading = ui.find(heading).unwrap().bounds();
        let y = heading.y + 18.0 + place * 22.6 + 10.0;
        ui.point_at(Point::new(heading.x + 10.0, y));
        let _ = ui.simulate(simulator::click());
        ui.into_messages().collect()
    }

    /// The menu of a read track lists the variant tracks under "Phase by", and the samples of
    /// the one in use. Sessions keep the variant track and the sample, and the phase stops when
    /// the variant track goes.
    #[test]
    fn read_menus_phase_the_reads_by_the_snvs_of_a_variant_track() {
        use crate::track::Phase;
        let mut genie = with_reads();
        let _ = genie.update(Message::WindowResized(Size::new(1024.0, 1200.0)));
        let _ = genie.update(Message::TrackOpened(Ok(variant_source())));
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        let phase = Phase {
            track: 1,
            sample: 0,
        };
        let on = Message::TrackChanged(0, Change::Phase(Some(phase)));
        let messages = click_under(&genie, "Phase by", 0.0);
        assert!(messages.contains(&on), "{messages:?}");
        let _ = genie.update(on);
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        let second = Phase { sample: 1, ..phase };
        let second = Message::TrackChanged(0, Change::Phase(Some(second)));
        let messages = click_under(&genie, "Phase by", 2.0);
        assert!(messages.contains(&second), "{messages:?}");
        let _ = genie.update(second);
        assert!(palette_shows(
            &mut genie,
            "stop phas",
            "Stop phasing the reads"
        ));
        let base = std::path::Path::new("/data");
        let text = genie.saved().unwrap().text(base);
        assert!(text.contains("phase = 2 NA2"), "{text}");
        let mut restored = opened();
        restored.restoring = Some(crate::saved::Saved::parse(&text, base).unwrap());
        restored.waiting = 2;
        let _ = restored.update(Message::TrackOpened(Ok(variant_source())));
        let _ = restored.update(Message::TrackOpened(Ok(read_source("reads.bam"))));
        let session = restored.session.as_ref().unwrap();
        let reads = session.tracks.iter().find(|track| track.source.has_reads());
        let variants = session
            .tracks
            .iter()
            .find(|track| track.source.has_variants());
        let expected = Phase {
            track: variants.unwrap().id,
            sample: 1,
        };
        assert_eq!(reads.unwrap().options.phase, Some(expected));
        let _ = genie.update(Message::TrackChanged(1, Change::Remove));
        assert_eq!(
            genie.session.as_ref().unwrap().tracks[0].options.phase,
            None
        );
    }

    /// The review bar goes to a variant and marks it with keys and a note. The mark shows over
    /// the site, in the card, in the session and in a TSV file, and undo takes it back.
    #[test]
    fn the_review_bar_marks_variants_with_keys_and_notes() {
        use genie_core::review::Verdict;
        let height = |genie: &Genie| {
            let session = genie.session.as_ref().unwrap();
            super::heights::body_height(session, &session.tracks[0])
        };
        let reviews = |genie: &Genie| genie.session.as_ref().unwrap().tracks[0].reviews.len();
        let mut genie = with_variants();
        genie.session.as_mut().unwrap().tracks[0].contigs[0] = Some("chr1".to_owned());
        let plain = height(&genie);
        assert!(palette_shows(&mut genie, "review", "Review the variants"));
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        let mut ui = simulator(genie.view());
        ui.click("Review variants…").unwrap();
        let open = Message::Review(Reviewing::Open(0));
        assert!(ui.into_messages().any(|message| message == open));
        let _ = genie.update(open);
        assert!(shows(&genie, "Finding a variant…"));
        let found = Ok(Some((0, Region::between(20, 21).into())));
        let _ = genie.update(Message::Jumped(0, true, found));
        assert!(shows(&genie, "chr1:21 A > G rs20"));
        let _ = genie.update(Message::Command(Command::Mark(Verdict::False)));
        assert_eq!(reviews(&genie), 1);
        let strip = genie_render::variants::STRIP_HEIGHT;
        assert!((height(&genie) - plain - strip).abs() < 0.01);
        let _ = genie.update(Message::Review(Reviewing::Note("strand bias".to_owned())));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.5, 9.0))));
        assert!(shows(&genie, "Review note"));
        let text = genie.saved().unwrap().text(std::path::Path::new("/data"));
        let line = "review = false chr1 21 A G rs20 strand bias";
        assert!(text.contains(line), "{text}");
        let scratch = crate::scratch::Scratch::new("review-export");
        let path = scratch.file("calls review.tsv", "");
        let picked = Reviewing::ExportPicked(Some(path.clone()));
        let _ = genie.update(Message::Review(picked));
        let exported = std::fs::read_to_string(&path).unwrap();
        let row = "chr1\t21\trs20\tA\tG\tfalse\tstrand bias";
        assert!(exported.contains(row), "{exported}");
        let _ = genie.update(Message::Command(Command::Undo));
        let _ = genie.update(Message::Command(Command::Undo));
        assert_eq!(reviews(&genie), 0);
        let _ = genie.update(Message::Review(Reviewing::Close));
        let _ = genie.update(Message::Command(Command::Mark(Verdict::True)));
        assert_eq!(reviews(&genie), 0);
    }

    /// A mark goes to the variant that the jump found and not to another one at its place, such as
    /// one that the filter hides.
    #[test]
    fn the_review_bar_marks_the_right_one_of_the_variants_at_a_place() {
        use genie_core::review::Verdict;
        let mut genie = with_variants();
        let region = Region::between(0, 1_000);
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.contigs[0] = Some("chr1".to_owned());
        let other = Variant {
            id: "other".to_owned(),
            alternates: vec!["C".to_owned(), "T".to_owned()],
            ..site(20, vec![Call::Het, Call::Alternate])
        };
        let variants = vec![site(20, vec![Call::Het, Call::Alternate]), other];
        let loaded = Loaded::variants(region, variants, 2);
        track.slot.wanted = Some((0, region));
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        let _ = genie.update(Message::Review(Reviewing::Open(0)));
        let item = crate::track::Item {
            span: Region::between(20, 21),
            alleles: Some(("A".to_owned(), "C,T".to_owned())),
        };
        let _ = genie.update(Message::Jumped(0, true, Ok(Some((0, item)))));
        assert!(shows(&genie, "chr1:21 A > C, T other"));
        let _ = genie.update(Message::Command(Command::Mark(Verdict::True)));
        let text = genie.saved().unwrap().text(std::path::Path::new("/data"));
        assert!(text.contains("review = true chr1 21 A C,T other"), "{text}");
        assert!(!text.contains("rs20"), "{text}");
    }

    /// The review bar goes to a region of a feature track, and it marks the region pass or fail.
    #[test]
    fn the_review_bar_marks_the_regions_of_a_feature_track() {
        use genie_core::review::Verdict;
        let mut genie = with_track();
        genie.session.as_mut().unwrap().tracks[0].contigs = vec![Some("chr1".to_owned()), None];
        assert!(palette_shows(&mut genie, "review", "Review the regions"));
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        assert!(shows(&genie, "Review regions…"));
        let _ = genie.update(Message::Review(Reviewing::Open(0)));
        assert!(shows(&genie, "Finding a region…"));
        let region = Region::between(300, 500);
        let _ = genie.update(Message::Jumped(0, true, Ok(Some((0, region.into())))));
        // The view shows the region with 70 bases on each side.
        assert_eq!(span(&genie), (230, 570));
        assert!(shows(&genie, "chr1:301-500"));
        let _ = genie.update(Message::Command(Command::Mark(Verdict::True)));
        let marks = |genie: &Genie| genie.session.as_ref().unwrap().tracks[0].reviews.len();
        assert_eq!(marks(&genie), 0, "no data yet");
        let session = genie.session.as_mut().unwrap();
        let feature = Feature::new("GENE one", region, Strand::Forward);
        let whole = Region::between(0, 1_000);
        session.tracks[0].slot.wanted = Some((0, whole));
        let loaded = Loaded::features(whole, vec![feature]);
        session.tracks[0].accept_at(0, 0, whole, Ok(Arc::new(loaded)));
        assert!(shows(&genie, "chr1:301-500 GENE one"));
        for words in ["Pass", "Fail", "Not sure"] {
            assert!(shows(&genie, words), "{words}");
        }
        let _ = genie.update(Message::Command(Command::Mark(Verdict::False)));
        let _ = genie.update(Message::Review(Reviewing::Note("low depth".to_owned())));
        assert_eq!(marks(&genie), 1);
        let text = genie.saved().unwrap().text(std::path::Path::new("/data"));
        let line = "review = false chr1 301 region 500 GENE_one low depth";
        assert!(text.contains(line), "{text}");
        let fields = genie.session.as_ref().unwrap().tracks[0].region_review(0, region);
        let words: Vec<_> = fields.iter().map(|field| field.value.as_str()).collect();
        assert_eq!(words, ["fail", "low depth"]);
        let scratch = crate::scratch::Scratch::new("review-regions");
        let path = scratch.file("targets review.tsv", "");
        let picked = Reviewing::ExportPicked(Some(path.clone()));
        let _ = genie.update(Message::Review(picked));
        assert_eq!(
            std::fs::read_to_string(&path).unwrap(),
            "chrom\tstart\tend\tname\treview\tnote\nchr1\t301\t500\tGENE_one\tfail\tlow depth\n"
        );
    }

    /// A variant track that compares with truth.vcf. rs20 is in both files. NA1 has another
    /// genotype of rs300 there, and rs700 is only in the file of the track.
    fn with_comparison() -> Genie {
        use genie_core::compare::{Copies, Difference, Found, Outcome};
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(variant_source())));
        let _ = genie.update(Message::TrackOpened(Ok(variants_named("truth.vcf"))));
        let _ = genie.update(Message::TrackChanged(0, Change::Against(Some(1))));
        let compared = |start: u64, outcome: Outcome, samples: Vec<Difference>| Variant {
            compared: Some(Box::new(Found {
                outcome,
                samples,
                others: 0,
            })),
            ..site(start, vec![Call::Het, Call::Alternate])
        };
        let other = Difference {
            sample: 0,
            allele: Some(1),
            here: Copies { least: 1, most: 1 },
            there: Copies { least: 2, most: 2 },
        };
        let variants = vec![
            compared(20, Outcome::Shared, Vec::new()),
            compared(300, Outcome::Genotype, vec![other]),
            compared(700, Outcome::Only, Vec::new()),
        ];
        let region = Region::between(0, 1_000);
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        let loaded = Loaded {
            options: track.options,
            ..Loaded::variants(region, variants, 2)
        };
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        genie
    }

    /// The ID of the track that each track compares its variants with.
    fn rivals(genie: &Genie) -> Vec<Option<u64>> {
        let tracks = genie.session.as_ref().unwrap().tracks.iter();
        tracks.map(|track| track.options.against).collect()
    }

    /// The menu of a variant track lists the other variant tracks under "Compare with", and so
    /// does the palette. The menu also has the filter for the differences until the track has it.
    #[test]
    fn variant_tracks_compare_from_the_menu_and_the_palette() {
        let mut genie = opened();
        let _ = genie.update(Message::WindowResized(Size::new(1024.0, 1200.0)));
        let _ = genie.update(Message::TrackOpened(Ok(variant_source())));
        let menu = Message::TrackMenu(0, Point::new(100.0, 40.0));
        let _ = genie.update(menu.clone());
        assert!(!shows(&genie, "Compare with"));
        let _ = genie.update(Message::TrackOpened(Ok(variants_named("truth.vcf"))));
        let _ = genie.update(menu.clone());
        let on = Message::TrackChanged(0, Change::Against(Some(1)));
        let messages = click_under(&genie, "Compare with", 0.0);
        assert!(messages.contains(&on), "{messages:?}");
        assert!(!shows(&genie, "Only differences"));
        let _ = genie.update(on);
        assert_eq!(rivals(&genie), [Some(1), Some(0)]);
        let _ = genie.update(menu.clone());
        let add = Message::Filter(0, Filtering::Add(crate::track::differences()));
        let messages = click_under(&genie, "Compare with", 1.0);
        assert!(messages.contains(&add), "{messages:?}");
        let _ = genie.update(add);
        let _ = genie.update(menu);
        assert!(!shows(&genie, "Only differences"));
        let off = Message::TrackChanged(0, Change::Against(None));
        let messages = click_under(&genie, "Compare with", 0.0);
        assert!(messages.contains(&off), "{messages:?}");
        let words = "Stop comparing the variants with truth.vcf";
        assert!(palette_shows(&mut genie, "stop compar truth", words));
        let _ = genie.update(off);
        assert_eq!(rivals(&genie), [None, None]);
        let rules = |genie: &Genie| genie.session.as_ref().unwrap().tracks[0].filter.rules.len();
        assert_eq!(rules(&genie), 0);
        let words = "Compare the variants with calls.vcf";
        assert!(palette_shows(
            &mut genie,
            "compare the variants calls",
            words
        ));
        let _ = genie.update(Message::Command(Command::Undo));
        assert_eq!((rivals(&genie), rules(&genie)), (vec![Some(1), Some(0)], 1));
    }

    /// A strip over the sites, the cards and the variant table show what the other file has. The
    /// row of a sample has only the line of that sample.
    #[test]
    fn compared_variants_show_what_the_other_file_has() {
        let height = |genie: &Genie| {
            let session = genie.session.as_ref().unwrap();
            super::heights::body_height(session, &session.tracks[0])
        };
        let mut genie = with_comparison();
        let strip = genie_render::variants::STRIP_HEIGHT;
        assert!((height(&genie) - height(&with_variants()) - strip).abs() < 0.01);
        let line = "NA1: 1 copy here, 2 copies in truth.vcf";
        for (y, has) in [(9.0, true), (26.0, true), (36.0, false)] {
            let _ = genie.update(Message::TrackHovered(0, 0, Some(over(300.5, y))));
            assert!(shows(&genie, "Comparison"), "{y}");
            assert!(shows(&genie, "Other genotype"), "{y}");
            assert_eq!(shows(&genie, line), has, "{y}");
        }
        assert!(shows(&genie, "NA2 · homozygous alternate"));
        let _ = genie.update(Message::Table(Tabling::Open(0)));
        assert!(shows(
            &genie,
            "3 variants in view · 1 in both files · 1 with another genotype · 1 only here"
        ));
        let hide = Filtering::Add(crate::track::differences());
        let _ = genie.update(Message::Filter(0, hide));
        assert_eq!(shown_ids(&genie), ["rs300", "rs700"]);
        assert!(shows(
            &genie,
            "2 variants in view · 1 with another genotype · 1 only here"
        ));
    }

    /// Sessions keep a comparison, also when the other track opens first. It stops when one of its
    /// tracks closes or gets a lift, and undo opens the track and compares again.
    #[test]
    fn sessions_keep_the_comparison_of_two_variant_tracks() {
        let mut genie = with_comparison();
        let base = std::path::Path::new("/data");
        let text = genie.saved().unwrap().text(base);
        assert!(
            text.contains("against = 2") && text.contains("against = 1"),
            "{text}"
        );
        let mut restored = opened();
        restored.restoring = Some(crate::saved::Saved::parse(&text, base).unwrap());
        restored.waiting = 2;
        let _ = restored.update(Message::TrackOpened(Ok(variants_named("truth.vcf"))));
        assert_eq!(rivals(&restored), [None]);
        let _ = restored.update(Message::TrackOpened(Ok(variant_source())));
        assert_eq!(rivals(&restored), [Some(0), Some(1)]);
        let _ = genie.update(Message::TrackChanged(1, Change::Remove));
        assert_eq!(rivals(&genie), [None]);
        let _ = genie.update(Message::Command(Command::Undo));
        assert_eq!(rivals(&genie), [Some(1), Some(0)]);
        let read = Lifting::Read(Some(0), shift_file(), Ok(shift()));
        let _ = genie.update(Message::Lift(read));
        assert_eq!(rivals(&genie), [None, None]);
        let _ = genie.update(Message::TrackMenu(1, Point::new(100.0, 40.0)));
        assert!(!shows(&genie, "Compare with"));
    }

    /// LD in the track menu adds the r² of the pairs of variants in view under the sites. A
    /// group of the samples gives its own LD, and sessions keep the choice.
    #[test]
    fn variant_tracks_show_the_ld_of_their_variants() {
        let height = |genie: &Genie| {
            let session = genie.session.as_ref().unwrap();
            super::heights::body_height(session, &session.tracks[0])
        };
        let mut genie = with_sample_table();
        let plain = height(&genie);
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        let mut ui = simulator(genie.view());
        ui.click("LD").unwrap();
        let on = Message::TrackChanged(0, Change::Ld(Some(0)));
        assert!(ui.into_messages().any(|message| message == on));
        let _ = genie.update(on);
        let region = Region::between(0, 1_000);
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        let variants = vec![
            site(20, vec![Call::Het, Call::Alternate]),
            site(30, vec![Call::Het, Call::Alternate]),
            site(40, vec![Call::Alternate, Call::Het]),
        ];
        let loaded = Loaded {
            options: track.options,
            ..Loaded::variants(region, variants, 2)
        };
        let loaded = crate::track::with_ld(loaded, None);
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        assert!((height(&genie) - plain - genie_render::ld::HEIGHT).abs() < 0.01);
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(25.5, 15.0))));
        for line in ["LD", "rs20 · rs30", "r² 1.00"] {
            assert!(shows(&genie, line), "{line}");
        }
        arrange(&mut genie, Arranging::Group("pop".to_owned()));
        let _ = genie.update(Message::TrackChanged(0, Change::Ld(Some(2))));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.ld_group.as_deref(), Some("EUR"));
        assert_eq!(track.ld_samples().as_deref(), Some(&[0][..]));
        let text = genie.saved().unwrap().text(std::path::Path::new("/data"));
        assert!(text.contains("ld = EUR"), "{text}");
    }

    /// With LD on in a variant track, GWAS dots take the LocusZoom colors of their r² with the
    /// top dot. A card can make another dot the lead.
    #[test]
    fn gwas_dots_take_the_r2_with_the_lead() {
        let scratch = crate::scratch::Scratch::new("app-locuszoom");
        let text = "chromosome\tbase_pair_location\tbeta\tp_value\trsid\n\
                    chr1\t500\t0.1\t5e-9\trs1\nchr1\t600\t-0.02\t0.2\trs2\n";
        let mut genie = opened();
        let source = crate::track::open(scratch.file("height.tsv", text)).unwrap();
        let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
        let _ = genie.update(Message::TrackOpened(Ok(variant_source())));
        let region = Region::between(0, 1_000);
        let session = genie.session.as_mut().unwrap();
        let gwas = &mut session.tracks[0];
        gwas.slot.wanted = Some((0, region));
        let options = crate::track::Options::default();
        let none = |_| Err(String::new());
        let loaded = crate::track::load(&gwas.source, "chr1", region, options, 1, true, none);
        gwas.accept_at(0, 0, region, Ok(Arc::new(loaded.unwrap())));
        let id = session.tracks[1].id;
        let _ = genie.update(Message::TrackChanged(id, Change::Ld(Some(0))));
        let calls = &mut genie.session.as_mut().unwrap().tracks[1];
        calls.slot.wanted = Some((0, region));
        let variants = vec![
            site(499, vec![Call::Het, Call::Alternate]),
            site(599, vec![Call::Het, Call::Alternate]),
        ];
        let loaded = Loaded {
            options: calls.options,
            ..Loaded::variants(region, variants, 2)
        };
        let loaded = crate::track::with_ld(loaded, None);
        calls.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        let zoom = |genie: &Genie| {
            let session = genie.session.as_ref().unwrap();
            let gwas = &session.tracks[0];
            let Content::Associations(found) = &gwas.data(0).unwrap().content else {
                panic!("expected associations");
            };
            super::view::locus_zoom(session, gwas, 0, found)
        };
        let (r2, lead) = zoom(&genie).unwrap();
        assert_eq!((lead, r2[1]), (0, Some(1.0)));
        let _ = genie.update(Message::TrackClicked(0, 0, over(599.5, 91.0)));
        let _ = genie.update(Message::Lead);
        assert_eq!(zoom(&genie).unwrap().1, 1);
    }

    /// A variant track with rs20 (depth 12) and rs700 (depth 40) loaded on chr1.
    fn with_variant_rows() -> Genie {
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(variant_source())));
        let region = Region::between(0, 1_000);
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        let mut deep = site(700, vec![Call::Alternate, Call::Alternate]);
        deep.info = "DP=40".to_owned();
        let variants = vec![site(20, vec![Call::Het, Call::Alternate]), deep];
        track.accept_at(
            0,
            0,
            region,
            Ok(Arc::new(Loaded::variants(region, variants, 2))),
        );
        genie
    }

    fn top(genie: &Genie, words: &str) -> f32 {
        simulator(genie.view()).find(words).unwrap().bounds().y
    }

    #[test]
    fn variant_tables_list_sort_and_find_the_variants_in_view() {
        let mut genie = with_variant_rows();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        let mut ui = simulator(genie.view());
        ui.click("Variant table").unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(messages.contains(&Message::Table(Tabling::Open(0))));
        let _ = genie.update(Message::Table(Tabling::Open(0)));
        for words in [
            "Variants · calls.vcf",
            "2 variants in view",
            "Pos",
            "Hom alt",
            "Quality",
            "rs20",
            "rs700",
        ] {
            assert!(shows(&genie, words), "{words}");
        }
        assert!(top(&genie, "rs20") < top(&genie, "rs700"));
        let _ = genie.update(Message::Table(Tabling::Sort(1)));
        let _ = genie.update(Message::Table(Tabling::Sort(1)));
        assert!(shows(&genie, "Pos ▼"));
        assert!(top(&genie, "rs700") < top(&genie, "rs20"));
        let _ = genie.update(Message::Table(Tabling::Search("RS700".to_owned())));
        assert!(shows(&genie, "1 variant in view"));
        assert!(!shows(&genie, "rs20"));
        let _ = genie.update(Message::Table(Tabling::Search(String::new())));
        go(&mut genie, "chr1:501-600");
        settle(&mut genie);
        assert!(shows(&genie, "No variants in view."));
        let _ = genie.update(Message::Table(Tabling::Go(0)));
        settle(&mut genie);
        assert!(shows(&genie, "chr1:1-100"));
        assert!(shows(&genie, "1 variant in view"));
        let _ = genie.update(Message::TrackChanged(0, Change::Remove));
        assert!(genie.table.is_none());
        assert!(!shows(&genie, "Variants · calls.vcf"));
    }

    #[test]
    fn variant_tables_export_tab_separated_text() {
        let mut genie = with_variant_rows();
        let _ = genie.update(Message::Table(Tabling::Open(0)));
        let _ = genie.update(Message::Table(Tabling::Sort(1)));
        let _ = genie.update(Message::Table(Tabling::Sort(1)));
        let scratch = Scratch::new("variant-table");
        let path = scratch.file("calls", "");
        let _ = genie.update(Message::Table(Tabling::ExportPicked(Some(path.clone()))));
        let text = std::fs::read_to_string(path.with_extension("tsv")).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert!(
            lines[0].starts_with("Chrom\tPos\tID\tRef\tAlt\tHet\tHom alt\tQuality"),
            "{text}"
        );
        assert!(
            lines[1].starts_with("chr1\t701\trs700\tA\tG\t0\t2\t50"),
            "{text}"
        );
        assert!(
            lines[2].starts_with("chr1\t21\trs20\tA\tG\t1\t1\t50"),
            "{text}"
        );
        assert!(shows(&genie, "Saved calls.tsv."));
    }

    fn signal_source(format: Format) -> Arc<Source> {
        Arc::new(Source {
            location: PathBuf::from("/data/coverage.bedGraph").into(),
            name: "coverage.bedGraph".to_owned(),
            data: None,
            format,
        })
    }

    fn signal_table() -> Format {
        Format::Signal(SignalFile::BedGraphTable {
            table: genie_formats::table::Table::new(Vec::new()),
        })
    }

    fn with_signal() -> Genie {
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(signal_source(signal_table()))));
        let region = Region::between(0, 1_000);
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        let values = vec![
            Summary::single(Region::between(0, 100), 1.0),
            Summary::single(Region::between(100, 200), 4.0),
        ];
        track.accept_at(
            0,
            0,
            region,
            Ok(Arc::new(Loaded::signal(region, values, 1))),
        );
        genie
    }

    #[test]
    fn signal_lanes_have_a_fixed_height() {
        let genie = with_signal();
        let session = genie.session.as_ref().unwrap();
        let height = super::heights::body_height(session, &session.tracks[0]);
        assert!((height - 48.0).abs() < f32::EPSILON, "{height}");
    }

    #[test]
    fn hovering_a_signal_shows_its_value() {
        let mut genie = with_signal();
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(150.0, 20.0))));
        assert!(shows(&genie, "Value 4"));
        assert!(shows(&genie, "chr1:101-200"));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(500.0, 20.0))));
        assert!(genie.hover.is_none());
    }

    #[test]
    fn signal_menus_offer_colors_but_no_rows() {
        let mut genie = with_signal();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        assert!(shows(&genie, "Move up"));
        assert!(!shows(&genie, "Squished"));
        assert!(
            simulator(genie.view())
                .find(selector::id("swatches"))
                .is_ok()
        );
    }

    #[test]
    fn signal_menus_offer_bars_lines_and_a_shared_scale() {
        let mut genie = with_signal();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        for item in ["Bars", "Line", "Shared scale"] {
            assert!(shows(&genie, item), "{item}");
        }
        let _ = genie.update(Message::TrackChanged(0, Change::Style(Style::Line)));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.plot.style, Style::Line);
    }

    fn scale_of(genie: &Genie, index: usize) -> Option<Scale> {
        let session = genie.session.as_ref().unwrap();
        let track = &session.tracks[index];
        let Some(Content::Signal(data)) = track.data(0).map(|data| &data.content) else {
            return None;
        };
        let columns = genie_render::signal::columns(session.viewport, &data.summaries);
        super::view::signal_scale(session, track, 0, &columns)
    }

    fn other_signal() -> Arc<Source> {
        Arc::new(Source {
            location: PathBuf::from("/data/other.bedGraph").into(),
            name: "other.bedGraph".to_owned(),
            data: None,
            format: signal_table(),
        })
    }

    fn with_two_signals() -> Genie {
        let mut genie = with_signal();
        let _ = genie.update(Message::TrackOpened(Ok(other_signal())));
        let region = Region::between(0, 1_000);
        let track = &mut genie.session.as_mut().unwrap().tracks[1];
        track.slot.wanted = Some((0, region));
        let values = vec![Summary::single(Region::between(300, 400), 10.0)];
        track.accept_at(
            0,
            0,
            region,
            Ok(Arc::new(Loaded::signal(region, values, 1))),
        );
        genie
    }

    fn overlays(genie: &Genie) -> Vec<(Option<u64>, Hue)> {
        let session = genie.session.as_ref().unwrap();
        session
            .tracks
            .iter()
            .map(|track| (track.over, track.hue))
            .collect()
    }

    #[test]
    fn figures_draw_every_panel() {
        let mut genie = with_track();
        go(&mut genie, "chr1:101-200 chr1:801-900");
        let track = &genie.session.as_ref().unwrap().tracks[0];
        let (id, (_, region)) = (track.id, track.slot(1).wanted.unwrap());
        let feature = Feature::new("TP53", Region::between(850, 860), Strand::Forward);
        let loaded = Arc::new(Loaded::features(region, vec![feature]));
        let _ = genie.update(Message::TrackLoaded(id, 1, 0, region, Ok(loaded)));
        let svg = genie.figure(genie.session.as_ref().unwrap());
        for text in [
            ">chr1:101-200</text>",
            ">chr1:801-900</text>",
            ">TP53</text>",
        ] {
            assert!(svg.contains(text), "{text}\n{svg}");
        }
        assert!(!svg.contains("chr1:101-200 chr1:801-900"), "{svg}");
    }

    #[test]
    fn figures_hold_the_caption_the_ruler_and_the_tracks_as_svg() {
        let mut genie = with_two_signals();
        let _ = genie.update(Message::TrackChanged(1, Change::Overlay(0)));
        let svg = genie.figure(genie.session.as_ref().unwrap());
        assert!(svg.starts_with("<svg"), "{svg}");
        for text in [
            ">ref.fa</tspan>",
            ">chr1:1-1,000</tspan>",
            ">Sequence</text>",
            ">coverage.bedGraph</text>",
            ">other.bedGraph</text>",
            ">0-10</text>",
        ] {
            assert!(svg.contains(text), "{text}\n{svg}");
        }
        assert!(svg.contains("clip-path=\"url(#"), "{svg}");
        assert_eq!(svg.matches("<svg").count(), 1);
    }

    #[test]
    fn exports_save_svg_for_svg_names() {
        let scratch = crate::scratch::Scratch::new("export-svg");
        let path = scratch.file("marker", "").with_file_name("view.svg");
        let mut genie = with_signal();
        let _ = genie.update(Message::ExportPicked(Some(path.clone())));
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.starts_with("<svg"), "{text}");
        assert!(shows(&genie, "Saved view.svg."));
    }

    #[test]
    fn snapshot_orders_save_svg_for_svg_names() {
        let scratch = crate::scratch::Scratch::new("port-svg");
        let folder = scratch.file("marker", "").parent().unwrap().to_owned();
        let mut genie = opened();
        load_tiles(&mut genie);
        let line = format!("snapshotDirectory \"{}\"", folder.display());
        assert_eq!(told(&ask(&mut genie, &line)).as_deref(), Some("OK"));
        assert_eq!(
            told(&ask(&mut genie, "snapshot view.svg")).as_deref(),
            Some("OK")
        );
        let text = std::fs::read_to_string(folder.join("view.svg")).unwrap();
        assert!(text.starts_with("<svg"), "{text}");
    }

    #[test]
    fn signal_tracks_overlay_in_one_lane_and_separate_again() {
        let mut genie = with_two_signals();
        let at = Point::new(100.0, 200.0);
        let _ = genie.update(Message::TrackMenu(1, at));
        assert!(shows(&genie, "Overlay on"));
        let _ = genie.update(Message::TrackChanged(1, Change::Overlay(0)));
        assert_eq!(overlays(&genie), [(None, Hue::Blue), (Some(0), Hue::Green)]);
        {
            let mut ui = simulator(genie.view());
            assert!(ui.find(selector::id("lane-1")).is_err());
            assert!(ui.find("other.bedGraph").is_ok());
        }
        assert_eq!(
            scale_of(&genie, 0),
            Some(Scale {
                min: 0.0,
                max: 10.0
            })
        );
        let _ = genie.update(Message::TrackMenu(0, at));
        assert!(shows(&genie, "Separate"));
        assert!(!shows(&genie, "Overlay on"));
        let _ = genie.update(Message::TrackChanged(1, Change::Separate));
        assert_eq!(overlays(&genie)[1].0, None);
        assert!(simulator(genie.view()).find(selector::id("lane-1")).is_ok());
        let _ = genie.update(Message::TrackChanged(1, Change::Overlay(0)));
        let _ = genie.update(Message::TrackChanged(0, Change::Remove));
        assert_eq!(overlays(&genie), [(None, Hue::Green)]);
    }

    /// Two signal tracks, coverage.bedGraph (1 on 1-100, 4 on 101-200) and other.bedGraph (3 on
    /// 1-100, 1 on 101-200). The first track compares with the second.
    fn with_compared() -> Genie {
        let mut genie = with_signal();
        let _ = genie.update(Message::TrackOpened(Ok(other_signal())));
        let region = Region::between(0, 1_000);
        let track = &mut genie.session.as_mut().unwrap().tracks[1];
        track.slot.wanted = Some((0, region));
        let values = vec![
            Summary::single(Region::between(0, 100), 3.0),
            Summary::single(Region::between(100, 200), 1.0),
        ];
        let loaded = Loaded::signal(region, values, 1);
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        let _ = genie.update(Message::TrackChanged(0, Change::Compare(Some(1))));
        genie
    }

    #[test]
    fn signal_tracks_compare_with_another_signal_track() {
        use genie_render::signal::Operation;
        let mut genie = with_compared();
        let math = genie.session.as_ref().unwrap().tracks[0].plot.math;
        let log2 = crate::track::Math {
            other: 1,
            operation: Operation::Log2Ratio,
        };
        assert_eq!(math, Some(log2));
        assert!(shows(&genie, "log2 ratio to other.bedGraph"));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(150.0, 20.0))));
        assert!(shows(&genie, "Log2 ratio 1.322"));
        let _ = genie.update(Message::TrackChanged(
            0,
            Change::Operation(Operation::Difference),
        ));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(50.0, 20.0))));
        assert!(shows(&genie, "Difference -2"));
        assert!(shows(&genie, "difference to other.bedGraph"));
        let _ = genie.update(Message::TrackChanged(0, Change::Compare(None)));
        assert_eq!(genie.session.as_ref().unwrap().tracks[0].plot.math, None);
        let _ = genie.update(Message::TrackChanged(0, Change::Compare(Some(1))));
        let _ = genie.update(Message::TrackChanged(1, Change::Remove));
        assert_eq!(genie.session.as_ref().unwrap().tracks[0].plot.math, None);
    }

    #[test]
    fn signal_menus_offer_a_comparison_and_its_operations() {
        let at = Point::new(100.0, 200.0);
        let mut genie = with_two_signals();
        let _ = genie.update(Message::TrackMenu(0, at));
        assert!(shows(&genie, "Compare with"));
        assert!(shows(&genie, "Overlay on"));
        let mut genie = with_compared();
        let _ = genie.update(Message::TrackMenu(0, at));
        for item in ["Log2 ratio", "Ratio", "Difference", "Stop comparing"] {
            assert!(shows(&genie, item), "{item}");
        }
        assert!(!shows(&genie, "Overlay on"));
        let _ = genie.update(Message::TrackMenu(1, at));
        assert!(!shows(&genie, "Overlay on"));
    }

    #[test]
    fn sessions_keep_comparisons_whatever_opens_first() {
        use genie_render::signal::Operation;
        let mut genie = with_compared();
        let _ = genie.update(Message::TrackChanged(
            0,
            Change::Operation(Operation::Ratio),
        ));
        let saved = genie.saved().unwrap();
        let text = saved.text(std::path::Path::new("/data"));
        assert!(
            text.contains("compare = 2") && text.contains("math = ratio"),
            "{text}"
        );
        let saved = crate::saved::Saved::parse(&text, std::path::Path::new("/data")).unwrap();
        let comparisons: Vec<_> = saved.tracks.iter().map(|track| track.compare).collect();
        assert_eq!(comparisons, [Some((1, Operation::Ratio)), None]);
        let mut other = opened();
        other.restoring = Some(saved);
        other.waiting = 2;
        let _ = other.update(Message::TrackOpened(Ok(other_signal())));
        let _ = other.update(Message::TrackOpened(Ok(signal_source(signal_table()))));
        let session = other.session.as_ref().unwrap();
        let named = |name: &str| {
            session
                .tracks
                .iter()
                .find(|track| track.source.name == name)
                .unwrap()
        };
        let ratio = crate::track::Math {
            other: named("other.bedGraph").id,
            operation: Operation::Ratio,
        };
        assert_eq!(named("coverage.bedGraph").plot.math, Some(ratio));
    }

    #[test]
    fn sessions_keep_overlays_whatever_opens_first() {
        let mut genie = with_two_signals();
        let _ = genie.update(Message::TrackChanged(1, Change::Overlay(0)));
        let saved = genie.saved().unwrap();
        let links: Vec<Option<usize>> = saved.tracks.iter().map(|track| track.over).collect();
        assert_eq!(links, [None, Some(0)]);
        let mut other = opened();
        other.restoring = Some(saved);
        other.waiting = 2;
        let _ = other.update(Message::TrackOpened(Ok(other_signal())));
        let _ = other.update(Message::TrackOpened(Ok(signal_source(signal_table()))));
        let session = other.session.as_ref().unwrap();
        let named = |name: &str| {
            session
                .tracks
                .iter()
                .find(|track| track.source.name == name)
                .unwrap()
        };
        assert_eq!(
            named("other.bedGraph").over,
            Some(named("coverage.bedGraph").id)
        );
    }

    #[test]
    fn signal_menus_fix_the_range_or_go_back_to_auto() {
        let mut genie = with_signal();
        let at = Point::new(100.0, 200.0);
        let _ = genie.update(Message::TrackChanged(0, Change::Link));
        let _ = genie.update(Message::TrackMenu(0, at));
        assert_eq!(genie.range_draft, Some(("0".to_owned(), "4".to_owned())));
        assert!(shows(&genie, "Auto range"));
        let _ = genie.update(Message::Range(0, Ranging::Max("50".to_owned())));
        let _ = genie.update(Message::Range(0, Ranging::Fix));
        let fixed = Scale {
            min: 0.0,
            max: 50.0,
        };
        assert_eq!(scale_of(&genie, 0), Some(fixed));
        assert!(!genie.session.as_ref().unwrap().tracks[0].plot.linked);
        assert!(!shows(&genie, "Auto range"));
        let _ = genie.update(Message::TrackMenu(0, at));
        assert_eq!(genie.range_draft, Some(("0".to_owned(), "50".to_owned())));
        let _ = genie.update(Message::Range(0, Ranging::Min("60".to_owned())));
        let _ = genie.update(Message::Range(0, Ranging::Fix));
        assert!(shows(
            &genie,
            "Type two numbers, with the maximum larger than the minimum."
        ));
        assert_eq!(scale_of(&genie, 0), Some(fixed));
        let _ = genie.update(Message::Range(0, Ranging::Auto));
        assert_eq!(scale_of(&genie, 0), Some(Scale { min: 0.0, max: 4.0 }));
        let _ = genie.update(Message::TrackMenu(0, at));
        let _ = genie.update(Message::Range(0, Ranging::Fix));
        let _ = genie.update(Message::TrackChanged(0, Change::Link));
        let plot = genie.session.as_ref().unwrap().tracks[0].plot;
        assert!(plot.linked);
        assert_eq!(plot.range, None);
    }

    #[test]
    fn linked_signal_tracks_share_one_scale() {
        let mut genie = with_signal();
        let other = Arc::new(Source {
            location: PathBuf::from("/data/other.bedGraph").into(),
            name: "other.bedGraph".to_owned(),
            data: None,
            format: signal_table(),
        });
        let _ = genie.update(Message::TrackOpened(Ok(other)));
        let region = Region::between(0, 1_000);
        let track = &mut genie.session.as_mut().unwrap().tracks[1];
        track.slot.wanted = Some((0, region));
        let values = vec![Summary::single(Region::between(300, 400), 10.0)];
        track.accept_at(
            0,
            0,
            region,
            Ok(Arc::new(Loaded::signal(region, values, 1))),
        );
        let own = Scale { min: 0.0, max: 4.0 };
        assert_eq!(scale_of(&genie, 0), Some(own));
        for id in [0, 1] {
            let _ = genie.update(Message::TrackChanged(id, Change::Link));
        }
        let shared = Scale {
            min: 0.0,
            max: 10.0,
        };
        assert_eq!(scale_of(&genie, 0), Some(shared));
        assert_eq!(scale_of(&genie, 1), Some(shared));
    }

    #[test]
    fn variant_lanes_hold_a_row_per_sample() {
        let genie = with_variants();
        let session = genie.session.as_ref().unwrap();
        let height = super::heights::body_height(session, &session.tracks[0]);
        assert!((height - 33.0).abs() < f32::EPSILON, "{height}");
    }

    #[test]
    fn big_cohorts_show_groups_of_samples() {
        let mut genie = opened();
        let samples: Vec<String> = (1..=3_202).map(|index| format!("S{index}")).collect();
        let source = Arc::new(Source {
            location: PathBuf::from("/data/cohort.vcf").into(),
            name: "cohort.vcf".to_owned(),
            data: None,
            format: Format::Variants(VariantFile::Table {
                table: genie_formats::features::Table::new(Vec::new()),
                samples,
                infos: Vec::new(),
                lengths: Vec::new(),
                fractions: crate::track::Memo::default(),
                phased: crate::track::Memo::default(),
            }),
        });
        let _ = genie.update(Message::TrackOpened(Ok(source)));
        let region = Region::between(0, 1_000);
        let mut calls = vec![Call::Reference; 3_202];
        calls[25] = Call::Het;
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        let loaded = Loaded::variants(region, vec![site(20, calls)], 3_202);
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        let session = genie.session.as_ref().unwrap();
        let height = super::heights::body_height(session, &session.tracks[0]);
        assert!(height < 900.0, "{height}");
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.5, 13.0 + 7.5))));
        assert!(shows(&genie, "S23 to S33 (11 samples) · heterozygous"));
    }

    #[test]
    fn variant_menus_offer_no_read_toggles() {
        let mut genie = with_variants();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        assert!(shows(&genie, "Move up"));
        assert!(!shows(&genie, "Show duplicates"));
    }

    #[test]
    fn hovering_a_gwas_dot_shows_its_row() {
        let scratch = crate::scratch::Scratch::new("app-gwas");
        let text = "chromosome\tbase_pair_location\tbeta\tp_value\trsid\n\
                    chr1\t500\t0.1\t5e-9\trs1\nchr1\t600\t-0.02\t0.2\trs2\n";
        let path = scratch.file("height.tsv", text);
        let mut genie = opened();
        let source = crate::track::open(path).unwrap();
        let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
        let region = Region::between(0, 1_000);
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        let options = crate::track::Options::default();
        let loaded = crate::track::load(&track.source, "chr1", region, options, 1, true, |_| {
            Err(String::new())
        })
        .unwrap();
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(499.5, 4.0))));
        for line in ["rs1", "-log10 p 8.301 · p 5.0e-9", "beta", "0.1"] {
            assert!(shows(&genie, line), "{line}");
        }
    }

    #[test]
    fn hovering_a_contact_map_shows_the_pair_of_bins() {
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../genie-formats/tests/data/contacts.hic");
        let mut genie = opened();
        let source = crate::track::open(path).unwrap();
        let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
        let region = Region::between(0, 1_000);
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        let map = genie_core::contact::ContactMap {
            bin: 100,
            contacts: vec![(2, 4, 20.0)],
            ratio: false,
        };
        let contacts = crate::track::Contacts {
            map,
            step: 4,
            normalization: "KR".to_owned(),
        };
        track.accept_at(
            0,
            0,
            region,
            Ok(Arc::new(Loaded::contacts(region, contacts))),
        );
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(350.0, 30.0))));
        for line in [
            "Contact",
            "Bins 201-300 and 401-500",
            "Distance 200 bp · 100 bp bins",
            "Contacts 20",
            "Normalization KR",
        ] {
            assert!(shows(&genie, line), "{line}");
        }
        let _ = genie.update(Message::TrackHovered(0, 0, None));
        let _ = genie.update(Message::TrackMenu(0, Point::new(10.0, 10.0)));
        for line in [
            "No normalization",
            "KR normalization",
            "SCALE normalization",
            "Observed/expected",
        ] {
            assert!(shows(&genie, line), "{line}");
        }
        let id = genie.session.as_ref().unwrap().tracks[0].id;
        let _ = genie.update(Message::TrackChanged(id, Change::Normalization(1)));
        let _ = genie.update(Message::TrackChanged(id, Change::Ratio));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        let showing = crate::track::Showing {
            normalization: Some(1),
            ratio: true,
        };
        assert_eq!(track.options.contacts, showing);
        assert_eq!(track.normalization().as_deref(), Some("KR"));
    }

    #[test]
    fn breakends_draw_arcs_above_the_sites() {
        let mut genie = opened();
        let _ = genie.update(Message::TrackOpened(Ok(variant_source())));
        let region = Region::between(0, 1_000);
        let mut breakend = site(100, vec![Call::Het, Call::Alternate]);
        breakend.id = "bnd_1".to_owned();
        breakend.structure = Some(Structure {
            kind: Sv::Breakend,
            length: None,
            mate: Some(("chr1".to_owned(), 300)),
            around: [None, None],
            precise: true,
        });
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        let variants = vec![site(20, vec![Call::Het, Call::Alternate]), breakend];
        let loaded = Loaded::variants(region, variants, 2);
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        let band = genie_render::variants::BREAKEND_HEIGHT;
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(200.5, 3.0))));
        assert!(shows(&genie, "bnd_1"));
        assert!(shows(&genie, "Breakend · other end chr1:301"));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.5, band + 5.0))));
        assert!(shows(&genie, "rs20"));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.5, band + 28.0))));
        assert!(shows(&genie, "NA2 · homozygous alternate"));
    }

    #[test]
    fn hovering_a_genotype_shows_the_sample() {
        let mut genie = with_variants();
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.5, 5.0))));
        assert!(shows(&genie, "rs20"));
        assert!(shows(&genie, "A > G"));
        assert!(shows(&genie, "Quality"));
        assert!(shows(&genie, "PASS"));
        assert!(shows(&genie, "Read depth"));
        assert!(shows(&genie, "12"));
        assert!(!shows(&genie, "NA2 · homozygous alternate"));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.5, 28.0))));
        assert!(shows(&genie, "NA2 · homozygous alternate"));
    }

    fn sample_table() -> Arc<Table> {
        let row = |name: &str, pop: &str, age: &str| {
            (name.to_owned(), vec![pop.to_owned(), age.to_owned()])
        };
        Arc::new(Table::new(
            vec!["pop".to_owned(), "age".to_owned()],
            vec![
                row("NA1", "EUR", "31"),
                row("NA2", "AFR", "45"),
                row("NA9", "EAS", "20"),
            ],
        ))
    }

    fn with_sample_table() -> Genie {
        let mut genie = with_variants();
        let location = Location::File(PathBuf::from("/data/groups.tsv"));
        let opened = Sampling::Opened(location, Ok(sample_table()));
        let _ = genie.update(Message::Samples(opened));
        genie
    }

    fn arrange(genie: &mut Genie, arranging: Arranging) {
        let _ = genie.update(Message::Samples(Sampling::Arrange(0, arranging)));
    }

    #[test]
    fn sample_tables_say_how_many_samples_of_the_tracks_they_know() {
        let genie = with_sample_table();
        assert!(shows(
            &genie,
            "The sample table groups.tsv has 3 samples and 2 fields. \
             It has 2 of the 2 samples of the open tracks."
        ));
        let session = genie.session.as_ref().unwrap();
        assert!(session.samples.is_some());
        assert_eq!(session.tracks[0].rows.groups, []);
        let mut failed = with_variants();
        let location = Location::File(PathBuf::from("/data/x.tsv"));
        let error = "The sample table x.tsv is not valid.".to_owned();
        let _ = failed.update(Message::Samples(Sampling::Opened(location, Err(error))));
        assert!(shows(&failed, "The sample table x.tsv is not valid."));
        assert!(failed.session.as_ref().unwrap().samples.is_none());
    }

    #[test]
    fn fields_group_sort_and_color_the_rows_of_a_track() {
        let mut genie = with_sample_table();
        arrange(&mut genie, Arranging::Group("pop".to_owned()));
        let rows = |genie: &Genie| Arc::clone(&genie.session.as_ref().unwrap().tracks[0].rows);
        assert_eq!(rows(&genie).members, [vec![1], vec![0]]);
        assert_eq!(
            rows(&genie).groups,
            [
                (0, "AFR · 1 sample".to_owned()),
                (1, "EUR · 1 sample".to_owned())
            ]
        );
        let session = genie.session.as_ref().unwrap();
        let height = super::heights::body_height(session, &session.tracks[0]);
        assert!((height - 61.0).abs() < f32::EPSILON, "{height}");
        arrange(&mut genie, Arranging::Color("age".to_owned()));
        assert_eq!(rows(&genie).strip, [Paint::Level(100), Paint::Level(0)]);
        arrange(&mut genie, Arranging::Group("pop".to_owned()));
        assert_eq!(rows(&genie).groups, []);
        assert_eq!(rows(&genie).members, [vec![0], vec![1]]);
        arrange(&mut genie, Arranging::Sort("age".to_owned()));
        assert_eq!(rows(&genie).members, [vec![0], vec![1]]);
        let _ = genie.update(Message::Samples(Sampling::Close));
        assert!(genie.session.as_ref().unwrap().samples.is_none());
        assert_eq!(rows(&genie).strip, []);
        let _ = genie.update(Message::Samples(Sampling::Opened(
            Location::File(PathBuf::from("/data/groups.tsv")),
            Ok(sample_table()),
        )));
        assert_eq!(rows(&genie).strip, [Paint::Level(0), Paint::Level(100)]);
    }

    #[test]
    fn the_palette_and_the_track_menu_arrange_samples() {
        let mut genie = with_sample_table();
        let _ = genie.update(Message::Command(Command::Palette));
        let query = Message::Palette(Paletting::Query("group samples pop".to_owned()));
        let _ = genie.update(query);
        assert!(shows(&genie, "Group samples by pop"));
        let _ = genie.update(Message::Palette(Paletting::Run));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.choice.group.as_deref(), Some("pop"));
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        let mut ui = simulator(genie.view());
        ui.click("Group samples by pop").unwrap();
        for message in ui.into_messages().collect::<Vec<_>>() {
            let _ = genie.update(message);
        }
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.choice.group, None);
        let _ = genie.update(Message::Command(Command::Palette));
        let query = Message::Palette(Paletting::Query("close sample".to_owned()));
        let _ = genie.update(query);
        assert!(shows(&genie, "Close the sample table"));
        let _ = genie.update(Message::Palette(Paletting::Run));
        assert!(genie.session.as_ref().unwrap().samples.is_none());
    }

    #[test]
    fn genotype_cards_list_the_fields_of_their_sample() {
        let mut genie = with_sample_table();
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.5, 28.0))));
        assert!(shows(&genie, "NA2 · homozygous alternate"));
        assert!(shows(&genie, "AFR"));
        assert!(shows(&genie, "45"));
        let _ = genie.update(Message::TrackClicked(0, 0, over(20.5, 28.0)));
        let text = genie.copy_text().unwrap();
        assert!(text.contains("pop: AFR\nage: 45\nQuality: 50"), "{text}");
        let field = super::Choice {
            track: 0,
            label: "pop".to_owned(),
            item: "AFR".to_owned(),
            at: Point::new(10.0, 10.0),
            sample: true,
        };
        let _ = genie.update(Message::Field(field));
        assert!(shows(&genie, "Sort by this field"));
        assert!(!shows(&genie, "Keep only AFR"));
        let mut ui = simulator(genie.view());
        ui.click("Group by this field").unwrap();
        for message in ui.into_messages().collect::<Vec<_>>() {
            let _ = genie.update(message);
        }
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.choice.group.as_deref(), Some("pop"));
        let _ = genie.update(Message::CardClosed);
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.5, 5.0))));
        assert!(shows(&genie, "rs20"));
        assert!(!shows(&genie, "45"));
    }

    #[test]
    fn sessions_reopen_the_sample_table_and_the_fields_of_tracks() {
        let mut genie = with_sample_table();
        arrange(&mut genie, Arranging::Group("pop".to_owned()));
        let saved = genie.saved().unwrap();
        let table = Location::File(PathBuf::from("/data/groups.tsv"));
        assert_eq!(saved.samples.as_ref(), Some(&table));
        assert_eq!(saved.tracks[0].choice.group.as_deref(), Some("pop"));
        let mut restored = Genie::default();
        let _ = restored.restore(saved);
        let _ = restored.update(Message::Opened(Ok(reference())));
        assert_eq!(restored.busy, 2);
        let _ = restored.update(Message::TrackOpened(Ok(variant_source())));
        let rows = |genie: &Genie| Arc::clone(&genie.session.as_ref().unwrap().tracks[0].rows);
        assert_eq!(rows(&restored).groups, []);
        let opened = Sampling::Opened(table, Ok(sample_table()));
        let _ = restored.update(Message::Samples(opened));
        assert_eq!(rows(&restored).groups.len(), 2);
        assert_eq!(restored.busy, 0);
    }

    /// A family track (kid, dad and mum) with a de novo variant at 20, a consistent one at 300
    /// and a Mendelian error at 700. The pedigree of the family is the sample table.
    fn with_family() -> Genie {
        let mut genie = opened();
        let names = |names: &[&str]| -> Vec<String> {
            names.iter().map(|name| (*name).to_owned()).collect()
        };
        let source = Arc::new(Source {
            location: PathBuf::from("/data/family.vcf").into(),
            name: "family.vcf".to_owned(),
            data: None,
            format: Format::Variants(VariantFile::Table {
                table: genie_formats::features::Table::new(Vec::new()),
                samples: names(&["kid", "dad", "mum"]),
                infos: Vec::new(),
                lengths: Vec::new(),
                fractions: crate::track::Memo::default(),
                phased: crate::track::Memo::default(),
            }),
        });
        let _ = genie.update(Message::TrackOpened(Ok(source)));
        let region = Region::between(0, 1_000);
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        let variants = vec![
            site(20, vec![Call::Het, Call::Reference, Call::Reference]),
            site(300, vec![Call::Het, Call::Het, Call::Reference]),
            site(700, vec![Call::Reference, Call::Alternate, Call::Het]),
        ];
        let loaded = Loaded::variants(region, variants, 3);
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        let table = Table::new(
            names(&["Family", "Father", "Mother"]),
            vec![
                ("kid".to_owned(), names(&["F1", "dad", "mum"])),
                ("dad".to_owned(), names(&["F1"])),
                ("mum".to_owned(), names(&["F1"])),
            ],
        );
        let location = Location::File(PathBuf::from("/data/family.ped"));
        let opened = Sampling::Opened(location, Ok(Arc::new(table)));
        let _ = genie.update(Message::Samples(opened));
        genie
    }

    /// The names of the variants that a track shows after its filter.
    fn shown_ids(genie: &Genie) -> Vec<String> {
        let track = &genie.session.as_ref().unwrap().tracks[0];
        let data = track
            .slot
            .shown
            .as_ref()
            .or(track.slot.loaded.as_ref().map(|(_, data)| data));
        let Some(Content::Variants(calls)) = data.map(|data| &data.content) else {
            return Vec::new();
        };
        calls
            .variants
            .iter()
            .map(|variant| variant.id.clone())
            .collect()
    }

    #[test]
    fn family_tracks_check_the_calls_of_each_child() {
        let mut genie = with_family();
        assert_eq!(genie.session.as_ref().unwrap().tracks[0].trios.len(), 1);
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.5, 5.0))));
        assert!(shows(&genie, "Inheritance"));
        assert!(shows(&genie, "Mendelian error, De novo"));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.5, 18.0))));
        assert!(shows(&genie, "kid · heterozygous"));
        assert!(shows(
            &genie,
            "De novo: father homozygous reference, mother homozygous reference"
        ));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(700.5, 18.0))));
        assert!(shows(
            &genie,
            "Mendelian error: father homozygous alternate, mother heterozygous"
        ));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(700.5, 28.0))));
        assert!(shows(&genie, "dad · homozygous alternate"));
        assert!(!shows(&genie, "Trio"));
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        let mut ui = simulator(genie.view());
        assert!(ui.find("Only Mendelian errors").is_ok());
        ui.click("Only de novo variants").unwrap();
        for message in ui.into_messages().collect::<Vec<_>>() {
            let _ = genie.update(message);
        }
        assert_eq!(shown_ids(&genie), ["rs20"]);
    }

    #[test]
    fn inheritance_filters_keep_the_variants_of_trios() {
        let mut genie = with_family();
        assert_eq!(shown_ids(&genie), ["rs20", "rs300", "rs700"]);
        let keep = |word: &str| Rule {
            label: "Inheritance".to_owned(),
            test: Test::Keep(word.to_owned()),
        };
        let _ = genie.update(Message::Filter(0, Filtering::Add(keep("Mendelian error"))));
        assert_eq!(shown_ids(&genie), ["rs20", "rs700"]);
        let _ = genie.update(Message::Filter(0, Filtering::Remove(0)));
        let _ = genie.update(Message::Filter(0, Filtering::Add(keep("De novo"))));
        assert_eq!(shown_ids(&genie), ["rs20"]);
        let _ = genie.update(Message::Samples(Sampling::Close));
        assert_eq!(shown_ids(&genie), Vec::<String>::new());
    }

    #[test]
    fn children_with_calls_that_break_inheritance_have_a_frame() {
        let genie = with_family();
        let session = genie.session.as_ref().unwrap();
        let track = &session.tracks[0];
        let (shapes, _) = super::view::shapes(session, track, false);
        let shape = shapes.into_iter().next().unwrap();
        let super::view::Body::Scene(primitives, _) =
            super::view::body(session, track, 0, shape, false)
        else {
            panic!("no scene");
        };
        let frames = primitives
            .iter()
            .filter(|primitive| {
                matches!(
                    primitive,
                    genie_render::scene::Primitive::Rect {
                        paint: Paint::Text,
                        ..
                    }
                )
            })
            .count();
        assert_eq!(frames, 2 * 4);
    }

    #[test]
    fn genotype_rows_under_group_bands_show_their_sample() {
        let mut genie = with_sample_table();
        arrange(&mut genie, Arranging::Group("pop".to_owned()));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.5, 32.0))));
        assert!(shows(&genie, "NA2 · homozygous alternate"));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.5, 56.0))));
        assert!(shows(&genie, "NA1 · heterozygous"));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.5, 45.0))));
        assert!(!shows(&genie, "NA1 · heterozygous"));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.5, 5.0))));
        assert!(shows(&genie, "AFR · AF 1 · 2 alleles"));
        assert!(shows(&genie, "EUR · AF 0.5 · 2 alleles"));
    }

    #[test]
    fn variant_cards_show_the_changes_on_the_open_transcripts() {
        let mut genie = with_variants();
        let _ = genie.update(Message::TrackOpened(Ok(source("genes.bed.gz"))));
        let region = Region::between(0, 1_000);
        let exon = Region::between(10, 40);
        let transcript = Feature::new("GENE1", exon, Strand::Forward)
            .with_blocks(vec![exon])
            .with_coding(Some(Region::between(13, 37)));
        let enhancer = Feature::new("ENHANCER", Region::between(0, 100), Strand::Forward);
        let features = vec![transcript.clone(), enhancer];
        let genes = &mut genie.session.as_mut().unwrap().tracks[1];
        genes.slot.wanted = Some((0, region));
        genes.accept_at(
            0,
            0,
            region,
            Ok(Arc::new(Loaded::features(region, features))),
        );
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.5, 5.0))));
        assert_eq!(genie.effects.transcripts, [transcript]);
        let generation = genie.effects.generation;
        let line = "GENE1 p.Lys3Arg · c.8A>G".to_owned();
        let changes = Changes {
            lines: vec![line.clone()],
            others: 2,
        };
        let _ = genie.update(Message::Effects(generation, changes.clone()));
        assert!(shows(&genie, &line));
        assert!(shows(&genie, "+2 more transcripts"));
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.7, 6.0))));
        assert_eq!(genie.effects.generation, generation);
        assert!(shows(&genie, &line));
        let _ = genie.update(Message::TrackClicked(0, 0, over(20.5, 5.0)));
        let _ = genie.update(Message::TrackHovered(0, 0, None));
        assert_eq!(genie.pinned.as_ref().unwrap().effects, changes);
        assert!(genie.copy_text().unwrap().contains(&line));
        let _ = genie.update(Message::Effects(generation - 1, Changes::default()));
        assert_eq!(genie.pinned.as_ref().unwrap().effects, changes);
    }

    #[test]
    fn exports_pack_only_the_reads_in_view() {
        let mut genie = opened();
        go(&mut genie, "chr1:1-100");
        settle(&mut genie);
        let reads = [10, 500, 510, 520]
            .map(|start| read("read", start))
            .to_vec();
        add_reads(&mut genie, reads);
        let session = genie.session.as_ref().unwrap();
        let reads = session.tracks.last().unwrap();
        let rows = |repack| super::view::shapes(session, reads, repack).1.rows;
        assert_eq!((rows(false), rows(true)), (3, 1));
        let theme = genie.theme();
        let image = export::render(genie.tracks(session, true), genie.width, &theme).unwrap();
        let live = export::render(genie.tracks(session, false), genie.width, &theme).unwrap();
        assert!(image.height < live.height);
    }

    #[test]
    fn hovering_a_read_shows_its_card() {
        let mut genie = with_reads();
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.0, 5.0))));
        assert!(shows(&genie, "read7"));
        assert!(shows(&genie, "CIGAR 40M"));
        assert!(shows(&genie, "40 bp · forward strand · MAPQ 60"));
    }

    #[test]
    fn read_cards_list_fields_and_their_filters_load_the_reads_again() {
        let mut genie = with_reads();
        let _ = genie.update(Message::TrackClicked(0, 0, over(20.0, 5.0)));
        assert!(shows(&genie, "MAPQ"));
        let choice = super::Choice {
            track: 0,
            label: "MAPQ".to_owned(),
            item: "60".to_owned(),
            at: Point::new(10.0, 10.0),
            sample: false,
        };
        let _ = genie.update(Message::Field(choice));
        assert!(shows(&genie, "Keep only 60"));
        assert!(shows(&genie, "At least"));
        assert!(!shows(&genie, "Label with this field"));
        assert!(!shows(&genie, "Group by this tag"));
        let tag = super::Choice {
            track: 0,
            label: "NM".to_owned(),
            item: "1".to_owned(),
            at: Point::new(10.0, 10.0),
            sample: false,
        };
        let _ = genie.update(Message::Field(tag));
        assert!(shows(&genie, "Group by this tag"));
        let mut ui = simulator(genie.view());
        ui.click("Color by this tag").unwrap();
        let color = Message::TrackChanged(0, Change::Color(*b"NM"));
        assert!(ui.into_messages().any(|message| message == color));
        let _ = genie.update(color);
        assert_eq!(
            genie.session.as_ref().unwrap().tracks[0].options.color,
            Some(*b"NM")
        );
        assert!(!shows(&genie, "Group by this tag"));
        let _ = genie.update(Message::TrackMenu(0, Point::new(20.5, 40.0)));
        assert!(shows(&genie, "Color by NM"));
        let _ = genie.update(Message::MenuDismissed);
        let rule = Rule {
            label: "MAPQ".to_owned(),
            test: Test::AtLeast(61.0),
        };
        let _ = genie.update(Message::Filter(0, Filtering::Add(rule)));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.filter.rules.len(), 1);
        assert!(track.slot.loaded.is_none());
    }

    #[test]
    fn split_read_cards_list_the_other_parts_and_go_there() {
        let mut genie = opened();
        let mut split = read("split7", 10);
        split.cigar = vec![
            (genie_core::alignment::Op::Match, 30),
            (genie_core::alignment::Op::SoftClip, 10),
        ];
        split.tags.parts = vec![genie_core::alignment::Part {
            contig: "chr2".to_owned(),
            start: 99,
            reverse: true,
            mapq: 60,
        }];
        add_reads(&mut genie, vec![split]);
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(20.0, 5.0))));
        assert!(shows(&genie, "Other part"));
        assert!(shows(&genie, "chr2:100 - · MAPQ 60"));
        let _ = genie.update(Message::TrackClicked(0, 0, over(20.0, 5.0)));
        let _ = genie.update(Message::TrackHovered(0, 0, None));
        let text = genie.copy_text().unwrap();
        assert!(text.ends_with("Other part: chr2:100 - · MAPQ 60"), "{text}");
        press(&mut genie, "chr2:100 - · MAPQ 60");
        settle(&mut genie);
        let locus = genie.session.as_ref().unwrap().locus();
        assert!(locus.starts_with("chr2:"), "{locus}");
    }

    #[test]
    fn only_feature_tracks_offer_colors() {
        for make in [with_reads as fn() -> Genie, with_variants] {
            let mut other = make();
            let _ = other.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
            assert!(shows(&other, "Squished"));
            assert!(
                simulator(other.view())
                    .find(selector::id("swatches"))
                    .is_err()
            );
        }
        let mut features = with_track();
        let _ = features.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        assert!(
            simulator(features.view())
                .find(selector::id("swatches"))
                .is_ok()
        );
    }

    fn with_fields() -> Genie {
        let mut genie = with_track();
        let region = Region::between(0, 1_000);
        let values: Vec<String> = (1..=8).map(|index| format!("value{index}")).collect();
        let feature = Feature::new("BRCA1", Region::between(10, 20), Strand::Reverse)
            .with_extra(values.join("\t"));
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        track.accept_at(
            0,
            0,
            region,
            Ok(Arc::new(Loaded::features(region, vec![feature]))),
        );
        genie
    }

    fn with_two_features() -> Genie {
        let mut genie = with_track();
        accept_two(&mut genie);
        genie
    }

    fn accept_two(genie: &mut Genie) {
        let region = Region::between(0, 1_000);
        let features = vec![
            Feature::new("BRCA1", Region::between(10, 20), Strand::Reverse).with_extra("keep\t0.5"),
            Feature::new("BRCA2", Region::between(40, 50), Strand::Forward)
                .with_extra("other\t0.01"),
        ];
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.slot.wanted = Some((0, region));
        track.accept_at(
            0,
            0,
            region,
            Ok(Arc::new(Loaded::features(region, features))),
        );
    }

    fn shown_names(genie: &Genie) -> Vec<String> {
        let track = &genie.session.as_ref().unwrap().tracks[0];
        match &track.data(0).unwrap().content {
            Content::Features(annotation) => annotation
                .features
                .iter()
                .map(|feature| feature.name().to_owned())
                .collect(),
            _ => Vec::new(),
        }
    }

    fn field_rule(label: &str, test: Test) -> Rule {
        Rule {
            label: label.to_owned(),
            test,
        }
    }

    #[test]
    fn filters_keep_matching_features_and_labels_use_a_field() {
        let mut genie = with_two_features();
        let keep = field_rule("Column 13", Test::Keep("keep".to_owned()));
        let _ = genie.update(Message::Filter(0, Filtering::Add(keep)));
        assert_eq!(shown_names(&genie), ["BRCA1"]);
        let least = field_rule("Column 14", Test::AtLeast(0.1));
        let _ = genie.update(Message::Filter(0, Filtering::Add(least)));
        let _ = genie.update(Message::Filter(0, Filtering::Remove(0)));
        assert_eq!(shown_names(&genie), ["BRCA1"]);
        let _ = genie.update(Message::Filter(0, Filtering::Remove(0)));
        assert_eq!(shown_names(&genie), ["BRCA1", "BRCA2"]);
        let label = Filtering::Label(Some("Column 13".to_owned()));
        let _ = genie.update(Message::Filter(0, label));
        assert_eq!(shown_names(&genie), ["keep", "other"]);
        let _ = genie.update(Message::Filter(0, Filtering::Label(None)));
        assert_eq!(shown_names(&genie), ["BRCA1", "BRCA2"]);
    }

    fn press(genie: &mut Genie, words: &str) {
        let mut ui = simulator(genie.view());
        ui.click(words).unwrap();
        for message in ui.into_messages() {
            let _ = genie.update(message);
        }
    }

    fn with_filtered() -> Genie {
        let mut genie = with_two_features();
        let least = field_rule("Column 14", Test::AtLeast(0.1));
        let _ = genie.update(Message::Filter(0, Filtering::Add(least)));
        let label = Filtering::Label(Some("Column 13".to_owned()));
        let _ = genie.update(Message::Filter(0, label));
        genie
    }

    #[test]
    fn pinned_card_values_set_filters_and_labels() {
        let mut genie = with_two_features();
        let _ = genie.update(Message::TrackClicked(0, 0, over(15.0, 5.0)));
        press(&mut genie, "keep");
        assert!(shows(&genie, "Keep only keep"));
        assert!(!shows(&genie, "At least keep"));
        press(&mut genie, "Keep only keep");
        assert_eq!(shown_names(&genie), ["BRCA1"]);
        press(&mut genie, "0.5");
        assert!(shows(&genie, "At most"));
        press(&mut genie, "Label with this field");
        assert_eq!(shown_names(&genie), ["0.5"]);
        press(&mut genie, "0.5");
        let _ = genie.update(Message::MenuDismissed);
        assert!(!shows(&genie, "At most"));
    }

    #[test]
    fn zoomed_out_bigbed_densities_load_again_with_their_filter() {
        let path =
            PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../genie-formats/tests/data/ccres.bb");
        let mut genie = opened();
        let source = crate::track::open(path).unwrap();
        let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
        let region = Region::between(0, 1_000);
        let accept = |genie: &mut Genie| {
            let kept = crate::track::Kept {
                kept: vec![Region::between(500, 900)],
                all: vec![Region::between(100, 400), Region::between(500, 900)],
            };
            let track = &mut genie.session.as_mut().unwrap().tracks[0];
            track.slot.wanted = Some((0, region));
            let density = Loaded::kept_density(region, kept, 1);
            track.accept_at(0, 0, region, Ok(Arc::new(density)));
        };
        accept(&mut genie);
        let rule = field_rule("Class", Test::Keep("CTCF-only".to_owned()));
        let _ = genie.update(Message::Filter(0, Filtering::Add(rule)));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert!(track.slot.loaded.is_none());
        assert!(track.slot.wanted.is_some());
        accept(&mut genie);
        assert!(shows(&genie, "1 of 2"));
    }

    #[test]
    fn names_that_the_filter_hides_get_a_note() {
        let mut genie = with_two_features();
        let named = genie_core::Named {
            name: "TP53".to_owned(),
            contig: 0,
            span: Region::between(100, 200),
        };
        assert_eq!(genie.filtered_for(&named), [] as [u64; 0]);
        let keep = field_rule("Column 13", Test::Keep("keep".to_owned()));
        let _ = genie.update(Message::Filter(0, Filtering::Add(keep)));
        assert_eq!(genie.filtered_for(&named), [0]);
        let elsewhere = genie_core::Named { contig: 1, ..named };
        assert_eq!(genie.filtered_for(&elsewhere), [] as [u64; 0]);
        let checked = Filtering::Checked("BRCA1".to_owned(), false);
        let _ = genie.update(Message::Filter(0, checked));
        assert!(!shows(
            &genie,
            "BRCA1 is hidden by the filter of genes.bed.gz."
        ));
        let checked = Filtering::Checked("TP53".to_owned(), true);
        let _ = genie.update(Message::Filter(0, checked));
        assert!(shows(
            &genie,
            "TP53 is hidden by the filter of genes.bed.gz."
        ));
    }

    #[test]
    fn typed_numbers_set_at_least_and_at_most_rules() {
        let rules = |genie: &Genie| {
            genie.session.as_ref().unwrap().tracks[0]
                .filter
                .rules
                .clone()
        };
        let mut genie = with_two_features();
        let _ = genie.update(Message::TrackClicked(0, 0, over(15.0, 5.0)));
        press(&mut genie, "0.5");
        assert_eq!(genie.field_draft.as_deref(), Some("0.5"));
        let _ = genie.update(Message::Filter(0, Filtering::Draft("0.25".to_owned())));
        assert!(shows(&genie, "At least"));
        press(&mut genie, "At least");
        assert_eq!(
            rules(&genie),
            [field_rule("Column 14", Test::AtLeast(0.25))]
        );
        assert_eq!(shown_names(&genie), ["BRCA1"]);
        press(&mut genie, "0.5");
        let _ = genie.update(Message::Filter(0, Filtering::Draft("a lot".to_owned())));
        press(&mut genie, "At most");
        assert_eq!(rules(&genie).len(), 1);
        let _ = genie.update(Message::Filter(0, Filtering::Draft("0.75".to_owned())));
        press(&mut genie, "At most");
        assert_eq!(
            rules(&genie)[1],
            field_rule("Column 14", Test::AtMost(0.75))
        );
    }

    #[test]
    fn track_menus_with_rules_are_wider() {
        let width = |genie: &Genie| {
            simulator(genie.view())
                .find(selector::id("menu"))
                .unwrap()
                .bounds()
                .width
        };
        let mut plain = with_two_features();
        let _ = plain.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        let mut filtered = with_filtered();
        let _ = filtered.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        assert!(width(&filtered) > width(&plain) + 50.0);
    }

    #[test]
    fn the_track_menu_lists_rules_and_removes_them() {
        let mut genie = with_filtered();
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        assert!(shows(&genie, "Column 14 ≥ 0.1"));
        press(&mut genie, "Label with name");
        assert_eq!(shown_names(&genie), ["BRCA1"]);
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 200.0)));
        assert!(!shows(&genie, "Label with name"));
        let mut ui = simulator(genie.view());
        ui.click(selector::id("rule-0")).unwrap();
        for message in ui.into_messages() {
            let _ = genie.update(message);
        }
        assert_eq!(shown_names(&genie), ["BRCA1", "BRCA2"]);
    }

    #[test]
    fn chips_at_the_right_edge_stay_clear_of_the_scrollbar() {
        let room = |genie: &Genie, words: &str| {
            let mut ui = simulator(genie.view());
            let lane = ui.find(selector::id("lane-0")).unwrap().bounds();
            let chip = ui.find(words).unwrap().bounds();
            lane.x + lane.width - (chip.x + chip.width)
        };
        let mut rows = with_rows(3);
        let _ = rows.update(Message::Lane(0, Lane::Resized(-25.0)));
        let _ = rows.update(Message::Lane(0, Lane::Resized(-30.0)));
        let _ = rows.update(Message::Lane(0, Lane::Released));
        let mut filtered = with_two_features();
        let keep = field_rule("Column 13", Test::Keep("keep".to_owned()));
        let _ = filtered.update(Message::Filter(0, Filtering::Add(keep)));
        for (genie, words) in [(&rows, "+2 rows"), (&filtered, "1 of 2")] {
            let room = room(genie, words);
            assert!(
                room >= genie_render::scene::LABEL_INSET - 0.5,
                "{words}: {room}"
            );
        }
    }

    #[test]
    fn filtered_tracks_show_a_count_chip() {
        let mut genie = with_two_features();
        assert!(!shows(&genie, "1 of 2"));
        let keep = field_rule("Column 13", Test::Keep("keep".to_owned()));
        let _ = genie.update(Message::Filter(0, Filtering::Add(keep)));
        assert!(shows(&genie, "1 of 2"));
        press(&mut genie, "1 of 2");
        assert!(shows(&genie, "Column 13 = keep"));
        let session = genie.session.as_ref().unwrap();
        assert!(
            simulator(genie.export_view(session))
                .find("1 of 2")
                .is_err()
        );
    }

    fn variant_count(genie: &Genie) -> usize {
        let track = &genie.session.as_ref().unwrap().tracks[0];
        match &track.data(0).unwrap().content {
            Content::Variants(calls) => calls.variants.len(),
            _ => 0,
        }
    }

    #[test]
    fn variant_tracks_filter_by_quality_and_filter() {
        let mut genie = with_variants();
        let high = field_rule("Quality", Test::AtLeast(60.0));
        let _ = genie.update(Message::Filter(0, Filtering::Add(high)));
        assert_eq!(variant_count(&genie), 0);
        let _ = genie.update(Message::Filter(0, Filtering::Remove(0)));
        let pass = field_rule("Filter", Test::Keep("PASS".to_owned()));
        let _ = genie.update(Message::Filter(0, Filtering::Add(pass)));
        assert_eq!(variant_count(&genie), 1);
    }

    #[test]
    fn sessions_keep_track_filters() {
        let genie = with_filtered();
        let saved = genie.saved().unwrap();
        let filter = saved.tracks[0].filter.clone();
        assert_eq!(filter.rules, [field_rule("Column 14", Test::AtLeast(0.1))]);
        assert_eq!(filter.label.as_deref(), Some("Column 13"));
        let mut restored = Genie::default();
        let _ = restored.restore(saved);
        let _ = restored.update(Message::Opened(Ok(reference())));
        let _ = restored.update(Message::TrackOpened(Ok(source("genes.bed.gz"))));
        let track = &restored.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.filter, filter);
    }

    /// A session can name an INFO key, as `least = DP: 10`. The rule then takes the label of the
    /// field of that key.
    #[test]
    fn session_filters_can_name_info_keys() {
        let genie = with_variants();
        let mut saved = genie.saved().unwrap();
        saved.tracks[0].filter.rules = vec![field_rule("DP", Test::AtLeast(10.0))];
        let mut restored = Genie::default();
        let _ = restored.restore(saved);
        let _ = restored.update(Message::Opened(Ok(reference())));
        let _ = restored.update(Message::TrackOpened(Ok(variant_source())));
        let track = &mut restored.session.as_mut().unwrap().tracks[0];
        assert_eq!(
            track.filter.rules,
            [field_rule("Read depth", Test::AtLeast(10.0))]
        );
        let region = Region::between(0, 1_000);
        track.slot.wanted = Some((0, region));
        let variants = vec![site(20, vec![Call::Het, Call::Alternate])];
        let loaded = Loaded::variants(region, variants, 2);
        track.accept_at(0, 0, region, Ok(Arc::new(loaded)));
        assert_eq!(variant_count(&restored), 1);
    }

    #[test]
    fn new_data_follows_the_filter() {
        let mut genie = with_track();
        let hide = field_rule("Column 13", Test::Hide("keep".to_owned()));
        let _ = genie.update(Message::Filter(0, Filtering::Add(hide)));
        accept_two(&mut genie);
        assert_eq!(shown_names(&genie), ["BRCA2"]);
        let track = &genie.session.as_ref().unwrap().tracks[0];
        let (_, all) = track.slot.loaded.as_ref().unwrap();
        assert!(
            matches!(&all.content, Content::Features(annotation) if annotation.features.len() == 2)
        );
    }

    #[test]
    fn hover_cards_show_six_fields_and_pinned_cards_show_all() {
        let mut genie = with_fields();
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(15.0, 5.0))));
        assert!(shows(&genie, "Column 13"));
        assert!(shows(&genie, "value6"));
        assert!(!shows(&genie, "value7"));
        assert!(shows(&genie, "+2 fields: click to see all"));
        let _ = genie.update(Message::TrackClicked(0, 0, over(15.0, 5.0)));
        let _ = genie.update(Message::TrackHovered(0, 0, None));
        assert!(shows(&genie, "value8"));
        assert!(!shows(&genie, "+2 fields: click to see all"));
        let text = genie.copy_text().unwrap();
        assert_eq!(text.lines().last(), Some("Column 20: value8"));
    }

    #[test]
    fn hovering_empty_space_shows_no_card() {
        let mut genie = with_features();
        let _ = genie.update(Message::TrackHovered(0, 0, Some(over(500.0, 5.0))));
        assert!(genie.hover.is_none());
    }

    #[test]
    fn clicking_pins_the_card_until_dismissed() {
        let mut genie = with_features();
        let _ = genie.update(Message::TrackClicked(0, 0, over(15.0, 5.0)));
        let _ = genie.update(Message::TrackHovered(0, 0, None));
        assert!(shows(&genie, "chr1:11-20"));
        let _ = genie.update(Message::Command(Command::Dismiss));
        assert!(!shows(&genie, "chr1:11-20"));
    }

    #[test]
    fn removing_a_track_drops_its_cards() {
        let mut genie = with_features();
        let _ = genie.update(Message::TrackClicked(0, 0, over(15.0, 5.0)));
        let _ = genie.update(Message::TrackChanged(0, Change::Remove));
        assert!(genie.pinned.is_none());
    }

    #[test]
    fn menus_open_where_the_pointer_is_on_screen() {
        let mut genie = with_track();
        let _ = genie.update(Message::Scrolled(50.0));
        let _ = genie.update(Message::TrackMenu(0, Point::new(10.0, 300.0)));
        assert_eq!(genie.menu, Some((0, Point::new(10.0, 250.0))));
    }

    #[test]
    fn opening_a_reference_remembers_it() {
        assert_eq!(
            opened().recent.entries(),
            [Entry::Location(Location::File(PathBuf::from("ref.fa")))]
        );
        let mut genie = Genie::default();
        let mut human = Arc::try_unwrap(reference()).unwrap();
        human.genome = Some("hg38".to_owned());
        let _ = genie.update(Message::Opened(Ok(Arc::new(human))));
        assert_eq!(genie.recent.entries(), [Entry::Genome("hg38".to_owned())]);
    }

    #[test]
    fn recent_genomes_open_from_the_start_view() {
        let mut genie = Genie::default();
        genie.recent.add(Entry::Genome("mm10".to_owned()));
        let mut ui = simulator(genie.view());
        ui.click("Mouse GRCm38").unwrap();
        assert_eq!(
            ui.into_messages().collect::<Vec<_>>(),
            [Message::Genome("mm10".to_owned())]
        );
    }

    #[test]
    fn typing_a_contig_prefix_lists_matches() {
        let mut genie = opened();
        let _ = genie.update(Message::LocusEdited("chr".to_owned()));
        assert!(shows(&genie, "chr1"));
        assert!(shows(&genie, "chr2"));
    }

    #[test]
    fn typing_a_range_hides_suggestions() {
        let mut genie = opened();
        let _ = genie.update(Message::LocusEdited("chr1:5".to_owned()));
        assert!(!shows(&genie, "chr2"));
    }

    #[test]
    fn clicking_a_suggestion_opens_that_contig() {
        let mut genie = opened();
        let _ = genie.update(Message::LocusEdited("chr".to_owned()));
        let mut ui = simulator(genie.view());
        ui.click("chr2").unwrap();
        for message in ui.into_messages() {
            let _ = genie.update(message);
        }
        assert!(shows(&genie, "chr2:1-500"));
    }

    #[test]
    fn arrow_keys_pick_a_suggestion() {
        let mut genie = opened();
        let _ = genie.update(Message::LocusEdited("chr".to_owned()));
        let _ = genie.update(Message::Command(Command::NextSuggestion));
        let _ = genie.update(Message::Command(Command::NextSuggestion));
        let _ = genie.update(Message::LocusSubmitted);
        assert!(shows(&genie, "chr2:1-500"));
    }

    #[test]
    fn previous_wraps_to_the_last_suggestion() {
        let mut genie = opened();
        let _ = genie.update(Message::LocusEdited("chr".to_owned()));
        let _ = genie.update(Message::Command(Command::PreviousSuggestion));
        let _ = genie.update(Message::LocusSubmitted);
        assert!(shows(&genie, "chr2:1-500"));
    }

    #[test]
    fn window_title_names_the_open_reference() {
        assert_eq!(Genie::default().title(), "genie");
        assert_eq!(opened().title(), "ref.fa · genie");
    }

    #[test]
    fn welcome_open_button_asks_for_a_file() {
        let genie = Genie::default();
        let mut ui = simulator(genie.view());
        ui.click("Open reference").unwrap();
        assert_eq!(ui.into_messages().collect::<Vec<_>>(), [Message::Open]);
    }

    #[test]
    fn the_start_view_has_no_welcome_note() {
        let genie = Genie::default();
        let mut ui = simulator(genie.view());
        assert!(ui.find("Open reference").is_ok());
        assert!(ui.find("Pick a genome or open a reference.").is_err());
    }

    #[test]
    fn appearance_button_cycles_appearance() {
        let mut genie = Genie::default();
        let mut ui = simulator(genie.view());
        ui.click(selector::id("appearance")).unwrap();
        for message in ui.into_messages() {
            let _ = genie.update(message);
        }
        assert_eq!(genie.settings.appearance, Appearance::Light);
    }

    #[test]
    fn system_mode_changes_the_theme() {
        let mut genie = Genie::default();
        let _ = genie.update(Message::SystemModeChanged(Mode::Dark));
        assert!(genie.theme().extended_palette().is_dark);
    }

    #[test]
    fn export_view_has_a_locus_line_and_every_track() {
        let genie = with_track();
        let session = genie.session.as_ref().unwrap();
        let mut ui = simulator(genie.export_view(session));
        for text in ["ref.fa", "chr1:1-1,000", "Sequence", "genes.bed.gz"] {
            assert!(ui.find(text).is_ok(), "{text}");
        }
        assert!(ui.find(selector::id("overview")).is_err());
    }

    #[test]
    fn exports_ask_for_a_title_and_the_parts_of_the_figure() {
        let mut genie = with_track();
        let _ = genie.update(Message::Command(Command::Export));
        for text in [
            "Export view",
            "File",
            "Image",
            "Web page",
            "Web viewer",
            "Title",
            "Scale bar",
            "Annotations",
            "Export…",
        ] {
            assert!(shows(&genie, text), "{text}");
        }
        let _ = genie.update(Message::Figure(Figuring::Title("TP53 promoter".to_owned())));
        let _ = genie.update(Message::Figure(Figuring::Scale));
        let _ = genie.update(Message::Figure(Figuring::Bands));
        let figure = &genie.session.as_ref().unwrap().figure;
        assert_eq!(
            figure,
            &crate::export::Figure {
                title: "TP53 promoter".to_owned(),
                scale: false,
                bands: false,
            }
        );
        let _ = genie.update(Message::Figure(Figuring::Export));
        assert!(!shows(&genie, "Export view"));
        let saved = genie.saved().unwrap();
        assert_eq!(saved.figure.title, "TP53 promoter");
        let mut restored = Genie::default();
        let _ = restored.restore(saved);
        let _ = restored.update(Message::Opened(Ok(reference())));
        assert!(!restored.session.as_ref().unwrap().figure.scale);
    }

    /// The export dialog saves one web page with the web viewer in it. A build without the web
    /// viewer says so in place of asking for the file. The title of the page is the title of the
    /// figure, or the locus of the view.
    #[test]
    fn the_export_dialog_saves_web_pages() {
        let mut genie = with_links();
        let _ = genie.update(Message::Command(Command::Export));
        let _ = genie.update(Message::Figure(Figuring::Output(Output::Page)));
        assert_eq!(genie.output, Output::Page);
        let session = genie.session.as_ref().unwrap();
        let locus = genie_core::Locus {
            name: session.reference.assembly.contigs()[session.contig]
                .name
                .clone(),
            span: genie_core::Span::Region(session.viewport.visible()),
        };
        assert_eq!(session.page().unwrap().title(), locus.to_string());
        let _ = genie.update(Message::Figure(Figuring::Title("TP53 promoter".to_owned())));
        let session = genie.session.as_ref().unwrap();
        assert_eq!(session.page().unwrap().title(), "TP53 promoter");
        let _ = genie.update(Message::Figure(Figuring::Export));
        let missing = shows(&genie, crate::webpage::MISSING);
        assert_eq!(missing, !crate::webpage::has_viewer());
        let path = PathBuf::from("/data/view.html");
        let _ = genie.update(Message::PageExported(Ok(path), String::new()));
        assert!(shows(&genie, "Saved view.html."));
    }

    #[test]
    fn the_export_dialog_writes_the_file_of_the_web_viewer() {
        let mut genie = with_segments();
        let _ = genie.update(Message::Command(Command::Export));
        let _ = genie.update(Message::Figure(Figuring::Output(Output::Viewer)));
        assert_eq!(genie.output, Output::Viewer);
        let note = "1 track is not in the file, because the web viewer shows only features, \
                    variants, reads, signals, Hi-C maps and links.";
        let page = genie.session.as_ref().unwrap().page().unwrap();
        assert_eq!(page.note, note);
        let path = PathBuf::from("/data/view.json");
        let _ = genie.update(Message::PageExported(Ok(path.clone()), page.note));
        assert!(shows(&genie, &format!("Saved view.json. {note}")));
        let _ = genie.update(Message::PageExported(Ok(path.clone()), String::new()));
        assert!(shows(&genie, "Saved view.json."));
        // The web viewer shows one contig.
        genie.session.as_mut().unwrap().genome = true;
        let _ = genie.update(Message::PagePicked(Some(path)));
        let fault =
            "The web viewer cannot show the whole genome. Go to a locus, then export again.";
        assert!(shows(&genie, fault));
    }

    /// The web viewer has no overlays and no comparisons. Each signal that shows in the app gets a
    /// lane with its own values there, and a note says so. An overlay on a hidden track does not
    /// show in the app, so it is not in the file.
    #[test]
    fn pages_give_each_signal_a_lane_with_its_own_values() {
        let page = |genie: &Genie| genie.session.as_ref().unwrap().page().unwrap();
        let overlaid = "The overlaid tracks have lanes of their own in the file, because the web \
                        viewer has no overlays.";
        let compared = "The tracks with a comparison show only their own data in the file, \
                        because the web viewer has no comparisons.";
        let mut genie = with_two_signals();
        assert_eq!((page(&genie).tracks.len(), &*page(&genie).note), (2, ""));
        let _ = genie.update(Message::TrackChanged(1, Change::Overlay(0)));
        assert_eq!(
            (page(&genie).tracks.len(), &*page(&genie).note),
            (2, overlaid)
        );
        genie.session.as_mut().unwrap().tracks[0].hidden = true;
        assert_eq!((page(&genie).tracks.len(), &*page(&genie).note), (0, ""));
        let genie = with_compared();
        assert_eq!(
            (page(&genie).tracks.len(), &*page(&genie).note),
            (2, compared)
        );
        let mut genie = with_comparison();
        genie.session.as_mut().unwrap().tracks[1].hidden = true;
        assert_eq!(
            (page(&genie).tracks.len(), &*page(&genie).note),
            (1, compared)
        );
    }

    /// The file has the contacts of the bins in view and the links in view, with their fields. The
    /// web viewer reads both.
    #[test]
    fn pages_hold_the_contacts_and_the_links_in_view() {
        let scratch = crate::scratch::Scratch::new("web-contacts");
        let mut genie = Genie::default();
        genie.settings.motion = false;
        let reference = scratch.reference(&[("chr1", &"ACGT".repeat(750))]);
        let _ = genie.update(Message::Opened(Ok(reference)));
        let _ = genie.update(Message::Resized(1_000.0));
        let map = include_bytes!("../../genie-formats/tests/data/contacts.hic");
        let links = "#c1\ts1\te1\tc2\ts2\te2\tname\tscore\tst1\tst2\tFDR\n\
                     chr1\t100\t200\tchr1\t700\t800\tloop\t9\t.\t.\t0.01\n\
                     chr1\t2500\t2600\tchr1\t2800\t2900\tfar\t1\t.\t.\t0.5\n";
        for file in [
            scratch.file("map.hic", map),
            scratch.file("loops.bedpe", links),
        ] {
            let source = crate::track::open(file).unwrap();
            let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
        }
        typed(&mut genie, "chr1:1-1000");
        genie.load_now();
        let session = genie.session.as_ref().unwrap();
        let page = session.page().unwrap();
        assert_eq!((page.tracks.len(), &*page.note), (2, ""));
        let text = page.text(&session.reference).unwrap();
        assert!(
            text.contains("loop") && !text.contains("\\tfar\\t"),
            "{text}"
        );
        let mut viewer =
            genie_web::viewer::Viewer::from_page(&text, &|_| Err(String::new())).unwrap();
        viewer.page(false, crate::svg::width);
        let titles: std::collections::BTreeSet<String> = (0..400)
            .flat_map(|y| (0..800).step_by(9).map(move |x| (x as f32, y as f32)))
            .filter_map(|(x, y)| Some(viewer.card_at(x, y)?.title))
            .collect();
        assert!(
            titles.contains("Contact") && titles.contains("loop"),
            "{titles:?}"
        );
        // The page has no virtual 4C, and the note says so.
        genie.session.as_mut().unwrap().tracks[0].plot.viewpoint = Some(500);
        let note = genie.session.as_ref().unwrap().page().unwrap().note;
        assert_eq!(
            note,
            "The file does not have the virtual 4C of a Hi-C track."
        );
    }

    /// The file of a wide view has the length of its piece of the reference in place of the bases.
    #[test]
    fn pages_of_wide_views_have_no_bases() {
        let mut genie = human_genome();
        genie.settings.motion = false;
        typed(&mut genie, "chr1:1-3000000");
        let session = genie.session.as_ref().unwrap();
        let text = session.page().unwrap().text(&session.reference).unwrap();
        assert!(
            text.contains(r#""length": 3000000"#) && !text.contains("sequence"),
            "{text}"
        );
        let viewer = genie_web::viewer::Viewer::open(&text).unwrap();
        assert_eq!(viewer.locus(), "chr1:1-3,000,000");
    }

    /// The file of the web viewer keeps the groups by haplotype and the lanes of the consensus.
    /// It does not have the haplotypes of a variant track, so those reads have no groups there.
    #[test]
    fn pages_keep_the_haplotypes_and_the_consensus_of_reads() {
        use genie_formats::json::Json;
        let mut genie = with_consensus();
        go(&mut genie, "chr1:11-50");
        let kept = |genie: &Genie| -> Vec<(&str, Json)> {
            let page = genie.session.as_ref().unwrap().page().unwrap();
            let (mut options, _) = page.tracks.into_iter().next().unwrap();
            options.retain(|(key, _)| ["group", "consensus"].contains(key));
            options
        };
        let group = ("group", Json::Text("phase".to_owned()));
        let consensus = ("consensus", Json::Bool(true));
        assert_eq!(kept(&genie), [group.clone(), consensus.clone()]);
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        track.options.phase = Some(crate::track::Phase {
            track: 1,
            sample: 0,
        });
        assert_eq!(kept(&genie), [consensus]);
        let track = &mut genie.session.as_mut().unwrap().tracks[0];
        (track.options.phase, track.plot.consensus) = (None, false);
        assert_eq!(kept(&genie), [group]);
        genie.session.as_mut().unwrap().tracks[0].options.group = Grouping::Strand;
        assert_eq!(kept(&genie), []);
    }

    /// A genie with a track and a region in view that exports a figure with a title.
    fn titled() -> Genie {
        let mut genie = with_track();
        let session = genie.session.as_mut().unwrap();
        let exon = Some("Exon 2".to_owned());
        session.marks.add(0, Region::between(100, 300), exon);
        session.figure.title = " TP53 promoter ".to_owned();
        genie
    }

    #[test]
    fn figures_show_the_title_the_scale_bar_and_the_regions_in_view() {
        let genie = titled();
        let session = genie.session.as_ref().unwrap();
        let svg = genie.figure(session);
        for text in [">TP53 promoter</tspan>", ">Exon 2</text>", ">100 bp</text>"] {
            assert!(svg.contains(text), "{text}\n{svg}");
        }
        let mut ui = simulator(genie.export_view(session));
        assert!(ui.find("TP53 promoter").is_ok());
        assert!(ui.find(selector::id("figure-bands")).is_ok());
        assert!(ui.find(selector::id("scale-bar")).is_ok());
    }

    #[test]
    fn figures_leave_out_the_parts_that_are_off() {
        let mut genie = titled();
        let session = genie.session.as_mut().unwrap();
        session.figure = crate::export::Figure {
            title: String::new(),
            scale: false,
            bands: false,
        };
        let session = genie.session.as_ref().unwrap();
        let svg = genie.figure(session);
        for text in ["TP53 promoter", ">Exon 2</text>", ">100 bp</text>"] {
            assert!(!svg.contains(text), "{text}\n{svg}");
        }
        let mut ui = simulator(genie.export_view(session));
        assert!(ui.find(selector::id("figure-bands")).is_err());
        assert!(ui.find(selector::id("scale-bar")).is_err());
    }

    #[test]
    fn a_long_title_leaves_no_room_for_the_scale_bar() {
        let mut genie = titled();
        let title = "TP53 promoter in the samples of the second run ".repeat(4);
        genie.session.as_mut().unwrap().figure.title = title;
        let session = genie.session.as_ref().unwrap();
        let svg = genie.figure(session);
        assert!(!svg.contains(">100 bp</text>"), "{svg}");
        let mut ui = simulator(genie.export_view(session));
        assert!(ui.find(selector::id("figure-bands")).is_ok());
        assert!(ui.find(selector::id("scale-bar")).is_err());
    }

    #[test]
    fn figures_with_panels_show_a_scale_bar_for_each_panel() {
        let mut genie = with_track();
        go(&mut genie, "chr1:101-200 chr1:401-900");
        let session = genie.session.as_ref().unwrap();
        let svg = genie.figure(session);
        for text in [">10 bp</text>", ">50 bp</text>"] {
            assert!(svg.contains(text), "{text}\n{svg}");
        }
        let mut ui = simulator(genie.export_view(session));
        assert!(ui.find(selector::id("scale-bar-1")).is_ok());
    }

    /// The number of pixels of a row of an image, from `from` to `to`, that are much darker or
    /// lighter than the top left pixel.
    fn inked(image: &export::Image, y: f32, (from, to): (u32, u32)) -> usize {
        let pixel = |x: u32, y: u32| image.rgba[((y * image.width + x) * 4) as usize];
        let background = pixel(4, 4);
        let y = (2.0 * y) as u32;
        (from..to)
            .filter(|&x| pixel(x, y).abs_diff(background) > 60)
            .count()
    }

    #[test]
    fn scale_bars_show_at_the_end_of_the_caption_and_of_each_header() {
        use genie_render::figure::{CAPTION_HEIGHT, HEADER_HEIGHT};

        let mut genie = with_track();
        let session = genie.session.as_ref().unwrap();
        let image = export::render(genie.export_view(session), genie.width, &genie.theme());
        let middle = CAPTION_HEIGHT / 2.0;
        assert!(inked(&image.unwrap(), middle, (1_790, 1_980)) > 150);
        go(&mut genie, "chr1:101-200 chr1:401-900");
        let session = genie.session.as_ref().unwrap();
        let image = export::render(genie.export_view(session), genie.width, &genie.theme());
        let middle = CAPTION_HEIGHT + 1.0 + HEADER_HEIGHT / 2.0;
        assert!(inked(&image.unwrap(), middle, (1_890, 1_980)) > 80);
    }

    #[test]
    fn export_renders_at_twice_the_width() {
        let genie = with_track();
        let session = genie.session.as_ref().unwrap();
        let image = export::render(genie.export_view(session), genie.width, &genie.theme());
        let image = image.unwrap();
        assert_eq!(image.width, 2_000);
        assert!(image.height > 100);
    }

    fn notice_id(genie: &Genie) -> u64 {
        genie.notice.as_ref().unwrap().id
    }

    #[test]
    fn info_notices_fade_but_errors_stay() {
        let mut genie = opened();
        let _ = genie.update(Message::Exported(Ok(PathBuf::from("/data/a.png")), false));
        let _ = genie.update(Message::NoticeExpired(notice_id(&genie)));
        assert!(genie.notice.is_none());
        let _ = genie.update(Message::Exported(
            Err("The disk is full.".to_owned()),
            false,
        ));
        let _ = genie.update(Message::NoticeExpired(notice_id(&genie)));
        assert!(shows(&genie, "The disk is full."));
    }

    #[test]
    fn old_timers_leave_newer_notices() {
        let mut genie = opened();
        let _ = genie.update(Message::Exported(Ok(PathBuf::from("/data/a.png")), false));
        let first = notice_id(&genie);
        let _ = genie.update(Message::Exported(Ok(PathBuf::from("/data/b.png")), false));
        let _ = genie.update(Message::NoticeExpired(first));
        assert!(shows(&genie, "Saved b.png."));
    }

    #[test]
    fn saved_exports_are_announced() {
        let mut genie = opened();
        let path = PathBuf::from("/data/chr1_1-1000.png");
        let _ = genie.update(Message::Exported(Ok(path), false));
        assert!(shows(&genie, "Saved chr1_1-1000.png."));
        let _ = genie.update(Message::Exported(
            Err("The disk is full.".to_owned()),
            false,
        ));
        assert!(shows(&genie, "The disk is full."));
    }

    #[test]
    fn cut_exports_say_so_until_the_next_notice() {
        let mut genie = opened();
        let path = PathBuf::from("/data/chr1_1-1000.png");
        let _ = genie.update(Message::Exported(Ok(path), true));
        let _ = genie.update(Message::NoticeExpired(notice_id(&genie)));
        assert!(shows(
            &genie,
            "Saved chr1_1-1000.png. The view is too tall. The image shows only the top part."
        ));
    }

    fn preparing_genie(name: &str) -> (Genie, Scratch, Work) {
        let scratch = Scratch::new(name);
        let cache = scratch.file("marker", "").parent().unwrap().join("cache");
        let data =
            PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../genie-formats/tests/data/reads.bam");
        let reads = scratch.file("reads.bam", std::fs::read(data).unwrap());
        let Ok(Check::Needs(work)) = prepare::check(&reads.into(), Some(&cache)) else {
            panic!("expected work");
        };
        let mut genie = opened();
        genie.cache = Some(cache);
        (genie, scratch, work)
    }

    fn preparing_id(genie: &Genie) -> u64 {
        genie.session.as_ref().unwrap().preparing[0].id
    }

    #[test]
    fn files_that_need_an_index_show_progress_until_stopped() {
        let (mut genie, _scratch, work) = preparing_genie("app-prepare-stop");
        let _ = genie.update(Message::Prepare(work));
        let id = preparing_id(&genie);
        let stop = Arc::clone(&genie.session.as_ref().unwrap().preparing[0].stop);
        let progress = Preparation::Progress(Step::Indexing, 0.45);
        let _ = genie.update(Message::Preparing(id, progress));
        assert!(shows(&genie, "Indexing reads.bam… 45 %"));
        let _ = genie.update(Message::Preparing(id, Preparation::Stop));
        assert!(genie.session.as_ref().unwrap().preparing.is_empty());
        assert!(stop.load(Ordering::Relaxed));
    }

    #[test]
    fn prepared_files_become_tracks_with_their_saved_settings() {
        let (mut genie, _scratch, work) = preparing_genie("app-prepare-done");
        let location = work.location.clone();
        let cache = genie.cache.clone().unwrap();
        let prepared = prepare::run(&work, &cache, &mut |_, _| {}, &AtomicBool::new(false));
        let mut saved = genie.saved().unwrap();
        let mut track = SavedTrack::plain(location.clone());
        track.name = Some("Tumor".to_owned());
        saved.tracks = vec![track];
        genie.restoring = Some(saved);
        genie.waiting = 1;
        let _ = genie.update(Message::Prepare(work));
        assert!(genie.restoring.is_none());
        let id = preparing_id(&genie);
        let source = crate::track::open_with(location, Some(prepared.unwrap())).map(Arc::new);
        let _ = genie.update(Message::Preparing(id, Preparation::Opened(source)));
        let session = genie.session.as_ref().unwrap();
        assert!(session.preparing.is_empty());
        assert_eq!(session.tracks.len(), 1);
        assert_eq!(session.tracks[0].name, "Tumor");
    }

    /// The other tracks of a session open first. The place of a prepared track counts the tracks
    /// that somebody moved in the meantime.
    #[test]
    fn prepared_files_keep_their_place_and_their_links_in_a_session() {
        let (mut genie, _scratch, work) = preparing_genie("app-prepare-place");
        let location = work.location.clone();
        let cache = genie.cache.clone().unwrap();
        let prepared = prepare::run(&work, &cache, &mut |_, _| {}, &AtomicBool::new(false));
        let others = ["normal.bam", "third.bam", "fourth.bam"].map(read_source);
        let mut saved = genie.saved().unwrap();
        let mut track = SavedTrack::plain(location.clone());
        track.splice_with = Some(0);
        let plain = |at: usize| SavedTrack::plain(others[at].location.clone());
        saved.tracks = vec![plain(0), track, plain(1), plain(2)];
        genie.restoring = Some(saved);
        genie.waiting = 4;
        let _ = genie.update(Message::Prepare(work));
        for other in others {
            let _ = genie.update(Message::TrackOpened(Ok(other)));
        }
        assert!(genie.restoring.is_none());
        genie.session.as_mut().unwrap().tracks.swap(1, 2);
        let id = preparing_id(&genie);
        let source = crate::track::open_with(location, Some(prepared.unwrap())).map(Arc::new);
        let _ = genie.update(Message::Preparing(id, Preparation::Opened(source)));
        let tracks = &genie.session.as_ref().unwrap().tracks;
        let names: Vec<&str> = tracks.iter().map(|track| track.name.as_str()).collect();
        assert_eq!(
            names,
            ["normal.bam", "reads.bam", "fourth.bam", "third.bam"]
        );
        assert_eq!(
            tracks[1].plot.splicing,
            Some(crate::track::Splice::Track(tracks[0].id))
        );
        assert!(genie.restoring.is_none());
    }

    #[test]
    fn sessions_keep_files_that_are_being_prepared() {
        let (mut genie, _scratch, work) = preparing_genie("app-prepare-saved");
        let location = work.location.clone();
        let _ = genie.update(Message::Prepare(work));
        let saved = genie.saved().unwrap();
        let locations: Vec<&Location> = saved.tracks.iter().map(|track| &track.location).collect();
        assert_eq!(locations, [&location]);
    }

    #[test]
    fn the_settings_show_the_cache_and_clear_it() {
        let (mut genie, _scratch, work) = preparing_genie("app-cache");
        let _ = genie.update(Message::ToggleSettings);
        let files = super::Preferring::Show(crate::settings::rows::Group::Files);
        let _ = genie.update(Message::Preferences(files));
        let _ = genie.update(Message::Cache(Caching::Measured(2_048)));
        assert!(shows(&genie, "2 KB"));
        let _ = genie.update(Message::Cache(Caching::Cleared(2_048)));
        assert!(shows(&genie, "Removed 2 KB of indexes and copies."));
        let _ = genie.update(Message::Cache(Caching::Measured(0)));
        let _ = genie.update(Message::Prepare(work));
        let _ = genie.update(Message::Cache(Caching::Clear));
        assert_eq!(genie.cache_size, Some(0));
    }

    /// The panel has the numbers of the reads in view, and it counts again when the view moves.
    #[test]
    fn panels_show_the_quality_of_the_reads_in_view() {
        use crate::app::Judging;
        let mut genie = opened();
        genie.settings.motion = false;
        let reads = (0..40)
            .map(|index| {
                let mut one = read(&format!("q{index}"), 100 + 10 * index);
                one.flags = if index % 4 == 0 { 0x10 } else { 0 };
                one.mapq = if index < 2 { 0 } else { 60 };
                one
            })
            .collect();
        add_reads(&mut genie, reads);
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        assert!(shows(&genie, "Read quality"));
        assert!(palette_shows(
            &mut genie,
            "quality",
            "Show the read quality"
        ));
        let _ = genie.update(Message::Quality(Judging::Open(0)));
        assert!(shows(&genie, "Read quality · reads.bam"));
        let all = "40 reads · 75 % forward · 0 % duplicates · 5 % MAPQ 0";
        assert!(shows(&genie, all));
        let width = genie.main_width(genie.session.as_ref().unwrap());
        // The histogram of the mapping qualities is the third of four.
        let place = Some((width * 0.75 - 16.0, 60.0));
        let _ = genie.update(Message::Quality(Judging::Hover(place)));
        assert!(shows(&genie, "MAPQ 60: 38 reads (95.0 %)"));
        let _ = genie.update(Message::Quality(Judging::Hover(None)));
        typed(&mut genie, "chr1:100-150");
        // Five reads are in view, and the ones at 100 and at 140 are reverse.
        assert!(shows(
            &genie,
            "5 reads · 60 % forward · 0 % duplicates · 40 % MAPQ 0"
        ));
        typed(&mut genie, "chr1:800-900");
        assert!(shows(&genie, "No reads in view."));
        let _ = genie.update(Message::Quality(Judging::Open(0)));
        assert!(genie.quality.is_none());
        let _ = genie.update(Message::Quality(Judging::Open(0)));
        let _ = genie.update(Message::TrackChanged(0, Change::Remove));
        assert!(genie.quality.is_none(), "the panel closes with its track");
    }

    /// The signal of a bedGraph track around the genes of a BED track has a row for each gene,
    /// from the highest mean. The bar has the words of the bin under the pointer, and a click
    /// goes to the gene of a row.
    #[test]
    fn panels_show_the_signal_around_the_features_of_a_track() {
        use genie_core::around::Anchor;
        use genie_render::around::Plan;

        let scratch = crate::scratch::Scratch::new("app-around");
        let mut genie = Genie::default();
        let (first, second) = ("A".repeat(10_000), "C".repeat(3_000));
        let reference = scratch.reference(&[("chr1", &first), ("chr2", &second)]);
        let _ = genie.update(Message::Opened(Ok(reference)));
        let genes = [
            "chr1\t3000\t4000\tg1\t0\t+\n",
            "chr1\t6000\t7000\tg2\t0\t-\n",
            "chr2\t1000\t1500\tg3\t0\t+\n",
        ];
        let signal = "chr1\t0\t5000\t2\nchr1\t5000\t10000\t8\n";
        for (name, text) in [
            ("genes.bed", genes.concat()),
            ("H3K4me3.bedgraph", signal.to_owned()),
        ] {
            let source = crate::track::open(scratch.file(name, text)).unwrap();
            let _ = genie.update(Message::TrackOpened(Ok(Arc::new(source))));
        }
        let _ = genie.update(Message::TrackMenu(0, Point::new(100.0, 40.0)));
        let mut ui = simulator(genie.view());
        ui.click("Signal around features").unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(messages.contains(&Message::Around(Surrounding::Open(0))));
        let words = "Show the signal around the features";
        assert!(palette_shows(&mut genie, "signal around", words));
        let _ = genie.update(Message::Around(Surrounding::Open(0)));
        assert!(shows(&genie, "Signal around genes.bed"));
        assert!(is_loading_in(&genie, "profile-panel"));
        let place = bounds_of(&genie, "profile-panel");
        let (number, job) = {
            let (session, panel) = (genie.session.as_ref(), genie.profiles.as_ref());
            let (session, panel) = (session.unwrap(), panel.unwrap());
            (panel.number, super::around::job(session, panel).unwrap().1)
        };
        let profile = crate::track::around::read(&job, &AtomicBool::new(false), &|_| {});
        let read = Surrounding::Read(number, Ok(Arc::new(profile.unwrap())));
        assert_eq!(bounds_of(&genie, "profile-panel"), place);
        let _ = genie.update(Message::Around(read));
        assert!(shows(&genie, "3 features"));

        let width = genie.main_width(genie.session.as_ref().unwrap());
        let plan = Plan::new(Anchor::Start, 1, 3, width);
        let x = 8.0 + (plan.width() - 16.0) * 0.505;
        let hover = |y| Message::Around(Surrounding::Hover(Some((x, y))));
        let _ = genie.update(hover(30.0));
        let mean = "0 to +40 bp from the start · mean of H3K4me3.bedgraph 5";
        assert!(shows(&genie, mean));
        let _ = genie.update(hover(100.0));
        let row = "g2 · chr1:6,001-7,000 − · 0 to +40 bp from the start · H3K4me3.bedgraph 8";
        assert!(shows(&genie, row));

        let path = scratch.file("rows.tsv", "");
        let export = Surrounding::ExportPicked(Some(path.clone()));
        let _ = genie.update(Message::Around(export));
        let table = std::fs::read_to_string(&path).unwrap();
        let lines: Vec<&str> = table.lines().collect();
        assert_eq!(lines.len(), 4, "{table}");
        let header = "Contig\tStart\tEnd\tName\tStrand\tH3K4me3.bedgraph -2000\t";
        assert!(lines[0].starts_with(header), "{}", lines[0]);
        let g2 = format!("chr1\t6000\t7000\tg2\t-{}", "\t8".repeat(100));
        assert_eq!(lines[1], g2);
        let g3 = format!("chr2\t1000\t1500\tg3\t+{}", "\t".repeat(100));
        assert_eq!(lines[3], g3);

        let _ = genie.update(Message::Around(Surrounding::Go(x, 150.0)));
        settle(&mut genie);
        assert!(
            shows(&genie, "chr1:1,001-6,000"),
            "g1 with 2 kb on each side"
        );
        let _ = genie.update(Message::Around(Surrounding::Anchor(Anchor::Body)));
        assert!(is_loading_in(&genie, "profile-panel"));
        let _ = genie.update(Message::TrackChanged(0, Change::Remove));
        assert!(genie.profiles.is_none());
    }

    #[test]
    fn failed_preparation_says_why() {
        let (mut genie, _scratch, work) = preparing_genie("app-prepare-fail");
        let _ = genie.update(Message::Prepare(work));
        let id = preparing_id(&genie);
        let error = "genie cannot prepare reads.bam. The disk is full.".to_owned();
        let _ = genie.update(Message::Preparing(id, Preparation::Done(Err(error))));
        assert!(genie.session.as_ref().unwrap().preparing.is_empty());
        assert!(shows(
            &genie,
            "genie cannot prepare reads.bam. The disk is full."
        ));
    }
}
