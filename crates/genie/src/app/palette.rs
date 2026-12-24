use iced::widget::operation;
use iced::{Element, Task};

use crate::genome;
use crate::menu::{FOR_NEW, GROUPS, JUNCTION_FLOORS, MAPQ_FLOORS, MODES, STYLES, TOGGLES};
use crate::palette::{self, Action, State};
use crate::recent::Entry;
use crate::settings::starts::TrackKind;
use crate::shortcuts::{Command, Keys};
use crate::track::made::{self, WINDOWS};
use crate::track::motifs::THRESHOLDS;
use crate::track::{Change, EPIALLELES, Grouping, Made, Splice, Toggle, Track};
use genie_core::grouped;

use super::hubs::Hubbing;
use super::{
    Agreeing, Arranging, Assembling, Blatting, Celling, Genie, Lifting, Making, Message, Motifing,
    Paletting, Picking, Popup, Profiling, Ranging, Renaming, Sampling, Session, Splicing, Tabling,
    Updating, arranging_words,
};

/// An action that runs a command, with the keys of the command.
fn running(words: &str, command: Command, keys: &Keys) -> Action {
    Action::new(words, keys.hint(command), Message::Command(command))
}

/// The actions that need no open genome. They open files, hubs and assemblies, and show the keys,
/// the settings and the updates.
fn general_actions(keys: &Keys) -> Vec<Action> {
    vec![
        running("Open file…", Command::Open, keys),
        running("Open URL…", Command::OpenUrl, keys),
        Action::new("Open a track hub…", "", Message::Hub(Hubbing::Ask)),
        Action::new(
            "Open an NCBI assembly…",
            "",
            Message::Assemblies(Assembling::Open),
        ),
        running("Keys and mouse", Command::Help, keys),
        running("Settings…", Command::Settings, keys),
        running("Change the theme", Command::Theme, keys),
        Action::new("Check for updates", "", Message::Update(Updating::Check)),
    ]
}

fn read_actions(track: &Track) -> Vec<Action> {
    let (id, name) = (track.id, track.name.as_str());
    let change = move |change| Message::TrackChanged(id, change);
    let mut actions: Vec<Action> = TOGGLES
        .map(|(label, toggle)| Action::new(label, name, change(Change::Toggle(toggle))))
        .into();
    actions.extend(MAPQ_FLOORS.map(|(label, floor)| {
        let words = if floor == 0 {
            "Show reads of any MAPQ".to_owned()
        } else {
            format!("Hide reads under MAPQ {label}")
        };
        Action::new(words, name, change(Change::Mapq(floor)))
    }));
    actions.push(Action::new(
        "Color unusual pairs",
        name,
        change(Change::Pairs),
    ));
    actions.push(Action::new(
        "View as pairs",
        name,
        change(Change::Toggle(Toggle::Mates)),
    ));
    actions.push(Action::new(
        "Color by modification",
        name,
        change(Change::Mods),
    ));
    actions.extend(
        GROUPS.map(|(label, grouping)| Action::new(label, name, change(Change::Group(grouping)))),
    );
    actions.push(Action::new("Consensus", name, change(Change::Consensus)));
    actions.push(Action::new("Sashimi plot", name, change(Change::Sashimi)));
    actions.push(Action::new("Isoforms", name, change(Change::Isoforms)));
    if track.plot.sashimi {
        actions.extend(JUNCTION_FLOORS.map(|(label, floor)| {
            let words = format!("Show the arcs with {label} or more reads");
            Action::new(words, name, change(Change::JunctionReads(floor)))
        }));
        actions.push(Action::new("Shared scale", name, change(Change::Link)));
    }
    if track.options.group != Grouping::None {
        let splice = change(Change::Splicing(Splice::Groups));
        actions.push(Action::new("Splicing difference", name, splice));
    }
    if let Grouping::Epiallele(count) = track.options.group {
        let group = change(Change::Group(Grouping::Epiallele(count)));
        actions.push(Action::new("Group by epiallele", name, group));
        actions.extend(EPIALLELES.map(|count| {
            let words = format!("Show {count} epialleles");
            Action::new(words, name, change(Change::Epialleles(count)))
        }));
    } else {
        let group = change(Change::Group(Grouping::Epiallele(EPIALLELES[0])));
        actions.push(Action::new("Group by epiallele", name, group));
    }
    if track.plot.splicing.is_some() {
        let open = Message::Splicing(Splicing::Open(id));
        actions.push(Action::new("Show the splicing table", name, open));
    }
    if track.plot.consensus {
        let save = Message::Consensus(Agreeing::Save(id));
        actions.push(Action::new("Save the consensus…", name, save));
    }
    actions
}

/// The actions that compare the splicing of a read track with each other read track. Another
/// action stops the comparison.
fn splice_actions(tracks: &[Track], track: &Track) -> Vec<Action> {
    if !track.source.has_reads() || track.lift.is_some() {
        return Vec::new();
    }
    let (id, name) = (track.id, track.name.as_str());
    tracks
        .iter()
        .filter(|other| other.id != id && other.source.has_reads() && other.lift.is_none())
        .map(|other| {
            let splice = Splice::Track(other.id);
            let words = if track.plot.splicing == Some(splice) {
                format!("Stop comparing the splicing with {}", other.name)
            } else {
                format!("Compare the splicing with {}", other.name)
            };
            let message = Message::TrackChanged(id, Change::Splicing(splice));
            Action::new(words, name, message)
        })
        .collect()
}

/// The actions that compare the variants of a track with each other variant track. For the track
/// in use, the action stops the comparison.
fn compare_actions(tracks: &[Track], track: &Track) -> Vec<Action> {
    if !crate::track::can_compare(track) {
        return Vec::new();
    }
    let (id, name) = (track.id, track.name.as_str());
    tracks
        .iter()
        .filter(|other| other.id != id && crate::track::can_compare(other))
        .map(|other| {
            let used = track.options.against == Some(other.id);
            let words = if used {
                format!("Stop comparing the variants with {}", other.name)
            } else {
                format!("Compare the variants with {}", other.name)
            };
            let change = Change::Against((!used).then_some(other.id));
            Action::new(words, name, Message::TrackChanged(id, change))
        })
        .collect()
}

/// The actions that group, sort and color the samples of a track by the fields of a table.
fn sample_actions(track: &Track, fields: &[String]) -> Vec<Action> {
    if track.source.samples().is_empty() {
        return Vec::new();
    }
    let (id, name) = (track.id, track.name.as_str());
    fields
        .iter()
        .flat_map(|field| {
            [
                Arranging::Group(field.clone()),
                Arranging::Sort(field.clone()),
                Arranging::Color(field.clone()),
            ]
        })
        .map(|arranging| {
            let words = arranging_words(&arranging);
            Action::new(
                words,
                name,
                Message::Samples(Sampling::Arrange(id, arranging)),
            )
        })
        .collect()
}

/// The actions of the tracks of a session and of its sample table.
fn tracks_actions(session: &Session) -> Vec<Action> {
    let mut actions = Vec::new();
    let fields = session
        .samples
        .as_ref()
        .map_or(&[][..], |samples| samples.table.columns.as_slice());
    if let Some(samples) = &session.samples {
        actions.push(Action::new(
            "Close the sample table",
            samples.location.name(),
            Message::Samples(Sampling::Close),
        ));
    }
    for track in &session.tracks {
        actions.extend(track_actions(track, fields));
        actions.extend(phase_actions(&session.tracks, track));
        actions.extend(depth_actions(&session.tracks, track));
        actions.extend(splice_actions(&session.tracks, track));
        actions.extend(compare_actions(&session.tracks, track));
    }
    actions
}

/// The actions that compare the depth of a read track with each other read track in a ratio
/// track. When the ratio track is open, an action removes it.
fn depth_actions(tracks: &[Track], track: &Track) -> Vec<Action> {
    if !track.source.has_reads() || track.lift.is_some() {
        return Vec::new();
    }
    let (id, name) = (track.id, track.name.as_str());
    tracks
        .iter()
        .filter(|other| other.id != id && other.source.has_reads() && other.lift.is_none())
        .map(|other| {
            let open = tracks
                .iter()
                .any(|ratio| ratio.options.depths == Some((id, other.id)));
            let words = if open {
                format!("Remove the depth ratio with {}", other.name)
            } else {
                format!("Compare the depth with {}", other.name)
            };
            Action::new(words, name, Message::Depth(id, other.id))
        })
        .collect()
}

/// The actions of the cell table of a track. They open a table, take the cell types of each of
/// its columns, group the reads by cell type, and forget the table.
fn cell_actions(track: &Track) -> Vec<Action> {
    let (id, name) = (track.id, track.name.as_str());
    let cell = move |celling| Message::Cells(celling);
    let mut actions = vec![Action::new("Cell types…", name, cell(Celling::Pick(id)))];
    if let Some(cells) = &track.cells {
        actions.extend(cells.columns.iter().map(|&column| {
            let words = format!("Cell types by {}", cells.table.columns[column]);
            Action::new(words, name, cell(Celling::Column(id, column)))
        }));
        if track.source.has_reads() {
            let group = Message::TrackChanged(id, Change::Group(Grouping::Cell));
            actions.push(Action::new("Group by cell type", name, group));
            let lanes = Message::TrackChanged(id, Change::CellLanes);
            actions.push(Action::new("Coverage by cell type", name, lanes));
        }
        actions.push(Action::new(
            "Remove the cell table",
            name,
            cell(Celling::Remove(id)),
        ));
    }
    actions
}

/// The actions that give haplotypes to the reads without HP tags of a read track from the
/// phased SNVs of each variant track. Another action stops the phase.
fn phase_actions(tracks: &[Track], track: &Track) -> Vec<Action> {
    if !track.source.has_reads() || track.lift.is_some() {
        return Vec::new();
    }
    let (id, name) = (track.id, track.name.as_str());
    let change = move |phase| Message::TrackChanged(id, Change::Phase(phase));
    let mut actions: Vec<Action> = tracks
        .iter()
        .filter(|other| crate::track::can_phase(other))
        .map(|variants| {
            let phase = crate::track::Phase {
                track: variants.id,
                sample: crate::track::phase_sample(&track.source, &variants.source),
            };
            let words = format!("Phase the reads by {}", variants.name);
            Action::new(words, name, change(Some(phase)))
        })
        .collect();
    if track.options.phase.is_some() {
        actions.push(Action::new("Stop phasing the reads", name, change(None)));
    }
    actions
}

/// The actions that show a view of a track, such as its variant table, its dot plot, its DMR
/// table or its isoform table.
fn view_actions(track: &Track) -> Vec<Action> {
    let (id, name) = (track.id, track.name.as_str());
    let views = [
        (
            track.source.has_variants(),
            "Show the variant table",
            Message::Table(Tabling::Open(id)),
        ),
        (
            track.source.has_variants(),
            "Show the reads with each variant",
            Message::Support(super::Supporting::Open(id)),
        ),
        (
            track.source.has_variants(),
            "Save a report of the variants…",
            Message::Report(super::Reporting::Open(id)),
        ),
        (
            track.source.is_paf(),
            "Show the dot plot",
            Message::Plot(super::Plotting::Open(id)),
        ),
        (
            track.shows_difference(),
            "Show the DMR table",
            Message::Dmrs(super::Dmring::Open(id)),
        ),
        (
            track.source.has_reads(),
            "Show the isoform table",
            Message::Isoforms(super::Isoforming::Open(id)),
        ),
        (
            track.source.has_reads(),
            "Show the read quality",
            Message::Quality(super::Judging::Open(id)),
        ),
        (
            track.source.has_reads(),
            "Call the variants of the reads in view",
            Message::Calling(super::Calling::Start(id)),
        ),
        (
            track.source.has_reads(),
            "Show the expression of the alleles",
            Message::Alleles(super::Balancing::Open(id)),
        ),
        (
            crate::track::around::can_profile(track),
            "Show the signal around the features",
            Message::Around(super::Surrounding::Open(id)),
        ),
        (
            crate::track::around::can_profile(track),
            "Show the exon view of the gene in view",
            Message::Folded(super::Folding::Open(id)),
        ),
        (
            crate::track::around::can_profile(track),
            "Show the protein of the gene in view",
            Message::Protein(super::Proteining::Open(id)),
        ),
        (
            crate::track::around::can_profile(track),
            "Show the depth of the exons",
            Message::Exons(super::Exoning::Open(id)),
        ),
    ];
    views
        .into_iter()
        .filter(|(shown, ..)| *shown)
        .map(|(_, label, message)| Action::new(label, name, message))
        .collect()
}

/// The most samples of a variant track whose B-allele frequency the palette offers.
const FRACTION_ACTIONS: usize = 500;

/// The actions that show the graph lane of a variant track or the B-allele frequency of a sample,
/// and that remove the lanes.
fn fraction_actions(track: &Track) -> Vec<Action> {
    if !track.source.has_variants() {
        return Vec::new();
    }
    let (id, name) = (track.id, track.name.as_str());
    let change = move |sample| Message::TrackChanged(id, Change::Baf(sample));
    let words = if track.plot.graph {
        "Remove the graph lane"
    } else {
        "Show the variants as a graph"
    };
    let graph = Action::new(words, name, Message::TrackChanged(id, Change::Graph));
    let mut actions: Vec<Action> = track
        .source
        .samples()
        .iter()
        .take(FRACTION_ACTIONS)
        .enumerate()
        .map(|(index, sample)| {
            let words = format!("Show the B-allele frequency of {sample}");
            Action::new(words, name, change(Some(index)))
        })
        .collect();
    if track.options.baf.is_some() {
        let words = "Remove the B-allele frequency lane";
        actions.push(Action::new(words, name, change(None)));
    }
    actions.push(graph);
    actions
}

/// The actions that show the LD of a variant track, of all samples or of each group of the
/// samples, and that remove the lane.
fn ld_actions(track: &Track) -> Vec<Action> {
    if !track.source.has_variants() || track.source.samples().len() < 2 {
        return Vec::new();
    }
    let (id, name) = (track.id, track.name.as_str());
    let change = move |choice| Message::TrackChanged(id, Change::Ld(choice));
    let mut actions = vec![Action::new(
        "Show the LD of all samples",
        name,
        change(Some(0)),
    )];
    for (place, group) in (1..).zip(&track.arrangement.groups) {
        let words = format!("Show the LD of {}", group.name);
        actions.push(Action::new(words, name, change(Some(place))));
    }
    if track.options.ld.is_some() {
        actions.push(Action::new("Remove the LD lane", name, change(None)));
    }
    actions
}

/// The actions of the bases of the reference, which find a sequence, BLAT a sequence, compare the
/// view with itself and design primers.
fn sequence_actions(keys: &Keys) -> [Action; 5] {
    [
        running("Find a sequence…", Command::Find, keys),
        Action::new("BLAT a sequence…", "", Message::Blat(Blatting::Open(None))),
        Action::new(
            "Show the dot plot of the view with itself",
            "",
            Message::Plot(super::Plotting::Itself(None)),
        ),
        Action::new(
            "Show the circular view",
            "",
            Message::Circle(super::Circling::Toggle),
        ),
        Action::new(
            "Design primers for the view…",
            "",
            Message::Primers(super::Priming::Region(None)),
        ),
    ]
}

/// The actions that add the tracks that genie makes from the reference.
fn made_additions() -> [Action; 6] {
    let add = |made| Message::Made(Making::Add(made));
    [
        Action::new("Add a GC % track", "", add(Made::Gc(made::WINDOW))),
        Action::new("Add a CpG islands track", "", add(Made::Islands)),
        Action::new("Add a repeats track", "", add(Made::Repeats)),
        Action::new("Add a tandem repeats track", "", add(Made::Tandem)),
        Action::new(
            "Add restriction sites…",
            "",
            Message::Made(Making::Enzymes(None)),
        ),
        Action::new("Add a track for your own features", "", add(Made::Own(1))),
    ]
}

/// The actions of a track made from the reference, for the windows of GC or for its enzymes. The
/// actions of a motif track, for its motifs and its threshold. The action of a track of other
/// species, for its species.
fn made_actions(track: &Track) -> Vec<Action> {
    let (id, name) = (track.id, track.name.as_str());
    if track.source.has_species() {
        let open = Message::Species(Picking::Open(id));
        return vec![Action::new("Choose the species…", name, open)];
    }
    if track.source.motifs().is_some() {
        let mut actions = vec![Action::new(
            "Change the motifs…",
            name,
            Message::Motifs(Motifing::Pick(id)),
        )];
        actions.extend(THRESHOLDS.map(|p| {
            let words = format!("Motif sites with p < {p}");
            Action::new(words, name, Message::Motifs(Motifing::Threshold(id, p)))
        }));
        return actions;
    }
    match track.source.made() {
        Some(Made::Gc(_)) => WINDOWS
            .map(|size| {
                let words = format!("GC in windows of {} bp", grouped(size));
                Action::new(words, name, Message::Made(Making::Window(id, size)))
            })
            .into(),
        Some(Made::Sites(_)) => vec![Action::new(
            "Change the enzymes…",
            name,
            Message::Made(Making::Enzymes(Some(id))),
        )],
        _ => Vec::new(),
    }
}

fn track_actions(track: &Track, fields: &[String]) -> Vec<Action> {
    let (id, name) = (track.id, track.name.as_str());
    let change = move |change| Message::TrackChanged(id, change);
    let mut actions = vec![Action::new(
        "Track settings…",
        name,
        Message::TrackSettings(id),
    )];
    actions.extend(sample_actions(track, fields));
    actions.extend(view_actions(track));
    if crate::menu::can_review(track) {
        let review = Message::Review(super::Reviewing::Open(id));
        let words = if track.source.has_variants() {
            "Review the variants"
        } else {
            "Review the regions"
        };
        actions.push(Action::new(words, name, review));
    }
    actions.extend(fraction_actions(track));
    actions.extend(ld_actions(track));
    let source = &track.source;
    if !source.has_signal() && !source.has_links() && !source.has_junctions() {
        actions.extend(
            MODES.map(|(label, mode)| Action::new(label, name, change(Change::Mode(mode)))),
        );
    }
    if source.has_reads() {
        actions.extend(read_actions(track));
    }
    if source.has_reads() || source.has_fragments() {
        actions.extend(cell_actions(track));
    }
    if source.has_signal() {
        actions.extend(
            STYLES.map(|(label, style)| Action::new(label, name, change(Change::Style(style)))),
        );
        actions.push(Action::new("Shared scale", name, change(Change::Link)));
        actions.push(Action::new(
            "Auto range",
            name,
            Message::Range(id, Ranging::Auto),
        ));
    }
    if source.has_segments() {
        actions.push(Action::new(
            "Default range (±1.5)",
            name,
            Message::Range(id, Ranging::Auto),
        ));
    }
    if source.is_bedmethyl() {
        actions.push(Action::new(
            "Join CpG strands",
            name,
            change(Change::Toggle(Toggle::Join)),
        ));
    }
    if source.has_reads() || source.is_bedmethyl() {
        for (index, modification) in track.modification_names().into_iter().enumerate() {
            actions.push(Action::new(
                format!("Show {modification}"),
                name,
                change(Change::Modification(index)),
            ));
        }
    }
    if source.has_colors() {
        actions.push(Action::new("Use file colors", name, change(Change::Colors)));
    }
    actions.extend(made_actions(track));
    if crate::menu::can_lift(track) {
        let (words, lifting) = if track.lift.is_some() {
            ("Remove lift", Lifting::Stop(id))
        } else {
            ("Lift over…", Lifting::Pick(Some(id)))
        };
        actions.push(Action::new(words, name, Message::Lift(lifting)));
    }
    if source.can_jump() && track.lift.is_none() {
        let noun = if source.has_variants() {
            "variant"
        } else {
            "feature"
        };
        actions.push(Action::new(
            format!("Next {noun}"),
            name,
            Message::Jump(id, true),
        ));
        actions.push(Action::new(
            format!("Previous {noun}"),
            name,
            Message::Jump(id, false),
        ));
    }
    actions.extend(plain_actions(track));
    actions
}

/// The actions at the end of the menu of each track.
fn plain_actions(track: &Track) -> Vec<Action> {
    let (id, name) = (track.id, track.name.as_str());
    let change = move |change| Message::TrackChanged(id, change);
    let mut actions = vec![
        Action::new("Rename", name, Message::Rename(Renaming::Start(id))),
        Action::new("Move up", name, change(Change::Up)),
        Action::new("Move down", name, change(Change::Down)),
        Action::new("Remove", name, change(Change::Remove)),
    ];
    if TrackKind::of(&track.source).is_some() {
        let start = Message::Preferences(super::Preferring::Start(id));
        actions.push(Action::new(FOR_NEW, name, start));
    }
    actions
}

impl Genie {
    pub(super) fn open_palette(&mut self) -> Task<Message> {
        self.close_menus();
        self.popup = Some(Popup::Palette);
        self.palette = Some(State::default());
        operation::focus(palette::INPUT)
    }

    pub(super) fn palette_message(&mut self, paletting: Paletting) -> Task<Message> {
        match paletting {
            Paletting::Query(query) => {
                if let Some(state) = &mut self.palette {
                    state.query = query;
                    state.selected = 0;
                }
                Task::none()
            }
            Paletting::Choose(index) => self.run_palette(index),
            Paletting::Run => {
                let index = self.palette.as_ref().map_or(0, |state| state.selected);
                self.run_palette(index)
            }
        }
    }

    pub(super) fn step_palette(&mut self, forward: bool) -> bool {
        let Some(state) = &self.palette else {
            return false;
        };
        let count = palette::found(&self.palette_actions(), &state.query).len();
        if let Some(state) = &mut self.palette
            && count > 0
        {
            state.selected = if forward {
                (state.selected + 1).min(count - 1)
            } else {
                state.selected.saturating_sub(1)
            };
        }
        true
    }

    fn run_palette(&mut self, index: usize) -> Task<Message> {
        let query = self
            .palette
            .as_ref()
            .map(|state| state.query.clone())
            .unwrap_or_default();
        let actions = self.palette_actions();
        let message = palette::found(&actions, &query)
            .get(index)
            .map(|action| action.message.clone());
        self.close_menus();
        message.map_or_else(Task::none, |message| self.update(message))
    }

    fn palette_actions(&self) -> Vec<Action> {
        let keys = &self.settings.keys;
        let mut actions = general_actions(keys);
        if let Some(session) = &self.session {
            let commands = [
                ("Save session", Command::SaveSession),
                ("Export view…", Command::Export),
                ("Zoom in", Command::Zoom(2.0)),
                ("Zoom out", Command::Zoom(0.5)),
                ("Show the whole chromosome", Command::Whole),
                ("Show the whole genome", Command::Genome),
                ("Go back", Command::Back),
                ("Go forward", Command::Forward),
                ("Go to a locus or a name", Command::FocusLocus),
                ("Add the view to the regions", Command::AddRegion),
                ("Show the annotations", Command::Regions),
                ("Add labels to the tracks", Command::Annotate),
                ("Show the tracks", Command::TrackList),
                ("Show or hide the grid lines", Command::Flip("grid")),
                ("Show or hide the center line", Command::Flip("center")),
                ("Copy the locus", Command::Copy),
                ("Undo", Command::Undo),
                ("Redo", Command::Redo),
            ];
            actions.extend(commands.map(|(words, command)| running(words, command, keys)));
            actions.extend(sequence_actions(keys));
            actions.extend(made_additions());
            if session.marks.ranges().next().is_some() {
                actions.push(Action::new(
                    "Lift the regions…",
                    "",
                    Message::Lift(Lifting::Pick(None)),
                ));
            }
            let catalog = session
                .reference
                .genome
                .as_deref()
                .is_some_and(|genome| !crate::catalog::entries(genome).is_empty());
            if catalog {
                actions.push(Action::new("Add a UCSC track", "", Message::CatalogMenu));
            }
            for (index, hub) in self.hubs.iter().enumerate() {
                actions.push(Action::new(
                    format!("Show the hub {}", hub.short),
                    hub.location.place(),
                    Message::Hub(Hubbing::Show(index)),
                ));
            }
            actions.extend(tracks_actions(session));
        }
        let recent_hubs = self
            .known_hubs
            .entries()
            .iter()
            .filter(|(location, _)| self.hubs.iter().all(|hub| hub.location != *location));
        for (location, name) in recent_hubs {
            let name = if name.is_empty() {
                location.name()
            } else {
                name.clone()
            };
            actions.push(Action::new(
                format!("Open the hub {name}"),
                format!("Recent · {}", location.place()),
                Message::Hub(Hubbing::Open(location.clone())),
            ));
        }
        for entry in self.recent.entries() {
            match entry {
                Entry::Location(location) => actions.push(Action::new(
                    format!("Open {}", location.name()),
                    format!("Recent · {}", location.place()),
                    Message::Reopen(location.clone()),
                )),
                Entry::Genome(id) => {
                    if let Some(genome) = genome::find(id) {
                        actions.push(Action::new(
                            format!("Open {}", genome.label),
                            format!("Recent · {} {}", genome.species, genome.assembly),
                            Message::Genome(genome.id),
                        ));
                    }
                }
            }
        }
        actions.extend(self.profile_actions());
        actions
    }

    /// The actions that go to the genes of the profile in use, and the ones that show each
    /// profile.
    pub(super) fn profile_actions(&self) -> Vec<Action> {
        let used = self.setups.in_use().filter(|_| self.session.is_some());
        let genes = used.into_iter().flat_map(|profile| {
            profile.genes.iter().map(|gene| {
                let go = Message::Profile(Profiling::Gene(gene.clone()));
                Action::new(format!("Go to {gene}"), profile.name.as_str(), go)
            })
        });
        let profiles = self.setups.all().map(|profile| {
            let show = Profiling::Open(Some(profile.name.clone()));
            let words = format!("Profile {}…", profile.name);
            Action::new(words, "", Message::Profile(show))
        });
        genes.chain(profiles).collect()
    }

    pub(super) fn palette_view(&self) -> Option<Element<'_, Message>> {
        let state = self.palette.as_ref()?;
        let actions = self.palette_actions();
        let found = palette::found(&actions, &state.query);
        Some(palette::view(&state.query, &found, state.selected))
    }
}
