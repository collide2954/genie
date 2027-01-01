use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::AtomicBool;
use std::thread;
use std::time::SystemTime;

use genie_core::association::Association;
use genie_core::methylation::Site;
use genie_core::variant::Variant;
use genie_core::{Region, Span, Target, Viewport, grouped};
use genie_formats::fields::Field;
use genie_render::features::Mode;
use genie_render::figure::MIN_HEIGHT;
use genie_render::menu::BAD_RANGE;
use genie_render::{
    alignments, contacts, features, fractions, links, manhattan, sashimi, segments, signal,
    variants,
};
use iced::futures::channel::mpsc;
use iced::futures::{SinkExt, StreamExt};
use iced::time::Instant;
use iced::widget::operation;
use iced::{Point, Task};

use crate::card::{Card, Changes, Detail, Pair};
use crate::genome;
use crate::kept;
use crate::location::Location;
use crate::port::Reply;
use crate::prepare::{self, Check, Step, Work};
use crate::profile::Wanted;
use crate::reading;
use crate::reference::{self, Reference};
use crate::saved::{self, Saved, SavedTrack};
use crate::scene::Pointer;
use crate::settings::starts::Starts;
use crate::tiles::{Key, TILING};
use crate::track::{
    self, Calls, Change, Content, Failed, Grouping, Job, Loaded, Pile, Source, Track,
};

use super::heights::{body_height, fit};
use super::orders::Answer;
use super::view::{VIEWPOINT_GAP, contact_heights, segment_range, shown_columns, signal_scale};
use super::{
    Filtering, Genie, Lane, Lifting, Message, Opening, Popup, Preparation, Preparing, Ranging,
    Renaming, Session, Status,
};

pub(super) const TRACK_NAME: &str = "track-name";
const BAD_RATIO_RANGE: &str = "Type a number larger than 0.";
const GRAB: f32 = 8.0;
pub(super) const NO_REFERENCE: &str = "Open a reference sequence before you add tracks.";
const NO_CACHE: &str = "genie cannot find a cache folder for the genome files.";
pub(super) const REMOTE_SESSION: &str =
    "genie cannot open session files from the web. Copy the file to this computer, then open it.";

impl Genie {
    pub(super) fn track_opened(&mut self, result: Result<Arc<Source>, String>) -> Task<Message> {
        self.busy = self.busy.saturating_sub(1);
        let task = match result {
            Ok(source) => self.add_track(&source),
            Err(error) => {
                self.fail(error);
                Task::none()
            }
        };
        self.track_settled();
        task
    }

    pub(super) fn track_settled(&mut self) {
        if self.restoring.is_some() {
            self.waiting = self.waiting.saturating_sub(1);
            if self.waiting == 0 {
                self.restoring = None;
            }
        }
    }

    pub(super) fn prepare(
        &mut self,
        work: Work,
        reply: Option<(Reply, Option<String>)>,
    ) -> Task<Message> {
        self.busy = self.busy.saturating_sub(1);
        let has = |saved: &&Saved| saved.at(&work.location).is_some();
        let saved = self.restoring.as_ref().filter(has).cloned();
        self.track_settled();
        let (Some(session), Some(cache)) = (&mut self.session, self.cache.clone()) else {
            if let Some((reply, _)) = reply {
                reply.send(NO_REFERENCE);
            }
            return Task::none();
        };
        if session
            .preparing
            .iter()
            .any(|item| item.location == work.location)
        {
            let text = format!("genie is already preparing {}.", work.name);
            if let Some((reply, _)) = reply {
                reply.send(text.clone());
            }
            return self.inform(text);
        }
        let id = self.next_track;
        self.next_track += 1;
        let stop = Arc::new(AtomicBool::new(false));
        session.preparing.push(Preparing {
            id,
            location: work.location.clone(),
            name: work.name.clone(),
            step: Step::Indexing,
            share: 0.0,
            stop: Arc::clone(&stop),
            saved,
            wanted: None,
            reply,
        });
        let events = iced::stream::channel(16, async move |mut output| {
            let (sender, mut receiver) = mpsc::unbounded();
            thread::spawn(move || {
                let progress = sender.clone();
                let mut report = move |step, share| {
                    let _ = progress.unbounded_send(Preparation::Progress(step, share));
                };
                let result = prepare::run(&work, &cache, &mut report, &stop);
                let _ = sender.unbounded_send(Preparation::Done(result));
            });
            while let Some(event) = receiver.next().await {
                let _ = output.send(event).await;
            }
        });
        Task::run(events, move |event| Message::Preparing(id, event))
    }

    pub(super) fn preparing(&mut self, id: u64, event: Preparation) -> Task<Message> {
        let Some(session) = &mut self.session else {
            return Task::none();
        };
        let Some(at) = session.preparing.iter().position(|item| item.id == id) else {
            return Task::none();
        };
        match event {
            Preparation::Progress(step, share) => {
                let item = &mut session.preparing[at];
                (item.step, item.share) = (step, share);
                Task::none()
            }
            Preparation::Done(Ok(prepared)) => {
                let location = session.preparing[at].location.clone();
                Task::perform(
                    async move { track::open_with(location, Some(prepared)).map(Arc::new) },
                    move |result| Message::Preparing(id, Preparation::Opened(result)),
                )
            }
            Preparation::Opened(Ok(source)) => {
                let mut item = session.preparing.remove(at);
                let restoring = std::mem::replace(&mut self.restoring, item.saved.take());
                let task = self.add_looking(&source, item.wanted.as_ref());
                self.restoring = restoring;
                let track = self.session.as_mut().and_then(|session| {
                    session
                        .tracks
                        .iter_mut()
                        .find(|track| track.source == source)
                });
                if let (Some(track), Some((_, Some(name)))) = (track, &item.reply) {
                    track.name.clone_from(name);
                }
                if let Some((reply, _)) = &item.reply {
                    self.answers.push((Answer::Done, reply.clone()));
                }
                Task::batch([task, self.trim()])
            }
            Preparation::Done(Err(error)) | Preparation::Opened(Err(error)) => {
                let item = session.preparing.remove(at);
                if let Some((reply, _)) = &item.reply {
                    reply.send(error.clone());
                }
                if error != prepare::STOPPED {
                    self.fail(error);
                }
                Task::none()
            }
            Preparation::Stop => {
                let item = session.preparing.remove(at);
                if let Some(missing) = &mut session.missing {
                    missing.forget(&item.location);
                }
                if let Some((reply, _)) = &item.reply {
                    reply.send(prepare::STOPPED);
                }
                Task::none()
            }
        }
    }

    pub(super) fn tile_loaded(
        &mut self,
        generation: u64,
        key: Key,
        result: Result<Arc<[u8]>, String>,
    ) {
        if generation == self.generation {
            match result {
                Ok(bases) => self.tiles.insert(key, bases),
                Err(_) => self.tiles.cancel(key),
            }
        }
    }

    pub(super) fn lane(&mut self, id: u64, lane: Lane) {
        if lane == Lane::Entered {
            self.lane_hover = Some(id);
            return;
        }
        if lane == Lane::Left {
            if self.lane_hover == Some(id) {
                self.lane_hover = None;
            }
            return;
        }
        if let Lane::Dropped = lane {
            let target = self.drop_target();
            self.moving = None;
            if let (Some((from, gap)), Some(session)) = (target, &mut self.session) {
                let track = session.tracks.remove(from);
                session
                    .tracks
                    .insert(if gap > from { gap - 1 } else { gap }, track);
            }
            return;
        }
        let Some(session) = &mut self.session else {
            return;
        };
        let Some(position) = session.tracks.iter().position(|track| track.id == id) else {
            return;
        };
        match lane {
            Lane::Resized(delta) => {
                let from = match self.resize {
                    Some((dragged, from)) if dragged == id => from,
                    _ => body_height(session, &session.tracks[position]),
                };
                self.resize = Some((id, from));
                session.tracks[position].height = Some((from + delta).max(MIN_HEIGHT));
            }
            Lane::Released => self.resize = None,
            Lane::Fit => {
                let height = fit(session, &session.tracks[position]);
                session.tracks[position].height = height;
            }
            Lane::Moved(delta) => self.moving = Some((id, delta)),
            Lane::Dropped | Lane::Entered | Lane::Left => {}
        }
    }

    pub(super) fn drop_target(&self) -> Option<(usize, usize)> {
        let (id, delta) = self.moving?;
        let session = self.session.as_ref()?;
        let padding = self.settings.density.padding();
        // The top and the height of each lane. The lanes of files that are not open are between
        // them.
        let mut lanes = Vec::new();
        let mut top = 0.0;
        for (index, track) in session.tracks.iter().enumerate() {
            top += self.not_open_height(session, index);
            let height = if track.over.is_some() || track.hidden {
                0.0
            } else {
                body_height(session, track) + 2.0 * padding + 1.0
            };
            lanes.push((top, height));
            top += height;
        }
        let from = session.tracks.iter().position(|track| track.id == id)?;
        let pointer = lanes[from].0 + GRAB + delta;
        let gap = lanes
            .iter()
            .position(|(top, height)| pointer < top + height / 2.0);
        Some((from, gap.unwrap_or(lanes.len())))
    }

    pub(super) fn filter(&mut self, id: u64, filtering: Filtering) -> Task<Message> {
        match filtering {
            Filtering::Draft(text) => {
                self.field_draft = Some(text);
                return Task::none();
            }
            Filtering::Checked(name, hidden) => {
                let track = self
                    .session
                    .as_ref()
                    .and_then(|session| session.tracks.iter().find(|track| track.id == id))
                    .map(|track| track.name.clone());
                return match track {
                    Some(track) if hidden => {
                        self.inform(format!("{name} is hidden by the filter of {track}."))
                    }
                    _ => Task::none(),
                };
            }
            _ => {}
        }
        self.close_menus();
        self.on_session(|session| {
            let Some(track) = session.tracks.iter_mut().find(|track| track.id == id) else {
                return;
            };
            let filter = &mut track.filter;
            match filtering {
                Filtering::Add(rule) if !filter.rules.contains(&rule) => filter.rules.push(rule),
                Filtering::Remove(index) if index < filter.rules.len() => {
                    filter.rules.remove(index);
                }
                Filtering::Label(label) => filter.label = label,
                Filtering::Add(_)
                | Filtering::Remove(_)
                | Filtering::Draft(_)
                | Filtering::Checked(..) => {}
            }
            track.refilter();
            track.forget_kept();
        });
        self.fetch()
    }

    pub(super) fn close_menus(&mut self) {
        self.menu = None;
        self.field = None;
        self.field_draft = None;
        self.sequence_menu = None;
        self.copy_menu = None;
        self.folder_menu = None;
        if self.popup == Some(Popup::Primers) {
            self.stop_primers();
        }
        self.popup = None;
        self.address = None;
        self.range_draft = None;
        self.track_draft = None;
        self.palette = None;
        self.hub_view = None;
    }

    /// True while a menu or a dialog is open. The list of the actions has its own keys.
    pub(super) fn has_menu(&self) -> bool {
        self.menu.is_some()
            || self.field.is_some()
            || self.sequence_menu.is_some()
            || self.copy_menu.is_some()
            || self.folder_menu.is_some()
            || self.address.is_some()
            || self.popup.is_some_and(|popup| popup != Popup::Palette)
    }

    pub(super) fn open_menu(&mut self, id: u64, at: Point) {
        self.close_menus();
        self.pointed = Some(id);
        self.menu = Some((id, Point::new(at.x, at.y - self.scroll)));
        self.range_draft = self.shown_range(id).map(signal::Scale::texts);
    }

    pub(super) fn shown_range(&self, id: u64) -> Option<signal::Scale> {
        let session = self.session.as_ref()?;
        let track = session.tracks.iter().find(|track| track.id == id)?;
        if let Some(range) = track.plot.range {
            return Some(range);
        }
        if track.source.has_segments() {
            let (min, max) = segment_range(track);
            return Some(signal::Scale { min, max });
        }
        if track.source.has_ratio() {
            let max = genie_render::ratio::RANGE;
            return Some(signal::Scale { min: -max, max });
        }
        match &track.data(session.contig)?.content {
            Content::Signal(data) => {
                let columns = shown_columns(session, track, 0, &data.summaries);
                signal_scale(session, track, 0, &columns)
            }
            Content::Contacts(found) => {
                let (_, viewport) = session.view(0);
                let max = contacts::full_color(viewport, &found.map, contact_heights(track).0)?;
                Some(signal::Scale { min: 0.0, max })
            }
            _ => None,
        }
    }

    pub(super) fn range(&mut self, id: u64, ranging: Ranging) {
        let fixed = match ranging {
            Ranging::Min(text) => {
                if let Some((min, _)) = &mut self.range_draft {
                    *min = text;
                }
                return;
            }
            Ranging::Max(text) => {
                if let Some((_, max)) = &mut self.range_draft {
                    *max = text;
                }
                return;
            }
            Ranging::Auto => None,
            Ranging::Set(range) => Some(range),
            Ranging::Fix => {
                // The range of a depth ratio goes from minus its number to its number.
                let ratio = self.session.as_ref().is_some_and(|session| {
                    let mut tracks = session.tracks.iter();
                    tracks.any(|track| track.id == id && track.source.has_ratio())
                });
                let range = self.range_draft.as_ref().and_then(|(min, max)| {
                    let max = signal::typed(max)?;
                    let min = if ratio { -max } else { signal::typed(min)? };
                    signal::Scale::between(min, max)
                });
                if range.is_none() {
                    let words = if ratio { BAD_RATIO_RANGE } else { BAD_RANGE };
                    self.warn(words.to_owned());
                    return;
                }
                range
            }
        };
        let dialog = matches!(self.popup, Some(Popup::Track(_)));
        if !dialog {
            self.close_menus();
        }
        self.on_session(|session| {
            if let Some(track) = session.tracks.iter_mut().find(|track| track.id == id) {
                track.plot.range = fixed;
                if fixed.is_some() {
                    track.plot.linked = false;
                }
            }
        });
        if dialog {
            self.range_draft = self.shown_range(id).map(signal::Scale::texts);
        }
    }

    pub(super) fn hovered(
        &mut self,
        id: u64,
        panel: usize,
        pointer: Option<Pointer>,
    ) -> Task<Message> {
        if pointer.is_some() {
            self.pointed = Some(id);
        }
        let card = pointer.and_then(|pointer| self.card(id, panel, pointer));
        self.point_at(panel, card)
    }

    /// Keeps the card open, or opens the chromosome in the whole-genome view.
    pub(super) fn clicked(&mut self, id: u64, panel: usize, pointer: Pointer) -> Task<Message> {
        if let Some(session) = self.session.as_ref().filter(|session| session.genome) {
            let (contig, _) = session.view(panel);
            let span = Span::Whole;
            return self.go_to(Target { contig, span });
        }
        self.pinned = self.card(id, panel, pointer);
        let effects = self.find_effects(panel, true);
        Task::batch([effects, self.ask_services()])
    }

    pub(super) fn change_reading(&mut self, change: reading::Change) {
        self.sequence_menu = None;
        self.on_session(|session| session.reading.change(change));
    }

    pub(super) fn card(&self, id: u64, panel: usize, pointer: Pointer) -> Option<Card> {
        let session = self.session.as_ref()?;
        let track = session.tracks.iter().find(|track| track.id == id)?;
        let (contig, viewport) = session.view(panel);
        let slot = track.slot(panel);
        let data = slot.data(contig)?;
        let mode = track.mode_at(panel, contig);
        let (x, y) = (pointer.local.x, pointer.local.y);
        let mut file_fields = Vec::new();
        let detail = match &data.content {
            Content::Features(annotation) => {
                let shown = (mode, session.drawing.labels.size);
                let (found, rows) = (&annotation.features, &annotation.rows);
                let index = features::hit(viewport, found, rows, shown, x, y)?;
                Detail::Feature(annotation.features[index].clone())
            }
            Content::Reads(pile) => pile_detail(
                session,
                track,
                (panel, contig),
                pile,
                (viewport, mode),
                (x, y),
            )?,
            Content::Variants(calls) => {
                let place = (panel, contig, data, calls);
                variants_detail(session, track, place, (viewport, mode), (x, y))?
            }
            Content::Signal(_) if under_density(track, data, y).is_some() => {
                fraction_detail(track, data, viewport, (x, under_density(track, data, y)?))?
            }
            Content::Signal(data) => {
                let compared = super::view::group_difference(session, track, panel);
                if let Some((groups, differences)) = compared {
                    let difference = genie_render::difference::hit(viewport, &differences, x)?;
                    let name = track.shown_modification()?;
                    Detail::Difference {
                        name,
                        groups,
                        difference,
                    }
                } else if let Some(detail) = (data.step == 1)
                    .then(|| site_detail(track, viewport, &data.sites, x))
                    .flatten()
                {
                    detail
                } else {
                    let columns = shown_columns(session, track, panel, &data.summaries);
                    let column = signal::hit(&columns, x)?;
                    Detail::Signal {
                        span: column.span,
                        bin: column.bin,
                        unit: track.source.unit(),
                        measure: track.plot.math.map(|math| math.operation.title()),
                    }
                }
            }
            Content::Links(found) => {
                let height = track.height.unwrap_or(links::HEIGHT);
                let index = links::hit(viewport, found, height, x, y)?;
                Detail::Link(found[index].clone())
            }
            Content::Segments(copies) => {
                let found = &copies.segments;
                let rows = &track.rows;
                let index = segments::hit(viewport, found, copies.samples, mode, rows, (x, y))?;
                let segment = found[index];
                Detail::Segment {
                    sample: track.source.samples().get(segment.sample)?.clone(),
                    segment,
                    column: track.source.segment_column().to_owned(),
                }
            }
            Content::Associations(found) => association_detail(track, found, viewport, (x, y))?,
            Content::Contacts(found) => contact_detail(track, found, viewport, (x, y))?,
            Content::Junctions(found) => {
                let height = track.height.unwrap_or(track::junctions::HEIGHT);
                let index = alignments::arc_hit_in(viewport, &found.junctions, height, x, y)?;
                file_fields.clone_from(&found.fields[index]);
                Detail::Junction(found.junctions[index])
            }
            Content::Cells(lanes) => {
                cell_detail(viewport, lanes, (x, y - genie_render::cells::HEADER))?
            }
            Content::Ratio(found) => ratio_detail(track, found, viewport, (x, y))?,
            Content::Species(found) => {
                let counting = session.counting();
                super::species::detail(track, found, (viewport, mode), (x, y), counting)?
            }
        };
        let mut fields = detail_fields(track, contig, &detail, file_fields);
        add_repeat_fields(session, panel, &detail, &mut fields);
        Some(Card {
            track: id,
            contig: session.reference.assembly.contigs()[contig].name.clone(),
            samples: sample_fields(session, &detail),
            detail,
            at: Point::new(pointer.at.x, pointer.at.y - self.scroll),
            fields,
            effects: Changes::default(),
        })
    }

    pub(super) fn change_track(&mut self, id: u64, change: Change) -> Task<Message> {
        self.menu = None;
        self.field = None;
        self.drop_hover();
        if change == Change::Remove {
            self.forget(id);
            self.on_session(|session| session.marks.remove_track(id));
        }
        self.on_session(|session| track::change(&mut session.tracks, id, change));
        self.fetch_features()
    }

    /// Groups the reads of the read tracks by the alleles of the tandem repeat of the pinned
    /// card. When they all group by it, the grouping stops.
    pub(super) fn group_by_repeat(&mut self) -> Task<Message> {
        let Some(card) = &self.pinned else {
            return Task::none();
        };
        let Some((span, motif)) = crate::card::repeat_of(&card.detail, &card.fields) else {
            return Task::none();
        };
        let Some(key) = track::RepeatKey::new(span, &motif) else {
            return Task::none();
        };
        let grouping = Grouping::Repeat(key);
        self.on_session(|session| {
            let reader = |track: &Track| track.source.has_reads() && track.lift.is_none();
            let mut readers = session.tracks.iter().filter(|track| reader(track));
            let all = readers.all(|track| track.options.group == grouping);
            for track in session.tracks.iter_mut().filter(|track| reader(track)) {
                track.options.group = if all { Grouping::None } else { grouping };
                track.forget();
            }
        });
        self.fetch_features()
    }

    /// Makes the dot of the pinned card the lead of the LocusZoom colors of its GWAS track.
    pub(super) fn make_lead(&mut self) {
        let Some(card) = &self.pinned else {
            return;
        };
        let Detail::Association { association, .. } = &card.detail else {
            return;
        };
        let (id, position) = (card.track, association.position);
        self.on_session(|session| {
            if let Some(track) = session.tracks.iter_mut().find(|track| track.id == id) {
                track.lead = Some(position);
            }
        });
    }

    pub(super) fn forget(&mut self, id: u64) {
        self.drop_cards_of(id);
        if self
            .review
            .as_ref()
            .is_some_and(|review| review.track == id)
        {
            self.review = None;
        }
    }

    pub(super) fn fetch(&mut self) -> Task<Message> {
        Task::batch([
            self.fetch_bases(),
            self.fetch_features(),
            self.search_view(),
        ])
    }

    pub(super) fn fetch_features(&mut self) -> Task<Message> {
        self.fetch_tracks(None)
    }

    /// Keeps the data of a load. A view that changed while the load ran can need other data,
    /// for example features after a density, so genie then loads the track again.
    pub(super) fn track_loaded(
        &mut self,
        (id, panel): (u64, usize),
        contig: usize,
        region: Region,
        result: Result<Arc<Loaded>, Box<Failed>>,
    ) -> Task<Message> {
        let landed = result.is_ok();
        self.on_session(|session| {
            let track = session.tracks.iter().find(|track| track.id == id);
            let result = match result {
                // The track changed after this request, and the data of a newer one is to come.
                Err(old) if track.is_some_and(|track| track.options != old.options) => return,
                result => result.map_err(|failed| failed.error),
            };
            session.accept((id, panel), contig, region, result);
        });
        if landed {
            self.fetch_tracks(Some(id))
        } else {
            Task::none()
        }
    }

    pub(super) fn fetch_tracks(&mut self, only: Option<u64>) -> Task<Message> {
        let Some(session) = &mut self.session else {
            return Task::none();
        };
        let frames: Vec<(usize, usize, Viewport)> = (0..session.count())
            .map(|panel| {
                let (contig, viewport) = session.frame(panel);
                (panel, contig, viewport)
            })
            .collect();
        let mut tasks = Vec::new();
        for (panel, contig, viewport) in frames {
            tasks.extend(Self::fetch_panel(session, panel, (contig, viewport), only));
            track::domains::refresh(&mut session.tracks, panel, (contig, viewport));
        }
        Task::batch(tasks)
    }

    fn fetch_panel(
        session: &mut super::Session,
        panel: usize,
        (contig, viewport): (usize, Viewport),
        only: Option<u64>,
    ) -> Vec<Task<Message>> {
        let frame = session.shown((contig, viewport));
        let wanted = frame.visible.expand(frame.visible.len(), viewport.length());
        let (reference, drawing) = (&session.reference, session.drawing);
        let tracks = &session.tracks;
        let hidden = |id: u64| tracks.iter().any(|track| track.id == id && track.hidden);
        let jobs: Vec<(usize, Job)> = tracks
            .iter()
            .enumerate()
            .filter(|(_, track)| only.is_none_or(|id| track.id == id))
            .filter(|(_, track)| !track.source.has_domains())
            .filter(|(_, track)| !track.hidden && !track.over.is_some_and(hidden))
            .filter(|(_, track)| track.needs_within(panel, frame, drawing.span(track)))
            .filter_map(|(at, track)| {
                let place = (&reference.assembly, contig);
                Some((
                    at,
                    Job::of(tracks, track, place, (frame.widest, frame.step))?,
                ))
            })
            .collect();
        let mut tasks = Vec::new();
        for (at, job) in jobs {
            let track = &mut session.tracks[at];
            track.slot_mut(panel).wanted = Some((contig, wanted));
            if track.source.own().is_some() {
                // Own features are in memory, so each change shows at once.
                let loaded = job.load(reference, wanted).map(Arc::new);
                track.accept_at(panel, contig, wanted, loaded);
                continue;
            }
            let (id, options, reference) = (track.id, track.options, Arc::clone(reference));
            tasks.push(Task::perform(
                async move {
                    let loaded = job.load(&reference, wanted).map(Arc::new);
                    loaded.map_err(|error| Box::new(Failed { options, error }))
                },
                move |result| Message::TrackLoaded(id, panel, contig, wanted, result),
            ));
        }
        tasks
    }

    fn fetch_bases(&mut self) -> Task<Message> {
        let Some(session) = &self.session else {
            return Task::none();
        };
        let generation = self.generation;
        let mut keys = Vec::new();
        for panel in 0..session.count() {
            let (contig, viewport) = session.frame(panel);
            if viewport.scale() > 1.0 {
                continue;
            }
            let visible = viewport.visible();
            let wanted = visible.expand(visible.len(), viewport.length());
            keys.extend(self.tiles.request(contig, wanted));
        }
        Task::batch(keys.into_iter().map(|key| {
            let reference = Arc::clone(&session.reference);
            Task::perform(
                async move {
                    reference
                        .fetch(key.contig, TILING.span(key.index))
                        .map(Arc::from)
                },
                move |result| Message::TileLoaded(generation, key, result),
            )
        }))
    }

    pub(super) fn open_genome(&mut self, id: &str) -> Task<Message> {
        self.close_menus();
        let Some(genome) = genome::find(id) else {
            return Task::none();
        };
        let Some(cache) = self.cache.clone() else {
            self.fail(NO_CACHE.to_owned());
            return Task::none();
        };
        let folder = genome.folder(&cache);
        if self.session.is_none() {
            self.status = Status::Opening(genome.label.clone());
        }
        self.pending = vec![Location::File(genome.genes_in(&folder))];
        self.busy += 1;
        Task::perform(
            async move { genome::open(&genome, &folder, SystemTime::now()).map(Arc::new) },
            Message::Opened,
        )
    }

    /// Opens a track file in the background.
    pub(super) fn open_track(&mut self, location: Location) -> Task<Message> {
        if self.session.is_none() {
            self.fail(NO_REFERENCE.to_owned());
            return Task::none();
        }
        self.busy += 1;
        let cache = self.cache.clone();
        Task::perform(
            async move { opening(location, cache.as_deref()) },
            std::convert::identity,
        )
    }

    pub(super) fn open(&mut self, location: Location) -> Task<Message> {
        if let Location::Made(key) = &location {
            return self.open_made(&key.clone());
        }
        if let Some(path) = location.path()
            && saved::is_session(path)
        {
            return match Saved::load(path) {
                Ok(saved) => {
                    self.recent.add(location.clone().into());
                    let remember = self.remember();
                    Task::batch([self.restore(saved), remember])
                }
                Err(error) => {
                    self.fail(error);
                    Task::none()
                }
            };
        }
        if location.is_remote() && saved::is_session(Path::new(&location.name())) {
            self.fail(REMOTE_SESSION.to_owned());
            return Task::none();
        }
        if genie_formats::genbank::is_name(&location.name()) {
            return self.open_records(location);
        }
        if genie_formats::structure::is_name(&location.name()) {
            return self.open_structure(location);
        }
        if track::is_motifs(&location) {
            return self.open_motifs(location);
        }
        if let Some(declared) = self.restored_type(&location) {
            return self.open_restored(location, declared);
        }
        if super::samples::is_table(&location) || super::samples::is_text(&location) {
            return self.open_any_text(location);
        }
        if track::is_track(&location) {
            return self.open_track(location);
        }
        self.open_reference(location, None)
    }

    /// Gives a track a new source with other settings, as a track made from the reference with
    /// a new window, and loads its data again. A name that somebody gave the track stays.
    pub(super) fn swap_source(&mut self, id: u64, source: Arc<Source>) -> Task<Message> {
        self.close_menus();
        let Some(session) = &mut self.session else {
            return Task::none();
        };
        let open = session
            .tracks
            .iter()
            .any(|track| track.id != id && track.source == source);
        if open {
            let name = source.name.clone();
            return self.inform(format!("The track {name} is already open."));
        }
        let Some(track) = session.tracks.iter_mut().find(|track| track.id == id) else {
            return Task::none();
        };
        if track.name == track.source.name {
            track.name.clone_from(&source.name);
        }
        track.source = source;
        track.drop_data();
        track.renew();
        self.forget(id);
        self.fetch_features()
    }

    /// Reads the sequence and the features of a GenBank or EMBL file in the background.
    fn open_records(&mut self, location: Location) -> Task<Message> {
        if self.session.is_none() {
            self.status = Status::Opening(location.name());
        }
        self.busy += 1;
        let cache = self.cache.clone();
        Task::perform(
            async move {
                let opened = reference::open(location.clone(), cache.as_deref(), &mut |_| {});
                let source = track::open(location.clone());
                (location, opened.map(Arc::new), source.map(Arc::new))
            },
            |(location, reference, source)| Message::RecordsOpened(location, reference, source),
        )
    }

    /// Shows a GenBank or EMBL file. When the reference in view has its records with the same
    /// lengths, only its track shows. Else its sequence becomes the reference, with its track.
    pub(super) fn records_opened(
        &mut self,
        location: &Location,
        reference: Result<Arc<Reference>, String>,
        source: Result<Arc<Source>, String>,
    ) -> Task<Message> {
        let same = |open: &Reference, source: &Source| match &reference {
            Ok(reference) => reference.assembly.contigs().iter().all(|contig| {
                open.assembly
                    .find(&contig.name)
                    .is_some_and(|at| open.assembly.contigs()[at].length == contig.length)
            }),
            Err(_) => source
                .contigs()
                .iter()
                .all(|name| open.assembly.find(name).is_some()),
        };
        let fits = match (&self.session, &source) {
            (Some(session), Ok(source)) => same(&session.reference, source),
            _ => false,
        };
        let (reference, source) = match (fits, reference, source) {
            (true, _, Ok(source)) => {
                self.busy = self.busy.saturating_sub(1);
                let task = self.add_track(&source);
                self.track_settled();
                return task;
            }
            (false, Ok(reference), Ok(source)) => (reference, source),
            (_, Err(error), _) | (_, _, Err(error)) => {
                self.busy = self.busy.saturating_sub(1);
                self.fail(error);
                self.track_settled();
                return Task::none();
            }
        };
        let restoring = self.restoring.is_some() || self.pending.contains(location);
        let opened = self.opened(Ok(reference));
        if restoring {
            return opened;
        }
        Task::batch([opened, self.add_track(&source)])
    }

    /// Opens a reference sequence, with the file of its contig sizes when there is one.
    pub(super) fn open_reference(
        &mut self,
        location: Location,
        sizes: Option<Location>,
    ) -> Task<Message> {
        let name = location.name();
        if self.session.is_none() {
            self.status = Status::Opening(name.clone());
        }
        self.busy += 1;
        let cache = self.cache.clone();
        let (sender, receiver) = mpsc::unbounded();
        thread::spawn(move || {
            let started = Instant::now();
            let mut report = |share| {
                let _ = sender.unbounded_send(Opening::Progress(share));
            };
            let result = match &sizes {
                Some(sizes) => {
                    reference::open_sized(location, sizes, cache.as_deref(), &mut report)
                }
                None => reference::open(location, cache.as_deref(), &mut report),
            };
            if let Ok(reference) = &result {
                let contigs = reference.assembly.contigs().len();
                log::info!(
                    "Opened {} with {contigs} contigs in {:.0?}",
                    reference.name,
                    started.elapsed()
                );
            }
            let _ = sender.unbounded_send(Opening::Done(result.map(Arc::new)));
        });
        Task::run(receiver, move |event| match event {
            Opening::Progress(share) => Message::Indexing(name.clone(), (share * 100.0) as u8),
            Opening::Done(result) => Message::Opened(result),
        })
    }

    pub(super) fn rename(&mut self, renaming: Renaming) -> Task<Message> {
        match renaming {
            Renaming::Start(id) => {
                self.close_menus();
                let name = self
                    .session
                    .as_ref()
                    .and_then(|session| session.tracks.iter().find(|track| track.id == id))
                    .map(|track| track.name.clone());
                if let Some(name) = name {
                    self.renaming = Some((id, name));
                    return Task::batch([
                        operation::focus(TRACK_NAME),
                        operation::select_all(TRACK_NAME),
                    ]);
                }
            }
            Renaming::Draft(text) => {
                if let Some((_, draft)) = &mut self.renaming {
                    *draft = text;
                }
            }
            Renaming::Done => {
                let Some((id, draft)) = self.renaming.take() else {
                    return Task::none();
                };
                let clean: String = draft
                    .chars()
                    .map(|letter| if letter.is_control() { ' ' } else { letter })
                    .collect();
                let source = self
                    .session
                    .as_ref()
                    .and_then(|session| session.tracks.iter().find(|track| track.id == id))
                    .map(|track| Arc::clone(&track.source));
                let Some(source) = source else {
                    return Task::none();
                };
                let name = match clean.trim() {
                    "" => self.track_name(&source),
                    name => name.to_owned(),
                };
                self.on_session(|session| {
                    if let Some(track) = session.tracks.iter_mut().find(|track| track.id == id) {
                        track.name = name;
                    }
                });
            }
            Renaming::Cancel => self.renaming = None,
        }
        Task::none()
    }

    pub(super) fn track_name(&self, source: &Source) -> String {
        let genes = self
            .current_genome()
            .zip(self.cache.as_deref())
            .filter(|(genome, cache)| {
                source.location == Location::File(genome.genes_in(&genome.folder(cache)))
            });
        genes.map_or_else(|| source.name.clone(), |(genome, _)| genome.track)
    }

    pub(super) fn add_track(&mut self, source: &Arc<Source>) -> Task<Message> {
        self.add_looking(source, None)
    }

    /// Adds a track. A track of a profile gets the name and the look of the profile.
    pub(super) fn add_looking(
        &mut self,
        source: &Arc<Source>,
        wanted: Option<&Wanted>,
    ) -> Task<Message> {
        let name = self.track_name(source);
        let Some(session) = &mut self.session else {
            self.fail(NO_REFERENCE.to_owned());
            return Task::none();
        };
        if session.tracks.iter().any(|track| track.source == *source) {
            return self.inform(format!("The track {name} is already open."));
        }
        self.notice = None;
        let id = self.next_track;
        self.next_track += 1;
        let mut track = Track::new(id, Arc::clone(source), &session.reference.assembly);
        track.name = name;
        let (mut lift, mut cells) = (None, None);
        // A file that did not open with its session can still open later, by hand.
        let later = session.missing.as_ref();
        let later = later.and_then(|missing| missing.session_of(&source.location));
        let later = later.filter(|_| self.restoring.is_none()).cloned();
        if let Some(saved) = self.restoring.as_ref().or(later.as_ref()) {
            let place = saved.at(&source.location);
            if let Some(found) = place.map(|at| &saved.tracks[at]) {
                lift = apply_saved(&mut track, found);
                cells.clone_from(&found.cells);
            } else {
                start(&mut track, &self.settings.starts);
            }
            track.arrange(session.samples.as_ref().map(|samples| &*samples.table));
            let last = |track: &Track| saved.at(&track.source.location).unwrap_or(usize::MAX);
            let next = session
                .tracks
                .iter()
                .position(|track| last(track) > place.unwrap_or(usize::MAX));
            session
                .tracks
                .insert(next.unwrap_or(session.tracks.len()), track);
            relink(&mut session.tracks, saved);
        } else {
            match wanted.and_then(Wanted::look) {
                Some(look) => lift = apply_saved(&mut track, &look),
                None => start(&mut track, &self.settings.starts),
            }
            if let Some(wanted) = wanted {
                track.name = wanted.name();
            }
            track.arrange(session.samples.as_ref().map(|samples| &*samples.table));
            session.tracks.push(track);
        }
        session.place_marks(id, &source.location);
        if let Some(missing) = &mut session.missing {
            missing.forget(&source.location);
        }
        let odd = odd_words(session, id).filter(|_| lift.is_none());
        let mut tasks = vec![self.fetch_features()];
        if let Some(words) = odd {
            self.warn(words);
        }
        if let Some((location, column)) = cells {
            tasks.push(self.open_cells(id, location, Some(column)));
        }
        if let Some(location) = lift {
            tasks.push(self.lift(Lifting::Open(Some(id), location)));
        } else if !source.has_reads() {
            tasks.push(self.find_names(id));
        }
        Task::batch(tasks)
    }

    /// Reads the names of the features of a track, on the assembly in view.
    pub(super) fn find_names(&self, id: u64) -> Task<Message> {
        let Some(session) = &self.session else {
            return Task::none();
        };
        let Some(track) = session.tracks.iter().find(|track| track.id == id) else {
            return Task::none();
        };
        let (source, lift) = (Arc::clone(&track.source), track.lift.clone());
        let (reference, key) = (Arc::clone(&session.reference), (id, track.options.turn));
        Task::perform(
            async move { track::names(&source, &reference.assembly, lift.as_deref()).map(Arc::new) },
            move |result| Message::NamesLoaded(key, result),
        )
    }
}

/// The card of a variant, from its site or from a row of its genotypes. The site of a track
/// with groups of samples counts the alleles of each group. A track that compares with another one
/// also shows which samples have another genotype there.
fn variant_detail(
    session: &Session,
    (track, contig): (&Track, usize),
    variant: Variant,
    line: Option<usize>,
) -> Detail {
    let rows = &track.rows;
    let sample = line.and_then(|line| {
        let members = rows.members.get(line)?;
        genie_render::card::row_call(track.source.samples(), members, &variant)
    });
    let mut groups = match line {
        None => genie_render::card::group_lines(&track.arrangement, &variant),
        Some(line) => rows.members.get(line).map_or_else(Vec::new, |members| {
            genie_render::card::trio_lines(&track.trios_on(contig), members, &variant)
        }),
    };
    let against = track.options.against;
    if let Some(other) = session
        .tracks
        .iter()
        .find(|other| against == Some(other.id))
    {
        let (names, name) = (track.source.samples(), &other.name);
        let members = line.map(|line| rows.members.get(line).map_or(&[][..], Vec::as_slice));
        let lines = genie_render::card::comparison_lines(&variant, names, name, members);
        groups.extend(lines);
    }
    Detail::Variant {
        variant,
        sample,
        groups,
    }
}

/// The association of the dot under a point of a GWAS track.
fn association_detail(
    track: &Track,
    found: &[Association],
    viewport: Viewport,
    (x, y): (f32, f32),
) -> Option<Detail> {
    let height = track.height.unwrap_or(manhattan::HEIGHT);
    let index = manhattan::hit(viewport, found, height, x, y)?;
    let association = found[index].clone();
    let fields = track::association_fields(&track.source, &association);
    Some(Detail::Association {
        name: association_name(&fields),
        association,
    })
}

/// The pair of bins under a point of a Hi-C track.
fn contact_detail(
    track: &Track,
    found: &track::Contacts,
    viewport: Viewport,
    (x, y): (f32, f32),
) -> Option<Detail> {
    let map = &found.map;
    let (height, _) = contact_heights(track);
    if let Some(viewpoint) = track.plot.viewpoint
        && y > height + VIEWPOINT_GAP
    {
        let column = contacts::viewpoint_hit(viewport, map, viewpoint, x)?;
        return Some(Detail::Signal {
            span: column.span,
            bin: column.bin,
            unit: None,
            measure: Some("Contacts with the viewpoint"),
        });
    }
    let (first, second) = contacts::hit(viewport, map, height, x, y)?;
    let bin = |at: u32| {
        let start = u64::from(at) * map.bin;
        Region::between(start, start + map.bin)
    };
    Some(Detail::Contact(Pair {
        bins: [bin(first), bin(second)],
        value: map.value(first, second),
        ratio: map.ratio,
        normalization: found.normalization.clone(),
    }))
}

/// Adds the fields of a tandem repeat to the fields of its card. They are the alleles of the
/// reads, and its copies on the reference when the fields do not give them.
fn add_repeat_fields(session: &Session, panel: usize, detail: &Detail, fields: &mut Vec<Field>) {
    let Some((span, motif)) = crate::card::repeat_of(detail, fields) else {
        return;
    };
    let known = fields.iter().any(|field| field.label == "Copies");
    let found = repeat_fields(session, panel, span, &motif);
    fields.extend(
        found
            .into_iter()
            .filter(|field| !known || field.label != "Reference"),
    );
}

/// The fields of the card of a tandem repeat, with its copies on the reference. The alleles of
/// the reads of each read track in the panel that span it follow, with a line of bars of their
/// copies. With more than one read track, the name of each allele starts with the name of its
/// track.
pub(super) fn repeat_fields(
    session: &Session,
    panel: usize,
    span: Region,
    motif: &str,
) -> Vec<Field> {
    let (contig, _) = session.view(panel);
    let copies = span.len() as f64 / motif.len().max(1) as f64;
    let mut fields = vec![Field {
        label: "Reference".to_owned(),
        value: format!(
            "{} {motif} · {} bp",
            track::made::copies_text(copies),
            genie_core::grouped(span.len())
        ),
    }];
    let piles: Vec<(&Track, &Pile)> = session
        .tracks
        .iter()
        .filter(|track| track.lift.is_none())
        .filter_map(|track| match &track.slot(panel).data(contig)?.content {
            Content::Reads(pile) => Some((track, &**pile)),
            _ => None,
        })
        .collect();
    let named = piles.len() > 1;
    for (track, pile) in piles {
        let found = pile.alleles(span, motif);
        for allele in &found.alleles {
            let label = if named {
                format!("{} · {}", track.name, allele.label)
            } else {
                allele.label.clone()
            };
            fields.push(Field {
                label,
                value: allele.words(motif),
            });
        }
    }
    fields
}

/// The bin or the segment under a point of a depth ratio track.
fn ratio_detail(
    track: &Track,
    found: &track::Ratios,
    viewport: Viewport,
    (x, y): (f32, f32),
) -> Option<Detail> {
    use genie_render::ratio::{self, Hit};
    let height = track.height.unwrap_or(ratio::HEIGHT);
    let range = track.plot.range.map_or(ratio::RANGE, |range| range.max);
    let data = (&found.bins[..], &found.segments[..]);
    Some(match ratio::hit(viewport, data, (range, height), (x, y))? {
        Hit::Bin(index) => Detail::RatioBin {
            bin: found.bins[index],
            reads: found.reads,
        },
        Hit::Segment(index) => Detail::RatioSegment(found.segments[index]),
    })
}

/// The name of the variant of a row of GWAS summary statistics, from its rsID or its ID field, if
/// the row has one.
fn association_name(fields: &[Field]) -> String {
    const NAMES: [&str; 7] = [
        "rsid",
        "hm_rsid",
        "id",
        "snp",
        "markerid",
        "variant_id",
        "markername",
    ];
    NAMES
        .iter()
        .find_map(|wanted| {
            fields
                .iter()
                .find(|field| field.label.eq_ignore_ascii_case(wanted) && field.value != "NA")
        })
        .map(|field| field.value.clone())
        .unwrap_or_default()
}

/// The fields of the sample of a card in the sample table of the session.
fn sample_fields(session: &Session, detail: &Detail) -> Vec<Field> {
    let sample = match detail {
        Detail::Variant {
            sample: Some((name, _)),
            ..
        }
        | Detail::Segment { sample: name, .. } => name.as_str(),
        _ => return Vec::new(),
    };
    session.samples.as_ref().map_or_else(Vec::new, |samples| {
        samples
            .table
            .fields(sample)
            .into_iter()
            .map(|(label, value)| Field { label, value })
            .collect()
    })
}

/// The fields of a card. They are the fields of the file of a record, the inserted bases and the
/// fields of a read, or the `file_fields` of a junction.
fn detail_fields(
    track: &Track,
    contig: usize,
    detail: &Detail,
    file_fields: Vec<Field>,
) -> Vec<Field> {
    match detail {
        Detail::Feature(feature) => {
            let mut fields = track.region_review(contig, feature.span());
            fields.extend(track::feature_fields(&track.source, feature));
            fields
        }
        Detail::Variant { variant, .. } => {
            let review = track.review_of(contig, variant);
            track::variant_fields(&track.source, variant, &track.trios_on(contig), review)
        }
        Detail::Link(link) => track::link_fields(&track.source, link),
        Detail::Read {
            read, insertion, ..
        } => {
            let inserted = insertion.and_then(|(position, _)| read.inserted(position));
            let mut fields: Vec<Field> = inserted
                .map(|bases| Field {
                    label: "Inserted bases".to_owned(),
                    value: String::from_utf8_lossy(bases).into_owned(),
                })
                .into_iter()
                .collect();
            fields.extend(track::read_fields(read));
            fields
        }
        Detail::Association { association, .. } => {
            track::association_fields(&track.source, association)
        }
        Detail::Junction(_) => file_fields,
        Detail::Splice { .. }
        | Detail::Methylation { .. }
        | Detail::Difference { .. }
        | Detail::Consensus { .. }
        | Detail::Fraction { .. }
        | Detail::Ld { .. }
        | Detail::CellLane { .. }
        | Detail::RatioBin { .. }
        | Detail::RatioSegment(_)
        | Detail::Signal { .. }
        | Detail::Match { .. }
        | Detail::Product { .. }
        | Detail::Segment { .. }
        | Detail::Contact(_)
        | Detail::Species { .. }
        | Detail::Left { .. } => Vec::new(),
    }
}

/// What a read track shows under the pointer, which is a junction of its Sashimi plot, one of
/// its isoforms, or a read.
fn pile_detail(
    session: &Session,
    track: &Track,
    (panel, contig): (usize, usize),
    pile: &Pile,
    (viewport, mode): (Viewport, Mode),
    (x, y): (f32, f32),
) -> Option<Detail> {
    // The coverage above the reads gives places under 0. Its line marks the windows where
    // down-sampling left reads out.
    if y < 0.0 {
        if y < -(pile.left_height() + 1.0) {
            return None;
        }
        let index = genie_render::alignments::left_at(viewport, &pile.left, x)?;
        let (window, count) = pile.left[index];
        return Some(Detail::Left { window, count });
    }
    if track.plot.sashimi {
        let least = track.plot.junction_reads;
        let index = sashimi::hit(viewport, &pile.junctions, least, x, y)?;
        let junction = Detail::Junction(pile.junctions[index]);
        return Some(splice_detail(session, track, panel, junction));
    }
    if track.plot.isoforms {
        let shown = super::view::isoforms(session, panel, pile);
        let expanded = (features::Mode::Expanded, session.drawing.labels.size);
        let index = features::hit(viewport, &shown.features, &shown.rows, expanded, x, y)?;
        return Some(Detail::Feature(shown.features[index].clone()));
    }
    if let Some(lanes) = pile.cells.as_ref().filter(|_| track.plot.cells) {
        return cell_detail(viewport, lanes, (x, y));
    }
    let mode = (mode, session.drawing.reads);
    let detail = read_detail(track, panel, contig, pile, viewport, mode, (x, y))?;
    Some(splice_detail(session, track, panel, detail))
}

/// The card of a junction of a read track that shows a splicing difference gives the
/// difference of the junction too.
fn splice_detail(session: &Session, track: &Track, panel: usize, detail: Detail) -> Detail {
    let Detail::Junction(junction) = detail else {
        return detail;
    };
    let Some(shown) = super::view::shown_splicing(session, track, panel) else {
        return detail;
    };
    let (groups, differences) = &*shown;
    let place = |span: Region| (span.start(), span.end());
    match differences.binary_search_by_key(&place(junction.span), |change| place(change.span)) {
        Ok(at) => Detail::Splice {
            junction,
            groups: groups.clone(),
            difference: differences[at],
        },
        Err(_) => detail,
    }
}

/// The lane of cell types under the pointer, with its coverage there.
fn cell_detail(viewport: Viewport, lanes: &track::CellLanes, (x, y): (f32, f32)) -> Option<Detail> {
    let (lane, span, depth, _) =
        genie_render::cells::hit(viewport, &lanes.depths, &lanes.lanes, (x, y))?;
    let (name, cells) = lanes.lanes[lane].clone();
    Some(Detail::CellLane {
        name,
        cells,
        span,
        depth,
    })
}

fn read_detail(
    track: &Track,
    panel: usize,
    contig: usize,
    pile: &Pile,
    viewport: Viewport,
    mode: (Mode, alignments::Sizes),
    (x, y): (f32, f32),
) -> Option<Detail> {
    let (keys, lanes) = track.methylation_lanes(pile);
    let mut above = alignments::methylation_height(lanes.len());
    if y < above {
        let (index, site) = alignments::methylation_hit(viewport, &lanes, x, y)?;
        return Some(Detail::Methylation {
            name: track.methylation_name(pile)?,
            position: site.position,
            group: lanes[index].0.clone(),
            counts: pile.methylation.at(keys[index], site.position),
        });
    }
    if let Some((groups, differences)) = track.methylation_difference(pile) {
        above += genie_render::difference::HEIGHT + 1.0;
        if y < above {
            let difference = genie_render::difference::hit(viewport, &differences, x)?;
            let name = track.methylation_name(pile)?;
            return Some(Detail::Difference {
                name,
                groups,
                difference,
            });
        }
    }
    let y = y - above;
    let consensus = track.consensus_lanes(pile);
    let height = genie_render::consensus::height(consensus.len());
    if y < height {
        let (index, under) = genie_render::consensus::hit(viewport, &consensus, (x, y))?;
        return Some(Detail::Consensus {
            name: consensus[index].name(),
            reference: pile.base(under.span.start()),
            under,
        });
    }
    let y = y - height;
    if y < pile.arc_height() {
        let index = alignments::arc_hit(viewport, &pile.junctions, x, y)?;
        return Some(Detail::Junction(pile.junctions[index]));
    }
    let slot = track.slot(panel);
    let (rows, groups, y) = (slot.rows(pile), &pile.groups, y - pile.arc_height());
    let index = alignments::hit(viewport, &pile.reads, rows, groups, mode, (x, y))?;
    let insertions = mode.1.insertions(&pile.reads[index]);
    let insertion = alignments::insertion_hit(viewport, &insertions, x);
    let read = pile.reads[index].alignment.clone();
    let names = track.source.contigs();
    let own = track.contigs[contig]
        .as_ref()
        .and_then(|name| names.iter().position(|known| known == name));
    let mate = read.mate.and_then(|mate| names.get(mate.contig).cloned());
    let same = read.mate.is_some_and(|mate| Some(mate.contig) == own);
    Some(Detail::Read {
        read,
        mate,
        same,
        insertion,
        epiallele: pile.epiallele_name(index),
    })
}

/// The card of a variant track under a point. It is for a breakend arc, a dot of the lane of
/// B-allele frequencies, a site, or the call of a sample.
fn variants_detail(
    session: &Session,
    track: &Track,
    (panel, contig, data, calls): (usize, usize, &Loaded, &Calls),
    (viewport, mode): (Viewport, Mode),
    (x, y): (f32, f32),
) -> Option<Detail> {
    let arcs = variants::breakend_height(&calls.variants);
    let top = arcs + super::view::strips(track);
    let room = super::view::fraction_height(data);
    let ld = super::view::ld_height(track, panel, contig);
    let graph = super::view::graph_height(track);
    let above = y - top - variants::SITE_HEIGHT;
    let under = above - graph;
    if y < arcs {
        let name = &session.reference.assembly.contigs()[contig].name;
        let breakends = variants::Breakends::new(&calls.variants, name);
        let index = breakends.hit(viewport, x, y)?;
        return Some(variant_detail(
            session,
            (track, contig),
            calls.variants[index].clone(),
            None,
        ));
    }
    if (0.0..graph).contains(&above) {
        let index = genie_render::graph::hit(viewport, &calls.variants, (x, above))?;
        let variant = calls.variants[index].clone();
        return Some(variant_detail(session, (track, contig), variant, None));
    }
    if (0.0..room).contains(&under) {
        return fraction_detail(track, data, viewport, (x, under));
    }
    if (room..room + ld).contains(&under) {
        let data = super::view::ld_data(track, panel, contig)?;
        return ld_detail(session, (contig, data), viewport, (x, under - room));
    }
    let y = if under >= room + ld {
        y - graph - room - ld
    } else {
        y
    };
    let rows = &track.rows;
    let below = (y - top).max(0.0);
    let (index, line) = variants::hit(viewport, &calls.variants, mode, rows, x, below)?;
    Some(variant_detail(
        session,
        (track, contig),
        calls.variants[index].clone(),
        line,
    ))
}

/// The card of the cell of the LD lane under a point, with the two variants and their r².
fn ld_detail(
    session: &Session,
    (contig, data): (usize, &Loaded),
    viewport: Viewport,
    at: (f32, f32),
) -> Option<Detail> {
    let Content::Variants(calls) = &data.content else {
        return None;
    };
    let starts = super::view::ld_starts(data);
    let (first, second) = genie_render::ld::hit(viewport, &starts, at)?;
    let name = &session.reference.assembly.contigs()[contig].name;
    let label = |variant: &Variant| {
        if variant.id.is_empty() {
            format!("{name}:{}", session.counting().place(variant.span.start()))
        } else {
            variant.id.clone()
        }
    };
    let (one, other) = (&calls.variants[first], &calls.variants[second]);
    Some(Detail::Ld {
        first: label(one),
        second: label(other),
        r2: data.ld.as_deref().and_then(|ld| ld.get(first, second)),
        span: Region::between(one.span.start(), other.span.end().max(one.span.end())),
    })
}

/// The height of a point in the lane of B-allele frequencies under the density of a variant
/// track. Nothing when the point is not in the lane.
fn under_density(track: &Track, data: &Loaded, y: f32) -> Option<f32> {
    let room = super::view::fraction_height(data);
    let (density, _) = super::view::density_heights(track, room);
    (room > 0.0 && y >= density).then_some(y - density)
}

/// The card of the dot of a lane of B-allele frequencies under a point of the lane.
fn fraction_detail(
    track: &Track,
    data: &Loaded,
    viewport: Viewport,
    at: (f32, f32),
) -> Option<Detail> {
    let found = data.fractions.as_deref()?;
    let index = fractions::hit(viewport, found, at)?;
    let sample = track.source.samples().get(data.options.baf?)?.clone();
    Some(Detail::Fraction {
        sample,
        fraction: found[index],
    })
}

fn site_detail(track: &Track, viewport: Viewport, sites: &[Site], x: f32) -> Option<Detail> {
    let site = alignments::site_at(viewport, sites, x)?;
    let name = track.shown_modification()?;
    Some(Detail::Methylation {
        name: name.clone(),
        position: site.position,
        group: None,
        counts: vec![(name, site.modified, site.total)],
    })
}

/// Links the open tracks of a session that it restores as the session links them. The links are
/// the overlays, the comparisons of signals, splicing and variants, the variant tracks that phase
/// reads, and the read tracks of depth ratios.
fn relink(tracks: &mut Vec<Track>, saved: &Saved) {
    let saved_at = |location: &Location| saved.at(location);
    let open = |tracks: &[Track], other: usize| {
        let location = &saved.tracks.get(other)?.location;
        tracks
            .iter()
            .find(|known| known.source.location == *location)
            .map(|known| known.id)
    };
    let links: Vec<(u64, u64)> = tracks
        .iter()
        .filter(|track| track.over.is_none())
        .filter_map(|track| {
            let base = saved.tracks[saved_at(&track.source.location)?].over?;
            Some((track.id, open(tracks, base)?))
        })
        .collect();
    for (member, base) in links {
        track::change(tracks, member, Change::Overlay(base));
    }
    let comparisons: Vec<(u64, u64, signal::Operation)> = tracks
        .iter()
        .filter(|track| track.plot.math.is_none())
        .filter_map(|track| {
            let (other, operation) = saved.tracks[saved_at(&track.source.location)?].compare?;
            Some((track.id, open(tracks, other)?, operation))
        })
        .collect();
    for (id, other, operation) in comparisons {
        track::change(tracks, id, Change::Compare(Some(other)));
        track::change(tracks, id, Change::Operation(operation));
    }
    let phases: Vec<(u64, track::Phase)> = tracks
        .iter()
        .filter(|track| track.options.phase.is_none())
        .filter_map(|track| {
            let found = &saved.tracks[saved_at(&track.source.location)?];
            let (other, sample) = found.phase.as_ref()?;
            let variants = open(tracks, *other)?;
            let source = &tracks.iter().find(|known| known.id == variants)?.source;
            let sample = source.samples().iter().position(|name| name == sample)?;
            let phase = track::Phase {
                track: variants,
                sample,
            };
            Some((track.id, phase))
        })
        .collect();
    for (id, phase) in phases {
        track::change(tracks, id, Change::Phase(Some(phase)));
    }
    let ratios: Vec<(u64, (u64, u64))> = tracks
        .iter()
        .filter(|track| track.source.has_ratio() && track.options.depths.is_none())
        .filter_map(|track| {
            let (first, second) = saved.tracks[saved_at(&track.source.location)?].depths?;
            Some((track.id, (open(tracks, first)?, open(tracks, second)?)))
        })
        .collect();
    for (id, depths) in ratios {
        if let Some(track) = tracks.iter_mut().find(|track| track.id == id) {
            track.options.depths = Some(depths);
            track.forget();
        }
    }
    let splices: Vec<(u64, u64)> = tracks
        .iter()
        .filter(|track| track.source.has_reads() && track.plot.splicing.is_none())
        .filter_map(|track| {
            let other = saved.tracks[saved_at(&track.source.location)?].splice_with?;
            Some((track.id, open(tracks, other)?))
        })
        .collect();
    for (id, other) in splices {
        if let Some(track) = tracks.iter_mut().find(|track| track.id == id) {
            track.plot.splicing = Some(track::Splice::Track(other));
        }
    }
    let rivals: Vec<(u64, u64)> = tracks
        .iter()
        .filter(|track| track.options.against.is_none())
        .filter_map(|track| {
            let other = saved.tracks[saved_at(&track.source.location)?].against?;
            Some((track.id, open(tracks, other)?))
        })
        .collect();
    for (id, other) in rivals {
        track::change(tracks, id, Change::Against(Some(other)));
    }
}

/// Gives a new track the look that the settings have for its kind. The range stays, because it
/// comes from the file.
fn start(track: &mut Track, starts: &Starts) {
    if let Some(look) = starts.track(&track.source) {
        let range = track.plot.range;
        apply_saved(track, &look);
        track.plot.range = range;
    }
}

/// The contigs whose lengths genie compares when a file opens.
const COMPARED: usize = 50;

/// The warning for a track whose file has another length of a contig than the genome in view. The
/// data of a file for another genome shows at wrong places.
fn odd_words(session: &Session, id: u64) -> Option<String> {
    let track = session.tracks.iter().find(|track| track.id == id)?;
    let assembly = &session.reference.assembly;
    let contigs = assembly.contigs().iter().enumerate().take(COMPARED);
    let mut odd = contigs.filter_map(|(at, contig)| {
        let (own, shown) = track.odd_length(at, assembly)?;
        Some((&contig.name, grouped(own), grouped(shown)))
    });
    let (contig, own, shown) = odd.next()?;
    let name = &track.name;
    Some(format!(
        "{name} can be for another genome, with its data at wrong places here. Its {contig} has \
         {own} bases, and {contig} of the open genome has {shown}."
    ))
}

/// Gives a track the settings of a session, and the chain file to read for its lift.
fn apply_saved(track: &mut Track, found: &SavedTrack) -> Option<Location> {
    if let Some(name) = &found.name {
        track.name.clone_from(name);
    }
    track.mode = found.mode;
    track.hue = found.hue;
    track.height = found.height;
    track.hidden = found.hidden;
    track.folder.clone_from(&found.folder);
    let samples = track.source.samples();
    let baf = found
        .baf
        .as_ref()
        .and_then(|name| samples.iter().position(|sample| sample == name));
    track.options = track::Options {
        turn: track.options.turn,
        baf,
        phase: None,
        ..found.options
    };
    let group = found.ld.clone().filter(|group| group != track::ALL_SAMPLES);
    track.set_ld(found.ld.is_some(), group);
    track.lead = found.lead;
    track.plot = found.plot;
    track.filter = track::Filter {
        rules: track::labeled_rules(&track.source, &found.filter.rules),
        label: found.filter.label.clone(),
    };
    track.set_modification(found.modification.clone());
    track.reviews = Arc::new(found.reviews.clone());
    track.set_normalization(found.normalization.as_deref());
    track.species.pick(found.species.clone());
    track.declared.clone_from(&found.declared);
    track.choice.clone_from(&found.choice);
    found
        .lift
        .as_ref()
        .filter(|location| track.wait_for_lift(location))
        .cloned()
}

pub(super) fn opening(location: Location, cache: Option<&Path>) -> Message {
    if let Some(copy) = kept::find(cache, &location) {
        return Message::TrackOpened(track::open_with(location, Some(copy)).map(Arc::new));
    }
    match prepare::check(&location, cache) {
        Ok(Check::Ready) => Message::TrackOpened(track::open(location).map(Arc::new)),
        Ok(Check::Prepared(prepared)) => {
            Message::TrackOpened(track::open_with(location, Some(prepared)).map(Arc::new))
        }
        Ok(Check::Needs(work)) => Message::Prepare(work),
        Err(error) => Message::TrackOpened(Err(error)),
    }
}

pub(super) async fn pick(tracks: bool) -> Option<PathBuf> {
    let references = [
        "fa", "fasta", "fna", "fas", "gz", "bgz", "2bit", "gb", "gbk", "gbff", "genbank", "embl",
        "emb",
    ];
    let dialog = if tracks {
        rfd::AsyncFileDialog::new()
            .set_title("Open a track, a track hub, a reference sequence or a session")
            .add_filter(
                "Tracks",
                &[
                    "gz",
                    "bgz",
                    "bed",
                    "gff",
                    "gff3",
                    "gtf",
                    "vcf",
                    "bcf",
                    "bam",
                    "cram",
                    "bw",
                    "bigwig",
                    "bb",
                    "bigbed",
                    "bigmaf",
                    "bedgraph",
                    "bdg",
                    "bedmethyl",
                    "bedpe",
                    "seg",
                    "cns",
                    "cnr",
                    "hic",
                    "mcool",
                    "gfa",
                    "rgfa",
                    "cool",
                    "tab",
                    "paf",
                    "psl",
                    "maf",
                    "gb",
                    "gbk",
                    "gbff",
                    "genbank",
                    "embl",
                    "emb",
                ],
            )
            .add_filter(
                "Sample tables",
                &["tsv", "csv", "txt", "panel", "fam", "ped"],
            )
            .add_filter("Reference sequences", &references)
    } else {
        rfd::AsyncFileDialog::new()
            .set_title("Open a reference sequence, a track hub or a session")
            .add_filter("Reference sequences", &references)
    }
    .add_filter("Track hubs", &["txt"])
    .add_filter("Sessions", &[saved::EXTENSION]);
    dialog.pick_file().await.map(|file| file.path().to_owned())
}
