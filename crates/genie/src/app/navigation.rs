use std::sync::Arc;

use genie_core::alignment::Op;
use genie_core::hgvs::Hgvs;
use genie_core::{Counting, Named, Region, Span, Target, Viewport};
use iced::widget::operation;
use iced::{Point, Task};

use crate::card::{Card, Detail};
use crate::chrome;
use crate::focus;
use crate::scene::Pointer;
use crate::shortcuts::Command;
use crate::track::{self, Item, Keep, Lift, Origin, Source};

use super::{
    Filtering, Genie, MAX_PANELS, Message, Paneling, Popup, Regions, Session, Suggestion, Sweep,
    whole,
};

const SUGGESTIONS: usize = 8;
const MIN_SWEEP: f64 = 3.0;
/// How far from the center of the view and from the top of a track a key looks for a card. The look
/// goes in steps of some pixels.
const CARD_STEP: f32 = 2.0;
const CARD_REACH: u16 = 20;
const CARD_ROWS: u16 = 400;
/// The place of such a card under the title bar.
const CARD_DROP: f32 = 60.0;

/// The locus in a link to a view of a web page of genie, which comes after `#genie=`. The link of
/// another viewer of the page has its number, as in `#genie2=`. Nothing for another text.
fn linked_locus(text: &str) -> Option<String> {
    let (_, rest) = text.trim().split_once("#genie")?;
    let locus = rest
        .trim_start_matches(|sign: char| sign.is_ascii_digit())
        .strip_prefix('=')?;
    let mut bytes = Vec::with_capacity(locus.len());
    let mut left = locus.as_bytes();
    while let [first, rest @ ..] = left {
        let digits = rest.get(..2).filter(|_| *first == b'%');
        let code = digits
            .and_then(|digits| std::str::from_utf8(digits).ok())
            .and_then(|digits| u8::from_str_radix(digits, 16).ok());
        bytes.push(code.unwrap_or(*first));
        left = if code.is_some() { &rest[2..] } else { rest };
    }
    String::from_utf8(bytes)
        .ok()
        .filter(|locus| !locus.is_empty())
}

fn resolve(session: &Session, text: &str, counting: Counting) -> Option<Target> {
    let assembly = &session.reference.assembly;
    assembly.resolve_counted(text, counting).ok().or_else(|| {
        session
            .tracks
            .iter()
            .filter_map(|track| track.names.as_deref())
            .find_map(|names| names.find(text))
            .map(|named| Target {
                contig: named.contig,
                span: Span::Region(named.span),
            })
    })
}

impl Genie {
    pub(super) fn command(&mut self, command: Command) -> Task<Message> {
        match command {
            Command::Pan(share) => {
                self.drop_draft();
                self.glide(|viewport| viewport.pan(f64::from(share) * viewport.width()))
            }
            Command::Zoom(factor) => {
                self.drop_draft();
                self.glide(|viewport| viewport.zoom(f64::from(factor), viewport.width() / 2.0))
            }
            Command::Whole => {
                self.drop_draft();
                let Some(contig) = self.session.as_ref().map(|session| session.contig) else {
                    return Task::none();
                };
                self.go_to(Target {
                    contig,
                    span: Span::Whole,
                })
            }
            Command::Genome => {
                self.close_menus();
                self.show_genome()
            }
            Command::Help => {
                self.toggle(Popup::Help);
                Task::none()
            }
            Command::Open => {
                Task::perform(super::tracks::pick(self.session.is_some()), Message::Picked)
            }
            Command::Back => self.step_history(false),
            Command::Forward => self.step_history(true),
            Command::AddRegion => self.regions(Regions::Add),
            Command::Regions if self.session.is_some() => self.regions(Regions::Toggle),
            Command::Regions => Task::none(),
            Command::Annotate => self.labeling(super::Labeling::Toggle),
            Command::OpenUrl => self.ask_address(false),
            Command::Find => self.open_finder(),
            Command::NextFeature | Command::PreviousFeature => {
                let forward = command == Command::NextFeature;
                self.track_for_keys()
                    .map_or_else(Task::none, |id| self.jump(id, forward))
            }
            Command::Card => self.open_center_card(),
            Command::FocusLocus => Task::batch([
                operation::focus(chrome::LOCUS),
                operation::select_all(chrome::LOCUS),
            ]),
            Command::Palette => self.open_palette(),
            Command::NextSuggestion | Command::PreviousSuggestion => {
                let forward = command == Command::NextSuggestion;
                if self.has_menu() {
                    return focus::step(forward);
                }
                if !self.step_palette(forward) {
                    self.step_highlight(forward);
                }
                Task::none()
            }
            Command::Dismiss => {
                self.close_menus();
                self.close_finder();
                self.dismiss_labels();
                self.notice = None;
                self.pinned = None;
                self.sweep = None;
                Task::none()
            }
            Command::Export => self.open_export(),
            Command::SaveSession => self.save_session(),
            Command::Copy => self.copy(),
            Command::Undo => self.undo(false),
            Command::Redo => self.undo(true),
            Command::TrackList => self.listing(super::track_list::Listing::Toggle),
            Command::Mark(verdict) => {
                if self.review.is_some() {
                    self.mark_review(Some(verdict));
                }
                Task::none()
            }
            Command::Step(forward) => self.step_review(forward),
            Command::Settings => self.toggle_settings(),
            Command::Theme => {
                self.change_settings(|settings| settings.appearance = settings.appearance.next())
            }
            Command::Flip(key) => self.flip(key),
            Command::Diagnostics => {
                if cfg!(debug_assertions) {
                    self.diagnostics = !self.diagnostics;
                }
                Task::none()
            }
        }
    }

    /// The track that the keys go through, which is the last one that the pointer or a menu was
    /// on. Without one, it is the first track with features or variants.
    fn track_for_keys(&self) -> Option<u64> {
        let tracks = &self.session.as_ref()?.tracks;
        let pointed = self.pointed;
        let known = tracks.iter().find(|track| Some(track.id) == pointed);
        known
            .or_else(|| {
                tracks
                    .iter()
                    .find(|track| !track.hidden && track.source.can_jump())
            })
            .map(|track| track.id)
    }

    /// Opens the card of the feature, the variant or the read nearest to the center of the view.
    /// It is of the track that the keys go through.
    fn open_center_card(&mut self) -> Task<Message> {
        let Some(id) = self.track_for_keys() else {
            return Task::none();
        };
        let Some(session) = self.session.as_ref().filter(|session| !session.genome) else {
            return Task::none();
        };
        let (_, viewport) = session.view(0);
        let center = (viewport.width() / 2.0) as f32;
        let at = Point::new(center, chrome::BAR_HEIGHT + CARD_DROP);
        let beside = (0..=CARD_REACH).flat_map(|step| {
            let away = f32::from(step) * CARD_STEP;
            [center + away, center - away]
        });
        let points =
            beside.flat_map(|x| (0..CARD_ROWS).map(move |row| (x, f32::from(row) * CARD_STEP)));
        let found = points
            .map(|(x, y)| Pointer {
                local: Point::new(x, y),
                at,
            })
            .find(|&pointer| self.card(id, 0, pointer).is_some());
        match found {
            Some(pointer) => self.clicked(id, 0, pointer),
            None => self.inform("Nothing with a card is in the center of the view.".to_owned()),
        }
    }

    pub(super) fn suggestions(&self) -> Vec<Suggestion> {
        let (Some(session), Some(draft)) = (&self.session, &self.draft) else {
            return Vec::new();
        };
        if draft.contains(':') {
            return Vec::new();
        }
        let mut list: Vec<Suggestion> = session
            .reference
            .assembly
            .suggest(draft, SUGGESTIONS)
            .into_iter()
            .map(Suggestion::Contig)
            .collect();
        let named = session
            .tracks
            .iter()
            .filter_map(|track| track.names.as_deref())
            .flat_map(|names| names.search(draft, SUGGESTIONS));
        for named in named {
            if list.len() == SUGGESTIONS {
                break;
            }
            let suggestion = Suggestion::Feature(named.clone());
            if !list.contains(&suggestion) {
                list.push(suggestion);
            }
        }
        list
    }

    fn step_highlight(&mut self, forward: bool) {
        let count = self.suggestions().len();
        if count == 0 {
            return;
        }
        self.highlight = Some(match (self.highlight, forward) {
            (None, true) => 0,
            (None, false) => count - 1,
            (Some(position), true) => (position + 1) % count,
            (Some(position), false) => (position + count - 1) % count,
        });
    }

    pub(super) fn choose(&mut self, position: usize) -> Task<Message> {
        let chosen = self.suggestions().into_iter().nth(position);
        let Some(session) = &self.session else {
            return Task::none();
        };
        let mut feature = None;
        if let Some(suggestion) = chosen {
            self.draft = Some(match suggestion {
                Suggestion::Contig(contig) => {
                    session.reference.assembly.contigs()[contig].name.clone()
                }
                Suggestion::Feature(named) => {
                    let locus = session.region_text(named.contig, named.span);
                    feature = Some(named);
                    locus
                }
            });
        }
        self.highlight = None;
        let moved = self.submit();
        let checks = feature.map_or_else(Task::none, |named| self.check_hidden(&named));
        Task::batch([moved, checks])
    }

    pub(super) fn drop_draft(&mut self) {
        self.draft = None;
        self.locus_error = None;
        self.highlight = None;
    }

    pub(super) fn edit_locus(&mut self, text: String) {
        self.draft = Some(text);
        self.locus_error = None;
        self.highlight = None;
    }

    pub(super) fn show_locus(&mut self, locus: String) -> Task<Message> {
        self.draft = Some(locus);
        self.submit()
    }

    pub(super) fn submit_locus(&mut self) -> Task<Message> {
        match self.highlight {
            Some(position) => self.choose(position),
            None => self.submit(),
        }
    }

    pub(super) fn panel(&mut self, panel: usize, paneling: Paneling) -> Task<Message> {
        let width = self.width;
        self.drop_cards();
        self.on_session(|session| match paneling {
            Paneling::Only => session.only(panel, width),
            Paneling::Close => session.close(panel, width),
        });
        self.fetch()
    }

    pub(super) fn resize(&mut self, width: f32) -> Task<Message> {
        self.width = width;
        self.drop_hover();
        self.on_session(|session| session.resize(width));
        self.fetch()
    }

    /// Shows the read of the pinned card and its mate side by side, in two panels of the width
    /// of the panel of the read. Each panel has the start of the read or of the mate near its
    /// middle.
    pub(super) fn view_mate(&mut self) -> Task<Message> {
        let width = self.width;
        let Some(Card {
            contig: own,
            detail:
                Detail::Read {
                    read,
                    mate: Some(other),
                    ..
                },
            ..
        }) = &self.pinned
        else {
            return Task::none();
        };
        let (Some(mate), Some(session)) = (read.mate, &mut self.session) else {
            return Task::none();
        };
        let assembly = &session.reference.assembly;
        let (Some(own), Some(other)) = (assembly.find(own), assembly.find(other)) else {
            return Task::none();
        };
        // The bases of the read on the reference without its introns, so that a spliced read
        // and its mate show their starts.
        let length: u64 = read
            .cigar
            .iter()
            .filter(|(op, _)| op.consumes_reference() && *op != Op::Skip)
            .map(|(_, length)| u64::from(*length))
            .sum();
        let span = (0..session.count())
            .map(|panel| session.frame(panel))
            .find(|(contig, viewport)| {
                let visible = viewport.visible();
                *contig == own && visible.start() <= read.start && read.start < visible.end()
            })
            .map_or(session.viewport, |(_, viewport)| viewport)
            .visible()
            .len()
            .max(1);
        let window = |contig: usize, middle: u64| {
            let size = assembly.contigs()[contig].length;
            let start = middle
                .saturating_sub(span / 2)
                .min(size.saturating_sub(span));
            Target {
                contig,
                span: Span::Region(Region::between(start, (start + span).min(size))),
            }
        };
        let targets = [
            window(own, read.start + length / 2),
            window(other, mate.start + length / 2),
        ];
        session.split(&targets, width);
        self.drop_cards();
        self.fetch()
    }

    fn submit_many(&mut self, text: String, counting: Counting) -> Task<Message> {
        let width = self.width;
        let Some(session) = &mut self.session else {
            return Task::none();
        };
        let parts: Vec<&str> = text.split_whitespace().collect();
        let error = if parts.len() > MAX_PANELS {
            format!("genie shows up to {MAX_PANELS} loci.")
        } else {
            let targets: Result<Vec<Target>, String> = parts
                .iter()
                .map(|part| {
                    resolve(session, part, counting)
                        .ok_or_else(|| format!("genie cannot find {part}."))
                })
                .collect();
            match targets {
                Ok(targets) => {
                    session.split(&targets, width);
                    self.drop_cards();
                    self.locus_error = None;
                    return self.fetch();
                }
                Err(error) => error,
            }
        };
        self.draft = Some(text);
        self.locus_error = Some(error);
        Task::none()
    }

    /// Goes to the loci or the name in the locus box, with the positions of the screen.
    pub(super) fn submit(&mut self) -> Task<Message> {
        self.submit_counted(self.settings.show.counting)
    }

    /// Goes to the loci or the name in the locus box, with the positions of a way to count.
    pub(super) fn submit_counted(&mut self, counting: Counting) -> Task<Message> {
        let width = self.width;
        let Some(session) = &mut self.session else {
            return Task::none();
        };
        let text = self.draft.take().unwrap_or_else(|| session.loci(counting));
        let text = linked_locus(&text).unwrap_or(text);
        if text.split_whitespace().nth(1).is_some() {
            return self.submit_many(text, counting);
        }
        if whole::is_genome(&text) && session.reference.assembly.find(text.trim()).is_none() {
            return self.show_genome();
        }
        let resolved = session
            .reference
            .assembly
            .resolve_counted(&text, counting)
            .map(|target| (target, None))
            .or_else(|error| {
                session
                    .tracks
                    .iter()
                    .filter_map(|track| track.names.as_deref())
                    .find_map(|names| names.find(&text))
                    .map(|named| {
                        let target = Target {
                            contig: named.contig,
                            span: Span::Region(named.span),
                        };
                        (target, Some(named.clone()))
                    })
                    .ok_or(error)
            });
        match resolved {
            Ok((target, named)) => {
                session.join(width);
                let moved = self.go_to(target);
                let checks = named.map_or_else(Task::none, |named| self.check_hidden(&named));
                Task::batch([moved, checks])
            }
            Err(error) => {
                let sources: Vec<(Arc<Source>, Option<Arc<Lift>>)> = session
                    .tracks
                    .iter()
                    .filter(|track| track.source.has_lookup())
                    .map(|track| (Arc::clone(&track.source), track.lift.clone()))
                    .collect();
                let (reference, message) = (Arc::clone(&session.reference), error.to_string());
                self.draft = Some(text.clone());
                if let Some(name) = Hgvs::parse(&text) {
                    return self.find_hgvs(text, name, sources);
                }
                if sources.is_empty() {
                    self.not_found(message);
                    return Task::none();
                }
                Task::perform(
                    async move { track::lookup(&sources, &text, &reference.assembly) },
                    move |found| Message::Looked(found, message.clone()),
                )
            }
        }
    }

    pub(super) fn go_to(&mut self, target: Target) -> Task<Message> {
        self.drop_hover();
        let width = self.width;
        let Some(session) = &mut self.session else {
            return Task::none();
        };
        self.folded = None;
        let before = session.visit();
        session.hide_plot();
        session.leave_genome(width);
        session.show(target, self.settings.motion);
        if session.visit() != before {
            session.history.record(before);
        }
        self.locus_error = None;
        self.fetch()
    }

    fn step_history(&mut self, forward: bool) -> Task<Message> {
        let width = self.width;
        let Some(session) = &mut self.session else {
            return Task::none();
        };
        let current = session.visit();
        let visit = if forward {
            session.history.forward(current)
        } else {
            session.history.back(current)
        };
        let Some(visit) = visit else {
            return Task::none();
        };
        if visit.genome {
            session.enter_genome(width);
        } else {
            session.leave_genome(width);
            let target = Target {
                contig: visit.contig,
                span: Span::Region(visit.region),
            };
            session.show(target, self.settings.motion);
        }
        session.hide_plot();
        self.pinned = None;
        self.drop_draft();
        self.drop_hover();
        let plot = visit
            .plot
            .map_or_else(Task::none, |shown| self.open_plot(shown, false));
        Task::batch([self.fetch(), plot])
    }

    pub(super) fn sweep_overview(&mut self, sweep: Sweep) -> Task<Message> {
        match sweep {
            Sweep::Pressed(share) => {
                self.drop_draft();
                self.on_session(|session| session.grab(share));
            }
            Sweep::Dragged(share) => self.on_session(|session| session.slide(share)),
            Sweep::Released => {
                self.on_session(|session| session.grip = None);
                return Task::none();
            }
        }
        self.fetch()
    }

    pub(super) fn sweep_ruler(&mut self, panel: usize, sweep: Sweep) -> Task<Message> {
        let Some(session) = self
            .session
            .as_ref()
            .filter(|session| panel < session.count())
        else {
            return Task::none();
        };
        let (contig, viewport) = session.view(panel);
        let at = |share: f32| viewport.to_bp(f64::from(share) * viewport.width());
        match sweep {
            Sweep::Pressed(share) => {
                self.drop_draft();
                self.drop_hover();
                self.sweep = Some((panel, at(share), at(share)));
            }
            Sweep::Dragged(share) => {
                if let Some((swept, start, _)) = self.sweep
                    && swept == panel
                {
                    self.sweep = Some((panel, start, at(share)));
                }
            }
            Sweep::Released => {
                let genome = session.genome;
                let Some((swept, start, end)) = self.sweep.take() else {
                    return Task::none();
                };
                if swept != panel {
                    return Task::none();
                }
                if (viewport.to_px(end) - viewport.to_px(start)).abs() < MIN_SWEEP {
                    if genome {
                        let span = Span::Whole;
                        return self.go_to(Target { contig, span });
                    }
                    return Task::none();
                }
                let length = viewport.length() as f64;
                let low = start.min(end).clamp(0.0, length).round() as u64;
                let high = start.max(end).clamp(0.0, length).round() as u64;
                let region = Region::between(low, high.max(low + 1));
                if self.modifiers.shift() {
                    return self.mark_region(contig, region);
                }
                let span = Span::Region(region);
                if panel > 0 && !genome {
                    let motion = self.settings.motion;
                    self.on_session(|session| {
                        session.steer(panel, |viewport| viewport.jump(span), motion);
                    });
                    return self.fetch();
                }
                return self.go_to(Target { contig, span });
            }
        }
        Task::none()
    }

    pub(super) fn jump_from(&self) -> Option<u64> {
        let session = self.session.as_ref()?;
        Some(match self.anchor {
            Some((visit, start)) if visit == session.visit() => start,
            _ => session.destination().center().max(0.0) as u64,
        })
    }

    pub(super) fn jump(&mut self, id: u64, forward: bool) -> Task<Message> {
        let place = self.jump_from().map(Origin::Position);
        let Some((from, session)) = place.zip(self.session.as_ref()) else {
            return Task::none();
        };
        self.jump_at(id, forward, (session.contig, from))
    }

    /// Goes to the next or the previous feature or variant of a track from a place of a contig.
    pub(super) fn jump_at(
        &mut self,
        id: u64,
        forward: bool,
        (contig, from): (usize, Origin),
    ) -> Task<Message> {
        self.close_menus();
        let Some(session) = &self.session else {
            return Task::none();
        };
        let Some(track) = session.tracks.iter().find(|track| track.id == id) else {
            return Task::none();
        };
        if !track.source.can_jump() {
            return Task::none();
        }
        if track.lift.is_some() {
            let text = "genie cannot go to the next feature of a lifted track.".to_owned();
            return self.inform(text);
        }
        let source = Arc::clone(&track.source);
        let names = track.contigs.clone();
        let keep = Keep::of(&session.tracks, track, &session.reference);
        let reference = Arc::clone(&session.reference);
        Task::perform(
            async move {
                track::neighbor(
                    &source,
                    &names,
                    &reference.assembly,
                    contig,
                    &from,
                    forward,
                    &keep,
                )
            },
            move |result| Message::Jumped(id, forward, result),
        )
    }

    pub(super) fn jumped(
        &mut self,
        id: u64,
        forward: bool,
        result: Result<Option<(usize, Item)>, String>,
    ) -> Task<Message> {
        let Some(session) = &self.session else {
            return Task::none();
        };
        match result {
            Ok(Some((contig, item))) => {
                let span = item.span;
                let span_bp = span.len() as f64;
                let target = if let Some(around) = self.review_span(id, span) {
                    around
                } else if span_bp <= session.destination().span() {
                    Span::Position(span.start() + span.len() / 2)
                } else {
                    Span::Region(span)
                };
                self.reviewed_at(id, contig, item);
                let task = self.go_to(Target {
                    contig,
                    span: target,
                });
                self.anchor = self
                    .session
                    .as_ref()
                    .map(|session| (session.visit(), span.start()));
                task
            }
            Ok(None) => {
                let Some(track) = session.tracks.iter().find(|track| track.id == id) else {
                    return Task::none();
                };
                let noun = if track.source.has_variants() {
                    "variant"
                } else {
                    "feature"
                };
                let side = if forward { "next" } else { "previous" };
                let kept = if track.filter.rules.is_empty() {
                    ""
                } else {
                    " that passes the filter"
                };
                let text = format!("There is no {side} {noun} in {}{kept}.", track.name);
                self.inform(text)
            }
            Err(error) => {
                self.warn(error);
                Task::none()
            }
        }
    }

    pub(super) fn looked(&mut self, found: Option<Named>, error: String) -> Task<Message> {
        let order = self.looking.take();
        let Some(named) = found else {
            match order {
                Some(reply) => {
                    self.draft = None;
                    reply.send(error);
                }
                None => self.not_found(error),
            }
            return Task::none();
        };
        if let Some(reply) = order {
            self.answers.push((super::Answer::Done, reply));
        }
        self.draft = None;
        let width = self.width;
        self.on_session(|session| session.join(width));
        let moved = self.go_to(Target {
            contig: named.contig,
            span: Span::Region(named.span),
        });
        Task::batch([moved, self.check_hidden(&named)])
    }

    pub(super) fn filtered_for(&self, named: &Named) -> Vec<u64> {
        let Some(session) = &self.session else {
            return Vec::new();
        };
        session
            .tracks
            .iter()
            .filter(|track| {
                !track.filter.rules.is_empty()
                    && track.lift.is_none()
                    && track.contigs.get(named.contig).is_some_and(Option::is_some)
            })
            .map(|track| track.id)
            .collect()
    }

    fn check_hidden(&self, named: &Named) -> Task<Message> {
        let Some(session) = &self.session else {
            return Task::none();
        };
        let checks = self.filtered_for(named).into_iter().filter_map(|id| {
            let track = session.tracks.iter().find(|track| track.id == id)?;
            let contig = track.contigs.get(named.contig)?.clone()?;
            let source = Arc::clone(&track.source);
            let keep = Keep::of(&session.tracks, track, &session.reference);
            let (name, span) = (named.name.clone(), named.span);
            Some(Task::perform(
                async move {
                    let hidden = track::hides(&source, &contig, span, &name, &keep);
                    (name, hidden)
                },
                move |(name, hidden)| Message::Filter(id, Filtering::Checked(name, hidden)),
            ))
        });
        Task::batch(checks)
    }

    pub(super) fn navigate(
        &mut self,
        panel: usize,
        change: impl FnOnce(Viewport) -> Viewport,
    ) -> Task<Message> {
        self.drop_hover();
        self.on_session(|session| session.shift(panel, change));
        self.fetch()
    }

    pub(super) fn pan(&mut self, panel: usize, dx: f32) -> Task<Message> {
        self.drop_draft();
        self.navigate(panel, |viewport| viewport.pan(f64::from(dx)))
    }

    pub(super) fn zoom(&mut self, panel: usize, factor: f32, anchor: f32) -> Task<Message> {
        self.drop_draft();
        self.navigate(panel, |viewport| {
            viewport.zoom(f64::from(factor), f64::from(anchor))
        })
    }

    fn glide(&mut self, change: impl Fn(Viewport) -> Viewport) -> Task<Message> {
        self.drop_hover();
        let motion = self.settings.motion;
        self.on_session(|session| {
            for panel in 0..session.count() {
                session.steer(panel, &change, motion);
            }
        });
        self.fetch()
    }
}

#[cfg(test)]
mod tests {
    use super::linked_locus;

    #[test]
    fn links_to_a_view_have_a_locus() {
        for (link, locus) in [
            (
                "https://example.org/page.html#genie=chr17:5-90",
                "chr17:5-90",
            ),
            (" file:///page.html#genie12=chr1:1-5 ", "chr1:1-5"),
            ("page.html#genie=HLA%7CA%2901:1-5", "HLA|A)01:1-5"),
            ("page.html#genie=100%:1-5", "100%:1-5"),
        ] {
            assert_eq!(linked_locus(link).as_deref(), Some(locus), "{link}");
        }
        for other in [
            "chr17:5-90",
            "page.html#genie",
            "page.html#genie=",
            "page.html#sec-genie",
        ] {
            assert_eq!(linked_locus(other), None, "{other}");
        }
    }
}
