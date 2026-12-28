use std::ffi::OsStr;
use std::path::{Path, PathBuf};

use genie_core::{Assembly, Counting, Locus, Mark, Place, Region, Span};
use iced::Task;

use crate::genome::{self, Genome};
use crate::location::Location;
use crate::paths::{self, file_name};
use crate::saved::{self, Saved, SavedFeature, SavedLabel, SavedNote, SavedRegion, SavedTrack};
use crate::settings::Start;
use crate::track::{ALL_SAMPLES, Options, Plot, Splice, Track};

use super::{Genie, LAST, Message, Session};

/// What somebody does with a track of a session that did not open.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Missed {
    Retry,
    Remove,
}

/// The tracks of the restored session that are not open, for example while their drive is away.
/// They stay in the session, so a save does not lose them.
#[derive(Debug)]
pub(super) struct Missing {
    saved: Saved,
    /// The places of these tracks in the restored session.
    places: Vec<usize>,
}

impl Missing {
    /// No track is open when the reference of a session opens.
    fn of(saved: &Saved) -> Self {
        Self {
            saved: saved.clone(),
            places: (0..saved.tracks.len()).collect(),
        }
    }

    /// The restored session, when it has a file that is not open.
    pub(super) fn session_of(&self, location: &Location) -> Option<&Saved> {
        let mut places = self.places.iter();
        let has = places.any(|&at| self.saved.tracks[at].location == *location);
        has.then_some(&self.saved)
    }

    /// Takes a track out, because it is open or because somebody removed it.
    pub(super) fn forget(&mut self, location: &Location) {
        let tracks = &self.saved.tracks;
        self.places.retain(|&at| tracks[at].location != *location);
    }

    /// An open track with its links to the tracks that are not open.
    fn links_of(&self, location: &Location) -> Option<SavedTrack> {
        let missing = |at: usize| self.places.contains(&at);
        let track = self.saved.tracks[self.saved.at(location)?].clone();
        let depths = track.depths;
        let mut track = track.linked(|at| missing(at).then_some(at));
        track.depths = depths.filter(|&(one, other)| missing(one) || missing(other));
        Some(track)
    }
}

pub(super) fn local(
    location: &Location,
    genome: Option<&Genome>,
    folder: Option<&Path>,
) -> Location {
    if let (Some(genome), Some(folder), Location::File(path)) = (genome, folder, location) {
        let genes = genome.genes_in(folder);
        let parent = path.parent().and_then(Path::file_name);
        if path.file_name() == genes.file_name() && parent == Some(OsStr::new(&genome.id)) {
            return Location::File(genes);
        }
    }
    location.clone()
}

/// The contig and the bases of a locus of a session. None when the reference does not have them.
fn bases(assembly: &Assembly, locus: &str) -> Option<(usize, Region)> {
    let target = assembly.resolve(locus).ok()?;
    let length = assembly.contigs()[target.contig].length;
    let span = match target.span {
        Span::Region(span) => span.clamp_to(length),
        Span::Position(position) => Region::between(position, position + 1),
        Span::Whole => Region::between(0, length),
    };
    Some((target.contig, span))
}

impl Session {
    fn locus_of(&self, mark: &Mark) -> String {
        let contig = &self.reference.assembly.contigs()[mark.contig];
        let locus = Locus {
            name: contig.name.clone(),
            span: Span::Region(mark.span),
        };
        locus.to_string()
    }

    /// The tracks of the restored session that did not open, with their places in it. A track that
    /// genie prepares is not one of them.
    pub(super) fn not_open(&self) -> impl Iterator<Item = (usize, &SavedTrack)> {
        let missing = self.missing.iter().flat_map(|missing| {
            let tracks = &missing.saved.tracks;
            missing.places.iter().map(move |&at| (at, &tracks[at]))
        });
        missing.filter(|(_, track)| {
            let mut preparing = self.preparing.iter();
            preparing.all(|item| item.location != track.location)
        })
    }

    /// The tracks of [`Session::not_open`] with a place before an open track. After the last open
    /// track, `before` is the number of the open tracks.
    pub(super) fn not_open_before(&self, before: usize) -> Vec<(usize, &SavedTrack)> {
        let Some(missing) = &self.missing else {
            return Vec::new();
        };
        let places: Vec<usize> = (self.tracks.iter())
            .map(|track| {
                missing
                    .saved
                    .at(&track.source.location)
                    .unwrap_or(usize::MAX)
            })
            .collect();
        let next = |at: usize| places.iter().position(|&place| place > at);
        self.not_open()
            .filter(|&(at, _)| next(at).unwrap_or(places.len()) == before)
            .collect()
    }

    /// The files of the tracks that a save keeps. First are the open tracks, then the tracks that
    /// genie prepares and then the tracks that did not open.
    fn kept_files(&self) -> Vec<&Location> {
        let open = self.tracks.iter().map(|track| &track.source.location);
        let later = self.preparing.iter().map(|item| &item.location);
        let missing = self.not_open().map(|(_, track)| &track.location);
        open.chain(later).chain(missing).collect()
    }

    /// The labels and the notes with the places of their tracks in a save.
    fn on_tracks(&self) -> impl Iterator<Item = (usize, &Mark)> {
        let files = self.kept_files();
        let at = move |location: &Location| files.iter().position(|known| *known == location);
        let placed = self.marks.all().iter().filter_map(|mark| {
            let track = mark.place.track()?;
            let at = self.tracks.iter().position(|other| other.id == track)?;
            Some((at, mark))
        });
        let later = self.unplaced.iter();
        placed.chain(later.filter_map(move |(location, mark)| Some((at(location)?, mark))))
    }

    /// The labels as a session keeps them.
    fn saved_labels(&self) -> Vec<SavedLabel> {
        let label = |(track, mark): (usize, &Mark)| {
            let Place::Label { top, form, .. } = &mark.place else {
                return None;
            };
            Some(SavedLabel {
                track,
                locus: self.locus_of(mark),
                text: mark.name.clone(),
                hue: mark.hue,
                top: *top,
                form: *form,
            })
        };
        self.on_tracks().filter_map(label).collect()
    }

    /// The notes on reads and variants as a session keeps them.
    fn saved_notes(&self) -> Vec<SavedNote> {
        let note = |(track, mark): (usize, &Mark)| {
            let Place::Item { item, .. } = &mark.place else {
                return None;
            };
            mark.shows().then(|| SavedNote {
                track,
                item: item.clone(),
                name: mark.name.clone(),
                locus: self.locus_of(mark),
                text: mark.note.clone(),
                hue: mark.hue,
            })
        };
        self.on_tracks().filter_map(note).collect()
    }

    fn saved_features(&self) -> Vec<SavedFeature> {
        let feature = |(track, mark): (usize, &Mark)| {
            let Place::Feature { model, .. } = &mark.place else {
                return None;
            };
            Some(SavedFeature {
                track,
                locus: self.locus_of(mark),
                name: mark.name.clone(),
                model: model.clone(),
                hue: mark.hue,
                note: mark.note.clone(),
            })
        };
        self.on_tracks().filter_map(feature).collect()
    }

    /// Puts the labels and the notes that wait for a track on it, now that it is open.
    pub(super) fn place_marks(&mut self, track: u64, location: &Location) {
        for (place, mark) in std::mem::take(&mut self.unplaced) {
            if place == *location {
                let place = mark.place.on_track(track);
                self.marks.insert(Mark { place, ..mark });
            } else {
                self.unplaced.push((place, mark));
            }
        }
    }
}

impl Genie {
    pub(super) fn restore(&mut self, mut saved: Saved) -> Task<Message> {
        let genome = saved.genome.as_deref().and_then(genome::find);
        let folder = genome
            .as_ref()
            .zip(self.cache.as_ref())
            .map(|(genome, cache)| genome.folder(cache));
        for track in &mut saved.tracks {
            track.location = local(&track.location, genome.as_ref(), folder.as_deref());
        }
        let tracks = saved.tracks.iter().map(|track| track.location.clone());
        let tracks = tracks.collect();
        let task = match (&genome, &saved.sizes) {
            (Some(genome), _) => self.open_genome(&genome.id),
            (None, Some(sizes)) => {
                self.open_reference(saved.reference.clone(), Some(sizes.clone()))
            }
            (None, None) => self.open(saved.reference.clone()),
        };
        self.pending = tracks;
        self.hubs_next = saved.hubs.iter().map(|hub| (hub.clone(), false)).collect();
        self.restoring = Some(saved);
        task
    }

    pub(super) fn resume(&mut self) {
        let (Some(saved), Some(session)) = (&self.restoring, &mut self.session) else {
            return;
        };
        let same = match (&saved.genome, &session.reference.genome) {
            (Some(wanted), Some(open)) => wanted == open,
            _ => saved.reference == session.reference.location,
        };
        if !same {
            self.restoring = None;
            return;
        }
        session.missing = Some(Missing::of(saved));
        session.reading = saved.reading;
        session.figure.clone_from(&saved.figure);
        let genome = saved.locus.as_deref().is_some_and(|locus| {
            super::whole::is_genome(locus)
                && session.reference.assembly.find(locus.trim()).is_none()
        });
        let targets: Option<Vec<_>> = saved.locus.as_deref().and_then(|locus| {
            locus
                .split_whitespace()
                .map(|part| session.reference.assembly.resolve(part).ok())
                .collect()
        });
        match targets.as_deref() {
            _ if genome => {
                session.enter_genome(self.width);
            }
            Some([target]) => {
                let length = session.reference.assembly.contigs()[target.contig].length;
                session.contig = target.contig;
                session.viewport = session.viewport.retarget(length).jump(target.span);
            }
            Some(targets) if (2..=super::MAX_PANELS).contains(&targets.len()) => {
                session.split(targets, self.width);
            }
            _ => {}
        }
        let assembly = &session.reference.assembly;
        for region in &saved.regions {
            let Some((contig, span)) = bases(assembly, &region.locus) else {
                continue;
            };
            let name = Some(region.name.clone());
            let id = session.marks.add(contig, span, name);
            session.marks.change(id, |mark| {
                mark.hue = region.hue;
                mark.note.clone_from(&region.note);
            });
        }
        let assembly = &session.reference.assembly;
        let at = |track: usize, locus: &str| {
            let location = saved.tracks.get(track)?.location.clone();
            Some((location, bases(assembly, locus)?))
        };
        let labels = saved.labels.iter().filter_map(|label| {
            let (location, place) = at(label.track, &label.locus)?;
            Some((location, label.mark(place)))
        });
        let notes = saved.notes.iter().filter_map(|note| {
            let (location, place) = at(note.track, &note.locus)?;
            Some((location, note.mark(place)))
        });
        let features = saved.features.iter().filter_map(|feature| {
            let (location, place) = at(feature.track, &feature.locus)?;
            Some((location, feature.mark(place)))
        });
        session.unplaced = labels.chain(notes).chain(features).collect();
    }

    /// What a session keeps of an open track, with the places of the tracks that it links to.
    pub(super) fn saved_track(&self, tracks: &[Track], track: &Track) -> SavedTrack {
        let place = |id: u64| tracks.iter().position(|other| other.id == id);
        let named = track.name != self.track_name(&track.source) || track.source.has_ratio();
        SavedTrack {
            location: track.source.location.clone(),
            name: named.then(|| track.name.clone()),
            over: track
                .over
                .and_then(|base| tracks.iter().position(|other| other.id == base)),
            compare: track.plot.math.and_then(|math| {
                let place = |other: &Track| other.id == math.other;
                Some((tracks.iter().position(place)?, math.operation))
            }),
            mode: track.mode,
            hue: track.hue,
            height: track.height,
            options: Options {
                turn: 0,
                baf: None,
                ld: None,
                phase: None,
                cells: 0,
                depths: None,
                against: None,
                ..track.options
            },
            plot: Plot {
                math: None,
                splicing: track
                    .plot
                    .splicing
                    .filter(|splice| *splice == Splice::Groups),
                ..track.plot
            },
            splice_with: match track.plot.splicing {
                Some(Splice::Track(other)) => place(other),
                _ => None,
            },
            filter: track.filter.clone(),
            modification: track.modification.clone(),
            normalization: track.normalization(),
            declared: track.declared.clone(),
            choice: track.choice.clone(),
            lift: track
                .lift
                .as_ref()
                .map(|lift| lift.location.clone())
                .or_else(|| track.lifting.clone()),
            hidden: track.hidden,
            folder: track.folder.clone(),
            motifs: track.source.motifs().map(|file| {
                let ids = file.picks.iter();
                let ids = ids.filter_map(|&at| Some(file.set.motifs.get(at)?.id.clone()));
                (ids.collect(), file.p)
            }),
            baf: track
                .options
                .baf
                .and_then(|index| track.source.samples().get(index).cloned()),
            reviews: (*track.reviews).clone(),
            ld: track.options.ld.map(|_| {
                track
                    .ld_group
                    .clone()
                    .unwrap_or_else(|| ALL_SAMPLES.to_owned())
            }),
            lead: track.lead,
            phase: track.options.phase.and_then(|phase| {
                let place = |other: &Track| other.id == phase.track;
                let other = tracks.iter().position(place)?;
                let sample = tracks[other].source.samples().get(phase.sample)?;
                Some((other, sample.clone()))
            }),
            cells: track
                .cells
                .as_ref()
                .map(|cells| (cells.location.clone(), cells.column_name().to_owned())),
            depths: track
                .options
                .depths
                .and_then(|(first, second)| Some((place(first)?, place(second)?))),
            against: track.options.against.and_then(place),
            species: track.species.picked().map(<[String]>::to_vec),
        }
    }

    /// The tracks of a session as a save keeps them, in the order of `kept_files`.
    fn saved_tracks(&self, session: &Session) -> Vec<SavedTrack> {
        let files = session.kept_files();
        let moved = |saved: &Saved, track: SavedTrack| {
            track.linked(|other| {
                let location = &saved.tracks.get(other)?.location;
                files.iter().position(|known| *known == location)
            })
        };
        let missing = session.missing.as_ref();
        let open = session.tracks.iter().map(|track| {
            let mut kept = self.saved_track(&session.tracks, track);
            let links = missing.and_then(|missing| {
                let links = missing.links_of(&track.source.location)?;
                Some(moved(&missing.saved, links))
            });
            if let Some(links) = links {
                kept.take_links(links);
            }
            kept
        });
        let later = session.preparing.iter().map(|item| {
            let known = item.saved.as_ref().and_then(|saved| {
                let track = saved.tracks.get(saved.at(&item.location)?)?;
                Some(moved(saved, track.clone()))
            });
            let wanted = || item.wanted.as_ref().map(crate::profile::Wanted::saved);
            let plain = || SavedTrack::plain(item.location.clone());
            known.or_else(wanted).unwrap_or_else(plain)
        });
        let away = session
            .not_open()
            .filter_map(|(_, track)| Some(moved(&missing?.saved, track.clone())));
        open.chain(later).chain(away).collect()
    }

    /// Opens a track of the restored session again, or takes it out of the session.
    pub(super) fn missed(&mut self, at: usize, missed: Missed) -> Task<Message> {
        let session = self.session.as_mut();
        let Some(missing) = session.and_then(|session| session.missing.as_mut()) else {
            return Task::none();
        };
        let Some(track) = missing.saved.tracks.get(at) else {
            return Task::none();
        };
        let location = track.location.clone();
        match missed {
            Missed::Remove => {
                missing.forget(&location);
                Task::none()
            }
            Missed::Retry if self.restoring.is_some() => Task::none(),
            Missed::Retry => {
                self.restoring = Some(missing.saved.clone());
                self.waiting = 1;
                self.open(location)
            }
        }
    }

    pub(super) fn saved(&self) -> Option<Saved> {
        let session = self.session.as_ref()?;
        Some(Saved {
            reference: session.reference.location.clone(),
            sizes: session.reference.sizes.clone(),
            genome: session.reference.genome.clone(),
            locus: Some(session.loci(Counting::One)),
            reading: session.reading,
            tracks: self.saved_tracks(session),
            regions: session
                .marks
                .ranges()
                .map(|mark| SavedRegion {
                    name: mark.name.clone(),
                    locus: session.locus_of(mark),
                    hue: mark.hue,
                    note: mark.note.clone(),
                })
                .collect(),
            labels: session.saved_labels(),
            notes: session.saved_notes(),
            features: session.saved_features(),
            hubs: self.hubs.iter().map(|hub| hub.location.clone()).collect(),
            samples: session
                .samples
                .as_ref()
                .map(|samples| samples.location.clone()),
            figure: session.figure.clone(),
        })
    }

    pub(super) fn save_session(&self) -> Task<Message> {
        let Some(session) = &self.session else {
            return Task::none();
        };
        let stem = session
            .reference
            .name
            .split('.')
            .next()
            .unwrap_or("session");
        Task::perform(
            save_session_as(format!("{stem}.{}", saved::EXTENSION)),
            Message::SessionPicked,
        )
    }

    pub(super) fn session_picked(&mut self, path: Option<PathBuf>) -> Task<Message> {
        let (Some(path), Some(saved)) = (path, self.saved()) else {
            return Task::none();
        };
        let path = if saved::is_session(&path) {
            path
        } else {
            let mut text = path.into_os_string();
            text.push(".");
            text.push(saved::EXTENSION);
            PathBuf::from(text)
        };
        match saved.save(&path) {
            Ok(()) => {
                self.recent.add(path.clone().into());
                let remember = self.remember();
                Task::batch([
                    self.inform(format!("Saved {}.", file_name(&path))),
                    remember,
                ])
            }
            Err(error) => {
                self.warn(format!("The session could not be saved. {error}"));
                Task::none()
            }
        }
    }

    /// Opens what the settings have for a start without files.
    pub(super) fn start(&mut self) -> Task<Message> {
        match self.settings.files.start {
            Start::View => Task::none(),
            Start::Session => self.restore_last(),
            Start::Genome => self.open_genome(self.settings.files.genome),
        }
    }

    pub(super) fn restore_last(&mut self) -> Task<Message> {
        match self.last.clone() {
            Some(last) => self.restore(last),
            None => Task::none(),
        }
    }

    pub(super) fn save_last(&self) -> Task<Message> {
        let (Some(folder), Some(saved)) = (paths::config_dir(), self.saved()) else {
            return Task::none();
        };
        Task::future(async move {
            let _ = std::fs::create_dir_all(&folder);
            let _ = saved.save(&folder.join(LAST));
        })
        .discard()
    }

    pub(super) fn remember(&self) -> Task<Message> {
        let Some(folder) = paths::config_dir() else {
            return Task::none();
        };
        let recent = self.recent.clone();
        Task::future(async move {
            let _ = recent.save(&folder);
        })
        .discard()
    }

    pub(super) fn remember_hubs(&self) -> Task<Message> {
        let Some(folder) = paths::config_dir() else {
            return Task::none();
        };
        let hubs = self.known_hubs.clone();
        Task::future(async move {
            let _ = hubs.save(&folder);
        })
        .discard()
    }
}

async fn save_session_as(name: String) -> Option<PathBuf> {
    rfd::AsyncFileDialog::new()
        .set_title("Save session")
        .set_file_name(name)
        .add_filter("Sessions", &[saved::EXTENSION])
        .save_file()
        .await
        .map(|file| file.path().to_owned())
}
