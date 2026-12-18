use std::ffi::OsStr;
use std::path::{Path, PathBuf};

use genie_core::{Locus, Region, Span};
use iced::Task;

use crate::genome::{self, Genome};
use crate::location::Location;
use crate::paths::{self, file_name};
use crate::saved::{self, Saved, SavedRegion, SavedTrack};
use crate::settings::Setting;
use crate::track::{ALL_SAMPLES, Options, Plot, Splice, Track};

use super::{Genie, LAST, Message};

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

impl Genie {
    pub(super) fn restore(&mut self, saved: Saved) -> Task<Message> {
        let genome = saved.genome.as_deref().and_then(genome::find);
        let folder = genome
            .as_ref()
            .zip(self.cache.as_ref())
            .map(|(genome, cache)| genome.folder(cache));
        let tracks = saved
            .tracks
            .iter()
            .map(|track| local(&track.location, genome.as_ref(), folder.as_deref()))
            .collect();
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
            let Ok(target) = assembly.resolve(&region.locus) else {
                continue;
            };
            let length = assembly.contigs()[target.contig].length;
            let span = match target.span {
                Span::Region(span) => span.clamp_to(length),
                Span::Position(position) => Region::between(position, position + 1),
                Span::Whole => Region::between(0, length),
            };
            session
                .marks
                .add(target.contig, span, Some(region.name.clone()));
        }
    }

    /// What a session keeps of an open track, with the places of the tracks that it links to.
    fn saved_track(&self, tracks: &[Track], track: &Track) -> SavedTrack {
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
                lift: 0,
                baf: None,
                ld: None,
                phase: None,
                cells: 0,
                depths: None,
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
            species: track.species.picked().map(<[String]>::to_vec),
        }
    }

    pub(super) fn saved(&self) -> Option<Saved> {
        let session = self.session.as_ref()?;
        let contigs = session.reference.assembly.contigs();
        Some(Saved {
            reference: session.reference.location.clone(),
            sizes: session.reference.sizes.clone(),
            genome: session.reference.genome.clone(),
            locus: Some(session.locus()),
            reading: session.reading,
            tracks: session
                .tracks
                .iter()
                .map(|track| self.saved_track(&session.tracks, track))
                .chain(session.preparing.iter().map(|item| {
                    item.saved
                        .clone()
                        .unwrap_or_else(|| SavedTrack::plain(item.location.clone()))
                }))
                .collect(),
            regions: session
                .marks
                .all()
                .iter()
                .map(|mark| SavedRegion {
                    name: mark.name.clone(),
                    locus: Locus {
                        name: contigs[mark.contig].name.clone(),
                        span: Span::Region(mark.span),
                    }
                    .to_string(),
                })
                .collect(),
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

    pub(super) fn restore_last(&mut self) -> Task<Message> {
        match self.last.clone() {
            Some(last) => self.restore(last),
            None => Task::none(),
        }
    }

    pub(super) fn change_setting(&mut self, setting: Setting) -> Task<Message> {
        self.settings = self.settings.apply(setting);
        let save = self.save_settings();
        if matches!(setting, Setting::Gnomad(_) | Setting::Gtex(_)) {
            return Task::batch([save, self.ask_services()]);
        }
        save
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

    pub(super) fn save_settings(&self) -> Task<Message> {
        let Some(folder) = paths::config_dir() else {
            return Task::none();
        };
        let settings = self.settings;
        Task::future(async move {
            let _ = settings.save(&folder);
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
