use std::path::{Path, PathBuf};

use genie_formats::http;
use iced::Task;

use crate::prepare;
use crate::settings::{self, FileSettings, Store};

use super::{Caching, Genie, Message};

impl Genie {
    pub(super) fn caching(&mut self, event: Caching) -> Task<Message> {
        match event {
            Caching::Measured(size) => {
                self.cache_size = Some(size);
                Task::none()
            }
            Caching::Clear => {
                let Some(cache) = self.cache.clone().filter(|_| !self.is_preparing()) else {
                    return Task::none();
                };
                let used = self.in_use();
                self.cache_size = None;
                Task::perform(async move { prepare::clear(&cache, &used) }, |freed| {
                    Message::Cache(Caching::Cleared(freed))
                })
            }
            Caching::Cleared(freed) => {
                let size = settings::size_text(freed);
                let notice = self.inform(format!("Removed {size} of indexes and copies."));
                Task::batch([notice, self.measure()])
            }
            Caching::Trimmed(0) => Task::none(),
            Caching::Trimmed(freed) => {
                let size = settings::size_text(freed);
                let text = format!("The cache was over its limit. genie removed {size} from it.");
                Task::batch([self.inform(text), self.measure()])
            }
        }
    }

    /// The files of the open tracks.
    pub(super) fn in_use(&self) -> Vec<PathBuf> {
        let tracks = self.session.iter().flat_map(|session| &session.tracks);
        let files = tracks.filter_map(|track| track.source.data().path());
        files.map(Path::to_owned).collect()
    }

    /// Removes what genie used longest ago while the cache is over its limit.
    pub(super) fn trim(&self) -> Task<Message> {
        let cache = self.cache.clone().filter(|_| !self.is_preparing());
        let (Some(cache), Some(most)) = (cache, self.settings.files.most()) else {
            return Task::none();
        };
        let used = self.in_use();
        Task::perform(async move { prepare::trim(&cache, &used, most) }, |freed| {
            Message::Cache(Caching::Trimmed(freed))
        })
    }

    /// Says so when the folder that somebody picked for the cache is not there.
    pub(super) fn check_folder(&mut self) {
        let files = &self.settings.files;
        if let Some(folder) = files.folder.as_ref().filter(|_| files.is_away()) {
            let folder = folder.display();
            self.warn(format!(
                "The cache folder {folder} is not there. genie uses the cache folder of the system."
            ));
        }
    }

    /// Brings changed settings of the cache and of the requests to the rest of genie. A lower
    /// limit waits for the next file that genie prepares, because somebody can still type it.
    pub(super) fn use_files(&mut self, before: &FileSettings) -> Task<Message> {
        let files = &self.settings.files;
        if files.requests != before.requests {
            http::allow_at_once(files.requests.into());
        }
        if files.folder == before.folder {
            return Task::none();
        }
        (self.cache, self.cache_size) = (files.cache(), None);
        self.measure()
    }

    pub(super) fn store(&self) -> Store {
        Store {
            folder: self.cache.clone(),
            can_move: !self.is_preparing() && self.download.is_none(),
            size: self.cache_size,
            can_clear: self.cache.is_some()
                && !self.is_preparing()
                && self.cache_size.is_some_and(|size| size > 0),
        }
    }

    pub(super) fn measure(&self) -> Task<Message> {
        let Some(cache) = self.cache.clone() else {
            return Task::none();
        };
        Task::perform(async move { prepare::usage(&cache) }, |size| {
            Message::Cache(Caching::Measured(size))
        })
    }

    fn is_preparing(&self) -> bool {
        self.session
            .as_ref()
            .is_some_and(|session| !session.preparing.is_empty())
    }
}
