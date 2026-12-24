//! What the settings window does. It changes and resets settings, and reads and writes files with
//! all settings.

use std::fs;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use iced::widget::operation;
use iced::{Element, Task};

use crate::focus;
use crate::paths::{self, file_name};
use crate::profile;
use crate::settings::drawing::Drawing;
use crate::settings::rows::{FOLDER, GNOMAD, GTEX, Group, find};
use crate::settings::starts::TrackKind;
use crate::settings::window::{Note, SEARCH, View};
use crate::settings::{Settings, in_folder};
use crate::shortcuts::Press;

use super::{Genie, Message, Popup};

/// The name of the file that genie offers for exported settings.
const FILE: &str = "genie-settings.ini";
/// The largest file that genie reads as a file of settings, in bytes.
const MOST: u64 = 1 << 20;

#[derive(Debug, Clone, PartialEq)]
pub enum Preferring {
    /// Shows a section.
    Show(Group),
    /// The words of the search.
    Query(String),
    /// Gives the setting with this key a value.
    Set(&'static str, String),
    /// The text in the field of a setting. The setting takes it when it is a good value.
    Draft(&'static str, String),
    /// Ends the typing in a field.
    Done,
    Reset(&'static str),
    ResetGroup(Group),
    /// Waits for new keys for a setting, at a place among its keys, or stops the wait.
    Wait(Option<(&'static str, usize)>),
    /// Removes the keys at a place among the keys of a setting.
    Unbind(&'static str, usize),
    /// Undoes a reset of a section or an import.
    Restore(Box<Settings>),
    /// Makes the new tracks of a kind start with the look of the track with this ID.
    Start(u64),
    /// Asks for a folder for the cache.
    PickFolder,
    FolderPicked(Option<PathBuf>),
    Export,
    ExportPicked(Option<PathBuf>),
    Import,
    ImportPicked(Option<PathBuf>),
}

/// A few labels as words of a sentence, or their number when there are many.
fn named(labels: &[String]) -> String {
    match labels {
        [one] => one.clone(),
        [first, second] => format!("{first} and {second}"),
        [first, second, third] => format!("{first}, {second} and {third}"),
        _ => format!("{} settings", labels.len()),
    }
}

/// The message that brings settings back.
fn back(before: Settings) -> Message {
    Message::Preferences(Preferring::Restore(Box::new(before)))
}

/// The text of a file of settings.
fn read(path: &Path) -> Result<String, String> {
    let size = fs::metadata(path).map_err(|error| error.to_string())?.len();
    if size > MOST {
        return Err("The file is too large for a file of settings.".to_owned());
    }
    fs::read_to_string(path).map_err(|error| error.to_string())
}

impl Genie {
    pub(super) fn toggle_settings(&mut self) -> Task<Message> {
        self.toggle(Popup::Settings);
        if self.popup != Some(Popup::Settings) {
            return Task::none();
        }
        self.preferences.open();
        Task::batch([operation::focus(SEARCH), self.measure()])
    }

    pub(super) fn settings_window(&self) -> Option<Element<'_, Message>> {
        (self.popup == Some(Popup::Settings)).then(|| {
            View {
                settings: &self.settings,
                state: &self.preferences,
                profiles: self.setups_page(),
                store: self.store(),
                version: self.version_line(),
                newer: matches!(self.release, crate::update::State::Available(_)),
                window: self.window,
            }
            .view()
        })
    }

    pub(super) fn preferring(&mut self, preferring: Preferring) -> Task<Message> {
        let state = &mut self.preferences;
        state.waiting = None;
        match preferring {
            Preferring::Wait(place) => {
                (state.draft, state.waiting) = (None, place);
                state.note = place.map(|_| Note {
                    text: "Push the new keys, or Escape to stop.".to_owned(),
                    undo: None,
                });
                Task::none()
            }
            Preferring::Unbind(key, at) => {
                self.rebind(key, |settings| settings.keys.remove(key, at))
            }
            Preferring::Query(query) => {
                state.query = query;
                state.draft = None;
                Task::none()
            }
            Preferring::Show(group) => {
                (state.group, state.profiles) = (group, false);
                state.query.clear();
                (state.draft, state.note) = (None, None);
                Task::none()
            }
            Preferring::Done => {
                state.draft = None;
                Task::none()
            }
            Preferring::Draft(key, text) => {
                state.draft = Some((key, text.clone()));
                state.note = None;
                self.change_settings(|settings| {
                    settings.set(key, &text);
                })
            }
            Preferring::Set(key, text) => {
                (state.draft, state.note) = (None, None);
                self.change_settings(|settings| {
                    settings.set(key, &text);
                })
            }
            Preferring::Reset(key) => {
                state.draft = None;
                self.rebind(key, |settings| settings.reset(key))
            }
            Preferring::ResetGroup(group) => {
                state.draft = None;
                let before = self.settings.clone();
                self.preferences.note = Some(Note {
                    text: format!("The section {} has its first values again.", group.label()),
                    undo: Some(back(before)),
                });
                self.change_settings(|settings| settings.reset_group(group))
            }
            Preferring::Restore(before) => {
                (state.draft, state.note) = (None, None);
                self.change_settings(|settings| *settings = *before)
            }
            Preferring::Start(id) => self.start_like(id),
            Preferring::PickFolder => Task::perform(pick_folder(), |path| {
                Message::Preferences(Preferring::FolderPicked(path))
            }),
            Preferring::FolderPicked(path) => match path {
                Some(path) => self.move_cache(&path),
                None => Task::none(),
            },
            Preferring::Export => Task::perform(save_as(), |path| {
                Message::Preferences(Preferring::ExportPicked(path))
            }),
            Preferring::ExportPicked(path) => {
                if let Some(path) = path {
                    self.export_settings(&path);
                }
                Task::none()
            }
            Preferring::Import => Task::perform(open(), |path| {
                Message::Preferences(Preferring::ImportPicked(path))
            }),
            Preferring::ImportPicked(path) => match path {
                Some(path) => self.import_settings(&path),
                None => Task::none(),
            },
        }
    }

    /// Changes a setting. When this takes keys from commands, the note names these commands.
    fn rebind(&mut self, key: &'static str, change: impl FnOnce(&mut Settings)) -> Task<Message> {
        let before = self.settings.clone();
        let save = self.change_settings(change);
        let lost: Vec<String> = Group::Keys
            .rows()
            .filter(|row| row.key != key && row.value(&self.settings) != row.value(&before))
            .map(|row| format!("\"{}\"", row.label))
            .collect();
        self.preferences.note = (!lost.is_empty()).then(|| Note {
            text: format!("These keys were for {} before.", named(&lost)),
            undo: Some(back(before)),
        });
        save
    }

    /// Runs the command of a pushed key. A setting that waits for keys gets the key.
    pub(super) fn pressed(&mut self, press: &Press) -> Task<Message> {
        if self.popup == Some(Popup::Settings) {
            // Keys that a setting just got can still be down, and they run a command now.
            if press.repeat {
                return Task::none();
            }
            if let Some((key, at)) = self.preferences.waiting {
                return self.take_keys(key, at, press);
            }
        }
        match self.settings.keys.command(press) {
            Some(command) => self.update(Message::Command(command)),
            None => press.focus().map_or_else(Task::none, focus::step),
        }
    }

    fn take_keys(&mut self, key: &'static str, at: usize, press: &Press) -> Task<Message> {
        let refusal = match press.chord() {
            Some(chord) if !chord.is_fixed() => {
                self.preferences.waiting = None;
                return self.rebind(key, |settings| settings.keys.give(key, at, chord));
            }
            Some(chord) => format!("Lists and text fields use {}.", chord.words()),
            None => "genie cannot use this key.".to_owned(),
        };
        self.preferences.note = Some(Note {
            text: format!("{refusal} Push other keys, or Escape to stop."),
            undo: None,
        });
        Task::none()
    }

    /// Turns the switch of a setting on or off.
    pub(super) fn flip(&mut self, key: &'static str) -> Task<Message> {
        let is_on = find(key).is_some_and(|row| row.value(&self.settings) == "on");
        self.change_settings(|settings| {
            settings.set(key, if is_on { "off" } else { "on" });
        })
    }

    fn start_like(&mut self, id: u64) -> Task<Message> {
        self.close_menus();
        let Some((kind, track, name)) = self.session.as_ref().and_then(|session| {
            let track = session.tracks.iter().find(|track| track.id == id)?;
            let saved = self.saved_track(&session.tracks, track);
            Some((TrackKind::of(&track.source)?, saved, track.name.clone()))
        }) else {
            return Task::none();
        };
        let save = self.change_settings(|settings| settings.starts.keep(kind, &track));
        let filter = if self.settings.starts.has_filter(kind) {
            ", with its filter"
        } else {
            ""
        };
        let text = format!("New {} start like {name} now{filter}.", kind.words());
        Task::batch([save, self.inform(text)])
    }

    /// Uses a folder for the cache from now on. The old folder keeps its files.
    fn move_cache(&mut self, folder: &Path) -> Task<Message> {
        let cache = in_folder(folder);
        let before = self.settings.clone();
        if let Err(error) = fs::create_dir_all(&cache) {
            self.preferences.note = Some(Note {
                text: format!("genie cannot use {}. {error}", folder.display()),
                undo: None,
            });
            return Task::none();
        }
        let path = folder.display().to_string();
        let task = self.change_settings(|settings| {
            settings.set(FOLDER, &path);
        });
        if self.settings != before {
            self.preferences.note = Some(Note {
                text: "genie uses this folder now. The old folder keeps its files.".to_owned(),
                undo: Some(back(before)),
            });
        }
        task
    }

    fn export_settings(&mut self, path: &Path) {
        let name = file_name(path);
        let text = match paths::replace(path, &self.settings.export()) {
            Ok(()) => format!("Saved the settings in {name}."),
            Err(error) => format!("genie cannot save {name}. {error}"),
        };
        self.preferences.note = Some(Note { text, undo: None });
    }

    fn import_settings(&mut self, path: &Path) -> Task<Message> {
        self.preferences.draft = None;
        let name = file_name(path);
        let mut settings = self.settings.clone();
        let file = read(path);
        if let Ok(text) = &file
            && profile::is_profile(text)
        {
            self.import_profile(&name, text);
            return Task::none();
        }
        let (text, undo) = match file.and_then(|text| settings.import(&text)) {
            Err(error) => (format!("genie cannot use {name}. {error}"), None),
            Ok(labels) if labels.is_empty() => {
                let text = format!("{name} has the settings that you use now.");
                (text, None)
            }
            Ok(labels) => {
                let mut text = format!("Took {} from {name}.", named(&labels));
                // The services get data from the cards, so the note names the ones that are new.
                let services = [
                    (settings.gnomad && !self.settings.gnomad, "gnomAD"),
                    (
                        settings.missense && !self.settings.missense,
                        "AlphaMissense",
                    ),
                    (settings.gtex && !self.settings.gtex, "GTEx"),
                ];
                for (_, service) in services.iter().filter(|(new, _)| *new) {
                    text = format!("{text} {service} is on now.");
                }
                (text, Some(back(self.settings.clone())))
            }
        };
        self.preferences.note = Some(Note { text, undo });
        self.change_settings(|current| *current = settings)
    }

    /// Changes the settings, saves them and brings the changes to the rest of genie.
    pub(super) fn change_settings(&mut self, change: impl FnOnce(&mut Settings)) -> Task<Message> {
        let before = self.settings.clone();
        change(&mut self.settings);
        if self.settings == before {
            return Task::none();
        }
        let files = self.use_files(&before.files);
        let mut tasks = vec![self.save_settings(), self.redraw(), files];
        let service = |key| {
            let value = |settings| find(key).map(|row| row.value(settings));
            value(&self.settings) != value(&before)
        };
        if [GNOMAD, GTEX].into_iter().any(service) {
            tasks.push(self.ask_services());
        }
        Task::batch(tasks)
    }

    /// Brings the settings of the tracks to the open session. A wider limit for reads can need
    /// new data.
    fn redraw(&mut self) -> Task<Message> {
        let drawing = Drawing::of(&self.settings);
        match &mut self.session {
            Some(session) if session.drawing != drawing => session.drawing = drawing,
            _ => return Task::none(),
        }
        self.drop_hover();
        if !drawing.show.band {
            self.strip = None;
        }
        self.fetch_features()
    }

    pub(super) fn save_settings(&self) -> Task<Message> {
        let Some(folder) = paths::config_dir() else {
            return Task::none();
        };
        let (settings, saves) = (self.settings.clone(), Arc::clone(&self.saves));
        let turn = saves.turn();
        Task::future(async move {
            let _ = saves.save(turn, || settings.save(&folder));
        })
        .discard()
    }
}

async fn save_as() -> Option<PathBuf> {
    rfd::AsyncFileDialog::new()
        .set_title("Export settings")
        .set_file_name(FILE)
        .add_filter("Settings", &["ini"])
        .save_file()
        .await
        .map(|file| file.path().to_owned())
}

async fn pick_folder() -> Option<PathBuf> {
    rfd::AsyncFileDialog::new()
        .set_title("Cache folder")
        .pick_folder()
        .await
        .map(|folder| folder.path().to_owned())
}

async fn open() -> Option<PathBuf> {
    rfd::AsyncFileDialog::new()
        .set_title("Import settings or a profile")
        .add_filter("Settings", &["ini"])
        .pick_file()
        .await
        .map(|file| file.path().to_owned())
}

#[cfg(test)]
mod tests {
    use iced::Size;
    use iced_test::{selector, simulator};

    use super::{Preferring, named};
    use crate::app::{Genie, Message};
    use crate::scratch::Scratch;
    use crate::settings::rows::Group;
    use crate::settings::{Density, Settings};
    use crate::shortcuts::{Command, Press};
    use crate::theme::Appearance;

    fn shows(genie: &Genie, text: &str) -> bool {
        simulator(genie.view()).find(text).is_ok()
    }

    fn has(genie: &Genie, id: &str) -> bool {
        let id = iced::widget::Id::from(id.to_owned());
        simulator(genie.view()).find(selector::id(id)).is_ok()
    }

    fn ask(genie: &mut Genie, preferring: Preferring) {
        let _ = genie.update(Message::Preferences(preferring));
    }

    /// A genie with its settings window open.
    fn opened() -> Genie {
        let mut genie = Genie::default();
        let _ = genie.update(Message::ToggleSettings);
        genie
    }

    /// Clicks on words of the window and sends the messages to genie.
    fn click(genie: &mut Genie, words: &str) {
        let mut ui = simulator(genie.view());
        ui.click(words).unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        for message in messages {
            let _ = genie.update(message);
        }
    }

    #[test]
    fn the_settings_window_shows_one_section_at_a_time() {
        let mut genie = opened();
        for text in ["Look", "Start and files", "Web services", "UI scale"] {
            assert!(shows(&genie, text), "{text}");
        }
        assert!(!shows(&genie, "gnomAD"));
        click(&mut genie, "Web services");
        assert!(shows(&genie, "gnomAD") && !shows(&genie, "UI scale"));
        let _ = genie.update(Message::ToggleSettings);
        assert!(!shows(&genie, "gnomAD"));
        let _ = genie.update(Message::ToggleSettings);
        assert!(shows(&genie, "gnomAD"), "genie keeps the section");
        let _ = genie.update(Message::Command(Command::Dismiss));
        assert!(!shows(&genie, "gnomAD"));
    }

    #[test]
    fn settings_apply_at_once() {
        let mut genie = opened();
        click(&mut genie, "Dark");
        click(&mut genie, "Comfortable");
        click(&mut genie, "+");
        assert_eq!(genie.settings.appearance, Appearance::Dark);
        assert_eq!(genie.settings.density, Density::Comfortable);
        assert_eq!(genie.settings.scale, 110);
        assert!((genie.scale_factor() - 1.1).abs() < 1e-6);
        assert!(shows(&genie, "UI scale"), "the window stays open");
    }

    #[test]
    fn a_search_shows_the_settings_of_all_sections() {
        let mut genie = opened();
        ask(&mut genie, Preferring::Query("the of".to_owned()));
        assert!(shows(&genie, "Theme") && shows(&genie, "Cache"));
        ask(&mut genie, Preferring::Query("gtex".to_owned()));
        assert!(shows(&genie, "GTEx") && !shows(&genie, "Theme"));
        ask(&mut genie, Preferring::Query("zebra".to_owned()));
        assert!(shows(&genie, "Nothing found"));
        ask(&mut genie, Preferring::Show(Group::Look));
        assert!(shows(&genie, "Theme") && !shows(&genie, "GTEx"));
    }

    /// The cache goes to a folder of genie in the picked folder. Undo brings the old one back.
    #[test]
    fn the_cache_moves_to_a_picked_folder() {
        let scratch = Scratch::new("pick-cache");
        let file = scratch.file("notes.txt", "");
        let folder = file.parent().unwrap().to_owned();
        let mut genie = opened();
        let first = genie.cache.clone();
        genie.cache_size = Some(5 << 20);
        ask(&mut genie, Preferring::Show(Group::Files));
        assert!(shows(&genie, "5.0 MB"));
        ask(&mut genie, Preferring::FolderPicked(None));
        assert_eq!(genie.cache, first);
        ask(&mut genie, Preferring::FolderPicked(Some(folder.clone())));
        let cache = folder.join("genie");
        assert_eq!(genie.cache, Some(cache.clone()));
        assert!(cache.is_dir() && genie.cache_size.is_none());
        assert!(shows(&genie, &cache.display().to_string()));
        let note = "genie uses this folder now. The old folder keeps its files.";
        assert!(shows(&genie, note));
        ask(&mut genie, Preferring::FolderPicked(Some(file.clone())));
        assert_eq!(genie.cache, Some(cache), "a file is not a folder");
        let before = genie.preferences.note.take().unwrap();
        assert!(before.undo.is_none() && before.text.contains("notes.txt"));
        ask(&mut genie, Preferring::Reset("cache-folder"));
        assert_eq!(genie.cache, first);
    }

    #[test]
    fn a_typed_number_counts_when_it_is_in_its_range() {
        let mut genie = opened();
        let draft = |text: &str| Preferring::Draft("scale", text.to_owned());
        ask(&mut genie, draft("1"));
        assert_eq!(genie.settings.scale, 100);
        assert!(shows(&genie, "Type a number from 70 to 200."));
        ask(&mut genie, draft("125"));
        assert_eq!(genie.settings.scale, 125);
        assert!(!shows(&genie, "Type a number from 70 to 200."));
        ask(&mut genie, draft("1250"));
        ask(&mut genie, Preferring::Done);
        assert_eq!(genie.settings.scale, 125);
        assert!(shows(&genie, "The size of everything in the window."));
    }

    #[test]
    fn own_colors_of_the_bases_show_at_once() {
        let mut genie = opened();
        assert!(!shows(&genie, "Color of A"));
        click(&mut genie, "Your own");
        assert!(shows(&genie, "Color of A") && shows(&genie, "Color of N"));
        let draft = |text: &str| Preferring::Draft("base-a", text.to_owned());
        ask(&mut genie, draft("FF00"));
        assert!(shows(&genie, "Type six hex digits."));
        let green = |genie: &Genie| crate::theme::look(&genie.theme()).1.bases[0].to_rgb8();
        assert_eq!(green(&genie), [0x00, 0x9E, 0x73]);
        ask(&mut genie, draft("FF00aa"));
        assert!(!shows(&genie, "Type six hex digits."));
        assert_eq!(green(&genie), [0xFF, 0x00, 0xAA]);
        click(&mut genie, "IGV");
        assert!(!shows(&genie, "Color of A"));
        assert_eq!(green(&genie), [0x00, 0x96, 0x00]);
        click(&mut genie, "Dark");
        assert_eq!(green(&genie), [0x00, 0xB4, 0x00]);
    }

    #[test]
    fn only_changed_settings_have_a_reset() {
        let mut genie = opened();
        assert!(!has(&genie, "reset-scale") && !shows(&genie, "Reset this section"));
        ask(&mut genie, Preferring::Set("scale", "150".to_owned()));
        ask(&mut genie, Preferring::Set("theme", "dark".to_owned()));
        assert!(has(&genie, "reset-scale") && has(&genie, "reset-theme"));
        ask(&mut genie, Preferring::Reset("scale"));
        assert_eq!(genie.settings.scale, 100);
        assert_eq!(genie.settings.appearance, Appearance::Dark);
        assert!(!has(&genie, "reset-scale"));
    }

    #[test]
    fn a_reset_of_a_section_has_an_undo() {
        let mut genie = opened();
        ask(&mut genie, Preferring::Set("scale", "150".to_owned()));
        ask(&mut genie, Preferring::Set("port", "off".to_owned()));
        click(&mut genie, "Reset this section");
        assert_eq!(genie.settings.scale, 100);
        assert!(!genie.settings.port, "the other sections stay");
        assert!(shows(
            &genie,
            "The section Look has its first values again."
        ));
        click(&mut genie, "Undo");
        assert_eq!(genie.settings.scale, 150);
        assert!(!shows(&genie, "Undo"));
    }

    #[test]
    fn an_import_names_what_it_took_and_has_an_undo() {
        let scratch = Scratch::new("import-settings");
        let file = |name: &str, text: &str| scratch.file(name, text);
        let mut genie = opened();
        let import = |path| Preferring::ImportPicked(Some(path));
        let lab = file("lab.ini", "[settings]\nscale = 90\ngnomad = on\n");
        ask(&mut genie, import(lab.clone()));
        assert!(genie.settings.gnomad && genie.settings.scale == 90);
        let note = "Took UI scale and gnomAD from lab.ini. gnomAD is on now.";
        assert!(shows(&genie, note), "{:?}", genie.preferences.note);
        ask(&mut genie, import(lab));
        assert!(shows(&genie, "lab.ini has the settings that you use now."));
        ask(&mut genie, import(file("genes.ini", "chr1 1 2\n")));
        assert_eq!(genie.settings.scale, 90);
        let note = genie.preferences.note.clone().unwrap();
        assert!(note.text.starts_with("genie cannot use genes.ini."));
        assert_eq!(note.undo, None);
        let light = file("light.ini", "[settings]\ntheme = light\n");
        ask(&mut genie, import(light));
        click(&mut genie, "Undo");
        assert_eq!(genie.settings.appearance, Appearance::System);
    }

    #[test]
    fn an_export_reads_back() {
        let scratch = Scratch::new("export-window");
        let path = scratch.file("mine.ini", "");
        let mut genie = opened();
        ask(&mut genie, Preferring::Set("scale", "120".to_owned()));
        ask(&mut genie, Preferring::ExportPicked(Some(path.clone())));
        assert!(shows(&genie, "Saved the settings in mine.ini."));
        let text = std::fs::read_to_string(path).unwrap();
        assert_eq!(Settings::parse(&text), genie.settings);
    }

    /// Pushes the keys of a text.
    fn push(genie: &mut Genie, keys: &str) {
        let _ = genie.update(Message::Pressed(Press::read(keys)));
    }

    /// Clicks on the element with an ID and sends the messages to genie.
    fn click_on(genie: &mut Genie, id: &str) {
        let mut ui = simulator(genie.view());
        let id = iced::widget::Id::from(id.to_owned());
        ui.click(selector::id(id)).unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        for message in messages {
            let _ = genie.update(message);
        }
    }

    /// A genie with the keys in its settings window.
    fn at_keys() -> Genie {
        let mut genie = opened();
        ask(&mut genie, Preferring::Show(Group::Keys));
        genie
    }

    fn keys_of(genie: &Genie, key: &str) -> String {
        genie.settings.keys.value(key)
    }

    #[test]
    fn a_click_on_keys_waits_for_new_keys() {
        let mut genie = at_keys();
        assert!(shows(&genie, "Move and zoom") && shows(&genie, "Page left"));
        assert!(!shows(&genie, "Remove"));
        click_on(&mut genie, "key-left-0");
        assert!(shows(&genie, "Push the keys…") && shows(&genie, "Remove"));
        assert!(shows(&genie, "Push the new keys, or Escape to stop."));
        push(&mut genie, "Ctrl+H");
        assert_eq!(keys_of(&genie, "key-left"), "Ctrl+H");
        assert!(!shows(&genie, "Push the keys…") && genie.preferences.note.is_none());
        assert!(has(&genie, "reset-key-left"));
        click_on(&mut genie, "key-left-add");
        assert!(shows(&genie, "Push the keys…") && !shows(&genie, "Remove"));
        push(&mut genie, "H");
        assert_eq!(keys_of(&genie, "key-left"), "Ctrl+H H");
        click_on(&mut genie, "key-left-0");
        click(&mut genie, "Remove");
        assert_eq!(keys_of(&genie, "key-left"), "H");
        ask(&mut genie, Preferring::Reset("key-left"));
        assert_eq!(keys_of(&genie, "key-left"), "Left");
    }

    #[test]
    fn keys_of_another_command_go_to_the_new_one_with_an_undo() {
        let mut genie = at_keys();
        ask(&mut genie, Preferring::Wait(Some(("key-left", 1))));
        push(&mut genie, "Ctrl+F");
        assert_eq!(keys_of(&genie, "key-left"), "Left Ctrl+F");
        assert_eq!(keys_of(&genie, "key-next"), "");
        assert!(shows(
            &genie,
            "These keys were for \"Next feature\" before."
        ));
        let undo = genie.preferences.note.clone().and_then(|note| note.undo);
        let _ = genie.update(undo.unwrap());
        assert_eq!(keys_of(&genie, "key-left"), "Left");
        assert_eq!(keys_of(&genie, "key-next"), "Ctrl+F");
        // A reset can take keys back too.
        ask(&mut genie, Preferring::Set("key-left", "Ctrl+F".to_owned()));
        ask(&mut genie, Preferring::Reset("key-next"));
        assert_eq!(keys_of(&genie, "key-left"), "");
        assert!(shows(&genie, "These keys were for \"Move left\" before."));
        ask(&mut genie, Preferring::ResetGroup(Group::Keys));
        assert_eq!(genie.settings, Settings::default());
    }

    #[test]
    fn some_keys_cannot_run_a_command() {
        let mut genie = at_keys();
        ask(&mut genie, Preferring::Wait(Some(("key-left", 0))));
        push(&mut genie, "Up");
        let words = "Lists and text fields use Up. Push other keys, or Escape to stop.";
        assert!(shows(&genie, words), "{:?}", genie.preferences.note);
        let escape = iced::keyboard::key::Named::Escape;
        let mut ui = simulator(genie.view());
        let _ = ui.tap_key(escape);
        let messages: Vec<Message> = ui.into_messages().collect();
        assert_eq!(messages, [Message::Preferences(Preferring::Wait(None))]);
        for message in messages {
            let _ = genie.update(message);
        }
        assert!(!shows(&genie, "Push the keys…") && shows(&genie, "Page left"));
        assert_eq!(genie.settings, Settings::default());
        let mut ui = simulator(genie.view());
        let _ = ui.tap_key(escape);
        assert_eq!(
            ui.into_messages().collect::<Vec<_>>(),
            [Message::MenuDismissed]
        );
    }

    /// The keys that a command just got can still be down. They then do nothing until somebody
    /// pushes them again.
    #[test]
    fn new_keys_run_their_command_at_the_next_push() {
        let mut genie = at_keys();
        ask(&mut genie, Preferring::Wait(Some(("key-theme", 0))));
        push(&mut genie, "F9");
        let mut held = Press::read("F9");
        held.repeat = true;
        let _ = genie.update(Message::Pressed(held.clone()));
        assert_eq!(genie.settings.appearance, Appearance::System);
        push(&mut genie, "F9");
        assert_eq!(genie.settings.appearance, Appearance::Light);
        let _ = genie.update(Message::MenuDismissed);
        let _ = genie.update(Message::Pressed(held));
        assert_eq!(genie.settings.appearance, Appearance::Dark);
        // Other work in the window ends the wait, and a closed window takes no keys.
        let _ = genie.update(Message::ToggleSettings);
        ask(&mut genie, Preferring::Wait(Some(("key-theme", 0))));
        ask(&mut genie, Preferring::Query("theme".to_owned()));
        assert_eq!(genie.preferences.waiting, None);
        ask(&mut genie, Preferring::Wait(Some(("key-theme", 0))));
        let _ = genie.update(Message::MenuDismissed);
        push(&mut genie, "F8");
        assert_eq!(keys_of(&genie, "key-theme"), "F9");
    }

    #[test]
    fn keys_can_turn_switches_on_and_off() {
        let mut genie = Genie::default();
        assert!(genie.settings.set("key-grid", "G"));
        for grid in [true, false] {
            push(&mut genie, "G");
            assert_eq!(genie.settings.show.grid, grid);
        }
        assert!(!genie.settings.show.center);
    }

    #[test]
    fn a_section_with_two_kinds_of_settings_has_headings() {
        let mut genie = opened();
        assert!(!shows(&genie, "All tracks") && !shows(&genie, "New tracks"));
        ask(&mut genie, Preferring::Show(Group::Reads));
        assert!(shows(&genie, "All tracks") && shows(&genie, "New tracks"));
        ask(&mut genie, Preferring::Show(Group::Genes));
        assert!(!shows(&genie, "All tracks") && !shows(&genie, "New tracks"));
    }

    #[test]
    fn the_window_fits_in_a_small_window_of_genie() {
        for size in [Size::new(720.0, 480.0), Size::new(360.0, 240.0)] {
            let mut genie = opened();
            let _ = genie.update(Message::WindowResized(size));
            let mut ui =
                iced_test::Simulator::with_size(iced::Settings::default(), size, genie.view());
            let found = ui.find(selector::id("settings-window")).unwrap().bounds();
            assert!(found.x >= 0.0 && found.x + found.width <= size.width);
            assert!(found.y >= 0.0 && found.y + found.height <= size.height);
        }
    }

    #[test]
    fn labels_make_a_part_of_a_sentence() {
        let labels = ["Theme", "Tips", "GTEx", "Motion"].map(str::to_owned);
        assert_eq!(named(&labels[..1]), "Theme");
        assert_eq!(named(&labels[..2]), "Theme and Tips");
        assert_eq!(named(&labels[..3]), "Theme, Tips and GTEx");
        assert_eq!(named(&labels), "4 settings");
    }
}
