use std::borrow::Cow;
use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Mutex, PoisonError};

use genie_core::Counting;
use genie_core::codon::Code;
use genie_formats::http::AT_ONCE;
use genie_formats::ini::{self, Document, Section};
use genie_render::card::HOVER_FIELDS;
use genie_render::palette::LIGHT_DATA;
use genie_render::scene::Hue;

use crate::paths;
use crate::shortcuts::Keys;
use crate::theme::{Appearance, Bases, Colors};

pub mod drawing;
pub mod profiles;
pub mod rows;
pub mod starts;
pub mod window;

use rows::{Group, Kind, ROWS, Row};
use starts::Starts;

pub const FILE: &str = "settings.ini";
/// The copy of a settings file with lines that genie cannot read.
pub const OLD: &str = "settings-old.ini";
pub const SECTION: &str = "settings";
/// The first line of a file of exported settings.
const HEADING: &str = "# The settings of genie. To use them, open the settings and click Import.";
const NO_SETTINGS: &str = "The file has no settings of genie.";
const KILO: u64 = 1 << 10;
const MEGA: u64 = 1 << 20;
const GIGA: u64 = 1 << 30;

/// What the settings window shows about the cache.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Store {
    pub folder: Option<PathBuf>,
    pub size: Option<u64>,
    pub can_clear: bool,
    /// False while genie writes files in the folder.
    pub can_move: bool,
}

pub fn size_text(bytes: u64) -> String {
    let decimal = |unit: u64, name: &str| {
        let value = bytes as f64 / unit as f64;
        if value < 10.0 {
            format!("{value:.1} {name}")
        } else {
            format!("{value:.0} {name}")
        }
    };
    match bytes {
        _ if bytes >= GIGA => decimal(GIGA, "GB"),
        _ if bytes >= MEGA => decimal(MEGA, "MB"),
        _ => format!("{} KB", bytes.div_ceil(KILO)),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Density {
    #[default]
    Compact,
    Comfortable,
}

impl Density {
    pub fn padding(self) -> f32 {
        match self {
            Self::Compact => 2.0,
            Self::Comfortable => 6.0,
        }
    }
}

/// Which colors the bases have.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Scheme {
    #[default]
    Safe,
    Igv,
    Own,
}

/// A color with red, green and blue parts.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Rgb(pub [u8; 3]);

impl Rgb {
    /// The color of six hex digits, which can have a number sign before them.
    pub fn read(text: &str) -> Option<Self> {
        let text = text.trim();
        let digits = text.strip_prefix('#').unwrap_or(text);
        if digits.len() != 6 || !digits.bytes().all(|byte| byte.is_ascii_hexdigit()) {
            return None;
        }
        let [_, parts @ ..] = u32::from_str_radix(digits, 16).ok()?.to_be_bytes();
        Some(Self(parts))
    }
}

/// The colors that the settings change.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ColorSettings {
    /// The hue of the accent, or nothing for gray.
    pub accent: Option<Hue>,
    pub scheme: Scheme,
    /// The own colors of A, C, G, T and N.
    pub own: [Rgb; 5],
}

impl Default for ColorSettings {
    fn default() -> Self {
        Self {
            accent: None,
            scheme: Scheme::Safe,
            own: LIGHT_DATA.bases.map(|color| Rgb(color.to_rgb8())),
        }
    }
}

impl ColorSettings {
    /// The changes of the colors of a theme.
    pub fn theme(&self) -> Colors {
        Colors {
            accent: self.accent,
            bases: match self.scheme {
                Scheme::Safe => Bases::Safe,
                Scheme::Igv => Bases::Igv,
                Scheme::Own => Bases::Own(self.own.map(|Rgb(parts)| parts)),
            },
        }
    }
}

/// Where the names of the tracks show.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum NamePlace {
    /// On the lanes, over the data.
    #[default]
    Lanes,
    /// In a column at the left of the data.
    Left,
    Hidden,
}

/// The settings of the names of the tracks and of the text on the tracks, in pixels.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct LabelSettings {
    /// The size of the names of tracks and features, and of the ranges of values.
    pub size: u16,
    /// The size of the positions on the ruler.
    pub ruler: u16,
    pub names: NamePlace,
    /// The width of the column of the names.
    pub column: u16,
}

impl Default for LabelSettings {
    fn default() -> Self {
        Self {
            size: 10,
            ruler: 11,
            names: NamePlace::Lanes,
            column: 120,
        }
    }
}

/// The settings of what shows around the tracks, over them and under the pointer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[allow(clippy::struct_excessive_bools)]
pub struct ShowSettings {
    /// The strip with the whole chromosome and its bands.
    pub band: bool,
    pub ruler: bool,
    /// Lines through the tracks at the positions of the ruler.
    pub grid: bool,
    /// A line through the tracks at the middle of the view.
    pub center: bool,
    /// The line over the tracks with the main mouse actions.
    pub tips: bool,
    /// The cards of what is under the pointer. A click opens a card in both cases.
    pub cards: bool,
    /// The time that the pointer stays on something before its card shows, in ms.
    pub delay: u16,
    /// The number of fields in a card under the pointer.
    pub fields: u16,
    pub counting: Counting,
    /// The genetic code of the mitochondrial chromosome.
    pub mitochondria: Code,
}

impl Default for ShowSettings {
    fn default() -> Self {
        Self {
            band: true,
            ruler: true,
            grid: false,
            center: false,
            tips: true,
            cards: true,
            delay: 0,
            fields: HOVER_FIELDS as u16,
            counting: Counting::One,
            mitochondria: Code::Vertebrate,
        }
    }
}

/// What the wheel does on the tracks.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Wheel {
    #[default]
    Scroll,
    Zoom,
}

/// What a drag does on the tracks.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Drag {
    #[default]
    Move,
    /// Selects a range, as a drag on the ruler does.
    Select,
}

/// The settings of the mouse on the tracks. With Ctrl or Cmd, the wheel and a drag do the other
/// of their two actions.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MouseSettings {
    pub wheel: Wheel,
    pub drag: Drag,
    /// The speed of the zoom with the wheel, in percent.
    pub speed: u16,
}

impl Default for MouseSettings {
    fn default() -> Self {
        Self {
            wheel: Wheel::Scroll,
            drag: Drag::Move,
            speed: 100,
        }
    }
}

/// What genie opens when it starts without a file.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Start {
    /// The start view with the genomes and the recent files.
    #[default]
    View,
    /// The session that was open when genie closed.
    Session,
    Genome,
}

/// The settings of the start, the cache and the files on the web.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FileSettings {
    pub start: Start,
    /// The ID of the genome that opens at the start.
    pub genome: &'static str,
    /// The folder that somebody picked for the cache.
    pub folder: Option<PathBuf>,
    /// The most GB of indexes and copies in the cache, or 0 for no limit.
    pub limit: u16,
    /// The most requests that genie has in work with one server at one time.
    pub requests: u16,
}

impl Default for FileSettings {
    fn default() -> Self {
        Self {
            start: Start::View,
            genome: "hg38",
            folder: None,
            limit: 0,
            requests: AT_ONCE as u16,
        }
    }
}

impl FileSettings {
    /// The folder of the cache. While the folder that somebody picked is not there, as on a
    /// drive that is away, this is the cache folder of the system.
    pub fn cache(&self) -> Option<PathBuf> {
        match &self.folder {
            Some(folder) if !self.is_away() => Some(in_folder(folder)),
            _ => paths::cache_dir(),
        }
    }

    /// True when the folder that somebody picked for the cache is not there.
    pub fn is_away(&self) -> bool {
        self.folder.as_ref().is_some_and(|folder| !folder.is_dir())
    }

    /// The most bytes of indexes and copies in the cache, or nothing for no limit.
    pub fn most(&self) -> Option<u64> {
        (self.limit > 0).then(|| u64::from(self.limit) * GIGA)
    }
}

/// The cache in a folder that somebody picked. It is a folder of genie in it, so that the other
/// files of the folder stay apart. A folder with the name of genie is the cache itself.
pub fn in_folder(folder: &Path) -> PathBuf {
    let is_own = folder
        .file_name()
        .is_some_and(|name| name.eq_ignore_ascii_case(paths::APP));
    if is_own {
        folder.to_owned()
    } else {
        folder.join(paths::APP)
    }
}

/// The settings of the reads of all tracks. Heights are in pixels.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ReadSettings {
    /// The widest view that loads reads, in kb.
    pub span: u16,
    /// The height of the coverage.
    pub coverage: u16,
    /// The least share of other bases that colors a place of the coverage, in percent.
    pub share: u16,
    /// The height of an expanded row.
    pub row: u16,
    /// The height of a squished row.
    pub squished: u16,
    /// The length of the shortest insertions and deletions that show.
    pub indel: u16,
}

impl Default for ReadSettings {
    fn default() -> Self {
        Self {
            span: 30,
            coverage: 36,
            share: 20,
            row: 10,
            squished: 3,
            indel: 1,
        }
    }
}

/// The settings of genie. Each field has a row in [`rows::ROWS`].
#[derive(Debug, Clone, PartialEq, Eq)]
#[allow(clippy::struct_excessive_bools)]
pub struct Settings {
    pub scale: u16,
    pub density: Density,
    pub motion: bool,
    pub appearance: Appearance,
    pub colors: ColorSettings,
    pub labels: LabelSettings,
    pub show: ShowSettings,
    pub mouse: MouseSettings,
    /// The keys of the commands.
    pub keys: Keys,
    pub files: FileSettings,
    pub port: bool,
    pub reads: ReadSettings,
    /// True when an open card asks gnomAD for the frequencies of its variant or the constraint
    /// of its gene. It sends the place and the alleles of the variant, or the name of the gene,
    /// so it is off at first.
    pub gnomad: bool,
    /// True when the open card of a variant reads its AlphaMissense score from UCSC. The server
    /// sees the place of the variant, so it is off at first.
    pub missense: bool,
    /// True when the open card of a gene asks GTEx for its expression. It sends the name of the
    /// gene, so it is off at first.
    pub gtex: bool,
    /// True when genie asks GitHub for a newer release at the start.
    pub updates: bool,
    /// How new tracks start.
    pub starts: Starts,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            scale: 100,
            density: Density::Compact,
            motion: true,
            appearance: Appearance::System,
            colors: ColorSettings::default(),
            labels: LabelSettings::default(),
            show: ShowSettings::default(),
            mouse: MouseSettings::default(),
            keys: Keys::default(),
            files: FileSettings::default(),
            port: true,
            reads: ReadSettings::default(),
            gnomad: false,
            missense: false,
            gtex: false,
            updates: true,
            starts: Starts::default(),
        }
    }
}

impl Settings {
    /// The settings of a text. A setting that the text does not have, or with a bad value, gets
    /// its default.
    pub fn parse(text: &str) -> Self {
        let mut settings = Self::default();
        settings.take(&ini::read(text).0);
        settings
    }

    /// Takes the values of a document. The settings that it does not have stay as they are.
    fn take(&mut self, document: &Document) {
        // genie 0.3 had the check for updates in the section of the updates.
        if let Some(check) = document
            .section("updates")
            .and_then(|section| section.value("check"))
        {
            self.set("updates", check);
        }
        for (key, value) in document
            .section(SECTION)
            .iter()
            .flat_map(|section| &section.entries)
        {
            self.set(key, value);
        }
        self.starts.take(document);
    }

    /// Gives a setting a value. Returns false for an unknown setting or a bad value.
    pub fn set(&mut self, key: &str, value: &str) -> bool {
        rows::find(key).is_some_and(|row| row.set(self, value))
    }

    /// Gives a setting the value of a new genie.
    pub fn reset(&mut self, key: &str) {
        if let Some(row) = rows::find(key) {
            let value = row.value(&Self::default());
            row.set(self, &value);
        }
    }

    pub fn reset_group(&mut self, group: Group) {
        for row in group.rows() {
            self.reset(row.key);
        }
    }

    /// The sections of the settings file that have the settings. The cache folder belongs to one
    /// computer, so only the file of this computer has it.
    fn sections(&self, is_here: bool) -> Vec<Section> {
        let entries = ROWS
            .iter()
            .filter(|row| row.has_value() && row.entry.is_none())
            .filter(|row| is_here || row.kind != Kind::Folder)
            .map(|row| (row.key.to_owned(), row.value(self)));
        let settings = Section {
            name: SECTION.to_owned(),
            entries: entries.collect(),
        };
        std::iter::once(settings)
            .chain(self.starts.sections())
            .collect()
    }

    /// The text of a file with all settings. It has no recent files, no hubs, no cache folder
    /// and no keys of web services.
    pub fn export(&self) -> String {
        let document = Document {
            sections: self.sections(false),
        };
        format!("{HEADING}\n\n{}", ini::write(&document))
    }

    /// Takes the settings of a file. Gives the names of the settings that changed.
    pub fn import(&mut self, text: &str) -> Result<Vec<String>, String> {
        let document = ini::parse(text).map_err(|error| error.to_string())?;
        if document.section(SECTION).is_none() && !Starts::is_in(&document) {
            return Err(NO_SETTINGS.to_owned());
        }
        let before = self.clone();
        self.take(&document);
        // The cache folder of a file can be a folder of another computer.
        self.files.folder.clone_from(&before.files.folder);
        Ok(ROWS
            .iter()
            .filter(|row| row.value(self) != row.value(&before))
            .map(Row::name)
            .collect())
    }

    pub fn load(folder: &Path) -> Self {
        Self::parse(&text(folder))
    }

    pub fn save(&self, folder: &Path) -> io::Result<()> {
        store_all(folder, self.sections(true))
    }
}

/// The order of the saves of the settings. The saves run on other threads, so an older one can
/// come after a newer one. It then does nothing.
#[derive(Debug, Default)]
pub struct Saves {
    next: AtomicU64,
    newest: Mutex<u64>,
}

impl Saves {
    /// The number of the next save.
    pub fn turn(&self) -> u64 {
        self.next.fetch_add(1, Ordering::Relaxed)
    }

    /// Runs a save, when no save with a later number is done.
    pub fn save(&self, turn: u64, save: impl FnOnce() -> io::Result<()>) -> io::Result<()> {
        let mut newest = self.newest.lock().unwrap_or_else(PoisonError::into_inner);
        if turn < *newest {
            return Ok(());
        }
        *newest = turn;
        save()
    }
}

pub fn store(folder: &Path, section: Section) -> io::Result<()> {
    store_all(folder, vec![section])
}

/// The text of the settings file of a folder, or an empty text without a file. Bytes that are not
/// text do not stop the rest of the file.
pub fn text(folder: &Path) -> String {
    let bytes = fs::read(folder.join(FILE)).unwrap_or_default();
    String::from_utf8_lossy(&bytes).into_owned()
}

/// The sections of a settings file, and whether they have all of its lines.
fn stored(path: &Path) -> io::Result<(Document, bool)> {
    let bytes = match fs::read(path) {
        Ok(bytes) => bytes,
        Err(error) if error.kind() == io::ErrorKind::NotFound => {
            return Ok((Document::default(), true));
        }
        Err(error) => return Err(error),
    };
    let text = String::from_utf8_lossy(&bytes);
    let (document, lost) = ini::read(&text);
    Ok((document, lost == 0 && matches!(text, Cow::Borrowed(_))))
}

/// The words about a settings file that genie cannot read, or can read only in part.
pub fn damage(folder: &Path) -> Option<String> {
    match stored(&folder.join(FILE)) {
        Ok((_, true)) => None,
        Ok((_, false)) => Some(format!(
            "genie left out the damaged lines of {FILE}. A copy of the file stays as {OLD}."
        )),
        Err(error) => Some(format!("genie cannot read its settings. {error}")),
    }
}

/// Puts sections in the settings file. The other sections of the file stay as they are. A file
/// with lines that genie cannot read gets a copy first. A file that genie cannot read at all stays,
/// and nothing is saved.
fn store_all(folder: &Path, sections: Vec<Section>) -> io::Result<()> {
    static LOCK: Mutex<()> = Mutex::new(());
    let _guard = LOCK.lock().unwrap_or_else(PoisonError::into_inner);
    fs::create_dir_all(folder)?;
    let path = folder.join(FILE);
    let (mut document, is_whole) = stored(&path)?;
    if !is_whole {
        fs::copy(&path, folder.join(OLD))?;
    }
    document
        .sections
        .retain(|known| sections.iter().all(|section| section.name != known.name));
    document.sections.extend(sections);
    crate::paths::replace(&path, &ini::write(&document))
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use genie_core::Counting;
    use genie_core::codon::Code;
    use genie_formats::ini;

    use super::rows::Group;
    use super::starts::{Starts, TrackKind};
    use super::{
        ColorSettings, Density, Drag, FILE, FileSettings, LabelSettings, MouseSettings,
        NO_SETTINGS, NamePlace, OLD, ReadSettings, Rgb, Saves, Scheme, Settings, ShowSettings,
        Start, Wheel, damage, size_text, store,
    };
    use crate::paths;
    use crate::recent::Recent;
    use crate::scratch::Scratch;
    use crate::shortcuts::Keys;
    use crate::theme::{Appearance, Bases};
    use genie_render::scene::Hue;

    fn changed() -> Settings {
        Settings {
            scale: 125,
            density: Density::Comfortable,
            motion: false,
            appearance: Appearance::Dark,
            colors: ColorSettings {
                accent: Some(Hue::Purple),
                scheme: Scheme::Own,
                own: [1, 2, 3, 4, 250].map(|part| Rgb([part, 0, 10 * (part % 20)])),
            },
            labels: LabelSettings {
                size: 14,
                ruler: 12,
                names: NamePlace::Left,
                column: 200,
            },
            show: ShowSettings {
                band: false,
                ruler: false,
                grid: true,
                center: true,
                tips: false,
                cards: false,
                delay: 400,
                fields: 12,
                counting: Counting::Zero,
                mitochondria: Code::Yeast,
            },
            mouse: MouseSettings {
                wheel: Wheel::Zoom,
                drag: Drag::Select,
                speed: 150,
            },
            keys: keys(),
            files: FileSettings {
                start: Start::Genome,
                genome: "sacCer3",
                folder: None,
                limit: 20,
                requests: 8,
            },
            port: false,
            reads: ReadSettings {
                span: 100,
                coverage: 50,
                share: 10,
                row: 14,
                squished: 4,
                indel: 5,
            },
            gnomad: true,
            missense: true,
            gtex: true,
            updates: false,
            starts: starts(),
        }
    }

    fn starts() -> Starts {
        let mut starts = Starts::default();
        starts.set(TrackKind::Genes, "color", Some("green"));
        starts.set(TrackKind::Reads, "sashimi", Some("on"));
        starts
    }

    /// Keys that open a file now and did something else before.
    fn keys() -> Keys {
        let mut keys = Keys::default();
        assert!(keys.set("key-open", "Ctrl+F F9") && keys.set("key-help", ""));
        keys
    }

    #[test]
    fn settings_read_back_what_they_write() {
        assert_eq!(Settings::parse(&changed().export()), changed());
        assert!(Settings::default().port);
        assert!(Settings::default().show.tips);
        assert!(
            !Settings::default().gnomad
                && !Settings::default().missense
                && !Settings::default().gtex,
            "the web services wait until they are turned on"
        );
    }

    /// A file of an older genie has no keys for a newer command, and its keys can be the first
    /// keys of that command.
    #[test]
    fn keys_of_a_file_belong_to_one_command() {
        let settings = Settings::parse("[settings]\nkey-copy = F1 Ctrl+C\n");
        assert_eq!(settings.keys.value("key-copy"), "F1 Ctrl+C");
        assert_eq!(settings.keys.value("key-help"), "");
        let twice = Settings::parse("[settings]\nkey-copy = F9\nkey-undo = F9\n");
        assert_eq!(twice.keys.value("key-copy"), "");
        assert_eq!(twice.keys.value("key-undo"), "F9");
    }

    #[test]
    fn the_own_colors_of_the_bases_wait_for_their_choice() {
        let mut settings = Settings::default();
        assert!(settings.set("base-c", "#0a0B0c"));
        assert_eq!(settings.colors.theme().bases, Bases::Safe);
        assert!(settings.set("bases", "own"));
        let Bases::Own(own) = settings.colors.theme().bases else {
            panic!("no own colors");
        };
        assert_eq!(own[..2], [[0x00, 0x9E, 0x73], [0x0A, 0x0B, 0x0C]]);
        for wrong in ["", "#", "12345", "1234567", "12345g", "+12345", "blue"] {
            assert!(!settings.set("base-c", wrong), "{wrong}");
        }
    }

    #[test]
    fn missing_or_bad_values_fall_back() {
        assert_eq!(Settings::parse("not ini"), Settings::default());
        let settings = Settings::parse("[settings]\nscale = 300\ntheme = pink\nzebra = 1\n");
        assert_eq!(settings, Settings::default());
    }

    #[test]
    fn the_update_switch_of_genie_0_3_stays_off() {
        let old = "[settings]\nscale = 110\n\n[updates]\ncheck = off\nchecked = 12\n";
        let settings = Settings::parse(old);
        assert!(!settings.updates);
        assert_eq!(settings.scale, 110);
        let newer = format!("{old}\n[settings]\nupdates = on\n");
        assert!(!Settings::parse(&newer).updates, "the first section counts");
        let on = "[updates]\ncheck = off\n[settings]\nupdates = on\n";
        assert!(Settings::parse(on).updates);
    }

    #[test]
    fn a_reset_brings_back_one_setting_or_a_section() {
        let mut settings = changed();
        settings.reset("scale");
        assert_eq!(
            settings,
            Settings {
                scale: 100,
                ..changed()
            }
        );
        settings.reset_group(Group::Web);
        assert!(settings.port && settings.updates && !settings.gnomad);
        assert!(!settings.show.tips, "the other sections stay");
        assert_eq!(settings.starts, starts());
        for group in Group::ALL {
            settings.reset_group(group);
        }
        assert_eq!(settings, Settings::default());
    }

    #[test]
    fn an_import_takes_the_settings_of_the_file_and_leaves_the_rest() {
        let mut settings = changed();
        let text = "[settings]\nscale = 90\ntheme = dark\ntips = on\n";
        let names = |list: &[&str]| Ok(list.iter().map(|name| (*name).to_owned()).collect());
        assert_eq!(settings.import(text), names(&["UI scale", "Tips"]));
        let mut wanted = changed();
        (wanted.scale, wanted.show.tips) = (90, true);
        assert_eq!(settings, wanted);
        assert_eq!(settings.import(text), Ok(Vec::new()));
        for bad in ["[recent]\nfile = /data/a.fa\n", "", "chr1 1 2\n"] {
            assert!(settings.import(bad).is_err(), "{bad}");
        }
        assert_eq!(settings.import(""), Err(NO_SETTINGS.to_owned()));
        assert_eq!(settings, wanted);
        let tracks = "[new genes]\ncolor = purple\n[new reads]\n";
        let wanted = names(&["Other settings (Reads)", "Color (Genes)"]);
        assert_eq!(settings.import(tracks), wanted);
        assert_eq!(
            settings.starts.value(TrackKind::Genes, "color"),
            Some("purple")
        );
        assert_eq!(settings.starts.value(TrackKind::Reads, "sashimi"), None);
    }

    /// A folder that somebody picked gets a folder of genie. On a drive that is away, genie uses
    /// its first folder. An export and an import leave the folder out.
    #[test]
    fn the_cache_can_be_in_a_folder_of_your_own() {
        let scratch = Scratch::new("cache-folder");
        let folder = scratch.file("unused", "").parent().unwrap().to_owned();
        let mut settings = Settings::default();
        assert_eq!(settings.files.cache(), paths::cache_dir());
        assert!(!settings.set("cache-folder", "some/folder"));
        assert!(settings.set("cache-folder", folder.to_str().unwrap()));
        let cache = folder.join("genie");
        assert_eq!(settings.files.cache(), Some(cache.clone()));
        std::fs::create_dir(&cache).unwrap();
        assert!(settings.set("cache-folder", cache.to_str().unwrap()));
        assert_eq!(settings.files.cache(), Some(cache.clone()));
        settings.save(&folder).unwrap();
        assert_eq!(Settings::load(&folder), settings);
        let text = settings.export();
        assert!(!text.contains("cache-folder"), "{text}");
        let other = "[settings]\ncache-folder = /other\ncache-limit = 5\n";
        let names = settings.import(other).unwrap();
        assert_eq!(names, ["Cache limit"]);
        assert_eq!(settings.files.most(), Some(5 << 30));
        assert_eq!(settings.files.folder, Some(cache.clone()));
        std::fs::remove_dir(&cache).unwrap();
        assert!(settings.files.is_away());
        assert_eq!(settings.files.cache(), paths::cache_dir());
    }

    /// The settings file also has the recent files, the hubs and the API key of UCSC. An export
    /// is for other people too, so it has the settings alone.
    #[test]
    fn an_export_has_no_keys_and_no_recent_files() {
        let scratch = Scratch::new("export-settings");
        let folder = scratch.file("unused", "").with_file_name("config");
        let mut recent = Recent::default();
        recent.add(PathBuf::from("/data/private.fa").into());
        recent.save(&folder).unwrap();
        let key = ini::Section {
            name: "ucsc".to_owned(),
            entries: vec![("key".to_owned(), "0123secret".to_owned())],
        };
        store(&folder, key).unwrap();
        changed().save(&folder).unwrap();
        let text = Settings::load(&folder).export();
        assert!(!text.contains("private") && !text.contains("secret"));
        let document = ini::parse(&text).unwrap();
        let names: Vec<&str> = document
            .sections
            .iter()
            .map(|section| section.name.as_str())
            .collect();
        let wanted = [
            "settings",
            "new reads",
            "new genes",
            "new signals",
            "new variants",
            "new hic",
        ];
        assert_eq!(names, wanted);
        assert!(text.starts_with("# The settings of genie."), "{text}");
    }

    fn checked(day: &str) -> ini::Section {
        ini::Section {
            name: "updates".to_owned(),
            entries: vec![("checked".to_owned(), day.to_owned())],
        }
    }

    /// One damaged line does not cost the other settings and keys, and a copy of the file stays.
    #[test]
    fn a_damaged_file_keeps_its_other_lines_and_a_copy() {
        let scratch = Scratch::new("settings-damaged");
        let folder = scratch.file("unused", "").with_file_name("config");
        std::fs::create_dir(&folder).unwrap();
        let (path, copy) = (folder.join(FILE), folder.join(OLD));
        assert_eq!(damage(&folder), None, "there is no file yet");
        let marked = "\u{feff}[settings]\nscale = 90\n[ucsc]\nkey = 0123\n";
        std::fs::write(&path, marked).unwrap();
        assert_eq!(damage(&folder), None);
        assert_eq!(Settings::load(&folder).scale, 90);
        store(&folder, checked("5")).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let kept = "[settings]\nscale = 90\n\n[ucsc]\nkey = 0123\n\n[updates]\nchecked = 5\n";
        assert_eq!(text, kept);
        assert!(!copy.exists(), "the file had no damage");

        let damaged = format!("{kept}no equals sign\n").into_bytes();
        let mut bytes = kept.as_bytes().to_vec();
        bytes.extend(b"[recent]\nfile = /data/\xE9.fa\n");
        for damaged in [damaged, bytes] {
            std::fs::write(&path, &damaged).unwrap();
            assert!(damage(&folder).unwrap().contains(OLD));
            assert_eq!(Settings::load(&folder).scale, 90);
            store(&folder, checked("6")).unwrap();
            let text = std::fs::read_to_string(&path).unwrap();
            assert!(
                text.contains("scale = 90") && text.contains("key = 0123"),
                "{text}"
            );
            assert!(text.contains("checked = 6"), "{text}");
            assert_eq!(std::fs::read(&copy).unwrap(), damaged);
            assert_eq!(damage(&folder), None);
        }
    }

    /// Without a look at the file, genie does not know what a save would lose.
    #[test]
    fn a_file_that_genie_cannot_read_stays() {
        let scratch = Scratch::new("settings-unread");
        let folder = scratch.file("unused", "").with_file_name("config");
        // A folder in the place of the file is a file that nobody can read.
        std::fs::create_dir_all(folder.join(FILE)).unwrap();
        assert!(
            damage(&folder)
                .unwrap()
                .starts_with("genie cannot read its settings.")
        );
        assert_eq!(Settings::load(&folder), Settings::default());
        assert!(store(&folder, checked("5")).is_err());
        assert!(folder.join(FILE).is_dir());
    }

    #[test]
    fn an_older_save_does_not_replace_a_newer_one() {
        let scratch = Scratch::new("settings-turns");
        let folder = scratch.file("unused", "").with_file_name("config");
        let saves = Saves::default();
        let (first, second) = (saves.turn(), saves.turn());
        let first_ones = Settings::default();
        saves.save(second, || changed().save(&folder)).unwrap();
        saves.save(first, || first_ones.save(&folder)).unwrap();
        assert_eq!(Settings::load(&folder), changed());
        let third = saves.turn();
        saves.save(third, || first_ones.save(&folder)).unwrap();
        assert_eq!(Settings::load(&folder), Settings::default());
    }

    #[test]
    fn sizes_read_in_the_largest_whole_unit() {
        assert_eq!(size_text(0), "0 KB");
        assert_eq!(size_text(1_500), "2 KB");
        assert_eq!(size_text(5 << 20), "5.0 MB");
        assert_eq!(size_text(250 << 20), "250 MB");
        assert_eq!(size_text((3 << 30) / 2), "1.5 GB");
        assert_eq!(size_text(12 << 30), "12 GB");
    }

    #[test]
    fn settings_and_recent_files_share_the_file() {
        let scratch = Scratch::new("settings");
        let folder = scratch.file("unused", "").with_file_name("config");
        let mut recent = Recent::default();
        recent.add(PathBuf::from("/data/a.fa").into());
        recent.save(&folder).unwrap();
        let settings = Settings {
            motion: false,
            ..Settings::default()
        };
        settings.save(&folder).unwrap();
        recent.add(PathBuf::from("/data/b.fa").into());
        recent.save(&folder).unwrap();
        assert_eq!(Settings::load(&folder), settings);
        assert_eq!(Recent::load(&folder), recent);
    }
}
