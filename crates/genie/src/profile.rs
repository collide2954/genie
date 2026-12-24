//! A profile is a setup of genie for a kind of work. It changes settings and names tracks.
//! The tracks come from the web, or genie makes them from the reference. The file of a profile is a
//! text in the format of the settings file, so a laboratory can share it. A profile leaves the web
//! services, the keys and the folders of a computer alone.

use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::LazyLock;

use genie_core::Assembly;
use genie_formats::http::Url;
use genie_formats::ini::{self, Document, Section};
use genie_render::figure::MIN_HEIGHT;

use crate::location::Location;
use crate::saved::{self, SavedTrack};
use crate::settings::rows::{self, Group, ROWS, Row};
use crate::settings::starts::{Starts, TrackKind};
use crate::settings::{self, Settings};
use crate::track::{Made, Typed};
use crate::{catalog, paths, prepare};

type Entry = (String, String);

/// The section with the name of a profile. The settings file has the profile in use in a section
/// with the same name.
const HEAD: &str = "profile";
const CATALOG: &str = "catalog";
const TRACK: &str = "track";
/// The first line of the file of a profile.
const HEADING: &str = "# A profile of genie. To add it, open the settings and click Import.";
/// The folder of the own profiles in the configuration folder.
const FOLDER: &str = "profiles";
/// The file with the settings from before the profile in use.
const EARLIER: &str = "before-profile.ini";
/// The largest file that can be a profile, in bytes.
const MOST: u64 = 1 << 20;
/// The most letters of a name, and of the words about a profile.
const NAME: usize = 60;
const ABOUT: usize = 160;
/// The most genes of a profile.
const GENES: usize = 60;
/// The most tracks of a profile that comes from a file.
pub const TRACKS: usize = 500;
/// The most letters of the name of a track and of its folder.
const LABEL: usize = 200;
/// The start of the ID of a reference that genie does not know.
const UNKNOWN: &str = "reference ";
/// The highest track of a profile, in pixels.
const HIGHEST: f32 = 2_000.0;

const TEXTS: [&str; 8] = [
    include_str!("profiles/clinical.ini"),
    include_str!("profiles/cancer.ini"),
    include_str!("profiles/pharmacogenomics.ini"),
    include_str!("profiles/epigenetics.ini"),
    include_str!("profiles/rna.ini"),
    include_str!("profiles/population.ini"),
    include_str!("profiles/long-reads.ini"),
    include_str!("profiles/microbial.ini"),
];

static BUILT_IN: LazyLock<Vec<Profile>> = LazyLock::new(|| {
    TEXTS
        .iter()
        .filter_map(|text| Profile::parse(text).ok())
        .collect()
});

/// The settings that each profile sets. The ones that it does not name get their first values, so
/// two profiles do not mix.
const DATA: [Group; 5] = [
    Group::Reads,
    Group::Genes,
    Group::Signals,
    Group::Variants,
    Group::Contacts,
];

/// The settings of the view that each profile sets too.
const VIEW: [&str; 2] = ["center", "card-fields"];

/// Whether each profile sets a setting.
fn is_data(row: &Row) -> bool {
    DATA.contains(&row.group) || VIEW.contains(&row.key)
}

/// The ID of a reference that genie does not know. References with the same chromosomes, by their
/// names and lengths, have the same ID.
pub fn reference_id(assembly: &Assembly) -> String {
    let contigs = assembly.contigs().iter();
    let words = contigs.map(|contig| format!("{} {}", contig.name, contig.length).into_bytes());
    let mut words: Vec<Vec<u8>> = words.collect();
    words.sort();
    format!("{UNKNOWN}{}", prepare::hash(&words))
}

/// Whether a profile can have a setting.
fn is_shared(key: &str) -> bool {
    rows::find(key).is_some_and(|row| {
        let is_private = matches!(row.group, Group::Keys | Group::Files | Group::Web);
        row.entry.is_none() && !is_private
    })
}

/// The web address of a text. An address with a question mark, a hash or an at sign can have a key
/// or a password in it, so it stays out.
fn address(text: &str) -> Option<Location> {
    let is_open = Url::is_url(text) && !text.contains(['?', '#', '@']);
    is_open.then(|| Location::parse(text).ok())?
}

/// The place of a track that genie makes from the bases of any reference. The features that
/// somebody adds are data of one computer, so they stay out.
fn made(key: &str) -> Option<Location> {
    let made = Made::parse(key).filter(|made| !matches!(made, Made::Own(_)))?;
    Some(Location::Made(made.key()))
}

/// A number of tracks in words.
pub fn tracks_text(count: usize) -> String {
    match count {
        1 => "1 track".to_owned(),
        _ => format!("{count} tracks"),
    }
}

/// The servers and the buckets that the files of tracks come from, as words of a sentence.
pub fn places_text(tracks: &[Wanted]) -> Option<String> {
    let mut places: Vec<String> = Vec::new();
    for place in tracks.iter().flat_map(Wanted::places) {
        if !places.contains(&place) {
            places.push(place);
        }
    }
    match places.as_slice() {
        [] => None,
        [one] => Some(one.clone()),
        [first, second] => Some(format!("{first} and {second}")),
        [first, others @ ..] => Some(format!("{first} and {} other servers", others.len())),
    }
}

/// The words of a text in one line, with a limit for the letters.
fn line(text: &str, most: usize) -> String {
    let words = text.split_whitespace().collect::<Vec<_>>().join(" ");
    let short: String = words.chars().take(most).collect();
    short.trim().to_owned()
}

/// A track that a profile opens. It comes from the web, or genie makes it from the reference.
#[derive(Debug, Clone, PartialEq)]
pub struct Wanted {
    /// The ID of its genome. It is empty for a track that genie makes, which every genome can
    /// have.
    genome: String,
    pub location: Location,
    /// The name and the look, as a session has them.
    entries: Vec<Entry>,
}

impl Wanted {
    fn new(genome: &str, location: Location, entries: &[Entry]) -> Self {
        let keeps = |(key, value): &&Entry| match key.as_str() {
            "name" | "folder" | "type" | "range" => true,
            "index" | "lift" => address(value).is_some(),
            "height" => value
                .parse::<f32>()
                .is_ok_and(|height| (MIN_HEIGHT..=HIGHEST).contains(&height)),
            _ => TrackKind::ALL.iter().any(|kind| kind.takes(key, value)),
        };
        let short = |(key, value): &Entry| {
            let is_label = ["name", "folder"].contains(&key.as_str());
            let value = if is_label {
                line(value, LABEL)
            } else {
                value.clone()
            };
            (key.clone(), value)
        };
        Self {
            genome: genome.to_owned(),
            location,
            entries: entries.iter().filter(keeps).map(short).collect(),
        }
    }

    /// A track from the web with its genome. Without the chain file that moves its data, the data
    /// would show at wrong places, so such a track stays out.
    fn on(genome: &str, location: Location, entries: &[Entry]) -> Option<Self> {
        let is_private = |(key, value): &Entry| key == "lift" && address(value).is_none();
        let fits = !genome.is_empty() && !entries.iter().any(is_private);
        fits.then(|| Self::new(genome, location, entries))
    }

    fn read(section: &Section) -> Option<Self> {
        if let Some(key) = section.value("made") {
            return Some(Self::new("", made(key)?, &section.entries));
        }
        let location = address(section.value("file")?)?;
        Self::on(section.value("genome")?, location, &section.entries)
    }

    /// An open track, when others can open it too.
    pub fn of(genome: &str, track: &SavedTrack) -> Option<Self> {
        let entries = saved::entries(track);
        if let Location::Made(key) = &track.location {
            return Some(Self::new("", made(key)?, &entries));
        }
        let location = address(&track.location.to_string())?;
        let index = track.declared.as_ref().and_then(|kind| kind.index.as_ref());
        if index.is_some_and(|index| address(&index.to_string()).is_none()) {
            return None;
        }
        Self::on(genome, location, &entries)
    }

    /// The servers and the buckets that the files of the track come from.
    fn places(&self) -> Vec<String> {
        let is_file = |(key, _): &&Entry| ["index", "lift"].contains(&key.as_str());
        let others = self.entries.iter().filter(is_file);
        let others = others.filter_map(|(_, value)| address(value));
        let own = self.made().is_none().then(|| self.location.clone());
        own.into_iter()
            .chain(others)
            .map(|file| file.place())
            .collect()
    }

    /// A track of the UCSC catalog. It has a name and no look, so it starts as new tracks do.
    fn listed(genome: &str, name: &str) -> Option<Self> {
        let mut entries = catalog::entries(genome).iter();
        let entry = entries.find(|entry| entry.name == name)?;
        let name = ("name".to_owned(), name.to_owned());
        Some(Self::new(genome, address(&entry.url())?, &[name]))
    }

    /// What genie makes for the track, or nothing for a track from the web.
    pub fn made(&self) -> Option<Made> {
        match &self.location {
            Location::Made(key) => Made::parse(key),
            _ => None,
        }
    }

    pub fn name(&self) -> String {
        let named = self.entries.iter().find(|(key, _)| key == "name");
        let plain = || {
            let made = self.made().map(|made| made.name());
            made.unwrap_or_else(|| self.location.name())
        };
        named.map_or_else(plain, |(_, name)| name.clone())
    }

    /// The track as a session keeps it.
    pub fn saved(&self) -> SavedTrack {
        saved::track(&self.entries, self.location.clone())
    }

    /// The look of the track, or nothing when it starts as other new tracks do.
    pub fn look(&self) -> Option<SavedTrack> {
        let has_look = self.entries.iter().any(|(key, _)| key != "name");
        has_look.then(|| self.saved())
    }

    /// The type and the index that a track hub gave the track.
    pub fn typed(&self) -> Option<(Typed, Option<Location>)> {
        let declared = self.look()?.declared?;
        Some((Typed::of(&declared.kind)?, declared.index))
    }

    fn section(&self) -> Section {
        let is_made = self.made().is_some();
        let place = if is_made { "made" } else { "file" };
        let mut entries = vec![(place.to_owned(), self.location.to_string())];
        if !self.genome.is_empty() {
            entries.push(("genome".to_owned(), self.genome.clone()));
        }
        entries.extend(self.entries.iter().cloned());
        Section {
            name: TRACK.to_owned(),
            entries,
        }
    }
}

/// A setting that a profile changes, with its values as the settings window shows them.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Change {
    pub name: String,
    pub before: String,
    pub after: String,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Profile {
    pub name: String,
    pub about: String,
    /// The genes that get a button.
    pub genes: Vec<String>,
    settings: Vec<Entry>,
    starts: Starts,
    /// The names of tracks of the UCSC catalog, each with the ID of its genome.
    listed: Vec<Entry>,
    tracks: Vec<Wanted>,
    /// The file of an own profile.
    file: Option<PathBuf>,
}

/// Whether a text is the file of a profile. A settings file has a section with the same name for
/// the profile in use.
pub fn is_profile(text: &str) -> bool {
    ini::parse(text).is_ok_and(|document| {
        let is_other = |(key, _): &Entry| !["answered", "used"].contains(&key.as_str());
        let has_tracks = [CATALOG, TRACK]
            .iter()
            .any(|name| document.section(name).is_some());
        let head = document.section(HEAD);
        head.is_some_and(|head| has_tracks || head.entries.iter().any(is_other))
    })
}

impl Profile {
    /// Reads the file of a profile. What a profile cannot have stays out.
    pub fn parse(text: &str) -> Result<Self, String> {
        let document = ini::parse(text).map_err(|error| error.to_string())?;
        let head = document.section(HEAD);
        let value = |key| head.and_then(|head| head.value(key)).unwrap_or_default();
        let name = line(value("name"), NAME);
        if name.is_empty() {
            return Err("The profile has no name.".to_owned());
        }
        let genes = value("genes").split_whitespace().take(GENES);
        let entries = |name| {
            let section = document.section(name);
            section.map_or_else(Vec::new, |section| section.entries.clone())
        };
        let mut settings = entries(settings::SECTION);
        settings.retain(|(key, _)| is_shared(key));
        let mut starts = Starts::default();
        starts.take(&document);
        Ok(Self {
            name,
            about: line(value("about"), ABOUT),
            genes: genes.map(str::to_owned).collect(),
            settings,
            starts,
            listed: entries(CATALOG),
            tracks: document.sections(TRACK).filter_map(Wanted::read).collect(),
            file: None,
        })
    }

    /// The settings that differ from the first values, as a profile with some tracks. The settings
    /// of the look of genie with their first values stay out, so they do not change the look of
    /// others.
    pub fn of(name: &str, settings: &Settings, tracks: Vec<Wanted>) -> Self {
        let changed = ROWS
            .iter()
            .filter(|row| is_shared(row.key) && row.is_changed(settings));
        Self {
            name: line(name, NAME),
            settings: changed
                .map(|row| (row.key.to_owned(), row.value(settings)))
                .collect(),
            starts: settings.starts.clone(),
            tracks,
            ..Self::default()
        }
    }

    pub fn text(&self) -> String {
        let entry = |key: &str, value: String| (key.to_owned(), value);
        let section = |name: &str, entries: Vec<Entry>| Section {
            name: name.to_owned(),
            entries,
        };
        let head = [
            entry("name", self.name.clone()),
            entry("about", self.about.clone()),
            entry("genes", self.genes.join(" ")),
        ];
        let head = head.into_iter().filter(|(_, value)| !value.is_empty());
        let mut sections = vec![
            section(HEAD, head.collect()),
            section(settings::SECTION, self.settings.clone()),
        ];
        sections.extend(self.starts.sections());
        sections.push(section(CATALOG, self.listed.clone()));
        sections.extend(self.tracks.iter().map(Wanted::section));
        sections.retain(|section| !section.entries.is_empty());
        format!("{HEADING}\n\n{}", ini::write(&Document { sections }))
    }

    /// The name of the file that genie offers for the profile.
    pub fn file_name(&self) -> String {
        format!("profile-{}.ini", slug(&self.name))
    }

    pub fn is_named(&self, name: &str) -> bool {
        self.name.to_lowercase() == line(name, NAME).to_lowercase()
    }

    /// Takes from the profile that this one replaces what the open genome does not show. This is
    /// the words about it, its genes and the tracks of other genomes. Without a genome, all tracks
    /// stay.
    pub fn follow(&mut self, old: &Self, genome: Option<&str>) {
        self.about.clone_from(&old.about);
        self.genes.clone_from(&old.genes);
        let is_away = |id: &str| genome != Some(id);
        let listed = old.listed.iter().filter(|(id, _)| is_away(id));
        self.listed = listed.cloned().collect();
        let tracks = old.tracks.iter().filter(|track| match track.made() {
            Some(_) => genome.is_none(),
            None => is_away(&track.genome),
        });
        self.tracks.extend(tracks.cloned());
    }

    /// The number of its own tracks, without the ones of the catalog.
    pub fn count(&self) -> usize {
        self.tracks.len()
    }

    /// Changes settings to the values of the profile.
    pub fn apply(&self, settings: &mut Settings) {
        for row in ROWS.iter().filter(|row| is_data(row)) {
            settings.reset(row.key);
        }
        for (key, value) in &self.settings {
            settings.set(key, value);
        }
        settings.starts = self.starts.clone();
    }

    /// The values that the settings of the profile have before somebody uses it.
    fn earlier(&self, settings: &Settings) -> Self {
        let sets = |row: &Row| self.settings.iter().any(|(key, _)| key == row.key);
        let rows = ROWS.iter().filter(|row| is_shared(row.key));
        let rows = rows.filter(|row| is_data(row) || sets(row));
        Self {
            name: "The settings before the profile".to_owned(),
            settings: rows
                .map(|row| (row.key.to_owned(), row.value(settings)))
                .collect(),
            starts: settings.starts.clone(),
            ..Self::default()
        }
    }

    /// The tracks for the genome with an ID, first the ones of the catalog. Without a genome,
    /// there are only the tracks that genie makes.
    pub fn tracks(&self, genome: Option<&str>) -> Vec<Wanted> {
        let genome = genome.unwrap_or_default();
        let listed = self.listed.iter().filter(|(id, _)| id == genome);
        let fits = |track: &&Wanted| track.genome == genome || track.made().is_some();
        let own = self.tracks.iter().filter(fits);
        listed
            .filter_map(|(id, name)| Wanted::listed(id, name))
            .chain(own.cloned())
            .collect()
    }

    /// The tracks for all genomes.
    pub fn all_tracks(&self) -> Vec<Wanted> {
        let listed = self.listed.iter();
        let listed = listed.filter_map(|(id, name)| Wanted::listed(id, name));
        listed.chain(self.tracks.iter().cloned()).collect()
    }

    /// The genomes that the profile has tracks from the web for, as the settings window shows them.
    pub fn genomes(&self) -> Vec<&str> {
        let listed = self.listed.iter().map(|(id, _)| id.as_str());
        let own = self.tracks.iter().map(|track| track.genome.as_str());
        let mut genomes: Vec<&str> = Vec::new();
        for genome in listed.chain(own) {
            let is_unknown = genome.starts_with(UNKNOWN);
            let genome = if is_unknown {
                "other references"
            } else {
                genome
            };
            if !genome.is_empty() && !genomes.contains(&genome) {
                genomes.push(genome);
            }
        }
        genomes
    }
}

/// The letters and digits of a name, with a hyphen for each gap.
fn slug(name: &str) -> String {
    let words = name.to_lowercase();
    let words = words.split(|letter: char| !letter.is_alphanumeric());
    let words: Vec<&str> = words.filter(|word| !word.is_empty()).collect();
    words.join("-")
}

/// A file that does not exist yet, for a new profile.
fn free(folder: &Path, profile: &Profile) -> PathBuf {
    let name = profile.file_name();
    let stem = name.trim_end_matches(".ini");
    let others = (2..).map(|count| folder.join(format!("{stem}-{count}.ini")));
    let mut paths = std::iter::once(folder.join(&name)).chain(others);
    paths.find(|path| !path.exists()).unwrap_or_default()
}

/// The profile of a file in the folder of the own profiles.
fn read(path: PathBuf) -> Option<Profile> {
    let is_ini = path.extension().is_some_and(|extension| extension == "ini");
    if !is_ini || fs::metadata(&path).ok()?.len() > MOST {
        return None;
    }
    let profile = Profile::parse(&fs::read_to_string(&path).ok()?).ok()?;
    Some(Profile {
        file: Some(path),
        ..profile
    })
}

pub fn built_in() -> &'static [Profile] {
    &BUILT_IN
}

/// The settings that differ between two setups.
pub fn changes(before: &Settings, after: &Settings) -> Vec<Change> {
    ROWS.iter()
        .filter(|row| row.value(before) != row.value(after))
        .map(|row| Change {
            name: row.name(),
            before: row.words(before),
            after: row.words(after),
        })
        .collect()
}

/// The own profiles and the profile in use.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Profiles {
    own: Vec<Profile>,
    /// The name of the profile in use.
    pub used: Option<String>,
    /// The settings from before the profile in use.
    pub earlier: Option<Box<Profile>>,
    /// True after somebody picked a profile or went on without one.
    pub answered: bool,
    /// The name of the profile whose details the settings window shows.
    pub shown: Option<String>,
    /// The typed name of a new profile.
    pub name: String,
    /// The tracks that open now.
    pub opening: Vec<Location>,
    /// True after a genome opened, until genie tells which tracks the profile has for it.
    pub offers: bool,
}

impl Profiles {
    pub fn load(folder: &Path) -> Self {
        let files = fs::read_dir(folder.join(FOLDER));
        let files = files.into_iter().flatten().flatten();
        let mut own: Vec<Profile> = files.filter_map(|file| read(file.path())).collect();
        own.sort_by_key(|profile| (profile.name.to_lowercase(), profile.file.clone()));
        own.dedup_by(|one, two| one.is_named(&two.name));
        let document = ini::read(&settings::text(folder)).0;
        let head = document.section(HEAD);
        let value = |key| head.and_then(|section| section.value(key));
        let mut profiles = Self {
            own,
            used: value("used").map(str::to_owned),
            answered: value("answered") == Some("on"),
            ..Self::default()
        };
        // Somebody can take the file of a profile away.
        if profiles.in_use().is_none() {
            profiles.used = None;
        } else {
            let earlier = fs::read_to_string(folder.join(EARLIER));
            let earlier = earlier.ok().and_then(|text| Profile::parse(&text).ok());
            profiles.earlier = earlier.map(Box::new);
        }
        profiles
    }

    /// Saves which profile is in use and the settings from before it.
    pub fn save(&self, folder: &Path) -> io::Result<()> {
        let path = folder.join(EARLIER);
        match &self.earlier {
            Some(earlier) => {
                fs::create_dir_all(folder)?;
                paths::replace(&path, &earlier.text())?;
            }
            None if path.exists() => fs::remove_file(&path)?,
            None => {}
        }
        settings::store(folder, self.section())
    }

    /// The settings after somebody uses a profile, and the ones to bring back when somebody stops
    /// using it. The changes of the profile in use go away first, so two profiles do not mix.
    pub fn with(&self, profile: &Profile, settings: &Settings) -> (Settings, Profile) {
        let mut after = settings.clone();
        if let Some(earlier) = &self.earlier {
            earlier.apply(&mut after);
        }
        let earlier = profile.earlier(&after);
        profile.apply(&mut after);
        (after, earlier)
    }

    /// The section of the settings file with the profile in use.
    fn section(&self) -> Section {
        let entry = |key: &str, value: &str| (key.to_owned(), value.to_owned());
        let answered = self.answered.then(|| entry("answered", "on"));
        let used = self.used.as_deref().map(|name| entry("used", name));
        Section {
            name: HEAD.to_owned(),
            entries: answered.into_iter().chain(used).collect(),
        }
    }

    /// All profiles, first the ones that come with genie.
    pub fn all(&self) -> impl Iterator<Item = &Profile> {
        built_in().iter().chain(&self.own)
    }

    pub fn own(&self) -> &[Profile] {
        &self.own
    }

    pub fn find(&self, name: &str) -> Option<&Profile> {
        self.all().find(|profile| profile.is_named(name))
    }

    /// The profile in use, when it still exists.
    pub fn in_use(&self) -> Option<&Profile> {
        self.find(self.used.as_deref()?)
    }

    pub fn is_used(&self, name: &str) -> bool {
        self.in_use().is_some_and(|profile| profile.is_named(name))
    }

    /// Whether a new profile can have a name. The profiles that come with genie keep theirs.
    pub fn takes(name: &str) -> bool {
        let is_built_in = built_in().iter().any(|profile| profile.is_named(name));
        !line(name, NAME).is_empty() && !is_built_in
    }

    /// A name that no profile has yet.
    pub fn free_name(&self, name: &str) -> String {
        let others = (2_usize..).map(|count| {
            let end = format!(" {count}");
            format!("{}{end}", line(name, NAME.saturating_sub(end.len())))
        });
        let mut names = std::iter::once(name.to_owned()).chain(others);
        names
            .find(|name| self.find(name).is_none())
            .unwrap_or_default()
    }

    /// Keeps an own profile, also in a file when there is a folder. It takes the place of an own
    /// profile with the same name.
    pub fn keep(&mut self, mut profile: Profile, folder: Option<&Path>) -> io::Result<()> {
        let place = self.own.iter().position(|old| old.is_named(&profile.name));
        if let Some(folder) = folder {
            let folder = folder.join(FOLDER);
            fs::create_dir_all(&folder)?;
            let old = place.and_then(|at| self.own[at].file.clone());
            let path = old.unwrap_or_else(|| free(&folder, &profile));
            paths::replace(&path, &profile.text())?;
            profile.file = Some(path);
        }
        if let Some(at) = place {
            self.own.remove(at);
        }
        self.own.push(profile);
        self.own.sort_by_key(|profile| profile.name.to_lowercase());
        Ok(())
    }

    /// Takes an own profile and its file away.
    pub fn remove(&mut self, name: &str) -> io::Result<Option<Profile>> {
        let place = self.own.iter().position(|profile| profile.is_named(name));
        let Some(at) = place else {
            return Ok(None);
        };
        if let Some(path) = &self.own[at].file {
            fs::remove_file(path)?;
        }
        Ok(Some(Profile {
            file: None,
            ..self.own.remove(at)
        }))
    }
}

#[cfg(test)]
mod tests {
    use std::fs;

    use genie_core::{Assembly, Contig};
    use genie_formats::ini;
    use genie_render::features::Mode;
    use genie_render::scene::Hue;
    use genie_render::signal::Scale;

    use super::{
        Change, FOLDER, LABEL, Profile, Profiles, TEXTS, Wanted, built_in, changes, is_profile,
        is_shared, places_text, reference_id,
    };
    use crate::location::Location;
    use crate::saved::SavedTrack;
    use crate::scratch::Scratch;
    use crate::settings::rows::{Group, ROWS};
    use crate::settings::starts::TrackKind;
    use crate::settings::{self, Settings};
    use crate::theme::Appearance;
    use crate::track::{Declared, Made, Plot};

    const LAB: &str = "[profile]\nname = Our lab\nabout = Reads of  the clinic\ngenes = TTN MYH7\n\n\
        [settings]\ncenter = on\nread-span = 100\ngnomad = on\nport = off\nupdates = off\n\
        cache-folder = /data\nkey-left = Ctrl+H\nstart = session\nzebra = on\n\n\
        [new reads]\ngroup = phase\nzebra = on\n\n[catalog]\nhg38 = ClinVar\nhg38 = Zebra\n\n\
        [track]\nfile = https://example.org/a.bw\ngenome = hg38\nname = Signal\ncolor = green\n\
        height = 1e9\noverlay = 1\n";

    fn lab() -> Profile {
        Profile::parse(LAB).unwrap()
    }

    /// The settings that a profile changes when no other profile is in use.
    fn changed(profile: &Profile, settings: &Settings) -> Vec<Change> {
        changes(settings, &Profiles::default().with(profile, settings).0)
    }

    fn web(address: &str) -> SavedTrack {
        SavedTrack::plain(Location::parse(address).unwrap())
    }

    /// A wrong word in a profile of genie would do nothing, so each entry has to count.
    #[test]
    fn each_entry_of_the_profiles_of_genie_counts() {
        assert_eq!(built_in().len(), TEXTS.len());
        for (profile, text) in built_in().iter().zip(TEXTS) {
            let (name, document) = (&profile.name, ini::parse(text).unwrap());
            let entries = |name: &str| {
                let section = document.section(name);
                section.map_or(&[][..], |section| &section.entries)
            };
            let mut settings = Settings::default();
            for (key, value) in entries(settings::SECTION) {
                assert!(is_shared(key), "{name}: {key}");
                assert!(settings.set(key, value), "{name}: {key} = {value}");
            }
            let changed = ROWS.iter().filter(|row| row.is_changed(&settings));
            assert_eq!(changed.count(), profile.settings.len(), "{name}");
            for section in profile.starts.sections() {
                let count = entries(&section.name).len();
                assert_eq!(section.entries.len(), count, "{name}: {section:?}");
            }
            for (genome, track) in entries("catalog") {
                assert!(Wanted::listed(genome, track).is_some(), "{name}: {track}");
            }
            let made = document.sections("track").count();
            assert_eq!(profile.tracks(None).len(), made, "{name}");
            let known = ["profile", "settings", "catalog", "track"];
            for section in &document.sections {
                let is_known = known.contains(&section.name.as_str());
                let is_new = section.name.starts_with("new ");
                assert!(is_known || is_new, "{name}: {section:?}");
            }
            assert!(!changed(profile, &Settings::default()).is_empty(), "{name}");
            assert!(profile.about.ends_with('.'), "{name}");
            assert_eq!(Profile::parse(&profile.text()).unwrap(), *profile);
        }
    }

    #[test]
    fn a_profile_changes_no_keys_files_or_web_services() {
        let before = Settings::default();
        let mut after = before.clone();
        lab().apply(&mut after);
        for row in ROWS {
            if matches!(row.group, Group::Keys | Group::Files | Group::Web) {
                assert_eq!(row.value(&after), row.value(&before), "{}", row.key);
            }
        }
        assert!(after.show.center && after.reads.span == 100);
        assert_eq!(after.starts.value(TrackKind::Reads, "group"), Some("phase"));
    }

    #[test]
    fn a_profile_starts_from_the_first_values_of_the_data() {
        let mut settings = Settings::default();
        let old = [
            ("theme", "dark"),
            ("indel-length", "20"),
            ("Genes mode", "squished"),
        ];
        for (key, value) in old {
            assert!(settings.set(key, value));
        }
        settings.starts.set(TrackKind::Reads, "sashimi", Some("on"));
        let changes = changed(&lab(), &settings);
        let words = |name: &str| {
            let change = changes.iter().find(|change| change.name == name);
            change.map(|change| (change.before.as_str(), change.after.as_str()))
        };
        assert_eq!(words("Groups (Reads)"), Some(("None", "Phase")));
        assert_eq!(words("Shortest indel (Reads)"), Some(("20 bp", "1 bp")));
        assert_eq!(words("Rows (Genes)"), Some(("Squished", "Automatic")));
        assert_eq!(words("Center line"), Some(("Off", "On")));
        let rest = words("Other settings (Reads)");
        assert_eq!(rest, Some(("sashimi", "Nothing")));
        assert_eq!(changes.len(), 6, "{changes:?}");
        lab().apply(&mut settings);
        assert_eq!(changed(&lab(), &settings).len(), 0);
        assert_eq!(settings.appearance, Appearance::Dark);
    }

    #[test]
    fn a_profile_has_the_tracks_of_each_genome() {
        let lab = lab();
        assert_eq!(lab.about, "Reads of the clinic");
        assert_eq!(lab.genes, ["TTN", "MYH7"]);
        assert_eq!(lab.genomes(), ["hg38"]);
        let tracks = lab.tracks(Some("hg38"));
        let names: Vec<String> = tracks.iter().map(Wanted::name).collect();
        assert_eq!(names, ["ClinVar", "Signal"]);
        assert!(tracks[0].look().is_none(), "it starts as new tracks do");
        let look = tracks[1].look().unwrap();
        assert_eq!(look.hue, Hue::Green);
        assert!(look.height.is_none() && look.over.is_none());
        assert!(lab.tracks(None).is_empty() && lab.tracks(Some("hg19")).is_empty());
    }

    /// genie makes some tracks from the bases of the reference, so they are there for each genome.
    #[test]
    fn made_tracks_are_there_for_each_genome() {
        let text = "[profile]\nname = a\n[track]\nmade = gc 100\ncolor = red\n\
            [track]\nmade = features\n[track]\nmade = zebra\n";
        let profile = Profile::parse(text).unwrap();
        for genome in [None, Some("hg38"), Some("sacCer3")] {
            let tracks = profile.tracks(genome);
            assert_eq!(tracks.len(), 1, "own features and unknown words stay out");
            assert_eq!(tracks[0].name(), "GC % (100 bp)");
            assert_eq!(tracks[0].made(), Some(Made::Gc(100)));
        }
        assert_eq!(profile.genomes().len(), 0);
        assert_eq!(Profile::parse(&profile.text()).unwrap(), profile);
        let open = SavedTrack::plain(Location::Made("cpg islands".to_owned()));
        let track = Wanted::of("hg38", &open).unwrap();
        assert_eq!(
            (track.genome.as_str(), track.made()),
            ("", Some(Made::Islands))
        );
        let ratio = SavedTrack::plain(Location::Made("depth ratio 7".to_owned()));
        assert!(Wanted::of("hg38", &ratio).is_none());
    }

    /// A profile goes to other people. It leaves out the paths of this computer and each address
    /// that can have a key in it.
    #[test]
    fn private_tracks_stay_out_of_a_profile() {
        let private = [
            "/data/a.bam",
            "https://example.org/a.bam?X-Amz-Signature=1",
            "https://example.org/a.bam#token=1",
            "https://me:secret@example.org/a.bam",
        ];
        for address in private {
            if let Ok(location) = Location::parse(address) {
                let track = SavedTrack::plain(location);
                assert!(Wanted::of("hg38", &track).is_none(), "{address}");
            }
            let entries = [
                format!("file = {address}"),
                format!("file = https://example.org/a.bw\nlift = {address}"),
            ];
            for entry in entries {
                let text = format!("[profile]\nname = a\n[track]\ngenome = hg38\n{entry}\n");
                let profile = Profile::parse(&text).unwrap();
                assert_eq!(profile.tracks(Some("hg38")).len(), 0, "{entry}");
            }
        }
        let hub = |index: &str| SavedTrack {
            declared: Some(Declared {
                kind: "bam".to_owned(),
                index: Some(Location::parse(index).unwrap()),
            }),
            ..web("https://example.org/a.bam")
        };
        assert!(Wanted::of("hg38", &hub("/data/a.bam.bai")).is_none());
        let track = Wanted::of("hg38", &hub("https://example.com/a.bai")).unwrap();
        assert!(track.typed().is_some_and(|(_, index)| index.is_some()));
        let words = places_text(&[track]);
        assert_eq!(words.as_deref(), Some("example.org and example.com"));
    }

    /// A chain file moves the data of a track to the genome, and a typed range is its scale. The
    /// track would show something else without them.
    #[test]
    fn a_track_keeps_its_chain_file_and_its_range() {
        let track = |lift: &str| SavedTrack {
            lift: Some(Location::parse(lift).unwrap()),
            plot: Plot {
                range: Some(Scale { min: 0.0, max: 8.0 }),
                ..Plot::default()
            },
            ..web("https://example.org/a.bw")
        };
        assert!(Wanted::of("hg38", &track("/data/x.chain")).is_none());
        let wanted = Wanted::of("hg38", &track("https://example.com/x.chain")).unwrap();
        let mut profile = lab();
        profile.tracks = vec![wanted];
        let read = Profile::parse(&profile.text()).unwrap();
        let look = read.tracks(Some("hg38"))[1].look().unwrap();
        let open = track("https://example.com/x.chain");
        assert_eq!((look.lift, look.plot.range), (open.lift, open.plot.range));
    }

    #[test]
    fn servers_of_tracks_read_as_words() {
        let track = |address: &str| Wanted::of("hg38", &web(address)).unwrap();
        let mut tracks = vec![track("https://a.org/1.bw"), track("https://a.org/2.bw")];
        assert_eq!(places_text(&[]), None);
        assert_eq!(places_text(&tracks).as_deref(), Some("a.org"));
        tracks.push(track("s3://data/3.bw"));
        assert_eq!(places_text(&tracks).as_deref(), Some("a.org and s3://data"));
        tracks.push(track("https://b.org/4.bw"));
        let words = places_text(&tracks);
        assert_eq!(words.as_deref(), Some("a.org and 2 other servers"));
        let made = SavedTrack::plain(Location::Made("gc 100".to_owned()));
        assert_eq!(places_text(&[Wanted::of("hg38", &made).unwrap()]), None);
    }

    /// Two references that genie does not know are the same only with the same chromosomes.
    #[test]
    fn a_reference_that_genie_does_not_know_has_an_id() {
        let assembly = |contigs: &[(&str, u64)]| {
            let contigs = contigs.iter().map(|(name, length)| Contig {
                name: (*name).to_owned(),
                length: *length,
            });
            Assembly::new(contigs.collect())
        };
        let id = reference_id(&assembly(&[("1", 900), ("2", 800)]));
        assert_eq!(id, reference_id(&assembly(&[("2", 800), ("1", 900)])));
        assert_ne!(id, reference_id(&assembly(&[("1", 900), ("2", 801)])));
        assert_ne!(id, reference_id(&assembly(&[("1", 900), ("3", 800)])));
        assert_ne!(id, reference_id(&assembly(&[("1", 900)])));
        let mut profile = lab();
        profile.tracks = vec![Wanted::of(&id, &web("https://example.org/a.bw")).unwrap()];
        let read = Profile::parse(&profile.text()).unwrap();
        assert_eq!(read.tracks(Some(&id)).len(), 1);
        assert_eq!(read.tracks(Some("reference 0")).len(), 0);
        assert_eq!(read.genomes(), ["hg38", "other references"]);
    }

    #[test]
    fn names_of_tracks_have_a_limit() {
        let long = "a ".repeat(LABEL);
        let track = SavedTrack {
            name: Some(long.clone()),
            folder: Some(long),
            ..web("https://example.org/a.bw")
        };
        let look = Wanted::of("hg38", &track).unwrap().look().unwrap();
        for text in [look.name, look.folder] {
            assert_eq!(text.unwrap().len(), LABEL - 1, "without the last space");
        }
    }

    /// A profile that replaces an older one keeps the tracks of the genomes that are not open.
    #[test]
    fn a_new_version_of_a_profile_keeps_the_other_genomes() {
        let text = "[profile]\nname = a\nabout = Old.\ngenes = TTN\n\
            [catalog]\nhg38 = ClinVar\nhg19 = ClinVar\n\
            [track]\nfile = https://example.org/38.bw\ngenome = hg38\n\
            [track]\nfile = https://example.org/19.bw\ngenome = hg19\n\
            [track]\nmade = gc 100\n";
        let old = Profile::parse(text).unwrap();
        let count = |genome: Option<&str>| {
            let track = Wanted::of("hg38", &web("https://example.org/new.bw")).unwrap();
            let mut new = Profile::of("a", &Settings::default(), vec![track]);
            new.follow(&old, genome);
            assert_eq!((new.about.as_str(), new.genes.len()), ("Old.", 1));
            ["hg38", "hg19"].map(|id| new.tracks(Some(id)).len())
        };
        assert_eq!(count(Some("hg38")), [1, 2]);
        assert_eq!(count(Some("mm39")), [3, 2]);
        assert_eq!(count(None), [4, 3], "the made track counts for each genome");
    }

    /// Two profiles do not mix, also when one of them sets the look of genie. The settings from
    /// before the first one come back, also after genie starts again.
    #[test]
    fn the_settings_from_before_a_profile_come_back() {
        let scratch = Scratch::new("before-profile");
        let folder = scratch.file("unused", "").with_file_name("config");
        let mut settings = Settings::default();
        for (key, value) in [("indel-length", "20"), ("theme", "light")] {
            assert!(settings.set(key, value));
        }
        settings
            .starts
            .set(TrackKind::Reads, "group", Some("strand"));
        let first = settings.clone();
        let mut dark = lab();
        dark.settings.push(("theme".to_owned(), "dark".to_owned()));
        let mut profiles = Profiles::default();
        let (after, earlier) = profiles.with(&dark, &settings);
        assert!(after.appearance == Appearance::Dark && after.show.center);
        profiles.keep(dark, Some(&folder)).unwrap();
        profiles.used = Some("Our lab".to_owned());
        profiles.earlier = Some(Box::new(earlier));
        profiles.save(&folder).unwrap();

        let mut profiles = Profiles::load(&folder);
        let clinic = profiles.find("Epigenetics").unwrap();
        let (mut after, earlier) = profiles.with(clinic, &after);
        assert!(!after.show.center && after.appearance == Appearance::Light);
        assert_eq!(after.reads.span, Settings::default().reads.span);
        earlier.apply(&mut after);
        assert_eq!(after, first);

        profiles.used = None;
        profiles.earlier = None;
        profiles.save(&folder).unwrap();
        assert_eq!(Profiles::load(&folder).earlier, None);
        assert_eq!(
            fs::read_dir(&folder).unwrap().count(),
            2,
            "its file is gone"
        );
    }

    #[test]
    fn a_profile_in_use_without_its_file_is_not_in_use() {
        let scratch = Scratch::new("lost-profile");
        let folder = scratch.file("unused", "").with_file_name("config");
        let profiles = Profiles {
            used: Some("Our lab".to_owned()),
            earlier: Some(Box::new(lab())),
            ..Profiles::default()
        };
        profiles.save(&folder).unwrap();
        let read = Profiles::load(&folder);
        assert!(read.used.is_none() && read.earlier.is_none());
    }

    #[test]
    fn the_settings_and_tracks_in_use_make_a_profile() {
        let mut settings = Settings::default();
        let new = [
            ("scale", "120"),
            ("gnomad", "on"),
            ("Reads group", "strand"),
        ];
        for (key, value) in new {
            assert!(settings.set(key, value));
        }
        let track = SavedTrack {
            name: Some("Peaks".to_owned()),
            mode: Some(Mode::Squished),
            ..web("https://example.org/peaks.bb")
        };
        let tracks = vec![Wanted::of("mm39", &track).unwrap()];
        let profile = Profile::of(" Mouse  peaks ", &settings, tracks);
        let read = Profile::parse(&profile.text()).unwrap();
        assert_eq!(read, profile);
        assert_eq!(read.name, "Mouse peaks");
        assert!(!profile.text().contains("gnomad"));
        let look = read.tracks(Some("mm39"))[0].look().unwrap();
        assert_eq!((look.name, look.mode), (track.name, track.mode));
        let mut other = Settings::default();
        read.apply(&mut other);
        assert!(other.scale == 120 && !other.gnomad);
    }

    #[test]
    fn a_settings_file_is_no_profile() {
        assert!(is_profile(LAB));
        let settings = "[settings]\nscale = 90\n[profile]\nused = Our lab\n";
        let new = "[settings]\nscale = 90\n[profile]\n";
        for text in [settings, new, "chr1 1 2\n", "[track]\nfile = a.bed\n"] {
            assert!(!is_profile(text), "{text}");
        }
        // The file of a profile without its name does not change the settings.
        for text in ["about = Reads.\n", "[catalog]\nhg38 = ClinVar\n"] {
            let text = format!("[profile]\n{text}[settings]\nscale = 90\n");
            assert!(is_profile(&text) && Profile::parse(&text).is_err());
        }
        assert!(Profile::parse("[profile]\nname = \n").is_err());
        let long = format!("[profile]\nname = {}\n", "a".repeat(500));
        let long = Profile::parse(&long).unwrap();
        assert_eq!(long.name.len(), 60);
        let mut profiles = Profiles::default();
        profiles.keep(long.clone(), None).unwrap();
        let free = profiles.free_name(&long.name);
        assert!(free.len() == 60 && free.ends_with("a 2"), "{free}");
    }

    #[test]
    fn own_profiles_stay_in_files() {
        let scratch = Scratch::new("own-profiles");
        let file = scratch.file("settings.ini", "[settings]\nscale = 90\n");
        let folder = file.parent().unwrap();
        let mut profiles = Profiles::load(folder);
        assert!(profiles.own().is_empty() && !profiles.answered);
        let called = |name: &str| Profile {
            name: name.to_owned(),
            ..lab()
        };
        for name in ["Our lab", "our-lab", "CON"] {
            profiles.keep(called(name), Some(folder)).unwrap();
        }
        let names = |profiles: &Profiles| {
            let own = profiles.own().iter();
            own.map(|profile| profile.name.clone()).collect::<Vec<_>>()
        };
        assert_eq!(names(&profiles), ["CON", "Our lab", "our-lab"]);
        let mut files: Vec<String> = fs::read_dir(folder.join(FOLDER))
            .unwrap()
            .map(|file| file.unwrap().file_name().into_string().unwrap())
            .collect();
        files.sort();
        let wanted = [
            "profile-con.ini",
            "profile-our-lab-2.ini",
            "profile-our-lab.ini",
        ];
        assert_eq!(files, wanted);
        // The same name takes the place of the old one, in the same file.
        let new = Profile {
            about: "New".to_owned(),
            ..called("OUR LAB")
        };
        profiles.keep(new, Some(folder)).unwrap();
        profiles.used = Some("OUR LAB".to_owned());
        profiles.answered = true;
        profiles.save(folder).unwrap();
        let mut read = Profiles::load(folder);
        assert_eq!(names(&read), ["CON", "OUR LAB", "our-lab"]);
        let about = read.in_use().map(|profile| profile.about.as_str());
        assert_eq!(about, Some("New"));
        assert!(read.answered);
        assert_eq!(Settings::load(folder).scale, 90);
        let gone = read.remove("our lab").unwrap().unwrap();
        assert!(read.in_use().is_none());
        assert_eq!(names(&Profiles::load(folder)), ["CON", "our-lab"]);
        read.keep(gone, Some(folder)).unwrap();
        assert_eq!(names(&Profiles::load(folder)).len(), 3);
    }

    #[test]
    fn the_profiles_of_genie_keep_their_names() {
        let mut profiles = Profiles::default();
        assert!(!Profiles::takes("cancer genomics") && !Profiles::takes("  "));
        assert!(Profiles::takes("Cancer"));
        let free = profiles.free_name("Cancer genomics");
        assert_eq!(free, "Cancer genomics 2");
        profiles.keep(lab(), None).unwrap();
        assert_eq!(profiles.free_name("our lab"), "our lab 2");
        assert_eq!(profiles.all().count(), TEXTS.len() + 1);
        assert!(profiles.remove("Cancer genomics").unwrap().is_none());
    }
}
