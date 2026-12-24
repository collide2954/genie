//! A profile is a setup of genie for a kind of work. It changes settings and names tracks.
//! The tracks come from the web, or genie makes them from the reference. The file of a profile is a
//! text in the format of the settings file, so a laboratory can share it. A profile leaves the web
//! services, the keys and the folders of a computer alone.

use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::LazyLock;

use genie_formats::http::Url;
use genie_formats::ini::{self, Document, Section};
use genie_render::figure::MIN_HEIGHT;

use crate::location::Location;
use crate::saved::{self, SavedTrack};
use crate::settings::rows::{self, Group, ROWS};
use crate::settings::starts::{Starts, TrackKind};
use crate::settings::{self, Settings};
use crate::track::{Made, Typed};
use crate::{catalog, paths};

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
/// The largest file that can be a profile, in bytes.
const MOST: u64 = 1 << 20;
/// The most letters of a name, and of the words about a profile.
const NAME: usize = 60;
const ABOUT: usize = 160;
/// The most genes of a profile.
const GENES: usize = 60;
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

/// The words of a text in one line, with a limit for the letters.
fn line(text: &str, most: usize) -> String {
    let words = text.split_whitespace().collect::<Vec<_>>().join(" ");
    let short: String = words.chars().take(most).collect();
    short.trim().to_owned()
}

/// A track that a profile opens. It comes from the web, or genie makes it from the reference.
#[derive(Debug, Clone, PartialEq)]
pub struct Wanted {
    /// The ID of its genome. It is empty for a reference that genie does not know, and for a track
    /// that genie makes, which every genome can have.
    genome: String,
    pub location: Location,
    /// The name and the look, as a session has them.
    entries: Vec<Entry>,
}

impl Wanted {
    fn new(genome: &str, location: Location, entries: &[Entry]) -> Self {
        let keeps = |(key, value): &&Entry| match key.as_str() {
            "name" | "folder" | "type" => true,
            "index" => address(value).is_some(),
            "height" => value
                .parse::<f32>()
                .is_ok_and(|height| (MIN_HEIGHT..=HIGHEST).contains(&height)),
            _ => TrackKind::ALL.iter().any(|kind| kind.takes(key, value)),
        };
        Self {
            genome: genome.to_owned(),
            location,
            entries: entries.iter().filter(keeps).cloned().collect(),
        }
    }

    fn read(section: &Section) -> Option<Self> {
        if let Some(key) = section.value("made") {
            return Some(Self::new("", made(key)?, &section.entries));
        }
        let location = address(section.value("file")?)?;
        let genome = section.value("genome").unwrap_or_default();
        Some(Self::new(genome, location, &section.entries))
    }

    /// An open track, when others can open it too.
    pub fn of(genome: Option<&str>, track: &SavedTrack) -> Option<Self> {
        let entries = saved::entries(track);
        if let Location::Made(key) = &track.location {
            return Some(Self::new("", made(key)?, &entries));
        }
        let location = address(&track.location.to_string())?;
        let index = track.declared.as_ref().and_then(|kind| kind.index.as_ref());
        if index.is_some_and(|index| address(&index.to_string()).is_none()) {
            return None;
        }
        Some(Self::new(genome.unwrap_or_default(), location, &entries))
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

    /// The look of the track, or nothing when it starts as other new tracks do.
    pub fn look(&self) -> Option<SavedTrack> {
        let has_look = self.entries.iter().any(|(key, _)| key != "name");
        has_look.then(|| saved::track(&self.entries, self.location.clone()))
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

/// Whether a text is the file of a profile. A settings file has a section with the same name and
/// no name in it.
pub fn is_profile(text: &str) -> bool {
    ini::parse(text).is_ok_and(|document| {
        let head = document.section(HEAD);
        head.is_some_and(|head| head.value("name").is_some())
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

    /// The settings that differ from the first values, as a profile with some tracks.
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

    /// Changes settings to the values of the profile.
    pub fn apply(&self, settings: &mut Settings) {
        for group in DATA {
            settings.reset_group(group);
        }
        for (key, value) in &self.settings {
            settings.set(key, value);
        }
        settings.starts = self.starts.clone();
    }

    /// The settings that the profile changes.
    pub fn changes(&self, settings: &Settings) -> Vec<Change> {
        let mut after = settings.clone();
        self.apply(&mut after);
        ROWS.iter()
            .filter(|row| row.value(settings) != row.value(&after))
            .map(|row| Change {
                name: row.name(),
                before: row.words(settings),
                after: row.words(&after),
            })
            .collect()
    }

    /// The tracks for the genome with an ID, first the ones of the catalog. An unknown reference
    /// is without an ID.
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

    /// The IDs of the genomes that the profile has tracks from the web for.
    pub fn genomes(&self) -> Vec<&str> {
        let listed = self.listed.iter().map(|(id, _)| id.as_str());
        let own = self.tracks.iter().map(|track| track.genome.as_str());
        let mut genomes: Vec<&str> = Vec::new();
        for genome in listed.chain(own) {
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

/// The own profiles and the profile in use.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Profiles {
    own: Vec<Profile>,
    /// The name of the profile in use.
    pub used: Option<String>,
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
        let text = fs::read_to_string(folder.join(settings::FILE)).unwrap_or_default();
        let document = ini::parse(&text).unwrap_or_default();
        let head = document.section(HEAD);
        let value = |key| head.and_then(|section| section.value(key));
        Self {
            own,
            used: value("used").map(str::to_owned),
            answered: value("answered") == Some("on"),
            ..Self::default()
        }
    }

    /// The section of the settings file with the profile in use.
    pub fn section(&self) -> Section {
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

    use genie_formats::ini;
    use genie_render::features::Mode;
    use genie_render::scene::Hue;

    use super::{FOLDER, Profile, Profiles, TEXTS, Wanted, built_in, is_profile, is_shared};
    use crate::location::Location;
    use crate::saved::SavedTrack;
    use crate::scratch::Scratch;
    use crate::settings::rows::{Group, ROWS};
    use crate::settings::starts::TrackKind;
    use crate::settings::{self, Settings};
    use crate::theme::Appearance;
    use crate::track::{Declared, Made};

    const LAB: &str = "[profile]\nname = Our lab\nabout = Reads of  the clinic\ngenes = TTN MYH7\n\n\
        [settings]\ncenter = on\nread-span = 100\ngnomad = on\nport = off\nupdates = off\n\
        cache-folder = /data\nkey-left = Ctrl+H\nstart = session\nzebra = on\n\n\
        [new reads]\ngroup = phase\nzebra = on\n\n[catalog]\nhg38 = ClinVar\nhg38 = Zebra\n\n\
        [track]\nfile = https://example.org/a.bw\ngenome = hg38\nname = Signal\ncolor = green\n\
        height = 1e9\noverlay = 1\nlift = /data/x.chain\n";

    fn lab() -> Profile {
        Profile::parse(LAB).unwrap()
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
            assert!(!profile.changes(&Settings::default()).is_empty(), "{name}");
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
        let changes = lab().changes(&settings);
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
        assert_eq!(lab().changes(&settings).len(), 0);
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
        assert!(look.height.is_none() && look.over.is_none() && look.lift.is_none());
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
        let track = Wanted::of(Some("hg38"), &open).unwrap();
        assert_eq!(
            (track.genome.as_str(), track.made()),
            ("", Some(Made::Islands))
        );
        let ratio = SavedTrack::plain(Location::Made("depth ratio 7".to_owned()));
        assert!(Wanted::of(None, &ratio).is_none());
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
                assert!(Wanted::of(Some("hg38"), &track).is_none(), "{address}");
            }
            let text = format!("[profile]\nname = a\n[track]\nfile = {address}\n");
            assert_eq!(Profile::parse(&text).unwrap().tracks(None).len(), 0);
        }
        let hub = |index: &str| SavedTrack {
            declared: Some(Declared {
                kind: "bam".to_owned(),
                index: Some(Location::parse(index).unwrap()),
            }),
            ..web("https://example.org/a.bam")
        };
        assert!(Wanted::of(None, &hub("/data/a.bam.bai")).is_none());
        let track = Wanted::of(None, &hub("https://example.org/a.bai")).unwrap();
        assert!(track.typed().is_some_and(|(_, index)| index.is_some()));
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
        let tracks = vec![Wanted::of(Some("mm39"), &track).unwrap()];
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
        assert!(!is_profile(settings) && !is_profile("chr1 1 2\n"));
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
        settings::store(folder, profiles.section()).unwrap();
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
