use std::fmt;
use std::fs::{self, File};
use std::io::{self, Read, Seek, SeekFrom};
use std::path::{Component, Path, PathBuf};

use genie_formats::htsget;
use genie_formats::http::Url;
use genie_formats::remote::Remote;

use crate::paths::file_name;

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum Location {
    File(PathBuf),
    Url(Url),
    /// A track that genie makes from the reference, with the words that name it, for example
    /// `gc 100`. It has no file.
    Made(String),
}

impl Location {
    pub fn parse(text: &str) -> Result<Self, String> {
        let text = text.trim();
        if Url::is_url(text) {
            Url::parse(text)
                .map(Self::Url)
                .map_err(|error| error.to_string())
        } else {
            Ok(Self::File(PathBuf::from(text)))
        }
    }

    pub fn name(&self) -> String {
        match self {
            Self::File(path) => file_name(path),
            Self::Url(url) => url.name(),
            Self::Made(key) => key.clone(),
        }
    }

    pub fn place(&self) -> String {
        match self {
            Self::File(path) => path
                .parent()
                .map(|folder| folder.display().to_string())
                .unwrap_or_default(),
            Self::Url(url) => url.place(),
            Self::Made(_) => String::new(),
        }
    }

    /// The reads or the variants of an `htsget` server, for an address of one.
    pub fn htsget(&self) -> Option<Result<htsget::Source, String>> {
        match self {
            Self::Url(url) if url.is_htsget() => {
                Some(htsget::Source::of(url).map_err(|error| error.to_string()))
            }
            _ => None,
        }
    }

    pub fn is_remote(&self) -> bool {
        matches!(self, Self::Url(_))
    }

    pub fn path(&self) -> Option<&Path> {
        match self {
            Self::File(path) => Some(path),
            Self::Url(_) | Self::Made(_) => None,
        }
    }

    #[must_use]
    pub fn with_suffix(&self, suffix: &str) -> Self {
        match self {
            Self::File(path) => {
                let mut text = path.as_os_str().to_owned();
                text.push(suffix);
                Self::File(PathBuf::from(text))
            }
            Self::Url(url) => Self::Url(url.with_suffix(suffix)),
            Self::Made(_) => self.clone(),
        }
    }

    /// The location of a file that this file names relative to its own folder, as a hub does.
    pub fn join(&self, relative: &str) -> Result<Self, String> {
        let relative = relative.trim();
        if Url::is_url(relative) {
            return Self::parse(relative);
        }
        match self {
            Self::Url(url) => url
                .join(relative)
                .map(Self::Url)
                .map_err(|error| error.to_string()),
            Self::File(path) => {
                let folder = path.parent().unwrap_or(Path::new(""));
                Ok(Self::File(tidy(&folder.join(relative))))
            }
            Self::Made(_) => Err(MADE.to_owned()),
        }
    }

    #[must_use]
    pub fn with_extension(&self, extension: &str) -> Self {
        match self {
            Self::File(path) => Self::File(path.with_extension(extension)),
            Self::Url(url) => Self::Url(url.with_extension(extension)),
            Self::Made(_) => self.clone(),
        }
    }

    pub fn open(&self) -> Result<Reader, String> {
        match self {
            Self::Url(url) if url.is_htsget() => Err(HTSGET.to_owned()),
            Self::File(path) => File::open(path)
                .map(Reader::File)
                .map_err(|error| format!("genie cannot open {}. {error}", self.name())),
            Self::Url(url) => Remote::open(url)
                .map(|remote| Reader::Remote(Box::new(remote)))
                .map_err(|error| error.to_string()),
            Self::Made(_) => Err(MADE.to_owned()),
        }
    }

    pub fn size(&self) -> Result<u64, String> {
        match self {
            Self::Url(url) if url.is_htsget() => Err(HTSGET.to_owned()),
            Self::File(path) => fs::metadata(path)
                .map(|metadata| metadata.len())
                .map_err(|error| format!("genie cannot open {}. {error}", self.name())),
            Self::Url(url) => Remote::open(url)
                .map(|remote| remote.size())
                .map_err(|error| error.to_string()),
            Self::Made(_) => Err(MADE.to_owned()),
        }
    }
}

/// What a track made from the reference says when something asks for its file.
const MADE: &str = "The track is made from the reference. It has no file.";
/// What an address of an `htsget` server says when something asks for its file.
const HTSGET: &str = "An htsget server gives the data of a region. It has no file.";

/// A path without its "." parts, and with each ".." part taking away the folder before it.
fn tidy(path: &Path) -> PathBuf {
    let mut tidy = PathBuf::new();
    for part in path.components() {
        match part {
            Component::CurDir => {}
            Component::ParentDir => {
                if matches!(tidy.components().next_back(), Some(Component::Normal(_))) {
                    tidy.pop();
                } else {
                    tidy.push(part);
                }
            }
            _ => tidy.push(part),
        }
    }
    tidy
}

impl From<PathBuf> for Location {
    fn from(path: PathBuf) -> Self {
        Self::File(path)
    }
}

impl fmt::Display for Location {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::File(path) => path.display().fmt(f),
            Self::Url(url) => url.fmt(f),
            Self::Made(key) => key.fmt(f),
        }
    }
}

#[derive(Debug)]
pub enum Reader {
    File(File),
    Remote(Box<Remote>),
}

impl Read for Reader {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        match self {
            Self::File(file) => file.read(buffer),
            Self::Remote(remote) => remote.read(buffer),
        }
    }
}

impl Seek for Reader {
    fn seek(&mut self, to: SeekFrom) -> io::Result<u64> {
        match self {
            Self::File(file) => file.seek(to),
            Self::Remote(remote) => remote.seek(to),
        }
    }
}

#[cfg(test)]
mod tests {
    use std::io::{Read, Seek, SeekFrom};
    use std::path::PathBuf;

    use super::Location;
    use crate::scratch::Scratch;

    #[test]
    fn locations_are_files_or_addresses() {
        let file = Location::parse(" /data/reads.bam ").unwrap();
        assert_eq!(file, Location::File(PathBuf::from("/data/reads.bam")));
        assert_eq!(file.name(), "reads.bam");
        assert!(!file.is_remote());
        assert_eq!(
            file.with_suffix(".bai"),
            Location::File(PathBuf::from("/data/reads.bam.bai"))
        );
        assert_eq!(
            file.with_extension("bai"),
            Location::File(PathBuf::from("/data/reads.bai"))
        );
        let url = Location::parse("https://example.org/x/reads.bam?k=1").unwrap();
        assert!(url.is_remote());
        assert_eq!(url.name(), "reads.bam");
        assert_eq!(
            url.with_suffix(".bai").to_string(),
            "https://example.org/x/reads.bam.bai?k=1"
        );
        assert_eq!(url.path(), None);
        assert!(Location::parse("https://user:pass@example.org/a").is_err());
    }

    #[test]
    fn relative_names_join_the_folder_of_the_file() {
        let file = Location::File(PathBuf::from("/hubs/mine/hg38/trackDb.txt"));
        assert_eq!(
            file.join("../data/./a.bb").unwrap(),
            Location::File(PathBuf::from("/hubs/mine/data/a.bb"))
        );
        assert_eq!(
            file.join(" b.bw ").unwrap(),
            Location::File(PathBuf::from("/hubs/mine/hg38/b.bw"))
        );
        assert_eq!(
            file.join("https://example.org/c.bam").unwrap().to_string(),
            "https://example.org/c.bam"
        );
        let url = Location::parse("https://example.org/hubs/x/hub.txt").unwrap();
        assert_eq!(
            url.join("../y/genomes.txt").unwrap().to_string(),
            "https://example.org/hubs/y/genomes.txt"
        );
        assert!(url.join("https://user:pass@example.org/a").is_err());
    }

    #[test]
    fn local_locations_open_readers() {
        let scratch = Scratch::new("location");
        let path = scratch.file("a.txt", "hello world");
        let location = Location::File(path.clone());
        assert_eq!(location.size(), Ok(11));
        assert_eq!(location.path(), Some(path.as_path()));
        let mut reader = location.open().unwrap();
        reader.seek(SeekFrom::Start(6)).unwrap();
        let mut text = String::new();
        reader.read_to_string(&mut text).unwrap();
        assert_eq!(text, "world");
        assert!(location.with_suffix(".missing").open().is_err());
    }

    /// An address of an `htsget` server has the ID as its name, and it has no file. So nothing
    /// looks for an index beside it.
    #[test]
    fn htsget_addresses_have_no_file() {
        let address = "htsget://example.org/v1/reads/NA12878";
        let location = Location::parse(address).unwrap();
        assert_eq!(
            (location.name(), location.to_string()),
            ("NA12878".into(), address.into())
        );
        assert!(location.is_remote() && location.htsget().unwrap().is_ok());
        assert_eq!(location.size(), Err(super::HTSGET.to_owned()));
        assert!(location.with_suffix(".bai").open().is_err());
        assert!(
            Location::parse("htsget://example.org/x")
                .unwrap()
                .htsget()
                .unwrap()
                .is_err()
        );
        assert!(
            Location::parse("https://example.org/reads/x")
                .unwrap()
                .htsget()
                .is_none()
        );
    }

    #[test]
    fn missing_files_name_themselves_in_errors() {
        let scratch = Scratch::new("location-missing");
        let path = scratch.file("a.txt", "x").with_file_name("gone.bed");
        let location = Location::File(path);
        let opened = location.open().err().unwrap();
        assert!(
            opened.starts_with("genie cannot open gone.bed. "),
            "{opened}"
        );
        let sized = location.size().unwrap_err();
        assert!(sized.starts_with("genie cannot open gone.bed. "), "{sized}");
    }
}
