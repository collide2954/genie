//! Copies of track files from the web that stay on this computer. Their tracks open without a
//! network. Somebody asks for each copy, so the limit of the cache does not remove them.

use std::fs::{self, File, OpenOptions};
use std::io::{self, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};

use genie_formats::http;

use crate::genome::STOPPED;
use crate::location::Location;
use crate::prepare;
use crate::track::{self, Prepared, Source, Typed};

const ROOT: &str = "kept";
const DATA: &str = "data";
/// The size of the whole file, beside the part of it that is here.
const SIZE: &str = "size.txt";
const INDEXES: [&str; 4] = ["bai", "csi", "crai", "tbi"];
const BLOCK: usize = 1 << 20;

/// A track that somebody wants a copy of, with the size of its files.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Wanted {
    pub location: Location,
    pub size: u64,
    typed: Option<Typed>,
    /// The file with the data and its size. It is on the web, or in the cache when genie made an
    /// index for it.
    data: (Location, u64),
    /// The index, its size and the end of its name.
    index: Option<(Location, u64, String)>,
}

/// True for a track from the web whose file can have a copy.
pub fn can_keep(source: &Source) -> bool {
    source.location.is_remote() && source.location.htsget().is_none() && !is_copy(source)
}

/// True for a track that reads its copy.
pub fn is_copy(source: &Source) -> bool {
    let folder = source.data().path().and_then(Path::parent);
    let root = folder.and_then(Path::parent).and_then(Path::file_name);
    source.location.is_remote() && root.is_some_and(|root| root == ROOT)
}

fn folder(cache: &Path, location: &Location) -> PathBuf {
    let key = prepare::hash(&[location.to_string().into_bytes()]);
    cache.join(ROOT).join(key)
}

/// The copy of a file from the web.
pub fn find(cache: Option<&Path>, location: &Location) -> Option<Prepared> {
    if !location.is_remote() {
        return None;
    }
    let data = folder(cache?, location).join(DATA);
    let index = INDEXES.iter().map(|end| data.with_extension(end));
    let index = index.into_iter().find(|index| index.is_file());
    data.is_file().then(|| Prepared {
        data: Location::File(data),
        index: index.map(Location::File),
    })
}

/// Opens a track from its copy, or from the web when it has none.
pub fn open(location: Location, cache: Option<&Path>) -> Result<Source, String> {
    let copy = find(cache, &location);
    track::open_with(location, copy)
}

/// Opens a track of a hub from its copy, or from the web when it has none.
pub fn open_typed(
    location: Location,
    typed: Typed,
    index: Option<&Location>,
    cache: Option<&Path>,
) -> Result<Source, String> {
    let copy = find(cache, &location);
    track::open_typed(location, typed, index, copy)
}

/// Finds the files of a track and their sizes. A hub can give the type and the index.
pub fn measure(
    source: &Source,
    typed: Option<Typed>,
    index: Option<&Location>,
) -> Result<Wanted, String> {
    let data = source.data().clone();
    let size = data.size()?;
    let made = data.path().and_then(prepare::index_beside);
    let places: Vec<Location> = match (index, made) {
        (Some(index), _) => vec![index.clone()],
        (None, Some(made)) => vec![Location::File(made)],
        (None, None) => source.indexes(),
    };
    let found = places.into_iter().find_map(|place| {
        let size = place.size().ok()?;
        let name = place.name();
        let end = INDEXES.iter().find(|end| name.ends_with(*end))?;
        Some((place, size, (*end).to_owned()))
    });
    // Without its index, the whole download would be for nothing.
    if found.is_none() && source.needs_index() {
        return Err(format!("The index of {} cannot be read.", source.name));
    }
    Ok(Wanted {
        location: source.location.clone(),
        size: size + found.as_ref().map_or(0, |(_, size, _)| *size),
        typed,
        data: (data, size),
        index: found,
    })
}

/// Copies the files of a track to this computer, and opens the track from its copy. A copy that
/// stopped goes on from where it was, unless the file has another size now.
pub fn keep(
    wanted: &Wanted,
    cache: &Path,
    stop: &AtomicBool,
    progress: &mut dyn FnMut(u64),
) -> Result<Source, String> {
    let name = wanted.location.name();
    let failed = |error: io::Error| match error.kind() {
        io::ErrorKind::Interrupted => STOPPED.to_owned(),
        _ => format!("genie cannot copy {name}. {error}"),
    };
    let folder = folder(cache, &wanted.location);
    let partial = folder.with_extension("partial");
    let size = wanted.size.to_string();
    if fs::read_to_string(partial.join(SIZE)).ok().as_deref() != Some(&size) {
        let _ = fs::remove_dir_all(&partial);
        fs::create_dir_all(&partial).map_err(failed)?;
        fs::write(partial.join(SIZE), &size).map_err(failed)?;
    }
    let data = partial.join(DATA);
    let (from, bytes) = &wanted.data;
    copy(from, &data, stop, progress).map_err(failed)?;
    let mut whole = fs::metadata(&data).map_err(failed)?.len() == *bytes;
    if let Some((from, size, end)) = &wanted.index {
        let index = data.with_extension(end);
        copy(from, &index, stop, &mut |done| progress(bytes + done)).map_err(failed)?;
        whole &= fs::metadata(&index).map_err(failed)?.len() == *size;
    }
    if !whole {
        let _ = fs::remove_dir_all(&partial);
        return Err(format!("The file {name} changed during the download."));
    }
    fs::remove_file(partial.join(SIZE)).map_err(failed)?;
    let _ = fs::remove_dir_all(&folder);
    fs::rename(&partial, &folder).map_err(failed)?;
    let location = wanted.location.clone();
    let opened = match wanted.typed {
        Some(typed) => open_typed(location, typed, None, Some(cache)),
        None => open(location, Some(cache)),
    };
    if opened.is_err() {
        let _ = fs::remove_dir_all(&folder);
    }
    opened
}

/// Copies a file from the web or from this computer, from where the copy of it ends.
fn copy(
    from: &Location,
    to: &Path,
    stop: &AtomicBool,
    progress: &mut dyn FnMut(u64),
) -> io::Result<()> {
    let mut file = OpenOptions::new().create(true).append(true).open(to)?;
    let mut write = |bytes: &[u8]| {
        if stop.load(Ordering::Relaxed) {
            return Err(io::ErrorKind::Interrupted.into());
        }
        file.write_all(bytes)
    };
    let start = fs::metadata(to)?.len();
    if let Location::Url(url) = from {
        let done = http::download(url, start, &mut write, |done, _| progress(done));
        done.map_err(|error| match error {
            genie_formats::Error::Io(error) => error,
            error => io::Error::other(error.to_string()),
        })?;
        return file.sync_all();
    }
    let mut reader = File::open(from.path().ok_or(io::ErrorKind::NotFound)?)?;
    reader.seek(SeekFrom::Start(start))?;
    let (mut block, mut done) = (vec![0; BLOCK], start);
    loop {
        let count = reader.read(&mut block)?;
        if count == 0 {
            return file.sync_all();
        }
        write(&block[..count])?;
        done += count as u64;
        progress(done);
    }
}

/// Removes the copy of a track.
pub fn remove(cache: &Path, location: &Location) -> io::Result<()> {
    fs::remove_dir_all(folder(cache, location))
}

/// The size of the copies that no open track reads, with the parts of stopped downloads.
pub fn unused(cache: &Path, used: &[PathBuf]) -> u64 {
    let copies = prepare::made(&cache.join(ROOT)).into_iter();
    copies
        .filter(|path| !prepare::is_in_use(path, used))
        .map(|path| prepare::size(&path))
        .sum()
}

/// Removes the copies that no open track reads. Gives the bytes that this frees.
pub fn clear(cache: &Path, used: &[PathBuf]) -> u64 {
    let copies = prepare::made(&cache.join(ROOT)).into_iter();
    copies
        .filter(|path| !prepare::is_in_use(path, used))
        .map(|path| prepare::remove(&path))
        .sum()
}

#[cfg(test)]
mod tests {
    use std::fs;
    use std::path::{Path, PathBuf};
    use std::sync::atomic::AtomicBool;

    use super::{
        Wanted, can_keep, clear, find, folder, is_copy, keep, measure, open, open_typed, unused,
    };
    use crate::genome::STOPPED;
    use crate::location::Location;
    use crate::prepare::{self, Check};
    use crate::scratch::{Scratch, read};
    use crate::server::{Server, serve};
    use crate::track::{Prepared, Source, Typed};

    fn fixture(name: &str) -> Vec<u8> {
        let folder = Path::new(env!("CARGO_MANIFEST_DIR")).join("../genie-formats/tests/data");
        fs::read(folder.join(name)).unwrap()
    }

    fn cache(scratch: &Scratch) -> PathBuf {
        scratch.file("marker", "").parent().unwrap().join("cache")
    }

    fn at(server: &Server, path: &str) -> Location {
        Location::parse(&server.url(path)).unwrap()
    }

    fn take(wanted: &Wanted, cache: &Path) -> Result<Source, String> {
        keep(wanted, cache, &AtomicBool::new(false), &mut |_| {})
    }

    /// A copy has the data and the index of a file. Its track opens when the server is away.
    #[test]
    fn copies_open_without_a_server() {
        let scratch = Scratch::new("kept-open");
        let cache = cache(&scratch);
        let (calls, index) = (fixture("variants.vcf.gz"), fixture("variants.vcf.gz.tbi"));
        let sizes = (calls.len() as u64, index.len() as u64);
        let server = serve(vec![
            ("/variants.vcf.gz".to_owned(), calls),
            ("/variants.vcf.gz.tbi".to_owned(), index),
        ]);
        let location = at(&server, "/variants.vcf.gz");
        let source = open(location.clone(), Some(&cache)).unwrap();
        assert!(can_keep(&source) && !is_copy(&source));
        let wanted = measure(&source, None, None).unwrap();
        assert_eq!(wanted.size, sizes.0 + sizes.1);
        let mut shares = Vec::new();
        let kept = keep(&wanted, &cache, &AtomicBool::new(false), &mut |done| {
            shares.push(done);
        });
        let kept = kept.unwrap();
        assert_eq!(shares, [sizes.0, sizes.0 + sizes.1]);
        assert!(is_copy(&kept) && !can_keep(&kept));
        assert_eq!(
            (&kept.location, kept.name.as_str()),
            (&location, "variants.vcf.gz")
        );
        // No server answers at this address, so all that opens comes from the copy.
        let away = Location::parse("http://127.0.0.1:9/variants.vcf.gz").unwrap();
        fs::rename(folder(&cache, &location), folder(&cache, &away)).unwrap();
        let again = open(away.clone(), Some(&cache)).unwrap();
        assert!(is_copy(&again));
        assert_eq!(again.contigs(), source.contigs());
        assert!(open(away, None).is_err());
    }

    /// A download that stopped goes on from its last byte. A file with another size starts again.
    #[test]
    fn stopped_copies_go_on() {
        let scratch = Scratch::new("kept-stop");
        let cache = cache(&scratch);
        let bytes = fixture("signal.bw");
        let server = serve(vec![("/signal.bw".to_owned(), bytes.clone())]);
        let source = open(at(&server, "/signal.bw"), None).unwrap();
        let wanted = measure(&source, None, None).unwrap();
        assert_eq!(wanted.size, bytes.len() as u64);
        let stopped = keep(&wanted, &cache, &AtomicBool::new(true), &mut |_| {});
        assert_eq!(stopped.err().as_deref(), Some(STOPPED));
        assert_eq!(find(Some(&cache), &wanted.location), None);
        let partial = folder(&cache, &wanted.location).with_extension("partial");
        // The part that is here has other bytes, which show that it stays.
        let mut part = bytes[..64].to_vec();
        part[60] ^= 0xFF;
        fs::write(partial.join("data"), &part).unwrap();
        let mut shares = Vec::new();
        let kept = keep(&wanted, &cache, &AtomicBool::new(false), &mut |done| {
            shares.push(done);
        });
        drop(kept);
        assert_eq!(shares, [bytes.len() as u64]);
        fs::create_dir_all(&partial).unwrap();
        fs::write(partial.join("data"), &part).unwrap();
        fs::write(partial.join("size.txt"), "7").unwrap();
        take(&wanted, &cache).unwrap();
        let copy = find(Some(&cache), &wanted.location).unwrap();
        assert_eq!(copy.index, None);
        assert_eq!(fs::read(copy.data.path().unwrap()).unwrap(), bytes);
        assert!(!partial.exists());
    }

    /// A file that is not the one that genie measured gives an error and no copy.
    #[test]
    fn changed_files_give_no_copy() {
        let scratch = Scratch::new("kept-changed");
        let cache = cache(&scratch);
        let bytes = fixture("signal.bw");
        let server = serve(vec![("/signal.bw".to_owned(), bytes)]);
        let source = open(at(&server, "/signal.bw"), None).unwrap();
        let mut wanted = measure(&source, None, None).unwrap();
        wanted.data.1 += 5;
        let error = take(&wanted, &cache).err().unwrap();
        assert_eq!(error, "The file signal.bw changed during the download.");
        assert_eq!(find(Some(&cache), &wanted.location), None);
        assert_eq!(unused(&cache, &[]), 0);
    }

    /// A web file without an index has its index in the cache. The copy takes both files.
    #[test]
    fn copies_have_the_index_that_genie_made() {
        let scratch = Scratch::new("kept-made");
        let cache = cache(&scratch);
        let bam = scratch.bam("reads.bam", ("chr1", 1_000), &[read("one", 100, 50, 0)]);
        let server = serve(vec![("/reads.bam".to_owned(), fs::read(bam).unwrap())]);
        let location = at(&server, "/reads.bam");
        let Ok(Check::Needs(work)) = prepare::check(&location, Some(&cache)) else {
            panic!("expected work");
        };
        let stop = AtomicBool::new(false);
        let made = prepare::run(&work, &cache, &mut |_, _| {}, &stop).unwrap();
        let source = crate::track::open_with(location.clone(), Some(made)).unwrap();
        assert!(can_keep(&source));
        let wanted = measure(&source, None, None).unwrap();
        assert!(is_copy(&take(&wanted, &cache).unwrap()));
        let Prepared { data, index } = find(Some(&cache), &location).unwrap();
        assert!(data.path().unwrap().is_file() && index.unwrap().path().unwrap().is_file());
        prepare::clear(&cache, &[]);
        assert!(is_copy(&open(location, Some(&cache)).unwrap()));
    }

    /// A file whose index is away has no size, so nothing downloads.
    #[test]
    fn files_need_their_index() {
        let scratch = Scratch::new("kept-index");
        let server = serve(vec![(
            "/variants.vcf.gz".to_owned(),
            fixture("variants.vcf.gz"),
        )]);
        let index = scratch.file("other.tbi", fixture("variants.vcf.gz.tbi"));
        let location = at(&server, "/variants.vcf.gz");
        let copy = Prepared {
            data: location.clone(),
            index: Some(index.into()),
        };
        let source = crate::track::open_with(location, Some(copy)).unwrap();
        let error = measure(&source, None, None).err().unwrap();
        assert_eq!(error, "The index of variants.vcf.gz cannot be read.");
    }

    /// The type and the index of a track hub open the copy too.
    #[test]
    fn hub_tracks_have_copies() {
        let scratch = Scratch::new("kept-hub");
        let cache = cache(&scratch);
        let server = serve(vec![
            ("/data/17".to_owned(), fixture("variants.vcf.gz")),
            ("/other/17.tbi".to_owned(), fixture("variants.vcf.gz.tbi")),
        ]);
        let (location, index) = (at(&server, "/data/17"), at(&server, "/other/17.tbi"));
        let source = open_typed(location.clone(), Typed::Vcf, Some(&index), Some(&cache)).unwrap();
        let wanted = measure(&source, Some(Typed::Vcf), Some(&index)).unwrap();
        assert!(is_copy(&take(&wanted, &cache).unwrap()));
        let again = open_typed(location, Typed::Vcf, Some(&index), Some(&cache));
        assert!(is_copy(&again.unwrap()));
    }

    /// The copies of open tracks stay when the others go.
    #[test]
    fn copies_in_use_stay() {
        let scratch = Scratch::new("kept-clear");
        let cache = cache(&scratch);
        let bytes = fixture("signal.bw");
        let size = bytes.len() as u64;
        let server = serve(vec![
            ("/a.bw".to_owned(), bytes.clone()),
            ("/b.bw".to_owned(), bytes),
        ]);
        let kept = |path: &str| {
            let source = open(at(&server, path), None).unwrap();
            take(&measure(&source, None, None).unwrap(), &cache).unwrap()
        };
        let (a, b) = (kept("/a.bw"), kept("/b.bw"));
        let used = [a.data().path().unwrap().to_owned()];
        assert_eq!(
            (unused(&cache, &[]), unused(&cache, &used)),
            (2 * size, size)
        );
        assert_eq!(clear(&cache, &used), size);
        assert!(find(Some(&cache), &a.location).is_some());
        assert_eq!(find(Some(&cache), &b.location), None);
        super::remove(&cache, &a.location).unwrap();
        assert_eq!(find(Some(&cache), &a.location), None);
    }

    /// Files of this computer and the tracks of an `htsget` server have no copy.
    #[test]
    fn local_files_have_no_copy() {
        let scratch = Scratch::new("kept-local");
        let file = scratch.file("genes.bed", "chr1\t0\t10\n");
        let source = open(file.clone().into(), Some(&cache(&scratch))).unwrap();
        assert!(!can_keep(&source) && !is_copy(&source));
        assert_eq!(find(Some(&cache(&scratch)), &file.into()), None);
    }
}
