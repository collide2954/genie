use std::env;
use std::ffi::OsString;
use std::fs::{self, File};
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::sync::OnceLock;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{Duration, SystemTime};

/// The name of the folders of genie.
pub const APP: &str = "genie";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    Cache,
    Config,
}

pub fn cache_dir() -> Option<PathBuf> {
    place(Kind::Cache)
}

pub fn config_dir() -> Option<PathBuf> {
    place(Kind::Config)
}

/// The folder of genie for a kind of files. Each run of the tests has folders of its own, so that
/// the tests never read or change the files of the user.
fn place(kind: Kind) -> Option<PathBuf> {
    if cfg!(test) {
        let name = match kind {
            Kind::Cache => "cache",
            Kind::Config => "config",
        };
        return Some(test_run().join(name));
    }
    folder(kind, env::consts::OS, |key: &str| env::var_os(key))
}

/// The temporary folder of this run of the tests, with the number of its process as the name. The
/// first use removes an earlier folder with this number, and the old folders of other runs.
fn test_run() -> &'static Path {
    static RUN: OnceLock<PathBuf> = OnceLock::new();
    RUN.get_or_init(|| {
        let runs = env::temp_dir().join("genie-tests");
        let run = runs.join(std::process::id().to_string());
        let _ = fs::remove_dir_all(&run);
        sweep(&runs, SystemTime::now());
        run
    })
}

/// Removes the folders in runs that are more than a day old. Runs of the tests at the same time
/// keep their folders.
fn sweep(runs: &Path, now: SystemTime) {
    let Ok(entries) = fs::read_dir(runs) else {
        return;
    };
    for entry in entries.flatten() {
        let old = entry
            .metadata()
            .and_then(|metadata| metadata.modified())
            .is_ok_and(|modified| {
                now.duration_since(modified)
                    .is_ok_and(|age| age > Duration::from_hours(24))
            });
        if old {
            let _ = fs::remove_dir_all(entry.path());
        }
    }
}

pub fn appimage_folder() -> Option<PathBuf> {
    launched_from(|key: &str| env::var_os(key))
}

fn launched_from(var: impl Fn(&str) -> Option<OsString>) -> Option<PathBuf> {
    var("APPIMAGE")?;
    var("OWD").map(PathBuf::from)
}

/// Whether a path has one of some extensions, in upper or lower case.
pub fn has_extension(path: &Path, known: &[&str]) -> bool {
    path.extension().is_some_and(|extension| {
        known
            .iter()
            .any(|known| extension.eq_ignore_ascii_case(known))
    })
}

pub fn file_name(path: &Path) -> String {
    path.file_name().map_or_else(
        || path.display().to_string(),
        |name| name.to_string_lossy().into_owned(),
    )
}

pub fn replace(path: &Path, text: &str) -> io::Result<()> {
    static COUNT: AtomicU64 = AtomicU64::new(0);
    let mut name = path.file_name().map(OsString::from).unwrap_or_default();
    let count = COUNT.fetch_add(1, Ordering::Relaxed);
    name.push(format!(".{}.{count}.tmp", std::process::id()));
    let temporary = path.with_file_name(name);
    let result = File::create(&temporary)
        .and_then(|mut file| {
            file.write_all(text.as_bytes())?;
            file.sync_all()
        })
        .and_then(|()| fs::rename(&temporary, path));
    if result.is_err() {
        let _ = fs::remove_file(&temporary);
    }
    result
}

fn folder(kind: Kind, os: &str, var: impl Fn(&str) -> Option<OsString>) -> Option<PathBuf> {
    let home = || var("HOME").map(PathBuf::from);
    let base = match (os, kind) {
        ("windows", Kind::Cache) => PathBuf::from(var("LOCALAPPDATA")?),
        ("windows", Kind::Config) => PathBuf::from(var("APPDATA")?),
        ("macos", Kind::Cache) => home()?.join("Library").join("Caches"),
        ("macos", Kind::Config) => home()?.join("Library").join("Application Support"),
        (_, kind) => {
            let (variable, fallback) = match kind {
                Kind::Cache => ("XDG_CACHE_HOME", ".cache"),
                Kind::Config => ("XDG_CONFIG_HOME", ".config"),
            };
            var(variable)
                .map(PathBuf::from)
                .filter(|path| path.has_root())
                .or_else(|| Some(home()?.join(fallback)))?
        }
    };
    Some(base.join(APP))
}

#[cfg(test)]
mod tests {
    use std::ffi::OsString;
    use std::fs;
    use std::path::{Path, PathBuf};
    use std::time::{Duration, SystemTime};

    use super::{Kind, folder, launched_from, replace, sweep};
    use crate::scratch::Scratch;

    fn names(folder: &Path) -> Vec<OsString> {
        let mut names: Vec<OsString> = fs::read_dir(folder)
            .unwrap()
            .map(|entry| entry.unwrap().file_name())
            .collect();
        names.sort();
        names
    }

    /// The cache and the settings of a run of the tests are in a temporary folder of that run.
    /// The tests then never read or change the folders of the user.
    #[test]
    fn tests_keep_their_files_away_from_the_user() {
        let run = std::env::temp_dir()
            .join("genie-tests")
            .join(std::process::id().to_string());
        for (folder, kind) in [
            (super::cache_dir(), Kind::Cache),
            (super::config_dir(), Kind::Config),
        ] {
            let folder = folder.unwrap();
            assert!(folder.starts_with(&run), "{}", folder.display());
            let user = super::folder(kind, std::env::consts::OS, |key: &str| {
                std::env::var_os(key)
            });
            if let Some(user) = user {
                assert!(!folder.starts_with(&user), "{}", folder.display());
            }
        }
    }

    /// A run of the tests removes the folders of other runs when they are more than a day old.
    /// A run at the same time keeps its folder.
    #[test]
    fn old_folders_of_other_runs_of_the_tests_go_away() {
        let scratch = Scratch::new("test-runs");
        let runs = scratch.file("unused", "").with_file_name("genie-tests");
        let other = runs.join("1");
        fs::create_dir_all(other.join("cache")).unwrap();
        sweep(&runs, SystemTime::now());
        assert!(other.join("cache").is_dir());
        sweep(&runs, SystemTime::now() + Duration::from_hours(25));
        assert!(!other.exists());
        assert!(runs.is_dir());
    }

    #[test]
    fn replacing_a_file_leaves_only_the_new_text() {
        let scratch = Scratch::new("replace");
        let path = scratch.file("last.genie", "old");
        replace(&path, "new").unwrap();
        assert_eq!(fs::read_to_string(&path).unwrap(), "new");
        let fresh = path.with_file_name("fresh.genie");
        replace(&fresh, "first").unwrap();
        assert_eq!(fs::read_to_string(&fresh).unwrap(), "first");
        let folder = path.parent().unwrap();
        assert_eq!(names(folder), ["fresh.genie", "last.genie"]);
    }

    #[test]
    fn failed_replaces_leave_no_temporary_file() {
        let scratch = Scratch::new("replace-fail");
        let marker = scratch.file("marker", "");
        let folder = marker.parent().unwrap();
        let taken = folder.join("taken");
        fs::create_dir(&taken).unwrap();
        fs::write(taken.join("inside"), "").unwrap();
        assert!(replace(&taken, "text").is_err());
        assert_eq!(names(folder), ["marker", "taken"]);
    }

    fn cache_dir_for(os: &str, var: impl Fn(&str) -> Option<OsString>) -> Option<PathBuf> {
        folder(Kind::Cache, os, var)
    }

    #[test]
    fn config_follows_each_platform() {
        let windows = folder(
            Kind::Config,
            "windows",
            lookup(&[("APPDATA", "C:/Users/a/AppData/Roaming")]),
        );
        assert_eq!(
            windows,
            Some(PathBuf::from("C:/Users/a/AppData/Roaming").join("genie"))
        );
        let macos = folder(Kind::Config, "macos", lookup(&[("HOME", "/Users/a")]));
        assert_eq!(
            macos,
            Some(PathBuf::from("/Users/a/Library/Application Support/genie"))
        );
        let xdg = folder(
            Kind::Config,
            "linux",
            lookup(&[("XDG_CONFIG_HOME", "/x"), ("HOME", "/home/a")]),
        );
        assert_eq!(xdg, Some(PathBuf::from("/x/genie")));
        let home = folder(Kind::Config, "linux", lookup(&[("HOME", "/home/a")]));
        assert_eq!(home, Some(PathBuf::from("/home/a/.config/genie")));
    }

    fn lookup(pairs: &[(&str, &str)]) -> impl Fn(&str) -> Option<OsString> {
        let pairs: Vec<(String, String)> = pairs
            .iter()
            .map(|(key, value)| ((*key).to_owned(), (*value).to_owned()))
            .collect();
        move |key: &str| {
            pairs
                .iter()
                .find(|(name, _)| name == key)
                .map(|(_, value)| OsString::from(value))
        }
    }

    #[test]
    fn windows_uses_local_app_data() {
        let path = cache_dir_for(
            "windows",
            lookup(&[("LOCALAPPDATA", "C:/Users/a/AppData/Local")]),
        );
        assert_eq!(
            path,
            Some(PathBuf::from("C:/Users/a/AppData/Local").join("genie"))
        );
    }

    #[test]
    fn macos_uses_library_caches() {
        let path = cache_dir_for("macos", lookup(&[("HOME", "/Users/a")]));
        assert_eq!(path, Some(PathBuf::from("/Users/a/Library/Caches/genie")));
    }

    #[test]
    fn linux_prefers_xdg_cache_home() {
        let path = cache_dir_for(
            "linux",
            lookup(&[("XDG_CACHE_HOME", "/x"), ("HOME", "/home/a")]),
        );
        assert_eq!(path, Some(PathBuf::from("/x/genie")));
        let path = cache_dir_for("linux", lookup(&[("HOME", "/home/a")]));
        assert_eq!(path, Some(PathBuf::from("/home/a/.cache/genie")));
    }

    #[test]
    fn missing_variables_give_no_folder() {
        assert_eq!(cache_dir_for("windows", lookup(&[])), None);
        assert_eq!(cache_dir_for("linux", lookup(&[])), None);
    }

    #[test]
    fn appimages_go_back_to_the_folder_they_were_run_from() {
        let appimage = lookup(&[
            ("APPIMAGE", "/apps/genie.AppImage"),
            ("OWD", "/home/a/data"),
        ]);
        assert_eq!(launched_from(appimage), Some(PathBuf::from("/home/a/data")));
        assert_eq!(launched_from(lookup(&[("OWD", "/home/a/data")])), None);
        assert_eq!(
            launched_from(lookup(&[("APPIMAGE", "/apps/genie.AppImage")])),
            None
        );
    }
}
