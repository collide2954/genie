//! The scores that AlphaMissense gives to changes of one base, from the bigWig files of UCSC. There
//! is a file for each new base. It has a score at the positions where the new base changes the
//! amino acid. The scores are from Google DeepMind, with the license CC BY 4.0.

use std::collections::HashMap;
use std::io::BufReader;
use std::sync::{Arc, Mutex, PoisonError};

use genie_core::{Region, same_contig};
use genie_formats::bbi::Index;

use crate::location::Location;

/// The name of the scores in a card.
pub const NAME: &str = "AlphaMissense";
/// A score under the first limit is likely benign, and a score over the second one is likely
/// pathogenic. The limits come from the authors of the scores.
const LIMITS: (f64, f64) = (0.34, 0.564);

/// The folder at UCSC with the scores of a genome. Nothing for a genome without scores.
pub fn folder(genome: &str) -> Option<&'static str> {
    match genome {
        "hg38" => Some("https://hgdownload.soe.ucsc.edu/gbdb/hg38/alphaMissense"),
        "hg19" => Some("https://hgdownload.soe.ucsc.edu/gbdb/hg19/alphaMissense"),
        _ => None,
    }
}

/// The new base of an allele in lower case, as the names of the files have it. Nothing for an
/// allele that does not change one base into another one.
pub fn new_base(reference: &str, alternate: &str) -> Option<char> {
    let base = |text: &str| {
        let mut letters = text.chars();
        let letter = letters.next()?.to_ascii_lowercase();
        ("acgt".contains(letter) && letters.next().is_none()).then_some(letter)
    };
    let (old, new) = (base(reference)?, base(alternate)?);
    (old != new).then_some(new)
}

/// The line of a card about a score, for example "AlphaMissense: 0.831 · likely pathogenic".
pub fn line(name: &str, score: Option<f64>) -> String {
    let Some(score) = score else {
        return format!("{name}: no score for this change");
    };
    let class = if score < LIMITS.0 {
        "likely benign"
    } else if score > LIMITS.1 {
        "likely pathogenic"
    } else {
        "ambiguous"
    };
    format!("{name}: {score:.3} · {class}")
}

/// A bigWig file with its index.
#[derive(Debug)]
struct File {
    location: Location,
    index: Index,
}

/// The files of a folder. A file opens for the first score that genie needs from it. Then genie
/// keeps its index.
#[derive(Debug)]
pub struct Scores {
    folder: String,
    files: Mutex<HashMap<char, Arc<File>>>,
}

impl Scores {
    pub fn new(folder: &str) -> Self {
        Self {
            folder: folder.to_owned(),
            files: Mutex::default(),
        }
    }

    fn file(&self, base: char) -> Result<Arc<File>, String> {
        let files = || self.files.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some(file) = files().get(&base) {
            return Ok(Arc::clone(file));
        }
        let location = Location::parse(&format!("{}/{base}.bw", self.folder))?;
        let mut reader = BufReader::new(location.open()?);
        let index = Index::read(&mut reader).map_err(|error| error.to_string())?;
        let file = Arc::new(File { location, index });
        files().insert(base, Arc::clone(&file));
        Ok(file)
    }

    /// The score of the change of the base at a position, from 0, into a new base. Nothing for a
    /// change that has no score.
    pub fn score(&self, contig: &str, position: u64, base: char) -> Result<Option<f64>, String> {
        let file = self.file(base)?;
        let names = file.index.names();
        let Some(name) = names.iter().find(|name| same_contig(name, contig)) else {
            return Ok(None);
        };
        let region = Region::between(position, position + 1);
        let mut reader = BufReader::new(file.location.open()?);
        let found = file
            .index
            .cut(&mut reader, name, region, (1, 1))
            .map_err(|error| error.to_string())?;
        // The files have 32-bit numbers. Four places are enough to compare a score with a limit.
        let rounded = |value: f32| (f64::from(value) * 10_000.0).round() / 10_000.0;
        Ok(found.first().map(|summary| rounded(summary.max)))
    }
}

#[cfg(test)]
mod tests {
    use std::fs;
    use std::io::BufReader;
    use std::path::PathBuf;

    use genie_core::Region;
    use genie_formats::bbi::Index;

    use super::{Scores, folder, line, new_base};
    use crate::scratch::Scratch;

    #[test]
    fn changes_of_one_base_have_a_new_base() {
        assert_eq!(new_base("A", "G"), Some('g'));
        assert_eq!(new_base("c", "T"), Some('t'));
        for (reference, alternate) in [
            ("A", "A"),
            ("A", "a"),
            ("A", "GT"),
            ("AC", "G"),
            ("A", ""),
            ("N", "G"),
            ("A", "<DEL>"),
            ("A", "*"),
        ] {
            assert_eq!(
                new_base(reference, alternate),
                None,
                "{reference} {alternate}"
            );
        }
    }

    /// A score on a limit is ambiguous, as in the files of the authors.
    #[test]
    fn lines_name_the_class_of_a_score() {
        let words = |score| line("AlphaMissense", Some(score));
        assert_eq!(words(0.3399), "AlphaMissense: 0.340 · likely benign");
        assert_eq!(words(0.34), "AlphaMissense: 0.340 · ambiguous");
        assert_eq!(words(0.564), "AlphaMissense: 0.564 · ambiguous");
        assert_eq!(words(0.5641), "AlphaMissense: 0.564 · likely pathogenic");
        assert_eq!(
            line("AlphaMissense T", None),
            "AlphaMissense T: no score for this change"
        );
    }

    #[test]
    fn human_genomes_have_scores() {
        for genome in ["hg38", "hg19"] {
            assert!(folder(genome).unwrap().contains(genome));
        }
        assert_eq!(folder("hs1"), None);
    }

    /// The scores come from the file of the new base, by each name of the contig.
    #[test]
    fn scores_come_from_the_file_of_the_new_base() {
        let data =
            PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../genie-formats/tests/data/signal.bw");
        let mut reader = BufReader::new(fs::File::open(&data).unwrap());
        let index = Index::read(&mut reader).unwrap();
        let name = index.names()[0].clone();
        let whole = Region::between(0, 1_000_000);
        let values = index
            .cut(&mut reader, &name, whole, (10_000_000, 1))
            .unwrap();
        let (first, last) = (values[0], values[values.len() - 1]);

        let scratch = Scratch::new("missense");
        let copy = scratch.file("g.bw", fs::read(&data).unwrap());
        let scores = Scores::new(copy.parent().unwrap().to_str().unwrap());
        for value in [first, last] {
            let found = scores
                .score(&name, value.span.start(), 'g')
                .unwrap()
                .unwrap();
            assert!((found - f64::from(value.max)).abs() < 0.0001, "{found}");
        }
        let bare = name.trim_start_matches("chr");
        assert!(
            scores
                .score(bare, first.span.start(), 'g')
                .unwrap()
                .is_some()
        );
        assert_eq!(scores.score("chrNone", 5, 'g'), Ok(None));
        assert_eq!(scores.score(&name, last.span.end() + 5, 'g'), Ok(None));
        assert!(
            scores.score(&name, first.span.start(), 't').is_err(),
            "no file"
        );
        // genie keeps the index, so the file opens one time.
        assert_eq!(scores.files.lock().unwrap().len(), 1);
    }
}
