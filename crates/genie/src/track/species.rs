//! Tracks of the bases of other species under the reference, from bigMaf files and MAF files.

use std::collections::HashMap;
use std::io::{BufRead, BufReader};
use std::sync::Arc;

use genie_core::species::{Builder, Comparison, Order};
use genie_core::{Region, taxa};
use genie_formats::table::Table;
use genie_formats::{bbi, gzip, maf};
use genie_render::species::Row;

use super::{Loaded, PLAIN_LIMIT, is_compressed};
use crate::location::Location;

/// The widest view that shows the species of a bigMaf file on this computer.
const BIG_SPAN: u64 = 200_000;
/// The widest view that shows the species of a bigMaf file on the web.
const WEB_SPAN: u64 = 30_000;

/// The blocks of a multiple alignment, from a bigMaf file or from a MAF file in memory.
#[derive(Debug)]
pub enum SpeciesFile {
    Big { index: bbi::Index, remote: bool },
    Table { table: Table<Arc<str>> },
}

impl SpeciesFile {
    /// Reads a MAF file, plain or compressed, of 50 MB or less.
    pub fn open(location: &Location, name: &str) -> Result<Self, String> {
        if location.size()? > PLAIN_LIMIT {
            return Err(format!(
                "The file {name} is larger than 50 MB. Make a bigMaf file of it with mafToBigMaf \
                 and bedToBigBed."
            ));
        }
        let file = BufReader::new(location.open()?);
        let reader: Box<dyn BufRead> = if is_compressed(name) {
            Box::new(BufReader::new(gzip::Reader::new(file)))
        } else {
            Box::new(file)
        };
        let rows =
            maf::read(reader).map_err(|error| format!("The file {name} is not valid. {error}"))?;
        Ok(Self::Table {
            table: Table::new(rows),
        })
    }

    pub fn contigs(&self) -> &[String] {
        match self {
            Self::Big { index, .. } => index.names(),
            Self::Table { table } => table.contigs(),
        }
    }

    /// The widest view that shows the species. The blocks of wider views have too much data.
    pub fn span(&self) -> u64 {
        match self {
            Self::Big { remote: false, .. } => BIG_SPAN,
            Self::Big { remote: true, .. } => WEB_SPAN,
            Self::Table { .. } => u64::MAX,
        }
    }

    pub fn load(
        &self,
        location: &Location,
        (contig, region): (&str, Region),
        step: u64,
    ) -> Result<Loaded, String> {
        let mut builder = Builder::new(region, step);
        match self {
            Self::Big { index, .. } => index
                .alignments(&mut location.open()?, contig, region, |block| {
                    builder.add(block);
                })
                .map_err(|error| error.to_string())?,
            Self::Table { table } => {
                for text in table.query(contig, region) {
                    let block = maf::block(&text).map_err(|reason| reason.to_string())?;
                    if let Some(block) = block {
                        builder.add(&block);
                    }
                }
            }
        }
        Ok(Loaded::species(region, builder.finish()))
    }
}

/// The species of a track of a multiple alignment, and the ones that show.
#[derive(Debug, Clone, Default)]
pub struct Species {
    known: Order,
    /// The names for people of the known species, in the same order.
    labels: Vec<String>,
    /// The species that somebody picked. Without picks, the well-known species show.
    picked: Option<Vec<String>>,
    /// The places of the species that show in the list of the known species.
    shown: Vec<usize>,
}

impl Species {
    /// Adds the species of loaded data.
    pub fn learn(&mut self, comparison: &Comparison) {
        self.known.learn(comparison);
        self.choose();
    }

    /// Shows the species with these names in the file. Without names, the well-known species show.
    /// Species that no data gave yet also get their rows, in the order of the names.
    pub fn pick(&mut self, names: Option<Vec<String>>) {
        let names = names.filter(|names| !names.is_empty());
        if let Some(names) = &names
            && names.iter().any(|name| !self.known.names().contains(name))
        {
            self.known.expect(names);
        }
        self.picked = names.map(|names| {
            let known = self.known.names().iter();
            known.filter(|name| names.contains(name)).cloned().collect()
        });
        self.choose();
    }

    /// Finds the species that show, and the names of all species for people.
    fn choose(&mut self) {
        let names = self.known.names();
        self.labels = taxa::labels(names);
        self.shown = match &self.picked {
            Some(picked) => (0..names.len())
                .filter(|&place| picked.contains(&names[place]))
                .collect(),
            None => taxa::first(names),
        };
    }

    /// The species that somebody picked, by their names in the file.
    pub fn picked(&self) -> Option<&[String]> {
        self.picked.as_deref()
    }

    /// The known species, each with its name in the file and its name for people.
    pub fn known(&self) -> impl Iterator<Item = (&str, &str)> {
        let names = self.known.names().iter().map(String::as_str);
        names.zip(self.labels.iter().map(String::as_str))
    }

    /// The well-known species of the file, by their names in the file.
    pub fn usual(&self) -> Vec<String> {
        let names = self.known.names();
        let first = taxa::first(names).into_iter();
        first.map(|place| names[place].clone()).collect()
    }

    /// The species that show, by their names in the file.
    pub fn showing(&self) -> Vec<String> {
        let names = self.known.names();
        self.shown
            .iter()
            .map(|&place| names[place].clone())
            .collect()
    }

    /// The species of a row, with its name in the file and its name for people.
    pub fn at(&self, row: usize) -> Option<(&str, &str)> {
        let place = *self.shown.get(row)?;
        let name = self.known.names().get(place)?;
        Some((name, self.labels.get(place)?))
    }

    /// The number of the species that show.
    pub fn count(&self) -> usize {
        self.shown.len()
    }

    /// The rows of the species that show, each with its lane in the loaded data.
    pub fn rows(&self, comparison: &Comparison) -> Vec<Row> {
        let lanes: HashMap<&str, usize> = comparison
            .lanes
            .iter()
            .enumerate()
            .map(|(place, lane)| (lane.species.as_str(), place))
            .collect();
        (0..self.shown.len())
            .filter_map(|row| self.at(row))
            .map(|(name, label)| Row {
                label: label.to_owned(),
                lane: lanes.get(name).copied(),
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use genie_core::species::{Bases, Block, Builder, Comparison, Sequence};
    use genie_core::{Region, Strand};

    use super::Species;

    /// Two bases of the reference with some species.
    fn data(species: &[&str]) -> Comparison {
        let sequence = |species| Sequence {
            species,
            contig: "chr1",
            start: 0,
            size: 2,
            strand: Strand::Forward,
            length: 100,
            bases: Bases::Aligned(b"AC"),
        };
        let mut builder = Builder::new(Region::between(0, 2), 1);
        builder.add(&Block {
            reference: sequence("hg38"),
            others: species.iter().map(|name| sequence(name)).collect(),
        });
        builder.finish()
    }

    fn list(names: &[&str]) -> Vec<String> {
        names.iter().map(|name| (*name).to_owned()).collect()
    }

    #[test]
    fn picks_show_in_the_order_of_the_file() {
        let mut species = Species::default();
        species.learn(&data(&["panTro6", "gorGor6", "mm39", "galGal6"]));
        assert_eq!((species.count(), species.picked()), (4, None));
        species.pick(Some(list(&["galGal6", "panTro6"])));
        assert_eq!(species.showing(), ["panTro6", "galGal6"]);
        assert_eq!(species.at(1), Some(("galGal6", "Chicken")));
        assert_eq!(species.at(2), None);
        let lanes = |found: &Comparison, species: &Species| {
            let rows = species.rows(found).into_iter();
            rows.map(|row| row.lane).collect::<Vec<_>>()
        };
        let found = data(&["panTro6", "rn7", "galGal6"]);
        species.learn(&found);
        assert_eq!(lanes(&found, &species), [Some(0), Some(2)]);
        assert_eq!(species.known().count(), 5);
        assert_eq!(species.picked(), Some(&*list(&["panTro6", "galGal6"])));
        // No pick is the well-known species again.
        species.pick(Some(Vec::new()));
        assert_eq!((species.count(), species.picked()), (5, None));
    }

    /// A session gives the picks before the track has data, so the lane has its rows at once.
    #[test]
    fn picks_have_their_rows_before_the_data_comes() {
        let mut species = Species::default();
        species.pick(Some(list(&["panTro6", "mm39", "galGal6"])));
        assert_eq!(species.showing(), ["panTro6", "mm39", "galGal6"]);
        let found = data(&["panTro6", "rheMac10", "galGal6"]);
        species.learn(&found);
        assert_eq!(species.showing(), ["panTro6", "mm39", "galGal6"]);
        let lanes: Vec<Option<usize>> = species
            .rows(&found)
            .into_iter()
            .map(|row| row.lane)
            .collect();
        assert_eq!(lanes, [Some(0), None, Some(2)]);
    }

    /// A file with many species shows the well-known ones until somebody picks others.
    #[test]
    fn big_files_show_their_well_known_species() {
        let mut names: Vec<String> = (0..20).map(|number| format!("s{number}x")).collect();
        names.extend(list(&["panTro6", "gorGor6", "mm39"]));
        let names: Vec<&str> = names.iter().map(String::as_str).collect();
        let mut species = Species::default();
        species.learn(&data(&names));
        assert_eq!(species.showing(), ["panTro6", "gorGor6", "mm39"]);
        species.pick(Some(list(&["s3x", "mm39"])));
        assert_eq!(species.showing(), ["s3x", "mm39"]);
        assert_eq!(species.usual(), ["panTro6", "gorGor6", "mm39"]);
    }
}
