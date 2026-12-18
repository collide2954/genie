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
    /// The species that show, each with its name in the file and its name for people.
    shown: Vec<(String, String)>,
}

impl Species {
    /// Adds the species of loaded data.
    pub fn learn(&mut self, comparison: &Comparison) {
        self.known.learn(comparison);
        self.choose();
    }

    /// Finds the species that show, which are the well-known species of the file.
    fn choose(&mut self) {
        let names = self.known.names();
        let labels = taxa::labels(names);
        self.shown = taxa::first(names)
            .into_iter()
            .map(|place| (names[place].clone(), labels[place].clone()))
            .collect();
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
        self.shown
            .iter()
            .map(|(name, label)| Row {
                label: label.clone(),
                lane: lanes.get(name.as_str()).copied(),
            })
            .collect()
    }
}
