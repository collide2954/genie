use std::io::{BufRead, BufReader};

use genie_core::Region;
use genie_core::methylation::Site;
use genie_core::signal::{self, Summary};
use genie_formats::bedmethyl::{self, Record};
use genie_formats::bgzf::Bgzf;
use genie_formats::signals::{Fit, MOST};
use genie_formats::table::Table;
use genie_formats::{bbi, bedgraph, tabix};

use super::{Content, FEATURE_SPAN, Loaded, MadeFile, Methyl, is_compressed, plain, tabix_index};
use crate::location::Location;

const CODE_LINES: usize = 2_000;

#[derive(Debug)]
pub enum SignalFile {
    BigWig {
        index: bbi::Index,
    },
    BedGraph {
        index: tabix::Index,
    },
    BedGraphTable {
        table: Table<Summary>,
    },
    BedMethyl {
        index: tabix::Index,
        codes: Vec<String>,
    },
    BedMethylTable {
        table: Table<Record>,
        codes: Vec<String>,
    },
    /// The GC content of windows of the reference.
    Gc(MadeFile),
}

impl SignalFile {
    pub fn open(location: &Location, name: &str, index: Option<&Location>) -> Result<Self, String> {
        if index.is_some() || is_compressed(name) {
            return Ok(Self::BedGraph {
                index: tabix_index(location, name, index)?,
            });
        }
        let table = bedgraph::read_table(plain(location, name)?)
            .map_err(|error| format!("The file {name} is not valid. {error}"))?;
        Ok(Self::BedGraphTable { table })
    }

    pub fn open_methyl(
        location: &Location,
        name: &str,
        index: Option<&Location>,
    ) -> Result<Self, String> {
        if index.is_some() || is_compressed(name) {
            let index = tabix_index(location, name, index)?;
            let mut records = Vec::new();
            let reader = BufReader::new(Bgzf::new(location.open()?));
            for line in reader.lines().take(CODE_LINES).map_while(Result::ok) {
                if let Ok(Some((_, record))) = bedmethyl::parse(&line) {
                    records.push(record);
                }
            }
            let codes = bedmethyl::codes(&records);
            return Ok(Self::BedMethyl { index, codes });
        }
        let table = bedmethyl::read_table(plain(location, name)?)
            .map_err(|error| format!("The file {name} is not valid. {error}"))?;
        let records: Vec<Record> = table
            .contigs()
            .iter()
            .flat_map(|contig| table.query(contig, Region::between(0, u64::MAX)))
            .collect();
        let codes = bedmethyl::codes(&records);
        Ok(Self::BedMethylTable { table, codes })
    }

    pub fn is_bedmethyl(&self) -> bool {
        matches!(self, Self::BedMethyl { .. } | Self::BedMethylTable { .. })
    }

    pub fn codes(&self) -> &[String] {
        match self {
            Self::BedMethyl { codes, .. } | Self::BedMethylTable { codes, .. } => codes,
            _ => &[],
        }
    }

    pub fn contigs(&self) -> &[String] {
        match self {
            Self::BigWig { index } => index.names(),
            Self::BedGraph { index } | Self::BedMethyl { index, .. } => index.names(),
            Self::BedGraphTable { table } => table.contigs(),
            Self::BedMethylTable { table, .. } => table.contigs(),
            Self::Gc(file) => file.contigs(),
        }
    }

    pub fn span(&self) -> u64 {
        match self {
            Self::BigWig { .. } | Self::BedGraphTable { .. } | Self::BedMethylTable { .. } => {
                u64::MAX
            }
            Self::BedGraph { .. } | Self::BedMethyl { .. } | Self::Gc(_) => FEATURE_SPAN,
        }
    }

    pub fn load(
        &self,
        location: &Location,
        contig: &str,
        region: Region,
        step: u64,
        methyl: Methyl,
    ) -> Result<Loaded, String> {
        let summaries = match self {
            Self::BigWig { index } => {
                let summaries = index
                    .summaries(&mut BufReader::new(location.open()?), contig, region, step)
                    .map_err(|error| error.to_string())?;
                return Ok(Loaded::signal(region, summaries, step));
            }
            Self::BedGraphTable { table } => table.query(contig, region),
            Self::BedGraph { index } => {
                let mut reader = Bgzf::new(location.open()?);
                bedgraph::query(index, &mut reader, contig, region)
                    .map_err(|error| error.to_string())?
            }
            Self::BedMethylTable { table, codes } => {
                let sites = sites(&table.query(contig, region), codes, methyl);
                return Ok(Loaded::methylation(region, sites, step));
            }
            Self::BedMethyl { index, codes } => {
                let mut reader = Bgzf::new(location.open()?);
                let records = bedmethyl::query(index, &mut reader, contig, region)
                    .map_err(|error| error.to_string())?;
                let sites = sites(&records, codes, methyl);
                return Ok(Loaded::methylation(region, sites, step));
            }
            Self::Gc(file) => {
                let summaries = file.summaries(contig, region, step)?;
                return Ok(Loaded::signal(region, summaries, step));
            }
        };
        Ok(Loaded::signal(
            region,
            signal::reduce(&summaries, step),
            step,
        ))
    }

    /// The signal of a region for a page of the web viewer. It has each value when there are few
    /// enough of them. Else it has the summaries of a bigWig file, or joined values.
    pub fn cut(
        &self,
        location: &Location,
        (contig, region): (&str, Region),
        methyl: Methyl,
    ) -> Result<Vec<Summary>, String> {
        let fault = |error: genie_formats::Error| error.to_string();
        match self {
            Self::BigWig { index } => {
                let mut reader = BufReader::new(location.open()?);
                let found = index.cut(&mut reader, contig, region, MOST);
                found.map_err(fault)
            }
            Self::BedGraph { index } => {
                let mut fit = Fit::new(MOST);
                let mut reader = Bgzf::new(location.open()?);
                let give = |summary| fit.push(summary);
                bedgraph::each(index, &mut reader, contig, region, give).map_err(fault)?;
                Ok(fit.finish())
            }
            _ => {
                let loaded = self.load(location, contig, region, 1, methyl)?;
                Ok(fitted(loaded).unwrap_or_default())
            }
        }
    }
}

/// The signal of loaded data for a page of the web viewer, or nothing for data of another kind.
pub fn fitted(loaded: Loaded) -> Option<Vec<Summary>> {
    let Content::Signal(signal) = loaded.into_content() else {
        return None;
    };
    let mut fit = Fit::new(MOST);
    fit.extend(signal.summaries);
    Some(fit.finish())
}

fn sites(records: &[Record], codes: &[String], methyl: Methyl) -> Vec<Site> {
    let Some(name) = codes
        .get(usize::from(methyl.code))
        .or_else(|| codes.first())
    else {
        return Vec::new();
    };
    bedmethyl::sites(records, name, !methyl.separate)
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;
    use std::path::PathBuf;
    use std::sync::Arc;

    use genie_core::Region;
    use genie_core::signal::Summary;
    use genie_formats::chain::Chains;

    use crate::location::Location;
    use crate::scratch::Scratch;
    use crate::track::{Content, Lift, Options, Source, cut_signal, load, open};

    fn fixture(name: &str) -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../genie-formats/tests/data")
            .join(name)
    }

    /// The values that the app loads up close.
    fn values(source: &Source, contig: &str, region: Region, options: Options) -> Vec<Summary> {
        let none = |_: Region| Err(String::new());
        let loaded = load(source, contig, region, options, 1, true, none).unwrap();
        let Content::Signal(signal) = loaded.into_content() else {
            panic!("expected a signal");
        };
        signal.summaries
    }

    /// A cut for a page has the values that the app shows up close, for each kind of file.
    #[test]
    fn cuts_have_the_values_of_each_kind_of_signal_file() {
        let scratch = Scratch::new("signal-cuts");
        let graph = scratch.file("depth.bedGraph", "chr1\t0\t10\t1.5\nchr1\t10\t30\t2\n");
        let calls = "chr1\t100\t101\tm\t20\t+\t100\t101\t255,0,0\t20\t25.00\t5\t15\t0\t0\t0\t0\t0\n\
            chr1\t100\t101\th\t20\t+\t100\t101\t255,0,0\t20\t10.00\t2\t18\t0\t0\t0\t0\t0\n";
        let methyl = scratch.file("calls.bedMethyl", calls);
        let mut second = Options::default();
        second.methyl.code = 1;
        let first = Options::default();
        for (path, contig, region, options) in [
            (fixture("signal.bw"), "chr1", (1_000_000, 1_200_000), first),
            (fixture("plain.bedGraph.gz"), "chr2", (5_000, 90_000), first),
            (graph, "chr1", (5, 100), first),
            (methyl.clone(), "chr1", (0, 1_000), first),
            (methyl, "chr1", (0, 1_000), second),
        ] {
            let source = open(path).unwrap();
            let region = Region::between(region.0, region.1);
            let expected = values(&source, contig, region, options);
            assert!(!expected.is_empty(), "{}", source.name);
            let cut = cut_signal(&source, None, (contig, region), options).unwrap();
            assert_eq!(cut, expected, "{}", source.name);
            let none = cut_signal(&source, None, ("no such contig", region), options);
            assert_eq!(none.unwrap(), [], "{}", source.name);
        }
        let genes = open(fixture("genes.bed.gz")).unwrap();
        let region = Region::between(0, 60_000);
        let fault = cut_signal(&genes, None, ("chr1", region), first).unwrap_err();
        assert_eq!(fault, "genes.bed.gz has no signal.");
    }

    /// A lifted track has its values at their places on the assembly in view.
    #[test]
    fn cuts_move_the_values_of_lifted_tracks() {
        let source = open(fixture("signal.bw")).unwrap();
        let text = "chain 1 chr1 248956422 + 0 100000 chrA 300000 + 10000 110000 1\n100000\n";
        let chains = Arc::new(Chains::read(Cursor::new(text)).unwrap());
        let location = Location::from(PathBuf::from("a.chain"));
        let lift = Lift::new(location, chains, source.contigs());
        let options = Options::default();
        let place = |start, end| Region::between(start, end);
        let moved: Vec<Summary> = values(&source, "chr1", place(2_000, 9_000), options)
            .into_iter()
            .map(|summary| {
                let span = summary.span;
                Summary::single(
                    place(span.start() + 10_000, span.end() + 10_000),
                    summary.min,
                )
            })
            .collect();
        assert_ne!(moved, []);
        let cut = |region| cut_signal(&source, Some(&lift), ("chrA", region), options).unwrap();
        assert_eq!(cut(place(12_000, 19_000)), moved);
        // No chain goes to this region.
        assert_eq!(cut(place(200_000, 201_000)), []);
    }
}
