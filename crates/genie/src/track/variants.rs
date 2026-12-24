use std::io::BufReader;

use genie_core::Region;
use genie_core::haplotag::Phased;
use genie_core::signal::Tally;
use genie_core::variant::{Fraction, Variant};
use genie_formats::annotations::{self, Layout};
use genie_formats::bgzf::Bgzf;
use genie_formats::features::Entry;
use genie_formats::fields::Rule;
use genie_formats::table::Table;
use genie_formats::{bcf, gzip, htsget, tabix, vcf};

use super::graphs::GraphFile;
use super::{Loaded, Memo, PLAIN_LIMIT, Scope, density, is_bcf, is_compressed, plain, tabix_index};
use crate::location::Location;

/// The names of the fields that the rules of a filter read.
pub(super) fn rule_names(rules: &[Rule]) -> Vec<&str> {
    rules.iter().map(|rule| rule.label.as_str()).collect()
}

/// The most bytes of the records of a region that genie reads for the B-allele frequencies of
/// a sample, from a file on the computer.
const FRACTION_BUDGET: u64 = 32 << 20;
/// The most bytes for the B-allele frequencies of a sample from a file on the web.
const WEB_FRACTION_BUDGET: u64 = 8 << 20;

#[derive(Debug)]
pub enum VariantFile {
    Indexed {
        index: tabix::Index,
        samples: Vec<String>,
        infos: Vec<(String, String)>,
        /// The names and the lengths of the contigs of the header.
        lengths: Vec<(String, u64)>,
        /// The INFO fields that hold annotations, for example CSQ from VEP.
        layouts: Vec<Layout>,
    },
    Table {
        table: Table<Variant>,
        samples: Vec<String>,
        infos: Vec<(String, String)>,
        lengths: Vec<(String, u64)>,
        /// The B-allele frequencies of a sample in all of the file. genie reads the file again
        /// only for another sample.
        fractions: Memo<Result<Table<Fraction>, String>>,
        /// The phased heterozygous SNVs of a sample in all of the file, as `fractions`.
        phased: Memo<Result<Table<Phased>, String>>,
    },
    /// A BCF file with its CSI index.
    Bcf {
        index: tabix::Index,
        header: bcf::Header,
        layouts: Vec<Layout>,
    },
    /// The variants of an `htsget` server, which finds the variants of a region.
    Htsget {
        source: htsget::Source,
        contigs: Vec<String>,
        samples: Vec<String>,
        infos: Vec<(String, String)>,
        lengths: Vec<(String, u64)>,
    },
    /// The bubbles of a pangenome graph.
    Graph(Box<GraphFile>),
}

impl VariantFile {
    pub const SPAN: u64 = 1_000_000;

    pub fn open(location: &Location, name: &str, index: Option<&Location>) -> Result<Self, String> {
        if is_bcf(name) {
            return Self::open_bcf(location, name, index);
        }
        if index.is_none() && !is_compressed(name) {
            let (header, table) = vcf::read_table(plain(location, name)?)
                .map_err(|error| format!("The file {name} is not valid. {error}"))?;
            return Ok(Self::Table {
                table,
                samples: header.samples,
                infos: header.infos,
                lengths: header.contigs,
                fractions: Memo::default(),
                phased: Memo::default(),
            });
        }
        let index = tabix_index(location, name, index)?;
        let header = vcf::header(Bgzf::new(location.open()?)).map_err(|error| error.to_string())?;
        Ok(Self::Indexed {
            index,
            samples: header.samples,
            layouts: annotations::layouts(&header.infos),
            infos: header.infos,
            lengths: header.contigs,
        })
    }

    /// Opens the variants of an `htsget` server, from the header that the server gives.
    pub(super) fn open_htsget(source: htsget::Source) -> Result<Self, String> {
        let text = plain_text(source.header().map_err(|error| error.to_string())?)?;
        let header = vcf::header(text.as_slice()).map_err(|error| error.to_string())?;
        let lines = String::from_utf8_lossy(&text);
        let contigs = lines.lines().filter_map(contig_of).map(str::to_owned);
        Ok(Self::Htsget {
            contigs: contigs.collect(),
            samples: header.samples,
            infos: header.infos,
            lengths: header.contigs,
            source,
        })
    }

    /// Opens a BCF file with its CSI index, or reads all of it when it has no index and is
    /// 50 MB or less.
    fn open_bcf(location: &Location, name: &str, index: Option<&Location>) -> Result<Self, String> {
        let invalid =
            |error: genie_formats::Error| format!("The file {name} is not valid. {error}");
        let file = if let Some(index) = index {
            Some((index.open()?, index.name()))
        } else {
            let index = location.with_suffix(".csi");
            index.open().ok().map(|file| (file, index.name()))
        };
        let Some((file, label)) = file else {
            if location.size()? > PLAIN_LIMIT {
                return Err(format!(
                    "There is no index {name}.csi. Index the file with bcftools index."
                ));
            }
            let (header, table) = bcf::read_table(Bgzf::new(location.open()?)).map_err(invalid)?;
            return Ok(Self::Table {
                table,
                samples: header.vcf.samples,
                infos: header.vcf.infos,
                lengths: header.vcf.contigs,
                fractions: Memo::default(),
                phased: Memo::default(),
            });
        };
        let header = bcf::header(&mut Bgzf::new(location.open()?)).map_err(invalid)?;
        let index = tabix::Index::read(file)
            .and_then(|index| index.named(&header.contigs))
            .map_err(|error| format!("The index {label} is not valid. {error}"))?;
        Ok(Self::Bcf {
            index,
            layouts: annotations::layouts(&header.vcf.infos),
            header,
        })
    }

    pub fn contigs(&self) -> &[String] {
        match self {
            Self::Indexed { index, .. } | Self::Bcf { index, .. } => index.names(),
            Self::Table { table, .. } => table.contigs(),
            Self::Htsget { contigs, .. } => contigs,
            Self::Graph(file) => &file.contigs,
        }
    }

    pub fn samples(&self) -> &[String] {
        match self {
            Self::Indexed { samples, .. }
            | Self::Table { samples, .. }
            | Self::Htsget { samples, .. } => samples,
            Self::Bcf { header, .. } => &header.vcf.samples,
            Self::Graph(file) => &file.samples,
        }
    }

    /// The length of a contig in the header, by its name in the file.
    pub fn length(&self, contig: &str) -> Option<u64> {
        let lengths = match self {
            Self::Indexed { lengths, .. }
            | Self::Table { lengths, .. }
            | Self::Htsget { lengths, .. } => lengths,
            Self::Bcf { header, .. } => &header.vcf.contigs,
            Self::Graph(_) => return None,
        };
        let mut lengths = lengths.iter();
        Some(lengths.find(|(name, _)| name == contig)?.1)
    }

    pub fn infos(&self) -> &[(String, String)] {
        match self {
            Self::Indexed { infos, .. }
            | Self::Table { infos, .. }
            | Self::Htsget { infos, .. } => infos,
            Self::Bcf { header, .. } => &header.vcf.infos,
            Self::Graph(file) => &file.infos,
        }
    }

    /// The widest view that shows data. All views show data when the file can give a density.
    pub fn span(&self) -> u64 {
        match self {
            Self::Indexed { index, .. } | Self::Bcf { index, .. } if !index.has_counts() => {
                Self::SPAN
            }
            Self::Htsget { .. } => Self::SPAN,
            _ => u64::MAX,
        }
    }

    /// The variants of a region, or their density when the view is wider than `SPAN`.
    pub fn load(
        &self,
        location: &Location,
        contig: &str,
        region: Region,
        scope: Scope<'_>,
    ) -> Result<Loaded, String> {
        if !scope.detail {
            return Ok(match self {
                Self::Table { table, .. } => {
                    density(region, scope.step, table.starts(contig, region))
                }
                Self::Indexed { index, .. } | Self::Bcf { index, .. } => {
                    let tally = index
                        .density(contig, region, scope.step, scope.length)
                        .unwrap_or_else(|| Tally::new(region, scope.step));
                    Loaded::signal(region, tally.summaries(), scope.step)
                }
                Self::Htsget { .. } => Loaded::signal(region, Vec::new(), scope.step),
                Self::Graph(file) => density(region, scope.step, file.starts(contig, region)),
            });
        }
        let names = rule_names(scope.rules);
        let variants = self.variants(location, contig, region, &names)?;
        Ok(Loaded::variants(region, variants, self.samples().len()))
    }

    /// The B-allele frequencies of a sample in a region. Nothing when the records of the region
    /// are more than `FRACTION_BUDGET` bytes, or `WEB_FRACTION_BUDGET` bytes for a file on the
    /// web.
    pub fn fractions(
        &self,
        location: &Location,
        place: (&str, Region),
        sample: usize,
    ) -> Result<Option<Vec<Fraction>>, String> {
        let budget = if location.is_remote() {
            WEB_FRACTION_BUDGET
        } else {
            FRACTION_BUDGET
        };
        self.fractions_within(location, place, sample, budget)
    }

    /// The B-allele frequencies of a sample in a region, or nothing when the records of the
    /// region are more than `budget` bytes. A file without an index has all its fractions.
    pub(super) fn fractions_within(
        &self,
        location: &Location,
        (contig, region): (&str, Region),
        sample: usize,
        budget: u64,
    ) -> Result<Option<Vec<Fraction>>, String> {
        let failed = |error: genie_formats::Error| error.to_string();
        match self {
            Self::Table { fractions, .. } => {
                let all = fractions.get_or(sample as u64, || all_fractions(location, sample));
                match all.as_ref() {
                    Ok(all) => Ok(Some(all.query(contig, region))),
                    Err(error) => Err(error.clone()),
                }
            }
            Self::Indexed { index, .. } | Self::Bcf { index, .. }
                if index.data_size(contig, region) > budget =>
            {
                Ok(None)
            }
            Self::Indexed { index, .. } => {
                let mut reader = Bgzf::new(location.open()?);
                vcf::fractions(index, &mut reader, (contig, region), sample)
                    .map(Some)
                    .map_err(failed)
            }
            Self::Bcf { index, header, .. } => {
                let mut reader = Bgzf::new(location.open()?);
                bcf::fractions(index, &mut reader, header, (contig, region), sample)
                    .map(Some)
                    .map_err(failed)
            }
            Self::Htsget { source, .. } => {
                let text = slice(source, contig, region)?;
                let table = vcf::read_fractions(text.as_slice(), sample).map_err(failed)?;
                Ok(Some(table.query(contig, region)))
            }
            // A graph has no reads.
            Self::Graph(_) => Ok(Some(Vec::new())),
        }
    }

    /// The phased heterozygous SNVs of a sample in a region, or nothing when the records of the
    /// region are more than the budget of `fractions`. A file without an index has all its
    /// phased SNVs.
    pub fn phased(
        &self,
        location: &Location,
        (contig, region): (&str, Region),
        sample: usize,
    ) -> Result<Option<Vec<Phased>>, String> {
        let budget = if location.is_remote() {
            WEB_FRACTION_BUDGET
        } else {
            FRACTION_BUDGET
        };
        let failed = |error: genie_formats::Error| error.to_string();
        match self {
            Self::Table { phased, .. } => {
                let all = phased.get_or(sample as u64, || all_phased(location, sample));
                match all.as_ref() {
                    Ok(all) => Ok(Some(all.query(contig, region))),
                    Err(error) => Err(error.clone()),
                }
            }
            Self::Indexed { index, .. } | Self::Bcf { index, .. }
                if index.data_size(contig, region) > budget =>
            {
                Ok(None)
            }
            Self::Indexed { index, .. } => {
                let mut reader = Bgzf::new(location.open()?);
                vcf::phased_sites(index, &mut reader, (contig, region), sample)
                    .map(Some)
                    .map_err(failed)
            }
            Self::Bcf { index, header, .. } => {
                let mut reader = Bgzf::new(location.open()?);
                bcf::phased_sites(index, &mut reader, header, (contig, region), sample)
                    .map(Some)
                    .map_err(failed)
            }
            Self::Htsget { source, .. } => {
                let text = slice(source, contig, region)?;
                let table = vcf::read_phased(text.as_slice(), sample).map_err(failed)?;
                Ok(Some(table.query(contig, region)))
            }
            Self::Graph(_) => Ok(Some(Vec::new())),
        }
    }

    /// The variants of a region. A long INFO keeps its start and the fields with the `names`,
    /// which are labels or INFO keys.
    pub fn variants(
        &self,
        location: &Location,
        contig: &str,
        region: Region,
        names: &[&str],
    ) -> Result<Vec<Variant>, String> {
        let keys = vcf::info_keys(names, self.infos());
        let whole = match self {
            Self::Table { table, .. } => Ok(table.query(contig, region)),
            Self::Indexed { index, layouts, .. } => {
                let mut reader = Bgzf::new(location.open()?);
                return vcf::query(index, &mut reader, contig, region, (layouts, &keys))
                    .map_err(|error| error.to_string());
            }
            Self::Bcf {
                index,
                header,
                layouts,
            } => {
                let mut reader = Bgzf::new(location.open()?);
                let place = (contig, region);
                return bcf::query(index, &mut reader, header, place, (layouts, &keys))
                    .map_err(|error| error.to_string());
            }
            Self::Htsget { source, .. } => {
                let text = slice(source, contig, region)?;
                let (_, table) = vcf::read_table(text.as_slice()).map_err(|error| {
                    format!("The variants of the server are not valid. {error}")
                })?;
                Ok(table.query(contig, region))
            }
            Self::Graph(file) => file.variants(contig, region),
        };
        let short = |variant| vcf::short(variant, &keys);
        whole.map(|variants| variants.into_iter().map(short).collect())
    }

    pub fn names(&self, location: &Location) -> Result<Vec<Entry>, String> {
        let binary = is_bcf(&location.name());
        match self {
            Self::Table { .. } if binary => bcf::names(Bgzf::new(location.open()?)),
            Self::Table { .. } => vcf::names(BufReader::new(location.open()?)),
            Self::Htsget { .. } | Self::Graph(_) => return Ok(Vec::new()),
            Self::Indexed { .. } | Self::Bcf { .. } => {
                let size = location.size().unwrap_or(u64::MAX);
                if size > PLAIN_LIMIT {
                    return Ok(Vec::new());
                }
                if binary {
                    bcf::names(Bgzf::new(location.open()?))
                } else {
                    vcf::names(Bgzf::new(location.open()?))
                }
            }
        }
        .map_err(|error| error.to_string())
    }
}

/// The text of a VCF file, which can be compressed.
fn plain_text(bytes: Vec<u8>) -> Result<Vec<u8>, String> {
    if bytes.starts_with(&[0x1F, 0x8B]) {
        gzip::inflate(&bytes)
            .map_err(|error| format!("The variants of the server are not valid. {error}"))
    } else {
        Ok(bytes)
    }
}

/// The text of a VCF file with the variants of a region that an `htsget` server has.
fn slice(source: &htsget::Source, contig: &str, region: Region) -> Result<Vec<u8>, String> {
    let bytes = source.slice(contig, region);
    plain_text(bytes.map_err(|error| error.to_string())?)
}

/// The name of the contig of a `##contig` line of a VCF header.
fn contig_of(line: &str) -> Option<&str> {
    let fields = line.strip_prefix("##contig=<")?;
    let (_, name) = fields.split_once("ID=")?;
    name.split([',', '>']).next()
}

/// The B-allele frequencies of a sample in all of a VCF or BCF file without an index.
fn all_fractions(location: &Location, sample: usize) -> Result<Table<Fraction>, String> {
    let name = location.name();
    let invalid = |error: genie_formats::Error| format!("The file {name} is not valid. {error}");
    if is_bcf(&name) {
        bcf::read_fractions(Bgzf::new(location.open()?), sample).map_err(invalid)
    } else {
        vcf::read_fractions(BufReader::new(location.open()?), sample).map_err(invalid)
    }
}

/// The phased heterozygous SNVs of a sample in all of a VCF or BCF file without an index.
fn all_phased(location: &Location, sample: usize) -> Result<Table<Phased>, String> {
    let name = location.name();
    let invalid = |error: genie_formats::Error| format!("The file {name} is not valid. {error}");
    if is_bcf(&name) {
        bcf::read_phased(Bgzf::new(location.open()?), sample).map_err(invalid)
    } else {
        vcf::read_phased(BufReader::new(location.open()?), sample).map_err(invalid)
    }
}
