//! GWAS summary statistics are tables with the chromosome, the position and the p-value of each
//! variant. The GWAS Catalog, PLINK 2, REGENIE, SAIGE and BOLT-LMM write them.

use std::io::{BufRead, Read, Seek};

use genie_core::Region;

use crate::Error;
use crate::bgzf::Bgzf;
use crate::fields::{self, Field};
use crate::tabix::Index;

/// The place columns of the harmonized files of the GWAS Catalog. They have the place in the
/// genome of the catalog. The columns `chromosome` and `base_pair_location` of such a file have
/// the place that the authors gave, which can be on an older genome.
const HARMONIZED: [&str; 2] = ["hm_chrom", "hm_pos"];
const CHROMOSOMES: [&str; 6] = [
    "chromosome",
    "hm_chrom",
    "chrom",
    "chr",
    "chr_name",
    "chromosome_name",
];
/// The names of the position column. `BP` comes before `GENPOS`, because `GENPOS` of BOLT-LMM
/// is a genetic position, while `GENPOS` of REGENIE is in bases.
const POSITIONS: [&str; 7] = [
    "base_pair_location",
    "hm_pos",
    "pos",
    "bp",
    "genpos",
    "position",
    "base_pair",
];
const P_VALUES: [&str; 7] = [
    "p_value",
    "p",
    "pval",
    "p.value",
    "p_bolt_lmm",
    "p_bolt_lmm_inf",
    "pvalue",
];
const LOG10: [&str; 4] = ["neg_log_10_p_value", "log10p", "log10_p", "mlog10p"];
/// The -log10 p of a p-value of 0 or below the smallest number.
const HIGHEST: f32 = 320.0;

/// The columns of a GWAS table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Layout {
    pub names: Vec<String>,
    chromosome: usize,
    position: usize,
    p: Option<usize>,
    log10: Option<usize>,
    /// Whether spaces separate the fields in place of tabs, as in REGENIE files.
    spaces: bool,
    /// Whether the file has the columns of the GWAS Catalog.
    catalog: bool,
}

impl Layout {
    /// The layout of a header line, if it names a chromosome, a position and a p-value.
    pub fn sniff(header: &str) -> Option<Self> {
        let line = header.trim_end_matches(['\n', '\r']);
        let spaces = !line.contains('\t');
        let names: Vec<String> = split(line, spaces)
            .into_iter()
            .map(|name| name.trim_start_matches('#').to_owned())
            .collect();
        let find = |wanted: &[&str]| {
            wanted.iter().find_map(|name| {
                names
                    .iter()
                    .position(|found| found.eq_ignore_ascii_case(name))
            })
        };
        let (p, log10) = (find(&P_VALUES), find(&LOG10));
        if p.is_none() && log10.is_none() {
            return None;
        }
        let harmonized = find(&HARMONIZED[..1]).zip(find(&HARMONIZED[1..]));
        let (chromosome, position) = match harmonized {
            Some(place) => place,
            None => (find(&CHROMOSOMES)?, find(&POSITIONS)?),
        };
        Some(Self {
            chromosome,
            position,
            p,
            log10,
            spaces,
            catalog: harmonized.is_some() || find(&["base_pair_location"]).is_some(),
            names,
        })
    }

    /// The layout with the columns (from 1) of the contig and the position that the index of
    /// the file has. The rows that the index finds then have the place that it finds them at.
    #[must_use]
    pub fn indexed(self, [contig, position, _]: [usize; 3]) -> Self {
        Self {
            chromosome: contig.saturating_sub(1),
            position: position.saturating_sub(1),
            ..self
        }
    }

    /// The usual name of a human chromosome that the file writes in another way. X is 23 and Y
    /// is 24. In the files of the GWAS Catalog, MT is 25. PLINK writes MT as 26, and the regions
    /// that X shares with Y as 25, XY, PAR1 or PAR2.
    pub fn chromosome(&self, name: &str) -> Option<&'static str> {
        match (name.strip_prefix("chr").unwrap_or(name), self.catalog) {
            ("23" | "XY" | "PAR1" | "PAR2", _) | ("25", false) => Some("X"),
            ("24", _) => Some("Y"),
            ("25", true) | ("26", false) => Some("MT"),
            _ => None,
        }
    }

    pub fn split<'a>(&self, line: &'a str) -> Vec<&'a str> {
        split(line, self.spaces)
    }

    /// The contig, the position (from 0) and the -log10 p of a row.
    pub fn row<'a>(&self, line: &'a str) -> Option<(&'a str, u64, f32)> {
        let fields = self.split(line);
        let contig = *fields.get(self.chromosome)?;
        let position: u64 = fields.get(self.position)?.trim().parse().ok()?;
        let given = self
            .log10
            .and_then(|column| fields.get(column)?.trim().parse::<f32>().ok());
        let value = given.or_else(|| {
            let p: f64 = fields.get(self.p?)?.trim().parse().ok()?;
            if !(0.0..=1.0).contains(&p) {
                return None;
            }
            Some(if p > 0.0 {
                (-p.log10()) as f32
            } else {
                HIGHEST
            })
        });
        let value = value
            .filter(|value| value.is_finite() && *value >= 0.0)
            .map(|value| value.min(HIGHEST))?;
        Some((contig, position.checked_sub(1)?, value))
    }

    /// The fields of a row for its card, as each column with its name, except the chromosome and
    /// the position.
    pub fn fields(&self, row: &str) -> Vec<Field> {
        self.split(row)
            .into_iter()
            .enumerate()
            .filter(|(column, value)| {
                ![self.chromosome, self.position].contains(column) && fields::shown(value)
            })
            .map(|(column, value)| Field {
                label: self
                    .names
                    .get(column)
                    .cloned()
                    .unwrap_or_else(|| format!("Column {}", column + 1)),
                value: value.to_owned(),
            })
            .collect()
    }
}

fn split(line: &str, spaces: bool) -> Vec<&str> {
    if spaces {
        line.split_ascii_whitespace().collect()
    } else {
        line.split('\t').collect()
    }
}

/// The header line of a file, which is its first line that is not empty and does not start with
/// `##`.
pub fn header(mut reader: impl BufRead) -> Result<Option<String>, Error> {
    let mut bytes = Vec::new();
    loop {
        bytes.clear();
        if reader.read_until(b'\n', &mut bytes)? == 0 {
            return Ok(None);
        }
        let text = String::from_utf8_lossy(&bytes);
        let line = text.trim_end_matches(['\n', '\r']);
        if !line.trim().is_empty() && !line.starts_with("##") {
            return Ok(Some(line.to_owned()));
        }
    }
}

/// Calls `each` with the position (from 0), the -log10 p and the text of each row of a region.
/// It uses the tabix index of the file.
pub fn query<R: Read + Seek>(
    index: &Index,
    reader: &mut Bgzf<R>,
    layout: &Layout,
    (contig, region): (&str, Region),
    mut each: impl FnMut(u64, f32, &str),
) -> Result<(), Error> {
    index.query(reader, contig, region, |line| {
        if let Some((_, position, value)) = layout.row(line) {
            each(position, value, line);
        }
        Ok(())
    })
}

/// Reads a whole file and gives its layout. It calls `each` with the contig, the position (from
/// 0), the -log10 p and the text of each row. Without a header that names a chromosome, a
/// position and a p-value, it gives nothing.
pub fn read(
    mut reader: impl BufRead,
    mut each: impl FnMut(&str, u64, f32, &str),
) -> Result<Option<Layout>, Error> {
    let Some(layout) = header(&mut reader)?.as_deref().and_then(Layout::sniff) else {
        return Ok(None);
    };
    let mut bytes = Vec::new();
    loop {
        bytes.clear();
        if reader.read_until(b'\n', &mut bytes)? == 0 {
            return Ok(Some(layout));
        }
        let text = String::from_utf8_lossy(&bytes);
        let line = text.trim_end_matches(['\n', '\r']);
        if let Some((contig, position, value)) = layout.row(line) {
            each(contig, position, value, line);
        }
    }
}

#[cfg(test)]
mod tests {
    use std::io::{Cursor, Write};

    use genie_core::Region;

    use super::{Layout, header, query, read};
    use crate::bgzf::{self, Bgzf};
    use crate::tabix::{self, Index};

    const CATALOG: &str = "chromosome\tbase_pair_location\teffect_allele\tother_allele\tbeta\t\
        standard_error\teffect_allele_frequency\tp_value\tvariant_id\trsid\n\
        1\t1000\tA\tG\t0.1\t0.01\t0.3\t5e-9\t1_1000_G_A\trs1\n\
        1\t2000\tC\tT\t-0.02\t0.01\t0.4\t0.2\t1_2000_T_C\trs2\n\
        2\t500\tG\tA\t0.3\t0.05\t0.1\t0\t2_500_A_G\trs3\n";

    fn close(value: f32, wanted: f32) -> bool {
        (value - wanted).abs() < 1e-4
    }

    #[test]
    fn headers_of_the_common_tools_name_the_columns() {
        let catalog = Layout::sniff(CATALOG.lines().next().unwrap()).unwrap();
        let (contig, position, value) = catalog.row(CATALOG.lines().nth(1).unwrap()).unwrap();
        assert_eq!((contig, position), ("1", 999));
        assert!(close(value, 8.301_03), "{value}");
        let zero = catalog.row(CATALOG.lines().nth(3).unwrap()).unwrap();
        assert!(close(zero.2, 320.0));
        let plink =
            Layout::sniff("#CHROM\tPOS\tID\tREF\tALT\tA1\tTEST\tOBS_CT\tBETA\tSE\tT_STAT\tP")
                .unwrap();
        let row = plink
            .row("3\t52\trs9\tA\tG\tG\tADD\t1000\t0.2\t0.04\t5.0\t1e-6")
            .unwrap();
        assert_eq!((row.0, row.1), ("3", 51));
        assert!(close(row.2, 6.0));
        let regenie = Layout::sniff(
            "CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ N TEST BETA SE CHISQ LOG10P EXTRA",
        )
        .unwrap();
        let row = regenie
            .row("1 79033 1:79033 A G 0.0016 500 ADD 0.1 0.2 0.5 7.5 NA")
            .unwrap();
        assert_eq!(row, ("1", 79_032, 7.5));
        let bolt = Layout::sniff(
            "SNP\tCHR\tBP\tGENPOS\tALLELE1\tALLELE0\tA1FREQ\tINFO\tBETA\tSE\tP_BOLT_LMM_INF\t\
             P_BOLT_LMM",
        )
        .unwrap();
        let row = bolt
            .row("rs5\t1\t4000\t0.012\tA\tC\t0.2\t0.99\t0.1\t0.02\t1e-3\t1e-4")
            .unwrap();
        assert_eq!((row.0, row.1), ("1", 3_999));
        assert!(close(row.2, 4.0));
        let saige = Layout::sniff("CHR\tPOS\tMarkerID\tAllele1\tAllele2\tBETA\tSE\tp.value");
        assert!(saige.is_some());
        assert_eq!(Layout::sniff("sample\tpop\tage"), None);
        assert_eq!(catalog.row("1\tx\tA\tG\t0\t0\t0\t0.5\tid\trs"), None);
        assert_eq!(catalog.row("1\t10\tA\tG\t0\t0\t0\t2\tid\trs"), None);
    }

    /// A harmonized file has the place in the genome of the catalog, and the place that the
    /// authors gave.
    #[test]
    fn harmonized_files_use_the_places_of_the_catalog() {
        let header = "hm_variant_id\thm_rsid\thm_chrom\thm_pos\tchromosome\t\
                      base_pair_location\tp_value";
        let layout = Layout::sniff(header).unwrap();
        let line = "1_900_A_G\trs1\t1\t900\t1\t1000\t1e-3";
        assert_eq!(layout.row(line).unwrap(), ("1", 899, 3.0));
        let labels = |layout: &Layout| -> Vec<String> {
            let fields = layout.fields(line).into_iter();
            fields.map(|field| field.label).collect()
        };
        let own = ["chromosome", "base_pair_location"];
        assert!(
            own.iter()
                .all(|name| labels(&layout).contains(&(*name).to_owned()))
        );
        // A row without a place in the genome of the catalog does not show.
        assert_eq!(layout.row("NA\trs2\tNA\tNA\t1\t1000\t1e-3"), None);
        // An index has its own columns.
        let old = layout.indexed([5, 6, 6]);
        assert_eq!(old.row(line).unwrap(), ("1", 999, 3.0));
        assert!(!labels(&old).contains(&own[0].to_owned()));
        // One of the two columns is not a place.
        let part = Layout::sniff("hm_chrom\tchromosome\tbase_pair_location\tp_value").unwrap();
        assert_eq!(part.row("7\t1\t10\t0.1").unwrap().0, "1");
    }

    #[test]
    fn numbers_name_the_sex_chromosomes() {
        let catalog = Layout::sniff("chromosome\tbase_pair_location\tp_value").unwrap();
        let plink = Layout::sniff("#CHROM\tPOS\tP").unwrap();
        let names = ["22", "23", "24", "25", "26", "XY", "PAR1", "PAR2", "chr23"];
        let (x, y, mt) = (Some("X"), Some("Y"), Some("MT"));
        assert_eq!(
            names.map(|name| catalog.chromosome(name)),
            [None, x, y, mt, None, x, x, x, x]
        );
        assert_eq!(
            names.map(|name| plink.chromosome(name)),
            [None, x, y, x, mt, x, x, x, x]
        );
    }

    #[test]
    fn cards_name_the_other_columns() {
        let catalog = Layout::sniff(CATALOG.lines().next().unwrap()).unwrap();
        let fields = catalog.fields(CATALOG.lines().nth(1).unwrap());
        let labels: Vec<&str> = fields.iter().map(|field| field.label.as_str()).collect();
        assert_eq!(
            labels,
            [
                "effect_allele",
                "other_allele",
                "beta",
                "standard_error",
                "effect_allele_frequency",
                "p_value",
                "variant_id",
                "rsid"
            ]
        );
    }

    #[test]
    fn indexed_files_give_the_rows_of_a_region() {
        let mut writer = bgzf::Writer::new(Vec::new());
        writer.write_all(CATALOG.as_bytes()).unwrap();
        let data = writer.finish().unwrap();
        let layout = tabix::Layout::generic([1, 2, 2]).skipping(1);
        let index = tabix::build(Cursor::new(&data), layout, false).unwrap();
        let index = Index::read(Cursor::new(index)).unwrap();
        assert_eq!(index.skip(), 1);
        let mut reader = Bgzf::new(Cursor::new(data.clone()));
        let found = header(&mut reader).unwrap().unwrap();
        let layout = Layout::sniff(&found).unwrap();
        let mut rows = Vec::new();
        query(
            &index,
            &mut reader,
            &layout,
            ("1", Region::between(0, 1_500)),
            |position, value, line| {
                rows.push((position, value > 8.0, line.ends_with("rs1")));
            },
        )
        .unwrap();
        assert_eq!(rows, [(999, true, true)]);
        let mut all = Vec::new();
        let read_layout = read(Bgzf::new(Cursor::new(data)), |contig, position, _, _| {
            all.push((contig.to_owned(), position));
        })
        .unwrap();
        assert_eq!(read_layout, Some(layout));
        assert_eq!(
            all,
            [
                ("1".to_owned(), 999),
                ("1".to_owned(), 1_999),
                ("2".to_owned(), 499)
            ]
        );
        assert_eq!(
            read(Cursor::new("sample\tpop\nS1\tEUR\n"), |_, _, _, _| {}).unwrap(),
            None
        );
    }
}
