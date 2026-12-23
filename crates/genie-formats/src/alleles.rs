//! Tables that define the alleles of genes, such as `*2` of `TPMT`. genie has one with it, from
//! CPIC, and people can write their own.
//!
//! A table is a text file with tabs between its columns. The header line names the columns
//! `gene`, `allele` and `function`, and one column for each genome, such as `hg38`. The column of
//! a genome has the changes that make the allele there, with commas between them:
//!
//! - `6-18143724-C-G` is a change, as gnomAD writes it.
//! - `6-18143724-C-G?` is a change that the allele can have or not have.
//! - `6-18143724-C-G=` is a change that does not alter the protein. An allele keeps its function
//!   with it. The mark counts for all lines of the gene. A change that breaks the splicing must
//!   not have it.
//! - `=` is the allele that the genome has.
//! - `structure` is a deletion of the gene, extra copies or a part of another gene.
//! - `.` is an allele without a definition for the genome.
//!
//! An allele that can have several forms has a line for each one. Lines at the start with `#` can
//! give the source and the version of the table.

use std::io::BufRead;

use genie_core::same_contig;
use genie_core::star::{Allele, Change, Definition, Gene};

use crate::text::lines;
use crate::{Error, Reason};

/// The alleles of CPIC for the genes that `PharmVar` does not have. `tools/cpic.py` writes the
/// file. CPIC gives its content to the public domain, with CC0 1.0.
pub const CPIC: &str = include_str!("../data/cpic.tsv");

/// The genes of a table on one genome.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Table {
    /// Who made the definitions, or an empty text.
    pub source: String,
    pub version: String,
    pub genes: Vec<Gene>,
}

/// The name that genie has for a genome, from the name of a column.
fn genome(name: &str) -> String {
    match name.to_ascii_lowercase().as_str() {
        "grch38" => "hg38".to_owned(),
        "grch37" => "hg19".to_owned(),
        lower => lower.to_owned(),
    }
}

/// The places of the columns of a table.
struct Columns {
    gene: usize,
    allele: usize,
    function: Option<usize>,
    changes: usize,
}

impl Columns {
    fn of(header: &str, wanted: &str) -> Result<Self, Reason> {
        let names: Vec<String> = header.split('\t').map(|name| genome(name.trim())).collect();
        let find = |wanted: &str| names.iter().position(|name| name == wanted);
        let (Some(gene), Some(allele)) = (find("gene"), find("allele")) else {
            return Err(Reason::AlleleHeader);
        };
        Ok(Self {
            gene,
            allele,
            function: find("function"),
            changes: find(&genome(wanted)).ok_or(Reason::AlleleGenome)?,
        })
    }
}

/// A line of a table, before its changes have places in a gene.
struct Row {
    name: String,
    function: String,
    definition: Written,
}

/// A definition as the table writes it.
enum Written {
    Changes(Vec<Marked>),
    Structure,
    Missing,
}

/// A change with its marks.
struct Marked {
    change: Change,
    /// True for a change that the allele can lack.
    is_optional: bool,
    /// True for a change that does not alter the protein.
    is_silent: bool,
}

/// The contig of a change, and the change.
fn change(text: &str) -> Option<(&str, Marked)> {
    let bare = text.trim_end_matches(['?', '=']);
    let marks = &text[bare.len()..];
    if !matches!(marks, "" | "?" | "=" | "?=" | "=?") {
        return None;
    }
    let text = bare;
    // The name of a contig can have a hyphen, so the parts count from the end.
    let mut parts = text.rsplitn(4, '-');
    let alternate = parts.next()?.to_ascii_uppercase();
    let reference = parts.next()?.to_ascii_uppercase();
    let position = parts.next()?.parse::<u64>().ok()?.checked_sub(1)?;
    let contig = parts.next()?;
    let is_bases = |text: &str| {
        !text.is_empty()
            && text
                .bytes()
                .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'))
    };
    let is_good = !contig.is_empty()
        && is_bases(&reference)
        && is_bases(&alternate)
        && reference != alternate;
    let change = Change {
        position,
        reference,
        alternate,
    };
    is_good.then_some((
        contig,
        Marked {
            change,
            is_optional: marks.contains('?'),
            is_silent: marks.contains('='),
        },
    ))
}

/// Reads a definition, and puts the contig of its changes in `contig`.
fn definition(text: &str, contig: &mut String) -> Result<Written, Reason> {
    match text {
        "" | "." => return Ok(Written::Missing),
        "=" => return Ok(Written::Changes(Vec::new())),
        text if text.eq_ignore_ascii_case("structure") => return Ok(Written::Structure),
        _ => {}
    }
    let mut changes = Vec::new();
    for text in text.split(',') {
        let (own, change) = change(text.trim()).ok_or(Reason::BadChange)?;
        if contig.is_empty() {
            own.clone_into(contig);
        }
        if !same_contig(own, contig) {
            return Err(Reason::TwoContigs);
        }
        changes.push(change);
    }
    Ok(Written::Changes(changes))
}

/// The gene of some rows.
fn gene(symbol: String, contig: String, rows: Vec<Row>) -> Gene {
    let written = rows.iter().filter_map(|row| match &row.definition {
        Written::Changes(changes) => Some(changes),
        Written::Structure | Written::Missing => None,
    });
    let written: Vec<&Marked> = written.flatten().collect();
    let mut changes: Vec<Change> = written.iter().map(|own| own.change.clone()).collect();
    changes.sort_unstable();
    changes.dedup();
    let place = |own: &Marked| changes.binary_search(&own.change).ok();
    let silent = written.iter().filter(|own| own.is_silent);
    let mut silent: Vec<usize> = silent.filter_map(|own| place(own)).collect();
    silent.sort_unstable();
    silent.dedup();
    let places = |written: &[Marked], wanted: bool| {
        let written = written.iter().filter(|own| own.is_optional == wanted);
        written.filter_map(place).collect()
    };
    let alleles = rows.into_iter().map(|row| Allele {
        definition: match &row.definition {
            Written::Changes(written) => Definition::Changes {
                has: places(written, false),
                may: places(written, true),
            },
            Written::Structure => Definition::Structure,
            Written::Missing => Definition::Missing,
        },
        name: row.name,
        function: row.function,
    });
    Gene {
        symbol,
        contig,
        alleles: alleles.collect(),
        silent,
        changes,
    }
}

/// Reads the alleles of a table on a genome, such as `hg38`.
pub fn read(reader: impl BufRead, genome: &str) -> Result<Table, Error> {
    let mut table = Table::default();
    let mut columns: Option<Columns> = None;
    let mut genes: Vec<(String, String, Vec<Row>)> = Vec::new();
    lines(reader, |number, line| {
        let fail = |reason| Error::Format {
            line: number,
            reason,
        };
        let line = line.trim_start_matches('\u{feff}');
        if let Some(comment) = line.strip_prefix('#') {
            if let Some((key, value)) = comment.split_once(':') {
                match key.trim() {
                    "source" => value.trim().clone_into(&mut table.source),
                    "version" => value.trim().clone_into(&mut table.version),
                    _ => {}
                }
            }
            return Ok(());
        }
        if line.trim().is_empty() {
            return Ok(());
        }
        let Some(columns) = &columns else {
            columns = Some(Columns::of(line, genome).map_err(fail)?);
            return Ok(());
        };
        let fields: Vec<&str> = line.split('\t').map(str::trim).collect();
        let field = |column: usize| fields.get(column).copied().unwrap_or_default();
        let (symbol, name) = (field(columns.gene), field(columns.allele));
        if symbol.is_empty() || name.is_empty() {
            return Err(fail(Reason::MissingField));
        }
        let place = genes.iter().position(|(known, _, _)| known == symbol);
        let place = place.unwrap_or_else(|| {
            genes.push((symbol.to_owned(), String::new(), Vec::new()));
            genes.len() - 1
        });
        let (_, contig, rows) = &mut genes[place];
        rows.push(Row {
            name: name.to_owned(),
            function: columns.function.map(field).unwrap_or_default().to_owned(),
            definition: definition(field(columns.changes), contig).map_err(fail)?,
        });
        Ok(())
    })?;
    if columns.is_none() {
        return Err(Error::Invalid(Reason::AlleleHeader));
    }
    table.genes = genes
        .into_iter()
        .map(|(symbol, contig, rows)| gene(symbol, contig, rows))
        .collect();
    Ok(table)
}

#[cfg(test)]
mod tests {
    use super::{CPIC, Table, read};
    use crate::{Error, Reason};
    use genie_core::star::{Allele, Change, Definition};

    const TABLE: &str = "\
# source: Our lab
# version: 2026-12-23
# Alleles that we test for
gene\tallele\tfunction\thg38\tGRCh37

TPMT\t*1\tNormal function\t=\t=
TPMT\t*2\tNo function\t6-18143724-C-G\t6-18143955-C-G
TPMT\t*3A\tNo function\t6-18138997-C-T, 6-18130687-T-C\t.
NAT9\tslow\t\tchr17-100-at-a?,17-50-G-T\t
TPMT\t*9\t\tstructure\tStructure
NAT9\tfast\n";

    fn table(genome: &str) -> Table {
        read(TABLE.as_bytes(), genome).unwrap()
    }

    fn change(position: u64, reference: &str, alternate: &str) -> Change {
        Change {
            position,
            reference: reference.to_owned(),
            alternate: alternate.to_owned(),
        }
    }

    fn changes(has: &[usize], may: &[usize]) -> Definition {
        Definition::Changes {
            has: has.to_vec(),
            may: may.to_vec(),
        }
    }

    #[test]
    fn reads_the_alleles_of_each_gene() {
        let table = table("hg38");
        assert_eq!(
            (table.source.as_str(), table.version.as_str()),
            ("Our lab", "2026-12-23")
        );
        let [tpmt, nat] = &table.genes[..] else {
            panic!("{:?}", table.genes)
        };
        assert_eq!((tpmt.symbol.as_str(), tpmt.contig.as_str()), ("TPMT", "6"));
        assert_eq!(
            (nat.symbol.as_str(), nat.contig.as_str()),
            ("NAT9", "chr17")
        );
        assert_eq!(
            tpmt.changes,
            [
                change(18_130_686, "T", "C"),
                change(18_138_996, "C", "T"),
                change(18_143_723, "C", "G")
            ]
        );
        let alleles: Vec<_> = tpmt
            .alleles
            .iter()
            .map(|allele| {
                (
                    allele.name.as_str(),
                    allele.function.as_str(),
                    &allele.definition,
                )
            })
            .collect();
        assert_eq!(
            alleles,
            [
                ("*1", "Normal function", &changes(&[], &[])),
                ("*2", "No function", &changes(&[2], &[])),
                ("*3A", "No function", &changes(&[1, 0], &[])),
                ("*9", "", &Definition::Structure),
            ]
        );
        assert_eq!(nat.changes, [change(49, "G", "T"), change(99, "AT", "A")]);
        assert_eq!(nat.alleles[0].definition, changes(&[0], &[1]));
        assert_eq!(nat.alleles[1].definition, Definition::Missing);
    }

    #[test]
    fn each_genome_has_its_own_column() {
        for genome in ["hg19", "GRCh37", "grch37"] {
            let table = table(genome);
            assert_eq!(table.genes[0].changes, [change(18_143_954, "C", "G")]);
            let definitions = table.genes[0]
                .alleles
                .iter()
                .map(|allele| &allele.definition);
            assert_eq!(
                definitions.collect::<Vec<_>>(),
                [
                    &changes(&[], &[]),
                    &changes(&[0], &[]),
                    &Definition::Missing,
                    &Definition::Structure
                ]
            );
            assert_eq!(table.genes[1].contig, "");
        }
    }

    #[test]
    fn a_name_of_a_contig_can_have_a_hyphen() {
        let text = "gene\tallele\thg38\nHLA-A\t*01:01\tHLA-A*01:01-x-5-A-C\n";
        let table = read(text.as_bytes(), "hg38").unwrap();
        assert_eq!(table.genes[0].contig, "HLA-A*01:01-x");
        assert_eq!(table.genes[0].changes, [change(4, "A", "C")]);
        assert_eq!(table.genes[0].alleles[0].function, "");
    }

    /// Excel puts a mark at the start of a text file, and it ends lines in the way of Windows.
    #[test]
    fn a_table_can_come_from_a_spreadsheet() {
        let text = "\u{feff}Gene\tAllele\tFunction\tHG38\r\nTPMT\t*1\tNormal\t=\r\n";
        let table = read(text.as_bytes(), "hg38").unwrap();
        assert_eq!(table.genes[0].alleles[0].definition, changes(&[], &[]));
        assert_eq!(table.genes[0].alleles[0].function, "Normal");
    }

    /// The first allele of each gene is the usual one, and each allele has a definition on both
    /// genomes. hg38 has a silent change in `G6PD`.
    #[test]
    fn the_table_of_cpic_has_definitions_for_both_genomes() {
        for (genome, own) in [("hg38", 1), ("hg19", 0)] {
            let table = read(CPIC.as_bytes(), genome).unwrap();
            assert!(table.source.starts_with("CPIC"));
            assert!(table.version.starts_with('v'), "{}", table.version);
            let genes: Vec<&str> = table
                .genes
                .iter()
                .map(|gene| gene.symbol.as_str())
                .collect();
            assert_eq!(
                genes.join(" "),
                "ABCG2 CACNA1S CFTR G6PD IFNL3 MT-RNR1 RYR1 TPMT UGT1A1 VKORC1"
            );
            for gene in &table.genes {
                let size = |allele: &Allele| match &allele.definition {
                    Definition::Changes { has, may } => has.len() + may.len(),
                    other => panic!("{} {}: {other:?}", gene.symbol, allele.name),
                };
                let usual = if gene.symbol == "G6PD" { own } else { 0 };
                assert_eq!(size(&gene.alleles[0]), usual, "{}", gene.symbol);
                assert!(gene.alleles[1..].iter().all(|allele| size(allele) > 0));
            }
        }
    }

    /// The mark is for a change of the gene, so one line with it is enough.
    #[test]
    fn a_change_can_have_a_mark_for_a_protein_that_stays_the_same() {
        let text = "gene\tallele\thg38\nG6PD\tA\tX-9-A-G,X-5-C-T=,X-7-C-T\n\
                    G6PD\tB\tX-5-C-T,X-7-C-T?=\nG6PD\tC\tX-7-C-T=?,X-5-C-T=\n";
        let table = read(text.as_bytes(), "hg38").unwrap();
        let gene = &table.genes[0];
        assert_eq!(gene.changes.len(), 3);
        assert_eq!(gene.silent, [0, 1]);
        let definitions: Vec<_> = gene.alleles.iter().map(|one| &one.definition).collect();
        assert_eq!(
            definitions,
            [
                &changes(&[2, 0, 1], &[]),
                &changes(&[0], &[1]),
                &changes(&[0], &[1])
            ]
        );
    }

    /// Only `G6PD` has such changes in the table of CPIC, `c.1311C>T` and `c.384C>T`.
    #[test]
    fn the_table_of_cpic_marks_the_changes_that_keep_the_protein() {
        for (genome, places) in [
            ("hg38", [154_532_438, 154_535_268]),
            ("hg19", [153_760_653, 153_763_483]),
        ] {
            let table = read(CPIC.as_bytes(), genome).unwrap();
            for gene in &table.genes {
                let silent = gene
                    .silent
                    .iter()
                    .map(|place| gene.changes[*place].position);
                let expected = if gene.symbol == "G6PD" {
                    &places[..]
                } else {
                    &[]
                };
                assert_eq!(silent.collect::<Vec<_>>(), expected, "{}", gene.symbol);
            }
        }
    }

    /// CPIC has T>C for F508C, which makes serine. The table has the T>G of cysteine.
    #[test]
    fn the_table_of_cpic_has_the_right_change_for_f508c() {
        for (genome, position) in [("hg38", 117_559_593), ("hg19", 117_199_647)] {
            let table = read(CPIC.as_bytes(), genome).unwrap();
            let cftr = table.genes.iter().find(|gene| gene.symbol == "CFTR");
            let changes = cftr.unwrap().changes.iter();
            let own: Vec<(&str, &str)> = changes
                .filter(|change| change.position == position)
                .map(|change| (change.reference.as_str(), change.alternate.as_str()))
                .collect();
            assert_eq!(own, [("T", "G")], "{genome}");
        }
    }

    fn fault(text: &str) -> (Option<u64>, Reason) {
        match read(text.as_bytes(), "hg38") {
            Err(Error::Format { line, reason }) => (Some(line), reason),
            Err(Error::Invalid(reason)) => (None, reason),
            other => panic!("{other:?}"),
        }
    }

    #[test]
    fn says_what_is_wrong_with_a_table() {
        assert_eq!(fault(""), (None, Reason::AlleleHeader));
        assert_eq!(fault("# source: x\n"), (None, Reason::AlleleHeader));
        assert_eq!(fault("gene\tname\thg38\n"), (Some(1), Reason::AlleleHeader));
        assert_eq!(
            fault("symbol\tallele\thg38\n"),
            (Some(1), Reason::AlleleHeader)
        );
        assert_eq!(
            fault("\ngene\tallele\tmm39\n"),
            (Some(2), Reason::AlleleGenome)
        );
        let row = |row: &str| fault(&format!("gene\tallele\thg38\n{row}\n"));
        assert_eq!(row("\t*1\t="), (Some(2), Reason::MissingField));
        assert_eq!(row("TPMT\t\t="), (Some(2), Reason::MissingField));
        for bad in [
            "6-18143724-C",
            "6-0-C-G",
            "6-x-C-G",
            "-5-C-G",
            "6-5-C-N",
            "6-5--G",
            "6-5-C-",
            "6-5-C-C",
            "6-5-C-G,",
            "6-5-C-G??",
            "6-5-C-G==",
            "6-5-C-G?=?",
            "rs1800462",
            "=,6-5-C-G",
        ] {
            assert_eq!(
                row(&format!("TPMT\t*2\t{bad}")),
                (Some(2), Reason::BadChange),
                "{bad}"
            );
        }
        assert_eq!(
            row("TPMT\t*2\t6-5-C-G,7-5-C-G"),
            (Some(2), Reason::TwoContigs)
        );
        assert_eq!(
            row("TPMT\t*2\t6-5-C-G\nTPMT\t*3\t7-5-C-G"),
            (Some(3), Reason::TwoContigs)
        );
    }
}
