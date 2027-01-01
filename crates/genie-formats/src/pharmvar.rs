//! The star alleles of `PharmVar`, from its API. The API needs the key of an account, and each
//! person has their own. The terms of `PharmVar` allow its data for research only.
//!
//! An allele has its changes as HGVS names on a genome, such as `NC_000010.11:g.94775416T>C`. A
//! name of a deletion or an insertion does not have all of its bases, so the reader needs the
//! bases of the genome too.

use std::time::Duration;

use genie_core::Region;
use genie_core::star::{Allele, Change, Definition, Gene, main_name};

use crate::http::{self, Url};
use crate::json::{self, Json};
use crate::pace::Pace;

/// The address of the API of `PharmVar`.
pub const API: &str = "https://www.pharmvar.org/api-service";
/// The header with the key.
const KEY: &str = "Api-Key";
/// `PharmVar` asks for at most 2 questions in a second.
static PACE: Pace = Pace::within(2, Duration::from_secs(1));
/// The largest answer that genie reads. `CYP2D6` has the most alleles.
const MOST: u64 = 64_000_000;

/// The name that `PharmVar` has for a genome.
fn collection(genome: &str) -> Option<&'static str> {
    match genome {
        "hg38" => Some("GRCh38"),
        "hg19" => Some("GRCh37"),
        _ => None,
    }
}

/// The part of the address of the question for the genes of `PharmVar`.
const GENES: &str = "/genes/list";

/// The part of the address of the question for the alleles of a gene. None for a genome that
/// `PharmVar` does not have.
pub fn gene_path(symbol: &str, genome: &str) -> Option<String> {
    let collection = collection(genome)?;
    Some(format!("/genes/{symbol}?reference-collection={collection}"))
}

/// The genes in an answer.
pub fn genes_answer(text: &str) -> Result<Vec<String>, String> {
    let answer = json::parse(text)?;
    let genes = answer.list().ok_or_else(invalid)?;
    let names: Option<Vec<String>> = genes.iter().map(Json::text).collect();
    names.ok_or_else(invalid)
}

fn invalid() -> String {
    "The answer of PharmVar is not valid.".to_owned()
}

/// A change as its HGVS name describes it: the bases that go, and the bases that come in their
/// place.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Named {
    region: Region,
    /// The bases of the genome, when the name has them.
    old: Option<String>,
    new: New,
    /// True for a change that does not alter the protein.
    is_silent: bool,
}

#[derive(Debug, Clone, PartialEq, Eq)]
enum New {
    Bases(String),
    /// A second copy of the region.
    Copy,
}

/// An allele before its changes have their bases.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Raw {
    name: String,
    function: String,
    /// None for an allele with a description in place of its changes.
    changes: Option<Vec<Result<Named, String>>>,
}

/// The alleles of a gene, which still need the bases of the genome.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Answer {
    symbol: String,
    /// The contig of the changes, for example `chr10`.
    pub contig: String,
    alleles: Vec<Raw>,
}

/// The contig of a sequence of a human genome, for example `chr10` for `NC_000010.11`.
fn contig(sequence: &str) -> Option<String> {
    let number = sequence.strip_prefix("NC_")?.split('.').next()?;
    match number.parse::<u32>().ok()? {
        number @ 1..=22 => Some(format!("chr{number}")),
        23 => Some("chrX".to_owned()),
        24 => Some("chrY".to_owned()),
        _ => None,
    }
}

/// Reads a change such as `94775416T>C`, `94775416_94775418del` or `94775416_94775417insA`. The
/// first None is for a name with another form, and the second one for a base that stays the same.
fn named(text: &str) -> Result<Option<Named>, ()> {
    let digits = |text: &str| text.bytes().take_while(u8::is_ascii_digit).count();
    let (first, rest) = text.split_at(digits(text));
    let first: u64 = first.parse().map_err(|_| ())?;
    let (last, rest) = match rest.strip_prefix('_') {
        Some(rest) => {
            let (last, rest) = rest.split_at(digits(rest));
            (last.parse().map_err(|_| ())?, rest)
        }
        None => (first, rest),
    };
    let bases = |text: &str| {
        let is_good = text
            .bytes()
            .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T'));
        is_good.then(|| text.to_owned()).ok_or(())
    };
    let some = |text: &str| {
        if text.is_empty() {
            Err(())
        } else {
            bases(text)
        }
    };
    let old = |text: &str| bases(text).map(|old| (!old.is_empty()).then_some(old));
    let start = first.checked_sub(1).ok_or(())?;
    let region = Region::new(start, last).ok_or(())?;
    if rest == "=" {
        return Ok(None);
    }
    let change = if let Some((before, after)) = rest.split_once('>') {
        if before == after {
            return Ok(None);
        }
        Named {
            region,
            old: Some(some(before)?),
            new: New::Bases(some(after)?),
            is_silent: false,
        }
    } else if let Some(rest) = rest.strip_prefix("del") {
        let (removed, inserted) = match rest.split_once("ins") {
            Some((removed, inserted)) => (removed, some(inserted)?),
            None => (rest, String::new()),
        };
        Named {
            region,
            old: old(removed)?,
            new: New::Bases(inserted),
            is_silent: false,
        }
    } else if let Some(copied) = rest.strip_prefix("dup") {
        Named {
            region,
            old: old(copied)?,
            new: New::Copy,
            is_silent: false,
        }
    } else if let Some(inserted) = rest.strip_prefix("ins") {
        // The new bases stand between two bases that are neighbors.
        if last != first + 1 {
            return Err(());
        }
        Named {
            region: Region::new(first, first).ok_or(())?,
            old: None,
            new: New::Bases(some(inserted)?),
            is_silent: false,
        }
    } else {
        return Err(());
    };
    Ok(Some(change))
}

/// True for an impact on the protein that is none, such as `P33P`. A change that breaks the
/// splicing has a text such as `splicing defect`, also when the amino acid stays the same.
fn is_silent(impact: &str) -> bool {
    let impact = impact.strip_prefix("p.").unwrap_or(impact);
    let digits = |letter: char| letter.is_ascii_digit();
    let Some((before, rest)) = impact.split_once(digits) else {
        return false;
    };
    let after = rest.trim_start_matches(digits);
    let is_name = !before.is_empty() && before.bytes().all(|byte| byte.is_ascii_alphabetic());
    is_name && (after == before || after == "=")
}

/// The changes of an allele on a genome, and the sequence that they are on.
fn changes(
    variants: &[Json],
    collection: &str,
    sequence: &mut Option<String>,
) -> Result<Vec<Result<Named, String>>, String> {
    let mut changes = Vec::new();
    for variant in variants {
        let collections = variant.get("referenceCollections").and_then(Json::list);
        let is_own = |known: &Json| known.text().as_deref() == Some(collection);
        if collections.is_some_and(|known| !known.iter().any(is_own)) {
            continue;
        }
        let name = variant
            .get("hgvs")
            .and_then(Json::text)
            .ok_or_else(invalid)?;
        let (own, change) = name.split_once(":g.").ok_or_else(invalid)?;
        let own = own.trim();
        if sequence.get_or_insert_with(|| own.to_owned()) != own {
            return Err("The answer of PharmVar has changes on more than one sequence.".to_owned());
        }
        let impact = variant.get("impact").and_then(Json::text);
        let is_silent = impact.is_some_and(|impact| is_silent(impact.trim()));
        match named(change.trim()) {
            Ok(Some(change)) => changes.push(Ok(Named {
                is_silent,
                ..change
            })),
            Ok(None) => {}
            Err(()) => changes.push(Err(name)),
        }
    }
    Ok(changes)
}

/// The order of names with their numbers as numbers, so that `*2` stands before `*10`.
fn natural(name: &str) -> Vec<(u64, String)> {
    let mut parts: Vec<(u64, String)> = vec![(0, String::new())];
    for letter in name.chars() {
        let last = parts.len() - 1;
        let (number, text) = &mut parts[last];
        match letter.to_digit(10) {
            Some(digit) if text.is_empty() => {
                *number = number.saturating_mul(10).saturating_add(u64::from(digit));
            }
            Some(digit) => parts.push((u64::from(digit), String::new())),
            None => text.push(letter),
        }
    }
    parts
}

/// Reads the answer for the alleles of a gene on a genome.
pub fn gene_answer(text: &str, genome: &str) -> Result<Answer, String> {
    let answer = json::parse(text)?;
    let wanted = collection(genome)
        .ok_or_else(|| "PharmVar has no alleles for the genome that is open.".to_owned())?;
    let symbol = answer
        .get("geneSymbol")
        .and_then(Json::text)
        .ok_or_else(invalid)?;
    let listed = answer
        .get("alleles")
        .and_then(Json::list)
        .ok_or_else(invalid)?;
    let mut sequence = None;
    let mut alleles = Vec::new();
    for allele in listed {
        if allele.get("activeInd") == Some(&Json::Bool(false)) {
            continue;
        }
        let name = allele
            .get("alleleName")
            .and_then(Json::text)
            .ok_or_else(invalid)?;
        let name = name.strip_prefix(&symbol).unwrap_or(&name).trim();
        let variants = allele
            .get("variants")
            .and_then(Json::list)
            .unwrap_or_default();
        let changes = changes(variants, wanted, &mut sequence)?;
        let described = allele.get("description").and_then(Json::text);
        let is_described = described.is_some_and(|text| !text.trim().is_empty());
        alleles.push(Raw {
            name: name.to_owned(),
            function: allele
                .get("function")
                .and_then(Json::text)
                .unwrap_or_default(),
            changes: (!variants.is_empty() || !is_described).then_some(changes),
        });
    }
    // The usual allele stands first.
    let usual = if symbol == "NAT2" { "*4" } else { "*1" };
    alleles.sort_by_cached_key(|allele| (allele.name != usual, natural(&allele.name)));
    let sequence = sequence.ok_or_else(invalid)?;
    Ok(Answer {
        symbol,
        contig: contig(&sequence).ok_or_else(invalid)?,
        alleles,
    })
}

impl Answer {
    fn named(&self) -> impl Iterator<Item = &Named> {
        let changes = self.alleles.iter().flat_map(|allele| &allele.changes);
        changes.flatten().filter_map(|change| change.as_ref().ok())
    }

    /// The region that has all changes, with room to move one to the left.
    pub fn region(&self) -> Region {
        const ROOM: u64 = 500;
        let start = self.named().map(|change| change.region.start()).min();
        let end = self.named().map(|change| change.region.end()).max();
        Region::between(
            start.unwrap_or_default().saturating_sub(ROOM),
            end.unwrap_or_default() + ROOM,
        )
    }

    /// The changes with names that genie cannot read. Their alleles have no definition.
    pub fn unread(&self) -> Vec<&str> {
        let changes = self.alleles.iter().flat_map(|allele| &allele.changes);
        let names = changes.flatten().filter_map(|change| change.as_ref().err());
        let mut names: Vec<&str> = names.map(String::as_str).collect();
        names.sort_unstable();
        names.dedup();
        names
    }

    /// The gene with its alleles, from the bases of the genome at [`Answer::region`].
    pub fn gene(&self, bases: &[u8]) -> Result<Gene, String> {
        let start = self.region().start();
        // Where the usual allele is the one of the genome, another allele without changes has no
        // definition. Only a subvariant can be the same as its main allele.
        let is_blank = |raw: &Raw| raw.changes.as_ref().is_some_and(Vec::is_empty);
        let is_usual_blank = self.alleles.first().is_some_and(is_blank);
        let mut alleles = Vec::new();
        for (place, raw) in self.alleles.iter().enumerate() {
            let is_same = place > 0 && is_usual_blank && is_blank(raw);
            let changes = match &raw.changes {
                None => Err(Definition::Structure),
                Some(_) if is_same && main_name(&raw.name).is_none() => Err(Definition::Missing),
                Some(changes) if changes.iter().any(Result::is_err) => Err(Definition::Missing),
                Some(changes) => Ok(changes.iter().flatten()),
            };
            let changes = match changes {
                Ok(changes) => Ok(changes
                    .map(|change| self.change(change, bases, start))
                    .collect::<Result<Vec<Change>, String>>()?),
                Err(definition) => Err(definition),
            };
            alleles.push((raw, changes));
        }
        let written = alleles
            .iter()
            .filter_map(|(_, changes)| changes.as_ref().ok());
        let mut changes: Vec<Change> = written.flatten().cloned().collect();
        changes.sort_unstable();
        changes.dedup();
        let place = |change: &Change| changes.binary_search(change).ok();
        let mut silent = Vec::new();
        for named in self.named().filter(|named| named.is_silent) {
            silent.extend(place(&self.change(named, bases, start)?));
        }
        silent.sort_unstable();
        silent.dedup();
        let alleles = alleles.into_iter().map(|(raw, own)| Allele {
            name: raw.name.clone(),
            function: raw.function.clone(),
            definition: match own {
                Ok(own) => Definition::Changes {
                    has: own.iter().filter_map(place).collect(),
                    may: Vec::new(),
                },
                Err(definition) => definition,
            },
        });
        Ok(Gene {
            symbol: self.symbol.clone(),
            contig: self.contig.clone(),
            alleles: alleles.collect(),
            silent,
            changes,
        })
    }

    /// A change with its bases.
    fn change(&self, named: &Named, bases: &[u8], start: u64) -> Result<Change, String> {
        let region = named.region;
        let place = |position: u64| usize::try_from(position.checked_sub(start)?).ok();
        let own = place(region.start())
            .zip(place(region.end()))
            .and_then(|(from, to)| bases.get(from..to))
            .map(|own| String::from_utf8_lossy(own).to_ascii_uppercase());
        let other = || {
            let (contig, place) = (&self.contig, region.start() + 1);
            format!("The genome has other bases at {contig}:{place} than PharmVar.")
        };
        let own = own.ok_or_else(other)?;
        if named.old.as_ref().is_some_and(|old| *old != own) {
            return Err(other());
        }
        let new = match &named.new {
            New::Bases(new) => new.clone(),
            New::Copy => own.repeat(2),
        };
        Change::of(bases, start, region, &new).ok_or_else(other)
    }
}

/// Asks the API a question with a key.
fn get(address: &str, key: &str) -> Result<String, String> {
    PACE.wait();
    let url = Url::parse(address).map_err(|error| error.to_string())?;
    let headers = [(KEY.to_owned(), key.trim().to_owned())];
    let (status, body) = http::ask(&url, &headers, MOST).map_err(|error| error.to_string())?;
    match status {
        200 => Ok(String::from_utf8_lossy(&body).into_owned()),
        401 | 403 => Err(
            "PharmVar does not accept the key. An account of PharmVar shows its key \
                          on the page of its settings."
                .to_owned(),
        ),
        404 => Err("PharmVar does not have this gene.".to_owned()),
        status => Err(format!("PharmVar answered with the status {status}.")),
    }
}

/// Asks the API at an address for the genes that `PharmVar` has.
pub fn ask_genes_at(api: &str, key: &str) -> Result<Vec<String>, String> {
    genes_answer(&get(&format!("{api}{GENES}"), key)?)
}

/// Asks the API at an address for the alleles of a gene on a genome, such as `hg38`.
pub fn ask_gene_at(api: &str, key: &str, symbol: &str, genome: &str) -> Result<Answer, String> {
    let path = gene_path(symbol, genome)
        .ok_or_else(|| "PharmVar has no alleles for the genome that is open.".to_owned())?;
    gene_answer(&get(&format!("{api}{path}"), key)?, genome)
}

/// No test asks `PharmVar` itself, because that needs a key. The answers here are made up from the
/// public description of the API at <https://www.pharmvar.org/documentation>.
#[cfg(test)]
mod tests {
    use genie_core::Region;
    use genie_core::star::{Change, Definition};

    use super::{
        Answer, New, ask_gene_at, ask_genes_at, contig, gene_answer, gene_path, genes_answer,
        is_silent, named, natural,
    };
    use crate::server::serve;

    /// The bases of the genome from place 0. The changes stand at the end of it.
    fn genome() -> Vec<u8> {
        let mut bases = vec![b'G'; 1_000];
        bases.extend_from_slice(b"ATCACACATT");
        bases.extend_from_slice(&[b'G'; 1_000]);
        bases
    }

    fn variant(name: &str, collection: &str) -> String {
        format!(
            r#"{{"hgvs":"{name}","position":"1","referenceCollections":["{collection}"],
            "referenceLocation":"Sequence Start","rsId":"rs1","variantId":"7"}}"#
        )
    }

    fn on(change: &str) -> String {
        variant(&format!("NC_000010.11:g.{change}"), "GRCh38")
    }

    fn allele(name: &str, more: &str, variants: &[String]) -> String {
        let variants = variants.join(",");
        format!(
            r#"{{"alleleName":"CYP9Z9{name}","geneSymbol":"CYP9Z9","pvId":"PV1",{more}
            "function":"function of {name}","variants":[{variants}]}}"#
        )
    }

    fn answer(symbol: &str, alleles: &[String]) -> String {
        let alleles = alleles.join(",");
        format!(r#"{{"geneSymbol":"{symbol}","hgncId":"1","alleles":[{alleles}]}}"#)
    }

    fn read(alleles: &[String]) -> Answer {
        gene_answer(&answer("CYP9Z9", alleles), "hg38").unwrap()
    }

    fn change(position: u64, reference: &str, alternate: &str) -> Change {
        Change {
            position,
            reference: reference.to_owned(),
            alternate: alternate.to_owned(),
        }
    }

    #[test]
    fn asks_for_a_gene_on_a_genome() {
        let path = |genome| gene_path("CYP2C19", genome);
        let expected = "/genes/CYP2C19?reference-collection=GRCh";
        assert_eq!(path("hg38"), Some(format!("{expected}38")));
        assert_eq!(path("hg19"), Some(format!("{expected}37")));
        assert_eq!(path("mm39"), None);
    }

    #[test]
    fn reads_the_genes() {
        let genes = genes_answer(r#"["CYP2C19", "CYP2D6"]"#).unwrap();
        assert_eq!(genes, ["CYP2C19", "CYP2D6"]);
        for bad in ["{}", "[null]", r#"["CYP2D6", {}]"#] {
            assert_eq!(
                genes_answer(bad).unwrap_err(),
                "The answer of PharmVar is not valid."
            );
        }
        assert!(genes_answer("<html>").is_err());
    }

    #[test]
    fn the_alleles_have_their_changes_on_the_genome() {
        let answer = read(&[
            allele("*10", r#""alleleType":"Core","#, &[on("1001A>G")]),
            allele(
                "*2.001",
                r#""alleleType":"Sub","coreAllele":"CYP9Z9*2","#,
                &[on("1001A>G"), on("1002T>T"), on("1010_1011insC")],
            ),
            allele("*2", "", &[on("1001A>G"), on("1005_1006del")]),
            allele("*5", r#""description":"The whole gene is deleted.","#, &[]),
            allele("*1", r#""description":"","#, &[]),
            allele("*7", r#""activeInd":false,"#, &[on("1003C>A")]),
        ]);
        assert_eq!(answer.contig, "chr10");
        assert_eq!(answer.region(), Region::new(500, 1_510).unwrap());
        assert_eq!(answer.unread(), [""; 0]);
        let gene = answer.gene(&genome()[500..1_510]).unwrap();
        assert_eq!(
            (gene.symbol.as_str(), gene.contig.as_str()),
            ("CYP9Z9", "chr10")
        );
        assert_eq!(
            gene.changes,
            [
                change(1_000, "A", "G"),
                change(1_001, "TCA", "T"),
                change(1_009, "T", "TC")
            ]
        );
        let has = |has: &[usize]| Definition::Changes {
            has: has.to_vec(),
            may: Vec::new(),
        };
        let alleles = gene.alleles.iter();
        let alleles = alleles.map(|allele| (allele.name.as_str(), allele.definition.clone()));
        assert_eq!(
            alleles.collect::<Vec<_>>(),
            [
                ("*1", has(&[])),
                ("*2", has(&[0, 1])),
                ("*2.001", has(&[0, 2])),
                ("*5", Definition::Structure),
                ("*10", has(&[0])),
            ]
        );
        assert_eq!(gene.alleles[1].function, "function of *2");
    }

    /// An answer can have the names of a change on more sequences than the genome.
    #[test]
    fn changes_on_other_sequences_are_left_out() {
        let others = [
            variant("NG_008384.3:g.24179G>A", "RefSeqGene"),
            on("1001A>G"),
            variant("NC_000010.10:g.96541616G>A", "GRCh37"),
        ];
        let answer = read(&[allele("*1", "", &[]), allele("*2", "", &others)]);
        let gene = answer.gene(&genome()[500..1_501]).unwrap();
        assert_eq!(gene.changes, [change(1_000, "A", "G")]);
        let mixed = [on("1001A>G"), variant("NC_000011.10:g.5C>T", "GRCh38")];
        let error = gene_answer(
            &super::tests::answer("CYP9Z9", &[allele("*2", "", &mixed)]),
            "hg38",
        );
        assert_eq!(
            error.unwrap_err(),
            "The answer of PharmVar has changes on more than one sequence."
        );
    }

    /// An allele with a change that genie cannot read keeps its name, and has no definition.
    #[test]
    fn a_change_with_another_form_leaves_its_allele_without_a_definition() {
        let answer = read(&[
            allele("*1", "", &[]),
            allele("*2", "", &[on("1001A>G"), on("1003CA[5]")]),
            allele("*3", "", &[on("1003CA[5]")]),
            allele("*4", "", &[on("1001A>G")]),
        ]);
        assert_eq!(answer.unread(), ["NC_000010.11:g.1003CA[5]"]);
        let gene = answer.gene(&genome()[500..1_501]).unwrap();
        let missing = gene
            .alleles
            .iter()
            .filter(|allele| allele.definition == Definition::Missing);
        let missing: Vec<&str> = missing.map(|allele| allele.name.as_str()).collect();
        assert_eq!(missing, ["*2", "*3"]);
        assert_eq!(gene.changes.len(), 1);
    }

    #[test]
    fn an_allele_without_changes_can_be_the_one_of_the_genome() {
        let missing = |alleles: &[String]| {
            let answer = read(alleles);
            let start = usize::try_from(answer.region().start()).unwrap();
            let gene = answer.gene(&genome()[start..]).unwrap();
            let missing = gene.alleles.into_iter();
            let missing = missing.filter(|allele| allele.definition == Definition::Missing);
            missing
                .map(|allele| allele.name)
                .collect::<Vec<_>>()
                .join(" ")
        };
        let own = [on("1001A>G")];
        let (empty, two) = (allele("*13", "", &[]), allele("*2", "", &own));
        let sub = allele("*1.001", "", &[]);
        // The genome has the usual allele, so nothing shows what `*13` is.
        assert_eq!(
            missing(&[allele("*1", "", &[]), sub.clone(), empty.clone(), two]),
            "*13"
        );
        // The genome has `*13`, as hg38 has `CYP2C19*38`.
        assert_eq!(missing(&[allele("*1", "", &own), sub, empty]), "");
    }

    #[test]
    fn reads_the_names_of_changes() {
        let read = |text: &str| {
            named(text).map(|change| {
                change.map(|change| {
                    let new = match change.new {
                        New::Bases(bases) => bases,
                        New::Copy => "copy".to_owned(),
                    };
                    let (start, end) = (change.region.start(), change.region.end());
                    format!("{start} {end} {} {new}", change.old.unwrap_or_default())
                })
            })
        };
        for (text, expected) in [
            ("5C>T", "4 5 C T"),
            ("5del", "4 5  "),
            ("5delC", "4 5 C "),
            ("5_7del", "4 7  "),
            ("5_7delinsAG", "4 7  AG"),
            ("5_7delCCCinsAG", "4 7 CCC AG"),
            ("5_6insACGT", "5 5  ACGT"),
            ("5dup", "4 5  copy"),
            ("5_7dupCAG", "4 7 CAG copy"),
        ] {
            assert_eq!(read(text), Ok(Some(expected.to_owned())), "{text}");
        }
        assert_eq!((read("5C>C"), read("5=")), (Ok(None), Ok(None)));
        for bad in [
            "", "C>T", "0C>T", "5", "5C>", "5>T", "5C>N", "7_5del", "5_del", "5_8insA", "5insA",
            "5_6ins", "5delins", "5inv", "5delX", "5dupX",
        ] {
            assert_eq!(read(bad), Err(()), "{bad}");
        }
    }

    /// The impact that breaks `CYP2C19*2` is a splicing defect, though its codon keeps the amino
    /// acid.
    #[test]
    fn a_change_that_keeps_the_protein_is_silent() {
        for (impact, expected) in [
            ("P33P", true),
            ("p.P33P", true),
            ("p.Pro33=", true),
            ("Pro33Pro", true),
            ("P33S", false),
            ("P33Pfs", false),
            ("splicing defect", false),
            ("M1", false),
            ("33=", false),
            ("33", false),
            ("=", false),
            ("", false),
        ] {
            assert_eq!(is_silent(impact), expected, "{impact}");
        }
        let with = |change: &str, impact: &str| {
            let place = r#""position":"1""#;
            on(change).replace(place, &format!(r#"{place},"impact":"{impact}""#))
        };
        let gene = read(&[
            allele("*1", "", &[on("1001=")]),
            allele("*2", "", &[with("1001A>G", "splicing defect")]),
            allele("*2.001", "", &[on("1001A>G"), with("1002T>C", " P33P ")]),
            allele("*3.001", "", &[with("1002T>C", "P33P")]),
        ]);
        let gene = gene.gene(&genome()[500..]).unwrap();
        assert_eq!(gene.changes.len(), 2);
        assert_eq!(gene.silent, [1]);
    }

    #[test]
    fn a_copy_doubles_its_bases() {
        let answer = read(&[
            allele("*1", "", &[]),
            allele("*2", "", &[on("1005_1006dup")]),
        ]);
        let gene = answer.gene(&genome()[504..1_506]).unwrap();
        assert_eq!(gene.changes, [change(1_001, "T", "TCA")]);
    }

    /// The bases of the answer must be the bases of the genome that is open.
    #[test]
    fn another_genome_gets_no_alleles() {
        for change in ["1001C>G", "1001_1002delAC"] {
            let answer = read(&[allele("*2", "", &[on(change)])]);
            let start = usize::try_from(answer.region().start()).unwrap();
            assert_eq!(
                answer.gene(&genome()[start..]).unwrap_err(),
                "The genome has other bases at chr10:1001 than PharmVar."
            );
            assert!(answer.gene(b"ACGT").is_err());
        }
        let text = super::tests::answer("CYP9Z9", &[allele("*2", "", &[on("1001A>G")])]);
        assert_eq!(
            gene_answer(&text, "mm39").unwrap_err(),
            "PharmVar has no alleles for the genome that is open."
        );
    }

    #[test]
    fn the_usual_allele_stands_first() {
        let names = |symbol: &str, names: &[&str]| {
            let alleles = names.iter().map(|name| {
                let variants = if *name == "*9" {
                    vec![on("1001A>G")]
                } else {
                    Vec::new()
                };
                allele(name, "", &variants).replace("CYP9Z9", symbol)
            });
            let answer = answer(symbol, &alleles.collect::<Vec<_>>());
            let answer = gene_answer(&answer, "hg38").unwrap();
            let names = answer.alleles.into_iter().map(|allele| allele.name);
            names.collect::<Vec<_>>().join(" ")
        };
        let all = ["*10", "*9", "*4", "*1.010", "*1.002", "*1"];
        assert_eq!(names("CYP9Z9", &all), "*1 *1.002 *1.010 *4 *9 *10");
        assert_eq!(names("NAT2", &all), "*4 *1 *1.002 *1.010 *9 *10");
        assert!(natural("*2") < natural("*2A"));
        assert!(natural("*2A") < natural("*2B"));
        assert!(natural("99999999999999999999999") > natural("5"));
    }

    #[test]
    fn a_sequence_of_a_chromosome_has_its_name() {
        for (sequence, expected) in [
            ("NC_000001.11", Some("chr1")),
            ("NC_000022.11", Some("chr22")),
            ("NC_000023.11", Some("chrX")),
            ("NC_000024.10", Some("chrY")),
            ("NC_012920.1", None),
            ("NG_008384.3", None),
        ] {
            assert_eq!(contig(sequence).as_deref(), expected);
        }
    }

    #[test]
    fn an_answer_with_another_form_is_not_valid() {
        let bad = |text: &str| gene_answer(text, "hg38").unwrap_err();
        let invalid = "The answer of PharmVar is not valid.";
        for text in [
            "{}",
            r#"{"geneSymbol":"CYP9Z9"}"#,
            r#"{"geneSymbol":"CYP9Z9","alleles":[{}]}"#,
            r#"{"geneSymbol":"CYP9Z9","alleles":[{"alleleName":"*2","variants":[{}]}]}"#,
            r#"{"geneSymbol":"CYP9Z9","alleles":[{"alleleName":"*2","variants":[{"hgvs":"x"}]}]}"#,
            // No allele has a change, so the contig is not known.
            r#"{"geneSymbol":"CYP9Z9","alleles":[{"alleleName":"*1"}]}"#,
        ] {
            assert_eq!(bad(text), invalid, "{text}");
        }
        let gene = [allele("*2", "", &[variant("NG_008384.3:g.5C>T", "GRCh38")])];
        assert_eq!(bad(&answer("CYP9Z9", &gene)), invalid);
    }

    /// `PharmVar` answers only to a key, and no message of genie shows it.
    #[test]
    fn the_key_goes_to_the_server() {
        let gene = answer("CYP9Z9", &[allele("*2", "", &[on("1001A>G")])]);
        let server = serve(vec![
            ("/genes/list".to_owned(), br#"["CYP9Z9"]"#.to_vec()),
            ("/genes/CYP9Z9".to_owned(), gene.into_bytes()),
        ]);
        let api = server.url("/keyed");
        assert_eq!(ask_genes_at(&api, " sesame\n").unwrap(), ["CYP9Z9"]);
        let gene = ask_gene_at(&api, "sesame", "CYP9Z9", "hg38").unwrap();
        assert_eq!(gene.contig, "chr10");
        let refused = ask_gene_at(&api, "wrong-key", "CYP9Z9", "hg38").unwrap_err();
        assert_eq!(
            refused,
            "PharmVar does not accept the key. An account of PharmVar shows its key on the page of \
             its settings."
        );
        let error = |symbol, genome| ask_gene_at(&api, "sesame", symbol, genome).unwrap_err();
        assert_eq!(error("CYP1", "hg38"), "PharmVar does not have this gene.");
        assert_eq!(
            error("CYP9Z9", "mm39"),
            "PharmVar has no alleles for the genome that is open."
        );
    }
}
