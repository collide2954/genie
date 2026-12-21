//! Allele frequencies and the constraint of genes from the gnomAD API. A question is for one
//! variant or for one gene. The answer about a variant has the counts of the exomes, of the
//! genomes and of each genetic ancestry group.

use genie_core::gene::Gene;

use crate::http::{self, Url};
use crate::json::{self, Json};
use crate::pace::Pace;

/// The address of the gnomAD API.
pub const API: &str = "https://gnomad.broadinstitute.org/api";
/// The genetic ancestry groups of gnomAD that a card shows, with their names.
const GROUPS: [(&str, &str); 11] = [
    ("afr", "African/African American"),
    ("amr", "Admixed American"),
    ("asj", "Ashkenazi Jewish"),
    ("eas", "East Asian"),
    ("fin", "European (Finnish)"),
    ("mid", "Middle Eastern"),
    ("nfe", "European (non-Finnish)"),
    ("sas", "South Asian"),
    ("ami", "Amish"),
    ("remaining", "Remaining"),
    ("oth", "Remaining"),
];

/// The gnomAD data set of a genome and its name, as v4.1 for hg38 and v2.1.1 for hg19.
pub fn dataset(genome: &str) -> Option<(&'static str, &'static str)> {
    match genome {
        "hg38" => Some(("gnomad_r4", "gnomAD v4.1")),
        "hg19" => Some(("gnomad_r2_1", "gnomAD v2.1.1")),
        _ => None,
    }
}

fn bases(allele: &str) -> bool {
    !allele.is_empty()
        && allele
            .bytes()
            .all(|base| matches!(base.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
}

/// The gnomAD name of a variant, as `1-55051215-G-GA`. It has the chromosome without `chr` and
/// the position of the first base from 1. Then come the two alleles without the bases at their
/// ends that they share, as gnomAD writes them. None for a contig that gnomAD does not have, or
/// for an allele that is not bases.
pub fn variant_id(contig: &str, position: u64, reference: &str, alternate: &str) -> Option<String> {
    let chromosome = contig.strip_prefix("chr").unwrap_or(contig);
    let numbered = chromosome
        .parse::<u8>()
        .is_ok_and(|number| (1..=22).contains(&number));
    if !(numbered || chromosome == "X" || chromosome == "Y") {
        return None;
    }
    if !bases(reference) || !bases(alternate) {
        return None;
    }
    let (mut reference, mut alternate) = (
        reference.to_ascii_uppercase().into_bytes(),
        alternate.to_ascii_uppercase().into_bytes(),
    );
    while reference.len() > 1 && alternate.len() > 1 && reference.last() == alternate.last() {
        reference.pop();
        alternate.pop();
    }
    let mut position = position;
    while reference.len() > 1 && alternate.len() > 1 && reference[0] == alternate[0] {
        reference.remove(0);
        alternate.remove(0);
        position += 1;
    }
    let (reference, alternate) = (
        String::from_utf8_lossy(&reference),
        String::from_utf8_lossy(&alternate),
    );
    Some(format!("{chromosome}-{position}-{reference}-{alternate}"))
}

/// The body of the question about a variant to the gnomAD API.
pub fn question(id: &str, dataset: &str) -> String {
    let counts = "ac an ac_hom populations { id ac an }";
    let query = format!(
        "query($id: String!, $dataset: DatasetId!) {{ variant(variantId: $id, dataset: $dataset) \
         {{ variant_id exome {{ {counts} }} genome {{ {counts} }} }} }}"
    );
    format!(r#"{{"query":"{query}","variables":{{"id":"{id}","dataset":"{dataset}"}}}}"#)
}

/// The alleles of a group of samples, with the alternate alleles and all alleles.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Count {
    pub alternate: u64,
    pub total: u64,
}

impl Count {
    /// The share of alternate alleles, from 0 to 1. None without alleles.
    pub fn frequency(self) -> Option<f64> {
        (self.total > 0).then(|| self.alternate as f64 / self.total as f64)
    }

    fn add(self, other: Self) -> Self {
        Self {
            alternate: self.alternate + other.alternate,
            total: self.total + other.total,
        }
    }
}

/// The frequencies of a variant in gnomAD, with the exomes and the genomes together.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Frequencies {
    pub all: Count,
    /// The samples with two alternate alleles.
    pub homozygotes: u64,
    /// The counts of each genetic ancestry group, by its name, in the order of `GROUPS`.
    pub groups: Vec<(&'static str, Count)>,
}

fn number(value: Option<&Json>) -> u64 {
    match value {
        Some(Json::Number(number)) if *number >= 0.0 => *number as u64,
        _ => 0,
    }
}

/// The data with a name in an answer of the gnomAD API, for example "variant". None when gnomAD
/// does not have it, and an error for another message of gnomAD.
fn named<'a>(answer: &'a Json, name: &str) -> Result<Option<&'a Json>, String> {
    let data = answer.get("data").and_then(|data| data.get(name));
    if let Some(data) = data.filter(|data| !matches!(data, Json::Null)) {
        return Ok(Some(data));
    }
    let message = answer
        .get("errors")
        .and_then(Json::list)
        .and_then(<[Json]>::first)
        .and_then(|error| error.get("message"))
        .and_then(Json::text);
    match message {
        Some(message) if !message.to_ascii_lowercase().contains("not found") => {
            Err(format!("gnomAD says: {message}"))
        }
        _ => Ok(None),
    }
}

/// The answer of the gnomAD API about a variant. It gives the frequencies, or None when gnomAD
/// does not have the variant, or why the answer is not valid.
pub fn answer(text: &str) -> Result<Option<Frequencies>, String> {
    let answer = json::parse(text)?;
    let Some(variant) = named(&answer, "variant")? else {
        return Ok(None);
    };
    let mut frequencies = Frequencies::default();
    let mut groups = [Count::default(); GROUPS.len()];
    for part in ["exome", "genome"] {
        let Some(counts) = variant.get(part).filter(|part| !matches!(part, Json::Null)) else {
            continue;
        };
        frequencies.all = frequencies.all.add(Count {
            alternate: number(counts.get("ac")),
            total: number(counts.get("an")),
        });
        frequencies.homozygotes += number(counts.get("ac_hom"));
        for group in counts
            .get("populations")
            .and_then(Json::list)
            .unwrap_or(&[])
        {
            let id = group.get("id").and_then(Json::text).unwrap_or_default();
            if let Some(at) = GROUPS.iter().position(|(known, _)| *known == id) {
                groups[at] = groups[at].add(Count {
                    alternate: number(group.get("ac")),
                    total: number(group.get("an")),
                });
            }
        }
    }
    frequencies.groups = GROUPS
        .iter()
        .zip(groups)
        .filter(|(_, count)| count.total > 0)
        .map(|((_, name), count)| (*name, count))
        .collect();
    Ok(Some(frequencies))
}

/// A share as a percent with three digits, for example `0.0123 %`, `1.23 %` or `100 %`.
pub fn percent(share: f64) -> String {
    let value = share * 100.0;
    if value <= 0.0 {
        return "0 %".to_owned();
    }
    let digits = (2 - value.log10().floor() as i32).clamp(0, 8) as usize;
    format!("{value:.digits$} %")
}

/// What gnomAD knows about the variants of a gene that it expects and the variants that it finds.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Constraint {
    /// The upper end of the 90 % interval of the observed over the expected loss-of-function
    /// variants (LOEUF).
    pub loeuf: Option<f64>,
    /// The probability that the gene does not tolerate the loss of one copy.
    pub pli: Option<f64>,
    /// The Z score of the missense variants.
    pub missense: Option<f64>,
    /// The loss-of-function variants that gnomAD finds and that it expects.
    pub observed: Option<f64>,
    pub expected: Option<f64>,
    /// What gnomAD says is unusual about the gene, for example `outlier_syn`.
    pub flags: Vec<String>,
}

/// The gnomAD data about the genes of a genome.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Genes {
    /// The name of the genome in the gnomAD API.
    pub genome: &'static str,
    /// The release, as a card names it.
    pub name: &'static str,
    /// A gene with a LOEUF under this limit does not tolerate a loss of function.
    pub limit: f64,
}

/// The gnomAD data about the genes of a human genome. The genes of hs1 get the data of hg38.
pub fn genes(genome: &str) -> Option<Genes> {
    let (genome, name, limit) = match genome {
        "hg38" | "hs1" => ("GRCh38", "gnomAD v4.1", 0.45),
        "hg19" => ("GRCh37", "gnomAD v2.1.1", 0.35),
        _ => return None,
    };
    Some(Genes {
        genome,
        name,
        limit,
    })
}

/// The body of the question about the constraint of a gene.
pub fn gene_question(gene: &Gene, genome: &str) -> String {
    let key = match gene {
        Gene::Id(_) => "gene_id",
        Gene::Symbol(_) => "gene_symbol",
    };
    let query = format!(
        "query($gene: String!, $genome: ReferenceGenomeId!) {{ \
         gene({key}: $gene, reference_genome: $genome) {{ gene_id symbol \
         gnomad_constraint {{ exp_lof obs_lof oe_lof_upper pli mis_z flags }} }} }}"
    );
    let name = gene.name();
    format!(r#"{{"query":"{query}","variables":{{"gene":"{name}","genome":"{genome}"}}}}"#)
}

/// The answer of the gnomAD API about a gene. None when gnomAD has no constraint for it.
pub fn gene_answer(text: &str) -> Result<Option<Constraint>, String> {
    let answer = json::parse(text)?;
    let Some(gene) = named(&answer, "gene")? else {
        return Ok(None);
    };
    let found = gene.get("gnomad_constraint");
    let Some(found) = found.filter(|found| !matches!(found, Json::Null)) else {
        return Ok(None);
    };
    let value = |key| match found.get(key) {
        Some(Json::Number(value)) => Some(*value),
        _ => None,
    };
    Ok(Some(Constraint {
        loeuf: value("oe_lof_upper"),
        pli: value("pli"),
        missense: value("mis_z"),
        observed: value("obs_lof"),
        expected: value("exp_lof"),
        flags: found
            .get("flags")
            .and_then(Json::list)
            .unwrap_or(&[])
            .iter()
            .filter_map(Json::text)
            .collect(),
    }))
}

/// Asks a gnomAD API at an address about a gene.
pub fn ask_gene_at(url: &Url, gene: &Gene, genome: &str) -> Result<Option<Constraint>, String> {
    gene_answer(&post(url, &gene_question(gene, genome))?)
}

/// Asks the gnomAD API about a gene.
pub fn ask_gene(gene: &Gene, genome: &str) -> Result<Option<Constraint>, String> {
    let url = Url::parse(API).map_err(|error| error.to_string())?;
    ask_gene_at(&url, gene, genome)
}

/// The questions to gnomAD. gnomAD allows about 10 in a minute, and genie asks at most 8.
static PACE: Pace = Pace::new(8);

/// Posts a question to a gnomAD API when it is its turn, and gives the text of the answer.
fn post(url: &Url, question: &str) -> Result<String, String> {
    PACE.wait();
    let body = http::post(url, "application/json", question.as_bytes())
        .map_err(|error| error.to_string())?;
    Ok(String::from_utf8_lossy(&body).into_owned())
}

/// Asks a gnomAD API at an address about a variant of a data set.
pub fn ask_at(url: &Url, id: &str, dataset: &str) -> Result<Option<Frequencies>, String> {
    answer(&post(url, &question(id, dataset))?)
}

/// Asks the gnomAD API about a variant of a data set.
pub fn ask(id: &str, dataset: &str) -> Result<Option<Frequencies>, String> {
    let url = Url::parse(API).map_err(|error| error.to_string())?;
    ask_at(&url, id, dataset)
}

#[cfg(test)]
mod tests {
    use genie_core::gene::Gene;

    use super::{
        Constraint, Count, answer, ask, ask_at, ask_gene, ask_gene_at, dataset, gene_answer,
        gene_question, genes, percent, question, variant_id,
    };
    use crate::http::Url;
    use crate::json;
    use crate::server::serve;

    /// The real gnomAD API, asked for APOE rs429358 on hg38 and on hg19, and for an insertion that
    /// gnomAD does not have.
    #[test]
    #[ignore = "asks the real gnomAD API"]
    fn real_gnomad_answers() {
        for (id, dataset) in [
            ("19-44908684-T-C", "gnomad_r4"),
            ("19-45411941-T-C", "gnomad_r2_1"),
            ("1-100000-C-CGATTACAGATTACA", "gnomad_r4"),
        ] {
            let found = ask(id, dataset);
            println!("{id} {dataset}: {found:?}");
            let found = found.unwrap();
            if id.starts_with("1-") {
                assert_eq!(found, None);
            } else {
                let found = found.unwrap();
                assert!(found.all.total > 100_000, "{found:?}");
                assert!(!found.groups.is_empty(), "{found:?}");
            }
        }
    }

    const ANSWER: &str = r#"{"data":{"variant":{"variant_id":"19-44908684-T-C",
        "exome":{"ac":100,"an":1000,"ac_hom":4,"populations":[
            {"id":"afr","ac":30,"an":100},{"id":"afr_XX","ac":10,"an":50},
            {"id":"nfe","ac":70,"an":900},{"id":"XX","ac":50,"an":500}]},
        "genome":{"ac":20,"an":200,"ac_hom":1,"populations":[
            {"id":"afr","ac":20,"an":100},{"id":"remaining","ac":0,"an":100}]}}}}"#;

    #[test]
    fn variants_get_the_names_of_gnomad() {
        assert_eq!(
            variant_id("chr1", 55_051_215, "g", "GA").as_deref(),
            Some("1-55051215-G-GA")
        );
        assert_eq!(
            variant_id("X", 100, "CTT", "CT").as_deref(),
            Some("X-100-CT-C"),
            "shared bases at the end go"
        );
        assert_eq!(
            variant_id("chr2", 100, "AC", "AG").as_deref(),
            Some("2-101-C-G"),
            "shared bases at the start go"
        );
        for (contig, alternate) in [
            ("chrM", "T"),
            ("chrUn_x", "T"),
            ("chr1", "<DEL>"),
            ("chr1", "*"),
        ] {
            assert_eq!(
                variant_id(contig, 1, "A", alternate),
                None,
                "{contig} {alternate}"
            );
        }
        assert_eq!(dataset("hg38"), Some(("gnomad_r4", "gnomAD v4.1")));
        assert_eq!(dataset("mm39"), None);
    }

    #[test]
    fn questions_are_json_with_the_variant_and_the_data_set() {
        let body = question("1-55051215-G-GA", "gnomad_r4");
        let parsed = json::parse(&body).unwrap();
        let variables = parsed.get("variables").unwrap();
        assert_eq!(
            variables.get("id").and_then(json::Json::text).as_deref(),
            Some("1-55051215-G-GA")
        );
        let query = parsed.get("query").and_then(json::Json::text).unwrap();
        assert!(
            query.contains("variant(variantId: $id, dataset: $dataset)"),
            "{query}"
        );
        assert!(
            query.contains("genome { ac an ac_hom populations { id ac an } }"),
            "{query}"
        );
    }

    #[test]
    fn answers_add_the_exomes_and_the_genomes() {
        let found = answer(ANSWER).unwrap().unwrap();
        assert_eq!(
            found.all,
            Count {
                alternate: 120,
                total: 1_200
            }
        );
        assert_eq!(found.homozygotes, 5);
        assert_eq!(
            found.groups,
            [
                (
                    "African/African American",
                    Count {
                        alternate: 50,
                        total: 200
                    }
                ),
                (
                    "European (non-Finnish)",
                    Count {
                        alternate: 70,
                        total: 900
                    }
                ),
                (
                    "Remaining",
                    Count {
                        alternate: 0,
                        total: 100
                    }
                ),
            ]
        );
        let missing = r#"{"errors":[{"message":"Variant not found"}],"data":{"variant":null}}"#;
        assert_eq!(answer(missing), Ok(None));
        let wrong = r#"{"errors":[{"message":"Unknown dataset"}],"data":null}"#;
        assert_eq!(
            answer(wrong),
            Err("gnomAD says: Unknown dataset".to_owned())
        );
        assert!(answer("<html>").is_err());
    }

    const GENE: &str = r#"{"data":{"gene":{"gene_id":"ENSG00000141510","symbol":"TP53",
        "gnomad_constraint":{"exp_lof":46.47306585931068,"obs_lof":12,"oe_lof":0.2582,
        "oe_lof_lower":0.1654631160963161,"oe_lof_upper":0.4183620979251529,
        "pli":0.999595868281925,"mis_z":1.121638987172852,"lof_z":4.2898,"flags":[]}}}}"#;

    /// The real gnomAD API, asked for a gene by its ID and for a gene that it does not have.
    #[test]
    #[ignore = "asks the real gnomAD API"]
    fn real_gnomad_answers_about_genes() {
        let gene = Gene::Id("ENSG00000012048".to_owned());
        let found = ask_gene(&gene, "GRCh38").unwrap().unwrap();
        println!("{found:?}");
        assert!(found.loeuf.unwrap() > 0.5);
        let missing = ask_gene(&Gene::Symbol("NOGENE1".to_owned()), "GRCh38");
        assert_eq!(missing, Ok(None));
    }

    #[test]
    fn questions_about_a_gene_give_its_id_or_its_symbol() {
        for (gene, name, field) in [
            (
                Gene::Symbol("TP53".to_owned()),
                "TP53",
                "gene(gene_symbol: $gene, reference_genome: $genome)",
            ),
            (
                Gene::Id("ENSG00000141510".to_owned()),
                "ENSG00000141510",
                "gene(gene_id: $gene, reference_genome: $genome)",
            ),
        ] {
            let parsed = json::parse(&gene_question(&gene, "GRCh38")).unwrap();
            let variables = parsed.get("variables").unwrap();
            let text = |key| variables.get(key).and_then(json::Json::text);
            assert_eq!(text("gene").as_deref(), Some(name));
            assert_eq!(text("genome").as_deref(), Some("GRCh38"));
            let query = parsed.get("query").and_then(json::Json::text).unwrap();
            assert!(query.contains(field), "{query}");
            assert!(query.contains("oe_lof_upper"), "{query}");
        }
    }

    #[test]
    fn answers_about_a_gene_give_its_constraint() {
        let found = gene_answer(GENE).unwrap().unwrap();
        assert_eq!(
            found,
            Constraint {
                loeuf: Some(0.418_362_097_925_152_9),
                pli: Some(0.999_595_868_281_925),
                missense: Some(1.121_638_987_172_852),
                observed: Some(12.0),
                expected: Some(46.473_065_859_310_68),
                flags: Vec::new(),
            }
        );
        let flagged = GENE.replace(r#""flags":[]"#, r#""flags":["outlier_syn"]"#);
        let found = gene_answer(&flagged).unwrap().unwrap();
        assert_eq!(found.flags, ["outlier_syn"]);
        for none in [
            r#"{"data":{"gene":{"gene_id":"ENSG1","symbol":"XIST","gnomad_constraint":null}}}"#,
            r#"{"errors":[{"message":"Gene not found"}],"data":{"gene":null}}"#,
        ] {
            assert_eq!(gene_answer(none), Ok(None), "{none}");
        }
        let wrong = r#"{"errors":[{"message":"Unknown genome"}],"data":null}"#;
        let says = Err("gnomAD says: Unknown genome".to_owned());
        assert_eq!(gene_answer(wrong), says);
        assert!(gene_answer("<html>").is_err());
    }

    #[test]
    fn each_human_genome_has_its_gnomad_release_for_genes() {
        let shown = |genome| genes(genome).map(|found| (found.genome, found.name, found.limit));
        assert_eq!(shown("hg38"), Some(("GRCh38", "gnomAD v4.1", 0.45)));
        assert_eq!(shown("hs1"), Some(("GRCh38", "gnomAD v4.1", 0.45)));
        assert_eq!(shown("hg19"), Some(("GRCh37", "gnomAD v2.1.1", 0.35)));
        assert_eq!(shown("mm39"), None);
    }

    #[test]
    fn the_api_answers_a_question_about_a_gene() {
        let server = serve(vec![("/api".to_owned(), GENE.as_bytes().to_vec())]);
        let url = Url::parse(&server.url("/api")).unwrap();
        let gene = Gene::Symbol("TP53".to_owned());
        let found = ask_gene_at(&url, &gene, "GRCh38").unwrap().unwrap();
        assert_eq!(found.observed, Some(12.0));
        assert_eq!(server.requests(), 1);
    }

    #[test]
    fn percents_keep_three_digits() {
        let shown: Vec<String> = [0.0, 0.000_123, 0.012_34, 0.5, 1.0]
            .into_iter()
            .map(percent)
            .collect();
        assert_eq!(shown, ["0 %", "0.0123 %", "1.23 %", "50.0 %", "100 %"]);
        assert_eq!(Count::default().frequency(), None);
    }

    #[test]
    fn the_api_answers_a_posted_question() {
        let server = serve(vec![("/api".to_owned(), ANSWER.as_bytes().to_vec())]);
        let url = Url::parse(&server.url("/api")).unwrap();
        let found = ask_at(&url, "19-44908684-T-C", "gnomad_r4")
            .unwrap()
            .unwrap();
        assert_eq!(found.all.total, 1_200);
        assert_eq!(server.requests(), 1);
    }
}
