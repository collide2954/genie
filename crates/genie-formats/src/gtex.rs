//! The expression of a gene in the tissues of GTEx, from the API of the GTEx portal. The first
//! question finds the GENCODE ID of the gene, and the second asks for its median TPM in each
//! tissue.

use genie_core::gene::Gene;
use genie_core::grouped;

use crate::http::{self, Url};
use crate::json::{self, Json};
use crate::pace::Pace;

/// The address of the API of the GTEx portal.
pub const API: &str = "https://gtexportal.org/api/v2";
/// The GTEx release that genie asks for, as a card names it.
pub const NAME: &str = "GTEx v10";
/// The release in the API, and the GENCODE version of its genes.
const DATASET: &str = "gtex_v10";
const GENCODE: &str = "v39";
/// The questions to the GTEx portal, at most 20 in a minute.
static PACE: Pace = Pace::new(20);
/// The tissues of GTEx by their IDs in the API, with the names of the cards.
const TISSUES: [(&str, &str); 54] = [
    ("Adipose_Subcutaneous", "Adipose, subcutaneous"),
    ("Adipose_Visceral_Omentum", "Adipose, visceral"),
    ("Adrenal_Gland", "Adrenal gland"),
    ("Artery_Aorta", "Artery, aorta"),
    ("Artery_Coronary", "Artery, coronary"),
    ("Artery_Tibial", "Artery, tibial"),
    ("Bladder", "Bladder"),
    ("Brain_Amygdala", "Brain, amygdala"),
    (
        "Brain_Anterior_cingulate_cortex_BA24",
        "Brain, cingulate cortex",
    ),
    ("Brain_Caudate_basal_ganglia", "Brain, caudate"),
    (
        "Brain_Cerebellar_Hemisphere",
        "Brain, cerebellar hemisphere",
    ),
    ("Brain_Cerebellum", "Brain, cerebellum"),
    ("Brain_Cortex", "Brain, cortex"),
    ("Brain_Frontal_Cortex_BA9", "Brain, frontal cortex"),
    ("Brain_Hippocampus", "Brain, hippocampus"),
    ("Brain_Hypothalamus", "Brain, hypothalamus"),
    (
        "Brain_Nucleus_accumbens_basal_ganglia",
        "Brain, nucleus accumbens",
    ),
    ("Brain_Putamen_basal_ganglia", "Brain, putamen"),
    ("Brain_Spinal_cord_cervical_c-1", "Brain, spinal cord"),
    ("Brain_Substantia_nigra", "Brain, substantia nigra"),
    ("Breast_Mammary_Tissue", "Breast"),
    ("Cells_Cultured_fibroblasts", "Fibroblasts"),
    ("Cells_EBV-transformed_lymphocytes", "Lymphocytes (EBV)"),
    ("Cervix_Ectocervix", "Cervix, ectocervix"),
    ("Cervix_Endocervix", "Cervix, endocervix"),
    ("Colon_Sigmoid", "Colon, sigmoid"),
    ("Colon_Transverse", "Colon, transverse"),
    ("Esophagus_Gastroesophageal_Junction", "Esophagus, junction"),
    ("Esophagus_Mucosa", "Esophagus, mucosa"),
    ("Esophagus_Muscularis", "Esophagus, muscularis"),
    ("Fallopian_Tube", "Fallopian tube"),
    ("Heart_Atrial_Appendage", "Heart, atrial appendage"),
    ("Heart_Left_Ventricle", "Heart, left ventricle"),
    ("Kidney_Cortex", "Kidney, cortex"),
    ("Kidney_Medulla", "Kidney, medulla"),
    ("Liver", "Liver"),
    ("Lung", "Lung"),
    ("Minor_Salivary_Gland", "Salivary gland"),
    ("Muscle_Skeletal", "Skeletal muscle"),
    ("Nerve_Tibial", "Tibial nerve"),
    ("Ovary", "Ovary"),
    ("Pancreas", "Pancreas"),
    ("Pituitary", "Pituitary"),
    ("Prostate", "Prostate"),
    ("Skin_Not_Sun_Exposed_Suprapubic", "Skin, not sun exposed"),
    ("Skin_Sun_Exposed_Lower_leg", "Skin, sun exposed"),
    ("Small_Intestine_Terminal_Ileum", "Small intestine"),
    ("Spleen", "Spleen"),
    ("Stomach", "Stomach"),
    ("Testis", "Testis"),
    ("Thyroid", "Thyroid"),
    ("Uterus", "Uterus"),
    ("Vagina", "Vagina"),
    ("Whole_Blood", "Whole blood"),
];

/// The median expression of a gene in a tissue, in transcripts per million (TPM).
#[derive(Debug, Clone, PartialEq)]
pub struct Tissue {
    pub name: String,
    pub median: f64,
}

/// The part of the address of the question that finds the GENCODE ID of a gene.
pub fn gene_path(gene: &Gene) -> String {
    format!(
        "/reference/gene?geneId={}&gencodeVersion={GENCODE}&genomeBuild=GRCh38%2Fhg38",
        gene.name()
    )
}

/// The part of the address of the question about the medians of a GENCODE ID.
pub fn median_path(id: &str) -> String {
    format!("/expression/medianGeneExpression?gencodeId={id}&datasetId={DATASET}")
}

/// The rows of an answer, or why it is not valid.
fn rows(answer: &Json) -> Result<&[Json], String> {
    answer
        .get("data")
        .and_then(Json::list)
        .ok_or_else(|| "The answer of the GTEx portal is not valid.".to_owned())
}

/// The GENCODE ID in the answer about a gene, or None when GTEx does not have the gene. When
/// more than one gene answers to a symbol, the gene with that symbol comes first.
pub fn gene_answer(text: &str, gene: &Gene) -> Result<Option<String>, String> {
    let answer = json::parse(text)?;
    let rows = rows(&answer)?;
    let named = |row: &&Json| {
        let symbol = row.get("geneSymbol").and_then(Json::text);
        symbol.is_some_and(|symbol| symbol.eq_ignore_ascii_case(gene.name()))
    };
    let Some(row) = rows.iter().find(named).or_else(|| rows.first()) else {
        return Ok(None);
    };
    let allowed = |byte: u8| byte.is_ascii_alphanumeric() || b"._-".contains(&byte);
    row.get("gencodeId")
        .and_then(Json::text)
        .filter(|id| !id.is_empty() && id.bytes().all(allowed))
        .map(Some)
        .ok_or_else(|| "The answer of the GTEx portal is not valid.".to_owned())
}

/// The tissues in the answer about the medians, the highest first.
pub fn median_answer(text: &str) -> Result<Vec<Tissue>, String> {
    let answer = json::parse(text)?;
    let mut tissues: Vec<Tissue> = rows(&answer)?
        .iter()
        .filter_map(|row| {
            let Some(Json::Number(median)) = row.get("median") else {
                return None;
            };
            let id = row.get("tissueSiteDetailId").and_then(Json::text)?;
            let known = TISSUES.iter().find(|(known, _)| *known == id);
            let name = known.map_or_else(|| id.replace('_', " "), |(_, name)| (*name).to_owned());
            Some(Tissue {
                name,
                median: median.max(0.0),
            })
        })
        .collect();
    tissues.sort_by(|one, other| other.median.total_cmp(&one.median));
    Ok(tissues)
}

/// A median as a card shows it, for example "347", "21.3", "0.42" or "0".
pub fn amount(median: f64) -> String {
    if median <= 0.0 {
        "0".to_owned()
    } else if median < 0.995 {
        format!("{median:.2}")
    } else if median < 99.95 {
        format!("{median:.1}")
    } else {
        grouped(median.round() as u64)
    }
}

/// The text of an address of the API, when it is the turn of the question.
fn get(address: &str) -> Result<String, String> {
    PACE.wait();
    let bytes = Url::parse(address)
        .and_then(|url| http::get(&url))
        .map_err(|error| error.to_string())?;
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

/// Asks the API at an address for the expression of a gene. None when GTEx does not have the
/// gene.
pub fn ask_at(api: &str, gene: &Gene) -> Result<Option<Vec<Tissue>>, String> {
    let answer = get(&format!("{api}{}", gene_path(gene)))?;
    let Some(id) = gene_answer(&answer, gene)? else {
        return Ok(None);
    };
    let tissues = median_answer(&get(&format!("{api}{}", median_path(&id)))?)?;
    Ok((!tissues.is_empty()).then_some(tissues))
}

/// Asks the GTEx portal for the expression of a gene.
pub fn ask(gene: &Gene) -> Result<Option<Vec<Tissue>>, String> {
    ask_at(API, gene)
}

#[cfg(test)]
mod tests {
    use genie_core::gene::Gene;

    use super::{amount, ask, ask_at, gene_answer, gene_path, median_answer, median_path};
    use crate::server::serve;

    const GENE: &str = r#"{"data":[{"chromosome":"chr17","dataSource":"HAVANA","end":43125483,
        "entrezGeneId":672,"gencodeId":"ENSG00000012048.23","gencodeVersion":"v39",
        "geneSymbol":"BRCA1","geneSymbolUpper":"BRCA1","geneType":"protein coding",
        "genomeBuild":"GRCh38/hg38","start":43044295,"strand":"-","tss":43125483}],
        "paging_info":{"numberOfPages":1,"page":0,"maxItemsPerPage":250,"totalNumberOfItems":1}}"#;
    const MEDIANS: &str = r#"{"data":[
        {"median":1.44629,"tissueSiteDetailId":"Adipose_Subcutaneous","ontologyId":"UBERON:0002190",
         "datasetId":"gtex_v10","gencodeId":"ENSG00000012048.23","geneSymbol":"BRCA1","unit":"TPM"},
        {"median":20.9346,"tissueSiteDetailId":"Cells_EBV-transformed_lymphocytes"},
        {"median":10.5579,"tissueSiteDetailId":"Testis"},
        {"median":0.421023,"tissueSiteDetailId":"Brain_New_part_B12"}]}"#;

    fn symbol(name: &str) -> Gene {
        Gene::Symbol(name.to_owned())
    }

    /// The real GTEx portal, asked for a gene by its ID and for a gene that it does not have.
    #[test]
    #[ignore = "asks the real GTEx portal"]
    fn real_gtex_answers() {
        let found = ask(&Gene::Id("ENSG00000012048".to_owned()))
            .unwrap()
            .unwrap();
        println!("{found:?}");
        assert_eq!(found.len(), 54);
        assert!(found[0].median > 10.0);
        assert_eq!(ask(&symbol("NOGENE1")), Ok(None));
    }

    #[test]
    fn questions_name_the_gene_and_the_release() {
        assert_eq!(
            gene_path(&symbol("HLA-A")),
            "/reference/gene?geneId=HLA-A&gencodeVersion=v39&genomeBuild=GRCh38%2Fhg38"
        );
        assert_eq!(
            gene_path(&Gene::Id("ENSG00000012048".to_owned())),
            "/reference/gene?geneId=ENSG00000012048&gencodeVersion=v39&genomeBuild=GRCh38%2Fhg38"
        );
        assert_eq!(
            median_path("ENSG00000012048.23"),
            "/expression/medianGeneExpression?gencodeId=ENSG00000012048.23&datasetId=gtex_v10"
        );
    }

    #[test]
    fn the_first_answer_gives_the_gencode_id() {
        let found = gene_answer(GENE, &symbol("BRCA1"));
        assert_eq!(found, Ok(Some("ENSG00000012048.23".to_owned())));
        let two = r#"{"data":[{"gencodeId":"ENSG1.1","geneSymbol":"BRCA1P1"},
            {"gencodeId":"ENSG2.1","geneSymbol":"BRCA1"}]}"#;
        let found = gene_answer(two, &symbol("brca1"));
        assert_eq!(
            found,
            Ok(Some("ENSG2.1".to_owned())),
            "the gene of the name"
        );
        assert_eq!(gene_answer(r#"{"data":[]}"#, &symbol("BRCA1")), Ok(None));
        assert!(gene_answer("<html>", &symbol("BRCA1")).is_err());
        assert!(
            gene_answer(r#"{"data":[{"gencodeId":"a&b"}]}"#, &symbol("BRCA1")).is_err(),
            "an ID goes in the next address, so it must be an ID"
        );
    }

    #[test]
    fn the_second_answer_gives_the_tissues_from_high_to_low() {
        let found = median_answer(MEDIANS).unwrap();
        let shown: Vec<(&str, String)> = found
            .iter()
            .map(|tissue| (tissue.name.as_str(), amount(tissue.median)))
            .collect();
        assert_eq!(
            shown,
            [
                ("Lymphocytes (EBV)", "20.9".to_owned()),
                ("Testis", "10.6".to_owned()),
                ("Adipose, subcutaneous", "1.4".to_owned()),
                ("Brain New part B12", "0.42".to_owned()),
            ]
        );
        assert!(median_answer(r#"{"detail":"wrong"}"#).is_err());
    }

    #[test]
    fn amounts_keep_the_digits_that_matter() {
        let shown: Vec<String> = [
            0.0, 0.078_965, 0.903_838, 1.0, 99.96, 347.055, 12_345.6, 0.001,
        ]
        .into_iter()
        .map(amount)
        .collect();
        assert_eq!(
            shown,
            ["0", "0.08", "0.90", "1.0", "100", "347", "12,346", "0.00"]
        );
    }

    #[test]
    fn the_portal_answers_two_questions_for_a_gene() {
        let gene = symbol("BRCA1");
        let file = |path: &str, text: &str| (format!("/api{path}"), text.as_bytes().to_vec());
        let server = serve(vec![
            file("/reference/gene", GENE),
            file("/expression/medianGeneExpression", MEDIANS),
        ]);
        let found = ask_at(&server.url("/api"), &gene).unwrap().unwrap();
        assert_eq!(found.len(), 4);
        assert_eq!(server.requests(), 2);
    }
}
