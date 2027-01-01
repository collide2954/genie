//! The places of a variant by its name, from the Variant Recoder of Ensembl. It knows the numbers
//! of dbSNP and the names of the Human Genome Variation Society (HGVS) for the human genome.

use std::time::Duration;

use genie_core::Region;

use crate::http::{self, Url};
use crate::json::{self, Json};
use crate::pace::Pace;

/// The path of the Variant Recoder in the API of Ensembl.
const RECODER: &str = "/variant_recoder/human";
/// The longest wait for an answer. Ensembl can take about half a minute for one name.
const WAIT: Duration = Duration::from_secs(90);
/// The questions to Ensembl, at most 20 in a minute.
static PACE: Pace = Pace::new(20);

/// The bases of a variant on a sequence. The name of the sequence is the one of Ensembl, for
/// example `11` or `LRG_321`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Site {
    pub contig: String,
    pub region: Region,
}

/// The address of the API of Ensembl with the places on a genome. Nothing for a genome that is not
/// hg38 or hg19.
pub fn api(genome: &str) -> Option<&'static str> {
    match genome {
        "hg38" => Some("https://rest.ensembl.org"),
        "hg19" => Some("https://grch37.rest.ensembl.org"),
        _ => None,
    }
}

/// The question about a name, as the body that genie posts.
pub fn question(name: &str) -> String {
    let mut body = "{\"ids\":[".to_owned();
    json::quoted(&mut body, name);
    body.push_str("],\"fields\":\"vcf_string\",\"vcf_string\":1}");
    body
}

/// The places in an answer with its status. Each place comes one time, in the order of the
/// answer. Ensembl explains why it does not know a name, and that text is the error.
pub fn answer(status: u16, text: &str) -> Result<Vec<Site>, String> {
    let parsed = json::parse(text);
    if status != 200 {
        let reason = parsed.ok().and_then(|answer| answer.get("error")?.text());
        return Err(reason.map_or_else(
            || format!("Ensembl answered {status}."),
            |reason| format!("Ensembl: {}.", reason.trim_end_matches('.')),
        ));
    }
    let answer = parsed?;
    let variants = answer
        .list()
        .ok_or_else(|| "The answer of Ensembl is not valid.".to_owned())?;
    let mut sites: Vec<Site> = Vec::new();
    for variant in variants {
        let Json::Object(alleles) = variant else {
            continue;
        };
        // A variant has a record for each of its alleles. The warnings next to them are a list.
        let texts = alleles
            .iter()
            .filter_map(|(_, allele)| allele.get("vcf_string")?.list())
            .flatten();
        for site in texts.filter_map(|text| site(&text.text()?)) {
            if !sites.contains(&site) {
                sites.push(site);
            }
        }
    }
    Ok(sites)
}

/// The place in a text with a contig, a position, the reference bases and the other bases, for
/// example `11-27658369-C-T`. The contig can have a hyphen in its name.
fn site(text: &str) -> Option<Site> {
    let mut parts = text.rsplitn(4, '-').skip(1);
    let (reference, position, contig) = (parts.next()?, parts.next()?, parts.next()?);
    let start = position.parse::<u64>().ok()?.checked_sub(1)?;
    let length = u64::try_from(reference.len()).ok()?.max(1);
    let region = Region::new(start, start.checked_add(length)?)?;
    (!contig.is_empty()).then(|| Site {
        contig: contig.to_owned(),
        region,
    })
}

/// Asks the API at an address for the places of a name.
pub fn ask_at(api: &str, name: &str) -> Result<Vec<Site>, String> {
    PACE.wait();
    let body = question(name);
    let (status, bytes) = Url::parse(&format!("{api}{RECODER}"))
        .and_then(|url| http::question(&url, "application/json", body.as_bytes(), WAIT))
        .map_err(|error| error.to_string())?;
    answer(status, &String::from_utf8_lossy(&bytes))
}

#[cfg(test)]
mod tests {
    use genie_core::Region;

    use super::{Site, answer, api, ask_at, question};
    use crate::server::serve;

    /// An answer in the form of Ensembl, with two alleles at one place, a sequence that is not a
    /// chromosome, and a warning.
    const VARIANT: &str = r#"[{"warnings":["Possible invalid use of a gene name"],
        "T":{"input":"rs1","vcf_string":["11-1000-C-T","LRG_9-55-C-T"]},
        "G":{"input":"rs1","vcf_string":["11-1000-C-G"]}}]"#;

    fn site(contig: &str, start: u64, end: u64) -> Site {
        Site {
            contig: contig.to_owned(),
            region: Region::between(start, end),
        }
    }

    #[test]
    fn answers_give_each_place_one_time() {
        assert_eq!(
            answer(200, VARIANT),
            Ok(vec![site("11", 999, 1000), site("LRG_9", 54, 55)])
        );
        assert_eq!(answer(200, "[]"), Ok(Vec::new()));
    }

    #[test]
    fn deletions_have_all_their_reference_bases() {
        let text = r#"[{"-":{"vcf_string":["HLA-A-7-CAG-C","1-0-A-C","1-x-A-C","9"]}}]"#;
        assert_eq!(answer(200, text), Ok(vec![site("HLA-A", 6, 9)]));
    }

    #[test]
    fn refused_names_say_why() {
        let text = r#"{"error":"No variant found with ID 'rs9'"}"#;
        let error = answer(400, text).unwrap_err();
        assert_eq!(error, "Ensembl: No variant found with ID 'rs9'.");
        let error = answer(503, "<html>busy</html>").unwrap_err();
        assert_eq!(error, "Ensembl answered 503.");
        assert!(answer(200, "{}").is_err());
        assert!(answer(200, "<html>").is_err());
    }

    #[test]
    fn questions_hold_the_name_as_json_text() {
        assert_eq!(
            question("NM_1.2:c.5C>G\"\\"),
            r#"{"ids":["NM_1.2:c.5C>G\"\\"],"fields":"vcf_string","vcf_string":1}"#
        );
    }

    #[test]
    fn human_genomes_have_an_address() {
        assert_eq!(api("hg38"), Some("https://rest.ensembl.org"));
        assert_eq!(api("hg19"), Some("https://grch37.rest.ensembl.org"));
        assert_eq!(api("mm39"), None);
    }

    #[test]
    fn a_server_answers_a_question_about_a_name() {
        let path = "/api/variant_recoder/human".to_owned();
        let server = serve(vec![(path, VARIANT.as_bytes().to_vec())]);
        let sites = ask_at(&server.url("/api"), "rs1").unwrap();
        assert_eq!(sites.len(), 2);
        assert_eq!(server.requests(), 1);
        let error = ask_at(&server.url("/other"), "rs1").unwrap_err();
        assert_eq!(error, "Ensembl answered 404.");
    }
}
