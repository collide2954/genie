//! The gene of a feature, by the name that web services with data about human genes need.

use crate::Feature;

/// The start of the Ensembl ID of a human gene, before its digits.
const ENSEMBL: &str = "ENSG";
const DIGITS: usize = 11;
/// The attributes of GFF3 and GTF files that give the symbol of a gene, the best first.
const SYMBOLS: [&str; 3] = ["gene_name", "gene", "gene_symbol"];
/// The starts of the IDs of the transcripts of Ensembl, NCBI and UCSC.
const TRANSCRIPTS: [&str; 6] = ["ENST", "NM_", "NR_", "XM_", "XR_", "uc0"];
/// The most characters of a symbol.
const LONGEST: usize = 20;

/// The gene of a feature.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum Gene {
    /// The Ensembl ID without its version, for example ENSG00000012048.
    Id(String),
    /// The symbol, for example BRCA1.
    Symbol(String),
}

impl Gene {
    /// The gene of a feature, or None when nothing tells that the feature is a gene or a
    /// transcript. An Ensembl gene ID in the names and the fields of the feature comes first,
    /// and a symbol in its fields second. Then the name counts when the feature has the ID of a
    /// transcript, or exons with a coding part that is shorter.
    pub fn of(feature: &Feature) -> Option<Self> {
        let texts = [
            feature.name(),
            feature.id().unwrap_or_default(),
            feature.extra(),
        ];
        let mut ids = texts.iter().flat_map(|text| ensembl(text));
        if let Some(id) = ids.next() {
            return ids
                .all(|other| other == id)
                .then(|| Self::Id(id.to_owned()));
        }
        let named = SYMBOLS.iter().find_map(|wanted| {
            feature
                .extra()
                .split('\t')
                .filter_map(|pair| pair.split_once('='))
                .find(|(key, value)| key == wanted && is_symbol(value))
                .map(|(_, value)| value)
        });
        let transcript = feature.id().is_some_and(is_transcript);
        let model = feature.has_blocks()
            && feature
                .coding()
                .is_some_and(|coding| coding != feature.span());
        named
            .or_else(|| {
                Some(feature.name()).filter(|name| (transcript || model) && is_symbol(name))
            })
            .map(|name| Self::Symbol(name.to_owned()))
    }

    /// The ID or the symbol.
    pub fn name(&self) -> &str {
        match self {
            Self::Id(name) | Self::Symbol(name) => name,
        }
    }
}

/// The Ensembl IDs of human genes in a text, without their versions.
fn ensembl(text: &str) -> impl Iterator<Item = &str> {
    text.match_indices(ENSEMBL).filter_map(|(at, _)| {
        let end = at + ENSEMBL.len() + DIGITS;
        let id = text.get(at..end)?;
        let digits = id.as_bytes()[ENSEMBL.len()..]
            .iter()
            .all(u8::is_ascii_digit);
        let joined = text[..at].ends_with(|before: char| before.is_ascii_alphanumeric())
            || text[end..].starts_with(|after: char| after.is_ascii_digit());
        (digits && !joined).then_some(id)
    })
}

fn is_transcript(name: &str) -> bool {
    TRANSCRIPTS.iter().any(|start| name.starts_with(start))
}

/// Whether a name can be the symbol of a gene. Symbols have letters, digits and a few signs.
fn is_symbol(name: &str) -> bool {
    let allowed = |byte: u8| byte.is_ascii_alphanumeric() || b"-._".contains(&byte);
    name.len() <= LONGEST
        && name.bytes().all(allowed)
        && name.bytes().any(|byte| byte.is_ascii_alphabetic())
        && !is_transcript(name)
}

#[cfg(test)]
mod tests {
    use super::Gene;
    use crate::{Feature, Region, Strand};

    fn id(name: &str) -> Gene {
        Gene::Id(name.to_owned())
    }

    fn symbol(name: &str) -> Gene {
        Gene::Symbol(name.to_owned())
    }

    fn feature(name: &str) -> Feature {
        Feature::new(name, Region::between(100, 900), Strand::Forward)
    }

    /// A transcript as a BED12 line gives it, with two exons and a coding part inside.
    fn model(name: &str) -> Feature {
        feature(name)
            .with_blocks(vec![Region::between(100, 300), Region::between(500, 900)])
            .with_coding(Some(Region::between(150, 700)))
    }

    #[test]
    fn an_ensembl_gene_id_tells_the_gene() {
        let gencode =
            "gene_id=ENSG00000012048.23\ttranscript_id=ENST00000357654.9\tgene_name=BRCA1";
        assert_eq!(
            Gene::of(&feature("BRCA1").with_extra(gencode)),
            Some(id("ENSG00000012048"))
        );
        let ensembl = "ID=transcript:ENST00000357654\tParent=gene:ENSG00000012048\tName=BRCA1-203";
        assert_eq!(
            Gene::of(&feature("BRCA1").with_extra(ensembl)),
            Some(id("ENSG00000012048"))
        );
        assert_eq!(
            Gene::of(&feature("ENSG00000002586.20_PAR_Y")),
            Some(id("ENSG00000002586"))
        );
        assert_eq!(
            Gene::of(&feature("BRCA1").with_extra("12\tENSG00000012048\tcoding")),
            Some(id("ENSG00000012048")),
            "a column of a bigBed file"
        );
    }

    #[test]
    fn ids_of_other_species_and_of_more_than_one_gene_tell_no_gene() {
        for extra in [
            "gene_id=ENSMUSG00000017146.13",
            "ENSG0000001204",
            "ENSG000000120481",
            "ENSG00000012048,ENSG00000141510",
        ] {
            assert_eq!(Gene::of(&feature("x").with_extra(extra)), None, "{extra}");
        }
        let twice = "ID=ENSG00000012048.23\tgene_id=ENSG00000012048.23";
        assert_eq!(
            Gene::of(&feature("x").with_extra(twice)),
            Some(id("ENSG00000012048")),
            "the same gene"
        );
    }

    #[test]
    fn the_symbol_of_an_annotation_tells_the_gene() {
        let refseq = "ID=rna-NM_007294.4\tParent=gene-BRCA1\tgene=BRCA1\ttranscript_id=NM_007294.4";
        assert_eq!(
            Gene::of(&feature("gene-BRCA1").with_extra(refseq)),
            Some(symbol("BRCA1"))
        );
        assert_eq!(
            Gene::of(&feature("x").with_extra("gene=LOC1\tgene_name=HLA-A")),
            Some(symbol("HLA-A")),
            "gene_name first"
        );
        assert_eq!(
            Gene::of(&feature("ENST00000357654.9").with_label("BRCA1")),
            Some(symbol("BRCA1")),
            "the label of a transcript"
        );
        assert_eq!(
            Gene::of(&feature("NR_001564.2").with_label("XIST")),
            Some(symbol("XIST"))
        );
    }

    #[test]
    fn a_gene_model_tells_its_gene_by_its_name() {
        assert_eq!(Gene::of(&model("C9orf72")), Some(symbol("C9orf72")));
        for name in [
            "ENST00000357654.9",
            "NM_007294.4",
            "uc002ict.4",
            "my gene",
            "",
            "17",
        ] {
            assert_eq!(Gene::of(&model(name)), None, "{name}");
        }
    }

    #[test]
    fn other_features_have_no_gene() {
        for name in ["AluY", "peak_12", "CTCF", "NM_007294.4(BRCA1):c.181T>G"] {
            assert_eq!(Gene::of(&feature(name)), None, "{name}");
        }
        let alignment = feature("read7")
            .with_blocks(vec![Region::between(100, 300), Region::between(500, 900)]);
        assert_eq!(Gene::of(&alignment), None, "blocks without a coding part");
        let summit = feature("CTCF").with_coding(Some(Region::between(400, 401)));
        assert_eq!(Gene::of(&summit), None, "a peak with its summit");
    }

    #[test]
    fn a_gene_has_a_name() {
        assert_eq!(Gene::Symbol("BRCA1".to_owned()).name(), "BRCA1");
        assert_eq!(
            Gene::Id("ENSG00000012048".to_owned()).name(),
            "ENSG00000012048"
        );
    }
}
