//! The names of variants as people type them. A name is a number of dbSNP, such as `rs6265`, or a
//! name of the Human Genome Variation Society (HGVS), such as `NM_000546.6:c.215C>G`. The search
//! uses the place in an HGVS name and leaves out the change after it.

use crate::effect::{Exonic, coding_position, protein_blocks};
use crate::{Feature, Region};

/// A place of a c. name, as an exon base and the bases from it into an intron.
type Coding = (Exonic, i64);

/// The first and the last place of a name.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Places {
    Coding(Coding, Coding),
    Genomic(u64, u64),
    Protein(u64, u64),
}

/// An HGVS name.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Hgvs {
    /// The name of the sequence that has the places, such as a transcript or a contig.
    pub reference: String,
    places: Places,
}

impl Hgvs {
    /// Reads a name with a c., p., g. or m. part. Nothing for another text.
    pub fn parse(text: &str) -> Option<Self> {
        let (reference, name) = text.trim().split_once(':')?;
        // A name can give the gene too, as in NM_000546.6(TP53):c.215C>G.
        let reference = reference.split('(').next()?.trim();
        if reference.is_empty() {
            return None;
        }
        let (kind, name) = name.trim().split_once('.')?;
        let places = match kind {
            "c" => {
                let (first, last) = range(name, coding)?;
                Places::Coding(first, last)
            }
            "g" | "m" => {
                let (first, last) = range(name, number)?;
                Places::Genomic(first, last)
            }
            "p" => {
                let (first, last) = range(name.trim_start_matches('('), amino)?;
                Places::Protein(first, last)
            }
            _ => return None,
        };
        Some(Self {
            reference: reference.to_owned(),
            places,
        })
    }

    /// The region of a c. or p. name on a transcript. Nothing when the transcript does not have
    /// the places.
    pub fn on(&self, transcript: &Feature) -> Option<Region> {
        match self.places {
            Places::Coding(first, last) => {
                let place = |(base, offset)| coding_position(transcript, base, offset);
                let (first, last) = (place(first)?, place(last)?);
                let end = first.max(last).checked_add(1)?;
                Some(Region::between(first.min(last), end))
            }
            Places::Protein(first, last) => {
                let blocks = protein_blocks(transcript, (first, last))?;
                Some(Region::between(
                    blocks.first()?.start(),
                    blocks.last()?.end(),
                ))
            }
            Places::Genomic(..) => None,
        }
    }

    /// The region of a g. or m. name on its contig.
    pub fn genomic(&self) -> Option<Region> {
        match self.places {
            Places::Genomic(first, last) if first <= last => Some(Region::between(first - 1, last)),
            _ => None,
        }
    }
}

/// The number of dbSNP in a text, in the form `rs6265`. Nothing for another text.
pub fn rs(text: &str) -> Option<String> {
    let text = text.trim();
    let digits = text
        .strip_prefix("rs")
        .or_else(|| text.strip_prefix("RS"))?;
    let (_, rest) = number(digits)?;
    rest.is_empty().then(|| format!("rs{digits}"))
}

/// The first and the last place at the start of a text, with the change after them. One place is
/// the first and the last.
fn range<T: Copy>(text: &str, read: fn(&str) -> Option<(T, &str)>) -> Option<(T, T)> {
    let (first, rest) = read(text)?;
    let (last, rest) = match rest.strip_prefix('_') {
        Some(rest) => read(rest)?,
        None => (first, rest),
    };
    let change = rest.chars().next();
    change
        .is_none_or(|sign| sign.is_ascii_alphabetic() || "=[*?)".contains(sign))
        .then_some((first, last))
}

/// The number of 1 or more at the start of a text, and the text after it.
fn number(text: &str) -> Option<(u64, &str)> {
    let end = text
        .find(|sign: char| !sign.is_ascii_digit())
        .unwrap_or(text.len());
    let (digits, rest) = text.split_at(end);
    let number = digits.parse::<u64>().ok().filter(|number| *number > 0)?;
    Some((number, rest))
}

/// The place of a c. name at the start of a text, for example `215`, `-14`, `*32` or `88+2`.
fn coding(text: &str) -> Option<(Coding, &str)> {
    let (base, rest) = if let Some(text) = text.strip_prefix('-') {
        let (count, rest) = number(text)?;
        (Exonic::Before(count), rest)
    } else if let Some(text) = text.strip_prefix('*') {
        let (count, rest) = number(text)?;
        (Exonic::After(count), rest)
    } else {
        let (count, rest) = number(text)?;
        (Exonic::Coding(count), rest)
    };
    if let Some(text) = rest.strip_prefix('+') {
        let (offset, rest) = number(text)?;
        return Some(((base, i64::try_from(offset).ok()?), rest));
    }
    if let Some(text) = rest.strip_prefix('-') {
        let (offset, rest) = number(text)?;
        return Some(((base, -i64::try_from(offset).ok()?), rest));
    }
    Some(((base, 0), rest))
}

/// The number of an amino acid after its letters, for example 72 in `Pro72Arg` and in `P72R`.
fn amino(text: &str) -> Option<(u64, &str)> {
    let digits = text.trim_start_matches(|sign: char| sign.is_ascii_alphabetic());
    if digits.len() == text.len() {
        return None;
    }
    number(digits)
}

#[cfg(test)]
mod tests {
    use super::{Hgvs, rs};
    use crate::{Feature, Region, Strand};

    /// A transcript with exons at 100-130 and 200-260 and a coding part from 112 to 230.
    fn transcript(strand: Strand) -> Feature {
        Feature::new("NM_1.2", Region::between(100, 260), strand)
            .with_blocks(vec![Region::between(100, 130), Region::between(200, 260)])
            .with_coding(Some(Region::between(112, 230)))
    }

    fn on(name: &str, strand: Strand) -> Option<(u64, u64)> {
        let region = Hgvs::parse(&format!("NM_1.2:{name}"))?.on(&transcript(strand))?;
        Some((region.start(), region.end()))
    }

    #[test]
    fn coding_names_give_their_place_on_a_transcript() {
        let forward = |name| on(name, Strand::Forward);
        assert_eq!(forward("c.1A>G"), Some((112, 113)));
        assert_eq!(forward("c.18del"), Some((129, 130)));
        assert_eq!(forward("c.19"), Some((200, 201)));
        assert_eq!(forward("c.48="), Some((229, 230)));
        assert_eq!(forward("c.-12G>T"), Some((100, 101)));
        assert_eq!(forward("c.*30dup"), Some((259, 260)));
        assert_eq!(forward("c.18+2T>C"), Some((131, 132)));
        assert_eq!(forward("c.19-1G>A"), Some((199, 200)));
        assert_eq!(forward("c.17_20delinsA"), Some((128, 202)));
        let reverse = |name| on(name, Strand::Reverse);
        assert_eq!(reverse("c.1A>G"), Some((229, 230)));
        assert_eq!(reverse("c.30+1G>A"), Some((199, 200)));
        assert_eq!(reverse("c.31-1G>A"), Some((130, 131)));
        assert_eq!(reverse("c.*12A>T"), Some((100, 101)));
        assert_eq!(reverse("c.1_3del"), Some((227, 230)));
    }

    /// An intron name counts from the last or the first base of an exon, and it stays in the
    /// intron.
    #[test]
    fn places_that_a_transcript_does_not_have_give_nothing() {
        for name in [
            "c.49A>G",
            "c.-13A>G",
            "c.*31A>G",
            "c.17+1G>A",
            "c.18+71G>A",
            "c.19-71G>A",
            "c.-12-1G>A",
            "c.*30+1G>A",
            "p.Lys17Glu",
        ] {
            assert_eq!(on(name, Strand::Forward), None, "{name}");
        }
        let plain = Feature::new("NM_1.2", Region::between(100, 260), Strand::Forward);
        let name = Hgvs::parse("NM_1.2:c.1A>G").unwrap();
        assert_eq!(name.on(&plain), None);
    }

    #[test]
    fn protein_names_give_the_bases_of_their_amino_acids() {
        let forward = |name| on(name, Strand::Forward);
        assert_eq!(forward("p.Pro2Arg"), Some((115, 118)));
        assert_eq!(forward("p.P2R"), Some((115, 118)));
        assert_eq!(forward("p.(Pro2Arg)"), Some((115, 118)));
        assert_eq!(forward("p.Arg2*"), Some((115, 118)));
        assert_eq!(forward("p.Lys1_Val2del"), Some((112, 118)));
        assert_eq!(on("p.Met1?", Strand::Reverse), Some((227, 230)));
    }

    #[test]
    fn genomic_names_give_their_place_on_a_contig() {
        let region = |name: &str| Hgvs::parse(name).and_then(|name| name.genomic());
        assert_eq!(
            region("NC_000017.11:g.7676154G>C"),
            Some(Region::between(7_676_153, 7_676_154))
        );
        assert_eq!(region("chrM:m.3_5del"), Some(Region::between(2, 5)));
        assert_eq!(region("chr1:g.5_3del"), None);
        assert_eq!(region("NM_1.2:c.5A>G"), None);
        let genomic = Hgvs::parse("chr1:g.115A>G").unwrap();
        assert_eq!(genomic.on(&transcript(Strand::Forward)), None);
    }

    #[test]
    fn names_keep_their_reference_without_the_gene() {
        let reference = |name| Hgvs::parse(name).map(|name| name.reference);
        assert_eq!(
            reference(" NM_000546.6(TP53):c.215C>G ").as_deref(),
            Some("NM_000546.6")
        );
        assert_eq!(reference("TP53:p.Pro72Arg").as_deref(), Some("TP53"));
        for other in [
            "TP53",
            "chr17:7,676,154",
            "chr17:100-200",
            ":c.215C>G",
            "TP53:c.",
            "TP53:c.0A>G",
            "TP53:c.215/7",
            "TP53:c.215+",
            "TP53:c.1_",
            "TP53:p.72",
            "TP53:n.5A>G",
        ] {
            assert_eq!(reference(other), None, "{other}");
        }
    }

    #[test]
    fn numbers_of_dbsnp_have_digits_after_rs() {
        assert_eq!(rs(" rs6265 ").as_deref(), Some("rs6265"));
        assert_eq!(rs("RS6265").as_deref(), Some("rs6265"));
        for other in ["rs", "rs0", "rs12a", "6265", "RSPO1", "ss6265"] {
            assert_eq!(rs(other), None, "{other}");
        }
    }
}
