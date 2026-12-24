//! What a variant does to a protein, and its place in the protein.

use crate::effect::Effect;

/// The kind of a change of a protein. The kinds go from the gravest to the lightest.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Kind {
    /// A new stop codon or a shift of the frame, which cut the protein short.
    Truncating,
    /// A change of the start codon or of the stop codon.
    Ends,
    /// A change at the edge of an exon.
    Splice,
    /// Amino acids that go in or out, without a shift of the frame.
    InFrame,
    Missense,
    Synonymous,
}

impl Kind {
    pub const ALL: [Self; 6] = [
        Self::Truncating,
        Self::Ends,
        Self::Splice,
        Self::InFrame,
        Self::Missense,
        Self::Synonymous,
    ];

    pub fn words(self) -> &'static str {
        match self {
            Self::Truncating => "truncating",
            Self::Ends => "start or stop",
            Self::Splice => "splice site",
            Self::InFrame => "in-frame",
            Self::Missense => "missense",
            Self::Synonymous => "synonymous",
        }
    }

    /// The kind of the change of an effect. A variant outside the coding sequence and the splice
    /// sites has none.
    pub fn of(effect: &Effect) -> Option<Self> {
        match effect.place {
            Some("splice site") => return Some(Self::Splice),
            Some("start or stop codon") => return Some(Self::Ends),
            Some(_) => return None,
            None => {}
        }
        let change = effect.protein.as_deref()?.strip_prefix("p.")?;
        let moves = ["del", "dup", "ins"];
        Some(match change {
            "?" => return None,
            _ if change.ends_with('=') => Self::Synonymous,
            _ if change == "Met1?" || change.starts_with("Ter") => Self::Ends,
            _ if change.ends_with("Ter") || change.ends_with("fs") => Self::Truncating,
            _ if moves.iter().any(|word| change.contains(word)) => Self::InFrame,
            _ => Self::Missense,
        })
    }
}

/// The amino acid of a change, from 1. It is the first number of the change.
pub fn place(change: &str) -> Option<u64> {
    let digits = change.trim_start_matches(|letter: char| !letter.is_ascii_digit());
    let end = digits.find(|letter: char| !letter.is_ascii_digit());
    digits[..end.unwrap_or(digits.len())].parse().ok()
}

/// A change with one letter for each amino acid, for example `R248W` for `p.Arg248Trp`.
pub fn short(change: &str) -> String {
    const NAMES: [(&str, char); 23] = [
        ("Ala", 'A'),
        ("Arg", 'R'),
        ("Asn", 'N'),
        ("Asp", 'D'),
        ("Cys", 'C'),
        ("Gln", 'Q'),
        ("Glu", 'E'),
        ("Gly", 'G'),
        ("His", 'H'),
        ("Ile", 'I'),
        ("Leu", 'L'),
        ("Lys", 'K'),
        ("Met", 'M'),
        ("Phe", 'F'),
        ("Pro", 'P'),
        ("Sec", 'U'),
        ("Ser", 'S'),
        ("Ter", '*'),
        ("Thr", 'T'),
        ("Trp", 'W'),
        ("Tyr", 'Y'),
        ("Val", 'V'),
        ("Xaa", 'X'),
    ];
    let mut left = change.strip_prefix("p.").unwrap_or(change);
    let mut found = String::with_capacity(left.len());
    while let Some(letter) = left.chars().next() {
        let name = NAMES.iter().find(|(name, _)| left.starts_with(name));
        let (written, length) = name.map_or((letter, letter.len_utf8()), |(name, one)| {
            (*one, name.len())
        });
        found.push(written);
        left = &left[length..];
    }
    found
}

#[cfg(test)]
mod tests {
    use super::{Kind, place, short};
    use crate::codon::Code;
    use crate::effect::{Effect, effect};
    use crate::{Feature, Region, Strand};

    fn effect_of(protein: Option<&str>, place: Option<&'static str>) -> Effect {
        Effect {
            coding: None,
            protein: protein.map(str::to_owned),
            place,
        }
    }

    #[test]
    fn changes_have_a_kind_a_place_and_a_short_name() {
        for (change, kind, at, name) in [
            ("p.Arg248Trp", Some(Kind::Missense), Some(248), "R248W"),
            ("p.Arg248=", Some(Kind::Synonymous), Some(248), "R248="),
            ("p.Arg196Ter", Some(Kind::Truncating), Some(196), "R196*"),
            ("p.Glu23fs", Some(Kind::Truncating), Some(23), "E23fs"),
            (
                "p.Glu746_Ala750del",
                Some(Kind::InFrame),
                Some(746),
                "E746_A750del",
            ),
            (
                "p.Ala767_Val769dup",
                Some(Kind::InFrame),
                Some(767),
                "A767_V769dup",
            ),
            (
                "p.Asp770_Asn771insGly",
                Some(Kind::InFrame),
                Some(770),
                "D770_N771insG",
            ),
            (
                "p.Arg3delinsGlyTer",
                Some(Kind::Truncating),
                Some(3),
                "R3delinsG*",
            ),
            ("p.Met1?", Some(Kind::Ends), Some(1), "M1?"),
            (
                "p.Ter394ArgextTer?",
                Some(Kind::Ends),
                Some(394),
                "*394Rext*?",
            ),
            ("p.Ter394=", Some(Kind::Synonymous), Some(394), "*394="),
            ("p.Sec498Arg", Some(Kind::Missense), Some(498), "U498R"),
            ("p.Xaa8Trp", Some(Kind::Missense), Some(8), "X8W"),
            ("p.?", None, None, "?"),
        ] {
            assert_eq!(Kind::of(&effect_of(Some(change), None)), kind, "{change}");
            assert_eq!(place(change), at, "{change}");
            assert_eq!(short(change), name);
        }
        assert_eq!(Kind::of(&effect_of(None, None)), None);
        assert_eq!(short("p.Méd1"), "Méd1");
    }

    /// The places of effects outside the coding sequence are the ones that [`effect`] gives.
    #[test]
    fn splice_sites_and_the_ends_have_a_kind_and_introns_have_none() {
        // The coding part is ATGGCAGCATAA with an intron after 6 bases.
        let genome = b"CCATGGCAGTAAAAAAAAAAAGGCATAACC";
        let transcript = Feature::new("T", Region::between(0, 30), Strand::Forward)
            .with_blocks(vec![Region::between(0, 8), Region::between(22, 30)])
            .with_coding(Some(Region::between(2, 28)));
        let mut bases =
            |region: Region| Some(genome[region.start() as usize..region.end() as usize].to_vec());
        let mut kind = |position: usize, reference: &str, alternate: &str| {
            assert_eq!(
                &genome[position..position + reference.len()],
                reference.as_bytes()
            );
            let change = (position as u64, reference.as_bytes(), alternate.as_bytes());
            Kind::of(&effect(&transcript, change, Code::Standard, &mut bases).unwrap())
        };
        assert_eq!(kind(8, "G", "A"), Some(Kind::Splice));
        assert_eq!(kind(14, "A", "C"), None, "an intron");
        assert_eq!(kind(0, "C", "A"), None, "the 5′ UTR");
        assert_eq!(kind(2, "A", "G"), Some(Kind::Ends));
        assert_eq!(kind(6, "C", "T"), Some(Kind::Missense));
        assert_eq!(kind(7, "A", "G"), Some(Kind::Synonymous));
    }

    #[test]
    fn the_gravest_kinds_come_first() {
        assert!(Kind::ALL.is_sorted());
        assert_eq!(Kind::ALL.map(Kind::words)[0], "truncating");
        assert_eq!(Kind::ALL.map(Kind::words)[5], "synonymous");
    }
}
