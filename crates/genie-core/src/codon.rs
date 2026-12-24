use vstd::prelude::*;

verus! {

/// The amino acids of the standard genetic code, in the order of the codons with T, C, A and G
/// at each base. The order is TTT, TTC, TTA, TTG, TCT and on to GGG. A stop codon is `*`.
pub const STANDARD: [u8; 64] = *b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";

/// The amino acids in the mitochondria of vertebrates, which is table 2 of NCBI.
pub const VERTEBRATE: [u8; 64] =
    *b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG";

/// The amino acids in the mitochondria of invertebrates, which is table 5 of NCBI.
pub const INVERTEBRATE: [u8; 64] =
    *b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG";

/// The amino acids in the mitochondria of yeast, which is table 3 of NCBI.
pub const YEAST: [u8; 64] = *b"FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG";

/// A genetic code. The genes of the nucleus use the standard one, and the genes of the
/// mitochondria use another one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Code {
    Standard,
    /// The mitochondria of vertebrates.
    Vertebrate,
    /// The mitochondria of invertebrates, such as flies and worms.
    Invertebrate,
    /// The mitochondria of yeast.
    Yeast,
}

/// The amino acids of a genetic code, in the order of the codons.
pub open spec fn spec_code(code: Code) -> [u8; 64] {
    match code {
        Code::Standard => STANDARD,
        Code::Vertebrate => VERTEBRATE,
        Code::Invertebrate => INVERTEBRATE,
        Code::Yeast => YEAST,
    }
}

/// The value of a base in the order T, C, A, G of the code, in upper or lower case.
pub open spec fn spec_value(base: u8) -> Option<int> {
    if base == b'T' || base == b't' {
        Some(0)
    } else if base == b'C' || base == b'c' {
        Some(1)
    } else if base == b'A' || base == b'a' {
        Some(2)
    } else if base == b'G' || base == b'g' {
        Some(3)
    } else {
        None
    }
}

/// The complement of a base, in the same case. A pairs with T and C with G. Other bytes stay.
pub open spec fn spec_complement(base: u8) -> u8 {
    if base == b'A' {
        b'T'
    } else if base == b'C' {
        b'G'
    } else if base == b'G' {
        b'C'
    } else if base == b'T' {
        b'A'
    } else if base == b'a' {
        b't'
    } else if base == b'c' {
        b'g'
    } else if base == b'g' {
        b'c'
    } else if base == b't' {
        b'a'
    } else {
        base
    }
}

pub fn complement(base: u8) -> (other: u8)
    ensures
        other == spec_complement(base),
        spec_complement(other) == base,
{
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'a' => b't',
        b'c' => b'g',
        b'g' => b'c',
        b't' => b'a',
        other => other,
    }
}

fn value(base: u8) -> (value: Option<usize>)
    ensures
        match spec_value(base) {
            Some(known) => value == Some(known as usize),
            None => value is None,
        },
{
    match base {
        b'T' | b't' => Some(0),
        b'C' | b'c' => Some(1),
        b'A' | b'a' => Some(2),
        b'G' | b'g' => Some(3),
        _ => None,
    }
}

/// The amino acid of a codon by a genetic code, or X when a base is not A, C, G or T.
pub fn translate(codon: [u8; 3], code: Code) -> (amino: u8)
    ensures
        match (spec_value(codon[0]), spec_value(codon[1]), spec_value(codon[2])) {
            (Some(first), Some(second), Some(third)) => amino == spec_code(code)[16 * first + 4
                * second + third],
            _ => amino == b'X',
        },
{
    let (Some(first), Some(second), Some(third)) = (
        value(codon[0]),
        value(codon[1]),
        value(codon[2]),
    ) else {
        return b'X';
    };
    let place = 16 * first + 4 * second + third;
    match code {
        Code::Standard => STANDARD[place],
        Code::Vertebrate => VERTEBRATE[place],
        Code::Invertebrate => INVERTEBRATE[place],
        Code::Yeast => YEAST[place],
    }
}

} // verus!

/// The names that files use for the mitochondrial chromosome, in lower case and without `chr`.
const MITOCHONDRIA: [&str; 6] = [
    "m",
    "mt",
    "mito",
    "mtdna",
    "mitochondrion",
    "mitochondrion_genome",
];

impl Code {
    /// The code of the genes on a contig. The mitochondrial chromosome has the code
    /// `mitochondria`, and each other contig the standard one.
    #[must_use]
    pub fn of(contig: &str, mitochondria: Self) -> Self {
        let name = contig.to_ascii_lowercase();
        let name = name.strip_prefix("chr").unwrap_or(&name);
        if MITOCHONDRIA.contains(&name) {
            mitochondria
        } else {
            Self::Standard
        }
    }

    /// Whether a protein can start at a codon. In mitochondria it can start at ATA, ATC, ATT and
    /// GTG too, and the first amino acid is methionine there.
    #[must_use]
    pub fn starts(self, codon: [u8; 3]) -> bool {
        let [first, second, third] = codon.map(|base| base.to_ascii_uppercase());
        match self {
            Self::Standard => [first, second, third] == *b"ATG",
            _ => {
                [first, second] == *b"AT" && b"ACGT".contains(&third)
                    || [first, second, third] == *b"GTG"
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Code, complement, translate};

    #[test]
    fn complements_bases_and_keeps_case() {
        let bases: Vec<u8> = b"ACGTNacgtn-"
            .iter()
            .map(|&base| complement(base))
            .collect();
        assert_eq!(bases, b"TGCANtgcan-");
    }

    #[test]
    fn translates_with_the_standard_code() {
        let protein: Vec<u8> = [
            b"ATG", b"TTT", b"TGG", b"GGC", b"TAA", b"TAG", b"TGA", b"CGA", b"AAG", b"GAT",
        ]
        .iter()
        .map(|codon| translate(**codon, Code::Standard))
        .collect();
        assert_eq!(protein, b"MFWG***RKD");
    }

    /// The codons that the codes of the mitochondria read in another way than the standard code.
    /// All codes read the last two in the same way.
    #[test]
    fn mitochondria_have_their_own_codes() {
        let codons = [
            b"TGA", b"ATA", b"AGA", b"AGG", b"CTT", b"CTC", b"CTA", b"CTG", b"TAA", b"CGA",
        ];
        for (code, wanted) in [
            (Code::Standard, b"*IRRLLLL*R"),
            (Code::Vertebrate, b"WM**LLLL*R"),
            (Code::Invertebrate, b"WMSSLLLL*R"),
            (Code::Yeast, b"WMRRTTTT*R"),
        ] {
            let read = codons.map(|codon| translate(*codon, code));
            assert_eq!(read, *wanted, "{code:?}");
        }
        for contig in [
            "chrM",
            "MT",
            "chrMT",
            "M",
            "Mito",
            "MtDNA",
            "mitochondrion_genome",
        ] {
            assert_eq!(Code::of(contig, Code::Yeast), Code::Yeast, "{contig}");
        }
        assert_eq!(Code::of("chr1", Code::Yeast), Code::Standard);
        assert_eq!(Code::of("chrMu", Code::Yeast), Code::Standard);
        let starts = |code: Code| {
            let codons = [
                b"ATG", b"ATA", b"ATC", b"att", b"GTG", b"ATN", b"GTA", b"CTG",
            ];
            codons.map(|codon| code.starts(*codon))
        };
        let standard = [true, false, false, false, false, false, false, false];
        assert_eq!(starts(Code::Standard), standard);
        let more = [true, true, true, true, true, false, false, false];
        assert_eq!(starts(Code::Vertebrate), more);
    }

    #[test]
    fn translation_ignores_case_and_marks_unknown_codons() {
        assert_eq!(translate(*b"atg", Code::Standard), b'M');
        assert_eq!(translate(*b"ANG", Code::Standard), b'X');
    }
}
