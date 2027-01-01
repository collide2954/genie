//! The type, the length and the ends of the structural variants in VCF records.

use genie_core::Region;
use genie_core::variant::{Structure, Sv, Variant};

/// The structure of a record that is a structural variant. Such a record has SVTYPE, a symbolic
/// allele such as `<DEL>`, or a breakend such as `G]17:198982]`.
pub fn structure(reference: &str, alternate: &str, info: &str, span: Region) -> Option<Structure> {
    let value = |key: &str| {
        info.split(';')
            .find_map(|entry| entry.strip_prefix(key)?.strip_prefix('='))
    };
    let symbol = alternate
        .strip_prefix('<')
        .and_then(|rest| rest.strip_suffix('>'));
    if symbol.is_some_and(is_repeat) {
        return None;
    }
    let kind = value("SVTYPE")
        .and_then(kind_of)
        .or_else(|| symbol.and_then(kind_of))
        .or_else(|| alternate.contains(['[', ']']).then_some(Sv::Breakend))?;
    // The other end of a breakend is POS2 or END2 as callers write them. It is END when END is not
    // the place of the record itself, as in a breakend of one side only.
    let place = |key: &str| value(key)?.parse::<u64>().ok()?.checked_sub(1);
    let mate = (kind == Sv::Breakend)
        .then(|| {
            mate(alternate).or_else(|| {
                let position = place("POS2")
                    .or_else(|| place("END2"))
                    .or_else(|| place("END").filter(|position| !span.contains(*position)))?;
                Some((value("CHR2")?.to_owned(), position))
            })
        })
        .flatten();
    let length = value("SVLEN")
        .and_then(|text| text.split(',').next()?.trim().parse::<i64>().ok())
        .map(i64::unsigned_abs)
        .or_else(|| match kind {
            Sv::Insertion if symbol.is_some() => inserted(info),
            _ if symbol.is_some() => span.len().checked_sub(1),
            Sv::Insertion | Sv::Deletion => {
                Some((alternate.len() as u64).abs_diff(reference.len() as u64))
            }
            _ => Some(span.len()),
        })
        .filter(|length| *length > 0 && kind != Sv::Breakend);
    Some(Structure {
        kind,
        length,
        mate,
        around: [value("CIPOS"), value("CIEND")].map(|text| text.and_then(interval)),
        precise: !info.split(';').any(|entry| entry == "IMPRECISE"),
    })
}

/// The length of an insertion without SVLEN, from the fields of Manta, nanomonsv and DELLY.
fn inserted(info: &str) -> Option<u64> {
    let mut entries = info.split(';').filter_map(|entry| entry.split_once('='));
    entries.find_map(|(key, value)| match key {
        "SVINSLEN" | "INSLEN" => value.parse().ok(),
        "SVINSSEQ" => Some(value.len() as u64),
        _ => None,
    })
}

/// Whether a symbolic allele is a number of copies of the unit of a repeat, as `STR18`.
fn is_repeat(symbol: &str) -> bool {
    let copies = symbol.strip_prefix("STR").unwrap_or_default();
    !copies.is_empty() && copies.bytes().all(|byte| byte.is_ascii_digit())
}

/// The INFO entries that give the structure and the end of a variant again.
pub fn entries(variant: &Variant) -> Vec<String> {
    let Some(structure) = &variant.structure else {
        return Vec::new();
    };
    let kind = match structure.kind {
        Sv::Deletion => "DEL",
        Sv::Duplication => "DUP",
        Sv::Inversion => "INV",
        Sv::Insertion => "INS",
        Sv::CopyNumber => "CNV",
        Sv::Breakend => "BND",
        Sv::Complex => "CPX",
    };
    let mut entries = vec![format!("SVTYPE={kind}")];
    entries.extend(structure.length.map(|length| format!("SVLEN={length}")));
    if structure.kind != Sv::Breakend {
        entries.push(format!("END={}", variant.span.end()));
    }
    // An allele with brackets has its other end in it.
    let mut alternates = variant.alternates.iter();
    let inside = alternates.any(|alternate| alternate.contains(['[', ']']));
    if let Some((contig, position)) = structure.mate.as_ref().filter(|_| !inside) {
        entries.push(format!("CHR2={contig}"));
        entries.push(format!("POS2={}", position + 1));
    }
    for (key, around) in ["CIPOS", "CIEND"].into_iter().zip(&structure.around) {
        entries.extend(around.map(|(low, high)| format!("{key}={low},{high}")));
    }
    if !structure.precise {
        entries.push("IMPRECISE".to_owned());
    }
    entries
}

/// Whether a record is a breakend, which is one base that joins another place of the genome. Its
/// END, if any, is a place on the other side and not the end of the record.
pub fn is_breakend(alternate: &str, info: &str) -> bool {
    let svtype = info
        .split(';')
        .find_map(|entry| entry.strip_prefix("SVTYPE="));
    let symbol = alternate
        .strip_prefix('<')
        .and_then(|rest| rest.strip_suffix('>'));
    alternate.contains(['[', ']'])
        || svtype
            .or(symbol)
            .is_some_and(|text| kind_of(text) == Some(Sv::Breakend))
}

fn kind_of(text: &str) -> Option<Sv> {
    let text = text.to_ascii_uppercase();
    let main = text.split(':').next().unwrap_or_default();
    let copies = main
        .strip_prefix("CN")
        .is_some_and(|count| !count.is_empty() && count.bytes().all(|byte| byte.is_ascii_digit()));
    Some(match main {
        "DEL" => Sv::Deletion,
        "DUP" => Sv::Duplication,
        "INV" => Sv::Inversion,
        "INS" => Sv::Insertion,
        "CNV" => Sv::CopyNumber,
        "BND" | "TRA" | "CTX" => Sv::Breakend,
        "CPX" => Sv::Complex,
        _ if copies => Sv::CopyNumber,
        _ => return None,
    })
}

/// The contig and the position (from 0) of the other end of a breakend, from its alternate
/// allele, as in `G]17:198982]` or `[chr2:321682[T`.
fn mate(alternate: &str) -> Option<(String, u64)> {
    let start = alternate.find(['[', ']'])?;
    let bracket = char::from(alternate.as_bytes()[start]);
    let rest = &alternate[start + 1..];
    let end = rest.find(bracket)?;
    let (contig, position) = rest[..end].rsplit_once(':')?;
    let contig = contig.trim_start_matches('<').trim_end_matches('>');
    let position: u64 = position.parse().ok()?;
    Some((contig.to_owned(), position.checked_sub(1)?))
}

fn interval(text: &str) -> Option<(i64, i64)> {
    let (low, high) = text.split_once(',')?;
    Some((low.trim().parse().ok()?, high.trim().parse().ok()?))
}

#[cfg(test)]
mod tests {
    use genie_core::Region;
    use genie_core::variant::{Structure, Sv};

    use super::{is_breakend, structure};

    fn sv(reference: &str, alternate: &str, info: &str, span: (u64, u64)) -> Option<Structure> {
        structure(reference, alternate, info, Region::between(span.0, span.1))
    }

    #[test]
    fn deletions_give_their_length_and_their_uncertain_ends() {
        let info = "PRECISE;SVTYPE=DEL;SVLEN=-490;END=500;SUPPORT=12;CIPOS=-5,5;CIEND=-10,12";
        assert_eq!(
            sv("N", "<DEL>", info, (9, 500)),
            Some(Structure {
                kind: Sv::Deletion,
                length: Some(490),
                mate: None,
                around: [Some((-5, 5)), Some((-10, 12))],
                precise: true,
            })
        );
        let tandem = sv(
            "A",
            "<DUP:TANDEM>",
            "SVTYPE=DUP;END=2000;IMPRECISE",
            (999, 2000),
        );
        let tandem = tandem.unwrap();
        assert_eq!(
            (tandem.kind, tandem.length, tandem.precise),
            (Sv::Duplication, Some(1000), false)
        );
        let inversion = sv("A", "<INV>", "END=300", (99, 300)).unwrap();
        assert_eq!(
            (inversion.kind, inversion.length),
            (Sv::Inversion, Some(200))
        );
        assert_eq!(inversion.around, [None, None]);
    }

    #[test]
    fn insertions_and_deletions_with_bases_count_their_bases() {
        let inserted = format!("A{}", "C".repeat(312));
        let pbsv = sv("A", &inserted, "SVTYPE=INS;SVLEN=312", (9, 10)).unwrap();
        assert_eq!((pbsv.kind, pbsv.length), (Sv::Insertion, Some(312)));
        let bare = sv("A", &inserted, "SVTYPE=INS", (9, 10)).unwrap();
        assert_eq!(bare.length, Some(312));
        let removed = sv(&"G".repeat(61), "G", "SVTYPE=DEL", (9, 70)).unwrap();
        assert_eq!((removed.kind, removed.length), (Sv::Deletion, Some(60)));
        let mobile = sv("T", "<INS:ME:ALU>", "SVLEN=281", (4, 5)).unwrap();
        assert_eq!((mobile.kind, mobile.length), (Sv::Insertion, Some(281)));
    }

    /// The end of an insertion is about the bases that it is in place of, and not about its length.
    #[test]
    fn insertions_have_the_length_that_their_caller_writes() {
        let length = |info: &str| {
            let found = sv("C", "<INS>", info, (99, 124)).unwrap();
            assert_eq!(found.kind, Sv::Insertion);
            found.length
        };
        let nanomonsv = "END=124;SVTYPE=INS;SVINSLEN=348;SVINSSEQ=ATTC";
        assert_eq!(length(nanomonsv), Some(348));
        assert_eq!(length("END=124;SVTYPE=INS;SVINSSEQ=ATTC"), Some(4));
        assert_eq!(length("END=124;SVTYPE=INS;INSLEN=27"), Some(27));
        assert_eq!(length("END=124;SVTYPE=INS;SVLEN=30;SVINSLEN=9"), Some(30));
        let manta = "END=124;SVTYPE=INS;LEFT_SVINSSEQ=ACCA;RIGHT_SVINSSEQ=TT";
        assert_eq!(length(manta), None);
        let replaced = "END=124;SVTYPE=DEL;SVINSLEN=6;SVINSSEQ=ACGTAC";
        assert_eq!(
            sv("C", "<DEL>", replaced, (99, 124)).unwrap().length,
            Some(24)
        );
    }

    /// The number in `<STR18>` is how many copies of its unit a repeat has. It can be the number
    /// of the reference, so the record is not a duplication, although Straglr says so.
    #[test]
    fn alleles_of_repeats_are_not_duplications() {
        let info = "SVTYPE=DUP;END=124;REF=13;RL=39;RU=GGC";
        assert_eq!(sv("G", "<STR13>", info, (99, 124)), None);
        assert_eq!(sv("G", "<STR18>", "SVTYPE=STR;REF=13", (99, 124)), None);
        let found = sv("G", "<DUP>", info, (99, 124)).unwrap();
        assert_eq!(found.kind, Sv::Duplication);
    }

    #[test]
    fn breakends_know_their_other_end() {
        let joined = |alternate: &str, info: &str| {
            let found = sv("G", alternate, info, (9, 10)).unwrap();
            assert_eq!((found.kind, found.length), (Sv::Breakend, None));
            found.mate
        };
        let mate = |contig: &str, position: u64| Some((contig.to_owned(), position));
        assert_eq!(
            joined("G]17:198982]", "SVTYPE=BND;MATEID=bnd_2"),
            mate("17", 198_981)
        );
        assert_eq!(
            joined("[chr2:321682[T", "SVTYPE=BND"),
            mate("chr2", 321_681)
        );
        assert_eq!(joined("T[chr5:100[", "."), mate("chr5", 99));
        assert_eq!(
            joined("N]HLA-A*01:01:01:01:1500]", "SVTYPE=BND"),
            mate("HLA-A*01:01:01:01", 1499)
        );
        assert_eq!(joined("C[<ctg1>:7[", "SVTYPE=BND"), mate("ctg1", 6));
        assert_eq!(
            joined("<BND>", "SVTYPE=BND;CHR2=chr5;END=1000"),
            mate("chr5", 999)
        );
        assert_eq!(joined("<TRA>", "CHR2=chr5;POS2=7"), mate("chr5", 6));
        assert_eq!(joined("G.", "SVTYPE=BND"), None);
        // The record is at 10. An END there is its own, and one after it is the other end.
        let ends = |end: &str| joined("<BND>", &format!("SVTYPE=BND;CHR2=chr5;END={end}"));
        assert_eq!([ends("9"), ends("10")], [mate("chr5", 8), None]);
        assert_eq!(ends("11"), mate("chr5", 10));
    }

    /// Records as gnomAD-SV writes them.
    #[test]
    fn complex_variants_and_breakends_of_gnomad() {
        let complex = sv(
            "N",
            "<CPX>",
            "CHR2=chr21;CPX_TYPE=dDUP_iDEL;END=20321311;SVLEN=5686;SVTYPE=CPX",
            (20_315_624, 20_321_311),
        )
        .unwrap();
        assert_eq!((complex.kind, complex.length), (Sv::Complex, Some(5_686)));
        let lone = sv(
            "N",
            "<BND>",
            "CHR2=chr21;END=20180085;SVLEN=9011;SVTYPE=BND;UNRESOLVED_TYPE=SINGLE_ENDER_+-",
            (20_180_084, 20_180_085),
        )
        .unwrap();
        assert_eq!(
            (lone.kind, lone.mate, lone.length),
            (Sv::Breakend, None, None)
        );
        let paired = sv(
            "N",
            "<BND>",
            "CHR2=chr21;END=20281059;END2=20281060;SVTYPE=BND",
            (20_280_917, 20_280_918),
        )
        .unwrap();
        assert_eq!(paired.mate, Some(("chr21".to_owned(), 20_281_059)));
        let other = sv(
            "N",
            "<BND>",
            "CHR2=chrX;END=6396555;END2=6396556;SVTYPE=BND",
            (20_142_764, 20_142_765),
        )
        .unwrap();
        assert_eq!(other.mate, Some(("chrX".to_owned(), 6_396_555)));
        let translocation = sv("N", "<CTX>", "SVTYPE=CTX;CHR2=chr5;END2=300", (9, 10)).unwrap();
        assert_eq!(
            (translocation.kind, translocation.mate),
            (Sv::Breakend, Some(("chr5".to_owned(), 299)))
        );
    }

    #[test]
    fn breakends_are_records_of_one_base() {
        assert!(is_breakend("G]chr2:500]", "."));
        assert!(is_breakend("<BND>", "SVTYPE=BND;END=46396555"));
        assert!(is_breakend("N", "SVTYPE=CTX"));
        assert!(!is_breakend("<DEL>", "SVTYPE=DEL;END=500"));
        assert!(!is_breakend("G", "DP=3"));
    }

    #[test]
    fn copy_numbers_and_small_variants() {
        let lost = sv("A", "<CN0>", "END=5000", (999, 5000)).unwrap();
        assert_eq!((lost.kind, lost.length), (Sv::CopyNumber, Some(4000)));
        assert_eq!(
            sv("A", "<CNV>", "SVTYPE=CNV", (9, 10)).unwrap().length,
            None
        );
        assert_eq!(sv("A", "G", "DP=3", (9, 10)), None);
        assert_eq!(sv("A", "<NON_REF>", ".", (9, 10)), None);
        assert_eq!(sv("A", "<CN>", ".", (9, 10)), None);
        assert_eq!(sv("A", "<CNX>", ".", (9, 10)), None);
        assert_eq!(sv("A", "*", ".", (9, 10)), None);
        let deletion = sv("AC", "A", "SVTYPE=DEL;END=11", (9, 11)).unwrap();
        assert_eq!(deletion.mate, None);
    }

    #[test]
    fn entries_give_the_structure_again() {
        for (alternate, info) in [
            (
                "<DEL>",
                "SVTYPE=DEL;SVLEN=-50;END=150;CIPOS=-5,5;CIEND=-2,2",
            ),
            ("<DUP:TANDEM>", "END=180;IMPRECISE"),
            ("N", "SVTYPE=INV;END=300"),
            ("<INS>", "SVLEN=30"),
            ("<CNV>", "END=200"),
            ("N", "SVTYPE=CPX"),
            ("<BND>", "CHR2=chr5;POS2=900"),
            ("N", "SVTYPE=TRA;CHR2=chr5;END=900"),
            ("N]chr5:900]", "SVTYPE=BND"),
        ] {
            let read = |info: &str| {
                let line = format!("chr1\t100\t.\tN\t{alternate}\t.\t.\t{info}");
                crate::vcf::parse(&line, &[]).unwrap().unwrap().1
            };
            let variant = read(info);
            let again = read(&super::entries(&variant).join(";"));
            assert_eq!(again.span, variant.span, "{alternate} {info}");
            assert_eq!(again.structure, variant.structure, "{alternate} {info}");
        }
    }
}
