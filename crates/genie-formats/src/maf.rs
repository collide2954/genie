//! MAF files have the blocks of a multiple alignment of species, as multiz, TBA and Cactus write
//! them. A bigMaf file of UCSC has the same blocks in a bigBed file. The first sequence of each
//! block is the reference.

use std::io::BufRead;
use std::sync::Arc;

use genie_core::species::{Bases, Block, Sequence};
use genie_core::{Region, Strand};

use crate::bed::number;
use crate::text::lines;
use crate::{Error, Reason};

/// The most bytes of the blocks of a text file in memory.
const LIMIT: usize = 200 << 20;

/// A block of a text file with the contig and the part of the reference that it covers.
pub type Row = (String, Region, Arc<str>);

/// True for the name of a MAF file, also when it is compressed.
pub fn is_maf(name: &str) -> bool {
    let name = name.to_ascii_lowercase();
    let stem = name
        .strip_suffix(".gz")
        .or_else(|| name.strip_suffix(".bgz"))
        .unwrap_or(&name);
    stem.rsplit_once('.')
        .is_some_and(|(_, extension)| extension == "maf")
}

/// The species and the contig of a sequence name such as `panTro6.chr7`. The version of an
/// accession number such as `GCA_028858775.2` stays with the species.
fn names(source: &str) -> (&str, &str) {
    let version = ["GCA_", "GCF_"]
        .iter()
        .find_map(|prefix| source.strip_prefix(prefix))
        .and_then(|rest| rest.split_once('.'))
        .and_then(|(_, rest)| rest.split_once('.'))
        .map(|(_, contig)| (&source[..source.len() - contig.len() - 1], contig));
    version
        .or_else(|| source.split_once('.'))
        .unwrap_or((source, source))
}

/// The sequence of a line of a block. The line of aligned bases starts with `s`, and the line of a
/// species without them starts with `e`.
fn sequence(line: &str) -> Result<Sequence<'_>, Reason> {
    let mut fields = line.split_ascii_whitespace();
    let kind = fields.next().ok_or(Reason::MissingField)?;
    let mut next = || fields.next().ok_or(Reason::MissingField);
    let (species, contig) = names(next()?);
    let (start, size) = (number(next()?)?, number(next()?)?);
    let strand = match next()? {
        "+" => Strand::Forward,
        "-" => Strand::Reverse,
        _ => return Err(Reason::BadStrand),
    };
    let length = number(next()?)?;
    let last = next()?;
    start.checked_add(size).ok_or(Reason::BadNumber)?;
    let bases = match (kind, last) {
        ("e", "C") => Bases::Gap,
        ("e", _) if size == 0 => Bases::Gap,
        ("e", _) => Bases::Apart,
        _ => Bases::Aligned(last.as_bytes()),
    };
    Ok(Sequence {
        species,
        contig,
        start,
        size,
        strand,
        length,
        bases,
    })
}

/// The number of letters of a text of a sequence, without the `-` of its gaps.
fn letters(text: &[u8]) -> u64 {
    text.iter().filter(|base| **base != b'-').count() as u64
}

/// Reads a block from its lines, or nothing when the lines have no reference. A line ends at the
/// end of the line, or at a `;` in a bigMaf file. Each sequence must have as many columns as the
/// reference, and as many bases as its line says.
pub fn block(text: &str) -> Result<Option<Block<'_>>, Reason> {
    let mut found: Option<Block<'_>> = None;
    for line in text.split(['\n', ';']) {
        let line = line.trim();
        let kind = line.split_ascii_whitespace().next().unwrap_or_default();
        if kind != "s" && kind != "e" {
            continue;
        }
        let sequence = sequence(line)?;
        if let Bases::Aligned(bases) = sequence.bases {
            let columns = found.as_ref().map(|block| match block.reference.bases {
                Bases::Aligned(reference) => reference.len(),
                Bases::Gap | Bases::Apart => 0,
            });
            if columns.is_some_and(|columns| columns != bases.len())
                || letters(bases) != sequence.size
            {
                return Err(Reason::UnevenBlock);
            }
        }
        match &mut found {
            Some(block) => block.others.push(sequence),
            None if sequence.strand == Strand::Forward && kind == "s" => {
                found = Some(Block {
                    reference: sequence,
                    others: Vec::new(),
                });
            }
            None => return Err(Reason::BackwardBlock),
        }
    }
    Ok(found)
}

/// The blocks of a text file, with the lines of their sequences. An empty line or the first line of
/// the next block ends a block.
pub fn read(reader: impl BufRead) -> Result<Vec<Row>, Error> {
    let mut rows = Vec::new();
    let mut text = String::new();
    let mut size = 0;
    let mut first = 0;
    let mut close = |text: &mut String, first: u64| -> Result<(), Error> {
        let fail = |reason| Error::Format {
            line: first,
            reason,
        };
        if let Some(block) = block(text).map_err(fail)? {
            size += text.len();
            if size > LIMIT {
                return Err(Error::Invalid(Reason::LargeMaf));
            }
            let contig = block.reference.contig.to_owned();
            rows.push((contig, block.span(), Arc::from(text.as_str())));
        }
        text.clear();
        Ok(())
    };
    lines(reader, |number, line| {
        let kind = line.split_ascii_whitespace().next().unwrap_or_default();
        match kind {
            "a" => {
                close(&mut text, first)?;
                first = number;
            }
            "s" | "e" => {
                text.push_str(line);
                text.push('\n');
            }
            "i" | "q" | "" | "track" | "browser" => {}
            _ if kind.starts_with('#') => {}
            // A Mutation Annotation Format file has the same extension.
            "Hugo_Symbol" => return Err(Error::Invalid(Reason::MutationMaf)),
            _ => {
                return Err(Error::Format {
                    line: number,
                    reason: Reason::NotMaf,
                });
            }
        }
        Ok(())
    })?;
    close(&mut text, first)?;
    if rows.is_empty() {
        return Err(Error::Invalid(Reason::NoBlocks));
    }
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use genie_core::species::{Bases, Builder};
    use genie_core::{Region, Strand};

    use super::{block, is_maf, names, read};
    use crate::Reason;

    /// The first block of the example in the format description of UCSC.
    const EXAMPLE: &str = "##maf version=1 scoring=tba.v8
# tba.v8 (((human chimp) baboon) (mouse rat))

a score=23262.0
s hg18.chr7    27578828 38 + 158545518 AAA-GGGAATGTTAACCAAATGA---ATTGTCTCTTACGGTG
s panTro1.chr6 28741140 38 + 161576975 AAA-GGGAATGTTAACCAAATGA---ATTGTCTCTTACGGTG
s baboon         116834 38 +   4622798 AAA-GGGAATGTTAACCAAATGA---GTTGTCTCTTATGGTG
s mm4.chr6     53215344 38 + 151104725 -AATGGGAATGTTAAGCAAACGA---ATTGTCTCTCAGTGTG
s rn3.chr4     81344243 40 + 187371129 -AA-GGGGATGCTAAGCCAATGAGTTGTTGTCTCTCAATGTG

a score=5062.0
s hg18.chr7    27699739 6 + 158545518 TAAAGA
i hg18.chr7    N 0 C 0
q hg18.chr7    999999
s panTro1.chr6 28862317 6 - 161576975 TAAAGA
e mm4.chr6     53303881 13 + 151104725 I
e rn3.chr4     81444246 0 + 187371129 C
";

    #[test]
    fn names_of_files_can_have_a_compressed_extension() {
        for name in ["chr7.maf", "chr7.MAF", "chr7.maf.gz", "chr7.maf.bgz"] {
            assert!(is_maf(name), "{name}");
        }
        for name in ["maf", "chr7.maf.txt", "chr7.paf", "chr7.mafs"] {
            assert!(!is_maf(name), "{name}");
        }
    }

    #[test]
    fn sequence_names_have_a_species_and_a_contig() {
        assert_eq!(names("panTro6.chr7"), ("panTro6", "chr7"));
        assert_eq!(
            names("hg38.chr22_KI270731v1.1"),
            ("hg38", "chr22_KI270731v1.1")
        );
        assert_eq!(
            names("GCA_028858775.2.CM054434.2"),
            ("GCA_028858775.2", "CM054434.2")
        );
        assert_eq!(names("GCA_028858775.chr1"), ("GCA_028858775", "chr1"));
        assert_eq!(names("baboon"), ("baboon", "baboon"));
    }

    #[test]
    fn text_files_give_their_blocks_on_the_reference() {
        let rows = read(EXAMPLE.as_bytes()).unwrap();
        assert_eq!(rows.len(), 2);
        let (contig, span, text) = &rows[0];
        assert_eq!(
            (contig.as_str(), *span),
            ("chr7", Region::between(27_578_828, 27_578_866))
        );
        let first = block(text).unwrap().unwrap();
        assert_eq!(
            (first.reference.species, first.reference.length),
            ("hg18", 158_545_518)
        );
        let others: Vec<(&str, &str, u64, u64)> = first
            .others
            .iter()
            .map(|other| (other.species, other.contig, other.start, other.size))
            .collect();
        assert_eq!(
            others,
            [
                ("panTro1", "chr6", 28_741_140, 38),
                ("baboon", "baboon", 116_834, 38),
                ("mm4", "chr6", 53_215_344, 38),
                ("rn3", "chr4", 81_344_243, 40)
            ]
        );
        let second = block(&rows[1].2).unwrap().unwrap();
        let bases: Vec<(&str, Strand, Bases<'_>)> = second
            .others
            .iter()
            .map(|other| (other.species, other.strand, other.bases))
            .collect();
        assert_eq!(
            bases,
            [
                ("panTro1", Strand::Reverse, Bases::Aligned(b"TAAAGA")),
                ("mm4", Strand::Forward, Bases::Apart),
                ("rn3", Strand::Forward, Bases::Gap)
            ]
        );
        assert_eq!(second.others[1].size, 13);
    }

    /// The field of a bigMaf file has the lines of a block with `;` in place of the ends of the
    /// lines.
    #[test]
    fn big_maf_fields_have_semicolons_between_the_lines() {
        let text =
            "a score=9;s hg38.chr1 4 3 + 99 A-CG;s mm39.chr2 8 4 + 90 ATCG;i mm39.chr2 C 0 C 0;";
        let found = block(text).unwrap().unwrap();
        assert_eq!(found.span(), Region::between(4, 7));
        let mut builder = Builder::new(Region::between(4, 7), 1);
        builder.add(&found);
        let comparison = builder.finish();
        assert_eq!(comparison.lanes[0].cells, b"ACG");
        assert_eq!(comparison.lanes[0].insertions, [(5, 1)]);
        assert_eq!(block("a score=1;"), Ok(None));
        assert_eq!(block(""), Ok(None));
    }

    #[test]
    fn damaged_blocks_say_what_is_wrong() {
        let reason = |lines: &str| block(lines).unwrap_err();
        let reference = "s hg38.chr1 4 3 + 99 A-CG\n";
        let with = |line: &str| reason(&format!("{reference}{line}"));
        assert_eq!(with("s mm39.chr2 8 4 + 90 ATC"), Reason::UnevenBlock);
        assert_eq!(with("s mm39.chr2 8 9 + 90 ATCG"), Reason::UnevenBlock);
        assert_eq!(with("s mm39.chr2 8 4 + 90"), Reason::MissingField);
        assert_eq!(with("s mm39.chr2 x 4 + 90 ATCG"), Reason::BadNumber);
        assert_eq!(with("s mm39.chr2 8 4 . 90 ATCG"), Reason::BadStrand);
        assert_eq!(
            with("e mm39.chr2 18446744073709551615 4 + 90 I"),
            Reason::BadNumber
        );
        assert_eq!(reason("s hg38.chr1 4 3 - 99 A-CG"), Reason::BackwardBlock);
        assert_eq!(reason("e hg38.chr1 4 3 + 99 I"), Reason::BackwardBlock);
    }

    #[test]
    fn files_without_blocks_are_not_maf_files() {
        let words = |text: &str| read(text.as_bytes()).unwrap_err().to_string();
        assert_eq!(
            words("##maf version=1\n"),
            "The file has no blocks of a multiple alignment."
        );
        assert_eq!(
            words("#version 2.4\nHugo_Symbol\tEntrez_Gene_Id\tCenter\n"),
            "The file is a table of mutations, and genie reads .maf files of multiple alignments."
        );
        assert_eq!(
            words("a score=1\nchr1\t100\t200\n"),
            "Line 2: the line is not a part of a block of a multiple alignment."
        );
        assert_eq!(
            words("\na score=1\ns hg38.chr1 4 3 + 99 A-CG\ns mm39.chr2 8 4 + 90 ATC\n"),
            "Line 2: a sequence of the block does not have the length of its line or of the \
             reference."
        );
    }
}
