use std::{fmt, io};

#[derive(Debug)]
pub enum Error {
    Io(io::Error),
    Format { line: u64, reason: Reason },
    Invalid(Reason),
    Remote(String),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Reason {
    MissingField,
    BadNumber,
    ShortLineWidth,
    ZeroLineBases,
    NoHeader,
    EmptyName,
    UnevenLines,
    BlankLine,
    NotTwoBit,
    UnsupportedVersion,
    BadBlockCount,
    NoSection,
    BadLine,
    NotBgzf,
    BadBlock,
    BadOffset,
    FarBlock,
    NotTabix,
    BadIndex,
    BadSpan,
    BadStrand,
    BadBlocks,
    NotBai,
    NotBam,
    BadRecord,
    NotBigWig,
    BigBed,
    NotGzip,
    Unsorted,
    Scattered,
    TooLong,
    NotCram,
    CramVersion,
    BadCram,
    CramOldCodec,
    CramNewCodec,
    CramReference,
    SegmentHeader,
    AlleleHeader,
    AlleleGenome,
    BadChange,
    TwoContigs,
    SampleTable,
    CellTable,
    NotHic,
    HicVersion,
    NotBcf,
    BadBcf,
    NotHdf5,
    BadHdf5,
    Hdf5Feature,
    NotCooler,
    NotGenBank,
    NotMotifs,
    BadMotif,
    UnevenBlock,
    BackwardBlock,
    NotMaf,
    MutationMaf,
    NoBlocks,
    LargeMaf,
    BadCounts,
    BadSignals,
    NotStructure,
    LargeStructure,
    GfaVersion,
    UnknownSegment,
    OverlapGraph,
    LargeGraph,
    NoGraphReference,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            // The end of a cut file, without words of its own. The standard library says only
            // "failed to fill whole buffer".
            Self::Io(error)
                if error.kind() == io::ErrorKind::UnexpectedEof && error.get_ref().is_none() =>
            {
                f.write_str(
                    "The file stops before the end of its data. Make sure that the file is complete.",
                )
            }
            Self::Io(error) => error.fmt(f),
            Self::Format { line, reason } => write!(f, "Line {line}: {reason}."),
            Self::Remote(message) => f.write_str(message),
            Self::Invalid(reason) => {
                let reason = reason.to_string();
                let mut letters = reason.chars();
                match letters.next() {
                    Some(first) => write!(f, "{}{}.", first.to_uppercase(), letters.as_str()),
                    None => Ok(()),
                }
            }
        }
    }
}

impl fmt::Display for Reason {
    // One line for each reason.
    #[allow(clippy::too_many_lines)]
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::MissingField => "a field is missing",
            Self::BadNumber => "a number is not valid",
            Self::ShortLineWidth => "the line width is less than the bases per line",
            Self::ZeroLineBases => "the number of bases per line is zero",
            Self::NoHeader => "the sequence has no header line",
            Self::EmptyName => "the header has no name",
            Self::UnevenLines => "the line length is not the same as the first line",
            Self::BlankLine => "a blank line is in the sequence",
            Self::NotTwoBit => "the file is not a 2bit file",
            Self::UnsupportedVersion => "the 2bit version is not supported",
            Self::BadBlockCount => "a block count is larger than the sequence",
            Self::NoSection => "the entry is outside a section",
            Self::BadLine => "the line is not a section or an entry",
            Self::NotBgzf => "the file is not compressed with bgzip",
            Self::BadBlock => "a compressed block is not valid",
            Self::BadOffset => "an offset is not in the file",
            Self::FarBlock => {
                "a block of the file starts at 256 TiB or after, where the offsets of BGZF stop"
            }
            Self::NotTabix => "the file is not a tabix index",
            Self::BadIndex => "the index is not valid",
            Self::BadSpan => "the start is after the end",
            Self::BadStrand => "the strand is not +, - or .",
            Self::BadBlocks => "the number of blocks is not the same as the block count",
            Self::NotBai => "the file is not a BAI index",
            Self::NotBam => "the file is not a BAM file",
            Self::BadRecord => "a BAM record is not valid",
            Self::NotBigWig => "the file is not a bigWig or bigBed file",
            Self::BigBed => "the file is a bigBed file, which has features and no signal",
            Self::NotGzip => "the file is not compressed with gzip",
            Self::Unsorted => "the records are not sorted by position",
            Self::Scattered => "the records of one contig are not together",
            Self::TooLong => "a position is too large for this kind of index",
            Self::NotCram => "the file is not a CRAM file",
            Self::CramVersion => "genie reads CRAM version 3.0 and 3.1 files",
            Self::BadCram => "a CRAM block is not valid",
            Self::CramOldCodec => {
                "the file uses bzip2 or lzma compression, which genie does not read"
            }
            Self::CramNewCodec => {
                "the file uses CRAM 3.1 arithmetic, fqzcomp or name tokenizer compression, which genie does not read yet"
            }
            Self::CramReference => "the reference is not the reference of the CRAM file here",
            Self::SegmentHeader => {
                "the header line does not name the chromosome, start and end columns"
            }
            Self::AlleleHeader => "the header line does not name the gene and allele columns",
            Self::AlleleGenome => "the table has no column for the genome that is open",
            Self::BadChange => "a change does not have a form such as 6-18143724-C-G",
            Self::TwoContigs => "a gene has changes on two chromosomes",
            Self::SampleTable => {
                "the file has no header line with sample names and fields, or no samples"
            }
            Self::CellTable => {
                "the file has no header line with the barcodes and the fields of the cells, or \
                 no cells"
            }
            Self::NotHic => "the file is not a Hi-C file of Juicer",
            Self::HicVersion => "genie reads Hi-C files of version 6 to 9",
            Self::NotBcf => "the file is not a BCF file of version 2",
            Self::BadBcf => "a BCF record is not valid",
            Self::NotHdf5 => "the file is not an HDF5 file",
            Self::BadHdf5 => "a part of the HDF5 file is not valid",
            Self::Hdf5Feature => "the HDF5 file uses a storage that genie cannot read",
            Self::NotCooler => "the file is not a cooler file of Hi-C contacts",
            Self::NotGenBank => "the file is not a GenBank or EMBL file",
            Self::NotMotifs => "the file is not a MEME, JASPAR or HOMER file of DNA motifs",
            Self::BadMotif => "a motif matrix is not valid",
            Self::UnevenBlock => {
                "a sequence of the block does not have the length of its line or of the reference"
            }
            Self::BackwardBlock => {
                "the block does not start with a sequence of the reference on the forward strand"
            }
            Self::NotMaf => "the line is not a part of a block of a multiple alignment",
            Self::MutationMaf => {
                "the file is a table of mutations, and genie reads .maf files of multiple alignments"
            }
            Self::NoBlocks => "the file has no blocks of a multiple alignment",
            Self::LargeMaf => {
                "the file has more than 200 MB of alignment blocks, which is too much without an \
                 index, so make a bigMaf file of it"
            }
            Self::BadCounts => "the counts of the reads are not valid",
            Self::BadSignals => "the values of the signal are not valid",
            Self::NotStructure => "the file has no alpha carbon of a protein",
            Self::LargeStructure => "the structure has more than 100,000 amino acids",
            Self::GfaVersion => "genie reads GFA files of version 1",
            Self::UnknownSegment => "the line names a segment that is not in the file",
            Self::OverlapGraph => {
                "the segments overlap, as in the graph of an assembly, and genie reads the graphs of \
                 pangenomes"
            }
            Self::LargeGraph => {
                "the graph has more than 1 GB of bases or 200 million steps, so make a graph of one \
                 chromosome or of a region"
            }
            Self::NoGraphReference => {
                "the graph has no walks, no paths and no places on a reference"
            }
        })
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(error) => Some(error),
            Self::Format { .. } | Self::Invalid(_) | Self::Remote(_) => None,
        }
    }
}

impl From<io::Error> for Error {
    fn from(error: io::Error) -> Self {
        match error.downcast::<Self>() {
            Ok(error) => error,
            Err(error) => Self::Io(error),
        }
    }
}

#[cfg(test)]
mod tests {
    use std::io::{self, Read};

    use super::Error;

    const CUT: &str =
        "The file stops before the end of its data. Make sure that the file is complete.";

    /// A file that is cut short gives words that say so, in place of the words of the standard
    /// library.
    #[test]
    fn files_that_stop_too_soon_say_so() {
        let mut bytes = [0; 8];
        let short = (&b"BAM\x01"[..]).read_exact(&mut bytes).unwrap_err();
        assert_eq!(Error::from(short).to_string(), CUT);
        let plain = io::Error::from(io::ErrorKind::UnexpectedEof);
        assert_eq!(Error::from(plain).to_string(), CUT);
        let own = io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "The server sent 10 bytes of 20.",
        );
        assert_eq!(
            Error::from(own).to_string(),
            "The server sent 10 bytes of 20."
        );
        let denied = io::Error::from(io::ErrorKind::PermissionDenied);
        let words = denied.to_string();
        assert_eq!(Error::from(denied).to_string(), words);
    }
}
