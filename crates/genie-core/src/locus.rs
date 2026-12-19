use std::fmt;
use std::str::FromStr;

use crate::{Region, grouped, parse_bases};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Locus {
    pub name: String,
    pub span: Span,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Span {
    Whole,
    Position(u64),
    Region(Region),
}

/// The number of the first base of a contig in the positions that people read and type. The end of
/// a region is the same number in both ways.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Counting {
    /// From 1, as in genome browsers.
    #[default]
    One,
    /// From 0, as in BED files.
    Zero,
}

impl Counting {
    fn first(self) -> u64 {
        match self {
            Self::One => 1,
            Self::Zero => 0,
        }
    }

    /// The number of a base, for example "12,345".
    pub fn place(self, position: u64) -> String {
        grouped(position.saturating_add(self.first()))
    }

    /// The numbers of a region, for example "1,000-2,000".
    pub fn range(self, region: Region) -> String {
        format!("{}-{}", self.place(region.start()), grouped(region.end()))
    }

    /// The text of a locus, for example "chr1:1,000-2,000".
    pub fn write(self, locus: &Locus) -> String {
        let name = &locus.name;
        match locus.span {
            Span::Whole => name.clone(),
            Span::Position(position) => format!("{name}:{}", self.place(position)),
            Span::Region(region) => format!("{name}:{}", self.range(region)),
        }
    }

    /// The locus of a text.
    pub fn read(self, text: &str) -> Result<Locus, LocusError> {
        let text = text.trim();
        let (name, span) = match text.rsplit_once(':') {
            Some((name, spec)) => (name.trim(), self.span(spec.trim())?),
            None => (text, Span::Whole),
        };
        if name.is_empty() {
            return Err(LocusError::Empty);
        }
        Ok(Locus {
            name: name.to_owned(),
            span,
        })
    }

    fn span(self, spec: &str) -> Result<Span, LocusError> {
        if spec.is_empty() {
            return Ok(Span::Whole);
        }
        let Some((start, end)) = spec.split_once('-') else {
            return self.position(spec).map(Span::Position);
        };
        let (from, to) = (self.position(start)?, number(end)?);
        // From 0, the end of a region without bases is its start, so it is not before its start.
        if self == Self::Zero && from == to {
            return Err(LocusError::NoBases);
        }
        Region::new(from, to)
            .filter(|region| !region.is_empty())
            .map(Span::Region)
            .ok_or(LocusError::Reversed)
    }

    fn position(self, text: &str) -> Result<u64, LocusError> {
        number(text)?
            .checked_sub(self.first())
            .ok_or(LocusError::ZeroPosition)
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum LocusError {
    Empty,
    BadNumber(String),
    ZeroPosition,
    Reversed,
    NoBases,
    UnknownContig(String),
    PastEnd { name: String, length: u64 },
}

/// The locus of a text of a file or a command, which counts from 1.
impl FromStr for Locus {
    type Err = LocusError;

    fn from_str(text: &str) -> Result<Self, Self::Err> {
        Counting::One.read(text)
    }
}

/// The text of a locus for a file or a command, which counts from 1.
impl fmt::Display for Locus {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&Counting::One.write(self))
    }
}

fn number(text: &str) -> Result<u64, LocusError> {
    let text = text.trim();
    parse_bases(text).ok_or_else(|| LocusError::BadNumber(text.to_owned()))
}

impl fmt::Display for LocusError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => f.write_str("The locus is empty."),
            Self::BadNumber(text) => write!(f, "\"{text}\" is not a position."),
            Self::ZeroPosition => f.write_str("Positions start at 1."),
            Self::Reversed => f.write_str("The start is after the end."),
            Self::NoBases => f.write_str("The region has no bases."),
            Self::UnknownContig(name) => write!(f, "The assembly has no contig \"{name}\"."),
            Self::PastEnd { name, length } => write!(f, "{name} ends at {}.", grouped(*length)),
        }
    }
}

impl std::error::Error for LocusError {}

#[cfg(test)]
mod tests {
    use super::{Counting, Locus, LocusError, Span};
    use crate::Region;

    fn parse(text: &str) -> Result<Locus, LocusError> {
        text.parse()
    }

    fn locus(name: &str, span: Span) -> Locus {
        Locus {
            name: name.to_owned(),
            span,
        }
    }

    fn range(start: u64, end: u64) -> Span {
        Span::Region(Region::new(start, end).unwrap())
    }

    #[test]
    fn name_alone_is_whole_contig() {
        assert_eq!(parse("  chr1 "), Ok(locus("chr1", Span::Whole)));
        assert_eq!(parse("chr1:"), Ok(locus("chr1", Span::Whole)));
    }

    #[test]
    fn single_position_is_one_based() {
        assert_eq!(
            parse("chr1:12,345"),
            Ok(locus("chr1", Span::Position(12_344)))
        );
        assert_eq!(parse("chr1:1"), Ok(locus("chr1", Span::Position(0))));
    }

    #[test]
    fn range_is_one_based_inclusive() {
        assert_eq!(
            parse("chr1:1,000-2,000"),
            Ok(locus("chr1", range(999, 2_000)))
        );
        assert_eq!(parse("chr1:5-5"), Ok(locus("chr1", range(4, 5))));
        assert_eq!(
            parse("chr1: 1k - 2.5m "),
            Ok(locus("chr1", range(999, 2_500_000)))
        );
    }

    #[test]
    fn last_colon_separates_name() {
        assert_eq!(
            parse("HLA-A*01:01:7"),
            Ok(locus("HLA-A*01:01", Span::Position(6)))
        );
    }

    #[test]
    fn rejects_invalid_text() {
        assert_eq!(parse("   "), Err(LocusError::Empty));
        assert_eq!(parse(":100"), Err(LocusError::Empty));
        assert_eq!(parse("chr1:abc"), Err(LocusError::BadNumber("abc".into())));
        assert_eq!(parse("chr1:0"), Err(LocusError::ZeroPosition));
        assert_eq!(parse("chr1:0-10"), Err(LocusError::ZeroPosition));
        assert_eq!(parse("chr1:2,000-1,000"), Err(LocusError::Reversed));
        assert_eq!(parse("chr1:1000-999"), Err(LocusError::Reversed));
    }

    #[test]
    fn displays_one_based_grouped_text() {
        assert_eq!(locus("chr1", Span::Whole).to_string(), "chr1");
        assert_eq!(
            locus("chr1", Span::Position(12_344)).to_string(),
            "chr1:12,345"
        );
        assert_eq!(
            locus("chr1", range(999, 2_000)).to_string(),
            "chr1:1,000-2,000"
        );
    }

    #[test]
    fn display_parses_back() {
        for original in [
            locus("chrX", Span::Whole),
            locus("2", Span::Position(0)),
            locus("chr1", range(0, 248_956_422)),
        ] {
            assert_eq!(parse(&original.to_string()), Ok(original));
        }
    }

    /// A BED file gives the first ten bases of a contig as 0 and 10.
    #[test]
    fn positions_can_count_from_zero() {
        let zero = Counting::Zero;
        let first = locus("chr1", range(0, 10));
        assert_eq!(zero.write(&first), "chr1:0-10");
        assert_eq!(zero.read("chr1:0-10"), Ok(first));
        assert_eq!(
            zero.read("chr1:12,344"),
            Ok(locus("chr1", Span::Position(12_344)))
        );
        assert_eq!(zero.read("chr1"), Ok(locus("chr1", Span::Whole)));
        assert_eq!(zero.read("chr1:10-10"), Err(LocusError::NoBases));
        assert_eq!(zero.read("chr1:10-9"), Err(LocusError::Reversed));
        assert_eq!(
            (zero.place(1_234), Counting::One.place(1_234)),
            ("1,234".to_owned(), "1,235".to_owned())
        );
        let region = Region::new(999, 2_000).unwrap();
        assert_eq!(zero.range(region), "999-2,000");
        assert_eq!(Counting::One.range(region), "1,000-2,000");
        assert_eq!(Counting::default(), Counting::One);
    }

    #[test]
    fn errors_have_messages() {
        assert_eq!(
            LocusError::ZeroPosition.to_string(),
            "Positions start at 1."
        );
        assert_eq!(
            LocusError::BadNumber("abc".into()).to_string(),
            "\"abc\" is not a position."
        );
    }
}
