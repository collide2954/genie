use std::io::{self, BufRead, Write};

use genie_core::{Feature, Region, Strand};

use crate::features::Entry;
use crate::fields::{self, Field};
use crate::text::lines;
use crate::{Error, Reason};

const COLUMNS: usize = 12;

/// A region with the color of its line.
pub type Colored = (Entry, Option<[u8; 3]>);

pub fn regions(reader: impl BufRead) -> Result<Vec<Colored>, Error> {
    let mut regions = Vec::new();
    lines(reader, |number, line| {
        let parsed = parse(line).map_err(|reason| Error::Format {
            line: number,
            reason,
        })?;
        if let Some((contig, feature)) = parsed {
            // A point stands for a column without a value.
            let name = if feature.name() == "." {
                ""
            } else {
                feature.name()
            };
            let entry = Entry {
                name: name.to_owned(),
                contig: contig.to_owned(),
                span: feature.span(),
            };
            regions.push((entry, feature.color()));
        }
        Ok(())
    })?;
    Ok(regions)
}

/// Writes regions as lines of four columns. When a region has a color, the lines have the nine
/// columns that end with the color.
pub fn write(mut writer: impl Write, regions: &[Colored]) -> io::Result<()> {
    let colored = regions.iter().any(|(_, color)| color.is_some());
    for (entry, color) in regions {
        let (start, end) = (entry.span.start(), entry.span.end());
        write!(writer, "{}\t{start}\t{end}", entry.contig)?;
        let name = entry.name.replace(['\t', '\r', '\n'], " ");
        if colored {
            let name = if name.is_empty() { "." } else { &name };
            let color = color_text(*color);
            write!(writer, "\t{name}\t0\t.\t{start}\t{end}\t{color}")?;
        } else if !name.is_empty() {
            write!(writer, "\t{name}")?;
        }
        writeln!(writer)?;
    }
    writer.flush()
}

/// The text of the color column.
fn color_text(color: Option<[u8; 3]>) -> String {
    color.map_or_else(|| "0".to_owned(), |[r, g, b]| format!("{r},{g},{b}"))
}

pub fn write_features<'a>(
    mut writer: impl Write,
    rows: impl IntoIterator<Item = (&'a str, &'a Feature)>,
) -> io::Result<()> {
    for (contig, feature) in rows {
        let span = feature.span();
        let thick = feature
            .coding()
            .unwrap_or_else(|| Region::between(span.start(), span.start()));
        let strand = match feature.strand() {
            Strand::Forward => '+',
            Strand::Reverse => '-',
            Strand::Unknown => '.',
        };
        let color = color_text(feature.color());
        let blocks = feature.blocks();
        write!(
            writer,
            "{contig}\t{}\t{}\t{}\t0\t{strand}\t{}\t{}\t{color}\t{}\t",
            span.start(),
            span.end(),
            feature.name().replace(['\t', '\r', '\n'], " "),
            thick.start(),
            thick.end(),
            blocks.len()
        )?;
        for block in blocks {
            write!(writer, "{},", block.len())?;
        }
        writer.write_all(b"\t")?;
        for block in blocks {
            write!(writer, "{},", block.start() - span.start())?;
        }
        writeln!(writer)?;
    }
    writer.flush()
}

pub fn parse(line: &str) -> Result<Option<(&str, Feature)>, Reason> {
    if line.is_empty()
        || line.starts_with('#')
        || matches!(
            line.split_ascii_whitespace().next(),
            Some("track" | "browser")
        )
    {
        return Ok(None);
    }
    let mut fields = [""; COLUMNS];
    let mut count = 0;
    let mut parts = line.splitn(COLUMNS + 1, '\t');
    for (slot, field) in fields.iter_mut().zip(parts.by_ref()) {
        *slot = field;
        count += 1;
    }
    let rest = parts.next().unwrap_or_default();
    if count < 3 {
        return Err(Reason::MissingField);
    }
    let start = number(fields[1])?;
    let span = Region::new(start, number(fields[2])?).ok_or(Reason::BadSpan)?;
    let strand = if count > 5 {
        strand(fields[5])?
    } else {
        Strand::Unknown
    };
    let mut feature = Feature::new(fields[3], span, strand);
    if count > 7 {
        let thick = Region::new(number(fields[6])?, number(fields[7])?).ok_or(Reason::BadSpan)?;
        feature = feature.with_coding((!thick.is_empty()).then_some(thick));
    }
    if count > 8 {
        feature = feature.with_color(rgb(fields[8]));
    }
    if count == COLUMNS {
        feature = feature
            .with_blocks(blocks(start, fields[9], fields[10], fields[11])?)
            .with_extra(rest);
    }
    Ok(Some((fields[0], feature)))
}

pub fn fields(extra: &str) -> Vec<Field> {
    named_fields(extra, &[])
}

/// The fields of the columns after the twelfth, with the names that the columns have. A column
/// without a name has its number.
pub fn named_fields(extra: &str, names: &[String]) -> Vec<Field> {
    if extra.is_empty() {
        return Vec::new();
    }
    extra
        .split('\t')
        .enumerate()
        .filter(|(_, value)| fields::shown(value))
        .map(|(place, value)| Field {
            label: names
                .get(place)
                .cloned()
                .unwrap_or_else(|| format!("Column {}", COLUMNS + 1 + place)),
            value: fields::plain(value),
        })
        .collect()
}

fn rgb(field: &str) -> Option<[u8; 3]> {
    let mut parts = field
        .trim()
        .split(',')
        .map(|part| part.trim().parse::<u8>().ok());
    let color = [parts.next()??, parts.next()??, parts.next()??];
    parts.next().is_none().then_some(color)
}

pub(crate) fn number(field: &str) -> Result<u64, Reason> {
    field.trim().parse().map_err(|_| Reason::BadNumber)
}

pub(crate) fn strand(field: &str) -> Result<Strand, Reason> {
    match field {
        "+" => Ok(Strand::Forward),
        "-" => Ok(Strand::Reverse),
        "." | "?" | "" => Ok(Strand::Unknown),
        _ => Err(Reason::BadStrand),
    }
}

fn blocks(start: u64, count: &str, sizes: &str, starts: &str) -> Result<Vec<Region>, Reason> {
    let count = number(count)?;
    let list = |field: &str| {
        field
            .split(',')
            .filter(|value| !value.trim().is_empty())
            .map(number)
            .collect::<Result<Vec<_>, _>>()
    };
    let (sizes, starts) = (list(sizes)?, list(starts)?);
    if sizes.len() as u64 != count || starts.len() as u64 != count {
        return Err(Reason::BadBlocks);
    }
    Ok(starts
        .into_iter()
        .zip(sizes)
        .map(|(offset, size)| {
            let first = start.saturating_add(offset);
            Region::between(first, first.saturating_add(size))
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use genie_core::{Feature, Region, Strand};

    use super::{fields, parse, regions, write, write_features};
    use crate::features::Entry;
    use crate::fields::Field;
    use crate::{Error, Reason};

    #[test]
    fn columns_after_twelve_become_fields() {
        let line = "chr1\t10\t20\tgeneA\t0\t+\t10\t20\t0\t1\t10,\t0,\tcoding\tnone\t<b>x</b>";
        let (_, feature) = parse(line).unwrap().unwrap();
        assert_eq!(feature.extra(), "coding\tnone\t<b>x</b>");
        let field = |label: &str, value: &str| Field {
            label: label.to_owned(),
            value: value.to_owned(),
        };
        assert_eq!(
            fields(feature.extra()),
            [field("Column 13", "coding"), field("Column 15", "x")]
        );
        let (_, short) = parse("chr1\t10\t20\tgeneA").unwrap().unwrap();
        assert_eq!(short.extra(), "");
        assert_eq!(fields(short.extra()), []);
    }

    fn entry(name: &str, contig: &str, span: Region) -> Entry {
        Entry {
            name: name.to_owned(),
            contig: contig.to_owned(),
            span,
        }
    }

    #[test]
    fn regions_read_and_write_as_bed() {
        let text = "track name=regions\nchr1\t10\t20\tpromoter A\t0\t+\nchr2\t5\t9\n";
        let entries = regions(text.as_bytes()).unwrap();
        assert_eq!(
            entries,
            [
                (entry("promoter A", "chr1", region(10, 20)), None),
                (entry("", "chr2", region(5, 9)), None)
            ]
        );
        let mut written = Vec::new();
        write(&mut written, &entries).unwrap();
        let written = String::from_utf8(written).unwrap();
        assert_eq!(written, "chr1\t10\t20\tpromoter A\nchr2\t5\t9\n");
        assert_eq!(regions(written.as_bytes()).unwrap(), entries);
        let mut tabbed = Vec::new();
        write(&mut tabbed, &[(entry("a\tb", "chr1", region(0, 1)), None)]).unwrap();
        assert_eq!(tabbed, b"chr1\t0\t1\ta b\n");
        assert!(matches!(
            regions("chr1\t0\t5\nchr1\tx\t2\n".as_bytes()),
            Err(Error::Format { line: 2, .. })
        ));
    }

    /// The color is the ninth column. So when one region has a color, all lines have nine columns.
    #[test]
    fn regions_with_a_color_write_nine_columns() {
        let entries = [
            (entry("open", "chr1", region(10, 20)), Some([0, 158, 115])),
            (entry("", "chr2", region(5, 9)), None),
        ];
        let mut written = Vec::new();
        write(&mut written, &entries).unwrap();
        let written = String::from_utf8(written).unwrap();
        assert_eq!(
            written,
            "chr1\t10\t20\topen\t0\t.\t10\t20\t0,158,115\nchr2\t5\t9\t.\t0\t.\t5\t9\t0\n"
        );
        assert_eq!(regions(written.as_bytes()).unwrap(), entries);
    }

    fn region(start: u64, end: u64) -> Region {
        Region::new(start, end).unwrap()
    }

    #[test]
    fn features_write_as_bed12_and_read_back() {
        let gene = Feature::new("ABC1", region(100, 200), Strand::Reverse)
            .with_blocks(vec![region(100, 120), region(170, 200)])
            .with_coding(Some(region(110, 190)))
            .with_color(Some([10, 20, 30]));
        let noncoding = Feature::new("lnc\tRNA", region(5, 9), Strand::Unknown)
            .with_blocks(vec![region(5, 9)])
            .with_coding(None);
        let mut written = Vec::new();
        write_features(&mut written, [("chr1", &gene), ("chr2", &noncoding)]).unwrap();
        let text = String::from_utf8(written).unwrap();
        assert_eq!(
            text,
            "chr1\t100\t200\tABC1\t0\t-\t110\t190\t10,20,30\t2\t20,30,\t0,70,\n\
             chr2\t5\t9\tlnc RNA\t0\t.\t5\t5\t0\t1\t4,\t0,\n"
        );
        let mut lines = text.lines();
        assert_eq!(parse(lines.next().unwrap()), Ok(Some(("chr1", gene))));
        assert_eq!(
            parse(lines.next().unwrap()),
            Ok(Some(("chr2", noncoding.with_name("lnc RNA"))))
        );
    }

    #[test]
    fn parses_three_columns() {
        let feature = Feature::new("", region(10, 20), Strand::Unknown);
        assert_eq!(parse("chr1\t10\t20"), Ok(Some(("chr1", feature))));
    }

    #[test]
    fn parses_names_and_strands() {
        let (_, feature) = parse("chr1\t10\t20\tgeneA\t0\t-").unwrap().unwrap();
        assert_eq!(
            feature,
            Feature::new("geneA", region(10, 20), Strand::Reverse)
        );
    }

    #[test]
    fn parses_thick_parts_as_coding() {
        let (_, feature) = parse("chr1\t10\t100\ta\t0\t+\t20\t80").unwrap().unwrap();
        assert_eq!(feature.coding(), Some(region(20, 80)));
        let (_, feature) = parse("chr1\t10\t100\ta\t0\t+\t10\t10").unwrap().unwrap();
        assert_eq!(feature.coding(), None);
    }

    #[test]
    fn parses_blocks() {
        let line = "chr1\t100\t200\ta\t0\t+\t110\t190\t0\t2\t20,30,\t0,70,";
        let (_, feature) = parse(line).unwrap().unwrap();
        assert_eq!(feature.blocks(), [region(100, 120), region(170, 200)]);
    }

    #[test]
    fn parses_item_colors() {
        let colored = "chr1\t10\t20\ta\t0\t+\t10\t20\t255,0,128";
        assert_eq!(
            parse(colored).unwrap().unwrap().1.color(),
            Some([255, 0, 128])
        );
        for plain in [
            "chr1\t10\t20\ta\t0\t+\t10\t20\t0",
            "chr1\t10\t20\ta\t0\t+\t10\t20\tred",
        ] {
            assert_eq!(parse(plain).unwrap().unwrap().1.color(), None, "{plain}");
        }
    }

    #[test]
    fn skips_header_lines() {
        for line in ["track name=genes", "browser position chr1", "#chrom", ""] {
            assert_eq!(parse(line), Ok(None), "{line}");
        }
    }

    #[test]
    fn rejects_bad_lines() {
        for (line, reason) in [
            ("chr1\t10", Reason::MissingField),
            ("chr1\tx\t20", Reason::BadNumber),
            ("chr1\t30\t20", Reason::BadSpan),
            ("chr1\t10\t20\ta\t0\tx", Reason::BadStrand),
            (
                "chr1\t10\t20\ta\t0\t+\t10\t20\t0\t2\t5,\t0,",
                Reason::BadBlocks,
            ),
        ] {
            assert_eq!(parse(line), Err(reason), "{line}");
        }
    }
}
