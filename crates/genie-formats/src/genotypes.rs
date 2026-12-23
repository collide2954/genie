//! The genotypes of a sample in a VCF file, for the names of star alleles. It reads usual files
//! and gVCF files, which have blocks of places without a variant.

use std::io::{BufRead, Read, Seek};

use genie_core::haplotag::phase_set;
use genie_core::shown::{Doubt, LEAST_QUALITY, Record};
use genie_core::{Region, same_contig};

use crate::Error;
use crate::bgzf::Bgzf;
use crate::tabix::Index;
use crate::text::lines;
use crate::vcf::extent;

/// The values of a sample in a record, as text. A key without a value has a point.
type Value<'a> = (&'a str, &'a str);

/// Gives a record its genotype and its doubt, from its filter and from the values of the sample.
/// Nothing without a genotype.
pub(crate) fn judged<'a>(
    record: Record,
    filter: &'a str,
    values: impl Iterator<Item = Value<'a>>,
) -> Option<Record> {
    let mut genotype = None;
    let mut set = 0;
    let mut quality: Option<f32> = None;
    let mut depth: Option<u32> = None;
    let mut least: Option<u32> = None;
    let mut filters = vec![filter];
    for (key, value) in values {
        match key {
            "GT" => genotype = Some(value),
            "PS" => set = phase_set(value),
            // GATK has RGQ in place of GQ at a place without a variant.
            "GQ" | "RGQ" => quality = value.parse().ok(),
            "DP" => depth = value.parse().ok(),
            "MIN_DP" => least = value.parse().ok(),
            "FT" => filters.push(value),
            _ => {}
        }
    }
    let genotype = genotype?.trim_start_matches(['/', '|']);
    let alleles = genotype.split(['/', '|']).map(|allele| {
        let number: usize = allele.parse().ok()?;
        (number <= record.alternates.len()).then_some(number)
    });
    let alleles: Vec<Option<usize>> = alleles.collect();
    // DeepVariant marks a place that is like the genome with RefCall. That is a result.
    let failed = filters
        .into_iter()
        .find(|filter| !matches!(*filter, "PASS" | "." | "" | "RefCall"));
    let doubt = if alleles.iter().all(Option::is_none) {
        Some(Doubt::NoCall)
    } else if let Some(filter) = failed {
        Some(Doubt::Filter(filter.to_owned()))
    } else if least.or(depth) == Some(0) {
        // The least depth in a block says more than the usual one.
        Some(Doubt::NoReads)
    } else {
        let low = quality.filter(|quality| *quality < LEAST_QUALITY);
        low.map(Doubt::Quality)
    };
    Some(Record {
        alleles,
        set: genotype.contains('|').then_some(set),
        doubt,
        ..record
    })
}

/// The contig of a record, and the genotype of one of its samples. Nothing for a header line and
/// for a record without genotypes or without the sample.
pub fn record(line: &str, sample: usize) -> Option<(&str, Record)> {
    let mut fields = line.split('\t');
    let contig = fields
        .next()
        .filter(|contig| !contig.is_empty() && !contig.starts_with('#'))?;
    let position: u64 = fields.next()?.parse().ok()?;
    let start = position.checked_sub(1)?;
    let reference = fields.nth(1)?;
    let alternates = fields.next()?.split(',');
    let filter = fields.nth(1)?;
    let info = fields.next()?;
    let format = fields.next()?;
    let values = fields.nth(sample)?;
    let alternates = named(alternates.map(str::to_owned));
    let record = Record::new(extent(start, reference, info), reference, alternates);
    let values = format.split(':').zip(values.split(':'));
    Some((contig, judged(record, filter, values)?))
}

/// The alternate alleles of a record. A point stands for none.
pub(crate) fn named(alternates: impl Iterator<Item = String>) -> Vec<String> {
    alternates.filter(|alternate| alternate != ".").collect()
}

/// The records of some regions of a file.
pub(crate) struct Found<'a> {
    regions: &'a [(&'a str, Region)],
    /// The contig of the last record, and its regions. A file has the records of a contig together.
    contig: String,
    own: Vec<usize>,
    pub(crate) records: Vec<Vec<Record>>,
}

impl<'a> Found<'a> {
    pub(crate) fn new(regions: &'a [(&'a str, Region)]) -> Self {
        Self {
            regions,
            contig: String::new(),
            own: Vec::new(),
            records: vec![Vec::new(); regions.len()],
        }
    }

    /// Takes a record of a contig into the regions that it is in. `record` reads it only for a
    /// contig with a region.
    pub(crate) fn add(&mut self, contig: &str, record: impl FnOnce() -> Option<Record>) {
        if contig != self.contig {
            contig.clone_into(&mut self.contig);
            let places = 0..self.regions.len();
            let is_own = |place: &usize| same_contig(contig, self.regions[*place].0);
            self.own = places.filter(is_own).collect();
        }
        if self.own.is_empty() {
            return;
        }
        let Some(record) = record() else {
            return;
        };
        for &place in &self.own {
            if record.region.overlaps(self.regions[place].1) {
                self.records[place].push(record.clone());
            }
        }
    }
}

/// The genotypes of a sample in a region, through the index of the file.
pub fn records<R: Read + Seek>(
    index: &Index,
    reader: &mut Bgzf<R>,
    (contig, region): (&str, Region),
    sample: usize,
) -> Result<Vec<Record>, Error> {
    let mut found = Vec::new();
    index.query(reader, contig, region, |line| {
        found.extend(record(line, sample).map(|(_, record)| record));
        Ok(())
    })?;
    Ok(found)
}

/// The genotypes of a sample in some regions, from a file without an index. The answer has the
/// records of each region, in the order of the regions.
pub fn read(
    reader: impl BufRead,
    sample: usize,
    regions: &[(&str, Region)],
) -> Result<Vec<Vec<Record>>, Error> {
    let mut found = Found::new(regions);
    lines(reader, |_, line| {
        let contig = line.split('\t').next().unwrap_or_default();
        found.add(contig, || record(line, sample).map(|(_, record)| record));
        Ok(())
    })?;
    Ok(found.records)
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;

    use super::{read, record, records};
    use crate::bgzf::Bgzf;
    use crate::bgzf::tests::{block, file};
    use crate::tabix::tests::{Bins, VCF, index};
    use genie_core::Region;
    use genie_core::shown::{Doubt, Record};

    /// The record of a line with one sample, from its fields after the contig, which have spaces.
    fn one(text: &str) -> Record {
        let line = format!("chr1 {text}").replace(' ', "\t");
        record(&line, 0).unwrap().1
    }

    #[test]
    fn a_line_gives_the_genotype_of_a_sample() {
        let line =
            "chr6\t100\trs1\tAC\tA,<*>\t50\tPASS\tDP=9\tGT:GQ:DP:PS\t0/0:50:30:.\t0|1:99:28:77";
        let (contig, found) = record(line, 1).unwrap();
        assert_eq!(contig, "chr6");
        let expected = Record {
            alleles: vec![Some(0), Some(1)],
            set: Some(77),
            ..Record::new(
                Region::between(99, 101),
                "AC",
                vec!["A".to_owned(), "<*>".to_owned()],
            )
        };
        assert_eq!(found, expected);
        let (_, first) = record(line, 0).unwrap();
        assert_eq!((first.alleles, first.set), (vec![Some(0), Some(0)], None));
        assert_eq!(record(line, 2), None);
        for other in [
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA1",
            "",
            "#6\t100\t.\tA\tC\t.\t.\t.\tGT\t0/1",
            "\t100\t.\tA\tC\t.\t.\t.\tGT\t0/1",
            "chr6\t100\t.\tA\tC\t.\t.\t.",
            "chr6\t100\t.\tA\tC\t.\t.\t.\tGQ:DP\t50:30",
            "chr6\tx\t.\tA\tC\t.\t.\t.\tGT\t0/1",
            "chr6\t0\t.\tA\tC\t.\t.\t.\tGT\t0/1",
        ] {
            assert_eq!(record(other, 0), None, "{other}");
        }
    }

    #[test]
    fn a_genotype_has_its_alleles_and_its_phase() {
        let genotype = |text: &str| {
            let found = one(&format!("9 . A C,G . . . GT {text}"));
            (found.alleles, found.set)
        };
        assert_eq!(genotype("1/2"), (vec![Some(1), Some(2)], None));
        assert_eq!(genotype("1|0"), (vec![Some(1), Some(0)], Some(0)));
        assert_eq!(genotype("1"), (vec![Some(1)], None));
        assert_eq!(genotype("./1"), (vec![None, Some(1)], None));
        assert_eq!(genotype("0/3"), (vec![Some(0), None], None));
        // VCF 4.4 can start a genotype with its phase.
        assert_eq!(genotype("/0/1"), (vec![Some(0), Some(1)], None));
        assert_eq!(genotype("|1"), (vec![Some(1)], None));
        let block = one("9 . A . . . END=50 GT 0/0");
        assert_eq!(
            (block.region, block.alternates.len()),
            (Region::between(8, 50), 0)
        );
    }

    #[test]
    fn a_genotype_must_be_good() {
        let doubt = |filter: &str, format: &str, values: &str| {
            one(&format!("9 . A C . {filter} . {format} {values}")).doubt
        };
        let filter = |name: &str| Some(Doubt::Filter(name.to_owned()));
        for (filter, format, values, expected) in [
            ("PASS", "GT", "0/1", None),
            (".", "GT:GQ:DP", "0/1:.:.", None),
            ("RefCall", "GT:GQ", "0/0:40", None),
            ("RefCall", "GT:GQ", "./.:3", Some(Doubt::NoCall)),
            ("LowQual", "GT:GQ", "0/1:50", filter("LowQual")),
            ("PASS", "GT:FT", "0/1:PASS", None),
            ("PASS", "GT:FT", "0/1:.", None),
            ("PASS", "GT:FT", "0/1:lowDP", filter("lowDP")),
            ("PASS", "GT:GQ", "0/1:20", None),
            ("PASS", "GT:GQ", "0/1:19.5", Some(Doubt::Quality(19.5))),
            ("PASS", "GT:RGQ", "0/0:3", Some(Doubt::Quality(3.0))),
            ("PASS", "GT:DP", "0/0:0", Some(Doubt::NoReads)),
            ("PASS", "GT:DP:GQ", "0/0:0:0", Some(Doubt::NoReads)),
            ("PASS", "GT:MIN_DP:DP", "0/0:0:12", Some(Doubt::NoReads)),
            ("PASS", "GT:DP:MIN_DP", "0/0:0:12", None),
            ("PASS", "GT:DP", "0/1", None),
        ] {
            assert_eq!(doubt(filter, format, values), expected, "{filter} {values}");
        }
    }

    const LINES: &str = "chr1\t10\t.\tA\tG\t.\tPASS\t.\tGT\t0|1\n\
        chr1\t20\t.\tA\t<*>\t.\tPASS\tEND=60\tGT\t0/0\n\
        chr1\t90\t.\tG\tA\t.\tPASS\t.\tGT\t1/1\n\
        chr2\t50\t.\tG\tA\t.\tPASS\t.\tGT\t1/1\n";

    #[test]
    fn regions_have_their_records_with_and_without_an_index() {
        let regions = [
            ("1", Region::between(40, 90)),
            ("chr2", Region::between(0, 100)),
            ("chr3", Region::between(0, 100)),
            ("chr1", Region::between(5, 41)),
        ];
        let text = format!("##fileformat=VCFv4.2\n{LINES}");
        let found = read(text.as_bytes(), 0, &regions).unwrap();
        let starts = |records: &[Record]| -> Vec<u64> {
            records.iter().map(|record| record.region.start()).collect()
        };
        let found: Vec<Vec<u64>> = found.iter().map(|records| starts(records)).collect();
        assert_eq!(found, [vec![19, 89], vec![49], vec![], vec![9, 19]]);
        let end = (block(LINES.as_bytes()).len() as u64) << 16;
        let bins: Bins = &[(4681, &[(0, end)])];
        let index = index(VCF, &["chr1", "chr2"], &[(bins, &[0]), (&[], &[])]);
        let mut reader = Bgzf::new(Cursor::new(file(&[LINES.as_bytes()])));
        let region = ("chr1", Region::between(40, 90));
        let found = records(&index, &mut reader, region, 0).unwrap();
        assert_eq!(starts(&found), [19, 89]);
        assert_eq!(found[1].alleles, [Some(1), Some(1)]);
    }
}
