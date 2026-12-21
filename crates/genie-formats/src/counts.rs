//! The counts of the bases of reads at each place of a region. They go in a small file that genie
//! writes with a cut of a read file for the web viewer. A cut keeps some of the reads that start
//! in each window, and the counts keep the depth of all reads. They also give the windows where
//! the cut left reads out, with the number of those reads.
//!
//! The file is gzip data. It starts with `GNC` and the byte 1. Then it has these whole numbers,
//! each as unsigned LEB128.
//!
//! - The start and the length of the region.
//! - Five counts for each place, for A, C, G, T and other bases.
//! - The number of windows.
//! - The start, the length and the number of reads of each window.

use genie_core::Region;
use genie_core::pileup::Coverage;

use crate::{Error, Reason, gzip};

const MAGIC: &[u8; 4] = b"GNC\x01";
/// The most bytes of counts that genie reads, which hold a region of more than 10 Mb.
const MOST: usize = 64 << 20;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Counts {
    pub coverage: Coverage,
    /// The windows where the cut left reads out, with the number of those reads.
    pub left: Vec<(Region, u32)>,
}

/// The file of the counts of a coverage and of the windows where a cut left reads out.
pub fn write(coverage: &Coverage, left: &[(Region, u32)]) -> Vec<u8> {
    let region = coverage.region();
    let mut plain = MAGIC.to_vec();
    push(&mut plain, region.start());
    push(&mut plain, region.len());
    for position in region.start()..region.end() {
        for count in coverage.counts(position).unwrap_or_default() {
            push(&mut plain, u64::from(count));
        }
    }
    push(&mut plain, left.len() as u64);
    for (window, count) in left {
        push(&mut plain, window.start());
        push(&mut plain, window.len());
        push(&mut plain, u64::from(*count));
    }
    gzip::compress(&plain)
}

/// The counts of a file that `write` wrote.
pub fn read(bytes: &[u8]) -> Result<Counts, Error> {
    let plain = gzip::inflate_within(bytes, MOST)?;
    let mut rest = plain.strip_prefix(MAGIC).ok_or_else(bad)?;
    let region = span(&mut rest)?;
    // Each place takes five bytes or more, so a longer region is damaged.
    if region.len() > rest.len() as u64 / 5 {
        return Err(bad());
    }
    let mut counts = Vec::with_capacity(region.len() as usize);
    for _ in 0..region.len() {
        let mut place = [0; 5];
        for count in &mut place {
            *count = u32::try_from(take(&mut rest)?).map_err(|_| bad())?;
        }
        counts.push(place);
    }
    let windows = take(&mut rest)?;
    if windows > rest.len() as u64 / 3 {
        return Err(bad());
    }
    let mut left = Vec::with_capacity(windows as usize);
    for _ in 0..windows {
        let window = span(&mut rest)?;
        let count = u32::try_from(take(&mut rest)?).map_err(|_| bad())?;
        left.push((window, count));
    }
    if !rest.is_empty() {
        return Err(bad());
    }
    let coverage = Coverage::with_counts(region, counts).ok_or_else(bad)?;
    Ok(Counts { coverage, left })
}

/// A start and a length as a region.
fn span(bytes: &mut &[u8]) -> Result<Region, Error> {
    let start = take(bytes)?;
    let end = start.checked_add(take(bytes)?).ok_or_else(bad)?;
    Region::new(start, end).ok_or_else(bad)
}

fn push(out: &mut Vec<u8>, mut value: u64) {
    while value >= 0x80 {
        out.push((value & 0x7F) as u8 | 0x80);
        value >>= 7;
    }
    out.push(value as u8);
}

fn take(bytes: &mut &[u8]) -> Result<u64, Error> {
    let mut value = 0_u64;
    for shift in (0..64).step_by(7) {
        let (&byte, rest) = bytes.split_first().ok_or_else(bad)?;
        *bytes = rest;
        value |= u64::from(byte & 0x7F) << shift;
        if byte & 0x80 == 0 {
            return Ok(value);
        }
    }
    Err(bad())
}

fn bad() -> Error {
    Error::Invalid(Reason::BadCounts)
}

#[cfg(test)]
mod tests {
    use genie_core::Region;
    use genie_core::alignment::{Alignment, Op, Tags};
    use genie_core::pileup::Coverage;

    use super::{Counts, read, write};
    use crate::gzip;

    fn region(start: u64, end: u64) -> Region {
        Region::new(start, end).unwrap()
    }

    #[test]
    fn counts_give_back_their_coverage_and_windows() {
        let mut coverage = Coverage::new(region(1_000, 1_300));
        for start in [990, 1_100, 1_250] {
            coverage.add(&Alignment {
                name: format!("r{start}"),
                start,
                flags: 0,
                mapq: 60,
                cigar: vec![(Op::Match, 100)],
                bases: b"ACGTN".repeat(20),
                qualities: Vec::new(),
                mate: None,
                tags: Tags::default(),
            });
        }
        let left = [(region(1_000, 1_050), 3), (region(1_200, 1_250), 70_000)];
        let bytes = write(&coverage, &left);
        assert!(bytes.starts_with(&[0x1F, 0x8B]));
        let expected = Counts {
            coverage,
            left: left.to_vec(),
        };
        assert_eq!(read(&bytes).unwrap(), expected);
    }

    #[test]
    fn damaged_counts_are_errors() {
        let coverage = Coverage::new(region(5, 8));
        let good = gzip::inflate(&write(&coverage, &[])).unwrap();
        let damaged = |plain: &[u8]| read(&gzip::compress(plain)).unwrap_err().to_string();
        let words = "The counts of the reads are not valid.";
        assert_eq!(damaged(&good[..good.len() - 1]), words);
        assert_eq!(damaged(&[good.as_slice(), &[0]].concat()), words);
        assert_eq!(damaged(b"GNC\x02\x05\x03"), words);
        let mut long = good.clone();
        long[5] = 0xFF;
        long.insert(6, 0x7F);
        assert_eq!(damaged(&long), words);
        let large = b"GNC\x01\x05\x01\xFF\xFF\xFF\xFF\x1F\x00\x00\x00\x00\x00";
        assert_eq!(damaged(large), words);
        assert!(read(b"GNC\x01").is_err());
    }
}
