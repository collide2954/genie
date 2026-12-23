use std::io::{self, ErrorKind, Read, Seek, Write};

use genie_core::alignment::{Alignment, Mate, Op, REVERSE, Tags, parts};
use genie_core::{Region, Strand, modification};

use crate::bai::Index;
use crate::bgzf::Bgzf;
use crate::{Error, Reason};

const MAGIC: &[u8; 4] = b"BAM\x01";
const CODES: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
const OPS: [Op; 9] = [
    Op::Match,
    Op::Insertion,
    Op::Deletion,
    Op::Skip,
    Op::SoftClip,
    Op::HardClip,
    Op::Padding,
    Op::Equal,
    Op::Diff,
];
const FIXED: usize = 32;
const UNMAPPED: u16 = 4;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Header {
    pub references: Vec<(String, u64)>,
    /// The samples of the read groups, from `samples`.
    pub samples: Vec<String>,
}

/// The samples of the read groups of a SAM header text (SM of the @RG lines), once each, in the
/// order of the lines.
pub fn samples(text: &str) -> Vec<String> {
    let mut samples: Vec<String> = Vec::new();
    for line in text.lines().filter(|line| line.starts_with("@RG\t")) {
        let sample = line.split('\t').find_map(|field| field.strip_prefix("SM:"));
        if let Some(sample) = sample.map(|sample| sample.trim_end_matches('\0'))
            && !sample.is_empty()
            && !samples.iter().any(|known| known == sample)
        {
            samples.push(sample.to_owned());
        }
    }
    samples
}

pub fn header(reader: &mut impl Read) -> Result<Header, Error> {
    let mut magic = [0; 4];
    reader.read_exact(&mut magic)?;
    if &magic != MAGIC {
        return Err(Error::Invalid(Reason::NotBam));
    }
    let length = count(reader)?;
    let mut text = Vec::new();
    reader.by_ref().take(length as u64).read_to_end(&mut text)?;
    if text.len() != length {
        return Err(bad());
    }
    let samples = samples(&String::from_utf8_lossy(&text));
    let references = (0..count(reader)?)
        .map(|_| {
            let mut name = Vec::new();
            let length = count(reader)?;
            reader.by_ref().take(length as u64).read_to_end(&mut name)?;
            if name.len() != length || name.pop() != Some(0) {
                return Err(bad());
            }
            let size = u64::from(word(reader)?);
            Ok((String::from_utf8_lossy(&name).into_owned(), size))
        })
        .collect::<Result<_, Error>>()?;
    Ok(Header {
        references,
        samples,
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Place {
    pub reference: Option<usize>,
    pub start: u64,
    pub end: u64,
    pub mapped: bool,
}

pub fn record(
    reader: &mut impl Read,
    buffer: &mut Vec<u8>,
) -> Result<Option<(i32, Alignment)>, Error> {
    if !raw(reader, buffer)? {
        return Ok(None);
    }
    decode(buffer).map(Some)
}

pub fn raw(reader: &mut impl Read, buffer: &mut Vec<u8>) -> Result<bool, Error> {
    let mut size = [0; 4];
    let mut filled = 0;
    while filled < size.len() {
        match reader.read(&mut size[filled..]) {
            Ok(0) => break,
            Ok(read) => filled += read,
            Err(error) if error.kind() == ErrorKind::Interrupted => {}
            Err(error) => return Err(error.into()),
        }
    }
    match filled {
        0 => return Ok(false),
        4 => {}
        _ => return Err(bad()),
    }
    let size = usize::try_from(i32::from_le_bytes(size)).map_err(|_| bad())?;
    if size < FIXED {
        return Err(bad());
    }
    buffer.clear();
    reader.by_ref().take(size as u64).read_to_end(buffer)?;
    if buffer.len() != size {
        return Err(bad());
    }
    Ok(true)
}

pub fn place(record: &[u8]) -> Result<Place, Error> {
    let fixed = record.get(..FIXED).ok_or_else(bad)?;
    let int =
        |at: usize| i32::from_le_bytes([fixed[at], fixed[at + 1], fixed[at + 2], fixed[at + 3]]);
    let short = |at: usize| u16::from_le_bytes([fixed[at], fixed[at + 1]]);
    let mapped = short(14) & UNMAPPED == 0;
    let operations = usize::from(short(12));
    let from = FIXED + usize::from(fixed[8]);
    let cigar = record.get(from..from + operations * 4).ok_or_else(bad)?;
    let length = if mapped && operations > 0 {
        cigar
            .as_chunks::<4>()
            .0
            .iter()
            .map(|operation| u32::from_le_bytes(*operation))
            .filter(|value| matches!(value & 0xF, 0 | 2 | 3 | 7 | 8))
            .map(|value| u64::from(value >> 4))
            .sum()
    } else {
        1
    };
    let start = u64::try_from(int(4)).unwrap_or(0);
    Ok(Place {
        reference: usize::try_from(int(0)).ok(),
        start,
        end: start + length,
        mapped,
    })
}

pub fn query<R: Read + Seek>(
    index: &Index,
    reader: &mut Bgzf<R>,
    reference: usize,
    region: Region,
    mut each: impl FnMut(Alignment) -> Result<(), Error>,
) -> Result<(), Error> {
    query_records(index, reader, reference, region, |_, alignment| {
        each(alignment)
    })
}

/// Gives each read that overlaps a region with the bytes of its record, as `raw` gives them.
pub fn query_records<R: Read + Seek>(
    index: &Index,
    reader: &mut Bgzf<R>,
    reference: usize,
    region: Region,
    mut each: impl FnMut(&[u8], Alignment) -> Result<(), Error>,
) -> Result<(), Error> {
    let mut buffer = Vec::new();
    for chunk in index.chunks(reference, region) {
        if reader.virtual_offset()? != chunk.start {
            reader.seek(chunk.start)?;
        }
        while reader.virtual_offset()? < chunk.end {
            if !raw(reader, &mut buffer)? {
                break;
            }
            let (id, alignment) = decode(&buffer)?;
            if usize::try_from(id).ok() != Some(reference) || alignment.start >= region.end() {
                return Ok(());
            }
            if alignment.span().overlaps(region) {
                each(&buffer, alignment)?;
            }
        }
    }
    Ok(())
}

/// Gives each read of a contig that overlaps a region with the bytes of its record. The reader has
/// all of a small file, which starts with its header.
pub fn scan(
    reader: &mut impl Read,
    contig: &str,
    region: Region,
    mut each: impl FnMut(&[u8], Alignment) -> Result<(), Error>,
) -> Result<Header, Error> {
    let header = header(reader)?;
    let found = header
        .references
        .iter()
        .position(|(name, _)| name == contig);
    let mut buffer = Vec::new();
    while raw(reader, &mut buffer)? {
        let (id, alignment) = decode(&buffer)?;
        let here = usize::try_from(id).ok() == found && found.is_some();
        if here && alignment.span().overlaps(region) {
            each(&buffer, alignment)?;
        }
    }
    Ok(header)
}

/// Writes the header of a BAM file, with its SAM text and its references.
pub fn write_header(
    out: &mut impl Write,
    text: &str,
    references: &[(String, u64)],
) -> io::Result<()> {
    out.write_all(MAGIC)?;
    write_count(out, text.len())?;
    out.write_all(text.as_bytes())?;
    write_count(out, references.len())?;
    for (name, length) in references {
        write_count(out, name.len() + 1)?;
        out.write_all(name.as_bytes())?;
        out.write_all(&[0])?;
        let length = u32::try_from(*length).map_err(|_| io::Error::other(bad()))?;
        out.write_all(&length.to_le_bytes())?;
    }
    Ok(())
}

/// Writes a record, as `raw` gives it, with its size before it.
pub fn write_record(out: &mut impl Write, record: &[u8]) -> io::Result<()> {
    write_count(out, record.len())?;
    out.write_all(record)
}

/// Sets the references of a record, as `raw` gives it. They are the places in the header of the
/// contig of the read and of the contig of its mate, or nothing.
pub fn set_references(record: &mut [u8], reference: Option<usize>, mate: Option<usize>) {
    if record.len() >= FIXED {
        record[..4].copy_from_slice(&id(reference).to_le_bytes());
        record[20..24].copy_from_slice(&id(mate).to_le_bytes());
    }
}

/// Takes the bases and the qualities out of a record that are not in a region or next to it. The
/// bases become N and the qualities 0, which need almost no space in a compressed file. The read
/// keeps its place, its length and its CIGAR. The tag MM counts the bases that can have a
/// modification, so these bases stay.
pub fn clear_outside(record: &mut [u8], alignment: &Alignment, region: Region) {
    let name = record.get(8).copied().map(usize::from);
    let operations = record.get(12..14).map(|at| [at[0], at[1]]);
    let (Some(name), Some(operations)) = (name, operations) else {
        return;
    };
    let count = alignment.bases.len();
    let bases = FIXED + name + 4 * usize::from(u16::from_le_bytes(operations));
    let qualities = bases + count.div_ceil(2);
    if record.len() < qualities + count {
        return;
    }
    let (_, rest) = record.split_at_mut(bases);
    let (packed, rest) = rest.split_at_mut(qualities - bases);
    let qualities = &mut rest[..count];
    let is_reverse = alignment.has(REVERSE);
    let codes = alignment.tags.mods.codes.iter();
    let counted: Vec<u8> = codes
        .map(|code| modification::aligned(code.base, is_reverse))
        .collect();
    let inside = inside(alignment, region);
    for (index, base) in alignment.bases.iter().enumerate() {
        if !inside.contains(&index) && !counted.contains(&base.to_ascii_uppercase()) {
            packed[index / 2] |= if index % 2 == 0 { 0xF0 } else { 0x0F };
        }
    }
    // Records without qualities have 255 at the first base.
    if qualities.first().is_some_and(|quality| *quality != 0xFF) {
        qualities[..inside.start].fill(0);
        qualities[inside.end..].fill(0);
    }
}

/// The bases of a read that a region or a place next to it has, also in insertions there.
fn inside(alignment: &Alignment, region: Region) -> std::ops::Range<usize> {
    let window = Region::between(region.start().saturating_sub(1), region.end() + 1);
    let (mut at, mut index) = (alignment.start, 0);
    let mut found: Option<std::ops::Range<usize>> = None;
    for &(op, length) in &alignment.cigar {
        let (block, count) = (Region::between(at, at + u64::from(length)), length as usize);
        let place = |position: u64| index + (position - at) as usize;
        let part = if op.consumes_reference() && op.consumes_read() {
            let own = block.intersection(window);
            own.map(|own| place(own.start())..place(own.end()))
        } else {
            let is_near = op == Op::Insertion && (window.start()..=window.end()).contains(&at);
            is_near.then_some(index..index + count)
        };
        if let Some(part) = part {
            found = Some(found.map_or(part.start, |found| found.start)..part.end);
        }
        if op.consumes_reference() {
            at = block.end();
        }
        if op.consumes_read() {
            index += count;
        }
    }
    found.unwrap_or(0..0)
}

/// The bytes of the record of an alignment, as `raw` gives them. `aux` holds the tags as BAM
/// holds them. A CIGAR of more than 65,535 operations goes in the tag CG, as htslib writes it.
/// Nothing for a name of more than 254 bytes, or for more bases than a record holds.
pub fn encode(reference: Option<usize>, alignment: &Alignment, aux: &[u8]) -> Option<Vec<u8>> {
    let name = u8::try_from(alignment.name.len() + 1).ok()?;
    let length = i32::try_from(alignment.bases.len()).ok()?;
    let start = i32::try_from(alignment.start).ok()?;
    let words: Vec<u32> = alignment
        .cigar
        .iter()
        .map(|(op, count)| {
            count << 4 | OPS.iter().position(|known| known == op).unwrap_or(0) as u32
        })
        .collect();
    let long = words.len() > usize::from(u16::MAX);
    let placeholder;
    let cigar: &[u32] = if long {
        // A soft clip of all the bases and a skip of the span, which htslib reads as "see CG".
        let span = u32::try_from(alignment.end() - alignment.start).ok()?;
        placeholder = [
            u32::try_from(alignment.bases.len()).ok()? << 4 | 4,
            span << 4 | 3,
        ];
        &placeholder
    } else {
        &words
    };
    let operations = u16::try_from(cigar.len()).ok()?;
    let mut out = Vec::new();
    out.extend(id(reference).to_le_bytes());
    out.extend(start.to_le_bytes());
    out.extend([name, alignment.mapq]);
    out.extend(bin_of(alignment.start, alignment.end()).to_le_bytes());
    out.extend(operations.to_le_bytes());
    out.extend(alignment.flags.to_le_bytes());
    out.extend(length.to_le_bytes());
    let mate = alignment.mate;
    out.extend(id(mate.map(|mate| mate.contig)).to_le_bytes());
    let mate_start = mate.and_then(|mate| i32::try_from(mate.start).ok());
    out.extend(mate_start.unwrap_or(-1).to_le_bytes());
    let insert = mate.and_then(|mate| i32::try_from(mate.insert).ok());
    out.extend(insert.unwrap_or(0).to_le_bytes());
    out.extend(alignment.name.as_bytes());
    out.push(0);
    for word in cigar {
        out.extend(word.to_le_bytes());
    }
    let code = |base: u8| {
        let base = base.to_ascii_uppercase();
        CODES.iter().position(|known| *known == base).unwrap_or(15) as u8
    };
    for pair in alignment.bases.chunks(2) {
        out.push(code(pair[0]) << 4 | pair.get(1).map_or(0, |base| code(*base)));
    }
    if alignment.qualities.len() == alignment.bases.len() {
        out.extend(&alignment.qualities);
    } else {
        out.extend(std::iter::repeat_n(0xFF, alignment.bases.len()));
    }
    out.extend(aux);
    if long {
        out.extend(b"CGBI");
        out.extend(u32::try_from(words.len()).ok()?.to_le_bytes());
        for word in &words {
            out.extend(word.to_le_bytes());
        }
    }
    Some(out)
}

/// The place of a contig in a header as a record holds it, with -1 for none.
fn id(place: Option<usize>) -> i32 {
    place
        .and_then(|place| i32::try_from(place).ok())
        .unwrap_or(-1)
}

/// The bin of the bases from `start` to `end` in the index of a BAM file, as the SAM
/// specification computes it.
fn bin_of(start: u64, end: u64) -> u16 {
    let last = end.max(start + 1) - 1;
    for (shift, first) in [(14, 4_681), (17, 585), (20, 73), (23, 9), (26, 1)] {
        if start >> shift == last >> shift {
            return u16::try_from(first + (start >> shift)).unwrap_or(0);
        }
    }
    0
}

fn write_count(out: &mut impl Write, count: usize) -> io::Result<()> {
    let count = i32::try_from(count).map_err(|_| io::Error::other(bad()))?;
    out.write_all(&count.to_le_bytes())
}

struct Fields<'a> {
    bytes: &'a [u8],
    at: usize,
}

impl<'a> Fields<'a> {
    fn take(&mut self, size: usize) -> Result<&'a [u8], Error> {
        let part = self.bytes.get(self.at..self.at + size).ok_or_else(bad)?;
        self.at += size;
        Ok(part)
    }
}

pub(crate) fn decode(bytes: &[u8]) -> Result<(i32, Alignment), Error> {
    let int =
        |at: usize| i32::from_le_bytes([bytes[at], bytes[at + 1], bytes[at + 2], bytes[at + 3]]);
    let short = |at: usize| u16::from_le_bytes([bytes[at], bytes[at + 1]]);
    let length = usize::try_from(int(16)).map_err(|_| bad())?;
    let mut fields = Fields { bytes, at: FIXED };
    let name = fields.take(usize::from(bytes[8]))?;
    let name = String::from_utf8_lossy(name.strip_suffix(&[0]).unwrap_or(name)).into_owned();
    let (operations, _) = fields.take(usize::from(short(12)) * 4)?.as_chunks::<4>();
    let cigar = operations
        .iter()
        .map(|operation| {
            let value = u32::from_le_bytes(*operation);
            let op = OPS.get((value & 0xF) as usize).ok_or_else(bad)?;
            Ok((*op, value >> 4))
        })
        .collect::<Result<_, Error>>()?;
    let cigar = long_cigar(cigar, length, || &bytes[fields.at..]);
    let flags = short(14);
    if !fits(&cigar, length, flags) {
        return Err(bad());
    }
    let packed = fields.take(length.div_ceil(2))?;
    let bases: Vec<u8> = (0..length)
        .map(|index| {
            let byte = packed[index / 2];
            let nibble = if index % 2 == 0 {
                byte >> 4
            } else {
                byte & 0xF
            };
            CODES[usize::from(nibble)]
        })
        .collect();
    let qualities = fields.take(length)?;
    let qualities = if qualities.first() == Some(&0xFF) {
        Vec::new()
    } else {
        qualities.to_vec()
    };
    let mate = usize::try_from(int(20))
        .ok()
        .zip(u64::try_from(int(24)).ok())
        .map(|(contig, start)| Mate {
            contig,
            start,
            insert: i64::from(int(28)),
        });
    let clipped = cigar.iter().any(|(op, _)| *op == Op::HardClip);
    let tags = tags(&bytes[fields.at..], &bases, flags & REVERSE != 0, clipped);
    let alignment = Alignment {
        name,
        start: u64::try_from(int(4)).unwrap_or(0),
        flags,
        mapq: bytes[9],
        cigar,
        bases,
        qualities,
        mate,
        tags,
    };
    Ok((int(0), alignment))
}

/// Whether a CIGAR reads as many bases as the read has, as htslib checks. An unmapped read and a
/// read without bases have nothing to check.
fn fits(cigar: &[(Op, u32)], length: usize, flags: u16) -> bool {
    if cigar.is_empty() || length == 0 || flags & UNMAPPED != 0 {
        return true;
    }
    let read: u64 = cigar
        .iter()
        .filter(|(op, _)| op.consumes_read())
        .map(|(_, count)| u64::from(*count))
        .sum();
    read == length as u64
}

fn integer(kind: u8, value: &[u8]) -> Option<i64> {
    let pair = || [value[0], value[1]];
    let quad = || [value[0], value[1], value[2], value[3]];
    Some(match kind {
        b'c' => i64::from(value[0].cast_signed()),
        b'C' => i64::from(value[0]),
        b's' => i64::from(i16::from_le_bytes(pair())),
        b'S' => i64::from(u16::from_le_bytes(pair())),
        b'i' => i64::from(i32::from_le_bytes(quad())),
        b'I' => i64::from(u32::from_le_bytes(quad())),
        _ => return None,
    })
}

fn long_cigar<'a>(
    cigar: Vec<(Op, u32)>,
    length: usize,
    rest: impl FnOnce() -> &'a [u8],
) -> Vec<(Op, u32)> {
    let [(Op::SoftClip, clipped), (Op::Skip, _)] = cigar.as_slice() else {
        return cigar;
    };
    if *clipped as usize != length {
        return cigar;
    }
    let rest = rest();
    let aux = rest.get(length.div_ceil(2) + length..).unwrap_or_default();
    let mut real = None;
    walk(aux, |key, kind, value| {
        if key == *b"CG"
            && kind == b'B'
            && let [b'I', _, _, _, _, words @ ..] = value
        {
            real = words
                .as_chunks::<4>()
                .0
                .iter()
                .map(|word| {
                    let value = u32::from_le_bytes(*word);
                    OPS.get((value & 0xF) as usize).map(|op| (*op, value >> 4))
                })
                .collect();
        }
    });
    real.unwrap_or(cigar)
}

/// The longest text of a tag that a read keeps for its card.
const TAG_TEXT: usize = 160;
/// Tags that genie shows in other ways, which are modifications and the other parts of split
/// reads.
const SHOWN_ELSEWHERE: [[u8; 2]; 6] = [*b"MM", *b"Mm", *b"ML", *b"Ml", *b"MN", *b"SA"];

/// The value of a small tag as text, from a character, a number or a short string.
fn small(kind: u8, value: &[u8]) -> Option<String> {
    match kind {
        b'A' => value.first().map(|letter| char::from(*letter).to_string()),
        b'f' => Some(f32::from_le_bytes([value[0], value[1], value[2], value[3]]).to_string()),
        b'Z' => {
            let text = value.strip_suffix(&[0]).unwrap_or(value);
            (text.len() <= TAG_TEXT).then(|| String::from_utf8_lossy(text).into_owned())
        }
        _ => integer(kind, value).map(|number| number.to_string()),
    }
}

pub(crate) fn tags(aux: &[u8], bases: &[u8], reverse: bool, clipped: bool) -> Tags {
    let mut tags = Tags::default();
    let (mut mm, mut ml, mut mn) = (None, None, None);
    walk(aux, |key, kind, value| {
        if !SHOWN_ELSEWHERE.contains(&key)
            && let Some(text) = small(kind, value)
        {
            tags.all.push((key, text));
        }
        match key {
            [b'H', b'P'] => tags.phase = integer(kind, value),
            [b'R', b'G'] if kind == b'Z' => {
                let text = value.strip_suffix(&[0]).unwrap_or(value);
                tags.group = Some(String::from_utf8_lossy(text).into_owned());
            }
            [b'S', b'A'] if kind == b'Z' => {
                let text = value.strip_suffix(&[0]).unwrap_or(value);
                tags.parts = parts(&String::from_utf8_lossy(text));
            }
            [b'X', b'S'] if kind == b'A' => tags.xs = strand(value),
            [b't', b's'] if kind == b'A' => tags.ts = strand(value),
            [b'M', b'M' | b'm'] if kind == b'Z' => {
                mm = Some(value.strip_suffix(&[0]).unwrap_or(value));
            }
            [b'M', b'L' | b'l'] if kind == b'B' => {
                if let [b'C', _, _, _, _, chances @ ..] = value {
                    ml = Some(chances);
                }
            }
            [b'M', b'N'] => mn = integer(kind, value),
            _ => {}
        }
    });
    let fits = mn.map_or(!clipped, |length| {
        usize::try_from(length).ok() == Some(bases.len())
    });
    if let (Some(mm), Some(ml), true) = (mm, ml, fits) {
        tags.mods = modification::parse(&String::from_utf8_lossy(mm), ml, bases, reverse);
    }
    tags
}

fn strand(value: &[u8]) -> Option<Strand> {
    match value.first() {
        Some(b'+') => Some(Strand::Forward),
        Some(b'-') => Some(Strand::Reverse),
        _ => None,
    }
}

fn walk<'a>(mut aux: &'a [u8], mut each: impl FnMut([u8; 2], u8, &'a [u8])) {
    while let [first, second, kind, rest @ ..] = aux {
        let size = match kind {
            b'A' | b'c' | b'C' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' | b'f' => 4,
            b'Z' | b'H' => rest
                .iter()
                .position(|byte| *byte == 0)
                .map_or(rest.len(), |end| end + 1),
            b'B' => {
                let [sub, a, b, c, d, ..] = rest else {
                    break;
                };
                let width = match sub {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => break,
                };
                5 + u32::from_le_bytes([*a, *b, *c, *d]) as usize * width
            }
            _ => break,
        };
        let Some(value) = rest.get(..size) else {
            break;
        };
        each([*first, *second], *kind, value);
        aux = &rest[size..];
    }
}

fn word(reader: &mut impl Read) -> io::Result<u32> {
    let mut bytes = [0; 4];
    reader.read_exact(&mut bytes)?;
    Ok(u32::from_le_bytes(bytes))
}

fn count(reader: &mut impl Read) -> Result<usize, Error> {
    usize::try_from(word(reader)?.cast_signed()).map_err(|_| bad())
}

fn bad() -> Error {
    Error::Invalid(Reason::BadRecord)
}

#[cfg(test)]
pub mod tests {
    use std::io::Cursor;

    use genie_core::alignment::{Alignment, Op};
    use genie_core::{Region, Strand};

    use super::{FIXED, Place, header, place, query, raw, record, samples};
    use crate::{
        Error, Reason,
        bai::{Index, tests::index},
        bgzf::{
            Bgzf,
            tests::{block, file},
        },
        tabix::tests::Bins,
    };

    const CODES: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

    fn int(value: usize) -> [u8; 4] {
        i32::try_from(value).unwrap().to_le_bytes()
    }

    pub fn head(references: &[(&str, u32)]) -> Vec<u8> {
        headed(b"@HD\tVN:1.6\tSO:coordinate\n", references)
    }

    fn headed(text: &[u8], references: &[(&str, u32)]) -> Vec<u8> {
        let mut bytes = b"BAM\x01".to_vec();
        bytes.extend(int(text.len()));
        bytes.extend(text);
        bytes.extend(int(references.len()));
        for (name, length) in references {
            bytes.extend(int(name.len() + 1));
            bytes.extend(name.as_bytes());
            bytes.push(0);
            bytes.extend(length.to_le_bytes());
        }
        bytes
    }

    fn body(start: i32, name: &str, flags: u16, cigar: &[(u32, u32)], bases: &str) -> Vec<u8> {
        let mut body = Vec::new();
        body.extend(0_i32.to_le_bytes());
        body.extend(start.to_le_bytes());
        body.push(u8::try_from(name.len() + 1).unwrap());
        body.push(60);
        body.extend(0_u16.to_le_bytes());
        body.extend(u16::try_from(cigar.len()).unwrap().to_le_bytes());
        body.extend(flags.to_le_bytes());
        body.extend(int(bases.len()));
        body.extend((-1_i32).to_le_bytes());
        body.extend((-1_i32).to_le_bytes());
        body.extend(0_i32.to_le_bytes());
        body.extend(name.as_bytes());
        body.push(0);
        for (length, op) in cigar {
            body.extend((length << 4 | op).to_le_bytes());
        }
        let code = |base: &u8| CODES.iter().position(|known| known == base).unwrap() as u8;
        for pair in bases.as_bytes().chunks(2) {
            body.push(code(&pair[0]) << 4 | pair.get(1).map_or(0, code));
        }
        body
    }

    fn sized(mut body: Vec<u8>) -> Vec<u8> {
        body.extend(b"NMC\x00");
        let mut bytes = int(body.len()).to_vec();
        bytes.extend(body);
        bytes
    }

    pub fn read(start: i32, name: &str, flags: u16, cigar: &[(u32, u32)], bases: &str) -> Vec<u8> {
        let mut body = body(start, name, flags, cigar, bases);
        body.extend(bases.bytes().map(|_| 30));
        sized(body)
    }

    fn alignment(
        start: u64,
        name: &str,
        flags: u16,
        cigar: Vec<(Op, u32)>,
        bases: &str,
    ) -> Alignment {
        Alignment {
            name: name.to_owned(),
            start,
            flags,
            mapq: 60,
            cigar,
            bases: bases.as_bytes().to_vec(),
            qualities: vec![30; bases.len()],
            mate: None,
            tags: genie_core::alignment::Tags {
                all: vec![(*b"NM", "0".to_owned())],
                ..genie_core::alignment::Tags::default()
            },
        }
    }

    /// The bases and the qualities of a record after the ones outside a region are gone.
    fn cleared(alignment: &Alignment, region: (u64, u64), aux: &[u8]) -> (String, Vec<u8>) {
        let mut record = super::encode(Some(0), alignment, aux).unwrap();
        let tags = record.split_off(record.len() - aux.len());
        super::clear_outside(&mut record, alignment, Region::between(region.0, region.1));
        record.extend(tags);
        let mut bytes = Vec::new();
        super::write_record(&mut bytes, &record).unwrap();
        let read = super::record(&mut bytes.as_slice(), &mut Vec::new());
        let (_, read) = read.unwrap().unwrap();
        assert_eq!((read.start, &read.name), (alignment.start, &alignment.name));
        assert_eq!(read.cigar, alignment.cigar);
        (String::from_utf8(read.bases).unwrap(), read.qualities)
    }

    /// The bases next to a region stay, because a view can show a part of them.
    #[test]
    fn records_can_have_the_bases_of_a_region_only() {
        let read = |cigar: Vec<(Op, u32)>, bases| alignment(100, "read", 0, cigar, bases);
        let of = |alignment: &Alignment, start, end| {
            let (bases, qualities) = cleared(alignment, (start, end), b"");
            let kept = bases.bytes().map(|base| if base == b'N' { 0 } else { 30 });
            assert_eq!(qualities, kept.collect::<Vec<u8>>());
            bases
        };
        let plain = read(vec![(Op::Match, 9)], "ACGTACGTA");
        assert_eq!(of(&plain, 104, 106), "NNNTACGNN");
        assert_eq!(of(&plain, 101, 103), "ACGTNNNNN");
        assert_eq!(of(&plain, 0, 101), "ACNNNNNNN");
        assert_eq!(of(&plain, 108, 200), "NNNNNNNTA");
        assert_eq!(of(&plain, 0, 500), "ACGTACGTA");
        assert_eq!(of(&plain, 200, 300), "NNNNNNNNN");
        assert_eq!(of(&plain, 109, 120), "NNNNNNNNA");
        assert_eq!(of(&plain, 110, 120), "NNNNNNNNN");
        // Clips, deletions, skips and insertions move the bases.
        let clipped = read(
            vec![
                (Op::HardClip, 5),
                (Op::SoftClip, 2),
                (Op::Match, 2),
                (Op::Deletion, 10),
                (Op::Equal, 2),
                (Op::Skip, 100),
                (Op::Diff, 2),
                (Op::SoftClip, 1),
            ],
            "ACGTACGTA",
        );
        assert_eq!(of(&clipped, 112, 113), "NNNNACNNN");
        assert_eq!(of(&clipped, 104, 106), "NNNNNNNNN");
        assert_eq!(of(&clipped, 101, 113), "NNGTACNNN");
        assert_eq!(of(&clipped, 213, 220), "NNNNNNGTN");
        // Two bases are before the insertion, and it is between the places 101 and 102.
        let long = read(
            vec![(Op::Match, 2), (Op::Insertion, 3), (Op::Match, 4)],
            "ACGTACGTA",
        );
        assert_eq!(of(&long, 100, 101), "ACGTANNNN");
        assert_eq!(of(&long, 103, 104), "NNGTACGTN");
        assert_eq!(of(&long, 104, 105), "NNNNNNGTA");
        assert_eq!(of(&long, 90, 99), "NNNNNNNNN");
    }

    /// A record without qualities stays without them, and a short record stays as it is.
    #[test]
    fn records_without_qualities_have_none_after_a_cut() {
        let mut read = alignment(100, "read", 0, vec![(Op::Match, 4)], "ACGT");
        read.qualities.clear();
        let (bases, qualities) = cleared(&read, (102, 103), b"");
        assert_eq!((bases.as_str(), &qualities[..]), ("NCGT", &[][..]));
        let whole = super::encode(Some(0), &read, b"").unwrap();
        for size in [0, 9, 13, whole.len() - 1] {
            let mut short = whole[..size].to_vec();
            super::clear_outside(&mut short, &read, Region::between(0, 10));
            assert_eq!(short, whole[..size]);
        }
        let none = alignment(100, "read", 0, vec![(Op::Match, 4)], "");
        assert_eq!(cleared(&none, (0, 10), b""), (String::new(), Vec::new()));
    }

    /// The tag MM counts the bases from the start of the molecule, so these bases stay.
    #[test]
    fn records_keep_the_bases_that_their_modifications_count() {
        let bases = "ACGTCGACCG";
        for (flags, kept) in [(0, "NCNNCGACCN"), (0x10, "NNGNNGANNG")] {
            let mut read = alignment(100, "mods", flags, vec![(Op::Match, 10)], bases);
            let mm =
                genie_core::modification::parse("C+m?,0,1;", &[200, 30], b"ACGTCGACCG", flags > 0);
            read.tags.mods = mm;
            assert_eq!(cleared(&read, (106, 106), b"").0, kept, "{flags}");
        }
    }

    /// A scan gives the reads of one contig that touch a region, with the bytes of each record.
    #[test]
    fn scans_give_the_reads_of_a_region() {
        let mut bytes = head(&[("chr1", 1_000), ("chr2", 1_000)]);
        let on = |contig: i32, start, name| {
            let mut record = read(start, name, 0, &[(4, 0)], "ACGT");
            record[4..8].copy_from_slice(&contig.to_le_bytes());
            record
        };
        let records = [
            on(0, 100, "a"),
            on(0, 200, "b"),
            on(1, 100, "c"),
            on(1, 107, "d"),
            on(-1, 100, "e"),
        ];
        bytes.extend(records.concat());
        let found = |contig: &str, region| {
            let mut names = Vec::new();
            let mut sizes = 0;
            let header = super::scan(
                &mut bytes.as_slice(),
                contig,
                region,
                |record, alignment| {
                    names.push(alignment.name);
                    sizes += record.len() + 4;
                    Ok(())
                },
            );
            assert_eq!(header.unwrap().references.len(), 2);
            (names.concat(), sizes)
        };
        let size = records[0].len();
        assert_eq!(
            found("chr1", Region::between(0, 1_000)),
            ("ab".to_owned(), 2 * size)
        );
        assert_eq!(
            found("chr1", Region::between(103, 150)),
            ("a".to_owned(), size)
        );
        assert_eq!(
            found("chr2", Region::between(0, 107)),
            ("c".to_owned(), size)
        );
        assert_eq!(
            found("chr2", Region::between(104, 108)),
            ("d".to_owned(), size)
        );
        assert_eq!(found("chr3", Region::between(0, 1_000)), (String::new(), 0));
    }

    #[test]
    fn small_tags_keep_their_text_and_long_or_shown_ones_stay_out() {
        let mut aux = Vec::new();
        aux.extend(b"NMC\x03");
        aux.extend(b"XSA+");
        aux.extend(b"ASs");
        aux.extend((-12_i16).to_le_bytes());
        aux.extend(b"ZFf");
        aux.extend(1.5_f32.to_le_bytes());
        aux.extend(b"CBZAAACCTG-1\x00");
        aux.extend(b"MMZC+m,0;\x00");
        aux.extend(b"MLBC\x01\x00\x00\x00\xC8");
        aux.extend(b"XLZ");
        aux.extend([b'x'; 200]);
        aux.push(0);
        aux.extend(b"HPi\x02\x00\x00\x00");
        let tags = super::tags(&aux, b"CA", false, false);
        let all: Vec<(String, &str)> = tags
            .all
            .iter()
            .map(|(name, value)| (String::from_utf8_lossy(name).into_owned(), value.as_str()))
            .collect();
        let expected = [
            ("NM", "3"),
            ("XS", "+"),
            ("AS", "-12"),
            ("ZF", "1.5"),
            ("CB", "AAACCTG-1"),
            ("HP", "2"),
        ];
        let expected: Vec<(String, &str)> = expected
            .iter()
            .map(|(name, value)| ((*name).to_owned(), *value))
            .collect();
        assert_eq!(all, expected);
        assert_eq!(tags.get(*b"CB"), Some("AAACCTG-1"));
        assert_eq!(tags.phase, Some(2));
    }

    #[test]
    fn places_records_like_samtools() {
        let cigar = [
            (5, 4),
            (10, 0),
            (3, 2),
            (2, 1),
            (4, 3),
            (6, 7),
            (1, 8),
            (7, 5),
        ];
        let bases = "ACGTACGTACGTACGTACGTACGT";
        let mut bytes = Cursor::new(read(100, "a", 0, &cigar, bases));
        let mut buffer = Vec::new();
        assert!(raw(&mut bytes, &mut buffer).unwrap());
        let mapped = Place {
            reference: Some(0),
            start: 100,
            end: 124,
            mapped: true,
        };
        assert_eq!(place(&buffer).unwrap(), mapped);
        assert!(!raw(&mut bytes, &mut buffer).unwrap());
        let unmapped = read(100, "b", 4, &cigar, bases);
        let found = place(&unmapped[4..]).unwrap();
        assert_eq!((found.end, found.mapped), (101, false));
        let mut unplaced = read(-1, "c", 4, &[], "AC");
        unplaced[4..8].copy_from_slice(&(-1_i32).to_le_bytes());
        assert_eq!(place(&unplaced[4..]).unwrap().reference, None);
    }

    #[test]
    fn reads_the_reference_list() {
        let bytes = head(&[("chr1", 1_000), ("chr2", 500)]);
        let header = header(&mut Cursor::new(bytes)).unwrap();
        assert_eq!(
            header.references,
            [("chr1".to_owned(), 1_000), ("chr2".to_owned(), 500)]
        );
    }

    #[test]
    fn samples_come_from_the_read_groups_once_each_in_order() {
        let text = "@HD\tVN:1.6\n@RG\tID:a\tSM:NA12878\tPL:ILLUMINA\n@RG\tID:b\tSM:NA12878\n\
                    @RG\tID:c\tPL:ONT\n@CO\tSM:no\n@RG\tID:d\tSM:HG002\0\0";
        assert_eq!(samples(text), ["NA12878", "HG002"]);
        let bytes = headed(text.as_bytes(), &[("chr1", 1_000)]);
        let header = header(&mut Cursor::new(bytes)).unwrap();
        assert_eq!(header.samples, ["NA12878", "HG002"]);
        assert_eq!(header.references, [("chr1".to_owned(), 1_000)]);
        assert_eq!(samples("@HD\tVN:1.6\n"), Vec::<String>::new());
    }

    #[test]
    fn rejects_other_files() {
        let result = header(&mut Cursor::new(b"BAI\x01\0\0\0\0".to_vec()));
        assert!(matches!(result, Err(Error::Invalid(Reason::NotBam))));
    }

    #[test]
    fn long_cigars_come_from_the_cg_tag() {
        let bases = "ACGTACGTACGTACGTA";
        let mut long = body(40, "long", 0, &[(17, 4), (15, 3)], bases);
        long.extend(bases.bytes().map(|_| 30));
        long.extend(b"CGBI");
        long.extend(3_u32.to_le_bytes());
        for (length, op) in [(10_u32, 0_u32), (2, 1), (5, 0)] {
            long.extend((length << 4 | op).to_le_bytes());
        }
        let mut reader = Cursor::new(sized(long));
        let (_, read) = record(&mut reader, &mut Vec::new()).unwrap().unwrap();
        let expected = [(Op::Match, 10), (Op::Insertion, 2), (Op::Match, 5)];
        assert_eq!(read.cigar, expected);
        let mut short = body(40, "short", 0, &[(17, 0)], bases);
        short.extend(bases.bytes().map(|_| 30));
        short.extend(b"CGBI");
        short.extend(1_u32.to_le_bytes());
        short.extend((5_u32 << 4).to_le_bytes());
        let mut reader = Cursor::new(sized(short));
        let (_, read) = record(&mut reader, &mut Vec::new()).unwrap().unwrap();
        assert_eq!(read.cigar, [(Op::Match, 17)]);
    }

    #[test]
    fn cigars_that_do_not_fit_the_bases_are_errors() {
        let decoded = |bytes: Vec<u8>| record(&mut Cursor::new(bytes), &mut Vec::new());
        let fits = read(40, "fits", 0, &[(4, 0), (2, 1)], "ACGTAC");
        assert!(decoded(fits).unwrap().is_some());
        let damaged = read(
            40,
            "damaged",
            0,
            &[(34_603_008, 1), (201_326_592, 0)],
            "ACGTAC",
        );
        assert!(decoded(damaged).is_err());
        let unmapped = read(40, "unmapped", 4, &[(10, 0)], "ACGTAC");
        assert!(decoded(unmapped).unwrap().is_some());
        let without_bases = read(40, "star", 0, &[(10, 0)], "");
        assert!(decoded(without_bases).unwrap().is_some());
    }

    #[test]
    fn split_parts_come_from_the_sa_tag() {
        let bases = "ACGTACGTAC";
        let mut split = body(40, "split", 0, &[(6, 0), (4, 4)], bases);
        split.extend(bases.bytes().map(|_| 30));
        split.extend(b"SAZchr2,1234,+,6S4M,60,0;\0");
        let mut reader = Cursor::new(sized(split));
        let (_, read) = record(&mut reader, &mut Vec::new()).unwrap().unwrap();
        let parts: Vec<(&str, u64)> = read
            .tags
            .parts
            .iter()
            .map(|part| (part.contig.as_str(), part.start))
            .collect();
        assert_eq!(parts, [("chr2", 1233)]);
    }

    #[test]
    fn splice_strands_come_from_the_xs_and_ts_tags() {
        let bases = "ACGTACGTAC";
        let mut spliced = body(40, "xs", 0, &[(5, 0), (100, 3), (5, 0)], bases);
        spliced.extend(bases.bytes().map(|_| 30));
        spliced.extend(b"XSA-tsA+");
        let mut reader = Cursor::new(sized(spliced));
        let (_, read) = record(&mut reader, &mut Vec::new()).unwrap().unwrap();
        assert_eq!(
            (read.tags.xs, read.tags.ts),
            (Some(Strand::Reverse), Some(Strand::Forward))
        );
    }

    #[test]
    fn base_modifications_come_from_the_mm_and_ml_tags() {
        let bases = "ACGTCGACCG";
        let tagged = |flags: u16, cigar: &[(u32, u32)], extra: &[u8]| {
            let mut bytes = body(40, "mods", flags, cigar, bases);
            bytes.extend(bases.bytes().map(|_| 30));
            bytes.extend(b"MMZC+m?,0,1;\0MLBC");
            bytes.extend(2_u32.to_le_bytes());
            bytes.extend([200, 30]);
            bytes.extend(extra);
            let mut reader = Cursor::new(sized(bytes));
            let (_, read) = record(&mut reader, &mut Vec::new()).unwrap().unwrap();
            read.tags
                .mods
                .calls
                .iter()
                .map(|call| (call.at, call.chance))
                .collect::<Vec<_>>()
        };
        assert_eq!(tagged(0, &[(10, 0)], b""), [(1, 200), (7, 30)]);
        assert_eq!(tagged(0x10, &[(10, 0)], b""), [(2, 30), (9, 200)]);
        assert_eq!(tagged(0, &[(5, 5), (10, 0)], b""), []);
        let length = b"MNi\x0a\0\0\0";
        assert_eq!(tagged(0, &[(5, 5), (10, 0)], length), [(1, 200), (7, 30)]);
        assert_eq!(tagged(0, &[(10, 0)], b"MNi\x0c\0\0\0"), []);
    }

    #[test]
    fn decodes_records_until_the_end() {
        let mut bytes = read(
            99,
            "r1",
            0x10,
            &[(5, 0), (2, 1), (3, 2), (4, 0)],
            "ACGTNACGTNA",
        );
        let mut plain = body(7, "r2", 0, &[(3, 0)], "GGT");
        plain.extend([0xFF; 3]);
        bytes.extend(sized(plain));
        let mut reader = Cursor::new(bytes);
        let mut buffer = Vec::new();
        let cigar = vec![
            (Op::Match, 5),
            (Op::Insertion, 2),
            (Op::Deletion, 3),
            (Op::Match, 4),
        ];
        assert_eq!(
            record(&mut reader, &mut buffer).unwrap(),
            Some((0, alignment(99, "r1", 0x10, cigar, "ACGTNACGTNA")))
        );
        let (_, second) = record(&mut reader, &mut buffer).unwrap().unwrap();
        assert_eq!(second.bases, b"GGT");
        assert_eq!(second.qualities, []);
        assert_eq!(record(&mut reader, &mut buffer).unwrap(), None);
    }

    #[test]
    fn written_files_give_back_their_header_and_records() {
        let mut first = alignment(
            99,
            "r1",
            0x63,
            vec![(Op::Match, 4), (Op::Insertion, 1)],
            "ACGTN",
        );
        first.mate = Some(genie_core::alignment::Mate {
            contig: 1,
            start: 300,
            insert: -201,
        });
        let mut second = alignment(150, "r2", 0, vec![(Op::Match, 3)], "GGT");
        second.qualities = Vec::new();
        let records = [
            super::encode(Some(0), &first, b"NMC\x00").unwrap(),
            super::encode(Some(0), &second, b"NMC\x00").unwrap(),
        ];
        let mut bytes = Vec::new();
        let references = [("chr1".to_owned(), 1_000), ("chr2".to_owned(), 500)];
        super::write_header(&mut bytes, "@HD\tVN:1.6\n", &references).unwrap();
        for record in &records {
            super::write_record(&mut bytes, record).unwrap();
        }
        let mut reader = Cursor::new(bytes);
        assert_eq!(header(&mut reader).unwrap().references, references);
        let mut buffer = Vec::new();
        assert_eq!(
            super::record(&mut reader, &mut buffer).unwrap(),
            Some((0, first))
        );
        let found = place(&buffer).unwrap();
        assert_eq!((found.start, found.end), (99, 103));
        assert_eq!(
            super::record(&mut reader, &mut buffer).unwrap(),
            Some((0, second))
        );
        assert_eq!(super::record(&mut reader, &mut buffer).unwrap(), None);
        let mut moved = records[0].clone();
        super::set_references(&mut moved, Some(3), None);
        let (id, read) = super::decode(&moved).unwrap();
        assert_eq!((id, read.mate), (3, None));
        let long = alignment(5, &"n".repeat(255), 0, vec![(Op::Match, 1)], "A");
        assert!(super::encode(Some(0), &long, b"").is_none());
    }

    /// A record has space for 65,535 CIGAR operations. A longer CIGAR goes in the tag CG, as
    /// htslib writes it. In its place, the record has a soft clip of the bases and a skip of the
    /// span.
    #[test]
    fn written_records_keep_long_cigars_in_the_cg_tag() {
        let cigar: Vec<(Op, u32)> = (0..35_000)
            .flat_map(|_| [(Op::Match, 2), (Op::Deletion, 1)])
            .collect();
        let read = alignment(1_000, "long", 0, cigar, &"AC".repeat(35_000));
        let record = super::encode(Some(0), &read, b"NMC\x00").unwrap();
        let at = FIXED + read.name.len() + 1;
        let words: Vec<u32> = record[at..at + 8]
            .chunks(4)
            .map(|word| u32::from_le_bytes([word[0], word[1], word[2], word[3]]))
            .collect();
        assert_eq!(words, [70_000 << 4 | 4, 105_000 << 4 | 3]);
        assert_eq!(super::decode(&record).unwrap(), (0, read));

        let most: Vec<(Op, u32)> = [(Op::Match, 1), (Op::Deletion, 1)]
            .into_iter()
            .cycle()
            .take(65_535)
            .collect();
        let read = alignment(0, "most", 0, most, &"A".repeat(32_768));
        let record = super::encode(Some(0), &read, b"NMC\x00").unwrap();
        assert_eq!(record[12..14], [0xFF, 0xFF], "the number of operations");
        assert_eq!(super::decode(&record).unwrap(), (0, read));
    }

    /// A read without a mate has -1 for the contig and the start of its mate, and an insert size
    /// of 0.
    #[test]
    fn written_records_have_the_fields_of_the_sam_specification() {
        let read = alignment(16_380, "r1", 16, vec![(Op::Match, 10)], "ACGTACGTAC");
        let record = super::encode(Some(2), &read, b"").unwrap();
        let expected = [
            &2_i32.to_le_bytes()[..],
            &16_380_i32.to_le_bytes(),
            &[3, 60],
            &585_u16.to_le_bytes(),
            &1_u16.to_le_bytes(),
            &16_u16.to_le_bytes(),
            &10_i32.to_le_bytes(),
            &(-1_i32).to_le_bytes(),
            &(-1_i32).to_le_bytes(),
            &0_i32.to_le_bytes(),
        ]
        .concat();
        assert_eq!(record[..FIXED], expected);
    }

    /// The bins have 16 kb, 128 kb, 1 Mb, 8 Mb, 64 Mb and 512 Mb. A read goes in the smallest bin
    /// that holds all of it.
    #[test]
    fn bins_are_those_of_the_sam_specification() {
        for (start, end, bin) in [
            (0, 1, 4_681),
            (16_383, 16_384, 4_681),
            (16_384, 16_385, 4_682),
            // A read without a base on the reference has the bin of its start.
            (16_384, 16_384, 4_682),
            (536_870_911, 536_870_912, 37_448),
            (16_383, 16_385, 585),
            (131_071, 131_073, 73),
            (1_048_575, 1_048_577, 9),
            (8_388_607, 8_388_609, 1),
            (67_108_863, 67_108_865, 0),
        ] {
            assert_eq!(super::bin_of(start, end), bin, "{start}-{end}");
        }
    }

    #[test]
    fn queries_give_the_records_of_reads_with_their_bytes() {
        let head = head(&[("chr1", 1_000)]);
        let mut data = head.clone();
        let records: Vec<Vec<u8>> = [10, 100, 200]
            .iter()
            .map(|&start| read(start, &format!("r{start}"), 0, &[(10, 0)], "ACGTACGTAC"))
            .collect();
        for record in &records {
            data.extend(record);
        }
        let end = (block(&data).len() as u64) << 16;
        let bins: Bins = &[(4681, &[(head.len() as u64, end)])];
        let index = Index::read(Cursor::new(index(&[(bins, &[0])]))).unwrap();
        let mut reader = Bgzf::new(Cursor::new(file(&[&data])));
        let mut found = Vec::new();
        let region = Region::new(95, 205).unwrap();
        super::query_records(&index, &mut reader, 0, region, |bytes, read| {
            found.push((bytes.to_vec(), read.name));
            Ok(())
        })
        .unwrap();
        let expected: Vec<(Vec<u8>, String)> = records[1..]
            .iter()
            .zip(["r100", "r200"])
            .map(|(record, name)| (record[4..].to_vec(), name.to_owned()))
            .collect();
        assert_eq!(found, expected);
    }

    #[test]
    fn queries_reads_that_overlap_a_region() {
        let head = head(&[("chr1", 1_000)]);
        let mut data = head.clone();
        for start in [10, 100, 200] {
            data.extend(read(
                start,
                &format!("r{start}"),
                0,
                &[(10, 0)],
                "ACGTACGTAC",
            ));
        }
        let end = (block(&data).len() as u64) << 16;
        let bins: Bins = &[(4681, &[(head.len() as u64, end)])];
        let index = Index::read(Cursor::new(index(&[(bins, &[0])]))).unwrap();
        let mut reader = Bgzf::new(Cursor::new(file(&[&data])));
        let mut names = Vec::new();
        let region = Region::new(95, 205).unwrap();
        query(&index, &mut reader, 0, region, |read| {
            names.push(read.name);
            Ok(())
        })
        .unwrap();
        assert_eq!(names, ["r100", "r200"]);
    }
}
