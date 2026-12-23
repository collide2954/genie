//! CRAM records, from the data series of a slice, with mate links inside it, and the read
//! rebuilt from the reference and the read features.

use std::collections::HashMap;

use genie_core::Region;
use genie_core::alignment::{Alignment, Mate, Op, REVERSE, Tags};
use genie_core::modification::Modifications;

use super::bits::{Bits, LIMIT, bad};
use super::encoding::Streams;
use super::{Block, CORE, Compression, Cram, EXTERNAL, Fetch, Slice};
use crate::{Error, Reason, bam, md5};

const QUALITIES: i32 = 0x1;
const DETACHED: i32 = 0x2;
const DOWNSTREAM: i32 = 0x4;
const NO_SEQUENCE: i32 = 0x8;
const MATE_REVERSE: i32 = 0x1;
const MATE_UNMAPPED: i32 = 0x2;
const PAIRED: u16 = 0x1;
const UNMAPPED: u16 = 0x4;
const FLAG_MATE_UNMAPPED: u16 = 0x8;
const FLAG_MATE_REVERSE: u16 = 0x20;
const MULTIPLE: i32 = -2;

#[derive(Debug, Clone)]
enum Feature {
    Base(u8),
    Substitution(u8),
    Insertion(Vec<u8>),
    InsertedBase(u8),
    SoftClip(Vec<u8>),
    HardClip(u32),
    Padding(u32),
    Deletion(u32),
    Skip(u32),
    Bases(Vec<u8>),
    Quality,
}

#[derive(Debug, Clone)]
struct Raw {
    flags: u16,
    cf: i32,
    reference: i32,
    length: usize,
    position: i64,
    group: i32,
    name: Vec<u8>,
    mate_line: Option<usize>,
    mate_flags: i32,
    mate_reference: i32,
    mate_position: i64,
    tlen: Option<i64>,
    aux: Vec<u8>,
    features: Vec<(usize, Feature)>,
    mapq: u8,
    qualities: Vec<u8>,
    bases: Vec<u8>,
    end: i64,
}

impl Raw {
    fn mapped(&self) -> bool {
        self.flags & UNMAPPED == 0
    }
}

fn size(value: i32) -> Result<usize, Error> {
    usize::try_from(value).map_err(|_| bad())
}

fn length(value: i32) -> Result<u32, Error> {
    u32::try_from(value).map_err(|_| bad())
}

struct Series<'h, 'd> {
    header: &'h Compression,
    streams: Streams<'d>,
}

impl Series<'_, '_> {
    fn int(&mut self, key: [u8; 2]) -> Result<i32, Error> {
        let encoding = self.header.series.get(&key).ok_or_else(bad)?;
        encoding.int(&mut self.streams).ok_or_else(bad)
    }

    fn byte(&mut self, key: [u8; 2]) -> Result<u8, Error> {
        let encoding = self.header.series.get(&key).ok_or_else(bad)?;
        encoding.byte(&mut self.streams).ok_or_else(bad)
    }

    fn bytes(&mut self, key: [u8; 2]) -> Result<Vec<u8>, Error> {
        let encoding = self.header.series.get(&key).ok_or_else(bad)?;
        encoding.bytes(&mut self.streams).ok_or_else(bad)
    }

    /// Takes memory of `size` bytes from the room of the slice. More memory than the room is an
    /// error.
    fn claim(&mut self, size: usize) -> Result<(), Error> {
        if self.streams.claim(size) {
            Ok(())
        } else {
            Err(bad())
        }
    }

    fn run(&mut self, key: [u8; 2], count: usize) -> Result<Vec<u8>, Error> {
        (0..count).map(|_| self.byte(key)).collect()
    }
}

fn signed(value: usize) -> i64 {
    i64::try_from(value).unwrap_or(i64::MAX)
}

fn feature(series: &mut Series, code: u8) -> Result<Feature, Error> {
    Ok(match code {
        b'B' => {
            let base = series.byte(*b"BA")?;
            series.byte(*b"QS")?;
            Feature::Base(base)
        }
        b'X' => Feature::Substitution(series.byte(*b"BS")?),
        b'I' => Feature::Insertion(series.bytes(*b"IN")?),
        b'i' => Feature::InsertedBase(series.byte(*b"BA")?),
        b'S' => Feature::SoftClip(series.bytes(*b"SC")?),
        b'H' => Feature::HardClip(length(series.int(*b"HC")?)?),
        b'P' => Feature::Padding(length(series.int(*b"PD")?)?),
        b'D' => Feature::Deletion(length(series.int(*b"DL")?)?),
        b'N' => Feature::Skip(length(series.int(*b"RS")?)?),
        b'b' => Feature::Bases(series.bytes(*b"BB")?),
        b'q' => {
            series.bytes(*b"QQ")?;
            Feature::Quality
        }
        b'Q' => {
            series.byte(*b"QS")?;
            Feature::Quality
        }
        _ => return Err(bad()),
    })
}

/// The reference bases that a read covers, from its features.
fn reference_span(length: usize, features: &[(usize, Feature)]) -> i64 {
    let (mut read, mut span) = (0_usize, 0_i64);
    for (at, feature) in features {
        let before = at.saturating_sub(1);
        if before > read {
            span += signed(before - read);
            read = before;
        }
        match feature {
            Feature::Base(_) | Feature::Substitution(_) => {
                read += 1;
                span += 1;
            }
            Feature::Bases(bases) => {
                read += bases.len();
                span += signed(bases.len());
            }
            Feature::Insertion(bases) | Feature::SoftClip(bases) => read += bases.len(),
            Feature::InsertedBase(_) => read += 1,
            Feature::Deletion(count) | Feature::Skip(count) => span += i64::from(*count),
            Feature::HardClip(_) | Feature::Padding(_) | Feature::Quality => {}
        }
    }
    if length > read {
        span += signed(length - read);
    }
    span
}

fn tag_value(key: [u8; 3], mut value: Vec<u8>) -> Vec<u8> {
    let mut entry = key.to_vec();
    if matches!(key[2], b'Z' | b'H') && value.last() != Some(&0) {
        value.push(0);
    }
    entry.extend(value);
    entry
}

/// The records of a slice. All together, they take `room` bytes of memory or less. A read counts
/// with its bases and its qualities, which genie builds later.
fn raw_records(
    header: &Compression,
    slice: &Slice,
    blocks: &[Block],
    room: usize,
) -> Result<Vec<Raw>, Error> {
    let core = blocks
        .iter()
        .find(|block| block.content == CORE)
        .map_or(&[][..], |block| block.data.as_slice());
    let external: Vec<(i32, &[u8], usize)> = blocks
        .iter()
        .filter(|block| block.content == EXTERNAL)
        .map(|block| (block.id, block.data.as_slice(), 0))
        .collect();
    let mut series = Series {
        header,
        streams: Streams {
            core: Bits::new(core),
            external,
            room,
        },
    };
    // Do not reserve memory for the count of the slice header. A damaged header can give 2^31
    // records.
    let mut records = Vec::new();
    let mut last = slice.start;
    for index in 0..slice.records {
        series.claim(size_of::<Raw>())?;
        let flags = u16::try_from(series.int(*b"BF")?).map_err(|_| bad())?;
        let cf = series.int(*b"CF")?;
        let reference = if slice.reference == MULTIPLE {
            series.int(*b"RI")?
        } else {
            slice.reference
        };
        let length = size(series.int(*b"RL")?)?;
        series.claim(length.saturating_mul(2))?;
        let step = i64::from(series.int(*b"AP")?);
        let position = if header.delta {
            last += step;
            last
        } else {
            step
        };
        let group = series.int(*b"RG")?;
        let mut name = if header.names {
            series.bytes(*b"RN")?
        } else {
            Vec::new()
        };
        let mut record = Raw {
            flags,
            cf,
            reference,
            length,
            position,
            group,
            name: Vec::new(),
            mate_line: None,
            mate_flags: 0,
            mate_reference: -1,
            mate_position: 0,
            tlen: Some(0),
            aux: Vec::new(),
            features: Vec::new(),
            mapq: 0,
            qualities: Vec::new(),
            bases: Vec::new(),
            end: position,
        };
        if cf & DETACHED != 0 {
            record.mate_flags = series.int(*b"MF")?;
            if !header.names {
                name = series.bytes(*b"RN")?;
            }
            record.mate_reference = series.int(*b"NS")?;
            record.mate_position = i64::from(series.int(*b"NP")?);
            record.tlen = Some(i64::from(series.int(*b"TS")?));
        } else if cf & DOWNSTREAM != 0 {
            record.mate_line = Some(index + 1 + size(series.int(*b"NF")?)?);
            record.tlen = None;
        }
        record.name = name;
        tags_and_bases(&mut series, &mut record)?;
        records.push(record);
    }
    Ok(records)
}

/// The tags of a record, then its read features, mapping quality and qualities when it is
/// mapped. When it is not mapped, its bases and qualities come after the tags.
fn tags_and_bases(series: &mut Series, record: &mut Raw) -> Result<(), Error> {
    let header = series.header;
    let line = size(series.int(*b"TL")?)?;
    for key in header.dictionary.get(line).ok_or_else(bad)? {
        let id = (i32::from(key[0]) << 16) | (i32::from(key[1]) << 8) | i32::from(key[2]);
        let encoding = header.tags.get(&id).ok_or_else(bad)?;
        series.claim(key.len() + 1)?;
        let value = encoding.bytes(&mut series.streams).ok_or_else(bad)?;
        record.aux.extend(tag_value(*key, value));
    }
    let (cf, length) = (record.cf, record.length);
    if record.mapped() {
        let mut at = 0;
        for _ in 0..series.int(*b"FN")? {
            let kind = series.byte(*b"FC")?;
            at += size(series.int(*b"FP")?)?;
            // A feature is at a base of the read, or just after its last base.
            if at > length + 1 {
                return Err(bad());
            }
            series.claim(size_of::<(usize, Feature)>())?;
            record.features.push((at, feature(series, kind)?));
        }
        record.mapq = u8::try_from(series.int(*b"MQ")?).unwrap_or(u8::MAX);
        if cf & QUALITIES != 0 {
            record.qualities = series.run(*b"QS", length)?;
        }
        let span = reference_span(length, &record.features);
        record.end = record.position + span.max(1) - 1;
    } else {
        if cf & NO_SEQUENCE == 0 {
            record.bases = series.run(*b"BA", length)?;
        }
        if cf & QUALITIES != 0 {
            record.qualities = series.run(*b"QS", length)?;
        }
    }
    Ok(())
}

/// Mate positions and template lengths for reads whose mate comes later in the slice, as
/// htslib makes them. The leftmost read of a pair on one reference gets +TLEN, the others -TLEN.
fn link_mates(records: &mut [Raw]) -> Result<(), Error> {
    let count = records.len();
    for index in 0..count {
        if let Some(line) = records[index].mate_line {
            let mate = records.get(line).ok_or_else(bad)?.clone();
            let this = records[index].clone();
            let (first, second) = (&mut records[index], mate);
            first.mate_position = second.position;
            first.mate_reference = second.reference;
            if second.flags & UNMAPPED != 0 {
                first.flags |= FLAG_MATE_UNMAPPED;
            }
            if second.flags & REVERSE != 0 {
                first.flags |= FLAG_MATE_REVERSE;
            }
            let other = &mut records[line];
            other.mate_position = this.position;
            other.mate_reference = this.reference;
            if this.flags & UNMAPPED != 0 {
                other.flags |= FLAG_MATE_UNMAPPED;
            }
            if this.flags & REVERSE != 0 {
                other.flags |= FLAG_MATE_REVERSE;
            }
        } else {
            let record = &mut records[index];
            if record.mate_flags & MATE_REVERSE != 0 {
                record.flags |= PAIRED | FLAG_MATE_REVERSE;
            }
            if record.mate_flags & MATE_UNMAPPED != 0 {
                record.flags |= FLAG_MATE_UNMAPPED;
            }
            if record.flags & PAIRED == 0 {
                record.mate_reference = -1;
            }
        }
        if records[index].tlen.is_some() {
            continue;
        }
        let (mut left, mut right) = (records[index].position, records[index].end);
        let mut reference = records[index].reference;
        let mut chain = vec![index];
        let mut at = index;
        loop {
            left = left.min(records[at].position);
            right = right.max(records[at].end);
            let Some(next) = records[at].mate_line else {
                records[at].mate_line = Some(index);
                break;
            };
            if next <= at || next >= count {
                return Err(bad());
            }
            at = next;
            if records[at].reference != reference {
                reference = -1;
            }
            if at == index {
                break;
            }
            chain.push(at);
        }
        let tlen = if reference == -1 { 0 } else { right - left + 1 };
        let mut signed = false;
        for member in chain {
            let leftmost = !signed && records[member].position == left;
            signed |= leftmost;
            records[member].tlen = Some(if reference == -1 {
                0
            } else if leftmost {
                tlen
            } else {
                -tlen
            });
        }
    }
    Ok(())
}

fn row(base: u8) -> usize {
    match base {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

fn push(cigar: &mut Vec<(Op, u32)>, op: Op, count: u32) {
    if count == 0 {
        return;
    }
    match cigar.last_mut() {
        Some((last, total)) if *last == op => *total = total.saturating_add(count),
        _ => cigar.push((op, count)),
    }
}

/// Bases of one contig from `start` on, in upper case. Positions outside give the base of
/// `outside`. It is N, or 0 when the caller has only a piece of the contig. The bases of a read
/// that come from there are 0 too.
struct Bases {
    start: i64,
    letters: Vec<u8>,
    outside: u8,
}

impl Bases {
    fn at(&self, position: i64) -> u8 {
        usize::try_from(position - self.start)
            .ok()
            .and_then(|index| self.letters.get(index))
            .copied()
            .unwrap_or(self.outside)
    }
}

fn rebuild(raw: &Raw, reference: &Bases, table: &[[u8; 4]; 5]) -> (Vec<(Op, u32)>, Vec<u8>) {
    let mut cigar = Vec::new();
    let mut sequence = Vec::with_capacity(raw.length);
    let mut at = raw.position - 1;
    let mut read = 0;
    let matches =
        |count: usize, at: &mut i64, sequence: &mut Vec<u8>, cigar: &mut Vec<(Op, u32)>| {
            for offset in 0..count {
                sequence.push(reference.at(*at + signed(offset)));
            }
            *at += signed(count);
            push(cigar, Op::Match, count as u32);
        };
    for (position, feature) in &raw.features {
        let before = position.saturating_sub(1);
        if before > read {
            matches(before - read, &mut at, &mut sequence, &mut cigar);
            read = before;
        }
        match feature {
            Feature::Substitution(code) => {
                sequence.push(match reference.at(at) {
                    0 => 0,
                    base => table[row(base)][usize::from(code & 3)],
                });
                at += 1;
                read += 1;
                push(&mut cigar, Op::Match, 1);
            }
            Feature::Base(base) => {
                sequence.push(*base);
                at += 1;
                read += 1;
                push(&mut cigar, Op::Match, 1);
            }
            Feature::Bases(bases) => {
                sequence.extend(bases);
                at += signed(bases.len());
                read += bases.len();
                push(&mut cigar, Op::Match, bases.len() as u32);
            }
            Feature::Insertion(bases) => {
                sequence.extend(bases);
                read += bases.len();
                push(&mut cigar, Op::Insertion, bases.len() as u32);
            }
            Feature::InsertedBase(base) => {
                sequence.push(*base);
                read += 1;
                push(&mut cigar, Op::Insertion, 1);
            }
            Feature::SoftClip(bases) => {
                sequence.extend(bases);
                read += bases.len();
                push(&mut cigar, Op::SoftClip, bases.len() as u32);
            }
            Feature::HardClip(count) => push(&mut cigar, Op::HardClip, *count),
            Feature::Padding(count) => push(&mut cigar, Op::Padding, *count),
            Feature::Deletion(count) => {
                at += i64::from(*count);
                push(&mut cigar, Op::Deletion, *count);
            }
            Feature::Skip(count) => {
                at += i64::from(*count);
                push(&mut cigar, Op::Skip, *count);
            }
            Feature::Quality => {}
        }
    }
    if raw.length > read {
        matches(raw.length - read, &mut at, &mut sequence, &mut cigar);
    }
    (cigar, sequence)
}

fn upper(mut bases: Vec<u8>) -> Vec<u8> {
    bases.make_ascii_uppercase();
    bases
}

/// The reference bases of each contig that the built reads need.
fn references(
    cram: &Cram,
    header: &Compression,
    slice: &Slice,
    blocks: &[Block],
    wanted: &[&Raw],
    fetch: &mut Fetch,
) -> Result<HashMap<i32, Bases>, Error> {
    let mut found = HashMap::new();
    if slice.embedded >= 0 && slice.reference >= 0 {
        let block = blocks
            .iter()
            .find(|block| block.content == EXTERNAL && block.id == slice.embedded)
            .ok_or_else(bad)?;
        let bases = Bases {
            start: slice.start - 1,
            letters: upper(block.data.clone()),
            outside: b'N',
        };
        found.insert(slice.reference, bases);
        return Ok(found);
    }
    if !header.reference {
        return Ok(found);
    }
    let mut spans: HashMap<i32, (i64, i64)> = HashMap::new();
    for raw in wanted
        .iter()
        .filter(|raw| raw.mapped() && raw.reference >= 0)
    {
        let span = spans.entry(raw.reference).or_insert((i64::MAX, i64::MIN));
        span.0 = span.0.min(raw.position - 1);
        span.1 = span.1.max(raw.end);
    }
    if slice.reference >= 0
        && let Some(span) = spans.get_mut(&slice.reference)
    {
        *span = (slice.start - 1, slice.start - 1 + slice.span);
    }
    for (reference, (start, end)) in spans {
        let id = usize::try_from(reference).map_err(|_| bad())?;
        let length = cram.references.get(id).map_or(0, |(_, length)| *length);
        let start = u64::try_from(start.max(0)).unwrap_or(0).min(length);
        let end = u64::try_from(end.max(0))
            .unwrap_or(0)
            .min(length)
            .max(start);
        let span = Region::between(start, end);
        let part = match cram.known {
            Some(known) => Region::between(
                start.clamp(known.start(), known.end()),
                end.clamp(known.start(), known.end()),
            ),
            None => span,
        };
        let whole = part == span;
        let bases = if part.is_empty() && !whole {
            Vec::new()
        } else {
            upper(fetch(id, part).map_err(Error::Remote)?)
        };
        let checked = whole && reference == slice.reference && slice.md5 != [0; 16];
        if checked && md5::digest(&bases) != slice.md5 {
            return Err(Error::Invalid(Reason::CramReference));
        }
        found.insert(
            reference,
            Bases {
                start: part.start().cast_signed(),
                letters: bases,
                outside: if whole { b'N' } else { 0 },
            },
        );
    }
    Ok(found)
}

/// For a slice with several references, each run of reads of one reference, as (reference,
/// 1-based start, span), and (-1, 0, 1) for unmapped reads.
pub(crate) fn spans(
    header: &Compression,
    slice: &Slice,
    blocks: &[Block],
) -> Result<Vec<(i32, i64, i64)>, Error> {
    let records = raw_records(header, slice, blocks, LIMIT)?;
    let mut runs: Vec<(i32, i64, i64)> = Vec::new();
    for raw in &records {
        let (start, end) = if raw.reference < 0 {
            (0, 0)
        } else {
            (raw.position, raw.end)
        };
        match runs.last_mut() {
            Some((reference, low, high)) if *reference == raw.reference => {
                *low = (*low).min(start);
                *high = (*high).max(end);
            }
            _ => runs.push((raw.reference, start, end)),
        }
    }
    Ok(runs
        .into_iter()
        .map(|(reference, start, end)| {
            if reference < 0 {
                (-1, 0, 1)
            } else {
                (reference, start, end - start + 1)
            }
        })
        .collect())
}

/// Puts N in place of the bases that nobody knows. True when the read had no such base.
fn known(bases: &mut [u8]) -> bool {
    let mut whole = true;
    for base in bases.iter_mut().filter(|base| **base == 0) {
        *base = b'N';
        whole = false;
    }
    whole
}

/// The tags of a read and their bytes as BAM holds them, with its read group after the tag bytes
/// `aux` of its record. The MM tag counts the bases of the read. So a read has no modified bases
/// when it has a hard clip, or bases that nobody knows (`whole` is false).
fn tags(
    raw: &Raw,
    mut aux: Vec<u8>,
    groups: &[String],
    (cigar, sequence): (&[(Op, u32)], &[u8]),
    whole: bool,
) -> (Tags, Vec<u8>) {
    if let Some(group) = usize::try_from(raw.group)
        .ok()
        .and_then(|index| groups.get(index))
    {
        aux.extend(*b"RGZ");
        aux.extend(group.as_bytes());
        aux.push(0);
    }
    let clipped = cigar.iter().any(|(op, _)| *op == Op::HardClip);
    let mut tags = bam::tags(&aux, sequence, raw.flags & REVERSE != 0, clipped);
    if !whole {
        tags.mods = Modifications::default();
    }
    (tags, aux)
}

/// The read of a record, with the number of its reference and its tag bytes as BAM holds them.
/// The read takes the name, the qualities and the tag bytes of the record and does not copy them.
fn alignment(
    mut raw: Raw,
    groups: &[String],
    reference: &Bases,
    substitutions: &[[u8; 4]; 5],
) -> (i32, Alignment, Vec<u8>) {
    let (cigar, mut sequence) = if raw.mapped() {
        rebuild(&raw, reference, substitutions)
    } else {
        (Vec::new(), std::mem::take(&mut raw.bases))
    };
    if raw.cf & NO_SEQUENCE != 0 {
        sequence.clear();
    }
    let whole = known(&mut sequence);
    let aux = std::mem::take(&mut raw.aux);
    let (tags, aux) = tags(&raw, aux, groups, (&cigar, &sequence), whole);
    let mate = (raw.mate_reference >= 0 && raw.mate_position >= 1).then(|| Mate {
        contig: raw.mate_reference as usize,
        start: (raw.mate_position - 1) as u64,
        insert: raw.tlen.unwrap_or(0),
    });
    let qualities = if raw.cf & QUALITIES != 0 && raw.qualities.first() != Some(&0xFF) {
        raw.qualities
    } else {
        Vec::new()
    };
    let read = Alignment {
        name: text(raw.name),
        start: u64::try_from(raw.position - 1).unwrap_or(0),
        flags: raw.flags,
        mapq: raw.mapq,
        cigar,
        bases: sequence,
        qualities,
        mate,
        tags,
    };
    (raw.reference, read, aux)
}

/// The name of a read as text. A name of UTF-8 bytes keeps its memory. Other bytes become
/// `U+FFFD`, as `String::from_utf8_lossy` gives them.
fn text(name: Vec<u8>) -> String {
    String::from_utf8(name)
        .unwrap_or_else(|error| String::from_utf8_lossy(error.as_bytes()).into_owned())
}

/// The reads of a slice with the numbers of their references. Each read also has its tags as BAM
/// holds them, with its read group. With `only`, genie builds just the reads of that reference, so
/// it needs only the bases of that reference.
pub(crate) fn decode(
    cram: &Cram,
    header: &Compression,
    slice: &Slice,
    blocks: &[Block],
    only: Option<i32>,
    fetch: &mut Fetch,
) -> Result<Vec<(i32, Alignment, Vec<u8>)>, Error> {
    let mut records = raw_records(header, slice, blocks, LIMIT)?;
    link_mates(&mut records)?;
    records.retain(|raw| only.is_none_or(|id| raw.reference == id));
    let bases = {
        let wanted: Vec<&Raw> = records.iter().collect();
        references(cram, header, slice, blocks, &wanted, fetch)?
    };
    let empty = Bases {
        start: 0,
        letters: Vec::new(),
        outside: b'N',
    };
    // Each read takes the memory of its record. So the reads need little more memory than the
    // records, which take the room of the slice or less.
    Ok(records
        .into_iter()
        .map(|raw| {
            let reference = bases.get(&raw.reference).unwrap_or(&empty);
            alignment(raw, &cram.groups, reference, &header.substitutions)
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use std::collections::HashMap;

    use genie_core::alignment::{Alignment, Mate};

    use super::super::bits::LIMIT;
    use super::super::encoding::{Encoding, Huffman, Number};
    use super::super::{Compression, Error, Slice};
    use super::{
        Bases, Feature, NO_SEQUENCE, Op, QUALITIES, REVERSE, Raw, UNMAPPED, alignment, known, push,
        raw_records, rebuild, tags, text,
    };

    const ROOM: usize = 1 << 20;

    /// A compression header that gives each data series one value, with codes of no bits.
    fn header(values: &[([u8; 2], i32)]) -> Compression {
        let series = values
            .iter()
            .map(|(key, value)| {
                let code = Huffman::new(&[*value], &[0]).unwrap();
                (*key, Encoding::Number(Number::Huffman(code)))
            })
            .collect();
        Compression {
            names: false,
            delta: true,
            reference: true,
            substitutions: [[b'N'; 4]; 5],
            dictionary: vec![Vec::new()],
            series,
            tags: HashMap::new(),
        }
    }

    fn slice(records: usize) -> Slice {
        Slice {
            reference: 0,
            start: 1,
            span: 1,
            records,
            blocks: 0,
            embedded: -1,
            md5: [0; 16],
        }
    }

    /// A stretch of bases moves on along the reference by its length. The bases after it come from
    /// the reference again.
    #[test]
    fn stretches_of_bases_move_on_along_the_reference() {
        let mut read = records(&reads(10, None), 1).unwrap().remove(0);
        read.position = 1;
        read.features = vec![
            (3, Feature::Bases(b"GG".to_vec())),
            (6, Feature::Base(b'T')),
        ];
        let reference = Bases {
            start: 0,
            letters: b"ACGTTGCAAGCT".to_vec(),
            outside: b'N',
        };
        let (cigar, bases) = rebuild(&read, &reference, &[[b'N'; 4]; 5]);
        assert_eq!(
            (cigar, bases),
            (vec![(Op::Match, 10)], b"ACGGTTCAAG".to_vec())
        );
    }

    /// A base that nobody knows gives a base of the read that nobody knows, also where the read
    /// has another base than the reference. Inserted bases and written bases are in the file.
    #[test]
    fn unknown_bases_of_the_reference_stay_unknown_in_the_read() {
        let mut read = records(&reads(8, None), 1).unwrap().remove(0);
        read.position = 1;
        read.features = vec![
            (2, Feature::Substitution(0)),
            (3, Feature::Insertion(b"GG".to_vec())),
            (6, Feature::Base(b'T')),
            (7, Feature::Substitution(0)),
        ];
        let table = [[b'C'; 4]; 5];
        // The caller has the first base of the reference and the two last bases of the read.
        for (start, bases, rebuilt) in [
            (0, b"A", [b'A', 0, b'G', b'G', 0, b'T', 0, 0]),
            (4, b"G", [0, 0, b'G', b'G', 0, b'T', b'C', 0]),
        ] {
            let reference = Bases {
                start,
                letters: bases.to_vec(),
                outside: 0,
            };
            let (_, mut bases) = rebuild(&read, &reference, &table);
            assert_eq!(bases, rebuilt);
            assert!(!known(&mut bases));
            assert_eq!(
                bases,
                rebuilt.map(|base| if base == 0 { b'N' } else { base })
            );
            assert!(known(&mut bases));
        }
    }

    /// The second C of a read has a modification. The MM tag counts from the end of a read on the
    /// reverse strand, where a C is a G of the reference. The places are not known in a read with
    /// a hard clip or without some of its bases.
    #[test]
    fn modified_bases_need_all_bases_of_the_read() {
        let mut read = records(&reads(7, None), 1).unwrap().remove(0);
        read.aux = b"MMZC+m?,1;\0MLBC\x01\0\0\0\xC8".to_vec();
        read.group = 1;
        let groups = ["first".to_owned(), "second".to_owned()];
        let places = |flags: u16, cigar: &[(Op, u32)], whole: bool| -> Vec<u32> {
            let read = Raw {
                flags,
                ..read.clone()
            };
            let (tags, bytes) = tags(&read, read.aux.clone(), &groups, (cigar, b"ACGCGCG"), whole);
            assert_eq!(tags.group.as_deref(), Some("second"));
            assert_eq!(bytes, [&read.aux[..], b"RGZsecond\0"].concat());
            tags.mods.calls.iter().map(|call| call.at).collect()
        };
        let all = [(Op::Match, 7)];
        let hard = [(Op::HardClip, 2), (Op::Match, 7)];
        assert_eq!(places(0, &all, true), [3]);
        assert_eq!(places(REVERSE | 1, &all, true), [4]);
        assert_eq!(places(0, &hard, true), [0; 0]);
        assert_eq!(places(0, &all, false), [0; 0]);
    }

    /// The header of mapped reads of `length` bases, each with a deletion at `position` when
    /// there is one.
    fn reads(length: i32, position: Option<i32>) -> Compression {
        let mut values = vec![
            (*b"BF", 0),
            (*b"CF", 0),
            (*b"RL", length),
            (*b"AP", 0),
            (*b"RG", -1),
            (*b"TL", 0),
            (*b"FN", i32::from(position.is_some())),
            (*b"MQ", 60),
        ];
        if let Some(position) = position {
            values.extend([(*b"FC", i32::from(b'D')), (*b"FP", position), (*b"DL", 1)]);
        }
        header(&values)
    }

    fn records(header: &Compression, count: usize) -> Result<Vec<Raw>, Error> {
        raw_records(header, &slice(count), &[], ROOM)
    }

    /// A mapped record of 4 bases at the first base of the reference.
    fn record() -> Raw {
        records(&reads(4, None), 1).unwrap().remove(0)
    }

    /// The read of a record on the reference ACGT.
    fn read_of(record: Raw) -> (i32, Alignment, Vec<u8>) {
        let reference = Bases {
            start: 0,
            letters: b"ACGT".to_vec(),
            outside: b'N',
        };
        alignment(record, &[], &reference, &[[b'N'; 4]; 5])
    }

    /// A read takes the name, the qualities and the tag bytes of its record, and an unmapped read
    /// also takes its bases. It does not copy them, so the reads need little more memory than the
    /// records of a slice.
    #[test]
    fn reads_take_the_memory_of_their_records() {
        let mut mapped = record();
        mapped.cf = QUALITIES;
        mapped.name = b"r1".to_vec();
        mapped.qualities = vec![30; 4];
        mapped.aux = b"XAZx\0".to_vec();
        let places = (
            mapped.name.as_ptr(),
            mapped.qualities.as_ptr(),
            mapped.aux.as_ptr(),
        );
        let (id, read, aux) = read_of(mapped);
        assert_eq!(
            (read.name.as_ptr(), read.qualities.as_ptr(), aux.as_ptr()),
            places
        );
        assert_eq!((id, read.name.as_str(), read.start), (0, "r1", 0));
        assert_eq!(read.bases, b"ACGT");
        let mut alone = record();
        alone.flags = UNMAPPED;
        alone.bases = b"TTGA".to_vec();
        let place = alone.bases.as_ptr();
        let read = read_of(alone).1;
        assert_eq!(
            (read.bases.as_ptr(), &read.bases[..]),
            (place, &b"TTGA"[..])
        );
    }

    /// A read keeps the qualities of its record when the record says that it has them, and they
    /// do not start with `0xFF`. A read without its sequence has no bases.
    #[test]
    fn reads_keep_the_qualities_that_their_records_have() {
        let qualities = |cf: i32, first: u8| {
            let mut kept = record();
            kept.cf = cf;
            kept.qualities = vec![first, 30, 30, 30];
            read_of(kept).1.qualities.len()
        };
        assert_eq!(qualities(QUALITIES, 30), 4);
        assert_eq!(qualities(0, 30), 0);
        assert_eq!(qualities(QUALITIES, 0xFF), 0);
        let mut bare = record();
        bare.cf = NO_SEQUENCE;
        assert_eq!(read_of(bare).1.bases, [0; 0]);
    }

    /// A read has a mate when its record gives the reference of the mate and a first base of 1 or
    /// more.
    #[test]
    fn reads_have_mates_where_their_records_place_them() {
        let mate = |contig: i32, place: i64| {
            let mut paired = record();
            paired.mate_reference = contig;
            paired.mate_position = place;
            paired.tlen = Some(5);
            read_of(paired).1.mate
        };
        let at = |contig: usize, start: u64| {
            Some(Mate {
                contig,
                start,
                insert: 5,
            })
        };
        assert_eq!(mate(0, 1), at(0, 0));
        assert_eq!(mate(2, 9), at(2, 8));
        assert_eq!(mate(-1, 7), None);
        assert_eq!(mate(2, 0), None);
    }

    /// A name with bytes that are not UTF-8 gets `U+FFFD` in their place.
    #[test]
    fn names_that_are_not_utf8_get_replacement_characters() {
        assert_eq!(text(b"r1".to_vec()), "r1");
        assert_eq!(text(b"r\xFF1".to_vec()), "r\u{FFFD}1");
    }

    #[test]
    fn reads_take_their_length_and_features() {
        let records = records(&reads(4, Some(5)), 2).unwrap();
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].length, 4);
        assert_eq!(records[0].features.len(), 1);
    }

    /// A slice header that gives more records than the slice holds, as a damaged file can give,
    /// is an error. The reader does not ask for the memory of all of them.
    #[test]
    fn record_counts_past_the_data_are_errors() {
        let count = usize::try_from(i32::MAX).unwrap();
        assert!(records(&header(&[]), count).is_err());
    }

    /// Codes of no bits take no byte of the file, so a damaged count can give any number of
    /// reads, of bases or of features. The memory of a slice stops them.
    #[test]
    fn values_of_no_bits_stop_at_the_room_of_the_slice() {
        assert_eq!(records(&reads(100, None), 100).unwrap().len(), 100);
        assert!(records(&reads(100, None), 1 << 30).is_err());
        assert_eq!(records(&reads(1 << 18, None), 1).unwrap().len(), 1);
        assert!(records(&reads(1 << 18, None), 2).is_err());
        let many = |count: i32| {
            let mut header = reads(4, None);
            for (key, value) in [
                (*b"FN", count),
                (*b"FC", i32::from(b'Q')),
                (*b"FP", 0),
                (*b"QS", 30),
            ] {
                let code = Huffman::new(&[value], &[0]).unwrap();
                header
                    .series
                    .insert(key, Encoding::Number(Number::Huffman(code)));
            }
            header
        };
        assert_eq!(records(&many(100), 1).unwrap()[0].features.len(), 100);
        assert!(records(&many(i32::MAX), 1).is_err());
    }

    /// Each tag of a record takes memory for its key and a NUL byte from the room of the slice.
    /// Then its value takes its own memory.
    #[test]
    fn tags_take_memory_from_the_room() {
        let code = |value: i32| Number::Huffman(Huffman::new(&[value], &[0]).unwrap());
        let mut header = reads(0, None);
        header.dictionary = vec![vec![*b"XAZ"]];
        let id = (i32::from(b'X') << 16) | (i32::from(b'A') << 8) | i32::from(b'Z');
        let value = Encoding::ByteArrayLen(code(1), code(i32::from(b'x')));
        header.tags.insert(id, value);
        let room = size_of::<Raw>() + 4 + 1;
        let records = raw_records(&header, &slice(1), &[], room).unwrap();
        assert_eq!(records[0].aux, b"XAZx\0");
        assert!(raw_records(&header, &slice(1), &[], room - 1).is_err());
    }

    /// A damaged file can give deletions that do not fit in a CIGAR length together.
    #[test]
    fn cigar_lengths_stop_at_the_largest_number() {
        let mut cigar = Vec::new();
        push(&mut cigar, Op::Deletion, u32::MAX - 1);
        push(&mut cigar, Op::Deletion, 5);
        assert_eq!(cigar, [(Op::Deletion, u32::MAX)]);
    }

    /// Reads longer than the limit, and features after the end of their read, as a damaged file
    /// can give, are errors. The reader does not fill such reads with bases of the reference.
    #[test]
    fn reads_past_the_limit_are_errors() {
        let past = i32::try_from(LIMIT + 1).unwrap();
        assert!(raw_records(&reads(past, None), &slice(1), &[], LIMIT).is_err());
        assert!(records(&reads(4, Some(6)), 1).is_err());
        assert!(records(&reads(4, Some(i32::MAX)), 1).is_err());
    }
}
