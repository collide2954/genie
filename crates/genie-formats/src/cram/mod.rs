//! CRAM reads, from containers, slices and records, decoded against a reference.

mod bits;
pub mod crai;
mod encoding;
mod nx16;
mod rans;
mod record;

use std::collections::HashMap;
use std::collections::hash_map::Entry;
use std::fmt::Write as _;
use std::io::{Read, Seek, SeekFrom};

use genie_core::Region;
use genie_core::alignment::Alignment;

use self::bits::{Bytes, LIMIT, bad};
use self::encoding::Encoding;
use crate::{Error, Reason, crc, gzip};

const MAGIC: &[u8; 4] = b"CRAM";
const DEFINITION: u64 = 26;
const HEAD_READ: u64 = 1 << 16;
const FILE_HEADER: u8 = 0;
const COMPRESSION_HEADER: u8 = 1;
const SLICE_HEADER: u8 = 2;
pub(crate) const EXTERNAL: u8 = 4;
pub(crate) const CORE: u8 = 5;

/// Reference bases of a contig (by its number in the CRAM header) for a region.
pub type Fetch<'a> = dyn FnMut(usize, Region) -> Result<Vec<u8>, String> + 'a;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Cram {
    pub version: (u8, u8),
    pub references: Vec<(String, u64)>,
    pub groups: Vec<String>,
    /// The samples of the read groups, from `bam::samples`.
    pub samples: Vec<String>,
    pub first: u64,
    /// The part of the contigs whose bases the caller has, or nothing when it has all of them. A
    /// `Fetch` then gets no region outside that part. The reads have N there, and a slice that
    /// goes on outside has no check of its reference.
    pub known: Option<Region>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Container {
    pub offset: u64,
    pub header: u64,
    pub length: u64,
    pub reference: i32,
    pub start: i64,
    pub span: i64,
    pub records: i32,
    pub landmarks: Vec<u64>,
}

impl Container {
    pub fn data(&self) -> u64 {
        self.offset + self.header
    }

    pub fn end(&self) -> u64 {
        self.data() + self.length
    }
}

#[derive(Debug, Clone)]
pub(crate) struct Block {
    pub content: u8,
    pub id: i32,
    pub data: Vec<u8>,
}

#[derive(Debug, Clone)]
pub(crate) struct Compression {
    pub names: bool,
    pub delta: bool,
    pub reference: bool,
    pub substitutions: [[u8; 4]; 5],
    pub dictionary: Vec<Vec<[u8; 3]>>,
    pub series: HashMap<[u8; 2], Encoding>,
    pub tags: HashMap<i32, Encoding>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Slice {
    pub reference: i32,
    pub start: i64,
    pub span: i64,
    pub records: usize,
    pub blocks: usize,
    pub embedded: i32,
    pub md5: [u8; 16],
}

fn read_at(reader: &mut (impl Read + Seek), offset: u64, size: u64) -> Result<Vec<u8>, Error> {
    reader.seek(SeekFrom::Start(offset))?;
    let mut data = Vec::new();
    reader.by_ref().take(size).read_to_end(&mut data)?;
    Ok(data)
}

/// Checks the CRC32 that comes after the first bytes of `all`, up to the place of `bytes`.
fn check(all: &[u8], bytes: &mut Bytes) -> Result<(), Error> {
    let end = all.len() - bytes.rest().len();
    if crc::update(0, &all[..end]) != bytes.u32()? {
        return Err(bad());
    }
    Ok(())
}

fn container(reader: &mut (impl Read + Seek), offset: u64) -> Result<Option<Container>, Error> {
    let head = read_at(reader, offset, HEAD_READ)?;
    if head.is_empty() {
        return Ok(None);
    }
    let mut bytes = Bytes::new(&head);
    let length = u64::from(bytes.u32()?);
    let reference = bytes.itf8()?;
    let start = i64::from(bytes.itf8()?);
    let span = i64::from(bytes.itf8()?);
    let records = bytes.itf8()?;
    let _counter = bytes.ltf8()?;
    let _bases = bytes.ltf8()?;
    let _blocks = bytes.itf8()?;
    let landmarks = (0..bytes.size()?)
        .map(|_| u64::try_from(bytes.itf8()?).map_err(|_| bad()))
        .collect::<Result<Vec<_>, _>>()?;
    check(&head, &mut bytes)?;
    Ok(Some(Container {
        offset,
        header: bytes.at() as u64,
        length,
        reference,
        start,
        span,
        records,
        landmarks,
    }))
}

/// The next block. Its data takes memory from `room`, the bytes that the blocks of a slice can
/// still take.
pub(crate) fn block(bytes: &mut Bytes, room: &mut usize) -> Result<Block, Error> {
    let all = bytes.rest();
    let method = bytes.byte()?;
    let content = bytes.byte()?;
    let id = bytes.itf8()?;
    let packed = bytes.size()?;
    let raw = bytes.size()?;
    let data = bytes.take(packed)?;
    check(all, bytes)?;
    *room = room.checked_sub(raw).ok_or_else(bad)?;
    // A block of no bytes is empty, whatever its method, as htslib reads it. The htsjdk library
    // writes empty blocks with a codec and nothing for it to decode.
    if raw == 0 {
        return Ok(Block {
            content,
            id,
            data: Vec::new(),
        });
    }
    let data = match method {
        0 => data.to_vec(),
        1 => gzip::inflate_within(data, raw)?,
        4 => rans::decode(data)?,
        5 => nx16::decode(data, Some(raw))?,
        2 | 3 => return Err(Error::Invalid(Reason::CramOldCodec)),
        6..=8 => return Err(Error::Invalid(Reason::CramNewCodec)),
        _ => return Err(bad()),
    };
    if data.len() != raw {
        return Err(bad());
    }
    Ok(Block { content, id, data })
}

fn substitutions(matrix: &[u8]) -> [[u8; 4]; 5] {
    const BASES: [u8; 5] = *b"ACGTN";
    let mut table = [[b'N'; 4]; 5];
    for (row, byte) in matrix.iter().enumerate().take(5) {
        let others = BASES.iter().filter(|base| **base != BASES[row]);
        for (place, base) in others.enumerate() {
            let code = (byte >> (6 - 2 * place)) & 3;
            table[row][usize::from(code)] = *base;
        }
    }
    table
}

fn dictionary(raw: &[u8]) -> Vec<Vec<[u8; 3]>> {
    let mut lines: Vec<&[u8]> = raw.split(|byte| *byte == 0).collect();
    if lines.last().is_some_and(|line| line.is_empty()) {
        lines.pop();
    }
    lines
        .into_iter()
        .map(|line| line.as_chunks::<3>().0.to_vec())
        .collect()
}

fn compression(data: &[u8]) -> Result<Compression, Error> {
    let mut bytes = Bytes::new(data);
    let mut header = Compression {
        names: true,
        delta: true,
        reference: true,
        substitutions: substitutions(&[0x1B, 0x1B, 0x1B, 0x1B, 0x1B]),
        dictionary: vec![Vec::new()],
        series: HashMap::new(),
        tags: HashMap::new(),
    };
    let _size = bytes.size()?;
    for _ in 0..bytes.size()? {
        let key = bytes.take(2)?;
        match key {
            b"RN" => header.names = bytes.byte()? != 0,
            b"AP" => header.delta = bytes.byte()? != 0,
            b"RR" => header.reference = bytes.byte()? != 0,
            b"SM" => header.substitutions = substitutions(bytes.take(5)?),
            b"TD" => {
                let length = bytes.size()?;
                header.dictionary = dictionary(bytes.take(length)?);
            }
            _ => return Err(bad()),
        }
    }
    let _size = bytes.size()?;
    for _ in 0..bytes.size()? {
        let key = bytes.take(2)?;
        let encoding = Encoding::read(&mut bytes)?;
        header.series.insert([key[0], key[1]], encoding);
    }
    let _size = bytes.size()?;
    for _ in 0..bytes.size()? {
        let key = bytes.itf8()?;
        let encoding = Encoding::read(&mut bytes)?;
        header.tags.insert(key, encoding);
    }
    Ok(header)
}

fn slice_header(data: &[u8]) -> Result<Slice, Error> {
    let mut bytes = Bytes::new(data);
    let reference = bytes.itf8()?;
    let start = i64::from(bytes.itf8()?);
    let span = i64::from(bytes.itf8()?);
    let records = bytes.size()?;
    let _counter = bytes.ltf8()?;
    let blocks = bytes.size()?;
    for _ in 0..bytes.size()? {
        bytes.itf8()?;
    }
    let embedded = bytes.itf8()?;
    let md5 = bytes.take(16)?.try_into().map_err(|_| bad())?;
    Ok(Slice {
        reference,
        start,
        span,
        records,
        blocks,
        embedded,
        md5,
    })
}

fn parse_header(text: &str) -> (Vec<(String, u64)>, Vec<String>) {
    let mut references = Vec::new();
    let mut groups = Vec::new();
    for line in text.lines() {
        let mut fields = line.split('\t');
        let kind = fields.next().unwrap_or_default();
        let value = |key: &str| {
            line.split('\t')
                .find_map(|field| field.strip_prefix(key))
                .map(str::to_owned)
        };
        match kind {
            "@SQ" => {
                let length = value("LN:").and_then(|text| text.parse().ok()).unwrap_or(0);
                references.push((value("SN:").unwrap_or_default(), length));
            }
            "@RG" => groups.push(value("ID:").unwrap_or_default()),
            _ => {}
        }
    }
    (references, groups)
}

/// The container at a place of the file, with its compression header.
fn compression_at(
    reader: &mut (impl Read + Seek),
    offset: u64,
) -> Result<(Container, Compression), Error> {
    let found = container(reader, offset)?.ok_or_else(bad)?;
    // The first slice comes right after the block of the compression header.
    let slices = found.landmarks.iter().copied().min();
    let size = slices.unwrap_or(found.length).min(found.length);
    let data = read_at(reader, found.data(), size)?;
    let mut room = LIMIT;
    let first = block(&mut Bytes::new(&data), &mut room)?;
    if first.content != COMPRESSION_HEADER {
        return Err(bad());
    }
    let header = compression(&first.data)?;
    Ok((found, header))
}

/// The slice at a place in the data of a container, with its blocks.
fn slice_at(
    reader: &mut (impl Read + Seek),
    container: &Container,
    offset: u64,
) -> Result<(Slice, Vec<Block>), Error> {
    let end = container
        .landmarks
        .iter()
        .copied()
        .filter(|landmark| *landmark > offset)
        .min()
        .unwrap_or(container.length);
    let data = read_at(
        reader,
        container.data() + offset,
        end.saturating_sub(offset),
    )?;
    let mut bytes = Bytes::new(&data);
    let mut room = LIMIT;
    let head = block(&mut bytes, &mut room)?;
    if head.content != SLICE_HEADER {
        return Err(bad());
    }
    let slice = slice_header(&head.data)?;
    let blocks = (0..slice.blocks)
        .map(|_| block(&mut bytes, &mut room))
        .collect::<Result<Vec<_>, _>>()?;
    Ok((slice, blocks))
}

impl Cram {
    pub fn read(reader: &mut (impl Read + Seek)) -> Result<Self, Error> {
        let definition = read_at(reader, 0, DEFINITION)?;
        if definition.len() != DEFINITION as usize || &definition[..4] != MAGIC {
            return Err(Error::Invalid(Reason::NotCram));
        }
        let version = (definition[4], definition[5]);
        if version.0 != 3 {
            return Err(Error::Invalid(Reason::CramVersion));
        }
        let header = container(reader, DEFINITION)?.ok_or_else(bad)?;
        let data = read_at(reader, header.data(), header.length)?;
        let mut room = LIMIT;
        let first = block(&mut Bytes::new(&data), &mut room)?;
        if first.content != FILE_HEADER {
            return Err(bad());
        }
        let mut text = Bytes::new(&first.data);
        let length = text.u32()? as usize;
        let text = text.take(length.min(text.rest().len()))?;
        let text = String::from_utf8_lossy(text);
        let (references, groups) = parse_header(&text);
        Ok(Self {
            version,
            references,
            groups,
            samples: crate::bam::samples(&text),
            first: header.end(),
            known: None,
        })
    }

    /// The reads of a reference in a region, by the slices that the index names. Gives the number
    /// of the records of these slices, also of those outside the region.
    pub fn query(
        &self,
        index: &crai::Index,
        reader: &mut (impl Read + Seek),
        reference: usize,
        region: Region,
        fetch: &mut Fetch,
        mut each: impl FnMut(Alignment),
    ) -> Result<u64, Error> {
        self.query_tagged(index, reader, (reference, region), fetch, |read, _| {
            each(read);
        })
    }

    /// The reads of a reference in a region as `query` gives them, each with the bytes of its
    /// BAM record. The record has the tags of the read and its read group. A read that a record
    /// cannot hold, with a name of more than 254 bytes, is left out.
    pub fn query_records(
        &self,
        index: &crai::Index,
        reader: &mut (impl Read + Seek),
        reference: usize,
        region: Region,
        fetch: &mut Fetch,
        mut each: impl FnMut(&[u8], Alignment),
    ) -> Result<u64, Error> {
        self.query_tagged(index, reader, (reference, region), fetch, |read, aux| {
            if let Some(record) = crate::bam::encode(Some(reference), &read, aux) {
                each(&record, read);
            }
        })
    }

    /// The reads of a reference in a region, each with its tags as BAM holds them.
    fn query_tagged(
        &self,
        index: &crai::Index,
        reader: &mut (impl Read + Seek),
        (reference, region): (usize, Region),
        fetch: &mut Fetch,
        mut each: impl FnMut(Alignment, &[u8]),
    ) -> Result<u64, Error> {
        let wanted = i32::try_from(reference).map_err(|_| bad())?;
        let mut headers: HashMap<u64, (Container, Compression)> = HashMap::new();
        let mut records = 0;
        for (offset, slice) in index.slices(wanted, region) {
            let (found, compression) = match headers.entry(offset) {
                Entry::Occupied(entry) => entry.into_mut(),
                Entry::Vacant(entry) => entry.insert(compression_at(reader, offset)?),
            };
            let (head, blocks) = slice_at(reader, found, slice)?;
            records += head.records as u64;
            let reads = record::decode(self, compression, &head, &blocks, Some(wanted), fetch)?;
            for (id, alignment, aux) in reads {
                if id == wanted && alignment.span().overlaps(region) {
                    each(alignment, &aux);
                }
            }
        }
        Ok(records)
    }

    /// Every read of the file in file order, with the number of its reference (-1 for none).
    pub fn records(
        &self,
        reader: &mut (impl Read + Seek),
        fetch: &mut Fetch,
        mut each: impl FnMut(i32, Alignment),
    ) -> Result<(), Error> {
        let mut offset = self.first;
        while let Some(found) = container(reader, offset)? {
            if found.records > 0 {
                let (_, compression) = compression_at(reader, offset)?;
                for landmark in &found.landmarks {
                    let (head, blocks) = slice_at(reader, &found, *landmark)?;
                    for (id, alignment, _) in
                        record::decode(self, &compression, &head, &blocks, None, fetch)?
                    {
                        each(id, alignment);
                    }
                }
            }
            offset = found.end();
        }
        Ok(())
    }

    /// A CRAI index for the file, as gzip text with a line for each slice, or for each reference
    /// of a slice that holds several.
    pub fn index(&self, reader: &mut (impl Read + Seek)) -> Result<Vec<u8>, Error> {
        let mut text = String::new();
        let mut offset = self.first;
        while let Some(found) = container(reader, offset)? {
            if found.records > 0 {
                let (_, compression) = compression_at(reader, offset)?;
                for (slot, landmark) in found.landmarks.iter().enumerate() {
                    let end = found
                        .landmarks
                        .get(slot + 1)
                        .copied()
                        .unwrap_or(found.length);
                    let size = end.saturating_sub(*landmark);
                    let (head, blocks) = slice_at(reader, &found, *landmark)?;
                    let spans = if head.reference == -2 {
                        record::spans(&compression, &head, &blocks)?
                    } else if head.reference < 0 {
                        vec![(-1, 0, 1)]
                    } else {
                        vec![(head.reference, head.start, head.span)]
                    };
                    for (reference, start, span) in spans {
                        let _ = writeln!(
                            text,
                            "{reference}\t{start}\t{span}\t{offset}\t{landmark}\t{size}"
                        );
                    }
                }
            }
            offset = found.end();
        }
        Ok(gzip::compress(text.as_bytes()))
    }
}

#[cfg(test)]
mod tests {
    use std::fs::File;
    use std::io::{BufReader, Cursor};
    use std::path::{Path, PathBuf};

    use genie_core::Region;
    use genie_core::alignment::Alignment;

    use super::bits::{Bytes, LIMIT};
    use super::{Block, Cram, Fetch, HEAD_READ, block, compression_at, crai, substitutions};
    use crate::bgzf::Bgzf;
    use crate::traced::Traced;
    use crate::{Error, Reason, bai, bam, gzip};

    fn data(name: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data")
            .join(name)
    }

    fn open(name: &str) -> BufReader<File> {
        BufReader::new(File::open(data(name)).unwrap())
    }

    /// The bases of reference.fa.gz, upper case, by contig.
    fn reference() -> Vec<Vec<u8>> {
        let packed = std::fs::read(data("reference.fa.gz")).unwrap();
        let text = gzip::inflate(&packed).unwrap();
        let mut contigs: Vec<Vec<u8>> = Vec::new();
        for line in text.split(|byte| *byte == b'\n') {
            if line.first() == Some(&b'>') {
                contigs.push(Vec::new());
            } else if let Some(last) = contigs.last_mut() {
                last.extend(line.iter().map(u8::to_ascii_uppercase));
            }
        }
        contigs
    }

    fn fetcher(contigs: &[Vec<u8>]) -> impl FnMut(usize, Region) -> Result<Vec<u8>, String> + '_ {
        |id, region| {
            let bases = &contigs[id];
            let end = (region.end() as usize).min(bases.len());
            let start = (region.start() as usize).min(end);
            Ok(bases[start..end].to_vec())
        }
    }

    fn bam_reads() -> Vec<(i32, Alignment)> {
        let mut reader = Bgzf::new(File::open(data("cram.bam")).unwrap());
        bam::header(&mut reader).unwrap();
        let mut buffer = Vec::new();
        let mut reads = Vec::new();
        while let Some(read) = bam::record(&mut reader, &mut buffer).unwrap() {
            reads.push(read);
        }
        reads
    }

    /// A read with its tags in name order and without NM and MD. The htslib library leaves NM
    /// and MD out of most CRAM records and makes them again on reading. It also puts RG at the
    /// end, and genie does not make NM and MD.
    fn comparable(read: &Alignment) -> Alignment {
        let mut read = read.clone();
        read.tags
            .all
            .retain(|(name, _)| !matches!(name, b"NM" | b"MD"));
        read.tags.all.sort();
        read
    }

    /// The first read that differs, with the fields that differ, to keep failures short.
    fn difference(found: &[Alignment], expected: &[Alignment]) -> Option<String> {
        let found: Vec<Alignment> = found.iter().map(comparable).collect();
        let expected: Vec<Alignment> = expected.iter().map(comparable).collect();
        if found.len() != expected.len() {
            return Some(format!(
                "{} reads, expected {}",
                found.len(),
                expected.len()
            ));
        }
        let (index, (read, wanted)) = found
            .iter()
            .zip(&expected)
            .enumerate()
            .find(|(_, (read, wanted))| read != wanted)?;
        let text = |bases: &[u8]| String::from_utf8_lossy(bases).into_owned();
        let mut parts = vec![format!("read {index} {}", wanted.name)];
        if read.name != wanted.name {
            parts.push(format!("name {} vs {}", read.name, wanted.name));
        }
        if (read.start, read.flags, read.mapq) != (wanted.start, wanted.flags, wanted.mapq) {
            parts.push(format!(
                "start/flags/mapq {:?} vs {:?}",
                (read.start, read.flags, read.mapq),
                (wanted.start, wanted.flags, wanted.mapq)
            ));
        }
        if read.cigar != wanted.cigar {
            parts.push(format!("cigar {:?} vs {:?}", read.cigar, wanted.cigar));
        }
        if read.bases != wanted.bases {
            parts.push(format!(
                "bases {} vs {}",
                text(&read.bases),
                text(&wanted.bases)
            ));
        }
        if read.qualities != wanted.qualities {
            parts.push(format!(
                "qualities {} vs {}",
                read.qualities.len(),
                wanted.qualities.len()
            ));
        }
        if read.mate != wanted.mate {
            parts.push(format!("mate {:?} vs {:?}", read.mate, wanted.mate));
        }
        if read.tags != wanted.tags {
            parts.push(format!("tags {:?} vs {:?}", read.tags, wanted.tags));
        }
        Some(parts.join("; "))
    }

    fn compare(found: &[(i32, Alignment)], expected: &[(i32, Alignment)]) -> Option<String> {
        let ids = |reads: &[(i32, Alignment)]| reads.iter().map(|(id, _)| *id).collect::<Vec<_>>();
        if found.len() == expected.len() && ids(found) != ids(expected) {
            return Some("reference numbers differ".to_owned());
        }
        let reads = |reads: &[(i32, Alignment)]| {
            reads
                .iter()
                .map(|(_, read)| read.clone())
                .collect::<Vec<_>>()
        };
        difference(&reads(found), &reads(expected))
    }

    fn cram_reads(name: &str, fetch: &mut Fetch) -> Result<Vec<(i32, Alignment)>, Error> {
        let mut reader = open(name);
        let cram = Cram::read(&mut reader)?;
        let mut reads = Vec::new();
        cram.records(&mut reader, fetch, |id, read| reads.push((id, read)))?;
        Ok(reads)
    }

    /// The htsjdk library writes an empty block with its method, for example rANS, and no data
    /// to decode. The 1000 Genomes `GRCh38` CRAM files have such blocks. The htslib library reads
    /// a block of no bytes as empty, whatever its method.
    #[test]
    fn empty_blocks_need_no_decoding() {
        // Method 4 (rANS), content 4 (external), id 7, packed size, raw size 0, data.
        let bare = sealed(&[4, 4, 7, 0, 0]);
        let header = sealed(&[4, 4, 7, 9, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]);
        for bytes in [bare, header] {
            let found = alone(&bytes).unwrap();
            assert_eq!((found.content, found.id, found.data.len()), (4, 7, 0));
        }
        assert!(alone(&sealed(&[4, 4, 7, 2, 1, 0xAA, 0xBB])).is_err());
    }

    /// A block with room for the largest slice.
    fn alone(bytes: &[u8]) -> Result<Block, Error> {
        let mut room = LIMIT;
        block(&mut Bytes::new(bytes), &mut room)
    }

    /// A block with its CRC32 after it, as CRAM 3 has it.
    fn sealed(block: &[u8]) -> Vec<u8> {
        [block, &crate::crc::update(0, block).to_le_bytes()].concat()
    }

    /// Each block takes its size from the room of its slice, before genie decodes it.
    #[test]
    fn blocks_stop_at_the_room_of_their_slice() {
        let plain = sealed(&[0, 4, 7, 6, 6, 1, 2, 3, 4, 5, 6]);
        let mut room = 10;
        let found = block(&mut Bytes::new(&plain), &mut room).unwrap();
        assert_eq!((found.data.as_slice(), room), (&[1, 2, 3, 4, 5, 6][..], 4));
        assert!(block(&mut Bytes::new(&plain), &mut room).is_err());
        // A gzip block with more data than its size says.
        let packed = gzip::compress(&[b'A'; 5_000]);
        let size = u8::try_from(packed.len()).unwrap();
        let gzipped = |raw: u16| {
            let [high, low] = raw.to_be_bytes();
            sealed(&[&[1, 4, 7, size, 0x80 | high, low][..], &packed].concat())
        };
        assert_eq!(alone(&gzipped(5_000)).unwrap().data.len(), 5_000);
        assert!(alone(&gzipped(4_000)).is_err());
    }

    /// CRAM 3 has a CRC32 for each container header and for each block. A changed bit is an
    /// error, and no wrong read comes from it.
    #[test]
    fn changed_bits_give_an_error() {
        let contigs = reference();
        let whole = std::fs::read(data("cram30.cram")).unwrap();
        let read = |bytes: &[u8]| -> Result<usize, Error> {
            let mut reader = Cursor::new(bytes);
            let cram = Cram::read(&mut reader)?;
            let mut count = 0;
            cram.records(&mut reader, &mut fetcher(&contigs), |_, _| count += 1)?;
            Ok(count)
        };
        assert!(read(&whole).unwrap() > 0);
        // The containers of the reads start after the one of the header. The 38 bytes of the last
        // container hold no reads.
        let start = Cram::read(&mut Cursor::new(&whole)).unwrap().first;
        let (first, last) = (usize::try_from(start).unwrap(), whole.len() - 38);
        for step in 0..40 {
            let at = first + step * (last - first) / 40;
            let mut changed = whole.clone();
            changed[at] ^= 0x10;
            assert!(read(&changed).is_err(), "byte {at}");
        }
    }

    #[test]
    fn headers_name_the_references_and_read_groups() {
        let cram = Cram::read(&mut open("cram30.cram")).unwrap();
        assert_eq!(cram.version, (3, 0));
        assert_eq!(
            cram.references,
            [
                ("chr1".to_owned(), 120_000),
                ("chr2".to_owned(), 50_003),
                ("chrM".to_owned(), 16_569)
            ]
        );
        assert_eq!(cram.groups, ["groupA", "groupB"]);
        assert_eq!(cram.samples, ["A", "B"]);
        assert_eq!(
            Cram::read(&mut open("cram31.cram")).unwrap().version,
            (3, 1)
        );
        let error = Cram::read(&mut open("cram.bam")).unwrap_err();
        assert!(matches!(error, Error::Invalid(Reason::NotCram)), "{error}");
    }

    #[test]
    fn built_indexes_match_samtools() {
        for name in [
            "cram30.cram",
            "cram-embed.cram",
            "cram-noref.cram",
            "cram-multi.cram",
        ] {
            let mut reader = open(name);
            let cram = Cram::read(&mut reader).unwrap();
            let built = gzip::inflate(&cram.index(&mut reader).unwrap()).unwrap();
            let packed = std::fs::read(data(&format!("{name}.crai"))).unwrap();
            let expected = gzip::inflate(&packed).unwrap();
            assert_eq!(
                String::from_utf8_lossy(&built),
                String::from_utf8_lossy(&expected),
                "{name}"
            );
        }
    }

    #[test]
    fn substitution_matrices_list_the_other_bases_by_code() {
        // 0x1B is 00 01 10 11, so the other bases in ACGTN order get codes 0 to 3.
        let table = substitutions(&[0x1B, 0x1B, 0x1B, 0x1B, 0xE4]);
        assert_eq!(table[0], *b"CGTN");
        assert_eq!(table[2], *b"ACTN");
        // 0xE4 is 11 10 01 00, so A gets 3, C 2, G 1 and T 0.
        assert_eq!(table[4], *b"TGCA");
    }

    #[test]
    fn cram_3_0_reads_equal_the_bam_reads() {
        let contigs = reference();
        let expected = bam_reads();
        for name in ["cram30.cram", "cram-multi.cram", "cram31.cram"] {
            let reads = cram_reads(name, &mut fetcher(&contigs)).unwrap();
            assert_eq!(compare(&reads, &expected), None, "{name}");
        }
    }

    #[test]
    fn embedded_and_reference_free_files_need_no_reference() {
        let expected = bam_reads();
        for name in ["cram-embed.cram", "cram-noref.cram"] {
            let mut none = |_: usize, _: Region| Err::<Vec<u8>, String>("no reference".to_owned());
            let reads = cram_reads(name, &mut none).unwrap();
            assert_eq!(compare(&reads, &expected), None, "{name}");
        }
    }

    #[test]
    fn region_queries_equal_the_bam_queries() {
        let contigs = reference();
        let mut reader = open("cram30.cram");
        let cram = Cram::read(&mut reader).unwrap();
        let index = crai::Index::read(File::open(data("cram30.cram.crai")).unwrap()).unwrap();
        let bai = bai::Index::read(File::open(data("cram.bam.bai")).unwrap()).unwrap();
        let mut bgzf = Bgzf::new(File::open(data("cram.bam")).unwrap());
        for (reference, start, end) in [
            (0, 0, 1_000),
            (0, 19_000, 21_000),
            (0, 59_000, 61_000),
            (1, 0, 50_003),
            (2, 5_000, 6_000),
        ] {
            let region = Region::between(start, end);
            let mut found = Vec::new();
            let records = cram
                .query(
                    &index,
                    &mut reader,
                    reference,
                    region,
                    &mut fetcher(&contigs),
                    |read| {
                        found.push(read);
                    },
                )
                .unwrap();
            let bytes = index.bytes(i32::try_from(reference).unwrap(), region);
            assert!(records >= found.len() as u64 && bytes > 0);
            let mut expected = Vec::new();
            bam::query(&bai, &mut bgzf, reference, region, |read| {
                expected.push(read);
                Ok(())
            })
            .unwrap();
            assert!(!expected.is_empty(), "{reference} {region:?}");
            assert_eq!(
                difference(&found, &expected),
                None,
                "{reference} {region:?}"
            );
        }
    }

    /// Each read of a region comes with a BAM record that gives back the same read, with its
    /// tags and its read group.
    #[test]
    fn region_records_give_back_their_reads() {
        let contigs = reference();
        let mut reader = open("cram31.cram");
        let cram = Cram::read(&mut reader).unwrap();
        let index = crai::Index::read(File::open(data("cram31.cram.crai")).unwrap()).unwrap();
        let region = Region::between(19_000, 21_000);
        let mut reads = Vec::new();
        let fetch = &mut fetcher(&contigs);
        cram.query(&index, &mut reader, 0, region, fetch, |read| {
            reads.push(read);
        })
        .unwrap();
        let mut records = Vec::new();
        cram.query_records(&index, &mut reader, 0, region, fetch, |record, read| {
            records.push((record.to_vec(), read));
        })
        .unwrap();
        assert_eq!(records.len(), reads.len());
        for ((record, read), expected) in records.iter().zip(&reads) {
            assert_eq!(read, expected);
            assert_eq!(bam::decode(record).unwrap(), (0, expected.clone()));
        }
        assert!(reads.iter().any(|read| read.tags.get(*b"RG").is_some()));
    }

    /// A page of the web viewer has a piece of the genome. The reads of a region of the piece
    /// come from slices that go on outside it. They are the reads that the whole genome gives,
    /// with N for each base that comes from outside the piece.
    #[test]
    fn unknown_bases_of_the_reference_give_n() {
        let contigs = reference();
        let mut reader = open("cram30.cram");
        let cram = Cram::read(&mut reader).unwrap();
        let index = crai::Index::read(File::open(data("cram30.cram.crai")).unwrap()).unwrap();
        let region = Region::between(19_000, 21_000);
        let mut all = Vec::new();
        cram.query(
            &index,
            &mut reader,
            0,
            region,
            &mut fetcher(&contigs),
            |read| all.push(read),
        )
        .unwrap();
        let mut piece = |id: usize, wanted: Region| {
            assert!(region.start() <= wanted.start() && wanted.end() <= region.end());
            fetcher(&contigs)(id, wanted)
        };
        let cram = Cram {
            known: Some(region),
            ..cram
        };
        let mut found = Vec::new();
        cram.query(&index, &mut reader, 0, region, &mut piece, |read| {
            found.push(read);
        })
        .unwrap();
        assert_eq!(found.len(), all.len());
        let (mut inside, mut over) = (0, 0);
        for (read, whole) in found.iter().zip(&all) {
            let span = whole.span();
            if region.start() <= span.start() && span.end() <= region.end() {
                assert_eq!(read, whole);
                inside += 1;
                continue;
            }
            assert_eq!(
                (&read.name, read.start, &read.cigar, &read.qualities),
                (&whole.name, whole.start, &whole.cigar, &whole.qualities)
            );
            let same = |(base, known): (&u8, &u8)| base == known || *base == b'N';
            assert_eq!(read.bases.len(), whole.bases.len());
            assert!(read.bases.iter().zip(&whole.bases).all(same));
            assert_ne!(read.bases, whole.bases);
            assert!(!read.bases.contains(&0));
            over += 1;
        }
        assert!(inside > 0 && over > 0, "{inside} {over}");
        // A piece that holds a whole slice still finds a wrong genome.
        let mut wrong = |id: usize, wanted: Region| {
            fetcher(&contigs)(id, wanted).map(|bases| vec![b'A'; bases.len()])
        };
        for (known, fails) in [(region, false), (Region::between(0, 60_000), true)] {
            let cram = Cram {
                known: Some(known),
                ..cram.clone()
            };
            let read = cram.query(&index, &mut reader, 0, region, &mut wrong, |_| {});
            assert_eq!(read.is_err(), fails, "{known:?}");
        }
        // Nothing asks for the bases of slices beside the piece.
        let cram = Cram {
            known: Some(Region::between(110_000, 120_000)),
            ..cram
        };
        let mut none = |_: usize, _: Region| Err("no bases".to_owned());
        let mut reads = 0;
        cram.query(&index, &mut reader, 0, region, &mut none, |_| reads += 1)
            .unwrap();
        assert_eq!(reads, all.len());
    }

    /// The query asks for the parts that the index names, and it does not read the slices between
    /// them.
    #[test]
    fn queries_read_only_the_parts_that_the_index_names() {
        let contigs = reference();
        for name in ["cram30.cram", "cram-multi.cram", "cram31.cram"] {
            let index = crai::Index::read(open(&format!("{name}.crai"))).unwrap();
            let cram = Cram::read(&mut open(name)).unwrap();
            for (reference, start, end) in [(0, 0, 1_000), (0, 59_000, 61_000), (2, 5_000, 6_000)] {
                let region = Region::between(start, end);
                let mut file = Traced::open(name);
                let mut reads = 0;
                cram.query(
                    &index,
                    &mut file,
                    reference,
                    region,
                    &mut fetcher(&contigs),
                    |_| reads += 1,
                )
                .unwrap();
                let parts = index.parts(i32::try_from(reference).unwrap(), region);
                assert_eq!(file.outside(&parts), [], "{name} {region:?}");
                assert!(reads > 0, "{name} {region:?}");
            }
        }
    }

    /// The compression header of a container ends where its first slice starts. A reader of one
    /// slice does not need the other slices.
    #[test]
    fn compression_headers_need_no_slices() {
        let start = Cram::read(&mut open("cram30.cram")).unwrap().first;
        let mut file = Traced::open("cram30.cram");
        let (found, _) = compression_at(&mut file, start).unwrap();
        let first = found.data() + found.landmarks[0];
        assert!(first < found.end());
        let head = (start, start + HEAD_READ);
        assert_eq!(file.outside(&[head]), []);
        assert_eq!(file.taken.last().unwrap().1, first);
    }

    #[test]
    fn a_different_reference_fails_the_slice_check() {
        let mut contigs = reference();
        for base in &mut contigs[0][1_000..1_100] {
            *base = if *base == b'A' { b'C' } else { b'A' };
        }
        let error = cram_reads("cram30.cram", &mut fetcher(&contigs)).unwrap_err();
        assert!(
            matches!(error, Error::Invalid(Reason::CramReference)),
            "{error}"
        );
    }

    #[test]
    fn unread_compressions_say_which() {
        let contigs = reference();
        let error = cram_reads("cram-xz.cram", &mut fetcher(&contigs)).unwrap_err();
        assert!(
            matches!(error, Error::Invalid(Reason::CramOldCodec)),
            "{error}"
        );
        let error = cram_reads("cram-codecs.cram", &mut fetcher(&contigs)).unwrap_err();
        assert!(
            matches!(error, Error::Invalid(Reason::CramNewCodec)),
            "{error}"
        );
    }
}
