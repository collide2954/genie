//! BCF is the binary form of VCF that bcftools writes. It is a BGZF file with the text of a VCF
//! header and records of typed values. A record names its contig, filters and fields by
//! their places in dictionaries that the header gives.

use std::io::{ErrorKind, Read, Seek};

use genie_core::Region;
use genie_core::haplotag::{Phased, phase_set};
use genie_core::shown;
use genie_core::variant::{self, Call, Fraction, Genotype, Reads, Variant};

use crate::annotations::{self, Layout};
use crate::bgzf::Bgzf;
use crate::features::Entry;
use crate::tabix::Index;
use crate::table::Table;
use crate::{Error, Reason, genotypes, sv, vcf};

const MAGIC: &[u8; 3] = b"BCF";
const TEXT_LIMIT: usize = 1 << 28;
const RECORD_LIMIT: usize = 1 << 28;
const DICTIONARY_LIMIT: usize = 1 << 20;
/// The bytes of the fixed fields at the start of a record.
const FIXED: usize = 24;
const PASS: &str = "PASS";
const MISSING_FLOAT: u32 = 0x7F80_0001;
const END_FLOAT: u32 = 0x7F80_0002;
const INT8: u8 = 1;
const INT16: u8 = 2;
const INT32: u8 = 3;
const FLOAT: u8 = 5;
const CHAR: u8 = 7;

/// The header of a BCF file.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Header {
    /// The contigs, in the order of their dictionary.
    pub contigs: Vec<String>,
    /// The dictionary of strings. PASS comes first, then the IDs of the FILTER, INFO and FORMAT
    /// lines.
    strings: Vec<String>,
    /// The samples and the INFO lines, as in a VCF header.
    pub vcf: vcf::Header,
}

/// Reads the header at the start of the file, after which the records start.
pub fn header(reader: &mut impl Read) -> Result<Header, Error> {
    let mut magic = [0; 5];
    reader
        .read_exact(&mut magic)
        .map_err(|_| Error::Invalid(Reason::NotBcf))?;
    if &magic[..3] != MAGIC || magic[3] != 2 {
        return Err(Error::Invalid(Reason::NotBcf));
    }
    let mut size = [0; 4];
    reader.read_exact(&mut size)?;
    let size = u32::from_le_bytes(size) as usize;
    if size > TEXT_LIMIT {
        return Err(Error::Invalid(Reason::NotBcf));
    }
    let mut text = vec![0; size];
    reader.read_exact(&mut text)?;
    let text = String::from_utf8_lossy(&text);
    let text = text.trim_end_matches('\0');
    let mut strings = vec![PASS.to_owned()];
    let mut contigs = Vec::new();
    for line in text.lines() {
        let words = ["##FILTER=<", "##INFO=<", "##FORMAT=<"]
            .iter()
            .find_map(|prefix| line.strip_prefix(prefix));
        let (list, body) = match (words, line.strip_prefix("##contig=<")) {
            (Some(body), _) => (&mut strings, body),
            (None, Some(body)) => (&mut contigs, body),
            (None, None) => continue,
        };
        if let Some(id) = attribute(body, "ID") {
            let place = attribute(body, "IDX").and_then(|text| text.parse().ok());
            insert(list, id, place);
        }
    }
    Ok(Header {
        contigs,
        strings,
        vcf: vcf::header(text.as_bytes())?,
    })
}

/// The value of an attribute of a header line, as `DP` for `ID` in `ID=DP,Number=1,…>`.
fn attribute<'a>(body: &'a str, key: &str) -> Option<&'a str> {
    let mut rest = body;
    loop {
        let (name, after) = rest.split_once('=')?;
        let name = name.trim_start_matches(',');
        if let Some(quoted) = after.strip_prefix('"') {
            let mut escaped = false;
            let end = quoted.char_indices().find_map(|(at, character)| {
                let close = !escaped && character == '"';
                escaped = !escaped && character == '\\';
                close.then_some(at)
            })?;
            if name == key {
                return Some(&quoted[..end]);
            }
            rest = &quoted[end + 1..];
        } else {
            let end = after.find([',', '>']).unwrap_or(after.len());
            if name == key {
                return Some(&after[..end]);
            }
            rest = &after[end..];
        }
    }
}

/// Puts an ID in a dictionary at its IDX, or else at the end if the dictionary does not have it
/// yet.
fn insert(list: &mut Vec<String>, id: &str, place: Option<usize>) {
    match place {
        Some(place) if place < DICTIONARY_LIMIT => {
            if list.len() <= place {
                list.resize(place + 1, String::new());
            }
            id.clone_into(&mut list[place]);
        }
        _ => {
            if !list.iter().any(|known| known == id) {
                list.push(id.to_owned());
            }
        }
    }
}

/// Reads the next record into `bytes`. Gives the length of its shared part, or nothing at the
/// end of the file.
fn next(reader: &mut impl Read, bytes: &mut Vec<u8>) -> Result<Option<usize>, Error> {
    let mut lengths = [0; 8];
    match reader.read_exact(&mut lengths) {
        Ok(()) => {}
        Err(error) if error.kind() == ErrorKind::UnexpectedEof => return Ok(None),
        Err(error) => return Err(error.into()),
    }
    let shared = u32::from_le_bytes([lengths[0], lengths[1], lengths[2], lengths[3]]) as usize;
    let individual = u32::from_le_bytes([lengths[4], lengths[5], lengths[6], lengths[7]]) as usize;
    if shared < FIXED || shared + individual > RECORD_LIMIT {
        return Err(bad());
    }
    bytes.resize(shared + individual, 0);
    reader.read_exact(bytes)?;
    Ok(Some(shared))
}

/// The contig, the start and the end of a record, from its fixed fields.
fn place(bytes: &[u8]) -> Result<(usize, u64, u64), Error> {
    let mut values = Values { data: bytes, at: 0 };
    let contig = usize::try_from(values.i32()?).map_err(|_| bad())?;
    let start = u64::try_from(values.i32()?).unwrap_or(0);
    let length = u64::try_from(values.i32()?).unwrap_or(1).max(1);
    Ok((contig, start, start + length))
}

/// The contig of a record and its variant. The annotations of the `layouts` leave the INFO and
/// go into the variant, as for VCF.
fn record(
    bytes: &[u8],
    shared: usize,
    header: &Header,
    layouts: &[Layout],
) -> Result<(usize, Variant), Error> {
    let (contig, start, end) = place(bytes)?;
    let mut values = Values {
        data: &bytes[..shared],
        at: 12,
    };
    let quality = values.u32()?;
    let quality = (quality != MISSING_FLOAT)
        .then(|| f32::from_bits(quality))
        .filter(|quality| quality.is_finite());
    let counts = values.u32()?;
    let (alleles, infos) = (counts >> 16, counts & 0xFFFF);
    let layout = values.u32()?;
    let (formats, samples) = (layout >> 24, layout & 0x00FF_FFFF);
    let id = values.text_value()?;
    let mut texts = Vec::new();
    for _ in 0..alleles {
        texts.push(values.text_value()?);
    }
    let (kind, count) = values.kind()?;
    let filters: Vec<&str> = values
        .ints(kind, count)?
        .into_iter()
        .flatten()
        .filter_map(|place| header.string(place))
        .collect();
    let mut info = Vec::new();
    for _ in 0..infos {
        let key = values.int()?.and_then(|place| header.string(place));
        let value = values.info_value()?;
        if let Some(key) = key {
            info.push(value.map_or_else(|| key.to_owned(), |value| format!("{key}={value}")));
        }
    }
    let info = if info.is_empty() {
        ".".to_owned()
    } else {
        info.join(";")
    };
    let samples = (formats, samples);
    let (calls, genotypes) = genotypes(&bytes[shared..], samples, header, alleles > 2)?;
    let mut texts = texts.into_iter();
    let reference = texts.next().unwrap_or_default();
    let mut alternates: Vec<String> = texts.collect();
    if alternates.is_empty() {
        alternates.push(".".to_owned());
    }
    let span = if sv::is_breakend(&alternates[0], &info) {
        Region::between(start, start + (reference.len() as u64).max(1))
    } else {
        Region::between(start, end)
    };
    let structure = sv::structure(&reference, &alternates[0], &info, span);
    let (annotations, kept) = annotations::split(&info, layouts);
    let variant = Variant {
        id: if id == "." { String::new() } else { id },
        span,
        reference,
        alternates,
        quality,
        filter: if filters.is_empty() {
            ".".to_owned()
        } else {
            filters.join(";")
        },
        info: kept.into_owned(),
        annotations,
        structure,
        calls,
        genotypes,
        compared: None,
    };
    Ok((contig, variant))
}

/// The calls of the samples, from their GT field. The numbers of the alleles come too when the
/// calls do not tell how often a sample has each of the `several` alternate alleles.
fn genotypes(
    bytes: &[u8],
    (formats, samples): (u32, u32),
    header: &Header,
    several: bool,
) -> Result<(Vec<Call>, Vec<Genotype>), Error> {
    let samples = samples as usize;
    let mut values = Values { data: bytes, at: 0 };
    for _ in 0..formats {
        let key = values.int()?.and_then(|place| header.string(place));
        let (kind, count) = values.kind()?;
        let size = width(kind)? * count;
        let data = values.take(size * samples)?;
        if key == Some("GT") {
            // The genotypes are integers. Values of another type give an error here.
            values.ints(kind, 0)?;
            let texts = (0..samples).map(|sample| {
                let at = size * sample;
                let alleles = Values { data, at }.ints(kind, count);
                genotype_text(&alleles.unwrap_or_default())
            });
            return Ok(variant::genotypes(texts, several));
        }
    }
    Ok((vec![Call::Missing; samples], Vec::new()))
}

/// The GT values of a sample as the text of a VCF file. Each allele is (allele + 1) << 1 with the
/// phase in the low bit, and a missing allele is 0.
fn genotype_text(alleles: &[Option<i32>]) -> String {
    let alleles: Vec<String> = alleles
        .iter()
        .map(|allele| match allele {
            Some(value) if value >> 1 > 0 => ((value >> 1) - 1).to_string(),
            _ => ".".to_owned(),
        })
        .collect();
    alleles.join("/")
}

/// The GT values of a sample as VCF text with their phase, which is in the low bit of each allele
/// after the first one.
fn phased_text(alleles: &[Option<i32>]) -> String {
    let mut text = String::new();
    for (place, value) in alleles.iter().enumerate() {
        let value = value.unwrap_or_default();
        if place > 0 {
            text.push(if value & 1 == 1 { '|' } else { '/' });
        }
        match value >> 1 {
            number if number > 0 => text.push_str(&(number - 1).to_string()),
            _ => text.push('.'),
        }
    }
    text
}

/// The alleles of a record, with the reference allele first.
fn alleles(bytes: &[u8], shared: usize) -> Result<Vec<String>, Error> {
    let mut values = Values {
        data: &bytes[..shared],
        at: 16,
    };
    let counts = values.u32()?;
    values.at = FIXED;
    values.text_value()?;
    (0..counts >> 16).map(|_| values.text_value()).collect()
}

/// The phased heterozygous SNV of a sample of a record. It has the base of each haplotype from a
/// phased GT and the phase set from PS. Nothing for a record without the sample, for a call
/// that is not phased or not heterozygous, or for alleles that are not one base.
fn phased(
    bytes: &[u8],
    shared: usize,
    header: &Header,
    sample: usize,
) -> Result<Option<Phased>, Error> {
    let (_, start, _) = place(bytes)?;
    let layout = Values {
        data: &bytes[..shared],
        at: 20,
    }
    .u32()?;
    let (formats, samples) = (layout >> 24, (layout & 0x00FF_FFFF) as usize);
    if sample >= samples {
        return Ok(None);
    }
    let mut values = Values {
        data: &bytes[shared..],
        at: 0,
    };
    let (mut genotype, mut set) = (Vec::new(), 0);
    for _ in 0..formats {
        let key = values.int()?.and_then(|place| header.string(place));
        let (kind, length) = values.kind()?;
        let size = width(kind)? * length;
        values.take(size * sample)?;
        let integers = matches!(kind, INT8 | INT16 | INT32);
        match key {
            Some("GT") if integers => genotype = values.ints(kind, length)?,
            Some("PS") if integers => {
                let found = values.ints(kind, length)?.first().copied().flatten();
                set = found
                    .and_then(|value| u64::try_from(value).ok())
                    .unwrap_or(0);
            }
            Some("PS") if kind == CHAR => set = phase_set(&values.text(size)?),
            _ => {
                values.take(size)?;
            }
        }
        values.take(size * (samples - sample - 1))?;
    }
    let [Some(first), Some(second)] = genotype[..] else {
        return Ok(None);
    };
    if second & 1 == 0 {
        return Ok(None);
    }
    let alleles = alleles(bytes, shared)?;
    let base = |value: i32| -> Option<u8> {
        let allele = alleles.get(usize::try_from((value >> 1) - 1).ok()?)?;
        let base = allele.as_bytes().first()?.to_ascii_uppercase();
        (allele.len() == 1 && b"ACGT".contains(&base)).then_some(base)
    };
    let (Some(one), Some(other)) = (base(first), base(second)) else {
        return Ok(None);
    };
    Ok((one != other).then_some(Phased {
        position: start,
        bases: [one, other],
        set,
    }))
}

/// The phased heterozygous SNVs of a sample in a region, with the CSI index of the file.
pub fn phased_sites<R: Read + Seek>(
    index: &Index,
    reader: &mut Bgzf<R>,
    header: &Header,
    place: (&str, Region),
    sample: usize,
) -> Result<Vec<Phased>, Error> {
    let mut found = Vec::new();
    records(index, reader, header, place, |bytes, shared| {
        found.extend(phased(bytes, shared, header, sample)?);
        Ok(())
    })?;
    Ok(found)
}

/// The phased heterozygous SNVs of a sample in all of a file without an index.
pub fn read_phased(mut reader: impl Read, sample: usize) -> Result<Table<Phased>, Error> {
    let header = header(&mut reader)?;
    let mut rows = Vec::new();
    let mut bytes = Vec::new();
    while let Some(shared) = next(&mut reader, &mut bytes)? {
        let (contig, ..) = place(&bytes)?;
        if let Some(site) = phased(&bytes, shared, &header, sample)? {
            let name = header.contigs.get(contig).ok_or_else(bad)?.clone();
            let span = Region::between(site.position, site.position + 1);
            rows.push((name, span, site));
        }
    }
    Ok(Table::new(rows))
}

/// The contig of a record, and the genotype of one of its samples, as for VCF. Nothing for a
/// record without the sample or without genotypes.
fn genotype(
    bytes: &[u8],
    shared: usize,
    header: &Header,
    sample: usize,
) -> Result<Option<shown::Record>, Error> {
    let (_, variant) = record(bytes, shared, header, &[])?;
    let layout = Values {
        data: &bytes[..shared],
        at: 20,
    }
    .u32()?;
    let (formats, samples) = (layout >> 24, (layout & 0x00FF_FFFF) as usize);
    if sample >= samples {
        return Ok(None);
    }
    let mut values = Values {
        data: &bytes[shared..],
        at: 0,
    };
    let mut texts: Vec<(&str, String)> = Vec::new();
    for _ in 0..formats {
        let key = values.int()?.and_then(|place| header.string(place));
        let (kind, length) = values.kind()?;
        let size = width(kind)? * length;
        values.take(size * sample)?;
        let mut own = Values {
            data: values.take(size)?,
            at: 0,
        };
        values.take(size * (samples - sample - 1))?;
        let text = match key {
            Some("GT") => phased_text(&own.ints(kind, length)?),
            _ => own.value(kind, length)?,
        };
        texts.extend(key.map(|key| (key, text)));
    }
    let alternates = genotypes::named(variant.alternates.into_iter());
    let record = shown::Record::new(variant.span, &variant.reference, alternates);
    let texts = texts.iter().map(|(key, text)| (*key, text.as_str()));
    Ok(genotypes::judged(record, &variant.filter, texts))
}

/// The genotypes of a sample in a region, with the CSI index of the file.
pub fn sample_records<R: Read + Seek>(
    index: &Index,
    reader: &mut Bgzf<R>,
    header: &Header,
    place: (&str, Region),
    sample: usize,
) -> Result<Vec<shown::Record>, Error> {
    let mut found = Vec::new();
    records(index, reader, header, place, |bytes, shared| {
        found.extend(genotype(bytes, shared, header, sample)?);
        Ok(())
    })?;
    Ok(found)
}

/// The genotypes of a sample in some regions, from a file without an index. The answer has the
/// records of each region, in the order of the regions.
pub fn read_sample(
    mut reader: impl Read,
    sample: usize,
    regions: &[(&str, Region)],
) -> Result<Vec<Vec<shown::Record>>, Error> {
    let header = header(&mut reader)?;
    let mut found = genotypes::Found::new(regions);
    let mut bytes = Vec::new();
    while let Some(shared) = next(&mut reader, &mut bytes)? {
        let (contig, ..) = place(&bytes)?;
        let contig = header.contigs.get(contig).ok_or_else(bad)?;
        let mut own = Ok(None);
        found.add(contig, || {
            own = genotype(&bytes, shared, &header, sample);
            own.as_mut().ok().and_then(Option::take)
        });
        own?;
    }
    Ok(found.records)
}

/// The B-allele frequency of a sample of a record, from its GT and its AD, DP, VAF, AF or BAF
/// values. Nothing for a record without the sample, or for a site that gives no fraction.
fn fraction(
    bytes: &[u8],
    shared: usize,
    header: &Header,
    sample: usize,
) -> Result<Option<Fraction>, Error> {
    let (_, start, _) = place(bytes)?;
    let layout = Values {
        data: &bytes[..shared],
        at: 20,
    }
    .u32()?;
    let (formats, samples) = (layout >> 24, (layout & 0x00FF_FFFF) as usize);
    if sample >= samples {
        return Ok(None);
    }
    let mut values = Values {
        data: &bytes[shared..],
        at: 0,
    };
    let mut call = Call::Missing;
    let mut reads = Reads::default();
    let count = |value: Option<i32>| value.and_then(|value| u32::try_from(value).ok());
    for _ in 0..formats {
        let key = values.int()?.and_then(|place| header.string(place));
        let (kind, length) = values.kind()?;
        let size = width(kind)? * length;
        values.take(size * sample)?;
        let integers = matches!(kind, INT8 | INT16 | INT32);
        match key {
            Some("GT") if integers => {
                call = Call::parse(&genotype_text(&values.ints(kind, length)?));
            }
            Some("AD") if integers => {
                let alleles = values.ints(kind, length)?;
                reads.alleles = alleles.into_iter().map(count).collect();
            }
            Some("DP") if integers => {
                reads.depth = values.ints(kind, length)?.first().copied().and_then(count);
            }
            Some("VAF" | "AF" | "BAF") if kind == FLOAT && reads.fractions.is_empty() => {
                reads.fractions = values.floats(length)?;
            }
            _ => {
                values.take(size)?;
            }
        }
        values.take(size * (samples - sample - 1))?;
    }
    Ok(Fraction::new(start, call, &reads))
}

impl Header {
    fn string(&self, place: i32) -> Option<&str> {
        let place = usize::try_from(place).ok()?;
        self.strings
            .get(place)
            .map(String::as_str)
            .filter(|text| !text.is_empty())
    }
}

/// Gives each record of a region to `each`, with the CSI index of the file. A record comes as its
/// bytes and the length of its shared part.
fn records<R: Read + Seek>(
    index: &Index,
    reader: &mut Bgzf<R>,
    header: &Header,
    (contig, region): (&str, Region),
    mut each: impl FnMut(&[u8], usize) -> Result<(), Error>,
) -> Result<(), Error> {
    let Some(wanted) = header.contigs.iter().position(|name| name == contig) else {
        return Ok(());
    };
    let mut bytes = Vec::new();
    for chunk in index.chunks(contig, region) {
        if reader.virtual_offset()? != chunk.start {
            reader.seek(chunk.start)?;
        }
        while reader.virtual_offset()? < chunk.end {
            let Some(shared) = next(reader, &mut bytes)? else {
                break;
            };
            let (place, start, end) = place(&bytes)?;
            if place != wanted || start >= region.end() {
                return Ok(());
            }
            if end > region.start() {
                each(&bytes, shared)?;
            }
        }
    }
    Ok(())
}

/// The variants of a region, with the CSI index of the file. A long INFO keeps its start and the
/// fields of the `keys`.
pub fn query<R: Read + Seek>(
    index: &Index,
    reader: &mut Bgzf<R>,
    header: &Header,
    place: (&str, Region),
    (layouts, keys): (&[Layout], &[String]),
) -> Result<Vec<Variant>, Error> {
    let mut found = Vec::new();
    records(index, reader, header, place, |bytes, shared| {
        found.push(vcf::short(record(bytes, shared, header, layouts)?.1, keys));
        Ok(())
    })?;
    Ok(found)
}

/// The B-allele frequencies of a sample in a region, with the CSI index of the file.
pub fn fractions<R: Read + Seek>(
    index: &Index,
    reader: &mut Bgzf<R>,
    header: &Header,
    place: (&str, Region),
    sample: usize,
) -> Result<Vec<Fraction>, Error> {
    let mut found = Vec::new();
    records(index, reader, header, place, |bytes, shared| {
        found.extend(fraction(bytes, shared, header, sample)?);
        Ok(())
    })?;
    Ok(found)
}

/// The B-allele frequencies of a sample in all of a file without an index.
pub fn read_fractions(mut reader: impl Read, sample: usize) -> Result<Table<Fraction>, Error> {
    let header = header(&mut reader)?;
    let mut rows = Vec::new();
    let mut bytes = Vec::new();
    while let Some(shared) = next(&mut reader, &mut bytes)? {
        let (contig, ..) = place(&bytes)?;
        if let Some(fraction) = fraction(&bytes, shared, &header, sample)? {
            let name = header.contigs.get(contig).ok_or_else(bad)?.clone();
            let span = Region::between(fraction.position, fraction.position + 1);
            rows.push((name, span, fraction));
        }
    }
    Ok(Table::new(rows))
}

/// All variants of a file, for a file without an index.
pub fn read_table(mut reader: impl Read) -> Result<(Header, Table<Variant>), Error> {
    let header = header(&mut reader)?;
    let layouts = annotations::layouts(&header.vcf.infos);
    let mut rows = Vec::new();
    let mut bytes = Vec::new();
    while let Some(shared) = next(&mut reader, &mut bytes)? {
        let (contig, variant) = record(&bytes, shared, &header, &layouts)?;
        let name = header.contigs.get(contig).ok_or_else(bad)?.clone();
        rows.push((name, variant.span, variant));
    }
    Ok((header, Table::new(rows)))
}

/// The IDs of the variants of a file, for the locus box.
pub fn names(mut reader: impl Read) -> Result<Vec<Entry>, Error> {
    let header = header(&mut reader)?;
    let mut entries = Vec::new();
    let mut bytes = Vec::new();
    while let Some(shared) = next(&mut reader, &mut bytes)? {
        let (contig, start, end) = place(&bytes)?;
        let mut values = Values {
            data: &bytes[..shared],
            at: FIXED,
        };
        let ids = values.text_value()?;
        let Some(contig) = header.contigs.get(contig) else {
            continue;
        };
        for name in ids.split(';').filter(|name| !matches!(*name, "" | ".")) {
            entries.push(Entry {
                name: name.to_owned(),
                contig: contig.clone(),
                span: Region::between(start, end),
            });
        }
    }
    Ok(entries)
}

fn bad() -> Error {
    Error::Invalid(Reason::BadBcf)
}

/// The bytes of a value of a type.
fn width(kind: u8) -> Result<usize, Error> {
    match kind {
        0 => Ok(0),
        INT8 | CHAR => Ok(1),
        INT16 => Ok(2),
        INT32 | FLOAT => Ok(4),
        _ => Err(bad()),
    }
}

/// A reader of the typed values of a record.
struct Values<'a> {
    data: &'a [u8],
    at: usize,
}

impl<'a> Values<'a> {
    fn take(&mut self, count: usize) -> Result<&'a [u8], Error> {
        let bytes = self
            .data
            .get(self.at..self.at.checked_add(count).ok_or_else(bad)?)
            .ok_or_else(bad)?;
        self.at += count;
        Ok(bytes)
    }

    fn u32(&mut self) -> Result<u32, Error> {
        let bytes = self.take(4)?;
        Ok(u32::from_le_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]))
    }

    fn i32(&mut self) -> Result<i32, Error> {
        Ok(self.u32()?.cast_signed())
    }

    /// The type and the number of the values that follow.
    fn kind(&mut self) -> Result<(u8, usize), Error> {
        let byte = self.take(1)?[0];
        let (kind, count) = (byte & 0x0F, usize::from(byte >> 4));
        if count < 15 {
            return Ok((kind, count));
        }
        let count = self
            .int()?
            .and_then(|count| usize::try_from(count).ok())
            .ok_or_else(bad)?;
        Ok((kind, count))
    }

    /// A typed integer, as a key or a count.
    fn int(&mut self) -> Result<Option<i32>, Error> {
        let (kind, count) = self.kind()?;
        Ok(self.ints(kind, count)?.first().copied().flatten())
    }

    /// Integers of a type, with nothing for a missing value. A vector stops at its end marker.
    fn ints(&mut self, kind: u8, count: usize) -> Result<Vec<Option<i32>>, Error> {
        let size = width(kind)?;
        let bytes = self.take(size * count)?;
        let (missing, end) = match kind {
            0 => return Ok(Vec::new()),
            INT8 => (i32::from(i8::MIN), i32::from(i8::MIN) + 1),
            INT16 => (i32::from(i16::MIN), i32::from(i16::MIN) + 1),
            INT32 => (i32::MIN, i32::MIN + 1),
            _ => return Err(bad()),
        };
        let mut found = Vec::with_capacity(count);
        for value in bytes.chunks(size) {
            let value = match value {
                [one] => i32::from(i8::from_le_bytes([*one])),
                [low, high] => i32::from(i16::from_le_bytes([*low, *high])),
                [a, b, c, d] => i32::from_le_bytes([*a, *b, *c, *d]),
                _ => return Err(bad()),
            };
            if value == end {
                break;
            }
            found.push((value != missing).then_some(value));
        }
        Ok(found)
    }

    fn floats(&mut self, count: usize) -> Result<Vec<Option<f32>>, Error> {
        let bytes = self.take(4 * count)?;
        let mut found = Vec::with_capacity(count);
        for word in bytes.chunks(4) {
            let bits = u32::from_le_bytes([word[0], word[1], word[2], word[3]]);
            if bits == END_FLOAT {
                break;
            }
            found.push((bits != MISSING_FLOAT).then(|| f32::from_bits(bits)));
        }
        Ok(found)
    }

    fn text(&mut self, count: usize) -> Result<String, Error> {
        let bytes = self.take(count)?;
        let end = bytes
            .iter()
            .position(|byte| *byte == 0)
            .unwrap_or(bytes.len());
        Ok(String::from_utf8_lossy(&bytes[..end]).into_owned())
    }

    /// A typed string, as the ID or an allele.
    fn text_value(&mut self) -> Result<String, Error> {
        let (kind, count) = self.kind()?;
        if kind == CHAR {
            return self.text(count);
        }
        self.take(width(kind)? * count)?;
        Ok(String::new())
    }

    /// The value of an INFO field as VCF text, or nothing for a flag.
    fn info_value(&mut self) -> Result<Option<String>, Error> {
        let (kind, count) = self.kind()?;
        if kind == 0 || count == 0 {
            self.take(width(kind)? * count)?;
            return Ok(None);
        }
        self.value(kind, count).map(Some)
    }

    /// Some values as VCF text.
    fn value(&mut self, kind: u8, count: usize) -> Result<String, Error> {
        let joined = |items: Vec<String>| items.join(",");
        Ok(match kind {
            CHAR => self.text(count)?,
            FLOAT => joined(
                self.floats(count)?
                    .into_iter()
                    .map(|value| value.map_or_else(|| ".".to_owned(), |value| value.to_string()))
                    .collect(),
            ),
            _ => joined(
                self.ints(kind, count)?
                    .into_iter()
                    .map(|value| value.map_or_else(|| ".".to_owned(), |value| value.to_string()))
                    .collect(),
            ),
        })
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use std::io::{Cursor, Write};

    use genie_core::Region;
    use genie_core::shown;
    use genie_core::variant::{Call, Sv};

    use super::{
        Header, fraction, fractions, genotype, genotypes, header, names, phased, phased_sites,
        phased_text, query, read_fractions, read_phased, read_sample, read_table, sample_records,
    };
    use crate::annotations;
    use crate::bgzf::{self, Bgzf};
    use crate::binning::{Builder, Scheme, put};
    use crate::tabix::Index;
    use crate::{Error, Reason};

    const HEADER: &str = "##fileformat=VCFv4.2\n\
        ##FILTER=<ID=PASS,Description=\"All filters passed\",IDX=0>\n\
        ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\",IDX=1>\n\
        ##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\",IDX=2>\n\
        ##INFO=<ID=DB,Number=0,Type=Flag,Description=\"dbSNP, \\\"build\\\" 151\",IDX=3>\n\
        ##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl \
        VEP. Format: Allele|Consequence|IMPACT|SYMBOL\",IDX=4>\n\
        ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of the variant\",IDX=5>\n\
        ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\",IDX=6>\n\
        ##FILTER=<ID=q10,Description=\"Quality below 10\",IDX=7>\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\",IDX=8>\n\
        ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\",IDX=1>\n\
        ##contig=<ID=chr1,length=10000,IDX=0>\n\
        ##contig=<ID=chr2,length=5000,IDX=1>\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n";

    enum Value {
        Flag,
        Ints(Vec<i32>),
        Floats(Vec<f32>),
        Text(String),
    }

    struct Record {
        contig: i32,
        position: i32,
        length: i32,
        quality: Option<f32>,
        id: &'static str,
        alleles: &'static [&'static str],
        filters: &'static [i32],
        infos: Vec<(i32, Value)>,
        /// The two alleles of each sample, each as (allele + 1) << 1. A missing allele is 0, and
        /// the value -127 ends a haploid call.
        calls: [[i8; 2]; 2],
    }

    fn descriptor(out: &mut Vec<u8>, kind: u8, count: usize) {
        if count < 15 {
            out.push((u8::try_from(count).unwrap() << 4) | kind);
        } else {
            out.push(0xF0 | kind);
            out.push(0x13);
            out.extend(i32::try_from(count).unwrap().to_le_bytes());
        }
    }

    fn int(out: &mut Vec<u8>, value: i32) {
        out.push(0x11);
        out.push(i8::try_from(value).unwrap().to_le_bytes()[0]);
    }

    fn text(out: &mut Vec<u8>, value: &str) {
        descriptor(out, 7, value.len());
        out.extend(value.as_bytes());
    }

    fn shared(record: &Record) -> Vec<u8> {
        let mut out = Vec::new();
        for value in [record.contig, record.position, record.length] {
            out.extend(value.to_le_bytes());
        }
        let quality = record.quality.map_or(0x7F80_0001, f32::to_bits);
        out.extend(quality.to_le_bytes());
        let counts = (u32::try_from(record.alleles.len()).unwrap() << 16)
            | u32::try_from(record.infos.len()).unwrap();
        out.extend(counts.to_le_bytes());
        out.extend((1_u32 << 24 | 2).to_le_bytes());
        text(&mut out, record.id);
        for allele in record.alleles {
            text(&mut out, allele);
        }
        descriptor(&mut out, 1, record.filters.len());
        for filter in record.filters {
            out.push(i8::try_from(*filter).unwrap().to_le_bytes()[0]);
        }
        for (key, value) in &record.infos {
            int(&mut out, *key);
            match value {
                Value::Flag => out.push(0x00),
                Value::Ints(values) if values.iter().all(|value| i8::try_from(*value).is_ok()) => {
                    descriptor(&mut out, 1, values.len());
                    for value in values {
                        out.push(i8::try_from(*value).unwrap().to_le_bytes()[0]);
                    }
                }
                Value::Ints(values) => {
                    descriptor(&mut out, 2, values.len());
                    for value in values {
                        out.extend(i16::try_from(*value).unwrap().to_le_bytes());
                    }
                }
                Value::Floats(values) => {
                    descriptor(&mut out, 5, values.len());
                    for value in values {
                        out.extend(value.to_le_bytes());
                    }
                }
                Value::Text(value) => text(&mut out, value),
            }
        }
        out
    }

    fn individual(record: &Record) -> Vec<u8> {
        let mut out = Vec::new();
        int(&mut out, 8);
        descriptor(&mut out, 1, 2);
        for call in record.calls {
            out.extend(call.map(|allele| allele.to_le_bytes()[0]));
        }
        out
    }

    fn records() -> Vec<Record> {
        let csq = "CT|stop_gained|HIGH|GENEA,CT|intron_variant|MODIFIER|GENEB";
        vec![
            Record {
                contig: 0,
                position: 99,
                length: 1,
                quality: Some(50.5),
                id: "rs1",
                alleles: &["A", "G", "T"],
                filters: &[0],
                infos: vec![
                    (1, Value::Ints(vec![10])),
                    (2, Value::Floats(vec![0.5, 0.25])),
                    (3, Value::Flag),
                ],
                calls: [[2, 4], [4, 4]],
            },
            Record {
                contig: 0,
                position: 199,
                length: 1,
                quality: None,
                id: ".",
                alleles: &["C", "CT"],
                filters: &[7],
                infos: vec![
                    (1, Value::Ints(vec![300])),
                    (4, Value::Text(csq.to_owned())),
                ],
                calls: [[0, 0], [2, 3]],
            },
            Record {
                contig: 0,
                position: 499,
                length: 400,
                quality: Some(30.0),
                id: "sv1",
                alleles: &["N", "<DEL>"],
                filters: &[],
                infos: vec![
                    (5, Value::Text("DEL".to_owned())),
                    (6, Value::Ints(vec![900])),
                ],
                calls: [[4, -127], [2, 4]],
            },
            Record {
                contig: 1,
                position: 49,
                length: 1,
                quality: Some(9.0),
                id: "rs4",
                alleles: &["G", "A"],
                filters: &[0],
                infos: Vec::new(),
                calls: [[2, 2], [2, 4]],
            },
        ]
    }

    /// The CSI index of a builder after the last record of a file, with bgzip.
    fn csi(scheme: Scheme, builder: Builder, end: u64) -> Vec<u8> {
        let (references, unplaced) = builder.finish(end);
        let mut bytes = b"CSI\x01".to_vec();
        bytes.extend(scheme.shift().to_le_bytes());
        bytes.extend(scheme.depth().to_le_bytes());
        put(&mut bytes, 0);
        put(&mut bytes, references.len());
        for bins in &references {
            bins.write(&mut bytes);
        }
        bytes.extend(unplaced.to_le_bytes());
        let mut index = bgzf::Writer::new(Vec::new());
        index.write_all(&bytes).unwrap();
        index.finish().unwrap()
    }

    /// A BCF file of the test records, in two BGZF blocks, and its CSI index.
    pub(crate) fn file() -> (Vec<u8>, Vec<u8>) {
        let mut writer = bgzf::Writer::new(Vec::new());
        writer.write_all(b"BCF\x02\x02").unwrap();
        let text = format!("{HEADER}\0");
        writer
            .write_all(&u32::try_from(text.len()).unwrap().to_le_bytes())
            .unwrap();
        writer.write_all(text.as_bytes()).unwrap();
        writer.end_block().unwrap();
        let start = writer.virtual_offset().unwrap();
        let scheme = Scheme::reaching(14, 1, 10_256);
        let mut builder = Builder::new(scheme, true, start);
        for (index, record) in records().iter().enumerate() {
            if index == 2 {
                writer.end_block().unwrap();
            }
            let (shared, individual) = (shared(record), individual(record));
            writer
                .write_all(&u32::try_from(shared.len()).unwrap().to_le_bytes())
                .unwrap();
            writer
                .write_all(&u32::try_from(individual.len()).unwrap().to_le_bytes())
                .unwrap();
            writer.write_all(&shared).unwrap();
            writer.write_all(&individual).unwrap();
            let place = (
                usize::try_from(record.contig).unwrap(),
                u64::try_from(record.position).unwrap(),
                u64::try_from(record.position + record.length).unwrap(),
            );
            builder
                .push(Some(place), writer.virtual_offset().unwrap(), true)
                .unwrap();
        }
        let end = writer.virtual_offset().unwrap();
        (writer.finish().unwrap(), csi(scheme, builder, end))
    }

    #[test]
    fn headers_give_the_dictionaries_and_the_samples() {
        let (data, _) = file();
        let found = header(&mut Bgzf::new(Cursor::new(data))).unwrap();
        assert_eq!(found.contigs, ["chr1", "chr2"]);
        assert_eq!(
            (found.string(1), found.string(7), found.string(8)),
            (Some("DP"), Some("q10"), Some("GT"))
        );
        assert_eq!(found.vcf.samples, ["A", "B"]);
        assert!(
            found
                .vcf
                .infos
                .contains(&("DB".to_owned(), "dbSNP, \"build\" 151".to_owned()))
        );
    }

    #[test]
    fn genotypes_come_after_other_fields_of_the_samples() {
        let (data, _) = file();
        let found = header(&mut Bgzf::new(Cursor::new(data))).unwrap();
        // The depths of three samples, then their genotypes, which are 0/1, 1/. and 1.
        let mut bytes = Vec::new();
        int(&mut bytes, 1);
        descriptor(&mut bytes, 1, 1);
        bytes.extend([12, 9, 30]);
        let depths = bytes.clone();
        int(&mut bytes, 8);
        descriptor(&mut bytes, 1, 2);
        bytes.extend([2, 4, 4, 0, 4, 0x81]);
        let (calls, numbers) = genotypes(&bytes, (2, 3), &found, false).unwrap();
        assert_eq!(calls, [Call::Het, Call::Half, Call::Alternate]);
        assert_eq!(numbers, [[Some(0), Some(1)], [Some(1), None], [Some(1); 2]]);
        let (calls, numbers) = genotypes(&depths, (1, 3), &found, true).unwrap();
        assert_eq!((calls, numbers.len()), (vec![Call::Missing; 3], 0));
        // Text is not a genotype.
        let mut words = Vec::new();
        int(&mut words, 8);
        descriptor(&mut words, 7, 2);
        words.extend(b"0/1/./");
        assert!(genotypes(&words, (1, 3), &found, false).is_err());
    }

    #[test]
    fn regions_give_their_variants_with_the_index() {
        let (data, index) = file();
        let mut reader = Bgzf::new(Cursor::new(data));
        let found = header(&mut reader).unwrap();
        let index = Index::read(Cursor::new(index))
            .unwrap()
            .named(&found.contigs)
            .unwrap();
        let layouts = annotations::layouts(&found.vcf.infos);
        let near = query(
            &index,
            &mut reader,
            &found,
            ("chr1", Region::between(150, 600)),
            (&layouts, &[]),
        )
        .unwrap();
        assert_eq!(near.len(), 2);
        let insertion = &near[0];
        assert_eq!(
            (
                insertion.id.as_str(),
                insertion.quality,
                insertion.filter.as_str()
            ),
            ("", None, "q10")
        );
        assert_eq!(
            (
                insertion.reference.as_str(),
                insertion.alternates.as_slice()
            ),
            ("C", &["CT".to_owned()][..])
        );
        assert_eq!(insertion.info, "DP=300");
        assert_eq!(insertion.annotations.first[0].gene, "GENEA");
        assert_eq!(insertion.calls, [Call::Missing, Call::Reference]);
        assert_eq!(insertion.genotypes.len(), 0);
        let deletion = &near[1];
        assert_eq!(deletion.span, Region::between(499, 899));
        assert_eq!(
            deletion.structure.as_ref().map(|found| found.kind),
            Some(Sv::Deletion)
        );
        assert_eq!(
            (deletion.filter.as_str(), deletion.calls.as_slice()),
            (".", &[Call::Alternate, Call::Het][..])
        );
        let other = query(
            &index,
            &mut reader,
            &found,
            ("chr2", Region::between(0, 5_000)),
            (&layouts, &[]),
        )
        .unwrap();
        assert_eq!(other.len(), 1);
        assert_eq!(other[0].calls, [Call::Reference, Call::Het]);
        let first = query(
            &index,
            &mut reader,
            &found,
            ("chr1", Region::between(0, 150)),
            (&layouts, &[]),
        )
        .unwrap();
        assert_eq!(
            (
                first[0].id.as_str(),
                first[0].info.as_str(),
                first[0].quality
            ),
            ("rs1", "DP=10;AF=0.5,0.25;DB", Some(50.5))
        );
        assert_eq!(first[0].alternates, ["G", "T"]);
        assert_eq!(first[0].calls, [Call::Het, Call::Alternate]);
        assert_eq!(first[0].genotypes, [[Some(0), Some(1)], [Some(1); 2]]);
    }

    #[test]
    fn files_without_an_index_read_whole_and_give_their_names() {
        let (data, _) = file();
        let (found, table) = read_table(Bgzf::new(Cursor::new(data.clone()))).unwrap();
        assert_eq!(found.vcf.samples, ["A", "B"]);
        assert_eq!(table.query("chr1", Region::between(0, 10_000)).len(), 3);
        assert_eq!(table.query("chr2", Region::between(0, 5_000))[0].id, "rs4");
        let entries = names(Bgzf::new(Cursor::new(data))).unwrap();
        let found: Vec<(&str, &str, Region)> = entries
            .iter()
            .map(|entry| (entry.name.as_str(), entry.contig.as_str(), entry.span))
            .collect();
        assert_eq!(
            found,
            [
                ("rs1", "chr1", Region::between(99, 100)),
                ("sv1", "chr1", Region::between(499, 899)),
                ("rs4", "chr2", Region::between(49, 50)),
            ]
        );
    }

    #[test]
    fn the_fixtures_are_the_test_file_and_its_index() {
        let folder = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let (data, index) = file();
        if std::env::var_os("GENIE_WRITE_FIXTURES").is_some() {
            std::fs::write(folder.join("calls.bcf"), &data).unwrap();
            std::fs::write(folder.join("calls.bcf.csi"), &index).unwrap();
        }
        assert_eq!(std::fs::read(folder.join("calls.bcf")).unwrap(), data);
        assert_eq!(std::fs::read(folder.join("calls.bcf.csi")).unwrap(), index);
    }

    const FORMATS: &str = "##fileformat=VCFv4.2\n\
        ##FILTER=<ID=PASS,Description=\"All filters passed\",IDX=0>\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\",IDX=1>\n\
        ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\",IDX=2>\n\
        ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\",IDX=3>\n\
        ##FORMAT=<ID=VAF,Number=A,Type=Float,Description=\"Allele fraction\",IDX=4>\n\
        ##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\",IDX=5>\n\
        ##contig=<ID=chr1,length=10000,IDX=0>\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n";

    /// The magic, the length and the text of a header.
    fn header_bytes(text: &str) -> Vec<u8> {
        let text = format!("{text}\0");
        let mut bytes = b"BCF\x02\x02".to_vec();
        bytes.extend(u32::try_from(text.len()).unwrap().to_le_bytes());
        bytes.extend(text.as_bytes());
        bytes
    }

    /// A record of two samples, and the length of its shared part. Each FORMAT field has a key, a
    /// type, a count and the values of both samples.
    fn sampled(position: i32, fields: &[(i32, u8, usize, Vec<u8>)]) -> (Vec<u8>, usize) {
        sampled_with(position, &["A", "G"], fields)
    }

    fn sampled_with(
        position: i32,
        alleles: &'static [&'static str],
        fields: &[(i32, u8, usize, Vec<u8>)],
    ) -> (Vec<u8>, usize) {
        let record = Record {
            contig: 0,
            position,
            length: 1,
            quality: None,
            id: ".",
            alleles,
            filters: &[0],
            infos: Vec::new(),
            calls: [[0, 0], [0, 0]],
        };
        let mut bytes = shared(&record);
        let layout = (u32::try_from(fields.len()).unwrap() << 24) | 2;
        bytes[20..24].copy_from_slice(&layout.to_le_bytes());
        let size = bytes.len();
        for (key, kind, count, values) in fields {
            int(&mut bytes, *key);
            descriptor(&mut bytes, *kind, *count);
            bytes.extend(values);
        }
        (bytes, size)
    }

    fn floats(values: [u32; 2]) -> Vec<u8> {
        values.iter().flat_map(|bits| bits.to_le_bytes()).collect()
    }

    #[test]
    fn records_give_the_b_allele_frequency_of_a_sample() {
        let header = header(&mut Cursor::new(header_bytes(FORMATS))).unwrap();
        let counted = sampled(
            99,
            &[
                (1, 1, 2, vec![2, 4, 2, 2]),
                (2, 1, 2, vec![12, 10, 30, 0]),
                (3, 1, 1, vec![25, 30]),
                (4, 5, 1, floats([0.45_f32.to_bits(), 0x7F80_0001])),
            ],
        );
        let (bytes, size) = (&counted.0, counted.1);
        let first = fraction(bytes, size, &header, 0).unwrap().unwrap();
        let facts = (first.position, first.depth, first.call);
        assert_eq!(facts, (99, Some(22), Call::Het));
        assert!((first.value - 10.0 / 22.0).abs() < 1e-6);
        let second = fraction(bytes, size, &header, 1).unwrap().unwrap();
        let facts = (second.value, second.depth, second.call);
        assert_eq!(facts, (0.0, Some(30), Call::Reference));
        assert_eq!(fraction(bytes, size, &header, 2).unwrap(), None);
        let parts = sampled(
            5,
            &[
                (1, 1, 2, vec![2, 4, 4, 4]),
                (3, 1, 1, vec![25, 9]),
                (4, 5, 1, floats([0.45_f32.to_bits(), 0.9_f32.to_bits()])),
            ],
        );
        let found = fraction(&parts.0, parts.1, &header, 0).unwrap().unwrap();
        assert_eq!((found.value, found.depth), (0.45, Some(25)));
        assert_eq!(fraction(&parts.0, parts.1, &header, 1).unwrap(), None);
        let mut stream = header_bytes(FORMATS);
        for (bytes, size) in [&counted, &parts] {
            stream.extend(u32::try_from(*size).unwrap().to_le_bytes());
            stream.extend(u32::try_from(bytes.len() - size).unwrap().to_le_bytes());
            stream.extend(bytes);
        }
        let all = read_fractions(Cursor::new(stream), 0).unwrap();
        let places: Vec<u64> = all
            .query("chr1", Region::between(0, 1_000))
            .iter()
            .map(|site| site.position)
            .collect();
        assert_eq!(places, [5, 99]);
    }

    /// A GT field that holds text gives no call, so the site has no frequency.
    #[test]
    fn genotypes_of_another_type_give_no_b_allele_frequency() {
        let header = header(&mut Cursor::new(header_bytes(FORMATS))).unwrap();
        let genotypes = (1, 7, 3, b"0/11/1".to_vec());
        let depths = (2, 1, 2, vec![12, 10, 30, 0]);
        let (bytes, size) = sampled(99, &[genotypes, depths]);
        assert_eq!(fraction(&bytes, size, &header, 0).unwrap(), None);
    }

    #[test]
    fn records_give_the_phased_snvs_of_a_sample() {
        let header = header(&mut Cursor::new(header_bytes(FORMATS))).unwrap();
        let ints = |values: [i32; 2]| -> Vec<u8> {
            values
                .iter()
                .flat_map(|value| i16::try_from(*value).unwrap().to_le_bytes())
                .collect()
        };
        let record = sampled(
            99,
            &[(1, 1, 2, vec![2, 5, 2, 4]), (5, 2, 1, ints([7_000, 7_000]))],
        );
        let (bytes, size) = (&record.0, record.1);
        let first = phased(bytes, size, &header, 0).unwrap().unwrap();
        assert_eq!(
            (first.position, first.bases, first.set),
            (99, *b"AG", 7_000)
        );
        assert_eq!(phased(bytes, size, &header, 1).unwrap(), None);
        assert_eq!(phased(bytes, size, &header, 2).unwrap(), None);
        let texts = b"PATMAT\099_A_T\0".to_vec();
        let named = sampled(99, &[(1, 1, 2, vec![2, 5, 2, 5]), (5, 7, 7, texts)]);
        let set = |sample: usize| {
            let found = phased(&named.0, named.1, &header, sample).unwrap();
            found.unwrap().set
        };
        let known = ["PATMAT", "99_A_T"].map(genie_core::haplotag::phase_set);
        assert_eq!([set(0), set(1)], known);
        // Values of other types give no phase set and no genotype.
        let number = (5, 5, 1, floats([1.5_f32.to_bits(); 2]));
        let (bytes_with, size_with) = sampled(99, &[(1, 1, 2, vec![2, 5, 2, 5]), number]);
        let found = phased(&bytes_with, size_with, &header, 0).unwrap();
        assert_eq!(found.unwrap().set, 0);
        let text = (1, 7, 3, b"0|10|1".to_vec());
        let (bytes_with, size_with) = sampled(99, &[text]);
        assert_eq!(phased(&bytes_with, size_with, &header, 0).unwrap(), None);
        for alleles in [&["A", "N"], &["A", "GT"], &["AC", "G"]] {
            let calls = (1, 1, 2, vec![2, 5, 2, 5]);
            let (bytes_with, size_with) = sampled_with(99, alleles, &[calls]);
            let found = phased(&bytes_with, size_with, &header, 0).unwrap();
            assert_eq!(found, None, "{alleles:?}");
        }
        let mut stream = header_bytes(FORMATS);
        stream.extend(u32::try_from(size).unwrap().to_le_bytes());
        stream.extend(u32::try_from(bytes.len() - size).unwrap().to_le_bytes());
        stream.extend(bytes);
        let all = read_phased(Cursor::new(stream), 0).unwrap();
        assert_eq!(all.query("chr1", Region::between(0, 1_000)).len(), 1);
        assert_eq!(all.query("chr1", Region::between(99, 100)).len(), 1);
        assert_eq!(all.query("chr1", Region::between(98, 99)).len(), 0);
    }

    /// The test file has no AD, DP or fraction values, so no site has a fraction.
    #[test]
    fn regions_without_read_counts_give_no_fractions() {
        let (data, index) = file();
        let mut reader = Bgzf::new(Cursor::new(data));
        let found = header(&mut reader).unwrap();
        let index = Index::read(Cursor::new(index))
            .unwrap()
            .named(&found.contigs)
            .unwrap();
        let region = ("chr1", Region::between(0, 10_000));
        let fractions = fractions(&index, &mut reader, &found, region, 0).unwrap();
        assert_eq!(fractions, []);
    }

    /// A file and its index with a record at each of the places 100, 300 and 5,001.
    fn indexed(fields: &[(i32, u8, usize, Vec<u8>)]) -> (Bgzf<Cursor<Vec<u8>>>, Header, Index) {
        let mut writer = bgzf::Writer::new(Vec::new());
        writer.write_all(&header_bytes(FORMATS)).unwrap();
        writer.end_block().unwrap();
        let scheme = Scheme::reaching(14, 1, 10_000);
        let mut builder = Builder::new(scheme, true, writer.virtual_offset().unwrap());
        for position in [99, 299, 5_000] {
            let (bytes, size) = sampled(position, fields);
            for length in [size, bytes.len() - size] {
                let length = u32::try_from(length).unwrap();
                writer.write_all(&length.to_le_bytes()).unwrap();
            }
            writer.write_all(&bytes).unwrap();
            let start = u64::try_from(position).unwrap();
            let end = writer.virtual_offset().unwrap();
            builder
                .push(Some((0, start, start + 1)), end, true)
                .unwrap();
        }
        let end = writer.virtual_offset().unwrap();
        let mut reader = Bgzf::new(Cursor::new(writer.finish().unwrap()));
        let found = header(&mut reader).unwrap();
        let index = Index::read(Cursor::new(csi(scheme, builder, end)))
            .unwrap()
            .named(&found.contigs)
            .unwrap();
        (reader, found, index)
    }

    /// The fractions and the phased SNVs of a region come from the records in it, by the index.
    #[test]
    fn regions_give_the_sites_of_a_sample_with_the_index() {
        let calls = (1, 1, 2, vec![2, 5, 2, 2]);
        let depths = (2, 1, 2, vec![12, 10, 30, 0]);
        let (mut reader, header, index) = indexed(&[calls, depths]);
        let region = ("chr1", Region::between(200, 1_000));
        let sites = fractions(&index, &mut reader, &header, region, 0).unwrap();
        let facts: Vec<(u64, Option<u32>)> = sites
            .iter()
            .map(|site| (site.position, site.depth))
            .collect();
        assert_eq!(facts, [(299, Some(22))]);
        let sites = phased_sites(&index, &mut reader, &header, region, 0).unwrap();
        let facts: Vec<(u64, [u8; 2])> = sites
            .iter()
            .map(|site| (site.position, site.bases))
            .collect();
        assert_eq!(facts, [(299, *b"AG")]);
        let other = phased_sites(&index, &mut reader, &header, region, 1).unwrap();
        assert_eq!(other, []);
    }

    #[test]
    fn records_give_the_genotype_of_a_sample() {
        let formats = FORMATS.replace(
            "##contig",
            "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\",IDX=6>\n\
             ##FORMAT=<ID=FT,Number=1,Type=String,Description=\"Filter\",IDX=7>\n\
             ##contig",
        );
        let header = header(&mut Cursor::new(header_bytes(&formats))).unwrap();
        let alleles = &["AC", "G", "<*>"];
        let read = |sample: usize, fields: &[(i32, u8, usize, Vec<u8>)]| {
            let (bytes, size) = sampled_with(99, alleles, fields);
            genotype(&bytes, size, &header, sample).unwrap()
        };
        let calls = || (1, 1, 2, vec![2, 5, 4, 2]);
        let expected = |alleles: [Option<usize>; 2], set, doubt| {
            let alternates = vec!["G".to_owned(), "<*>".to_owned()];
            let record = shown::Record::new(Region::between(99, 100), "AC", alternates);
            Some(shown::Record {
                alleles: alleles.to_vec(),
                set,
                doubt,
                ..record
            })
        };
        let (first, second) = ([Some(0), Some(1)], [Some(1), Some(0)]);
        let sets = (5, 1, 1, vec![77, 78]);
        let found = read(0, &[calls(), sets.clone()]);
        assert_eq!(found, expected(first, Some(77), None));
        let found = read(1, &[sets, calls()]);
        assert_eq!(found, expected(second, None, None));
        assert_eq!(read(2, &[calls()]), None);
        assert_eq!(read(0, &[(6, 1, 1, vec![50, 50])]), None);
        let (text, size) = sampled(99, &[(1, 7, 3, b"0|10|1".to_vec())]);
        assert!(genotype(&text, size, &header, 0).is_err());
        // The quality, the depth and the filter of the sample count. A field can have no values.
        let quality = || (6, 1, 1, vec![50, 7]);
        let low = Some(shown::Doubt::Quality(7.0));
        let empty = (4, 0, 0, Vec::new());
        let found = read(0, &[calls(), empty.clone(), quality()]);
        assert_eq!(found, expected(first, Some(0), None));
        let found = read(1, &[calls(), empty, quality()]);
        assert_eq!(found, expected(second, None, low));
        let found = read(1, &[calls(), (3, 1, 1, vec![0, 0x80])]);
        assert_eq!(found, expected(second, None, None));
        let found = read(0, &[calls(), (3, 1, 1, vec![0, 0x80])]);
        assert_eq!(found, expected(first, Some(0), Some(shown::Doubt::NoReads)));
        let filters = || (7, 7, 4, b"PASSlow\0".to_vec());
        assert_eq!(read(0, &[calls(), filters()]).unwrap().doubt, None);
        let failed = shown::Doubt::Filter("low".to_owned());
        assert_eq!(read(1, &[calls(), filters()]).unwrap().doubt, Some(failed));
    }

    /// The low bit of an allele after the first one has the phase.
    #[test]
    fn genotypes_have_their_phase_as_text() {
        for (alleles, expected) in [
            (vec![Some(2), Some(4)], "0/1"),
            (vec![Some(2), Some(5)], "0|1"),
            (vec![Some(3), Some(4)], "0/1"),
            (vec![Some(0), Some(6)], "./2"),
            (vec![Some(4), Some(1)], "1|."),
            (vec![None, None], "./."),
            (vec![Some(4)], "1"),
            (vec![Some(2), Some(4), Some(5)], "0/1|1"),
        ] {
            assert_eq!(phased_text(&alleles), expected);
        }
    }

    #[test]
    fn regions_give_the_genotypes_of_a_sample_with_and_without_the_index() {
        let calls = (1, 1, 2, vec![2, 5, 4, 4]);
        let (mut reader, header, index) = indexed(std::slice::from_ref(&calls));
        let facts = |records: &[shown::Record]| -> Vec<(u64, Option<usize>)> {
            let facts = |record: &shown::Record| (record.region.start(), record.alleles[0]);
            records.iter().map(facts).collect()
        };
        let place = |start, end| ("chr1", Region::between(start, end));
        let mut query = |region, sample| {
            facts(&sample_records(&index, &mut reader, &header, region, sample).unwrap())
        };
        assert_eq!(query(place(200, 1_000), 0), [(299, Some(0))]);
        assert_eq!(query(place(200, 1_000), 1), [(299, Some(1))]);
        assert_eq!(query(place(300, 5_000), 1), []);
        let whole = |fields: &[(i32, u8, usize, Vec<u8>)]| {
            let (mut reader, ..) = indexed(fields);
            reader.seek(0).unwrap();
            reader
        };
        let regions = [
            place(200, 1_000),
            ("chr2", Region::between(0, 1_000)),
            ("1", Region::between(0, 300)),
        ];
        let found = read_sample(whole(&[calls]), 1, &regions).unwrap();
        let found: Vec<Vec<(u64, Option<usize>)>> = found.iter().map(|own| facts(own)).collect();
        let (first, second) = ((99, Some(1)), (299, Some(1)));
        assert_eq!(found, [vec![second], vec![], vec![first, second]]);
        // A fault in a record of a region stops the reading.
        let wrong = [(1, 1, 2, vec![2, 5, 4])];
        assert!(read_sample(whole(&wrong), 1, &regions).is_err());
        let other = read_sample(whole(&wrong), 1, &regions[1..2]);
        assert_eq!(other.unwrap_or_default(), [vec![]]);
    }

    #[test]
    fn other_files_are_not_bcf() {
        let (mut data, _) = file();
        let mut wrong = Bgzf::new(Cursor::new(b"##fileformat=VCFv4.2\n".to_vec()));
        assert!(matches!(
            header(&mut wrong),
            Err(Error::Invalid(Reason::NotBcf))
        ));
        data.truncate(30);
        assert!(read_table(Bgzf::new(Cursor::new(data))).is_err());
    }
}
