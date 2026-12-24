use std::io::{Read, Seek, SeekFrom};

use genie_core::interaction::Interaction;
use genie_core::signal::{self, Bin, Summary};
use genie_core::species::Block;
use genie_core::{Feature, Region};
use miniz_oxide::inflate::decompress_to_vec_zlib_with_limit;

use crate::fields::{self, Field};
use crate::signals::Fit;
use crate::{Error, Reason, bed, maf};

const MAGIC: u32 = 0x888F_FC26;
const BED_MAGIC: u32 = 0x8789_F2EB;
const NAME_FIELD: u16 = 3;
const CHROMOSOMES: u32 = 0x78CA_8C91;
const BLOCKS: u32 = 0x2468_ACE0;
const HEADER: usize = 64;
const ZOOM: usize = 24;
const RECORD: usize = 32;
const DEPTH: usize = 32;
const KEY_LIMIT: usize = 256;
const BLOCK_LIMIT: u64 = 1 << 26;
const AUTO_SQL_LIMIT: u64 = 1 << 16;
const LABELS: [&str; 2] = ["geneName2", "name2"];
const SYMBOL_FIELDS: [&str; 3] = ["geneName", "geneName2", "name2"];
/// The columns of the two ends of a link in a bigInteract file, with the names since 2019 and
/// the older names.
const ENDS: [[&str; 6]; 2] = [
    [
        "sourceChrom",
        "sourceStart",
        "sourceEnd",
        "targetChrom",
        "targetStart",
        "targetEnd",
    ],
    [
        "region1Chrom",
        "region1Start",
        "region1End",
        "region2Chrom",
        "region2Start",
        "region2End",
    ],
];
/// The columns of a bigInteract file that the arc and the card show, so the fields of the card
/// do not show them again.
const LINK_COLUMNS: [&str; 2] = ["value", "color"];
/// The standard BED fields in their order, with the names that an autoSql gives them.
const BED_FIELDS: [&[&str]; 12] = [
    &["chrom"],
    &["chromStart"],
    &["chromEnd"],
    &["name"],
    &["score"],
    &["strand"],
    &["thickStart"],
    &["thickEnd"],
    &["reserved", "itemRgb"],
    &["blockCount"],
    &["blockSizes"],
    &["chromStarts"],
];

/// Reads the summaries of a contig and a region from the bytes of a block.
type Decode = fn(&[u8], bool, u32, Region) -> Result<Vec<Summary>, Error>;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Zoom {
    reduction: u64,
    index: u64,
}

#[derive(Debug, Clone)]
pub struct Index {
    big: bool,
    bed: bool,
    buffer: u32,
    names: Vec<String>,
    ids: Vec<u32>,
    /// The length of each contig of `names`.
    lengths: Vec<u32>,
    full: u64,
    zooms: Vec<Zoom>,
    lookup: Option<u64>,
    defined: usize,
    fields: Vec<(String, String)>,
    /// The columns of the fields that are lists.
    lists: Vec<usize>,
    labels: Vec<usize>,
}

struct Item<'a> {
    chromosome: u32,
    start: u64,
    end: u64,
    rest: &'a str,
}

fn items(block: &[u8], big: bool) -> Result<Vec<Item<'_>>, Error> {
    let mut found = Vec::new();
    let mut bytes = Bytes::new(block, big);
    while bytes.at + 12 <= block.len() {
        let chromosome = bytes.u32()?;
        let start = u64::from(bytes.u32()?);
        let end = u64::from(bytes.u32()?);
        let tail = &block[bytes.at..];
        let length = tail
            .iter()
            .position(|byte| *byte == 0)
            .unwrap_or(tail.len());
        let rest =
            std::str::from_utf8(&tail[..length]).map_err(|_| Error::Invalid(Reason::BadBlock))?;
        bytes.at += (length + 1).min(tail.len());
        found.push(Item {
            chromosome,
            start,
            end,
            rest,
        });
    }
    Ok(found)
}

fn touches(start: u64, end: u64, region: Region) -> bool {
    (start < region.end() && end > region.start())
        || (start == end && (start == region.end() || end == region.start()))
}

fn line(contig: &str, item: &Item<'_>) -> String {
    let mut line = format!("{contig}\t{}\t{}", item.start, item.end);
    if !item.rest.is_empty() {
        line.push('\t');
        line.push_str(item.rest);
    }
    line
}

fn feature(
    contig: &str,
    item: &Item<'_>,
    defined: usize,
    labels: &[usize],
) -> Result<Feature, Error> {
    let fields: Vec<&str> = if item.rest.is_empty() {
        Vec::new()
    } else {
        item.rest.split('\t').collect()
    };
    let standard = defined.checked_sub(3).unwrap_or(fields.len());
    let mut text = format!("{contig}\t{}\t{}", item.start, item.end);
    for field in fields.iter().take(standard) {
        text.push('\t');
        text.push_str(field);
    }
    let extra = fields.get(standard..).unwrap_or_default().join("\t");
    let feature = bed::parse(&text)
        .map_err(Error::Invalid)?
        .map(|(_, feature)| feature.with_extra(extra))
        .ok_or(Error::Invalid(Reason::BadRecord))?;
    let label = labels
        .iter()
        .filter_map(|&column| fields.get(column - 3))
        .find(|value| !value.is_empty() && **value != "none");
    Ok(match label {
        Some(label) => feature.with_label(*label),
        None => feature,
    })
}

fn auto_sql(reader: &mut (impl Read + Seek), offset: u64) -> Result<String, Error> {
    reader.seek(SeekFrom::Start(offset))?;
    let mut bytes = Vec::new();
    reader.take(AUTO_SQL_LIMIT).read_to_end(&mut bytes)?;
    let end = bytes
        .iter()
        .position(|byte| *byte == 0)
        .unwrap_or(bytes.len());
    Ok(String::from_utf8_lossy(&bytes[..end]).into_owned())
}

/// The fields that an autoSql declares, each with the name, the description, and true for a
/// list, which `double[count] name` declares. A `char` array is a text and not a list.
fn declared(auto_sql: &str) -> Vec<(&str, &str, bool)> {
    auto_sql
        .lines()
        .filter_map(|line| line.split_once(';'))
        .filter_map(|(declaration, about)| {
            let mut words = declaration.split_whitespace();
            let kind = words.next()?;
            let name = words.last().unwrap_or(kind);
            let list = kind.contains('[') && !kind.starts_with("char");
            Some((name, about, list))
        })
        .collect()
}

fn label_columns(fields: &[(&str, &str, bool)]) -> Vec<usize> {
    let symbols: Vec<usize> = fields
        .iter()
        .enumerate()
        .filter(|(column, (field, about, _))| {
            *column > 3 && SYMBOL_FIELDS.contains(field) && names_symbol(about)
        })
        .map(|(column, _)| column)
        .collect();
    if !symbols.is_empty() {
        return symbols;
    }
    LABELS
        .iter()
        .filter_map(|wanted| fields.iter().position(|(field, ..)| field == wanted))
        .filter(|&column| column > 3)
        .collect()
}

/// The number of standard BED fields at the start of an autoSql.
fn bed_fields(declared: &[(&str, &str, bool)]) -> usize {
    declared
        .iter()
        .zip(BED_FIELDS)
        .take_while(|((field, ..), names)| names.contains(field))
        .count()
}

fn names_symbol(about: &str) -> bool {
    about
        .split(|character: char| !character.is_ascii_alphanumeric())
        .any(|word| word.eq_ignore_ascii_case("symbol"))
}

/// Where the fields of a link are in the records of a bigInteract file.
struct Columns {
    name: Option<usize>,
    score: Option<usize>,
    value: Option<usize>,
    color: Option<usize>,
    source: [usize; 3],
    target: [usize; 3],
}

impl Columns {
    fn of(index: &Index) -> Option<Self> {
        let at = |name| index.column(name);
        let ends = index.ends()?;
        Some(Self {
            name: at("name"),
            score: at("score"),
            value: at("value"),
            color: at("color"),
            source: [ends[0], ends[1], ends[2]],
            target: [ends[3], ends[4], ends[5]],
        })
    }

    fn link(&self, contig: &str, item: &Item<'_>, defined: usize) -> Option<Interaction> {
        let fields: Vec<&str> = item.rest.split('\t').collect();
        let get = |column: usize| fields.get(column.checked_sub(3)?).copied();
        let end = |[chrom, start, end]: [usize; 3]| {
            let number = |column| get(column)?.parse::<u64>().ok();
            Some((get(chrom)?, Region::new(number(start)?, number(end)?)?))
        };
        let (source, target) = (end(self.source)?, end(self.target)?);
        let (near, far, elsewhere) = match (source.0 == contig, target.0 == contig) {
            (true, true) => (source.1, target.1, None),
            (true, false) => (source.1, target.1, Some(target.0)),
            (false, true) => (target.1, source.1, Some(source.0)),
            (false, false) => return None,
        };
        let text = |column: Option<usize>| column.and_then(get).filter(|text| fields::shown(text));
        let value = text(self.value)
            .or_else(|| text(self.score))
            .and_then(|text| text.parse::<f64>().ok())
            .filter(|value| value.is_finite());
        Some(Interaction {
            name: text(self.name).unwrap_or_default().to_owned(),
            value,
            color: text(self.color).and_then(color),
            extra: fields
                .get(defined.saturating_sub(3)..)
                .unwrap_or_default()
                .join("\t"),
            ..Interaction::new(near, far, elsewhere.map(str::to_owned))
        })
    }
}

/// A color written as `r,g,b` or `#RRGGBB`.
fn color(text: &str) -> Option<[u8; 3]> {
    match text.strip_prefix('#') {
        Some(hex) if hex.len() == 6 => {
            let [_, red, green, blue] = u32::from_str_radix(hex, 16).ok()?.to_be_bytes();
            Some([red, green, blue])
        }
        Some(_) => None,
        None => crate::bedpe::rgb(text),
    }
}

pub fn depths(spans: impl Iterator<Item = Region>, region: Region) -> Vec<Summary> {
    let mut events: Vec<(u64, i64)> = Vec::new();
    for span in spans.filter_map(|span| span.intersection(region)) {
        events.push((span.start(), 1));
        events.push((span.end(), -1));
    }
    events.sort_unstable();
    let mut found = Vec::new();
    let mut depth = 0;
    let mut last = region.start();
    for (position, change) in events {
        if depth > 0 && position > last {
            found.push(Summary::single(
                Region::between(last, position),
                depth as f32,
            ));
        }
        depth += change;
        last = position;
    }
    found
}

fn name_index(
    reader: &mut (impl Read + Seek),
    extension: u64,
    big: bool,
) -> Result<Option<u64>, Error> {
    let head = chunk(reader, extension, 12)?;
    let mut bytes = Bytes::new(&head, big);
    let _size = bytes.u16()?;
    let count = bytes.u16()?;
    let mut at = bytes.u64()?;
    for _ in 0..count {
        let entry = chunk(reader, at, 16)?;
        let mut bytes = Bytes::new(&entry, big);
        let _kind = bytes.u16()?;
        let fields = usize::from(bytes.u16()?);
        let offset = bytes.u64()?;
        let list = chunk(reader, at + 16, fields * 4)?;
        let first = Bytes::new(&list, big).u16().ok();
        if fields == 1 && first == Some(NAME_FIELD) {
            return Ok(Some(offset));
        }
        at += 16 + fields as u64 * 4;
    }
    Ok(None)
}

fn same(found: &[u8], name: &[u8], fold: bool) -> bool {
    if fold {
        found.eq_ignore_ascii_case(name)
    } else {
        found == name
    }
}

fn tree_find(
    reader: &mut (impl Read + Seek),
    offset: u64,
    big: bool,
    key: &[u8],
    fold: bool,
) -> Result<Vec<(u64, u64)>, Error> {
    let head = chunk(reader, offset, 32)?;
    let mut bytes = Bytes::new(&head, big);
    let bad = || Error::Invalid(Reason::BadIndex);
    if bytes.u32()? != CHROMOSOMES {
        return Err(bad());
    }
    let _block = bytes.u32()?;
    let size = bytes.u32()? as usize;
    if size > KEY_LIMIT || bytes.u32()? != 16 {
        return Err(bad());
    }
    if key.len() > size {
        return Ok(Vec::new());
    }
    let padded = |mut bound: Vec<u8>| {
        bound.resize(size, 0);
        bound
    };
    let (low, high) = if fold {
        (key.to_ascii_uppercase(), key.to_ascii_lowercase())
    } else {
        (key.to_vec(), key.to_vec())
    };
    let (low, high) = (padded(low), padded(high));
    let mut found = Vec::new();
    let mut nodes = vec![(offset + 32, 0)];
    while let Some((at, depth)) = nodes.pop() {
        if depth > DEPTH {
            return Err(bad());
        }
        let (leaf, count, items) = node(reader, at, big, |leaf| size + if leaf { 16 } else { 8 })?;
        let mut bytes = Bytes::new(&items, big);
        let mut entries = Vec::with_capacity(count);
        for _ in 0..count {
            let name = bytes.skip(size)?;
            let first = bytes.u64()?;
            let second = if leaf { bytes.u64()? } else { 0 };
            entries.push((name, first, second));
        }
        for (place, (name, first, second)) in entries.iter().enumerate() {
            if leaf {
                let end = name
                    .iter()
                    .rposition(|byte| *byte != 0)
                    .map_or(0, |at| at + 1);
                if same(&name[..end], key, fold) {
                    found.push((*first, *second));
                }
                continue;
            }
            let next = entries.get(place + 1).map(|(next, ..)| *next);
            if *name <= high.as_slice() && next.is_none_or(|next| low.as_slice() <= next) {
                nodes.push((*first, depth + 1));
            }
        }
    }
    Ok(found)
}

struct Bytes<'a> {
    data: &'a [u8],
    at: usize,
    big: bool,
}

impl<'a> Bytes<'a> {
    fn new(data: &'a [u8], big: bool) -> Self {
        Self { data, at: 0, big }
    }

    fn skip(&mut self, count: usize) -> Result<&'a [u8], Error> {
        let bytes = self
            .data
            .get(self.at..self.at + count)
            .ok_or(Error::Invalid(Reason::BadBlock))?;
        self.at += count;
        Ok(bytes)
    }

    fn take<const N: usize>(&mut self) -> Result<[u8; N], Error> {
        let mut bytes = [0; N];
        bytes.copy_from_slice(self.skip(N)?);
        Ok(bytes)
    }

    fn u8(&mut self) -> Result<u8, Error> {
        Ok(self.take::<1>()?[0])
    }

    fn u16(&mut self) -> Result<u16, Error> {
        let bytes = self.take()?;
        Ok(if self.big {
            u16::from_be_bytes(bytes)
        } else {
            u16::from_le_bytes(bytes)
        })
    }

    fn u32(&mut self) -> Result<u32, Error> {
        let bytes = self.take()?;
        Ok(if self.big {
            u32::from_be_bytes(bytes)
        } else {
            u32::from_le_bytes(bytes)
        })
    }

    fn u64(&mut self) -> Result<u64, Error> {
        let bytes = self.take()?;
        Ok(if self.big {
            u64::from_be_bytes(bytes)
        } else {
            u64::from_le_bytes(bytes)
        })
    }

    fn f32(&mut self) -> Result<f32, Error> {
        Ok(f32::from_bits(self.u32()?))
    }
}

fn chunk(reader: &mut (impl Read + Seek), offset: u64, size: usize) -> Result<Vec<u8>, Error> {
    reader.seek(SeekFrom::Start(offset))?;
    let mut bytes = vec![0; size];
    reader.read_exact(&mut bytes)?;
    Ok(bytes)
}

fn node(
    reader: &mut (impl Read + Seek),
    offset: u64,
    big: bool,
    item: impl Fn(bool) -> usize,
) -> Result<(bool, usize, Vec<u8>), Error> {
    let head = chunk(reader, offset, 4)?;
    let mut bytes = Bytes::new(&head, big);
    let leaf = bytes.u8()? != 0;
    let _reserved = bytes.u8()?;
    let count = usize::from(bytes.u16()?);
    let items = chunk(reader, offset + 4, count * item(leaf))?;
    Ok((leaf, count, items))
}

/// The name of a contig, with its ID and its length.
type Chromosome = (String, (u32, u32));

/// The names of the contigs of a file, each with its ID and its length.
fn chromosomes(
    reader: &mut (impl Read + Seek),
    offset: u64,
    big: bool,
) -> Result<Vec<Chromosome>, Error> {
    let head = chunk(reader, offset, 32)?;
    let mut bytes = Bytes::new(&head, big);
    let bad = Error::Invalid(Reason::BadIndex);
    if bytes.u32()? != CHROMOSOMES {
        return Err(bad);
    }
    let _block = bytes.u32()?;
    let key = bytes.u32()? as usize;
    if key > KEY_LIMIT || bytes.u32()? != 8 {
        return Err(bad);
    }
    let mut found = Vec::new();
    let mut nodes = vec![(offset + 32, 0)];
    while let Some((at, depth)) = nodes.pop() {
        if depth > DEPTH {
            return Err(Error::Invalid(Reason::BadIndex));
        }
        let (leaf, count, items) = node(reader, at, big, |_| key + 8)?;
        let mut bytes = Bytes::new(&items, big);
        for _ in 0..count {
            let name = bytes.skip(key)?;
            if leaf {
                let name = name.split(|byte| *byte == 0).next().unwrap_or_default();
                let id = bytes.u32()?;
                let length = bytes.u32()?;
                found.push((String::from_utf8_lossy(name).into_owned(), (id, length)));
            } else {
                nodes.push((bytes.u64()?, depth + 1));
            }
        }
    }
    Ok(found)
}

fn blocks(
    reader: &mut (impl Read + Seek),
    offset: u64,
    big: bool,
    id: u32,
    region: Region,
) -> Result<Vec<(u64, u64)>, Error> {
    let head = chunk(reader, offset, 48)?;
    if Bytes::new(&head, big).u32()? != BLOCKS {
        return Err(Error::Invalid(Reason::BadIndex));
    }
    let (first, last) = ((id, region.start()), (id, region.end()));
    let mut found = Vec::new();
    let mut nodes = vec![(offset + 48, 0)];
    while let Some((at, depth)) = nodes.pop() {
        if depth > DEPTH {
            return Err(Error::Invalid(Reason::BadIndex));
        }
        let (leaf, count, items) = node(reader, at, big, |leaf| if leaf { 32 } else { 24 })?;
        let mut bytes = Bytes::new(&items, big);
        let mut children = Vec::new();
        for _ in 0..count {
            let start = (bytes.u32()?, u64::from(bytes.u32()?));
            let end = (bytes.u32()?, u64::from(bytes.u32()?));
            let overlaps = first < end && start < last;
            let target = bytes.u64()?;
            if leaf {
                let size = bytes.u64()?;
                if overlaps {
                    found.push((target, size));
                }
            } else if overlaps {
                children.push((target, depth + 1));
            }
        }
        nodes.extend(children.into_iter().rev());
    }
    Ok(found)
}

fn section(block: &[u8], big: bool, id: u32, region: Region) -> Result<Vec<Summary>, Error> {
    let mut bytes = Bytes::new(block, big);
    let chromosome = bytes.u32()?;
    let start = bytes.u32()?;
    let _end = bytes.u32()?;
    let step = bytes.u32()?;
    let span = bytes.u32()?;
    let kind = bytes.u8()?;
    let _reserved = bytes.u8()?;
    let count = bytes.u16()?;
    let mut found = Vec::new();
    if chromosome != id {
        return Ok(found);
    }
    let mut position = start;
    for _ in 0..count {
        let (from, to) = match kind {
            1 => (bytes.u32()?, bytes.u32()?),
            2 => {
                let from = bytes.u32()?;
                (from, from.saturating_add(span))
            }
            3 => {
                let from = position;
                position = position.saturating_add(step);
                (from, from.saturating_add(span))
            }
            _ => return Err(Error::Invalid(Reason::BadBlock)),
        };
        let value = bytes.f32()?;
        let clipped =
            Region::new(u64::from(from), u64::from(to)).and_then(|span| span.intersection(region));
        found.extend(clipped.map(|span| Summary::single(span, value)));
    }
    Ok(found)
}

fn records(block: &[u8], big: bool, id: u32, region: Region) -> Result<Vec<Summary>, Error> {
    let mut bytes = Bytes::new(block, big);
    let mut found = Vec::new();
    for _ in 0..block.len() / RECORD {
        let chromosome = bytes.u32()?;
        let start = u64::from(bytes.u32()?);
        let end = u64::from(bytes.u32()?);
        let count = bytes.u32()?;
        let min = bytes.f32()?;
        let max = bytes.f32()?;
        let sum = f64::from(bytes.f32()?);
        let _squares = bytes.f32()?;
        let Some(span) = Region::new(start, end) else {
            continue;
        };
        if chromosome == id && span.intersection(region).is_some() {
            found.push(Summary {
                span,
                count,
                min,
                max,
                sum,
            });
        }
    }
    Ok(found)
}

impl Index {
    pub fn read(reader: &mut (impl Read + Seek)) -> Result<Self, Error> {
        let header = chunk(reader, 0, HEADER)?;
        let magic = [header[0], header[1], header[2], header[3]];
        let (little, swapped) = (u32::from_le_bytes(magic), u32::from_be_bytes(magic));
        let (big, bed) = if little == MAGIC || little == BED_MAGIC {
            (false, little == BED_MAGIC)
        } else if swapped == MAGIC || swapped == BED_MAGIC {
            (true, swapped == BED_MAGIC)
        } else {
            return Err(Error::Invalid(Reason::NotBigWig));
        };
        let mut bytes = Bytes::new(&header, big);
        let _magic = bytes.u32()?;
        let _version = bytes.u16()?;
        let levels = usize::from(bytes.u16()?);
        let tree = bytes.u64()?;
        let _data = bytes.u64()?;
        let full = bytes.u64()?;
        let _fields = bytes.u16()?;
        let defined = usize::from(bytes.u16()?);
        let schema = bytes.u64()?;
        let _total = bytes.u64()?;
        let buffer = bytes.u32()?;
        let extension = bytes.u64()?;
        let table = chunk(reader, HEADER as u64, levels * ZOOM)?;
        let mut bytes = Bytes::new(&table, big);
        let mut zooms = Vec::with_capacity(levels);
        for _ in 0..levels {
            let reduction = u64::from(bytes.u32()?);
            let _reserved = bytes.u32()?;
            let _data = bytes.u64()?;
            let index = bytes.u64()?;
            zooms.push(Zoom { reduction, index });
        }
        let (names, places): (_, Vec<(u32, u32)>) =
            chromosomes(reader, tree, big)?.into_iter().unzip();
        let (ids, lengths) = places.into_iter().unzip();
        let lookup = if bed && extension != 0 {
            name_index(reader, extension, big)?
        } else {
            None
        };
        let text = if bed && schema != 0 {
            auto_sql(reader, schema)?
        } else {
            String::new()
        };
        let mut index = Self {
            big,
            bed,
            buffer,
            names,
            ids,
            lengths,
            full,
            zooms,
            lookup,
            defined,
            fields: Vec::new(),
            lists: Vec::new(),
            labels: Vec::new(),
        };
        index.declare(&text);
        Ok(index)
    }

    /// Takes the fields from the autoSql of the file. Old files can give 0 as the number of BED
    /// fields, and the autoSql then tells it.
    fn declare(&mut self, auto_sql: &str) {
        let declared = declared(auto_sql);
        let counted = bed_fields(&declared);
        if self.defined < 3 && counted >= 3 {
            self.defined = counted;
        }
        self.fields = declared
            .iter()
            .map(|(field, about, _)| ((*field).to_owned(), (*about).to_owned()))
            .collect();
        self.lists = declared
            .iter()
            .enumerate()
            .filter(|(_, (.., list))| *list)
            .map(|(column, _)| column)
            .collect();
        self.labels = label_columns(&declared);
    }

    pub fn is_bed(&self) -> bool {
        self.bed
    }

    pub fn has_lookup(&self) -> bool {
        self.lookup.is_some()
    }

    pub fn fields(&self, extra: &str) -> Vec<Field> {
        self.fields_without(extra, &[])
    }

    /// The fields of a link in a bigInteract file, without the ends and the color that the arc
    /// shows.
    pub fn link_fields(&self, extra: &str) -> Vec<Field> {
        let hidden: Vec<&str> = LINK_COLUMNS
            .iter()
            .chain(ENDS.iter().flatten())
            .copied()
            .collect();
        self.fields_without(extra, &hidden)
    }

    fn fields_without(&self, extra: &str, hidden: &[&str]) -> Vec<Field> {
        if extra.is_empty() {
            return Vec::new();
        }
        let mut found = Vec::new();
        for (place, value) in extra.split('\t').enumerate() {
            let column = self.defined + place;
            let (name, about) = self
                .fields
                .get(column)
                .map_or(("", ""), |(name, about)| (name.as_str(), about.as_str()));
            if name.starts_with('_') || !fields::shown(value) || hidden.contains(&name) {
                continue;
            }
            let label = if name.is_empty() {
                format!("Column {}", column + 1)
            } else {
                fields::label(about, name)
            };
            let value = fields::plain(fields::linked(value));
            // UCSC writes a comma after each item of a list, also in a list that is a text field.
            let value = if self.lists.contains(&column) || value.ends_with(',') {
                fields::listed(&value)
            } else if fields::names_ontology(about) {
                fields::ontology(&value)
            } else {
                Some(value)
            };
            if let Some(value) = value {
                found.push(Field { label, value });
            }
        }
        found
    }

    pub fn label_with(&mut self, field: &str) {
        let column = self.fields.iter().position(|(name, _)| name == field);
        if let Some(column) = column.filter(|&column| column > 3) {
            self.labels = vec![column];
        }
    }

    fn contig(&self, id: u32) -> Option<&str> {
        let slot = self.ids.iter().position(|known| *known == id)?;
        Some(&self.names[slot])
    }

    fn column(&self, name: &str) -> Option<usize> {
        self.fields.iter().position(|(field, _)| field == name)
    }

    /// True for a bigInteract file, which is a bigBed file of links between two regions.
    pub fn is_interact(&self) -> bool {
        self.bed && self.ends().is_some()
    }

    /// True for a bigMaf file, which is a bigBed file of the blocks of a multiple alignment.
    pub fn is_maf(&self) -> bool {
        self.bed && self.column("mafBlock") == Some(3)
    }

    /// Gives the blocks of a bigMaf file that touch a region of a contig, in order.
    pub fn alignments(
        &self,
        reader: &mut (impl Read + Seek),
        contig: &str,
        region: Region,
        mut each: impl FnMut(&Block<'_>),
    ) -> Result<(), Error> {
        let Some(id) = self.id(contig) else {
            return Ok(());
        };
        for (offset, size) in blocks(reader, self.full, self.big, id, region)? {
            let data = self.block(reader, offset, size)?;
            for item in items(&data, self.big)? {
                if item.chromosome != id || !touches(item.start, item.end, region) {
                    continue;
                }
                if let Some(block) = maf::block(item.rest).map_err(Error::Invalid)? {
                    each(&block);
                }
            }
        }
        Ok(())
    }

    /// The columns of the two ends of a link, in either set of names.
    fn ends(&self) -> Option<[usize; 6]> {
        ENDS.iter().find_map(|names| {
            let mut columns = [0; 6];
            for (column, name) in columns.iter_mut().zip(names) {
                *column = self.column(name)?;
            }
            Some(columns)
        })
    }

    /// The links of a bigInteract file that touch a region of a contig.
    pub fn interactions(
        &self,
        reader: &mut (impl Read + Seek),
        contig: &str,
        region: Region,
    ) -> Result<Vec<Interaction>, Error> {
        let (Some(id), Some(columns)) = (self.id(contig), Columns::of(self)) else {
            return Ok(Vec::new());
        };
        let mut found = Vec::new();
        for (offset, size) in blocks(reader, self.full, self.big, id, region)? {
            let block = self.block(reader, offset, size)?;
            for item in items(&block, self.big)? {
                if item.chromosome == id && touches(item.start, item.end, region) {
                    found.extend(columns.link(contig, &item, self.defined));
                }
            }
        }
        Ok(found)
    }

    pub fn features(
        &self,
        reader: &mut (impl Read + Seek),
        contig: &str,
        region: Region,
    ) -> Result<Vec<Feature>, Error> {
        let Some(id) = self.id(contig) else {
            return Ok(Vec::new());
        };
        let mut found = Vec::new();
        for (offset, size) in blocks(reader, self.full, self.big, id, region)? {
            let block = self.block(reader, offset, size)?;
            for item in items(&block, self.big)? {
                if item.chromosome == id && touches(item.start, item.end, region) {
                    found.push(feature(contig, &item, self.defined, &self.labels)?);
                }
            }
        }
        Ok(found)
    }

    /// The compressed bytes of the data blocks that hold the items of a region.
    pub fn data_size(
        &self,
        reader: &mut (impl Read + Seek),
        contig: &str,
        region: Region,
    ) -> Result<u64, Error> {
        let Some(id) = self.id(contig) else {
            return Ok(0);
        };
        let found = blocks(reader, self.full, self.big, id, region)?;
        Ok(found.iter().map(|(_, size)| size).sum())
    }

    pub fn find(
        &self,
        reader: &mut (impl Read + Seek),
        name: &str,
    ) -> Result<Vec<(String, Feature)>, Error> {
        let exact = self.matching(reader, name, false)?;
        if exact.is_empty() && name.bytes().any(|byte| byte.is_ascii_alphabetic()) {
            return self.matching(reader, name, true);
        }
        Ok(exact)
    }

    fn matching(
        &self,
        reader: &mut (impl Read + Seek),
        name: &str,
        fold: bool,
    ) -> Result<Vec<(String, Feature)>, Error> {
        let Some(tree) = self.lookup else {
            return Ok(Vec::new());
        };
        let mut found = Vec::new();
        for (offset, size) in tree_find(reader, tree, self.big, name.as_bytes(), fold)? {
            let block = self.block(reader, offset, size)?;
            for item in items(&block, self.big)? {
                let first = item.rest.split('\t').next().unwrap_or_default();
                if !same(first.as_bytes(), name.as_bytes(), fold) {
                    continue;
                }
                if let Some(contig) = self.contig(item.chromosome) {
                    let feature = feature(contig, &item, self.defined, &self.labels)?;
                    found.push((contig.to_owned(), feature));
                }
            }
        }
        Ok(found)
    }

    fn zoom(&self, desired: u64) -> Option<Zoom> {
        if desired <= 1 {
            return None;
        }
        self.zooms
            .iter()
            .filter(|zoom| zoom.reduction <= desired)
            .max_by_key(|zoom| zoom.reduction)
            .copied()
    }

    pub fn summaries(
        &self,
        reader: &mut (impl Read + Seek),
        contig: &str,
        region: Region,
        desired: u64,
    ) -> Result<Vec<Summary>, Error> {
        let Some(zoom) = self.zoom(desired) else {
            if self.bed {
                let features = self.features(reader, contig, region)?;
                return Ok(depths(features.iter().map(Feature::span), region));
            }
            return self.records(reader, contig, region);
        };
        let Some(id) = self.id(contig) else {
            return Ok(Vec::new());
        };
        let mut found = Vec::new();
        for (offset, size) in blocks(reader, zoom.index, self.big, id, region)? {
            let block = self.block(reader, offset, size)?;
            found.extend(records(&block, self.big, id, region)?);
        }
        Ok(found)
    }

    /// The parts of the file with the data that `summaries` reads for a region. A part has the
    /// places of its first byte and of the byte after its last one.
    pub fn parts(
        &self,
        reader: &mut (impl Read + Seek),
        contig: &str,
        region: Region,
        desired: u64,
    ) -> Result<Vec<(u64, u64)>, Error> {
        let Some(id) = self.id(contig) else {
            return Ok(Vec::new());
        };
        let tree = self.zoom(desired).map_or(self.full, |zoom| zoom.index);
        let found = blocks(reader, tree, self.big, id, region)?;
        Ok(found
            .into_iter()
            .map(|(start, size)| (start, start.saturating_add(size)))
            .collect())
    }

    pub fn bins(
        &self,
        reader: &mut (impl Read + Seek),
        contig: &str,
        region: Region,
        count: usize,
    ) -> Result<Vec<Option<Bin>>, Error> {
        if count == 0 || region.is_empty() {
            return Ok(vec![None; count]);
        }
        let desired = region.len() / count as u64 / 2;
        let summaries = self.summaries(reader, contig, region, desired)?;
        Ok(signal::bins(&summaries, region, count))
    }

    pub fn names(&self) -> &[String] {
        &self.names
    }

    /// The length of a contig, by its name in the file.
    pub fn length(&self, contig: &str) -> Option<u64> {
        let slot = self.names.iter().position(|name| name == contig)?;
        self.lengths.get(slot).copied().map(u64::from)
    }

    pub fn lines(
        &self,
        reader: &mut (impl Read + Seek),
        contig: &str,
    ) -> Result<Vec<String>, Error> {
        let Some(id) = self.id(contig) else {
            return Ok(Vec::new());
        };
        let mut found = Vec::new();
        for (offset, size) in blocks(reader, self.full, self.big, id, Region::between(0, 1 << 32))?
        {
            let block = self.block(reader, offset, size)?;
            for item in items(&block, self.big)? {
                if item.chromosome == id {
                    found.push(line(contig, &item));
                }
            }
        }
        Ok(found)
    }

    /// The signal of a region for a page. It has each value of the region when there are at most
    /// `most.0`. Else it has the finest summaries of the file of which there are at most `most.1`.
    /// When all summaries of the file are too many, the coarsest ones join their neighbors.
    pub fn cut(
        &self,
        reader: &mut (impl Read + Seek),
        contig: &str,
        region: Region,
        most: (usize, usize),
    ) -> Result<Vec<Summary>, Error> {
        if self.bed {
            return Err(Error::Invalid(Reason::BigBed));
        }
        let Some(id) = self.id(contig) else {
            return Ok(Vec::new());
        };
        let place = (id, region);
        let mut coarsest: (u64, Decode) = (self.full, section);
        if let Some(found) = self.within(reader, coarsest, place, most.0)? {
            return Ok(found);
        }
        let mut zooms = self.zooms.clone();
        zooms.sort_by_key(|zoom| zoom.reduction);
        for zoom in zooms {
            coarsest = (zoom.index, records);
            if let Some(found) = self.within(reader, coarsest, place, most.1)? {
                return Ok(found);
            }
        }
        let (tree, decode) = coarsest;
        let mut fit = Fit::new(most);
        for (offset, size) in blocks(reader, tree, self.big, id, region)? {
            let block = self.block(reader, offset, size)?;
            fit.extend(decode(&block, self.big, id, region)?);
        }
        Ok(fit.finish())
    }

    /// The summaries of a region from the blocks of a tree, or nothing when there are more than
    /// `most`. It then stops at the block that has one too many.
    fn within(
        &self,
        reader: &mut (impl Read + Seek),
        (tree, decode): (u64, Decode),
        (id, region): (u32, Region),
        most: usize,
    ) -> Result<Option<Vec<Summary>>, Error> {
        let mut found = Vec::new();
        for (offset, size) in blocks(reader, tree, self.big, id, region)? {
            let block = self.block(reader, offset, size)?;
            found.extend(decode(&block, self.big, id, region)?);
            if found.len() > most {
                return Ok(None);
            }
        }
        Ok(Some(found))
    }

    fn id(&self, contig: &str) -> Option<u32> {
        let slot = self.names.iter().position(|name| name == contig)?;
        Some(self.ids[slot])
    }

    fn block(
        &self,
        reader: &mut (impl Read + Seek),
        offset: u64,
        size: u64,
    ) -> Result<Vec<u8>, Error> {
        if size > BLOCK_LIMIT {
            return Err(Error::Invalid(Reason::BadBlock));
        }
        let raw = chunk(reader, offset, size as usize)?;
        if self.buffer == 0 {
            return Ok(raw);
        }
        decompress_to_vec_zlib_with_limit(&raw, self.buffer as usize)
            .map_err(|_| Error::Invalid(Reason::BadBlock))
    }

    pub fn records(
        &self,
        reader: &mut (impl Read + Seek),
        contig: &str,
        region: Region,
    ) -> Result<Vec<Summary>, Error> {
        let Some(id) = self.id(contig) else {
            return Ok(Vec::new());
        };
        let mut found = Vec::new();
        for (offset, size) in blocks(reader, self.full, self.big, id, region)? {
            let block = self.block(reader, offset, size)?;
            found.extend(section(&block, self.big, id, region)?);
        }
        Ok(found)
    }
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;

    use super::Index;
    use crate::traced::Traced;
    use crate::{Error, Reason};

    #[test]
    fn other_files_are_not_bigwig() {
        let error = Index::read(&mut Cursor::new(vec![0; 64])).unwrap_err();
        assert!(matches!(error, Error::Invalid(Reason::NotBigWig)));
    }

    #[test]
    fn data_sizes_add_up_the_blocks_of_a_region() {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/genes.bb");
        let mut file = std::io::BufReader::new(std::fs::File::open(&path).unwrap());
        let index = Index::read(&mut file).unwrap();
        let mut size = |contig: &str, start, end| {
            index
                .data_size(&mut file, contig, genie_core::Region::between(start, end))
                .unwrap()
        };
        let whole = size("chr1", 0, 3_000_000);
        let part = size("chr1", 0, 20_000);
        assert!(part > 0 && part < whole, "{part} {whole}");
        assert!(whole < std::fs::metadata(&path).unwrap().len());
        assert_eq!(size("chr9", 0, 100), 0);
    }

    #[test]
    fn contigs_have_their_lengths() {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/genes.bb");
        let index = Index::read(&mut std::fs::File::open(path).unwrap()).unwrap();
        assert_eq!(index.length("chr2"), Some(3_000_000));
        assert_eq!(index.length("chr9"), None);
    }

    /// A page of the web viewer asks a server for these parts before it reads them. The tree of
    /// their places comes first.
    #[test]
    fn summaries_read_only_the_parts_that_the_tree_names() {
        let mut sizes = Vec::new();
        for (start, end, step) in [(0, 3_000_000, 65_536), (0, 3_000_000, 1), (1_000, 2_000, 1)] {
            let region = genie_core::Region::between(start, end);
            let mut file = Traced::open("signal.bw");
            let index = Index::read(&mut file).unwrap();
            file.taken.clear();
            let mut parts = index.parts(&mut file, "chr1", region, step).unwrap();
            sizes.push(parts.iter().map(|(start, end)| end - start).sum::<u64>());
            parts.append(&mut file.taken);
            let found = index.summaries(&mut file, "chr1", region, step).unwrap();
            assert_ne!(found, []);
            assert_eq!(file.outside(&parts), [], "{region:?} {step}");
            assert_eq!(index.parts(&mut file, "none", region, step).unwrap(), []);
        }
        assert!(sizes[0] < sizes[1] && sizes[2] < sizes[1], "{sizes:?}");
    }

    fn opened(name: &str) -> (Index, std::io::BufReader<std::fs::File>) {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data")
            .join(name);
        let mut file = std::io::BufReader::new(std::fs::File::open(&path).unwrap());
        (Index::read(&mut file).unwrap(), file)
    }

    #[test]
    fn big_interact_files_give_links_with_their_ends_in_order() {
        use genie_core::Region;
        let (index, mut file) = opened("interact.bb");
        assert!(index.is_interact());
        assert!(!opened("genes.bb").0.is_interact());
        let mut links = |contig: &str, start, end| {
            index
                .interactions(&mut file, contig, Region::between(start, end))
                .unwrap()
        };
        let middle = links("chr1", 300_000, 310_000);
        assert_eq!(middle.len(), 1);
        let far = &middle[0];
        assert_eq!(far.name, "loopB");
        assert_eq!(far.near, Region::between(10_000, 12_000));
        assert_eq!(far.far, Region::between(398_000, 400_000));
        assert_eq!((far.value, far.color), (Some(40.0), Some([0, 0, 255])));
        let all = links("chr1", 0, 1_000_000);
        let names: Vec<&str> = all.iter().map(|link| link.name.as_str()).collect();
        assert_eq!(names, ["loopA", "loopB", "trans", ""]);
        assert_eq!(all[0].color, Some([255, 0, 0]));
        assert_eq!((all[2].color, all[2].value), (None, Some(3.0)));
        assert_eq!(all[2].elsewhere.as_deref(), Some("chr2"));
        assert_eq!(all[2].far, Region::between(200_000, 201_000));
        let other = links("chr2", 0, 500_000);
        assert_eq!(other[0].near, Region::between(200_000, 201_000));
        assert_eq!(other[0].elsewhere.as_deref(), Some("chr1"));
        let fields: Vec<(String, String)> = index
            .link_fields(&all[0].extra)
            .into_iter()
            .map(|field| (field.label, field.value))
            .collect();
        let labels: Vec<&str> = fields.iter().map(|(label, _)| label.as_str()).collect();
        assert_eq!(
            labels,
            [
                "Experiment name",
                "Name of the source region",
                "Name of the target region"
            ]
        );
        assert_eq!(fields[0].1, "hic");
    }

    /// bigInteract files from before 2019 name the ends region1 and region2.
    #[test]
    fn big_interact_files_with_the_older_names_of_the_ends_give_the_same_links() {
        use genie_core::Region;
        let (index, mut file) = opened("interact.bb");
        let mut older = index.clone();
        for (field, _) in &mut older.fields {
            *field = field
                .replace("source", "region1")
                .replace("target", "region2");
        }
        assert!(older.is_interact());
        let region = Region::between(0, 1_000_000);
        let wanted = index.interactions(&mut file, "chr1", region).unwrap();
        let found = older.interactions(&mut file, "chr1", region).unwrap();
        assert_eq!(found, wanted);
        let labels: Vec<String> = older
            .link_fields(&found[0].extra)
            .into_iter()
            .map(|field| field.label)
            .collect();
        assert_eq!(
            labels,
            [
                "Experiment name",
                "Name of the source region",
                "Name of the target region"
            ]
        );
    }

    /// The blocks of the test file come from a MAF file with 17 species, and `bedToBigBed` of UCSC
    /// made the file of them.
    #[test]
    fn big_maf_files_give_the_blocks_of_a_region() {
        use genie_core::Region;
        use genie_core::species::{Bases, Builder};
        let (index, mut file) = opened("species.bb");
        assert!(index.is_maf() && !index.is_interact());
        assert!(!opened("genes.bb").0.is_maf());
        let mut spans = |contig: &str, region| {
            let mut found = Vec::new();
            index
                .alignments(&mut file, contig, region, |block| {
                    assert_eq!(block.reference.species, "hg38");
                    assert_eq!(block.reference.contig, contig);
                    found.push(block.span());
                })
                .unwrap();
            found
        };
        let whole = spans("chr1", Region::between(0, 20_000));
        assert_eq!(whole.len(), 40);
        assert_eq!(whole[0], Region::between(1_000, 1_030));
        assert!(whole.is_sorted_by_key(|span| span.start()));
        let part = Region::between(2_000, 2_100);
        let wanted: Vec<Region> = whole
            .iter()
            .filter(|span| span.overlaps(part))
            .copied()
            .collect();
        assert_eq!(spans("chr1", part), wanted);
        assert_eq!(spans("chr2", Region::between(0, 20_000)).len(), 3);
        assert_eq!(spans("chr3", Region::between(0, 20_000)), []);

        let region = Region::between(1_000, 1_030);
        let mut builder = Builder::new(region, 1);
        index
            .alignments(&mut file, "chr1", region, |block| {
                assert!(matches!(block.reference.bases, Bases::Aligned(_)));
                builder.add(block);
            })
            .unwrap();
        let found = builder.finish();
        assert_eq!(found.reference, b"CCATGCAAGCAGCCAGATGAGTCTAGTTCA");
        assert_eq!(found.lanes[0].species, "panTro6");
        assert_eq!(found.lanes[0].cells, b"CCATGC--------AGATGAGTCTAGTTCA");
    }

    /// An autoSql like the one of dbSNP 155 at UCSC, with a text of two characters.
    const DBSNP: &str = "table bigDbSnp
\"Variant summary data extracted from dbSNP\"
    (
    string chrom; \"Reference sequence chromosome or scaffold\"
    uint chromStart; \"Start position in chrom\"
    uint chromEnd; \"End position in chrom\"
    string name; \"dbSNP Reference SNP (rs) identifier\"
    lstring ref; \"Reference allele\"
    int altCount; \"Number of alternate alleles\"
    lstring[altCount] alts; \"Alternate alleles\"
    char[2] code; \"Code of two letters\"
    int freqSourceCount; \"Number of projects reporting frequencies for this variant\"
    double[freqSourceCount] minorAlleleFreq; \"Minor allele frequency from each project, -inf if not reported\"
    lstring[freqSourceCount] majorAllele; \"Major allele from each project\"
    uint maxFuncImpact; \"Sequence Ontology (SO) ID of greatest functional impact on gene (or 0 if none)\"
    enum(snv, mnv, ins, del, delins, identity) class; \"Variation class\"
    lstring ucscNotes; \"Interesting or anomalous properties noted by UCSC\"
    )
";

    /// A char array of an autoSql gives one text.
    #[test]
    fn auto_sql_lists_are_the_arrays_that_are_not_text() {
        let lists: Vec<&str> = super::declared(DBSNP)
            .iter()
            .filter(|(.., list)| *list)
            .map(|(name, ..)| *name)
            .collect();
        assert_eq!(lists, ["alts", "minorAlleleFreq", "majorAllele"]);
    }

    #[test]
    fn list_items_keep_their_places_and_ontology_numbers_show_their_terms() {
        let (mut index, _) = opened("genes.bb");
        index.defined = 4;
        index.declare(DBSNP);
        let values = |extra: &str| -> Vec<String> {
            index
                .fields(extra)
                .into_iter()
                .map(|field| field.value)
                .collect()
        };
        assert_eq!(
            values("G\t1\tT,\tGT\t3\t0.5,-inf,0.25,\tG,,G,\t1623\tsnv\tclinvar,commonSome,"),
            [
                "G",
                "1",
                "T",
                "GT",
                "3",
                "0.5, –, 0.25",
                "G, –, G",
                "5_prime_UTR_variant (SO:0001623)",
                "snv",
                "clinvar, commonSome"
            ]
        );
        assert_eq!(
            values("G\t1\tT,\tGT\t2\t-inf,-inf,\t,,\t0\tsnv\t"),
            ["G", "1", "T", "GT", "2", "snv"]
        );
    }

    /// Old bigBed files can give 0 as the number of BED fields. The autoSql then tells it.
    #[test]
    fn files_without_the_number_of_bed_fields_count_them_in_the_auto_sql() {
        use genie_core::Region;
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/interact.bb");
        let mut bytes = std::fs::read(path).unwrap();
        bytes[34..36].copy_from_slice(&0_u16.to_le_bytes());
        let mut file = Cursor::new(bytes);
        let index = Index::read(&mut file).unwrap();
        let region = Region::between(0, 1_000_000);
        assert_eq!(index.features(&mut file, "chr1", region).unwrap().len(), 4);
        let (wanted, mut original) = opened("interact.bb");
        assert_eq!(
            index.interactions(&mut file, "chr1", region).unwrap(),
            wanted.interactions(&mut original, "chr1", region).unwrap()
        );
    }
}
