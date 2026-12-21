//! The encodings of CRAM data series take values from the core bit stream or from external
//! blocks.

#[cfg(verus_keep_ghost)]
use vstd::arithmetic::power2::{
    lemma_pow2_strictly_increases, lemma_pow2_unfold, lemma2_to64, pow2,
};
#[cfg(verus_keep_ghost)]
use vstd::bits::{lemma_u32_pow2_no_overflow, lemma_u32_shl_is_mul};
use vstd::prelude::*;
use vstd::slice::{slice_subrange, slice_to_vec};

use super::bits::{Bits, Bytes, bad, read_itf8};
#[cfg(verus_keep_ghost)]
use super::bits::{spec_bit, spec_bits};
use crate::Error;

verus! {

/// The canonical Huffman codes of a data series, with the bit length, the code and the symbol
/// of each code, the shorter codes first.
#[derive(Debug, Clone, PartialEq, Eq)]
#[verifier::allow(autoderive_clone_without_spec)]
pub(crate) struct Huffman {
    codes: Vec<(u32, u32, i32)>,
}

impl Huffman {
    /// Each code has 31 bits or fewer, and no code is shorter than the code before it.
    pub(crate) closed spec fn valid(&self) -> bool {
        &&& forall|index: int|
            0 <= index < self.codes.len() ==> #[trigger] self.codes[index].0 <= 31
        &&& forall|index: int|
            0 < index < self.codes.len() ==> #[trigger] self.codes[index].0 >= self.codes[index
                - 1].0
    }

    /// The symbol of the first code whose bits come next in the stream, and the place after
    /// its bits. Nothing when no code fits, or when the stream stops before the bits. A code of
    /// more than 31 bits, or with fewer bits than the code before it, also gives nothing.
    fn decode(&self, bits: &mut Bits) -> (symbol: Option<i32>)
        requires
            old(bits).valid(),
        ensures
            final(bits).valid(),
            final(bits).bytes() == old(bits).bytes(),
            match symbol {
                Some(symbol) => exists|index: int|
                    #![trigger self.codes[index]]
                    0 <= index < self.codes.len() && self.codes[index].2 == symbol
                        && self.codes[index].1 == spec_bits(
                        old(bits).bytes(),
                        old(bits).place(),
                        self.codes[index].0 as nat,
                    ) && final(bits).place() == old(bits).place() + self.codes[index].0
                        && forall|other: int|
                        0 <= other < index ==> #[trigger] self.codes[other].1 != spec_bits(
                            old(bits).bytes(),
                            old(bits).place(),
                            self.codes[other].0 as nat,
                        ),
                None => true,
            },
    {
        let ghost start = bits.place();
        let ghost bytes = bits.bytes();
        let mut code: u32 = 0;
        let mut length: u32 = 0;
        let mut index: usize = 0;
        proof {
            lemma2_to64();
        }
        while index < self.codes.len()
            invariant
                bits.valid(),
                bits.bytes() == bytes,
                bytes == old(bits).bytes(),
                start == old(bits).place(),
                bits.place() == start + length,
                index <= self.codes.len(),
                length <= 31,
                code == spec_bits(bytes, start, length as nat),
                code < pow2(length as nat),
                forall|other: int|
                    0 <= other < index ==> #[trigger] self.codes[other].1 != spec_bits(
                        bytes,
                        start,
                        self.codes[other].0 as nat,
                    ),
            decreases self.codes.len() - index,
        {
            let (size, value, symbol) = self.codes[index];
            if size > 31 || size < length {
                return None;
            }
            while length < size
                invariant
                    bits.valid(),
                    bits.bytes() == bytes,
                    bytes == old(bits).bytes(),
                    bits.place() == start + length,
                    length <= size,
                    size <= 31,
                    code == spec_bits(bytes, start, length as nat),
                    code < pow2(length as nat),
                decreases size - length,
            {
                let bit = bits.bit()?;
                proof {
                    lemma2_to64();
                    lemma_pow2_unfold((length + 1) as nat);
                    lemma_pow2_strictly_increases(length as nat, 31);
                }
                code = code * 2 + bit;
                length += 1;
            }
            if code == value {
                assert(self.codes[index as int].1 == spec_bits(
                    bytes,
                    start,
                    self.codes[index as int].0 as nat,
                ));
                return Some(symbol);
            }
            index += 1;
        }
        None
    }
}

/// Canonical codes for symbols with their bit lengths, the shorter codes first, as CRAM gives
/// them. Within a length the codes count up. A longer length starts at the next code of the
/// length before, with 0 bits after it. Lengths of more than 31 bits, lengths out of order, or
/// more codes than 32 bits can count, give nothing.
fn canonical(pairs: &[(u32, i32)]) -> (huffman: Option<Huffman>)
    ensures
        match huffman {
            Some(huffman) => huffman.valid() && huffman.codes.len() == pairs.len() && forall|
                index: int,
            |
                0 <= index < pairs.len() ==> #[trigger] huffman.codes[index].0 == pairs[index].0
                    && huffman.codes[index].2 == pairs[index].1,
            None => true,
        },
{
    let mut codes: Vec<(u32, u32, i32)> = Vec::with_capacity(pairs.len());
    let mut code: u32 = 0;
    let mut last: u32 = 0;
    let mut index: usize = 0;
    while index < pairs.len()
        invariant
            index <= pairs.len(),
            codes.len() == index,
            last <= 31,
            index > 0 ==> codes[index - 1].0 == last,
            forall|other: int| 0 <= other < index ==> #[trigger] codes[other].0 <= 31,
            forall|other: int|
                0 < other < index ==> #[trigger] codes[other].0 >= codes[other - 1].0,
            forall|other: int|
                0 <= other < index ==> #[trigger] codes[other].0 == pairs[other].0
                    && codes[other].2 == pairs[other].1,
        decreases pairs.len() - index,
    {
        let (length, symbol) = pairs[index];
        if length > 31 || length < last {
            return None;
        }
        if index > 0 {
            code = code.checked_add(1)?;
        }
        if length > last {
            code <<= length - last;
            last = length;
        }
        codes.push((length, code, symbol));
        index += 1;
    }
    Some(Huffman { codes })
}

/// The number of a gamma code. The code is `zeros` 0 bits, then a 1 bit and `zeros` more bits.
/// Its number is 2 to the power of `zeros` plus the number of the bits after the 1 bit. More than
/// 31 zeros, or a stream that stops before the bits, give nothing.
fn gamma(bits: &mut Bits) -> (value: Option<u32>)
    requires
        old(bits).valid(),
    ensures
        final(bits).valid(),
        final(bits).bytes() == old(bits).bytes(),
        match value {
            Some(value) => exists|zeros: nat|
                #![trigger spec_bits(old(bits).bytes(), old(bits).place(), zeros)]
                zeros <= 31 && spec_bits(old(bits).bytes(), old(bits).place(), zeros) == 0
                    && spec_bit(old(bits).bytes(), old(bits).place() + zeros) == 1 && value
                    == pow2(zeros) + spec_bits(
                    old(bits).bytes(),
                    old(bits).place() + zeros + 1,
                    zeros,
                ) && final(bits).place() == old(bits).place() + 2 * zeros + 1,
            None => true,
        },
{
    let ghost start = bits.place();
    let ghost bytes = bits.bytes();
    let mut zeros: u32 = 0;
    let mut bit = bits.bit()?;
    while bit == 0
        invariant
            bits.valid(),
            bits.bytes() == bytes,
            bytes == old(bits).bytes(),
            start == old(bits).place(),
            zeros <= 31,
            bits.place() == start + zeros + 1,
            spec_bits(bytes, start, zeros as nat) == 0,
            bit == spec_bit(bytes, start + zeros),
            bit <= 1,
        decreases 31 - zeros,
    {
        if zeros == 31 {
            return None;
        }
        zeros += 1;
        bit = bits.bit()?;
    }
    let rest = bits.bits(zeros)?;
    proof {
        lemma_u32_pow2_no_overflow(zeros as nat);
        lemma_u32_shl_is_mul(1, zeros);
    }
    let high = 1u32 << zeros;
    assert(high | rest == high + rest) by (bit_vector)
        requires
            rest < high,
            high == 1u32 << zeros,
            zeros < 32,
    ;
    assert(spec_bits(bytes, start, zeros as nat) == 0);
    Some(high | rest)
}

/// The number of a subexponential code with parameter `k`. The code starts with `ones` 1 bits
/// and a 0 bit. With no ones, its number is the number of the next `k` bits. With ones, its
/// number is 2 to the power of `k + ones - 1` plus the number of the next `k + ones - 1` bits.
/// More than 31 ones, numbers of more than 32 bits, or a stream that stops before the bits, give
/// nothing.
fn subexp(bits: &mut Bits, k: u32) -> (value: Option<u32>)
    requires
        old(bits).valid(),
    ensures
        final(bits).valid(),
        final(bits).bytes() == old(bits).bytes(),
        match value {
            Some(value) => exists|ones: nat|
                #![trigger spec_bits(old(bits).bytes(), old(bits).place(), ones)]
                ones <= 31 && spec_bits(old(bits).bytes(), old(bits).place(), ones) == pow2(ones)
                    - 1 && spec_bit(old(bits).bytes(), old(bits).place() + ones) == 0 && if ones
                    == 0 {
                    value == spec_bits(old(bits).bytes(), old(bits).place() + 1, k as nat)
                        && final(bits).place() == old(bits).place() + 1 + k
                } else {
                    k + ones - 1 < 32 && value == pow2((k + ones - 1) as nat) + spec_bits(
                        old(bits).bytes(),
                        old(bits).place() + ones + 1,
                        (k + ones - 1) as nat,
                    ) && final(bits).place() == old(bits).place() + 2 * ones + k
                },
            None => true,
        },
{
    let ghost start = bits.place();
    let ghost bytes = bits.bytes();
    let mut ones: u32 = 0;
    let mut bit = bits.bit()?;
    proof {
        lemma2_to64();
    }
    while bit == 1
        invariant
            bits.valid(),
            bits.bytes() == bytes,
            bytes == old(bits).bytes(),
            start == old(bits).place(),
            ones <= 31,
            bits.place() == start + ones + 1,
            spec_bits(bytes, start, ones as nat) == pow2(ones as nat) - 1,
            bit == spec_bit(bytes, start + ones),
            bit <= 1,
        decreases 31 - ones,
    {
        if ones == 31 {
            return None;
        }
        proof {
            lemma_pow2_unfold((ones + 1) as nat);
        }
        ones += 1;
        bit = bits.bit()?;
    }
    if ones == 0 {
        let value = bits.bits(k)?;
        assert(spec_bits(bytes, start, 0) == pow2(0) - 1);
        return Some(value);
    }
    let width = k.checked_add(ones - 1)?;
    if width >= 32 {
        return None;
    }
    let rest = bits.bits(width)?;
    proof {
        lemma_u32_pow2_no_overflow(width as nat);
        lemma_u32_shl_is_mul(1, width);
    }
    let high = 1u32 << width;
    assert(high | rest == high + rest) by (bit_vector)
        requires
            rest < high,
            high == 1u32 << width,
            width < 32,
    ;
    assert(spec_bits(bytes, start, ones as nat) == pow2(ones as nat) - 1);
    Some(high | rest)
}

/// The coding of the numbers of a data series. The value of a bit coding is the number of its
/// bits minus its offset.
#[derive(Debug, Clone, PartialEq, Eq)]
#[verifier::allow(autoderive_clone_without_spec)]
pub(crate) enum Number {
    Null,
    External(i32),
    Huffman(Huffman),
    Beta { offset: i32, bits: u32 },
    Subexp { offset: i32, k: u32 },
    Gamma { offset: i32 },
}

/// The coding of a data series. A `ByteArrayLen` array has a coding of numbers for its length
/// and one for its bytes. The bytes of a `ByteArrayStop` array are in an external block, with a
/// stop byte after them.
#[derive(Debug, Clone, PartialEq, Eq)]
#[verifier::allow(autoderive_clone_without_spec)]
pub(crate) enum Encoding {
    Number(Number),
    ByteArrayLen(Number, Number),
    ByteArrayStop(u8, i32),
}

/// The core bit stream and the external blocks of a slice, each with its own read position.
pub(crate) struct Streams<'a> {
    pub core: Bits<'a>,
    /// The content id and the bytes of each external block, with the place of its next byte.
    pub external: Vec<(i32, &'a [u8], usize)>,
    /// The bytes of memory that the records of the slice can still take.
    pub room: usize,
}

impl<'a> Streams<'a> {
    /// The core bit stream is valid.
    pub(crate) open spec fn valid(&self) -> bool {
        self.core.valid()
    }

    /// The block at `index` is the last external block with the content id.
    pub(crate) open spec fn last(&self, id: i32, index: int) -> bool {
        &&& 0 <= index < self.external.len()
        &&& self.external[index].0 == id
        &&& forall|other: int|
            index < other < self.external.len() ==> #[trigger] self.external[other].0 != id
    }

    /// The streams are `before` with the place of the external block at `index` after the bytes
    /// of `value`. These bytes come at the place of the block in `before`.
    pub(crate) open spec fn took(&self, before: Streams<'a>, index: int, value: Seq<u8>) -> bool {
        &&& 0 <= index < before.external.len()
        &&& before.external[index].2 + value.len() <= before.external[index].1@.len()
        &&& value == before.external[index].1@.subrange(
            before.external[index].2 as int,
            before.external[index].2 + value.len(),
        )
        &&& self.core == before.core
        &&& self.external@ == before.external@.update(
            index,
            (
                before.external[index].0,
                before.external[index].1,
                (before.external[index].2 + value.len()) as usize,
            ),
        )
    }

    /// The place in `external` of the last block with the content id, as a map from the ids to
    /// the blocks gives it. Nothing when no block has the id.
    fn find(&self, id: i32) -> (found: Option<usize>)
        ensures
            match found {
                Some(index) => self.last(id, index as int),
                None => forall|index: int|
                    0 <= index < self.external.len() ==> #[trigger] self.external[index].0 != id,
            },
    {
        let mut index = self.external.len();
        while index > 0
            invariant
                index <= self.external.len(),
                forall|other: int|
                    index <= other < self.external.len() ==> #[trigger] self.external[other].0
                        != id,
            decreases index,
        {
            index -= 1;
            if self.external[index].0 == id {
                return Some(index);
            }
        }
        None
    }

    /// The next `count` bytes of the last external block with the content id, and the place
    /// after them. Nothing when no block has the id, or when the block stops before the bytes.
    fn take(&mut self, id: i32, count: usize) -> (part: Option<&'a [u8]>)
        ensures
            final(self).room == old(self).room,
            final(self).core == old(self).core,
            match part {
                Some(part) => part@.len() == count && exists|index: int|
                    #[trigger] old(self).last(id, index) && final(self).took(
                        *old(self),
                        index,
                        part@,
                    ),
                None => true,
            },
    {
        let index = self.find(id)?;
        let (key, data, at) = self.external[index];
        let end = at.checked_add(count)?;
        if end > data.len() {
            return None;
        }
        let part = slice_subrange(data, at, end);
        self.external.set(index, (key, data, end));
        proof {
            assert(old(self).last(id, index as int));
            assert(self.took(*old(self), index as int, part@));
        }
        Some(part)
    }

    /// The next byte of the last external block with the content id, and the place after it.
    /// Nothing when no block has the id, or at the end of the block.
    fn byte(&mut self, id: i32) -> (byte: Option<u8>)
        ensures
            final(self).room == old(self).room,
            final(self).core == old(self).core,
            match byte {
                Some(byte) => exists|index: int|
                    #[trigger] old(self).last(id, index) && final(self).took(
                        *old(self),
                        index,
                        seq![byte],
                    ),
                None => true,
            },
    {
        let part = self.take(id, 1)?;
        let byte = part[0];
        assert(part@ =~= seq![byte]);
        Some(byte)
    }

    /// The ITF8 number at the place of the last external block with the content id, as a signed
    /// number, and the place after it. Nothing when no block has the id, or when the block stops
    /// before the end of the number.
    #[allow(clippy::cast_possible_wrap)]
    fn itf8(&mut self, id: i32) -> (value: Option<i32>)
        ensures
            final(self).room == old(self).room,
            final(self).core == old(self).core,
    {
        let index = self.find(id)?;
        let (key, data, at) = self.external[index];
        if at > data.len() {
            return None;
        }
        let (value, length) = read_itf8(slice_subrange(data, at, data.len()))?;
        self.external.set(index, (key, data, at + length));
        Some(value as i32)
    }

    /// The bytes of the last external block with the content id, from its place to its next
    /// `stop` byte. The place then goes past the stop byte. Nothing when no block has the id, or
    /// when no byte after the place is `stop`.
    fn until(&mut self, id: i32, stop: u8) -> (part: Option<&'a [u8]>)
        ensures
            final(self).room == old(self).room,
            final(self).core == old(self).core,
            match part {
                Some(part) => spec_stopped(*old(self), *final(self), id, stop, part@),
                None => true,
            },
    {
        let index = self.find(id)?;
        let (key, data, at) = self.external[index];
        let end = stop_place(data, at, stop)?;
        let part = slice_subrange(data, at, end);
        self.external.set(index, (key, data, end + 1));
        proof {
            assert forall|place: int| 0 <= place < part@.len() implies part@[place] != stop by {
                assert(part@[place] == data@[at + place]);
            }
            assert(part@.push(stop) =~= data@.subrange(at as int, end + 1));
            assert(old(self).last(id, index as int));
            assert(self.took(*old(self), index as int, part@.push(stop)));
        }
        Some(part)
    }

    /// Takes memory of `size` bytes from the room. False when the room has less memory. Codes
    /// can have no bits, so a damaged count can give any number of values without data.
    pub(crate) fn claim(&mut self, size: usize) -> (claimed: bool)
        ensures
            claimed == (size <= old(self).room),
            claimed ==> final(self).room == old(self).room - size,
            !claimed ==> final(self).room == old(self).room,
            final(self).core == old(self).core,
            final(self).external == old(self).external,
    {
        if size > self.room {
            return false;
        }
        self.room -= size;
        true
    }
}

/// The place of the first `stop` byte at or after `at`. Nothing when no byte there is `stop`.
fn stop_place(data: &[u8], at: usize, stop: u8) -> (end: Option<usize>)
    ensures
        match end {
            Some(end) => at <= end < data@.len() <= usize::MAX && data@[end as int] == stop
                && forall|place: int| at <= place < end ==> #[trigger] data@[place] != stop,
            None => true,
        },
{
    let mut end = at;
    while end < data.len()
        invariant
            at <= end,
            forall|place: int| at <= place < end ==> #[trigger] data@[place] != stop,
        decreases data.len() - end,
    {
        if data[end] == stop {
            return Some(end);
        }
        end += 1;
    }
    None
}

/// The bytes of `value` come from the last external block with the content id in `before`. They
/// start at its place and end before its next `stop` byte. In `after`, the place of the block is
/// after that stop byte.
pub(crate) open spec fn spec_stopped<'a>(
    before: Streams<'a>,
    after: Streams<'a>,
    id: i32,
    stop: u8,
    value: Seq<u8>,
) -> bool {
    &&& forall|place: int| 0 <= place < value.len() ==> #[trigger] value[place] != stop
    &&& exists|index: int|
        #[trigger] before.last(id, index) && after.took(before, index, value.push(stop))
}

impl Number {
    /// The value of the next code. It is the number of a bit coding minus its offset. The bits of
    /// the number are a signed number, with wrapping arithmetic, as htslib gives it. Nothing for
    /// `Null`, or when the data stops before the code.
    #[allow(clippy::cast_possible_wrap)]
    fn int(&self, streams: &mut Streams) -> (value: Option<i32>)
        requires
            old(streams).valid(),
        ensures
            final(streams).valid(),
            final(streams).room == old(streams).room,
    {
        let (value, offset) = match self {
            Number::Null => return None,
            Number::External(id) => return streams.itf8(*id),
            Number::Huffman(huffman) => return huffman.decode(&mut streams.core),
            Number::Beta { offset, bits } => (streams.core.bits(*bits), *offset),
            Number::Gamma { offset } => (gamma(&mut streams.core), *offset),
            Number::Subexp { offset, k } => (subexp(&mut streams.core, *k), *offset),
        };
        let value = value?;
        Some((value as i32).wrapping_sub(offset))
    }

    /// The next byte. It is the next byte of an external block, or the low 8 bits of the value of
    /// the next code of a bit coding.
    fn byte(&self, streams: &mut Streams) -> (byte: Option<u8>)
        requires
            old(streams).valid(),
        ensures
            final(streams).valid(),
            final(streams).room == old(streams).room,
    {
        if let Number::External(id) = self {
            streams.byte(*id)
        } else {
            let value = self.int(streams)?;
            Some(value as u8)
        }
    }
}

impl Encoding {
    /// The value of the next code of a coding of numbers. Nothing for a coding of byte arrays.
    pub(crate) fn int(&self, streams: &mut Streams) -> (value: Option<i32>)
        requires
            old(streams).valid(),
        ensures
            final(streams).valid(),
            final(streams).room == old(streams).room,
    {
        match self {
            Encoding::Number(number) => number.int(streams),
            _ => None,
        }
    }

    /// The next byte of a coding of numbers. Nothing for a coding of byte arrays.
    pub(crate) fn byte(&self, streams: &mut Streams) -> (byte: Option<u8>)
        requires
            old(streams).valid(),
        ensures
            final(streams).valid(),
            final(streams).room == old(streams).room,
    {
        match self {
            Encoding::Number(number) => number.byte(streams),
            _ => None,
        }
    }

    /// The bytes of the next byte array. A `ByteArrayLen` array takes the memory of its length
    /// from the room first. Nothing for a coding of numbers, or for a length that is negative or
    /// more than the room. Also nothing when the data stops before the end of the array.
    pub(crate) fn bytes(&self, streams: &mut Streams) -> (bytes: Option<Vec<u8>>)
        requires
            old(streams).valid(),
        ensures
            final(streams).valid(),
            match bytes {
                Some(bytes) => match self {
                    Encoding::ByteArrayLen(..) => bytes.len() <= old(streams).room
                        && final(streams).room == old(streams).room - bytes.len(),
                    Encoding::ByteArrayStop(stop, id) => final(streams).room == old(streams).room
                        && spec_stopped(*old(streams), *final(streams), *id, *stop, bytes@),
                    Encoding::Number(..) => false,
                },
                None => true,
            },
    {
        match self {
            Encoding::ByteArrayLen(length, values) => {
                let length = length.int(streams)?;
                if length < 0 {
                    return None;
                }
                let length = length as usize;
                if !streams.claim(length) {
                    return None;
                }
                if let Number::External(id) = values {
                    let part = streams.take(*id, length)?;
                    return Some(slice_to_vec(part));
                }
                let mut bytes: Vec<u8> = Vec::new();
                while bytes.len() < length
                    invariant
                        streams.valid(),
                        length <= old(streams).room,
                        streams.room == old(streams).room - length,
                        bytes.len() <= length,
                    decreases length - bytes.len(),
                {
                    let byte = values.byte(streams)?;
                    bytes.push(byte);
                }
                Some(bytes)
            },
            Encoding::ByteArrayStop(stop, id) => {
                let part = streams.until(*id, *stop)?;
                Some(slice_to_vec(part))
            },
            Encoding::Number(_) => None,
        }
    }
}

} // verus!

impl Huffman {
    /// Canonical codes are in the order of bit length, then of symbol, and count up within each
    /// length.
    pub fn new(symbols: &[i32], lengths: &[u32]) -> Result<Self, Error> {
        if symbols.len() != lengths.len() || symbols.is_empty() {
            return Err(bad());
        }
        let mut pairs: Vec<(u32, i32)> = lengths
            .iter()
            .copied()
            .zip(symbols.iter().copied())
            .collect();
        pairs.sort_unstable();
        canonical(&pairs).ok_or_else(bad)
    }
}

fn count(bytes: &mut Bytes) -> Result<u32, Error> {
    u32::try_from(bytes.itf8()?).map_err(|_| bad())
}

/// The codec of an encoding and the bytes of its parameters.
fn part<'a>(bytes: &mut Bytes<'a>) -> Result<(i32, Bytes<'a>), Error> {
    let codec = bytes.itf8()?;
    let size = bytes.size()?;
    Ok((codec, Bytes::new(bytes.take(size)?)))
}

impl Number {
    /// The coding of the length or of the bytes of a byte array. A coding of byte arrays is an
    /// error here, because a damaged header can give arrays inside arrays to any level.
    fn read(bytes: &mut Bytes) -> Result<Self, Error> {
        let (codec, mut params) = part(bytes)?;
        Self::with(codec, &mut params)
    }

    /// The coding of numbers of a codec, with its parameters.
    fn with(codec: i32, params: &mut Bytes) -> Result<Self, Error> {
        Ok(match codec {
            0 => Self::Null,
            1 => Self::External(params.itf8()?),
            3 => {
                let symbols = (0..params.size()?)
                    .map(|_| params.itf8())
                    .collect::<Result<Vec<_>, _>>()?;
                let lengths = (0..params.size()?)
                    .map(|_| count(params))
                    .collect::<Result<Vec<_>, _>>()?;
                Self::Huffman(Huffman::new(&symbols, &lengths)?)
            }
            6 => Self::Beta {
                offset: params.itf8()?,
                bits: count(params)?,
            },
            7 => Self::Subexp {
                offset: params.itf8()?,
                k: count(params)?,
            },
            9 => Self::Gamma {
                offset: params.itf8()?,
            },
            _ => return Err(bad()),
        })
    }
}

impl Encoding {
    pub fn read(bytes: &mut Bytes) -> Result<Self, Error> {
        let (codec, mut params) = part(bytes)?;
        Ok(match codec {
            4 => {
                let length = Number::read(&mut params)?;
                let values = Number::read(&mut params)?;
                Self::ByteArrayLen(length, values)
            }
            5 => Self::ByteArrayStop(params.byte()?, params.itf8()?),
            _ => Self::Number(Number::with(codec, &mut params)?),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::super::bits::{Bits, Bytes};
    use super::{Encoding, Huffman, Number, Streams};

    fn streams<'a>(core: &'a [u8], external: &[(i32, &'a [u8])]) -> Streams<'a> {
        Streams {
            core: Bits::new(core),
            external: external.iter().map(|(id, data)| (*id, *data, 0)).collect(),
            room: 1 << 10,
        }
    }

    fn encoding(codec: u8, params: &[u8]) -> Encoding {
        let mut bytes = vec![codec, params.len() as u8];
        bytes.extend(params);
        Encoding::read(&mut Bytes::new(&bytes)).unwrap()
    }

    /// A coding with one value, which has a code of no bits.
    fn single(value: i32) -> Number {
        Number::Huffman(Huffman::new(&[value], &[0]).unwrap())
    }

    #[test]
    fn canonical_huffman_codes_count_up_by_length() {
        // Symbols 7 (1 bit), 3 and 5 (2 bits each) get the codes 0, 10 and 11.
        let huffman = Huffman::new(&[5, 7, 3], &[2, 1, 2]).unwrap();
        let mut both = streams(&[0b0101_1000], &[]);
        let decode = Number::Huffman(huffman);
        let values: Vec<i32> = (0..4).map(|_| decode.int(&mut both).unwrap()).collect();
        assert_eq!(values, [7, 3, 5, 7]);
        let one = single(42);
        let mut nothing = streams(&[], &[]);
        assert_eq!(one.int(&mut nothing).unwrap(), 42);
        assert_eq!(one.int(&mut nothing).unwrap(), 42);
    }

    /// The decoder checks the bit lengths of the codes, also of codes that `canonical` does not
    /// make. A code with fewer bits than the code before it, or with more than 31 bits, gives
    /// nothing. A code of 33 bits does not fit 32 bits.
    #[test]
    fn codes_out_of_order_give_nothing() {
        let shorter = Number::Huffman(Huffman {
            codes: vec![(1, 1, 5), (0, 0, 7)],
        });
        assert_eq!(shorter.int(&mut streams(&[0], &[])), None);
        assert_eq!(shorter.int(&mut streams(&[0x80], &[])), Some(5));
        let long = Number::Huffman(Huffman {
            codes: vec![(33, 0, 9)],
        });
        assert_eq!(long.int(&mut streams(&[0xFF; 5], &[])), None);
    }

    #[test]
    fn encodings_read_their_parameters() {
        let number = Encoding::Number;
        assert_eq!(encoding(1, &[0x05]), number(Number::External(5)));
        assert_eq!(
            encoding(6, &[0x02, 0x04]),
            number(Number::Beta { offset: 2, bits: 4 })
        );
        assert_eq!(encoding(9, &[0x01]), number(Number::Gamma { offset: 1 }));
        assert_eq!(
            encoding(7, &[0x00, 0x02]),
            number(Number::Subexp { offset: 0, k: 2 })
        );
        assert_eq!(encoding(5, &[0x09, 0x03]), Encoding::ByteArrayStop(9, 3));
        assert_eq!(
            encoding(4, &[1, 1, 0x02, 1, 1, 0x03]),
            Encoding::ByteArrayLen(Number::External(2), Number::External(3))
        );
        assert_eq!(
            encoding(3, &[0x02, 0x41, 0x42, 0x02, 0x01, 0x01]),
            number(Number::Huffman(
                Huffman::new(&[0x41, 0x42], &[1, 1]).unwrap()
            ))
        );
        assert_eq!(encoding(0, &[]), number(Number::Null));
        let mut bytes = Bytes::new(&[2, 0]);
        assert!(Encoding::read(&mut bytes).is_err());
    }

    #[test]
    fn bit_encodings_subtract_their_offset() {
        // With Beta, 4 bits and offset 2, 1010 gives 10 - 2 = 8. With Gamma and offset 1, 00101
        // gives 5 - 1 = 4. With `Subexp` and k 1, 0 then 1 bit (1) gives 1, and 110 then 2 bits
        // (01) give 4 | 1 = 5.
        let mut core = streams(&[0b1010_0010, 0b1011_1001], &[]);
        let beta = Number::Beta { offset: 2, bits: 4 };
        let gamma = Number::Gamma { offset: 1 };
        let subexp = Number::Subexp { offset: 0, k: 1 };
        assert_eq!(beta.int(&mut core).unwrap(), 8);
        assert_eq!(gamma.int(&mut core).unwrap(), 4);
        assert_eq!(subexp.int(&mut core).unwrap(), 1);
        assert_eq!(subexp.int(&mut core).unwrap(), 5);
    }

    /// Codes of 32 bits or more, as a damaged header can give, are errors and cause no overflow.
    #[test]
    fn wide_bit_encodings_are_errors() {
        let data = [0b1000_0000, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF];
        let mut core = streams(&data, &[]);
        let subexp = Number::Subexp { offset: 0, k: 40 };
        assert!(subexp.int(&mut core).is_none());
        let mut core = streams(&data, &[]);
        let huge = Number::Subexp {
            offset: 0,
            k: u32::MAX,
        };
        assert!(huge.int(&mut core).is_none());
        let mut core = streams(&data, &[]);
        let beta = Number::Beta {
            offset: 0,
            bits: 40,
        };
        assert!(beta.int(&mut core).is_none());
    }

    /// Gamma and `Subexp` codes with 31 zeros or ones are the longest, and 32 are errors.
    #[test]
    fn gamma_and_subexp_codes_stop_at_31_bits() {
        // 31 zeros, the 1 bit and 31 ones give 2^31 plus 2^31 - 1, or -1 as a signed number.
        let gamma = Number::Gamma { offset: 0 };
        let mut core = streams(&[0, 0, 0, 0x01, 0xFF, 0xFF, 0xFF, 0xFE], &[]);
        assert_eq!(gamma.int(&mut core).unwrap(), -1);
        let mut core = streams(&[0, 0, 0, 0, 0x80], &[]);
        assert!(gamma.int(&mut core).is_none());
        // 31 ones, the 0 bit and 31 zeros give 2^31 with k = 1, the lowest signed number.
        let subexp = Number::Subexp { offset: 0, k: 1 };
        let mut core = streams(&[0xFF, 0xFF, 0xFF, 0xFE, 0, 0, 0, 0], &[]);
        assert_eq!(subexp.int(&mut core).unwrap(), i32::MIN);
        let mut core = streams(&[0xFF, 0xFF, 0xFF, 0xFF, 0], &[]);
        assert!(subexp.int(&mut core).is_none());
    }

    #[test]
    fn external_values_and_byte_arrays_come_from_their_blocks() {
        let mut both = streams(
            &[],
            &[(1, &[0x81, 0x00, 7]), (2, b"ACGT\0TT\0"), (3, b"xyz")],
        );
        let external = Number::External(1);
        assert_eq!(external.int(&mut both).unwrap(), 256);
        assert_eq!(external.byte(&mut both).unwrap(), 7);
        let stop = Encoding::ByteArrayStop(0, 2);
        assert_eq!(stop.bytes(&mut both).unwrap(), b"ACGT");
        assert_eq!(stop.bytes(&mut both).unwrap(), b"TT");
        assert!(stop.bytes(&mut both).is_none());
        let mut lengths = streams(&[], &[(4, &[3, 1]), (3, b"xyz")]);
        let array = Encoding::ByteArrayLen(Number::External(4), Number::External(3));
        assert_eq!(array.bytes(&mut lengths).unwrap(), b"xyz");
        assert!(array.bytes(&mut lengths).is_none());
        assert!(Number::External(9).int(&mut lengths).is_none());
    }

    /// A damaged slice can have two external blocks with one content id. The values then come
    /// from the last of them, as a map from the ids to the blocks gives them.
    #[test]
    fn values_come_from_the_last_block_with_their_id() {
        let mut both = streams(&[], &[(1, &[5]), (2, &[6]), (1, &[7, 8])]);
        let external = Number::External(1);
        assert_eq!(external.byte(&mut both), Some(7));
        assert_eq!(external.byte(&mut both), Some(8));
        assert_eq!(external.byte(&mut both), None);
        assert_eq!(Number::External(2).byte(&mut both), Some(6));
    }

    /// Codes of no bits take no byte of the file, so a damaged length can give any number of
    /// values. The room of the slice stops them.
    #[test]
    fn byte_arrays_stop_at_the_room_of_the_slice() {
        let array = |length: i32| Encoding::ByteArrayLen(single(length), single(i32::from(b'A')));
        let mut both = streams(&[], &[]);
        both.room = 10;
        assert_eq!(array(6).bytes(&mut both).unwrap(), b"AAAAAA");
        assert!(array(5).bytes(&mut both).is_none());
        assert!(array(-1).bytes(&mut both).is_none());
        assert_eq!(array(4).bytes(&mut both).unwrap(), b"AAAA");
        assert!(array(i32::MAX).bytes(&mut both).is_none());
    }

    /// The lengths and the values of a byte array are numbers. A damaged header can give arrays
    /// inside arrays to so many levels that a reader of them has no stack left.
    #[test]
    fn byte_arrays_inside_byte_arrays_are_errors() {
        let nested = |levels: usize| {
            let mut bytes = vec![1, 1, 2];
            for _ in 0..levels {
                let size = bytes.len() + 3;
                let mut outer = vec![4, 0xC0 | (size >> 16) as u8, (size >> 8) as u8, size as u8];
                outer.append(&mut bytes);
                outer.extend([1, 1, 3]);
                bytes = outer;
            }
            bytes
        };
        assert!(Encoding::read(&mut Bytes::new(&nested(1))).is_ok());
        assert!(Encoding::read(&mut Bytes::new(&nested(2))).is_err());
        assert!(Encoding::read(&mut Bytes::new(&nested(20_000))).is_err());
        // An array with a stop byte (codec 5) as the length of an array (codec 4).
        let stop = [4, 7, 5, 2, 0, 1, 1, 1, 3];
        assert!(Encoding::read(&mut Bytes::new(&stop)).is_err());
    }
}
