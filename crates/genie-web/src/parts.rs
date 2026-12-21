//! The parts of a file on a web server that a page has. A reader of the file stops at a part that
//! the page does not have. The parts then tell which bytes to ask the server for. They come in
//! whole blocks, as in the app.

use std::cell::Cell;
use std::collections::{BTreeMap, BTreeSet};
use std::io::{self, ErrorKind, Read, Seek, SeekFrom};

use genie_formats::Error;

/// The bytes of a block.
pub const BLOCK: u64 = 64 << 10;
/// The most blocks that one request asks for.
const RUN: u64 = 16;
/// The most blocks that a reader that goes on gets at once.
const AHEAD: u64 = 128;
/// The most blocks that a page keeps of a file when it starts another read.
const KEPT: usize = 1024;

/// A part of a file, from its first byte to the byte after its last one.
pub type Part = (u64, u64);

#[derive(Debug, Default)]
pub struct Parts {
    /// The blocks that the page has, by their numbers in the file.
    blocks: BTreeMap<u64, Vec<u8>>,
    /// The size of the file, when an answer told it.
    size: Option<u64>,
    /// The numbers of the blocks that the current read asked for.
    needed: BTreeSet<u64>,
    /// The numbers of the blocks in requests that have no answer yet.
    open: BTreeSet<u64>,
    /// The number of the block after the last blocks that a reader missed.
    next: u64,
    /// The number of these blocks. A reader that goes on there gets twice as many.
    run: u64,
}

impl Parts {
    /// Starts another read of the file. A page that has many blocks of the file drops them first.
    pub fn start(&mut self) {
        self.needed.clear();
        if self.blocks.len() > KEPT {
            self.blocks.clear();
        }
    }

    /// True when the page has all the blocks that the current read asked for.
    pub fn ready(&self) -> bool {
        self.needed.iter().all(|&block| self.has(block))
    }

    fn has(&self, block: u64) -> bool {
        self.blocks.contains_key(&block) || self.size.is_some_and(|size| block * BLOCK >= size)
    }

    /// Asks for a part of the file. True when the page has it.
    pub fn need(&mut self, part: Part) -> bool {
        let mut here = true;
        for block in blocks(part) {
            self.needed.insert(block);
            here &= self.has(block);
        }
        here
    }

    /// Reads the file with a function. It gives nothing when the function reads a part that the
    /// page does not have. The current read then needs that part. A read that needs more than a
    /// page keeps is a fault, because a damaged file can ask for its data without an end.
    pub fn read<T>(
        &mut self,
        read: impl FnOnce(&mut Reader<'_>) -> Result<T, Error>,
    ) -> Option<Result<T, Error>> {
        let missed = Cell::new(None);
        let found = read(&mut Reader {
            parts: self,
            at: 0,
            missed: &missed,
        });
        let Some(block) = missed.get() else {
            return Some(found);
        };
        self.run = if block == self.next {
            (self.run * 2).clamp(1, AHEAD)
        } else {
            1
        };
        self.next = block + self.run;
        self.needed.extend(block..self.next);
        self.full().then(|| {
            let words = "The file needs more data than a page can hold.";
            Err(Error::Io(io::Error::other(words)))
        })
    }

    /// True when the current read needs more blocks than a page keeps.
    pub fn full(&self) -> bool {
        self.needed.len() > KEPT
    }

    /// The parts to ask the server for now. They hold the blocks that the current read needs and
    /// that no request asked for. Blocks with at most one other block between them come together.
    pub fn requests(&mut self) -> Vec<Part> {
        let mut found: Vec<(u64, u64)> = Vec::new();
        for &block in &self.needed {
            if self.has(block) || self.open.contains(&block) {
                continue;
            }
            match found.last_mut() {
                Some((first, end)) if block <= *end + 1 && block < *first + RUN => *end = block + 1,
                _ => found.push((block, block + 1)),
            }
        }
        for &(first, end) in &found {
            self.open.extend(first..end);
        }
        found
            .into_iter()
            .map(|(first, end)| (first * BLOCK, end * BLOCK))
            .collect()
    }

    /// Keeps the answer to the request for a part. An answer that is shorter than the part tells
    /// that the file ends there.
    pub fn give(&mut self, (start, end): Part, bytes: &[u8]) {
        self.close((start, end));
        let last = end.min(start + bytes.len() as u64);
        if last < end {
            self.size = Some(self.size.map_or(last, |size| size.min(last)));
        }
        let last = self.size.map_or(last, |size| size.min(last));
        let bytes = &bytes[..last.saturating_sub(start) as usize];
        for (block, bytes) in (start / BLOCK..).zip(bytes.chunks(BLOCK as usize)) {
            self.blocks.insert(block, bytes.to_vec());
        }
    }

    /// Keeps all the bytes of the file, from a server that does not send parts.
    pub fn give_whole(&mut self, bytes: &[u8]) {
        self.size = Some(bytes.len() as u64);
        self.open.clear();
        self.blocks = (0..)
            .zip(bytes.chunks(BLOCK as usize).map(<[u8]>::to_vec))
            .collect();
    }

    /// Ends a request that failed. True when the current read needs a block of its part.
    pub fn fail(&mut self, part: Part) -> bool {
        self.close(part);
        self.needs(part)
    }

    /// True when the current read needs a block of a part that the page does not have.
    pub fn needs(&self, part: Part) -> bool {
        blocks(part).any(|block| self.needed.contains(&block) && !self.has(block))
    }

    /// Ends a request that has no answer.
    pub fn close(&mut self, part: Part) {
        for block in blocks(part) {
            self.open.remove(&block);
        }
    }
}

/// The numbers of the blocks that hold a part of a file.
fn blocks((start, end): Part) -> std::ops::Range<u64> {
    start / BLOCK..end.div_ceil(BLOCK)
}

/// Reads a file from the parts that the page has. A read of another part fails, and it names the
/// block that the page does not have.
pub struct Reader<'a> {
    parts: &'a Parts,
    at: u64,
    missed: &'a Cell<Option<u64>>,
}

impl Read for Reader<'_> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        if buffer.is_empty() || self.parts.size.is_some_and(|size| self.at >= size) {
            return Ok(0);
        }
        let index = self.at / BLOCK;
        let Some(block) = self.parts.blocks.get(&index) else {
            self.missed.set(Some(index));
            return Err(io::Error::from(ErrorKind::WouldBlock));
        };
        let rest = &block[block.len().min((self.at - index * BLOCK) as usize)..];
        let count = rest.len().min(buffer.len());
        buffer[..count].copy_from_slice(&rest[..count]);
        self.at += count as u64;
        Ok(count)
    }
}

impl Seek for Reader<'_> {
    fn seek(&mut self, to: SeekFrom) -> io::Result<u64> {
        let at = match to {
            SeekFrom::Start(at) => Some(at),
            SeekFrom::Current(by) => self.at.checked_add_signed(by),
            SeekFrom::End(by) => self.parts.size.and_then(|size| size.checked_add_signed(by)),
        };
        self.at = at.ok_or_else(|| io::Error::from(ErrorKind::InvalidInput))?;
        Ok(self.at)
    }
}

#[cfg(test)]
mod tests {
    use std::io::{Read, Seek, SeekFrom};

    use genie_formats::Error;

    use super::{BLOCK, KEPT, Part, Parts, Reader};

    /// A file of a number of blocks and some more bytes.
    fn file(blocks: u64, more: usize) -> Vec<u8> {
        (0..=250_u8)
            .cycle()
            .take((blocks * BLOCK) as usize + more)
            .collect()
    }

    /// The bytes of a part of a file, as a server sends them.
    fn sent(file: &[u8], (start, end): Part) -> &[u8] {
        &file[(start as usize).min(file.len())..(end as usize).min(file.len())]
    }

    fn all(reader: &mut Reader<'_>) -> Result<Vec<u8>, Error> {
        let mut bytes = Vec::new();
        reader.read_to_end(&mut bytes)?;
        Ok(bytes)
    }

    fn some(from: u64, count: usize) -> impl Fn(&mut Reader<'_>) -> Result<Vec<u8>, Error> {
        move |reader| {
            let mut bytes = vec![0; count];
            reader.seek(SeekFrom::Start(from))?;
            reader.read_exact(&mut bytes)?;
            Ok(bytes)
        }
    }

    /// Reads a file with a function and answers its requests until the function is done. It gives
    /// what the function read and the requests in blocks.
    fn settle<T>(
        parts: &mut Parts,
        file: &[u8],
        read: impl Fn(&mut Reader<'_>) -> Result<T, Error>,
    ) -> (T, Vec<Part>) {
        let mut asked = Vec::new();
        parts.start();
        loop {
            if let Some(found) = parts.read(&read) {
                return (found.unwrap(), asked);
            }
            for part in parts.requests() {
                assert_eq!((part.0 % BLOCK, part.1 % BLOCK), (0, 0));
                asked.push((part.0 / BLOCK, part.1 / BLOCK));
                parts.give(part, sent(file, part));
            }
            assert!(parts.ready());
        }
    }

    /// A reader that goes on gets twice as many blocks each time. A request asks for at most 16 of
    /// them. An answer that is too short tells where the file ends.
    #[test]
    fn a_reader_that_goes_on_gets_more_blocks_at_once() {
        let file = file(40, 100);
        let mut parts = Parts::default();
        let (bytes, asked) = settle(&mut parts, &file, all);
        assert_eq!(bytes, file);
        let first = [(0, 1), (1, 3), (3, 7), (7, 15), (15, 31)];
        assert_eq!(asked, [&first[..], &[(31, 47), (47, 63)]].concat());
        // The page has the whole file now, so another read asks for nothing.
        assert_eq!(settle(&mut parts, &file, all), (file, Vec::new()));
    }

    /// A file that ends at the end of a block tells its end with an empty answer.
    #[test]
    fn a_file_can_end_with_a_block() {
        let file = file(1, 0);
        let mut parts = Parts::default();
        let (bytes, asked) = settle(&mut parts, &file, all);
        assert_eq!(bytes, file);
        assert_eq!(asked, [(0, 1), (1, 3)]);
    }

    #[test]
    fn a_reader_gets_only_the_blocks_that_it_reads() {
        let file = file(100, 0);
        let mut parts = Parts::default();
        let from = 50 * BLOCK - 10;
        let (bytes, asked) = settle(&mut parts, &file, some(from, 20));
        assert_eq!(bytes, file[from as usize..][..20]);
        assert_eq!(asked, [(49, 50), (50, 52)]);
        assert_eq!(settle(&mut parts, &file, some(from, 20)).1, []);
        assert_eq!(settle(&mut parts, &file, some(0, 5)).1, [(0, 1)]);
    }

    /// Parts that are near each other come in one request of at most 16 blocks.
    #[test]
    fn parts_that_are_near_each_other_come_together() {
        let mut parts = Parts::default();
        assert!(!parts.need((10, 20)));
        assert!(!parts.need((2 * BLOCK, 2 * BLOCK + 1)));
        assert!(!parts.need((5 * BLOCK - 1, 5 * BLOCK + 1)));
        assert!(!parts.need((100 * BLOCK, 120 * BLOCK)));
        let blocks = |parts: Vec<Part>| -> Vec<Part> {
            let all = parts.into_iter();
            all.map(|(start, end)| (start / BLOCK, end / BLOCK))
                .collect()
        };
        let asked = blocks(parts.requests());
        assert_eq!(asked, [(0, 6), (100, 116), (116, 120)]);
        // The page asked for these blocks, so it does not ask again.
        assert_eq!(parts.requests(), []);
        assert!(!parts.ready());
        // A read of another place needs one block of a request without an answer, and a new one.
        parts.start();
        assert!(!parts.need((3 * BLOCK, 3 * BLOCK + 1)));
        assert!(!parts.need((7 * BLOCK, 7 * BLOCK + 1)));
        assert_eq!(blocks(parts.requests()), [(7, 8)]);
        let file = file(130, 0);
        for part in [(0, 6 * BLOCK), (7 * BLOCK, 8 * BLOCK)] {
            assert!(!parts.ready());
            parts.give(part, sent(&file, part));
        }
        assert!(parts.ready());
        assert!(parts.need((BLOCK, 5 * BLOCK)));
    }

    /// The first end of a file counts, also when the file grows on the server later. Bytes after
    /// the end of the part do not count.
    #[test]
    fn answers_with_more_bytes_are_cut() {
        let file = file(3, 10);
        let mut parts = Parts::default();
        parts.give((0, BLOCK), &file);
        assert_eq!((parts.blocks.len(), parts.size), (1, None));
        parts.give((3 * BLOCK, 4 * BLOCK), &file[(3 * BLOCK) as usize..]);
        let size = Some(file.len() as u64);
        assert_eq!((parts.blocks.len(), parts.size), (2, size));
        parts.give((3 * BLOCK, 4 * BLOCK), &file[..20]);
        assert_eq!((parts.blocks[&3].len(), parts.size), (10, size));
        // An empty answer is for a part after the end.
        parts.give((9 * BLOCK, 10 * BLOCK), &[]);
        assert_eq!((parts.blocks.len(), parts.size), (2, size));
        assert!(parts.need((9 * BLOCK, 10 * BLOCK)));
    }

    /// Some servers send the whole file in place of a part.
    #[test]
    fn a_whole_file_answers_every_request() {
        let file = file(2, 7);
        let mut parts = Parts::default();
        assert!(!parts.need((0, 10)) && !parts.need((2 * BLOCK, 3 * BLOCK)));
        assert_eq!(parts.requests().len(), 1);
        parts.give_whole(&file);
        assert!(parts.ready());
        assert_eq!(parts.read(all).unwrap().unwrap(), file);
        let mut parts = Parts::default();
        parts.give_whole(&[]);
        assert_eq!(parts.read(all).unwrap().unwrap(), []);
    }

    /// A request that fails counts only when the current read needs its part. The next read can ask
    /// for it again.
    #[test]
    fn failed_requests_matter_to_the_read_that_needs_them() {
        let mut parts = Parts::default();
        parts.need((0, 1));
        let first = parts.requests()[0];
        parts.start();
        parts.need((9 * BLOCK, 9 * BLOCK + 1));
        let other = parts.requests()[0];
        assert!(!parts.fail(first));
        assert!(parts.fail(other));
        assert_eq!(parts.requests(), [other]);
    }

    /// The parts of a file do not fill the memory of the page.
    #[test]
    fn many_blocks_go_before_another_read() {
        let mut parts = Parts::default();
        let block = vec![0; BLOCK as usize];
        for at in 0..=KEPT as u64 {
            parts.give((at * BLOCK, (at + 1) * BLOCK), &block);
        }
        assert_eq!(parts.blocks.len(), KEPT + 1);
        parts.start();
        assert_eq!(parts.blocks.len(), 0);
        // A read that needs more than that is a fault.
        parts.need((0, KEPT as u64 * BLOCK));
        let error = parts.read(|_| Ok(())).map(|found| found.is_ok());
        assert_eq!(error, Some(true));
        parts.start();
        parts.need((BLOCK, (KEPT as u64 + 1) * BLOCK));
        let error = parts.read(some(0, 1)).unwrap().unwrap_err();
        assert_eq!(
            error.to_string(),
            "The file needs more data than a page can hold."
        );
    }
}
