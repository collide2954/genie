//! A file in memory that keeps the places of the bytes that somebody reads.

use std::io::{self, Cursor, Read, Seek, SeekFrom};

pub struct Traced {
    file: Cursor<Vec<u8>>,
    /// Each part that somebody read, from its first byte to the byte after its last one.
    pub taken: Vec<(u64, u64)>,
}

impl Traced {
    /// A file with the bytes of a file of the test data.
    pub fn open(name: &str) -> Self {
        let folder = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        Self {
            file: Cursor::new(std::fs::read(folder.join(name)).unwrap()),
            taken: Vec::new(),
        }
    }

    /// The parts that somebody read of bytes outside all of the given parts.
    pub fn outside(&self, parts: &[(u64, u64)]) -> Vec<(u64, u64)> {
        let mut parts = parts.to_vec();
        parts.sort_unstable();
        let covered = |&(start, end): &(u64, u64)| {
            let mut at = start;
            for &(first, last) in &parts {
                if first <= at {
                    at = at.max(last);
                }
            }
            at >= end
        };
        self.taken
            .iter()
            .filter(|part| !covered(part))
            .copied()
            .collect()
    }
}

impl Read for Traced {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        let start = self.file.position();
        let count = self.file.read(buffer)?;
        if count > 0 {
            self.taken.push((start, start + count as u64));
        }
        Ok(count)
    }
}

impl Seek for Traced {
    fn seek(&mut self, to: SeekFrom) -> io::Result<u64> {
        self.file.seek(to)
    }
}
