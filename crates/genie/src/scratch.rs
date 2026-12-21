use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;
use std::sync::Arc;

use genie_core::alignment::{Alignment, Op, Tags};
use genie_formats::fai::FaiRecord;
use genie_formats::{bai, bam, bgzf};

use crate::reference::Reference;

pub struct Scratch(PathBuf);

impl Scratch {
    pub fn new(name: &str) -> Self {
        let path = std::env::temp_dir().join(format!("genie-app-{}-{name}", std::process::id()));
        let _ = fs::remove_dir_all(&path);
        fs::create_dir_all(&path).unwrap();
        Self(path)
    }

    pub fn file(&self, name: &str, content: impl AsRef<[u8]>) -> PathBuf {
        let path = self.0.join(name);
        fs::write(&path, content).unwrap();
        path
    }

    /// A reference with the names and the bases of these contigs, from a FASTA file with one line
    /// for each contig.
    pub fn reference(&self, contigs: &[(&str, &str)]) -> Arc<Reference> {
        let (mut text, mut records) = (String::new(), Vec::new());
        for (name, bases) in contigs {
            writeln!(text, ">{name}").unwrap();
            let length = bases.len() as u64;
            records.push(FaiRecord {
                name: (*name).to_owned(),
                length,
                offset: text.len() as u64,
                line_bases: length,
                line_width: length + 1,
            });
            writeln!(text, "{bases}").unwrap();
        }
        Arc::new(Reference::fasta(self.file("ref.fa", text), records).unwrap())
    }

    /// A BAM file with reads on one contig, in the order of their starts, and its index beside it.
    pub fn bam(&self, name: &str, (contig, length): (&str, u64), reads: &[Alignment]) -> PathBuf {
        let mut plain = Vec::new();
        let header = format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:{contig}\tLN:{length}\n");
        bam::write_header(&mut plain, &header, &[(contig.to_owned(), length)]).unwrap();
        for alignment in reads {
            let record = bam::encode(Some(0), alignment, b"").unwrap();
            bam::write_record(&mut plain, &record).unwrap();
        }
        let mut writer = bgzf::Writer::new(Vec::new());
        std::io::Write::write_all(&mut writer, &plain).unwrap();
        let bytes = writer.finish().unwrap();
        self.file(&format!("{name}.bai"), bai::build(&bytes[..]).unwrap());
        self.file(name, bytes)
    }
}

/// A read with the bases of a reference of ACGT repeats from its start, and good qualities.
pub fn read(name: &str, start: u64, length: u32, flags: u16) -> Alignment {
    let bases: Vec<u8> = (start..start + u64::from(length))
        .map(|place| b"ACGT"[(place % 4) as usize])
        .collect();
    Alignment {
        name: name.to_owned(),
        start,
        flags,
        mapq: 60,
        cigar: vec![(Op::Match, length)],
        qualities: vec![30; bases.len()],
        bases,
        mate: None,
        tags: Tags::default(),
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
