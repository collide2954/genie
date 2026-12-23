pub mod alleles;
pub mod annotations;
pub mod bai;
pub mod bam;
pub mod bbi;
pub mod bcf;
pub mod bed;
pub mod bedgraph;
pub mod bedmethyl;
pub mod bedpe;
pub mod bgzf;
mod binning;
pub mod blat;
#[cfg(feature = "net-budget")]
pub mod budget;
pub mod called;
pub mod chain;
pub mod columns;
pub mod contacts;
pub mod contigs;
#[cfg(feature = "net")]
pub mod cool;
pub mod counts;
pub mod cram;
pub mod crc;
pub mod cytoband;
pub mod data_url;
pub mod domains;
#[cfg(feature = "net")]
pub mod ensembl;
mod error;
pub mod fai;
pub mod fasta;
pub mod features;
pub mod fields;
pub mod fragments;
pub mod genark;
pub mod genbank;
pub mod genepred;
pub mod genotypes;
pub mod gfa;
pub mod gff;
#[cfg(feature = "net")]
pub mod gnomad;
#[cfg(feature = "net")]
pub mod gtex;
pub mod gtf;
pub mod gwas;
pub mod gzi;
pub mod gzip;
pub mod hdf5;
pub mod hic;
#[cfg(feature = "net")]
pub mod htsget;
#[cfg(feature = "net")]
pub mod http;
pub mod hub;
pub mod icon;
pub mod ini;
pub mod json;
pub mod junctions;
mod leb128;
pub mod maf;
pub mod md5;
pub mod motifs;
#[cfg(feature = "net")]
mod pace;
pub mod paf;
#[cfg(feature = "net")]
pub mod pharmvar;
pub mod png;
pub mod psl;
#[cfg(feature = "net")]
pub mod remote;
pub mod samples;
pub mod seg;
mod sidecar;
pub mod signals;
pub mod sort;
pub mod structure;
pub mod sv;
pub mod tabix;
pub mod table;
mod text;
pub mod twobit;
pub mod url;
pub mod vcf;

pub use error::{Error, Reason};

#[cfg(test)]
#[cfg(feature = "net")]
#[path = "../tests/support/server.rs"]
mod server;
#[cfg(test)]
#[path = "../tests/support/traced.rs"]
mod traced;
