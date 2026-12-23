use std::io::{self, BufReader, Cursor};

use genie_core::Region;
use genie_core::alignment::{Alignment, DUPLICATE, Filter, QC_FAIL, SECONDARY, SUPPLEMENTARY};
use genie_core::haplotag::{self, Pairs, Phased, Votes};
use genie_core::pileup::{Coverage, Sampler};
use genie_formats::bgzf::{self, Bgzf};
use genie_formats::cram::{Cram, crai};
use genie_formats::fields::{self, Rule};
use genie_formats::{bai, bam, counts, htsget};

use super::{Gather, Loaded, Options, Scope};
use crate::location::Location;

const MARGIN: u64 = 1_000;

/// A cut of the reads of a region for the web viewer.
#[derive(Debug)]
pub struct Cut {
    /// A BAM file with the reads that the web viewer shows, compressed with BGZF.
    pub bam: Vec<u8>,
    /// The depth of all the reads and the windows where the cut left reads out, as
    /// `counts::write` writes them.
    pub counts: Vec<u8>,
}

/// How a read file finds the reads of a region. It is a BAM file with its BAI or CSI index, a CRAM
/// file with its CRAI index, or an ID on an `htsget` server.
#[derive(Debug)]
pub enum Reads {
    Bam(bai::Index),
    Cram(Box<Cram>, crai::Index),
    /// The reads of an `htsget` server, which finds the reads of a region.
    Htsget(htsget::Source),
}

#[derive(Debug)]
pub struct ReadFile {
    pub index: Reads,
    pub contigs: Vec<String>,
    /// The samples of the read groups of the file (SM of @RG).
    pub samples: Vec<String>,
}

/// The flags that hide reads, which are the default ones less the kinds that the options show.
fn flags(options: Options) -> Filter {
    let mut filter = Filter::default();
    for (shown, flag) in [
        (options.duplicates, DUPLICATE),
        (options.kinds.secondary, SECONDARY),
        (options.kinds.failed, QC_FAIL),
    ] {
        if shown {
            filter = filter.showing(flag);
        }
    }
    if options.kinds.supplementary {
        filter
    } else {
        filter.hiding(SUPPLEMENTARY)
    }
}

fn first_opening(candidates: Vec<Location>) -> Option<crate::location::Reader> {
    candidates
        .into_iter()
        .find_map(|candidate| candidate.open().ok())
}

impl ReadFile {
    pub const SPAN: u64 = genie_render::alignments::WIDEST;

    pub fn open(location: &Location, name: &str, index: Option<&Location>) -> Result<Self, String> {
        if super::is_cram(name) {
            Self::open_cram(location, name, index)
        } else {
            Self::open_bam(location, name, index)
        }
    }

    pub fn is_cram(&self) -> bool {
        matches!(self.index, Reads::Cram(..))
    }

    /// Opens the reads of an `htsget` server, from the header that the server gives.
    pub(super) fn open_htsget(source: htsget::Source) -> Result<Self, String> {
        let bytes = source.header().map_err(|error| error.to_string())?;
        let header = bam::header(&mut Bgzf::new(Cursor::new(bytes)))
            .map_err(|error| format!("The header of the reads is not valid. {error}"))?;
        let contigs = header.references.into_iter().map(|(contig, _)| contig);
        Ok(Self {
            contigs: contigs.collect(),
            samples: header.samples,
            index: Reads::Htsget(source),
        })
    }

    pub(super) fn open_bam(
        location: &Location,
        name: &str,
        index: Option<&Location>,
    ) -> Result<Self, String> {
        let candidates = match index {
            Some(index) => vec![index.clone()],
            None => vec![
                location.with_suffix(".bai"),
                location.with_extension("bai"),
                location.with_suffix(".csi"),
            ],
        };
        let file = first_opening(candidates).ok_or_else(|| {
            format!("There is no index {name}.bai. Index the file with samtools index.")
        })?;
        let index = bai::Index::read(file)
            .map_err(|error| format!("The index {name}.bai is not valid. {error}"))?;
        let header =
            bam::header(&mut Bgzf::new(location.open()?)).map_err(|error| error.to_string())?;
        let contigs = header
            .references
            .into_iter()
            .map(|(contig, _)| contig)
            .collect();
        Ok(Self {
            index: Reads::Bam(index),
            contigs,
            samples: header.samples,
        })
    }

    pub(super) fn open_cram(
        location: &Location,
        name: &str,
        index: Option<&Location>,
    ) -> Result<Self, String> {
        let candidates = match index {
            Some(index) => vec![index.clone()],
            None => vec![
                location.with_suffix(".crai"),
                location.with_extension("crai"),
            ],
        };
        let file = first_opening(candidates).ok_or_else(|| {
            format!("There is no index {name}.crai. Index the file with samtools index.")
        })?;
        let index = crai::Index::read(file)
            .map_err(|error| format!("The index {name}.crai is not valid. {error}"))?;
        let cram =
            Cram::read(&mut BufReader::new(location.open()?)).map_err(|error| error.to_string())?;
        let contigs = cram
            .references
            .iter()
            .map(|(contig, _)| contig.clone())
            .collect();
        let samples = cram.samples.clone();
        Ok(Self {
            index: Reads::Cram(Box::new(cram), index),
            contigs,
            samples,
        })
    }

    /// The reads of a region that pass the options and the rules of the scope. A read without
    /// an HP tag gets the haplotype of the phased SNVs of the scope that it covers. The haplotype
    /// has the number that the HP tags of the other reads give it.
    pub fn load(
        &self,
        location: &Location,
        contig: &str,
        region: Region,
        (options, scope): (Options, Scope<'_>),
        mut reference: impl FnMut(Region) -> Result<Vec<u8>, String>,
    ) -> Result<Loaded, String> {
        let id = self
            .contigs
            .iter()
            .position(|known| known == contig)
            .ok_or_else(|| format!("The file has no contig {contig}."))?;
        let (filter, rules) = (flags(options), scope.rules);
        let keeps = |alignment: &Alignment| {
            filter.keeps(alignment)
                && alignment.mapq >= options.mapq
                && (rules.is_empty() || fields::passes(rules, &super::read_fields(alignment)))
        };
        let new = || Gather::new(region, id, options).with_cells(scope.cells.cloned());
        let mut stream = |add: &mut dyn FnMut(Alignment)| match &self.index {
            Reads::Bam(index) => {
                let mut reader = Bgzf::new(location.open()?);
                bam::query(index, &mut reader, id, region, |alignment| {
                    add(alignment);
                    Ok(())
                })
                .map_err(|error| error.to_string())
            }
            Reads::Cram(cram, index) => {
                let mut reader = BufReader::new(location.open()?);
                let mut fetch = |_: usize, window: Region| reference(window);
                cram.query(index, &mut reader, id, region, &mut fetch, add)
                    .map(|_| ())
                    .map_err(|error| error.to_string())
            }
            Reads::Htsget(source) => scan(source, contig, region, &mut |_, alignment| {
                add(alignment);
            })
            .map(|_| ()),
        };
        let gather = gather_phased(new, keeps, scope.phased, &mut stream)?;
        let window = Region::between(
            region.start().saturating_sub(MARGIN),
            region.end().saturating_add(MARGIN),
        );
        let bases = reference(window)?;
        Ok(Loaded::reads(gather, bases, window.start()))
    }

    /// A cut of the reads of a region for the web viewer. It has the reads that pass the options
    /// and the rules, as `load` gives them. As `load` does, it keeps up to `limit` of the reads
    /// that start in each window. A read at an edge of the region is in the cut, as in a view of
    /// the app. A read has only its bases and qualities in the region, because the page shows no
    /// others. The counts have the depth of all the reads that pass. The reads of a CRAM file go
    /// in the cut as BAM records, built with the bases of `reference`. The contig comes with its
    /// name in the file and its name in the cut.
    pub fn cut(
        &self,
        location: &Location,
        ((contig, name), region, limit): ((&str, &str), Region, usize),
        (options, rules): (Options, &[Rule]),
        mut reference: impl FnMut(Region) -> Result<Vec<u8>, String>,
    ) -> Result<Cut, String> {
        let id = self
            .contigs
            .iter()
            .position(|known| known == contig)
            .ok_or_else(|| format!("The file has no contig {contig}."))?;
        let filter = flags(options);
        let keeps = |alignment: &Alignment| {
            filter.keeps(alignment)
                && alignment.mapq >= options.mapq
                && (rules.is_empty() || fields::passes(rules, &super::read_fields(alignment)))
        };
        let touches = |span: Region| span.start() <= region.end() && span.end() >= region.start();
        let wider = Region::between(
            region.start().saturating_sub(1),
            region.end().saturating_add(1),
        );
        let mut coverage = Coverage::new(region);
        let mut sampler = Sampler::new(super::WINDOW, limit);
        let mut add = |record: &[u8], alignment: Alignment| {
            if keeps(&alignment) && touches(alignment.span()) {
                coverage.add(&alignment);
                let mate = alignment.mate.map(|mate| mate.contig);
                let mut record = record.to_vec();
                bam::clear_outside(&mut record, &alignment, region);
                sampler.push_at(alignment.start, (record, mate));
            }
        };
        let contigs = match &self.index {
            Reads::Bam(index) => {
                let mut reader = Bgzf::new(location.open()?);
                bam::query_records(index, &mut reader, id, wider, |record, alignment| {
                    add(record, alignment);
                    Ok(())
                })
                .map_err(|error| error.to_string())?;
                bam::header(&mut Bgzf::new(location.open()?))
                    .map_err(|error| error.to_string())?
                    .references
            }
            Reads::Cram(cram, index) => {
                let mut reader = BufReader::new(location.open()?);
                let mut fetch = |_: usize, window: Region| reference(window);
                cram.query_records(index, &mut reader, id, wider, &mut fetch, add)
                    .map_err(|error| error.to_string())?;
                cram.references.clone()
            }
            Reads::Htsget(source) => scan(source, contig, wider, &mut add)?.references,
        };
        let (kept, left) = sampler.finish_with_left();
        Ok(Cut {
            bam: written(kept, (id, name), &contigs)
                .map_err(|error| format!("The cut of the reads failed. {error}"))?,
            counts: counts::write(&coverage, &left),
        })
    }
}

/// Gives each read of a region that an `htsget` server has, with the bytes of its record.
fn scan(
    source: &htsget::Source,
    contig: &str,
    region: Region,
    add: &mut dyn FnMut(&[u8], Alignment),
) -> Result<bam::Header, String> {
    let bytes = source
        .slice(contig, region)
        .map_err(|error| error.to_string())?;
    let mut reader = Bgzf::new(Cursor::new(bytes));
    bam::scan(&mut reader, contig, region, |record, alignment| {
        add(record, alignment);
        Ok(())
    })
    .map_err(|error| format!("The reads of the server are not valid. {error}"))
}

/// A BAM file with records of reads of one contig, each with the contig of its mate. `id` is the
/// number of the contig in `contigs`, which are the names and lengths of the contigs of the file
/// of the reads. The contig comes first in the header with its new name, then the contigs of the
/// mates.
fn written(
    kept: Vec<(Vec<u8>, Option<usize>)>,
    (id, name): (usize, &str),
    contigs: &[(String, u64)],
) -> io::Result<Vec<u8>> {
    let mut mates: Vec<usize> = kept.iter().filter_map(|(_, mate)| *mate).collect();
    mates.retain(|mate| *mate != id);
    mates.sort_unstable();
    mates.dedup();
    let place = |contig: usize| match contig {
        contig if contig == id => Some(0),
        contig => mates.binary_search(&contig).ok().map(|at| at + 1),
    };
    let length = contigs.get(id).map_or(0, |(_, length)| *length);
    let references: Vec<(String, u64)> = std::iter::once((name.to_owned(), length))
        .chain(
            mates
                .iter()
                .map(|&at| contigs.get(at).cloned().unwrap_or_default()),
        )
        .collect();
    let mut lines = vec!["@HD\tVN:1.6\tSO:coordinate".to_owned()];
    lines.extend(
        references
            .iter()
            .map(|(name, length)| format!("@SQ\tSN:{name}\tLN:{length}")),
    );
    lines.push(format!(
        "@PG\tID:genie\tPN:genie\tVN:{}",
        env!("CARGO_PKG_VERSION")
    ));
    let mut writer = bgzf::Writer::new(Vec::new());
    bam::write_header(&mut writer, &(lines.join("\n") + "\n"), &references)?;
    for (mut record, mate) in kept {
        bam::set_references(&mut record, Some(0), mate.and_then(place));
        bam::write_record(&mut writer, &record)?;
    }
    writer.finish()
}

/// Reads the reads of a region and gives each one to a function, each time that genie calls it.
type Stream<'a> = dyn FnMut(&mut dyn FnMut(Alignment)) -> Result<(), String> + 'a;

/// The reads of a stream that `keeps` keeps, in a new gather. A read without an HP tag gets the
/// haplotype of the phased SNVs that it covers, and the two mates of a pair share their votes.
/// In a phase set, most of the reads with an HP tag and a haplotype from the SNVs can disagree.
/// Then the SNVs name the haplotypes there the other way round from the tags. For read pairs and
/// for such a set, the stream is read again when all the votes are known.
fn gather_phased(
    new: impl Fn() -> Gather,
    keeps: impl Fn(&Alignment) -> bool,
    phased: &[Phased],
    stream: &mut Stream<'_>,
) -> Result<Gather, String> {
    let (mut votes, mut pairs, mut given) = (Votes::default(), Pairs::default(), Vec::new());
    let mut gather = new();
    stream(&mut |mut alignment| {
        if keeps(&alignment) {
            if !phased.is_empty() {
                votes.count(&alignment, phased);
                pairs.count(&alignment, phased);
            }
            if let Some(set) = haplotag::tag(&mut alignment, phased, &Pairs::default(), &[])
                && !given.contains(&set)
            {
                given.push(set);
            }
            // The votes of a pair need a second look at the stream, so this gather stops.
            if pairs.is_empty() {
                gather.add(alignment);
            }
        }
    })?;
    let swapped: Vec<u64> = votes
        .swapped()
        .into_iter()
        .filter(|set| given.contains(set))
        .collect();
    if swapped.is_empty() && pairs.is_empty() {
        return Ok(gather);
    }
    drop(gather);
    let mut gather = new();
    stream(&mut |mut alignment| {
        if keeps(&alignment) {
            haplotag::tag(&mut alignment, phased, &pairs, &swapped);
            gather.add(alignment);
        }
    })?;
    Ok(gather)
}

#[cfg(test)]
mod tests {
    use genie_core::Region;
    use genie_core::alignment::{Alignment, Op, PAIRED, Tags};
    use genie_core::haplotag::Phased;

    use super::gather_phased;
    use crate::track::{Content, Gather, Loaded, Options};

    /// A read from 8 with the bases of haplotype 1 or 2 of the SNVs at 10, 12 and 14, and an HP
    /// tag.
    fn read(name: &str, haplotype: i64, phase: Option<i64>) -> Alignment {
        let bases = if haplotype == 1 {
            "nnAnCnGnnn"
        } else {
            "nnGnTnAnnn"
        };
        Alignment {
            name: name.to_owned(),
            start: 8,
            flags: 0,
            mapq: 60,
            cigar: vec![(Op::Match, 10)],
            bases: bases.as_bytes().to_vec(),
            qualities: vec![30; bases.len()],
            mate: None,
            tags: Tags {
                phase,
                ..Tags::default()
            },
        }
    }

    /// The haplotype of each read after a gather with the SNVs of phase set 5. It also gives the
    /// number of times that the gather read the stream.
    fn gathered(reads: &[Alignment]) -> (Vec<(String, Option<i64>, bool)>, usize) {
        let sites = [(10, b'A', b'G'), (12, b'C', b'T'), (14, b'G', b'A')].map(
            |(position, first, second)| Phased {
                position,
                bases: [first, second],
                set: 5,
            },
        );
        let region = Region::between(0, 100);
        let options = Options {
            downsample: false,
            ..Options::default()
        };
        let mut passes = 0;
        let gather = gather_phased(
            || Gather::new(region, 0, options),
            |_: &Alignment| true,
            &sites,
            &mut |add: &mut dyn FnMut(Alignment)| {
                passes += 1;
                for read in reads {
                    add(read.clone());
                }
                Ok(())
            },
        )
        .unwrap();
        let loaded = Loaded::reads(gather, vec![b'A'; 200], 0);
        let Content::Reads(pile) = loaded.content else {
            panic!("expected reads");
        };
        let mut found: Vec<(String, Option<i64>, bool)> = pile
            .reads
            .iter()
            .map(|read| {
                let tags = &read.alignment.tags;
                (read.alignment.name.clone(), tags.phase, tags.phase_from_vcf)
            })
            .collect();
        found.sort();
        (found, passes)
    }

    #[test]
    fn the_haplotypes_of_the_snvs_follow_the_hp_tags_of_the_other_reads() {
        let plain = read("plain", 2, None);
        let swapped = [read("a", 2, Some(1)), read("b", 1, Some(2)), plain.clone()];
        let (found, passes) = gathered(&swapped);
        assert_eq!(
            found,
            [
                ("a".to_owned(), Some(1), false),
                ("b".to_owned(), Some(2), false),
                ("plain".to_owned(), Some(1), true),
            ]
        );
        assert_eq!(passes, 2);
        let same = [read("a", 2, Some(2)), read("b", 1, Some(1)), plain.clone()];
        let (found, passes) = gathered(&same);
        assert_eq!(found[2], ("plain".to_owned(), Some(2), true));
        assert_eq!(passes, 1);
        let (found, passes) = gathered(&[plain]);
        assert_eq!(found, [("plain".to_owned(), Some(2), true)]);
        assert_eq!(passes, 1);
    }

    /// The mate of a read with phased SNVs has the haplotype of that read, also when the mate
    /// comes first. The phase set can name the haplotypes the other way round from the HP tags.
    #[test]
    fn mates_without_a_phased_snv_take_the_haplotype_of_the_other_mate() {
        let mut pair = [read("pair", 2, None), read("pair", 2, None)];
        pair[0].start = 40;
        for mate in &mut pair {
            mate.flags = PAIRED;
        }
        let (found, passes) = gathered(&pair);
        let both = [
            ("pair".to_owned(), Some(2), true),
            ("pair".to_owned(), Some(2), true),
        ];
        assert_eq!((found, passes), (both.to_vec(), 2));
        let [first, second] = pair;
        let (found, _) = gathered(&[first, second, read("tagged", 2, Some(1))]);
        assert_eq!(found[0], ("pair".to_owned(), Some(1), true));
        assert_eq!(found[1], ("pair".to_owned(), Some(1), true));
    }
}
