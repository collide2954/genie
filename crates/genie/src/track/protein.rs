//! The variants of a protein and its domains, from the files of the open tracks. The reading takes
//! only the coding exons of the transcript, so a long gene needs no more time than a short one.

use std::collections::HashSet;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};

use genie_core::codon::{Code, complement};
use genie_core::effect::{self, Effect};
use genie_core::protein::{self, Kind};
use genie_core::variant::Variant;
use genie_core::{Feature, Region, Strand};
use genie_render::protein::Domain;

use super::around::Input;
use super::listing::{self, STOPPED};
use super::{Content, Job as Load, Keep};
use crate::reference::Reference;

/// The most variants of a protein.
pub const MOST: usize = 5_000;
/// How far a splice site is from its exon, in bases.
const NEAR: u64 = 2;
/// Exons that are nearer to each other than this come in one read.
const APART: u64 = 2_000;

/// A variant that changes the protein or a splice site.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Site {
    /// The name of its track.
    pub track: String,
    pub span: Region,
    pub id: String,
    pub kind: Kind,
    /// The amino acid, from 1.
    pub at: u64,
    pub coding: Option<String>,
    /// The change of the protein. A change of a splice site or of an end of the coding sequence has
    /// the words of its place.
    pub change: String,
}

impl Site {
    /// The name on the pin of the variant, for example `R248W`.
    pub fn name(&self) -> String {
        if self.change.starts_with("p.") {
            protein::short(&self.change)
        } else {
            self.coding.clone().unwrap_or_else(|| self.change.clone())
        }
    }

    /// The words about the variant, for example "p.Arg248Trp · c.742C>T · rs28934574 · my.vcf".
    pub fn words(&self) -> String {
        let id = Some(&self.id).filter(|id| !id.is_empty());
        let parts = [
            Some(&self.change),
            self.coding.as_ref(),
            id,
            Some(&self.track),
        ];
        let parts: Vec<&str> = parts.into_iter().flatten().map(String::as_str).collect();
        parts.join(" · ")
    }
}

/// What the reading of a protein needs.
#[derive(Debug)]
pub struct Job {
    pub transcript: Feature,
    pub contig: usize,
    /// The genetic code of the contig.
    pub code: Code,
    /// The name of each variant track, with its file and its filter.
    pub variants: Vec<(String, Input, Keep)>,
    /// The loads of the tracks whose features are domains on the genome.
    pub domains: Vec<Load>,
    pub reference: Arc<Reference>,
}

/// The variants of a protein in the order of their places, and the domains of the tracks.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Found {
    /// Whether the last codon of the coding part is a stop codon, which is no amino acid.
    pub stop: bool,
    /// The letters of the amino acids.
    pub sequence: Vec<u8>,
    pub sites: Vec<Site>,
    /// Whether the files have more variants than the list has room for.
    pub more: bool,
    pub domains: Vec<Domain>,
}

/// The coding exons of a transcript with their splice sites. Exons near each other are in one
/// region.
fn regions(transcript: &Feature) -> Vec<Region> {
    let aminos = effect::coding_length(transcript).map_or(0, |length| length / 3);
    let exons = effect::protein_blocks(transcript, (1, aminos)).unwrap_or_default();
    let mut found: Vec<Region> = Vec::new();
    for exon in exons {
        let exon = exon.expand(NEAR, u64::MAX);
        match found.last_mut() {
            Some(last) if exon.start() <= last.end() + APART => *last = last.hull(exon),
            _ => found.push(exon),
        }
    }
    found
}

/// Whether an allele is bases. An allele such as `<DEL>` or `*` is not bases.
fn plain(allele: &str) -> bool {
    !allele.is_empty() && allele.bytes().all(|base| base.is_ascii_alphabetic())
}

/// The variant with its effect as a site of the protein, when it changes the protein.
fn site(transcript: &Feature, track: &str, variant: &Variant, effect: Effect) -> Option<Site> {
    let kind = Kind::of(&effect)?;
    let change = match (effect.place, effect.protein) {
        (Some(place), _) => place.to_owned(),
        (None, protein) => protein?,
    };
    let at = protein::place(&change).or_else(|| {
        let near = variant.span.expand(NEAR, u64::MAX);
        effect::amino_acids(transcript, near).map(|(first, _)| first)
    })?;
    Some(Site {
        track: track.to_owned(),
        span: variant.span,
        id: variant.id.clone(),
        kind,
        at,
        coding: effect.coding,
        change,
    })
}

/// The domains of a track that has them on the genome, at their amino acids.
fn domains(job: &Job, regions: &[Region], stop: &AtomicBool) -> Result<Vec<Domain>, String> {
    let mut found: Vec<Domain> = Vec::new();
    for load in &job.domains {
        for region in regions {
            if stop.load(Ordering::Relaxed) {
                return Err(STOPPED.to_owned());
            }
            let loaded = load.load(&job.reference, *region)?;
            let Content::Features(annotation) = &loaded.content else {
                continue;
            };
            for feature in &annotation.features {
                let aminos = (feature.blocks().iter())
                    .filter_map(|block| effect::amino_acids(&job.transcript, *block))
                    .reduce(|(first, last), (start, end)| (first.min(start), last.max(end)));
                let domain = aminos.map(|(first, last)| Domain {
                    first,
                    last,
                    name: feature.name().to_owned(),
                    color: None,
                });
                // A domain over more than one region comes from each of them.
                found.extend(domain.filter(|domain| !found.contains(domain)));
            }
        }
    }
    Ok(found)
}

/// The letters of all codons of a transcript by a genetic code. The last one can be a stop codon,
/// which is `*`.
fn letters(
    transcript: &Feature,
    code: Code,
    bases: &mut dyn FnMut(Region) -> Option<Vec<u8>>,
) -> Vec<u8> {
    let aminos = effect::coding_length(transcript).map_or(0, |length| length / 3);
    let blocks = effect::protein_blocks(transcript, (1, aminos)).unwrap_or_default();
    let read: Option<Vec<Vec<u8>>> = blocks.into_iter().map(bases).collect();
    let mut coding = read.unwrap_or_default().concat();
    if transcript.strand() == Strand::Reverse {
        coding.reverse();
        coding = coding.into_iter().map(complement).collect();
    }
    effect::protein(transcript, &coding, code)
}

/// Reads the variants and the domains of a protein.
pub fn read(job: &Job, stop: &AtomicBool) -> Result<Found, String> {
    let transcript = &job.transcript;
    let regions = regions(transcript);
    let mut found = Found {
        domains: domains(job, &regions, stop)?,
        ..Found::default()
    };
    // Each effect needs the bases of all coding exons, so genie reads them one time.
    let exons = regions.iter().map(|region| {
        let bases = job.reference.fetch(job.contig, *region)?;
        Ok((*region, bases))
    });
    let exons: Vec<(Region, Vec<u8>)> = exons.collect::<Result<_, String>>()?;
    let mut bases = |wanted: Region| {
        let inside = |(region, _): &&(Region, Vec<u8>)| {
            region.start() <= wanted.start() && wanted.end() <= region.end()
        };
        match exons.iter().find(inside) {
            Some((region, bases)) => {
                let from = usize::try_from(wanted.start() - region.start()).ok()?;
                let to = usize::try_from(wanted.end() - region.start()).ok()?;
                bases.get(from..to).map(<[u8]>::to_vec)
            }
            None => job.reference.fetch(job.contig, wanted).ok(),
        }
    };
    found.sequence = letters(transcript, job.code, &mut bases);
    found.stop = found.sequence.pop_if(|last| *last == b'*').is_some();
    for (track, file, keep) in &job.variants {
        let mut seen = HashSet::new();
        for region in &regions {
            if stop.load(Ordering::Relaxed) {
                return Err(STOPPED.to_owned());
            }
            let variants = listing::within((file, keep), job.contig, *region)?;
            for variant in variants.iter().filter(|variant| plain(&variant.reference)) {
                for alternate in variant.alternates.iter().filter(|allele| plain(allele)) {
                    let start = variant.span.start();
                    if !seen.insert((start, variant.reference.clone(), alternate.clone())) {
                        continue;
                    }
                    let change = (start, variant.reference.as_bytes(), alternate.as_bytes());
                    let effect = effect::effect(transcript, change, job.code, &mut bases);
                    let site = effect.and_then(|effect| site(transcript, track, variant, effect));
                    let Some(site) = site else {
                        continue;
                    };
                    if found.sites.len() == MOST {
                        found.more = true;
                        continue;
                    }
                    found.sites.push(site);
                }
            }
        }
    }
    found.sites.sort_by_key(|site| (site.at, site.kind));
    Ok(found)
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;
    use std::sync::atomic::AtomicBool;

    use genie_core::codon::Code;
    use genie_core::protein::Kind;
    use genie_core::{Feature, Region, Strand};

    use super::super::around::Input;
    use super::super::{Job as Load, Keep, Track, open};
    use super::{Found, Job, read, regions};
    use crate::scratch::Scratch;

    /// A transcript whose coding part is ATGGCAGCATAA, with an intron after 6 bases. It starts
    /// at 10,000 bases, and the last exon is 3,000 bases after the first one.
    fn transcript() -> Feature {
        Feature::new("T", Region::between(10_000, 13_008), Strand::Forward)
            .with_blocks(vec![
                Region::between(10_000, 10_008),
                Region::between(13_000, 13_008),
            ])
            .with_coding(Some(Region::between(10_002, 13_006)))
    }

    fn genome() -> String {
        let mut bases = vec![b'A'; 14_000];
        bases[10_000..10_010].copy_from_slice(b"CCATGGCAGT");
        bases[12_998..13_008].copy_from_slice(b"AGGCATAACC");
        String::from_utf8(bases).unwrap()
    }

    fn found(variants: &str, domains: &str) -> Found {
        let scratch = Scratch::new("protein-read");
        let reference = scratch.reference(&[("chr1", &genome())]);
        let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let calls = scratch.file("calls.vcf", format!("{header}{variants}"));
        let track = |file| {
            let source = Arc::new(open(file).unwrap());
            Track::new(1, source, &reference.assembly)
        };
        let load = |track: &Track| Load::of(&[], track, (&reference.assembly, 0), (1, 1)).unwrap();
        let placed = [scratch.file("domains.bed", domains)].map(track);
        let calls = track(calls);
        let job = Job {
            transcript: transcript(),
            contig: 0,
            code: Code::Standard,
            variants: vec![(
                "calls.vcf".to_owned(),
                Input::of(&calls),
                Keep::of(&[], &calls, &reference),
            )],
            domains: placed.iter().map(load).collect(),
            reference,
        };
        read(&job, &AtomicBool::new(false)).unwrap()
    }

    #[test]
    fn only_the_exons_are_read() {
        let wanted = [
            Region::between(10_000, 10_010),
            Region::between(12_998, 13_008),
        ];
        assert_eq!(regions(&transcript()), wanted);
        let near = Feature::new("T", Region::between(0, 60), Strand::Forward)
            .with_blocks(vec![Region::between(0, 9), Region::between(30, 60)])
            .with_coding(Some(Region::between(0, 39)));
        assert_eq!(regions(&near), [Region::between(0, 41)]);
        let plain = Feature::new("", Region::between(0, 60), Strand::Forward);
        assert_eq!(regions(&plain), []);
    }

    /// Each allele that changes the protein or a splice site is a site. The sites go in the order
    /// of their places. Their words have the change, the c. name, the ID and the track.
    #[test]
    fn variants_get_their_amino_acids() {
        let found = found(
            "chr1\t10007\trs1\tC\tT,G\t.\tPASS\t.\n\
             chr1\t10003\t.\tA\tG\t.\tPASS\t.\n\
             chr1\t10009\trs2\tG\tA\t.\tPASS\t.\n\
             chr1\t11000\t.\tA\tC\t.\tPASS\t.\n\
             chr1\t13001\t.\tG\tGA\t.\tPASS\t.\n\
             chr1\t13002\tsv1\tC\t<DEL>\t.\tPASS\tEND=13005;SVTYPE=DEL\n",
            "chr1\t10005\t10008\tNear\nchr1\t11000\t11100\tIntron\n",
        );
        let sites: Vec<(u64, Kind, String)> = (found.sites.iter())
            .map(|site| (site.at, site.kind, site.name()))
            .collect();
        assert_eq!(
            sites,
            [
                (1, Kind::Ends, "M1?".to_owned()),
                (2, Kind::Splice, "c.6+1G>A".to_owned()),
                (2, Kind::Missense, "A2V".to_owned()),
                (2, Kind::Missense, "A2G".to_owned()),
                (3, Kind::Truncating, "A3fs".to_owned()),
            ]
        );
        assert_eq!(
            found.sites[2].words(),
            "p.Ala2Val · c.5C>T · rs1 · calls.vcf"
        );
        assert_eq!(
            found.sites[1].words(),
            "splice site · c.6+1G>A · rs2 · calls.vcf"
        );
        assert!(!found.more && found.stop);
        assert_eq!(found.sequence, b"MAA");
        let domains: Vec<(u64, u64, &str)> = (found.domains.iter())
            .map(|domain| (domain.first, domain.last, domain.name.as_str()))
            .collect();
        assert_eq!(domains, [(2, 2, "Near")]);
    }

    /// A codon can be on two exons, and on the reverse strand the last one comes first on the
    /// genome.
    #[test]
    fn the_letters_come_from_all_exons() {
        let of = |genome: &[u8], strand, exons: Vec<Region>| {
            let span = Region::between(0, genome.len() as u64);
            let transcript = Feature::new("T", span, strand)
                .with_blocks(exons)
                .with_coding(Some(Region::between(0, genome.len() as u64)));
            let letters = super::letters(&transcript, Code::Standard, &mut |region: Region| {
                Some(genome[region.start() as usize..region.end() as usize].to_vec())
            });
            String::from_utf8(letters).unwrap()
        };
        let two = |end| vec![Region::between(0, 4), Region::between(6, end)];
        assert_eq!(of(b"ATGTCCAA", Strand::Forward, two(8)), "M*");
        assert_eq!(of(b"ATGTCCAC", Strand::Forward, two(8)), "MY");
        // A stop codon inside the coding part is an amino acid.
        assert_eq!(of(b"ATGTCCGACAC", Strand::Forward, two(11)), "MUH");
        // The reverse strand reads CAT and then TTA, which is a stop codon there.
        assert_eq!(of(b"TTACCCAT", Strand::Reverse, two(8)), "M*");
        assert_eq!(of(b"TTCCCCAT", Strand::Reverse, two(8)), "ME");
        let one = vec![Region::between(0, 7)];
        // A coding part that stops in a codon has no protein.
        assert_eq!(of(b"ATGTAAC", Strand::Forward, one), "");
    }

    #[test]
    fn a_reading_that_stops_gives_an_error() {
        let scratch = Scratch::new("protein-stop");
        let reference = scratch.reference(&[("chr1", &genome())]);
        let file = scratch.file("a.bed", "chr1\t10005\t10008\tNear\n");
        let track = Track::new(1, Arc::new(open(file).unwrap()), &reference.assembly);
        let load = Load::of(&[], &track, (&reference.assembly, 0), (1, 1)).unwrap();
        let job = Job {
            transcript: transcript(),
            contig: 0,
            code: Code::Standard,
            variants: Vec::new(),
            domains: vec![load],
            reference,
        };
        assert!(read(&job, &AtomicBool::new(true)).is_err());
    }
}
