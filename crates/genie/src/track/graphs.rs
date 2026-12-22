//! Pangenome graphs as variant tracks. Each bubble of the graph is a variant, and each haplotype
//! has a row.

use std::io::{BufRead, BufReader};
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

use genie_core::graph::Bubbles;
use genie_core::variant::Variant;
use genie_core::{Assembly, Region};
use genie_formats::gfa::{self, Pangenome};
use genie_formats::{Error, gzip};

use super::Memo;
use crate::location::Location;

/// The largest file of a graph, compressed or not. The size on the web is smaller, because genie
/// reads all of it two times.
const LARGEST: u64 = 4 << 30;
const LARGEST_WEB: u64 = 200 << 20;

/// A graph of genomes on one of its references.
#[derive(Debug)]
pub struct GraphFile {
    found: Pangenome,
    /// The place of the reference in the list of the graph. The genome that is open picks it.
    reference: AtomicUsize,
    bubbles: Memo<Bubbles>,
    /// The haplotypes that are not a reference, with their names.
    rows: Vec<usize>,
    pub samples: Vec<String>,
    pub contigs: Vec<String>,
    pub infos: Vec<(String, String)>,
}

impl GraphFile {
    pub fn open(location: &Location, name: &str) -> Result<Self, String> {
        let most = if location.is_remote() {
            LARGEST_WEB
        } else {
            LARGEST
        };
        if location.size()? > most {
            return Err(format!(
                "The graph {name} is larger than {} MB. Make a graph of one chromosome or of a region.",
                most >> 20
            ));
        }
        let open = || -> Result<Box<dyn BufRead>, Error> {
            let file = location.open().map_err(Error::Remote)?;
            let mut reader = BufReader::with_capacity(1 << 20, file);
            if reader.fill_buf()?.starts_with(&[0x1F, 0x8B]) {
                return Ok(Box::new(BufReader::new(gzip::Reader::new(reader))));
            }
            Ok(Box::new(reader))
        };
        let found = gfa::read(open);
        let found = found.map_err(|error| format!("The file {name} is not valid. {error}"))?;
        let graph = &found.graph;
        let rows: Vec<usize> = (0..graph.haplotypes.len())
            .filter(|haplotype| !graph.references.contains(haplotype))
            .collect();
        let mut contigs: Vec<String> = Vec::new();
        for walk in &graph.walks {
            if graph.references.contains(&walk.haplotype) && !contigs.contains(&walk.contig) {
                contigs.push(walk.contig.clone());
            }
        }
        Ok(Self {
            reference: AtomicUsize::new(graph.references[0]),
            bubbles: Memo::default(),
            samples: rows
                .iter()
                .map(|row| graph.haplotypes[*row].clone())
                .collect(),
            rows,
            contigs,
            infos: gfa::infos(),
            found,
        })
    }

    /// Picks the reference with the contigs of a genome. A graph can have the walks of `GRCh38` and
    /// of `CHM13`, whose contigs have the same names and other lengths.
    pub fn choose(&self, assembly: &Assembly) {
        let graph = &self.found.graph;
        let same = |haplotype: &usize| {
            let ends = graph.ends(*haplotype);
            let same = ends.into_iter().filter(|(contig, end)| {
                let index = assembly.find(contig);
                index.is_some_and(|index| assembly.contigs()[index].length == *end)
            });
            same.count()
        };
        // The first one of the best ones stays.
        let best = graph
            .references
            .iter()
            .rev()
            .max_by_key(|haplotype| same(haplotype));
        if let Some(best) = best {
            self.reference.store(*best, Ordering::Relaxed);
        }
    }

    fn bubbles(&self) -> (usize, Arc<Bubbles>) {
        let reference = self.reference.load(Ordering::Relaxed);
        let find = || self.found.graph.bubbles(reference);
        (reference, self.bubbles.get_or(reference as u64, find))
    }

    /// The starts of the bubbles of a region.
    pub fn starts(&self, contig: &str, region: Region) -> Vec<u64> {
        let (_, bubbles) = self.bubbles();
        let starts = bubbles.within(contig, region).map(|site| site.span.start());
        starts
            .filter(|start| region.start() <= *start && *start < region.end())
            .collect()
    }

    pub fn variants(&self, contig: &str, region: Region) -> Result<Vec<Variant>, String> {
        let (reference, bubbles) = self.bubbles();
        let found = self
            .found
            .variants((reference, &bubbles), (contig, region), &self.rows);
        found.map_err(|error| error.to_string())
    }
}

#[cfg(test)]
pub mod tests {
    use std::sync::Arc;

    use genie_core::Region;
    use genie_core::variant::Call;

    use super::super::{Content, Format, Job, Scope, Track, change, is_track, open};
    use crate::scratch::Scratch;
    use crate::track::Change;

    /// `GRCh38` has 60 bases of chr1, and `CHM13` has 57 without the second segment.
    pub const GRAPH: &str = "H\tVN:Z:1.1\tRS:Z:GRCh38 CHM13\n\
        S\t1\tACGTACGTACGTACGTACGT\nS\t2\tGGC\nS\t3\tTTC\n\
        S\t4\tCCATGCCATGCCATGCCATGCCATGCCATGCCATGCC\n\
        W\tGRCh38\t0\tchr1\t0\t60\t>1>2>4\nW\tCHM13\t0\tchr1\t0\t57\t>1>4\n\
        W\tHG002\t1\ta\t0\t60\t>1>3>4\nW\tHG002\t2\tb\t0\t57\t>1>4\n";

    fn track(scratch: &Scratch, length: usize) -> (Track, Arc<crate::reference::Reference>) {
        let file = scratch.file("genomes.gfa", GRAPH);
        assert!(is_track(&file.clone().into()));
        let reference = scratch.reference(&[("chr1", &"A".repeat(length))]);
        let source = Arc::new(open(file).unwrap());
        (Track::new(1, source, &reference.assembly), reference)
    }

    fn load(scratch: &Scratch, length: usize) -> Vec<(u64, String, Vec<String>, Vec<Call>)> {
        let (track, reference) = track(scratch, length);
        let job = Job::of(&[], &track, (&reference.assembly, 0), (57, 1)).unwrap();
        let loaded = job.load(&reference, Region::between(0, 57)).unwrap();
        let Content::Variants(calls) = &loaded.content else {
            panic!("expected variants");
        };
        let found = calls.variants.iter().map(|variant| {
            let (own, others) = (variant.reference.clone(), variant.alternates.clone());
            (variant.span.start(), own, others, variant.calls.clone())
        });
        found.collect()
    }

    /// The bubbles are variants on the reference with the lengths of the genome that is open. The
    /// haplotypes are the samples.
    #[test]
    fn graphs_are_variants_on_the_genome() {
        let scratch = Scratch::new("graph-track");
        let (track, _) = track(&scratch, 60);
        assert_eq!(track.source.samples(), ["HG002#1", "HG002#2"]);
        assert_eq!(track.source.contigs(), ["chr1"]);
        assert!(track.plot.graph);
        let first = load(&scratch, 60);
        let words = |texts: &[&str]| texts.iter().map(|text| (*text).to_owned()).collect();
        let calls = vec![Call::Alternate, Call::Alternate];
        assert_eq!(
            first,
            [(19, "TGGC".to_owned(), words(&["T", "TTTC"]), calls)]
        );
        let other = load(&scratch, 57);
        let calls = vec![Call::Alternate, Call::Reference];
        assert_eq!(
            other,
            [(19, "T".to_owned(), words(&["TGGC", "TTTC"]), calls)]
        );
        // A genome with other lengths gets the first reference.
        assert_eq!(load(&scratch, 90), first);
    }

    /// A wide view has the number of bubbles, and the graph lane goes off and on.
    #[test]
    fn wide_views_have_a_density() {
        let scratch = Scratch::new("graph-wide");
        let (track, _) = track(&scratch, 60);
        let mut tracks = vec![track];
        change(&mut tracks, 1, Change::Graph);
        assert!(!tracks[0].plot.graph);
        let source = &tracks[0].source;
        let Format::Variants(file) = &source.format else {
            panic!("expected variants");
        };
        let far = Region::between(0, 60);
        let scope = Scope {
            detail: false,
            step: 10,
            length: 60,
            ..Scope::default()
        };
        let loaded = file.load(source.data(), "chr1", far, scope).unwrap();
        let Content::Signal(signal) = &loaded.content else {
            panic!("expected a density");
        };
        let counts = signal.summaries.iter().filter(|window| window.max > 0.0);
        assert_eq!(counts.count(), 1);
        assert_eq!(source.graph().unwrap().starts("chr1", far), [20]);
        assert_eq!(
            source
                .graph()
                .unwrap()
                .starts("chr1", Region::between(0, 20)),
            [0; 0]
        );
    }

    #[test]
    fn wrong_graphs_have_no_track() {
        let scratch = Scratch::new("graph-wrong");
        let error = open(scratch.file("a.gfa", "S\t1\tA\n")).err().unwrap();
        let words = "The file a.gfa is not valid. The graph has no walks, no paths and no places on \
                     a reference.";
        assert_eq!(error, words);
    }
}
