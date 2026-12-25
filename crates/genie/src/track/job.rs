//! The load of the data of a track in a region of a contig in view. The window and
//! `genie snapshot` load in the same way, so they show the same data.

use std::sync::Arc;
use std::time::Instant;

use genie_core::cells::CellMap;
use genie_core::{Assembly, Region};
use genie_formats::fields::Rule;

use super::{
    Content, Depths, Lift, Loaded, Options, Phasing, Rival, Scope, Sieve, Source, Track,
    load_track, with_ld,
};
use crate::reference::Reference;

/// All that a load of a track needs, so that it can run on another thread.
#[derive(Debug)]
pub struct Job {
    source: Arc<Source>,
    lift: Option<Arc<Lift>>,
    /// The contig in view, and its name in the file.
    contig: (usize, String),
    options: Options,
    rules: Vec<Rule>,
    phasing: Option<Phasing>,
    cells: Option<Arc<CellMap>>,
    depths: Option<Depths>,
    /// The other file of the comparison of the variants.
    rival: Option<Rival>,
    /// The samples whose LD shows, or nothing for all samples.
    samples: Option<Arc<[usize]>>,
    /// The filter that the load uses on its data, for the window.
    sieve: Option<Sieve>,
    /// Whether the load finds the consensus of its reads, for the window.
    consensus: bool,
    step: u64,
    detail: bool,
}

impl Job {
    /// The load of a track for a contig of an assembly, with what the track takes from the other
    /// tracks. `bases` is the width of the view, and `step` is the width of a summary. A file
    /// without the contig has no load.
    pub fn of(
        tracks: &[Track],
        track: &Track,
        place: (&Assembly, usize),
        (bases, step): (u64, u64),
    ) -> Option<Self> {
        let contig = place.1;
        Some(Self {
            source: Arc::clone(&track.source),
            lift: track.lift.clone(),
            contig: (contig, track.contigs.get(contig)?.clone()?),
            options: track.options,
            rules: track.filter.rules.clone(),
            phasing: Phasing::of(tracks, track, contig),
            cells: track.cells.as_ref().map(|cells| Arc::clone(&cells.map)),
            depths: Depths::of(tracks, track, place, bases),
            rival: Rival::of(tracks, track),
            samples: track.ld_samples(),
            sieve: None,
            consensus: false,
            step,
            detail: track.source.detailed(bases),
        })
    }

    /// The same load for the window. It filters its data and finds the consensus of its reads, so
    /// that the first frame with the data takes no longer than the next ones.
    pub fn for_window(mut self, track: &Track) -> Self {
        self.sieve = Sieve::of(track, self.contig.0);
        self.consensus = track.plot.consensus;
        self
    }

    /// The same load with the features that the filter of the track hides too.
    pub fn unfiltered(mut self) -> Self {
        self.rules.clear();
        self
    }

    /// The same load with all reads, also where down-sampling leaves some of them out.
    pub fn with_all_reads(mut self) -> Self {
        self.options.downsample = false;
        self
    }

    /// Loads a region, and writes to the log how long it took.
    pub fn load(&self, reference: &Reference, region: Region) -> Result<Loaded, String> {
        let started = Instant::now();
        let result = self.read(reference, region);
        let (file, name) = (&self.source.name, &self.contig.1);
        match &result {
            Ok(loaded) => log::debug!(
                "Loaded {} items of {file} at {name}:{}-{} in {:.0?}",
                loaded.count(),
                region.start() + 1,
                region.end(),
                started.elapsed()
            ),
            Err(error) => log::warn!("{file}: {error}"),
        }
        result
    }

    fn read(&self, reference: &Reference, region: Region) -> Result<Loaded, String> {
        let (contig, name) = (self.contig.0, self.contig.1.as_str());
        let length = reference.assembly.contigs()[contig].length;
        let bases = |window: Region| reference.fetch(contig, window.clamp_to(length));
        let phased = match &self.phasing {
            Some(phasing) => phasing.sites(region)?,
            None => Vec::new(),
        };
        let scope = Scope {
            step: self.step,
            detail: self.detail,
            rules: &self.rules,
            length,
            phased: &phased,
            cells: self.cells.as_ref(),
            depths: self.depths.as_ref(),
            rival: self.rival.as_ref(),
        };
        let lift = self.lift.as_deref();
        let loaded = load_track(
            &self.source,
            lift,
            (name, region),
            self.options,
            scope,
            bases,
        )?;
        let mut loaded = if self.options.ld.is_some() {
            with_ld(loaded, self.samples.as_deref())
        } else {
            loaded
        };
        if let Some(sieve) = &self.sieve {
            sieve.clone().attach(&mut loaded);
        }
        if let Content::Reads(pile) = &loaded.content
            && self.consensus
        {
            pile.consensus();
        }
        Ok(loaded)
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use genie_core::Region;

    use super::super::{Content, Track, open};
    use super::Job;
    use crate::scratch::{Scratch, read};

    const CALLS: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n\
                         chr1\t20\trs1\tA\tC\t.\tPASS\t.\tGT\t0/1\t1/1\n\
                         chr1\t40\trs2\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/1\n\
                         chr1\t700\trs3\tA\tT\t.\tPASS\t.\tGT\t0/1\t0/0\n";

    /// A load has the variants of its region, and their LD when the track shows it. A track
    /// whose file does not have the contig in view loads nothing.
    #[test]
    fn a_job_loads_a_region_with_the_options_of_its_track() {
        let scratch = Scratch::new("job");
        let bases = "A".repeat(1_000);
        let reference = scratch.reference(&[("chr1", &bases), ("chr2", &bases)]);
        let source = Arc::new(open(scratch.file("calls.vcf", CALLS)).unwrap());
        let mut track = Track::new(7, source, &reference.assembly);
        let region = Region::between(0, 500);
        let job = |track: &Track, contig: usize| {
            Job::of(&[], track, (&reference.assembly, contig), (500, 1))
        };
        let plain = job(&track, 0).unwrap().load(&reference, region).unwrap();
        let Content::Variants(calls) = &plain.content else {
            panic!("expected variants");
        };
        let names: Vec<&str> = calls.variants.iter().map(|site| site.id.as_str()).collect();
        assert_eq!(names, ["rs1", "rs2"]);
        assert!(plain.ld.is_none());
        track.set_ld(true, None);
        let linked = job(&track, 0).unwrap().load(&reference, region).unwrap();
        assert!(linked.ld.is_some());
        assert_eq!(linked.options, track.options);
        assert!(job(&track, 1).is_none());
    }

    /// The load for the window finds the consensus of the reads when their track shows it.
    #[test]
    fn a_load_for_the_window_finds_the_consensus() {
        let scratch = Scratch::new("window-job");
        let reference = scratch.reference(&[("chr1", &"A".repeat(1_000))]);
        let reads = ["a", "b", "c"].map(|name| read(name, 100, 50, 0));
        let file = scratch.bam("reads.bam", ("chr1", 1_000), &reads);
        let mut track = Track::new(7, Arc::new(open(file).unwrap()), &reference.assembly);
        let region = Region::between(0, 1_000);
        for shows in [false, true] {
            track.plot.consensus = shows;
            let job = Job::of(&[], &track, (&reference.assembly, 0), (1_000, 1)).unwrap();
            let loaded = job.for_window(&track).load(&reference, region).unwrap();
            let Content::Reads(pile) = &loaded.content else {
                panic!("expected reads");
            };
            assert_eq!(pile.has_consensus(), shows);
        }
    }
}
