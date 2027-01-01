//! The comparison of the variants of a track with the variants of another track. Each variant gets
//! the answer to two questions. The first is whether the other file makes the same change of the
//! reference. The second is whether a sample has another genotype there.

use std::collections::HashMap;
use std::collections::hash_map::Entry;
use std::sync::Arc;

use genie_core::Region;
use genie_core::compare::{self, Outcome, REACH};
use genie_core::variant::Variant;
use genie_formats::fields::{Rule, Test};

use super::{COMPARISON, Format, Source, Track};

/// The bases of the reference that genie reads at one time for a comparison.
const BLOCK: u64 = 1 << 16;
/// The most blocks of the reference in memory, because a jump can compare a whole chromosome.
const BLOCKS: usize = 64;

/// Reads the bases of a region of a contig of the reference.
type Read<'a> = &'a mut dyn FnMut(Region) -> Result<Vec<u8>, String>;

/// True for a track whose variants can compare with those of another track. A track with a lift
/// has its variants on another assembly, so it cannot compare.
pub fn can_compare(track: &Track) -> bool {
    track.source.has_variants() && track.lift.is_none() && track.lifting.is_none()
}

/// The rule of a filter that hides the variants that both files have.
pub fn differences() -> Rule {
    Rule {
        label: COMPARISON.to_owned(),
        test: Test::Hide(Outcome::Shared.label().to_owned()),
    }
}

/// Compares the variants of a track with the variants of another track, or stops. The other track
/// then compares with this one. A track that compared with one of the two before stops.
pub fn set(tracks: &mut [Track], position: usize, other: Option<u64>) {
    let id = tracks[position].id;
    let fits = |other: u64| {
        let known = tracks.iter().find(|track| track.id == other);
        other != id && can_compare(&tracks[position]) && known.is_some_and(can_compare)
    };
    if other.is_some_and(|other| !fits(other)) {
        return;
    }
    for track in tracks {
        let against = if track.id == id {
            other
        } else if other == Some(track.id) {
            Some(id)
        } else {
            let known = track.options.against;
            known.filter(|known| *known != id && Some(*known) != other)
        };
        link(track, against);
    }
}

/// Stops the comparisons with a track that is gone.
pub fn stop(tracks: &mut [Track], id: u64) {
    for track in tracks {
        if track.options.against == Some(id) {
            link(track, None);
        }
    }
}

/// Gives a track the other track of its comparison, or stops the comparison. The rules of the
/// filter on the outcome of the comparison go with it.
fn link(track: &mut Track, against: Option<u64>) {
    if track.options.against == against {
        return;
    }
    track.options.against = against;
    track.forget();
    if against.is_none() {
        let rules = &mut track.filter.rules;
        rules.retain(|rule| rule.label != COMPARISON);
        track.refilter();
    }
}

/// The other file of a comparison.
#[derive(Debug, Clone)]
pub struct Rival {
    source: Arc<Source>,
    /// The names of the contigs in this file, by their names in the file of the track.
    contigs: HashMap<String, String>,
    /// The samples that compare, by their places in the file of the track and in this file.
    samples: Vec<(usize, usize)>,
}

impl Rival {
    /// The other file of the comparison of a track, from its options.
    pub fn of(tracks: &[Track], track: &Track) -> Option<Self> {
        let id = track.options.against?;
        let other = tracks.iter().find(|other| other.id == id)?;
        if !can_compare(track) || !can_compare(other) {
            return None;
        }
        let names = track.contigs.iter().zip(&other.contigs);
        let contigs = names.filter_map(|(mine, theirs)| Some((mine.clone()?, theirs.clone()?)));
        Some(Self {
            source: Arc::clone(&other.source),
            contigs: contigs.collect(),
            samples: compare::pairs(track.source.samples(), other.source.samples()),
        })
    }

    /// The variants of a region in the file of the track, with the result of the comparison for
    /// each one. The same change can have another place in the other file, so genie reads both
    /// files `REACH` bases farther on each side. A long INFO keeps the fields with the `names`.
    /// `read` returns bases of the contig.
    pub fn variants(
        &self,
        source: &Source,
        (contig, region): (&str, Region),
        names: &[&str],
        read: Read<'_>,
    ) -> Result<Vec<Variant>, String> {
        let around = wide(region);
        let mut mine = variants_of(source, contig, around, names)?;
        let theirs = self.theirs(contig, &places(&mine, around))?;
        let mut blocks = Blocks::new(read);
        compare::mark(&mut mine, &theirs, &self.samples, &mut |region| {
            blocks.bases(region)
        });
        if let Some(error) = blocks.error {
            return Err(error);
        }
        mine.retain(|variant| variant.span.overlaps(region));
        Ok(mine)
    }

    /// The variants of the other file at some places. The places are in order and apart from each
    /// other. A file without the contig has no variants there.
    fn theirs(&self, contig: &str, places: &[Region]) -> Result<Vec<Variant>, String> {
        let Some(name) = self.contigs.get(contig) else {
            return Ok(Vec::new());
        };
        let mut found = Vec::new();
        let mut before: Option<Region> = None;
        for place in places {
            let more = variants_of(&self.source, name, *place, &[])
                .map_err(|error| format!("{}: {error}", self.source.name))?;
            // A long variant is at each place that it reaches, but it counts only once.
            let new = |variant: &Variant| !before.is_some_and(|place| variant.span.overlaps(place));
            found.extend(more.into_iter().filter(new));
            before = Some(*place);
        }
        Ok(found)
    }
}

/// A region with `REACH` more bases on each side.
fn wide(region: Region) -> Region {
    Region::between(
        region.start().saturating_sub(REACH),
        region.end().saturating_add(REACH),
    )
}

/// The places where the other file can have the variants of a file. These are the region, and the
/// surroundings of the start of each variant that begins before it. The other file can have a
/// shorter form of such a variant, which ends before the region.
fn places(mine: &[Variant], around: Region) -> Vec<Region> {
    let starts = mine.iter().map(|variant| variant.span.start());
    let mut places: Vec<Region> = starts
        .filter(|start| *start < around.start())
        .map(|start| wide(Region::between(start, start)))
        .collect();
    places.push(around);
    places.sort_unstable_by_key(|place| place.start());
    let mut joined: Vec<Region> = Vec::with_capacity(places.len());
    for place in places {
        match joined.last_mut() {
            Some(last) if place.start() <= last.end() => *last = last.hull(place),
            _ => joined.push(place),
        }
    }
    joined
}

/// The variants of a region of a variant file, with the fields of some names of a long INFO.
fn variants_of(
    source: &Source,
    contig: &str,
    region: Region,
    names: &[&str],
) -> Result<Vec<Variant>, String> {
    match &source.format {
        Format::Variants(file) => file.variants(source.data(), contig, region, names),
        _ => Ok(Vec::new()),
    }
}

/// The bases of a contig in blocks that stay in memory. A comparison reads many small regions,
/// and each read of a reference file opens the file.
struct Blocks<'a> {
    read: Read<'a>,
    known: HashMap<u64, Vec<u8>>,
    /// The first error of the reference.
    error: Option<String>,
}

impl<'a> Blocks<'a> {
    fn new(read: Read<'a>) -> Self {
        Self {
            read,
            known: HashMap::new(),
            error: None,
        }
    }

    /// The bases of a region. Nothing when the contig ends before the region does, or after an
    /// error.
    fn bases(&mut self, region: Region) -> Option<Vec<u8>> {
        let mut found = Vec::new();
        let mut start = region.start();
        while start < region.end() {
            let number = start / BLOCK;
            let first = number * BLOCK;
            let end = region.end().min(first.saturating_add(BLOCK));
            let block = self.block(number)?;
            found.extend_from_slice(block.get((start - first) as usize..(end - first) as usize)?);
            start = end;
        }
        Some(found)
    }

    /// The bases of a block. genie reads a block again only after it had to forget the blocks.
    fn block(&mut self, number: u64) -> Option<&[u8]> {
        if self.known.len() >= BLOCKS && !self.known.contains_key(&number) {
            self.known.clear();
        }
        match self.known.entry(number) {
            Entry::Occupied(known) => Some(known.into_mut()),
            Entry::Vacant(free) => {
                let first = number * BLOCK;
                let region = Region::between(first, first.saturating_add(BLOCK));
                match (self.read)(region) {
                    Ok(bases) => Some(free.insert(bases)),
                    Err(error) => {
                        self.error.get_or_insert(error);
                        None
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use std::fmt::Write;
    use std::sync::Arc;

    use genie_core::Region;
    use genie_core::compare::Outcome;
    use genie_formats::fields::{Rule, Test};
    use genie_formats::tabix;

    use super::super::tests::neighbor;
    use super::super::{
        Change, Content, Format, Job, Keep, Source, Track, VariantFile, change, hides, open,
    };
    use super::{BLOCK, BLOCKS, Blocks, COMPARISON, Rival, differences, set};
    use crate::location::Location;
    use crate::reference::Reference;
    use crate::scratch::Scratch;

    fn region(start: u64, end: u64) -> Region {
        Region::new(start, end).unwrap()
    }

    /// A VCF file with one sample. A record has its contig, position, ID, alleles, INFO and
    /// genotype.
    fn calls(records: &[&str]) -> String {
        let mut text = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n".to_owned();
        for record in records {
            let fields: Vec<&str> = record.split(' ').collect();
            let [contig, position, id, reference, alternate, info, genotype] = fields[..] else {
                panic!("{record}");
            };
            let place = [contig, position, id, reference, alternate].join("\t");
            writeln!(text, "{place}\t.\tPASS\t{info}\tGT\t{genotype}").unwrap();
        }
        text
    }

    /// A contig with 100 G, 50 times CA and 300 T, and a contig with 12,000 A.
    fn reference(scratch: &Scratch) -> Arc<Reference> {
        let repeat = ["G".repeat(100), "CA".repeat(50), "T".repeat(300)].concat();
        scratch.reference(&[("chr1", &repeat), ("chr2", &"A".repeat(12_000))])
    }

    /// The tracks of files with these records. The first track has the ID 1.
    fn tracks(scratch: &Scratch, reference: &Reference, files: &[&[&str]]) -> Vec<Track> {
        let files = files.iter().zip(1..);
        files
            .map(|(records, id)| {
                let path = scratch.file(&format!("{id}.vcf"), calls(records));
                Track::new(id, Arc::new(open(path).unwrap()), &reference.assembly)
            })
            .collect()
    }

    /// The IDs and the outcomes of the variants that a load of the first track gives.
    fn outcomes(
        tracks: &[Track],
        reference: &Reference,
        (contig, region): (usize, Region),
    ) -> Vec<(String, Option<Outcome>)> {
        let place = (&reference.assembly, contig);
        let job = Job::of(tracks, &tracks[0], place, (region.len(), 1)).unwrap();
        let loaded = job.load(reference, region).unwrap();
        let Content::Variants(calls) = &loaded.content else {
            panic!("expected variants");
        };
        let variants = calls.variants.iter();
        variants
            .map(|variant| {
                let found = variant.compared.as_ref();
                (variant.id.clone(), found.map(|found| found.outcome))
            })
            .collect()
    }

    fn against(tracks: &[Track]) -> Vec<Option<u64>> {
        let tracks = tracks.iter();
        tracks.map(|track| track.options.against).collect()
    }

    /// A comparison goes both ways. A track that takes another one frees the track that had it,
    /// and both tracks stop together.
    #[test]
    fn two_tracks_compare_with_each_other() {
        let scratch = Scratch::new("against-pairs");
        let reference = reference(&scratch);
        let mut tracks = tracks(&scratch, &reference, &[&[], &[], &[], &[]]);
        change(&mut tracks, 1, Change::Against(Some(2)));
        change(&mut tracks, 3, Change::Against(Some(4)));
        assert_eq!(against(&tracks), [Some(2), Some(1), Some(4), Some(3)]);
        change(&mut tracks, 1, Change::Against(Some(3)));
        assert_eq!(against(&tracks), [Some(3), None, Some(1), None]);
        for other in [Some(1), Some(9)] {
            change(&mut tracks, 1, Change::Against(other));
            assert_eq!(against(&tracks), [Some(3), None, Some(1), None]);
        }
        change(&mut tracks, 3, Change::Against(None));
        assert_eq!(against(&tracks), [None; 4]);
        change(&mut tracks, 2, Change::Against(Some(4)));
        change(&mut tracks, 4, Change::Remove);
        assert_eq!(against(&tracks), [None; 3]);
        let chain: Location = scratch.file("shift.chain", "").into();
        assert!(tracks[1].wait_for_lift(&chain));
        change(&mut tracks, 1, Change::Against(Some(2)));
        change(&mut tracks, 2, Change::Against(Some(1)));
        assert_eq!(against(&tracks), [None; 3]);
    }

    /// A filter on the outcome stops with the comparison. It stays when the track takes another
    /// file, and the other rules always stay.
    #[test]
    fn filters_on_the_outcome_stop_with_the_comparison() {
        let scratch = Scratch::new("against-rules");
        let reference = reference(&scratch);
        let mut tracks = tracks(&scratch, &reference, &[&[], &[], &[]]);
        let quality = Rule {
            label: "Quality".to_owned(),
            test: Test::AtLeast(20.0),
        };
        change(&mut tracks, 1, Change::Against(Some(2)));
        tracks[0].filter.rules = vec![quality.clone(), differences()];
        change(&mut tracks, 1, Change::Against(Some(3)));
        assert_eq!(tracks[0].filter.rules, [quality.clone(), differences()]);
        change(&mut tracks, 3, Change::Against(None));
        assert_eq!(tracks[0].filter.rules, [quality]);
    }

    /// The other file can write a deletion of a repeat at the other end of the repeat, out of the
    /// view. The names of the contigs can differ too.
    #[test]
    fn variants_get_what_the_other_file_has_for_them() {
        let scratch = Scratch::new("against-outcomes");
        let reference = reference(&scratch);
        let mine = [
            "chr1 90 before G T . 0/1",
            "chr1 198 repeat ACA A . 0/1",
            "chr1 220 other T C . 0/1",
            "chr1 230 alone T G . 0/1",
            "chr2 40 absent A C . 0/1",
        ];
        let theirs = [
            "1 100 start GCA G . 0/1",
            "1 220 other T C . 1/1",
            "1 240 more T G . 0/1",
        ];
        let mut tracks = tracks(&scratch, &reference, &[&mine, &theirs]);
        let found = outcomes(&tracks, &reference, (0, region(150, 250)));
        let plain = ["repeat", "other", "alone"].map(|id| (id.to_owned(), None));
        assert_eq!(found, plain);
        set(&mut tracks, 0, Some(2));
        let found = outcomes(&tracks, &reference, (0, region(150, 250)));
        let expected = [
            ("repeat", Outcome::Shared),
            ("other", Outcome::Genotype),
            ("alone", Outcome::Only),
        ];
        let expected = expected.map(|(id, outcome)| (id.to_owned(), Some(outcome)));
        assert_eq!(found, expected);
        let found = outcomes(&tracks, &reference, (1, region(0, 100)));
        assert_eq!(found, [("absent".to_owned(), Some(Outcome::Only))]);
    }

    /// A view can show the end of a long deletion. The other file can have a shorter form of it,
    /// which starts near the same place and ends far before the view.
    #[test]
    fn long_variants_compare_at_their_starts() {
        let scratch = Scratch::new("against-long");
        let reference = reference(&scratch);
        let mine = [
            "chr2 1001 long A <DEL> SVTYPE=DEL;END=10000 0/1",
            "chr2 3001 far A <DEL> SVTYPE=DEL;END=11000 0/1",
        ];
        let theirs = [
            "chr2 1101 short A <DEL> SVTYPE=DEL;END=8000 0/1",
            "chr2 1201 whole A <DEL> SVTYPE=DEL;END=11500 1/1",
        ];
        let mut tracks = tracks(&scratch, &reference, &[&mine, &theirs]);
        set(&mut tracks, 0, Some(2));
        let found = outcomes(&tracks, &reference, (1, region(9_500, 9_800)));
        let expected = [("long", Outcome::Shared), ("far", Outcome::Only)];
        let expected = expected.map(|(id, outcome)| (id.to_owned(), Some(outcome)));
        assert_eq!(found, expected);
    }

    /// A comparison without the bases of the reference or without the other file would be wrong,
    /// so the load gives the error.
    #[test]
    fn comparisons_fail_with_the_errors_of_their_files() {
        let scratch = Scratch::new("against-errors");
        let reference = reference(&scratch);
        let mine = ["chr1 198 repeat ACA A . 0/1"];
        let theirs = ["chr1 100 start GCA G . 0/1"];
        let mut tracks = tracks(&scratch, &reference, &[&mine, &theirs]);
        set(&mut tracks, 0, Some(2));
        let error = |tracks: &[Track]| {
            let rival = Rival::of(tracks, &tracks[0]).unwrap();
            let place = ("chr1", region(150, 250));
            let mut read = |_: Region| Err("no bases".to_owned());
            let found = rival.variants(&tracks[0].source, place, &[], &mut read);
            found.unwrap_err()
        };
        assert_eq!(error(&tracks), "no bases");
        let gone = Source {
            location: scratch
                .file("2.vcf", "")
                .with_file_name("gone.vcf.gz")
                .into(),
            name: "gone.vcf.gz".to_owned(),
            data: None,
            format: Format::Variants(VariantFile::Indexed {
                index: tabix::Index::default(),
                samples: Vec::new(),
                infos: Vec::new(),
                lengths: Vec::new(),
                layouts: Vec::new(),
            }),
        };
        tracks[1].source = Arc::new(gone);
        let error = error(&tracks);
        assert!(error.starts_with("gone.vcf.gz: "), "{error}");
    }

    /// With a filter that hides the variants of both files, a jump goes to the next difference.
    #[test]
    fn jumps_go_to_the_next_difference() {
        let scratch = Scratch::new("against-jumps");
        let reference = reference(&scratch);
        let mine = [
            "chr1 20 same G T . 0/1",
            "chr1 30 same G T . 0/1",
            "chr1 40 other G T . 0/1",
            "chr2 50 same A T . 0/1",
            "chr2 60 alone A T . 0/1",
        ];
        let theirs = [
            "chr1 20 . G T . 0/1",
            "chr1 30 . G T . 0/1",
            "chr1 40 . G T . 1/1",
            "chr2 50 . A T . 0/1",
        ];
        let mut tracks = tracks(&scratch, &reference, &[&mine, &theirs]);
        set(&mut tracks, 0, Some(2));
        let next = |tracks: &[Track], contig: usize, position: u64| {
            let (track, assembly) = (&tracks[0], &reference.assembly);
            let keep = Keep::of(tracks, track, &reference);
            let (source, names) = (&track.source, &track.contigs);
            neighbor(source, names, assembly, contig, position, true, &keep).unwrap()
        };
        assert_eq!(next(&tracks, 0, 0), Some((0, region(19, 20))));
        tracks[0].filter.rules = vec![differences()];
        assert_eq!(next(&tracks, 0, 0), Some((0, region(39, 40))));
        assert_eq!(next(&tracks, 0, 39), Some((1, region(59, 60))));
        assert_eq!(next(&tracks, 1, 59), None);
        let keep = Keep::of(&tracks, &tracks[0], &reference);
        let source = &tracks[0].source;
        assert!(hides(source, "chr1", region(19, 20), "same", &keep));
        assert!(!hides(source, "chr1", region(39, 40), "other", &keep));
        tracks[0].filter.rules = vec![Rule {
            label: COMPARISON.to_owned(),
            test: Test::Keep("Only here".to_owned()),
        }];
        assert_eq!(next(&tracks, 0, 0), Some((1, region(59, 60))));
    }

    #[test]
    fn regions_over_two_blocks_join_and_each_block_is_read_once() {
        let bases: Vec<u8> = (0..BLOCK + 100).map(|at| b'A' + (at % 23) as u8).collect();
        let part = |region: Region| &bases[region.start() as usize..region.end() as usize];
        let mut asked = Vec::new();
        {
            let mut read = |region: Region| {
                asked.push(region);
                Ok(part(region.clamp_to(bases.len() as u64)).to_vec())
            };
            let mut blocks = Blocks::new(&mut read);
            let edge = region(BLOCK - 5, BLOCK + 5);
            assert_eq!(blocks.bases(edge).as_deref(), Some(part(edge)));
            assert_eq!(blocks.bases(region(3, 3)), Some(Vec::new()));
            let last = region(BLOCK + 90, BLOCK + 100);
            assert_eq!(blocks.bases(last).as_deref(), Some(part(last)));
            assert_eq!(blocks.bases(region(BLOCK + 90, BLOCK + 101)), None);
            assert_eq!(blocks.error, None);
        }
        assert_eq!(asked, [region(0, BLOCK), region(BLOCK, 2 * BLOCK)]);
    }

    /// A jump can read a whole chromosome, so only the last blocks stay in memory.
    #[test]
    fn blocks_do_not_fill_the_memory() {
        let mut reads = 0;
        {
            let mut read = |_: Region| {
                reads += 1;
                Ok(b"A".to_vec())
            };
            let mut blocks = Blocks::new(&mut read);
            let first = |number: u64| region(number * BLOCK, number * BLOCK + 1);
            for number in (0..=BLOCKS as u64).chain([0, 0]) {
                assert_eq!(blocks.bases(first(number)), Some(b"A".to_vec()));
                assert!(blocks.known.len() <= BLOCKS);
            }
        }
        assert_eq!(reads, BLOCKS + 2);
    }

    #[test]
    fn the_first_error_of_the_reference_stays() {
        let mut reads = 0;
        let mut read = |_: Region| {
            reads += 1;
            Err(format!("error {reads}"))
        };
        let mut blocks = Blocks::new(&mut read);
        assert_eq!(blocks.bases(region(0, 10)), None);
        assert_eq!(blocks.bases(region(0, 10)), None);
        assert_eq!(blocks.error.as_deref(), Some("error 1"));
    }
}
