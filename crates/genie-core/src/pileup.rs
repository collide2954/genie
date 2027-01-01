use std::collections::HashMap;

use crate::alignment::{Alignment, Gap, Op, Pairing, Parts};
use crate::{Region, Strand};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Read {
    pub alignment: Alignment,
    pub parts: Parts,
    pub extent: Region,
    pub pairing: Pairing,
}

impl Read {
    pub fn new(alignment: Alignment, reference: &[u8], offset: u64, clips: bool) -> Self {
        let mut parts = alignment.parts(reference, offset);
        let mut extent = alignment.span();
        if clips {
            for clip in &parts.clips {
                extent = extent.hull(Region::between(clip.position, clip.position + 1));
            }
        } else {
            parts.clips.clear();
        }
        Self {
            alignment,
            parts,
            extent,
            pairing: Pairing::Normal,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Coverage {
    region: Region,
    counts: Vec<[u32; 5]>,
}

impl Coverage {
    pub fn new(region: Region) -> Self {
        Self {
            region,
            counts: vec![[0; 5]; region.len() as usize],
        }
    }

    /// Coverage with the counts of the bases at each place of a region, as `counts` gives them.
    /// Nothing when the counts are not one for each place.
    pub fn with_counts(region: Region, counts: Vec<[u32; 5]>) -> Option<Self> {
        (counts.len() as u64 == region.len()).then_some(Self { region, counts })
    }

    pub fn region(&self) -> Region {
        self.region
    }

    /// Counts the aligned bases of a read in the region. Only the part of each operation in the
    /// region counts, so a long operation takes no longer than a short one.
    pub fn add(&mut self, alignment: &Alignment) {
        let (mut position, mut index) = (alignment.start, 0_usize);
        for &(op, length) in &alignment.cigar {
            if matches!(op, Op::Match | Op::Equal | Op::Diff) {
                let from = position.max(self.region.start());
                let to = (position + u64::from(length)).min(self.region.end());
                for at in from..to {
                    let step = (at - position) as usize;
                    let base = alignment.bases.get(index + step).copied().unwrap_or(b'N');
                    self.counts[(at - self.region.start()) as usize][bucket(base)] += 1;
                }
            }
            if op.consumes_reference() {
                position += u64::from(length);
            }
            if op.consumes_read() {
                index += length as usize;
            }
        }
    }

    pub fn counts(&self, position: u64) -> Option<[u32; 5]> {
        self.slot(position).map(|slot| self.counts[slot])
    }

    /// The reads that have a base at a place.
    pub fn count(&self, position: u64, base: u8) -> Option<u32> {
        self.counts(position).map(|counts| counts[bucket(base)])
    }

    pub fn depth(&self, position: u64) -> u32 {
        self.counts(position)
            .map_or(0, |counts| counts.iter().sum())
    }

    fn slot(&self, position: u64) -> Option<usize> {
        self.region
            .contains(position)
            .then(|| (position - self.region.start()) as usize)
    }
}

/// Keeps up to `limit` of the items that start in each window of `window` bases, as IGV keeps
/// reads. The items come in the order of their starts. A window keeps a random sample of its
/// items, the same each time.
#[derive(Debug)]
pub struct Sampler<T = Alignment> {
    window: u64,
    limit: usize,
    bucket: Option<u64>,
    seen: usize,
    state: u64,
    sample: Vec<(usize, T)>,
    kept: Vec<T>,
    /// The windows where the sampler left items out, with the number of those items.
    left: Vec<(Region, u32)>,
}

impl Sampler<Alignment> {
    pub fn push(&mut self, alignment: Alignment) {
        let start = alignment.start;
        self.push_at(start, alignment);
    }
}

impl<T> Sampler<T> {
    pub fn new(window: u64, limit: usize) -> Self {
        Self {
            window: window.max(1),
            limit,
            bucket: None,
            seen: 0,
            state: 1,
            sample: Vec::new(),
            kept: Vec::new(),
            left: Vec::new(),
        }
    }

    /// Adds an item that starts at a place.
    pub fn push_at(&mut self, start: u64, item: T) {
        let bucket = start / self.window;
        if self.bucket != Some(bucket) {
            self.flush();
            self.bucket = Some(bucket);
            self.state = bucket.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        }
        if self.sample.len() < self.limit {
            self.sample.push((self.seen, item));
        } else {
            self.state ^= self.state << 13;
            self.state ^= self.state >> 7;
            self.state ^= self.state << 17;
            let pick = (self.state % (self.seen as u64 + 1)) as usize;
            if pick < self.limit {
                self.sample[pick] = (self.seen, item);
            }
        }
        self.seen += 1;
    }

    pub fn held(&self) -> usize {
        self.sample.len() + self.kept.len()
    }

    pub fn finish(self) -> Vec<T> {
        self.finish_with_left().0
    }

    /// The items that the sampler keeps, and the windows where it left items out with the number
    /// of those items.
    pub fn finish_with_left(mut self) -> (Vec<T>, Vec<(Region, u32)>) {
        self.flush();
        (self.kept, self.left)
    }

    fn flush(&mut self) {
        if let Some(bucket) = self.bucket
            && self.seen > self.sample.len()
        {
            let start = bucket.saturating_mul(self.window);
            let count = u32::try_from(self.seen - self.sample.len()).unwrap_or(u32::MAX);
            let window = Region::between(start, start.saturating_add(self.window));
            self.left.push((window, count));
        }
        self.sample.sort_unstable_by_key(|(seen, _)| *seen);
        self.kept
            .extend(self.sample.drain(..).map(|(_, item)| item));
        self.seen = 0;
    }
}

fn bucket(base: u8) -> usize {
    match base.to_ascii_uppercase() {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

fn key(read: &Read, position: u64) -> (u8, u8) {
    let parts = &read.parts;
    if let Some(mismatch) = parts
        .mismatches
        .iter()
        .find(|mismatch| mismatch.position == position)
    {
        return (0, bucket(mismatch.base) as u8);
    }
    if parts
        .gaps
        .iter()
        .any(|(gap, kind)| *kind == Gap::Deletion && gap.contains(position))
    {
        return (1, 0);
    }
    if parts.blocks.iter().any(|block| block.contains(position)) {
        return (2, 0);
    }
    (3, 0)
}

pub fn sort_rows(reads: &[Read], rows: &[usize], starts: &[usize], position: u64) -> Vec<usize> {
    let count = rows.iter().max().map_or(0, |row| row + 1);
    let mut keys = vec![(3, 0); count];
    for (read, &row) in reads.iter().zip(rows) {
        if read.extent.contains(position) {
            keys[row] = keys[row].min(key(read, position));
        }
    }
    let group = |row: usize| starts.partition_point(|start| *start <= row);
    let mut order: Vec<usize> = (0..count).collect();
    order.sort_by_key(|&row| (group(row), keys[row]));
    let mut placed = vec![0; count];
    for (new, &old) in order.iter().enumerate() {
        placed[old] = new;
    }
    rows.iter().map(|&row| placed[row]).collect()
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Junction {
    pub span: Region,
    pub count: u32,
    pub strand: Strand,
}

#[derive(Debug, Default)]
pub struct Junctions {
    found: HashMap<(u64, u64), (u32, Strand)>,
}

impl Junctions {
    pub fn add(&mut self, alignment: &Alignment) {
        let mut position = alignment.start;
        let mut splice = None;
        for &(op, length) in &alignment.cigar {
            let length = u64::from(length);
            if op == Op::Skip {
                let strand = *splice.get_or_insert_with(|| alignment.splice_strand());
                let entry = self
                    .found
                    .entry((position, position + length))
                    .or_insert((0, Strand::Unknown));
                entry.0 += 1;
                if entry.1 == Strand::Unknown {
                    entry.1 = strand;
                }
            }
            if op.consumes_reference() {
                position += length;
            }
        }
    }

    pub fn finish(self) -> Vec<Junction> {
        let mut found: Vec<Junction> = self
            .found
            .into_iter()
            .map(|((start, end), (count, strand))| Junction {
                span: Region::between(start, end),
                count,
                strand,
            })
            .collect();
        found.sort_unstable_by_key(|junction| (junction.span.start(), junction.span.end()));
        found
    }
}

pub fn motif_strand(reference: &[u8], offset: u64, intron: Region) -> Strand {
    let pair = |at: u64| -> Option<[u8; 2]> {
        let index = usize::try_from(at.checked_sub(offset)?).ok()?;
        let bases = reference.get(index..index.checked_add(2)?)?;
        Some([bases[0].to_ascii_uppercase(), bases[1].to_ascii_uppercase()])
    };
    let donor = pair(intron.start());
    let acceptor = intron.end().checked_sub(2).and_then(pair);
    match (donor, acceptor) {
        (Some(donor), Some(acceptor)) => match (&donor, &acceptor) {
            (b"GT" | b"GC", b"AG") | (b"AT", b"AC") => Strand::Forward,
            (b"CT", b"AC" | b"GC") | (b"GT", b"AT") => Strand::Reverse,
            _ => Strand::Unknown,
        },
        _ => Strand::Unknown,
    }
}

#[cfg(test)]
mod tests {
    use super::{Coverage, Junction, Junctions, Read, Sampler, motif_strand, sort_rows};
    use crate::alignment::{Alignment, Op, REVERSE};
    use crate::{Region, Strand};

    #[test]
    fn junctions_count_every_read_that_skips() {
        let spliced = |start: u64, xs: Option<Strand>| {
            let mut alignment = read(
                start,
                vec![(Op::Match, 10), (Op::Skip, 100), (Op::Match, 10)],
                &[b'A'; 20],
            );
            alignment.tags.xs = xs;
            alignment
        };
        let mut junctions = Junctions::default();
        junctions.add(&spliced(0, None));
        junctions.add(&spliced(0, Some(Strand::Reverse)));
        junctions.add(&spliced(5, Some(Strand::Forward)));
        let mut minimap = read(
            300,
            vec![
                (Op::Match, 5),
                (Op::Skip, 50),
                (Op::Match, 5),
                (Op::Skip, 20),
                (Op::Match, 5),
            ],
            &[b'A'; 15],
        );
        minimap.flags = REVERSE;
        minimap.tags.ts = Some(Strand::Forward);
        junctions.add(&minimap);
        junctions.add(&read(500, vec![(Op::Match, 10)], &[b'A'; 10]));
        let junction = |start, end, count, strand| Junction {
            span: Region::between(start, end),
            count,
            strand,
        };
        assert_eq!(
            junctions.finish(),
            [
                junction(10, 110, 2, Strand::Reverse),
                junction(15, 115, 1, Strand::Forward),
                junction(305, 355, 1, Strand::Reverse),
                junction(360, 380, 1, Strand::Reverse),
            ]
        );
    }

    #[test]
    fn splice_motifs_give_the_strand() {
        let mut reference = vec![b'A'; 80];
        for (at, text) in [
            (5, &b"gt"[..]),
            (13, b"ag"),
            (20, b"CT"),
            (28, b"AC"),
            (35, b"GC"),
            (43, b"AG"),
            (50, b"GT"),
            (58, b"AT"),
            (65, b"GG"),
            (73, b"CC"),
        ] {
            reference[at..at + 2].copy_from_slice(text);
        }
        let strand = |start, end| motif_strand(&reference, 100, Region::between(start, end));
        assert_eq!(strand(105, 115), Strand::Forward);
        assert_eq!(strand(120, 130), Strand::Reverse);
        assert_eq!(strand(135, 145), Strand::Forward);
        assert_eq!(strand(150, 160), Strand::Reverse);
        assert_eq!(strand(165, 175), Strand::Unknown);
        assert_eq!(strand(170, 190), Strand::Unknown);
        assert_eq!(strand(90, 110), Strand::Unknown);
    }

    #[test]
    fn sorting_puts_mismatches_first_then_deletions_then_reference() {
        let reference = [b'A'; 100];
        let read = |start, cigar, bases: &[u8]| {
            Read::new(self::read(start, cigar, bases), &reference, 0, false)
        };
        let reads = [
            read(10, vec![(Op::Match, 10)], b"AAAAAAAAAA"),
            read(10, vec![(Op::Match, 10)], b"AAAAAGAAAA"),
            read(
                10,
                vec![(Op::Match, 4), (Op::Deletion, 2), (Op::Match, 4)],
                b"AAAAAAAA",
            ),
            read(30, vec![(Op::Match, 10)], b"AAAAAAAAAA"),
            read(12, vec![(Op::Match, 6)], b"AAACAA"),
            read(40, vec![(Op::Match, 10)], b"AAAAAAAAAA"),
        ];
        let rows = [0, 1, 2, 3, 4, 3];
        assert_eq!(sort_rows(&reads, &rows, &[], 15), [3, 1, 2, 4, 0, 4]);
        assert_eq!(sort_rows(&reads, &rows, &[], 90), rows);
        assert_eq!(sort_rows(&reads, &rows, &[], 11), rows, "no deletion here");
        assert_eq!(sort_rows(&reads, &rows, &[0, 2], 15), [1, 0, 3, 4, 2, 4]);
    }

    fn region(start: u64, end: u64) -> Region {
        Region::new(start, end).unwrap()
    }

    fn read(start: u64, cigar: Vec<(Op, u32)>, bases: &[u8]) -> Alignment {
        Alignment {
            name: format!("r{start}"),
            start,
            flags: 0,
            mapq: 60,
            cigar,
            bases: bases.to_vec(),
            qualities: Vec::new(),
            mate: None,
            tags: crate::alignment::Tags::default(),
        }
    }

    #[test]
    fn counts_aligned_bases_inside_the_region() {
        let mut coverage = Coverage::new(region(100, 110));
        coverage.add(&read(98, vec![(Op::Match, 4)], b"ACGT"));
        coverage.add(&read(
            100,
            vec![(Op::Match, 2), (Op::Deletion, 2), (Op::Match, 2)],
            b"AAGG",
        ));
        coverage.add(&read(104, vec![(Op::SoftClip, 1), (Op::Match, 2)], b"TCC"));
        assert_eq!(coverage.depth(100), 2);
        assert_eq!(coverage.counts(100), Some([1, 0, 1, 0, 0]));
        assert_eq!(coverage.depth(102), 0);
        assert_eq!(coverage.counts(104), Some([0, 1, 1, 0, 0]));
        assert_eq!(coverage.counts(110), None);
        assert_eq!(coverage.depth(99), 0);
    }

    #[test]
    fn coverage_walks_only_the_bases_in_its_region() {
        let mut coverage = Coverage::new(region(100, 110));
        let started = std::time::Instant::now();
        let long = vec![(Op::Match, 3_000_000_000)];
        coverage.add(&read(95, long, b"ACGTACGTACGTACGT"));
        assert!(started.elapsed() < std::time::Duration::from_secs(1));
        assert_eq!(coverage.counts(100), Some([0, 1, 0, 0, 0]));
        assert_eq!(coverage.counts(109), Some([0, 0, 1, 0, 0]));
        assert_eq!(coverage.depth(105), 1);
    }

    #[test]
    fn reads_reach_over_clips_only_when_shown() {
        let cigar = vec![(Op::SoftClip, 2), (Op::Match, 3), (Op::SoftClip, 1)];
        let alignment = read(100, cigar, b"ACGTAC");
        let shown = Read::new(alignment.clone(), b"", 0, true);
        assert_eq!(shown.extent, region(98, 104));
        assert_eq!(shown.parts.clips.len(), 3);
        let hidden = Read::new(alignment, b"", 0, false);
        assert_eq!(hidden.extent, region(100, 103));
        assert_eq!(hidden.parts.clips.len(), 0);
    }

    #[test]
    fn reads_without_bases_count_as_unknown() {
        let mut coverage = Coverage::new(region(0, 4));
        coverage.add(&read(0, vec![(Op::Match, 2)], b""));
        assert_eq!(coverage.counts(1), Some([0, 0, 0, 0, 1]));
    }

    fn downsample(reads: Vec<Alignment>) -> Vec<Alignment> {
        let mut sampler = Sampler::new(50, 100);
        for read in reads {
            sampler.push(read);
        }
        sampler.finish()
    }

    #[test]
    fn downsampling_keeps_windows_under_the_limit() {
        let reads: Vec<Alignment> = (0..5)
            .map(|index| read(index * 10, vec![(Op::Match, 10)], b""))
            .collect();
        assert_eq!(downsample(reads.clone()), reads);
    }

    #[test]
    fn downsampling_caps_each_window_and_keeps_order() {
        let reads: Vec<Alignment> = (0..300)
            .map(|index| read(index / 3, vec![(Op::Match, 10)], b""))
            .collect();
        let kept = downsample(reads.clone());
        assert_eq!(kept.len(), 200);
        assert!(kept.windows(2).all(|pair| pair[0].start <= pair[1].start));
        assert_eq!(kept.iter().filter(|read| read.start < 50).count(), 100);
        assert_eq!(downsample(reads), kept);
    }

    #[test]
    fn downsampling_counts_the_reads_that_it_leaves_out_in_each_window() {
        let mut sampler = Sampler::new(50, 100);
        for index in 0..300_u64 {
            sampler.push_at(index / 3, index);
        }
        let (kept, left) = sampler.finish_with_left();
        assert_eq!(kept.len(), 200);
        assert_eq!(left, [(region(0, 50), 50), (region(50, 100), 50)]);
        let mut under = Sampler::new(50, 100);
        under.push_at(10, "one");
        assert_eq!(under.finish_with_left(), (vec!["one"], Vec::new()));
    }

    /// Each letter has its own count, in lower case too. Other letters count as N.
    #[test]
    fn coverage_counts_the_reads_with_a_base() {
        let counts = vec![[1, 2, 3, 4, 5]];
        let coverage = Coverage::with_counts(region(7, 8), counts).unwrap();
        let count = |base| coverage.count(7, base);
        assert_eq!(b"ACGTN".map(count), [1, 2, 3, 4, 5].map(Some));
        assert_eq!(b"acgtR".map(count), [1, 2, 3, 4, 5].map(Some));
        assert_eq!(coverage.count(8, b'A'), None);
    }

    #[test]
    fn coverage_takes_the_counts_of_each_place_of_its_region() {
        let counts = vec![[1, 0, 0, 0, 0], [0, 2, 0, 1, 0]];
        let coverage = Coverage::with_counts(region(10, 12), counts).unwrap();
        assert_eq!(coverage.depth(11), 3);
        assert_eq!(coverage.counts(10), Some([1, 0, 0, 0, 0]));
        assert!(Coverage::with_counts(region(10, 13), vec![[0; 5]]).is_none());
    }

    #[test]
    fn downsampling_holds_one_sample_for_each_window() {
        let mut sampler = Sampler::new(50, 100);
        for index in 0..10_000 {
            sampler.push(read(index / 100, vec![(Op::Match, 10)], b""));
            assert!(sampler.held() <= 200, "{}", sampler.held());
        }
        assert_eq!(sampler.finish().len(), 200);
    }

    /// A window of a track shows the same reads each time, and the next window has other places.
    /// The picks are those of the generator xorshift64 with the shifts 13, 7 and 17, from a
    /// separate calculation.
    #[test]
    fn the_picks_of_a_window_are_the_same_each_time() {
        let picks = |start: u64| {
            let mut sampler = Sampler::new(10, 6);
            for item in 0..40 {
                sampler.push_at(start, item);
            }
            sampler.finish()
        };
        assert_eq!(picks(5), [2, 4, 12, 22, 33, 35]);
        assert_eq!(picks(15), [12, 18, 30, 31, 32, 37]);
        assert_eq!(picks(25), [4, 7, 12, 15, 27, 38]);
    }

    #[test]
    fn samplers_hold_the_items_of_all_windows() {
        let mut sampler = Sampler::new(10, 2);
        assert_eq!(sampler.held(), 0);
        for (start, held) in [(0, 1), (1, 2), (2, 2), (10, 3), (11, 4), (12, 4), (25, 5)] {
            sampler.push_at(start, start);
            assert_eq!(sampler.held(), held, "{start}");
        }
    }
}
