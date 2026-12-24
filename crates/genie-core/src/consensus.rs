//! The consensus of some reads is the sequence that most of them have. So the reads of one
//! haplotype, or of one allele of a repeat, give the sequence of that haplotype or allele.

use std::collections::BTreeMap;

use crate::Region;
use crate::alignment::{Alignment, Op, partners};

/// The fewest reads that give a base of the consensus of a region.
pub const LEAST_READS: u32 = 3;
/// The fewest bases of an insertion that reads can have at different places. An aligner puts such
/// an insertion at another place of a repeat in each read.
const LONG: usize = 10;
/// The most bases between the places of one long insertion in two reads.
const NEAR: u64 = 50;
/// The most sequences that vote on a consensus. They are the nearest to the middle length.
const MOST_VOTES: usize = 30;
/// The most times that the votes make a sequence better.
const ROUNDS: usize = 4;
/// The most differences of a sequence that votes on a consensus.
const MOST_DIFFERENCES: usize = 1_000;

const BASES: &[u8; 4] = b"ACGT";
/// The place of a deletion in the votes, after the four bases.
const GONE: usize = 4;
/// The number of reads with A, C, G, T and a deletion.
pub type Votes = [u32; 5];
/// The quality of a base in an alignment of a consensus. It is high for a base that three quarters
/// of the reads or more have, and low for another base, which so shows pale.
const QUALITIES: (u8, u8) = (60, 10);

/// What most of the reads have at a place of the reference.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Call {
    Base(u8),
    Deletion,
    /// Too few reads, or no base that more than half of the reads have.
    Unknown,
}

/// The call at a place of the reference, with the votes of the reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Place {
    pub call: Call,
    pub votes: Votes,
}

impl Place {
    /// All reads at the place.
    pub fn reads(self) -> u32 {
        self.votes.iter().sum()
    }

    /// The reads that have the base, or the deletion, with the most votes.
    pub fn agree(self) -> u32 {
        most(&self.votes).1
    }
}

/// Bases that most of the reads have before a position of the reference, with the reads that have
/// them and all reads.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Insertion {
    pub position: u64,
    pub bases: Vec<u8>,
    pub agree: u32,
    pub reads: u32,
}

/// The consensus of reads in a region of the reference.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Consensus {
    pub region: Region,
    pub places: Vec<Place>,
    /// The insertions in the order of their positions.
    pub insertions: Vec<Insertion>,
}

/// A part of a consensus that differs from the reference. An insertion has an empty span, and a
/// deletion has no bases.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Difference {
    pub span: Region,
    pub bases: Vec<u8>,
    pub agree: u32,
    pub reads: u32,
}

impl Difference {
    /// The position from 1, the bases of the reference and the bases of the consensus, as a VCF
    /// file has them. An insertion and a deletion also have the base before them. At the start of
    /// a contig they have the base after them. `base` gives the bases of the reference.
    pub fn alleles(&self, base: impl Fn(u64) -> u8) -> (u64, String, String) {
        let base = |position: u64| char::from(base(position).to_ascii_uppercase());
        let reference: String = (self.span.start()..self.span.end()).map(base).collect();
        let own = String::from_utf8_lossy(&self.bases).into_owned();
        let start = self.span.start();
        if !reference.is_empty() && !own.is_empty() {
            return (start + 1, reference, own);
        }
        if start == 0 {
            let after = base(self.span.end());
            return (1, format!("{reference}{after}"), format!("{own}{after}"));
        }
        let before = base(start - 1);
        (
            start,
            format!("{before}{reference}"),
            format!("{before}{own}"),
        )
    }
}

fn code(base: u8) -> Option<usize> {
    let base = base.to_ascii_uppercase();
    BASES.iter().position(|&known| known == base)
}

/// The place with the most votes, and its votes.
fn most(votes: &Votes) -> (usize, u32) {
    let votes = votes.iter().copied().enumerate();
    votes.max_by_key(|&(_, count)| count).unwrap_or_default()
}

fn place(&votes: &Votes) -> Place {
    let reads: u32 = votes.iter().sum();
    let (best, agree) = most(&votes);
    let call = if reads < LEAST_READS || 2 * agree <= reads {
        Call::Unknown
    } else if best == GONE {
        Call::Deletion
    } else {
        Call::Base(BASES[best])
    };
    Place { call, votes }
}

/// The bases that a read has more than the reference before a position, with the place of the read.
type Inserted<'a> = (u64, usize, &'a [u8]);

/// The votes of reads for the places of a region.
struct Pileup<'a> {
    region: Region,
    votes: Vec<Votes>,
    /// The change of the number of reads that have the base before a place and the base at it.
    spans: Vec<i64>,
    inserted: Vec<Inserted<'a>>,
}

impl<'a> Pileup<'a> {
    fn new(region: Region) -> Self {
        let size = usize::try_from(region.len()).unwrap_or(0);
        Self {
            region,
            votes: vec![Votes::default(); size],
            spans: vec![0; size + 1],
            inserted: Vec::new(),
        }
    }

    fn place(&self, position: u64) -> Option<usize> {
        self.region
            .contains(position)
            .then(|| (position - self.region.start()) as usize)
    }

    /// Counts a part of a read without a skipped region, from its first base to before its last.
    /// The other read of the pair counts the places that it has.
    fn span(&mut self, start: u64, end: u64, other: Option<Region>) {
        let clamp = |position: u64| {
            position.clamp(self.region.start(), self.region.end()) - self.region.start()
        };
        let parts = match other {
            Some(other) => [
                (start + 1, end.min(other.start() + 1)),
                ((start + 1).max(other.end()), end),
            ],
            None => [(start + 1, end), (end, end)],
        };
        for (from, to) in parts {
            let (from, to) = (clamp(from) as usize, clamp(to) as usize);
            self.spans[from] += 1;
            self.spans[to.max(from)] -= 1;
        }
    }

    /// Adds the votes of a read. `other` is the region of the other read of its pair, if that one
    /// has its votes already. The two are one molecule, so the read does not vote again there.
    fn add(&mut self, number: usize, read: &'a Alignment, other: Option<Region>) {
        let is_free = |position: u64| other.is_none_or(|other| !other.contains(position));
        let is_between =
            |at: u64| other.is_some_and(|other| other.start() < at && at < other.end());
        let (mut at, mut query) = (read.start, 0_usize);
        let mut first = at;
        for &(op, length) in &read.cigar {
            let size = length as usize;
            match op {
                Op::Match | Op::Equal | Op::Diff => {
                    let bases = read.bases.get(query..query + size).unwrap_or_default();
                    for (position, &base) in (at..).zip(bases) {
                        if let (Some(place), Some(code)) = (self.place(position), code(base))
                            && is_free(position)
                        {
                            self.votes[place][code] += 1;
                        }
                    }
                }
                Op::Deletion => {
                    for position in at..at + u64::from(length) {
                        if let Some(place) = self.place(position).filter(|_| is_free(position)) {
                            self.votes[place][GONE] += 1;
                        }
                    }
                }
                Op::Insertion if at > first && at > self.region.start() => {
                    if let (Some(_), Some(bases)) =
                        (self.place(at), read.bases.get(query..query + size))
                        && !is_between(at)
                    {
                        self.inserted.push((at, number, bases));
                    }
                }
                Op::Skip => {
                    self.span(first, at, other);
                    first = at + u64::from(length);
                }
                _ => {}
            }
            if op.consumes_reference() {
                at += u64::from(length);
            }
            if matches!(
                op,
                Op::Match | Op::Equal | Op::Diff | Op::Insertion | Op::SoftClip
            ) {
                query += size;
            }
        }
        self.span(first, at, other);
    }

    /// The insertions that more than half of the reads over their position have. Short ones have
    /// one position in all reads. Long ones can have positions that are near.
    fn insertions(&mut self) -> Vec<Insertion> {
        let mut total = 0;
        let spans: Vec<i64> = self
            .spans
            .iter()
            .map(|change| {
                total += change;
                total
            })
            .collect();
        self.inserted
            .sort_by_key(|&(position, read, _)| (position, read));
        let (long, short): (Vec<Inserted<'a>>, Vec<Inserted<'a>>) = self
            .inserted
            .iter()
            .partition(|(_, _, bases)| bases.len() >= LONG);
        let groups = long
            .chunk_by(|a, b| b.0 - a.0 <= NEAR)
            .chain(short.chunk_by(|a, b| a.0 == b.0));
        let mut found: Vec<Insertion> = groups
            .filter_map(|group| {
                let position = group[(group.len() - 1) / 2].0;
                // An aligner can break one insertion of a read in parts.
                let mut parts: BTreeMap<usize, Vec<u8>> = BTreeMap::new();
                for &(_, read, bases) in group {
                    parts.entry(read).or_default().extend(bases);
                }
                let agree = u32::try_from(parts.len()).ok()?;
                let reads = u32::try_from(spans[self.place(position)?]).ok()?.max(agree);
                if agree < LEAST_READS || 2 * agree <= reads {
                    return None;
                }
                let sequences: Vec<&[u8]> = parts.values().map(Vec::as_slice).collect();
                Some(Insertion {
                    position,
                    bases: of_sequences(&sequences),
                    agree,
                    reads,
                })
            })
            .collect();
        found.sort_by_key(|insertion| insertion.position);
        found
    }
}

impl Consensus {
    /// The consensus of reads in a region. A base or a deletion needs `LEAST_READS` reads and more
    /// than half of the reads at its place. A region that a read skips, as an intron, gives no
    /// vote. The two reads of a pair have one vote where they overlap.
    pub fn new<'a>(reads: impl IntoIterator<Item = &'a Alignment>, region: Region) -> Self {
        let reads = reads.into_iter().filter(|read| !read.bases.is_empty());
        let reads: Vec<&Alignment> = reads.collect();
        let partners = partners(&reads);
        let mut pileup = Pileup::new(region);
        for (number, read) in reads.iter().enumerate() {
            let other = partners[number].filter(|other| *other < number);
            pileup.add(number, read, other.map(|other| reads[other].span()));
        }
        Self {
            region,
            places: pileup.votes.iter().map(place).collect(),
            insertions: pileup.insertions(),
        }
    }

    /// The places of a part of the region, with the insertions before each.
    fn within(&self, part: Region) -> impl Iterator<Item = (u64, Place, &[u8])> {
        let part = Region::between(
            part.start().clamp(self.region.start(), self.region.end()),
            part.end().clamp(self.region.start(), self.region.end()),
        );
        let mut next = self
            .insertions
            .partition_point(|insertion| insertion.position <= part.start());
        (part.start()..part.end()).map(move |position| {
            let mut bases: &[u8] = &[];
            while let Some(insertion) = self.insertions.get(next)
                && insertion.position == position
            {
                bases = &insertion.bases;
                next += 1;
            }
            let place = self.places[(position - self.region.start()) as usize];
            (position, place, bases)
        })
    }

    /// The bases of the consensus in a part of its region. A place without a call is N.
    pub fn sequence(&self, part: Region) -> Vec<u8> {
        let mut found = Vec::new();
        for (_, place, inserted) in self.within(part) {
            found.extend(inserted);
            match place.call {
                Call::Base(base) => found.push(base),
                Call::Unknown => found.push(b'N'),
                Call::Deletion => {}
            }
        }
        found
    }

    /// The consensus as alignments to the reference, one for each part of the region with
    /// `LEAST_READS` reads or more. They show in a lane as reads do. A place without a call is N.
    pub fn alignments(&self, name: &str) -> Vec<Alignment> {
        let mut found: Vec<Alignment> = Vec::new();
        let mut open = false;
        for (position, place, inserted) in self.within(self.region) {
            let (agree, reads) = (place.agree(), place.reads());
            if reads < LEAST_READS {
                open = false;
                continue;
            }
            if !open {
                open = true;
                found.push(Alignment {
                    name: name.to_owned(),
                    start: position,
                    flags: 0,
                    mapq: 60,
                    cigar: Vec::new(),
                    bases: Vec::new(),
                    qualities: Vec::new(),
                    mate: None,
                    tags: crate::alignment::Tags::default(),
                });
            }
            let Some(read) = found.last_mut() else {
                continue;
            };
            let mut step = |op: Op, length: u32| match read.cigar.last_mut() {
                Some((last, count)) if *last == op => *count += length,
                _ => read.cigar.push((op, length)),
            };
            if !inserted.is_empty() && position > read.start {
                step(Op::Insertion, u32::try_from(inserted.len()).unwrap_or(0));
                read.bases.extend(inserted);
                read.qualities.resize(read.bases.len(), QUALITIES.0);
            }
            let base = match place.call {
                Call::Deletion => {
                    step(Op::Deletion, 1);
                    continue;
                }
                Call::Base(base) => base,
                Call::Unknown => b'N',
            };
            step(Op::Match, 1);
            read.bases.push(base);
            read.qualities.push(if 4 * agree >= 3 * reads {
                QUALITIES.0
            } else {
                QUALITIES.1
            });
        }
        found
    }

    /// The parts of the consensus that differ from the bases of the reference, which start at
    /// `offset`. A place where the reference has N, or no base, has no other base. Deleted bases
    /// that are neighbors are one deletion, with the reads of its first base.
    pub fn differences(&self, reference: &[u8], offset: u64) -> Vec<Difference> {
        let differs = |position: u64, base: u8| {
            let at = position.checked_sub(offset);
            let known = at.and_then(|at| reference.get(usize::try_from(at).ok()?));
            known.is_some_and(|known| ![base, b'N'].contains(&known.to_ascii_uppercase()))
        };
        let mut found: Vec<Difference> = Vec::new();
        let mut deleted = false;
        let mut insertions = self.insertions.iter().peekable();
        for (position, place) in (self.region.start()..).zip(&self.places) {
            while let Some(insertion) = insertions.next_if(|next| next.position == position) {
                found.push(Difference {
                    span: Region::between(position, position),
                    bases: insertion.bases.clone(),
                    agree: insertion.agree,
                    reads: insertion.reads,
                });
                deleted = false;
            }
            let span = Region::between(position, position + 1);
            let mut add = |bases: Vec<u8>| {
                found.push(Difference {
                    span,
                    bases,
                    agree: place.agree(),
                    reads: place.reads(),
                });
            };
            match place.call {
                Call::Deletion if deleted => {
                    if let Some(last) = found.last_mut() {
                        last.span = last.span.hull(span);
                    }
                }
                Call::Deletion => add(Vec::new()),
                Call::Base(base) if differs(position, base) => add(vec![base]),
                _ => {}
            }
            deleted = place.call == Call::Deletion;
        }
        found
    }
}

/// A step of the alignment of a sequence to another one. A base pairs with a base, is missing in
/// the sequence, or is extra in it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Step {
    Pair,
    Missing,
    Extra,
}

/// The table of the alignment of `other` to `own`. For a number of differences and a diagonal, it
/// has the furthest place in `other` that the alignment gets to. The diagonal of two places is
/// the place in `other` less the place in `own`. The row of a number of differences has the
/// diagonals from that number below 0 to that number above 0.
struct Fronts<'a> {
    own: &'a [u8],
    other: &'a [u8],
    places: Vec<Option<u32>>,
}

impl Fronts<'_> {
    fn before(&self, differences: usize, diagonal: isize) -> Option<usize> {
        let last = differences - 1;
        if diagonal.unsigned_abs() > last {
            return None;
        }
        let at = last * last + diagonal.checked_add_unsigned(last)?.cast_unsigned();
        self.places[at].map(|place| place as usize)
    }

    /// The furthest place in `other` after one more difference, and the step to it.
    fn step(&self, differences: usize, diagonal: isize) -> Option<(usize, Step)> {
        let own = |to: usize, diagonal: isize| to.checked_add_signed(-diagonal);
        let (size, most) = (self.own.len(), self.other.len());
        let pair = self
            .before(differences, diagonal)
            .filter(|&to| to < most && own(to, diagonal).is_some_and(|place| place < size))
            .map(|to| (to + 1, Step::Pair));
        let missing = self
            .before(differences, diagonal + 1)
            .filter(|&to| own(to, diagonal + 1).is_some_and(|place| place < size))
            .map(|to| (to, Step::Missing));
        let extra = self
            .before(differences, diagonal - 1)
            .filter(|&to| to < most)
            .map(|to| (to + 1, Step::Extra));
        let mut best = pair;
        for next in [missing, extra] {
            if next.map(|(to, _)| to) > best.map(|(to, _)| to) {
                best = next;
            }
        }
        best
    }

    /// The place after the equal bases that follow a place in `other`.
    fn extended(&self, to: usize, diagonal: isize) -> usize {
        let Some(place) = to.checked_add_signed(-diagonal) else {
            return to;
        };
        let equal = self.own[place..].iter().zip(&self.other[to..]);
        to + equal.take_while(|(a, b)| a == b).count()
    }
}

/// The steps of the alignment of `other` to `own` with the fewest differences. A gap in a repeat
/// goes to the end of the repeat, so that all sequences have it at one place. Nothing for more
/// than `MOST_DIFFERENCES` differences.
pub(crate) fn steps(own: &[u8], other: &[u8]) -> Option<Vec<Step>> {
    let mut fronts = Fronts {
        own,
        other,
        places: Vec::new(),
    };
    let first = fronts.extended(0, 0);
    fronts.places.push(u32::try_from(first).ok());
    let goal = other.len().cast_signed() - own.len().cast_signed();
    let mut differences = 0;
    while fronts.before(differences + 1, goal) != Some(other.len()) {
        differences += 1;
        if differences > MOST_DIFFERENCES {
            return None;
        }
        let far = differences.cast_signed();
        for diagonal in -far..=far {
            let to = fronts
                .step(differences, diagonal)
                .map(|(to, _)| fronts.extended(to, diagonal));
            fronts.places.push(to.and_then(|to| u32::try_from(to).ok()));
        }
    }
    let (mut diagonal, mut to) = (goal, other.len());
    let mut found = Vec::with_capacity(own.len().max(other.len()));
    while differences > 0 {
        let (start, step) = fronts.step(differences, diagonal)?;
        found.extend(std::iter::repeat_n(Step::Pair, to - start));
        found.push(step);
        (diagonal, to) = match step {
            Step::Pair => (diagonal, start - 1),
            Step::Extra => (diagonal - 1, start - 1),
            Step::Missing => (diagonal + 1, start),
        };
        differences -= 1;
    }
    found.extend(std::iter::repeat_n(Step::Pair, to));
    found.reverse();
    Some(found)
}

/// The sequence with the most votes, and the shortest of those with as many.
fn favorite<'a>(sequences: &[&'a [u8]]) -> &'a [u8] {
    let mut votes: BTreeMap<(usize, &[u8]), usize> = BTreeMap::new();
    for sequence in sequences {
        *votes.entry((sequence.len(), sequence)).or_default() += 1;
    }
    let mut best: (usize, &[u8]) = (0, &[]);
    for ((_, sequence), count) in votes {
        if count > best.0 {
            best = (count, sequence);
        }
    }
    best.1
}

/// A sequence after a vote of the others. At each place it gets what more than half of them have.
fn voted(own: &[u8], others: &[Vec<u8>]) -> Vec<u8> {
    let mut votes = vec![Votes::default(); own.len()];
    let mut inserted: Vec<Vec<&[u8]>> = vec![Vec::new(); own.len() + 1];
    let mut counted = 0;
    for other in others {
        let Some(steps) = steps(own, other) else {
            continue;
        };
        counted += 1;
        let (mut place, mut at) = (0, 0);
        for run in steps.chunk_by(|a, b| a == b) {
            match run[0] {
                Step::Pair => {
                    for (votes, &base) in votes[place..].iter_mut().zip(&other[at..at + run.len()])
                    {
                        if let Some(code) = code(base) {
                            votes[code] += 1;
                        }
                    }
                    place += run.len();
                    at += run.len();
                }
                Step::Missing => {
                    for votes in &mut votes[place..place + run.len()] {
                        votes[GONE] += 1;
                    }
                    place += run.len();
                }
                Step::Extra => {
                    inserted[place].push(&other[at..at + run.len()]);
                    at += run.len();
                }
            }
        }
    }
    let mut found = Vec::with_capacity(own.len());
    for (place, bases) in inserted.iter().enumerate() {
        if 2 * bases.len() > counted {
            found.extend(favorite(bases));
        }
        let Some(&base) = own.get(place) else {
            continue;
        };
        let (best, agree) = most(&votes[place]);
        match 2 * agree as usize > counted {
            true if best == GONE => {}
            true => found.push(BASES[best]),
            false => found.push(base),
        }
    }
    found
}

/// The consensus of some sequences of one thing, such as the bases of an insertion in reads. It
/// starts as the sequence with the middle length. Then the sequences vote at each place, and vote
/// again until nothing changes. It is in upper case.
pub fn of_sequences(sequences: &[&[u8]]) -> Vec<u8> {
    let mut sorted: Vec<Vec<u8>> = sequences
        .iter()
        .map(|bases| bases.to_ascii_uppercase())
        .collect();
    sorted.sort_unstable_by(|a, b| a.len().cmp(&b.len()).then_with(|| a.cmp(b)));
    let from = sorted.len().saturating_sub(MOST_VOTES) / 2;
    let voters = &sorted[from..sorted.len().min(from + MOST_VOTES)];
    let Some(middle) = voters.get(voters.len().saturating_sub(1) / 2) else {
        return Vec::new();
    };
    let mut found = middle.clone();
    for _ in 0..ROUNDS {
        let next = voted(&found, voters);
        if next == found {
            break;
        }
        found = next;
    }
    found
}

#[cfg(test)]
mod tests {
    use super::{
        Call, Consensus, Difference, Insertion, LEAST_READS, MOST_DIFFERENCES, Place, Step,
        of_sequences, steps, voted,
    };
    use crate::Region;
    use crate::alignment::{Alignment, FIRST, Op, PAIRED, SECOND, Tags};

    /// Bases that look random and are the same in each run.
    struct Random(u64);

    impl Random {
        fn below(&mut self, most: usize) -> usize {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (self.0 >> 33) as usize % most
        }

        fn base(&mut self) -> u8 {
            b"ACGT"[self.below(4)]
        }

        fn bases(&mut self, size: usize) -> Vec<u8> {
            (0..size).map(|_| self.base()).collect()
        }

        /// The bases with an error in one of `rate` bases, as a long read has them.
        fn noisy(&mut self, bases: &[u8], rate: usize) -> Vec<u8> {
            let mut found = Vec::new();
            for &base in bases {
                match self.below(3 * rate) {
                    0 => {}
                    1 => found.push(self.base()),
                    2 => found.extend([base, self.base()]),
                    _ => found.push(base),
                }
            }
            found
        }
    }

    fn read(start: u64, cigar: &[(Op, u32)], bases: &[u8]) -> Alignment {
        Alignment {
            name: "read".to_owned(),
            start,
            flags: 0,
            mapq: 60,
            cigar: cigar.to_vec(),
            bases: bases.to_vec(),
            qualities: Vec::new(),
            mate: None,
            tags: Tags::default(),
        }
    }

    fn calls(consensus: &Consensus) -> String {
        let letter = |place: &Place| match place.call {
            Call::Base(base) => char::from(base),
            Call::Deletion => '-',
            Call::Unknown => '?',
        };
        consensus.places.iter().map(letter).collect()
    }

    #[test]
    fn a_consensus_has_what_more_than_half_of_the_reads_have() {
        let whole = [(Op::Match, 8)];
        let gone = [(Op::Match, 3), (Op::Deletion, 2), (Op::Match, 3)];
        let reads = [
            read(10, &whole, b"ACGTACGT"),
            read(10, &whole, b"ACtTACGA"),
            read(10, &gone, b"ACTCGA"),
            read(10, &gone, b"ACTCGT"),
            read(10, &gone, b"ACTCGN"),
            read(12, &[(Op::SoftClip, 2), (Op::Match, 3)], b"TTTAC"),
        ];
        let consensus = Consensus::new(&reads, Region::between(8, 20));
        assert_eq!(calls(&consensus), "??ACT??CG???");
        let place = |at: usize| (consensus.places[at].agree(), consensus.places[at].reads());
        // A C G T - in the third place are 0 0 1 4 0 with the read that starts there.
        assert_eq!(place(4), (5, 6));
        // Three of six reads have the deletion, which is half of them.
        assert_eq!(place(5), (3, 6));
        assert_eq!(consensus.places[5].votes, [1, 0, 0, 2, 3]);
        // The N of a read does not count.
        assert_eq!(place(9), (2, 4));
        assert_eq!(place(0), (0, 0));
        assert_eq!(consensus.sequence(Region::between(10, 16)), b"ACTNNC");
        let deleted = Consensus::new(&reads[1..5], Region::between(10, 18));
        assert_eq!(calls(&deleted), "ACT--CGA");
        assert_eq!(deleted.sequence(deleted.region), b"ACTCGA");
        let few = Consensus::new(&reads[..LEAST_READS as usize - 1], Region::between(10, 12));
        assert_eq!(calls(&few), "??");
        let five = [b"A", b"C", b"A", b"G", b"A"].map(|base| read(10, &[(Op::Match, 1)], base));
        let most = Consensus::new(&five, Region::between(10, 11));
        assert_eq!(calls(&most), "A");
    }

    /// The two reads of a pair, in this order.
    fn pair(mut reads: [Alignment; 2]) -> [Alignment; 2] {
        reads[0].flags = PAIRED | FIRST;
        reads[1].flags = PAIRED | SECOND;
        reads
    }

    /// The two reads of a pair are one molecule, so they have one vote where they overlap.
    #[test]
    fn a_pair_has_one_vote_where_its_reads_overlap() {
        let votes = |reads: &[Alignment], region: Region| -> Vec<u32> {
            let consensus = Consensus::new(reads, region);
            consensus.places.iter().map(|place| place.reads()).collect()
        };
        let cigar = [(Op::Match, 2), (Op::Deletion, 1), (Op::Match, 2)];
        let reads = pair([
            read(2, &[(Op::Match, 4)], b"GTAC"),
            read(1, &cigar, b"CGAC"),
        ]);
        assert_eq!(votes(&reads, Region::between(0, 7)), [0, 1, 1, 1, 1, 1, 0]);
        let reads = pair([
            read(2, &[(Op::Match, 2)], b"GT"),
            read(1, &[(Op::Match, 6)], b"CGTACG"),
        ]);
        assert_eq!(
            votes(&reads, Region::between(0, 8)),
            [0, 1, 1, 1, 1, 1, 1, 0]
        );
        let deleted = pair([
            read(0, &[(Op::Match, 3)], b"ACG"),
            read(
                0,
                &[(Op::Match, 1), (Op::Deletion, 3), (Op::Match, 1)],
                b"AC",
            ),
        ]);
        assert_eq!(votes(&deleted, Region::between(0, 5)), [1, 1, 1, 1, 1]);
    }

    /// An insertion that both reads of a pair have counts one time, and so does the pair among the
    /// reads over the insertion.
    #[test]
    fn a_pair_counts_one_time_at_an_insertion() {
        let found = |reads: &[Alignment]| -> Vec<(u64, u32, u32)> {
            let consensus = Consensus::new(reads, Region::between(0, 9));
            let insertions = consensus.insertions.iter();
            insertions
                .map(|insertion| (insertion.position, insertion.agree, insertion.reads))
                .collect()
        };
        let with = |start: u64, before: u32| {
            let bases = &b"ACGT"[(3 - before) as usize..];
            let cigar = [(Op::Match, before), (Op::Insertion, 1), (Op::Match, 3)];
            read(start, &cigar, &[bases, b"ACG"].concat())
        };
        let mut reads = vec![with(1, 3); 2];
        reads.extend(pair([with(1, 3), with(2, 2)]));
        assert_eq!(found(&reads), [(4, 3, 3)]);
        assert_eq!(found(&reads[1..]), []);
        // The first read ends at the insertion or starts there, so the second one counts it.
        for start in [1, 4] {
            let short = read(start, &[(Op::Match, 3)], b"CGT");
            reads[2] = pair([short, with(1, 3)])[0].clone();
            assert_eq!(found(&reads), [(4, 3, 3)], "{start}");
        }
        // The two reads of a pair without the insertion are one read over it. The first one of
        // the second pair has only bases before the insertion.
        let whole = read(0, &[(Op::Match, 8)], b"ACGTACGT");
        let plain = pair([read(2, &[(Op::Match, 4)], b"GTAC"), whole.clone()]);
        let beside = pair([read(1, &[(Op::Match, 2)], b"CG"), whole]);
        let mut reads = vec![with(1, 3); 3];
        reads.extend(plain);
        assert_eq!(found(&reads), [(4, 3, 4)]);
        reads.truncate(3);
        reads.extend(beside);
        assert_eq!(found(&reads), [(4, 3, 4)]);
        // A read that starts at the insertion does not go over it. In the last pair, the first
        // read starts there and the second one goes over it.
        for (first, second, count) in [(6, 4, 3), (0, 4, 3), (4, 2, 4)] {
            let short = |start: u64| read(start, &[(Op::Match, 3)], b"CGT");
            reads.truncate(3);
            reads.extend(pair([short(first), short(second)]));
            assert_eq!(found(&reads), [(4, 3, count)], "{first} {second}");
        }
    }

    /// The part of a read before an intron and the part after it count, but the intron does not.
    #[test]
    fn introns_give_no_votes() {
        let spliced = read(0, &[(Op::Match, 2), (Op::Skip, 3), (Op::Match, 2)], b"ACGT");
        let mut reads = vec![spliced; 3];
        reads.push(read(0, &[(Op::Match, 7)], b"ACTTTGT"));
        let consensus = Consensus::new(&reads, Region::between(0, 7));
        assert_eq!(calls(&consensus), "AC???GT");
        let reads: Vec<u32> = consensus.places.iter().map(|place| place.reads()).collect();
        assert_eq!(reads, [4, 4, 1, 1, 1, 4, 4]);
    }

    #[test]
    fn insertions_of_most_reads_are_in_the_consensus() {
        let plain = read(0, &[(Op::Match, 6)], b"ACGTAC");
        let with = |bases: &[u8]| {
            let size = bases.len() as u32;
            let cigar = [(Op::Match, 3), (Op::Insertion, size), (Op::Match, 3)];
            read(0, &cigar, &[b"ACG", bases, b"TAC"].concat())
        };
        let mut reads = vec![with(b"TT"), with(b"TT"), with(b"TTA"), plain.clone()];
        let region = Region::between(0, 6);
        let consensus = Consensus::new(&reads, region);
        let insertion = Insertion {
            position: 3,
            bases: b"TT".to_vec(),
            agree: 3,
            reads: 4,
        };
        assert_eq!(consensus.insertions, [insertion]);
        assert_eq!(consensus.sequence(region), b"ACGTTTAC");
        assert_eq!(consensus.sequence(Region::between(3, 5)), b"TA");
        assert_eq!(consensus.sequence(Region::between(2, 4)), b"GTTT");
        reads.extend([plain.clone(), plain]);
        assert_eq!(Consensus::new(&reads, region).insertions, []);
        // Extra bases before the first base of a read are a clip.
        let clipped = read(2, &[(Op::Insertion, 2), (Op::Match, 4)], b"TTGTAC");
        assert_eq!(Consensus::new(&vec![clipped; 4], region).insertions, []);
    }

    /// The reads that have the base before an insertion and the base after it count. A read that
    /// starts or ends at the insertion does not count, and neither does a read that skips it.
    #[test]
    fn insertions_count_the_reads_over_them() {
        let found = |reads: &[Alignment], start: u64| -> Vec<(u64, u32, u32)> {
            let consensus = Consensus::new(reads, Region::between(start, 7));
            let insertions = consensus.insertions.iter();
            insertions
                .map(|insertion| (insertion.position, insertion.agree, insertion.reads))
                .collect()
        };
        let cigar = [(Op::Match, 3), (Op::Insertion, 1), (Op::Match, 4)];
        let with = vec![read(0, &cigar, b"ACGTTACG"); 3];
        let beside = [
            read(3, &[(Op::Match, 4)], b"TACG"),
            read(0, &[(Op::Match, 3)], b"ACG"),
            read(0, &[(Op::Match, 2), (Op::Skip, 3), (Op::Match, 2)], b"ACCG"),
        ];
        for other in beside {
            let reads = [with.clone(), vec![other; 3]].concat();
            assert_eq!(found(&reads, 0), [(3, 3, 3)]);
        }
        let plain = read(0, &[(Op::Match, 7)], b"ACGTACG");
        let reads = [with, vec![plain; 2]].concat();
        assert_eq!(found(&reads, 0), [(3, 3, 5)]);
        // The region has only the base after the insertion.
        assert_eq!(found(&reads, 3), []);
        let spliced = [
            (Op::Match, 2),
            (Op::Skip, 3),
            (Op::Match, 1),
            (Op::Insertion, 1),
            (Op::Match, 1),
        ];
        let reads = vec![read(0, &spliced, b"ACCTG"); 3];
        assert_eq!(found(&reads, 0), [(6, 3, 3)]);
    }

    /// An aligner puts the extra copies of a repeat at another place in each read, and can break
    /// them in two parts.
    #[test]
    fn long_insertions_at_near_places_are_one_insertion() {
        let extra = b"CAG".repeat(6);
        let base = b"CAG".repeat(20);
        let one = |at: u32| {
            let cigar = [(Op::Match, at), (Op::Insertion, 18), (Op::Match, 60 - at)];
            read(100, &cigar, &[&extra[..], &base].concat())
        };
        let parts = [
            (Op::Match, 3),
            (Op::Insertion, 12),
            (Op::Match, 9),
            (Op::Insertion, 6),
            (Op::Match, 48),
        ];
        let reads = [
            one(3),
            one(9),
            one(12),
            one(30),
            read(100, &parts, &[&extra[..], &base].concat()),
            read(100, &[(Op::Match, 60)], &base),
        ];
        let consensus = Consensus::new(&reads, Region::between(90, 170));
        assert_eq!(consensus.insertions.len(), 1);
        let found = &consensus.insertions[0];
        assert_eq!((found.position, found.agree, found.reads), (109, 5, 6));
        assert_eq!(found.bases, extra);
        // Of four places, the second one is the middle.
        let four = Consensus::new(&reads[..4], Region::between(90, 170));
        assert_eq!(four.insertions[0].position, 109);
        // Two insertions far from each other are two.
        let far = |at: u32| {
            let cigar = [(Op::Match, at), (Op::Insertion, 18), (Op::Match, 60 - at)];
            read(100, &cigar, &[&base[..], &extra].concat())
        };
        let reads = [far(1), far(1), far(58), far(58)];
        assert_eq!(
            Consensus::new(&reads, Region::between(90, 170)).insertions,
            []
        );
    }

    #[test]
    fn a_consensus_shows_as_reads_do() {
        let cigar = [
            (Op::Match, 2),
            (Op::Insertion, 1),
            (Op::Match, 2),
            (Op::Deletion, 2),
            (Op::Match, 1),
        ];
        let mut reads = vec![read(10, &cigar, b"ACTGTA"); 3];
        // Two reads give no part. Three reads give one.
        reads.extend(vec![read(20, &[(Op::Match, 5)], b"GGGGG"); 2]);
        reads.push(read(23, &[(Op::Match, 2)], b"GG"));
        let consensus = Consensus::new(&reads, Region::between(5, 40));
        let shown = consensus.alignments("HP1");
        assert_eq!(shown.len(), 2);
        assert_eq!((shown[0].start, shown[0].name.as_str()), (10, "HP1"));
        assert_eq!(
            (&shown[0].cigar[..], &shown[0].bases[..]),
            (&cigar[..], &b"ACTGTA"[..])
        );
        assert_eq!(shown[0].qualities, [60; 6]);
        assert_eq!((shown[1].start, &shown[1].bases[..]), (23, &b"GG"[..]));
    }

    /// A base that fewer than three quarters of the reads have shows pale. So does N, for a place
    /// without a base that most of the reads have.
    #[test]
    fn unsure_bases_of_the_consensus_have_a_low_quality() {
        let reads = [b"ACGAT", b"ACGAT", b"ACGCT", b"ACTCA", b"AGTTN"]
            .map(|bases| read(10, &[(Op::Match, 5)], bases));
        let consensus = Consensus::new(&reads, Region::between(10, 15));
        let shown = consensus.alignments("");
        assert_eq!(shown[0].bases, b"ACGNT");
        // The reads with these bases are 5 of 5, 4 of 5, 3 of 5, 2 of 5 and 3 of 4.
        assert_eq!(shown[0].qualities, [60, 60, 10, 10, 60]);
    }

    /// Each read has N before its extra base. So this place has no reads, and a new part starts
    /// after it, without the extra base.
    #[test]
    fn an_alignment_of_the_consensus_starts_with_a_base_of_the_reference() {
        let cigar = [(Op::Match, 2), (Op::Insertion, 1), (Op::Match, 2)];
        let reads = vec![read(10, &cigar, b"ANTCG"); 3];
        let consensus = Consensus::new(&reads, Region::between(10, 14));
        assert_eq!(consensus.insertions.len(), 1);
        let shown = consensus.alignments("HP1");
        let parts: Vec<_> = shown
            .iter()
            .map(|part| (part.start, &part.cigar[..], &part.bases[..]))
            .collect();
        assert_eq!(
            parts,
            [
                (10, &[(Op::Match, 1)][..], &b"A"[..]),
                (12, &[(Op::Match, 2)][..], &b"CG"[..]),
            ]
        );
    }

    #[test]
    fn differences_are_what_the_consensus_changes_in_the_reference() {
        let cigar = [
            (Op::Match, 2),
            (Op::Insertion, 2),
            (Op::Match, 2),
            (Op::Deletion, 2),
            (Op::Match, 2),
        ];
        let reads = vec![read(10, &cigar, b"ACTTGAAC"); 4];
        let consensus = Consensus::new(&reads, Region::between(9, 19));
        let difference = |start: u64, end: u64, bases: &[u8]| Difference {
            span: Region::between(start, end),
            bases: bases.to_vec(),
            agree: 4,
            reads: 4,
        };
        assert_eq!(
            consensus.differences(b"Tacgtgtagg", 9),
            [
                difference(12, 12, b"TT"),
                difference(13, 14, b"A"),
                difference(14, 16, b""),
                difference(17, 18, b"C"),
            ]
        );
        // The reference has N at 13 and ends before 17.
        assert_eq!(
            consensus.differences(b"ggTacgngta", 7),
            [difference(12, 12, b"TT"), difference(14, 16, b"")]
        );
        assert_eq!(
            consensus.differences(b"", 40),
            [difference(12, 12, b"TT"), difference(14, 16, b"")]
        );
    }

    #[test]
    fn differences_have_the_alleles_of_a_vcf_file() {
        let alleles = |start: u64, end: u64, bases: &[u8]| {
            let difference = Difference {
                span: Region::between(start, end),
                bases: bases.to_vec(),
                agree: 4,
                reads: 4,
            };
            let (position, reference, own) = difference.alleles(|at| b"taCGTGTAGG"[at as usize]);
            format!("{position} {reference} {own}")
        };
        assert_eq!(alleles(4, 5, b"A"), "5 T A");
        assert_eq!(alleles(3, 3, b"TT"), "3 C CTT");
        assert_eq!(alleles(5, 7, b""), "5 TGT T");
        assert_eq!(alleles(1, 2, b""), "1 TA T");
        // At the start of a contig, the base after the change is in the alleles.
        assert_eq!(alleles(0, 0, b"GG"), "1 T GGT");
        assert_eq!(alleles(0, 2, b""), "1 TAC C");
        assert_eq!(alleles(0, 1, b"C"), "1 T C");
    }

    /// The steps of an alignment as letters, with = for a pair of equal bases.
    fn aligned(own: &str, other: &str) -> String {
        let (own, other) = (own.as_bytes(), other.as_bytes());
        let (mut place, mut at) = (0, 0);
        let letters = steps(own, other)
            .unwrap()
            .into_iter()
            .map(|step| match step {
                Step::Pair => {
                    (place, at) = (place + 1, at + 1);
                    if own[place - 1] == other[at - 1] {
                        '='
                    } else {
                        'x'
                    }
                }
                Step::Missing => {
                    place += 1;
                    '-'
                }
                Step::Extra => {
                    at += 1;
                    '+'
                }
            });
        let letters: String = letters.collect();
        assert_eq!((place, at), (own.len(), other.len()));
        letters
    }

    #[test]
    fn alignments_have_the_fewest_differences() {
        assert_eq!(aligned("", ""), "");
        assert_eq!(aligned("", "AC"), "++");
        assert_eq!(aligned("AC", ""), "--");
        assert_eq!(aligned("ACGT", "ACGT"), "====");
        assert_eq!(aligned("ACGT", "AGGT"), "=x==");
        assert_eq!(aligned("GCAGCAGT", "GCAGT"), "====---=");
        assert_eq!(aligned("GCAGT", "GCAGCAGT"), "====+++=");
        // Other bases go before gaps with as many differences.
        assert_eq!(aligned("AG", "CA"), "xx");
        let far = "A".repeat(MOST_DIFFERENCES + 1);
        assert_eq!(steps(b"", far.as_bytes()), None);
        assert_eq!(aligned("", &far[1..]), "+".repeat(MOST_DIFFERENCES));
        // The number of differences is that of a whole table.
        let mut random = Random(3);
        for _ in 0..200 {
            let size = random.below(12);
            let own = random.bases(size);
            let other = if random.below(2) == 0 {
                random.noisy(&own, 3)
            } else {
                let size = random.below(12);
                random.bases(size)
            };
            let [own, other] = [own, other].map(|bases| String::from_utf8(bases).unwrap());
            let found = aligned(&own, &other).replace('=', "").len();
            let mut costs: Vec<usize> = (0..=other.len()).collect();
            for (row, a) in own.bytes().enumerate() {
                let mut corner = row;
                costs[0] = row + 1;
                for (column, b) in other.bytes().enumerate() {
                    let pair = corner + usize::from(a != b);
                    corner = costs[column + 1];
                    costs[column + 1] = pair.min(corner + 1).min(costs[column] + 1);
                }
            }
            assert_eq!(found, costs[other.len()], "{own} {other}");
        }
    }

    #[test]
    fn sequences_vote_at_each_place() {
        let of = |sequences: &[&str]| {
            let sequences: Vec<&[u8]> = sequences.iter().map(|text| text.as_bytes()).collect();
            String::from_utf8(of_sequences(&sequences)).unwrap()
        };
        assert_eq!(of(&[]), "");
        assert_eq!(of(&["acgt"]), "ACGT");
        assert_eq!(of(&["ACGTACGT", "ACGTTCGT", "ACGTACGA"]), "ACGTACGT");
        // The middle length has an error, and the others correct it.
        assert_eq!(of(&["ACGTACG", "ACTTACGT", "ACGTACGTT"]), "ACGTACGT");
        assert_eq!(
            of(&["CAGCAG", "CAGCAGCAG", "CAGCAGCAG", "CAGCAGCAGCAG"]),
            "CAGCAGCAG"
        );
        assert_eq!(of(&["", "", "A"]), "");
        // The sequence with the middle length is the first one.
        assert_eq!(of(&["A", "CC", "GGG"]), "CC");
        // Of 50 sequences, the 10 shortest and the 10 longest have no vote.
        let many = |short: usize, long: usize| of(&[vec!["A"; short], vec!["ACG"; long]].concat());
        assert_eq!(many(16, 34), "ACG");
        assert_eq!(many(34, 16), "A");
    }

    /// A vote changes a sequence only where more than half of the others have something else.
    #[test]
    fn a_vote_takes_what_more_than_half_have() {
        let vote = |own: &str, others: &[&str]| {
            let others: Vec<Vec<u8>> = others.iter().map(|other| other.as_bytes().into()).collect();
            String::from_utf8(voted(own.as_bytes(), &others)).unwrap()
        };
        assert_eq!(vote("ACGT", &["ACAAGT", "ACAAGT", "ACGT"]), "ACAAGT");
        assert_eq!(vote("ACGT", &["ACTGT", "ACTGT", "ACGT", "ACGT"]), "ACGT");
        assert_eq!(vote("ACAT", &["ACAT", "ACTT"]), "ACAT");
        assert_eq!(vote("ACTT", &["ACTT", "ACAT"]), "ACTT");
        // Two have T before the G and two have TT. The shorter one goes in.
        let others = ["ACTGT", "ACTGT", "ACTTGT", "ACTTGT", "ACGT"];
        assert_eq!(vote("ACGT", &others), "ACTGT");
    }

    /// Fifteen reads with an error in one of twenty bases give the sequence without an error.
    #[test]
    fn reads_with_errors_give_the_sequence_without_them() {
        let mut random = Random(5);
        let unique = random.bases(400);
        let repeat = [
            random.bases(30),
            b"CAG".repeat(60),
            b"CAACAG".to_vec(),
            random.bases(30),
        ]
        .concat();
        for sequence in [unique, repeat] {
            let reads: Vec<Vec<u8>> = (0..15).map(|_| random.noisy(&sequence, 20)).collect();
            let reads: Vec<&[u8]> = reads.iter().map(Vec::as_slice).collect();
            let found = of_sequences(&reads);
            assert_eq!(
                String::from_utf8(found).unwrap(),
                String::from_utf8(sequence).unwrap()
            );
        }
    }
}
