//! Tandem repeats are runs of copies of a short motif, found in the reference or read from a
//! catalog. An alignment to the motif gives the copies in the bases of each read that spans a
//! repeat. The reads of a repeat make one or two alleles by their copies.

use std::cmp::Ordering;
use std::ops::Range;

use vstd::prelude::*;

use crate::Region;
use crate::alignment::{Alignment, Op};

/// The fewest copies of the motif of a tandem repeat in the reference.
pub const LEAST_COPIES: usize = 4;
/// The fewest bases of a tandem repeat in the reference.
pub const LEAST_BASES: usize = 12;
/// The longest motif of a tandem repeat that genie finds in the reference.
pub const MOST_MOTIF: usize = 6;
/// The bases that a read needs on each side of a repeat to measure it.
pub const FLANK: u64 = 20;

/// A tandem repeat, with its bases on the reference and its motif, in upper case.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Repeat {
    pub span: Region,
    pub motif: String,
}

impl Repeat {
    /// The copies of the motif in the reference.
    pub fn copies(&self) -> f64 {
        self.span.len() as f64 / self.motif.len().max(1) as f64
    }
}

verus! {

/// A byte in upper case, as `u8::to_ascii_uppercase` gives it.
pub open spec fn spec_upper(base: u8) -> u8 {
    if b'a' <= base <= b'z' {
        (base - 32) as u8
    } else {
        base
    }
}

/// The base at `place` and the base `period` places after it are the same base in upper case.
/// That base is not N.
pub open spec fn spec_same(bases: Seq<u8>, period: int, place: int) -> bool {
    &&& spec_upper(bases[place]) == spec_upper(bases[place + period])
    &&& spec_upper(bases[place]) != b'N'
}

/// The `length` bases from `first` are a run of the period. Each base of the run, up to the last
/// `period` bases, is the same base as the base `period` places after it.
pub open spec fn spec_run(bases: Seq<u8>, period: int, first: int, length: int) -> bool {
    &&& 0 <= first
    &&& period < length
    &&& first + length <= bases.len()
    &&& forall|place: int|
        first <= place < first + length - period ==> #[trigger] spec_same(bases, period, place)
}

/// Each base of a motif after its first `size` bases is the base `size` places before it.
pub open spec fn spec_repeats(motif: Seq<u8>, size: int) -> bool {
    forall|at: int| size <= at < motif.len() ==> #[trigger] motif[at] == motif[at - size]
}

#[allow(clippy::manual_range_contains)]
fn upper(base: u8) -> (upper: u8)
    ensures
        upper == spec_upper(base),
{
    if b'a' <= base && base <= b'z' {
        base - 32
    } else {
        base
    }
}

/// Whether the bases at two places are the same base in upper case, other than N.
fn same(bases: &[u8], place: usize, other: usize) -> (same: bool)
    requires
        place < bases@.len(),
        other < bases@.len(),
    ensures
        same == (spec_upper(bases@[place as int]) == spec_upper(bases@[other as int])
            && spec_upper(bases@[place as int]) != b'N'),
{
    let base = upper(bases[place]);
    base == upper(bases[other]) && base != b'N'
}

/// Whether each base of a motif after its first `size` bases is the base `size` places before
/// it.
fn repeats(motif: &[u8], size: usize) -> (repeats: bool)
    ensures
        repeats == spec_repeats(motif@, size as int),
{
    let mut at = size;
    while at < motif.len()
        invariant
            size <= at,
            forall|place: int| size <= place < at ==> #[trigger] motif@[place] == motif@[place - size],
        decreases motif.len() - at,
    {
        if motif[at] != motif[at - size] {
            return false;
        }
        at += 1;
    }
    true
}

/// Whether a motif is not itself copies of a shorter motif, as AT is and ATAT is not.
fn primitive(motif: &[u8]) -> (primitive: bool)
    ensures
        primitive == (forall|size: int|
            #![trigger spec_repeats(motif@, size)]
            1 <= size < motif@.len() && motif@.len() as int % size == 0 ==> !spec_repeats(
                motif@,
                size,
            )),
{
    let mut size: usize = 1;
    while size < motif.len()
        invariant
            1 <= size,
            forall|other: int|
                #![trigger spec_repeats(motif@, other)]
                1 <= other < size && motif@.len() as int % other == 0 ==> !spec_repeats(
                    motif@,
                    other,
                ),
        decreases motif.len() - size,
    {
        if motif.len().is_multiple_of(size) && repeats(motif, size) {
            return false;
        }
        size += 1;
    }
    true
}

/// The end of the run of the period that starts at `first`. It is the first place after `first`
/// whose base differs from the base `period` places after it. A run also ends where fewer than
/// `period` bases come after it.
fn run_end(bases: &[u8], period: usize, first: usize) -> (end: usize)
    requires
        first < bases@.len(),
        period < bases@.len() - first,
        spec_same(bases@, period as int, first as int),
    ensures
        first < end,
        end + period <= bases@.len(),
        forall|place: int| first <= place < end ==> #[trigger] spec_same(bases@, period as int, place),
{
    let size = bases.len();
    let mut at = first + 1;
    while at < size && period < size - at && same(bases, at, at + period)
        invariant
            size == bases@.len(),
            first < at,
            at + period <= size,
            forall|place: int|
                first <= place < at ==> #[trigger] spec_same(bases@, period as int, place),
        decreases size - at,
    {
        at += 1;
    }
    at
}

/// The runs of a period in the bases, each with its first place and its length. A run starts
/// at a base that is the same base as the base `period` places after it, other than N. It goes
/// on while the bases stay the same, and it has the last `period` bases too.
fn runs(bases: &[u8], period: usize) -> (runs: Vec<(usize, usize)>)
    requires
        1 <= period,
    ensures
        forall|index: int|
            #![trigger runs[index]]
            0 <= index < runs.len() ==> spec_run(
                bases@,
                period as int,
                runs[index].0 as int,
                runs[index].1 as int,
            ),
{
    let size = bases.len();
    let mut found: Vec<(usize, usize)> = Vec::new();
    let mut at: usize = 0;
    while at < size && period < size - at
        invariant
            size == bases@.len(),
            1 <= period,
            forall|index: int|
                #![trigger found[index]]
                0 <= index < found.len() ==> spec_run(
                    bases@,
                    period as int,
                    found[index].0 as int,
                    found[index].1 as int,
                ),
        decreases size - at,
    {
        if same(bases, at, at + period) {
            let end = run_end(bases, period, at);
            let length = end - at + period;
            assert(spec_run(bases@, period as int, at as int, length as int));
            found.push((at, length));
            at = end;
        } else {
            at += 1;
        }
    }
    found
}

} // verus!

/// The perfect tandem repeats of a sequence that starts at `start`. A repeat is a run of
/// `LEAST_COPIES` copies or more of a motif of 1 to `MOST_MOTIF` bases, and `LEAST_BASES` bases or
/// more. Each repeat has its shortest motif, as the run starts. Lower-case bases count as
/// upper-case bases, and N ends a run.
pub fn tandem(bases: &[u8], start: u64) -> Vec<Repeat> {
    let mut found = Vec::new();
    for period in 1..=MOST_MOTIF {
        for (first, length) in runs(bases, period) {
            let motif: Vec<u8> = bases[first..first + period]
                .iter()
                .map(|&base| upper(base))
                .collect();
            if length >= LEAST_BASES.max(LEAST_COPIES * period) && primitive(&motif) {
                found.push(Repeat {
                    span: Region::between(start + first as u64, start + (first + length) as u64),
                    motif: String::from_utf8_lossy(&motif).into_owned(),
                });
            }
        }
    }
    found.sort_by_key(|repeat| (repeat.span.start(), repeat.span.end(), repeat.motif.len()));
    found
}

/// The length of a repeat in a read, with its bases between the two flanks and the copies of the
/// motif in them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Length {
    pub bases: u64,
    pub copies: u32,
}

/// What a part of the bases of a repeat is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    /// A copy of the motif, with the number of its bases that differ, are missing or are extra.
    Copy(u32),
    /// The part of a copy at an end of the repeat, with its number of bases of the motif.
    Piece(usize),
    /// Bases that are no copy of the motif.
    Other,
}

/// A part of the bases of a repeat, from `start` to before `end`. `place` is the number of copies
/// before it. Other bases count as the copies that have as many bases. So an error in a read does
/// not change the places of the copies after it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Part {
    pub start: usize,
    pub end: usize,
    pub place: u32,
    pub kind: Kind,
}

impl Part {
    /// The number of places that the part takes. Bases that are no copy take as many places as the
    /// copies of a motif of `size` bases with as many bases.
    fn taken(self, size: usize) -> usize {
        match self.kind {
            Kind::Other if size > 0 => (self.end - self.start + size / 2) / size,
            _ => 1,
        }
    }
}

/// The cost of a base that differs, is missing or is extra in a copy.
const EDIT: u32 = 2;
/// The cost of a base between two copies. About half of the bases of another sequence differ from
/// the motif. So such a sequence costs less between the copies than in them, and the copies beside
/// it stay whole.
const BETWEEN: u32 = 1;
/// The cost of a repeat that starts inside its motif.
const INSIDE: u32 = 1;
/// The most cells of the table of an alignment to a motif. Longer bases have no parts.
const MOST_CELLS: usize = 1 << 24;

/// The differences that a run through a number of bases of the motif can have as a copy. They are
/// 3 of 10 bases. A copy of 3 bases or more can have one difference.
fn allowed(size: usize) -> u32 {
    u32::try_from(size * 3 / 10).unwrap_or(u32::MAX)
}

fn allowed_in_copy(size: usize) -> u32 {
    allowed(size).max(u32::from(size >= 3))
}

/// Whether the table of an alignment to a motif of `size` bases is small enough.
fn fits(bases: usize, size: usize) -> bool {
    bases.saturating_mul(size) <= MOST_CELLS
}

/// A step of an alignment to a motif that starts again after its last base. A base of the read
/// pairs with a base of the motif, is extra, or is missing in the read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Step {
    Pair,
    Extra,
    Missing,
}

/// The place in a motif of `size` bases before a place, where the last base comes before the first.
fn before(place: usize, size: usize) -> usize {
    if place == 0 { size - 1 } else { place - 1 }
}

/// The steps of the alignment of bases to copies of a motif with the least cost. Each step has the
/// place of its base in the motif. An extra base has the place of the base after it. The alignment
/// can start and end at each base of the motif.
fn steps(bases: &[u8], motif: &[u8]) -> Vec<(Step, usize)> {
    let size = motif.len();
    let mut table = vec![Step::Pair; (bases.len() + 1) * size];
    let mut costs: Vec<u32> = (0..size)
        .map(|place| if place == 0 { 0 } else { INSIDE })
        .collect();
    let mut next = vec![0; size];
    for (row, &base) in bases.iter().enumerate() {
        let own = &mut table[(row + 1) * size..(row + 2) * size];
        for place in 0..size {
            let last = before(place, size);
            let pair = costs[last] + if motif[last] == upper(base) { 0 } else { EDIT };
            let extra = costs[place] + if place == 0 { BETWEEN } else { EDIT };
            (next[place], own[place]) = if pair <= extra {
                (pair, Step::Pair)
            } else {
                (extra, Step::Extra)
            };
        }
        // Missing bases can go on from the end of a copy to the start of the next one. So the
        // second round takes the costs of the first. A copy without a base goes before a base
        // between copies at the same cost.
        for place in (0..size).chain(0..size) {
            let missing = next[before(place, size)] + EDIT;
            if missing < next[place] || (missing == next[place] && own[place] == Step::Extra) {
                (next[place], own[place]) = (missing, Step::Missing);
            }
        }
        std::mem::swap(&mut costs, &mut next);
    }
    let mut place = (0..size).min_by_key(|&place| costs[place]).unwrap_or(0);
    let mut row = bases.len();
    let mut found = Vec::with_capacity(bases.len());
    while row > 0 {
        let step = table[row * size + place];
        if step != Step::Extra {
            place = before(place, size);
        }
        if step != Step::Missing {
            row -= 1;
        }
        found.push((step, place));
    }
    found.reverse();
    found
}

/// Adds a part to the parts of a repeat. Bases that are no copy join such bases before them.
fn add(parts: &mut Vec<Part>, part: Part) {
    match parts.last_mut() {
        Some(last) if last.kind == Kind::Other && part.kind == Kind::Other => last.end = part.end,
        _ => parts.push(part),
    }
}

/// The parts of the bases of a repeat, which are the copies of its motif and the bases between
/// them. A copy can differ from the motif in 3 of 10 bases, and a copy of 3 bases or more in one
/// base. A copy of 1 or 2 bases must not differ. Lower-case bases count as upper-case bases.
pub fn parts(bases: &[u8], motif: &[u8]) -> Vec<Part> {
    let size = motif.len();
    if bases.is_empty() {
        return Vec::new();
    }
    if size == 0 || !fits(bases.len(), size) {
        return vec![Part {
            start: 0,
            end: bases.len(),
            place: 0,
            kind: Kind::Other,
        }];
    }
    let motif: Vec<u8> = motif.iter().map(|&base| upper(base)).collect();
    let mut found = Vec::new();
    // The first base of the copy that is open, its bases of the motif and its differences.
    let mut open: Option<(usize, usize, u32)> = None;
    let mut at = 0;
    let close = |(start, used, differences): (usize, usize, u32), end: usize| {
        let whole = used == size;
        let most = if whole {
            allowed_in_copy(size)
        } else {
            allowed(used)
        };
        let kind = if differences > most {
            Kind::Other
        } else if whole {
            Kind::Copy(differences)
        } else {
            Kind::Piece(used)
        };
        Part {
            start,
            end,
            place: 0,
            kind,
        }
    };
    for (step, inside) in steps(bases, &motif) {
        let start = at;
        if step != Step::Missing {
            at += 1;
        }
        if step == Step::Extra && inside == 0 {
            add(
                &mut found,
                Part {
                    start,
                    end: at,
                    place: 0,
                    kind: Kind::Other,
                },
            );
            continue;
        }
        let (_, used, differences) = open.get_or_insert((start, 0, 0));
        if step != Step::Extra {
            *used += 1;
        }
        if step != Step::Pair || motif[inside] != upper(bases[start]) {
            *differences += 1;
        }
        if step != Step::Extra
            && inside + 1 == size
            && let Some(copy) = open.take()
        {
            add(&mut found, close(copy, at));
        }
    }
    if let Some(copy) = open {
        add(&mut found, close(copy, at));
    }
    let mut place = 0;
    for part in &mut found {
        part.place = place;
        place += u32::try_from(part.taken(size)).unwrap_or(u32::MAX);
    }
    found
}

/// The start and the end of the bases at each place of a repeat with a motif of `size` bases. A
/// place has a copy and the few bases before it that are no copy. Other bases that take more than
/// one place are at the first of them, and the places after it are empty.
pub fn places(parts: &[Part], size: usize) -> Vec<Range<usize>> {
    let mut found: Vec<Range<usize>> = Vec::new();
    let mut start = 0;
    for part in parts {
        let taken = part.taken(size);
        if taken > 0 {
            found.push(start..part.end);
            start = part.end;
        }
        found.extend((1..taken).map(|_| start..start));
    }
    if let (Some(last), Some(part)) = (found.last_mut(), parts.last()) {
        last.end = part.end;
    }
    found
}

/// The number of copies in the parts of a repeat with a motif of `size` bases. The parts of copies
/// at the two ends make one more copy when they have the bases of the motif together.
pub fn count(parts: &[Part], size: usize) -> u32 {
    let whole = |part: &&Part| matches!(part.kind, Kind::Copy(_));
    let pieces: usize = parts
        .iter()
        .map(|part| match part.kind {
            Kind::Piece(bases) => bases,
            _ => 0,
        })
        .sum();
    let copies = parts.iter().filter(whole).count() + usize::from(pieces > 0 && pieces >= size);
    u32::try_from(copies).unwrap_or(u32::MAX)
}

/// The copies of a motif in the bases of a repeat, as `parts` finds them.
pub fn copies(bases: &[u8], motif: &[u8]) -> u32 {
    count(&parts(bases, motif), motif.len())
}

/// The bases that two spans share.
fn shared(from: u64, to: u64, start: u64, end: u64) -> usize {
    let bases = to.min(end).saturating_sub(from.max(start));
    usize::try_from(bases).unwrap_or(usize::MAX)
}

/// The bases of a read in a repeat with a motif of `size` bases. The read must span the repeat
/// with `FLANK` bases or more on each side.
///
/// An aligner can put the extra or the missing copies of a read at each place that gives the same
/// bases. This place can be before or after the repeat. So an insertion or a deletion in the
/// flanks belongs to the repeat when it has 3 bases and half of a motif or more. A shorter one is
/// an error of the read and does not move the ends of the repeat.
pub fn within(read: &Alignment, span: Region, size: usize) -> Option<&[u8]> {
    let (from, to) = (span.start().checked_sub(FLANK)?, span.end() + FLANK);
    if read.start > from || read.end() < to {
        return None;
    }
    let whole = size.div_ceil(2).max(3);
    // The bases of the read before the start and before the end of the repeat.
    let (mut first, mut last) = (0, 0);
    let mut at = read.start;
    for &(op, length) in &read.cigar {
        let own = length as usize;
        let large = own >= whole;
        let end = at + u64::from(length);
        match op {
            Op::Match | Op::Equal | Op::Diff => {
                first += shared(at, end, 0, span.start());
                last += shared(at, end, 0, span.end());
            }
            Op::Insertion | Op::SoftClip => {
                if at < span.start() && !(large && at > from) {
                    first += own;
                }
                if at <= span.end() || (large && at < to) {
                    last += own;
                }
            }
            Op::Deletion if large => {
                if shared(at, end, from, from + 1) + shared(at, end, to - 1, to) > 0 {
                    return None;
                }
                first += shared(at, end, from, span.start());
                last = last.saturating_sub(shared(at, end, span.end(), to));
            }
            Op::Skip if shared(at, end, from, to) > 0 => return None,
            _ => {}
        }
        if op.consumes_reference() {
            at = end;
        }
    }
    read.bases.get(first..last.max(first))
}

/// The length of a repeat in a read, with the copies of the motif in it. The read must span the
/// repeat with `FLANK` bases or more on each side.
pub fn measure(read: &Alignment, span: Region, motif: &[u8]) -> Option<Length> {
    let middle = within(read, span, motif.len())?;
    Some(Length {
        bases: middle.len() as u64,
        copies: copies(middle, motif),
    })
}

/// An allele of a repeat in reads, with the middle copies of its reads, the fewest and the most,
/// and its reads.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Allele {
    pub copies: u32,
    pub least: u32,
    pub most: u32,
    pub reads: usize,
}

fn middle(sorted: &[u32]) -> u32 {
    sorted[(sorted.len() - 1) / 2]
}

fn allele(sorted: &[u32]) -> Allele {
    Allele {
        copies: middle(sorted),
        least: sorted[0],
        most: sorted[sorted.len() - 1],
        reads: sorted.len(),
    }
}

/// The most copies of an allele for which one copy counts as one copy. In a longer allele, 4% of
/// its copies count as one.
const SCALE: u32 = 25;
/// The reads that the smaller of two alleles needs, except when it is far from the other one.
const FEWEST: usize = 4;

/// True when the sorted copies of the reads of two sides are those of two alleles. Three things
/// must be true. The distance between the middle copies of the two sides and the share of the
/// smaller side must be large enough together. That is 30% of the reads for a distance of one
/// copy, and 5% less for each copy more. The smaller side must have 4 reads, or the distance must
/// be 5 copies. The reads must be away from the middle copies of their side by a quarter of the
/// distance or less on average.
fn are_two(low: &[u32], high: &[u32]) -> bool {
    let (short, long) = (middle(low), middle(high));
    let distance = u64::from(long - short);
    let scale = u64::from(long.max(SCALE));
    let reads = (low.len() + high.len()) as u64;
    let fewest = low.len().min(high.len());
    let away = |side: &[u32], middle: u32| {
        let each = side.iter().map(|copies| u64::from(copies.abs_diff(middle)));
        each.sum::<u64>()
    };
    // The share of the smaller side and 5% for each copy of the distance make 35% or more.
    let copies = u64::from(SCALE) * distance;
    let is_large = 20 * fewest as u64 * scale + copies * reads >= 7 * reads * scale;
    let has_reads = fewest >= FEWEST || copies >= 5 * scale;
    is_large && has_reads && 4 * (away(low, short) + away(high, long)) <= distance * reads
}

/// The alleles of the copies of a repeat in reads, the shorter first, and the allele of each
/// read. The sorted copies split where the sum of squares of the two sides is the least, with 2
/// reads and a tenth of the reads or more on each side. The sides can be two alleles or one.
pub fn alleles(copies: &[u32]) -> (Vec<Allele>, Vec<usize>) {
    if copies.is_empty() {
        return (Vec::new(), Vec::new());
    }
    let mut sorted = copies.to_vec();
    sorted.sort_unstable();
    let squares = |part: &[u32]| {
        let mean = part.iter().map(|&value| f64::from(value)).sum::<f64>() / part.len() as f64;
        part.iter()
            .map(|&value| (f64::from(value) - mean).powi(2))
            .sum::<f64>()
    };
    let least = 2.max(sorted.len().div_ceil(10));
    let split = (least..=sorted.len().saturating_sub(least))
        .filter(|&at| sorted[at - 1] < sorted[at])
        .min_by(|&a, &b| {
            let cost = |at: usize| squares(&sorted[..at]) + squares(&sorted[at..]);
            cost(a).partial_cmp(&cost(b)).unwrap_or(Ordering::Equal)
        })
        .filter(|&at| are_two(&sorted[..at], &sorted[at..]));
    let Some(at) = split else {
        return (vec![allele(&sorted)], vec![0; copies.len()]);
    };
    let (low, high) = (allele(&sorted[..at]), allele(&sorted[at..]));
    let boundary = sorted[at];
    let of = copies
        .iter()
        .map(|&value| usize::from(value >= boundary))
        .collect();
    (vec![low, high], of)
}

/// A line of bars for the reads of each copy number from `least` to `most`. The highest bar is for
/// the most reads, and a dot is for none.
pub fn histogram(copies: &[u32], least: u32, most: u32) -> String {
    const BARS: [char; 8] = ['▁', '▂', '▃', '▄', '▅', '▆', '▇', '█'];
    let counts: Vec<usize> = (least..=most)
        .map(|value| copies.iter().filter(|&&known| known == value).count())
        .collect();
    let top = counts.iter().copied().max().unwrap_or(0).max(1);
    counts
        .iter()
        .map(|&count| {
            if count == 0 {
                '·'
            } else {
                BARS[(count * BARS.len()).div_ceil(top).clamp(1, BARS.len()) - 1]
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::{
        Allele, Kind, Length, MOST_CELLS, Part, Repeat, alleles, copies, fits, histogram, measure,
        parts, places, tandem, within,
    };
    use crate::Region;
    use crate::alignment::{Alignment, Op, Tags};

    fn region(start: u64, end: u64) -> Region {
        Region::between(start, end)
    }

    /// Whole runs of 4 copies or more and 12 bases or more, with their shortest motif as the run
    /// starts. The motif of ATAT is AT. Short runs and runs through N do not count, and lower-case
    /// bases do.
    #[test]
    fn the_reference_has_perfect_tandem_repeats() {
        let bases = b"GGCAGCAGCAGCAGTTatatatatatatGGAAAAAAAAAAAAACCNACNACNACNACNT";
        let found = tandem(bases, 100);
        assert_eq!(
            found,
            [
                Repeat {
                    span: region(101, 114),
                    motif: "GCA".to_owned(),
                },
                Repeat {
                    span: region(115, 128),
                    motif: "TA".to_owned(),
                },
                Repeat {
                    span: region(130, 143),
                    motif: "A".to_owned(),
                },
            ]
        );
        assert!((found[0].copies() - 13.0 / 3.0).abs() < 1e-9);
        assert_eq!(tandem(b"CAGCAGCAG", 0), []);
        assert_eq!(tandem(b"", 0), []);
    }

    /// The bases, the place and the kind of each part.
    fn cut(bases: &str, motif: &str) -> Vec<(String, u32, Kind)> {
        let found = parts(bases.as_bytes(), motif.as_bytes());
        let ends: Vec<usize> = found.iter().map(|part| part.end).collect();
        let starts: Vec<usize> = found.iter().map(|part| part.start).collect();
        assert_eq!(starts.first(), Some(&0), "the parts start with the bases");
        assert_eq!(
            ends.last(),
            Some(&bases.len()),
            "the parts end with the bases"
        );
        assert_eq!(
            starts[1..],
            ends[..ends.len() - 1],
            "the parts have no gaps"
        );
        found
            .iter()
            .map(|part| {
                (
                    bases[part.start..part.end].to_owned(),
                    part.place,
                    part.kind,
                )
            })
            .collect()
    }

    fn part(bases: &str, place: u32, kind: Kind) -> (String, u32, Kind) {
        (bases.to_owned(), place, kind)
    }

    /// A copy can have a base that differs, a missing base or an extra base. An extra base between
    /// two copies is a part of its own.
    #[test]
    fn a_repeat_has_copies_with_the_bases_between_them() {
        assert_eq!(
            cut("CAACAGCACAGCAAGTCAGcag", "cag"),
            [
                part("CAA", 0, Kind::Copy(1)),
                part("CAG", 1, Kind::Copy(0)),
                part("CA", 2, Kind::Copy(1)),
                part("CAG", 3, Kind::Copy(0)),
                part("CAAG", 4, Kind::Copy(1)),
                part("T", 5, Kind::Other),
                part("CAG", 5, Kind::Copy(0)),
                part("cag", 6, Kind::Copy(0)),
            ]
        );
        assert_eq!(
            cut("TAGCAGCAG", "CAG"),
            [
                part("TAG", 0, Kind::Copy(1)),
                part("CAG", 1, Kind::Copy(0)),
                part("CAG", 2, Kind::Copy(0)),
            ]
        );
        // The first G can be the end of the first copy or the start of the second one.
        assert_eq!(
            cut("GACGACGGACG", "GACG"),
            [
                part("GAC", 0, Kind::Copy(1)),
                part("GACG", 1, Kind::Copy(0)),
                part("GACG", 2, Kind::Copy(0)),
            ]
        );
    }

    /// The first and the last copy of a repeat can start or end inside the motif.
    #[test]
    fn a_repeat_can_start_and_end_inside_a_copy() {
        assert_eq!(
            cut("AGCAGCAGC", "CAG"),
            [
                part("AG", 0, Kind::Piece(2)),
                part("CAG", 1, Kind::Copy(0)),
                part("CAG", 2, Kind::Copy(0)),
                part("C", 3, Kind::Piece(1)),
            ]
        );
        assert_eq!(copies(b"AGCAGCAGC", b"CAG"), 3);
        assert_eq!(copies(b"CAGCAGCA", b"CAG"), 2);
    }

    /// Bases with too many differences are no copy. The copies after them keep the places that
    /// they have in a read without the differences.
    #[test]
    fn bases_with_too_many_differences_are_no_copy() {
        assert_eq!(
            cut("CAGCAGTTGCAGCAG", "CAG"),
            [
                part("CAG", 0, Kind::Copy(0)),
                part("CAG", 1, Kind::Copy(0)),
                part("TTG", 2, Kind::Other),
                part("CAG", 3, Kind::Copy(0)),
                part("CAG", 4, Kind::Copy(0)),
            ]
        );
        assert_eq!(
            cut("ATATGTAT", "AT"),
            [
                part("AT", 0, Kind::Copy(0)),
                part("AT", 1, Kind::Copy(0)),
                part("GT", 2, Kind::Other),
                part("AT", 3, Kind::Copy(0)),
            ]
        );
        assert_eq!(cut("TTTT", "CAG"), [part("TTTT", 0, Kind::Other)]);
        // A part of a copy at an end can have a difference in 4 bases or more.
        assert_eq!(
            cut("ACGTTACT", "ACGTT"),
            [part("ACGTT", 0, Kind::Copy(0)), part("ACT", 1, Kind::Other)]
        );
        assert_eq!(
            cut("AAATAAA", "A"),
            [
                part("A", 0, Kind::Copy(0)),
                part("A", 1, Kind::Copy(0)),
                part("A", 2, Kind::Copy(0)),
                part("T", 3, Kind::Other),
                part("A", 4, Kind::Copy(0)),
                part("A", 5, Kind::Copy(0)),
                part("A", 6, Kind::Copy(0)),
            ]
        );
    }

    /// Each place has a copy with the few bases before it. Other bases as long as two copies are at
    /// one place, and the place after it is empty.
    #[test]
    fn each_place_of_a_repeat_has_its_bases() {
        let at = |bases: &str, motif: &str| -> Vec<String> {
            let found = parts(bases.as_bytes(), motif.as_bytes());
            let found = places(&found, motif.len());
            found.into_iter().map(|own| bases[own].to_owned()).collect()
        };
        assert_eq!(at("CAGTCAGCAACAG", "CAG"), ["CAG", "TCAG", "CAA", "CAG"]);
        assert_eq!(at("CAGCAGCAGT", "CAG"), ["CAG", "CAG", "CAGT"]);
        assert_eq!(at("CAGTTTTTTCAG", "CAG"), ["CAG", "TTTTTT", "", "CAG"]);
        assert_eq!(at("AGCAGC", "CAG"), ["AG", "CAG", "C"]);
        assert_eq!(at("T", "CAG"), Vec::<String>::new());
        assert_eq!(at("", "CAG"), Vec::<String>::new());
    }

    /// The copies of a long motif differ in more bases, and each has its own length.
    #[test]
    fn copies_of_a_long_motif_can_differ_in_more_bases() {
        let motif = "GGCTGTGACCTGGGATG";
        let bases = "GGCTGTGACCTGGGATGGGCTGCGACCTGGGGTGGGCTGTGATCTGGATG";
        assert_eq!(
            cut(bases, motif),
            [
                part("GGCTGTGACCTGGGATG", 0, Kind::Copy(0)),
                part("GGCTGCGACCTGGGGTG", 1, Kind::Copy(2)),
                part("GGCTGTGATCTGGATG", 2, Kind::Copy(2)),
            ]
        );
    }

    /// Another sequence beside a copy or between two copies does not change the copies.
    #[test]
    fn another_sequence_does_not_change_the_copies_beside_it() {
        let motif = "GGCTGTGACCTGGGATG";
        let noisy = "GGCTGCGACCTGCGGTG";
        let bases = [motif, noisy, "TTTTTTTTT", noisy, motif, "ACATTACATTCA"].concat();
        assert_eq!(
            cut(&bases, motif),
            [
                part(motif, 0, Kind::Copy(0)),
                part(noisy, 1, Kind::Copy(3)),
                part("TTTTTTTTT", 2, Kind::Other),
                part(noisy, 3, Kind::Copy(3)),
                part(motif, 4, Kind::Copy(0)),
                part("ACATTACATTCA", 5, Kind::Other),
            ]
        );
    }

    #[test]
    fn bases_without_a_motif_have_one_part() {
        assert_eq!(parts(b"", b"CAG"), []);
        let other = |end| Part {
            start: 0,
            end,
            place: 0,
            kind: Kind::Other,
        };
        assert_eq!(parts(b"CAG", b""), [other(3)]);
        let all: Vec<_> = places(&[other(3)], 0);
        assert_eq!((all.len(), all[0].clone()), (1, 0..3));
        let long = vec![b'A'; MOST_CELLS / 4 + 1];
        assert_eq!(parts(&long, b"AAAT"), [other(long.len())]);
        assert!(fits(MOST_CELLS / 4, 4) && !fits(MOST_CELLS / 4 + 1, 4));
        assert!(!fits(usize::MAX, 2));
        assert_eq!(copies(b"CAG", b""), 0);
    }

    /// Copies count with one base that differs for a motif of 3 bases or more. A repeat that starts
    /// inside its motif has its bases in as many copies. An extra base or a part of another motif
    /// does not stop the count.
    #[test]
    fn reads_count_the_copies_of_the_motif() {
        assert_eq!(copies(b"CAGCAGCAGCAG", b"CAG"), 4);
        assert_eq!(copies(b"AGCAGCAGCAGC", b"CAG"), 4);
        assert_eq!(copies(b"CAGCAACAGCAG", b"CAG"), 4);
        assert_eq!(copies(b"CAGCAGTCAGCAG", b"CAG"), 4);
        assert_eq!(copies(b"cagcag", b"CAG"), 2);
        assert_eq!(copies(b"ATATGTAT", b"AT"), 3);
        assert_eq!(copies(b"", b"CAG"), 0);
    }

    /// A read with 20 flanking bases on each side of a repeat of 4 CAG. It has 2 more CAG as an
    /// insertion in the middle of the repeat.
    fn spanning(extra: u32, start: u64) -> Alignment {
        let left = b"TTGACTTGACTTGACTTGAC";
        let right = b"GTTCAGTTCAGTTCAGTTCA";
        let mut bases = left.to_vec();
        bases.extend(b"CAGCAG");
        bases.extend(b"CAG".repeat(extra as usize));
        bases.extend(b"CAGCAG");
        bases.extend(right);
        let cigar = if extra == 0 {
            vec![(Op::Match, 52)]
        } else {
            vec![(Op::Match, 26), (Op::Insertion, 3 * extra), (Op::Match, 26)]
        };
        Alignment {
            name: String::new(),
            start,
            flags: 0,
            mapq: 60,
            cigar,
            qualities: vec![30; bases.len()],
            bases,
            mate: None,
            tags: Tags::default(),
        }
    }

    #[test]
    fn spanning_reads_measure_the_repeat_between_its_flanks() {
        let span = region(120, 132);
        assert_eq!(
            measure(&spanning(0, 100), span, b"CAG"),
            Some(Length {
                bases: 12,
                copies: 4,
            })
        );
        assert_eq!(
            measure(&spanning(2, 100), span, b"CAG"),
            Some(Length {
                bases: 18,
                copies: 6,
            })
        );
        let six = b"CAG".repeat(6);
        assert_eq!(within(&spanning(2, 100), span, 3), Some(&six[..]));
        assert_eq!(measure(&spanning(0, 101), span, b"CAG"), None);
        assert_eq!(measure(&spanning(0, 100), region(10, 20), b"CAG"), None);
    }

    /// A read from 100 with its steps and its bases.
    fn aligned(cigar: &[(Op, u32)], bases: &[&str]) -> Alignment {
        Alignment {
            cigar: cigar.to_vec(),
            bases: bases.concat().into_bytes(),
            ..spanning(0, 100)
        }
    }

    /// Errors of a read beside a repeat do not move its ends.
    #[test]
    fn errors_beside_a_repeat_do_not_move_its_ends() {
        let span = region(120, 132);
        let own = |read: &Alignment| {
            within(read, span, 3).map(|bases| String::from_utf8(bases.to_vec()).unwrap())
        };
        let errors = aligned(
            &[
                (Op::Match, 5),
                (Op::Insertion, 1),
                (Op::Match, 37),
                (Op::Deletion, 1),
                (Op::Match, 9),
            ],
            &[
                "TTGACG",
                "TTGACTTGACTTGAC",
                "CAGCAGCAGCAG",
                "GTTCAGTTCA",
                "TTCAGTTCA",
            ],
        );
        assert_eq!(own(&errors).unwrap(), "CAGCAGCAGCAG");
        let clipped = aligned(
            &[(Op::SoftClip, 4), (Op::Match, 52), (Op::SoftClip, 3)],
            &[
                "GGGG",
                "TTGACTTGACTTGACTTGAC",
                "CAGCAGCAACAG",
                "GTTCAGTTCAGTTCAGTTCA",
                "GGG",
            ],
        );
        assert_eq!(own(&clipped).unwrap(), "CAGCAGCAACAG");
        let missing = aligned(
            &[(Op::Match, 19), (Op::Deletion, 2), (Op::Match, 31)],
            &["TTGACTTGACTTGACTTGA", "AGCAGCAGCAG", "GTTCAGTTCAGTTCAGTTCA"],
        );
        assert_eq!(own(&missing).unwrap(), "AGCAGCAGCAG");
        let extra = aligned(
            &[
                (Op::Match, 20),
                (Op::Insertion, 1),
                (Op::Match, 12),
                (Op::Insertion, 2),
                (Op::Match, 20),
            ],
            &[
                "TTGACTTGACTTGACTTGAC",
                "GCAGCAGCAGCAGCA",
                "GTTCAGTTCAGTTCAGTTCA",
            ],
        );
        assert_eq!(own(&extra).unwrap(), "GCAGCAGCAGCAGCA");
    }

    /// The copies that a read has more or less can be beside the repeat in its alignment. The
    /// first two bases after the repeat are those of a copy, and so is the last base before it.
    #[test]
    fn copies_beside_a_repeat_belong_to_it() {
        let span = region(120, 132);
        let (left, right) = ("TTGACTTGACTTGACTTGAG", "CATCAGTTCAGTTCAGTTCA");
        let six = "CAG".repeat(6);
        for cigar in [
            [(Op::Match, 19), (Op::Insertion, 6), (Op::Match, 33)],
            [(Op::Match, 34), (Op::Insertion, 6), (Op::Match, 18)],
        ] {
            let read = aligned(&cigar, &[left, &six, right]);
            assert_eq!(within(&read, span, 3), Some(six.as_bytes()), "{cigar:?}");
        }
        for cigar in [
            [(Op::Match, 19), (Op::Deletion, 6), (Op::Match, 27)],
            [(Op::Match, 28), (Op::Deletion, 6), (Op::Match, 18)],
        ] {
            let read = aligned(&cigar, &[left, "CAGCAG", right]);
            assert_eq!(within(&read, span, 3), Some(&b"CAGCAG"[..]), "{cigar:?}");
        }
        // With a motif of 13 bases, 6 bases are an error of the read.
        let read = aligned(
            &[(Op::Match, 19), (Op::Insertion, 6), (Op::Match, 33)],
            &[left, &six, right],
        );
        assert_eq!(within(&read, span, 13), Some(&six.as_bytes()[6..]));
    }

    /// A read without the bases beside a repeat does not span it, so it has no length there.
    #[test]
    fn reads_without_the_flanks_have_no_length() {
        let span = region(120, 132);
        for (cigar, whole) in [
            ([(Op::Match, 5), (Op::Skip, 10), (Op::Match, 45)], false),
            ([(Op::Match, 5), (Op::Skip, 42), (Op::Match, 10)], false),
            ([(Op::Match, 45), (Op::Skip, 6), (Op::Match, 10)], false),
            ([(Op::Match, 2), (Op::Skip, 3), (Op::Match, 60)], true),
            ([(Op::Match, 5), (Op::Deletion, 3), (Op::Match, 60)], false),
            ([(Op::Match, 5), (Op::Deletion, 2), (Op::Match, 60)], true),
            ([(Op::Match, 54), (Op::Deletion, 3), (Op::Match, 9)], false),
            ([(Op::Match, 57), (Op::Deletion, 3), (Op::Match, 9)], true),
        ] {
            let read = Alignment {
                start: 95,
                ..aligned(&cigar, &["ACGTT"; 14])
            };
            assert_eq!(within(&read, span, 3).is_some(), whole, "{cigar:?}");
        }
    }

    #[test]
    fn reads_make_one_or_two_alleles() {
        let two = [20, 21, 20, 42, 41, 43, 20, 42];
        let (found, of) = alleles(&two);
        assert_eq!(
            found,
            [
                Allele {
                    copies: 20,
                    least: 20,
                    most: 21,
                    reads: 4,
                },
                Allele {
                    copies: 42,
                    least: 41,
                    most: 43,
                    reads: 4,
                },
            ]
        );
        assert_eq!(of, [0, 0, 0, 1, 1, 1, 0, 1]);
        let one = [20, 21, 20, 21, 22];
        assert_eq!(alleles(&one).0.len(), 1);
        assert_eq!(alleles(&one).1, [0; 5]);
        let lone = [20, 20, 20, 20, 20, 20, 50];
        assert_eq!(alleles(&lone).0.len(), 1, "one read is not an allele");
        assert_eq!(alleles(&[]).0, []);
    }

    /// The copies of each allele and its reads, for reads with some copy numbers.
    fn split(reads: &[(u32, usize)]) -> Vec<(u32, usize)> {
        let copies: Vec<u32> = reads
            .iter()
            .flat_map(|&(copies, reads)| std::iter::repeat_n(copies, reads))
            .collect();
        let (found, _) = alleles(&copies);
        found
            .iter()
            .map(|allele| (allele.copies, allele.reads))
            .collect()
    }

    #[test]
    fn alleles_can_differ_by_one_copy() {
        assert_eq!(split(&[(12, 14), (13, 6)]), [(12, 14), (13, 6)]);
        assert_eq!(split(&[(12, 6), (13, 14)]), [(12, 6), (13, 14)]);
        assert_eq!(split(&[(12, 15), (13, 5)]), [(12, 20)], "5 of 20 reads");
        assert_eq!(split(&[(12, 4), (13, 4)]), [(12, 4), (13, 4)]);
        assert_eq!(split(&[(12, 4), (13, 3)]), [(12, 7)], "3 reads");
    }

    #[test]
    fn alleles_far_from_each_other_need_fewer_reads() {
        assert_eq!(split(&[(12, 24), (15, 6)]), [(12, 24), (15, 6)]);
        assert_eq!(split(&[(12, 25), (15, 5)]), [(12, 30)]);
        assert_eq!(split(&[(12, 18), (17, 2)]), [(12, 18), (17, 2)]);
        assert_eq!(split(&[(12, 9), (17, 3)]), [(12, 9), (17, 3)]);
        assert_eq!(split(&[(12, 9), (16, 3)]), [(12, 12)], "4 copies, 3 reads");
        assert_eq!(split(&[(12, 19), (40, 2)]), [(12, 21)], "2 of 21 reads");
        assert_eq!(split(&[(96, 14), (100, 6)]), [(96, 14), (100, 6)]);
        assert_eq!(split(&[(97, 14), (100, 6)]), [(97, 20)]);
    }

    #[test]
    fn reads_between_two_alleles_leave_one() {
        let close = [(11, 1), (12, 3), (13, 3), (14, 1)];
        assert_eq!(split(&close), [(12, 4), (13, 4)]);
        let spread = [(11, 1), (12, 3), (13, 2), (14, 2)];
        assert_eq!(split(&spread), [(12, 8)]);
    }

    #[test]
    fn an_allele_has_the_middle_copies_of_its_reads() {
        let reads = [(18, 1), (19, 2), (20, 6), (42, 2), (43, 5)];
        assert_eq!(split(&reads), [(20, 9), (43, 7)]);
    }

    /// The sum of squares finds the place, and not the number of the reads or their share of the
    /// copies.
    #[test]
    fn reads_split_where_each_side_is_closest_together() {
        let late = [(20, 6), (21, 6), (42, 4)];
        assert_eq!(split(&late), [(20, 12), (42, 4)]);
        let short = [(2, 4), (6, 4), (12, 4)];
        assert_eq!(split(&short), [(2, 8), (12, 4)]);
    }

    #[test]
    fn a_lone_long_read_does_not_hide_a_short_allele() {
        assert_eq!(split(&[(5, 4), (12, 10), (32, 1)]), [(5, 4), (12, 11)]);
    }

    #[test]
    fn histograms_draw_a_bar_for_each_copy_number() {
        assert_eq!(histogram(&[20, 20, 21, 23], 20, 23), "█▄·▄");
        assert_eq!(histogram(&[5], 5, 5), "█");
    }

    /// Each repeat has four copies, also when three copies have 12 bases or more.
    #[test]
    fn three_copies_are_no_repeat() {
        assert_eq!(tandem(b"CCGATAGATAGATACC", 0), []);
        assert_eq!(tandem(b"CCAGATTAGATTAGATTCC", 0), []);
        let spans = |bases: &[u8]| -> Vec<(u64, u64)> {
            let found = tandem(bases, 0);
            let spans = found.iter().map(|one| (one.span.start(), one.span.end()));
            spans.collect()
        };
        assert_eq!(spans(b"CCGATAGATAGATAGATACC"), [(2, 18)]);
    }
}
