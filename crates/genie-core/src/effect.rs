//! The effect of a variant on a coding transcript in HGVS notation. It is the change of the
//! coding sequence (c.) and of the protein (p.).

use std::fmt;

use vstd::prelude::*;

use crate::codon::{Code, complement, translate};
use crate::{Feature, Region, Strand};

/// How far from an exon edge a variant in an intron counts as a splice site.
const SPLICE: u64 = 2;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Effect {
    /// The change of the coding sequence, for example `c.5095C>T`.
    pub coding: Option<String>,
    /// The change of the protein, for example `p.Arg1699Trp`.
    pub protein: Option<String>,
    /// The part of the transcript outside the coding sequence, for example "intron".
    pub place: Option<&'static str>,
}

impl Effect {
    fn place(place: &'static str) -> Self {
        Self {
            coding: None,
            protein: None,
            place: Some(place),
        }
    }
}

/// One change of the genome. The deleted bases from `start` become the inserted bases.
struct Edit {
    start: u64,
    deleted: Vec<u8>,
    inserted: Vec<u8>,
    /// An insertion of the same bases as on its 5′ side, in transcript order, is a dup.
    duplicate: bool,
}

/// How far an insertion or a deletion moves at most to the 3′ end of the transcript.
const SHIFT: u64 = 1_000;

impl Edit {
    /// The change without the bases that the alleles share at their start and end.
    fn new(position: u64, reference: &[u8], alternate: &[u8]) -> Self {
        let same = |a: &u8, b: &u8| a.eq_ignore_ascii_case(b);
        let prefix = reference
            .iter()
            .zip(alternate)
            .take_while(|(a, b)| same(a, b))
            .count();
        let (reference, alternate) = (&reference[prefix..], &alternate[prefix..]);
        let suffix = reference
            .iter()
            .rev()
            .zip(alternate.iter().rev())
            .take_while(|(a, b)| same(a, b))
            .count();
        Self {
            start: position + prefix as u64,
            deleted: reference[..reference.len() - suffix].to_ascii_uppercase(),
            inserted: alternate[..alternate.len() - suffix].to_ascii_uppercase(),
            duplicate: false,
        }
    }

    fn end(&self) -> u64 {
        self.start + self.deleted.len() as u64
    }

    /// The insertion or the deletion at the place nearest the 3′ end of the transcript that
    /// gives the same sequence, where HGVS names it. It stays in the span of the transcript.
    fn shifted(
        mut self,
        forward: bool,
        span: Region,
        bases: &mut dyn FnMut(Region) -> Option<Vec<u8>>,
    ) -> Self {
        let deletion = self.inserted.is_empty();
        let mut unit = match (self.deleted.is_empty(), deletion) {
            (false, true) => self.deleted.clone(),
            (true, false) => self.inserted.clone(),
            _ => return self,
        };
        let length = unit.len() as u64;
        if forward {
            let (from, to) = (self.end(), (self.end() + SHIFT).min(span.end()));
            if let Some(after) = (from < to)
                .then(|| bases(Region::between(from, to)))
                .flatten()
            {
                for base in after.iter().map(u8::to_ascii_uppercase) {
                    if base != unit[0] {
                        break;
                    }
                    unit.rotate_left(1);
                    self.start += 1;
                }
            }
        } else {
            let (from, to) = (
                self.start.saturating_sub(SHIFT).max(span.start()),
                self.start,
            );
            if let Some(before) = (from < to)
                .then(|| bases(Region::between(from, to)))
                .flatten()
            {
                for base in before.iter().rev().map(u8::to_ascii_uppercase) {
                    if Some(&base) != unit.last() {
                        break;
                    }
                    unit.rotate_right(1);
                    self.start -= 1;
                }
            }
        }
        if deletion {
            self.deleted = unit;
            return self;
        }
        let side = if forward {
            Region::between(self.start.saturating_sub(length), self.start)
        } else {
            Region::between(self.start, self.start + length)
        };
        self.duplicate = side.len() == length
            && bases(side).is_some_and(|found| found.eq_ignore_ascii_case(&unit));
        self.inserted = unit;
        self
    }
}

fn reverse_complement(bases: &[u8]) -> Vec<u8> {
    bases.iter().rev().map(|base| complement(*base)).collect()
}

fn amino(letter: u8) -> &'static str {
    const NAMES: [(u8, &str); 22] = [
        (b'A', "Ala"),
        (b'R', "Arg"),
        (b'N', "Asn"),
        (b'D', "Asp"),
        (b'C', "Cys"),
        (b'Q', "Gln"),
        (b'E', "Glu"),
        (b'G', "Gly"),
        (b'H', "His"),
        (b'I', "Ile"),
        (b'L', "Leu"),
        (b'K', "Lys"),
        (b'M', "Met"),
        (b'F', "Phe"),
        (b'P', "Pro"),
        (b'S', "Ser"),
        (b'T', "Thr"),
        (b'W', "Trp"),
        (b'Y', "Tyr"),
        (b'V', "Val"),
        (b'*', "Ter"),
        (b'U', "Sec"),
    ];
    NAMES
        .iter()
        .find(|(known, _)| *known == letter)
        .map_or("Xaa", |(_, name)| name)
}

fn aminos(letters: &[u8]) -> String {
    letters.iter().map(|letter| amino(*letter)).collect()
}

/// The amino acids of the codons of the coding part of a transcript, by a genetic code. The first
/// codon is methionine when exon bases come before it, because some genes start with another codon
/// than ATG, for example CTG in LCK. Without these bases, the start of the coding part can be
/// unknown. A first codon that lacks bases is unknown (X).
///
/// A stop codon before the last codon is an amino acid too, because the coding part goes on after
/// it. TGA is then selenocysteine (U), as in TXNRD2, and the other two are unknown (X).
pub fn protein(transcript: &Feature, coding: &[u8], code: Code) -> Vec<u8> {
    let coding = padded(transcript, coding);
    let codons = coding.as_chunks::<3>().0;
    let whole = transcript.frame() == 0;
    let before = coding_position(transcript, Exonic::Before(1), 0).is_some();
    let inside = codons.len().saturating_sub(1);
    let letters = codons.iter().enumerate();
    let letters = letters.map(|(at, codon)| match translate(*codon, code) {
        _ if at == 0 && whole && (before || code.starts(*codon)) => b'M',
        b'*' if at < inside && codon.eq_ignore_ascii_case(b"TGA") => b'U',
        b'*' if at < inside => b'X',
        letter => letter,
    });
    letters.collect()
}

/// The coding bases of a transcript with N for each base that its first codon lacks. So the codons
/// start at each third base.
fn padded(transcript: &Feature, coding: &[u8]) -> Vec<u8> {
    let mut bases = vec![b'N'; usize::from(transcript.frame())];
    bases.extend(coding);
    bases
}

/// A change of a coding sequence, in the order of the transcript. The `lost` bases from the place
/// `at` become `gained` bases.
#[derive(Debug, Clone, Copy)]
struct Swap {
    at: usize,
    lost: usize,
    gained: usize,
}

impl Swap {
    /// Whether the change moves the reading frame after it.
    fn shifts(self) -> bool {
        !self.lost.abs_diff(self.gained).is_multiple_of(3)
    }

    /// The codon of the reference that a codon of the changed sequence is. Nothing for a codon
    /// with changed bases and for the codons after a shift of the frame.
    fn source(self, codon: usize) -> Option<usize> {
        if 3 * codon + 3 <= self.at {
            return Some(codon);
        }
        let after = (3 * codon).checked_sub(self.at + self.gained)?;
        (!self.shifts()).then_some((self.at + self.lost + after) / 3)
    }

    /// The protein of the changed sequence, up to and with its first stop codon. The codons that
    /// the change leaves whole have the amino acids of the reference.
    fn protein(self, changed: &[u8], reference: &[u8], code: Code) -> Vec<u8> {
        let mut protein = Vec::with_capacity(changed.len() / 3);
        for (at, codon) in changed.as_chunks::<3>().0.iter().enumerate() {
            let known = self.source(at).and_then(|codon| reference.get(codon));
            let letter = known.copied().unwrap_or_else(|| translate(*codon, code));
            protein.push(letter);
            if letter == b'*' {
                break;
            }
        }
        protein
    }
}

/// The HGVS name of the change of a protein. The two proteins end at their stop codon, if they
/// have one.
fn protein_change(reference: &[u8], alternate: &[u8], swap: Swap) -> String {
    let name = |index: usize| {
        let letter = reference.get(index).copied().unwrap_or(b'X');
        format!("{}{}", amino(letter), index + 1)
    };
    let range = |first: usize, last: usize| {
        if first == last {
            name(first)
        } else {
            format!("{}_{}", name(first), name(last))
        }
    };
    // The first codon with changed bases, and the one after the last. An insertion between two
    // codons changes no codon.
    let (from, to) = (swap.at / 3, (swap.at + swap.lost).div_ceil(3));
    if reference == alternate {
        let last = reference.len().saturating_sub(1);
        let first = from.min(last);
        return format!("p.{}=", range(first, (to.max(1) - 1).clamp(first, last)));
    }
    let same = reference.iter().zip(alternate);
    let first = same.take_while(|(a, b)| a == b).count();
    if first == 0 && reference.first() == Some(&b'M') {
        return "p.Met1?".to_owned();
    }
    let ends = alternate.last() == Some(&b'*');
    // The last codon stays the last when the protein changes its length as the bases do.
    let stays = 3 * alternate.len() + swap.lost == 3 * reference.len() + swap.gained;
    let stops = ends && !stays;
    if stops && alternate.len() == first + 1 {
        return format!("p.{}Ter", name(first));
    }
    if reference.get(first) == Some(&b'*') && !(ends && stays) {
        let next = alternate.get(first).copied().unwrap_or(b'X');
        return format!("p.{}{}extTer?", name(first), amino(next));
    }
    if swap.shifts() {
        return format!("p.{}fs", name(first));
    }
    // The amino acids that go out and in. A new stop codon ends the ones that go in.
    let (lost, gained) = if stops {
        (to.max(first) - first, &alternate[first..])
    } else {
        let (old, new) = (&reference[first..], &alternate[first..]);
        // Nothing comes before the first amino acid, so a change there names it.
        let ends = old.iter().skip(usize::from(first == 0)).rev();
        let ends = ends.zip(new.iter().rev());
        let shared = ends.take_while(|(a, b)| a == b).count();
        (old.len() - shared, &new[..new.len() - shared])
    };
    let copied = gained.len();
    if lost == 0 && first >= copied && reference[first - copied..first] == *gained {
        return format!("p.{}dup", range(first - copied, first - 1));
    }
    if let Some(before) = first.checked_sub(1).filter(|_| lost == 0) {
        return format!("p.{}ins{}", range(before, first), aminos(gained));
    }
    let place = range(first, first + lost.max(1) - 1);
    match (lost, copied) {
        (1, 1) => format!("p.{place}{}", aminos(gained)),
        (_, 0) => format!("p.{place}del"),
        _ => format!("p.{place}delins{}", aminos(gained)),
    }
}

verus! {

/// The number of bases of a region.
pub open spec fn spec_length(region: Region) -> int {
    region.spec_end() - region.spec_start()
}

/// The bases of regions, one after the other.
pub open spec fn spec_total(blocks: Seq<Region>) -> int
    decreases blocks.len(),
{
    if blocks.len() == 0 {
        0
    } else {
        spec_total(blocks.drop_last()) + spec_length(blocks.last())
    }
}

/// A region holds another region.
pub open spec fn spec_inside(part: Region, whole: Region) -> bool {
    whole.spec_start() <= part.spec_start() && part.spec_end() <= whole.spec_end()
}

/// The position of the base at the place `index` of regions, one after the other, from 0. It
/// gives the region of the place, and the position of the place in that region.
pub open spec fn spec_base(blocks: Seq<Region>, index: int) -> int
    decreases blocks.len(),
{
    if blocks.len() == 0 {
        0
    } else {
        let before = spec_total(blocks.drop_last());
        if index < before {
            spec_base(blocks.drop_last(), index)
        } else {
            blocks.last().spec_start() + (index - before)
        }
    }
}

/// The position of the base at the place `place` of a coding sequence, from 0, in the order of
/// the transcript. On the forward strand, the coding sequence has the bases of the coding parts
/// in the order of the genome. On the reverse strand, it starts at their last base.
pub open spec fn spec_coding_base(blocks: Seq<Region>, forward: bool, place: int) -> int {
    if forward {
        spec_base(blocks, place)
    } else {
        spec_base(blocks, spec_total(blocks) - 1 - place)
    }
}

/// The bases of the first regions are no more than the bases of all of them.
proof fn lemma_total_grows(blocks: Seq<Region>, count: int)
    requires
        0 <= count <= blocks.len(),
        forall|at: int| 0 <= at < blocks.len() ==> spec_length(#[trigger] blocks[at]) >= 0,
    ensures
        spec_total(blocks.subrange(0, count)) <= spec_total(blocks),
    decreases blocks.len(),
{
    if count < blocks.len() {
        lemma_total_grows(blocks.drop_last(), count);
        assert(blocks.drop_last().subrange(0, count) =~= blocks.subrange(0, count));
    } else {
        assert(blocks.subrange(0, count) =~= blocks);
    }
}

/// The base at a place before the end of the first `count` regions is the same for these
/// regions and for all the regions.
proof fn lemma_base_prefix(blocks: Seq<Region>, count: int, index: int)
    requires
        0 <= count <= blocks.len(),
        index < spec_total(blocks.subrange(0, count)),
        forall|at: int| 0 <= at < blocks.len() ==> spec_length(#[trigger] blocks[at]) >= 0,
    ensures
        spec_base(blocks.subrange(0, count), index) == spec_base(blocks, index),
    decreases blocks.len(),
{
    if count < blocks.len() {
        let shorter = blocks.drop_last();
        assert(shorter.subrange(0, count) =~= blocks.subrange(0, count));
        lemma_total_grows(shorter, count);
        lemma_base_prefix(shorter, count, index);
    } else {
        assert(blocks.subrange(0, count) =~= blocks);
    }
}

/// After the region `at`, the parts of `slice` still have the bases of the regions from `from`
/// on. The parts before have bases before the region, and a new last part has the bases of the
/// region from the place `low` on.
proof fn lemma_slice_bases(
    blocks: Seq<Region>,
    at: int,
    old: Seq<Region>,
    found: Seq<Region>,
    from: int,
    low: int,
)
    requires
        0 <= at < blocks.len(),
        forall|index: int| 0 <= index < spec_total(old) ==> #[trigger] spec_base(old, index)
            == spec_base(blocks.subrange(0, at), from + index),
        spec_total(old) == 0 || from + spec_total(old) <= spec_total(blocks.subrange(0, at)),
        found == old || ({
            &&& found.len() > 0
            &&& found.drop_last() == old
            &&& spec_total(old) == low - from
            &&& spec_total(blocks.subrange(0, at)) <= low
            &&& found.last().spec_start() == blocks[at].spec_start() + low - spec_total(
                blocks.subrange(0, at),
            )
        }),
    ensures
        forall|index: int| 0 <= index < spec_total(found) ==> #[trigger] spec_base(found, index)
            == spec_base(blocks.subrange(0, at + 1), from + index),
{
    let upto = blocks.subrange(0, at + 1);
    assert(upto.drop_last() =~= blocks.subrange(0, at));
    assert forall|index: int| 0 <= index < spec_total(found) implies #[trigger] spec_base(
        found,
        index,
    ) == spec_base(upto, from + index) by {
        if index < spec_total(old) {
            assert(spec_base(old, index) == spec_base(blocks.subrange(0, at), from + index));
        }
    }
}

/// The bases of regions, or nothing when they are more than 64-bit numbers hold.
pub fn total(blocks: &[Region]) -> (total: Option<u64>)
    ensures
        match total {
            Some(total) => total == spec_total(blocks@),
            None => spec_total(blocks@) > u64::MAX,
        },
{
    Region::ordered_all(blocks);
    let mut sum: u64 = 0;
    let mut at: usize = 0;
    while at < blocks.len()
        invariant
            at <= blocks.len(),
            sum == spec_total(blocks@.subrange(0, at as int)),
            forall|index: int| 0 <= index < blocks@.len() ==> spec_length(#[trigger] blocks@[index]) >= 0,
        decreases blocks.len() - at,
    {
        let length = blocks[at].len();
        proof {
            assert(blocks@.subrange(0, at + 1).drop_last() =~= blocks@.subrange(0, at as int));
        }
        let Some(next) = sum.checked_add(length) else {
            proof {
                lemma_total_grows(blocks@, at + 1);
            }
            return None;
        };
        sum = next;
        at += 1;
    }
    proof {
        assert(blocks@.subrange(0, blocks@.len() as int) =~= blocks@);
    }
    Some(sum)
}

/// The parts of regions with the bases from `from` to `to` of the regions, one after the other,
/// in the order of the regions. Each part is inside its region. The base at each place of the
/// parts is the base at the same place plus `from` of the regions.
pub fn slice(blocks: &[Region], from: u64, to: u64) -> (found: Vec<Region>)
    requires
        from <= to <= spec_total(blocks@) <= u64::MAX,
    ensures
        spec_total(found@) == to - from,
        forall|at: int| 0 <= at < found@.len() ==> exists|block: int|
            0 <= block < blocks@.len() && spec_inside(#[trigger] found@[at], blocks@[block]),
        forall|index: int|
            0 <= index < to - from ==> #[trigger] spec_base(found@, index) == spec_base(
                blocks@,
                from + index,
            ),
{
    Region::ordered_all(blocks);
    let mut found: Vec<Region> = Vec::new();
    let mut before: u64 = 0;
    let mut at: usize = 0;
    while at < blocks.len()
        invariant
            at <= blocks.len(),
            from <= to <= spec_total(blocks@) <= u64::MAX,
            forall|index: int| 0 <= index < blocks@.len() ==> spec_length(#[trigger] blocks@[index]) >= 0,
            before == spec_total(blocks@.subrange(0, at as int)),
            spec_total(found@) == (if to <= before {
                to - from
            } else if from <= before {
                before - from
            } else {
                0
            }),
            forall|part: int| 0 <= part < found@.len() ==> exists|block: int|
                0 <= block < blocks@.len() && spec_inside(#[trigger] found@[part], blocks@[block]),
            forall|index: int|
                0 <= index < spec_total(found@) ==> #[trigger] spec_base(found@, index)
                    == spec_base(blocks@.subrange(0, at as int), from + index),
        decreases blocks.len() - at,
    {
        let block = blocks[at];
        let length = block.len();
        proof {
            assert(blocks@.subrange(0, at + 1).drop_last() =~= blocks@.subrange(0, at as int));
            lemma_total_grows(blocks@, at + 1);
        }
        let end = before + length;
        let low = if from > before {
            from
        } else {
            before
        };
        let high = if to < end {
            to
        } else {
            end
        };
        let ghost old_found = found@;
        if low < high {
            let start = block.start();
            let part = Region::between(start + (low - before), start + (high - before));
            found.push(part);
            proof {
                assert(found@.drop_last() =~= old_found);
                assert(spec_inside(part, blocks@[at as int]));
                assert forall|index: int| 0 <= index < found@.len() implies exists|block: int|
                    0 <= block < blocks@.len() && spec_inside(
                        #[trigger] found@[index],
                        blocks@[block],
                    ) by {
                    if index < old_found.len() {
                        assert(found@[index] == old_found[index]);
                    } else {
                        assert(found@[index] == part);
                    }
                }
            };
        }
        proof {
            lemma_slice_bases(blocks@, at as int, old_found, found@, from as int, low as int);
        }
        before = end;
        at += 1;
    }
    proof {
        assert(blocks@.subrange(0, blocks@.len() as int) =~= blocks@);
    }
    found
}

/// The first and the end position that each exon shares with the coding part, in the order of
/// the exons. Exons that share no position with it give nothing.
pub open spec fn spec_shared(exons: Seq<Region>, coding: Region) -> Seq<(int, int)>
    decreases exons.len(),
{
    if exons.len() == 0 {
        Seq::empty()
    } else {
        let exon = exons.last();
        let start = if exon.spec_start() >= coding.spec_start() {
            exon.spec_start()
        } else {
            coding.spec_start()
        };
        let end = if exon.spec_end() <= coding.spec_end() {
            exon.spec_end()
        } else {
            coding.spec_end()
        };
        let before = spec_shared(exons.drop_last(), coding);
        if start < end {
            before.push((start as int, end as int))
        } else {
            before
        }
    }
}

/// The parts of exons in a coding part. Each exon that shares positions with the coding part
/// gives a part with the shared positions, in the order of the exons.
fn coding_parts(exons: &[Region], coding: Region) -> (parts: Vec<Region>)
    ensures
        parts@.len() == spec_shared(exons@, coding).len(),
        forall|at: int|
            0 <= at < parts@.len() ==> (#[trigger] parts@[at]).spec_start() == spec_shared(
                exons@,
                coding,
            )[at].0 && parts@[at].spec_end() == spec_shared(exons@, coding)[at].1,
{
    let mut parts: Vec<Region> = Vec::new();
    let mut at: usize = 0;
    while at < exons.len()
        invariant
            at <= exons.len(),
            parts@.len() == spec_shared(exons@.subrange(0, at as int), coding).len(),
            forall|part: int|
                0 <= part < parts@.len() ==> (#[trigger] parts@[part]).spec_start()
                    == spec_shared(exons@.subrange(0, at as int), coding)[part].0
                    && parts@[part].spec_end() == spec_shared(
                    exons@.subrange(0, at as int),
                    coding,
                )[part].1,
        decreases exons.len() - at,
    {
        proof {
            assert(exons@.subrange(0, at + 1).drop_last() =~= exons@.subrange(0, at as int));
        }
        let ghost old_parts = parts@;
        if let Some(part) = exons[at].intersection(coding) {
            parts.push(part);
        }
        proof {
            let shared = spec_shared(exons@.subrange(0, at + 1), coding);
            let before = spec_shared(exons@.subrange(0, at as int), coding);
            assert(exons@.subrange(0, at + 1).last() == exons@[at as int]);
            assert forall|part: int| 0 <= part < parts@.len() implies (
            #[trigger] parts@[part]).spec_start() == shared[part].0 && parts@[part].spec_end()
                == shared[part].1 by {
                if part < old_parts.len() {
                    assert(parts@[part] == old_parts[part]);
                    assert(shared[part] == before[part]);
                }
            }
        }
        at += 1;
    }
    proof {
        assert(exons@.subrange(0, exons@.len() as int) =~= exons@);
    }
    parts
}

/// The place of the first base of the amino acid `amino`, from 1, in the coding bases, from 0. The
/// first codon lacks `frame` bases.
pub open spec fn spec_codon(amino: int, frame: int) -> int {
    if amino == 1 {
        0
    } else {
        3 * (amino - 1) - frame
    }
}

/// The bases of regions one after the other, as a transcript splices its exons or its coding
/// parts. It keeps the regions in genome order, the number of their bases, and the strand.
struct Spliced {
    blocks: Vec<Region>,
    length: u64,
    forward: bool,
}

impl Spliced {
    /// The length is the number of bases of the regions.
    #[verifier::type_invariant]
    spec fn counted(self) -> bool {
        self.length == spec_total(self.blocks@)
    }

    /// The bases of regions in genome order, or nothing when they are more than 64-bit numbers
    /// hold.
    fn with_parts(blocks: Vec<Region>, forward: bool) -> (coding: Option<Self>)
        ensures
            match coding {
                Some(coding) => coding.blocks@ == blocks@ && coding.forward == forward,
                None => spec_total(blocks@) > u64::MAX,
            },
    {
        let length = total(blocks.as_slice())?;
        Some(Self { blocks, length, forward })
    }

    /// The first place of a genome position in the bases in genome order. Nothing when no
    /// region has the position.
    fn index(&self, position: u64) -> (place: Option<u64>)
        ensures
            match place {
                Some(place) => place < spec_total(self.blocks@) && spec_base(
                    self.blocks@,
                    place as int,
                ) == position && forall|other: int|
                    0 <= other < place ==> #[trigger] spec_base(self.blocks@, other) != position,
                None => (forall|other: int|
                    0 <= other < spec_total(self.blocks@) ==> #[trigger] spec_base(
                        self.blocks@,
                        other,
                    ) != position) && forall|block: int|
                    0 <= block < self.blocks@.len() ==> !(#[trigger] self.blocks@[block]).has(
                        position,
                    ),
            },
    {
        proof {
            use_type_invariant(self);
        }
        let blocks = self.blocks.as_slice();
        Region::ordered_all(blocks);
        let mut before: u64 = 0;
        let mut at: usize = 0;
        while at < blocks.len()
            invariant
                blocks@ == self.blocks@,
                at <= blocks.len(),
                spec_total(blocks@) <= u64::MAX,
                forall|index: int|
                    0 <= index < blocks@.len() ==> spec_length(#[trigger] blocks@[index]) >= 0,
                before == spec_total(blocks@.subrange(0, at as int)),
                forall|other: int|
                    0 <= other < before ==> #[trigger] spec_base(blocks@, other) != position,
                forall|block: int| 0 <= block < at ==> !(#[trigger] blocks@[block]).has(position),
            decreases blocks.len() - at,
        {
            let block = blocks[at];
            proof {
                assert(blocks@.subrange(0, at + 1).drop_last() =~= blocks@.subrange(0, at as int));
                lemma_total_grows(blocks@, at + 1);
            }
            if block.contains(position) {
                let place = before + (position - block.start());
                proof {
                    lemma_base_prefix(blocks@, at + 1, place as int);
                    assert forall|other: int| 0 <= other < place implies #[trigger] spec_base(
                        blocks@,
                        other,
                    ) != position by {
                        if other >= before {
                            lemma_base_prefix(blocks@, at + 1, other);
                        }
                    }
                }
                return Some(place);
            }
            let length = block.len();
            proof {
                assert forall|other: int| 0 <= other < before + length implies #[trigger] spec_base(
                    blocks@,
                    other,
                ) != position by {
                    if other >= before {
                        lemma_base_prefix(blocks@, at + 1, other);
                    }
                }
            }
            before += length;
            at += 1;
        }
        proof {
            assert(blocks@.subrange(0, blocks@.len() as int) =~= blocks@);
        }
        None
    }

    /// The number of a genome position, from 1. It is the place of its base in the order of the
    /// transcript, plus 1. For the coding parts, this is its c. number. Nothing when no region
    /// has the position.
    fn number(&self, position: u64) -> (number: Option<u64>)
        ensures
            match number {
                Some(number) => 1 <= number <= spec_total(self.blocks@) && spec_coding_base(
                    self.blocks@,
                    self.forward,
                    number - 1,
                ) == position,
                None => (forall|other: int|
                    0 <= other < spec_total(self.blocks@) ==> #[trigger] spec_base(
                        self.blocks@,
                        other,
                    ) != position) && forall|block: int|
                    0 <= block < self.blocks@.len() ==> !(#[trigger] self.blocks@[block]).has(
                        position,
                    ),
            },
    {
        proof {
            use_type_invariant(self);
        }
        let index = self.index(position)?;
        Some(
            if self.forward {
                index + 1
            } else {
                self.length - index
            },
        )
    }

    /// The parts of the coding bases of the amino acids `first` to `last` of the protein, from
    /// 1, in genome order. The first codon lacks `frame` bases. Nothing when the amino acids are
    /// not all in the protein.
    fn aminos(&self, first: u64, last: u64, frame: u64) -> (found: Option<Vec<Region>>)
        requires
            frame <= 2,
        ensures
            match found {
                Some(parts) => {
                    &&& 1 <= first <= last
                    &&& 3 * last - frame <= spec_total(self.blocks@)
                    &&& spec_total(parts@) == 3 * last - frame - spec_codon(
                        first as int,
                        frame as int,
                    )
                    &&& forall|index: int|
                        0 <= index < spec_total(parts@) ==> #[trigger] spec_base(parts@, index)
                            == spec_coding_base(
                            self.blocks@,
                            self.forward,
                            if self.forward {
                                spec_codon(first as int, frame as int) + index
                            } else {
                                3 * last - frame - 1 - index
                            },
                        )
                },
                None => !(1 <= first <= last && 3 * last - frame <= spec_total(self.blocks@)),
            },
    {
        proof {
            use_type_invariant(self);
        }
        if first == 0 || last < first {
            return None;
        }
        let to = (last - 1).checked_mul(3)?.checked_add(3 - frame)?;
        if to > self.length {
            return None;
        }
        let from = if first == 1 {
            0
        } else {
            (first - 1) * 3 - frame
        };
        let (from, to) = if self.forward {
            (from, to)
        } else {
            (self.length - to, self.length - from)
        };
        Some(slice(self.blocks.as_slice(), from, to))
    }
}

/// The place of an exon base from the coding sequence, in the order of the transcript.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Exonic {
    /// The name c.-N, for N bases before the first coding base.
    Before(u64),
    /// The name c.N, for the coding base N, from 1.
    Coding(u64),
    /// The name c.*N, for N bases after the last coding base.
    After(u64),
}

/// The c. name of a position. The position is an exon base or a position of an intron. In the
/// order of the transcript, an intron position is N bases after an exon base (c.X+N) or N bases
/// before it (c.X-N).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Name {
    Exon(Exonic),
    After(Exonic, u64),
    Before(Exonic, u64),
}

/// True when a name is the name of the place `place` of the exon bases, in the order of the
/// transcript. The first coding base is at the place `first`, and there are `coding` coding bases.
spec fn spec_names(name: Exonic, place: int, first: int, coding: int) -> bool {
    match name {
        Exonic::Before(count) => count >= 1 && place == first - count,
        Exonic::Coding(number) => 1 <= number <= coding && place == first + number - 1,
        Exonic::After(count) => count >= 1 && place == first + coding + count - 1,
    }
}

/// True when an exon has a position.
spec fn spec_exon(exons: Seq<Region>, position: int) -> bool {
    exists|block: int|
        #![trigger exons[block]]
        0 <= block < exons.len() && exons[block].spec_start() <= position < exons[block].spec_end()
}

/// True when `left` and `right` are the exon bases nearest a position that no exon has. `left`
/// is before it and `right` is after it, in the order of the genome.
spec fn spec_sides(exons: Seq<Region>, position: int, left: int, right: int) -> bool {
    &&& !spec_exon(exons, position)
    &&& spec_exon(exons, left) && left < position
    &&& spec_exon(exons, right) && position < right
    &&& forall|base: int| #[trigger] spec_exon(exons, base) && base < position ==> base <= left
    &&& forall|base: int| #[trigger] spec_exon(exons, base) && position < base ==> right <= base
}

/// The number of bases from one position to another.
spec fn spec_distance(a: int, b: int) -> int {
    if a <= b {
        b - a
    } else {
        a - b
    }
}

/// Of the exon bases nearest a position, the base before it in the order of the transcript.
spec fn spec_up(forward: bool, left: int, right: int) -> int {
    if forward {
        left
    } else {
        right
    }
}

/// Of the exon bases nearest a position, the base after it in the order of the transcript.
spec fn spec_down(forward: bool, left: int, right: int) -> int {
    if forward {
        right
    } else {
        left
    }
}

/// The c. names of the positions of a transcript. A name is a number in the coding sequence, and
/// -N before it and *N after it in the exons. In an intron, a name is the nearest exon base with
/// the distance from it.
struct Places {
    /// The exons in genome order, and the strand.
    exons: Spliced,
    /// The place of the first coding base among the exon bases, in transcript order.
    first: u64,
    /// The number of coding bases.
    coding: u64,
}

impl Places {
    /// True when a name is a c. name of the exon base at a position. The name is the name of a
    /// place of the exon bases, in the order of the transcript, whose base is at the position.
    spec fn spec_exonic(self, name: Exonic, position: int) -> bool {
        exists|place: int|
            #![trigger spec_coding_base(self.exons.blocks@, self.exons.forward, place)]
            0 <= place < spec_total(self.exons.blocks@) && spec_coding_base(
                self.exons.blocks@,
                self.exons.forward,
                place,
            ) == position && spec_names(name, place, self.first as int, self.coding as int)
    }

    /// The names of the positions of exons, for a coding sequence of `coding` bases that starts
    /// at the position `start`. Nothing when no exon has `start`.
    fn with_start(exons: Spliced, start: u64, coding: u64) -> (places: Option<Self>)
        ensures
            match places {
                Some(places) => {
                    &&& places.exons.blocks@ == exons.blocks@
                    &&& places.exons.forward == exons.forward
                    &&& places.coding == coding
                    &&& places.first < spec_total(exons.blocks@)
                    &&& spec_coding_base(exons.blocks@, exons.forward, places.first as int)
                        == start
                },
                None => !spec_exon(exons.blocks@, start as int),
            },
    {
        let first = exons.number(start)? - 1;
        Some(Self { exons, first, coding })
    }

    /// The c. name of an exon base. Nothing for a position that no exon has.
    fn exonic(&self, position: u64) -> (found: Option<Exonic>)
        ensures
            match found {
                Some(name) => self.spec_exonic(name, position as int),
                None => !spec_exon(self.exons.blocks@, position as int),
            },
    {
        let at = self.exons.number(position)? - 1;
        Some(
            if at < self.first {
                Exonic::Before(self.first - at)
            } else if at - self.first < self.coding {
                Exonic::Coding(at - self.first + 1)
            } else {
                Exonic::After(at - self.first - self.coding + 1)
            },
        )
    }

    /// The exon bases nearest a position before it and after it, in the order of the genome, for
    /// a position that no exon has. They are the last base of the exons that end at or before the
    /// position, and the first base of the exons after it.
    fn sides(&self, position: u64) -> (found: (Option<u64>, Option<u64>))
        requires
            !spec_exon(self.exons.blocks@, position as int),
        ensures
            match found.0 {
                Some(left) => spec_exon(self.exons.blocks@, left as int) && left < position
                    && forall|base: int| #[trigger]
                        spec_exon(self.exons.blocks@, base) && base < position ==> base <= left,
                None => forall|base: int| #[trigger]
                    spec_exon(self.exons.blocks@, base) ==> position < base,
            },
            match found.1 {
                Some(right) => spec_exon(self.exons.blocks@, right as int) && position < right
                    && forall|base: int| #[trigger]
                        spec_exon(self.exons.blocks@, base) && position < base ==> right <= base,
                None => forall|base: int| #[trigger]
                    spec_exon(self.exons.blocks@, base) ==> base < position,
            },
    {
        let blocks = self.exons.blocks.as_slice();
        Region::ordered_all(blocks);
        let mut left: Option<u64> = None;
        let mut right: Option<u64> = None;
        let mut at: usize = 0;
        while at < blocks.len()
            invariant
                blocks@ == self.exons.blocks@,
                at <= blocks.len(),
                !spec_exon(blocks@, position as int),
                forall|index: int|
                    0 <= index < blocks@.len() ==> #[trigger] blocks@[index].spec_start()
                        <= blocks@[index].spec_end(),
                match left {
                    Some(left) => left < position && spec_exon(blocks@, left as int) && forall|
                        block: int,
                    |
                        0 <= block < at && (#[trigger] blocks@[block]).spec_start()
                            < blocks@[block].spec_end() && blocks@[block].spec_end() <= position
                            ==> blocks@[block].spec_end() - 1 <= left,
                    None => forall|block: int|
                        0 <= block < at && (#[trigger] blocks@[block]).spec_start()
                            < blocks@[block].spec_end() ==> position < blocks@[block].spec_end(),
                },
                match right {
                    Some(right) => position < right && spec_exon(blocks@, right as int) && forall|
                        block: int,
                    |
                        0 <= block < at && (#[trigger] blocks@[block]).spec_start()
                            < blocks@[block].spec_end() && position < blocks@[block].spec_start()
                            ==> right <= blocks@[block].spec_start(),
                    None => forall|block: int|
                        0 <= block < at && (#[trigger] blocks@[block]).spec_start()
                            < blocks@[block].spec_end() ==> blocks@[block].spec_start() <= position,
                },
            decreases blocks.len() - at,
        {
            let exon = blocks[at];
            if exon.start() < exon.end() {
                if exon.end() <= position {
                    let last = exon.end() - 1;
                    left = Some(
                        match left {
                            Some(left) => left.max(last),
                            None => last,
                        },
                    );
                } else if exon.start() > position {
                    right = Some(
                        match right {
                            Some(right) => right.min(exon.start()),
                            None => exon.start(),
                        },
                    );
                }
            }
            at += 1;
        }
        proof {
            let exons = blocks@;
            assert forall|base: int| #[trigger] spec_exon(exons, base) implies (base < position
                ==> left.is_some() && base <= left->Some_0) && (position < base ==> right.is_some()
                && right->Some_0 <= base) && (left is None ==> position < base) && (right is None
                ==> base < position) by {
                let block = choose|block: int|
                    #![trigger exons[block]]
                    0 <= block < exons.len() && exons[block].spec_start() <= base
                        < exons[block].spec_end();
                assert(!(exons[block].spec_start() <= position < exons[block].spec_end()));
            }
        }
        (left, right)
    }

    /// The c. name of a position of the transcript. A position of an intron takes the nearest
    /// exon base before it or after it in the order of the transcript. In the middle of the
    /// intron, it takes the base before it, as HGVS asks. Nothing for a position before all the
    /// exon bases or after them.
    fn place(&self, position: u64) -> (found: Option<Name>)
        ensures
            match found {
                Some(Name::Exon(name)) => self.spec_exonic(name, position as int),
                Some(Name::After(name, distance)) => exists|left: int, right: int|
                    #![trigger spec_sides(self.exons.blocks@, position as int, left, right)]
                    {
                        let (up, down) = (
                            spec_up(self.exons.forward, left, right),
                            spec_down(self.exons.forward, left, right),
                        );
                        &&& spec_sides(self.exons.blocks@, position as int, left, right)
                        &&& distance == spec_distance(up, position as int)
                        &&& distance <= spec_distance(down, position as int)
                        &&& self.spec_exonic(name, up)
                    },
                Some(Name::Before(name, distance)) => exists|left: int, right: int|
                    #![trigger spec_sides(self.exons.blocks@, position as int, left, right)]
                    {
                        let (up, down) = (
                            spec_up(self.exons.forward, left, right),
                            spec_down(self.exons.forward, left, right),
                        );
                        &&& spec_sides(self.exons.blocks@, position as int, left, right)
                        &&& distance == spec_distance(down, position as int)
                        &&& distance < spec_distance(up, position as int)
                        &&& self.spec_exonic(name, down)
                    },
                None => !spec_exon(self.exons.blocks@, position as int) && forall|
                    left: int,
                    right: int,
                | !#[trigger] spec_sides(self.exons.blocks@, position as int, left, right),
            },
    {
        if let Some(name) = self.exonic(position) {
            return Some(Name::Exon(name));
        }
        let (left, right) = self.sides(position);
        let (left, right) = (left?, right?);
        proof {
            assert(spec_sides(self.exons.blocks@, position as int, left as int, right as int));
        }
        let forward = self.exons.forward;
        let (to_up, to_down) = if forward {
            (position - left, right - position)
        } else {
            (right - position, position - left)
        };
        if to_up <= to_down {
            let up = if forward {
                left
            } else {
                right
            };
            Some(Name::After(self.exonic(up)?, to_up))
        } else {
            let down = if forward {
                right
            } else {
                left
            };
            Some(Name::Before(self.exonic(down)?, to_down))
        }
    }
}

} // verus!

impl Spliced {
    /// The coding bases of a transcript, or nothing when they are more than 64-bit numbers hold.
    /// The coding parts go in the order of their start.
    fn coding(transcript: &Feature, coding: Region) -> Option<Self> {
        let mut blocks = coding_parts(transcript.blocks(), coding);
        blocks.sort_by_key(|block| block.start());
        Self::with_parts(blocks, transcript.strand() != Strand::Reverse)
    }

    /// The exon bases of a transcript, or nothing when they are more than 64-bit numbers hold.
    /// The exons go in the order of their start.
    fn exons(transcript: &Feature) -> Option<Self> {
        let mut exons = transcript.blocks().to_vec();
        exons.sort_by_key(|exon| exon.start());
        Self::with_parts(exons, transcript.strand() != Strand::Reverse)
    }
}

impl fmt::Display for Exonic {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Before(count) => write!(formatter, "-{count}"),
            Self::Coding(number) => write!(formatter, "{number}"),
            Self::After(count) => write!(formatter, "*{count}"),
        }
    }
}

impl fmt::Display for Name {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Exon(name) => write!(formatter, "{name}"),
            Self::After(name, distance) => write!(formatter, "{name}+{distance}"),
            Self::Before(name, distance) => write!(formatter, "{name}-{distance}"),
        }
    }
}

/// Whether a feature is a transcript with a coding sequence. It must have a strand, exons or a
/// coding part that is not all of it, and whole codons after the first one. The coding part of a
/// plain interval, for example from a BED file with 6 columns, is all of the interval. A transcript
/// that lost an exon in a lift has another protein.
pub fn readable(transcript: &Feature) -> bool {
    let Some(coding) = transcript.coding().filter(|_| transcript.lost() == 0) else {
        return false;
    };
    let shaped = transcript.has_blocks() || coding != transcript.span();
    let Some(Spliced { length, .. }) = Spliced::coding(transcript, coding) else {
        return false;
    };
    let whole = length % 3 == u64::from((3 - transcript.frame()) % 3);
    transcript.strand() != Strand::Unknown && shaped && length >= 3 && whole
}

/// The effect of a variant on a transcript with a coding part, by a genetic code. `bases`
/// returns the reference bases of a region of the contig.
pub fn effect(
    transcript: &Feature,
    (position, reference, alternate): (u64, &[u8], &[u8]),
    code: Code,
    bases: &mut dyn FnMut(Region) -> Option<Vec<u8>>,
) -> Option<Effect> {
    if !readable(transcript) {
        return None;
    }
    let coding = transcript.coding()?;
    let forward = transcript.strand() != Strand::Reverse;
    let edit = Edit::new(position, reference, alternate);
    if edit.deleted.is_empty() && edit.inserted.is_empty() {
        return None;
    }
    let edit = edit.shifted(forward, transcript.span(), bases);
    let exons = transcript.blocks();
    let exon = |position: u64| exons.iter().position(|exon| exon.contains(position));
    let (first, last) = if edit.deleted.is_empty() {
        (edit.start.checked_sub(1)?, edit.start)
    } else {
        (edit.start, edit.end() - 1)
    };
    let places = Places::new(transcript, coding);
    let name = || places.as_ref().and_then(|places| places.change(&edit));
    let unknown = |place| Effect {
        coding: name(),
        protein: Some("p.?".to_owned()),
        place: Some(place),
    };
    if let Some(found) = removed(exons, &edit, (first, last)) {
        return Some(Effect {
            coding: name(),
            ..found
        });
    }
    match (exon(first), exon(last)) {
        (Some(a), Some(b)) if a == b => {
            if coding.contains(first) && coding.contains(last) {
                coded((transcript, coding), &edit, code, bases, places.as_ref()?)
            } else if coding.contains(first) || coding.contains(last) {
                Some(unknown("start or stop codon"))
            } else {
                let upstream = (last < coding.start()) == forward;
                Some(Effect {
                    coding: name(),
                    ..Effect::place(if upstream { "5′ UTR" } else { "3′ UTR" })
                })
            }
        }
        (None, None) => match intronic(transcript, (first, last))? {
            "intron" => Some(Effect {
                coding: name(),
                ..Effect::place("intron")
            }),
            place => Some(unknown(place)),
        },
        _ => Some(unknown("splice site")),
    }
}

/// The effect of a deletion that takes whole exons away, all of them or some of them.
fn removed(exons: &[Region], edit: &Edit, (first, last): (u64, u64)) -> Option<Effect> {
    if edit.deleted.is_empty() {
        return None;
    }
    let whole = exons
        .iter()
        .filter(|exon| first <= exon.start() && exon.end() <= last + 1)
        .count();
    let (place, protein) = match whole {
        0 => return None,
        all if all == exons.len() => ("transcript deletion", "p.0?"),
        _ => ("exon deletion", "p.?"),
    };
    Some(Effect {
        protein: Some(protein.to_owned()),
        ..Effect::place(place)
    })
}

/// The place of a variant in an intron. It is a splice site within 2 bases of an exon, else the
/// intron. Variants outside the transcript have no place.
fn intronic(transcript: &Feature, (first, last): (u64, u64)) -> Option<&'static str> {
    let span = transcript.span();
    if last < span.start() || first >= span.end() {
        return None;
    }
    let exons = transcript.blocks();
    let after = exons
        .iter()
        .filter(|exon| exon.end() <= first)
        .map(|exon| first - (exon.end() - 1))
        .min();
    let before = exons
        .iter()
        .filter(|exon| exon.start() > last)
        .map(|exon| exon.start() - last)
        .min();
    let near = [after, before].into_iter().flatten().min()?;
    Some(if near > SPLICE {
        "intron"
    } else {
        "splice site"
    })
}

/// A variant in the coding sequence.
fn coded(
    (transcript, coding): (&Feature, Region),
    edit: &Edit,
    code: Code,
    bases: &mut dyn FnMut(Region) -> Option<Vec<u8>>,
    places: &Places,
) -> Option<Effect> {
    let numbers = Spliced::coding(transcript, coding)?;
    let mut genomic = Vec::with_capacity(usize::try_from(numbers.length).ok()?);
    for block in &numbers.blocks {
        genomic.extend(bases(*block)?.to_ascii_uppercase());
    }
    let at = if edit.deleted.is_empty() {
        usize::try_from(numbers.index(edit.start - 1)? + 1).ok()?
    } else {
        usize::try_from(numbers.index(edit.start)?).ok()?
    };
    let after = at + edit.deleted.len();
    let mut changed = genomic[..at].to_vec();
    changed.extend(&edit.inserted);
    changed.extend(genomic.get(after..)?);
    let (at, reference, mut alternate) = if numbers.forward {
        (at, genomic, changed)
    } else {
        let at = genomic.len() - after;
        (
            at,
            reverse_complement(&genomic),
            reverse_complement(&changed),
        )
    };
    let coding = Some(places.change(edit)?);
    // The amino acid of a first codon that lacks bases is unknown, also after a change.
    let at = at + usize::from(transcript.frame());
    let partial = transcript.frame() > 0 && at < 3;
    if partial || edit.inserted.iter().any(|base| !b"ACGT".contains(base)) {
        return Some(Effect {
            coding,
            protein: Some("p.?".to_owned()),
            place: None,
        });
    }
    let swap = Swap {
        at,
        lost: edit.deleted.len(),
        gained: edit.inserted.len(),
    };
    let reference = protein(transcript, &reference, code);
    alternate = padded(transcript, &alternate);
    let mut changed = swap.protein(&alternate, &reference, code);
    let missing = (3 * reference.len()).saturating_sub(alternate.len());
    if (1..6).contains(&missing) && reference.starts_with(&changed) {
        // The change takes the stop codon, and bases of no more than one codon before it. The
        // bases after the stop codon give the amino acid in its place.
        alternate.extend(after_stop(transcript, missing as u64, bases));
        changed = swap.protein(&alternate, &reference, code);
    }
    Some(Effect {
        coding,
        protein: Some(protein_change(&reference, &changed, swap)),
        place: None,
    })
}

/// The first exon bases after the coding part, in the order of the transcript, or the ones that it
/// has.
fn after_stop(
    transcript: &Feature,
    count: u64,
    bases: &mut dyn FnMut(Region) -> Option<Vec<u8>>,
) -> Vec<u8> {
    let forward = transcript.strand() != Strand::Reverse;
    let found = (1..=count).map_while(|place| {
        let at = coding_position(transcript, Exonic::After(place), 0)?;
        let base = bases(Region::between(at, at + 1))?
            .first()?
            .to_ascii_uppercase();
        Some(if forward { base } else { complement(base) })
    });
    found.collect()
}

impl Places {
    fn new(transcript: &Feature, coding: Region) -> Option<Self> {
        let exons = Spliced::exons(transcript)?;
        let length = Spliced::coding(transcript, coding)?.length;
        let start = if exons.forward {
            coding.start()
        } else {
            coding.end().checked_sub(1)?
        };
        Self::with_start(exons, start, length)
    }

    /// The c. name of a position of the transcript, as text.
    fn name(&self, position: u64) -> Option<String> {
        self.place(position).map(|name| name.to_string())
    }

    /// The HGVS change of an edit, with the bases on the strand of the transcript.
    fn change(&self, edit: &Edit) -> Option<String> {
        let forward = self.exons.forward;
        let strand = |bases: &[u8]| -> String {
            let bases = if forward {
                bases.to_vec()
            } else {
                reverse_complement(bases)
            };
            String::from_utf8_lossy(&bases).into_owned()
        };
        let ordered = |a: String, b: String| if forward { (a, b) } else { (b, a) };
        let copy = || {
            let length = edit.inserted.len() as u64;
            let (first, last) = if forward {
                (edit.start.checked_sub(length)?, edit.start.checked_sub(1)?)
            } else {
                (edit.start, edit.start + length - 1)
            };
            Some(ordered(self.name(first)?, self.name(last)?))
        };
        // The bases of a dup can start before the transcript. Then the change is an insertion.
        if let Some((low, high)) = edit.duplicate.then(copy).flatten() {
            return Some(if edit.inserted.len() == 1 {
                format!("c.{low}dup")
            } else {
                format!("c.{low}_{high}dup")
            });
        }
        if edit.deleted.is_empty() {
            let left = self.name(edit.start.checked_sub(1)?)?;
            let (low, high) = ordered(left, self.name(edit.start)?);
            return Some(format!("c.{low}_{high}ins{}", strand(&edit.inserted)));
        }
        let (low, high) = ordered(self.name(edit.start)?, self.name(edit.end() - 1)?);
        let place = if edit.deleted.len() == 1 {
            low
        } else {
            format!("{low}_{high}")
        };
        Some(match (edit.deleted.len(), edit.inserted.len()) {
            (1, 1) => format!(
                "c.{place}{}>{}",
                strand(&edit.deleted),
                strand(&edit.inserted)
            ),
            (_, 0) => format!("c.{place}del"),
            _ if edit.inserted == reverse_complement(&edit.deleted) => format!("c.{place}inv"),
            _ => format!("c.{place}delins{}", strand(&edit.inserted)),
        })
    }
}

/// The bases of the codons of a transcript on its exons, with the ones that its first codon lacks.
/// Nothing for a feature that is not a transcript with a coding part.
pub fn coding_length(transcript: &Feature) -> Option<u64> {
    if !readable(transcript) {
        return None;
    }
    let coding = Spliced::coding(transcript, transcript.coding()?)?;
    coding.length.checked_add(u64::from(transcript.frame()))
}

/// The bases on the genome of the amino acids `first` to `last`, from 1, as blocks in genome
/// order. The amino acids are of the protein of a transcript with a coding part. Nothing when
/// they are not all in the protein.
pub fn protein_blocks(transcript: &Feature, (first, last): (u64, u64)) -> Option<Vec<Region>> {
    if !readable(transcript) {
        return None;
    }
    let frame = u64::from(transcript.frame());
    Spliced::coding(transcript, transcript.coding()?)?.aminos(first, last, frame)
}

/// The first and the last amino acid of a transcript with a base in a region of the genome, from 1.
/// The stop codon counts as the last one. Nothing when the region has no coding base.
pub fn amino_acids(transcript: &Feature, region: Region) -> Option<(u64, u64)> {
    if !readable(transcript) {
        return None;
    }
    let coding = Spliced::coding(transcript, transcript.coding()?)?;
    let parts = coding.blocks.iter();
    let shared = parts.filter_map(|block| block.intersection(region));
    let ends = shared.filter(|part| !part.is_empty());
    let numbers = ends
        .flat_map(|part| [part.start(), part.end() - 1])
        .filter_map(|position| coding.number(position))
        .map(|number| (number + u64::from(transcript.frame())).div_ceil(3));
    numbers.fold(None, |found: Option<(u64, u64)>, number| {
        Some(found.map_or((number, number), |(first, last)| {
            (first.min(number), last.max(number))
        }))
    })
}

/// The number of coding bases before each splice of the coding part of a transcript, in the order
/// of the transcript. The bases that its first codon lacks count too.
pub fn splices(transcript: &Feature) -> Vec<u64> {
    let coding = transcript.coding().filter(|_| readable(transcript));
    let Some(coding) = coding.and_then(|coding| Spliced::coding(transcript, coding)) else {
        return Vec::new();
    };
    let mut lengths: Vec<u64> = coding.blocks.iter().map(|block| block.len()).collect();
    if !coding.forward {
        lengths.reverse();
    }
    lengths.pop();
    let mut before = u64::from(transcript.frame());
    lengths
        .into_iter()
        .map(|length| {
            before += length;
            before
        })
        .collect()
}

/// The position of a c. name on the genome. The place is `offset` bases from an exon base, in the
/// order of the transcript. A place with an offset must be in the intron next to the exon base.
/// Nothing when the transcript does not have the place.
pub fn coding_position(transcript: &Feature, base: Exonic, offset: i64) -> Option<u64> {
    if !readable(transcript) {
        return None;
    }
    let Places {
        exons,
        first,
        coding,
    } = Places::new(transcript, transcript.coding()?)?;
    let place = match base {
        Exonic::Before(count) => first.checked_sub(count)?,
        Exonic::Coding(number) if number <= coding => first + number.checked_sub(1)?,
        Exonic::Coding(_) => return None,
        Exonic::After(count) => (first + coding).checked_add(count.checked_sub(1)?)?,
    };
    // The blocks go in genome order, so a transcript on the reverse strand counts from their end.
    let before = exons.length.checked_sub(1)?.checked_sub(place)?;
    let place = if exons.forward { place } else { before };
    let position = slice(&exons.blocks, place, place + 1).first()?.start();
    if offset == 0 {
        return Some(position);
    }
    let (found, way) = if offset.is_positive() == exons.forward {
        let found = position.checked_add(offset.unsigned_abs())?;
        (found, Region::between(position + 1, found.checked_add(1)?))
    } else {
        let found = position.checked_sub(offset.unsigned_abs())?;
        (found, Region::between(found, position))
    };
    let between = |exon: &Region| exon.overlaps(way);
    let inside = transcript.span().start() <= found && found < transcript.span().end();
    (inside && !transcript.blocks().iter().any(between)).then_some(found)
}

#[cfg(test)]
mod tests {
    use super::{
        Edit, Effect, Places, SHIFT, coding_length, effect, intronic, protein_blocks, readable,
    };
    use crate::codon::{Code, complement};
    use crate::hgvs::Hgvs;
    use crate::{Feature, Region, Strand};

    /// A transcript with exons at 100-130 and 200-260 and a coding part from 112 to 230. It has 16
    /// codons, 6 in the first exon and 10 in the second. On the reverse strand the protein
    /// starts at 230.
    #[test]
    fn amino_acids_lie_on_the_coding_exons() {
        let transcript = |strand| {
            Feature::new("T", Region::between(100, 260), strand)
                .with_blocks(vec![Region::between(100, 130), Region::between(200, 260)])
                .with_coding(Some(Region::between(112, 230)))
        };
        let forward = transcript(Strand::Forward);
        let blocks = |first, last| protein_blocks(&forward, (first, last));
        assert_eq!(blocks(1, 6), Some(vec![Region::between(112, 130)]));
        assert_eq!(
            blocks(6, 7),
            Some(vec![Region::between(127, 130), Region::between(200, 203)])
        );
        assert_eq!(blocks(16, 16), Some(vec![Region::between(227, 230)]));
        assert_eq!(blocks(16, 17), None);
        assert_eq!(blocks(0, 3), None);
        assert_eq!(blocks(5, 4), None);
        let reverse = transcript(Strand::Reverse);
        assert_eq!(
            protein_blocks(&reverse, (1, 6)),
            Some(vec![Region::between(212, 230)])
        );
        assert_eq!(
            protein_blocks(&reverse, (16, 16)),
            Some(vec![Region::between(112, 115)])
        );
        let plain = Feature::new("P", Region::between(0, 30), Strand::Unknown);
        assert_eq!(protein_blocks(&plain, (1, 2)), None);
        assert_eq!(coding_length(&forward), Some(48));
        assert_eq!(coding_length(&reverse), Some(48));
        assert_eq!(coding_length(&plain), None);
    }

    /// Exons that overlap, as a damaged file can give, make no panic, and the parts of amino
    /// acids stay in their exons. A coding part too long for 64-bit numbers has no amino acids.
    /// The amino acids of a region are the ones whose bases it has, on the two strands. The coding
    /// part of the transcript has 60 bases in three exons.
    #[test]
    fn regions_have_the_amino_acids_of_their_coding_bases() {
        let forward = transcript(Strand::Forward);
        let reverse = transcript(Strand::Reverse);
        let of = |transcript: &Feature, start, end| {
            super::amino_acids(transcript, Region::between(start, end))
        };
        assert_eq!(of(&forward, 105, 106), Some((1, 1)));
        assert_eq!(of(&forward, 107, 109), Some((1, 2)));
        assert_eq!(of(&forward, 0, 1_000), Some((1, 20)));
        assert_eq!(
            of(&forward, 119, 151),
            Some((5, 6)),
            "over the first intron"
        );
        assert_eq!(of(&forward, 125, 140), None, "in an intron");
        assert_eq!(of(&forward, 100, 105), None, "before the start codon");
        assert_eq!(of(&reverse, 105, 106), Some((20, 20)));
        assert_eq!(of(&reverse, 222, 225), Some((1, 1)));
        assert_eq!(of(&reverse, 0, 1_000), Some((1, 20)));
        for amino in 1..=20 {
            for transcript in [&forward, &reverse] {
                let blocks = protein_blocks(transcript, (amino, amino)).unwrap();
                for block in blocks {
                    let found = super::amino_acids(transcript, block);
                    assert_eq!(found, Some((amino, amino)));
                }
            }
        }
        assert_eq!(super::splices(&forward), [15, 35]);
        assert_eq!(super::splices(&reverse), [25, 45]);
        let plain = Feature::new("", Region::between(0, 60), Strand::Forward);
        assert_eq!(super::splices(&plain), []);
        assert_eq!(of(&plain, 0, 60), None);
    }

    #[test]
    fn overlapping_exons_make_no_panic() {
        let span = Region::between(0, 99);
        let overlapping = Feature::new("T", span, Strand::Forward)
            .with_blocks(vec![Region::between(0, 99), Region::between(10, 40)])
            .with_coding(Some(span));
        assert_eq!(coding_length(&overlapping), Some(129));
        assert_eq!(
            protein_blocks(&overlapping, (34, 43)),
            Some(vec![Region::between(10, 40)])
        );
        let whole = Region::between(0, u64::MAX);
        let huge = Feature::new("H", whole, Strand::Forward)
            .with_blocks(vec![
                Region::between(0, 1 << 63),
                Region::between(1, (1 << 63) + 2),
            ])
            .with_coding(Some(whole));
        assert!(!readable(&huge));
        assert_eq!(coding_length(&huge), None);
        assert_eq!(protein_blocks(&huge, (1, 2)), None);
    }

    /// 20 codons for the amino acids MKRGFPDWNQRIVTYKELS and a stop.
    const CDS: &[u8; 60] = b"ATGAAACGTGGCTTTCCCGATTGGAACCAGCGCATTGTTACCTACAAGGAACTGTCTTAA";
    const EXONS: [(u64, u64); 3] = [(100, 120), (150, 170), (200, 230)];
    const CODING: (u64, u64) = (105, 225);

    fn transcript(strand: Strand) -> Feature {
        Feature::new("GENE", Region::between(100, 230), strand)
            .with_blocks(
                EXONS
                    .iter()
                    .map(|(start, end)| Region::between(*start, *end))
                    .collect(),
            )
            .with_coding(Some(Region::between(CODING.0, CODING.1)))
    }

    /// A genome of C bases with the coding sequence in the coding parts of the exons.
    fn genome(strand: Strand) -> Vec<u8> {
        let mut genome = vec![b'C'; 300];
        let positions: Vec<usize> = EXONS
            .iter()
            .flat_map(|(start, end)| *start..*end)
            .filter(|position| (CODING.0..CODING.1).contains(position))
            .map(|position| position as usize)
            .collect();
        let cds: Vec<u8> = if strand == Strand::Reverse {
            CDS.iter().rev().map(|base| complement(*base)).collect()
        } else {
            CDS.to_vec()
        };
        for (position, base) in positions.iter().zip(cds) {
            genome[*position] = base;
        }
        genome
    }

    /// The c. name of each position leads back to the position, on both strands. The exons start
    /// and end at different places than the coding part.
    #[test]
    fn names_of_positions_lead_back_to_them() {
        for strand in [Strand::Forward, Strand::Reverse] {
            let transcript = Feature::new("T", Region::between(100, 260), strand)
                .with_blocks(vec![Region::between(100, 130), Region::between(200, 260)])
                .with_coding(Some(Region::between(112, 230)));
            let places = Places::new(&transcript, Region::between(112, 230)).unwrap();
            for position in 100..260 {
                let name = places.name(position).unwrap();
                let read = Hgvs::parse(&format!("T:c.{name}")).unwrap();
                let found = read.on(&transcript);
                let expected = Some(Region::between(position, position + 1));
                assert_eq!(found, expected, "{name}");
            }
        }
    }

    fn change(strand: Strand, position: u64, reference: &str, alternate: &str) -> Effect {
        change_in(&genome(strand), strand, position, reference, alternate)
    }

    fn change_in(
        genome: &[u8],
        strand: Strand,
        position: u64,
        reference: &str,
        alternate: &str,
    ) -> Effect {
        let mut bases =
            |region: Region| Some(genome[region.start() as usize..region.end() as usize].to_vec());
        let variant = (position, reference.as_bytes(), alternate.as_bytes());
        effect(&transcript(strand), variant, Code::Standard, &mut bases).unwrap()
    }

    /// The genome with A at some places, so that deletions there cannot move in the C bases
    /// around them.
    fn genome_with_a(strand: Strand, places: &[usize]) -> Vec<u8> {
        let mut genome = genome(strand);
        for place in places {
            genome[*place] = b'A';
        }
        genome
    }

    fn written(effect: &Effect) -> (Option<&str>, Option<&str>, Option<&str>) {
        (
            effect.coding.as_deref(),
            effect.protein.as_deref(),
            effect.place,
        )
    }

    #[test]
    fn substitutions_name_the_codon_change() {
        let forward = |position, reference, alternate| {
            let found = change(Strand::Forward, position, reference, alternate);
            (found.coding.unwrap(), found.protein.unwrap())
        };
        let pair = |coding: &str, protein: &str| (coding.to_owned(), protein.to_owned());
        assert_eq!(forward(112, "G", "A"), pair("c.8G>A", "p.Arg3His"));
        assert_eq!(forward(113, "T", "C"), pair("c.9T>C", "p.Arg3="));
        assert_eq!(forward(158, "G", "A"), pair("c.24G>A", "p.Trp8Ter"));
        assert_eq!(forward(105, "A", "G"), pair("c.1A>G", "p.Met1?"));
        assert_eq!(forward(222, "T", "C"), pair("c.58T>C", "p.Ter20GlnextTer?"));
        assert_eq!(forward(112, "G", "N"), pair("c.8G>N", "p.?"));
    }

    #[test]
    fn insertions_and_deletions_shift_or_keep_the_frame() {
        let forward = |position, reference, alternate| {
            let found = change(Strand::Forward, position, reference, alternate);
            (found.coding.unwrap(), found.protein.unwrap())
        };
        let pair = |coding: &str, protein: &str| (coding.to_owned(), protein.to_owned());
        assert_eq!(forward(114, "GG", "G"), pair("c.11del", "p.Gly4fs"));
        assert_eq!(forward(116, "CTTT", "C"), pair("c.13_15del", "p.Phe5del"));
        assert_eq!(forward(110, "A", "AAAA"), pair("c.4_6dup", "p.Lys2dup"));
        assert_eq!(forward(110, "A", "AT"), pair("c.6_7insT", "p.Arg3fs"));
    }

    /// The c. name and the p. name of a change of a genome on the forward strand.
    fn named(genome: &[u8], position: u64, reference: &str, alternate: &str) -> (String, String) {
        let found = change_in(genome, Strand::Forward, position, reference, alternate);
        (found.coding.unwrap(), found.protein.unwrap())
    }

    fn pair(coding: &str, protein: &str) -> (String, String) {
        (coding.to_owned(), protein.to_owned())
    }

    /// The coding part goes on after a stop codon in it, so the reference reads this codon as an
    /// amino acid. Codon 8 is TGA here, as in the gene of a selenoprotein, and then TAG.
    #[test]
    fn stop_codons_inside_the_coding_part_are_amino_acids_of_the_reference() {
        let mut genome = genome(Strand::Forward);
        genome[158] = b'A';
        for (position, reference, alternate, coding, protein) in [
            (113, "T", "C", "c.9T>C", "p.Arg3="),
            (163, "A", "G", "c.29A>G", "p.Gln10Arg"),
            (209, "C", "A", "c.45C>A", "p.Tyr15Ter"),
            (158, "A", "G", "c.24A>G", "p.Sec8Trp"),
            (116, "CTTT", "C", "c.13_15del", "p.Phe5del"),
            (110, "A", "AAAA", "c.4_6dup", "p.Lys2dup"),
            (161, "C", "CCGA", "c.28_29insGAC", "p.Asn9_Gln10insArg"),
            (114, "GG", "G", "c.11del", "p.Gly4fs"),
            (163, "AG", "A", "c.30del", "p.Gln10fs"),
        ] {
            let found = named(&genome, position, reference, alternate);
            assert_eq!(found, pair(coding, protein));
        }
        genome[157..159].copy_from_slice(b"AG");
        let found = named(&genome, 163, "A", "G");
        assert_eq!(found, pair("c.29A>G", "p.Gln10Arg"));
        let found = named(&genome, 157, "A", "G");
        assert_eq!(found, pair("c.23A>G", "p.Xaa8Trp"));
        // The last codon stays a stop codon, also when it is TGA.
        genome[223] = b'G';
        let found = named(&genome, 222, "T", "C");
        assert_eq!(found, pair("c.58T>C", "p.Ter20ArgextTer?"));
        // A change can make a stop codon next to this codon, or another stop codon in its place.
        let found = named(&genome, 153, "GAT", "TAA");
        assert_eq!(found, pair("c.19_21delinsTAA", "p.Asp7Ter"));
        let found = named(&genome, 159, "AAC", "TAA");
        assert_eq!(found, pair("c.25_27delinsTAA", "p.Asn9Ter"));
        let found = named(&genome, 158, "G", "A");
        assert_eq!(found, pair("c.24G>A", "p.Xaa8Ter"));
    }

    /// Some genes start with another codon than ATG. A coding part that starts with its
    /// transcript can lack its start.
    #[test]
    fn the_first_codon_after_other_exon_bases_is_the_start_codon() {
        let mut genome = genome(Strand::Forward);
        genome[105] = b'C';
        assert_eq!(named(&genome, 107, "G", "A"), pair("c.3G>A", "p.Met1?"));
        assert_eq!(named(&genome, 105, "C", "A"), pair("c.1C>A", "p.Met1="));
        assert_eq!(
            named(&genome, 107, "GAAA", "G"),
            pair("c.4_6del", "p.Lys2del")
        );
        let span = Region::between(105, 120);
        let cut = Feature::new("T", span, Strand::Forward).with_blocks(vec![span]);
        let mut bases =
            |region: Region| Some(genome[region.start() as usize..region.end() as usize].to_vec());
        let standard = Code::Standard;
        let found = effect(&cut, (107, b"G", b"A"), standard, &mut bases).unwrap();
        assert_eq!(written(&found), (Some("c.3G>A"), Some("p.Leu1="), None));
        let found = effect(&cut, (105, b"C", b"CGAC"), standard, &mut bases).unwrap();
        assert_eq!(
            written(&found),
            (Some("c.1_2insGAC"), Some("p.Leu1delinsArgLeu"), None)
        );
    }

    /// Codons that go in or out before the stop codon leave the stop codon as it is.
    #[test]
    fn changes_next_to_the_stop_codon_keep_it() {
        let genome = genome(Strand::Forward);
        for (position, reference, alternate, coding, protein) in [
            (221, "T", "TTCT", "c.56_58dup", "p.Ser19dup"),
            (215, "ACTGTCT", "A", "c.52_57del", "p.Leu18_Ser19del"),
            (
                218,
                "GTCT",
                "GGCAGCA",
                "c.55_57delinsGCAGCA",
                "p.Ser19delinsAlaAla",
            ),
        ] {
            let found = named(&genome, position, reference, alternate);
            assert_eq!(found, pair(coding, protein));
        }
    }

    /// The name of a change with a stop codon in it ends at the stop codon.
    #[test]
    fn codons_that_go_in_can_have_a_stop_codon() {
        let genome = genome(Strand::Forward);
        for (position, reference, alternate, coding, protein) in [
            (
                117,
                "TTT",
                "GCATAA",
                "c.13_15delinsGCATAA",
                "p.Phe5delinsAlaTer",
            ),
            (
                116,
                "C",
                "CGCATAA",
                "c.12_13insGCATAA",
                "p.Gly4_Phe5insAlaTer",
            ),
            (
                117,
                "T",
                "TCATAAG",
                "c.13_14insCATAAG",
                "p.Phe5delinsSerTer",
            ),
            (
                153,
                "GATTGG",
                "GCAGCATAG",
                "c.20_23delinsCAGCATA",
                "p.Asp7_Trp8delinsAlaAlaTer",
            ),
            (116, "C", "CTAAGCA", "c.13_14insAAGCAT", "p.Phe5Ter"),
            (208, "AC", "A", "c.45del", "p.Tyr15Ter"),
            (208, "ACAA", "A", "c.45_47del", "p.Tyr15Ter"),
        ] {
            let found = named(&genome, position, reference, alternate);
            assert_eq!(found, pair(coding, protein));
        }
    }

    /// A change that moves the stop codon out of the frame reads the first bases after it.
    #[test]
    fn a_lost_stop_codon_names_the_amino_acid_in_its_place() {
        let forward = genome(Strand::Forward);
        let found = named(&forward, 220, "CT", "C");
        assert_eq!(found, pair("c.58del", "p.Ter20AsnextTer?"));
        let mut reverse = genome(Strand::Reverse);
        let found = |genome: &[u8]| {
            let found = change_in(genome, Strand::Reverse, 106, "TA", "T");
            (found.coding.unwrap(), found.protein.unwrap())
        };
        assert_eq!(found(&reverse), pair("c.58del", "p.Ter20LysextTer?"));
        reverse[104] = b'A';
        assert_eq!(found(&reverse), pair("c.58del", "p.Ter20AsnextTer?"));
        // The deletion of a whole codon, and of four bases, which leave one base of a codon.
        let found = named(&forward, 221, "TTAA", "T");
        assert_eq!(found, pair("c.58_60del", "p.Ter20ProextTer?"));
        let mut long = forward.clone();
        long[219..222].copy_from_slice(b"AAA");
        long[225] = b'G';
        let found = named(&long, 220, "AATAA", "A");
        assert_eq!(found, pair("c.57_60del", "p.Ter20ProextTer?"));
        // Another change before the lost stop codon gives a deletion.
        let found = named(&forward, 216, "CTGTCTTAA", "CTG");
        assert_eq!(found, pair("c.55_60del", "p.Ser19_Ter20del"));
        let cut = transcript(Strand::Forward).with_coding(None);
        assert_eq!(super::after_stop(&cut, 3, &mut |_| Some(vec![b'A'])), []);
    }

    #[test]
    fn changes_to_the_other_strand_are_inversions() {
        let forward = genome(Strand::Forward);
        let found = named(&forward, 153, "GA", "TC");
        assert_eq!(found, pair("c.19_20inv", "p.Asp7Ser"));
        let found = named(&forward, 153, "GA", "CT");
        assert_eq!(found, pair("c.19_20delinsCT", "p.Asp7Leu"));
        let found = change(Strand::Reverse, 219, "TTT", "AAA");
        assert_eq!(written(&found), (Some("c.4_6inv"), Some("p.Lys2Phe"), None));
    }

    /// The bases before an insertion can start before the transcript. Then no c. name of a dup
    /// fits, and the change is an insertion.
    #[test]
    fn a_copy_of_bases_outside_the_transcript_is_an_insertion() {
        let found = named(&genome(Strand::Forward), 107, "G", "GCCCCCCCATG");
        assert_eq!(found, pair("c.3_4insCCCCCCCATG", "p.Lys2fs"));
        let found = named(&genome(Strand::Forward), 107, "G", "GCCCATG");
        assert_eq!(found, pair("c.-3_3dup", "p.Met1_Lys2insProMet"));
    }

    #[test]
    fn a_change_of_two_codons_that_keeps_both_names_both() {
        let found = named(&genome(Strand::Forward), 164, "GCGC", "AAGA");
        assert_eq!(found, pair("c.30_33delinsAAGA", "p.Gln10_Arg11="));
    }

    /// In a repeat, the same change can sit at several places. HGVS names the place nearest
    /// the 3′ end of the transcript, and an insertion of the bases before it is a dup.
    #[test]
    fn insertions_and_deletions_move_to_the_three_prime_end() {
        let on = |strand, position, reference, alternate| {
            let found = change(strand, position, reference, alternate);
            (found.coding.unwrap(), found.protein.unwrap())
        };
        let pair = |coding: &str, protein: &str| (coding.to_owned(), protein.to_owned());
        // c.4_6 is AAA.
        assert_eq!(
            on(Strand::Forward, 107, "G", "GA"),
            pair("c.6dup", "p.Arg3fs")
        );
        assert_eq!(
            on(Strand::Forward, 107, "GA", "G"),
            pair("c.6del", "p.Lys2fs")
        );
        assert_eq!(
            on(Strand::Reverse, 221, "T", "TT"),
            pair("c.6dup", "p.Arg3fs")
        );
        assert_eq!(
            on(Strand::Reverse, 220, "TT", "T"),
            pair("c.6del", "p.Lys2fs")
        );
        // When the intron starts with the same bases, a deletion at the end of an exon moves
        // into the intron, as ClinVar names SOD1 c.357_357+2del.
        let mut genome = genome(Strand::Forward);
        genome[120] = b'T';
        genome[121] = b'T';
        let mut bases =
            |region: Region| Some(genome[region.start() as usize..region.end() as usize].to_vec());
        let variant = (116, b"CTTT".as_slice(), b"C".as_slice());
        let whole = transcript(Strand::Forward);
        let found = effect(&whole, variant, Code::Standard, &mut bases).unwrap();
        assert_eq!(
            written(&found),
            (Some("c.15_15+2del"), Some("p.?"), Some("splice site"))
        );
    }

    #[test]
    fn variants_outside_the_coding_sequence_name_their_place() {
        let forward = |position, reference: &str, alternate: &str| {
            change(Strand::Forward, position, reference, alternate)
        };
        assert_eq!(
            written(&forward(120, "C", "T")),
            (Some("c.15+1C>T"), Some("p.?"), Some("splice site"))
        );
        assert_eq!(
            written(&forward(148, "C", "A")),
            (Some("c.16-2C>A"), Some("p.?"), Some("splice site"))
        );
        assert_eq!(
            written(&forward(135, "C", "A")),
            (Some("c.16-15C>A"), None, Some("intron"))
        );
        let lone = genome_with_a(Strand::Forward, &[134]);
        assert_eq!(
            written(&change_in(&lone, Strand::Forward, 133, "CA", "C")),
            (Some("c.15+15del"), None, Some("intron"))
        );
        assert_eq!(
            written(&forward(101, "C", "A")),
            (Some("c.-4C>A"), None, Some("5′ UTR"))
        );
        assert_eq!(
            written(&forward(228, "C", "A")),
            (Some("c.*4C>A"), None, Some("3′ UTR"))
        );
        // The change has bases on the two sides of the start codon, or of the stop codon.
        assert_eq!(
            written(&forward(104, "CA", "TT")),
            (
                Some("c.-1_1delinsTT"),
                Some("p.?"),
                Some("start or stop codon")
            )
        );
        assert_eq!(
            written(&forward(224, "AC", "GG")),
            (
                Some("c.60_*1delinsGG"),
                Some("p.?"),
                Some("start or stop codon")
            )
        );
    }

    #[test]
    fn deletions_of_whole_exons_name_the_exons_or_the_transcript() {
        for strand in [Strand::Forward, Strand::Reverse] {
            let genome = genome_with_a(strand, &[90, 134, 140, 150, 169, 179, 239]);
            // A deletion as VCF gives it, with the base before and then the deleted bases.
            let deleted = |start: usize, end: usize| {
                let reference = String::from_utf8(genome[start - 1..end].to_vec()).unwrap();
                change_in(
                    &genome,
                    strand,
                    start as u64 - 1,
                    &reference,
                    &reference[..1],
                )
            };
            let inside = if strand == Strand::Forward {
                "c.16-10_35+10del"
            } else {
                "c.26-10_45+10del"
            };
            assert_eq!(
                written(&deleted(140, 180)),
                (Some(inside), Some("p.?"), Some("exon deletion")),
                "{strand:?}"
            );
            // This one takes the bases of the exon only, from its first to its last.
            let exon = if strand == Strand::Forward {
                "c.16_35del"
            } else {
                "c.26_45del"
            };
            assert_eq!(
                written(&deleted(150, 170)),
                (Some(exon), Some("p.?"), Some("exon deletion")),
                "{strand:?}"
            );
            assert_eq!(
                written(&deleted(90, 135)),
                (None, Some("p.?"), Some("exon deletion")),
                "{strand:?}"
            );
            assert_eq!(
                written(&deleted(90, 240)),
                (None, Some("p.0?"), Some("transcript deletion")),
                "{strand:?}"
            );
        }
    }

    #[test]
    fn reverse_strand_transcripts_read_the_other_strand() {
        let reverse = |position, reference: &str, alternate: &str| {
            change(Strand::Reverse, position, reference, alternate)
        };
        assert_eq!(
            written(&reverse(217, "C", "T")),
            (Some("c.8G>A"), Some("p.Arg3His"), None)
        );
        assert_eq!(
            written(&reverse(199, "A", "G")),
            (Some("c.25+1T>C"), Some("p.?"), Some("splice site"))
        );
        assert_eq!(
            written(&reverse(228, "C", "A")),
            (Some("c.-4G>T"), None, Some("5′ UTR"))
        );
        assert_eq!(
            written(&reverse(135, "C", "A")),
            (Some("c.45+15G>T"), None, Some("intron"))
        );
    }

    #[test]
    fn only_transcripts_with_a_strand_and_whole_codons_have_effects() {
        assert!(readable(&transcript(Strand::Forward)));
        assert!(readable(&transcript(Strand::Reverse)));
        assert!(!readable(&transcript(Strand::Unknown)));
        assert!(!readable(&transcript(Strand::Forward).with_coding(None)));
        assert!(!readable(&transcript(Strand::Forward).with_lost(1)));
        let partial = transcript(Strand::Forward).with_coding(Some(Region::between(106, 225)));
        assert!(!readable(&partial));
        let interval = Feature::new("ENHANCER", Region::between(100, 160), Strand::Forward);
        assert!(!readable(&interval));
        let exon = interval.with_blocks(vec![Region::between(100, 160)]);
        assert!(readable(&exon));
        let genome = genome(Strand::Forward);
        let mut bases =
            |region: Region| Some(genome[region.start() as usize..region.end() as usize].to_vec());
        let unknown = transcript(Strand::Unknown);
        let variant = (111, b"C".as_slice(), b"T".as_slice());
        assert_eq!(effect(&unknown, variant, Code::Standard, &mut bases), None);
    }

    /// The transcript without the first bases of its first codon, on the two strands. The bases
    /// that it lacks count in the numbers of the amino acids, but not in the c. names.
    #[test]
    fn a_transcript_can_start_in_a_codon() {
        let cut = |strand, lost: u8| {
            let lost_bases = u64::from(lost);
            let (span, coding) = if strand == Strand::Reverse {
                ((100, 225 - lost_bases), (105, 225 - lost_bases))
            } else {
                ((105 + lost_bases, 230), (105 + lost_bases, 225))
            };
            let exons = EXONS.iter();
            Feature::new("T", Region::between(span.0, span.1), strand)
                .with_blocks(
                    exons
                        .map(|(start, end)| Region::between(*start, *end))
                        .collect(),
                )
                .with_coding(Some(Region::between(coding.0, coding.1)))
                .with_frame(lost_bases)
        };
        let named = |strand, lost, variant: (u64, &str, &str)| {
            let genome = genome(strand);
            let mut bases = |region: Region| {
                Some(genome[region.start() as usize..region.end() as usize].to_vec())
            };
            let (position, reference, alternate) = variant;
            let variant = (position, reference.as_bytes(), alternate.as_bytes());
            let found = effect(&cut(strand, lost), variant, Code::Standard, &mut bases).unwrap();
            (found.coding.unwrap(), found.protein.unwrap())
        };
        let (forward, reverse) = (Strand::Forward, Strand::Reverse);
        for (strand, lost, variant, coding, protein) in [
            (forward, 1, (112, "G", "A"), "c.7G>A", "p.Arg3His"),
            (forward, 2, (112, "G", "A"), "c.6G>A", "p.Arg3His"),
            (forward, 1, (108, "A", "G"), "c.3A>G", "p.Lys2Glu"),
            (forward, 1, (107, "G", "A"), "c.2G>A", "p.?"),
            (forward, 2, (107, "G", "A"), "c.1G>A", "p.?"),
            (forward, 1, (107, "GA", "G"), "c.5del", "p.Lys2fs"),
            (forward, 1, (114, "GG", "G"), "c.10del", "p.Gly4fs"),
            (forward, 1, (220, "CT", "C"), "c.57del", "p.Ter20AsnextTer?"),
            (reverse, 1, (217, "C", "T"), "c.7G>A", "p.Arg3His"),
            (reverse, 2, (217, "C", "T"), "c.6G>A", "p.Arg3His"),
            (reverse, 1, (222, "C", "T"), "c.2G>A", "p.?"),
        ] {
            let found = named(strand, lost, variant);
            assert_eq!(
                found,
                pair(coding, protein),
                "{strand:?} {lost} {variant:?}"
            );
        }
        assert!(!readable(&cut(forward, 1).with_frame(0)));
        assert!(!readable(&cut(forward, 1).with_frame(2)));

        let one = cut(forward, 1);
        assert_eq!(coding_length(&one), Some(60));
        let letters = super::protein(&one, &CDS[1..], Code::Standard);
        assert_eq!(letters, b"XKRGFPDWNQRIVTYKELS*");
        let blocks = |transcript: &Feature, first, last| protein_blocks(transcript, (first, last));
        let region = |start, end| Some(vec![Region::between(start, end)]);
        assert_eq!(blocks(&one, 1, 1), region(106, 108));
        assert_eq!(blocks(&one, 1, 2), region(106, 111));
        assert_eq!(blocks(&one, 2, 2), region(108, 111));
        assert_eq!(blocks(&one, 20, 20), region(222, 225));
        assert_eq!(blocks(&one, 20, 21), None);
        assert_eq!(blocks(&one, 0, 1), None);
        assert_eq!(blocks(&one, u64::MAX / 3, u64::MAX), None);
        let other = cut(reverse, 2);
        assert_eq!(blocks(&other, 1, 1), region(222, 223));
        assert_eq!(blocks(&other, 2, 2), region(219, 222));
        assert_eq!(blocks(&other, 20, 20), region(105, 108));
        for transcript in [&one, &other] {
            for amino in 1..=20 {
                for block in blocks(transcript, amino, amino).unwrap() {
                    let found = super::amino_acids(transcript, block);
                    assert_eq!(found, Some((amino, amino)));
                }
            }
        }
        assert_eq!(super::splices(&one), [15, 35]);
        assert_eq!(super::splices(&other), [25, 45]);
    }

    /// TGA is an amino acid in mitochondria, and a protein can start with ATT there.
    #[test]
    fn genes_of_mitochondria_use_their_own_code() {
        let genome = genome(Strand::Forward);
        let mut bases =
            |region: Region| Some(genome[region.start() as usize..region.end() as usize].to_vec());
        let variant = (158, b"G".as_slice(), b"A".as_slice());
        for (code, wanted) in [
            (Code::Standard, "p.Trp8Ter"),
            (Code::Vertebrate, "p.Trp8="),
            (Code::Yeast, "p.Trp8="),
        ] {
            let whole = transcript(Strand::Forward);
            let found = effect(&whole, variant, code, &mut bases).unwrap();
            assert_eq!(found.protein.as_deref(), Some(wanted), "{code:?}");
        }
        let span = Region::between(105, 117);
        let gene = Feature::new("T", span, Strand::Forward).with_blocks(vec![span]);
        let letters = |bases: &[u8], code| super::protein(&gene, bases, code);
        assert_eq!(letters(b"ATTAAATGATAA", Code::Vertebrate), b"MKW*");
        assert_eq!(letters(b"ATTAAATGATAA", Code::Standard), b"IKU*");
        assert_eq!(letters(b"CTGAGAATAAGA", Code::Vertebrate), b"LXM*");
    }

    /// A variant at the end of a transcript has no bases after it to move over.
    #[test]
    fn edits_at_the_ends_of_a_transcript_read_no_empty_region() {
        let span = Region::between(100, 200);
        let shifted = |start: u64, forward: bool| {
            let edit = super::Edit::new(start, b"AC", b"A");
            let mut asked = Vec::new();
            let edit = edit.shifted(forward, span, &mut |region| {
                asked.push((region.start(), region.end()));
                Some(vec![b'C'; region.len() as usize])
            });
            (edit.start, asked)
        };
        assert_eq!(shifted(198, true), (199, vec![]));
        assert_eq!(shifted(196, true), (199, vec![(198, 200)]));
        assert_eq!(shifted(99, false), (100, vec![]));
        assert_eq!(shifted(101, false), (100, vec![(100, 102)]));
    }

    /// A splice site has the two bases of an intron next to an exon. Places outside of the
    /// transcript are in no intron.
    #[test]
    fn introns_have_splice_sites_at_their_ends() {
        let transcript = Feature::new("T", Region::between(100, 300), Strand::Forward)
            .with_blocks(vec![Region::between(100, 150), Region::between(200, 300)]);
        let place = |first, last| super::intronic(&transcript, (first, last));
        let (splice, intron) = (Some("splice site"), Some("intron"));
        assert_eq!(
            [150, 151, 152].map(|at| place(at, at)),
            [splice, splice, intron]
        );
        assert_eq!(
            [197, 198, 199].map(|at| place(at, at)),
            [intron, splice, splice]
        );
        assert_eq!((place(160, 197), place(160, 198)), (intron, splice));
        assert_eq!([50, 99, 300, 400].map(|at| place(at, at)), [None; 4]);
    }

    /// A deletion from one exon into the next one takes the intron between them too.
    #[test]
    fn deletions_over_a_whole_intron_are_at_a_splice_site() {
        let genome = genome(Strand::Forward);
        let (first, second) = (EXONS[0], EXONS[1]);
        let (from, to) = (first.1 - 3, second.0 + 3);
        let reference = &genome[from as usize..to as usize];
        let mut bases =
            |region: Region| Some(genome[region.start() as usize..region.end() as usize].to_vec());
        let whole = transcript(Strand::Forward);
        let variant = (from, reference, &reference[..1]);
        let found = effect(&whole, variant, Code::Standard, &mut bases).unwrap();
        assert_eq!(found.place, Some("splice site"));
        assert_eq!(found.protein.as_deref(), Some("p.?"));
    }

    /// In a long run of one base, a deletion moves at most `SHIFT` bases to the 3′ end.
    #[test]
    fn deletions_move_to_a_limit() {
        let shifted = |forward, span| {
            let edit = Edit {
                start: 1_500,
                deleted: b"C".to_vec(),
                inserted: Vec::new(),
                duplicate: false,
            };
            let mut bases = |region: Region| Some(vec![b'C'; region.len() as usize]);
            edit.shifted(forward, span, &mut bases).start
        };
        let long = Region::between(0, 3_000);
        assert_eq!(shifted(true, long), 1_500 + SHIFT);
        assert_eq!(shifted(false, long), 1_500 - SHIFT);
        let short = Region::between(1_400, 1_600);
        assert_eq!(
            (shifted(true, short), shifted(false, short)),
            (1_599, 1_400)
        );
    }

    /// A file can have a transcript that is longer than its exons. Each variant in it has a place.
    #[test]
    fn variants_outside_a_transcript_have_no_place() {
        let long = Feature::new("T", Region::between(100, 300), Strand::Forward)
            .with_blocks(vec![Region::between(120, 200), Region::between(240, 280)]);
        let place = |first, last| intronic(&long, (first, last));
        assert_eq!((place(90, 99), place(300, 301)), (None, None));
        assert_eq!(
            (place(90, 100), place(299, 300)),
            (Some("intron"), Some("intron"))
        );
        assert_eq!(
            (place(201, 201), place(202, 237)),
            (Some("splice site"), Some("intron"))
        );
    }
}
