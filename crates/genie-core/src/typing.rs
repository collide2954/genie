//! The genotypes of the changes of a gene, from the reads of a sample. A usual caller lists only the
//! places where a sample differs from the genome. The names of the alleles in [`crate::star`] also
//! need the places where the reads show the genome, and the haplotype of each change. The answer
//! has the form of the records of a gVCF file, so [`crate::shown`] takes both in the same way.

use std::collections::{BTreeMap, HashMap};

use crate::alignment::{Alignment, DUPLICATE, Op, QC_FAIL, SECONDARY};
use crate::calling::{
    self, Call, Count, Gap, MOST_ERROR, MOST_GAP_ERROR, MOST_QUALITY, NO_QUALITY, ONE_COPY,
    PHASE_READS, PHASE_SHARE, Reference, Seen, candidates, chance, gap_allele, gap_error,
    gap_texts, is_biased, is_enough, is_weak, likelihood, seen, spans, strands, variable, walk,
};
use crate::depth::ln_gamma;
use crate::shown::{Doubt, Form, Record, form, parts};
use crate::star::{Change, Gene};
use crate::{Feature, Region};

/// The least chance that a read shows another base than its DNA has, and the same for each wrong
/// insertion or deletion of an aligned base. The reads of a place can all have the same error, so
/// their qualities say too much.
const LEAST_ERROR: f64 = 0.02;
const ERROR_WITH_NOISE: f64 = 4.0;
/// The depth under which a genotype that is not sure has too few reads.
const FEW: u32 = 8;
/// The chance that two copies give their reads as unevenly as at a place, under which the genotype
/// of a known change does not count, and under which another variant is an error.
const UNEVEN: [f64; 2] = [0.001, 0.01];
/// The same for noisy reads, for the two alleles and for the strands of their reads.
const NOISY_UNEVEN: f64 = 0.05;
/// The insertions and deletions for each aligned base over which reads are too noisy to find a
/// variant that nobody expects. Old Nanopore reads have 0.018 or more, and new ones have 0.005.
const NOISY: f64 = 0.01;
/// The same for a wrong number of bases in a repeat of this many copies or more. `HiFi` reads have
/// 0.004.
const REPEAT_NOISY: f64 = 0.005;
const LONG: u32 = 5;
/// The depth over which some reads are enough. The mitochondrial genome can have 10,000 reads at
/// each place.
const MOST_DEPTH: u64 = 500;
/// The bases on each side of an exon where a change can alter the protein.
const SPLICE: u64 = 10;

/// An allele at a place, and its weight before the reads. The alleles of a gene can all be frequent,
/// so they have the weight 1. Another allele is as rare as a usual variant.
#[derive(Debug, Clone, PartialEq)]
struct Allele {
    text: String,
    weight: f64,
}

impl Allele {
    fn new(text: impl Into<String>, weight: f64) -> Self {
        let text = text.into();
        Self { text, weight }
    }
}

/// The genotype of a sample at a place whose alleles are known before the reads.
#[derive(Debug, Clone, PartialEq)]
struct Typed {
    position: u64,
    /// The alleles with the reference first, where `*` stands for a base that a deletion takes away.
    alleles: Vec<Allele>,
    /// The allele of each copy, with 0 for the reference. A gene with one copy has two alleles here
    /// when its reads show two.
    genotype: Vec<usize>,
    quality: f64,
    /// Whether the place is in a repeat where the reads often have a wrong number of bases.
    is_repeat: bool,
    /// All reads at the place, and the reads of each allele on the forward and the reverse strand.
    depth: u32,
    counts: Vec<[u32; 2]>,
    /// The number of each read that shows one of the alleles, and the allele.
    shows: Vec<(usize, usize)>,
}

impl Typed {
    fn reads(&self, allele: usize) -> u32 {
        self.counts[allele].iter().sum()
    }

    /// The reads of the allele of the genotype with the fewest ones, when they are too few for it.
    /// This is a sign of reads from another place of the genome that is almost the same.
    fn too_few(&self, is_noisy: bool) -> Option<u32> {
        let least = self
            .genotype
            .iter()
            .map(|allele| self.reads(*allele))
            .min()?;
        let all: u32 = self.genotype.iter().map(|allele| self.reads(*allele)).sum();
        let is_known = (self.genotype.iter()).all(|allele| self.alleles[*allele].weight >= 1.0);
        let unlikely = if is_noisy {
            NOISY_UNEVEN
        } else {
            UNEVEN[usize::from(!is_known)]
        };
        let is_uneven = is_below(half(least, all), unlikely);
        (is_uneven || !is_enough(least, self.depth as usize)).then_some(least)
    }

    /// Whether an allele is an insertion or a deletion that the gene does not have.
    fn is_rare_gap(&self, allele: usize) -> bool {
        let (own, reference) = (&self.alleles[allele], &self.alleles[0]);
        own.weight < 1.0 && own.text.len() != reference.text.len()
    }

    /// Whether another allele than the reference is on one strand only. The errors of noisy reads
    /// are often on one strand, so their two alleles need about the same strands.
    fn is_biased(&self, is_noisy: bool) -> bool {
        let mut alleles = self.genotype.iter().filter(|allele| **allele > 0);
        let is_uneven = if let [one, two] = self.genotype[..] {
            is_below(strands(self.counts[one], self.counts[two]), NOISY_UNEVEN)
        } else {
            false
        };
        is_noisy && is_uneven || alleles.any(|allele| is_biased(&self.counts, *allele))
    }
}

pub(crate) fn is_below(chance: f64, limit: f64) -> bool {
    chance.total_cmp(&limit).is_lt()
}

/// The chance to get at most this many heads from fair coins.
fn half(heads: u32, coins: u32) -> f64 {
    let ln = |count: u32| ln_gamma(f64::from(count) + 1.0);
    let all = ln(coins) - f64::from(coins) * std::f64::consts::LN_2;
    let of = |count: u32| (all - ln(count) - ln(coins - count)).exp();
    (0..=heads.min(coins)).map(of).sum()
}

/// The weight of a genotype before the reads. A rare allele often comes from both parents when they
/// have an ancestor in common, so it is as frequent on both copies as on one of them.
fn before([one, two]: [usize; 2], alleles: &[Allele]) -> f64 {
    if one == two {
        alleles[one].weight
    } else {
        2.0 * alleles[one].weight * alleles[two].weight
    }
}

/// The genotype of a gene with one or two copies that explains the reads best, and its quality.
fn genotype(seen: &[Seen], alleles: &[Allele], others: f64, copies: u8) -> (Vec<usize>, f64) {
    let best = |genotypes: Vec<[usize; 2]>| {
        let value = |one: &[usize; 2]| likelihood(seen, *one, others) + before(*one, alleles).ln();
        let all: Vec<f64> = genotypes.iter().map(value).collect();
        let most = all.iter().copied().fold(f64::MIN, f64::max);
        let best = all.iter().position(|value| *value >= most).unwrap_or(0);
        let shares: Vec<f64> = all.iter().map(|value| (value - most).exp()).collect();
        let others = shares[..best].iter().chain(&shares[best + 1..]);
        let wrong = others.sum::<f64>() / shares.iter().sum::<f64>();
        (genotypes[best], -10.0 * wrong.max(1e-99).log10())
    };
    let all = 0..alleles.len();
    let pairs = all
        .clone()
        .flat_map(|one| (0..=one).map(move |two| [two, one]));
    let (both, quality) = best(pairs.collect());
    if copies != 1 || both[0] != both[1] && !is_weak(quality) {
        return (both.to_vec(), quality);
    }
    let ([own, _], quality) = best(all.map(|one| [one; 2]).collect());
    (vec![own], quality)
}

/// What the reads show at a place, with the number of each read. The two reads of a pair can cover
/// the same place, and are one piece of DNA. They count once, and not at all when they differ.
fn single(reads: &[&Alignment], shown: Vec<(usize, Seen)>) -> Vec<(usize, Seen)> {
    let mut places: HashMap<&str, usize> = HashMap::new();
    let mut kept: Vec<Option<(usize, Seen)>> = Vec::new();
    for (number, seen) in shown {
        let known = places.insert(&reads[number].name, kept.len());
        let Some(first) = known else {
            kept.push(Some((number, seen)));
            continue;
        };
        places.insert(&reads[number].name, first);
        if let Some((_, other)) = &mut kept[first] {
            if other.allele == seen.allele {
                other.error = other.error.min(seen.error);
            } else {
                kept[first] = None;
            }
        }
    }
    kept.into_iter().flatten().collect()
}

/// The genotype at a place from what the reads show there.
fn typed_place(
    (position, alleles): (u64, Vec<Allele>),
    reads: Vec<(usize, Seen)>,
    others: f64,
    copies: u8,
) -> Typed {
    let seen: Vec<Seen> = reads.iter().map(|(_, seen)| *seen).collect();
    let (genotype, quality) = genotype(&seen, &alleles, others, copies);
    let mut counts = vec![[0, 0]; alleles.len()];
    let mut shows = Vec::new();
    for (number, seen) in reads {
        if let Some(allele) = seen.allele {
            counts[allele][usize::from(seen.is_reverse)] += 1;
            shows.push((number, allele));
        }
    }
    Typed {
        position,
        alleles,
        genotype,
        quality,
        is_repeat: false,
        depth: u32::try_from(seen.len()).unwrap_or(u32::MAX),
        counts,
        shows,
    }
}

/// The reads of a gene, and how to judge them.
struct Reads<'a> {
    all: &'a [&'a Alignment],
    /// The gaps of each read at their leftmost places.
    gaps: Vec<Vec<Gap>>,
    /// The places where each read has a known change of some bases to another number of bases. It
    /// shows no smaller change there.
    taken: Vec<Vec<Region>>,
    /// The insertions and deletions of the reads for each of their aligned bases.
    noise: f64,
    copies: u8,
}

impl Reads<'_> {
    /// The chance that a read has a wrong base.
    fn error(&self, quality: u8, mapq: u8) -> f64 {
        let least = LEAST_ERROR.max(ERROR_WITH_NOISE * self.noise);
        (chance(quality).max(least) + chance(mapq)).min(MOST_ERROR)
    }

    /// The chance that a read has a wrong insertion or deletion at a repeat of some copies.
    fn gap_error(&self, repeat: u32, mapq: u8) -> f64 {
        let noise = (self.noise / gap_error(1)).max(1.0);
        (noise * gap_error(repeat) + chance(mapq)).min(MOST_GAP_ERROR)
    }
}

/// The genotypes at the places where a base can change. Each place has the bases that it can have.
fn typed_bases(
    reads: &Reads<'_>,
    reference: &Reference<'_>,
    places: &BTreeMap<u64, Vec<(u8, f64)>>,
) -> Vec<Typed> {
    let mut shown: BTreeMap<u64, Vec<(usize, Seen)>> =
        places.keys().map(|place| (*place, Vec::new())).collect();
    for (number, read) in reads.all.iter().enumerate() {
        let (mut own, mut gone) = (Vec::new(), Vec::new());
        let base = |position, base, quality: u8| {
            if places.contains_key(&position) {
                own.push((position, base, quality));
            }
        };
        let within = |region: Region| {
            let within = places.range(region.start()..region.end());
            within.map(|(position, _)| *position)
        };
        let gap = |gap: Gap| gone.extend(within(Region::between(gap.at, gap.at + gap.deleted)));
        walk(read, base, gap);
        for region in &reads.taken[number] {
            own.retain(|(position, ..)| !region.contains(*position));
            gone.retain(|position| !region.contains(*position));
            gone.extend(within(*region));
        }
        for (position, base, quality) in own {
            let allele = places[&position].iter().position(|one| one.0 == base);
            let seen = seen(read, allele, reads.error(quality, read.mapq));
            shown.entry(position).or_default().push((number, seen));
        }
        for position in gone {
            let error = reads.gap_error(reference.repeat(position).0, read.mapq);
            let seen = seen(read, Some(places[&position].len()), error);
            shown.entry(position).or_default().push((number, seen));
        }
    }
    let typed = |(position, shown)| {
        let bases = places[&position].iter();
        let bases = bases.map(|(base, weight)| Allele::new(char::from(*base), *weight));
        let gone = Allele::new("*", variable(reference.repeat(position)));
        let alleles = bases.chain(std::iter::once(gone)).collect();
        let shown = single(reads.all, shown);
        typed_place((position, alleles), shown, 3.0, reads.copies)
    };
    shown.into_iter().map(typed).collect()
}

/// The genotype at a place with insertions and deletions, which all have the same leftmost place.
/// The last allele is for a read with another change over the place.
fn typed_gaps(
    reads: &Reads<'_>,
    reference: &Reference<'_>,
    at: u64,
    found: &[(Gap, f64)],
) -> Option<Typed> {
    let (gaps, weights): (Vec<Gap>, Vec<f64>) = found.iter().cloned().unzip();
    let reach = |gap: &Gap| gap.at + gap.deleted + reference.reach(gap);
    let end = gaps.iter().map(reach).max()?;
    let repeat = reference.repeat(at).0;
    let covering = reads.all.iter().zip(&reads.gaps).enumerate();
    let covering = covering.filter(|(_, (read, _))| spans(read, at, end));
    let shown = covering.map(|(number, (read, own))| {
        let allele = if reads.taken[number].iter().any(|one| one.contains(at)) {
            Some(gaps.len() + 1)
        } else {
            gap_allele(own, &gaps, (at, end))
        };
        (
            number,
            seen(read, allele, reads.gap_error(repeat, read.mapq)),
        )
    });
    let shown = single(reads.all, shown.collect());
    let weights = std::iter::once(1.0).chain(weights);
    let texts = gap_texts(at, &gaps, reference)?.into_iter().zip(weights);
    let texts = texts.map(|(text, weight)| Allele::new(text, weight));
    let alleles = texts
        .chain(std::iter::once(Allele::new("*", 1.0)))
        .collect();
    let typed = typed_place((at.checked_sub(1)?, alleles), shown, 2.0, reads.copies);
    let is_repeat = repeat >= LONG && is_below(REPEAT_NOISY, reads.noise);
    Some(Typed { is_repeat, ..typed })
}

/// The bases of a read in place of a region of the reference, with the least quality of them.
/// Nothing for a read that does not go over the region.
fn between(read: &Alignment, region: Region) -> Option<(String, u8)> {
    if !spans(read, region.start(), region.end()) {
        return None;
    }
    let (mut at, mut index) = (read.start, 0_usize);
    let (mut found, mut least) = (String::new(), MOST_QUALITY);
    for &(op, length) in &read.cigar {
        for _ in 0..length {
            // The insertions before the first base and after the last one are not in the region.
            let is_in = region.contains(at) && (op != Op::Insertion || at > region.start());
            if is_in && op.consumes_read() && op != Op::SoftClip {
                found.push(char::from(read.bases.get(index)?.to_ascii_uppercase()));
                least = least.min(read.qualities.get(index).copied().unwrap_or(NO_QUALITY));
            }
            index += usize::from(op.consumes_read());
            at += u64::from(op.consumes_reference());
        }
    }
    Some((found, least))
}

/// The genotype at a place where some bases become another number of bases. An aligner can write
/// such a change in different ways, so this compares the bases of the reads and not their gaps.
fn typed_mixed(
    reads: &Reads<'_>,
    reference: &Reference<'_>,
    changes: &[&Change],
) -> Option<(Typed, Region)> {
    let first = changes.first()?;
    let (mut from, mut to) = (
        first.position,
        first.position + first.reference.len() as u64,
    );
    // The bases on each side that are the same as their neighbor, and one more.
    let is_run = |one: u64, other: u64| {
        let base = reference.base(one);
        base.is_some() && base == reference.base(other)
    };
    from = from.checked_sub(1)?;
    while from > 0 && is_run(from - 1, from) {
        from -= 1;
    }
    from = from.checked_sub(1)?;
    while is_run(to, to + 1) {
        to += 1;
    }
    to += 2;
    let text = |change: &&Change| {
        let after = change.position + change.reference.len() as u64;
        Some(
            reference.text(from, change.position)?
                + &change.alternate
                + &reference.text(after, to)?,
        )
    };
    let others: Option<Vec<String>> = changes.iter().map(text).collect();
    let known = std::iter::once(reference.text(from, to)?).chain(others?);
    let mut alleles: Vec<Allele> = known.map(|text| Allele::new(text, 1.0)).collect();
    let region = Region::between(from, to);
    let own: Vec<(usize, String, u8)> = (reads.all.iter().enumerate())
        .filter_map(|(number, read)| {
            between(read, region).map(|(text, least)| (number, text, least))
        })
        .collect();
    let mut counts: BTreeMap<&String, u32> = BTreeMap::new();
    for (_, text, _) in &own {
        *counts.entry(text).or_default() += 1;
    }
    let counts = counts.into_iter();
    let unlisted = counts.filter(|(text, _)| alleles.iter().all(|one| one.text != **text));
    let unlisted = candidates(&unlisted.collect::<Vec<_>>(), own.len());
    let repeat = reference.repeat(first.position + 1);
    let rare = variable(repeat);
    alleles.extend(unlisted.into_iter().map(|text| Allele::new(text, rare)));
    let shown = own.iter().map(|(number, text, quality)| {
        let read = reads.all[*number];
        let allele = alleles.iter().position(|allele| allele.text == *text);
        let error = chance(*quality) + reads.gap_error(repeat.0, read.mapq);
        (*number, seen(read, allele, error.min(MOST_GAP_ERROR)))
    });
    let shown = single(reads.all, shown.collect());
    let typed = typed_place((from, alleles), shown, 2.0, reads.copies);
    Some((typed, region))
}

/// The genotypes of a sample at the places of some of the smallest changes, each with its weight.
fn typed(
    reads: &mut Reads<'_>,
    reference: &Reference<'_>,
    changes: &BTreeMap<Change, f64>,
) -> Vec<Typed> {
    let mut bases: BTreeMap<u64, Vec<(u8, f64)>> = BTreeMap::new();
    let mut gaps: BTreeMap<u64, Vec<(Gap, f64)>> = BTreeMap::new();
    let mut mixed: BTreeMap<(u64, usize), Vec<&Change>> = BTreeMap::new();
    for (change, weight) in changes {
        let (old, new) = (change.reference.as_bytes(), change.alternate.as_bytes());
        match form(change) {
            Form::Base => {
                let known = bases.entry(change.position).or_default();
                if known.is_empty() {
                    known.push((old[0], 1.0));
                }
                known.push((new[0], *weight));
            }
            Form::Insertion | Form::Deletion => {
                let at = change.position + 1;
                let gap = Gap {
                    at,
                    deleted: old.len() as u64 - 1,
                    inserted: new[1..].to_vec(),
                };
                gaps.entry(at).or_default().push((gap, *weight));
            }
            Form::Mixed => mixed
                .entry((change.position, old.len()))
                .or_default()
                .push(change),
        }
    }
    let mut found = Vec::new();
    for changes in mixed.values() {
        if let Some((typed, region)) = typed_mixed(reads, reference, changes) {
            // An allele that the gene does not list can be one of its smaller changes.
            let listed = 1..=changes.len();
            for (number, _) in typed.shows.iter().filter(|(_, one)| listed.contains(one)) {
                reads.taken[*number].push(region);
            }
            found.push(typed);
        }
    }
    found.extend(typed_bases(reads, reference, &bases));
    let typed = |(at, gaps): (&u64, &Vec<(Gap, f64)>)| typed_gaps(reads, reference, *at, gaps);
    found.extend(gaps.iter().filter_map(typed));
    found.sort_by_key(|typed| typed.position);
    found
}

/// The haplotypes of the reads, from the changes that they have together.
#[derive(Debug, Default)]
struct Blocks {
    /// The votes of each piece of DNA in each block, above 0 for the first haplotype.
    votes: Vec<HashMap<usize, i32>>,
    /// The block of each change that came, and whether its first allele is on the second haplotype.
    places: Vec<(usize, bool)>,
}

impl Blocks {
    /// Takes a change on one copy. `shows` has the pieces of DNA with one of the two alleles, and
    /// is true for the second one. The change joins each block that has enough reads with it.
    fn add(&mut self, shows: &HashMap<usize, bool>) {
        let own = self.votes.len();
        let vote = |is_second: bool| if is_second { -1 } else { 1 };
        self.votes.push(
            shows
                .iter()
                .map(|(dna, second)| (*dna, vote(*second)))
                .collect(),
        );
        self.places.push((own, false));
        for block in 0..own {
            let (mut same, mut other) = (0_u32, 0_u32);
            for (dna, votes) in &self.votes[own] {
                match self.votes[block]
                    .get(dna)
                    .map_or(0, |known| (known * votes).signum())
                {
                    1 => same += 1,
                    -1 => other += 1,
                    _ => {}
                }
            }
            let all = f64::from(same + other);
            let is_clear =
                |count: u32| count >= PHASE_READS && f64::from(count) >= PHASE_SHARE * all;
            if is_clear(same) {
                self.join(block, own, false);
            } else if is_clear(other) {
                self.join(block, own, true);
            }
        }
    }

    /// Puts a block into another one, with its haplotypes the other way round for `is_turned`.
    fn join(&mut self, block: usize, into: usize, is_turned: bool) {
        for (dna, votes) in std::mem::take(&mut self.votes[block]) {
            *self.votes[into].entry(dna).or_default() += if is_turned { -votes } else { votes };
        }
        for place in self.places.iter_mut().filter(|place| place.0 == block) {
            *place = (into, place.1 != is_turned);
        }
    }
}

/// The number of the piece of DNA of each read. The two reads of a pair have the same one.
fn pieces(reads: &[&Alignment]) -> Vec<usize> {
    let mut known: HashMap<&str, usize> = HashMap::new();
    let numbers = reads.iter().map(|read| {
        let next = known.len();
        *known.entry(&read.name).or_insert(next)
    });
    numbers.collect()
}

/// The haplotypes that the file gives its reads, with one entry for each phase set.
fn tagged(reads: &[&Alignment], pieces: &[usize]) -> Vec<HashMap<usize, bool>> {
    let mut sets: BTreeMap<&str, HashMap<usize, bool>> = BTreeMap::new();
    for (read, piece) in reads.iter().zip(pieces) {
        let set = read.tags.get(*b"PS").filter(|_| !read.tags.phase_from_vcf);
        if let (Some(set), Some(haplotype @ (1 | 2))) = (set, read.tags.phase) {
            sets.entry(set).or_default().insert(*piece, haplotype == 2);
        }
    }
    sets.into_values().collect()
}

/// The phase set of each genotype with two alleles, and whether its first allele is on the second
/// haplotype. Nothing for a genotype that no read connects to another one. The haplotypes have the
/// numbers of the file, or the first genotype of a set keeps its order.
fn phases(reads: &[&Alignment], typed: &[Typed], is_noisy: bool) -> Vec<Option<(u64, bool)>> {
    let pieces = pieces(reads);
    let mut blocks = Blocks::default();
    let tagged = tagged(reads, &pieces);
    for shows in &tagged {
        blocks.add(shows);
    }
    let mut own = vec![None; typed.len()];
    for (place, one) in typed.iter().enumerate() {
        let [first, second] = one.genotype[..] else {
            continue;
        };
        if first == second || doubt(one, is_noisy).is_some() {
            continue;
        }
        let shows = one
            .shows
            .iter()
            .filter(|(_, allele)| [first, second].contains(allele));
        let shows = shows.map(|(number, allele)| (pieces[*number], *allele == second));
        own[place] = Some(blocks.places.len());
        blocks.add(&shows.collect());
    }
    let phase = |place: Option<usize>| {
        let (block, is_turned) = blocks.places[place?];
        let mut own = blocks.places.iter().filter(|other| other.0 == block);
        let ((_, first), _) = (own.next()?, own.next()?);
        Some((block as u64, is_turned != *first))
    };
    own.into_iter().map(phase).collect()
}

/// The reason that a genotype does not count.
fn doubt(typed: &Typed, is_noisy: bool) -> Option<Doubt> {
    if typed.depth == 0 {
        return Some(Doubt::NoReads);
    }
    let is_weak = is_weak(typed.quality);
    let share = typed.too_few(is_noisy);
    if typed.depth < FEW && (is_weak || share.is_some()) {
        return Some(Doubt::Few(typed.depth));
    }
    if is_weak {
        return Some(Doubt::Quality(typed.quality as f32));
    }
    if let Some(reads) = share {
        return Some(Doubt::Share(reads, typed.depth));
    }
    // Nanopore reads can all miss a base of a repeat, or have one more.
    if (is_noisy || typed.is_repeat)
        && typed
            .genotype
            .iter()
            .any(|allele| typed.is_rare_gap(*allele))
    {
        let (repeat, _) = calling::Doubt::Repeat.words();
        return Some(Doubt::Filter(repeat.to_owned()));
    }

    let (strand, _) = calling::Doubt::Strand.words();
    typed
        .is_biased(is_noisy)
        .then(|| Doubt::Filter(strand.to_owned()))
}

/// The region whose reads show the alleles of a gene, with room for the bases around the changes.
pub fn region(gene: &Gene, transcript: Option<&Feature>) -> Region {
    let own = crate::shown::region(gene);
    transcript.map_or(own, |transcript| own.hull(transcript.span()))
}

/// The use of a variant of the usual caller that is not at the place of a known change.
fn is_useful(call: &Call, exons: &[Region], is_noisy: bool) -> bool {
    let end = call.position + call.reference.len() as u64;
    let own = Region::between(call.position, end);
    // A change in an exon can alter the protein, also when the reads leave a doubt.
    if exons.iter().any(|exon| exon.overlaps(own)) {
        return !is_noisy;
    }
    // A single base connects the reads of a haplotype. A false one connects wrong reads.
    let counts = call.genotype.map(|allele| &call.counts[allele]);
    let [first, second] = counts.map(Count::reads);
    let evenness = half(first.min(second), first + second);
    let is_even = if is_noisy {
        evenness >= NOISY_UNEVEN && strands(counts[0].strands, counts[1].strands) >= NOISY_UNEVEN
    } else {
        evenness >= UNEVEN[1]
    };
    call.genotype[0] != call.genotype[1]
        && call.reference.len() == 1
        && call.alternates.iter().all(|one| one.len() == 1)
        && call.doubts.is_empty()
        && is_even
}

/// The weight of a change that the gene does not have. Insertions and deletions are more frequent in
/// a repeat.
fn rarity(change: &Change, genome: &Reference<'_>) -> f64 {
    if form(change) == Form::Base {
        ONE_COPY
    } else {
        variable(genome.repeat(change.position + 1))
    }
}

/// Some of the reads of a place with many of them. The two reads of a pair stay together.
fn thinned<'a>(reads: &[&'a Alignment], region: Region) -> Vec<&'a Alignment> {
    let covered = reads
        .iter()
        .filter_map(|read| read.span().intersection(region));
    let covered: u64 = covered.map(Region::len).sum();
    let depth = covered.div_ceil(region.len().max(1));
    let step = usize::try_from(depth.div_ceil(MOST_DEPTH))
        .unwrap_or(1)
        .max(1);
    let pieces = pieces(reads);
    let wanted = reads
        .iter()
        .zip(pieces)
        .filter(|(_, piece)| piece.is_multiple_of(step));
    wanted.map(|(read, _)| *read).collect()
}

/// The insertions and deletions of the reads for each of their aligned bases.
fn noise(reads: &[&Alignment]) -> f64 {
    let (mut gaps, mut bases) = (0_u64, 0_u64);
    for (op, length) in reads.iter().flat_map(|read| &read.cigar) {
        match op {
            Op::Insertion | Op::Deletion => gaps += 1,
            Op::Match | Op::Equal | Op::Diff => bases += u64::from(*length),
            _ => {}
        }
    }
    gaps as f64 / bases.max(1) as f64
}

/// The genotypes of a gene in the reads of a sample.
#[derive(Debug, Clone, PartialEq)]
pub struct Genotypes {
    /// The changes of the gene, and the other variants of the reads.
    pub records: Vec<Record>,
    /// Whether the reads have too many errors to find a change of the protein that no allele has.
    /// The records then have none.
    pub is_noisy: bool,
}

/// The genotypes of the changes of a gene with one or two copies, and of the other variants that the
/// reads show in the [`region`] of the gene. `bases` are the bases of the genome from `start`, with
/// some bases on each side of the region.
pub fn genotypes(
    gene: &Gene,
    reads: &[&Alignment],
    copies: u8,
    transcript: Option<&Feature>,
    (bases, start): (&[u8], u64),
) -> Genotypes {
    let genome = Reference { bases, start };
    let region = region(gene, transcript);
    let hidden = [SECONDARY, DUPLICATE, QC_FAIL];
    let reads = reads.iter().copied();
    let reads = reads.filter(|read| hidden.iter().all(|flag| !read.has(*flag)));
    let reads = thinned(&reads.collect::<Vec<_>>(), region);
    let noise = noise(&reads);
    let is_noisy = is_below(NOISY, noise);
    let split = |change: &Change| {
        let end = change.position + change.reference.len() as u64;
        let own = Region::between(change.position, end);
        parts(&genome, own, &change.alternate).unwrap_or_default()
    };
    let known = gene.changes.iter().flat_map(split);
    let known: BTreeMap<Change, f64> = known.map(|change| (change, 1.0)).collect();
    let is_near = |position: u64| known.keys().any(|change| change.position == position);
    let blocks = transcript.into_iter().flat_map(Feature::blocks);
    let exons: Vec<Region> = blocks.map(|exon| exon.expand(SPLICE, u64::MAX)).collect();
    let mut changes = known.clone();
    for call in calling::calls(&reads, (bases, start), region) {
        if !is_near(call.position) && !is_useful(&call, &exons, is_noisy) {
            continue;
        }
        for alternate in &call.alternates {
            let change = Change {
                position: call.position,
                reference: call.reference.clone(),
                alternate: alternate.clone(),
            };
            for change in split(&change) {
                let weight = rarity(&change, &genome);
                changes.entry(change).or_insert(weight);
            }
        }
    }
    let own = |read: &&Alignment| {
        let mut own = Vec::new();
        walk(read, |_, _, _| {}, |gap| own.push(genome.leftmost(gap)));
        own
    };
    let mut own = Reads {
        all: &reads,
        gaps: reads.iter().map(own).collect(),
        taken: vec![Vec::new(); reads.len()],
        noise,
        copies,
    };
    let typed = typed(&mut own, &genome, &changes);
    let phases = phases(&reads, &typed, is_noisy);
    let record = |(one, phase): (Typed, Option<(u64, bool)>)| {
        let mut alleles: Vec<Option<usize>> = one.genotype.iter().copied().map(Some).collect();
        let mut doubt = doubt(&one, is_noisy);
        if one.depth == 0 {
            alleles.fill(None);
        }
        if usize::from(copies) < alleles.len() {
            alleles = vec![None];
            doubt = doubt.or(Some(Doubt::Mixed));
        }
        if phase.is_some_and(|(_, is_turned)| is_turned) {
            alleles.reverse();
        }
        let mut texts = one.alleles.into_iter().map(|allele| allele.text);
        let reference = texts.next().unwrap_or_default();
        let end = one.position + reference.len() as u64;
        let place = Region::between(one.position, end);
        Record {
            alleles,
            set: phase.map(|(set, _)| set),
            doubt,
            ..Record::new(place, &reference, texts.collect())
        }
    };
    Genotypes {
        records: typed.into_iter().zip(phases).map(record).collect(),
        is_noisy,
    }
}

#[cfg(test)]
mod tests {
    use super::{
        Allele, Blocks, Genotypes, LEAST_ERROR, Reads, before, between, doubt, genotype, genotypes,
        half, is_useful, noise, rarity, region, thinned, typed_gaps, typed_mixed,
    };
    use crate::alignment::{Alignment, DUPLICATE, Op, QC_FAIL, REVERSE, SECONDARY, Tags};
    use crate::calling::{
        self, Call, Count, Gap, MOST_ERROR, MOST_GAP_ERROR, ONE_COPY, Reference, Seen, gap_error,
        is_weak, variable,
    };
    use crate::shown::{Doubt, Record, shown};
    use crate::star::{Change, Gene};
    use crate::{Feature, Region, Strand};
    use std::collections::HashMap;

    const START: u64 = 1_000;

    /// The genome from place 1000. It has a repeat of `TA` from place 1152 and a run of `C` with a
    /// `T` in it from place 1261. The exon from place 1320 is `ATG GAA CGT GCA TAA`.
    fn genome() -> Vec<u8> {
        let mut state = 7_u64;
        let mut base = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            b"ACGT"[(state >> 33) as usize % 4]
        };
        let mut bases: Vec<u8> = (0..500).map(|_| base()).collect();
        let parts: [(usize, &[u8]); 8] = [
            (98, b"GACTG"),
            (150, b"GCTATATATATATCG"),
            (198, b"CAGATTCGAC"),
            (260, b"ACCCCCTCCCCAG"),
            (288, b"CTACG"),
            (318, b"AGATGGAACGTGCATAAGC"),
            (378, b"CTACG"),
            (438, b"CTGAC"),
        ];
        for (place, part) in parts {
            bases[place..place + part.len()].copy_from_slice(part);
        }
        bases
    }

    fn change(text: &str) -> Change {
        let mut parts = text.split('-');
        let mut next = || parts.next().unwrap();
        Change {
            position: next().parse().unwrap(),
            reference: next().to_owned(),
            alternate: next().to_owned(),
        }
    }

    /// A base, a repeat with one copy more or less, four bases that go with a base in them, a base
    /// that becomes two or three, and another base far away.
    fn gene() -> Gene {
        let changes = [
            "1100-C-T",
            "1151-C-CTA",
            "1151-CTA-C",
            "1200-GATTC-G",
            "1202-T-A",
            "1266-T-CC",
            "1266-T-CCC",
            "1440-G-A",
        ];
        Gene {
            contig: "1".to_owned(),
            changes: changes.map(change).to_vec(),
            ..Gene::default()
        }
    }

    fn transcript() -> Feature {
        let exon = Region::between(1_320, 1_335);
        Feature::new("t", exon, Strand::Forward)
            .with_blocks(vec![exon])
            .with_coding(Some(exon))
    }

    /// A read over a part of the genome, from DNA with some changes.
    fn read(name: &str, (from, to): (u64, u64), changes: &[&str]) -> Alignment {
        let genome = genome();
        let base = |place: u64| genome[(place - START) as usize];
        let mut cigar: Vec<(Op, u32)> = Vec::new();
        let mut add = |op: Op, length: u64| match cigar.last_mut() {
            Some((last, count)) if *last == op => *count += length as u32,
            _ if length > 0 => cigar.push((op, length as u32)),
            _ => {}
        };
        let (mut at, mut bases) = (from, Vec::new());
        for change in changes.iter().map(|text| change(text)) {
            let (old, new) = (change.reference.len() as u64, change.alternate.len() as u64);
            if change.position < from || change.position + old > to {
                continue;
            }
            bases.extend((at..change.position).map(base));
            bases.extend(change.alternate.bytes());
            add(Op::Match, change.position - at + old.min(new));
            add(Op::Insertion, new.saturating_sub(old));
            add(Op::Deletion, old.saturating_sub(new));
            at = change.position + old;
        }
        bases.extend((at..to).map(base));
        add(Op::Match, to - at);
        Alignment {
            name: name.to_owned(),
            start: from,
            flags: 0,
            mapq: 60,
            cigar,
            qualities: vec![30; bases.len()],
            bases,
            mate: None,
            tags: Tags::default(),
        }
    }

    /// Reads over all of the genome from two copies in turn, on both strands.
    fn reads(count: usize, copies: [&[&str]; 2]) -> Vec<Alignment> {
        let own = (0..count).map(|number| {
            let name = format!("r{number}");
            let mut read = read(&name, (1_000, 1_500), copies[number % 2]);
            read.flags = if number / 2 % 2 == 0 { 0 } else { REVERSE };
            read
        });
        own.collect()
    }

    fn found(reads: &[Alignment], copies: u8) -> Genotypes {
        found_in(&gene(), reads, copies)
    }

    fn found_in(gene: &Gene, reads: &[Alignment], copies: u8) -> Genotypes {
        let reads: Vec<&Alignment> = reads.iter().collect();
        genotypes(
            gene,
            &reads,
            copies,
            Some(&transcript()),
            (&genome(), START),
        )
    }

    /// The genotype of a record with its alleles as text, and its doubt.
    fn text(record: &Record) -> String {
        let allele = |allele: &Option<usize>| match allele {
            Some(0) => record.reference.clone(),
            Some(number) => record.alternates[number - 1].clone(),
            None => ".".to_owned(),
        };
        let alleles: Vec<String> = record.alleles.iter().map(allele).collect();
        let doubt = match &record.doubt {
            None => String::new(),
            Some(Doubt::Quality(_)) => " Quality".to_owned(),
            Some(doubt) => format!(" {doubt:?}"),
        };
        format!("{} {}{doubt}", record.region.start(), alleles.join("/"))
    }

    fn texts(found: &Genotypes) -> Vec<String> {
        found.records.iter().map(text).collect()
    }

    /// The records at some places.
    fn at(found: &Genotypes, places: &[u64]) -> Vec<String> {
        let records = found.records.iter();
        let records = records.filter(|record| places.contains(&record.region.start()));
        records.map(text).collect()
    }

    /// The haplotype of the last allele of each genotype with a phase, by its place.
    fn haplotypes(found: &Genotypes) -> HashMap<u64, (u64, bool)> {
        let records = found.records.iter();
        let of = |record: &Record| {
            let set = record.set?;
            let is_second = record.alleles[0] < record.alleles[1];
            Some((record.region.start(), (set, is_second)))
        };
        records.filter_map(of).collect()
    }

    #[test]
    fn each_known_change_has_a_genotype() {
        assert_eq!(
            texts(&found(&reads(10, [&[], &[]]), 2)),
            [
                "1100 C/C",
                "1151 CTA/CTA",
                "1200 GATTC/GATTC",
                "1202 T/T",
                "1260 ACCCCCTCCCCA/ACCCCCTCCCCA",
                "1440 G/G",
            ]
        );
    }

    #[test]
    fn few_reads_leave_a_doubt() {
        let few = texts(&found(&reads(5, [&[], &[]]), 2));
        assert_eq!(few[0], "1100 C/C Few(5)");
        assert_eq!(few.len(), 6);
        assert!(few.iter().all(|text| text.ends_with("Few(5)")), "{few:?}");
        // One of the reads has another base.
        let with = |count: usize| {
            let mut all = reads(count, [&[], &[]]);
            all[0] = read("r0", (1_000, 1_500), &["1100-C-T"]);
            at(&found(&all, 2), &[1_100]).concat()
        };
        assert!(with(7).ends_with(" Few(7)"), "{}", with(7));
        assert!(with(8).ends_with(" Quality"), "{}", with(8));
        let none = texts(&found(&[], 2));
        assert_eq!(none[0], "1100 ./. NoReads");
        assert!(
            none.iter().all(|text| text.ends_with("NoReads")),
            "{none:?}"
        );
    }

    #[test]
    fn a_change_is_on_one_copy_or_on_both() {
        let own = ["1100-C-T", "1151-C-CTA", "1200-GATTC-G", "1266-T-CC"];
        let one = found(&reads(20, [&[], &own]), 2);
        assert_eq!(
            texts(&one),
            [
                "1100 C/T",
                "1151 CTA/CTATA",
                "1200 GATTC/G",
                "1202 T/*",
                "1260 ACCCCCTCCCCA/ACCCCCCCCCCCA",
                "1266 T/*",
                "1266 T/*",
                "1440 G/G",
            ]
        );
        let both = found(&reads(20, [&own, &own]), 2);
        assert_eq!(
            texts(&both),
            [
                "1100 T/T",
                "1151 CTATA/CTATA",
                "1200 G/G",
                "1202 */*",
                "1260 ACCCCCCCCCCCA/ACCCCCCCCCCCA",
                "1266 */*",
                "1266 */*",
                "1440 G/G",
            ]
        );
        // The two copies have different changes at one place.
        let two = found(&reads(20, [&["1151-C-CTA"], &["1151-CTA-C"]]), 2);
        for record in &two.records {
            assert_eq!(record.region.len(), record.reference.len() as u64);
        }
        assert_eq!(at(&two, &[1_151]), ["1151 CTATA/C"]);
    }

    /// The place of a known change can have an allele that no table lists.
    #[test]
    fn unlisted_alleles_have_a_genotype_too() {
        let own = ["1100-C-G", "1151-C-CTATA", "1266-T-C"];
        let one = found(&reads(20, [&[], &own]), 2);
        assert_eq!(
            at(&one, &[1_100, 1_151, 1_260]),
            [
                "1100 C/G",
                "1151 CTA/CTATATA",
                "1260 ACCCCCTCCCCA/ACCCCCCCCCCA",
            ]
        );
    }

    /// A read with a change of some bases to another number of bases shows no smaller change there.
    #[test]
    fn a_change_of_more_bases_hides_smaller_ones() {
        let own = Gene {
            changes: ["1260-A-AC", "1266-T-CC"].map(change).to_vec(),
            ..gene()
        };
        let one = |changes: [&[&str]; 2]| texts(&found_in(&own, &reads(20, changes), 2));
        assert_eq!(
            one([&[], &["1266-T-CC"]]),
            [
                "1260 ACCCCCTCCCCA/ACCCCCCCCCCCA",
                "1260 A/*",
                // The reads have another base there, and an insertion after it.
                "1266 T/*",
                "1266 T/*",
            ]
        );
        assert_eq!(
            one([&[], &["1260-A-AC"]]),
            ["1260 ACCCCCTCCCCA/ACCCCCCTCCCCA", "1260 A/AC"]
        );
    }

    /// The errors and the rare alleles of a longer change are the ones of the repeat after it.
    #[test]
    fn longer_changes_have_the_errors_of_a_repeat() {
        let (genome, longer) = (genome(), change("1266-T-CC"));
        let genome = Reference {
            bases: &genome,
            start: START,
        };
        let typed = |all: &[&Alignment]| {
            let reads = Reads {
                all,
                gaps: vec![Vec::new(); all.len()],
                taken: vec![Vec::new(); all.len()],
                noise: 0.0,
                copies: 2,
            };
            typed_mixed(&reads, &genome, &[&longer]).unwrap()
        };
        let own = ["one", "two"].map(|name| {
            let mut own = read(name, (1_000, 1_500), &["1266-T-CC"]);
            (own.qualities, own.mapq) = (vec![20; own.bases.len()], 10);
            own
        });
        let (found, region) = typed(&own.each_ref());
        assert_eq!(region, Region::between(1_260, 1_272));
        // The run after the change has four bases.
        let seen = Seen {
            allele: Some(1),
            error: 0.01 + gap_error(4) + 0.1,
            is_reverse: false,
            haplotype: None,
        };
        let (_, quality) = genotype(&[seen; 2], &found.alleles, 2.0, 2);
        assert!((found.quality - quality).abs() < 1e-9, "{}", found.quality);
        let others = reads(8, [&[], &["1266-T-C"]]);
        let (found, _) = typed(&others.iter().collect::<Vec<_>>());
        let weights: Vec<f64> = found.alleles.iter().map(|allele| allele.weight).collect();
        assert_eq!(weights, [1.0, 1.0, variable((4, 1))]);
    }

    /// Reads with some errors can all have one unit of a repeat less.
    #[test]
    fn a_rare_gap_in_a_long_repeat_has_a_doubt() {
        let genome = genome();
        let reference = Reference {
            bases: &genome,
            start: START,
        };
        let less = |at: u64| Gap {
            at,
            deleted: 2,
            inserted: Vec::new(),
        };
        // The repeat has six copies of `TA` from place 1152. Its last four are from place 1156.
        let doubts = |at: u64, weight: f64, noise: f64| {
            let own = reads(16, [&[], &["1151-CTA-C"]]);
            let all: Vec<&Alignment> = own.iter().collect();
            let gaps = (0..16).map(|number| {
                let gap = (number % 2 == 1).then(|| less(at));
                gap.into_iter().collect()
            });
            let reads = Reads {
                all: &all,
                gaps: gaps.collect(),
                taken: vec![Vec::new(); 16],
                noise,
                copies: 2,
            };
            let typed = typed_gaps(&reads, &reference, at, &[(less(at), weight)]).unwrap();
            assert_eq!(typed.genotype, [0, 1]);
            [false, true].map(|is_noisy| match doubt(&typed, is_noisy) {
                Some(Doubt::Filter(name)) => name,
                other => format!("{other:?}"),
            })
        };
        assert_eq!(doubts(1_152, 0.1, 0.0051), ["Repeat", "Repeat"]);
        assert_eq!(doubts(1_152, 0.1, 0.005), ["None", "Repeat"]);
        assert_eq!(doubts(1_152, 1.0, 0.0051), ["None", "None"]);
        assert_eq!(doubts(1_156, 0.1, 0.0051), ["None", "Repeat"]);
    }

    /// Such a change needs two bases of the genome before it.
    #[test]
    fn a_change_at_the_start_of_the_contig_has_no_genotype() {
        let first = |text| {
            let own = Gene {
                changes: vec![change(text)],
                ..gene()
            };
            texts(&genotypes(&own, &[], 2, None, (b"ACGTAC", 0)))
        };
        assert_eq!(first("1-C-GG"), [""; 0]);
        assert_eq!(first("2-G-TT"), ["0 ./. NoReads"]);
    }

    /// A read must go over all places where a gap can stand. The repeat ends at 1163.
    #[test]
    fn reads_that_end_in_a_repeat_do_not_count() {
        let until = |end: u64| {
            let all: Vec<Alignment> = (0..12)
                .map(|number| read(&format!("r{number}"), (1_050, end), &[]))
                .collect();
            at(&found(&all, 2), &[1_151]).concat()
        };
        assert_eq!(until(1_164), "1151 CTA/CTA");
        assert_eq!(until(1_163), "1151 ./. NoReads");
    }

    #[test]
    fn errors_grow_with_the_noise_of_the_reads() {
        let with = |noise: f64| Reads {
            all: &[],
            gaps: Vec::new(),
            taken: Vec::new(),
            noise,
            copies: 2,
        };
        let near = |one: f64, two: f64| assert!((one - two).abs() < 1e-9, "{one} {two}");
        // A quality of 10 is a chance of 0.1.
        near(with(0.0).error(60, 60), LEAST_ERROR + 1e-6);
        near(with(0.0).error(10, 60), 0.1 + 1e-6);
        near(with(0.0).error(10, 10), 0.2);
        near(with(0.01).error(60, 10), 0.04 + 0.1);
        near(with(0.0).error(0, 0), MOST_ERROR);
        let usual = gap_error(1);
        near(with(0.0).gap_error(1, 60), usual + 1e-6);
        near(with(0.5 * usual).gap_error(8, 60), gap_error(8) + 1e-6);
        near(with(3.0 * usual).gap_error(1, 10), 3.0 * usual + 0.1);
        near(with(3.0 * usual).gap_error(60, 0), MOST_GAP_ERROR);
    }

    /// A gene on the X chromosome of a male has one copy, as has a mitochondrial gene.
    #[test]
    fn one_copy_has_one_allele() {
        let own = ["1100-C-T", "1200-GATTC-G"];
        let one = found(&reads(4, [&own, &own]), 1);
        assert_eq!(
            texts(&one),
            [
                "1100 T",
                "1151 CTA",
                "1200 G",
                "1202 *",
                "1260 ACCCCCTCCCCA",
                "1440 G",
            ]
        );
        // The mitochondria of a person can differ.
        let mixed = found(&reads(12, [&[], &own]), 1);
        assert_eq!(at(&mixed, &[1_100, 1_440]), ["1100 . Mixed", "1440 G"]);
        // One read with an error does not make a second allele.
        let mut wrong = reads(12, [&[], &[]]);
        wrong[3] = read("wrong", (1_000, 1_500), &own);
        assert_eq!(at(&found(&wrong, 1), &[1_100]), ["1100 C"]);
    }

    #[test]
    fn hidden_reads_do_not_count() {
        let mut all = reads(24, [&[], &["1100-C-T"]]);
        for (number, read) in all.iter_mut().enumerate().skip(12) {
            read.flags |= [SECONDARY, DUPLICATE, QC_FAIL][number % 3];
        }
        let few: Vec<Alignment> = all[..12].to_vec();
        assert_eq!(found(&all, 2), found(&few, 2));
        assert_eq!(at(&found(&all[12..], 2), &[1_100]), ["1100 ./. NoReads"]);
    }

    /// The two reads of a pair are one piece of DNA.
    #[test]
    fn a_pair_counts_once() {
        let pair = |number: usize, first: &[&str], second: &[&str]| {
            let name = format!("p{number}");
            [
                read(&name, (1_050, 1_250), first),
                read(&name, (1_080, 1_300), second),
            ]
        };
        let own = ["1100-C-T"];
        let same: Vec<Alignment> = (0..5).flat_map(|number| pair(number, &own, &own)).collect();
        assert_eq!(at(&found(&same, 2), &[1_100]), ["1100 T/T Few(5)"]);
        let both = same
            .iter()
            .cloned()
            .chain((5..10).flat_map(|one| pair(one, &[], &own)));
        // The reads of the last five pairs differ from each other.
        assert_eq!(
            at(&found(&both.collect::<Vec<_>>(), 2), &[1_100]),
            ["1100 T/T Few(5)"]
        );
    }

    /// The errors of a place, of another place of the genome that is almost the same, and of one
    /// strand all look like a second allele.
    #[test]
    fn uneven_alleles_leave_a_doubt() {
        let with = |count: usize, change: &'static str| {
            let mut all = reads(40, [&[], &[]]);
            for read in all.iter_mut().take(count) {
                let flags = read.flags;
                *read = self::read(&read.name, (1_000, 1_500), &[change]);
                read.flags = flags;
            }
            found(&all, 2)
        };
        let texts = |count, change| at(&with(count, change), &[1_100, 1_330]);
        assert_eq!(texts(2, "1100-C-T"), ["1100 C/C"]);
        assert_eq!(texts(9, "1100-C-T"), ["1100 C/T Share(9, 40)"]);
        assert_eq!(texts(11, "1100-C-T"), ["1100 C/T"]);
        // Nobody expects this change, so it needs more.
        assert_eq!(
            texts(11, "1330-C-A"),
            ["1100 C/C", "1330 C/A Share(11, 40)"]
        );
        assert_eq!(texts(13, "1330-C-A"), ["1100 C/C", "1330 C/A"]);
        // The reads with an even number have the reference.
        let with = |is_reverse: fn(usize) -> bool| {
            let mut all = reads(40, [&[], &["1100-C-T"]]);
            for (number, read) in all.iter_mut().enumerate() {
                read.flags = if is_reverse(number) { REVERSE } else { 0 };
            }
            at(&found(&all, 2), &[1_100]).concat()
        };
        let biased = "1100 C/T Filter(\"StrandBias\")";
        assert_eq!(with(|number| number % 2 == 1), biased);
        assert_eq!(with(|number| number % 2 == 1 || number < 20), biased);
        // The other allele is on both strands.
        assert_eq!(with(|number| number % 2 == 0 || number < 20), "1100 C/T");
    }

    /// Two changes on one copy have one haplotype, and changes on two copies have two.
    #[test]
    fn reads_put_changes_on_a_haplotype() {
        let same = haplotypes(&found(&reads(12, [&[], &["1100-C-T", "1440-G-A"]]), 2));
        assert_eq!(same[&1_100], same[&1_440]);
        let other = haplotypes(&found(&reads(12, [&["1100-C-T"], &["1440-G-A"]]), 2));
        assert_eq!(other[&1_100].0, other[&1_440].0);
        assert_eq!([other[&1_100].1, other[&1_440].1], [true, false]);
        // A change alone has nothing to compare.
        assert_eq!(
            haplotypes(&found(&reads(12, [&[], &["1100-C-T"]]), 2)),
            HashMap::new()
        );
    }

    /// Short reads connect two far changes only over a variant between them. The reads of a pair
    /// connect without one.
    #[test]
    fn haplotypes_go_from_read_to_read() {
        let copies = |between: bool| {
            let second: &[&str] = if between {
                &["1100-C-T", "1290-A-C", "1440-G-A"]
            } else {
                &["1100-C-T", "1440-G-A"]
            };
            [&[][..], second]
        };
        let short = |copies: [&[&str]; 2], is_paired: bool| {
            let parts = [(1_060, 1_295), (1_285, 1_480)];
            let own = (0..48).map(|number| {
                let name = if is_paired { number / 2 } else { number };
                let mut read = read(
                    &format!("s{name}"),
                    parts[number % 2],
                    copies[number / 2 % 2],
                );
                read.flags = if number / 4 % 2 == 0 { 0 } else { REVERSE };
                read
            });
            haplotypes(&found(&own.collect::<Vec<_>>(), 2))
        };
        assert_eq!(genome()[290], b'A');
        let joined = short(copies(true), false);
        assert_eq!(joined.len(), 3);
        assert_eq!(joined[&1_100], joined[&1_440]);
        assert_eq!(short(copies(false), false), HashMap::new());
        let paired = short(copies(false), true);
        assert_eq!(paired[&1_100], paired[&1_440]);
    }

    /// `WhatsHap` and other programs write the haplotype and the phase set of a read. Variants far
    /// outside the gene can connect the reads there.
    #[test]
    fn tags_of_the_file_connect_reads() {
        let tagged = |sets: [&str; 2], from_vcf: bool, turned: bool| {
            let parts = [(1_060, 1_250), (1_300, 1_480)];
            let own = (0..48).map(|number| {
                let copy = number / 2 % 2;
                let changes: &[&str] = [&[][..], &["1100-C-T", "1440-G-A"]][copy];
                let mut read = read(&format!("t{number}"), parts[number % 2], changes);
                read.flags = if number / 4 % 2 == 0 { 0 } else { REVERSE };
                let is_second = (copy == 1) != (turned && number % 2 == 1);
                read.tags.phase = Some(1 + i64::from(is_second));
                read.tags.phase_from_vcf = from_vcf;
                read.tags.all = vec![(*b"PS", sets[number % 2].to_owned())];
                read
            });
            haplotypes(&found(&own.collect::<Vec<_>>(), 2))
        };
        let same = tagged(["7", "7"], false, false);
        assert_eq!(same[&1_100], same[&1_440]);
        let turned = tagged(["7", "7"], false, true);
        assert_eq!(turned[&1_100].0, turned[&1_440].0);
        // The numbers of the haplotypes are the ones of the file.
        let seconds = |found: &HashMap<u64, (u64, bool)>| [found[&1_100].1, found[&1_440].1];
        assert_eq!(seconds(&same), [true, true]);
        assert_eq!(seconds(&turned), [true, false]);
        // The haplotypes of two sets have no connection.
        let two = tagged(["7", "8"], false, false);
        assert_ne!(two[&1_100].0, two[&1_440].0);
        // Tags that genie made from a VCF file have no phase set of their own.
        assert_eq!(tagged(["7", "7"], true, false), HashMap::new());
    }

    #[test]
    fn blocks_need_enough_reads() {
        let shows = |text: &str| -> HashMap<usize, bool> {
            let own = text.bytes().enumerate().filter(|(_, one)| *one != b'.');
            own.map(|(dna, one)| (dna, one == b'2')).collect()
        };
        for (one, two, wanted) in [
            ("111222", "111222", Some(false)),
            ("111222", "222111", Some(true)),
            ("11....", "11....", None),
            ("111...", "111...", Some(false)),
            ("111112", "111111", Some(false)),
            ("111122", "111111", None),
            ("1112", "1111", None),
            ("111111", "222221", Some(true)),
        ] {
            let mut blocks = Blocks::default();
            blocks.add(&shows(one));
            blocks.add(&shows(two));
            let [first, second] = blocks.places[..] else {
                panic!("two places");
            };
            let found = (first.0 == second.0).then_some(first.1 != second.1);
            assert_eq!(found, wanted, "{one} {two}");
        }
        // The third place joins the two others, which have no read in common.
        let mut blocks = Blocks::default();
        for text in ["111222......", "......222111", "111222111222"] {
            blocks.add(&shows(text));
        }
        assert_eq!(blocks.places, [(2, false), (2, true), (2, false)]);
        // The turned block keeps its votes the other way round.
        blocks.add(&shows("......111222"));
        assert_eq!(
            blocks.places,
            [(3, false), (3, true), (3, false), (3, false)]
        );
        // The first two places have two reads in common, and the third one more with the second.
        let mut blocks = Blocks::default();
        for text in ["111222.", "....222", "1112222"] {
            blocks.add(&shows(text));
        }
        assert_eq!(blocks.places, [(2, false), (2, false), (2, false)]);
    }

    /// The names of the alleles need the changes of the protein that no allele has.
    #[test]
    fn exons_show_other_changes() {
        let copies: [&[&str]; 2] = [&[], &["1289-TA-T", "1326-C-CA", "1330-C-A", "1380-A-AT"]];
        let all = found(&reads(20, copies), 2);
        assert!(!all.is_noisy);
        let transcript = transcript();
        let names = |found: &Genotypes| {
            let shown = shown(
                &gene(),
                &found.records,
                Some(&transcript),
                (&genome(), START),
            );
            let strays: Vec<String> = shown.strays.into_iter().map(|stray| stray.name).collect();
            (strays, shown.unsure)
        };
        let one = found(&reads(40, [&[], &["1327-G-A"]]), 2);
        assert_eq!(names(&one).0, ["p.Arg3His"]);
        // A gap outside of the exon has no use.
        let places: Vec<u64> = all.records.iter().map(|one| one.region.start()).collect();
        let others = places
            .iter()
            .filter(|place| (1_280..1_400).contains(*place));
        assert_eq!(others.copied().collect::<Vec<_>>(), [1_326, 1_330]);
        // A deletion can start before the exon, and ten bases before it can matter.
        let of = |from: u64, to: u64| {
            let bases = String::from_utf8(
                genome()[(from - START) as usize..][..(to - from) as usize].to_vec(),
            );
            let bases = bases.unwrap();
            let change = format!("{from}-{bases}-{}", &bases[..1]);
            let found = found(&reads(20, [&[], &[&change]]), 2);
            found
                .records
                .iter()
                .any(|one| (1_280..1_400).contains(&one.region.start()))
        };
        assert!(of(1_303, 1_311));
        assert!(!of(1_303, 1_309));
        let mut few = reads(40, [&[], &[]]);
        for read in few.iter_mut().take(10) {
            *read = self::read(&read.name, (1_000, 1_500), &["1327-G-A"]);
        }
        assert_eq!(names(&found(&few, 2)).0, [""; 0]);
        assert_eq!(
            names(&found(&few, 2)).1,
            [("p.Arg3His".to_owned(), Doubt::Share(10, 40))]
        );
    }

    #[test]
    fn gaps_are_more_frequent_in_repeats() {
        // The repeat has 16 bases of one kind from place 1003.
        let genome = Reference {
            bases: b"GATAAAAAAAAAAAAAAAAGTCTG",
            start: START,
        };
        let of = |text: &str| rarity(&change(text), &genome);
        let near = |one: f64, two: f64| assert!((one - two).abs() < 1e-12, "{one} {two}");
        near(of("1002-T-TA"), variable((16, 1)));
        near(of("1002-TA-T"), variable((16, 1)));
        near(of("1002-T-C"), ONE_COPY);
        near(of("1019-G-GC"), ONE_COPY);
        assert!(variable((16, 1)) > 2.0 * ONE_COPY);
    }

    /// A variant outside of the exons connects the reads only when it is sure.
    #[test]
    fn a_variant_must_be_good_to_connect_reads() {
        let call = |strands: [[u32; 2]; 2]| Call {
            position: 50,
            reference: "A".to_owned(),
            alternates: vec!["C".to_owned()],
            genotype: [0, 1],
            is_phased: false,
            quality: 60.0,
            genotype_quality: 60.0,
            depth: 0,
            counts: strands
                .map(|strands| Count {
                    strands,
                    haplotypes: [0, 0],
                })
                .to_vec(),
            doubts: Vec::new(),
        };
        let exons = [Region::between(100, 200)];
        // The strands, and the use for reads with few errors and with many.
        for (strands, wanted) in [
            ([[10, 10], [10, 10]], [true, true]),
            ([[10, 10], [5, 5]], [true, false]),
            ([[10, 10], [2, 2]], [false, false]),
            ([[2, 2], [10, 10]], [false, false]),
            ([[20, 0], [0, 20]], [true, false]),
        ] {
            let found = [false, true].map(|is_noisy| is_useful(&call(strands), &exons, is_noisy));
            assert_eq!(found, wanted, "{strands:?}");
        }
        let even = || call([[10, 10]; 2]);
        let is_good = |call: Call| is_useful(&call, &exons, false);
        assert!(!is_good(Call {
            genotype: [1, 1],
            ..even()
        }));
        assert!(!is_good(Call {
            alternates: vec!["AC".to_owned()],
            ..even()
        }));
        assert!(!is_good(Call {
            reference: "AC".to_owned(),
            ..even()
        }));
        assert!(!is_good(Call {
            doubts: vec![calling::Doubt::Strand],
            ..even()
        }));
    }

    /// Reads with many wrong gaps show the known changes only.
    #[test]
    fn noisy_reads_show_known_changes_only() {
        // An error at eight places of 500 bases, outside of the exon.
        let wrong = [1_020, 1_050, 1_080, 1_120, 1_180, 1_300, 1_360, 1_400].map(|place: u64| {
            let bases = String::from_utf8(genome()[(place - START) as usize..][..1].to_vec());
            let base = bases.unwrap();
            format!(
                "{place}-{base}-{base}{}",
                if base == "A" { "C" } else { "A" }
            )
        });
        let with = |changes: &[&'static str]| {
            let mut own: Vec<&str> = wrong.iter().map(String::as_str).collect();
            own.extend(changes);
            own.sort_unstable();
            own
        };
        let own = ["1100-C-T", "1290-A-C", "1330-C-A"];
        let quiet = found(&reads(24, [&[], &own]), 2);
        assert!(!quiet.is_noisy);
        let places = [1_100, 1_290, 1_330];
        assert_eq!(at(&quiet, &places), ["1100 C/T", "1290 A/C", "1330 C/A"]);
        let mut all = reads(24, [&with(&[]), &with(&own)]);
        let noisy = found(&all, 2);
        assert!(noisy.is_noisy);
        assert_eq!(at(&noisy, &places), ["1100 C/T", "1290 A/C"]);
        // The errors of noisy reads are often on one strand, or less frequent than an allele.
        let mut quiet = reads(24, [&[], &own]);
        for read in quiet.iter_mut().chain(&mut all).skip(1).step_by(2) {
            read.flags = REVERSE;
        }
        assert_eq!(at(&found(&quiet, 2), &[1_100]), ["1100 C/T"]);
        assert_eq!(
            at(&found(&all, 2), &[1_100]),
            ["1100 C/T Filter(\"StrandBias\")"]
        );
    }

    #[test]
    fn many_reads_give_the_same_answer_as_some() {
        let copies: [&[&str]; 2] = [&[], &["1100-C-T", "1440-G-A"]];
        let all: Vec<Alignment> = reads(1_600, copies);
        let depth = |all: &[Alignment]| {
            let reads: Vec<&Alignment> = all.iter().collect();
            thinned(&reads, Region::between(1_000, 1_500)).len()
        };
        assert_eq!(
            [depth(&all[..500]), depth(&all[..501]), depth(&all)],
            [500, 251, 400]
        );
        // The reads of a pair stay together.
        let pairs: Vec<Alignment> = (0..1_600)
            .map(|number| read(&format!("p{}", number / 2), (1_000, 1_500), &[]))
            .collect();
        let pairs: Vec<&Alignment> = pairs.iter().collect();
        let kept = thinned(&pairs, Region::between(1_000, 1_500));
        assert!(kept.chunks(2).all(|pair| pair[0].name == pair[1].name));
        assert_eq!(depth(&[]), 0);
    }

    #[test]
    fn noise_counts_the_gaps_of_the_aligned_bases() {
        let mut one = read("one", (1_000, 1_100), &["1020-A-AG", "1050-AC-A"]);
        one.cigar.push((Op::SoftClip, 900));
        assert!((noise(&[&one]) - 2.0 / 99.0).abs() < 1e-12);
        assert!(noise(&[]).abs() < 1e-12);
    }

    #[test]
    fn coins_and_weights_have_the_right_chances() {
        for (heads, coins, wanted) in [
            (0, 0, 1.0),
            (0, 3, 0.125),
            (1, 3, 0.5),
            (3, 3, 1.0),
            (2, 10, 56.0 / 1_024.0),
            (12, 10, 1.0),
        ] {
            let found = half(heads, coins);
            assert!((found - wanted).abs() < 1e-9, "{heads} {coins} {found}");
        }
        let alleles = [("A", 1.0), ("C", 1.0), ("G", 0.1), ("T", 0.01)];
        let alleles = alleles.map(|(text, weight)| Allele::new(text, weight));
        for (one, wanted) in [
            ([0, 0], 1.0),
            ([0, 1], 2.0),
            ([0, 2], 0.2),
            ([2, 2], 0.1),
            ([2, 3], 0.002),
        ] {
            let found = before(one, &alleles);
            assert!((found - wanted).abs() < 1e-12, "{one:?} {found}");
        }
    }

    /// The quality is the chance that another genotype is the right one.
    #[test]
    fn genotypes_have_a_quality() {
        let seen = |allele| Seen {
            allele: Some(allele),
            error: 0.1,
            is_reverse: false,
            haplotype: None,
        };
        let alleles = [Allele::new("A", 1.0), Allele::new("C", 1.0)];
        let quality = |right: f64, others: f64| -10.0 * (others / (right + others)).log10();
        let check = |reads: &[Seen], copies, wanted: &[usize], right: f64, others: f64| {
            let (found, own) = genotype(reads, &alleles, 3.0, copies);
            assert_eq!(found, wanted);
            let wanted = quality(right, others);
            assert!((own - wanted).abs() < 1e-9, "{own} {wanted}");
        };
        // One read has a chance of 0.9 from its own allele, 0.1 / 3 from the other one, and the
        // mean of both from two copies.
        let (own, other) = (0.9_f64, 0.1 / 3.0);
        let mean = f64::midpoint(own, other);
        let same = [seen(0); 3];
        check(
            &same,
            2,
            &[0, 0],
            own.powi(3),
            2.0 * mean.powi(3) + other.powi(3),
        );
        check(&same, 1, &[0], own.powi(3), other.powi(3));
        let both = [seen(0), seen(1)];
        check(&both, 2, &[0, 1], 2.0 * mean.powi(2), 2.0 * own * other);
        // The reads of one copy show two alleles only with a good quality.
        let (found, _) = genotype(&both, &alleles, 3.0, 1);
        assert_eq!(found, [0]);
        let many: Vec<Seen> = (0..20).map(|number| seen(number % 2)).collect();
        assert_eq!(genotype(&many, &alleles, 3.0, 1).0, [0, 1]);
        // Reads without one of the alleles show nothing, however many they are.
        let nothing = Seen {
            allele: None,
            ..seen(0)
        };
        let (_, quality) = genotype(&vec![nothing; 2_000], &alleles, 3.0, 2);
        assert!(is_weak(quality), "{quality}");
    }

    /// The bases of a read in place of a region do not have the insertions at its ends.
    #[test]
    fn reads_have_bases_in_a_region() {
        let genome = genome();
        let text = |from: usize, to: usize| String::from_utf8(genome[from..to].to_vec()).unwrap();
        let region = Region::between(1_100, 1_110);
        let of = |changes: &[&str]| between(&read("r", (1_050, 1_200), changes), region);
        assert_eq!(of(&[]), Some((text(100, 110), 30)));
        let at = |place: usize| text(place, place + 1);
        let inserted = |place: usize| {
            let change = format!("{}-{}-{}GG", 1_000 + place, at(place), at(place));
            of(&[&change]).unwrap().0
        };
        assert_eq!(inserted(99), text(100, 110));
        assert_eq!(inserted(100), format!("{}GG{}", at(100), text(101, 110)));
        assert_eq!(inserted(108), format!("{}GG{}", text(100, 109), at(109)));
        assert_eq!(inserted(109), text(100, 110));
        let deleted = format!("1103-{}-{}", text(103, 106), at(103));
        let wanted = text(100, 104) + &text(106, 110);
        assert_eq!(of(&[&deleted]), Some((wanted, 30)));
        // The least quality is the one of the bases in the region.
        let mut low = read("low", (1_050, 1_200), &[]);
        (low.qualities[40], low.qualities[55]) = (5, 12);
        assert_eq!(between(&low, region), Some((text(100, 110), 12)));
        low.qualities.clear();
        assert_eq!(between(&low, region).unwrap().1, 20);
        low.qualities = vec![60; 150];
        assert_eq!(between(&low, region).unwrap().1, 40);
        for (from, to) in [(1_100, 1_200), (1_050, 1_110)] {
            assert_eq!(between(&read("short", (from, to), &[]), region), None);
        }
        // A clipped start has no place in the genome.
        let mut clipped = read("clipped", (1_050, 1_200), &[]);
        clipped.cigar.insert(0, (Op::SoftClip, 4));
        clipped.bases.splice(0..0, *b"TTTT");
        clipped.qualities.splice(0..0, [2; 4]);
        assert_eq!(between(&clipped, region), Some((text(100, 110), 30)));
    }

    #[test]
    fn the_region_has_the_changes_and_the_transcript() {
        assert_eq!(region(&gene(), None), Region::between(600, 1_941));
        let long = Feature::new("t", Region::between(100, 3_000), Strand::Forward);
        assert_eq!(region(&gene(), Some(&long)), Region::between(100, 3_000));
    }
}
