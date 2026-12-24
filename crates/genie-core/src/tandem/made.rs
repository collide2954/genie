//! A made-up gene with its pseudogene, and reads from chromosomes with any copies of them.

use super::blocks::Places;
use super::{Found, Kind};
use crate::alignment::{Alignment, REVERSE, Tags};

/// The place of the first base of the genome.
pub(crate) const START: u64 = 10_000;
/// The bases of the gene, and how far its differences from the pseudogene are apart.
pub(crate) const GENE: usize = 1_500;
pub(crate) const APART: usize = 30;
/// The first difference.
pub(crate) const FIRST: usize = 20;
/// The places in the gene where the pseudogene has three bases less, and two bases more.
const LESS: usize = 700;
const MORE: usize = 1_000;

/// Numbers that look random, but are the same each time.
pub(crate) struct Dice(pub(crate) u64);

impl Dice {
    pub(crate) fn below(&mut self, limit: usize) -> usize {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 33) as usize % limit
    }

    fn bases(&mut self, count: usize) -> Vec<u8> {
        (0..count).map(|_| b"ACGT"[self.below(4)]).collect()
    }
}

/// Another base than the given one.
pub(crate) fn turned(base: u8) -> u8 {
    match base {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

/// The sequences of the blocks.
pub(crate) struct Made {
    pub(crate) genome: Vec<u8>,
    pub(crate) places: Places,
    far: Vec<u8>,
    left: Vec<u8>,
    repeat: Vec<u8>,
    pub(crate) gene: Vec<u8>,
    after: Vec<u8>,
    second_repeat: Vec<u8>,
    spacer: Vec<u8>,
    pub(crate) pseudogene: Vec<u8>,
    right: Vec<u8>,
}

/// A copy of the gene, and whether a spacer stands before it.
pub(crate) type Own<'a> = (&'a [u8], bool);

impl Made {
    pub(crate) fn new() -> Self {
        Self::with_sides(3_000)
    }

    /// The same blocks with far more bases on both sides, so that the depth of a chromosome has
    /// places to come from.
    pub(crate) fn wide() -> Self {
        Self::with_sides(160_000)
    }

    fn with_sides(sides: usize) -> Self {
        let mut dice = Dice(7);
        let far = dice.bases(sides);
        let [left, repeat, gene, after, spacer, right] =
            [600, 400, GENE, 500, 300, 700].map(|count| dice.bases(count));
        let mut pseudogene = gene.clone();
        for place in (FIRST..GENE).step_by(APART) {
            pseudogene[place] = turned(pseudogene[place]);
        }
        // The bases that are gone or new differ from those beside them.
        let base = turned(pseudogene[MORE]);
        pseudogene.splice(MORE..MORE, [base, turned(base)]);
        pseudogene.drain(LESS..LESS + 3);
        let mut second_repeat = repeat.clone();
        second_repeat[200] = turned(second_repeat[200]);
        let blocks = [
            &left,
            &repeat,
            &gene,
            &after,
            &second_repeat,
            &spacer,
            &pseudogene,
            &right,
        ];
        let mut ends = vec![START + far.len() as u64];
        for block in blocks {
            ends.push(ends[ends.len() - 1] + block.len() as u64);
        }
        let genome = [&far[..], &blocks.map(|block| &block[..]).concat(), &far].concat();
        Self {
            places: Places {
                start: ends[0],
                repeat: ends[1],
                gene: ends[2],
                after: ends[3],
                second_repeat: ends[4],
                spacer: ends[5],
                pseudogene: ends[6],
                right: ends[7],
                end: ends[8],
            },
            genome,
            far,
            left,
            repeat,
            gene,
            after,
            second_repeat,
            spacer,
            pseudogene,
            right,
        }
    }

    pub(crate) fn genome(&self) -> (&[u8], u64) {
        (&self.genome, START)
    }

    /// The gene with other bases at some places.
    pub(crate) fn gene_with(&self, places: &[usize]) -> Vec<u8> {
        let mut gene = self.gene.clone();
        for place in places {
            gene[*place] = turned(gene[*place]);
        }
        gene
    }

    /// A place of the gene in the pseudogene.
    pub(crate) fn other(place: usize) -> usize {
        match place {
            0..=LESS => place,
            _ if place <= MORE => place - 3,
            _ => place - 1,
        }
    }

    /// A copy with the pseudogene on the left of a place and the gene on its right.
    pub(crate) fn ends_as_other(&self, place: usize) -> Vec<u8> {
        [&self.pseudogene[..Self::other(place)], &self.gene[place..]].concat()
    }

    /// A copy with the gene on the left of a place and the pseudogene on its right.
    pub(crate) fn starts_as_other(&self, place: usize) -> Vec<u8> {
        [&self.gene[..place], &self.pseudogene[Self::other(place)..]].concat()
    }

    /// A chromosome with some copies, from left to right. The last one stands at the place of the
    /// pseudogene.
    pub(crate) fn chromosome(&self, copies: &[Own]) -> Vec<u8> {
        let mut bases = [&self.far[..], &self.left].concat();
        for (at, (copy, is_spaced)) in copies.iter().enumerate() {
            bases.extend(if at == 0 {
                &self.repeat
            } else {
                &self.second_repeat
            });
            if *is_spaced {
                bases.extend(&self.spacer);
            }
            bases.extend(*copy);
            if at + 1 < copies.len() {
                bases.extend(&self.after);
            }
        }
        [&bases[..], &self.right, &self.far].concat()
    }

    /// A chromosome with some copies of the gene, and the pseudogene.
    pub(crate) fn usual(&self, copies: &[Own]) -> Vec<u8> {
        self.chromosome(&[copies, &[(&self.pseudogene, true)]].concat())
    }
}

/// Reads of about 3,000 bases from some chromosomes, on both strands. One base in `errors` is wrong,
/// missing or extra, or none for 0.
pub(crate) fn reads(chromosomes: &[&[u8]], depth: usize, errors: usize) -> Vec<Alignment> {
    const LENGTH: usize = 3_000;
    let mut dice = Dice(11);
    let mut found = Vec::new();
    for (number, chromosome) in chromosomes.iter().enumerate() {
        let count = depth * (chromosome.len() - LENGTH) / LENGTH;
        for read in 0..count {
            // The starts are at about the same distance.
            let step = chromosome.len() - LENGTH;
            let start = (read * step + dice.below(step)) / count;
            let mut bases = Vec::new();
            for base in &chromosome[start..start + LENGTH] {
                match if errors == 0 {
                    3
                } else {
                    dice.below(3 * errors)
                } {
                    0 => bases.push(turned(*base)),
                    1 => {}
                    2 => bases.extend([*base, *base]),
                    _ => bases.push(*base),
                }
            }
            found.push(read_of(&format!("r{number}.{read}"), bases, read % 2 == 1));
        }
    }
    found
}

pub(crate) fn read_of(name: &str, bases: Vec<u8>, is_reverse: bool) -> Alignment {
    Alignment {
        name: name.to_owned(),
        start: START,
        flags: if is_reverse { REVERSE } else { 0 },
        mapq: 60,
        cigar: Vec::new(),
        qualities: vec![30; bases.len()],
        bases,
        mate: None,
        tags: Tags::default(),
    }
}

/// A kind as text: `-` for a spacer, the number of marks of the gene (`g`) and of the pseudogene
/// (`p`) from left to right, and `|` at the place of the pseudogene.
pub(crate) fn text(kind: &Kind) -> String {
    let runs = kind.marks.chunk_by(|one, two| one.is_other == two.is_other);
    let runs = runs.map(|run| format!("{}{}", if run[0].is_other { 'p' } else { 'g' }, run.len()));
    format!(
        "{}{}{}",
        if kind.is_spaced { "-" } else { "" },
        runs.collect::<String>(),
        if kind.is_last { "|" } else { "" }
    )
}

/// The best pair as text.
pub(crate) fn best(found: &Found) -> String {
    let sides = found.pairs[0].0.each_ref().map(|row| {
        let kinds = row.iter().map(|kind| text(&found.kinds[*kind]));
        kinds.collect::<Vec<String>>().join(" ")
    });
    let mut sides = sides.to_vec();
    sides.sort();
    sides.join(" / ")
}
