//! The names of the copies of `CYP2D6` from short reads. Such a read is too short to show which
//! copies stand on one chromosome, and it can come from the pseudogene `CYP2D7` too. So the depth
//! tells the number of copies, and all fragments together tell the alleles that explain them.

mod counts;
mod fit;
mod rows;
mod sights;

use std::collections::BTreeMap;

use counts::{Depth, Hybrid, Structure};
use fit::Model;
use rows::Part;
use sights::{Columns, Sights};

use super::{DELETION, OF_GENE, OF_PSEUDOGENE, UNNAMED, joined, number, structure};
use crate::alignment::Alignment;
use crate::calling::{Gap, Reference};
use crate::shown::altering;
use crate::star::{Change, Extra, Fit, Gene, Seen, Side, Stray};
use crate::tandem::{Kind, Mark, Places};
use crate::{Feature, Region};

/// The least chance of names without a doubt, and of names that count.
const LEAST_CHANCE: f64 = 0.99;
const RARE_CHANCE: f64 = 0.001;
/// How much the scores of the alleles say too much, because the errors of reads are not
/// independent.
const SPREAD: f64 = 2.0;
/// The worst score next to the best one of alleles that count.
const WORSE: f64 = 14.0;
/// Names with chances that differ less than this many times fit equally well.
const EQUAL: f64 = 1.5;
/// The least quality of a base of an unknown change, the fewest reads with it, and their least part
/// of the depth of a chromosome.
const LEAST_QUALITY: u8 = 20;
const FEWEST: u32 = 4;
const LEAST_PART: f64 = 0.3;
/// A converted copy has the bases of the pseudogene at this many places of the last exon or more.
const CONVERTED: usize = 5;

/// A copy of the gene on a chromosome.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Copy {
    /// For example `*1`, `[*2 + p.Gly42Arg]` or `*68`.
    pub name: String,
    /// The function in the words of the source of the names.
    pub function: Option<String>,
    /// The changes of the copy, as places in the changes of the gene.
    pub changes: Vec<usize>,
}

/// The names of the two chromosomes.
#[derive(Debug, Clone, PartialEq)]
pub struct Named {
    /// For example `*1/*36+*10`. The names of one chromosome go in the direction of the gene.
    pub text: String,
    pub chance: f64,
    /// The copies of each chromosome in the order of the text. A chromosome without the gene has
    /// none.
    pub sides: [Vec<Copy>; 2],
}

/// The names of the copies of a sample.
#[derive(Debug, Clone, PartialEq)]
pub struct Diplotype {
    /// All names that fit, the best first.
    pub names: Vec<Named>,
    /// The number of copies of the gene and of its hybrids that explains the reads best, and its
    /// chance.
    pub copies: (usize, f64),
}

/// The columns that tell the gene from the pseudogene, and whether many people have the base of the
/// other gene in a column.
fn telling(columns: &Columns, exons: &[Region; 9]) -> (Vec<usize>, Vec<bool>) {
    let [ninth, .., first] = exons;
    let transcript = ninth.hull(*first);
    let is_common = |column: &sights::Column| {
        let place = column.region.start().checked_sub(transcript.start());
        place.is_some_and(|place| OF_GENE.contains(&place) || OF_PSEUDOGENE.contains(&place))
    };
    let is_common: Vec<bool> = columns.all.iter().map(is_common).collect();
    let telling = columns.all.iter().enumerate().filter(|(place, column)| {
        let start = column.region.start();
        column.region.len() == 1
            && column.other != 0
            && !is_common[*place]
            && start >= ninth.end()
            && transcript.contains(start)
    });
    (telling.map(|(place, _)| place).collect(), is_common)
}

/// The changes of the coding bases that the reads of the gene show and no allele has.
fn unknown(
    gene: &Gene,
    reads: &[&Alignment],
    depth: f64,
    transcript: &Feature,
    genome: &Reference<'_>,
    places: &Places,
) -> Vec<Change> {
    let Some(coding) = transcript.coding() else {
        return Vec::new();
    };
    let exons = transcript.blocks().iter();
    let exons: Vec<Region> = exons
        .filter_map(|exon| exon.intersection(coding))
        .map(|exon| Region::between(exon.start() - 2, exon.end() + 2))
        .collect();
    let is_coding = |place: u64| exons.iter().any(|exon| exon.contains(place));
    let mut counts: BTreeMap<(u64, u64, Vec<u8>), u32> = BTreeMap::new();
    let block = Region::between(places.gene, places.after);
    for read in reads.iter().filter(|read| sights::is_useful(read)) {
        if read.span().intersection(block).is_none() {
            continue;
        }
        let (mut at, mut index) = (read.start, 0_usize);
        for &(op, length) in &read.cigar {
            let size = u64::from(length);
            let is_gap = op.consumes_read() != op.consumes_reference();
            if op.consumes_read() && op.consumes_reference() {
                for step in 0..size {
                    let (place, index) = (at + step, index + step as usize);
                    let base = read.bases[index].to_ascii_uppercase();
                    let is_good = read
                        .qualities
                        .get(index)
                        .is_some_and(|one| *one >= LEAST_QUALITY);
                    if is_good && is_coding(place) && genome.base(place) != Some(base) {
                        *counts.entry((place, 1, vec![base])).or_default() += 1;
                    }
                }
            } else if is_gap && is_coding(at) && op != crate::alignment::Op::SoftClip {
                let inserted = if op.consumes_read() {
                    read.bases[index..index + length as usize].to_ascii_uppercase()
                } else {
                    Vec::new()
                };
                let deleted = if op.consumes_reference() { size } else { 0 };
                let gap = genome.leftmost(Gap {
                    at,
                    deleted,
                    inserted,
                });
                *counts
                    .entry((gap.at, gap.deleted, gap.inserted))
                    .or_default() += 1;
            }
            at += if op.consumes_reference() { size } else { 0 };
            index += if op.consumes_read() {
                length as usize
            } else {
                0
            };
        }
    }
    let least = FEWEST.max((depth * LEAST_PART) as u32);
    let found = counts.into_iter().filter(|(_, count)| *count >= least);
    found
        .filter_map(|((at, deleted, inserted), _)| {
            let region = Region::between(at, at + deleted);
            let new = String::from_utf8(inserted).ok()?;
            Change::of(genome.bases, genome.start, region, &new)
        })
        .filter(|change| !gene.changes.contains(change))
        .collect()
}

/// The names that a hybrid can have.
fn hybrid_names(hybrid: Hybrid, columns: &Columns, exons: &[Region; 9]) -> Vec<&'static str> {
    let marks = columns
        .all
        .iter()
        .filter(|column| column.region.len() == 1 && column.other != 0);
    let marks = marks.map(|column| Mark {
        position: column.region.start(),
        is_other: (column.region.start() >= hybrid.at) != hybrid.is_gene_last,
    });
    let kind = Kind {
        is_spaced: hybrid.is_gene_last,
        is_last: !hybrid.is_gene_last,
        marks: marks.collect(),
        reads: Vec::new(),
    };
    match structure(&kind, exons) {
        Some(super::Identity::Hybrid(names)) => names.to_vec(),
        _ => vec![UNNAMED],
    }
}

/// What the naming of all structures shares.
struct Naming<'a> {
    gene: &'a Gene,
    columns: &'a Columns,
    exons: &'a [Region; 9],
    /// The names of the changes after those of the gene.
    strays: Vec<Stray>,
}

impl Naming<'_> {
    /// A whole copy with an allele and its changes.
    fn copy(&self, allele: usize, changes: &[usize]) -> Copy {
        let gene = self.gene;
        let known = gene.changes.len();
        let is_extra = |change: &&usize| **change >= known || !gene.can_have(allele, **change);
        let extras = changes.iter().filter(is_extra);
        let extras = extras.filter(|change| !gene.silent.contains(change));
        let extras = extras.map(|change| match change.checked_sub(known) {
            Some(stray) => (Extra::Stray(stray), Side::First),
            None => (Extra::Change(*change), Side::First),
        });
        let fit = Fit {
            alleles: vec![allele],
            extras: extras.collect(),
            assumed: Vec::new(),
        };
        Copy {
            name: fit.copy_text(gene, &self.strays, 0),
            function: fit.function(gene, 0).map(str::to_owned),
            changes: changes.to_vec(),
        }
    }

    /// The changes of a copy that are bases of the pseudogene in the last exon. There are none for a
    /// copy that is not a converted one.
    fn converted(&self, changes: &[usize]) -> Vec<usize> {
        let is_converted = |change: &&usize| {
            let place = self.columns.changes[**change];
            place.is_some_and(|(column, text)| {
                let column = &self.columns.all[column];
                text == column.other && self.exons[0].contains(column.region.start())
            })
        };
        let converted: Vec<usize> = changes.iter().filter(is_converted).copied().collect();
        if converted.len() < CONVERTED {
            Vec::new()
        } else {
            converted
        }
    }

    /// Whether a copy has the changes of the protein of another one, outside of the bases that it
    /// has from the pseudogene.
    fn is_like(
        &self,
        structure: &Structure,
        changes: &[Vec<usize>],
        one: usize,
        two: usize,
    ) -> bool {
        let hybrid = one.checked_sub(structure.genes);
        let hybrid = hybrid.map(|hybrid| structure.hybrids[hybrid]);
        let gone = if hybrid.is_none() {
            self.converted(&changes[one])
        } else {
            Vec::new()
        };
        let kept = |copy: usize| {
            let own = changes[copy].iter().filter(|change| {
                let is_own = hybrid.is_none_or(|hybrid| {
                    self.columns.changes[**change].is_some_and(|(column, _)| {
                        let start = self.columns.all[column].region.start();
                        (start >= hybrid.at) == hybrid.is_gene_last
                    })
                });
                let is_known = **change < self.gene.changes.len();
                is_own && is_known && !gone.contains(change) && !self.gene.silent.contains(change)
            });
            own.collect::<Vec<_>>()
        };
        kept(one) == kept(two)
    }

    /// The names of a structure, each with its chance, and its place among the names that are just
    /// as good.
    fn names(&self, structure: &Structure, model: &Model<'_>) -> Vec<(Named, u64)> {
        let mut ways: Vec<(fit::Way, f64)> = if structure.genes == 0 {
            let changes = vec![Vec::new(); structure.hybrids.len()];
            vec![(
                fit::Way {
                    alleles: Vec::new(),
                    changes,
                    score: 0.0,
                },
                0.0,
            )]
        } else {
            let fits = model.fits().into_iter();
            fits.map(|way| (way.score, way))
                .map(|(score, way)| (way, score))
                .collect()
        };
        counts::chances(&mut ways, WORSE, SPREAD);
        let hybrids = structure.hybrids.iter();
        let hybrids: Vec<Vec<&str>> = hybrids
            .map(|hybrid| hybrid_names(*hybrid, self.columns, self.exons))
            .collect();
        let mut found = Vec::new();
        for (way, chance) in ways {
            let (own, other) = way.changes.split_at(structure.genes);
            let alleles = way.alleles.iter().zip(own);
            let kinds = own.iter().map(|changes| {
                if self.converted(changes).is_empty() {
                    Part::Usual
                } else {
                    Part::Converted
                }
            });
            let mut parts: Vec<Part> = kinds.collect();
            parts.extend(structure.hybrids.iter().map(|one| Part::Hybrid {
                is_gene_last: one.is_gene_last,
            }));
            let mut copies: Vec<Copy> = alleles
                .map(|(allele, changes)| self.copy(*allele, changes))
                .collect();
            copies.extend(hybrids.iter().zip(other).map(|(names, changes)| Copy {
                name: names[0].to_owned(),
                function: self.gene.function(names[0]).map(str::to_owned),
                changes: changes.clone(),
            }));
            let first = |copy: &Copy| copies.iter().position(|one| one.name == copy.name);
            let numbers = copies.iter().map(|copy| first(copy).unwrap_or_default());
            let own: Vec<rows::Own> = parts.iter().copied().zip(numbers).collect();
            let is_like = |one, two| self.is_like(structure, &way.changes, one, two);
            for (sides, part) in rows::rows(&own, &is_like) {
                let named = Self::named(&sides, &parts, &copies, chance * part);
                let order = copies
                    .iter()
                    .map(|copy| u64::from(number(&copy.name)))
                    .sum();
                found.push((named, order));
            }
        }
        found
    }

    fn named(sides: &[Vec<usize>; 2], parts: &[Part], copies: &[Copy], chance: f64) -> Named {
        let mut sides = sides.each_ref().map(|side| {
            let mut own: Vec<usize> = side.clone();
            own.sort_by_key(|copy| {
                let name = &copies[*copy].name;
                let is_usual = parts[*copy] == Part::Usual;
                (is_usual, number(name), name.clone())
            });
            let own: Vec<Copy> = own.into_iter().map(|copy| copies[copy].clone()).collect();
            let names: Vec<String> = own.iter().map(|copy| copy.name.clone()).collect();
            let last = names.last().map_or(DELETION, |name| name);
            let text = if names.is_empty() {
                DELETION.to_owned()
            } else {
                joined(&names)
            };
            ((number(last), names.len(), text), own)
        });
        sides.sort_by(|one, two| one.0.cmp(&two.0));
        Named {
            text: format!("{}/{}", sides[0].0.2, sides[1].0.2),
            chance,
            sides: sides.map(|(_, copies)| copies),
        }
    }
}

impl Diplotype {
    /// The names of the copies in some reads. `bases` are the bases of the genome from `start`, with
    /// all of the places. The reads of both sides of the genes give the depth of a chromosome.
    /// Nothing for too few reads.
    pub fn new(
        gene: &Gene,
        reads: &[&Alignment],
        transcript: &Feature,
        (bases, start): (&[u8], u64),
        places: &Places,
    ) -> Option<Self> {
        let exons: &[Region; 9] = transcript.blocks().try_into().ok()?;
        let genome = Reference { bases, start };
        let depth = Depth::new(reads, places)?;
        let mut changes = gene.changes.clone();
        let mut names = Vec::new();
        for change in unknown(gene, reads, depth.chromosome, transcript, &genome, places) {
            if let Some(name) = altering(transcript, &change, &genome) {
                changes.push(change);
                names.push(name);
            }
        }
        let columns = Columns::new(&changes, &genome, places)?;
        let sights = Sights::new(reads, &columns, places);
        let (telling, is_common) = telling(&columns, exons);
        let structures = counts::structures(&sights, &columns, &telling, &depth);
        let model = |structure| Model {
            gene,
            columns: &columns,
            sights: &sights,
            telling: &telling,
            is_common: &is_common,
            structure,
        };
        let naming = Naming {
            gene,
            columns: &columns,
            exons,
            strays: names
                .into_iter()
                .map(|name| Stray {
                    name,
                    seen: Seen::new(1, 1),
                })
                .collect(),
        };
        let mut found: BTreeMap<String, (Named, u64)> = BTreeMap::new();
        for (structure, part) in &structures {
            let names = naming.names(structure, &model(structure));
            let all: f64 = names.iter().map(|(named, _)| named.chance).sum();
            for (mut named, order) in names {
                named.chance *= part / all;
                found
                    .entry(named.text.clone())
                    .and_modify(|(known, _)| known.chance += named.chance)
                    .or_insert((named, order));
            }
        }
        let mut found: Vec<(Named, u64)> = found.into_values().collect();
        found.retain(|(named, _)| named.chance > RARE_CHANCE);
        // The numbers of the alleles follow the time when people found them, so the common alleles
        // have the small ones. They give the order of names that fit equally well.
        found.sort_by(|one, two| two.0.chance.total_cmp(&one.0.chance));
        let mut first = 0;
        while first < found.len() {
            let least = found[first].0.chance / EQUAL;
            let equal = found[first..]
                .iter()
                .take_while(|(named, _)| named.chance > least);
            let end = first + equal.count();
            found[first..end].sort_by_key(|(_, order)| *order);
            first = end;
        }
        let (best, chance) = structures.first()?;
        Some(Self {
            names: found.into_iter().map(|(named, _)| named).collect(),
            copies: (best.genes + best.hybrids.len(), *chance),
        })
    }

    /// True when only one name explains the reads.
    pub fn is_settled(&self) -> bool {
        let best = self.names.first();
        best.is_some_and(|best| best.chance >= LEAST_CHANCE && !best.text.contains(UNNAMED))
    }
}

#[cfg(test)]
mod tests {
    use super::counts::{Hybrid, Structure};
    use super::sights::Columns;
    use super::{Diplotype, Named, Naming, hybrid_names};
    use crate::alignment::{Alignment, DUPLICATE, Op};
    use crate::calling::Reference;
    use crate::star::{Allele, Change, Definition, Gene};
    use crate::tandem::Places;
    use crate::tandem::made::{self, APART, FIRST, GENE, Made, START};
    use crate::{Feature, Region, Strand};

    /// The bases of a read, and the bases from the start of one read of a fragment to the start of
    /// the other one.
    const READ: usize = 150;
    const FRAGMENT: usize = 400;
    /// The depth of one chromosome in the reads of a sample.
    const DEPTH: usize = 12;
    /// The exons of the made-up gene, from left to right. The ninth one holds five places where the
    /// pseudogene differs, as the ninth exon of `CYP2D6` does.
    const EXONS: [(u64, u64); 9] = [
        (50, 200),
        (250, 320),
        (400, 470),
        (550, 620),
        (700, 770),
        (850, 920),
        (1000, 1070),
        (1150, 1220),
        (1300, 1420),
    ];

    /// The transcript of the made-up gene.
    fn transcript(places: &Places) -> Feature {
        let at = |place: u64| places.gene + place;
        let blocks = EXONS.map(|(start, end)| Region::between(at(start), at(end)));
        let whole = blocks[0].hull(blocks[8]);
        Feature::new("tx", whole, Strand::Forward)
            .with_blocks(blocks.to_vec())
            .with_coding(Some(Region::between(at(80), at(1_398))))
    }

    /// The places in the gene where the pseudogene has another base, inside a region.
    fn marks(region: (u64, u64)) -> Vec<usize> {
        let places = (FIRST..GENE).step_by(APART);
        places
            .filter(|place| (region.0..region.1).contains(&(*place as u64)))
            .collect()
    }

    /// A gene on the made-up genome. Each allele gives the places in the gene where it differs from
    /// the genome, and `made.gene_with` turns the base at such a place.
    fn gene(made: &Made, alleles: &[(&str, &[usize])]) -> Gene {
        let mut places: Vec<usize> = alleles
            .iter()
            .flat_map(|(_, places)| *places)
            .copied()
            .collect();
        places.sort_unstable();
        places.dedup();
        let changes = places.iter().map(|place| Change {
            position: made.places.gene + *place as u64,
            reference: (made.gene[*place] as char).to_string(),
            alternate: (made::turned(made.gene[*place]) as char).to_string(),
        });
        let alleles = alleles.iter().map(|(name, own)| Allele {
            name: (*name).to_owned(),
            function: format!("function of {name}"),
            definition: Definition::Changes {
                has: own
                    .iter()
                    .map(|place| places.iter().position(|known| known == place).unwrap())
                    .collect(),
                may: Vec::new(),
            },
        });
        Gene {
            symbol: "GENE".to_owned(),
            contig: "chr1".to_owned(),
            changes: changes.collect(),
            silent: Vec::new(),
            alleles: alleles.collect(),
        }
    }

    /// A read of some bases of the genome at a place.
    fn read(name: &str, bases: &[u8], at: u64, is_reverse: bool) -> Alignment {
        let mut read = made::read_of(name, bases.to_vec(), is_reverse);
        read.start = at;
        read.cigar = vec![(Op::Match, bases.len() as u32)];
        read
    }

    /// Fragments of two reads each from the bases of a copy, at the depth of one chromosome.
    fn fragments(name: &str, bases: &[u8], at: u64, depth: usize) -> Vec<Alignment> {
        gapped(name, bases, at, depth, None)
    }

    /// The same, for a copy that lost some bases at a place of the gene. The reads over that place
    /// have the gap in their alignment, as the reads of an aligner do.
    fn gapped(
        name: &str,
        bases: &[u8],
        at: u64,
        depth: usize,
        gap: Option<(usize, usize)>,
    ) -> Vec<Alignment> {
        let count = bases.len() * depth / (2 * READ);
        let mut found = Vec::new();
        for fragment in 0..count {
            let start = fragment * (bases.len() - FRAGMENT) / count;
            for (place, is_reverse) in [(start, false), (start + FRAGMENT - READ, true)] {
                let own = &bases[place..place + READ];
                let name = format!("{name}.{fragment}");
                let mut read = read(&name, own, at + place as u64, is_reverse);
                match gap {
                    Some((hole, gone)) if place > hole => read.start += gone as u64,
                    Some((hole, gone)) if place + READ > hole => {
                        let left = (hole - place) as u32;
                        let right = READ as u32 - left;
                        read.cigar = vec![
                            (Op::Match, left),
                            (Op::Deletion, gone as u32),
                            (Op::Match, right),
                        ];
                    }
                    _ => {}
                }
                found.push(read);
            }
        }
        found
    }

    /// Reads that cover a region at a depth, each of `length` bases.
    fn covered(
        name: &str,
        made: &Made,
        region: Region,
        length: u64,
        depth: usize,
    ) -> Vec<Alignment> {
        let starts = (region.start()..region.end()).step_by(length as usize);
        let mut found = Vec::new();
        for (number, start) in starts.enumerate() {
            let end = (start + length).min(region.end());
            let bases = &made.genome[(start - START) as usize..(end - START) as usize];
            for copy in 0..depth {
                found.push(read(
                    &format!("{name}.{number}.{copy}"),
                    bases,
                    start,
                    copy % 2 == 1,
                ));
            }
        }
        found
    }

    /// The reads of a sample, as an aligner puts them. Each copy of the gene gives fragments at the
    /// place of the gene, and each copy that stands at the place of the pseudogene gives them there.
    /// Reads on both sides give the depth of the chromosomes, and reads between the copies tell how
    /// many of them a chromosome has.
    fn sample(made: &Made, copies: &[(Vec<u8>, bool)]) -> Vec<Alignment> {
        let places = &made.places;
        let mut found = Vec::new();
        for (number, (bases, is_other)) in copies.iter().enumerate() {
            let at = if *is_other {
                places.pseudogene
            } else {
                places.gene
            };
            let depth = (DEPTH as f64 * super::counts::GENE_DEPTH).round() as usize;
            found.extend(fragments(&format!("c{number}"), bases, at, depth));
        }
        let sides = [
            Region::between(places.start - 120_000, places.start),
            Region::between(places.end, places.end + 150_000),
        ];
        for (number, side) in sides.into_iter().enumerate() {
            found.extend(covered(
                &format!("s{number}"),
                made,
                side,
                10_000,
                2 * DEPTH,
            ));
        }
        let after = Region::between(places.after, places.second_repeat);
        let between = (copies.len() - 2) * DEPTH;
        found.extend(covered("a", made, after, after.len(), between));
        found
    }

    /// The names of a sample with some copies, the best one first.
    fn names(made: &Made, gene: &Gene, copies: &[(Vec<u8>, bool)]) -> Vec<String> {
        let found = diplotype(made, gene, copies).expect("the reads give names");
        let names = found.names.iter();
        names
            .map(|named| format!("{} {:.2}", named.text, named.chance))
            .collect()
    }

    fn diplotype(made: &Made, gene: &Gene, copies: &[(Vec<u8>, bool)]) -> Option<Diplotype> {
        let reads = sample(made, copies);
        let reads: Vec<&Alignment> = reads.iter().collect();
        Diplotype::new(
            gene,
            &reads,
            &transcript(&made.places),
            made.genome(),
            &made.places,
        )
    }

    /// The copies of a sample with the usual two pseudogenes.
    fn copies(own: &[Vec<u8>], made: &Made) -> Vec<(Vec<u8>, bool)> {
        let own = own.iter().map(|bases| (bases.clone(), false));
        let others = std::iter::repeat_n((made.pseudogene.clone(), true), 2);
        own.chain(others).collect()
    }

    /// A gene with four alleles: `*36` is `*10` with the ninth exon of the pseudogene.
    fn usual(made: &Made) -> Gene {
        let converted: Vec<usize> = [&marks(EXONS[0])[..], &[865]].concat();
        gene(
            made,
            &[
                ("*1", &[]),
                ("*2", &[1_350]),
                ("*4", &[865, 1_180]),
                ("*10", &[865]),
                ("*36", &converted),
            ],
        )
    }

    #[test]
    fn names_the_alleles_of_two_copies() {
        let made = Made::wide();
        let gene = usual(&made);
        let two = [made.gene.clone(), made.gene_with(&[1_350])];
        assert_eq!(names(&made, &gene, &copies(&two, &made))[0], "*1/*2 1.00");
        let both = [made.gene_with(&[865, 1_180]), made.gene_with(&[865, 1_180])];
        assert_eq!(names(&made, &gene, &copies(&both, &made))[0], "*4/*4 0.97");
    }

    #[test]
    fn finds_a_deleted_copy() {
        let made = Made::wide();
        let gene = usual(&made);
        let one = [made.gene_with(&[1_350])];
        assert_eq!(names(&made, &gene, &copies(&one, &made))[0], "*2/*5 1.00");
    }

    #[test]
    fn finds_a_third_copy() {
        let made = Made::wide();
        let gene = usual(&made);
        let three = [
            made.gene.clone(),
            made.gene.clone(),
            made.gene_with(&[1_350]),
        ];
        let found = diplotype(&made, &gene, &copies(&three, &made)).expect("names");
        assert_eq!(found.copies.0, 3);
        assert_eq!(found.names[0].text, "*1x2/*2");
    }

    #[test]
    fn three_different_copies_have_a_name_for_each_one_that_stands_alone() {
        let made = Made::wide();
        let gene = usual(&made);
        let three = [
            made.gene.clone(),
            made.gene_with(&[1_350]),
            made.gene_with(&[865, 1_180]),
        ];
        let found = diplotype(&made, &gene, &copies(&three, &made)).expect("names");
        let names = found.names.iter().filter(|named| named.chance > 0.1);
        let mut names: Vec<&str> = names.map(|named| &*named.text).collect();
        names.sort_unstable();
        assert_eq!(names, ["*1+*2/*4", "*1/*2+*4", "*2/*1+*4"]);
    }

    /// The exons of the made-up gene without a genome.
    fn exons() -> [Region; 9] {
        EXONS.map(|(start, end)| Region::between(start, end))
    }

    #[test]
    fn a_hybrid_has_its_name_from_the_bases_of_the_pseudogene() {
        // The two genes differ at 300 and at 600. A change at 350 belongs to some alleles, and one
        // gene lacks a base at 361.
        let columns = Columns::made(
            &[
                (300, &["A", "C"], 1),
                (350, &["A", "C"], 0),
                (360, &["AC", "A"], 1),
                (600, &["A", "C"], 1),
            ],
            &[],
        );
        let hybrid = Hybrid {
            at: 600,
            is_gene_last: true,
        };
        assert_eq!(hybrid_names(hybrid, &columns, &exons()), ["*61", "*63"]);
    }

    #[test]
    fn only_the_known_changes_of_the_protein_make_two_copies_different() {
        // The first five columns have marks of the pseudogene in the ninth exon. The sixth one has
        // another change there, and the seventh one has a mark outside of it.
        let texts: &[&str] = &["A", "C", "G"];
        let mut columns: Vec<(u64, &[&str], usize)> =
            (0..5).map(|place| (60 + 20 * place, texts, 1)).collect();
        columns.extend([(170, texts, 2), (300, texts, 1)]);
        let places: Vec<Option<(usize, usize)>> = (0..7).map(|column| Some((column, 1))).collect();
        let columns = Columns::made(&columns, &[&places[..], &[Some((5, 1))]].concat());
        let change = Change {
            position: 60,
            reference: "A".to_owned(),
            alternate: "C".to_owned(),
        };
        let gene = Gene {
            symbol: "GENE".to_owned(),
            contig: "chr1".to_owned(),
            changes: vec![change; 7],
            silent: vec![4],
            alleles: Vec::new(),
        };
        let naming = Naming {
            gene: &gene,
            columns: &columns,
            exons: &exons(),
            strays: Vec::new(),
        };
        let none: [usize; 0] = [];
        assert_eq!(naming.converted(&[0, 1, 2, 3, 5, 6]), none);
        assert_eq!(naming.converted(&[0, 1, 2, 3, 4, 5, 6]), [0, 1, 2, 3, 4]);

        let structure = Structure {
            genes: 2,
            pseudogenes: 2,
            hybrids: Vec::new(),
        };
        let is_like = |one: &[usize], two: &[usize]| {
            naming.is_like(&structure, &[one.to_vec(), two.to_vec()], 0, 1)
        };
        assert!(!is_like(&[5, 6], &[6]));
        // The fifth change is silent, and no allele has the eighth one.
        assert!(is_like(&[4, 6], &[6]));
        assert!(is_like(&[6, 7], &[6]));
        // A converted copy has the marks from the pseudogene.
        assert!(is_like(&[0, 1, 2, 3, 4, 6], &[6]));
    }

    #[test]
    fn finds_a_tandem_of_a_converted_copy() {
        let made = Made::wide();
        let gene = usual(&made);
        let converted = made.gene_with(&[&marks(EXONS[0])[..], &[865]].concat());
        let three = [converted, made.gene_with(&[865]), made.gene_with(&[1_350])];
        assert_eq!(
            names(&made, &gene, &copies(&three, &made))[0],
            "*2/*36+*10 0.99"
        );
    }

    #[test]
    fn finds_a_hybrid_that_starts_as_the_gene() {
        let made = Made::wide();
        let gene = usual(&made);
        // The copy has the bases of the pseudogene up to the first intron.
        let hybrid = made.gene_with(&marks((0, 1_270)));
        let three = [
            hybrid,
            made.gene_with(&[865, 1_180]),
            made.gene_with(&[1_350]),
        ];
        let found = names(&made, &gene, &copies(&three, &made));
        // The hybrid stands beside the copy that has its changes. Without it, the two whole copies
        // explain the reads too, but then the depth has one copy too many.
        assert_eq!(found[0], "*2/*68+*4 0.86");
        assert_eq!(found[1], "*2/*4 0.12");
    }

    /// A place in the last exon where a change alters the protein and no allele has one.
    const STRAY: usize = 1_302;

    #[test]
    fn names_a_change_that_no_allele_has() {
        let made = Made::wide();
        let gene = usual(&made);
        let two = [made.gene.clone(), made.gene_with(&[1_350, STRAY])];
        let found = names(&made, &gene, &copies(&two, &made));
        assert_eq!(found[0], "*1/[*2 + p.Asn205His] 1.00");
    }

    #[test]
    fn leaves_out_a_change_of_too_few_reads() {
        let made = Made::wide();
        let gene = usual(&made);
        let two = [made.gene.clone(), made.gene_with(&[1_350])];
        let mut reads = sample(&made, &copies(&two, &made));
        // Three reads of one place are too few for the depth of this sample.
        let changed: Vec<usize> = reads
            .iter()
            .enumerate()
            .filter(|(_, read)| read.span().contains(made.places.gene + STRAY as u64))
            .map(|(place, _)| place)
            .take(3)
            .collect();
        for place in changed {
            let read = &mut reads[place];
            let at = (made.places.gene + STRAY as u64 - read.start) as usize;
            read.bases[at] = made::turned(read.bases[at]);
        }
        let reads: Vec<&Alignment> = reads.iter().collect();
        let found = Diplotype::new(
            &gene,
            &reads,
            &transcript(&made.places),
            made.genome(),
            &made.places,
        );
        let found = found.expect("the reads give names");
        assert_eq!(found.names[0].text, "*1/*2");
    }

    #[test]
    fn leaves_out_the_reads_that_do_not_count() {
        let made = Made::wide();
        let gene = usual(&made);
        let two = [made.gene.clone(), made.gene_with(&[1_350])];
        let mut reads = sample(&made, &copies(&two, &made));
        // Copies of one fragment with another allele say nothing.
        let own: Vec<Alignment> =
            fragments("d", &made.gene_with(&[865, 1_180]), made.places.gene, 40);
        reads.extend(own.into_iter().map(|mut read| {
            read.flags |= DUPLICATE;
            read
        }));
        let reads: Vec<&Alignment> = reads.iter().collect();
        let found = Diplotype::new(
            &gene,
            &reads,
            &transcript(&made.places),
            made.genome(),
            &made.places,
        );
        assert_eq!(found.expect("names").names[0].text, "*1/*2");
    }

    #[test]
    fn names_an_allele_that_a_deletion_defines() {
        let made = Made::wide();
        let mut gene = usual(&made);
        // `*3` has three bases less, as `CYP2D6*3` does.
        let at = made.places.gene + 1_000;
        let text = |region: Region| {
            String::from_utf8(
                made.genome[(region.start() - START) as usize..(region.end() - START) as usize]
                    .to_vec(),
            )
            .unwrap()
        };
        gene.changes.push(Change {
            position: 1_000 - 1 + made.places.gene,
            reference: text(Region::between(at - 1, at + 3)),
            alternate: text(Region::between(at - 1, at)),
        });
        gene.alleles.push(Allele {
            name: "*3".to_owned(),
            function: "function of *3".to_owned(),
            definition: Definition::Changes {
                has: vec![gene.changes.len() - 1],
                may: Vec::new(),
            },
        });
        let mut short = made.gene.clone();
        short.drain(1_000..1_003);
        // The reads of the shorter copy take the place of the reads of a whole one.
        let two = [made.gene_with(&[1_350]), made.gene.clone()];
        let mut reads = sample(&made, &copies(&two, &made));
        reads.retain(|read| !read.name.starts_with("c1."));
        let depth = (DEPTH as f64 * super::counts::GENE_DEPTH).round() as usize;
        reads.extend(gapped(
            "c1",
            &short,
            made.places.gene,
            depth,
            Some((1_000, 3)),
        ));
        let reads: Vec<&Alignment> = reads.iter().collect();
        let found = Diplotype::new(
            &gene,
            &reads,
            &transcript(&made.places),
            made.genome(),
            &made.places,
        );
        assert_eq!(found.expect("names").names[0].text, "*2/*3");
    }

    #[test]
    fn counts_the_copies_that_have_a_change() {
        let made = Made::wide();
        let gene = usual(&made);
        // The change of `*2` stands on two of the three copies, so the single copy is the `*1`.
        let two = made.gene_with(&[1_350]);
        let three = [two.clone(), two, made.gene.clone()];
        assert_eq!(
            names(&made, &gene, &copies(&three, &made))[0],
            "*1/*2x2 0.91"
        );
    }

    #[test]
    fn gives_a_pseudogene_its_own_change() {
        let made = Made::wide();
        let gene = usual(&made);
        // One pseudogene has the base of the gene where `*2` differs.
        let mut other = made.pseudogene.clone();
        let place = Made::other(1_350);
        other[place] = made.gene[1_350];
        let two = [made.gene.clone(), made.gene.clone()];
        let own = two.iter().map(|bases| (bases.clone(), false));
        let others = [(other, true), (made.pseudogene.clone(), true)];
        let copies: Vec<(Vec<u8>, bool)> = own.chain(others).collect();
        assert_eq!(names(&made, &gene, &copies)[0], "*1/*1 0.97");
    }

    #[test]
    fn a_name_is_settled_only_without_another_one() {
        let made = Made::wide();
        let gene = usual(&made);
        let two = [made.gene.clone(), made.gene_with(&[1_350])];
        assert!(
            diplotype(&made, &gene, &copies(&two, &made))
                .expect("names")
                .is_settled()
        );
        let both = [made.gene_with(&[1_350]), made.gene_with(&[1_350])];
        // Two equal copies can stand on one chromosome beside a deletion.
        assert!(
            !diplotype(&made, &gene, &copies(&both, &made))
                .expect("names")
                .is_settled()
        );
    }

    #[test]
    fn the_depth_gives_the_number_of_copies() {
        let made = Made::wide();
        let gene = usual(&made);
        let two = [made.gene.clone(), made.gene_with(&[1_350])];
        let found = diplotype(&made, &gene, &copies(&two, &made)).expect("names");
        assert_eq!(found.copies, (2, 1.0));
        // One copy more at the place of the gene, and the bases after it, give three.
        let three = [
            made.gene.clone(),
            made.gene.clone(),
            made.gene_with(&[1_350]),
        ];
        let found = diplotype(&made, &gene, &copies(&three, &made)).expect("names");
        assert_eq!(found.copies, (3, 1.0));
        // Without the bases after the gene, the depth of the genes and the depth after them say
        // another number each, and no number is sure.
        let mut reads = sample(&made, &copies(&three, &made));
        reads.retain(|read| !read.name.starts_with("a."));
        let reads: Vec<&Alignment> = reads.iter().collect();
        let found = Diplotype::new(
            &gene,
            &reads,
            &transcript(&made.places),
            made.genome(),
            &made.places,
        );
        let (copies, chance) = found.expect("names").copies;
        assert_eq!(copies, 2);
        assert!((0.5..0.9).contains(&chance), "{chance}");
    }

    #[test]
    fn names_give_the_function_of_each_copy() {
        let made = Made::wide();
        let gene = usual(&made);
        let two = [made.gene.clone(), made.gene_with(&[1_350])];
        let found = diplotype(&made, &gene, &copies(&two, &made)).expect("names");
        let functions = |named: &Named| {
            let sides = named.sides.clone();
            sides.map(|side| {
                side.iter()
                    .map(|copy| copy.function.clone())
                    .collect::<Vec<_>>()
            })
        };
        assert_eq!(
            functions(&found.names[0]),
            [
                vec![Some("function of *1".to_owned())],
                vec![Some("function of *2".to_owned())]
            ]
        );
        // A change that no allele has leaves the function of that copy unknown, as D18 asks.
        let stray = [made.gene.clone(), made.gene_with(&[1_350, STRAY])];
        let found = diplotype(&made, &gene, &copies(&stray, &made)).expect("names");
        assert_eq!(
            functions(&found.names[0]),
            [vec![Some("function of *1".to_owned())], vec![None]]
        );
    }

    #[test]
    fn a_subvariant_stands_in_the_copy_and_not_in_the_row() {
        let made = Made::wide();
        let mut gene = usual(&made);
        // `*2.001` is `*2` with one more change. D21 keeps the row at the main allele.
        let more = gene.changes.len();
        gene.changes.push(Change {
            position: made.places.gene + 1_305,
            reference: (made.gene[1_305] as char).to_string(),
            alternate: (made::turned(made.gene[1_305]) as char).to_string(),
        });
        let has = match &gene.alleles[1].definition {
            Definition::Changes { has, .. } => has.clone(),
            _ => unreachable!(),
        };
        gene.alleles.push(Allele {
            name: "*2.001".to_owned(),
            function: "function of *2".to_owned(),
            definition: Definition::Changes {
                has: [has, vec![more]].concat(),
                may: Vec::new(),
            },
        });
        let two = [made.gene.clone(), made.gene_with(&[1_305, 1_350])];
        let found = diplotype(&made, &gene, &copies(&two, &made)).expect("names");
        let best = &found.names[0];
        assert_eq!(best.text, "*1/*2");
        assert_eq!(best.sides[1][0].name, "*2");
        assert!(
            best.sides[1][0].changes.contains(&more),
            "{:?}",
            best.sides[1][0].changes
        );
        assert_eq!(best.sides[1][0].function, Some("function of *2".to_owned()));
    }

    #[test]
    fn names_a_gap_that_no_allele_has() {
        let made = Made::wide();
        let gene = usual(&made);
        // Three bases less inside the last exon, on the copy of `*2`.
        let mut short = made.gene_with(&[1_350]);
        short.drain(1_320..1_323);
        let two = [made.gene.clone(), made.gene.clone()];
        let mut reads = sample(&made, &copies(&two, &made));
        reads.retain(|read| !read.name.starts_with("c1."));
        let depth = (DEPTH as f64 * super::counts::GENE_DEPTH).round() as usize;
        reads.extend(gapped(
            "c1",
            &short,
            made.places.gene,
            depth,
            Some((1_320, 3)),
        ));
        let reads: Vec<&Alignment> = reads.iter().collect();
        let found = Diplotype::new(
            &gene,
            &reads,
            &transcript(&made.places),
            made.genome(),
            &made.places,
        );
        let best = found.expect("names").names[0].text.clone();
        assert!(
            best.starts_with("*1/[*2 + p.") && best.contains("del"),
            "{best}"
        );
    }

    #[test]
    fn leaves_out_a_stray_of_low_quality() {
        let made = Made::wide();
        let gene = usual(&made);
        let two = [made.gene.clone(), made.gene_with(&[1_350, STRAY])];
        let mut reads = sample(&made, &copies(&two, &made));
        // The base of the change is the worst that a read can hold.
        for read in &mut reads {
            let at = made.places.gene + STRAY as u64;
            if let Some(index) = at.checked_sub(read.start)
                && let Some(quality) = read.qualities.get_mut(index as usize)
            {
                *quality = 2;
            }
        }
        let reads: Vec<&Alignment> = reads.iter().collect();
        let found = Diplotype::new(
            &gene,
            &reads,
            &transcript(&made.places),
            made.genome(),
            &made.places,
        );
        assert_eq!(found.expect("names").names[0].text, "*1/*2");
    }

    /// The changes that `unknown` finds in reads that carry one change of the gene, at a place.
    /// Each read has the bases of the gene, with the base at `place` turned.
    fn strays(made: &Made, place: usize, count: usize, quality: u8) -> Vec<(u64, String)> {
        let bases = made.gene_with(&[place]);
        let mut reads = Vec::new();
        for number in 0..count {
            let from = place.saturating_sub(READ / 2).min(bases.len() - READ);
            let mut read = read(
                &format!("s.{number}"),
                &bases[from..from + READ],
                made.places.gene + from as u64,
                number % 2 == 0,
            );
            let at = made.places.gene + place as u64 - read.start;
            read.qualities[at as usize] = quality;
            reads.push(read);
        }
        let reads: Vec<&Alignment> = reads.iter().collect();
        let (bases, start) = made.genome();
        let genome = Reference { bases, start };
        let found = super::unknown(
            &usual(made),
            &reads,
            DEPTH as f64,
            &transcript(&made.places),
            &genome,
            &made.places,
        );
        let places = found.iter();
        places
            .map(|change| (change.position, change.alternate.clone()))
            .collect()
    }

    #[test]
    fn a_change_of_a_read_counts_only_where_it_can_matter() {
        let made = Made::wide();
        let good = 2 * DEPTH;
        let turned = |place: usize| {
            (
                made.places.gene + place as u64,
                (made::turned(made.gene[place]) as char).to_string(),
            )
        };
        // Inside an exon, in enough reads of good quality.
        assert_eq!(strays(&made, 1_360, good, 30), vec![turned(1_360)]);
        // The same change in reads whose base is unsure.
        assert_eq!(strays(&made, 1_360, good, 2), vec![]);
        // The same change in too few reads for the depth.
        assert_eq!(strays(&made, 1_360, 3, 30), vec![]);
        // A base of the worst quality that still counts.
        assert_eq!(strays(&made, 1_360, good, 20), vec![turned(1_360)]);
        // Two bases before the exon and two after it, where the splicing reads the bases.
        assert_eq!(
            strays(&made, EXONS[7].0 as usize - 2, good, 30),
            vec![turned(EXONS[7].0 as usize - 2)]
        );
        assert_eq!(
            strays(&made, EXONS[7].1 as usize + 1, good, 30),
            vec![turned(EXONS[7].1 as usize + 1)]
        );
        // One base further on each side, where it does not.
        assert_eq!(strays(&made, EXONS[7].0 as usize - 3, good, 30), vec![]);
        assert_eq!(strays(&made, EXONS[7].1 as usize + 2, good, 30), vec![]);
        // In the middle of an intron.
        assert_eq!(strays(&made, 1_270, good, 30), vec![]);
    }

    /// The changes that `unknown` finds in reads with a gap, or with bases that the aligner did not
    /// use, at a place of the gene.
    fn gaps(made: &Made, place: usize, op: Op, count: usize) -> Vec<(u64, String, String)> {
        let gone = 3;
        let from = place - READ / 2;
        let left = (place - from) as u32;
        let (bases, cigar) = match op {
            Op::Deletion => {
                let kept = [
                    &made.gene[from..place],
                    &made.gene[place + gone..from + READ + gone],
                ];
                (
                    kept.concat(),
                    vec![
                        (Op::Match, left),
                        (Op::Deletion, gone as u32),
                        (Op::Match, READ as u32 - left),
                    ],
                )
            }
            Op::Insertion => {
                let more = made.gene[place..place + gone].to_vec();
                let kept = [
                    &made.gene[from..place],
                    &more[..],
                    &made.gene[place..from + READ - gone],
                ];
                (
                    kept.concat(),
                    vec![
                        (Op::Match, left),
                        (Op::Insertion, gone as u32),
                        (Op::Match, READ as u32 - left - gone as u32),
                    ],
                )
            }
            _ => (
                made.gene[from..from + READ].to_vec(),
                vec![(Op::Match, left), (Op::SoftClip, READ as u32 - left)],
            ),
        };
        let mut reads = Vec::new();
        for number in 0..count {
            let name = format!("g.{number}");
            let mut one = read(
                &name,
                &bases,
                made.places.gene + from as u64,
                number % 2 == 0,
            );
            one.cigar = cigar.clone();
            reads.push(one);
        }
        let reads: Vec<&Alignment> = reads.iter().collect();
        let (bases, start) = made.genome();
        let genome = Reference { bases, start };
        let found = super::unknown(
            &usual(made),
            &reads,
            DEPTH as f64,
            &transcript(&made.places),
            &genome,
            &made.places,
        );
        let found = found.iter();
        found
            .map(|change| {
                (
                    change.position,
                    change.reference.clone(),
                    change.alternate.clone(),
                )
            })
            .collect()
    }

    #[test]
    fn a_gap_of_a_read_counts_only_inside_the_exons() {
        let made = Made::wide();
        let good = 2 * DEPTH;
        // A gap inside an exon changes the protein, and the name of the change holds the bases that
        // stand before it.
        let found = gaps(&made, 1_360, Op::Deletion, good);
        assert_eq!(found.len(), 1, "{found:?}");
        assert_eq!(found[0].1.len(), 4);
        assert_eq!(found[0].2.len(), 1);
        let more = gaps(&made, 1_360, Op::Insertion, good);
        assert_eq!(more.len(), 1, "{more:?}");
        assert_eq!(more[0].2.len(), 4);
        // The same gap between the exons says nothing about the protein.
        assert_eq!(gaps(&made, 1_270, Op::Deletion, good), vec![]);
        // Bases that the aligner did not use are no gap at all.
        assert_eq!(gaps(&made, 1_360, Op::SoftClip, good), vec![]);
    }

    #[test]
    fn a_place_of_either_gene_is_a_common_place() {
        let made = Made::wide();
        // Two places that many people have with the base of the other gene, one of each list, and
        // one place that no list holds. The lists count from the start of the transcript.
        let own = (EXONS[0].0 + 112) as usize;
        let other = (EXONS[0].0 + 99) as usize;
        let plain = (EXONS[0].0 + 100) as usize;
        let gene = gene(&made, &[("*1", &[]), ("*2", &[own, other, plain])]);
        let (bases, start) = made.genome();
        let genome = Reference { bases, start };
        let columns = Columns::new(&gene.changes, &genome, &made.places).expect("the columns");
        let blocks: &[Region; 9] = &transcript(&made.places)
            .blocks()
            .try_into()
            .expect("nine exons");
        let (_, is_common) = super::telling(&columns, blocks);
        let at = |place: usize| {
            let position = made.places.gene + place as u64;
            let change = gene.changes.iter().position(|one| one.position == position);
            let (column, _) = columns.changes[change.expect("the change")].expect("the column");
            is_common[column]
        };
        assert!(at(own), "a place of the gene");
        assert!(at(other), "a place of the pseudogene");
        assert!(!at(plain), "a place of neither");
    }

    #[test]
    fn a_change_that_the_allele_cannot_have_stands_beside_its_name() {
        let made = Made::wide();
        let gene = usual(&made);
        // The copy has the change of `*2` and one change of `*4`, so no allele explains it alone.
        // The change keeps the protein as it is, so its name is the place and the bases.
        let two = [made.gene.clone(), made.gene_with(&[1_180, 1_350])];
        let found = names(&made, &gene, &copies(&two, &made));
        assert!(found[0].starts_with("*1/[*2 + g."), "{}", found[0]);
    }

    #[test]
    fn a_change_beside_an_exon_counts_as_a_change_of_the_splicing() {
        let made = Made::wide();
        let gene = usual(&made);
        // The first two bases after the eighth exon hold the signal that splices it.
        let beside = EXONS[7].1 as usize;
        let two = [made.gene.clone(), made.gene_with(&[1_350, beside])];
        let found = names(&made, &gene, &copies(&two, &made));
        assert!(found[0].starts_with("*1/[*2 + c."), "{}", found[0]);
        // Two bases further, the change says nothing about the protein.
        let far = [made.gene.clone(), made.gene_with(&[1_350, beside + 2])];
        assert_eq!(names(&made, &gene, &copies(&far, &made))[0], "*1/*2 1.00");
    }

    #[test]
    fn leaves_out_the_bases_that_a_read_does_not_align() {
        let made = Made::wide();
        let gene = usual(&made);
        let two = [made.gene.clone(), made.gene_with(&[1_350])];
        let mut reads = sample(&made, &copies(&two, &made));
        // Reads that end in bases which the aligner did not use, over the last exon.
        let at = made.places.gene + 1_300;
        let bases = &made.gene[1_300 - READ / 2..1_300 + READ / 2];
        for number in 0..3 * DEPTH {
            let mut read = read(
                &format!("clipped.{number}"),
                bases,
                at - READ as u64 / 2,
                number % 2 == 0,
            );
            read.cigar = vec![
                (Op::Match, READ as u32 / 2),
                (Op::SoftClip, READ as u32 / 2),
            ];
            reads.push(read);
        }
        let reads: Vec<&Alignment> = reads.iter().collect();
        let found = Diplotype::new(
            &gene,
            &reads,
            &transcript(&made.places),
            made.genome(),
            &made.places,
        );
        assert_eq!(found.expect("names").names[0].text, "*1/*2");
    }

    #[test]
    fn leaves_out_a_change_between_the_exons() {
        let made = Made::wide();
        let gene = usual(&made);
        // The place stands 30 bases before the last exon, so no protein changes.
        let two = [made.gene.clone(), made.gene_with(&[1_350, 1_270])];
        let found = names(&made, &gene, &copies(&two, &made));
        assert_eq!(found[0], "*1/*2 1.00");
    }

    #[test]
    fn four_marks_of_the_pseudogene_are_no_converted_copy() {
        let made = Made::wide();
        let mut gene = usual(&made);
        // `*35` has four of the five marks of the first exon, one less than `*36`.
        let four = &marks(EXONS[0])[..4];
        let changes: Vec<usize> = four
            .iter()
            .map(|place| {
                let at = made.places.gene + *place as u64;
                gene.changes
                    .iter()
                    .position(|change| change.position == at)
                    .expect("the mark")
            })
            .collect();
        gene.alleles.push(Allele {
            name: "*35".to_owned(),
            function: "function of *35".to_owned(),
            definition: Definition::Changes {
                has: changes,
                may: Vec::new(),
            },
        });
        let two = [made.gene_with(four), made.gene_with(&[865, 1_180])];
        assert_eq!(names(&made, &gene, &copies(&two, &made))[0], "*4/*35 1.00");
    }

    #[test]
    fn nothing_for_reads_without_depth() {
        let made = Made::wide();
        let gene = usual(&made);
        let two = [made.gene.clone(), made.gene_with(&[1_350])];
        let copies = copies(&two, &made);
        let reads = sample(&made, &copies);
        let genes = Region::between(made.places.gene, made.places.right);
        let own: Vec<&Alignment> = reads
            .iter()
            .filter(|read| genes.contains(read.start))
            .collect();
        let found = Diplotype::new(
            &gene,
            &own,
            &transcript(&made.places),
            made.genome(),
            &made.places,
        );
        assert_eq!(found.map(|found| found.names.len()), None);
    }
}
