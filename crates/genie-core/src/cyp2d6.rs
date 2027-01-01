//! The names of the copies of `CYP2D6` from long reads. A chromosome can lack the gene, or have
//! more copies than one. A copy can also be a hybrid with the pseudogene `CYP2D7`. `PharmVar` names
//! a hybrid by the place where the copy changes from one gene to the other.

pub mod short;

use std::collections::{BTreeMap, BTreeSet};

use crate::alignment::Alignment;
use crate::shown::{self, Shown};
use crate::star::{self, Gene, Naming};
use crate::tandem::{self, Kind, Mark, Pair, Places};
use crate::{Feature, Region, typing};

/// The places on chromosome 22 of hg38.
pub const HG38: Places = Places {
    start: 42_120_000,
    repeat: 42_123_192,
    gene: 42_125_963,
    after: 42_132_050,
    second_repeat: 42_135_344,
    spacer: 42_138_115,
    pseudogene: 42_139_690,
    right: 42_145_750,
    end: 42_149_500,
};

/// The places on chromosome 22 of hg19.
pub const HG19: Places = Places {
    start: 42_516_004,
    repeat: 42_519_196,
    gene: 42_521_968,
    after: 42_528_057,
    second_repeat: 42_531_353,
    spacer: 42_534_124,
    pseudogene: 42_535_701,
    right: 42_541_751,
    end: 42_545_491,
};

/// The name of a chromosome without the gene.
const DELETION: &str = "*5";
/// The name of all copies that start as `CYP2D7` and end as `CYP2D6`.
const STARTS_AS_OTHER: &str = "*13";
/// The names of the copies that start as `CYP2D6` and change to `CYP2D7` in the first intron, in
/// the seventh intron, and in the eighth exon. No base separates a change at the end of that exon
/// from a change in the intron beside it.
const FIRST_INTRON: &str = "*68";
const SEVENTH_INTRON: &str = "*61";
const EIGHTH_EXON: &str = "*63";

/// The places where some copies of `CYP2D6` have the base of `CYP2D7`, from the left end of the
/// transcript. One copy in 50 or more has it in the genomes of 231 people, which the Human
/// Pangenome Reference Consortium assembled. Such a base does not show where a copy comes from.
const OF_GENE: [u64; 22] = [
    112, 502, 708, 710, 908, 1442, 1631, 1717, 2195, 2631, 3297, 3310, 3320, 3983, 4023, 4048,
    4060, 4061, 4066, 4070, 4072, 4079,
];
/// The same for the copies of `CYP2D7` that have the base of `CYP2D6`.
const OF_PSEUDOGENE: [u64; 34] = [
    99, 439, 740, 808, 814, 900, 913, 982, 1004, 1013, 1027, 1038, 1057, 1203, 1396, 1442, 1826,
    1900, 2024, 2195, 2242, 2258, 2272, 2275, 2294, 2423, 2474, 2481, 2509, 2702, 2841, 2909, 3320,
    4039,
];

/// The text for a copy without a name.
const UNNAMED: &str = "?";
/// The least chance of a pair without a doubt.
const LEAST_CHANCE: f64 = 0.99;
/// One read in this many can fit no pair without a doubt.
const STRANGE: usize = 10;
/// One mark in this many can come from the other gene at one side of the change.
const MIXED: usize = 10;
/// The most ways to name the copies of one pair.
const MOST_WAYS: usize = 64;

/// What the copies of one kind are.
#[derive(Debug, Clone, PartialEq)]
pub enum Identity {
    /// An allele that small variants define.
    Allele(Box<Typed>),
    /// A hybrid that has one of these names.
    Hybrid(&'static [&'static str]),
    /// A structure that no name here fits.
    Unknown,
    /// `CYP2D7`, which is no copy of the gene.
    Pseudogene,
}

/// The names of the copies of one kind from their small variants.
#[derive(Debug, Clone, PartialEq)]
pub struct Typed {
    pub shown: Shown,
    /// The names of one copy, or of two copies that are not the same.
    pub naming: Naming,
    /// Whether the reads have too many errors to find a change of the protein that no allele has.
    pub is_noisy: bool,
    pub is_settled: bool,
}

/// A copy on a chromosome.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Called {
    /// The chromosome does not have the gene.
    Deleted,
    Copy {
        kind: usize,
        /// The place in the names of the kind, and in the alleles of that name.
        fit: usize,
        copy: usize,
    },
}

/// The names of the two chromosomes.
#[derive(Debug, Clone, PartialEq)]
pub struct Named {
    /// For example `*1/*36+*10`. The names of one chromosome go in the direction of the gene.
    pub text: String,
    pub chance: f64,
    /// The copies of each chromosome in the order of the text.
    pub sides: [Vec<Called>; 2],
}

/// Why the names of a sample are not sure.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Doubt {
    /// Other names explain the reads too.
    Names,
    /// Many reads do not fit the two chromosomes.
    Reads,
    /// The small variants of a kind do not settle its name.
    Variants(usize),
    /// A kind has a structure without a name.
    Structure(usize),
}

/// The names of the copies of a sample.
#[derive(Debug, Clone, PartialEq)]
pub struct Diplotype {
    pub kinds: Vec<(Kind, Identity)>,
    /// All names that fit, the best first.
    pub names: Vec<Named>,
    pub reads: usize,
    /// The reads that do not fit the two chromosomes.
    pub strange: usize,
}

/// The place where a copy changes from one gene to the other: the number of marks on its left, and
/// the marks that do not fit. `is_other` is true when the left marks are those of the pseudogene.
fn change(marks: &[Mark], is_other: bool) -> (usize, usize) {
    let wrong = |count: usize| {
        let marks = marks.iter().enumerate();
        marks
            .filter(|(place, mark)| (*place < count) == (mark.is_other != is_other))
            .count()
    };
    (0..=marks.len())
        .map(|count| (count, wrong(count)))
        .min_by_key(|(_, wrong)| *wrong)
        .unwrap_or_default()
}

/// The marks of the transcript that show which of the two genes a copy comes from there.
fn telling(marks: &[Mark], transcript: Region) -> Vec<Mark> {
    let tells = |mark: &&Mark| {
        let place = mark.position.checked_sub(transcript.start());
        let common: &[u64] = if mark.is_other {
            &OF_GENE
        } else {
            &OF_PSEUDOGENE
        };
        transcript.contains(mark.position) && place.is_some_and(|place| !common.contains(&place))
    };
    marks.iter().filter(tells).copied().collect()
}

/// The identity of a kind from its structure, or nothing for an allele of small variants. The exons
/// go from left to right, so the ninth is the first of them.
fn structure(kind: &Kind, exons: &[Region; 9]) -> Option<Identity> {
    let [ninth, eighth, seventh, .., second, first] = exons;
    let marks = telling(&kind.marks, ninth.hull(*first));
    let (count, wrong) = change(&marks, !kind.is_last);
    let left = count.checked_sub(1).map(|last| marks[last].position);
    let right = marks.get(count).map(|mark| mark.position);
    if wrong * MIXED > marks.len() {
        return Some(Identity::Unknown);
    }
    if kind.is_last {
        return Some(match (left, right) {
            (_, None) => Identity::Unknown,
            (Some(_), _) if !kind.is_spaced => Identity::Hybrid(&[STARTS_AS_OTHER]),
            _ => Identity::Pseudogene,
        });
    }

    let left = left.filter(|left| *left >= eighth.start())?;
    Some(match right {
        Some(_) if left < eighth.end() && kind.is_spaced => {
            Identity::Hybrid(&[SEVENTH_INTRON, EIGHTH_EXON])
        }
        Some(_) if left < seventh.start() && kind.is_spaced => Identity::Hybrid(&[SEVENTH_INTRON]),
        Some(right) if left < first.start() && right >= second.end() => {
            Identity::Hybrid(&[FIRST_INTRON])
        }
        _ => Identity::Unknown,
    })
}

/// The star number of a name, for the order of the two chromosomes.
fn number(name: &str) -> u32 {
    let digits = name.trim_start_matches(['[', '*']);
    let end = digits.find(|one: char| !one.is_ascii_digit());
    digits[..end.unwrap_or(digits.len())]
        .parse()
        .unwrap_or(u32::MAX)
}

/// The name of a chromosome from the names of its copies, for example `*36x2+*10`.
fn joined(names: &[String]) -> String {
    let runs = names.chunk_by(|one, two| one == two);
    let texts = runs.map(|run| match run {
        [name] => name.clone(),
        _ => format!("{}x{}", run[0], run.len()),
    });
    texts.collect::<Vec<String>>().join("+")
}

impl Diplotype {
    /// The names of the copies in some reads. `bases` are the bases of the genome from `start`, with
    /// all of the places. More bases on both sides help to recognize `CYP2D8P`. The transcript
    /// gives the nine exons. Nothing for too few reads.
    pub fn new(
        gene: &Gene,
        reads: &[&Alignment],
        transcript: &Feature,
        genome: (&[u8], u64),
        places: &Places,
    ) -> Option<Self> {
        let exons: &[Region; 9] = transcript.blocks().try_into().ok()?;
        let found = tandem::copies(reads, genome, places)?;
        let (best, _) = found.pairs.first()?;
        let kinds = found.kinds.into_iter().enumerate().map(|(place, kind)| {
            let identity = structure(&kind, exons).unwrap_or_else(|| {
                let times = best.iter().flatten().filter(|own| **own == place);
                let is_double = times.count() > 1;
                let typed = Typed::new(gene, &kind.reads, is_double, transcript, genome);
                Identity::Allele(Box::new(typed))
            });
            (kind, identity)
        });
        let mut own = Self {
            kinds: kinds.collect(),
            names: Vec::new(),
            reads: found.reads,
            strange: found.strange,
        };
        let mut names: BTreeMap<String, Named> = BTreeMap::new();
        for (pair, chance) in &found.pairs {
            let ways = own.ways(pair);
            for way in &ways {
                let one = own.named(gene, pair, way, chance / ways.len() as f64);
                names
                    .entry(one.text.clone())
                    .and_modify(|known| known.chance += one.chance)
                    .or_insert(one);
            }
        }
        own.names = names.into_values().collect();
        own.names
            .sort_by(|one, two| two.chance.total_cmp(&one.chance));
        Some(own)
    }

    /// The ways to name the kinds of a pair: the fit of each kind, and whether its two alleles
    /// change their places.
    fn ways(&self, pair: &Pair) -> Vec<BTreeMap<usize, (usize, bool)>> {
        let kinds: BTreeSet<usize> = pair.iter().flatten().copied().collect();
        let mut ways = vec![BTreeMap::new()];
        for kind in kinds {
            let options: Vec<(usize, bool)> = match &self.kinds[kind].1 {
                Identity::Allele(typed) => {
                    let fits = typed.naming.fits.iter().enumerate();
                    let turns = fits.flat_map(|(fit, own)| {
                        let turns = if own.alleles.len() > 1 { 2 } else { 1 };
                        (0..turns).map(move |turn| (fit, turn == 1))
                    });
                    turns.collect()
                }
                Identity::Hybrid(names) => (0..names.len()).map(|name| (name, false)).collect(),
                Identity::Unknown | Identity::Pseudogene => Vec::new(),
            };
            if options.is_empty() {
                continue;
            }

            ways = ways
                .iter()
                .flat_map(|way| {
                    options.iter().map(move |option| {
                        let mut way = way.clone();
                        way.insert(kind, *option);
                        way
                    })
                })
                .take(MOST_WAYS)
                .collect();
        }
        ways
    }

    fn named(
        &self,
        gene: &Gene,
        pair: &Pair,
        way: &BTreeMap<usize, (usize, bool)>,
        chance: f64,
    ) -> Named {
        let mut times: BTreeMap<usize, usize> = BTreeMap::new();
        let mut sides = pair.each_ref().map(|row| {
            // The gene goes from right to left.
            let copies = row.iter().rev().filter_map(|kind| {
                let (fit, is_turned) = way.get(kind).copied().unwrap_or_default();
                let copies = match &self.kinds[*kind].1 {
                    Identity::Pseudogene => return None,
                    Identity::Allele(typed) => {
                        let fit = typed.naming.fits.get(fit);
                        fit.map_or(1, |fit| fit.alleles.len())
                    }
                    _ => 1,
                };
                let time = times.entry(*kind).or_default();
                let copy = (*time + usize::from(is_turned)) % copies;
                *time += 1;
                Some(Called::Copy {
                    kind: *kind,
                    fit,
                    copy,
                })
            });
            let mut copies: Vec<Called> = copies.collect();
            if copies.is_empty() {
                copies.push(Called::Deleted);
            }
            let names: Vec<String> = copies.iter().map(|copy| self.name(gene, *copy)).collect();
            let last = names.last().map_or(u32::MAX, |name| number(name));
            ((last, names.len(), joined(&names)), copies)
        });
        sides.sort_by(|one, two| one.0.cmp(&two.0));
        Named {
            text: format!("{}/{}", sides[0].0.2, sides[1].0.2),
            chance,
            sides: sides.map(|(_, copies)| copies),
        }
    }

    /// The name of a copy.
    pub fn name(&self, gene: &Gene, called: Called) -> String {
        let Called::Copy { kind, fit, copy } = called else {
            return DELETION.to_owned();
        };
        match &self.kinds[kind].1 {
            Identity::Allele(typed) => {
                let fit = typed.naming.fits.get(fit);
                fit.map_or(UNNAMED.to_owned(), |fit| {
                    fit.copy_text(gene, &typed.shown.strays, copy)
                })
            }
            Identity::Hybrid(names) => names[fit].to_owned(),
            Identity::Unknown | Identity::Pseudogene => UNNAMED.to_owned(),
        }
    }

    /// The function of a copy, when the source of the names has one.
    pub fn function<'a>(&self, gene: &'a Gene, called: Called) -> Option<&'a str> {
        let of = |name: &str| {
            let allele = gene.alleles.iter().find(|allele| allele.name == name)?;
            (!allele.function.is_empty()).then_some(allele.function.as_str())
        };
        let Called::Copy { kind, fit, copy } = called else {
            return of(DELETION);
        };
        match &self.kinds[kind].1 {
            Identity::Allele(typed) => typed.naming.fits.get(fit)?.function(gene, copy),
            Identity::Hybrid(names) => of(names[fit]),
            Identity::Unknown | Identity::Pseudogene => None,
        }
    }

    /// Why the first name is not sure. There are none for a settled name.
    pub fn doubts(&self) -> Vec<Doubt> {
        let mut doubts = Vec::new();
        let best = self.names.first();
        if best.is_none_or(|best| best.chance < LEAST_CHANCE) {
            doubts.push(Doubt::Names);
        }
        if self.strange * STRANGE > self.reads {
            doubts.push(Doubt::Reads);
        }
        let used = best.iter().flat_map(|best| best.sides.iter().flatten());
        let used: BTreeSet<usize> = used
            .filter_map(|called| match called {
                Called::Deleted => None,
                Called::Copy { kind, .. } => Some(*kind),
            })
            .collect();
        for kind in used {
            match &self.kinds[kind].1 {
                Identity::Allele(typed) if !typed.is_settled => doubts.push(Doubt::Variants(kind)),
                Identity::Unknown => doubts.push(Doubt::Structure(kind)),
                _ => {}
            }
        }
        doubts
    }
}

impl Typed {
    /// The names of the copies of a kind. Two chromosomes can share a kind when the reads are noisy
    /// and their alleles are nearly the same, so `is_double` looks for two alleles too.
    fn new(
        gene: &Gene,
        reads: &[Alignment],
        is_double: bool,
        transcript: &Feature,
        genome: (&[u8], u64),
    ) -> Self {
        let reads: Vec<&Alignment> = reads.iter().collect();
        let typed = |copies| {
            let found = typing::genotypes(gene, &reads, copies, Some(transcript), genome);
            let shown = shown::shown(gene, &found.records, Some(transcript), genome);
            let naming = star::name(gene, shown.sample());
            let mut doubts = found.records.iter().map(|record| &record.doubt);
            let is_mixed = doubts.any(|doubt| *doubt == Some(shown::Doubt::Mixed));
            let own = Self {
                is_settled: naming.is_settled(),
                shown,
                naming,
                is_noisy: found.is_noisy,
            };
            (own, is_mixed)
        };
        let (one, is_mixed) = typed(1);
        if !is_double {
            return one;
        }
        let (two, _) = typed(2);
        let is_settled = one.is_settled && two.is_settled;
        let own = if is_mixed { two } else { one };
        Self { is_settled, ..own }
    }
}

#[cfg(test)]
mod tests {
    use super::{
        Called, Diplotype, Doubt, HG19, HG38, Identity, Typed, change, joined, number, structure,
        telling,
    };
    use crate::alignment::Alignment;
    use crate::star::{Allele, Change, Definition, Gene};
    use crate::tandem::made::{Made, Own, reads, turned};
    use crate::tandem::{Kind, Mark, Places};
    use crate::{Feature, Region, Strand};

    /// The exons of the transcript `NM_000106.6` on hg38, from left to right.
    const EXONS: [(u64, u64); 9] = [
        (42_126_498, 42_126_752),
        (42_126_850, 42_126_992),
        (42_127_446, 42_127_634),
        (42_127_841, 42_127_983),
        (42_128_173, 42_128_350),
        (42_128_783, 42_128_944),
        (42_129_032, 42_129_185),
        (42_129_737, 42_129_909),
        (42_130_611, 42_130_810),
    ];

    /// Marks with the base of the gene (`g`) or of the pseudogene (`p`).
    fn marks(places: impl IntoIterator<Item = u64>, is_other: impl Fn(u64) -> bool) -> Vec<Mark> {
        let marks = places.into_iter().map(|position| Mark {
            position,
            is_other: is_other(position),
        });
        marks.collect()
    }

    #[test]
    fn the_change_has_the_fewest_wrong_marks() {
        let of = |text: &str, is_other: bool| {
            let marks: Vec<Mark> = text
                .bytes()
                .map(|one| Mark {
                    position: 0,
                    is_other: one == b'p',
                })
                .collect();
            change(&marks, is_other)
        };
        assert_eq!(of("", true), (0, 0));
        assert_eq!(of("gggg", true), (0, 0));
        assert_eq!(of("pppp", true), (4, 0));
        assert_eq!(of("ppgg", true), (2, 0));
        assert_eq!(of("ppgg", false), (0, 2));
        assert_eq!(of("ggpp", false), (2, 0));
        // The first of two equal places counts.
        assert_eq!(of("ppgpgggpg", true), (2, 2));
        assert_eq!(of("gggpppppp", true), (9, 3));
    }

    #[test]
    fn some_places_do_not_tell_the_gene() {
        let transcript = Region::between(1_000, 6_000);
        // One place where the gene can have the other base, one where the pseudogene can, and one
        // where both can.
        let places = [999, 1_000, 1_112, 1_099, 2_442, 5_999, 6_000];
        let of = |is_other: bool| {
            let marks = telling(&marks(places, |_| is_other), transcript);
            marks.iter().map(|mark| mark.position).collect::<Vec<_>>()
        };
        assert_eq!(of(true), [1_000, 1_099, 5_999]);
        assert_eq!(of(false), [1_000, 1_112, 5_999]);
    }

    /// The name from the structure of a copy whose marks change from one gene to the other.
    fn hybrid(at: u64, is_spaced: bool, is_last: bool) -> String {
        let places = (42_126_005..42_130_800).step_by(20);
        let marks = marks(places, |place| (place < at) != is_last);
        name(marks, is_spaced, is_last)
    }

    /// The name from the structure of a copy with some marks.
    fn name(marks: Vec<Mark>, is_spaced: bool, is_last: bool) -> String {
        let kind = Kind {
            is_spaced,
            is_last,
            marks,
            reads: Vec::new(),
        };

        let exons = EXONS.map(|(from, to)| Region::between(from, to));
        match structure(&kind, &exons) {
            None => "small variants".to_owned(),
            Some(Identity::Hybrid(names)) => names.join(" or "),
            Some(other) => format!("{other:?}"),
        }
    }

    #[test]
    fn a_hybrid_that_starts_as_the_gene_has_the_name_of_its_place() {
        let of = |at: u64| hybrid(at, true, false);
        // The marks are 20 bases apart. The first one of each part is the last with the other base.
        assert_eq!(of(42_126_000), "small variants");
        assert_eq!(of(42_126_700), "small variants");
        assert_eq!(of(42_126_846), "small variants");
        assert_eq!(of(42_126_866), "*61 or *63");
        assert_eq!(of(42_126_986), "*61 or *63");
        assert_eq!(of(42_127_006), "*61");
        assert_eq!(of(42_127_426), "*61");
        assert_eq!(of(42_127_466), "Unknown");
        assert_eq!(of(42_128_500), "Unknown");
        assert_eq!(of(42_129_890), "Unknown");
        assert_eq!(of(42_129_910), "*68");
        assert_eq!(of(42_130_606), "*68");
        assert_eq!(of(42_130_626), "Unknown");
        assert_eq!(of(42_131_000), "Unknown");
        // PharmVar has these two only with the spacer.
        assert_eq!(hybrid(42_126_900, false, false), "Unknown");
        assert_eq!(hybrid(42_127_300, false, false), "Unknown");
        assert_eq!(hybrid(42_130_200, false, false), "*68");
    }

    #[test]
    fn an_exon_ends_before_its_next_base() {
        // The last mark with the base of the pseudogene is the first base after exon 8, the first of
        // exon 7, or the first of exon 1.
        let of = |last: u64| {
            let places = (42_126_000 + last % 20..42_130_800).step_by(20);
            name(marks(places, |place| place <= last), true, false)
        };
        assert_eq!(of(42_126_991), "*61 or *63");
        assert_eq!(of(42_126_992), "*61");
        assert_eq!(of(42_127_445), "*61");
        assert_eq!(of(42_127_446), "Unknown");
        assert_eq!(of(42_130_610), "*68");
        assert_eq!(of(42_130_611), "Unknown");
    }

    #[test]
    fn a_hybrid_that_starts_as_the_pseudogene_has_one_name() {
        let of = |at: u64| hybrid(at, false, true);
        assert_eq!(of(42_126_600), "*13");
        assert_eq!(of(42_127_300), "*13");
        assert_eq!(of(42_130_700), "*13");
        // No mark shows that the copy ends as the gene.
        assert_eq!(of(42_126_400), "Pseudogene");
        assert_eq!(of(42_131_000), "Unknown");
        // The spacer stands before the pseudogene, which can have some bases of the gene.
        assert_eq!(hybrid(42_126_400, true, true), "Pseudogene");
        assert_eq!(hybrid(42_126_700, true, true), "Pseudogene");
    }

    #[test]
    fn many_wrong_marks_have_no_name() {
        let exons = EXONS.map(|(from, to)| Region::between(from, to));
        let of = |wrong: u64| {
            let places = (0..40).map(|place| 42_126_503 + 100 * place);
            let kind = Kind {
                is_spaced: false,
                is_last: false,
                marks: marks(places, |place| {
                    (42_128_003..42_128_003 + 100 * wrong).contains(&place)
                }),
                reads: Vec::new(),
            };
            let marks = telling(&kind.marks, exons[0].hull(exons[8]));
            assert_eq!(marks.len(), 40);
            structure(&kind, &exons)
        };
        assert_eq!(of(4), None);
        assert_eq!(of(5), Some(Identity::Unknown));
    }

    #[test]
    fn both_genomes_have_the_same_blocks() {
        let sizes = |places: &Places| {
            let ends = [
                places.start,
                places.repeat,
                places.gene,
                places.after,
                places.second_repeat,
                places.spacer,
                places.pseudogene,
                places.right,
                places.end,
            ];
            assert!(ends.is_sorted());
            ends.windows(2)
                .map(|two| two[1] - two[0])
                .collect::<Vec<_>>()
        };
        let sizes = [sizes(&HG38), sizes(&HG19)];
        for (one, two) in sizes[0].iter().zip(&sizes[1]) {
            assert!(one.abs_diff(*two) < 20, "{sizes:?}");
        }
    }

    #[test]
    fn a_name_has_a_star_number() {
        assert_eq!(number("*36"), 36);
        assert_eq!(number("[*2 + p.Gly42Arg]"), 2);
        assert_eq!(number("*4.013"), 4);
        assert_eq!(number("?"), u32::MAX);
    }

    #[test]
    fn equal_copies_in_a_row_have_one_name() {
        let of = |names: &[&str]| {
            let names: Vec<String> = names.iter().map(|name| (*name).to_owned()).collect();
            joined(&names)
        };
        assert_eq!(of(&["*1"]), "*1");
        assert_eq!(of(&["*36", "*36", "*10"]), "*36x2+*10");
        assert_eq!(of(&["*2", "*10", "*2"]), "*2+*10+*2");
    }

    /// The places of the changes that make the alleles of the made-up gene.
    const TWO: usize = 555;
    const THREE: usize = 801;

    /// A gene with an allele for each of two changes. No allele has both.
    fn gene(made: &Made) -> Gene {
        let change = |place: usize| Change {
            position: made.places.gene + place as u64,
            reference: char::from(made.gene[place]).to_string(),
            alternate: char::from(turned(made.gene[place])).to_string(),
        };
        let small = |name: &str, has: &[usize]| Allele {
            name: name.to_owned(),
            function: format!("function of {name}"),
            definition: Definition::Changes {
                has: has.to_vec(),
                may: Vec::new(),
            },
        };
        let mut alleles = vec![small("*1", &[]), small("*2", &[0]), small("*3", &[1])];
        for name in ["*5", "*13", "*61", "*63", "*68"] {
            alleles.push(Allele {
                name: name.to_owned(),
                function: if name == "*63" { "" } else { "no function" }.to_owned(),
                definition: Definition::Structure,
            });
        }
        Gene {
            contig: "chr22".to_owned(),
            changes: vec![change(TWO), change(THREE)],
            alleles,
            ..Gene::default()
        }
    }

    /// Nine exons of 60 bases that are 160 bases apart. The first one is on the right.
    fn transcript(made: &Made) -> Feature {
        let from = made.places.gene + 45;
        let exons = (0..9).map(|exon| Region::between(from + 160 * exon, from + 160 * exon + 60));
        // The protein is in the first exon alone.
        Feature::new("t", Region::between(from, from + 1_340), Strand::Reverse)
            .with_blocks(exons.collect())
            .with_coding(Some(Region::between(from + 1_290, from + 1_320)))
    }

    fn called(made: &Made, reads: &[Alignment]) -> Diplotype {
        let reads: Vec<&Alignment> = reads.iter().collect();
        let (gene, transcript) = (gene(made), transcript(made));
        Diplotype::new(&gene, &reads, &transcript, made.genome(), &made.places).unwrap()
    }

    /// The names with their chances, and the doubts.
    fn text(found: &Diplotype) -> String {
        let names = found.names.iter().filter(|name| name.chance > 0.05);
        let names = names.map(|name| {
            if name.chance > 0.9 {
                name.text.clone()
            } else {
                format!("{} {:.1}", name.text, name.chance)
            }
        });
        let doubts = found.doubts();
        let doubts = if doubts.is_empty() {
            String::new()
        } else {
            format!(" {doubts:?}")
        };
        names.collect::<Vec<_>>().join(", ") + &doubts
    }

    /// The names of a sample with these copies on its two chromosomes.
    fn named(made: &Made, copies: [&[Own]; 2]) -> String {
        let chromosomes = copies.map(|copies| match copies {
            // A copy that stands in place of both genes.
            [.., (last, false)] if last.ends_with(&made.pseudogene[1_400..]) => {
                made.chromosome(copies)
            }
            _ => made.usual(copies),
        });
        let [one, two] = &chromosomes;
        text(&called(made, &reads(&[one, two], 30, 0)))
    }

    #[test]
    fn a_sample_has_the_names_of_its_two_chromosomes() {
        let made = Made::new();
        let one: Own = (&made.gene, false);
        let two = made.gene_with(&[TWO]);
        let two: Own = (&two, false);
        assert_eq!(named(&made, [&[one], &[one]]), "*1/*1");
        assert_eq!(named(&made, [&[two], &[one]]), "*1/*2");
        assert_eq!(named(&made, [&[one], &[]]), "*1/*5");
        assert_eq!(named(&made, [&[], &[]]), "*5/*5");
        assert_eq!(named(&made, [&[two, two], &[one]]), "*1/*2x2");
        // The gene goes from right to left, so the name of the right copy is the first.
        assert_eq!(named(&made, [&[two, one], &[one]]), "*1/*1+*2");
        assert_eq!(named(&made, [&[one, two], &[two]]), "*2+*1/*2");
    }

    #[test]
    fn a_change_that_no_allele_has_stands_in_the_name() {
        let made = Made::new();
        let both = made.gene_with(&[TWO, THREE]);
        let text = named(&made, [&[(&both, false)], &[(&made.gene, false)]]);
        let place = |place: usize| made.places.gene + place as u64 + 1;
        assert!(
            text.contains(&format!("[*2 + g.{}", place(THREE))),
            "{text}"
        );
        assert!(text.contains(&format!("[*3 + g.{}", place(TWO))), "{text}");
        assert!(text.contains(" [Names"), "{text}");
    }

    #[test]
    fn a_hybrid_has_its_own_name() {
        let made = Made::new();
        let one: Own = (&made.gene, false);
        let ends = |place: usize| made.ends_as_other(place);
        let two = |copy: &[u8]| named(&made, [&[one, (copy, true)], &[one]]);
        // The exons 9 and 8 end at 105 and 265, and exon 7 starts at 365.
        assert_eq!(two(&ends(120)), "*1/*1x2");
        assert_eq!(two(&ends(250)), "*1/*61+*1 0.5, *1/*63+*1 0.5 [Names]");
        assert_eq!(two(&ends(300)), "*1/*61+*1");
        assert_eq!(two(&ends(1_270)), "*1/*68+*1");
        assert_eq!(two(&ends(600)), "*1/?+*1 [Structure(2)]");
        let starts = made.starts_as_other(400);
        assert_eq!(named(&made, [&[(&starts, false)], &[one]]), "*1/*13");
        assert_eq!(
            named(&made, [&[one, (&starts, false)], &[one]]),
            "*1/*13+*1"
        );
    }

    #[test]
    fn each_copy_has_the_function_of_its_name() {
        let made = Made::new();
        let own = gene(&made);
        let hybrid = made.ends_as_other(250);
        let two = made.gene_with(&[TWO]);
        let one = made.usual(&[(&two, false), (&hybrid, true)]);
        let found = called(&made, &reads(&[&one, &made.usual(&[])], 30, 0));
        assert_eq!(text(&found), "*61+*2/*5 0.5, *63+*2/*5 0.5 [Names]");
        let functions = |name: usize| {
            let sides = found.names[name].sides.iter().flatten();
            let copies = sides.map(|copy| (found.name(&own, *copy), found.function(&own, *copy)));
            copies.collect::<Vec<_>>()
        };
        let text = |name: &str| name.to_owned();
        assert_eq!(
            functions(0),
            [
                (text("*61"), Some("no function")),
                (text("*2"), Some("function of *2")),
                (text("*5"), Some("no function")),
            ]
        );
        // The source has no function for this one.
        assert_eq!(functions(1)[0], (text("*63"), None));
        assert_eq!(found.names[0].sides[1], [Called::Deleted]);
    }

    #[test]
    fn few_or_strange_reads_leave_a_doubt() {
        let made = Made::new();
        let usual = made.usual(&[(&made.gene, false)]);
        let other = made.usual(&[(&made.gene_with(&[TWO]), false)]);
        let of = |depth: usize| text(&called(&made, &reads(&[&usual, &other], depth, 0)));
        assert_eq!(of(3), "*1/*1 [Names, Variants(0)]");
        assert_eq!(of(4), "*1/*2 [Names]");
        assert_eq!(of(7), "*1/*2");

        let mut own = reads(&[&usual, &usual], 15, 0);
        let count = own.len();
        // A gene before the right side, a gene after the spacer and a pseudogene without it. There
        // are too few reads of each for a kind.
        let odd = [
            made.chromosome(&[(&made.gene, false)]),
            made.usual(&[(&made.gene, true)]),
            made.usual(&[(&made.pseudogene, false)]),
        ];
        let add = |own: &mut Vec<Alignment>, number: usize| {
            let mut read = own[0].clone();
            read.name = format!("odd{number}");
            read.bases = odd[number % 3][3_000 + number..6_200].to_vec();
            read.qualities = vec![30; read.bases.len()];
            own.push(read);
        };
        let mut first = 0;
        while (first + 1) * 10 <= count + first + 1 {
            add(&mut own, first);
            first += 1;
        }
        let found = called(&made, &own);
        assert_eq!((found.reads, found.strange), (own.len(), first));
        assert_eq!(text(&found), "*1/*1");
        add(&mut own, first);
        assert_eq!(text(&called(&made, &own)), "*1/*1 [Reads]");
    }

    #[test]
    fn a_doubt_has_its_limit() {
        let made = Made::new();
        let usual = made.usual(&[(&made.gene, false)]);
        let mut found = called(&made, &reads(&[&usual, &usual], 15, 0));
        let mut of = |chance: f64, strange: usize, reads: usize| {
            found.names[0].chance = chance;
            (found.strange, found.reads) = (strange, reads);
            found.doubts()
        };
        assert_eq!(of(0.99, 1, 10), []);
        assert_eq!(of(0.98, 1, 10), [Doubt::Names]);
        assert_eq!(of(0.99, 1, 9), [Doubt::Reads]);
        let Called::Copy { kind, .. } = found.names[0].sides[0][0] else {
            panic!("a copy");
        };
        found.kinds[kind].1 = Identity::Unknown;
        assert_eq!(found.doubts(), [Doubt::Reads, Doubt::Structure(kind)]);
        found.names.clear();
        assert_eq!(found.doubts(), [Doubt::Names, Doubt::Reads]);
    }

    #[test]
    fn two_alleles_in_one_kind_have_two_names() {
        let made = Made::new();
        let (own, transcript) = (gene(&made), transcript(&made));
        let usual = made.usual(&[(&made.gene, false)]);
        let other = made.usual(&[(&made.gene_with(&[TWO]), false)]);
        let mut found = called(&made, &reads(&[&usual, &other], 30, 0));
        let of = |place: usize| found.kinds[place].0.reads.clone();
        let kinds = [0, 1].map(|side: usize| match found.names[0].sides[side][0] {
            Called::Copy { kind, .. } => kind,
            Called::Deleted => panic!("a copy"),
        });
        let both = [of(kinds[0]), of(kinds[1])].concat();
        let typed = |reads: &[Alignment], is_double: bool| {
            Typed::new(&own, reads, is_double, &transcript, made.genome())
        };
        let copies = |typed: &Typed| typed.naming.fits[0].alleles.len();
        let single = typed(&both, false);
        assert_eq!((copies(&single), single.is_settled), (1, false));
        let double = typed(&both, true);
        assert_eq!((copies(&double), double.is_settled), (2, false));
        // Two copies of one allele have the name of one copy.
        let same = typed(&of(kinds[1]), true);
        assert_eq!((copies(&same), same.is_settled), (1, true));

        let place = kinds[0];
        found.kinds[place].1 = Identity::Allele(Box::new(double));
        let names = |rows: [Vec<usize>; 2]| {
            let ways = found.ways(&rows);
            let names = ways
                .iter()
                .map(|way| found.named(&own, &rows, way, 1.0).text);
            names.collect::<Vec<_>>()
        };
        assert_eq!(names([vec![place], vec![place]]), ["*1/*2", "*1/*2"]);
        // A kind with one allele has one name.
        assert_eq!(names([vec![kinds[1]], vec![kinds[1]]]), ["*2/*2"]);

        assert_eq!(
            names([vec![place, place], vec![place]]),
            ["*1/*1+*2", "*2+*1/*2"]
        );
    }
}
