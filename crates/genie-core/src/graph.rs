//! A graph of genomes. Its segments are pieces of sequence, and each haplotype is a walk through
//! them. The places where a haplotype leaves the walk of a reference are bubbles.

use std::borrow::Cow;
use std::cmp::Reverse;
use std::collections::HashMap;

use crate::Region;

/// A segment with its strand. The last bit is 1 for the reverse strand.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Step(u32);

impl Step {
    pub fn new(segment: u32, reverse: bool) -> Self {
        Self(segment << 1 | u32::from(reverse))
    }

    pub fn segment(self) -> usize {
        (self.0 >> 1) as usize
    }

    pub fn is_reverse(self) -> bool {
        self.0 & 1 == 1
    }

    #[must_use]
    pub fn flipped(self) -> Self {
        Self(self.0 ^ 1)
    }
}

/// The walk of a haplotype through a contig, or through a part of it.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Walk {
    /// The place of the haplotype in the list of the graph.
    pub haplotype: usize,
    pub contig: String,
    /// The position of the first base in the contig.
    pub start: u64,
    pub steps: Vec<Step>,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Graph {
    /// The length of each segment.
    pub lengths: Vec<u64>,
    pub haplotypes: Vec<String>,
    /// The haplotypes that can be the reference. The first one is the first choice.
    pub references: Vec<usize>,
    pub walks: Vec<Walk>,
    /// The links between segments. A graph with walks does not need them.
    pub links: Vec<(Step, Step)>,
}

/// The other ways of a bubble. Each one has its segments and the number of its haplotypes.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Allele {
    pub steps: Box<[Step]>,
    pub count: usize,
}

/// A bubble, which is a part of the reference that a haplotype replaces.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Site {
    /// The bases of the reference between the two segments that the ways share.
    pub span: Region,
    /// The steps of the reference walk before and after the bubble.
    pub ends: [u32; 2],
    /// The walk of the reference.
    pub walk: usize,
    /// The alleles that are not the reference. The one with the most haplotypes comes first.
    pub alleles: Vec<Allele>,
}

/// The allele of a haplotype between two steps of the reference walk.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Take {
    ends: [u32; 2],
    allele: usize,
}

/// The part of a reference walk that a haplotype covers.
type Cover = [u32; 2];

/// The bubbles of a graph on the walks of a reference.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Bubbles {
    /// The contig of each walk of the reference, with the first and the last site of it.
    contigs: Vec<(String, [usize; 2])>,
    sites: Vec<Site>,
    /// The longest span of a site, which sets how far to look back.
    longest: u64,
    /// For each haplotype and each walk of the reference, the alleles and the parts it covers.
    takes: HashMap<(usize, usize), (Vec<Take>, Vec<Cover>)>,
}

/// What a haplotype has at a bubble. It is the reference (0) or an allele from 1. Nothing for a
/// haplotype that has no walk here, or whose walk goes around the bubble in a larger one.
pub type Call = Option<usize>;

/// The place of a segment in the walk of a reference.
#[derive(Debug, Clone, Copy)]
struct Anchor {
    walk: usize,
    order: u32,
    step: Step,
}

/// The most segments of a way through a graph without walks, and the most ways from one segment.
const DEEPEST: usize = 100;
const WAYS: usize = 64;

impl Graph {
    fn length(&self, steps: &[Step]) -> u64 {
        steps.iter().map(|step| self.lengths[step.segment()]).sum()
    }

    /// The end of each contig of a haplotype, from its walks.
    pub fn ends(&self, haplotype: usize) -> HashMap<&str, u64> {
        let mut ends: HashMap<&str, u64> = HashMap::new();
        for walk in self.walks.iter().filter(|walk| walk.haplotype == haplotype) {
            let end = ends.entry(&walk.contig).or_default();
            *end = (*end).max(walk.start + self.length(&walk.steps));
        }
        ends
    }

    /// The walk of a haplotype in the direction of the reference. An assembly can have a contig on
    /// the other strand.
    fn forward<'a>(steps: &'a [Step], anchors: &[Option<Anchor>]) -> Cow<'a, [Step]> {
        let anchor = |step: &Step| anchors[step.segment()].map(|anchor| anchor.step == *step);
        let known: Vec<bool> = steps.iter().filter_map(anchor).collect();
        let same = known.iter().filter(|same| **same).count();
        if 2 * same >= known.len() {
            return Cow::Borrowed(steps);
        }
        Cow::Owned(steps.iter().rev().map(|step| step.flipped()).collect())
    }

    /// The ways from a step of the reference to a later one, for a graph without walks.
    fn ways(&self, anchors: &[Option<Anchor>], mut found: impl FnMut(Anchor, Anchor, &[Step])) {
        let mut next: HashMap<Step, Vec<Step>> = HashMap::new();
        for (from, to) in &self.links {
            next.entry(*from).or_default().push(*to);
            next.entry(to.flipped()).or_default().push(from.flipped());
        }
        let anchor = |step: Step| anchors[step.segment()].filter(|anchor| anchor.step == step);
        for from in anchors.iter().flatten() {
            let mut left = WAYS;
            let mut open: Vec<Vec<Step>> = vec![Vec::new()];
            'ways: while let Some(way) = open.pop() {
                let at = way.last().copied().unwrap_or(from.step);
                for step in next.get(&at).into_iter().flatten() {
                    match anchor(*step) {
                        Some(to) if to.walk == from.walk && to.order > from.order => {
                            if to.order > from.order + 1 || !way.is_empty() {
                                found(*from, to, &way);
                                left -= 1;
                                if left == 0 {
                                    break 'ways;
                                }
                            }
                        }
                        Some(_) => {}
                        None => {
                            let is_reference = anchors[step.segment()].is_some();
                            let known = way.contains(step) || is_reference;
                            if !known && way.len() < DEEPEST {
                                open.push([way.as_slice(), &[*step]].concat());
                            }
                        }
                    }
                }
            }
        }
    }

    /// Finds the bubbles on the walks of a haplotype that is the reference. `same` checks whether
    /// two ways have the same bases. Such ways are one allele, and a way with the bases of the
    /// reference is the reference.
    pub fn bubbles(&self, reference: usize, same: impl Fn(&[Step], &[Step]) -> bool) -> Bubbles {
        let walks = self.walks.iter().enumerate();
        let own: Vec<(usize, &Walk)> = walks
            .filter(|(_, walk)| walk.haplotype == reference)
            .collect();
        let mut anchors: Vec<Option<Anchor>> = vec![None; self.lengths.len()];
        let mut places: Vec<Vec<u64>> = Vec::with_capacity(own.len());
        for (walk, (_, own)) in own.iter().enumerate() {
            let mut at = own.start;
            let mut starts = Vec::with_capacity(own.steps.len());
            for (step, order) in own.steps.iter().zip(0..) {
                starts.push(at);
                at += self.lengths[step.segment()];
                anchors[step.segment()].get_or_insert(Anchor {
                    walk,
                    order,
                    step: *step,
                });
            }
            places.push(starts);
        }
        let mut found = Finder::default();
        for walk in self.walks.iter().filter(|walk| walk.haplotype != reference) {
            found.follow(
                walk.haplotype,
                &Self::forward(&walk.steps, &anchors),
                &anchors,
            );
        }
        if self.walks.len() == own.len() {
            self.ways(&anchors, |from, to, way| {
                found.add(from.walk, [from.order, to.order], way);
            });
        }
        let names = own.iter().map(|(_, walk)| walk.contig.clone()).collect();
        let span = |walk: usize, ends: [u32; 2]| {
            let [from, to] = ends.map(|order| order as usize);
            let step = own[walk].1.steps[from];
            let start = places[walk][from] + self.lengths[step.segment()];
            Region::between(start, places[walk][to].max(start))
        };
        let unite = |(walk, [from, to]): Key, ways: Ways| {
            let inside = &own[walk].1.steps[from as usize + 1..to as usize];
            unite(ways, inside, &same)
        };
        found.finish(names, span, unite)
    }
}

/// The alleles between two steps of the walk of a reference, with their number of haplotypes.
type Ways = Vec<(Box<[Step]>, usize)>;
/// The walk of the reference and the two steps around a bubble.
type Key = (usize, [u32; 2]);

/// Makes one allele of the ways with the same bases. Also gives the allele of each way, or nothing
/// for a way that is the same as the reference.
fn unite(
    ways: Ways,
    reference: &[Step],
    same: impl Fn(&[Step], &[Step]) -> bool,
) -> (Ways, Vec<Option<usize>>) {
    let mut alleles: Ways = Vec::new();
    let of_way = ways.into_iter().map(|(steps, count)| {
        if same(&steps, reference) {
            return None;
        }
        let known = alleles.iter().position(|(other, _)| same(&steps, other));
        let at = known.unwrap_or_else(|| {
            alleles.push((steps, 0));
            alleles.len() - 1
        });
        alleles[at].1 += count;
        Some(at)
    });
    let of_way = of_way.collect();
    (alleles, of_way)
}

#[derive(Default)]
struct Followed {
    takes: Vec<([u32; 2], usize)>,
    covers: Vec<Cover>,
}

#[derive(Default)]
struct Finder {
    sites: HashMap<Key, Ways>,
    /// The alleles of each haplotype on each walk of the reference, and the parts it covers.
    takes: HashMap<(usize, usize), Followed>,
}

impl Finder {
    /// Adds an allele, and gives its place in its bubble.
    fn add(&mut self, walk: usize, ends: [u32; 2], steps: &[Step]) -> usize {
        let ways = self.sites.entry((walk, ends)).or_default();
        let known = ways.iter().position(|(way, _)| **way == *steps);
        let at = known.unwrap_or_else(|| {
            ways.push((steps.into(), 0));
            ways.len() - 1
        });
        ways[at].1 += 1;
        at
    }

    /// Follows a haplotype along the reference. A step back to an earlier segment of the reference
    /// is a part of the bubble around it.
    fn follow(&mut self, haplotype: usize, steps: &[Step], anchors: &[Option<Anchor>]) {
        let mut last: Option<(Anchor, usize)> = None;
        let mut cover: Option<(usize, Cover)> = None;
        for (index, step) in steps.iter().enumerate() {
            let Some(anchor) = anchors[step.segment()].filter(|anchor| anchor.step == *step) else {
                continue;
            };
            if let Some((before, at)) = last
                && before.walk == anchor.walk
            {
                if anchor.order <= before.order {
                    continue;
                }
                let between = &steps[at + 1..index];
                let ends = [before.order, anchor.order];
                if ends[1] > ends[0] + 1 || !between.is_empty() {
                    let allele = self.add(anchor.walk, ends, between);
                    let own = self.takes.entry((haplotype, anchor.walk)).or_default();
                    own.takes.push((ends, allele));
                }
                if let Some((_, [_, end])) = &mut cover {
                    *end = anchor.order;
                }
            } else {
                self.close(haplotype, cover.take());
                cover = Some((anchor.walk, [anchor.order; 2]));
            }
            last = Some((anchor, index));
        }
        self.close(haplotype, cover);
    }

    fn close(&mut self, haplotype: usize, cover: Option<(usize, Cover)>) {
        if let Some((walk, cover)) = cover {
            let own = self.takes.entry((haplotype, walk)).or_default();
            own.covers.push(cover);
        }
    }

    fn finish(
        self,
        names: Vec<String>,
        span: impl Fn(usize, [u32; 2]) -> Region,
        unite: impl Fn(Key, Ways) -> (Ways, Vec<Option<usize>>),
    ) -> Bubbles {
        let mut order: Vec<(Key, Ways)> = self.sites.into_iter().collect();
        // A larger bubble comes before the ones inside it.
        order.sort_unstable_by_key(|((walk, [from, to]), _)| (*walk, *from, Reverse(*to)));
        let mut contigs: Vec<(String, [usize; 2])> =
            names.into_iter().map(|name| (name, [0, 0])).collect();
        let mut sites = Vec::with_capacity(order.len());
        // The new place of each allele, after the ones with the most haplotypes came first.
        let mut moved: HashMap<Key, Vec<Option<usize>>> = HashMap::new();
        for ((walk, ends), ways) in order {
            let (ways, of_way) = unite((walk, ends), ways);
            let mut ranks: Vec<usize> = (0..ways.len()).collect();
            ranks.sort_by_key(|way| Reverse(ways[*way].1));
            let mut place = vec![0; ways.len()];
            for (rank, way) in ranks.iter().enumerate() {
                place[*way] = rank;
            }
            let mut alleles: Vec<(usize, Allele)> = ways
                .into_iter()
                .zip(&place)
                .map(|((steps, count), rank)| (*rank, Allele { steps, count }))
                .collect();
            alleles.sort_by_key(|(rank, _)| *rank);
            let of_way = of_way.into_iter().map(|way| way.map(|way| place[way]));
            moved.insert((walk, ends), of_way.collect());
            if alleles.is_empty() {
                continue;
            }
            let range = &mut contigs[walk].1;
            if range[1] == 0 {
                range[0] = sites.len();
            }
            range[1] = sites.len() + 1;
            sites.push(Site {
                span: span(walk, ends),
                ends,
                walk,
                alleles: alleles.into_iter().map(|(_, allele)| allele).collect(),
            });
        }
        let takes = self.takes.into_iter().map(|((haplotype, walk), followed)| {
            let mut takes: Vec<Take> = followed
                .takes
                .into_iter()
                .filter_map(|(ends, way)| {
                    let allele = moved[&(walk, ends)][way]?;
                    Some(Take { ends, allele })
                })
                .collect();
            takes.sort_unstable();
            ((haplotype, walk), (takes, followed.covers))
        });
        Bubbles {
            takes: takes.collect(),
            longest: sites.iter().map(|site| site.span.len()).max().unwrap_or(0),
            contigs,
            sites,
        }
    }
}

impl Bubbles {
    /// The bubbles of a contig that touch a region. A bubble without a base of the reference
    /// touches the bases next to it.
    pub fn within(&self, contig: &str, region: Region) -> impl Iterator<Item = &Site> {
        let ranges = self.contigs.iter().filter(move |(name, _)| name == contig);
        ranges.flat_map(move |(_, [first, last])| {
            let sites = &self.sites[*first..*last];
            let from = region.start().saturating_sub(self.longest);
            let first = sites.partition_point(|site| site.span.start() < from);
            let near = sites[first..]
                .iter()
                .take_while(move |site| site.span.start() <= region.end());
            near.filter(move |site| site.span.end() >= region.start())
        })
    }

    /// The allele of a haplotype at a bubble.
    pub fn call(&self, haplotype: usize, site: &Site) -> Call {
        let (takes, covers) = self.takes.get(&(haplotype, site.walk))?;
        let [from, to] = site.ends;
        covers
            .iter()
            .find(|[first, last]| *first <= from && to <= *last)?;
        // The alleles of a haplotype do not overlap, so the last one from here or before can be the
        // only one around the bubble.
        let after = takes.partition_point(|take| take.ends[0] <= from);
        match after.checked_sub(1).map(|index| takes[index]) {
            Some(take) if take.ends == site.ends => Some(take.allele + 1),
            Some(take) if take.ends[1] >= to => None,
            _ => Some(0),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Allele, Bubbles, Graph, Step, Walk};
    use crate::Region;

    /// Ways without bases are the same when they have the same steps.
    fn equal(one: &[Step], other: &[Step]) -> bool {
        one == other
    }

    /// Steps from words such as ">1>2<3", with the numbers of the segments.
    fn steps(words: &str) -> Vec<Step> {
        let starts = words.match_indices(['>', '<']);
        starts
            .map(|(at, side)| {
                let number = words[at + 1..].split(['>', '<']).next().unwrap();
                Step::new(number.parse().unwrap(), side == "<")
            })
            .collect()
    }

    fn walk(haplotype: usize, words: &str) -> Walk {
        Walk {
            haplotype,
            contig: "chr1".to_owned(),
            start: 100,
            steps: steps(words),
        }
    }

    /// Segments 0 to 4 are the reference with 10 bases each, and 5 to 7 are other ways.
    fn graph(walks: &[&str]) -> Graph {
        let mut graph = Graph {
            lengths: vec![10, 10, 10, 10, 10, 1, 500, 3],
            haplotypes: vec!["ref".to_owned()],
            references: vec![0],
            walks: vec![walk(0, ">0>1>2>3>4")],
            links: Vec::new(),
        };
        for (index, words) in walks.iter().enumerate() {
            graph.haplotypes.push(format!("h{}", index + 1));
            graph.walks.push(walk(index + 1, words));
        }
        graph
    }

    /// The segments of each allele and its count.
    type Alleles = Vec<(Vec<usize>, usize)>;

    /// The spans of the bubbles with their alleles.
    fn sites(bubbles: &Bubbles) -> Vec<(u64, u64, Alleles)> {
        let all = bubbles.within("chr1", Region::between(0, 1_000));
        let allele = |allele: &Allele| {
            let steps = allele.steps.iter().map(|step| step.segment());
            (steps.collect(), allele.count)
        };
        all.map(|site| {
            let alleles = site.alleles.iter().map(allele).collect();
            (site.span.start(), site.span.end(), alleles)
        })
        .collect()
    }

    fn calls(bubbles: &Bubbles, haplotypes: usize) -> Vec<Vec<Option<usize>>> {
        let all = bubbles.within("chr1", Region::between(0, 1_000));
        all.map(|site| {
            (1..=haplotypes)
                .map(|one| bubbles.call(one, site))
                .collect()
        })
        .collect()
    }

    #[test]
    fn steps_have_a_segment_and_a_strand() {
        let step = Step::new(7, true);
        assert_eq!((step.segment(), step.is_reverse()), (7, true));
        assert_eq!(step.flipped(), Step::new(7, false));
        assert!(!step.flipped().is_reverse());
        assert_eq!(steps(">1<12"), [Step::new(1, false), Step::new(12, true)]);
    }

    /// The first two haplotypes have other segments in place of 1, and the third one has none. The
    /// second one has an insertion between 3 and 4.
    #[test]
    fn haplotypes_make_bubbles() {
        let graph = graph(&[
            ">0>6>2>3>4",
            ">0>5>2>3>7>4",
            ">0>2>3>4",
            ">0>5>2>3>4",
            ">0>1>2>3>4",
        ]);
        let bubbles = graph.bubbles(0, equal);
        let first = vec![(vec![5], 2), (vec![6], 1), (vec![], 1)];
        assert_eq!(
            sites(&bubbles),
            [(110, 120, first), (140, 140, vec![(vec![7], 1)])]
        );
        assert_eq!(
            calls(&bubbles, 5),
            [
                [Some(2), Some(1), Some(3), Some(1), Some(0)],
                [Some(0), Some(1), Some(0), Some(0), Some(0)],
            ]
        );
        assert_eq!(graph.ends(0).get("chr1"), Some(&150));
        assert_eq!(graph.ends(1).get("chr1"), Some(&640));
    }

    /// Segment 5 has the bases of segment 1, and segment 7 those of segment 6. So the first
    /// haplotype is the reference, and the next three have one allele. It comes first, because it
    /// has more haplotypes than the way without a segment.
    #[test]
    fn ways_with_the_same_bases_are_one_allele() {
        let graph = graph(&[
            ">0>5>2>3>4",
            ">0>2>3>4",
            ">0>6>2>3>4",
            ">0>7>2>3>5>4",
            ">0>7>2>3>4",
            ">0>2>3>4",
            ">0>5>2>6>4",
        ]);
        let base = |step: &Step| match step.segment() {
            5 => 1,
            7 => 6,
            other => other,
        };
        let same = |one: &[Step], other: &[Step]| one.iter().map(base).eq(other.iter().map(base));
        let bubbles = graph.bubbles(0, same);
        assert_eq!(
            sites(&bubbles),
            [
                (110, 120, vec![(vec![6], 3), (vec![], 2)]),
                (130, 140, vec![(vec![6], 1)]),
                (140, 140, vec![(vec![5], 1)]),
            ]
        );
        assert_eq!(
            calls(&bubbles, 7),
            [
                [0, 2, 1, 1, 1, 2, 0].map(Some),
                [0, 0, 0, 0, 0, 0, 1].map(Some),
                [Some(0), Some(0), Some(0), Some(1), Some(0), Some(0), None],
            ]
        );
    }

    /// The reference passes segment 1 two times. A haplotype with the same steps has no bubble.
    #[test]
    fn copies_of_the_reference_are_no_bubble() {
        let mut graph = graph(&[">0>1>2>1>3>4", ">0>1>2>3>4"]);
        graph.walks[0].steps = steps(">0>1>2>1>3>4");
        let bubbles = graph.bubbles(0, equal);
        assert_eq!(sites(&bubbles), [(130, 140, vec![(vec![], 1)])]);
        assert_eq!(calls(&bubbles, 2), [[Some(0), Some(1)]]);
    }

    /// A haplotype without the bases of a small bubble has no allele there, and a haplotype that
    /// starts later has none either.
    #[test]
    fn bubbles_can_be_inside_others() {
        let graph = graph(&[">0>4", ">0>1>5>3>4", ">2>3>4", ">0>1>2>3>4", ">0>1>5>3"]);
        let bubbles = graph.bubbles(0, equal);
        assert_eq!(
            sites(&bubbles),
            [
                (110, 140, vec![(vec![], 1)]),
                (120, 130, vec![(vec![5], 2)]),
            ]
        );
        assert_eq!(
            calls(&bubbles, 5),
            [
                [Some(1), Some(0), None, Some(0), None],
                [None, Some(1), None, Some(0), Some(1)],
            ]
        );
    }

    /// A contig on the other strand gives the same bubbles, and an inversion is a bubble.
    #[test]
    fn strands_do_not_matter() {
        let graph = graph(&["<4<3<2<5<0", ">0>1<2>3>4"]);
        let bubbles = graph.bubbles(0, equal);
        assert_eq!(
            sites(&bubbles),
            [
                (110, 120, vec![(vec![5], 1)]),
                (120, 130, vec![(vec![2], 1)]),
            ]
        );
        assert_eq!(calls(&bubbles, 2), [[Some(1), Some(0)], [Some(0), Some(1)]]);
    }

    /// Two of the three segments are on the other strand, so the walk goes the other way.
    #[test]
    fn most_segments_give_the_direction_of_a_walk() {
        let bubbles = graph(&["<3>2<1"]).bubbles(0, equal);
        assert_eq!(sites(&bubbles), [(120, 130, vec![(vec![2], 1)])]);
    }

    /// A copy of earlier segments is a part of one bubble.
    #[test]
    fn copies_are_one_bubble() {
        let bubbles = graph(&[">0>1>2>1>2>3>4"]).bubbles(0, equal);
        assert_eq!(sites(&bubbles), [(130, 130, vec![(vec![1, 2], 1)])]);
    }

    /// Walks on two contigs and walks in parts have their own bubbles and covers.
    #[test]
    fn walks_can_be_parts() {
        let mut graph = graph(&[">0>5>2"]);
        graph.walks[0].steps = steps(">0>1>2");
        graph.walks.push(Walk {
            contig: "chr2".to_owned(),
            start: 0,
            ..walk(0, ">3>4>6")
        });
        // One walk goes from chr1 to chr2, and it has no bubble between them.
        graph.walks.push(walk(2, ">1>2>3>6"));
        graph.haplotypes.push("h2".to_owned());
        let bubbles = graph.bubbles(0, equal);
        assert_eq!(sites(&bubbles), [(110, 120, vec![(vec![5], 1)])]);
        assert_eq!(calls(&bubbles, 2), [[Some(1), None]]);
        let whole = Region::between(0, 1_000);
        let other: Vec<_> = bubbles.within("chr2", whole).collect();
        assert_eq!(other.len(), 1);
        assert_eq!(other[0].span, Region::between(10, 20));
        assert_eq!(bubbles.call(2, other[0]), Some(1));
        assert_eq!(bubbles.call(1, other[0]), None);
        assert_eq!(bubbles.within("chr3", whole).count(), 0);
    }

    /// A region has the bubbles that touch it, also a long one that starts far before it.
    #[test]
    fn regions_have_their_bubbles() {
        let bubbles = graph(&[">0>4", ">0>1>5>3>7>4"]).bubbles(0, equal);
        let count = |start, end| {
            let region = Region::between(start, end);
            bubbles.within("chr1", region).count()
        };
        assert_eq!(count(0, 1_000), 3);
        assert_eq!((count(0, 109), count(0, 110)), (0, 1));
        assert_eq!((count(115, 119), count(115, 120)), (1, 2));
        assert_eq!((count(131, 139), count(141, 200)), (1, 0));
        assert_eq!(count(140, 141), 2);
    }

    /// Without walks of haplotypes, the ways come from the links.
    #[test]
    fn links_give_the_ways_of_a_graph_without_haplotypes() {
        let mut graph = graph(&[]);
        let link = |words: &str| {
            let two = steps(words);
            (two[0], two[1])
        };
        let words = [
            ">0>1", ">1>2", ">2>3", ">3>4", ">0>5", ">5>2", ">1>3", ">3>6", "<4<7", ">6>7",
        ];
        graph.links = words.map(link).to_vec();
        let bubbles = graph.bubbles(0, equal);
        assert_eq!(
            sites(&bubbles),
            [
                (110, 120, vec![(vec![5], 1)]),
                (120, 130, vec![(vec![], 1)]),
                (140, 140, vec![(vec![6, 7], 1)]),
            ]
        );
        // A loop does not go on without an end. A way back to the same place of the reference or to
        // an earlier one is no bubble, and neither is a way that has the reference reversed.
        let more = [">6>6", ">7>6", ">6>3", ">6>1", ">1<2", "<2>3"];
        graph.links.extend(more.map(link));
        assert_eq!(sites(&graph.bubbles(0, equal)), sites(&bubbles));
    }

    /// The links between two contigs of the reference make no bubble.
    #[test]
    fn links_between_contigs_are_no_ways() {
        let mut graph = graph(&[]);
        graph.walks[0].steps = steps(">0>1");
        graph.walks.push(Walk {
            contig: "chr2".to_owned(),
            ..walk(0, ">2>3>4")
        });
        let link = |words: &str| {
            let two = steps(words);
            (two[0], two[1])
        };
        graph.links = [">0>5", ">5>4", ">2>5"].map(link).to_vec();
        let bubbles = graph.bubbles(0, equal);
        assert_eq!(sites(&bubbles), []);
        let other = bubbles.within("chr2", Region::between(0, 1_000));
        assert_eq!(other.count(), 1);
    }

    /// A tangle of links gives a limited number of ways.
    #[test]
    fn tangles_have_a_limit() {
        let mut graph = graph(&[]);
        graph.lengths.extend([1; 20]);
        let segment = |number| Step::new(number, false);
        // Ten pairs of segments, and each of a pair leads to both of the next pair.
        for layer in 0..9 {
            for from in 0..2 {
                for to in 0..2 {
                    let pair = (segment(8 + 2 * layer + from), segment(10 + 2 * layer + to));
                    graph.links.push(pair);
                }
            }
        }
        for side in 0..2 {
            graph.links.push((segment(0), segment(8 + side)));
            graph.links.push((segment(26 + side), segment(1)));
        }
        let bubbles = graph.bubbles(0, equal);
        assert_eq!(sites(&bubbles)[0].2.len(), super::WAYS);
    }

    /// A way through a graph has 100 segments or fewer.
    #[test]
    fn long_ways_have_a_limit() {
        let ways = |count: u32| {
            let mut graph = graph(&[]);
            graph.lengths.extend(vec![1; count as usize]);
            let segment = |number| Step::new(number, false);
            let chain = (0..count - 1).map(|index| (segment(8 + index), segment(9 + index)));
            graph.links = chain.collect();
            graph.links.push((segment(0), segment(8)));
            graph.links.push((segment(7 + count), segment(1)));
            sites(&graph.bubbles(0, equal)).len()
        };
        assert_eq!((ways(100), ways(101)), (1, 0));
    }

    #[test]
    fn empty_graphs_have_no_bubbles() {
        let bubbles = Graph::default().bubbles(0, equal);
        assert_eq!(bubbles, Bubbles::default());
        assert_eq!(sites(&graph(&[""]).bubbles(0, equal)), []);
    }

    /// A link to the next segment of the reference is no way, so it takes none of the places of
    /// the ways.
    #[test]
    fn links_along_the_reference_do_not_count_to_the_limit_of_ways() {
        let mut graph = graph(&[]);
        graph.lengths.extend([1; super::WAYS]);
        let segment = |number| Step::new(number, false);
        graph.links.push((segment(0), segment(1)));
        for way in 0..super::WAYS as u32 {
            graph.links.push((segment(0), segment(8 + way)));
            graph.links.push((segment(8 + way), segment(1)));
        }
        let bubbles = graph.bubbles(0, equal);
        assert_eq!(sites(&bubbles)[0].2.len(), super::WAYS);
    }
}
