//! The parts of a sequence that are alike, for a dot plot of the sequence against itself. The
//! search finds the words that the sequence has at two places. Words that follow each other at the
//! same distance make one part, also with some other bases between them.

use std::cmp::Reverse;
use std::collections::HashMap;

use crate::Region;
use crate::dotplot::{Hit, Plot, Sequence};

/// The most pairs of words that the search looks at. A sequence of tandem repeats has the same word
/// at a great number of places.
const PAIRS: usize = 20_000_000;
/// The most pairs of parts in an answer. The longest ones stay.
const MOST: usize = 20_000;

/// Two parts of a sequence that are alike. The first part does not start after the second one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Alike {
    pub first: Region,
    pub second: Region,
    /// True when the second part is like the reverse complement of the first one.
    pub reverse: bool,
    /// The number of bases that are the same in the two parts.
    pub matches: u64,
}

/// The numbers of a search, which follow the length of the sequence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Plan {
    /// The bases of a word. A long sequence needs long words, because it has each short word at
    /// two places by chance.
    word: usize,
    /// The most bases from one word to the next word of a part.
    gap: usize,
    /// The least bases of a part. A shorter part would be too small to see in the plot.
    least: usize,
    /// The most places before a word that the search compares it with.
    links: usize,
}

impl Plan {
    fn of(length: usize) -> Self {
        let word = match length {
            0..=2_000 => 10,
            2_001..=20_000 => 12,
            20_001..=200_000 => 16,
            _ => 20,
        };
        Self {
            word,
            gap: 5 * word,
            least: (2 * word).max(length / 1_000),
            links: (PAIRS / length.max(1)).max(1),
        }
    }
}

/// The number of a base, so that the numbers of a base and of its complement have the sum 3.
fn code(base: u8) -> Option<u64> {
    match base.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// The word that starts at each base, as a number, and the number of its reverse complement. A
/// place has nothing when the word has another letter than the four bases.
fn words(bases: &[u8], size: usize) -> Vec<Option<(u64, u64)>> {
    let count = (bases.len() + 1).saturating_sub(size);
    let mut found = vec![None; count];
    let top = 2 * (size as u32 - 1);
    let mask = (1_u64 << (2 * size as u32)) - 1;
    let (mut forward, mut reverse, mut run) = (0, 0, 0);
    for (at, base) in bases.iter().enumerate() {
        let Some(code) = code(*base) else {
            run = 0;
            continue;
        };
        forward = ((forward << 2) + code) & mask;
        reverse = (reverse >> 2) + ((3 - code) << top);
        run += 1;
        if run >= size {
            found[at + 1 - size] = Some((forward, reverse));
        }
    }
    found
}

/// The words of a part that the search has found up to now, from the first to the last one.
#[derive(Debug, Clone, Copy)]
struct Run {
    first: usize,
    last: usize,
}

/// Adds a word to the run at its distance. A run that is too far from the word ends, and the word
/// starts a new one.
fn extend(run: &mut Option<Run>, at: usize, gap: usize) -> Option<Run> {
    match run {
        Some(run) if at - run.last <= gap => {
            run.last = at;
            None
        }
        _ => run.replace(Run {
            first: at,
            last: at,
        }),
    }
}

fn region(start: usize, end: usize) -> Region {
    Region::between(start as u64, end as u64)
}

/// The bases that two parts of the same length have in common. The second part turns around when
/// `reverse` is true.
fn common(bases: &[u8], first: Region, second: Region, reverse: bool) -> u64 {
    let part = |region: Region| &bases[region.start() as usize..region.end() as usize];
    let same = |(a, b): (Option<u64>, Option<u64>)| a.is_some() && a == b;
    let one = part(first).iter().map(|base| code(*base));
    let count = if reverse {
        let turned = part(second).iter().rev();
        one.zip(turned.map(|base| code(*base).map(|code| 3 - code)))
            .filter(|pair| same(*pair))
            .count()
    } else {
        one.zip(part(second).iter().map(|base| code(*base)))
            .filter(|pair| same(*pair))
            .count()
    };
    count as u64
}

/// The pairs of parts of a sequence that are alike, the longest first. The whole sequence is not a
/// pair with itself.
pub fn alike(bases: &[u8]) -> Vec<Alike> {
    let plan = Plan::of(bases.len());
    let words = words(bases, plan.word);
    let mut found = Vec::new();
    // Each run is at one distance between two places for the same strand. For the reverse strand,
    // it is at one sum of two places.
    let mut same: Vec<Option<Run>> = vec![None; bases.len()];
    let mut turned: Vec<Option<Run>> = vec![None; 2 * bases.len()];
    let mut add = |run: Option<Run>, line: usize, reverse: bool| {
        let Some(run) = run else {
            return;
        };
        let length = run.last - run.first + plan.word;
        if length < plan.least {
            return;
        }
        let second = region(run.first, run.first + length);
        let start = if reverse {
            line - run.last
        } else {
            run.first - line
        };
        let first = region(start, start + length);
        found.push(Alike {
            first,
            second,
            reverse,
            matches: common(bases, first, second, reverse),
        });
    };
    // The newest place of each word, and the place of the same word before each place.
    let mut newest: HashMap<u64, usize> = HashMap::new();
    let mut before: Vec<Option<usize>> = vec![None; words.len()];
    for (at, word) in words.iter().enumerate() {
        let Some((forward, reverse)) = word else {
            continue;
        };
        before[at] = newest.insert(*forward, at);
        let mut place = before[at];
        for _ in 0..plan.links {
            let Some(there) = place else {
                break;
            };
            let line = at - there;
            add(extend(&mut same[line], at, plan.gap), line, false);
            place = before[there];
        }
        let mut place = newest.get(reverse).copied();
        for _ in 0..plan.links {
            let Some(there) = place else {
                break;
            };
            let line = at + there;
            add(extend(&mut turned[line], at, plan.gap), line, true);
            place = before[there];
        }
    }
    for (line, run) in same.into_iter().enumerate() {
        add(run, line, false);
    }
    for (line, run) in turned.into_iter().enumerate() {
        add(run, line, true);
    }
    found.sort_by_key(|pair| {
        let start = (pair.first.start(), pair.second.start());
        (Reverse(pair.first.len()), start, pair.reverse)
    });
    found.truncate(MOST);
    found
}

/// The dot plot of a sequence against itself, with the sequence on both axes. The long line is the
/// sequence itself. Each pair of parts shows on both sides of it.
pub fn plot(name: &str, bases: &[u8]) -> Plot {
    let length = bases.len() as u64;
    let sequence = Sequence {
        name: name.to_owned(),
        length,
        offset: 0,
    };
    let hit = |on_query: Region, on_target: Region, reverse, matches| Hit {
        query: 0,
        target: 0,
        on_query,
        on_target,
        reverse,
        matches,
        block: on_target.len(),
        mapq: None,
        kind: None,
    };
    let whole = Region::between(0, length);
    let mut hits = vec![hit(whole, whole, false, common(bases, whole, whole, false))];
    for pair in alike(bases) {
        hits.push(hit(pair.first, pair.second, pair.reverse, pair.matches));
        hits.push(hit(pair.second, pair.first, pair.reverse, pair.matches));
    }
    Plot {
        targets: vec![sequence.clone()],
        queries: vec![sequence],
        hits,
    }
}

#[cfg(test)]
mod tests {
    use super::{Alike, Plan, alike, plot, words};
    use crate::Region;
    use crate::codon::complement;

    /// Bases without repeats, which are always the same for a seed.
    fn mixed(seed: u64, count: usize) -> Vec<u8> {
        let mut state = seed;
        (0..count)
            .map(|_| {
                state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                b"ACGT"[(state >> 60) as usize & 3]
            })
            .collect()
    }

    fn turned(bases: &[u8]) -> Vec<u8> {
        bases.iter().rev().map(|base| complement(*base)).collect()
    }

    fn pair(first: (u64, u64), second: (u64, u64), reverse: bool, matches: u64) -> Alike {
        Alike {
            first: Region::between(first.0, first.1),
            second: Region::between(second.0, second.1),
            reverse,
            matches,
        }
    }

    #[test]
    fn copies_on_both_strands_are_alike() {
        let part = mixed(1, 100);
        let bases = [
            mixed(2, 200),
            part.clone(),
            mixed(3, 150),
            part.to_ascii_lowercase(),
            mixed(4, 50),
            turned(&part),
            mixed(5, 30),
        ]
        .concat();
        // The bases next to a copy can be the same by chance, which makes a part longer.
        let near = |found: &Alike, wanted: &Alike| {
            let close = |a: Region, b: Region| {
                a.start().abs_diff(b.start()) <= 3 && a.end().abs_diff(b.end()) <= 3
            };
            found.reverse == wanted.reverse
                && close(found.first, wanted.first)
                && close(found.second, wanted.second)
        };
        let found = alike(&bases);
        let wanted = [
            pair((200, 300), (450, 550), false, 100),
            pair((200, 300), (600, 700), true, 100),
            pair((450, 550), (600, 700), true, 100),
        ];
        assert_eq!(found.len(), 3, "{found:?}");
        for pair in wanted {
            let one = found.iter().find(|found| near(found, &pair));
            assert!(one.is_some_and(|one| one.matches >= 100), "{pair:?}");
        }
    }

    /// A copy with some other bases is one part, and its matches leave these bases out.
    #[test]
    fn copies_with_changes_are_one_part() {
        let part = mixed(6, 120);
        let mut copy = part.clone();
        for at in [30, 60, 90] {
            copy[at] = complement(copy[at]);
        }
        let bases = [part, mixed(7, 80), copy].concat();
        let found = alike(&bases);
        assert_eq!(found, [pair((0, 120), (200, 320), false, 117)]);
    }

    /// The least length of a part is 20 bases in a short sequence.
    #[test]
    fn copies_under_the_least_length_do_not_show() {
        let copies = |length: usize| {
            let part = mixed(17, length);
            // The bases next to the two copies differ, so the copies have clear ends.
            let first = [b"A".to_vec(), part.clone(), b"A".to_vec()].concat();
            let second = [b"C".to_vec(), part, b"C".to_vec()].concat();
            let bases = [
                mixed(18, 100),
                first,
                mixed(19, 100),
                second,
                mixed(20, 100),
            ];
            alike(&bases.concat()).len()
        };
        assert_eq!((copies(20), copies(19)), (1, 0));
    }

    /// Words that are too far from each other make two parts, also at the same distance.
    #[test]
    fn a_wide_gap_ends_a_part() {
        let (one, two) = (mixed(8, 60), mixed(9, 60));
        let lengths = |gap: usize| -> Vec<u64> {
            let first = [one.clone(), mixed(10, gap), two.clone()].concat();
            let copy = [one.clone(), mixed(12, gap), two.clone()].concat();
            let bases = [first, mixed(11, 30), copy].concat();
            alike(&bases).iter().map(|pair| pair.first.len()).collect()
        };
        // The search joins words up to 50 bases from each other. The first word after a gap starts
        // 10 bases and the gap after the last word before it.
        assert_eq!(lengths(40), [160]);
        let split = lengths(44);
        assert_eq!(split.len(), 2, "{split:?}");
        assert!(
            split.iter().all(|length| (60..64).contains(length)),
            "{split:?}"
        );
    }

    /// A tandem repeat is alike at each distance that is a number of its periods.
    #[test]
    fn tandem_repeats_are_alike_at_each_period() {
        let unit = mixed(13, 40);
        let bases = [mixed(14, 60), unit.repeat(5), mixed(15, 60)].concat();
        let found = alike(&bases);
        let mut distances: Vec<u64> = found
            .iter()
            .map(|pair| pair.second.start() - pair.first.start())
            .collect();
        distances.sort_unstable();
        assert_eq!(distances, [40, 80, 120, 160]);
        assert!(found.iter().all(|pair| !pair.reverse));
        assert!(found[0].first.len() >= 160, "the longest part is first");
    }

    #[test]
    fn sequences_without_copies_have_no_parts() {
        assert_eq!(alike(&mixed(16, 1_500)), []);
        assert_eq!(alike(&vec![b'N'; 500]), []);
        for short in [&b""[..], b"A", b"ACGTACGTA"] {
            assert_eq!(alike(short), []);
        }
    }

    /// One base again and again has the same word at all places. The work stays in its limit.
    #[test]
    fn long_runs_of_one_base_end_in_time() {
        let found = alike(&vec![b'A'; 30_000]);
        assert!(!found.is_empty() && found.len() <= super::MOST);
        assert!(found.iter().all(|pair| pair.matches == pair.first.len()));
    }

    #[test]
    fn words_have_the_number_of_their_reverse_complement() {
        let bases = b"ACGTTNGCAAC";
        let found = words(bases, 4);
        assert_eq!(found.len(), 8);
        // ACGT is its own reverse complement, and CGTT turns into AACG.
        assert_eq!(found[0], Some((0b00_01_10_11, 0b00_01_10_11)));
        assert_eq!(found[1], Some((0b01_10_11_11, 0b00_00_01_10)));
        assert!(found[2..6].iter().all(Option::is_none));
        assert_eq!(found[6], Some((0b10_01_00_00, 0b11_11_10_01)));
        assert_eq!(found[7], Some((0b01_00_00_01, 0b10_11_11_10)));
    }

    #[test]
    fn plans_follow_the_length() {
        let plan = |length| {
            let plan = Plan::of(length);
            (plan.word, plan.gap, plan.least, plan.links)
        };
        assert_eq!(plan(0), (10, 50, 20, 20_000_000));
        assert_eq!(plan(2_000), (10, 50, 20, 10_000));
        assert_eq!(plan(2_001).0, 12);
        assert_eq!(plan(20_000), (12, 60, 24, 1_000));
        assert_eq!(plan(200_000), (16, 80, 200, 100));
        assert_eq!(plan(500_000), (20, 100, 500, 40));
        assert_eq!(plan(100_000_000).3, 1);
    }

    /// The sequence is on both axes. Each pair of parts shows two times, one time on each side of
    /// the line of the sequence itself.
    #[test]
    fn plots_have_each_pair_on_both_sides() {
        let part = mixed(6, 120);
        let bases = [part.clone(), mixed(7, 80), part].concat();
        let plot = plot("chr1:1-320", &bases);
        assert_eq!((plot.targets.len(), plot.queries.len()), (1, 1));
        assert_eq!(plot.targets, plot.queries);
        assert_eq!(plot.targets[0].length, 320);
        let places: Vec<_> = plot
            .hits
            .iter()
            .map(|hit| {
                (
                    hit.on_query.start(),
                    hit.on_target.start(),
                    hit.matches,
                    hit.block,
                )
            })
            .collect();
        assert_eq!(
            places,
            [(0, 0, 320, 320), (0, 200, 120, 120), (200, 0, 120, 120)]
        );
    }
}
