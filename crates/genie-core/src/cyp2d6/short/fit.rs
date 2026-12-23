//! The alleles of the copies of a gene that explain short reads. A read can come from any copy of
//! the gene or of its pseudogene, so the copies have to explain all fragments together. The number
//! of copies with each change first gives the alleles that are possible. Then the whole fragments
//! show which changes stand on the same copy.

use super::counts::Structure;
use super::sights::{Column, Columns, Sight, Sights};
use crate::star::{Definition, Gene};

/// The logarithm of how much more often a fragment has the base of its own gene at a telling place.
const TELLS: f64 = 3.5;
const MOST_TELLS: f64 = 12.0;
/// The chance of a fragment that fits no copy.
const STRANGE: f64 = 1e-3;
const STRANGE_FRAGMENT: f64 = 1e-12;
/// The cost of a pseudogene with the base of the gene, or with a change. Many people have such a
/// pseudogene at the first kind of places.
const COMMON: f64 = 1.5;
const RARE: f64 = 4.0;
/// The cost of a change that a copy has beside those of its allele: one that a form of the allele
/// has, another one that does not alter the protein, and one that alters it.
const OPTIONAL: f64 = 0.1;
const SILENT: f64 = 0.3;
const EXTRA: f64 = 16.0;
/// A change with a worse score than this is on no copy.
const LEAST_CHANGE: f64 = -12.0;
/// An allele with a worse score than this is on no copy.
const LEAST_ALLELE: f64 = -25.0;
/// The most ways to give each copy an allele, and the most ways that the fragments compare.
const MOST_WAYS: usize = 60_000;
const MOST_COMPARED: usize = 40;
/// The worst score next to the best one of a way that the fragments compare.
const WORSE: f64 = 12.0;
const ROUNDS: usize = 16;
/// The worst score next to the best one of a way that starts again with the best pseudogenes.
const LEAST_AGAIN: f64 = 150.0;
/// The most neighboring changes that two copies exchange at once.
const MOST_MOVED: usize = 12;
/// How much better a change has to be.
const LEAST_GAIN: f64 = 1e-6;
/// A fragment is not explained when its chance is this small against the best one. A column with a
/// few of them can have wrong texts.
const BAD: f64 = 0.02;
const FEW: usize = 2;

/// A gene in a sample with some copies.
pub(super) struct Model<'a> {
    pub(super) gene: &'a Gene,
    pub(super) columns: &'a Columns,
    pub(super) sights: &'a Sights,
    /// The columns that tell the gene from the pseudogene.
    pub(super) telling: &'a [usize],
    /// Whether some pseudogenes often have the base of the gene in a column, or the gene that of
    /// the pseudogene.
    pub(super) is_common: &'a [bool],
    pub(super) structure: &'a Structure,
}

/// Alleles for the copies of a gene.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Way {
    /// The allele of each copy.
    pub(super) alleles: Vec<usize>,
    /// The changes of each copy, and then those of each hybrid.
    pub(super) changes: Vec<Vec<usize>>,
    pub(super) score: f64,
}

/// The changes of an allele: the ones that it has, and the ones that a form of it can have.
struct Own {
    allele: usize,
    has: Vec<usize>,
    may: Vec<usize>,
    /// The changes of each of its subvariants.
    forms: Vec<Vec<usize>>,
}

/// A copy with the chance of each fragment to come from it.
#[derive(Clone)]
struct Copy {
    texts: Vec<usize>,
    chances: Vec<f64>,
}

/// All copies, as far as the fragments place their changes: those of the gene, then the hybrids,
/// then the pseudogenes.
#[derive(Clone)]
struct State {
    copies: Vec<Copy>,
    /// The chance of each fragment, for all copies together.
    sums: Vec<f64>,
}

/// The cost of each text of a copy in each column. A text that it cannot have costs `NEVER`.
type Prices = Vec<Vec<f64>>;

const NEVER: f64 = f64::INFINITY;

/// Copies that get other texts in some columns, and how much better that is.
#[derive(Default)]
struct Moved {
    gain: f64,
    texts: Vec<(usize, usize, usize)>,
}

impl Model<'_> {
    /// The copies that have the bases of the gene in a column: all whole ones and some hybrids.
    fn genes(&self, column: &Column) -> usize {
        let hybrids = self.structure.hybrids.iter();
        let hybrids = hybrids.filter(|one| (column.region.start() >= one.at) == one.is_gene_last);
        self.structure.genes + hybrids.count()
    }

    /// How much more likely each fragment comes from the gene, from the telling columns.
    fn origins(&self) -> Vec<f64> {
        let mut found = vec![0.0; self.sights.fragments];
        for &column in self.telling {
            for sight in &self.sights.rows[column] {
                found[sight.fragment] += self.tells(column, sight.text);
            }
        }
        found
    }

    fn tells(&self, column: usize, text: usize) -> f64 {
        match text {
            0 => TELLS,
            _ if text == self.columns.all[column].other => -TELLS,
            _ => 0.0,
        }
    }

    fn cost(&self, column: usize) -> f64 {
        if self.is_common[column] { COMMON } else { RARE }
    }

    /// The score of each number of copies with a text in a column, from 0. The best one has 0.
    fn counts(&self, origins: &[f64], column: usize, text: usize) -> Vec<f64> {
        let own = &self.columns.all[column];
        let (genes, pseudogenes) = (self.genes(own), self.structure.pseudogenes);
        let others = self.structure.copies() - genes;
        let all = self.structure.copies() as f64;
        let is_telling = self.telling.contains(&column);
        let seen: Vec<[f64; 4]> = self.sights.rows[column]
            .iter()
            .map(|sight| {
                let mut origin = origins[sight.fragment];
                if is_telling {
                    origin -= self.tells(column, sight.text);
                }
                let origin = origin.clamp(-MOST_TELLS, MOST_TELLS).exp();
                let own = |text: usize| sight.chance(text) * origin / (origin + 1.0);
                // A copy of the gene with any other text does not have this one.
                let without = if sight.text == text {
                    own(0)
                } else {
                    own(sight.text)
                };
                let other = sight.chance(self.columns.all[column].other) / (origin + 1.0);
                let changed = if self.columns.all[column].other == text {
                    0
                } else {
                    text
                };
                let changed = sight.chance(changed) / (origin + 1.0);
                [without, own(text), other, changed]
            })
            .collect();
        let score = |count: usize, changed: usize| {
            let parts = [genes - count, count, others - changed, changed].map(|part| part as f64);
            let chance = |seen: &[f64; 4]| {
                let parts = parts.iter().zip(seen);
                let sum: f64 = parts.map(|(part, chance)| part * chance).sum();
                (sum / all + STRANGE).ln()
            };
            seen.iter().map(chance).sum::<f64>() - changed as f64 * self.cost(column)
        };
        let mut found: Vec<f64> = (0..=genes)
            .map(|count| {
                let scores = (0..=pseudogenes.min(others)).map(|changed| score(count, changed));
                scores.fold(f64::NEG_INFINITY, f64::max)
            })
            .collect();
        let best = found.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        for score in &mut found {
            *score -= best;
        }
        found
    }

    /// The score of each number of copies with each change.
    pub(super) fn all_counts(&self) -> Vec<Vec<f64>> {
        let origins = self.origins();
        let changes = self.columns.changes.iter();
        changes
            .map(|place| match place {
                Some((column, text)) => self.counts(&origins, *column, *text),
                None => vec![0.0; self.structure.genes + 1],
            })
            .collect()
    }

    /// The alleles that names use, with their changes.
    fn alleles(&self) -> Vec<Own> {
        let changes = |allele: usize| match &self.gene.alleles[allele].definition {
            Definition::Changes { has, may } => Some((has.clone(), may.clone())),
            Definition::Structure | Definition::Missing => None,
        };
        let mains = self.gene.mains().into_iter();
        mains
            .filter_map(|allele| {
                let (has, mut may) = changes(allele)?;
                let forms = self.gene.subvariants(allele).into_iter();
                let forms: Vec<Vec<usize>> = forms
                    .filter_map(|form| changes(form).map(|(has, _)| has))
                    .collect();
                may.extend(forms.iter().flatten());
                may.sort_unstable();
                may.dedup();
                may.retain(|change| !has.contains(change));
                Some(Own {
                    allele,
                    has,
                    may,
                    forms,
                })
            })
            .collect()
    }

    fn extra(&self, change: usize) -> f64 {
        if change >= self.gene.changes.len() {
            // A change that no allele has costs the same for all alleles.
            0.0
        } else if self.gene.silent.contains(&change) {
            SILENT
        } else {
            EXTRA
        }
    }

    /// The best ways to give each copy an allele, from the number of copies with each change.
    fn ways(&self, counts: &[Vec<f64>], alleles: &[Own]) -> Vec<Vec<usize>> {
        let copies = self.structure.genes;
        let some = |change: &usize| {
            let scores = counts[*change].iter().skip(1);
            scores.copied().fold(f64::NEG_INFINITY, f64::max).min(0.0)
        };
        let mut possible: Vec<(usize, f64)> = (0..alleles.len())
            .map(|own| (own, alleles[own].has.iter().map(some).sum()))
            .filter(|(_, score)| *score > LEAST_ALLELE)
            .collect();
        possible.sort_by(|one, two| two.1.total_cmp(&one.1));
        while ways(possible.len(), copies) > MOST_WAYS {
            possible.pop();
        }
        let mut possible: Vec<usize> = possible.into_iter().map(|(own, _)| own).collect();
        possible.sort_unstable();
        // The best score with a change on at least some copies, and on at most some others. More
        // copies than that need an extra change.
        let table: Vec<Vec<Vec<f64>>> = (0..self.gene.changes.len())
            .map(|change| {
                let scores = &counts[change];
                let free = scores.len().saturating_sub(copies + 1);
                let extra = self.extra(change);
                let best = |least: usize, most: usize| {
                    let scores = scores.iter().enumerate().skip(least);
                    let scores = scores.map(|(count, score)| {
                        score - extra * count.saturating_sub(most + free) as f64
                    });
                    scores.fold(f64::NEG_INFINITY, f64::max)
                };
                let row = |least| {
                    (0..=copies)
                        .map(|most| best(least, most.max(least)))
                        .collect()
                };
                (0..=copies).map(row).collect()
            })
            .collect();
        let mut found: Vec<(Vec<usize>, f64)> = Vec::new();
        let mut way = vec![0; copies];
        loop {
            let mut has = vec![(0, 0); table.len()];
            for &own in &way {
                let own = &alleles[possible[own]];
                for &change in &own.has {
                    has[change].0 += 1;
                    has[change].1 += 1;
                }
                for &change in &own.may {
                    has[change].1 += 1;
                }
            }
            let scores = table.iter().zip(has);
            let score = scores
                .map(|(table, (least, most))| table[least][most])
                .sum();
            found.push((way.iter().map(|own| possible[*own]).collect(), score));
            // The next way in the order of the alleles.
            let Some(place) = way.iter().rposition(|own| own + 1 < possible.len()) else {
                break;
            };
            let next = way[place] + 1;
            way[place..].fill(next);
        }
        found.sort_by(|one, two| two.1.total_cmp(&one.1));
        let best = found[0].1;
        found.retain(|(_, score)| score + WORSE > best);
        found.truncate(MOST_COMPARED);
        found.into_iter().map(|(way, _)| way).collect()
    }

    /// The chance of each fragment to come from a copy with some texts.
    fn chances(&self, texts: &[usize]) -> Vec<f64> {
        let mut found = vec![1.0; self.sights.fragments];
        for (row, text) in self.sights.rows.iter().zip(texts) {
            for sight in row {
                found[sight.fragment] *= sight.chance(*text);
            }
        }
        found
    }

    fn score(&self, chance: f64) -> f64 {
        (chance / self.structure.copies() as f64 + STRANGE_FRAGMENT).ln()
    }

    /// Whether a copy has the bases of the gene in a column.
    fn is_gene(&self, copy: usize, column: usize) -> bool {
        let Some(other) = copy.checked_sub(self.structure.genes) else {
            return true;
        };
        self.structure.hybrids.get(other).is_some_and(|one| {
            (self.columns.all[column].region.start() >= one.at) == one.is_gene_last
        })
    }

    /// The texts of a copy without changes.
    fn usual(&self, copy: usize) -> Vec<usize> {
        let columns = self.columns.all.iter().enumerate();
        columns
            .map(|(column, own)| {
                if self.is_gene(copy, column) {
                    0
                } else {
                    own.other
                }
            })
            .collect()
    }

    /// What the texts of a copy cost. A copy of the gene has an allele.
    fn prices(&self, copy: usize, own: Option<&Own>) -> Prices {
        let columns = self.columns.all.iter().enumerate();
        let mut prices: Prices = columns
            .map(|(column, own)| {
                let usual = if self.is_gene(copy, column) {
                    0
                } else {
                    own.other
                };
                let price = |text| {
                    if text == usual {
                        0.0
                    } else {
                        self.cost(column)
                    }
                };
                (0..own.texts.len()).map(price).collect()
            })
            .collect();
        for (change, place) in self.columns.changes.iter().enumerate() {
            if let Some((column, text)) = place.filter(|(column, _)| self.is_gene(copy, *column)) {
                prices[column][text] = match own {
                    Some(own) if !own.may.contains(&change) => self.extra(change),
                    _ => OPTIONAL,
                };
            }
        }
        for change in own.iter().flat_map(|own| &own.has) {
            if let Some((column, text)) = self.columns.changes[*change] {
                prices[column].fill(NEVER);
                prices[column][text] = 0.0;
            }
        }
        prices
    }

    /// The alleles and changes of the copies that explain the reads, the best ones first.
    pub(super) fn fits(&self) -> Vec<Way> {
        let counts = self.all_counts();
        let alleles = self.alleles();
        let is_possible: Vec<bool> = counts
            .iter()
            .map(|scores| scores.iter().skip(1).any(|score| *score > LEAST_CHANGE))
            .collect();
        let ways = self.ways(&counts, &alleles);
        let owns = |way: &[usize]| -> Vec<Option<&Own>> {
            let copies = 0..self.structure.copies();
            copies
                .map(|copy| way.get(copy).map(|own| &alleles[*own]))
                .collect()
        };
        let genes = self.structure.genes + self.structure.hybrids.len();
        let mut fitted: Vec<(State, f64)> = Vec::new();
        for way in &ways {
            let own = owns(way);
            let before = fitted.last().map(|(state, _)| &state.copies[genes..]);
            let mut state = self.state(&own, before);
            let score = self.improve(&mut state, &own, &is_possible);
            fitted.push((state, score));
        }
        // The pseudogenes of the best way can be better for the others too.
        let best = fitted.iter().max_by(|one, two| one.1.total_cmp(&two.1));
        let most = best.map_or(0.0, |(_, score)| *score);
        let best = best.map_or(Vec::new(), |(state, _)| state.copies[genes..].to_vec());
        let mut found = Vec::new();
        for (way, (mut state, mut score)) in ways.iter().zip(fitted) {
            let own = owns(way);
            let texts = |copies: &[Copy]| -> Vec<Vec<usize>> {
                copies.iter().map(|copy| copy.texts.clone()).collect()
            };
            let is_same = texts(&state.copies[genes..]) == texts(&best);
            let mut other = State {
                copies: state.copies[..genes].iter().chain(&best).cloned().collect(),
                sums: Vec::new(),
            };
            other.sum();
            if !is_same && score + LEAST_AGAIN > most {
                let again = self.improve(&mut other, &own, &is_possible);
                if again > score {
                    (state, score) = (other, again);
                }
            }
            let texts = state.copies[..genes].iter().map(|copy| &copy.texts);
            let changes = texts.enumerate().map(|(copy, texts)| {
                let places = self.columns.changes.iter().enumerate();
                let has = places.filter(|(_, place)| {
                    place.is_some_and(|(column, text)| {
                        texts[column] == text && self.is_gene(copy, column)
                    })
                });
                has.map(|(change, _)| change).collect()
            });
            found.push(Way {
                alleles: way.iter().map(|own| alleles[*own].allele).collect(),
                changes: changes.collect(),
                score,
            });
        }
        found.sort_by(|one, two| two.score.total_cmp(&one.score));
        found
    }

    /// The copies with the changes of their alleles, and with known pseudogenes.
    fn state(&self, own: &[Option<&Own>], others: Option<&[Copy]>) -> State {
        let genes = self.structure.genes + self.structure.hybrids.len();
        let copies = own.iter().enumerate().map(|(copy, own)| {
            if let Some(other) = others.and_then(|others| others.get(copy.checked_sub(genes)?)) {
                return other.clone();
            }
            let mut texts = self.usual(copy);
            for change in own.iter().flat_map(|own| &own.has) {
                if let Some((column, text)) = self.columns.changes[*change] {
                    texts[column] = text;
                }
            }
            Copy {
                chances: self.chances(&texts),
                texts,
            }
        });
        let mut state = State {
            copies: copies.collect(),
            sums: Vec::new(),
        };
        state.sum();
        state
    }

    /// Moves the changes that no allele fixes to the copies where they explain the fragments best.
    /// It gives the score of the result.
    fn improve(&self, state: &mut State, own: &[Option<&Own>], is_possible: &[bool]) -> f64 {
        let copies = own.iter().enumerate();
        let prices: Vec<Prices> = copies.map(|(copy, own)| self.prices(copy, *own)).collect();
        for _ in 0..ROUNDS {
            let mut gain = 0.0;
            for (copy, own) in own.iter().enumerate() {
                if let Some(own) = own {
                    gain += self.reform(state, copy, own, &prices[copy], is_possible);
                }
            }
            for (column, own) in self.columns.all.iter().enumerate() {
                for text in 0..own.texts.len() {
                    gain += self.place(state, &prices, column, text);
                }
            }
            if gain < LEAST_GAIN && self.cross(state, &prices) < LEAST_GAIN {
                break;
            }
        }
        let score: f64 = state.sums.iter().map(|sum| self.score(*sum)).sum();
        let costs = state
            .copies
            .iter()
            .zip(&prices)
            .map(|(copy, prices)| cost(prices, &copy.texts));
        score - costs.sum::<f64>()
    }

    /// Puts a text on one or two more copies, or on fewer, where it explains the fragments best. It
    /// gives how much better the result is.
    fn place(&self, state: &mut State, prices: &[Prices], column: usize, text: usize) -> f64 {
        let rows = &self.sights.rows[column];
        let other = self.columns.all[column].other;
        let copies = state.copies.iter().enumerate();
        // The copies that can change, their new text and how much better that is for the cost.
        let free: Vec<(usize, usize, f64)> = copies
            .filter_map(|(copy, own)| {
                let now = own.texts[column];
                let usual = if self.is_gene(copy, column) { 0 } else { other };
                let to = if now == text { usual } else { text };
                let prices = &prices[copy][column];
                let gain = prices[now] - prices[to];
                (to != now && gain.is_finite()).then_some((copy, to, gain))
            })
            .collect();
        if free.is_empty() || rows.is_empty() {
            return 0.0;
        }
        // For each fragment, how much each of the changes adds to its chance.
        let adds: Vec<Vec<f64>> = free
            .iter()
            .map(|(copy, to, _)| {
                let own = &state.copies[*copy];
                let add = |sight: &Sight| {
                    let turn = sight.chance(*to) / sight.chance(own.texts[column]);
                    own.chances[sight.fragment] * (turn - 1.0)
                };
                rows.iter().map(add).collect()
            })
            .collect();
        let sums: Vec<f64> = rows
            .iter()
            .map(|sight| state.sums[sight.fragment])
            .collect();
        let before: f64 = sums.iter().map(|sum| self.score(*sum)).sum();
        // No set of changes is better than all those that help a fragment.
        let most = sums.iter().enumerate().map(|(row, sum)| {
            self.score(sum + adds.iter().map(|adds| adds[row].max(0.0)).sum::<f64>())
        });
        let most = most.sum::<f64>() - before;
        if most + free.iter().map(|(_, _, gain)| gain.max(0.0)).sum::<f64>() < LEAST_GAIN {
            return 0.0;
        }
        let mut best = (LEAST_GAIN, 0, 0);
        for one in 0..free.len() {
            for two in one..free.len() {
                let is_pair = two > one;
                let sums = sums.iter().enumerate().map(|(row, sum)| {
                    let more = if is_pair { adds[two][row] } else { 0.0 };
                    self.score((sum + adds[one][row] + more).max(0.0))
                });
                let cost = free[one].2 + if is_pair { free[two].2 } else { 0.0 };
                let gain = sums.sum::<f64>() - before + cost;
                if gain > best.0 {
                    best = (gain, one, two);
                }
            }
        }
        let (gain, one, two) = best;
        if gain <= LEAST_GAIN {
            return 0.0;
        }
        for place in if one == two {
            vec![one]
        } else {
            vec![one, two]
        } {
            self.set(state, free[place].0, column, free[place].1);
        }
        gain
    }

    fn turn(&self, copy: &mut Copy, column: usize, text: usize) {
        let old = std::mem::replace(&mut copy.texts[column], text);
        if old != text {
            for sight in &self.sights.rows[column] {
                copy.chances[sight.fragment] *= sight.chance(text) / sight.chance(old);
            }
        }
    }

    fn set(&self, state: &mut State, copy: usize, column: usize, text: usize) {
        for sight in &self.sights.rows[column] {
            state.sums[sight.fragment] -= state.copies[copy].chances[sight.fragment];
        }
        self.turn(&mut state.copies[copy], column, text);
        for sight in &self.sights.rows[column] {
            let sum = &mut state.sums[sight.fragment];
            *sum = (*sum + state.copies[copy].chances[sight.fragment]).max(0.0);
        }
    }

    /// Gives a copy all changes of another form of its allele at once, when that is better.
    fn reform(
        &self,
        state: &mut State,
        copy: usize,
        own: &Own,
        prices: &Prices,
        is_possible: &[bool],
    ) -> f64 {
        let score = |other: &Copy| {
            let sums = state.sums.iter().zip(&state.copies[copy].chances);
            let sums = sums.zip(&other.chances);
            let sums = sums.map(|((sum, old), new)| self.score((sum - old + new).max(0.0)));
            sums.sum::<f64>() - cost(prices, &other.texts)
        };
        let before = score(&state.copies[copy]);
        let mut best: Option<(Copy, f64)> = None;
        for form in &own.forms {
            if !form.iter().all(|change| is_possible[*change]) {
                continue;
            }
            let mut other = state.copies[copy].clone();
            for &change in &own.may {
                let Some((column, text)) = self.columns.changes[change] else {
                    continue;
                };
                if form.contains(&change) {
                    self.turn(&mut other, column, text);
                } else if other.texts[column] == text {
                    self.turn(&mut other, column, 0);
                }
            }
            let score = score(&other);
            if score > best.as_ref().map_or(before, |(_, score)| *score) + LEAST_GAIN {
                best = Some((other, score));
            }
        }
        let Some((other, score)) = best else {
            return 0.0;
        };
        state.copies[copy] = other;
        state.sum();
        score - before
    }

    /// Gives some copies the texts of others in some neighboring columns, or their usual texts, when
    /// that is better. A fragment that fits no copy in two columns gains nothing from a change in one
    /// of them, so they have to change together.
    fn cross(&self, state: &mut State, prices: &[Prices]) -> f64 {
        // Only columns with fragments that no copy explains well are worth a look.
        let bad: Vec<bool> = state
            .sums
            .iter()
            .zip(&self.sights.best)
            .map(|(sum, best)| *sum < best * BAD)
            .collect();
        let rows = self.sights.rows.iter();
        let is_bad: Vec<bool> = rows
            .map(|row| row.iter().filter(|sight| bad[sight.fragment]).count() >= FEW)
            .collect();
        let scores: Vec<f64> = state.sums.iter().map(|sum| self.score(*sum)).collect();
        let texts = |copy: usize| &state.copies[copy].texts;
        let copies = state.copies.len();
        let plain: Vec<Vec<usize>> = (0..copies).map(|copy| self.usual(copy)).collect();
        let mut best = Moved::default();
        for (one, usual) in plain.iter().enumerate() {
            self.moved(
                state,
                prices,
                (&is_bad, &scores),
                &[(one, usual)],
                &mut best,
            );
            for two in 0..one {
                let [here, there] = [(one, texts(two)), (two, texts(one))];
                self.moved(state, prices, (&is_bad, &scores), &[here], &mut best);
                self.moved(state, prices, (&is_bad, &scores), &[there], &mut best);
                self.moved(state, prices, (&is_bad, &scores), &[here, there], &mut best);
            }
        }
        for (copy, column, text) in best.texts {
            self.set(state, copy, column, text);
        }
        best.gain
    }

    /// Compares all ways to give some copies the texts of `moves` in some neighboring columns.
    fn moved(
        &self,
        state: &State,
        prices: &[Prices],
        (is_bad, scores): (&[bool], &[f64]),
        moves: &[(usize, &Vec<usize>)],
        best: &mut Moved,
    ) {
        let now = |copy: usize, column: usize| state.copies[copy].texts[column];
        let is_moving = |column: &usize| {
            let mut moves = moves.iter();
            moves.all(|(copy, texts)| {
                let to = texts[*column];
                now(*copy, *column) != to && prices[*copy][*column][to].is_finite()
            })
        };
        let columns: Vec<usize> = (0..self.columns.all.len()).filter(is_moving).collect();
        // For each fragment, the first column that last changed it, its score and how much each move
        // turns its chance.
        let mut seen = vec![(usize::MAX, 0.0, [1.0; 2]); state.sums.len()];
        for first in 0..columns.len() {
            let is_gene = |(copy, _): &(usize, _)| self.is_gene(*copy, columns[first]);
            if !is_bad[columns[first]] && !moves.iter().all(is_gene) {
                continue;
            }
            let mut gain = 0.0;
            for (count, &column) in (1..=MOST_MOVED).zip(&columns[first..]) {
                for sight in &self.sights.rows[column] {
                    let fragment = sight.fragment;
                    let seen = &mut seen[fragment];
                    if seen.0 != first {
                        *seen = (first, scores[fragment], [1.0; 2]);
                    }
                    let mut sum = state.sums[fragment];
                    for ((copy, texts), turn) in moves.iter().zip(&mut seen.2) {
                        *turn *= sight.chance(texts[column]) / sight.chance(now(*copy, column));
                        sum += state.copies[*copy].chances[fragment] * (*turn - 1.0);
                    }
                    let score = self.score(sum.max(0.0));
                    gain += score - seen.1;
                    seen.1 = score;
                }
                for (copy, texts) in moves {
                    let prices = &prices[*copy][column];
                    gain += prices[now(*copy, column)] - prices[texts[column]];
                }
                if count > 1 && gain > best.gain + LEAST_GAIN {
                    let texts = columns[first..first + count].iter().flat_map(|column| {
                        let moves = moves.iter();
                        moves.map(|(copy, texts)| (*copy, *column, texts[*column]))
                    });
                    *best = Moved {
                        gain,
                        texts: texts.collect(),
                    };
                }
            }
        }
    }
}

impl State {
    fn sum(&mut self) {
        let mut sums = vec![0.0; self.copies.first().map_or(0, |copy| copy.chances.len())];
        for copy in &self.copies {
            for (sum, chance) in sums.iter_mut().zip(&copy.chances) {
                *sum += chance;
            }
        }
        self.sums = sums;
    }
}

/// What the texts of a copy cost together.
fn cost(prices: &Prices, texts: &[usize]) -> f64 {
    prices
        .iter()
        .zip(texts)
        .map(|(prices, text)| prices[*text])
        .sum()
}

/// The number of ways to choose some alleles, where one can stand more than once.
fn ways(alleles: usize, copies: usize) -> usize {
    (0..copies).fold(1_usize, |ways, copy| {
        ways.saturating_mul(alleles + copy) / (copy + 1)
    })
}
