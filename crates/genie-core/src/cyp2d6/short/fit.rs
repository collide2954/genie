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
                let is_pair = two != one;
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
                if count != 1 && gain > best.gain + LEAST_GAIN {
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

#[cfg(test)]
mod tests {
    use super::super::counts::{Hybrid, Structure};
    use super::super::sights::{Columns, Sights};
    use super::{Model, NEVER, Own, Prices, State, cost, ways};
    use crate::star::{Allele, Change, Definition, Gene};
    use crate::tandem::made::Dice;

    /// A gene with its columns and what some fragments show there.
    struct Sample {
        gene: Gene,
        columns: Columns,
        sights: Sights,
        is_common: Vec<bool>,
        structure: Structure,
    }

    impl Sample {
        fn model(&self) -> Model<'_> {
            Model {
                gene: &self.gene,
                columns: &self.columns,
                sights: &self.sights,
                telling: &[0, 3],
                is_common: &self.is_common,
                structure: &self.structure,
            }
        }
    }

    /// The gene has five changes. The fourth one is silent, and the fifth one has no column.
    fn gene(alleles: &[(&str, &[usize], &[usize])]) -> Gene {
        let changes = (0..5).map(|place| Change {
            position: 100 + place,
            reference: "A".to_owned(),
            alternate: "C".to_owned(),
        });
        let alleles = alleles.iter().map(|(name, has, may)| Allele {
            name: (*name).to_owned(),
            function: String::new(),
            definition: Definition::Changes {
                has: has.to_vec(),
                may: may.to_vec(),
            },
        });
        Gene {
            symbol: "GENE".to_owned(),
            contig: "chr1".to_owned(),
            changes: changes.collect(),
            silent: vec![3],
            alleles: alleles.collect(),
        }
    }

    const ALLELES: [(&str, &[usize], &[usize]); 5] = [
        ("*1", &[], &[]),
        ("*2", &[0], &[3]),
        ("*2.001", &[0, 1], &[]),
        ("*2.002", &[0, 3, 2], &[]),
        ("*4", &[1], &[]),
    ];

    /// The pseudogene has another base at 100, 200 and 300. Many people have the other base at 200.
    /// The second change is that base, and the third one is a third base there.
    fn sample(fragments: &[Vec<Option<usize>>], structure: Structure) -> Sample {
        Sample {
            gene: gene(&ALLELES),
            columns: Columns::made(
                &[
                    (100, &["A", "C"], 1),
                    (150, &["G", "T"], 0),
                    (200, &["C", "A", "G"], 1),
                    (300, &["T", "G"], 1),
                    (400, &["A", "C"], 0),
                ],
                &[Some((1, 1)), Some((2, 1)), Some((2, 2)), Some((4, 1)), None],
            ),
            sights: Sights::made(fragments, 0.01),
            is_common: vec![false, false, true, false, false],
            structure,
        }
    }

    fn structure(genes: usize, pseudogenes: usize, hybrids: &[bool]) -> Structure {
        let hybrids = hybrids.iter().map(|is_gene_last| Hybrid {
            at: 200,
            is_gene_last: *is_gene_last,
        });
        Structure {
            genes,
            pseudogenes,
            hybrids: hybrids.collect(),
        }
    }

    /// Fragments as text: one letter for each column, with `-` for one that a fragment does not
    /// show.
    fn fragments(texts: &str) -> Vec<Vec<Option<usize>>> {
        let own = |text: &str| {
            let digits = text.chars().map(|letter| letter.to_digit(10));
            digits
                .map(|digit| digit.map(|digit| digit as usize))
                .collect()
        };
        texts.split_whitespace().map(own).collect()
    }

    const SEEN: &str = "01--- 000-- 012-- 101-- 1011- 1001- -010- -1000 --201 --110 11--- ---01";

    #[track_caller]
    fn check(found: &[f64], expected: &[f64]) {
        let is_near =
            |(one, two): (&f64, &f64)| one.total_cmp(two).is_eq() || (one - two).abs() < 1e-6;
        assert_eq!(found.len(), expected.len(), "{found:?} {expected:?}");
        let all = found.iter().zip(expected).all(is_near);
        assert!(all, "{found:?} {expected:?}");
    }

    #[test]
    fn a_hybrid_has_the_bases_of_the_gene_on_one_side() {
        let own = sample(&[], structure(2, 1, &[true, true, false]));
        let model = own.model();
        let genes: Vec<usize> = own
            .columns
            .all
            .iter()
            .map(|column| model.genes(column))
            .collect();
        assert_eq!(genes, [3, 3, 4, 4, 4]);
        // The texts of the pseudogene stand where a copy does not have the bases of the gene.
        let usual: Vec<Vec<usize>> = (0..6).map(|copy| model.usual(copy)).collect();
        assert_eq!(usual[..2], [[0; 5], [0; 5]]);
        assert_eq!(usual[2..4], [[1, 0, 0, 0, 0], [1, 0, 0, 0, 0]]);
        assert_eq!(usual[4..], [[0, 0, 1, 1, 0], [1, 0, 1, 1, 0]]);
        let is_gene = |copy: usize| -> Vec<bool> {
            let columns = 0..5;
            columns.map(|column| model.is_gene(copy, column)).collect()
        };
        assert_eq!(is_gene(0), [true; 5]);
        assert_eq!(is_gene(2), [false, false, true, true, true]);
        assert_eq!(is_gene(4), [true, true, false, false, false]);
        assert_eq!(is_gene(5), [false; 5]);
    }

    #[test]
    fn the_telling_columns_give_the_origin_of_a_fragment() {
        let own = sample(
            &fragments("0--0- 1--1- 0--1- 01211 -12-1"),
            structure(2, 2, &[]),
        );
        check(&own.model().origins(), &[7.0, -7.0, 0.0, 0.0, 0.0]);
        let model = own.model();
        check(&[model.tells(0, 0), model.tells(0, 1)], &[3.5, -3.5]);
        // A text that neither of the two genes has tells nothing.
        check(
            &[model.tells(2, 0), model.tells(2, 1), model.tells(2, 2)],
            &[3.5, -3.5, 0.0],
        );
        check(&[model.cost(0), model.cost(2)], &[4.0, 1.5]);
    }

    /// The numbers come from a program of their own.
    #[test]
    fn the_fragments_score_each_number_of_copies_with_a_change() {
        let own = sample(&fragments(SEEN), structure(2, 2, &[]));
        let model = own.model();
        let first = [-11.122_607_502, 0.0, -2.817_890_659];
        let second = [-0.563_962_546, 0.0, -14.739_910_203];
        let third = [-6.877_947_204, 0.0, -10.459_687_183];
        let fourth = [-8.343_184_239, 0.0, -1.346_353_455];
        let counts = model.all_counts();
        assert_eq!(counts.len(), 5);
        for (found, expected) in counts.iter().zip([first, second, third, fourth, [0.0; 3]]) {
            check(found, &expected);
        }
        // A telling column does not tell the origin of its own sights.
        let origins = model.origins();
        check(
            &model.counts(&origins, 0, 1),
            &[0.0, -1.213_932_06, -6.502_960_863],
        );
        // The hybrid has the bases of the gene at 400 and those of the pseudogene at 150.
        let own = sample(&fragments(SEEN), structure(2, 2, &[true]));
        let model = own.model();
        let right = [-8.648_379_822, -0.699_024_714, 0.0, -1.859_946_579];
        check(&model.counts(&origins, 4, 1), &right);
        let left = [-10.339_062_216, 0.0, -2.186_909_633];
        check(&model.counts(&origins, 1, 1), &left);
    }

    #[test]
    fn an_allele_can_have_the_changes_of_its_forms() {
        let mut own = sample(&[], structure(2, 2, &[]));
        own.gene.alleles.push(Allele {
            name: "*5".to_owned(),
            function: String::new(),
            definition: Definition::Missing,
        });
        let found = own.model().alleles();
        let found: Vec<_> = found
            .into_iter()
            .map(|own| (own.allele, own.has, own.may, own.forms))
            .collect();
        let expected = [
            (0, vec![], vec![], vec![]),
            (1, vec![0], vec![1, 2, 3], vec![vec![0, 1], vec![0, 3, 2]]),
            (4, vec![1], vec![], vec![]),
        ];
        assert_eq!(found, expected);
    }

    #[test]
    fn a_change_that_alters_the_protein_costs_more_than_a_silent_one() {
        let own = sample(&[], structure(2, 2, &[]));
        let model = own.model();
        // The sixth change is not one of the gene, so it costs the same for all alleles.
        check(
            &[0, 3, 4, 5, 6].map(|change| model.extra(change)),
            &[16.0, 0.3, 16.0, 0.0, 0.0],
        );
    }

    #[test]
    fn the_texts_of_a_copy_have_prices() {
        let own = sample(&[], structure(1, 1, &[true]));
        let model = own.model();
        let alleles = model.alleles();
        let expect = |found: Prices, expected: [&[f64]; 5]| {
            assert_eq!(found.len(), 5);
            for (found, expected) in found.iter().zip(expected) {
                check(found, expected);
            }
        };
        // `*2` has the first change, and it can have the next three.
        expect(
            model.prices(0, Some(&alleles[1])),
            [
                &[0.0, 4.0],
                &[NEVER, 0.0],
                &[0.0, 0.1, 0.1],
                &[0.0, 4.0],
                &[0.0, 0.1],
            ],
        );
        // `*1` has none of them.
        expect(
            model.prices(0, Some(&alleles[0])),
            [
                &[0.0, 4.0],
                &[0.0, 16.0],
                &[0.0, 16.0, 16.0],
                &[0.0, 4.0],
                &[0.0, 0.3],
            ],
        );
        // A hybrid has no allele, so the changes on the side of the gene cost little.
        expect(
            model.prices(1, None),
            [
                &[4.0, 0.0],
                &[0.0, 4.0],
                &[0.0, 0.1, 0.1],
                &[0.0, 4.0],
                &[0.0, 0.1],
            ],
        );
        expect(
            model.prices(2, None),
            [
                &[4.0, 0.0],
                &[0.0, 4.0],
                &[1.5, 0.0, 1.5],
                &[4.0, 0.0],
                &[0.0, 4.0],
            ],
        );
        let prices = vec![vec![0.5, 4.0], vec![1.0, 0.25], vec![2.0]];
        check(
            &[cost(&prices, &[1, 1, 0]), cost(&prices, &[0, 0, 0])],
            &[6.25, 3.5],
        );
    }

    #[test]
    fn a_fragment_has_the_chance_of_all_its_sights() {
        let own = sample(&fragments("01--- 0-2-- ----1"), structure(2, 2, &[]));
        let model = own.model();
        let (good, bad) = (0.99, 0.01 / 3.0);
        check(
            &model.chances(&[0, 1, 2, 0, 0]),
            &[good * good, good * good, bad],
        );
        check(
            &model.chances(&[0, 0, 0, 0, 1]),
            &[good * bad, good * bad, good],
        );
        check(
            &[model.score(0.8), model.score(0.0)],
            &[0.2_f64.ln(), 1e-12_f64.ln()],
        );
    }

    #[test]
    fn the_copies_start_with_the_changes_of_their_alleles() {
        let own = sample(&fragments(SEEN), structure(2, 2, &[true]));
        let model = own.model();
        let alleles = model.alleles();
        let owns = [Some(&alleles[1]), Some(&alleles[2]), None, None, None];
        let state = model.state(&owns, None);
        let texts = |state: &State| -> Vec<Vec<usize>> {
            state.copies.iter().map(|copy| copy.texts.clone()).collect()
        };
        let expected = [
            [0, 1, 0, 0, 0],
            [0, 0, 1, 0, 0],
            [1, 0, 0, 0, 0],
            [1, 0, 1, 1, 0],
            [1, 0, 1, 1, 0],
        ];
        assert_eq!(texts(&state), expected);
        agrees(&model, &state);
        // Known pseudogenes stand in for the usual ones, but the hybrid does not change.
        let mut others = state.copies[3..].to_vec();
        others[1].texts[4] = 1;
        others[1].chances = model.chances(&others[1].texts);
        let state = model.state(&owns, Some(&others));
        assert_eq!(texts(&state)[..4], expected[..4]);
        assert_eq!(texts(&state)[4], [1, 0, 1, 1, 1]);
        agrees(&model, &state);
    }

    #[test]
    fn some_alleles_go_to_some_copies_in_many_ways() {
        assert_eq!(
            [ways(5, 1), ways(5, 2), ways(4, 3), ways(80, 3)],
            [5, 15, 20, 88_560]
        );
        assert_eq!([ways(0, 2), ways(3, 0)], [0, 1]);
    }

    /// The best ways, from the score of each one on its own.
    fn best_ways(model: &Model<'_>, counts: &[Vec<f64>], alleles: &[Own]) -> Vec<Vec<usize>> {
        let copies = model.structure.genes;
        let mut all = vec![Vec::new()];
        for _ in 0..copies {
            let longer = all.iter().flat_map(|way: &Vec<usize>| {
                let least = way.last().copied().unwrap_or(0);
                (least..alleles.len()).map(|own| [&way[..], &[own]].concat())
            });
            all = longer.collect();
        }
        let score = |way: &Vec<usize>| -> f64 {
            let changes = counts.iter().enumerate();
            let changes = changes.map(|(change, scores)| {
                let count = |has: &dyn Fn(&Own) -> bool| {
                    way.iter().filter(|own| has(&alleles[**own])).count()
                };
                let least = count(&|own| own.has.contains(&change));
                let most = count(&|own| own.has.contains(&change) || own.may.contains(&change));
                // The hybrids have changes that cost nothing here.
                let free = scores.len() - 1 - copies;
                let scores = scores.iter().enumerate().skip(least).map(|(count, score)| {
                    let more = count.saturating_sub(most + free);
                    score - model.extra(change) * more as f64
                });
                scores.fold(f64::NEG_INFINITY, f64::max)
            });
            changes.sum()
        };
        let mut all: Vec<(f64, Vec<usize>)> =
            all.into_iter().map(|way| (score(&way), way)).collect();
        all.sort_by(|one, two| two.0.total_cmp(&one.0));
        let best = all[0].0;
        let all = all.into_iter().filter(|(score, _)| score + 12.0 > best);
        all.take(40).map(|(_, way)| way).collect()
    }

    #[test]
    fn the_best_ways_have_the_changes_that_the_copies_need() {
        let mut dice = Dice(3);
        let mut lengths = Vec::new();
        for round in 0..60 {
            let copies = 1 + round % 3;
            let hybrids = vec![true; round % 2];
            let own = sample(&[], structure(copies, 2, &hybrids));
            let model = own.model();
            let mut alleles = model.alleles();
            for has in [vec![0, 1], vec![2, 3], vec![4]] {
                let may = (round % 2 == 1 && !has.contains(&2)).then_some(2);
                alleles.push(Own {
                    allele: 0,
                    has,
                    may: may.into_iter().collect(),
                    forms: Vec::new(),
                });
            }
            // The best number of copies with a change has the score 0.
            let counts: Vec<Vec<f64>> = (0..5)
                .map(|_| {
                    let best = dice.below(copies + hybrids.len() + 1);
                    (0..=copies + hybrids.len())
                        .map(|count| match count {
                            _ if count == best => 0.0,
                            _ => -(1.0 + dice.below(9_000) as f64 / 700.0),
                        })
                        .collect()
                })
                .collect();
            let found = model.ways(&counts, &alleles);
            assert_eq!(found, best_ways(&model, &counts, &alleles), "{counts:?}");
            lengths.push(found.len());
        }
        assert!(lengths.contains(&1) && lengths.iter().any(|length| *length > 9));
        // Alleles that are just as good give 40 ways at most.
        let own = sample(&[], structure(3, 2, &[]));
        let model = own.model();
        let plain = || Own {
            allele: 0,
            has: Vec::new(),
            may: Vec::new(),
            forms: Vec::new(),
        };
        let alleles: Vec<Own> = std::iter::repeat_with(plain).take(9).collect();
        assert_eq!(model.ways(&vec![vec![0.0; 4]; 5], &alleles).len(), 40);
    }

    #[test]
    fn the_worst_alleles_drop_out_of_too_many_ways() {
        let own = sample(&[], structure(3, 2, &[]));
        let model = own.model();
        // One copy has the first change, and only the first allele has it.
        let mut counts = vec![vec![0.0; 4]; 5];
        counts[0] = vec![-100.0, -5.0, -100.0, -100.0];
        let alleles: Vec<Own> = (0..71)
            .map(|allele| Own {
                allele,
                has: if allele == 0 { vec![0] } else { Vec::new() },
                may: Vec::new(),
                forms: Vec::new(),
            })
            .collect();
        // Three copies can have 70 alleles in 59,640 ways, and 71 alleles in 62,196.
        let found = model.ways(&counts, &alleles[..70]);
        assert!(found.iter().all(|way| way[0] == 0 && way[1] > 0));
        let found = model.ways(&counts, &alleles);
        assert!(found.iter().all(|way| way[0] > 0));
    }

    #[test]
    fn a_column_without_fragments_keeps_its_texts() {
        let own = sample(&fragments("0---- 1----"), structure(2, 1, &[]));
        let model = own.model();
        let alleles = model.alleles();
        let owns = owns(&model, &alleles, &[1, 0]);
        let prices: Vec<Prices> = (0..owns.len())
            .map(|copy| model.prices(copy, owns[copy]))
            .collect();
        let mut state = model.state(&owns, None);
        // The change belongs to a form of the allele, and no fragment is against it.
        model.set(&mut state, 0, 2, 1);
        check(&[model.place(&mut state, &prices, 2, 1)], &[0.0]);
        assert_eq!(state.copies[0].texts, [0, 1, 1, 0, 0]);
    }

    #[test]
    fn a_form_that_is_only_as_good_changes_nothing() {
        // The two forms have other texts in the third column, which no fragment shows.
        let mut own = sample(&fragments("01--- 0----"), structure(1, 2, &[]));
        own.gene = gene(&[
            ("*2", &[0], &[]),
            ("*2.001", &[0, 1], &[]),
            ("*2.002", &[0, 2], &[]),
        ]);
        let model = own.model();
        let alleles = model.alleles();
        assert_eq!(alleles[0].forms, [[0, 1], [0, 2]]);
        let owns = owns(&model, &alleles, &[0]);
        let prices = model.prices(0, owns[0]);
        let mut state = model.state(&owns, None);
        for text in [1, 2] {
            model.set(&mut state, 0, 2, text);
            let gain = model.reform(&mut state, 0, &alleles[0], &prices, &[true; 5]);
            check(&[gain], &[0.0]);
            assert_eq!(state.copies[0].texts, [0, 1, text, 0, 0]);
        }
    }

    #[test]
    fn a_copy_can_take_a_form_after_another_copy_did() {
        // The form of the first copy has the changes in the third and the fifth column. It is worse
        // until the second copy explains the fragments with a change in the second column. A change
        // of one column alone is worse at all times.
        let seen = [
            ("--1-1 ", 2),
            ("--0-- ", 15),
            ("----0 ", 15),
            ("-10-- ", 1),
            ("-1--0 ", 1),
            ("-1--- ", 2),
        ];
        let seen = seen.map(|(text, count)| text.repeat(count)).concat();
        let mut own = sample(&fragments(&seen), structure(2, 0, &[]));
        own.gene = gene(&[
            ("*1", &[], &[]),
            ("*1.001", &[1, 3], &[]),
            ("*2", &[], &[]),
            ("*2.001", &[0], &[]),
        ]);
        let model = own.model();
        let alleles = model.alleles();
        let owns = owns(&model, &alleles, &[0, 1]);
        let mut state = model.state(&owns, None);
        model.improve(&mut state, &owns, &[true; 5]);
        assert_eq!(state.copies[0].texts, [0, 0, 1, 0, 1]);
        assert_eq!(state.copies[1].texts, [0, 1, 0, 0, 0]);
    }

    /// The score of some copies, from their texts alone.
    fn total(model: &Model<'_>, state: &State, prices: &[Prices]) -> f64 {
        let copies: Vec<Vec<f64>> = state
            .copies
            .iter()
            .map(|copy| model.chances(&copy.texts))
            .collect();
        let sum = |fragment: usize| copies.iter().map(|chances| chances[fragment]).sum();
        let scores: f64 = (0..model.sights.fragments)
            .map(|one| model.score(sum(one)))
            .sum();
        let costs = state.copies.iter().zip(prices);
        scores
            - costs
                .map(|(copy, prices)| cost(prices, &copy.texts))
                .sum::<f64>()
    }

    /// Checks that the chances of the fragments are those of the texts.
    #[track_caller]
    fn agrees(model: &Model<'_>, state: &State) {
        let mut sums = vec![0.0; model.sights.fragments];
        for copy in &state.copies {
            let chances = model.chances(&copy.texts);
            check(&copy.chances, &chances);
            for (sum, chance) in sums.iter_mut().zip(chances) {
                *sum += chance;
            }
        }
        check(&state.sums, &sums);
    }

    /// A gain that is worth a change.
    fn worth(gain: f64) -> f64 {
        if gain > 1e-6 { gain } else { 0.0 }
    }

    /// The gain of a text on one or two more copies, or on fewer, after a try of all of them.
    fn best_place(
        model: &Model<'_>,
        state: &State,
        prices: &[Prices],
        (column, text): (usize, usize),
    ) -> f64 {
        let before = total(model, state, prices);
        let to = |copy: usize| {
            let now = state.copies[copy].texts[column];
            let usual = model.usual(copy)[column];
            let to = if now == text { usual } else { text };
            (to != now && prices[copy][column][to] < NEVER).then_some(to)
        };
        let mut best = 0.0;
        for one in 0..state.copies.len() {
            for two in one..state.copies.len() {
                if let (Some(first), Some(second)) = (to(one), to(two)) {
                    let mut other = state.clone();
                    other.copies[one].texts[column] = first;
                    other.copies[two].texts[column] = second;
                    best = f64::max(best, total(model, &other, prices) - before);
                }
            }
        }
        worth(best)
    }

    /// The gain of the texts of other copies in some neighboring columns, after a try of all.
    fn best_cross(model: &Model<'_>, state: &State, prices: &[Prices]) -> f64 {
        let before = total(model, state, prices);
        let is_bad = |column: &usize| {
            let sights = model.sights.rows[*column].iter();
            let bad = sights.filter(|sight| {
                state.sums[sight.fragment] < 0.02 * model.sights.best[sight.fragment]
            });
            bad.count() > 1
        };
        let mut all = Vec::new();
        for one in 0..state.copies.len() {
            all.push(vec![(one, model.usual(one))]);
            for two in 0..one {
                let here = (one, state.copies[two].texts.clone());
                let there = (two, state.copies[one].texts.clone());
                all.extend([vec![here.clone()], vec![there.clone()], vec![here, there]]);
            }
        }
        let mut best = 0.0;
        for moves in all {
            let is_free = |column: &usize| {
                moves.iter().all(|(copy, texts)| {
                    let to = texts[*column];
                    let is_new = state.copies[*copy].texts[*column] != to;
                    is_new && prices[*copy][*column][to] < NEVER
                })
            };
            let free: Vec<usize> = (0..5).filter(is_free).collect();
            for first in 0..free.len() {
                let is_gene = moves
                    .iter()
                    .all(|(copy, _)| model.is_gene(*copy, free[first]));
                for last in first + 2..=free.len() {
                    if !is_gene && !is_bad(&free[first]) {
                        continue;
                    }
                    let mut other = state.clone();
                    for &column in &free[first..last] {
                        for (copy, texts) in &moves {
                            other.copies[*copy].texts[column] = texts[column];
                        }
                    }
                    best = f64::max(best, total(model, &other, prices) - before);
                }
            }
        }
        worth(best)
    }

    /// The gain of another form of the allele of a copy, after a try of all.
    fn best_form(
        model: &Model<'_>,
        state: &State,
        prices: &[Prices],
        (copy, own): (usize, &Own),
        is_possible: &[bool],
    ) -> f64 {
        let before = total(model, state, prices);
        let mut best = 0.0;
        for form in &own.forms {
            if form.iter().any(|change| !is_possible[*change]) {
                continue;
            }
            let mut other = state.clone();
            let texts = &mut other.copies[copy].texts;
            for change in &own.may {
                if let Some((column, text)) = model.columns.changes[*change] {
                    if form.contains(change) {
                        texts[column] = text;
                    } else if texts[column] == text {
                        texts[column] = 0;
                    }
                }
            }
            best = f64::max(best, total(model, &other, prices) - before);
        }
        worth(best)
    }

    /// A sample whose copies have texts from the dice, with an allele for each copy of the gene.
    /// Each fragment shows two or three columns of a copy, and one text in 20 is wrong.
    fn thrown(dice: &mut Dice, round: usize) -> (Sample, Vec<usize>) {
        let own = sample(
            &[],
            structure(2, 1 + round % 2, &vec![round % 4 < 2; round % 3 % 2]),
        );
        let model = own.model();
        let sizes: Vec<usize> = own.columns.all.iter().map(|own| own.texts.len()).collect();
        let copies: Vec<Vec<usize>> = (0..own.structure.copies())
            .map(|copy| {
                let texts = model.usual(copy).into_iter().zip(&sizes);
                let texts = texts.map(|(usual, size)| match dice.below(3) {
                    0 => dice.below(*size),
                    _ => usual,
                });
                texts.collect()
            })
            .collect();
        let mut fragments = Vec::new();
        for _ in 0..40 {
            let copy = &copies[dice.below(copies.len())];
            let first = dice.below(4);
            let last = first + 2 + dice.below(2);
            let mut texts = vec![None; 5];
            for column in first..last.min(5) {
                texts[column] = Some(match dice.below(20) {
                    0 => dice.below(sizes[column]),
                    _ => copy[column],
                });
            }
            fragments.push(texts);
        }
        let alleles = vec![dice.below(3), dice.below(3)];
        (sample(&fragments, own.structure.clone()), alleles)
    }

    /// The alleles of the copies, with none for hybrids and pseudogenes.
    fn owns<'a>(model: &Model<'_>, alleles: &'a [Own], way: &[usize]) -> Vec<Option<&'a Own>> {
        (0..model.structure.copies())
            .map(|copy| way.get(copy).map(|own| &alleles[*own]))
            .collect()
    }

    #[test]
    fn each_step_makes_the_best_change_and_gives_its_gain() {
        let mut dice = Dice(5);
        let mut gains = [0; 3];
        for round in 0..80 {
            let (own, way) = thrown(&mut dice, round);
            let model = own.model();
            let alleles = model.alleles();
            let owns = owns(&model, &alleles, &way);
            let prices: Vec<Prices> = (0..owns.len())
                .map(|copy| model.prices(copy, owns[copy]))
                .collect();
            let mut state = model.state(&owns, None);
            let is_possible: Vec<bool> = (0..5).map(|_| dice.below(5) > 0).collect();
            let mut step = |kind: usize, best: f64, state: &State, before: f64, gain: f64| {
                check(
                    &[gain, total(&model, state, &prices) - before],
                    &[best, best],
                );
                agrees(&model, state);
                gains[kind] += usize::from(gain > 0.0);
            };
            for turn in 0..3 {
                for (copy, one) in owns.iter().enumerate() {
                    let Some(one) = one else { continue };
                    let before = total(&model, &state, &prices);
                    let best = best_form(&model, &state, &prices, (copy, one), &is_possible);
                    let gain = model.reform(&mut state, copy, one, &prices[copy], &is_possible);
                    step(0, best, &state, before, gain);
                }
                let before = total(&model, &state, &prices);
                let best = best_cross(&model, &state, &prices);
                let gain = model.cross(&mut state, &prices);
                step(1, best, &state, before, gain);
                // Some columns only, so that the next turn has more to do.
                for column in (turn..5).step_by(3) {
                    for text in 0..own.columns.all[column].texts.len() {
                        let before = total(&model, &state, &prices);
                        let best = best_place(&model, &state, &prices, (column, text));
                        let gain = model.place(&mut state, &prices, column, text);
                        step(2, best, &state, before, gain);
                    }
                }
            }
        }
        assert!(gains.iter().all(|gains| *gains > 10), "{gains:?}");
    }

    #[test]
    fn nothing_moves_after_the_best_result() {
        let mut dice = Dice(9);
        for round in 0..60 {
            let (own, way) = thrown(&mut dice, round);
            let model = own.model();
            let alleles = model.alleles();
            let owns = owns(&model, &alleles, &way);
            let prices: Vec<Prices> = (0..owns.len())
                .map(|copy| model.prices(copy, owns[copy]))
                .collect();
            let mut state = model.state(&owns, None);
            let score = model.improve(&mut state, &owns, &[true; 5]);
            check(&[score], &[total(&model, &state, &prices)]);
            agrees(&model, &state);
            for (column, own) in own.columns.all.iter().enumerate() {
                for text in 0..own.texts.len() {
                    check(
                        &[best_place(&model, &state, &prices, (column, text))],
                        &[0.0],
                    );
                }
            }
            check(&[best_cross(&model, &state, &prices)], &[0.0]);
            for (copy, own) in owns.iter().enumerate() {
                if let Some(own) = own {
                    let best = best_form(&model, &state, &prices, (copy, own), &[true; 5]);
                    check(&[best], &[0.0]);
                }
            }
        }
    }

    #[test]
    fn the_best_alleles_come_first_with_the_changes_of_their_copies() {
        let mut dice = Dice(13);
        let mut again = 0;
        for round in 0..60 {
            let (own, _) = thrown(&mut dice, round);
            let model = own.model();
            let alleles = model.alleles();
            let counts = model.all_counts();
            let is_possible: Vec<bool> = counts
                .iter()
                .map(|scores| scores[1..].iter().any(|score| *score > -12.0))
                .collect();
            let genes = own.structure.genes + own.structure.hybrids.len();
            // Each way starts with the pseudogenes of the way before it, and then once more with
            // those of the best one when it is not far behind.
            let found = model.ways(&counts, &alleles);
            let mut states: Vec<(State, f64)> = Vec::new();
            for way in &found {
                let owns = owns(&model, &alleles, way);
                let before = states
                    .last()
                    .map(|(state, _)| state.copies[genes..].to_vec());
                let mut state = model.state(&owns, before.as_deref());
                let score = model.improve(&mut state, &owns, &is_possible);
                states.push((state, score));
            }
            let most = states
                .iter()
                .map(|(_, score)| *score)
                .fold(f64::NEG_INFINITY, f64::max);
            let best = states
                .iter()
                .rfind(|(_, score)| score.total_cmp(&most).is_eq());
            let best = best.expect("a way").0.copies[genes..].to_vec();
            let mut expected = Vec::new();
            for (way, (state, score)) in found.iter().zip(states) {
                let owns = owns(&model, &alleles, way);
                let mut other = state.clone();
                other.copies.truncate(genes);
                other.copies.extend(best.iter().cloned());
                other.sum();
                let more = model.improve(&mut other, &owns, &is_possible);
                again += usize::from(more > score + 1e-6);
                let (state, score) = if score + 150.0 > most && more > score {
                    (other, more)
                } else {
                    (state, score)
                };
                let changes: Vec<Vec<usize>> = (0..genes)
                    .map(|copy| {
                        let has = |change: &usize| {
                            let place = model.columns.changes[*change];
                            place.is_some_and(|(column, text)| {
                                let is_own = model.is_gene(copy, column);
                                is_own && state.copies[copy].texts[column] == text
                            })
                        };
                        (0..5).filter(has).collect()
                    })
                    .collect();
                let names: Vec<usize> = way.iter().map(|own| alleles[*own].allele).collect();
                expected.push((names, changes, score));
            }
            expected.sort_by(|one, two| two.2.total_cmp(&one.2));
            let found = model.fits();
            check(
                &found.iter().map(|way| way.score).collect::<Vec<f64>>(),
                &expected
                    .iter()
                    .map(|(_, _, score)| *score)
                    .collect::<Vec<f64>>(),
            );
            for (way, (names, changes, _)) in found.iter().zip(expected) {
                assert_eq!((&way.alleles, &way.changes), (&names, &changes));
            }
        }
        assert!(again > 0);
    }
}
