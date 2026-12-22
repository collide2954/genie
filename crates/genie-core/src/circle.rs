//! Contigs one after the other around a circle, clockwise from the top. A place on the circle is a
//! part of a turn, from 0 at the top to 1 at the top again.

/// The places of contigs around a circle.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Circle {
    lengths: Vec<u64>,
    /// The place of the start of each contig.
    starts: Vec<f64>,
    /// The part of a turn for a base.
    base: f64,
}

impl Circle {
    /// The circle of contigs of these lengths, with a gap after each of them. The gap is a part of
    /// a turn. The end of a single contig meets its start, so it has no gap.
    pub fn new(lengths: &[u64], gap: f64) -> Self {
        let gap = if lengths.len() > 1 { gap } else { 0.0 };
        let total: u64 = lengths.iter().sum();
        let free = (1.0 - gap * lengths.len() as f64).max(0.0);
        let base = free / total.max(1) as f64;
        let mut at = 0.0;
        let starts = lengths.iter().map(|length| {
            let start = at;
            at += *length as f64 * base + gap;
            start
        });
        Self {
            starts: starts.collect(),
            lengths: lengths.to_vec(),
            base,
        }
    }

    /// The number of contigs.
    pub fn count(&self) -> usize {
        self.lengths.len()
    }

    pub fn length(&self, contig: usize) -> u64 {
        self.lengths[contig]
    }

    /// The place of a position of a contig. A position after the end of the contig is at its end.
    pub fn turn(&self, contig: usize, position: u64) -> f64 {
        let position = position.min(self.lengths[contig]);
        self.starts[contig] + position as f64 * self.base
    }

    /// The contig and the position at a place. A place in a gap has none.
    pub fn at(&self, turn: f64) -> Option<(usize, u64)> {
        let turn = turn.rem_euclid(1.0);
        let contig = self.starts.partition_point(|start| *start <= turn);
        let contig = contig.checked_sub(1)?;
        let position = (turn - self.starts[contig]) / self.base;
        let length = self.lengths[contig];
        (position < length as f64).then_some((contig, position as u64))
    }
}

/// The shorter way between two places, from 0 to a half.
pub fn apart(one: f64, other: f64) -> f64 {
    let away = (one - other).rem_euclid(1.0);
    away.min(1.0 - away)
}

#[cfg(test)]
mod tests {
    use super::{Circle, apart};

    fn near(one: f64, other: f64) -> bool {
        (one - other).abs() < 1e-12
    }

    #[test]
    fn a_single_contig_closes_the_circle() {
        let circle = Circle::new(&[1_000], 0.1);
        assert_eq!((circle.count(), circle.length(0)), (1, 1_000));
        assert!(near(circle.turn(0, 0), 0.0));
        assert!(near(circle.turn(0, 250), 0.25));
        assert!(near(circle.turn(0, 2_000), 1.0));
        assert_eq!(circle.at(0.25), Some((0, 250)));
        assert_eq!(circle.at(1.25), Some((0, 250)));
        assert_eq!(circle.at(-0.25), Some((0, 750)));
    }

    /// Two contigs of 300 and 100 bases with gaps of a tenth of a turn have 0.6 and 0.2 of it.
    #[test]
    fn contigs_have_their_share_and_a_gap() {
        let circle = Circle::new(&[300, 100], 0.1);
        for (contig, position, turn) in [(0, 0, 0.0), (0, 300, 0.6), (1, 0, 0.7), (1, 100, 0.9)] {
            assert!(
                near(circle.turn(contig, position), turn),
                "{contig} {position}"
            );
        }
        assert_eq!(circle.at(0.3), Some((0, 150)));
        assert_eq!(circle.at(0.8), Some((1, 50)));
        for gap in [0.65, 0.95] {
            assert_eq!(circle.at(gap), None, "{gap}");
        }
        for contig in 0..2 {
            for position in (0..circle.length(contig)).step_by(7) {
                let turn = circle.turn(contig, position) + 1e-9;
                assert_eq!(circle.at(turn), Some((contig, position)));
            }
        }
    }

    /// The end of a contig is after its last base, so it is in the gap. These parts of a turn have
    /// no rounding.
    #[test]
    fn the_end_of_a_contig_is_in_the_gap() {
        let circle = Circle::new(&[2, 2], 0.25);
        assert_eq!(circle.at(0.1875), Some((0, 1)));
        assert_eq!(circle.at(0.25), None);
        assert_eq!(circle.at(0.5), Some((1, 0)));
    }

    #[test]
    fn a_circle_without_bases_has_no_places() {
        let circle = Circle::new(&[], 0.1);
        assert_eq!((circle.count(), circle.at(0.5)), (0, None));
        assert_eq!(Circle::new(&[0], 0.1).at(0.5), None);
    }

    #[test]
    fn the_shorter_way_goes_over_the_top() {
        assert!(near(apart(0.1, 0.3), 0.2));
        assert!(near(apart(0.95, 0.05), 0.1));
        assert!(near(apart(0.0, 0.5), 0.5));
        assert!(near(apart(0.4, 0.4), 0.0));
    }
}
