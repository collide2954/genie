//! A limit on the questions to a web service in a minute or another span of time.

use std::collections::VecDeque;
use std::sync::{Mutex, PoisonError};
use std::time::{Duration, Instant};

const MINUTE: Duration = Duration::from_secs(60);

/// The questions to a web service in the last span of time, and the most that genie asks.
pub(crate) struct Pace {
    most: usize,
    span: Duration,
    asked: Mutex<VecDeque<Instant>>,
}

impl Pace {
    /// A pace of at most this number of questions in a minute.
    pub(crate) const fn new(most: usize) -> Self {
        Self::within(most, MINUTE)
    }

    /// A pace of at most this number of questions in a span of time.
    pub(crate) const fn within(most: usize, span: Duration) -> Self {
        Self {
            most,
            span,
            asked: Mutex::new(VecDeque::new()),
        }
    }

    /// Counts a question at a time when it keeps to the limit. If not, it gives the wait until
    /// the oldest question no longer counts.
    fn turn(&self, now: Instant) -> Option<Duration> {
        let mut asked = self.asked.lock().unwrap_or_else(PoisonError::into_inner);
        while asked
            .front()
            .is_some_and(|time| now.duration_since(*time) >= self.span)
        {
            asked.pop_front();
        }
        match asked.front() {
            Some(first) if asked.len() >= self.most => {
                Some(self.span.saturating_sub(now.duration_since(*first)))
            }
            _ => {
                asked.push_back(now);
                None
            }
        }
    }

    /// Waits until a question keeps to the limit, and counts it.
    pub(crate) fn wait(&self) {
        while let Some(wait) = self.turn(Instant::now()) {
            std::thread::sleep(wait);
        }
    }
}

#[cfg(test)]
mod tests {
    use std::time::{Duration, Instant};

    use super::Pace;

    #[test]
    fn questions_over_the_limit_wait_for_the_oldest_one() {
        let pace = Pace::new(2);
        let start = Instant::now();
        let at = |seconds| start + Duration::from_secs(seconds);
        assert_eq!(pace.turn(at(0)), None);
        assert_eq!(pace.turn(at(10)), None);
        assert_eq!(pace.turn(at(15)), Some(Duration::from_secs(45)));
        assert_eq!(
            pace.turn(at(60)),
            None,
            "the first question is a minute old"
        );
        assert_eq!(pace.turn(at(61)), Some(Duration::from_secs(9)));
        let pace = Pace::within(1, Duration::from_secs(5));
        assert_eq!(pace.turn(at(0)), None);
        assert_eq!(pace.turn(at(2)), Some(Duration::from_secs(3)));
        assert_eq!(pace.turn(at(5)), None);
    }

    #[test]
    fn a_question_waits_for_its_turn() {
        let span = Duration::from_millis(60);
        let pace = Pace::within(1, span);
        let start = Instant::now();
        pace.wait();
        pace.wait();
        assert!(start.elapsed() >= span);
    }
}
