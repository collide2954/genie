//! A limit on the questions to a web service in a minute.

use std::collections::VecDeque;
use std::sync::{Mutex, PoisonError};
use std::time::{Duration, Instant};

const MINUTE: Duration = Duration::from_secs(60);

/// The questions to a web service in the last minute, and the most that genie asks.
pub(crate) struct Pace {
    most: usize,
    asked: Mutex<VecDeque<Instant>>,
}

impl Pace {
    /// A pace of at most this number of questions in a minute.
    pub(crate) const fn new(most: usize) -> Self {
        Self {
            most,
            asked: Mutex::new(VecDeque::new()),
        }
    }

    /// Counts a question at a time when it keeps to the limit. If not, it gives the wait until
    /// the oldest question is a minute old.
    fn turn(&self, now: Instant) -> Option<Duration> {
        let mut asked = self.asked.lock().unwrap_or_else(PoisonError::into_inner);
        while asked
            .front()
            .is_some_and(|time| now.duration_since(*time) >= MINUTE)
        {
            asked.pop_front();
        }
        match asked.front() {
            Some(first) if asked.len() >= self.most => {
                Some(MINUTE.saturating_sub(now.duration_since(*first)))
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
    }
}
