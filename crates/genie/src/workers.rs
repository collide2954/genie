//! The threads that load data and do other work away from the window.

use std::io;
use std::num::NonZeroUsize;
use std::thread;

use iced::futures::executor::{ThreadPool, block_on};

/// The fewest threads, so that one slow server does not hold up the data of all other tracks.
const FEWEST: usize = 2;

/// The threads of the background work. They leave one core to the window, so that a pan stays
/// even while the data of all tracks loads.
pub struct Workers(ThreadPool);

impl iced::Executor for Workers {
    fn new() -> Result<Self, io::Error> {
        let cores = thread::available_parallelism().map_or(1, NonZeroUsize::get);
        ThreadPool::builder()
            .pool_size(threads(cores))
            .name_prefix("genie-work-")
            .create()
            .map(Self)
    }

    fn spawn(&self, future: impl Future<Output = ()> + Send + 'static) {
        self.0.spawn_ok(future);
    }

    fn block_on<T>(&self, future: impl Future<Output = T>) -> T {
        block_on(future)
    }
}

/// The number of threads on a computer with a number of cores.
fn threads(cores: usize) -> usize {
    cores.saturating_sub(1).max(FEWEST)
}

#[cfg(test)]
mod tests {
    use std::sync::mpsc;
    use std::thread;
    use std::time::Duration;

    use iced::Executor;

    use super::{Workers, threads};

    #[test]
    fn one_core_stays_free_for_the_window() {
        let counts: Vec<usize> = [1, 2, 3, 4, 16].into_iter().map(threads).collect();
        assert_eq!(counts, [2, 2, 2, 3, 15]);
    }

    #[test]
    fn work_runs_on_the_threads_of_the_pool() {
        let workers = Workers::new().unwrap();
        let (sender, names) = mpsc::channel();
        workers.spawn(async move {
            let _ = sender.send(thread::current().name().map(str::to_owned));
        });
        let name = names.recv_timeout(Duration::from_secs(20)).unwrap();
        assert!(name.unwrap().starts_with("genie-work-"));
        assert_eq!(workers.block_on(async { 7 }), 7);
    }
}
