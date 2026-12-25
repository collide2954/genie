//! Frees large data away from the thread of the window.
//!
//! The reads of a lane are tens of thousands of small pieces of memory. To free them takes longer
//! than a frame, so a pan stops for a moment each time new data takes the place of the old data.

use std::sync::{LazyLock, mpsc};
use std::thread;

type Load = Box<dyn Send>;

/// The way to the thread that frees data, or nothing when the system did not start it.
static SPARE: LazyLock<Option<mpsc::Sender<Load>>> = LazyLock::new(|| {
    let (sender, loads) = mpsc::channel::<Load>();
    let work = move || loads.into_iter().for_each(drop);
    let thread = thread::Builder::new().name("genie-free".to_owned());
    thread.spawn(work).ok().map(|_| sender)
});

/// Frees data on a thread of its own. When this thread is not there, the data is freed here.
pub fn free(data: impl Send + 'static) {
    if let Some(spare) = &*SPARE {
        // A thread that ended gives the data back in the error, which frees it here.
        let _ = spare.send(Box::new(data));
    }
}

#[cfg(test)]
mod tests {
    use std::sync::mpsc::{self, Sender};
    use std::thread;
    use std::time::Duration;

    /// Tells the name of the thread that frees it.
    struct Probe(Sender<Option<String>>);

    impl Drop for Probe {
        fn drop(&mut self) {
            let _ = self.0.send(thread::current().name().map(str::to_owned));
        }
    }

    #[test]
    fn data_is_freed_on_a_thread_of_its_own() {
        let (sender, names) = mpsc::channel();
        for _ in 0..2 {
            super::free(vec![Probe(sender.clone())]);
            let name = names.recv_timeout(Duration::from_secs(20)).unwrap();
            assert_eq!(name.as_deref(), Some("genie-free"));
        }
    }
}
