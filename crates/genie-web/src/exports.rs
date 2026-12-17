//! The functions that JavaScript calls. JavaScript writes the input of a call into the inbox, and
//! it reads the answer from the outbox. Both are byte buffers in the memory of the module.
#![allow(
    unsafe_code,
    reason = "#[unsafe(no_mangle)] gives the functions their names in the module"
)]

use std::cell::RefCell;

thread_local! {
    static INBOX: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
    static OUTBOX: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
}

/// Makes the inbox `length` bytes long and gives its place in memory. JavaScript then writes the
/// input of its next call there.
#[unsafe(no_mangle)]
pub extern "C" fn genie_inbox(length: usize) -> *mut u8 {
    INBOX.with_borrow_mut(|inbox| {
        inbox.clear();
        inbox.resize(length, 0);
        inbox.as_mut_ptr()
    })
}

/// The place in memory of the answer of the last call.
#[unsafe(no_mangle)]
pub extern "C" fn genie_outbox() -> *const u8 {
    OUTBOX.with_borrow(Vec::as_ptr)
}

/// The length in bytes of the answer of the last call.
#[unsafe(no_mangle)]
pub extern "C" fn genie_outbox_length() -> usize {
    OUTBOX.with_borrow(Vec::len)
}

/// Puts the version of genie in the outbox.
#[unsafe(no_mangle)]
pub extern "C" fn genie_version() {
    answer(crate::VERSION.as_bytes());
}

fn answer(bytes: &[u8]) {
    OUTBOX.with_borrow_mut(|outbox| {
        outbox.clear();
        outbox.extend_from_slice(bytes);
    });
}

#[cfg(test)]
mod tests {
    use super::{INBOX, OUTBOX, genie_inbox, genie_outbox_length, genie_version};

    #[test]
    fn the_inbox_has_room_for_the_next_input() {
        genie_inbox(5);
        assert_eq!(INBOX.with_borrow(Clone::clone), [0; 5]);
        genie_inbox(2);
        assert_eq!(INBOX.with_borrow(Vec::len), 2);
    }

    #[test]
    fn the_outbox_holds_the_version() {
        genie_version();
        let version = OUTBOX.with_borrow(Clone::clone);
        assert_eq!(version, crate::VERSION.as_bytes());
        assert_eq!(genie_outbox_length(), crate::VERSION.len());
    }
}
