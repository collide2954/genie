//! The functions that JavaScript calls. JavaScript writes the input of a call into the inbox, and
//! it reads the answer from the outbox. Both are byte buffers in the memory of the module. The
//! module keeps the open viewers of the page, and JavaScript knows each viewer by its number.
#![allow(
    unsafe_code,
    reason = "#[unsafe(no_mangle)] names the functions, and the browser measures text for the module"
)]

use std::cell::RefCell;

use genie_render::svg::Face;

use crate::fonts;
use crate::viewer::Viewer;

thread_local! {
    static INBOX: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
    static OUTBOX: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
    /// The open viewers. The number of a viewer is its place plus 1, so 0 is never a viewer.
    static VIEWERS: RefCell<Vec<Option<Viewer>>> = const { RefCell::new(Vec::new()) };
}

#[cfg(target_arch = "wasm32")]
#[link(wasm_import_module = "genie")]
unsafe extern "C" {
    /// Gives the width in pixels of a text at a size in pixels, in the face with the number
    /// `face`. The text is `length` bytes of UTF-8 at `text`. The browser measures it with the
    /// fonts of the viewer.
    fn measure(text: *const u8, length: usize, size: f32, face: u32) -> f32;
}

/// The width in pixels of a text at a size in a face, as the browser shows it.
#[cfg(target_arch = "wasm32")]
fn width(content: &str, size: f32, face: Face) -> f32 {
    // The call is safe. The browser only reads the bytes of the text, and only during the call.
    unsafe {
        measure(
            content.as_ptr(),
            content.len(),
            size,
            fonts::number(face) as u32,
        )
    }
}

/// The width of a text outside a browser, for the tests. Each letter is 0.6 of the size wide.
#[cfg(not(target_arch = "wasm32"))]
fn width(content: &str, size: f32, _: Face) -> f32 {
    content.chars().count() as f32 * size * 0.6
}

/// Opens a viewer. The inbox holds its options in JSON. A 0 byte and the sequence of the
/// reference can follow them. Gives the number of the viewer, or 0 with the fault in the outbox.
#[unsafe(no_mangle)]
pub extern "C" fn genie_open() -> u32 {
    let opened = INBOX.with_borrow(|inbox| {
        let (options, sequence) = split(inbox)?;
        Viewer::open_with(options, sequence)
    });
    match opened {
        Ok(viewer) => VIEWERS.with_borrow_mut(|viewers| {
            let free = viewers.iter().position(Option::is_none);
            let place = free.unwrap_or(viewers.len());
            if free.is_none() {
                viewers.push(None);
            }
            viewers[place] = Some(viewer);
            place as u32 + 1
        }),
        Err(fault) => {
            answer(fault.as_bytes());
            0
        }
    }
}

/// Adds a track to a viewer. The inbox holds the options of the track in JSON, a 0 byte and the
/// bytes of its file.
#[unsafe(no_mangle)]
pub extern "C" fn genie_add(viewer: u32) -> bool {
    step(viewer, |viewer| {
        INBOX.with_borrow(|inbox| {
            let (options, bytes) = split(inbox)?;
            viewer.add(options, bytes.unwrap_or_default())
        })
    })
}

/// Closes a viewer and frees its memory.
#[unsafe(no_mangle)]
pub extern "C" fn genie_close(viewer: u32) {
    VIEWERS.with_borrow_mut(|viewers| {
        if let Some(place) = (viewer as usize)
            .checked_sub(1)
            .and_then(|place| viewers.get_mut(place))
        {
            *place = None;
        }
        while viewers.last().is_some_and(Option::is_none) {
            viewers.pop();
        }
    });
}

/// Puts the page of a viewer in the outbox as SVG, in the light or the dark look.
#[unsafe(no_mangle)]
pub extern "C" fn genie_draw(viewer: u32, dark: bool) -> bool {
    step(viewer, |viewer| {
        answer(viewer.page(dark, width).as_bytes());
        Ok(())
    })
}

/// Moves the view of a viewer by a number of pixels. A positive number moves the data to the
/// right.
#[unsafe(no_mangle)]
pub extern "C" fn genie_pan(viewer: u32, pixels: f64) -> bool {
    step(viewer, |viewer| {
        if !pixels.is_finite() {
            return Err("The move must be a number of pixels.".to_owned());
        }
        viewer.pan(pixels);
        Ok(())
    })
}

/// Zooms the view of a viewer in by a factor, or out by a factor under 1. The point at `at`
/// pixels from the left stays in place.
#[unsafe(no_mangle)]
pub extern "C" fn genie_zoom(viewer: u32, factor: f64, at: f64) -> bool {
    step(viewer, |viewer| {
        if !(factor.is_finite() && factor > 0.0) {
            return Err("The zoom factor must be a number above 0.".to_owned());
        }
        if !at.is_finite() {
            return Err("The place of the zoom must be a number of pixels.".to_owned());
        }
        viewer.zoom(factor, at);
        Ok(())
    })
}

/// Gives the view of a viewer a new width in pixels.
#[unsafe(no_mangle)]
pub extern "C" fn genie_size(viewer: u32, pixels: f64) -> bool {
    step(viewer, |viewer| {
        if !(pixels.is_finite() && pixels >= 1.0) {
            return Err("The width must be a number of pixels from 1.".to_owned());
        }
        viewer.resize(pixels);
        Ok(())
    })
}

/// Shows the locus in the inbox, such as chr17:43,044,295-43,125,483.
#[unsafe(no_mangle)]
pub extern "C" fn genie_goto(viewer: u32) -> bool {
    step(viewer, |viewer| {
        INBOX.with_borrow(|inbox| {
            let locus = std::str::from_utf8(inbox)
                .map_err(|_| "The locus is not UTF-8 text.".to_owned())?;
            viewer.goto(locus)
        })
    })
}

/// Puts the locus of the view of a viewer in the outbox.
#[unsafe(no_mangle)]
pub extern "C" fn genie_locus(viewer: u32) -> bool {
    step(viewer, |viewer| {
        answer(viewer.locus().as_bytes());
        Ok(())
    })
}

/// Puts the font of a face in the outbox, by the number of the face. Gives false for a number
/// with no font.
#[unsafe(no_mangle)]
pub extern "C" fn genie_font(face: u32) -> bool {
    match fonts::FONTS.get(face as usize) {
        Some(font) => {
            answer(font);
            true
        }
        None => false,
    }
}

/// Does a step on an open viewer. Gives false with the fault in the outbox when no viewer has the
/// number or when the step fails.
fn step(viewer: u32, act: impl FnOnce(&mut Viewer) -> Result<(), String>) -> bool {
    let done = VIEWERS.with_borrow_mut(|viewers| {
        match (viewer as usize)
            .checked_sub(1)
            .and_then(|place| viewers.get_mut(place))
            .and_then(Option::as_mut)
        {
            Some(found) => act(found),
            None => Err(format!("No viewer has the number {viewer}.")),
        }
    });
    done.map_err(|fault| answer(fault.as_bytes())).is_ok()
}

/// The options at the start of an input, and the bytes after its first 0 byte. JSON text has no
/// 0 byte, so the first 0 byte ends the options.
fn split(input: &[u8]) -> Result<(&str, Option<&[u8]>), String> {
    let (options, rest) = match input.iter().position(|&byte| byte == 0) {
        Some(at) => (&input[..at], Some(&input[at + 1..])),
        None => (input, None),
    };
    let options =
        std::str::from_utf8(options).map_err(|_| "The options are not UTF-8 text.".to_owned())?;
    Ok((options, rest))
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
    use super::{
        INBOX, OUTBOX, genie_add, genie_close, genie_draw, genie_font, genie_goto, genie_inbox,
        genie_locus, genie_open, genie_outbox_length, genie_pan, genie_size, genie_version,
        genie_zoom,
    };

    const OPTIONS: &str = r#"{"reference": {"name": "chr17", "start": 1001}, "width": 400}"#;

    /// A step on a viewer, by its number.
    type Step = fn(u32) -> bool;

    /// Writes the parts into the inbox with a 0 byte between them, as the script of the viewer
    /// does.
    fn send(parts: &[&[u8]]) {
        INBOX.with_borrow_mut(|inbox| {
            inbox.clear();
            for (index, part) in parts.iter().enumerate() {
                if index > 0 {
                    inbox.push(0);
                }
                inbox.extend_from_slice(part);
            }
        });
    }

    fn outbox() -> String {
        OUTBOX.with_borrow(|outbox| String::from_utf8_lossy(outbox).into_owned())
    }

    fn open() -> u32 {
        send(&[OPTIONS.as_bytes(), "ACGT".repeat(50).as_bytes()]);
        genie_open()
    }

    fn locus(viewer: u32) -> String {
        assert!(genie_locus(viewer), "{}", outbox());
        outbox()
    }

    #[test]
    fn viewers_open_draw_and_close() {
        let viewer = open();
        assert_eq!(viewer, 1, "{}", outbox());
        assert!(genie_draw(viewer, false));
        assert!(outbox().starts_with("<svg"), "{}", outbox());
        assert_eq!(locus(viewer), "chr17:1,001-1,200");
        genie_close(viewer);
        assert!(!genie_draw(viewer, false));
        assert_eq!(outbox(), "No viewer has the number 1.");
        assert_eq!(open(), 1);
        assert_eq!(open(), 2);
        genie_close(1);
        assert_eq!(open(), 1);
    }

    #[test]
    fn faults_of_the_options_are_in_the_outbox() {
        send(&[b"{}"]);
        assert_eq!(genie_open(), 0);
        assert_eq!(outbox(), "The options have no reference.");
        send(&[&[0xFF]]);
        assert_eq!(genie_open(), 0);
        assert_eq!(outbox(), "The options are not UTF-8 text.");
    }

    #[test]
    fn tracks_follow_their_options() {
        let viewer = open();
        send(&[
            br#"{"name": "genes.bed"}"#,
            b"chr17\t1010\t1100\tBRCA1-201\n",
        ]);
        assert!(genie_add(viewer), "{}", outbox());
        assert!(genie_draw(viewer, true));
        assert!(outbox().contains(">BRCA1-201<"), "{}", outbox());
        send(&[br#"{"name": "a.bam"}"#, b""]);
        assert!(!genie_add(viewer));
        assert!(outbox().starts_with("genie cannot show tracks of type \"bam\""));
    }

    #[test]
    fn the_view_moves_zooms_and_goes_to_loci() {
        let viewer = open();
        assert!(genie_zoom(viewer, 2.0, 0.0));
        assert_eq!(locus(viewer), "chr17:1,001-1,100");
        assert!(genie_pan(viewer, -200.0));
        assert_eq!(locus(viewer), "chr17:1,051-1,150");
        send(&[b"chr17:1,101-1,150"]);
        assert!(genie_goto(viewer), "{}", outbox());
        assert_eq!(locus(viewer), "chr17:1,101-1,150");
        send(&[b"chr1:1-10"]);
        assert!(!genie_goto(viewer));
        assert_eq!(outbox(), "The reference has only chr17.");
        assert!(genie_size(viewer, 200.0));
        assert!(genie_draw(viewer, false));
        assert!(outbox().contains("width=\"200\""), "{}", outbox());
    }

    #[test]
    fn steps_need_a_viewer_and_real_numbers() {
        assert!(!genie_pan(7, 1.0));
        assert_eq!(outbox(), "No viewer has the number 7.");
        assert!(!genie_pan(0, 1.0));
        let viewer = open();
        let steps: [(Step, &str); 4] = [
            (
                |viewer| genie_pan(viewer, f64::INFINITY),
                "The move must be a number of pixels.",
            ),
            (
                |viewer| genie_zoom(viewer, 0.0, 0.0),
                "The zoom factor must be a number above 0.",
            ),
            (
                |viewer| genie_zoom(viewer, 2.0, f64::NAN),
                "The place of the zoom must be a number of pixels.",
            ),
            (
                |viewer| genie_size(viewer, 0.5),
                "The width must be a number of pixels from 1.",
            ),
        ];
        for (step, error) in steps {
            assert!(!step(viewer), "{error}");
            assert_eq!(outbox(), error);
        }
        assert_eq!(locus(viewer), "chr17:1,001-1,200");
    }

    #[test]
    fn the_fonts_are_in_the_outbox() {
        assert!(genie_font(3));
        assert!(OUTBOX.with_borrow(|outbox| outbox.starts_with(b"wOFF")));
        assert!(!genie_font(4));
    }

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
