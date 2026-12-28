//! The functions that JavaScript calls. JavaScript writes the input of a call into the inbox, and
//! it reads the answer from the outbox. Both are byte buffers in the memory of the module. The
//! module keeps the open viewers of the page, and JavaScript knows each viewer by its number.
#![allow(
    unsafe_code,
    reason = "#[unsafe(no_mangle)] names the functions, and the browser measures text for the module"
)]

use std::cell::RefCell;
use std::fmt::Write as _;

use genie_formats::fields;
use genie_formats::json::{Json, quoted};
use genie_render::svg::Face;

use crate::remote::{Answer, Request};
use crate::viewer::Viewer;
use crate::{fonts, menu};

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

/// Sets the sample table of a viewer. The inbox holds the options of the table in JSON, a 0 byte
/// and the bytes of its file.
#[unsafe(no_mangle)]
pub extern "C" fn genie_samples(viewer: u32) -> bool {
    step(viewer, |viewer| {
        INBOX.with_borrow(|inbox| {
            let (options, bytes) = split(inbox)?;
            viewer.samples(options, bytes.unwrap_or_default())
        })
    })
}

/// Goes on with the files on servers for the view of a viewer. The outbox gets JSON. Its `changed`
/// is true when the page has new data or new words to draw. Its `requests` are those that the
/// files need now.
#[unsafe(no_mangle)]
pub extern "C" fn genie_load(viewer: u32) -> bool {
    step(viewer, |viewer| {
        let changed = viewer.load();
        let requests = viewer.requests().into_iter().map(asked).collect();
        let found = object([
            ("changed", Json::Bool(changed)),
            ("requests", Json::List(requests)),
        ]);
        answer(found.write().as_bytes());
        Ok(())
    })
}

/// A request as JSON. Its answer can have up to `most` bytes. For a part of a file, it also has the
/// first byte as `from` and the byte after the last one as `to`.
fn asked((number, request): (u32, Request)) -> Json {
    let count = |count: u64| Json::Number(count as f64);
    let place = request
        .part
        .map(|(from, to)| [("from", count(from)), ("to", count(to))]);
    let keys = [
        ("number", Json::Number(f64::from(number))),
        ("url", Json::Text(request.url)),
        ("most", count(request.most)),
    ];
    object(keys.into_iter().chain(place.into_iter().flatten()))
}

fn object(keys: impl IntoIterator<Item = (&'static str, Json)>) -> Json {
    let keys = keys.into_iter().map(|(key, value)| (key.to_owned(), value));
    Json::Object(keys.collect())
}

/// True when the page still needs the answer to a request that waits for its turn. If not, the
/// viewer drops the request, and the script does not send it.
#[unsafe(no_mangle)]
pub extern "C" fn genie_wanted(viewer: u32, number: u32) -> bool {
    let mut wanted = false;
    step(viewer, |viewer| {
        wanted = viewer.wanted(number);
        Ok(())
    }) && wanted
}

/// Takes the answer to a request of a viewer. The inbox holds its bytes. The status is that of the
/// server. It is 0 when no answer came, and 413 when the answer has too many bytes.
#[unsafe(no_mangle)]
pub extern "C" fn genie_give(viewer: u32, number: u32, status: u32) -> bool {
    step(viewer, |viewer| {
        let bytes = INBOX.with_borrow_mut(std::mem::take);
        let answer = match status {
            200 => Answer::Whole(bytes),
            206 => Answer::Part(bytes),
            _ => Answer::Status(u16::try_from(status).unwrap_or(0)),
        };
        viewer.give(number, answer);
        Ok(())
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

/// Draws the page of a viewer as an SVG file with the fonts of its text, in the light or the dark
/// look. Other programs show the file as the viewer does.
#[unsafe(no_mangle)]
pub extern "C" fn genie_svg(viewer: u32, dark: bool) -> bool {
    step(viewer, |viewer| {
        answer(viewer.svg(dark, width).as_bytes());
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

/// Puts the card at a point of the last page of a viewer in the outbox, as JSON. It is the card of
/// the feature or the variant at the point, or null when nothing is there. The point is in pixels
/// from the top left corner of the page. A kept card has all its fields in full.
#[unsafe(no_mangle)]
pub extern "C" fn genie_card(viewer: u32, x: f32, y: f32, kept: bool) -> bool {
    step(viewer, |viewer| {
        if !(x.is_finite() && y.is_finite()) {
            return Err("The point of a card must be a number of pixels.".to_owned());
        }
        let card = viewer
            .card_at(x, y)
            .map_or_else(|| "null".to_owned(), |card| card.json(kept));
        answer(card.as_bytes());
        Ok(())
    })
}

/// Finds the track whose name is at a point of the last page of a viewer. The outbox gets the
/// place of the track, or null when no name is there. The point is in pixels from the top left
/// corner of the page.
#[unsafe(no_mangle)]
pub extern "C" fn genie_name(viewer: u32, x: f32, y: f32) -> bool {
    step(viewer, |viewer| {
        if !(x.is_finite() && y.is_finite()) {
            return Err("The point of a name must be a number of pixels.".to_owned());
        }
        let place = viewer.name_at(x, y).map(|place| place.to_string());
        answer(or_null(place).as_bytes());
        Ok(())
    })
}

/// Finds the track whose words for more rows are at a point of the last page of a viewer, and
/// shows all its rows after a click. The outbox gets the place of the track, or null when no such
/// words are there.
#[unsafe(no_mangle)]
pub extern "C" fn genie_more(viewer: u32, x: f32, y: f32, click: bool) -> bool {
    step(viewer, |viewer| {
        let place = viewer.more_at(x, y);
        if let Some(place) = place.filter(|_| click) {
            viewer.show_all(place);
        }
        answer(or_null(place.map(|place| place.to_string())).as_bytes());
        Ok(())
    })
}

/// Puts the names of the tracks of a viewer in the outbox, as a list in JSON. Each item has the
/// name and the box of the name on the last page, as left, top, width and height.
#[unsafe(no_mangle)]
pub extern "C" fn genie_names(viewer: u32) -> bool {
    step(viewer, |viewer| {
        let mut out = String::from("[");
        for (index, (name, (left, top, width, height))) in viewer.names().enumerate() {
            out.push_str(if index > 0 { ",[" } else { "[" });
            quoted(&mut out, name);
            let _ = write!(out, ",{left},{top},{width},{height}]");
        }
        out.push(']');
        answer(out.as_bytes());
        Ok(())
    })
}

/// Puts an item of a track of a viewer in the outbox, as JSON. It has its kept card, the point of
/// the page where the card goes, and the number of items of the track in view. The items count
/// from 0 at the left of the view. A track without such an item gives null.
#[unsafe(no_mangle)]
pub extern "C" fn genie_item(viewer: u32, track: u32, at: u32) -> bool {
    step(viewer, |viewer| {
        let found = viewer.item(track as usize, at as usize).map(|item| {
            let (x, y) = item.at;
            let (card, count) = (item.card.json(true), item.count);
            format!("{{\"card\":{card},\"x\":{x},\"y\":{y},\"count\":{count}}}")
        });
        answer(or_null(found).as_bytes());
        Ok(())
    })
}

/// Finds the track whose lane is at a height of the last page of a viewer. The outbox gets the
/// place of the track, or null when no lane is there.
#[unsafe(no_mangle)]
pub extern "C" fn genie_lane(viewer: u32, y: f32) -> bool {
    step(viewer, |viewer| {
        if !y.is_finite() {
            return Err("The height of a lane must be a number of pixels.".to_owned());
        }
        let place = viewer.lane_at(y).map(|place| place.to_string());
        answer(or_null(place).as_bytes());
        Ok(())
    })
}

/// Puts the menu of a track of a viewer in the outbox, as JSON. It is null when the viewer has
/// no track at the place.
#[unsafe(no_mangle)]
pub extern "C" fn genie_menu(viewer: u32, track: u32) -> bool {
    step(viewer, |viewer| {
        let found = viewer.menu(track as usize).map(|menu| menu.json());
        answer(or_null(found).as_bytes());
        Ok(())
    })
}

/// Puts the menu of an item of a field in a kept card of a track in the outbox, as JSON. The inbox
/// holds the label of the field, the item, and true for a field of the sample table, in JSON.
#[unsafe(no_mangle)]
pub extern "C" fn genie_field(viewer: u32, track: u32) -> bool {
    step(viewer, |viewer| {
        INBOX.with_borrow(|inbox| {
            let text = std::str::from_utf8(inbox)
                .map_err(|_| "The field is not UTF-8 text.".to_owned())?;
            let (label, item, sample) = menu::field(text)?;
            let found = viewer.field_menu(track as usize, &label, &item, sample);
            answer(or_null(found.map(|menu| menu.json())).as_bytes());
            Ok(())
        })
    })
}

/// Does the act of an item of a menu on a track of a viewer. The inbox holds the act in JSON, as
/// the menu gave it.
#[unsafe(no_mangle)]
pub extern "C" fn genie_act(viewer: u32, track: u32) -> bool {
    step(viewer, |viewer| {
        INBOX.with_borrow(|inbox| {
            let text =
                std::str::from_utf8(inbox).map_err(|_| "The act is not UTF-8 text.".to_owned())?;
            viewer.act(track as usize, menu::act(text)?)
        })
    })
}

/// True when the inbox holds a number, as genie reads the numbers of fields. The buttons of the
/// number field of a menu work only for a number.
#[unsafe(no_mangle)]
pub extern "C" fn genie_number() -> bool {
    INBOX.with_borrow(|inbox| {
        std::str::from_utf8(inbox)
            .ok()
            .and_then(fields::number)
            .is_some()
    })
}

/// A value as JSON, or null when there is none.
fn or_null(value: Option<String>) -> String {
    value.unwrap_or_else(|| "null".to_owned())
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

/// Puts the look of the app in the outbox, as JSON. It has the numbers of the controls, the
/// places of the cards and the style of the script.
#[unsafe(no_mangle)]
pub extern "C" fn genie_look() {
    answer(crate::look::json().as_bytes());
}

fn answer(bytes: &[u8]) {
    OUTBOX.with_borrow_mut(|outbox| {
        outbox.clear();
        outbox.extend_from_slice(bytes);
    });
}

#[cfg(test)]
mod tests {
    use genie_formats::json;

    use super::{
        INBOX, OUTBOX, genie_act, genie_add, genie_card, genie_close, genie_draw, genie_field,
        genie_font, genie_give, genie_goto, genie_inbox, genie_lane, genie_load, genie_locus,
        genie_look, genie_menu, genie_name, genie_number, genie_open, genie_outbox_length,
        genie_pan, genie_size, genie_svg, genie_version, genie_wanted, genie_zoom,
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
        send(&[br#"{"name": "a.cram"}"#, b""]);
        assert!(!genie_add(viewer));
        assert!(outbox().starts_with("genie cannot show tracks of type \"cram\""));
    }

    /// The script sends the requests that the files of tracks need, and it gives their answers by
    /// their numbers.
    #[test]
    fn files_on_servers_come_through_requests() {
        let viewer = open();
        let load = || {
            assert!(genie_load(viewer), "{}", outbox());
            json::parse(&outbox()).unwrap()
        };
        let found = |changed: bool, requests: &str| {
            let found = format!(r#"{{"changed": {changed}, "requests": [{requests}]}}"#);
            json::parse(&found).unwrap()
        };
        assert_eq!(load(), found(false, ""));
        send(&[br#"{"url": "https://example.org/genes.bed?v=2"}"#, b""]);
        assert!(genie_add(viewer), "{}", outbox());
        let bed = r#"{"number": 1, "url": "https://example.org/genes.bed?v=2", "most": 33554432}"#;
        assert_eq!(load(), found(false, bed));
        assert_eq!(load(), found(false, ""));
        assert!(genie_wanted(viewer, 1));
        assert!(!genie_wanted(viewer, 2));
        send(&[b"chr17\t1010\t1100\tBRCA1-201\n"]);
        assert!(genie_give(viewer, 1, 200), "{}", outbox());
        assert!(!genie_wanted(viewer, 1));
        assert_eq!(load(), found(true, ""));
        assert!(genie_draw(viewer, false));
        assert!(outbox().contains(">BRCA1-201<"), "{}", outbox());

        send(&[br#"{"url": "reads.bam", "index": "reads.csi"}"#, b""]);
        assert!(genie_add(viewer), "{}", outbox());
        let part = r#"{"number": 2, "url": "reads.bam", "most": 4194304, "from": 0, "to": 65536}"#;
        let index = r#"{"number": 3, "url": "reads.csi", "most": 33554432}"#;
        assert_eq!(load(), found(false, &format!("{part}, {index}")));
        send(&[b""]);
        assert!(genie_give(viewer, 3, 404), "{}", outbox());
        assert_eq!(load(), found(true, ""));
        assert!(genie_draw(viewer, false));
        let words = "The server answered 404 for reads.csi.";
        assert!(outbox().contains(words), "{}", outbox());

        assert!(!genie_load(9));
        assert_eq!(outbox(), "No viewer has the number 9.");
        assert!(!genie_wanted(9, 1));
        assert!(!genie_give(9, 1, 200));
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

    /// The card at a point of the last page is JSON, or null where no feature or variant is.
    #[test]
    fn cards_come_as_json() {
        let viewer = open();
        send(&[
            br#"{"name": "genes.bed"}"#,
            b"chr17\t1002\t1012\tBRCA1-201\n",
        ]);
        assert!(genie_add(viewer), "{}", outbox());
        assert!(genie_card(viewer, 10.0, 0.0, false));
        assert_eq!(outbox(), "null");
        assert!(genie_draw(viewer, false));
        let cards: Vec<String> = (0..200)
            .filter_map(|y| {
                assert!(genie_card(viewer, 10.0, y as f32, true));
                Some(outbox()).filter(|card| card != "null")
            })
            .collect();
        assert_ne!(cards.len(), 0);
        assert!(
            cards
                .iter()
                .all(|card| card.starts_with("{\"title\":\"BRCA1-201\"")),
            "{cards:?}"
        );
        assert!(!genie_card(viewer, f32::NAN, 1.0, false));
        assert_eq!(outbox(), "The point of a card must be a number of pixels.");
    }
    #[test]
    fn pictures_hold_the_fonts_of_their_text() {
        let viewer = open();
        assert!(genie_svg(viewer, false));
        let start =
            "@font-face{font-family:\"Inter\";font-weight:400;src:url(data:font/woff;base64,d09GR";
        assert!(
            outbox().contains(start),
            "{}",
            outbox().chars().take(300).collect::<String>()
        );
        assert!(genie_draw(viewer, false));
        assert!(!outbox().contains("@font-face"));
        genie_close(viewer);
        assert!(!genie_svg(viewer, false));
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

    #[test]
    fn the_look_of_the_app_goes_in_the_outbox() {
        genie_look();
        let look = OUTBOX.with_borrow(Clone::clone);
        assert_eq!(look, crate::look::json().into_bytes());
    }

    /// The script finds the names and the lanes of tracks on the last page. It gets the menus of
    /// tracks and of fields, and the module does the acts of their items.
    #[test]
    fn tracks_have_menus_that_change_them() {
        let viewer = open();
        let genes = b"chr17\t1010\t1100\tA\t0\t+\nchr17\t1020\t1110\tB\t0\t+\n";
        send(&[br#"{"name": "genes.bed"}"#, genes]);
        assert!(genie_add(viewer), "{}", outbox());
        assert!(genie_draw(viewer, false));
        let named: Vec<f32> = (0..200)
            .map(|y| y as f32)
            .filter(|&y| {
                assert!(genie_name(viewer, 3.0, y));
                outbox() == "0"
            })
            .collect();
        assert_ne!(named.len(), 0);
        assert!(genie_name(viewer, 300.0, named[0]));
        assert_eq!(outbox(), "null");
        assert!(genie_lane(viewer, named[0]));
        assert_eq!(outbox(), "0");
        assert!(genie_lane(viewer, 1.0));
        assert_eq!(outbox(), "null");
        assert!(genie_menu(viewer, 0));
        let menu = outbox();
        let first =
            r#"{"kind":"choice","words":"Expanded","chosen":true,"act":{"mode":"expanded"}}"#;
        assert!(menu.contains(first), "{menu}");
        assert!(genie_menu(viewer, 5));
        assert_eq!(outbox(), "null");
        send(&[br#"{"mode": "collapsed"}"#]);
        assert!(genie_act(viewer, 0), "{}", outbox());
        assert!(genie_menu(viewer, 0));
        let collapsed = r#""words":"Collapsed","chosen":true"#;
        assert!(outbox().contains(collapsed), "{}", outbox());
        send(&[br#"{"label": "Column 7", "item": "2.5"}"#]);
        assert!(genie_field(viewer, 0), "{}", outbox());
        let field = outbox();
        assert!(field.starts_with(r#"{"width":240,"clip":true,"#), "{field}");
        assert!(
            field.contains(r#"{"kind":"bounds","label":"Column 7""#),
            "{field}"
        );
        let faults: [(Step, &[u8], &str); 3] = [
            (
                |viewer| genie_act(viewer, 0),
                br#"{"hue": 9}"#,
                r#"genie does not know the act {"hue": 9}."#,
            ),
            (
                |viewer| genie_field(viewer, 0),
                br#"{"item": "x"}"#,
                "The field of a card needs a label and an item.",
            ),
            (
                |viewer| genie_act(viewer, 0),
                &[0xFF],
                "The act is not UTF-8 text.",
            ),
        ];
        for (call, input, fault) in faults {
            send(&[input]);
            assert!(!call(viewer));
            assert_eq!(outbox(), fault);
        }
        assert!(!genie_name(viewer, f32::NAN, 1.0));
        assert_eq!(outbox(), "The point of a name must be a number of pixels.");
        assert!(!genie_lane(viewer, f32::INFINITY));
        assert_eq!(outbox(), "The height of a lane must be a number of pixels.");
    }

    /// The buttons of the number field of a menu work for the numbers that genie reads in fields.
    #[test]
    fn numbers_are_the_numbers_of_fields() {
        for (text, number) in [
            (" 2.5 ", true),
            ("-1e-3", true),
            ("many", false),
            ("inf", false),
        ] {
            send(&[text.as_bytes()]);
            assert_eq!(genie_number(), number, "{text}");
        }
    }
}
