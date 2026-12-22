//! A cut of a Hi-C map for a page of the web viewer, as text in gzip. The first line has the size
//! of the bins, the kind of the values and the normalization. Each other line is a contact with
//! its first bin, the distance to its second bin in bins, and its value.

use std::fmt::Write as _;

use genie_core::contact::ContactMap;

use crate::gzip;

/// The start of the first line.
const MAGIC: &str = "#genie contacts";
const RATIOS: &str = "ratios";
const COUNTS: &str = "counts";
/// The fault of data that is not a cut, as the file of a map.
pub const NOT_A_CUT: &str = "The data is not a cut of a Hi-C map. Make the cut with genie page or \
    with the export dialog.";

/// The bytes of the cut of a map with the normalization of its values.
pub fn write(map: &ContactMap, normalization: &str) -> Vec<u8> {
    let kind = if map.ratio { RATIOS } else { COUNTS };
    let mut text = format!("{MAGIC}\t{}\t{kind}\t{normalization}\n", map.bin);
    for (first, second, value) in &map.contacts {
        // A write to a string has no faults.
        let _ = writeln!(text, "{first}\t{}\t{value}", second.saturating_sub(*first));
    }
    gzip::compress(text.as_bytes())
}

/// The map of the text of a cut, and the normalization of its values. Nothing for another text.
pub fn read(text: &str) -> Option<(ContactMap, String)> {
    let mut lines = text.lines();
    let mut head = lines.next()?.split('\t');
    if head.next()? != MAGIC {
        return None;
    }
    let bin = head.next()?.parse::<u64>().ok().filter(|bin| *bin > 0)?;
    let ratio = match head.next()? {
        RATIOS => true,
        COUNTS => false,
        _ => return None,
    };
    let normalization = head.next()?.to_owned();
    let contacts = lines.map(|line| {
        let mut parts = line.split('\t');
        let first: u32 = parts.next()?.parse().ok()?;
        let second = first.checked_add(parts.next()?.parse().ok()?)?;
        let value: f32 = parts.next()?.parse().ok()?;
        parts.next().is_none().then_some((first, second, value))
    });
    let mut contacts = contacts.collect::<Option<Vec<_>>>()?;
    contacts.sort_by_key(|(first, second, _)| (*first, *second));
    let map = ContactMap {
        bin,
        contacts,
        ratio,
    };
    Some((map, normalization))
}

#[cfg(test)]
mod tests {
    use genie_core::contact::ContactMap;

    use super::{read, write};
    use crate::gzip;

    fn map(ratio: bool) -> ContactMap {
        ContactMap {
            bin: 5_000,
            contacts: vec![(200, 200, 31.0), (200, 207, 0.125), (4_000, 4_001, 1e-7)],
            ratio,
        }
    }

    fn text(bytes: &[u8]) -> String {
        String::from_utf8(gzip::inflate(bytes).unwrap()).unwrap()
    }

    #[test]
    fn cuts_read_back_what_they_write() {
        for (ratio, normalization) in [(false, "KR"), (true, "NONE")] {
            let written = text(&write(&map(ratio), normalization));
            let expected = (map(ratio), normalization.to_owned());
            assert_eq!(read(&written), Some(expected));
        }
        let first = "#genie contacts\t5000\tcounts\tKR\n200\t0\t31\n200\t7\t0.125\n";
        assert!(text(&write(&map(false), "KR")).starts_with(first));
    }

    #[test]
    fn contacts_come_in_the_order_of_their_bins() {
        let (map, _) =
            read("#genie contacts\t10\tcounts\tNONE\n5\t1\t2\n4\t9\t3\n4\t0\t1\n").unwrap();
        assert_eq!(map.contacts, [(4, 4, 1.0), (4, 13, 3.0), (5, 6, 2.0)]);
        let (none, _) = read("#genie contacts\t10\tcounts\tNONE\n").unwrap();
        assert_eq!(none.contacts, []);
    }

    #[test]
    fn other_texts_are_not_cuts() {
        for wrong in [
            "",
            "HIC\t10\tcounts\tNONE\n",
            "#genie contacts\n",
            "#genie contacts\t0\tcounts\tNONE\n",
            "#genie contacts\t10\tnumbers\tNONE\n",
            "#genie contacts\t10\tcounts\n",
            "#genie contacts\t10\tcounts\tNONE\n1\t2\n",
            "#genie contacts\t10\tcounts\tNONE\n1\t2\t3\t4\n",
            "#genie contacts\t10\tcounts\tNONE\n-1\t2\t3\n",
            "#genie contacts\t10\tcounts\tNONE\n4294967295\t1\t3\n",
            "#genie contacts\t10\tcounts\tNONE\n1\t2\tx\n",
        ] {
            assert_eq!(read(wrong), None, "{wrong}");
        }
    }
}
