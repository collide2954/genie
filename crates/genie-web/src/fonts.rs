//! The fonts of the viewer. They are WOFF copies of the fonts of the app, so the text of the viewer
//! looks as in the app. The script of the viewer gives them to the browser. `tools/woff.py` makes
//! the copies.

use genie_render::svg::Face;

/// The fonts of the faces, in the order of their numbers.
pub const FONTS: [&[u8]; 4] = [
    include_bytes!("../fonts/Inter-Regular.woff"),
    include_bytes!("../fonts/Inter-SemiBold.woff"),
    include_bytes!("../fonts/JetBrainsMono-Regular.woff"),
    include_bytes!("../fonts/JetBrainsMono-Bold.woff"),
];

/// The WOFF file of the font of a face.
pub fn woff(face: Face) -> &'static [u8] {
    FONTS[number(face)]
}

/// The number of a face. The script of the viewer knows the faces by these numbers.
pub fn number(face: Face) -> usize {
    match face {
        Face::Ui => 0,
        Face::UiStrong => 1,
        Face::Mono => 2,
        Face::MonoStrong => 3,
    }
}

#[cfg(test)]
mod tests {
    use genie_render::svg::Face;

    use super::{FONTS, number};

    /// The fonts of the app, in the order of the copies.
    const APP: [&[u8]; 4] = [
        include_bytes!("../../genie/assets/fonts/Inter-Regular.ttf"),
        include_bytes!("../../genie/assets/fonts/Inter-SemiBold.ttf"),
        include_bytes!("../../genie/assets/fonts/JetBrainsMono-Regular.ttf"),
        include_bytes!("../../genie/assets/fonts/JetBrainsMono-Bold.ttf"),
    ];

    fn word(bytes: &[u8], at: usize) -> u32 {
        u32::from_be_bytes([bytes[at], bytes[at + 1], bytes[at + 2], bytes[at + 3]])
    }

    fn half(bytes: &[u8], at: usize) -> usize {
        usize::from(u16::from_be_bytes([bytes[at], bytes[at + 1]]))
    }

    /// The tables of a TrueType font, by their tags.
    fn tables(font: &[u8]) -> Vec<(u32, Vec<u8>)> {
        let mut found: Vec<(u32, Vec<u8>)> = (0..half(font, 4))
            .map(|index| {
                let at = 12 + 16 * index;
                let (start, length) = (word(font, at + 8) as usize, word(font, at + 12) as usize);
                (word(font, at), font[start..start + length].to_vec())
            })
            .collect();
        found.sort();
        found
    }

    /// The tables of a WOFF font, inflated.
    fn copied(woff: &[u8]) -> Vec<(u32, Vec<u8>)> {
        assert_eq!(&woff[..4], b"wOFF");
        assert_eq!(word(woff, 8) as usize, woff.len());
        (0..half(woff, 12))
            .map(|index| {
                let at = 44 + 20 * index;
                let (start, packed) = (word(woff, at + 4) as usize, word(woff, at + 8) as usize);
                let length = word(woff, at + 12) as usize;
                let bytes = &woff[start..start + packed];
                let table = if packed < length {
                    miniz_oxide::inflate::decompress_to_vec_zlib(bytes).unwrap()
                } else {
                    bytes.to_vec()
                };
                (word(woff, at), table)
            })
            .collect()
    }

    #[test]
    fn the_copies_hold_the_fonts_of_the_app() {
        for (copy, font) in FONTS.iter().zip(APP) {
            assert_eq!(copied(copy), tables(font));
        }
    }

    #[test]
    fn each_face_has_its_font() {
        let faces = [Face::Ui, Face::UiStrong, Face::Mono, Face::MonoStrong];
        let numbers: Vec<usize> = faces.into_iter().map(number).collect();
        assert_eq!(numbers, [0, 1, 2, 3]);
    }
}
