//! The web viewer of genie. The script `js/genie.js` loads this crate as a WASM module in a web
//! page and shows the pages and the cards that the module makes.

pub mod card;
pub mod data;
mod exports;
pub mod fonts;
pub mod look;
mod marks;
pub mod menu;
pub mod parts;
pub mod pile;
mod plot;
pub mod remote;
pub mod viewer;

/// The version of genie. The script of the viewer must have the same version.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

#[cfg(test)]
mod tests {
    use super::VERSION;

    /// The script checks that the module has its version, so the two must change together.
    #[test]
    fn the_script_has_the_version_of_the_crate() {
        let script = include_str!("../js/genie.js");
        assert!(
            script.contains(&format!("const VERSION = '{VERSION}';")),
            "js/genie.js must set VERSION to {VERSION}"
        );
    }

    /// The Quarto extension names its version twice. Quarto puts the scripts in a folder with the
    /// version in its name.
    #[test]
    fn the_quarto_extension_has_the_version_of_the_crate() {
        let manifest = include_str!("../../../quarto/_extensions/genie/_extension.yml");
        assert!(
            manifest.contains(&format!("\nversion: {VERSION}\n")),
            "quarto/_extensions/genie/_extension.yml must have the version {VERSION}"
        );
        let shortcode = include_str!("../../../quarto/_extensions/genie/genie.lua");
        assert!(
            shortcode.contains(&format!("local VERSION = \"{VERSION}\"")),
            "quarto/_extensions/genie/genie.lua must set VERSION to {VERSION}"
        );
    }

    /// The JSON functions of Quarto take minutes for a page with 1 MB of data. They copy a text
    /// again at each tab and line end in it. The functions of Pandoc take less than a second.
    #[test]
    fn the_quarto_extension_reads_json_with_pandoc() {
        let shortcode = include_str!("../../../quarto/_extensions/genie/genie.lua");
        assert!(shortcode.contains("pandoc.json.decode"));
        assert!(!shortcode.contains("quarto.json."));
    }
}
