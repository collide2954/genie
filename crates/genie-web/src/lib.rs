//! The web viewer of genie. The script `js/genie.js` loads this crate as a WASM module in a web
//! page and shows the pages and the cards that the module makes.

pub mod card;
pub mod data;
mod exports;
pub mod fonts;
pub mod look;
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
}
