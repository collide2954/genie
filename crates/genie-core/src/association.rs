//! The rows of GWAS summary statistics.

/// The association of a variant with a trait, with its position (from 0) and its -log10 p. It also
/// has the text of its row for the card, when genie keeps it.
#[derive(Debug, Clone, PartialEq)]
pub struct Association {
    pub position: u64,
    pub value: f32,
    pub row: Option<Box<str>>,
}
