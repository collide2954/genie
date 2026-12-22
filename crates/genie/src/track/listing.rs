//! The variants of a file that pass the filter of its track, over the whole assembly. The table of
//! the reads at the variants and the report take their rows from them.

use std::sync::atomic::{AtomicBool, Ordering};

use genie_core::Region;
use genie_core::variant::Variant;

use super::around::Input;
use super::{Format, Keep};
use crate::reference::Reference;

/// The bases of a contig that genie looks for variants in at one time.
const PIECE: u64 = 5_000_000;
/// The error of work that somebody stopped.
pub const STOPPED: &str = "Stopped.";

/// The variants of a region of a contig of the assembly that pass the filter. A file without the
/// contig has none.
pub fn within(
    (variants, keep): (&Input, &Keep),
    contig: usize,
    region: Region,
) -> Result<Vec<Variant>, String> {
    let source = &variants.source;
    let Format::Variants(file) = &source.format else {
        return Err(format!("{} has no variants.", source.name));
    };
    let Some(name) = variants.contigs.get(contig).and_then(Option::as_deref) else {
        return Ok(Vec::new());
    };
    let mut found = keep.variants(source, file, name, region)?;
    let judge = keep.judge(source, name);
    found.retain(|variant| judge(variant));
    Ok(found)
}

/// Gives each variant with its contig to `take`, in the order of the assembly. The work ends when
/// `take` wants no more variants. The answer tells whether that was so.
pub fn each(
    (variants, keep): (&Input, &Keep),
    reference: &Reference,
    stop: &AtomicBool,
    take: &mut dyn FnMut(usize, Variant) -> bool,
) -> Result<bool, String> {
    let source = &variants.source;
    let Format::Variants(file) = &source.format else {
        return Err(format!("{} has no variants.", source.name));
    };
    for (contig, entry) in reference.assembly.contigs().iter().enumerate() {
        let Some(name) = variants.contigs.get(contig).and_then(Option::as_deref) else {
            continue;
        };
        let judge = keep.judge(source, name);
        let mut start = 0;
        while start < entry.length {
            if stop.load(Ordering::Relaxed) {
                return Err(STOPPED.to_owned());
            }
            let piece = Region::between(start, (start + PIECE).min(entry.length));
            for variant in keep.variants(source, file, name, piece)? {
                // A variant that starts before the piece was in the piece before it.
                let own = variant.span.start() >= piece.start() && judge(&variant);
                if own && !take(contig, variant) {
                    return Ok(true);
                }
            }
            start = piece.end();
        }
    }
    Ok(false)
}
