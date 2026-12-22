//! The reads that have each variant of a variant track, in each read track. The reading takes the
//! variants that pass the filter of the track. Then threads count the alleles of the reads.

use std::num::NonZeroUsize;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::thread;

use genie_core::Region;
use genie_core::support::{Support, allele};
use genie_core::variant::Variant;

use super::around::{Input, Progress};
use super::{Content, Format, Job as Load, Keep};
use crate::reference::Reference;

/// The most variants in a table.
pub const MOST: usize = 5_000;
/// The bases of a contig that genie looks for variants in at one time.
const PIECE: u64 = 5_000_000;
/// The variants that the threads read between two reports of progress.
const REPORT: usize = 50;
const THREADS: usize = 8;
/// The bases on each side of a variant in a load of reads. They let the loads of a long allele and
/// of the insertion after it have all the reads there.
const AROUND: u64 = 1;
const STOPPED: &str = "Stopped.";
const FAILED: &str = "A thread that counted reads stopped with a fault.";

/// A variant on a contig of the assembly, with the reads of each read track.
#[derive(Debug, Clone, PartialEq)]
pub struct Row {
    pub contig: usize,
    pub span: Region,
    pub id: String,
    pub reference: String,
    pub alternates: Vec<String>,
    /// The reads of each track. A track without the contig has none.
    pub support: Vec<Option<Support>>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Table {
    pub rows: Vec<Row>,
    /// Whether the file has more variants after the last row.
    pub more: bool,
}

/// The tracks and the filter of a table.
#[derive(Debug)]
pub struct Job {
    pub variants: Input,
    pub keep: Keep,
    /// For each read track, the load of each contig of the assembly.
    pub reads: Vec<Vec<Option<Load>>>,
    pub reference: Arc<Reference>,
}

/// Whether reads can show the alleles of a variant. A symbolic allele, for example of a large
/// deletion, has no bases.
fn has_bases(variant: &Variant) -> bool {
    let bases =
        |allele: &str| !allele.is_empty() && allele.bytes().all(|base| base.is_ascii_alphabetic());
    bases(&variant.reference)
        && !variant.alternates.is_empty()
        && variant.alternates.iter().all(|allele| bases(allele))
}

/// The variants that pass the filter, in the order of the assembly, and whether the file has more
/// than [`MOST`] of them.
fn gather(job: &Job, stop: &AtomicBool) -> Result<(Vec<Row>, bool), String> {
    let source = &job.variants.source;
    let Format::Variants(file) = &source.format else {
        return Err(format!("{} has no variants.", source.name));
    };
    let mut rows: Vec<Row> = Vec::new();
    for (contig, entry) in job.reference.assembly.contigs().iter().enumerate() {
        let Some(name) = job.variants.contigs.get(contig).and_then(Option::as_deref) else {
            continue;
        };
        let judge = job.keep.judge(source, name);
        let mut start = 0;
        while start < entry.length {
            if stop.load(Ordering::Relaxed) {
                return Err(STOPPED.to_owned());
            }
            let piece = Region::between(start, (start + PIECE).min(entry.length));
            let found = job.keep.variants(source, file, name, piece)?;
            // A variant that starts before the piece was in the piece before it.
            let own = found.into_iter().filter(|variant| {
                variant.span.start() >= piece.start() && has_bases(variant) && judge(variant)
            });
            for variant in own {
                if rows.len() == MOST {
                    return Ok((rows, true));
                }
                rows.push(Row {
                    contig,
                    span: variant.span,
                    id: variant.id,
                    reference: variant.reference,
                    alternates: variant.alternates,
                    support: Vec::new(),
                });
            }
            start = piece.end();
        }
    }
    Ok((rows, false))
}

/// The reads of a track at a variant.
fn support(load: &Load, reference: &Reference, row: &Row) -> Result<Option<Support>, String> {
    let place = row.span.expand(AROUND, u64::MAX);
    let loaded = load.load(reference, place)?;
    let Content::Reads(pile) = &loaded.content else {
        return Ok(None);
    };
    let mut found = Support::default();
    let start = row.span.start();
    for read in &pile.reads {
        if let Some(allele) = allele(&read.alignment, start, &row.reference, &row.alternates) {
            found.add(allele);
        }
    }
    Ok(Some(found))
}

/// Reads the variants and counts the reads of each track at them. The progress goes to `report`.
pub fn read(
    job: &Job,
    stop: &AtomicBool,
    report: &(dyn Fn(Progress) + Sync),
) -> Result<Table, String> {
    let (mut rows, more) = gather(job, stop)?;
    report(Progress::Found(rows.len(), rows.len()));
    let done = AtomicUsize::new(0);
    let fill = |row: &mut Row| -> Result<(), String> {
        if stop.load(Ordering::Relaxed) {
            return Err(STOPPED.to_owned());
        }
        for loads in &job.reads {
            let load = loads.get(row.contig).and_then(Option::as_ref);
            let found = load.map_or(Ok(None), |load| support(load, &job.reference, row))?;
            row.support.push(found);
        }
        let count = done.fetch_add(1, Ordering::Relaxed) + 1;
        if count.is_multiple_of(REPORT) {
            report(Progress::Read(count));
        }
        Ok(())
    };
    let threads = thread::available_parallelism().map_or(4, NonZeroUsize::get);
    let size = rows.len().div_ceil(threads.min(THREADS)).max(1);
    let fill = &fill;
    thread::scope(|scope| {
        let handles: Vec<_> = rows
            .chunks_mut(size)
            .map(|piece| scope.spawn(move || piece.iter_mut().try_for_each(fill)))
            .collect();
        handles
            .into_iter()
            .try_for_each(|handle| handle.join().unwrap_or_else(|_| Err(FAILED.to_owned())))
    })?;
    Ok(Table { rows, more })
}
