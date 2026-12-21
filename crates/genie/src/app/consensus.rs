//! The files with the consensus of a read track. A FASTA file has the bases of each lane in view. A
//! file of tab-separated values has what the lanes change in the reference.

use std::fmt::Write as _;
use std::path::PathBuf;

use genie_core::Region;
use genie_formats::fasta;
use iced::Task;

use super::{Genie, Message, Session};
use crate::paths::{self, file_name, has_extension};
use crate::track::{Content, Pile, Track};

const NOTHING: &str =
    "There is no consensus in view. Zoom in until the reads show, then save it again.";

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Agreeing {
    /// Asks for a file for the consensus of the reads of a track.
    Save(u64),
    Picked(u64, Option<PathBuf>),
}

async fn pick_file(name: String) -> Option<PathBuf> {
    rfd::AsyncFileDialog::new()
        .set_title("Save the consensus")
        .set_file_name(name)
        .add_filter("FASTA", &["fa", "fasta"])
        .add_filter("Tab-separated values of the differences", &["tsv"])
        .save_file()
        .await
        .map(|file| file.path().to_owned())
}

/// The path of a file in one of the formats. A path without their extensions gets `.fa`.
fn with_format(path: PathBuf) -> PathBuf {
    if has_extension(&path, &["fa", "fasta", "tsv"]) {
        return path;
    }
    let mut text = path.into_os_string();
    text.push(".fa");
    PathBuf::from(text)
}

/// The reads of a track in each panel that shows them, with the contig and the region in view.
fn in_view<'a>(
    session: &'a Session,
    track: &'a Track,
) -> impl Iterator<Item = (usize, Region, &'a Pile)> {
    (0..session.count()).filter_map(|panel| {
        let (contig, viewport) = session.frame(panel);
        let data = track.slot(panel).data(contig)?;
        let Content::Reads(pile) = &data.content else {
            return None;
        };
        if session.shown((contig, viewport)).widest > session.drawing.span(track) {
            return None;
        }
        let region = viewport.visible().intersection(data.region)?;
        Some((contig, region, &**pile))
    })
}

/// The bases of each lane in view as FASTA records. A lane without a base there has no record.
fn records(session: &Session, track: &Track) -> String {
    let (mut names, mut sequences) = (Vec::new(), Vec::new());
    for (contig, region, pile) in in_view(session, track) {
        let place = session.record_text(contig, region);
        for lane in pile.consensus().iter() {
            let bases = lane.consensus.sequence(region);
            if bases.iter().any(|&base| base != b'N') {
                let group = lane.group.as_deref().unwrap_or("consensus");
                names.push(format!("{} {group} {place}", track.name));
                sequences.push(bases);
            }
        }
    }
    let names = fasta::unique(&names);
    let records = names.iter().zip(&sequences);
    records
        .map(|(name, bases)| fasta::record(name, bases))
        .collect()
}

/// What the lanes in view change in the reference, as tab-separated values. The alleles are as in a
/// VCF file.
fn changes(session: &Session, track: &Track) -> String {
    let name = track.name.replace('\t', " ");
    let mut text =
        String::from("Track\tGroup\tChrom\tPosition\tReference\tConsensus\tReads\tAll reads\n");
    for (contig, region, pile) in in_view(session, track) {
        let contig = &session.reference.assembly.contigs()[contig].name;
        for lane in pile.consensus().iter() {
            let group = lane.group.as_deref().unwrap_or("All reads");
            let found = lane.differences.iter();
            for change in found.filter(|change| region.overlaps(change.span)) {
                let (position, reference, bases) =
                    change.alleles(|position| pile.base(position).unwrap_or(b'N'));
                let _ = writeln!(
                    text,
                    "{name}\t{group}\t{contig}\t{position}\t{reference}\t{bases}\t{}\t{}",
                    change.agree, change.reads
                );
            }
        }
    }
    text
}

impl Genie {
    pub(super) fn agreeing(&mut self, agreeing: Agreeing) -> Task<Message> {
        let (id, picked) = match agreeing {
            Agreeing::Save(id) => (id, None),
            Agreeing::Picked(id, Some(path)) => (id, Some(with_format(path))),
            Agreeing::Picked(_, None) => return Task::none(),
        };
        let found = self.session.as_ref().and_then(|session| {
            let track = session.tracks.iter().find(|track| track.id == id)?;
            Some((
                track.name.clone(),
                records(session, track),
                changes(session, track),
            ))
        });
        let Some((name, records, changes)) = found else {
            return Task::none();
        };
        if records.is_empty() {
            self.warn(NOTHING.to_owned());
            return Task::none();
        }
        let Some(path) = picked else {
            return Task::perform(pick_file(format!("{name} consensus.fa")), move |path| {
                Message::Consensus(Agreeing::Picked(id, path))
            });
        };
        let text = if has_extension(&path, &["tsv"]) {
            changes
        } else {
            records
        };
        match paths::replace(&path, &text) {
            Ok(()) => self.inform(format!("Saved {}.", file_name(&path))),
            Err(error) => {
                self.warn(format!("The consensus could not be saved. {error}"));
                Task::none()
            }
        }
    }
}
