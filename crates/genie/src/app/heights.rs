//! The heights of the lanes on the screen. A lane without a height of its own gets one from the
//! kind and the look of its track, the width of the view and the height of the window. The loaded
//! data does not count, so each lane keeps its place when data arrives.
//!
//! A lane of an image is as high as its data.

use genie_render::variants;
use genie_render::{alignments, cells, contacts, features, ld, links, manhattan, ratio, sashimi};
use genie_render::{fractions, segments, signal, species};

use super::Session;
use super::view::{EMPTY_HEIGHT, contact_heights, graph_height, is_waiting, segment_shape};
use super::view::{shapes, strips};
use crate::saved::SavedTrack;
use crate::settings::drawing::Drawing;
use crate::track::{self, Format, Track, junctions};

/// The rows of features that a lane has room for.
const FEATURE_ROWS: f32 = 3.0;
/// The share of the window that a lane of reads gets.
const READ_SHARE: f32 = 0.4;
/// The least height for the rows of reads under the coverage.
const LEAST_READS: f32 = 100.0;
/// The height of a multiple alignment. The number of its species is not known before its data
/// loads.
const SPECIES: f32 = 120.0;
/// The fields of a VCF file that has pairs of breakends.
const BREAKEND_FIELDS: [&str; 2] = ["MATEID", "CHR2"];

/// The height of the data of a track on the screen.
pub(super) fn body_height(session: &Session, track: &Track) -> f32 {
    track.height.unwrap_or_else(|| standard(session, track))
}

/// The height that shows all rows of a track. It is nothing for a lane with that height, so that
/// the lane goes back to its standard height.
pub(super) fn fit(session: &Session, track: &Track) -> Option<f32> {
    if (0..session.count()).any(|panel| is_waiting(session, track, panel)) {
        return None;
    }
    let (_, all) = shapes(session, track, false);
    let is_same = |height: f32| (height - all.height).abs() < 0.5;
    let is_done = track.height.is_some_and(is_same) || is_same(standard(session, track));
    (!is_done).then_some(all.height)
}

/// The height of a lane without a height of its own.
fn standard(session: &Session, track: &Track) -> f32 {
    (0..session.count())
        .map(|panel| panel_height(session, track, panel))
        .fold(EMPTY_HEIGHT, f32::max)
}

fn panel_height(session: &Session, track: &Track, panel: usize) -> f32 {
    let bases = session.shown(session.view(panel)).widest;
    let source = &track.source;
    let is_empty = source.own().is_some_and(<[_]>::is_empty);
    if bases > session.drawing.span(track) || is_empty {
        return EMPTY_HEIGHT;
    }
    let is_density = source.has_density() && !source.detailed(bases);
    match &source.format {
        Format::Features(_) if is_density => signal::HEIGHT,
        Format::Columns(file) if file.shown(track.options.table).is_some() => signal::HEIGHT,
        Format::Features(_) | Format::Columns(_) => feature_height(session.drawing, track.mode),
        Format::Variants(_) if is_density => signal::HEIGHT + fraction_lane(track),
        Format::Variants(_) => variant_height(track),
        Format::Reads(_) => read_height(session, track),
        Format::Signal(_) => signal::HEIGHT,
        Format::Links(_) => links::HEIGHT,
        Format::Segments(_) => segment_height(track),
        Format::Contacts(_) => contact_heights(track).1,
        Format::Gwas(_) => manhattan::HEIGHT,
        Format::Junctions(_) => junctions::HEIGHT,
        Format::Fragments(_) => cells::HEADER + cells::height(cell_types(track).max(1)),
        Format::Ratio(_) => ratio::HEIGHT,
        Format::Species(_) => species_height(track),
    }
}

fn feature_height(drawing: Drawing, mode: Option<features::Mode>) -> f32 {
    let row = features::Mode::Expanded.row_height(drawing.labels.size);
    if mode == Some(features::Mode::Collapsed) {
        row
    } else {
        FEATURE_ROWS * row
    }
}

fn read_height(session: &Session, track: &Track) -> f32 {
    let top = session.drawing.reads.coverage + alignments::LEFT_HEIGHT;
    if track.plot.sashimi {
        sashimi::HEIGHT
    } else if track.plot.cells && cell_types(track) > 0 {
        top + 1.0 + cells::height(cell_types(track))
    } else if track.mode == Some(features::Mode::Collapsed) && !track.plot.isoforms {
        top
    } else {
        read_share(session.drawing, session.screen)
    }
}

/// The height of a lane with rows of reads, which is a part of the window.
fn read_share(drawing: Drawing, screen: f32) -> f32 {
    let least = drawing.reads.coverage + 1.0 + LEAST_READS;
    (screen * READ_SHARE).floor().max(least)
}

fn cell_types(track: &Track) -> usize {
    track
        .cells
        .as_ref()
        .map_or(0, |cells| cells.map.types.len())
}

fn fraction_lane(track: &Track) -> f32 {
    track.options.baf.map_or(0.0, |_| fractions::HEIGHT)
}

/// The height of the sites, their lanes and the rows of all samples. The samples and the fields
/// of breakends come from the header of the file.
fn variant_height(track: &Track) -> f32 {
    let samples = track.source.samples().len();
    let mode = track.mode.unwrap_or_else(|| variants::fit(samples));
    let Format::Variants(file) = &track.source.format else {
        return EMPTY_HEIGHT;
    };
    let mut infos = file.infos().iter();
    let arcs = if infos.any(|(id, _)| BREAKEND_FIELDS.contains(&id.as_str())) {
        variants::BREAKEND_HEIGHT
    } else {
        0.0
    };
    let linked = track.options.ld.map_or(0.0, |_| ld::HEIGHT);
    let lanes = graph_height(track) + fraction_lane(track) + linked;
    let above = arcs + strips(track) + variants::SITE_HEIGHT + lanes;
    let shape = variants::shape(above, mode, &track.rows);
    shape.height.max(EMPTY_HEIGHT)
}

fn segment_height(track: &Track) -> f32 {
    let samples = track.source.samples().len();
    let mode = track.mode.unwrap_or_else(|| segments::fit(samples));
    segment_shape(track, mode, samples).height
}

fn species_height(track: &Track) -> f32 {
    let rows = track.species.count();
    if track.species.picked().is_none() || rows == 0 {
        return SPECIES;
    }
    let mode = track.mode.unwrap_or_else(|| species::fit(rows));
    rows as f32 * species::row_height(mode, rows)
}

/// The height of the lane of a saved track before its file is open, as far as the name of the
/// file shows it. The view has a width in bases.
pub(super) fn expected(saved: &SavedTrack, bases: u64, drawing: Drawing, screen: f32) -> f32 {
    if let Some(height) = saved.height {
        return height;
    }
    let name = saved.location.name();
    if track::is_bam(&name) || track::is_cram(&name) {
        return if bases > drawing.read_span() {
            EMPTY_HEIGHT
        } else if saved.mode == Some(features::Mode::Collapsed) {
            drawing.reads.coverage + alignments::LEFT_HEIGHT
        } else {
            read_share(drawing, screen)
        };
    }
    if track::is_hic(&name) {
        contacts::HEIGHT
    } else if track::is_bedpe(&name) {
        links::HEIGHT
    } else if track::is_gwas_name(&name) {
        manhattan::HEIGHT
    } else if track::is_signal(&name) || bases > track::FEATURE_SPAN {
        signal::HEIGHT
    } else if track::is_vcf(&name) || track::is_bcf(&name) {
        variants::SITE_HEIGHT + variants::row_height(features::Mode::Expanded)
    } else {
        feature_height(drawing, saved.mode)
    }
}
