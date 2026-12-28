//! The SVG figure of the view. genie-render draws the page, from the parts of the session.

use genie_render::figure::{self, BASE_HEIGHT, Caption, Header, Lane, Page, Ruler};
#[cfg(test)]
use genie_render::svg::Picture;
use genie_render::{bands, sequence, translation};

use crate::svg;
use crate::theme::{Look, look};
use crate::track::Track;

use super::export::{band_rows, one_caption, panel_bands};
use super::labels::Pane;
use super::view::{Body, body, members, shapes};
use super::{Genie, Session, whole};

impl Genie {
    pub(super) fn figure(&self, session: &Session) -> String {
        let (page, height) = self.page(session, false);
        page.finish(height)
    }

    /// The figure as marks, as the web viewer gives its page. A test compares the two.
    #[cfg(test)]
    pub(super) fn figure_marks(&self, session: &Session) -> Picture {
        let (page, height) = self.page(session, true);
        page.picture(height)
    }

    /// The page of the figure and its height. A page that records keeps its marks.
    fn page(&self, session: &Session, record: bool) -> (Page, f32) {
        let look = look(&self.theme());
        let widths = session.widths(self.width);
        let mut page = Page::new(
            self.width,
            &widths,
            session.drawing.labels,
            look,
            svg::width,
        );
        if record {
            page.record();
        }
        let panels = 0..widths.len();
        let single = one_caption(session);
        let (reference, locus) = (session.reference.label(), session.locus());
        let mut y = page.caption(&Caption {
            title: session.figure.title(),
            reference: Some(&reference),
            locus: single.then_some(locus.as_str()),
            scale: (single && session.figure.scale).then(|| session.view(0).1),
        });
        if !single {
            let headers: Vec<Header> = panels
                .clone()
                .map(|panel| Header {
                    locus: session.locus_at(panel),
                    scale: session.figure.scale.then(|| session.view(panel).1),
                })
                .collect();
            y = page.headers(y, &headers);
        }
        if session.has_ruler() {
            let rulers: Vec<Ruler> = panels
                .clone()
                .map(|panel| ruler(session, panel, widths[panel]))
                .collect();
            y = page.rulers(y, &rulers);
        }
        page.guides(session.guides());
        if let Some(rows) = band_rows(session) {
            let shown: Vec<_> = panels
                .clone()
                .map(|panel| panel_bands(session, panel).0)
                .collect();
            y = page.bands(y, rows as f32 * bands::ROW_HEIGHT, &shown);
        }
        let padding = self.settings.density.padding();
        let frames = session.reading.frames();
        let sequences: Vec<_> = panels
            .map(|panel| {
                let (contig, viewport) = session.view(panel);
                let chunks = || self.tiles.chunks(contig, viewport.visible());
                let reverse = session.reading.reverse;
                let bases = sequence::scene(viewport, chunks(), BASE_HEIGHT, reverse);
                let codons = if frames.is_empty() {
                    Vec::new()
                } else {
                    translation::scene(viewport, chunks(), &frames, session.code(contig))
                };
                (bases, codons)
            })
            .collect();
        y = page.sequence(y, padding, &sequences, frames.len());
        for track in session
            .tracks
            .iter()
            .filter(|track| track.over.is_none() && !track.hidden)
        {
            y = page.lane(y, padding, &lane(session, track, look));
        }
        (page, y)
    }
}

/// The ruler of a panel. For the whole genome, the name of its chromosome.
fn ruler(session: &Session, panel: usize, width: f32) -> Ruler {
    let (contig, viewport) = session.view(panel);
    if session.genome {
        let name = &session.reference.assembly.contigs()[contig].name;
        Ruler::Name(whole::name(name, width, session.drawing.labels.ruler))
    } else {
        Ruler::Ticks(viewport)
    }
}

/// The lane of a track, with the names of the tracks that overlay it.
fn lane<'a>(session: &'a Session, track: &'a Track, (tokens, data): Look) -> Lane<'a> {
    let (shapes, tallest) = shapes(session, track, true);
    let height = track.height.unwrap_or(tallest.height);
    let bodies: Vec<figure::Body> = shapes
        .into_iter()
        .enumerate()
        .map(
            |(panel, shape)| match body(session, track, panel, shape, true) {
                Body::Hint(words) => figure::Body::Hint(words),
                Body::Space(_) | Body::Loading => figure::Body::Space,
                Body::Scene(primitives, _) => figure::Body::Scene(primitives),
                Body::Reads { coverage, reads } => figure::Body::Reads {
                    coverage,
                    reads: reads.map(|(primitives, _)| primitives),
                },
            },
        )
        .collect();
    let members = members(session, track);
    let names = if members.is_empty() {
        vec![(track.name.as_str(), tokens.muted)]
    } else {
        std::iter::once(track)
            .chain(members)
            .map(|track| (track.name.as_str(), data.hues[track.hue as usize]))
            .collect()
    };
    let notes = (0..bodies.len())
        .map(|panel| {
            session.label_marks(Pane {
                track: track.id,
                panel,
                height,
            })
        })
        .collect();
    Lane {
        names,
        height,
        bodies,
        notes,
        hidden: tallest.hidden(height),
    }
}
