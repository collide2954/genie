//! The lines through the tracks. The settings ask for the grid lines and the center line, and a
//! drag shows its range.

use genie_render::figure::PANEL_GAP;
use genie_render::guides::{self, Guides};
use genie_render::scene::Paint;
use iced::Element;

use crate::stripes::{Stripe, Stripes};

use super::{Genie, Message, Session};

/// The range of a drag, with its panel and its ends on the reference.
type Range = (usize, f64, f64);

impl Session {
    /// The lines through the tracks of each panel. The whole-genome view has none.
    pub(super) fn guides(&self) -> Vec<Guides> {
        let (show, size) = (self.drawing.show, self.drawing.labels.ruler);
        (0..self.count())
            .map(|panel| {
                let (_, viewport) = self.view(panel);
                let mut lines = Guides::default();
                if show.grid && !self.genome {
                    lines.grid = guides::grid(viewport, size);
                }
                if show.center && !self.genome {
                    lines.center = guides::center(viewport);
                }
                lines
            })
            .collect()
    }

    /// The stripes under the tracks and over them, from the left edge of the names of the tracks.
    pub(super) fn stripes(&self, width: f32, range: Option<Range>) -> (Vec<Stripe>, Vec<Stripe>) {
        let (mut under, mut over) = (Vec::new(), Vec::new());
        let mut left = self.drawing.labels.column();
        for (panel, (lines, width)) in self
            .guides()
            .into_iter()
            .zip(self.widths(width))
            .enumerate()
        {
            let line = |x: f32, paint| Stripe {
                x: left + x,
                width: 1.0,
                paint,
            };
            let inside = |x: &f32| (0.0..width).contains(x);
            let (grid, center) = (lines.grid.into_iter(), lines.center.into_iter());
            under.extend(grid.filter(inside).map(|x| line(x, Paint::Line)));
            if let Some((_, start, end)) = range.filter(|(swept, ..)| *swept == panel) {
                let (_, viewport) = self.view(panel);
                let at = |base: f64| (viewport.to_px(base) as f32).clamp(0.0, width);
                let (from, to) = (at(start.min(end)), at(start.max(end)));
                over.push(Stripe {
                    x: left + from,
                    width: to - from,
                    paint: Paint::Selection,
                });
            }
            over.extend(center.filter(inside).map(|x| line(x, Paint::Muted)));
            left += width + PANEL_GAP;
        }
        (under, over)
    }
}

impl Genie {
    /// The tracks with the lines through them. The screen also shows the range of a drag.
    pub(super) fn striped<'a>(
        &self,
        session: &Session,
        tracks: impl Into<Element<'a, Message>>,
        range: Option<Range>,
    ) -> Element<'a, Message> {
        let (under, over) = session.stripes(self.width, range);
        Stripes::new(tracks).under(under).over(over).into()
    }
}
