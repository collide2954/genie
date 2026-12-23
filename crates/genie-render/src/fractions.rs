//! The B-allele frequency lane of a variant track. It has a dot for each site of one sample. The
//! height of the dot is the fraction of the reads of the site that carry an allele that is not
//! the reference allele. The fraction goes from 0 at the bottom to 1 at the top, with a line at
//! 0.5. Zoomed out, each pixel shows a height once, and in a crowded view the lane has cells with
//! the share of the sites at each height. The labels are at the bottom, where the file of one
//! sample has no dots, because such a file has no homozygous reference calls.

use std::borrow::Cow;
use std::collections::HashSet;

use genie_core::Viewport;
use genie_core::variant::Fraction;

use crate::scene::{Align, Font, Hue, LABEL_INSET, LABEL_SIZE, Paint, Primitive};

/// The height of the lane.
pub const HEIGHT: f32 = 40.0;
/// What the lane says when the data of the view is too large to read.
pub const ZOOM_HINT: &str = "Zoom in to see the B-allele frequency";
const DOT: f32 = 3.0;
/// The space above the dots of 1 and under the dots of 0.
const INSET: f32 = 2.0;
/// The farthest that the pointer can be from the edge of a dot to show its card.
const REACH: f32 = 3.0;
const RANGE: &str = "0-1";

/// The side of a cell, and how many cells the lane has over each other.
const CELL: f32 = 2.0;
const ROWS: usize = ((HEIGHT - 2.0 * INSET) / CELL) as usize;
/// With more sites than this for each pixel, a view has cells in place of dots.
const CROWDED: f64 = 5.0;
/// The share of the sites of a column that gives a cell its full color.
const FULL: f32 = 0.1;

/// The top of the dot of a fraction.
fn top(value: f32) -> f32 {
    INSET + (1.0 - value.clamp(0.0, 1.0)) * (HEIGHT - 2.0 * INSET - DOT)
}

/// The middle of the dot of a site, across.
fn middle(viewport: Viewport, position: u64) -> f32 {
    viewport.to_px(position as f64 + 0.5) as f32
}

/// The lane of the fractions of a sample, with its label, such as "B-allele frequency ·
/// NA12878", and the size of its labels. Without fractions, the lane tells to zoom in.
pub fn lane(
    viewport: Viewport,
    fractions: Option<&[Fraction]>,
    hue: Hue,
    (label, size): (&str, f32),
) -> Vec<Primitive> {
    let width = viewport.width() as f32;
    let mut primitives = vec![Primitive::Rect {
        x: 0.0,
        y: (top(0.5) + DOT / 2.0).floor(),
        width,
        height: 1.0,
        paint: Paint::Line,
    }];
    match fractions {
        Some(fractions) => {
            let visible = viewport.visible();
            let first = fractions.partition_point(|site| site.position < visible.start());
            let last = fractions.partition_point(|site| site.position < visible.end());
            let sites = &fractions[first..last];
            let crowded = sites.len() as f64 > CROWDED * viewport.width();
            if crowded {
                primitives.extend(cells(viewport, sites, hue));
            }
            let mut drawn = HashSet::new();
            for site in sites.iter().filter(|_| !crowded) {
                let (x, y) = (middle(viewport, site.position) - DOT / 2.0, top(site.value));
                if drawn.insert((x.round() as i32, y.round() as i32)) {
                    primitives.push(Primitive::Rect {
                        x,
                        y,
                        width: DOT,
                        height: DOT,
                        paint: Paint::Hue(hue),
                    });
                }
            }
        }
        None => primitives.push(Primitive::Text {
            x: width / 2.0,
            y: HEIGHT / 2.0,
            content: Cow::Borrowed(ZOOM_HINT),
            size: LABEL_SIZE,
            paint: Paint::Muted,
            font: Font::Ui,
            align: Align::Center,
        }),
    }
    let bottom = HEIGHT - size / 2.0 - 1.0;
    primitives.push(Primitive::Label {
        x: 4.0,
        y: bottom,
        content: Cow::Owned(label.to_owned()),
        size,
        align: Align::Start,
    });
    primitives.push(Primitive::Label {
        x: width - LABEL_INSET,
        y: bottom,
        content: Cow::Borrowed(RANGE),
        size,
        align: Align::End,
    });
    primitives
}

/// The cells of a crowded view. The color of a cell is the share of the sites of its column that
/// are at its height, so that a few sites between many others are pale.
fn cells(viewport: Viewport, sites: &[Fraction], hue: Hue) -> Vec<Primitive> {
    let column = |site: &Fraction| (middle(viewport, site.position) / CELL).floor();
    let mut cells = Vec::new();
    for near in sites.chunk_by(|a, b| column(a) as i32 == column(b) as i32) {
        let mut counts = [0_u32; ROWS];
        for site in near {
            let down = (1.0 - site.value.clamp(0.0, 1.0)) * (ROWS - 1) as f32;
            counts[down.round() as usize] += 1;
        }
        for (row, count) in counts.into_iter().enumerate() {
            let share = count as f32 / near.len() as f32 / FULL;
            if count > 0 {
                cells.push(Primitive::Rect {
                    x: column(&near[0]) * CELL,
                    y: INSET + row as f32 * CELL,
                    width: CELL,
                    height: CELL,
                    paint: Paint::Share(hue, (100.0 * share.min(1.0)).round() as u8),
                });
            }
        }
    }
    cells
}

/// The site whose dot is nearest to a point of the lane, when the point is at most `REACH`
/// pixels from the dot.
pub fn hit(viewport: Viewport, fractions: &[Fraction], (x, y): (f32, f32)) -> Option<usize> {
    let far = REACH + DOT;
    let low = viewport.to_bp(f64::from(x - far)).floor().max(0.0) as u64;
    let high = viewport.to_bp(f64::from(x + far)).ceil().max(0.0) as u64;
    let first = fractions.partition_point(|site| site.position < low);
    fractions[first..]
        .iter()
        .enumerate()
        .take_while(|(_, site)| site.position <= high)
        .map(|(index, site)| {
            let across = (middle(viewport, site.position) - x).abs();
            let down = (top(site.value) + DOT / 2.0 - y).abs();
            (first + index, across.max(down))
        })
        .filter(|(_, distance)| *distance <= REACH + DOT / 2.0)
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .map(|(index, _)| index)
}

#[cfg(test)]
mod tests {
    use genie_core::variant::{Call, Fraction};
    use genie_core::{Region, Viewport};

    use super::{HEIGHT, ZOOM_HINT, hit, lane, top};
    use crate::scene::{Hue, LABEL_SIZE, Paint, Primitive};

    fn site(position: u64, value: f32) -> Fraction {
        Fraction {
            position,
            value,
            depth: Some(30),
            call: Call::Het,
        }
    }

    fn rects(primitives: &[Primitive]) -> Vec<(f32, f32, f32, f32, Paint)> {
        primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Rect {
                    x,
                    y,
                    width,
                    height,
                    paint,
                } => Some((*x, *y, *width, *height, *paint)),
                _ => None,
            })
            .collect()
    }

    /// At 10 pixels a base, each site has a dot in the middle of its base, at the height of
    /// its fraction. A line marks 0.5.
    #[test]
    fn dots_show_the_fraction_of_each_site() {
        let viewport = Viewport::new(1_000, 100.0).show(Region::between(0, 10));
        let sites = [site(2, 0.5), site(5, 1.0), site(8, 0.0), site(20, 0.5)];
        let primitives = lane(
            viewport,
            Some(&sites),
            Hue::Green,
            ("B-allele frequency · NA1", LABEL_SIZE),
        );
        let found = rects(&primitives);
        assert_eq!(found[0], (0.0, 20.0, 100.0, 1.0, Paint::Line));
        let dot = Paint::Hue(Hue::Green);
        assert_eq!(found[1], (23.5, 18.5, 3.0, 3.0, dot));
        assert_eq!(found[2], (53.5, 2.0, 3.0, 3.0, dot));
        assert_eq!(found[3], (83.5, HEIGHT - 5.0, 3.0, 3.0, dot));
        assert_eq!(found.len(), 4);
        let labels: Vec<(String, f32)> = primitives
            .iter()
            .filter_map(|primitive| match primitive {
                Primitive::Label { content, y, .. } => Some((content.to_string(), *y)),
                _ => None,
            })
            .collect();
        let bottom = HEIGHT - 6.0;
        let words: Vec<&str> = labels.iter().map(|(words, _)| words.as_str()).collect();
        assert_eq!(words, ["B-allele frequency · NA1", "0-1"]);
        assert!(labels.iter().all(|(_, y)| (y - bottom).abs() < 1e-4));
        assert_eq!(hit(viewport, &sites, (25.0, 20.0)), Some(0));
        assert_eq!(hit(viewport, &sites, (56.0, 4.5)), Some(1));
        assert_eq!(hit(viewport, &sites, (25.0, 4.0)), None);
        assert_eq!(hit(viewport, &sites, (70.0, 20.0)), None);
    }

    /// Zoomed out, sites in one pixel at the same height give one dot.
    #[test]
    fn pixels_show_each_height_once() {
        let viewport = Viewport::new(1_000_000, 100.0).show(Region::between(0, 1_000_000));
        let sites = [
            site(100, 0.5),
            site(200, 0.5),
            site(300, 0.5),
            site(400, 0.0),
        ];
        let label = ("NA1", LABEL_SIZE);
        let found = rects(&lane(viewport, Some(&sites), Hue::Blue, label));
        assert_eq!(found.len(), 3);
        assert!((found[1].1 - top(0.5)).abs() < 1e-4);
        assert!((found[2].1 - top(0.0)).abs() < 1e-4);
    }

    /// A crowded view tells how many sites are at each height. The first column has 600 sites, of
    /// which 30 are at 0.5 and 6 at 0. The other column has 10 sites at 0.5.
    #[test]
    fn crowded_views_show_the_share_of_the_sites_at_each_height() {
        let viewport = Viewport::new(1_000_000, 100.0).show(Region::between(0, 1_000_000));
        let sites = |start: u64, count: u64, value: f32| {
            (start..start + count).map(move |position| site(position, value))
        };
        let near = sites(0, 564, 1.0).chain(sites(564, 30, 0.5));
        let mut all: Vec<Fraction> = near.chain(sites(594, 6, 0.0)).collect();
        all.extend(sites(500_000, 10, 0.5));
        let lane = |sites: &[Fraction]| {
            let label = ("NA1", LABEL_SIZE);
            rects(&lane(viewport, Some(sites), Hue::Blue, label))[1..].to_vec()
        };
        let cell = |x: f32, y: f32, share: u8| (x, y, 2.0, 2.0, Paint::Share(Hue::Blue, share));
        let wanted = [
            cell(0.0, 2.0, 100),
            cell(0.0, 20.0, 50),
            cell(0.0, 36.0, 10),
            cell(50.0, 20.0, 100),
        ];
        assert_eq!(lane(&all), wanted);
        assert_eq!(lane(&all[..501]), wanted[..1]);
        let dots = lane(&all[..500]);
        assert!(dots.iter().all(|dot| dot.4 == Paint::Hue(Hue::Blue)));
    }

    #[test]
    fn lanes_without_fractions_tell_to_zoom_in() {
        let viewport = Viewport::new(1_000, 100.0).show(Region::between(0, 1_000));
        let primitives = lane(viewport, None, Hue::Blue, ("NA1", LABEL_SIZE));
        let hint = primitives.iter().any(|primitive| {
            matches!(primitive, Primitive::Text { content, .. } if content == ZOOM_HINT)
        });
        assert!(hint);
        assert_eq!(rects(&primitives).len(), 1);
    }
}
