//! The scene of the exon view. It has the transcripts of a gene. Under them are the coverage and
//! the junctions of each read track. The introns are short, so the exons fill the width.

use genie_core::pileup::{Coverage, Junction};
use genie_core::{Feature, Hue, Viewport};

use crate::features::{self, Mode};
use crate::rows::pack;
use crate::sashimi;
use crate::scene::{Align, Font, Paint, Primitive};

const NAME: f32 = 11.0;
/// The height of the line with the name of a lane.
const TITLE: f32 = 20.0;
const EDGE: f32 = 8.0;
/// The space under a lane.
const GAP: f32 = 6.0;
/// The least space between two transcripts of a row, in pixels.
const APART: f64 = 80.0;

/// A read track on the axis of the view.
#[derive(Debug, Clone, PartialEq)]
pub struct Lane {
    pub name: String,
    pub hue: Hue,
    pub coverage: Coverage,
    pub junctions: Vec<Junction>,
    /// The least reads of a junction that shows.
    pub least: u32,
}

fn title(name: String) -> Primitive {
    Primitive::Text {
        x: EDGE,
        y: TITLE / 2.0,
        content: name.into(),
        size: NAME,
        paint: Paint::Muted,
        font: Font::Ui,
        align: Align::Start,
    }
}

/// The height of the lane of a read track.
pub const LANE: f32 = TITLE + sashimi::HEIGHT + GAP;

/// The scene for an axis of a length in a width, and its height. `label` is the size of the names
/// of the transcripts.
pub fn scene(
    (length, width): (u64, f32),
    transcripts: &[Feature],
    lanes: &[Lane],
    label: f32,
) -> (Vec<Primitive>, f32) {
    let viewport = Viewport::new(length, f64::from(width));
    let apart = (viewport.scale() * APART) as u64;
    let rows = pack(transcripts, Feature::span, apart);
    let look = (Mode::Expanded, label);
    let mut genes = features::scene(viewport, transcripts, &rows, look, Hue::default(), true);
    let count = rows.iter().max().map_or(0, |most| most + 1);
    genes.extend(features::more_rows(count, look));
    let lowered = genes.into_iter().map(|part| part.lowered(GAP));
    let mut scene: Vec<Primitive> = lowered.collect();
    let mut y = GAP + features::shape(count, look).height + GAP;
    for lane in lanes {
        let top = sashimi::deepest(viewport, &lane.coverage);
        let look = (lane.hue, lane.least, top);
        let mut own = vec![title(lane.name.clone())];
        let plot = sashimi::scene(viewport, &lane.coverage, &lane.junctions, look);
        own.extend(plot.into_iter().map(|part| part.lowered(TITLE)));
        scene.extend(own.into_iter().map(|part| part.lowered(y)));
        y += LANE;
    }
    (scene, y)
}

#[cfg(test)]
mod tests {
    use genie_core::pileup::{Coverage, Junction};
    use genie_core::{Feature, Hue, Region, Strand};

    use super::{LANE, Lane, TITLE, scene};
    use crate::scene::Primitive;

    #[test]
    fn lanes_stand_under_the_transcripts() {
        let axis = Region::between(0, 400);
        let transcript = |start| {
            Feature::new("GENE1", Region::between(start, 400), Strand::Forward)
                .with_blocks(vec![Region::between(start, 150), Region::between(200, 400)])
        };
        let lane = |name: &str, depth| Lane {
            name: name.to_owned(),
            hue: Hue::default(),
            coverage: Coverage::with_counts(axis, vec![[depth, 0, 0, 0, 0]; 400]).unwrap(),
            junctions: vec![Junction {
                span: Region::between(150, 200),
                count: 12,
                strand: Strand::Forward,
            }],
            least: 1,
        };
        let transcripts = [transcript(0), transcript(50)];
        let lanes = [lane("liver", 40), lane("brain", 7)];
        let (found, height) = scene((400, 800.0), &transcripts, &lanes, 11.0);
        let (_, bare) = scene((400, 800.0), &transcripts, &[], 11.0);
        let each = LANE;
        assert!((height - bare - 2.0 * each).abs() < 0.01);
        let place = |words: &str| {
            found.iter().find_map(|primitive| match primitive {
                Primitive::Text { content, y, .. } if content == words => Some(*y),
                _ => None,
            })
        };
        let (liver, brain) = (place("liver").unwrap(), place("brain").unwrap());
        assert!((liver - bare - TITLE / 2.0).abs() < 0.01);
        assert!((brain - liver - each).abs() < 0.01);
    }
}
