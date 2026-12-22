//! The scene of the quality of reads. It has a histogram for each measure, side by side, with its
//! median over it and the values of its two ends under it.

use genie_core::grouped;
use genie_core::quality::{Histogram, Measure, Quality};

use crate::scene::{Align, Font, Paint, Primitive};

/// The height of the scene.
pub const HEIGHT: f32 = 118.0;
const SIDE: f32 = 12.0;
/// The space between two histograms.
const GAP: f32 = 28.0;
const TITLE: f32 = 11.0;
const LABEL: f32 = 10.0;
/// The most width of a bar.
const WIDEST: f32 = 16.0;
/// The least width of the bars that has room for a label at each end.
const ENDS: f32 = 90.0;
/// The top and the bottom of the bars.
const TOP: f32 = 26.0;
const BOTTOM: f32 = 96.0;

/// A bar of a histogram.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Hit {
    pub measure: Measure,
    pub bar: usize,
}

fn name(measure: Measure) -> &'static str {
    match measure {
        Measure::Insert => "Insert size",
        Measure::Length => "Read length",
        Measure::Mapq => "MAPQ",
        Measure::Base => "Base quality",
    }
}

fn unit(measure: Measure) -> &'static str {
    match measure {
        Measure::Insert | Measure::Length => " bp",
        Measure::Mapq | Measure::Base => "",
    }
}

fn nothing(measure: Measure) -> &'static str {
    match measure {
        Measure::Insert => "no read pairs",
        Measure::Length => "no sequences",
        Measure::Mapq => "no reads",
        Measure::Base => "no qualities",
    }
}

/// What the values of a histogram are, for one value and for more.
fn counted(measure: Measure) -> (&'static str, &'static str) {
    match measure {
        Measure::Insert => ("pair", "pairs"),
        Measure::Length | Measure::Mapq => ("read", "reads"),
        Measure::Base => ("base", "bases"),
    }
}

/// The left edge and the width of the histogram of a measure in a scene of a width.
fn column(measure: Measure, width: f32) -> (f32, f32) {
    let count = Measure::ALL.len() as f32;
    let each = ((width - 2.0 * SIDE - (count - 1.0) * GAP) / count).max(1.0);
    (SIDE + measure as usize as f32 * (each + GAP), each)
}

/// The width of a bar of a histogram in a space of a width. A histogram with a small number of
/// bars does not fill its space.
fn step(histogram: &Histogram, each: f32) -> f32 {
    (each / histogram.bars.len() as f32).min(WIDEST)
}

/// The bar at a place of the scene. The space over a bar belongs to it.
pub fn hit(quality: &Quality, width: f32, (x, y): (f32, f32)) -> Option<Hit> {
    if !(TOP..=BOTTOM).contains(&y) {
        return None;
    }
    Measure::ALL.into_iter().find_map(|measure| {
        let histogram = quality.histogram(measure)?;
        let bars = histogram.bars.len();
        let (left, each) = column(measure, width);
        let bar = ((x - left) / step(histogram, each)).floor();
        (bar >= 0.0 && bar < bars as f32).then_some(Hit {
            measure,
            bar: bar as usize,
        })
    })
}

/// The words about a bar, for example "Insert size 300-319 bp: 45 pairs (3.2 %)".
pub fn words(quality: &Quality, hit: Hit) -> Option<String> {
    let histogram = quality.histogram(hit.measure)?;
    let count = *histogram.bars.get(hit.bar)?;
    let (first, last) = histogram.range(hit.bar);
    let range = if hit.bar + 1 == histogram.bars.len() && histogram.has_more() {
        format!("{} or more", grouped(first))
    } else if first == last {
        grouped(first)
    } else {
        format!("{}-{}", grouped(first), grouped(last))
    };
    let (one, many) = counted(hit.measure);
    let share = count as f64 / histogram.total as f64 * 100.0;
    Some(format!(
        "{} {range}{}: {} {} ({share:.1} %)",
        name(hit.measure),
        unit(hit.measure),
        grouped(count),
        if count == 1 { one } else { many },
    ))
}

fn label(content: String, (x, y): (f32, f32), size: f32, align: Align) -> Primitive {
    Primitive::Text {
        x,
        y,
        content: content.into(),
        size,
        paint: Paint::Muted,
        font: Font::Ui,
        align,
    }
}

fn bars(
    scene: &mut Vec<Primitive>,
    histogram: &Histogram,
    (left, each): (f32, f32),
    chosen: Option<usize>,
) {
    let most = histogram.bars.iter().copied().max().unwrap_or(0).max(1) as f32;
    let step = step(histogram, each);
    // Wide bars have a pixel between them.
    let space = if step >= 3.0 { 1.0 } else { 0.0 };
    for (bar, count) in histogram.bars.iter().enumerate() {
        if *count == 0 {
            continue;
        }
        let height = ((BOTTOM - TOP) * *count as f32 / most).max(1.0);
        scene.push(Primitive::Rect {
            x: left + bar as f32 * step,
            y: BOTTOM - height,
            width: (step - space).max(1.0),
            height,
            paint: if chosen == Some(bar) {
                Paint::Text
            } else {
                Paint::Coverage
            },
        });
    }
}

/// The histograms in a scene of a width, with the bar under the pointer in the color of the text.
pub fn scene(quality: &Quality, width: f32, chosen: Option<Hit>) -> Vec<Primitive> {
    let mut scene = Vec::new();
    for measure in Measure::ALL {
        let (left, each) = column(measure, width);
        let histogram = quality.histogram(measure);
        let about = histogram.map_or_else(
            || nothing(measure).to_owned(),
            |histogram| format!("median {}{}", grouped(histogram.median), unit(measure)),
        );
        let title = format!("{} · {about}", name(measure));
        scene.push(label(title, (left, 12.0), TITLE, Align::Start));
        scene.push(Primitive::Rect {
            x: left,
            y: BOTTOM,
            width: each,
            height: 1.0,
            paint: Paint::Line,
        });
        let Some(histogram) = histogram else {
            continue;
        };
        let bar = chosen
            .filter(|hit| hit.measure == measure)
            .map(|hit| hit.bar);
        bars(&mut scene, histogram, (left, each), bar);
        let count = histogram.bars.len();
        let (start, end) = (histogram.start, histogram.range(count - 1).1);
        let mut last = grouped(end);
        if histogram.has_more() {
            last.push('+');
        }
        let y = BOTTOM + 11.0;
        let wide = step(histogram, each) * count as f32;
        if wide >= ENDS {
            scene.push(label(grouped(start), (left, y), LABEL, Align::Start));
            scene.push(label(last, (left + wide, y), LABEL, Align::End));
        } else if last == grouped(start) {
            scene.push(label(last, (left, y), LABEL, Align::Start));
        } else {
            let both = format!("{}-{last}", grouped(start));
            scene.push(label(both, (left, y), LABEL, Align::Start));
        }
    }
    scene
}

#[cfg(test)]
mod tests {
    use genie_core::Region;
    use genie_core::alignment::{Alignment, Mate, Op, Tags};
    use genie_core::quality::{Measure, Quality};

    use super::{BOTTOM, Hit, TOP, column, hit, scene, words};
    use crate::scene::{Paint, Primitive};

    fn quality() -> Quality {
        let reads: Vec<Alignment> = [(300, 60), (304, 60), (310, 0), (310, 60)]
            .iter()
            .enumerate()
            .map(|(index, (insert, mapq))| Alignment {
                name: format!("r{index}"),
                start: 5,
                flags: 1,
                mapq: *mapq,
                cigar: vec![(Op::Match, 4)],
                bases: b"ACGT".to_vec(),
                qualities: Vec::new(),
                mate: Some(Mate {
                    contig: 0,
                    start: 300,
                    insert: *insert,
                }),
                tags: Tags::default(),
            })
            .collect();
        Quality::of(&reads, Region::between(0, 100))
    }

    #[test]
    fn histograms_stand_side_by_side() {
        let edges: Vec<(f32, f32)> = Measure::ALL
            .iter()
            .map(|measure| column(*measure, 1_000.0))
            .collect();
        assert_eq!(edges[0], (12.0, 223.0));
        assert_eq!(edges[3], (765.0, 223.0));
        assert!((edges[3].0 + edges[3].1 - 988.0).abs() < 0.01);
    }

    #[test]
    fn bars_are_as_high_as_their_share_of_the_highest() {
        let quality = quality();
        let chosen = Hit {
            measure: Measure::Insert,
            bar: 10,
        };
        let rects = |chosen| -> Vec<(f32, f32, Paint)> {
            scene(&quality, 1_000.0, chosen)
                .into_iter()
                .filter_map(|primitive| match primitive {
                    Primitive::Rect {
                        x, height, paint, ..
                    } if x < 240.0 && paint != Paint::Line => Some((x, height, paint)),
                    _ => None,
                })
                .collect()
        };
        let found = rects(Some(chosen));
        // The inserts are 300, 304 and two times 310, so the bar of 310 has the full height.
        assert_eq!(found.len(), 3);
        let full = BOTTOM - TOP;
        assert!((found[0].1 - full / 2.0).abs() < 0.01 && (found[2].1 - full).abs() < 0.01);
        assert_eq!(found[2].2, Paint::Text);
        assert!(found[..2].iter().all(|bar| bar.2 != Paint::Text));
        assert!(rects(None).iter().all(|bar| bar.2 != Paint::Text));
    }

    #[test]
    fn a_place_finds_its_bar_and_its_words() {
        let quality = quality();
        let at = |x, y| hit(&quality, 1_000.0, (x, y));
        let first = Hit {
            measure: Measure::Insert,
            bar: 0,
        };
        assert_eq!(at(13.0, 50.0), Some(first));
        assert_eq!(
            words(&quality, first).unwrap(),
            "Insert size 300 bp: 1 pair (25.0 %)"
        );
        // The 11 bars of the insert sizes are 16 pixels wide.
        let last = at(180.0, 50.0).unwrap();
        assert_eq!(
            words(&quality, last).unwrap(),
            "Insert size 310 bp: 2 pairs (50.0 %)"
        );
        assert_eq!(at(190.0, 50.0), None, "after the last bar");
        assert_eq!(at(13.0, 5.0), None, "over the bars");
        assert_eq!(at(800.0, 50.0), None, "no base qualities");
        let mapq = at(515.0, 50.0).unwrap();
        assert_eq!(mapq.measure, Measure::Mapq);
        assert_eq!(words(&quality, mapq).unwrap(), "MAPQ 0-1: 1 read (25.0 %)");
        let most = Hit {
            measure: Measure::Mapq,
            bar: 30,
        };
        assert_eq!(words(&quality, most).unwrap(), "MAPQ 60: 3 reads (75.0 %)");
    }

    #[test]
    fn labels_give_the_medians_and_the_ends() {
        let titles: Vec<String> = scene(&quality(), 1_000.0, None)
            .into_iter()
            .filter_map(|primitive| match primitive {
                Primitive::Text { content, .. } => Some(content.into_owned()),
                _ => None,
            })
            .collect();
        for title in [
            "Insert size · median 304 bp",
            "Read length · median 4 bp",
            "MAPQ · median 60",
            "Base quality · no qualities",
            "300",
            "310",
            "0",
            "60",
            "4",
        ] {
            assert!(titles.iter().any(|found| found == title), "{titles:?}");
        }
    }
}
