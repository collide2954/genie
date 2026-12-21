//! The whole-genome view, with the main chromosomes side by side, each as wide as its share of
//! the bases.

use genie_core::{Viewport, layout};
use genie_render::ruler;
use iced::Task;

use crate::track::Frame;

use super::{Genie, Message, PANEL_GAP, Panel, Session, panel_width};

/// The least width of a chromosome in the whole-genome view, so that a click can reach it.
const LEAST: f32 = 3.0;
/// The width of a letter of a chromosome name of the first size of the ruler.
const CHARACTER: f32 = 6.0;

/// The name of a chromosome on the ruler of the whole-genome view, without `chr`. A name that
/// does not fit in the width of the chromosome with letters of this size gives nothing.
pub(super) fn name(contig: &str, width: f32, size: f32) -> Option<String> {
    let short = contig
        .strip_prefix("chr")
        .filter(|rest| !rest.is_empty())
        .unwrap_or(contig);
    let letter = CHARACTER * (size / ruler::LABEL_SIZE);
    let fits = short.chars().count() as f32 * letter + 2.0 <= width;
    fits.then(|| short.to_owned())
}

/// Whether the words of the locus box ask for the whole-genome view.
pub(super) fn is_genome(text: &str) -> bool {
    let text = text.trim();
    text.eq_ignore_ascii_case("all") || text.eq_ignore_ascii_case("genome")
}

impl Session {
    /// The width of each panel. It is the same for all panels, or the share of the bases of each
    /// chromosome in the whole-genome view.
    pub(super) fn widths(&self, width: f32) -> Vec<f32> {
        let count = self.count();
        if !self.genome {
            return vec![panel_width(width, count); count];
        }
        let lengths: Vec<u64> = (0..count)
            .map(|panel| self.view(panel).1.length())
            .collect();
        layout::widths(&lengths, width, PANEL_GAP, LEAST)
    }

    /// What a panel with this viewport shows. All panels of the whole-genome view choose the kind
    /// of their data by the longest chromosome.
    pub(super) fn shown(&self, (contig, viewport): (usize, Viewport)) -> Frame {
        let frame = Frame::new(contig, viewport);
        if !self.genome {
            return frame;
        }
        let lengths = (0..self.count()).map(|panel| self.view(panel).1.visible().len());
        Frame {
            widest: lengths.max().unwrap_or(frame.widest),
            ..frame
        }
    }

    /// Whether the values of a chromosome count for the scale that all chromosomes share. A
    /// chromosome with the least width, such as chrM, does not count. Its values can be much higher
    /// than the values of the others.
    pub(super) fn sets_scale(&self, panel: usize) -> bool {
        let wide = |panel: usize| self.view(panel).1.width() > f64::from(LEAST);
        wide(panel) || !(0..self.count()).any(wide)
    }

    /// The share of the width of each panel, for a row of panels.
    pub(super) fn portions(&self) -> Vec<u16> {
        (0..self.count())
            .map(|panel| {
                let tenths = (self.view(panel).1.width() * 10.0).round();
                tenths.clamp(1.0, f64::from(u16::MAX)) as u16
            })
            .collect()
    }

    /// Shows the main chromosomes side by side. False if the reference has no contigs.
    pub(super) fn enter_genome(&mut self, width: f32) -> bool {
        let chosen = self.reference.assembly.chromosomes();
        let Some((first, rest)) = chosen.split_first() else {
            return false;
        };
        let contigs = self.reference.assembly.contigs();
        let lengths: Vec<u64> = chosen
            .iter()
            .map(|contig| contigs[*contig].length)
            .collect();
        let widths = layout::widths(&lengths, width, PANEL_GAP, LEAST);
        self.transition = None;
        self.genome = true;
        self.contig = *first;
        self.viewport = Viewport::new(lengths[0], f64::from(widths[0]));
        self.panels = rest
            .iter()
            .zip(&lengths[1..])
            .zip(&widths[1..])
            .map(|((contig, length), width)| Panel {
                contig: *contig,
                viewport: Viewport::new(*length, f64::from(*width)),
                transition: None,
            })
            .collect();
        for track in &mut self.tracks {
            track.extra.clear();
        }
        true
    }

    /// Goes back to one panel that shows the whole first chromosome.
    pub(super) fn leave_genome(&mut self, width: f32) {
        if !self.genome {
            return;
        }
        self.genome = false;
        self.panels.clear();
        for track in &mut self.tracks {
            track.extra.clear();
        }
        self.transition = None;
        self.viewport = Viewport::new(self.viewport.length(), f64::from(width));
    }

    /// Fits each chromosome to its width again, for example when the window changes.
    pub(super) fn fit_genome(&mut self, width: f32) {
        let widths = self.widths(width);
        self.transition = None;
        self.viewport = Viewport::new(self.viewport.length(), f64::from(widths[0]));
        for (panel, width) in self.panels.iter_mut().zip(&widths[1..]) {
            panel.transition = None;
            panel.viewport = Viewport::new(panel.viewport.length(), f64::from(*width));
        }
    }
}

impl Genie {
    /// Opens the whole-genome view, and keeps the view before it in the history.
    pub(super) fn show_genome(&mut self) -> Task<Message> {
        let width = self.width;
        let Some(session) = &mut self.session else {
            return Task::none();
        };
        let before = session.visit();
        if !session.enter_genome(width) {
            return Task::none();
        }
        session.hide_plot();
        if session.visit() != before {
            session.history.record(before);
        }
        self.drop_cards();
        self.drop_draft();
        self.fetch()
    }
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;
    use std::sync::Arc;

    use genie_core::Region;
    use genie_formats::fai::FaiRecord;
    use genie_formats::features::Kind;
    use genie_formats::tabix::Index;

    use iced::Point;

    use crate::app::{Genie, Message, Sweep};
    use crate::reference::Reference;
    use crate::scene::Pointer;
    use crate::shortcuts::Command;
    use crate::track::{FeatureFile, Format, Source};

    /// A genie with four contigs, which are two chromosomes, an unplaced contig and chrM.
    fn genie() -> Genie {
        with(&[
            ("chr1", 3_000),
            ("chr2", 1_000),
            ("chrUn_x", 500),
            ("chrM", 5),
        ])
    }

    /// A genie with contigs of these names and lengths.
    fn with(contigs: &[(&str, u64)]) -> Genie {
        let mut offset = 0;
        let records = contigs
            .iter()
            .map(|(name, length)| {
                let record = FaiRecord {
                    name: (*name).to_owned(),
                    length: *length,
                    offset,
                    line_bases: 60,
                    line_width: 61,
                };
                offset += length + length / 60 + 8;
                record
            })
            .collect();
        let reference = Arc::new(Reference::fasta(PathBuf::from("ref.fa"), records).unwrap());
        let mut genie = Genie::default();
        genie.settings.motion = false;
        let _ = genie.update(Message::Opened(Ok(reference)));
        let _ = genie.update(Message::Resized(1_000.0));
        genie
    }

    fn go(genie: &mut Genie, locus: &str) {
        let _ = genie.update(Message::LocusEdited(locus.to_owned()));
        let _ = genie.update(Message::LocusSubmitted);
    }

    /// The contig and the visible region of each panel.
    fn panels(genie: &Genie) -> Vec<(usize, Region)> {
        let session = genie.session.as_ref().unwrap();
        (0..session.count())
            .map(|panel| {
                let (contig, viewport) = session.view(panel);
                (contig, viewport.visible())
            })
            .collect()
    }

    #[test]
    fn all_shows_the_main_chromosomes_side_by_side() {
        let mut genie = genie();
        go(&mut genie, "chr2:100-200");
        go(&mut genie, "All");
        let session = genie.session.as_ref().unwrap();
        assert_eq!(session.locus(), "All");
        let whole = |contig, length| (contig, Region::between(0, length));
        assert_eq!(
            panels(&genie),
            [whole(0, 3_000), whole(1, 1_000), whole(2, 5)]
        );
        let widths = session.widths(1_000.0);
        assert!((widths[0] - 3.0 * widths[1]).abs() < 0.01, "{widths:?}");
        assert!((widths[2] - 3.0).abs() < 0.01, "{widths:?}");
        let _ = genie.update(Message::Zoom(1, 2.0, 0.0));
        let _ = genie.update(Message::Pan(0, 50.0));
        let _ = genie.update(Message::Command(Command::Zoom(2.0)));
        assert_eq!(panels(&genie)[..2], [whole(0, 3_000), whole(1, 1_000)]);
        go(&mut genie, "chr1:101-300");
        assert_eq!(panels(&genie), [(0, Region::between(100, 300))]);
        let _ = genie.update(Message::Command(Command::Back));
        assert_eq!(genie.session.as_ref().unwrap().locus(), "All");
        let _ = genie.update(Message::Command(Command::Back));
        assert_eq!(panels(&genie), [(1, Region::between(99, 200))]);
        let _ = genie.update(Message::Command(Command::Forward));
        assert_eq!(panels(&genie).len(), 3);
        go(&mut genie, "genome");
        assert_eq!(panels(&genie).len(), 3);
    }

    #[test]
    fn each_chromosome_loads_its_own_track_data() {
        let mut genie = genie();
        let source = Arc::new(Source {
            location: PathBuf::from("/data/genes.bed.gz").into(),
            name: "genes.bed.gz".to_owned(),
            data: None,
            format: Format::Features(FeatureFile::Indexed {
                kind: Kind::Bed,
                index: Index::default(),
            }),
        });
        let _ = genie.update(Message::TrackOpened(Ok(source)));
        genie.session.as_mut().unwrap().tracks[0].contigs =
            vec![Some("chr1".to_owned()), Some("chr2".to_owned()), None, None];
        go(&mut genie, "All");
        let track = &genie.session.as_ref().unwrap().tracks[0];
        assert_eq!(track.slot(0).wanted, Some((0, Region::between(0, 3_000))));
        assert_eq!(track.slot(1).wanted, Some((1, Region::between(0, 1_000))));
        assert_eq!(track.slot(2).wanted, None);
    }

    /// A chromosome that was open before keeps its data, which has narrower bins than the data
    /// that the whole-genome view loads for the other chromosomes.
    #[test]
    fn densities_are_the_same_with_narrow_and_wide_bins() {
        use genie_core::Viewport;
        use genie_core::signal::Tally;
        use genie_formats::table::Table;
        use genie_render::signal;

        use crate::app::view::signal_columns;

        let mut genie = genie();
        let source = Arc::new(Source {
            location: PathBuf::from("/data/genes.bed").into(),
            name: "genes.bed".to_owned(),
            data: None,
            format: Format::Features(FeatureFile::Table {
                kind: Kind::Bed,
                table: Table::new(Vec::new()),
                names: Vec::new(),
            }),
        });
        let _ = genie.update(Message::TrackOpened(Ok(source)));
        let track = &genie.session.as_ref().unwrap().tracks[0];
        let peaks = |step| -> Vec<f32> {
            let mut tally = Tally::new(Region::between(0, 1_024), step);
            for start in (0..1_024).step_by(24) {
                tally.add(start);
            }
            let columns = signal_columns(track, Viewport::new(1_024, 8.0), &tally.summaries());
            (0_u8..8)
                .map(|pixel| signal::hit(&columns, f32::from(pixel) + 0.5).unwrap())
                .map(|column| column.bin.max)
                .collect()
        };
        let narrow = peaks(4);
        assert_eq!(narrow, peaks(64));
        // The first pixel has 6 features in 128 bases, and the second pixel has 5.
        assert_eq!(narrow[..2], [46_875.0, 39_062.5]);
    }

    /// The features of chrM would fit in its own view, but the other chromosomes are too long for
    /// theirs. All chromosomes then show the same kind of data.
    #[test]
    fn short_chromosomes_show_a_density_as_the_others_do() {
        use genie_core::signal::Summary;
        use genie_formats::table::Table;

        use crate::track::Loaded;

        let table = FeatureFile::Table {
            kind: Kind::Bed,
            table: Table::new(Vec::new()),
            names: Vec::new(),
        };
        let uncounted = FeatureFile::Indexed {
            kind: Kind::Bed,
            index: Index::default(),
        };
        let mut genie = with(&[("chr1", 30_000_000), ("chrM", 16_569)]);
        for (name, file) in [("genes.bed", table), ("genes.bed.gz", uncounted)] {
            let source = Arc::new(Source {
                location: PathBuf::from("/data").join(name).into(),
                name: name.to_owned(),
                data: None,
                format: Format::Features(file),
            });
            let _ = genie.update(Message::TrackOpened(Ok(source)));
        }
        for track in &mut genie.session.as_mut().unwrap().tracks {
            track.contigs = vec![Some("chr1".to_owned()), Some("chrM".to_owned())];
        }
        go(&mut genie, "All");
        let region = Region::between(0, 16_569);
        let wanted = |genie: &Genie, track: usize| {
            genie.session.as_ref().unwrap().tracks[track].slot(1).wanted
        };
        assert_eq!(wanted(&genie, 0), Some((1, region)));
        // A file without counts shows no density, so it shows nothing in all panels.
        assert_eq!(wanted(&genie, 1), None);

        let load = |genie: &mut Genie, loaded: Loaded| {
            let id = genie.session.as_ref().unwrap().tracks[0].id;
            let loaded = Ok(Arc::new(loaded));
            let _ = genie.update(Message::TrackLoaded(id, 1, 1, region, loaded));
        };
        load(&mut genie, Loaded::features(region, Vec::new()));
        assert_eq!(wanted(&genie, 0), Some((1, region)), "features");
        let summaries = vec![Summary::single(region, 5.0)];
        load(&mut genie, Loaded::signal(region, summaries, 1));
        assert_eq!(wanted(&genie, 0), None, "a density");
    }

    #[test]
    fn a_click_opens_a_chromosome_and_a_drag_opens_a_region() {
        let mut genie = genie();
        go(&mut genie, "All");
        let _ = genie.update(Message::Ruler(1, Sweep::Pressed(0.5)));
        let _ = genie.update(Message::Ruler(1, Sweep::Released));
        assert_eq!(panels(&genie), [(1, Region::between(0, 1_000))]);
        go(&mut genie, "All");
        let _ = genie.update(Message::Ruler(0, Sweep::Pressed(0.25)));
        let _ = genie.update(Message::Ruler(0, Sweep::Dragged(0.5)));
        let _ = genie.update(Message::Ruler(0, Sweep::Released));
        assert_eq!(panels(&genie), [(0, Region::between(750, 1_500))]);
        go(&mut genie, "All");
        let pointer = Pointer {
            local: Point::new(10.0, 5.0),
            at: Point::new(10.0, 100.0),
        };
        let _ = genie.update(Message::TrackClicked(7, 2, pointer));
        assert_eq!(panels(&genie), [(2, Region::between(0, 5))]);
        assert!(genie.pinned.is_none());
    }

    #[test]
    fn a_click_on_a_track_opens_the_chromosome_under_it() {
        use genie_core::signal::Summary;
        use genie_formats::table::Table;
        use iced_test::{selector, simulator};

        use crate::track::{Loaded, SignalFile};

        let mut genie = genie();
        let source = Arc::new(Source {
            location: PathBuf::from("/data/coverage.bedGraph").into(),
            name: "coverage.bedGraph".to_owned(),
            data: None,
            format: Format::Signal(SignalFile::BedGraphTable {
                table: Table::new(Vec::new()),
            }),
        });
        let _ = genie.update(Message::TrackOpened(Ok(source)));
        let names = ["chr1", "chr2", "chrM", "chrUn_x"];
        genie.session.as_mut().unwrap().tracks[0].contigs =
            names.iter().map(|name| Some((*name).to_owned())).collect();
        go(&mut genie, "All");
        let (contig, region) = genie.session.as_ref().unwrap().tracks[0]
            .slot(0)
            .wanted
            .unwrap();
        let loaded = Loaded::signal(region, vec![Summary::single(region, 5.0)], 1);
        let _ = genie.update(Message::TrackLoaded(
            0,
            0,
            contig,
            region,
            Ok(Arc::new(loaded)),
        ));
        let mut ui = simulator(genie.view());
        ui.click(selector::id("lane-0")).unwrap();
        let messages: Vec<Message> = ui.into_messages().collect();
        assert!(
            messages
                .iter()
                .any(|message| matches!(message, Message::Ruler(0, Sweep::Pressed(_)))),
            "{messages:?}"
        );
        for message in messages {
            let _ = genie.update(message);
        }
        assert_eq!(panels(&genie), [(0, Region::between(0, 3_000))]);
    }

    #[test]
    fn sessions_keep_the_whole_genome_view() {
        let mut genie = genie();
        go(&mut genie, "All");
        let saved = genie.saved().unwrap();
        assert_eq!(saved.locus.as_deref(), Some("All"));
        let reference = Arc::clone(&genie.session.as_ref().unwrap().reference);
        let mut restored = Genie::default();
        let _ = restored.restore(saved);
        let _ = restored.update(Message::Opened(Ok(reference)));
        assert_eq!(restored.session.as_ref().unwrap().locus(), "All");
        assert_eq!(panels(&restored).len(), 3);
    }

    /// A number as SVG files write it, with at most two decimals and no trailing zeros.
    fn written(value: f32) -> String {
        let text = format!("{value:.2}");
        text.trim_end_matches('0').trim_end_matches('.').to_owned()
    }

    #[test]
    fn figures_of_the_whole_genome_name_each_chromosome_at_its_width() {
        use iced_test::simulator;

        let mut genie = genie();
        go(&mut genie, "All");
        let session = genie.session.as_ref().unwrap();
        let widths = session.widths(1_000.0);
        let svg = genie.figure(session);
        assert!(svg.contains(">All</tspan>"), "{svg}");
        assert!(!svg.contains(">chr2:1-1,000</text>"), "{svg}");
        let middle = widths[0] + super::PANEL_GAP + widths[1] / 2.0;
        let name = format!("<text x=\"{}\"", written(middle));
        let at = svg.find(&name).unwrap_or_else(|| panic!("{name}\n{svg}"));
        let line = svg[at..].lines().next().unwrap_or_default();
        assert!(line.ends_with(">2</text>"), "{line}");
        let mut ui = simulator(genie.export_view(session));
        assert!(ui.find("2").is_ok());
    }

    #[test]
    fn chromosome_names_show_where_they_fit() {
        let name = |contig, width| super::name(contig, width, 11.0);
        assert_eq!(name("chr21", 18.0).as_deref(), Some("21"));
        assert_eq!(name("chr1", 100.0).as_deref(), Some("1"));
        assert_eq!(name("chrM", 3.0), None);
        assert_eq!(name("2L", 30.0).as_deref(), Some("2L"));
        assert_eq!(name("chrUn_scaffold", 30.0), None);
        assert_eq!(super::name("chr21", 18.0, 16.0), None, "larger letters");
    }

    /// The depth of chrM is often a thousand times the depth of the other chromosomes.
    #[test]
    fn signal_tracks_share_one_scale_across_chromosomes() {
        use genie_core::signal::Summary;
        use genie_formats::table::Table;

        use crate::app::view::{signal_columns, signal_scale};
        use crate::track::{Content, Loaded, SignalFile};

        let mut genie = genie();
        let source = Arc::new(Source {
            location: PathBuf::from("/data/coverage.bedGraph").into(),
            name: "coverage.bedGraph".to_owned(),
            data: None,
            format: Format::Signal(SignalFile::BedGraphTable {
                table: Table::new(Vec::new()),
            }),
        });
        let _ = genie.update(Message::TrackOpened(Ok(source)));
        let names = ["chr1", "chr2", "chrM", "chrUn_x"];
        genie.session.as_mut().unwrap().tracks[0].contigs =
            names.iter().map(|name| Some((*name).to_owned())).collect();
        go(&mut genie, "All");
        for (panel, value) in [(0, 10.0), (1, 40.0), (2, 9_000.0)] {
            let (contig, region) = genie.session.as_ref().unwrap().tracks[0]
                .slot(panel)
                .wanted
                .unwrap();
            let summaries = vec![Summary::single(region, value)];
            let loaded = Arc::new(Loaded::signal(region, summaries, 1));
            let _ = genie.update(Message::TrackLoaded(0, panel, contig, region, Ok(loaded)));
        }
        let session = genie.session.as_ref().unwrap();
        let track = &session.tracks[0];
        let scale = |panel| {
            let (contig, viewport) = session.view(panel);
            let Content::Signal(data) = &track.slot(panel).data(contig).unwrap().content else {
                panic!("expected a signal");
            };
            let columns = signal_columns(track, viewport, &data.summaries);
            signal_scale(session, track, panel, &columns).unwrap()
        };
        assert_eq!(scale(0), scale(1));
        assert_eq!(scale(0), scale(2));
        assert!((scale(0).max - 40.0).abs() < 1e-3, "{:?}", scale(0));
    }
}
