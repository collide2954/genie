//! The settings that change how the tracks load and draw, as one small value for the open session.

use genie_render::alignments::Sizes;
use genie_render::figure::{Labels, Names};

use crate::track::Track;

use super::{NamePlace, Settings, ShowSettings};

/// How the tracks of a session load and draw. The default is the look of genie without settings.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Drawing {
    pub reads: Sizes,
    pub labels: Labels,
    pub show: ShowSettings,
    /// The widest view that loads reads, in bp.
    widest: u64,
}

impl Default for Drawing {
    fn default() -> Self {
        Self::of(&Settings::default())
    }
}

impl Drawing {
    pub fn of(settings: &Settings) -> Self {
        let (reads, labels) = (settings.reads, settings.labels);
        Self {
            reads: Sizes {
                coverage: f32::from(reads.coverage),
                share: f32::from(reads.share) / 100.0,
                row: f32::from(reads.row),
                squished: f32::from(reads.squished),
                indel: u32::from(reads.indel),
            },
            labels: Labels {
                size: f32::from(labels.size),
                ruler: f32::from(labels.ruler),
                names: match labels.names {
                    NamePlace::Lanes => Names::Lanes,
                    NamePlace::Left => Names::Side(f32::from(labels.column)),
                    NamePlace::Hidden => Names::Hidden,
                },
            },
            show: settings.show,
            widest: u64::from(reads.span) * 1_000,
        }
    }

    /// The widest view that loads reads, in bp.
    pub fn read_span(self) -> u64 {
        self.widest
    }

    /// The widest view that shows the data of a track, in bp.
    pub fn span(self, track: &Track) -> u64 {
        if track.source.has_reads() {
            self.read_span()
        } else {
            track.source.span()
        }
    }
}

#[cfg(test)]
mod tests {
    use genie_render::alignments::Sizes;
    use genie_render::figure::{Labels, Names};

    use super::Drawing;
    use crate::settings::Settings;
    use crate::track::reads::ReadFile;

    /// The web viewer and `genie image` draw without settings, so the first values must be the
    /// same there.
    #[test]
    fn the_first_settings_are_the_look_without_settings() {
        let first = Drawing::default();
        assert_eq!(first.reads, Sizes::default());
        assert_eq!(first.labels, Labels::default());
        assert_eq!(first.widest, ReadFile::SPAN);
    }

    #[test]
    fn settings_give_sizes_in_the_units_of_the_drawing() {
        let mut settings = Settings::default();
        for (key, value) in [
            ("read-span", "120"),
            ("coverage-share", "5"),
            ("read-height", "16"),
            ("indel-length", "50"),
            ("label-size", "14"),
            ("names", "left"),
            ("names-width", "200"),
        ] {
            assert!(settings.set(key, value), "{key}");
        }
        let drawing = Drawing::of(&settings);
        assert_eq!(drawing.widest, 120_000);
        let wanted = Sizes {
            share: 0.05,
            row: 16.0,
            indel: 50,
            ..Sizes::default()
        };
        assert_eq!(drawing.reads, wanted);
        let wanted = Labels {
            size: 14.0,
            names: Names::Side(200.0),
            ..Labels::default()
        };
        assert_eq!(drawing.labels, wanted);
    }
}
