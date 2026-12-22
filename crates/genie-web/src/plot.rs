//! The look of the signal tracks of a viewer. The options of a page set it at the start, and the
//! menu of a track changes it, as in the app.

use genie_formats::json::Json;
use genie_render::signal::{self, Scale, Style};

use crate::viewer::choice;

/// The options of the look of a signal track. They have the names of sessions.
const KEYS: [&str; 3] = ["style", "range", "scale"];
/// The scales by their names in sessions, and true for the scale that tracks share.
const SCALES: [(&str, bool); 2] = [("own", false), ("shared", true)];

/// How a signal track shows its values.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Plot {
    pub style: Style,
    /// The range that the page or somebody set. Without one, the track has the range of its values
    /// in view.
    pub range: Option<Scale>,
    /// True when the track has the range of all tracks with a shared scale.
    pub linked: bool,
}

impl Plot {
    /// The look of a track of a type from its options. Only signal tracks take these options, but
    /// a Hi-C track takes a range too. Its highest number is the value with the full color.
    pub fn of(options: &Json, kind: &str) -> Result<Self, String> {
        let signal = matches!(kind, "bigwig" | "bedgraph");
        let ranged = signal || kind == "hic";
        let wrong = KEYS.iter().find(|key| {
            let taken = if **key == "range" { ranged } else { signal };
            options.get(key).is_some() && !taken
        });
        if let Some(key) = wrong {
            let types = if *key == "range" {
                "bigWig, bedGraph and Hi-C"
            } else {
                "bigWig and bedGraph"
            };
            return Err(format!("Only {types} tracks take {key}."));
        }
        let range = options.get("range").map(|range| {
            let wrong = "The range of a track must be a list of two numbers, with the lower number \
                         first.";
            range_of(range).ok_or_else(|| wrong.to_owned())
        });
        Ok(Self {
            style: choice(options, "style", &signal::STYLES)?.unwrap_or_default(),
            range: range.transpose()?,
            linked: choice(options, "scale", &SCALES)?.unwrap_or_default(),
        })
    }

    /// Gives the track a shared scale, or a scale of its own again. A shared scale ends a range
    /// that somebody set.
    pub fn link(&mut self) {
        self.linked = !self.linked;
        if self.linked {
            self.range = None;
        }
    }

    /// Sets the range of the track. Without one, the track has the range of its values in view
    /// again. A range that somebody sets ends a shared scale.
    pub fn fix(&mut self, range: Option<Scale>) {
        self.range = range;
        self.linked &= range.is_none();
    }
}

fn range_of(range: &Json) -> Option<Scale> {
    let [Json::Number(min), Json::Number(max)] = range.list()? else {
        return None;
    };
    Scale::between(*min as f32, *max as f32)
}
