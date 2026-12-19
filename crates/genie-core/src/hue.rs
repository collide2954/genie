/// A color of a track or of an annotation. The palette of a look gives its red, green and blue.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Hue {
    #[default]
    Blue,
    Green,
    Orange,
    Vermillion,
    Purple,
}

impl Hue {
    pub const ALL: [Self; 5] = [
        Self::Blue,
        Self::Green,
        Self::Orange,
        Self::Vermillion,
        Self::Purple,
    ];
}
