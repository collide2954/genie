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

    /// The word for the color.
    pub fn name(self) -> &'static str {
        match self {
            Self::Blue => "blue",
            Self::Green => "green",
            Self::Orange => "orange",
            Self::Vermillion => "vermillion",
            Self::Purple => "purple",
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Hue;

    /// The options of web pages and the sessions name the colors with these words.
    #[test]
    fn hues_have_the_words_of_the_options() {
        let names = Hue::ALL.map(Hue::name);
        assert_eq!(names, ["blue", "green", "orange", "vermillion", "purple"]);
    }
}
