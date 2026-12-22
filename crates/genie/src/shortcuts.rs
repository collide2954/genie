//! The commands of genie and the keys that run them. The settings can give each command other keys.

use genie_core::review::Verdict;
use genie_render::controls::{PAGE, STEP, ZOOM};
use iced::keyboard::key::{Named, Physical};
use iced::keyboard::{self, Key, Modifiers};

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Command {
    Pan(f32),
    Zoom(f32),
    Whole,
    /// Show all main chromosomes side by side.
    Genome,
    Help,
    Open,
    Palette,
    Back,
    Forward,
    NextFeature,
    PreviousFeature,
    /// Opens the card of the feature in the center of the view.
    Card,
    Find,
    AddRegion,
    /// Shows the panel of the annotations, or hides it.
    Regions,
    Annotate,
    OpenUrl,
    FocusLocus,
    NextSuggestion,
    PreviousSuggestion,
    Dismiss,
    Export,
    Diagnostics,
    SaveSession,
    Copy,
    /// Undoes the last work on tracks or annotations.
    Undo,
    /// Does the last undone work again.
    Redo,
    /// Shows the tracks panel, or hides it.
    TrackList,
    /// Marks the variant in review as true, false or not sure.
    Mark(Verdict),
    /// Goes to the next or the previous variant in review.
    Step(bool),
    /// Opens the settings window, or closes it.
    Settings,
    /// Goes to the next theme of system, light and dark.
    Theme,
    /// Turns the switch with this key in the settings on or off.
    Flip(&'static str),
}

/// A command that gets its keys from the settings.
#[derive(Debug, Clone, Copy)]
pub struct Shortcut {
    /// The name of the keys in the settings file.
    pub key: &'static str,
    pub command: Command,
    /// The keys in a new genie, with spaces between them.
    first: &'static str,
}

const fn runs(key: &'static str, command: Command, first: &'static str) -> Shortcut {
    Shortcut {
        key,
        command,
        first,
    }
}

/// The commands with keys. Each one has a row in [`crate::settings::rows::ROWS`], in this order.
pub const SHORTCUTS: &[Shortcut] = &[
    runs("key-left", Command::Pan(STEP), "Left"),
    runs("key-right", Command::Pan(-STEP), "Right"),
    runs("key-page-left", Command::Pan(PAGE), "Shift+Left"),
    runs("key-page-right", Command::Pan(-PAGE), "Shift+Right"),
    runs("key-zoom-in", Command::Zoom(ZOOM), "+ Ctrl++"),
    runs("key-zoom-out", Command::Zoom(1.0 / ZOOM), "- Ctrl+-"),
    runs("key-chromosome", Command::Whole, ""),
    runs("key-genome", Command::Genome, ""),
    runs("key-back", Command::Back, "Alt+Left Ctrl+["),
    runs("key-forward", Command::Forward, "Alt+Right Ctrl+]"),
    runs("key-locus", Command::FocusLocus, "Ctrl+L"),
    runs("key-find", Command::Find, "Ctrl+Shift+F"),
    runs("key-next", Command::NextFeature, "Ctrl+F"),
    runs("key-previous", Command::PreviousFeature, "Ctrl+B"),
    runs("key-card", Command::Card, "Ctrl+Enter"),
    runs("key-add-region", Command::AddRegion, "Ctrl+D"),
    runs("key-regions", Command::Regions, ""),
    runs("key-annotate", Command::Annotate, ""),
    runs("key-tracks", Command::TrackList, "Ctrl+Shift+T"),
    runs("key-true", Command::Mark(Verdict::True), "T"),
    runs("key-false", Command::Mark(Verdict::False), "F"),
    runs("key-unsure", Command::Mark(Verdict::Unsure), "U"),
    runs("key-next-variant", Command::Step(true), "N"),
    runs("key-previous-variant", Command::Step(false), "P"),
    runs("key-open", Command::Open, "Ctrl+O"),
    runs("key-open-url", Command::OpenUrl, "Ctrl+U"),
    runs("key-save", Command::SaveSession, "Ctrl+S"),
    runs("key-export", Command::Export, "Ctrl+E"),
    runs("key-copy", Command::Copy, "Ctrl+C"),
    runs("key-undo", Command::Undo, "Ctrl+Z"),
    runs("key-redo", Command::Redo, "Ctrl+Y Ctrl+Shift+Z"),
    runs("key-palette", Command::Palette, "Ctrl+K"),
    runs("key-settings", Command::Settings, "Ctrl+,"),
    runs("key-help", Command::Help, "F1"),
    runs("key-grid", Command::Flip("grid"), ""),
    runs("key-center", Command::Flip("center"), ""),
    runs("key-theme", Command::Theme, ""),
];

macro_rules! function_keys {
    ($($key:ident)+) => {
        [$((Named::$key, stringify!($key))),+]
    };
}

/// The names of the keys that give no character.
const NAMES: [(Named, &str); 14] = [
    (Named::ArrowLeft, "Left"),
    (Named::ArrowRight, "Right"),
    (Named::ArrowUp, "Up"),
    (Named::ArrowDown, "Down"),
    (Named::Home, "Home"),
    (Named::End, "End"),
    (Named::PageUp, "PageUp"),
    (Named::PageDown, "PageDown"),
    (Named::Insert, "Insert"),
    (Named::Delete, "Delete"),
    (Named::Backspace, "Backspace"),
    (Named::Enter, "Enter"),
    (Named::Tab, "Tab"),
    (Named::Space, "Space"),
];
const FUNCTION_KEYS: [(Named, &str); 24] = function_keys!(
    F1 F2 F3 F4 F5 F6 F7 F8 F9 F10 F11 F12 F13 F14 F15 F16 F17 F18 F19 F20 F21 F22 F23 F24
);

/// The words for Ctrl and Alt in the settings file. The file is the same on all systems.
const FILE_WORDS: (&str, &str) = ("Ctrl", "Alt");

/// The key that goes with letters, which is Cmd on macOS and Ctrl on the others.
pub fn modifier() -> &'static str {
    screen_words().0
}

/// The words for Ctrl and Alt on the screen.
fn screen_words() -> (&'static str, &'static str) {
    if cfg!(target_os = "macos") {
        ("Cmd", "Option")
    } else {
        FILE_WORDS
    }
}

fn names() -> impl Iterator<Item = &'static (Named, &'static str)> {
    NAMES.iter().chain(&FUNCTION_KEYS)
}

fn name(named: Named) -> Option<&'static str> {
    names()
        .find(|(known, _)| *known == named)
        .map(|(_, name)| *name)
}

/// The key of a character. The case of a letter makes no difference.
fn character(text: &str) -> Key {
    Key::Character(text.to_lowercase().into())
}

/// The key with a name of the settings file.
fn key(text: &str) -> Option<Key> {
    if let Some((named, _)) = names().find(|(_, name)| name.eq_ignore_ascii_case(text)) {
        return Some(Key::Named(*named));
    }
    let mut letters = text.chars();
    let letter = letters.next()?;
    let is_key = letters.next().is_none() && !letter.is_control() && !letter.is_whitespace();
    is_key.then(|| character(text))
}

/// The capital of a letter. A letter that does not come back from its capital stays as it is.
fn capital(letter: &str) -> String {
    let capital = letter.to_uppercase();
    if capital.to_lowercase() == letter {
        capital
    } else {
        letter.to_owned()
    }
}

/// Keys that somebody pushes together, for example Ctrl and F.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Chord {
    /// True with Ctrl, or with Cmd on macOS.
    command: bool,
    alt: bool,
    shift: bool,
    key: Key,
}

impl Chord {
    /// The keys of a text such as "Ctrl+Shift+F".
    fn read(text: &str) -> Option<Self> {
        let (mut command, mut alt, mut shift) = (false, false, false);
        let mut rest = text;
        // A plus sign at the end of the text is the key itself.
        while let Some((word, after)) = rest.split_once('+')
            && !word.is_empty()
            && !after.is_empty()
        {
            let held = match word.to_lowercase().as_str() {
                "ctrl" | "cmd" => &mut command,
                "alt" | "option" => &mut alt,
                "shift" => &mut shift,
                _ => return None,
            };
            *held = true;
            rest = after;
        }
        Some(Self {
            command,
            alt,
            shift,
            key: key(rest)?,
        })
    }

    fn text(&self, (command, alt): (&str, &str)) -> String {
        let name = match &self.key {
            Key::Named(named) => name(*named).unwrap_or_default().to_owned(),
            Key::Character(text) => capital(text),
            Key::Unidentified => String::new(),
        };
        [
            (self.command, command),
            (self.alt, alt),
            (self.shift, "Shift"),
        ]
        .into_iter()
        .filter(|(held, _)| *held)
        .map(|(_, word)| word)
        .chain([name.as_str()])
        .collect::<Vec<_>>()
        .join("+")
    }

    /// The keys as words for the screen.
    pub fn words(&self) -> String {
        self.text(screen_words())
    }

    /// True for keys that lists and text fields use. They cannot run a command.
    pub fn is_fixed(&self) -> bool {
        let held = self.command || self.alt;
        match self.key {
            Key::Named(Named::ArrowUp | Named::ArrowDown) => !held && !self.shift,
            Key::Named(Named::Enter) => !held,
            _ => false,
        }
    }
}

/// The chords without repeats, in their order.
fn once(chords: impl IntoIterator<Item = Chord>) -> Vec<Chord> {
    let mut kept = Vec::new();
    for chord in chords {
        if !kept.contains(&chord) {
            kept.push(chord);
        }
    }
    kept
}

/// The keys of a text with spaces between them. A wrong text gives nothing.
fn chords(text: &str) -> Option<Vec<Chord>> {
    let chords: Option<Vec<Chord>> = text
        .split_whitespace()
        .map(|word| Chord::read(word).filter(|chord| !chord.is_fixed()))
        .collect();
    chords.map(once)
}

/// The place of the command with the keys of a setting.
fn place(key: &str) -> Option<usize> {
    SHORTCUTS.iter().position(|shortcut| shortcut.key == key)
}

/// The keys of the commands, in the order of [`SHORTCUTS`]. Two commands never have the same keys.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Keys(Vec<Vec<Chord>>);

impl Default for Keys {
    fn default() -> Self {
        let first = |shortcut: &Shortcut| chords(shortcut.first).unwrap_or_default();
        Self(SHORTCUTS.iter().map(first).collect())
    }
}

impl Keys {
    fn at(&self, place: Option<usize>) -> &[Chord] {
        place
            .and_then(|place| self.0.get(place))
            .map_or(&[], Vec::as_slice)
    }

    fn of(&self, command: Command) -> &[Chord] {
        let has = |shortcut: &Shortcut| shortcut.command == command;
        self.at(SHORTCUTS.iter().position(has))
    }

    /// Gives a command keys, and takes these keys from the other commands.
    fn put(&mut self, place: usize, chords: Vec<Chord>) {
        for other in &mut self.0 {
            other.retain(|chord| !chords.contains(chord));
        }
        self.0[place] = chords;
    }

    /// The keys of a setting as the text of the settings file.
    pub fn value(&self, key: &str) -> String {
        let chords = self.at(place(key)).iter();
        let words: Vec<String> = chords.map(|chord| chord.text(FILE_WORDS)).collect();
        words.join(" ")
    }

    /// The keys of a setting as words for the screen.
    pub fn words(&self, key: &str) -> Vec<String> {
        self.at(place(key)).iter().map(Chord::words).collect()
    }

    /// Gives a setting the keys of a text, and takes these keys from the other settings. Returns
    /// false, and changes nothing, for a text with wrong keys.
    pub fn set(&mut self, key: &str, text: &str) -> bool {
        let (Some(place), Some(chords)) = (place(key), chords(text)) else {
            return false;
        };
        self.put(place, chords);
        true
    }

    /// Puts keys in the place of other keys of a setting, or after its last keys. The other
    /// settings lose these keys.
    pub fn give(&mut self, key: &str, at: usize, chord: Chord) {
        let Some(place) = place(key) else {
            return;
        };
        let mut chords = self.0[place].clone();
        match chords.get_mut(at) {
            Some(known) => *known = chord,
            None => chords.push(chord),
        }
        self.put(place, once(chords));
    }

    /// Removes keys from a setting.
    pub fn remove(&mut self, key: &str, at: usize) {
        if let Some(place) = place(key)
            && at < self.0[place].len()
        {
            self.0[place].remove(at);
        }
    }

    /// The keys that menus and tips show for a command. The text is empty for a command without
    /// keys. On macOS, keys without Option come first.
    pub fn hint(&self, command: Command) -> String {
        let chords = self.of(command);
        let chord = chords
            .iter()
            .find(|chord| cfg!(target_os = "macos") && !chord.alt)
            .or(chords.first());
        chord.map(Chord::words).unwrap_or_default()
    }

    /// The keys that menus show for each of some commands, with a separator between them.
    pub fn hints(&self, commands: &[Command], separator: &str) -> String {
        let hints = commands.iter().map(|command| self.hint(*command));
        let hints: Vec<String> = hints.filter(|hint| !hint.is_empty()).collect();
        hints.join(separator)
    }

    /// All keys of a command as words.
    pub fn all(&self, command: Command) -> String {
        let words: Vec<String> = self.of(command).iter().map(Chord::words).collect();
        words.join(", ")
    }

    /// Words for a tip, with the keys of their command.
    pub fn tip(&self, words: &str, command: Command) -> String {
        let hint = self.hint(command);
        if hint.is_empty() {
            words.to_owned()
        } else {
            format!("{words} ({hint})")
        }
    }

    /// The command of a pushed key.
    pub fn command(&self, press: &Press) -> Option<Command> {
        if press.is_of_the_system() {
            return None;
        }
        let holder = |chord: &Chord| self.0.iter().position(|chords| chords.contains(chord));
        let given = press.chords().iter().find_map(holder);
        given
            .map(|place| SHORTCUTS[place].command)
            .or_else(|| press.fixed())
    }
}

/// A key that somebody pushed, with the keys that they held.
#[derive(Debug, Clone, PartialEq)]
pub struct Press {
    /// The key without Shift.
    key: Key,
    /// The key with Shift, for example a plus sign in place of an equals sign.
    shifted: Key,
    physical: Physical,
    modifiers: Modifiers,
    /// True for the events of a key that stays down.
    pub repeat: bool,
}

/// A key with its character in lower case.
fn lower(key: Key) -> Key {
    match key {
        Key::Character(text) => character(&text),
        other => other,
    }
}

impl Press {
    /// The pushed key of an event. A key such as Shift alone gives nothing.
    pub fn of(event: keyboard::Event) -> Option<Self> {
        let keyboard::Event::KeyPressed {
            key,
            modified_key,
            physical_key,
            modifiers,
            repeat,
            ..
        } = event
        else {
            return None;
        };
        let is_known = match &key {
            Key::Named(named) => *named == Named::Escape || name(*named).is_some(),
            Key::Character(_) => true,
            Key::Unidentified => false,
        };
        is_known.then(|| Self {
            key: lower(key),
            shifted: lower(modified_key),
            physical: physical_key,
            modifiers,
            repeat,
        })
    }

    /// The way that a press moves the focus. Tab goes to the next button or field, and Shift+Tab
    /// goes back.
    pub fn focus(&self) -> Option<bool> {
        let tab = self.key == Key::Named(Named::Tab);
        let held = self.modifiers.command() || self.modifiers.alt() || self.is_of_the_system();
        (tab && !held).then(|| !self.modifiers.shift())
    }

    /// True with a key that the system uses with other keys. An example is the Windows key.
    fn is_of_the_system(&self) -> bool {
        if cfg!(target_os = "macos") {
            self.modifiers.control()
        } else {
            self.modifiers.logo()
        }
    }

    fn with(&self, shift: bool, key: &Key) -> Chord {
        Chord {
            command: self.modifiers.command(),
            alt: self.modifiers.alt(),
            shift,
            key: key.clone(),
        }
    }

    /// The Latin letter at the place of the key, for a key of another alphabet.
    fn latin(&self) -> Option<Key> {
        let letter = self.key.to_latin(self.physical)?;
        Some(character(&letter.to_string()))
    }

    /// The other character that the key gives with Shift, for example a plus sign. A letter gives
    /// its capital, which is no other character here. Alt also changes characters on macOS.
    fn symbol(&self) -> Option<&Key> {
        let has_symbol = self.modifiers.shift()
            && !self.modifiers.alt()
            && matches!(self.shifted, Key::Character(_))
            && self.shifted != self.key;
        has_symbol.then_some(&self.shifted)
    }

    /// The keys that this press can mean, the best first. A press with Shift can also mean the
    /// symbol that it gives, or the keys without Shift. A letter with Ctrl or Alt needs the same
    /// Shift.
    fn chords(&self) -> Vec<Chord> {
        let shift = self.modifiers.shift();
        let keys: Vec<Key> = [Some(self.key.clone()), self.latin()]
            .into_iter()
            .flatten()
            .collect();
        let mut chords: Vec<Chord> = keys.iter().map(|key| self.with(shift, key)).collect();
        let symbol = self.symbol();
        let held = self.modifiers.command() || self.modifiers.alt();
        if shift && (symbol.is_some() || !held) {
            let keys = symbol.into_iter().chain(&keys);
            chords.extend(keys.map(|key| self.with(false, key)));
        }
        // A plus sign needs Shift on many keyboards, so the key without Shift counts as one too.
        let equals = character("=");
        if chords.iter().any(|chord| chord.key == equals) {
            chords.push(self.with(false, &character("+")));
        }
        chords
    }

    /// The keys of this press for the settings. Shift and a key with a symbol give the symbol, for
    /// example a plus sign. Keys of the system, Escape and unknown characters give nothing.
    pub fn chord(&self) -> Option<Chord> {
        if self.is_of_the_system() {
            return None;
        }
        let chord = match (self.symbol(), self.latin()) {
            (Some(symbol), _) => self.with(false, symbol),
            (None, Some(letter)) => self.with(self.modifiers.shift(), &letter),
            (None, None) => self.with(self.modifiers.shift(), &self.key),
        };
        let reads_back = Chord::read(&chord.text(FILE_WORDS)).as_ref() == Some(&chord);
        reads_back.then_some(chord)
    }

    /// The command of a key that the settings cannot change.
    fn fixed(&self) -> Option<Command> {
        match self.key {
            Key::Named(Named::ArrowDown) => Some(Command::NextSuggestion),
            Key::Named(Named::ArrowUp) => Some(Command::PreviousSuggestion),
            Key::Named(Named::Escape) => Some(Command::Dismiss),
            Key::Named(Named::F12) => Some(Command::Diagnostics),
            _ => None,
        }
    }
}

#[cfg(test)]
impl Press {
    /// The press of a key that gives no symbol with Shift.
    pub fn new(key: Key, modifiers: Modifiers) -> Self {
        let key = lower(key);
        Self {
            shifted: key.clone(),
            key,
            physical: Physical::Unidentified(keyboard::key::NativeCode::Unidentified),
            modifiers,
            repeat: false,
        }
    }

    /// The press of the keys of a text of the settings file.
    pub fn read(text: &str) -> Self {
        let chord = Chord::read(text).unwrap();
        let held = [
            (chord.command, Modifiers::COMMAND),
            (chord.alt, Modifiers::ALT),
            (chord.shift, Modifiers::SHIFT),
        ];
        let held = held.into_iter().filter(|(is_held, _)| *is_held);
        Self::new(chord.key, held.map(|(_, modifier)| modifier).collect())
    }
}

#[cfg(test)]
mod tests {
    use genie_core::review::Verdict;
    use iced::keyboard::key::{Code, Named, Physical};
    use iced::keyboard::{self, Key, Modifiers};

    use super::{Chord, Command, FILE_WORDS, Keys, Press, SHORTCUTS, chords};

    fn letter(text: &str) -> Key {
        Key::Character(text.into())
    }

    /// The command of the keys of a text.
    fn run(text: &str) -> Option<Command> {
        Keys::default().command(&Press::read(text))
    }

    /// The press of a key that gives a symbol with Shift.
    fn symbol(key: &str, symbol: &str, modifiers: Modifiers) -> Press {
        Press {
            shifted: letter(symbol),
            ..Press::new(letter(key), modifiers | Modifiers::SHIFT)
        }
    }

    /// The keys that the settings take from a press, as the settings file has them.
    fn recorded(press: &Press) -> Option<String> {
        press.chord().map(|chord| chord.text(FILE_WORDS))
    }

    #[test]
    fn each_command_has_its_first_keys() {
        for (text, command) in [
            ("Left", Command::Pan(0.25)),
            ("Right", Command::Pan(-0.25)),
            ("Shift+Left", Command::Pan(1.0)),
            ("Shift+Right", Command::Pan(-1.0)),
            ("Alt+Left", Command::Back),
            ("Alt+Right", Command::Forward),
            ("Ctrl+[", Command::Back),
            ("Ctrl+]", Command::Forward),
            ("Ctrl+F", Command::NextFeature),
            ("Ctrl+B", Command::PreviousFeature),
            ("Ctrl+Shift+F", Command::Find),
            ("Ctrl+D", Command::AddRegion),
            ("Ctrl+Z", Command::Undo),
            ("Ctrl+Y", Command::Redo),
            ("Ctrl+Shift+Z", Command::Redo),
            ("Ctrl+Shift+T", Command::TrackList),
            ("Ctrl+,", Command::Settings),
            ("Ctrl+K", Command::Palette),
            ("Ctrl+O", Command::Open),
            ("Ctrl+U", Command::OpenUrl),
            ("Ctrl+L", Command::FocusLocus),
            ("Ctrl+E", Command::Export),
            ("Ctrl+C", Command::Copy),
            ("Ctrl+S", Command::SaveSession),
            ("T", Command::Mark(Verdict::True)),
            ("F", Command::Mark(Verdict::False)),
            ("U", Command::Mark(Verdict::Unsure)),
            ("N", Command::Step(true)),
            ("P", Command::Step(false)),
            ("F1", Command::Help),
        ] {
            assert_eq!(run(text), Some(command), "{text}");
        }
        for text in ["[", "B", "D", "Ctrl+T", "Alt+N", "Q", "Enter", "Ctrl+Left"] {
            assert_eq!(run(text), None, "{text}");
        }
    }

    #[test]
    fn some_keys_stay_the_same() {
        assert_eq!(run("Down"), Some(Command::NextSuggestion));
        assert_eq!(run("Up"), Some(Command::PreviousSuggestion));
        assert_eq!(run("F12"), Some(Command::Diagnostics));
        let escape = Press::new(Key::Named(Named::Escape), Modifiers::empty());
        assert_eq!(Keys::default().command(&escape), Some(Command::Dismiss));
        assert_eq!(escape.chord(), None);
    }

    /// Shift makes no difference for a letter alone. A command with Ctrl and a letter needs the
    /// same Shift. Else it could run in the place of a command that has no keys now.
    #[test]
    fn shift_counts_for_letters_with_ctrl_alone() {
        assert_eq!(run("Shift+T"), Some(Command::Mark(Verdict::True)));
        assert_eq!(run("Shift+F1"), Some(Command::Help));
        assert_eq!(run("Ctrl+Shift+D"), None);
        assert_eq!(run("Alt+Shift+Left"), None);
        let capital = Press::new(letter("K"), Modifiers::COMMAND);
        assert_eq!(Keys::default().command(&capital), Some(Command::Palette));
    }

    #[test]
    fn plus_and_minus_zoom_on_each_keyboard() {
        let keys = Keys::default();
        for modifiers in [Modifiers::empty(), Modifiers::COMMAND] {
            for text in ["+", "="] {
                let press = Press::new(letter(text), modifiers);
                assert_eq!(keys.command(&press), Some(Command::Zoom(2.0)), "{text}");
            }
            let minus = Press::new(letter("-"), modifiers);
            assert_eq!(keys.command(&minus), Some(Command::Zoom(0.5)));
            let plus = symbol("=", "+", modifiers);
            assert_eq!(keys.command(&plus), Some(Command::Zoom(2.0)));
            let plus = symbol("1", "+", modifiers);
            assert_eq!(keys.command(&plus), Some(Command::Zoom(2.0)));
            let underscore = symbol("-", "_", modifiers);
            assert_eq!(keys.command(&underscore), Some(Command::Zoom(0.5)));
        }
    }

    #[test]
    fn keys_of_the_system_run_nothing() {
        let other = if cfg!(target_os = "macos") {
            Modifiers::CTRL
        } else {
            Modifiers::LOGO
        };
        for key in [
            Key::Named(Named::ArrowLeft),
            Key::Named(Named::F12),
            letter("t"),
        ] {
            let press = Press::new(key, other);
            assert_eq!(Keys::default().command(&press), None);
            assert_eq!(press.chord(), None);
        }
    }

    #[test]
    fn a_key_of_another_alphabet_counts_as_its_latin_letter() {
        let press = Press {
            physical: Physical::Code(Code::KeyF),
            ..Press::new(letter("А"), Modifiers::COMMAND)
        };
        assert_eq!(Keys::default().command(&press), Some(Command::NextFeature));
        assert_eq!(recorded(&press).as_deref(), Some("Ctrl+F"));
    }

    #[test]
    fn an_event_of_a_key_gives_a_press() {
        let event = |key: Key| keyboard::Event::KeyPressed {
            modified_key: key.clone(),
            key,
            physical_key: Physical::Code(Code::KeyK),
            location: keyboard::Location::Standard,
            modifiers: Modifiers::COMMAND,
            text: None,
            repeat: true,
        };
        let press = Press::of(event(letter("k"))).unwrap();
        assert_eq!(Keys::default().command(&press), Some(Command::Palette));
        assert!(press.repeat);
        for key in [Key::Named(Named::Shift), Key::Unidentified] {
            assert_eq!(Press::of(event(key)), None);
        }
        let changed = keyboard::Event::ModifiersChanged(Modifiers::SHIFT);
        assert_eq!(Press::of(changed), None);
    }

    #[test]
    fn the_first_keys_are_good_and_run_one_command_each() {
        let mut all: Vec<Chord> = Vec::new();
        for shortcut in SHORTCUTS {
            assert_eq!(Keys::default().value(shortcut.key), shortcut.first);
            for chord in chords(shortcut.first).unwrap() {
                assert!(!all.contains(&chord), "{chord:?}");
                all.push(chord);
            }
        }
        assert!(all.len() > 30);
    }

    #[test]
    fn keys_read_back_what_they_write() {
        let mut keys = Keys::default();
        for text in [
            "Ctrl++",
            "Ctrl+, Ctrl+. Alt+Shift+-",
            "PageUp Shift+PageDown Ctrl+Space",
            "Ctrl+Alt+Shift+F24",
            "ß Ctrl+É ı",
            "",
        ] {
            assert!(keys.set("key-open", text), "{text}");
            assert_eq!(keys.value("key-open"), text);
        }
        assert!(keys.set("key-open", "cmd+option+pageup  shift+a Shift+A"));
        assert_eq!(keys.value("key-open"), "Ctrl+Alt+PageUp Shift+A");
        for wrong in [
            "Ctrl",
            "Ctrl+",
            "Hyper+A",
            "no such value",
            "Up",
            "Shift+Enter",
            "Escape",
        ] {
            assert!(!keys.set("key-open", wrong), "{wrong}");
        }
        assert_eq!(keys.value("key-open"), "Ctrl+Alt+PageUp Shift+A");
        assert!(!keys.set("key-zebra", "A"));
    }

    /// Each press that the settings take runs the command that gets its keys.
    #[test]
    fn a_pushed_key_gives_the_keys_of_a_setting() {
        let shift = Modifiers::SHIFT;
        let both = Modifiers::COMMAND | shift;
        let page = Key::Named(Named::PageUp);
        for (press, text) in [
            (Press::new(letter("g"), both), "Ctrl+Shift+G"),
            (Press::new(page, shift), "Shift+PageUp"),
            (symbol("=", "+", Modifiers::COMMAND), "Ctrl++"),
            (symbol("/", "?", Modifiers::empty()), "?"),
            (symbol("é", "2", Modifiers::COMMAND), "Ctrl+2"),
            (symbol("1", "!", Modifiers::ALT), "Alt+Shift+1"),
            (Press::new(letter("ß"), Modifiers::COMMAND), "Ctrl+ß"),
            (Press::new(letter("="), Modifiers::empty()), "="),
        ] {
            assert_eq!(recorded(&press).as_deref(), Some(text));
            let mut keys = Keys::default();
            keys.give("key-genome", 0, press.chord().unwrap());
            assert_eq!(keys.command(&press), Some(Command::Genome), "{text}");
        }
        for unknown in ["", " ", "ab"] {
            let press = Press::new(letter(unknown), Modifiers::empty());
            assert_eq!(press.chord(), None, "{unknown:?}");
        }
    }

    #[test]
    fn lists_and_text_fields_keep_their_keys() {
        let fixed = |text| Press::read(text).chord().unwrap().is_fixed();
        assert!(fixed("Up") && fixed("Down") && fixed("Enter") && fixed("Shift+Enter"));
        assert!(!fixed("Shift+Up") && !fixed("Ctrl+Down") && !fixed("Alt+Enter"));
    }

    #[test]
    fn keys_move_from_one_command_to_another() {
        let mut keys = Keys::default();
        let chord = |text| Chord::read(text).unwrap();
        keys.give("key-open", 1, chord("Ctrl+Shift+O"));
        assert_eq!(keys.value("key-open"), "Ctrl+O Ctrl+Shift+O");
        keys.give("key-open", 0, chord("Ctrl+F"));
        assert_eq!(keys.value("key-open"), "Ctrl+F Ctrl+Shift+O");
        assert_eq!(keys.value("key-next"), "");
        // Keys that the command has already stay once.
        keys.give("key-open", 0, chord("Ctrl+Shift+O"));
        assert_eq!(keys.value("key-open"), "Ctrl+Shift+O");
        keys.remove("key-open", 0);
        keys.remove("key-open", 0);
        assert_eq!(keys.value("key-open"), "");
        assert!(keys.set("key-redo", "Ctrl+Z Ctrl+Y"));
        assert_eq!(keys.value("key-undo"), "");
        assert_eq!(keys.command(&Press::read("Ctrl+Z")), Some(Command::Redo));
    }

    #[test]
    fn menus_show_the_first_keys_of_a_command() {
        let mut keys = Keys::default();
        let (back, export, page) = if cfg!(target_os = "macos") {
            ("Cmd+[", "Export (Cmd+E)", "Option+PageUp")
        } else {
            ("Alt+Left", "Export (Ctrl+E)", "Alt+PageUp")
        };
        assert_eq!(keys.hint(Command::Back), back);
        assert_eq!(keys.tip("Export", Command::Export), export);
        assert_eq!(keys.hint(Command::Whole), "");
        assert_eq!(keys.tip("All", Command::Whole), "All");
        let zoom = [Command::Zoom(2.0), Command::Whole, Command::Zoom(0.5)];
        assert_eq!(keys.hints(&zoom, " or "), "+ or -");
        assert_eq!(keys.all(Command::Back).matches(", ").count(), 1);
        assert!(keys.set("key-genome", "Alt+PageUp"));
        assert_eq!(keys.words("key-genome"), [page]);
        assert_eq!(keys.all(Command::Genome), page);
    }
}
