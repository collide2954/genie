//! A small JSON reader for the answers of web services, such as the BLAT server of UCSC. A writer
//! makes the files of the web viewer.

use std::fmt::Write as _;

/// A JSON value.
#[derive(Debug, Clone, PartialEq)]
pub enum Json {
    Null,
    Bool(bool),
    Number(f64),
    Text(String),
    List(Vec<Json>),
    Object(Vec<(String, Json)>),
}

impl Json {
    /// The value of a key of an object.
    pub fn get(&self, key: &str) -> Option<&Json> {
        match self {
            Self::Object(entries) => entries
                .iter()
                .find(|(name, _)| name == key)
                .map(|(_, value)| value),
            _ => None,
        }
    }

    pub fn list(&self) -> Option<&[Json]> {
        match self {
            Self::List(items) => Some(items),
            _ => None,
        }
    }

    /// A text, or a number as text.
    pub fn text(&self) -> Option<String> {
        match self {
            Self::Text(text) => Some(text.clone()),
            Self::Number(number) => Some(number.to_string()),
            _ => None,
        }
    }

    /// The value as the text of a JSON file. A list or an object that is short is on one line, else
    /// each of its items has its own line.
    pub fn write(&self) -> String {
        let mut out = String::new();
        self.put(&mut out, 0);
        out.push('\n');
        out
    }

    fn put(&self, out: &mut String, depth: usize) {
        let line = self.line();
        let (open, close, items): (_, _, Vec<(Option<&String>, &Json)>) = match self {
            Self::List(items) if line.len() > LINE => {
                ('[', ']', items.iter().map(|item| (None, item)).collect())
            }
            Self::Object(entries) if line.len() > LINE => {
                let entries = entries.iter().map(|(key, value)| (Some(key), value));
                ('{', '}', entries.collect())
            }
            _ => {
                out.push_str(&line);
                return;
            }
        };
        out.push(open);
        for (index, (key, value)) in items.into_iter().enumerate() {
            out.push_str(if index == 0 { "\n" } else { ",\n" });
            out.push_str(&"  ".repeat(depth + 1));
            if let Some(key) = key {
                quoted(out, key);
                out.push_str(": ");
            }
            value.put(out, depth + 1);
        }
        out.push('\n');
        out.push_str(&"  ".repeat(depth));
        out.push(close);
    }

    /// The value on one line. A number that JSON does not have gives null.
    fn line(&self) -> String {
        let mut out = String::new();
        match self {
            Self::Bool(value) => out.push_str(if *value { "true" } else { "false" }),
            Self::Number(number) if number.is_finite() => out = number.to_string(),
            Self::Null | Self::Number(_) => out.push_str("null"),
            Self::Text(text) => quoted(&mut out, text),
            Self::List(items) => {
                let items: Vec<String> = items.iter().map(Self::line).collect();
                out = format!("[{}]", items.join(", "));
            }
            Self::Object(entries) => {
                let entry = |(key, value): &(String, Json)| {
                    let mut entry = String::new();
                    quoted(&mut entry, key);
                    entry + ": " + &value.line()
                };
                let entries: Vec<String> = entries.iter().map(entry).collect();
                out = format!("{{{}}}", entries.join(", "));
            }
        }
        out
    }
}

/// The longest list or object that a JSON file has on one line.
const LINE: usize = 90;

/// Writes a text as a string of JSON.
pub fn quoted(out: &mut String, text: &str) {
    out.push('"');
    for letter in text.chars() {
        match letter {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            letter if letter.is_control() => {
                let _ = write!(out, "\\u{:04x}", u32::from(letter));
            }
            letter => out.push(letter),
        }
    }
    out.push('"');
}

/// The deepest lists and objects in lists and objects that genie reads.
const DEPTH: usize = 64;

/// Reads a JSON text, or says why it is not valid.
pub fn parse(text: &str) -> Result<Json, String> {
    let mut reader = Reader {
        bytes: text.as_bytes(),
        at: 0,
    };
    let value = reader.value(0)?;
    reader.space();
    if reader.at < reader.bytes.len() {
        return Err(reader.wrong("there is more text after the value"));
    }
    Ok(value)
}

struct Reader<'a> {
    bytes: &'a [u8],
    at: usize,
}

impl Reader<'_> {
    fn peek(&self) -> Option<u8> {
        self.bytes.get(self.at).copied()
    }

    fn space(&mut self) {
        while matches!(self.peek(), Some(b' ' | b'\t' | b'\n' | b'\r')) {
            self.at += 1;
        }
    }

    fn wrong(&self, what: &str) -> String {
        format!("The JSON text is not valid at byte {}: {what}.", self.at)
    }

    fn value(&mut self, depth: usize) -> Result<Json, String> {
        if depth > DEPTH {
            return Err(self.wrong("the lists are too deep"));
        }
        self.space();
        match self.peek() {
            Some(b'{') => self.object(depth),
            Some(b'[') => self.array(depth),
            Some(b'"') => self.text().map(Json::Text),
            Some(b't') => self.word("true", Json::Bool(true)),
            Some(b'f') => self.word("false", Json::Bool(false)),
            Some(b'n') => self.word("null", Json::Null),
            Some(b'-' | b'0'..=b'9') => self.number(),
            _ => Err(self.wrong("a value is missing")),
        }
    }

    fn word(&mut self, word: &str, value: Json) -> Result<Json, String> {
        if self.bytes[self.at..].starts_with(word.as_bytes()) {
            self.at += word.len();
            Ok(value)
        } else {
            Err(self.wrong("a word is not known"))
        }
    }

    fn number(&mut self) -> Result<Json, String> {
        let start = self.at;
        while matches!(
            self.peek(),
            Some(b'-' | b'+' | b'.' | b'e' | b'E' | b'0'..=b'9')
        ) {
            self.at += 1;
        }
        std::str::from_utf8(&self.bytes[start..self.at])
            .ok()
            .and_then(|text| text.parse::<f64>().ok())
            .map(Json::Number)
            .ok_or_else(|| self.wrong("a number is not valid"))
    }

    fn hex(&mut self) -> Result<u32, String> {
        let digits = self
            .bytes
            .get(self.at..self.at + 4)
            .and_then(|digits| std::str::from_utf8(digits).ok())
            .and_then(|digits| u32::from_str_radix(digits, 16).ok())
            .ok_or_else(|| self.wrong("an escape is not valid"))?;
        self.at += 4;
        Ok(digits)
    }

    /// A text in quotes. A pair of surrogate escapes gives one letter.
    fn text(&mut self) -> Result<String, String> {
        self.at += 1;
        let mut bytes = Vec::new();
        loop {
            let byte = self.peek().ok_or_else(|| self.wrong("a text has no end"))?;
            self.at += 1;
            match byte {
                b'"' => return Ok(String::from_utf8_lossy(&bytes).into_owned()),
                b'\\' => {
                    let escape = self.peek().ok_or_else(|| self.wrong("a text has no end"))?;
                    self.at += 1;
                    let letter = match escape {
                        b'"' => '"',
                        b'\\' => '\\',
                        b'/' => '/',
                        b'b' => '\u{8}',
                        b'f' => '\u{c}',
                        b'n' => '\n',
                        b'r' => '\r',
                        b't' => '\t',
                        b'u' => self.unicode()?,
                        _ => return Err(self.wrong("an escape is not known")),
                    };
                    let mut buffer = [0; 4];
                    bytes.extend_from_slice(letter.encode_utf8(&mut buffer).as_bytes());
                }
                _ => bytes.push(byte),
            }
        }
    }

    fn unicode(&mut self) -> Result<char, String> {
        let high = self.hex()?;
        if (0xD800..0xDC00).contains(&high) && self.bytes[self.at..].starts_with(b"\\u") {
            self.at += 2;
            let low = self.hex()?;
            let code = 0x10000 + ((high - 0xD800) << 10) + (low.wrapping_sub(0xDC00) & 0x3FF);
            return Ok(char::from_u32(code).unwrap_or(char::REPLACEMENT_CHARACTER));
        }
        Ok(char::from_u32(high).unwrap_or(char::REPLACEMENT_CHARACTER))
    }

    fn array(&mut self, depth: usize) -> Result<Json, String> {
        self.at += 1;
        let mut items = Vec::new();
        self.space();
        if self.peek() == Some(b']') {
            self.at += 1;
            return Ok(Json::List(items));
        }
        loop {
            items.push(self.value(depth + 1)?);
            self.space();
            match self.peek() {
                Some(b',') => self.at += 1,
                Some(b']') => {
                    self.at += 1;
                    return Ok(Json::List(items));
                }
                _ => return Err(self.wrong("a list needs a comma or its end")),
            }
        }
    }

    fn object(&mut self, depth: usize) -> Result<Json, String> {
        self.at += 1;
        let mut entries = Vec::new();
        self.space();
        if self.peek() == Some(b'}') {
            self.at += 1;
            return Ok(Json::Object(entries));
        }
        loop {
            self.space();
            if self.peek() != Some(b'"') {
                return Err(self.wrong("a key is missing"));
            }
            let key = self.text()?;
            self.space();
            if self.peek() != Some(b':') {
                return Err(self.wrong("a colon is missing"));
            }
            self.at += 1;
            entries.push((key, self.value(depth + 1)?));
            self.space();
            match self.peek() {
                Some(b',') => self.at += 1,
                Some(b'}') => {
                    self.at += 1;
                    return Ok(Json::Object(entries));
                }
                _ => return Err(self.wrong("an object needs a comma or its end")),
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Json, parse};

    #[test]
    fn objects_lists_texts_and_numbers() {
        let found =
            parse(r#" {"track": "blat", "n": [1, -2.5e2, true, null], "s": "a\"b\\c\né"} "#)
                .unwrap();
        assert_eq!(found.get("track"), Some(&Json::Text("blat".to_owned())));
        assert_eq!(
            found.get("n").and_then(Json::list),
            Some(
                &[
                    Json::Number(1.0),
                    Json::Number(-250.0),
                    Json::Bool(true),
                    Json::Null
                ][..]
            )
        );
        assert_eq!(
            found.get("s").and_then(Json::text).as_deref(),
            Some("a\"b\\c\né")
        );
        assert_eq!(Json::Number(24.0).text().as_deref(), Some("24"));
    }

    #[test]
    fn broken_texts_say_so() {
        for text in [
            "",
            "{",
            "[1,",
            "{\"a\" 1}",
            "tru",
            "\"open",
            "[1] 2",
            "{\"a\":01x}",
        ] {
            assert!(parse(text).is_err(), "{text}");
        }
    }

    #[test]
    fn deep_nesting_stops_without_a_crash() {
        let deep = "[".repeat(10_000);
        assert!(parse(&deep).is_err());
    }

    #[test]
    fn written_values_read_back() {
        let text = |words: &str| super::Json::Text(words.to_owned());
        let place = super::Json::Object(vec![
            ("name".to_owned(), text("chr17")),
            ("start".to_owned(), super::Json::Number(1_001.0)),
        ]);
        assert_eq!(place.write(), "{\"name\": \"chr17\", \"start\": 1001}\n");
        let odd = text("a \"name\"\tC:\\data\n\u{1} é → <b>");
        let list = super::Json::List(vec![
            super::Json::Bool(true),
            super::Json::Null,
            super::Json::Number(-0.25),
            odd,
        ]);
        let long = super::Json::Object(vec![
            ("reference".to_owned(), place),
            ("sequence".to_owned(), text(&"ACGT".repeat(40))),
            (
                "tracks".to_owned(),
                super::Json::List(vec![list.clone(), list]),
            ),
            ("none".to_owned(), super::Json::List(Vec::new())),
        ]);
        let file = long.write();
        assert_eq!(super::parse(&file).unwrap(), long);
        let starts: Vec<&str> = file
            .lines()
            .map(|line| line.split(':').next().unwrap_or_default())
            .collect();
        assert_eq!(starts[..3], ["{", "  \"reference\"", "  \"sequence\""]);
        assert_eq!(super::Json::Number(f64::NAN).write(), "null\n");
    }
}
