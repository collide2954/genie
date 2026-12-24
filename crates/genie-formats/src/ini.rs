use crate::{Error, Reason};

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Document {
    pub sections: Vec<Section>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Section {
    pub name: String,
    pub entries: Vec<(String, String)>,
}

impl Document {
    pub fn sections<'a>(&'a self, name: &str) -> impl Iterator<Item = &'a Section> {
        self.sections
            .iter()
            .filter(move |section| section.name == name)
    }

    pub fn section(&self, name: &str) -> Option<&Section> {
        self.sections(name).next()
    }
}

impl Section {
    pub fn values<'a>(&'a self, key: &str) -> impl Iterator<Item = &'a str> {
        self.entries
            .iter()
            .filter(move |(name, _)| name == key)
            .map(|(_, value)| value.as_str())
    }

    pub fn value(&self, key: &str) -> Option<&str> {
        self.values(key).next()
    }
}

/// What a line has.
enum Line<'a> {
    Nothing,
    Section(&'a str),
    Entry(&'a str, &'a str),
}

/// The parts of a line, or nothing for a line that is not valid.
fn parts(line: &str) -> Option<Line<'_>> {
    let line = line.trim();
    if line.is_empty() || line.starts_with('#') || line.starts_with(';') {
        return Some(Line::Nothing);
    }
    let name = line
        .strip_prefix('[')
        .and_then(|rest| rest.strip_suffix(']'));
    if let Some(name) = name.map(str::trim) {
        return (!name.is_empty()).then_some(Line::Section(name));
    }
    let (key, value) = line.split_once('=')?;
    let key = key.trim();
    (!key.is_empty()).then(|| Line::Entry(key, value.trim()))
}

/// The lines of a text. A text editor can put a byte order mark in front of them.
fn lines(text: &str) -> std::str::Lines<'_> {
    text.strip_prefix('\u{feff}').unwrap_or(text).lines()
}

impl Document {
    fn take(&mut self, line: &str) -> Result<(), Reason> {
        match parts(line).ok_or(Reason::BadLine)? {
            Line::Nothing => {}
            Line::Section(name) => self.sections.push(Section {
                name: name.to_owned(),
                entries: Vec::new(),
            }),
            Line::Entry(key, value) => {
                let section = self.sections.last_mut().ok_or(Reason::NoSection)?;
                section.entries.push((key.to_owned(), value.to_owned()));
            }
        }
        Ok(())
    }
}

pub fn parse(text: &str) -> Result<Document, Error> {
    let mut document = Document::default();
    for (index, line) in lines(text).enumerate() {
        document.take(line).map_err(|reason| Error::Format {
            line: index as u64 + 1,
            reason,
        })?;
    }
    Ok(document)
}

/// The valid lines of a text, and the number of the lines that it leaves out. Without the name of
/// a section, the lines of the section go too, because they do not belong to the section before.
pub fn read(text: &str) -> (Document, usize) {
    let mut document = Document::default();
    let (mut lost, mut nameless) = (0, false);
    for line in lines(text) {
        if line.trim_start().starts_with('[') {
            nameless = parts(line).is_none();
        }
        let is_entry = matches!(parts(line), Some(Line::Entry(..)));
        if (nameless && is_entry) || document.take(line).is_err() {
            lost += 1;
        }
    }
    (document, lost)
}

pub fn write(document: &Document) -> String {
    document
        .sections
        .iter()
        .map(|section| {
            let mut lines = vec![format!("[{}]", section.name)];
            lines.extend(
                section
                    .entries
                    .iter()
                    .map(|(key, value)| format!("{key} = {value}")),
            );
            lines.join("\n") + "\n"
        })
        .collect::<Vec<_>>()
        .join("\n")
}

#[cfg(test)]
mod tests {
    use super::{Document, Section, parse, read, write};
    use crate::{Error, Reason};

    fn failure(text: &str) -> (u64, Reason) {
        match parse(text) {
            Err(Error::Format { line, reason }) => (line, reason),
            other => panic!("expected a format error, got {other:?}"),
        }
    }

    #[test]
    fn parses_sections_and_entries() {
        let document = parse("[recent]\nfile = /data/hg38.2bit\nfile = C:\\ref.fa\n").unwrap();
        let recent = document.section("recent").unwrap();
        assert_eq!(
            recent.values("file").collect::<Vec<_>>(),
            ["/data/hg38.2bit", "C:\\ref.fa"]
        );
    }

    #[test]
    fn keeps_repeated_sections_in_order() {
        let document = parse("[track]\nname = a\n[track]\nname = b\n").unwrap();
        let names: Vec<_> = document
            .sections("track")
            .filter_map(|section| section.value("name"))
            .collect();
        assert_eq!(names, ["a", "b"]);
    }

    #[test]
    fn skips_comments_and_blank_lines() {
        let document = parse("# genie\n\n; note\n[view]\n\nlocus = chr1:1-100\n").unwrap();
        assert_eq!(
            document.section("view").unwrap().value("locus"),
            Some("chr1:1-100")
        );
    }

    #[test]
    fn values_keep_equals_signs_and_inner_spaces() {
        let document = parse("[a]\nkey =  b = c d  \n").unwrap();
        assert_eq!(document.section("a").unwrap().value("key"), Some("b = c d"));
    }

    #[test]
    fn rejects_entries_outside_sections_and_other_lines() {
        assert_eq!(failure("file = x\n"), (1, Reason::NoSection));
        assert_eq!(failure("[a]\njust text\n"), (2, Reason::BadLine));
        assert_eq!(failure("[a]\n = x\n"), (2, Reason::BadLine));
        assert_eq!(failure("[]\n"), (1, Reason::BadLine));
    }

    #[test]
    fn a_byte_order_mark_is_not_a_part_of_the_text() {
        let text = "[a]\nkey = b\n";
        let marked = format!("\u{feff}{text}");
        assert_eq!(parse(&marked).unwrap(), parse(text).unwrap());
        assert_eq!(read(&marked), (parse(text).unwrap(), 0));
    }

    /// A line that is not valid does not stop the others. The entries under a damaged name of a
    /// section do not go to the section before.
    #[test]
    fn reads_the_valid_lines_of_a_damaged_text() {
        let text = "file = lost\n[a]\none = 1\njust text\n# note\n\ntwo = 2\n\
            [b\nkey = lost\n; note\nother = lost\n [c]\nkey = 3\n";
        let (document, lost) = read(text);
        let kept = parse("[a]\none = 1\ntwo = 2\n[c]\nkey = 3\n").unwrap();
        assert_eq!(document, kept);
        assert_eq!(lost, 5);
        assert_eq!(
            read("[a]\none = 1\n"),
            (parse("[a]\none = 1\n").unwrap(), 0)
        );
        assert_eq!(read("not ini"), (Document::default(), 1));
    }

    #[test]
    fn written_documents_parse_back() {
        let document = Document {
            sections: vec![
                Section {
                    name: "recent".to_owned(),
                    entries: vec![("file".to_owned(), "/a b/ref.fa".to_owned())],
                },
                Section {
                    name: "view".to_owned(),
                    entries: vec![("locus".to_owned(), "chr2".to_owned())],
                },
            ],
        };
        let text = write(&document);
        assert_eq!(
            text,
            "[recent]\nfile = /a b/ref.fa\n\n[view]\nlocus = chr2\n"
        );
        assert_eq!(parse(&text).unwrap(), document);
    }
}
