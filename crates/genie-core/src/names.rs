use crate::Region;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Named {
    pub name: String,
    pub contig: usize,
    pub span: Region,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Names {
    entries: Vec<(String, Named)>,
}

impl Names {
    pub fn new(entries: impl IntoIterator<Item = Named>) -> Self {
        let mut entries: Vec<(String, Named)> = entries
            .into_iter()
            .map(|named| (named.name.to_lowercase(), named))
            .collect();
        entries.sort_by(|(a, x), (b, y)| {
            a.cmp(b)
                .then(x.contig.cmp(&y.contig))
                .then(x.span.start().cmp(&y.span.start()))
        });
        entries.dedup_by(|(key, next), (kept_key, kept)| {
            let same = key == kept_key
                && next.contig == kept.contig
                && next.span.start() <= kept.span.end();
            if same {
                kept.span = kept.span.hull(next.span);
            }
            same
        });
        Self { entries }
    }

    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    pub fn search(&self, prefix: &str, limit: usize) -> impl Iterator<Item = &Named> {
        let key = prefix.trim().to_lowercase();
        let start = if key.is_empty() {
            self.entries.len()
        } else {
            self.first(&key)
        };
        self.entries[start..]
            .iter()
            .take_while(move |(name, _)| name.starts_with(key.as_str()))
            .take(limit)
            .map(|(_, named)| named)
    }

    /// The entry with a name, else the first version of an ID without its version. `NM_000546`
    /// finds `NM_000546.6`.
    pub fn find(&self, name: &str) -> Option<&Named> {
        let mut key = name.trim().to_lowercase();
        let exact = self.entries.get(self.first(&key));
        if let Some((_, named)) = exact.filter(|(entry, _)| *entry == key) {
            return Some(named);
        }
        key.push('.');
        self.entries[self.first(&key)..]
            .iter()
            .map_while(|(entry, named)| Some((entry.strip_prefix(key.as_str())?, named)))
            .find(|(version, _)| version.bytes().all(|byte| byte.is_ascii_digit()))
            .map(|(_, named)| named)
    }

    fn first(&self, key: &str) -> usize {
        self.entries
            .partition_point(|(name, _)| name.as_str() < key)
    }
}

#[cfg(test)]
mod tests {
    use super::{Named, Names};
    use crate::Region;

    fn named(name: &str, contig: usize, start: u64, end: u64) -> Named {
        Named {
            name: name.to_owned(),
            contig,
            span: Region::new(start, end).unwrap(),
        }
    }

    fn found<'a>(hits: impl Iterator<Item = &'a Named>) -> Vec<&'a str> {
        hits.map(|named| named.name.as_str()).collect()
    }

    fn names() -> Names {
        Names::new([
            named("TP53", 0, 5, 10),
            named("BRCA2", 1, 50, 60),
            named("BRCA1", 0, 100, 200),
        ])
    }

    #[test]
    fn searches_by_prefix_without_case() {
        let names = names();
        assert_eq!(found(names.search("brc", 8)), ["BRCA1", "BRCA2"]);
        assert_eq!(found(names.search(" Tp", 8)), ["TP53"]);
        assert_eq!(found(names.search("", 8)), [] as [&str; 0]);
        assert_eq!(found(names.search("brc", 1)), ["BRCA1"]);
    }

    #[test]
    fn finds_exact_names() {
        let names = names();
        assert_eq!(names.find("tp53"), Some(&named("TP53", 0, 5, 10)));
        assert_eq!(names.find("TP5"), None);
    }

    /// An ID without a version finds the first of its versions, and an ID with a version finds
    /// only that one.
    #[test]
    fn finds_ids_without_their_version() {
        let names = Names::new([
            named("NM_1.2", 0, 5, 10),
            named("NM_1.10", 0, 20, 30),
            named("NM_12.1", 1, 5, 10),
            named("NM_1.x", 1, 50, 60),
            named("HLA-A", 2, 5, 10),
            named("HLA-A.b", 2, 50, 60),
            named("NM_3.b", 2, 70, 80),
        ]);
        let find = |name: &str| names.find(name).map(|named| named.name.as_str());
        assert_eq!(find("nm_1"), Some("NM_1.10"));
        assert_eq!(find("NM_1.2"), Some("NM_1.2"));
        assert_eq!(find("NM_12"), Some("NM_12.1"));
        assert_eq!(find("HLA-A"), Some("HLA-A"));
        for name in ["NM_1.3", "NM_1.", "NM_", "NM_3", "NM_2", ""] {
            assert_eq!(find(name), None, "{name}");
        }
    }

    #[test]
    fn merges_overlapping_copies_of_a_name() {
        let names = Names::new([
            named("BRCA1", 0, 100, 200),
            named("BRCA1", 0, 1_000, 1_100),
            named("BRCA1", 0, 150, 300),
        ]);
        let spans: Vec<Region> = names.search("brca1", 8).map(|named| named.span).collect();
        assert_eq!(
            spans,
            [
                Region::new(100, 300).unwrap(),
                Region::new(1_000, 1_100).unwrap()
            ]
        );
        assert_eq!(names.len(), 2);
    }

    #[test]
    fn a_list_without_names_is_empty() {
        let none = Names::new([]);
        assert_eq!((none.len(), none.is_empty()), (0, true));
        assert_eq!((names().len(), names().is_empty()), (3, false));
    }
}
