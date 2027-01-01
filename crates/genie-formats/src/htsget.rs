//! Reads and variants from `htsget` servers. This protocol of the GA4GH gives the reads of a region
//! in place of a file. The answer of a server is a ticket, which is a list of addresses. The bytes
//! of the addresses, one after the other, are a small BAM or VCF file.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

use genie_core::Region;

use crate::json::{self, Json};
use crate::url::Url;
use crate::{Error, data_url, http};

/// The largest ticket, and the largest file that a ticket gives.
const TICKET: u64 = 4 << 20;
const MOST: u64 = 64 << 20;
/// The parts of a file that genie asks for at one time.
const THREADS: usize = 4;
/// The kind of the answer that genie asks for. Servers of newer versions answer it too.
const ACCEPT: &str = "application/vnd.ga4gh.htsget.v1.2.0+json";
const HEX: &[u8; 16] = b"0123456789ABCDEF";

/// What a server gives, by the path of its address.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Reads,
    Variants,
}

impl Kind {
    fn format(self) -> &'static str {
        match self {
            Self::Reads => "BAM",
            Self::Variants => "VCF",
        }
    }
}

/// The reads or the variants with an ID on a server, for example
/// `htsget://example.org/reads/NA12878`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Source {
    url: Url,
    kind: Kind,
}

/// A part of the file of a ticket.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Piece {
    /// The address of the part, or the part itself in a data URL.
    url: String,
    headers: Vec<(String, String)>,
    /// Whether the part has the header of the file.
    is_header: bool,
}

fn failed(message: String) -> Error {
    Error::Remote(message)
}

/// A text for the query of an address.
fn escaped(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for byte in text.bytes() {
        if byte.is_ascii_alphanumeric() || b"-._~".contains(&byte) {
            out.push(char::from(byte));
        } else {
            out.push('%');
            out.push(char::from(HEX[usize::from(byte >> 4)]));
            out.push(char::from(HEX[usize::from(byte & 15)]));
        }
    }
    out
}

/// The words for an answer with a fault. Servers describe the fault in JSON.
fn fault(url: &Url, status: u16, body: &[u8]) -> Error {
    let place = url.shown();
    if matches!(status, 401 | 403) {
        return failed(format!(
            "The server of {place} asks for a login. genie cannot log in to an htsget server."
        ));
    }
    let answer = std::str::from_utf8(body)
        .ok()
        .and_then(|text| json::parse(text).ok());
    let words = answer.as_ref().and_then(|answer| {
        let told = answer.get("htsget")?;
        let word = |key: &str| {
            told.get(key)
                .and_then(Json::text)
                .filter(|text| !text.is_empty())
        };
        word("message").or_else(|| word("error"))
    });
    failed(match words {
        Some(words) => format!("The server of {place} says: {words}"),
        None => format!("The server answered {status} for {place}."),
    })
}

/// The parts of the file of a ticket.
fn ticket(text: &str) -> Option<Vec<Piece>> {
    let ticket = json::parse(text).ok()?;
    let urls = ticket.get("htsget")?.get("urls")?.list()?;
    let piece = |entry: &Json| {
        let headers = match entry.get("headers") {
            Some(Json::Object(headers)) => headers
                .iter()
                .filter_map(|(name, value)| Some((name.clone(), value.text()?)))
                .collect(),
            _ => Vec::new(),
        };
        Some(Piece {
            url: entry.get("url")?.text()?,
            headers,
            is_header: entry.get("class").and_then(Json::text).as_deref() == Some("header"),
        })
    };
    urls.iter().map(piece).collect()
}

impl Source {
    /// The reads or the variants of an address. The part of the path before the ID names the kind.
    pub fn of(url: &Url) -> Result<Self, Error> {
        let path = url.target.split('?').next().unwrap_or_default();
        let has = |part: &str| path.split('/').rev().skip(1).any(|own| own == part);
        let kind = if has("reads") {
            Kind::Reads
        } else if has("variants") {
            Kind::Variants
        } else {
            return Err(failed(format!(
                "The address {} has no /reads/ or /variants/ before the ID.",
                url.shown()
            )));
        };
        Ok(Self {
            url: url.clone(),
            kind,
        })
    }

    pub fn kind(&self) -> Kind {
        self.kind
    }

    /// The address with a query.
    fn asks(&self, query: &[(&str, &str)]) -> Url {
        let mut url = self.url.clone();
        let mut mark = if url.target.contains('?') { '&' } else { '?' };
        let format = [("format", self.kind.format())];
        for (key, value) in format.iter().chain(query) {
            url.target.push(mark);
            url.target.push_str(key);
            url.target.push('=');
            url.target.push_str(&escaped(value));
            mark = '&';
        }
        url
    }

    /// The parts of the file that the server gives for a query.
    fn pieces(&self, query: &[(&str, &str)]) -> Result<Vec<Piece>, Error> {
        let url = self.asks(query);
        let headers = [("Accept".to_owned(), ACCEPT.to_owned())];
        let (status, body) = http::ask(&url, &headers, TICKET)?;
        if status != 200 {
            return Err(fault(&self.url, status, &body));
        }
        let found = std::str::from_utf8(&body).ok().and_then(ticket);
        found.ok_or_else(|| {
            failed(format!(
                "The answer of {} is not an htsget ticket.",
                self.url.shown()
            ))
        })
    }

    /// The bytes of a part of a file.
    fn read(&self, piece: &Piece) -> Result<Vec<u8>, Error> {
        if piece.url.starts_with("data:") {
            return data_url::bytes_of(&piece.url, "the ticket").map_err(failed);
        }
        let url = self.url.resolve(&piece.url)?;
        let (status, body) = http::ask(&url, &piece.headers, MOST)?;
        match status {
            200 | 206 => Ok(body),
            _ => Err(fault(&url, status, &body)),
        }
    }

    /// The bytes of parts of a file, one after the other, which can be `most` bytes. Some parts
    /// come at the same time.
    fn file(&self, pieces: &[Piece], most: u64) -> Result<Vec<u8>, Error> {
        let next = AtomicUsize::new(0);
        let work = || {
            let mut own = Vec::new();
            loop {
                let index = next.fetch_add(1, Ordering::Relaxed);
                let Some(piece) = pieces.get(index) else {
                    return own;
                };
                own.push((index, self.read(piece)));
            }
        };
        let work = &work;
        let mut parts: Vec<(usize, Result<Vec<u8>, Error>)> = thread::scope(|scope| {
            let count = pieces.len().min(THREADS);
            let handles: Vec<_> = (0..count).map(|_| scope.spawn(work)).collect();
            let done = handles.into_iter().filter_map(|handle| handle.join().ok());
            done.flatten().collect()
        });
        parts.sort_by_key(|(index, _)| *index);
        if parts.len() != pieces.len() {
            return Err(failed(
                "A thread that read a ticket stopped with a fault.".to_owned(),
            ));
        }
        let mut file = Vec::new();
        for (_, part) in parts {
            file.extend(part?);
            if file.len() as u64 > most {
                return Err(failed(format!(
                    "The part of {} is larger than {} MB. Zoom in.",
                    self.url.shown(),
                    most >> 20
                )));
            }
        }
        Ok(file)
    }

    /// The start of the file with its header.
    pub fn header(&self) -> Result<Vec<u8>, Error> {
        let mut pieces = self.pieces(&[("class", "header")])?;
        // An older server gives all of the file. Its first part has the header.
        if pieces.iter().any(|piece| piece.is_header) {
            pieces.retain(|piece| piece.is_header);
        } else {
            pieces.truncate(1);
        }
        self.file(&pieces, MOST)
    }

    /// A file with the reads or the variants of a region of a contig. It can have more of them.
    pub fn slice(&self, contig: &str, region: Region) -> Result<Vec<u8>, Error> {
        let (start, end) = (region.start().to_string(), region.end().to_string());
        let query = [
            ("referenceName", contig),
            ("start", start.as_str()),
            ("end", end.as_str()),
        ];
        let pieces = self.pieces(&query)?;
        self.file(&pieces, MOST)
    }
}

#[cfg(test)]
mod tests {
    use genie_core::Region;

    use super::{Kind, Piece, Source, escaped, fault, ticket};
    use crate::server::{Server, serve};
    use crate::url::Url;

    fn source(address: &str) -> Source {
        Source::of(&Url::parse(address).unwrap()).unwrap()
    }

    #[test]
    fn addresses_name_the_kind_and_the_region() {
        let reads = source("htsget://example.org/v1/reads/NA12878");
        assert_eq!(reads.kind(), Kind::Reads);
        assert_eq!(
            reads
                .asks(&[("referenceName", "HLA-A*01:01"), ("start", "5")])
                .web(),
            "https://example.org/v1/reads/NA12878?format=BAM&referenceName=HLA-A%2A01%3A01&start=5"
        );
        let variants = source("htsget+http://localhost:3000/variants/a/reads?x=1");
        assert_eq!(variants.kind(), Kind::Variants);
        assert_eq!(
            variants.asks(&[]).web(),
            "http://localhost:3000/variants/a/reads?x=1&format=VCF"
        );
        let wrong = Url::parse("htsget://example.org/NA12878").unwrap();
        assert!(Source::of(&wrong).is_err());
        assert!(Source::of(&Url::parse("htsget://example.org/reads").unwrap()).is_err());
        assert_eq!(escaped("a b/ü~"), "a%20b%2F%C3%BC~");
    }

    #[test]
    fn tickets_have_parts_with_headers() {
        let found = ticket(
            r#"{"htsget": {"format": "BAM", "urls": [
                {"url": "data:;base64,AAAA", "class": "header"},
                {"url": "https://x.org/a", "headers": {"Range": "bytes=0-9", "n": 1}, "class": "body"},
                {"url": "https://x.org/b"}]}}"#,
        );
        let piece = |url: &str, headers: &[(&str, &str)], is_header| Piece {
            url: url.to_owned(),
            headers: headers
                .iter()
                .map(|(name, value)| ((*name).to_owned(), (*value).to_owned()))
                .collect(),
            is_header,
        };
        let wanted = [
            piece("data:;base64,AAAA", &[], true),
            piece(
                "https://x.org/a",
                &[("Range", "bytes=0-9"), ("n", "1")],
                false,
            ),
            piece("https://x.org/b", &[], false),
        ];
        assert_eq!(found.unwrap(), wanted);
        for wrong in ["", "{}", r#"{"htsget": {"urls": [{"class": "body"}]}}"#] {
            assert_eq!(ticket(wrong), None, "{wrong}");
        }
    }

    #[test]
    fn faults_have_the_words_of_the_server() {
        let url = Url::parse("htsget://example.org/reads/x").unwrap();
        let body = br#"{"htsget": {"error": "NotFound", "message": "No such ID"}}"#;
        assert_eq!(
            fault(&url, 404, body).to_string(),
            "The server of htsget://example.org/reads/x says: No such ID"
        );
        let short = br#"{"htsget": {"error": "InvalidRange"}}"#;
        assert!(
            fault(&url, 400, short)
                .to_string()
                .ends_with("says: InvalidRange")
        );
        assert!(
            fault(&url, 500, b"oops")
                .to_string()
                .contains("answered 500")
        );
        for status in [401, 403] {
            assert!(
                fault(&url, status, body)
                    .to_string()
                    .contains("asks for a login")
            );
        }
    }

    /// A server with a file in three parts, of which the first is in the ticket.
    fn parts(more: &str) -> Server {
        let data: Vec<u8> = (0..100).collect();
        let ticket = format!(
            r#"{{"htsget": {{"urls": [
                {{"url": "data:;base64,/////w==", "class": "header"}},
                {{"url": "/a.bin", "headers": {{"Range": "bytes=10-19"}}, "class": "body"}},
                {{"url": "/redirect/a.bin", "headers": {{"Range": "bytes=50-54"}}, "class": "body"}}{more}]}}}}"#
        );
        serve(vec![
            ("/reads/one".to_owned(), ticket.into_bytes()),
            ("/reads/other".to_owned(), b"{}".to_vec()),
            ("/a.bin".to_owned(), data),
        ])
    }

    #[test]
    fn the_parts_of_a_ticket_make_a_file() {
        let server = parts("");
        let address = |path: &str| server.url(path).replace("http://", "htsget+http://");
        let one = source(&address("/reads/one"));
        assert_eq!(one.header().unwrap(), [255; 4]);
        let mut file = vec![255; 4];
        file.extend(10..20);
        file.extend(50..55);
        assert_eq!(one.slice("chr1", Region::between(0, 9)).unwrap(), file);
        let pieces = one.pieces(&[]).unwrap();
        assert_eq!(one.file(&pieces, 19).unwrap(), file);
        let error = one.file(&pieces, 18).unwrap_err().to_string();
        assert!(error.contains("is larger than"), "{error}");
        let error = source(&address("/reads/other")).header().unwrap_err();
        assert!(
            error.to_string().ends_with("is not an htsget ticket."),
            "{error}"
        );
        assert!(source(&address("/reads/none")).header().is_err());
        let broken = parts(r#", {"url": "/gone.bin"}"#);
        let address = broken
            .url("/reads/one")
            .replace("http://", "htsget+http://");
        let broken = source(&address);
        assert!(
            broken.header().is_ok(),
            "the header does not need the lost part"
        );
        assert!(broken.slice("chr1", Region::between(0, 9)).is_err());
    }
}
