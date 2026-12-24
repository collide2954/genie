//! Addresses of files on web servers and in the public buckets of cloud stores. A page of the web
//! viewer can also give an address relative to its own.

use std::fmt;

use crate::Error;

const AMAZON: &str = "s3.amazonaws.com";
const GOOGLE: &str = "storage.googleapis.com";
const HEX: &[u8; 16] = b"0123456789ABCDEF";
/// The start of the address of an `htsget` server, and of one without encryption.
const HTSGET: &str = "htsget://";
const PLAIN_HTSGET: &str = "htsget+http://";
/// The names of query parts whose values are secret, in lower case.
const SECRETS: [&str; 13] = [
    "apikey",
    "api_key",
    "key",
    "token",
    "access_token",
    "sig",
    "signature",
    "x-amz-signature",
    "x-amz-credential",
    "x-amz-security-token",
    "x-goog-signature",
    "x-goog-credential",
    "awsaccesskeyid",
];

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Url {
    pub(crate) secure: bool,
    pub(crate) host: String,
    pub(crate) port: u16,
    pub(crate) target: String,
    pub(crate) cloud: Option<Cloud>,
    /// True for the address of a server that answers by the `htsget` protocol.
    pub(crate) htsget: bool,
}

/// A cloud store whose public buckets genie reads through HTTPS.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum Cloud {
    Amazon,
    Google,
}

impl Cloud {
    fn prefix(self) -> &'static str {
        match self {
            Self::Amazon => "s3://",
            Self::Google => "gs://",
        }
    }
}

#[derive(Debug, Clone, Copy)]
enum Scheme {
    Web { secure: bool },
    Htsget { secure: bool },
    Cloud(Cloud),
}

impl Url {
    pub fn is_url(text: &str) -> bool {
        scheme(text.trim()).is_some()
    }

    pub fn parse(text: &str) -> Result<Self, Error> {
        let text = text.trim();
        let (scheme, rest) = scheme(text).ok_or_else(|| {
            remote(format!(
                "The address {text} does not start with https://, http://, s3://, gs:// or htsget://."
            ))
        })?;
        let (secure, htsget) = match scheme {
            Scheme::Web { secure } => (secure, false),
            Scheme::Htsget { secure } => (secure, true),
            Scheme::Cloud(cloud) => return Self::in_bucket(cloud, rest, text),
        };
        let (authority, target) = match rest.find(['/', '?']) {
            Some(at) if rest[at..].starts_with('?') => (&rest[..at], format!("/{}", &rest[at..])),
            Some(at) => (&rest[..at], rest[at..].to_owned()),
            None => (rest, "/".to_owned()),
        };
        if authority.contains('@') {
            return Err(remote(format!(
                "genie does not send user names or passwords in addresses: {text}."
            )));
        }
        let (host, port) = match authority.rsplit_once(':') {
            Some((host, port)) if !port.contains(']') => {
                let port = port
                    .parse()
                    .map_err(|_| remote(format!("The port in {text} is not a number.")))?;
                (host, Some(port))
            }
            _ => (authority, None),
        };
        if host.is_empty() {
            return Err(remote(format!("The address {text} has no server name.")));
        }
        Ok(Self {
            secure,
            host: host.to_ascii_lowercase(),
            port: port.unwrap_or(if secure { 443 } else { 80 }),
            target,
            cloud: None,
            htsget,
        })
    }

    /// The HTTPS address of an object in a public bucket. A bucket name that cannot be a part
    /// of a server name goes into the path.
    fn in_bucket(cloud: Cloud, rest: &str, text: &str) -> Result<Self, Error> {
        let (bucket, key) = rest.split_once('/').unwrap_or((rest, ""));
        let named = !bucket.is_empty()
            && bucket
                .bytes()
                .all(|byte| byte.is_ascii_alphanumeric() || b"._-".contains(&byte));
        if !named {
            return Err(remote(format!("The bucket name in {text} is not valid.")));
        }
        let key = escape(key);
        let label = bucket
            .bytes()
            .all(|byte| byte.is_ascii_lowercase() || byte.is_ascii_digit() || byte == b'-');
        let (host, target) = match cloud {
            Cloud::Amazon if label => (format!("{bucket}.{AMAZON}"), format!("/{key}")),
            Cloud::Amazon => (AMAZON.to_owned(), format!("/{bucket}/{key}")),
            Cloud::Google => (GOOGLE.to_owned(), format!("/{bucket}/{key}")),
        };
        Ok(Self {
            secure: true,
            host,
            port: 443,
            target,
            cloud: Some(cloud),
            htsget: false,
        })
    }

    pub fn host(&self) -> &str {
        &self.host
    }

    /// Where the file is, which is the bucket of a cloud address or else the server.
    pub fn place(&self) -> String {
        match self.bucket() {
            Some((cloud, bucket, _)) => format!("{}{bucket}", cloud.prefix()),
            None => self.host.clone(),
        }
    }

    /// True for an address such as `htsget://example.org/reads/NA12878`.
    pub fn is_htsget(&self) -> bool {
        self.htsget
    }

    /// The cloud, the bucket and the key of an address in a cloud bucket.
    fn bucket(&self) -> Option<(Cloud, &str, &str)> {
        let cloud = self.cloud?;
        let path = self.target.strip_prefix('/').unwrap_or(&self.target);
        let named = self
            .host
            .strip_suffix(AMAZON)
            .and_then(|host| host.strip_suffix('.'));
        let (bucket, key) = named.map_or_else(
            || path.split_once('/').unwrap_or((path, "")),
            |bucket| (bucket, path),
        );
        Some((cloud, bucket, key))
    }

    pub fn name(&self) -> String {
        file_name(&self.target).unwrap_or_else(|| self.host.clone())
    }

    #[must_use]
    pub fn with_suffix(&self, suffix: &str) -> Self {
        Self {
            target: with_suffix(&self.target, suffix),
            ..self.clone()
        }
    }

    #[must_use]
    pub fn with_extension(&self, extension: &str) -> Self {
        Self {
            target: with_extension(&self.target, extension),
            ..self.clone()
        }
    }

    /// The address of a location given relative to this one, as in a hub or a redirect.
    pub fn join(&self, location: &str) -> Result<Self, Error> {
        self.resolve(location)
    }

    pub(crate) fn resolve(&self, location: &str) -> Result<Self, Error> {
        if Self::is_url(location) {
            return Self::parse(location);
        }
        if location.starts_with("//") {
            let scheme = if self.secure { "https:" } else { "http:" };
            return Self::parse(&format!("{scheme}{location}"));
        }
        let target = if location.starts_with('/') {
            location.to_owned()
        } else {
            let path = self.target.split('?').next().unwrap_or("/");
            format!("{}{location}", &path[..=path.rfind('/').unwrap_or(0)])
        };
        Ok(Self {
            target: without_dots(&target),
            ..self.clone()
        })
    }

    pub(crate) fn authority(&self) -> String {
        if self.port == if self.secure { 443 } else { 80 } {
            self.host.clone()
        } else {
            format!("{}:{}", self.host, self.port)
        }
    }

    /// The address that a browser asks for. The address of an object in a public bucket is the
    /// address of the server of the bucket.
    pub fn web(&self) -> String {
        let scheme = if self.secure { "https" } else { "http" };
        format!("{scheme}://{}{}", self.authority(), self.target)
    }

    /// The address for messages and logs. The values of keys, tokens and signatures in its
    /// query show as `hidden`.
    pub fn shown(&self) -> String {
        let full = self.to_string();
        let Some((head, query)) = full.split_once('?') else {
            return full;
        };
        let parts: Vec<String> = query
            .split('&')
            .map(|part| match part.split_once('=') {
                Some((name, _))
                    if SECRETS
                        .iter()
                        .any(|secret| name.eq_ignore_ascii_case(secret)) =>
                {
                    format!("{name}=hidden")
                }
                _ => part.to_owned(),
            })
            .collect();
        format!("{head}?{}", parts.join("&"))
    }
}

impl fmt::Display for Url {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if let Some((cloud, bucket, key)) = self.bucket() {
            return write!(f, "{}{bucket}/{}", cloud.prefix(), decode(key, |_| true));
        }
        if self.htsget {
            let scheme = if self.secure { HTSGET } else { PLAIN_HTSGET };
            return write!(f, "{scheme}{}{}", self.authority(), self.target);
        }
        f.write_str(&self.web())
    }
}

/// The address of a file as the browser of a page asks for it. An address without a scheme is
/// relative to the page, and it stays as it is.
pub fn of_page(address: &str) -> Result<String, Error> {
    let address = address.trim();
    if address.is_empty() {
        return Err(remote("The address of the file is empty.".to_owned()));
    }
    let head = address.split(['/', '?', '#']).next().unwrap_or_default();
    if head.contains(':') {
        return Url::parse(address).map(|url| url.web());
    }
    Ok(address.to_owned())
}

/// The server of an address, with its port if it has one. Nothing for an address that is
/// relative to a page.
pub fn host(address: &str) -> Option<&str> {
    let rest = address.strip_prefix("//").or_else(|| {
        let (scheme, rest) = address.split_once("://")?;
        (!scheme.contains(['/', '?', '#'])).then_some(rest)
    })?;
    rest.split(['/', '?', '#'])
        .next()
        .filter(|host| !host.is_empty())
}

/// The path of a file in the folder of a page, from its relative address. Nothing for an address
/// that starts at a server or at its root.
pub fn relative(address: &str) -> Option<String> {
    let (path, _) = parts(address);
    (host(address).is_none() && !path.starts_with('/')).then(|| unescape(path))
}

/// The path of an address, and its query with the question mark.
fn parts(address: &str) -> (&str, &str) {
    address.split_at(address.find('?').unwrap_or(address.len()))
}

/// The name of the file of an address. Nothing when the path ends with a folder.
pub fn file_name(address: &str) -> Option<String> {
    let (path, _) = parts(address);
    let name = path.rsplit('/').next().unwrap_or_default();
    (!name.is_empty()).then(|| unescape(name))
}

/// An address with a suffix after its path, as the address of the index of a file.
pub fn with_suffix(address: &str, suffix: &str) -> String {
    let (path, query) = parts(address);
    format!("{path}{suffix}{query}")
}

/// An address with another extension of its file.
pub fn with_extension(address: &str, extension: &str) -> String {
    let (path, query) = parts(address);
    let folder = path.rfind('/').unwrap_or(0);
    let stem = path[folder..]
        .rfind('.')
        .map_or(path.len(), |dot| folder + dot);
    format!("{}.{extension}{query}", &path[..stem])
}

/// A part of a path with its %XX escapes decoded, except the escapes of characters that a file
/// name cannot hold. A part that does not decode to UTF-8 stays as it is.
fn unescape(part: &str) -> String {
    decode(part, |value| {
        value >= 0x80 || (value >= 0x20 && !b"<>:\"/\\|?*\x7f".contains(&value))
    })
}

/// The key of a cloud object as a path, with %XX escapes for all bytes except letters, digits,
/// `-_.~` and `/`.
fn escape(key: &str) -> String {
    let mut found = String::with_capacity(key.len());
    for byte in key.bytes() {
        if byte.is_ascii_alphanumeric() || b"-_.~/".contains(&byte) {
            found.push(char::from(byte));
        } else {
            found.push('%');
            found.push(char::from(HEX[usize::from(byte >> 4)]));
            found.push(char::from(HEX[usize::from(byte & 15)]));
        }
    }
    found
}

/// A part of a path with the %XX escapes decoded that `keep` accepts. A part that does not
/// decode to UTF-8 stays as it is.
fn decode(part: &str, keep: impl Fn(u8) -> bool) -> String {
    let bytes = part.as_bytes();
    let mut found = Vec::with_capacity(bytes.len());
    let mut index = 0;
    while index < bytes.len() {
        let value = bytes
            .get(index + 1..index + 3)
            .filter(|hex| bytes[index] == b'%' && hex.iter().all(u8::is_ascii_hexdigit))
            .and_then(|hex| u8::from_str_radix(std::str::from_utf8(hex).ok()?, 16).ok())
            .filter(|value| keep(*value));
        if let Some(value) = value {
            found.push(value);
            index += 3;
        } else {
            found.push(bytes[index]);
            index += 1;
        }
    }
    String::from_utf8(found).unwrap_or_else(|_| part.to_owned())
}

/// A path without its "." and ".." parts (RFC 3986), keeping any query.
fn without_dots(target: &str) -> String {
    let (path, query) = match target.split_once('?') {
        Some((path, query)) => (path, Some(query)),
        None => (target, None),
    };
    let mut parts: Vec<&str> = Vec::new();
    let pieces: Vec<&str> = path.split('/').collect();
    for (index, piece) in pieces.iter().enumerate() {
        let last = index + 1 == pieces.len();
        match *piece {
            "." => {
                if last {
                    parts.push("");
                }
            }
            ".." => {
                if parts.len() > 1 {
                    parts.pop();
                }
                if last {
                    parts.push("");
                }
            }
            piece => parts.push(piece),
        }
    }
    let path = parts.join("/");
    let path = if path.starts_with('/') {
        path
    } else {
        format!("/{path}")
    };
    match query {
        Some(query) => format!("{path}?{query}"),
        None => path,
    }
}

fn scheme(text: &str) -> Option<(Scheme, &str)> {
    [
        ("https://", Scheme::Web { secure: true }),
        ("http://", Scheme::Web { secure: false }),
        (HTSGET, Scheme::Htsget { secure: true }),
        (PLAIN_HTSGET, Scheme::Htsget { secure: false }),
        ("s3://", Scheme::Cloud(Cloud::Amazon)),
        ("gs://", Scheme::Cloud(Cloud::Google)),
    ]
    .into_iter()
    .find_map(|(prefix, scheme)| {
        text.get(..prefix.len())
            .filter(|start| start.eq_ignore_ascii_case(prefix))
            .map(|_| (scheme, &text[prefix.len()..]))
    })
}

fn remote(message: String) -> Error {
    Error::Remote(message)
}

#[cfg(test)]
mod tests {
    use super::{Url, file_name, host, of_page, relative, with_extension, with_suffix};

    #[test]
    fn urls_keep_their_parts() {
        let url = Url::parse("https://Example.org/data/a.bam?token=x").unwrap();
        assert_eq!(url.to_string(), "https://example.org/data/a.bam?token=x");
        assert_eq!(url.name(), "a.bam");
        assert_eq!(
            url.with_suffix(".bai").to_string(),
            "https://example.org/data/a.bam.bai?token=x"
        );
        let plain = Url::parse("http://localhost:8080").unwrap();
        assert_eq!(plain.to_string(), "http://localhost:8080/");
        let default = Url::parse("https://example.org:443/x").unwrap();
        assert_eq!(default.to_string(), "https://example.org/x");
        for (text, whole) in [
            ("https://example.org?x=1", "https://example.org/?x=1"),
            ("http://[::1]/x", "http://[::1]/x"),
            ("http://[::1]:8080/x", "http://[::1]:8080/x"),
        ] {
            assert_eq!(Url::parse(text).unwrap().to_string(), whole);
        }
        assert!(Url::parse("ftp://example.org/x").is_err());
        assert!(Url::parse("https://user:secret@example.org/x").is_err());
        assert!(Url::parse("https:///x").is_err());
        assert!(Url::is_url("HTTPS://a/b"));
        assert!(!Url::is_url("/data/a.bam"));
        assert_eq!(
            url.with_extension("bai").to_string(),
            "https://example.org/data/a.bai?token=x"
        );
        let bare = Url::parse("https://example.org/data/reads").unwrap();
        assert_eq!(
            bare.with_extension("bai").to_string(),
            "https://example.org/data/reads.bai"
        );
        // A file can be in no folder, and a folder can have a dot in its name.
        for (file, index) in [("/reads", "/reads.bai"), ("/v1.2/reads", "/v1.2/reads.bai")] {
            let url = Url::parse(&format!("https://example.org{file}")).unwrap();
            let index = format!("https://example.org{index}");
            assert_eq!(url.with_extension("bai").to_string(), index);
        }
    }

    #[test]
    fn addresses_of_htsget_servers_are_known() {
        let is_htsget = |text: &str| Url::parse(text).unwrap().is_htsget();
        assert!(is_htsget("htsget://example.org/reads/NA12878"));
        assert!(is_htsget("htsget+http://localhost:3000/reads/NA12878"));
        assert!(!is_htsget("https://example.org/reads/NA12878"));
    }

    #[test]
    fn names_decode_the_escapes_that_file_names_can_hold() {
        let name = |text: &str| Url::parse(text).unwrap().name();
        assert_eq!(
            name("https://example.org/GSE1_primary%2Breplicate_loops.txt.gz?x=%2B"),
            "GSE1_primary+replicate_loops.txt.gz"
        );
        assert_eq!(name("https://example.org/my%20reads.bam"), "my reads.bam");
        assert_eq!(name("https://example.org/caf%C3%A9.bed"), "café.bed");
        assert_eq!(name("https://example.org/100%25.bed"), "100%.bed");
        assert_eq!(
            name("https://example.org/a%2Fb%3Ac%00.bed"),
            "a%2Fb%3Ac%00.bed"
        );
        assert_eq!(
            name("https://example.org/bad%zz%+1%A.bed"),
            "bad%zz%+1%A.bed"
        );
        assert_eq!(name("https://example.org/half%C3.bed"), "half%C3.bed");
    }

    #[test]
    fn cloud_addresses_read_public_buckets_over_https() {
        let amazon = Url::parse(" s3://1000genomes/phase3/data/HG00096/HG00096.bam ").unwrap();
        assert_eq!(
            (amazon.secure, amazon.host(), amazon.port),
            (true, "1000genomes.s3.amazonaws.com", 443)
        );
        assert_eq!(amazon.target, "/phase3/data/HG00096/HG00096.bam");
        assert_eq!(
            amazon.to_string(),
            "s3://1000genomes/phase3/data/HG00096/HG00096.bam"
        );
        assert_eq!(amazon.place(), "s3://1000genomes");
        assert_eq!(amazon.name(), "HG00096.bam");
        assert_eq!(
            amazon.with_suffix(".bai").to_string(),
            "s3://1000genomes/phase3/data/HG00096/HG00096.bam.bai"
        );
        let google = Url::parse("GS://gcp-public-data--gnomad/release/4.1/a.vcf.bgz").unwrap();
        assert_eq!(google.host(), "storage.googleapis.com");
        assert_eq!(
            google.target,
            "/gcp-public-data--gnomad/release/4.1/a.vcf.bgz"
        );
        assert_eq!(
            google.to_string(),
            "gs://gcp-public-data--gnomad/release/4.1/a.vcf.bgz"
        );
        assert_eq!(google.place(), "gs://gcp-public-data--gnomad");
        assert_eq!(
            google.with_extension("tbi").to_string(),
            "gs://gcp-public-data--gnomad/release/4.1/a.vcf.tbi"
        );
        let dotted = Url::parse("s3://My.Data/runs/x y+z%.bed").unwrap();
        assert_eq!(dotted.host(), "s3.amazonaws.com");
        assert_eq!(dotted.target, "/My.Data/runs/x%20y%2Bz%25.bed");
        assert_eq!(dotted.to_string(), "s3://My.Data/runs/x y+z%.bed");
        assert_eq!(dotted.place(), "s3://My.Data");
        assert_eq!(dotted.name(), "x y+z%.bed");
        assert_eq!(Url::parse(&dotted.to_string()).unwrap(), dotted);
        let hub = Url::parse("gs://bucket/hubs/mine/hub.txt").unwrap();
        assert_eq!(
            hub.join("../data/a.bb").unwrap().to_string(),
            "gs://bucket/hubs/data/a.bb"
        );
        assert!(Url::is_url("S3://a/b"));
        let web = Url::parse("https://example.org/a.bam").unwrap();
        assert_eq!(web.place(), "example.org");
        for wrong in [
            "s3://",
            "s3:///key",
            "gs://a b/c",
            "s3://user@bucket/c",
            "gs://bucket:80/c",
        ] {
            assert!(Url::parse(wrong).is_err(), "{wrong}");
        }
    }

    /// A page of the web viewer gives an address of its own site, or a whole address. The browser
    /// has no words for the buckets of cloud stores, so it gets the address of their server.
    #[test]
    fn pages_give_relative_and_whole_addresses() {
        for (address, web) in [
            (" reads/hg002.bam ", "reads/hg002.bam"),
            ("../a.bam?x=1:2", "../a.bam?x=1:2"),
            ("/a:b/c.bam", "/a:b/c.bam"),
            ("//cdn.org/a.bam", "//cdn.org/a.bam"),
            ("https://example.org:443/a.bam", "https://example.org/a.bam"),
            ("http://localhost:80/a.bam", "http://localhost/a.bam"),
            (
                "s3://bucket/a b.bam",
                "https://bucket.s3.amazonaws.com/a%20b.bam",
            ),
            (
                "gs://bucket/a.bam",
                "https://storage.googleapis.com/bucket/a.bam",
            ),
        ] {
            assert_eq!(of_page(address).unwrap(), web);
        }
        for wrong in ["", " ", "ftp://example.org/a.bam", "C:\\a.bam", "data:,a"] {
            assert!(of_page(wrong).is_err(), "{wrong}");
        }
    }

    #[test]
    fn relative_addresses_name_a_file_in_a_folder() {
        for (address, path) in [
            ("a.bam", Some("a.bam")),
            ("../x/my%20reads.bam?v=2", Some("../x/my reads.bam")),
            ("/data/a.bam", None),
            ("//cdn.org/a.bam", None),
            ("https://example.org/a.bam", None),
        ] {
            assert_eq!(relative(address).as_deref(), path);
        }
    }

    #[test]
    fn whole_addresses_name_their_server() {
        for (address, server) in [
            ("https://example.org/a.bam", Some("example.org")),
            ("http://localhost:8080?x=//y", Some("localhost:8080")),
            ("//cdn.org/a.bam", Some("cdn.org")),
            ("reads/a.bam", None),
            ("proxy?url=https://example.org/a.bam", None),
            ("https:///a.bam", None),
        ] {
            assert_eq!(host(address), server);
        }
    }

    #[test]
    fn addresses_name_their_file_and_the_files_beside_it() {
        assert_eq!(file_name("a/b%20c.bam?x=/y").unwrap(), "b c.bam");
        assert_eq!(file_name("a.bam").unwrap(), "a.bam");
        assert_eq!(file_name("a/?x"), None);
        assert_eq!(with_suffix("a.bam?x=1", ".bai"), "a.bam.bai?x=1");
        assert_eq!(with_extension("../v1.2/a.bam", "bai"), "../v1.2/a.bai");
        assert_eq!(
            with_extension("v1.2/reads?a.b", "bai"),
            "v1.2/reads.bai?a.b"
        );
    }

    #[test]
    fn relative_addresses_join_the_folder_of_the_file() {
        let hub = Url::parse("https://example.org/hubs/mine/hub.txt?x=1").unwrap();
        let join = |location: &str| hub.join(location).unwrap().to_string();
        assert_eq!(
            join("genomes.txt"),
            "https://example.org/hubs/mine/genomes.txt"
        );
        assert_eq!(
            join("hg38/trackDb.txt"),
            "https://example.org/hubs/mine/hg38/trackDb.txt"
        );
        assert_eq!(join("../data/a.bb"), "https://example.org/hubs/data/a.bb");
        assert_eq!(join("./a/../b.bw"), "https://example.org/hubs/mine/b.bw");
        assert_eq!(join("/top.bb"), "https://example.org/top.bb");
        assert_eq!(join("//cdn.org/c.bb"), "https://cdn.org/c.bb");
        assert_eq!(join("http://other.org/d.bb"), "http://other.org/d.bb");
        assert_eq!(join("../../../../e.bb"), "https://example.org/e.bb");
        assert_eq!(join("/..//e.bb"), "https://example.org//e.bb");
        assert_eq!(join("a/.."), "https://example.org/hubs/mine/");
        assert_eq!(join("a/."), "https://example.org/hubs/mine/a/");
    }
}
