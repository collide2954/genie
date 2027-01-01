use std::collections::HashMap;
use std::io::{self, BufRead, BufReader, Read, Write};
use std::net::{TcpStream, ToSocketAddrs};
use std::sync::{Arc, Condvar, Mutex, MutexGuard, OnceLock, PoisonError};
use std::time::Duration;

use rustls::pki_types::ServerName;
use rustls::{ClientConfig, ClientConnection, StreamOwned};
use rustls_platform_verifier::BuilderVerifierExt;

use crate::Error;
pub use crate::url::Url;

const CONNECT: Duration = Duration::from_secs(10);
const WAIT: Duration = Duration::from_secs(30);
const REDIRECTS: usize = 5;
/// The most requests that genie has in work with one server at one time, until somebody sets
/// another number.
pub const AT_ONCE: usize = 4;
/// The most times that genie asks a busy server for the same thing.
const TRIES: u32 = 3;
/// The longest wait that genie takes when a busy server asks it to wait.
const LONGEST_WAIT: Duration = Duration::from_secs(30);
const WHOLE: usize = 4 << 20;
/// The most bytes of a line in the head of an answer, and the most lines of the head.
const LINE: u64 = 64 << 10;
const LINES: usize = 1_000;
const PART: u64 = 4 << 20;
const AGENT: &str = concat!("genie/", env!("CARGO_PKG_VERSION"));

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Fetched {
    pub bytes: Vec<u8>,
    pub size: u64,
}

pub fn get(url: &Url) -> Result<Vec<u8>, Error> {
    let mut bytes = Vec::new();
    download(
        url,
        0,
        |part| {
            bytes.extend_from_slice(part);
            Ok(())
        },
        |_, _| {},
    )?;
    Ok(bytes)
}

pub fn download(
    url: &Url,
    from: u64,
    write: impl FnMut(&[u8]) -> io::Result<()>,
    progress: impl FnMut(u64, u64),
) -> Result<u64, Error> {
    download_in(url, from, PART, write, progress)
}

fn download_in(
    url: &Url,
    from: u64,
    part: u64,
    mut write: impl FnMut(&[u8]) -> io::Result<()>,
    mut progress: impl FnMut(u64, u64),
) -> Result<u64, Error> {
    let mut at = from;
    loop {
        let fetched = fetch(url, at, at + part)?;
        if at >= fetched.size {
            return Ok(fetched.size);
        }
        if fetched.bytes.is_empty() {
            return Err(remote(format!(
                "The server sent no data for {}.",
                url.shown()
            )));
        }
        write(&fetched.bytes)?;
        at += fetched.bytes.len() as u64;
        progress(at, fetched.size);
        if at >= fetched.size {
            return Ok(fetched.size);
        }
    }
}

pub fn fetch(url: &Url, start: u64, end: u64) -> Result<Fetched, Error> {
    #[cfg(feature = "net-budget")]
    if let Some(stored) = crate::budget::budget().stored(url, start, end) {
        return Ok(stored);
    }
    let fetched = fetch_live(url, start, end)?;
    #[cfg(feature = "net-budget")]
    crate::budget::budget().store(url, start, &fetched);
    Ok(fetched)
}

fn fetch_live(url: &Url, start: u64, end: u64) -> Result<Fetched, Error> {
    let last = end.max(start + 1) - 1;
    let mut current = url.clone();
    let (mut redirects, mut tries) = (0, 1);
    loop {
        let answer = {
            let _turn = gate().turn(origin(&current));
            exchange(&current, Request::Part { start, last })?
        };
        match answer.status {
            206 => {
                let wanted = usize::try_from(end - start).unwrap_or(usize::MAX);
                let (size, sizeless) = (answer.size(), answer.sizeless());
                let mut bytes = answer.body;
                let size = match size {
                    Some(size) => size,
                    // A server that does not know the size of the whole, as the GitHub API,
                    // ends Content-Range with `/*`. A part shorter than the range ends with the
                    // data. A full part cannot say where the file ends.
                    None if sizeless && bytes.len() < wanted => start + bytes.len() as u64,
                    None if sizeless => {
                        return Err(remote(format!(
                            "The server of {} does not say the size of the file.",
                            url.shown()
                        )));
                    }
                    None => return Err(bad_answer(url)),
                };
                bytes.truncate(wanted);
                return Ok(Fetched { bytes, size });
            }
            200 => {
                let size = answer.body.len() as u64;
                let (low, high) = (start.min(size) as usize, end.min(size) as usize);
                return Ok(Fetched {
                    bytes: answer.body[low..high].to_vec(),
                    size,
                });
            }
            416 => {
                let size = answer.size().ok_or_else(|| bad_answer(url))?;
                return Ok(Fetched {
                    bytes: Vec::new(),
                    size,
                });
            }
            301 | 302 | 303 | 307 | 308 => {
                redirects += 1;
                if redirects > REDIRECTS {
                    return Err(remote(format!(
                        "The address {} has too many redirects.",
                        url.shown()
                    )));
                }
                let location = answer.header("location").ok_or_else(|| bad_answer(url))?;
                current = current.resolve(location)?;
            }
            429 | 503 => {
                let wait = busy_wait(url, &answer, tries)?;
                tries += 1;
                std::thread::sleep(wait);
            }
            status => return Err(refused(url, status, &answer.reason)),
        }
    }
}

/// Posts a body of a kind, such as `application/json`, and gives the answer of the server. A
/// busy server gets the body again, as in [`fetch`].
pub fn post(url: &Url, kind: &str, body: &[u8]) -> Result<Vec<u8>, Error> {
    let mut current = url.clone();
    let (mut redirects, mut tries) = (0, 1);
    loop {
        let answer = {
            let _turn = gate().turn(origin(&current));
            exchange(&current, Request::Post { kind, body })?
        };
        match answer.status {
            200 => return Ok(answer.body),
            307 | 308 => {
                redirects += 1;
                if redirects > REDIRECTS {
                    return Err(remote(format!(
                        "The address {} has too many redirects.",
                        url.shown()
                    )));
                }
                let location = answer.header("location").ok_or_else(|| bad_answer(url))?;
                current = current.resolve(location)?;
            }
            429 | 503 => {
                let wait = busy_wait(url, &answer, tries)?;
                tries += 1;
                std::thread::sleep(wait);
            }
            status => return Err(refused(url, status, &answer.reason)),
        }
    }
}

/// Posts a question to a server that can take up to `wait` for its answer. The question has a
/// connection of its own. The status comes with the body, because a server can explain in the body
/// why it does not answer.
pub fn question(
    url: &Url,
    kind: &str,
    body: &[u8],
    wait: Duration,
) -> Result<(u16, Vec<u8>), Error> {
    let _turn = gate().turn(origin(url));
    #[cfg(feature = "net-budget")]
    crate::budget::budget().room(url, 1)?;
    let mut connection = Connection::open(url, wait)?;
    let (answer, _) = connection
        .send(url, Request::Post { kind, body })
        .map_err(|error| failed(url, error))?;
    Ok((answer.status, answer.body))
}

/// Asks a server for all of an answer, with some headers, and gives the status and the body. The
/// answer can have `most` bytes. The status comes with the body, because a server can explain in
/// the body why it does not answer. The headers do not go to another server that the first one
/// names.
pub fn ask(url: &Url, headers: &[(String, String)], most: u64) -> Result<(u16, Vec<u8>), Error> {
    let mut current = url.clone();
    let mut headers = headers.to_vec();
    let (mut redirects, mut tries) = (0, 1);
    loop {
        let answer = {
            let _turn = gate().turn(origin(&current));
            let headers = &headers;
            exchange(&current, Request::Whole { headers, most })?
        };
        match answer.status {
            301 | 302 | 303 | 307 | 308 => {
                redirects += 1;
                if redirects > REDIRECTS {
                    return Err(remote(format!(
                        "The address {} has too many redirects.",
                        url.shown()
                    )));
                }
                let location = answer.header("location").ok_or_else(|| bad_answer(url))?;
                let next = current.resolve(location)?;
                if origin(&next) != origin(&current) {
                    headers.retain(|(name, _)| name.eq_ignore_ascii_case("range"));
                }
                current = next;
            }
            429 | 503 => {
                let wait = busy_wait(url, &answer, tries)?;
                tries += 1;
                std::thread::sleep(wait);
            }
            status => return Ok((status, answer.body)),
        }
    }
}

/// The lines of some headers. A header with a line end, and one that genie sends itself, is left
/// out.
fn header_lines(headers: &[(String, String)]) -> String {
    const OWN: [&str; 6] = [
        "host",
        "connection",
        "content-length",
        "transfer-encoding",
        "user-agent",
        "accept-encoding",
    ];
    let fine = |(name, value): &&(String, String)| {
        let plain = |byte: u8| byte.is_ascii_alphanumeric() || byte == b'-' || byte == b'_';
        let own = OWN.iter().any(|own| name.eq_ignore_ascii_case(own));
        !name.is_empty() && name.bytes().all(plain) && !own && !value.contains(['\r', '\n', '\0'])
    };
    let lines = headers.iter().filter(fine);
    lines.fold(String::new(), |mut lines, (name, value)| {
        lines.extend([name, ": ", value, "\r\n"]);
        lines
    })
}

/// How long genie waits before it asks a busy server again. It waits the seconds of the
/// Retry-After of the server, or longer after each try. An error comes after the last try, or
/// when the server asks for a long wait.
fn busy_wait(url: &Url, answer: &Answer, tries: u32) -> Result<Duration, Error> {
    let wait = answer
        .header("retry-after")
        .and_then(|value| value.trim().parse().ok())
        .map_or(Duration::from_secs(1 << tries), Duration::from_secs);
    if tries >= TRIES || wait > LONGEST_WAIT {
        return Err(remote(format!(
            "The server of {} is busy ({} {}). Try again later.",
            url.shown(),
            answer.status,
            answer.reason
        )));
    }
    Ok(wait)
}

/// What genie asks a server for. It is a part of a file, the answer to a body that it posts, or all
/// of an answer.
#[derive(Debug, Clone, Copy)]
enum Request<'a> {
    Part {
        start: u64,
        last: u64,
    },
    Post {
        kind: &'a str,
        body: &'a [u8],
    },
    /// All of an answer up to a number of bytes, with more headers.
    Whole {
        headers: &'a [(String, String)],
        most: u64,
    },
}

/// Sets the most requests that genie has in work with one server at one time, which is 1 or more.
pub fn allow_at_once(most: usize) {
    gate().allow(most);
}

/// The requests that genie has in work. A request waits here for its turn.
struct Gate {
    work: Mutex<Work>,
    freed: Condvar,
}

struct Work {
    /// The most requests in work with one server.
    most: usize,
    /// The number of requests in work with each server.
    busy: HashMap<Origin, usize>,
}

fn gate() -> &'static Gate {
    static GATE: OnceLock<Gate> = OnceLock::new();
    GATE.get_or_init(Gate::new)
}

impl Gate {
    fn new() -> Self {
        Self {
            work: Mutex::new(Work {
                most: AT_ONCE,
                busy: HashMap::new(),
            }),
            freed: Condvar::new(),
        }
    }

    fn work(&self) -> MutexGuard<'_, Work> {
        self.work.lock().unwrap_or_else(PoisonError::into_inner)
    }

    fn allow(&self, most: usize) {
        self.work().most = most.max(1);
        self.freed.notify_all();
    }

    /// Waits for a place among the requests in work with a server.
    fn turn(&self, origin: Origin) -> Turn<'_> {
        let mut work = self.work();
        while work.busy.get(&origin).copied().unwrap_or(0) >= work.most {
            work = self
                .freed
                .wait(work)
                .unwrap_or_else(PoisonError::into_inner);
        }
        *work.busy.entry(origin.clone()).or_default() += 1;
        Turn { gate: self, origin }
    }
}

/// A place among the requests in work with a server. It frees the place when it drops.
struct Turn<'a> {
    gate: &'a Gate,
    origin: Origin,
}

impl Drop for Turn<'_> {
    fn drop(&mut self) {
        let mut work = self.gate.work();
        if let Some(count) = work.busy.get_mut(&self.origin) {
            *count -= 1;
            if *count == 0 {
                work.busy.remove(&self.origin);
            }
        }
        drop(work);
        self.gate.freed.notify_all();
    }
}

/// Whether a server needs a secure connection, its name and its port.
type Origin = (bool, String, u16);

fn origin(url: &Url) -> Origin {
    (url.secure, url.host.clone(), url.port)
}

struct Answer {
    status: u16,
    reason: String,
    headers: Vec<(String, String)>,
    body: Vec<u8>,
}

impl Answer {
    fn header(&self, name: &str) -> Option<&str> {
        self.headers
            .iter()
            .find(|(key, _)| key == name)
            .map(|(_, value)| value.as_str())
    }

    fn size(&self) -> Option<u64> {
        self.header("content-range")?
            .rsplit('/')
            .next()?
            .trim()
            .parse()
            .ok()
    }

    /// True when Content-Range ends with `/*`, as the server does not know the size of the whole.
    fn sizeless(&self) -> bool {
        self.header("content-range")
            .is_some_and(|range| range.trim_end().ends_with("/*"))
    }
}

enum Stream {
    Plain(TcpStream),
    Secure(Box<StreamOwned<ClientConnection, TcpStream>>),
}

impl Read for Stream {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        match self {
            Self::Plain(stream) => stream.read(buffer),
            Self::Secure(stream) => stream.read(buffer),
        }
    }
}

impl Write for Stream {
    fn write(&mut self, buffer: &[u8]) -> io::Result<usize> {
        match self {
            Self::Plain(stream) => stream.write(buffer),
            Self::Secure(stream) => stream.write(buffer),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Plain(stream) => stream.flush(),
            Self::Secure(stream) => stream.flush(),
        }
    }
}

struct Connection {
    reader: BufReader<Stream>,
}

impl Connection {
    fn open(url: &Url, wait: Duration) -> Result<Self, Error> {
        let host = url.host.trim_start_matches('[').trim_end_matches(']');
        let addresses = (host, url.port)
            .to_socket_addrs()
            .map_err(|error| remote(format!("genie cannot find the server {host}. {error}")))?;
        let mut failure = None;
        let tcp = addresses
            .into_iter()
            .find_map(
                |address| match TcpStream::connect_timeout(&address, CONNECT) {
                    Ok(stream) => Some(stream),
                    Err(error) => {
                        failure = Some(error);
                        None
                    }
                },
            )
            .ok_or_else(|| {
                let reason = failure.map(|error| format!(" {error}")).unwrap_or_default();
                remote(format!("genie cannot connect to {host}.{reason}"))
            })?;
        tcp.set_read_timeout(Some(wait))?;
        tcp.set_write_timeout(Some(WAIT))?;
        tcp.set_nodelay(true)?;
        let stream = if url.secure {
            let name = ServerName::try_from(host.to_owned())
                .map_err(|_| remote(format!("The server name {host} is not valid.")))?;
            let connection =
                ClientConnection::new(tls()?, name).map_err(|error| insecure(host, &error))?;
            Stream::Secure(Box::new(StreamOwned::new(connection, tcp)))
        } else {
            Stream::Plain(tcp)
        };
        Ok(Self {
            reader: BufReader::new(stream),
        })
    }

    fn send(&mut self, url: &Url, request: Request<'_>) -> Result<(Answer, bool), Error> {
        let head = match request {
            Request::Part { start, last } => format!(
                "GET {} HTTP/1.1\r\nHost: {}\r\nUser-Agent: {AGENT}\r\nAccept-Encoding: identity\r\nRange: bytes={start}-{last}\r\n\r\n",
                url.target,
                url.authority()
            ),
            Request::Post { kind, body } => format!(
                "POST {} HTTP/1.1\r\nHost: {}\r\nUser-Agent: {AGENT}\r\nAccept-Encoding: identity\r\nContent-Type: {kind}\r\nContent-Length: {}\r\n\r\n",
                url.target,
                url.authority(),
                body.len()
            ),
            Request::Whole { headers, .. } => format!(
                "GET {} HTTP/1.1\r\nHost: {}\r\nUser-Agent: {AGENT}\r\nAccept-Encoding: identity\r\n{}\r\n",
                url.target,
                url.authority(),
                header_lines(headers)
            ),
        };
        let stream = self.reader.get_mut();
        stream.write_all(head.as_bytes())?;
        if let Request::Post { body, .. } = request {
            stream.write_all(body)?;
        }
        stream.flush()?;
        // A server that does not send parts sends the whole file. genie takes only a small one.
        let small = WHOLE as u64;
        let limits = match request {
            Request::Whole { most, .. } => (most, most),
            Request::Part { start, last } => (small, small.max(last - start + 1)),
            Request::Post { .. } => (small, small),
        };
        self.receive(url, limits)
    }

    /// Reads an answer of at most `most` bytes. An answer with a part of a file can have `part`
    /// bytes. A server can send all it wants, so each answer has a limit.
    fn receive(&mut self, url: &Url, (most, part): (u64, u64)) -> Result<(Answer, bool), Error> {
        let status_line = line(&mut self.reader)?;
        let mut parts = status_line.splitn(3, ' ');
        let version = parts.next().unwrap_or_default().to_owned();
        let status = parts
            .next()
            .and_then(|code| code.parse::<u16>().ok())
            .ok_or_else(|| bad_answer(url))?;
        let reason = parts.next().unwrap_or_default().to_owned();
        let mut headers = Vec::new();
        loop {
            let header = line(&mut self.reader)?;
            if header.is_empty() {
                break;
            }
            if headers.len() == LINES {
                return Err(bad_answer(url));
            }
            if let Some((name, value)) = header.split_once(':') {
                headers.push((name.trim().to_ascii_lowercase(), value.trim().to_owned()));
            }
        }
        let mut answer = Answer {
            status,
            reason,
            headers,
            body: Vec::new(),
        };
        let chunked = answer
            .header("transfer-encoding")
            .is_some_and(|value| value.to_ascii_lowercase().contains("chunked"));
        let length = answer
            .header("content-length")
            .and_then(|value| value.parse::<u64>().ok());
        let most = if status == 206 { part } else { most };
        let large = || match status {
            200 | 206 => sends_whole(url),
            _ => refused(url, status, &answer.reason),
        };
        if length.is_some_and(|length| length > most) {
            return Err(large());
        }
        #[cfg(feature = "net-budget")]
        crate::budget::budget().room(url, length.unwrap_or(0))?;
        let body = body(&mut self.reader, url, (chunked, length), most)?;
        #[cfg(feature = "net-budget")]
        crate::budget::budget().count(url, status, body.as_ref().map_or(WHOLE, Vec::len));
        answer.body = body.ok_or_else(large)?;
        let closes = answer
            .header("connection")
            .is_some_and(|value| value.eq_ignore_ascii_case("close"));
        let keep = version == "HTTP/1.1" && !closes && (chunked || length.is_some());
        Ok((answer, keep))
    }
}

fn exchange(url: &Url, request: Request<'_>) -> Result<Answer, Error> {
    // The length of an answer is known only after the request. Without a byte left, genie does not
    // even open a connection.
    #[cfg(feature = "net-budget")]
    crate::budget::budget().room(url, 1)?;
    let origin = origin(url);
    if let Some(mut connection) = take(&origin) {
        match connection.send(url, request) {
            Ok((answer, keep)) => {
                if keep {
                    give(origin, connection);
                }
                return Ok(answer);
            }
            // The server closed the kept connection. A new connection asks again.
            Err(Error::Io(_)) => {}
            Err(error) => return Err(error),
        }
    }
    let mut connection = Connection::open(url, WAIT)?;
    let (answer, keep) = connection
        .send(url, request)
        .map_err(|error| failed(url, error))?;
    if keep {
        give(origin, connection);
    }
    Ok(answer)
}

fn line(reader: &mut impl BufRead) -> Result<String, Error> {
    let mut bytes = Vec::new();
    reader.take(LINE).read_until(b'\n', &mut bytes)?;
    // The connection ended in the line, or the line is too long.
    if bytes.last() != Some(&b'\n') {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof).into());
    }
    Ok(String::from_utf8_lossy(&bytes).trim_end().to_owned())
}

/// Reads the body of an answer. Gives `None` and stops when the body is longer than `most` bytes.
fn body(
    reader: &mut impl BufRead,
    url: &Url,
    (chunked, length): (bool, Option<u64>),
    most: u64,
) -> Result<Option<Vec<u8>>, Error> {
    if chunked {
        return chunks(reader, most);
    }
    let mut body = Vec::new();
    if let Some(length) = length {
        body.resize(usize::try_from(length).map_err(|_| bad_answer(url))?, 0);
        reader.read_exact(&mut body)?;
        return Ok(Some(body));
    }
    reader.take(most.saturating_add(1)).read_to_end(&mut body)?;
    Ok((body.len() as u64 <= most).then_some(body))
}

fn chunks(reader: &mut impl BufRead, most: u64) -> Result<Option<Vec<u8>>, Error> {
    let mut body = Vec::new();
    loop {
        let size_line = line(reader)?;
        let size = size_line.split(';').next().unwrap_or_default().trim();
        let size = usize::from_str_radix(size, 16)
            .map_err(|_| remote("A server sent a chunk size that is not valid.".to_owned()))?;
        if size == 0 {
            while !line(reader)?.is_empty() {}
            return Ok(Some(body));
        }
        let at = body.len();
        if at.saturating_add(size) as u64 > most {
            return Ok(None);
        }
        body.resize(at + size, 0);
        reader.read_exact(&mut body[at..])?;
        line(reader)?;
    }
}

fn sends_whole(url: &Url) -> Error {
    remote(format!(
        "The server of {} does not send parts of files.",
        url.shown()
    ))
}

fn pool() -> &'static Mutex<HashMap<Origin, Vec<Connection>>> {
    static POOL: OnceLock<Mutex<HashMap<Origin, Vec<Connection>>>> = OnceLock::new();
    POOL.get_or_init(Mutex::default)
}

fn take(origin: &Origin) -> Option<Connection> {
    pool()
        .lock()
        .unwrap_or_else(PoisonError::into_inner)
        .get_mut(origin)?
        .pop()
}

/// Keeps a connection for the next request. genie keeps as many as it can use at one time.
fn give(origin: Origin, connection: Connection) {
    let most = gate().work().most;
    let mut pool = pool().lock().unwrap_or_else(PoisonError::into_inner);
    let idle = pool.entry(origin).or_default();
    if idle.len() < most {
        idle.push(connection);
    }
}

fn tls() -> Result<Arc<ClientConfig>, Error> {
    static CONFIG: OnceLock<Result<Arc<ClientConfig>, String>> = OnceLock::new();
    CONFIG
        .get_or_init(|| {
            let provider = Arc::new(rustls::crypto::ring::default_provider());
            ClientConfig::builder_with_provider(provider)
                .with_safe_default_protocol_versions()
                .and_then(BuilderVerifierExt::with_platform_verifier)
                .map(|builder| Arc::new(builder.with_no_client_auth()))
                .map_err(|error| format!("genie cannot set up secure connections. {error}"))
        })
        .clone()
        .map_err(remote)
}

fn failed(url: &Url, error: Error) -> Error {
    match error {
        Error::Io(error) => match error
            .get_ref()
            .and_then(|inner| inner.downcast_ref::<rustls::Error>())
        {
            Some(tls) => insecure(&url.host, tls),
            None => remote(format!("genie cannot read {}. {error}", url.shown())),
        },
        error => error,
    }
}

fn insecure(host: &str, error: &rustls::Error) -> Error {
    remote(format!("The connection to {host} is not secure. {error}"))
}

fn refused(url: &Url, status: u16, reason: &str) -> Error {
    let public = if url.cloud.is_some() && matches!(status, 401 | 403) {
        " genie reads only public buckets."
    } else {
        ""
    };
    remote(format!(
        "The server answered {status} {reason} for {}.{public}",
        url.shown()
    ))
}

fn bad_answer(url: &Url) -> Error {
    remote(format!(
        "The server of {} sent an answer that is not valid.",
        url.shown()
    ))
}

fn remote(message: String) -> Error {
    Error::Remote(message)
}

#[cfg(test)]
mod tests {
    use std::io::{BufRead, BufReader, Write};
    use std::net::TcpListener;
    use std::thread;
    use std::time::Duration;

    use super::{Answer, Gate, LINE, LINES, Url, WHOLE};
    use super::{busy_wait, download_in, fetch, get, post, refused};
    use crate::server::serve;

    /// A post sends its body and gives the answer. A busy server gets the body again.
    #[test]
    fn posts_send_their_body_and_ask_busy_servers_again() {
        let server = serve(Vec::new());
        let echo = Url::parse(&server.url("/echo")).unwrap();
        let body = br#"{"query": "a"}"#;
        assert_eq!(post(&echo, "application/json", body).unwrap(), body);
        let busy = Url::parse(&server.url("/busy/echo")).unwrap();
        assert_eq!(post(&busy, "text/plain", b"again").unwrap(), b"again");
        assert_eq!(server.requests(), 4);
        let missing = Url::parse(&server.url("/missing")).unwrap();
        assert!(post(&missing, "text/plain", b"x").is_err());
    }

    #[test]
    fn closed_buckets_say_that_genie_reads_only_public_buckets() {
        let closed = Url::parse("s3://closed/a.bam").unwrap();
        assert_eq!(
            refused(&closed, 403, "Forbidden").to_string(),
            "The server answered 403 Forbidden for s3://closed/a.bam. genie reads only public buckets."
        );
        let web = Url::parse("https://example.org/a.bam").unwrap();
        assert_eq!(
            refused(&web, 403, "Forbidden").to_string(),
            "The server answered 403 Forbidden for https://example.org/a.bam."
        );
    }

    fn data() -> Vec<u8> {
        (0..=255).cycle().take(5_000).collect()
    }

    /// A server that sends the same bytes as the answer to each connection.
    fn says(bytes: Vec<u8>) -> Url {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let port = listener.local_addr().unwrap().port();
        thread::spawn(move || {
            while let Ok((mut stream, _)) = listener.accept() {
                let mut reader = BufReader::new(stream.try_clone().unwrap());
                let mut line = String::new();
                while line != "\r\n" {
                    line.clear();
                    if reader.read_line(&mut line).unwrap_or(0) == 0 {
                        break;
                    }
                }
                let _ = stream.write_all(&bytes);
            }
        });
        Url::parse(&format!("http://127.0.0.1:{port}/a.bam")).unwrap()
    }

    /// A damaged or hostile server can say or send more bytes than the memory has. Each answer
    /// has a limit, whatever its status is.
    #[test]
    fn answers_of_each_status_have_a_limit() {
        let part = "206 Partial Content\r\nContent-Range: bytes 0-9/5000";
        let long = format!("Content-Length: {}\r\n\r\n", u64::MAX);
        let chunk = format!("Transfer-Encoding: chunked\r\n\r\n{:x}\r\n", u64::MAX);
        let whole = "does not send parts of files.";
        for (status, wanted) in [
            (part, whole),
            ("200 OK", whole),
            ("404 Not Found", "The server answered 404 Not Found for"),
            ("500 Error", "The server answered 500 Error for"),
        ] {
            for rest in [&long, &chunk] {
                let url = says(format!("HTTP/1.1 {status}\r\n{rest}").into_bytes());
                let error = fetch(&url, 0, 10).unwrap_err().to_string();
                assert!(error.contains(wanted), "{status}: {error}");
            }
        }
    }

    /// A part can be longer than a small file. The rest of a part that is a bit too long goes
    /// away.
    #[test]
    fn parts_have_the_limit_of_their_range() {
        let answer = |sent: usize| {
            let size = 2 * WHOLE;
            let head = format!(
                "HTTP/1.1 206 Partial Content\r\nContent-Range: bytes 1-2/{size}\r\nContent-Length: {sent}\r\n\r\n"
            );
            says([head.into_bytes(), vec![7; sent]].concat())
        };
        let end = 1 + WHOLE as u64 + 8;
        let found = fetch(&answer(WHOLE + 8), 1, end).unwrap();
        assert_eq!(found.bytes.len(), WHOLE + 8);
        let error = fetch(&answer(WHOLE + 9), 1, end).unwrap_err().to_string();
        assert!(error.ends_with("does not send parts of files."), "{error}");
        assert_eq!(fetch(&answer(20), 1, 11).unwrap().bytes, [7; 10]);
    }

    /// The head of an answer has a limit too, for the length of a line and for their number.
    #[test]
    fn heads_of_answers_have_a_limit() {
        let answer = |lines: usize, length: usize| {
            let line = format!("a: {}\r\n", "b".repeat(length - 5));
            let head = line.repeat(lines - 1);
            says(format!("HTTP/1.1 200 OK\r\n{head}Content-Length: 2\r\n\r\nok").into_bytes())
        };
        let reads = |url: &Url| fetch(url, 0, 2).map(|found| found.bytes).ok();
        assert_eq!(reads(&answer(LINES, 10)), Some(b"ok".to_vec()));
        assert_eq!(reads(&answer(LINES + 1, 10)), None);
        let most = LINE as usize;
        assert_eq!(reads(&answer(2, most)), Some(b"ok".to_vec()));
        assert_eq!(reads(&answer(2, most + 1)), None);
        assert_eq!(
            reads(&says(b"HTTP/1.1 200 OK\r\nContent-Length: 2".to_vec())),
            None
        );
    }

    /// The whole of an answer comes with its status. A header of the caller asks for a part.
    #[test]
    fn whole_answers_take_headers_and_have_a_limit() {
        let server = serve(vec![("/a.bin".to_owned(), data())]);
        let ask = |path: &str, headers: &[(&str, &str)], most| {
            let headers: Vec<(String, String)> = headers
                .iter()
                .map(|(name, value)| ((*name).to_owned(), (*value).to_owned()))
                .collect();
            super::ask(&Url::parse(&server.url(path)).unwrap(), &headers, most)
        };
        assert_eq!(ask("/a.bin", &[], 5_000).unwrap(), (200, data()));
        let range = [("Range", "bytes=100-299")];
        assert_eq!(
            ask("/a.bin", &range, 5_000).unwrap(),
            (206, data()[100..300].to_vec())
        );
        assert_eq!(ask("/redirect/a.bin", &range, 5_000).unwrap().0, 206);
        assert_eq!(ask("/busy/a.bin", &[], 5_000).unwrap().0, 200);
        assert_eq!(ask("/chunked/a.bin", &[], 5_000).unwrap().1, data());
        assert_eq!(ask("/missing", &[], 5_000).unwrap().0, 404);
        assert!(ask("/a.bin", &[], 4_999).is_err());
        assert!(ask("/chunked/a.bin", &[], 4_999).is_err());
    }

    /// An answer comes after 5 redirects or fewer, and a busy server gets 3 requests.
    #[test]
    fn whole_answers_stop_after_redirects_and_busy_servers() {
        let server = serve(vec![("/a.bin".to_owned(), data())]);
        let ask = |path: &str| super::ask(&Url::parse(&server.url(path)).unwrap(), &[], 5_000);
        let redirects = |count| ask(&format!("{}/a.bin", "/redirect".repeat(count)));
        assert_eq!(redirects(5).unwrap().0, 200);
        let error = redirects(6).unwrap_err().to_string();
        assert!(error.ends_with("has too many redirects."), "{error}");
        let before = server.requests();
        let error = ask("/jammed/a.bin").unwrap_err().to_string();
        assert!(error.contains("is busy (503"), "{error}");
        assert_eq!(server.requests() - before, 3);
    }

    /// A login is for one server. Another server that this one names gets the range alone.
    #[test]
    fn another_server_does_not_get_the_login() {
        let (server, other) = (serve(Vec::new()), serve(Vec::new()));
        let headers = [("Authorization", "Bearer x"), ("Range", "bytes=0-9")]
            .map(|(name, value)| (name.to_owned(), value.to_owned()));
        let sent = |location: &str| {
            let url = Url::parse(&server.url(&format!("/redirect{location}"))).unwrap();
            let (status, body) = super::ask(&url, &headers, 5_000).unwrap();
            assert_eq!(status, 200);
            let lines = String::from_utf8(body).unwrap();
            ["Authorization: Bearer x", "Range: bytes=0-9"].map(|line| lines.contains(line))
        };
        assert_eq!(sent("/headers"), [true, true]);
        assert_eq!(sent(&other.url("/headers")), [false, true]);
    }

    /// A header cannot start a new line, and it cannot change what genie says about the message.
    #[test]
    fn headers_of_others_cannot_break_a_request() {
        let header = |name: &str, value: &str| (name.to_owned(), value.to_owned());
        let lines = super::header_lines(&[
            header("Authorization", "Bearer x"),
            header("X-Bad", "a\r\nHost: evil"),
            header("Bad Name", "a"),
            header("host", "evil"),
            header("Content-Length", "9"),
            header("", "a"),
            header("X-Api_Key", "y"),
            header("Range", "bytes=0-9"),
        ]);
        let kept = "Authorization: Bearer x\r\nX-Api_Key: y\r\nRange: bytes=0-9\r\n";
        assert_eq!(lines, kept);
    }

    #[test]
    fn ranges_come_back_with_the_file_size() {
        let server = serve(vec![("/a.bin".to_owned(), data())]);
        let url = Url::parse(&server.url("/a.bin")).unwrap();
        let fetched = fetch(&url, 100, 300).unwrap();
        assert_eq!(fetched.bytes, data()[100..300]);
        assert_eq!(fetched.size, 5_000);
        let tail = fetch(&url, 4_990, 6_000).unwrap();
        assert_eq!(tail.bytes, data()[4_990..]);
        let past = fetch(&url, 5_000, 6_000).unwrap();
        assert_eq!(past.bytes.len(), 0);
        assert_eq!(past.size, 5_000);
    }

    #[test]
    fn downloads_come_in_parts_and_can_resume() {
        let server = serve(vec![
            ("/a.bin".to_owned(), data()),
            ("/empty.bin".to_owned(), Vec::new()),
        ]);
        let url = Url::parse(&server.url("/a.bin")).unwrap();
        let mut bytes = Vec::new();
        let mut steps = Vec::new();
        let size = download_in(
            &url,
            0,
            2_000,
            |part| {
                bytes.extend_from_slice(part);
                Ok(())
            },
            |done, size| steps.push((done, size)),
        )
        .unwrap();
        assert_eq!(size, 5_000);
        assert_eq!(bytes, data());
        assert_eq!(steps, [(2_000, 5_000), (4_000, 5_000), (5_000, 5_000)]);
        let mut tail = Vec::new();
        download_in(
            &url,
            4_500,
            2_000,
            |part| {
                tail.extend_from_slice(part);
                Ok(())
            },
            |_, _| {},
        )
        .unwrap();
        assert_eq!(tail, data()[4_500..]);
        assert_eq!(get(&url).unwrap(), data());
        let empty = Url::parse(&server.url("/empty.bin")).unwrap();
        assert_eq!(get(&empty).unwrap(), Vec::<u8>::new());
    }

    #[test]
    fn redirects_chunks_and_whole_answers_work() {
        let server = serve(vec![("/a.bin".to_owned(), data())]);
        for path in [
            "/redirect/a.bin",
            "/chunked/a.bin",
            "/whole/a.bin",
            "/redirect/chunked/a.bin",
        ] {
            let url = Url::parse(&server.url(path)).unwrap();
            let fetched = fetch(&url, 10, 20).unwrap();
            assert_eq!(fetched.bytes, data()[10..20], "{path}");
            assert_eq!(fetched.size, 5_000, "{path}");
        }
    }

    /// A program on a server, as BLAT, sends its whole answer in chunks or until it closes the
    /// connection. It does not give the length first.
    #[test]
    fn whole_answers_without_a_length_work() {
        let server = serve(vec![("/a.bin".to_owned(), data())]);
        for path in ["/chunked/whole/a.bin", "/whole/eof/a.bin"] {
            let url = Url::parse(&server.url(path)).unwrap();
            let fetched = fetch(&url, 10, 20).unwrap();
            assert_eq!(fetched.bytes, data()[10..20], "{path}");
            assert_eq!(fetched.size, 5_000, "{path}");
        }
    }

    #[test]
    fn big_whole_answers_stop_once_and_without_a_second_request() {
        let big = vec![7; (4 << 20) + 1];
        let server = serve(vec![
            ("/a.bin".to_owned(), data()),
            ("/big.bin".to_owned(), big),
        ]);
        fetch(&Url::parse(&server.url("/a.bin")).unwrap(), 0, 10).unwrap();
        for path in [
            "/whole/big.bin",
            "/chunked/whole/big.bin",
            "/whole/eof/big.bin",
        ] {
            let url = Url::parse(&server.url(path)).unwrap();
            assert_eq!(
                fetch(&url, 0, 10).unwrap_err().to_string(),
                format!("The server of {url} does not send parts of files."),
                "{path}"
            );
        }
        assert_eq!(server.requests(), 4);
    }

    /// The GitHub API answers a range with 206 and `Content-Range: bytes 0-4194303/*`, so it does
    /// not say the size of the whole answer. A part shorter than the range ends with the data.
    #[test]
    fn parts_of_an_unknown_size_end_where_their_data_ends() {
        let server = serve(vec![("/a.bin".to_owned(), data())]);
        let github = Url::parse(&server.url("/unsized/chunked/a.bin")).unwrap();
        assert_eq!(get(&github).unwrap(), data());
        let tail = fetch(&github, 4_000, 6_000).unwrap();
        assert_eq!((tail.bytes, tail.size), (data()[4_000..].to_vec(), 5_000));
        let full = Url::parse(&server.url("/unsized/a.bin")).unwrap();
        assert_eq!(
            fetch(&full, 0, 100).unwrap_err().to_string(),
            format!("The server of {full} does not say the size of the file.")
        );
    }

    #[test]
    fn connections_are_kept_for_the_next_request() {
        let server = serve(vec![("/a.bin".to_owned(), data())]);
        let url = Url::parse(&server.url("/a.bin")).unwrap();
        for start in [0, 100, 200] {
            fetch(&url, start, start + 10).unwrap();
        }
        assert_eq!((server.connections(), server.requests()), (1, 3));
        let closing = Url::parse(&server.url("/close/a.bin")).unwrap();
        fetch(&closing, 0, 10).unwrap();
        assert_eq!(server.connections(), 1);
        fetch(&closing, 100, 110).unwrap();
        assert_eq!(server.connections(), 2);
    }

    /// genie sends at most 4 requests at once to one server, so that the server does not take
    /// genie for an attack.
    #[test]
    fn requests_to_one_server_wait_for_their_turn() {
        let server = serve(vec![("/a.bin".to_owned(), data())]);
        let url = Url::parse(&server.url("/hold/a.bin")).unwrap();
        std::thread::scope(|scope| {
            for start in 0..12 {
                let url = &url;
                scope.spawn(move || fetch(url, start * 10, start * 10 + 5).unwrap());
            }
        });
        assert_eq!(server.requests(), 12);
        let peak = server.peak();
        assert!((2..=4).contains(&peak), "{peak}");
    }

    /// A higher number lets the requests that wait go on. Each server has its own places.
    #[test]
    fn the_number_of_requests_at_one_time_can_change() {
        let gate = Gate::new();
        let place = |host: &str| gate.turn((true, host.to_owned(), 443));
        gate.allow(0);
        let first = place("example.org");
        let other = place("example.com");
        std::thread::scope(|scope| {
            let waiting = scope.spawn(|| drop(place("example.org")));
            std::thread::sleep(Duration::from_millis(20));
            assert!(!waiting.is_finished(), "one request at one time");
            gate.allow(2);
            waiting.join().unwrap();
        });
        drop((first, other));
        assert!(gate.work().busy.is_empty());
    }

    /// A busy server answers 429 or 503, often with the seconds to wait in Retry-After. Then genie
    /// waits and asks again, three times at most. It does not ask again when the server asks for a
    /// long wait.
    #[test]
    fn busy_servers_get_the_same_request_again() {
        let server = serve(vec![("/a.bin".to_owned(), data())]);
        let busy = Url::parse(&server.url("/busy/a.bin")).unwrap();
        assert_eq!(fetch(&busy, 10, 20).unwrap().bytes, data()[10..20]);
        assert_eq!(server.requests(), 3);
        let jammed = Url::parse(&server.url("/jammed/a.bin")).unwrap();
        assert_eq!(
            fetch(&jammed, 0, 10).unwrap_err().to_string(),
            format!("The server of {jammed} is busy (503 Service Unavailable). Try again later.")
        );
        assert_eq!(server.requests(), 6);
        let later = Url::parse(&server.url("/later/a.bin")).unwrap();
        assert_eq!(
            fetch(&later, 0, 10).unwrap_err().to_string(),
            format!("The server of {later} is busy (429 Too Many Requests). Try again later.")
        );
        assert_eq!(server.requests(), 7);
    }

    /// Without the seconds of the server, each wait is longer than the last one. genie waits 30
    /// seconds at most.
    #[test]
    fn waits_for_busy_servers_grow_and_have_a_limit() {
        let url = Url::parse("https://example.org/a.bam").unwrap();
        let wait = |asked: Option<u64>, tries| {
            let seconds = asked.map(|seconds| ("retry-after".to_owned(), seconds.to_string()));
            let answer = Answer {
                status: 503,
                reason: "Service Unavailable".to_owned(),
                headers: seconds.into_iter().collect(),
                body: Vec::new(),
            };
            let wait = busy_wait(&url, &answer, tries).ok();
            wait.map(|wait| wait.as_secs())
        };
        assert_eq!(
            [1, 2, 3].map(|tries| wait(None, tries)),
            [Some(2), Some(4), None]
        );
        assert_eq!(
            [0, 30, 31].map(|asked| wait(Some(asked), 1)),
            [Some(0), Some(30), None]
        );
    }

    /// The API key of UCSC and other secrets in an address do not show in messages and logs.
    /// Sessions keep the whole address.
    #[test]
    fn messages_hide_the_secrets_of_addresses() {
        let text = "https://genome.ucsc.edu/cgi-bin/hgBlat?userSeq=ACGT&apiKey=s3cret&db=hg38";
        let url = Url::parse(text).unwrap();
        assert_eq!(
            url.shown(),
            "https://genome.ucsc.edu/cgi-bin/hgBlat?userSeq=ACGT&apiKey=hidden&db=hg38"
        );
        assert_eq!(url.to_string(), text);
        let signed = Url::parse("https://b.s3.amazonaws.com/a.bam?X-Amz-Signature=ab&x=1").unwrap();
        assert_eq!(
            signed.shown(),
            "https://b.s3.amazonaws.com/a.bam?X-Amz-Signature=hidden&x=1"
        );
        for name in ["X-Goog-Signature", "X-Goog-Credential", "AWSAccessKeyId"] {
            let address = |value| format!("https://example.org/a.bam?{name}={value}");
            let signed = Url::parse(&address("s3cret")).unwrap();
            assert_eq!(signed.shown(), address("hidden"));
        }
        let server = serve(Vec::new());
        let missing = Url::parse(&server.url("/none.bam?APIKEY=s3cret")).unwrap();
        let error = fetch(&missing, 0, 10).unwrap_err().to_string();
        assert!(error.ends_with("/none.bam?APIKEY=hidden."), "{error}");
    }

    #[test]
    fn missing_files_and_servers_say_so() {
        let server = serve(Vec::new());
        let url = Url::parse(&server.url("/none.bam")).unwrap();
        let error = fetch(&url, 0, 10).unwrap_err().to_string();
        assert_eq!(
            error,
            format!("The server answered 404 Not Found for {url}.")
        );
        let closed = Url::parse("http://127.0.0.1:9/a.bam").unwrap();
        let error = fetch(&closed, 0, 10).unwrap_err().to_string();
        assert!(
            error.starts_with("genie cannot connect to 127.0.0.1."),
            "{error}"
        );
    }

    #[test]
    #[ignore = "network"]
    fn https_works_with_the_os_certificates() {
        let url = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes";
        let fetched = fetch(&Url::parse(url).unwrap(), 0, 4).unwrap();
        assert_eq!(fetched.bytes, b"chr1");
        assert!(fetched.size > 1_000);
    }
}
