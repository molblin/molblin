use super::protocol;
use serde_json::Value;
use std::{
    collections::HashSet,
    io::{self, BufRead, BufReader, Read, Write},
    net::{SocketAddr, TcpListener, TcpStream, ToSocketAddrs},
    sync::{
        Arc, Mutex,
        atomic::{AtomicBool, AtomicU64, Ordering},
    },
    thread::{self, JoinHandle},
    time::{Duration, SystemTime, UNIX_EPOCH},
};

pub fn serve_stdio<R: BufRead, W: Write>(mut reader: R, mut writer: W) -> io::Result<()> {
    let mut line = Vec::new();
    loop {
        line.clear();
        if reader.read_until(b'\n', &mut line)? == 0 {
            return Ok(());
        }
        if line.iter().all(u8::is_ascii_whitespace) {
            continue;
        }
        let response = match serde_json::from_slice(&line) {
            Ok(request) => protocol::dispatch(&request),
            Err(_) => Some(protocol::parse_error()),
        };
        if let Some(response) = response {
            serde_json::to_writer(&mut writer, &response)?;
            writer.write_all(b"\n")?;
            writer.flush()?;
        }
    }
}

pub struct HttpServer {
    listener: TcpListener,
    stop: Arc<AtomicBool>,
}
pub struct RunningServer {
    addr: SocketAddr,
    stop: Arc<AtomicBool>,
    worker: Option<JoinHandle<io::Result<()>>>,
}
impl HttpServer {
    pub fn bind(addr: impl ToSocketAddrs) -> io::Result<Self> {
        Ok(Self {
            listener: TcpListener::bind(addr)?,
            stop: Arc::default(),
        })
    }
    pub fn local_addr(&self) -> io::Result<SocketAddr> {
        self.listener.local_addr()
    }
    pub fn spawn(self) -> io::Result<RunningServer> {
        let addr = self.local_addr()?;
        let stop = self.stop.clone();
        let worker = thread::Builder::new().spawn(move || self.run())?;
        Ok(RunningServer {
            addr,
            stop,
            worker: Some(worker),
        })
    }
    pub fn run(self) -> io::Result<()> {
        self.listener.set_nonblocking(true)?;
        let sessions = Arc::new(Mutex::new(HashSet::new()));
        thread::scope(|scope| {
            let mut workers: Vec<thread::ScopedJoinHandle<'_, ()>> = Vec::new();
            loop {
                if self.stop.load(Ordering::Acquire) {
                    break;
                }
                let stream = match self.listener.accept() {
                    Ok((stream, _)) => {
                        stream.set_nonblocking(false)?;
                        stream
                    }
                    Err(e) if e.kind() == io::ErrorKind::WouldBlock => {
                        thread::sleep(Duration::from_millis(10));
                        continue;
                    }
                    Err(e) => return Err(e),
                };
                if self.stop.load(Ordering::Acquire) {
                    break;
                }
                workers.retain(|w| !w.is_finished());
                if workers.len() >= 64 {
                    let _ = respond(&stream, "503 Service Unavailable", "", "", None);
                    continue;
                }
                let sessions = sessions.clone();
                workers.push(scope.spawn(move || {
                    let _ = serve_http(stream, &sessions);
                }));
            }
            Ok(())
        })
    }
}
impl RunningServer {
    pub fn local_addr(&self) -> SocketAddr {
        self.addr
    }
    pub fn shutdown(mut self) -> io::Result<()> {
        self.stop_and_join()
    }
    fn stop_and_join(&mut self) -> io::Result<()> {
        if let Some(worker) = self.worker.take() {
            self.stop.store(true, Ordering::Release);
            let _ = TcpStream::connect(self.addr);
            worker
                .join()
                .map_err(|_| io::Error::other("HTTP server thread panicked"))??;
        }
        Ok(())
    }
}
impl Drop for RunningServer {
    fn drop(&mut self) {
        let _ = self.stop_and_join();
    }
}
const MAX_BODY: usize = 16 * 1024 * 1024;
const MAX_HEAD: u64 = 32 * 1024;
static NEXT_SESSION: AtomicU64 = AtomicU64::new(1);

fn serve_http(stream: TcpStream, sessions: &Mutex<HashSet<String>>) -> io::Result<()> {
    stream.set_read_timeout(Some(Duration::from_secs(5)))?;
    stream.set_write_timeout(Some(Duration::from_secs(5)))?;
    let mut reader = BufReader::new(&stream);
    let empty = |status| respond(&stream, status, "", "", None);
    let mut head = (&mut reader).take(MAX_HEAD);
    let mut line = String::new();
    head.read_line(&mut line)?;
    let mut fields = line.split_ascii_whitespace();
    let (Some(method), Some(path), Some("HTTP/1.1"), None) =
        (fields.next(), fields.next(), fields.next(), fields.next())
    else {
        return empty("400 Bad Request");
    };
    if !matches!(path.split('?').next(), Some("/mcp" | "/mcp/")) {
        return empty("404 Not Found");
    }
    if !matches!(method, "POST" | "DELETE") {
        return respond(
            &stream,
            "405 Method Not Allowed",
            "Allow: POST, DELETE\r\n",
            "",
            None,
        );
    }
    let mut length = None;
    let mut session = None;
    let mut header = String::new();
    loop {
        header.clear();
        if head.read_line(&mut header)? == 0 || !header.ends_with('\n') {
            return empty("400 Bad Request");
        }
        let header = header.trim_end_matches(['\r', '\n']);
        if header.is_empty() {
            break;
        }
        let Some((name, value)) = header.split_once(':') else {
            return empty("400 Bad Request");
        };
        let value = value.trim();
        if name.eq_ignore_ascii_case("content-length") {
            let Ok(n) = value.parse::<usize>() else {
                return empty("400 Bad Request");
            };
            if length.replace(n).is_some() {
                return empty("400 Bad Request");
            }
        } else if name.eq_ignore_ascii_case("mcp-session-id") {
            if !value.bytes().all(|b| b.is_ascii_graphic())
                || session.replace(value.to_owned()).is_some()
            {
                return empty("400 Bad Request");
            }
        } else if name.eq_ignore_ascii_case("transfer-encoding") {
            return empty("411 Length Required");
        } else if name.eq_ignore_ascii_case("origin") {
            let local = stream.local_addr()?;
            if value != format!("http://{local}")
                && value != format!("http://localhost:{}", local.port())
            {
                return empty("403 Forbidden");
            }
        }
    }
    if method == "DELETE" {
        let found = session.is_some_and(|id| {
            sessions
                .lock()
                .unwrap_or_else(|e| e.into_inner())
                .remove(&id)
        });
        return empty(if found { "200 OK" } else { "404 Not Found" });
    }
    let Some(n) = length else {
        return empty("411 Length Required");
    };
    if n > MAX_BODY {
        return empty("413 Payload Too Large");
    }
    let mut body = vec![0; n];
    if reader.read_exact(&mut body).is_err() {
        return empty("400 Bad Request");
    }
    let request = serde_json::from_slice::<Value>(&body);
    let initialize = request
        .as_ref()
        .is_ok_and(|v| v["method"] == "initialize" && v.get("id").is_some());
    if !initialize
        && session.as_ref().is_some_and(|id| {
            !sessions
                .lock()
                .unwrap_or_else(|e| e.into_inner())
                .contains(id)
        })
    {
        return empty("404 Not Found");
    }
    let Some(reply) = request.map_or_else(
        |_| Some(protocol::parse_error()),
        |v| protocol::dispatch(&v),
    ) else {
        return empty("202 Accepted");
    };
    if initialize && reply.get("result").is_some() {
        let stamp = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap_or_default()
            .as_nanos();
        let id = format!(
            "{stamp:x}-{:x}-{:x}",
            std::process::id(),
            NEXT_SESSION.fetch_add(1, Ordering::Relaxed)
        );
        sessions
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .insert(id.clone());
        session = Some(id);
    }
    respond(
        &stream,
        "200 OK",
        "Content-Type: application/json\r\n",
        &reply.to_string(),
        session.as_deref(),
    )
}

fn respond(
    mut stream: &TcpStream,
    status: &str,
    headers: &str,
    body: &str,
    session: Option<&str>,
) -> io::Result<()> {
    write!(
        stream,
        "HTTP/1.1 {status}\r\n{headers}Connection: close\r\nContent-Length: {}\r\n",
        body.len()
    )?;
    if let Some(id) = session {
        write!(stream, "Mcp-Session-Id: {id}\r\n")?;
    }
    write!(stream, "\r\n{body}")
}
