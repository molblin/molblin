//! S13-03 / M4-03 protocol tests through the public transports.
use molblin_cli::mcp::transport::HttpServer;
use serde_json::{Value, json};
use std::{
    collections::BTreeSet,
    io::{BufRead, BufReader, Read, Write},
    net::{SocketAddr, TcpStream},
    process::{Child, ChildStdin, ChildStdout, Command, Stdio},
};

fn rpc(method: &str, params: Value) -> Value {
    json!({"jsonrpc":"2.0","method":method,"params":params,"id":"test"})
}
fn call(name: &str, args: Value) -> Value {
    rpc(
        "tools/call",
        json!({"name":format!("molblin_{name}"),"arguments":args}),
    )
}
fn initialized() -> Value {
    json!({"jsonrpc":"2.0","method":"notifications/initialized"})
}

struct StdioClient {
    child: Child,
    input: ChildStdin,
    output: BufReader<ChildStdout>,
}
impl StdioClient {
    fn new() -> Self {
        let mut child = Command::new(env!("CARGO_BIN_EXE_molblin"))
            .arg("mcp")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        let input = child.stdin.take().unwrap();
        let output = BufReader::new(child.stdout.take().unwrap());
        Self {
            child,
            input,
            output,
        }
    }
    fn reply(&mut self) -> Value {
        let mut line = String::new();
        assert_ne!(self.output.read_line(&mut line).unwrap(), 0);
        serde_json::from_str(&line).unwrap()
    }
    fn request(&mut self, r: Value) -> Value {
        writeln!(self.input, "{r}").unwrap();
        let reply = self.reply();
        assert_eq!(reply["id"], r["id"]);
        assert_eq!(reply["jsonrpc"], "2.0");
        reply
    }
    fn tool(&mut self, name: &str, args: Value) -> Value {
        let r = self.request(call(name, args));
        assert_eq!(r["result"]["isError"], false, "{r}");
        let result = &r["result"];
        assert_eq!(
            serde_json::from_str::<Value>(result["content"][0]["text"].as_str().unwrap()).unwrap(),
            result["structuredContent"]
        );
        result["structuredContent"].clone()
    }
    fn finish(mut self) {
        drop(self.input);
        assert!(self.child.wait().unwrap().success());
    }
}
const NAMES: [&str; 10] = [
    "parse_and_info",
    "validate",
    "standardize",
    "properties",
    "substructure_match",
    "screen_alerts",
    "similarity_search",
    "cluster_butina",
    "convert",
    "depict",
];

#[test]
fn stdio_lifecycle_and_tools() {
    let mut c = StdioClient::new();
    let init = c.request(rpc("initialize", json!({"protocolVersion":"2024-11-05"})));
    assert_eq!(init["result"]["protocolVersion"], "2024-11-05");
    assert_eq!(
        init["result"]["serverInfo"],
        json!({"name":"molblin","version":env!("CARGO_PKG_VERSION")})
    );
    assert_eq!(
        init["result"]["capabilities"],
        json!({"tools":{"listChanged":false}})
    );
    writeln!(c.input, "{}", initialized()).unwrap();
    assert_eq!(c.request(rpc("ping", json!({})))["result"], json!({}));
    let list = c.request(rpc("tools/list", json!({})));
    let catalog = list["result"]["tools"].as_array().unwrap();
    assert_eq!(catalog.len(), 10);
    let mut names = BTreeSet::new();
    for t in catalog {
        assert!(!t["description"].as_str().unwrap().is_empty());
        let s = &t["inputSchema"];
        assert_eq!(s["type"], "object");
        let props = s["properties"].as_object().unwrap();
        for key in s["required"].as_array().unwrap() {
            assert!(props.contains_key(key.as_str().unwrap()));
        }
        for p in props.values() {
            assert!(p["type"].is_string() || p["oneOf"].is_array());
        }
        names.insert(t["name"].as_str().unwrap().to_owned());
    }
    assert_eq!(
        names,
        NAMES.map(|n| format!("molblin_{n}")).into_iter().collect()
    );
    let mols = json!([{"id":42,"smiles":"CCO"},{"id":"bad","input":"C1"}]);
    let args = json!({"molecules":mols});
    let info = c.tool("parse_and_info", args.clone());
    assert_eq!(
        (info["succeeded"].as_u64(), info["failed"].as_u64()),
        (Some(1), Some(1))
    );
    assert_eq!(info["results"][0]["id"], "42");
    assert_eq!(info["results"][0]["formula"], "C2H6O");
    let bad = &info["results"][1];
    assert_eq!(bad["index"], 1);
    assert_eq!(bad["id"], "bad");
    assert_eq!(bad["ok"], false);
    assert!(
        bad["error"]
            .as_str()
            .unwrap()
            .to_lowercase()
            .contains("ring")
    );
    assert_eq!(
        c.tool("validate", args.clone())["results"][0]["is_valid"],
        true
    );
    assert!(
        c.tool("standardize", json!({"molecules":mols,"audit":true}))["results"][0]["audit"]
            .is_array()
    );
    assert!(c.tool("properties", args.clone())["results"][0]["qed"].is_number());
    let matches = c.tool(
        "substructure_match",
        json!({"smarts":"CO","molecules":mols}),
    );
    assert_eq!(matches["results"][0]["atom_indices"], json!([[1, 2]]));
    assert_eq!(
        c.tool("screen_alerts", args)["results"][0]["alert_count"],
        0
    );
    let lib = json!(["CCO", "C1", "CCO", "C"]);
    let hits = c.tool(
        "similarity_search",
        json!({"query":{"input":"CCO"},"library":lib,"top_k":2}),
    );
    assert_eq!(hits["failed"], 1);
    assert_eq!(hits["hits"][0]["index"], 0);
    assert_eq!(hits["hits"][1]["index"], 2);
    assert_eq!(hits["hits"][1]["similarity"], 1.0);
    let clusters = c.tool("cluster_butina", json!({"molecules":lib,"cutoff":0.0}));
    assert_eq!(clusters["cluster_count"], 2);
    assert_eq!(clusters["errors"][0]["index"], 1);
    assert!(
        clusters["clusters"]
            .as_array()
            .unwrap()
            .iter()
            .any(|v| v["size"] == 2 && v["member_indices"].as_array().unwrap().contains(&json!(2)))
    );
    let mol = c.tool(
        "convert",
        json!({"structures":mols,"to":"v3000","layout_2d":true}),
    )["results"][0]["output"]
        .clone();
    assert_eq!(
        c.tool("parse_and_info", json!({"molecules":[mol]}))["results"][0]["atom_count"],
        3
    );
    for target in ["rxn-v2000", "rxn-v3000"] {
        let block =
            c.tool("convert", json!({"structures":["C>>CO"],"to":target}))["results"][0]["output"]
                .clone();
        assert_eq!(
            block.as_str().unwrap().starts_with("$RXN V3000"),
            target == "rxn-v3000"
        );
        let converted = c.tool(
            "convert",
            json!({"structures":[{"rxn":block}],"to":"rxn-smi"}),
        );
        assert!(
            converted["results"][0]["output"]
                .as_str()
                .unwrap()
                .contains(">>")
        );
    }
    assert!(
        c.tool("depict", json!({"molecule":"CCO"}))["svg"]
            .as_str()
            .unwrap()
            .contains("<svg")
    );
    let grid=c.tool("depict",json!({"molecules":["CO","C1",{"id":"ethanol","smiles":"CCO"}],"highlight_smarts":"O","cols":2}));
    assert_eq!(grid["rendered_count"], 2);
    assert_eq!(grid["errors"][0]["index"], 1);
    let svg = grid["svg"].as_str().unwrap();
    assert!(svg.contains("ethanol"));
    assert!(svg.contains("#3cb4f0"));
    let png = c.request(call(
        "depict",
        json!({"reaction":"C>>CO","format":"png","dpi":72}),
    ));
    let payload = &png["result"]["structuredContent"];
    let image = &png["result"]["content"][1];
    assert_eq!(image["type"], "image");
    assert_eq!(image["mimeType"], "image/png");
    assert_eq!(image["data"], payload["png_base64"]);
    let data = image["data"].as_str().unwrap();
    let bytes = molblin::BitVector::from_base64(
        payload["byte_length"].as_u64().unwrap() as usize * 8,
        data,
    )
    .unwrap();
    assert!(bytes.to_hex().starts_with("89504e470d0a1a0a"));
    c.finish();
}

#[test]
fn stdio_errors_recover() {
    let mut c = StdioClient::new();
    writeln!(c.input, "\n{{broken").unwrap();
    assert_eq!(c.reply()["error"]["code"], -32700);
    for (request, code) in [
        (json!({"id":"test","method":"ping"}), -32600),
        (json!({"jsonrpc":"2.0","id":"test"}), -32600),
        (rpc("absent", json!({})), -32601),
        (rpc("ping", json!([])), -32602),
        (call("unknown", json!({})), -32602),
        (call("validate", json!([])), -32602),
    ] {
        assert_eq!(c.request(request)["error"]["code"], code);
    }
    for (name, args) in [
        (
            "substructure_match",
            json!({"molecules":["C"],"smarts":"["}),
        ),
        (
            "similarity_search",
            json!({"library":[],"query":"C","bits":0}),
        ),
        ("convert", json!({"to":"bad","structures":[]})),
        ("depict", json!({"molecule":"C1"})),
        ("depict", json!({"molecule":"C","reaction":"C>>CO"})),
        ("properties", json!({})),
        ("properties", json!({"molecules":[null,{"id":"missing"}]})),
    ] {
        let r = c.request(call(name, args));
        assert_eq!(r["result"]["isError"], true, "{r}");
    }
    assert_eq!(c.request(rpc("ping", json!({})))["result"], json!({}));
    c.finish();
}

struct Reply {
    head: String,
    body: String,
}
fn http(addr: SocketAddr, method: &str, path: &str, headers: &str, body: &str) -> Reply {
    let mut stream = TcpStream::connect(addr).unwrap();
    write!(
        stream,
        "{method} {path} HTTP/1.1\r\nHost: {addr}\r\n{headers}\r\n{body}"
    )
    .unwrap();
    let mut reply = String::new();
    stream.read_to_string(&mut reply).unwrap();
    let (head, body) = reply.split_once("\r\n\r\n").unwrap();
    assert!(head.contains("Connection: close"));
    assert!(
        head.lines()
            .any(|s| s == format!("Content-Length: {}", body.len()))
    );
    Reply {
        head: head.into(),
        body: body.into(),
    }
}
#[test]
fn http_session_lifecycle() {
    let server = HttpServer::bind("127.0.0.1:0").unwrap().spawn().unwrap();
    let addr = server.local_addr();
    let post = |path: &str, r: Value, session: &str| {
        let body = r.to_string();
        http(
            addr,
            "POST",
            path,
            &format!("Content-Length: {}\r\n{session}", body.len()),
            &body,
        )
    };
    let init = post(
        "/mcp/?x=1",
        rpc("initialize", json!({"protocolVersion":"future"})),
        "",
    );
    assert!(init.head.starts_with("HTTP/1.1 200 OK"));
    assert_eq!(
        serde_json::from_str::<Value>(&init.body).unwrap()["result"]["protocolVersion"],
        "2025-03-26"
    );
    let id = init
        .head
        .lines()
        .find(|s| s.starts_with("Mcp-Session-Id: "))
        .unwrap();
    let session = format!("{id}\r\n");
    let notify = post("/mcp", initialized(), &session);
    assert!(notify.head.contains("202 Accepted"));
    assert!(notify.body.is_empty());
    let list = post("/mcp", rpc("tools/list", json!({})), &session);
    assert!(list.head.contains(id));
    assert_eq!(
        serde_json::from_str::<Value>(&list.body).unwrap()["result"]["tools"]
            .as_array()
            .unwrap()
            .len(),
        10
    );
    let props = post(
        "/mcp",
        call("properties", json!({"molecules":["CC","C1"]})),
        &session,
    );
    assert_eq!(
        serde_json::from_str::<Value>(&props.body).unwrap()["result"]["structuredContent"]["failed"],
        1
    );
    assert!(
        http(addr, "DELETE", "/mcp", &session, "")
            .head
            .contains("200 OK")
    );
    assert!(
        post("/mcp", initialized(), &session)
            .head
            .contains("404 Not Found")
    );
    assert!(
        http(addr, "DELETE", "/mcp", "", "")
            .head
            .contains("404 Not Found")
    );
    assert!(
        http(addr, "POST", "/unknown", "", "")
            .head
            .contains("404 Not Found")
    );
    let get = http(addr, "GET", "/mcp", "", "");
    assert!(get.head.contains("405 Method Not Allowed"));
    assert!(get.head.contains("Allow: POST, DELETE"));
    assert!(
        http(addr, "POST", "/mcp", "", "")
            .head
            .contains("411 Length Required")
    );
    assert!(
        http(addr, "POST", "/mcp", "Content-Length: 16777217\r\n", "")
            .head
            .contains("413 Payload Too Large")
    );
    server.shutdown().unwrap();
}
