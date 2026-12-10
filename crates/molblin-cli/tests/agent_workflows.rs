//! M4-04. Exercise the public batch interfaces as an agent would, joining
//! descriptor and search results back to the submitted structures by record ID.
use molblin_cli::mcp::transport::HttpServer;
use serde_json::{Value, json};
use std::{
    io::{BufRead, BufReader, Read, Write},
    net::{SocketAddr, TcpStream},
    process::{Command, Stdio},
};

const BIN: &str = env!("CARGO_BIN_EXE_molblin");
const IBU: &str = "CC(C)Cc1ccc(C(C)C(=O)O)cc1";
const HOMOLOG: &str = "CCC(C)Cc1ccc(C(C)C(=O)O)cc1";
const CAFFEINE: &str = "Cn1c(=O)c2c(ncn2C)n(C)c1=O";
const MIN_QED: f64 = 0.4;
const SCAFFOLD: &str = "cC(C)C(=O)O";

fn record(id: &str, smiles: &str) -> Value {
    json!({"id":id,"smiles":smiles})
}
fn array(v: &Value) -> &[Value] {
    v.as_array().unwrap()
}
fn string(v: &Value) -> &str {
    v.as_str().unwrap()
}
fn by_id<'a>(rows: &'a [Value], id: &Value) -> &'a Value {
    rows.iter().find(|r| r["id"] == *id).unwrap()
}
fn jsonl(rows: &[Value]) -> String {
    rows.iter().map(|r| format!("{r}\n")).collect()
}
fn cli(args: &[&str], input: &str, code: i32) -> Vec<u8> {
    let mut child = Command::new(BIN)
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    std::thread::scope(|scope| {
        scope.spawn(move || stdin.write_all(input.as_bytes()).unwrap());
        let out = child.wait_with_output().unwrap();
        assert_eq!(
            out.status.code(),
            Some(code),
            "{args:?}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        out.stdout
    })
}

fn rpc(method: &str, params: Value) -> Value {
    use std::sync::atomic::{AtomicUsize, Ordering};
    static NEXT_ID: AtomicUsize = AtomicUsize::new(1);
    let id = NEXT_ID.fetch_add(1, Ordering::Relaxed);
    json!({"jsonrpc":"2.0","id":id,"method":method,"params":params})
}

enum Surface<'a> {
    Cli,
    Mcp(&'a mut dyn FnMut(Value) -> Value),
}
impl Surface<'_> {
    fn tool(&mut self, name: &str, args: Value) -> Value {
        let Self::Mcp(send) = self else {
            unreachable!()
        };
        let reply = send(rpc(
            "tools/call",
            json!({"name":format!("molblin_{name}"),"arguments":args}),
        ));
        assert_eq!(reply["result"]["isError"], false, "{reply}");
        reply["result"].clone()
    }

    fn rows(
        &mut self,
        cmd: &[&str],
        tool: &str,
        options: Value,
        records: &[Value],
        code: i32,
    ) -> Vec<Value> {
        match self {
            Self::Cli => {
                // Exercise the SDF reader with a real multi-record stream.
                let input = if records[0]["molblock"].is_string() {
                    records
                        .iter()
                        .map(|r| format!("{}$$$$\n", string(&r["molblock"])))
                        .collect()
                } else {
                    jsonl(records)
                };
                let out = cli(cmd, &input, code);
                String::from_utf8(out)
                    .unwrap()
                    .lines()
                    .map(|line| serde_json::from_str(line).unwrap())
                    .collect()
            }
            Self::Mcp(_) => {
                let (input, output) = match tool {
                    "similarity_search" => ("library", "hits"),
                    "cluster_butina" => ("molecules", "clusters"),
                    _ => ("molecules", "results"),
                };
                let mut args = options;
                args[input] = json!(records);
                let payload = &self.tool(tool, args)["structuredContent"];
                assert_eq!(payload["total"], records.len());
                let failed = usize::from(code == 2);
                assert_eq!(payload["failed"], failed, "{payload}");
                assert_eq!(payload["succeeded"], records.len() - failed);
                array(&payload[output]).to_vec()
            }
        }
    }

    fn grid(&mut self, cells: &[Value], scaffold: bool) {
        let (flag, key, pattern, color) = if scaffold {
            (
                "--highlight-smarts",
                "highlight_smarts",
                SCAFFOLD,
                "#3cb4f0",
            )
        } else {
            ("--highlight-alerts", "highlight_alerts", "all", "#ff8c3c")
        };
        for format in ["svg", "png"] {
            let bytes = match self {
                Self::Cli => cli(
                    &[
                        "depict", "--grid", flag, pattern, "--dpi", "72", "--format", format,
                    ],
                    &jsonl(cells),
                    0,
                ),
                Self::Mcp(_) => {
                    let reply = self.tool(
                        "depict",
                        json!({"molecules":cells,"grid":true,key:pattern,"dpi":72,"format":format}),
                    );
                    let data = &reply["structuredContent"];
                    assert_eq!(data["rendered_count"], cells.len(), "{data}");
                    if format == "svg" {
                        string(&data["svg"]).as_bytes().to_vec()
                    } else {
                        let block = array(&reply["content"])
                            .iter()
                            .find(|b| b["type"] == "image")
                            .unwrap();
                        assert_eq!(block["mimeType"], "image/png");
                        assert_eq!(block["data"], data["png_base64"]);
                        let len = data["byte_length"].as_u64().unwrap() as usize;
                        let decoded =
                            molblin::BitVector::from_base64(len * 8, string(&block["data"]))
                                .unwrap();
                        decoded
                            .words()
                            .iter()
                            .flat_map(|w| w.to_le_bytes())
                            .take(len)
                            .collect()
                    }
                }
            };
            if format == "png" {
                check_png(&bytes);
            } else {
                let svg = String::from_utf8(bytes).unwrap();
                assert!(svg.contains("<svg ") && svg.trim_end().ends_with("</svg>"));
                assert!(
                    svg.lines()
                        .any(|l| l.contains("<circle ") && l.contains(color))
                );
                for cell in cells {
                    assert!(
                        svg.contains(string(&cell["id"])),
                        "missing caption {}",
                        cell["id"]
                    );
                }
            }
        }
    }
}

fn check_png(bytes: &[u8]) {
    fn number(bytes: &[u8]) -> u32 {
        u32::from_be_bytes(bytes[..4].try_into().unwrap())
    }
    assert_eq!(&bytes[..8], b"\x89PNG\r\n\x1a\n");
    assert_eq!(&bytes[12..16], b"IHDR");
    assert_eq!(number(&bytes[8..]), 13);
    assert!(number(&bytes[16..]) > 0 && number(&bytes[20..]) > 0);
    let mut chunks = &bytes[8..];
    let mut physical = false;
    while !chunks.is_empty() {
        let len = number(chunks) as usize;
        if &chunks[4..8] == b"pHYs" {
            assert_eq!(len, 9);
            assert_eq!(
                (number(&chunks[8..]), number(&chunks[12..]), chunks[16]),
                (2835, 2835, 1)
            );
            physical = true;
        }
        chunks = &chunks[12 + len..];
    }
    assert!(physical, "missing 72 DPI pHYs chunk");
}

fn hit_list() -> Vec<Value> {
    vec![
        record("ibu", "[Na+].CC(C)Cc1ccc(C(C)C(=O)[O-])cc1"),
        record("overflow", "C(C)(C)(C)(C)C"),
        record("homolog", HOMOLOG),
        record("caffeine", &format!("{CAFFEINE}.O")),
        record("catechol", "Oc1ccccc1O"),
        record("rhodanine", "O=C1NC(=S)SC1=Cc1ccccc1"),
        record("nitro", "c1ccccc1C[N+](=O)[O-]"),
        record("pyridone", "O=c1cccc[nH]1"),
        record("wax", &"C".repeat(40)),
        record("methane", "C"),
    ]
}

fn triage(surface: &mut Surface, corpus: &[Value]) -> Value {
    // FR-3.1.1.1 / FR-3.1.1.2. Keep valid neighbors around the error.
    let validated = surface.rows(&["validate"], "validate", json!({}), corpus, 2);
    assert_eq!(validated.len(), corpus.len());
    let mut valid = vec![];
    for (row, input) in validated.iter().zip(corpus) {
        assert_eq!(row["id"], input["id"]);
        if row["id"] == "overflow" {
            assert_eq!(row["is_valid"], false);
            assert_eq!(row["ok"], false);
            assert!(
                array(&row["diagnostics"])
                    .iter()
                    .any(|d| d["code"] == "valence_overflow"
                        && d["severity"] == "error"
                        && d["target"] == json!([{"Atom":0}])
                        && !string(&d["message"]).is_empty())
            );
        } else {
            assert_eq!(row["is_valid"], true, "{row}");
            valid.push(input.clone());
        }
    }
    let standardized = surface.rows(
        &["standardize", "--audit"],
        "standardize",
        json!({"audit":true}),
        &valid,
        0,
    );
    assert_eq!(standardized.len(), valid.len());
    let mut parents = vec![];
    for row in standardized {
        let smiles = string(&row["smiles"]);
        assert!(!smiles.is_empty() && !smiles.contains('.'));
        let audit = array(&row["audit"]);
        assert_eq!(audit.last().unwrap()["after_smiles"], smiles);
        if row["id"] == "ibu" || row["id"] == "caffeine" {
            assert!(
                audit
                    .iter()
                    .any(|s| s["kind"] == "LargestFragment" && s["changed"] == true)
            );
        }
        if row["id"] == "ibu" {
            assert!(
                audit
                    .iter()
                    .any(|s| s["kind"] == "Uncharge" && s["changed"] == true)
            );
            assert_eq!(smiles, "CC(C)Cc1ccc(cc1)C(C)C(=O)O");
        }
        parents.push(record(string(&row["id"]), smiles));
    }

    let profiles = surface.rows(&["props"], "properties", json!({}), &parents, 0);
    assert_eq!(profiles.len(), parents.len());
    let mut hits = vec![];
    for p in profiles {
        let mw = p["formula"]["molecular_weight"].as_f64().unwrap();
        let logp = p["crippen"]["logp"].as_f64().unwrap();
        assert!(mw > 0.0 && logp.is_finite() && p["tpsa"].as_f64().unwrap() >= 0.0);
        assert!(p["descriptors"]["num_hbd"].is_u64() && p["descriptors"]["num_hba"].is_u64());
        assert!(p["drug_likeness"]["veber"]["passed"].is_boolean());
        let ro5 = p["drug_likeness"]["lipinski"]["passed"].as_bool().unwrap();
        let qed = p["qed"].as_f64().unwrap();
        assert!((0.0..=1.0).contains(&qed));
        if p["id"] == "wax" {
            assert!(mw > 500.0 && logp > 5.0 && !ro5);
        }
        if p["id"] == "methane" {
            assert!(ro5 && qed < MIN_QED);
        }
        if ro5 && qed >= MIN_QED {
            hits.push(by_id(&parents, &p["id"]).clone());
        }
    }
    assert_eq!(hits.len(), parents.len() - 2);
    let screened = surface.rows(
        &["alerts", "--catalog", "all"],
        "screen_alerts",
        json!({"catalogs":["all"]}),
        &hits,
        0,
    );
    assert_eq!(screened.len(), hits.len());
    let mut clean = vec![];
    let mut cells = vec![];
    let mut rules = json!({});
    for row in screened {
        let id = string(&row["id"]);
        let alerts = array(&row["alerts"]);
        let expected: &[(&str, &str)] = match id {
            "catechol" => &[
                ("PAINS_B", "catechol_A(92)"),
                ("BRENK", "catechol"),
                ("NIH", "ortho_hydroquinone"),
            ],
            "rhodanine" => &[("PAINS_A", "ene_rhod_A(235)"), ("NIH", "rhodanine")],
            "nitro" => &[("BRENK", "nitro_group")],
            _ => &[],
        };
        assert_eq!(row["alert_count"], alerts.len());
        assert_eq!(alerts.is_empty(), expected.is_empty(), "{id}");
        for &(catalog, rule) in expected {
            assert!(
                alerts
                    .iter()
                    .any(|a| a["catalog"] == catalog && a["rule_id"] == rule)
            );
        }
        for a in alerts {
            for key in ["description", "smarts", "rule_id"] {
                assert!(!string(&a[key]).is_empty());
            }
            for key in ["atom_indices", "bond_indices"] {
                assert!(!array(&a[key]).is_empty());
            }
        }
        rules[id] = json!(
            alerts
                .iter()
                .map(|a| (&a["catalog"], &a["rule_id"]))
                .collect::<Vec<_>>()
        );
        let mol = by_id(&hits, &row["id"]);
        if alerts.is_empty() {
            clean.push(mol.clone());
        } else {
            cells.push(record(
                &format!("{id} {} alerts", alerts.len()),
                string(&mol["smiles"]),
            ));
        }
    }
    let clusters = surface.rows(
        &["cluster", "--fp", "ecfp4", "--cutoff", "0.5"],
        "cluster_butina",
        json!({"fingerprint":"ecfp4","cutoff":0.5}),
        &clean,
        0,
    );
    let mut groups = vec![];
    for cluster in clusters {
        let mut members: Vec<&str> = array(&cluster["member_ids"]).iter().map(string).collect();
        members.sort();
        let centroid = string(&cluster["centroid_id"]);
        cells.push(record(
            &format!("{centroid} n={}", members.len()),
            string(&cluster["centroid_smiles"]),
        ));
        groups.push(json!(members));
    }
    groups.sort_by_key(Value::to_string);
    assert_eq!(
        json!(groups),
        json!([["caffeine"], ["homolog", "ibu"], ["pyridone"]])
    );
    surface.grid(&cells, false);
    json!({"parents":parents,"hits":hits,"rules":rules,"groups":groups})
}

fn sar(surface: &mut Surface) -> Value {
    let library = vec![
        record("naproxen", "COc1ccc2cc(C(C)C(=O)O)ccc2c1"),
        record("caffeine", CAFFEINE),
        record("broken", "C1"),
        record("ibu", IBU),
        record("homolog", HOMOLOG),
        record("phenyl", "CC(c1ccccc1)C(=O)O"),
        record("cyclohexanol", "OC1CCCCC1"),
    ];
    let matches = surface.rows(
        &["match", SCAFFOLD, "--unique"],
        "substructure_match",
        json!({"smarts":SCAFFOLD,"unique":true}),
        &library,
        2,
    );
    assert_eq!(matches.len(), library.len());
    let mut matched = vec![];
    for (m, input) in matches.iter().zip(&library) {
        assert_eq!(m["id"], input["id"]);
        if m["id"] == "broken" {
            assert_eq!(m["ok"], false);
            assert!(string(&m["error"]).to_lowercase().contains("ring"));
            continue;
        }
        let expected = matches!(string(&m["id"]), "ibu" | "homolog" | "phenyl" | "naproxen");
        assert_eq!(m["matched"], expected);
        if expected {
            for key in ["atom_indices", "bond_indices"] {
                assert!(!array(&m[key][0]).is_empty());
            }
            matched.push(input.clone());
        }
    }
    let ranked = surface.rows(
        &[
            "sim",
            "--query",
            IBU,
            "--fp",
            "ecfp4",
            "--metric",
            "tanimoto",
            "--top-k",
            "3",
            "--threshold",
            "0.4",
        ],
        "similarity_search",
        json!({"query":IBU,"fingerprint":"ecfp4","metric":"tanimoto","top_k":3,"threshold":0.4}),
        &matched,
        0,
    );
    let mut scores = vec![];
    let mut cells = vec![];
    assert_eq!(ranked.len(), 3);
    for (r, id) in ranked.iter().zip(["ibu", "homolog", "phenyl"]) {
        assert_eq!(r["id"], id);
        let score = r["similarity"].as_f64().unwrap();
        scores.push(score);
        cells.push(record(
            &format!("{id} {score:.3}"),
            string(&by_id(&matched, &r["id"])["smiles"]),
        ));
    }
    assert_eq!(scores[0], 1.0);
    assert!(scores.windows(2).all(|p| p[0] > p[1] && p[1] >= 0.4));
    surface.grid(&cells, true);
    json!({"matched":matched,"ranking":cells,"scores":scores})
}

#[test]
fn hit_list_triage_cli_and_stdio() {
    let smiles = hit_list();
    let sdf = String::from_utf8(cli(&["convert", "--format", "sdf"], &jsonl(&smiles), 0)).unwrap();
    let blocks: Vec<_> = sdf
        .split_terminator("$$$$\n")
        .map(|block| json!({"id":block.lines().next().unwrap(),"molblock":block}))
        .collect();
    assert_eq!(blocks.len(), smiles.len());
    let mut child = Command::new(BIN)
        .arg("mcp")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let mut stdout = BufReader::new(child.stdout.take().unwrap());
    let mut send = |request: Value| {
        writeln!(stdin, "{request}").unwrap();
        if request.get("id").is_none() {
            return Value::Null;
        }
        let mut line = String::new();
        stdout.read_line(&mut line).unwrap();
        serde_json::from_str(&line).unwrap()
    };
    initialize(&mut send);
    let expected = triage(&mut Surface::Cli, &smiles);
    for corpus in [&smiles, &blocks] {
        assert_eq!(triage(&mut Surface::Mcp(&mut send), corpus), expected);
    }
    assert_eq!(triage(&mut Surface::Cli, &blocks), expected);
    drop(stdin);
    assert!(child.wait().unwrap().success());
}

fn initialize(send: &mut impl FnMut(Value) -> Value) {
    let init = send(rpc(
        "initialize",
        json!({"protocolVersion":"2025-03-26","capabilities":{},"clientInfo":{"name":"workflow","version":"1"}}),
    ));
    assert_eq!(init["result"]["protocolVersion"], "2025-03-26");
    send(json!({"jsonrpc":"2.0","method":"notifications/initialized"}));
}

fn http_post(addr: SocketAddr, session: &mut String, request: Value) -> Value {
    let body = request.to_string();
    let mut stream = TcpStream::connect(addr).unwrap();
    write!(stream,"POST /mcp HTTP/1.1\r\nHost: {addr}\r\nContent-Type: application/json\r\nAccept: application/json, text/event-stream\r\n{session}Content-Length: {}\r\n\r\n{body}",body.len()).unwrap();
    let mut response = String::new();
    stream.read_to_string(&mut response).unwrap();
    let (headers, body) = response.split_once("\r\n\r\n").unwrap();
    if request.get("id").is_none() {
        assert!(headers.starts_with("HTTP/1.1 202"));
        return Value::Null;
    }
    assert!(headers.starts_with("HTTP/1.1 200"), "{headers}");
    if session.is_empty() {
        let id = headers
            .lines()
            .find(|l| l.starts_with("Mcp-Session-Id: "))
            .unwrap();
        *session = format!("{id}\r\n");
    }
    serde_json::from_str(body).unwrap()
}

#[test]
fn sar_expansion_cli_and_streamable_http() {
    let expected = sar(&mut Surface::Cli);
    let server = HttpServer::bind("127.0.0.1:0").unwrap().spawn().unwrap();
    let mut session = String::new();
    let mut send = |request| http_post(server.local_addr(), &mut session, request);
    initialize(&mut send);
    assert_eq!(sar(&mut Surface::Mcp(&mut send)), expected);
    server.shutdown().unwrap();
}
