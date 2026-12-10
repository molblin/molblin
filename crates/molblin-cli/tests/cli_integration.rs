//! Process-level contracts for S13-02 (M4-02), including pipe and file boundaries.
use serde_json::{Value, json};
use std::{
    fs,
    io::{BufRead, BufReader, Write},
    path::PathBuf,
    process::{Command, Output, Stdio},
    sync::atomic::{AtomicUsize, Ordering},
};

fn binary() -> Command {
    Command::new(env!("CARGO_BIN_EXE_molblin"))
}
fn run(args: &[&str], stdin: &str, code: i32) -> Output {
    let mut child = binary()
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(stdin.as_bytes())
        .unwrap();
    let output = child.wait_with_output().unwrap();
    assert_eq!(
        output.status.code(),
        Some(code),
        "{args:?}\n{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    output
}
fn text(args: &[&str], stdin: &str, code: i32) -> String {
    String::from_utf8(run(args, stdin, code).stdout).unwrap()
}
fn rows(args: &[&str], stdin: &str, code: i32) -> Vec<Value> {
    text(args, stdin, code)
        .lines()
        .map(|line| serde_json::from_str(line).unwrap())
        .collect()
}
struct Files(PathBuf);
impl Files {
    fn new() -> Self {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let path = std::env::temp_dir().join(format!(
            "molblin-cli-test-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }
    fn write(&self, name: &str, content: &str) -> String {
        let path = self.0.join(name);
        fs::write(&path, content).unwrap();
        path.to_str().unwrap().to_owned()
    }
}
impl Drop for Files {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn smiles_files_pipes_and_global_indices() {
    let files = Files::new();
    let path = files.write("library.smiles", "# comment\n\nCC ethane\nF fluorine\n");
    let r = rows(&["info", "N", &path, "-", "C"], "CCO\tethyl alcohol\n", 0);
    assert_eq!(r.len(), 5);
    for (i, row) in r.iter().enumerate() {
        assert_eq!(row["index"], i);
        assert_eq!(row["ok"], true)
    }
    assert_eq!(r[1]["id"], "ethane");
    assert_eq!(r[3]["id"], "ethyl alcohol");
    assert_eq!(r[3]["formula"], "C2H6O");
    assert_eq!(r[3]["atom_count"], 3);
    assert_eq!(r[3]["bond_count"], 2);
    assert!((r[3]["exact_mass"].as_f64().unwrap() - 46.04186).abs() < 0.0001);
    let r = rows(&["info", "c1ccccc1", "F/C=C/F", "N[C@@](Br)(O)C"], "", 0);
    assert_eq!(r[0]["aromatic_ring_count"], 1);
    assert_eq!(r[0]["ring_count"], 1);
    assert_eq!(r[1]["stereocenters"]["double_bonds"][0]["descriptor"], "E");
    assert_eq!(r[2]["stereocenters"]["tetrahedral"][0]["descriptor"], "R");
}

#[test]
fn streams_before_eof() {
    let mut child = binary()
        .args(["info", "--input-format", "smi"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    writeln!(stdin, "CC first").unwrap();
    let mut reader = BufReader::new(child.stdout.take().unwrap());
    let mut line = String::new();
    reader.read_line(&mut line).unwrap();
    assert_eq!(serde_json::from_str::<Value>(&line).unwrap()["id"], "first");
    writeln!(stdin, "C second").unwrap();
    drop(stdin);
    assert!(child.wait().unwrap().success());
}

#[test]
fn resilient_and_strict_array_errors() {
    let data = "C one\nbad two\nN three\n";
    for (strict, code, n) in [(false, 2, 3), (true, 1, 2)] {
        let mut args = vec!["--format", "json", "info"];
        if strict {
            args.push("--strict")
        }
        let result: Vec<Value> = serde_json::from_str(&text(&args, data, code)).unwrap();
        assert_eq!(result.len(), n);
        assert_eq!(result[1]["id"], "two");
        assert_eq!(result[1]["ok"], false);
        assert_eq!(result[1]["input"], "bad");
        assert!(result[1]["error"].is_string());
    }
    let out = run(&["convert"], data, 2);
    assert_eq!(out.stdout, b"C\tone\nN\tthree\n");
    assert!(String::from_utf8(out.stderr).unwrap().contains("record 1"));
}

#[test]
fn json_inputs_and_delimited_escaping() {
    let files = Files::new();
    let path=files.write("input.jsonl","garbage\n{\"id\":\"with,\\\"quote\\\"\",\"input\":\"C\"}\n{\"name\":\"third\",\"smiles\":\"[Na+]\"}\n");
    let csv = text(&["info", "--format", "csv", &path], "", 2);
    assert!(csv.starts_with("index,id,input,ok,error,"));
    assert!(csv.contains("\r\n0,,garbage,false,"));
    assert!(csv.contains("1,\"with,\"\"quote\"\"\",C,true,"));
    let r = rows(
        &["info"],
        " [\n{\"smiles\":\"C\"},{\"id\":7},{\"input\":\"N\"}]\n",
        2,
    );
    assert_eq!(r.len(), 3);
    assert_eq!(r[1]["id"], "7");
    assert_eq!(r[2]["ok"], true);
    let r = rows(&["info"], "{\n \"smiles\": \"C\"\n}\n", 0);
    assert_eq!(r[0]["atom_count"], 1);
    let tsv = text(&["info", "--format", "tsv", &path], "", 2);
    assert!(tsv.contains("\n0\t\tgarbage\tfalse\t"));
    assert_eq!(rows(&["info"], "[Na+] sodium\n", 0)[0]["formal_charge"], 1);
}

#[test]
fn conversion_and_record_isolation_in_sdf() {
    let files = Files::new();
    let sdf = text(&["convert", "--format", "sdf"], "CC ethane\n", 0);
    assert!(sdf.starts_with("ethane\n"));
    assert!(sdf.ends_with("M  END\n$$$$\n"));
    let mixed = format!("{sdf}broken title\nbad record\n$$$$\n{sdf}");
    let path = files.write("mixed.sdf", &mixed);
    for r in [rows(&["info", &path], "", 2), rows(&["info"], &mixed, 2)] {
        assert_eq!(r.len(), 3);
        assert_eq!(r[0]["formula"], "C2H6");
        assert_eq!(r[1]["id"], "broken title");
        assert_eq!(r[1]["ok"], false);
        assert_eq!(r[2]["id"], "ethane")
    }
    for version in ["v2000", "v3000"] {
        let mol = text(
            &["convert", "--to", version, "--2d", "--cleanup", "CCO"],
            "",
            0,
        );
        assert!(mol.contains(&version.to_uppercase()));
        let path = files.write("input.mol", &mol);
        for arg in ["molblock", "mol"] {
            assert_eq!(
                rows(&["info"], &json!({arg:mol}).to_string(), 0)[0]["atom_count"],
                3
            );
        }
        assert_eq!(rows(&["info", &path], "", 0)[0]["formula"], "C2H6O");
        assert_eq!(rows(&["info"], &mol, 0)[0]["atom_count"], 3);
    }
    let smiles = text(
        &[
            "convert",
            "--to",
            "canonical-smi",
            "--no-stereo",
            "C[C@H](F)Cl",
        ],
        "",
        0,
    );
    assert!(!smiles.contains('@'));
    assert!(text(&["convert", "--kekule", "c1ccccc1"], "", 0).contains('='));
}

#[test]
fn reaction_conversion_and_files() {
    let files = Files::new();
    let rxn = text(&["convert", "--to", "rxn", "C.O>>CO"], "", 0);
    assert!(rxn.starts_with("$RXN"));
    let path = files.write("reaction.rxn", &rxn);
    let smiles = text(&["convert", "--to", "rxn-smi", &path], "", 0);
    assert_eq!(smiles.trim(), "C.O>>CO");
    assert_eq!(text(&["convert"], &rxn, 0), smiles);
    assert!(text(&["depict", &path], "", 0).contains("<svg"));
    assert_eq!(
        rows(
            &["convert", "--format", "jsonl"],
            &json!({"rxn":rxn}).to_string(),
            0
        )[0]["output"],
        "C.O>>CO"
    );
}

#[test]
fn validation_standardization_and_properties() {
    let d = &rows(
        &["validate", "--profile", "strict", "C(C)(C)(C)(C)C"],
        "",
        2,
    )[0];
    assert_eq!(d["is_valid"], false);
    assert_eq!(d["error_count"], 1);
    assert_eq!(d["diagnostics"][0]["code"], "valence_overflow");
    assert!(d["diagnostics"][0]["target"].is_array());
    assert_eq!(
        rows(&["validate", "--profile", "lenient", "C"], "", 0)[0]["is_valid"],
        true
    );
    let s = &rows(
        &[
            "standardize",
            "--preset",
            "fragment-parent",
            "--audit",
            "CCO.[Na+]",
        ],
        "",
        0,
    )[0];
    assert_eq!(s["changed"], true);
    assert!(!s["smiles"].as_str().unwrap().contains("Na"));
    assert!(!s["audit"].as_array().unwrap().is_empty());
    assert!(text(&["standardize", "--format", "sdf", "CC"], "", 0).contains("$$$$"));
    let p = &rows(&["props", "CCO"], "", 0)[0];
    assert_eq!(p["formula"]["formula"], "C2H6O");
    assert!(p["crippen"]["logp"].is_number());
    assert!(p["qed"].is_number());
    assert_eq!(p["drug_likeness"]["lipinski"]["passed"], true);
    let tsv = text(&["props", "--format", "tsv", "CCO"], "", 0);
    let mut lines = tsv.lines();
    let columns: Vec<_> = lines.next().unwrap().split('\t').collect();
    let values: Vec<_> = lines.next().unwrap().split('\t').collect();
    assert_eq!(columns.len(), values.len());
    assert_eq!(
        values[columns
            .iter()
            .position(|k| *k == "formula.formula")
            .unwrap()],
        "C2H6O"
    );
    assert!(columns.contains(&"descriptors.num_hbd"));
    assert!(columns.contains(&"drug_likeness.muegge.violations"));
}

#[test]
fn smarts_filter_counts_and_alerts() {
    let r = rows(&["match", "CO", "CCO", "N"], "", 0);
    assert_eq!(r[0]["matched"], true);
    assert_eq!(r[0]["atom_indices"][0], json!([1, 2]));
    assert_eq!(r[0]["bond_indices"][0], json!([1]));
    assert_eq!(r[1]["matched"], false);
    assert_eq!(
        text(
            &["match", "C", "--invert", "--format", "smi", "CC", "N"],
            "",
            0
        ),
        "N\n"
    );
    assert_eq!(
        text(&["match", "C", "--format", "sdf", "CC", "N"], "", 0)
            .matches("$$$$")
            .count(),
        1
    );
    let c = &rows(
        &[
            "match",
            "C",
            "--count",
            "--unique",
            "--max-matches",
            "1",
            "CC",
        ],
        "",
        0,
    )[0];
    assert_eq!(c["match_count"], 1);
    assert!(c.get("atom_indices").is_none());
    let alerts = rows(
        &[
            "alerts",
            "--only-flagged",
            "--catalog",
            "pains-a,brenk",
            "--catalog",
            "nih",
            "C",
            "OO",
        ],
        "",
        0,
    );
    assert_eq!(alerts.len(), 1);
    assert_eq!(alerts[0]["index"], 1);
    assert!(
        alerts[0]["alerts"]
            .as_array()
            .unwrap()
            .iter()
            .any(|a| a["rule_id"] == "peroxide" && a["atom_indices"] == json!([0, 1]))
    );
}

#[test]
fn fingerprints_similarity_and_cluster_identity() {
    for kind in ["morgan", "ecfp4", "ecfp6", "fcfp4", "fcfp6", "maccs"] {
        let fp = &rows(
            &["fp", "--kind", kind, "--bits", "64", "--chirality", "CCO"],
            "",
            0,
        )[0];
        assert!(
            fp["fingerprint"]
                .as_str()
                .unwrap()
                .chars()
                .all(|c| c.is_ascii_hexdigit())
        );
        assert_eq!(fp["num_bits"], if kind == "maccs" { 167 } else { 64 });
    }
    for encoding in ["bits", "counts", "base64"] {
        let fp = &rows(
            &[
                "fp",
                "--encoding",
                encoding,
                "--features",
                "--radius",
                "1",
                "CCO",
            ],
            "",
            0,
        )[0]["fingerprint"];
        assert!(match encoding {
            "bits" => fp.is_array(),
            "counts" => fp.is_object(),
            _ => fp.is_string(),
        });
    }
    let files = Files::new();
    let query = files.write("query.smi", "CC query\n");
    for metric in [
        "tanimoto",
        "dice",
        "cosine",
        "tversky",
        "sokal",
        "mcconnaughey",
    ] {
        let sim = rows(
            &[
                "sim",
                "--query",
                &query,
                "--top-k",
                "2",
                "--threshold",
                "0.9",
                "--metric",
                metric,
            ],
            "N miss\nCC first\nbad broken\nCC second\nCC third\n",
            2,
        );
        assert_eq!(sim.len(), 3);
        assert_eq!(sim[0]["ok"], false);
        assert_eq!(sim[1]["id"], "first");
        assert_eq!(sim[2]["id"], "second");
        assert_eq!(sim[1]["similarity"], 1.);
    }
    let r = rows(
        &["cluster", "--reordering", "--cutoff", "0", "--fp", "ecfp6"],
        "CC one\nbad broken\nN lone\nCC two\n",
        2,
    );
    assert_eq!(r.len(), 3);
    let pair = r.iter().find(|v| v["size"] == 2).unwrap();
    let mut members: Vec<usize> = serde_json::from_value(pair["member_indices"].clone()).unwrap();
    members.sort();
    assert_eq!(members, [0, 3]);
    assert_eq!(pair["member_ids"].as_array().unwrap().len(), 2);
    assert_eq!(pair["centroid_smiles"], "CC");
}

#[test]
fn styled_depictions_in_svg_and_png() {
    let files = Files::new();
    for mode in [
        &["C[C@H](F)Cl"][..],
        &["--reaction", "CO>>COO"][..],
        &["--grid", "--cols", "2", "--borders", "CCO one", "OO two"][..],
    ] {
        for format in ["svg", "png"] {
            let mut args = vec![
                "depict",
                "--cip",
                "--atom-indices",
                "--style",
                "rsc",
                "--theme",
                "dark",
                "--highlight-smarts",
                "C",
                "--highlight-alerts",
                "brenk",
                "--dpi",
                "96",
            ];
            args.extend(mode);
            let path = files.write(&format!("render.{format}"), "");
            if format == "png" {
                args.extend(["--width", "180", "--transparent", "-o", &path]);
                assert!(run(&args, "", 0).stdout.is_empty());
                let png = fs::read(path).unwrap();
                assert_eq!(&png[..8], b"\x89PNG\r\n\x1a\n");
                assert_eq!(u32::from_be_bytes(png[16..20].try_into().unwrap()), 180)
            } else {
                args.extend(["--format", "svg"]);
                let svg = text(&args, "", 0);
                assert!(svg.contains("<svg"));
                assert!(svg.contains("highlights"));
            }
        }
    }
}

#[test]
fn invalid_arguments_and_paths_are_fatal() {
    for args in [
        &["info", "./does-not-exist"][..],
        &["info", "missing.sdf"],
        &["sim", "--query", "invalid", "C"],
        &["match", "[", "C"],
        &["depict", "C", "O"],
        &["props", "--format", "png"],
        &["fp", "--bits", "0", "C"],
        &["unknown-command"],
    ] {
        assert!(!run(args, "", 1).stderr.is_empty());
    }
}

#[test]
fn grid_skips_cells_that_do_not_fit_and_sizes_svg() {
    let output = run(
        &[
            "depict",
            "--grid",
            "--cell-width",
            "90",
            "--cell-height",
            "60",
            "--width",
            "240",
            "--height",
            "100",
        ],
        "O short\nN excessively long caption which cannot fit in this cell\nCC last\n",
        2,
    );
    let svg = String::from_utf8(output.stdout).unwrap();
    assert!(svg.contains("width=\"240px\" height=\"100px\""));
    assert!(svg.contains("short") && svg.contains("last"));
    assert!(
        String::from_utf8(output.stderr)
            .unwrap()
            .contains("record 1")
    );
}

#[test]
fn mdl_export_respects_stereo_and_kekule_options() {
    let mol = text(
        &["convert", "--no-stereo", "--to", "v3000", "C[C@H](F)Cl"],
        "",
        0,
    );
    assert!(!text(&["convert"], &mol, 0).contains('@'));
    let mol = text(&["convert", "--kekule", "--to", "v2000", "c1ccccc1"], "", 0);
    let bond_lines = mol.lines().skip(10).take(6).collect::<Vec<_>>();
    assert_eq!(
        bond_lines
            .iter()
            .filter(|line| line[6..9].trim() == "2")
            .count(),
        3
    );
}

#[test]
fn json_array_emits_before_closing_bracket() {
    let mut child = binary()
        .arg("info")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    stdin
        .write_all(br#"[{"smiles":"C","id":"first"},"#)
        .unwrap();
    let stdout = child.stdout.take().unwrap();
    let (tx, rx) = std::sync::mpsc::channel();
    let handle = std::thread::spawn(move || {
        let mut reader = BufReader::new(stdout);
        let mut line = String::new();
        reader.read_line(&mut line).unwrap();
        tx.send(line).unwrap();
        reader.lines().collect::<std::io::Result<Vec<_>>>().unwrap()
    });
    let first = rx.recv_timeout(std::time::Duration::from_secs(5));
    stdin.write_all(br#"{"input":"O"}]"#).unwrap();
    drop(stdin);
    assert!(child.wait().unwrap().success());
    assert_eq!(
        serde_json::from_str::<Value>(&first.unwrap()).unwrap()["id"],
        "first"
    );
    assert_eq!(handle.join().unwrap().len(), 1);
}
