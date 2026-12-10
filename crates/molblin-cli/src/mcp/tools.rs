//! Tool contracts and their adapters to the existing CLI chemistry operations.
use crate::{
    Result,
    commands::{
        self, Command, Item, Prepared,
        alerts::Catalog,
        convert::{Convert, Target},
        depict::{Canvas, Depict},
        fp::FingerprintOptions,
        sim::SearchOptions,
    },
    input::Structure,
    output::{Format, Meta},
};
use clap::ValueEnum;
use molblin::{MdlVersion, Molecule, Reaction};
use serde_json::{Value, json};

pub(super) struct Tool {
    pub name: &'static str,
    description: &'static str,
    required: &'static [&'static str],
    optional: &'static [&'static str],
}
macro_rules! tool {
    ($name:literal, $desc:literal, [$($req:literal),*], [$($opt:literal),*]) => {
        Tool { name: concat!("molblin_", $name), description: $desc, required: &[$($req),*], optional: &[$($opt),*] }
    };
}
pub(super) const TOOLS: &[Tool] = &[
    tool!(
        "parse_and_info",
        "Parse structures and report canonical SMILES, composition, rings and stereocenters.",
        ["molecules"],
        []
    ),
    tool!(
        "validate",
        "Check each molecule under the selected validation profile and locate chemical diagnostics.",
        ["molecules"],
        ["profile"]
    ),
    tool!(
        "standardize",
        "Standardize each molecule and optionally audit the changes.",
        ["molecules"],
        ["preset", "audit"]
    ),
    tool!(
        "properties",
        "Calculate medicinal chemistry descriptors, drug-likeness rules and QED.",
        ["molecules"],
        []
    ),
    tool!(
        "substructure_match",
        "Find SMARTS matches and their atom and bond indices in each molecule.",
        ["molecules", "smarts"],
        ["unique", "chirality", "count_only"]
    ),
    tool!(
        "screen_alerts",
        "Screen molecules against structural alert catalogs and identify matching atoms and bonds.",
        ["molecules"],
        ["catalogs", "only_flagged"]
    ),
    tool!(
        "similarity_search",
        "Rank library molecules by fingerprint similarity to a query molecule.",
        ["query", "library"],
        [
            "fingerprint",
            "metric",
            "alpha",
            "beta",
            "bits",
            "chirality",
            "threshold",
            "top_k"
        ]
    ),
    tool!(
        "cluster_butina",
        "Group molecules by fingerprint distance using Butina clustering.",
        ["molecules"],
        [
            "cutoff",
            "reordering",
            "fingerprint",
            "metric",
            "alpha",
            "beta",
            "bits",
            "chirality"
        ]
    ),
    tool!(
        "convert",
        "Convert molecules and reactions between SMILES and MDL formats.",
        ["structures", "to"],
        ["layout_2d", "cleanup"]
    ),
    tool!(
        "depict",
        "Render one reaction, one molecule or a labeled molecule grid as SVG or PNG.",
        [],
        [
            "molecule",
            "molecules",
            "reaction",
            "format",
            "grid",
            "cols",
            "style",
            "theme",
            "highlight_smarts",
            "highlight_alerts",
            "cip",
            "atom_indices",
            "dpi",
            "width",
            "height",
            "transparent",
            "cell_width",
            "cell_height",
            "borders"
        ]
    ),
];

const INPUT_KEYS: &[&str] = &["smiles", "molblock", "mol", "rxn", "input"];
fn item_schema() -> Value {
    let mut properties = json!({"id":{"type":["string","number"]}});
    for key in INPUT_KEYS {
        properties[key] = json!({"type":"string"});
    }
    json!({"oneOf":[{"type":"string"},{"type":"object","properties":properties,
        "anyOf":INPUT_KEYS.iter().map(|k|json!({"required":[k]})).collect::<Vec<_>>()}]})
}
fn field(key: &str) -> Value {
    let choices = |s: &str| json!({"type":"string","enum":s.split(' ').collect::<Vec<_>>()});
    match key {
        "molecule" | "reaction" | "query" => item_schema(),
        "structures" | "library" | "molecules" => json!({"type":"array","items":item_schema()}),
        "smarts" | "highlight_smarts" => json!({"type":"string"}),
        "catalogs" => json!({"type":"array","minItems":1,"items":field("highlight_alerts")}),
        "highlight_alerts" => choices("all pains pains-a pains-b pains-c brenk nih"),
        "to" => choices(
            "smi isomeric-smi canonical-smi mol v2000 v3000 sdf rxn rxn-v2000 rxn-v3000 rxn-smi",
        ),
        "profile" => choices("strict lenient"),
        "preset" => choices("default rdkit-cleanup fragment-parent tautomer-parent"),
        "fingerprint" => choices("ecfp4 ecfp6 fcfp4 fcfp6 maccs"),
        "metric" => choices("tanimoto dice tversky cosine"),
        "format" => choices("svg png"),
        "style" => choices("acs rsc wiley nature"),
        "theme" => choices("light dark"),
        "bits" => json!({"type":"integer","minimum":1,"maximum":1048576}),
        "width" | "height" => json!({"type":"integer","minimum":1,"maximum":16384}),
        "dpi" | "cols" => json!({"type":"integer","minimum":1,"maximum":u32::MAX}),
        "top_k" => json!({"type":"integer","minimum":0}),
        "cutoff" | "alpha" | "beta" => json!({"type":"number","minimum":0}),
        "threshold" | "cell_width" | "cell_height" => json!({"type":"number"}),
        _ => json!({"type":"boolean"}),
    }
}

impl Tool {
    pub fn descriptor(&self) -> Value {
        let properties = self
            .required
            .iter()
            .chain(self.optional)
            .map(|&k| (k.to_owned(), field(k)))
            .collect::<serde_json::Map<_, _>>();
        let mut schema = json!({"type":"object","properties":properties,"required":self.required,"additionalProperties":false});
        if self.name == "molblin_depict" {
            schema["oneOf"] =
                json!(["molecule", "molecules", "reaction"].map(|k| json!({"required":[k]})));
        }
        json!({"name":self.name,"description":self.description,"inputSchema":schema})
    }

    pub fn call(&self, a: &Value) -> Result<Value> {
        for &k in self.required {
            if a.get(k).is_none() {
                return Err(format!("missing required argument '{k}'").into());
            }
        }
        for (k, v) in a.as_object().ok_or("arguments must be an object")? {
            if !self.required.contains(&k.as_str()) && !self.optional.contains(&k.as_str()) {
                return Err(format!("unknown argument '{k}'").into());
            }
            validate_field(k, v, &field(k))?;
        }
        match self.name {
            "molblin_similarity_search" => search(a),
            "molblin_cluster_butina" => cluster(a),
            "molblin_depict" => depict(a),
            _ => rows(self.name, a),
        }
    }
}

// Validate tool-level options before processing any records. Structure items
// are checked separately so a malformed library entry cannot discard its peers.
fn validate_field(k: &str, v: &Value, s: &Value) -> Result<()> {
    let valid = match s["type"].as_str() {
        Some("boolean") => v.is_boolean(),
        Some("string") => v.is_string() && s["enum"].as_array().is_none_or(|e| e.contains(v)),
        Some("array") => v
            .as_array()
            .is_some_and(|items| items.len() >= s["minItems"].as_u64().unwrap_or(0) as usize),
        Some("number") => v
            .as_f64()
            .is_some_and(|n| s["minimum"].as_f64().is_none_or(|min| n >= min)),
        Some("integer") => v.as_u64().is_some_and(|n| {
            n >= s["minimum"].as_u64().unwrap_or(0)
                && n <= s["maximum"].as_u64().unwrap_or(u64::MAX)
                && usize::try_from(n).is_ok()
        }),
        _ => true,
    };
    if !valid {
        return Err(format!("invalid '{k}': expected {s}").into());
    }
    if k == "catalogs"
        && let Some(items) = v.as_array()
    {
        for item in items {
            validate_field("catalog", item, &s["items"])?;
        }
    }
    Ok(())
}

fn choice<T: ValueEnum>(a: &Value, k: &str, default: &str) -> Result<T> {
    Ok(T::from_str(a[k].as_str().unwrap_or(default), false)?)
}
fn flag(a: &Value, k: &str) -> bool {
    a[k].as_bool().unwrap_or(false)
}

fn id(item: &Value) -> Option<String> {
    match &item["id"] {
        Value::String(s) => Some(s.clone()),
        Value::Number(n) => Some(n.to_string()),
        _ => None,
    }
}
fn input_text(item: &Value) -> Result<(&str, &str)> {
    if item.get("id").is_some() && id(item).is_none() {
        return Err("item id must be a string or number".into());
    }
    let (key, text) = item
        .as_str()
        .map(|s| ("input", s))
        .or_else(|| {
            INPUT_KEYS
                .iter()
                .find_map(|&k| item[k].as_str().map(|s| (k, s)))
        })
        .ok_or(
            "provide SMILES, a MOL block or a reaction in smiles, molblock, mol, rxn or input",
        )?;
    if text.trim().is_empty() {
        return Err("empty structure: provide SMILES, MOL or RXN text".into());
    }
    Ok((key, text))
}
fn structure((key, text): (&str, &str)) -> Result<Structure> {
    if text.trim_start().starts_with("$RXN") {
        Ok(Structure::Reaction(Reaction::from_rxn(text.trim_start())?))
    } else if matches!(key, "molblock" | "mol") || text.contains("M  END") {
        Ok(Structure::Molecule(Molecule::from_molblock(text)?))
    } else if key == "rxn" || text.contains('>') {
        Ok(Structure::Reaction(Reaction::from_smiles(text.trim())?))
    } else {
        Ok(Structure::Molecule(Molecule::from_smiles(text.trim())?))
    }
}
struct Batch {
    malformed: usize,
    total: usize,
    errors: Vec<Value>,
}
impl Batch {
    fn visit(items: &[Value], mut process: impl FnMut(Structure, &Meta) -> Result<()>) -> Self {
        let mut errors = Vec::new();
        let mut malformed = 0;
        for (index, item) in items.iter().enumerate() {
            let meta = Meta {
                index,
                id: id(item),
                input: String::new(),
            };
            let input = input_text(item).inspect_err(|_| malformed += 1);
            if let Err(e) = input.and_then(structure).and_then(|s| process(s, &meta)) {
                errors.push(json!({"index":index,"id":meta.id,"error":e.to_string()}));
            }
        }
        Self {
            malformed,
            total: items.len(),
            errors,
        }
    }
    fn summary(&self) -> Value {
        let mut payload = json!({"total":self.total,"succeeded":self.total-self.errors.len(),"failed":self.errors.len()});
        if self.total > 0 && self.malformed == self.total {
            payload["error"] = json!("no item supplied a usable structure input");
        }
        payload
    }
}
fn items<'a>(a: &'a Value, key: &str) -> Result<&'a [Value]> {
    Ok(a[key]
        .as_array()
        .ok_or_else(|| format!("expected '{key}' array"))?)
}

fn rows(name: &str, a: &Value) -> Result<Value> {
    let inputs = Vec::new();
    let target = a["to"].as_str().unwrap_or("smi");
    let mut version = MdlVersion::Auto;
    let cmd = match name {
        "molblin_parse_and_info" => Command::Info { inputs },
        "molblin_properties" => Command::Props { inputs },
        "molblin_validate" => Command::Validate {
            inputs,
            profile: choice(a, "profile", "strict")?,
        },
        "molblin_standardize" => Command::Standardize {
            inputs,
            preset: choice(a, "preset", "default")?,
            audit: flag(a, "audit"),
        },
        "molblin_substructure_match" => Command::Match(commands::substructure::Match {
            smarts: a["smarts"].as_str().ok_or("expected SMARTS")?.into(),
            inputs,
            unique: a["unique"].as_bool().unwrap_or(true),
            chirality: flag(a, "chirality"),
            count: flag(a, "count_only"),
            invert: false,
            max_matches: None,
        }),
        "molblin_screen_alerts" => {
            let catalog = match a["catalogs"].as_array() {
                Some(names) => names
                    .iter()
                    .map(|s| Catalog::from_str(s.as_str().unwrap_or_default(), false))
                    .collect::<std::result::Result<_, _>>()?,
                None => vec![Catalog::All],
            };
            Command::Alerts {
                inputs,
                catalog,
                only_flagged: flag(a, "only_flagged"),
            }
        }
        "molblin_convert" => {
            version = match target {
                "rxn-v2000" => MdlVersion::V2000,
                "rxn-v3000" => MdlVersion::V3000,
                _ => MdlVersion::Auto,
            };
            Command::Convert(Convert {
                inputs,
                to: Some(if version != MdlVersion::Auto {
                    Target::Rxn
                } else {
                    Target::from_str(target, false)?
                }),
                coordinates: flag(a, "layout_2d"),
                cleanup: flag(a, "cleanup"),
                kekule: false,
                no_stereo: false,
            })
        }
        _ => return Err("unknown tool".into()),
    };
    let mut prepared = Prepared::new(&cmd)?;
    let mut results = vec![];
    let mut row_errors = Vec::new();
    let mut batch = Batch::visit(
        items(
            a,
            if matches!(cmd, Command::Convert(_)) {
                "structures"
            } else {
                "molecules"
            },
        )?,
        |s, meta| {
            let item = if let Command::Convert(c) = &cmd {
                c.apply_with_rxn_version(&s, meta.id.as_deref(), Format::Jsonl, version)?
            } else {
                prepared.apply(&cmd, s, meta, Format::Jsonl)?
            };
            if let Item::Row(mut row) = item {
                row["index"] = json!(meta.index);
                row["id"] = json!(meta.id);
                if row.get("error").is_some() {
                    row_errors.push(row);
                } else {
                    row["ok"] = json!(true);
                    results.push(row);
                }
            }
            Ok(())
        },
    );
    batch.errors.append(&mut row_errors);
    let mut payload = batch.summary();
    for mut error in batch.errors {
        error["ok"] = json!(false);
        results.push(error);
    }
    results.sort_by_key(|v| v["index"].as_u64());
    payload["results"] = json!(results);
    Ok(payload)
}

fn search_options(a: &Value) -> Result<SearchOptions> {
    Ok(SearchOptions {
        fp: choice(a, "fingerprint", "ecfp4")?,
        metric: choice(a, "metric", "tanimoto")?,
        alpha: a["alpha"].as_f64().unwrap_or(0.5),
        beta: a["beta"].as_f64().unwrap_or(0.5),
        fingerprint: FingerprintOptions {
            radius: None,
            bits: a["bits"].as_u64().unwrap_or(2048) as usize,
            features: false,
            chirality: flag(a, "chirality"),
        },
    })
}
fn search(a: &Value) -> Result<Value> {
    let opts = search_options(a)?;
    let query = structure(input_text(&a["query"])?)?;
    let query = query.molecule()?;
    let fp = opts.fingerprint.fingerprint(opts.fp, query);
    let mut hits = vec![];
    let batch = Batch::visit(items(a, "library")?, |s, meta| {
        let m = s.molecule()?;
        let score = molblin::similarity(
            &fp,
            &opts.fingerprint.fingerprint(opts.fp, m),
            opts.metric(),
        )?;
        if a["threshold"].as_f64().is_none_or(|min| score >= min) {
            let hit = json!({
                "index":meta.index,
                "id":meta.id,
                "similarity":score,
                "smiles":m.to_canonical_smiles()?,
            });
            hits.push((score, meta.index, hit));
        }
        Ok(())
    });
    hits.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    if let Some(k) = a["top_k"].as_u64() {
        hits.truncate(k as usize);
    }
    let mut payload = batch.summary();
    payload["hits"] = json!(hits.into_iter().map(|(_, _, v)| v).collect::<Vec<_>>());
    payload["errors"] = json!(batch.errors);
    payload["query_smiles"] = json!(query.to_canonical_smiles()?);
    Ok(payload)
}
fn cluster(a: &Value) -> Result<Value> {
    let opts = search_options(a)?;
    let mut library = commands::cluster::Library::default();
    let batch = Batch::visit(items(a, "molecules")?, |s, m| {
        library.add(s.molecule()?, m.clone(), &opts)
    });
    let mut clusters = vec![];
    library.visit_clusters(
        &opts,
        a["cutoff"].as_f64().unwrap_or(0.35),
        flag(a, "reordering"),
        |_, row| {
            clusters.push(row);
            Ok(())
        },
    )?;
    let mut payload = batch.summary();
    payload["cluster_count"] = json!(clusters.len());
    payload["clusters"] = json!(clusters);
    payload["errors"] = json!(batch.errors);
    Ok(payload)
}

fn depict(a: &Value) -> Result<Value> {
    let sources = ["molecule", "molecules", "reaction"];
    if sources.iter().filter(|k| a.get(**k).is_some()).count() != 1 {
        return Err("supply exactly one of molecule, molecules or reaction".into());
    }
    let list = if let Some(single) = a.get("reaction").or_else(|| a.get("molecule")) {
        std::slice::from_ref(single)
    } else {
        items(a, "molecules")?
    };
    let grid = a["grid"].as_bool().unwrap_or(list.len() > 1);
    if list.is_empty() || (!grid && list.len() > 1) || (grid && a.get("reaction").is_some()) {
        return Err("depict requires a single structure or a nonempty molecule grid".into());
    }
    let opts = Depict {
        inputs: vec![],
        reaction: a.get("reaction").is_some(),
        grid,
        style: choice(a, "style", "acs")?,
        theme: choice(a, "theme", "light")?,
        highlight_smarts: a["highlight_smarts"].as_str().map(String::from),
        highlight_alerts: a["highlight_alerts"]
            .as_str()
            .map(|v| Catalog::from_str(v, false))
            .transpose()?,
        cip: flag(a, "cip"),
        atom_indices: flag(a, "atom_indices"),
        dpi: a["dpi"].as_u64().unwrap_or(300) as u32,
        width: a["width"].as_u64().map(|n| n as u32),
        height: a["height"].as_u64().map(|n| n as u32),
        transparent: flag(a, "transparent"),
        cols: a["cols"].as_u64().unwrap_or(4) as usize,
        cell_width: a["cell_width"].as_f64(),
        cell_height: a["cell_height"].as_f64(),
        borders: flag(a, "borders"),
    };
    let format = choice(a, "format", "svg")?;
    let mut canvas = Canvas::new(&opts)?;
    let batch = Batch::visit(list, |s, m| canvas.add(s, m.id.clone(), &opts));
    let mut payload = batch.summary();
    payload["rendered_count"] = payload["succeeded"].clone();
    if list.len() == 1
        && let Some(error) = batch.errors.first()
    {
        payload["error"] = error["error"].clone();
    }
    payload["errors"] = Value::Array(batch.errors);
    if let Some(bytes) = canvas.render(format)? {
        if format == Format::Png {
            payload["format"] = json!("png");
            payload["mime_type"] = json!("image/png");
            payload["byte_length"] = json!(bytes.len());
            payload["png_base64"] = json!(base64(&bytes));
        } else {
            payload["format"] = json!("svg");
            payload["mime_type"] = json!("image/svg+xml");
            payload["svg"] = json!(String::from_utf8(bytes)?);
        }
    }
    Ok(payload)
}

fn base64(bytes: &[u8]) -> String {
    const ALPHABET: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(bytes.len().div_ceil(3) * 4);
    for chunk in bytes.chunks(3) {
        let bits = u32::from_be_bytes([
            0,
            chunk[0],
            *chunk.get(1).unwrap_or(&0),
            *chunk.get(2).unwrap_or(&0),
        ]);
        for (i, shift) in [18, 12, 6, 0].iter().enumerate() {
            out.push(if i > chunk.len() {
                '='
            } else {
                ALPHABET[((bits >> shift) & 63) as usize] as char
            });
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::base64;

    #[test]
    fn rfc4648_padding_and_alphabet() {
        for (bytes, expected) in [
            (&b""[..], ""),
            (b"f", "Zg=="),
            (b"fo", "Zm8="),
            (b"foo", "Zm9v"),
            (&[0xfb, 0xff, 0xff], "+///"),
        ] {
            assert_eq!(base64(bytes), expected);
        }
    }
}
