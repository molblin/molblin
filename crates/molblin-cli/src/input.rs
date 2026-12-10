//! Frame input before parsing chemistry, so failures belong to individual records.
use crate::Result;
use clap::ValueEnum;
use molblin::{Molecule, Reaction};
use serde::de::{self, Deserializer, SeqAccess, Visitor};
use serde_json::Value;
use std::{
    fs::File,
    io::{self, BufRead, BufReader, Read},
    path::Path,
};

#[derive(Clone, Copy, Debug, ValueEnum, PartialEq, Eq)]
pub enum InputFormat {
    Auto,
    Smi,
    Mol,
    Sdf,
    Rxn,
    Jsonl,
    Json,
}
use InputFormat::*;

pub enum Structure {
    Molecule(Molecule),
    Reaction(Reaction),
}
impl Structure {
    pub fn molecule(&self) -> Result<&Molecule> {
        match self {
            Self::Molecule(m) => Ok(m),
            _ => Err("expected a molecule, found a reaction".into()),
        }
    }
}

pub struct Record {
    pub input: String,
    pub id: Option<String>,
    pub structure: Result<Structure>,
}

fn parse(input: String, id: Option<String>, format: InputFormat) -> Record {
    let structure = match format {
        Mol | Sdf => Molecule::from_molblock(&input).map(Structure::Molecule),
        Rxn => Reaction::from_rxn(&input).map(Structure::Reaction),
        _ if input.contains('>') => Reaction::from_smiles(&input).map(Structure::Reaction),
        _ => Molecule::from_smiles(&input).map(Structure::Molecule),
    }
    .map_err(Into::into);
    Record {
        input,
        id,
        structure,
    }
}
fn extension(path: &Path) -> Option<InputFormat> {
    Some(
        match path.extension()?.to_str()?.to_ascii_lowercase().as_str() {
            "smi" | "smiles" | "ism" | "can" => Smi,
            "mol" => Mol,
            "sdf" | "sd" => Sdf,
            "rxn" => Rxn,
            "jsonl" | "ndjson" => Jsonl,
            "json" => Json,
            _ => return None,
        },
    )
}
fn json_record(obj: Value) -> Record {
    let id = obj
        .get("id")
        .or_else(|| obj.get("name"))
        .and_then(|v| match v {
            Value::String(s) => Some(s.clone()),
            Value::Number(n) => Some(n.to_string()),
            _ => None,
        });
    for (key, format) in [
        ("smiles", Smi),
        ("molblock", Mol),
        ("mol", Mol),
        ("rxn", Rxn),
        ("input", Auto),
    ] {
        if let Some(input) = obj.get(key).and_then(Value::as_str) {
            let format = if format == Auto && input.trim_start().starts_with("$RXN") {
                Rxn
            } else if format == Auto && input.contains("M  END") {
                Mol
            } else {
                format
            };
            return parse(input.into(), id, format);
        }
    }
    Record {
        input: obj.to_string(),
        id,
        structure: Err("expected a string smiles, molblock, mol, rxn or input field".into()),
    }
}

fn block(input: String, format: InputFormat) -> Record {
    let id = input
        .lines()
        .nth(usize::from(format == Rxn))
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(String::from);
    parse(input, id, format)
}

// Keep at most the MDL header for lookahead. MOL and SDF share the same
// record parser, including when the final record ends at EOF.
fn sniff(reader: &mut dyn BufRead) -> Result<(InputFormat, String)> {
    let mut prefix = String::new();
    // Recognize compact JSON arrays without waiting for a newline or EOF.
    let available = reader.fill_buf()?.trim_ascii_start();
    if let Some(rest) = available.strip_prefix(b"[")
        && matches!(rest.trim_ascii_start().first(), Some(b'{') | Some(b']'))
    {
        return Ok((Json, prefix));
    }
    for _ in 0..4 {
        if reader.read_line(&mut prefix)? == 0 {
            break;
        }
        let first = prefix.trim_start();
        if first.starts_with("$RXN") {
            return Ok((Rxn, prefix));
        }
        if first.starts_with('{') {
            let format = if serde_json::from_str::<Value>(first).is_err_and(|e| e.is_eof()) {
                Json
            } else {
                Jsonl
            };
            return Ok((format, prefix));
        }
        if first
            .strip_prefix('[')
            .is_some_and(|rest| rest.trim_start().starts_with(['{', ']']) || rest.trim().is_empty())
        {
            return Ok((Json, prefix));
        }
    }
    let format = if prefix.lines().any(|s| {
        s.trim_end().ends_with("V2000")
            || s.trim_end().ends_with("V3000")
            || matches!(s.trim(), "M  END" | "$$$$")
    }) {
        Sdf
    } else {
        Smi
    };
    Ok((format, prefix))
}

/// Visit each element while serde owns the array delimiters and nesting.
struct ArrayRecords<'a, F> {
    emit: &'a mut F,
    callback_error: &'a mut Option<Box<dyn std::error::Error>>,
}
impl<'de, F: FnMut(Record) -> Result<()>> Visitor<'de> for ArrayRecords<'_, F> {
    type Value = ();
    fn expecting(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("an array of chemical records")
    }
    fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> std::result::Result<(), A::Error> {
        while let Some(value) = seq.next_element::<Value>()? {
            if let Err(e) = (self.emit)(json_record(value)) {
                *self.callback_error = Some(e);
                return Err(de::Error::custom("record processing stopped"));
            }
        }
        Ok(())
    }
}

fn read_json(mut reader: impl BufRead, emit: &mut impl FnMut(Record) -> Result<()>) -> Result<()> {
    // Peek past whitespace without collecting a potentially large document.
    let array = loop {
        let bytes = reader.fill_buf()?;
        if bytes.is_empty() {
            break false;
        }
        if let Some(b) = bytes.iter().find(|b| !b.is_ascii_whitespace()) {
            break *b == b'[';
        }
        let len = bytes.len();
        reader.consume(len);
    };
    if !array {
        let mut input = String::new();
        reader.read_to_string(&mut input)?;
        return emit(match serde_json::from_str(&input) {
            Ok(v) => json_record(v),
            Err(e) => Record {
                input,
                id: None,
                structure: Err(e.into()),
            },
        });
    }
    let mut de = serde_json::Deserializer::from_reader(reader);
    let mut callback_error = None;
    let parsed = de
        .deserialize_seq(ArrayRecords {
            emit,
            callback_error: &mut callback_error,
        })
        .and_then(|()| de.end());
    if let Some(error) = callback_error {
        return Err(error);
    }
    // A syntax error destroys the array framing. Objects already visited
    // retain their results, and the next input source can still be read.
    if let Err(error) = parsed {
        emit(Record {
            input: format!(
                "JSON array at line {}, column {}",
                error.line(),
                error.column()
            ),
            id: None,
            structure: Err(error.into()),
        })?;
    }
    Ok(())
}

fn read_records(
    mut reader: impl BufRead,
    format: InputFormat,
    emit: &mut impl FnMut(Record) -> Result<()>,
) -> Result<()> {
    let (format, prefix) = if format == Auto {
        sniff(&mut reader)?
    } else {
        (format, String::new())
    };
    let mut reader = prefix.as_bytes().chain(reader);
    if format == Json {
        return read_json(reader, emit);
    }
    if matches!(format, Mol | Rxn) {
        let mut content = String::new();
        reader.read_to_string(&mut content)?;
        return emit(block(content, format));
    }
    let mut line = String::new();
    let mut mdl = String::new();
    while reader.read_line(&mut line)? != 0 {
        let s = line.trim();
        match format {
            Sdf if s == "$$$$" => emit(block(std::mem::take(&mut mdl), Sdf))?,
            Sdf => mdl.push_str(&line),
            _ if s.is_empty() => (),
            Jsonl => emit(match serde_json::from_str(s) {
                Ok(v) => json_record(v),
                Err(e) => Record {
                    input: s.into(),
                    id: None,
                    structure: Err(e.into()),
                },
            })?,
            _ if s.starts_with('#') => (),
            _ => {
                let (smiles, id) = s
                    .split_once(char::is_whitespace)
                    .map_or((s, None), |(s, id)| (s, Some(id.trim().into())));
                emit(parse(smiles.into(), id, Smi))?
            }
        }
        line.clear();
    }
    if !mdl.trim().is_empty() {
        emit(block(mdl, Sdf))?
    }
    Ok(())
}

pub fn visit(
    inputs: &[String],
    format: InputFormat,
    mut emit: impl FnMut(Record) -> Result<()>,
) -> Result<()> {
    if inputs.is_empty() {
        return read_records(io::stdin().lock(), format, &mut emit);
    }
    for input in inputs {
        let path = Path::new(input);
        if input == "-" {
            read_records(io::stdin().lock(), format, &mut emit)?
        } else if path.exists()
            || extension(path).is_some()
            || input.starts_with("./")
            || input.starts_with("../")
            || path.is_absolute()
        {
            let file = File::open(path).map_err(|e| format!("cannot open {input}: {e}"))?;
            read_records(
                BufReader::new(file),
                if format == Auto {
                    extension(path).unwrap_or(Auto)
                } else {
                    format
                },
                &mut emit,
            )?
        } else {
            read_records(
                input.as_bytes(),
                if format == Auto { Smi } else { format },
                &mut emit,
            )?
        }
    }
    Ok(())
}
