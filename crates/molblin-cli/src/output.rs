//! Incremental writers for record streams.
use crate::Result;
use clap::ValueEnum;
use molblin::Molecule;
use serde_json::{Value, json};
use std::io::Write;

#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum Format {
    Json,
    Jsonl,
    Csv,
    Tsv,
    Smi,
    Sdf,
    Auto,
    Svg,
    Png,
}
impl Format {
    pub fn structured(self) -> bool {
        matches!(self, Self::Json | Self::Jsonl | Self::Csv | Self::Tsv)
    }
}
pub struct Writer<'a> {
    out: &'a mut dyn Write,
    pub format: Format,
    first: bool,
    columns: Vec<String>,
}
pub fn sdf(m: &Molecule, id: Option<&str>) -> Result<String> {
    let mut text = m.to_molblock()?;
    if let Some(id) = id
        && let Some(end) = text.find('\n')
    {
        text.replace_range(..end, &id.replace(['\r', '\n'], " "));
    }
    Ok(format!("{}\n$$$$\n", text.trim_end()))
}
pub fn smiles_line(s: &str, id: Option<&str>) -> String {
    id.map_or_else(
        || s.to_owned(),
        |id| format!("{s}\t{}", id.replace(['\r', '\n'], " ")),
    )
}
#[derive(Clone)]
pub struct Meta {
    pub index: usize,
    pub id: Option<String>,
    pub input: String,
}

fn column(row: &Value, path: &str) -> String {
    match path.split('.').try_fold(row, |obj, k| obj.get(k)) {
        None | Some(Value::Null) => String::new(),
        Some(Value::String(s)) => s.clone(),
        Some(v) => v.to_string(),
    }
}
fn delimited(
    out: &mut dyn Write,
    fields: impl IntoIterator<Item = String>,
    sep: char,
) -> Result<()> {
    for (i, field) in fields.into_iter().enumerate() {
        if i > 0 {
            write!(out, "{sep}")?
        }
        if field.contains([sep, '"', '\r', '\n']) {
            write!(out, "\"{}\"", field.replace('"', "\"\""))?
        } else {
            write!(out, "{field}")?
        }
    }
    out.write_all(if sep == ',' { b"\r\n" } else { b"\n" })?;
    Ok(())
}
impl<'a> Writer<'a> {
    pub fn new(out: &'a mut dyn Write, format: Format, fields: Vec<String>) -> Result<Self> {
        let mut columns = vec![
            "index".into(),
            "id".into(),
            "input".into(),
            "ok".into(),
            "error".into(),
        ];
        columns.extend(fields);
        if format == Format::Json {
            out.write_all(b"[")?
        }
        if matches!(format, Format::Csv | Format::Tsv) {
            delimited(
                out,
                columns.iter().cloned(),
                if format == Format::Csv { ',' } else { '\t' },
            )?
        }
        Ok(Self {
            out,
            format,
            first: true,
            columns,
        })
    }
    pub fn bytes(&mut self, bytes: &[u8]) -> Result<()> {
        self.out.write_all(bytes)?;
        Ok(())
    }
    pub fn raw(&mut self, text: &str) -> Result<()> {
        self.out.write_all(text.as_bytes())?;
        if !text.ends_with('\n') {
            writeln!(self.out)?
        }
        Ok(())
    }
    pub fn row(&mut self, meta: &Meta, data: Value) -> Result<()> {
        let mut row = json!({"index":meta.index,"id":meta.id,"input":meta.input,"ok":data.get("error").is_none()});
        if let Value::Object(obj) = data {
            for (k, v) in obj {
                row[k] = v
            }
        }
        match self.format {
            Format::Json => {
                self.out
                    .write_all(if self.first { b"\n" } else { b",\n" })?;
                serde_json::to_writer_pretty(&mut self.out, &row)?;
            }
            Format::Jsonl => {
                serde_json::to_writer(&mut self.out, &row)?;
                writeln!(self.out)?
            }
            Format::Csv | Format::Tsv => delimited(
                self.out,
                self.columns.iter().map(|k| column(&row, k)),
                if self.format == Format::Csv {
                    ','
                } else {
                    '\t'
                },
            )?,
            _ => return Err("expected structured output".into()),
        }
        self.first = false;
        Ok(())
    }
    pub fn finish(&mut self) -> Result<()> {
        if self.format == Format::Json {
            self.out.write_all(b"\n]\n")?
        }
        self.out.flush()?;
        Ok(())
    }
}
