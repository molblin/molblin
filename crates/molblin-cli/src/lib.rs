//! Streaming command-line interface over the stateless molblin library.
pub mod commands;
pub mod input;
pub mod mcp;
pub mod output;
pub type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

use clap::Parser;
use commands::{Command, Item, Prepared, convert::Target};
use input::InputFormat;
use output::{Format, Meta, Writer};
use serde_json::json;
use std::{
    fs::File,
    io::{self, Write},
    path::PathBuf,
};

#[derive(Parser)]
#[command(
    name = "molblin",
    version,
    about = "Streaming cheminformatics for molecules and reactions"
)]
pub struct Cli {
    #[arg(long, global = true, default_value = "auto")]
    input_format: InputFormat,
    #[arg(long, global = true)]
    format: Option<Format>,
    #[arg(short, long, global = true, value_name = "PATH")]
    output: Option<PathBuf>,
    /// Stop at the first failed record.
    #[arg(long, global = true)]
    strict: bool,
    #[command(subcommand)]
    command: Command,
}
impl Cli {
    fn output_format(&self) -> Result<Format> {
        if matches!(self.command, Command::Depict(_)) {
            return match self.format {
                None | Some(Format::Auto) => Ok(
                    if self
                        .output
                        .as_ref()
                        .and_then(|p| p.extension())
                        .is_some_and(|ext| ext.eq_ignore_ascii_case("png"))
                    {
                        Format::Png
                    } else {
                        Format::Svg
                    },
                ),
                Some(f @ (Format::Svg | Format::Png)) => Ok(f),
                _ => Err("depict requires --format auto, svg or png".into()),
            };
        }
        if let Command::Convert(args) = &self.command {
            let format = self.format.unwrap_or(if args.to == Some(Target::Sdf) {
                Format::Sdf
            } else {
                Format::Smi
            });
            if self.format.is_some()
                && let Some(to) = args.to
                && ((format == Format::Sdf && to != Target::Sdf)
                    || (format == Format::Smi
                        && !matches!(
                            to,
                            Target::Smi
                                | Target::IsomericSmi
                                | Target::CanonicalSmi
                                | Target::RxnSmi
                        )))
            {
                return Err("--format conflicts with --to".into());
            }
            if format.structured() || matches!(format, Format::Smi | Format::Sdf) {
                return Ok(format);
            }
        }
        let format = self.format.unwrap_or(Format::Jsonl);
        if format.structured()
            || (matches!(format, Format::Smi | Format::Sdf)
                && matches!(
                    self.command,
                    Command::Standardize { .. } | Command::Match(_)
                ))
        {
            Ok(format)
        } else {
            Err("unsupported output format for this command".into())
        }
    }
    pub fn run(self) -> Result<u8> {
        if let Command::Mcp(args) = self.command {
            mcp::run(args)?;
            return Ok(0);
        }
        let format = self.output_format()?;
        let mut command = Prepared::new(&self.command)?;
        let inputs = self.command.inputs();
        let mut sink: Box<dyn Write> = if let Some(path) = &self.output {
            if let Ok(dest) = path.canonicalize()
                && inputs
                    .iter()
                    .any(|p| std::fs::canonicalize(p).is_ok_and(|p| p == dest))
            {
                return Err("output would overwrite an input file".into());
            }
            Box::new(io::BufWriter::new(File::create(path)?))
        } else {
            Box::new(io::stdout().lock())
        };
        let mut writer = Writer::new(&mut sink, format, self.command.columns())?;
        let mut failures = false;
        let mut index = 0;
        let result = input::visit(inputs, self.input_format, |r| {
            let meta = Meta {
                index,
                id: r.id,
                input: r.input,
            };
            index += 1;
            if command.full_canvas() && r.structure.is_ok() {
                return Err("multiple structures require depict --grid".into());
            }
            let result = r
                .structure
                .and_then(|s| command.apply(&self.command, s, &meta, format));
            let error = match result {
                Ok(Item::Row(row)) => {
                    let error = row
                        .get("error")
                        .and_then(serde_json::Value::as_str)
                        .map(String::from);
                    writer.row(&meta, row)?;
                    error
                }
                Ok(Item::Text(text)) => {
                    writer.raw(&text)?;
                    None
                }
                Ok(Item::Skip) => None,
                Err(e) => {
                    if format.structured() {
                        writer.row(&meta, json!({"error":e.to_string()}))?
                    }
                    Some(e.to_string())
                }
            };
            if let Some(error) = error {
                failures = true;
                if self.strict {
                    return Err(format!("record {}: {error}", meta.index).into());
                }
                if !format.structured() {
                    eprintln!("record {}: {error}", meta.index)
                }
            }
            Ok(())
        });
        if result.is_ok() {
            command.finish(&self.command, &mut writer, failures)?
        }
        writer.finish()?;
        result?;
        Ok(if failures { 2 } else { 0 })
    }
}
