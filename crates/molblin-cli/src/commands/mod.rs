pub mod alerts;
pub mod cluster;
pub mod convert;
pub mod depict;
pub mod fp;
pub mod info;
pub mod props;
pub mod sim;
pub mod standardize;
pub mod substructure;
pub mod validate;

use crate::{
    Result,
    input::Structure,
    output::{Format, Meta, Writer, sdf, smiles_line},
};
use clap::Subcommand;
use molblin::{BitVector, Molecule, SmartsPattern};
use serde_json::{Value, json};
use std::collections::BinaryHeap;

#[derive(Subcommand)]
pub enum Command {
    /// Serve cheminformatics tools over the Model Context Protocol.
    Mcp(crate::mcp::McpArgs),
    /// Describe molecular composition, rings and stereocenters.
    Info { inputs: Vec<String> },
    /// Report chemical validation diagnostics.
    Validate {
        inputs: Vec<String>,
        #[arg(long, default_value = "strict")]
        profile: validate::Profile,
    },
    /// Convert molecules or reactions between interchange formats.
    Convert(convert::Convert),
    /// Apply a standardization pipeline.
    Standardize {
        inputs: Vec<String>,
        #[arg(long, default_value = "default")]
        preset: standardize::Preset,
        #[arg(long)]
        audit: bool,
    },
    /// Calculate the complete medicinal chemistry profile.
    Props { inputs: Vec<String> },
    /// Search molecules for a SMARTS pattern.
    Match(substructure::Match),
    /// Screen structural alert catalogs.
    Alerts {
        inputs: Vec<String>,
        #[arg(long, value_delimiter = ',', default_value = "all")]
        catalog: Vec<alerts::Catalog>,
        #[arg(long)]
        only_flagged: bool,
    },
    /// Generate molecular fingerprints.
    Fp {
        inputs: Vec<String>,
        #[arg(long, default_value = "ecfp4")]
        kind: fp::Kind,
        #[arg(long, default_value = "hex")]
        encoding: fp::Encoding,
        #[command(flatten)]
        options: fp::FingerprintOptions,
    },
    /// Search a library by fingerprint similarity.
    Sim {
        inputs: Vec<String>,
        #[arg(long)]
        query: String,
        #[arg(long)]
        top_k: Option<usize>,
        #[arg(long,allow_negative_numbers=true,value_parser=finite)]
        threshold: Option<f64>,
        #[command(flatten)]
        options: sim::SearchOptions,
    },
    /// Cluster a library using the Butina algorithm.
    Cluster {
        inputs: Vec<String>,
        #[arg(long,default_value="0.35",value_parser=sim::nonnegative)]
        cutoff: f64,
        #[arg(long)]
        reordering: bool,
        #[command(flatten)]
        options: sim::SearchOptions,
    },
    /// Render a molecule, reaction or grid to SVG or PNG.
    Depict(depict::Depict),
}
fn finite(s: &str) -> std::result::Result<f64, String> {
    s.parse::<f64>()
        .ok()
        .filter(|n| n.is_finite())
        .ok_or_else(|| "expected a finite threshold".into())
}
impl Command {
    pub(crate) fn inputs(&self) -> &[String] {
        match self {
            Self::Info { inputs }
            | Self::Props { inputs }
            | Self::Validate { inputs, .. }
            | Self::Standardize { inputs, .. }
            | Self::Alerts { inputs, .. }
            | Self::Fp { inputs, .. }
            | Self::Sim { inputs, .. }
            | Self::Cluster { inputs, .. } => inputs,
            Self::Mcp(_) => &[],
            Self::Match(args) => &args.inputs,
            Self::Depict(args) => &args.inputs,
            Self::Convert(args) => &args.inputs,
        }
    }
    pub(crate) fn columns(&self) -> Vec<String> {
        let names = match self {
            Self::Info { .. } => {
                "canonical_smiles formula exact_mass molecular_weight atom_count bond_count ring_count aromatic_ring_count formal_charge stereocenters"
            }
            Self::Validate { .. } => "is_valid error_count warning_count diagnostics",
            Self::Convert(_) => "output",
            Self::Standardize { audit: true, .. } => "smiles changed audit",
            Self::Standardize { .. } => "smiles changed",
            Self::Props { .. } => return props::columns(),
            Self::Match(m) if m.count => "matched match_count",
            Self::Match(_) => "matched match_count atom_indices bond_indices",
            Self::Alerts { .. } => "has_alert alert_count alerts",
            Self::Fp { .. } => "num_bits fingerprint",
            Self::Sim { .. } => "similarity",
            Self::Cluster { .. } => {
                "cluster_id centroid_index centroid_id centroid_smiles size member_indices member_ids"
            }
            Self::Mcp(_) | Self::Depict(_) => "",
        };
        names.split_whitespace().map(String::from).collect()
    }
}
pub(crate) enum Item {
    Row(Value),
    Text(String),
    Skip,
}
fn molecule_output(m: &Molecule, id: Option<&str>, format: Format) -> Result<Item> {
    Ok(Item::Text(if format == Format::Sdf {
        sdf(m, id)?
    } else {
        smiles_line(&m.to_canonical_smiles()?, id)
    }))
}
pub(crate) enum Prepared {
    Simple,
    Match(SmartsPattern),
    Sim {
        query: BitVector,
        hits: BinaryHeap<sim::Hit>,
    },
    Cluster(cluster::Library),
    Depict(Box<depict::Canvas>),
}
impl Prepared {
    pub(crate) fn new(cmd: &Command) -> Result<Self> {
        Ok(match cmd {
            Command::Match(m) => Self::Match(SmartsPattern::parse(&m.smarts)?),
            Command::Sim { query, options, .. } => Self::Sim {
                query: options.query(query)?,
                hits: BinaryHeap::new(),
            },
            Command::Cluster { .. } => Self::Cluster(Default::default()),
            Command::Depict(args) => Self::Depict(Box::new(depict::Canvas::new(args)?)),
            _ => Self::Simple,
        })
    }
    pub(crate) fn full_canvas(&self) -> bool {
        matches!(self,Self::Depict(c) if c.has_single())
    }
    pub(crate) fn apply(
        &mut self,
        cmd: &Command,
        s: Structure,
        meta: &Meta,
        format: Format,
    ) -> Result<Item> {
        if let Command::Convert(args) = cmd {
            return args.apply(&s, meta.id.as_deref(), format);
        }
        if let (Self::Depict(canvas), Command::Depict(args)) = (&mut *self, cmd) {
            canvas.add(s, meta.id.clone(), args)?;
            return Ok(Item::Skip);
        }
        let m = s.molecule()?;
        let row = match (self, cmd) {
            (_, Command::Info { .. }) => info::info(m)?,
            (_, Command::Validate { profile, .. }) => validate::validate(m, *profile),
            (_, Command::Props { .. }) => props::props(m),
            (_, Command::Standardize { preset, audit, .. }) => {
                let result = standardize::apply(m, *preset)?;
                if !format.structured() {
                    return molecule_output(&result.molecule, meta.id.as_deref(), format);
                }
                let mut row = json!({"smiles":result.molecule.to_canonical_smiles()?,"changed":result.changed});
                if *audit {
                    row["audit"] = json!(result.steps)
                }
                row
            }
            (Self::Match(pattern), Command::Match(args)) => {
                let (keep, row) = args.search(pattern, m);
                if !format.structured() {
                    return if keep {
                        molecule_output(m, meta.id.as_deref(), format)
                    } else {
                        Ok(Item::Skip)
                    };
                }
                row
            }
            (
                _,
                Command::Alerts {
                    catalog,
                    only_flagged,
                    ..
                },
            ) => {
                let (flag, row) = alerts::screen(m, catalog);
                if *only_flagged && !flag {
                    return Ok(Item::Skip);
                }
                row
            }
            (
                _,
                Command::Fp {
                    kind,
                    encoding,
                    options,
                    ..
                },
            ) => options.encode(m, *kind, *encoding),
            (
                Self::Sim { query, hits },
                Command::Sim {
                    threshold,
                    top_k,
                    options,
                    ..
                },
            ) => {
                let fp = options.fingerprint.fingerprint(options.fp, m);
                let score = molblin::similarity(query, &fp, options.metric())?;
                if threshold.is_some_and(|min| score < min) {
                    return Ok(Item::Skip);
                }
                if let Some(k) = top_k {
                    sim::retain(
                        hits,
                        *k,
                        sim::Hit {
                            score,
                            meta: meta.clone(),
                        },
                    );
                    return Ok(Item::Skip);
                }
                json!({"similarity":score})
            }
            (Self::Cluster(library), Command::Cluster { options, .. }) => {
                library.add(m, meta.clone(), options)?;
                return Ok(Item::Skip);
            }
            _ => return Err("command was not initialized".into()),
        };
        Ok(Item::Row(row))
    }
    pub(crate) fn finish(self, cmd: &Command, out: &mut Writer<'_>, errors: bool) -> Result<()> {
        match (self, cmd) {
            (Self::Sim { hits, .. }, _) => {
                for hit in hits.into_sorted_vec() {
                    out.row(&hit.meta, hit.row())?
                }
            }
            (
                Self::Cluster(lib),
                Command::Cluster {
                    options,
                    cutoff,
                    reordering,
                    ..
                },
            ) => lib.write(out, options, *cutoff, *reordering)?,
            (Self::Depict(canvas), _) => match canvas.render(out.format)? {
                Some(bytes) => out.bytes(&bytes)?,
                None if !errors => return Err("expected at least one molecule or reaction".into()),
                None => (),
            },
            _ => (),
        }
        Ok(())
    }
}
