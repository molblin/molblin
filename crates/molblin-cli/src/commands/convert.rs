use super::Item;
use crate::{
    Result,
    input::Structure,
    output::{Format, sdf, smiles_line},
};
use clap::{Args, ValueEnum};
use molblin::{MdlVersion, MolExportOptions, Molecule, SmilesExportOptions};
use serde_json::json;
#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
pub enum Target {
    Smi,
    CanonicalSmi,
    IsomericSmi,
    Mol,
    V2000,
    V3000,
    Sdf,
    Rxn,
    RxnSmi,
}
#[derive(Args)]
pub struct Convert {
    pub inputs: Vec<String>,
    #[arg(long)]
    pub to: Option<Target>,
    #[arg(long = "2d")]
    pub coordinates: bool,
    #[arg(long)]
    pub cleanup: bool,
    /// Use integral bond orders for aromatic bonds.
    #[arg(long)]
    pub kekule: bool,
    /// Omit stereochemistry from the exported structure.
    #[arg(long)]
    pub no_stereo: bool,
}
impl Convert {
    fn prepare(&self, m: &Molecule, mdl: bool) -> Result<Molecule> {
        let mut m = if self.coordinates {
            m.generate_2d_coords()?
        } else {
            m.clone()
        };
        if self.cleanup {
            m = m.clean_up_2d(&Default::default())?
        }
        if mdl && (self.no_stereo || self.kekule) {
            let mut builder = molblin::MolBuilder::new();
            if let Some(title) = m.title() {
                builder = builder.with_title(title)
            }
            for atom in m.atoms() {
                builder.add_atom(atom.clone());
            }
            let kekule = self.kekule.then(|| m.aromaticity());
            if kekule
                .as_ref()
                .is_some_and(|k| k.has_unkekulizable_aromatic())
            {
                return Err("cannot assign integral bond orders to aromatic system".into());
            }
            let stereo = self.no_stereo.then(|| m.cip_stereo());
            for (i, bond) in m.bonds().iter().enumerate() {
                let mut bond = *bond;
                if let Some(order) = kekule.as_ref().and_then(|k| k.kekulized_order(i)) {
                    bond.order = order
                }
                if let Some(stereo) = &stereo {
                    // MDL infers double-bond stereo from 2D geometry. Mark
                    // stereogenic double bonds explicitly unspecified.
                    bond.stereo = if bond.order == molblin::BondOrder::Double
                        && stereo.double_bonds.contains_key(&i)
                    {
                        molblin::BondStereo::CrossedDouble
                    } else {
                        molblin::BondStereo::None
                    };
                }
                builder.add_bond(bond);
            }
            for bond in m.multi_center_bonds() {
                builder.add_multi_center_bond(bond.clone());
            }
            if !self.no_stereo {
                for group in m.stereo_groups() {
                    builder.add_stereo_group(group.clone());
                }
            }
            return Ok(builder.build()?);
        }
        Ok(m)
    }
    pub(super) fn apply(&self, s: &Structure, id: Option<&str>, format: Format) -> Result<Item> {
        self.apply_with_rxn_version(s, id, format, MdlVersion::Auto)
    }
    pub(crate) fn apply_with_rxn_version(
        &self,
        s: &Structure,
        id: Option<&str>,
        format: Format,
        version: MdlVersion,
    ) -> Result<Item> {
        let target = self.to.unwrap_or(if format == Format::Sdf {
            Target::Sdf
        } else {
            Target::Smi
        });
        let mdl = matches!(
            target,
            Target::Mol | Target::V2000 | Target::V3000 | Target::Sdf | Target::Rxn
        );
        let smiles = SmilesExportOptions {
            canonical: target != Target::Smi,
            isomeric: !self.no_stereo,
            kekule: self.kekule,
            ..Default::default()
        };
        let (text, is_smiles) = match s {
            Structure::Reaction(r) => {
                let mut reaction = molblin::ReactionBuilder::new();
                if let Some(title) = id.or(r.title()) {
                    reaction = reaction.with_title(title.replace(['\r', '\n'], " "))
                }
                if let Some(comment) = r.comment() {
                    reaction = reaction.with_comment(comment)
                }
                for m in r.reactants() {
                    reaction.add_reactant(self.prepare(m, mdl)?)
                }
                for m in r.agents() {
                    reaction.add_agent(self.prepare(m, mdl)?)
                }
                for m in r.products() {
                    reaction.add_product(self.prepare(m, mdl)?)
                }
                let r = reaction.build();
                match target {
                    Target::Rxn => (
                        molblin::io::mdl::export_rxn(
                            &r,
                            &molblin::io::mdl::RxnExportOptions {
                                mol: MolExportOptions {
                                    version,
                                    ..Default::default()
                                },
                            },
                        )?
                        .content,
                        false,
                    ),
                    Target::RxnSmi | Target::Smi | Target::CanonicalSmi | Target::IsomericSmi => (
                        molblin::io::export_reaction_smiles(
                            &r,
                            &molblin::io::ReactionSmilesExportOptions { smiles },
                        )?
                        .smiles,
                        true,
                    ),
                    _ => return Err("target requires a molecule".into()),
                }
            }
            Structure::Molecule(m) => {
                let mut m = self.prepare(m, mdl)?;
                if mdl && let Some(id) = id {
                    m = m
                        .to_builder()
                        .with_title(id.replace(['\r', '\n'], " "))
                        .build()?;
                }
                match target {
                    Target::Smi | Target::CanonicalSmi | Target::IsomericSmi => {
                        (m.to_smiles(&smiles)?, true)
                    }
                    Target::Sdf => (sdf(&m, id)?, false),
                    Target::Mol | Target::V2000 | Target::V3000 => (
                        m.to_molblock_with(&MolExportOptions {
                            version: match target {
                                Target::V2000 => MdlVersion::V2000,
                                Target::V3000 => MdlVersion::V3000,
                                _ => MdlVersion::Auto,
                            },
                            ..Default::default()
                        })?,
                        false,
                    ),
                    _ => return Err("target requires a reaction".into()),
                }
            }
        };
        if format.structured() {
            Ok(Item::Row(json!({"output":text})))
        } else if is_smiles {
            Ok(Item::Text(smiles_line(&text, id)))
        } else {
            Ok(Item::Text(text))
        }
    }
}
