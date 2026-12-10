//! Ordered molecular standardization and its per-step audit trail (UC-M2).
use super::*;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum StandardizeStepKind {
    DisconnectMetals,
    Normalize,
    Reionize,
    StripSalts,
    LargestFragment,
    Uncharge,
    CanonicalizeTautomer,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct StandardizeStep {
    pub kind: StandardizeStepKind,
    pub changed: bool,
    pub before_smiles: String,
    pub after_smiles: String,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StandardizeOptions {
    pub disconnect_metals: bool,
    pub metal_options: MetalDisconnectOptions,
    pub normalize: bool,
    pub normalize_options: NormalizeOptions,
    pub reionize: bool,
    pub reionize_options: ReionizeOptions,
    pub strip_salts: bool,
    pub salt_options: SaltStripOptions,
    pub largest_fragment: bool,
    pub fragment_options: LargestFragmentOptions,
    pub uncharge: bool,
    pub uncharge_options: UnchargeOptions,
    pub canonicalize_tautomer: bool,
    pub tautomer_options: TautomerOptions,
    /// Reapply enabled cleanup operations to the selected canonical tautomer.
    /// RDKit includes this pass in its tautomer-parent operation.
    pub cleanup_after_tautomer: bool,
}
impl Default for StandardizeOptions {
    fn default() -> Self {
        Self {
            disconnect_metals: true,
            metal_options: Default::default(),
            normalize: true,
            normalize_options: Default::default(),
            reionize: true,
            reionize_options: Default::default(),
            strip_salts: false,
            salt_options: Default::default(),
            largest_fragment: true,
            fragment_options: Default::default(),
            uncharge: true,
            uncharge_options: Default::default(),
            canonicalize_tautomer: false,
            tautomer_options: Default::default(),
            cleanup_after_tautomer: false,
        }
    }
}

impl StandardizeOptions {
    pub fn rdkit_cleanup() -> Self {
        Self {
            largest_fragment: false,
            uncharge: false,
            ..Self::default()
        }
    }
    pub fn fragment_parent() -> Self {
        Self {
            largest_fragment: true,
            ..Self::rdkit_cleanup()
        }
    }
    /// RDKit retains fragments and charge when computing the tautomer parent.
    pub fn tautomer_parent() -> Self {
        Self {
            canonicalize_tautomer: true,
            cleanup_after_tautomer: true,
            tautomer_options: TautomerOptions {
                include_default_transforms: false,
                custom_transforms: tautomer::parent_transforms().to_vec(),
                ..Default::default()
            },
            ..Self::rdkit_cleanup()
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct StandardizeResult {
    pub molecule: Molecule,
    pub changed: bool,
    pub steps: Vec<StandardizeStep>,
}

pub fn standardize_default(molecule: &Molecule) -> ChemResult<StandardizeResult> {
    standardize(molecule, &StandardizeOptions::default())
}

pub fn standardize(
    molecule: &Molecule,
    options: &StandardizeOptions,
) -> ChemResult<StandardizeResult> {
    use StandardizeStepKind::*;
    let mut current = molecule.clone();
    let mut steps = Vec::new();
    let smiles = |m: &Molecule| {
        if m.is_empty() {
            Ok(String::new())
        } else {
            m.to_canonical_smiles()
        }
    };
    let mut before = smiles(molecule)?;
    let mut run = |kind, transform: &dyn Fn(&Molecule) -> ChemResult<Molecule>| -> ChemResult<()> {
        current = transform(&current)?;
        let after = smiles(&current)?;
        steps.push(StandardizeStep {
            kind,
            changed: before != after,
            after_smiles: after.clone(),
            before_smiles: std::mem::replace(&mut before, after),
        });
        Ok(())
    };
    if options.disconnect_metals {
        run(DisconnectMetals, &|m| {
            m.disconnect_metals_with(&options.metal_options)
        })?;
    }
    if options.normalize {
        run(Normalize, &|m| m.normalize_with(&options.normalize_options))?;
    }
    if options.reionize {
        run(Reionize, &|m| m.reionize_with(&options.reionize_options))?;
    }
    if options.strip_salts {
        run(StripSalts, &|m| m.strip_salts(&options.salt_options))?;
    }
    if options.largest_fragment {
        run(LargestFragment, &|m| {
            m.largest_fragment_with(&options.fragment_options)
        })?;
    }
    if options.uncharge {
        run(Uncharge, &|m| m.uncharge_with(&options.uncharge_options))?;
    }
    if options.canonicalize_tautomer {
        run(CanonicalizeTautomer, &|m| {
            let mut parent = m.canonicalize_tautomer_with(&options.tautomer_options)?;
            // A newly exposed acid or base may change the preferred charge sites.
            // Include RDKit's closing cleanup in the parent step's after_smiles.
            if options.cleanup_after_tautomer {
                if options.disconnect_metals {
                    parent = parent.disconnect_metals_with(&options.metal_options)?;
                }
                if options.normalize {
                    parent = parent.normalize_with(&options.normalize_options)?;
                }
                if options.reionize {
                    parent = parent.reionize_with(&options.reionize_options)?;
                }
            }
            Ok(parent)
        })?;
    }
    Ok(StandardizeResult {
        molecule: current,
        changed: steps.iter().any(|s| s.changed),
        steps,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use StandardizeStepKind::*;

    #[test]
    fn presets_have_contiguous_audits_and_stable_products() -> ChemResult<()> {
        let m = Molecule::from_smiles("CC(O)=C.[Cl-]")?;
        for (options, kinds) in [
            (
                StandardizeOptions::default(),
                vec![
                    DisconnectMetals,
                    Normalize,
                    Reionize,
                    LargestFragment,
                    Uncharge,
                ],
            ),
            (
                StandardizeOptions::rdkit_cleanup(),
                vec![DisconnectMetals, Normalize, Reionize],
            ),
            (
                StandardizeOptions::fragment_parent(),
                vec![DisconnectMetals, Normalize, Reionize, LargestFragment],
            ),
            (
                StandardizeOptions::tautomer_parent(),
                vec![DisconnectMetals, Normalize, Reionize, CanonicalizeTautomer],
            ),
            (
                StandardizeOptions {
                    strip_salts: true,
                    canonicalize_tautomer: true,
                    ..Default::default()
                },
                vec![
                    DisconnectMetals,
                    Normalize,
                    Reionize,
                    StripSalts,
                    LargestFragment,
                    Uncharge,
                    CanonicalizeTautomer,
                ],
            ),
        ] {
            let res = m.standardize_with(&options)?;
            assert_eq!(res.steps.iter().map(|s| s.kind).collect::<Vec<_>>(), kinds);
            let mut prev = m.to_canonical_smiles()?;
            for s in &res.steps {
                assert_eq!(s.before_smiles, prev);
                assert_eq!(s.changed, s.before_smiles != s.after_smiles);
                prev.clone_from(&s.after_smiles);
            }
            assert_eq!(res.changed, res.steps.iter().any(|s| s.changed));
            assert_eq!(prev, res.molecule.to_canonical_smiles()?);
            assert!(!res.molecule.standardize_with(&options)?.changed);
        }
        Ok(())
    }

    #[test]
    fn empty_input_and_disabled_steps() -> ChemResult<()> {
        let empty = crate::MolBuilder::new().build()?;
        let out = empty.standardize()?;
        assert!(!out.changed);
        assert_eq!(out.molecule, empty);
        assert!(
            out.steps
                .iter()
                .all(|s| s.before_smiles.is_empty() && s.after_smiles.is_empty())
        );
        let options = StandardizeOptions {
            disconnect_metals: false,
            normalize: false,
            reionize: false,
            ..StandardizeOptions::rdkit_cleanup()
        };
        let m = Molecule::from_smiles("CC=O.[Cl-]")?;
        let out = m.standardize_with(&options)?;
        assert_eq!(out.molecule, m);
        assert!(!out.changed);
        assert!(out.steps.is_empty());
        Ok(())
    }
}
