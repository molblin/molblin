use std::sync::OnceLock;

use serde::Deserialize;

use super::extract_atoms_subset;
use crate::substructure::{AtomPrimitive, Expr, TargetContext};
use crate::{ChemResult, Molecule, SmartsPattern};

#[derive(Debug, Clone, PartialEq, Eq, Deserialize)]
pub struct SaltEntry {
    pub name: String,
    pub smarts: String,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SaltStripOptions {
    pub include_default_salts: bool,
    pub custom_salts: Vec<String>,
    /// Keep the deterministic largest fragment when every component matches.
    pub keep_if_all_salts: bool,
}

impl Default for SaltStripOptions {
    fn default() -> Self {
        Self {
            include_default_salts: true,
            custom_salts: Vec::new(),
            keep_if_all_salts: true,
        }
    }
}

struct CompiledSalt {
    pattern: SmartsPattern,
    explicit_h: bool,
}

fn mentions_hydrogen(expr: &Expr<AtomPrimitive>) -> bool {
    match expr {
        Expr::Primitive(AtomPrimitive::AtomicNumber(1) | AtomPrimitive::AliphaticElement(1)) => {
            true
        }
        Expr::And(terms) | Expr::Or(terms) => terms.iter().any(mentions_hydrogen),
        _ => false,
    }
}

impl CompiledSalt {
    fn parse(text: &str) -> ChemResult<Self> {
        let pattern = SmartsPattern::parse(text)?;
        let explicit_h = pattern.atoms().iter().any(|a| mentions_hydrogen(&a.expr));
        Ok(Self {
            pattern,
            explicit_h,
        })
    }

    fn matches(&self, fragment: &Molecule, context: &TargetContext, heavy: usize) -> bool {
        let count = self.pattern.atom_count();
        if count == fragment.atom_count() {
            return self
                .pattern
                .has_match_in_context(fragment, context, &Default::default());
        }
        if self.explicit_h || count != heavy {
            return false;
        }
        // A wildcard can map to a drawn H. Check the actual embedding in this case.
        self.pattern
            .find_matches_in_context(fragment, context, &Default::default())
            .iter()
            .any(|m| {
                m.atoms
                    .iter()
                    .all(|&i| fragment.atoms()[i].atomic_number() != Some(1))
            })
    }
}

struct Catalog {
    entries: Vec<SaltEntry>,
    patterns: Vec<CompiledSalt>,
}

fn catalog() -> &'static Catalog {
    static CATALOG: OnceLock<Catalog> = OnceLock::new();
    CATALOG.get_or_init(|| {
        let entries: Vec<SaltEntry> = serde_json::from_str(include_str!("../../data/salts.json"))
            .expect("valid embedded salts.json");
        let patterns = entries
            .iter()
            .map(|entry| {
                CompiledSalt::parse(&entry.smarts)
                    .unwrap_or_else(|e| panic!("invalid embedded salt {}: {e}", entry.name))
            })
            .collect();
        Catalog { entries, patterns }
    })
}

pub fn builtin_salts() -> &'static [SaltEntry] {
    &catalog().entries
}

pub fn strip_salts_default(molecule: &Molecule) -> ChemResult<Molecule> {
    strip_salts(molecule, &Default::default())
}

pub fn strip_salts(molecule: &Molecule, options: &SaltStripOptions) -> ChemResult<Molecule> {
    let custom = options
        .custom_salts
        .iter()
        .map(|s| CompiledSalt::parse(s))
        .collect::<ChemResult<Vec<_>>>()?;
    let defaults = if options.include_default_salts {
        catalog().patterns.as_slice()
    } else {
        &[]
    };
    let mut keep = Vec::new();
    for component in molecule.components().components {
        let fragment = extract_atoms_subset(molecule, &component.atoms)?;
        let heavy = fragment
            .atoms()
            .iter()
            .filter(|a| a.atomic_number() != Some(1))
            .count();
        let context = TargetContext::from_molecule(&fragment);
        if !defaults
            .iter()
            .chain(&custom)
            .any(|salt| salt.matches(&fragment, &context, heavy))
        {
            keep.extend(component.atoms);
        }
    }
    if keep.len() == molecule.atom_count() {
        Ok(molecule.clone())
    } else if keep.is_empty() && options.keep_if_all_salts {
        molecule.largest_fragment()
    } else {
        keep.sort_unstable();
        extract_atoms_subset(molecule, &keep)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn custom(pattern: &str) -> SaltStripOptions {
        SaltStripOptions {
            custom_salts: vec![pattern.into()],
            include_default_salts: false,
            keep_if_all_salts: false,
        }
    }

    #[test]
    fn catalog_and_whole_fragment_matching() -> ChemResult<()> {
        assert!(builtin_salts().iter().any(|e| e.name == "choline"));
        let mol = Molecule::from_smiles("Clc1ccccc1.[Cl-].Cl")?;
        assert_eq!(mol.strip_salts_default()?.atom_count(), 7);
        assert_eq!(mol.strip_salts(&custom("Cl"))?.atom_count(), 7);
        assert!(mol.strip_salts(&custom("[")).is_err());
        Ok(())
    }

    #[test]
    fn drawn_hydrogens_count_toward_explicit_h_queries_only() -> ChemResult<()> {
        let water = Molecule::from_smiles("[H]O[H]")?;
        assert_eq!(water.atom_count(), 3);
        assert!(water.strip_salts(&custom("[OH2]"))?.is_empty());
        assert_eq!(water.strip_salts(&custom("[#1]O"))?, water);
        assert!(water.strip_salts(&custom("[#1]O[#1]"))?.is_empty());
        Ok(())
    }

    #[test]
    fn fallback_keeps_one_largest_salt_independent_of_input_order() -> ChemResult<()> {
        for input in ["[Cl-].CCO.O", "O.CCO.[Cl-]"] {
            let mol = Molecule::from_smiles(input)?;
            assert_eq!(mol.strip_salts_default()?.atom_count(), 3);
            assert!(
                mol.strip_salts(&SaltStripOptions {
                    keep_if_all_salts: false,
                    ..Default::default()
                })?
                .is_empty()
            );
        }
        Ok(())
    }
}
