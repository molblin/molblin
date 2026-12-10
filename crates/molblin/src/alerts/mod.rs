//! Structural alerts (M3-04) using the SMARTS matcher (FR-6.2.2.3).
mod catalog;
pub use catalog::{AlertCatalog, AlertCatalogKind, AlertRule, builtin_alert_rules};

use crate::{ColorRgba, HighlightSpec, Molecule, substructure::TargetContext};
use serde::{Deserialize, Serialize};

/// One triggered rule. Indices are the sorted union of its unique matches
/// in the original molecule, including any explicit hydrogen atoms.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct AlertMatch {
    pub catalog: String,
    pub name: String,
    pub description: String,
    pub smarts: String,
    pub atom_indices: Vec<usize>,
    pub bond_indices: Vec<usize>,
}

impl AlertMatch {
    pub fn to_highlight_spec(&self, color: ColorRgba) -> HighlightSpec {
        HighlightSpec::from_atoms(self.atom_indices.iter().copied(), color)
            .with_bonds(self.bond_indices.iter().copied(), color)
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct AlertReport {
    pub catalogs_screened: Vec<String>,
    pub matches: Vec<AlertMatch>,
}

impl AlertReport {
    pub fn is_clean(&self) -> bool {
        self.matches.is_empty()
    }
    pub fn has_alerts(&self) -> bool {
        !self.is_clean()
    }
    pub fn len(&self) -> usize {
        self.matches.len()
    }
    pub fn is_empty(&self) -> bool {
        self.matches.is_empty()
    }
    pub fn to_highlight_spec(&self, color: ColorRgba) -> HighlightSpec {
        HighlightSpec::from_atoms(
            self.matches
                .iter()
                .flat_map(|m| m.atom_indices.iter().copied()),
            color,
        )
        .with_bonds(
            self.matches
                .iter()
                .flat_map(|m| m.bond_indices.iter().copied()),
            color,
        )
    }
}

fn context(mol: &Molecule) -> TargetContext {
    mol.with_perception(|m, p| {
        TargetContext::from_perception(m, &p.rings, &p.aromatic, &p.valences)
    })
}

/// Stop as soon as a rule in a selected catalog matches.
pub fn has_alert(mol: &Molecule, catalogs: &[AlertCatalogKind]) -> bool {
    if mol.is_empty() || catalogs.is_empty() {
        return false;
    }
    let ctx = context(mol);
    catalog::selected(catalogs).any(|leaf| {
        leaf.catalog()
            .compiled()
            .any(|(_, pattern)| pattern.has_match_in_context(mol, &ctx, &Default::default()))
    })
}

pub fn screen_alerts(mol: &Molecule, catalogs: &[AlertCatalogKind]) -> AlertReport {
    screen_alerts_with_custom(mol, catalogs, &[])
}

pub fn screen_catalog(mol: &Molecule, catalog: &AlertCatalog) -> AlertReport {
    screen_alerts_with_custom(mol, &[], &[catalog])
}

/// Screen built-ins once in canonical leaf order, followed by custom catalogs
/// in argument order. Each catalog retains its rule definition order.
pub fn screen_alerts_with_custom(
    mol: &Molecule,
    catalogs: &[AlertCatalogKind],
    custom: &[&AlertCatalog],
) -> AlertReport {
    let catalogs_screened = catalog::selected(catalogs)
        .map(|leaf| leaf.kind.as_str().to_owned())
        .chain(custom.iter().map(|c| c.name().to_owned()))
        .collect();
    let mut report = AlertReport {
        catalogs_screened,
        matches: Vec::new(),
    };
    if mol.is_empty() || report.catalogs_screened.is_empty() {
        return report;
    }
    let ctx = context(mol);
    for catalog in catalog::selected(catalogs)
        .map(|leaf| leaf.catalog())
        .chain(custom.iter().copied())
    {
        for (rule, pattern) in catalog.compiled() {
            let hits = pattern.find_unique_matches_in_context(mol, &ctx);
            if hits.is_empty() {
                continue;
            }
            let mut atoms = Vec::new();
            let mut bonds = Vec::new();
            for hit in hits {
                atoms.extend(hit.atoms);
                bonds.extend(hit.bonds);
            }
            atoms.sort_unstable();
            atoms.dedup();
            bonds.sort_unstable();
            bonds.dedup();
            report.matches.push(AlertMatch {
                catalog: rule.catalog.clone(),
                name: rule.name.clone(),
                description: rule.description.clone(),
                smarts: rule.smarts.clone(),
                atom_indices: atoms,
                bond_indices: bonds,
            });
        }
    }
    report
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{ChemResult, DepictOptions, MolBuilder};
    use AlertCatalogKind::*;

    #[test]
    fn embedded_rules_compile_in_definition_order() {
        for (kind, count) in [
            (PainsA, 16),
            (PainsB, 55),
            (PainsC, 409),
            (Pains, 480),
            (Brenk, 105),
            (Nih, 180),
            (All, 765),
        ] {
            assert_eq!(builtin_alert_rules(kind).len(), count);
        }
        let all = builtin_alert_rules(All);
        assert_eq!(all[0].name, "ene_six_het_A(483)");
        assert_eq!(all[480].name, ">_2_ester_groups");
        assert!(
            all.iter()
                .all(|r| r.reference.is_some() && !r.description.is_empty())
        );
    }

    #[test]
    fn leaf_alerts_and_clean_targets() -> ChemResult<()> {
        for (kind, smiles, name) in [
            (PainsA, "O=C1C=CC(=O)C=C1", "quinone_A(370)"),
            (PainsB, "Oc1ccccc1O", "catechol_A(92)"),
            (PainsC, "c1ccccc1NC(=S)NCCCN(C)c1ccccc1", "thio_urea_A(12)"),
            (Brenk, "CC=O", "aldehyde"),
            (Nih, "CC(O)C#N", "cyanohydrin"),
        ] {
            let mol = Molecule::from_smiles(smiles)?;
            assert!(mol.has_alert(&[kind]));
            assert!(
                mol.screen_alerts(&[kind])
                    .matches
                    .iter()
                    .any(|m| m.name == name && m.catalog == kind.as_str())
            );
        }
        for mol in [MolBuilder::new().build()?, Molecule::from_smiles("CCO")?] {
            let report = mol.screen_alerts(&[Nih, PainsB, All, Pains, All]);
            assert!(report.is_clean() && !mol.has_alert(&[All]));
            assert_eq!(
                report.catalogs_screened,
                ["PAINS_A", "PAINS_B", "PAINS_C", "BRENK", "NIH"]
            );
        }
        Ok(())
    }

    fn rule(catalog: &str, smarts: &str) -> AlertRule {
        AlertRule {
            catalog: catalog.into(),
            name: smarts.into(),
            description: String::new(),
            reference: None,
            smarts: smarts.into(),
        }
    }

    #[test]
    fn custom_rules_and_multi_site_highlights() -> ChemResult<()> {
        let mol = Molecule::from_smiles("O=CC.CC=O")?;
        let mut carbonyl = AlertCatalog::new("carbonyl");
        assert!(carbonyl.is_empty());
        assert!(carbonyl.add_rule(rule("carbonyl", "[")).is_err());
        carbonyl.add_rule(rule("carbonyl", "C=O"))?;
        assert_eq!(carbonyl.len(), 1);
        let alkyl = AlertCatalog::new("alkyl").with_rule(rule("alkyl", "C-C"))?;
        let empty = AlertCatalog::from_rules("empty", [])?;
        assert!(mol.screen_catalog(&empty).is_empty());
        let report = screen_alerts_with_custom(&mol, &[Brenk, Brenk], &[&alkyl, &carbonyl]);
        assert_eq!(report.catalogs_screened, ["BRENK", "alkyl", "carbonyl"]);
        assert_eq!(
            report
                .matches
                .iter()
                .map(|m| m.name.as_str())
                .collect::<Vec<_>>(),
            ["aldehyde", "C-C", "C=O"]
        );
        let hit = &report.matches[2];
        assert_eq!(hit.atom_indices, [0, 1, 4, 5]);
        assert_eq!(hit.bond_indices, [0, 3]);
        let color = ColorRgba::rgb(10, 20, 30);
        let highlights = report.to_highlight_spec(color);
        assert_eq!(
            hit.to_highlight_spec(color),
            HighlightSpec::from_atoms([0, 1, 4, 5], color).with_bonds([0, 3], color)
        );
        assert_eq!(
            highlights,
            HighlightSpec::from_atoms(0..6, color).with_bonds(0..4, color)
        );
        let svg = mol.to_svg_with(&DepictOptions {
            highlights,
            ..Default::default()
        })?;
        assert!(svg.contains("fill=\"#0a141e\"") && svg.contains("stroke=\"#0a141e\""));
        Ok(())
    }
}
