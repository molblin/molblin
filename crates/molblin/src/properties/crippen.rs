//! Wildman–Crippen (1999) logP and molar refractivity (FR-3.4.2.1).
use crate::{
    Atom, BondOrder, Molecule, SmartsPattern, SubstructureOptions, substructure::TargetContext,
};
use serde::{Deserialize, Serialize};
use std::sync::OnceLock;

#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct CrippenResult {
    pub logp: f64,
    pub mr: f64,
}

struct Rule {
    pattern: SmartsPattern,
    contribution: (f64, f64),
}

fn rules() -> &'static [Rule] {
    #[derive(Deserialize)]
    struct AtomType<'a> {
        id: &'a str,
        smarts: Vec<&'a str>,
        logp: f64,
        mr: f64,
    }
    // RDKit Crippen.cpp defaultParamData, copyright Greg Landrum and Rational Discovery LLC (BSD).
    static RULES: OnceLock<Vec<Rule>> = OnceLock::new();
    RULES.get_or_init(|| {
        let types: Vec<AtomType> = serde_json::from_str(include_str!("../../data/crippen.json"))
            .expect("valid embedded Wildman-Crippen table");
        let mut rules = Vec::new();
        for t in types {
            for smarts in t.smarts {
                rules.push(Rule {
                    pattern: SmartsPattern::parse(smarts).unwrap_or_else(|e| {
                        panic!("invalid embedded {} SMARTS {smarts}: {e}", t.id)
                    }),
                    contribution: (t.logp, t.mr),
                });
            }
        }
        rules
    })
}

/// Input atom order. Implicit hydrogen contributions accrue to their parent;
/// explicit (including isotopic) hydrogens have their own entries.
pub fn crippen_atom_contribs(mol: &Molecule) -> Vec<(f64, f64)> {
    if mol.is_empty() {
        return Vec::new();
    }
    let mut parents = Vec::new();
    for (i, v) in mol.valence().iter().enumerate() {
        if mol.atoms()[i].atomic_number() != Some(1) {
            parents.extend(std::iter::repeat_n(i, usize::from(v.implicit_hydrogens)));
        }
    }
    let expanded;
    let target = if parents.is_empty() {
        mol
    } else {
        let mut builder = mol.to_builder();
        let hydrogen = Atom::new(1).expect("hydrogen is a supported element");
        for &parent in &parents {
            let h = builder.add_atom(hydrogen.clone());
            builder.add_bond_with_order(parent, h, BondOrder::Single);
        }
        expanded = builder
            .build_for_validation()
            .expect("appending fresh terminal hydrogens preserves graph invariants");
        &expanded
    };

    let ctx = TargetContext::from_molecule(target);
    // Distinct mappings can type different first atoms on the same atom set.
    let options = SubstructureOptions {
        uniquify: false,
        ..Default::default()
    };
    let mut typed = vec![None; target.atom_count()];
    for rule in rules() {
        for hit in rule.pattern.find_matches_in_context(target, &ctx, &options) {
            typed[hit.atoms[0]].get_or_insert(rule.contribution);
        }
    }
    let mut values: Vec<_> = typed.into_iter().map(Option::unwrap_or_default).collect();
    for (parent, (logp, mr)) in parents.into_iter().zip(values.split_off(mol.atom_count())) {
        values[parent].0 += logp;
        values[parent].1 += mr;
    }
    values
}

pub fn crippen_descriptors(mol: &Molecule) -> CrippenResult {
    let mut result = CrippenResult::default();
    for (logp, mr) in crippen_atom_contribs(mol) {
        result.logp += logp;
        result.mr += mr;
    }
    result
}

pub fn crippen_logp(mol: &Molecule) -> f64 {
    crippen_descriptors(mol).logp
}

pub fn crippen_mr(mol: &Molecule) -> f64 {
    crippen_descriptors(mol).mr
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rdkit_reference_descriptors() {
        // FR-3.4.2.1. Fixed reference totals also run on systems without RDKit.
        for (smiles, logp, mr, tpsa, tpsa_sp) in [
            ("CC(=O)Oc1ccccc1C(=O)O", 1.3101, 44.7103, 63.6, 63.6),
            ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", -1.0293, 51.196, 61.82, 61.82),
            ("CC(C)Cc1ccc(C(C)C(=O)O)cc1", 3.0732, 61.0348, 37.3, 37.3),
            ("CC(=O)Nc1ccc(O)cc1", 1.3506, 42.4105, 49.33, 49.33),
            (
                "CC(C)n1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)c1CCC(O)CC(O)CC(=O)O",
                6.3136,
                157.2466,
                111.79,
                111.79,
            ),
            (
                "COc1ccc2nccc([C@@H](O)[C@H]3C[C@@H]4CCN3C[C@@H]4C=C)c2c1",
                3.1732,
                95.0268,
                45.59,
                45.59,
            ),
            (
                "Oc1ccc2c3c1O[C@H]1[C@@H](O)C=C[C@H]4[C@@H](C2)N(C)CC[C@]341",
                1.1981,
                77.5766,
                52.93,
                52.93,
            ),
            (
                "CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(=O)O",
                0.8608,
                85.8045,
                86.71,
                112.01,
            ),
            ("c1ccncc1", 1.0816, 24.237, 12.89, 12.89),
            ("c1cc[nH]c1", 1.0147, 20.7927, 15.79, 15.79),
            ("c1ncc[nH]1", 0.4097, 18.5877, 28.68, 28.68),
            ("c1ccc2[nH]ccc2c1", 2.1679, 38.2987, 15.79, 15.79),
            ("c1ccc2ncccc2c1", 2.2348, 41.743, 12.89, 12.89),
            ("c1nnn[nH]1", -0.8003, 14.1777, 54.46, 54.46),
            ("c1ccsc1", 1.7481, 24.319, 0.0, 28.24),
            ("c1ccoc1", 1.2796, 18.708, 13.14, 13.14),
            ("c1ocnc1", 0.6746, 16.503, 26.03, 26.03),
            ("c1scnc1", 1.1431, 22.114, 12.89, 41.13),
            ("FC(Cl)(Br)I", 2.6359, 32.639, 0.0, 0.0),
            ("C[N+](=O)[O-]", -0.1071, 12.9184, 43.14, 43.14),
            ("CS(=O)C", -0.0053, 19.9904, 17.07, 36.28),
            ("CS(=O)(=O)C", -0.3392, 20.7678, 34.14, 42.52),
            ("CS(=O)(=O)N", -1.0953, 19.0312, 60.16, 68.54),
            ("OP(=O)(O)O", -0.9286, 14.2629, 77.76, 87.57),
            ("CP(=O)(O)O", -0.2061, 17.9681, 57.53, 67.34),
            ("CS", 0.546, 14.91, 0.0, 38.8),
            ("CSC", 0.9792, 19.439, 0.0, 25.3),
            ("C1CO1", 0.0166, 10.819, 12.53, 12.53),
            ("C1CN1", -0.4104, 12.8697, 21.94, 21.94),
            ("C1CS1", 0.7332, 17.325, 0.0, 25.3),
            ("[NH4+]", 0.3762, 5.9848, 36.5, 36.5),
            ("CC(=O)[O-]", -1.2438, 10.681, 40.13, 40.13),
            ("[NH3+]CC(=O)[O-]", -3.0218, 12.7621, 67.77, 67.77),
            ("c1cc[nH+]cc1", 0.5007, 22.9977, 14.14, 14.14),
            ("C[N+](C)(C)C", 0.3224, 23.9564, 0.0, 0.0),
            ("[Fe+2]", -0.0025, 0.0, 0.0, 0.0),
            ("C[Al]C", 0.7868, 17.482, 0.0, 0.0),
            ("[CH3]", 0.45029, 6.414, 0.0, 0.0),
            ("[Cl-].[Na+]", -5.992, 0.0, 0.0, 0.0),
            ("*", 0.0, 0.0, 0.0, 0.0),
        ] {
            let m = Molecule::from_smiles(smiles).unwrap();
            let result = m.crippen_descriptors();
            for (actual, expected) in [
                (result.logp, logp),
                (result.mr, mr),
                (m.tpsa(), tpsa),
                (
                    m.tpsa_with(&crate::TpsaOptions {
                        include_sand_p: true,
                    }),
                    tpsa_sp,
                ),
            ] {
                assert!(
                    (actual - expected).abs() < 1e-6,
                    "{smiles}: {actual} != {expected}"
                );
            }
        }
    }

    #[test]
    fn explicit_hydrogens_keep_their_own_entries() {
        let water = Molecule::from_smiles("O").unwrap();
        let explicit = Molecule::from_smiles("[H]O[H]").unwrap();
        assert_eq!(
            crippen_atom_contribs(&explicit),
            [(-0.2677, 1.395), (-0.2893, 0.8238), (-0.2677, 1.395)]
        );
        assert_eq!(crippen_atom_contribs(&water).len(), 1);
        assert!((explicit.crippen_logp() - water.crippen_logp()).abs() < 1e-12);
        assert!((explicit.crippen_mr() - water.crippen_mr()).abs() < 1e-12);
    }

    #[test]
    fn empty_graph() {
        let mol = crate::MolBuilder::new().build().unwrap();
        assert!(crippen_atom_contribs(&mol).is_empty());
        assert_eq!(mol.crippen_descriptors(), CrippenResult::default());
    }
}
