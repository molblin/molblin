//! Ertl (2000) topological polar surface area in square angstroms (FR-3.4.2.1).
use crate::{BondOrder, Molecule};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
pub struct TpsaOptions {
    /// Include sulfur and phosphorus fragment contributions.
    pub include_sand_p: bool,
}

/// Contributions in input atom order, including zero entries for hydrogens.
pub fn tpsa_atom_contribs(mol: &Molecule, options: &TpsaOptions) -> Vec<f64> {
    let (rings, aromatic, valences) = mol.ring_aromaticity_valences();
    mol.atoms()
        .iter()
        .enumerate()
        .map(|(i, atom)| {
            let z = match atom.atomic_number() {
                Some(z @ (7 | 8)) => z,
                Some(z @ (15 | 16)) if options.include_sand_p => z,
                _ => return 0.0,
            };
            let mut h = usize::from(valences[i].implicit_hydrogens);
            let mut bonds = [0usize; 4]; // single, double, triple, aromatic
            let mut degree = 0;
            for (idx, bond) in mol.incident_bonds(i) {
                let neighbor = if bond.from == i { bond.to } else { bond.from };
                if mol.atoms()[neighbor].atomic_number() == Some(1) {
                    h += 1;
                    continue;
                }
                degree += 1;
                if aromatic.is_bond_aromatic(idx) || bond.order.is_aromatic() {
                    bonds[3] += 1;
                } else {
                    match bond.order {
                        BondOrder::Single => bonds[0] += 1,
                        BondOrder::Double => bonds[1] += 1,
                        BondOrder::Triple => bonds[2] += 1,
                        _ => {}
                    }
                }
            }
            let triangle = rings.smallest_ring_size_for_atom(i) == Some(3);
            // Ertl Table 1, in RDKit MolSurf.cpp order. Each tabulated environment
            // accounts for every heavy neighbor with one of the four bond types.
            match (z, atom.formal_charge, h, degree, bonds) {
                (7, 0, 0, 1, [0, 0, 1, 0]) => 23.79,
                (7, 0, 1, 1, [0, 1, 0, 0]) => 23.85,
                (7, 0, 2, 1, [1, 0, 0, 0]) => 26.02,
                (7, 1, 2, 1, [0, 1, 0, 0]) => 25.59,
                (7, 1, 3, 1, [1, 0, 0, 0]) => 27.64,
                (7, 0, 0, 2, [1, 1, 0, 0]) => 12.36,
                (7, 0, 0, 2, [0, 1, 1, 0]) => 13.60,
                (7, 0, 1, 2, [2, 0, 0, 0]) if triangle => 21.94,
                (7, 0, 1, 2, [2, 0, 0, 0]) => 12.03,
                (7, 1, 0, 2, [1, 0, 1, 0]) => 4.36,
                (7, 1, 1, 2, [1, 1, 0, 0]) => 13.97,
                (7, 1, 2, 2, [2, 0, 0, 0]) => 16.61,
                (7, 0, 0, 2, [0, 0, 0, 2]) => 12.89,
                (7, 0, 1, 2, [0, 0, 0, 2]) => 15.79,
                (7, 1, 1, 2, [0, 0, 0, 2]) => 14.14,
                (7, 0, 0, 3, [3, 0, 0, 0]) if triangle => 3.01,
                (7, 0, 0, 3, [3, 0, 0, 0]) => 3.24,
                (7, 0, 0, 3, [1, 2, 0, 0]) => 11.68,
                (7, 1, 0, 3, [2, 1, 0, 0]) => 3.01,
                (7, 1, 1, 3, [3, 0, 0, 0]) => 4.44,
                (7, 0, 0, 3, [0, 0, 0, 3]) => 4.41,
                (7, 0, 0, 3, [1, 0, 0, 2]) => 4.93,
                (7, 0, 0, 3, [0, 1, 0, 2]) => 8.39,
                (7, 1, 0, 3, [0, 0, 0, 3]) => 4.10,
                (7, 1, 0, 3, [1, 0, 0, 2]) => 3.88,
                (7, 1, 0, 4, [4, 0, 0, 0]) => 0.0,
                (8, 0, 0, 1, [0, 1, 0, 0]) => 17.07,
                (8, 0, 1, 1, [1, 0, 0, 0]) => 20.23,
                (8, -1, 0, 1, [1, 0, 0, 0]) => 23.06,
                (8, 0, 0, 2, [2, 0, 0, 0]) if triangle => 12.53,
                (8, 0, 0, 2, [2, 0, 0, 0]) => 9.23,
                (8, 0, 0, 2, [0, 0, 0, 2]) => 13.14,
                (15, 0, 0, 2, [1, 1, 0, 0]) => 34.14,
                (15, 0, 0, 3, [3, 0, 0, 0]) => 13.59,
                (15, 0, 1, 3, [2, 1, 0, 0]) => 23.47,
                (15, 0, 0, 4, [3, 1, 0, 0]) => 9.81,
                (16, 0, 0, 1, [0, 1, 0, 0]) => 32.09,
                (16, 0, 1, 1, [1, 0, 0, 0]) => 38.80,
                (16, 0, 0, 2, [2, 0, 0, 0]) => 25.30,
                (16, 0, 0, 2, [0, 0, 0, 2]) => 28.24,
                (16, 0, 0, 3, [0, 1, 0, 2]) => 21.70,
                (16, 0, 0, 3, [2, 1, 0, 0]) => 19.21,
                (16, 0, 0, 4, [2, 2, 0, 0]) => 8.38,

                (7, ..) => (30.5 - degree as f64 * 8.2 + h as f64 * 1.5).max(0.0),
                (8, ..) => (28.5 - degree as f64 * 8.6 + h as f64 * 1.5).max(0.0),
                _ => 0.0,
            }
        })
        .collect()
}

pub fn tpsa(mol: &Molecule) -> f64 {
    tpsa_with(mol, &TpsaOptions::default())
}

pub fn tpsa_with(mol: &Molecule, options: &TpsaOptions) -> f64 {
    tpsa_atom_contribs(mol, options).iter().sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fragment_contributions_in_input_order() {
        let sp = TpsaOptions {
            include_sand_p: true,
        };
        for (smiles, expected) in [
            (
                "C1CN1.C1CO1.C1CS1",
                vec![0.0, 0.0, 21.94, 0.0, 0.0, 12.53, 0.0, 0.0, 25.30],
            ),
            ("OP(=O)(O)O", vec![20.23, 9.81, 17.07, 20.23, 20.23]),
            ("[H]OC", vec![0.0, 20.23, 0.0]),
            ("[NH4+].O", vec![36.5, 31.5]),
        ] {
            let mol = Molecule::from_smiles(smiles).unwrap();
            assert_eq!(tpsa_atom_contribs(&mol, &sp), expected, "{smiles}");
        }
        let empty = crate::MolBuilder::new().build().unwrap();
        assert!(tpsa_atom_contribs(&empty, &sp).is_empty());
        assert_eq!(empty.tpsa(), 0.0);
    }
}
