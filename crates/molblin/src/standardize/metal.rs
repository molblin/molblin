use std::collections::BTreeMap;

use crate::{BondOrder, ChemError, ChemResult, Molecule, RadicalState, element_by_z};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MetalDisconnectOptions {
    pub disconnect_dative: bool,
    pub disconnect_multicenter: bool,
}

impl Default for MetalDisconnectOptions {
    fn default() -> Self {
        Self {
            disconnect_dative: true,
            disconnect_multicenter: true,
        }
    }
}

pub fn disconnect_metals(molecule: &Molecule) -> ChemResult<Molecule> {
    disconnect_metals_with(molecule, &Default::default())
}

// Atomic-number and aliphatic predicates of RDKit's MetalNof and MetalNon.
fn matches_pair(metal: u8, ligand: u8, aromatic: bool) -> bool {
    match ligand {
        7..=9 => matches!(metal, 3|4|11..=13|19..=31|37..=50|55|56|72..=83|87|88),
        5 | 6 | 14..=17 | 33..=35 | 51..=53 | 85 => {
            matches!(metal, 13|21..=30|39..=48|72..=79)
                && (!aromatic || matches!(ligand, 14 | 33 | 34 | 51 | 52 | 85))
        }
        _ => false,
    }
}

// RDKit's finite neutral valences for atoms and their isoelectronic ions.
// An empty list denotes an unspecified valence (transition and f-block metals).
fn neutral_valences(z: u8) -> &'static [i32] {
    match z {
        1 | 3 | 9 | 11 | 17 | 19 | 35 | 37 | 55 | 87 => &[1],
        2 | 10 | 18 | 36 | 86 => &[0],
        4 | 8 | 12 | 20 | 38 | 56 | 88 => &[2],
        5 | 7 | 13 | 31 | 49 => &[3],
        6 | 14 | 32 => &[4],
        15 | 33 | 51 | 83 => &[3, 5],
        16 | 34 | 52 | 84 => &[2, 4, 6],
        50 | 82 => &[2, 4],
        53 | 85 => &[1, 3, 5],
        54 => &[0, 2, 4, 6],
        _ => &[],
    }
}

#[derive(Default)]
struct Cuts {
    order: i32,
    metals: Vec<usize>,
}

pub fn disconnect_metals_with(
    molecule: &Molecule,
    options: &MetalDisconnectOptions,
) -> ChemResult<Molecule> {
    let mut builder = molecule.to_builder();
    let aromatic = molecule.aromaticity();
    let mut removed_order = vec![0i32; molecule.atom_count()];
    let mut cuts = BTreeMap::<usize, Cuts>::new();
    let mut excess = BTreeMap::<usize, i32>::new();
    builder.retain_bonds(|bond| {
        if !bond.order.is_covalent()
            && !(bond.order == BondOrder::Dative && options.disconnect_dative)
        {
            return true;
        }
        for (m, x) in [(bond.from, bond.to), (bond.to, bond.from)] {
            let metal = molecule.atoms()[m].atomic_number().unwrap_or(0);
            let ligand = molecule.atoms()[x].atomic_number().unwrap_or(0);
            if matches_pair(metal, ligand, aromatic.is_atom_aromatic(x)) {
                let cut = cuts.entry(x).or_default();
                cut.order += i32::from(bond.order.order_x2() / 2);
                cut.metals.push(m);
                removed_order[m] += i32::from(bond.order.order_x2() / 2);
                excess.entry(m).or_default();
                return false;
            }
        }
        true
    });
    if options.disconnect_multicenter {
        builder.retain_multi_center_bonds(|bond| {
            !molecule.atoms()[bond.anchor]
                .atomic_number()
                .and_then(|z| element_by_z(z).ok())
                .is_some_and(|e| e.is_metal)
        });
    }

    let before = molecule.valence();
    for (i, mut cut) in cuts {
        let atom = builder.atom_mut(i).expect("valid ligand index");
        let z = atom.atomic_number().unwrap_or(0);
        let radicals = i32::from(atom.radical.electron_count());
        let h = i32::from(before[i].implicit_hydrogens);
        let degree = (molecule.incident_bonds(i).count() - cut.metals.len()) as i32 + h;
        let remaining = i32::from(before[i].covalent_bond_order_sum) + h - cut.order;
        let valence = remaining + radicals;
        let allowed = neutral_valences(z);
        let mut charge = -cut.order;
        let mut lone = 0;
        if let Some(target) = allowed.iter().find(|&&v| v >= valence) {
            charge = valence - target;
            if radicals % 2 == 1 && charge < 0 {
                charge += 1;
                lone = 1;
                atom.radical = if z < 7 {
                    RadicalState::DiradicalTriplet
                } else {
                    RadicalState::None
                };
            }
        }
        if charge == -1 && valence == degree + 1 {
            charge = 0;
        }
        atom.formal_charge = checked_charge(charge)?;
        // Preserve ligand hydrogens across cleavage, including bracket atoms.
        let order_sum = (remaining - h) as u16;
        if crate::valence::compute_atom_valence(atom, order_sum, 0).implicit_hydrogens
            != before[i].implicit_hydrogens
        {
            atom.explicit_valence =
                Some(
                    u8::try_from(remaining).map_err(|_| ChemError::ValidationFailed {
                        message: "ligand valence exceeds supported range".into(),
                    })?,
                );
            for _ in 0..h {
                let hydrogen = builder.add_element(1)?;
                builder.add_bond_with_order(i, hydrogen, BondOrder::Single);
            }
        }
        if cut.order != 0 && !(charge == -1 && z == 6 && valence == degree + 2) {
            cut.metals.sort_by_key(|m| (excess[m], *m));
            for &m in cut
                .metals
                .iter()
                .cycle()
                .take((-(charge + lone)).max(0) as usize)
            {
                *excess.get_mut(&m).expect("registered metal") += 1;
            }
        }
    }
    for (i, excess) in excess {
        let atom = builder.atom_mut(i).expect("valid metal index");
        let z = atom.atomic_number().unwrap_or(0);
        let max = neutral_valences(z).last().copied().unwrap_or(i32::MAX);
        let catchall = matches!(z, 3 | 11 | 19 | 37 | 12 | 20 | 38 | 56 | 88);
        let original = i32::from(atom.formal_charge);
        if original >= max {
            continue;
        }
        let mut charge = excess + original.max(0);
        if !catchall {
            charge = charge.min(max);
        }
        atom.formal_charge = checked_charge(charge.max(original))?;
        atom.radical = RadicalState::None;
        atom.explicit_valence = None;
        // RDKit enables implicit H on the disconnected metal. The authored
        // model represents metal hydrogens as explicit graph vertices.
        let remaining = i32::from(before[i].covalent_bond_order_sum) - removed_order[i];
        if !neutral_valences(z).is_empty()
            && let Ok(effective) = u8::try_from(i32::from(z) - i32::from(atom.formal_charge))
            && let Some(target) = neutral_valences(effective)
                .iter()
                .find(|&&v| v >= remaining)
        {
            for _ in remaining..*target {
                let hydrogen = builder.add_element(1)?;
                builder.add_bond_with_order(i, hydrogen, BondOrder::Single);
            }
        }
    }
    builder.build()
}

fn checked_charge(value: i32) -> ChemResult<i8> {
    i8::try_from(value).map_err(|_| ChemError::ValidationFailed {
        message: format!("formal charge {value} exceeds supported range"),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{MolBuilder, MultiCenterBond, MultiCenterKind};

    #[test]
    fn dative_and_haptic_switches_are_independent() -> ChemResult<()> {
        let mut b = MolBuilder::new();
        for symbol in ["Pt", "N", "C", "C"] {
            b.add_symbol(symbol)?;
        }
        b.add_bond_with_order(1, 0, BondOrder::Dative);
        b.add_multi_center_bond(MultiCenterBond::new(
            MultiCenterKind::Coordination,
            0,
            vec![2, 3],
        ));
        let mol = b.build()?;
        for disconnect_dative in [true, false] {
            for disconnect_multicenter in [true, false] {
                let result = mol.disconnect_metals_with(&MetalDisconnectOptions {
                    disconnect_dative,
                    disconnect_multicenter,
                })?;
                assert_eq!(result.bond_count(), usize::from(!disconnect_dative));
                assert_eq!(
                    result.multi_center_bonds().len(),
                    usize::from(!disconnect_multicenter)
                );
                assert!(result.atoms().iter().all(|a| a.formal_charge == 0));
            }
        }
        Ok(())
    }

    #[test]
    fn multiple_cuts_balance_the_bridging_ligand() -> ChemResult<()> {
        let result = Molecule::from_smiles("[Na]O[Na]")?.disconnect_metals()?;
        assert_eq!(result.bond_count(), 0);
        assert_eq!(
            result
                .atoms()
                .iter()
                .map(|a| a.formal_charge)
                .collect::<Vec<_>>(),
            [1, -2, 1]
        );
        Ok(())
    }
}
