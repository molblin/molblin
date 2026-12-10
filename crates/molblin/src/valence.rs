//! Charge-specific valence, implicit hydrogen, and lone-pair perception (FR-1.1.2–3).

use std::collections::BTreeMap;

use crate::data::elements::element_by_z;
use crate::{Atom, BondOrder, BondQuery, Molecule};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AtomValence {
    pub covalent_bond_order_sum: u16,
    pub radical_electrons: u8,
    pub target_valence: Option<u8>,
    pub implicit_hydrogens: u8,
    pub explicit_hydrogens: u8,
    pub lone_pairs: u8,
    pub valence_overflow: bool,
}

pub fn compute_valences(molecule: &Molecule) -> Vec<AtomValence> {
    let assignment = crate::aromaticity::kekulize_graph(molecule);
    compute_valences_with_orders(molecule, &assignment.kekulized_orders)
}

pub fn compute_valences_with_orders(
    molecule: &Molecule,
    kekulized: &BTreeMap<usize, BondOrder>,
) -> Vec<AtomValence> {
    #[derive(Default, Clone, Copy)]
    struct Counts {
        order_x2: u32,
        hydrogens: u8,
        donations: u8,
        has_query_bond: bool,
    }
    let mut counts = vec![Counts::default(); molecule.atom_count()];
    for (id, bond) in molecule.bonds().iter().enumerate() {
        if bond.order.is_dative() {
            let counts = &mut counts[bond.from];
            counts.donations = counts.donations.saturating_add(1);
        }
        if !bond.order.is_covalent() {
            continue;
        }
        let weight = kekulized.get(&id).unwrap_or(&bond.order).order_x2();
        for (atom, neighbor) in [(bond.from, bond.to), (bond.to, bond.from)] {
            let counts = &mut counts[atom];
            counts.has_query_bond |= bond.query != BondQuery::None;
            counts.order_x2 = counts.order_x2.saturating_add(u32::from(weight));
            if molecule
                .atom(neighbor)
                .is_some_and(|a| a.atomic_number() == Some(1))
            {
                counts.hydrogens = counts.hydrogens.saturating_add(1);
            }
        }
    }
    molecule
        .atoms()
        .iter()
        .zip(counts)
        .map(|(atom, counts)| {
            // Unresolved delocalized bonds contribute exactly three half-units.
            let sum = u16::try_from(counts.order_x2.div_ceil(2)).unwrap_or(u16::MAX);
            let mut valence = compute_atom_valence(atom, sum, counts.hydrogens);
            valence.valence_overflow &= !counts.has_query_bond;
            if atom.explicit_lone_pairs.is_none() {
                valence.lone_pairs = valence.lone_pairs.saturating_sub(counts.donations);
            }
            valence
        })
        .collect()
}

/// The same calculation is used to evaluate a proposed removal of explicit H.
pub fn compute_atom_valence(
    atom: &Atom,
    covalent_bond_order_sum: u16,
    explicit_hydrogens: u8,
) -> AtomValence {
    let radical_electrons = atom.radical.electron_count();
    let demand = covalent_bond_order_sum.saturating_add(u16::from(radical_electrons));
    let element = atom.atomic_number().and_then(|z| element_by_z(z).ok());
    let permitted = element.map_or(&[][..], |element| {
        element.permitted_valences(atom.formal_charge)
    });
    let metal_without_implicit_h = permitted == [0] && element.is_some_and(|e| e.is_metal);

    let (target_valence, implicit_hydrogens, valence_overflow) = if atom.atomic_number().is_none() {
        (None, 0, false)
    } else if let Some(v) = atom.explicit_valence {
        (Some(v), 0, demand > u16::from(v))
    } else if metal_without_implicit_h {
        (None, 0, false)
    } else if let Some(v) = permitted
        .iter()
        .copied()
        .filter(|&v| u16::from(v) >= demand)
        .min()
    {
        (Some(v), (u16::from(v) - demand) as u8, false)
    } else {
        (None, 0, true)
    };
    let lone_pairs = atom.explicit_lone_pairs.unwrap_or_else(|| {
        let Some(element) = element.filter(|_| !metal_without_implicit_h) else {
            return 0;
        };
        let non_bonding = i32::from(element.valence_electrons)
            - i32::from(atom.formal_charge)
            - i32::from(covalent_bond_order_sum)
            - i32::from(implicit_hydrogens)
            - i32::from(radical_electrons);
        (non_bonding.max(0) / 2) as u8
    });
    AtomValence {
        covalent_bond_order_sum,
        radical_electrons,
        target_valence,
        implicit_hydrogens,
        explicit_hydrogens,
        lone_pairs,
        valence_overflow,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{MolBuilder, RadicalState};
    use BondOrder::{Double, Single, Triple};

    const CENTER: usize = 0;

    fn center(symbol: &str, charge: i8) -> Atom {
        let mut atom = Atom::from_symbol(symbol).unwrap();
        atom.formal_charge = charge;
        atom
    }

    fn molecule(atom: Atom, ligands: &[(&str, BondOrder)]) -> Molecule {
        let mut builder = MolBuilder::new();
        builder.add_atom(atom);
        for &(symbol, order) in ligands {
            let ligand = builder.add_symbol(symbol).unwrap();
            builder.add_bond_with_order(ligand, CENTER, order);
        }
        builder.build().unwrap()
    }

    #[test]
    fn placeholders_have_no_inferred_valence_per_fr_1_1_4_4() {
        use crate::{AtomKind, AtomList, GenericAtom};

        for kind in [
            AtomKind::Generic(GenericAtom::AnyHeavy),
            AtomKind::List(AtomList::new(vec![1, 8], false).unwrap()),
        ] {
            let mut atom = center("C", 0);
            atom.kind = kind;
            atom.explicit_valence = Some(1);
            for explicit in [None, Some(3)] {
                atom.explicit_lone_pairs = explicit;
                let doc = molecule(atom.clone(), &[("H", Single), ("F", Single)]);
                let valence = compute_valences(&doc);
                let v = valence[CENTER];
                assert_eq!(v.covalent_bond_order_sum, 2);
                assert_eq!(v.explicit_hydrogens, 1);
                assert_eq!(v.target_valence, None);
                assert_eq!(v.implicit_hydrogens, 0);
                assert!(!v.valence_overflow);
                assert_eq!(v.lone_pairs, explicit.unwrap_or(0));
                for neighbor in doc.neighbors(CENTER) {
                    assert_eq!(valence[neighbor].explicit_hydrogens, 0);
                }
            }
        }
    }

    #[test]
    fn query_bonds_count_baseline_order_and_suppress_overflow() {
        let mut builder = molecule(center("F", 0), &[("C", Single), ("C", Single)]).to_builder();
        builder.bond_mut(0).unwrap().query = BondQuery::SingleOrDouble;
        let doc = builder.build().unwrap();
        let valences = compute_valences(&doc);
        assert_eq!(valences[CENTER].covalent_bond_order_sum, 2);
        assert_eq!(valences[CENTER].implicit_hydrogens, 0);
        assert!(!valences[CENTER].valence_overflow);
        assert_eq!(valences[doc.bonds()[0].from].implicit_hydrogens, 3);
    }

    #[test]
    fn unresolved_aromatic_orders_are_summed_before_rounding() {
        // FR-1.2.1.2: two unresolved aromatic bonds contribute three in total.
        let molecule = molecule(center("C", 0), &[("C", BondOrder::Aromatic); 2]);
        let valences = compute_valences(&molecule);
        assert!(molecule.aromaticity().has_unkekulizable_aromatic());
        assert_eq!(valences[CENTER].covalent_bond_order_sum, 3);
        for neighbor in molecule.neighbors(CENTER) {
            assert_eq!(valences[neighbor].covalent_bond_order_sum, 2);
        }
    }

    #[test]
    fn neutral_and_charged_hydrides_and_halides_follow_ac_1_1_1() {
        // A bare center represents the hydride with all of its H implicit.
        for (symbol, charge, implicit, lone_pairs) in [
            ("H", 0, 1, 0),
            ("H", 1, 0, 0),
            ("H", -1, 0, 1),
            ("C", 0, 4, 0),
            ("C", 1, 3, 0),
            ("C", -1, 3, 1),
            ("N", 0, 3, 1),
            ("N", 1, 4, 0),
            ("N", -1, 2, 2),
            ("O", 0, 2, 2),
            ("O", 1, 3, 1),
            ("O", -1, 1, 3),
            ("B", 0, 3, 0),
            ("B", -1, 4, 0),
            ("Si", 0, 4, 0),
            ("P", 0, 3, 1),
            ("P", 1, 4, 0),
            ("S", 0, 2, 2),
            ("F", 0, 1, 3),
            ("Cl", 0, 1, 3),
            ("Br", 0, 1, 3),
            ("I", 0, 1, 3),
            ("F", -1, 0, 4),
            ("Cl", -1, 0, 4),
            ("Br", -1, 0, 4),
            ("I", -1, 0, 4),
        ] {
            let valence = compute_valences(&molecule(center(symbol, charge), &[]))[CENTER];
            assert_eq!(
                valence,
                AtomValence {
                    covalent_bond_order_sum: 0,
                    radical_electrons: 0,
                    target_valence: Some(implicit),
                    implicit_hydrogens: implicit,
                    explicit_hydrogens: 0,
                    lone_pairs,
                    valence_overflow: false,
                },
                "{symbol} at charge {charge}"
            );
        }
    }

    #[test]
    fn multiple_bonds_and_hypervalent_centers_follow_ac_1_1_1() {
        for (order, implicit) in [(Double, 2), (Triple, 1)] {
            let alkene_or_alkyne = molecule(center("C", 0), &[("C", order)]);
            for atom in compute_valences(&alkene_or_alkyne).iter() {
                assert_eq!(
                    atom.covalent_bond_order_sum,
                    u16::from(order.integral_order().unwrap())
                );
                assert_eq!(atom.implicit_hydrogens, implicit);
                assert!(!atom.valence_overflow);
            }
        }
        for (symbol, charge, ligands, target, lone_pairs) in [
            ("Si", -2, &[("F", Single); 6][..], 6, 0),
            ("P", 0, &[("F", Single); 5][..], 5, 0),
            ("S", 0, &[("O", Double); 2][..], 4, 1),
            ("S", 0, &[("F", Single); 6][..], 6, 0),
            ("Xe", 0, &[("F", Single); 2][..], 2, 3),
            ("Xe", 0, &[("F", Single); 4][..], 4, 2),
            ("Xe", 0, &[("F", Single); 6][..], 6, 1),
            ("I", -1, &[("I", Single); 2][..], 2, 3),
            ("I", -1, &[("Cl", Single); 4][..], 4, 2),
        ] {
            let molecule = molecule(center(symbol, charge), ligands);
            let valences = compute_valences(&molecule);
            let atom = valences[CENTER];
            assert_eq!(atom.covalent_bond_order_sum, u16::from(target));
            assert_eq!(atom.target_valence, Some(target));
            assert_eq!(atom.lone_pairs, lone_pairs);
            assert!(
                valences
                    .iter()
                    .all(|v| !v.valence_overflow && v.implicit_hydrogens == 0)
            );
        }
        // Chlorate resonance form O=Cl(=O)–O⁻ has a neutral pentavalent Cl.
        let mut chlorate = molecule(
            center("Cl", 0),
            &[("O", Double), ("O", Double), ("O", Single)],
        );
        let oxide_id = chlorate.atom_count() - 1;
        let mut builder = chlorate.to_builder();
        builder.atom_mut(oxide_id).unwrap().formal_charge = -1;
        chlorate = builder.build().unwrap();
        let valences = compute_valences(&chlorate);
        assert_eq!(valences[CENTER].target_valence, Some(5));
        assert_eq!(valences[CENTER].lone_pairs, 1);
        assert_eq!(valences[oxide_id].lone_pairs, 3);
        assert!(
            valences
                .iter()
                .all(|v| !v.valence_overflow && v.implicit_hydrogens == 0)
        );
    }

    #[test]
    fn radicals_consume_valence_and_nonbonding_electrons() {
        for (radical, electrons) in [
            (RadicalState::Monoradical, 1),
            (RadicalState::DiradicalSinglet, 2),
            (RadicalState::DiradicalTriplet, 2),
        ] {
            let mut carbon = center("C", 0);
            carbon.radical = radical;
            let valence = compute_valences(&molecule(carbon, &[]))[CENTER];
            assert_eq!(valence.radical_electrons, electrons);
            assert_eq!(valence.implicit_hydrogens, 4 - electrons);
            assert_eq!(valence.lone_pairs, 0);
            assert!(!valence.valence_overflow);
        }
        let mut oxygen = center("O", 0);
        oxygen.radical = RadicalState::Monoradical;
        oxygen.explicit_valence = Some(1);
        let valence = compute_valences(&molecule(oxygen, &[]))[CENTER];
        assert_eq!(valence.lone_pairs, 2);
    }

    #[test]
    fn overrides_control_hydrogen_overflow_and_lone_pairs_per_fr_1_1_2() {
        let mut carbon = center("C", 0);
        carbon.explicit_valence = Some(5);
        carbon.explicit_lone_pairs = Some(7);
        for (bonds, overflow) in [(0, false), (5, false), (6, true)] {
            let molecule = molecule(carbon.clone(), &vec![("H", Single); bonds]);
            let valence = compute_valences(&molecule)[CENTER];
            assert_eq!(valence.target_valence, Some(5));
            assert_eq!(valence.implicit_hydrogens, 0);
            assert_eq!(valence.explicit_hydrogens, bonds as u8);
            assert_eq!(valence.lone_pairs, 7);
            assert_eq!(valence.valence_overflow, overflow);
        }
        let mut iron = center("Fe", 0);
        iron.explicit_valence = Some(0);
        let valence = compute_valences(&molecule(iron, &[("H", Single)]))[CENTER];
        assert_eq!(valence.target_valence, Some(0));
        assert!(valence.valence_overflow);
    }

    #[test]
    fn metals_and_aluminate_follow_fr_1_1_5() {
        for (symbol, charge, ligands) in [
            ("Fe", 0, &[][..]),
            ("Fe", 0, &[("H", Single); 2][..]),
            ("Fe", 3, &[("H", Single); 2][..]),
            ("Al", 0, &[][..]),
        ] {
            let valence = compute_valences(&molecule(center(symbol, charge), ligands))[CENTER];
            assert_eq!(valence.target_valence, None);
            assert_eq!(valence.lone_pairs, 0);
            assert_eq!(valence.implicit_hydrogens, 0);
            assert!(!valence.valence_overflow);
        }
        for h_count in [0, 4] {
            let molecule = molecule(center("Al", -1), &vec![("H", Single); h_count]);
            let valences = compute_valences(&molecule);
            let al = valences[CENTER];
            assert_eq!(al.target_valence, Some(4));
            assert_eq!(al.implicit_hydrogens, 4 - h_count as u8);
            assert_eq!(al.explicit_hydrogens, h_count as u8);
            assert_eq!(al.lone_pairs, 0);
            assert!(valences.iter().all(|v| !v.valence_overflow));
        }
    }

    #[test]
    fn excess_demand_and_unlisted_charges_flag_overflow_per_fr_1_1_3_2() {
        for (symbol, charge, ligands) in [("C", 0, &[("H", Single); 5][..]), ("N", 2, &[][..])] {
            let valence = compute_valences(&molecule(center(symbol, charge), ligands))[CENTER];
            assert_eq!(valence.target_valence, None);
            assert_eq!(valence.implicit_hydrogens, 0);
            assert!(valence.valence_overflow);
        }
    }

    #[test]
    fn dative_bond_consumes_only_the_donor_lone_pair() {
        let mut builder = MolBuilder::new();
        let donor = builder.add_element(7).unwrap();
        let acceptor = builder.add_element(5).unwrap();
        builder.add_bond_with_order(donor, acceptor, BondOrder::Dative);
        let valences = builder.clone().build().unwrap().valence();
        assert_eq!(valences[donor].lone_pairs, 0);
        for valence in valences {
            assert_eq!(valence.implicit_hydrogens, 3);
            assert_eq!(valence.covalent_bond_order_sum, 0);
        }
        builder.atom_mut(donor).unwrap().explicit_lone_pairs = Some(2);
        assert_eq!(builder.build().unwrap().valence()[donor].lone_pairs, 2);
    }
}
