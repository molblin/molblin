//! Stateless molecular standardization (M2-03 through M2-05).
mod charge;
mod fragment;
mod metal;
mod normalize;
pub use charge::{
    AcidBasePair, ReionizeOptions, UnchargeOptions, builtin_acid_base_pairs, reionize,
    reionize_with, uncharge, uncharge_with,
};
pub use normalize::{
    NormalizationRule, NormalizeOptions, builtin_normalizations, normalize, normalize_with,
};
mod pipeline;
mod salts;
mod tautomer;
pub use pipeline::*;
pub use tautomer::*;

pub use fragment::{LargestFragmentOptions, largest_fragment, largest_fragment_with};
pub use metal::{MetalDisconnectOptions, disconnect_metals, disconnect_metals_with};
pub use salts::{SaltEntry, SaltStripOptions, builtin_salts, strip_salts, strip_salts_default};

use crate::{ChemError, ChemResult, MolBuilder, Molecule};

fn extract_atoms_subset(molecule: &Molecule, keep: &[usize]) -> ChemResult<Molecule> {
    let mut builder = MolBuilder::new();
    if let Some(title) = molecule.title() {
        builder = builder.with_title(title);
    }
    let mut indices = vec![None; molecule.atom_count()];
    for &index in keep {
        let atom = molecule.atom(index).ok_or(ChemError::InvalidAtomIndex {
            index,
            atom_count: molecule.atom_count(),
        })?;
        indices[index].get_or_insert_with(|| builder.add_atom(atom.clone()));
    }
    for bond in molecule.bonds() {
        if let (Some(from), Some(to)) = (indices[bond.from], indices[bond.to]) {
            builder.add_bond(crate::Bond { from, to, ..*bond });
        }
    }
    for bond in molecule.multi_center_bonds() {
        if let Some(anchor) = indices[bond.anchor]
            && let Some(targets) = bond
                .targets
                .iter()
                .map(|&i| indices[i])
                .collect::<Option<Vec<_>>>()
        {
            builder.add_multi_center_bond(crate::MultiCenterBond::new(bond.kind, anchor, targets));
        }
    }
    for group in molecule.stereo_groups() {
        let atoms: Vec<_> = group.atoms.iter().filter_map(|&i| indices[i]).collect();
        if !atoms.is_empty() {
            builder.add_stereo_group(crate::StereoGroup::new(
                group.kind,
                group.group_number,
                atoms,
            ));
        }
    }
    builder.build()
}

fn invalid(message: impl Into<String>) -> ChemError {
    ChemError::ValidationFailed {
        message: message.into(),
    }
}

/// Restore the requested total H after simultaneous charge and bond edits.
/// Keep drawn H vertices where possible, including their maps and isotopes.
fn set_hydrogens(
    mol: Molecule,
    sites: &[(usize, u16)],
    before: &[crate::AtomValence],
) -> ChemResult<Molecule> {
    let mut builder = mol.to_builder();
    let mut detached = Vec::new();
    let mut missing = Vec::new();
    for &(site, total) in sites {
        let mut attached: Vec<_> = mol
            .incident_bonds(site)
            .filter_map(|(id, b)| {
                let other = b.other(site)?;
                (b.order == crate::BondOrder::Single
                    && mol.atoms()[other].atomic_number() == Some(1)
                    && mol.incident_bonds(other).count() == 1)
                    .then_some((id, other))
            })
            .collect();
        attached.sort_by_key(|&(_, i)| {
            (
                mol.atoms()[i].isotope.is_none(),
                mol.atoms()[i].atom_map.is_none(),
                i,
            )
        });
        let kept = attached.len().min(usize::from(total));
        detached.extend_from_slice(&attached[kept..]);
        missing.push((
            site,
            usize::from(total) - kept,
            total.saturating_sub(total_h(before[site])),
        ));
        builder
            .atom_mut(site)
            .ok_or_else(|| invalid("missing hydrogen site"))?
            .explicit_valence = None;
    }
    let mut removed = Vec::new();
    for (bond, h) in detached {
        if let Some((site, count, gain)) = missing
            .iter_mut()
            .find(|(_, count, gain)| *count > 0 && *gain > 0)
        {
            let b = builder
                .bond_mut(bond)
                .ok_or_else(|| invalid("missing hydrogen bond"))?;
            if b.from == h {
                b.to = *site;
            } else {
                b.from = *site;
            }
            *count -= 1;
            *gain -= 1;
        } else {
            removed.push(h);
        }
    }
    builder.retain_bonds(|b| !removed.contains(&b.from) && !removed.contains(&b.to));
    let graph = builder.build()?;
    let valences = graph.valence();
    let mut builder = graph.to_builder();
    for (site, needed, _) in missing {
        let v = valences[site];
        if usize::from(v.implicit_hydrogens) != needed {
            let target =
                usize::from(v.covalent_bond_order_sum) + needed + usize::from(v.radical_electrons);
            builder
                .atom_mut(site)
                .ok_or_else(|| invalid("missing hydrogen site"))?
                .explicit_valence =
                Some(u8::try_from(target).map_err(|_| invalid("hydrogen valence out of range"))?);
            for _ in 0..needed {
                let h = builder.add_element(1)?;
                builder.add_bond_with_order(site, h, crate::BondOrder::Single);
            }
        }
    }
    let graph = builder.build()?;
    if removed.is_empty() {
        Ok(graph)
    } else {
        let kept = (0..graph.atom_count())
            .filter(|i| !removed.contains(i))
            .collect::<Vec<_>>();
        extract_atoms_subset(&graph, &kept)
    }
}

fn total_h(v: crate::AtomValence) -> u16 {
    u16::from(v.implicit_hydrogens) + u16::from(v.explicit_hydrogens)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        Atom, Bond, BondOrder, BondQuery, BondStereo, BondTopology, MultiCenterBond,
        MultiCenterKind, PointPt, StereoGroup, StereoGroupKind,
    };

    #[test]
    fn subset_preserves_authored_graph_and_remaps_references() -> ChemResult<()> {
        let mut b = MolBuilder::new().with_title("sample");
        for symbol in ["Cl", "C", "Fe", "N", "O"] {
            b.add_symbol(symbol)?;
        }
        let atom = Atom::new(6)?
            .with_isotope(13)
            .with_atom_map(12)
            .with_position(PointPt::new(1., 2.));
        *b.atom_mut(1).unwrap() = atom.clone();
        let mut bond = Bond::new(1, 3, BondOrder::Single);
        bond.query = BondQuery::SingleOrDouble;
        bond.topology = BondTopology::Chain;
        b.add_bond(bond);
        let mut wedge = Bond::new(2, 3, BondOrder::Single);
        wedge.stereo = BondStereo::Up;
        b.add_bond(wedge);
        for targets in [vec![1, 3], vec![3, 4]] {
            b.add_multi_center_bond(MultiCenterBond::new(
                MultiCenterKind::Coordination,
                2,
                targets,
            ));
        }
        b.add_stereo_group(StereoGroup::new(StereoGroupKind::Or, 1, vec![1, 4]));
        b.add_stereo_group(StereoGroup::new(StereoGroupKind::And, 2, vec![0]));
        let mol = b.build()?;
        let subset = extract_atoms_subset(&mol, &[1, 2, 3])?;
        assert_eq!(subset.title(), Some("sample"));
        assert_eq!(subset.atom(0), Some(&atom));
        assert_eq!(
            subset.bonds(),
            &[
                Bond {
                    from: 0,
                    to: 2,
                    ..bond
                },
                Bond {
                    from: 1,
                    to: 2,
                    ..wedge
                }
            ]
        );
        assert_eq!(
            subset.multi_center_bonds(),
            &[MultiCenterBond::new(
                MultiCenterKind::Coordination,
                1,
                vec![0, 2]
            )]
        );
        assert_eq!(
            subset.stereo_groups(),
            &[StereoGroup::new(StereoGroupKind::Or, 1, vec![0])]
        );
        let empty = extract_atoms_subset(&mol, &[])?;
        assert_eq!(empty.title(), Some("sample"));
        assert_eq!(empty, empty.strip_salts_default()?);
        assert_eq!(empty, empty.largest_fragment()?);
        assert_eq!(empty, empty.disconnect_metals()?);
        Ok(())
    }
}
