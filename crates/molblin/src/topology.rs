//! Deterministic partitions of the authored molecular graph (design §3.2).

use std::fmt;

use serde::{Deserialize, Serialize};

use crate::Molecule;

/// Index into the component list for one molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(transparent)]
pub struct ComponentId(usize);

impl ComponentId {
    pub const fn from_raw(raw: usize) -> Self {
        Self(raw)
    }

    pub const fn as_usize(self) -> usize {
        self.0
    }
}

impl fmt::Display for ComponentId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "comp:{}", self.0)
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Component {
    pub id: ComponentId,
    pub atoms: Vec<usize>,
    pub bonds: Vec<usize>,
}

#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct TopologyInfo {
    pub components: Vec<Component>,
    atom_component: Vec<ComponentId>,
    bond_component: Vec<Option<ComponentId>>,
    // Symmetry must use the same policy even for contacts within a component.
    pub(crate) merge_non_covalent: bool,
}

impl TopologyInfo {
    pub fn atom_component(&self, atom: usize) -> Option<ComponentId> {
        self.atom_component.get(atom).copied()
    }

    pub fn bond_component(&self, bond: usize) -> Option<ComponentId> {
        self.bond_component.get(bond).copied().flatten()
    }

    pub fn component(&self, id: ComponentId) -> Option<&Component> {
        self.components.get(id.as_usize())
    }
}

/// Returns components ordered by smallest atom index, with sorted member indices.
pub fn connected_components(molecule: &Molecule) -> TopologyInfo {
    connected_components_with_options(molecule, false)
}

pub fn connected_components_with_options(
    molecule: &Molecule,
    merge_non_covalent: bool,
) -> TopologyInfo {
    let mut adjacency = vec![Vec::new(); molecule.atom_count()];
    for bond in molecule
        .bonds()
        .iter()
        .filter(|b| merge_non_covalent || !b.order.is_non_covalent())
    {
        adjacency[bond.from].push(bond.to);
        adjacency[bond.to].push(bond.from);
    }
    for bond in molecule.multi_center_bonds() {
        for &target in &bond.targets {
            adjacency[bond.anchor].push(target);
            adjacency[target].push(bond.anchor);
        }
    }
    let unassigned = ComponentId(usize::MAX);
    let mut atom_component = vec![unassigned; molecule.atom_count()];
    let mut components = Vec::new();
    for root in 0..molecule.atom_count() {
        if atom_component[root] != unassigned {
            continue;
        }
        let id = ComponentId(components.len());
        atom_component[root] = id;
        let mut pending = vec![root];
        let mut atoms = Vec::new();
        while let Some(atom) = pending.pop() {
            atoms.push(atom);
            for &neighbor in &adjacency[atom] {
                if atom_component[neighbor] == unassigned {
                    atom_component[neighbor] = id;
                    pending.push(neighbor);
                }
            }
        }
        atoms.sort_unstable();
        components.push(Component {
            id,
            atoms,
            bonds: Vec::new(),
        });
    }
    let bond_component = molecule
        .bonds()
        .iter()
        .enumerate()
        .map(|(index, bond)| {
            let id = atom_component[bond.from];
            if id == atom_component[bond.to] {
                components[id.as_usize()].bonds.push(index);
                Some(id)
            } else {
                None
            }
        })
        .collect();
    TopologyInfo {
        components,
        atom_component,
        bond_component,
        merge_non_covalent,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BondOrder, MolBuilder, MultiCenterBond, MultiCenterKind};

    #[test]
    fn empty_graph_and_missing_members() {
        let info = connected_components(&MolBuilder::new().build().unwrap());
        assert_eq!(info, TopologyInfo::default());
        assert_eq!(info.atom_component(0), None);
        assert_eq!(info.bond_component(0), None);
        assert_eq!(info.component(ComponentId::from_raw(0)), None);
    }

    #[test]
    fn components_include_dative_and_multicenter_bonds_and_optional_contacts() {
        let mut builder = MolBuilder::new();
        for _ in 0..7 {
            builder.add_element(6).unwrap();
        }
        builder.add_bond_with_order(0, 3, BondOrder::Single);
        builder.add_bond_with_order(1, 3, BondOrder::Dative);
        builder.add_bond_with_order(2, 4, BondOrder::Hydrogen);
        builder.add_multi_center_bond(MultiCenterBond::new(
            MultiCenterKind::Coordination,
            0,
            vec![4, 5],
        ));
        let molecule = builder.build().unwrap();
        let info = connected_components(&molecule);
        assert_eq!(info.components[0].atoms, [0, 1, 3, 4, 5]);
        assert_eq!(info.components[0].bonds, [0, 1]);
        assert_eq!(info.components[1].atoms, [2]);
        assert_eq!(info.atom_component(6), Some(ComponentId(2)));
        assert_eq!(info.bond_component(2), None);
        let merged = connected_components_with_options(&molecule, true);
        assert_eq!(merged.components[0].atoms, [0, 1, 2, 3, 4, 5]);
        assert_eq!(merged.components[0].bonds, [0, 1, 2]);
        assert_eq!(merged.bond_component(2), Some(ComponentId(0)));
        assert_eq!(merged.components[1].id.to_string(), "comp:1");
    }
}
