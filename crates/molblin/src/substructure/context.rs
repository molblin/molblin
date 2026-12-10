use super::{AtomPrimitive, Hybridization};
use crate::{BondOrder, BondStereo, Molecule};

/// Atom properties in query units. Numeric fields saturate at 255. The
/// evaluator retains overflow information for exact comparisons.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TargetAtomInfo {
    pub atomic_number: Option<u8>,
    pub isotope: Option<u16>,
    pub formal_charge: i8,
    pub is_aromatic: bool,
    pub explicit_degree: u8,
    pub implicit_h: u8,
    pub explicit_h: u8,
    pub total_h: u8,
    pub total_connectivity: u8,
    pub total_valence: u8,
    pub ring_count: u8,
    pub smallest_ring_size: Option<u8>,
    pub ring_sizes: Vec<u8>,
    pub ring_connectivity: u8,
    pub hybridization: Hybridization,
    pub heteroatom_neighbors: u8,
    pub aliphatic_heteroatom_neighbors: u8,
    pub component_id: usize,
    pub(super) overflowed_predicates: Box<[AtomPrimitive]>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TargetBondInfo {
    pub order: BondOrder,
    pub is_aromatic: bool,
    pub in_ring: bool,
    pub stereo: BondStereo,
}

/// Perception snapshot indexed by the molecule's original atom and bond indices.
#[derive(Clone, Debug)]
pub struct TargetContext {
    atoms: Vec<TargetAtomInfo>,
    bonds: Vec<TargetBondInfo>,
}

impl TargetContext {
    pub fn atom(&self, idx: usize) -> Option<&TargetAtomInfo> {
        self.atoms.get(idx)
    }
    pub fn bond(&self, idx: usize) -> Option<&TargetBondInfo> {
        self.bonds.get(idx)
    }

    pub fn from_molecule(mol: &Molecule) -> Self {
        let (rings, aromatic, valences) = mol.ring_aromaticity_valences();
        Self::from_perception(mol, &rings, &aromatic, &valences)
    }

    pub(crate) fn from_perception(
        mol: &Molecule,
        rings: &crate::RingInfo,
        aromatic: &crate::AromaticityInfo,
        valences: &[crate::AtomValence],
    ) -> Self {
        let components = mol.components();
        let bonds: Vec<_> = mol
            .bonds()
            .iter()
            .enumerate()
            .map(|(i, b)| TargetBondInfo {
                order: b.order,
                is_aromatic: aromatic.is_bond_aromatic(i) || b.order.is_aromatic(),
                in_ring: rings.is_bond_in_ring(i),
                stereo: b.stereo,
            })
            .collect();
        // Mark potential pi acceptors before assigning conjugated lone-pair donors.
        let unsaturated: Vec<_> = (0..mol.atom_count())
            .map(|i| {
                if aromatic.is_atom_aromatic(i) {
                    return true;
                }
                let mut coordination = usize::from(valences[i].implicit_hydrogens);
                let mut multiple_bond = false;
                for (_, b) in mol.incident_bonds(i).filter(|(_, b)| b.order.is_covalent()) {
                    coordination += 1;
                    multiple_bond |= b.order.order_x2() > 2;
                }
                multiple_bond && coordination + usize::from(valences[i].lone_pairs) <= 3
            })
            .collect();
        let atoms = mol
            .atoms()
            .iter()
            .zip(valences)
            .enumerate()
            .map(|(i, (atom, v))| {
                let mut degree = 0usize;
                let mut h_neighbors = 0usize;
                let mut hetero = 0usize;
                let mut aliphatic_hetero = 0usize;
                let mut ring_bonds = 0usize;
                let mut adjacent_pi = false;
                for (id, bond) in mol.incident_bonds(i).filter(|(_, b)| b.order.is_covalent()) {
                    let other = if bond.from == i { bond.to } else { bond.from };
                    degree += 1;
                    ring_bonds += usize::from(bonds[id].in_ring);
                    adjacent_pi |= bond.order == BondOrder::Single && unsaturated[other];
                    let z = mol.atoms()[other].atomic_number();
                    h_neighbors += usize::from(z == Some(1));
                    if matches!(z, Some(z) if z != 1 && z != 6) {
                        hetero += 1;
                        aliphatic_hetero += usize::from(!aromatic.is_atom_aromatic(other));
                    }
                }
                let ring_sizes: Vec<_> = rings
                    .atom_rings(i)
                    .iter()
                    .map(|r| u8::try_from(rings.rings[r.as_usize()].atoms.len()).unwrap_or(u8::MAX))
                    .collect();
                let mut overflowed = Vec::new();
                let mut query_count = |value: usize, saturated_predicate| {
                    u8::try_from(value).unwrap_or_else(|_| {
                        overflowed.push(saturated_predicate);
                        u8::MAX
                    })
                };
                use AtomPrimitive as P;
                let h = usize::from(v.implicit_hydrogens);
                let max = u8::MAX;
                let connectivity = query_count(degree + h, P::TotalConnectivity(max));
                let is_aromatic = aromatic.is_atom_aromatic(i);
                TargetAtomInfo {
                    atomic_number: atom.atomic_number(),
                    isotope: atom.isotope,
                    formal_charge: atom.formal_charge,
                    is_aromatic,
                    explicit_degree: query_count(degree, P::Degree(max)),
                    implicit_h: v.implicit_hydrogens,
                    explicit_h: v.explicit_hydrogens,
                    total_h: query_count(h_neighbors + h, P::TotalH(max)),
                    total_connectivity: connectivity,
                    total_valence: query_count(
                        usize::from(v.covalent_bond_order_sum) + h,
                        P::Valence(max),
                    ),
                    ring_count: query_count(ring_sizes.len(), P::RingMembership(Some(max))),
                    smallest_ring_size: rings
                        .smallest_ring_size_for_atom(i)
                        .map(|n| query_count(n, P::RingSize(Some(max)))),
                    ring_sizes,
                    ring_connectivity: query_count(ring_bonds, P::RingConnectivity(Some(max))),
                    hybridization: hybridization(
                        atom.atomic_number(),
                        is_aromatic,
                        connectivity,
                        v.lone_pairs,
                        v.radical_electrons,
                        adjacent_pi,
                    ),
                    heteroatom_neighbors: query_count(hetero, P::HeteroatomNeighbors(Some(max))),
                    aliphatic_heteroatom_neighbors: query_count(
                        aliphatic_hetero,
                        P::AliphaticHeteroatomNeighbors(Some(max)),
                    ),
                    overflowed_predicates: overflowed.into_boxed_slice(),
                    component_id: components
                        .atom_component(i)
                        .expect("every atom belongs to a component")
                        .as_usize(),
                }
            })
            .collect();
        Self { atoms, bonds }
    }
}

fn hybridization(
    z: Option<u8>,
    aromatic: bool,
    connectivity: u8,
    lone_pairs: u8,
    radical_electrons: u8,
    adjacent_pi: bool,
) -> Hybridization {
    use Hybridization::*;
    let orbitals = connectivity
        .saturating_add(lone_pairs)
        .saturating_add(radical_electrons);
    match z {
        None => Other,
        Some(1 | 2) => S,
        _ if aromatic => Sp2,
        Some(7 | 8 | 15 | 16) if adjacent_pi && lone_pairs > 0 && orbitals == 4 => Sp2,
        _ => match orbitals {
            0 | 1 => S,
            2 => Sp,
            3 => Sp2,
            4 => Sp3,
            5 => Sp3d,
            6 => Sp3d2,
            _ => Other,
        },
    }
}
