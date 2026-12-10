//! Hückel aromaticity and Kekulé bond assignment (FR-1.2.1.2, FR-1.3.1.3).

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use crate::valence::compute_atom_valence;
use crate::{Atom, BondOrder, BondQuery, Molecule, RingInfo};

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Kekulization {
    pub kekulized_orders: BTreeMap<usize, BondOrder>,
    pub unkekulizable_bonds: BTreeSet<usize>,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct AromaticityInfo {
    pub aromatic_atoms: BTreeSet<usize>,
    pub aromatic_bonds: BTreeSet<usize>,
    pub kekulized_orders: BTreeMap<usize, BondOrder>,
    pub unkekulizable_bonds: BTreeSet<usize>,
}

impl AromaticityInfo {
    pub fn is_atom_aromatic(&self, id: usize) -> bool {
        self.aromatic_atoms.contains(&id)
    }

    pub fn is_bond_aromatic(&self, id: usize) -> bool {
        self.aromatic_bonds.contains(&id)
    }

    pub fn has_unkekulizable_aromatic(&self) -> bool {
        !self.unkekulizable_bonds.is_empty()
    }

    pub fn kekulized_order(&self, id: usize) -> Option<BondOrder> {
        self.kekulized_orders.get(&id).copied()
    }
}

// Each entry contains the neighbor atom index and incident bond index.
type Neighbors = Vec<Vec<(usize, usize)>>;

fn adjacency(molecule: &Molecule) -> Neighbors {
    let mut graph = vec![Vec::new(); molecule.atom_count()];
    for (id, bond) in molecule
        .bonds()
        .iter()
        .enumerate()
        .filter(|(_, b)| b.order.is_covalent())
    {
        graph[bond.from].push((bond.to, id));
        graph[bond.to].push((bond.from, id));
    }
    graph
}

#[derive(Clone, Copy, Eq, PartialEq)]
enum Demand {
    Zero,
    One,
    Optional,
}

fn demand(
    molecule: &Molecule,
    atom: &Atom,
    incident: &[(usize, usize)],
    selected: &BTreeSet<usize>,
) -> Option<Demand> {
    use Demand::*;
    let degree = incident.len();
    let mut baseline = 0u16;
    let mut external_multiple = false;
    for &(_, id) in incident {
        let bond = &molecule.bonds()[id];
        if bond.query != BondQuery::None {
            return None;
        }
        let order = if selected.contains(&id) {
            1
        } else {
            bond.order.integral_order()?
        };
        baseline = baseline.checked_add(u16::from(order))?;
        external_multiple |= order > 1;
    }
    let mut result = match (atom.atomic_number()?, atom.formal_charge) {
        (6, 0) if degree <= 3 => One,
        (6, -1 | 1) | (5, 0) if degree <= 3 => Zero,
        (8 | 16 | 34 | 52, 0) if degree == 2 => Zero,
        (8 | 16, 1) if degree == 2 => One,
        (7 | 15 | 33, 0) if degree == 2 => match atom.explicit_valence {
            Some(v) if baseline >= u16::from(v) => Zero,
            Some(_) => One,
            None => Optional,
        },
        (7 | 15 | 33, 0) if degree == 3 => Zero,
        (7, -1) if degree <= 2 => Zero,
        (7, 1) if degree <= 3 => One,
        _ => return None,
    };
    if external_multiple {
        result = Zero;
    }
    let minimum = baseline.checked_add(u16::from(result == One))?;
    if compute_atom_valence(atom, minimum, 0).valence_overflow {
        return None;
    }
    if result == Optional && compute_atom_valence(atom, baseline + 1, 0).valence_overflow {
        result = Zero;
    }
    Some(result)
}

/// Assign every authored aromatic bond in each independently solvable component.
pub fn kekulize_graph(molecule: &Molecule) -> Kekulization {
    let selected = molecule
        .bonds()
        .iter()
        .enumerate()
        .filter(|(_, b)| b.order.is_aromatic())
        .map(|(id, _)| id)
        .collect();
    kekulize_bond_set(molecule, &selected)
}

/// Treat the supplied bonds as delocalized, including integral orders in a trial fusion.
pub fn kekulize_bond_set(molecule: &Molecule, selected: &BTreeSet<usize>) -> Kekulization {
    let mut result = Kekulization::default();
    if selected.is_empty() {
        return result;
    }
    let graph = adjacency(molecule);
    let mut remaining = selected.clone();
    while let Some(first) = remaining.pop_first() {
        let Some(first_bond) = molecule.bond(first).filter(|b| b.order.is_covalent()) else {
            result.unkekulizable_bonds.insert(first);
            continue;
        };
        let mut bonds = BTreeSet::from([first]);
        let mut atoms = BTreeSet::new();
        let mut pending = vec![first_bond.from, first_bond.to];
        while let Some(id) = pending.pop() {
            if atoms.insert(id) {
                for &(neighbor, bond) in &graph[id] {
                    if remaining.remove(&bond) {
                        bonds.insert(bond);
                        pending.push(neighbor);
                    }
                }
            }
        }
        // A delocalized component with an unknown site or order has no
        // determinate assignment and cannot establish a Kekulé failure.
        if atoms.iter().any(|id| {
            molecule.atoms()[*id].atomic_number().is_none()
                || graph[*id]
                    .iter()
                    .any(|&(_, id)| molecule.bonds()[id].query != BondQuery::None)
        }) {
            continue;
        }
        if let Some(doubles) = solve_component(molecule, &graph, &atoms, &bonds) {
            for id in bonds {
                result.kekulized_orders.insert(
                    id,
                    if doubles.contains(&id) {
                        BondOrder::Double
                    } else {
                        BondOrder::Single
                    },
                );
            }
        } else {
            result.unkekulizable_bonds.extend(bonds);
        }
    }
    result
}

fn solve_component(
    molecule: &Molecule,
    graph: &Neighbors,
    atoms: &BTreeSet<usize>,
    bonds: &BTreeSet<usize>,
) -> Option<BTreeSet<usize>> {
    let mut needs = BTreeMap::new();
    for &id in atoms {
        let required = demand(molecule, molecule.atom(id)?, &graph[id], bonds)?;
        if required != Demand::Zero {
            needs.insert(id, required);
        }
    }
    // Preserve an authored resonance form (including which optional N carried
    // hydrogen) when its doubles still satisfy every local valence constraint.
    let mut preferred = BTreeSet::new();
    let mut covered = BTreeSet::new();
    let mut valid = true;
    for &id in bonds {
        let bond = molecule.bond(id)?;
        valid &= !bond.order.is_aromatic();
        if bond.order == BondOrder::Double {
            preferred.insert(id);
            for endpoint in [bond.from, bond.to] {
                valid &= needs.contains_key(&endpoint) && covered.insert(endpoint);
            }
        }
    }
    if valid
        && needs
            .iter()
            .all(|(id, d)| *d == Demand::Optional || covered.contains(id))
    {
        return Some(preferred);
    }
    // A mandatory vertex with a single eligible edge forces its partner.
    let mut forced = BTreeSet::new();
    loop {
        let mut pair = None;
        for (&id, &required) in &needs {
            if required != Demand::One {
                continue;
            }
            let mut available = graph[id]
                .iter()
                .filter(|(n, b)| needs.contains_key(n) && bonds.contains(b));
            let &(partner, bond) = available.next()?;
            if available.next().is_none() {
                pair = Some((id, partner, bond));
                break;
            }
        }
        let Some((id, partner, bond)) = pair else {
            break;
        };
        needs.remove(&id);
        needs.remove(&partner);
        forced.insert(bond);
    }
    let indices: BTreeMap<_, _> = needs.keys().enumerate().map(|(i, &id)| (id, i)).collect();
    let mut edges = Vec::new();
    let mut adjacency = vec![Vec::new(); needs.len()];
    let mut candidates: Vec<_> = bonds.iter().copied().collect();
    // Prefer authored doubles in a trial fusion among valid matchings.
    candidates.sort_by_key(|&id| (molecule.bonds()[id].order != BondOrder::Double, id));
    for id in candidates {
        let bond = &molecule.bonds()[id];
        if let (Some(&u), Some(&v)) = (indices.get(&bond.from), indices.get(&bond.to)) {
            adjacency[u].push(v);
            adjacency[v].push(u);
            edges.push((u, v, id));
        }
    }
    let optional: Vec<_> = needs
        .values()
        .enumerate()
        .filter_map(|(i, d)| (*d == Demand::Optional).then_some(i))
        .collect();
    // Each dummy absorbs one unmatched optional donor. Trying their count, not
    // their identities, maximizes pyridine-like N in polynomial time.
    for omitted in (needs.len() % 2..=optional.len()).step_by(2) {
        let mut augmented = adjacency.clone();
        for _ in 0..omitted {
            let dummy = augmented.len();
            for &i in &optional {
                augmented[i].push(dummy);
            }
            augmented.push(optional.clone());
        }
        if let Some(partner) = perfect_matching(&augmented) {
            forced.extend(
                edges
                    .iter()
                    .filter_map(|&(u, v, id)| (partner[u] == v).then_some(id)),
            );
            return Some(forced);
        }
    }
    None
}

const FREE: usize = usize::MAX;

/// Edmonds' alternating forest with contraction of odd cycles. Parent links
/// inside a contracted blossom store the path used to expand an augmentation.
struct Forest<'a> {
    graph: &'a [Vec<usize>],
    mate: Vec<usize>,
    parent: Vec<usize>,
    base: Vec<usize>,
    outer: Vec<bool>,
    queue: VecDeque<usize>,
}

impl Forest<'_> {
    fn common_base(&self, mut u: usize, mut v: usize) -> usize {
        let mut ancestors = vec![false; self.graph.len()];
        loop {
            u = self.base[u];
            ancestors[u] = true;
            if self.mate[u] == FREE {
                break;
            }
            u = self.parent[self.mate[u]];
        }
        loop {
            v = self.base[v];
            if ancestors[v] {
                return v;
            }
            v = self.parent[self.mate[v]];
        }
    }

    fn mark_arm(
        &mut self,
        mut vertex: usize,
        base: usize,
        mut child: usize,
        contracted: &mut [bool],
    ) {
        while self.base[vertex] != base {
            let mate = self.mate[vertex];
            contracted[self.base[vertex]] = true;
            contracted[self.base[mate]] = true;
            self.parent[vertex] = child;
            child = mate;
            vertex = self.parent[mate];
        }
    }

    fn augment_from(&mut self, root: usize) -> bool {
        self.parent.fill(FREE);
        self.outer.fill(false);
        for (i, base) in self.base.iter_mut().enumerate() {
            *base = i;
        }
        self.queue.clear();
        self.outer[root] = true;
        self.queue.push_back(root);
        while let Some(u) = self.queue.pop_front() {
            for &v in &self.graph[u] {
                if self.base[u] == self.base[v] || self.mate[u] == v {
                    continue;
                }
                if self.outer[v] {
                    let base = self.common_base(u, v);
                    let mut contracted = vec![false; self.graph.len()];
                    self.mark_arm(u, base, v, &mut contracted);
                    self.mark_arm(v, base, u, &mut contracted);
                    for i in 0..self.graph.len() {
                        if contracted[self.base[i]] {
                            self.base[i] = base;
                            if !self.outer[i] {
                                self.outer[i] = true;
                                self.queue.push_back(i);
                            }
                        }
                    }
                } else if self.parent[v] == FREE {
                    self.parent[v] = u;
                    let mate = self.mate[v];
                    if mate == FREE {
                        let mut end = v;
                        while end != FREE {
                            let p = self.parent[end];
                            let next = self.mate[p];
                            self.mate[end] = p;
                            self.mate[p] = end;
                            end = next;
                        }
                        return true;
                    }
                    self.outer[mate] = true;
                    self.queue.push_back(mate);
                }
            }
        }
        false
    }
}

fn perfect_matching(graph: &[Vec<usize>]) -> Option<Vec<usize>> {
    let n = graph.len();
    let mut forest = Forest {
        graph,
        mate: vec![FREE; n],
        parent: vec![FREE; n],
        base: vec![0; n],
        outer: vec![false; n],
        queue: VecDeque::new(),
    };
    for root in 0..n {
        if forest.mate[root] == FREE && !forest.augment_from(root) {
            return None;
        }
    }
    Some(forest.mate)
}

/// Count electrons donated to a cyclic conjugated system by an atom in a
/// particular Kekulé form. A double bond to a fused neighbor is endocyclic
/// even when it does not lie on the particular perimeter under consideration.
fn donation(
    atom: &Atom,
    incident: &[(usize, usize)],
    molecule: &Molecule,
    rings: &RingInfo,
    info: &AromaticityInfo,
) -> Option<usize> {
    if atom.is_query()
        || incident
            .iter()
            .any(|&(_, id)| molecule.bonds()[id].query != BondQuery::None)
    {
        return None;
    }
    let mut endocyclic = 0;
    let mut withdrawing = false;
    let mut valence = 0u16;
    for &(neighbor, id) in incident {
        let bond = &molecule.bonds()[id];
        let order = info.kekulized_order(id).unwrap_or(bond.order);
        valence = valence.checked_add(u16::from(order.integral_order()?))?;
        match order {
            BondOrder::Single => {}
            BondOrder::Double if rings.is_bond_in_ring(id) => endocyclic += 1,
            BondOrder::Double
                if matches!(
                    molecule.atom(neighbor)?.atomic_number(),
                    Some(7 | 8 | 16 | 34)
                ) =>
            {
                withdrawing = true
            }
            _ => return None,
        }
    }
    if endocyclic > 1 || compute_atom_valence(atom, valence, 0).valence_overflow {
        return None;
    }
    let degree = incident.len();
    match (atom.atomic_number()?, atom.formal_charge, endocyclic) {
        (6, 0, 1) if degree <= 3 && !withdrawing => Some(1),
        (6, 0, 0) if withdrawing => Some(0),
        (6, 1, 0) | (5, 0, 0) if degree <= 3 => Some(0),
        (6, -1, 0) if degree <= 3 => Some(2),
        (7 | 15 | 33, 0, 1) if degree == 2 => Some(1),
        (7 | 15 | 33, 0, 0) if degree <= 3 && !withdrawing => Some(2),
        (7, 1, 1) if degree <= 3 => Some(1),
        (7, -1, 0) if degree == 2 => Some(2),
        (8 | 16 | 34 | 52, 0, 0) if degree == 2 => Some(2),
        (8 | 16, 1, 1) if degree == 2 => Some(1),
        _ => None,
    }
}

/// A fused envelope's boundary is the symmetric difference of its rings.
/// Only a single cyclic boundary can support the proposed electron circuit.
fn mark_boundary(
    boundary: &BTreeSet<usize>,
    donors: &BTreeMap<usize, usize>,
    molecule: &Molecule,
    info: &mut AromaticityInfo,
) {
    let mut neighbors = BTreeMap::<_, Vec<_>>::new();
    for &id in boundary {
        let bond = &molecule.bonds()[id];
        neighbors.entry(bond.from).or_default().push(bond.to);
        neighbors.entry(bond.to).or_default().push(bond.from);
    }
    let Some((&start, _)) = neighbors.first_key_value() else {
        return;
    };
    if neighbors.values().any(|ns| ns.len() != 2) {
        return;
    }
    let electrons: usize = neighbors.keys().map(|a| donors[a]).sum();
    if electrons % 4 != 2 {
        return;
    }
    let mut count = 0;
    let (mut current, mut previous) = (start, start);
    loop {
        count += 1;
        let ns = &neighbors[&current];
        let next = if ns[0] == previous { ns[1] } else { ns[0] };
        (previous, current) = (current, next);
        if current == start {
            break;
        }
    }
    if count == neighbors.len() {
        info.aromatic_atoms.extend(neighbors.into_keys());
        info.aromatic_bonds.extend(boundary);
    }
}

// The neutral electron-counting convention for an η⁵-Cp ligand leaves the
// metal–ligand electron delocalized. No alternating single/double assignment
// on five neutral carbons can preserve one hydrogen per unsubstituted site.
// Keep the authored aromatic orders in this representation (AC-1.2.1).
fn is_neutral_coordinated_cp(molecule: &Molecule, graph: &Neighbors, ring: &crate::Ring) -> bool {
    ring.atoms.len() == 5
        && ring.atoms.iter().all(|id| {
            let atom = &molecule.atoms()[*id];
            atom.atomic_number() == Some(6)
                && !atom.is_query()
                && atom.formal_charge == 0
                && atom.radical.electron_count() == 0
                && graph[*id].len() <= 3
                && graph[*id].iter().all(|(_, b)| {
                    ring.bonds.contains(b) || molecule.bonds()[*b].order == BondOrder::Single
                })
        })
        && molecule.multi_center_bonds().iter().any(|mc| {
            mc.kind == crate::MultiCenterKind::Coordination
                && mc.targets.len() == 5
                && ring.atoms.iter().all(|id| mc.targets.contains(id))
                && molecule.atoms()[mc.anchor]
                    .atomic_number()
                    .and_then(|z| crate::data::elements::element_by_z(z).ok())
                    .is_some_and(|e| e.is_metal)
        })
}

pub fn perceive_aromaticity(molecule: &Molecule, rings: &RingInfo) -> AromaticityInfo {
    perceive_aromaticity_with_assignment(molecule, rings, kekulize_graph(molecule))
}

/// Perceive aromatic systems with an existing Kekulé assignment for this graph.
pub fn perceive_aromaticity_with_assignment(
    molecule: &Molecule,
    rings: &RingInfo,
    assignment: Kekulization,
) -> AromaticityInfo {
    let Kekulization {
        kekulized_orders,
        unkekulizable_bonds,
    } = assignment;
    let mut info = AromaticityInfo {
        kekulized_orders,
        unkekulizable_bonds,
        ..Default::default()
    };
    if rings.rings.is_empty() {
        return info;
    }
    let graph = adjacency(molecule);
    if !info.unkekulizable_bonds.is_empty() {
        for ring in &rings.rings {
            if ring
                .bonds
                .iter()
                .all(|id| info.unkekulizable_bonds.contains(id))
                && is_neutral_coordinated_cp(molecule, &graph, ring)
            {
                info.aromatic_atoms.extend(&ring.atoms);
                info.aromatic_bonds.extend(&ring.bonds);
                for id in &ring.bonds {
                    info.unkekulizable_bonds.remove(id);
                }
            }
        }
    }
    let donors: BTreeMap<_, _> = graph
        .iter()
        .enumerate()
        .filter(|(id, _)| rings.is_atom_in_ring(*id))
        .filter_map(|(id, ns)| {
            donation(&molecule.atoms()[id], ns, molecule, rings, &info).map(|n| (id, n))
        })
        .collect();
    for system in &rings.ring_systems {
        let eligible: Vec<_> = system
            .rings
            .iter()
            .map(|id| &rings.rings[id.as_usize()])
            .filter(|r| r.atoms.iter().all(|a| donors.contains_key(a)))
            .collect();
        let mut owners = BTreeMap::<_, Vec<_>>::new();
        for (i, ring) in eligible.iter().enumerate() {
            let electrons: usize = ring.atoms.iter().map(|a| donors[a]).sum();
            if electrons % 4 == 2 {
                info.aromatic_atoms.extend(&ring.atoms);
                info.aromatic_bonds.extend(&ring.bonds);
            }
            for &id in &ring.bonds {
                owners.entry(id).or_default().push(i);
            }
        }
        if owners.keys().all(|id| info.aromatic_bonds.contains(id)) {
            continue;
        }
        let mut adjacent = vec![BTreeSet::new(); eligible.len()];
        for shared in owners.values() {
            for &i in shared {
                adjacent[i].extend(shared.iter().copied().filter(|&j| i != j));
            }
        }
        // Grow connected subsets only. Bounding the union (including internal
        // atoms) keeps the fused search local in large polycyclic molecules.
        let mut seen = BTreeSet::new();
        let mut queue: VecDeque<_> = (0..eligible.len()).map(|i| BTreeSet::from([i])).collect();
        while let Some(subset) = queue.pop_front() {
            let next: BTreeSet<_> = subset
                .iter()
                .flat_map(|&i| &adjacent[i])
                .copied()
                .filter(|i| !subset.contains(i))
                .collect();
            for i in next {
                let mut enlarged = subset.clone();
                enlarged.insert(i);
                if !seen.insert(enlarged.clone()) {
                    continue;
                }
                let atoms: BTreeSet<_> =
                    enlarged.iter().flat_map(|&i| &eligible[i].atoms).collect();
                if atoms.len() > 20 {
                    continue;
                }
                let mut boundary = BTreeSet::new();
                for &bond in enlarged.iter().flat_map(|&i| &eligible[i].bonds) {
                    if !boundary.insert(bond) {
                        boundary.remove(&bond);
                    }
                }
                mark_boundary(&boundary, &donors, molecule, &mut info);
                queue.push_back(enlarged);
            }
        }
    }
    info
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{MolBuilder, rings::perceive_rings};

    fn ring(elements: &[u8]) -> Molecule {
        let mut builder = MolBuilder::new();
        for &z in elements {
            builder.add_element(z).unwrap();
        }
        for i in 0..elements.len() {
            builder.add_bond_with_order(i, (i + 1) % elements.len(), BondOrder::Aromatic);
        }
        builder.build().unwrap()
    }

    #[test]
    fn indeterminate_aromatic_rings_keep_their_topology() {
        use crate::{AtomKind, BondQuery, GenericAtom};

        for edit_atom in [true, false] {
            let mut builder = ring(&[6; 6]).to_builder();
            if edit_atom {
                builder.atom_mut(0).unwrap().kind = AtomKind::Generic(GenericAtom::AnyHeavy);
            } else {
                let bond = builder.bond_mut(0).unwrap();
                bond.order = BondOrder::Single;
                bond.query = BondQuery::Any;
            }
            let doc = builder.build().unwrap();
            let rings = perceive_rings(&doc);
            assert_eq!(rings.rings.len(), 1);
            assert_eq!(rings.rings[0].bonds.len(), 6);
            let info = perceive_aromaticity(&doc, &rings);
            assert!(info.aromatic_atoms.is_empty());
            assert!(info.aromatic_bonds.is_empty());
            assert!(info.kekulized_orders.is_empty());
            assert!(info.unkekulizable_bonds.is_empty());
        }
    }

    #[test]
    fn optional_nitrogen_demand_depends_on_ring_parity() {
        for (elements, expected) in [
            (vec![7, 6, 6, 6, 6], 2),
            (vec![7, 6, 6, 6, 6, 6], 3),
            (vec![7, 6, 7, 6, 6], 2),
        ] {
            let molecule = ring(&elements);
            let info = perceive_aromaticity(&molecule, &perceive_rings(&molecule));
            assert_eq!(info.aromatic_atoms.len(), elements.len());
            assert_eq!(
                info.kekulized_orders
                    .values()
                    .filter(|&&v| v == BondOrder::Double)
                    .count(),
                expected
            );
        }
    }

    #[test]
    fn kekulizability_and_aromaticity_are_distinct() {
        for (size, fails, aromatic) in [
            (4, false, false),
            (5, true, false),
            (6, false, true),
            (8, false, false),
        ] {
            let molecule = ring(&vec![6; size]);
            let info = perceive_aromaticity(&molecule, &perceive_rings(&molecule));
            assert_eq!(info.has_unkekulizable_aromatic(), fails);
            assert_eq!(info.aromatic_bonds.len(), if aromatic { size } else { 0 });
        }
    }

    #[test]
    fn pnictogen_donors_allow_both_phosphinine_and_phosphole_demands() {
        for z in [15, 33] {
            for carbons in [4, 5] {
                let mut elements = vec![6; carbons];
                elements.push(z);
                let molecule = ring(&elements);
                let info = perceive_aromaticity(&molecule, &perceive_rings(&molecule));
                assert_eq!(info.aromatic_atoms.len(), carbons + 1);
                assert_eq!(
                    info.kekulized_orders
                        .values()
                        .filter(|&&v| v == BondOrder::Double)
                        .count(),
                    carbons.div_ceil(2)
                );
            }
        }
    }

    #[test]
    fn blossoms_match_a_pair_of_odd_cycles_through_their_bridge() {
        let graph = vec![
            vec![1, 2, 3],
            vec![0, 2],
            vec![0, 1],
            vec![0, 4, 5],
            vec![3, 5],
            vec![3, 4],
        ];
        let partner = perfect_matching(&graph).unwrap();
        assert_eq!(partner, vec![3, 2, 1, 0, 5, 4]);
    }

    #[test]
    fn neutral_and_ionic_ferrocene_preserve_aromatic_cp_ligands() {
        use crate::{MultiCenterBond, MultiCenterKind};
        // AC-1.2.1. The neutral electron-counting convention keeps delocalized bonds.
        for charge in [0, -1] {
            let mut builder = MolBuilder::new();
            let iron = builder.add_element(26).unwrap();
            builder.atom_mut(iron).unwrap().formal_charge = -2 * charge;
            for _ in 0..2 {
                let cp: Vec<_> = (0..5).map(|_| builder.add_element(6).unwrap()).collect();
                builder.atom_mut(cp[0]).unwrap().formal_charge = charge;
                for (a, b) in cp.iter().zip(cp.iter().cycle().skip(1)) {
                    builder.add_bond_with_order(*a, *b, BondOrder::Aromatic);
                }
                builder.add_multi_center_bond(MultiCenterBond::new(
                    MultiCenterKind::Coordination,
                    iron,
                    cp,
                ));
            }
            let mol = builder.build().unwrap();
            let info = mol.aromaticity();
            assert!(info.unkekulizable_bonds.is_empty());
            assert_eq!(info.aromatic_atoms.len(), 10);
            assert_eq!(info.aromatic_bonds.len(), 10);
            assert_eq!(mol.formula_properties().formula, "C10H10Fe");
        }
    }
}
