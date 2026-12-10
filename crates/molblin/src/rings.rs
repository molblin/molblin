//! Minimum cycle bases and symmetry-preserving smallest rings (design §3.2).

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use serde::{Deserialize, Serialize};

use crate::Molecule;

/// Index into the symmetry-preserving ring list of one molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(transparent)]
pub struct RingId(usize);

impl RingId {
    pub const fn as_usize(self) -> usize {
        self.0
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Ring {
    pub id: RingId,
    pub atoms: Vec<usize>,
    pub bonds: Vec<usize>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum RingSystemKind {
    Monocyclic,
    Fused,
    Spiro,
    Bridged,
    Complex,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RingSystem {
    pub rings: Vec<RingId>,
    pub atoms: BTreeSet<usize>,
    pub bonds: BTreeSet<usize>,
    pub kind: RingSystemKind,
    pub is_fused: bool,
    pub is_spiro: bool,
    pub is_bridged: bool,
}

#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct RingInfo {
    pub basis_rings: Vec<Ring>,
    pub rings: Vec<Ring>,
    pub ring_systems: Vec<RingSystem>,
    by_atom: Vec<Vec<RingId>>,
    by_bond: Vec<Vec<RingId>>,
}

impl RingInfo {
    pub fn atom_rings(&self, id: usize) -> &[RingId] {
        self.by_atom.get(id).map_or(&[], Vec::as_slice)
    }

    pub fn bond_rings(&self, id: usize) -> &[RingId] {
        self.by_bond.get(id).map_or(&[], Vec::as_slice)
    }

    pub fn atom_ring_count(&self, id: usize) -> usize {
        self.atom_rings(id).len()
    }

    pub fn bond_ring_count(&self, id: usize) -> usize {
        self.bond_rings(id).len()
    }

    pub fn is_atom_in_ring(&self, id: usize) -> bool {
        !self.atom_rings(id).is_empty()
    }

    pub fn is_bond_in_ring(&self, id: usize) -> bool {
        !self.bond_rings(id).is_empty()
    }

    pub fn smallest_ring_size_for_atom(&self, id: usize) -> Option<usize> {
        self.atom_rings(id)
            .first()
            .map(|r| self.rings[r.0].atoms.len())
    }

    pub fn smallest_ring_size_for_bond(&self, id: usize) -> Option<usize> {
        self.bond_rings(id)
            .first()
            .map(|r| self.rings[r.0].atoms.len())
    }
}

type Adjacency = Vec<Vec<(usize, usize)>>;

/// Tarjan edge-stack decomposition. The explicit DFS stack also handles long acyclic chains.
fn cyclic_blocks(graph: &Adjacency) -> Vec<Vec<usize>> {
    let mut discovered = vec![0; graph.len()];
    let mut low = vec![0; graph.len()];
    let mut parent_edge = vec![None; graph.len()];
    let mut edges = Vec::new();
    let mut blocks = Vec::new();
    let mut clock = 0;
    for root in 0..graph.len() {
        if discovered[root] != 0 {
            continue;
        }
        clock += 1;
        discovered[root] = clock;
        low[root] = clock;
        let mut stack = vec![(root, 0)];
        while let Some(&mut (vertex, ref mut next)) = stack.last_mut() {
            if let Some(&(neighbor, edge)) = graph[vertex].get(*next) {
                *next += 1;
                if discovered[neighbor] == 0 {
                    parent_edge[neighbor] = Some(edge);
                    edges.push(edge);
                    clock += 1;
                    discovered[neighbor] = clock;
                    low[neighbor] = clock;
                    stack.push((neighbor, 0));
                } else if Some(edge) != parent_edge[vertex]
                    && discovered[neighbor] < discovered[vertex]
                {
                    low[vertex] = low[vertex].min(discovered[neighbor]);
                    edges.push(edge);
                }
                continue;
            }
            stack.pop();
            if let Some(&(parent, _)) = stack.last() {
                low[parent] = low[parent].min(low[vertex]);
                if low[vertex] >= discovered[parent] {
                    let mut block = Vec::new();
                    while let Some(edge) = edges.pop() {
                        block.push(edge);
                        if Some(edge) == parent_edge[vertex] {
                            break;
                        }
                    }
                    if block.len() >= 3 {
                        blocks.push(block);
                    }
                }
            }
        }
    }
    blocks
}

fn block_adjacency(molecule: &Molecule, atoms: &[usize], bonds: &[usize]) -> Adjacency {
    let indices: BTreeMap<_, _> = atoms
        .iter()
        .copied()
        .enumerate()
        .map(|(i, a)| (a, i))
        .collect();
    let mut graph = vec![Vec::new(); atoms.len()];
    for &id in bonds {
        let bond = &molecule.bonds()[id];
        let (a, b) = (indices[&bond.from], indices[&bond.to]);
        graph[a].push((b, id));
        graph[b].push((a, id));
    }
    for row in &mut graph {
        row.sort_unstable();
    }
    graph
}

fn distances(graph: &Adjacency, root: usize) -> Vec<usize> {
    let mut distance = vec![usize::MAX; graph.len()];
    distance[root] = 0;
    let mut queue = VecDeque::from([root]);
    while let Some(v) = queue.pop_front() {
        for &(w, _) in &graph[v] {
            if distance[w] == usize::MAX {
                distance[w] = distance[v] + 1;
                queue.push_back(w);
            }
        }
    }
    distance
}

// A relevant cycle must be isometric: a shortcut would split it into two strictly
// shorter cycles whose XOR recovers it. Generate Horton's two shortest paths
// from the smallest vertex to opposite ends of the closing edge (odd cycle)
// or to the opposite vertex (even cycle). Explore ties on both paths so that
// a shortest-path tree's choice of parent cannot break the symmetry of a cage.
fn shortest_path_cycles(
    graph: &Adjacency,
    root: usize,
    distance: &[usize],
    size: usize,
    mut emit: impl FnMut(&[usize], &[usize]),
) {
    let mut atoms = vec![root];
    let mut bonds = Vec::new();
    let mut stack = vec![0];
    let mut used = vec![false; graph.len()];
    used[root] = true;
    while let Some(next) = stack.last_mut() {
        let v = atoms[atoms.len() - 1];
        let Some(&(w, bond)) = graph[v].get(*next) else {
            stack.pop();
            atoms.pop();
            bonds.pop();
            used[v] = false;
            continue;
        };
        *next += 1;
        let step = atoms.len();
        if step == size {
            if w == root && atoms[1] < v {
                bonds.push(bond);
                emit(&atoms, &bonds);
                bonds.pop();
            }
        } else if w > root && !used[w] && distance[w] == step.min(size - step) {
            used[w] = true;
            atoms.push(w);
            bonds.push(bond);
            stack.push(0);
        }
    }
}

type Pivots = BTreeMap<usize, BTreeSet<usize>>;

// Sparse row echelon form over GF(2), keyed by the largest surviving edge ID.
fn reduce(mut row: BTreeSet<usize>, pivots: &Pivots) -> BTreeSet<usize> {
    while let Some(previous) = row.last().and_then(|edge| pivots.get(edge)) {
        for &edge in previous {
            if !row.remove(&edge) {
                row.insert(edge);
            }
        }
    }
    row
}

struct Candidate {
    atoms: Vec<usize>,
    bonds: Vec<usize>,
    in_basis: bool,
}

fn perceive_block(molecule: &Molecule, edges: &[usize], result: &mut Vec<Candidate>) {
    let bonds = || edges.iter().map(|&id| molecule.bonds()[id]);
    let atom_set: BTreeSet<_> = bonds().flat_map(|b| [b.from, b.to]).collect();
    let atoms: Vec<_> = atom_set.into_iter().collect();
    let graph = block_adjacency(molecule, &atoms, edges);
    let rank = edges.len() + 1 - atoms.len();
    if rank == 1 {
        // A rank-one biconnected block is a single cycle, even for macrocycles.
        let mut walk = vec![atoms[0]];
        let mut bond_walk = Vec::new();
        let (mut previous, mut vertex) = (usize::MAX, 0);
        loop {
            let row = &graph[vertex];
            let (neighbor, bond) = if row[0].0 != previous { row[0] } else { row[1] };
            bond_walk.push(bond);
            if neighbor == 0 {
                break;
            }
            walk.push(atoms[neighbor]);
            (previous, vertex) = (vertex, neighbor);
        }
        result.push(Candidate {
            atoms: walk,
            bonds: bond_walk,
            in_basis: true,
        });
        return;
    }

    let distances: Vec<_> = (0..graph.len())
        .map(|root| distances(&graph, root))
        .collect();
    let mut pivots = Pivots::new();
    for size in 3..=atoms.len() {
        // Freeze the strictly-shorter span while classifying equal-weight cycles.
        let mut additions = Pivots::new();
        for (root, distance) in distances.iter().enumerate() {
            shortest_path_cycles(&graph, root, distance, size, |walk, edges| {
                let mut row = reduce(edges.iter().copied().collect(), &pivots);
                if row.is_empty() {
                    return;
                }
                // Eliminate against the combined old and new pivot rows.
                while let Some(pivot) = row.last() {
                    if pivots.contains_key(pivot) {
                        row = reduce(row, &pivots);
                    } else if additions.contains_key(pivot) {
                        row = reduce(row, &additions);
                    } else {
                        break;
                    }
                }
                let in_basis = if let Some(&pivot) = row.last() {
                    additions.insert(pivot, row);
                    true
                } else {
                    false
                };
                result.push(Candidate {
                    atoms: walk.iter().map(|&i| atoms[i]).collect(),
                    bonds: edges.to_vec(),
                    in_basis,
                });
            });
        }
        pivots.append(&mut additions);
        if pivots.len() == rank {
            break;
        }
    }
    debug_assert_eq!(pivots.len(), rank);
}

pub fn perceive_rings(molecule: &Molecule) -> RingInfo {
    let graph: Adjacency = (0..molecule.atom_count())
        .map(|atom| {
            let mut row: Vec<_> = molecule
                .incident_bonds(atom)
                .filter(|(_, bond)| bond.order.is_covalent())
                .filter_map(|(id, bond)| Some((bond.other(atom)?, id)))
                .collect();
            row.sort_unstable();
            row
        })
        .collect();
    let mut candidates = Vec::new();
    for block in cyclic_blocks(&graph) {
        perceive_block(molecule, &block, &mut candidates);
    }
    candidates.sort_unstable_by(|a, b| (a.atoms.len(), &a.atoms).cmp(&(b.atoms.len(), &b.atoms)));
    let mut info = RingInfo {
        by_atom: vec![Vec::new(); molecule.atom_count()],
        by_bond: vec![Vec::new(); molecule.bond_count()],
        ..Default::default()
    };
    for candidate in candidates {
        let id = RingId(info.rings.len());
        let ring = Ring {
            id,
            atoms: candidate.atoms,
            bonds: candidate.bonds,
        };
        for &atom in &ring.atoms {
            info.by_atom[atom].push(id);
        }
        for &bond in &ring.bonds {
            info.by_bond[bond].push(id);
        }
        if candidate.in_basis {
            info.basis_rings.push(ring.clone());
        }
        info.rings.push(ring);
    }
    info.ring_systems = systems(&info);
    info
}

fn systems(info: &RingInfo) -> Vec<RingSystem> {
    let mut visited = BTreeSet::new();
    let mut systems = Vec::new();
    for start in &info.rings {
        if !visited.insert(start.id) {
            continue;
        }
        let mut system = RingSystem {
            rings: Vec::new(),
            atoms: BTreeSet::new(),
            bonds: BTreeSet::new(),
            kind: RingSystemKind::Monocyclic,
            is_fused: false,
            is_spiro: false,
            is_bridged: false,
        };
        let mut pending = vec![start.id];
        while let Some(id) = pending.pop() {
            let ring = &info.rings[id.0];
            system.rings.push(id);
            system.bonds.extend(&ring.bonds);
            let mut shared: BTreeMap<RingId, usize> = BTreeMap::new();
            for &atom in &ring.atoms {
                system.atoms.insert(atom);
                for &other in info.atom_rings(atom) {
                    if visited.insert(other) {
                        pending.push(other);
                    }
                    if other > id {
                        *shared.entry(other).or_default() += 1;
                    }
                }
            }
            for (other, count) in shared {
                match count {
                    1 => system.is_spiro = true,
                    2 if ring
                        .bonds
                        .iter()
                        .any(|b| info.bond_rings(*b).contains(&other)) =>
                    {
                        system.is_fused = true;
                    }
                    _ => system.is_bridged = true,
                }
            }
        }
        system.rings.sort_unstable();
        system.kind = match (system.is_fused, system.is_spiro, system.is_bridged) {
            (false, false, false) => RingSystemKind::Monocyclic,
            (true, false, false) => RingSystemKind::Fused,
            (false, true, false) => RingSystemKind::Spiro,
            (false, false, true) => RingSystemKind::Bridged,
            _ => RingSystemKind::Complex,
        };
        systems.push(system);
    }
    systems
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BondOrder, MolBuilder};

    fn graph(edges: &[(usize, usize)]) -> Molecule {
        let mut builder = MolBuilder::new();
        for _ in 0..=edges.iter().flat_map(|&(a, b)| [a, b]).max().unwrap() {
            builder.add_element(6).unwrap();
        }
        for &(a, b) in edges {
            builder.add_bond_with_order(a, b, BondOrder::Single);
        }
        builder.build().unwrap()
    }
    #[test]
    fn cube_has_five_independent_squares_and_six_equivalent_faces() {
        let doc = graph(&[
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 0),
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 4),
            (0, 4),
            (1, 5),
            (2, 6),
            (3, 7),
        ]);
        let info = perceive_rings(&doc);
        assert_eq!(info.basis_rings.len(), 5);
        assert_eq!(info.rings.len(), 6);
        for ring in &info.rings {
            assert_eq!(ring.atoms.len(), 4);
            assert_eq!(ring.atoms[0], *ring.atoms.iter().min().unwrap());
            assert!(ring.atoms[1] < ring.atoms[3]);
            for (i, &id) in ring.bonds.iter().enumerate() {
                assert!(doc.bonds()[id].connects(ring.atoms[i], ring.atoms[(i + 1) % 4]));
                assert_eq!(info.bond_ring_count(id), 2);
                assert_eq!(info.atom_ring_count(ring.atoms[i]), 3);
            }
        }
        assert!(
            info.basis_rings
                .iter()
                .all(|r| info.rings[r.id.as_usize()] == *r)
        );
    }

    #[test]
    fn different_block_types_combine_at_a_spiro_atom_but_not_across_a_bridge() {
        let doc = graph(&[
            (0, 1),
            (1, 2),
            (2, 0),
            (1, 3),
            (3, 2),
            (3, 4),
            (4, 5),
            (5, 3),
            (5, 6),
            (6, 7),
            (7, 8),
            (8, 6),
        ]);
        let info = perceive_rings(&doc);
        assert_eq!(info.ring_systems.len(), 2);
        let first = &info.ring_systems[0];
        assert_eq!(first.kind, RingSystemKind::Complex);
        assert!(first.is_fused && first.is_spiro && !first.is_bridged);
        assert_eq!(info.ring_systems[1].kind, RingSystemKind::Monocyclic);
        assert!(!info.is_bond_in_ring(8));
        assert_eq!(info.smallest_ring_size_for_bond(8), None);
        assert_eq!(info.smallest_ring_size_for_atom(3), Some(3));
        assert!(!info.is_atom_in_ring(99));
    }

    #[test]
    fn bridged_system_keeps_only_cycles_outside_the_strictly_shorter_span() {
        // Three paths of lengths 2, 2, and 3 between atoms 0 and 1.
        let info = perceive_rings(&graph(&[
            (0, 2),
            (2, 1),
            (0, 3),
            (3, 1),
            (0, 4),
            (4, 5),
            (5, 1),
        ]));
        let sizes: Vec<_> = info.rings.iter().map(|r| r.atoms.len()).collect();
        assert_eq!(sizes, [4, 5, 5]);
        assert_eq!(info.basis_rings.len(), 2);
        assert_eq!(info.ring_systems[0].kind, RingSystemKind::Bridged);
    }
}
