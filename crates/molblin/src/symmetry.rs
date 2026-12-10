//! Component-local topological equivalence (FR-3.4.3.2) and canonical atom ordering.

use std::cmp::Reverse;
use std::collections::BTreeMap;

use crate::{
    AromaticityInfo, AtomKind, AtomQuery, AtomValence, BondOrder, BondQuery, BondTopology,
    ComponentId, Molecule, MultiCenterKind, RingInfo, TopologyInfo,
};

#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct ComponentSymmetry {
    /// Component atoms ordered by strict total canonical rank.
    pub canonical_order: Vec<usize>,
    /// Equitable topological classes in class order, each sorted by atom ID.
    pub orbits: Vec<Vec<usize>>,
    /// Number of distinct topological classes in this component.
    pub class_count: usize,
}

#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct SymmetryInfo {
    /// Dense, zero-based topological class within the atom's component.
    pub atom_symmetry_class: Vec<usize>,
    /// Strict, zero-based canonical rank within the atom's component.
    pub atom_canonical_rank: Vec<usize>,
    /// Indexed by component ID.
    pub components: Vec<ComponentSymmetry>,
}

impl SymmetryInfo {
    pub fn symmetry_class(&self, atom: usize) -> Option<usize> {
        self.atom_symmetry_class.get(atom).copied()
    }

    pub fn canonical_rank(&self, atom: usize) -> Option<usize> {
        self.atom_canonical_rank.get(atom).copied()
    }

    pub fn component(&self, id: ComponentId) -> Option<&ComponentSymmetry> {
        self.components.get(id.as_usize())
    }

    pub fn canonical_atom_order(&self, id: ComponentId) -> Option<&[usize]> {
        Some(&self.component(id)?.canonical_order)
    }
}

/// The two dative labels record direction even when ranks are assigned in reverse.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum EdgeLabel {
    Covalent(u8, BondTopology),
    Query(BondQuery, BondTopology),
    Donor(BondTopology),
    Acceptor(BondTopology),
    NonCovalent(BondOrder),
    Anchor,
    Target,
}

type Adjacency = [Vec<(EdgeLabel, usize)>];

#[derive(PartialEq, Eq, PartialOrd, Ord)]
enum Invariant {
    Atom {
        // Rank directional sites donor-first for authored dative bonds.
        dative_degree: Reverse<(usize, usize)>,
        kind: AtomKind,
        query: AtomQuery,
        degree: usize,
        hydrogen_count: u16,
        charge: i8,
        isotope: u16,
        radical_electrons: u8,
        in_ring: bool,
        aromatic: bool,
    },
    Coordination,
    VariableAttachment,
}

fn dense_classes<T: Ord>(signatures: &[T]) -> (Vec<usize>, usize) {
    let mut order: Vec<_> = (0..signatures.len()).collect();
    order.sort_unstable_by_key(|&i| &signatures[i]);
    let mut classes = vec![0; order.len()];
    let mut count = 0;
    for (position, &i) in order.iter().enumerate() {
        if position == 0 || signatures[order[position - 1]] != signatures[i] {
            count += 1;
        }
        classes[i] = count - 1;
    }
    (classes, count)
}

fn refine(graph: &Adjacency, mut classes: Vec<usize>, mut count: usize) -> (Vec<usize>, usize) {
    while count < graph.len() {
        let signatures: Vec<_> = graph
            .iter()
            .enumerate()
            .map(|(atom, neighbors)| {
                let mut colors: Vec<_> = neighbors
                    .iter()
                    .map(|&(edge, v)| (edge, classes[v]))
                    .collect();
                colors.sort_unstable();
                (classes[atom], colors)
            })
            .collect();
        let (next, next_count) = dense_classes(&signatures);
        if next_count == count {
            break;
        }
        classes = next;
        count = next_count;
    }
    (classes, count)
}

// Every refinement preserves the order of the initial invariant blocks. Thus
// their labels in rank order are fixed, and the ranked edges complete the graph
// certificate. Equal certificates exhibit an actual graph automorphism.
struct Labeling {
    order: Vec<usize>,
    edges: Vec<(usize, usize, EdgeLabel)>,
}

fn leaf(graph: &Adjacency, ranks: &[usize]) -> Labeling {
    let mut order = vec![0; ranks.len()];
    let mut edges = Vec::new();
    for (i, neighbors) in graph.iter().enumerate() {
        let rank = ranks[i];
        order[rank] = i;
        for &(edge, j) in neighbors {
            if rank < ranks[j] {
                edges.push((rank, ranks[j], edge));
            }
        }
    }
    edges.sort_unstable();
    Labeling { order, edges }
}

// Permutations inferred at descendant leaves may also apply higher up the
// tree. Only use generators preserving every current class (including all
// individualized atoms). Their closure on a candidate gives equivalent choices.
fn covered_candidates(classes: &[usize], tried: &[usize], generators: &[Vec<usize>]) -> Vec<bool> {
    let generators: Vec<_> = generators
        .iter()
        .filter(|p| p.iter().enumerate().all(|(i, &j)| classes[i] == classes[j]))
        .collect();
    let mut covered = vec![false; classes.len()];
    let mut pending = tried.to_vec();
    while let Some(i) = pending.pop() {
        if !covered[i] {
            covered[i] = true;
            pending.extend(generators.iter().map(|p| p[i]));
        }
    }
    covered
}

fn canonical_labeling(
    graph: &Adjacency,
    classes: &[usize],
    count: usize,
    generators: &mut Vec<Vec<usize>>,
) -> Labeling {
    if count == graph.len() {
        return leaf(graph, classes);
    }
    let mut sizes = vec![0; count];
    for &class in classes {
        sizes[class] += 1;
    }
    let target = (0..count)
        .filter(|&c| sizes[c] > 1)
        .min_by_key(|&c| (sizes[c], c))
        .expect("a non-discrete partition has a tied class");
    let mut tried = Vec::new();
    let mut best: Option<Labeling> = None;
    let mut covered = vec![false; graph.len()];
    for chosen in (0..graph.len()).filter(|&i| classes[i] == target) {
        if covered[chosen] {
            continue;
        }
        // Identical adjacency lists make a transposition an automorphism.
        // This is common for explicit H atoms on the same heavy atom.
        if tried.iter().any(|&i: &usize| graph[i] == graph[chosen]) {
            continue;
        }
        let split = classes
            .iter()
            .enumerate()
            .map(|(i, &c)| c + usize::from(c > target || (c == target && i != chosen)))
            .collect();
        let (refined, next_count) = refine(graph, split, count + 1);
        let candidate = canonical_labeling(graph, &refined, next_count, generators);
        match &best {
            Some(previous) if previous.edges == candidate.edges => {
                let mut permutation = vec![0; graph.len()];
                for (&a, &b) in previous.order.iter().zip(&candidate.order) {
                    permutation[a] = b;
                }
                generators.push(permutation);
            }
            Some(previous) if previous.edges < candidate.edges => {}
            _ => best = Some(candidate),
        }
        tried.push(chosen);
        if !generators.is_empty() {
            covered = covered_candidates(classes, &tried, generators);
        }
    }
    best.expect("at least one member of the tied class was individualized")
}

/// Computes symmetry on the components and perception tables of the same molecule.
pub fn compute_symmetry(
    molecule: &Molecule,
    topology: &TopologyInfo,
    rings: &RingInfo,
    aromaticity: &AromaticityInfo,
    atom_valence: &[AtomValence],
) -> SymmetryInfo {
    let components = &topology.components;
    let mut result = SymmetryInfo {
        components: vec![ComponentSymmetry::default(); components.len()],
        atom_symmetry_class: vec![0; molecule.atom_count()],
        atom_canonical_rank: vec![0; molecule.atom_count()],
    };
    let mut groups_by_anchor = BTreeMap::new();
    for group in molecule.multi_center_bonds() {
        groups_by_anchor
            .entry(group.anchor)
            .or_insert_with(Vec::new)
            .push(group);
    }
    for component in components {
        let ids = &component.atoms;
        let index: BTreeMap<_, _> = ids.iter().copied().zip(0..).collect();
        let mut graph = vec![Vec::new(); ids.len()];
        for bond_id in &component.bonds {
            let bond = &molecule.bonds()[*bond_id];
            let (forward, reverse) = if bond.query != BondQuery::None {
                let edge = EdgeLabel::Query(bond.query, bond.topology);
                (edge, edge)
            } else if bond.order.is_dative() {
                (
                    EdgeLabel::Donor(bond.topology),
                    EdgeLabel::Acceptor(bond.topology),
                )
            } else if bond.order.is_non_covalent() {
                if !topology.merge_non_covalent {
                    continue;
                }
                let edge = EdgeLabel::NonCovalent(bond.order);
                (edge, edge)
            } else {
                let order = if aromaticity.is_bond_aromatic(*bond_id) {
                    BondOrder::Aromatic
                } else {
                    bond.order
                };
                let edge = EdgeLabel::Covalent(order.order_x2(), bond.topology);
                (edge, edge)
            };
            let (a, b) = (index[&bond.from], index[&bond.to]);
            graph[a].push((forward, b));
            graph[b].push((reverse, a));
        }
        // One auxiliary vertex per hyperedge preserves target-set membership,
        // including overlapping sets. Its ID and target order carry no chemistry.
        let mut group_invariants = Vec::new();
        for bond in ids
            .iter()
            .filter_map(|id| groups_by_anchor.get(id))
            .flatten()
        {
            let anchor = index[&bond.anchor];
            let group = graph.len();
            graph[anchor].push((EdgeLabel::Anchor, group));
            let mut members = vec![(EdgeLabel::Anchor, anchor)];
            for target in &bond.targets {
                let i = index[target];
                graph[i].push((EdgeLabel::Target, group));
                members.push((EdgeLabel::Target, i));
            }
            graph.push(members);
            group_invariants.push(match bond.kind {
                MultiCenterKind::Coordination => Invariant::Coordination,
                MultiCenterKind::VariableAttachment => Invariant::VariableAttachment,
            });
        }
        for neighbors in &mut graph {
            neighbors.sort_unstable();
        }
        let invariants: Vec<_> = ids
            .iter()
            .enumerate()
            .map(|(i, &id)| {
                let atom = &molecule.atoms()[id];
                let valence = atom_valence[id];
                let dative_degree =
                    graph[i]
                        .iter()
                        .fold((0, 0), |(outgoing, incoming), &(edge, _)| {
                            (
                                outgoing + usize::from(matches!(edge, EdgeLabel::Donor(_))),
                                incoming + usize::from(matches!(edge, EdgeLabel::Acceptor(_))),
                            )
                        });
                Invariant::Atom {
                    dative_degree: Reverse(dative_degree),
                    kind: atom.kind.clone(),
                    query: atom.query,
                    degree: graph[i].len(),
                    hydrogen_count: u16::from(valence.implicit_hydrogens)
                        + u16::from(valence.explicit_hydrogens),
                    charge: atom.formal_charge,
                    isotope: atom.isotope.unwrap_or(0),
                    radical_electrons: atom.radical.electron_count(),
                    in_ring: rings.is_atom_in_ring(id),
                    aromatic: aromaticity.is_atom_aromatic(id),
                }
            })
            .chain(group_invariants)
            .collect();
        let (initial, count) = dense_classes(&invariants);
        let (classes, vertex_class_count) = refine(&graph, initial, count);
        // Atom invariant blocks precede auxiliary vertices throughout refinement.
        let class_count = classes[..ids.len()].iter().max().map_or(0, |last| last + 1);
        let mut orbits = vec![Vec::new(); class_count];
        for (&id, &class) in ids.iter().zip(&classes) {
            result.atom_symmetry_class[id] = class;
            orbits[class].push(id);
        }
        for orbit in &mut orbits {
            orbit.sort_unstable();
        }
        let labeling = canonical_labeling(&graph, &classes, vertex_class_count, &mut Vec::new());
        let canonical_order = labeling
            .order
            .iter()
            .take(ids.len())
            .enumerate()
            .map(|(rank, &i)| {
                result.atom_canonical_rank[ids[i]] = rank;
                ids[i]
            })
            .collect();
        result.components[component.id.as_usize()] = ComponentSymmetry {
            canonical_order,
            orbits,
            class_count,
        };
    }
    result
}
#[cfg(test)]
mod tests {
    use crate::{BondOrder, ComponentId, MolBuilder, Molecule, SymmetryInfo};
    use BondOrder::{Aromatic, Double, Single};

    type Edge = (usize, usize, BondOrder);

    fn permutation(n: usize, seed: u32) -> Vec<usize> {
        let mut indices: Vec<_> = (0..n).collect();
        let mut state = seed;
        if seed != 0 {
            for i in (1..n).rev() {
                state = state.wrapping_mul(1664525).wrapping_add(1013904223);
                indices.swap(i, (state >> 8) as usize % (i + 1));
            }
        }
        indices
    }

    fn drawing(elements: &[u8], edges: &[Edge], seed: u32) -> (Molecule, Vec<usize>) {
        let mut builder = MolBuilder::new();
        let mut ids = vec![0; elements.len()];
        for i in permutation(elements.len(), seed) {
            ids[i] = builder.add_element(elements[i]).unwrap();
        }
        for i in permutation(edges.len(), seed * 7) {
            let (a, b, order) = edges[i];
            let (a, b) = if order.is_dative() || (i + seed as usize).is_multiple_of(2) {
                (a, b)
            } else {
                (b, a)
            };
            builder.add_bond_with_order(ids[a], ids[b], order);
        }
        (builder.build().unwrap(), ids)
    }

    fn assert_partition(state: &SymmetryInfo, ids: &[usize], groups: &[&[usize]]) {
        let component = ComponentId::from_raw(0);
        let details = state.component(component).unwrap();
        assert_eq!(details.class_count, groups.len());
        assert_eq!(details.orbits.len(), groups.len());
        for group in groups {
            let mut members: Vec<_> = group.iter().map(|&i| ids[i]).collect();
            members.sort_unstable();
            let class = state.symmetry_class(members[0]).unwrap();
            assert_eq!(details.orbits[class], members);
            for atom in members {
                assert_eq!(state.symmetry_class(atom), Some(class));
            }
        }
        let order = state.canonical_atom_order(component).unwrap();
        assert_eq!(order.len(), groups.iter().map(|g| g.len()).sum::<usize>());
        for (rank, &atom) in order.iter().enumerate() {
            assert_eq!(state.canonical_rank(atom), Some(rank));
        }
    }

    #[test]
    fn query_atom_constraints_and_edge_labels_refine_symmetry_classes() {
        use crate::{AtomKind, BondQuery, BondTopology, GenericAtom};

        let edges: Vec<_> = (1..=8).map(|i| (0, i, Single)).collect();
        let (mut doc, ids) = drawing(&[6; 9], &edges, 0);
        let mut builder = doc.to_builder();
        for (i, &id) in ids.iter().enumerate().skip(1) {
            let atom = builder.atom_mut(id).unwrap();
            atom.kind = AtomKind::Generic(if i == 3 {
                GenericAtom::Halogen
            } else {
                GenericAtom::Any
            });
            atom.query.unsaturated = i == 4;
            let edge = builder
                .bond_mut(doc.bond_between(ids[0], id).unwrap().0)
                .unwrap();
            edge.query = match i {
                5 | 6 => BondQuery::Any,
                7 => BondQuery::SingleOrDouble,
                _ => BondQuery::None,
            };
            if i == 6 || i == 8 {
                edge.topology = BondTopology::Ring;
            }
        }
        doc = builder.build().unwrap();
        assert_partition(
            &doc.symmetry(),
            &ids,
            &[&[0], &[1, 2], &[3], &[4], &[5], &[6], &[7], &[8]],
        );
    }

    #[test]
    fn disconnected_components_rank_independently() {
        let (mol, _) = drawing(&[6; 5], &[(0, 1, Single), (3, 4, Single)], 0);
        let symmetry = mol.symmetry();
        assert_eq!(symmetry.atom_symmetry_class, [0; 5]);
        for (i, expected) in [2, 1, 2].into_iter().enumerate() {
            let component = symmetry.component(ComponentId::from_raw(i)).unwrap();
            assert_eq!(component.class_count, 1);
            assert_eq!(component.canonical_order.len(), expected);
        }
        assert_eq!(symmetry.symmetry_class(5), None);
        assert_eq!(symmetry.canonical_rank(5), None);
    }

    fn aromatic_rings(fused: bool) -> Vec<Edge> {
        let mut edges = vec![
            (0, 1, Double),
            (1, 2, Single),
            (2, 3, Double),
            (3, 4, Single),
            (4, 5, Double),
            (5, 0, Single),
        ];
        if fused {
            edges.extend([
                (2, 6, Single),
                (6, 7, Double),
                (7, 8, Single),
                (8, 9, Double),
                (9, 3, Single),
            ]);
        }
        edges
    }

    #[test]
    fn benzene_and_naphthalene_classes_survive_kekulization() {
        for (fused, groups) in [
            (false, vec![vec![0, 1, 2, 3, 4, 5]]),
            (true, vec![vec![2, 3], vec![1, 4, 6, 9], vec![0, 5, 7, 8]]),
        ] {
            let elements = vec![6; if fused { 10 } else { 6 }];
            let kekule = aromatic_rings(fused);
            let aromatic: Vec<_> = kekule.iter().map(|&(a, b, _)| (a, b, Aromatic)).collect();
            let grouped: Vec<_> = groups.iter().map(Vec::as_slice).collect();
            let classes = [&kekule, &aromatic].map(|edges| {
                let (doc, ids) = drawing(&elements, edges, 0);
                let state = doc.symmetry();
                assert_partition(&state, &ids, &grouped);
                state.atom_symmetry_class
            });
            assert_eq!(classes[0], classes[1]);
        }
    }

    #[test]
    fn cages_distinguish_bridgeheads_and_bridges() {
        let mut cube = Vec::new();
        for i in 0..8 {
            for bit in [1, 2, 4] {
                if i & bit == 0 {
                    cube.push((i, i | bit, Single));
                }
            }
        }
        let (doc, ids) = drawing(&[6; 8], &cube, 0);
        assert_partition(&doc.symmetry(), &ids, &[&[0, 1, 2, 3, 4, 5, 6, 7]]);

        // Adamantane is a tetrahedron with a methylene on each edge.
        let mut edges = Vec::new();
        let mut bridge = 4;
        for a in 0..4 {
            for b in a + 1..4 {
                edges.extend([(a, bridge, Single), (bridge, b, Single)]);
                bridge += 1;
            }
        }
        let (doc, ids) = drawing(&[6; 10], &edges, 0);
        assert_partition(&doc.symmetry(), &ids, &[&[0, 1, 2, 3], &[4, 5, 6, 7, 8, 9]]);

        let mut bicyclo = Vec::new();
        for bridge in [2, 4, 6] {
            bicyclo.extend([
                (0, bridge, Single),
                (bridge, bridge + 1, Single),
                (bridge + 1, 1, Single),
            ]);
        }
        let (doc, ids) = drawing(&[6; 8], &bicyclo, 0);
        assert_partition(&doc.symmetry(), &ids, &[&[0, 1], &[2, 3, 4, 5, 6, 7]]);
    }

    #[test]
    fn buckminsterfullerene_has_one_sixty_atom_class() {
        // Truncate each vertex of an icosahedron to a pentagon. Each old
        // icosahedral edge becomes one double bond between pentagons.
        let upper = |i: usize| 1 + i % 5;
        let lower = |i: usize| 6 + i % 5;
        let mut neighbors = [[0; 5]; 12];
        for i in 0..5 {
            neighbors[0][i] = upper(i);
            neighbors[11][i] = lower(i);
            neighbors[upper(i)] = [0, upper(i + 1), lower(i), lower(i + 4), upper(i + 4)];
            neighbors[lower(i)] = [11, lower(i + 4), upper(i), upper(i + 1), lower(i + 1)];
        }
        let mut edges = Vec::new();
        for (v, ring) in neighbors.iter().enumerate() {
            for (slot, &w) in ring.iter().enumerate() {
                let atom = 5 * v + slot;
                edges.push((atom, 5 * v + (slot + 1) % 5, Single));
                if v < w {
                    let partner = neighbors[w].iter().position(|&x| x == v).unwrap();
                    edges.push((atom, 5 * w + partner, Double));
                }
            }
        }
        assert_eq!(edges.len(), 90);
        let (doc, ids) = drawing(&[6; 60], &edges, 0);
        let all: Vec<_> = (0..60).collect();
        assert_partition(&doc.symmetry(), &ids, &[&all]);
    }

    #[test]
    fn isotope_substitution_splits_only_distinguishable_sites() {
        let (mut doc, ids) = drawing(&[6; 6], &aromatic_rings(false), 0);
        let mut builder = doc.to_builder();
        builder.atom_mut(ids[0]).unwrap().isotope = Some(13);
        doc = builder.build().unwrap();
        assert_partition(&doc.symmetry(), &ids, &[&[0], &[1, 5], &[2, 4], &[3]]);

        // Put one explicit hydrogen on each ethane carbon to isolate the
        // isotope change from any effect of differing explicit degrees.
        let (mut doc, ids) = drawing(
            &[6, 6, 1, 1],
            &[(0, 1, Single), (0, 2, Single), (1, 3, Single)],
            0,
        );
        assert_partition(&doc.symmetry(), &ids, &[&[0, 1], &[2, 3]]);
        let mut builder = doc.to_builder();
        builder.atom_mut(ids[2]).unwrap().isotope = Some(2);
        doc = builder.build().unwrap();
        assert_partition(&doc.symmetry(), &ids, &[&[0], &[1], &[2], &[3]]);
    }

    #[test]
    fn meso_tartaric_acid_has_five_pairs_of_topologically_equivalent_atoms() {
        // FR-3.4.3.2 and §3.2 meso example: HOOC–CH(OH)–CH(OH)–COOH.
        let elements = [6, 6, 6, 6, 8, 8, 8, 8, 8, 8];
        let edges = [
            (0, 1, Single),
            (1, 2, Single),
            (2, 3, Single),
            (0, 4, Double),
            (3, 5, Double),
            (0, 6, Single),
            (3, 7, Single),
            (1, 8, Single),
            (2, 9, Single),
        ];
        let (doc, ids) = drawing(&elements, &edges, 0);
        assert_partition(
            &doc.symmetry(),
            &ids,
            &[&[0, 3], &[1, 2], &[4, 5], &[6, 7], &[8, 9]],
        );
    }

    #[test]
    fn permutations_preserve_dense_classes_and_the_canonical_graph() {
        // Frucht's cubic graph ties every vertex under 1-WL, yet has no
        // nontrivial automorphisms. Choosing the lowest ID in a tied class
        // can produce a different ordered graph on each renumbering.
        let mut frucht: Vec<_> = (0..12).map(|i| (i, (i + 1) % 12, Single)).collect();
        frucht.extend([
            (0, 7, Single),
            (1, 11, Single),
            (2, 10, Single),
            (3, 5, Single),
            (4, 9, Single),
            (6, 8, Single),
        ]);

        for (elements, edges) in [
            (vec![6; 12], frucht),
            (vec![6; 10], aromatic_rings(true)),
            (
                vec![6, 6, 8, 6],
                vec![(0, 1, Single), (1, 2, Double), (1, 3, Single)],
            ),
        ] {
            let signature = |seed| {
                let (doc, ids) = drawing(&elements, &edges, seed);
                let state = doc.symmetry();
                let classes: Vec<_> = ids
                    .iter()
                    .map(|&id| state.symmetry_class(id).unwrap())
                    .collect();
                let order = state
                    .canonical_atom_order(ComponentId::from_raw(0))
                    .unwrap();
                let atoms: Vec<_> = order
                    .iter()
                    .map(|id| doc.atoms()[*id].atomic_number())
                    .collect();
                let aromaticity = doc.aromaticity();
                let mut bonds: Vec<_> = doc
                    .bonds()
                    .iter()
                    .enumerate()
                    .map(|(id, b)| {
                        let a = state.canonical_rank(b.from).unwrap();
                        let z = state.canonical_rank(b.to).unwrap();
                        let kind = if aromaticity.is_bond_aromatic(id) {
                            Aromatic
                        } else {
                            b.order
                        };
                        (a.min(z), a.max(z), kind)
                    })
                    .collect();
                bonds.sort_unstable();
                (classes, atoms, bonds)
            };
            let original = signature(0);
            for seed in [1, 7, 13, 59] {
                assert_eq!(original, signature(seed), "permutation seed {seed}");
            }
        }
    }

    #[test]
    fn directional_dative_and_optional_contacts_refine_symmetry() {
        let (mol, ids) = drawing(&[7, 7], &[(0, 1, BondOrder::Dative)], 0);
        assert_partition(&mol.symmetry(), &ids, &[&[0], &[1]]);
        let (mol, ids) = drawing(
            &[6; 5],
            &[
                (0, 1, Single),
                (0, 2, Single),
                (0, 3, Single),
                (0, 4, Single),
                (1, 2, BondOrder::Hydrogen),
                (3, 4, BondOrder::Ionic),
            ],
            7,
        );
        assert_partition(&mol.symmetry(), &ids, &[&[0], &[1, 2, 3, 4]]);
        let merged = super::compute_symmetry(
            &mol,
            &mol.components_with_options(true),
            &mol.rings(),
            &mol.aromaticity(),
            &mol.valence(),
        );
        assert_partition(&merged, &ids, &[&[0], &[1, 2], &[3, 4]]);
    }

    #[test]
    fn multi_center_roles_and_target_sets_distinguish_atoms() {
        use crate::{MultiCenterBond, MultiCenterKind};
        let (mol, ids) = drawing(&[6; 5], &[], 1);
        let mut builder = mol.to_builder();
        for targets in [vec![ids[2], ids[1]], vec![ids[3], ids[4]]] {
            builder.add_multi_center_bond(MultiCenterBond::new(
                MultiCenterKind::Coordination,
                ids[0],
                targets,
            ));
        }
        let mol = builder.clone().build().unwrap();
        assert_partition(&mol.symmetry(), &ids, &[&[0], &[1, 2, 3, 4]]);
        builder.atom_mut(ids[1]).unwrap().isotope = Some(13);
        assert_partition(
            &builder.build().unwrap().symmetry(),
            &ids,
            &[&[0], &[1], &[2], &[3, 4]],
        );
    }
}
