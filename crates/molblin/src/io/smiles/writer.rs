//! Molecular SMILES traversal and serialization (FR-6.2.2.1, FR-6.2.2.2).
use std::collections::{BTreeMap, BTreeSet};

use super::{IoWarning, IoWarningCode, SmilesExportOptions, SmilesExportResult, wedge_parity};
use crate::{
    AromaticityInfo, AtomKind, AtomValence, Bond, BondOrder, BondQuery, BondStereo, BondTopology,
    ChemError, ChemResult, DoubleBondDescriptor, GenericAtom, MolBuilder, Molecule, RadicalState,
    RingInfo, StereoInfo, SymmetryInfo, TetrahedralDescriptor,
};

struct Perception {
    rings: RingInfo,
    aromaticity: AromaticityInfo,
    atom_valence: Vec<AtomValence>,
    stereo: StereoInfo,
    symmetry: SymmetryInfo,
}

impl Perception {
    fn compute(molecule: &Molecule) -> Self {
        let rings = molecule.rings();
        let aromaticity = crate::aromaticity::perceive_aromaticity(molecule, &rings);
        let atom_valence =
            crate::valence::compute_valences_with_orders(molecule, &aromaticity.kekulized_orders);
        let stereo = crate::stereo::perceive_stereo(molecule, &rings, &aromaticity, &atom_valence);
        let symmetry = crate::symmetry::compute_symmetry(
            molecule,
            &molecule.components(),
            &rings,
            &aromaticity,
            &atom_valence,
        );
        Self {
            rings,
            aromaticity,
            atom_valence,
            stereo,
            symmetry,
        }
    }
}

fn export_error(message: &str) -> ChemError {
    ChemError::FormatError {
        format: "SMILES".into(),
        message: message.into(),
    }
}

fn omissions(resolved: &Molecule) -> Vec<IoWarning> {
    let mut warnings = Vec::new();
    let mut warn = |present, message: &str| {
        if present {
            warnings.push(IoWarning {
                code: IoWarningCode::FeatureOmitted,
                message: message.into(),
            });
        }
    };
    warn(
        !resolved.multi_center_bonds().is_empty(),
        "Multi-center bonds omitted",
    );
    warn(
        !resolved.stereo_groups().is_empty(),
        "Enhanced stereochemical groups omitted",
    );
    warn(
        resolved.atoms().iter().any(|atom| {
            !atom.query.is_empty()
                || (atom.kind.is_query() && atom.kind != AtomKind::Generic(GenericAtom::Any))
        }),
        "Atom query constraints omitted; atom lists and generic classes written as wildcards",
    );
    warn(
        resolved
            .bonds()
            .iter()
            .any(|b| b.query != BondQuery::None || b.topology != BondTopology::Either),
        "Bond query and topology constraints omitted",
    );
    warn(
        resolved.bonds().iter().any(|b| !b.order.is_covalent()),
        "Dative and non-covalent bonds omitted",
    );
    warnings
}

type Graph = BTreeMap<usize, Vec<(usize, usize)>>;
type Ranks = BTreeMap<usize, usize>;

pub fn export_smiles(
    original: &Molecule,
    options: &SmilesExportOptions,
) -> ChemResult<SmilesExportResult> {
    let warnings = omissions(original);
    let original_state = Perception::compute(original);
    let mut stereo = if options.isomeric {
        tetra_sites(original, &original_state)
    } else {
        BTreeMap::new()
    };
    let folded = if options.canonical {
        fold_protium(original, &original_state, &mut stereo)?
    } else {
        None
    };
    let molecule = folded.as_ref().unwrap_or(original);
    let state = if folded.is_some() {
        Perception::compute(molecule)
    } else {
        original_state
    };
    let mut graph: Graph = (0..molecule.atom_count())
        .map(|a| (a, Vec::new()))
        .collect();
    for (id, b) in molecule
        .bonds()
        .iter()
        .enumerate()
        .filter(|(_, b)| b.order.is_covalent())
    {
        graph.entry(b.from).or_default().push((b.to, id));
        graph.entry(b.to).or_default().push((b.from, id));
    }
    let ranks = traversal_ranks(molecule, &graph, &state, options, &stereo);
    for neighbors in graph.values_mut() {
        neighbors.sort_by_key(|(a, _)| ranks[a]);
    }
    let mut roots: Vec<_> = graph.keys().copied().collect();
    roots.sort_by_key(|a| ranks[a]);
    let kekule = if options.canonical && options.kekule {
        canonical_kekule(molecule, &state, &roots)?
    } else {
        BTreeMap::new()
    };
    let directions = if options.isomeric {
        alkene_directions(molecule, &state, &graph, &ranks)?
    } else {
        BTreeMap::new()
    };
    let writer = Writer {
        molecule,
        state: &state,
        graph: &graph,
        options,
        directions,
        stereo,
        kekule,
    };
    let mut components = Vec::new();
    let mut visited = BTreeSet::new();
    for root in roots {
        if visited.insert(root) {
            components.push(writer.component(root, &mut visited)?);
        }
    }
    if options.canonical {
        components.sort();
    }
    Ok(SmilesExportResult {
        smiles: components.join("."),
        warnings,
    })
}

// A parity in an arbitrary reference order is independent of how the output tree is
// rooted. An odd permutation reverses it, including when explicit protium is folded.
struct TetraSite {
    reference: [Option<usize>; 4],
    clockwise: bool,
    descriptor: Option<TetrahedralDescriptor>,
}

impl TetraSite {
    fn in_order(&self, order: [Option<usize>; 4]) -> Option<bool> {
        let mut permutation = [0; 4];
        for (i, a) in order.iter().enumerate() {
            permutation[i] = self.reference.iter().position(|b| b == a)?;
        }
        let mut clockwise = self.clockwise;
        for (i, a) in permutation.iter().enumerate() {
            for b in &permutation[i + 1..] {
                clockwise ^= a > b;
            }
        }
        Some(clockwise)
    }
}

fn tetra_sites(molecule: &Molecule, state: &Perception) -> BTreeMap<usize, TetraSite> {
    let mut sites = BTreeMap::new();
    let mut relative = BTreeSet::new();
    for b in molecule
        .bonds()
        .iter()
        .filter(|b| matches!(b.stereo, BondStereo::Up | BondStereo::Down))
    {
        let id = b.from;
        if sites.contains_key(&id) {
            continue;
        }
        let descriptor = state.stereo.atom_descriptor(id);
        if matches!(
            descriptor,
            Some(
                TetrahedralDescriptor::Either
                    | TetrahedralDescriptor::Ambiguous
                    | TetrahedralDescriptor::Unspecified
            )
        ) {
            continue;
        }
        let bonds: Vec<_> = molecule
            .incident_bonds(id)
            .filter(|(_, b)| b.order.is_covalent())
            .collect();
        let mut ligands: Vec<_> = bonds.iter().map(|(_, b)| b.other(id)).collect();
        if ligands.len() == 3 {
            ligands.push(None);
        }
        let Ok(reference) = ligands.try_into() else {
            continue;
        };
        let Some(clockwise) = wedge_parity(molecule, id, reference) else {
            continue;
        };
        if descriptor.is_none() {
            let mut classes = BTreeSet::new();
            let duplicate = bonds
                .iter()
                .filter_map(|(_, b)| b.other(id))
                .any(|a| !classes.insert(state.symmetry.symmetry_class(a)));
            let implicit_h = state.atom_valence[id].implicit_hydrogens;
            let ordinary_h_arm = bonds
                .iter()
                .filter_map(|(_, b)| molecule.atom(b.other(id)?))
                .any(|a| a.atomic_number() == Some(1) && a.isotope.is_none());
            if state.aromaticity.is_atom_aromatic(id)
                || implicit_h > 1
                || (implicit_h == 1 && ordinary_h_arm)
                || (bonds.len() == 3
                    && implicit_h == 0
                    && !matches!(
                        molecule.atoms()[id].atomic_number(),
                        Some(7 | 15 | 16 | 33 | 34)
                    ))
            {
                continue;
            }
            if duplicate {
                // Two equivalent ring paths can encode relative cis/trans stereo when
                // another center is marked. Identical pendant ligands cannot.
                let ring_paths = bonds
                    .iter()
                    .filter(|(i, _)| state.rings.is_bond_in_ring(*i))
                    .count();
                let mut outside = BTreeSet::new();
                if ring_paths < 2
                    || bonds
                        .iter()
                        .filter(|(i, _)| !state.rings.is_bond_in_ring(*i))
                        .filter_map(|(_, b)| b.other(id))
                        .any(|a| !outside.insert(state.symmetry.symmetry_class(a)))
                {
                    continue;
                }
                relative.insert(id);
            }
        }
        sites.insert(
            id,
            TetraSite {
                reference,
                clockwise,
                descriptor,
            },
        );
    }
    let unsupported: Vec<_> = relative
        .iter()
        .filter(|id| {
            !state.rings.ring_systems.iter().any(|system| {
                system.atoms.contains(id)
                    && system
                        .atoms
                        .iter()
                        .any(|a| a != *id && sites.contains_key(a))
            })
        })
        .copied()
        .collect();
    for id in unsupported {
        sites.remove(&id);
    }
    sites
}

// Canonical SMILES identifies ordinary terminal protium with an implicit hydrogen only
// when valence perception can restore the same count. Isotopic, mapped and charged H,
// isolated hydrogen, and H-H remain explicit vertices.
fn fold_protium(
    molecule: &Molecule,
    state: &Perception,
    stereo: &mut BTreeMap<usize, TetraSite>,
) -> ChemResult<Option<Molecule>> {
    let mut candidates: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (id, _) in molecule.atoms().iter().enumerate().filter(|(_, a)| {
        a.atomic_number() == Some(1)
            && a.isotope.is_none()
            && a.atom_map.is_none()
            && a.formal_charge == 0
            && a.radical == RadicalState::None
            && a.query.is_empty()
    }) {
        let mut bonds = molecule.incident_bonds(id);
        let Some((_, b)) = bonds.next() else {
            continue;
        };
        if bonds.next().is_some()
            || b.order != BondOrder::Single
            || b.query != BondQuery::None
            || molecule
                .multi_center_bonds()
                .iter()
                .any(|g| g.contains_atom(id))
        {
            continue;
        }
        if let Some(parent) = b.other(id)
            && molecule.atoms()[parent]
                .atomic_number()
                .is_some_and(|z| z != 1)
        {
            candidates.entry(parent).or_default().push(id);
        }
    }
    let mut folded = BTreeSet::new();
    for (id, hydrogens) in candidates {
        let before = state.atom_valence[id];
        let Ok(count) = u8::try_from(hydrogens.len()) else {
            continue;
        };
        let after = crate::valence::compute_atom_valence(
            &molecule.atoms()[id],
            before
                .covalent_bond_order_sum
                .saturating_sub(u16::from(count)),
            before.explicit_hydrogens.saturating_sub(count),
        );
        if before.valence_overflow
            || after.valence_overflow
            || after
                .implicit_hydrogens
                .checked_sub(before.implicit_hydrogens)
                != Some(count)
        {
            continue;
        }
        folded.extend(hydrogens);
    }
    if folded.is_empty() {
        return Ok(None);
    }
    let mut builder = MolBuilder::new();
    let mut remap = BTreeMap::new();
    for (id, atom) in molecule.atoms().iter().enumerate() {
        if !folded.contains(&id) {
            remap.insert(id, builder.add_atom(atom.clone()));
        }
    }
    for bond in molecule.bonds() {
        if let (Some(&from), Some(&to)) = (remap.get(&bond.from), remap.get(&bond.to)) {
            builder.add_bond(Bond { from, to, ..*bond });
        }
    }
    for (id, mut site) in std::mem::take(stereo) {
        for ligand in &mut site.reference {
            *ligand = ligand.and_then(|i| remap.get(&i).copied());
        }
        if let Some(&new) = remap.get(&id) {
            stereo.insert(new, site);
        }
    }
    Ok(Some(builder.build()?))
}

// The ordinary symmetry certificate ignores mapped indices and stereochemistry. Refine only
// components in which those decorations actually distinguish topologically equivalent sites.
fn traversal_ranks(
    molecule: &Molecule,
    graph: &Graph,
    state: &Perception,
    options: &SmilesExportOptions,
    stereo: &BTreeMap<usize, TetraSite>,
) -> Ranks {
    if !options.canonical {
        return (0..molecule.atom_count()).map(|i| (i, i)).collect();
    }
    let mut decorations = BTreeMap::new();
    let mut dependent = BTreeSet::new();
    for (&id, site) in stereo {
        let mut classes = BTreeSet::new();
        if site.descriptor.is_none()
            || graph[&id]
                .iter()
                .any(|(other, _)| !classes.insert(state.symmetry.symmetry_class(*other)))
        {
            dependent.insert(id);
        }
    }
    for (id, atom) in molecule.atoms().iter().enumerate() {
        let tetra = if dependent.contains(&id) {
            5
        } else if options.isomeric {
            match stereo.get(&id).and_then(|s| s.descriptor) {
                Some(TetrahedralDescriptor::R) => 1,
                Some(TetrahedralDescriptor::S) => 2,
                Some(TetrahedralDescriptor::PseudoR) => 3,
                Some(TetrahedralDescriptor::PseudoS) => 4,
                _ if stereo.contains_key(&id) => 5,
                _ => 0,
            }
        } else {
            0
        };
        let alkene = options
            .isomeric
            .then(|| {
                graph[&id]
                    .iter()
                    .filter_map(|(_, b)| {
                        state
                            .stereo
                            .bond_descriptor(*b)
                            .filter(|&d| definite_alkene(d))
                    })
                    .next()
            })
            .flatten();
        decorations.insert(
            id,
            (
                state.symmetry.symmetry_class(id),
                atom.atom_map.filter(|_| options.include_atom_maps),
                tetra,
                alkene,
            ),
        );
    }
    let mut result = BTreeMap::new();
    for component in &state.symmetry.components {
        let ids = &component.canonical_order;
        let enriched = component.orbits.iter().any(|orbit| {
            orbit
                .windows(2)
                .any(|pair| decorations[&pair[0]] != decorations[&pair[1]])
        });
        let relative = ids.iter().any(|a| dependent.contains(a));
        let order = if enriched || relative {
            let index: Ranks = ids.iter().copied().zip(0..).collect();
            let colors = dense_colors(&ids.iter().map(|id| decorations[id]).collect::<Vec<_>>());
            let edges: Vec<Vec<_>> = ids
                .iter()
                .map(|id| {
                    let mut incident: Vec<_> = graph[id]
                        .iter()
                        .map(|(a, b)| {
                            let order = if state.aromaticity.is_bond_aromatic(*b) {
                                BondOrder::Aromatic
                            } else {
                                molecule.bonds()[*b].order
                            };
                            (index[a], order.order_x2())
                        })
                        .collect();
                    incident.sort_unstable();
                    incident
                })
                .collect();
            // For dependent ring stereo, equal CIP decorations can still encode distinct
            // configurations. Complete the graph certificate with parity in leaf rank order.
            let leaf_parity = |ranks: &[usize]| {
                ids.iter()
                    .enumerate()
                    .filter_map(|(i, id)| {
                        let site = stereo.get(id)?;
                        let mut order = site.reference;
                        order.sort_by_key(|a| a.map(|a| ranks[index[&a]]));
                        Some((ranks[i], ranks[i], u8::from(site.in_order(order)?)))
                    })
                    .collect::<Vec<_>>()
            };
            let labeling = canonical_colored(&edges, colors, &mut Vec::new(), &leaf_parity);
            labeling.order.into_iter().map(|i| ids[i]).collect()
        } else {
            ids.clone()
        };
        for id in order {
            result.insert(id, result.len());
        }
    }
    result
}

fn dense_colors<T: Ord>(keys: &[T]) -> Vec<usize> {
    let mut order: Vec<_> = (0..keys.len()).collect();
    order.sort_unstable_by_key(|&i| &keys[i]);
    let mut colors = vec![0; keys.len()];
    for pair in order.windows(2) {
        colors[pair[1]] = colors[pair[0]] + usize::from(keys[pair[0]] != keys[pair[1]]);
    }
    colors
}

struct Labeling {
    order: Vec<usize>,
    certificate: Vec<(usize, usize, u8)>,
}

// Individualize a tied class after equitable refinement. Equal leaf certificates yield
// automorphisms: their orbits prune subsequent choices, including at ancestor nodes.
fn canonical_colored(
    edges: &[Vec<(usize, u8)>],
    mut colors: Vec<usize>,
    generators: &mut Vec<Vec<usize>>,
    leaf_parity: &impl Fn(&[usize]) -> Vec<(usize, usize, u8)>,
) -> Labeling {
    loop {
        let keys: Vec<_> = edges
            .iter()
            .enumerate()
            .map(|(i, neighbors)| {
                let mut adjacent: Vec<_> = neighbors.iter().map(|&(j, e)| (e, colors[j])).collect();
                adjacent.sort_unstable();
                (colors[i], adjacent)
            })
            .collect();
        let next = dense_colors(&keys);
        if colors == next {
            break;
        }
        colors = next;
    }
    let mut classes = BTreeMap::<usize, Vec<usize>>::new();
    for (i, &color) in colors.iter().enumerate() {
        classes.entry(color).or_default().push(i);
    }
    let Some(class) = classes
        .values()
        .filter(|c| c.len() > 1)
        .min_by_key(|c| c.len())
    else {
        let order = classes.into_values().flatten().collect();
        let mut certificate: Vec<_> = edges
            .iter()
            .enumerate()
            .flat_map(|(i, neighbors)| {
                let colors = &colors;
                neighbors.iter().filter_map(move |&(j, e)| {
                    (colors[i] < colors[j]).then_some((colors[i], colors[j], e))
                })
            })
            .collect();
        certificate.extend(leaf_parity(&colors));
        certificate.sort_unstable();
        return Labeling { order, certificate };
    };
    let split = |chosen| {
        let keys: Vec<_> = colors
            .iter()
            .enumerate()
            .map(|(i, &c)| (c, i != chosen))
            .collect();
        dense_colors(&keys)
    };
    let mut best = canonical_colored(edges, split(class[0]), generators, leaf_parity);
    let mut tried = vec![class[0]];
    for &chosen in &class[1..] {
        let applicable: Vec<_> = generators
            .iter()
            .filter(|p| p.iter().enumerate().all(|(i, &j)| colors[i] == colors[j]))
            .collect();
        let mut pending = tried.clone();
        let mut covered = BTreeSet::new();
        while let Some(i) = pending.pop() {
            if covered.insert(i) {
                pending.extend(applicable.iter().map(|p| p[i]));
            }
        }
        if covered.contains(&chosen) || tried.iter().any(|&i| edges[i] == edges[chosen]) {
            continue;
        }
        let candidate = canonical_colored(edges, split(chosen), generators, leaf_parity);
        match candidate.certificate.cmp(&best.certificate) {
            std::cmp::Ordering::Less => best = candidate,
            std::cmp::Ordering::Equal => {
                let mut permutation = vec![0; edges.len()];
                for (&a, &b) in best.order.iter().zip(&candidate.order) {
                    permutation[a] = b;
                }
                generators.push(permutation);
            }
            std::cmp::Ordering::Greater => {}
        }
        tried.push(chosen);
    }
    best
}

// Give the existing matching solver canonical vertex and edge IDs and erase its authored
// resonance preference. Pin pyrrole/pyridine donors so resonance never moves a proton.
fn canonical_kekule(
    molecule: &Molecule,
    state: &Perception,
    order: &[usize],
) -> ChemResult<BTreeMap<usize, BondOrder>> {
    if state.aromaticity.aromatic_bonds.is_empty() {
        return Ok(BTreeMap::new());
    }
    let mut view = MolBuilder::new();
    let mut index = BTreeMap::new();
    for id in order {
        let mut atom = molecule.atoms()[*id].clone();
        if state.aromaticity.is_atom_aromatic(*id)
            && matches!(atom.atomic_number(), Some(7 | 15 | 33))
            && atom.formal_charge == 0
            && molecule
                .incident_bonds(*id)
                .filter(|(_, b)| b.order.is_covalent())
                .count()
                == 2
        {
            atom.explicit_valence = Some(if state.atom_valence[*id].implicit_hydrogens == 0 {
                3
            } else {
                2
            });
        }
        index.insert(*id, view.add_atom(atom));
    }
    let mut bonds: Vec<_> = molecule
        .bonds()
        .iter()
        .enumerate()
        .filter(|(_, b)| b.order.is_covalent())
        .collect();
    bonds.sort_by_key(|(_, b)| {
        let (a, b) = (index[&b.from], index[&b.to]);
        (a.min(b), a.max(b))
    });
    let mut mapping = BTreeMap::new();
    for (bond_index, b) in bonds {
        let order = if state.aromaticity.is_bond_aromatic(bond_index) {
            BondOrder::Aromatic
        } else {
            b.order
        };
        let id = view.add_bond_with_order(index[&b.from], index[&b.to], order);
        mapping.insert(id, bond_index);
    }
    let assignment = crate::aromaticity::kekulize_graph(&view.build()?);
    if !assignment.unkekulizable_bonds.is_empty() {
        return Err(export_error("Aromatic component has no Kekulé form"));
    }
    Ok(assignment
        .kekulized_orders
        .into_iter()
        .map(|(id, order)| (mapping[&id], order))
        .collect())
}

fn definite_alkene(d: DoubleBondDescriptor) -> bool {
    matches!(
        d,
        DoubleBondDescriptor::E
            | DoubleBondDescriptor::Z
            | DoubleBondDescriptor::SeqCis
            | DoubleBondDescriptor::SeqTrans
    )
}

// A variable is a slash in the low-rank -> high-rank orientation. Equality or inversion
// relations couple the two sides of each alkene and any shared polyene substituent bonds.
fn alkene_directions(
    molecule: &Molecule,
    state: &Perception,
    graph: &Graph,
    ranks: &Ranks,
) -> ChemResult<BTreeMap<(usize, usize), bool>> {
    let mut axes = Vec::new();
    let mut marked = BTreeSet::new();
    for center in state
        .stereo
        .double_bonds
        .values()
        .filter(|s| definite_alkene(s.descriptor))
    {
        let axis = &molecule.bonds()[center.bond];
        let arm = |end: usize| {
            let origin = molecule.atoms()[end].position?;
            let (other, id) = graph[&end].iter().find(|(other, id)| {
                molecule.bonds()[*id].order == BondOrder::Single
                    && molecule.atoms()[*other].position.is_some()
            })?;
            Some((origin, *id, molecule.atoms()[*other].position?))
        };
        if let (Some((from, left, a)), Some((to, right, b))) = (arm(axis.from), arm(axis.to)) {
            let delta = to - from;
            if delta.cross(a - from).abs() > 1e-9 && delta.cross(b - to).abs() > 1e-9 {
                marked.extend([left, right]);
                axes.push((axis, delta));
            }
        }
    }
    let mut relations = BTreeMap::<usize, Vec<(usize, bool)>>::new();
    for (axis, delta) in axes {
        let mut reference = None;
        for endpoint in [axis.from, axis.to] {
            for &(other, id) in &graph[&endpoint] {
                if !marked.contains(&id) {
                    continue;
                }
                let (Some(a), Some(b)) = (
                    molecule.atoms()[other].position,
                    molecule.atoms()[endpoint].position,
                ) else {
                    continue;
                };
                let side = delta.cross(a - b);
                let sign = (side > 0.) ^ (ranks[&endpoint] > ranks[&other]);
                if let Some((first, base)) = reference {
                    relations.entry(first).or_default().push((id, sign ^ base));
                    relations.entry(id).or_default().push((first, sign ^ base));
                } else {
                    reference = Some((id, sign));
                }
            }
        }
    }
    let mut seeds: Vec<_> = marked.into_iter().collect();
    seeds.sort_by_key(|id| {
        let bond = molecule.bonds()[*id];
        let (a, b) = (ranks[&bond.from], ranks[&bond.to]);
        (a.min(b), a.max(b))
    });
    let mut values = BTreeMap::new();
    let mut result = BTreeMap::new();
    for seed in seeds {
        if values.contains_key(&seed) {
            continue;
        }
        let mut pending = vec![(seed, true)];
        while let Some((id, value)) = pending.pop() {
            if let Some(&old) = values.get(&id) {
                if old != value {
                    return Err(export_error("Inconsistent alkene directions"));
                }
                continue;
            }
            values.insert(id, value);
            let b = molecule.bonds()[id];
            let forward = value ^ (ranks[&b.from] > ranks[&b.to]);
            result.insert((b.from, b.to), forward);
            result.insert((b.to, b.from), !forward);
            pending.extend(
                relations
                    .get(&id)
                    .into_iter()
                    .flatten()
                    .map(|&(other, invert)| (other, value ^ invert)),
            );
        }
    }
    Ok(result)
}

struct Writer<'a> {
    molecule: &'a Molecule,
    state: &'a Perception,
    graph: &'a Graph,
    options: &'a SmilesExportOptions,
    stereo: BTreeMap<usize, TetraSite>,
    directions: BTreeMap<(usize, usize), bool>,
    kekule: BTreeMap<usize, BondOrder>,
}

#[derive(Default)]
struct Node {
    parent: Option<usize>,
    children: Vec<(usize, usize)>,
    rings: Vec<(usize, usize, u8, bool)>,
}

impl Writer<'_> {
    fn component(&self, root: usize, visited: &mut BTreeSet<usize>) -> ChemResult<String> {
        let mut nodes = BTreeMap::from([(root, Node::default())]);
        let mut tree_order = vec![root];
        let mut closures = Vec::new();
        let mut seen_edges = BTreeSet::new();
        let mut stack = vec![(root, 0)];
        while let Some((id, next)) = stack.last_mut() {
            let here = *id;
            let Some(&(neighbor, edge)) = self.graph[&here].get(*next) else {
                stack.pop();
                continue;
            };
            *next += 1;
            if !seen_edges.insert(edge) {
                continue;
            }
            if visited.insert(neighbor) {
                nodes
                    .entry(here)
                    .or_default()
                    .children
                    .push((neighbor, edge));
                nodes.insert(
                    neighbor,
                    Node {
                        parent: Some(here),
                        ..Default::default()
                    },
                );
                tree_order.push(neighbor);
                stack.push((neighbor, 0));
            } else {
                // In undirected DFS the earlier endpoint is an ancestor of this node.
                closures.push((neighbor, here, edge));
            }
        }
        let index: Ranks = tree_order.iter().copied().zip(0..).collect();
        closures.sort_by_key(|(open, close, _)| (index[open], index[close]));
        let mut active = Vec::<(usize, u8)>::new();
        for (open, close, edge) in closures {
            active.retain(|&(end, _)| end >= index[&open]);
            let digit = (1..=99)
                .find(|digit| !active.iter().any(|&(_, d)| d == *digit))
                .ok_or_else(|| {
                    export_error("SMILES traversal requires more than 99 simultaneous ring numbers")
                })?;
            active.push((index[&close], digit));
            nodes
                .entry(open)
                .or_default()
                .rings
                .push((close, edge, digit, true));
            nodes
                .entry(close)
                .or_default()
                .rings
                .push((open, edge, digit, false));
        }

        enum Token {
            Atom(usize),
            Bond(usize, usize, usize),
            Open,
            Close,
        }
        let mut pending = vec![Token::Atom(root)];
        let mut smiles = String::new();
        while let Some(token) = pending.pop() {
            match token {
                Token::Open => smiles.push('('),
                Token::Close => smiles.push(')'),
                Token::Bond(from, to, id) => smiles.push_str(self.bond_token(from, to, id)?),
                Token::Atom(id) => {
                    let node = &nodes[&id];
                    let chiral = if self.options.isomeric {
                        self.chirality(id, node)
                    } else {
                        ""
                    };
                    smiles.push_str(&self.atom_token(id, chiral)?);
                    for &(other, edge, digit, opening) in &node.rings {
                        if opening {
                            smiles.push_str(self.bond_token(id, other, edge)?);
                        }
                        if digit >= 10 {
                            smiles.push('%');
                        }
                        smiles.push_str(&digit.to_string());
                    }
                    for (i, &(other, edge)) in node.children.iter().enumerate().rev() {
                        let branch = i + 1 < node.children.len();
                        if branch {
                            pending.push(Token::Close);
                        }
                        pending.push(Token::Atom(other));
                        pending.push(Token::Bond(id, other, edge));
                        if branch {
                            pending.push(Token::Open);
                        }
                    }
                }
            }
        }
        Ok(smiles)
    }

    fn aromatic_atom(&self, id: usize) -> bool {
        !self.options.kekule
            && self.state.aromaticity.is_atom_aromatic(id)
            && matches!(
                self.molecule.atoms()[id].atomic_number(),
                Some(5 | 6 | 7 | 8 | 15 | 16 | 33 | 34)
            )
    }

    fn bond_token(&self, from: usize, to: usize, id: usize) -> ChemResult<&'static str> {
        if let Some(&up) = self.directions.get(&(from, to)) {
            return Ok(if up { "/" } else { "\\" });
        }
        let aromatic_ends = self.aromatic_atom(from) && self.aromatic_atom(to);
        if aromatic_ends && self.state.aromaticity.is_bond_aromatic(id) {
            return Ok("");
        }
        let bond = self.molecule.bonds()[id];
        let order = self
            .kekule
            .get(&id)
            .copied()
            .or_else(|| self.state.aromaticity.kekulized_order(id))
            .unwrap_or(bond.order);
        Ok(match order {
            BondOrder::Single if aromatic_ends => "-",
            BondOrder::Single => "",
            BondOrder::Double => "=",
            BondOrder::Triple => "#",
            BondOrder::Quadruple => "$",
            BondOrder::Aromatic if !self.options.kekule => ":",
            _ => {
                return Err(export_error(
                    "Cannot represent this bond in the requested SMILES notation",
                ));
            }
        })
    }

    fn atom_token(&self, id: usize, chiral: &str) -> ChemResult<String> {
        let atom = &self.molecule.atoms()[id];
        let aromatic = self.aromatic_atom(id);
        let z = atom.atomic_number();
        let mut symbol = if z.is_some() {
            atom.kind.label()
        } else {
            "*".into()
        };
        if aromatic {
            symbol.make_ascii_lowercase();
        }
        let map = atom
            .atom_map
            .filter(|&n| n != 0 && self.options.include_atom_maps);
        let h = self.state.atom_valence[id].implicit_hydrogens;
        let sum = self.state.atom_valence[id].covalent_bond_order_sum;
        let implicit = if aromatic {
            match z {
                Some(5 | 6) => Some(u16::from(
                    3u8.saturating_sub(self.graph[&id].len().try_into().unwrap_or(u8::MAX)),
                )),
                Some(7 | 8 | 15 | 16) => Some(0),
                _ => None,
            }
        } else {
            let permitted: &[u16] = match z {
                Some(5) => &[3],
                Some(6) => &[4],
                Some(7 | 15) => &[3, 5],
                Some(8) => &[2],
                Some(16) => &[2, 4, 6],
                Some(9 | 17 | 35 | 53) => &[1],
                None => &[0],
                _ => &[],
            };
            (!permitted.is_empty())
                .then(|| permitted.iter().find(|&&v| v >= sum).map_or(0, |v| v - sum))
        };
        if atom.isotope.is_none()
            && chiral.is_empty()
            && atom.formal_charge == 0
            && atom.radical == RadicalState::None
            && map.is_none()
            && implicit == Some(u16::from(h))
        {
            return Ok(symbol);
        }
        if h > 9 {
            return Err(export_error("SMILES bracket hydrogen count exceeds 9"));
        }
        let mut token = String::from("[");
        if let Some(n) = atom.isotope {
            token.push_str(&n.to_string());
        }
        token.push_str(&symbol);
        token.push_str(chiral);
        if h != 0 {
            token.push('H');
            if h > 1 {
                token.push_str(&h.to_string());
            }
        }
        if atom.formal_charge != 0 {
            token.push(if atom.formal_charge > 0 { '+' } else { '-' });
            let charge = atom.formal_charge.unsigned_abs();
            if charge > 1 {
                token.push_str(&charge.to_string());
            }
        }
        if let Some(n) = map {
            token.push(':');
            token.push_str(&n.to_string());
        }
        token.push(']');
        Ok(token)
    }

    fn chirality(&self, id: usize, node: &Node) -> &'static str {
        let Some(site) = self.stereo.get(&id) else {
            return "";
        };
        let neighbors = &self.graph[&id];
        let mut order = Vec::with_capacity(4);
        if let Some(parent) = node.parent {
            order.push(Some(parent));
        }
        let implicit_h = self.state.atom_valence[id].implicit_hydrogens != 0;
        if neighbors.len() == 3 && implicit_h {
            order.push(None);
        }
        order.extend(node.rings.iter().map(|&(other, ..)| Some(other)));
        order.extend(node.children.iter().map(|&(other, _)| Some(other)));
        if neighbors.len() == 3 && !implicit_h {
            order.push(None);
        }
        let Ok(order) = order.try_into() else {
            return "";
        };
        match site.in_order(order) {
            Some(true) => "@@",
            Some(false) => "@",
            None => "",
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::smiles::import_smiles;

    fn canonical(input: &str) -> String {
        let result = import_smiles(input, &Default::default()).unwrap();
        export_smiles(&result.molecule, &Default::default())
            .unwrap()
            .smiles
    }

    #[test]
    fn canonical_protium_folding_keeps_winding_and_isotope() {
        assert_eq!(canonical("[H][C@](F)(Cl)Br"), canonical("[C@H](F)(Cl)Br"));
        assert!(canonical("[2H][C@](F)(Cl)Br").contains("[2H]"));
        assert_ne!(canonical("[H][C@](F)(Cl)Br"), canonical("[C@@H](F)(Cl)Br"));
    }

    #[test]
    fn redundant_single_wedge_does_not_encode_an_achiral_center() {
        for smiles in ["C[C@](C)(F)Cl", "C[C@H]1CC(C1)O"] {
            assert!(!canonical(smiles).contains('@'), "{smiles}");
        }
    }
}
