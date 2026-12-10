//! SMARTS query serialization (FR-6.2.2.1, FR-6.2.2.4).
use std::collections::{BTreeMap, BTreeSet};

use super::{SmartsExportOptions, SmartsExportResult};
use crate::data::elements::all_elements;
use crate::io::{IoWarning, IoWarningCode, smiles::wedge_parity};
use crate::{
    AromaticityConstraint, Atom, AtomKind, Bond, BondOrder, BondQuery, BondTopology, ChemError,
    ChemResult, DoubleBondDescriptor, GenericAtom, Molecule, QueryCount, RadicalState, RingInfo,
    StereoInfo,
};
fn invalid(message: &str) -> ChemError {
    ChemError::FormatError {
        format: "SMARTS".into(),
        message: message.into(),
    }
}

fn omissions(resolved: &Molecule) -> Vec<IoWarning> {
    let reasons = [
        (
            !resolved.multi_center_bonds().is_empty(),
            "Multi-center bonds omitted",
        ),
        (
            !resolved.stereo_groups().is_empty(),
            "Enhanced stereochemical groups omitted",
        ),
        (
            resolved.bonds().iter().any(|b| !b.order.is_covalent()),
            "Dative and non-covalent bonds omitted",
        ),
        (
            resolved
                .atoms()
                .iter()
                .any(|a| a.radical != RadicalState::None),
            "Radical state omitted",
        ),
    ];
    reasons
        .into_iter()
        .filter(|(present, _)| *present)
        .map(|(_, message)| IoWarning {
            code: IoWarningCode::FeatureOmitted,
            message: message.to_string(),
        })
        .collect()
}

fn elements(numbers: impl Iterator<Item = u8>, negated: bool) -> String {
    let prefix = if negated { "!#" } else { "#" };
    numbers
        .map(|n| format!("{prefix}{n}"))
        .collect::<Vec<_>>()
        .join(if negated { ";" } else { "," })
}

fn atom_token(
    atom: &Atom,
    stereo: &str,
    degree: usize,
    ring_degree: usize,
    include_maps: bool,
) -> ChemResult<String> {
    let mut primitives = vec![match &atom.kind {
        AtomKind::Element(z) => match atom.isotope {
            Some(mass) => format!("{mass}#{z}"),
            None => format!("#{z}"),
        },
        AtomKind::Generic(GenericAtom::Any) => "*".into(),
        AtomKind::Generic(GenericAtom::AnyHeavy) => "!#1".into(),
        AtomKind::Generic(GenericAtom::Hetero) => "!#1;!#6".into(),
        AtomKind::Generic(GenericAtom::Halogen) => "#9,#17,#35,#53,#85".into(),
        AtomKind::Generic(GenericAtom::Metal) => elements(
            all_elements()?
                .iter()
                .filter(|e| e.is_metal)
                .map(|e| e.atomic_number),
            false,
        ),
        AtomKind::List(list) => elements(list.elements.iter().copied(), list.negated),
    }];
    if let Some(aromaticity) = atom.query.aromaticity {
        primitives.push(
            match aromaticity {
                AromaticityConstraint::Aliphatic => "A",
                AromaticityConstraint::Aromatic => "a",
            }
            .into(),
        );
    }
    if atom.formal_charge != 0 {
        primitives.push(format!("{:+}", atom.formal_charge));
    }
    if let Some(n) = atom.explicit_valence {
        primitives.push(format!("v{n}"));
    }
    if let Some(count) = atom.query.substitution_count {
        match count {
            QueryCount::AsDrawn => primitives.push(format!("D{degree}")),
            QueryCount::Exact(n) => primitives.push(format!("D{n}")),
            QueryCount::AtLeast(n) => primitives.extend((0..n).map(|i| format!("!D{i}"))),
        }
    }
    if let Some(count) = atom.query.ring_bond_count {
        match count {
            QueryCount::Exact(0) => primitives.push("R0".into()),
            QueryCount::Exact(n) => primitives.push(format!("x{n}")),
            QueryCount::AsDrawn if ring_degree == 0 => primitives.push("R0".into()),
            QueryCount::AsDrawn => primitives.push(format!("x{ring_degree}")),
            QueryCount::AtLeast(1 | 2) => primitives.push("R".into()),
            QueryCount::AtLeast(n) => primitives.extend((0..n).map(|i| format!("!x{i}"))),
        }
    }
    if atom.query.unsaturated {
        primitives.push("$(*=,#,:*)".into());
    }
    if !stereo.is_empty() {
        primitives.push(stereo.into());
    }
    let mut result = format!("[{}", primitives.join(";"));
    if let Some(map) = atom.atom_map.filter(|&n| include_maps && n != 0) {
        result.push_str(&format!(":{map}"));
    }
    result.push(']');
    Ok(result)
}

fn bond_token(bond: &Bond, direction: Option<bool>) -> ChemResult<String> {
    let order = match bond.query {
        BondQuery::Any => "~",
        BondQuery::SingleOrDouble => "-,=",
        BondQuery::SingleOrAromatic => "-,:",
        BondQuery::DoubleOrAromatic => "=,:",
        BondQuery::None => match bond.order {
            BondOrder::Single => match direction {
                Some(true) => "/",
                Some(false) => "\\",
                None => "-",
            },
            BondOrder::Double => "=",
            BondOrder::Triple => "#",
            BondOrder::Quadruple => "$",
            BondOrder::Aromatic => ":",
            _ => return Err(invalid("Unsupported SMARTS bond order")),
        },
    };
    let topology = match bond.topology {
        BondTopology::Either => "",
        BondTopology::Ring => ";@",
        BondTopology::Chain => ";!@",
    };
    Ok(format!("{order}{topology}"))
}

type Adjacency = BTreeMap<usize, Vec<(usize, usize)>>;

// Slash variables are oriented from Bond::from to Bond::to. Link the two
// reference arms of each alkene, so a shared arm in a diene has one spelling.
fn alkene_directions(
    molecule: &Molecule,
    rings: &RingInfo,
    stereo: &StereoInfo,
    graph: &Adjacency,
) -> ChemResult<BTreeMap<usize, bool>> {
    let mut links = BTreeMap::<usize, Vec<(usize, bool)>>::new();
    let mut axes = Vec::new();
    let mut marked = BTreeSet::new();
    for (axis_id, axis) in molecule.bonds().iter().enumerate().filter(|(_, b)| {
        b.order == BondOrder::Double
            && b.query == BondQuery::None
            && b.stereo != crate::BondStereo::CrossedDouble
    }) {
        if rings
            .smallest_ring_size_for_bond(axis_id)
            .is_some_and(|n| n <= 7)
        {
            continue;
        }
        // Generic atoms can lack CIP priorities. Their layout can still
        // specify the relative sides of two chosen query bonds.
        let query = [axis.from, axis.to].into_iter().any(|end| {
            molecule.atoms()[end].is_query()
                || graph[&end].iter().any(|&(other, edge)| {
                    molecule.atoms()[other].is_query() || molecule.bonds()[edge].is_query()
                })
        });
        let definite = stereo.double_bonds.get(&axis_id).is_some_and(|s| {
            matches!(
                s.descriptor,
                DoubleBondDescriptor::E
                    | DoubleBondDescriptor::Z
                    | DoubleBondDescriptor::SeqCis
                    | DoubleBondDescriptor::SeqTrans
            )
        });
        if !query && !definite {
            continue;
        }
        let (Some(to), Some(from)) = (
            molecule.atoms()[axis.to].position,
            molecule.atoms()[axis.from].position,
        ) else {
            continue;
        };
        let delta = to - from;
        let arm = |end| {
            graph[&end].iter().find_map(|&(other, id)| {
                let bond = &molecule.bonds()[id];
                let offset = molecule.atoms()[other].position? - molecule.atoms()[end].position?;
                (bond.order == BondOrder::Single
                    && bond.query == BondQuery::None
                    && delta.cross(offset).abs() > 1e-9)
                    .then_some(id)
            })
        };
        if let (Some(left), Some(right)) = (arm(axis.from), arm(axis.to)) {
            marked.extend([left, right]);
            axes.push((axis, delta));
        }
    }
    // A conjugated neighbor may also mark an arm on this axis. Constrain all
    // marked arms to give consistent signs when both substituents have slashes.
    for (axis, delta) in axes {
        let mut reference = None;
        for end in [axis.from, axis.to] {
            for &(other, id) in &graph[&end] {
                if !marked.contains(&id) {
                    continue;
                }
                let (Some(a), Some(b)) = (
                    molecule.atoms()[other].position,
                    molecule.atoms()[end].position,
                ) else {
                    continue;
                };
                let offset = a - b;
                let sign = (delta.cross(offset) > 0.) ^ (molecule.bonds()[id].from != end);
                if let Some((first_id, first_sign)) = reference {
                    let flip = sign ^ first_sign;
                    links.entry(first_id).or_default().push((id, flip));
                    links.entry(id).or_default().push((first_id, flip));
                } else {
                    reference = Some((id, sign));
                }
            }
        }
    }
    let mut signs = BTreeMap::new();
    for &seed in links.keys() {
        if signs.contains_key(&seed) {
            continue;
        }
        let mut pending = vec![(seed, true)];
        while let Some((id, value)) = pending.pop() {
            if let Some(&old) = signs.get(&id) {
                if old != value {
                    return Err(invalid("Inconsistent alkene directions"));
                }
                continue;
            }
            signs.insert(id, value);
            pending.extend(
                links[&id]
                    .iter()
                    .map(|&(other, flip)| (other, value ^ flip)),
            );
        }
    }
    Ok(signs)
}

#[derive(Default)]
struct Node {
    parent: Option<usize>,
    children: Vec<(usize, usize)>,
    rings: Vec<(usize, usize)>,
}

// Record tree and closure edges before emitting any atom, since a later
// closure introduces a digit (and a tetrahedral ligand) on an earlier atom.
fn spanning_forest(graph: &Adjacency) -> (Vec<usize>, BTreeMap<usize, Node>) {
    let mut nodes = BTreeMap::<usize, Node>::new();
    let mut roots = Vec::new();
    let mut edges = BTreeSet::new();
    for &root in graph.keys() {
        if nodes.contains_key(&root) {
            continue;
        }
        roots.push(root);
        nodes.insert(root, Node::default());
        let mut stack = vec![(root, graph[&root].iter())];
        while let Some((id, neighbors)) = stack.last_mut() {
            let here = *id;
            let Some(&(other, bond)) = neighbors.next() else {
                stack.pop();
                continue;
            };
            if !edges.insert(bond) {
                continue;
            }
            if let std::collections::btree_map::Entry::Vacant(entry) = nodes.entry(other) {
                entry.insert(Node {
                    parent: Some(here),
                    ..Default::default()
                });
                nodes.entry(here).or_default().children.push((other, bond));
                stack.push((other, graph[&other].iter()));
            } else {
                nodes.entry(here).or_default().rings.push((other, bond));
                nodes.entry(other).or_default().rings.push((here, bond));
            }
        }
    }
    (roots, nodes)
}

fn chirality(molecule: &Molecule, id: usize, node: &Node) -> &'static str {
    let mut order: Vec<_> = node
        .parent
        .into_iter()
        .chain(node.rings.iter().chain(&node.children).map(|&(a, _)| a))
        .map(Some)
        .collect();
    if order.len() == 3 {
        // No total-H predicate is emitted. SMARTS counts the missing ligand
        // last in this spelling, including at a component root.
        order.push(None);
    }
    match order
        .try_into()
        .ok()
        .and_then(|order| wedge_parity(molecule, id, order))
    {
        Some(true) => "@@",
        Some(false) => "@",
        None => "",
    }
}

/// Export a molecular graph as a deterministic SMARTS query.
pub fn export_smarts(
    molecule: &Molecule,
    options: &SmartsExportOptions,
) -> ChemResult<SmartsExportResult> {
    let rings = molecule.rings();
    let stereo = molecule.cip_stereo();
    let mut warnings = omissions(molecule);
    if molecule.atoms().is_empty() {
        return Err(invalid("Cannot export an empty SMARTS query"));
    }
    let mut graph: Adjacency = (0..molecule.atom_count())
        .map(|id| (id, Vec::new()))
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
    for neighbors in graph.values_mut() {
        neighbors.sort_unstable();
    }
    let directions = alkene_directions(molecule, &rings, &stereo, &graph)?;
    let bond = |from, id| {
        let b = &molecule.bonds()[id];
        bond_token(b, directions.get(&id).map(|&d| d ^ (b.from != from)))
    };
    let (roots, nodes) = spanning_forest(&graph);
    let mut smarts = String::new();
    for root in roots {
        if !smarts.is_empty() {
            smarts.push('.');
        }
        enum Token {
            Branch(char),
            Atom(usize),
            Bond(usize, usize),
        }
        let mut pending = vec![Token::Atom(root)];
        let mut digits = BTreeMap::<usize, u8>::new();
        while let Some(token) = pending.pop() {
            match token {
                Token::Branch(c) => smarts.push(c),
                Token::Bond(from, id) => smarts.push_str(&bond(from, id)?),
                Token::Atom(id) => {
                    let node = &nodes[&id];
                    let parity = chirality(molecule, id, node);
                    if parity.is_empty()
                        && molecule.incident_bonds(id).any(|(_, b)| {
                            b.from == id
                                && matches!(
                                    b.stereo,
                                    crate::BondStereo::Up | crate::BondStereo::Down
                                )
                        })
                    {
                        warnings.push(IoWarning {
                            code: IoWarningCode::FeatureOmitted,
                            message: format!("Incomplete tetrahedral depiction omitted at {id}"),
                        });
                    }
                    let neighbors = &graph[&id];
                    let ring_degree = neighbors
                        .iter()
                        .filter(|(_, b)| rings.is_bond_in_ring(*b))
                        .count();
                    smarts.push_str(&atom_token(
                        &molecule.atoms()[id],
                        parity,
                        neighbors.len(),
                        ring_degree,
                        options.include_atom_maps,
                    )?);
                    for &(_, edge) in &node.rings {
                        let digit = if let Some(n) = digits.remove(&edge) {
                            n
                        } else {
                            let free = (1..=99)
                                .find(|n| !digits.values().any(|d| d == n))
                                .ok_or_else(|| {
                                    invalid("More than 99 simultaneous ring closures")
                                })?;
                            digits.insert(edge, free);
                            smarts.push_str(&bond(id, edge)?);
                            free
                        };
                        if digit >= 10 {
                            smarts.push('%');
                        }
                        smarts.push_str(&digit.to_string());
                    }
                    for (i, &(other, edge)) in node.children.iter().enumerate().rev() {
                        let branch = i + 1 < node.children.len();
                        if branch {
                            pending.push(Token::Branch(')'));
                        }
                        pending.push(Token::Atom(other));
                        pending.push(Token::Bond(id, edge));
                        if branch {
                            pending.push(Token::Branch('('));
                        }
                    }
                }
            }
        }
    }
    Ok(SmartsExportResult { smarts, warnings })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::import_smiles;
    use crate::{AtomQuery, MolBuilder};

    #[test]
    fn programmatic_predicates_preserve_precedence_and_atom_maps() {
        let mut builder = MolBuilder::new();
        let mut atom = Atom::with_kind(AtomKind::Generic(GenericAtom::Halogen))
            .unwrap()
            .with_query(AtomQuery {
                aromaticity: Some(AromaticityConstraint::Aliphatic),
                substitution_count: Some(QueryCount::AtLeast(2)),
                ring_bond_count: Some(QueryCount::AsDrawn),
                unsaturated: true,
            });
        atom.atom_map = Some(9);
        builder.add_atom(atom);
        let molecule = builder.build().unwrap();
        let with_maps = export_smarts(&molecule, &Default::default()).unwrap();
        assert!(with_maps.warnings.is_empty());
        assert_eq!(
            with_maps.smarts,
            "[#9,#17,#35,#53,#85;A;!D0;!D1;R0;$(*=,#,:*):9]"
        );
        let without_maps = export_smarts(
            &molecule,
            &SmartsExportOptions {
                include_atom_maps: false,
            },
        )
        .unwrap();
        assert!(!without_maps.smarts.contains(":9"));
    }

    #[test]
    fn authored_ring_counts_and_topology_use_molecular_graph() {
        let molecule = import_smiles("C1CC1.O", &Default::default())
            .unwrap()
            .molecule;
        let mut builder = molecule.to_builder();
        let atom = builder.atom_mut(0).unwrap();
        atom.query.ring_bond_count = Some(QueryCount::AsDrawn);
        atom.query.substitution_count = Some(QueryCount::AsDrawn);
        let edge = builder.bond_mut(0).unwrap();
        edge.topology = BondTopology::Ring;
        edge.query = BondQuery::SingleOrDouble;
        let molecule = builder.build().unwrap();
        let output = export_smarts(&molecule, &Default::default()).unwrap();
        assert!(output.warnings.is_empty());
        assert_eq!(output.smarts, "[#6;D2;x2]-1-,=;@[#6]-[#6]1.[#8]");
    }

    #[test]
    fn stereo_depictions_emit_distinct_query_constraints() {
        let write = |s| {
            let molecule = import_smiles(s, &Default::default()).unwrap().molecule;
            export_smarts(&molecule, &Default::default())
                .unwrap()
                .smarts
        };
        assert_ne!(write("F[C@](Cl)(Br)I"), write("F[C@@](Cl)(Br)I"));
        assert_ne!(write("F/C=C/F"), write("F/C=C\\F"));
        assert!(!write("FC=CF").contains('/'));

        // Neither wildcard axis atom has an absolute CIP assignment.
        let query = crate::io::import_smarts("*/[*]=[*]/*", &Default::default()).unwrap();
        let result = export_smarts(&query.molecule, &Default::default()).unwrap();
        assert_eq!(result.smarts, "[*]/[*]=[*]/[*]");
        assert!(result.warnings.is_empty());
    }

    #[test]
    fn reports_radical_and_dative_losses() {
        let mut builder = MolBuilder::new();
        let molecule = builder.clone().build().unwrap();
        assert!(matches!(
            export_smarts(&molecule, &Default::default()),
            Err(ChemError::FormatError { .. })
        ));
        let left = builder.add_atom(
            Atom::new(6)
                .unwrap()
                .with_radical(RadicalState::Monoradical),
        );
        let right = builder.add_element(12).unwrap();
        builder.add_bond_with_order(left, right, BondOrder::Dative);
        let molecule = builder.build().unwrap();
        let result = export_smarts(&molecule, &Default::default()).unwrap();
        assert_eq!(result.smarts, "[#6].[#12]");
        assert_eq!(result.warnings.len(), 2);
        assert!(
            result
                .warnings
                .iter()
                .all(|w| w.code == IoWarningCode::FeatureOmitted)
        );
    }
}
