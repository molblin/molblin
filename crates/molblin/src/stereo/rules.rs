//! Sequence Rules 1a–5, applied successively to the entire rooted digraph.
use std::borrow::Cow;
use std::cell::RefCell;
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, HashMap};

use super::digraph::{Digraph, Ligand, Node};
use super::geometry::{AxialCandidate, Perception};
use super::{
    AxialAxis, AxialDescriptor, DoubleBondDescriptor as Double, TetrahedralDescriptor as Tetra,
};
use crate::{BondOrder, BondStereo};

#[derive(Clone, Copy, Eq, Hash, PartialEq)]
enum Rule {
    AtomicNumber,
    DuplicateDistance,
    Isotope,
    Geometry,
    StereoClass,
    Pairing,
    Pseudo,
    Handedness(bool),
    Like(bool),
}

impl Rule {
    const ORDER: [Self; 7] = [
        Self::AtomicNumber,
        Self::DuplicateDistance,
        Self::Isotope,
        Self::Geometry,
        Self::StereoClass,
        Self::Pairing,
        Self::Pseudo,
    ];
}

impl Digraph<'_> {
    pub(super) fn compare(&self, root: usize, left: Ligand, right: Ligand) -> Ordering {
        if left == right {
            return Ordering::Equal;
        }
        let a = self.start(root, left);
        let b = self.start(root, right);
        let cmp = a.number.cmp(&b.number);
        if cmp != Ordering::Equal {
            return cmp;
        }

        // Index zero represents the actual root when identifying ring closures.
        let mut comparison = Comparison {
            graph: self,
            aux: &[],
            tree_edges: None,
            focus: 0,
            nodes: Cow::Owned(vec![self.root(root), a, b]),
            children: HashMap::new(),
            priorities: HashMap::new(),
        };
        comparison.compare_through(1, 2, Rule::Isotope)
    }
}

struct Comparison<'a, 'g> {
    graph: &'a Digraph<'g>,
    aux: &'a [Aux],
    tree_edges: Option<&'a [Vec<usize>]>,
    focus: usize,
    nodes: Cow<'a, [Node]>,
    children: HashMap<usize, Vec<usize>>,
    priorities: HashMap<(usize, usize, Rule), Ordering>,
}

impl Comparison<'_, '_> {
    fn compare_through(&mut self, left: usize, right: usize, last: Rule) -> Ordering {
        for rule in Rule::ORDER.into_iter().chain([last]) {
            // A fixed reference is used when sorting tied siblings for 4b.
            if matches!(last, Rule::Like(_)) && matches!(rule, Rule::Pairing | Rule::Pseudo) {
                continue;
            }
            let key = (left.min(right), left.max(right), rule);
            let cmp = if let Some(&answer) = self.priorities.get(&key) {
                answer
            } else {
                let answer = self.compare_rule(key.0, key.1, rule);
                self.priorities.insert(key, answer);
                answer
            };
            if cmp != Ordering::Equal {
                return if left > right { cmp.reverse() } else { cmp };
            }
            if rule == last {
                break;
            }
        }
        Ordering::Equal
    }

    fn direct(&self, a: usize, b: usize, rule: Rule) -> Ordering {
        let (x, y) = (
            self.aux.get(a).copied().unwrap_or_default(),
            self.aux.get(b).copied().unwrap_or_default(),
        );
        let (a, b) = (&self.nodes[a], &self.nodes[b]);
        match rule {
            Rule::AtomicNumber => a.number.cmp(&b.number),
            Rule::DuplicateDistance => match (a.ring_distance, b.ring_distance) {
                (Some(a), Some(b)) => b.cmp(&a),
                (a, b) => a.is_some().cmp(&b.is_some()),
            },
            Rule::Isotope if a.isotope || b.isotope => a.mass.total_cmp(&b.mass),
            Rule::Isotope => Ordering::Equal,
            Rule::Geometry => x.geometric().cmp(&y.geometric()),
            Rule::StereoClass => x.class().cmp(&y.class()),
            Rule::Pseudo => x.pseudo().cmp(&y.pseudo()),
            Rule::Like(reference) | Rule::Handedness(reference) => {
                (x.hand() == Some(reference)).cmp(&(y.hand() == Some(reference)))
            }
            Rule::Pairing => Ordering::Equal,
        }
    }

    fn children(&mut self, parent: usize) -> Vec<usize> {
        if let Some(edges) = self.tree_edges {
            return self.children.get(&parent).cloned().unwrap_or_else(|| {
                let start = usize::from(self.nodes[parent].parent.is_some());
                edges[parent][start..].to_vec()
            });
        }
        self.children
            .entry(parent)
            .or_insert_with(|| {
                let start = self.nodes.len();
                // Missing positions in a child list have zero atomic number
                // and carry no isotopic or stereochemical information.
                let children = self.graph.children(&self.nodes, parent);
                self.nodes
                    .to_mut()
                    .extend(children.into_iter().filter(|n| n.number != 0.into()));
                (start..self.nodes.len()).collect()
            })
            .clone()
    }

    // P-92.5.2.2. At the first group of equivalent nodes bearing hands,
    // use its majority hand, or both references when their counts match.
    fn references(&mut self, root: usize) -> Vec<bool> {
        let mut groups = vec![vec![root]];
        while !groups.is_empty() {
            let mut next = Vec::new();
            for group in groups {
                let mut counts = [0; 2];
                for &n in &group {
                    if let Some(hand) = self.aux[n].hand() {
                        counts[usize::from(hand)] += 1;
                    }
                }
                if counts != [0; 2] {
                    return match counts[0].cmp(&counts[1]) {
                        Ordering::Greater => vec![false],
                        Ordering::Less => vec![true],
                        Ordering::Equal => vec![true, false],
                    };
                }
                // Collect children of equal parents by their priority class
                // within each parent. This preserves the breadth-first order
                // even when equivalent branches occur in a different order.
                let mut classes: Vec<Vec<usize>> = Vec::new();
                for n in group {
                    let mut children = self.children(n);
                    children.sort_by(|a, b| self.compare_through(*b, *a, Rule::StereoClass));
                    let mut index = 0;
                    let mut previous = None;
                    for child in children {
                        if previous.is_some_and(|other| {
                            !self
                                .compare_through(other, child, Rule::StereoClass)
                                .is_eq()
                        }) {
                            index += 1;
                        }
                        if index == classes.len() {
                            classes.push(Vec::new());
                        }
                        classes[index].push(child);
                        previous = Some(child);
                    }
                }
                next.extend(classes);
            }
            groups = next;
        }
        Vec::new()
    }

    fn pair_lists(&mut self, root: usize) -> Vec<Vec<bool>> {
        let mut lists = Vec::new();
        for reference in self.references(root) {
            let mut result = Vec::new();
            let mut bfs = vec![root];
            let mut cursor = 0;
            while cursor < bfs.len() {
                let node = bfs[cursor];
                if let Some(hand) = self.aux[node].hand() {
                    result.push(hand == reference);
                }
                let mut children = self.children(node);
                children.sort_by(|a, b| self.compare_through(*b, *a, Rule::Like(reference)));
                bfs.extend(children);
                cursor += 1;
            }
            lists.push(result);
        }
        lists.sort_by(|a, b| b.cmp(a));
        lists
    }

    fn compare_rule(&mut self, a: usize, b: usize, rule: Rule) -> Ordering {
        if rule == Rule::Pairing {
            if !self
                .children
                .get(&self.focus)
                .is_some_and(|arms| arms.contains(&a) && arms.contains(&b))
            {
                return Ordering::Equal;
            }
            let left = self.pair_lists(a);
            return left.cmp(&self.pair_lists(b));
        }
        let direct = self.direct(a, b, rule);
        if direct != Ordering::Equal {
            return direct;
        }
        let mut frontier = vec![(a, b)];
        while !frontier.is_empty() {
            let mut tied_groups = Vec::new();
            for (left, right) in frontier {
                let mut ls = self.children(left);
                let mut rs = self.children(right);
                if rule == Rule::AtomicNumber {
                    // Usually the next sphere settles Rule 1a without
                    // inspecting any of the descendants of tied siblings.
                    ls.sort_by(|&x, &y| self.direct(y, x, rule));
                    rs.sort_by(|&x, &y| self.direct(y, x, rule));
                } else {
                    // Branches already distinguished by earlier sequence rules
                    // retain that precedence in every subsequent comparison.
                    ls.sort_by(|&x, &y| self.compare_through(y, x, rule));
                    rs.sort_by(|&x, &y| self.compare_through(y, x, rule));
                }
                for (&x, &y) in ls.iter().zip(&rs) {
                    let cmp = self.direct(x, y, rule);
                    if cmp != Ordering::Equal {
                        return cmp;
                    }
                }
                let cmp = ls.len().cmp(&rs.len());
                if cmp != Ordering::Equal {
                    return cmp;
                }
                if !ls.is_empty() {
                    tied_groups.push((ls, rs));
                }
            }
            frontier = Vec::new();
            for (mut ls, mut rs) in tied_groups {
                if rule == Rule::AtomicNumber {
                    ls.sort_by(|&x, &y| self.compare_through(y, x, rule));
                    rs.sort_by(|&x, &y| self.compare_through(y, x, rule));
                }
                frontier.extend(ls.into_iter().zip(rs));
            }
        }
        Ordering::Equal
    }
}

#[derive(Clone, Copy, Default)]
enum Aux {
    #[default]
    None,
    Tetra(Tetra),
    Double(Double),
    Axial(AxialDescriptor, bool),
}

impl Aux {
    fn hand(self) -> Option<bool> {
        match self {
            Self::Tetra(Tetra::R)
            | Self::Axial(AxialDescriptor::Ra, false)
            | Self::Double(Double::SeqCis) => Some(true),
            Self::Tetra(Tetra::S)
            | Self::Axial(AxialDescriptor::Sa, false)
            | Self::Double(Double::SeqTrans) => Some(false),
            _ => None,
        }
    }

    fn pseudo(self) -> u8 {
        match self {
            Self::Tetra(Tetra::PseudoR) | Self::Axial(AxialDescriptor::Ra, true) => 2,
            Self::Tetra(Tetra::PseudoS) | Self::Axial(AxialDescriptor::Sa, true) => 1,
            _ => 0,
        }
    }

    fn geometric(self) -> u8 {
        match self {
            Self::Double(Double::Z) => 2,
            Self::Double(Double::E) => 1,
            _ => 0,
        }
    }

    fn class(self) -> u8 {
        if self.hand().is_some() {
            2
        } else if self.pseudo() != 0 || self.geometric() != 0 {
            1
        } else {
            0
        }
    }
}

#[derive(Clone, Copy)]
pub(super) struct Priority {
    pub order: Ordering,
    pub reverses: bool,
}

impl From<Ordering> for Priority {
    fn from(order: Ordering) -> Self {
        Self {
            order,
            reverses: false,
        }
    }
}

pub(super) type RankCache = RefCell<BTreeMap<(usize, Ligand, Ligand), Priority>>;

// Each path has its own occurrences of a molecular atom. In particular, a
// stereogenic ring junction can have different auxiliary labels in two paths.
struct Tree {
    nodes: Vec<Node>,
    edges: Vec<Vec<usize>>,
    aux: Vec<Aux>,
}

impl Tree {
    fn expand(graph: &Digraph<'_>, root: usize) -> Self {
        let mut nodes = vec![graph.root(root)];
        let mut edges = vec![vec![]];
        let mut cursor = 0;
        while cursor < nodes.len() {
            for mut child in graph.children(&nodes, cursor) {
                if child.number == 0.into() {
                    continue;
                }
                child.parent = Some(cursor);
                child.depth = nodes[cursor].depth + 1;
                edges[cursor].push(nodes.len());
                edges.push(vec![cursor]);
                nodes.push(child);
            }
            cursor += 1;
        }
        let aux = vec![Aux::None; nodes.len()];
        Self { nodes, edges, aux }
    }

    fn ligand(&self, index: usize) -> Option<Ligand> {
        let n = &self.nodes[index];
        n.carrier.map(Ligand::Atom).or_else(|| {
            (n.number == 1.into() && n.ring_distance.is_none()).then_some(Ligand::Hydrogen)
        })
    }

    fn view<'a, 'g>(&'a self, graph: &'a Digraph<'g>, focus: usize) -> Comparison<'a, 'g> {
        let mut children = HashMap::new();
        // Only the path back to the original root changes direction. All
        // other child lists still use the original breadth-first tree.
        let mut current = Some(focus);
        let mut toward_focus = None;
        while let Some(n) = current {
            children.insert(
                n,
                self.edges[n]
                    .iter()
                    .copied()
                    .filter(|&i| Some(i) != toward_focus)
                    .collect(),
            );
            current = self.nodes[n].parent;
            toward_focus = Some(n);
        }
        Comparison {
            graph,
            aux: &self.aux,
            tree_edges: Some(&self.edges),
            focus,
            nodes: Cow::Borrowed(&self.nodes),
            priorities: HashMap::new(),
            children,
        }
    }

    fn rank(&self, view: &mut Comparison<'_, '_>, focus: usize, a: Ligand, b: Ligand) -> Priority {
        if a == b {
            return Ordering::Equal.into();
        }
        if a == Ligand::LonePair {
            return Ordering::Less.into();
        }
        if b == Ligand::LonePair {
            return Ordering::Greater.into();
        }
        let find = |ligand| {
            self.edges[focus]
                .iter()
                .copied()
                .find(|&i| self.ligand(i) == Some(ligand))
        };
        let (Some(a), Some(b)) = (find(a), find(b)) else {
            return Ordering::Equal.into();
        };
        let first = view.compare_through(a, b, Rule::Pseudo);
        if !first.is_eq() {
            return first.into();
        }
        let order = view.compare_through(a, b, Rule::Handedness(true));
        let reversed = !order.is_eq()
            && view.compare_through(a, b, Rule::Handedness(false)) == order.reverse();
        Priority {
            order,
            reverses: reversed,
        }
    }

    // Locate the complete stereogenic axis in this occurrence of the
    // digraph. A branch ending at a ring-closure duplicate cannot provide
    // the second terminal's substituents.
    fn axial_label(
        &self,
        perception: &Perception<'_>,
        axis: &AxialCandidate,
        near: usize,
    ) -> Option<Aux> {
        let bonds = match &axis.axis {
            AxialAxis::Allene { bonds, .. } => bonds.as_slice(),
            AxialAxis::Biaryl { bond } => std::slice::from_ref(bond),
        };
        let forward = self.nodes[near].atom == Some(axis.roots[0]);
        let mut far = near;
        for n in 0..bonds.len() {
            let id = bonds[if forward { n } else { bonds.len() - 1 - n }];
            far = self.edges[far].iter().copied().find(|&i| {
                let child = &self.nodes[i];
                child.parent == Some(far) && child.atom.is_some() && child.incoming == Some(id)
            })?;
        }
        let mut near_view = self.view(perception.graph, near);
        let mut far_view = self.view(perception.graph, far);
        let (descriptor, pseudo) = perception.axial_by(axis, |root, a, b| {
            if self.nodes[near].atom == Some(root) {
                self.rank(&mut near_view, near, a, b)
            } else {
                self.rank(&mut far_view, far, a, b)
            }
        })?;
        Some(Aux::Axial(descriptor, pseudo))
    }

    fn label(&mut self, perception: &Perception<'_>) {
        let graph = perception.graph;
        let axes = perception.axial_candidates();
        let mut terminal_axes = BTreeMap::<_, Vec<_>>::new();
        for axis in &axes {
            for terminal in axis.roots {
                terminal_axes.entry(terminal).or_default().push(axis);
            }
        }
        // Commit a sphere together; equally distant stereocenters cannot
        // supply each other's descriptors while this sphere is being labeled.
        let mut end = self.nodes.len();
        while end > 1 {
            let depth = self.nodes[end - 1].depth;
            let start = self.nodes[..end].partition_point(|n| n.depth < depth);
            let mut pending = Vec::new();
            for i in start..end {
                let Some(atom) = self.nodes[i].atom else {
                    continue;
                };
                if graph.neighbors(atom).iter().any(|&(_, b)| {
                    let b = &perception.molecule.bonds()[b];
                    b.from == atom && matches!(b.stereo, BondStereo::Up | BondStereo::Down)
                }) {
                    let mut view = self.view(graph, i);
                    if let Some(desc) =
                        perception.tetrahedral_by(atom, |_, a, b| self.rank(&mut view, i, a, b))
                    {
                        pending.push((i, Aux::Tetra(desc)));
                    }
                }
                for &j in &self.edges[i] {
                    if self.nodes[j].parent != Some(i) {
                        continue;
                    }
                    let (Some(far), Some(id)) = (self.nodes[j].atom, self.nodes[j].incoming) else {
                        continue;
                    };
                    let bond = &perception.molecule.bonds()[id];
                    if bond.order != BondOrder::Double
                        || perception.aromaticity.is_bond_aromatic(id)
                    {
                        continue;
                    }
                    let mut near_view = self.view(graph, i);
                    let mut far_view = self.view(graph, j);
                    if let Some(desc) = perception.double_bond_by(id, |root, a, b| {
                        if root == far {
                            self.rank(&mut far_view, j, a, b)
                        } else {
                            self.rank(&mut near_view, i, a, b)
                        }
                    }) {
                        pending.push((i, Aux::Double(desc)));
                    }
                }
            }
            for i in start..end {
                if let Some(candidates) = self.nodes[i].atom.and_then(|id| terminal_axes.get(&id)) {
                    for candidate in candidates {
                        if let Some(aux) = self.axial_label(perception, candidate, i) {
                            pending.push((i, aux));
                        }
                    }
                }
            }
            for (n, aux) in pending {
                self.aux[n] = aux;
            }
            end = start;
        }
    }
}

impl Perception<'_> {
    pub(super) fn compare(&self, root: usize, left: Ligand, right: Ligand) -> Ordering {
        self.priority(root, left, right).order
    }

    // Only stereo reachable along either tied ligand can break this tie.
    // In particular a distant wedge on a different substituent must not force
    // expansion of every simple path of a polycyclic molecule.
    fn has_auxiliary_candidate(&self, root: usize, ligands: [Ligand; 2]) -> bool {
        let mut seen = BTreeSet::from([root]);
        let mut pending: Vec<_> = ligands
            .iter()
            .filter_map(|ligand| match ligand {
                Ligand::Atom(id) => Some(*id),
                _ => None,
            })
            .collect();
        while let Some(atom) = pending.pop() {
            if !seen.insert(atom) {
                continue;
            }
            for &(other, id) in self.graph.neighbors(atom) {
                let bond = &self.molecule.bonds()[id];
                if (bond.from == atom && matches!(bond.stereo, BondStereo::Up | BondStereo::Down))
                    || (bond.order == BondOrder::Double && !self.aromaticity.is_bond_aromatic(id))
                {
                    return true;
                }
                if !seen.contains(&other) {
                    pending.push(other);
                }
            }
        }
        false
    }

    pub(super) fn priority(&self, root: usize, left: Ligand, right: Ligand) -> Priority {
        if left == right {
            return Ordering::Equal.into();
        }
        let key = (root, left, right);
        if let Some(&rank) = self.ranks.borrow().get(&key) {
            return rank;
        }
        let order = self.graph.compare(root, left, right);
        if !order.is_eq() || !self.has_auxiliary_candidate(root, [left, right]) {
            self.ranks.borrow_mut().insert(key, order.into());
            return order.into();
        }
        let mut tree = Tree::expand(self.graph, root);
        tree.label(self);
        let mut view = tree.view(self.graph, 0);
        let ligands: Vec<_> = tree.edges[0]
            .iter()
            .filter_map(|&i| tree.ligand(i))
            .collect();
        let mut cache = self.ranks.borrow_mut();
        for (i, &a) in ligands.iter().enumerate() {
            for &b in &ligands[i + 1..] {
                if a == b {
                    continue;
                }
                let rank = tree.rank(&mut view, 0, a, b);
                cache.insert((root, a, b), rank);
                cache.insert(
                    (root, b, a),
                    Priority {
                        order: rank.order.reverse(),
                        ..rank
                    },
                );
            }
        }
        cache.get(&key).copied().unwrap_or(Ordering::Equal.into())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::valence::compute_valences;
    use crate::{AromaticityInfo, Atom, Bond, BondOrder, PointPt};

    #[test]
    fn ring_closure_at_nearer_ancestor_breaks_constitutional_tie() {
        // CIP Validation Suite VS171, comparing its two carbon ligands
        // (Blue Book P-92.2.2). Identical element lists at every sphere;
        // the bicyclo[2.2.2]octyl closures point to the nearer bridgehead.
        let mut doc = crate::MolBuilder::new();
        let mut carbon = || doc.add_element(6).unwrap();
        let root = carbon();
        let branched = carbon();
        let bridge = carbon();
        let far_bridge = carbon();
        let mut edges = vec![(root, branched), (root, bridge)];
        for _ in 0..3 {
            let [a, b, c, d, e] = std::array::from_fn(|_| carbon());
            edges.extend([(branched, a), (a, b), (b, c), (c, d), (d, e), (e, c)]);
            let [a, b] = std::array::from_fn(|_| carbon());
            edges.extend([(bridge, a), (a, b), (b, far_bridge)]);
        }
        for (a, b) in edges {
            doc.add_bond_with_order(a, b, BondOrder::Single);
        }
        let aromatic = AromaticityInfo::default();
        let doc = doc.build().unwrap();
        let valence = compute_valences(&doc);
        let graph = Digraph::new(
            &doc,
            &aromatic,
            &valence,
            &crate::rings::perceive_rings(&doc),
        );
        let mut ranks = Comparison {
            graph: &graph,
            aux: &[],
            tree_edges: None,
            focus: 0,
            nodes: Cow::Owned(vec![
                graph.root(root),
                graph.start(root, Ligand::Atom(bridge)),
                graph.start(root, Ligand::Atom(branched)),
            ]),
            children: HashMap::new(),
            priorities: HashMap::new(),
        };
        assert_eq!(
            ranks.compare_through(1, 2, Rule::AtomicNumber),
            Ordering::Equal
        );
        assert_eq!(
            ranks.compare_through(1, 2, Rule::DuplicateDistance),
            Ordering::Greater
        );
    }

    #[test]
    fn rule_1a_retains_parent_priority_across_spheres() {
        // Both carbon ligands have O, C, H on the next sphere. The oxygen
        // branch of the left ligand bears F and outranks the oxygen bearing H,
        // even though the lower-ranked carbon on the right bears Br.
        let mut doc = crate::MolBuilder::new();
        let atoms: Vec<_> = [6, 6, 6, 8, 6, 8, 6, 9, 35]
            .into_iter()
            .map(|z| doc.add_element(z).unwrap())
            .collect();
        for (a, b) in [
            (0, 1),
            (0, 2),
            (1, 4),
            (2, 5),
            (1, 3),
            (2, 6),
            (3, 7),
            (6, 8),
        ] {
            doc.add_bond_with_order(atoms[a], atoms[b], BondOrder::Single);
        }
        let aromatic = AromaticityInfo::default();
        let doc = doc.build().unwrap();
        let valence = compute_valences(&doc);
        let graph = Digraph::new(
            &doc,
            &aromatic,
            &valence,
            &crate::rings::perceive_rings(&doc),
        );
        assert_eq!(
            graph.compare(atoms[0], Ligand::Atom(atoms[1]), Ligand::Atom(atoms[2]),),
            Ordering::Greater
        );
    }
    #[test]
    fn sequence_rules_compare_auxiliary_centers_in_sphere_order() {
        // FR-3.2.1.1. Use the same constitution for both ligands so each
        // comparison isolates one sequence rule.
        let mut doc = crate::MolBuilder::new();
        let atoms: [_; 5] = std::array::from_fn(|_| doc.add_element(6).unwrap());
        for (i, j) in [(0, 1), (0, 2), (1, 3), (2, 4)] {
            let bond = Bond::new(atoms[i], atoms[j], BondOrder::Single);
            doc.add_bond(bond);
        }
        let aromatic = AromaticityInfo::default();
        let doc = doc.build().unwrap();
        let valence = compute_valences(&doc);
        let graph = Digraph::new(
            &doc,
            &aromatic,
            &valence,
            &crate::rings::perceive_rings(&doc),
        );
        let mut tree = Tree::expand(&graph, atoms[0]);
        let [a, b, c, d] = [1, 2, 3, 4].map(|i| {
            tree.nodes
                .iter()
                .position(|n| n.atom == Some(atoms[i]))
                .unwrap()
        });
        let r = Aux::Tetra(Tetra::R);
        let s = Aux::Tetra(Tetra::S);
        let pr = Aux::Tetra(Tetra::PseudoR);
        let ps = Aux::Tetra(Tetra::PseudoS);
        for (descs, preceding, decisive) in [
            (
                [r, pr, Aux::None, Aux::None],
                Rule::Geometry,
                Rule::StereoClass,
            ),
            ([s, r, s, s], Rule::StereoClass, Rule::Pairing),
            ([pr, ps, Aux::None, Aux::None], Rule::Pairing, Rule::Pseudo),
            (
                [r, s, Aux::None, Aux::None],
                Rule::Pseudo,
                Rule::Handedness(true),
            ),
        ] {
            for (i, desc) in [a, b, c, d].into_iter().zip(descs) {
                tree.aux[i] = desc;
            }
            let mut view = tree.view(&graph, 0);
            assert_eq!(view.compare_through(a, b, preceding), Ordering::Equal);
            assert_eq!(view.compare_through(a, b, decisive), Ordering::Greater);
        }
    }

    #[test]
    fn pseudoasymmetric_center_between_enantiomorphic_chloroethyl_groups() {
        use crate::BondStereo;
        // FR-3.2.1.2. 2,4-dichloro-3-fluoropentane with S and R side chains.
        for (fluorine, expected) in [
            (BondStereo::Up, Tetra::PseudoS),
            (BondStereo::Down, Tetra::PseudoR),
        ] {
            let mut doc = crate::MolBuilder::new();
            let atoms = [
                (6, -2., 0.),
                (6, -1., 1.),
                (17, -1., 2.),
                (6, 0., 0.),
                (9, 0., -1.),
                (6, 1., 1.),
                (17, 1., 2.),
                (6, 2., 0.),
            ]
            .map(|(z, x, y)| doc.add_atom(Atom::new(z).unwrap().with_position(PointPt::new(x, y))));
            for (i, j) in [(1, 0), (1, 2), (1, 3), (3, 4), (3, 5), (5, 6), (5, 7)] {
                let mut bond = Bond::new(atoms[i], atoms[j], BondOrder::Single);
                bond.stereo = match j {
                    0 | 7 => BondStereo::Down,
                    4 => fluorine,
                    _ => BondStereo::None,
                };
                doc.add_bond(bond);
            }
            let state = doc.build().unwrap().cip_stereo();
            assert_eq!(state.atom_descriptor(atoms[3]), Some(expected));
        }
    }
}
