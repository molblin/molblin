//! Rooted ligand digraph for FR-3.2.1.1 (Blue Book P-92.1.4).
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};

use crate::data::elements::element_by_z;
use crate::{AromaticityInfo, AtomValence, BondOrder, Molecule, RingInfo};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) struct Rational {
    num: u64,
    den: u64,
}

impl Rational {
    fn new(num: u64, den: u64) -> Self {
        debug_assert_ne!(den, 0);
        let (mut a, mut b) = (num, den);
        while b != 0 {
            (a, b) = (b, a % b);
        }
        Self {
            num: num / a,
            den: den / a,
        }
    }
}

impl From<u8> for Rational {
    fn from(num: u8) -> Self {
        Self {
            num: num.into(),
            den: 1,
        }
    }
}

impl Ord for Rational {
    fn cmp(&self, other: &Self) -> Ordering {
        (u128::from(self.num) * u128::from(other.den))
            .cmp(&(u128::from(other.num) * u128::from(self.den)))
    }
}

impl PartialOrd for Rational {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(super) enum Ligand {
    Atom(usize),
    Hydrogen,
    LonePair,
}

pub(super) struct Digraph<'a> {
    molecule: &'a Molecule,
    aromaticity: &'a AromaticityInfo,
    valence: &'a [AtomValence],
    neighbors: Vec<Vec<(usize, usize)>>,
    mancude_duplicate: BTreeMap<usize, (usize, Rational)>,
}

impl<'a> Digraph<'a> {
    pub(super) fn new(
        molecule: &'a Molecule,
        aromaticity: &'a AromaticityInfo,
        valence: &'a [AtomValence],
        rings: &RingInfo,
    ) -> Self {
        let mut neighbors = vec![Vec::new(); molecule.atom_count()];
        for (id, b) in molecule
            .bonds()
            .iter()
            .enumerate()
            .filter(|(_, b)| b.order.is_covalent())
        {
            neighbors[b.from].push((b.to, id));
            neighbors[b.to].push((b.from, id));
        }
        let mancude_duplicate = mancude_numbers(molecule, aromaticity, rings, valence, &neighbors);
        Self {
            molecule,
            aromaticity,
            valence,
            neighbors,
            mancude_duplicate,
        }
    }

    pub(super) fn neighbors(&self, id: usize) -> &[(usize, usize)] {
        &self.neighbors[id]
    }

    pub(super) fn root(&self, root: usize) -> Node {
        Node::atom(self.molecule, root, None, None)
    }

    pub(super) fn start(&self, root: usize, ligand: Ligand) -> Node {
        match ligand {
            Ligand::Atom(id) => Node::atom(
                self.molecule,
                id,
                Some(0),
                self.neighbors(root)
                    .iter()
                    .find(|(n, _)| *n == id)
                    .map(|(_, b)| *b),
            ),
            Ligand::Hydrogen => Node::hydrogen(),
            Ligand::LonePair => Node::phantom(),
        }
    }

    pub(super) fn children(&self, nodes: &[Node], parent: usize) -> Vec<Node> {
        let node = &nodes[parent];
        if node.duplicate {
            return vec![Node::phantom(); 3];
        }
        let Some(id) = node.atom else {
            return Vec::new();
        };
        let mut children = Vec::new();
        for &(next, bond_id) in self.neighbors(id) {
            let bond = &self.molecule.bonds()[bond_id];
            let number = Rational::from(self.molecule.atoms()[next].atomic_number().unwrap_or(0));
            if Some(bond_id) != node.incoming {
                let mut ancestor = Some(parent);
                let mut closure = None;
                while let Some(index) = ancestor {
                    if nodes[index].atom == Some(next) {
                        closure = Some(nodes[index].depth);
                        break;
                    }
                    ancestor = nodes[index].parent;
                }
                if closure.is_some() {
                    children.push(Node {
                        carrier: Some(next),
                        incoming: Some(bond_id),
                        ..Node::duplicate(number, closure)
                    });
                } else {
                    let mut real = Node::atom(self.molecule, next, Some(parent), Some(bond_id));
                    real.depth = node.depth + 1;
                    children.push(real);
                }
            }
            // A multiple bond directly at the stereogenic unit (e.g. P=O)
            // represents one ligand. Its duplicate cannot reintroduce that
            // same stereogenic root into the ranking of its own ligands.
            let returns_to_root = node.parent == Some(0) && node.incoming == Some(bond_id);
            let averaged = self
                .mancude_duplicate
                .get(&id)
                .is_some_and(|&(pi_bond, _)| pi_bond == bond_id);
            if !returns_to_root && !averaged && !self.aromaticity.is_bond_aromatic(bond_id) {
                let order = bond.order.integral_order().unwrap_or(1);
                children.extend((1..order).map(|_| Node::duplicate(number, None)));
            }
        }
        if let Some(&(_, number)) = self.mancude_duplicate.get(&id) {
            children.push(Node::duplicate(number, None));
        }
        if let Some(v) = self.valence.get(id) {
            children.extend((0..v.implicit_hydrogens).map(|_| Node::hydrogen()));
            // Lone pairs can occupy the remaining ligand position on a
            // pyramidal P/As/S or on the nitrogen end of an imine/azo bond.
            let atom = &self.molecule.atoms()[id];
            let degree = self.neighbors(id).len() + usize::from(v.implicit_hydrogens);
            if v.lone_pairs > 0
                && matches!(
                    (atom.atomic_number().unwrap_or(0), degree),
                    (7, 2 | 3) | (15 | 16 | 33, 3)
                )
            {
                children.push(Node::phantom());
            }
        }
        children
    }
}

#[derive(Clone)]
pub(super) struct Node {
    pub number: Rational,
    pub mass: f64,
    pub isotope: bool,
    pub ring_distance: Option<usize>,
    pub incoming: Option<usize>,
    pub(super) atom: Option<usize>,
    pub(super) carrier: Option<usize>,
    pub(super) parent: Option<usize>,
    pub(super) depth: usize,
    duplicate: bool,
}

impl Node {
    pub(super) fn atom(
        molecule: &Molecule,
        id: usize,
        parent: Option<usize>,
        incoming: Option<usize>,
    ) -> Self {
        let a = &molecule.atoms()[id];
        let number = a.atomic_number().unwrap_or(0);
        let element = element_by_z(number).ok();
        let mass = match a.isotope {
            Some(n) => element
                .and_then(|e| e.isotope(n))
                .map_or(f64::from(n), |i| i.exact_mass),
            None => element.map_or(f64::from(number), |e| e.standard_atomic_weight),
        };
        Self {
            number: number.into(),
            mass,
            isotope: a.isotope.is_some(),
            ring_distance: None,
            incoming,
            atom: Some(id),
            carrier: Some(id),
            parent,
            depth: usize::from(parent.is_some()),
            duplicate: false,
        }
    }

    pub(super) fn phantom() -> Self {
        Self {
            number: 0.into(),
            mass: 0.,
            isotope: false,
            ring_distance: None,
            incoming: None,
            atom: None,
            carrier: None,
            parent: None,
            depth: 0,
            duplicate: false,
        }
    }

    fn hydrogen() -> Self {
        Self {
            number: 1.into(),
            mass: element_by_z(1).map_or(1., |e| e.standard_atomic_weight),
            ..Self::phantom()
        }
    }

    fn duplicate(number: Rational, ring_distance: Option<usize>) -> Self {
        Self {
            number,
            ring_distance,
            duplicate: true,
            ..Self::phantom()
        }
    }
}

// Which atoms participate in a double bond is fixed by the chosen tautomer.
// Enumerating perfect matchings of these sites preserves pyrrolic hydrogens
// and excludes divalent furan/thiophene donors from the matching.
fn mancude_numbers(
    molecule: &Molecule,
    info: &AromaticityInfo,
    rings: &RingInfo,
    valence: &[AtomValence],
    neighbors: &[Vec<(usize, usize)>],
) -> BTreeMap<usize, (usize, Rational)> {
    // A fully conjugated circuit can span multiple basis rings (VS215/216).
    // Seed each p orbital with its authored Kekulé partner. Restricted valence
    // types keep exocyclic oxides and cumulenes out of these matching graphs.
    let pi_site = |id: usize| {
        let atom = &molecule.atoms()[id];
        let coordination = neighbors[id].len() + usize::from(valence[id].implicit_hydrogens);
        matches!(
            (
                atom.atomic_number().unwrap_or(0),
                atom.formal_charge,
                coordination
            ),
            (6 | 14 | 32, 0, 3) | (7 | 15 | 33, 0, 2) | (7 | 15 | 33, 1, 3) | (8, 1, 2)
        )
    };
    let mut authored = BTreeMap::new();
    for (id, b) in molecule.bonds().iter().enumerate() {
        if info.kekulized_order(id).unwrap_or(b.order) == BondOrder::Double
            && (info.is_bond_aromatic(id)
                || (b.order == BondOrder::Double
                    && rings.is_bond_in_ring(id)
                    && pi_site(b.from)
                    && pi_site(b.to)))
        {
            authored.insert(b.from, (id, b.to));
            authored.insert(b.to, (id, b.from));
        }
    }
    let mut sites: BTreeSet<_> = authored.keys().copied().collect();
    let mut partners = BTreeMap::<_, Vec<_>>::new();
    for (id, b) in molecule.bonds().iter().enumerate() {
        if !(info.is_bond_aromatic(id)
            || (rings.is_bond_in_ring(id)
                && matches!(b.order, BondOrder::Double | BondOrder::Single)))
        {
            continue;
        }
        if sites.contains(&b.from) && sites.contains(&b.to) {
            partners.entry(b.from).or_default().push(b.to);
            partners.entry(b.to).or_default().push(b.from);
        }
    }
    let mut numbers = BTreeMap::new();
    while let Some(first) = sites.pop_first() {
        let mut atoms = vec![first];
        let mut cursor = 0;
        while cursor < atoms.len() {
            for &next in &partners[&atoms[cursor]] {
                if sites.remove(&next) {
                    atoms.push(next);
                }
            }
            cursor += 1;
        }
        let index: BTreeMap<_, _> = atoms
            .iter()
            .copied()
            .enumerate()
            .map(|(i, id)| (id, i))
            .collect();
        let edges: Vec<Vec<_>> = atoms
            .iter()
            .map(|id| partners[id].iter().map(|other| index[other]).collect())
            .collect();
        let z: Vec<_> = atoms
            .iter()
            .map(|id| u64::from(molecule.atoms()[*id].atomic_number().unwrap_or(0)))
            .collect();
        let mut matching = Matchings {
            edges: &edges,
            z: &z,
            partner: vec![None; atoms.len()],
            totals: vec![0; atoms.len()],
            count: 0,
            budget: 250_000,
        };
        // Constant neighbor Z makes enumeration unnecessary in carbocycles.
        let heterogeneous = edges
            .iter()
            .any(|adj| adj.iter().any(|&j| z[j] != z[adj[0]]));
        let exact =
            heterogeneous && atoms.len() <= 128 && matching.enumerate() && matching.count > 0;
        for (i, id) in atoms.into_iter().enumerate() {
            let average = if exact {
                Rational::new(matching.totals[i], matching.count)
            } else {
                // Deterministic local average for unusually large components.
                Rational::new(edges[i].iter().map(|&j| z[j]).sum(), edges[i].len() as u64)
            };
            let (pi_bond, partner) = authored[&id];
            if info.is_bond_aromatic(pi_bond)
                || average
                    != molecule.atoms()[partner]
                        .atomic_number()
                        .unwrap_or(0)
                        .into()
            {
                numbers.insert(id, (pi_bond, average));
            }
        }
    }
    numbers
}

struct Matchings<'a> {
    edges: &'a [Vec<usize>],
    z: &'a [u64],
    partner: Vec<Option<usize>>,
    totals: Vec<u64>,
    count: u64,
    budget: usize,
}

impl Matchings<'_> {
    fn enumerate(&mut self) -> bool {
        if self.budget == 0 {
            return false;
        }
        self.budget -= 1;
        let Some(i) = self.partner.iter().position(Option::is_none) else {
            self.count += 1;
            for (sum, partner) in self.totals.iter_mut().zip(&self.partner) {
                if let Some(j) = partner {
                    *sum += self.z[*j];
                }
            }
            return true;
        };
        for &j in &self.edges[i] {
            if self.partner[j].is_none() {
                self.partner[i] = Some(j);
                self.partner[j] = Some(i);
                if !self.enumerate() {
                    return false;
                }
                self.partner[i] = None;
                self.partner[j] = None;
            }
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quinoline_duplicates_average_three_kekule_matchings() {
        // FR-3.2.1.1. Fusion edge 4--9 divides a ten-member perimeter
        // into two hexagons. Position 0 bears pyridinic nitrogen.
        let mut doc = crate::MolBuilder::new();
        let atoms: Vec<_> = (0..10)
            .map(|i| doc.add_element(if i == 0 { 7 } else { 6 }).unwrap())
            .collect();
        let mut info = AromaticityInfo::default();
        for (a, b) in (0..10).map(|i| (i, (i + 1) % 10)).chain([(4, 9)]) {
            let id = doc.add_bond_with_order(atoms[a], atoms[b], BondOrder::Aromatic);
            info.aromatic_bonds.insert(id);
            info.kekulized_orders.insert(
                id,
                if a % 2 == 0 && b == a + 1 {
                    BondOrder::Double
                } else {
                    BondOrder::Single
                },
            );
        }
        let doc = doc.build().unwrap();
        let rings = doc.rings();
        let valence = crate::valence::compute_valences(&doc);
        let numbers = Digraph::new(&doc, &info, &valence, &rings).mancude_duplicate;
        assert_eq!(numbers[&atoms[1]].1, Rational::new(20, 3));
        assert_eq!(numbers[&atoms[9]].1, Rational::new(19, 3));
        assert_eq!(numbers[&atoms[0]].1, 6.into());
    }

    #[test]
    fn fraction_comparison_is_exact_even_at_large_denominators() {
        assert_eq!(Rational::new(26, 4), Rational::new(13, 2));
        assert!(Rational::new(u64::MAX - 1, u64::MAX) > Rational::new(u64::MAX - 2, u64::MAX - 1));
    }
}
