//! Absolute, relative and enhanced stereochemistry (FR-3.2.1, FR-3.2.2).

mod digraph;
mod geometry;
mod rules;

use std::{borrow::Cow, collections::BTreeMap};

use crate::{AromaticityInfo, AtomValence, Molecule, RingId, RingInfo, StereoGroupKind};
use digraph::Digraph;
use geometry::Perception;

#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, serde::Serialize, serde::Deserialize,
)]
pub struct EnhancedStereoGroup {
    pub kind: StereoGroupKind,
    pub group_number: u16,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TetrahedralDescriptor {
    R,
    S,
    /// Reflection-invariant lowercase CIP descriptor `r`.
    PseudoR,
    /// Reflection-invariant lowercase CIP descriptor `s`.
    PseudoS,
    Unspecified,
    Either,
    Ambiguous,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum DoubleBondDescriptor {
    E,
    Z,
    /// Higher-priority ligands are cis; reflection reverses the assignment.
    SeqCis,
    /// Higher-priority ligands are trans; reflection reverses the assignment.
    SeqTrans,
    Unspecified,
    Either,
    SmallRingConstrained,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TetrahedralStereo {
    pub atom: usize,
    pub descriptor: TetrahedralDescriptor,
    pub group: Option<EnhancedStereoGroup>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DoubleBondStereo {
    pub bond: usize,
    pub descriptor: DoubleBondDescriptor,
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub enum AxialAxis {
    Allene {
        center: usize,
        terminals: [usize; 2],
        bonds: Vec<usize>,
    },
    Biaryl {
        bond: usize,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum AxialDescriptor {
    Ra,
    Sa,
    Unspecified,
    Either,
    Ambiguous,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AxialStereo {
    pub axis: AxialAxis,
    pub descriptor: AxialDescriptor,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum CyclicRelativeDescriptor {
    Cis,
    Trans,
    Unspecified,
    Either,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CyclicRelativeStereo {
    pub ring: RingId,
    pub atoms: [usize; 2],
    pub descriptor: CyclicRelativeDescriptor,
}

#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct StereoInfo {
    pub tetrahedral: BTreeMap<usize, TetrahedralStereo>,
    pub axial: Vec<AxialStereo>,
    pub cyclic_relative: Vec<CyclicRelativeStereo>,
    pub double_bonds: BTreeMap<usize, DoubleBondStereo>,
}

impl StereoInfo {
    pub fn axial_centers(&self) -> &[AxialStereo] {
        &self.axial
    }

    pub fn cyclic_relative(&self) -> &[CyclicRelativeStereo] {
        &self.cyclic_relative
    }

    pub fn biaryl_descriptor(&self, bond: usize) -> Option<AxialDescriptor> {
        self.axial.iter().find_map(|entry| match entry.axis {
            AxialAxis::Biaryl { bond: id } if id == bond => Some(entry.descriptor),
            _ => None,
        })
    }

    pub fn allene_descriptor(&self, center: usize) -> Option<AxialDescriptor> {
        self.axial.iter().find_map(|entry| match entry.axis {
            AxialAxis::Allene { center: id, .. } if id == center => Some(entry.descriptor),
            _ => None,
        })
    }

    /// Expand authored OR and AND groups into their possible configurations
    /// (AC-3.2.2). Each map retains atom identity, including in meso compounds.
    /// ABS, ungrouped centers and unresolved descriptors are carried through.
    pub fn enhanced_stereo_configurations(&self) -> Vec<BTreeMap<usize, TetrahedralDescriptor>> {
        expand_relative_groups(self.tetrahedral.iter().map(|(&id, c)| {
            (
                id,
                c.descriptor,
                c.group.filter(|g| g.kind != StereoGroupKind::Abs),
            )
        }))
    }

    pub fn tetrahedral(&self, atom: usize) -> Option<&TetrahedralStereo> {
        self.tetrahedral.get(&atom)
    }

    pub fn double_bond(&self, bond: usize) -> Option<&DoubleBondStereo> {
        self.double_bonds.get(&bond)
    }

    pub fn atom_descriptor(&self, atom: usize) -> Option<TetrahedralDescriptor> {
        Some(self.tetrahedral(atom)?.descriptor)
    }

    pub fn bond_descriptor(&self, bond: usize) -> Option<DoubleBondDescriptor> {
        Some(self.double_bond(bond)?.descriptor)
    }
}

// Stereo ligand positions describe the covalent graph. A donated pair can
// still occupy the fourth stereochemical position in that projection.
/// Enumerate assignments for centers with optional relative group identities.
pub fn expand_relative_groups<I: Copy + Ord, G: Ord>(
    centers: impl IntoIterator<Item = (I, TetrahedralDescriptor, Option<G>)>,
) -> Vec<BTreeMap<I, TetrahedralDescriptor>> {
    use TetrahedralDescriptor::{PseudoR, PseudoS, R, S};

    let mut authored = BTreeMap::new();
    let mut groups = BTreeMap::<G, Vec<_>>::new();
    for (id, descriptor, relative_group) in centers {
        authored.insert(id, descriptor);
        let inverse = match descriptor {
            R => S,
            S => R,
            PseudoR => PseudoS,
            PseudoS => PseudoR,
            _ => continue,
        };
        if let Some(group) = relative_group {
            groups.entry(group).or_default().push((id, inverse));
        }
    }
    let mut configurations = vec![authored];
    for members in groups.values() {
        for i in 0..configurations.len() {
            let mut inverted = configurations[i].clone();
            inverted.extend(members.iter().copied());
            configurations.push(inverted);
        }
    }
    configurations
}

fn covalent_stereo_valences<'a>(
    molecule: &Molecule,
    valences: &'a [AtomValence],
) -> Cow<'a, [AtomValence]> {
    let mut projected = Cow::Borrowed(valences);
    for bond in molecule
        .bonds()
        .iter()
        .filter(|bond| bond.order.is_dative())
    {
        let atom = &molecule.atoms()[bond.from];
        if atom.explicit_lone_pairs.is_none() {
            let v = valences[bond.from];
            projected.to_mut()[bond.from] = crate::valence::compute_atom_valence(
                atom,
                v.covalent_bond_order_sum,
                v.explicit_hydrogens,
            );
        }
    }
    projected
}

pub fn perceive_stereo(
    molecule: &Molecule,
    rings: &RingInfo,
    aromaticity: &AromaticityInfo,
    atom_valence: &[AtomValence],
) -> StereoInfo {
    let projected = covalent_stereo_valences(molecule, atom_valence);
    let atom_valence = projected.as_ref();
    let graph = Digraph::new(molecule, aromaticity, atom_valence, rings);
    let perception = Perception {
        molecule,
        rings,
        aromaticity,
        atom_valence,
        graph: &graph,
        ranks: Default::default(),
    };

    let rank = |root, a, b| perception.priority(root, a, b);
    let double_bonds = (0..molecule.bond_count())
        .filter_map(|id| {
            let descriptor = perception.double_bond_by(id, rank)?;
            Some((
                id,
                DoubleBondStereo {
                    bond: id,
                    descriptor,
                },
            ))
        })
        .collect();
    let mut groups = vec![None; molecule.atom_count()];
    for group in molecule.stereo_groups() {
        for &index in &group.atoms {
            groups[index] = Some(EnhancedStereoGroup {
                kind: group.kind,
                group_number: group.group_number,
            });
        }
    }
    let tetrahedral = (0..molecule.atom_count())
        .filter_map(|id| {
            let descriptor = perception.tetrahedral_by(id, rank)?;
            Some((
                id,
                TetrahedralStereo {
                    atom: id,
                    descriptor,
                    group: groups[id],
                },
            ))
        })
        .collect();
    StereoInfo {
        axial: perception.axial(),
        cyclic_relative: perception.cyclic_relative(),
        tetrahedral,
        double_bonds,
    }
}

impl Molecule {
    /// Test the drawn configuration of a connected molecule for meso symmetry
    /// (FR-3.2.3). A meso molecule contains chiral units but admits a
    /// structure-preserving permutation onto its mirror image. Unresolved stereo
    /// gives no verdict.
    pub fn is_meso(&self, component: crate::ComponentId, merge_non_covalent: bool) -> Option<bool> {
        let molecule = self;
        let topology = molecule.components_with_options(merge_non_covalent);
        let component = topology.component(component)?;
        let stereo = molecule.cip_stereo();
        use AxialDescriptor::{Ra, Sa};
        use DoubleBondDescriptor::{E, SeqCis, SeqTrans, SmallRingConstrained, Z};
        use TetrahedralDescriptor::{PseudoR, PseudoS, R, S};

        let valences = molecule.valence();
        let aromaticity = molecule.aromaticity();
        // A drawn terminal H and its implicit counterpart occupy the same
        // chemical site. Isotopic and charged hydrogens keep their own nodes.
        let atoms: Vec<_> = component
            .atoms
            .iter()
            .copied()
            .filter(|id| {
                let atom = &molecule.atoms()[*id];
                let v = &valences[*id];
                !(atom.atomic_number() == Some(1)
                    && atom.query.is_empty()
                    && atom.isotope.is_none()
                    && atom.formal_charge == 0
                    && v.covalent_bond_order_sum == 1
                    && v.radical_electrons == 0)
            })
            .collect();
        let mut colors = Vec::with_capacity(atoms.len());
        // Reflection negates chiral labels and preserves topological
        // classes and pseudoasymmetric tetrahedral labels.
        let axial_color = |descriptor| match descriptor {
            None => Some(0_i8),
            Some(Ra) => Some(1),
            Some(Sa) => Some(-1),
            _ => None,
        };
        let stereo_valences = covalent_stereo_valences(molecule, &valences);
        let mut chiral_units = 0;
        for &atom in &atoms {
            let (tetra, pseudo) = match stereo.atom_descriptor(atom) {
                None => (0_i8, 0),
                Some(R) => (1, 0),
                Some(S) => (-1, 0),
                Some(PseudoR) => (0, 1),
                Some(PseudoS) => (0, 2),
                _ => return None,
            };
            let axial = axial_color(stereo.allene_descriptor(atom))?;
            chiral_units += usize::from(tetra != 0 || axial != 0);
            let a = molecule.atom(atom)?;
            let v = stereo_valences.get(atom)?;
            let signature = (
                (&a.kind, a.query),
                a.formal_charge,
                a.isotope,
                v.radical_electrons,
                u16::from(v.implicit_hydrogens) + u16::from(v.explicit_hydrogens),
                v.lone_pairs,
            );
            colors.push((signature, pseudo, tetra, axial));
        }
        let index: BTreeMap<_, _> = atoms.iter().copied().zip(0..).collect();
        let mut edges = vec![BTreeMap::new(); atoms.len()];
        for &id in &component.bonds {
            let bond = molecule.bond(id)?;
            if !bond.order.is_covalent() {
                continue;
            }
            let order = if aromaticity.is_bond_aromatic(id) {
                crate::BondOrder::Aromatic
            } else {
                bond.order
            };
            let (alkene, seq) = match stereo.bond_descriptor(id) {
                None | Some(SmallRingConstrained) => (0, 0_i8),
                Some(E) => (1, 0),
                Some(Z) => (2, 0),
                Some(SeqCis) => (0, 1),
                Some(SeqTrans) => (0, -1),
                _ => return None,
            };
            let axial = axial_color(stereo.biaryl_descriptor(id))?;
            chiral_units += usize::from(seq != 0 || axial != 0);
            let (Some(&a), Some(&b)) = (index.get(&bond.from), index.get(&bond.to)) else {
                continue;
            };
            edges[a].insert(b, (order, alkene, seq, axial));
            edges[b].insert(a, (order, alkene, seq, axial));
        }
        if chiral_units < 2 {
            return Some(false);
        }

        let candidates: Vec<Vec<_>> = colors
            .iter()
            .map(|&(class, pseudo, tetra, axial)| {
                colors
                    .iter()
                    .enumerate()
                    .filter_map(|(i, color)| {
                        (*color == (class, pseudo, -tetra, -axial)).then_some(i)
                    })
                    .collect()
            })
            .collect();
        // Start with the most constrained atoms. At each step preserve both
        // bonds and non-bonds to the already matched part of the molecule.
        let mut order: Vec<_> = (0..atoms.len()).collect();
        order.sort_by_key(|&i| (candidates[i].len(), std::cmp::Reverse(edges[i].len())));
        Some(mirror_match(
            &order,
            &candidates,
            &edges,
            &mut Vec::new(),
            &mut vec![false; atoms.len()],
        ))
    }
}

type StereoEdges = BTreeMap<usize, (crate::BondOrder, u8, i8, i8)>;

fn mirror_match(
    order: &[usize],
    candidates: &[Vec<usize>],
    edges: &[StereoEdges],
    matched: &mut Vec<(usize, usize)>,
    used: &mut [bool],
) -> bool {
    let Some((&atom, rest)) = order.split_first() else {
        return true;
    };
    for &image in &candidates[atom] {
        if used[image]
            || !matched.iter().all(|&(i, j)| {
                let reflected = edges[atom]
                    .get(&i)
                    .map(|&(bond, alkene, seq, axial)| (bond, alkene, -seq, -axial));
                reflected.as_ref() == edges[image].get(&j)
            })
        {
            continue;
        }
        matched.push((atom, image));
        used[image] = true;
        if mirror_match(rest, candidates, edges, matched, used) {
            return true;
        }
        matched.pop();
        used[image] = false;
    }
    false
}

#[cfg(test)]
mod enhanced_tests {
    use super::*;
    use crate::{Atom, Bond, BondOrder, BondStereo, MolBuilder, PointPt, StereoGroup};
    use TetrahedralDescriptor::{R, S};

    // HOOC–CH(OH)–CH(OH)–COOH with both hydroxyls on hashed bonds
    // is (2R,3R) in this zigzag drawing.
    fn tartaric(
        second: BondStereo,
        groups: [(StereoGroupKind, u16); 2],
    ) -> (MolBuilder, [usize; 2]) {
        let mut doc = crate::MolBuilder::new();
        let atoms = [
            (8, -3., 1.),
            (6, -2., 0.),
            (8, -2., -1.),
            (6, -1., 1.),
            (8, -1., 2.),
            (6, 1., -1.),
            (8, 1., -2.),
            (6, 2., 0.),
            (8, 3., -1.),
            (8, 2., 1.),
        ]
        .map(|(z, x, y)| doc.add_atom(Atom::new(z).unwrap().with_position(PointPt::new(x, y))));
        for (a, b) in [
            (0, 1),
            (1, 2),
            (1, 3),
            (3, 4),
            (3, 5),
            (5, 6),
            (5, 7),
            (7, 8),
            (7, 9),
        ] {
            let order = if b == 2 || b == 9 {
                BondOrder::Double
            } else {
                BondOrder::Single
            };
            let mut bond = Bond::new(atoms[a], atoms[b], order);
            bond.stereo = match (a, b) {
                (3, 4) => BondStereo::Down,
                (5, 6) => second,
                _ => BondStereo::None,
            };
            doc.add_bond(bond);
        }
        let centers = [atoms[3], atoms[5]];
        let mut members = BTreeMap::<_, Vec<_>>::new();
        for (id, group) in centers.into_iter().zip(groups) {
            members.entry(group).or_default().push(id);
        }
        for ((kind, number), atoms) in members {
            doc.add_stereo_group(StereoGroup::new(kind, number, atoms));
        }
        (doc, centers)
    }

    #[test]
    fn query_sites_are_excluded_from_tetrahedral_perception() {
        use crate::{AtomKind, BondQuery, GenericAtom};
        let (mut doc, centers) = tartaric(BondStereo::Up, [(StereoGroupKind::Abs, 0); 2]);
        let edge = doc
            .clone()
            .build()
            .unwrap()
            .bond_between(centers[0], centers[1])
            .unwrap()
            .0;
        doc.bond_mut(edge).unwrap().query = BondQuery::SingleOrDouble;
        let stereo = doc.clone().build().unwrap().cip_stereo();
        assert!(
            centers
                .iter()
                .all(|&id| stereo.atom_descriptor(id).is_none())
        );
        doc.bond_mut(edge).unwrap().query = BondQuery::None;
        doc.atom_mut(centers[0]).unwrap().kind = AtomKind::Generic(GenericAtom::Any);
        assert!(
            doc.clone()
                .build()
                .unwrap()
                .cip_stereo()
                .atom_descriptor(centers[0])
                .is_none()
        );
    }

    #[test]
    fn specialized_contacts_preserve_covalent_stereochemistry() {
        for order in [
            BondOrder::Dative,
            BondOrder::Hydrogen,
            BondOrder::Ionic,
            BondOrder::ZeroOrder,
        ] {
            let (mut doc, centers) = tartaric(BondStereo::Up, [(StereoGroupKind::Abs, 0); 2]);
            let reference = doc.clone().build().unwrap().cip_stereo();
            let oxygen = 0;
            let bond = Bond::new(centers[0], oxygen, order);
            doc.add_bond(bond);
            assert_eq!(doc.build().unwrap().cip_stereo(), reference);
        }
    }

    #[test]
    fn tartaric_groups_invert_members_together() {
        // AC-3.2.2. Group kind and number together identify a group.
        use StereoGroupKind::{Abs, And, Or};
        for (groups, expected) in [
            ([(And, 1), (And, 1)], vec![[R, R], [S, S]]),
            ([(And, 1), (And, 2)], vec![[R, R], [S, R], [R, S], [S, S]]),
            ([(Or, 1), (Or, 1)], vec![[R, R], [S, S]]),
            ([(Or, 1), (And, 1)], vec![[R, R], [S, R], [R, S], [S, S]]),
            ([(Abs, 0), (Or, 2)], vec![[R, R], [R, S]]),
        ] {
            let (doc, centers) = tartaric(BondStereo::Down, groups);
            let info = doc.build().unwrap().cip_stereo();
            assert_eq!(
                centers.map(|id| info.atom_descriptor(id)),
                [Some(R), Some(R)]
            );
            let states: Vec<_> = info
                .enhanced_stereo_configurations()
                .iter()
                .map(|m| centers.map(|id| m[&id]))
                .collect();
            assert_eq!(states.len(), expected.len());
            assert!(expected.iter().all(|pair| states.contains(pair)));
        }
    }

    #[test]
    fn meso_tartaric_acid_has_opposite_absolute_descriptors() {
        // FR-3.2.3. Reflecting one hydroxyl of (2R,3R) gives meso-(2R,3S).
        let (doc, centers) = tartaric(BondStereo::Up, [(StereoGroupKind::Abs, 0); 2]);
        let info = doc.build().unwrap().cip_stereo();
        assert_eq!(
            centers.map(|id| info.atom_descriptor(id)),
            [Some(R), Some(S)]
        );
        assert_eq!(info.enhanced_stereo_configurations().len(), 1);
    }
}
