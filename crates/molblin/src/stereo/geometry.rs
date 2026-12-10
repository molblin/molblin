//! Interpret Cartesian molecule coordinates, with solid wedges pointing toward the observer.

use std::cmp::Ordering;

use super::digraph::{Digraph, Ligand};
use super::{DoubleBondDescriptor as Double, TetrahedralDescriptor as Tetra};
use crate::{AromaticityInfo, AtomValence, BondOrder, BondStereo, Molecule, RingInfo, Vec2Pt};

use super::rules::{Priority, RankCache};

pub(super) struct Perception<'a> {
    pub molecule: &'a Molecule,
    pub rings: &'a RingInfo,
    pub aromaticity: &'a AromaticityInfo,
    pub atom_valence: &'a [AtomValence],
    pub graph: &'a Digraph<'a>,
    pub ranks: RankCache,
}

#[derive(Clone, Copy)]
struct Arm {
    ligand: Ligand,
    bond: Option<usize>,
}

impl Arm {
    fn virtual_ligand(ligand: Ligand) -> Self {
        Self { ligand, bond: None }
    }
}

impl Perception<'_> {
    fn has_unresolved_site(&self, id: usize) -> bool {
        self.molecule.atoms()[id].atomic_number().is_none()
            || self
                .graph
                .neighbors(id)
                .iter()
                .any(|(_, bond)| self.molecule.bonds()[*bond].query != crate::BondQuery::None)
    }

    fn arms(&self, root: usize, exclude: Option<usize>) -> Vec<Arm> {
        self.graph
            .neighbors(root)
            .iter()
            .filter(|(_, bond)| Some(*bond) != exclude)
            .map(|&(atom, bond)| Arm {
                ligand: Ligand::Atom(atom),
                bond: Some(bond),
            })
            .collect()
    }

    fn direction(&self, root: usize, arm: &Arm) -> Option<Vec2Pt> {
        let Ligand::Atom(neighbor) = arm.ligand else {
            return None;
        };
        (self.molecule.atom(neighbor)?.position? - self.molecule.atom(root)?.position?).normalize()
    }

    fn arms_have_coordinates(&self, root: usize, arms: &[Arm]) -> bool {
        self.molecule.atoms()[root].position.is_some()
            && arms.iter().all(|arm| match arm.ligand {
                Ligand::Atom(index) => self.molecule.atoms()[index].position.is_some(),
                _ => true,
            })
    }

    fn stereo_at(&self, root: usize, arm: &Arm) -> BondStereo {
        arm.bond
            .and_then(|id| self.molecule.bond(id))
            .filter(|b| b.from == root)
            .map_or(BondStereo::None, |b| b.stereo)
    }

    fn bridgehead(&self, root: usize) -> bool {
        // A bridgehead terminates a path of at least two shared ring bonds.
        // An interior atom on that path, or a singly fused ring junction,
        // does not constrain the nitrogen in the same way.
        let cycles = self.rings.atom_rings(root);
        cycles.iter().enumerate().any(|(i, a)| {
            let a = &self.rings.rings[a.as_usize()];
            cycles[i + 1..].iter().any(|b| {
                let b = &self.rings.rings[b.as_usize()];
                let shared = a.bonds.iter().filter(|id| b.bonds.contains(id));
                shared.clone().take(2).count() == 2
                    && shared
                        .filter(|id| {
                            let bond = &self.molecule.bonds()[**id];
                            bond.from == root || bond.to == root
                        })
                        .count()
                        == 1
            })
        })
    }

    fn restricted_amine(&self, root: usize) -> bool {
        // A bridged cage can lock the pyramidal nitrogen even when its
        // neighbor is conjugated (e.g. Tröger's base, validation case VS132).
        if self.bridgehead(root) {
            return true;
        }
        self.rings.smallest_ring_size_for_atom(root) == Some(3)
            && self.graph.neighbors(root).iter().all(|&(neighbor, _)| {
                !self.aromaticity.is_atom_aromatic(neighbor)
                    && self
                        .graph
                        .neighbors(neighbor)
                        .iter()
                        .all(|&(_, bond)| self.molecule.bonds()[bond].order == BondOrder::Single)
            })
    }

    pub(super) fn tetrahedral_by(
        &self,
        root: usize,
        mut rank: impl FnMut(usize, Ligand, Ligand) -> Priority,
    ) -> Option<Tetra> {
        let atom = self.molecule.atom(root)?;
        let valence = self.atom_valence.get(root)?;
        let hydrogen = usize::from(valence.implicit_hydrogens);
        let neighbors = self.graph.neighbors(root);
        if self.has_unresolved_site(root)
            || neighbors.len() < 3
            || neighbors.len() > 4
            || hydrogen > 1
            || self.aromaticity.is_atom_aromatic(root)
            || valence.radical_electrons != 0
        {
            return None;
        }
        let all_single = neighbors
            .iter()
            .all(|&(_, b)| self.molecule.bonds()[b].order == BondOrder::Single);
        let ligands = neighbors.len() + hydrogen;
        let eligible = match (atom.atomic_number()?, ligands) {
            (6 | 14, 4) => all_single,
            (7 | 15 | 33, 4) if atom.formal_charge == 1 => all_single,
            (15 | 33 | 16, 4) => !valence.valence_overflow,
            (7, 3) => all_single && atom.formal_charge == 0 && self.restricted_amine(root),
            (15 | 33, 3) => all_single && atom.formal_charge == 0,
            (16, 3) => {
                valence.covalent_bond_order_sum == 4 || (all_single && atom.formal_charge == 1)
            }
            _ => false,
        };
        if !eligible {
            return None;
        }
        let mut arms = self.arms(root, None);
        if hydrogen == 1 {
            arms.push(Arm::virtual_ligand(Ligand::Hydrogen));
        } else if arms.len() == 3 {
            arms.push(Arm::virtual_ligand(Ligand::LonePair));
        }
        // Count inversions of the priority order under reflection. Two
        // independent enantiomorphic pairs restore the original parity.
        let mut pseudo = false;
        for (i, a) in arms.iter().enumerate() {
            for b in &arms[i + 1..] {
                let p = rank(root, a.ligand, b.ligand);
                if p.order.is_eq() {
                    return None;
                }
                pseudo ^= p.reverses;
            }
        }
        arms.sort_by(|a, b| rank(root, b.ligand, a.ligand).order);
        let arms: [Arm; 4] = arms.try_into().ok()?;
        let stereo = arms.map(|arm| self.stereo_at(root, &arm));
        if stereo.contains(&BondStereo::Either) {
            return Some(Tetra::Either);
        }
        let heights = stereo.map(|s| match s {
            BondStereo::Up => 1.,
            BondStereo::Down => -1.,
            _ => 0.,
        });
        if heights == [0.; 4] {
            return Some(Tetra::Unspecified);
        }
        if !self.arms_have_coordinates(root, &arms) {
            return Some(Tetra::Unspecified);
        }
        let mut directions = [None; 4];
        for (i, arm) in arms.iter().enumerate() {
            if arm.bond.is_some() {
                let Some(direction) = self.direction(root, arm) else {
                    return Some(Tetra::Ambiguous);
                };
                directions[i] = Some(direction);
            }
        }
        Some(match (tetrahedral_parity(directions, heights), pseudo) {
            (Tetra::R, true) => Tetra::PseudoR,
            (Tetra::S, true) => Tetra::PseudoS,
            (descriptor, _) => descriptor,
        })
    }

    fn double_arms(&self, root: usize, axis: usize) -> Option<[Arm; 2]> {
        let atom = self.molecule.atom(root)?;
        let valence = self.atom_valence.get(root)?;
        if self.has_unresolved_site(root)
            || !matches!(atom.atomic_number(), Some(6 | 7))
            || valence.radical_electrons != 0
            || valence.valence_overflow
        {
            return None;
        }
        let mut arms = self.arms(root, Some(axis));
        if arms.is_empty()
            || arms.len() > 2
            || arms
                .iter()
                .filter_map(|a| a.bond)
                .any(|id| self.molecule.bonds()[id].order != BondOrder::Single)
        {
            return None;
        }
        if valence.implicit_hydrogens == 1 {
            arms.push(Arm::virtual_ligand(Ligand::Hydrogen));
        } else if arms.len() == 1 && atom.atomic_number() == Some(7) && valence.lone_pairs == 1 {
            arms.push(Arm::virtual_ligand(Ligand::LonePair));
        }
        arms.try_into().ok()
    }

    fn preferred_arm(
        &self,
        root: usize,
        axis: usize,
        rank: &mut impl FnMut(usize, Ligand, Ligand) -> Priority,
    ) -> Option<([Arm; 2], bool)> {
        let mut arms = self.double_arms(root, axis)?;
        let priority = rank(root, arms[0].ligand, arms[1].ligand);
        match priority.order {
            Ordering::Greater => (),
            Ordering::Less => arms.swap(0, 1),
            Ordering::Equal => return None,
        }
        Some((arms, priority.reverses))
    }

    fn preferred_side(&self, root: usize, arms: &[Arm; 2], axis: Vec2Pt) -> Option<bool> {
        let mut preferred = None;
        for (i, arm) in arms.iter().enumerate().filter(|(_, a)| a.bond.is_some()) {
            let cross = axis.cross(self.direction(root, arm)?);
            if cross.abs() <= 2_f64.to_radians().sin() {
                return None;
            }
            // The virtual substituent lies across the axis from the explicit
            // one. Two explicit substituents must imply the same assignment.
            let side = (cross > 0.) == (i == 0);
            if preferred.is_some_and(|old| old != side) {
                return None;
            }
            preferred = Some(side);
        }
        preferred
    }

    pub(super) fn double_bond_by(
        &self,
        id: usize,
        mut rank: impl FnMut(usize, Ligand, Ligand) -> Priority,
    ) -> Option<Double> {
        let bond = self.molecule.bond(id)?;
        if bond.order != BondOrder::Double || self.aromaticity.is_bond_aromatic(id) {
            return None;
        }
        let (left, pseudo_left) = self.preferred_arm(bond.from, id, &mut rank)?;
        let (right, pseudo_right) = self.preferred_arm(bond.to, id, &mut rank)?;
        if self
            .rings
            .smallest_ring_size_for_bond(id)
            .is_some_and(|n| n <= 7)
        {
            return Some(Double::SmallRingConstrained);
        }
        if bond.stereo == BondStereo::CrossedDouble
            || left
                .iter()
                .chain(&right)
                .filter_map(|arm| arm.bond)
                .any(|id| self.molecule.bonds()[id].stereo == BondStereo::Either)
        {
            return Some(Double::Either);
        }
        let (Some(to), Some(from)) = (
            self.molecule.atom(bond.to)?.position,
            self.molecule.atom(bond.from)?.position,
        ) else {
            return Some(Double::Unspecified);
        };
        let delta = to - from;
        if delta.length() < 1e-10 {
            return Some(Double::Unspecified);
        }
        let sides = delta.normalize().and_then(|axis| {
            self.preferred_side(bond.from, &left, axis)
                .zip(self.preferred_side(bond.to, &right, axis))
        });
        Some(match sides {
            Some((a, b)) if pseudo_left != pseudo_right => {
                if a == b {
                    Double::SeqCis
                } else {
                    Double::SeqTrans
                }
            }
            Some((a, b)) if a == b => Double::Z,
            Some(_) => Double::E,
            None => Double::Unspecified,
        })
    }
}

fn tetrahedral_parity(directions: [Option<Vec2Pt>; 4], heights: [f64; 4]) -> Tetra {
    let mut cyclic = Vec::with_capacity(4);
    for (i, point) in directions.iter().enumerate() {
        if let Some(p) = point {
            cyclic.push((p.angle(), i));
        }
    }
    cyclic.sort_by(|a, b| a.0.total_cmp(&b.0));
    let marked = heights.iter().filter(|&&z| z != 0.).count();
    if marked > 2 {
        return Tetra::Ambiguous;
    }
    for i in 0..cyclic.len() {
        let (a, ia) = cyclic[i];
        let (b, ib) = cyclic[(i + 1) % cyclic.len()];
        if (b - a).rem_euclid(std::f64::consts::TAU) < 1e-9
            || (heights[ia] != 0. && heights[ia] == heights[ib])
        {
            return Tetra::Ambiguous;
        }
    }
    if cyclic.len() == 4 && marked == 2 {
        for i in 0..2 {
            let a = heights[cyclic[i].1];
            let b = heights[cyclic[i + 2].1];
            if a * b < 0. {
                return Tetra::Ambiguous;
            }
        }
    }
    if let Some(implicit) = directions.iter().position(Option::is_none) {
        // At three-coordinate centers, each wedge specifies which side of
        // the plane of the two remaining bonds contains the wedged ligand.
        // This also works for bridgeheads with all three arms in a semicircle.
        let mut sign = None;
        for (i, &z) in heights.iter().enumerate().filter(|(_, z)| **z != 0.) {
            let mut single = [0.; 4];
            single[i] = z;
            let mut volume = oriented_volume(directions, single);
            if volume.abs() < 1e-9 {
                // T-shaped drawing: the two opposing in-plane bonds leave
                // the virtual substituent behind the marked ligand.
                single[implicit] = -z;
                volume = oriented_volume(directions, single);
            }
            if volume.abs() < 1e-9 || sign.is_some_and(|s| s != volume.is_sign_positive()) {
                return Tetra::Ambiguous;
            }
            sign = Some(volume.is_sign_positive());
        }
        return if sign == Some(true) {
            Tetra::S
        } else {
            Tetra::R
        };
    }
    let volume = oriented_volume(directions, heights);
    if volume.abs() <= 1e-9 {
        Tetra::Ambiguous
    } else if volume < 0. {
        Tetra::R
    } else {
        Tetra::S
    }
}

fn oriented_volume(directions: [Option<Vec2Pt>; 4], heights: [f64; 4]) -> f64 {
    let [a, b, c, d] = directions.map(Option::unwrap_or_default);
    let [a, b, c] = [a - d, b - d, c - d];
    let [za, zb, zc, zd] = heights;
    // Negative oriented volume means clockwise 1-2-3 with priority 4 away.
    (za - zd) * b.cross(c) + (zb - zd) * c.cross(a) + (zc - zd) * a.cross(b)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bridgehead_parity_uses_the_plane_of_the_two_unmarked_ligands() {
        // FR-3.2.1.2. The wedge projects between the two plain bonds.
        // Priority 4 is an implicit H or a restricted-inversion lone pair.
        let arms = [
            Some(Vec2Pt::from_angle(0.2)),
            Some(Vec2Pt::from_angle(0.7)),
            Some(Vec2Pt::from_angle(1.2)),
            None,
        ];
        assert_eq!(tetrahedral_parity(arms, [0., 1., 0., 0.]), Tetra::R);
        assert_eq!(tetrahedral_parity(arms, [0., -1., 0., 0.]), Tetra::S);
        let mirrored = arms.map(|v| v.map(|v| Vec2Pt::new(-v.x, v.y)));
        assert_eq!(tetrahedral_parity(mirrored, [0., 1., 0., 0.]), Tetra::S);
    }

    #[test]
    fn adjacent_and_opposing_marks_must_give_consistent_parity() {
        // FR-1.2.5. Sorted by priority, in counterclockwise drawing order.
        let arms = [Vec2Pt::X, Vec2Pt::Y, -Vec2Pt::X, -Vec2Pt::Y].map(Some);
        let one_wedge = tetrahedral_parity(arms, [1., 0., 0., 0.]);
        assert_eq!(one_wedge, Tetra::S);
        assert_eq!(tetrahedral_parity(arms, [1., 0., 1., 0.]), one_wedge);
        assert_eq!(tetrahedral_parity(arms, [1., -1., 0., 0.]), one_wedge);
        for marks in [[1., 1., 0., 0.], [-1., 0., 1., 0.], [1., -1., 1., 0.]] {
            assert_eq!(tetrahedral_parity(arms, marks), Tetra::Ambiguous);
        }
    }
}

use super::{
    AxialAxis, AxialDescriptor, AxialStereo, CyclicRelativeDescriptor, CyclicRelativeStereo,
};

fn wedge_height(mark: BondStereo) -> i8 {
    match mark {
        BondStereo::Up => 1,
        BondStereo::Down => -1,
        _ => 0,
    }
}

pub(super) struct AxialCandidate {
    pub(super) axis: AxialAxis,
    pub(super) roots: [usize; 2],
    arms: [[Arm; 2]; 2],
}

fn ordered_pair(mut arms: [Arm; 2], order: Ordering) -> Option<[Arm; 2]> {
    match order {
        Ordering::Greater => (),
        Ordering::Less => arms.swap(0, 1),
        Ordering::Equal => return None,
    }
    Some(arms)
}

impl Perception<'_> {
    pub(super) fn axial(&self) -> Vec<AxialStereo> {
        let mut axes: Vec<_> = self
            .axial_candidates()
            .into_iter()
            .filter_map(|candidate| {
                let (descriptor, pseudo) =
                    self.axial_by(&candidate, |root, a, b| self.priority(root, a, b))?;
                // The public descriptor set has no m/p labels for resolved pseudoaxes.
                if pseudo && matches!(descriptor, AxialDescriptor::Ra | AxialDescriptor::Sa) {
                    return None;
                }
                Some(AxialStereo {
                    axis: candidate.axis,
                    descriptor,
                })
            })
            .collect();
        axes.sort_by(|a, b| a.axis.cmp(&b.axis));
        axes
    }

    pub(super) fn axial_candidates(&self) -> Vec<AxialCandidate> {
        (0..self.molecule.atom_count())
            .filter_map(|atom| self.cumulene_from(atom))
            .chain((0..self.molecule.bond_count()).filter_map(|id| self.biaryl(id)))
            .collect()
    }

    pub(super) fn axial_by(
        &self,
        candidate: &AxialCandidate,
        mut rank: impl FnMut(usize, Ligand, Ligand) -> Priority,
    ) -> Option<(AxialDescriptor, bool)> {
        let priorities = [0, 1].map(|i| {
            let [a, b] = candidate.arms[i];
            rank(candidate.roots[i], a.ligand, b.ligand)
        });
        let arms = [
            ordered_pair(candidate.arms[0], priorities[0].order)?,
            ordered_pair(candidate.arms[1], priorities[1].order)?,
        ];
        Some((
            self.axial_parity(candidate.roots, arms),
            priorities[0].reverses ^ priorities[1].reverses,
        ))
    }

    fn cumulene_from(&self, start: usize) -> Option<AxialCandidate> {
        let doubles = |id| {
            self.graph
                .neighbors(id)
                .iter()
                .copied()
                .filter(|&(neighbor, bond)| {
                    self.molecule.bonds()[bond].order == BondOrder::Double
                        && self.molecule.atoms()[neighbor].atomic_number() == Some(6)
                        && !self.aromaticity.is_bond_aromatic(bond)
                })
        };
        if self.molecule.atoms()[start].atomic_number() != Some(6) {
            return None;
        }
        let mut first = doubles(start);
        let (mut end, mut incoming) = first.next()?;
        if first.next().is_some() {
            return None;
        }
        let mut atoms = vec![start, end];
        let mut bonds = vec![incoming];
        // A path entered from a degree-one end cannot revisit a degree-two interior.
        while self.graph.neighbors(end).len() == 2
            && self.molecule.atoms()[end].formal_charge == 0
            && self.atom_valence[end].implicit_hydrogens == 0
        {
            let Some(step) = doubles(end).find(|&(_, id)| id != incoming) else {
                break;
            };
            (end, incoming) = step;
            atoms.push(end);
            bonds.push(incoming);
        }
        if start >= end
            || !bonds.len().is_multiple_of(2)
            || atoms.iter().any(|&id| self.has_unresolved_site(id))
        {
            return None;
        }
        let left = self.double_arms(start, bonds[0])?;
        let right = self.double_arms(end, incoming)?;
        let terminals = [start, end];
        Some(AxialCandidate {
            arms: [left, right],
            roots: terminals,
            axis: AxialAxis::Allene {
                center: atoms[bonds.len() / 2],
                terminals,
                bonds,
            },
        })
    }

    fn biaryl_arms(&self, root: usize, axis: usize) -> Option<[Arm; 2]> {
        let arms: [Arm; 2] = self.arms(root, Some(axis)).try_into().ok()?;
        let planar_ring = self.rings.atom_rings(root).iter().any(|rid| {
            let ring = &self.rings.rings[rid.as_usize()];
            ring.atoms.len() >= 5
                && arms
                    .iter()
                    .all(|arm| arm.bond.is_some_and(|b| ring.bonds.contains(&b)))
                && ring.atoms.iter().all(|&atom| {
                    self.aromaticity.is_atom_aromatic(atom)
                        || self.graph.neighbors(atom).iter().any(|&(_, id)| {
                            self.molecule.bonds()[id].order == BondOrder::Double
                                && ring.bonds.contains(&id)
                        })
                })
        });
        planar_ring.then_some(arms)
    }

    fn biaryl(&self, id: usize) -> Option<AxialCandidate> {
        let bond = self.molecule.bond(id)?;
        if bond.order != BondOrder::Single || self.rings.is_bond_in_ring(id) {
            return None;
        }
        let roots = [bond.from, bond.to];
        if !roots
            .iter()
            .all(|&root| !self.has_unresolved_site(root) && self.rings.is_atom_in_ring(root))
        {
            return None;
        }
        let left = self.biaryl_arms(roots[0], id)?;
        let right = self.biaryl_arms(roots[1], id)?;
        let marked = |root, arms: &[Arm; 2]| {
            arms.iter().any(|arm| {
                matches!(
                    self.stereo_at(root, arm),
                    BondStereo::Up | BondStereo::Down | BondStereo::Either
                )
            })
        };
        if !marked(roots[0], &left) && !marked(roots[1], &right) {
            return None;
        }
        Some(AxialCandidate {
            axis: AxialAxis::Biaryl { bond: id },
            roots,
            arms: [left, right],
        })
    }

    fn axial_parity(&self, roots: [usize; 2], pairs: [[Arm; 2]; 2]) -> AxialDescriptor {
        use AxialDescriptor::*;
        let marks = [0, 1].map(|i| pairs[i].map(|arm| self.stereo_at(roots[i], &arm)));
        if marks.iter().flatten().any(|&m| m == BondStereo::Either) {
            return Either;
        }
        let heights = marks.map(|end| end.map(wedge_height));
        if heights == [[0; 2]; 2] {
            return Unspecified;
        }
        if !(0..2).all(|end| self.arms_have_coordinates(roots[end], &pairs[end])) {
            return Unspecified;
        }
        if heights.iter().any(|&[hi, lo]| hi != 0 && hi == lo) {
            return Ambiguous;
        }
        let [Some(start), Some(end)] = roots.map(|id| self.molecule.atoms()[id].position) else {
            return Unspecified;
        };
        let Some(axis) = (end - start).normalize() else {
            return Ambiguous;
        };
        // View down the axis. Screen right is toward the observer of the original
        // drawing (+z), screen up is perpendicular to the axis in the drawing.
        // For each end project the vector from low to high priority onto screen up.
        let offset = |end: usize| {
            let mut displacement = 0.;
            for (i, arm) in pairs[end].iter().enumerate() {
                if arm.bond.is_some() {
                    let y = axis.cross(self.direction(roots[end], arm)?);
                    displacement += if i == 0 { y } else { -y };
                }
            }
            Some(displacement)
        };
        let (Some(near), Some(far)) = (offset(0), offset(1)) else {
            return Ambiguous;
        };
        // Independent wedge marks must give compatible signs of the elongated
        // tetrahedron's volume. Positive terms give clockwise near-high, near-low,
        // far-high (R_a) under IUPAC P-92.1.2.1.2.
        let terms = [
            f64::from(heights[0][0] - heights[0][1]) * far,
            -f64::from(heights[1][0] - heights[1][1]) * near,
        ];
        match (
            terms.iter().any(|&v| v > 1e-9),
            terms.iter().any(|&v| v < -1e-9),
        ) {
            (true, false) => Ra,
            (false, true) => Sa,
            _ => Ambiguous,
        }
    }

    pub(super) fn cyclic_relative(&self) -> Vec<CyclicRelativeStereo> {
        let mut result: Vec<_> = self
            .rings
            .rings
            .iter()
            .filter_map(|ring| self.disubstituted_ring(ring))
            .collect();
        result.sort_by_key(|s| (s.ring, s.atoms));
        result
    }

    fn saturated_ring_atom(&self, atom: usize) -> bool {
        let valence = &self.atom_valence[atom];
        let neighbors = self.graph.neighbors(atom);
        let coordination = neighbors.len() + usize::from(valence.implicit_hydrogens);
        !self.has_unresolved_site(atom)
            && !self.aromaticity.is_atom_aromatic(atom)
            && !valence.valence_overflow
            && coordination + usize::from(valence.lone_pairs) == 4
            && neighbors
                .iter()
                .all(|&(_, id)| self.molecule.bonds()[id].order == BondOrder::Single)
    }

    fn disubstituted_ring(&self, ring: &crate::Ring) -> Option<CyclicRelativeStereo> {
        if !(3..=8).contains(&ring.atoms.len())
            || !ring
                .atoms
                .iter()
                .all(|&atom| self.saturated_ring_atom(atom))
        {
            return None;
        }
        let mut sides = Vec::new();
        for &atom in &ring.atoms {
            let mut exocyclic = Vec::new();
            let mut substituted = false;
            for &(id, bond) in self.graph.neighbors(atom) {
                if !ring.atoms.contains(&id) {
                    let neighbor = &self.molecule.atoms()[id];
                    substituted |= neighbor.atomic_number().is_some_and(|z| z > 1)
                        || neighbor.isotope.is_some();
                    exocyclic.push(Arm {
                        ligand: Ligand::Atom(id),
                        bond: Some(bond),
                    });
                }
            }
            if !substituted {
                continue;
            }
            if sides.len() == 2 {
                return None;
            }
            if self.atom_valence[atom].implicit_hydrogens == 1 {
                exocyclic.push(Arm::virtual_ligand(Ligand::Hydrogen));
            }
            let height = |arm| wedge_height(self.stereo_at(atom, &arm));
            let z = match *exocyclic.as_slice() {
                [single] => height(single),
                [a, b] => {
                    let [hi, lo] = ordered_pair([a, b], self.compare(atom, a.ligand, b.ligand))?;
                    (height(hi) - height(lo)).signum()
                }
                _ => return None,
            };
            let either = self.graph.neighbors(atom).iter().any(|&(_, id)| {
                let bond = &self.molecule.bonds()[id];
                bond.from == atom && bond.stereo == BondStereo::Either
            });
            sides.push((atom, z, either));
        }
        let [(a, az, ae), (b, bz, be)] = sides[..] else {
            return None;
        };
        let descriptor = if ae || be {
            CyclicRelativeDescriptor::Either
        } else if az == 0 || bz == 0 {
            CyclicRelativeDescriptor::Unspecified
        } else if az == bz {
            CyclicRelativeDescriptor::Cis
        } else {
            CyclicRelativeDescriptor::Trans
        };
        Some(CyclicRelativeStereo {
            ring: ring.id,
            atoms: [a.min(b), a.max(b)],
            descriptor,
        })
    }
}

#[cfg(test)]
mod axial_and_ring_tests {
    use super::*;
    use crate::{Atom, Bond, MolBuilder, PointPt};

    fn atom(doc: &mut MolBuilder, z: u8, x: f64, y: f64) -> usize {
        doc.add_atom(Atom::new(z).unwrap().with_position(PointPt::new(x, y)))
    }

    fn bond(
        doc: &mut MolBuilder,
        from: usize,
        to: usize,
        order: BondOrder,
        mark: BondStereo,
    ) -> usize {
        let mut bond = Bond::new(from, to, order);
        bond.stereo = mark;
        doc.add_bond(bond)
    }

    fn set_query_order(doc: &mut MolBuilder, id: usize) {
        doc.bond_mut(id).unwrap().query = crate::BondQuery::SingleOrDouble;
    }

    #[test]
    fn coordinate_free_and_partial_chiral_centers_remain_unspecified() {
        use super::Tetra;
        // AC-3.2.1. The isotope priorities T > D > implicit H resolve this
        // center even though three ligands have atomic number one.
        let mut builder = MolBuilder::new();
        let center = atom(&mut builder, 6, 0., 0.);
        let fluorine = atom(&mut builder, 9, 0., 1.);
        let deuterium = atom(&mut builder, 1, -1., -1.);
        let tritium = atom(&mut builder, 1, 1., -1.);
        builder.atom_mut(deuterium).unwrap().isotope = Some(2);
        builder.atom_mut(tritium).unwrap().isotope = Some(3);
        bond(
            &mut builder,
            center,
            fluorine,
            BondOrder::Single,
            BondStereo::Up,
        );
        for end in [deuterium, tritium] {
            bond(
                &mut builder,
                center,
                end,
                BondOrder::Single,
                BondStereo::None,
            );
        }
        let molecule = builder.clone().build().unwrap();
        assert_eq!(
            molecule.cip_stereo().atom_descriptor(center),
            Some(Tetra::R)
        );
        for id in [tritium, fluorine, center, deuterium] {
            builder.atom_mut(id).unwrap().position = None;
            assert_eq!(
                builder
                    .clone()
                    .build()
                    .unwrap()
                    .cip_stereo()
                    .atom_descriptor(center),
                Some(Tetra::Unspecified)
            );
        }
    }

    #[test]
    fn missing_alkene_or_allene_coordinates_leave_the_axis_unspecified() {
        for double_count in [1, 2] {
            let mut builder = MolBuilder::new();
            let carbons: Vec<_> = (0..=double_count)
                .map(|i| atom(&mut builder, 6, f64::from(i), 0.))
                .collect();
            for pair in carbons.windows(2) {
                bond(
                    &mut builder,
                    pair[0],
                    pair[1],
                    BondOrder::Double,
                    BondStereo::None,
                );
            }
            let near = atom(&mut builder, 17, -1., 1.);
            let far = atom(&mut builder, 17, f64::from(double_count + 1), -1.);
            bond(
                &mut builder,
                carbons[0],
                near,
                BondOrder::Single,
                BondStereo::Up,
            );
            bond(
                &mut builder,
                *carbons.last().unwrap(),
                far,
                BondOrder::Single,
                BondStereo::None,
            );
            for id in [carbons[0], near] {
                let mut partial = builder.clone();
                partial.atom_mut(id).unwrap().position = None;
                let stereo = partial.build().unwrap().cip_stereo();
                if double_count == 1 {
                    assert_eq!(stereo.bond_descriptor(0), Some(Double::Unspecified));
                } else {
                    assert_eq!(
                        stereo.allene_descriptor(carbons[1]),
                        Some(AxialDescriptor::Unspecified)
                    );
                }
            }
        }
    }

    #[test]
    fn query_bonds_exclude_double_and_cumulene_stereo() {
        use BondStereo::None as Plain;
        for doubles in [1, 2, 4] {
            let mut doc = crate::MolBuilder::new();
            let carbons: Vec<_> = (0..=doubles)
                .map(|i| atom(&mut doc, 6, f64::from(i), 0.))
                .collect();
            let axis: Vec<_> = carbons
                .windows(2)
                .map(|p| bond(&mut doc, p[0], p[1], BondOrder::Double, Plain))
                .collect();
            let left = atom(&mut doc, 17, -1., 1.);
            let right = atom(&mut doc, 17, f64::from(doubles + 1), -1.);
            let terminal = bond(&mut doc, left, carbons[0], BondOrder::Single, Plain);
            bond(
                &mut doc,
                right,
                *carbons.last().unwrap(),
                BondOrder::Single,
                Plain,
            );
            let reference = doc.clone().build().unwrap().cip_stereo();
            assert_eq!(reference.double_bonds.len() + reference.axial.len(), 1);
            for id in [terminal, axis[axis.len() / 2]] {
                let mut query = doc.clone();
                set_query_order(&mut query, id);
                let stereo = query.clone().build().unwrap().cip_stereo();
                assert!(stereo.double_bonds.is_empty());
                assert!(stereo.axial.is_empty());
            }
        }
    }

    #[test]
    fn specialized_contact_preserves_alkene_and_imine_geometry() {
        for z in [6, 7] {
            let mut doc = crate::MolBuilder::new();
            let left = atom(&mut doc, z, 0., 0.);
            let right = atom(&mut doc, 6, 1., 0.);
            let f1 = atom(&mut doc, 9, -1., 1.);
            let f2 = atom(&mut doc, 9, 2., -1.);
            let axis = bond(&mut doc, left, right, BondOrder::Double, BondStereo::None);
            bond(&mut doc, left, f1, BondOrder::Single, BondStereo::None);
            bond(&mut doc, right, f2, BondOrder::Single, BondStereo::None);
            for order in [
                BondOrder::Hydrogen,
                BondOrder::Ionic,
                BondOrder::ZeroOrder,
                BondOrder::Dative,
            ] {
                let mut with_contact = doc.clone();
                bond(&mut with_contact, left, f2, order, BondStereo::None);
                let state = with_contact.build().unwrap();
                assert_eq!(
                    state.cip_stereo().bond_descriptor(axis),
                    Some(crate::DoubleBondDescriptor::E)
                );
                assert!(!state.rings().is_bond_in_ring(axis));
            }
        }
    }

    #[test]
    fn cumulene_parity_and_authored_state() {
        use AxialDescriptor::*;
        use BondStereo::{Down, None as Plain, Up};
        for length in [2, 4] {
            for (cl, h, far, expected) in [
                (Down, Up, Plain, Ra),
                (Up, Down, Plain, Sa),
                (Down, Down, Plain, Ambiguous),
                (Down, Up, Down, Ra),
                (Down, Up, Up, Ambiguous),
                (Plain, Plain, Plain, Unspecified),
                (BondStereo::Either, Up, Plain, Either),
                (BondStereo::PerspectiveBold, Plain, Plain, Unspecified),
            ] {
                let mut doc = crate::MolBuilder::new();
                let carbons: Vec<_> = (0..=length)
                    .map(|i| atom(&mut doc, 6, i as f64, 0.))
                    .collect();
                let bonds: Vec<_> = carbons
                    .windows(2)
                    .map(|p| bond(&mut doc, p[0], p[1], BondOrder::Double, Plain))
                    .collect();
                let a = atom(&mut doc, 17, -1., 1.);
                let b = atom(&mut doc, 1, -1., -1.);
                let c = atom(&mut doc, 17, (length + 1) as f64, -1.);
                bond(&mut doc, carbons[0], a, BondOrder::Single, cl);
                bond(&mut doc, carbons[0], b, BondOrder::Single, h);
                bond(&mut doc, carbons[length], c, BondOrder::Single, far);
                let stereo = doc.clone().build().unwrap().cip_stereo();
                assert_eq!(
                    stereo.axial,
                    [AxialStereo {
                        axis: AxialAxis::Allene {
                            center: carbons[length / 2],
                            terminals: [carbons[0], carbons[length]],
                            bonds
                        },
                        descriptor: expected,
                    }]
                );
                assert!(stereo.double_bonds.is_empty());
            }
        }
    }

    #[test]
    fn enantiomorphic_terminal_arms_supply_a_pseudoaxial_auxiliary_label() {
        use BondStereo::{Down, None as Plain, Up};
        // FR-3.2.1.1. Reflection swaps the Cl/F-substituted terminal arms.
        // Exactly one end changes CIP order, giving m/p as in VS243.
        let mut doc = crate::MolBuilder::new();
        let left = atom(&mut doc, 6, 0., 0.);
        let middle = atom(&mut doc, 6, 1., 0.);
        let right = atom(&mut doc, 6, 2., 0.);
        bond(&mut doc, left, middle, BondOrder::Double, Plain);
        bond(&mut doc, middle, right, BondOrder::Double, Plain);
        let br = atom(&mut doc, 35, 3., -1.);
        bond(&mut doc, right, br, BondOrder::Single, Up);
        for side in [-1., 1.] {
            let ch = atom(&mut doc, 6, -1., side);
            let cl = atom(&mut doc, 17, -0.5, 2. * side);
            let f = atom(&mut doc, 9, -2., side);
            bond(&mut doc, left, ch, BondOrder::Single, Plain);
            bond(&mut doc, ch, cl, BondOrder::Single, Down);
            bond(&mut doc, ch, f, BondOrder::Single, Plain);
        }
        let doc = doc.build().unwrap();
        let aromaticity = doc.aromaticity();
        let valence = doc.valence();
        let rings = doc.rings();
        let graph = Digraph::new(&doc, &aromaticity, &valence, &rings);
        let perception = Perception {
            molecule: &doc,
            rings: &rings,
            aromaticity: &aromaticity,
            graph: &graph,
            atom_valence: &valence,
            ranks: Default::default(),
        };
        let candidates = perception.axial_candidates();
        let [candidate] = candidates.as_slice() else {
            panic!("expected one allene axis");
        };
        assert!(matches!(
            perception.axial_by(candidate, |root, a, b| perception.priority(root, a, b)),
            Some((AxialDescriptor::Ra | AxialDescriptor::Sa, true))
        ));
        assert!(doc.cip_stereo().axial.is_empty());
    }

    #[test]
    fn biaryl_requires_a_mark_and_two_distinguishable_ring_paths_at_each_end() {
        use AxialDescriptor::*;
        use BondStereo::{Down, None as Plain, Up};
        for (mark, substituent, expected) in [
            (Up, true, Some(Ra)),
            (Down, true, Some(Sa)),
            (BondStereo::Either, true, Some(Either)),
            (Plain, true, None),
            (BondStereo::PerspectiveHashed, true, None),
            (Up, false, None),
        ] {
            let mut doc = crate::MolBuilder::new();
            let mut terminals = Vec::new();
            for end in [0, 1] {
                let direction = if end == 0 { 1. } else { -1. };
                let ring: Vec<_> = (0..6)
                    .map(|i| {
                        let t = i as f64 * std::f64::consts::TAU / 6.;
                        atom(
                            &mut doc,
                            6,
                            end as f64 * 2. + direction * (t.cos() - 1.),
                            t.sin(),
                        )
                    })
                    .collect();
                for i in 0..6 {
                    let order = if i % 2 == 0 {
                        BondOrder::Single
                    } else {
                        BondOrder::Double
                    };
                    bond(
                        &mut doc,
                        ring[i],
                        ring[(i + 1) % 6],
                        order,
                        if end == 0 && i == 0 { mark } else { Plain },
                    );
                }
                if end == 0 || substituent {
                    let ortho = atom(&mut doc, 9, end as f64 * 2., 2.);
                    bond(&mut doc, ring[1], ortho, BondOrder::Single, Plain);
                }
                terminals.push(ring[0]);
            }
            let axis = bond(
                &mut doc,
                terminals[0],
                terminals[1],
                BondOrder::Single,
                Plain,
            );
            let stereo = doc.clone().build().unwrap().cip_stereo();
            assert_eq!(stereo.biaryl_descriptor(axis), expected);
            set_query_order(&mut doc, axis);
            assert!(doc.clone().build().unwrap().cip_stereo().axial.is_empty());
        }
    }

    #[test]
    fn relative_ring_assignment_uses_higher_priority_exocyclic_group() {
        use BondStereo::{Down, None as Plain, Up};
        use CyclicRelativeDescriptor::*;
        for (low, second, z, expected) in [
            (Down, Up, 9, Some(Cis)),
            (Down, Down, 9, Some(Trans)),
            (Plain, Up, 9, Some(Unspecified)),
            (Up, BondStereo::Either, 9, Some(Either)),
            (Up, Down, 6, None),
        ] {
            let mut doc = crate::MolBuilder::new();
            let ring: Vec<_> = (0..6)
                .map(|i| {
                    let t = i as f64 * std::f64::consts::TAU / 6.;
                    atom(&mut doc, 6, t.cos(), t.sin())
                })
                .collect();
            for i in 0..6 {
                bond(
                    &mut doc,
                    ring[i],
                    ring[(i + 1) % 6],
                    BondOrder::Single,
                    Plain,
                );
            }
            let ring_bond = doc
                .clone()
                .build()
                .unwrap()
                .bond_between(ring[0], ring[1])
                .unwrap()
                .0;
            let high = atom(&mut doc, z, 2., 0.5);
            let methyl = atom(&mut doc, 6, 2., -0.5);
            let other = atom(&mut doc, 6, -2., 0.);
            bond(&mut doc, ring[0], high, BondOrder::Single, Plain);
            bond(&mut doc, ring[0], methyl, BondOrder::Single, low);
            bond(&mut doc, ring[3], other, BondOrder::Single, second);
            let stereo = doc.clone().build().unwrap().cip_stereo();
            assert_eq!(
                stereo.cyclic_relative.first().map(|s| s.descriptor),
                expected
            );
            set_query_order(&mut doc, ring_bond);
            assert!(
                doc.clone()
                    .build()
                    .unwrap()
                    .cip_stereo()
                    .cyclic_relative
                    .is_empty()
            );
        }
    }
}
