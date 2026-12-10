//! Directional depiction constraints for coordinate generation (FR-5.2.1.2).

use std::collections::BTreeSet;

use crate::{
    AxialAxis, AxialDescriptor, AxialStereo, Bond, BondOrder, BondStereo, ChemError, ChemResult,
    DiagnosticCode, DoubleBondDescriptor as Double, Molecule, PointPt, RingInfo,
    TetrahedralDescriptor as Tetra, Vec2Pt,
};

use super::{
    BondStereoAssignment, DoubleBondTarget, LayoutOptions, LayoutPerception, LayoutResult,
    LayoutStereoConstraints, TetrahedralTarget,
};

impl LayoutStereoConstraints {
    /// Capture the drawable descriptors of a perceived molecule.
    pub fn from_stereo(stereo: &crate::StereoInfo) -> Self {
        let mut targets = Self::default();
        for (&id, center) in &stereo.tetrahedral {
            let target = match center.descriptor {
                Tetra::R => TetrahedralTarget::R,
                Tetra::S => TetrahedralTarget::S,
                Tetra::PseudoR => TetrahedralTarget::PseudoR,
                Tetra::PseudoS => TetrahedralTarget::PseudoS,
                Tetra::Either => TetrahedralTarget::Either,
                Tetra::Unspecified | Tetra::Ambiguous => continue,
            };
            targets.tetrahedral.insert(id, target);
        }
        for (&id, bond) in &stereo.double_bonds {
            let target = match bond.descriptor {
                Double::E => DoubleBondTarget::E,
                Double::Z => DoubleBondTarget::Z,
                Double::Either => DoubleBondTarget::Either,
                _ => continue,
            };
            targets.double_bonds.insert(id, target);
        }
        targets
    }

    pub fn is_empty(&self) -> bool {
        self.tetrahedral.is_empty() && self.double_bonds.is_empty()
    }
}

fn invalid(message: impl Into<String>) -> ChemError {
    ChemError::ValidationFailed {
        message: message.into(),
    }
}

fn assignment(bond: &Bond) -> BondStereoAssignment {
    BondStereoAssignment {
        from: bond.from,
        to: bond.to,
        stereo: bond.stereo,
    }
}

fn is_wedge(stereo: BondStereo) -> bool {
    matches!(
        stereo,
        BondStereo::Up | BondStereo::Down | BondStereo::Either
    )
}

/// Traverse the branch on the start side of a cut. Dative edges participate
/// in layout even though they do not participate in stereo perception.
fn branch(doc: &Molecule, start: usize, cuts: &[usize]) -> BTreeSet<usize> {
    let mut visited = BTreeSet::from([start]);
    let mut pending = vec![start];
    while let Some(atom) = pending.pop() {
        for next in doc
            .incident_bonds(atom)
            .filter(|(id, b)| !cuts.contains(id) && (b.order.is_covalent() || b.order.is_dative()))
            .filter_map(|(_, b)| b.other(atom))
        {
            if visited.insert(next) {
                pending.push(next);
            }
        }
    }
    visited
}

fn reflect(doc: &mut Molecule, atoms: BTreeSet<usize>, line: [PointPt; 2]) -> ChemResult<()> {
    let normal = (line[1] - line[0])
        .normalize()
        .ok_or_else(|| invalid("degenerate stereo axis"))?
        .perp();
    let mut builder = doc.to_builder();
    for index in atoms {
        let atom = builder.atom_mut(index).ok_or(ChemError::InvalidAtomIndex {
            index,
            atom_count: doc.atom_count(),
        })?;
        if let Some(point) = &mut atom.position {
            *point -= normal * (2.0 * normal.dot(*point - line[0]));
        }
    }
    *doc = builder.build()?;
    Ok(())
}

fn double_matches(doc: &Molecule, index: usize, target: DoubleBondTarget) -> ChemResult<bool> {
    use DoubleBondTarget::*;
    let bond = &doc.bonds()[index];
    match target {
        E | Z => {
            let expected = if target == E { Double::E } else { Double::Z };
            Ok(doc.cip_stereo().bond_descriptor(index) == Some(expected))
        }
        Either => Ok(bond.stereo == BondStereo::CrossedDouble),
        Cis { a, b } | Trans { a, b } => {
            let connected = |end, substituent| {
                [bond.from, bond.to].iter().all(|&id| id != substituent)
                    && doc
                        .bond_between(end, substituent)
                        .is_some_and(|(_, edge)| edge.order.is_covalent())
            };
            let [a, b] = if a != b && connected(bond.from, a) && connected(bond.to, b) {
                [a, b]
            } else if a != b && connected(bond.from, b) && connected(bond.to, a) {
                [b, a]
            } else {
                return Err(invalid(format!(
                    "invalid cis/trans substituents for {}",
                    index
                )));
            };
            let position = |id: usize| doc.atoms()[id].position.unwrap_or(PointPt::ZERO);
            let Some(axis) = (position(bond.to) - position(bond.from)).normalize() else {
                return Ok(false);
            };
            let side = |id, end| Some(axis.cross((position(id) - position(end)).normalize()?));
            let (Some(left), Some(right)) = (side(a, bond.from), side(b, bond.to)) else {
                return Ok(false);
            };
            Ok(left.abs() > 1e-9
                && right.abs() > 1e-9
                && (left.signum() == right.signum()) == matches!(target, Cis { .. }))
        }
    }
}

fn fit_double(
    doc: &mut Molecule,
    index: usize,
    rings: &RingInfo,
    movable: impl Fn(usize) -> bool,
    matches: impl Fn(&Molecule) -> ChemResult<bool>,
) -> ChemResult<bool> {
    let bond = &doc.bonds()[index];
    let axis = [
        doc.atoms()[bond.from].position.unwrap_or(PointPt::ZERO),
        doc.atoms()[bond.to].position.unwrap_or(PointPt::ZERO),
    ];
    if !rings.is_bond_in_ring(index) {
        let mut sides = [bond.from, bond.to].map(|end| branch(doc, end, &[index]));
        if sides[0].contains(&bond.to) {
            return Ok(false);
        }
        sides.sort_by_key(BTreeSet::len);
        for mut side in sides {
            // Both alkene endpoints lie exactly on the mirror line.
            side.remove(&bond.from);
            side.remove(&bond.to);
            if side.iter().copied().all(&movable) {
                let mut trial = doc.clone();
                reflect(&mut trial, side, axis)?;
                if matches(&trial)? {
                    *doc = trial;
                    return Ok(true);
                }
            }
        }
    } else if let [ring_id] = rings.bond_rings(index) {
        let ring = &rings.rings[ring_id.as_usize()];
        if ring.atoms.len() >= 8 {
            // Invert a ring corner across its neighbor chord. This introduces
            // one trans step while preserving both incident bond lengths.
            for (center, other) in [(bond.from, bond.to), (bond.to, bond.from)] {
                let Some((edge_id, edge)) = doc
                    .incident_bonds(center)
                    .find(|(id, _)| *id != index && ring.bonds.contains(id))
                else {
                    continue;
                };
                let Some(neighbor) = edge.other(center) else {
                    continue;
                };
                let moving = branch(doc, center, &[index, edge_id]);
                if moving.contains(&other)
                    || moving.contains(&neighbor)
                    || !moving.iter().copied().all(&movable)
                {
                    continue;
                }
                let mut trial = doc.clone();
                reflect(
                    &mut trial,
                    moving,
                    [
                        doc.atoms()[other].position.unwrap_or(PointPt::ZERO),
                        doc.atoms()[neighbor].position.unwrap_or(PointPt::ZERO),
                    ],
                )?;
                if matches(&trial)? {
                    *doc = trial;
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// Signed volume in the supplied ligand order. Looking from ligand 0 at
/// the center, a clockwise 1–2–3 gives negative volume in Y-up coordinates.
fn parity(doc: &Molecule, center: usize, ordered: [Option<usize>; 4]) -> Option<bool> {
    let origin = doc.atom(center)?.position?;
    let mut directions = [Vec2Pt::ZERO; 4];
    let mut heights = [0.; 4];
    let mut seen = BTreeSet::new();
    let mut virtual_index = None;
    for (i, ligand) in ordered.into_iter().enumerate() {
        if let Some(id) = ligand {
            let (_, edge) = doc.bond_between(center, id)?;
            if !edge.order.is_covalent() || !seen.insert(id) {
                return None;
            }
            directions[i] = (doc.atom(id)?.position? - origin).normalize()?;
            if edge.from == center {
                heights[i] = match edge.stereo {
                    BondStereo::Up => 1.,
                    BondStereo::Down => -1.,
                    _ => 0.,
                };
            }
        } else if virtual_index.replace(i).is_some() {
            return None;
        }
    }
    if seen.len()
        != doc
            .incident_bonds(center)
            .filter(|(_, b)| b.order.is_covalent())
            .count()
    {
        return None;
    }
    let [a, b, c, d] = directions;
    let (a, b, c) = (a - d, b - d, c - d);
    let volume = |[za, zb, zc, zd]: [f64; 4]| {
        (za - zd) * b.cross(c) + (zb - zd) * c.cross(a) + (zc - zd) * a.cross(b)
    };
    let mut v = volume(heights);
    if v.abs() < 1e-9
        && let Some(i) = virtual_index
    {
        heights[i] = -heights.iter().sum::<f64>();
        v = volume(heights);
    }
    (v.abs() > 1e-9).then_some(v < 0.)
}

fn ambiguous_tetra(state: &LayoutPerception, center: usize) -> bool {
    state.validation.diagnostics.iter().any(|d| {
        d.code == DiagnosticCode::AmbiguousStereocenter
            && d.targets.contains(&crate::DiagnosticTarget::Atom(center))
    })
}

fn tetra_matches(
    doc: &Molecule,
    center: usize,
    target: TetrahedralTarget,
    state: &LayoutPerception,
) -> bool {
    use TetrahedralTarget::*;
    if ambiguous_tetra(state, center) {
        return false;
    }
    let expected = match target {
        R => Tetra::R,
        S => Tetra::S,
        PseudoR => Tetra::PseudoR,
        PseudoS => Tetra::PseudoS,
        Either => Tetra::Either,
        Parity {
            neighbors,
            clockwise,
        } => return parity(doc, center, neighbors) == Some(clockwise),
    };
    state.stereo.atom_descriptor(center) == Some(expected)
}

fn fit_tetra(
    doc: &mut Molecule,
    center: usize,
    target: TetrahedralTarget,
    targets: &LayoutStereoConstraints,
    rings: &RingInfo,
) -> ChemResult<bool> {
    let mut candidates: Vec<_> = doc
        .incident_bonds(center)
        .filter(|(_, b)| {
            b.order == BondOrder::Single && !b.is_query() && b.stereo == BondStereo::None
        })
        .filter_map(|(id, b)| Some((id, *b, b.other(center)?)))
        .collect();
    candidates.sort_by_key(|(id, _, other)| {
        (
            rings.is_bond_in_ring(*id),
            doc.incident_bonds(*other)
                .filter(|(_, b)| b.order.is_covalent())
                .count()
                > 1,
            targets.tetrahedral.contains_key(other),
            *id,
        )
    });
    for (id, b, other) in candidates {
        // A wavy single substituent also makes an adjoining alkene
        // unspecified. Use a different arm when that alkene must be E/Z.
        if target == TetrahedralTarget::Either
            && doc.incident_bonds(other).any(|(adjacent, _)| {
                matches!(
                    targets.double_bonds.get(&adjacent),
                    Some(DoubleBondTarget::E | DoubleBondTarget::Z)
                )
            })
        {
            continue;
        }
        let marks: &[BondStereo] = if target == TetrahedralTarget::Either {
            &[BondStereo::Either]
        } else {
            &[BondStereo::Up, BondStereo::Down]
        };
        for &stereo in marks {
            replace_bond(
                doc,
                id,
                Bond {
                    from: center,
                    to: other,
                    stereo,
                    ..b
                },
            )?;
            if tetra_matches(doc, center, target, &LayoutPerception::for_stereo(doc)) {
                return Ok(true);
            }
            replace_bond(doc, id, b)?;
        }
    }
    Ok(false)
}

pub(super) fn embed(
    molecule: &Molecule,
    options: &LayoutOptions,
    rings: &RingInfo,
    result: &mut LayoutResult,
) -> ChemResult<()> {
    let targets = &options.stereo;
    if targets.is_empty() {
        return Ok(());
    }
    let mut doc = result.apply_to(molecule)?;
    for &id in targets.tetrahedral.keys() {
        if doc.atom(id).is_none() {
            return Err(ChemError::InvalidAtomIndex {
                index: id,
                atom_count: doc.atom_count(),
            });
        }
    }
    for (index, bond) in molecule.bonds().iter().enumerate() {
        if targets.tetrahedral.contains_key(&bond.from) && is_wedge(bond.stereo) {
            replace_bond(
                &mut doc,
                index,
                Bond {
                    stereo: BondStereo::None,
                    ..*bond
                },
            )?;
        }
    }
    for (&id, &target) in &targets.double_bonds {
        let bond = *doc.bond(id).ok_or(ChemError::InvalidBondIndex {
            index: id,
            bond_count: doc.bond_count(),
        })?;
        if bond.order != BondOrder::Double {
            return Err(invalid(format!(
                "stereo target requires a double bond at {id}"
            )));
        }
        // A wavy substituent overrides geometric E/Z in perception. An explicit
        // configuration supersedes that authored uncertainty on either end.
        if target != DoubleBondTarget::Either {
            for end in [bond.from, bond.to] {
                for (arm_index, arm) in molecule
                    .incident_bonds(end)
                    .filter(|(_, b)| b.stereo == BondStereo::Either)
                {
                    replace_bond(
                        &mut doc,
                        arm_index,
                        Bond {
                            stereo: BondStereo::None,
                            ..*arm
                        },
                    )?;
                }
            }
        }
        let stereo = if target == DoubleBondTarget::Either {
            BondStereo::CrossedDouble
        } else {
            BondStereo::None
        };
        replace_bond(&mut doc, id, Bond { stereo, ..bond })?;
    }
    let mut pending = None;
    // Auxiliary CIP labels can change when a remote stereocenter is marked.
    // Revisit unsuccessful assignments after their dependencies become known.
    for _ in 0..=targets.tetrahedral.len() + targets.double_bonds.len() {
        let mut changed = false;
        for (&id, &target) in &targets.double_bonds {
            if !double_matches(&doc, id, target)? {
                changed |= fit_double(
                    &mut doc,
                    id,
                    rings,
                    |_| true,
                    |trial| double_matches(trial, id, target),
                )?;
            }
        }
        for (&id, &target) in &targets.tetrahedral {
            if tetra_matches(&doc, id, target, &LayoutPerception::for_stereo(&doc)) {
                continue;
            }
            let mut trial = doc.clone();
            // Re-try a previously assigned center if remote CIP priorities changed.
            for (edge, b) in doc.incident_bonds(id) {
                if b.from == id && is_wedge(b.stereo) {
                    replace_bond(
                        &mut trial,
                        edge,
                        Bond {
                            stereo: BondStereo::None,
                            ..*b
                        },
                    )?;
                }
            }
            if fit_tetra(&mut trial, id, target, targets, rings)? {
                doc = trial;
                changed = true;
            }
        }
        let state = LayoutPerception::for_stereo(&doc);
        pending = unmet_target(&doc, &state, targets)?;
        if pending.is_none() {
            result.positions.extend(
                doc.atoms()
                    .iter()
                    .enumerate()
                    .filter_map(|(id, atom)| Some((id, atom.position?))),
            );
            for (id, bond) in doc.bonds().iter().enumerate() {
                let assigned = targets.double_bonds.get(&id) == Some(&DoubleBondTarget::Either)
                    || (targets.tetrahedral.contains_key(&bond.from) && is_wedge(bond.stereo));
                if assigned || *bond != molecule.bonds()[id] {
                    result.bond_stereo.insert(id, assignment(bond));
                }
            }
            return Ok(());
        }
        if !changed {
            break;
        }
    }
    Err(invalid(pending.unwrap_or_else(|| {
        "unable to embed stereochemistry".into()
    })))
}

/// Repair the drawing against descriptors perceived before clean-up. Wedges
/// retain their authored direction whenever flipping their parity is enough.
pub(super) fn preserve(
    molecule: &Molecule,
    before: &LayoutPerception,
    result: &mut LayoutResult,
) -> ChemResult<()> {
    if !before.preserve_stereo {
        return Ok(());
    }
    let targets = LayoutStereoConstraints::from_stereo(&before.stereo);
    let doubles: Vec<_> = before
        .stereo
        .double_bonds
        .values()
        .filter(|d| {
            matches!(
                d.descriptor,
                Double::E | Double::Z | Double::SeqCis | Double::SeqTrans | Double::Either
            )
        })
        .collect();
    let axes: Vec<_> = before
        .stereo
        .axial
        .iter()
        .filter(|axis| {
            matches!(
                axis.descriptor,
                AxialDescriptor::Ra | AxialDescriptor::Sa | AxialDescriptor::Either
            )
        })
        .collect();
    let centers: Vec<_> = before
        .stereo
        .tetrahedral
        .values()
        .filter(|t| !matches!(t.descriptor, Tetra::Unspecified | Tetra::Ambiguous))
        .collect();
    let count = centers.len() + doubles.len() + axes.len();
    if count == 0 {
        return Ok(());
    }

    // Only an edited neighborhood can require a new directional mark.
    // A temporarily inverted remote auxiliary descriptor can also change CIP
    // priorities here; allow its own repair to settle before touching this site.
    let editable = |root| {
        result.positions.contains_key(&root)
            || molecule
                .incident_bonds(root)
                .filter_map(|(_, b)| b.other(root))
                .any(|id| result.positions.contains_key(&id))
    };
    let matches_center = |state: &LayoutPerception, center: &crate::TetrahedralStereo| {
        state.stereo.tetrahedral.get(&center.atom) == Some(center)
            && (!ambiguous_tetra(state, center.atom) || ambiguous_tetra(before, center.atom))
    };
    let mut doc = result.apply_to(molecule)?;
    let mut state = LayoutPerception::for_stereo(&doc);
    for _ in 0..=count {
        let mut changed = false;
        // Sequence-cis/trans may depend on the tetrahedral labels of ligands.
        // Revisit coupled configurations after either set of descriptors changes.
        for center in &centers {
            let id = center.atom;
            if matches_center(&state, center) || !editable(id) {
                continue;
            }
            let Some(&target) = targets.tetrahedral.get(&id) else {
                continue;
            };
            let wedges: Vec<_> = doc
                .incident_bonds(id)
                .filter(|(_, b)| b.from == id && is_wedge(b.stereo))
                .map(|(id, b)| (id, *b))
                .collect();
            let mut trial = doc.clone();
            flip_wedges(&mut trial, &wedges)?;
            if !tetra_matches(&trial, id, target, &LayoutPerception::for_stereo(&trial)) {
                for (edge, b) in wedges {
                    replace_bond(
                        &mut trial,
                        edge,
                        Bond {
                            stereo: BondStereo::None,
                            ..b
                        },
                    )?;
                }
                if !fit_tetra(&mut trial, id, target, &targets, &before.rings)? {
                    continue;
                }
            }
            doc = trial;
            state = LayoutPerception::for_stereo(&doc);
            changed = true;
        }
        for axis in &axes {
            if !state.stereo.axial.contains(axis) && fit_axial(&mut doc, axis, editable)? {
                state = LayoutPerception::for_stereo(&doc);
                changed = true;
            }
        }
        for d in &doubles {
            if state.stereo.bond_descriptor(d.bond) == Some(d.descriptor) {
                continue;
            }
            let Some(bond) = doc.bond(d.bond).cloned() else {
                continue;
            };
            if !(editable(bond.from) || editable(bond.to)) {
                continue;
            }
            if d.descriptor == Double::Either {
                replace_bond(
                    &mut doc,
                    d.bond,
                    Bond {
                        stereo: BondStereo::CrossedDouble,
                        ..bond
                    },
                )?;
            } else if !fit_double(
                &mut doc,
                d.bond,
                &before.rings,
                |id| result.positions.contains_key(&id),
                |trial| Ok(trial.cip_stereo().bond_descriptor(d.bond) == Some(d.descriptor)),
            )? {
                continue;
            }
            changed = true;
            state = LayoutPerception::for_stereo(&doc);
        }
        let mismatch = centers
            .iter()
            .find(|c| !matches_center(&state, c))
            .map(|c| format!("tetrahedral stereo at {}", c.atom))
            .or_else(|| {
                axes.iter()
                    .find(|axis| !state.stereo.axial.contains(*axis))
                    .map(|a| format!("axial stereo at {:?}", a.axis))
            })
            .or_else(|| {
                doubles
                    .iter()
                    .find(|d| state.stereo.bond_descriptor(d.bond) != Some(d.descriptor))
                    .map(|d| format!("double bond stereo at {}", d.bond))
            });
        if let Some(mismatch) = mismatch {
            if !changed {
                return Err(invalid(format!("cannot preserve {mismatch}")));
            }
        } else {
            for (&id, p) in &mut result.positions {
                *p = doc.atoms()[id].position.unwrap_or(PointPt::ZERO);
            }
            result.bond_stereo = doc
                .bonds()
                .iter()
                .enumerate()
                .filter(|(id, b)| molecule.bonds()[*id] != **b)
                .map(|(id, b)| (id, assignment(b)))
                .collect();
            return Ok(());
        }
    }
    Err(invalid("cannot depict coupled stereochemical constraints"))
}

fn flip_wedges(doc: &mut Molecule, bonds: &[(usize, Bond)]) -> ChemResult<()> {
    for (index, b) in bonds {
        let stereo = match b.stereo {
            BondStereo::Up => BondStereo::Down,
            BondStereo::Down => BondStereo::Up,
            _ => continue,
        };
        replace_bond(doc, *index, Bond { stereo, ..*b })?;
    }
    Ok(())
}

fn fit_axial(
    doc: &mut Molecule,
    axis: &AxialStereo,
    editable: impl Fn(usize) -> bool,
) -> ChemResult<bool> {
    let roots = match axis.axis {
        AxialAxis::Allene { terminals, .. } => terminals,
        AxialAxis::Biaryl { bond } => {
            let Some(b) = doc.bond(bond) else {
                return Ok(false);
            };
            [b.from, b.to]
        }
    };
    if !roots.iter().copied().any(editable) {
        return Ok(false);
    }
    let wedges = roots.map(|root| {
        doc.incident_bonds(root)
            .filter(|(_, b)| {
                b.from == root && matches!(b.stereo, BondStereo::Up | BondStereo::Down)
            })
            .map(|(id, b)| (id, *b))
            .collect::<Vec<_>>()
    });
    // Two independently marked ends can disagree after a new projection.
    // Test both single-end repairs, then reverse both ends together.
    for mask in [1, 2, 3] {
        let mut trial = doc.clone();
        for (i, end) in wedges.iter().enumerate() {
            if mask & (1 << i) != 0 {
                flip_wedges(&mut trial, end)?;
            }
        }
        if trial.cip_stereo().axial.contains(axis) {
            *doc = trial;
            return Ok(true);
        }
    }
    Ok(false)
}

fn unmet_target(
    doc: &Molecule,
    state: &LayoutPerception,
    targets: &LayoutStereoConstraints,
) -> ChemResult<Option<String>> {
    for (&id, &target) in &targets.tetrahedral {
        if !tetra_matches(doc, id, target, state) {
            return Ok(Some(format!(
                "cannot depict tetrahedral target {target:?} at {id}"
            )));
        }
    }
    for (&id, &target) in &targets.double_bonds {
        let matches = match target {
            DoubleBondTarget::E => state.stereo.bond_descriptor(id) == Some(Double::E),
            DoubleBondTarget::Z => state.stereo.bond_descriptor(id) == Some(Double::Z),
            _ => double_matches(doc, id, target)?,
        };
        if !matches {
            return Ok(Some(format!(
                "cannot depict double bond target {target:?} at {id}"
            )));
        }
    }
    Ok(None)
}

fn replace_bond(molecule: &mut Molecule, index: usize, replacement: Bond) -> ChemResult<()> {
    let mut builder = molecule.to_builder();
    *builder.bond_mut(index).ok_or(ChemError::InvalidBondIndex {
        index,
        bond_count: molecule.bond_count(),
    })? = replacement;
    *molecule = builder.build()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{MolBuilder, generate_2d_coordinates};
    fn atoms<const N: usize>(builder: &mut MolBuilder, numbers: [u8; N]) -> [usize; N] {
        numbers.map(|z| builder.add_atom(crate::Atom::new(z).unwrap().with_position(PointPt::ZERO)))
    }
    fn edge(builder: &mut MolBuilder, from: usize, to: usize, order: BondOrder) -> usize {
        builder.add_bond_with_order(from, to, order)
    }
    fn draw(
        builder: &MolBuilder,
        targets: LayoutStereoConstraints,
    ) -> (Molecule, LayoutPerception) {
        let mol = builder.clone().build().unwrap();
        let result = generate_2d_coordinates(
            &mol,
            &LayoutOptions {
                stereo: targets,
                ..Default::default()
            },
        )
        .unwrap();
        let drawing = result.apply_to(&mol).unwrap();
        let state = LayoutPerception::for_stereo(&drawing);
        assert!(
            state
                .validation
                .diagnostics
                .iter()
                .all(|d| d.code != DiagnosticCode::AmbiguousStereocenter)
        );
        (drawing, state)
    }
    #[test]
    fn butene_absolute_relative_and_crossed() {
        let mut doc = MolBuilder::default();
        let [a, b, c, d] = atoms(&mut doc, [6; 4]);
        edge(&mut doc, a, b, BondOrder::Single);
        let alkene = edge(&mut doc, b, c, BondOrder::Double);
        edge(&mut doc, c, d, BondOrder::Single);
        for (target, descriptor) in [
            (DoubleBondTarget::E, Double::E),
            (DoubleBondTarget::Z, Double::Z),
            (DoubleBondTarget::Trans { a, b: d }, Double::E),
            (DoubleBondTarget::Cis { a: d, b: a }, Double::Z),
            (DoubleBondTarget::Either, Double::Either),
        ] {
            let mut constraints = LayoutStereoConstraints::default();
            constraints.double_bonds.insert(alkene, target);
            let (_, state) = draw(&doc, constraints);
            assert_eq!(state.stereo.bond_descriptor(alkene), Some(descriptor));
        }
    }

    #[test]
    fn explicit_alkene_target_replaces_authored_wavy_substituent() {
        let mut doc = MolBuilder::default();
        let [a, b, c, d] = atoms(&mut doc, [6; 4]);
        let arm = edge(&mut doc, a, b, BondOrder::Single);
        let axis = edge(&mut doc, b, c, BondOrder::Double);
        edge(&mut doc, c, d, BondOrder::Single);
        doc.bond_mut(arm).unwrap().stereo = BondStereo::Either;
        let mut targets = LayoutStereoConstraints::default();
        targets.double_bonds.insert(axis, DoubleBondTarget::E);
        let (drawing, state) = draw(&doc, targets);
        assert_eq!(drawing.bonds()[arm].stereo, BondStereo::None);
        assert_eq!(state.stereo.bond_descriptor(axis), Some(Double::E));
    }

    #[test]
    fn macrocycle_cis_and_trans_steps_preserve_ring_closure() {
        for (count, target, expected) in [
            (8, DoubleBondTarget::Z, Double::Z),
            (12, DoubleBondTarget::E, Double::E),
        ] {
            let mut doc = MolBuilder::default();
            let cycle: Vec<_> = (0..count).map(|_| atoms(&mut doc, [6])[0]).collect();
            let alkene = edge(&mut doc, cycle[0], cycle[1], BondOrder::Double);
            for i in 1..count {
                edge(
                    &mut doc,
                    cycle[i],
                    cycle[(i + 1) % count],
                    BondOrder::Single,
                );
            }
            let mut constraints = LayoutStereoConstraints::default();
            constraints.double_bonds.insert(alkene, target);
            let (output, state) = draw(&doc, constraints);
            assert_eq!(state.stereo.bond_descriptor(alkene), Some(expected));
            for b in output.bonds() {
                assert!(
                    (output.atoms()[b.from]
                        .position
                        .unwrap()
                        .distance_to(output.atoms()[b.to].position.unwrap())
                        - crate::LayoutMetrics::default().bond_length_pt)
                        .abs()
                        < 1e-6
                );
            }
        }
    }

    #[test]
    fn incoming_ligand_bonds_get_directional_wedges_and_parity() {
        let mut doc = MolBuilder::default();
        let [center, f, cl, br, h] = atoms(&mut doc, [6, 9, 17, 35, 1]);
        for id in [f, cl, br, h] {
            edge(&mut doc, id, center, BondOrder::Single);
        }
        let priority_order = [br, cl, f, h].map(Some);
        for (target, expected) in [
            (TetrahedralTarget::R, Tetra::R),
            (TetrahedralTarget::S, Tetra::S),
            (TetrahedralTarget::Either, Tetra::Either),
            (
                TetrahedralTarget::Parity {
                    neighbors: priority_order,
                    clockwise: true,
                },
                Tetra::R,
            ),
            (
                TetrahedralTarget::Parity {
                    neighbors: [Some(cl), Some(br), Some(f), Some(h)],
                    clockwise: true,
                },
                Tetra::S,
            ),
        ] {
            let mut constraints = LayoutStereoConstraints::default();
            constraints.tetrahedral.insert(center, target);
            let (output, state) = draw(&doc, constraints);
            assert_eq!(state.stereo.atom_descriptor(center), Some(expected));
            assert!(
                output
                    .incident_bonds(center)
                    .any(|(_, b)| b.from == center && b.stereo != BondStereo::None)
            );
        }
    }

    #[test]
    fn ring_center_uses_exocyclic_bond() {
        let mut doc = MolBuilder::default();
        let cycle = atoms(&mut doc, [6; 6]);
        let methyl = atoms(&mut doc, [6])[0];
        let branch = edge(&mut doc, methyl, cycle[2], BondOrder::Single);
        for i in 0..6 {
            edge(
                &mut doc,
                cycle[i],
                cycle[(i + 1) % 6],
                if i == 0 {
                    BondOrder::Double
                } else {
                    BondOrder::Single
                },
            );
        }
        let mut constraints = LayoutStereoConstraints::default();
        constraints
            .tetrahedral
            .insert(cycle[2], TetrahedralTarget::R);
        let (output, state) = draw(&doc, constraints.clone());
        assert_eq!(output.bonds()[branch].from, cycle[2]);
        assert_eq!(
            LayoutStereoConstraints::from_stereo(&state.stereo),
            constraints
        );
    }

    #[test]
    fn coupled_centers_and_pseudoasymmetric_center_round_trip() {
        // The center is allocated first. Its two chloroethyl arms become
        // distinguishable only after their opposite descriptors are established.
        let mut doc = MolBuilder::default();
        let [middle, left, right, f, cl1, cl2, c1, c2] =
            atoms(&mut doc, [6, 6, 6, 9, 17, 17, 6, 6]);
        for (a, b) in [
            (middle, f),
            (middle, left),
            (middle, right),
            (left, cl1),
            (right, cl2),
            (left, c1),
            (right, c2),
        ] {
            edge(&mut doc, a, b, BondOrder::Single);
        }
        for target in [TetrahedralTarget::PseudoS, TetrahedralTarget::PseudoR] {
            let mut constraints = LayoutStereoConstraints::default();
            constraints.tetrahedral.extend([
                (left, TetrahedralTarget::R),
                (right, TetrahedralTarget::S),
                (middle, target),
            ]);
            let (_, state) = draw(&doc, constraints.clone());
            assert_eq!(
                LayoutStereoConstraints::from_stereo(&state.stereo),
                constraints
            );
        }
    }

    #[test]
    fn implicit_ligand_parity_and_wedges_survive_packing() {
        let mut doc = MolBuilder::default();
        let mut constraints = LayoutStereoConstraints::default();
        let mut centers = Vec::new();
        for _ in 0..9 {
            let [center, f, cl, br] = atoms(&mut doc, [6, 9, 17, 35]);
            for ligand in [f, cl, br] {
                edge(&mut doc, ligand, center, BondOrder::Single);
            }
            constraints.tetrahedral.insert(
                center,
                TetrahedralTarget::Parity {
                    // Decreasing CIP order, including the implicit hydrogen.
                    neighbors: [Some(br), Some(cl), Some(f), None],
                    clockwise: true,
                },
            );
            centers.push(center);
        }
        let (output, state) = draw(&doc, constraints.clone());
        assert!(
            centers
                .iter()
                .all(|&id| state.stereo.atom_descriptor(id) == Some(Tetra::R))
        );
        let second = generate_2d_coordinates(
            &output,
            &LayoutOptions {
                stereo: constraints,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(second.bond_stereo.len(), centers.len());
        assert!(
            second
                .bond_stereo
                .iter()
                .all(|(id, &assigned)| assigned == assignment(&output.bonds()[*id]))
        );
    }

    #[test]
    fn adjacent_alkenes_in_macrocycle_keep_each_requested_configuration() {
        let mut doc = MolBuilder::default();
        let cycle = atoms(&mut doc, [6; 12]);
        let bonds: Vec<_> = (0..12)
            .map(|i| {
                edge(
                    &mut doc,
                    cycle[i],
                    cycle[(i + 1) % 12],
                    if i == 0 || i == 2 {
                        BondOrder::Double
                    } else {
                        BondOrder::Single
                    },
                )
            })
            .collect();
        for first in [DoubleBondTarget::E, DoubleBondTarget::Z] {
            for second in [DoubleBondTarget::E, DoubleBondTarget::Z] {
                let mut constraints = LayoutStereoConstraints::default();
                constraints
                    .double_bonds
                    .extend([(bonds[0], first), (bonds[2], second)]);
                let (_, state) = draw(&doc, constraints.clone());
                assert_eq!(
                    LayoutStereoConstraints::from_stereo(&state.stereo),
                    constraints
                );
            }
        }
    }

    fn place(builder: &mut MolBuilder, index: usize, position: PointPt) {
        builder.atom_mut(index).unwrap().position = Some(position);
    }

    fn mirror_and_verify(doc: &Molecule, mark: usize) {
        let before = LayoutPerception::for_stereo(doc);
        let [axis] = before.stereo.axial.as_slice() else {
            panic!("fixture must specify exactly one axis");
        };
        assert!(matches!(
            axis.descriptor,
            AxialDescriptor::Ra | AxialDescriptor::Sa
        ));
        let mut result = LayoutResult {
            positions: doc
                .atoms()
                .iter()
                .enumerate()
                .map(|(id, a)| {
                    let p = a.position.unwrap();
                    (id, PointPt::new(p.x, -p.y))
                })
                .collect(),
            ..Default::default()
        };
        preserve(doc, &before, &mut result).unwrap();
        assert_eq!(result.bond_stereo.len(), 1);
        assert_ne!(result.bond_stereo[&mark].stereo, doc.bonds()[mark].stereo);
        let output = result.apply_to(doc).unwrap();
        assert_eq!(
            LayoutPerception::for_stereo(&output).stereo.axial,
            before.stereo.axial
        );
    }

    #[test]
    fn selected_ligand_changes_preserve_boundary_center_and_group() {
        for group in [
            crate::StereoGroupKind::Abs,
            crate::StereoGroupKind::Or,
            crate::StereoGroupKind::And,
        ] {
            let mut doc = MolBuilder::new();
            let [center, f, cl, br] = atoms(&mut doc, [6, 9, 17, 35]);
            place(&mut doc, f, PointPt::new(0., 1.));
            place(&mut doc, cl, PointPt::new(-1., -1.));
            place(&mut doc, br, PointPt::new(1., -1.));
            doc.add_stereo_group(crate::StereoGroup::new(group, 1, vec![center]));
            let wedge = edge(&mut doc, center, f, BondOrder::Single);
            doc.bond_mut(wedge).unwrap().stereo = BondStereo::Down;
            for id in [cl, br] {
                edge(&mut doc, center, id, BondOrder::Single);
            }
            let doc = doc.clone().build().unwrap();
            let before = LayoutPerception::for_stereo(&doc);
            assert!(matches!(
                before.stereo.atom_descriptor(center),
                Some(Tetra::R | Tetra::S)
            ));
            let mut result = LayoutResult {
                positions: [
                    (br, doc.atoms()[cl].position.unwrap()),
                    (cl, doc.atoms()[br].position.unwrap()),
                ]
                .into(),
                ..Default::default()
            };
            preserve(&doc, &before, &mut result).unwrap();
            assert_eq!(result.positions.len(), 2);
            assert_eq!(result.bond_stereo[&wedge].stereo, BondStereo::Up);
            let doc = result.apply_to(&doc).unwrap();
            assert_eq!(
                LayoutPerception::for_stereo(&doc).stereo.tetrahedral,
                before.stereo.tetrahedral
            );
            assert_eq!(doc.stereo_groups()[0].kind, group);
        }
    }

    #[test]
    fn preserves_either_and_perspective_on_a_fixed_boundary() {
        let mut doc = MolBuilder::new();
        let [center, f, cl, br] = atoms(&mut doc, [6, 9, 17, 35]);
        place(&mut doc, f, PointPt::new(0., 1.));
        place(&mut doc, cl, PointPt::new(-1., -1.));
        place(&mut doc, br, PointPt::new(1., -1.));
        let f_edge = edge(&mut doc, center, f, BondOrder::Single);
        let cl_edge = edge(&mut doc, center, cl, BondOrder::Single);
        edge(&mut doc, center, br, BondOrder::Single);
        doc.bond_mut(f_edge).unwrap().stereo = BondStereo::Either;
        for stereo in [BondStereo::PerspectiveBold, BondStereo::PerspectiveHashed] {
            doc.bond_mut(cl_edge).unwrap().stereo = stereo;
            let doc = doc.clone().build().unwrap();
            let before = LayoutPerception::for_stereo(&doc);
            assert_eq!(before.stereo.atom_descriptor(center), Some(Tetra::Either));
            let mut result = LayoutResult {
                positions: [(br, PointPt::new(2., 1.))].into(),
                ..Default::default()
            };
            preserve(&doc, &before, &mut result).unwrap();
            assert!(result.bond_stereo.is_empty());
        }
    }

    #[test]
    fn replaces_newly_ambiguous_wedge_even_when_cip_parity_matches() {
        let mut doc = MolBuilder::new();
        let [center, f, cl, br, i] = atoms(&mut doc, [6, 9, 17, 35, 53]);
        let direction = |deg: f64| Vec2Pt::from_angle(deg.to_radians()).to_point();
        for (id, angle) in [(f, 180.), (cl, 270.), (br, 0.), (i, 90.)] {
            place(&mut doc, id, direction(angle));
            let b = edge(&mut doc, center, id, BondOrder::Single);
            if id == f {
                doc.bond_mut(b).unwrap().stereo = BondStereo::Up;
            }
        }
        let doc = doc.clone().build().unwrap();
        let before = LayoutPerception::for_stereo(&doc);
        assert!(!ambiguous_tetra(&before, center));
        let mut result = LayoutResult {
            positions: [(cl, direction(-45.)), (i, direction(45.))].into(),
            ..Default::default()
        };
        let trial = result.apply_to(&doc).unwrap();
        let conflicted = LayoutPerception::for_stereo(&trial);
        assert_eq!(
            before.stereo.atom_descriptor(center),
            conflicted.stereo.atom_descriptor(center)
        );
        assert!(ambiguous_tetra(&conflicted, center));
        preserve(&doc, &before, &mut result).unwrap();
        let doc = result.apply_to(&doc).unwrap();
        let after = LayoutPerception::for_stereo(&doc);
        assert_eq!(before.stereo.tetrahedral, after.stereo.tetrahedral);
        assert!(!ambiguous_tetra(&after, center));
    }

    #[test]
    fn reflected_allene_reassigns_terminal_wedge_for_each_axial_configuration() {
        for stereo in [BondStereo::Up, BondStereo::Down] {
            let mut doc = MolBuilder::new();
            let ids = atoms(&mut doc, [6, 6, 6, 17, 17]);
            for (id, (x, y)) in
                ids.into_iter()
                    .zip([(0., 0.), (1., 0.), (2., 0.), (-1., 1.), (3., -1.)])
            {
                place(&mut doc, id, PointPt::new(x, y));
            }
            let [a, center, b, cl1, cl2] = ids;
            edge(&mut doc, a, center, BondOrder::Double);
            edge(&mut doc, center, b, BondOrder::Double);
            edge(&mut doc, b, cl2, BondOrder::Single);
            let mark = edge(&mut doc, a, cl1, BondOrder::Single);
            doc.bond_mut(mark).unwrap().stereo = stereo;
            mirror_and_verify(&doc.build().unwrap(), mark);
        }
    }

    #[test]
    fn reflected_biaryl_reassigns_ortho_wedge() {
        let mut doc = MolBuilder::new();
        let rings = [atoms(&mut doc, [6; 6]), atoms(&mut doc, [6; 6])];
        let mut marks = Vec::new();
        for (end, ring) in rings.iter().enumerate() {
            let sign = if end == 0 { 1. } else { -1. };
            for i in 0..6 {
                let angle = i as f64 * std::f64::consts::TAU / 6.;
                place(
                    &mut doc,
                    ring[i],
                    PointPt::new(2. * end as f64 + sign * (angle.cos() - 1.), angle.sin()),
                );
                let id = edge(
                    &mut doc,
                    ring[i],
                    ring[(i + 1) % 6],
                    if i % 2 == 0 {
                        BondOrder::Single
                    } else {
                        BondOrder::Double
                    },
                );
                if i == 0 {
                    marks.push(id);
                }
            }
            let f = atoms(&mut doc, [9])[0];
            place(&mut doc, f, PointPt::new(2. * end as f64, 2.));
            edge(&mut doc, ring[1], f, BondOrder::Single);
        }
        edge(&mut doc, rings[0][0], rings[1][0], BondOrder::Single);
        doc.bond_mut(marks[0]).unwrap().stereo = BondStereo::Up;
        mirror_and_verify(&doc.build().unwrap(), marks[0]);
    }

    #[test]
    fn restores_sequence_cis_and_trans_without_moving_fixed_arms() {
        // The two chloroethyl arms on the right alkene carbon differ only
        // in configuration. Reversing the methyl on the left exchanges z/e.
        for side in [-1., 1.] {
            let mut doc = MolBuilder::new();
            let ids = atoms(&mut doc, [6, 6, 6, 6, 17, 6, 6, 6, 17]);
            let coords = [
                (-2., side),
                (-1., 0.),
                (1., 0.),
                (2., 1.),
                (1.5, 2.),
                (3., 1.),
                (2., -1.),
                (3., -1.),
                (1.5, -2.),
            ];
            for (id, (x, y)) in ids.into_iter().zip(coords) {
                place(&mut doc, id, PointPt::new(x, y));
            }
            let axis = edge(&mut doc, ids[1], ids[2], BondOrder::Double);
            for (a, b) in [(0, 1), (2, 3), (2, 6), (3, 4), (3, 5), (6, 7), (6, 8)] {
                let arm = edge(&mut doc, ids[a], ids[b], BondOrder::Single);
                if b == 5 || b == 7 {
                    doc.bond_mut(arm).unwrap().stereo = BondStereo::Down;
                }
            }
            let doc = doc.clone().build().unwrap();
            let before = LayoutPerception::for_stereo(&doc);
            assert!(matches!(
                before.stereo.bond_descriptor(axis),
                Some(Double::SeqCis | Double::SeqTrans)
            ));
            let mut result = LayoutResult {
                positions: [(ids[0], PointPt::new(-2., -side))].into(),
                ..Default::default()
            };
            preserve(&doc, &before, &mut result).unwrap();
            assert_eq!(result.positions, [(ids[0], PointPt::new(-2., side))].into());
            assert!(result.bond_stereo.is_empty());
        }
    }

    #[test]
    fn repairs_macrocyclic_z_with_only_one_movable_ring_corner() {
        let mut doc = MolBuilder::new();
        let cycle = atoms(&mut doc, [6; 8]);
        for i in 0..8 {
            let phi = std::f64::consts::TAU * i as f64 / 8.;
            place(&mut doc, cycle[i], PointPt::new(phi.cos(), phi.sin()));
            edge(
                &mut doc,
                cycle[i],
                cycle[(i + 1) % 8],
                if i == 0 {
                    BondOrder::Double
                } else {
                    BondOrder::Single
                },
            );
        }
        let doc = doc.clone().build().unwrap();
        let before = LayoutPerception::for_stereo(&doc);
        let alkene = doc.bond_between(cycle[0], cycle[1]).unwrap().0;
        assert_eq!(before.stereo.bond_descriptor(alkene), Some(Double::Z));
        let mut flipped = doc.clone();
        reflect(
            &mut flipped,
            BTreeSet::from([cycle[1]]),
            [
                doc.atoms()[cycle[0]].position.unwrap(),
                doc.atoms()[cycle[2]].position.unwrap(),
            ],
        )
        .unwrap();
        assert_eq!(
            LayoutPerception::for_stereo(&flipped)
                .stereo
                .bond_descriptor(alkene),
            Some(Double::E)
        );
        let mut result = LayoutResult {
            positions: [(cycle[1], flipped.atoms()[cycle[1]].position.unwrap())].into(),
            ..Default::default()
        };
        preserve(&doc, &before, &mut result).unwrap();
        assert_eq!(result.positions.len(), 1);
        assert!(
            result.positions[&cycle[1]].distance_to(doc.atoms()[cycle[1]].position.unwrap())
                < 1e-10
        );
    }

    #[test]
    fn invalid_topological_targets_return_errors() {
        let mut doc = MolBuilder::new();
        let [a, b, c, d] = atoms(&mut doc, [6; 4]);
        edge(&mut doc, a, b, BondOrder::Single);
        let axis = edge(&mut doc, b, c, BondOrder::Double);
        edge(&mut doc, c, d, BondOrder::Single);
        let doc = doc.build().unwrap();
        let mut options = LayoutOptions::default();
        options
            .stereo
            .double_bonds
            .insert(axis, DoubleBondTarget::Cis { a: b, b: d });
        assert!(generate_2d_coordinates(&doc, &options).is_err());
        options.stereo.double_bonds.clear();
        options.stereo.tetrahedral.insert(
            b,
            TetrahedralTarget::Parity {
                neighbors: [Some(a), Some(a), Some(c), None],
                clockwise: true,
            },
        );
        assert!(generate_2d_coordinates(&doc, &options).is_err());
    }
}
