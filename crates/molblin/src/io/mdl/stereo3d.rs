//! Perceive stereo before discarding MDL conformer coordinates (FR-6.2.1.1).

use std::collections::BTreeSet;

use super::{IoWarning, IoWarningCode};
use crate::{
    AtomValence, Bond, BondOrder, BondStereo, ChemError, ChemResult, DoubleBondDescriptor,
    DoubleBondTarget, LayoutOptions, Molecule, TetrahedralTarget, generate_2d_coordinates,
};

type Vector = [f64; 3];
type Positions = [Vector];

fn sub(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] - b[i])
}

fn dot(a: Vector, b: Vector) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: Vector, b: Vector) -> Vector {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit(a: Vector) -> Option<Vector> {
    let length = dot(a, a).sqrt();
    (length > 1e-12).then(|| a.map(|x| x / length))
}

fn tetrahedral(
    molecule: &Molecule,
    positions: &Positions,
    center: usize,
    implicit_h: u8,
) -> Option<TetrahedralTarget> {
    let mut neighbors = [None; 4];
    let mut vectors = [[0.; 3]; 4];
    let mut n = 0;
    for id in molecule
        .incident_bonds(center)
        .filter(|(_, b)| b.order.is_covalent())
        .filter_map(|(_, b)| b.other(center))
    {
        *neighbors.get_mut(n)? = Some(id);
        vectors[n] = unit(sub(positions[id], positions[center]))?;
        n += 1;
    }
    if n == 3 && implicit_h == 1 {
        // A nearly planar three-arm center has no reliable side for H.
        // Normalizing its near-zero resultant would amplify coordinate noise.
        if dot(vectors[0], cross(vectors[1], vectors[2])).abs() < 0.05 {
            return None;
        }
        vectors[3] = unit(std::array::from_fn(|i| {
            -(vectors[0][i] + vectors[1][i] + vectors[2][i])
        }))?;
    } else if n != 4 {
        return None;
    }
    let [a, b, c, d] = vectors;
    let volume = dot(sub(a, d), cross(sub(b, d), sub(c, d)));
    (volume.abs() >= 0.05).then_some(TetrahedralTarget::Parity {
        neighbors,
        clockwise: volume < 0.,
    })
}

fn substituent(
    molecule: &Molecule,
    positions: &Positions,
    bond_index: usize,
    end: usize,
    axis: Vector,
) -> Option<(usize, Vector)> {
    let mut selected = None;
    for id in molecule
        .incident_bonds(end)
        .filter(|(index, b)| *index != bond_index && b.order.is_covalent())
        .filter_map(|(_, b)| b.other(end))
    {
        // Cross products give the same angular comparison as projection onto
        // the plane normal to the axis, without a choice of coordinate basis.
        let normal = cross(axis, unit(sub(positions[id], positions[end]))?);
        if dot(normal, normal) < 1e-6 {
            return None;
        }
        let normal = unit(normal)?;
        if let Some((_, other)) = selected {
            if dot(normal, other) >= 0. {
                return None;
            }
        } else {
            selected = Some((id, normal));
        }
    }
    selected
}

fn alkene(molecule: &Molecule, positions: &Positions, index: usize) -> Option<DoubleBondTarget> {
    let bond = molecule.bond(index)?;
    let axis = unit(sub(positions[bond.to], positions[bond.from]))?;
    let (a, left) = substituent(molecule, positions, index, bond.from, axis)?;
    let (b, right) = substituent(molecule, positions, index, bond.to, axis)?;
    let cosine = dot(left, right);
    if cosine.abs() < 1e-4 {
        return None;
    }
    Some(if cosine > 0. {
        DoubleBondTarget::Cis { a, b }
    } else {
        DoubleBondTarget::Trans { a, b }
    })
}

/// With implicit H, a wedge on the stem of a T leaves the other two bonds
/// collinear. Rounding the coordinates for V2000 can reverse their signed
/// area. Move the wedge to an arm with a nondegenerate in-plane pair.
fn stabilize_wedges(molecule: &mut Molecule, options: &LayoutOptions) -> ChemResult<()> {
    'centers: for &center in options.stereo.tetrahedral.keys() {
        let arms: Vec<_> = molecule
            .incident_bonds(center)
            .filter(|(_, b)| b.order.is_covalent())
            .map(|(i, b)| (i, *b))
            .collect();
        if arms.len() != 3 {
            continue;
        }
        let Some(&(wedge_id, wedge)) = arms.iter().find(|(_, b)| {
            b.from == center && matches!(b.stereo, BondStereo::Up | BondStereo::Down)
        }) else {
            continue;
        };
        let area = |edge: &Bond| {
            let mut directions = arms
                .iter()
                .map(|(_, bond)| bond)
                .filter(|other| **other != *edge)
                .filter_map(|other| {
                    let neighbor = other.other(center)?;
                    (molecule.atom(neighbor)?.position? - molecule.atom(center)?.position?)
                        .normalize()
                });
            Some(directions.next()?.cross(directions.next()?).abs())
        };
        if area(&wedge).is_none_or(|a| a > 1e-3) {
            continue;
        }
        let before = molecule.cip_stereo();
        for &(arm_id, arm) in arms.iter().filter(|(_, b)| {
            b.order == BondOrder::Single
                && b.stereo == BondStereo::None
                && area(b).is_some_and(|a| a > 1e-3)
        }) {
            let Some(to) = arm.other(center) else {
                continue;
            };
            for stereo in [BondStereo::Up, BondStereo::Down] {
                let mut edits = crate::LayoutResult::default();
                edits.bond_stereo.insert(
                    wedge_id,
                    crate::BondStereoAssignment {
                        from: wedge.from,
                        to: wedge.to,
                        stereo: BondStereo::None,
                    },
                );
                edits.bond_stereo.insert(
                    arm_id,
                    crate::BondStereoAssignment {
                        from: center,
                        to,
                        stereo,
                    },
                );
                let trial = edits.apply_to(molecule)?;
                if trial.cip_stereo().tetrahedral == before.tetrahedral {
                    *molecule = trial;
                    continue 'centers;
                }
            }
        }
    }
    Ok(())
}

/// Equal clockwise/counterclockwise ring paths can become distinguishable
/// only once other centers in that same ring have stereo (e.g. inositol).
fn coupled_ring_candidates(molecule: &Molecule, valences: &[AtomValence]) -> BTreeSet<usize> {
    let mut result = BTreeSet::new();
    let symmetry = molecule.symmetry();
    for ring in &molecule.rings().rings {
        let mut substituted = Vec::new();
        for &id in &ring.atoms {
            let atom = &molecule.atoms()[id];
            let valence = valences[id];
            if !matches!(atom.atomic_number(), Some(6 | 14))
                || valence.valence_overflow
                || valence.radical_electrons != 0
                || valence.covalent_bond_order_sum + u16::from(valence.implicit_hydrogens) != 4
                || molecule.incident_bonds(id).any(|(_, b)| {
                    b.order != BondOrder::Single || b.is_query() || b.stereo == BondStereo::Either
                })
            {
                continue;
            }
            // Treat an explicit protium and an implicit H as the same ligand.
            let mut external: Vec<_> = molecule
                .incident_bonds(id)
                .filter(|(i, _)| !ring.bonds.contains(i))
                .filter_map(|(_, b)| b.other(id))
                .map(|neighbor| {
                    let a = &molecule.atoms()[neighbor];
                    if a.atomic_number() == Some(1) && a.isotope.unwrap_or(1) == 1 {
                        None
                    } else {
                        symmetry.symmetry_class(neighbor)
                    }
                })
                .collect();
            external.extend(std::iter::repeat_n(
                None,
                usize::from(valence.implicit_hydrogens),
            ));
            if matches!(external.as_slice(), [a,b] if a != b) {
                substituted.push(id);
            }
        }
        if substituted.len() >= 2 {
            result.extend(substituted);
        }
    }
    result
}

/// Coordinates follow the molecule’s dense atom order.
pub(super) fn perceive(
    molecule: &mut Molecule,
    coords: &[[f64; 3]],
    warnings: &mut Vec<IoWarning>,
    bond_length_pt: f64,
) -> ChemResult<()> {
    if molecule.atom_count() != coords.len() {
        return Err(ChemError::ValidationFailed {
            message: "3D coordinate count differs from MDL atom count".into(),
        });
    }
    let stereo_info = molecule.cip_stereo();
    let valences = molecule.valence();
    let mut options = LayoutOptions::default();
    options.metrics.bond_length_pt = bond_length_pt;
    // The existing chemistry layer establishes distinctness of ligands,
    // implicit valence, and eligibility independently of conformer geometry.
    let mut candidates = coupled_ring_candidates(molecule, &valences);
    candidates.retain(|id| !stereo_info.tetrahedral.contains_key(id));
    for id in candidates
        .iter()
        .chain(stereo_info.tetrahedral.keys())
        .copied()
    {
        if stereo_info.atom_descriptor(id) == Some(crate::TetrahedralDescriptor::Either) {
            continue;
        }
        if let Some(target) = tetrahedral(molecule, coords, id, valences[id].implicit_hydrogens) {
            options.stereo.tetrahedral.insert(id, target);
        }
    }
    for (&id, stereo) in &stereo_info.double_bonds {
        if stereo.descriptor == DoubleBondDescriptor::SmallRingConstrained {
            continue;
        }
        // An indeterminate conformer must not acquire E/Z from the new 2D layout.
        let target = if stereo.descriptor == DoubleBondDescriptor::Either {
            DoubleBondTarget::Either
        } else {
            alkene(molecule, coords, id).unwrap_or_else(|| {
                warnings.push(IoWarning {
                    code: IoWarningCode::ThreeDimensionalPerceptionFallback,
                    message: format!(
                        "marked double bond {id} as either because its 3D geometry is indeterminate"
                    ),
                });
                DoubleBondTarget::Either
            })
        };
        options.stereo.double_bonds.insert(id, target);
    }
    *molecule = generate_2d_coordinates(molecule, &options)?.apply_to(molecule)?;
    // Verify jointly ranked ring centers before retaining their directional
    // bonds. Equivalent branches remain achiral even in a puckered conformer.
    if !candidates.is_empty() {
        let after = molecule.cip_stereo();
        let mut edits = crate::LayoutResult::default();
        for id in candidates {
            if after.tetrahedral.contains_key(&id) {
                continue;
            }
            for (i, b) in molecule.incident_bonds(id).filter(|(_, b)| {
                b.from == id && matches!(b.stereo, BondStereo::Up | BondStereo::Down)
            }) {
                edits.bond_stereo.insert(
                    i,
                    crate::BondStereoAssignment {
                        from: b.from,
                        to: b.to,
                        stereo: BondStereo::None,
                    },
                );
            }
        }
        *molecule = edits.apply_to(molecule)?;
    }
    stabilize_wedges(molecule, &options)
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BondOrder, BondStereo, MolBuilder, TetrahedralDescriptor as Tetra};

    fn star(substituents: &[u8]) -> (Molecule, usize) {
        let mut builder = MolBuilder::new();
        let center = builder.add_element(6).unwrap();
        for &z in substituents {
            let id = builder.add_element(z).unwrap();
            builder.add_bond_with_order(center, id, BondOrder::Single);
        }
        (builder.build().unwrap(), center)
    }

    #[test]
    fn reflected_conformers_with_explicit_or_virtual_hydrogen() {
        // Viewed with H behind the center, I -> Br -> Cl turns clockwise.
        let original = [
            [0.; 3],
            [1., 0., 0.4],
            [-0.5, -0.8, 0.4],
            [-0.5, 0.8, 0.4],
            [0., 0., -1.],
        ];
        for z in [&[53, 35, 17, 1][..], &[53, 35, 17][..]] {
            for (reflection, expected) in [(1., Tetra::R), (-1., Tetra::S)] {
                let (mut doc, center) = star(z);
                let coords = original.map(|[x, y, z]| [reflection * x, y, z]);
                perceive(&mut doc, &coords[..=z.len()], &mut vec![], 14.4).unwrap();
                assert_eq!(doc.cip_stereo().atom_descriptor(center), Some(expected));
            }
        }
    }

    #[test]
    fn planar_and_equivalent_arms_do_not_create_wedges() {
        let coords = [
            [0.; 3],
            [1., 0., 0.],
            [0., -1., 0.],
            [-1., 0., 0.],
            [0., 1., 0.],
        ];
        for (substituents, height) in [([9, 17, 35, 53], 0.), ([9, 17, 35, 35], 1.)] {
            let (mut doc, _) = star(&substituents);
            let mut coords = coords;
            coords[1][2] = height;
            perceive(&mut doc, &coords, &mut vec![], 14.4).unwrap();
            assert!(doc.bonds().iter().all(|b| b.stereo == BondStereo::None));
        }
    }

    #[test]
    fn nearly_planar_implicit_hydrogen_does_not_amplify_coordinate_noise() {
        let (mut doc, _) = star(&[53, 35, 17]);
        let coords = [
            [0.; 3],
            [1., 0., 0.001],
            [-0.5, -0.866, 0.001],
            [-0.5, 0.866, 0.001],
        ];
        perceive(&mut doc, &coords, &mut vec![], 14.4).unwrap();
        assert!(doc.bonds().iter().all(|b| b.stereo == BondStereo::None));
    }

    #[test]
    fn small_ring_is_constrained_and_large_ring_preserves_trans() {
        for (n, expected) in [
            (7, DoubleBondDescriptor::SmallRingConstrained),
            (8, DoubleBondDescriptor::E),
        ] {
            let mut builder = MolBuilder::new();
            for _ in 0..n {
                builder.add_element(6).unwrap();
            }
            let axis = builder.add_bond_with_order(0, 1, BondOrder::Double);
            for i in 1..n {
                builder.add_bond_with_order(i, (i + 1) % n, BondOrder::Single);
            }
            let mut doc = builder.build().unwrap();
            let mut coords = vec![[0.; 3]; n];
            coords[1] = [0., 0., 1.];
            coords[2] = [1., 0., 1.5];
            coords[n - 1] = [-1., 0., -0.5];
            perceive(&mut doc, &coords, &mut vec![], 14.4).unwrap();
            assert_eq!(doc.cip_stereo().bond_descriptor(axis), Some(expected));
        }
    }

    #[test]
    fn alkene_perpendicular_to_drawing_plane_preserves_configuration() {
        for (side, expected) in [
            (1.0_f64, DoubleBondDescriptor::Z),
            (-1., DoubleBondDescriptor::E),
            (0., DoubleBondDescriptor::Either),
        ] {
            let mut builder = MolBuilder::new();
            for z in [9, 6, 6, 17] {
                builder.add_element(z).unwrap();
            }
            builder.add_bond_with_order(0, 1, BondOrder::Single);
            let axis = builder.add_bond_with_order(1, 2, BondOrder::Double);
            builder.add_bond_with_order(2, 3, BondOrder::Single);
            let mut doc = builder.build().unwrap();
            let coords = [
                [1., 0., -0.5],
                [0.; 3],
                [0., 0., 1.],
                [side, 1. - side.abs(), 1.5],
            ];
            perceive(&mut doc, &coords, &mut vec![], 14.4).unwrap();
            assert_eq!(doc.cip_stereo().bond_descriptor(axis), Some(expected));
        }
    }
}
