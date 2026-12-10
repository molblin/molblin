//! Ring templates and projected cage embeddings (FR-5.2.1.2).
use std::{
    cmp::Reverse,
    collections::{BTreeMap, BTreeSet, VecDeque},
    f64::consts::{FRAC_PI_2, PI, TAU},
};

use crate::{
    PointPt, Vec2Pt,
    rings::{Ring, RingId, RingInfo, RingSystem, RingSystemKind},
};

type Positions = BTreeMap<usize, PointPt>;

fn regular(size: usize, length: f64) -> Vec<PointPt> {
    let angle = PI / size as f64;
    let radius = length / (2.0 * angle.sin());
    (0..size)
        .map(|i| (radius * Vec2Pt::from_angle((2 * i + 1) as f64 * angle - FRAC_PI_2)).to_point())
        .collect()
}

fn ring_at(info: &RingInfo, id: RingId) -> &Ring {
    &info.rings[id.as_usize()]
}

fn neighbors(ring: &Ring, info: &RingInfo) -> BTreeSet<RingId> {
    ring.bonds
        .iter()
        .flat_map(|id| info.bond_rings(*id))
        .copied()
        .filter(|id| *id != ring.id)
        .collect()
}

fn root_priority(ring: &Ring, info: &RingInfo) -> (Reverse<usize>, usize, Reverse<usize>, RingId) {
    let size = ring.atoms.len();
    let preference = match size {
        6 => 0,
        5 => 1,
        _ => 2,
    };
    (
        Reverse(neighbors(ring, info).len()),
        preference,
        Reverse(size),
        ring.id,
    )
}

// Rings in a fused block share edges. Two different blocks can only meet at
// a spiro atom, which leaves one rotational degree of freedom between them.
fn fused_blocks(system: &RingSystem, info: &RingInfo) -> Vec<Vec<RingId>> {
    let mut unseen: BTreeSet<_> = system.rings.iter().copied().collect();
    let mut blocks = Vec::new();
    while let Some(start) = unseen.pop_first() {
        let mut block = vec![start];
        let mut next = 0;
        while next < block.len() {
            for id in neighbors(ring_at(info, block[next]), info) {
                if unseen.remove(&id) {
                    block.push(id);
                }
            }
            next += 1;
        }
        block.sort_by_key(|&id| root_priority(ring_at(info, id), info));
        blocks.push(block);
    }
    blocks
}

fn fit_face(ring: &Ring, positions: &Positions, length: f64) -> Option<Vec<PointPt>> {
    let n = ring.atoms.len();
    let i = (0..n).find(|&i| {
        positions.contains_key(&ring.atoms[i]) && positions.contains_key(&ring.atoms[(i + 1) % n])
    })?;
    let j = (i + 1) % n;
    let a = positions[&ring.atoms[i]];
    let axis = positions[&ring.atoms[j]] - a;
    let template = regular(n, length);
    let origin = template[i];
    let template_axis = (template[j] - origin).angle();
    // Try the two faces of the shared edge. Existing vertices on a peri-fused
    // path constrain the fit. New vertices prefer the unoccupied face.
    [1.0, -1.0]
        .into_iter()
        .map(|sign| {
            let mut score = 0.0;
            let points = template
                .iter()
                .zip(&ring.atoms)
                .map(|(&p, id)| {
                    let local = (p - origin).rotate(-template_axis);
                    let point = a + Vec2Pt::new(local.x, sign * local.y).rotate(axis.angle());
                    if let Some(existing) = positions.get(id) {
                        score += 20.0 * (point.distance_to(*existing) / length).powi(2);
                    } else {
                        for other in positions.values() {
                            let separation = point.distance_to(*other) / length;
                            score += (1.2 - separation).max(0.0).powi(2);
                        }
                    }
                    point
                })
                .collect::<Vec<_>>();
            (score, points)
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, points)| points)
}

fn edges(block: &[RingId], info: &RingInfo) -> BTreeSet<(usize, usize)> {
    let mut edges = BTreeSet::new();
    for &id in block {
        let atoms = &ring_at(info, id).atoms;
        for (&a, &b) in atoms.iter().zip(atoms.iter().cycle().skip(1)) {
            edges.insert((a.min(b), a.max(b)));
        }
    }
    edges
}

// Fix one face at the perimeter and solve the barycentric equations for the
// interior. This gives a planar projection for convex-faced polyhedral cages
// and draws the extra path of a bridged bicycle through the outer polygon.
fn project_cage(block: &[RingId], info: &RingInfo, length: f64) -> Positions {
    let edges = edges(block, info);
    let mut graph: BTreeMap<_, Vec<_>> = BTreeMap::new();
    for &(a, b) in &edges {
        graph.entry(a).or_default().push(b);
        graph.entry(b).or_default().push(a);
    }
    let Some(outer) = block
        .iter()
        .map(|&id| ring_at(info, id))
        .max_by_key(|r| (r.atoms.len(), Reverse(r.id)))
    else {
        return Positions::new();
    };
    let mut positions: Positions = outer
        .atoms
        .iter()
        .copied()
        .zip(regular(outer.atoms.len(), 1.0))
        .collect();
    let interior: Vec<_> = graph
        .keys()
        .filter(|id| !positions.contains_key(id))
        .copied()
        .collect();
    for &id in &interior {
        positions.insert(id, PointPt::ZERO);
    }
    for _ in 0..(32 * graph.len()).clamp(128, 2048) {
        let mut max_move = 0.0_f64;
        for &id in &interior {
            let ns = &graph[&id];
            let mean = ns
                .iter()
                .fold(Vec2Pt::ZERO, |v, n| v + positions[n].to_vec2())
                / ns.len() as f64;
            let point = mean.to_point();
            max_move = max_move.max(positions[&id].distance_to(point));
            positions.insert(id, point);
        }
        if max_move < 1e-9 {
            break;
        }
    }

    // Multiple parallel bridge paths can have identical harmonic positions.
    // Separate these projections reproducibly, leaving the boundary fixed.
    let mut fixed: Vec<_> = outer.atoms.iter().map(|id| positions[id]).collect();
    for id in interior {
        let start = positions[&id];
        let mut point = start;
        let mut step = 0;
        while fixed.iter().any(|q| point.distance_to(*q) < 0.24) {
            step += 1;
            let offset = Vec2Pt::from_angle(step as f64 * 2.399_963_229_728_653);
            point = start + (0.12 * (step as f64).sqrt()) * offset;
        }
        fixed.push(point);
        positions.insert(id, point);
    }
    let mut lengths: Vec<_> = edges
        .iter()
        .map(|(a, b)| positions[a].distance_to(positions[b]))
        .collect();
    lengths.sort_by(f64::total_cmp);
    let median = lengths[(lengths.len() - 1) / 2].midpoint(lengths[lengths.len() / 2]);
    for p in positions.values_mut() {
        *p = (p.to_vec2() * (length / median)).to_point();
    }
    positions
}

// Complete each unplaced arc between fixed endpoints. A mixed-size peri
// junction may have, for example, 108° + 120° already occupied. The remaining
// face must absorb the 12° discrepancy without moving either earlier face.
fn fit_open_arcs(ring: &Ring, positions: &Positions, points: &mut [PointPt]) {
    let n = ring.atoms.len();
    let anchors: Vec<_> = (0..n)
        .filter(|i| positions.contains_key(&ring.atoms[*i]))
        .collect();
    for (&i, &j) in anchors.iter().zip(anchors.iter().cycle().skip(1)) {
        let chord = points[j] - points[i];
        let start = positions[&ring.atoms[i]];
        let actual = positions[&ring.atoms[j]] - start;
        let rotation = actual.angle() - chord.angle();
        let scale = actual.length() / chord.length();
        for offset in 1..(j + n - i) % n {
            let k = (i + offset) % n;
            points[k] = start + (points[k] - points[i]).rotate(rotation) * scale;
        }
    }
}

fn has_bridges(block: &[RingId], info: &RingInfo) -> bool {
    // A pair of faces sharing a path instead of one edge indicates a bridge.
    // A closed polyhedron may share only single edges, but has redundant faces.
    let mut atoms = BTreeSet::new();
    let mut bonds = BTreeSet::new();
    for &id in block {
        let ring = ring_at(info, id);
        atoms.extend(ring.atoms.iter().copied());
        let mut adjacent = BTreeSet::new();
        for &bond in &ring.bonds {
            bonds.insert(bond);
            for &other in info.bond_rings(bond) {
                if other > id && !adjacent.insert(other) {
                    return true;
                }
            }
        }
    }
    block.len() > bonds.len() + 1 - atoms.len()
}

fn embed_block(block: &[RingId], info: &RingInfo, length: f64) -> Positions {
    let root = ring_at(info, block[0]);
    let mut positions: Positions = root
        .atoms
        .iter()
        .copied()
        .zip(regular(root.atoms.len(), length))
        .collect();
    if block.len() == 1 {
        return positions;
    }
    if has_bridges(block, info) {
        return project_cage(block, info, length);
    }
    let mut queue = VecDeque::from([root.id]);
    let mut seen = BTreeSet::from([root.id]);
    while let Some(id) = queue.pop_front() {
        for child in neighbors(ring_at(info, id), info) {
            if !seen.insert(child) {
                continue;
            }
            let ring = ring_at(info, child);
            let Some(mut points) = fit_face(ring, &positions, length) else {
                return project_cage(block, info, length);
            };
            if ring.atoms.iter().zip(&points).any(|(id, p)| {
                positions
                    .get(id)
                    .is_some_and(|q| q.distance_to(*p) > 1e-8 * length)
            }) {
                fit_open_arcs(ring, &positions, &mut points);
            }
            for (&atom, point) in ring.atoms.iter().zip(points) {
                if positions.contains_key(&atom) {
                    continue;
                }
                if positions
                    .values()
                    .any(|q| q.distance_to(point) < 0.18 * length)
                {
                    return project_cage(block, info, length);
                }
                positions.insert(atom, point);
            }
            queue.push_back(child);
        }
    }
    positions
}

fn free_angle(shared: usize, info: &RingInfo, positions: &Positions) -> f64 {
    let mut ns = BTreeSet::new();
    for &id in info.atom_rings(shared) {
        let atoms = &ring_at(info, id).atoms;
        if let Some(i) = atoms.iter().position(|a| *a == shared) {
            ns.extend([
                atoms[(i + 1) % atoms.len()],
                atoms[(i + atoms.len() - 1) % atoms.len()],
            ]);
        }
    }
    let mut angles: Vec<_> = ns
        .iter()
        .filter_map(|id| positions.get(id))
        .map(|&p| (p - positions[&shared]).angle())
        .collect();
    angles.sort_by(f64::total_cmp);
    angles
        .iter()
        .enumerate()
        .map(|(i, &a)| {
            let end = angles.get(i + 1).copied().unwrap_or(angles[0] + TAU);
            (end - a, (a + end) * 0.5)
        })
        .max_by(|a, b| a.0.total_cmp(&b.0))
        .map_or(0.0, |(_, angle)| angle)
}

pub(super) fn embed(system: &RingSystem, info: &RingInfo, length: f64) -> Positions {
    if system.kind == RingSystemKind::Monocyclic {
        return embed_block(&system.rings, info, length);
    }
    let mut blocks = fused_blocks(system, info);
    blocks.sort_by_key(|b| (Reverse(b.len()), root_priority(ring_at(info, b[0]), info)));
    let mut positions = Positions::new();
    while !blocks.is_empty() {
        let (index, shared) = if positions.is_empty() {
            (0, None)
        } else {
            let Some((i, atom)) = blocks.iter().enumerate().find_map(|(i, b)| {
                b.iter()
                    .flat_map(|&id| &ring_at(info, id).atoms)
                    .find(|a| positions.contains_key(a))
                    .map(|&a| (i, a))
            }) else {
                break;
            };
            (i, Some(atom))
        };
        let block = blocks.remove(index);
        let local = embed_block(&block, info, length);
        if let Some(shared) = shared {
            let rotation =
                free_angle(shared, info, &positions) + PI - free_angle(shared, info, &local);
            let pivot = positions[&shared];
            let origin = local[&shared];
            for (atom, p) in local {
                positions
                    .entry(atom)
                    .or_insert_with(|| pivot + (p - origin).rotate(rotation));
            }
        } else {
            positions = local;
        }
    }
    positions
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BondOrder, MolBuilder, Molecule, rings::perceive_rings};
    const LENGTH: f64 = 14.4;
    fn graph(cycles: &[&[usize]]) -> (Molecule, Positions) {
        let mut builder = MolBuilder::new();
        let mut edges = BTreeSet::new();
        for _ in 0..=cycles
            .iter()
            .flat_map(|ring| ring.iter())
            .copied()
            .max()
            .unwrap()
        {
            builder.add_element(6).unwrap();
        }
        for ring in cycles {
            for (&a, &b) in ring.iter().zip(ring.iter().cycle().skip(1)) {
                edges.insert((a.min(b), a.max(b)));
            }
        }
        for (a, b) in edges {
            builder.add_bond_with_order(a, b, BondOrder::Single);
        }
        let molecule = builder.build().unwrap();

        let info = perceive_rings(&molecule);
        assert_eq!(info.ring_systems.len(), 1);
        let positions = embed(&info.ring_systems[0], &info, LENGTH);
        assert_eq!(positions.len(), molecule.atoms().len());
        (molecule, positions)
    }

    fn regular_edges(doc: &Molecule, p: &Positions) {
        for b in doc.bonds().iter() {
            assert!((p[&b.from].distance_to(p[&b.to]) - LENGTH).abs() < 1e-6);
        }
    }

    fn separated(p: &Positions, minimum: f64) {
        for (id, &point) in p {
            for (other, &q) in p.range(..id) {
                assert!(
                    point.distance_to(q) >= minimum,
                    "{id:?}, {other:?} separated by {}",
                    point.distance_to(q)
                );
            }
        }
    }

    #[test]
    fn regular_polygons_have_exact_bonds_and_interior_angles() {
        for size in 3..=8 {
            let cycle: Vec<_> = (0..size).collect();
            let (doc, p) = graph(&[&cycle]);
            regular_edges(&doc, &p);
            for i in 0..size {
                let center = p[&i];
                let a = p[&((i + size - 1) % size)] - center;
                let b = p[&((i + 1) % size)] - center;
                let angle = a.cross(b).abs().atan2(a.dot(b));
                assert!((angle - (PI - TAU / size as f64)).abs() < 1e-8);
            }
        }
    }

    #[test]
    fn ortho_and_peri_fused_faces_retain_regular_bond_lengths() {
        let center: &[usize] = &[0, 1, 2, 3, 4, 5];
        let second: &[usize] = &[0, 1, 6, 7, 8, 9];
        // Naphthalene, anthracene, phenanthrene, indole and pyrene skeletons.
        let fixtures: &[&[&[usize]]] = &[
            &[center, second],
            &[center, second, &[3, 4, 10, 11, 12, 13]],
            &[center, second, &[2, 3, 10, 11, 12, 13]],
            &[center, &[0, 1, 6, 7, 8]],
            &[
                center,
                second,
                &[2, 1, 6, 10, 11, 12],
                &[7, 6, 10, 13, 14, 15],
            ],
        ];
        for cycles in fixtures {
            let (doc, p) = graph(cycles);
            regular_edges(&doc, &p);
            separated(&p, 0.95 * LENGTH);
        }
    }

    #[test]
    fn mixed_face_angles_close_the_remaining_peri_arc() {
        let (doc, p) = graph(&[&[0, 1, 2, 3, 4, 5], &[0, 1, 6, 7, 8], &[2, 1, 6, 9, 10, 11]]);
        separated(&p, 0.85 * LENGTH);
        for b in doc.bonds().iter() {
            assert!((p[&b.from].distance_to(p[&b.to]) / LENGTH - 1.0).abs() < 0.09);
        }
    }

    #[test]
    fn spiro_decane_centroids_lie_on_opposite_bisectors() {
        let pentagon: &[usize] = &[0, 1, 2, 3, 4];
        let hexagon: &[usize] = &[0, 5, 6, 7, 8, 9];
        let (doc, p) = graph(&[pentagon, hexagon]);
        regular_edges(&doc, &p);
        separated(&p, 0.85 * LENGTH);
        let shared = p[&0];
        let bisector = |cycle: &[usize]| {
            cycle
                .iter()
                .fold(Vec2Pt::ZERO, |sum, &id| sum + (p[&id] - shared))
                .normalize()
                .unwrap()
        };
        assert!(bisector(pentagon).dot(bisector(hexagon)) < -0.99999);
    }

    #[test]
    fn bridges_and_cages_separate_vertices_and_normalize_median_bond() {
        // Norbornane and bicyclo[2.2.2]octane each have three independent
        // paths between the bridgeheads; adamantane is a subdivided K4.
        let fixtures: &[&[&[usize]]] = &[
            &[&[0, 1, 2, 3, 4, 5], &[0, 6, 3, 2, 1]],
            &[&[0, 1, 2, 3, 4, 5], &[0, 6, 7, 3, 2, 1]],
            &[
                &[0, 4, 1, 5, 2, 6],
                &[0, 4, 1, 7, 3, 8],
                &[2, 9, 3, 8, 0, 6],
            ],
            &[&[0, 1, 2, 3], &[4, 5, 6, 7], &[0, 1, 5, 4], &[2, 3, 7, 6]],
        ];
        for cycles in fixtures {
            let (doc, p) = graph(cycles);
            separated(&p, 0.22 * LENGTH);
            let mut lengths: Vec<_> = doc
                .bonds()
                .iter()
                .map(|b| p[&b.from].distance_to(p[&b.to]))
                .collect();
            lengths.sort_by(f64::total_cmp);
            let median = lengths[(lengths.len() - 1) / 2].midpoint(lengths[lengths.len() / 2]);
            assert!((median - LENGTH).abs() < 1e-6);
        }
    }
}
