//! Grow the component skeleton from a heavy-atom diameter or a rigid ring system.
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::f64::consts::{PI, TAU};

use super::{Context, rings};
use crate::{PointPt, RectPt, RingSystem, Vec2Pt};

type Positions = BTreeMap<usize, PointPt>;

fn neighbors<'a>(ctx: &'a Context<'_>, id: usize) -> &'a [usize] {
    ctx.adj.get(&id).map_or(&[], Vec::as_slice)
}

/// Two breadth-first sweeps give a diameter of a tree. Keep hydrogen off the
/// backbone unless the entire fragment is hydrogen.
fn backbone(ctx: &Context<'_>, atoms: &BTreeSet<usize>) -> Vec<usize> {
    let heavy = |id: usize| ctx.molecule.atoms()[id].atomic_number() != Some(1);
    let start = atoms.iter().copied().find(|&id| heavy(id));
    let heavy_only = start.is_some();
    let sweep = |root| {
        let mut queue = VecDeque::from([(root, 0)]);
        let mut parent = BTreeMap::from([(root, root)]);
        let mut farthest = (0, Reverse(root));
        while let Some((id, distance)) = queue.pop_front() {
            farthest = farthest.max((distance, Reverse(id)));
            for &next in neighbors(ctx, id) {
                if (!heavy_only || heavy(next))
                    && let std::collections::btree_map::Entry::Vacant(e) = parent.entry(next)
                {
                    e.insert(id);
                    queue.push_back((next, distance + 1));
                }
            }
        }
        (farthest.1.0, parent)
    };
    let Some(root) = start.or_else(|| atoms.first().copied()) else {
        return Vec::new();
    };
    let (first, _) = sweep(root);
    let (last, parent) = sweep(first);
    let mut path = vec![last];
    let mut current = last;
    while current != first {
        current = parent[&current];
        path.push(current);
    }
    if first < last {
        path.reverse();
    }
    path
}

fn turn(ctx: &Context<'_>, id: usize) -> f64 {
    let degree = neighbors(ctx, id).len();
    if ctx.linear.contains(&id) {
        0.0
    } else if degree >= 4 {
        // Space degree-4+ centers evenly around the circle (90°, 72°, 60°, ...).
        PI - TAU / degree as f64
    } else {
        PI - ctx.metrics.chain_angle_deg.to_radians()
    }
}

fn label_box(ctx: &Context<'_>, id: usize, p: PointPt) -> RectPt {
    let (width, height) = ctx.bounds[&id];
    RectPt::from_center_size(p, width, height)
}

fn extend(ctx: &Context<'_>, placed: &Positions, from: usize, angle: f64) -> PointPt {
    placed[&from] + Vec2Pt::from_angle(angle) * ctx.metrics.bond_length_pt
}

fn place_chain(ctx: &Context<'_>, atoms: &BTreeSet<usize>) -> Positions {
    let path = backbone(ctx, atoms);
    let Some(&first) = path.first() else {
        return Positions::new();
    };
    let mut placed = BTreeMap::from([(first, PointPt::ZERO)]);
    let first_turn = path
        .iter()
        .skip(1)
        .take(path.len().saturating_sub(2))
        .map(|&id| turn(ctx, id))
        .find(|&a| a != 0.0)
        .unwrap_or(0.0);
    let mut angle = first_turn / 2.0;
    let mut sign = -1.0;
    for (index, pair) in path.windows(2).enumerate() {
        if index > 0 {
            let change = turn(ctx, pair[0]);
            if change != 0.0 {
                angle += sign * change;
                sign = -sign;
            }
        }
        let next = extend(ctx, &placed, pair[0], angle);
        placed.insert(pair[1], next);
    }
    placed
}

fn largest_gap(mut angles: Vec<f64>) -> (f64, f64) {
    if angles.is_empty() {
        return (0.0, TAU);
    }
    angles.sort_by(f64::total_cmp);
    let mut best = (
        *angles.last().unwrap_or(&0.0),
        angles[0] + TAU - angles[angles.len() - 1],
    );
    for pair in angles.windows(2) {
        let gap = pair[1] - pair[0];
        if gap > best.1 {
            best = (pair[0], gap);
        }
    }
    best
}

fn occupied(ctx: &Context<'_>, placed: &Positions, id: usize) -> Vec<f64> {
    neighbors(ctx, id)
        .iter()
        .filter_map(|a| placed.get(a))
        .map(|&p| (p - placed[&id]).angle())
        .collect()
}

fn directions(ctx: &Context<'_>, placed: &Positions, id: usize, count: usize) -> Vec<f64> {
    let occupied = occupied(ctx, placed, id);
    if let [back] = occupied[..] {
        let forward = back + PI;
        let bend = turn(ctx, id);
        if count == 1 {
            // Pick the less congested side. On a side chain this alternates
            // successive turns because folding back approaches its grandparent.
            let clearance = |angle| {
                let p = placed[&id] + Vec2Pt::from_angle(angle) * ctx.metrics.bond_length_pt;
                placed
                    .iter()
                    .filter(|(a, _)| **a != id && !neighbors(ctx, id).contains(a))
                    .map(|(_, &q)| q.distance_squared_to(p))
                    .fold(f64::INFINITY, f64::min)
            };
            let a = forward - bend;
            let b = forward + bend;
            return vec![if clearance(a) >= clearance(b) { a } else { b }];
        }
        if count == 2 {
            return vec![forward - bend, forward + bend];
        }
    }
    let (start, gap) = largest_gap(occupied);
    (1..=count)
        .map(|i| start + gap * i as f64 / (count + 1) as f64)
        .collect()
}

fn embed_fragment(ctx: &Context<'_>, atoms: &BTreeSet<usize>) -> Positions {
    let systems: Vec<_> = ctx
        .rings
        .ring_systems
        .iter()
        .filter(|s| s.atoms.first().is_some_and(|a| atoms.contains(a)))
        .collect();
    let owner: BTreeMap<usize, &RingSystem> = systems
        .iter()
        .flat_map(|&s| s.atoms.iter().map(move |&id| (id, s)))
        .collect();
    let mut placed = match systems
        .iter()
        .max_by_key(|s| (s.atoms.len(), s.rings.len(), Reverse(s.atoms.first())))
    {
        Some(root) => rings::embed(root, ctx.rings, ctx.metrics.bond_length_pt),
        None => place_chain(ctx, atoms),
    };
    let mut queue: VecDeque<_> = placed.keys().copied().collect();
    while let Some(id) = queue.pop_front() {
        let children: Vec<_> = neighbors(ctx, id)
            .iter()
            .copied()
            .filter(|a| !placed.contains_key(a))
            .collect();
        if children.is_empty() {
            continue;
        }
        let angles = directions(ctx, &placed, id, children.len());
        for (child, angle) in children.into_iter().zip(angles) {
            // Attaching the first atom can bring an entire ring into scope.
            if placed.contains_key(&child) {
                continue;
            }
            let end = extend(ctx, &placed, id, angle);
            if let Some(system) = owner.get(&child) {
                let drawing = rings::embed(system, ctx.rings, ctx.metrics.bond_length_pt);
                let origin = drawing[&child];
                let (start, gap) = largest_gap(occupied(ctx, &drawing, child));
                let rotation = (end - placed[&id]).angle() + PI - (start + gap / 2.0);
                for (a, p) in drawing {
                    placed.insert(a, end + (p - origin).rotate(rotation));
                    queue.push_back(a);
                }
            } else {
                placed.insert(child, end);
                queue.push_back(child);
            }
        }
    }
    placed
}

/// A multicenter bond joins ordinary layout fragments at a target centroid,
/// not by adding fictitious ring edges or treating its targets as a fan.
pub(super) fn embed(ctx: &Context<'_>, atoms: &[usize]) -> Positions {
    let mut remaining: BTreeSet<_> = atoms.iter().copied().collect();
    let mut drawings = Vec::new();
    while let Some(start) = remaining.pop_first() {
        let mut fragment = BTreeSet::from([start]);
        let mut queue = vec![start];
        while let Some(id) = queue.pop() {
            for &neighbor in neighbors(ctx, id) {
                if remaining.remove(&neighbor) {
                    fragment.insert(neighbor);
                    queue.push(neighbor);
                }
            }
        }
        drawings.push(embed_fragment(ctx, &fragment));
    }
    drawings.sort_by_key(|p| (Reverse(p.len()), p.first_key_value().map(|(&key, _)| key)));
    let mut iter = drawings.into_iter();
    let mut placed = iter.next().unwrap_or_default();
    let mut pending: Vec<_> = iter.collect();
    while !pending.is_empty() {
        let centroid = |points: &Positions, ids: &[usize]| {
            let mut sum = Vec2Pt::ZERO;
            let mut count = 0;
            for id in ids {
                if let Some(p) = points.get(id) {
                    sum += p.to_vec2();
                    count += 1;
                }
            }
            (count > 0).then(|| (sum / f64::from(count)).to_point())
        };
        let connection = pending.iter().enumerate().find_map(|(i, local)| {
            ctx.molecule.multi_center_bonds().iter().find_map(|bond| {
                if let Some(&anchor) = local.get(&bond.anchor) {
                    return centroid(&placed, &bond.targets).map(|target| (i, target, anchor));
                }
                let &anchor = placed.get(&bond.anchor)?;
                centroid(local, &bond.targets).map(|target| (i, anchor, target))
            })
        });
        let (i, fixed, moving) = connection.unwrap_or((0, PointPt::ZERO, PointPt::ZERO));
        let local = pending.remove(i);
        let right = placed
            .iter()
            .map(|(&id, &p)| label_box(ctx, id, p).max.x)
            .fold(f64::NEG_INFINITY, f64::max);
        let left = local
            .iter()
            .map(|(&id, &p)| label_box(ctx, id, p).min.x)
            .fold(f64::INFINITY, f64::min);
        let shift = Vec2Pt::new(
            right - left + ctx.metrics.bond_length_pt,
            fixed.y - moving.y,
        );
        placed.extend(local.into_iter().map(|(id, p)| (id, p + shift)));
    }
    placed
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        BondOrder, LayoutMetrics, LayoutOptions, MolBuilder, Molecule, MultiCenterBond,
        MultiCenterKind, generate_2d_coordinates,
    };
    use std::f64::consts::FRAC_PI_2;
    fn graph(elements: &[u8], edges: &[(usize, usize, BondOrder)]) -> (Molecule, Vec<usize>) {
        let mut builder = MolBuilder::new();
        let ids = elements
            .iter()
            .map(|&z| builder.add_element(z).unwrap())
            .collect();
        for &(a, b, order) in edges {
            builder.add_bond_with_order(a, b, order);
        }
        (builder.build().unwrap(), ids)
    }
    fn layout(doc: &Molecule) -> Positions {
        generate_2d_coordinates(doc, &LayoutOptions::default())
            .unwrap()
            .positions
    }

    fn angle(a: PointPt, b: PointPt, c: PointPt) -> f64 {
        let u = a - b;
        let v = c - b;
        u.cross(v).atan2(u.dot(v)).abs().to_degrees()
    }

    #[test]
    fn octane_zigzags_at_the_requested_angle_and_bond_length() {
        let edges: Vec<_> = (0..7).map(|i| (i, i + 1, BondOrder::Single)).collect();
        let (doc, ids) = graph(&[6; 8], &edges);
        for theta in [110., 120., 125.] {
            let options = LayoutOptions {
                metrics: LayoutMetrics {
                    chain_angle_deg: theta,
                    ..Default::default()
                },
                ..Default::default()
            };
            let p = generate_2d_coordinates(&doc, &options).unwrap().positions;
            for triple in ids.windows(3) {
                assert!((angle(p[&triple[0]], p[&triple[1]], p[&triple[2]]) - theta).abs() < 1e-6);
                assert!((p[&triple[0]].y - p[&triple[2]].y).abs() < 1e-8);
            }
            for pair in ids.windows(2) {
                assert!(p[&pair[0]].x < p[&pair[1]].x);
                assert!(
                    (p[&pair[1]].distance_to(p[&pair[0]])
                        - crate::LayoutMetrics::default().bond_length_pt)
                        .abs()
                        < 1e-6
                );
            }
        }
    }

    #[test]
    fn alkynes_nitriles_and_cumulenes_have_collinear_bonds() {
        use BondOrder::*;
        for (atoms, orders) in [
            (vec![6, 6, 6, 6], vec![Single, Triple, Single]),
            (vec![6, 6, 7], vec![Single, Triple]),
            (vec![6; 3], vec![Double, Double]),
            (vec![7, 6, 8], vec![Double, Double]),
            (vec![8, 6, 8], vec![Double, Double]),
        ] {
            let edges: Vec<_> = orders
                .iter()
                .enumerate()
                .map(|(i, &o)| (i, i + 1, o))
                .collect();
            let (doc, ids) = graph(&atoms, &edges);
            let p = layout(&doc);
            for t in ids.windows(3) {
                assert!((angle(p[&t[0]], p[&t[1]], p[&t[2]]) - 180.).abs() < 1e-6);
            }
        }
    }

    #[test]
    fn quaternary_centers_fan_substituents_into_four_quadrants() {
        let edges: Vec<_> = (1..5).map(|i| (0, i, BondOrder::Single)).collect();
        let (doc, ids) = graph(&[6, 9, 9, 9, 6], &edges);
        let p = layout(&doc);
        let mut rays: Vec<_> = ids[1..]
            .iter()
            .map(|id| (p[id] - p[&ids[0]]).angle())
            .collect();
        rays.sort_by(f64::total_cmp);
        for pair in rays.windows(2) {
            assert!((pair[1] - pair[0] - FRAC_PI_2).abs() < 1e-8);
        }
    }

    #[test]
    fn linked_ring_systems_face_the_linker_at_both_attachment_atoms() {
        let mut edges: Vec<_> = (0..6)
            .flat_map(|i| {
                [
                    (i, (i + 1) % 6, BondOrder::Single),
                    (i + 6, 6 + (i + 1) % 6, BondOrder::Single),
                ]
            })
            .collect();
        edges.push((3, 10, BondOrder::Single));
        let (doc, ids) = graph(&[6; 12], &edges);
        let p = layout(&doc);
        for (a, b) in [(3, 10), (10, 3)] {
            let offset = a / 6 * 6;
            let center = ids[offset..offset + 6]
                .iter()
                .fold(Vec2Pt::ZERO, |sum, id| sum + p[id].to_vec2())
                / 6.;
            let outward = p[&ids[a]].to_vec2() - center;
            let bond = p[&ids[b]] - p[&ids[a]];
            assert!(bond.dot(outward) > 0.);
            assert!(bond.cross(outward).abs() < 1e-8);
        }
    }

    #[test]
    fn high_coordinate_stars_space_bonds_evenly() {
        for degree in [5usize, 6] {
            let elements = vec![6; degree + 1];
            let edges: Vec<_> = (1..=degree).map(|i| (0, i, BondOrder::Single)).collect();
            let (doc, ids) = graph(&elements, &edges);
            let p = layout(&doc);
            let center = p[&ids[0]];
            let mut angles: Vec<_> = ids[1..].iter().map(|id| (p[id] - center).angle()).collect();
            angles.sort_by(f64::total_cmp);
            let expected = TAU / degree as f64;
            for i in 0..degree {
                let next = if i + 1 < degree {
                    angles[i + 1]
                } else {
                    angles[0] + TAU
                };
                assert!((next - angles[i] - expected).abs() < 1e-8);
            }
        }
    }

    #[test]
    fn dative_bond_connects_a_donor_and_acceptor_at_fixed_length() {
        let (doc, ids) = graph(&[7, 26], &[(0, 1, BondOrder::Dative)]);
        let p = layout(&doc);
        assert!(
            (p[&ids[0]].distance_to(p[&ids[1]]) - crate::LayoutMetrics::default().bond_length_pt)
                .abs()
                < 1e-8
        );
    }

    #[test]
    fn coordination_anchor_sits_outside_its_target_ring() {
        let edges: Vec<_> = (0..5)
            .map(|i| (i, (i + 1) % 5, BondOrder::Single))
            .collect();
        let (doc, ids) = graph(&[6, 6, 6, 6, 6, 26], &edges);
        let mut builder = doc.to_builder();
        builder.add_multi_center_bond(MultiCenterBond::new(
            MultiCenterKind::Coordination,
            ids[5],
            ids[..5].to_vec(),
        ));
        let p = layout(&builder.build().unwrap());
        let l = LayoutMetrics::default().bond_length_pt;
        let centroid = ids[..5]
            .iter()
            .fold(Vec2Pt::ZERO, |sum, id| sum + p[id].to_vec2())
            / 5.;
        assert!((centroid.y - p[&ids[5]].y).abs() < 1e-8);
        assert!(ids[..5].iter().all(|a| p[&ids[5]].x - p[a].x >= 0.99 * l));
    }
}
