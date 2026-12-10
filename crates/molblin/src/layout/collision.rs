//! Geometric collision constraints for 2D cleanup (FR-5.2.1.2).
use super::Context;
use crate::{BondOrder, PointPt, Vec2Pt};
use std::collections::{BTreeMap, BTreeSet};

struct Vertex {
    id: usize,
    half: Vec2Pt,
    fixed: bool,
}

struct Edge {
    a: usize,
    b: usize,
    rotatable: bool,
    double: bool,
}

struct Scene {
    vertices: Vec<Vertex>,
    edges: Vec<Edge>,
    neighbors: Vec<BTreeSet<usize>>,
    length: f64,
}

impl Scene {
    fn new(
        ctx: &Context<'_>,
        positions: &BTreeMap<usize, PointPt>,
        fixed: &BTreeSet<usize>,
    ) -> Self {
        let mut vertices = Vec::with_capacity(positions.len());
        let mut indices = BTreeMap::new();
        for &id in positions.keys() {
            let (w, h) = ctx.bounds[&id];
            indices.insert(id, vertices.len());
            vertices.push(Vertex {
                id,
                half: Vec2Pt::new(w * 0.5, h * 0.5),
                fixed: fixed.contains(&id),
            });
        }
        let mut neighbors = vec![BTreeSet::new(); vertices.len()];
        let mut edges = Vec::new();
        for (id, bond) in ctx
            .molecule
            .bonds()
            .iter()
            .enumerate()
            .filter(|(_, b)| b.order.is_covalent() || b.order.is_dative())
        {
            let (Some(&a), Some(&b)) = (indices.get(&bond.from), indices.get(&bond.to)) else {
                continue;
            };
            neighbors[a].insert(b);
            neighbors[b].insert(a);
            edges.push(Edge {
                a,
                b,
                rotatable: bond.order == BondOrder::Single && !ctx.rings.is_bond_in_ring(id),
                double: bond.order == BondOrder::Double,
            });
        }
        Self {
            vertices,
            edges,
            neighbors,
            length: ctx.metrics.bond_length_pt,
        }
    }

    // Preserve the relative sides of every pair of substituents across a
    // double bond, including ring closures. Simultaneously reversing both
    // sides leaves the descriptor unchanged.
    fn alkene_sides(&self, p: &[PointPt]) -> Vec<i8> {
        let mut sides = Vec::new();
        let epsilon = self.length * self.length * 1e-8;
        for e in self.edges.iter().filter(|e| e.double) {
            let axis = p[e.b] - p[e.a];
            for &i in self.neighbors[e.a].iter().filter(|&&i| i != e.b) {
                for &j in self.neighbors[e.b].iter().filter(|&&j| j != e.a) {
                    let side = |v| {
                        let cross = axis.cross(v);
                        if cross > epsilon {
                            1
                        } else if cross < -epsilon {
                            -1
                        } else {
                            0
                        }
                    };
                    sides.push(side(p[i] - p[e.a]) * side(p[j] - p[e.b]));
                }
            }
        }
        sides
    }

    fn valid(&self, p: &[PointPt], constraints: &[i8]) -> bool {
        constraints.is_empty()
            || self
                .alkene_sides(p)
                .iter()
                .zip(constraints)
                .all(|(s, target)| *target == 0 || s == target)
    }

    // Report a separating translation and its barycentric distribution.
    // The same contacts drive the rigid search and the final projection.
    fn contacts(&self, p: &[PointPt], mut report: impl FnMut(Vec2Pt, &[(usize, f64)], f64)) {
        let l = self.length;
        for (a, &pa) in p.iter().enumerate() {
            for (b, &pb) in p[..a].iter().enumerate() {
                let delta = pa - pb;
                let threshold = if self.neighbors[a].contains(&b) {
                    0.25
                } else {
                    0.45
                } * l;
                let d = delta.length();
                if d < threshold {
                    report(
                        delta.normalize().unwrap_or(Vec2Pt::X) * (threshold - d),
                        &[(a, 1.), (b, -1.)],
                        5.,
                    );
                }
                let half = self.vertices[a].half + self.vertices[b].half;
                let dx = half.x - delta.x.abs();
                let dy = half.y - delta.y.abs();
                if dx > 0. && dy > 0. {
                    let push = if dx < dy {
                        Vec2Pt::X * dx.copysign(delta.x)
                    } else {
                        Vec2Pt::Y * dy.copysign(delta.y)
                    };
                    report(push, &[(a, 1.), (b, -1.)], 1.);
                }
            }
        }
        for (k, edge) in self.edges.iter().enumerate() {
            let (a, b) = (edge.a, edge.b);
            let axis = p[b] - p[a];
            let Some(unit) = axis.normalize() else {
                continue;
            };
            for (i, &center) in p.iter().enumerate() {
                if i == a || i == b {
                    continue;
                }
                let t = ((center - p[a]).dot(axis) / axis.length_squared()).clamp(0., 1.);
                let delta = center - p[a].lerp(p[b], t);
                let weights = [(i, 1.), (a, t - 1.), (b, -t)];
                let d = delta.length();
                if d < 0.25 * l {
                    report(
                        delta.normalize().unwrap_or(unit.perp()) * (0.25 * l - d),
                        &weights,
                        4.,
                    );
                }
                let half = self.vertices[i].half;
                if half.x > 0. && half.y > 0. {
                    let mut push = None;
                    // Separating axes for an axis-aligned rectangle and a segment.
                    for normal in [Vec2Pt::X, Vec2Pt::Y, unit.perp()] {
                        let radius = half.x * normal.x.abs() + half.y * normal.y.abs();
                        let x = (p[a] - center).dot(normal);
                        let y = (p[b] - center).dot(normal);
                        let positive = x.max(y) + radius;
                        let negative = radius - x.min(y);
                        if positive <= 0. || negative <= 0. {
                            push = None;
                            break;
                        }
                        let offset = if positive < negative {
                            positive
                        } else {
                            -negative
                        };
                        if push.is_none_or(|v: Vec2Pt| offset.abs() < v.length()) {
                            push = Some(normal * offset);
                        }
                    }
                    if let Some(v) = push {
                        report(v, &weights, 1.);
                    }
                }
            }
            for other in &self.edges[..k] {
                let (c, d) = (other.a, other.b);
                if [a, b].contains(&c) || [a, b].contains(&d) {
                    continue;
                }
                let cd = p[d] - p[c];
                let side_c = unit.cross(p[c] - p[a]);
                let side_d = unit.cross(p[d] - p[a]);
                let Some(other_unit) = cd.normalize() else {
                    continue;
                };
                let side_a = other_unit.cross(p[a] - p[c]);
                let side_b = other_unit.cross(p[b] - p[c]);
                if side_c * side_d < 0. && side_a * side_b < 0. {
                    let candidates = [
                        (c, a, b, side_c, unit),
                        (d, a, b, side_d, unit),
                        (a, c, d, side_a, other_unit),
                        (b, c, d, side_b, other_unit),
                    ];
                    let mut best = None;
                    for (i, j, h, dist, direction) in candidates {
                        let t =
                            ((p[i] - p[j]).dot(direction) / p[h].distance_to(p[j])).clamp(0., 1.);
                        let weights = [(i, 1.), (j, t - 1.), (h, -t)];
                        if weights
                            .iter()
                            .all(|&(n, w)| self.vertices[n].fixed || w == 0.)
                        {
                            continue;
                        }
                        if best
                            .as_ref()
                            .is_none_or(|(old, _, _): &(f64, Vec2Pt, _)| dist.abs() < *old)
                        {
                            best = Some((
                                dist.abs(),
                                -direction.perp() * (dist + (0.26 * l).copysign(dist)),
                                weights,
                            ));
                        }
                    }
                    if let Some((_, v, w)) = best {
                        report(v, &w, 12.);
                    }
                }
            }
        }
    }

    fn cost(&self, p: &[PointPt]) -> f64 {
        let mut score = 0.;
        self.contacts(p, |v, weights, priority| {
            if weights
                .iter()
                .any(|&(id, w)| !self.vertices[id].fixed && w != 0.)
            {
                score += priority * v.length_squared();
            }
        });
        score
    }

    fn branch(&self, start: usize, root: usize) -> Option<Vec<usize>> {
        let mut seen = BTreeSet::from([start]);
        let mut pending = vec![start];
        while let Some(id) = pending.pop() {
            if self.vertices[id].fixed {
                return None;
            }
            for &n in &self.neighbors[id] {
                if id == start && n == root {
                    continue;
                }
                if n == root {
                    return None;
                }
                if seen.insert(n) {
                    pending.push(n);
                }
            }
        }
        Some(seen.into_iter().collect())
    }

    fn rigid_search(
        &self,
        p: &mut Vec<PointPt>,
        constraints: &[i8],
        reflect: bool,
        mut score: f64,
    ) -> f64 {
        let epsilon = self.length.powi(2) * 1e-14;
        for _ in 0..4 {
            let initial = score;
            for edge in self.edges.iter().filter(|e| {
                // A terminal carbonyl can fan about its trigonal attachment
                // without splitting a ring or any alkene substituent pair.
                e.rotatable
                    || (!reflect
                        && e.double
                        && [(e.a, e.b), (e.b, e.a)].iter().any(|&(end, pivot)| {
                            self.neighbors[end].len() == 1 && self.neighbors[pivot].len() >= 3
                        }))
            }) {
                let mut sides: Vec<_> = [(edge.a, edge.b), (edge.b, edge.a)]
                    .into_iter()
                    .filter_map(|(root, start)| {
                        self.branch(start, root).map(|ids| (ids, root, start))
                    })
                    .collect();
                sides.sort_by_key(|(ids, root, _)| (ids.len(), *root));
                let Some((ids, root, start)) = sides.first() else {
                    continue;
                };
                let origin = p[*root];
                let Some(axis) = (p[*start] - origin).normalize() else {
                    continue;
                };
                let mut best = None;
                let angles: &[f64] = if reflect {
                    &[0.]
                } else {
                    &[
                        15., -15., 30., -30., 60., -60., 90., -90., 120., -120., 180.,
                    ]
                };
                for degrees in angles {
                    let mut candidate = p.clone();
                    for &i in ids {
                        if reflect {
                            if i != *start {
                                candidate[i] -=
                                    axis.perp() * (2. * (p[i] - origin).dot(axis.perp()));
                            }
                        } else {
                            candidate[i] = p[i].rotate_around(origin, degrees.to_radians());
                        }
                    }
                    if !self.valid(&candidate, constraints) {
                        continue;
                    }
                    let trial = self.cost(&candidate);
                    if trial + epsilon < score {
                        score = trial;
                        best = Some(candidate);
                    }
                    if score < epsilon {
                        break;
                    }
                }
                if let Some(candidate) = best {
                    *p = candidate;
                }
                if score < epsilon {
                    return score;
                }
            }
            if score >= initial {
                break;
            }
        }
        score
    }

    fn relax(&self, p: &mut Vec<PointPt>, constraints: &[i8], mut best_score: f64) {
        let mut current = p.clone();
        for iteration in 0..160 {
            // Reduce the spring stiffness as projection proceeds. A long
            // condensed label can require more clearance than a nominal bond.
            let stiffness = 0.12 / (1. + iteration as f64 / 24.);
            let mut forces = vec![Vec2Pt::ZERO; p.len()];
            self.contacts(&current, |push, weights, _| {
                let denom: f64 = weights
                    .iter()
                    .filter(|(i, _)| !self.vertices[*i].fixed)
                    .map(|(_, w)| w * w)
                    .sum();
                if denom > 0. {
                    // A small clearance beyond contact avoids a persistent
                    // overlap at the equilibrium of the bond springs.
                    let push =
                        push + push.normalize().unwrap_or(Vec2Pt::ZERO) * (self.length * 0.04);
                    for &(i, w) in weights {
                        forces[i] += push * (w / denom);
                    }
                }
            });
            for e in &self.edges {
                let delta = current[e.b] - current[e.a];
                let spring = delta.normalize().unwrap_or(Vec2Pt::X)
                    * ((delta.length() - self.length) * stiffness);
                forces[e.a] += spring;
                forces[e.b] -= spring;
            }
            let mut candidate = current.clone();
            for (i, f) in forces.into_iter().enumerate() {
                if !self.vertices[i].fixed {
                    candidate[i] += f * (0.4_f64.min(0.12 * self.length / f.length()));
                }
            }
            for _ in 0..8 {
                if self.valid(&candidate, constraints) {
                    break;
                }
                for (i, q) in candidate.iter_mut().enumerate() {
                    if !self.vertices[i].fixed {
                        *q = q.midpoint(current[i]);
                    }
                }
            }
            if !self.valid(&candidate, constraints) {
                break;
            }
            current = candidate;
            let score = self.cost(&current);
            if score < best_score {
                best_score = score;
                p.clone_from(&current);
                if score == 0. {
                    break;
                }
            }
        }
    }
}

/// Work in local dense indices; the public stable atom IDs determine every tie.
pub(super) fn resolve(
    ctx: &Context<'_>,
    positions: &mut BTreeMap<usize, PointPt>,
    fixed: &BTreeSet<usize>,
) {
    let scene = Scene::new(ctx, positions, fixed);
    let mut p: Vec<_> = positions.values().copied().collect();
    let mut score = scene.cost(&p);
    if score == 0. {
        return;
    }
    let constraints = scene.alkene_sides(&p);
    for reflect in [true, false] {
        score = scene.rigid_search(&mut p, &constraints, reflect, score);
        if score == 0. {
            break;
        }
    }
    if score > 0. {
        scene.relax(&mut p, &constraints, score);
    }
    for (vertex, point) in scene.vertices.iter().zip(p) {
        if !vertex.fixed {
            positions.insert(vertex.id, point);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::layout::context;
    use crate::{Atom, LayoutMetrics, MolBuilder, Molecule};
    fn drawing(points: &[(f64, f64)], edges: &[(usize, usize)]) -> (Molecule, Vec<usize>) {
        let mut builder = MolBuilder::new();
        let ids = points
            .iter()
            .map(|&(x, y)| {
                builder.add_atom(Atom::new(6).unwrap().with_position(PointPt::new(x, y)))
            })
            .collect();
        for &(a, b) in edges {
            builder.add_bond_with_order(a, b, BondOrder::Single);
        }
        (builder.build().unwrap(), ids)
    }
    fn clear(doc: &Molecule, fixed: &[usize]) -> BTreeMap<usize, PointPt> {
        let topology = doc.components();
        let rings = doc.rings();
        let metrics = LayoutMetrics::default();
        let ctx = context(doc, &metrics, &rings, &topology);

        let fixed = fixed.iter().copied().collect();
        let input: BTreeMap<_, _> = doc
            .atoms()
            .iter()
            .enumerate()
            .map(|(id, a)| (id, a.position.unwrap()))
            .collect();
        let scene = Scene::new(&ctx, &input, &fixed);
        let cost = |p: &BTreeMap<_, _>| scene.cost(&p.values().copied().collect::<Vec<_>>());
        assert!(cost(&input) > 0.);
        let mut result = input.clone();
        resolve(&ctx, &mut result, &fixed);
        assert_eq!(cost(&result), 0., "unresolved positions {result:?}");
        let mut repeat = input.clone();
        resolve(&ctx, &mut repeat, &fixed);
        for (&id, point) in &result {
            for expected in [Some(repeat[&id]), fixed.contains(&id).then_some(input[&id])]
                .into_iter()
                .flatten()
            {
                assert_eq!(
                    (point.x.to_bits(), point.y.to_bits()),
                    (expected.x.to_bits(), expected.y.to_bits())
                );
            }
        }
        result
    }

    #[test]
    fn coincident_nonbonded_atoms_and_atom_on_fixed_bond_move_apart() {
        let (doc, ids) = drawing(&[(-10., 0.), (10., 0.), (-0., 0.), (-0., 0.)], &[(0, 1)]);
        clear(&doc, &ids[..2]);
    }

    #[test]
    fn substituent_fans_away_from_coincident_fixed_substituent() {
        let length = crate::LayoutMetrics::default().bond_length_pt;
        let (doc, ids) = drawing(&[(0., 0.), (length, 0.), (length, 0.)], &[(0, 1), (0, 2)]);
        let p = clear(&doc, &ids[..2]);
        assert!(p[&ids[1]].distance_to(p[&ids[2]]) >= 0.45 * length);
        assert!((p[&ids[0]].distance_to(p[&ids[2]]) - length).abs() < 1e-9);
    }

    #[test]
    fn crossed_chain_reflects_without_changing_bond_lengths() {
        let (doc, ids) = drawing(
            &[(-7., 7.), (7., -7.), (-7., -7.), (7., 7.)],
            &[(0, 1), (1, 2), (2, 3)],
        );
        let p = clear(&doc, &ids[2..]);
        for e in doc.bonds() {
            assert!(
                (doc.atoms()[e.from]
                    .position
                    .unwrap()
                    .distance_to(doc.atoms()[e.to].position.unwrap())
                    - p[&e.from].distance_to(p[&e.to]))
                .abs()
                    < 1e-9
            );
        }
    }

    #[test]
    fn terminal_carbonyl_fans_around_a_fixed_bridge() {
        let (doc, ids) = drawing(
            &[
                (0., 0.),
                (14.4, 0.),
                (-7.2, 12.),
                (-7.2, -12.),
                (8., -3.),
                (8., 3.),
            ],
            &[(0, 2), (0, 3), (4, 5)],
        );
        let mut builder = doc.to_builder();
        builder.add_bond_with_order(ids[0], ids[1], BondOrder::Double);
        let doc = builder.build().unwrap();
        let mut fixed = ids.clone();
        fixed.remove(1);
        let points = clear(&doc, &fixed);
        assert!((points[&ids[0]].distance_to(points[&ids[1]]) - 14.4).abs() < 1e-9);
    }
}
