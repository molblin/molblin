//! Automated clean-up of molecular drawings (FR-5.2.1).
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{PI, TAU};

use serde::{Deserialize, Serialize};

use super::{
    Context, LayoutMetrics, LayoutPerception, LayoutResult, chains, collision, context, packing,
    stereo,
};
use crate::{
    ChemError, ChemResult, Component, ComponentId, Molecule, PointPt, RectPt, Vec2Pt,
    rings::perceive_rings,
};

type Positions = BTreeMap<usize, PointPt>;

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum CleanUpScope {
    /// Redraw each component in place, packing the molecule if components collide.
    WholeMolecule,
    /// Redraw one component about its original centroid.
    Component(ComponentId),
    /// Redraw the induced fragments while locking every other atom.
    Selection(BTreeSet<usize>),
}

#[derive(Debug, Clone)]
pub struct CleanUpOptions {
    pub metrics: LayoutMetrics,
    pub scope: CleanUpScope,
    pub preserve_stereo: bool,
    pub component_gap_factor: f64,
}

impl Default for CleanUpOptions {
    fn default() -> Self {
        Self {
            metrics: LayoutMetrics::default(),
            scope: CleanUpScope::WholeMolecule,
            preserve_stereo: true,
            component_gap_factor: 2.0,
        }
    }
}

/// Regularize bond lengths and angles in the requested part of the drawing.
pub fn clean_up_2d(molecule: &Molecule, options: &CleanUpOptions) -> ChemResult<LayoutResult> {
    clean_up_2d_with_label_sizes(molecule, options, &BTreeMap::new())
}

/// Clean up coordinates while reserving explicit label extents, in points.
pub fn clean_up_2d_with_label_sizes(
    molecule: &Molecule,
    options: &CleanUpOptions,
    sizes: &BTreeMap<usize, (f64, f64)>,
) -> ChemResult<LayoutResult> {
    let scope = &options.scope;
    let metrics = &options.metrics;
    metrics.validate()?;
    let gap = metrics.bond_length_pt * options.component_gap_factor;
    if !gap.is_finite() || gap <= 0. {
        return Err(ChemError::ValidationFailed {
            message: "component gap must be finite and positive".into(),
        });
    }
    if matches!(scope, CleanUpScope::Selection(ids) if ids.is_empty()) {
        return Ok(LayoutResult::default());
    }
    let before =
        LayoutPerception::compute(molecule, options.preserve_stereo, metrics.bond_length_pt);
    let selected: BTreeSet<_> = match scope {
        CleanUpScope::WholeMolecule => (0..molecule.atom_count()).collect(),
        CleanUpScope::Component(id) => before
            .topology
            .component(*id)
            .ok_or_else(|| ChemError::ValidationFailed {
                message: format!("unknown component {id}"),
            })?
            .atoms
            .iter()
            .copied()
            .collect(),
        CleanUpScope::Selection(ids) => {
            for &id in ids {
                molecule.atom(id).ok_or(ChemError::InvalidAtomIndex {
                    index: id,
                    atom_count: molecule.atom_count(),
                })?;
            }
            ids.iter().copied().collect()
        }
    };
    let mut result = LayoutResult::default();
    if selected.is_empty() {
        return Ok(result);
    }
    let topology = &before.topology;
    let components = &topology.components;
    let rings = perceive_rings(molecule);
    let mut ctx = context(molecule, metrics, &rings, topology);
    ctx.set_label_sizes(sizes)?;
    for component in components {
        if !component.atoms.iter().any(|id| selected.contains(id)) {
            continue;
        }
        let fixed = component
            .atoms
            .iter()
            .copied()
            .filter(|id| !selected.contains(id))
            .collect();
        let mut local = clean_component(&ctx, component, &fixed, &before)?;
        result.positions.append(&mut local.positions);
        result.bond_stereo.append(&mut local.bond_stereo);
    }
    if matches!(scope, CleanUpScope::WholeMolecule) && components.len() > 1 {
        let bounds = |id: usize, point: PointPt| {
            let (width, height) = ctx.bounds[&id];
            RectPt::from_center_size(point, width, height)
        };
        let boxes: Vec<_> = components
            .iter()
            .filter_map(|component| {
                component
                    .atoms
                    .iter()
                    .map(|&id| bounds(id, result.positions[&id]))
                    .reduce(RectPt::union)
            })
            .collect();
        if boxes.iter().enumerate().any(|(i, a)| {
            let padded = a.expand(0.25 * metrics.bond_length_pt);
            boxes[i + 1..].iter().any(|b| padded.intersects(*b))
        }) {
            let authored = molecule
                .atoms()
                .iter()
                .enumerate()
                .map(|(id, atom)| bounds(id, atom.position.unwrap_or(PointPt::ZERO)))
                .reduce(RectPt::union);
            packing::pack(&ctx, components, gap, &mut result.positions);
            let packed = result
                .positions
                .iter()
                .map(|(&id, &point)| bounds(id, point))
                .reduce(RectPt::union);
            if let (Some(authored), Some(packed)) = (authored, packed) {
                let offset = authored.center() - packed.center();
                for point in result.positions.values_mut() {
                    *point += offset;
                }
            }
            stereo::preserve(molecule, &before, &mut result)?;
        }
    }
    if !result.positions.values().all(|p| p.is_finite()) {
        return Err(ChemError::ValidationFailed {
            message: "clean-up produced non-finite coordinates".into(),
        });
    }
    Ok(result)
}

fn fit_to_authored(positions: &mut Positions, original: &Positions) {
    let pairs: Vec<_> = positions.iter().map(|(id, &p)| (p, original[id])).collect();
    align(positions.values_mut(), &pairs, 0.);
}

fn clean_fragment(
    ctx: &Context<'_>,
    atoms: &[usize],
    before: &LayoutPerception,
    original: &Positions,
) -> ChemResult<LayoutResult> {
    let mut forward = chains::embed(ctx, atoms);
    let mut reflected = forward
        .iter()
        .map(|(&id, p)| (id, PointPt::new(p.x, -p.y)))
        .collect();
    fit_to_authored(&mut forward, original);
    fit_to_authored(&mut reflected, original);
    // Both candidates have the same atom count, so ranking by squared error
    // gives the same ordering as RMSD.
    let error = |points: &Positions| {
        points
            .iter()
            .map(|(id, p)| p.distance_squared_to(original[id]))
            .sum::<f64>()
    };
    if error(&reflected) < error(&forward) {
        std::mem::swap(&mut forward, &mut reflected);
    }
    let fixed = BTreeSet::new();
    let finish = |p| finish_layout(ctx, p, &fixed, before, original);
    finish(forward).or_else(|_| finish(reflected)).or_else(|_| {
        // Coupled stereocenters can require the authored planar embedding.
        let mut points: Positions = atoms.iter().map(|&id| (id, original[&id])).collect();
        let mut lengths: Vec<_> = atoms
            .iter()
            .flat_map(|u| {
                ctx.adj[u]
                    .iter()
                    .filter(move |v| u < *v)
                    .map(move |v| original[u].distance_to(original[v]))
            })
            .filter(|l| *l > 0.)
            .collect();
        lengths.sort_by(f64::total_cmp);
        if let Some(&median) = lengths.get(lengths.len() / 2) {
            let origin = centroid(points.values().copied());
            for p in points.values_mut() {
                *p = origin + (*p - origin) * (ctx.metrics.bond_length_pt / median);
            }
        }
        relax_lengths(ctx, &mut points, &fixed);
        finish(points)
    })
}

fn place_fragment(
    ctx: &Context<'_>,
    positions: &mut Positions,
    authored_center: PointPt,
    placed: &mut Vec<(PointPt, RectPt)>,
) -> ChemResult<()> {
    let length = ctx.metrics.bond_length_pt;
    let Some(mut bounds) = positions
        .iter()
        .map(|(id, &point)| {
            let (w, h) = ctx.bounds[id];
            RectPt::from_center_size(point, w, h)
        })
        .reduce(RectPt::union)
    else {
        return Ok(());
    };
    let mut shift = Vec2Pt::ZERO;
    if let Some((center, _)) = placed
        .iter()
        .find(|(_, b)| bounds.expand(0.25 * length).intersects(*b))
    {
        let direction = (authored_center - *center).normalize().unwrap_or(Vec2Pt::X);
        // Walk along one ray. Once past an obstacle it cannot be hit again.
        while let Some((_, obstacle)) = placed
            .iter()
            .find(|(_, b)| bounds.expand(0.25 * length).intersects(*b))
        {
            let exit = |low: f64, high: f64, other_low: f64, other_high: f64, speed: f64| {
                if speed > 0. {
                    (other_high + length - low) / speed
                } else if speed < 0. {
                    (other_low - length - high) / speed
                } else {
                    f64::INFINITY
                }
            };
            let dx = exit(
                bounds.min.x,
                bounds.max.x,
                obstacle.min.x,
                obstacle.max.x,
                direction.x,
            );
            let dy = exit(
                bounds.min.y,
                bounds.max.y,
                obstacle.min.y,
                obstacle.max.y,
                direction.y,
            );
            let offset = direction * dx.min(dy);
            bounds.min += offset;
            bounds.max += offset;
            if !bounds.is_finite() || bounds.expand(0.25 * length).intersects(*obstacle) {
                return Err(ChemError::ValidationFailed {
                    message: "fragment clearance exceeds coordinate precision".into(),
                });
            }
            shift += offset;
        }
        for point in positions.values_mut() {
            *point += shift;
        }
    }
    placed.push((authored_center, bounds));
    Ok(())
}

fn clean_component(
    ctx: &Context<'_>,
    component: &Component,
    fixed: &BTreeSet<usize>,
    before: &LayoutPerception,
) -> ChemResult<LayoutResult> {
    let original: Positions = component
        .atoms
        .iter()
        .map(|&id| {
            (
                id,
                ctx.molecule.atoms()[id].position.unwrap_or(PointPt::ZERO),
            )
        })
        .collect();
    if !fixed.is_empty() {
        let mut points = chains::embed(ctx, &component.atoms);
        anchor_fragments(ctx, &mut points, fixed, &original);
        return finish_layout(ctx, points, fixed, before, &original).or_else(|_| {
            let mut points = original.clone();
            relax_lengths(ctx, &mut points, fixed);
            finish_layout(ctx, points, fixed, before, &original)
        });
    }
    if component
        .atoms
        .iter()
        .all(|&id| ctx.molecule.atoms()[id].position.is_some())
        && is_component_clean(ctx, component, before)
    {
        return Ok(LayoutResult {
            positions: original,
            bond_stereo: BTreeMap::new(),
        });
    }

    if !ctx
        .molecule
        .multi_center_bonds()
        .iter()
        .any(|bond| original.contains_key(&bond.anchor))
    {
        return clean_fragment(ctx, &component.atoms, before, &original);
    }
    // Coordination bonds connect fragments but impose no covalent bond angle.
    let mut remaining: BTreeSet<_> = component.atoms.iter().copied().collect();
    let mut fragments = Vec::new();
    while let Some(root) = remaining.pop_first() {
        let mut atoms = Vec::new();
        let mut stack = vec![root];
        while let Some(id) = stack.pop() {
            atoms.push(id);
            stack.extend(ctx.adj[&id].iter().copied().filter(|v| remaining.remove(v)));
        }
        fragments.push(atoms);
    }
    if fragments.len() == 1 {
        return clean_fragment(ctx, &component.atoms, before, &original);
    }
    fragments.sort_by_key(|atoms| std::cmp::Reverse(atoms.len()));
    let mut placed = Vec::new();
    let mut result = LayoutResult::default();
    for atoms in fragments {
        let mut local = clean_fragment(ctx, &atoms, before, &original)?;
        let center = centroid(atoms.iter().map(|id| original[id]));
        place_fragment(ctx, &mut local.positions, center, &mut placed)?;
        result.positions.append(&mut local.positions);
        result.bond_stereo.append(&mut local.bond_stereo);
    }
    stereo::preserve(ctx.molecule, before, &mut result)?;
    Ok(result)
}

fn finish_layout(
    ctx: &Context<'_>,
    mut positions: Positions,
    fixed: &BTreeSet<usize>,
    before: &LayoutPerception,
    original: &Positions,
) -> ChemResult<LayoutResult> {
    positions.retain(|id, _| !fixed.contains(id));
    let mut result = LayoutResult {
        positions,
        ..Default::default()
    };
    stereo::preserve(ctx.molecule, before, &mut result)?;
    for id in fixed {
        result.positions.insert(*id, original[id]);
    }
    collision::resolve(ctx, &mut result.positions, fixed);
    result.positions.retain(|id, _| !fixed.contains(id));
    if fixed.is_empty() {
        // Fit the finished shape: collision resolution can change bond directions.
        // Fitting the initial embedding instead would rotate it again on each clean-up.
        fit_to_authored(&mut result.positions, original);
    }
    // Eliminate round-off from rigid alignment of an already clean drawing.
    for (id, point) in &mut result.positions {
        if point.distance_to(original[id]) <= 1e-12 * ctx.metrics.bond_length_pt {
            *point = original[id];
        }
    }
    stereo::preserve(ctx.molecule, before, &mut result)?;
    Ok(result)
}

// FR-5.2.1.2: use the same authored graph and label metrics as the embedding.
fn is_component_clean(ctx: &Context<'_>, component: &Component, before: &LayoutPerception) -> bool {
    use crate::{DiagnosticCode, DiagnosticTarget};

    if before.validation.diagnostics.iter().any(|d| {
        matches!(
            d.code,
            DiagnosticCode::CoincidentUnconnectedAtoms
                | DiagnosticCode::ZeroLengthBond
                | DiagnosticCode::AtomOnBondOverlap
                | DiagnosticCode::CollinearDoubleBond
                | DiagnosticCode::AmbiguousStereocenter
        ) && d.targets.iter().any(|target| match target {
            DiagnosticTarget::Atom(id) => component.atoms.binary_search(id).is_ok(),
            DiagnosticTarget::Bond(id) => component.bonds.binary_search(id).is_ok(),
        })
    }) {
        return false;
    }

    let pos = |id: usize| ctx.molecule.atoms()[id].position.unwrap_or(PointPt::ZERO);
    let target = ctx.metrics.bond_length_pt;
    let labels: BTreeMap<_, _> = component
        .atoms
        .iter()
        .filter_map(|&id| authored_label_box(ctx, before, id).map(|rect| (id, rect)))
        .collect();
    let label_or_point = |id| {
        labels
            .get(&id)
            .copied()
            .unwrap_or_else(|| RectPt::from_point(pos(id)))
    };
    let bonds: Vec<_> = component
        .bonds
        .iter()
        .map(|id| &ctx.molecule.bonds()[*id])
        .filter(|b| b.order.is_covalent() || b.order.is_dative())
        .collect();
    for (i, bond) in bonds.iter().enumerate() {
        let (a, b) = (bond.from, bond.to);
        let (p, q) = (pos(a), pos(b));
        let upper = if labels.contains_key(&a) || labels.contains_key(&b) {
            1.35 * target + 0.5 * (ctx.bounds[&a].0 + ctx.bounds[&b].0)
        } else {
            1.02 * target
        };
        if !(0.98 * target..=upper).contains(&p.distance_to(q))
            || label_or_point(a).intersects(label_or_point(b))
            || labels
                .iter()
                .any(|(&id, &rect)| id != a && id != b && segment_meets_rect(p, q, rect))
        {
            return false;
        }
        if bonds[..i].iter().any(|other| {
            let (c, d) = (other.from, other.to);
            ![a, b].contains(&c) && ![a, b].contains(&d) && segments_cross(p, q, pos(c), pos(d))
        }) {
            return false;
        }
    }

    for (i, &u) in component.atoms.iter().enumerate() {
        if component.atoms[..i]
            .iter()
            .any(|&v| pos(u).distance_to(pos(v)) < 0.5 * target)
            || !clean_neighbor_angles(ctx, u)
        {
            return false;
        }
    }

    for system in &ctx.rings.ring_systems {
        // A cage can have only fused face pairs; its redundant face cycles
        // distinguish it from a planar system of independently drawable rings.
        if system.is_bridged
            || system.rings.len() > system.bonds.len() + 1 - system.atoms.len()
            || !system
                .atoms
                .first()
                .is_some_and(|id| component.atoms.binary_search(id).is_ok())
        {
            continue;
        }
        for ring_id in &system.rings {
            let atoms = &ctx.rings.rings[ring_id.as_usize()].atoms;
            if (3..=8).contains(&atoms.len()) && !clean_ring_angles(atoms, pos) {
                return false;
            }
        }
    }

    // The distance and segment checks above already include each multi-center
    // anchor against every target atom and every nonincident target-ring bond.
    !ctx.molecule.multi_center_bonds().iter().any(|bond| {
        labels.get(&bond.anchor).is_some_and(|anchor| {
            bond.targets
                .iter()
                .any(|&id| anchor.intersects(label_or_point(id)))
        })
    })
}

fn authored_label_box(ctx: &Context<'_>, before: &LayoutPerception, id: usize) -> Option<RectPt> {
    let (width, height) = ctx.bounds[&id];
    if width == 0. || height == 0. {
        return None;
    }
    let atom = &ctx.molecule.atoms()[id];
    let mut center = atom.position.unwrap_or(PointPt::ZERO);
    // Terminal hydrides are anchored at the element glyph (e.g. H₃N→BH₃).
    // Keep the full layout extent but put the H suffix/prefix on its drawn side.
    let hydrogens = before.valences[id].implicit_hydrogens;
    if hydrogens > 0 && atom.atomic_number().is_some() {
        let side = match ctx.adj[&id].as_slice() {
            [neighbor] => {
                if ctx.molecule.atoms()[*neighbor]
                    .position
                    .unwrap_or(PointPt::ZERO)
                    .x
                    > center.x
                {
                    -1.
                } else {
                    1.
                }
            }
            _ => 0.,
        };
        let chars = 1 + usize::from(hydrogens > 1);
        center.x += side * 0.5 * chars as f64 * 0.62 * ctx.metrics.label_font_size_pt;
    }
    Some(RectPt::from_center_size(center, width, height))
}

fn clean_neighbor_angles(ctx: &Context<'_>, u: usize) -> bool {
    let neighbors = &ctx.adj[&u];
    if neighbors.len() < 2 || (ctx.rings.is_atom_in_ring(u) && !ctx.linear.contains(&u)) {
        return true;
    }
    let center = ctx.molecule.atoms()[u].position.unwrap_or(PointPt::ZERO);
    let mut angles: Vec<_> = neighbors
        .iter()
        .map(|id| (ctx.molecule.atoms()[*id].position.unwrap_or(PointPt::ZERO) - center).angle())
        .collect();
    angles.sort_unstable_by(f64::total_cmp);
    if let [a, b] = angles[..] {
        let gap = b - a;
        let (ideal, tolerance) = if ctx.linear.contains(&u) {
            (PI, 3_f64.to_radians())
        } else {
            (ctx.metrics.chain_angle_deg.to_radians(), 5_f64.to_radians())
        };
        return (gap.min(TAU - gap) - ideal).abs() <= tolerance;
    }
    let (ideal, tolerance) = if angles.len() == 3 {
        (TAU / 3., 30_f64.to_radians())
    } else {
        (TAU / angles.len() as f64, 10_f64.to_radians())
    };
    angles.push(angles[0] + TAU);
    angles
        .windows(2)
        .all(|pair| (pair[1] - pair[0] - ideal).abs() <= tolerance)
}

fn clean_ring_angles(atoms: &[usize], pos: impl Fn(usize) -> PointPt) -> bool {
    let n = atoms.len();
    let ideal_turn = TAU / n as f64;
    let mut winding = 0.;
    for (i, &id) in atoms.iter().enumerate() {
        let incoming = pos(id) - pos(atoms[(i + n - 1) % n]);
        let outgoing = pos(atoms[(i + 1) % n]) - pos(id);
        let turn = incoming.cross(outgoing).atan2(incoming.dot(outgoing));
        if (turn.abs() - ideal_turn).abs() > 6_f64.to_radians() || turn * winding < 0. {
            return false;
        }
        winding = turn;
    }
    true
}

fn segments_cross(a: PointPt, b: PointPt, c: PointPt, d: PointPt) -> bool {
    let opposite = |x: f64, y: f64| (x < 0. && y > 0.) || (x > 0. && y < 0.);
    opposite((b - a).cross(c - a), (b - a).cross(d - a))
        && opposite((d - c).cross(a - c), (d - c).cross(b - c))
}

fn segment_meets_rect(a: PointPt, b: PointPt, rect: RectPt) -> bool {
    // The only possible separating axes are X, Y, and the segment normal.
    if !RectPt::from_points(a, b).intersects(rect) {
        return false;
    }
    let normal = (b - a).perp();
    let radius = 0.5 * (rect.width() * normal.x.abs() + rect.height() * normal.y.abs());
    (rect.center() - a).dot(normal).abs() <= radius
}

fn centroid(points: impl Iterator<Item = PointPt>) -> PointPt {
    let (sum, n) = points.fold((Vec2Pt::ZERO, 0usize), |(sum, n), p| {
        (sum + p.to_vec2(), n + 1)
    });
    (sum / n.max(1) as f64).to_point()
}

/// Proper 2D orthogonal Procrustes fit. Repeated source points represent
/// distinct boundary bonds to the same selected atom.
fn align<'a>(
    points: impl Iterator<Item = &'a mut PointPt>,
    pairs: &[(PointPt, PointPt)],
    fallback: f64,
) {
    let source = centroid(pairs.iter().map(|p| p.0));
    let target = centroid(pairs.iter().map(|p| p.1));
    let (mut dot, mut cross) = (0., 0.);
    for &(a, b) in pairs {
        let (x, y) = (a - source, b - target);
        dot += x.dot(y);
        cross += x.cross(y);
    }
    let angle = if dot == 0. && cross == 0. {
        fallback
    } else {
        cross.atan2(dot)
    };
    for p in points {
        *p = target + (*p - source).rotate(angle);
    }
}

fn heading(ctx: &Context<'_>, anchor: usize, desired: Vec2Pt, occupied: &mut [f64]) -> f64 {
    occupied.sort_by(f64::total_cmp);
    match occupied {
        [] => desired.angle(),
        [back] => {
            let bend = if ctx.linear.contains(&anchor) {
                PI
            } else {
                ctx.metrics.chain_angle_deg.to_radians()
            };
            let a = *back + bend;
            let b = *back - bend;
            if Vec2Pt::from_angle(a).dot(desired) >= Vec2Pt::from_angle(b).dot(desired) {
                a
            } else {
                b
            }
        }
        many => {
            let mut best = (0., -1.);
            for (i, &a) in many.iter().enumerate() {
                let gap = many.get(i + 1).copied().unwrap_or(many[0] + TAU) - a;
                if gap > best.1 {
                    best = (a, gap);
                }
            }
            best.0 + best.1 * 0.5
        }
    }
}

fn anchor_fragments(
    ctx: &Context<'_>,
    points: &mut Positions,
    fixed: &BTreeSet<usize>,
    original: &Positions,
) {
    let mut remaining: BTreeSet<_> = points
        .keys()
        .copied()
        .filter(|id| !fixed.contains(id))
        .collect();
    let mut reserved: BTreeMap<_, Vec<f64>> = fixed
        .iter()
        .map(|&u| {
            (
                u,
                ctx.adj[&u]
                    .iter()
                    .filter(|v| fixed.contains(v))
                    .filter_map(|v| (original[v] - original[&u]).normalize().map(Vec2Pt::angle))
                    .collect(),
            )
        })
        .collect();
    let mut multi = false;
    while let Some(root) = remaining.pop_first() {
        let mut fragment = BTreeSet::from([root]);
        let mut stack = vec![root];
        let mut pairs = Vec::new();
        let mut anchors = Vec::new();
        let mut angle = 0.;
        while let Some(v) = stack.pop() {
            for &u in &ctx.adj[&v] {
                if fixed.contains(&u) {
                    anchors.push((u, v));
                    let ideal = points[&v] - points[&u];
                    let desired = (original[&v] - original[&u]).normalize().unwrap_or(ideal);
                    let occupied = reserved.entry(u).or_default();
                    let direction = heading(ctx, u, desired, occupied);
                    occupied.push(direction);
                    angle = direction - ideal.angle();
                    pairs.push((
                        points[&v],
                        original[&u] + Vec2Pt::from_angle(direction) * ctx.metrics.bond_length_pt,
                    ));
                } else if remaining.remove(&u) {
                    stack.push(u);
                    fragment.insert(u);
                }
            }
        }
        if pairs.is_empty() {
            pairs.extend(fragment.iter().map(|id| (points[id], original[id])));
        } else if pairs.len() > 1 {
            multi = true;
        }
        align(
            points
                .iter_mut()
                .filter(|(id, _)| fragment.contains(id))
                .map(|(_, p)| p),
            &pairs,
            angle,
        );
        // If both attachments meet the same selected atom, its two circle
        // intersections give the exact feasible placements. A length gradient
        // alone cannot leave a collinear starting configuration.
        if let [(u, v), (w, z)] = anchors[..]
            && v == z
        {
            let axis = original[&w] - original[&u];
            if let Some(direction) = axis.normalize() {
                let midpoint = original[&u].midpoint(original[&w]);
                let height = (ctx.metrics.bond_length_pt.powi(2) - axis.length_squared() * 0.25)
                    .max(0.)
                    .sqrt();
                let normal = direction.perp();
                let offset = normal * height.copysign(normal.dot(points[&v] - midpoint));
                let correction = midpoint + offset - points[&v];
                for id in &fragment {
                    points.entry(*id).and_modify(|p| *p += correction);
                }
            }
        }
    }
    for &id in fixed {
        points.insert(id, original[&id]);
    }
    if multi {
        relax_lengths(ctx, points, fixed);
    }
}

// Damped distance projections share the correction only among movable endpoints.
fn relax_lengths(ctx: &Context<'_>, points: &mut Positions, fixed: &BTreeSet<usize>) {
    let edges: Vec<_> = ctx
        .molecule
        .bonds()
        .iter()
        .filter(|b| {
            (b.order.is_covalent() || b.order.is_dative())
                && points.contains_key(&b.from)
                && points.contains_key(&b.to)
                && !(fixed.contains(&b.from) && fixed.contains(&b.to))
        })
        .collect();
    let length = ctx.metrics.bond_length_pt;
    for _ in 0..120 {
        let mut max_error: f64 = 0.;
        for b in &edges {
            let d = points[&b.to] - points[&b.from];
            let error = d.length() - length;
            max_error = max_error.max(error.abs());
            let n = usize::from(!fixed.contains(&b.from)) + usize::from(!fixed.contains(&b.to));
            let correction = d.normalize().unwrap_or(Vec2Pt::Y) * (0.65 * error / n as f64);
            if !fixed.contains(&b.from) {
                points.entry(b.from).and_modify(|p| *p += correction);
            }
            if !fixed.contains(&b.to) {
                points.entry(b.to).and_modify(|p| *p -= correction);
            }
        }
        if max_error < length * 1e-8 {
            break;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Atom, BondOrder, MolBuilder};
    fn chain(points: &[(f64, f64)]) -> (Molecule, Vec<usize>) {
        let mut builder = MolBuilder::new();
        let ids: Vec<_> = points
            .iter()
            .map(|&(x, y)| {
                builder.add_atom(Atom::new(6).unwrap().with_position(PointPt::new(x, y)))
            })
            .collect();
        for pair in ids.windows(2) {
            builder.add_bond_with_order(pair[0], pair[1], BondOrder::Single);
        }
        (builder.build().unwrap(), ids)
    }
    fn carbon_ring(points: &[(f64, f64)], order: BondOrder) -> (Molecule, Vec<usize>) {
        let (mol, ids) = chain(points);
        let mut builder = mol.to_builder();
        for i in 0..mol.bond_count() {
            builder.bond_mut(i).unwrap().order = order;
        }
        builder.add_bond_with_order(ids[0], ids[ids.len() - 1], order);
        (builder.build().unwrap(), ids)
    }
    fn assert_regular_polygon(positions: &Positions, ring: &[usize], length: f64) {
        let interior_cos = (PI - TAU / ring.len() as f64).cos();
        for i in 0..ring.len() {
            let a = positions[&ring[i]];
            let b = positions[&ring[(i + 1) % ring.len()]];
            let c = positions[&ring[(i + 2) % ring.len()]];
            assert!((a.distance_to(b) - length).abs() < 1e-8);
            assert!(((a - b).dot(c - b) / length.powi(2) - interior_cos).abs() < 1e-8);
        }
    }

    #[test]
    fn distorted_eta5_cp_fe_keeps_vertical_alignment_and_separates_overlapping_fragments() {
        let length = LayoutMetrics::default().bond_length_pt;
        // Integer coordinates put the authored Cp centroid exactly at the origin.
        let points = [(0., -10.), (6., -3.), (4., 8.), (-4., 8.), (-6., -3.)];
        let (ring_doc, cp) = carbon_ring(&points, BondOrder::Aromatic);
        let below = PointPt::new(0., 3. * length);
        for authored_iron in [below, PointPt::new(1., 2.), PointPt::ZERO] {
            let mut builder = ring_doc.to_builder();
            let iron = builder.add_atom(Atom::new(26).unwrap().with_position(authored_iron));
            builder.add_multi_center_bond(crate::MultiCenterBond::new(
                crate::MultiCenterKind::Coordination,
                iron,
                cp.clone(),
            ));
            let doc = &builder.build().unwrap();
            let layout = clean_up_2d(doc, &Default::default()).unwrap();
            assert_regular_polygon(&layout.positions, &cp, length);
            let cp_center = centroid(cp.iter().map(|id| layout.positions[id]));
            assert!(cp_center.distance_to(PointPt::ZERO) < 1e-8);
            let placed = layout.positions[&iron];
            if authored_iron == below {
                assert!(placed.distance_to(below) < 1e-8);
            } else {
                let ray = authored_iron.to_vec2().normalize().unwrap_or(Vec2Pt::X);
                let displacement = placed - authored_iron;
                assert!(displacement.cross(ray).abs() < 1e-8 && displacement.dot(ray) > 0.);
                let rings = perceive_rings(doc);
                let metrics = LayoutMetrics::default();
                let ctx = context(doc, &metrics, &rings, &doc.components());
                let bounds = |id: &usize| {
                    let (w, h) = ctx.bounds[id];
                    RectPt::from_center_size(layout.positions[id], w, h)
                };
                let cp_box = cp.iter().map(bounds).reduce(RectPt::union).unwrap();
                assert!(!cp_box.expand(length - 1e-8).intersects(bounds(&iron)));
            }
        }
    }

    #[test]
    fn equilateral_squashed_six_ring_recovers_regular_angles() {
        let length = LayoutMetrics::default().bond_length_pt;
        // Six equal segments trace a 60°/120° parallelogram with a midpoint on each long side.
        let h = 3_f64.sqrt() / 2.;
        let points = [(0., 0.), (1., 0.), (2., 0.), (2.5, h), (1.5, h), (0.5, h)];
        let (doc, ring) = carbon_ring(
            &points.map(|(x, y)| (length * x, length * y)),
            BondOrder::Single,
        );
        let layout = clean_up_2d(&doc, &Default::default()).unwrap();
        assert_regular_polygon(&layout.positions, &ring, length);
    }

    #[test]
    fn selected_tail_uses_free_120_degree_direction_and_two_anchors_close() {
        let (doc, ids) = chain(&[(-20., -0.), (0., 0.), (1., 1.), (2., 2.)]);
        let layout = clean_up_2d(
            &doc,
            &CleanUpOptions {
                scope: CleanUpScope::Selection(ids[2..].iter().copied().collect()),
                ..Default::default()
            },
        )
        .unwrap();
        let length = LayoutMetrics::default().bond_length_pt;
        let first = layout.positions[&ids[2]].to_vec2();
        assert!((first.length() - length).abs() < 1e-8);
        assert!((first.x / length - 0.5).abs() < 1e-8 && first.y > 0.);
        assert!((layout.positions[&ids[3]].distance_to(first.to_point()) - length).abs() < 1e-8);
        assert_eq!(
            layout.positions.keys().copied().collect::<Vec<_>>(),
            ids[2..]
        );
        let (doc, ids) = chain(&[(-11., -0.), (0., 0.), (11., 0.)]);
        let mid = clean_up_2d(
            &doc,
            &CleanUpOptions {
                scope: CleanUpScope::Selection(BTreeSet::from([ids[1]])),
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(mid.positions.len(), 1);
        for id in [ids[0], ids[2]] {
            assert!(
                (mid.positions[&ids[1]].distance_to(doc.atoms()[id].position.unwrap()) - length)
                    .abs()
                    < 1e-8
            );
        }
        let copy = mid.apply_to(&doc).unwrap();
        assert_eq!(
            copy.atoms()[ids[0]].position.unwrap().y.to_bits(),
            (-0.0f64).to_bits()
        );
    }

    #[test]
    fn multi_atom_fragment_fits_two_boundaries_and_keeps_fixed_neighbors() {
        let (doc, ids) = chain(&[
            (-12., -10.),
            (0., 0.),
            (4., 7.),
            (15., 8.),
            (34., 0.),
            (42., -6.),
        ]);
        let result = clean_up_2d(
            &doc,
            &CleanUpOptions {
                scope: CleanUpScope::Selection(ids[2..4].iter().copied().collect()),
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(
            result.positions.keys().copied().collect::<Vec<_>>(),
            ids[2..4]
        );
        let cleaned = result.apply_to(&doc).unwrap();
        let length = LayoutMetrics::default().bond_length_pt;
        for edge in ids[1..5].windows(2) {
            let actual = cleaned.atoms()[edge[0]]
                .position
                .unwrap()
                .distance_to(cleaned.atoms()[edge[1]].position.unwrap());
            assert!((actual - length).abs() < length * 0.001, "{actual}");
        }
    }

    #[test]
    fn distorted_e_butene_keeps_authored_zigzag_phase() {
        let length = LayoutMetrics::default().bond_length_pt;
        let x = 3_f64.sqrt() / 2.;
        let ideal = [
            (-1.5 * x, 0.25),
            (-0.5 * x, -0.25),
            (0.5 * x, 0.25),
            (1.5 * x, -0.25),
        ];
        let (doc, atoms) = chain(&ideal.map(|(x, y)| (1.5 * length * x, 1.5 * length * y)));
        let mut builder = doc.to_builder();
        builder.bond_mut(1).unwrap().order = BondOrder::Double;
        let mut doc = builder.build().unwrap();
        let descriptor = |mol: &Molecule| mol.cip_stereo().bond_descriptor(1);
        assert_eq!(descriptor(&doc), Some(crate::DoubleBondDescriptor::E));
        doc = clean_up_2d(&doc, &Default::default())
            .unwrap()
            .apply_to(&doc)
            .unwrap();
        for (id, (x, y)) in atoms.iter().zip(ideal) {
            let actual = doc.atoms()[*id].position.unwrap();
            assert!(
                actual.distance_to(PointPt::new(x * length, y * length)) < 1e-8,
                "{id}: {actual:?}"
            );
        }
        assert_eq!(descriptor(&doc), Some(crate::DoubleBondDescriptor::E));
    }

    #[test]
    fn component_cleanup_preserves_centroid_and_orientation() {
        let (pair, ids) = chain(&[(10., -2.), (10., 4.)]);
        let mut builder = pair.to_builder();
        let water = builder.add_atom(Atom::new(8).unwrap().with_position(PointPt::new(10., 1.)));
        let mol = builder.build().unwrap();
        let options = CleanUpOptions {
            metrics: LayoutMetrics {
                bond_length_pt: 12.2,
                ..Default::default()
            },
            ..Default::default()
        };
        let clean = |scope| {
            clean_up_2d(
                &mol,
                &CleanUpOptions {
                    scope,
                    ..options.clone()
                },
            )
            .unwrap()
        };
        let local = clean(CleanUpScope::Component(ComponentId::from_raw(0)));
        assert_eq!(
            local,
            clean(CleanUpScope::Selection(ids.iter().copied().collect()))
        );
        assert!(!local.positions.contains_key(&water));
        let (a, b) = (local.positions[&ids[0]], local.positions[&ids[1]]);
        assert!(a.midpoint(b).distance_to(PointPt::new(10., 1.)) < 1e-10);
        assert!((b.y - a.y - 12.2).abs() < 1e-10 && (a.x - b.x).abs() < 1e-10);
        let packed = clean(CleanUpScope::WholeMolecule);
        assert!(
            ids.iter()
                .all(|id| packed.positions[id].distance_to(packed.positions[&water]) > 24.4)
        );
    }

    #[test]
    fn separated_components_clean_in_place_and_remain_stable() {
        // FR-5.2.1.1, FR-5.2.1.2. Regularize a distorted ring alongside an ideal bond.
        let (ring, ring_ids) = carbon_ring(
            &[(20., 25.), (35., 32.), (30., 53.), (17., 44.)],
            BondOrder::Single,
        );
        let length = LayoutMetrics::default().bond_length_pt;
        let mut builder = ring.to_builder();
        let [a, b] = [-40., -40. + length]
            .map(|y| builder.add_atom(Atom::new(6).unwrap().with_position(PointPt::new(130., y))));
        builder.add_bond_with_order(a, b, BondOrder::Single);
        let original = builder.build().unwrap();
        let clean = |mol: &Molecule| {
            clean_up_2d(mol, &Default::default())
                .unwrap()
                .apply_to(mol)
                .unwrap()
        };
        let cleaned = clean(&original);
        let center =
            |mol: &Molecule| centroid(ring_ids.iter().map(|&id| mol.atoms()[id].position.unwrap()));
        assert!(center(&cleaned).distance_to(center(&original)) < 1e-9);
        for (u, v) in ring_ids.iter().zip(ring_ids.iter().cycle().skip(1)) {
            let (p, q) = (
                cleaned.atoms()[*u].position.unwrap(),
                cleaned.atoms()[*v].position.unwrap(),
            );
            assert!((p.distance_to(q) - length).abs() < 1e-9);
        }
        for id in [a, b] {
            assert_eq!(original.atoms()[id].position, cleaned.atoms()[id].position);
        }
        assert_eq!(clean(&cleaned), cleaned);
    }

    #[test]
    fn nearby_component_labels_pack_around_authored_bounds() {
        let options = CleanUpOptions {
            component_gap_factor: 2.5,
            ..Default::default()
        };
        let metrics = options.metrics;
        let length = metrics.bond_length_pt;
        let width = 3. * 0.62 * metrics.label_font_size_pt + 2. * metrics.margin_width_pt;
        let height = metrics.label_font_size_pt + 2. * metrics.margin_width_pt;
        let (pair, ids) = chain(&[(100., -50. - length / 2.), (100., -50. + length / 2.)]);
        let molecule = |point| {
            let mut builder = pair.to_builder();
            let water = builder.add_atom(Atom::new(8).unwrap().with_position(point));
            (builder.build().unwrap(), water)
        };
        let point = PointPt::new(100. + width / 2. + 0.4 * length, -49.);
        let (separate, water) = molecule(point);
        assert_eq!(
            clean_up_2d(&separate, &options).unwrap().positions[&water],
            point
        );
        let bounds = |mol: &Molecule, water: usize| {
            let position = |id: usize| mol.atoms()[id].position.unwrap();
            let bond = RectPt::from_points(position(ids[0]), position(ids[1]));
            let label = RectPt::from_center_size(position(water), width, height);
            (bond.union(label).center(), label.min.x - bond.max.x)
        };
        for point in [
            PointPt::new(100. + width / 2. + 0.1 * length, -49.),
            PointPt::new(100., -50.),
        ] {
            let (original, water) = molecule(point);
            let clean = |mol: &Molecule| clean_up_2d(mol, &options).unwrap().apply_to(mol).unwrap();
            let packed = clean(&original);
            let (center, gap) = bounds(&packed, water);
            assert!(center.distance_to(bounds(&original, water).0) < 1e-9);
            assert!((gap - options.component_gap_factor * length).abs() < 1e-9);
            assert_eq!(clean(&packed), packed);
        }
    }
}
