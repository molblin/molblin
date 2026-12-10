//! Bond geometry in physical points (FR-1.2.1–FR-1.2.3).
use super::DepictOptions;
use super::scene::{ScenePrimitive, StrokeDash, StrokeStyle, TextAnchor, plain_text};
use crate::{
    Bond, BondOrder, BondQuery, BondStereo, BondTopology, ColorRgba, Molecule, MultiCenterBond,
    MultiCenterKind, PointPt, RectPt, RingInfo, StyleSheet, Vec2Pt,
};
use std::{
    cell::OnceCell,
    collections::{BTreeMap, BTreeSet, VecDeque, btree_map::Entry},
};

#[derive(Debug, Clone, Copy, PartialEq)]
struct BondSegmentPt {
    start: PointPt,
    end: PointPt,
}

/// Find the shortest alternate covalent path, breaking ties by bond index.
/// Double bonds inset only for small rings. Delocalized aromatic bonds also
/// need an interior side in larger rings.
fn ring_inward_normal(
    molecule: &Molecule,
    bond: &Bond,
    position: &impl Fn(usize) -> Option<PointPt>,
) -> Option<Vec2Pt> {
    let start = position(bond.from)?;
    let end = position(bond.to)?;
    let normal = (end - start).normalize()?.perp();
    let mut parents = BTreeMap::from([(bond.from, bond.from)]);
    let mut queue = VecDeque::from([(bond.from, 0)]);

    while let Some((atom, depth)) = queue.pop_front() {
        if bond.order != BondOrder::Aromatic && depth >= 7 {
            continue;
        }
        for edge in molecule
            .incident_bonds(atom)
            .map(|(_, edge)| edge)
            .filter(|edge| !edge.connects(bond.from, bond.to) && edge.order.is_covalent())
        {
            let neighbor = edge.other(atom)?;
            let Entry::Vacant(entry) = parents.entry(neighbor) else {
                continue;
            };
            entry.insert(atom);
            if neighbor == bond.to {
                // Traverse the directed bond, then follow the alternate path back.
                let mut cycle = vec![start, end];
                let mut id = atom; // The parent just recorded for bond.to.
                while id != bond.from {
                    cycle.push(position(id)?);
                    id = *parents.get(&id)?;
                }
                let mut twice_area = 0.0;
                for edge in cycle[1..].windows(2) {
                    twice_area += (edge[0] - start).cross(edge[1] - start);
                }
                if twice_area > 1e-9 {
                    return Some(normal);
                }
                if twice_area < -1e-9 {
                    return Some(-normal);
                }
                // Preserve the centroid fallback for near-zero signed area.
                let midpoint = start.midpoint(end);
                let mut offset = Vec2Pt::ZERO;
                for point in &cycle[1..] {
                    offset += *point - midpoint;
                }
                offset += start - midpoint;
                let side = (offset / f64::from(depth + 2)).dot(normal);
                return if side > 0.0 {
                    Some(normal)
                } else if side < 0.0 {
                    Some(-normal)
                } else {
                    None // A collapsed ring has no interior side.
                };
            }
            queue.push_back((neighbor, depth + 1));
        }
    }
    None
}

fn bond_segments_pt(
    molecule: &Molecule,
    style: &StyleSheet,
    bond: &Bond,
    position: &impl Fn(usize) -> Option<PointPt>,
) -> Vec<BondSegmentPt> {
    let (Some(start), Some(end)) = (position(bond.from), position(bond.to)) else {
        return Vec::new();
    };
    let axis = end - start;
    let Some(direction) = axis.normalize() else {
        return Vec::new();
    };
    let spacing = style.bond_spacing_pt();
    if matches!(bond.order, BondOrder::Double | BondOrder::Aromatic)
        && let Some(inward) = ring_inward_normal(molecule, bond, position)
    {
        let inset = inward * spacing;
        // At each corner, intersect the inset stroke with the angle bisector of
        // the nearest inward-side bond. Its distance along the axis is
        // spacing * cot(angle/2) = spacing * (1 + cos(angle)) / sin(angle).
        let corner_trim = |id: usize, origin: PointPt, along: Vec2Pt| {
            molecule
                .incident_bonds(id)
                .map(|(_, edge)| edge)
                .filter(|edge| !edge.connects(bond.from, bond.to) && edge.order.is_covalent())
                .filter_map(|edge| (position(edge.other(id)?)? - origin).normalize())
                .map(|v| (along.dot(v), inward.dot(v)))
                .filter(|&(_, sin)| sin > 1e-9)
                .max_by(|a, b| a.0.total_cmp(&b.0))
                .map_or(0.0, |(cos, sin)| {
                    spacing * (1.0 + cos.clamp(-1.0, 1.0)) / sin
                })
        };
        let start_trim = corner_trim(bond.from, start, direction);
        let end_trim = corner_trim(bond.to, end, -direction);
        let mut segments = vec![BondSegmentPt { start, end }];
        if start_trim + end_trim < axis.length() - 1e-4 {
            segments.push(BondSegmentPt {
                start: start + inset + direction * start_trim,
                end: end + inset - direction * end_trim,
            });
        }
        return segments;
    }

    centered_bond_segments(BondSegmentPt { start, end }, direction, bond.order, spacing)
}

fn centered_bond_segments(
    axis: BondSegmentPt,
    direction: Vec2Pt,
    order: BondOrder,
    spacing: f64,
) -> Vec<BondSegmentPt> {
    let BondSegmentPt { start, end } = axis;
    let offsets: &[f64] = match order {
        BondOrder::Single
        | BondOrder::Dative
        | BondOrder::Hydrogen
        | BondOrder::Ionic
        | BondOrder::ZeroOrder => &[0.0],
        BondOrder::Double | BondOrder::Aromatic => &[-0.5, 0.5],
        BondOrder::Triple => &[-1.0, 0.0, 1.0],
        BondOrder::Quadruple => &[-1.5, -0.5, 0.5, 1.5],
    };
    offsets
        .iter()
        .map(|factor| {
            let offset = direction.perp() * (factor * spacing);
            BondSegmentPt {
                start: start + offset,
                end: end + offset,
            }
        })
        .collect()
}

/// Inclusive parameter interval lying inside a rectangle, intersected with [0, 1].
fn clip_segment_against_rect(segment: BondSegmentPt, rect: RectPt) -> Option<(f64, f64)> {
    let delta = segment.end - segment.start;
    let (mut enter, mut exit): (f64, f64) = (0.0, 1.0);
    for (start, step, low, high) in [
        (segment.start.x, delta.x, rect.min.x, rect.max.x),
        (segment.start.y, delta.y, rect.min.y, rect.max.y),
    ] {
        if step == 0.0 {
            if start < low || start > high {
                return None;
            }
        } else {
            let a = (low - start) / step;
            let b = (high - start) / step;
            enter = enter.max(a.min(b));
            exit = exit.min(a.max(b));
            if enter > exit {
                return None;
            }
        }
    }
    Some((enter, exit))
}

/// Remove each endpoint label through its far edge, even if an offset stroke
/// starts just outside the label and enters it a little further along.
fn clip_bond_segment(
    segment: BondSegmentPt,
    from: &[RectPt],
    to: &[RectPt],
) -> Option<BondSegmentPt> {
    let t0 = from
        .iter()
        .filter_map(|&rect| clip_segment_against_rect(segment, rect))
        .fold(0.0_f64, |acc, (_, exit)| acc.max(exit));
    let t1 = to
        .iter()
        .filter_map(|&rect| clip_segment_against_rect(segment, rect))
        .fold(1.0_f64, |acc, (enter, _)| acc.min(enter));
    clipped_interval(segment, t0, t1)
}

fn clipped_interval(segment: BondSegmentPt, t0: f64, t1: f64) -> Option<BondSegmentPt> {
    if t0 >= t1 {
        return None;
    }
    let start = segment.start.lerp(segment.end, t0);
    let end = segment.start.lerp(segment.end, t1);
    (start.distance_to(end) >= 1e-4).then_some(BondSegmentPt { start, end })
}

/// Clip all parallel strokes to common planes perpendicular to the bond axis.
/// An endpoint label can reach furthest along an outer stroke, or it can fit
/// entirely between strokes and intersect only the centerline.
fn clip_bond_segments(
    centerline: BondSegmentPt,
    segments: &[BondSegmentPt],
    from: &[RectPt],
    to: &[RectPt],
) -> Vec<BondSegmentPt> {
    let axis = centerline.end - centerline.start;
    let Some(dir) = axis.normalize() else {
        return Vec::new();
    };
    if segments == [centerline] {
        return clip_bond_segment(centerline, from, to)
            .into_iter()
            .collect();
    }
    let project = |point: PointPt| (point - centerline.start).dot(dir);
    let mut from_cut = 0.0_f64;
    let mut to_cut = axis.length();
    for &stroke in std::iter::once(&centerline).chain(segments) {
        for &rect in from {
            if let Some((_, exit)) = clip_segment_against_rect(stroke, rect) {
                from_cut = from_cut.max(project(stroke.start.lerp(stroke.end, exit)));
            }
        }
        for &rect in to {
            if let Some((entry, _)) = clip_segment_against_rect(stroke, rect) {
                to_cut = to_cut.min(project(stroke.start.lerp(stroke.end, entry)));
            }
        }
    }
    segments
        .iter()
        .filter_map(|stroke| {
            let start = project(stroke.start);
            let end = project(stroke.end);
            let offset = (stroke.start - centerline.start) - dir * start;
            let clipped_start = start.max(from_cut);
            let clipped_end = end.min(to_cut);
            // Keep any existing ring bisector trims and preserve perpendicular offsets.
            (clipped_end - clipped_start >= 1e-4).then(|| BondSegmentPt {
                start: centerline.start + offset + dir * clipped_start,
                end: centerline.start + offset + dir * clipped_end,
            })
        })
        .collect()
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum StrokePattern {
    Solid,
    Dashed { dash_pt: f64, gap_pt: f64 },
}

#[derive(Debug, Clone, PartialEq)]
enum BondPrimitivePt {
    Stroke {
        segment: BondSegmentPt,
        width_pt: f64,
        pattern: StrokePattern,
    },
    Polygon(Vec<PointPt>),
    Polyline {
        points: Vec<PointPt>,
        width_pt: f64,
    },
    Circle {
        center: PointPt,
        radius_pt: f64,
        width_pt: f64,
    },
}

fn solid(segment: BondSegmentPt, width_pt: f64) -> BondPrimitivePt {
    BondPrimitivePt::Stroke {
        segment,
        width_pt,
        pattern: StrokePattern::Solid,
    }
}

/// A transverse bar touches a rectangle when its center enters the rectangle
/// swept along the bar normal. That convex polygon is bounded by x/y slabs
/// and by the original rectangle's projection onto the bond direction.
fn clip_band(
    axis: BondSegmentPt,
    direction: Vec2Pt,
    half_width: f64,
    from: &[RectPt],
    to: &[RectPt],
) -> Option<BondSegmentPt> {
    let normal = direction.perp();
    let length = axis.start.distance_to(axis.end);
    let intersect = |rect: &RectPt| {
        let expanded = rect.expand_xy(half_width * normal.x.abs(), half_width * normal.y.abs());
        let (a, b) = clip_segment_against_rect(axis, expanded)?;
        let mid = (rect.center() - axis.start).dot(direction);
        let half = (direction.x.abs() * rect.width() + direction.y.abs() * rect.height()) * 0.5;
        let lo = a.max((mid - half) / length);
        let hi = b.min((mid + half) / length);
        (lo <= hi).then_some((lo, hi))
    };
    let start = from
        .iter()
        .filter_map(intersect)
        .map(|(_, hi)| hi)
        .fold(0., f64::max);
    let end = to
        .iter()
        .filter_map(intersect)
        .map(|(lo, _)| lo)
        .fold(1., f64::min);
    clipped_interval(axis, start, end)
}

fn hashes(
    segment: BondSegmentPt,
    normal: Vec2Pt,
    pitch: f64,
    narrow: f64,
    wide: f64,
    pen: f64,
) -> Vec<BondPrimitivePt> {
    let length = segment.start.distance_to(segment.end);
    let pen = pen.min(length);
    let room = length - pen;
    let intervals = (room / pitch).floor().clamp(0., 1023.) as usize;
    if intervals == 0 {
        let center = segment.start.midpoint(segment.end);
        let half = normal * ((narrow + wide) * 0.25);
        return vec![solid(
            BondSegmentPt {
                start: center - half,
                end: center + half,
            },
            pen,
        )];
    }
    // Center the leftover fraction of a pitch at the ends. On exceptionally
    // long bonds distribute the capped number of marks across the whole span.
    let span = if intervals == 1023 {
        room
    } else {
        intervals as f64 * pitch
    };
    (0..=intervals)
        .map(|i| {
            let t = i as f64 / intervals as f64;
            let center = segment
                .start
                .lerp(segment.end, (0.5 * (length - span) + t * span) / length);
            let half = normal * ((narrow + (wide - narrow) * t) * 0.5);
            solid(
                BondSegmentPt {
                    start: center - half,
                    end: center + half,
                },
                pen,
            )
        })
        .collect()
}

fn wave(
    segment: BondSegmentPt,
    normal: Vec2Pt,
    pitch: f64,
    amplitude: f64,
    width_pt: f64,
) -> BondPrimitivePt {
    let length = segment.start.distance_to(segment.end);
    let waves = (length / (2. * pitch)).round().clamp(1., 128.) as usize;
    let samples = waves * 12;
    let amplitude = amplitude.min(length / (4. * waves as f64));
    let mut points = Vec::with_capacity(samples + 1);
    points.push(segment.start);
    for i in 1..samples {
        let t = i as f64 / samples as f64;
        let phase = std::f64::consts::TAU * waves as f64 * t;
        points.push(segment.start.lerp(segment.end, t) + normal * (amplitude * phase.sin()));
    }
    points.push(segment.end);
    BondPrimitivePt::Polyline { points, width_pt }
}

fn format_bond_query_badge(bond: &Bond) -> Option<String> {
    let query = match bond.query {
        BondQuery::SingleOrDouble => "1/2",
        BondQuery::SingleOrAromatic => "1/a",
        BondQuery::DoubleOrAromatic => "2/a",
        BondQuery::Any => "?",
        BondQuery::None => "",
    };
    let topology = match bond.topology {
        BondTopology::Ring => "R",
        BondTopology::Chain => "C",
        BondTopology::Either => "",
    };
    match (query, topology) {
        ("", "") => None,
        ("", tag) | (tag, "") => Some(tag.to_owned()),
        (query, topology) => Some(format!("{query} {topology}")),
    }
}

/// Resolve FR-1.2.1–FR-1.2.3 depictions using measured endpoint label clips.
fn bond_primitives_pt(
    molecule: &Molecule,
    style: &StyleSheet,
    bond: &Bond,
    position: &impl Fn(usize) -> Option<PointPt>,
    from: &[RectPt],
    to: &[RectPt],
) -> Vec<BondPrimitivePt> {
    let (Some(start), Some(end)) = (position(bond.from), position(bond.to)) else {
        return Vec::new();
    };
    depict_bond(
        BondSegmentPt { start, end },
        bond.order,
        bond.stereo,
        style,
        (from, to),
        || bond_segments_pt(molecule, style, bond, position),
    )
}

fn depict_bond(
    axis: BondSegmentPt,
    order: BondOrder,
    stereo: BondStereo,
    style: &StyleSheet,
    (from, to): (&[RectPt], &[RectPt]),
    segments: impl FnOnce() -> Vec<BondSegmentPt>,
) -> Vec<BondPrimitivePt> {
    let BondSegmentPt { start, end } = axis;
    let Some(direction) = (end - start).normalize() else {
        return Vec::new();
    };
    let normal = direction.perp();
    let width = style.line_width_pt;
    let bold = style.bold_width_pt;
    let pitch = style.hash_spacing_pt;
    if stereo != BondStereo::None {
        let spacing = style.bond_spacing_pt();
        let extent = match stereo {
            BondStereo::CrossedDouble => spacing,
            BondStereo::Either => bold,
            BondStereo::PerspectiveBold | BondStereo::PerspectiveHashed => bold,
            _ => bold.max(width),
        };
        let Some(seg) = clip_band(axis, direction, extent * 0.5, from, to) else {
            return Vec::new();
        };
        let available = seg.start.distance_to(seg.end);
        return match stereo {
            BondStereo::Up => {
                let tip = normal * (width.min(available) * 0.5);
                let base = normal * (bold.min(available) * 0.5);
                vec![BondPrimitivePt::Polygon(vec![
                    seg.start - tip,
                    seg.start + tip,
                    seg.end + base,
                    seg.end - base,
                ])]
            }
            BondStereo::Down => hashes(
                seg,
                normal,
                pitch,
                width.min(available),
                bold.min(available),
                width,
            ),
            BondStereo::PerspectiveHashed => {
                let bar = bold.min(available);
                hashes(seg, normal, pitch, bar, bar, width)
            }
            BondStereo::Either => vec![wave(seg, normal, pitch, 0.5 * bold, width)],
            BondStereo::CrossedDouble => [-0.5, 0.5]
                .map(|sign| {
                    let offset = normal * (spacing.min(available) * sign);
                    solid(
                        BondSegmentPt {
                            start: seg.start + offset,
                            end: seg.end - offset,
                        },
                        width,
                    )
                })
                .to_vec(),
            BondStereo::PerspectiveBold => vec![solid(seg, bold)],
            BondStereo::None => unreachable!(),
        };
    }

    if order == BondOrder::Dative {
        let max_head = (2. * bold).min(0.4 * start.distance_to(end));
        let Some(seg) = clip_band(axis, direction, 0.45 * max_head, from, to) else {
            return Vec::new();
        };
        let head_length = max_head.min(0.4 * seg.start.distance_to(seg.end));
        let base = seg.end - direction * head_length;
        let half = normal * (0.45 * head_length);
        return vec![
            solid(
                BondSegmentPt {
                    start: seg.start,
                    end: base,
                },
                width,
            ),
            BondPrimitivePt::Polygon(vec![seg.end, base + half, base - half]),
        ];
    }
    let segments = segments();
    clip_bond_segments(axis, &segments, from, to)
        .into_iter()
        .enumerate()
        .map(|(i, segment)| {
            let (width_pt, pattern) = match order {
                BondOrder::Aromatic if i == 1 => (
                    width,
                    StrokePattern::Dashed {
                        dash_pt: pitch,
                        gap_pt: pitch,
                    },
                ),
                BondOrder::Hydrogen => (
                    width,
                    StrokePattern::Dashed {
                        dash_pt: 1.5 * pitch,
                        gap_pt: pitch,
                    },
                ),
                // Round caps turn a short positive dash into a visible dot.
                BondOrder::Ionic => (
                    width,
                    StrokePattern::Dashed {
                        dash_pt: 0.01 * width,
                        gap_pt: pitch,
                    },
                ),
                BondOrder::ZeroOrder => (
                    0.6 * width,
                    StrokePattern::Dashed {
                        dash_pt: 0.4 * pitch,
                        gap_pt: pitch,
                    },
                ),
                _ => (width, StrokePattern::Solid),
            };
            BondPrimitivePt::Stroke {
                segment,
                width_pt,
                pattern,
            }
        })
        .collect()
}

/// Centroid of the target ligand, in authored molecule coordinates.
fn multi_center_axis_pt(
    mcb: &MultiCenterBond,
    position: &impl Fn(usize) -> Option<PointPt>,
) -> Option<BondSegmentPt> {
    let end = position(mcb.anchor)?;
    let mut positions = mcb
        .targets
        .iter()
        .filter_map(|&id| position(id))
        .filter(|p| p.is_finite());
    let first = positions.next()?;
    let mut start = first.midpoint(positions.next()?);
    for (index, p) in positions.enumerate() {
        start = start.lerp(p, 1.0 / (index + 3) as f64);
    }
    Some(BondSegmentPt { start, end })
}

/// Keep the circle inside irregular rings. A collapsed polygon, or a deeply
/// concave one whose centroid lies outside it, has no centered interior circle.
fn ring_circle_radius(vertices: &[PointPt], center: PointPt) -> Option<f64> {
    let mut inside = false;
    let mut nearest = f64::INFINITY;
    for (&a, &b) in vertices.iter().zip(vertices.iter().cycle().skip(1)) {
        if (a.y > center.y) != (b.y > center.y)
            && center.x < a.x + (center.y - a.y) / (b.y - a.y) * (b.x - a.x)
        {
            inside = !inside;
        }
        let edge = b - a;
        let direction = edge.normalize()?;
        let projection = (center - a).dot(direction).clamp(0.0, edge.length());
        nearest = nearest.min(center.distance_to(a + direction * projection));
    }
    let radius = nearest * 0.6;
    (inside && radius > 0.0).then_some(radius)
}

fn coordination_ring<'a>(rings: &'a RingInfo, targets: &[usize]) -> Option<&'a [usize]> {
    let targets: BTreeSet<_> = targets.iter().copied().collect();
    rings
        .atom_rings(*targets.first()?)
        .iter()
        .map(|id| rings.rings[id.as_usize()].atoms.as_slice())
        .find(|atoms| atoms.len() == targets.len() && atoms.iter().all(|id| targets.contains(id)))
}

fn coordination_circle(
    ring: &[usize],
    position: &impl Fn(usize) -> Option<PointPt>,
    center: PointPt,
    width_pt: f64,
) -> Option<BondPrimitivePt> {
    let vertices = ring
        .iter()
        .map(|&id| position(id))
        .collect::<Option<Vec<_>>>()?;
    Some(BondPrimitivePt::Circle {
        center,
        radius_pt: ring_circle_radius(&vertices, center)?,
        width_pt,
    })
}

fn multi_center_primitives_pt(
    style: &StyleSheet,
    rings: Option<&RingInfo>,
    mcb: &MultiCenterBond,
    position: &impl Fn(usize) -> Option<PointPt>,
    anchor_clips: &[RectPt],
) -> Vec<BondPrimitivePt> {
    let Some(axis) = multi_center_axis_pt(mcb, position) else {
        return Vec::new();
    };
    let ring = rings.and_then(|rings| coordination_ring(rings, &mcb.targets));
    let width_pt = style.line_width_pt;
    let mut primitives = Vec::new();
    if let Some(circle) =
        ring.and_then(|ring| coordination_circle(ring, position, axis.start, width_pt))
    {
        primitives.push(circle);
    }
    if let Some(segment) = clip_bond_segment(axis, &[], anchor_clips) {
        let pattern = StrokePattern::Dashed {
            dash_pt: if mcb.kind == MultiCenterKind::Coordination {
                style.hash_spacing_pt
            } else {
                2. * style.hash_spacing_pt
            },
            gap_pt: style.hash_spacing_pt,
        };
        primitives.push(BondPrimitivePt::Stroke {
            segment,
            width_pt,
            pattern,
        });
    }
    primitives
}

fn largest_gap_direction(mut angles: Vec<f64>) -> Vec2Pt {
    use std::f64::consts::{FRAC_PI_4, TAU};
    if angles.is_empty() {
        return Vec2Pt::from_angle(-FRAC_PI_4);
    }
    angles.sort_unstable_by(f64::total_cmp);
    let mut max_gap = -1.0;
    let mut bisector = 0.0;
    for (i, &a) in angles.iter().enumerate() {
        let b = angles.get(i + 1).copied().unwrap_or(angles[0] + TAU);
        if b - a > max_gap {
            max_gap = b - a;
            bisector = a + max_gap * 0.5;
        }
    }
    Vec2Pt::from_angle(bisector)
}

fn bond_badge_normal(
    molecule: &Molecule,
    rings: &RingInfo,
    index: usize,
    bond: &Bond,
    position: &impl Fn(usize) -> Option<PointPt>,
    normal: Vec2Pt,
) -> Vec2Pt {
    // Perceived rings include macrocycles. Ring atoms follow the cyclic walk,
    // so its signed area gives the interior side even at a concave edge.
    if let Some(id) = rings.bond_rings(index).first() {
        let atoms = &rings.rings[id.as_usize()].atoms;
        if let Some(points) = atoms
            .iter()
            .map(|&id| position(id))
            .collect::<Option<Vec<_>>>()
            && let Some(i) = atoms.iter().position(|&id| id == bond.from)
        {
            let origin = points[i];
            let area: f64 = points
                .iter()
                .zip(points.iter().cycle().skip(1))
                .map(|(&a, &b)| (a - origin).cross(b - origin))
                .sum();
            if area.abs() > 1e-9 {
                let forward = atoms[(i + 1) % atoms.len()] == bond.to;
                return if (area > 0.0) == forward {
                    -normal
                } else {
                    normal
                };
            }
        }
    }
    let crowding: f64 = [bond.from, bond.to]
        .into_iter()
        .flat_map(|id| {
            molecule
                .incident_bonds(id)
                .filter(|(i, _)| *i != index)
                .map(|(_, edge)| edge)
                .filter_map(move |edge| (position(edge.other(id)?)? - position(id)?).normalize())
        })
        .map(|v| v.dot(normal))
        .sum();
    if crowding > 1e-9
        || (crowding.abs() <= 1e-9 && (normal.y > 0.0 || (normal.y == 0.0 && normal.x < 0.0)))
    {
        -normal
    } else {
        normal
    }
}

enum BadgeObstacle {
    Label(RectPt),
    Bond(BondSegmentPt, f64),
}

/// Distances along a placement ray where the measured badge overlaps an
/// obstacle. The separating axes are x and y for two rectangles, plus the
/// segment normal for a bond. Expanding the badge by the margin on each
/// axis keeps the resulting ink clear of both the label and the bond stroke.
fn blocked_interval(
    obstacle: &BadgeObstacle,
    origin: PointPt,
    ray: Vec2Pt,
    half: Vec2Pt,
) -> Option<(f64, f64)> {
    let (a, b, normal, radius) = match obstacle {
        BadgeObstacle::Label(rect) => (rect.min, rect.max, None, 0.),
        BadgeObstacle::Bond(segment, radius) => (
            segment.start,
            segment.end,
            (segment.end - segment.start).normalize().map(Vec2Pt::perp),
            *radius,
        ),
    };
    let (mut enter, mut exit) = (0.0_f64, f64::INFINITY);
    for axis in [Some(Vec2Pt::new(1., 0.)), Some(Vec2Pt::new(0., 1.)), normal]
        .into_iter()
        .flatten()
    {
        let (a, b) = ((a - origin).dot(axis), (b - origin).dot(axis));
        let extent = axis.x.abs() * half.x + axis.y.abs() * half.y + radius;
        let (lo, hi) = (a.min(b) - extent, a.max(b) + extent);
        let speed = ray.dot(axis);
        if speed.abs() < 1e-12 {
            if lo > 0. || hi < 0. {
                return None;
            }
        } else {
            let (a, b) = (lo / speed, hi / speed);
            enter = enter.max(a.min(b));
            exit = exit.min(a.max(b));
            if enter > exit {
                return None;
            }
        }
    }
    Some((enter, exit))
}

fn badge_center(
    origin: PointPt,
    ray: Vec2Pt,
    half: Vec2Pt,
    obstacles: &[BadgeObstacle],
) -> PointPt {
    let mut intervals: Vec<_> = obstacles
        .iter()
        .filter_map(|o| blocked_interval(o, origin, ray, half))
        .collect();
    intervals.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut distance = half.x * ray.x.abs() + half.y * ray.y.abs();
    for (enter, exit) in intervals {
        if enter > distance {
            break;
        }
        distance = distance.max(exit + 1e-4);
    }
    origin + ray * distance
}

/// Return the visible intervals in stroke order. Checking every label also
/// handles drawings where a bond passes behind an unrelated atom.
fn visible_segments(segment: BondSegmentPt, boxes: &[RectPt]) -> Vec<BondSegmentPt> {
    let mut cuts: Vec<_> = boxes
        .iter()
        .filter_map(|&r| clip_segment_against_rect(segment, r))
        .collect();
    if cuts.is_empty() {
        return vec![segment];
    }
    cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut result = Vec::new();
    let mut cursor: f64 = 0.;
    for (enter, exit) in cuts {
        result.extend(clipped_interval(segment, cursor, enter));
        cursor = cursor.max(exit);
    }
    result.extend(clipped_interval(segment, cursor, 1.));
    result
}

/// Divide a convex polygon at an axis-aligned line. The two outputs share
/// the cut edge so clipping never changes the original wedge's taper.
fn split_polygon(
    points: &[PointPt],
    signed_distance: impl Fn(PointPt) -> f64,
) -> (Vec<PointPt>, Vec<PointPt>) {
    let mut inside = Vec::new();
    let mut outside = Vec::new();
    for (&a, &b) in points.iter().zip(points.iter().cycle().skip(1)) {
        let (da, db) = (signed_distance(a), signed_distance(b));
        if da >= 0. {
            inside.push(a);
        } else {
            outside.push(a);
        }
        if (da > 0. && db < 0.) || (da < 0. && db > 0.) {
            let crossing = a.lerp(b, da / (da - db));
            inside.push(crossing);
            outside.push(crossing);
        } else if da == 0. {
            outside.push(a);
        }
    }
    (inside, outside)
}

fn outside_polygons(points: Vec<PointPt>, boxes: &[RectPt]) -> Vec<Vec<PointPt>> {
    let mut polygons = vec![points];
    for &r in boxes {
        let mut next = Vec::new();
        for mut piece in polygons {
            if !RectPt::from_iter_points(piece.iter().copied()).is_some_and(|b| b.intersects(r)) {
                next.push(piece);
                continue;
            }
            // Save each exterior strip; only the interior still needs checking.
            for side in 0..4 {
                let (inside, outside) = split_polygon(&piece, |p| match side {
                    0 => p.x - r.min.x,
                    1 => r.max.x - p.x,
                    2 => p.y - r.min.y,
                    _ => r.max.y - p.y,
                });
                if outside.len() >= 3 {
                    next.push(outside);
                }
                piece = inside;
                if piece.len() < 3 {
                    break;
                }
            }
        }
        polygons = next;
    }
    polygons
}

fn visible_circle(
    center: PointPt,
    radius: f64,
    stroke: StrokeStyle,
    boxes: &[RectPt],
    output: &mut Vec<ScenePrimitive>,
) {
    use std::f64::consts::{PI, TAU};
    let mut angles = vec![0., TAU];
    let bounds = RectPt::from_center_size(center, 2. * radius, 2. * radius);
    for rect in boxes.iter().filter(|r| r.intersects(bounds)) {
        for x in [rect.min.x, rect.max.x] {
            let cosine = (x - center.x) / radius;
            if cosine.abs() <= 1. {
                let a = cosine.acos();
                angles.extend([a, TAU - a]);
            }
        }
        for y in [rect.min.y, rect.max.y] {
            let sine = (y - center.y) / radius;
            if sine.abs() <= 1. {
                let a = sine.asin();
                angles.extend([a.rem_euclid(TAU), (PI - a).rem_euclid(TAU)]);
            }
        }
    }
    angles.sort_by(f64::total_cmp);
    let mut arcs: Vec<(f64, f64)> = Vec::new();
    for a in angles.windows(2).filter(|a| a[0] < a[1]) {
        let probe = center + Vec2Pt::from_angle(a[0].midpoint(a[1])) * radius;
        if boxes.iter().any(|r| r.contains_point(probe)) {
            continue;
        }
        if let Some(last) = arcs.last_mut()
            && last.1 == a[0]
        {
            last.1 = a[1];
        } else {
            arcs.push((a[0], a[1]));
        }
    }
    if arcs.as_slice() == [(0., TAU)] {
        output.push(ScenePrimitive::Circle {
            center,
            radius_pt: radius,
            stroke: Some(stroke),
            fill: None,
        });
    } else {
        output.extend(arcs.into_iter().map(|(start_angle_rad, end_angle_rad)| {
            ScenePrimitive::Arc {
                center,
                radius_pt: radius,
                start_angle_rad,
                end_angle_rad,
                stroke,
            }
        }));
    }
}

fn emit(
    primitive: BondPrimitivePt,
    color: ColorRgba,
    boxes: &[RectPt],
    output: &mut Vec<ScenePrimitive>,
) {
    // Include the stroke radius, so thick strokes and round caps clear the
    // same tight glyph bounds as filled wedges. Discard distant rectangles
    // once per primitive (especially important for many-sample waves).
    let (bounds, radius) = match &primitive {
        BondPrimitivePt::Stroke {
            segment, width_pt, ..
        } => (
            RectPt::from_points(segment.start, segment.end),
            0.5 * width_pt,
        ),
        BondPrimitivePt::Polygon(points) => (
            RectPt::from_iter_points(points.iter().copied()).unwrap_or_default(),
            0.,
        ),
        BondPrimitivePt::Polyline { points, width_pt } => (
            RectPt::from_iter_points(points.iter().copied()).unwrap_or_default(),
            0.5 * width_pt,
        ),
        BondPrimitivePt::Circle {
            center,
            radius_pt,
            width_pt,
        } => (
            RectPt::from_center_size(*center, 2. * radius_pt, 2. * radius_pt),
            0.5 * width_pt,
        ),
    };
    let nearby: Vec<_> = boxes
        .iter()
        .map(|r| r.expand(radius))
        .filter(|r| r.intersects(bounds))
        .collect();
    let boxes = &nearby;
    let stroke = |width_pt, dash| StrokeStyle {
        color,
        width_pt,
        dash,
    };
    match primitive {
        BondPrimitivePt::Stroke {
            segment,
            width_pt,
            pattern,
        } => {
            let dash = match pattern {
                StrokePattern::Solid => None,
                StrokePattern::Dashed { dash_pt, gap_pt } => Some(StrokeDash { dash_pt, gap_pt }),
            };
            output.extend(visible_segments(segment, boxes).into_iter().map(|s| {
                ScenePrimitive::Line {
                    from: s.start,
                    to: s.end,
                    stroke: stroke(width_pt, dash),
                }
            }));
        }
        BondPrimitivePt::Polygon(points) => {
            output.extend(outside_polygons(points, boxes).into_iter().map(|points| {
                ScenePrimitive::Polygon {
                    points,
                    fill: color,
                    stroke: None,
                }
            }))
        }
        BondPrimitivePt::Polyline { points, width_pt } => {
            let mut paths: Vec<Vec<PointPt>> = Vec::new();
            for pair in points.windows(2) {
                for s in visible_segments(
                    BondSegmentPt {
                        start: pair[0],
                        end: pair[1],
                    },
                    boxes,
                ) {
                    if let Some(last) = paths.last_mut()
                        && last.last() == Some(&s.start)
                    {
                        last.push(s.end);
                    } else {
                        paths.push(vec![s.start, s.end]);
                    }
                }
            }
            output.extend(paths.into_iter().map(|points| ScenePrimitive::Polyline {
                points,
                closed: false,
                stroke: stroke(width_pt, None),
                fill: None,
            }));
        }
        BondPrimitivePt::Circle {
            center,
            radius_pt,
            width_pt,
        } => visible_circle(center, radius_pt, stroke(width_pt, None), boxes, output),
    }
}

/// Collision geometry shared by bond-query, stereochemistry and atom-index badges.
pub(super) struct BadgePlacement<'a> {
    molecule: &'a Molecule,
    options: &'a DepictOptions,
    boxes: &'a BTreeMap<usize, RectPt>,
    rings: OnceCell<RingInfo>,
    obstacles: Vec<BadgeObstacle>,
}

impl<'a> BadgePlacement<'a> {
    pub(super) fn new(
        molecule: &'a Molecule,
        options: &'a DepictOptions,
        boxes: &'a BTreeMap<usize, RectPt>,
        bonds: &[ScenePrimitive],
        multi: &[ScenePrimitive],
        existing_badges: &[ScenePrimitive],
    ) -> Self {
        let mut obstacles: Vec<_> = boxes.values().copied().map(BadgeObstacle::Label).collect();
        for primitive in bonds.iter().chain(multi).chain(existing_badges) {
            match primitive {
                ScenePrimitive::Line { from, to, stroke } => {
                    obstacles.push(BadgeObstacle::Bond(
                        BondSegmentPt {
                            start: *from,
                            end: *to,
                        },
                        0.5 * stroke.width_pt,
                    ));
                }
                ScenePrimitive::Polyline { points, stroke, .. } => {
                    obstacles.extend(points.windows(2).map(|p| {
                        BadgeObstacle::Bond(
                            BondSegmentPt {
                                start: p[0],
                                end: p[1],
                            },
                            0.5 * stroke.width_pt,
                        )
                    }));
                }
                _ => obstacles.extend(primitive.paint_bounds().map(BadgeObstacle::Label)),
            }
        }
        Self {
            molecule,
            options,
            boxes,
            rings: OnceCell::new(),
            obstacles,
        }
    }

    pub(super) fn atom(&mut self, id: usize, label: &str) -> Option<ScenePrimitive> {
        let center = self.molecule.atom(id)?.position?;
        let angles = self
            .molecule
            .neighbors(id)
            .filter_map(|id| {
                Some(
                    (self.molecule.atom(id)?.position? - center)
                        .normalize()?
                        .angle(),
                )
            })
            .collect();
        let ray = largest_gap_direction(angles);
        let style = &self.options.style;
        let clearance = self.boxes.get(&id).map_or(style.line_width_pt * 0.5, |r| {
            let corner = PointPt::new(
                if ray.x < 0. { r.min.x } else { r.max.x },
                if ray.y < 0. { r.min.y } else { r.max.y },
            );
            (corner - center).dot(ray).max(0.)
        });
        let anchor = center + ray * (clearance + style.margin_width_pt);
        Some(self.place(anchor, ray, label))
    }

    pub(super) fn bond(&mut self, id: usize, label: &str) -> Option<ScenePrimitive> {
        let bond = self.molecule.bond(id)?;
        let position = |i| self.molecule.atom(i)?.position;
        let (a, b) = (position(bond.from)?, position(bond.to)?);
        let normal = (b - a).normalize()?.perp();
        let rings = self.rings.get_or_init(|| self.molecule.rings());
        let ray = bond_badge_normal(self.molecule, rings, id, bond, &position, normal);
        let style = &self.options.style;
        let clearance =
            style.margin_width_pt + 0.5 * (style.line_width_pt + style.bond_spacing_pt());
        Some(self.place(a.midpoint(b) + ray * clearance, ray, label))
    }

    fn place(&mut self, anchor: PointPt, ray: Vec2Pt, label: &str) -> ScenePrimitive {
        let style = &self.options.style;
        let mut text = plain_text(
            anchor,
            TextAnchor::Middle,
            label,
            &style.stereo_label_font,
            self.options.theme.foreground(),
        );
        let half = Vec2Pt::new(
            0.5 * text.bounds.width() + style.margin_width_pt,
            0.5 * text.bounds.height() + style.margin_width_pt,
        );
        let center = badge_center(anchor, ray, half, &self.obstacles);
        let delta = center - text.bounds.center();
        text.origin += delta;
        text.bounds.min += delta;
        text.bounds.max += delta;
        self.obstacles.push(BadgeObstacle::Label(text.bounds));
        ScenePrimitive::Text(text)
    }
}

pub(super) fn build(
    molecule: &Molecule,
    options: &DepictOptions,
    boxes: &BTreeMap<usize, RectPt>,
) -> (
    Vec<ScenePrimitive>,
    Vec<ScenePrimitive>,
    Vec<ScenePrimitive>,
) {
    let style = &options.style;
    let margin = style.margin_width_pt.max(0.0001);
    let clips: BTreeMap<_, _> = boxes
        .iter()
        .map(|(&id, r)| (id, r.expand(margin)))
        .collect();
    let obstacles: Vec<_> = clips.values().copied().collect();
    let position = |id| molecule.atom(id)?.position;
    let color = options.theme.foreground();
    let mut bonds = Vec::new();
    let mut multi = Vec::new();
    for bond in molecule.bonds() {
        let from = clips.get(&bond.from).copied();
        let to = clips.get(&bond.to).copied();
        for shape in bond_primitives_pt(
            molecule,
            style,
            bond,
            &position,
            from.as_slice(),
            to.as_slice(),
        ) {
            emit(shape, color, &obstacles, &mut bonds);
        }
    }
    let rings = OnceCell::new();
    for mcb in molecule.multi_center_bonds() {
        let ligand_rings = (mcb.kind == MultiCenterKind::Coordination)
            .then(|| rings.get_or_init(|| molecule.rings()));
        let anchor = clips.get(&mcb.anchor).copied();
        for shape in
            multi_center_primitives_pt(style, ligand_rings, mcb, &position, anchor.as_slice())
        {
            emit(shape, color, &obstacles, &mut multi);
        }
    }
    let mut placement = None;
    let badges = molecule
        .bonds()
        .iter()
        .enumerate()
        .filter_map(|(i, bond)| {
            let label = format_bond_query_badge(bond)?;
            placement
                .get_or_insert_with(|| {
                    BadgePlacement::new(molecule, options, boxes, &bonds, &multi, &[])
                })
                .bond(i, &label)
        })
        .collect();
    (bonds, multi, badges)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Atom, ChemResult, MolBuilder, SceneLayer, VectorScene};

    fn pair(element: u8, order: BondOrder, stereo: BondStereo) -> ChemResult<MolBuilder> {
        let mut builder = MolBuilder::new();
        let a = builder.add_atom(Atom::new(6)?.with_position(PointPt::ZERO));
        let b = builder.add_atom(Atom::new(element)?.with_position(PointPt::new(60., 0.)));
        let mut bond = Bond::new(a, b, order);
        bond.stereo = stereo;
        builder.add_bond(bond);
        Ok(builder)
    }

    fn layer(scene: &VectorScene, layer: SceneLayer) -> &[ScenePrimitive] {
        &scene
            .layers
            .iter()
            .find(|(name, _)| *name == layer)
            .unwrap()
            .1
    }

    // FR-1.2.1–FR-1.2.3
    #[test]
    fn chemical_orders_and_stereobonds_render_distinct_geometry() -> ChemResult<()> {
        use BondOrder::*;
        for (order, stereo, tag, count) in [
            (Single, BondStereo::None, "<line ", 1),
            (Double, BondStereo::None, "<line ", 2),
            (Triple, BondStereo::None, "<line ", 3),
            (Quadruple, BondStereo::None, "<line ", 4),
            (Aromatic, BondStereo::None, "stroke-dasharray=", 1),
            (Hydrogen, BondStereo::None, "stroke-dasharray=", 1),
            (Ionic, BondStereo::None, "stroke-dasharray=", 1),
            (ZeroOrder, BondStereo::None, "stroke-dasharray=", 1),
            (Dative, BondStereo::None, "<polygon ", 1),
            (Single, BondStereo::Up, "<polygon ", 1),
            (Single, BondStereo::Either, "<polyline ", 1),
            (Double, BondStereo::CrossedDouble, "<line ", 2),
            (Single, BondStereo::PerspectiveBold, "<line ", 1),
        ] {
            let svg = pair(6, order, stereo)?.build()?.to_svg()?;
            assert_eq!(
                svg.matches(tag).count(),
                count,
                "{order:?} {stereo:?} {svg}"
            );
        }
        for stereo in [BondStereo::Down, BondStereo::PerspectiveHashed] {
            let options = DepictOptions::default();
            let scene = pair(6, Single, stereo)?.build()?.to_scene(&options)?;
            let lines: Vec<_> = layer(&scene, SceneLayer::Bonds)
                .iter()
                .map(|p| {
                    let ScenePrimitive::Line { from, to, .. } = p else {
                        panic!("expected hash stroke")
                    };
                    (from.midpoint(*to), from.distance_to(*to))
                })
                .collect();
            assert!(lines.len() > 3);
            for pair in lines.windows(2) {
                assert!(
                    (pair[1].0.distance_to(pair[0].0) - options.style.hash_spacing_pt).abs() < 1e-8
                );
                if stereo == BondStereo::Down {
                    assert!(pair[1].1 > pair[0].1);
                } else {
                    assert!((pair[1].1 - pair[0].1).abs() < 1e-8);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn bonds_clip_against_endpoint_and_intervening_labels() -> ChemResult<()> {
        for (order, stereo) in [
            (BondOrder::Double, BondStereo::None),
            (BondOrder::Triple, BondStereo::None),
            (BondOrder::Single, BondStereo::Up),
            (BondOrder::Single, BondStereo::Either),
            (BondOrder::Dative, BondStereo::None),
        ] {
            let mut builder = pair(8, order, stereo)?;
            builder.add_atom(Atom::new(17)?.with_position(PointPt::new(25., 0.)));
            let options = DepictOptions::default();
            let scene = builder.build()?.to_scene(&options)?;
            let bonds = layer(&scene, SceneLayer::Bonds);
            assert!(!bonds.is_empty());
            assert_eq!(scene.atom_label_boxes.len(), 2);
            let clear = |start, end| {
                for rect in scene.atom_label_boxes.values() {
                    assert!(
                        clip_segment_against_rect(
                            BondSegmentPt { start, end },
                            rect.expand(options.style.margin_width_pt - 1e-7)
                        )
                        .is_none()
                    );
                }
            };
            for primitive in bonds {
                match primitive {
                    ScenePrimitive::Line { from, to, .. } => clear(*from, *to),
                    ScenePrimitive::Polyline { points, .. } => {
                        for p in points.windows(2) {
                            clear(p[0], p[1]);
                        }
                    }
                    ScenePrimitive::Polygon { points, .. } => {
                        for (&a, &b) in points.iter().zip(points.iter().cycle().skip(1)) {
                            clear(a, b);
                        }
                    }
                    _ => panic!("unexpected bond geometry"),
                }
            }
        }
        Ok(())
    }

    #[test]
    fn benzene_and_naphthalene_place_the_second_stroke_inside_a_ring() -> ChemResult<()> {
        for smiles in ["C1=CC=CC=C1", "C1=CC2=CC=CC=C2C=C1", "c1ccc2ccccc2c1"] {
            let molecule = Molecule::from_smiles(smiles)?.generate_2d_coords()?;
            let style = StyleSheet::default();
            let rings = molecule.rings();
            let position = |i| molecule.atom(i)?.position;
            let mut inner_count = 0;
            for (i, bond) in molecule
                .bonds()
                .iter()
                .enumerate()
                .filter(|(_, b)| matches!(b.order, BondOrder::Double | BondOrder::Aromatic))
            {
                let segments = bond_segments_pt(&molecule, &style, bond, &position);
                let [outer, inner] = segments.as_slice() else {
                    panic!("missing ring inset for bond {i} of {smiles}")
                };
                let axis = (outer.end - outer.start).normalize().unwrap();
                assert!((inner.end - inner.start).dot(axis) < outer.start.distance_to(outer.end));
                assert!(
                    ((inner.start - outer.start).dot(axis.perp()).abs() - style.bond_spacing_pt())
                        .abs()
                        < 1e-8
                );
                assert!(
                    rings.bond_rings(i).iter().any(|r| {
                        let ring = &rings.rings[r.as_usize()].atoms;
                        [inner.start, inner.end].iter().all(|q| {
                            let mut sides =
                                ring.iter()
                                    .zip(ring.iter().cycle().skip(1))
                                    .map(|(&a, &b)| {
                                        let (a, b) = (position(a).unwrap(), position(b).unwrap());
                                        (b - a).cross(*q - a)
                                    });
                            sides.clone().all(|v| v > 0.) || sides.all(|v| v < 0.)
                        })
                    }),
                    "{smiles} bond {i}"
                );
                inner_count += 1;
            }
            assert!(inner_count >= 3);
        }
        Ok(())
    }

    #[test]
    fn query_and_topology_badges_render_without_stereo_options() -> ChemResult<()> {
        for (query, topology, expected) in [
            (BondQuery::SingleOrDouble, BondTopology::Ring, "1/2 R"),
            (BondQuery::SingleOrAromatic, BondTopology::Chain, "1/a C"),
            (BondQuery::DoubleOrAromatic, BondTopology::Either, "2/a"),
            (BondQuery::Any, BondTopology::Either, "?"),
        ] {
            let mut builder = pair(6, BondOrder::Single, BondStereo::None)?;
            let bond = builder.bond_mut(0).unwrap();
            bond.query = query;
            bond.topology = topology;
            let scene = builder.build()?.to_scene(&DepictOptions::default())?;
            assert!(
                matches!(layer(&scene, SceneLayer::Badges), [ScenePrimitive::Text(label)] if label.spans[0].text == expected)
            );
        }
        Ok(())
    }

    #[test]
    fn multi_center_axis_targets_centroid_and_coordination_shows_ring_circle() -> ChemResult<()> {
        for kind in [
            MultiCenterKind::Coordination,
            MultiCenterKind::VariableAttachment,
        ] {
            let mut builder = MolBuilder::new();
            for i in 0..5 {
                let p = Vec2Pt::from_angle(std::f64::consts::TAU * f64::from(i) / 5.) * 15.;
                builder.add_atom(Atom::new(6)?.with_position(p.to_point()));
            }
            for i in 0..5 {
                builder.add_bond_with_order(i, (i + 1) % 5, BondOrder::Single);
            }
            let anchor = builder.add_atom(Atom::new(26)?.with_position(PointPt::new(40., 0.)));
            builder.add_multi_center_bond(MultiCenterBond::new(kind, anchor, (0..5).collect()));
            let scene = builder.build()?.to_scene(&DepictOptions::default())?;
            let multi = layer(&scene, SceneLayer::MultiCenterBonds);
            assert_eq!(
                multi
                    .iter()
                    .any(|p| matches!(p, ScenePrimitive::Circle { .. })),
                kind == MultiCenterKind::Coordination
            );
            assert!(multi.iter().any(|p| matches!(p, ScenePrimitive::Line { from, to, stroke } if (*from - scene.origin_offset_pt).distance_to(PointPt::ZERO) < 1e-8 && to.x > from.x && stroke.dash.is_some())));
        }
        Ok(())
    }
}
