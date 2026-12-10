//! Device-independent scene geometry and deterministic atom-label measurement.
use super::DepictOptions;
use crate::{
    Atom, BondOrder, ChemError, ChemResult, ColorRgba, FontSpec, Molecule, PointPt, RadicalState,
    RectPt, Vec2Pt,
};
use std::collections::BTreeMap;

#[derive(Debug, Default, Copy, Clone, PartialEq, Eq)]
pub enum VerticalScript {
    #[default]
    Normal,
    Superscript,
    Subscript,
}

#[derive(Debug, Copy, Clone, PartialEq)]
pub struct StrokeDash {
    pub dash_pt: f64,
    pub gap_pt: f64,
}

#[derive(Debug, Copy, Clone, PartialEq)]
pub struct StrokeStyle {
    pub color: ColorRgba,
    pub width_pt: f64,
    pub dash: Option<StrokeDash>,
}

#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub enum TextAnchor {
    Start,
    Middle,
    End,
}

#[derive(Debug, Clone, PartialEq)]
pub struct SceneTextSpan {
    pub text: String,
    pub font_family: String,
    /// Rendered size, including script scaling.
    pub font_size_pt: f64,
    pub bold: bool,
    pub italic: bool,
    pub underline: bool,
    pub script: VerticalScript,
    pub color: ColorRgba,
    /// Baseline displacement relative to the text origin (positive downward).
    pub dy_pt: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct SceneText {
    pub origin: PointPt,
    pub anchor: TextAnchor,
    pub spans: Vec<SceneTextSpan>,
    pub bounds: RectPt,
}

#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub enum SceneLayer {
    Highlights,
    Bonds,
    MultiCenterBonds,
    Atoms,
    Badges,
}

#[derive(Debug, Clone, PartialEq)]
pub enum ScenePrimitive {
    Line {
        from: PointPt,
        to: PointPt,
        stroke: StrokeStyle,
    },
    Polyline {
        points: Vec<PointPt>,
        closed: bool,
        stroke: StrokeStyle,
        fill: Option<ColorRgba>,
    },
    Polygon {
        points: Vec<PointPt>,
        fill: ColorRgba,
        stroke: Option<StrokeStyle>,
    },
    Circle {
        center: PointPt,
        radius_pt: f64,
        stroke: Option<StrokeStyle>,
        fill: Option<ColorRgba>,
    },
    Ellipse {
        center: PointPt,
        radius_x_pt: f64,
        radius_y_pt: f64,
        stroke: Option<StrokeStyle>,
        fill: Option<ColorRgba>,
    },
    Arc {
        center: PointPt,
        radius_pt: f64,
        start_angle_rad: f64,
        end_angle_rad: f64,
        stroke: StrokeStyle,
    },
    Rect {
        origin: PointPt,
        width_pt: f64,
        height_pt: f64,
        corner_radius_pt: f64,
        stroke: Option<StrokeStyle>,
        fill: Option<ColorRgba>,
    },
    Text(SceneText),
    Rotated {
        origin: PointPt,
        angle_rad: f64,
        primitive: Box<ScenePrimitive>,
    },
}

#[derive(Debug, Clone, PartialEq)]
pub struct VectorScene {
    pub width_pt: f64,
    pub height_pt: f64,
    /// Bounds of the painted content in original input coordinates.
    pub content_bounds_pt: RectPt,
    pub origin_offset_pt: Vec2Pt,
    pub background: Option<ColorRgba>,
    pub atom_label_boxes: BTreeMap<usize, RectPt>,
    pub layers: Vec<(SceneLayer, Vec<ScenePrimitive>)>,
}

// Advances in thousandths of an em, ordered by printable ASCII code point.
// Helvetica and Times Roman are the metric references for the two families.
const SANS: [u16; 95] = [
    278, 278, 355, 556, 556, 889, 667, 191, 333, 333, 389, 584, 278, 333, 278, 278, 556, 556, 556,
    556, 556, 556, 556, 556, 556, 556, 278, 278, 584, 584, 584, 556, 1015, 667, 667, 722, 722, 667,
    611, 778, 722, 278, 500, 667, 556, 833, 722, 778, 667, 778, 722, 667, 611, 722, 667, 944, 667,
    667, 611, 278, 278, 278, 469, 556, 333, 556, 556, 500, 556, 556, 278, 556, 556, 222, 222, 500,
    222, 833, 556, 556, 556, 556, 333, 500, 278, 556, 500, 722, 500, 500, 500, 334, 260, 334, 584,
];
const SERIF: [u16; 95] = [
    250, 333, 408, 500, 500, 833, 778, 180, 333, 333, 500, 564, 250, 333, 250, 278, 500, 500, 500,
    500, 500, 500, 500, 500, 500, 500, 278, 278, 564, 564, 564, 444, 921, 722, 667, 667, 722, 611,
    556, 722, 722, 333, 389, 722, 611, 889, 722, 722, 556, 722, 667, 556, 611, 722, 722, 944, 722,
    722, 611, 333, 278, 333, 469, 500, 333, 444, 500, 444, 500, 444, 333, 500, 500, 278, 278, 500,
    278, 778, 500, 500, 500, 500, 333, 389, 278, 500, 500, 722, 500, 500, 444, 480, 200, 480, 541,
];

pub(super) fn advance(span: &SceneTextSpan) -> f64 {
    let family = span.font_family.to_ascii_lowercase();
    let table = if family.contains("times") || family.contains("georgia") || family == "serif" {
        &SERIF
    } else {
        &SANS
    };
    let mono = family.contains("mono") || family.contains("courier");
    let em: f64 = span
        .text
        .chars()
        .map(|ch| {
            let width = match ch {
                '\u{300}'..='\u{36f}' => 0,
                _ if mono => 600,
                ' '..='~' => table[ch as usize - 32],
                'Å' => table[33],
                'Δ' => 700,
                'α' | 'β' | 'μ' | 'η' => 580,
                '°' => 400,
                '–' => 556,
                '−' | '±' => 584,
                '•' => 350,
                _ if ch.is_ascii_control() => 0,
                _ if ch as u32 >= 0x2e80 => 1000,
                _ => 600,
            };
            f64::from(width) * 0.001
        })
        .sum();
    em * span.font_size_pt * if span.bold && !mono { 1.045 } else { 1. }
}

fn span(text: &str, font: &FontSpec, script: VerticalScript, color: ColorRgba) -> SceneTextSpan {
    let (factor, offset) = match script {
        VerticalScript::Normal => (1.0, 0.0),
        VerticalScript::Subscript => (0.72, 0.28),
        VerticalScript::Superscript => (0.72, -0.32),
    };
    SceneTextSpan {
        text: text.to_owned(),
        font_family: font.family.clone(),
        font_size_pt: font.size_pt * factor,
        bold: font.bold,
        italic: font.italic,
        underline: false,
        script,
        color,
        dy_pt: font.size_pt * offset,
    }
}
fn layout_text(origin: PointPt, anchor: TextAnchor, spans: Vec<SceneTextSpan>) -> SceneText {
    let width: f64 = spans.iter().map(advance).sum();
    let mut x = origin.x
        - match anchor {
            TextAnchor::Start => 0.,
            TextAnchor::Middle => width / 2.,
            TextAnchor::End => width,
        };
    let mut bounds: Option<RectPt> = None;
    for run in &spans {
        let size = run.font_size_pt;
        let w = advance(run);
        let baseline = origin.y + run.dy_pt;
        // Cap height and descender depth follow the canvas' ink-box convention.
        let ascent = if run.text.contains('Å') { 0.94 } else { 0.74 };
        let descent = if run.text.contains(['g', 'j', 'p', 'q', 'y', 'β', 'η', 'μ']) {
            0.22
        } else if run.underline {
            0.14
        } else {
            0.
        };
        let slant = if run.italic { 0.10 * size } else { 0. };
        let rect = RectPt::from_points(
            PointPt::new(x - slant, baseline - ascent * size),
            PointPt::new(x + w + slant, baseline + descent * size),
        );
        bounds = Some(bounds.map_or(rect, |b| b.union(rect)));
        x += w;
    }
    SceneText {
        origin,
        anchor,
        spans,
        bounds: bounds.unwrap_or(RectPt::from_point(origin)),
    }
}

pub(super) fn plain_text(
    origin: PointPt,
    anchor: TextAnchor,
    text: &str,
    font: &FontSpec,
    color: ColorRgba,
) -> SceneText {
    layout_text(
        origin,
        anchor,
        vec![span(text, font, VerticalScript::Normal, color)],
    )
}

fn atom_visible(molecule: &Molecule, id: usize, atom: &Atom, show_terminal: bool) -> bool {
    if atom.atomic_number() != Some(6)
        || atom.is_query()
        || atom.isotope.is_some()
        || atom.formal_charge != 0
        || atom.radical != RadicalState::None
        || atom.explicit_lone_pairs.is_some()
        || atom.explicit_valence.is_some()
        || atom.atom_map.is_some()
    {
        return true;
    }
    let mut bonds = molecule.incident_bonds(id).map(|(_, bond)| bond);
    let Some(first) = bonds.next() else {
        return true;
    };
    let Some(second) = bonds.next() else {
        return show_terminal;
    };
    if bonds.next().is_some()
        || first.order != BondOrder::Double
        || second.order != BondOrder::Double
    {
        return false;
    }
    let direction = |bond: &crate::Bond| {
        (molecule.atom(bond.other(id)?)?.position? - atom.position?).normalize()
    };
    direction(first)
        .zip(direction(second))
        .is_some_and(|(a, b)| a.dot(b) <= -10_f64.to_radians().cos())
}

#[derive(Clone, Copy, PartialEq)]
enum Side {
    Left,
    Right,
    Above,
    Below,
}

fn hydrogen_side(molecule: &Molecule, id: usize, atom: &Atom, position: PointPt) -> Side {
    let mut dirs = molecule
        .neighbors(id)
        .filter_map(|neighbor| (molecule.atom(neighbor)?.position? - position).normalize())
        .peekable();
    if dirs.peek().is_none() {
        return if matches!(
            atom.atomic_number(),
            Some(8 | 9 | 16 | 17 | 34 | 35 | 52 | 53 | 85)
        ) {
            Side::Left
        } else {
            Side::Right
        };
    }
    const BLOCK: f64 = std::f64::consts::FRAC_1_SQRT_2;
    let (mut left, mut right, mut up, mut down) = (false, false, false, false);
    let mut sum = Vec2Pt::ZERO;
    for d in dirs {
        left |= d.x <= -BLOCK;
        right |= d.x >= BLOCK;
        up |= d.y <= -BLOCK;
        down |= d.y >= BLOCK;
        sum += d;
    }
    if left && right {
        return if (down && !up) || (up == down && sum.y > 1e-6) {
            Side::Above
        } else {
            Side::Below
        };
    }
    if sum.x > 1e-6 {
        Side::Left
    } else {
        Side::Right
    }
}
fn atom_text(
    molecule: &Molecule,
    id: usize,
    atom: &Atom,
    position: PointPt,
    count: u8,
    opts: &DepictOptions,
) -> Vec<SceneText> {
    use VerticalScript::{Normal, Subscript, Superscript};
    let font = &opts.style.atom_label_font;
    let make = |s: &str, script| span(s, font, script, opts.theme.foreground());
    let side = hydrogen_side(molecule, id, atom, position);
    let mut hydrogens = Vec::new();
    if count > 0 && atom.atomic_number().is_some() {
        hydrogens.push(make("H", Normal));
        if count > 1 {
            hydrogens.push(make(&count.to_string(), Subscript));
        }
    }
    let mut runs = Vec::new();
    if side == Side::Left {
        runs.append(&mut hydrogens);
    }
    let symbol = match (atom.atomic_number(), atom.isotope) {
        (Some(1), Some(2)) => "D".into(),
        (Some(1), Some(3)) => "T".into(),
        (Some(_), Some(mass)) => {
            runs.push(make(&mass.to_string(), Superscript));
            atom.kind.label()
        }
        _ => atom.kind.label(),
    };
    let symbol = make(&symbol, Normal);
    let anchor_x = runs.iter().map(advance).sum::<f64>() + advance(&symbol) / 2.0;
    runs.push(symbol);
    if side == Side::Right {
        runs.append(&mut hydrogens);
    }
    if atom.formal_charge != 0 {
        let sign = if atom.formal_charge > 0 { "+" } else { "−" };
        let magnitude = atom.formal_charge.unsigned_abs();
        let charge = if magnitude == 1 {
            sign.to_owned()
        } else {
            format!("{magnitude}{sign}")
        };
        runs.push(make(&charge, Superscript));
    }
    match atom.radical {
        RadicalState::None => (),
        RadicalState::Monoradical => runs.push(make("•", Superscript)),
        RadicalState::DiradicalSinglet => runs.push(make(":", Superscript)),
        RadicalState::DiradicalTriplet => runs.push(make("••", Superscript)),
    }
    let baseline = position + Vec2Pt::new(0., font.size_pt * 0.36);
    let mut texts = vec![layout_text(
        baseline - Vec2Pt::X * anchor_x,
        TextAnchor::Start,
        runs,
    )];
    if let Some(h) = hydrogens.first() {
        let dy = if side == Side::Below {
            0.92
        } else if count > 1 {
            -1.04
        } else {
            -0.92
        };
        texts.push(layout_text(
            baseline + Vec2Pt::new(-advance(h) / 2., dy * font.size_pt),
            TextAnchor::Start,
            hydrogens,
        ));
    }
    texts
}
pub(super) fn atom_labels(
    molecule: &Molecule,
    options: &DepictOptions,
) -> (Vec<ScenePrimitive>, BTreeMap<usize, RectPt>) {
    let mut primitives = Vec::new();
    let mut boxes = BTreeMap::new();
    for (id, (atom, valence)) in molecule.atoms().iter().zip(molecule.valence()).enumerate() {
        if let Some(position) = atom.position
            && atom_visible(molecule, id, atom, options.show_terminal_carbons)
        {
            for text in atom_text(
                molecule,
                id,
                atom,
                position,
                valence.implicit_hydrogens,
                options,
            ) {
                boxes
                    .entry(id)
                    .and_modify(|rect: &mut RectPt| *rect = rect.union(text.bounds))
                    .or_insert(text.bounds);
                primitives.push(ScenePrimitive::Text(text));
            }
        }
    }
    (primitives, boxes)
}

pub(super) fn finish_scene(
    mut layers: Vec<(SceneLayer, Vec<ScenePrimitive>)>,
    mut boxes: BTreeMap<usize, RectPt>,
    options: &DepictOptions,
) -> ChemResult<VectorScene> {
    let invalid_size = || ChemError::ValidationFailed {
        message: "drawing exceeds the finite point coordinate range".into(),
    };
    let mut bounds: Option<RectPt> = None;
    for primitive in layers.iter().flat_map(|(_, items)| items) {
        if let Some(r) = primitive.paint_bounds() {
            if !r.is_finite() {
                return Err(invalid_size());
            }
            bounds = Some(bounds.map_or(r, |b| b.union(r)));
        }
    }
    let padding = if bounds.is_none() {
        options.padding_pt.max(1.0)
    } else {
        options.padding_pt
    };
    let content_bounds_pt = bounds.unwrap_or_default();
    let width_pt = (content_bounds_pt.width() + 2.0 * padding).max(f64::EPSILON);
    let height_pt = (content_bounds_pt.height() + 2.0 * padding).max(f64::EPSILON);
    let origin_offset_pt = Vec2Pt::new(padding, padding) - content_bounds_pt.min.to_vec2();
    if !width_pt.is_finite() || !height_pt.is_finite() || !origin_offset_pt.is_finite() {
        return Err(invalid_size());
    }

    for primitive in layers.iter_mut().flat_map(|(_, items)| items) {
        primitive.translate(origin_offset_pt);
    }
    for rect in boxes.values_mut() {
        rect.min += origin_offset_pt;
        rect.max += origin_offset_pt;
    }
    Ok(VectorScene {
        width_pt,
        height_pt,
        content_bounds_pt,
        origin_offset_pt,
        background: options.theme.background(),
        atom_label_boxes: boxes,
        layers,
    })
}

impl ScenePrimitive {
    /// Includes stroke extents so zero-padding exports still contain all ink.
    pub(super) fn paint_bounds(&self) -> Option<RectPt> {
        use ScenePrimitive::*;
        let (bounds, stroke) = match self {
            Line { from, to, stroke } => (RectPt::from_points(*from, *to), Some(stroke)),
            Polyline { points, stroke, .. } => (
                RectPt::from_iter_points(points.iter().copied())?,
                Some(stroke),
            ),
            Polygon { points, stroke, .. } => (
                RectPt::from_iter_points(points.iter().copied())?,
                stroke.as_ref(),
            ),
            Rect {
                origin,
                width_pt,
                height_pt,
                stroke,
                ..
            } => (
                RectPt::from_points(*origin, *origin + Vec2Pt::new(*width_pt, *height_pt)),
                stroke.as_ref(),
            ),
            Circle {
                center,
                radius_pt,
                stroke,
                ..
            } => (
                RectPt::from_point(*center).expand(*radius_pt),
                stroke.as_ref(),
            ),
            Ellipse {
                center,
                radius_x_pt,
                radius_y_pt,
                stroke,
                ..
            } => (
                RectPt::from_point(*center).expand_xy(*radius_x_pt, *radius_y_pt),
                stroke.as_ref(),
            ),
            Arc {
                center,
                radius_pt,
                start_angle_rad,
                end_angle_rad,
                stroke,
            } => {
                use std::f64::consts::{FRAC_PI_2, TAU};
                let point = |a| *center + Vec2Pt::from_angle(a) * *radius_pt;
                let mut rect = RectPt::from_points(point(*start_angle_rad), point(*end_angle_rad));
                let first = start_angle_rad.min(*end_angle_rad);
                let sweep = (end_angle_rad - start_angle_rad).abs();
                for quadrant in 0..4 {
                    let angle = f64::from(quadrant) * FRAC_PI_2;
                    if (angle - first).rem_euclid(TAU) <= sweep {
                        rect = rect.union_point(point(angle));
                    }
                }
                (rect, Some(stroke))
            }
            Text(text) => return Some(text.bounds),
            Rotated {
                origin,
                angle_rad,
                primitive,
            } => {
                let r = primitive.paint_bounds()?;
                return RectPt::from_iter_points(
                    [
                        r.min,
                        PointPt::new(r.min.x, r.max.y),
                        r.max,
                        PointPt::new(r.max.x, r.min.y),
                    ]
                    .map(|p| p.rotate_around(*origin, *angle_rad)),
                );
            }
        };
        Some(bounds.expand(stroke.map_or(0.0, |s| s.width_pt / 2.0)))
    }

    /// Uniformly scale geometry and paint metrics around the scene origin.
    pub fn scale(&mut self, factor: f64) {
        use ScenePrimitive::*;
        let point = |p: &mut PointPt| *p = (p.to_vec2() * factor).to_point();
        let stroke = match self {
            Line { from, to, stroke } => {
                point(from);
                point(to);
                Some(stroke)
            }
            Polyline { points, stroke, .. } => {
                points.iter_mut().for_each(point);
                Some(stroke)
            }
            Polygon { points, stroke, .. } => {
                points.iter_mut().for_each(point);
                stroke.as_mut()
            }
            Circle {
                center,
                radius_pt,
                stroke,
                ..
            } => {
                point(center);
                *radius_pt *= factor;
                stroke.as_mut()
            }
            Arc {
                center,
                radius_pt,
                stroke,
                ..
            } => {
                point(center);
                *radius_pt *= factor;
                Some(stroke)
            }
            Ellipse {
                center,
                radius_x_pt,
                radius_y_pt,
                stroke,
                ..
            } => {
                point(center);
                *radius_x_pt *= factor;
                *radius_y_pt *= factor;
                stroke.as_mut()
            }
            Rect {
                origin,
                width_pt,
                height_pt,
                corner_radius_pt,
                stroke,
                ..
            } => {
                point(origin);
                *width_pt *= factor;
                *height_pt *= factor;
                *corner_radius_pt *= factor;
                stroke.as_mut()
            }
            Text(text) => {
                point(&mut text.origin);
                point(&mut text.bounds.min);
                point(&mut text.bounds.max);
                for span in &mut text.spans {
                    span.font_size_pt *= factor;
                    span.dy_pt *= factor;
                }
                None
            }
            Rotated {
                origin, primitive, ..
            } => {
                point(origin);
                primitive.scale(factor);
                None
            }
        };
        if let Some(stroke) = stroke {
            stroke.width_pt *= factor;
            if let Some(dash) = &mut stroke.dash {
                dash.dash_pt *= factor;
                dash.gap_pt *= factor;
            }
        }
    }

    pub(super) fn translate(&mut self, offset: Vec2Pt) {
        use ScenePrimitive::*;
        match self {
            Line { from, to, .. } => {
                *from += offset;
                *to += offset;
            }
            Polyline { points, .. } | Polygon { points, .. } => {
                for p in points {
                    *p += offset;
                }
            }
            Circle { center, .. } | Ellipse { center, .. } | Arc { center, .. } => {
                *center += offset
            }
            Rect { origin, .. } => *origin += offset,
            Text(text) => {
                text.origin += offset;
                text.bounds.min += offset;
                text.bounds.max += offset;
            }
            Rotated {
                origin, primitive, ..
            } => {
                *origin += offset;
                primitive.translate(offset);
            }
        }
    }
}

fn group_label(kind: crate::StereoGroupKind, number: u16) -> String {
    match kind {
        crate::StereoGroupKind::Abs => "abs".to_owned(),
        crate::StereoGroupKind::Or => format!("or{number}"),
        crate::StereoGroupKind::And => format!("and{number}"),
    }
}

fn tetrahedral_badge(stereo: &crate::TetrahedralStereo) -> Option<String> {
    use crate::TetrahedralDescriptor::*;
    let descriptor = match stereo.descriptor {
        R => "(R)",
        S => "(S)",
        PseudoR => "(r)",
        PseudoS => "(s)",
        Ambiguous => "(?)",
        Unspecified | Either => "",
    };
    match stereo.group {
        Some(group) => {
            let label = group_label(group.kind, group.group_number);
            Some(if descriptor.is_empty() {
                label
            } else {
                format!("{descriptor} {label}")
            })
        }
        None => (!descriptor.is_empty()).then(|| descriptor.to_owned()),
    }
}

pub(super) fn add_overlays(
    molecule: &Molecule,
    options: &DepictOptions,
    boxes: &BTreeMap<usize, RectPt>,
    bonds: &[ScenePrimitive],
    multi: &[ScenePrimitive],
    badges: &mut Vec<ScenePrimitive>,
    atom_offset: usize,
) {
    if !options.show_stereo_labels && !options.show_atom_indices {
        return;
    }
    let mut placement =
        super::bonds::BadgePlacement::new(molecule, options, boxes, bonds, multi, badges);
    if options.show_stereo_labels {
        use crate::{AxialAxis, AxialDescriptor, DoubleBondDescriptor};
        let stereo = molecule.cip_stereo();
        for group in molecule.stereo_groups() {
            let label = group_label(group.kind, group.group_number);
            for &id in &group.atoms {
                if !stereo.tetrahedral.contains_key(&id) {
                    badges.extend(placement.atom(id, &label));
                }
            }
        }
        for center in stereo.tetrahedral.values() {
            if let Some(label) = tetrahedral_badge(center) {
                badges.extend(placement.atom(center.atom, &label));
            }
        }
        for entry in stereo.double_bonds.values() {
            let label = match entry.descriptor {
                DoubleBondDescriptor::E => "(E)",
                DoubleBondDescriptor::Z => "(Z)",
                DoubleBondDescriptor::SeqCis => "(seqCis)",
                DoubleBondDescriptor::SeqTrans => "(seqTrans)",
                DoubleBondDescriptor::Unspecified
                | DoubleBondDescriptor::Either
                | DoubleBondDescriptor::SmallRingConstrained => continue,
            };
            badges.extend(placement.bond(entry.bond, label));
        }
        for entry in &stereo.axial {
            let label = match entry.descriptor {
                AxialDescriptor::Ra => "(Ra)",
                AxialDescriptor::Sa => "(Sa)",
                AxialDescriptor::Ambiguous => "(?)",
                AxialDescriptor::Unspecified | AxialDescriptor::Either => continue,
            };
            badges.extend(match entry.axis {
                AxialAxis::Allene { center, .. } => placement.atom(center, label),
                AxialAxis::Biaryl { bond } => placement.bond(bond, label),
            });
        }
    }
    if options.show_atom_indices {
        for id in 0..molecule.atom_count() {
            badges.extend(placement.atom(id, &(atom_offset + id).to_string()));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{AtomKind, AtomList, GenericAtom, MolBuilder, StereoGroup, StereoGroupKind};

    fn texts(primitives: &[ScenePrimitive]) -> impl Iterator<Item = &SceneText> {
        primitives.iter().filter_map(|p| match p {
            ScenePrimitive::Text(t) => Some(t),
            _ => None,
        })
    }

    fn label(text: &SceneText) -> String {
        text.spans.iter().map(|span| span.text.as_str()).collect()
    }

    #[test]
    fn directional_labels_center_element_and_measure_scripts() -> ChemResult<()> {
        for (z, left, expected) in [
            (8, false, "OH"),
            (8, true, "HO"),
            (7, false, "NH2"),
            (7, true, "H2N"),
        ] {
            let mut builder = MolBuilder::new();
            let carbon = builder.add_atom(Atom::new(6)?.with_position(PointPt::ZERO));
            let position = PointPt::new(if left { -20. } else { 20. }, 0.);
            let id = builder.add_atom(Atom::new(z)?.with_position(position));
            builder.add_bond_with_order(carbon, id, BondOrder::Single);
            let (labels, boxes) = atom_labels(&builder.build()?, &DepictOptions::default());
            assert_eq!(boxes.len(), 1);
            let text = texts(&labels).next().unwrap();
            assert_eq!(label(text), expected);
            assert!(boxes[&id].contains_point(position));
            let mut x = text.origin.x;
            for run in &text.spans {
                if matches!(run.text.as_str(), "N" | "O") {
                    assert!((x + advance(run) * 0.5 - position.x).abs() < 1e-9);
                }
                if run.text == "2" {
                    assert_eq!(run.script, VerticalScript::Subscript);
                }
                x += advance(run);
            }
        }
        Ok(())
    }

    #[test]
    fn skeletal_carbon_visibility_distinguishes_linear_cumulenes_and_terminals() -> ChemResult<()> {
        let mut builder = MolBuilder::new();
        for x in [-15., 0., 15.] {
            builder.add_atom(Atom::new(6)?.with_position(PointPt::new(x, 0.)));
        }
        builder.add_bond_with_order(0, 1, BondOrder::Double);
        builder.add_bond_with_order(1, 2, BondOrder::Double);
        let molecule = builder.clone().build()?;
        let opts = DepictOptions::default();
        let (_, boxes) = atom_labels(&molecule, &opts);
        assert_eq!(boxes.keys().copied().collect::<Vec<_>>(), [1]);
        assert_eq!(
            atom_labels(
                &molecule,
                &DepictOptions {
                    show_terminal_carbons: true,
                    ..opts.clone()
                }
            )
            .1
            .len(),
            3
        );
        builder.atom_mut(2).unwrap().position = Some(PointPt::new(10., 10.));
        assert!(atom_labels(&builder.build()?, &opts).1.is_empty());
        Ok(())
    }

    #[test]
    fn isotope_charge_radical_and_query_spans() -> ChemResult<()> {
        use VerticalScript::{Normal, Superscript};
        let atoms = [
            Atom::from_symbol("D")?,
            Atom::from_symbol("T")?,
            Atom::new(6)?
                .with_isotope(13)
                .with_charge(-1)
                .with_radical(RadicalState::Monoradical),
            Atom::with_kind(AtomKind::Generic(GenericAtom::AnyHeavy))?,
            Atom::with_kind(AtomKind::Generic(GenericAtom::Hetero))?,
            Atom::with_kind(AtomKind::Generic(GenericAtom::Halogen))?,
            Atom::with_kind(AtomKind::Generic(GenericAtom::Metal))?,
            Atom::with_kind(AtomKind::Generic(GenericAtom::Any))?,
            Atom::with_kind(AtomKind::List(AtomList::new(vec![7, 8], false)?))?,
        ];
        let mut builder = MolBuilder::new();
        for (i, atom) in atoms.into_iter().enumerate() {
            builder.add_atom(atom.with_position(PointPt::new(i as f64 * 40., 0.)));
        }
        let (labels, _) = atom_labels(&builder.build()?, &DepictOptions::default());
        let all = texts(&labels)
            .flat_map(|t| &t.spans)
            .map(|s| (s.text.as_str(), s.script))
            .collect::<Vec<_>>();
        for entry in [
            ("D", Normal),
            ("T", Normal),
            ("13", Superscript),
            ("−", Superscript),
            ("•", Superscript),
            ("A", Normal),
            ("Q", Normal),
            ("X", Normal),
            ("M", Normal),
            ("*", Normal),
            ("[N,O]", Normal),
        ] {
            assert!(all.contains(&entry), "{entry:?} missing from {all:?}");
        }
        Ok(())
    }

    #[test]
    fn cip_enantiomers_alkenes_and_enhanced_group_badges() -> ChemResult<()> {
        let options = DepictOptions {
            show_stereo_labels: true,
            ..Default::default()
        };
        let mut labels = Vec::new();
        for smiles in ["[C@@H](F)(Cl)Br", "[C@H](F)(Cl)Br", "C/C=C/C", r"C/C=C\C"] {
            let scene = Molecule::from_smiles(smiles)?.to_scene(&options)?;
            for (_, items) in scene
                .layers
                .iter()
                .filter(|(layer, _)| *layer == SceneLayer::Badges)
            {
                labels.extend(texts(items).map(label));
            }
        }
        labels.sort();
        assert_eq!(labels, ["(E)", "(R)", "(S)", "(Z)"]);
        for (kind, expected) in [
            (StereoGroupKind::Abs, "abs"),
            (StereoGroupKind::Or, "or2"),
            (StereoGroupKind::And, "and2"),
        ] {
            let mut builder = Molecule::from_smiles("[C@H](F)(Cl)Br")?.to_builder();
            builder.add_stereo_group(StereoGroup::new(kind, 2, vec![0]));
            let scene = builder.build()?.to_scene(&options)?;
            let badges = &scene
                .layers
                .iter()
                .find(|(layer, _)| *layer == SceneLayer::Badges)
                .unwrap()
                .1;
            assert!(texts(badges).map(label).any(|s| s.ends_with(expected)));
        }
        Ok(())
    }

    #[test]
    fn index_labels_clear_atom_boxes_and_one_another() -> ChemResult<()> {
        let mol = Molecule::from_smiles("NC(=O)O")?;
        let scene = mol.to_scene(&DepictOptions {
            show_atom_indices: true,
            ..Default::default()
        })?;
        let badges = &scene
            .layers
            .iter()
            .find(|(layer, _)| *layer == SceneLayer::Badges)
            .unwrap()
            .1;
        let mut obstacles: Vec<_> = scene.atom_label_boxes.values().copied().collect();
        assert_eq!(
            texts(badges).map(label).collect::<Vec<_>>(),
            ["0", "1", "2", "3"]
        );
        for badge in texts(badges) {
            assert!(obstacles.iter().all(|b| !badge.bounds.intersects(*b)));
            obstacles.push(badge.bounds);
        }
        Ok(())
    }
}
