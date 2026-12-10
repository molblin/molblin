//! Approximate physical label extents and arrange whole components by translation.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};

use super::Context;
use crate::{AtomValence, Component, Molecule, PointPt, RadicalState, RectPt, Vec2Pt};

pub(super) fn label_bounds(
    molecule: &Molecule,
    metrics: &super::LayoutMetrics,
    valences: &[AtomValence],
    adjacency: &BTreeMap<usize, Vec<usize>>,
    cumulated: &BTreeSet<usize>,
) -> BTreeMap<usize, (f64, f64)> {
    let mut bounds = BTreeMap::new();
    let font = metrics.label_font_size_pt;
    let padding = 2.0 * metrics.margin_width_pt;
    for (id, atom) in molecule.atoms().iter().enumerate() {
        let hidden = atom.atomic_number() == Some(6)
            && !adjacency[&id].is_empty()
            && !cumulated.contains(&id)
            && !atom.is_query()
            && atom.formal_charge == 0
            && atom.isotope.is_none()
            && atom.radical == RadicalState::None
            && atom.explicit_lone_pairs.is_none()
            && atom.explicit_valence.is_none()
            && atom.atom_map.is_none();
        let size = if hidden {
            (0., 0.)
        } else {
            let chars = {
                let hydrogens = valences[id].implicit_hydrogens;
                let h_chars = usize::from(hydrogens > 0) + usize::from(hydrogens > 1);
                let isotope_chars = atom.isotope.map_or(0, |mass| mass.to_string().len());
                let charge_chars = usize::from(atom.formal_charge != 0)
                    + usize::from(atom.formal_charge.unsigned_abs() > 1);
                atom.kind.label().chars().count() + h_chars + isotope_chars + charge_chars
            };
            (0.62 * chars as f64 * font + padding, font + padding)
        };
        bounds.insert(id, size);
    }
    bounds
}

pub(super) fn pack(
    ctx: &Context<'_>,
    components: &[Component],
    gap: f64,
    positions: &mut BTreeMap<usize, PointPt>,
) {
    if components.len() <= 1 {
        return;
    }
    let mut boxes: Vec<_> = components
        .iter()
        .map(|component| {
            let heavy = component
                .atoms
                .iter()
                .filter(|id| ctx.molecule.atoms()[**id].atomic_number() != Some(1))
                .count();
            let bounds = component
                .atoms
                .iter()
                .map(|id| {
                    let (w, h) = ctx.bounds[id];
                    RectPt::from_center_size(positions[id], w, h)
                })
                .reduce(RectPt::union)
                .unwrap_or(RectPt::from_point(PointPt::ZERO));
            (component, heavy, bounds)
        })
        .collect();
    boxes.sort_unstable_by_key(|(component, heavy, _)| (Reverse(*heavy), component.atoms[0]));
    // Keep small mixtures on one baseline. Larger collections use roughly square grids.
    let columns = 4.max((boxes.len() as f64).sqrt().ceil() as usize);
    let mut top = 0.;
    for row in boxes.chunks(columns) {
        let height = row.iter().map(|(_, _, r)| r.height()).fold(0., f64::max);
        let middle = top - height / 2.;
        let mut left = 0.;
        for &(component, _, bounds) in row {
            let offset = Vec2Pt::new(left - bounds.min.x, middle - bounds.center().y);
            for id in &component.atoms {
                positions.entry(*id).and_modify(|p| *p += offset);
            }
            left += bounds.width() + gap;
        }
        top -= height + gap;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BondOrder, LayoutOptions, MolBuilder, generate_2d_coordinates};

    #[test]
    fn packs_larger_components_first_and_clears_atom_labels_across_rows() {
        let mut builder = MolBuilder::new();
        for _ in 0..9 {
            builder.add_element(8).unwrap();
        }
        builder.add_bond_with_order(7, 8, BondOrder::Single);
        let molecule = builder.build().unwrap();
        let options = LayoutOptions {
            component_gap_factor: 2.5,
            ..Default::default()
        };
        let result = generate_2d_coordinates(&molecule, &options).unwrap();
        let metrics = &options.metrics;
        let label = |id, chars: f64| {
            RectPt::from_center_size(
                result.positions[&id],
                0.62 * chars * metrics.label_font_size_pt + 2. * metrics.margin_width_pt,
                metrics.label_font_size_pt + 2. * metrics.margin_width_pt,
            )
        };
        let mut boxes = vec![label(7, 2.).union(label(8, 2.))];
        boxes.extend((0..7).map(|id| label(id, 3.)));
        let gap = options.component_gap_factor * metrics.bond_length_pt;
        for (i, a) in boxes.iter().enumerate() {
            for b in &boxes[i + 1..] {
                let dx = (a.min.x - b.max.x).max(b.min.x - a.max.x);
                let dy = (a.min.y - b.max.y).max(b.min.y - a.max.y);
                assert!(dx.max(dy) >= gap - 1e-8, "{a:?}, {b:?}");
            }
        }
        assert!(boxes[0].max.x < boxes[1].min.x);
        assert!(boxes[0].min.y > boxes[4].max.y);
    }
}
