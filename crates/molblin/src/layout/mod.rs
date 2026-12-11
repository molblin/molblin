//! Deterministic 2D molecular layout in physical points (FR-5.2.1, FR-6.2.2).

mod chains;
mod cleanup;
mod collision;
mod packing;
mod rings;
mod stereo;

pub use cleanup::{CleanUpOptions, CleanUpScope, clean_up_2d, clean_up_2d_with_label_sizes};

use std::collections::{BTreeMap, BTreeSet};

use crate::{
    BondOrder, BondStereo, ChemError, ChemResult, Molecule, PointPt, RingInfo,
    aromaticity::perceive_aromaticity, rings::perceive_rings, symmetry::compute_symmetry,
    topology::connected_components, valence::compute_valences_with_orders,
};

/// Geometry and atom-label metrics in physical points.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LayoutMetrics {
    pub bond_length_pt: f64,
    pub chain_angle_deg: f64,
    pub label_font_size_pt: f64,
    pub margin_width_pt: f64,
}
impl Default for LayoutMetrics {
    fn default() -> Self {
        Self {
            bond_length_pt: 14.4,
            chain_angle_deg: 120.,
            label_font_size_pt: 10.,
            margin_width_pt: 1.6,
        }
    }
}
impl LayoutMetrics {
    pub fn validate(&self) -> ChemResult<()> {
        for (valid, message) in [
            (
                self.bond_length_pt.is_finite() && self.bond_length_pt > 0.,
                "bond length must be finite and positive",
            ),
            (
                self.chain_angle_deg > 0. && self.chain_angle_deg < 180.,
                "chain angle must be between zero and 180 degrees",
            ),
            (
                self.label_font_size_pt.is_finite() && self.label_font_size_pt > 0.,
                "label font size must be finite and positive",
            ),
            (
                self.margin_width_pt.is_finite() && self.margin_width_pt >= 0.,
                "margin must be finite and non-negative",
            ),
        ] {
            if !valid {
                return Err(ChemError::ValidationFailed {
                    message: message.into(),
                });
            }
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TetrahedralTarget {
    R,
    S,
    PseudoR,
    PseudoS,
    Either,
    /// Viewed from `neighbors[0]` toward the center. None denotes an implicit ligand.
    Parity {
        neighbors: [Option<usize>; 4],
        clockwise: bool,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DoubleBondTarget {
    E,
    Z,
    Either,
    /// The named substituents are on the same side of the double-bond axis.
    Cis {
        a: usize,
        b: usize,
    },
    /// The named substituents are on opposite sides of the double-bond axis.
    Trans {
        a: usize,
        b: usize,
    },
}

#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct LayoutStereoConstraints {
    pub tetrahedral: BTreeMap<usize, TetrahedralTarget>,
    pub double_bonds: BTreeMap<usize, DoubleBondTarget>,
}

#[derive(Debug, Clone)]
pub struct LayoutOptions {
    pub metrics: LayoutMetrics,
    /// Minimum clearance between components, in fixed bond lengths.
    pub component_gap_factor: f64,
    pub stereo: LayoutStereoConstraints,
}

impl Default for LayoutOptions {
    fn default() -> Self {
        Self {
            metrics: LayoutMetrics::default(),
            component_gap_factor: 2.0,
            stereo: LayoutStereoConstraints::default(),
        }
    }
}

/// Directional single-bond wedges point from the stereocenter to its ligand.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BondStereoAssignment {
    pub from: usize,
    pub to: usize,
    pub stereo: BondStereo,
}

#[derive(Debug, Default, Clone, PartialEq)]
pub struct LayoutResult {
    pub positions: BTreeMap<usize, PointPt>,
    pub bond_stereo: BTreeMap<usize, BondStereoAssignment>,
}

impl LayoutResult {
    /// Apply positions and directional stereo while retaining all other graph data.
    pub fn apply_to(&self, molecule: &Molecule) -> ChemResult<Molecule> {
        let mut builder = molecule.to_builder();
        for (&index, &point) in &self.positions {
            builder
                .atom_mut(index)
                .ok_or(ChemError::InvalidAtomIndex {
                    index,
                    atom_count: molecule.atom_count(),
                })?
                .position = Some(point);
        }
        for (&index, assignment) in &self.bond_stereo {
            let bond = builder.bond_mut(index).ok_or(ChemError::InvalidBondIndex {
                index,
                bond_count: molecule.bond_count(),
            })?;
            if !bond.connects(assignment.from, assignment.to)
                || (bond.order.is_dative() && bond.from != assignment.from)
            {
                return Err(ChemError::ValidationFailed {
                    message: format!("invalid layout direction for bond {index}"),
                });
            }
            bond.from = assignment.from;
            bond.to = assignment.to;
            bond.stereo = assignment.stereo;
        }
        builder.build()
    }
}

struct Context<'a> {
    molecule: &'a Molecule,
    metrics: &'a LayoutMetrics,
    rings: &'a RingInfo,
    adj: BTreeMap<usize, Vec<usize>>,
    linear: BTreeSet<usize>,
    bounds: BTreeMap<usize, (f64, f64)>,
}

impl Context<'_> {
    fn set_label_sizes(&mut self, sizes: &BTreeMap<usize, (f64, f64)>) -> ChemResult<()> {
        for (&i, &(w, h)) in sizes {
            if !w.is_finite() || !h.is_finite() || w < 0. || h < 0. {
                return Err(ChemError::ValidationFailed {
                    message: "invalid label dimensions".into(),
                });
            }
            let dimensions = self.bounds.get_mut(&i).ok_or(ChemError::InvalidAtomIndex {
                index: i,
                atom_count: self.molecule.atom_count(),
            })?;
            *dimensions = (w, h);
        }
        Ok(())
    }
}
/// Generates a new depiction from connectivity, ignoring authored atom positions.
pub fn generate_2d_coordinates(
    molecule: &Molecule,
    options: &LayoutOptions,
) -> ChemResult<LayoutResult> {
    generate_2d_coordinates_with_label_sizes(molecule, options, &BTreeMap::new())
}

/// Generate coordinates with explicit (width, height) extents for selected atom labels.
pub fn generate_2d_coordinates_with_label_sizes(
    molecule: &Molecule,
    options: &LayoutOptions,
    sizes: &BTreeMap<usize, (f64, f64)>,
) -> ChemResult<LayoutResult> {
    let metrics = &options.metrics;
    metrics.validate()?;
    let gap = options.component_gap_factor * metrics.bond_length_pt;
    if !gap.is_finite() || gap <= 0.0 {
        return Err(ChemError::ValidationFailed {
            message: "component gap must be finite and positive".into(),
        });
    }
    let topology = connected_components(molecule);
    let components = &topology.components;
    let rings = perceive_rings(molecule);
    let mut ctx = context(molecule, metrics, &rings, &topology);
    ctx.set_label_sizes(sizes)?;
    let mut result = LayoutResult::default();
    for component in components {
        let mut positions = chains::embed(&ctx, &component.atoms);
        if component.atoms.iter().any(|i| sizes.contains_key(i)) {
            collision::resolve(&ctx, &mut positions, &BTreeSet::new());
        }
        result.positions.extend(positions);
    }
    stereo::embed(molecule, options, &rings, &mut result)?;
    packing::pack(&ctx, components, gap, &mut result.positions);
    if result.positions.len() != molecule.atom_count()
        || !result.positions.values().all(|p| p.is_finite())
    {
        return Err(ChemError::ValidationFailed {
            message: "layout could not produce finite coordinates for every atom".into(),
        });
    }
    Ok(result)
}

/// Compute layout adjacency, linear centers and estimated label sizes.
fn context<'a>(
    molecule: &'a Molecule,
    metrics: &'a LayoutMetrics,
    rings: &'a RingInfo,
    topology: &crate::TopologyInfo,
) -> Context<'a> {
    let aromaticity = perceive_aromaticity(molecule, rings);
    let valences = compute_valences_with_orders(molecule, &aromaticity.kekulized_orders);
    let symmetry = compute_symmetry(molecule, topology, rings, &aromaticity, &valences);
    let mut adj: BTreeMap<_, Vec<_>> = (0..molecule.atom_count())
        .map(|id| (id, Vec::new()))
        .collect();
    let mut linear = BTreeSet::new();
    let mut double_ends = BTreeSet::new();
    let mut cumulated = BTreeSet::new();
    for bond in molecule
        .bonds()
        .iter()
        .filter(|b| b.order.is_covalent() || b.order.is_dative())
    {
        adj.entry(bond.from).or_default().push(bond.to);
        adj.entry(bond.to).or_default().push(bond.from);
        for id in [bond.from, bond.to] {
            match bond.order {
                BondOrder::Triple | BondOrder::Quadruple => {
                    linear.insert(id);
                }
                BondOrder::Double if !double_ends.insert(id) => {
                    cumulated.insert(id);
                }
                _ => {}
            }
        }
    }
    for neighbors in adj.values_mut() {
        neighbors.sort_unstable_by_key(|&id| (symmetry.canonical_rank(id), id));
    }
    cumulated.retain(|id| adj[id].len() == 2);
    linear.retain(|id| adj[id].len() == 2);
    linear.extend(&cumulated);
    let bounds = packing::label_bounds(molecule, metrics, &valences, &adj, &cumulated);
    Context {
        molecule,
        metrics,
        rings,
        adj,
        linear,
        bounds,
    }
}

/// Chemistry and drawing diagnostics for one candidate depiction.
struct LayoutPerception {
    topology: crate::TopologyInfo,
    rings: RingInfo,
    stereo: crate::StereoInfo,
    valences: Vec<crate::AtomValence>,
    validation: crate::ValidationReport,
    preserve_stereo: bool,
}

impl LayoutPerception {
    fn compute(molecule: &Molecule, preserve_stereo: bool, bond_length: f64) -> Self {
        let topology = molecule.components();
        let rings = molecule.rings();
        let aromaticity = perceive_aromaticity(molecule, &rings);
        let valences = compute_valences_with_orders(molecule, &aromaticity.kekulized_orders);
        let stereo = crate::stereo::perceive_stereo(molecule, &rings, &aromaticity, &valences);
        let options = crate::ValidationOptions {
            reference_bond_length_pt: bond_length,
            ..Default::default()
        };
        let validation = crate::validation::validate_molecule(
            molecule,
            &options,
            &topology,
            &rings,
            &aromaticity,
            &valences,
            &stereo,
        );
        Self {
            topology,
            rings,
            valences,
            stereo,
            validation,
            preserve_stereo,
        }
    }

    fn for_stereo(molecule: &Molecule) -> Self {
        Self::compute(molecule, true, LayoutMetrics::default().bond_length_pt)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Atom, MolBuilder};

    #[test]
    fn metrics_and_component_gap_validation() {
        let molecule = MolBuilder::new().build().unwrap();
        let defaults = LayoutMetrics::default();
        assert_eq!(
            generate_2d_coordinates(&molecule, &Default::default()).unwrap(),
            LayoutResult::default()
        );
        for bad in [0., -1., f64::NAN, f64::INFINITY] {
            for metrics in [
                LayoutMetrics {
                    bond_length_pt: bad,
                    ..defaults
                },
                LayoutMetrics {
                    label_font_size_pt: bad,
                    ..defaults
                },
                LayoutMetrics {
                    chain_angle_deg: bad,
                    ..defaults
                },
                LayoutMetrics {
                    chain_angle_deg: 180.,
                    ..defaults
                },
            ] {
                assert!(metrics.validate().is_err());
            }
            assert!(
                generate_2d_coordinates(
                    &molecule,
                    &LayoutOptions {
                        component_gap_factor: bad,
                        ..Default::default()
                    }
                )
                .is_err()
            );
            assert!(
                clean_up_2d(
                    &molecule,
                    &CleanUpOptions {
                        component_gap_factor: bad,
                        ..Default::default()
                    }
                )
                .is_err()
            );
        }
        for margin in [-1., f64::INFINITY, f64::NAN] {
            assert!(
                LayoutMetrics {
                    margin_width_pt: margin,
                    ..defaults
                }
                .validate()
                .is_err()
            );
        }
        assert!(
            LayoutMetrics {
                margin_width_pt: 0.,
                ..defaults
            }
            .validate()
            .is_ok()
        );
    }

    #[test]
    fn apply_to_validates_direction_indices_and_coordinates() {
        let mut builder = MolBuilder::new().with_title("direction");
        for z in [7, 6, 5] {
            builder.add_element(z).unwrap();
        }
        builder.add_bond_with_order(0, 1, BondOrder::Single);
        builder.add_bond_with_order(0, 2, BondOrder::Dative);
        let molecule = builder.build().unwrap();
        let point = PointPt::new(5., 10.);
        let mut result = LayoutResult {
            positions: [(0, point)].into(),
            bond_stereo: [(
                0,
                BondStereoAssignment {
                    from: 1,
                    to: 0,
                    stereo: BondStereo::Up,
                },
            )]
            .into(),
        };
        let updated = result.apply_to(&molecule).unwrap();
        assert_eq!(updated.atoms()[0].position, Some(point));
        assert_eq!(updated.atoms()[1].position, None);
        assert_eq!(updated.bonds()[0].from, 1);
        assert_eq!(updated.bonds()[0].stereo, BondStereo::Up);
        assert_eq!(updated.title(), molecule.title());
        assert_eq!(molecule.atoms()[0].position, None);
        for (index, from, to) in [(1, 2, 0), (1, 0, 1), (9, 0, 1)] {
            result.bond_stereo.insert(
                index,
                BondStereoAssignment {
                    from,
                    to,
                    stereo: BondStereo::None,
                },
            );
            assert!(result.apply_to(&molecule).is_err());
            result.bond_stereo.remove(&index);
        }
        result.positions.insert(3, point);
        assert!(matches!(
            result.apply_to(&molecule),
            Err(ChemError::InvalidAtomIndex { index: 3, .. })
        ));
        result.positions.remove(&3);
        result.positions.insert(1, PointPt::new(f64::NAN, 0.));
        assert!(result.apply_to(&molecule).is_err());
    }

    #[test]
    fn cleanup_missing_coordinates_and_invalid_scopes() {
        let mut builder = MolBuilder::new();
        builder.add_atom(Atom::new(6).unwrap().with_position(PointPt::new(-12., 3.)));
        builder.add_element(8).unwrap();
        builder.add_element(6).unwrap();
        builder.add_bond_with_order(0, 1, BondOrder::Single);
        let mol = builder.build().unwrap();
        let clean = |scope| {
            clean_up_2d(
                &mol,
                &CleanUpOptions {
                    scope,
                    ..Default::default()
                },
            )
        };
        assert_eq!(
            clean(CleanUpScope::Selection(BTreeSet::new())).unwrap(),
            LayoutResult::default()
        );
        assert!(clean(CleanUpScope::Selection([3].into())).is_err());
        assert!(clean(CleanUpScope::Component(crate::ComponentId::from_raw(2))).is_err());
        let partial = clean(CleanUpScope::Selection([1].into()))
            .unwrap()
            .apply_to(&mol)
            .unwrap();
        assert_eq!(partial.atoms()[0].position, mol.atoms()[0].position);
        assert_eq!(partial.atoms()[2].position, None);
        let length = LayoutMetrics::default().bond_length_pt;
        assert!(
            (partial.atoms()[0]
                .position
                .unwrap()
                .distance_to(partial.atoms()[1].position.unwrap())
                - length)
                .abs()
                < 1e-8
        );
        let local = clean(CleanUpScope::Component(crate::ComponentId::from_raw(0))).unwrap();
        assert_eq!(local.positions.keys().copied().collect::<Vec<_>>(), [0, 1]);
        let whole = clean(CleanUpScope::WholeMolecule)
            .unwrap()
            .apply_to(&mol)
            .unwrap();
        assert!(whole.has_2d_coords());
    }

    #[test]
    fn generated_coordinates_follow_metrics_independently_of_input_positions() {
        // FR-6.2.2.3 covers both the branched component and the packed oxygen.
        let mut builder = MolBuilder::new();
        for z in [6, 6, 6, 6, 8, 8] {
            builder.add_element(z).unwrap();
        }
        for (a, b) in [(0, 1), (1, 2), (2, 3), (1, 4)] {
            builder.add_bond_with_order(a, b, BondOrder::Single);
        }
        let original = builder.clone().build().unwrap();
        for i in 0..original.atom_count() {
            builder.atom_mut(i).unwrap().position =
                Some(PointPt::new(-32.2 * (i * i) as f64, 15.1 * i as f64));
        }
        let distorted = builder.build().unwrap();
        for length in [14.4, 12.2] {
            let options = LayoutOptions {
                metrics: LayoutMetrics {
                    bond_length_pt: length,
                    ..Default::default()
                },
                ..Default::default()
            };
            let result = generate_2d_coordinates(&distorted, &options).unwrap();
            let bits = |layout: &LayoutResult| {
                layout
                    .positions
                    .values()
                    .map(|p| (p.x.to_bits(), p.y.to_bits()))
                    .collect::<Vec<_>>()
            };
            assert_eq!(
                bits(&result),
                bits(&generate_2d_coordinates(&original, &options).unwrap())
            );
            for bond in original.bonds() {
                assert!(
                    (result.positions[&bond.from].distance_to(result.positions[&bond.to]) - length)
                        .abs()
                        < 1e-8
                );
            }
        }
    }
}
