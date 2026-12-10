//! Deterministic structural validation of the authored drawing (FR-3.1).

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::data::elements::element_by_z;
use crate::{
    AromaticityInfo, Atom, AtomValence, AxialAxis, AxialDescriptor, Bond, BondOrder, BondStereo,
    Component, MAX_FORMAL_CHARGE, MIN_FORMAL_CHARGE, Molecule, RingInfo, StereoInfo,
    TetrahedralDescriptor, TopologyInfo, Vec2Pt,
};

#[derive(
    Debug, Default, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
)]
#[serde(rename_all = "snake_case")]
pub enum ValidationProfile {
    #[default]
    StrictOrganic,
    Organometallic,
    QueryPatent,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DiagnosticSeverity {
    Error,
    Warning,
    Info,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DiagnosticCode {
    ValenceOverflow,
    PentavalentNitrogen,
    UnkekulizableAromatic,
    InvalidIsotope,
    InvalidFormalCharge,
    CoincidentUnconnectedAtoms,
    ZeroLengthBond,
    AtomOnBondOverlap,
    CollinearDoubleBond,
    AmbiguousStereocenter,
    UnbalancedNetCharge,
    DisallowedQueryFeature,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum DiagnosticTarget {
    Atom(usize),
    Bond(usize),
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ValidationOptions {
    pub profile: ValidationProfile,
    pub warn_unbalanced_net_charge: bool,
    pub reference_bond_length_pt: f64,
}

impl Default for ValidationOptions {
    fn default() -> Self {
        Self {
            profile: ValidationProfile::default(),
            warn_unbalanced_net_charge: false,
            reference_bond_length_pt: 14.4,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Diagnostic {
    pub code: DiagnosticCode,
    pub severity: DiagnosticSeverity,
    pub targets: Vec<DiagnosticTarget>,
    pub message: String,
}

#[derive(Debug, Default, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ValidationReport {
    pub profile: ValidationProfile,
    pub diagnostics: Vec<Diagnostic>,
}

impl ValidationReport {
    fn count_severity(&self, severity: DiagnosticSeverity) -> usize {
        self.diagnostics
            .iter()
            .filter(|d| d.severity == severity)
            .count()
    }

    pub fn error_count(&self) -> usize {
        self.count_severity(DiagnosticSeverity::Error)
    }

    pub fn warning_count(&self) -> usize {
        self.count_severity(DiagnosticSeverity::Warning)
    }

    pub fn info_count(&self) -> usize {
        self.count_severity(DiagnosticSeverity::Info)
    }

    pub fn has_errors(&self) -> bool {
        self.error_count() > 0
    }

    pub fn has_warnings(&self) -> bool {
        self.warning_count() > 0
    }

    pub fn diagnostics_for_target(
        &self,
        target: DiagnosticTarget,
    ) -> impl Iterator<Item = &Diagnostic> {
        self.diagnostics
            .iter()
            .filter(move |d| d.targets.contains(&target))
    }

    pub fn diagnostics_with_code(&self, code: DiagnosticCode) -> impl Iterator<Item = &Diagnostic> {
        self.diagnostics.iter().filter(move |d| d.code == code)
    }

    fn emit(
        &mut self,
        code: DiagnosticCode,
        severity: DiagnosticSeverity,
        targets: Vec<DiagnosticTarget>,
        message: &str,
    ) {
        self.diagnostics.push(Diagnostic {
            code,
            severity,
            targets,
            message: message.to_owned(),
        });
    }
}

pub fn validate_molecule(
    molecule: &Molecule,
    options: &ValidationOptions,
    topology: &TopologyInfo,
    rings: &RingInfo,
    aromaticity: &AromaticityInfo,
    valences: &[AtomValence],
    stereo: &StereoInfo,
) -> ValidationReport {
    let mut report = ValidationReport {
        profile: options.profile,
        diagnostics: Vec::new(),
    };
    for (id, atom) in molecule.atoms().iter().enumerate() {
        if atom.is_query() && report.profile != ValidationProfile::QueryPatent {
            report.emit(
                DiagnosticCode::DisallowedQueryFeature,
                DiagnosticSeverity::Warning,
                vec![DiagnosticTarget::Atom(id)],
                "This atom uses a query feature outside the query/patent profile.",
            );
        }
        validate_atom(&mut report, id, atom, valences.get(id));
    }
    for (id, bond) in molecule.bonds().iter().enumerate() {
        if bond.is_query() && report.profile != ValidationProfile::QueryPatent {
            report.emit(
                DiagnosticCode::DisallowedQueryFeature,
                DiagnosticSeverity::Warning,
                vec![DiagnosticTarget::Bond(id)],
                "This bond uses a query feature outside the query/patent profile.",
            );
        }
    }
    // As in the drawing validator, use the last authored bond between a pair
    // of atoms when parallel interactions occupy the same drawn segment.
    let mut neighbors = vec![BTreeMap::new(); molecule.atom_count()];
    for (id, bond) in molecule.bonds().iter().enumerate() {
        neighbors[bond.from].insert(bond.to, id);
        neighbors[bond.to].insert(bond.from, id);
    }
    validate_aromatic_clusters(
        &mut report,
        molecule,
        &neighbors,
        &aromaticity.unkekulizable_bonds,
    );
    validate_geometry(
        &mut report,
        molecule,
        &neighbors,
        options.reference_bond_length_pt,
        rings,
        aromaticity,
    );
    validate_stereo(&mut report, molecule, &neighbors, stereo);
    if options.warn_unbalanced_net_charge {
        validate_net_charge(&mut report, molecule, &topology.components);
    }
    report.diagnostics.sort_unstable_by(|a, b| {
        (a.severity, a.code, &a.targets, &a.message)
            .cmp(&(b.severity, b.code, &b.targets, &b.message))
    });
    report
}

fn validate_atom(
    report: &mut ValidationReport,
    index: usize,
    atom: &Atom,
    valence: Option<&AtomValence>,
) {
    use DiagnosticCode::*;
    use DiagnosticSeverity::*;
    let id = DiagnosticTarget::Atom(index);
    if atom
        .isotope
        .zip(atom.atomic_number())
        .is_some_and(|(a, z)| a < u16::from(z))
    {
        report.emit(
            InvalidIsotope,
            Error,
            vec![id],
            "The isotope mass number is below the atomic number.",
        );
    }
    if atom
        .atomic_number()
        .is_some_and(|z| i16::from(atom.formal_charge) > i16::from(z))
        || !(MIN_FORMAL_CHARGE..=MAX_FORMAL_CHARGE).contains(&atom.formal_charge)
    {
        report.emit(
            InvalidFormalCharge,
            Error,
            vec![id],
            "The formal charge exceeds the allowed range for this atom.",
        );
    }
    let Some(valence) = valence else { return };
    let demand = valence
        .covalent_bond_order_sum
        .saturating_add(u16::from(valence.radical_electrons));
    if atom.atomic_number() == Some(7)
        && atom.formal_charge == 0
        && demand == 5
        && report.profile != ValidationProfile::Organometallic
    {
        let severity = match report.profile {
            ValidationProfile::QueryPatent if atom.explicit_valence == Some(5) => return,
            ValidationProfile::QueryPatent => Warning,
            _ => Error,
        };
        report.emit(PentavalentNitrogen, severity, vec![id], "Neutral nitrogen has valence five. Use a charge-separated representation such as [N+](=O)[O-], or suppress this finding.");
        return;
    }
    if valence.valence_overflow
        && !(report.profile == ValidationProfile::Organometallic
            && atom
                .atomic_number()
                .and_then(|z| element_by_z(z).ok())
                .is_some_and(|e| e.is_metal))
    {
        report.emit(
            ValenceOverflow,
            Error,
            vec![id],
            "Bond order and radical electrons exceed the permitted valence.",
        );
    }
}

type Neighbors = [BTreeMap<usize, usize>];

fn validate_aromatic_clusters(
    report: &mut ValidationReport,
    molecule: &Molecule,
    neighbors: &Neighbors,
    unresolved: &BTreeSet<usize>,
) {
    let mut remaining = unresolved.clone();
    while let Some(seed) = remaining.pop_first() {
        let Some(bond) = molecule.bond(seed) else {
            continue;
        };
        let mut cluster = vec![DiagnosticTarget::Bond(seed)];
        let mut pending = vec![bond.from, bond.to];
        let mut visited = BTreeSet::new();
        while let Some(end) = pending.pop() {
            if visited.insert(end) {
                for (&other, &id) in &neighbors[end] {
                    if remaining.remove(&id) {
                        cluster.push(DiagnosticTarget::Bond(id));
                        pending.push(other);
                    }
                }
            }
        }
        cluster.sort_unstable();
        report.emit(
            DiagnosticCode::UnkekulizableAromatic,
            DiagnosticSeverity::Error,
            cluster,
            "These aromatic bonds have no valid Kekulé assignment.",
        );
    }
}

const ZERO_LENGTH_PT: f64 = 1e-6;

fn validate_geometry(
    report: &mut ValidationReport,
    molecule: &Molecule,
    neighbors: &Neighbors,
    reference_bond_length_pt: f64,
    rings: &RingInfo,
    aromaticity: &AromaticityInfo,
) {
    use DiagnosticCode::*;
    use DiagnosticSeverity::Warning;
    let tolerance = 0.05 * reference_bond_length_pt;
    // An x-ordered sweep limits distance tests on large, sparse drawings.
    let mut atoms: Vec<_> = molecule
        .atoms()
        .iter()
        .enumerate()
        .filter_map(|(id, atom)| Some((id, atom.position?)))
        .collect();
    atoms.sort_unstable_by(|(i, a), (j, b)| a.x.total_cmp(&b.x).then(i.cmp(j)));
    for (i, &(a_id, a)) in atoms.iter().enumerate() {
        for &(b_id, b) in &atoms[i + 1..] {
            if b.x - a.x > tolerance {
                break;
            }
            if a.distance_to(b) <= tolerance && !neighbors[a_id].contains_key(&b_id) {
                report.emit(
                    CoincidentUnconnectedAtoms,
                    Warning,
                    vec![
                        DiagnosticTarget::Atom(a_id.min(b_id)),
                        DiagnosticTarget::Atom(a_id.max(b_id)),
                    ],
                    "Two unconnected atoms occupy the same position within drawing tolerance.",
                );
            }
        }
    }

    for (id, bond) in molecule.bonds().iter().enumerate() {
        let (Some(from), Some(to)) = (
            molecule.atoms()[bond.from].position,
            molecule.atoms()[bond.to].position,
        ) else {
            continue;
        };
        let line = to - from;
        let length = line.length();
        if length <= ZERO_LENGTH_PT {
            report.emit(
                ZeroLengthBond,
                Warning,
                vec![DiagnosticTarget::Bond(id)],
                "The bond endpoints occupy the same position.",
            );
        }
        let Some(axis) = line.normalize() else {
            continue;
        };
        if length > ZERO_LENGTH_PT {
            let xmin = from.x.min(to.x) - tolerance;
            let xmax = from.x.max(to.x) + tolerance;
            let start = atoms.partition_point(|(_, p)| p.x < xmin);
            for &(atom, position) in atoms[start..].iter().take_while(|(_, p)| p.x <= xmax) {
                let offset = position - from;
                if offset.length() <= tolerance || position.distance_to(to) <= tolerance {
                    continue;
                }
                // Endpoint hits were excluded above, so only interior projections can qualify.
                if (0.0..=length).contains(&offset.dot(axis))
                    && offset.cross(axis).abs() <= tolerance
                {
                    report.emit(
                        AtomOnBondOverlap,
                        Warning,
                        vec![DiagnosticTarget::Atom(atom), DiagnosticTarget::Bond(id)],
                        "An atom overlaps the interior of this bond.",
                    );
                }
            }
        }
        if bond.order == BondOrder::Double
            && bond.stereo != BondStereo::CrossedDouble
            && !aromaticity.is_bond_aromatic(id)
            && rings.smallest_ring_size_for_bond(id).is_none_or(|n| n > 7)
            && has_collinear_substituent(molecule, neighbors, bond, axis)
        {
            report.emit(
                CollinearDoubleBond,
                Warning,
                vec![DiagnosticTarget::Bond(id)],
                "A substituent lies along the double-bond axis, making its geometry ambiguous.",
            );
        }
    }
}

fn covalent_neighbors<'a>(
    molecule: &'a Molecule,
    neighbors: &'a Neighbors,
    atom: usize,
) -> impl Iterator<Item = (usize, &'a Bond)> + Clone {
    neighbors[atom].iter().filter_map(|(&other, &id)| {
        let bond = &molecule.bonds()[id];
        bond.order.is_covalent().then_some((other, bond))
    })
}

fn has_collinear_substituent(
    molecule: &Molecule,
    neighbors: &Neighbors,
    bond: &Bond,
    axis: Vec2Pt,
) -> bool {
    let ends = [(bond.from, bond.to), (bond.to, bond.from)];
    if ends.iter().any(|(end, _)| {
        covalent_neighbors(molecule, neighbors, *end)
            .nth(1)
            .is_none()
    }) {
        return false;
    }
    let threshold = 2.0_f64.to_radians().cos();
    ends.iter().any(|&(end, opposite)| {
        let origin = molecule.atoms()[end].position;
        covalent_neighbors(molecule, neighbors, end).any(|(neighbor, _)| {
            neighbor != opposite
                && molecule
                    .atom(neighbor)
                    .and_then(|a| (a.position? - origin?).normalize())
                    .is_some_and(|u| u.dot(axis).abs() >= threshold)
        })
    })
}

/// FR-3.1.1.3 also flags a four-ligand drawing when its sole wedge lies in
/// the reflex angle between planar bonds, even if CIP parity is assignable.
fn wedge_in_reflex_angle(molecule: &Molecule, neighbors: &Neighbors, center: usize) -> bool {
    use std::f64::consts::{PI, TAU};

    let arms = covalent_neighbors(molecule, neighbors, center);
    if arms.clone().count() != 4 {
        return false;
    }
    let Some(origin) = molecule.atoms()[center].position else {
        return false;
    };
    let mut angles = Vec::with_capacity(3);
    let mut wedge = None;
    for (other, bond) in arms {
        let Some(position) = molecule.atoms()[other].position else {
            return false;
        };
        let angle = (position - origin).angle();
        if bond.from == center && matches!(bond.stereo, BondStereo::Up | BondStereo::Down) {
            if wedge.replace(angle).is_some() {
                return false;
            }
        } else if bond.stereo == BondStereo::None {
            angles.push(angle);
        } else {
            return false;
        }
    }
    let Some(wedge) = wedge else { return false };
    // With the wedge at angle zero, the three planar directions must span
    // strictly less than half a turn for the gap containing the wedge to be reflex.
    let mut min = TAU;
    let mut max = 0.0_f64;
    for angle in angles {
        let relative = (angle - wedge).rem_euclid(TAU);
        if relative == 0.0 {
            return false;
        }
        min = min.min(relative);
        max = max.max(relative);
    }
    max - min < PI
}

fn validate_stereo(
    report: &mut ValidationReport,
    molecule: &Molecule,
    neighbors: &Neighbors,
    stereo: &StereoInfo,
) {
    for (&id, tet) in &stereo.tetrahedral {
        if tet.descriptor == TetrahedralDescriptor::Ambiguous
            || wedge_in_reflex_angle(molecule, neighbors, id)
        {
            report.emit(
                DiagnosticCode::AmbiguousStereocenter,
                DiagnosticSeverity::Warning,
                vec![DiagnosticTarget::Atom(id)],
                "Wedge geometry gives an ambiguous tetrahedral configuration.",
            );
        }
    }
    for axial in &stereo.axial {
        if axial.descriptor == AxialDescriptor::Ambiguous {
            let target = match axial.axis {
                AxialAxis::Allene { center, .. } => DiagnosticTarget::Atom(center),
                AxialAxis::Biaryl { bond } => DiagnosticTarget::Bond(bond),
            };
            report.emit(
                DiagnosticCode::AmbiguousStereocenter,
                DiagnosticSeverity::Warning,
                vec![target],
                "The drawn geometry gives an ambiguous axial configuration.",
            );
        }
    }
}

fn validate_net_charge(
    report: &mut ValidationReport,
    molecule: &Molecule,
    components: &[Component],
) {
    let charge: i64 = molecule
        .atoms()
        .iter()
        .map(|a| i64::from(a.formal_charge))
        .sum();
    if charge == 0 {
        return;
    }
    for component in components {
        let mut targets = Vec::new();
        let mut net = 0;
        for &id in &component.atoms {
            let charge = molecule.atoms()[id].formal_charge;
            if charge != 0 {
                net += i64::from(charge);
                targets.push(DiagnosticTarget::Atom(id));
            }
        }
        if net != 0 {
            report.emit(
                DiagnosticCode::UnbalancedNetCharge,
                DiagnosticSeverity::Warning,
                targets,
                "This component carries a net charge in an unbalanced document.",
            );
        }
    }
}

#[cfg(test)]
mod tests;
