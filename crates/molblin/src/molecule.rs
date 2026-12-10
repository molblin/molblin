//! Validated molecular graphs with dense indices into atom and bond arrays.

use std::collections::HashSet;

use serde::{Deserialize, Deserializer, Serialize};

use crate::error::{ChemError, ChemResult};
use crate::model::{Atom, Bond, BondOrder, MultiCenterBond, StereoGroup};
use crate::{
    AromaticityInfo, AtomValence, MolecularProperties, RingInfo, StereoInfo, SymmetryInfo,
    TopologyInfo, ValidationOptions, ValidationReport,
};

/// Authored graph data, shared by the builder and the wire representation.
#[derive(Debug, Default, Clone, PartialEq, Serialize, Deserialize)]
struct Graph {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    title: Option<String>,
    atoms: Vec<Atom>,
    bonds: Vec<Bond>,
    #[serde(default)]
    multi_center_bonds: Vec<MultiCenterBond>,
    #[serde(default)]
    stereo_groups: Vec<StereoGroup>,
}

/// An immutable graph. Atom and bond indices follow insertion order.
#[derive(Debug, Clone, Serialize)]
#[serde(transparent)]
pub struct Molecule {
    graph: Graph,
    #[serde(skip)]
    adj: Vec<Vec<usize>>,
    // Populated only on a local descriptor calculation's working copy.
    #[serde(skip)]
    perception: Option<std::sync::Arc<Perception>>,
}

#[derive(Debug)]
pub(crate) struct Perception {
    pub(crate) rings: RingInfo,
    pub(crate) aromatic: AromaticityInfo,
    pub(crate) valences: Vec<AtomValence>,
}

impl PartialEq for Molecule {
    fn eq(&self, other: &Self) -> bool {
        self.graph == other.graph
    }
}

impl<'de> Deserialize<'de> for Molecule {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        MolBuilder {
            graph: Graph::deserialize(deserializer)?,
        }
        .build()
        .map_err(serde::de::Error::custom)
    }
}

impl Molecule {
    pub fn morgan_fingerprint(&self, options: &crate::MorganOptions) -> crate::BitVector {
        crate::morgan_fingerprint(self, options)
    }
    pub fn morgan_count_fingerprint(&self, options: &crate::MorganOptions) -> crate::CountVector {
        crate::morgan_count_fingerprint(self, options)
    }
    pub fn maccs_keys(&self) -> crate::BitVector {
        crate::maccs_keys(self)
    }

    pub fn screen_alerts(&self, catalogs: &[crate::AlertCatalogKind]) -> crate::AlertReport {
        crate::screen_alerts(self, catalogs)
    }
    pub fn has_alert(&self, catalogs: &[crate::AlertCatalogKind]) -> bool {
        crate::has_alert(self, catalogs)
    }
    pub fn screen_catalog(&self, catalog: &crate::AlertCatalog) -> crate::AlertReport {
        crate::screen_catalog(self, catalog)
    }

    pub fn enumerate_tautomers(&self) -> ChemResult<Vec<Self>> {
        crate::enumerate_tautomers(self)
    }
    pub fn enumerate_tautomers_with(
        &self,
        options: &crate::TautomerOptions,
    ) -> ChemResult<Vec<Self>> {
        crate::enumerate_tautomers_with(self, options)
    }

    pub fn canonicalize_tautomer(&self) -> ChemResult<Self> {
        crate::canonicalize_tautomer(self)
    }
    pub fn canonicalize_tautomer_with(&self, options: &crate::TautomerOptions) -> ChemResult<Self> {
        crate::canonicalize_tautomer_with(self, options)
    }

    pub fn standardize(&self) -> ChemResult<crate::StandardizeResult> {
        crate::standardize_default(self)
    }
    pub fn standardize_with(
        &self,
        options: &crate::StandardizeOptions,
    ) -> ChemResult<crate::StandardizeResult> {
        crate::standardize(self, options)
    }

    pub fn normalize(&self) -> ChemResult<Self> {
        crate::normalize(self)
    }
    pub fn normalize_with(&self, options: &crate::NormalizeOptions) -> ChemResult<Self> {
        crate::normalize_with(self, options)
    }

    pub fn reionize(&self) -> ChemResult<Self> {
        crate::reionize(self)
    }
    pub fn reionize_with(&self, options: &crate::ReionizeOptions) -> ChemResult<Self> {
        crate::reionize_with(self, options)
    }

    pub fn uncharge(&self) -> ChemResult<Self> {
        crate::uncharge(self)
    }
    pub fn uncharge_with(&self, options: &crate::UnchargeOptions) -> ChemResult<Self> {
        crate::uncharge_with(self, options)
    }

    pub fn disconnect_metals(&self) -> ChemResult<Self> {
        crate::disconnect_metals(self)
    }

    pub fn disconnect_metals_with(
        &self,
        options: &crate::MetalDisconnectOptions,
    ) -> ChemResult<Self> {
        crate::disconnect_metals_with(self, options)
    }

    pub fn strip_salts(&self, options: &crate::SaltStripOptions) -> ChemResult<Self> {
        crate::strip_salts(self, options)
    }

    pub fn strip_salts_default(&self) -> ChemResult<Self> {
        crate::strip_salts_default(self)
    }

    pub fn largest_fragment(&self) -> ChemResult<Self> {
        crate::largest_fragment(self)
    }

    pub fn largest_fragment_with(
        &self,
        options: &crate::LargestFragmentOptions,
    ) -> ChemResult<Self> {
        crate::largest_fragment_with(self, options)
    }

    /// Build a headless vector scene in typographic points.
    pub fn to_scene(
        &self,
        options: &crate::DepictOptions,
    ) -> crate::ChemResult<crate::VectorScene> {
        crate::render_molecule_scene(self, options)
    }

    /// Depict this molecule using the default publication style.
    pub fn to_svg(&self) -> crate::ChemResult<String> {
        self.to_svg_with(&Default::default())
    }

    /// Depict this molecule as a standalone SVG.
    pub fn to_svg_with(&self, options: &crate::DepictOptions) -> crate::ChemResult<String> {
        crate::render_molecule_svg(self, options)
    }

    #[cfg(feature = "png")]
    pub fn to_png(&self) -> crate::ChemResult<Vec<u8>> {
        self.to_png_with(&Default::default(), &Default::default())
    }

    #[cfg(feature = "png")]
    pub fn to_png_with(
        &self,
        depict: &crate::DepictOptions,
        png: &crate::PngOptions,
    ) -> crate::ChemResult<Vec<u8>> {
        crate::render_molecule_png(self, depict, png)
    }

    /// Parse one molecular SMILES record and generate its 2D depiction.
    pub fn from_smiles(input: &str) -> ChemResult<Self> {
        Ok(crate::io::import_smiles(input, &Default::default())?.molecule)
    }

    /// Serialize this molecule using the requested traversal and stereo options.
    pub fn to_smiles(&self, options: &crate::SmilesExportOptions) -> ChemResult<String> {
        Ok(crate::io::export_smiles(self, options)?.smiles)
    }

    /// Write canonical isomeric SMILES with atom maps.
    pub fn to_canonical_smiles(&self) -> ChemResult<String> {
        self.to_smiles(&crate::SmilesExportOptions {
            canonical: true,
            ..Default::default()
        })
    }

    pub fn has_substruct_match(&self, pattern: &crate::SmartsPattern) -> bool {
        pattern.has_match(self)
    }

    pub fn has_substruct_match_with(
        &self,
        pattern: &crate::SmartsPattern,
        options: &crate::SubstructureOptions,
    ) -> bool {
        pattern.has_match_with(self, options)
    }

    pub fn substruct_matches(
        &self,
        pattern: &crate::SmartsPattern,
        options: &crate::SubstructureOptions,
    ) -> Vec<crate::SubstructureMatch> {
        pattern.find_matches(self, options)
    }

    pub fn unique_substruct_matches(
        &self,
        pattern: &crate::SmartsPattern,
    ) -> Vec<crate::SubstructureMatch> {
        pattern.find_unique_matches(self)
    }

    /// Parse a SMARTS query and generate its 2D depiction.
    pub fn from_smarts(input: &str) -> ChemResult<Self> {
        Ok(crate::io::import_smarts(input, &Default::default())?.molecule)
    }

    /// Write this molecule as a SMARTS query.
    pub fn to_smarts(&self) -> ChemResult<String> {
        Ok(crate::io::export_smarts(self, &Default::default())?.smarts)
    }

    /// Read the molecular graph from a V2000 or V3000 block. Use
    /// [`crate::io::import_mol`] to also retain SUP metadata and import warnings.
    pub fn from_molblock(input: &str) -> ChemResult<Self> {
        Ok(crate::io::import_mol(input, &Default::default())?.molecule)
    }

    /// Write a MOL block, automatically selecting its version.
    pub fn to_molblock(&self) -> ChemResult<String> {
        self.to_molblock_with(&Default::default())
    }

    /// Write a MOL block using the specified version, scale, and SUP metadata.
    pub fn to_molblock_with(&self, options: &crate::MolExportOptions) -> ChemResult<String> {
        Ok(crate::io::export_mol(self, options)?.content)
    }

    /// Generate a 2D depiction using the default bond length and angle.
    pub fn generate_2d_coords(&self) -> ChemResult<Self> {
        self.generate_2d_coords_with(&Default::default())
    }

    /// Generate a 2D depiction using the supplied metrics and stereo constraints.
    pub fn generate_2d_coords_with(&self, options: &crate::LayoutOptions) -> ChemResult<Self> {
        crate::generate_2d_coordinates(self, options)?.apply_to(self)
    }

    /// Redraw the requested scope and return a new molecule.
    pub fn clean_up_2d(&self, options: &crate::CleanUpOptions) -> ChemResult<Self> {
        crate::clean_up_2d(self, options)?.apply_to(self)
    }

    pub fn title(&self) -> Option<&str> {
        self.graph.title.as_deref()
    }

    pub fn atoms(&self) -> &[Atom] {
        &self.graph.atoms
    }

    pub fn bonds(&self) -> &[Bond] {
        &self.graph.bonds
    }

    pub fn multi_center_bonds(&self) -> &[MultiCenterBond] {
        &self.graph.multi_center_bonds
    }

    pub fn stereo_groups(&self) -> &[StereoGroup] {
        &self.graph.stereo_groups
    }

    pub fn atom_count(&self) -> usize {
        self.atoms().len()
    }

    pub fn bond_count(&self) -> usize {
        self.bonds().len()
    }

    pub fn is_empty(&self) -> bool {
        self.atoms().is_empty()
    }

    pub fn atom(&self, index: usize) -> Option<&Atom> {
        self.atoms().get(index)
    }

    pub fn bond(&self, index: usize) -> Option<&Bond> {
        self.bonds().get(index)
    }

    /// Two-center bonds in insertion order, or an empty slice for an unknown atom.
    pub fn incident_bond_indices(&self, atom: usize) -> &[usize] {
        self.adj.get(atom).map(Vec::as_slice).unwrap_or_default()
    }

    pub fn incident_bonds(&self, atom: usize) -> impl Iterator<Item = (usize, &Bond)> {
        self.incident_bond_indices(atom)
            .iter()
            .map(|&index| (index, &self.graph.bonds[index]))
    }

    /// Yields one neighbor per incident bond, including parallel interactions.
    pub fn neighbors(&self, atom: usize) -> impl Iterator<Item = usize> {
        self.incident_bonds(atom)
            .filter_map(move |(_, bond)| bond.other(atom))
    }

    /// Finds the first bond connecting the atoms in either direction.
    pub fn bond_between(&self, a: usize, b: usize) -> Option<(usize, &Bond)> {
        self.incident_bonds(a).find(|(_, bond)| bond.connects(a, b))
    }

    pub fn has_2d_coords(&self) -> bool {
        !self.is_empty() && self.atoms().iter().all(|atom| atom.position.is_some())
    }

    /// Find components linked by covalent, dative, and multicenter bonds.
    pub fn components(&self) -> TopologyInfo {
        crate::topology::connected_components(self)
    }

    /// Optionally allow non-covalent interactions to connect distinct components.
    pub fn components_with_options(&self, merge_non_covalent: bool) -> TopologyInfo {
        crate::topology::connected_components_with_options(self, merge_non_covalent)
    }

    /// Perceive the minimum cycle basis, relevant rings, and ring systems.
    pub fn rings(&self) -> RingInfo {
        self.perception
            .as_ref()
            .map_or_else(|| crate::rings::perceive_rings(self), |p| p.rings.clone())
    }

    /// Calculate atom valences and hydrogen counts in atom index order.
    pub fn valence(&self) -> Vec<AtomValence> {
        self.perception.as_ref().map_or_else(
            || crate::valence::compute_valences(self),
            |p| p.valences.clone(),
        )
    }

    /// Perceive aromatic atoms and bonds and calculate Kekulé bond orders.
    pub fn aromaticity(&self) -> AromaticityInfo {
        crate::aromaticity::perceive_aromaticity(self, &self.rings())
    }

    pub(crate) fn ring_aromaticity_valences(
        &self,
    ) -> (RingInfo, AromaticityInfo, Vec<AtomValence>) {
        if let Some(p) = &self.perception {
            return (p.rings.clone(), p.aromatic.clone(), p.valences.clone());
        }
        let rings = self.rings();
        let aromaticity = crate::aromaticity::perceive_aromaticity(self, &rings);
        let valences =
            crate::valence::compute_valences_with_orders(self, &aromaticity.kekulized_orders);
        (rings, aromaticity, valences)
    }

    /// Reuse one perception pass across descriptor APIs on the same graph.
    pub(crate) fn with_perception<T>(&self, calculate: impl FnOnce(&Self, &Perception) -> T) -> T {
        if let Some(p) = &self.perception {
            return calculate(self, p);
        }
        let (rings, aromatic, valences) = self.ring_aromaticity_valences();
        let p = std::sync::Arc::new(Perception {
            rings,
            aromatic,
            valences,
        });
        let mut working = self.clone();
        working.perception = Some(p.clone());
        calculate(&working, &p)
    }

    /// Assign component-local symmetry classes and canonical atom ranks.
    pub fn symmetry(&self) -> SymmetryInfo {
        let (rings, aromaticity, valences) = self.ring_aromaticity_valences();
        crate::symmetry::compute_symmetry(self, &self.components(), &rings, &aromaticity, &valences)
    }

    /// Assign CIP and relative stereo descriptors from the molecular graph and drawing.
    pub fn cip_stereo(&self) -> StereoInfo {
        let (rings, aromaticity, valences) = self.ring_aromaticity_valences();
        crate::stereo::perceive_stereo(self, &rings, &aromaticity, &valences)
    }

    /// Check chemical and drawing diagnostics with the default strict organic profile.
    pub fn validate(&self) -> ValidationReport {
        self.validate_with(&ValidationOptions::default())
    }

    /// Check chemical and drawing diagnostics using the supplied profile and geometry scale.
    pub fn validate_with(&self, options: &ValidationOptions) -> ValidationReport {
        let (rings, aromaticity, valences) = self.ring_aromaticity_valences();
        let stereo = crate::stereo::perceive_stereo(self, &rings, &aromaticity, &valences);
        crate::validation::validate_molecule(
            self,
            options,
            &self.components(),
            &rings,
            &aromaticity,
            &valences,
            &stereo,
        )
    }

    /// Compute Hill formula, exact mass, molecular weight, and elemental analysis.
    pub fn formula_properties(&self) -> MolecularProperties {
        crate::properties::compute_formula_properties(self, &self.valence())
    }

    pub fn crippen_logp(&self) -> f64 {
        crate::crippen_logp(self)
    }

    pub fn crippen_mr(&self) -> f64 {
        crate::crippen_mr(self)
    }

    pub fn crippen_descriptors(&self) -> crate::CrippenResult {
        crate::crippen_descriptors(self)
    }

    pub fn tpsa(&self) -> f64 {
        crate::tpsa(self)
    }

    pub fn tpsa_with(&self, options: &crate::TpsaOptions) -> f64 {
        crate::tpsa_with(self, options)
    }

    pub fn qed(&self) -> f64 {
        crate::qed(self)
    }

    pub fn qed_with_weights(&self, weights: &crate::QedWeights) -> f64 {
        crate::qed_with_weights(self, weights)
    }

    pub fn qed_properties(&self) -> crate::QedProperties {
        crate::qed_properties(self)
    }

    pub fn lipinski_ro5(&self) -> crate::RuleEvaluation {
        crate::lipinski_ro5(self)
    }

    pub fn veber_rules(&self) -> crate::RuleEvaluation {
        crate::veber_rules(self)
    }

    pub fn egan_rules(&self) -> crate::RuleEvaluation {
        crate::egan_rules(self)
    }

    pub fn ghose_filter(&self) -> crate::RuleEvaluation {
        crate::ghose_filter(self)
    }

    pub fn muegge_filter(&self) -> crate::RuleEvaluation {
        crate::muegge_filter(self)
    }

    pub fn drug_likeness(&self) -> crate::DrugLikenessReport {
        crate::drug_likeness(self)
    }

    pub fn medchem_profile(&self) -> crate::MedChemProfile {
        crate::medchem_profile(self)
    }

    /// Compute all constitutional and topological descriptors in one perception pass.
    pub fn constitutional_descriptors(&self) -> crate::ConstitutionalDescriptors {
        crate::compute_constitutional_descriptors(self)
    }

    pub fn num_rotatable_bonds_with(&self, mode: crate::RotatableBondMode) -> usize {
        crate::num_rotatable_bonds_with(self, mode)
    }

    pub fn num_hbd(&self) -> usize {
        crate::num_hbd(self)
    }

    pub fn num_hba(&self) -> usize {
        crate::num_hba(self)
    }

    pub fn num_lipinski_hbd(&self) -> usize {
        crate::num_lipinski_hbd(self)
    }

    pub fn num_lipinski_hba(&self) -> usize {
        crate::num_lipinski_hba(self)
    }

    pub fn num_rotatable_bonds(&self) -> usize {
        crate::num_rotatable_bonds(self)
    }

    pub fn num_amide_bonds(&self) -> usize {
        crate::num_amide_bonds(self)
    }

    pub fn fraction_csp3(&self) -> f64 {
        crate::fraction_csp3(self)
    }

    pub fn num_heavy_atoms(&self) -> usize {
        crate::num_heavy_atoms(self)
    }

    pub fn num_heteroatoms(&self) -> usize {
        crate::num_heteroatoms(self)
    }

    pub fn formal_charge(&self) -> i32 {
        crate::formal_charge(self)
    }

    pub fn num_rings(&self) -> usize {
        crate::num_rings(self)
    }

    pub fn num_aromatic_rings(&self) -> usize {
        crate::num_aromatic_rings(self)
    }

    pub fn num_spiro_atoms(&self) -> usize {
        crate::num_spiro_atoms(self)
    }

    pub fn num_bridgehead_atoms(&self) -> usize {
        crate::num_bridgehead_atoms(self)
    }

    pub fn num_atom_stereocenters(&self) -> usize {
        crate::num_atom_stereocenters(self)
    }

    pub fn num_unspecified_atom_stereocenters(&self) -> usize {
        crate::num_unspecified_atom_stereocenters(self)
    }

    /// Copies the authored data to a builder for independent editing.
    pub fn to_builder(&self) -> MolBuilder {
        MolBuilder {
            graph: self.graph.clone(),
        }
    }
}

/// Accumulates a molecule, validating the entire graph when built.
#[derive(Debug, Default, Clone)]
pub struct MolBuilder {
    graph: Graph,
}

impl MolBuilder {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_title(mut self, title: impl Into<String>) -> Self {
        self.graph.title = Some(title.into());
        self
    }

    pub fn add_atom(&mut self, atom: Atom) -> usize {
        let index = self.graph.atoms.len();
        self.graph.atoms.push(atom);
        index
    }

    pub fn add_element(&mut self, atomic_number: u8) -> ChemResult<usize> {
        Ok(self.add_atom(Atom::new(atomic_number)?))
    }

    pub fn add_symbol(&mut self, symbol: &str) -> ChemResult<usize> {
        Ok(self.add_atom(Atom::from_symbol(symbol)?))
    }

    pub fn add_bond(&mut self, bond: Bond) -> usize {
        let index = self.graph.bonds.len();
        self.graph.bonds.push(bond);
        index
    }

    pub fn add_bond_with_order(&mut self, from: usize, to: usize, order: BondOrder) -> usize {
        self.add_bond(Bond::new(from, to, order))
    }

    pub fn add_multi_center_bond(&mut self, bond: MultiCenterBond) -> usize {
        let index = self.graph.multi_center_bonds.len();
        self.graph.multi_center_bonds.push(bond);
        index
    }

    pub fn add_stereo_group(&mut self, group: StereoGroup) -> usize {
        let index = self.graph.stereo_groups.len();
        self.graph.stereo_groups.push(group);
        index
    }

    pub fn atom_mut(&mut self, index: usize) -> Option<&mut Atom> {
        self.graph.atoms.get_mut(index)
    }

    pub fn bond_mut(&mut self, index: usize) -> Option<&mut Bond> {
        self.graph.bonds.get_mut(index)
    }

    pub(crate) fn retain_bonds(&mut self, keep: impl FnMut(&Bond) -> bool) {
        self.graph.bonds.retain(keep);
    }

    pub(crate) fn retain_multi_center_bonds(&mut self, keep: impl FnMut(&MultiCenterBond) -> bool) {
        self.graph.multi_center_bonds.retain(keep);
    }

    pub fn build(self) -> ChemResult<Molecule> {
        self.build_checked(false)
    }

    /// Construct a structurally checked graph for diagnostics on invalid atom properties.
    pub fn build_for_validation(self) -> ChemResult<Molecule> {
        self.build_checked(true)
    }

    fn build_checked(self, permit_invalid_chemistry: bool) -> ChemResult<Molecule> {
        for atom in &self.graph.atoms {
            match atom.validate() {
                Err(ChemError::InvalidCharge { .. } | ChemError::InvalidIsotope { .. })
                    if permit_invalid_chemistry => {}
                result => result?,
            }
        }
        let graph = self.graph;
        let atom_count = graph.atoms.len();
        let mut adj = vec![Vec::new(); atom_count];
        let mut covalent_pairs = HashSet::new();
        for (index, bond) in graph.bonds.iter().enumerate() {
            bond.validate(atom_count)?;
            if bond.order.is_covalent() {
                let pair = (bond.from.min(bond.to), bond.from.max(bond.to));
                if !covalent_pairs.insert(pair) {
                    return Err(ChemError::DuplicateCovalentBond {
                        from: pair.0,
                        to: pair.1,
                    });
                }
            }
            adj[bond.from].push(index);
            adj[bond.to].push(index);
        }
        for bond in &graph.multi_center_bonds {
            bond.validate(atom_count)?;
        }
        for group in &graph.stereo_groups {
            group.validate(atom_count)?;
        }
        Ok(Molecule {
            graph,
            adj,
            perception: None,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::PointPt;
    use crate::model::{BondStereo, MultiCenterKind, StereoGroupKind};
    use serde_json::{Value, json};

    fn example() -> MolBuilder {
        let mut builder = MolBuilder::new().with_title("example");
        assert_eq!(builder.add_element(6).unwrap(), 0);
        assert_eq!(builder.add_symbol("O").unwrap(), 1);
        assert_eq!(builder.add_symbol("D").unwrap(), 2);
        assert_eq!(builder.add_bond_with_order(1, 0, BondOrder::Double), 0);
        assert_eq!(builder.add_bond_with_order(2, 1, BondOrder::Single), 1);
        assert_eq!(
            builder.add_multi_center_bond(MultiCenterBond {
                kind: MultiCenterKind::Coordination,
                anchor: 0,
                targets: vec![1, 2],
            }),
            0
        );
        assert_eq!(
            builder.add_stereo_group(StereoGroup {
                kind: StereoGroupKind::Or,
                group_number: 1,
                atoms: vec![0, 1],
            }),
            0
        );
        builder
    }

    #[test]
    fn adjacency_tracks_two_center_bonds_in_insertion_order() {
        let molecule = example().build().unwrap();
        assert_eq!(molecule.title(), Some("example"));
        assert_eq!((molecule.atom_count(), molecule.bond_count()), (3, 2));
        assert_eq!(molecule.atom(2).unwrap().isotope, Some(2));
        assert_eq!(molecule.multi_center_bonds()[0].targets, [1, 2]);
        assert_eq!(molecule.stereo_groups()[0].atoms, [0, 1]);
        assert_eq!(molecule.incident_bond_indices(1), [0, 1]);
        assert_eq!(molecule.neighbors(1).collect::<Vec<_>>(), [0, 2]);
        assert_eq!(molecule.neighbors(0).collect::<Vec<_>>(), [1]);
        assert_eq!(molecule.bond_between(1, 0), Some((0, &molecule.bonds()[0])));
        assert_eq!(molecule.bond_between(0, 1), molecule.bond_between(1, 0));
        assert_eq!(molecule.bond_between(0, 2), None);
        assert_eq!(molecule.atom(3), None);
        assert_eq!(molecule.bond(2), None);
        assert_eq!(molecule.incident_bonds(usize::MAX).count(), 0);
        assert_eq!(molecule.neighbors(usize::MAX).count(), 0);
        assert_eq!(molecule.bond_between(0, usize::MAX), None);
        assert_eq!(molecule.to_builder().build().unwrap(), molecule);
    }

    #[test]
    fn edits_to_a_builder_recompute_adjacency_independently() {
        let initial = example().build().unwrap();
        let mut builder = initial.to_builder();
        builder.bond_mut(0).unwrap().from = 2;
        builder.atom_mut(2).unwrap().formal_charge = -1;
        assert!(builder.bond_mut(2).is_none());
        assert!(builder.atom_mut(3).is_none());
        let edited = builder.build().unwrap();
        assert_eq!(initial.incident_bond_indices(1), [0, 1]);
        assert_eq!(edited.incident_bond_indices(1), [1]);
        assert_eq!(edited.incident_bond_indices(2), [0, 1]);
        assert_eq!(edited.atom(2).unwrap().formal_charge, -1);
        assert_eq!(initial.atom(2).unwrap().formal_charge, 0);
    }

    #[test]
    fn two_dimensional_coordinates_require_every_atom() {
        let mut builder = MolBuilder::new();
        let empty = builder.clone().build().unwrap();
        assert!(empty.is_empty());
        assert!(!empty.has_2d_coords());
        assert!(builder.add_element(0).is_err());
        assert!(builder.add_symbol("Xx").is_err());
        assert_eq!(builder.add_element(1).unwrap(), 0);
        assert!(!builder.clone().build().unwrap().has_2d_coords());
        builder.add_atom(Atom::new(8).unwrap().with_position(PointPt::ZERO));
        assert!(!builder.clone().build().unwrap().has_2d_coords());
        builder.atom_mut(0).unwrap().position = Some(PointPt::new(0.4, -0.3));
        assert!(builder.build().unwrap().has_2d_coords());
    }

    #[test]
    fn duplicate_rule_only_applies_between_covalent_bonds() {
        let mut builder = example();
        builder.add_bond_with_order(0, 1, BondOrder::Hydrogen);
        builder.add_bond_with_order(1, 0, BondOrder::Dative);
        let molecule = builder.clone().build().unwrap();
        assert_eq!(molecule.incident_bond_indices(0), [0, 2, 3]);
        assert_eq!(molecule.neighbors(0).collect::<Vec<_>>(), [1, 1, 1]);
        assert_eq!(molecule.bond_between(0, 1).unwrap().0, 0);
        builder.add_bond_with_order(0, 1, BondOrder::Aromatic);
        assert_eq!(
            builder.build().unwrap_err(),
            ChemError::DuplicateCovalentBond { from: 0, to: 1 }
        );
    }

    #[test]
    fn build_rejects_invalid_atoms_and_endpoints() {
        let mut builder = example();
        builder.atom_mut(1).unwrap().formal_charge = 16;
        assert_eq!(
            builder.build().unwrap_err(),
            ChemError::InvalidCharge { charge: 16 }
        );
        let mut builder = example();
        builder.atom_mut(1).unwrap().isotope = Some(1);
        assert_eq!(
            builder.build().unwrap_err(),
            ChemError::InvalidIsotope {
                atomic_number: 8,
                mass_number: 1
            }
        );
        let mut builder = example();
        builder.add_bond_with_order(2, 2, BondOrder::ZeroOrder);
        assert_eq!(
            builder.build().unwrap_err(),
            ChemError::SelfLoopBond { atom: 2 }
        );
        for (from, to) in [(3, 1), (1, 3)] {
            let mut builder = example();
            builder.add_bond_with_order(from, to, BondOrder::Single);
            assert_eq!(
                builder.build().unwrap_err(),
                ChemError::InvalidAtomIndex {
                    index: 3,
                    atom_count: 3
                }
            );
        }
        let mut builder = example();
        builder.bond_mut(0).unwrap().stereo = BondStereo::Up;
        assert!(builder.build().is_err());
    }

    #[test]
    fn build_validates_multi_center_and_stereo_group_membership() {
        for targets in [vec![1], vec![1, 2, 1], vec![1, 0], vec![1, 3]] {
            let mut builder = example();
            builder.add_multi_center_bond(MultiCenterBond {
                kind: MultiCenterKind::VariableAttachment,
                anchor: 0,
                targets,
            });
            assert!(builder.build().is_err());
        }
        for (group_number, atoms) in [(1, vec![]), (2, vec![1, 1]), (1, vec![3]), (0, vec![2])] {
            let mut builder = example();
            builder.add_stereo_group(StereoGroup {
                kind: StereoGroupKind::And,
                group_number,
                atoms,
            });
            assert!(builder.build().is_err());
        }
    }

    #[test]
    fn serde_rebuilds_the_adjacency_index_from_the_authored_bonds() {
        let molecule = example().build().unwrap();
        let mut wire = serde_json::to_value(&molecule).unwrap();
        assert!(wire.get("adj").is_none());
        assert_eq!(
            serde_json::from_value::<Molecule>(wire.clone()).unwrap(),
            molecule
        );
        // Derived data supplied by a caller cannot affect the decoded topology.
        wire["adj"] = json!([[999]]);
        wire["bonds"][0]["from"] = json!(2);
        let decoded: Molecule = serde_json::from_value(wire).unwrap();
        assert_eq!(decoded.incident_bond_indices(1), [1]);
        assert_eq!(decoded.incident_bond_indices(2), [0, 1]);
    }

    #[test]
    fn serde_rejects_invalid_graph_data() {
        let wire = serde_json::to_value(example().build().unwrap()).unwrap();
        for (path, invalid) in [
            ("/atoms/1/formal_charge", json!(16)),
            ("/atoms/2/isotope", json!(0)),
            ("/bonds/0/from", json!(0)),
            ("/bonds/0/to", json!(2)), // duplicates 2--1
            ("/bonds/1/from", json!(3)),
            ("/multi_center_bonds/0/targets", json!([0, 2])),
            ("/stereo_groups/0/group_number", json!(0)),
        ] {
            let mut bad: Value = wire.clone();
            *bad.pointer_mut(path).unwrap() = invalid;
            assert!(serde_json::from_value::<Molecule>(bad).is_err(), "{path}");
        }
    }
}
