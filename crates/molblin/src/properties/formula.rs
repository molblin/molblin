//! Hill formula, isotope-aware masses and elemental analysis (FR-3.4.1).

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::data::elements::element_by_z;
use crate::{Atom, AtomValence, Molecule};

pub const ELECTRON_MASS_DA: f64 = 0.00054858;

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct FormulaTerm {
    pub atomic_number: u8,
    pub symbol: String,
    pub isotope: Option<u16>,
    pub count: u64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ElementalAnalysisEntry {
    pub atomic_number: u8,
    pub symbol: String,
    pub mass_percent: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MolecularProperties {
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub has_query_atoms: bool,
    pub formula: String,
    pub terms: Vec<FormulaTerm>,
    pub net_charge: i64,
    /// Monoisotopic mass in daltons, adjusted for the net formal charge.
    pub exact_mass: Option<f64>,
    /// Average molecular weight using the actual masses of labeled isotopes.
    pub molecular_weight: Option<f64>,
    pub elemental_analysis: Vec<ElementalAnalysisEntry>,
}

impl Default for MolecularProperties {
    fn default() -> Self {
        Self {
            has_query_atoms: false,
            formula: String::new(),
            terms: Vec::new(),
            net_charge: 0,
            exact_mass: Some(0.0),
            molecular_weight: Some(0.0),
            elemental_analysis: Vec::new(),
        }
    }
}

/// Calculate the composition of distinct selected atoms using their molecular valences.
pub fn compute_atom_set_properties(
    molecule: &Molecule,
    atom_indices: &[usize],
    valences: &[AtomValence],
) -> MolecularProperties {
    let selected = atom_indices.iter().copied().collect::<BTreeSet<_>>();
    compute_properties(
        selected
            .into_iter()
            .filter_map(|id| Some((id, molecule.atom(id)?))),
        valences,
    )
}

pub fn compute_formula_properties(
    molecule: &Molecule,
    valences: &[AtomValence],
) -> MolecularProperties {
    compute_properties(molecule.atoms().iter().enumerate(), valences)
}

fn compute_properties<'a>(
    atoms: impl Iterator<Item = (usize, &'a Atom)>,
    valences: &[AtomValence],
) -> MolecularProperties {
    let mut properties = MolecularProperties::default();
    let mut counts = BTreeMap::<u8, BTreeMap<Option<u16>, u64>>::new();
    let mut unresolved_composition = false;
    for (id, atom) in atoms {
        properties.net_charge += i64::from(atom.formal_charge);
        let Some(z) = atom.atomic_number() else {
            properties.has_query_atoms |= atom.kind.is_query();
            unresolved_composition = true;
            continue;
        };
        *counts
            .entry(z)
            .or_default()
            .entry(atom.isotope)
            .or_default() += 1;
        let implicit = valences.get(id).map_or(0, |v| v.implicit_hydrogens);
        if implicit > 0 {
            *counts.entry(1).or_default().entry(None).or_default() += u64::from(implicit);
        }
    }

    if unresolved_composition {
        properties.exact_mass = None;
        properties.molecular_weight = None;
        return properties;
    }

    let has_carbon = counts.contains_key(&6);
    let mut groups: Vec<_> = counts
        .into_iter()
        .map(|(z, isotopes)| {
            // MolBuilder validates atomic numbers against this table.
            (
                element_by_z(z).expect("validated molecule element"),
                isotopes,
            )
        })
        .collect();
    groups.sort_unstable_by_key(|(element, _)| {
        let priority = match (has_carbon, element.atomic_number) {
            (true, 6) => 0,
            (true, 1) => 1,
            _ => 2,
        };
        (priority, element.symbol.as_str())
    });

    let mut exact_mass = 0.0;
    let mut molecular_weight = 0.0;
    let mut element_masses = Vec::with_capacity(groups.len());
    for (element, isotopes) in groups {
        let mut element_mass = 0.0;
        for (isotope, count) in isotopes {
            let (exact, average) = match isotope {
                Some(a) => {
                    let mass = element
                        .isotope(a)
                        .map_or_else(|| f64::from(a), |i| i.exact_mass);
                    (mass, mass)
                }
                None => (element.monoisotopic_mass, element.standard_atomic_weight),
            };
            exact_mass += exact * count as f64;
            element_mass += average * count as f64;

            let alias = match (element.atomic_number, isotope) {
                (1, Some(2)) => Some("D"),
                (1, Some(3)) => Some("T"),
                _ => None,
            };
            let symbol = alias.unwrap_or(&element.symbol);
            if let (Some(a), None) = (isotope, alias) {
                properties.formula.push_str(&format!("[{a}{symbol}]"));
            } else {
                properties.formula.push_str(symbol);
            }
            if count > 1 {
                properties.formula.push_str(&count.to_string());
            }
            properties.terms.push(FormulaTerm {
                atomic_number: element.atomic_number,
                symbol: symbol.to_owned(),
                isotope,
                count,
            });
        }
        molecular_weight += element_mass;
        element_masses.push((element, element_mass));
    }
    properties.exact_mass = Some(exact_mass - properties.net_charge as f64 * ELECTRON_MASS_DA);
    properties.molecular_weight = Some(molecular_weight);
    match properties.net_charge {
        0 => {}
        1 => properties.formula.push('+'),
        -1 => properties.formula.push('-'),
        charge => properties.formula.push_str(&format!("{charge:+}")),
    }
    if molecular_weight > 0.0 {
        properties.elemental_analysis = element_masses
            .into_iter()
            .map(|(element, mass)| ElementalAnalysisEntry {
                atomic_number: element.atomic_number,
                symbol: element.symbol.clone(),
                mass_percent: mass / molecular_weight * 100.0,
            })
            .collect();
    }
    properties
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BondOrder, MolBuilder};
    use BondOrder::{Double, Single};

    fn graph(symbols: &[&str], edges: &[(usize, usize, BondOrder)]) -> MolBuilder {
        let mut builder = MolBuilder::new();
        for symbol in symbols {
            builder.add_symbol(symbol).unwrap();
        }
        for &(a, b, order) in edges {
            builder.add_bond_with_order(a, b, order);
        }
        builder
    }

    fn edit(builder: &mut MolBuilder, index: usize, change: impl FnOnce(&mut Atom)) {
        change(builder.atom_mut(index).unwrap());
    }

    fn properties(builder: &MolBuilder) -> MolecularProperties {
        builder.clone().build().unwrap().formula_properties()
    }

    fn near(actual: f64, expected: f64, tolerance: f64) {
        assert!(
            (actual - expected).abs() <= tolerance,
            "{actual} differs from {expected} by more than {tolerance}"
        );
    }

    // Kekulé form of Cn1c(=O)c2c(ncn2C)n(C)c1=O. All ten hydrogens are implicit.
    fn caffeine() -> MolBuilder {
        graph(
            &[
                "C", "N", "C", "O", "C", "C", "N", "C", "N", "C", "N", "C", "C", "O",
            ],
            &[
                (0, 1, Single),
                (1, 2, Single),
                (2, 3, Double),
                (2, 4, Single),
                (4, 5, Double),
                (5, 6, Single),
                (6, 7, Double),
                (7, 8, Single),
                (8, 9, Single),
                (5, 10, Single),
                (10, 11, Single),
                (10, 12, Single),
                (12, 13, Double),
                (12, 1, Single),
                (8, 4, Single),
            ],
        )
    }

    #[test]
    fn caffeine_meets_ac_3_4_1() {
        let p = properties(&caffeine());
        assert_eq!(p.formula, "C8H10N4O2");
        near(p.exact_mass.unwrap(), 194.0804, 0.0005);
        near(p.molecular_weight.unwrap(), 194.19, 0.01);
        let expected = [
            (6, "C", 49.48),
            (1, "H", 5.19),
            (7, "N", 28.85),
            (8, "O", 16.48),
        ];
        assert_eq!(p.elemental_analysis.len(), expected.len());
        for (entry, (z, symbol, percent)) in p.elemental_analysis.iter().zip(expected) {
            assert_eq!((entry.atomic_number, entry.symbol.as_str()), (z, symbol));
            near(entry.mass_percent, percent, 0.02);
        }
        near(
            p.elemental_analysis.iter().map(|e| e.mass_percent).sum(),
            100.0,
            0.02,
        );
    }

    fn sulfuric_acid() -> MolBuilder {
        graph(
            &["S", "O", "O", "O", "O"],
            &[
                (0, 1, Single),
                (0, 2, Single),
                (0, 3, Double),
                (0, 4, Double),
            ],
        )
    }

    #[test]
    fn carbon_free_hill_order_uses_element_symbols() {
        let mut salt = graph(&["Na", "Cl"], &[]);
        edit(&mut salt, 0, |na| na.formal_charge = 1);
        edit(&mut salt, 1, |cl| cl.formal_charge = -1);
        let sf6 = graph(
            &["S", "F", "F", "F", "F", "F", "F"],
            &(1..=6).map(|i| (0, i, Single)).collect::<Vec<_>>(),
        );
        for (doc, expected) in [
            (graph(&["O"], &[]), "H2O"),
            (sulfuric_acid(), "H2O4S"),
            (graph(&["N"], &[]), "H3N"),
            (salt, "ClNa"),
            (sf6, "F6S"),
        ] {
            assert_eq!(properties(&doc).formula, expected);
        }
    }

    #[test]
    fn natural_atoms_use_the_reference_masses_for_all_118_elements() {
        // FR-1.1.1.1: omit implicit H to isolate each element's contribution.
        for z in 1..=118 {
            let element = element_by_z(z).unwrap();
            let doc = graph(&[&element.symbol], &[]);
            let atom = compute_formula_properties(&doc.build().unwrap(), &[]);
            assert_eq!(atom.formula, element.symbol);
            assert_eq!(atom.exact_mass, Some(element.monoisotopic_mass));
            assert_eq!(atom.molecular_weight, Some(element.standard_atomic_weight));
            assert_eq!(atom.elemental_analysis[0].mass_percent, 100.0);
        }
    }

    #[test]
    fn exact_mass_accounts_for_missing_or_extra_electrons_once() {
        // FR-3.4.1.2: the independent neutral atom sums use the actual ion compositions.
        let mut ammonium = graph(&["N"], &[]);
        edit(&mut ammonium, 0, |n| n.formal_charge = 1);
        let mut hydroxide = graph(&["O"], &[]);
        edit(&mut hydroxide, 0, |o| o.formal_charge = -1);
        let mut sulfate = sulfuric_acid();
        for i in [1, 2] {
            edit(&mut sulfate, i, |o| o.formal_charge = -1);
        }
        let mut calcium = graph(&["Ca"], &[]);
        edit(&mut calcium, 0, |ca| ca.formal_charge = 2);
        let mass = |z| element_by_z(z).unwrap().monoisotopic_mass;
        for (doc, expected, charge, neutral) in [
            (ammonium, "H4N+", 1, mass(7) + 4.0 * mass(1)),
            (hydroxide, "HO-", -1, mass(8) + mass(1)),
            (sulfate, "O4S-2", -2, mass(16) + 4.0 * mass(8)),
            (calcium, "Ca+2", 2, mass(20)),
        ] {
            let p = properties(&doc);
            assert_eq!(p.formula, expected);
            assert_eq!(p.net_charge, charge);
            near(
                p.exact_mass.unwrap() - neutral,
                -(charge as f64) * ELECTRON_MASS_DA,
                1e-12,
            );
        }
    }

    #[test]
    fn deuterium_and_tritium_share_the_hydrogen_element_group() {
        let heavy_water = graph(&["O", "D", "D"], &[(0, 1, Single), (0, 2, Single)]);
        let p = properties(&heavy_water);
        assert_eq!(p.formula, "D2O");
        let d = &p.terms[0];
        assert_eq!(
            (d.atomic_number, d.symbol.as_str(), d.isotope, d.count),
            (1, "D", Some(2), 2)
        );
        let d_mass = element_by_z(1).unwrap().isotope(2).unwrap().exact_mass;
        let oxygen = element_by_z(8).unwrap();
        near(
            p.exact_mass.unwrap(),
            2.0 * d_mass + oxygen.monoisotopic_mass,
            1e-12,
        );
        near(
            p.molecular_weight.unwrap(),
            2.0 * d_mass + oxygen.standard_atomic_weight,
            1e-12,
        );
        assert_eq!(p.elemental_analysis.len(), 2);
        assert_eq!(p.elemental_analysis[0].symbol, "H");
        near(
            p.elemental_analysis[0].mass_percent,
            200.0 * d_mass / p.molecular_weight.unwrap(),
            1e-12,
        );
        let benzene = graph(
            &["C", "C", "C", "C", "C", "C", "D"],
            &[
                (0, 1, Double),
                (1, 2, Single),
                (2, 3, Double),
                (3, 4, Single),
                (4, 5, Double),
                (5, 0, Single),
                (0, 6, Single),
            ],
        );
        assert_eq!(properties(&benzene).formula, "C6H5D");
        assert_eq!(
            properties(&graph(&["D", "O"], &[(0, 1, Single)])).formula,
            "HDO"
        );
        assert_eq!(
            properties(&graph(&["C", "T"], &[(0, 1, Single)])).formula,
            "CH3T"
        );
        let mut mixed = graph(
            &["C", "T", "D", "H"],
            &[(0, 1, Single), (0, 2, Single), (0, 3, Single)],
        );
        edit(&mut mixed, 3, |h| h.isotope = Some(1));
        assert_eq!(properties(&mixed).formula, "CH[1H]DT");
    }

    #[test]
    fn carbon_isotopes_preserve_hill_order_and_use_isotopic_masses() {
        let carbon = element_by_z(6).unwrap();
        let c13 = carbon.isotope(13).unwrap().exact_mass;
        let mut methane = graph(&["C"], &[]);
        let unlabeled = properties(&methane);
        edit(&mut methane, 0, |c| c.isotope = Some(13));
        let labeled = properties(&methane);
        assert_eq!(labeled.formula, "[13C]H4");
        let term = &labeled.terms[0];
        assert_eq!(
            (
                term.atomic_number,
                term.symbol.as_str(),
                term.isotope,
                term.count
            ),
            (6, "C", Some(13), 1)
        );
        near(
            labeled.exact_mass.unwrap() - unlabeled.exact_mass.unwrap(),
            c13 - carbon.monoisotopic_mass,
            1e-12,
        );
        near(
            labeled.molecular_weight.unwrap() - unlabeled.molecular_weight.unwrap(),
            c13 - carbon.standard_atomic_weight,
            1e-12,
        );

        let mut doc = caffeine();
        edit(&mut doc, 0, |c| c.isotope = Some(13));
        let p = properties(&doc);
        assert_eq!(p.formula, "C7[13C]H10N4O2");
        assert_eq!(p.elemental_analysis.len(), 4);
        near(
            p.elemental_analysis[0].mass_percent,
            (7.0 * carbon.standard_atomic_weight + c13) * 100.0 / p.molecular_weight.unwrap(),
            1e-12,
        );

        // FR-1.1.1.3: an unlisted but valid mass number is its own fallback in Da.
        assert!(carbon.isotope(15).is_none());
        edit(&mut methane, 0, |c| c.isotope = Some(15));
        let bare = compute_formula_properties(&methane.build().unwrap(), &[]);
        assert_eq!(bare.formula, "[15C]");
        assert_eq!(
            (bare.exact_mass, bare.molecular_weight),
            (Some(15.0), Some(15.0))
        );
    }

    #[test]
    fn selected_atoms_are_deduplicated_and_use_whole_molecule_valences() {
        let mut builder = graph(&["C", "O"], &[(0, 1, Single)]);
        builder.add_atom(
            Atom::with_kind(crate::AtomKind::Generic(crate::GenericAtom::AnyHeavy)).unwrap(),
        );
        let molecule = builder.build().unwrap();
        let valences = molecule.valence();
        let selected = |ids: &[usize]| compute_atom_set_properties(&molecule, ids, &valences);
        assert_eq!(selected(&[1, 1, usize::MAX]).formula, "HO");
        assert_eq!(selected(&[0, 1]).formula, "CH4O");
        assert_eq!(selected(&[]), MolecularProperties::default());
        let unknown = selected(&[2]);
        assert!(unknown.has_query_atoms);
        assert!(unknown.exact_mass.is_none() && unknown.molecular_weight.is_none());
        assert!(molecule.formula_properties().formula.is_empty());
        assert_eq!(
            MolBuilder::new().build().unwrap().formula_properties(),
            MolecularProperties::default()
        );
    }
}
