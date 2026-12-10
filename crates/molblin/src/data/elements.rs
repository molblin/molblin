//! Periodic table, isotope, and baseline valence data (FR-1.1.1 and FR-1.1.3.3).
//!
//! Weights follow the [CIAAW standard atomic weights](https://ciaaw.org/atomic-weights.htm),
//! using abridged values for intervals. Elements without a standard weight use the mass
//! number of the longest-lived [CIAAW reference isotope](https://ciaaw.org/radioactive-elements.htm)
//! by central half-life estimate.
//!
//! Terrestrial fractions follow [CIAAW](https://ciaaw.org/isotopic-abundances.htm), with
//! [NIST representative compositions](https://physics.nist.gov/PhysRefData/Compositions/)
//! for intervals. The rounded hafnium fractions are normalized to sum to one.
//! Isotope masses follow [AME2026](https://amdc.impcas.ac.cn/web/masseval.html),
//! including its estimates. Natural Ta-180 includes the NUBASE isomer excitation energy.
//! Hydrogen uses the project-specified masses and abundances.

use std::collections::{HashMap, HashSet};
use std::sync::OnceLock;

use serde::{Deserialize, Serialize};

use crate::error::{ChemError, ChemResult};

const ELEMENTS_JSON: &str = include_str!("../../data/elements.json");
const ELEMENT_COUNT: u8 = 118;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct IsotopeData {
    pub mass_number: u16,
    /// Isotopic mass in daltons.
    pub exact_mass: f64,
    /// Representative terrestrial abundance as a fraction.
    pub abundance: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ChargedValences {
    pub charge: i8,
    pub valences: Vec<u8>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ElementData {
    pub atomic_number: u8,
    pub symbol: String,
    pub name: String,
    pub standard_atomic_weight: f64,
    pub monoisotopic_mass: f64,
    pub valence_electrons: u8,
    pub is_metal: bool,
    pub is_transition_metal: bool,
    pub is_halogen: bool,
    pub is_heteroatom: bool,
    pub neutral_valences: Vec<u8>,
    pub charged_valences: Vec<ChargedValences>,
    pub isotopes: Vec<IsotopeData>,
}

impl ElementData {
    /// Baseline covalent valences for a formal charge (FR-1.1.3.3).
    pub fn permitted_valences(&self, charge: i8) -> &[u8] {
        if charge == 0 {
            return &self.neutral_valences;
        }
        if let Some(entry) = self.charged_valences.iter().find(|v| v.charge == charge) {
            return &entry.valences;
        }
        if self.is_metal || self.is_transition_metal {
            &[0]
        } else {
            &[]
        }
    }

    pub fn isotope(&self, mass_number: u16) -> Option<&IsotopeData> {
        self.isotopes.iter().find(|i| i.mass_number == mass_number)
    }

    /// Returns the most abundant isotope, or the reference isotope for an
    /// element represented by a single isotope of zero abundance.
    pub fn most_abundant_isotope(&self) -> Option<&IsotopeData> {
        self.isotopes
            .iter()
            .max_by(|a, b| a.abundance.total_cmp(&b.abundance))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct ResolvedElement {
    pub atomic_number: u8,
    pub isotope: Option<u16>,
}

struct PeriodicTable {
    elements: Vec<ElementData>,
    symbols: HashMap<String, u8>,
}

fn data_error(message: impl Into<String>) -> ChemError {
    ChemError::EmbeddedDataError {
        dataset: "elements".into(),
        message: message.into(),
    }
}

impl PeriodicTable {
    fn parse(json: &str) -> ChemResult<Self> {
        let elements: Vec<ElementData> =
            serde_json::from_str(json).map_err(|error| data_error(error.to_string()))?;
        if elements.len() != usize::from(ELEMENT_COUNT) {
            return Err(data_error(format!(
                "expected {ELEMENT_COUNT} elements, found {}",
                elements.len()
            )));
        }
        let mut symbols = HashMap::with_capacity(elements.len());
        for (expected, e) in (1..=ELEMENT_COUNT).zip(&elements) {
            if e.atomic_number != expected {
                return Err(data_error(format!(
                    "expected atomic number {expected}, found {}",
                    e.atomic_number
                )));
            }
            if e.symbol.trim().is_empty()
                || matches!(e.symbol.as_str(), "D" | "T")
                || symbols.insert(e.symbol.clone(), expected).is_some()
            {
                return Err(data_error(format!(
                    "invalid or duplicate symbol {:?} for Z={expected}",
                    e.symbol
                )));
            }
            if !e.standard_atomic_weight.is_finite()
                || e.standard_atomic_weight <= 0.0
                || !e.monoisotopic_mass.is_finite()
                || e.monoisotopic_mass <= 0.0
            {
                return Err(data_error(format!(
                    "invalid atomic weight or monoisotopic mass for {}",
                    e.symbol
                )));
            }
            if e.isotopes.is_empty() {
                return Err(data_error(format!("missing isotopes for {}", e.symbol)));
            }
            let mut mass_numbers = HashSet::new();
            for i in &e.isotopes {
                if i.mass_number < u16::from(expected)
                    || !mass_numbers.insert(i.mass_number)
                    || !i.exact_mass.is_finite()
                    || i.exact_mass <= 0.0
                    || !(0.0..=1.0).contains(&i.abundance)
                {
                    return Err(data_error(format!(
                        "invalid or duplicate isotope {}-{}",
                        e.symbol, i.mass_number
                    )));
                }
            }
        }
        Ok(Self { elements, symbols })
    }
}

fn table() -> ChemResult<&'static PeriodicTable> {
    static TABLE: OnceLock<ChemResult<PeriodicTable>> = OnceLock::new();
    TABLE
        .get_or_init(|| PeriodicTable::parse(ELEMENTS_JSON))
        .as_ref()
        .map_err(Clone::clone)
}

pub fn all_elements() -> ChemResult<&'static [ElementData]> {
    Ok(&table()?.elements)
}

pub fn element_by_z(atomic_number: u8) -> ChemResult<&'static ElementData> {
    if !(1..=ELEMENT_COUNT).contains(&atomic_number) {
        return Err(ChemError::InvalidAtomicNumber { atomic_number });
    }
    Ok(&all_elements()?[usize::from(atomic_number - 1)])
}

/// Resolves an exact, case-sensitive IUPAC symbol or the hydrogen aliases D and T.
pub fn resolve_symbol(symbol: &str) -> ChemResult<ResolvedElement> {
    let table = table()?;
    let (atomic_number, isotope) = match symbol {
        "D" => (1, Some(2)),
        "T" => (1, Some(3)),
        _ => (
            *table
                .symbols
                .get(symbol)
                .ok_or_else(|| ChemError::InvalidElement {
                    symbol: symbol.to_owned(),
                })?,
            None,
        ),
    };
    Ok(ResolvedElement {
        atomic_number,
        isotope,
    })
}

pub fn element_by_symbol(symbol: &str) -> ChemResult<&'static ElementData> {
    element_by_z(resolve_symbol(symbol)?.atomic_number)
}

/// FR-1.1.1.3 permits every A >= Z, including isotopes absent from the table.
pub fn validate_isotope(atomic_number: u8, mass_number: u16) -> ChemResult<()> {
    element_by_z(atomic_number)?;
    if mass_number < u16::from(atomic_number) {
        return Err(ChemError::InvalidIsotope {
            atomic_number,
            mass_number,
        });
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_iupac_elements_round_trip_in_atomic_number_order() -> ChemResult<()> {
        // FR-1.1.1.1
        let symbols = "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og";
        let elements = all_elements()?;
        assert_eq!(elements.len(), 118);
        assert_eq!(symbols.split_whitespace().count(), elements.len());
        for ((z, symbol), element) in (1..=118).zip(symbols.split_whitespace()).zip(elements) {
            assert_eq!(
                (element.atomic_number, element.symbol.as_str()),
                (z, symbol)
            );
            assert_eq!(element_by_z(z)?, element);
            assert_eq!(
                resolve_symbol(symbol)?,
                ResolvedElement {
                    atomic_number: z,
                    isotope: None
                }
            );
            assert_eq!(element_by_symbol(symbol)?, element);
            assert_eq!(
                element.most_abundant_isotope().map(|i| i.exact_mass),
                Some(element.monoisotopic_mass)
            );
        }
        assert_eq!(elements[0].name, "Hydrogen");
        assert_eq!(elements[117].name, "Oganesson");
        Ok(())
    }

    #[test]
    fn hydrogen_aliases_select_exact_isotopes() -> ChemResult<()> {
        // FR-1.1.1.2
        for (symbol, a, mass) in [("D", 2, 2.01410178), ("T", 3, 3.01604928)] {
            assert_eq!(
                resolve_symbol(symbol)?,
                ResolvedElement {
                    atomic_number: 1,
                    isotope: Some(a)
                }
            );
            assert_eq!(element_by_symbol(symbol)?.symbol, "H");
            assert_eq!(
                element_by_symbol(symbol)?.isotope(a).map(|i| i.exact_mass),
                Some(mass)
            );
        }
        Ok(())
    }

    #[test]
    fn invalid_symbols_preserve_input_in_error() {
        for symbol in ["", "Xx", "d", "t", "h", " H", "H "] {
            let error = ChemError::InvalidElement {
                symbol: symbol.into(),
            };
            assert_eq!(resolve_symbol(symbol), Err(error.clone()));
            assert_eq!(element_by_symbol(symbol), Err(error));
        }
    }

    #[test]
    fn isotope_validity_is_independent_of_mass_availability() -> ChemResult<()> {
        // FR-1.1.1.3
        for (z, a) in [(6, 12), (6, 14), (1, 1), (92, 235), (26, 56), (118, 118)] {
            validate_isotope(z, a)?;
        }
        assert_eq!(
            element_by_z(6)?.isotope(12).map(|i| i.exact_mass),
            Some(12.0)
        );
        validate_isotope(6, u16::MAX)?;
        assert_eq!(element_by_z(6)?.isotope(u16::MAX), None);
        for (atomic_number, mass_number) in [(6, 5), (1, 0)] {
            let error = ChemError::InvalidIsotope {
                atomic_number,
                mass_number,
            };
            assert_eq!(validate_isotope(atomic_number, mass_number), Err(error));
        }
        for z in [0_u8, 119, 255] {
            let error = ChemError::InvalidAtomicNumber { atomic_number: z };
            assert_eq!(element_by_z(z), Err(error.clone()));
            assert_eq!(validate_isotope(z, 0), Err(error));
        }
        Ok(())
    }

    #[test]
    fn baseline_permitted_valences_cover_neutral_charged_and_metal_rules() -> ChemResult<()> {
        // FR-1.1.3.3 and the explicit metal hydride override in FR-1.1.5.
        let cases: &[(&str, [&[u8]; 3])] = &[
            ("H", [&[1], &[0], &[0]]),
            ("D", [&[1], &[0], &[0]]),
            ("T", [&[1], &[0], &[0]]),
            ("B", [&[3], &[4], &[2]]),
            ("C", [&[4], &[3], &[3]]),
            ("N", [&[3], &[2], &[4]]),
            ("O", [&[2], &[1], &[3]]),
            ("F", [&[1], &[0], &[2]]),
            ("Al", [&[0], &[4], &[0]]),
            ("Si", [&[4], &[5], &[]]),
            ("P", [&[3, 5], &[2, 4, 6], &[4]]),
            ("S", [&[2, 4, 6], &[1, 3, 5], &[3, 5]]),
            ("Cl", [&[1, 3, 5, 7], &[0], &[2]]),
            ("Br", [&[1, 3, 5, 7], &[0], &[2]]),
            ("I", [&[1, 3, 5, 7], &[0, 2, 4], &[2]]),
            ("Xe", [&[0, 2, 4, 6], &[], &[]]),
        ];
        for &(symbol, [neutral, anion, cation]) in cases {
            let e = element_by_symbol(symbol)?;
            for (charge, expected) in [(0, neutral), (-1, anion), (1, cation)] {
                assert_eq!(
                    e.permitted_valences(charge),
                    expected,
                    "{symbol} at charge {charge}"
                );
            }
        }
        assert_eq!(element_by_symbol("Si")?.permitted_valences(-2), &[6]);
        assert!(element_by_symbol("N")?.permitted_valences(2).is_empty());
        for e in all_elements()?.iter().filter(|e| e.is_metal) {
            for charge in [-2, 0, 2, 3] {
                assert_eq!(
                    e.permitted_valences(charge),
                    &[0],
                    "{} at charge {charge}",
                    e.symbol
                );
            }
        }
        Ok(())
    }

    #[test]
    fn element_flags_follow_query_classifications() -> ChemResult<()> {
        // FR-1.1.4.1
        for e in all_elements()? {
            let z = e.atomic_number;
            assert_eq!(e.is_heteroatom, !matches!(z, 1 | 6));
            assert_eq!(e.is_halogen, matches!(z, 9 | 17 | 35 | 53 | 85));
            if matches!(z, 21..=30 | 39..=48 | 72..=80 | 104..=112) {
                assert!(e.is_transition_metal, "{}", e.symbol);
            }
            if e.is_transition_metal || matches!(z, 3 | 4 | 13 | 57..=71 | 89..=103) {
                assert!(e.is_metal, "{}", e.symbol);
            }
            if matches!(z, 1 | 2 | 5..=10 | 14..=18 | 32..=36 | 51..=54 | 85..=86 | 117..=118) {
                assert!(!e.is_metal, "{}", e.symbol);
            }
        }
        Ok(())
    }

    #[test]
    fn terrestrial_distributions_are_normalized_and_reference_isotopes_have_zero_abundance()
    -> ChemResult<()> {
        for e in all_elements()? {
            let total: f64 = e.isotopes.iter().map(|i| i.abundance).sum();
            if matches!(e.atomic_number, 43 | 61 | 84..=89 | 93..=118) {
                assert_eq!(total, 0.0, "{}", e.symbol);
            } else {
                assert!((total - 1.0).abs() < 1e-6, "{} sums to {total}", e.symbol);
            }
        }
        Ok(())
    }

    #[test]
    fn halogen_isotopes_carry_terrestrial_abundance_fractions() -> ChemResult<()> {
        for (symbol, isotopes) in [
            ("Br", [(79, 0.5069), (81, 0.4931)]),
            ("Cl", [(35, 0.7576), (37, 0.2424)]),
        ] {
            let e = element_by_symbol(symbol)?;
            for (a, abundance) in isotopes {
                let isotope = e.isotope(a).expect("natural halogen isotope");
                assert!((isotope.abundance - abundance).abs() < 1e-4);
            }
        }
        Ok(())
    }

    #[test]
    fn damaged_dataset_returns_identified_embedded_data_errors() {
        fn assert_rejected(json: &str) {
            assert!(
                matches!(PeriodicTable::parse(json), Err(ChemError::EmbeddedDataError { dataset, message }) if dataset == "elements" && !message.is_empty())
            );
        }
        assert_rejected("{");
        assert_rejected("[]");
        use serde_json::{Value, json};
        let original: Value = serde_json::from_str(ELEMENTS_JSON).expect("fixture");
        for (field, invalid) in [
            ("atomic_number", json!(1)),
            ("symbol", json!("H")),
            ("symbol", json!("")),
            ("symbol", json!("D")),
            ("symbol", json!("T")),
            ("standard_atomic_weight", json!(0)),
            ("monoisotopic_mass", json!(-1)),
            ("isotopes", json!([])),
            (
                "isotopes",
                json!([original[1]["isotopes"][0], original[1]["isotopes"][0]]),
            ),
        ] {
            let mut data = original.clone();
            data[1][field] = invalid;
            assert_rejected(&data.to_string());
        }
        for (field, invalid) in [
            ("mass_number", json!(1)),
            ("exact_mass", json!(0)),
            ("abundance", json!(-0.1)),
            ("abundance", json!(1.1)),
        ] {
            let mut data = original.clone();
            data[1]["isotopes"][0][field] = invalid;
            assert_rejected(&data.to_string());
        }
    }
}
