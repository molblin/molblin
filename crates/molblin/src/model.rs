//! Chemical value types with dense atom indices local to a molecule.

use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};

use crate::data::elements::{element_by_z, resolve_symbol, validate_isotope};
use crate::error::{ChemError, ChemResult};
use crate::geom::PointPt;

pub const MIN_FORMAL_CHARGE: i8 = -15;
pub const MAX_FORMAL_CHARGE: i8 = 15;

/// Explicit electronic state (FR-1.1.2.2).
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum RadicalState {
    #[default]
    None,
    Monoradical,
    DiradicalSinglet,
    DiradicalTriplet,
}

impl RadicalState {
    pub const fn electron_count(self) -> u8 {
        match self {
            Self::None => 0,
            Self::Monoradical => 1,
            Self::DiradicalSinglet | Self::DiradicalTriplet => 2,
        }
    }
}
// FR-1.1.4.1–3: authored atom predicates.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum GenericAtom {
    AnyHeavy,
    Hetero,
    Halogen,
    Metal,
    Any,
}

impl GenericAtom {
    pub const fn symbol(self) -> &'static str {
        match self {
            Self::AnyHeavy => "A",
            Self::Hetero => "Q",
            Self::Halogen => "X",
            Self::Metal => "M",
            Self::Any => "*",
        }
    }

    pub fn matches_element(self, atomic_number: u8) -> bool {
        let Ok(element) = element_by_z(atomic_number) else {
            return false;
        };
        match self {
            Self::AnyHeavy => atomic_number != 1,
            Self::Hetero => !matches!(atomic_number, 1 | 6),
            Self::Halogen => matches!(atomic_number, 9 | 17 | 35 | 53 | 85),
            Self::Metal => element.is_metal,
            Self::Any => true,
        }
    }
}

impl std::fmt::Display for GenericAtom {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.symbol())
    }
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct AtomList {
    pub elements: Vec<u8>,
    pub negated: bool,
}

impl AtomList {
    pub fn new(elements: Vec<u8>, negated: bool) -> ChemResult<Self> {
        let list = Self { elements, negated };
        list.validate()?;
        Ok(list)
    }

    pub fn validate(&self) -> ChemResult<()> {
        if self.elements.is_empty() {
            return Err(ChemError::ValidationFailed {
                message: "atom list cannot be empty".into(),
            });
        }
        let mut seen = BTreeSet::new();
        for &z in &self.elements {
            element_by_z(z)?;
            if !seen.insert(z) {
                return Err(ChemError::ValidationFailed {
                    message: format!("duplicate atomic number {z} in atom list"),
                });
            }
        }
        Ok(())
    }

    pub fn matches_element(&self, atomic_number: u8) -> bool {
        element_by_z(atomic_number).is_ok()
            && (self.elements.contains(&atomic_number) ^ self.negated)
    }

    pub fn label(&self) -> String {
        let symbols: Vec<_> = self.elements.iter().map(|&z| element_label(z)).collect();
        let prefix = if self.negated { "NOT " } else { "" };
        format!("{prefix}[{}]", symbols.join(","))
    }
}

fn element_label(z: u8) -> &'static str {
    element_by_z(z).map_or("?", |element| element.symbol.as_str())
}

impl std::fmt::Display for AtomList {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.label())
    }
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum AtomKind {
    Element(u8),
    Generic(GenericAtom),
    List(AtomList),
}

impl AtomKind {
    pub const fn atomic_number(&self) -> Option<u8> {
        match self {
            Self::Element(z) => Some(*z),
            _ => None,
        }
    }

    pub const fn is_query(&self) -> bool {
        matches!(self, Self::Generic(_) | Self::List(_))
    }

    pub fn matches_element(&self, atomic_number: u8) -> bool {
        match self {
            Self::Element(z) => *z == atomic_number && element_by_z(*z).is_ok(),
            Self::Generic(generic) => generic.matches_element(atomic_number),
            Self::List(list) => list.matches_element(atomic_number),
        }
    }

    pub fn validate(&self) -> ChemResult<()> {
        match self {
            Self::Element(z) => element_by_z(*z).map(|_| ()),
            Self::Generic(_) => Ok(()),
            Self::List(list) => list.validate(),
        }
    }

    pub fn label(&self) -> String {
        match self {
            Self::Element(z) => element_label(*z).into(),
            Self::Generic(generic) => generic.symbol().into(),
            Self::List(list) => list.label(),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum QueryCount {
    AsDrawn,
    Exact(u8),
    AtLeast(u8),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum AromaticityConstraint {
    Aromatic,
    Aliphatic,
}

#[derive(
    Debug, Default, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
)]
pub struct AtomQuery {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ring_bond_count: Option<QueryCount>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub substitution_count: Option<QueryCount>,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub unsaturated: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub aromaticity: Option<AromaticityConstraint>,
}

impl AtomQuery {
    pub const fn is_empty(&self) -> bool {
        self.ring_bond_count.is_none()
            && self.substitution_count.is_none()
            && !self.unsaturated
            && self.aromaticity.is_none()
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Atom {
    pub kind: AtomKind,
    #[serde(default)]
    pub query: AtomQuery,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub position: Option<PointPt>,
    #[serde(default)]
    pub formal_charge: i8,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub isotope: Option<u16>,
    #[serde(default)]
    pub radical: RadicalState,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub explicit_lone_pairs: Option<u8>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub explicit_valence: Option<u8>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub atom_map: Option<u32>,
}

impl Atom {
    pub fn new(atomic_number: u8) -> ChemResult<Self> {
        Self::with_kind(AtomKind::Element(atomic_number))
    }

    pub fn from_symbol(symbol: &str) -> ChemResult<Self> {
        let resolved = resolve_symbol(symbol)?;
        let mut atom = Self::new(resolved.atomic_number)?;
        atom.isotope = resolved.isotope;
        Ok(atom)
    }

    pub fn with_kind(kind: AtomKind) -> ChemResult<Self> {
        kind.validate()?;
        Ok(Self {
            kind,
            position: None,
            query: AtomQuery::default(),
            formal_charge: 0,
            isotope: None,
            radical: RadicalState::None,
            explicit_lone_pairs: None,
            explicit_valence: None,
            atom_map: None,
        })
    }

    pub const fn atomic_number(&self) -> Option<u8> {
        self.kind.atomic_number()
    }

    pub const fn is_query(&self) -> bool {
        self.kind.is_query() || !self.query.is_empty()
    }

    #[must_use]
    pub fn with_position(mut self, position: PointPt) -> Self {
        self.position = Some(position);
        self
    }

    #[must_use]
    pub fn with_charge(mut self, charge: i8) -> Self {
        self.formal_charge = charge;
        self
    }

    #[must_use]
    pub fn with_isotope(mut self, isotope: u16) -> Self {
        self.isotope = Some(isotope);
        self
    }

    #[must_use]
    pub fn with_radical(mut self, radical: RadicalState) -> Self {
        self.radical = radical;
        self
    }

    #[must_use]
    pub fn with_atom_map(mut self, atom_map: u32) -> Self {
        self.atom_map = Some(atom_map);
        self
    }

    #[must_use]
    pub fn with_query(mut self, query: AtomQuery) -> Self {
        self.query = query;
        self
    }

    pub fn validate(&self) -> ChemResult<()> {
        self.kind.validate()?;
        if self.position.is_some_and(|point| !point.is_finite()) {
            return Err(ChemError::ValidationFailed {
                message: "atom requires finite coordinates".into(),
            });
        }
        if !(MIN_FORMAL_CHARGE..=MAX_FORMAL_CHARGE).contains(&self.formal_charge) {
            return Err(ChemError::InvalidCharge {
                charge: self.formal_charge,
            });
        }
        if let Some(mass_number) = self.isotope {
            let z = self
                .atomic_number()
                .ok_or_else(|| ChemError::ValidationFailed {
                    message: "generic or list atom cannot have an isotope".into(),
                })?;
            validate_isotope(z, mass_number)?;
        }
        Ok(())
    }
}

/// Two-center bond orders and interactions (FR-1.2.1).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[repr(u8)]
pub enum BondOrder {
    Single = 1,
    Double = 2,
    Triple = 3,
    Quadruple = 4,
    Aromatic,
    /// Directional coordination from the donor (`Bond::from`) to the acceptor (`Bond::to`).
    Dative,
    Hydrogen,
    Ionic,
    ZeroOrder,
}

impl BondOrder {
    pub const fn increment_standard(self) -> Option<Self> {
        match self {
            Self::Single => Some(Self::Double),
            Self::Double => Some(Self::Triple),
            _ => None,
        }
    }

    pub const fn is_covalent(self) -> bool {
        matches!(
            self,
            Self::Single | Self::Double | Self::Triple | Self::Quadruple | Self::Aromatic
        )
    }

    pub const fn is_dative(self) -> bool {
        matches!(self, Self::Dative)
    }

    pub const fn is_non_covalent(self) -> bool {
        matches!(self, Self::Hydrogen | Self::Ionic | Self::ZeroOrder)
    }

    pub const fn order_x2(self) -> u8 {
        match self {
            Self::Single => 2,
            Self::Aromatic => 3,
            Self::Double => 4,
            Self::Triple => 6,
            Self::Quadruple => 8,
            Self::Dative | Self::Hydrogen | Self::Ionic | Self::ZeroOrder => 0,
        }
    }

    pub const fn is_aromatic(self) -> bool {
        matches!(self, Self::Aromatic)
    }

    pub const fn integral_order(self) -> Option<u8> {
        if self.is_aromatic() || !self.is_covalent() {
            None
        } else {
            Some(self.order_x2() / 2)
        }
    }

    pub const fn as_f64(self) -> f64 {
        self.order_x2() as f64 / 2.0
    }
}

/// Authored bond depiction (FR-1.2.2). The narrow end is `Bond::from`.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum BondStereo {
    #[default]
    None,
    Up,
    Down,
    Either,
    CrossedDouble,
    PerspectiveBold,
    PerspectiveHashed,
}

impl BondStereo {
    pub const fn is_compatible_with(self, order: BondOrder) -> bool {
        match self {
            Self::None => true,
            Self::CrossedDouble => matches!(order, BondOrder::Double),
            Self::Up
            | Self::Down
            | Self::Either
            | Self::PerspectiveBold
            | Self::PerspectiveHashed => matches!(order, BondOrder::Single),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum StereoGroupKind {
    Abs,
    Or,
    And,
}

#[derive(
    Debug, Default, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
)]
pub enum BondQuery {
    /// The bond carries its exact authored order.
    #[default]
    None,
    SingleOrDouble,
    SingleOrAromatic,
    DoubleOrAromatic,
    Any,
}

impl BondQuery {
    pub const fn matches_order(self, order: BondOrder) -> bool {
        match self {
            Self::None => false,
            Self::SingleOrDouble => matches!(order, BondOrder::Single | BondOrder::Double),
            Self::SingleOrAromatic => matches!(order, BondOrder::Single | BondOrder::Aromatic),
            Self::DoubleOrAromatic => matches!(order, BondOrder::Double | BondOrder::Aromatic),
            Self::Any => order.is_covalent(),
        }
    }
}

#[derive(
    Debug, Default, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
)]
pub enum BondTopology {
    #[default]
    Either,
    Ring,
    Chain,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct Bond {
    pub from: usize,
    pub to: usize,
    pub order: BondOrder,
    #[serde(default)]
    pub stereo: BondStereo,
    #[serde(default)]
    pub query: BondQuery,
    #[serde(default)]
    pub topology: BondTopology,
}

impl Bond {
    pub const fn new(from: usize, to: usize, order: BondOrder) -> Self {
        Self {
            from,
            to,
            order,
            stereo: BondStereo::None,
            query: BondQuery::None,
            topology: BondTopology::Either,
        }
    }

    pub fn is_query(&self) -> bool {
        self.query != BondQuery::None || self.topology != BondTopology::Either
    }

    pub fn connects(&self, a: usize, b: usize) -> bool {
        self.other(a) == Some(b)
    }

    pub fn other(&self, atom: usize) -> Option<usize> {
        if self.from == atom {
            Some(self.to)
        } else if self.to == atom {
            Some(self.from)
        } else {
            None
        }
    }

    pub fn validate(&self, atom_count: usize) -> ChemResult<()> {
        check_index(self.from, atom_count)?;
        check_index(self.to, atom_count)?;
        if self.from == self.to {
            return Err(ChemError::SelfLoopBond { atom: self.from });
        }
        if !self.stereo.is_compatible_with(self.order) {
            return Err(ChemError::ValidationFailed {
                message: format!(
                    "{:?} stereo is incompatible with {:?} order",
                    self.stereo, self.order
                ),
            });
        }
        if self.query != BondQuery::None
            && (!self.order.is_covalent() || self.stereo != BondStereo::None)
        {
            return Err(ChemError::ValidationFailed {
                message: "bond order queries require a covalent order without stereo".into(),
            });
        }
        if self.topology != BondTopology::Either && self.order.is_non_covalent() {
            return Err(ChemError::ValidationFailed {
                message: "non-covalent bonds cannot have a ring or chain constraint".into(),
            });
        }
        Ok(())
    }
}

fn check_index(index: usize, atom_count: usize) -> ChemResult<()> {
    if index >= atom_count {
        return Err(ChemError::InvalidAtomIndex { index, atom_count });
    }
    Ok(())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum MultiCenterKind {
    Coordination,
    VariableAttachment,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct MultiCenterBond {
    pub kind: MultiCenterKind,
    pub anchor: usize,
    pub targets: Vec<usize>,
}

impl MultiCenterBond {
    pub fn new(kind: MultiCenterKind, anchor: usize, targets: Vec<usize>) -> Self {
        Self {
            kind,
            anchor,
            targets,
        }
    }

    pub fn hapticity(&self) -> usize {
        self.targets.len()
    }

    pub fn contains_atom(&self, atom: usize) -> bool {
        self.anchor == atom || self.targets.contains(&atom)
    }

    pub fn validate(&self, atom_count: usize) -> ChemResult<()> {
        check_index(self.anchor, atom_count)?;
        if self.targets.len() < 2 {
            return Err(ChemError::ValidationFailed {
                message: "multi-center bond requires at least two targets".into(),
            });
        }
        let mut seen = BTreeSet::from([self.anchor]);
        for &target in &self.targets {
            check_index(target, atom_count)?;
            if !seen.insert(target) {
                return Err(ChemError::ValidationFailed {
                    message: format!(
                        "multi-center bond repeats atom {target} among its anchor and targets"
                    ),
                });
            }
        }
        Ok(())
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct StereoGroup {
    pub kind: StereoGroupKind,
    pub group_number: u16,
    pub atoms: Vec<usize>,
}

impl StereoGroup {
    pub fn new(kind: StereoGroupKind, group_number: u16, atoms: Vec<usize>) -> Self {
        Self {
            kind,
            group_number,
            atoms,
        }
    }

    pub fn validate(&self, atom_count: usize) -> ChemResult<()> {
        if self.atoms.is_empty() {
            return Err(ChemError::ValidationFailed {
                message: "stereo group requires at least one atom".into(),
            });
        }
        if self.kind != StereoGroupKind::Abs && self.group_number == 0 {
            return Err(ChemError::ValidationFailed {
                message: "OR and AND stereo groups require a positive group number".into(),
            });
        }
        let mut seen = BTreeSet::new();
        for &index in &self.atoms {
            check_index(index, atom_count)?;
            if !seen.insert(index) {
                return Err(ChemError::ValidationFailed {
                    message: format!("stereo group repeats atom {index}"),
                });
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fr_1_1_4_query_predicates_match_only_valid_elements() {
        use GenericAtom::*;
        let elements = [1, 6, 7, 17, 26, 85, 117, 118];
        for (generic, symbol, matches) in [
            (
                AnyHeavy,
                "A",
                [false, true, true, true, true, true, true, true],
            ),
            (
                Hetero,
                "Q",
                [false, false, true, true, true, true, true, true],
            ),
            (
                Halogen,
                "X",
                [false, false, false, true, false, true, false, false],
            ),
            (
                Metal,
                "M",
                elements.map(|z| element_by_z(z).unwrap().is_metal),
            ),
            (Any, "*", [true; 8]),
        ] {
            let kind = AtomKind::Generic(generic);
            assert_eq!(kind.label(), symbol);
            assert_eq!(generic.to_string(), symbol);
            assert_eq!(elements.map(|z| kind.matches_element(z)), matches);
            assert!(!kind.matches_element(0) && !kind.matches_element(119));
        }
        assert!(Metal.matches_element(26) && !Metal.matches_element(6));
        for z in [9, 17, 35, 53, 85] {
            assert!(Halogen.matches_element(z));
        }
        for (list, label, member, other) in [
            (
                AtomList::new(vec![7, 8, 16], false).unwrap(),
                "[N,O,S]",
                8,
                6,
            ),
            (AtomList::new(vec![6, 1], true).unwrap(), "NOT [C,H]", 8, 6),
        ] {
            assert_eq!(list.to_string(), label);
            assert!(list.matches_element(member));
            assert!(!list.matches_element(other) && !list.matches_element(119));
            assert_eq!(AtomKind::List(list).label(), label);
        }
        for elements in [vec![], vec![0], vec![119], vec![8, 7, 8]] {
            assert!(AtomList::new(elements, false).is_err());
        }
    }

    #[test]
    fn fr_1_1_1_atom_symbols_and_isotope_bounds() {
        for (symbol, z, mass) in [("Og", 118, None), ("D", 1, Some(2)), ("T", 1, Some(3))] {
            let atom = Atom::from_symbol(symbol).unwrap();
            assert_eq!((atom.atomic_number(), atom.isotope), (Some(z), mass));
        }
        assert!(Atom::from_symbol("c").is_err());
        for z in [0, 119] {
            assert_eq!(
                Atom::new(z),
                Err(ChemError::InvalidAtomicNumber { atomic_number: z })
            );
        }
        let carbon = Atom::new(6).unwrap();
        assert!(carbon.clone().with_isotope(800).validate().is_ok());
        assert_eq!(
            carbon.with_isotope(5).validate(),
            Err(ChemError::InvalidIsotope {
                atomic_number: 6,
                mass_number: 5
            })
        );
        for kind in [
            AtomKind::Generic(GenericAtom::Any),
            AtomKind::List(AtomList::new(vec![6], false).unwrap()),
        ] {
            assert!(
                Atom::with_kind(kind)
                    .unwrap()
                    .with_isotope(13)
                    .validate()
                    .is_err()
            );
        }
    }

    #[test]
    fn atoms_allow_optional_finite_positions_and_bounded_charge() {
        let atom = Atom::new(8).unwrap();
        assert!(atom.position.is_none());
        assert!(atom.validate().is_ok());
        for charge in [-15, 15] {
            assert!(atom.clone().with_charge(charge).validate().is_ok());
        }
        for charge in [-16, 16] {
            assert_eq!(
                atom.clone().with_charge(charge).validate(),
                Err(ChemError::InvalidCharge { charge })
            );
        }
        for point in [
            PointPt::new(f64::INFINITY, 0.0),
            PointPt::new(0.0, f64::NAN),
        ] {
            assert!(atom.clone().with_position(point).validate().is_err());
        }
        let query = AtomQuery {
            ring_bond_count: Some(QueryCount::AsDrawn),
            substitution_count: Some(QueryCount::AtLeast(2)),
            unsaturated: true,
            aromaticity: Some(AromaticityConstraint::Aliphatic),
        };
        let atom = atom
            .with_position(PointPt::ZERO)
            .with_atom_map(8)
            .with_radical(RadicalState::DiradicalTriplet)
            .with_query(query);
        assert_eq!(atom.position, Some(PointPt::ZERO));
        assert_eq!(atom.atom_map, Some(8));
        assert_eq!(atom.radical.electron_count(), 2);
        assert!(atom.is_query());
        assert!(atom.validate().is_ok());
        assert_eq!(
            serde_json::from_value::<Atom>(serde_json::to_value(&atom).unwrap()).unwrap(),
            atom
        );
    }

    #[test]
    fn fr_1_2_1_order_and_stereo_compatibility() {
        use BondOrder::*;
        for (order, twice_order) in [
            (Single, 2),
            (Double, 4),
            (Triple, 6),
            (Quadruple, 8),
            (Aromatic, 3),
            (Dative, 0),
            (Hydrogen, 0),
            (Ionic, 0),
            (ZeroOrder, 0),
        ] {
            let mut bond = Bond::new(0, 1, order);
            assert_eq!(order.order_x2(), twice_order);
            assert_eq!(order.as_f64(), f64::from(twice_order) / 2.0);
            assert_eq!(
                order.integral_order(),
                (twice_order > 0 && twice_order % 2 == 0).then_some(twice_order / 2)
            );
            assert_eq!(order.is_covalent(), twice_order > 0);
            assert_eq!(order.is_dative(), order == Dative);
            assert_eq!(
                order.is_non_covalent(),
                matches!(order, Hydrogen | Ionic | ZeroOrder)
            );
            for stereo in [
                BondStereo::None,
                BondStereo::Up,
                BondStereo::Down,
                BondStereo::Either,
                BondStereo::CrossedDouble,
                BondStereo::PerspectiveBold,
                BondStereo::PerspectiveHashed,
            ] {
                bond.stereo = stereo;
                let compatible = match stereo {
                    BondStereo::None => true,
                    BondStereo::CrossedDouble => order == Double,
                    _ => order == Single,
                };
                assert_eq!(bond.validate(2).is_ok(), compatible);
            }
            bond.stereo = BondStereo::None;
            bond.topology = BondTopology::Chain;
            assert_eq!(bond.validate(2).is_ok(), !order.is_non_covalent());
            bond.query = BondQuery::Any;
            assert_eq!(bond.validate(2).is_ok(), order.is_covalent());
            bond.stereo = BondStereo::Up;
            assert!(bond.validate(2).is_err());
        }
    }

    #[test]
    fn bonds_require_distinct_existing_endpoints() {
        let bond = Bond::new(2, 0, BondOrder::Dative);
        assert_eq!(bond.other(0), Some(2));
        assert_eq!(bond.other(1), None);
        assert!(bond.connects(2, 0) && bond.connects(0, 2));
        assert!(bond.validate(3).is_ok());
        assert_eq!(
            bond.validate(2),
            Err(ChemError::InvalidAtomIndex {
                index: 2,
                atom_count: 2
            })
        );
        assert_eq!(
            Bond::new(0, 0, BondOrder::Single).validate(1),
            Err(ChemError::SelfLoopBond { atom: 0 })
        );
    }

    #[test]
    fn multi_center_bonds_require_distinct_existing_atoms() {
        for kind in [
            MultiCenterKind::Coordination,
            MultiCenterKind::VariableAttachment,
        ] {
            let bond = MultiCenterBond::new(kind, 0, vec![1, 2]);
            assert_eq!(bond.hapticity(), 2);
            assert!(bond.contains_atom(0) && bond.contains_atom(2) && !bond.contains_atom(3));
            assert!(bond.validate(3).is_ok());
            for (anchor, targets) in [
                (0, vec![1]),
                (0, vec![0, 1]),
                (0, vec![1, 1]),
                (0, vec![1, 3]),
                (3, vec![1, 2]),
            ] {
                assert!(
                    MultiCenterBond::new(kind, anchor, targets)
                        .validate(3)
                        .is_err()
                );
            }
        }
    }

    #[test]
    fn stereo_groups_require_distinct_existing_members_and_positive_or_and_numbers() {
        for kind in [
            StereoGroupKind::Abs,
            StereoGroupKind::Or,
            StereoGroupKind::And,
        ] {
            assert_eq!(
                StereoGroup::new(kind, 0, vec![0]).validate(1).is_ok(),
                kind == StereoGroupKind::Abs
            );
            assert!(StereoGroup::new(kind, 1, vec![1, 0]).validate(2).is_ok());
            for atoms in [vec![], vec![0, 0], vec![2]] {
                assert!(StereoGroup::new(kind, 1, atoms).validate(2).is_err());
            }
        }
    }
}
