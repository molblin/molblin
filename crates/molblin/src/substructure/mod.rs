//! Compiled SMARTS queries and molecule-local predicate evaluation (FR-6.2.2.3).

mod ast;
mod context;
mod eval;
mod matcher;
mod parser;

pub use ast::*;
pub use context::{TargetAtomInfo, TargetBondInfo, TargetContext};
pub use eval::{eval_atom_expr, eval_bond_expr};
pub use matcher::{SubstructureMatch, SubstructureOptions};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct QueryAtom {
    pub expr: Expr<AtomPrimitive>,
    pub atom_map: Option<u32>,
    pub component_group: Option<usize>,
    /// Explicit neighbors in lexical order, including ring labels at their opening position.
    pub chiral_order: Vec<usize>,
    /// A virtual hydrogen precedes the neighbors at the start of a fragment.
    pub fragment_start: bool,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct QueryBond {
    pub a: usize,
    pub b: usize,
    /// Directional predicates are relative to the traversal from a to b.
    pub expr: Expr<BondPrimitive>,
}

// Molecular queries can constrain radical electrons, which have no SMARTS primitive.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
struct QuerySource {
    text: String,
    radical_electrons: Vec<u8>,
}

impl From<&str> for QuerySource {
    fn from(text: &str) -> Self {
        Self {
            text: text.into(),
            ..Default::default()
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SmartsPattern {
    source: QuerySource,
    atoms: Vec<QueryAtom>,
    bonds: Vec<QueryBond>,
    incident: Vec<Vec<usize>>,
    recursive_patterns: Vec<Self>,
    grouped: bool,
}

impl SmartsPattern {
    pub fn parse(source: &str) -> crate::ChemResult<Self> {
        parser::compile(source, 0)
    }
    pub fn source(&self) -> &str {
        &self.source.text
    }
    pub fn atoms(&self) -> &[QueryAtom] {
        &self.atoms
    }
    pub fn bonds(&self) -> &[QueryBond] {
        &self.bonds
    }
    /// Neighbor and incident-bond slices correspond position for position.
    pub fn neighbors(&self, atom: usize) -> &[usize] {
        self.atoms
            .get(atom)
            .map_or(&[], |a| a.chiral_order.as_slice())
    }
    pub fn incident_bonds(&self, atom: usize) -> &[usize] {
        self.incident.get(atom).map_or(&[], Vec::as_slice)
    }
    pub fn recursive_patterns(&self) -> &[Self] {
        &self.recursive_patterns
    }
    pub fn has_component_grouping(&self) -> bool {
        self.grouped
    }
    pub fn atom_count(&self) -> usize {
        self.atoms.len()
    }
    pub fn bond_count(&self) -> usize {
        self.bonds.len()
    }
}
