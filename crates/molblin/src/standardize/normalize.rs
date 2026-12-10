//! Ordered mapped graph rewrites (M2-04). Catalog from RDKit 2026.09.3.
use super::{invalid, set_hydrogens, total_h};
use crate::substructure::{AtomPrimitive, BondPrimitive, Expr, SubstructureMatch, TargetContext};
use crate::{BondOrder, ChemResult, Molecule, SmartsPattern, SubstructureOptions};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::OnceLock,
};

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct NormalizationRule {
    pub name: String,
    /// Atom-preserving reactant>>product SMARTS. Map each atom exactly once
    /// on both sides. Product charges, H counts and bond orders are assignments.
    pub smirks: String,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NormalizeOptions {
    /// Maximum successful rewrites. Zero returns the input graph.
    pub max_restarts: usize,
    pub include_default_rules: bool,
    /// Tried in declaration order following any enabled defaults.
    pub custom_rules: Vec<NormalizationRule>,
}
impl Default for NormalizeOptions {
    fn default() -> Self {
        Self {
            max_restarts: 200,
            include_default_rules: true,
            custom_rules: vec![],
        }
    }
}

#[derive(Default)]
struct AtomEdit {
    index: usize,
    charge: Option<i8>,
    h: Option<u8>,
    element: Option<u8>,
}

impl AtomEdit {
    fn read(&mut self, expr: &Expr<AtomPrimitive>) -> ChemResult<()> {
        use AtomPrimitive::*;
        match expr {
            Expr::And(terms) => {
                for t in terms {
                    self.read(t)?;
                }
            }
            Expr::Primitive(FormalCharge(q)) => self.charge = Some(*q),
            Expr::Primitive(TotalH(h)) => self.h = Some(*h),
            Expr::Primitive(AtomicNumber(z) | AromaticElement(z) | AliphaticElement(z)) => {
                self.element = Some(*z)
            }
            // RDKit product templates also carry non-editing connectivity annotations.
            Expr::Primitive(Any | TotalConnectivity(_) | Degree(_)) => (),
            _ => return Err(invalid("unsupported normalization product atom")),
        }
        Ok(())
    }
}

type Edge = (usize, usize);
fn edge(a: usize, b: usize) -> Edge {
    (a.min(b), a.max(b))
}

struct Transform {
    query: SmartsPattern,
    pyridine_oxide: bool,
    atoms: Vec<AtomEdit>,
    bonds: BTreeMap<Edge, Option<BondOrder>>,
    removed: Vec<Edge>,
}

impl Transform {
    fn compile(rule: &NormalizationRule) -> ChemResult<Self> {
        let bad_map = || invalid(format!("{} needs unique, matching atom maps", rule.name));
        let (lhs, rhs) = rule
            .smirks
            .split_once(">>")
            .ok_or_else(|| invalid("missing >> in normalization"))?;
        // The neutral pentavalent Kekulé form of a pyridine oxide is
        // aromatic only after the exocyclic bond has been normalized.
        let pyridine_oxide = rule.smirks == "[nH0+0:1]=[OH0+0:2]>>[n+:1][O-:2]";
        let query = SmartsPattern::parse(if pyridine_oxide {
            "[#7;R;H0;+0:1]=[OH0+0:2]"
        } else {
            lhs
        })?;
        let product = SmartsPattern::parse(rhs)?;
        let mut maps = BTreeMap::new();
        for (i, atom) in query.atoms().iter().enumerate() {
            if maps.insert(atom.atom_map.ok_or_else(bad_map)?, i).is_some() {
                return Err(bad_map());
            }
        }
        let mut atoms = Vec::new();
        for atom in product.atoms() {
            let index = maps
                .remove(&atom.atom_map.ok_or_else(bad_map)?)
                .ok_or_else(bad_map)?;
            let mut edit = AtomEdit {
                index,
                ..Default::default()
            };
            edit.read(&atom.expr)?;
            atoms.push(edit);
        }
        if !maps.is_empty() || atoms.is_empty() {
            return Err(bad_map());
        }
        let mut bonds = BTreeMap::new();
        for b in product.bonds() {
            use BondPrimitive as P;
            let order = match b.expr {
                Expr::Primitive(P::Single) => Some(BondOrder::Single),
                Expr::Primitive(P::Double) => Some(BondOrder::Double),
                Expr::Primitive(P::Triple) => Some(BondOrder::Triple),
                Expr::Primitive(P::Quadruple) => Some(BondOrder::Quadruple),
                Expr::Primitive(P::Aromatic) => Some(BondOrder::Aromatic),
                Expr::Primitive(P::SingleOrAromatic) => None,
                _ => return Err(invalid("unsupported normalization product bond")),
            };
            bonds.insert(edge(atoms[b.a].index, atoms[b.b].index), order);
        }
        let removed = query
            .bonds()
            .iter()
            .map(|b| edge(b.a, b.b))
            .filter(|e| !bonds.contains_key(e))
            .collect();
        Ok(Self {
            query,
            pyridine_oxide,
            atoms,
            bonds,
            removed,
        })
    }

    fn apply(
        &self,
        mol: &Molecule,
        m: &SubstructureMatch,
        valences: &[crate::AtomValence],
        ctx: &TargetContext,
    ) -> ChemResult<Option<Molecule>> {
        let mut builder = mol.to_builder();
        let mut sites = Vec::new();
        let mut changed = BTreeSet::new();
        for edit in &self.atoms {
            let i = m.atoms[edit.index];
            let atom = builder
                .atom_mut(i)
                .ok_or_else(|| invalid("missing matched atom"))?;
            if edit
                .element
                .is_some_and(|z| Some(z) != atom.atomic_number())
            {
                return Ok(None);
            }
            if let Some(q) = edit.charge
                && q != atom.formal_charge
            {
                atom.formal_charge = q;
                changed.insert(i);
            }
            if let Some(h) = edit.h
                && u16::from(h) != total_h(valences[i])
            {
                changed.insert(i);
            }
        }
        let mut fixed_orders = BTreeSet::new();
        for (&(a, b), order) in &self.bonds {
            let (a, b) = (m.atoms[a], m.atoms[b]);
            let existing = mol.bond_between(a, b);
            let order = order.unwrap_or_else(|| {
                if existing.is_some_and(|(id, _)| ctx.bond(id).is_some_and(|b| b.is_aromatic)) {
                    BondOrder::Aromatic
                } else {
                    BondOrder::Single
                }
            });
            if let Some((id, bond)) = existing {
                if order != BondOrder::Aromatic {
                    fixed_orders.insert(id);
                }
                if bond.order == order {
                    continue;
                }
                let b = builder
                    .bond_mut(id)
                    .ok_or_else(|| invalid("missing matched bond"))?;
                b.order = order;
                b.stereo = if order == BondOrder::Double {
                    crate::BondStereo::CrossedDouble
                } else {
                    crate::BondStereo::None
                };
            } else {
                let mut bond = crate::Bond::new(a, b, order);
                if order == BondOrder::Double {
                    bond.stereo = crate::BondStereo::CrossedDouble;
                }
                builder.add_bond(bond);
            }
            changed.extend([a, b]);
        }
        // A ':' product edge may shift the Kekulé assignment around the
        // rest of its ring. Reassign the connected aromatic system together.
        let mut pending: Vec<_> = self
            .bonds
            .iter()
            .filter(|(_, o)| **o == Some(BondOrder::Aromatic))
            .flat_map(|(&(a, b), _)| [m.atoms[a], m.atoms[b]])
            .collect();
        let mut seen = BTreeSet::new();
        while let Some(i) = pending.pop() {
            if !seen.insert(i) {
                continue;
            }
            for (id, b) in mol.incident_bonds(i) {
                if ctx.bond(id).is_some_and(|b| b.is_aromatic) {
                    let e = builder
                        .bond_mut(id)
                        .ok_or_else(|| invalid("missing aromatic bond"))?;
                    if !fixed_orders.contains(&id) {
                        e.order = BondOrder::Aromatic;
                        e.stereo = crate::BondStereo::None;
                    }
                    pending.extend(b.other(i));
                }
            }
        }
        for &(a, b) in &self.removed {
            let endpoints = edge(m.atoms[a], m.atoms[b]);
            builder.retain_bonds(|bond| edge(bond.from, bond.to) != endpoints);
            changed.extend([endpoints.0, endpoints.1]);
        }
        if changed.is_empty() {
            return Ok(None);
        }
        for edit in &self.atoms {
            let i = m.atoms[edit.index];
            if changed.contains(&i) {
                sites.push((
                    i,
                    edit.h
                        .map(u16::from)
                        .unwrap_or_else(|| total_h(valences[i])),
                ));
            }
        }
        let Ok(product) = builder
            .build()
            .and_then(|graph| set_hydrogens(graph, &sites, valences))
        else {
            return Ok(None);
        };
        let rings = product.rings();
        if product
            .bonds()
            .iter()
            .enumerate()
            .any(|(id, b)| b.order == BondOrder::Aromatic && !rings.is_bond_in_ring(id))
        {
            return Ok(None);
        }
        let aromatic = crate::aromaticity::perceive_aromaticity(&product, &rings);
        if aromatic.has_unkekulizable_aromatic()
            || self.pyridine_oxide && !aromatic.is_atom_aromatic(m.atoms[0])
        {
            return Ok(None);
        }
        let vals =
            crate::valence::compute_valences_with_orders(&product, &aromatic.kekulized_orders);
        // Other sites may still require a later rewrite (e.g. a second
        // pentavalent nitro group). H removal preserves heavy atom order.
        let original_heavy = mol
            .atoms()
            .iter()
            .enumerate()
            .filter(|(_, a)| a.atomic_number() != Some(1));
        let product_heavy = product
            .atoms()
            .iter()
            .zip(vals)
            .filter(|(a, _)| a.atomic_number() != Some(1));
        for ((index, _), (atom, v)) in original_heavy.zip(product_heavy) {
            if !changed.contains(&index) && valences[index].valence_overflow {
                continue;
            }
            // An authored H count can suppress inference but cannot authorize
            // a chemically impossible product.
            let mut natural = atom.clone();
            natural.explicit_valence = None;
            if v.valence_overflow
                || crate::valence::compute_atom_valence(
                    &natural,
                    v.covalent_bond_order_sum,
                    v.explicit_hydrogens,
                )
                .valence_overflow
            {
                return Ok(None);
            }
        }
        Ok((product != *mol).then_some(product))
    }
}

fn catalog() -> &'static (Vec<NormalizationRule>, Vec<Transform>) {
    static DATA: OnceLock<(Vec<NormalizationRule>, Vec<Transform>)> = OnceLock::new();
    DATA.get_or_init(|| {
        let rules: Vec<_> = serde_json::from_str(include_str!("../../data/normalizations.json"))
            .expect("valid normalization catalog");
        let compiled = rules
            .iter()
            .map(|r| Transform::compile(r).expect("valid embedded normalization"))
            .collect();
        (rules, compiled)
    })
}
/// Built-in transforms in RDKit catalog order.
pub fn builtin_normalizations() -> &'static [NormalizationRule] {
    &catalog().0
}
/// Apply the default functional-group normalizations until convergence.
pub fn normalize(molecule: &Molecule) -> ChemResult<Molecule> {
    normalize_with(molecule, &Default::default())
}
pub fn normalize_with(molecule: &Molecule, options: &NormalizeOptions) -> ChemResult<Molecule> {
    let mut mol = molecule.clone();
    if mol.is_empty() {
        return Ok(mol);
    }
    let custom = options
        .custom_rules
        .iter()
        .map(Transform::compile)
        .collect::<ChemResult<Vec<_>>>()?;
    let defaults = if options.include_default_rules {
        catalog().1.as_slice()
    } else {
        &[]
    };
    'restart: for _ in 0..options.max_restarts {
        let ctx = TargetContext::from_molecule(&mol);
        let valences = mol.valence();
        for rule in defaults.iter().chain(&custom) {
            let matches = rule.query.find_matches_in_context(
                &mol,
                &ctx,
                &SubstructureOptions {
                    uniquify: false,
                    ..Default::default()
                },
            );
            // Order competing valid embeddings by product SMILES, as in
            // RDKit. The matcher order breaks ties (including atom maps).
            let mut best = None;
            let competing = matches.len() > 1;
            for m in matches {
                if let Some(product) = rule.apply(&mol, &m, &valences, &ctx)? {
                    if !competing {
                        mol = product;
                        continue 'restart;
                    }
                    let key = product.to_canonical_smiles()?;
                    if best.as_ref().is_none_or(|(k, _)| key < *k) {
                        best = Some((key, product));
                    }
                }
            }
            if let Some((_, product)) = best {
                mol = product;
                continue 'restart;
            }
        }
        break;
    }
    Ok(mol)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn options(smirks: &str) -> NormalizeOptions {
        NormalizeOptions {
            include_default_rules: false,
            custom_rules: vec![NormalizationRule {
                name: "custom".into(),
                smirks: smirks.into(),
            }],
            ..Default::default()
        }
    }

    #[test]
    fn limits_and_idempotence() -> ChemResult<()> {
        assert_eq!(builtin_normalizations().len(), 22);
        let mol = Molecule::from_smiles("CS(=O)CCS(=O)C")?;
        for limit in 0..=3 {
            let result = mol.normalize_with(&NormalizeOptions {
                max_restarts: limit,
                ..Default::default()
            })?;
            assert_eq!(
                result
                    .atoms()
                    .iter()
                    .filter(|a| a.formal_charge == 1)
                    .count(),
                limit.min(2)
            );
        }
        let done = mol.normalize()?;
        assert_eq!(done.normalize()?, done);
        Ok(())
    }

    #[test]
    fn invalid_embeddings_roll_back_and_later_matches_apply() -> ChemResult<()> {
        // Quaternary N cannot be neutralized without removing a ligand.
        let mol = Molecule::from_smiles("C[N+](C)(C)C.[NH4+]")?;
        let result = mol.normalize_with(&options("[N+:1]>>[NH3+0:1]"))?;
        assert_eq!(result.atoms()[1].formal_charge, 1);
        assert_eq!(result.atoms()[5].formal_charge, 0);
        assert_eq!(total_h(result.valence()[5]), 3);
        assert_eq!(mol.atoms()[5].formal_charge, 1);
        Ok(())
    }

    #[test]
    fn preserves_metadata_and_rejects_malformed_rules() -> ChemResult<()> {
        let mol = Molecule::from_smiles("[13CH3:7]S(=O)C")?;
        let result = mol.normalize()?;
        assert_eq!(mol.atoms()[0], result.atoms()[0]);
        for (a, b) in mol.atoms().iter().zip(result.atoms()) {
            assert_eq!(a.position, b.position);
        }
        for smirks in ["[S:1]", "[S:1]>>[S:2]", "[S:1][C:1]>>[S:1]"] {
            assert!(mol.normalize_with(&options(smirks)).is_err());
        }
        assert_eq!(
            mol.normalize_with(&NormalizeOptions {
                include_default_rules: false,
                ..Default::default()
            })?,
            mol
        );
        assert!(crate::MolBuilder::new().build()?.normalize()?.is_empty());
        Ok(())
    }

    #[test]
    fn acyclic_aromatic_product_is_skipped() -> ChemResult<()> {
        let mol = Molecule::from_smiles("C=C")?;
        assert_eq!(
            mol.normalize_with(&options("[C:1]=[C:2]>>[*:1]:[*:2]"))?,
            mol
        );
        Ok(())
    }

    #[test]
    fn custom_product_can_move_a_bond() -> ChemResult<()> {
        let mol = Molecule::from_smiles("CCO")?;
        let result = mol.normalize_with(&options("[CH3:1][CH2:2][OH:3]>>[CH3:1][OH0:3][CH3:2]"))?;
        assert!(result.bond_between(0, 1).is_none());
        assert!(result.bond_between(0, 2).is_some());
        assert_eq!(
            result.to_canonical_smiles()?,
            Molecule::from_smiles("COC")?.to_canonical_smiles()?
        );
        Ok(())
    }
}
