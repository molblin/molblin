//! MolVS/RDKit v1 tautomer transforms and canonical scoring (M2-05).
//! Catalogs derived from RDKit's BSD-licensed tautomerTransforms.v1.in
//! and tautomerTransforms.in. The latter supplies the RDKit parent preset.
//! Its bounded R/z tests are expressed as equivalent recursive alternatives.
use super::{invalid, set_hydrogens, total_h};
use crate::substructure::{BondPrimitive, TargetContext, eval_atom_expr};
use crate::{AtomValence, BondOrder, BondStereo, ChemResult, Molecule, SmartsPattern};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::ops::ControlFlow;
use std::sync::OnceLock;

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TautomerTransform {
    pub name: String,
    pub smarts: String,
    /// Product orders in query bond order. Empty toggles single and double.
    pub bonds: String,
    /// Per-query-atom charge increments (+, -, 0).
    pub charges: String,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TautomerOptions {
    /// Maximum distinct forms, including the input (always retained).
    pub max_tautomers: usize,
    /// RDKit counts each matching rule once per dequeued form and stops
    /// before applying the rule that reaches this limit.
    pub max_transforms: usize,
    pub remove_sp3_stereo: bool,
    pub remove_bond_stereo: bool,
    pub include_default_transforms: bool,
    pub custom_transforms: Vec<TautomerTransform>,
}
impl Default for TautomerOptions {
    fn default() -> Self {
        Self {
            max_tautomers: 1000,
            max_transforms: 1000,
            remove_sp3_stereo: true,
            remove_bond_stereo: true,
            include_default_transforms: true,
            custom_transforms: vec![],
        }
    }
}

struct Transform {
    query: SmartsPattern,
    orders: Vec<BondOrder>,
    charges: Vec<i8>,
}
impl Transform {
    fn compile(rule: &TautomerTransform) -> ChemResult<Self> {
        let query = SmartsPattern::parse(&rule.smarts)?;
        let orders = rule
            .bonds
            .chars()
            .map(|c| match c {
                '-' => Ok(BondOrder::Single),
                '=' => Ok(BondOrder::Double),
                '#' => Ok(BondOrder::Triple),
                ':' => Ok(BondOrder::Aromatic),
                _ => Err(invalid("invalid tautomer product order")),
            })
            .collect::<ChemResult<Vec<_>>>()?;
        let charges = rule
            .charges
            .chars()
            .map(|c| match c {
                '+' => Ok(1),
                '-' => Ok(-1),
                '0' => Ok(0),
                _ => Err(invalid("invalid tautomer charge delta")),
            })
            .collect::<ChemResult<Vec<_>>>()?;
        if query.atom_count() < 2
            || (!orders.is_empty() && orders.len() != query.bond_count())
            || (!charges.is_empty() && charges.len() != query.atom_count())
        {
            return Err(invalid(format!("invalid tautomer transform {}", rule.name)));
        }
        Ok(Self {
            query,
            orders,
            charges,
        })
    }

    fn apply(
        &self,
        mol: &Molecule,
        atoms: &[usize],
        vals: &[AtomValence],
    ) -> ChemResult<Option<Molecule>> {
        let first = atoms[0];
        let last = atoms[atoms.len() - 1];
        if total_h(vals[first]) == 0 {
            return Ok(None);
        }
        let mut builder = mol.to_builder();
        for (a, delta) in atoms.iter().zip(&self.charges) {
            let atom = builder
                .atom_mut(*a)
                .ok_or_else(|| invalid("missing tautomer atom"))?;
            let Some(charge) = atom.formal_charge.checked_add(*delta) else {
                return Ok(None);
            };
            atom.formal_charge = charge;
        }
        for (i, b) in self.query.bonds().iter().enumerate() {
            let (id, old) = mol
                .bond_between(atoms[b.a], atoms[b.b])
                .ok_or_else(|| invalid("missing tautomer bond"))?;
            let bond = builder
                .bond_mut(id)
                .ok_or_else(|| invalid("missing tautomer bond"))?;
            bond.order = self.orders.get(i).copied().unwrap_or(match old.order {
                BondOrder::Single => BondOrder::Double,
                BondOrder::Double => BondOrder::Single,
                other => other,
            });
            if old.order != bond.order {
                bond.stereo = if bond.order == BondOrder::Double {
                    BondStereo::CrossedDouble
                } else {
                    BondStereo::None
                };
            }
        }
        let sites = [
            (first, total_h(vals[first]) - 1),
            (last, total_h(vals[last]) + 1),
        ];
        let Ok(product) = builder
            .build()
            .and_then(|graph| set_hydrogens(graph, &sites, vals))
        else {
            return Ok(None);
        };
        let values = product.valence();
        for (atom, v) in product.atoms().iter().zip(&values) {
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
        let aromatic = product.aromaticity();
        let invalid_aromatic =
            product.bonds().iter().enumerate().any(|(id, bond)| {
                bond.order == BondOrder::Aromatic && !aromatic.is_bond_aromatic(id)
            });
        Ok((!invalid_aromatic && !aromatic.has_unkekulizable_aromatic()).then_some(product))
    }
}

#[derive(Deserialize)]
struct Catalog {
    v1: Vec<TautomerTransform>,
    rdkit_parent: Vec<TautomerTransform>,
}

fn catalog() -> &'static Catalog {
    static DATA: OnceLock<Catalog> = OnceLock::new();
    DATA.get_or_init(|| {
        serde_json::from_str(include_str!("../../data/tautomers.json"))
            .expect("valid embedded tautomer catalog")
    })
}
pub fn builtin_tautomer_transforms() -> &'static [TautomerTransform] {
    &catalog().v1
}

pub(super) fn parent_transforms() -> &'static [TautomerTransform] {
    &catalog().rdkit_parent
}

fn builtin_compiled() -> &'static [Transform] {
    static DATA: OnceLock<Vec<Transform>> = OnceLock::new();
    DATA.get_or_init(|| {
        builtin_tautomer_transforms()
            .iter()
            .map(|r| Transform::compile(r).expect("valid embedded tautomer SMARTS"))
            .collect()
    })
}

// RDKit retains aromatic atom flags while matching *explicit Kekulé bond
// orders*. This also applies inside recursive SMARTS. Visit atoms in query
// order so the hydrogen donor/acceptor and product edits retain their indices.
struct KekuleTarget<'a> {
    mol: &'a Molecule,
    ctx: TargetContext,
}
impl KekuleTarget<'_> {
    fn visit<B>(
        &self,
        q: &SmartsPattern,
        mapped: &mut Vec<usize>,
        anchor: Option<usize>,
        found: &mut impl FnMut(&[usize]) -> ControlFlow<B>,
    ) -> ControlFlow<B> {
        let i = mapped.len();
        if i == q.atom_count() {
            return found(mapped);
        }
        let adjacent = q.neighbors(i).iter().find(|&&j| j < i);
        let candidates: Box<dyn Iterator<Item = usize> + '_> = if let Some(&j) = adjacent {
            let site = mapped[j];
            Box::new(
                self.mol
                    .incident_bonds(site)
                    .filter_map(move |(_, b)| b.other(site)),
            )
        } else if let Some(site) = anchor.filter(|_| i == 0) {
            Box::new(std::iter::once(site))
        } else {
            Box::new(0..self.mol.atom_count())
        };
        for site in candidates {
            if mapped.contains(&site)
                || !eval_atom_expr(&q.atoms()[i].expr, site, &self.ctx, |idx, root| {
                    self.has_rooted_match(&q.recursive_patterns()[idx], root)
                })
            {
                continue;
            }
            let fits = q.incident_bonds(i).iter().all(|&id| {
                let edge = &q.bonds()[id];
                let j = if edge.a == i { edge.b } else { edge.a };
                j >= i
                    || self
                        .mol
                        .bond_between(mapped[j], site)
                        .is_some_and(|(id, b)| {
                            edge.expr.evaluate(&mut |p| match p {
                                BondPrimitive::Single | BondPrimitive::Direction(_) => {
                                    b.order == BondOrder::Single
                                }
                                BondPrimitive::Double => b.order == BondOrder::Double,
                                BondPrimitive::Triple => b.order == BondOrder::Triple,
                                BondPrimitive::Quadruple => b.order == BondOrder::Quadruple,
                                BondPrimitive::SingleOrAromatic => {
                                    matches!(b.order, BondOrder::Single | BondOrder::Aromatic)
                                }
                                BondPrimitive::Aromatic => b.order == BondOrder::Aromatic,
                                BondPrimitive::Ring => self.ctx.bond(id).is_some_and(|v| v.in_ring),
                                BondPrimitive::Any => true,
                            })
                        })
            });
            if fits {
                mapped.push(site);
                let done = self.visit(q, mapped, anchor, found);
                mapped.pop();
                done?;
            }
        }
        ControlFlow::Continue(())
    }
    fn has_rooted_match(&self, q: &SmartsPattern, root: usize) -> bool {
        self.visit(q, &mut Vec::new(), Some(root), &mut |_| {
            ControlFlow::Break(())
        })
        .is_break()
    }
}

fn kekule(mol: &Molecule) -> ChemResult<Molecule> {
    let assignment = crate::aromaticity::kekulize_graph(mol);
    if !assignment.unkekulizable_bonds.is_empty() {
        return Err(invalid("cannot kekulize tautomer input"));
    }
    let mut builder = mol.to_builder();
    for (id, order) in assignment.kekulized_orders {
        builder
            .bond_mut(id)
            .ok_or_else(|| invalid("missing aromatic bond"))?
            .order = order;
    }
    builder.build()
}

pub fn enumerate_tautomers(molecule: &Molecule) -> ChemResult<Vec<Molecule>> {
    enumerate_tautomers_with(molecule, &Default::default())
}

pub fn enumerate_tautomers_with(
    molecule: &Molecule,
    options: &TautomerOptions,
) -> ChemResult<Vec<Molecule>> {
    if molecule.is_empty() {
        return Ok(vec![molecule.clone()]);
    }
    let custom = options
        .custom_transforms
        .iter()
        .map(Transform::compile)
        .collect::<ChemResult<Vec<_>>>()?;
    let defaults = if options.include_default_transforms {
        builtin_compiled()
    } else {
        &[]
    };
    let mut queue = VecDeque::from([molecule.clone()]);
    let mut seen = BTreeMap::from([(molecule.to_canonical_smiles()?, molecule.clone())]);
    let mut transforms = 0;
    let mut mobile_atoms = BTreeSet::new();
    let mut mobile_bonds = BTreeSet::new();
    'search: while let Some(current) = queue.pop_front() {
        if seen.len() >= options.max_tautomers || transforms >= options.max_transforms {
            break;
        }
        let mol = kekule(&current)?;
        let target = KekuleTarget {
            mol: &mol,
            ctx: TargetContext::from_molecule(&mol),
        };
        let vals = mol.valence();
        for rule in defaults.iter().chain(&custom) {
            // Stream embeddings so either budget can stop a large or highly
            // symmetric custom query before materializing all of its matches.
            let mut matched = false;
            let mut consider = |m: &[usize]| -> ChemResult<bool> {
                if !matched {
                    matched = true;
                    transforms += 1;
                    if transforms >= options.max_transforms {
                        return Ok(true);
                    }
                }
                if let Some(product) = rule.apply(&mol, m, &vals)? {
                    mobile_atoms.extend([m[0], m[m.len() - 1]]);
                    for e in rule.query.bonds() {
                        mobile_bonds.insert((m[e.a].min(m[e.b]), m[e.a].max(m[e.b])));
                    }
                    let key = product.to_canonical_smiles()?;
                    if let std::collections::btree_map::Entry::Vacant(entry) = seen.entry(key) {
                        queue.push_back(product.clone());
                        entry.insert(product);
                    }
                }
                Ok(seen.len() >= options.max_tautomers)
            };
            if let ControlFlow::Break(result) = target.visit(
                &rule.query,
                &mut Vec::new(),
                None,
                &mut |m| match consider(m) {
                    Ok(false) => ControlFlow::Continue(()),
                    Ok(true) => ControlFlow::Break(Ok(())),
                    Err(error) => ControlFlow::Break(Err(error)),
                },
            ) {
                result?;
                break 'search;
            }
        }
    }
    let mut result = BTreeMap::new();
    for mol in seen.into_values() {
        let mut builder = mol.to_builder();
        for (id, bond) in mol.bonds().iter().enumerate() {
            let edge = (bond.from.min(bond.to), bond.from.max(bond.to));
            let mark = if mobile_bonds.contains(&edge) && bond.order == BondOrder::Double {
                if options.remove_bond_stereo {
                    BondStereo::CrossedDouble
                } else {
                    molecule
                        .bond_between(bond.from, bond.to)
                        .filter(|(_, b)| b.order == bond.order)
                        .map_or(BondStereo::CrossedDouble, |(_, b)| b.stereo)
                }
            } else if bond.order == BondOrder::Single && mobile_atoms.contains(&bond.from) {
                if options.remove_sp3_stereo {
                    BondStereo::None
                } else {
                    molecule
                        .bond_between(bond.from, bond.to)
                        .filter(|(_, b)| b.from == bond.from && b.order == bond.order)
                        .map_or(bond.stereo, |(_, b)| b.stereo)
                }
            } else {
                continue;
            };
            builder
                .bond_mut(id)
                .ok_or_else(|| invalid("missing stereo bond"))?
                .stereo = mark;
        }
        let product = builder.build()?;
        result
            .entry(product.to_canonical_smiles()?)
            .or_insert(product);
    }
    Ok(result.into_values().collect())
}
const SCORE_TERMS: &[(&str, i32)] = &[
    ("[#6]1([#6]=[#6][#6]([#6]=[#6]1)=,:[N,S,O])=,:[N,S,O]", 25), // benzoquinone
    ("[#6]=[N][OH]", 4),                                          // oxim
    ("[#6]=,:[#8]", 2),                                           // C=O
    ("[#7]=,:[#8]", 2),                                           // N=O
    ("[#15]=,:[#8]", 2),                                          // P=O
    ("[C]=[!#1;!#6]", 1),                                         // C=hetero
    ("[C](=[!#1;!#6])[!#1;!#6]", 2),                              // C(=hetero)-hetero
    ("[c]=!@[N]", -1),                                            // aromatic C = exocyclic N
    ("[CX4H3]", 1),                                               // methyl
    ("[#7]C(=[NR0])[#7H0]", 1),                                   // guanidine terminal=N
    ("[#7;R][#6;R]([N])=[#7;R]", 2),                              // guanidine endocyclic=N
    ("[#6]=[N+]([O-])[OH]", -4),                                  // aci-nitro
];

pub fn score_tautomer(molecule: &Molecule) -> i32 {
    static TERMS: OnceLock<Vec<(SmartsPattern, i32)>> = OnceLock::new();
    let terms = TERMS.get_or_init(|| {
        SCORE_TERMS
            .iter()
            .map(|(s, w)| {
                (
                    SmartsPattern::parse(s).expect("valid RDKit tautomer scoring SMARTS"),
                    *w,
                )
            })
            .collect()
    });
    let ctx = TargetContext::from_molecule(molecule);
    let mut score = 0;
    for ring in molecule.rings().rings {
        if ring
            .bonds
            .iter()
            .all(|&id| ctx.bond(id).is_some_and(|b| b.is_aromatic))
        {
            score += if ring
                .atoms
                .iter()
                .all(|&i| molecule.atoms()[i].atomic_number() == Some(6))
            {
                250
            } else {
                100
            };
        }
    }
    for (q, w) in terms {
        score += w * q
            .find_matches_in_context(molecule, &ctx, &Default::default())
            .len() as i32;
    }
    for (i, a) in molecule.atoms().iter().enumerate() {
        if matches!(a.atomic_number(), Some(15 | 16 | 34 | 52)) {
            score -= i32::from(ctx.atom(i).map_or(0, |v| v.total_h));
        }
    }
    score
}
pub fn canonicalize_tautomer(molecule: &Molecule) -> ChemResult<Molecule> {
    canonicalize_tautomer_with(molecule, &Default::default())
}
pub fn canonicalize_tautomer_with(
    molecule: &Molecule,
    options: &TautomerOptions,
) -> ChemResult<Molecule> {
    let forms = enumerate_tautomers_with(molecule, options)?;
    let scored: Vec<_> = forms.into_iter().map(|m| (score_tautomer(&m), m)).collect();
    let best = scored.iter().map(|(score, _)| *score).max();
    let mut tied = scored
        .into_iter()
        .filter(|(score, _)| Some(*score) == best)
        .map(|(_, m)| m)
        .peekable();
    let first = tied
        .next()
        .ok_or_else(|| invalid("empty tautomer enumeration"))?;
    if tied.peek().is_none() {
        return Ok(first);
    }
    let mut chosen = first;
    let mut best_key = tie_smiles(&chosen)?;
    for form in tied {
        let key = tie_smiles(&form)?;
        if key < best_key {
            best_key = key;
            chosen = form;
        }
    }
    Ok(chosen)
}

// RDKit's canonical traversal partitions on degree before element. molblin's
// usual canonical writer partitions on element first. Use the degree-first
// traversal for score ties only, preserving the public writer convention.
fn tie_smiles(mol: &Molecule) -> ChemResult<String> {
    fn classes<T: Ord>(keys: Vec<T>) -> Vec<usize> {
        let mut indices: Vec<_> = (0..keys.len()).collect();
        indices.sort_unstable_by_key(|&i| &keys[i]);
        let mut ranks = vec![0; keys.len()];
        for pair in indices.windows(2) {
            ranks[pair[1]] = ranks[pair[0]] + usize::from(keys[pair[0]] != keys[pair[1]]);
        }
        ranks
    }
    let vals = mol.valence();
    let mut ranks = classes(
        mol.atoms()
            .iter()
            .enumerate()
            .map(|(i, a)| {
                (
                    a.atom_map,
                    mol.incident_bond_indices(i).len(),
                    a.atomic_number(),
                    a.isotope,
                    total_h(vals[i]),
                    a.formal_charge as u8,
                )
            })
            .collect(),
    );
    let arom = mol.aromaticity();
    loop {
        let next = classes(
            (0..mol.atom_count())
                .map(|i| {
                    let mut neighbors: Vec<_> = mol
                        .incident_bonds(i)
                        .filter_map(|(id, b)| {
                            Some((
                                if arom.is_bond_aromatic(id) {
                                    12
                                } else {
                                    b.order.order_x2() / 2
                                },
                                ranks[b.other(i)?],
                            ))
                        })
                        .collect();
                    neighbors.sort_unstable_by(|a, b| b.cmp(a));
                    (ranks[i], neighbors)
                })
                .collect(),
        );
        if next == ranks {
            break;
        }
        ranks = next;
    }
    let canonical = mol.symmetry().atom_canonical_rank;
    let mut order: Vec<_> = (0..mol.atom_count()).collect();
    order.sort_by_key(|&i| (ranks[i], canonical[i]));
    let reordered = super::extract_atoms_subset(mol, &order)?;
    let smiles = reordered.to_smiles(&crate::SmilesExportOptions {
        canonical: false,
        ..Default::default()
    })?;
    let mut parts: Vec<_> = smiles.split('.').collect();
    parts.sort_unstable();
    Ok(parts.join("."))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn v1_chemical_families_and_canonical_selection() -> ChemResult<()> {
        for (source, count, expected) in [
            ("CC(O)=C", 2, "CC(C)=O"),
            ("Oc1ccccn1", 2, "O=c1cccc[nH]1"),
            ("CC(=N)O", 3, "CC(N)=O"),
            ("Cc1ncc[nH]1", 4, "Cc1ncc[nH]1"),
            ("Cc1cc[nH]n1", 5, "Cc1cc[nH]n1"),
            ("Cc1nnc[nH]1", 5, "Cc1nc[nH]n1"),
            ("O=c1cc[nH]c(=O)[nH]1", 6, "O=c1cc[nH]c(=O)[nH]1"),
            ("Nc1nccc(=O)[nH]1", 6, "Nc1nc(=O)cc[nH]1"),
            ("Nc1nc(=O)c2[nH]cnc2[nH]1", 15, "Nc1nc(=O)c2[nH]cnc2[nH]1"),
            ("CC(=O)CC(=O)C", 5, "CC(=O)CC(C)=O"),
            ("CC=[N+]([O-])O", 2, "CC[N+](=O)[O-]"),
            ("CC=NO", 3, "CC=NO"),
            ("CC(=S)N", 3, "CC(N)=S"),
            ("CC=O.[Cl-]", 2, "CC=O.[Cl-]"),
        ] {
            let m = Molecule::from_smiles(source)?;
            let forms = m.enumerate_tautomers()?;
            assert_eq!(forms.len(), count, "{source}");
            let keys = forms
                .iter()
                .map(Molecule::to_canonical_smiles)
                .collect::<ChemResult<Vec<_>>>()?;
            assert!(keys.windows(2).all(|p| p[0] < p[1]));
            assert_eq!(
                m.canonicalize_tautomer()?.to_canonical_smiles()?,
                Molecule::from_smiles(expected)?.to_canonical_smiles()?,
                "{source}"
            );
        }
        Ok(())
    }

    #[test]
    fn budgets_custom_catalog_and_empty_input() -> ChemResult<()> {
        let empty = crate::MolBuilder::new().build()?;
        assert_eq!(empty.enumerate_tautomers()?, std::slice::from_ref(&empty));
        assert_eq!(empty.canonicalize_tautomer()?, empty);
        let m = Molecule::from_smiles("CC(=O)CC(=O)C")?;
        for limit in [0, 1, 2, 3] {
            let opts = TautomerOptions {
                max_tautomers: limit,
                ..Default::default()
            };
            assert_eq!(m.enumerate_tautomers_with(&opts)?.len(), limit.max(1));
        }
        let mut opts = TautomerOptions {
            max_transforms: 1,
            ..Default::default()
        };
        assert_eq!(m.enumerate_tautomers_with(&opts)?, std::slice::from_ref(&m));
        opts.max_transforms = 1000;
        opts.include_default_transforms = false;
        assert_eq!(m.enumerate_tautomers_with(&opts)?, std::slice::from_ref(&m));
        opts.custom_transforms
            .push(builtin_tautomer_transforms()[0].clone());
        assert!(m.enumerate_tautomers_with(&opts)?.len() > 1);
        opts.custom_transforms[0].charges = "+".into();
        assert!(m.enumerate_tautomers_with(&opts).is_err());
        Ok(())
    }

    #[test]
    fn mobile_stereo_flags_and_mapped_isotope() -> ChemResult<()> {
        for (s, mark) in [("C[C@H](F)C=O", "@"), ("C/C=C(/O)C", "/")] {
            let m = Molecule::from_smiles(s)?;
            let key = m.to_canonical_smiles()?;
            assert!(key.contains(mark));
            let opts = TautomerOptions {
                remove_sp3_stereo: false,
                remove_bond_stereo: false,
                ..Default::default()
            };
            let forms = m.enumerate_tautomers_with(&opts)?;
            assert!(
                forms
                    .iter()
                    .any(|f| f.to_canonical_smiles().ok().as_ref() == Some(&key))
            );
            for form in m.enumerate_tautomers()? {
                assert!(!form.to_canonical_smiles()?.contains(mark));
            }
        }
        let m = Molecule::from_smiles("[2H:9]OC=C")?;
        let forms = m.enumerate_tautomers()?;
        // O-bound D, C-bound D in the aldehyde, and C-bound D in the enol.
        assert_eq!(forms.len(), 3);
        for f in &forms {
            assert!(
                f.atoms()
                    .iter()
                    .any(|a| a.isotope == Some(2) && a.atom_map == Some(9))
            );
        }
        let remote = Molecule::from_smiles("C[C@H](F)CCC(C)=O")?;
        for f in remote.enumerate_tautomers()? {
            assert!(f.to_canonical_smiles()?.contains('@'));
        }
        Ok(())
    }
}
