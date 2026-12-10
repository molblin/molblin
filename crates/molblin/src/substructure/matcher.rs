//! Deterministic, non-induced subgraph matching (FR-6.2.2.3).
use std::collections::{HashMap, HashSet};

use super::*;
use crate::{BondOrder, BondStereo, ChemError, ChemResult, Molecule, io::smiles::wedge_parity};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SubstructureOptions {
    pub uniquify: bool,
    pub use_chirality: bool,
    pub max_matches: Option<usize>,
}

impl Default for SubstructureOptions {
    fn default() -> Self {
        Self {
            uniquify: true,
            use_chirality: false,
            max_matches: None,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SubstructureMatch {
    /// Target atom index for each query atom index.
    pub atoms: Vec<usize>,
    /// Target bond index for each query bond index.
    pub bonds: Vec<usize>,
}

impl SmartsPattern {
    pub fn has_match(&self, mol: &Molecule) -> bool {
        self.has_match_with(mol, &Default::default())
    }

    pub fn has_match_with(&self, mol: &Molecule, options: &SubstructureOptions) -> bool {
        self.has_match_in_context(mol, &TargetContext::from_molecule(mol), options)
    }

    pub fn find_unique_matches(&self, mol: &Molecule) -> Vec<SubstructureMatch> {
        self.find_matches(mol, &Default::default())
    }

    /// Enumerate unique sites using a perception snapshot from this molecule.
    pub fn find_unique_matches_in_context(
        &self,
        mol: &Molecule,
        ctx: &TargetContext,
    ) -> Vec<SubstructureMatch> {
        self.find_matches_in_context(mol, ctx, &Default::default())
    }

    pub fn find_matches(
        &self,
        mol: &Molecule,
        options: &SubstructureOptions,
    ) -> Vec<SubstructureMatch> {
        self.find_matches_in_context(mol, &TargetContext::from_molecule(mol), options)
    }

    /// The perception snapshot must belong to this target molecule.
    pub fn has_match_in_context(
        &self,
        mol: &Molecule,
        ctx: &TargetContext,
        options: &SubstructureOptions,
    ) -> bool {
        !self
            .find_matches_in_context(
                mol,
                ctx,
                &SubstructureOptions {
                    max_matches: Some(1),
                    uniquify: false,
                    ..*options
                },
            )
            .is_empty()
    }

    /// The perception snapshot must belong to this target molecule.
    pub fn find_matches_in_context(
        &self,
        mol: &Molecule,
        ctx: &TargetContext,
        options: &SubstructureOptions,
    ) -> Vec<SubstructureMatch> {
        Target {
            mol,
            ctx,
            use_chirality: options.use_chirality,
            recursive: HashMap::new(),
            stereo: Default::default(),
        }
        .search(self, None, *options)
    }

    pub fn from_smiles(smiles: &str) -> ChemResult<Self> {
        if smiles.is_empty() {
            return Self::from_molecule(&crate::MolBuilder::new().build()?);
        }
        Self::compile_molecule(&Molecule::from_smiles(smiles)?, smiles.into())
    }

    pub fn from_molecule(mol: &Molecule) -> ChemResult<Self> {
        let source = if mol.is_empty() {
            String::new()
        } else {
            mol.to_smarts()?
        };
        Self::compile_molecule(mol, source)
    }

    fn compile_molecule(mol: &Molecule, text: String) -> ChemResult<Self> {
        let mut query = Self {
            source: QuerySource {
                text,
                radical_electrons: mol.atoms().iter().map(radical_electrons).collect(),
            },
            atoms: vec![],
            incident: vec![vec![]; mol.atom_count()],
            bonds: vec![],
            recursive_patterns: vec![],
            grouped: false,
        };
        if mol.is_empty() {
            return Ok(query);
        }
        // Let the SMARTS writer assign coupled slash directions and ring-closure
        // stereo. Temporary maps recover original indices after its DFS traversal.
        let invalid = || ChemError::FormatError {
            format: "SMARTS".into(),
            message: "Molecule cannot be represented as an indexed SMARTS graph".into(),
        };
        let mut builder = mol.to_builder();
        for i in 0..mol.atom_count() {
            let a = builder.atom_mut(i).ok_or_else(invalid)?;
            a.atom_map = Some(u32::try_from(i + 1).map_err(|_| invalid())?);
            a.explicit_valence = None;
        }
        let indexed = Self::parse(&builder.build()?.to_smarts()?)?;
        if indexed.bond_count() != mol.bond_count() {
            return Err(invalid());
        }
        let ids: Vec<_> = indexed
            .atoms
            .iter()
            .map(|a| {
                a.atom_map
                    .and_then(|m| m.checked_sub(1))
                    .map(|m| m as usize)
                    .ok_or_else(invalid)
            })
            .collect::<ChemResult<_>>()?;
        query.atoms = indexed.atoms.clone();
        query.bonds = indexed.bonds.clone();
        query.recursive_patterns = indexed.recursive_patterns;
        let aromatic = mol.aromaticity();
        for (i, mut atom) in indexed.atoms.into_iter().enumerate() {
            let id = ids[i];
            atom.atom_map = mol.atoms()[id].atom_map;
            for n in &mut atom.chiral_order {
                *n = ids[*n];
            }
            if aromatic.is_atom_aromatic(id) {
                atom.expr = Expr::and(vec![atom.expr, Expr::Primitive(AtomPrimitive::Aromatic)]);
            }
            // A dummy atom in a molecular query matches a dummy in the target.
            if matches!(
                mol.atoms()[id].kind,
                crate::AtomKind::Generic(crate::GenericAtom::Any)
            ) {
                atom.expr = Expr::and(vec![
                    atom.expr,
                    Expr::Primitive(AtomPrimitive::AtomicNumber(0)),
                ]);
            }
            query.atoms[id] = atom;
        }
        for mut bond in indexed.bonds {
            bond.a = ids[bond.a];
            bond.b = ids[bond.b];
            let (id, _) = mol.bond_between(bond.a, bond.b).ok_or_else(invalid)?;
            if aromatic.is_bond_aromatic(id) {
                bond.expr = Expr::Primitive(BondPrimitive::Aromatic);
            }
            query.bonds[id] = bond;
        }
        for (i, a) in query.atoms.iter().enumerate() {
            for &n in &a.chiral_order {
                query.incident[i].push(mol.bond_between(i, n).ok_or_else(invalid)?.0);
            }
        }
        Ok(query)
    }
}

fn radical_electrons(atom: &crate::Atom) -> u8 {
    let explicit = atom.radical.electron_count();
    // The SMILES reader represents larger bracket-H deficits by a valence
    // override, since the atom model only has mono- and diradical states.
    if explicit == 0
        && let Some(valence) = atom.explicit_valence
        && let Some(element) = atom
            .atomic_number()
            .and_then(|z| crate::element_by_z(z).ok())
        && !element.is_metal
        && let Some(normal) = element
            .permitted_valences(atom.formal_charge)
            .iter()
            .filter(|&&v| v >= valence)
            .min()
    {
        normal - valence
    } else {
        explicit
    }
}

fn contains<P>(expr: &Expr<P>, pred: fn(&P) -> bool) -> bool {
    match expr {
        Expr::Primitive(p) => pred(p),
        Expr::Not(e) => contains(e, pred),
        Expr::And(es) | Expr::Or(es) => es.iter().any(|e| contains(e, pred)),
    }
}

fn accepts_parity(query: ChiralQuery, clockwise: Option<bool>) -> bool {
    use ChiralQuery::*;
    match clockwise {
        Some(true) => matches!(query, Clockwise | ClockwiseOrUnspecified),
        Some(false) => matches!(query, CounterClockwise | CounterClockwiseOrUnspecified),
        None => matches!(
            query,
            ClockwiseOrUnspecified | CounterClockwiseOrUnspecified
        ),
    }
}

// Evaluate the whole bond expression for both slash orientations and for
// an unspecified axis. Directions in the mask point away from the endpoint.
#[derive(Clone, Copy)]
struct Directions {
    up: bool,
    down: bool,
    unspecified: bool,
}

impl Directions {
    fn for_bond(bond: &QueryBond, idx: usize, end: usize, ctx: &TargetContext) -> Self {
        use BondDirectionQuery::*;
        let accepts = |orientation| {
            super::eval::eval_bond_expr_with_direction(&bond.expr, idx, ctx, |d| {
                let up = matches!(d, Up | UpOrUnspecified) ^ (bond.a != end);
                match orientation {
                    Some(value) => value == up,
                    None => matches!(d, UpOrUnspecified | DownOrUnspecified),
                }
            })
        };
        Self {
            up: accepts(Some(true)),
            down: accepts(Some(false)),
            unspecified: accepts(None),
        }
    }
}

struct Target<'a> {
    mol: &'a Molecule,
    ctx: &'a TargetContext,
    use_chirality: bool,
    stereo: std::cell::OnceCell<crate::StereoInfo>,
    // A child pattern's address distinguishes local recursive IDs at any depth.
    recursive: HashMap<(*const SmartsPattern, usize), bool>,
}

impl Target<'_> {
    fn atom_matches(
        &mut self,
        query: &SmartsPattern,
        q: usize,
        t: usize,
        parity: Option<bool>,
    ) -> bool {
        let ctx = self.ctx;
        super::eval::eval_atom_expr_with_chirality(
            &query.atoms[q].expr,
            t,
            ctx,
            |id, t| {
                let child = &query.recursive_patterns[id];
                let key = (std::ptr::from_ref(child), t);
                if let Some(&hit) = self.recursive.get(&key) {
                    return hit;
                }
                let options = SubstructureOptions {
                    use_chirality: self.use_chirality,
                    uniquify: false,
                    max_matches: Some(1),
                };
                let hit = !self.search(child, Some(t), options).is_empty();
                self.recursive.insert(key, hit);
                hit
            },
            |c| accepts_parity(c, parity),
        )
    }

    fn search(
        &mut self,
        query: &SmartsPattern,
        anchor: Option<usize>,
        options: SubstructureOptions,
    ) -> Vec<SubstructureMatch> {
        let nq = query.atom_count();
        let nt = self.mol.atom_count();
        if nq == 0 || nq > nt || options.max_matches == Some(0) {
            return vec![];
        }
        let mut candidates = Vec::with_capacity(nq);
        let mut stereo_atoms = vec![];
        for (q, atom) in query.atoms.iter().enumerate() {
            let chiral = contains(&atom.expr, |p| matches!(p, AtomPrimitive::Chirality(_)));
            if chiral {
                stereo_atoms.push(q);
            }
            let range = match anchor {
                Some(t) if q == 0 => t..t + 1,
                _ => 0..nt,
            };
            let list: Vec<_> = range
                .filter(|&t| {
                    query
                        .source
                        .radical_electrons
                        .get(q)
                        .is_none_or(|&n| n == 0 || n == radical_electrons(&self.mol.atoms()[t]))
                        && query.neighbors(q).len() <= self.mol.incident_bond_indices(t).len()
                        && (self.atom_matches(query, q, t, None)
                            || chiral
                                && [true, false]
                                    .into_iter()
                                    .any(|c| self.atom_matches(query, q, t, Some(c))))
                })
                .collect();
            if list.is_empty() {
                return vec![];
            }
            candidates.push(list);
        }
        let mut state = Search {
            target: self,
            query,
            options,
            candidates,
            directional: query
                .bonds
                .iter()
                .map(|b| contains(&b.expr, |p| matches!(p, BondPrimitive::Direction(_))))
                .collect(),
            stereo_atoms,
            core_q: vec![FREE; nq],
            core_t: vec![FREE; nt],
            frontier_q: vec![0; nq],
            frontier_t: vec![0; nt],
            bonds: vec![FREE; query.bond_count()],
            seen: HashSet::new(),
            matches: vec![],
        };
        state.visit(0);
        state.matches
    }
}

const FREE: usize = usize::MAX;

struct Search<'a, 't> {
    target: &'a mut Target<'t>,
    query: &'a SmartsPattern,
    options: SubstructureOptions,
    candidates: Vec<Vec<usize>>,
    stereo_atoms: Vec<usize>,
    directional: Vec<bool>,
    core_q: Vec<usize>,
    core_t: Vec<usize>,
    // Number of mapped neighbors, updated and restored on each DFS edge.
    frontier_q: Vec<usize>,
    frontier_t: Vec<usize>,
    bonds: Vec<usize>,
    seen: HashSet<Vec<usize>>,
    matches: Vec<SubstructureMatch>,
}

impl Search<'_, '_> {
    fn visit(&mut self, depth: usize) -> bool {
        if depth == self.core_q.len() {
            if self.options.use_chirality && !self.stereo_matches() {
                return false;
            }
            if self.options.uniquify {
                let mut key = self.core_q.clone();
                key.sort_unstable();
                if !self.seen.insert(key) {
                    return false;
                }
            }
            self.matches.push(SubstructureMatch {
                atoms: self.core_q.clone(),
                bonds: self.bonds.clone(),
            });
            return self.options.max_matches == Some(self.matches.len());
        }
        let q = (0..self.core_q.len())
            .filter(|&q| self.core_q[q] == FREE)
            .min_by_key(|&q| (self.frontier_q[q] == 0, q))
            .expect("unmapped query atom");
        let mol = self.target.mol;
        let neighbors = self
            .query
            .neighbors(q)
            .iter()
            .map(|&n| self.core_q[n])
            .find(|&t| t != FREE)
            .map(|mapped| {
                let mut choices: Vec<_> = mol
                    .neighbors(mapped)
                    .filter(|t| self.candidates[q].binary_search(t).is_ok())
                    .collect();
                choices.sort_unstable();
                choices.dedup();
                choices
            });
        let count = neighbors
            .as_ref()
            .map_or(self.candidates[q].len(), Vec::len);
        for i in 0..count {
            let t = neighbors.as_ref().unwrap_or(&self.candidates[q])[i];
            if self.core_t[t] != FREE
                || self.frontier_t[t] < self.frontier_q[q]
                || !self.feasible(q, t)
            {
                continue;
            }
            self.core_q[q] = t;
            self.core_t[t] = q;
            for &n in self.query.neighbors(q) {
                self.frontier_q[n] += 1;
            }
            for n in mol.neighbors(t) {
                self.frontier_t[n] += 1;
            }
            if self.visit(depth + 1) {
                return true;
            }
            for &n in self.query.neighbors(q) {
                self.frontier_q[n] -= 1;
            }
            for n in mol.neighbors(t) {
                self.frontier_t[n] -= 1;
            }
            self.core_q[q] = FREE;
            self.core_t[t] = FREE;
        }
        false
    }

    fn feasible(&mut self, q: usize, t: usize) -> bool {
        let mol = self.target.mol;
        let ctx = self.target.ctx;
        if self.query.grouped
            && let Some(group) = self.query.atoms[q].component_group
        {
            let component = ctx.atom(t).map(|a| a.component_id);
            for (n, &mapped) in self.core_q.iter().enumerate() {
                if mapped != FREE
                    && let Some(other) = self.query.atoms[n].component_group
                    && (group == other) != (component == ctx.atom(mapped).map(|a| a.component_id))
                {
                    return false;
                }
            }
        }
        let mut terminal = 0;
        let mut free = 0;
        for (&n, &edge) in self
            .query
            .neighbors(q)
            .iter()
            .zip(self.query.incident_bonds(q))
        {
            let mapped = self.core_q[n];
            if mapped == FREE {
                free += 1;
                terminal += usize::from(self.frontier_q[n] > 0);
            } else {
                let Some((b, _)) = mol.bond_between(t, mapped) else {
                    return false;
                };
                let bond = &self.query.bonds[edge];
                if self.directional[edge] && self.options.use_chirality {
                    let mask = Directions::for_bond(bond, b, q, ctx);
                    if !(mask.up || mask.down || mask.unspecified) {
                        return false;
                    }
                } else if !eval_bond_expr(&bond.expr, b, ctx) {
                    return false;
                }
                self.bonds[edge] = b;
            }
        }
        let mut available = 0;
        let mut terminal_available = 0;
        for n in mol.neighbors(t).filter(|&n| self.core_t[n] == FREE) {
            available += 1;
            terminal_available += usize::from(self.frontier_t[n] > 0);
        }
        free <= available && terminal <= terminal_available
    }

    fn stereo_matches(&mut self) -> bool {
        for &q in &self.stereo_atoms {
            let a = &self.query.atoms[q];
            let t = self.core_q[q];
            let mut order: Vec<_> = a
                .chiral_order
                .iter()
                .map(|&n| Some(self.core_q[n]))
                .collect();
            if order.len() == 3 {
                let fourth = self
                    .target
                    .mol
                    .neighbors(t)
                    .find(|&n| !order.contains(&Some(n)));
                let h_first = a.fragment_start
                    && contains(&a.expr, |p| matches!(p, AtomPrimitive::TotalH(1)));
                order.insert(if h_first { 0 } else { 3 }, fourth);
            }
            let parity = order
                .try_into()
                .ok()
                .and_then(|order| wedge_parity(self.target.mol, t, order));
            if !self.target.atom_matches(self.query, q, t, parity) {
                return false;
            }
        }
        for (i, axis) in self.query.bonds.iter().enumerate() {
            let mol = self.target.mol;
            let target_axis = &mol.bonds()[self.bonds[i]];
            if target_axis.order != BondOrder::Double {
                continue;
            }
            let left = self.directional_arms(axis.a);
            let right = self.directional_arms(axis.b);
            for &(l, ld) in &left {
                for &(r, rd) in &right {
                    let same_side = self.relative_sides(i, axis, l, r);
                    let compatible = match same_side {
                        Some(true) => ld.up && rd.up || ld.down && rd.down,
                        Some(false) => ld.up && rd.down || ld.down && rd.up,
                        None => ld.unspecified || rd.unspecified,
                    };
                    if !compatible {
                        return false;
                    }
                }
            }
        }
        true
    }

    fn directional_arms(&self, end: usize) -> Vec<(usize, Directions)> {
        self.query
            .incident_bonds(end)
            .iter()
            .copied()
            .filter(|&id| self.directional[id])
            .map(|id| {
                (
                    id,
                    Directions::for_bond(
                        &self.query.bonds[id],
                        self.bonds[id],
                        end,
                        self.target.ctx,
                    ),
                )
            })
            .collect()
    }

    fn relative_sides(
        &self,
        id: usize,
        axis: &QueryBond,
        left: usize,
        right: usize,
    ) -> Option<bool> {
        let mol = self.target.mol;
        use crate::DoubleBondDescriptor::{E, SeqCis, SeqTrans, Z};
        if !matches!(
            self.target
                .stereo
                .get_or_init(|| mol.cip_stereo())
                .bond_descriptor(self.bonds[id]),
            Some(E | Z | SeqCis | SeqTrans)
        ) {
            return None;
        }
        if [id, left, right].iter().any(|&q| {
            matches!(
                mol.bonds()[self.bonds[q]].stereo,
                BondStereo::Either | BondStereo::CrossedDouble
            )
        }) {
            return None;
        }
        let a = mol.atoms()[self.core_q[axis.a]].position?;
        let b = mol.atoms()[self.core_q[axis.b]].position?;
        let arm_side = |arm: usize, end| {
            let edge = &self.query.bonds[arm];
            let n = if edge.a == end { edge.b } else { edge.a };
            let p = mol.atoms()[self.core_q[n]].position?;
            let cross = (b - a).cross(p - a);
            (cross.abs() > 1e-9).then_some(cross > 0.)
        };
        Some(arm_side(left, axis.a)? == arm_side(right, axis.b)?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn deterministic_uniquification_limits_and_empty_query() {
        let mol = Molecule::from_smiles("C1CC1").unwrap();
        let q = SmartsPattern::parse("CC").unwrap();
        let ctx = TargetContext::from_molecule(&mol);
        for unique in [false, true] {
            let mut options = SubstructureOptions {
                uniquify: unique,
                ..Default::default()
            };
            let all = mol.substruct_matches(&q, &options);
            assert_eq!(all.len(), if unique { 3 } else { 6 });
            for limit in 0..=all.len() + 1 {
                options.max_matches = Some(limit);
                assert_eq!(
                    q.find_matches_in_context(&mol, &ctx, &options),
                    all[..limit.min(all.len())]
                );
                assert!(mol.has_substruct_match_with(&q, &options));
            }
        }
        assert!(!mol.has_substruct_match(&SmartsPattern::from_smiles("").unwrap()));
    }

    #[test]
    fn molecular_query_retains_source_atom_and_bond_indices() {
        // The central carbon is visited after F but has the last input index.
        let mut builder = crate::MolBuilder::new();
        for z in [9, 17, 35, 6] {
            builder.add_element(z).unwrap();
        }
        for n in [2, 0, 1] {
            builder.add_bond_with_order(3, n, BondOrder::Single);
        }
        let q = SmartsPattern::from_molecule(&builder.build().unwrap()).unwrap();
        let mol = Molecule::from_smiles("BrC(F)Cl").unwrap();
        assert_eq!(
            mol.unique_substruct_matches(&q),
            [SubstructureMatch {
                atoms: vec![2, 3, 0, 1],
                bonds: vec![0, 1, 2]
            }]
        );
    }

    #[test]
    fn recursive_anchors_and_local_ids() {
        let mol = Molecule::from_smiles("CCO.CCN").unwrap();
        let query = SmartsPattern::parse("[C;$(*[$(O)]),$(*[$(N)])]").unwrap();
        assert_eq!(
            query
                .find_unique_matches(&mol)
                .into_iter()
                .map(|m| m.atoms)
                .collect::<Vec<_>>(),
            [vec![1], vec![4]]
        );
    }

    #[test]
    fn negation_and_disjunction_defer_chiral_predicates_until_mapping() {
        let mol = Molecule::from_smiles("F[C@](Cl)(Br)I").unwrap();
        let options = SubstructureOptions {
            use_chirality: true,
            ..Default::default()
        };
        for (atom, expected) in [
            ("C;!@@", true),
            ("C;!@", false),
            ("C;@@,D4", true),
            ("C;@@,D3", false),
        ] {
            let q = SmartsPattern::parse(&format!("F[{atom}](Cl)(Br)I")).unwrap();
            assert_eq!(q.has_match_with(&mol, &options), expected, "{atom}");
        }
    }
}
