//! Protonation and acid-priority rules from RDKit 2026.09.3 (M2-04).
use super::{invalid, set_hydrogens, total_h};
use crate::substructure::TargetContext;
use crate::{ChemResult, Molecule, SmartsPattern, SubstructureOptions};
use serde::{Deserialize, Serialize};
use std::{collections::BTreeSet, sync::OnceLock};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UnchargeOptions {
    pub canonical_ordering: bool,
}
impl Default for UnchargeOptions {
    fn default() -> Self {
        Self {
            canonical_ordering: true,
        }
    }
}

fn early_element(z: u8) -> bool {
    matches!(z,3..=5|11..=13|19..=22|30..=32|37..=41|48..=51|55..=61|72..=73|80..=83|87..=93|104..=118)
}

fn net_charge(m: &Molecule) -> i64 {
    m.atoms().iter().map(|a| i64::from(a.formal_charge)).sum()
}

// Symmetry ranks are component-local. Refine the RDKit atom invariants
// across all components before breaking equivalent-site ties by symmetry.
fn charge_order(mol: &Molecule, ctx: &TargetContext) -> Vec<(usize, usize)> {
    fn classes<T: Ord>(keys: Vec<T>) -> Vec<usize> {
        let mut indices: Vec<_> = (0..keys.len()).collect();
        indices.sort_unstable_by_key(|&i| &keys[i]);
        let mut ranks = vec![0; keys.len()];
        for w in indices.windows(2) {
            ranks[w[1]] = ranks[w[0]] + usize::from(keys[w[0]] != keys[w[1]]);
        }
        ranks
    }
    let mut ranks = classes(
        mol.atoms()
            .iter()
            .enumerate()
            .map(|(i, a)| {
                let h = ctx.atom(i).map_or(0, |a| a.total_h);
                (
                    a.atom_map.unwrap_or(0),
                    mol.incident_bonds(i).count(),
                    a.atomic_number(),
                    a.isotope,
                    h,
                    a.formal_charge as u8,
                )
            })
            .collect(),
    );
    loop {
        let next = classes(
            (0..mol.atom_count())
                .map(|i| {
                    let mut neighbors: Vec<_> = mol
                        .incident_bonds(i)
                        .filter_map(|(id, b)| {
                            let order = if ctx.bond(id)?.is_aromatic {
                                crate::BondOrder::Aromatic
                            } else {
                                b.order
                            };
                            Some((order as u8, ranks[b.other(i)?]))
                        })
                        .collect();
                    neighbors.sort_unstable_by(|a, b| b.cmp(a));
                    (ranks[i], neighbors)
                })
                .collect(),
        );
        if ranks == next {
            break;
        }
        ranks = next;
    }
    ranks
        .into_iter()
        .zip(mol.symmetry().atom_canonical_rank)
        .collect()
}

/// Neutralize eligible sites while balancing permanent cations.
pub fn uncharge(molecule: &Molecule) -> ChemResult<Molecule> {
    uncharge_with(molecule, &Default::default())
}
pub fn uncharge_with(mol: &Molecule, options: &UnchargeOptions) -> ChemResult<Molecule> {
    // H is the total proton count here because molblin can materialize
    // bracket hydrogens as vertices.
    static QUERIES: OnceLock<[SmartsPattern; 4]> = OnceLock::new();
    let patterns = QUERIES.get_or_init(|| [
        "[+,+2,+3,+4;!H0;!$(*~[-]),$(*(~[-])~[-])]",
        "[+,+2,+3,+4;H0;!$(*~[-])]",
        "[-!$(*~[+,+2,+3,+4])]",
        "[$([O,S;-][C,S;+0]=[O,S]),$([O,S;-][N,P;+](=[O,S])[O,S;-]),$([O-][Cl,Br,I;+,+2,+3][O-]),$([n-]1nnnc1),$([n-]1ncnn1)]",
    ].map(|s| SmartsPattern::parse(s).expect("valid uncharger SMARTS")));
    let ctx = TargetContext::from_molecule(mol);
    let [positive, fixed, mut negative, mut acids] = patterns.each_ref().map(|p| {
        let mut sites: Vec<_> = p
            .find_matches_in_context(mol, &ctx, &Default::default())
            .into_iter()
            .map(|m| m.atoms[0])
            .collect();
        sites.sort_unstable();
        sites
    });
    let permanent: i64 = fixed
        .iter()
        .map(|&i| i64::from(mol.atoms()[i].formal_charge))
        .sum();
    if options.canonical_ordering && permanent > 0 && (!negative.is_empty() || !acids.is_empty()) {
        let ranks = charge_order(mol, &ctx);
        negative.sort_by_key(|&i| (ranks[i], i));
        acids.sort_by_key(|&i| (ranks[i], i));
    }
    // Preserve opposite charges internal to groups such as nitrate.
    let mut reserved = vec![0; mol.atom_count()];
    negative.retain(|i| !acids.contains(i));
    for i in acids {
        if let Some(n) = mol.neighbors(i).find(|&n| mol.atoms()[n].formal_charge > 0)
            && reserved[n] < mol.atoms()[n].formal_charge
        {
            reserved[n] += 1;
            continue;
        }
        negative.push(i);
    }
    let mut surplus = negative.len() as i64 - permanent;
    let mut net = net_charge(mol);
    let valences = mol.valence();
    let mut builder = mol.to_builder();
    let mut changes = Vec::new();
    for i in negative {
        if surplus == 0 {
            break;
        }
        let h = total_h(valences[i]);
        let early = mol.atoms()[i].atomic_number().is_some_and(early_element);
        let Some(h) = (if early {
            h.checked_sub(1)
        } else {
            h.checked_add(1)
        }) else {
            continue;
        };
        builder
            .atom_mut(i)
            .ok_or_else(|| invalid("missing anion"))?
            .formal_charge += 1;
        changes.push((i, h));
        surplus -= 1;
        net += 1;
    }
    for i in positive {
        if net <= 0 {
            break;
        }
        let atom = builder
            .atom_mut(i)
            .ok_or_else(|| invalid("missing cation"))?;
        let hydride = atom
            .atomic_number()
            .is_some_and(|z| z == 6 || early_element(z));
        let mut h = total_h(valences[i]);
        while atom.formal_charge > 0 && net > 0 {
            let Some(next) = (if hydride {
                h.checked_add(1)
            } else {
                h.checked_sub(1)
            }) else {
                break;
            };
            h = next;
            atom.formal_charge -= 1;
            net -= 1;
        }
        changes.push((i, h));
    }
    if changes.is_empty() {
        return Ok(mol.clone());
    }
    set_hydrogens(builder.build()?, &changes, &valences)
}

/// The last atom in each SMARTS is the proton donor or acceptor.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct AcidBasePair {
    pub name: String,
    pub acid_smarts: String,
    pub base_smarts: String,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ReionizeOptions {
    pub include_default_pairs: bool,
    /// Appended in strongest-to-weakest order following any default pairs.
    pub custom_pairs: Vec<AcidBasePair>,
}
impl Default for ReionizeOptions {
    fn default() -> Self {
        Self {
            include_default_pairs: true,
            custom_pairs: vec![],
        }
    }
}
struct Pair {
    acid: SmartsPattern,
    base: SmartsPattern,
}
impl Pair {
    fn compile(p: &AcidBasePair) -> ChemResult<Self> {
        Ok(Self {
            acid: SmartsPattern::parse(&p.acid_smarts)?,
            base: SmartsPattern::parse(&p.base_smarts)?,
        })
    }
}
fn catalog() -> &'static (Vec<AcidBasePair>, Vec<Pair>) {
    static DATA: OnceLock<(Vec<AcidBasePair>, Vec<Pair>)> = OnceLock::new();
    DATA.get_or_init(|| {
        let pairs: Vec<_> = serde_json::from_str(include_str!("../../data/acid_base_pairs.json"))
            .expect("valid acid/base catalog");
        let patterns = pairs
            .iter()
            .map(|p| Pair::compile(p).expect("valid embedded acid/base pair"))
            .collect();
        (pairs, patterns)
    })
}
/// Built-in conjugate pairs in descending acid strength.
pub fn builtin_acid_base_pairs() -> &'static [AcidBasePair] {
    &catalog().0
}
/// Move protons to favor the ionization of stronger acids.
pub fn reionize(molecule: &Molecule) -> ChemResult<Molecule> {
    reionize_with(molecule, &Default::default())
}
pub fn reionize_with(molecule: &Molecule, options: &ReionizeOptions) -> ChemResult<Molecule> {
    let custom = options
        .custom_pairs
        .iter()
        .map(Pair::compile)
        .collect::<ChemResult<Vec<_>>>()?;
    let defaults = if options.include_default_pairs {
        catalog().1.as_slice()
    } else {
        &[]
    };
    let pairs: Vec<_> = defaults.iter().chain(&custom).collect();

    let valences = molecule.valence();
    let mut builder = molecule.to_builder();
    for (i, a) in molecule.atoms().iter().enumerate() {
        if a.formal_charge == 0
            && molecule.incident_bonds(i).count() == 0
            && total_h(valences[i]) == 0
        {
            let q = match a.atomic_number() {
                Some(3 | 11 | 19) => 1,
                Some(12 | 20) => 2,
                Some(17) => -1,
                _ => continue,
            };
            builder
                .atom_mut(i)
                .ok_or_else(|| invalid("missing isolated ion"))?
                .formal_charge = q;
        }
    }
    let mut mol = builder.build()?;
    let net = net_charge(&mol);
    let mut excess = if net == 0 {
        0
    } else {
        net - net_charge(molecule)
    };
    let mut moved = BTreeSet::new();
    // Never move a proton twice between the same two sites.
    let cap = mol
        .atom_count()
        .saturating_mul(mol.atom_count())
        .saturating_add(excess.max(0) as usize);
    for _ in 0..cap {
        let ctx = TargetContext::from_molecule(&mol);
        let site = |p: &SmartsPattern| {
            p.find_matches_in_context(
                &mol,
                &ctx,
                &SubstructureOptions {
                    max_matches: Some(1),
                    ..Default::default()
                },
            )
            .first()?
            .atoms
            .last()
            .copied()
        };
        let Some((rank, donor)) = pairs
            .iter()
            .enumerate()
            .find_map(|(r, p)| Some((r, site(&p.acid)?)))
        else {
            break;
        };
        let vals = mol.valence();
        let Some(donor_h) = total_h(vals[donor]).checked_sub(1) else {
            break;
        };
        let mut sites = vec![(donor, donor_h)];
        let mut builder = mol.to_builder();
        if excess > 0 {
            excess -= 1;
        } else {
            let Some(acceptor) = pairs[rank + 1..].iter().rev().find_map(|p| site(&p.base)) else {
                break;
            };
            if donor == acceptor || !moved.insert((donor.min(acceptor), donor.max(acceptor))) {
                break;
            }
            let atom = builder
                .atom_mut(acceptor)
                .ok_or_else(|| invalid("missing acceptor"))?;
            atom.formal_charge = atom
                .formal_charge
                .checked_add(1)
                .ok_or_else(|| invalid("acceptor charge overflow"))?;
            sites.push((acceptor, total_h(vals[acceptor]) + 1));
        }
        let atom = builder
            .atom_mut(donor)
            .ok_or_else(|| invalid("missing donor"))?;
        atom.formal_charge = atom
            .formal_charge
            .checked_sub(1)
            .ok_or_else(|| invalid("donor charge overflow"))?;
        mol = set_hydrogens(builder.build()?, &sites, &vals)?;
    }
    Ok(mol)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Atom, BondOrder, MolBuilder, PointPt};

    #[test]
    fn transfer_drawn_isotopic_hydrogen_without_losing_metadata() -> ChemResult<()> {
        let mol = Molecule::from_smiles("CC(=O)O.C[O-]")?;
        let mut b = mol.to_builder();
        let h = b.add_atom(
            Atom::new(1)?
                .with_isotope(2)
                .with_atom_map(17)
                .with_position(PointPt::new(2., 3.)),
        );
        b.add_bond_with_order(3, h, BondOrder::Single);
        let mol = b.build()?;
        let result = mol.reionize()?;
        assert_eq!(result.atom(h), mol.atom(h));
        assert!(result.bond_between(5, h).is_some());
        assert!(result.bond_between(3, h).is_none());
        assert_eq!(result.atoms()[3].formal_charge, -1);
        assert_eq!(result.reionize()?, result);
        Ok(())
    }

    #[test]
    fn remove_explicit_proton_and_reindex_bonds() -> ChemResult<()> {
        let mut b = MolBuilder::new();
        let h = b.add_element(1)?;
        let n = b.add_atom(Atom::new(7)?.with_charge(1));
        b.add_bond_with_order(n, h, BondOrder::Single);
        for _ in 0..3 {
            let c = b.add_element(6)?;
            b.add_bond_with_order(n, c, BondOrder::Single);
        }
        b.atom_mut(n).unwrap().explicit_valence = Some(4);
        let result = b.build()?.uncharge()?;
        assert_eq!((result.atom_count(), result.bond_count()), (4, 3));
        assert_eq!(result.atoms()[0].formal_charge, 0);
        assert_eq!(total_h(result.valence()[0]), 0);
        Ok(())
    }

    #[test]
    fn counterion_selection_uses_global_order() -> ChemResult<()> {
        let mol = Molecule::from_smiles("[Na+].[Br-].[Cl-]")?;
        let canonical = mol.uncharge()?;
        assert_eq!(canonical.atoms()[1].formal_charge, -1);
        assert_eq!(canonical.atoms()[2].formal_charge, 0);
        let input_order = mol.uncharge_with(&UnchargeOptions {
            canonical_ordering: false,
        })?;
        assert_eq!(input_order.atoms()[1].formal_charge, 0);
        assert_eq!(input_order.atoms()[2].formal_charge, -1);
        Ok(())
    }

    #[test]
    fn custom_pair_order_and_empty_catalog() -> ChemResult<()> {
        assert_eq!(builtin_acid_base_pairs().len(), 33);
        let pair = |acid: &str, base: &str| AcidBasePair {
            name: acid.into(),
            acid_smarts: acid.into(),
            base_smarts: base.into(),
        };
        let mol = Molecule::from_smiles("CO.CC(=O)[O-]")?;
        let mut opts = ReionizeOptions {
            include_default_pairs: false,
            custom_pairs: vec![],
        };
        assert_eq!(mol.reionize_with(&opts)?, mol);
        opts.custom_pairs = vec![
            pair("[CX4][OH]", "[CX4][O-]"),
            pair("C(=O)[OH]", "C(=O)[O-]"),
        ];
        let result = mol.reionize_with(&opts)?;
        assert_eq!(result.atoms()[1].formal_charge, -1);
        assert_eq!(result.atoms()[5].formal_charge, 0);
        opts.custom_pairs[0].acid_smarts = "[".into();
        assert!(mol.reionize_with(&opts).is_err());
        Ok(())
    }
}
