//! Constitutional and topological molecular descriptors (FR-3.4.2.1).
use crate::{
    AromaticityInfo, AtomValence, BondOrder, Molecule, RingInfo, SmartsPattern, StereoInfo,
    TetrahedralDescriptor, substructure::TargetContext,
};
use serde::{Deserialize, Serialize};
use std::{collections::BTreeSet, sync::OnceLock};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
pub enum RotatableBondMode {
    /// Exclude amides, esters and other restricted or terminal bonds.
    #[default]
    Strict,
    /// Count acyclic single bonds between nonterminal atoms without triple bonds.
    NonStrict,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct ConstitutionalDescriptors {
    pub num_hbd: usize,
    pub num_hba: usize,
    pub num_lipinski_hbd: usize,
    pub num_lipinski_hba: usize,

    pub num_rotatable_bonds: usize,
    pub num_rotatable_bonds_non_strict: usize,
    pub num_amide_bonds: usize,

    pub fraction_csp3: f64,
    pub num_atoms: usize,
    pub num_heavy_atoms: usize,
    pub num_heteroatoms: usize,
    pub formal_charge: i32,
    pub num_radical_electrons: usize,
    /// Outer-shell electron sum, floored at zero for overcharged graphs.
    pub num_valence_electrons: usize,

    pub num_rings: usize,
    pub num_aromatic_rings: usize,
    pub num_aliphatic_rings: usize,
    pub num_saturated_rings: usize,
    pub num_heterocycles: usize,
    pub num_aromatic_heterocycles: usize,
    pub num_aromatic_carbocycles: usize,
    pub num_aliphatic_heterocycles: usize,
    pub num_aliphatic_carbocycles: usize,
    pub num_saturated_heterocycles: usize,
    pub num_saturated_carbocycles: usize,
    pub num_spiro_atoms: usize,
    pub num_bridgehead_atoms: usize,

    pub num_atom_stereocenters: usize,
    pub num_unspecified_atom_stereocenters: usize,
}

// RDKit Lipinski.cpp patterns. The restricted end of the strict query is
// asymmetric: either orientation may match, but each bond counts only once.
macro_rules! descriptor_query {
    ($name:ident, $source:expr) => {
        fn $name() -> &'static SmartsPattern {
            static QUERY: OnceLock<SmartsPattern> = OnceLock::new();
            QUERY.get_or_init(|| {
                SmartsPattern::parse($source).expect("valid built-in descriptor SMARTS")
            })
        }
    };
}
descriptor_query!(donor, "[N&!H0&v3,N&!H0&+1&v4,O&H1&+0,S&H1&+0,n&H1&+0]");
descriptor_query!(
    acceptor,
    "[$([O,S;H1;v2]-[!$(*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-]),$([N;v3;!$(N-*=!@[O,N,P,S])]),$([nH0X2,o,s;+0])]"
);
descriptor_query!(amide, "C(=[O;!R])N");
descriptor_query!(non_strict, "[!$(*#*)&!D1]-,:;!@[!$(*#*)&!D1]");
macro_rules! rotor_end {
    () => {"!$(*#*)&!D1&!$(C(F)(F)F)&!$(C(Cl)(Cl)Cl)&!$(C(Br)(Br)Br)&!$(C([CH3])([CH3])[CH3])&!$([CH3])"};
}
descriptor_query!(
    strict,
    concat!(
        "[",
        rotor_end!(),
        "&!$([CD3](=[N,O,S])-!@[#7,O,S!D1])&!$([#7,O,S!D1]-!@[CD3]=[N,O,S])",
        "&!$([CD3](=[N+])-!@[#7!D1])&!$([#7!D1]-!@[CD3]=[N+])]-,:;!@[",
        rotor_end!(),
        "]"
    )
);

fn matches(query: &SmartsPattern, m: &Molecule, ctx: &TargetContext) -> usize {
    query
        .find_matches_in_context(m, ctx, &Default::default())
        .len()
}

pub fn num_hbd(m: &Molecule) -> usize {
    donor().find_unique_matches(m).len()
}
pub fn num_hba(m: &Molecule) -> usize {
    acceptor().find_unique_matches(m).len()
}
pub fn num_amide_bonds(m: &Molecule) -> usize {
    amide().find_unique_matches(m).len()
}
pub fn num_rotatable_bonds_with(m: &Molecule, mode: RotatableBondMode) -> usize {
    let q = match mode {
        RotatableBondMode::Strict => strict(),
        RotatableBondMode::NonStrict => non_strict(),
    };
    q.find_unique_matches(m).len()
}
pub fn num_rotatable_bonds(m: &Molecule) -> usize {
    num_rotatable_bonds_with(m, RotatableBondMode::Strict)
}

pub fn num_heavy_atoms(m: &Molecule) -> usize {
    m.atoms()
        .iter()
        .filter(|a| a.atomic_number().is_some_and(|z| z > 1))
        .count()
}
pub fn num_heteroatoms(m: &Molecule) -> usize {
    m.atoms()
        .iter()
        .filter(|a| !matches!(a.atomic_number(), Some(1 | 6)))
        .count()
}
pub fn formal_charge(m: &Molecule) -> i32 {
    m.atoms().iter().map(|a| i32::from(a.formal_charge)).sum()
}
pub fn num_lipinski_hba(m: &Molecule) -> usize {
    m.atoms()
        .iter()
        .filter(|a| matches!(a.atomic_number(), Some(7 | 8)))
        .count()
}

fn outer_electrons(z: u8) -> u8 {
    // RDKit's outer-shell convention for closed d shells and the f block.
    match z {
        30 | 48 | 80 | 104..=118 => 2,
        58 | 90 => 4,
        59..=71 => z - 56,
        91..=103 => z - 88,
        _ => crate::element_by_z(z).map_or(0, |e| e.valence_electrons),
    }
}

// Bracket atoms can encode a hydrogen deficit larger than the authored
// mono-/diradical states. For isolated ions RDKit uses octet/duet filling,
// or just the parity of the outer shell if there is no preferred valence.
fn radical_count(a: &crate::Atom, v: &AtomValence, degree: usize, z: u8, outer: u8) -> usize {
    if z == 0 {
        return 0;
    }
    if v.radical_electrons != 0 {
        return usize::from(v.radical_electrons);
    }
    // Bracket-only metals may have a hydrogen deficit even when the graph
    // has no explicit valence override (for example C[Al]C).
    if degree != 0
        && a.explicit_valence.is_none()
        && !crate::element_by_z(z).is_ok_and(|e| e.is_metal)
    {
        return 0;
    }
    let charge = i32::from(a.formal_charge);
    let occupied = i32::from(outer) - charge;
    if matches!(z, 21..=30 | 39..=48 | 57..=81 | 89..=118) {
        return if degree == 0 {
            (occupied.max(0) % 2) as usize
        } else {
            0
        };
    }
    let valence = i32::from(v.covalent_bond_order_sum) + i32::from(v.implicit_hydrogens);
    let shell = if z <= 2 { 2 } else { 8 };
    let mut missing = shell - occupied - valence;
    if missing < 0 {
        let allowed: &[i32] = match z {
            15 | 33 | 51 | 83 => &[3, 5],
            16 | 34 | 52 | 84 => &[2, 4, 6],
            50 | 82 => &[2, 4],
            53 | 85 => &[1, 3, 5],
            54 => &[0, 2, 4, 6],
            _ => &[],
        };
        missing = allowed
            .iter()
            .map(|v| v - valence + charge)
            .find(|&d| d >= 0)
            .unwrap_or(0);
    }
    let available = occupied - valence;
    if available >= 0 {
        missing = missing.min(available);
    }
    missing as usize
}

fn atom_counts(m: &Molecule, valences: &[AtomValence], d: &mut ConstitutionalDescriptors) {
    let mut carbons = 0_usize;
    let mut tetrahedral_carbons = 0_usize;
    let mut electrons = 0_i64;
    d.num_atoms = m.atom_count();
    for (i, (a, v)) in m.atoms().iter().zip(valences).enumerate() {
        let h = usize::from(v.implicit_hydrogens);
        let z = a.atomic_number().unwrap_or(0);
        if z == 6 {
            carbons += 1;
            // CalcFractionCSP3 uses total degree four, including hydrogens.
            tetrahedral_carbons += usize::from(
                m.incident_bonds(i)
                    .filter(|(_, b)| b.order.is_covalent())
                    .count()
                    + h
                    == 4,
            );
        }
        if matches!(z, 7 | 8) {
            d.num_lipinski_hbd += h + usize::from(v.explicit_hydrogens);
        }
        d.num_atoms += h;
        let outer = outer_electrons(z);
        d.num_radical_electrons += radical_count(a, v, m.incident_bond_indices(i).len(), z, outer);
        electrons +=
            i64::from(outer) + i64::from(v.implicit_hydrogens) - i64::from(a.formal_charge);
    }
    d.num_valence_electrons = electrons.max(0) as usize;
    if carbons > 0 {
        d.fraction_csp3 = tetrahedral_carbons as f64 / carbons as f64;
    }
}

fn ring_counts(
    m: &Molecule,
    rings: &RingInfo,
    aromatic: &AromaticityInfo,
    d: &mut ConstitutionalDescriptors,
) {
    for ring in &rings.rings {
        let hetero = ring
            .atoms
            .iter()
            .any(|&i| m.atoms()[i].atomic_number() != Some(6));
        let is_aromatic = ring.bonds.iter().all(|&i| aromatic.is_bond_aromatic(i));
        let saturated = ring
            .bonds
            .iter()
            .all(|&i| !aromatic.is_bond_aromatic(i) && m.bonds()[i].order == BondOrder::Single);
        d.num_rings += 1;
        d.num_heterocycles += usize::from(hetero);
        if is_aromatic {
            d.num_aromatic_rings += 1;
            d.num_aromatic_heterocycles += usize::from(hetero);
            d.num_aromatic_carbocycles += usize::from(!hetero);
        } else {
            d.num_aliphatic_rings += 1;
            d.num_aliphatic_heterocycles += usize::from(hetero);
            d.num_aliphatic_carbocycles += usize::from(!hetero);
        }
        if saturated {
            d.num_saturated_rings += 1;
            d.num_saturated_heterocycles += usize::from(hetero);
            d.num_saturated_carbocycles += usize::from(!hetero);
        }
    }
}

fn junction_counts(m: &Molecule, rings: &RingInfo) -> (usize, usize) {
    let mut spiro = BTreeSet::new();
    let mut bridgeheads = BTreeSet::new();
    for (i, a) in rings.rings.iter().enumerate() {
        for b in &rings.rings[..i] {
            let mut common_atoms = a.atoms.iter().filter(|id| b.atoms.contains(id));
            if let Some(&only) = common_atoms.next()
                && common_atoms.next().is_none()
            {
                spiro.insert(only);
                continue;
            }
            let shared: Vec<_> = a.bonds.iter().filter(|id| b.bonds.contains(id)).collect();
            if shared.len() > 1 {
                let mut endpoints = BTreeSet::new();
                for &id in shared {
                    for atom in [m.bonds()[id].from, m.bonds()[id].to] {
                        if !endpoints.insert(atom) {
                            endpoints.remove(&atom);
                        }
                    }
                }
                bridgeheads.extend(endpoints);
            }
        }
    }
    (spiro.len(), bridgeheads.len())
}

fn stereo_counts(
    m: &Molecule,
    rings: &RingInfo,
    aromatic: &AromaticityInfo,
    valences: &[AtomValence],
) -> (usize, usize) {
    let stereo = crate::stereo::perceive_stereo(m, rings, aromatic, valences);
    let mut total = stereo.tetrahedral.len();
    let mut unspecified = count_unassigned(&stereo);
    let symmetry = std::cell::OnceCell::new();
    for (i, (a, v)) in m.atoms().iter().zip(valences).enumerate() {
        if stereo.tetrahedral.contains_key(&i) {
            continue;
        }
        let degree = m.incident_bond_indices(i).len();
        let coordination = degree + usize::from(v.implicit_hydrogens);
        // RDKit considers phosphines/arsines with fewer than three drawn
        // neighbors, and tetrahedral elements beyond the CIP module's set.
        let eligible = match a.atomic_number() {
            Some(15 | 33) if degree < 3 => matches!(coordination, 3 | 4),
            Some(34) if degree == 3 && coordination == 3 => {
                v.covalent_bond_order_sum == 4
                    || (v.covalent_bond_order_sum == 3 && a.formal_charge == 1)
            }
            Some(6 | 7 | 14 | 15 | 16 | 33) => false,
            _ => degree >= 3 && coordination == 4,
        };
        if !eligible {
            continue;
        }
        let classes = symmetry.get_or_init(|| {
            crate::symmetry::compute_symmetry(m, &m.components(), rings, aromatic, valences)
        });
        let unique: BTreeSet<_> = m
            .neighbors(i)
            .map(|n| classes.atom_symmetry_class[n])
            .collect();
        if unique.len() == degree {
            total += 1;
            let marked = m.incident_bonds(i).any(|(_, b)| {
                b.from == i && matches!(b.stereo, crate::BondStereo::Up | crate::BondStereo::Down)
            });
            unspecified += usize::from(!marked);
        }
    }
    (total, unspecified)
}

fn count_unassigned(stereo: &StereoInfo) -> usize {
    stereo
        .tetrahedral
        .values()
        .filter(|s| {
            matches!(
                s.descriptor,
                TetrahedralDescriptor::Unspecified
                    | TetrahedralDescriptor::Either
                    | TetrahedralDescriptor::Ambiguous
            )
        })
        .count()
}
pub fn num_rings(m: &Molecule) -> usize {
    m.rings().rings.len()
}
pub fn num_spiro_atoms(m: &Molecule) -> usize {
    junction_counts(m, &m.rings()).0
}
pub fn num_bridgehead_atoms(m: &Molecule) -> usize {
    junction_counts(m, &m.rings()).1
}
pub fn num_atom_stereocenters(m: &Molecule) -> usize {
    let (rings, aromatic, valences) = m.ring_aromaticity_valences();
    stereo_counts(m, &rings, &aromatic, &valences).0
}
pub fn num_unspecified_atom_stereocenters(m: &Molecule) -> usize {
    let (rings, aromatic, valences) = m.ring_aromaticity_valences();
    stereo_counts(m, &rings, &aromatic, &valences).1
}

pub fn compute_constitutional_descriptors(m: &Molecule) -> ConstitutionalDescriptors {
    let (rings, aromatic, valences) = m.ring_aromaticity_valences();
    let ctx = TargetContext::from_perception(m, &rings, &aromatic, &valences);
    let (num_atom_stereocenters, num_unspecified_atom_stereocenters) =
        stereo_counts(m, &rings, &aromatic, &valences);
    let (num_spiro_atoms, num_bridgehead_atoms) = junction_counts(m, &rings);
    let mut d = ConstitutionalDescriptors {
        num_hbd: matches(donor(), m, &ctx),
        num_hba: matches(acceptor(), m, &ctx),
        num_amide_bonds: matches(amide(), m, &ctx),
        num_rotatable_bonds: matches(strict(), m, &ctx),
        num_rotatable_bonds_non_strict: matches(non_strict(), m, &ctx),
        num_heavy_atoms: num_heavy_atoms(m),
        num_lipinski_hba: num_lipinski_hba(m),
        num_heteroatoms: num_heteroatoms(m),
        formal_charge: formal_charge(m),
        num_spiro_atoms,
        num_bridgehead_atoms,
        num_atom_stereocenters,
        num_unspecified_atom_stereocenters,
        ..Default::default()
    };
    atom_counts(m, &valences, &mut d);
    ring_counts(m, &rings, &aromatic, &mut d);
    d
}

macro_rules! atom_descriptors {
    ($($name:ident -> $ty:ty),*) => {$(
        pub fn $name(m: &Molecule) -> $ty {
            let mut d = ConstitutionalDescriptors::default();
            atom_counts(m, &m.valence(), &mut d);
            d.$name
        }
    )*};
}
atom_descriptors!(fraction_csp3 -> f64, num_atoms -> usize, num_lipinski_hbd -> usize, num_radical_electrons -> usize, num_valence_electrons -> usize);

macro_rules! ring_descriptors {
    ($($name:ident),*) => {$(
        pub fn $name(m: &Molecule) -> usize {
            let rings = m.rings();
            let aromatic = crate::aromaticity::perceive_aromaticity(m,&rings);
            let mut d = ConstitutionalDescriptors::default();
            ring_counts(m,&rings,&aromatic,&mut d);
            d.$name
        }
    )*};
}
ring_descriptors!(
    num_aromatic_rings,
    num_aliphatic_rings,
    num_saturated_rings,
    num_heterocycles,
    num_aromatic_heterocycles,
    num_aromatic_carbocycles,
    num_aliphatic_heterocycles,
    num_aliphatic_carbocycles,
    num_saturated_heterocycles,
    num_saturated_carbocycles
);

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn amide_hydrogens_and_restricted_rotation() -> crate::ChemResult<()> {
        let m = Molecule::from_smiles("CC(=O)NCC")?;
        let d = m.constitutional_descriptors();
        assert_eq!((m.num_hbd(), m.num_hba(), m.num_amide_bonds()), (1, 1, 1));
        assert_eq!((m.num_lipinski_hbd(), m.num_lipinski_hba()), (1, 2));
        assert_eq!(m.num_rotatable_bonds(), 1);
        assert_eq!(m.num_rotatable_bonds_with(RotatableBondMode::NonStrict), 2);
        assert_eq!(
            (d.num_atoms, d.num_heavy_atoms, d.num_valence_electrons),
            (15, 6, 36)
        );
        assert_eq!(m.fraction_csp3(), 0.75);
        Ok(())
    }

    #[test]
    fn explicit_and_isotopic_hydrogens_are_counted_once() -> crate::ChemResult<()> {
        let m = Molecule::from_smiles("[2H]O[H]")?;
        assert_eq!(m.atom_count(), 3);
        assert_eq!(num_atoms(&m), 3);
        assert_eq!((m.num_lipinski_hbd(), m.num_lipinski_hba()), (2, 1));
        assert_eq!((m.num_heavy_atoms(), m.num_heteroatoms()), (1, 1));
        assert_eq!(num_valence_electrons(&m), 8);
        Ok(())
    }

    #[test]
    fn ring_classes_and_junctions() -> crate::ChemResult<()> {
        let m = Molecule::from_smiles("c1ccncc1.O=C1CCCCC1.C1=CCOCC1")?;
        let d = m.constitutional_descriptors();
        assert_eq!(
            (d.num_rings, d.num_aliphatic_rings, d.num_aromatic_rings),
            (3, 2, 1)
        );
        assert_eq!(
            (
                d.num_aromatic_heterocycles,
                d.num_aliphatic_heterocycles,
                d.num_saturated_carbocycles
            ),
            (1, 1, 1)
        );
        for (s, r, sp, bh) in [
            ("C1CCC2(CC1)CCCC2", 2, 1, 0),
            ("C1CC2CCC1C2", 2, 0, 2),
            ("C1C2CC3CC1CC(C2)C3", 4, 0, 4),
            ("C12C3C4C1C5C2C3C45", 6, 0, 0),
        ] {
            let m = Molecule::from_smiles(s)?;
            assert_eq!(
                (m.num_rings(), m.num_spiro_atoms(), m.num_bridgehead_atoms()),
                (r, sp, bh),
                "{s}"
            );
        }
        Ok(())
    }

    #[test]
    fn stereo_electrons_and_empty_graphs() -> crate::ChemResult<()> {
        for (s, all, unspecified) in [
            ("C[C@H](N)C(=O)O", 1, 0),
            ("CC(N)C(=O)O", 1, 1),
            ("CC(C)O", 0, 0),
            ("CCPC", 1, 1),
        ] {
            let m = Molecule::from_smiles(s)?;
            assert_eq!(
                (
                    m.num_atom_stereocenters(),
                    m.num_unspecified_atom_stereocenters()
                ),
                (all, unspecified),
                "{s}"
            );
        }
        for (s, r, v) in [
            ("[C]", 4, 4),
            ("[CH3]", 1, 7),
            ("[Zn+2]", 0, 0),
            ("[Na+2]", 9, 0),
        ] {
            let m = Molecule::from_smiles(s)?;
            assert_eq!(
                (num_radical_electrons(&m), num_valence_electrons(&m)),
                (r, v),
                "{s}"
            );
            assert_eq!(m.fraction_csp3(), 0.0);
        }
        assert_eq!(
            crate::MolBuilder::new()
                .build()?
                .constitutional_descriptors(),
            ConstitutionalDescriptors::default()
        );
        Ok(())
    }
}
