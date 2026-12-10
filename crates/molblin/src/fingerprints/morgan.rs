use super::{BitVector, CountVector, MorganBitInfo};
use crate::{
    BondOrder, DoubleBondDescriptor, Molecule, SmartsPattern, StereoInfo, TetrahedralDescriptor,
    substructure::TargetContext,
};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeSet, HashSet},
    sync::OnceLock,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default)]
pub struct MorganOptions {
    pub radius: u32,
    pub num_bits: usize,
    pub use_chirality: bool,
    pub use_bond_types: bool,
    pub use_features: bool,
    pub include_ring_membership: bool,
}
impl Default for MorganOptions {
    fn default() -> Self {
        Self {
            radius: 2,
            num_bits: 2048,
            use_chirality: false,
            use_bond_types: true,
            use_features: false,
            include_ring_membership: true,
        }
    }
}
impl MorganOptions {
    pub fn ecfp4() -> Self {
        Self::default()
    }
    pub fn ecfp6() -> Self {
        Self {
            radius: 3,
            ..Self::default()
        }
    }
    pub fn fcfp4() -> Self {
        Self {
            use_features: true,
            ..Self::ecfp4()
        }
    }
    pub fn fcfp6() -> Self {
        Self {
            use_features: true,
            ..Self::ecfp6()
        }
    }
}

// RDKit FingerprintUtil.cpp, in donor, acceptor, aromatic, halogen, basic, acidic order.
const FEATURES: [&str; 6] = [
    "[$([N;!H0;v3,v4&+1]),$([O,S;H1;+0]),n&H1&+0]",
    "[$([O,S;H1;v2;!$(*-*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-]),$([N;v3;!$(N-*=[O,N,P,S])]),n&H0&+0,$([o,s;+0;!$([o,s]:n);!$([o,s]:c:n)])]",
    "[a]",
    "[F,Cl,Br,I]",
    "[#7;+,$([N;H2&+0][$([C,a]);!$([C,a](=O))]),$([N;H1&+0]([$([C,a]);!$([C,a](=O))])[$([C,a]);!$([C,a](=O))]),$([N;H0&+0]([C;!$(C(=O))])([C;!$(C(=O))])[C;!$(C(=O))])]",
    "[$([C,S](=[O,S,P])-[O;H1,-1])]",
];
fn feature_invariants(mol: &Molecule, ctx: &TargetContext) -> Vec<u32> {
    static PATTERNS: OnceLock<[SmartsPattern; 6]> = OnceLock::new();
    let patterns = PATTERNS.get_or_init(|| {
        FEATURES.map(|s| SmartsPattern::parse(s).expect("embedded Morgan feature SMARTS"))
    });
    let mut values = vec![0; mol.atom_count()];
    for (bit, q) in patterns.iter().enumerate() {
        for hit in q.find_matches_in_context(mol, ctx, &crate::SubstructureOptions::default()) {
            values[hit.atoms[0]] |= 1 << bit;
        }
    }
    values
}
fn combine(seed: u32, value: u32) -> u32 {
    seed ^ value
        .wrapping_add(0x9e3779b9)
        .wrapping_add(seed << 6)
        .wrapping_add(seed >> 2)
}
fn connectivity_invariants(
    mol: &Molecule,
    p: &crate::molecule::Perception,
    include_ring: bool,
) -> Vec<u32> {
    mol.atoms()
        .iter()
        .enumerate()
        .map(|(i, a)| {
            let z = a.atomic_number().unwrap_or(0);
            let h = u32::from(p.valences[i].implicit_hydrogens);
            let degree = mol.neighbors(i).count() as u32 + h;
            let total_h = h + mol
                .neighbors(i)
                .filter(|&j| mol.atoms()[j].atomic_number() == Some(1))
                .count() as u32;
            let delta = super::isotopes::mass_delta(z, a.isotope);
            let hash = [
                u32::from(z),
                degree,
                total_h,
                a.formal_charge as u32,
                delta as u32,
            ]
            .into_iter()
            .fold(0, combine);
            if include_ring && p.rings.is_atom_in_ring(i) {
                combine(hash, 1)
            } else {
                hash
            }
        })
        .collect()
}
fn bond_code(order: BondOrder, aromatic: bool, stereo: Option<DoubleBondDescriptor>) -> u32 {
    if aromatic {
        return 12;
    }
    match order {
        BondOrder::Single => 1,
        BondOrder::Double => match stereo {
            Some(DoubleBondDescriptor::E) => 123,
            Some(DoubleBondDescriptor::Z) => 122,
            _ => 2,
        },
        BondOrder::Triple => 3,
        BondOrder::Quadruple => 4,
        BondOrder::Aromatic => 12,
        BondOrder::Dative => 17,
        BondOrder::Hydrogen => 14,
        BondOrder::Ionic => 13,
        BondOrder::ZeroOrder => 21,
    }
}

fn environments(mol: &Molecule, options: &MorganOptions, mut emit: impl FnMut(u32, usize, u32)) {
    mol.with_perception(|mol, p| {
        let values = if options.use_features {
            feature_invariants(
                mol,
                &TargetContext::from_perception(mol, &p.rings, &p.aromatic, &p.valences),
            )
        } else {
            connectivity_invariants(mol, p, options.include_ring_membership)
        };
        let stereo = options
            .use_chirality
            .then(|| crate::stereo::perceive_stereo(mol, &p.rings, &p.aromatic, &p.valences));
        let codes = mol
            .bonds()
            .iter()
            .enumerate()
            .map(|(i, b)| {
                if options.use_bond_types {
                    bond_code(
                        b.order,
                        p.aromatic.is_bond_aromatic(i),
                        stereo.as_ref().and_then(|s| s.bond_descriptor(i)),
                    )
                } else {
                    1
                }
            })
            .collect::<Vec<_>>();
        grow(
            mol,
            options.radius,
            values,
            &codes,
            stereo.as_ref(),
            &mut emit,
        );
    });
}
fn grow(
    mol: &Molecule,
    radius: u32,
    mut values: Vec<u32>,
    codes: &[u32],
    stereo: Option<&StereoInfo>,
    emit: &mut impl FnMut(u32, usize, u32),
) {
    let n = values.len();
    for (i, &v) in values.iter().enumerate() {
        emit(v, i, 0);
    }
    let mut shells = vec![BTreeSet::new(); n];
    let mut seen = HashSet::new();
    let mut live = vec![true; n];
    let mut chiral = vec![false; n];
    for layer in 0..radius {
        let mut next_values = vec![0; n];
        let mut next_shells = shells.clone();
        let mut candidates = Vec::new();
        for i in 0..n {
            if !live[i] {
                continue;
            }
            let mut neighbors = Vec::new();
            for (bond, b) in mol.incident_bonds(i) {
                let j = if b.from == i { b.to } else { b.from };
                neighbors.push((codes[bond], values[j]));
                next_shells[i].insert(bond);
                next_shells[i].extend(&shells[j]);
            }
            if neighbors.is_empty() {
                live[i] = false;
                continue;
            }
            neighbors.sort_unstable();
            let mut v = combine(layer, values[i]);
            for &(bt, id) in &neighbors {
                v = combine(v, combine(combine(0, bt), id));
            }
            let tag = match stereo.and_then(|s| s.atom_descriptor(i)) {
                Some(TetrahedralDescriptor::R) => Some(3),
                Some(TetrahedralDescriptor::S) => Some(2),
                Some(TetrahedralDescriptor::PseudoR | TetrahedralDescriptor::PseudoS) => Some(1),
                _ => None,
            };
            if let Some(tag) = tag
                && (chiral[i]
                    || (neighbors.iter().all(|p| p.0 == 1)
                        && neighbors.windows(2).all(|w| w[0] != w[1])))
            {
                chiral[i] = true;
                v = combine(v, tag);
            }
            next_values[i] = v;
            candidates.push((v, i));
        }
        // Among centers with identical bond sets RDKit retains the least (hash, atom index).
        candidates.sort_unstable();
        let mut grew = false;
        for (v, i) in candidates {
            if seen.insert(next_shells[i].clone()) {
                emit(v, i, layer + 1);
                grew = true;
            } else {
                live[i] = false;
            }
        }
        if !grew {
            break;
        }
        values = next_values;
        shells = next_shells;
    }
}
pub fn morgan_count_fingerprint(mol: &Molecule, options: &MorganOptions) -> CountVector {
    let mut counts = CountVector::new();
    environments(mol, options, |id, _, _| counts.increment(u64::from(id), 1));
    counts
}

fn sort_info(info: &mut MorganBitInfo) {
    for pairs in info.values_mut() {
        pairs.sort_unstable();
        pairs.dedup();
    }
}

/// Count unfolded 32-bit identifiers and record their originating atom environments.
pub fn morgan_count_fingerprint_with_info(
    mol: &Molecule,
    options: &MorganOptions,
) -> (CountVector, MorganBitInfo) {
    let mut counts = CountVector::new();
    let mut info = MorganBitInfo::new();
    environments(mol, options, |id, i, r| {
        counts.increment(id.into(), 1);
        info.entry(id.into()).or_default().push((i, r));
    });
    sort_info(&mut info);
    (counts, info)
}
pub fn morgan_fingerprint(mol: &Molecule, options: &MorganOptions) -> BitVector {
    let mut bits = BitVector::new(options.num_bits);
    if options.num_bits != 0 {
        environments(mol, options, |id, _, _| {
            bits.set(id as usize % options.num_bits)
        });
    }
    bits
}

/// Fold identifiers modulo the fingerprint width, merging origins at collisions.
pub fn morgan_fingerprint_with_info(
    mol: &Molecule,
    options: &MorganOptions,
) -> (BitVector, MorganBitInfo) {
    let mut bits = BitVector::new(options.num_bits);
    let mut info = MorganBitInfo::new();
    if options.num_bits != 0 {
        environments(mol, options, |id, i, r| {
            let bit = id as usize % options.num_bits;
            bits.set(bit);
            info.entry(bit as u64).or_default().push((i, r));
        });
    }
    sort_info(&mut info);
    (bits, info)
}
