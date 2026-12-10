use super::BitVector;
use crate::{Molecule, SmartsPattern, SubstructureOptions, substructure::TargetContext};
use serde::Deserialize;
use std::sync::OnceLock;

#[derive(Deserialize)]
struct Key {
    key: usize,
    smarts: String,
    min_count: usize,
}

fn queries() -> &'static [(usize, SmartsPattern, usize)] {
    static QUERIES: OnceLock<Vec<(usize, SmartsPattern, usize)>> = OnceLock::new();
    QUERIES.get_or_init(|| {
        let keys: Vec<Key> = serde_json::from_str(include_str!("../../data/maccs.json"))
            .expect("embedded RDKit MACCS definitions");
        keys.into_iter()
            .filter(|k| k.smarts != "?")
            .map(|k| {
                let query = SmartsPattern::parse(&k.smarts)
                    .unwrap_or_else(|e| panic!("MACCS key {}: {e}", k.key));
                (k.key, query, k.min_count)
            })
            .collect()
    })
}

/// RDKit MACCS keys are one-based with bit zero reserved.
pub fn maccs_keys(mol: &Molecule) -> BitVector {
    mol.with_perception(|mol, p| {
        let ctx = TargetContext::from_perception(mol, &p.rings, &p.aromatic, &p.valences);
        let mut bits = BitVector::new(167);
        for (key, q, min) in queries() {
            let options = SubstructureOptions {
                max_matches: Some(min + 1),
                ..Default::default()
            };
            let hit = if *min == 0 {
                q.has_match_in_context(mol, &ctx, &options)
            } else {
                q.find_matches_in_context(mol, &ctx, &options).len() > *min
            };
            if hit {
                bits.set(*key);
            }
        }
        if p.rings
            .rings
            .iter()
            .filter(|r| r.bonds.iter().all(|&b| p.aromatic.is_bond_aromatic(b)))
            .nth(1)
            .is_some()
        {
            bits.set(125);
        }
        // GetMolFrags counts every bond, including coordination and ionic bonds.
        if mol.components_with_options(true).components.len() > 1 {
            bits.set(166);
        }
        bits
    })
}
