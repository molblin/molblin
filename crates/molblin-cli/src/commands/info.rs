use crate::Result;
use molblin::{Molecule, TetrahedralDescriptor};
use serde_json::{Value, json};
pub fn info(m: &Molecule) -> Result<Value> {
    let p = m.formula_properties();
    let stereo = m.cip_stereo();
    let tetrahedral = stereo
        .tetrahedral
        .values()
        .map(|s| {
            let label = match s.descriptor {
                TetrahedralDescriptor::PseudoR => "r".into(),
                TetrahedralDescriptor::PseudoS => "s".into(),
                d => format!("{d:?}"),
            };
            json!({"atom_index":s.atom,"descriptor":label})
        })
        .collect::<Vec<_>>();
    let double_bonds = stereo
        .double_bonds
        .values()
        .map(|s| json!({"bond_index":s.bond,"descriptor":format!("{:?}",s.descriptor)}))
        .collect::<Vec<_>>();
    Ok(json!({
        "canonical_smiles": m.to_canonical_smiles()?,
        "formula": p.formula,
        "exact_mass": p.exact_mass,
        "molecular_weight": p.molecular_weight,
        "atom_count": m.atom_count(),
        "bond_count": m.bond_count(),
        "ring_count": m.num_rings(),
        "aromatic_ring_count": m.num_aromatic_rings(),
        "formal_charge": p.net_charge,
        "stereocenters": {"tetrahedral": tetrahedral, "double_bonds": double_bonds}
    }))
}
