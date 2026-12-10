use molblin::{ConstitutionalDescriptors, Molecule};
use serde_json::{Value, json};
pub fn props(m: &Molecule) -> Value {
    json!(m.medchem_profile())
}
pub fn columns() -> Vec<String> {
    let mut cols = [
        "formula.formula",
        "formula.has_query_atoms",
        "formula.terms",
        "formula.net_charge",
        "formula.exact_mass",
        "formula.molecular_weight",
        "formula.elemental_analysis",
        "crippen.logp",
        "crippen.mr",
        "tpsa",
        "qed",
    ]
    .into_iter()
    .map(String::from)
    .collect::<Vec<_>>();
    if let Value::Object(fields) = json!(ConstitutionalDescriptors::default()) {
        cols.extend(fields.keys().map(|key| format!("descriptors.{key}")))
    }
    for key in ["mw", "alogp", "hba", "hbd", "psa", "rotb", "arom", "alerts"] {
        cols.push(format!("qed_properties.{key}"))
    }
    for rule in ["lipinski", "veber", "egan", "ghose", "muegge"] {
        for key in ["name", "passed", "max_allowed_violations", "violations"] {
            cols.push(format!("drug_likeness.{rule}.{key}"))
        }
    }
    cols
}
