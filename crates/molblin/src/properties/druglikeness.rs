//! Medicinal chemistry rules and Bickerton quantitative estimate of drug-likeness (FR-3.4.2.1).
use super::{ConstitutionalDescriptors, CrippenResult, MolecularProperties};
use crate::{Molecule, SmartsPattern, substructure::TargetContext};
use serde::{Deserialize, Serialize};
use std::sync::OnceLock;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RuleViolation {
    pub property: String,
    pub value: f64,
    pub limit: String,
    pub description: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RuleEvaluation {
    pub name: String,
    pub passed: bool,
    pub max_allowed_violations: usize,
    pub violations: Vec<RuleViolation>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DrugLikenessReport {
    pub lipinski: RuleEvaluation,
    pub veber: RuleEvaluation,
    pub egan: RuleEvaluation,
    pub ghose: RuleEvaluation,
    pub muegge: RuleEvaluation,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct QedProperties {
    pub mw: f64,
    pub alogp: f64,
    pub hba: usize,
    pub hbd: usize,
    pub psa: f64,
    pub rotb: usize,
    pub arom: usize,
    pub alerts: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct QedWeights {
    pub mw: f64,
    pub alogp: f64,
    pub hba: f64,
    pub hbd: f64,
    pub psa: f64,
    pub rotb: f64,
    pub arom: f64,
    pub alerts: f64,
}

impl QedWeights {
    pub const fn mean() -> Self {
        Self {
            mw: 0.66,
            alogp: 0.46,
            hba: 0.05,
            hbd: 0.61,
            psa: 0.06,
            rotb: 0.65,
            arom: 0.48,
            alerts: 0.95,
        }
    }
    pub const fn max() -> Self {
        Self {
            mw: 0.5,
            alogp: 0.25,
            hba: 0.0,
            hbd: 0.5,
            psa: 0.0,
            rotb: 0.5,
            arom: 0.25,
            alerts: 1.0,
        }
    }
    pub const fn none() -> Self {
        Self {
            mw: 1.0,
            alogp: 1.0,
            hba: 1.0,
            hbd: 1.0,
            psa: 1.0,
            rotb: 1.0,
            arom: 1.0,
            alerts: 1.0,
        }
    }
}
impl Default for QedWeights {
    fn default() -> Self {
        Self::mean()
    }
}
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MedChemProfile {
    pub formula: MolecularProperties,
    pub descriptors: ConstitutionalDescriptors,
    pub crippen: CrippenResult,
    pub tpsa: f64,
    pub qed_properties: QedProperties,
    pub qed: f64,
    pub drug_likeness: DrugLikenessReport,
}

// RDKit Chem.QED.adsParameters, in QED property order (MW through ALERTS).
const ADS: [[f64; 7]; 8] = [
    [
        2.817065973,
        392.5754953,
        290.7489764,
        2.419764353,
        49.22325677,
        65.37051707,
        104.9805561,
    ],
    [
        3.172690585,
        137.8624751,
        2.534937431,
        4.581497897,
        0.822739154,
        0.576295591,
        131.3186604,
    ],
    [
        2.948620388,
        160.4605972,
        3.615294657,
        4.435986202,
        0.290141953,
        1.300669958,
        148.7763046,
    ],
    [
        1.618662227,
        1010.051101,
        0.985094388,
        1e-09,
        0.713820843,
        0.920922555,
        258.1632616,
    ],
    [
        1.876861559,
        125.2232657,
        62.90773554,
        87.83366614,
        12.01999824,
        28.51324732,
        104.5686167,
    ],
    [
        0.01,
        272.4121427,
        2.55837997,
        1.565547684,
        1.271567166,
        2.758063707,
        105.4420403,
    ],
    [
        3.21778897,
        957.7374108,
        2.274627939,
        1e-09,
        1.317690384,
        0.375760881,
        312.337261,
    ],
    [
        0.01,
        1199.094025,
        -0.09002883,
        1e-09,
        0.185904477,
        0.875193782,
        417.725314,
    ],
];
pub fn qed_from_properties(properties: &QedProperties, weights: &QedWeights) -> f64 {
    let values = [
        properties.mw,
        properties.alogp,
        properties.hba as f64,
        properties.hbd as f64,
        properties.psa,
        properties.rotb as f64,
        properties.arom as f64,
        properties.alerts as f64,
    ];
    let weights = [
        weights.mw,
        weights.alogp,
        weights.hba,
        weights.hbd,
        weights.psa,
        weights.rotb,
        weights.arom,
        weights.alerts,
    ];
    let total: f64 = weights.iter().sum();
    if total == 0.0 {
        return 0.0;
    }
    let sum: f64 = values
        .into_iter()
        .zip(weights)
        .zip(ADS)
        .map(|((x, w), [a, b, c, d, e, f, dmax])| {
            let left = 1.0 + (-(x - c + d / 2.0) / e).exp();
            let right = 1.0 + (-(x - c - d / 2.0) / f).exp();
            w * ((a + b / left * (1.0 - 1.0 / right)) / dmax).ln()
        })
        .sum();
    (sum / total).exp()
}
struct Inputs {
    formula: MolecularProperties,
    descriptors: ConstitutionalDescriptors,
    crippen: CrippenResult,
    tpsa: f64,
    carbons: usize,
    mw: f64,
    context: TargetContext,
    basis_count: usize,
}
impl Inputs {
    fn lipinski(&self) -> RuleEvaluation {
        let mut rule = RuleEvaluation::new("Lipinski Rule of 5", 1);
        rule.maximum("MW", self.mw, 500.0);
        rule.maximum("LogP", self.crippen.logp, 5.0);
        rule.maximum("HBD", self.descriptors.num_lipinski_hbd as f64, 5.0);
        rule.maximum("HBA", self.descriptors.num_lipinski_hba as f64, 10.0);
        rule
    }
    fn veber(&self) -> RuleEvaluation {
        let mut rule = RuleEvaluation::new("Veber", 0);
        rule.maximum(
            "RotBonds",
            self.descriptors.num_rotatable_bonds as f64,
            10.0,
        );
        rule.maximum("TPSA", self.tpsa, 140.0);
        rule
    }
    fn egan(&self) -> RuleEvaluation {
        let mut rule = RuleEvaluation::new("Egan", 0);
        rule.maximum("LogP", self.crippen.logp, 5.88);
        rule.maximum("TPSA", self.tpsa, 131.6);
        rule
    }
    fn ghose(&self) -> RuleEvaluation {
        let mut rule = RuleEvaluation::new("Ghose", 0);
        rule.range("MW", self.mw, 160.0, 480.0);
        rule.range("LogP", self.crippen.logp, -0.4, 5.6);
        rule.range("MR", self.crippen.mr, 40.0, 130.0);
        rule.range("num_atoms", self.descriptors.num_atoms as f64, 20.0, 70.0);
        rule
    }
    fn muegge(&self) -> RuleEvaluation {
        let mut rule = RuleEvaluation::new("Muegge", 0);
        rule.range("MW", self.mw, 200.0, 600.0);
        rule.range("LogP", self.crippen.logp, -2.0, 5.0);
        rule.maximum("TPSA", self.tpsa, 150.0);
        rule.maximum("Rings", self.descriptors.num_rings as f64, 7.0);
        rule.minimum("C", self.carbons as f64, 5.0);
        rule.minimum("Heteroatoms", self.descriptors.num_heteroatoms as f64, 2.0);
        rule.maximum(
            "RotBonds",
            self.descriptors.num_rotatable_bonds as f64,
            15.0,
        );
        rule.maximum("HBA", self.descriptors.num_hba as f64, 10.0);
        rule.maximum("HBD", self.descriptors.num_hbd as f64, 5.0);
        rule
    }
    fn report(&self) -> DrugLikenessReport {
        DrugLikenessReport {
            lipinski: self.lipinski(),
            veber: self.veber(),
            egan: self.egan(),
            ghose: self.ghose(),
            muegge: self.muegge(),
        }
    }
}
pub fn lipinski_ro5(molecule: &Molecule) -> RuleEvaluation {
    Inputs::new(molecule).lipinski()
}
pub fn veber_rules(molecule: &Molecule) -> RuleEvaluation {
    Inputs::new(molecule).veber()
}
pub fn egan_rules(molecule: &Molecule) -> RuleEvaluation {
    Inputs::new(molecule).egan()
}
pub fn ghose_filter(molecule: &Molecule) -> RuleEvaluation {
    Inputs::new(molecule).ghose()
}
pub fn muegge_filter(molecule: &Molecule) -> RuleEvaluation {
    Inputs::new(molecule).muegge()
}

impl RuleEvaluation {
    fn new(name: &str, max_allowed_violations: usize) -> Self {
        Self {
            name: name.into(),
            passed: true,
            max_allowed_violations,
            violations: Vec::new(),
        }
    }

    fn violation(&mut self, property: &str, value: f64, limit: String) {
        self.violations.push(RuleViolation {
            property: property.into(),
            value,
            description: format!(
                "{property} is {value}, outside the {} criterion ({limit}).",
                self.name
            ),
            limit,
        });
        self.passed = self.violations.len() <= self.max_allowed_violations;
    }

    fn maximum(&mut self, property: &str, value: f64, max: f64) {
        if value > max {
            self.violation(property, value, format!("<= {max}"));
        }
    }

    fn minimum(&mut self, property: &str, value: f64, min: f64) {
        if value < min {
            self.violation(property, value, format!(">= {min}"));
        }
    }

    fn range(&mut self, property: &str, value: f64, min: f64, max: f64) {
        if !(min..=max).contains(&value) {
            self.violation(property, value, format!("{min} <= {property} <= {max}"));
        }
    }
}

struct Queries {
    acceptors: Vec<SmartsPattern>,
    alerts: Vec<SmartsPattern>,
    aliphatic_rings: SmartsPattern,
}

fn queries() -> &'static Queries {
    #[derive(Deserialize)]
    struct Data<'a> {
        acceptors: Vec<&'a str>,
        alerts: Vec<&'a str>,
        aliphatic_rings: &'a str,
    }
    static TABLE: OnceLock<Queries> = OnceLock::new();
    TABLE.get_or_init(|| {
        let data: Data = serde_json::from_str(include_str!("../../data/qed_alerts.json"))
            .expect("valid embedded RDKit QED table");
        let compile = |s: &str| {
            SmartsPattern::parse(s)
                .unwrap_or_else(|e| panic!("invalid embedded QED SMARTS {s}: {e}"))
        };
        Queries {
            acceptors: data.acceptors.into_iter().map(compile).collect(),
            alerts: data.alerts.into_iter().map(compile).collect(),
            aliphatic_rings: compile(data.aliphatic_rings),
        }
    })
}

impl Inputs {
    fn new(mol: &Molecule) -> Self {
        mol.with_perception(|mol, p| {
            let valences = &p.valences;
            let context = TargetContext::from_perception(mol, &p.rings, &p.aromatic, valences);
            let formula = super::compute_formula_properties(mol, valences);
            let mw = formula.molecular_weight.unwrap_or_else(|| {
                let known = mol
                    .atoms()
                    .iter()
                    .enumerate()
                    .filter_map(|(i, a)| a.atomic_number().map(|_| i))
                    .collect::<Vec<_>>();
                super::compute_atom_set_properties(mol, &known, valences)
                    .molecular_weight
                    .unwrap_or_default()
            });
            Self {
                formula,
                mw,
                crippen: mol.crippen_descriptors(),
                tpsa: mol.tpsa(),
                descriptors: mol.constitutional_descriptors(),
                context,
                basis_count: p.rings.basis_rings.len(),
                carbons: mol
                    .atoms()
                    .iter()
                    .filter(|a| a.atomic_number() == Some(6))
                    .count(),
            }
        })
    }

    fn qed_properties(&self, mol: &Molecule) -> QedProperties {
        if let Some(folded) = fold_hydrogens(mol) {
            return folded.with_perception(|target, p| {
                let ctx =
                    TargetContext::from_perception(target, &p.rings, &p.aromatic, &p.valences);
                self.match_qed(
                    target,
                    &ctx,
                    crate::num_hbd(target),
                    crate::num_rotatable_bonds(target),
                )
            });
        }
        self.match_qed(
            mol,
            &self.context,
            self.descriptors.num_hbd,
            self.descriptors.num_rotatable_bonds,
        )
    }

    fn match_qed(
        &self,
        target: &Molecule,
        context: &TargetContext,
        hbd: usize,
        rotb: usize,
    ) -> QedProperties {
        let patterns = queries();
        let matches =
            |q: &SmartsPattern| q.find_matches_in_context(target, context, &Default::default());
        let hba = patterns.acceptors.iter().map(|q| matches(q).len()).sum();
        let alerts = patterns
            .alerts
            .iter()
            .filter(|q| q.has_match_in_context(target, context, &Default::default()))
            .count();
        let deleted = matches(&patterns.aliphatic_rings);
        let arom = if deleted.is_empty() {
            self.basis_count
        } else {
            let mut keep = vec![true; target.atom_count()];
            for hit in deleted {
                keep[hit.atoms[0]] = false;
            }
            subgraph(target, &keep).rings().basis_rings.len()
        };
        QedProperties {
            mw: self.mw,
            alogp: self.crippen.logp,
            hba,
            hbd,
            psa: self.tpsa,
            rotb,
            arom,
            alerts,
        }
    }
}

// QED matches on RDKit's RemoveHs graph. Isotopic H, isolated H and H
// attached to another hydrogen or dummy atom remain graph vertices.
fn fold_hydrogens(mol: &Molecule) -> Option<Molecule> {
    let removable = |i, atom: &crate::Atom| {
        atom.atomic_number() == Some(1)
            && atom.isotope.is_none()
            && mol.incident_bond_indices(i).len() == 1
            && mol
                .incident_bonds(i)
                .any(|(_, b)| b.order == crate::BondOrder::Single)
            && mol
                .neighbors(i)
                .any(|n| matches!(mol.atoms()[n].atomic_number(), Some(2..)))
    };
    if !mol.atoms().iter().enumerate().any(|(i, a)| removable(i, a)) {
        return None;
    }
    let keep = mol
        .atoms()
        .iter()
        .enumerate()
        .map(|(i, a)| !removable(i, a))
        .collect::<Vec<_>>();
    Some(subgraph(mol, &keep))
}

fn subgraph(mol: &Molecule, keep: &[bool]) -> Molecule {
    let mut builder = crate::MolBuilder::new();
    let index: Vec<_> = mol
        .atoms()
        .iter()
        .zip(keep)
        .map(|(a, &keep)| keep.then(|| builder.add_atom(a.clone())))
        .collect();
    for bond in mol.bonds() {
        if let (Some(from), Some(to)) = (index[bond.from], index[bond.to]) {
            builder.add_bond(crate::Bond { from, to, ..*bond });
        }
    }
    builder
        .build_for_validation()
        .expect("induced covalent subgraph has valid endpoints")
}

pub fn qed_properties(molecule: &Molecule) -> QedProperties {
    Inputs::new(molecule).qed_properties(molecule)
}
pub fn qed(molecule: &Molecule) -> f64 {
    qed_with_weights(molecule, &QedWeights::mean())
}
pub fn qed_with_weights(molecule: &Molecule, weights: &QedWeights) -> f64 {
    qed_from_properties(&qed_properties(molecule), weights)
}
pub fn drug_likeness(molecule: &Molecule) -> DrugLikenessReport {
    Inputs::new(molecule).report()
}
pub fn medchem_profile(molecule: &Molecule) -> MedChemProfile {
    let inputs = Inputs::new(molecule);
    let qed_properties = inputs.qed_properties(molecule);
    MedChemProfile {
        drug_likeness: inputs.report(),
        qed: qed_from_properties(&qed_properties, &QedWeights::default()),
        qed_properties,
        formula: inputs.formula,
        descriptors: inputs.descriptors,
        crippen: inputs.crippen,
        tpsa: inputs.tpsa,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inclusive_limits_and_violation_allowances() -> crate::ChemResult<()> {
        let mut input = Inputs::new(&Molecule::from_smiles("C")?);
        input.mw = 500.0;
        input.crippen.logp = 5.0;
        input.descriptors.num_lipinski_hbd = 5;
        input.descriptors.num_lipinski_hba = 10;
        assert!(input.lipinski().violations.is_empty());
        input.mw = 501.0;
        let rule = input.lipinski();
        assert!(rule.passed);
        assert_eq!(rule.max_allowed_violations, 1);
        assert_eq!(rule.violations[0].property, "MW");
        assert_eq!(rule.violations[0].value, 501.0);
        assert_eq!(rule.violations[0].limit, "<= 500");
        input.descriptors.num_lipinski_hbd = 6;
        assert!(!input.lipinski().passed);

        input.descriptors.num_rotatable_bonds = 10;
        input.tpsa = 140.0;
        assert!(input.veber().passed);
        input.tpsa += 0.01;
        input.descriptors.num_rotatable_bonds += 1;
        assert_eq!(input.veber().violations.len(), 2);
        input.crippen.logp = 5.88;
        input.tpsa = 131.6;
        assert!(input.egan().passed);
        input.tpsa += 0.01;
        input.crippen.logp += 0.01;
        assert_eq!(input.egan().violations.len(), 2);

        for (mw, logp, mr, atoms) in [(160., -0.4, 40., 20), (480., 5.6, 130., 70)] {
            input.mw = mw;
            input.crippen = CrippenResult { logp, mr };
            input.descriptors.num_atoms = atoms;
            assert!(input.ghose().passed);
        }
        input.mw += 1.;
        input.crippen.mr -= 100.;
        input.crippen.logp += 1.;
        input.descriptors.num_atoms = 19;
        assert_eq!(input.ghose().violations.len(), 4);

        input.tpsa = 150.;
        input.descriptors.num_rings = 7;
        input.carbons = 5;
        input.descriptors.num_heteroatoms = 2;
        input.descriptors.num_rotatable_bonds = 15;
        input.descriptors.num_hba = 10;
        input.descriptors.num_hbd = 5;
        for (mw, logp) in [(200., -2.), (600., 5.)] {
            input.mw = mw;
            input.crippen.logp = logp;
            assert!(input.muegge().passed);
        }
        input.mw += 1.;
        input.crippen.logp += 0.1;
        input.tpsa += 0.1;
        input.descriptors.num_rings += 1;
        input.carbons -= 1;
        input.descriptors.num_heteroatoms -= 1;
        input.descriptors.num_rotatable_bonds += 1;
        input.descriptors.num_hba += 1;
        input.descriptors.num_hbd += 1;
        let rule = input.muegge();
        assert!(!rule.passed);
        assert_eq!(rule.violations.len(), 9);
        Ok(())
    }

    #[test]
    fn profile_and_individual_evaluators_agree() -> crate::ChemResult<()> {
        let mol = Molecule::from_smiles("CC(=O)Oc1ccccc1C(=O)O")?;
        let profile = mol.medchem_profile();
        assert_eq!(profile.formula, mol.formula_properties());
        assert_eq!(profile.descriptors, mol.constitutional_descriptors());
        assert_eq!(profile.crippen, mol.crippen_descriptors());
        assert_eq!(profile.tpsa, mol.tpsa());
        assert_eq!(profile.qed_properties, mol.qed_properties());
        assert_eq!(profile.qed, mol.qed());
        assert!((profile.qed - 0.5501218).abs() < 1e-6);
        let report = mol.drug_likeness();
        assert_eq!(profile.drug_likeness, report);
        assert_eq!(report.lipinski, mol.lipinski_ro5());
        assert_eq!(report.veber, mol.veber_rules());
        assert_eq!(report.egan, mol.egan_rules());
        assert_eq!(report.ghose, mol.ghose_filter());
        assert_eq!(report.muegge, mol.muegge_filter());
        assert!(report.ghose.passed);
        assert_eq!(report.muegge.violations.len(), 1);
        Ok(())
    }

    #[test]
    fn qed_smarts_mass_and_weight_edges() -> crate::ChemResult<()> {
        assert_eq!(
            (queries().acceptors.len(), queries().alerts.len()),
            (11, 116)
        );
        let mol = Molecule::from_smiles("*C([13CH3])=O")?;
        let profile = mol.medchem_profile();
        assert!(profile.formula.molecular_weight.is_none());
        assert!((profile.qed_properties.mw - 44.037355).abs() < 1e-5);
        assert_eq!(profile.qed_properties.alerts, 1);
        let zero = QedWeights {
            mw: 0.,
            alogp: 0.,
            hba: 0.,
            hbd: 0.,
            psa: 0.,
            rotb: 0.,
            arom: 0.,
            alerts: 0.,
        };
        assert_eq!(mol.qed_with_weights(&zero), 0.0);
        let phenothiazine = Molecule::from_smiles("N1C2=CC=CC=C2SC3=C1C=CC4=C3C=CC=C4")?;
        assert_eq!(phenothiazine.qed_properties().arom, 4);
        Ok(())
    }
}
