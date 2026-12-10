use clap::ValueEnum;
use molblin::{AlertCatalogKind, Molecule};
use serde_json::{Value, json};
#[derive(Clone, Copy, ValueEnum)]
pub enum Catalog {
    All,
    Pains,
    PainsA,
    PainsB,
    PainsC,
    Brenk,
    Nih,
}
impl From<Catalog> for AlertCatalogKind {
    fn from(c: Catalog) -> Self {
        match c {
            Catalog::All => Self::All,
            Catalog::Pains => Self::Pains,
            Catalog::PainsA => Self::PainsA,
            Catalog::PainsB => Self::PainsB,
            Catalog::PainsC => Self::PainsC,
            Catalog::Brenk => Self::Brenk,
            Catalog::Nih => Self::Nih,
        }
    }
}
pub fn screen(m: &Molecule, catalogs: &[Catalog]) -> (bool, Value) {
    let report = m.screen_alerts(&catalogs.iter().copied().map(Into::into).collect::<Vec<_>>());
    let alerts = report
        .matches
        .iter()
        .map(|a| {
            json!({
                "catalog": a.catalog,
                "rule_id": a.name,
                "description": a.description,
                "smarts": a.smarts,
                "atom_indices": a.atom_indices,
                "bond_indices": a.bond_indices
            })
        })
        .collect::<Vec<_>>();
    (
        report.has_alerts(),
        json!({"has_alert":report.has_alerts(),"alert_count":alerts.len(),"alerts":alerts}),
    )
}
