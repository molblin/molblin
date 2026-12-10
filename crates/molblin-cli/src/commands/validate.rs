use clap::ValueEnum;
use molblin::{Molecule, ValidationOptions, ValidationProfile};
use serde_json::{Value, json};
#[derive(Clone, Copy, ValueEnum)]
pub enum Profile {
    Strict,
    Lenient,
}
pub fn validate(m: &Molecule, profile: Profile) -> Value {
    let report = m.validate_with(&ValidationOptions {
        profile: match profile {
            Profile::Strict => ValidationProfile::StrictOrganic,
            Profile::Lenient => ValidationProfile::QueryPatent,
        },
        ..Default::default()
    });
    let diagnostics = report
        .diagnostics
        .iter()
        .map(
            |d| json!({"code":d.code,"severity":d.severity,"message":d.message,"target":d.targets}),
        )
        .collect::<Vec<_>>();
    let mut row = json!({
        "is_valid": !report.has_errors(),
        "error_count": report.error_count(),
        "warning_count": report.warning_count(),
        "diagnostics": diagnostics
    });
    if report.has_errors() {
        row["error"] = json!(format!(
            "validation found {} error(s)",
            report.error_count()
        ));
    }
    row
}
