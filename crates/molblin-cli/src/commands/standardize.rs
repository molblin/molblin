use clap::ValueEnum;
use molblin::{Molecule, StandardizeOptions, StandardizeResult};
#[derive(Clone, Copy, ValueEnum)]
pub enum Preset {
    Default,
    RdkitCleanup,
    FragmentParent,
    TautomerParent,
}
pub fn apply(m: &Molecule, preset: Preset) -> crate::Result<StandardizeResult> {
    let opts = match preset {
        Preset::Default => StandardizeOptions::default(),
        Preset::RdkitCleanup => StandardizeOptions::rdkit_cleanup(),
        Preset::FragmentParent => StandardizeOptions::fragment_parent(),
        Preset::TautomerParent => StandardizeOptions::tautomer_parent(),
    };
    Ok(molblin::standardize(m, &opts)?)
}
