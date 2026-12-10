use clap::Args;
use molblin::{Molecule, SmartsPattern, SubstructureOptions};
use serde_json::{Value, json};
#[derive(Args)]
pub struct Match {
    /// SMARTS query to compile once for the input stream.
    pub smarts: String,
    pub inputs: Vec<String>,
    #[arg(long)]
    pub unique: bool,
    #[arg(long)]
    pub chirality: bool,
    #[arg(long)]
    pub invert: bool,
    #[arg(long)]
    pub count: bool,
    #[arg(long)]
    pub max_matches: Option<usize>,
}
impl Match {
    pub fn search(&self, pattern: &SmartsPattern, m: &Molecule) -> (bool, Value) {
        let matches = pattern.find_matches(
            m,
            &SubstructureOptions {
                uniquify: self.unique,
                use_chirality: self.chirality,
                max_matches: self.max_matches,
            },
        );
        let matched = !matches.is_empty();
        let mut row = json!({"matched":matched,"match_count":matches.len()});
        if !self.count {
            row["atom_indices"] = json!(matches.iter().map(|x| &x.atoms).collect::<Vec<_>>());
            row["bond_indices"] = json!(matches.iter().map(|x| &x.bonds).collect::<Vec<_>>());
        }
        (matched != self.invert, row)
    }
}
