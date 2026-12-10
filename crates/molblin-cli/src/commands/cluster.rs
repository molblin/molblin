use super::sim::SearchOptions;
use crate::{
    Result,
    output::{Meta, Writer},
};
use molblin::{BitVector, ButinaOptions, Molecule};
use serde_json::json;
#[derive(Default)]
pub struct Library {
    fingerprints: Vec<BitVector>,
    entries: Vec<(Meta, String)>,
}
impl Library {
    pub fn add(&mut self, m: &Molecule, meta: Meta, opts: &SearchOptions) -> Result<()> {
        let smiles = m.to_canonical_smiles()?;
        self.fingerprints
            .push(opts.fingerprint.fingerprint(opts.fp, m));
        self.entries.push((meta, smiles));
        Ok(())
    }
    pub fn write(
        &self,
        out: &mut Writer<'_>,
        opts: &SearchOptions,
        cutoff: f64,
        reordering: bool,
    ) -> Result<()> {
        self.visit_clusters(opts, cutoff, reordering, |meta, row| out.row(meta, row))
    }
    pub(crate) fn visit_clusters(
        &self,
        opts: &SearchOptions,
        cutoff: f64,
        reordering: bool,
        mut emit: impl FnMut(&Meta, serde_json::Value) -> Result<()>,
    ) -> Result<()> {
        let clusters = molblin::butina_cluster_with(
            &self.fingerprints,
            &ButinaOptions::new(cutoff).with_reordering(reordering),
            opts.metric(),
        )?;
        for (id, c) in clusters.iter().enumerate() {
            let (centroid, smiles) = &self.entries[c.centroid];
            let members = c.members.iter().map(|&i| &self.entries[i].0);
            emit(
                centroid,
                json!({
                    "cluster_id": id,
                    "centroid_index": centroid.index,
                    "centroid_id": centroid.id,
                    "centroid_smiles": smiles,
                    "size": c.len(),
                    "member_indices": members.clone().map(|m|m.index).collect::<Vec<_>>(),
                    "member_ids": members.map(|m|&m.id).collect::<Vec<_>>()
                }),
            )?;
        }
        Ok(())
    }
}
