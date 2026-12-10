use super::{FingerprintSimilarity, SimilarityMetric, invalid};
use crate::ChemResult;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct NeighborHit {
    pub index: usize,
    pub similarity: f64,
}

pub fn bulk_similarity<F: FingerprintSimilarity>(
    query: &F,
    targets: &[F],
    metric: SimilarityMetric,
) -> ChemResult<Vec<f64>> {
    metric.validate()?;
    targets
        .iter()
        .map(|t| query.similarity(t, metric))
        .collect()
}

fn ranked_hits<F: FingerprintSimilarity>(
    query: &F,
    targets: &[F],
    metric: SimilarityMetric,
    keep: impl Fn(f64) -> bool,
) -> ChemResult<Vec<NeighborHit>> {
    metric.validate()?;
    let mut hits = Vec::new();
    for (index, target) in targets.iter().enumerate() {
        let similarity = query.similarity(target, metric)?;
        if keep(similarity) {
            hits.push(NeighborHit { index, similarity });
        }
    }
    hits.sort_unstable_by(|a, b| {
        b.similarity
            .total_cmp(&a.similarity)
            .then(a.index.cmp(&b.index))
    });
    Ok(hits)
}

pub fn top_k_neighbors<F: FingerprintSimilarity>(
    query: &F,
    targets: &[F],
    k: usize,
    metric: SimilarityMetric,
) -> ChemResult<Vec<NeighborHit>> {
    let mut hits = ranked_hits(query, targets, metric, |_| true)?;
    hits.truncate(k);
    Ok(hits)
}

pub fn threshold_neighbors<F: FingerprintSimilarity>(
    query: &F,
    targets: &[F],
    min_similarity: f64,
    metric: SimilarityMetric,
) -> ChemResult<Vec<NeighborHit>> {
    if !min_similarity.is_finite() {
        return Err(invalid("minimum similarity must be finite"));
    }
    ranked_hits(query, targets, metric, |s| s >= min_similarity)
}

pub fn pairwise_similarity_matrix<F: FingerprintSimilarity>(
    fps: &[F],
    metric: SimilarityMetric,
) -> ChemResult<Vec<Vec<f64>>> {
    metric.validate()?;
    fps.iter()
        .map(|fp| bulk_similarity(fp, fps, metric))
        .collect()
}

pub fn pairwise_distance_matrix<F: FingerprintSimilarity>(
    fps: &[F],
    metric: SimilarityMetric,
) -> ChemResult<Vec<Vec<f64>>> {
    metric.validate()?;
    fps.iter()
        .enumerate()
        .map(|(i, a)| {
            fps.iter()
                .enumerate()
                .map(|(j, b)| {
                    if i == j {
                        Ok(0.0)
                    } else {
                        Ok(1.0 - a.similarity(b, metric)?)
                    }
                })
                .collect()
        })
        .collect()
}

/// Lower triangle in row order. For asymmetric metrics the row is the query.
pub fn condensed_distance_matrix<F: FingerprintSimilarity>(
    fps: &[F],
    metric: SimilarityMetric,
) -> ChemResult<Vec<f64>> {
    metric.validate()?;
    let mut out = Vec::new();
    for (i, fp) in fps.iter().enumerate() {
        for other in &fps[..i] {
            out.push(fp.distance(other, metric)?);
        }
    }
    Ok(out)
}
