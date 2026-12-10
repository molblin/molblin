use super::{FingerprintSimilarity, SimilarityMetric, condensed_distance_matrix, invalid};
use crate::ChemResult;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ButinaOptions {
    pub distance_cutoff: f64,
    #[serde(default)]
    pub reordering: bool,
}

impl ButinaOptions {
    pub fn new(distance_cutoff: f64) -> Self {
        Self {
            distance_cutoff,
            reordering: false,
        }
    }
    pub fn with_reordering(mut self, reordering: bool) -> Self {
        self.reordering = reordering;
        self
    }
    fn validate(&self) -> ChemResult<()> {
        if !self.distance_cutoff.is_finite() || self.distance_cutoff < 0.0 {
            return Err(invalid("distance cutoff must be finite and nonnegative"));
        }
        Ok(())
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Cluster {
    pub centroid: usize,
    pub members: Vec<usize>,
}

impl Cluster {
    pub fn len(&self) -> usize {
        self.members.len()
    }
    pub fn is_empty(&self) -> bool {
        self.members.is_empty()
    }
    pub fn is_singleton(&self) -> bool {
        self.len() == 1
    }
}

pub fn butina_cluster<F: FingerprintSimilarity>(
    fps: &[F],
    distance_cutoff: f64,
    metric: SimilarityMetric,
) -> ChemResult<Vec<Cluster>> {
    butina_cluster_with(fps, &ButinaOptions::new(distance_cutoff), metric)
}

pub fn butina_cluster_with<F: FingerprintSimilarity>(
    fps: &[F],
    options: &ButinaOptions,
    metric: SimilarityMetric,
) -> ChemResult<Vec<Cluster>> {
    options.validate()?;
    let distances = condensed_distance_matrix(fps, metric)?;
    butina_cluster_distance_matrix(fps.len(), &distances, options)
}

pub fn butina_cluster_distance_matrix(
    n_points: usize,
    condensed_distances: &[f64],
    options: &ButinaOptions,
) -> ChemResult<Vec<Cluster>> {
    options.validate()?;
    let length = (n_points as u128) * (n_points.saturating_sub(1) as u128) / 2;
    if condensed_distances.len() as u128 != length {
        return Err(invalid("incorrect condensed distance matrix length"));
    }
    if !condensed_distances.iter().all(|d| d.is_finite()) {
        return Err(invalid("distances must be finite"));
    }
    let mut neighbors = vec![Vec::new(); n_points];
    let mut offset = 0;
    for i in 0..n_points {
        for (j, &d) in condensed_distances[offset..offset + i].iter().enumerate() {
            if d <= options.distance_cutoff {
                neighbors[i].push(j);
                neighbors[j].push(i);
            }
        }
        neighbors[i].push(i);
        offset += i;
    }
    Ok(cluster(neighbors, options.reordering))
}

pub fn butina_cluster_square_distance_matrix(
    distances: &[Vec<f64>],
    options: &ButinaOptions,
) -> ChemResult<Vec<Cluster>> {
    options.validate()?;
    let mut neighbors = Vec::with_capacity(distances.len());
    for row in distances {
        if row.len() != distances.len() {
            return Err(invalid("distance matrix must be square"));
        }
        if !row.iter().all(|d| d.is_finite()) {
            return Err(invalid("distances must be finite"));
        }
        neighbors.push(
            row.iter()
                .enumerate()
                .filter_map(|(j, &d)| (d <= options.distance_cutoff).then_some(j))
                .collect(),
        );
    }
    Ok(cluster(neighbors, options.reordering))
}

fn cluster(mut neighbors: Vec<Vec<usize>>, reordering: bool) -> Vec<Cluster> {
    // Pop the largest (neighbor count, index) tuple, including on ties.
    let mut candidates: Vec<_> = neighbors
        .iter()
        .enumerate()
        .map(|(i, row)| (row.len(), i))
        .collect();
    candidates.sort_unstable();
    let mut seen = vec![false; neighbors.len()];
    let mut clusters = Vec::new();
    while let Some((count, centroid)) = candidates.pop() {
        if seen[centroid] {
            continue;
        }
        let mut members = vec![centroid];
        seen[centroid] = true;
        if count > 1 {
            for &j in &neighbors[centroid] {
                if !seen[j] {
                    seen[j] = true;
                    members.push(j);
                }
            }
            if reordering {
                let mut affected = vec![false; neighbors.len()];
                for &p in &members {
                    for &j in &neighbors[p] {
                        affected[j] = !seen[j];
                    }
                }
                for (count, i) in &mut candidates {
                    if affected[*i] {
                        neighbors[*i].retain(|&j| !seen[j]);
                        *count = neighbors[*i].len();
                    }
                }
                candidates.sort_unstable();
            }
        }
        clusters.push(Cluster { centroid, members });
    }
    clusters
}
