//! Molecular fingerprint similarity, neighbor search, and Butina clustering (M3-06).
mod butina;
mod metrics;
mod search;

pub use butina::*;
pub use metrics::*;
pub use search::*;

fn invalid(message: &str) -> crate::ChemError {
    crate::ChemError::ValidationFailed {
        message: message.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BitVector, ChemResult, CountVector};
    use SimilarityMetric::*;

    #[test]
    fn sparse_counts_use_minima_and_euclidean_norms() -> ChemResult<()> {
        let a = CountVector::from_counts([(0, 3), (4, 1), (u64::MAX, 2)].into());
        let b = CountVector::from_counts([(1, 7), (4, 4), (u64::MAX, 1)].into());
        assert_eq!(tanimoto_similarity(&a, &b)?, 2.0 / 16.0);
        assert_eq!(dice_similarity(&a, &b)?, 4.0 / 18.0);
        assert_eq!(tversky_similarity(&a, &b, 1.0, 0.0)?, 2.0 / 6.0);
        assert_eq!(sokal_similarity(&a, &b)?, 2.0 / 30.0);
        assert_eq!(mcconnaughey_similarity(&a, &b)?, -0.5);
        assert_eq!(
            cosine_similarity(&a, &b)?,
            6.0 / (14_f64.sqrt() * 66_f64.sqrt())
        );
        let large = CountVector::from_counts([(0, u32::MAX)].into());
        assert_eq!(cosine_similarity(&large, &large)?, 1.0);
        Ok(())
    }

    #[test]
    fn binary_counts_and_bit_metrics_agree() -> ChemResult<()> {
        let sets = [vec![], vec![2], vec![1, 2], vec![3, 5]];
        for left in &sets {
            for right in &sets {
                let bits = |v: &Vec<usize>| BitVector::from_on_bits(8, v.iter().copied());
                let counts = |v: &Vec<usize>| {
                    CountVector::from_counts(v.iter().map(|&i| (i as u64, 1)).collect())
                };
                for m in [
                    Tanimoto,
                    Dice,
                    Tversky {
                        alpha: 0.0,
                        beta: 0.0,
                    },
                    Cosine,
                    Sokal,
                    McConnaughey,
                ] {
                    let score = similarity(&bits(left), &bits(right), m)?;
                    assert!((score - similarity(&counts(left), &counts(right), m)?).abs() < 1e-14);
                    if left.is_empty() || right.is_empty() {
                        assert_eq!(score, 0.0);
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn directed_matrices_and_empty_diagonal() -> ChemResult<()> {
        let fps = [
            BitVector::from_on_bits(8, [0]),
            BitVector::from_on_bits(8, [0, 1]),
            BitVector::new(8),
        ];
        let metric = Tversky {
            alpha: 1.0,
            beta: 0.0,
        };
        assert_eq!(
            pairwise_similarity_matrix(&fps, metric)?,
            [[1.0, 1.0, 0.0], [0.5, 1.0, 0.0], [0.0; 3]]
        );
        assert_eq!(
            pairwise_distance_matrix(&fps, metric)?,
            [[0.0, 0.0, 1.0], [0.5, 0.0, 1.0], [1.0, 1.0, 0.0]]
        );
        assert_eq!(condensed_distance_matrix(&fps, metric)?, [0.5, 1.0, 1.0]);
        assert_eq!(distance(&fps[2], &fps[2], metric)?, 1.0);
        Ok(())
    }

    #[test]
    fn validation_precedes_truncation_and_empty_results() {
        let query = BitVector::new(8);
        for weight in [-1.0, f64::INFINITY, f64::NAN] {
            for (alpha, beta) in [(weight, 0.0), (0.0, weight)] {
                let metric = Tversky { alpha, beta };
                assert!(bulk_similarity(&query, &[], metric).is_err());
                assert!(condensed_distance_matrix(std::slice::from_ref(&query), metric).is_err());
                assert!(pairwise_similarity_matrix::<CountVector>(&[], metric).is_err());
                assert!(pairwise_distance_matrix::<BitVector>(&[], metric).is_err());
                assert!(butina_cluster::<BitVector>(&[], 0.2, metric).is_err());
            }
            assert!(butina_cluster_distance_matrix(0, &[], &ButinaOptions::new(weight)).is_err());
        }
        assert!(threshold_neighbors(&query, &[], f64::NAN, Tanimoto).is_err());
        let targets = [BitVector::new(8), BitVector::new(64)];
        assert!(top_k_neighbors(&query, &targets, 0, Tanimoto).is_err());
        assert!(condensed_distance_matrix(&targets, Tanimoto).is_err());
        let opts = ButinaOptions::new(0.0);
        assert!(butina_cluster_distance_matrix(usize::MAX, &[], &opts).is_err());
        assert!(butina_cluster_distance_matrix(2, &[f64::NAN], &opts).is_err());
        assert!(butina_cluster_square_distance_matrix(&[vec![]], &opts).is_err());
        assert!(butina_cluster_square_distance_matrix(&[vec![f64::INFINITY]], &opts).is_err());
    }

    #[test]
    fn square_matrix_uses_actual_diagonal_and_directed_rows() -> ChemResult<()> {
        let rows = [
            vec![0.0, 0.0, 1.0],
            vec![1.0, 1.0, 0.0],
            vec![1.0, 1.0, 0.0],
        ];
        for reorder in [false, true] {
            let clusters = butina_cluster_square_distance_matrix(
                &rows,
                &ButinaOptions::new(0.0).with_reordering(reorder),
            )?;
            assert_eq!(clusters[0].members, [0, 1]);
            assert_eq!(clusters[0].len(), 2);
            assert!(!clusters[0].is_empty());
            assert_eq!(clusters[1].members, [2]);
            assert!(clusters[1].is_singleton());
        }
        Ok(())
    }
}
