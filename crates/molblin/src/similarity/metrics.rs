use super::invalid;
use crate::{BitVector, ChemResult, CountVector};
use serde::{Deserialize, Serialize};
use std::cmp::Ordering;

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SimilarityMetric {
    Tanimoto,
    Dice,
    Tversky {
        alpha: f64,
        beta: f64,
    },
    Cosine,
    Sokal,
    #[serde(rename = "mcconnaughey")]
    McConnaughey,
}

impl SimilarityMetric {
    pub(super) fn validate(self) -> ChemResult<()> {
        if let Self::Tversky { alpha, beta } = self
            && (!alpha.is_finite() || !beta.is_finite() || alpha < 0.0 || beta < 0.0)
        {
            return Err(invalid("Tversky weights must be finite and nonnegative"));
        }
        Ok(())
    }

    fn overlap_score(self, a: f64, b: f64, c: f64) -> f64 {
        let (num, den) = match self {
            Self::Tanimoto => (c, a + b - c),
            Self::Dice => (2.0 * c, a + b),
            Self::Tversky { alpha, beta } => (c, alpha * (a - c) + beta * (b - c) + c),
            Self::Cosine => (c, (a * b).sqrt()),
            Self::Sokal => (c, 2.0 * (a + b) - 3.0 * c),
            Self::McConnaughey => (c * (a + b) - a * b, a * b),
        };
        ratio(num, den)
    }
}

fn ratio(num: f64, den: f64) -> f64 {
    if den == 0.0 { 0.0 } else { num / den }
}

pub trait FingerprintSimilarity {
    fn similarity(&self, other: &Self, metric: SimilarityMetric) -> ChemResult<f64>;
    fn distance(&self, other: &Self, metric: SimilarityMetric) -> ChemResult<f64> {
        Ok(1.0 - self.similarity(other, metric)?)
    }
}

impl FingerprintSimilarity for BitVector {
    fn similarity(&self, other: &Self, metric: SimilarityMetric) -> ChemResult<f64> {
        metric.validate()?;
        let overlap = self.and_count(other)?;
        Ok(metric.overlap_score(
            self.num_on_bits() as f64,
            other.num_on_bits() as f64,
            overlap as f64,
        ))
    }
}

impl FingerprintSimilarity for CountVector {
    fn similarity(&self, other: &Self, metric: SimilarityMetric) -> ChemResult<f64> {
        metric.validate()?;
        let left = self.nonzero_elements();
        let right = other.nonzero_elements();
        let mut xs = left.iter();
        let mut ys = right.iter();
        let (mut x, mut y) = (xs.next(), ys.next());
        let mut overlap = 0.0;
        let mut dot = 0.0;
        while let (Some((i, &a)), Some((j, &b))) = (x, y) {
            match i.cmp(j) {
                Ordering::Less => x = xs.next(),
                Ordering::Greater => y = ys.next(),
                Ordering::Equal => {
                    overlap += f64::from(a.min(b));
                    dot += f64::from(a) * f64::from(b);
                    x = xs.next();
                    y = ys.next();
                }
            }
        }
        if metric == SimilarityMetric::Cosine {
            let norm = |fp: &CountVector| {
                fp.nonzero_elements()
                    .values()
                    .map(|&v| f64::from(v).powi(2))
                    .sum::<f64>()
                    .sqrt()
            };
            Ok(ratio(dot, norm(self) * norm(other)))
        } else {
            let sum =
                |fp: &CountVector| fp.nonzero_elements().values().map(|&v| f64::from(v)).sum();
            Ok(metric.overlap_score(sum(self), sum(other), overlap))
        }
    }
}

pub fn similarity<F: FingerprintSimilarity>(
    a: &F,
    b: &F,
    metric: SimilarityMetric,
) -> ChemResult<f64> {
    a.similarity(b, metric)
}

pub fn distance<F: FingerprintSimilarity>(
    a: &F,
    b: &F,
    metric: SimilarityMetric,
) -> ChemResult<f64> {
    a.distance(b, metric)
}

pub fn tversky_similarity<F: FingerprintSimilarity>(
    a: &F,
    b: &F,
    alpha: f64,
    beta: f64,
) -> ChemResult<f64> {
    a.similarity(b, SimilarityMetric::Tversky { alpha, beta })
}

pub fn tanimoto_similarity<F: FingerprintSimilarity>(a: &F, b: &F) -> ChemResult<f64> {
    a.similarity(b, SimilarityMetric::Tanimoto)
}

pub fn dice_similarity<F: FingerprintSimilarity>(a: &F, b: &F) -> ChemResult<f64> {
    a.similarity(b, SimilarityMetric::Dice)
}

pub fn cosine_similarity<F: FingerprintSimilarity>(a: &F, b: &F) -> ChemResult<f64> {
    a.similarity(b, SimilarityMetric::Cosine)
}

pub fn sokal_similarity<F: FingerprintSimilarity>(a: &F, b: &F) -> ChemResult<f64> {
    a.similarity(b, SimilarityMetric::Sokal)
}

pub fn mcconnaughey_similarity<F: FingerprintSimilarity>(a: &F, b: &F) -> ChemResult<f64> {
    a.similarity(b, SimilarityMetric::McConnaughey)
}
