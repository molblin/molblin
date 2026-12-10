use super::fp::{FingerprintOptions, Kind};
use crate::{
    Result,
    input::{self, InputFormat},
    output::Meta,
};
use clap::{Args, ValueEnum};
use molblin::{BitVector, SimilarityMetric};
use serde_json::{Value, json};
use std::{cmp::Ordering, collections::BinaryHeap};

#[derive(Clone, Copy, ValueEnum)]
pub enum Metric {
    Tanimoto,
    Dice,
    Tversky,
    Cosine,
    Sokal,
    Mcconnaughey,
}
#[derive(Args)]
pub struct SearchOptions {
    #[arg(long, default_value = "ecfp4")]
    pub fp: Kind,
    #[command(flatten)]
    pub fingerprint: FingerprintOptions,
    #[arg(long, default_value = "tanimoto")]
    pub metric: Metric,
    #[arg(long,default_value="0.5",value_parser=nonnegative)]
    pub alpha: f64,
    #[arg(long,default_value="0.5",value_parser=nonnegative)]
    pub beta: f64,
}
pub fn nonnegative(s: &str) -> std::result::Result<f64, String> {
    s.parse::<f64>()
        .ok()
        .filter(|n| n.is_finite() && *n >= 0.)
        .ok_or_else(|| "expected a finite nonnegative value".into())
}
impl SearchOptions {
    pub fn metric(&self) -> SimilarityMetric {
        match self.metric {
            Metric::Tanimoto => SimilarityMetric::Tanimoto,
            Metric::Dice => SimilarityMetric::Dice,
            Metric::Cosine => SimilarityMetric::Cosine,
            Metric::Tversky => SimilarityMetric::Tversky {
                alpha: self.alpha,
                beta: self.beta,
            },
            Metric::Sokal => SimilarityMetric::Sokal,
            Metric::Mcconnaughey => SimilarityMetric::McConnaughey,
        }
    }
    pub fn query(&self, input: &String) -> Result<BitVector> {
        let mut query = None;
        input::visit(std::slice::from_ref(input), InputFormat::Auto, |r| {
            if query.is_some() {
                return Err("expected exactly one query molecule".into());
            }
            query = Some(
                self.fingerprint
                    .fingerprint(self.fp, r.structure?.molecule()?),
            );
            Ok(())
        })?;
        query.ok_or_else(|| "empty query".into())
    }
}
pub struct Hit {
    pub score: f64,
    pub meta: Meta,
}
impl Hit {
    pub fn row(&self) -> Value {
        json!({"similarity":self.score})
    }
}
// The heap root is the worst retained hit. Input index breaks ties.
impl Ord for Hit {
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .score
            .total_cmp(&self.score)
            .then(self.meta.index.cmp(&other.meta.index))
    }
}
impl PartialOrd for Hit {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl PartialEq for Hit {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Hit {}
pub fn retain(hits: &mut BinaryHeap<Hit>, k: usize, hit: Hit) {
    hits.push(hit);
    if hits.len() > k {
        hits.pop();
    }
}
