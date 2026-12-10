//! In-memory chemical interchange formats.

pub mod mdl;
pub mod smarts;
pub mod smiles;

pub use mdl::*;
pub use smarts::*;
pub use smiles::*;

#[derive(Clone, Copy, Debug, Eq, PartialEq, serde::Serialize)]
pub enum IoWarningCode {
    FeatureOmitted,
    V2000FallbackForced,
    UnsupportedPropertyLine,
    UnsupportedSgroupType,
    InvalidStereoIgnored,
    ThreeDimensionalPerceptionFallback,
}

#[derive(Clone, Debug, Eq, PartialEq, serde::Serialize)]
pub struct IoWarning {
    pub code: IoWarningCode,
    pub message: String,
}
