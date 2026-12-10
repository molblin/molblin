//! Pure-Rust chemical graph types and embedded element data.
//!
//! Build a validated, immutable [`Molecule`] with [`MolBuilder`]. Atom and bond
//! indices are dense and local to each molecule. Coordinates are optional and,
//! when present, use physical points.
//!
//! ```
//! use molblin::{BondOrder, ChemResult, MolBuilder};
//!
//! # fn main() -> ChemResult<()> {
//! let mut builder = MolBuilder::new();
//! let carbon = builder.add_element(6)?;
//! let oxygen = builder.add_symbol("O")?;
//! builder.add_bond_with_order(carbon, oxygen, BondOrder::Double);
//! let molecule = builder.build()?;
//! assert_eq!(molecule.neighbors(carbon).next(), Some(oxygen));
//! # Ok(())
//! # }
//! ```

pub mod data;
pub mod depict;
pub mod style;
pub use depict::{
    DepictOptions, DepictTheme, GridCell, GridOptions, HighlightSpec, SceneLayer, ScenePrimitive,
    SceneText, SceneTextSpan, StrokeDash, StrokeStyle, TextAnchor, VectorScene, VerticalScript,
    render_grid_scene, render_grid_svg, render_molecule_scene, render_molecule_svg,
    render_reaction_scene, render_reaction_svg, render_scene_to_svg,
};
#[cfg(feature = "png")]
pub use depict::{
    PngOptions, render_grid_png, render_molecule_png, render_reaction_png, render_scene_to_png,
};
pub use style::{
    ColorRgba, FontSpec, StylePreset, StyleSheet, builtin_styles, default_style, preset_style,
    style_by_name,
};
pub mod error;
pub mod fingerprints;
pub use fingerprints::*;
pub mod geom;
pub mod io;
pub mod layout;
pub use io::{
    IoWarning, IoWarningCode, MdlAttachPoint, MdlSupSgroup, MdlVersion, MolExportOptions,
    MolImportOptions, SmartsExportOptions, SmartsImportOptions, SmilesExportOptions,
    SmilesImportOptions, parse_sdf, write_sdf,
};
pub use layout::{
    BondStereoAssignment, CleanUpOptions, CleanUpScope, DoubleBondTarget, LayoutMetrics,
    LayoutOptions, LayoutResult, LayoutStereoConstraints, TetrahedralTarget, clean_up_2d,
    generate_2d_coordinates,
};
pub mod model;
pub mod molecule;
pub mod reaction;

pub mod alerts;
pub use alerts::{
    AlertCatalog, AlertCatalogKind, AlertMatch, AlertReport, AlertRule, builtin_alert_rules,
    has_alert, screen_alerts, screen_alerts_with_custom, screen_catalog,
};
pub mod aromaticity;
pub mod properties;
pub mod rings;
pub mod similarity;
pub use similarity::*;
pub mod standardize;
pub use standardize::*;
pub mod stereo;
pub mod substructure;
pub use substructure::{SmartsPattern, SubstructureMatch, SubstructureOptions};
pub mod symmetry;
pub mod topology;
pub mod valence;
pub mod validation;

pub use aromaticity::{AromaticityInfo, Kekulization};
pub use properties::descriptors::*;
pub use properties::druglikeness::*;
pub use properties::{ELECTRON_MASS_DA, ElementalAnalysisEntry, FormulaTerm, MolecularProperties};
pub use properties::{crippen::*, tpsa::*};
pub use rings::{Ring, RingId, RingInfo, RingSystem, RingSystemKind};
pub use stereo::{
    AxialAxis, AxialDescriptor, AxialStereo, CyclicRelativeDescriptor, CyclicRelativeStereo,
    DoubleBondDescriptor, DoubleBondStereo, EnhancedStereoGroup, StereoInfo, TetrahedralDescriptor,
    TetrahedralStereo,
};
pub use symmetry::{ComponentSymmetry, SymmetryInfo};
pub use topology::{Component, ComponentId, TopologyInfo};
pub use valence::AtomValence;
pub use validation::{
    Diagnostic, DiagnosticCode, DiagnosticSeverity, DiagnosticTarget, ValidationOptions,
    ValidationProfile, ValidationReport,
};

pub use data::elements::{
    ChargedValences, ElementData, IsotopeData, ResolvedElement, all_elements, element_by_symbol,
    element_by_z, resolve_symbol, validate_isotope,
};
pub use error::{ChemError, ChemResult};
pub use geom::{PointPt, RectPt, Vec2Pt};
pub use model::{
    AromaticityConstraint, Atom, AtomKind, AtomList, AtomQuery, Bond, BondOrder, BondQuery,
    BondStereo, BondTopology, GenericAtom, MAX_FORMAL_CHARGE, MIN_FORMAL_CHARGE, MultiCenterBond,
    MultiCenterKind, QueryCount, RadicalState, StereoGroup, StereoGroupKind,
};
pub use molecule::{MolBuilder, Molecule};
pub use reaction::{Reaction, ReactionBuilder};

/// The version of this crate.
pub const MOLBLIN_VERSION: &str = env!("CARGO_PKG_VERSION");
