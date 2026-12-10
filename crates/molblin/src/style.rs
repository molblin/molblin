//! Chemical drawing metrics (FR-5.1.1.1) and embedded publication styles (FR-5.1.2.1).

use std::collections::HashMap;
use std::fmt;
use std::sync::OnceLock;

use serde::{Deserialize, Serialize};

use crate::error::{ChemError, ChemResult};

const STYLES_JSON: &str = include_str!("../data/styles.json");

/// Built-in drawing styles identified by publication name.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
pub enum StylePreset {
    #[default]
    AcsDocument1996,
    Rsc,
    Wiley,
    Nature,
}

impl StylePreset {
    pub const ALL: [Self; 4] = [Self::AcsDocument1996, Self::Rsc, Self::Wiley, Self::Nature];

    pub const fn name(self) -> &'static str {
        match self {
            Self::AcsDocument1996 => "ACS Document 1996",
            Self::Rsc => "RSC",
            Self::Wiley => "Wiley",
            Self::Nature => "Nature",
        }
    }

    pub fn style_sheet(self) -> &'static StyleSheet {
        preset_style(self)
    }
}

impl fmt::Display for StylePreset {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// Typographic metrics in points, with an ordered list of fallback families.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FontSpec {
    pub family: String,
    #[serde(default)]
    pub fallback_families: Vec<String>,
    pub size_pt: f64,
    #[serde(default)]
    pub bold: bool,
    #[serde(default)]
    pub italic: bool,
    #[serde(default = "default_line_spacing")]
    pub line_spacing: f64,
}

fn default_line_spacing() -> f64 {
    1.2
}

fn validation_error(message: impl Into<String>) -> ChemError {
    ChemError::ValidationFailed {
        message: message.into(),
    }
}

fn validate_positive(field: &str, value: f64) -> ChemResult<()> {
    if !value.is_finite() || value <= 0.0 {
        return Err(validation_error(format!(
            "{field} must be finite and positive"
        )));
    }
    Ok(())
}

impl FontSpec {
    pub fn validate(&self) -> ChemResult<()> {
        if self.family.trim().is_empty() {
            return Err(validation_error("font family must not be blank"));
        }
        if self
            .fallback_families
            .iter()
            .any(|family| family.trim().is_empty())
        {
            return Err(validation_error("fallback font families must not be blank"));
        }
        validate_positive("size_pt", self.size_pt)?;
        validate_positive("line_spacing", self.line_spacing)
    }
}

/// An sRGB color with an 8-bit alpha channel (255 is opaque).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct ColorRgba {
    pub r: u8,
    pub g: u8,
    pub b: u8,
    pub a: u8,
}

impl ColorRgba {
    pub const fn rgb(r: u8, g: u8, b: u8) -> Self {
        Self::rgba(r, g, b, 255)
    }

    pub const fn rgba(r: u8, g: u8, b: u8, a: u8) -> Self {
        Self { r, g, b, a }
    }
}

/// Physical drawing metrics and fonts shared by layout and depiction.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StyleSheet {
    pub name: String,
    #[serde(default)]
    pub preset: Option<StylePreset>,
    pub fixed_bond_length_pt: f64,
    pub chain_angle_deg: f64,
    pub bond_spacing_ratio: f64,
    pub line_width_pt: f64,
    pub bold_width_pt: f64,
    pub hash_spacing_pt: f64,
    pub margin_width_pt: f64,
    pub atom_label_font: FontSpec,
    pub caption_font: FontSpec,
    pub stereo_label_font: FontSpec,
}

impl Default for StyleSheet {
    fn default() -> Self {
        default_style().clone()
    }
}

impl StyleSheet {
    pub fn to_json_pretty(&self) -> ChemResult<String> {
        self.validate()?;
        serde_json::to_string_pretty(self).map_err(|error| validation_error(error.to_string()))
    }

    pub fn from_json(json: &str) -> ChemResult<Self> {
        let sheet: Self =
            serde_json::from_str(json).map_err(|error| validation_error(error.to_string()))?;
        sheet.validate()?;
        Ok(sheet)
    }

    pub fn validate(&self) -> ChemResult<()> {
        if self.name.trim().is_empty() {
            return Err(validation_error("style name must not be blank"));
        }
        validate_positive("fixed_bond_length_pt", self.fixed_bond_length_pt)?;
        validate_positive("line_width_pt", self.line_width_pt)?;
        validate_positive("bold_width_pt", self.bold_width_pt)?;
        validate_positive("hash_spacing_pt", self.hash_spacing_pt)?;
        if !self.margin_width_pt.is_finite() || self.margin_width_pt < 0.0 {
            return Err(validation_error(
                "margin_width_pt must be finite and nonnegative",
            ));
        }
        if !(self.chain_angle_deg > 0.0 && self.chain_angle_deg < 180.0) {
            return Err(validation_error(
                "chain_angle_deg must be strictly between 0 and 180",
            ));
        }
        if !(self.bond_spacing_ratio > 0.0 && self.bond_spacing_ratio < 1.0) {
            return Err(validation_error(
                "bond_spacing_ratio must be strictly between 0 and 1",
            ));
        }
        if self.bold_width_pt < self.line_width_pt {
            return Err(validation_error(
                "bold_width_pt must be at least line_width_pt",
            ));
        }
        self.atom_label_font.validate()?;
        self.caption_font.validate()?;
        self.stereo_label_font.validate()
    }

    pub fn bond_spacing_pt(&self) -> f64 {
        self.fixed_bond_length_pt * self.bond_spacing_ratio
    }

    pub fn scale_factor_to(&self, target: &StyleSheet) -> f64 {
        target.fixed_bond_length_pt / self.fixed_bond_length_pt
    }
}

struct StyleRegistry {
    sheets: Vec<StyleSheet>,
    by_preset: HashMap<StylePreset, usize>,
}

fn data_error(message: impl Into<String>) -> ChemError {
    ChemError::EmbeddedDataError {
        dataset: "styles".into(),
        message: message.into(),
    }
}

impl StyleRegistry {
    fn parse(json: &str) -> ChemResult<Self> {
        let sheets: Vec<StyleSheet> =
            serde_json::from_str(json).map_err(|error| data_error(error.to_string()))?;
        let mut by_preset = HashMap::new();
        for (index, sheet) in sheets.iter().enumerate() {
            sheet
                .validate()
                .map_err(|error| data_error(format!("{}: {error}", sheet.name)))?;
            let preset = sheet
                .preset
                .ok_or_else(|| data_error(format!("{} has no preset", sheet.name)))?;
            if by_preset.insert(preset, index).is_some() {
                return Err(data_error(format!("duplicate preset {preset}")));
            }
            if sheet.name != preset.name() {
                return Err(data_error(format!(
                    "expected name {preset:?} ({preset}), found {:?}",
                    sheet.name
                )));
            }
        }
        for preset in StylePreset::ALL {
            if !by_preset.contains_key(&preset) {
                return Err(data_error(format!("missing preset {preset}")));
            }
        }
        Ok(Self { sheets, by_preset })
    }
}

fn registry() -> &'static StyleRegistry {
    static REGISTRY: OnceLock<StyleRegistry> = OnceLock::new();
    REGISTRY.get_or_init(|| {
        StyleRegistry::parse(STYLES_JSON).expect("valid embedded publication styles")
    })
}

/// The validated, embedded journal styles in publication registry order.
pub fn builtin_styles() -> &'static [StyleSheet] {
    &registry().sheets
}

pub fn preset_style(preset: StylePreset) -> &'static StyleSheet {
    let registry = registry();
    &registry.sheets[registry.by_preset[&preset]]
}

/// Look up a journal name, ignoring surrounding whitespace and ASCII case.
pub fn style_by_name(name: &str) -> Option<&'static StyleSheet> {
    let name = name.trim();
    builtin_styles()
        .iter()
        .find(|sheet| sheet.name.eq_ignore_ascii_case(name))
}

pub fn default_style() -> &'static StyleSheet {
    preset_style(StylePreset::AcsDocument1996)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::{Value, json};

    #[test]
    fn journal_presets_match_published_metrics_and_fonts() {
        // FR-5.1.1.1 and FR-5.1.2.1
        use StylePreset::*;
        let cases = [
            (
                AcsDocument1996,
                "ACS Document 1996",
                [14.4, 0.6, 2.0, 2.5, 1.6],
                "Arial",
                "Helvetica",
                10.0,
                8.0,
            ),
            (
                Rsc,
                "RSC",
                [12.2, 0.6, 1.6, 2.0, 1.2],
                "Arial",
                "Helvetica",
                8.0,
                7.0,
            ),
            (
                Wiley,
                "Wiley",
                [17.0, 0.7, 2.0, 2.5, 1.8],
                "Arial",
                "Helvetica",
                10.0,
                8.0,
            ),
            (
                Nature,
                "Nature",
                [12.0, 0.5, 1.6, 2.0, 1.2],
                "Helvetica",
                "Arial",
                7.0,
                6.0,
            ),
        ];
        for (preset, name, metrics, family, fallback, size, stereo_size) in cases {
            let sheet = preset.style_sheet();
            assert_eq!(sheet.validate(), Ok(()));
            assert_eq!(sheet.name, name);
            assert_eq!(preset.name(), name);
            assert_eq!(preset.to_string(), name);
            assert_eq!(sheet.preset, Some(preset));
            assert_eq!(
                [
                    sheet.fixed_bond_length_pt,
                    sheet.line_width_pt,
                    sheet.bold_width_pt,
                    sheet.hash_spacing_pt,
                    sheet.margin_width_pt
                ],
                metrics
            );
            assert_eq!(sheet.chain_angle_deg, 120.0);
            assert_eq!(sheet.bond_spacing_ratio, 0.18);
            for (font, size, italic) in [
                (&sheet.atom_label_font, size, false),
                (&sheet.caption_font, size, false),
                (&sheet.stereo_label_font, stereo_size, true),
            ] {
                assert_eq!(font.family, family);
                assert_eq!(font.fallback_families, [fallback, "sans-serif"]);
                assert_eq!(font.size_pt, size);
                assert!(!font.bold);
                assert_eq!(font.italic, italic);
                assert_eq!(font.line_spacing, 1.2);
            }
        }
    }

    #[test]
    fn defaults_and_lookup_share_the_registered_presets() {
        let acs = StylePreset::AcsDocument1996;
        assert_eq!(StylePreset::default(), acs);
        assert!(std::ptr::eq(default_style(), acs.style_sheet()));
        assert_eq!(&StyleSheet::default(), default_style());

        let sheets = builtin_styles();
        assert_eq!(sheets.len(), 4);
        for preset in StylePreset::ALL {
            let sheet = preset_style(preset);
            assert!(sheets.iter().any(|s| std::ptr::eq(s, sheet)));
            assert!(std::ptr::eq(preset.style_sheet(), sheet));
            assert_eq!(style_by_name(preset.name()), Some(sheet));
            assert_eq!(
                style_by_name(&format!("  {}\t", preset.name().to_ascii_lowercase())),
                Some(sheet)
            );
        }
        assert!(style_by_name("unknown").is_none());
    }

    #[test]
    fn bond_spacing_and_scale_follow_fixed_bond_length() {
        let acs = default_style();
        assert!((acs.bond_spacing_pt() - 2.592).abs() < 1e-12);
        assert_eq!(
            acs.scale_factor_to(StylePreset::Rsc.style_sheet()),
            12.2 / 14.4
        );
        assert_eq!(acs.scale_factor_to(acs), 1.0);
    }

    #[test]
    fn built_in_and_custom_styles_round_trip_through_json() {
        // FR-5.1.3.2
        let mut custom = StyleSheet {
            name: "Lab".into(),
            preset: None,
            ..StyleSheet::default()
        };
        custom.caption_font.bold = true;
        custom.fixed_bond_length_pt = 20.0;
        for sheet in builtin_styles().iter().chain([&custom]) {
            let json = sheet.to_json_pretty().unwrap();
            assert_eq!(json, serde_json::to_string_pretty(sheet).unwrap());
            assert_eq!(&StyleSheet::from_json(&json).unwrap(), sheet);
        }
        let mut minimal = serde_json::to_value(&custom).unwrap();
        let fields = minimal.as_object_mut().unwrap();
        fields.remove("preset");
        fields.insert(
            "atom_label_font".into(),
            json!({"family":"Lab Sans", "size_pt":9}),
        );
        let restored: StyleSheet = serde_json::from_value(minimal).unwrap();
        assert_eq!(restored.preset, None);
        assert_eq!(
            restored.atom_label_font,
            FontSpec {
                family: "Lab Sans".into(),
                size_pt: 9.0,
                fallback_families: vec![],
                bold: false,
                italic: false,
                line_spacing: 1.2
            }
        );
    }

    fn assert_invalid(edit: impl FnOnce(&mut StyleSheet)) {
        let mut sheet = StyleSheet::default();
        edit(&mut sheet);
        assert!(
            matches!(sheet.validate(), Err(ChemError::ValidationFailed { .. })),
            "{sheet:?}"
        );
    }

    #[test]
    fn style_sheet_json_rejects_malformed_input_and_invalid_metrics() {
        // FR-5.1.3.2
        let invalid = StyleSheet {
            line_width_pt: -1.0,
            ..StyleSheet::default()
        };
        assert!(matches!(
            invalid.to_json_pretty(),
            Err(ChemError::ValidationFailed { .. })
        ));
        let invalid_json = serde_json::to_string(&invalid).unwrap();
        for input in ["{", "{}", &invalid_json] {
            assert!(matches!(
                StyleSheet::from_json(input),
                Err(ChemError::ValidationFailed { .. })
            ));
        }
    }

    #[test]
    fn metrics_enforce_finite_values_and_their_bounds() {
        for value in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert_invalid(|s| s.fixed_bond_length_pt = value);
            assert_invalid(|s| s.line_width_pt = value);
            assert_invalid(|s| s.bold_width_pt = value);
            assert_invalid(|s| s.hash_spacing_pt = value);
        }
        for value in [-1.0, 0.0, 180.0, 181.0, f64::NAN, f64::INFINITY] {
            assert_invalid(|s| s.chain_angle_deg = value);
        }
        for value in [-1.0, 0.0, 1.0, 1.1, f64::NAN, f64::INFINITY] {
            assert_invalid(|s| s.bond_spacing_ratio = value);
        }
        for value in [-1.0, f64::NAN, f64::INFINITY] {
            assert_invalid(|s| s.margin_width_pt = value);
        }
        assert_invalid(|s| s.bold_width_pt = s.line_width_pt / 2.0);
        let mut valid = StyleSheet {
            margin_width_pt: 0.0,
            ..StyleSheet::default()
        };
        valid.bold_width_pt = valid.line_width_pt;
        assert_eq!(valid.validate(), Ok(()));
    }

    #[test]
    fn names_and_all_three_fonts_are_validated() {
        assert_invalid(|s| s.name = " \t".into());
        assert_invalid(|s| s.atom_label_font.family.clear());
        assert_invalid(|s| s.caption_font.family = " ".into());
        assert_invalid(|s| s.stereo_label_font.fallback_families.push(" \t".into()));
        for value in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert_invalid(|s| s.atom_label_font.size_pt = value);
            assert_invalid(|s| s.caption_font.line_spacing = value);
        }
    }

    #[test]
    fn registry_identifies_corrupted_embedded_styles() {
        fn assert_rejected(json: &str) {
            assert!(
                matches!(StyleRegistry::parse(json), Err(ChemError::EmbeddedDataError { dataset, message }) if dataset == "styles" && !message.is_empty())
            );
        }
        assert_rejected("{");
        assert_rejected("[]");
        let fixture: Vec<Value> = serde_json::from_str(STYLES_JSON).unwrap();
        assert_rejected(&serde_json::to_string(&fixture[1..]).unwrap());
        for (field, invalid) in [
            ("name", json!(" acs document 1996 ")),
            ("preset", fixture[0]["preset"].clone()),
            ("preset", Value::Null),
            ("name", json!("Another journal")),
            ("line_width_pt", json!(-1)),
        ] {
            let mut changed = fixture.clone();
            changed[1][field] = invalid;
            assert_rejected(&serde_json::to_string(&changed).unwrap());
        }
    }
}
