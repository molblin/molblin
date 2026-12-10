//! Multi-record structure-data files and named properties (FR-6.2.1.3).
use super::MdlSupSgroup;
use super::{IoWarning, MdlVersion, MolExportOptions, MolImportOptions, export_mol, import_mol};
use crate::{ChemError, ChemResult, Molecule};
use std::collections::BTreeMap;
pub use {export_sdf as write_sdf, import_sdf as parse_sdf};

#[derive(Debug)]
pub struct SdfRecord {
    pub molecule: Molecule,
    pub properties: BTreeMap<String, String>,
    pub sup_sgroups: Vec<MdlSupSgroup>,
    pub warnings: Vec<IoWarning>,
    pub detected_version: MdlVersion,
    pub perceived_3d: bool,
}

#[derive(Clone, Debug)]
pub struct SdfExportRecord<'a> {
    pub molecule: &'a Molecule,
    pub properties: BTreeMap<String, String>,
    pub sup_sgroups: Vec<MdlSupSgroup>,
}

impl<'a> SdfExportRecord<'a> {
    pub fn new(molecule: &'a Molecule) -> Self {
        Self {
            molecule,
            properties: BTreeMap::new(),
            sup_sgroups: Vec::new(),
        }
    }
}
impl<'a> From<&'a SdfRecord> for SdfExportRecord<'a> {
    fn from(record: &'a SdfRecord) -> Self {
        Self {
            molecule: &record.molecule,
            properties: record.properties.clone(),
            sup_sgroups: record.sup_sgroups.clone(),
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct SdfImportOptions {
    pub mol: MolImportOptions,
}

#[derive(Clone, Debug, Default)]
pub struct SdfExportOptions {
    pub mol: MolExportOptions,
    pub include_formula: bool,
    pub include_exact_mass: bool,
    pub include_molecular_weight: bool,
}

#[derive(Debug)]
pub struct SdfImportResult {
    pub records: Vec<SdfRecord>,
}

#[derive(Debug)]
pub struct SdfExportResult {
    pub content: String,
    pub warnings: Vec<IoWarning>,
    pub record_versions: Vec<MdlVersion>,
}

fn malformed(message: &str) -> ChemError {
    ChemError::ParseError {
        format: "SDF".into(),
        message: message.into(),
    }
}

fn parse_record(record: &str) -> ChemResult<(&str, Vec<SdfDataField>)> {
    // Skip the three free-text header lines before looking for the CTAB terminator.
    let mut offset = 0;
    let end = record
        .split_inclusive('\n')
        .enumerate()
        .find_map(|(i, line)| {
            offset += line.len();
            (i >= 4 && line.trim_end() == "M  END").then_some(offset)
        })
        .ok_or_else(|| malformed("missing M  END in record"))?;
    let (block, data) = record.split_at(end);

    let mut lines = data.lines();
    let mut fields = Vec::new();
    while let Some(header) = lines.next() {
        if header.trim().is_empty() {
            continue;
        }
        let name = header
            .strip_prefix('>')
            .and_then(|rest| rest.split_once('<'))
            .and_then(|(_, rest)| rest.split_once('>'))
            .map(|(name, _)| name)
            .filter(|name| !name.is_empty() && !name.contains('<'))
            .ok_or_else(|| malformed("expected a data item header containing <NAME>"))?;
        let value = lines
            .by_ref()
            .take_while(|line| !line.is_empty())
            .collect::<Vec<_>>()
            .join("\n");
        fields.push(SdfDataField {
            name: name.into(),
            value,
        });
    }
    Ok((block, fields))
}

/// Ordered SDfile fields may repeat a name.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct SdfDataField {
    pub name: String,
    pub value: String,
}

pub fn import_sdf(input: &str, options: &SdfImportOptions) -> ChemResult<SdfImportResult> {
    let records = sdf_records(input)?
        .into_iter()
        .map(|(block, fields)| {
            let mol = import_mol(block, &options.mol)?;
            Ok(SdfRecord {
                molecule: mol.molecule,
                warnings: mol.warnings,
                properties: fields.into_iter().map(|f| (f.name, f.value)).collect(),
                sup_sgroups: mol.sup_sgroups,
                detected_version: mol.detected_version,
                perceived_3d: mol.perceived_3d,
            })
        })
        .collect::<ChemResult<_>>()?;
    Ok(SdfImportResult { records })
}

/// Split an SDfile into connection tables and their ordered data fields.
pub fn sdf_records(input: &str) -> ChemResult<Vec<(&str, Vec<SdfDataField>)>> {
    let mut records = Vec::new();
    let mut start = 0;
    let mut end = 0;
    for line in input.split_inclusive('\n') {
        if line.trim_end() == "$$$$" {
            records.push(parse_record(&input[start..end])?);
            start = end + line.len();
        }
        end += line.len();
    }
    if !input[start..].trim().is_empty() {
        records.push(parse_record(&input[start..])?);
    }
    Ok(records)
}

fn write_field(content: &mut String, name: &str, value: &str) -> ChemResult<()> {
    let value = value.replace("\r\n", "\n");
    if name.is_empty()
        || name.contains(['<', '>', '\n', '\r'])
        || value.contains('\r')
        || (!value.is_empty()
            && value
                .split('\n')
                .any(|line| line.is_empty() || line.trim_end() == "$$$$"))
    {
        return Err(ChemError::FormatError {
            format: "SDF".into(),
            message: format!("unrepresentable SDF data item {name:?}"),
        });
    }
    content.push_str(&format!(">  <{name}>\n{value}\n\n"));
    Ok(())
}

pub fn export_sdf(
    records: &[SdfExportRecord<'_>],
    options: &SdfExportOptions,
) -> ChemResult<SdfExportResult> {
    let mut result = SdfExportResult {
        content: String::new(),
        warnings: Vec::new(),
        record_versions: Vec::new(),
    };
    for record in records {
        let mol = export_mol(
            record.molecule,
            &MolExportOptions {
                sup_sgroups: record.sup_sgroups.clone(),
                ..options.mol.clone()
            },
        )?;
        let fields = record
            .properties
            .iter()
            .map(|(k, v)| SdfDataField {
                name: k.clone(),
                value: v.clone(),
            })
            .collect::<Vec<_>>();
        append_sdf_record(&mut result, mol, &fields, options, || {
            record.molecule.formula_properties()
        })?;
    }
    Ok(result)
}

/// Append one encoded connection table, calculated properties and ordered SD fields.
pub fn append_sdf_record(
    result: &mut SdfExportResult,
    mol: super::MolExportResult,
    fields: &[SdfDataField],
    options: &SdfExportOptions,
    properties: impl FnOnce() -> crate::MolecularProperties,
) -> ChemResult<()> {
    if mol.content.lines().any(|line| line.trim_end() == "$$$$") {
        return Err(ChemError::FormatError {
            format: "SDF".into(),
            message: "MOL block contains an SDF record delimiter".into(),
        });
    }
    result.content.push_str(&mol.content);
    result.warnings.extend(mol.warnings);
    result.record_versions.push(mol.written_version);
    let missing = |name| !fields.iter().any(|f| f.name == name);
    let formula = options.include_formula && missing("FORMULA");
    let exact = options.include_exact_mass && missing("EXACT_MASS");
    let weight = options.include_molecular_weight && missing("MW");
    if formula || exact || weight {
        let props = properties();
        if formula {
            write_field(&mut result.content, "FORMULA", &props.formula)?;
        }
        if exact && let Some(mass) = props.exact_mass {
            write_field(&mut result.content, "EXACT_MASS", &mass.to_string())?;
        }
        if weight && let Some(mass) = props.molecular_weight {
            write_field(&mut result.content, "MW", &mass.to_string())?;
        }
    }
    for field in fields {
        write_field(&mut result.content, &field.name, &field.value)?;
    }
    result.content.push_str("$$$$\n");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::MolBuilder;

    #[test]
    fn validates_record_and_field_boundaries() {
        assert!(
            import_sdf(" \n", &Default::default())
                .unwrap()
                .records
                .is_empty()
        );
        assert!(import_sdf("$$$$\n", &Default::default()).is_err());
        let molecule = MolBuilder::new().build().unwrap();
        let mol = export_mol(&molecule, &Default::default()).unwrap().content;
        assert!(import_sdf(&(mol + ">  <unclosed\n"), &Default::default()).is_err());
        let delimiter = molecule.to_builder().with_title("$$$$").build().unwrap();
        assert!(export_sdf(&[SdfExportRecord::new(&delimiter)], &Default::default()).is_err());
        for (name, value) in [("A>B", "ok"), ("N", "a\n\nb"), ("N", "x\n$$$$")] {
            assert!(write_field(&mut String::new(), name, value).is_err());
        }
    }

    #[test]
    fn multiline_fields_and_computed_overrides_are_local_to_each_record() {
        let molecule = MolBuilder::new().with_title("sample").build().unwrap();
        let mut custom = SdfExportRecord::new(&molecule);
        custom.properties.insert("MW".into(), "custom".into());
        custom
            .properties
            .insert("note".into(), "line one\nline two".into());
        let options = SdfExportOptions {
            include_formula: true,
            include_exact_mass: true,
            include_molecular_weight: true,
            ..Default::default()
        };
        let exported = export_sdf(&[custom, SdfExportRecord::new(&molecule)], &options).unwrap();
        assert_eq!(exported.record_versions, [MdlVersion::V2000; 2]);
        let input = exported.content.replace('\n', "\r\n") + "  \r\n";
        let restored = import_sdf(&input, &Default::default()).unwrap();
        assert_eq!(restored.records.len(), 2);
        assert_eq!(restored.records[0].properties["MW"], "custom");
        assert_eq!(restored.records[0].properties["note"], "line one\nline two");
        assert_eq!(restored.records[1].properties["MW"], "0");
        assert_eq!(restored.records[0].molecule.title(), Some("sample"));
    }
}
