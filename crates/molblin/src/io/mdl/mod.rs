//! In-memory MDL connection table interchange (FR-6.2.1.1, FR-6.2.1.4).

mod rxn;
mod sdf;
mod stereo3d;
mod v2000;
mod v3000;

pub use rxn::*;
pub use sdf::*;

use crate::{BondOrder, ChemResult, Molecule};

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum MdlVersion {
    #[default]
    Auto,
    V2000,
    V3000,
}

pub use super::{IoWarning, IoWarningCode};

#[derive(Clone, Debug)]
pub struct MolImportOptions {
    pub bond_length_pt: f64,
    pub perceive_3d_stereo: bool,
}

impl Default for MolImportOptions {
    fn default() -> Self {
        Self {
            bond_length_pt: 14.4,
            perceive_3d_stereo: true,
        }
    }
}

#[derive(Clone, Debug)]
pub struct MolExportOptions {
    pub version: MdlVersion,
    pub program_name: String,
    pub comment: String,
    pub bond_length_pt: f64,
    pub sup_sgroups: Vec<MdlSupSgroup>,
}

impl Default for MolExportOptions {
    fn default() -> Self {
        Self {
            version: MdlVersion::Auto,
            program_name: "molblin".into(),
            comment: String::new(),
            bond_length_pt: 14.4,
            sup_sgroups: Vec::new(),
        }
    }
}

#[derive(Debug)]
pub struct MolImportResult {
    pub molecule: Molecule,
    pub sup_sgroups: Vec<MdlSupSgroup>,
    pub warnings: Vec<IoWarning>,
    pub detected_version: MdlVersion,
    pub perceived_3d: bool,
}

#[derive(Debug)]
pub struct MolExportResult {
    pub content: String,
    pub warnings: Vec<IoWarning>,
    pub written_version: MdlVersion,
}

fn mol_header(title: &str, options: &MolExportOptions) -> ChemResult<String> {
    if [title, &options.program_name, &options.comment]
        .iter()
        .any(|value| value.contains(['\r', '\n', '\0']))
    {
        return Err(crate::ChemError::FormatError {
            format: "MDL MOL".into(),
            message: "a MOL header contains a line break or NUL".into(),
        });
    }
    let program: String = options
        .program_name
        .chars()
        .take(8)
        .map(|c| {
            if c.is_ascii_graphic() || c == ' ' {
                c
            } else {
                '?'
            }
        })
        .collect();
    Ok(format!(
        "{title}\n  {program:<8}01012600002D\n{}\n",
        options.comment
    ))
}

pub fn import_mol(input: &str, options: &MolImportOptions) -> ChemResult<MolImportResult> {
    validate_scale(options.bond_length_pt)?;
    let counts = input.lines().nth(3).unwrap_or_default();
    if counts
        .get(33..39)
        .is_some_and(|version| version.trim() == "V3000")
        || input
            .lines()
            .skip(4)
            .take_while(|line| line.trim_end() != "M  END")
            .any(|line| line.trim_end() == "M  V30 BEGIN CTAB")
    {
        v3000::import_mol_v3000(input, options)
    } else {
        v2000::import_mol_v2000(input, options)
    }
}

fn requires_v3000(molecule: &Molecule, options: &MolExportOptions) -> bool {
    molecule.atom_count() > 999
        || molecule.bond_count() > 999
        || options.sup_sgroups.len() > 999
        || options
            .sup_sgroups
            .iter()
            .flat_map(|group| &group.attachment_points)
            .any(|p| p.id.len() > 2 || p.id.trim() != p.id || !p.id.is_ascii())
        || !molecule.stereo_groups().is_empty()
        || !molecule.multi_center_bonds().is_empty()
        || molecule
            .atoms()
            .iter()
            .any(|a| a.atom_map > Some(999) || a.is_query())
        || molecule
            .bonds()
            .iter()
            .any(|b| matches!(b.order, BondOrder::Dative | BondOrder::Hydrogen))
}

pub fn export_mol(molecule: &Molecule, options: &MolExportOptions) -> ChemResult<MolExportResult> {
    validate_scale(options.bond_length_pt)?;
    for group in &options.sup_sgroups {
        group.validate(molecule)?;
    }
    match options.version {
        MdlVersion::V3000 => v3000::export_mol_v3000(molecule, options),
        MdlVersion::Auto if requires_v3000(molecule, options) => {
            v3000::export_mol_v3000(molecule, options)
        }
        _ => v2000::export_mol_v2000(molecule, options),
    }
}

#[derive(Clone, Debug, Eq, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct MdlAttachPoint {
    pub atom: usize,
    pub leaving_atom: Option<usize>,
    pub id: String,
}

#[derive(Clone, Debug, Eq, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct MdlSupSgroup {
    pub label: String,
    pub atoms: Vec<usize>,
    pub bonds: Vec<usize>,
    pub attachment_points: Vec<MdlAttachPoint>,
}

impl MdlSupSgroup {
    fn validate(&self, molecule: &Molecule) -> ChemResult<()> {
        let members: std::collections::BTreeSet<_> = self.atoms.iter().copied().collect();
        if members.is_empty()
            || members.len() != self.atoms.len()
            || self.label.trim().is_empty()
            || self.label.contains(['\n', '\r', '\0'])
            || members.iter().any(|&i| molecule.atom(i).is_none())
            || self.bonds.iter().any(|&i| {
                molecule
                    .bond(i)
                    .is_none_or(|b| members.contains(&b.from) == members.contains(&b.to))
            })
            || self.attachment_points.iter().any(|p| {
                !members.contains(&p.atom)
                    || p.id.contains(['\n', '\r', '\0'])
                    || p.leaving_atom.is_some_and(|a| {
                        members.contains(&a) || molecule.bond_between(p.atom, a).is_none()
                    })
            })
        {
            return Err(crate::ChemError::ValidationFailed {
                message: "invalid SUP membership, label, crossing bond, or attachment point".into(),
            });
        }
        Ok(())
    }
}

fn validate_scale(length: f64) -> ChemResult<()> {
    if length.is_finite() && length > 0.0 {
        Ok(())
    } else {
        Err(crate::ChemError::ValidationFailed {
            message: "MDL bond length must be finite and positive".into(),
        })
    }
}

#[cfg(test)]
mod roundtrip_tests {
    use super::*;
    use crate::{Atom, MolBuilder, ReactionBuilder};

    fn ethanol() -> Molecule {
        let mut builder = MolBuilder::new().with_title("ethanol");
        for z in [6, 6, 8] {
            builder.add_element(z).unwrap();
        }
        builder.add_bond_with_order(0, 1, BondOrder::Single);
        builder.add_bond_with_order(1, 2, BondOrder::Single);
        builder.build().unwrap()
    }

    fn sup(id: &str) -> MdlSupSgroup {
        MdlSupSgroup {
            atoms: vec![2],
            bonds: vec![1],
            label: "A \"quoted\" label".into(),
            attachment_points: vec![MdlAttachPoint {
                atom: 2,
                leaving_atom: Some(1),
                id: id.into(),
            }],
        }
    }

    #[test]
    fn sup_identifiers_and_member_order_survive_mol_and_sdf() {
        let molecule = ethanol();
        for (version, id) in [
            (MdlVersion::V2000, "A1"),
            (MdlVersion::V3000, "A \"1\""),
            (MdlVersion::V3000, ""),
        ] {
            let group = sup(id);
            let options = MolExportOptions {
                version,
                sup_sgroups: vec![group.clone()],
                ..Default::default()
            };
            let mol = export_mol(&molecule, &options).unwrap();
            let read = import_mol(&mol.content, &Default::default()).unwrap();
            assert_eq!(read.sup_sgroups, vec![group.clone()]);
            let mut record = SdfExportRecord::new(&read.molecule);
            record.sup_sgroups = read.sup_sgroups;
            record.properties.insert("LOT".into(), "alpha\nbeta".into());
            record.properties.insert("MW".into(), "46".into());
            let sdf = write_sdf(
                &[record],
                &SdfExportOptions {
                    mol: options,
                    include_formula: true,
                    include_exact_mass: true,
                    include_molecular_weight: true,
                },
            )
            .unwrap();
            let restored = parse_sdf(&sdf.content, &Default::default()).unwrap();
            let record = &restored.records[0];
            assert_eq!(record.properties["FORMULA"], "C2H6O");
            assert_eq!(record.properties["MW"], "46");
            assert_eq!(record.properties["LOT"], "alpha\nbeta");
            assert!(record.properties["EXACT_MASS"].parse::<f64>().unwrap() > 46.);
            assert_eq!(record.sup_sgroups, vec![group]);
        }
    }

    #[test]
    fn validates_export_metadata_and_scales() {
        let molecule = ethanol();
        let mut group = sup("1");
        group.atoms.push(99);
        assert!(
            export_mol(
                &molecule,
                &MolExportOptions {
                    sup_sgroups: vec![group],
                    ..Default::default()
                }
            )
            .is_err()
        );
        for bond_length_pt in [0., -1., f64::NAN, f64::INFINITY] {
            assert!(
                export_mol(
                    &molecule,
                    &MolExportOptions {
                        bond_length_pt,
                        ..Default::default()
                    }
                )
                .is_err()
            );
        }
    }

    #[test]
    fn rxn_roundtrip_preserves_roles_maps_and_headers() {
        let mut builder = MolBuilder::new();
        builder.add_atom(Atom::new(6).unwrap().with_atom_map(u32::MAX));
        let mapped = builder.build().unwrap();
        let mut builder = ReactionBuilder::new()
            .with_title("RXN")
            .with_comment("comment");
        builder.add_reactant(mapped);
        builder.add_product(ethanol());
        builder.add_agent(ethanol());
        let reaction = builder.build();
        for version in [MdlVersion::Auto, MdlVersion::V3000, MdlVersion::V2000] {
            let export = export_rxn(
                &reaction,
                &RxnExportOptions {
                    mol: MolExportOptions {
                        version,
                        ..Default::default()
                    },
                },
            )
            .unwrap();
            let imported = import_rxn(&export.content, &Default::default()).unwrap();
            assert_eq!(imported.detected_version, export.written_version);
            let read = imported.reaction;
            assert_eq!(read.title(), Some("RXN"));
            assert_eq!(read.comment(), Some("comment"));
            assert_eq!(read.agents().len(), 1);
            assert_eq!(read.products()[0].atom_count(), 3);
            if version == MdlVersion::V2000 {
                assert!(
                    export
                        .warnings
                        .iter()
                        .any(|w| w.code == IoWarningCode::V2000FallbackForced)
                );
            } else {
                assert_eq!(export.written_version, MdlVersion::V3000);
                assert_eq!(read.reactants()[0].atoms()[0].atom_map, Some(u32::MAX));
            }
        }
    }

    #[test]
    fn large_graph_promotes_and_rejects_forced_v2000() {
        let mut builder = MolBuilder::new();
        for i in 0..1200 {
            builder.add_element(6).unwrap();
            if i > 0 {
                builder.add_bond_with_order(i - 1, i, BondOrder::Single);
            }
        }
        let molecule = builder.build().unwrap();
        let export = export_mol(&molecule, &Default::default()).unwrap();
        assert_eq!(export.written_version, MdlVersion::V3000);
        let read = import_mol(&export.content, &Default::default())
            .unwrap()
            .molecule;
        assert_eq!((read.atom_count(), read.bond_count()), (1200, 1199));
        assert!(
            export_mol(
                &molecule,
                &MolExportOptions {
                    version: MdlVersion::V2000,
                    ..Default::default()
                }
            )
            .is_err()
        );
    }

    #[test]
    fn fixed_width_v2000_property_lines_split_after_eight_pairs() {
        let mut builder = MolBuilder::new();
        for _ in 0..9 {
            builder.add_atom(
                Atom::new(6)
                    .unwrap()
                    .with_charge(-1)
                    .with_isotope(13)
                    .with_radical(crate::RadicalState::Monoradical),
            );
        }
        let result = export_mol(&builder.build().unwrap(), &Default::default()).unwrap();
        assert_eq!(result.written_version, MdlVersion::V2000);
        assert_eq!(
            &result.content.lines().nth(1).unwrap()[10..22],
            "01012600002D"
        );
        for (tag, value) in [("CHG", -1), ("ISO", 13), ("RAD", 2)] {
            let prefix = format!("M  {tag}");
            let lines: Vec<_> = result
                .content
                .lines()
                .filter(|line| line.starts_with(&prefix))
                .collect();
            let pairs: String = (1..=8).map(|index| format!("{index:4}{value:4}")).collect();
            assert_eq!(
                lines,
                [
                    format!("{prefix}  8{pairs}"),
                    format!("{prefix}  1   9{value:4}")
                ]
            );
        }
    }

    #[test]
    fn v2000_capacity_counts_unrepresentable_bonds_and_reports_omissions() {
        let options = MolExportOptions {
            version: MdlVersion::V2000,
            ..Default::default()
        };
        let mut builder = MolBuilder::new();
        for i in 0..46 {
            builder.add_element(6).unwrap();
            for j in 0..i {
                builder.add_bond_with_order(i, j, BondOrder::ZeroOrder);
            }
        }
        assert!(export_mol(&builder.build().unwrap(), &options).is_err());
        let mut builder = MolBuilder::new();
        builder.add_element(6).unwrap();
        builder.add_element(6).unwrap();
        builder.add_bond_with_order(0, 1, BondOrder::Quadruple);
        let result = export_mol(&builder.build().unwrap(), &options).unwrap();
        assert!(result.content.lines().nth(3).unwrap().starts_with("  2  0"));
        assert!(result.warnings.iter().any(|w| w.code==IoWarningCode::FeatureOmitted && w.message.contains("Quadruple")));
        assert!(
            result
                .warnings
                .iter()
                .any(|w| w.code == IoWarningCode::V2000FallbackForced)
        );
    }

    #[test]
    fn wrapped_v3000_atom_lists_queries_and_maps_roundtrip() {
        use crate::{AtomKind, AtomList, AtomQuery, GenericAtom, QueryCount};
        let mut builder = MolBuilder::new();
        for kind in [
            AtomKind::Generic(GenericAtom::Metal),
            AtomKind::Generic(GenericAtom::Halogen),
            AtomKind::List(AtomList::new(vec![1, 6], true).unwrap()),
        ] {
            let query = AtomQuery {
                unsaturated: true,
                ring_bond_count: Some(QueryCount::AtLeast(4)),
                substitution_count: Some(QueryCount::Exact(0)),
                ..Default::default()
            };
            builder.add_atom(
                Atom::with_kind(kind)
                    .unwrap()
                    .with_query(query)
                    .with_atom_map(u32::MAX),
            );
        }
        let molecule = builder.build().unwrap();
        let export = export_mol(&molecule, &Default::default()).unwrap();
        assert_eq!(export.written_version, MdlVersion::V3000);
        assert!(export.content.lines().any(|line| line.ends_with('-')));
        assert!(export.content.lines().all(|line| line.len() <= 80));
        let imported = import_mol(&export.content, &Default::default()).unwrap();
        for (a, b) in molecule.atoms().iter().zip(imported.molecule.atoms()) {
            for z in 1..=118 {
                assert_eq!(a.kind.matches_element(z), b.kind.matches_element(z));
            }
            assert_eq!(a.query, b.query);
            assert_eq!(b.atom_map, Some(u32::MAX));
        }
    }
}
