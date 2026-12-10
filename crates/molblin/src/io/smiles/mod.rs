//! In-memory molecular SMILES interchange (FR-6.2.2.1–4).

mod parser;
mod reaction;
mod writer;

use crate::{BondStereo, LayoutMetrics, Molecule, Vec2Pt};

pub use super::{IoWarning, IoWarningCode};
pub use parser::import_smiles;
pub use reaction::*;
pub use writer::export_smiles;

#[derive(Clone, Debug)]
pub struct SmilesImportOptions {
    /// Geometry metrics for coordinate generation.
    pub metrics: LayoutMetrics,
    /// Generate a 2D stereo depiction. Disable for a connectivity-only import.
    pub generate_2d: bool,
}

impl Default for SmilesImportOptions {
    fn default() -> Self {
        Self {
            metrics: LayoutMetrics::default(),
            generate_2d: true,
        }
    }
}

#[derive(Debug)]
pub struct SmilesImportResult {
    pub molecule: Molecule,
    pub warnings: Vec<IoWarning>,
}

#[derive(Clone, Debug)]
pub struct SmilesExportOptions {
    /// Use canonical traversal and sort disconnected components.
    pub canonical: bool,
    /// Include tetrahedral and double-bond stereochemistry.
    pub isomeric: bool,
    /// Spell aromatic rings with uppercase atoms and integral bond orders.
    pub kekule: bool,
    /// Preserve positive atom-map numbers in bracket notation.
    pub include_atom_maps: bool,
}

impl Default for SmilesExportOptions {
    fn default() -> Self {
        Self {
            canonical: true,
            isomeric: true,
            kekule: false,
            include_atom_maps: true,
        }
    }
}

#[derive(Debug)]
pub struct SmilesExportResult {
    pub smiles: String,
    pub warnings: Vec<IoWarning>,
}

// Signed volume with ligand zero toward the viewer. The virtual fourth arm (H or lone
// pair) is at the origin. T-shaped projections put it behind the wedged ligand.
pub(crate) fn wedge_parity(
    molecule: &Molecule,
    id: usize,
    order: [Option<usize>; 4],
) -> Option<bool> {
    let origin = molecule.atom(id)?.position?;
    let mut arms = [Vec2Pt::ZERO; 4];
    let mut heights = [0.; 4];
    for (i, other) in order.iter().enumerate() {
        if let Some(other) = other {
            arms[i] = (molecule.atom(*other)?.position? - origin).normalize()?;
            let (_, b) = molecule.bond_between(id, *other)?;
            if b.from == id {
                heights[i] = match b.stereo {
                    BondStereo::Up => 1.,
                    BondStereo::Down => -1.,
                    BondStereo::Either => return None,
                    _ => 0.,
                };
            }
        }
    }
    let [a, b, c, d] = arms;
    let (a, b, c) = (a - d, b - d, c - d);
    let volume = |[za, zb, zc, zd]: [f64; 4]| {
        (za - zd) * b.cross(c) + (zb - zd) * c.cross(a) + (zc - zd) * a.cross(b)
    };
    let mut v = volume(heights);
    if v.abs() < 1e-9
        && let Some(i) = order.iter().position(Option::is_none)
    {
        heights[i] = -heights.iter().sum::<f64>();
        v = volume(heights);
    }
    (v.abs() > 1e-9).then_some(v < 0.)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        AtomKind, BondOrder, ChemError, DoubleBondDescriptor, GenericAtom, TetrahedralDescriptor,
    };

    fn read(s: &str) -> Molecule {
        import_smiles(s, &Default::default())
            .unwrap_or_else(|err| panic!("{s}: {err}"))
            .molecule
    }

    fn write(d: &Molecule, opts: &SmilesExportOptions) -> String {
        export_smiles(d, opts).unwrap().smiles
    }

    #[test]
    fn organic_subset_elements_bracket_symbols_and_bond_orders() {
        let molecule = read("B.C.N.O.P.S.F.Cl.Br.I.*.[*:7]");
        let elements: Vec<_> = molecule
            .atoms()
            .iter()
            .filter_map(|a| a.atomic_number())
            .collect();
        assert_eq!(elements, [5, 6, 7, 8, 15, 16, 9, 17, 35, 53]);
        let last = molecule.atoms().iter().last().unwrap();
        assert_eq!(last.kind, AtomKind::Generic(GenericAtom::Any));
        assert_eq!(last.atom_map, Some(7));
        for element in crate::data::elements::all_elements().unwrap() {
            let molecule = read(&format!("[{}]", element.symbol));
            assert_eq!(
                molecule.atoms().iter().next().unwrap().atomic_number(),
                Some(element.atomic_number)
            );
        }
        let molecule = read("C-C.C=C.C#C.[Mo]$[Mo]");
        assert!(molecule.bonds().iter().map(|b| b.order).eq([
            BondOrder::Single,
            BondOrder::Double,
            BondOrder::Triple,
            BondOrder::Quadruple
        ]));
    }

    #[test]
    fn bracket_hydrogens_charge_isotope_and_maps() {
        for (token, h, charge, mass, map) in [
            ("[CH3]", 3, 0, None, None),
            ("[CH2]", 2, 0, None, None),
            ("[C]", 0, 0, None, None),
            ("[S]", 0, 0, None, None),
            ("[Fe++]", 0, 2, None, None),
            ("[BH4-]", 4, -1, None, None),
            ("[2H]", 0, 0, Some(2), None),
            ("[3H]", 0, 0, Some(3), None),
            ("[13C:4294967295]", 0, 0, Some(13), Some(u32::MAX)),
            ("[NH4+:0]", 4, 1, None, None),
        ] {
            let molecule = read(token);
            let atom = molecule.atoms().iter().next().unwrap();
            let valences = molecule.valence();
            assert_eq!(
                (
                    valences[0].implicit_hydrogens,
                    atom.formal_charge,
                    atom.isotope,
                    atom.atom_map
                ),
                (h, charge, mass, map),
                "{token}"
            );
            assert!(valences.iter().all(|a| !a.valence_overflow), "{token}");
            let again = read(&write(&molecule, &Default::default()));
            assert_eq!(
                again.formula_properties().formula,
                molecule.formula_properties().formula,
                "{token}"
            );
        }
    }

    #[test]
    fn higher_valence_and_large_hydrogen_deficits_preserve_attached_hydrogens() {
        for (token, element, expected_h) in [("[PH5]", 15, 5), ("[CH]", 6, 1)] {
            let molecule = read(token);
            let center = molecule
                .atoms()
                .iter()
                .position(|a| a.atomic_number() == Some(element))
                .unwrap();
            let valences = molecule.valence();
            let valence = valences[center];
            assert_eq!(
                valence.implicit_hydrogens + valence.explicit_hydrogens,
                expected_h,
                "{token}"
            );
            assert!(!valence.valence_overflow);
        }
    }

    #[test]
    fn ring_labels_cages_and_components() {
        for digit in (1..=9)
            .map(|n| n.to_string())
            .chain((10..=99).map(|n| format!("%{n}")))
        {
            let token = format!("C{digit}CC{digit}");
            assert_eq!(read(&token).bond_count(), 3, "{token}");
        }
        for (s, atoms, bonds) in [
            ("C1C2CC3CC1CC(C2)C3", 10, 12),
            ("C12C3C4C1C5C2C3C45", 8, 12),
            ("C1CCC2C3CCC4CCCCC4C3CCC12", 17, 20),
            ("[Na+].[Cl-]", 2, 0),
        ] {
            let d = read(s);
            assert_eq!((d.atom_count(), d.bond_count()), (atoms, bonds), "{s}");
            let out = write(&d, &Default::default());
            assert_eq!(write(&read(&out), &Default::default()), out, "{s}");
        }
    }

    #[test]
    fn titles_and_layout_metrics_on_layout() {
        let metrics = LayoutMetrics {
            bond_length_pt: 25.,
            ..Default::default()
        };
        let options = SmilesImportOptions {
            metrics,
            generate_2d: true,
        };
        let molecule = import_smiles("  CCl\t methyl chloride \t", &options)
            .unwrap()
            .molecule;
        assert_eq!(molecule.title(), Some("methyl chloride"));
        let pos: Vec<_> = molecule
            .atoms()
            .iter()
            .map(|a| a.position.unwrap())
            .collect();
        assert!((pos[0].distance_to(pos[1]) - metrics.bond_length_pt).abs() < 1e-5);
        let molecule = import_smiles(
            "CC Title",
            &SmilesImportOptions {
                generate_2d: false,
                ..options
            },
        )
        .unwrap()
        .molecule;
        assert_eq!(molecule.title(), Some("Title"));
        assert!(molecule.atoms().iter().all(|a| a.position.is_none()));
    }

    #[test]
    fn aromatic_and_kekule_notations_agree_on_formula_and_aromatic_atoms() {
        for (s, formula, aromatic_atoms) in [
            ("c1ccccc1", "C6H6", 6),
            ("c1ccc2ccccc2c1", "C10H8", 10),
            ("c1cc[nH]c1", "C4H5N", 5),
            ("c1ccncc1", "C5H5N", 6),
            ("c1ccc2[nH]ccc2c1", "C8H7N", 9),
            ("c1ncnc2[nH]cnc12", "C5H4N4", 9),
            ("o1cccc1", "C4H4O", 5),
            ("s1cccc1", "C4H4S", 5),
            ("c1ccccc1-c2ccccc2", "C12H10", 12),
        ] {
            let molecule = read(s);
            assert!(
                molecule
                    .bonds()
                    .iter()
                    .all(|b| b.order != BondOrder::Aromatic)
            );
            for kekule in [false, true] {
                let out = write(
                    &molecule,
                    &SmilesExportOptions {
                        kekule,
                        ..Default::default()
                    },
                );
                if kekule {
                    assert!(!out.contains(['c', 'n', 'p', 's', 'o']), "{s} => {out}");
                } else {
                    if s.contains("[nH]") {
                        assert!(out.contains("[nH]"), "{out}");
                    }
                    if s.contains('-') {
                        assert!(out.contains('-'), "{out}");
                    }
                }
                let molecule = read(&out);
                assert_eq!(
                    molecule.formula_properties().formula,
                    formula,
                    "{s} => {out}"
                );
                assert_eq!(
                    molecule.aromaticity().aromatic_atoms.len(),
                    aromatic_atoms,
                    "{s} => {out}"
                );
            }
        }
    }

    fn descriptors(molecule: &Molecule) -> (Vec<TetrahedralDescriptor>, Vec<DoubleBondDescriptor>) {
        let stereo = molecule.cip_stereo();
        let mut atoms: Vec<_> = stereo
            .tetrahedral
            .values()
            .map(|v| v.descriptor)
            .filter(|v| matches!(v, TetrahedralDescriptor::R | TetrahedralDescriptor::S))
            .collect();
        let mut bonds: Vec<_> = stereo
            .double_bonds
            .values()
            .map(|v| v.descriptor)
            .filter(|v| matches!(v, DoubleBondDescriptor::E | DoubleBondDescriptor::Z))
            .collect();
        atoms.sort_by_key(|d| *d == TetrahedralDescriptor::S);
        bonds.sort();
        (atoms, bonds)
    }

    #[test]
    fn ac_6_3_stereo_survives_layout_and_reimport() {
        for (token, centers, alkenes) in [
            ("[C@@H](F)(Cl)Br", 1, 0),
            ("N[C@@H](C)C(=O)O", 1, 0),
            ("O=C(O)[C@@H]1CCCN1", 1, 0),
            ("C/C=C/C=C/C", 0, 2),
            ("C/C=C\\C", 0, 1),
            ("C/C=C/[C@@H](F)Cl", 1, 1),
            ("OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O", 5, 0),
        ] {
            let molecule = read(token);
            let first = descriptors(&molecule);
            assert_eq!(
                (first.0.len(), first.1.len()),
                (centers, alkenes),
                "{token}"
            );
            let out = write(&molecule, &Default::default());
            assert_eq!(descriptors(&read(&out)), first, "{token} => {out}");
            let plain = write(
                &molecule,
                &SmilesExportOptions {
                    isomeric: false,
                    ..Default::default()
                },
            );
            assert!(!plain.contains(['@', '/', '\\']), "{plain}");
        }
        for token in ["CC(C)C", "CC=CC"] {
            assert!(!write(&read(token), &Default::default()).contains(['@', '/', '\\']));
        }
    }

    #[test]
    fn canonical_input_order_and_map_options() {
        for (s, equivalent) in [
            ("OCC", "C(C)O"),
            ("Cl.CC.F", "F.C(C).Cl"),
            ("C/C=C/C=C/C", "C(=C/C)\\C=C\\C"),
            ("N[C@@H](C)C(=O)O", "C[C@H](N)C(O)=O"),
            ("c1ccccc1-c2ccccc2", "c1ccc(-c2ccccc2)cc1"),
        ] {
            assert_eq!(
                write(&read(s), &Default::default()),
                write(&read(equivalent), &Default::default()),
                "{s}"
            );
        }
        let molecule = read("O[CH2:123]C");
        assert!(write(&molecule, &Default::default()).contains(":123"));
        let out = write(
            &molecule,
            &SmilesExportOptions {
                canonical: false,
                include_atom_maps: false,
                ..Default::default()
            },
        );
        assert_eq!(out, "OCC");
    }

    #[test]
    fn invalid_smiles_are_deserialization_errors() {
        for bad in [
            "",
            "\t ",
            "\nC",
            "C\r",
            "C\nC",
            "(C)",
            "C(",
            "C(C",
            "C)",
            "C()",
            "C1CC",
            "C%1",
            "C%09CC%09",
            "C11",
            "C1C1",
            "C=1CC-1",
            "C/1CC/1",
            ".C",
            "C.",
            "C..C",
            "C=.",
            "C==C",
            "[Xx]",
            "[999999C]",
            "[5C]",
            "[C+100]",
            "[CH10]",
            "[C:4294967296]",
            "c1cccc1",
            "c1ccnc1",
        ] {
            assert!(
                matches!(
                    import_smiles(bad, &Default::default()),
                    Err(ChemError::ParseError { .. })
                ),
                "{bad:?}"
            );
        }
        assert!(import_smiles("C/1CC\\1", &Default::default()).is_ok());
        for s in ["F[Pt@SP1](Cl)(Br)I", "F/C(\\Cl)=C(/Br)I"] {
            let result = import_smiles(s, &Default::default()).unwrap();
            assert!(
                result
                    .warnings
                    .iter()
                    .any(|w| w.code == IoWarningCode::InvalidStereoIgnored),
                "{s}"
            );
        }
    }

    #[test]
    fn noncovalent_bonds_do_not_join_smiles_components() {
        for order in [BondOrder::Dative, BondOrder::Hydrogen] {
            let mut builder = read("N.O").to_builder();
            builder.add_bond_with_order(0, 1, order);
            let result = export_smiles(&builder.build().unwrap(), &Default::default()).unwrap();
            assert_eq!(result.smiles, "N.O");
            assert!(
                result
                    .warnings
                    .iter()
                    .any(|w| w.code == IoWarningCode::FeatureOmitted)
            );
        }
    }

    #[test]
    fn omission_warnings_cover_each_authored_feature() {
        use crate::{
            BondQuery, BondTopology, MultiCenterBond, MultiCenterKind, StereoGroup, StereoGroupKind,
        };
        let mut builder = read("CC.N").to_builder();
        builder.add_stereo_group(StereoGroup::new(StereoGroupKind::Or, 1, vec![0]));
        builder.atom_mut(1).unwrap().kind = AtomKind::Generic(GenericAtom::AnyHeavy);
        let bond = builder.bond_mut(0).unwrap();
        bond.query = BondQuery::Any;
        bond.topology = BondTopology::Chain;
        builder.add_multi_center_bond(MultiCenterBond::new(
            MultiCenterKind::VariableAttachment,
            2,
            vec![0, 1],
        ));
        let result = export_smiles(&builder.build().unwrap(), &Default::default()).unwrap();
        assert_eq!(result.warnings.len(), 4);
        assert!(
            result
                .warnings
                .iter()
                .all(|w| w.code == IoWarningCode::FeatureOmitted && !w.message.is_empty())
        );
    }

    #[test]
    fn missing_coordinates_allow_connectivity_export_without_implied_stereo() {
        let options = SmilesImportOptions {
            generate_2d: false,
            ..Default::default()
        };
        let molecule = import_smiles("F/C=C/F.[13C:4294967295]", &options)
            .unwrap()
            .molecule;
        assert!(molecule.atoms().iter().all(|a| a.position.is_none()));
        let text = write(&molecule, &Default::default());
        assert!(text.contains("[13C:4294967295]"));
        assert!(!text.contains(['/', '\\', '@']));
        let mut partial = read("F/C=C/F").to_builder();
        partial.atom_mut(0).unwrap().position = None;
        assert!(!write(&partial.build().unwrap(), &Default::default()).contains(['/', '\\']));
    }
}
