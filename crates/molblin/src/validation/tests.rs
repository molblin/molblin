use crate::*;
use BondOrder::{Aromatic, Double, Single};
use DiagnosticCode::*;
use DiagnosticSeverity::{Error, Warning};

use DiagnosticTarget::{Atom as AtomTarget, Bond as BondTarget};

fn atom(builder: &mut MolBuilder, z: u8, x: f64, y: f64) -> usize {
    builder.add_atom(Atom::new(z).unwrap().with_position(PointPt::new(x, y)))
}

fn bond(
    builder: &mut MolBuilder,
    a: usize,
    b: usize,
    order: BondOrder,
    stereo: BondStereo,
) -> usize {
    let mut bond = Bond::new(a, b, order);
    bond.stereo = stereo;
    builder.add_bond(bond)
}

fn targets(report: &ValidationReport, code: DiagnosticCode) -> Vec<Vec<DiagnosticTarget>> {
    report
        .diagnostics_with_code(code)
        .map(|d| d.targets.clone())
        .collect()
}

#[test]
fn proximity_and_zero_length_use_separate_thresholds() {
    // AC-3.1.2. Compare a directly bonded pair at each side of the zero-length threshold.
    for distance in [0., 1e-6, 1.1e-6, 0.01] {
        let mut doc = MolBuilder::new();
        let a = atom(&mut doc, 6, 0., 0.);
        let b = atom(&mut doc, 6, distance, 0.);
        let report = doc.clone().build().unwrap().validate();
        assert_eq!(
            targets(&report, CoincidentUnconnectedAtoms),
            [vec![AtomTarget(a), AtomTarget(b)]]
        );
        let id = bond(&mut doc, a, b, Single, BondStereo::None);
        let report = doc.build().unwrap().validate();
        assert!(targets(&report, CoincidentUnconnectedAtoms).is_empty());
        let expected = if distance <= 1e-6 {
            vec![vec![BondTarget(id)]]
        } else {
            vec![]
        };
        assert_eq!(targets(&report, ZeroLengthBond), expected);
    }
}

#[test]
fn overlap_is_limited_to_segment_interior() {
    let mut doc = MolBuilder::new();
    let a = atom(&mut doc, 6, 0., 0.);
    let b = atom(&mut doc, 6, 10., 0.);
    let id = bond(&mut doc, a, b, Single, BondStereo::None);
    let interior = atom(&mut doc, 8, 5., 0.2);
    let near_endpoint = atom(&mut doc, 6, 10., 0.1);
    atom(&mut doc, 6, 12., 0.);
    let report = doc.build().unwrap().validate();
    assert_eq!(
        targets(&report, AtomOnBondOverlap),
        [vec![AtomTarget(interior), BondTarget(id)]]
    );
    assert_eq!(
        targets(&report, CoincidentUnconnectedAtoms),
        [vec![AtomTarget(b), AtomTarget(near_endpoint)]]
    );
}

#[test]
fn collinear_double_bond_uses_drawn_angles_and_exclusions() {
    for (angle, stereo, ring, terminal, warn) in [
        (180., BondStereo::None, false, false, true),
        (178.5, BondStereo::None, false, false, true),
        (181.5, BondStereo::None, false, false, true),
        (177.9, BondStereo::None, false, false, false),
        (120., BondStereo::None, false, false, false),
        (180., BondStereo::CrossedDouble, false, false, false),
        (180., BondStereo::None, true, false, false),
        (180., BondStereo::None, false, true, false),
    ] {
        let mut doc = MolBuilder::new();
        let a = atom(&mut doc, 6, 0., 0.);
        let b = atom(&mut doc, 6, 10., 0.);
        let id = bond(&mut doc, a, b, Double, stereo);
        let (y, x) = f64::to_radians(angle).sin_cos();
        let c = atom(&mut doc, 6, 10. * x, 10. * y);
        bond(&mut doc, a, c, Single, BondStereo::None);
        if !terminal {
            let d = atom(&mut doc, 6, 15., 9.);
            bond(&mut doc, b, d, Single, BondStereo::None);
            if ring {
                bond(&mut doc, c, d, Single, BondStereo::None);
            }
        }
        let report = doc.build().unwrap().validate();
        assert_eq!(
            targets(&report, CollinearDoubleBond),
            if warn {
                vec![vec![BondTarget(id)]]
            } else {
                vec![]
            },
            "{angle}, {stereo:?}, ring={ring}, terminal={terminal}"
        );
    }
}

#[test]
fn adjacent_wedges_and_wedge_in_reflex_angle_are_ambiguous() {
    for (angles, wedge_count) in [([0., 90., 180., 270.], 2), ([180., -45., 0., 45.], 1)] {
        let mut doc = MolBuilder::new();
        let center = atom(&mut doc, 6, 0., 0.);
        for (i, (angle, z)) in angles.into_iter().zip([9, 17, 35, 53]).enumerate() {
            let (y, x) = f64::to_radians(angle).sin_cos();
            let ligand = atom(&mut doc, z, 12. * x, 12. * y);
            let mark = if i < wedge_count {
                BondStereo::Up
            } else {
                BondStereo::None
            };
            bond(&mut doc, center, ligand, Single, mark);
        }
        assert_eq!(
            targets(&doc.build().unwrap().validate(), AmbiguousStereocenter),
            [vec![AtomTarget(center)]],
            "angles {angles:?}"
        );
    }
}

#[test]
fn pentavalent_nitrogen_profiles_respect_authored_valence() {
    use ValidationProfile::*;
    for explicit in [None, Some(5)] {
        let mut doc = MolBuilder::new();
        let mut nitrogen = Atom::new(7).unwrap().with_position(PointPt::ZERO);
        nitrogen.explicit_valence = explicit;
        let id = doc.add_atom(nitrogen);
        for (z, x, y, order) in [
            (6, 10., 0., Single),
            (8, -5., 9., Double),
            (8, -5., -9., Double),
        ] {
            let ligand = atom(&mut doc, z, x, y);
            bond(&mut doc, id, ligand, order, BondStereo::None);
        }
        let molecule = doc.build().unwrap();
        for (profile, expected) in [
            (StrictOrganic, Some((PentavalentNitrogen, Error))),
            (
                Organometallic,
                explicit.is_none().then_some((ValenceOverflow, Error)),
            ),
            (
                QueryPatent,
                explicit.is_none().then_some((PentavalentNitrogen, Warning)),
            ),
        ] {
            let report = molecule.validate_with(&ValidationOptions {
                profile,
                ..Default::default()
            });
            assert_eq!(report.profile, profile);
            let findings: Vec<_> = report
                .diagnostics_for_target(AtomTarget(id))
                .map(|d| (d.code, d.severity))
                .collect();
            assert_eq!(findings, expected.into_iter().collect::<Vec<_>>());
        }
    }
}

#[test]
fn unresolved_aromatic_clusters_are_sorted_and_reported_separately() {
    let mut doc = MolBuilder::new();
    let mut groups = Vec::new();
    for (size, offset) in [(5, 0.), (3, 40.)] {
        let atoms = (0..size)
            .map(|i| {
                let (y, x) = (std::f64::consts::TAU * f64::from(i) / f64::from(size)).sin_cos();
                atom(&mut doc, 6, offset + x * 10., y * 10.)
            })
            .collect::<Vec<_>>();
        let mut bonds = Vec::new();
        for (&a, &b) in atoms.iter().zip(atoms.iter().cycle().skip(1)) {
            bonds.push(bond(&mut doc, a, b, Aromatic, BondStereo::None));
        }
        groups.push(bonds);
    }
    let report = doc.build().unwrap().validate();
    let expected: Vec<Vec<_>> = groups
        .iter()
        .map(|ids| ids.iter().copied().map(BondTarget).collect())
        .collect();
    assert_eq!(targets(&report, UnkekulizableAromatic), expected);
}

#[test]
fn coordinate_free_molecule_still_reports_chemical_findings() {
    let mut builder = MolBuilder::new();
    let carbon = builder.add_element(6).unwrap();
    for _ in 0..5 {
        let h = builder.add_element(1).unwrap();
        builder.add_bond_with_order(carbon, h, Single);
    }
    let report = builder.build().unwrap().validate();
    assert_eq!(
        targets(&report, ValenceOverflow),
        [vec![AtomTarget(carbon)]]
    );
    assert_eq!(report.diagnostics.len(), 1);
}

#[test]
fn missing_coordinates_skip_only_the_affected_geometry() {
    let mut builder = MolBuilder::new();
    let a = atom(&mut builder, 6, 0., 0.);
    let b = atom(&mut builder, 6, 0., 0.);
    let c = builder.add_element(6).unwrap();
    let d = atom(&mut builder, 6, 1., 0.);
    builder.add_bond_with_order(a, c, Single);
    let molecule = builder.build().unwrap();
    assert_eq!(
        targets(&molecule.validate(), CoincidentUnconnectedAtoms),
        [vec![AtomTarget(a), AtomTarget(b)]]
    );
    let report = molecule.validate_with(&ValidationOptions {
        reference_bond_length_pt: 21.,
        ..Default::default()
    });
    assert_eq!(
        targets(&report, CoincidentUnconnectedAtoms),
        [
            vec![AtomTarget(a), AtomTarget(b)],
            vec![AtomTarget(a), AtomTarget(d)],
            vec![AtomTarget(b), AtomTarget(d)]
        ]
    );
    assert!(targets(&report, ZeroLengthBond).is_empty());
}

#[test]
fn charge_and_query_warnings_follow_options() {
    let mut builder = MolBuilder::new();
    let id = builder.add_atom(Atom::new(1).unwrap().with_charge(2));
    let other = builder.add_symbol("C").unwrap();
    let bond = builder.add_bond_with_order(id, other, Single);
    builder.bond_mut(bond).unwrap().topology = BondTopology::Chain;
    let molecule = builder.build().unwrap();
    let strict = molecule.validate();
    assert_eq!(
        targets(&strict, InvalidFormalCharge),
        [vec![AtomTarget(id)]]
    );
    assert_eq!(
        targets(&strict, DisallowedQueryFeature),
        [vec![BondTarget(bond)]]
    );
    assert!(targets(&strict, UnbalancedNetCharge).is_empty());
    let query = molecule.validate_with(&ValidationOptions {
        profile: ValidationProfile::QueryPatent,
        warn_unbalanced_net_charge: true,
        ..Default::default()
    });
    assert!(targets(&query, DisallowedQueryFeature).is_empty());
    assert_eq!(targets(&query, UnbalancedNetCharge), [vec![AtomTarget(id)]]);
}

#[test]
fn organometallic_profile_exempts_only_metal_overflow() {
    let mut builder = MolBuilder::new();
    let fe = builder.add_element(26).unwrap();
    builder.atom_mut(fe).unwrap().explicit_valence = Some(1);
    let carbon = builder.add_element(6).unwrap();
    builder.add_bond_with_order(fe, carbon, Single);
    for center in [fe, carbon, carbon, carbon, carbon] {
        let h = builder.add_element(1).unwrap();
        builder.add_bond_with_order(center, h, Single);
    }
    let molecule = builder.build().unwrap();
    assert_eq!(
        targets(&molecule.validate(), ValenceOverflow),
        [vec![AtomTarget(fe)], vec![AtomTarget(carbon)]]
    );
    let report = molecule.validate_with(&ValidationOptions {
        profile: ValidationProfile::Organometallic,
        ..Default::default()
    });
    assert_eq!(
        targets(&report, ValenceOverflow),
        [vec![AtomTarget(carbon)]]
    );
}
