//! MDL V2000 CTAB, FR-6.2.1.1 and FR-6.2.1.4.
use std::collections::BTreeMap;
use std::str::FromStr;

use super::{IoWarning, IoWarningCode, MolImportOptions, MolImportResult};
use crate::data::elements::{element_by_symbol, element_by_z};
use crate::{
    Atom, AtomKind, AtomList, Bond, BondOrder, BondQuery, BondStereo, BondTopology, ChemError,
    ChemResult, GenericAtom, MolBuilder, Molecule, PointPt, RadicalState,
};

fn malformed(message: impl Into<String>) -> ChemError {
    ChemError::ParseError {
        format: "MDL V2000".into(),
        message: message.into(),
    }
}

fn number<T: FromStr>(s: &str, name: &str) -> ChemResult<T> {
    s.trim()
        .parse()
        .map_err(|_| malformed(format!("invalid {name}: {s:?}")))
}

fn fixed<'a>(line: &'a str, at: usize, width: usize, name: &str) -> ChemResult<&'a str> {
    line.get(at..at + width)
        .ok_or_else(|| malformed(format!("truncated {name}")))
}

fn optional<T: FromStr + Default>(
    line: &str,
    at: usize,
    width: usize,
    name: &str,
) -> ChemResult<T> {
    let value = line
        .get(at..line.len().min(at + width))
        .unwrap_or("")
        .trim();
    if value.is_empty() {
        Ok(T::default())
    } else {
        number(value, name)
    }
}

fn ref_index(s: &str, len: usize, what: &str) -> ChemResult<usize> {
    let index: usize = number(s, what)?;
    if (1..=len).contains(&index) {
        Ok(index - 1)
    } else {
        Err(malformed(format!("{what} {index} out of range")))
    }
}

struct AtomRecord {
    atom: Atom,
    xyz: [f64; 3],
    parity: u8,
    needs_list: bool,
    alias_mass: Option<u16>,
}

fn parse_atom(line: &str) -> ChemResult<AtomRecord> {
    if !line.is_ascii() {
        return Err(malformed("non-ASCII atom record"));
    }
    let mut xyz = [0.0_f64; 3];
    for (i, value) in xyz.iter_mut().enumerate() {
        *value = number(fixed(line, i * 10, 10, "coordinate")?, "coordinate")?;
        if !value.is_finite() {
            return Err(malformed("nonfinite coordinate"));
        }
    }
    let symbol = line.get(31..34.min(line.len())).unwrap_or("").trim();
    let pos = PointPt::new(xyz[0], xyz[1]);
    let generic = match symbol {
        "A" => Some(GenericAtom::AnyHeavy),
        "Q" => Some(GenericAtom::Hetero),
        "*" | "L" => Some(GenericAtom::Any),
        _ => None,
    };
    let mut atom = if let Some(kind) = generic {
        Atom::with_kind(AtomKind::Generic(kind))?.with_position(pos)
    } else {
        Atom::from_symbol(symbol)?.with_position(pos)
    };
    let alias_mass = atom.isotope;
    let mass: i16 = optional(line, 34, 2, "mass difference")?;
    if mass != 0 {
        let z = atom
            .atomic_number()
            .ok_or_else(|| malformed("mass difference on query atom"))?;
        let reference = element_by_z(z)?
            .most_abundant_isotope()
            .ok_or_else(|| malformed("missing reference isotope"))?
            .mass_number;
        atom.isotope = Some(
            reference
                .checked_add_signed(mass)
                .ok_or_else(|| malformed("invalid mass difference"))?,
        );
    }
    match optional::<u8>(line, 36, 3, "atom charge code")? {
        0 => (),
        code @ (1..=3 | 5..=7) => atom.formal_charge = 4 - code as i8,
        4 => atom.radical = RadicalState::Monoradical,
        _ => return Err(malformed("invalid atom charge code")),
    }
    let parity = optional(line, 39, 3, "atom stereo parity")?;
    if parity > 3 {
        return Err(malformed("invalid atom stereo parity"));
    }
    atom.explicit_valence = match optional::<u8>(line, 48, 3, "atom valence")? {
        0 => None,
        15 => Some(0),
        n @ 1..=14 => Some(n),
        _ => return Err(malformed("invalid valence")),
    };
    let map = optional::<u32>(line, 60, 3, "atom map")?;
    atom.atom_map = (map != 0).then_some(map);
    Ok(AtomRecord {
        atom,
        xyz,
        parity,
        needs_list: symbol == "L",
        alias_mass,
    })
}

fn parse_bond(
    line: &str,
    id: usize,
    atoms: &[AtomRecord],
    warnings: &mut Vec<IoWarning>,
) -> ChemResult<Bond> {
    if !line.is_ascii() {
        return Err(malformed("non-ASCII bond record"));
    }
    let endpoint = |at| -> ChemResult<usize> {
        ref_index(
            fixed(line, at, 3, "endpoint")?,
            atoms.len(),
            "bond endpoint",
        )
    };
    let (order, query) = match number::<u8>(fixed(line, 6, 3, "bond order")?, "bond order")? {
        1 => (BondOrder::Single, None),
        2 => (BondOrder::Double, None),
        3 => (BondOrder::Triple, None),
        4 => (BondOrder::Aromatic, None),
        5 => (BondOrder::Single, Some(BondQuery::SingleOrDouble)),
        6 => (BondOrder::Single, Some(BondQuery::SingleOrAromatic)),
        7 => (BondOrder::Double, Some(BondQuery::DoubleOrAromatic)),
        8 => (BondOrder::Single, Some(BondQuery::Any)),
        _ => return Err(malformed("invalid V2000 bond order")),
    };
    let mut bond = Bond::new(endpoint(0)?, endpoint(3)?, order);
    bond.query = query.unwrap_or_default();
    bond.topology = match optional::<i16>(line, 15, 3, "bond topology")? {
        1 => BondTopology::Ring,
        2 => BondTopology::Chain,
        _ => BondTopology::Either,
    };
    let stereo_code: i16 = optional(line, 9, 3, "bond stereo")?;
    let stereo = match stereo_code {
        0 => BondStereo::None,
        1 => BondStereo::Up,
        3 => BondStereo::CrossedDouble,
        4 => BondStereo::Either,
        6 => BondStereo::Down,
        _ => BondStereo::None,
    };
    if stereo_code != 0
        && (query.is_some() || stereo == BondStereo::None || !stereo.is_compatible_with(order))
    {
        warnings.push(IoWarning {
            code: IoWarningCode::InvalidStereoIgnored,
            message: format!("Ignored stereo code {stereo_code} on bond {id}"),
        });
    } else {
        bond.stereo = stereo;
    }
    Ok(bond)
}

#[derive(Default)]
pub(super) struct SupRecord {
    pub(super) kind: Option<String>,
    pub(super) atoms: Vec<usize>,
    pub(super) crossing: Vec<usize>,
    pub(super) ports: Vec<(usize, Option<usize>, String)>,
    pub(super) label: String,
    pub(super) has_brackets: bool,
}

fn counted<'a>(tokens: &'a [&str], offset: usize, stride: usize) -> ChemResult<&'a [&'a str]> {
    let count: usize = number(
        tokens
            .get(offset)
            .ok_or_else(|| malformed("missing property count"))?,
        "property count",
    )?;
    let rest = &tokens[offset + 1..];
    if (1..=999).contains(&count) && rest.len() == count * stride {
        Ok(rest)
    } else {
        Err(malformed("property count mismatch"))
    }
}

#[derive(Default)]
struct Properties {
    groups: BTreeMap<u16, SupRecord>,
    charge_override: bool,
    isotope_override: bool,
}

impl Properties {
    fn read(
        &mut self,
        line: &str,
        atoms: &mut [AtomRecord],
        bonds: &[Bond],
        warnings: &mut Vec<IoWarning>,
    ) -> ChemResult<()> {
        let t: Vec<_> = line.split_whitespace().collect();
        let key = t
            .get(1)
            .filter(|_| t.first() == Some(&"M"))
            .copied()
            .unwrap_or("");
        let group_id = |s: &str| -> ChemResult<u16> {
            let id = number(s, "Sgroup number")?;
            if (1..=999).contains(&id) {
                Ok(id)
            } else {
                Err(malformed("invalid Sgroup number"))
            }
        };
        match key {
            "CHG" | "RAD" | "ISO" => {
                if key != "ISO" && !self.charge_override {
                    for record in atoms.iter_mut() {
                        record.atom.formal_charge = 0;
                        record.atom.radical = RadicalState::None;
                    }
                    self.charge_override = true;
                }
                if key == "ISO" && !self.isotope_override {
                    for record in atoms.iter_mut() {
                        record.atom.isotope = record.alias_mass;
                    }
                    self.isotope_override = true;
                }
                for [idx, value] in counted(&t, 2, 2)?.as_chunks::<2>().0 {
                    let i = ref_index(idx, atoms.len(), "property atom")?;
                    let atom = &mut atoms[i].atom;
                    match key {
                        "CHG" => atom.formal_charge = number(value, "charge")?,
                        "ISO" => {
                            let n = number(value, "isotope")?;
                            atom.isotope = (n != 0).then_some(n);
                        }
                        _ => {
                            atom.radical = match number::<u8>(value, "radical")? {
                                0 => RadicalState::None,
                                1 => RadicalState::DiradicalSinglet,
                                2 => RadicalState::Monoradical,
                                3 => RadicalState::DiradicalTriplet,
                                _ => return Err(malformed("invalid radical code")),
                            }
                        }
                    }
                }
            }
            "ALS" => {
                let i = ref_index(fixed(line, 6, 4, "list atom")?, atoms.len(), "list atom")?;
                let n: usize = number(fixed(line, 10, 3, "list size")?, "list size")?;
                let negated = match fixed(line, 14, 1, "ALS negation")? {
                    "T" => true,
                    "F" => false,
                    _ => return Err(malformed("invalid ALS negation")),
                };
                let fields = line
                    .get(16..)
                    .ok_or_else(|| malformed("missing ALS elements"))?
                    .trim_end();
                if !fields.is_ascii() || fields.len().div_ceil(4) != n {
                    return Err(malformed("ALS size mismatch"));
                }
                let mut elements = Vec::with_capacity(n);
                for at in (0..fields.len()).step_by(4) {
                    let symbol = fields[at..(at + 4).min(fields.len())].trim();
                    elements.push(element_by_symbol(symbol)?.atomic_number);
                }
                atoms[i].atom.kind = AtomKind::List(AtomList::new(elements, negated)?);
                atoms[i].needs_list = false;
            }
            "STY" => {
                for pair in counted(&t, 2, 2)?.as_chunks::<2>().0 {
                    let group = self.groups.entry(group_id(pair[0])?).or_default();
                    if group.kind.replace(pair[1].to_owned()).is_some() {
                        return Err(malformed("duplicate Sgroup declaration"));
                    }
                }
            }
            "SDS" if t.get(2) == Some(&"EXP") => {
                for id in counted(&t, 3, 1)? {
                    // All imported SUP members stay visible. Validate the display reference.
                    self.groups.entry(group_id(id)?).or_default();
                }
            }
            "SAL" | "SBL" | "SMT" | "SAP" | "SDI" => {
                let id = group_id(t.get(2).ok_or_else(|| malformed("missing Sgroup number"))?)?;
                let group = self.groups.entry(id).or_default();
                match key {
                    "SAL" => {
                        for index in counted(&t, 3, 1)? {
                            group
                                .atoms
                                .push(ref_index(index, atoms.len(), "Sgroup atom")?);
                        }
                    }
                    "SBL" => {
                        for index in counted(&t, 3, 1)? {
                            group
                                .crossing
                                .push(ref_index(index, bonds.len(), "crossing bond")?);
                        }
                    }
                    "SMT" => group.label = line.get(10..).unwrap_or("").trim().to_owned(),
                    "SAP" => {
                        let count: usize = number(
                            t.get(3).ok_or_else(|| malformed("missing SAP count"))?,
                            "SAP count",
                        )?;
                        if !(1..=999).contains(&count) {
                            return Err(malformed("invalid SAP count"));
                        }
                        for i in 0..count {
                            let offset = 13 + i * 11;
                            let port = ref_index(
                                fixed(line, offset, 4, "SAP atom")?,
                                atoms.len(),
                                "SAP atom",
                            )?;
                            let leaving = fixed(line, offset + 4, 4, "SAP leaving atom")?;
                            let outside = if leaving.trim() == "0" {
                                None
                            } else {
                                Some(ref_index(leaving, atoms.len(), "SAP leaving atom")?)
                            };
                            let ident = line
                                .get(offset + 8..(offset + 11).min(line.len()))
                                .unwrap_or("")
                                .trim()
                                .to_owned();
                            group.ports.push((port, outside, ident));
                        }
                    }
                    _ => {
                        let values = counted(&t, 3, 1)?;
                        if values.len() != 4 {
                            return Err(malformed("SDI requires four coordinates"));
                        }
                        for field in values {
                            if !number::<f64>(field, "SDI coordinate")?.is_finite() {
                                return Err(malformed("nonfinite SDI coordinate"));
                            }
                        }
                        group.has_brackets = true;
                    }
                }
            }
            _ => warn(
                warnings,
                format!(
                    "Ignored unsupported V2000 property {}",
                    line.get(..6).unwrap_or(line)
                ),
            ),
        }
        Ok(())
    }
}

fn warn(warnings: &mut Vec<IoWarning>, message: String) {
    warnings.push(IoWarning {
        code: IoWarningCode::UnsupportedPropertyLine,
        message,
    });
}

pub(super) fn finish_sup(
    molecule: &Molecule,
    record: SupRecord,
    warnings: &mut Vec<IoWarning>,
) -> ChemResult<super::MdlSupSgroup> {
    if record.has_brackets {
        warn(
            warnings,
            format!("Omitted SDI bracket coordinates for SUP {}", record.label),
        );
    }
    let group = super::MdlSupSgroup {
        label: record.label,
        atoms: record.atoms,
        bonds: record.crossing,
        attachment_points: record
            .ports
            .into_iter()
            .map(|(atom, leaving_atom, id)| super::MdlAttachPoint {
                atom,
                leaving_atom,
                id,
            })
            .collect(),
    };
    group.validate(molecule)?;
    Ok(group)
}

pub(super) fn import_mol_v2000(
    input: &str,
    options: &MolImportOptions,
) -> ChemResult<MolImportResult> {
    let mut lines = input.lines();
    let title = lines.next().ok_or_else(|| malformed("missing MOL title"))?;
    let program = lines
        .next()
        .ok_or_else(|| malformed("missing MOL program line"))?;
    lines
        .next()
        .ok_or_else(|| malformed("missing MOL comment"))?;
    let counts = lines
        .next()
        .ok_or_else(|| malformed("missing MOL counts"))?;
    if !counts.is_ascii() {
        return Err(malformed("non-ASCII counts line"));
    }
    let version = counts.get(33..39.min(counts.len())).unwrap_or("").trim();
    if !matches!(version, "" | "V2000") {
        return Err(malformed(format!(
            "{version} import is unsupported in this step (expected V2000)"
        )));
    }
    let n: usize = number(fixed(counts, 0, 3, "atom count")?, "atom count")?;
    let m: usize = number(fixed(counts, 3, 3, "bond count")?, "bond count")?;
    let title = title.trim();
    let mut builder = MolBuilder::new();
    if !title.is_empty() {
        builder = builder.with_title(title);
    }
    let mut atoms = Vec::with_capacity(n);
    let mut bonds = Vec::with_capacity(m);
    for _ in 0..n {
        let line = lines
            .next()
            .ok_or_else(|| malformed("missing atom record"))?;
        atoms.push(parse_atom(line)?);
    }
    let mut warnings = Vec::new();
    for _ in 0..m {
        let line = lines
            .next()
            .ok_or_else(|| malformed("missing bond record"))?;
        bonds.push(parse_bond(line, bonds.len(), &atoms, &mut warnings)?);
    }
    let mut props = Properties::default();
    loop {
        let line = lines.next().ok_or_else(|| malformed("missing M  END"))?;
        if line.trim_end() == "M  END" {
            break;
        }
        if line.starts_with("A  ") || line.starts_with("G  ") {
            lines
                .next()
                .ok_or_else(|| malformed("missing alias or group text"))?;
        }
        props.read(line, &mut atoms, &bonds, &mut warnings)?;
    }
    let has_wedges = bonds.iter().any(|b| b.stereo != BondStereo::None);
    let xyz: Vec<_> = atoms.iter().map(|r| r.xyz).collect();
    let has_3d = program.get(20..22) == Some("3D") || xyz.iter().any(|r| r[2].abs() > 1e-4);
    let perceived_3d = has_3d && !has_wedges && options.perceive_3d_stereo;
    let mut lengths: Vec<_> = bonds
        .iter()
        .filter(|b| b.order.is_covalent())
        .map(|b| {
            let a = atoms[b.from].xyz;
            let z = atoms[b.to].xyz;
            (a[0] - z[0]).hypot(a[1] - z[1])
        })
        .filter(|d| *d > 0.0)
        .collect();
    lengths.sort_unstable_by(f64::total_cmp);
    let median = if lengths.is_empty() {
        1.5
    } else {
        lengths[(lengths.len() - 1) / 2].midpoint(lengths[lengths.len() / 2])
    };
    let scale = options.bond_length_pt / median;
    for (id, mut record) in atoms.into_iter().enumerate() {
        if record.needs_list {
            warn(
                &mut warnings,
                format!("Missing M  ALS for {}, imported as any atom", id),
            );
        }
        if record.parity != 0 && !has_wedges && !perceived_3d {
            warnings.push(IoWarning {
                code: IoWarningCode::InvalidStereoIgnored,
                message: format!("Ignored legacy parity {} for {}", record.parity, id),
            });
        }
        record.atom.position = Some(PointPt::new(record.xyz[0] * scale, record.xyz[1] * scale));
        builder.add_atom(record.atom);
    }
    for bond in bonds {
        builder.add_bond(bond);
    }
    let mut molecule = builder.build()?;
    for (id, atom) in molecule.atoms().iter().enumerate() {
        if let Some(valence) = atom.explicit_valence
            && atom.atomic_number().is_some()
        {
            let bonded: u32 = molecule
                .incident_bonds(id)
                .map(|(_, b)| u32::from(b.order.order_x2()))
                .sum();
            if u32::from(valence) * 2 > bonded {
                warnings.push(IoWarning {
                    code: IoWarningCode::FeatureOmitted,
                    message: format!("Preserved explicit valence {valence} on {}. MOL hydrogens implied by this field are omitted from core property calculations.", id),
                });
            }
        }
    }
    if perceived_3d {
        super::stereo3d::perceive(&mut molecule, &xyz, &mut warnings, options.bond_length_pt)?;
    }
    let mut sup_sgroups = Vec::new();
    for (id, group) in props.groups {
        match group.kind.as_deref() {
            Some("SUP") => sup_sgroups.push(finish_sup(&molecule, group, &mut warnings)?),
            Some(kind) => warnings.push(IoWarning {
                code: IoWarningCode::UnsupportedSgroupType,
                message: format!("Skipped group {id} of type {kind}"),
            }),
            None => return Err(malformed(format!("Sgroup {id} has no M  STY declaration"))),
        }
    }
    Ok(MolImportResult {
        molecule,
        sup_sgroups,
        warnings,
        detected_version: super::MdlVersion::V2000,
        perceived_3d,
    })
}

pub(super) use writer::{bond_code, export_mol_v2000};

mod writer {
    use std::collections::BTreeMap;

    use crate::data::elements::element_by_z;
    use crate::io::mdl::{IoWarning, IoWarningCode, MdlVersion, MolExportOptions, MolExportResult};
    use crate::{
        Atom, AtomKind, Bond, BondOrder, BondQuery, BondStereo, BondTopology, ChemError,
        ChemResult, GenericAtom, Molecule, RadicalState,
    };

    fn invalid(message: impl Into<String>) -> ChemError {
        ChemError::FormatError {
            format: "MDL MOL V2000".into(),
            message: message.into(),
        }
    }

    fn omit(warnings: &mut Vec<IoWarning>, message: impl Into<String>) {
        warnings.push(IoWarning {
            code: IoWarningCode::FeatureOmitted,
            message: message.into(),
        });
    }

    fn coordinate(value: f64) -> ChemResult<String> {
        let field = format!("{value:10.4}");
        if !value.is_finite() || field.len() != 10 {
            return Err(invalid("coordinate does not fit the V2000 10.4 field"));
        }
        Ok(field)
    }

    fn single_line(value: &str) -> ChemResult<&str> {
        if value.contains(['\r', '\n', '\0']) {
            return Err(invalid(
                "a MOL header or Sgroup label contains a line break or NUL",
            ));
        }
        Ok(value)
    }

    #[derive(Default)]
    struct AtomProperties {
        charge: Vec<(usize, i32)>,
        isotope: Vec<(usize, i32)>,
        radical: Vec<(usize, i32)>,
        lists: String,
    }

    impl AtomProperties {
        fn write(&self, text: &mut String) {
            for (tag, values) in [
                ("CHG", &self.charge),
                ("ISO", &self.isotope),
                ("RAD", &self.radical),
            ] {
                for chunk in values.chunks(8) {
                    text.push_str(&format!("M  {tag}{:3}", chunk.len()));
                    for (atom, value) in chunk {
                        text.push_str(&format!("{atom:4}{value:4}"));
                    }
                    text.push('\n');
                }
            }
            text.push_str(&self.lists);
        }

        fn atom_line(
            &mut self,
            atom: &Atom,
            index: usize,
            scale: f64,
            warnings: &mut Vec<IoWarning>,
        ) -> ChemResult<String> {
            let symbol = match &atom.kind {
                AtomKind::Element(z) => element_by_z(*z)?.symbol.as_str(),
                AtomKind::Generic(generic @ (GenericAtom::Metal | GenericAtom::Halogen)) => {
                    // V2000 has no portable M or X symbol. An inclusive list preserves the predicate.
                    self.list(
                        index,
                        false,
                        (1..=118).filter(|&z| generic.matches_element(z)),
                    )?;
                    "L"
                }
                AtomKind::Generic(generic) => generic.symbol(),
                AtomKind::List(list) => {
                    self.list(index, list.negated, list.elements.iter().copied())?;
                    "L"
                }
            };
            if atom.formal_charge != 0 {
                self.charge.push((index, atom.formal_charge.into()));
            }
            if let Some(isotope) = atom.isotope {
                self.isotope.push((index, isotope.into()));
            }
            let radical = match atom.radical {
                RadicalState::DiradicalSinglet => 1,
                RadicalState::Monoradical => 2,
                RadicalState::DiradicalTriplet => 3,
                RadicalState::None => 0,
            };
            if radical != 0 {
                self.radical.push((index, radical));
            }
            if !atom.query.is_empty() {
                omit(
                    warnings,
                    format!("atom {} query constraints omitted", index),
                );
            }
            if atom.explicit_lone_pairs.is_some() {
                omit(
                    warnings,
                    format!("explicit lone pairs on atom {} omitted", index),
                );
            }
            let valence = match atom.explicit_valence {
                None => 0,
                Some(0) => 15,
                Some(v @ 1..=14) => v,
                Some(_) => {
                    omit(
                        warnings,
                        format!("explicit valence on atom {} exceeds the V2000 limit", index),
                    );
                    0
                }
            };
            let map = match atom.atom_map {
                Some(m @ 1..=999) => m,
                None => 0,
                Some(_) => {
                    omit(
                        warnings,
                        format!("map number on atom {} falls outside 1–999", index),
                    );
                    0
                }
            };
            let x = coordinate(atom.position.unwrap_or_default().x * scale)?;
            let y = coordinate(atom.position.unwrap_or_default().y * scale)?;
            Ok(format!(
                "{x}{y}    0.0000 {symbol:<3} 0  0  0  0  0{valence:3}  0  0  0{map:3}  0  0\n"
            ))
        }

        fn list(
            &mut self,
            index: usize,
            negated: bool,
            elements: impl Iterator<Item = u8>,
        ) -> ChemResult<()> {
            let symbols = elements
                .map(|z| Ok(format!("{:<4}", element_by_z(z)?.symbol)))
                .collect::<ChemResult<Vec<_>>>()?;
            let flag = if negated { 'T' } else { 'F' };
            self.lists.push_str(&format!(
                "M  ALS{index:4}{:3} {flag} {}\n",
                symbols.len(),
                symbols.concat()
            ));
            Ok(())
        }
    }

    pub(crate) fn bond_code(bond: &Bond) -> Option<u8> {
        Some(match bond.query {
            BondQuery::SingleOrDouble => 5,
            BondQuery::SingleOrAromatic => 6,
            BondQuery::DoubleOrAromatic => 7,
            BondQuery::Any => 8,
            BondQuery::None => match bond.order {
                BondOrder::Single => 1,
                BondOrder::Double => 2,
                BondOrder::Triple => 3,
                BondOrder::Aromatic => 4,
                _ => return None,
            },
        })
    }

    fn write_indices(text: &mut String, tag: &str, group: usize, indices: &[usize]) {
        for chunk in indices.chunks(15) {
            text.push_str(&format!("M  {tag}{group:4}{:3}", chunk.len()));
            for index in chunk {
                text.push_str(&format!("{index:4}"));
            }
            text.push('\n');
        }
    }

    fn write_groups(
        groups: &[super::super::MdlSupSgroup],
        bond_indices: &BTreeMap<usize, usize>,
        text: &mut String,
    ) -> ChemResult<()> {
        if groups.len() > 999 {
            return Err(invalid("more than 999 Sgroups exceed V2000 capacity"));
        }
        for (i, group) in groups.iter().enumerate() {
            let n = i + 1;
            text.push_str(&format!("M  STY  1{n:4} SUP\n"));
            write_indices(
                text,
                "SAL",
                n,
                &group.atoms.iter().map(|id| id + 1).collect::<Vec<_>>(),
            );
            let crossing = group
                .bonds
                .iter()
                .map(|id| {
                    bond_indices
                        .get(id)
                        .copied()
                        .ok_or_else(|| invalid("SUP references an omitted bond"))
                })
                .collect::<ChemResult<Vec<_>>>()?;
            write_indices(text, "SBL", n, &crossing);
            text.push_str(&format!("M  SMT{n:4} {}\n", single_line(&group.label)?));
            for point in &group.attachment_points {
                if point.id.len() > 2 || !point.id.is_ascii() {
                    return Err(invalid("SUP attachment identifier exceeds V2000 capacity"));
                }
                text.push_str(&format!(
                    "M  SAP{n:4}  1{:4}{:4} {:<2}\n",
                    point.atom + 1,
                    point.leaving_atom.map_or(0, |id| id + 1),
                    point.id
                ));
            }
        }
        Ok(())
    }

    pub(crate) fn export_mol_v2000(
        molecule: &Molecule,
        options: &MolExportOptions,
    ) -> ChemResult<MolExportResult> {
        let mut warnings = Vec::new();
        if molecule.atom_count() > 999 || molecule.bond_count() > 999 {
            return Err(invalid("more than 999 atoms or bonds require V3000"));
        }
        if !molecule.multi_center_bonds().is_empty() {
            omit(&mut warnings, "multi-center bonds omitted");
        }
        if !molecule.stereo_groups().is_empty() {
            omit(&mut warnings, "enhanced stereo groups omitted");
        }
        let mut bond_indices = BTreeMap::new();
        let mut bonds = String::new();
        for (id, b) in molecule.bonds().iter().enumerate() {
            let Some(code) = bond_code(b) else {
                omit(&mut warnings, format!("{:?} bond {} omitted", b.order, id));
                continue;
            };
            let stereo = match b.stereo {
                BondStereo::Up => 1,
                BondStereo::Down => 6,
                BondStereo::Either => 4,
                BondStereo::CrossedDouble => 3,
                BondStereo::None => 0,
                _ => {
                    omit(&mut warnings, format!("perspective on bond {} omitted", id));
                    0
                }
            };
            let topology = match b.topology {
                BondTopology::Either => 0,
                BondTopology::Ring => 1,
                BondTopology::Chain => 2,
            };
            bond_indices.insert(id, bond_indices.len() + 1);
            bonds.push_str(&format!(
                "{:3}{:3}{code:3}{stereo:3}  0{topology:3}  0\n",
                b.from + 1,
                b.to + 1
            ));
        }
        let mut content = super::super::mol_header(molecule.title().unwrap_or_default(), options)?;
        content.push_str(&format!(
            "{:3}{:3}  0  0  0  0  0  0  0  0999 V2000\n",
            molecule.atom_count(),
            bond_indices.len()
        ));
        let scale = 1.50 / options.bond_length_pt;
        let mut properties = AtomProperties::default();
        for (i, atom) in molecule.atoms().iter().enumerate() {
            content.push_str(&properties.atom_line(atom, i + 1, scale, &mut warnings)?);
        }
        content.push_str(&bonds);
        properties.write(&mut content);
        write_groups(&options.sup_sgroups, &bond_indices, &mut content)?;
        content.push_str("M  END\n");
        if options.version == MdlVersion::V2000 && !warnings.is_empty() {
            warnings.push(IoWarning {
                code: IoWarningCode::V2000FallbackForced,
                message: "explicit V2000 output contains feature omissions".into(),
            });
        }
        Ok(MolExportResult {
            content,
            warnings,
            written_version: MdlVersion::V2000,
        })
    }
}
#[cfg(test)]
mod import_tests {
    use super::*;

    fn atom(x: f64, symbol: &str, mass: i16, charge: u8, valence: u8, map: u32) -> String {
        format!(
            "{x:10.4}    0.0000    0.0000 {symbol:<3}{mass:2}{charge:3}  0  0  0{valence:3}  0  0  0{map:3}  0  0"
        )
    }

    fn mol(atoms: &[String], bonds: &[&str], properties: &[&str]) -> String {
        let mut text = format!(
            " title  \n     MolFrame       2D\n\n{:3}{:3}  0  0  0  0  0  0  0  0999 V2000\n",
            atoms.len(),
            bonds.len()
        );
        for line in atoms
            .iter()
            .map(String::as_str)
            .chain(bonds.iter().copied())
            .chain(properties.iter().copied())
        {
            text.push_str(line);
            text.push('\n');
        }
        text.push_str("M  END\n");
        text
    }

    #[test]
    fn legacy_properties_and_global_overrides() {
        let atoms = [
            atom(0., "C", 1, 3, 4, 999),
            atom(2., "N", 0, 4, 15, 0),
            atom(4., "D", 0, 0, 0, 0),
        ];
        let read = |props: &[&str]| {
            let result = import_mol_v2000(&mol(&atoms, &[], props), &Default::default()).unwrap();
            assert_eq!(result.molecule.title(), Some("title"));
            result.molecule.atoms().to_vec()
        };
        let raw = read(&[]);
        assert_eq!(
            (
                raw[0].isotope,
                raw[0].formal_charge,
                raw[0].atom_map,
                raw[0].explicit_valence
            ),
            (Some(13), 1, Some(999), Some(4))
        );
        assert_eq!(
            (raw[1].radical, raw[1].explicit_valence),
            (RadicalState::Monoradical, Some(0))
        );
        let parsed = read(&[
            "M  ISO  1   2  15",
            "M  RAD  1   1   3",
            "M  CHG  1   2  -1",
        ]);
        assert_eq!(
            (
                parsed[0].isotope,
                parsed[0].formal_charge,
                parsed[0].radical
            ),
            (None, 0, RadicalState::DiradicalTriplet)
        );
        assert_eq!(
            (
                parsed[1].isotope,
                parsed[1].formal_charge,
                parsed[1].radical
            ),
            (Some(15), -1, RadicalState::None)
        );
        assert_eq!(parsed[2].isotope, Some(2));
    }

    #[test]
    fn scales_by_nonzero_median_and_uses_nominal_units_for_isolated_atoms() {
        let atoms: Vec<_> = [0., 1., 1., 4.].map(|x| atom(x, "C", 0, 0, 0, 0)).into();
        let options = MolImportOptions {
            bond_length_pt: 15.,
            ..Default::default()
        };
        for (bonds, expected) in [
            (vec!["  1  2  1", "  2  3  1", "  3  4  1"], 30.),
            (vec![], 40.),
        ] {
            let result = import_mol_v2000(&mol(&atoms, &bonds, &[]), &options).unwrap();
            assert_eq!(
                result
                    .molecule
                    .atoms()
                    .iter()
                    .last()
                    .unwrap()
                    .position
                    .unwrap()
                    .x,
                expected
            );
        }
    }

    #[test]
    fn counts_accept_blank_version_and_report_unimplemented_version() {
        let text = mol(&[], &[], &[]).replace(" title  ", " ");
        let doc = import_mol_v2000(&text.replace(" V2000", ""), &Default::default())
            .unwrap()
            .molecule;
        assert_eq!(doc.title(), None);
        let err =
            import_mol_v2000(&text.replace("V2000", "V3000"), &Default::default()).unwrap_err();
        assert!(matches!(err,ChemError::ParseError{message,..} if message.contains("V3000")));
    }

    #[test]
    fn invalid_stereo_and_missing_list_report_fallback() {
        let atoms = [atom(1., "L", 0, 0, 0, 0), atom(2., "O", 0, 0, 0, 0)];
        let result = import_mol_v2000(
            &mol(&atoms, &["  1  2  7999  0 -1"], &[]),
            &Default::default(),
        )
        .unwrap();
        let bond = result.molecule.bonds().first().unwrap();
        assert_eq!(
            (bond.query, bond.order, bond.stereo, bond.topology),
            (
                BondQuery::DoubleOrAromatic,
                BondOrder::Double,
                BondStereo::None,
                BondTopology::Either
            )
        );
        assert_eq!(result.warnings.len(), 2);
        assert!(
            result
                .warnings
                .iter()
                .any(|w| w.code == IoWarningCode::InvalidStereoIgnored)
        );
        assert_eq!(
            result.molecule.atoms().first().unwrap().kind,
            AtomKind::Generic(GenericAtom::Any)
        );
    }

    #[test]
    fn als_maximum_width_and_negation() {
        let list_atom = atom(0., "L", 0, 0, 0, 0);
        let symbols: String = (1..=118)
            .map(|z| format!("{:<4}", element_by_z(z).unwrap().symbol))
            .collect();
        let property = format!("M  ALS 100118 T {}", symbols.trim_end());
        let mut atoms = vec![list_atom; 100];
        atoms[..99].fill(atom(0., "C", 0, 0, 0, 0));
        let result =
            import_mol_v2000(&mol(&atoms, &[], &[&property]), &Default::default()).unwrap();
        let last = result.molecule.atoms().iter().last().unwrap();
        assert!(
            matches!(&last.kind,AtomKind::List(list) if list.negated && list.elements.len()==118)
        );
        assert!(result.warnings.is_empty());
    }

    #[test]
    fn warns_when_explicit_valence_suppresses_mol_implied_hydrogens() {
        let atoms = [atom(0., "C", 0, 0, 3, 0)];
        let parsed = import_mol_v2000(
            &mol(&atoms, &[], &["M  RAD  1   1   2"]),
            &Default::default(),
        )
        .unwrap();
        assert_eq!(
            parsed.molecule.atoms().first().unwrap().explicit_valence,
            Some(3)
        );
        assert!(
            parsed
                .warnings
                .iter()
                .any(|w| w.code == IoWarningCode::FeatureOmitted)
        );
    }

    #[test]
    fn groups_preserve_ports_and_report_unsupported_records() {
        let atoms: Vec<_> = (0..4)
            .map(|i| atom(f64::from(i), "C", 0, 0, 0, 0))
            .collect();
        let text = mol(
            &atoms,
            &["  1  2  1", "  2  3  1", "  3  4  1"],
            &[
                "M  STY  2   1 SUP   2 SRU",
                "M  SAL   1  2   2   3",
                "M  SAL   2  1   4",
                "M  SBL   1  2   3   1",
                "M  SMT   1 a b",
                "M  SAP   1  2   3   4 1    2   1 2 ",
                "M  SDS EXP  1   1",
                "M  SDI   1  4    1.0000    2.0000    3.0000    4.0000",
                "M  FOO  0",
            ],
        );
        let parsed = import_mol_v2000(&text, &Default::default()).unwrap();
        assert_eq!(parsed.sup_sgroups.len(), 1);
        let group = &parsed.sup_sgroups[0];
        assert_eq!(group.label, "a b");
        assert_eq!(group.bonds, [2, 0]);
        assert_eq!(group.atoms, [1, 2]);
        assert_eq!(
            group
                .attachment_points
                .iter()
                .map(|p| (p.atom, p.leaving_atom, p.id.as_str()))
                .collect::<Vec<_>>(),
            [(2, Some(3), "1"), (1, Some(0), "2")]
        );
        assert!(
            parsed
                .warnings
                .iter()
                .any(|w| w.code == IoWarningCode::UnsupportedSgroupType)
        );
        assert!(parsed.warnings.iter().any(|w| w.message.contains("SDI")));
        assert!(parsed.warnings.iter().any(|w| w.message.contains("FOO")));
    }

    #[test]
    fn rejects_malformed_records() {
        let atoms = [atom(1., "C", 0, 0, 0, 0)];
        for bad in [
            mol(&atoms, &["  0  1  1"], &[]),
            mol(&atoms, &[], &["M  CHG  2   1   1"]),
            mol(&atoms, &[], &[]).replace("M  END", ""),
            mol(&atoms, &[], &[]).replace("    1.0000", "       NaN"),
        ] {
            assert!(import_mol_v2000(&bad, &Default::default()).is_err());
        }
    }
}
