//! MDL V3000 connection tables (FR-6.2.1.1, FR-6.2.1.4).

use std::collections::{BTreeMap, BTreeSet};
use std::str::FromStr;

use super::{IoWarning, IoWarningCode, MdlVersion, MolImportOptions, MolImportResult, v2000};
use crate::data::elements::element_by_symbol;
use crate::{
    Atom, AtomKind, AtomList, Bond, BondOrder, BondQuery, BondStereo, BondTopology, ChemError,
    ChemResult, GenericAtom, MolBuilder, MultiCenterBond, MultiCenterKind, PointPt, QueryCount,
    RadicalState, StereoGroup, StereoGroupKind,
};

fn malformed(message: impl Into<String>) -> ChemError {
    ChemError::ParseError {
        format: "MDL V3000".into(),
        message: message.into(),
    }
}

fn number<T: FromStr>(s: &str, name: &str) -> ChemResult<T> {
    s.parse()
        .map_err(|_| malformed(format!("invalid {name}: {s:?}")))
}

fn warning(warnings: &mut Vec<IoWarning>, code: IoWarningCode, message: impl Into<String>) {
    warnings.push(IoWarning {
        code,
        message: message.into(),
    });
}

fn logical_lines(input: &str) -> ChemResult<Vec<String>> {
    let mut physical = input.lines();
    let mut lines = Vec::new();
    while let Some(raw) = physical.next() {
        let mut line = String::new();
        let mut raw = raw;
        loop {
            let part = raw
                .strip_prefix("M  V30 ")
                .ok_or_else(|| malformed("missing M  V30 prefix"))?;
            if let Some(part) = part.trim_end().strip_suffix('-') {
                line.push_str(part);
                raw = physical
                    .next()
                    .ok_or_else(|| malformed("unterminated line continuation"))?;
            } else {
                line.push_str(part.trim_end());
                break;
            }
        }
        lines.push(line);
    }
    Ok(lines)
}

/// Split at whitespace outside strings and counted lists. Doubled quotes encode a literal quote.
fn tokens(line: &str) -> ChemResult<Vec<String>> {
    let mut fields = Vec::new();
    let mut chars = line.chars().peekable();
    let (mut in_string, mut depth, mut started) = (false, 0usize, false);
    let mut token = String::new();
    while let Some(c) = chars.next() {
        match c {
            '"' if in_string && chars.next_if_eq(&'"').is_some() => {
                token.push('"');
                if depth != 0 {
                    token.push('"');
                }
            }
            '"' => {
                in_string = !in_string;
                if depth != 0 {
                    token.push('"');
                }
            }
            '(' if !in_string => {
                depth += 1;
                token.push(c);
            }
            ')' if !in_string => {
                depth = depth
                    .checked_sub(1)
                    .ok_or_else(|| malformed("unmatched closing parenthesis"))?;
                token.push(c);
            }
            c if !in_string && depth == 0 && c.is_whitespace() => {
                if started {
                    fields.push(std::mem::take(&mut token));
                }
                started = false;
                continue;
            }
            _ => token.push(c),
        }
        started = true;
    }
    if in_string || depth != 0 {
        return Err(malformed("unterminated quoted string or counted list"));
    }
    if started {
        fields.push(token);
    }
    Ok(fields)
}

fn counted(value: &str) -> ChemResult<Vec<&str>> {
    let mut entries = value
        .strip_prefix('(')
        .and_then(|s| s.strip_suffix(')'))
        .ok_or_else(|| malformed("expected parenthesized list"))?
        .split_whitespace();
    let count: usize = number(
        entries
            .next()
            .ok_or_else(|| malformed("missing list count"))?,
        "list count",
    )?;
    let fields: Vec<_> = entries.collect();
    if fields.len() != count {
        return Err(malformed("counted list size mismatch"));
    }
    Ok(fields)
}

fn property(s: &str) -> ChemResult<(&str, &str)> {
    s.split_once('=')
        .ok_or_else(|| malformed(format!("invalid property {s:?}")))
}

fn index(s: &str) -> ChemResult<u32> {
    let id = number(s, "record index")?;
    if id == 0 {
        return Err(malformed("expected a positive index"));
    }
    Ok(id)
}

fn lookup<T: Copy>(ids: &BTreeMap<u32, T>, s: &str) -> ChemResult<T> {
    ids.get(&index(s)?)
        .copied()
        .ok_or_else(|| malformed(format!("unknown reference {s}")))
}

fn atom_for_symbol(symbol: &str, pos: PointPt) -> ChemResult<Atom> {
    let (negated, list) = symbol
        .strip_prefix("NOT ")
        .map_or((false, symbol), |s| (true, s));
    let kind = match symbol {
        "A" => AtomKind::Generic(GenericAtom::AnyHeavy),
        "Q" => AtomKind::Generic(GenericAtom::Hetero),
        "*" => AtomKind::Generic(GenericAtom::Any),
        _ if list.starts_with('[') => {
            let elements = list
                .strip_prefix('[')
                .and_then(|s| s.strip_suffix(']'))
                .ok_or_else(|| malformed("unterminated atom list"))?
                .split(',')
                .map(|s| Ok(element_by_symbol(s.trim())?.atomic_number))
                .collect::<ChemResult<Vec<_>>>()?;
            AtomKind::List(AtomList::new(elements, negated)?)
        }
        _ => return Atom::from_symbol(symbol).map(|a| a.with_position(pos)),
    };
    Ok(Atom::with_kind(kind)?.with_position(pos))
}

struct ReadAtom {
    atom: Atom,
    xyz: [f64; 3],
    cfg: u8,
    plain_dummy: bool,
}

fn query_count(value: &str, ring: bool) -> ChemResult<Option<QueryCount>> {
    let limit = if ring { 4 } else { 6 };
    Ok(match number::<i8>(value, "query count")? {
        -2 => Some(QueryCount::AsDrawn),
        -1 => Some(QueryCount::Exact(0)),
        0 => None,
        n if n == limit => Some(QueryCount::AtLeast(n as u8)),
        n if ((if ring { 2 } else { 1 })..limit).contains(&n) => Some(QueryCount::Exact(n as u8)),
        _ => return Err(malformed("invalid query count")),
    })
}

fn read_atom(id: usize, row: &[String], warnings: &mut Vec<IoWarning>) -> ChemResult<ReadAtom> {
    let [_, symbol, rest @ ..] = row else {
        return Err(malformed("truncated atom record"));
    };
    let (symbol, rest) = if symbol == "NOT" {
        let (list, rest) = rest
            .split_first()
            .ok_or_else(|| malformed("missing negated list"))?;
        (format!("NOT {list}"), rest)
    } else {
        (symbol.clone(), rest)
    };
    let [x, y, z, map, props @ ..] = rest else {
        return Err(malformed("truncated atom coordinates"));
    };
    let xyz: [f64; 3] = [number(x, "x")?, number(y, "y")?, number(z, "z")?];
    if !xyz.iter().all(|x| x.is_finite()) {
        return Err(malformed("nonfinite atom coordinate"));
    }
    let mut atom = atom_for_symbol(&symbol, PointPt::new(xyz[0], xyz[1]))?;
    let map = number(map, "atom map")?;
    atom.atom_map = (map != 0).then_some(map);
    let mut cfg = 0;
    for prop in props {
        let (key, value) = property(prop)?;
        match key {
            "CLASS" => {
                let number = number(value, "atom class")?;
                atom.atom_map = (number != 0).then_some(number);
            }
            "CHG" => atom.formal_charge = number(value, "formal charge")?,
            "RAD" => {
                atom.radical = match value {
                    "1" => RadicalState::DiradicalSinglet,
                    "2" => RadicalState::Monoradical,
                    "3" => RadicalState::DiradicalTriplet,
                    "0" => RadicalState::None,
                    _ => return Err(malformed("invalid radical")),
                }
            }
            "MASS" => atom.isotope = Some(number(value, "isotope mass")?),
            "CFG" => {
                cfg = number(value, "atom stereo")?;
                if cfg > 3 {
                    return Err(malformed("invalid atom stereo"));
                }
            }
            "VAL" => {
                atom.explicit_valence = match number(value, "valence")? {
                    -1 => Some(0),
                    0 => None,
                    n @ 1..=14 => Some(n as u8),
                    _ => return Err(malformed("invalid atom valence")),
                }
            }
            "SUBST" => atom.query.substitution_count = query_count(value, false)?,
            "RBCNT" => atom.query.ring_bond_count = query_count(value, true)?,
            "UNSAT" => {
                atom.query.unsaturated = match value {
                    "0" => false,
                    "1" => true,
                    _ => return Err(malformed("invalid UNSAT")),
                }
            }
            "HCOUNT" => {
                number::<i32>(value, "HCOUNT")?;
                warning(
                    warnings,
                    IoWarningCode::FeatureOmitted,
                    format!("Omitted HCOUNT on atom {id}"),
                );
            }
            _ => warning(
                warnings,
                IoWarningCode::UnsupportedPropertyLine,
                format!("Ignored atom property {key}"),
            ),
        }
    }
    Ok(ReadAtom {
        atom,
        xyz,
        cfg,
        plain_dummy: symbol == "*" && map == 0 && props.is_empty(),
    })
}

struct ReadBond {
    bond: Bond,
    endpts: Option<Vec<usize>>,
    attach: Option<MultiCenterKind>,
}

fn read_bond(
    id: usize,
    row: &[String],
    atoms: &BTreeMap<u32, usize>,
    warnings: &mut Vec<IoWarning>,
) -> ChemResult<ReadBond> {
    let [_, kind, a, b, props @ ..] = row else {
        return Err(malformed("truncated bond"));
    };
    let (order, query) = match kind.as_str() {
        "1" => (BondOrder::Single, None),
        "2" => (BondOrder::Double, None),
        "3" => (BondOrder::Triple, None),
        "4" => (BondOrder::Aromatic, None),
        "5" => (BondOrder::Single, Some(BondQuery::SingleOrDouble)),
        "6" => (BondOrder::Single, Some(BondQuery::SingleOrAromatic)),
        "7" => (BondOrder::Double, Some(BondQuery::DoubleOrAromatic)),
        "8" => (BondOrder::Single, Some(BondQuery::Any)),
        "9" => (BondOrder::Dative, None),
        "10" => (BondOrder::Hydrogen, None),
        _ => return Err(malformed("unsupported bond type")),
    };
    let mut bond = Bond::new(lookup(atoms, a)?, lookup(atoms, b)?, order);
    bond.query = query.unwrap_or_default();
    let mut endpts = None;
    let mut attach = None;
    for prop in props {
        let (key, value) = property(prop)?;
        match key {
            "CFG" => {
                let stereo = match value {
                    "0" => Some(BondStereo::None),
                    "1" => Some(BondStereo::Up),
                    "2" if order == BondOrder::Double => Some(BondStereo::CrossedDouble),
                    "2" => Some(BondStereo::Either),
                    "3" => Some(BondStereo::Down),
                    _ => None,
                };
                if let Some(stereo) = stereo.filter(|s| {
                    s.is_compatible_with(order) && (query.is_none() || *s == BondStereo::None)
                }) {
                    bond.stereo = stereo;
                } else {
                    warning(
                        warnings,
                        IoWarningCode::InvalidStereoIgnored,
                        format!("Ignored CFG={value} on bond {id}"),
                    );
                }
            }
            "TOPO" => {
                bond.topology = match value {
                    "0" => BondTopology::Either,
                    "1" => BondTopology::Ring,
                    "2" => BondTopology::Chain,
                    _ => return Err(malformed("invalid bond topology")),
                }
            }
            "ENDPTS" => {
                endpts = Some(
                    counted(value)?
                        .into_iter()
                        .map(|x| lookup(atoms, x))
                        .collect::<ChemResult<_>>()?,
                )
            }
            "ATTACH" => {
                attach = Some(match value {
                    "ALL" => MultiCenterKind::Coordination,
                    "ANY" => MultiCenterKind::VariableAttachment,
                    _ => return Err(malformed("invalid attachment mode")),
                })
            }
            _ => warning(
                warnings,
                IoWarningCode::UnsupportedPropertyLine,
                format!("Ignored bond property {key}"),
            ),
        }
    }
    Ok(ReadBond {
        bond,
        endpts,
        attach,
    })
}
#[derive(Default)]
struct Blocks {
    atoms: Rows,
    bonds: Rows,
    groups: Rows,
    collections: Rows,
}

fn blocks(input: &str, warnings: &mut Vec<IoWarning>) -> ChemResult<Blocks> {
    let lines = logical_lines(input)?;
    let [begin, counts, body @ .., end] = lines.as_slice() else {
        return Err(malformed("incomplete CTAB"));
    };
    if begin != "BEGIN CTAB" || end != "END CTAB" {
        return Err(malformed("missing CTAB boundaries"));
    }
    let counts = tokens(counts)?;
    let [keyword, a, b, s, constraints, chiral] = counts.as_slice() else {
        return Err(malformed("invalid CTAB counts"));
    };
    if keyword != "COUNTS" {
        return Err(malformed("missing CTAB counts"));
    }
    let expected: [usize; 3] = [
        number(a, "atom count")?,
        number(b, "bond count")?,
        number(s, "Sgroup count")?,
    ];
    number::<usize>(constraints, "constraint count")?;
    number::<usize>(chiral, "chiral flag")?;
    let mut result = Blocks::default();
    let mut body = body.iter();
    let mut seen = BTreeSet::new();
    while let Some(begin) = body.next() {
        let section = begin
            .strip_prefix("BEGIN ")
            .ok_or_else(|| malformed("expected section start"))?;
        if !seen.insert(section) {
            return Err(malformed(format!("duplicate {section} block")));
        }
        let mut destination = match section {
            "ATOM" => Some(&mut result.atoms),
            "BOND" => Some(&mut result.bonds),
            "COLLECTION" => Some(&mut result.collections),
            "SGROUP" => Some(&mut result.groups),
            _ => {
                warning(
                    warnings,
                    IoWarningCode::UnsupportedPropertyLine,
                    format!("Skipped {section} block"),
                );
                None
            }
        };
        loop {
            let row = body
                .next()
                .ok_or_else(|| malformed(format!("unterminated {section} block")))?;
            if let Some(name) = row.strip_prefix("END ") {
                if name != section {
                    return Err(malformed("mismatched section end"));
                }
                break;
            }
            if row.starts_with("BEGIN ") {
                return Err(malformed("unexpected nested block"));
            }
            if let Some(rows) = &mut destination {
                rows.push(tokens(row)?);
            }
        }
    }
    if expected != [result.atoms.len(), result.bonds.len(), result.groups.len()] {
        return Err(malformed("CTAB counts do not match records"));
    }
    Ok(result)
}

fn read_sup(
    row: &[String],
    atoms: &BTreeMap<u32, usize>,
    bonds: &BTreeMap<u32, usize>,
    warnings: &mut Vec<IoWarning>,
) -> ChemResult<Option<v2000::SupRecord>> {
    let [id, kind, external_id, props @ ..] = row else {
        return Err(malformed("truncated Sgroup"));
    };
    number::<u32>(external_id, "external Sgroup index")?;
    if kind != "SUP" {
        warning(
            warnings,
            IoWarningCode::UnsupportedSgroupType,
            format!("Skipped group {id} of type {kind}"),
        );
        return Ok(None);
    }
    let mut group = v2000::SupRecord::default();
    for prop in props {
        let (key, value) = property(prop)?;
        match key {
            "ATOMS" => {
                for s in counted(value)? {
                    group.atoms.push(lookup(atoms, s)?);
                }
            }
            "BONDS" | "XBONDS" => {
                for s in counted(value)? {
                    group.crossing.push(lookup(bonds, s)?);
                }
            }
            "LABEL" => group.label = value.to_owned(),
            "SAP" => {
                let body = value
                    .strip_prefix('(')
                    .and_then(|s| s.strip_suffix(')'))
                    .ok_or_else(|| malformed("expected SAP list"))?;
                let fields = tokens(body)?;
                let [count, port, leaving, ident] = fields.as_slice() else {
                    return Err(malformed("invalid SAP list"));
                };
                if number::<usize>(count, "SAP count")? != 3 {
                    return Err(malformed("invalid SAP count"));
                }
                let outside = if *leaving == "0" {
                    None
                } else {
                    Some(lookup(atoms, leaving)?)
                };
                group
                    .ports
                    .push((lookup(atoms, port)?, outside, (*ident).to_owned()));
            }
            "BRKXYZ" => group.has_brackets = true,
            _ => warning(
                warnings,
                IoWarningCode::UnsupportedPropertyLine,
                format!("Ignored SUP property {key}"),
            ),
        }
    }
    Ok(Some(group))
}

fn read_collection(
    row: &[String],
    atoms: &BTreeMap<u32, usize>,
    groups: &mut BTreeMap<usize, (StereoGroupKind, u16)>,
    warnings: &mut Vec<IoWarning>,
) -> ChemResult<()> {
    let (name, props) = row
        .split_first()
        .ok_or_else(|| malformed("empty collection"))?;
    let group = if name == "MDLV30/STEABS" {
        (StereoGroupKind::Abs, 0)
    } else if let Some(id) = name.strip_prefix("MDLV30/STERAC") {
        (StereoGroupKind::And, number(id, "stereo group number")?)
    } else if let Some(id) = name.strip_prefix("MDLV30/STEREL") {
        (StereoGroupKind::Or, number(id, "stereo group number")?)
    } else {
        warning(
            warnings,
            IoWarningCode::UnsupportedPropertyLine,
            format!("Skipped collection {name}"),
        );
        return Ok(());
    };
    for prop in props {
        let (key, value) = property(prop)?;
        if key == "ATOMS" {
            for s in counted(value)? {
                if groups.insert(lookup(atoms, s)?, group).is_some() {
                    return Err(malformed("duplicate stereo group membership"));
                }
            }
        } else {
            warning(
                warnings,
                IoWarningCode::UnsupportedPropertyLine,
                format!("Ignored collection property {key}"),
            );
        }
    }
    Ok(())
}

fn register<T>(map: &mut BTreeMap<u32, T>, row: &[String], id: T) -> ChemResult<()> {
    let key = index(row.first().ok_or_else(|| malformed("empty record"))?)?;
    if map.insert(key, id).is_some() {
        return Err(malformed(format!("duplicate index {key}")));
    }
    Ok(())
}

pub(super) fn import_ctab_v3000(
    input: &str,
    options: &MolImportOptions,
    is_3d: bool,
) -> ChemResult<MolImportResult> {
    let mut builder = MolBuilder::new();
    let mut warnings = Vec::new();
    let data = blocks(input, &mut warnings)?;
    let mut atom_ids = BTreeMap::new();
    let mut atoms = BTreeMap::new();
    for row in data.atoms {
        let id = atoms.len();
        register(&mut atom_ids, &row, id)?;
        atoms.insert(id, read_atom(id, &row, &mut warnings)?);
    }
    let mut bond_ids = BTreeMap::new();
    let mut bonds = Vec::new();
    let mut degree = BTreeMap::<usize, usize>::new();
    let mut referenced = BTreeSet::new();
    for row in data.bonds {
        let id = bonds.len();
        register(&mut bond_ids, &row, id)?;
        let record = read_bond(id, &row, &atom_ids, &mut warnings)?;
        for end in [record.bond.from, record.bond.to] {
            *degree.entry(end).or_default() += 1;
        }
        if let Some(targets) = &record.endpts {
            referenced.extend(targets);
        }
        bonds.push(record);
    }
    let mut stereo_groups = BTreeMap::new();
    for row in data.collections {
        read_collection(&row, &atom_ids, &mut stereo_groups, &mut warnings)?;
    }
    referenced.extend(stereo_groups.keys().copied());
    let mut sgroup_ids = BTreeMap::new();
    let mut sgroups = Vec::new();
    let mut crossing = BTreeSet::new();
    for row in data.groups {
        register(&mut sgroup_ids, &row, ())?;
        if let Some(group) = read_sup(&row, &atom_ids, &bond_ids, &mut warnings)? {
            referenced.extend(group.atoms.iter().copied());
            for (port, leaving, _) in &group.ports {
                referenced.insert(*port);
                referenced.extend(*leaving);
            }
            crossing.extend(group.crossing.iter().copied());
            sgroups.push(group);
        }
    }
    let mut multi = Vec::new();
    let mut ordinary = Vec::new();
    let mut dense_bonds = BTreeMap::new();
    for (bond_id, record) in bonds.into_iter().enumerate() {
        let bond = record.bond;
        let convertible = |id: &usize| {
            atoms.get(id).is_some_and(|a| a.plain_dummy)
                && degree.get(id) == Some(&1)
                && !referenced.contains(id)
        };
        let mut dummies = [bond.from, bond.to].into_iter().filter(convertible);
        if let (Some(kind), Some(targets), Some(dummy), None) = (
            record.attach,
            &record.endpts,
            dummies.next(),
            dummies.next(),
        ) && !crossing.contains(&bond_id)
            && !bond.is_query()
            && bond.stereo == BondStereo::None
        {
            let anchor = if dummy == bond.from {
                bond.to
            } else {
                bond.from
            };
            multi.push(MultiCenterBond::new(kind, anchor, targets.clone()));
            atoms.remove(&dummy);
        } else {
            if record.attach.is_some() || record.endpts.is_some() {
                warning(
                    &mut warnings,
                    IoWarningCode::FeatureOmitted,
                    format!(
                        "Kept ordinary bond {} and omitted multi-center attachment",
                        bond_id
                    ),
                );
            }
            dense_bonds.insert(bond_id, ordinary.len());
            ordinary.push(bond);
        }
    }
    let mut lengths: Vec<_> = ordinary
        .iter()
        .filter(|b| b.order.is_covalent())
        .map(|b| {
            let a = atoms[&b.from].xyz;
            let z = atoms[&b.to].xyz;
            (a[0] - z[0]).hypot(a[1] - z[1])
        })
        .filter(|n| *n > 0.)
        .collect();
    lengths.sort_unstable_by(f64::total_cmp);
    let median = if lengths.is_empty() {
        1.5
    } else {
        lengths[(lengths.len() - 1) / 2].midpoint(lengths[lengths.len() / 2])
    };
    let scale = options.bond_length_pt / median;
    let xyz: Vec<_> = atoms.values().map(|a| a.xyz).collect();
    let has_wedges = ordinary.iter().any(|b| {
        matches!(
            b.stereo,
            BondStereo::Up | BondStereo::Down | BondStereo::Either
        )
    });
    let has_3d = is_3d || xyz.iter().any(|a| a[2].abs() > 1e-4);
    let perceived_3d = options.perceive_3d_stereo && has_3d && !has_wedges;
    let mut dense_atoms = BTreeMap::new();
    for (id, mut a) in atoms {
        if a.cfg != 0 && !perceived_3d && !has_wedges {
            warning(
                &mut warnings,
                IoWarningCode::InvalidStereoIgnored,
                format!("Ignored atom CFG={} for {}", a.cfg, id),
            );
        }
        a.atom.position = Some(PointPt::new(a.xyz[0] * scale, a.xyz[1] * scale));
        dense_atoms.insert(id, builder.add_atom(a.atom));
    }
    for mut bond in ordinary {
        bond.from = dense_atoms[&bond.from];
        bond.to = dense_atoms[&bond.to];
        builder.add_bond(bond);
    }
    for mut bond in multi {
        bond.anchor = dense_atoms[&bond.anchor];
        for id in &mut bond.targets {
            *id = dense_atoms[id];
        }
        builder.add_multi_center_bond(bond);
    }
    let mut groups = BTreeMap::<_, Vec<_>>::new();
    for (id, key) in stereo_groups {
        groups.entry(key).or_default().push(dense_atoms[&id]);
    }
    for ((kind, number), atoms) in groups {
        builder.add_stereo_group(StereoGroup::new(kind, number, atoms));
    }
    let mut molecule = builder.build()?;
    if perceived_3d {
        super::stereo3d::perceive(&mut molecule, &xyz, &mut warnings, options.bond_length_pt)?;
    }
    let mut sup_sgroups = Vec::new();
    for mut group in sgroups {
        for id in &mut group.atoms {
            *id = dense_atoms[id];
        }
        for id in &mut group.crossing {
            *id = dense_bonds[id];
        }
        for (atom, leaving, _) in &mut group.ports {
            *atom = dense_atoms[atom];
            *leaving = leaving.map(|id| dense_atoms[&id]);
        }
        sup_sgroups.push(v2000::finish_sup(&molecule, group, &mut warnings)?);
    }
    Ok(MolImportResult {
        molecule,
        sup_sgroups,
        warnings,
        detected_version: MdlVersion::V3000,
        perceived_3d,
    })
}

pub(super) fn import_mol_v3000(
    input: &str,
    options: &MolImportOptions,
) -> ChemResult<MolImportResult> {
    let mut lines = input.lines();
    let title = lines
        .next()
        .ok_or_else(|| malformed("missing MOL title"))?
        .trim();
    let program = lines.next().ok_or_else(|| malformed("missing program"))?;
    lines.next().ok_or_else(|| malformed("missing comment"))?;
    lines
        .next()
        .ok_or_else(|| malformed("missing counts line"))?;
    let mut ctab = String::new();
    loop {
        let line = lines.next().ok_or_else(|| malformed("missing M  END"))?;
        if line.trim_end() == "M  END" {
            break;
        }
        ctab.push_str(line);
        ctab.push('\n');
    }
    let mut result = import_ctab_v3000(
        &ctab,
        options,
        program.get(20..22) == Some("3D") || program.split_whitespace().last() == Some("3D"),
    )?;
    if !title.is_empty() {
        result.molecule = result.molecule.to_builder().with_title(title).build()?;
    }
    Ok(result)
}

pub(super) use write_v3000::{export_ctab_v3000, export_mol_v3000};

mod write_v3000 {
    use crate::io::mdl::{
        self, IoWarning, IoWarningCode, MdlVersion, MolExportOptions, MolExportResult,
    };
    use crate::{
        Atom, AtomKind, BondOrder, BondStereo, BondTopology, ChemError, ChemResult, GenericAtom,
        Molecule, MultiCenterKind, QueryCount, RadicalState, StereoGroupKind,
    };
    use std::collections::BTreeMap;

    fn invalid(message: impl Into<String>) -> ChemError {
        ChemError::FormatError {
            format: "MDL MOL V3000".into(),
            message: message.into(),
        }
    }

    fn omitted(warnings: &mut Vec<IoWarning>, message: impl Into<String>) {
        warnings.push(IoWarning {
            code: IoWarningCode::FeatureOmitted,
            message: message.into(),
        });
    }

    // Split the byte stream only at UTF-8 boundaries. V30 continuation removes
    // both the hyphen and the next prefix, including inside a quoted value.
    fn line(text: &mut String, mut data: &str) {
        const PREFIX: &str = "M  V30 ";
        while data.len() + PREFIX.len() > 80 {
            let at = data.floor_char_boundary(80 - PREFIX.len() - 1);
            text.push_str(PREFIX);
            text.push_str(&data[..at]);
            text.push_str("-\n");
            data = &data[at..];
        }
        text.push_str(PREFIX);
        text.push_str(data);
        text.push('\n');
    }

    fn indices(ids: impl Iterator<Item = usize>) -> String {
        let values: Vec<_> = ids.map(|i| i.to_string()).collect();
        format!("({} {})", values.len(), values.join(" "))
    }

    fn query_count(value: QueryCount, min_exact: u8, threshold: u8) -> Option<i16> {
        match value {
            QueryCount::AsDrawn => Some(-2),
            QueryCount::Exact(0) => Some(-1),
            QueryCount::Exact(n) if (min_exact..threshold).contains(&n) => Some(n.into()),
            QueryCount::AtLeast(n) if n == threshold => Some(n.into()),
            _ => None,
        }
    }

    fn atom_line(
        atom: &Atom,
        index: usize,
        scale: f64,
        warnings: &mut Vec<IoWarning>,
    ) -> ChemResult<String> {
        let kind = match &atom.kind {
            AtomKind::Generic(generic @ (GenericAtom::Metal | GenericAtom::Halogen)) => {
                let elements = (1..=118).filter(|&z| generic.matches_element(z)).collect();
                crate::AtomList::new(elements, false)?.label()
            }

            kind => kind.label(),
        };
        let kind = if kind.contains(' ') {
            format!("\"{kind}\"")
        } else {
            kind
        };
        let (x, y) = (
            atom.position.unwrap_or_default().x * scale,
            atom.position.unwrap_or_default().y * scale,
        );
        if !x.is_finite() || !y.is_finite() {
            return Err(invalid("nonfinite scaled coordinate"));
        }
        let mut out = format!(
            "{index} {kind} {x:.8} {y:.8} 0 {}",
            atom.atom_map.unwrap_or_default()
        );
        if atom.formal_charge != 0 {
            out.push_str(&format!(" CHG={}", atom.formal_charge));
        }
        if let Some(mass) = atom.isotope {
            out.push_str(&format!(" MASS={mass}"));
        }
        match atom.radical {
            RadicalState::DiradicalSinglet => out.push_str(" RAD=1"),
            RadicalState::Monoradical => out.push_str(" RAD=2"),
            RadicalState::DiradicalTriplet => out.push_str(" RAD=3"),
            RadicalState::None => {}
        }
        match atom.explicit_valence {
            Some(0) => out.push_str(" VAL=-1"),
            Some(n @ 1..=14) => out.push_str(&format!(" VAL={n}")),
            Some(_) => omitted(
                warnings,
                format!("explicit valence on atom {} exceeds 14", index),
            ),
            None => {}
        }
        for (tag, count, min_exact, threshold) in [
            ("SUBST", atom.query.substitution_count, 1, 6),
            ("RBCNT", atom.query.ring_bond_count, 2, 4),
        ] {
            if let Some(value) = count {
                if let Some(n) = query_count(value, min_exact, threshold) {
                    out.push_str(&format!(" {tag}={n}"));
                } else {
                    omitted(
                        warnings,
                        format!("unrepresentable {tag} count on atom {}", index),
                    );
                }
            }
        }
        if atom.query.unsaturated {
            out.push_str(" UNSAT=1");
        }
        if atom.query.aromaticity.is_some() {
            omitted(
                warnings,
                format!("aromaticity query on atom {} omitted", index),
            );
        }
        if atom.explicit_lone_pairs.is_some() {
            omitted(
                warnings,
                format!("explicit lone pairs on atom {} omitted", index),
            );
        }
        Ok(out)
    }

    fn write_groups(
        out: &mut String,
        groups: &[mdl::MdlSupSgroup],
        bonds_by_id: &BTreeMap<usize, usize>,
    ) -> ChemResult<()> {
        line(out, "BEGIN SGROUP");
        for (i, group) in groups.iter().enumerate() {
            if group.label.contains(['\r', '\n', '\0']) {
                return Err(invalid("SUP label contains a line break or NUL"));
            }
            let members = indices(group.atoms.iter().map(|id| id + 1));
            let mut record = format!("{} SUP 0 ATOMS={members}", i + 1);
            if !group.bonds.is_empty() {
                let bonds = group
                    .bonds
                    .iter()
                    .map(|i| {
                        bonds_by_id
                            .get(i)
                            .copied()
                            .ok_or_else(|| invalid("SUP references an omitted bond"))
                    })
                    .collect::<ChemResult<Vec<_>>>()?;
                record.push_str(&format!(" XBONDS={}", indices(bonds.into_iter())));
            }
            record.push_str(&format!(" LABEL=\"{}\"", group.label.replace('"', "\"\"")));
            for p in &group.attachment_points {
                let ident = if p.id.is_empty()
                    || p.id
                        .chars()
                        .any(|c| c.is_whitespace() || matches!(c, '(' | ')' | '"'))
                {
                    format!("\"{}\"", p.id.replace('"', "\"\""))
                } else {
                    p.id.clone()
                };
                record.push_str(&format!(
                    " SAP=(3 {} {} {})",
                    p.atom + 1,
                    p.leaving_atom.map_or(0, |i| i + 1),
                    ident
                ));
            }
            line(out, &record);
        }
        line(out, "END SGROUP");
        Ok(())
    }

    pub(crate) fn export_ctab_v3000(
        molecule: &Molecule,
        options: &MolExportOptions,
    ) -> ChemResult<MolExportResult> {
        let mut warnings = Vec::new();

        let scale = 1.50 / options.bond_length_pt;
        let mut atoms = String::new();
        for (i, atom) in molecule.atoms().iter().enumerate() {
            line(&mut atoms, &atom_line(atom, i + 1, scale, &mut warnings)?);
        }
        let mut bonds = String::new();
        let mut bond_indices = BTreeMap::new();
        for (bond_id, bond) in molecule.bonds().iter().enumerate() {
            let code = match bond.order {
                BondOrder::Dative => 9,
                BondOrder::Hydrogen => 10,
                _ => match mdl::v2000::bond_code(bond) {
                    Some(code) => code,
                    None => {
                        omitted(
                            &mut warnings,
                            format!("{:?} bond {} omitted", bond.order, bond_id),
                        );
                        continue;
                    }
                },
            };
            let index = bond_indices.len() + 1;
            bond_indices.insert(bond_id, index);
            let mut row = format!("{index} {code} {} {}", bond.from + 1, bond.to + 1);
            match bond.stereo {
                BondStereo::None => {}
                BondStereo::Up => row.push_str(" CFG=1"),
                BondStereo::Either | BondStereo::CrossedDouble => row.push_str(" CFG=2"),
                BondStereo::Down => row.push_str(" CFG=3"),
                _ => omitted(
                    &mut warnings,
                    format!("perspective on bond {} omitted", bond_id),
                ),
            }
            match bond.topology {
                BondTopology::Either => {}
                BondTopology::Ring => row.push_str(" TOPO=1"),
                BondTopology::Chain => row.push_str(" TOPO=2"),
            }
            line(&mut bonds, &row);
        }
        for (i, multi) in molecule.multi_center_bonds().iter().enumerate() {
            let dummy = molecule.atom_count() + i + 1;
            let (mut x, mut y) = (0., 0.);
            for target in &multi.targets {
                let pos = molecule.atoms()[*target].position.unwrap_or_default();
                x += pos.x * scale / multi.targets.len() as f64;
                y += pos.y * scale / multi.targets.len() as f64;
            }
            if !x.is_finite() || !y.is_finite() {
                return Err(invalid("nonfinite dummy atom centroid"));
            }
            line(&mut atoms, &format!("{dummy} * {x:.8} {y:.8} 0 0"));
            let (code, attach) = match multi.kind {
                MultiCenterKind::Coordination => (9, "ALL"),
                MultiCenterKind::VariableAttachment => (1, "ANY"),
            };
            let targets = indices(multi.targets.iter().map(|id| id + 1));
            line(
                &mut bonds,
                &format!(
                    "{} {code} {} {dummy} ENDPTS={targets} ATTACH={attach}",
                    bond_indices.len() + i + 1,
                    multi.anchor + 1
                ),
            );
        }

        let mut out = String::new();
        line(&mut out, "BEGIN CTAB");
        let n_multi = molecule.multi_center_bonds().len();
        let groups = options.sup_sgroups.len();
        line(
            &mut out,
            &format!(
                "COUNTS {} {} {groups} 0 0",
                molecule.atom_count() + n_multi,
                bond_indices.len() + n_multi
            ),
        );
        line(&mut out, "BEGIN ATOM");
        out.push_str(&atoms);
        line(&mut out, "END ATOM");
        if !bonds.is_empty() {
            line(&mut out, "BEGIN BOND");
            out.push_str(&bonds);
            line(&mut out, "END BOND");
        }
        if groups > 0 {
            write_groups(&mut out, &options.sup_sgroups, &bond_indices)?;
        }
        if !molecule.stereo_groups().is_empty() {
            line(&mut out, "BEGIN COLLECTION");
            for group in molecule.stereo_groups() {
                let n = group.group_number;
                let name = match group.kind {
                    StereoGroupKind::Abs => "STEABS".to_owned(),
                    StereoGroupKind::Or => format!("STEREL{n}"),
                    StereoGroupKind::And => format!("STERAC{n}"),
                };
                line(
                    &mut out,
                    &format!(
                        "MDLV30/{name} ATOMS={}",
                        indices(group.atoms.iter().map(|i| i + 1))
                    ),
                );
            }
            line(&mut out, "END COLLECTION");
        }
        line(&mut out, "END CTAB");
        Ok(MolExportResult {
            content: out,
            warnings,
            written_version: MdlVersion::V3000,
        })
    }

    pub(crate) fn export_mol_v3000(
        molecule: &Molecule,
        options: &MolExportOptions,
    ) -> ChemResult<MolExportResult> {
        let mut header = mdl::mol_header(molecule.title().unwrap_or_default(), options)?;
        header.push_str("  0  0  0  0  0  0  0  0  0  0999 V3000\n");
        let mut result = export_ctab_v3000(molecule, options)?;
        header.push_str(&result.content);
        header.push_str("M  END\n");
        result.content = header;
        Ok(result)
    }
}

type Rows = Vec<Vec<String>>;
#[cfg(test)]
mod reader_tests {
    use super::*;

    fn parse(body: &str) -> ChemResult<MolImportResult> {
        let ctab = std::iter::once("BEGIN CTAB")
            .chain(body.lines())
            .chain(["END CTAB"])
            .map(|line| format!("M  V30 {line}\n"))
            .collect::<String>();
        import_ctab_v3000(&ctab, &Default::default(), false)
    }

    #[test]
    fn properties_queries_and_nonsequential_indices() {
        let result = parse("COUNTS 4 3 0 0 0\nBEGIN ATOM\n50 C 0 0 0 0 CLASS=4294967295 CHG=1 RAD=2 MASS=13 VAL=3 CFG=2 HCOUNT=1\n10 \"NOT [C,H]\" 1.5 0 0 0 SUBST=-1 RBCNT=4 UNSAT=1\n80 NOT [N,O] 3 0 0 0 SUBST=6 RBCNT=-2\n12 T 4.5 0 0 0 VAL=-1\nEND ATOM\nBEGIN BOND\n33 5 10 50 TOPO=2\n1 10 80 12\n6 9 50 80\nEND BOND").unwrap();
        let atoms: Vec<_> = result.molecule.atoms().iter().collect();
        assert_eq!(
            (atoms[0].formal_charge, atoms[0].isotope, atoms[0].radical),
            (1, Some(13), RadicalState::Monoradical)
        );
        assert_eq!(
            (atoms[0].atom_map, atoms[0].explicit_valence),
            (Some(u32::MAX), Some(3))
        );
        assert!(matches!(&atoms[1].kind, AtomKind::List(list) if list.negated));
        assert_eq!(
            atoms[1].query.substitution_count,
            Some(QueryCount::Exact(0))
        );
        assert_eq!(atoms[1].query.ring_bond_count, Some(QueryCount::AtLeast(4)));
        assert!(atoms[1].query.unsaturated);
        assert_eq!(
            atoms[2].query.substitution_count,
            Some(QueryCount::AtLeast(6))
        );
        assert_eq!(atoms[2].query.ring_bond_count, Some(QueryCount::AsDrawn));
        assert_eq!(
            (atoms[3].isotope, atoms[3].explicit_valence),
            (Some(3), Some(0))
        );
        let bonds: Vec<_> = result.molecule.bonds().iter().collect();
        assert_eq!(
            (bonds[0].query, bonds[0].topology),
            (BondQuery::SingleOrDouble, BondTopology::Chain)
        );
        assert_eq!(bonds[1].order, BondOrder::Hydrogen);
        assert_eq!(bonds[2].order, BondOrder::Dative);
        assert!(
            result
                .warnings
                .iter()
                .any(|w| w.code == IoWarningCode::InvalidStereoIgnored)
        );
        assert!(
            result
                .warnings
                .iter()
                .any(|w| w.code == IoWarningCode::FeatureOmitted)
        );
    }

    #[test]
    fn preserves_sup_ports_multiline_quoted_labels_and_collections() {
        let result = parse("COUNTS 3 2 2 0 0\nBEGIN ATOM\n4 C 0 0 0 0\n2 N 1 0 0 0\n3 O 2 0 0 0\nEND ATOM\nBEGIN BOND\n7 1 4 2 CFG=1\n8 2 2 3 CFG=2\nEND BOND\nBEGIN SGROUP\n5 SUP 0 ATOMS=(2 4 2) BONDS=(1 8) LABEL=\"a \"\"quoted\"\" -\nlabel\" SAP=(3 2 3 1)\n6 SRU 0 ATOMS=(1 3)\nEND SGROUP\nBEGIN COLLECTION\nMDLV30/STEABS ATOMS=(1 4)\nMDLV30/STERAC1 ATOMS=(1 2)\nMDLV30/STEREL9 ATOMS=(1 3)\nEND COLLECTION").unwrap();
        let doc = &result.molecule;
        let group = &result.sup_sgroups[0];
        assert_eq!(group.label, "a \"quoted\" label");
        assert_eq!(group.atoms, [0, 1]);
        assert_eq!(group.bonds, [1]);
        assert_eq!(group.attachment_points[0].atom, 1);
        assert_eq!(group.attachment_points[0].leaving_atom, Some(2));
        assert_eq!(group.attachment_points[0].id, "1");
        assert_eq!(doc.stereo_groups().len(), 3);
        assert_eq!(
            doc.bonds().iter().map(|b| b.stereo).collect::<Vec<_>>(),
            [BondStereo::Up, BondStereo::CrossedDouble]
        );
        assert!(
            result
                .warnings
                .iter()
                .any(|w| w.code == IoWarningCode::UnsupportedSgroupType)
        );
    }

    #[test]
    fn only_removes_unadorned_single_use_dummies() {
        let body = "COUNTS 4 1 0 0 0\nBEGIN ATOM\n1 Fe 0 0 0 0\n2 C 0 1 0 0\n3 C 1 0 0 0\n4 * .5 .5 0 0\nEND ATOM\nBEGIN BOND\n1 9 4 1 ENDPTS=(2 2 3) ATTACH=ALL\nEND BOND";
        for (kind, src) in [
            (MultiCenterKind::Coordination, body.into()),
            (
                MultiCenterKind::VariableAttachment,
                body.replace("9 4 1", "1 1 4").replace("ALL", "ANY"),
            ),
        ] {
            let doc = parse(&src).unwrap().molecule;
            let multi = doc.multi_center_bonds().first().unwrap();
            assert_eq!(
                (
                    doc.atom_count(),
                    doc.bond_count(),
                    multi.targets.len(),
                    multi.kind
                ),
                (3, 0, 2, kind)
            );
            assert_eq!(doc.atoms()[multi.anchor].atomic_number(), Some(26));
        }
        for src in [
            body.replace(".5 .5 0 0", ".5 .5 0 9999"),
            body.replace(".5 .5 0 0", ".5 .5 0 0 CUSTOM=1"),
            body.replace("4 1 0 0 0", "4 2 0 0 0")
                .replace("END BOND", "2 1 4 2\nEND BOND"),
        ] {
            let result = parse(&src).unwrap();
            assert_eq!(
                (
                    result.molecule.atom_count(),
                    result.molecule.multi_center_bonds().len()
                ),
                (4, 0)
            );
            assert!(
                result
                    .warnings
                    .iter()
                    .any(|w| w.code == IoWarningCode::FeatureOmitted)
            );
        }
    }

    #[test]
    fn rejects_dangling_references_bad_counts_and_unclosed_fields() {
        let valid = "COUNTS 2 1 0 0 0\nBEGIN ATOM\n1 N 0 0 0 0\n2 O 1 0 0 0\nEND ATOM\nBEGIN BOND\n9 2 1 2\nEND BOND";
        for invalid in [
            valid.replace("9 2 1 2", "9 2 1 3"),
            valid.replace("2 O", "1 O"),
            valid.replace("COUNTS 2", "COUNTS 0"),
            valid.replace("2 O", "2 \"O"),
            valid.replace("9 2 1 2", "9 2 1 2 ENDPTS=(3 1 2)"),
            valid.replace("END BOND", "END ATOM"),
            valid.replace("2 O 1", "2 O NaN"),
        ] {
            assert!(parse(&invalid).is_err(), "{invalid}");
        }
    }
}
