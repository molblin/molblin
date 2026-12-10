//! In-memory molecular SMILES reader (FR-6.2.2.1, FR-6.2.2.3).

use std::collections::{BTreeMap, BTreeSet};

use super::{IoWarning, IoWarningCode, SmilesImportOptions, SmilesImportResult};
use crate::{
    Atom, AtomKind, Bond, BondOrder, BondStereo, ChemError, ChemResult, DoubleBondDescriptor,
    DoubleBondTarget, GenericAtom, LayoutOptions, LayoutStereoConstraints, MolBuilder, Molecule,
    RadicalState, TetrahedralTarget, generate_2d_coordinates,
};

fn invalid(message: impl Into<String>) -> ChemError {
    ChemError::ParseError {
        format: "SMILES".into(),
        message: message.into(),
    }
}

fn ignore_stereo(message: impl Into<String>) -> IoWarning {
    IoWarning {
        code: IoWarningCode::InvalidStereoIgnored,
        message: message.into(),
    }
}

struct Cursor<'a> {
    rest: &'a str,
}

impl<'a> Cursor<'a> {
    fn peek(&self) -> Option<u8> {
        self.rest.as_bytes().first().copied()
    }
    fn take(&mut self, token: &str) -> bool {
        if let Some(rest) = self.rest.strip_prefix(token) {
            self.rest = rest;
            true
        } else {
            false
        }
    }

    fn digits(&mut self) -> &'a str {
        let n = self.rest.bytes().take_while(u8::is_ascii_digit).count();
        let (digits, rest) = self.rest.split_at(n);
        self.rest = rest;
        digits
    }

    fn symbol(&mut self, bracket: bool) -> ChemResult<(&'a str, bool)> {
        let input = self.rest;
        let first = self.peek().ok_or_else(|| invalid("missing atom symbol"))?;
        let len = if first == b'*' {
            1
        } else if !bracket {
            if input.starts_with("Cl") || input.starts_with("Br") {
                2
            } else if b"BCNOPSFIbcnops".contains(&first) {
                1
            } else {
                return Err(invalid("expected organic-subset or bracket atom"));
            }
        } else if first.is_ascii_uppercase() {
            1 + usize::from(input.as_bytes().get(1).is_some_and(u8::is_ascii_lowercase))
        } else if input.starts_with("as") || input.starts_with("se") {
            2
        } else if b"bcnops".contains(&first) {
            1
        } else {
            return Err(invalid("invalid bracket atom symbol"));
        };
        let (symbol, rest) = input.split_at(len);
        self.rest = rest;
        Ok((symbol, first.is_ascii_lowercase()))
    }

    fn charge(&mut self) -> ChemResult<i8> {
        let sign = match self.peek() {
            Some(b'+') => 1i32,
            Some(b'-') => -1,
            _ => return Ok(0),
        };
        self.rest = &self.rest[1..];
        let repeated = if sign == 1 {
            self.take("+")
        } else {
            self.take("-")
        };
        let n = if repeated {
            2
        } else {
            match self.digits() {
                "" => 1,
                digits => digits
                    .parse::<i32>()
                    .map_err(|_| invalid("invalid charge magnitude"))?,
            }
        };
        i8::try_from(n * sign).map_err(|_| invalid("charge out of range"))
    }
}

#[derive(Default)]
struct Notation {
    aromatic: bool,
    hcount: Option<u8>,
    clockwise: Option<bool>,
    has_parent: bool,
    /// Written ligands, including a slot reserved at each ring-opening digit.
    ligands: Vec<Option<usize>>,
}

fn read_atom(
    cursor: &mut Cursor<'_>,
    id: usize,
    warnings: &mut Vec<IoWarning>,
) -> ChemResult<(Atom, Notation)> {
    let bracket = cursor.take("[");
    let isotope = if bracket {
        match cursor.digits() {
            "" => None,
            s => Some(
                s.parse::<u16>()
                    .map_err(|_| invalid("isotope out of range"))?,
            ),
        }
    } else {
        None
    };
    let (symbol, aromatic) = cursor.symbol(bracket)?;
    let mut atom = if symbol == "*" {
        Atom::with_kind(AtomKind::Generic(GenericAtom::Any))?
    } else {
        let mut symbol = symbol.to_owned();
        symbol[..1].make_ascii_uppercase();
        let element = crate::data::elements::element_by_symbol(&symbol)
            .map_err(|e| invalid(e.to_string()))?;
        if element.symbol != symbol {
            return Err(invalid("expected IUPAC element symbol"));
        }
        Atom::new(element.atomic_number)?
    };
    let mut notation = Notation {
        aromatic,
        ..Default::default()
    };
    if bracket {
        atom.isotope = isotope;
        if cursor.take("@") {
            if ["AL", "SP", "TB", "OH"].iter().any(|tag| cursor.take(tag)) {
                cursor.digits();
                warnings.push(ignore_stereo(format!(
                    "Ignored non-tetrahedral stereo at atom {id}"
                )));
            } else if cursor.take("TH1") {
                notation.clockwise = Some(false);
            } else {
                notation.clockwise = Some(cursor.take("TH2") || cursor.take("@"));
            }
        }
        notation.hcount = Some(if cursor.take("H") {
            match cursor.peek().filter(u8::is_ascii_digit) {
                Some(n) => {
                    cursor.rest = &cursor.rest[1..];
                    n - b'0'
                }
                None => 1,
            }
        } else {
            0
        });
        atom.formal_charge = cursor.charge()?;
        if cursor.take(":") {
            let map = cursor
                .digits()
                .parse::<u32>()
                .map_err(|_| invalid("invalid atom map"))?;
            atom.atom_map = (map > 0).then_some(map);
        }
        if !cursor.take("]") {
            return Err(invalid("malformed bracket atom"));
        }
    }
    atom.validate().map_err(|e| invalid(e.to_string()))?;
    Ok((atom, notation))
}

#[derive(Clone, Copy)]
struct BondMark {
    order: BondOrder,
    direction: Option<i8>,
}

impl BondMark {
    fn from_byte(b: u8) -> Option<Self> {
        let order = match b {
            b'-' | b'/' | b'\\' => BondOrder::Single,
            b'=' => BondOrder::Double,
            b'#' => BondOrder::Triple,
            b'$' => BondOrder::Quadruple,
            b':' => BondOrder::Aromatic,
            _ => return None,
        };
        Some(Self {
            order,
            direction: match b {
                b'/' => Some(1),
                b'\\' => Some(-1),
                _ => None,
            },
        })
    }
}

struct RingOpening {
    atom: usize,
    slot: usize,
    mark: Option<BondMark>,
}

struct Reader {
    builder: MolBuilder,
    notes: BTreeMap<usize, Notation>,
    directions: BTreeMap<(usize, usize), i8>,
    warnings: Vec<IoWarning>,
}

impl Reader {
    fn connect(&mut self, from: usize, to: usize, mark: Option<BondMark>) {
        let default = if self.notes[&from].aromatic && self.notes[&to].aromatic {
            BondOrder::Aromatic
        } else {
            BondOrder::Single
        };
        self.builder
            .add_bond_with_order(from, to, mark.map_or(default, |m| m.order));
        if let Some(sign) = mark.and_then(|m| m.direction) {
            self.directions.insert((from, to), sign);
            self.directions.insert((to, from), -sign);
        }
    }

    fn topology(&mut self, token: &str) -> ChemResult<()> {
        let mut cursor = Cursor { rest: token };
        let mut current = None;
        let mut pending = None;
        let mut branches = Vec::new();
        let mut rings = BTreeMap::<u8, RingOpening>::new();
        // A branch opener requires a new atom, optionally preceded by a bond.
        let mut branch_start = false;
        while let Some(byte) = cursor.peek() {
            if let Some(mark) = BondMark::from_byte(byte) {
                if current.is_none() || pending.replace(mark).is_some() {
                    return Err(invalid("unexpected bond symbol"));
                }
                cursor.rest = &cursor.rest[1..];
            } else if cursor.take("(") {
                if pending.is_some() || branch_start {
                    return Err(invalid("unexpected branch opener"));
                }
                branches.push(current.ok_or_else(|| invalid("branch has no parent atom"))?);
                branch_start = true;
            } else if cursor.take(")") {
                if pending.is_some() || branch_start || current.is_none() {
                    return Err(invalid("incomplete branch"));
                }
                current = Some(
                    branches
                        .pop()
                        .ok_or_else(|| invalid("unmatched branch closer"))?,
                );
            } else if cursor.take(".") {
                if pending.is_some() || branch_start || current.take().is_none() {
                    return Err(invalid("unexpected component separator"));
                }
            } else if byte.is_ascii_digit() || byte == b'%' {
                let atom = current
                    .filter(|_| !branch_start)
                    .ok_or_else(|| invalid("ring digit has no atom"))?;
                let digit = if cursor.take("%") {
                    let digits = cursor
                        .rest
                        .get(..2)
                        .filter(|s| s.bytes().all(|b| b.is_ascii_digit()) && !s.starts_with('0'))
                        .ok_or_else(|| invalid("expected ring number %10 through %99"))?;
                    cursor.rest = &cursor.rest[2..];
                    digits
                        .parse::<u8>()
                        .map_err(|_| invalid("invalid ring number"))?
                } else {
                    cursor.rest = &cursor.rest[1..];
                    byte - b'0'
                };
                if let Some(opening) = rings.remove(&digit) {
                    let close = pending.take().map(|m| BondMark {
                        direction: m.direction.map(|v| -v),
                        ..m
                    });
                    let mark = match (opening.mark, close) {
                        (Some(a), Some(b)) => {
                            if a.order != b.order
                                || matches!((a.direction,b.direction),(Some(x),Some(y)) if x != y)
                            {
                                return Err(invalid("conflicting ring bond marks"));
                            }
                            Some(BondMark {
                                direction: a.direction.or(b.direction),
                                ..a
                            })
                        }
                        (a, b) => a.or(b),
                    };
                    self.connect(opening.atom, atom, mark);
                    self.notes
                        .get_mut(&opening.atom)
                        .ok_or_else(|| invalid("missing ring opener"))?
                        .ligands[opening.slot] = Some(atom);
                    self.notes
                        .get_mut(&atom)
                        .ok_or_else(|| invalid("missing ring atom"))?
                        .ligands
                        .push(Some(opening.atom));
                } else {
                    let ligands = &mut self
                        .notes
                        .get_mut(&atom)
                        .ok_or_else(|| invalid("missing ring atom"))?
                        .ligands;
                    rings.insert(
                        digit,
                        RingOpening {
                            atom,
                            mark: pending.take(),
                            slot: ligands.len(),
                        },
                    );
                    ligands.push(None);
                }
            } else {
                let id = self.notes.len();
                let (atom, mut notation) = read_atom(&mut cursor, id, &mut self.warnings)?;
                self.builder.add_atom(atom);
                notation.has_parent = current.is_some();
                if let Some(parent) = current {
                    notation.ligands.push(Some(parent));
                    self.notes
                        .get_mut(&parent)
                        .ok_or_else(|| invalid("missing parent"))?
                        .ligands
                        .push(Some(id));
                }
                self.notes.insert(id, notation);
                if let Some(parent) = current {
                    self.connect(parent, id, pending.take());
                }
                current = Some(id);
                branch_start = false;
            }
        }
        if !branches.is_empty() || !rings.is_empty() || pending.is_some() || current.is_none() {
            return Err(invalid("incomplete molecule, branch, ring, or bond"));
        }
        Ok(())
    }

    fn kekulize(&self, molecule: Molecule, rings: &crate::RingInfo) -> ChemResult<Molecule> {
        if !molecule
            .bonds()
            .iter()
            .any(|b| b.order == BondOrder::Aromatic)
            && !self.notes.values().any(|n| n.aromatic)
        {
            return Ok(molecule);
        }
        let mut matching = molecule.to_builder();
        for (&id, note) in self.notes.iter().filter(|(_, n)| n.aromatic) {
            if !rings.is_atom_in_ring(id) {
                return Err(invalid("aromatic atom outside a ring"));
            }
            let atom = &molecule.atoms()[id];
            let degree = note.ligands.len();
            let coordination = degree + usize::from(note.hcount.unwrap_or(0));
            // A lowercase atom's written H count constrains the delocalized
            // subgraph. Express these fixed matching demands in a scratch
            // graph: neutral C requires one matching edge, C+ requires zero.
            // Only the selected bond orders are transferred to the molecule.
            let requires_double = match (atom.atomic_number(), atom.formal_charge) {
                (Some(5), -1..=1) => {
                    Some(coordination < (3 - i32::from(atom.formal_charge)) as usize)
                }
                (Some(7 | 15 | 33), 0) if degree == 2 => Some(coordination == 2),
                (Some(7 | 15 | 33), 1) => Some(coordination <= 3),
                (Some(7 | 15 | 33), -1) => Some(false),
                (Some(8 | 16 | 34), 1) if degree <= 3 => Some(coordination == 2),
                _ => None,
            };
            if let Some(demand) = requires_double {
                let mut site = Atom::new(6)?;
                site.formal_charge = if demand { 0 } else { 1 };
                *matching
                    .atom_mut(id)
                    .ok_or_else(|| invalid("missing aromatic atom"))? = site;
            }
        }
        let result = crate::aromaticity::kekulize_graph(&matching.build()?);
        if !result.unkekulizable_bonds.is_empty()
            || molecule.bonds().iter().enumerate().any(|(id, bond)| {
                bond.order == BondOrder::Aromatic && !result.kekulized_orders.contains_key(&id)
            })
        {
            return Err(invalid("aromatic bonds have no Kekulé assignment"));
        }
        let mut builder = molecule.to_builder();
        for (id, order) in result.kekulized_orders {
            builder
                .bond_mut(id)
                .ok_or_else(|| invalid("missing aromatic bond"))?
                .order = order;
        }
        builder.build()
    }

    fn hydrogens(&mut self, molecule: Molecule) -> ChemResult<Molecule> {
        if self.notes.values().all(|note| note.hcount.is_none()) {
            return Ok(molecule);
        }
        let valences = molecule.valence();
        let mut builder = molecule.to_builder();
        for (&id, note) in &mut self.notes {
            let Some(h) = note.hcount else { continue };
            let baseline = valences[id];
            if h == baseline.implicit_hydrogens && !baseline.valence_overflow {
                continue;
            }
            let mut atom = molecule.atoms()[id].clone();
            let sum = baseline.covalent_bond_order_sum;
            let deficit = baseline.implicit_hydrogens.checked_sub(h);
            match deficit {
                Some(1) => atom.radical = RadicalState::Monoradical,
                Some(2) => atom.radical = RadicalState::DiradicalTriplet,
                _ if h == 0 => {
                    atom.explicit_valence =
                        Some(u8::try_from(sum).map_err(|_| invalid("valence out of range"))?)
                }
                _ => {
                    // The valence model suppresses implicit H when an explicit
                    // valence is present. Use ordinary H ligands for counts that
                    // neither default valence nor a radical can represent.
                    let total = sum
                        .checked_add(u16::from(h))
                        .and_then(|s| u8::try_from(s).ok())
                        .ok_or_else(|| invalid("bracket valence out of range"))?;
                    atom.explicit_valence = Some(total);
                    for _ in 0..h {
                        let hydrogen = builder.add_element(1)?;
                        if h == 1 {
                            note.hcount = Some(0);
                            note.ligands
                                .insert(usize::from(note.has_parent), Some(hydrogen));
                        }
                        builder.add_bond_with_order(id, hydrogen, BondOrder::Single);
                    }
                }
            }
            *builder
                .atom_mut(id)
                .ok_or_else(|| invalid("missing bracket atom"))? = atom;
        }
        builder.build()
    }

    fn stereo(&mut self, molecule: &Molecule, rings: &crate::RingInfo) -> LayoutStereoConstraints {
        let mut constraints = LayoutStereoConstraints::default();
        for (&id, note) in &self.notes {
            let Some(clockwise) = note.clockwise else {
                continue;
            };
            let mut ordered = note.ligands.clone();
            if ordered.len() == 3 {
                if note.hcount == Some(1) {
                    ordered.insert(usize::from(note.has_parent), None);
                } else if matches!(
                    molecule.atoms()[id].atomic_number(),
                    Some(7 | 15 | 16 | 33 | 34)
                ) {
                    // SMILES assigns the lone pair the final ligand position,
                    // including at the first atom in a component.
                    ordered.push(None);
                }
            }
            if let Ok(neighbors) = ordered.try_into() {
                constraints.tetrahedral.insert(
                    id,
                    TetrahedralTarget::Parity {
                        neighbors,
                        clockwise,
                    },
                );
            } else {
                self.warnings.push(ignore_stereo(format!(
                    "Ignored incomplete tetrahedral stereo at atom {id}"
                )));
            }
        }
        for (bond_id, bond) in molecule
            .bonds()
            .iter()
            .enumerate()
            .filter(|(_, b)| b.order == BondOrder::Double)
        {
            if rings
                .smallest_ring_size_for_bond(bond_id)
                .is_some_and(|n| n <= 7)
            {
                continue;
            }
            let arms = |end: usize| -> Vec<(usize, i8)> {
                molecule
                    .neighbors(end)
                    .filter_map(|a| self.directions.get(&(end, a)).map(|&dir| (a, dir)))
                    .collect()
            };
            let (left, right) = (arms(bond.from), arms(bond.to));
            if [&left, &right]
                .into_iter()
                .any(|v| v.len() > 2 || (v.len() == 2 && v[0].1 == v[1].1))
            {
                self.warnings.push(ignore_stereo(format!(
                    "Contradictory directions at double bond {}",
                    bond_id
                )));
            } else if let (Some(&(a, sa)), Some(&(b, sb))) = (left.first(), right.first()) {
                constraints.double_bonds.insert(
                    bond_id,
                    if sa == sb {
                        DoubleBondTarget::Cis { a, b }
                    } else {
                        DoubleBondTarget::Trans { a, b }
                    },
                );
            }
        }
        constraints
    }
}

/// A wedge on the stem of a T leaves two collinear flat bonds. Place it on
/// an arm instead so rounding coordinates during interchange preserves parity.
fn stabilize_wedges(
    molecule: &mut Molecule,
    constraints: &LayoutStereoConstraints,
) -> ChemResult<()> {
    for (&center, target) in &constraints.tetrahedral {
        let TetrahedralTarget::Parity {
            neighbors,
            clockwise,
        } = *target
        else {
            continue;
        };
        if !neighbors.contains(&None) {
            continue;
        }
        let Some((wedge_id, &wedge)) = molecule.incident_bonds(center).find(|(_, b)| {
            b.from == center && matches!(b.stereo, BondStereo::Up | BondStereo::Down)
        }) else {
            continue;
        };
        let area = |excluded: usize| -> Option<f64> {
            let origin = molecule.atom(center)?.position?;
            let mut flat = neighbors
                .iter()
                .flatten()
                .filter(|&&id| id != excluded)
                .map(|id| (molecule.atom(*id)?.position? - origin).normalize());
            Some(flat.next()??.cross(flat.next()??).abs())
        };
        if area(wedge.to).is_none_or(|a| a > 1e-3) {
            continue;
        }
        let candidate = neighbors
            .iter()
            .flatten()
            .filter(|&&id| area(id).is_some_and(|a| a > 1e-3))
            .filter_map(|&id| {
                molecule
                    .bond_between(center, id)
                    .map(|(arm_id, &arm)| (id, arm_id, arm))
            })
            .find(|(_, _, b)| b.order == BondOrder::Single && b.stereo == BondStereo::None);
        if let Some((other, arm_id, arm)) = candidate {
            let mut builder = molecule.to_builder();
            builder
                .bond_mut(wedge_id)
                .ok_or_else(|| invalid("missing wedge"))?
                .stereo = BondStereo::None;
            *builder
                .bond_mut(arm_id)
                .ok_or_else(|| invalid("missing stereo arm"))? = Bond {
                from: center,
                to: other,
                stereo: BondStereo::Up,
                ..arm
            };
            *molecule = builder.build()?;
            if super::wedge_parity(molecule, center, neighbors) != Some(clockwise) {
                let mut builder = molecule.to_builder();
                builder
                    .bond_mut(arm_id)
                    .ok_or_else(|| invalid("missing stereo arm"))?
                    .stereo = BondStereo::Down;
                *molecule = builder.build()?;
            }
        }
    }
    Ok(())
}

pub fn import_smiles(input: &str, options: &SmilesImportOptions) -> ChemResult<SmilesImportResult> {
    if input.contains(['\r', '\n']) {
        return Err(invalid("expected a single SMILES record"));
    }
    let input = input.trim_matches([' ', '\t']);
    let (token, title) = input.split_once([' ', '\t']).unwrap_or((input, ""));
    let mut reader = Reader {
        builder: if title.trim().is_empty() {
            MolBuilder::new()
        } else {
            MolBuilder::new().with_title(title.trim())
        },
        notes: BTreeMap::new(),
        directions: BTreeMap::new(),
        warnings: Vec::new(),
    };
    reader.topology(token)?;
    let molecule = std::mem::take(&mut reader.builder)
        .build()
        .map_err(|e| invalid(e.to_string()))?;
    let rings = molecule.rings();
    let molecule = reader.kekulize(molecule, &rings)?;
    let mut molecule = reader.hydrogens(molecule)?;
    let stereo = reader.stereo(&molecule, &rings);
    if options.generate_2d {
        let specified: BTreeSet<usize> = stereo.double_bonds.keys().copied().collect();
        let layout_options = LayoutOptions {
            metrics: options.metrics,
            stereo,
            ..Default::default()
        };
        let layout = generate_2d_coordinates(&molecule, &layout_options)?;
        molecule = layout.apply_to(&molecule)?;
        stabilize_wedges(&mut molecule, &layout_options.stereo)?;
        // Geometry alone can imply E/Z. Preserve unspecified SMILES axes when
        // their newly generated coordinates would otherwise define an isomer.
        if molecule.bonds().iter().enumerate().any(|(id, b)| {
            b.order == BondOrder::Double
                && !specified.contains(&id)
                && rings.smallest_ring_size_for_bond(id).is_none_or(|n| n > 7)
        }) {
            let mut builder = molecule.to_builder();
            for axis in molecule.cip_stereo().double_bonds.values() {
                if !specified.contains(&axis.bond)
                    && matches!(
                        axis.descriptor,
                        DoubleBondDescriptor::E
                            | DoubleBondDescriptor::Z
                            | DoubleBondDescriptor::SeqCis
                            | DoubleBondDescriptor::SeqTrans
                    )
                {
                    builder
                        .bond_mut(axis.bond)
                        .ok_or_else(|| invalid("missing double bond"))?
                        .stereo = BondStereo::CrossedDouble;
                }
            }
            molecule = builder.build()?;
        }
    }
    Ok(SmilesImportResult {
        molecule,
        warnings: reader.warnings,
    })
}
