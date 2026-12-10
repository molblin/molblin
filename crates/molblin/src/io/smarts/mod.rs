//! In-memory SMARTS query interchange (FR-6.2.2.1/3/4).

mod parser;
mod writer;

use std::collections::{BTreeMap, BTreeSet, btree_map::Entry};

use super::{IoWarning, IoWarningCode};
use crate::{
    Bond, BondOrder, BondQuery, BondStereo, BondTopology, ChemError, ChemResult, DoubleBondTarget,
    LayoutMetrics, LayoutOptions, LayoutStereoConstraints, MolBuilder, Molecule, TetrahedralTarget,
    generate_2d_coordinates,
};

pub use writer::export_smarts;

#[derive(Clone, Debug)]
pub struct SmartsImportOptions {
    pub metrics: LayoutMetrics,
    pub generate_2d: bool,
}

impl Default for SmartsImportOptions {
    fn default() -> Self {
        Self {
            metrics: LayoutMetrics::default(),
            generate_2d: true,
        }
    }
}

#[derive(Debug)]
pub struct SmartsImportResult {
    pub molecule: Molecule,
    pub warnings: Vec<IoWarning>,
}

#[derive(Clone, Debug)]
pub struct SmartsExportOptions {
    pub include_atom_maps: bool,
}

impl Default for SmartsExportOptions {
    fn default() -> Self {
        Self {
            include_atom_maps: true,
        }
    }
}

#[derive(Debug)]
pub struct SmartsExportResult {
    pub smarts: String,
    pub warnings: Vec<IoWarning>,
}

fn invalid(message: impl Into<String>) -> ChemError {
    ChemError::ParseError {
        format: "SMARTS".into(),
        message: message.into(),
    }
}

/// Length in bytes of a single atom, including any nested recursive SMARTS.
fn atom_length(input: &str) -> ChemResult<usize> {
    if input.starts_with('[') {
        let mut depth = 0;
        for (index, ch) in input.bytes().enumerate() {
            match ch {
                b'[' => depth += 1,
                b']' => {
                    depth -= 1;
                    if depth == 0 {
                        return Ok(index + 1);
                    }
                }
                _ => {}
            }
        }
        Err(invalid("unclosed bracket atom"))
    } else if input.starts_with("Br") || input.starts_with("Cl") {
        Ok(2)
    } else if input.as_bytes()[0].is_ascii_alphabetic() || input.starts_with('*') {
        Ok(1)
    } else {
        Err(invalid("expected SMARTS atom"))
    }
}

fn is_bond_char(c: u8) -> bool {
    b"-=#$:~@/\\?!&,;".contains(&c)
}

fn ring_number(input: &str) -> ChemResult<(u8, usize)> {
    if input.starts_with('%') {
        let digits = input
            .get(1..3)
            .filter(|s| s.bytes().all(|b| b.is_ascii_digit()) && !s.starts_with('0'))
            .ok_or_else(|| invalid("expected ring number %10 through %99"))?;
        Ok((
            digits.parse().map_err(|_| invalid("invalid ring number"))?,
            3,
        ))
    } else {
        Ok((input.as_bytes()[0] - b'0', 1))
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct BondMark {
    order: BondOrder,
    query: BondQuery,
    topology: BondTopology,
    direction: Option<bool>,
}

impl BondMark {
    fn parse(input: &str, warnings: &mut Vec<IoWarning>) -> ChemResult<Self> {
        let (order, query, topology, direction) = parser::parse_bond(input, warnings)?;
        Ok(Self {
            order,
            query,
            topology,
            direction,
        })
    }
    fn reversed(self) -> Self {
        Self {
            direction: self.direction.map(|d| !d),
            ..self
        }
    }
}

struct RingOpening {
    mark: Option<BondMark>,
    atom: usize,
    slot: usize,
}

struct Site {
    chirality: Option<(bool, bool)>,
    has_parent: bool,
    // The position reserved by a ring number is filled at closure.
    neighbors: Vec<Option<usize>>,
}

struct Reader {
    builder: MolBuilder,
    warnings: Vec<IoWarning>,
    sites: BTreeMap<usize, Site>,
    directions: BTreeMap<(usize, usize), bool>,
}

impl Reader {
    fn connect(&mut self, a: usize, b: usize, mark: Option<BondMark>) -> ChemResult<()> {
        let mark = match mark {
            Some(mark) => mark,
            None => BondMark::parse("", &mut self.warnings)?,
        };
        self.builder.add_bond(Bond {
            query: mark.query,
            topology: mark.topology,
            ..Bond::new(a, b, mark.order)
        });
        if let Some(direction) = mark.direction {
            self.directions.insert((a, b), direction);
            self.directions.insert((b, a), !direction);
        }
        Ok(())
    }

    fn neighbors(&mut self, id: usize) -> ChemResult<&mut Vec<Option<usize>>> {
        self.sites
            .get_mut(&id)
            .map(|site| &mut site.neighbors)
            .ok_or_else(|| invalid("missing ring or branch endpoint"))
    }

    fn read(&mut self, mut input: &str) -> ChemResult<()> {
        let mut rings = BTreeMap::new();
        let mut branches = Vec::new();
        let mut parent = None;
        let mut pending = None;
        let mut branch_start = false;
        while let Some(&ch) = input.as_bytes().first() {
            let consumed = match ch {
                b'(' => {
                    if pending.is_some() || branch_start {
                        return Err(invalid("unexpected branch"));
                    }
                    branches.push(parent.ok_or_else(|| invalid("branch without parent"))?);
                    branch_start = true;
                    1
                }
                b')' => {
                    if branch_start || parent.is_none() || pending.is_some() {
                        return Err(invalid("incomplete branch"));
                    }
                    parent = Some(
                        branches
                            .pop()
                            .ok_or_else(|| invalid("unmatched branch closer"))?,
                    );
                    1
                }
                b'.' => {
                    if branch_start || pending.is_some() || parent.take().is_none() {
                        return Err(invalid("unexpected component separator"));
                    }
                    1
                }
                b'0'..=b'9' | b'%' => {
                    let (number, len) = ring_number(input)?;
                    let atom = parent
                        .filter(|_| !branch_start)
                        .ok_or_else(|| invalid("ring without atom"))?;
                    match rings.entry(number) {
                        Entry::Vacant(entry) => {
                            let neighbors = self.neighbors(atom)?;
                            entry.insert(RingOpening {
                                atom,
                                mark: pending.take(),
                                slot: neighbors.len(),
                            });
                            neighbors.push(None);
                        }
                        Entry::Occupied(entry) => {
                            let open = entry.remove();
                            let closing = pending.take().map(BondMark::reversed);
                            if open.mark.zip(closing).is_some_and(|(a, b)| a != b) {
                                return Err(invalid("conflicting ring bond expressions"));
                            }
                            self.connect(open.atom, atom, open.mark.or(closing))?;
                            self.neighbors(open.atom)?[open.slot] = Some(atom);
                            self.neighbors(atom)?.push(Some(open.atom));
                        }
                    }
                    len
                }
                c if is_bond_char(c) => {
                    if parent.is_none() || pending.is_some() {
                        return Err(invalid("bond without starting atom"));
                    }
                    let len = input.bytes().take_while(|&b| is_bond_char(b)).count();
                    pending = Some(BondMark::parse(&input[..len], &mut self.warnings)?);
                    len
                }
                _ => {
                    let len = atom_length(input)?;
                    let (atom, chirality) = parser::parse_atom(&input[..len], &mut self.warnings)?;
                    let id = self.builder.add_atom(atom);
                    let mut neighbors = Vec::new();
                    if let Some(a) = parent {
                        self.connect(a, id, pending.take())?;
                        self.neighbors(a)?.push(Some(id));
                        neighbors.push(Some(a));
                    }
                    self.sites.insert(
                        id,
                        Site {
                            chirality,
                            has_parent: parent.is_some(),
                            neighbors,
                        },
                    );
                    parent = Some(id);
                    branch_start = false;
                    len
                }
            };
            input = &input[consumed..];
        }
        if parent.is_none() || pending.is_some() || !branches.is_empty() || !rings.is_empty() {
            return Err(invalid("incomplete query, branch, ring, or bond"));
        }
        Ok(())
    }

    fn stereo(&mut self, molecule: &Molecule) -> LayoutStereoConstraints {
        let mut stereo = LayoutStereoConstraints::default();
        for (&center, site) in &self.sites {
            let Some((clockwise, hydrogen)) = site.chirality else {
                continue;
            };
            let mut ligands = site.neighbors.clone();
            if ligands.len() == 3 {
                // A leading explicit hydrogen qualifier counts as the first
                // neighbor at a component root. Otherwise the missing fourth
                // neighbor comes last (after the incoming bond at an inner site).
                if hydrogen && !site.has_parent {
                    ligands.insert(0, None);
                } else {
                    ligands.push(None);
                }
            }
            if let Ok(neighbors) = ligands.try_into()
                && molecule.incident_bonds(center).any(|(_, bond)| {
                    bond.order == BondOrder::Single && bond.query == BondQuery::None
                })
            {
                stereo.tetrahedral.insert(
                    center,
                    TetrahedralTarget::Parity {
                        neighbors,
                        clockwise,
                    },
                );
            } else {
                self.warnings.push(IoWarning {
                    code: IoWarningCode::FeatureOmitted,
                    message: format!("Atom {center} has no representable tetrahedral wedge"),
                });
            }
        }
        let mut used = BTreeSet::new();
        for (bond_id, bond) in molecule
            .bonds()
            .iter()
            .enumerate()
            .filter(|(_, b)| b.order == BondOrder::Double && b.query == BondQuery::None)
        {
            let arms = |end| {
                molecule
                    .neighbors(end)
                    .filter_map(|a| self.directions.get(&(end, a)).map(|&dir| (a, dir)))
                    .collect::<Vec<_>>()
            };
            let left = arms(bond.from);
            let right = arms(bond.to);
            if left.is_empty()
                || right.is_empty()
                || [&left, &right]
                    .iter()
                    .any(|arms| arms.len() > 2 || (arms.len() == 2 && arms[0].1 == arms[1].1))
            {
                continue;
            }
            let ((a, sa), (b, sb)) = (left[0], right[0]);
            stereo.double_bonds.insert(
                bond_id,
                if sa == sb {
                    DoubleBondTarget::Cis { a, b }
                } else {
                    DoubleBondTarget::Trans { a, b }
                },
            );
            for (end, arms) in [(bond.from, left), (bond.to, right)] {
                for (other, _) in arms {
                    used.insert((end, other));
                    used.insert((other, end));
                }
            }
        }
        if used.len() < self.directions.len() {
            self.warnings.push(IoWarning {
                code: IoWarningCode::InvalidStereoIgnored,
                message: "Incomplete or contradictory alkene directions".into(),
            });
        }
        stereo
    }

    fn layout(
        &mut self,
        molecule: &Molecule,
        options: &SmartsImportOptions,
    ) -> ChemResult<Molecule> {
        let stereo = self.stereo(molecule);
        // The layout engine omits topology-constrained bonds when choosing a
        // wedge. A ring/chain predicate on an ordinary single bond can carry
        // a wedge in the molecule. Expose those candidates during layout,
        // then transfer only geometry and stereo to the original graph.
        let mut depiction = molecule.to_builder();
        for (id, _) in molecule.bonds().iter().enumerate().filter(|(_, b)| {
            b.order == BondOrder::Single
                && b.query == BondQuery::None
                && b.topology != BondTopology::Either
                && [b.from, b.to]
                    .iter()
                    .any(|end| stereo.tetrahedral.contains_key(end))
        }) {
            depiction
                .bond_mut(id)
                .ok_or_else(|| invalid("missing wedge candidate"))?
                .topology = BondTopology::Either;
        }
        let depiction = depiction.build()?;
        let mut layout_options = LayoutOptions {
            metrics: options.metrics,
            stereo,
            ..Default::default()
        };
        let layout = match generate_2d_coordinates(&depiction, &layout_options) {
            Ok(layout) => layout,
            Err(_) if !layout_options.stereo.is_empty() => {
                // A query can describe stereo impossible to depict (e.g. a trans
                // three-membered ring). Keep the other independent restraints.
                let targets = std::mem::take(&mut layout_options.stereo);
                let mut layout = generate_2d_coordinates(&depiction, &layout_options)?;
                let tetrahedral =
                    targets
                        .tetrahedral
                        .into_iter()
                        .map(|target| LayoutStereoConstraints {
                            tetrahedral: [target].into(),
                            ..Default::default()
                        });
                let double_bonds =
                    targets
                        .double_bonds
                        .into_iter()
                        .map(|target| LayoutStereoConstraints {
                            double_bonds: [target].into(),
                            ..Default::default()
                        });
                for target in tetrahedral.chain(double_bonds) {
                    let previous = layout_options.stereo.clone();
                    layout_options.stereo.tetrahedral.extend(target.tetrahedral);
                    layout_options
                        .stereo
                        .double_bonds
                        .extend(target.double_bonds);
                    match generate_2d_coordinates(&depiction, &layout_options) {
                        Ok(next) => layout = next,
                        Err(error) => {
                            layout_options.stereo = previous;
                            self.warnings.push(IoWarning {
                                code: IoWarningCode::InvalidStereoIgnored,
                                message: format!("Could not depict query stereochemistry: {error}"),
                            });
                        }
                    }
                }
                layout
            }
            Err(error) => return Err(error),
        };
        let placed = layout.apply_to(molecule)?;
        let mut builder = placed.to_builder();
        for (id, bond) in placed.bonds().iter().enumerate() {
            if bond.order == BondOrder::Double
                && bond.query == BondQuery::None
                && !layout_options.stereo.double_bonds.contains_key(&id)
                && [bond.from, bond.to]
                    .iter()
                    .all(|&end| placed.neighbors(end).nth(1).is_some())
            {
                builder
                    .bond_mut(id)
                    .ok_or_else(|| invalid("missing double bond"))?
                    .stereo = BondStereo::CrossedDouble;
            }
        }
        builder.build()
    }
}

/// Parse a single query and optional title without molecule sanitization.
pub fn import_smarts(input: &str, options: &SmartsImportOptions) -> ChemResult<SmartsImportResult> {
    if input.contains(['\r', '\n']) {
        return Err(invalid("expected a single SMARTS record"));
    }
    let input = input.trim();
    let (token, title) = input.split_once(char::is_whitespace).unwrap_or((input, ""));
    let mut reader = Reader {
        builder: if title.trim().is_empty() {
            MolBuilder::new()
        } else {
            MolBuilder::new().with_title(title.trim())
        },
        warnings: Vec::new(),
        sites: BTreeMap::new(),
        directions: BTreeMap::new(),
    };
    reader.read(token)?;
    let mut molecule = std::mem::take(&mut reader.builder)
        .build()
        .map_err(|e| invalid(e.to_string()))?;
    if options.generate_2d {
        molecule = reader.layout(&molecule, options)?;
    } else if !reader.directions.is_empty()
        || reader.sites.values().any(|site| site.chirality.is_some())
    {
        reader.warnings.push(IoWarning {
            code: IoWarningCode::FeatureOmitted,
            message: "Query stereochemistry requires a 2D depiction".into(),
        });
    }
    Ok(SmartsImportResult {
        molecule,
        warnings: reader.warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_invalid_topology() {
        for input in [
            "", "C(C", "[C", "C1C", "C11", "C1C1", ".C", "C..N", "C.", "C()", "C-%9", "C)",
            "C=1CC-1", "C\nN",
        ] {
            assert!(
                matches!(import_smarts(input, &Default::default()), Err(ChemError::ParseError { format, .. }) if format == "SMARTS"),
                "{input}"
            );
        }
    }

    #[test]
    fn imports_query_rings_branches_and_components() {
        let result = import_smarts("c%12nc(c)%12.[Na+]  query title", &Default::default()).unwrap();
        assert_eq!(result.molecule.title(), Some("query title"));
        assert_eq!(
            (result.molecule.atom_count(), result.molecule.bond_count()),
            (5, 4)
        );
        assert!(
            result
                .molecule
                .bonds()
                .iter()
                .all(|b| b.query == BondQuery::SingleOrAromatic)
        );
    }

    #[test]
    fn layout_uses_import_metrics_and_can_be_disabled() {
        let mut options = SmartsImportOptions::default();
        options.metrics.bond_length_pt = 36.0;
        let molecule = import_smarts("*~*", &options).unwrap().molecule;
        let bond = molecule.bonds().iter().next().unwrap();
        let length = (molecule.atoms()[bond.from].position.unwrap()
            - molecule.atoms()[bond.to].position.unwrap())
        .length();
        assert!((length - 36.0).abs() < 1e-6);
        options.generate_2d = false;
        let molecule = import_smarts("*~*", &options).unwrap().molecule;
        assert!(molecule.atoms().iter().all(|atom| atom.position.is_none()));
    }

    #[test]
    fn depicts_tetrahedral_queries_with_an_explicit_single_bond() {
        for input in ["F-[C@](-Cl)(-Br)-I", "F[C@](-Cl)(Br)I"] {
            let result = import_smarts(input, &Default::default()).unwrap();
            assert!(result.warnings.is_empty(), "{:?}", result.warnings);
            assert!(
                result
                    .molecule
                    .bonds()
                    .iter()
                    .any(|b| matches!(b.stereo, BondStereo::Up | BondStereo::Down))
            );
            if input.starts_with("F[") {
                assert_eq!(
                    result
                        .molecule
                        .bonds()
                        .iter()
                        .filter(|b| b.query == BondQuery::SingleOrAromatic)
                        .count(),
                    3
                );
            }
            let output = export_smarts(&result.molecule, &Default::default()).unwrap();
            assert!(output.smarts.contains('@'), "{output:?}");
        }
    }

    #[test]
    fn topology_only_single_bond_can_carry_a_tetrahedral_wedge() {
        let result = import_smarts("F[C@](-;!@Cl)(Br)I", &Default::default()).unwrap();
        assert!(result.warnings.is_empty(), "{:?}", result.warnings);
        let wedge = result
            .molecule
            .bonds()
            .iter()
            .find(|b| matches!(b.stereo, BondStereo::Up | BondStereo::Down))
            .unwrap();
        assert_eq!(wedge.topology, BondTopology::Chain);
        assert_eq!(wedge.query, BondQuery::None);
    }

    #[test]
    fn ambiguous_stereo_warns_and_keeps_independent_tetrahedral_wedges() {
        let input = r"F-[C@](-Cl)(-Br)-I.C1/C=C/1";
        let result = import_smarts(input, &Default::default()).unwrap();
        assert!(
            result
                .warnings
                .iter()
                .any(|w| w.code == IoWarningCode::InvalidStereoIgnored)
        );
        assert!(
            result
                .molecule
                .bonds()
                .iter()
                .any(|b| matches!(b.stereo, BondStereo::Up | BondStereo::Down))
        );
        let result = import_smarts("F[C@](Cl)(Br)I", &Default::default()).unwrap();
        assert!(
            result
                .warnings
                .iter()
                .any(|w| w.code == IoWarningCode::FeatureOmitted)
        );
        assert!(
            result
                .molecule
                .bonds()
                .iter()
                .all(|b| b.query == BondQuery::SingleOrAromatic)
        );
    }

    #[test]
    fn preserves_ring_and_chain_predicates_on_unspecified_double_bonds() {
        for (predicate, topology) in [("@", BondTopology::Ring), ("!@", BondTopology::Chain)] {
            let result =
                import_smarts(&format!("C-C=;{predicate}C-C"), &Default::default()).unwrap();
            assert!(result.warnings.is_empty(), "{:?}", result.warnings);
            let axis = result
                .molecule
                .bonds()
                .iter()
                .find(|b| b.order == BondOrder::Double)
                .unwrap();
            assert_eq!(axis.topology, topology);
            let output = export_smarts(&result.molecule, &Default::default()).unwrap();
            assert!(
                output.smarts.contains(&format!("=;{predicate}")),
                "{output:?}"
            );
            assert!(!output.smarts.contains(['/', '\\']), "{output:?}");
        }
    }
}
