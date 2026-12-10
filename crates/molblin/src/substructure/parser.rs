use super::*;
use crate::{ChemError, ChemResult, element_by_symbol};
use std::collections::BTreeMap;
use std::str::FromStr;

const MAX_RECURSIVE_DEPTH: usize = 16;

struct Parser<'a> {
    src: &'a str,
    pos: usize,
    depth: usize,
    children: Vec<SmartsPattern>,
}

struct OpenRing {
    atom: usize,
    slot: usize,
    expr: Option<Expr<BondPrimitive>>,
}

pub(super) fn compile(src: &str, depth: usize) -> ChemResult<SmartsPattern> {
    let parser = Parser {
        src,
        pos: 0,
        depth,
        children: vec![],
    };
    if depth > MAX_RECURSIVE_DEPTH {
        return Err(parser.error("recursive SMARTS depth exceeds 16"));
    }
    if !src.is_ascii() {
        return Err(parser.error("expected ASCII SMARTS"));
    }
    parser.graph()
}

impl Parser<'_> {
    fn peek(&self) -> Option<u8> {
        self.src.as_bytes().get(self.pos).copied()
    }
    fn take(&mut self, byte: u8) -> bool {
        if self.peek() != Some(byte) {
            return false;
        }
        self.pos += 1;
        true
    }
    fn error(&self, msg: &str) -> ChemError {
        ChemError::ParseError {
            format: "SMARTS".into(),
            message: format!("{msg} at byte {}", self.pos),
        }
    }
    fn number<T: FromStr>(&mut self) -> ChemResult<T> {
        let start = self.pos;
        while matches!(self.peek(), Some(b'0'..=b'9')) {
            self.pos += 1;
        }
        self.src[start..self.pos]
            .parse()
            .map_err(|_| self.error("expected a number in range"))
    }
    fn count(&mut self) -> ChemResult<Option<u8>> {
        matches!(self.peek(), Some(b'0'..=b'9'))
            .then(|| self.number())
            .transpose()
    }

    fn graph(mut self) -> ChemResult<SmartsPattern> {
        let mut graph = SmartsPattern {
            source: self.src.into(),
            atoms: vec![],
            bonds: vec![],
            incident: vec![],
            recursive_patterns: vec![],
            grouped: false,
        };
        let mut rings = BTreeMap::<u8, OpenRing>::new();
        let mut branches = Vec::new();
        let mut group = None;
        let mut next_group = 0;
        let mut current = None;
        let mut need_atom = true;
        let mut pending = None;
        while let Some(c) = self.peek() {
            match c {
                b'(' if current.is_none() && group.is_none() && branches.is_empty() => {
                    self.pos += 1;
                    group = Some(next_group);
                    next_group += 1;
                    graph.grouped = true;
                }
                b'(' if !need_atom && pending.is_none() => {
                    self.pos += 1;
                    branches.push(current);
                    need_atom = true;
                }
                b')' if !need_atom && pending.is_none() => {
                    self.pos += 1;
                    if let Some(parent) = branches.pop() {
                        current = parent;
                    } else if group.take().is_some() {
                        need_atom = self.take(b'.');
                        if !need_atom && self.peek().is_some() {
                            return Err(self.error("expected dot after component group"));
                        }
                        current = None;
                    } else {
                        return Err(self.error("unmatched closing parenthesis"));
                    }
                }
                b'.' if !need_atom && pending.is_none() => {
                    self.pos += 1;
                    need_atom = true;
                    current = None;
                }
                b'0'..=b'9' | b'%' if !need_atom => {
                    let atom = current.ok_or_else(|| self.error("ring needs an atom"))?;
                    let label = self.ring_label()?;
                    self.ring(&mut graph, &mut rings, atom, label, pending.take())?;
                }
                _ if current.is_some() && !self.recursive_atom_start() && bond_start(c) => {
                    pending = Some(self.expression(0, Self::bond_primitive, bond_start)?);
                }
                _ => {
                    let (expr, atom_map) = self.atom()?;
                    let id = graph.atoms.len();
                    graph.atoms.push(QueryAtom {
                        expr,
                        atom_map,
                        component_group: group,
                        chiral_order: vec![],
                        fragment_start: current.is_none(),
                    });
                    graph.incident.push(vec![]);
                    if let Some(previous) = current {
                        let bond = graph.bonds.len();
                        graph.attach(previous, id, bond);
                        graph.attach(id, previous, bond);
                        graph.push_edge(previous, id, pending.take());
                    }
                    current = Some(id);
                    need_atom = false;
                }
            }
        }
        if need_atom
            || pending.is_some()
            || !branches.is_empty()
            || group.is_some()
            || !rings.is_empty()
        {
            return Err(self.error("incomplete graph or unmatched branch, group, or ring"));
        }
        graph.recursive_patterns = self.children;
        Ok(graph)
    }

    fn ring(
        &self,
        graph: &mut SmartsPattern,
        rings: &mut BTreeMap<u8, OpenRing>,
        atom: usize,
        label: u8,
        pending: Option<Expr<BondPrimitive>>,
    ) -> ChemResult<()> {
        if let Some(open) = rings.remove(&label) {
            let closing = pending.map(reverse_bond);
            if open.expr.is_some() && closing.is_some() && open.expr != closing {
                return Err(self.error("conflicting ring bond predicates"));
            }
            if open.atom == atom || graph.neighbors(atom).contains(&open.atom) {
                return Err(self.error("self or duplicate ring bond"));
            }
            if matches!((graph.atoms[open.atom].component_group, graph.atoms[atom].component_group), (Some(a),Some(b)) if a != b)
            {
                return Err(self.error("ring connects distinct component groups"));
            }
            let id = graph.bonds.len();
            graph.atoms[open.atom].chiral_order[open.slot] = atom;
            graph.incident[open.atom][open.slot] = id;
            graph.attach(atom, open.atom, id);
            graph.push_edge(open.atom, atom, open.expr.or(closing));
        } else {
            let slot = graph.neighbors(atom).len();
            graph.attach(atom, usize::MAX, usize::MAX);
            rings.insert(
                label,
                OpenRing {
                    atom,
                    slot,
                    expr: pending,
                },
            );
        }
        Ok(())
    }

    fn ring_label(&mut self) -> ChemResult<u8> {
        if self.take(b'%') {
            let digits = self
                .src
                .as_bytes()
                .get(self.pos..self.pos + 2)
                .filter(|s| s[0].is_ascii_digit() && s[0] != b'0' && s[1].is_ascii_digit())
                .ok_or_else(|| self.error("expected two-digit ring label"))?;
            self.pos += 2;
            Ok(10 * (digits[0] - b'0') + digits[1] - b'0')
        } else {
            let label = self.src.as_bytes()[self.pos] - b'0';
            self.pos += 1;
            Ok(label)
        }
    }

    // Each invocation consumes one precedence level. Negations and repeated
    // binary operators are iterative, so expression length doesn't grow the stack.
    fn expression<P>(
        &mut self,
        level: u8,
        primitive: impl Fn(&mut Self) -> ChemResult<P> + Copy,
        starts: fn(u8) -> bool,
    ) -> ChemResult<Expr<P>> {
        if level == 3 {
            let mut negate = false;
            while self.take(b'!') {
                negate = !negate;
            }
            let expr = Expr::Primitive(primitive(self)?);
            return Ok(if negate { !expr } else { expr });
        }
        let mut terms = vec![self.expression(level + 1, primitive, starts)?];
        let op = b";,&"[usize::from(level)];
        while self.take(op) || (level == 2 && self.peek().is_some_and(starts)) {
            terms.push(self.expression(level + 1, primitive, starts)?);
        }
        Ok(if level == 1 {
            Expr::or(terms)
        } else {
            Expr::and(terms)
        })
    }

    fn recursive_atom_start(&self) -> bool {
        self.depth > 0 && self.src[self.pos..].starts_with("$(")
    }

    fn atom(&mut self) -> ChemResult<(Expr<AtomPrimitive>, Option<u32>)> {
        if self.take(b'[') {
            let hydrogen = self.elemental_h_position();
            let expr = self.expression(
                0,
                |p| p.atom_primitive(hydrogen),
                |c| !matches!(c, b']' | b':' | b',' | b';' | b'&'),
            )?;
            let map = self.take(b':').then(|| self.number()).transpose()?;
            if !self.take(b']') {
                return Err(self.error("expected closing bracket"));
            }
            return Ok((expr, map));
        }
        if self.recursive_atom_start() {
            return Ok((Expr::Primitive(self.recursive()?), None));
        }
        let primitive = self
            .element(false)
            .ok_or_else(|| self.error("expected atom"))?;
        Ok((Expr::Primitive(primitive), None))
    }

    // Only [<isotope>H<charge><map>] denotes the element. In a list
    // such as [C,H], H retains its hydrogen-count interpretation.
    fn elemental_h_position(&self) -> Option<usize> {
        let rest = self.src[self.pos..].trim_start_matches(|c: char| c.is_ascii_digit());
        let after = rest.strip_prefix('H')?;
        let after = if let Some(sign) = after.chars().next().filter(|c| matches!(c, '+' | '-')) {
            after[1..]
                .trim_start_matches(sign)
                .trim_start_matches(|c: char| c.is_ascii_digit())
        } else {
            after
        };
        (after.starts_with(']') || after.starts_with(':')).then_some(self.src.len() - rest.len())
    }

    fn element(&mut self, bracket: bool) -> Option<AtomPrimitive> {
        use AtomPrimitive::*;
        let rest = &self.src[self.pos..];
        if let Some(pair) = rest.get(..2) {
            let aromatic = match pair {
                "as" => Some(33),
                "se" => Some(34),
                "si" => Some(14),
                "te" => Some(52),
                _ => None,
            };
            if bracket && let Some(z) = aromatic {
                self.pos += 2;
                return Some(AromaticElement(z));
            }
            if (bracket || matches!(pair, "Cl" | "Br"))
                && pair.as_bytes()[1].is_ascii_lowercase()
                && let Ok(el) = element_by_symbol(pair)
            {
                self.pos += 2;
                return Some(AliphaticElement(el.atomic_number));
            }
        }
        let c = self.peek()?;
        let el = match c {
            b'*' => Any,
            b'A' => Aliphatic,
            b'a' => Aromatic,
            b'b' | b'c' | b'n' | b'o' | b'p' | b's' => AromaticElement(
                element_by_symbol(&char::from(c).to_ascii_uppercase().to_string())
                    .ok()?
                    .atomic_number,
            ),
            b'B' | b'C' | b'N' | b'O' | b'P' | b'S' | b'F' | b'I' => {
                AliphaticElement(element_by_symbol(&rest[..1]).ok()?.atomic_number)
            }
            b if bracket && !matches!(b, b'H' | b'D' | b'T') => {
                AliphaticElement(element_by_symbol(&rest[..1]).ok()?.atomic_number)
            }
            _ => return None,
        };
        self.pos += 1;
        Some(el)
    }

    fn atom_primitive(&mut self, hydrogen: Option<usize>) -> ChemResult<AtomPrimitive> {
        use AtomPrimitive::*;
        if let Some(el) = self.element(true) {
            return Ok(el);
        }
        let start = self.pos;
        let c = self
            .peek()
            .ok_or_else(|| self.error("expected atom predicate"))?;
        if c == b'$' {
            return self.recursive();
        }
        if c.is_ascii_digit() {
            return Ok(Isotope(self.number()?));
        }
        self.pos += 1;
        Ok(match c {
            b'#' => {
                let n = self.number()?;
                if !(1..=118).contains(&n) {
                    return Err(self.error("invalid atomic number"));
                }
                AtomicNumber(n)
            }
            b'D' => Degree(self.count()?.unwrap_or(1)),
            b'X' => TotalConnectivity(self.count()?.unwrap_or(1)),
            b'v' => Valence(self.count()?.unwrap_or(1)),
            b'H' if hydrogen == Some(start) => AliphaticElement(1),
            b'H' => TotalH(self.count()?.unwrap_or(1)),
            b'h' => ImplicitH(self.count()?),
            b'R' => RingMembership(self.count()?),
            b'r' => RingSize(self.count()?),
            b'x' => RingConnectivity(self.count()?),
            b'z' => HeteroatomNeighbors(self.count()?),
            b'Z' => AliphaticHeteroatomNeighbors(self.count()?),
            b'+' | b'-' => {
                let count: i32 = if self.peek().is_some_and(|c| c.is_ascii_digit()) {
                    self.number()?
                } else {
                    while self.take(c) {}
                    (self.pos - start)
                        .try_into()
                        .map_err(|_| self.error("charge out of range"))?
                };
                FormalCharge(
                    i8::try_from(if c == b'-' { -count } else { count })
                        .map_err(|_| self.error("charge out of range"))?,
                )
            }
            b'^' => {
                use super::Hybridization::*;
                Hybridization(
                    *[S, Sp, Sp2, Sp3, Sp3d, Sp3d2]
                        .get(self.number::<usize>()?)
                        .ok_or_else(|| self.error("invalid hybridization"))?,
                )
            }
            b'@' => {
                use ChiralQuery::*;
                Chirality(match (self.take(b'@'), self.take(b'?')) {
                    (false, false) => CounterClockwise,
                    (true, false) => Clockwise,
                    (false, true) => CounterClockwiseOrUnspecified,
                    (true, true) => ClockwiseOrUnspecified,
                })
            }
            _ => return Err(self.error("unknown atom predicate")),
        })
    }

    fn recursive(&mut self) -> ChemResult<AtomPrimitive> {
        if !(self.take(b'$') && self.take(b'(')) {
            return Err(self.error("expected recursive SMARTS"));
        }
        let start = self.pos;
        let mut balance = 1;
        while let Some(c) = self.peek() {
            self.pos += 1;
            match c {
                b'(' => balance += 1,
                b')' => {
                    balance -= 1;
                    if balance == 0 {
                        let idx = self.children.len();
                        self.children
                            .push(compile(&self.src[start..self.pos - 1], self.depth + 1)?);
                        return Ok(AtomPrimitive::Recursive(idx));
                    }
                }
                _ => {}
            }
        }
        Err(self.error("unclosed recursive SMARTS"))
    }

    fn bond_primitive(&mut self) -> ChemResult<BondPrimitive> {
        use BondPrimitive::*;
        let c = self
            .peek()
            .ok_or_else(|| self.error("expected bond predicate"))?;
        self.pos += 1;
        Ok(match c {
            b'-' => Single,
            b'=' => Double,
            b'#' => Triple,
            b'$' => Quadruple,
            b':' => Aromatic,
            b'~' => Any,
            b'@' => Ring,
            b'/' | b'\\' => {
                use BondDirectionQuery::*;
                Direction(match (c, self.take(b'?')) {
                    (b'/', false) => Up,
                    (b'/', true) => UpOrUnspecified,
                    (_, false) => Down,
                    (_, true) => DownOrUnspecified,
                })
            }
            _ => return Err(self.error("expected bond predicate")),
        })
    }
}

fn bond_start(c: u8) -> bool {
    matches!(
        c,
        b'!' | b'-' | b'=' | b'#' | b'$' | b':' | b'~' | b'@' | b'/' | b'\\'
    )
}

fn reverse_bond(mut expr: Expr<BondPrimitive>) -> Expr<BondPrimitive> {
    fn reverse(e: &mut Expr<BondPrimitive>) {
        use BondDirectionQuery::*;
        match e {
            Expr::Primitive(BondPrimitive::Direction(d)) => {
                *d = match d {
                    Up => Down,
                    Down => Up,
                    UpOrUnspecified => DownOrUnspecified,
                    DownOrUnspecified => UpOrUnspecified,
                }
            }
            Expr::Not(e) => reverse(e),
            Expr::And(es) | Expr::Or(es) => es.iter_mut().for_each(reverse),
            _ => {}
        }
    }
    reverse(&mut expr);
    expr
}

impl SmartsPattern {
    fn attach(&mut self, atom: usize, neighbor: usize, bond: usize) {
        self.atoms[atom].chiral_order.push(neighbor);
        self.incident[atom].push(bond);
    }

    fn push_edge(&mut self, a: usize, b: usize, expr: Option<Expr<BondPrimitive>>) {
        self.bonds.push(QueryBond {
            a,
            b,
            expr: expr.unwrap_or(Expr::Primitive(BondPrimitive::SingleOrAromatic)),
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use AtomPrimitive::*;
    use Expr::Primitive as p;

    fn expr(src: &str) -> Expr<AtomPrimitive> {
        SmartsPattern::parse(src).unwrap().atoms[0].expr.clone()
    }

    #[test]
    fn boolean_precedence() {
        let c = p(AliphaticElement(6));
        let n = p(AliphaticElement(7));
        let r = p(RingMembership(None));
        let expected = Expr::Or(vec![c.clone(), Expr::And(vec![n.clone(), !r.clone()])]);
        assert_eq!(expr("[C,N&!R]"), expected);
        assert_eq!(expr("[!!C,N!R]"), expected);
        assert_eq!(
            expr("[#6;R;D3]"),
            Expr::And(vec![p(AtomicNumber(6)), r, p(Degree(3))])
        );
        assert_eq!(
            expr("[!#6;!#1]"),
            Expr::And(vec![!p(AtomicNumber(6)), !p(AtomicNumber(1))])
        );
        assert_eq!(
            expr("[O,N;H1,H2]"),
            Expr::And(vec![
                Expr::Or(vec![p(AliphaticElement(8)), n]),
                Expr::Or(vec![p(TotalH(1)), p(TotalH(2))])
            ])
        );
    }

    #[test]
    fn elements_and_hydrogen_grammar() {
        for (s, z) in [
            ("B", 5),
            ("C", 6),
            ("N", 7),
            ("O", 8),
            ("F", 9),
            ("P", 15),
            ("S", 16),
            ("Cl", 17),
            ("Br", 35),
            ("I", 53),
            ("[Fe]", 26),
            ("[Dy]", 66),
            ("[Ac]", 89),
        ] {
            assert_eq!(expr(s), p(AliphaticElement(z)), "{s}");
        }
        for (s, z) in [
            ("b", 5),
            ("c", 6),
            ("n", 7),
            ("o", 8),
            ("p", 15),
            ("s", 16),
            ("[as]", 33),
            ("[se]", 34),
            ("[te]", 52),
            ("[si]", 14),
        ] {
            assert_eq!(expr(s), p(AromaticElement(z)), "{s}");
        }
        let hydrogen = p(AliphaticElement(1));
        assert_eq!(expr("[H:7]"), hydrogen);
        assert_eq!(expr("[H]"), hydrogen);
        assert_eq!(
            expr("[2H]"),
            Expr::And(vec![p(Isotope(2)), hydrogen.clone()])
        );
        for (s, charge) in [("[H+]", 1), ("[H-]", -1)] {
            assert_eq!(
                expr(s),
                Expr::And(vec![hydrogen.clone(), p(FormalCharge(charge))])
            );
        }
        for (s, first, h) in [
            ("[CH3]", AliphaticElement(6), 3),
            ("[NH]", AliphaticElement(7), 1),
            ("[nH]", AromaticElement(7), 1),
            ("[#6H]", AtomicNumber(6), 1),
            ("[C;H2]", AliphaticElement(6), 2),
        ] {
            assert_eq!(expr(s), Expr::And(vec![p(first), p(TotalH(h))]));
        }
        assert_eq!(expr("[!H0]"), !p(TotalH(0)));
        assert_eq!(expr("[!H]"), !p(TotalH(1)));
        assert_eq!(
            expr("[C,H]"),
            Expr::Or(vec![p(AliphaticElement(6)), p(TotalH(1))])
        );
    }

    #[test]
    fn shorthands_and_qualifiers() {
        for (s, atom) in [
            ("*", Any),
            ("A", Aliphatic),
            ("a", Aromatic),
            ("[D]", Degree(1)),
            ("[X]", TotalConnectivity(1)),
            ("[v]", Valence(1)),
            ("[H1]", TotalH(1)),
            ("[h]", ImplicitH(None)),
            ("[h0]", ImplicitH(Some(0))),
            ("[R]", RingMembership(None)),
            ("[r]", RingSize(None)),
            ("[x]", RingConnectivity(None)),
            ("[z]", HeteroatomNeighbors(None)),
            ("[Z2]", AliphaticHeteroatomNeighbors(Some(2))),
        ] {
            assert_eq!(expr(s), p(atom), "{s}");
        }
        for (s, n) in [
            ("+", 1),
            ("++", 2),
            ("+2", 2),
            ("-", -1),
            ("--", -2),
            ("-2", -2),
            ("+0", 0),
            ("-0", 0),
        ] {
            assert_eq!(expr(&format!("[{s}]")), p(FormalCharge(n)));
        }
        use super::Hybridization::{S, Sp, Sp2, Sp3, Sp3d, Sp3d2};
        for (i, h) in [S, Sp, Sp2, Sp3, Sp3d, Sp3d2].into_iter().enumerate() {
            assert_eq!(expr(&format!("[^{i}]")), p(Hybridization(h)));
        }
        use ChiralQuery::*;
        for (s, c) in [
            ("@", CounterClockwise),
            ("@@", Clockwise),
            ("@?", CounterClockwiseOrUnspecified),
            ("@@?", ClockwiseOrUnspecified),
        ] {
            let source = format!("[13C{s}:42]");
            let g = SmartsPattern::parse(&source).unwrap();
            assert_eq!(g.atoms[0].atom_map, Some(42));
            assert_eq!(
                g.atoms[0].expr,
                Expr::And(vec![
                    p(Isotope(13)),
                    p(AliphaticElement(6)),
                    p(Chirality(c))
                ])
            );
            assert_eq!(g.source(), source);
        }
    }

    #[test]
    fn graph_order_grouping_and_ring_labels() {
        for label in [
            "0", "1", "2", "3", "4", "5", "6", "7", "8", "9", "%10", "%99",
        ] {
            let g = SmartsPattern::parse(&format!("N[C@]{label}(F)CC{label}")).unwrap();
            assert_eq!((g.atom_count(), g.bond_count()), (5, 5));
            assert_eq!(g.neighbors(1), &[0, 4, 2, 3]);
            assert_eq!(g.incident_bonds(1), &[0, 4, 1, 2]);
            assert!(!g.atoms[1].fragment_start);
        }
        for s in ["(C=O).(O)", "(C.N).(O)"] {
            let g = SmartsPattern::parse(s).unwrap();
            assert_eq!(
                g.atoms
                    .iter()
                    .map(|a| a.component_group)
                    .collect::<Vec<_>>(),
                [Some(0), Some(0), Some(1)]
            );
            assert!(g.has_component_grouping());
        }
        let g = SmartsPattern::parse("A.B").unwrap();
        assert!(!g.has_component_grouping());
        assert!(
            g.atoms
                .iter()
                .all(|a| a.fragment_start && a.component_group.is_none())
        );
        assert_eq!(g.bond_count(), 0);
    }

    #[test]
    fn bond_expressions_and_directional_closures() {
        use BondDirectionQuery::*;
        use BondPrimitive as B;
        for (s, e) in [
            ("", p(B::SingleOrAromatic)),
            ("-,=", Expr::Or(vec![p(B::Single), p(B::Double)])),
            ("!@", !p(B::Ring)),
            ("=;@", Expr::And(vec![p(B::Double), p(B::Ring)])),
            ("/", p(B::Direction(Up))),
            ("\\", p(B::Direction(Down))),
            ("/?", p(B::Direction(UpOrUnspecified))),
            ("\\?", p(B::Direction(DownOrUnspecified))),
            ("$", p(B::Quadruple)),
        ] {
            assert_eq!(
                SmartsPattern::parse(&format!("C{s}C")).unwrap().bonds[0].expr,
                e
            );
        }
        let g = SmartsPattern::parse("C/1CC\\1").unwrap();
        assert_eq!(g.bonds[2].expr, p(B::Direction(Up)));
    }

    #[test]
    fn recursive_patterns_have_local_indices_and_a_depth_limit() {
        let g = SmartsPattern::parse("[$([CX3]=O),$([CX3]-O)]").unwrap();
        assert_eq!(
            g.atoms[0].expr,
            Expr::Or(vec![p(Recursive(0)), p(Recursive(1))])
        );
        assert_eq!(g.recursive_patterns()[0].source(), "[CX3]=O");
        assert_eq!(g.recursive_patterns()[1].source(), "[CX3]-O");
        for src in ["[C;$(C($(O)))]", "[C;$(C([$([O])]))]"] {
            let g = SmartsPattern::parse(src).unwrap();
            let child = &g.recursive_patterns()[0];
            assert_eq!(child.atoms[1].expr, p(Recursive(0)));
            assert_eq!(
                child.recursive_patterns()[0].atoms[0].expr,
                p(AliphaticElement(8))
            );
        }
        let mut s = "O".to_owned();
        for _ in 0..MAX_RECURSIVE_DEPTH {
            s = format!("[$({s})]");
        }
        assert!(SmartsPattern::parse(&s).is_ok());
        assert!(SmartsPattern::parse(&format!("[$({s})]")).is_err());
    }

    #[test]
    fn malformed_input_returns_a_smarts_diagnostic() {
        for s in [
            "",
            " ",
            "C(",
            "C)",
            "C()",
            "(C).",
            "(C)O",
            "C.",
            ".C",
            "C..O",
            "C=",
            "[]=C",
            "[C",
            "C]",
            "[C:]",
            "[C:4294967296]",
            "[C:2;N]",
            "[C;]",
            "[C,,N]",
            "[#]",
            "[#0]",
            "[#119]",
            "[D256]",
            "[+128]",
            "[^6]",
            "[Q]",
            "Fe",
            "T",
            "[T]",
            "C1CC",
            "C11",
            "C1C1",
            "C%1C",
            "C%01CC%01",
            "C-1CC=1",
            "C/1CC/1",
            "(C1).(CC1)",
            "[$()]",
            "[$(C]",
            "[$(C(])]",
            "C?",
            "Cé",
        ] {
            assert!(
                matches!(SmartsPattern::parse(s),Err(ChemError::ParseError{format,message}) if format == "SMARTS" && !message.is_empty()),
                "{s}"
            );
        }
    }
}
