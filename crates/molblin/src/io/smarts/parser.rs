//! SMARTS boolean expressions. Each low-AND operand is a disjunction of high-AND
//! terms. Keeping this shape avoids expanding expressions into disjunctive normal form.

use super::invalid;
use crate::data::elements::{element_by_symbol, element_by_z};
use crate::{
    AromaticityConstraint, Atom, AtomKind, AtomList, AtomQuery, BondOrder, BondQuery, BondTopology,
    ChemResult, GenericAtom, IoWarning, IoWarningCode, QueryCount,
};

fn omitted(warnings: &mut Vec<IoWarning>, message: impl Into<String>) {
    warnings.push(IoWarning {
        code: IoWarningCode::FeatureOmitted,
        message: message.into(),
    });
}

#[derive(Clone, PartialEq, Eq)]
struct Literal<T> {
    negated: bool,
    value: T,
}

type Term<T> = Vec<Literal<T>>;
type Expression<T> = Vec<Vec<Term<T>>>;

struct Cursor<'a>(&'a str);

impl Cursor<'_> {
    fn peek(&self) -> Option<u8> {
        self.0.as_bytes().first().copied()
    }

    fn take(&mut self) -> ChemResult<u8> {
        let byte = self
            .peek()
            .ok_or_else(|| invalid("expected query primitive"))?;
        if !byte.is_ascii() {
            return Err(invalid("non-ASCII query primitive"));
        }
        self.0 = &self.0[1..];
        Ok(byte)
    }

    fn eat(&mut self, byte: u8) -> bool {
        if self.peek() == Some(byte) {
            self.0 = &self.0[1..];
            true
        } else {
            false
        }
    }

    fn number<T: std::str::FromStr>(&mut self) -> ChemResult<Option<T>> {
        let n = self.0.bytes().take_while(u8::is_ascii_digit).count();
        if n == 0 {
            return Ok(None);
        }
        let (digits, rest) = self.0.split_at(n);
        self.0 = rest;
        digits
            .parse()
            .map(Some)
            .map_err(|_| invalid("integer outside supported range"))
    }

    fn recursive(&mut self) -> ChemResult<()> {
        if !self.eat(b'(') {
            return Err(invalid("expected ( after $"));
        }
        let mut closing = vec![b')'];
        while !closing.is_empty() {
            match self.take()? {
                b'(' => closing.push(b')'),
                b'[' => closing.push(b']'),
                end @ (b')' | b']') if closing.last() == Some(&end) => {
                    closing.pop();
                }
                b')' | b']' => return Err(invalid("mismatched delimiter in recursive SMARTS")),
                _ => {}
            }
        }
        Ok(())
    }
}

fn expression<T>(
    cursor: &mut Cursor<'_>,
    mut primitive: impl FnMut(&mut Cursor<'_>) -> ChemResult<T>,
) -> ChemResult<Expression<T>> {
    let mut groups = Vec::new();
    let mut alternatives = Vec::new();
    let mut term = Vec::new();
    loop {
        let mut negated = false;
        while cursor.eat(b'!') {
            negated = !negated;
        }
        term.push(Literal {
            negated,
            value: primitive(cursor)?,
        });
        match cursor.peek() {
            Some(b';' | b',') | None => {
                alternatives.push(std::mem::take(&mut term));
                if cursor.eat(b',') {
                    continue;
                }
                groups.push(std::mem::take(&mut alternatives));
                if !cursor.eat(b';') {
                    return Ok(groups);
                }
            }
            _ => {
                cursor.eat(b'&');
            }
        }
    }
}

use AromaticityConstraint::{Aliphatic, Aromatic};

#[derive(Clone, PartialEq, Eq)]
enum Predicate {
    Any,
    Element(u8, Option<AromaticityConstraint>),
    Aromaticity(AromaticityConstraint),
    Degree(u8),
    Ring(QueryCount),
    Valence(u8),
    Charge(i8),
    Mass(u16),
    Clockwise(bool),
    HydrogenOne,
    Omitted,
}

fn atom_primitive(
    c: &mut Cursor<'_>,
    hydrogen_element: bool,
    warnings: &mut Vec<IoWarning>,
) -> ChemResult<Predicate> {
    use Predicate::*;
    // A two-letter element takes precedence over its one-letter query prefix (Ac, Dy, Xe…).
    if let Some(symbol) = c.0.get(..2)
        && symbol.as_bytes()[0].is_ascii_uppercase()
        && symbol.as_bytes()[1].is_ascii_lowercase()
        && let Ok(element) = element_by_symbol(symbol)
    {
        c.0 = &c.0[2..];
        return Ok(Element(element.atomic_number, Some(Aliphatic)));
    }
    if let Some(symbol @ ("se" | "as")) = c.0.get(..2) {
        c.0 = &c.0[2..];
        return Ok(Element(
            if symbol == "se" { 34 } else { 33 },
            Some(Aromatic),
        ));
    }
    if c.peek().is_some_and(|b| b.is_ascii_digit()) {
        return Ok(Mass(
            c.number()?.ok_or_else(|| invalid("missing isotope mass"))?,
        ));
    }
    let token = c.take()?;
    Ok(match token {
        b'*' => Any,
        b'A' => Aromaticity(Aliphatic),
        b'a' => Aromaticity(Aromatic),
        b'#' => {
            let z = c
                .number()?
                .ok_or_else(|| invalid("missing atomic number"))?;
            element_by_z(z).map_err(|e| invalid(e.to_string()))?;
            Element(z, None)
        }
        b'H' if hydrogen_element && !c.peek().is_some_and(|b| b.is_ascii_digit()) => {
            Element(1, None)
        }
        b'D' => Degree(c.number()?.unwrap_or(1)),
        b'v' => Valence(c.number()?.unwrap_or(1)),
        b'x' => Ring(
            c.number()?
                .map_or(QueryCount::AtLeast(1), QueryCount::Exact),
        ),
        b'R' | b'r' => {
            let count = c.number::<u32>()?;
            if token == b'R' && count == Some(0) {
                Ring(QueryCount::Exact(0))
            } else {
                if count.is_some() {
                    omitted(
                        warnings,
                        if token == b'R' {
                            "exact SSSR ring count is not preserved"
                        } else {
                            "exact ring size is not preserved"
                        },
                    );
                }
                Ring(QueryCount::AtLeast(2))
            }
        }
        b'X' | b'h' | b'H' => {
            let count = c.number::<u32>()?.unwrap_or(1);
            omitted(
                warnings,
                format!("{} count is not preserved in AtomQuery", token as char),
            );
            if token == b'H' && count == 1 {
                HydrogenOne
            } else {
                Omitted
            }
        }
        b'+' | b'-' => {
            let magnitude = match c.number::<u32>()? {
                Some(n) => n,
                None => {
                    let mut n = 1u32;
                    while c.eat(token) {
                        n = n.checked_add(1).ok_or_else(|| invalid("charge overflow"))?;
                    }
                    n
                }
            };
            let value = i8::try_from(magnitude).map_err(|_| invalid("charge overflow"))?;
            Charge(if token == b'-' { -value } else { value })
        }
        b'@' => {
            let clockwise = c.eat(b'@');
            if c.eat(b'?') {
                omitted(warnings, "optional tetrahedral chirality is not preserved");
            }
            Clockwise(clockwise)
        }
        b'$' => {
            c.recursive()?;
            omitted(
                warnings,
                "recursive SMARTS $(...) is not preserved in AtomQuery",
            );
            Omitted
        }
        b'b' | b'c' | b'n' | b'o' | b'p' | b's' => {
            let symbol = char::from(token.to_ascii_uppercase()).to_string();
            Element(element_by_symbol(&symbol)?.atomic_number, Some(Aromatic))
        }
        tok if tok.is_ascii_uppercase() => {
            let symbol = char::from(token).to_string();
            let e = element_by_symbol(&symbol)
                .map_err(|_| invalid(format!("unknown element {symbol}")))?;
            Element(e.atomic_number, Some(Aliphatic))
        }
        other => {
            return Err(invalid(format!(
                "unexpected atom primitive '{}'",
                char::from(other)
            )));
        }
    })
}

#[derive(Default)]
struct Constraints {
    elements: Option<Vec<u8>>,
    excluded: Vec<u8>,
    query: AtomQuery,
    charge: Option<i8>,
    mass: Option<u16>,
    valence: Option<u8>,
    clockwise: Option<bool>,
    excluded_degrees: Vec<u8>,
    excluded_ring_bonds: Vec<u8>,
}

fn constrain<T: Eq>(slot: &mut Option<T>, value: T, warnings: &mut Vec<IoWarning>) {
    if slot.as_ref().is_some_and(|old| old != &value) {
        omitted(warnings, "conflicting atom constraints cannot be preserved");
    } else {
        *slot = Some(value);
    }
}

impl Constraints {
    fn intersect(&mut self, elements: Vec<u8>) {
        if let Some(current) = &mut self.elements {
            current.retain(|z| elements.contains(z));
        } else {
            self.elements = Some(elements);
        }
    }

    fn literal(&mut self, lit: &Literal<Predicate>, warnings: &mut Vec<IoWarning>) {
        use Predicate::*;
        match (&lit.value, lit.negated) {
            (Any, false) | (Omitted | HydrogenOne, _) => {}
            (Element(z, aromaticity), false) => {
                self.intersect(vec![*z]);
                if let Some(a) = aromaticity {
                    constrain(&mut self.query.aromaticity, *a, warnings);
                }
            }
            (Element(z, a), true) => {
                self.excluded.push(*z);
                if a.is_some() {
                    omitted(warnings, "negated element aromaticity is not preserved");
                }
            }
            (Aromaticity(a), negated) => {
                let a = if negated {
                    if *a == Aromatic { Aliphatic } else { Aromatic }
                } else {
                    *a
                };
                constrain(&mut self.query.aromaticity, a, warnings);
            }
            (Degree(n), false) => constrain(
                &mut self.query.substitution_count,
                QueryCount::Exact(*n),
                warnings,
            ),
            (Ring(count), false) => constrain(&mut self.query.ring_bond_count, *count, warnings),
            (Degree(n), true) => self.excluded_degrees.push(*n),
            (Ring(QueryCount::Exact(n)), true) => self.excluded_ring_bonds.push(*n),
            (Valence(n), false) => constrain(&mut self.valence, *n, warnings),
            (Charge(n), false) => {
                if *n == 0 {
                    omitted(
                        warnings,
                        "explicit neutral-charge constraint is not preserved",
                    );
                }
                constrain(&mut self.charge, *n, warnings);
            }
            (Mass(n), false) => constrain(&mut self.mass, *n, warnings),
            (Clockwise(cw), false) => constrain(&mut self.clockwise, *cw, warnings),
            _ => omitted(warnings, "negated atom predicate is not representable"),
        }
    }

    fn alternatives(&mut self, terms: &[Term<Predicate>], warnings: &mut Vec<IoWarning>) {
        // Factor constraints common to every alternative. For example
        // [#6&v4,#7&v4] is representable as [#6,#7;v4].
        let extra = |lit: &Literal<Predicate>| {
            lit.negated
                || !matches!(
                    lit.value,
                    Predicate::Element(..) | Predicate::Aromaticity(_) | Predicate::Any
                )
        };
        let common: Vec<_> = terms[0]
            .iter()
            .filter(|lit| extra(lit) && terms[1..].iter().all(|t| t.contains(lit)))
            .collect();
        for &lit in &common {
            self.literal(lit, warnings);
        }
        let mut elements = Vec::new();
        let mut first_aromaticity = None;
        let mut agree = true;
        for (i, term) in terms.iter().enumerate() {
            let mut branch = Self::default();
            for literal in term {
                if !extra(literal) {
                    branch.literal(literal, warnings);
                }
            }
            let Some(z) = branch.elements.filter(|z| z.len() == 1) else {
                omitted(
                    warnings,
                    "disjunction of non-element predicates is not preserved",
                );
                return;
            };
            if !elements.contains(&z[0]) {
                elements.push(z[0]);
            }
            if i == 0 {
                first_aromaticity = branch.query.aromaticity;
            }
            agree &= first_aromaticity == branch.query.aromaticity;
            if term.iter().any(|lit| extra(lit) && !common.contains(&lit)) {
                omitted(
                    warnings,
                    "branch-specific atom constraints are not preserved",
                );
            }
        }
        self.intersect(elements);
        if agree {
            if let Some(a) = first_aromaticity {
                constrain(&mut self.query.aromaticity, a, warnings);
            }
        } else {
            omitted(warnings, "branch-specific aromaticity is not preserved");
        }
    }

    fn finish(
        mut self,
        map: Option<u32>,
        warnings: &mut Vec<IoWarning>,
    ) -> ChemResult<(Atom, Option<bool>)> {
        for (mut excluded, slot) in [
            (self.excluded_degrees, &mut self.query.substitution_count),
            (self.excluded_ring_bonds, &mut self.query.ring_bond_count),
        ] {
            if excluded.is_empty() {
                continue;
            }
            excluded.sort_unstable();
            excluded.dedup();
            if let Ok(n) = u8::try_from(excluded.len())
                && excluded.iter().copied().eq(0..n)
            {
                constrain(slot, QueryCount::AtLeast(n), warnings);
            } else {
                omitted(warnings, "negated count predicates cannot be preserved");
            }
        }
        let kind = if let Some(mut elements) = self.elements {
            elements.retain(|z| !self.excluded.contains(z));
            match elements.as_slice() {
                [] => {
                    omitted(
                        warnings,
                        "unsatisfiable element constraints cannot be preserved",
                    );
                    AtomKind::Generic(GenericAtom::Any)
                }
                [z] => AtomKind::Element(*z),
                _ => AtomKind::List(AtomList {
                    elements,
                    negated: false,
                }),
            }
        } else {
            self.excluded.sort_unstable();
            self.excluded.dedup();
            match self.excluded.as_slice() {
                [] => AtomKind::Generic(GenericAtom::Any),
                [1] => AtomKind::Generic(GenericAtom::AnyHeavy),
                [1, 6] => AtomKind::Generic(GenericAtom::Hetero),
                _ => AtomKind::List(AtomList {
                    elements: self.excluded,
                    negated: true,
                }),
            }
        };
        let mut atom = Atom::with_kind(kind)?.with_query(self.query);
        atom.atom_map = map;
        atom.formal_charge = self.charge.unwrap_or_default();
        atom.explicit_valence = self.valence;
        if self.mass.is_some() && atom.atomic_number().is_none() {
            omitted(
                warnings,
                "isotope on generic or list atom cannot be preserved",
            );
        } else {
            atom.isotope = self.mass;
        }
        atom.validate().map_err(|e| invalid(e.to_string()))?;
        Ok((atom, self.clockwise))
    }
}

// A tetrahedral site also needs the virtual H slot convention for layout.
type ParsedAtom = (Atom, Option<(bool, bool)>);

pub(super) fn parse_atom(token: &str, warnings: &mut Vec<IoWarning>) -> ChemResult<ParsedAtom> {
    let (body, map) = if token.starts_with('[') {
        let body = token
            .strip_prefix('[')
            .and_then(|t| t.strip_suffix(']'))
            .ok_or_else(|| invalid("unclosed bracket atom"))?;
        // Only a trailing colon followed entirely by digits can be an outer map.
        // Colons inside a recursive query are followed by its closing parenthesis.
        if let Some((query, digits)) = body.rsplit_once(':')
            && digits.bytes().all(|b| b.is_ascii_digit())
        {
            let map = digits
                .parse::<u32>()
                .ok()
                .filter(|n| *n > 0)
                .ok_or_else(|| invalid("expected positive atom map"))?;
            (query, Some(map))
        } else {
            (body, None)
        }
    } else {
        if !matches!(
            token,
            "B" | "C"
                | "N"
                | "O"
                | "P"
                | "S"
                | "F"
                | "Cl"
                | "Br"
                | "I"
                | "b"
                | "c"
                | "n"
                | "o"
                | "p"
                | "s"
                | "*"
                | "A"
                | "a"
        ) {
            return Err(invalid(format!("invalid bare atom {token}")));
        }
        (token, None)
    };
    // Element H has its own short bracket form, with optional isotope, charge,
    // and map. In compound predicates H is a hydrogen count even when it
    // comes first ([H;#6]). The requested [!H] shorthand excludes element 1.
    let isotope_or_h = body.trim_start_matches('!');
    let hydrogen_element = isotope_or_h
        .trim_start_matches(|c: char| c.is_ascii_digit())
        .strip_prefix('H')
        .is_some_and(|rest| match rest.as_bytes() {
            [] => true,
            [sign @ (b'+' | b'-'), charge @ ..] => {
                charge.iter().all(|b| b == sign) || charge.iter().all(u8::is_ascii_digit)
            }
            _ => false,
        });
    let mut cursor = Cursor(body);
    let expr = expression(&mut cursor, |c| {
        atom_primitive(c, hydrogen_element, warnings)
    })?;
    let mut result = Constraints::default();
    let mut requires_hydrogen = false;
    for group in expr {
        requires_hydrogen |= group.iter().all(|term| {
            term.iter()
                .any(|literal| !literal.negated && literal.value == Predicate::HydrogenOne)
        });
        match group.as_slice() {
            [term] => {
                for literal in term {
                    result.literal(literal, warnings);
                }
            }
            terms => result.alternatives(terms, warnings),
        }
    }
    let (atom, clockwise) = result.finish(map, warnings)?;
    Ok((atom, clockwise.map(|cw| (cw, requires_hydrogen))))
}

// Each half of the truth table is one bond topology. Within it, three bits
// distinguish the directional variants of a single bond. Boolean operators
// act on the table before conversion back to authored bond properties.
const UP: u16 = 1;
const DOWN: u16 = 2;
const SINGLE: u16 = UP | DOWN | 4;
const DOUBLE: u16 = 8;
const TRIPLE: u16 = 16;
const QUADRUPLE: u16 = 32;
const AROMATIC: u16 = 64;
const ORDERS: u16 = 127;
const ALL_BONDS: u16 = ORDERS | (ORDERS << 7);

type ParsedBond = (BondOrder, BondQuery, BondTopology, Option<bool>);

pub(super) fn parse_bond(token: &str, warnings: &mut Vec<IoWarning>) -> ChemResult<ParsedBond> {
    if token.is_empty() {
        return Ok((
            BondOrder::Single,
            BondQuery::SingleOrAromatic,
            BondTopology::Either,
            None,
        ));
    }
    let expr = expression(&mut Cursor(token), |cursor| {
        let order = match cursor.take()? {
            b'-' => SINGLE,
            b'=' => DOUBLE,
            b'#' => TRIPLE,
            b'$' => QUADRUPLE,
            b':' => AROMATIC,
            b'~' => ORDERS,
            b'@' => return Ok(ORDERS << 7),
            slash @ (b'/' | b'\\') => {
                if cursor.eat(b'?') {
                    omitted(warnings, "optional bond direction is not preserved");
                }
                if slash == b'/' { UP } else { DOWN }
            }
            _ => return Err(invalid("invalid bond primitive")),
        };
        Ok(order | (order << 7))
    })?;
    let mut matches = ALL_BONDS;
    for alternatives in expr {
        let mut union = 0;
        for term in alternatives {
            let mut intersection = ALL_BONDS;
            for Literal { value, negated } in term {
                intersection &= if negated { !value } else { value };
            }
            union |= intersection;
        }
        matches &= union;
    }
    let chain = matches & ORDERS;
    let ring = matches >> 7;
    let (mask, topology) = match (chain, ring) {
        (0, ring) => (ring, BondTopology::Ring),
        (chain, 0) => (chain, BondTopology::Chain),
        (chain, ring) if chain == ring => (chain, BondTopology::Either),
        _ => (0, BondTopology::Either),
    };
    let (order, query, direction) = match mask {
        SINGLE => (BondOrder::Single, BondQuery::None, None),
        UP | DOWN => (BondOrder::Single, BondQuery::None, Some(mask == UP)),
        DOUBLE => (BondOrder::Double, BondQuery::None, None),
        TRIPLE => (BondOrder::Triple, BondQuery::None, None),
        QUADRUPLE => (BondOrder::Quadruple, BondQuery::None, None),
        AROMATIC => (BondOrder::Aromatic, BondQuery::None, None),
        ORDERS => (BondOrder::Single, BondQuery::Any, None),
        m if m == SINGLE | DOUBLE => (BondOrder::Single, BondQuery::SingleOrDouble, None),
        m if m == SINGLE | AROMATIC => (BondOrder::Single, BondQuery::SingleOrAromatic, None),
        m if m == DOUBLE | AROMATIC => (BondOrder::Single, BondQuery::DoubleOrAromatic, None),
        _ => {
            omitted(
                warnings,
                format!("bond expression {token} cannot be preserved"),
            );
            return Ok((
                BondOrder::Single,
                BondQuery::Any,
                BondTopology::Either,
                None,
            ));
        }
    };
    Ok((order, query, topology, direction))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(query: &str) -> (Atom, Vec<IoWarning>) {
        let mut warnings = Vec::new();
        let (atom, _) = parse_atom(query, &mut warnings).unwrap();
        (atom, warnings)
    }

    #[test]
    fn atom_boolean_precedence_and_local_aromaticity() {
        let (a, w) = read("[#6,#7;a;D2:4]");
        assert!(w.is_empty());
        assert_eq!(
            a.kind,
            AtomKind::List(AtomList {
                elements: vec![6, 7],
                negated: false
            })
        );
        assert_eq!(a.query.aromaticity, Some(Aromatic));
        assert_eq!(a.query.substitution_count, Some(QueryCount::Exact(2)));
        assert_eq!(a.atom_map, Some(4));
        assert!(!read("[#6,#7&D2]").1.is_empty());
        let (a, w) = read("[#6&v4,#7&v4]");
        assert!(w.is_empty());
        assert_eq!(a.explicit_valence, Some(4));
        assert!(!read("[c,N]").1.is_empty());
        assert_eq!(
            read("[!#1;!#6]").0.kind,
            AtomKind::Generic(GenericAtom::Hetero)
        );
        assert_eq!(
            read("[!D0;!D1]").0.query.substitution_count,
            Some(QueryCount::AtLeast(2))
        );
    }

    #[test]
    fn hydrogen_context_and_recursive_map() {
        for query in ["[H]", "[H+]", "[2H]", "[H:7]"] {
            assert_eq!(read(query).0.kind, AtomKind::Element(1));
        }
        assert_eq!(
            read("[!H]").0.kind,
            AtomKind::Generic(GenericAtom::AnyHeavy)
        );
        for query in ["[H2]", "[CH]", "[C;H2]", "[H;#6]"] {
            assert!(!read(query).1.is_empty());
        }
        assert_eq!(read("[H;#6]").0.atomic_number(), Some(6));
        for query in ["[+0]", "[-0]"] {
            let (a, w) = read(query);
            assert_eq!(a.formal_charge, 0);
            assert!(
                w.iter()
                    .any(|warning| warning.code == IoWarningCode::FeatureOmitted)
            );
        }
        let (a, w) = read("[13#6;$([#6:1](-O)[$(N)]):2]");
        assert_eq!(a.isotope, Some(13));
        assert_eq!(a.atom_map, Some(2));
        assert_eq!(w.len(), 1);
        assert!(w[0].message.contains("recursive SMARTS"));
    }

    #[test]
    fn bond_boolean_precedence_and_topology() {
        let mut w = vec![];
        assert_eq!(
            parse_bond("!@", &mut w).unwrap(),
            (BondOrder::Single, BondQuery::Any, BondTopology::Chain, None)
        );
        assert_eq!(
            parse_bond("-,:;@", &mut w).unwrap(),
            (
                BondOrder::Single,
                BondQuery::SingleOrAromatic,
                BondTopology::Ring,
                None
            )
        );
        assert!(w.is_empty());
        for query in ["!= ", "-,:&@", "~;!#"] {
            let before = w.len();
            parse_bond(query.trim(), &mut w).unwrap();
            assert!(w.len() > before);
        }
        assert!(parse_bond("-,", &mut w).is_err());
    }
}
