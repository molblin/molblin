//! Executable SMARTS predicates (FR-6.2.2.3).

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Expr<P> {
    Primitive(P),
    Not(Box<Self>),
    And(Vec<Self>),
    Or(Vec<Self>),
}

impl<P> Expr<P> {
    pub fn and(terms: Vec<Self>) -> Self {
        Self::combine(terms, true)
    }

    pub fn or(terms: Vec<Self>) -> Self {
        Self::combine(terms, false)
    }

    /// Construct a negation, simplifying a double negative.
    #[expect(
        clippy::should_implement_trait,
        reason = "named constructor delegates to the Not implementation"
    )]
    pub fn not(self) -> Self {
        !self
    }

    fn combine(mut terms: Vec<Self>, conjunction: bool) -> Self {
        if terms.len() == 1 {
            return terms.remove(0);
        }
        let mut flat = Vec::new();
        for term in terms {
            match term {
                Self::And(children) if conjunction => flat.extend(children),
                Self::Or(children) if !conjunction => flat.extend(children),
                other => flat.push(other),
            }
        }
        if conjunction {
            Self::And(flat)
        } else {
            Self::Or(flat)
        }
    }

    pub(crate) fn evaluate(&self, test: &mut impl FnMut(&P) -> bool) -> bool {
        match self {
            Self::Primitive(p) => test(p),
            Self::Not(e) => !e.evaluate(test),
            Self::And(es) => es.iter().all(|e| e.evaluate(test)),
            Self::Or(es) => es.iter().any(|e| e.evaluate(test)),
        }
    }
}

impl<P> std::ops::Not for Expr<P> {
    type Output = Self;
    fn not(self) -> Self {
        match self {
            Self::Not(e) => *e,
            other => Self::Not(Box::new(other)),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Hybridization {
    S,
    Sp,
    Sp2,
    Sp3,
    Sp3d,
    Sp3d2,
    Other,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ChiralQuery {
    CounterClockwise,
    Clockwise,
    CounterClockwiseOrUnspecified,
    ClockwiseOrUnspecified,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BondDirectionQuery {
    Up,
    Down,
    UpOrUnspecified,
    DownOrUnspecified,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AtomPrimitive {
    Any,
    Aliphatic,
    Aromatic,
    AtomicNumber(u8),
    AliphaticElement(u8),
    AromaticElement(u8),
    Degree(u8),
    TotalConnectivity(u8),
    Valence(u8),
    TotalH(u8),
    ImplicitH(Option<u8>),
    FormalCharge(i8),
    RingMembership(Option<u8>),
    /// Numbered r tests the smallest ring in the symmetrized SSSR.
    RingSize(Option<u8>),
    RingConnectivity(Option<u8>),
    Isotope(u16),
    Hybridization(Hybridization),
    HeteroatomNeighbors(Option<u8>),
    AliphaticHeteroatomNeighbors(Option<u8>),
    Chirality(ChiralQuery),
    Recursive(usize),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BondPrimitive {
    Single,
    Double,
    Triple,
    Quadruple,
    Aromatic,
    Any,
    Ring,
    Direction(BondDirectionQuery),
    SingleOrAromatic,
}
