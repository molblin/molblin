use super::*;
use crate::BondOrder;

fn count_matches(actual: u8, query: Option<u8>) -> bool {
    query.map_or(actual > 0, |n| actual == n)
}

/// Evaluate a query at one target atom. Recursive indices are local to the
/// owning pattern. Tetrahedral parity is resolved after neighbor mapping.
pub fn eval_atom_expr<F>(
    expr: &Expr<AtomPrimitive>,
    atom_idx: usize,
    ctx: &TargetContext,
    eval_recursive: F,
) -> bool
where
    F: FnMut(usize, usize) -> bool,
{
    eval_atom_expr_with_chirality(expr, atom_idx, ctx, eval_recursive, |_| true)
}

pub(super) fn eval_atom_expr_with_chirality(
    expr: &Expr<AtomPrimitive>,
    atom_idx: usize,
    ctx: &TargetContext,
    mut eval_recursive: impl FnMut(usize, usize) -> bool,
    chirality: impl Fn(ChiralQuery) -> bool,
) -> bool {
    use AtomPrimitive::*;
    let Some(a) = ctx.atom(atom_idx) else {
        return false;
    };
    expr.evaluate(&mut |p| {
        !a.overflowed_predicates.contains(p)
            && match *p {
                Any => true,
                Chirality(c) => chirality(c),
                Aliphatic => !a.is_aromatic,
                Aromatic => a.is_aromatic,
                AtomicNumber(n) => a.atomic_number.unwrap_or(0) == n,
                AliphaticElement(n) => !a.is_aromatic && a.atomic_number == Some(n),
                AromaticElement(n) => a.is_aromatic && a.atomic_number == Some(n),
                Degree(n) => a.explicit_degree == n,
                TotalConnectivity(n) => a.total_connectivity == n,
                Valence(n) => a.total_valence == n,
                TotalH(n) => a.total_h == n,
                ImplicitH(n) => count_matches(a.implicit_h, n),
                FormalCharge(n) => a.formal_charge == n,
                RingMembership(n) => count_matches(a.ring_count, n),
                RingSize(n) => count_matches(a.smallest_ring_size.unwrap_or(0), n),
                RingConnectivity(n) => count_matches(a.ring_connectivity, n),
                Isotope(n) => a.isotope.unwrap_or(0) == n,
                Hybridization(h) => a.hybridization == h,
                HeteroatomNeighbors(n) => count_matches(a.heteroatom_neighbors, n),
                AliphaticHeteroatomNeighbors(n) => {
                    count_matches(a.aliphatic_heteroatom_neighbors, n)
                }
                Recursive(id) => eval_recursive(id, atom_idx),
            }
    })
}

/// Directional predicates first require a single bond. Relative stereochemistry
/// can then be resolved on the mapped double-bond neighborhood.
pub fn eval_bond_expr(expr: &Expr<BondPrimitive>, bond_idx: usize, ctx: &TargetContext) -> bool {
    eval_bond_expr_with_direction(expr, bond_idx, ctx, |_| true)
}

pub(super) fn eval_bond_expr_with_direction(
    expr: &Expr<BondPrimitive>,
    bond_idx: usize,
    ctx: &TargetContext,
    direction: impl Fn(BondDirectionQuery) -> bool,
) -> bool {
    use BondPrimitive::*;
    let Some(b) = ctx.bond(bond_idx) else {
        return false;
    };
    expr.evaluate(&mut |p| match p {
        Single => !b.is_aromatic && b.order == BondOrder::Single,
        Direction(d) => !b.is_aromatic && b.order == BondOrder::Single && direction(*d),
        Double => !b.is_aromatic && b.order == BondOrder::Double,
        Triple => !b.is_aromatic && b.order == BondOrder::Triple,
        Quadruple => !b.is_aromatic && b.order == BondOrder::Quadruple,
        Aromatic => b.is_aromatic,
        Any => true,
        Ring => b.in_ring,
        SingleOrAromatic => b.is_aromatic || b.order == BondOrder::Single,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Molecule;

    fn context(smiles: &str) -> TargetContext {
        TargetContext::from_molecule(&Molecule::from_smiles(smiles).unwrap())
    }

    #[test]
    fn atom_predicates_on_smiles_targets() {
        for (smiles, atom, yes, no) in [
            (
                "c1ccccc1",
                0,
                "[c;a;D2;X3;v4;H1;h;R;R1;r;r6;x;x2;^2]",
                "[A,R0,r5,x3,h0]",
            ),
            ("n1ccccc1", 0, "[n;H0;h0;^2]", "[N,h]"),
            ("n1ccccc1", 1, "[z;z1;Z0]", "[Z,z2]"),
            ("c1cc[nH]c1", 3, "[nH;r5;^2]", "[r6,H0]"),
            (
                "CCO",
                1,
                "[CD2X4v4H2h2;h;R0;r0;x0;z;Z;^3]",
                "[a,R,r,x,h0,Z0]",
            ),
            ("CCO", 2, "[OD1H1z0Z0^3]", "[z,Z]"),
            ("CC(=O)O", 1, "[CX3D3H0z2Z2^2]", "[H,^3]"),
            ("CC(=O)O", 3, "[OH1^2]", "[^3]"),
            ("O=S(=O)(C)N", 4, "[N^3]", "[^2]"),
            ("[CH3]", 0, "[C^3]", "[^2]"),
            ("CC(C)=O", 3, "[O^2;v2]", "[O^3]"),
            ("CC#N", 1, "[CX2v4^1]", "[^2,^3]"),
            ("CC#N", 2, "[ND1X1v3^1]", "[^2]"),
            ("C#C", 0, "[CX2H1^1]", "[^2]"),
            ("C=C=C", 1, "[CX2H0^1]", "[^2]"),
            ("C1CCCCC1", 0, "[A;R1;r6;x2;H2;^3]", "[a,r5,x3]"),
            ("c1ccc2ccccc2c1", 3, "[R2;r6;x3;H0]", "[R1,x2]"),
            ("Nc1ccccc1", 0, "[NH2^2]", "[^3]"),
            ("CC(=O)N", 3, "[NH2^2]", "[^3]"),
            ("[O-][N+](=O)c1ccccc1", 1, "[N+;z2;Z2;^2]", "[+0]"),
            ("[NH4+]", 0, "[N+;D0;X4;H4;v4;^3]", "[-,+0]"),
            ("CC(=O)[O-]", 3, "[O-;H0;^2]", "[+0,H1]"),
            ("[13CH4]", 0, "[13C;H4;^3]", "[0*,12C]"),
            ("[H]C", 1, "[0C;D1;X4;H4;h3]", "[D0,h4]"),
            ("[H]C", 0, "[H]", "[^3]"),
            ("P(F)(F)(F)(F)F", 0, "[^4]", "[^3,^5]"),
            ("S(F)(F)(F)(F)(F)F", 0, "[^5]", "[^3,^4]"),
        ] {
            let ctx = context(smiles);
            for (q, expected) in [(yes, true), (no, false)] {
                let g = SmartsPattern::parse(q).unwrap();
                assert_eq!(
                    eval_atom_expr(&g.atoms()[0].expr, atom, &ctx, |_, _| unreachable!()),
                    expected,
                    "{smiles} atom {atom}, {q}: {:?}",
                    ctx.atom(atom)
                );
            }
        }
    }

    #[test]
    fn exact_predicates_distinguish_large_macrocycles_at_the_u8_boundary() {
        for size in [255, 256] {
            let ctx = context(&format!("C1{}1", "C".repeat(size - 1)));
            for (src, expected) in [("[r]", true), ("[r255]", size == 255), ("[r0]", false)] {
                let q = SmartsPattern::parse(src).unwrap();
                assert_eq!(
                    eval_atom_expr(&q.atoms()[0].expr, 0, &ctx, |_, _| false),
                    expected
                );
            }
        }
    }

    #[test]
    fn ring_sizes_and_component_ids() {
        let ctx = context("C1CC12CCC2.O");
        let junction = ctx.atom(2).unwrap();
        assert_eq!(junction.ring_sizes, [3, 4]);
        assert_eq!(junction.smallest_ring_size, Some(3));
        assert!(!eval_atom_expr(
            &Expr::Primitive(AtomPrimitive::RingSize(Some(4))),
            2,
            &ctx,
            |_, _| false
        ));
        assert_eq!(ctx.atom(0).unwrap().component_id, junction.component_id);
        assert_ne!(ctx.atom(6).unwrap().component_id, junction.component_id);
    }

    #[test]
    fn bond_predicates_on_smiles_targets() {
        for (smiles, bond, yes, no) in [
            (
                "C1=CC=CC=C1",
                0,
                vec![":", "@", "", "~"],
                vec!["-", "=", "!@", "/"],
            ),
            (
                "C1CCCCC1",
                0,
                vec!["-", "@", "", "/", "\\?"],
                vec![":", "!@", "="],
            ),
            (
                "CC=O",
                1,
                vec!["=", "!@", "-,="],
                vec!["-", "", ":", "=;@", "/?"],
            ),
            ("CC#N", 1, vec!["#", "!@", "~"], vec!["=", "-", "", "$"]),
            ("CCO", 0, vec!["", "/", "\\", "!@"], vec![":", "=", "@"]),
        ] {
            let ctx = context(smiles);
            for (predicates, expected) in [(yes, true), (no, false)] {
                for predicate in predicates {
                    let query = SmartsPattern::parse(&format!("*{predicate}*")).unwrap();
                    assert_eq!(
                        eval_bond_expr(&query.bonds()[0].expr, bond, &ctx),
                        expected,
                        "{smiles} {predicate}"
                    );
                }
            }
        }
        let mut builder = crate::MolBuilder::new();
        let a = builder.add_element(24).unwrap();
        let b = builder.add_element(24).unwrap();
        builder.add_bond_with_order(a, b, BondOrder::Quadruple);
        let ctx = TargetContext::from_molecule(&builder.build().unwrap());
        assert!(eval_bond_expr(
            &Expr::Primitive(BondPrimitive::Quadruple),
            0,
            &ctx
        ));
    }

    #[test]
    fn recursive_callback_receives_anchor_and_short_circuits() {
        let query = SmartsPattern::parse("[@;$([C]),$([O])]").unwrap();
        let expr = &query.atoms()[0].expr;
        let ctx = context("CCO");
        for (anchor, expected) in [(0, vec![0]), (2, vec![0, 1])] {
            let mut calls = vec![];
            assert!(eval_atom_expr(expr, anchor, &ctx, |child, i| {
                calls.push(child);
                assert_eq!(i, anchor);
                eval_atom_expr(
                    &query.recursive_patterns()[child].atoms()[0].expr,
                    i,
                    &ctx,
                    |_, _| unreachable!(),
                )
            }));
            assert_eq!(calls, expected);
        }
        assert!(!eval_atom_expr(expr, 3, &ctx, |_, _| unreachable!()));
        assert!(!eval_bond_expr(
            &Expr::Primitive(BondPrimitive::Any),
            2,
            &ctx
        ));
    }
}
