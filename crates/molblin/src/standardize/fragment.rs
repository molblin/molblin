use std::cmp::Ordering;

use super::extract_atoms_subset;
use crate::{ChemResult, Molecule};

#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct LargestFragmentOptions {
    /// Rank carbon-containing components ahead of inorganic components.
    pub prefer_organic: bool,
}

pub fn largest_fragment(molecule: &Molecule) -> ChemResult<Molecule> {
    largest_fragment_with(molecule, &Default::default())
}

pub fn largest_fragment_with(
    molecule: &Molecule,
    options: &LargestFragmentOptions,
) -> ChemResult<Molecule> {
    let topology = molecule.components();
    if topology.components.len() < 2 {
        return Ok(molecule.clone());
    }
    let valences = molecule.valence();
    let mut best_score = None;
    let mut candidates = Vec::new();
    for component in topology.components {
        let mut organic = false;
        let mut count = component.atoms.len();
        let mut weight = 0i64;
        for &i in &component.atoms {
            let atom = &molecule.atoms()[i];
            let z = atom.atomic_number().unwrap_or(0);
            organic |= z == 6;
            let h = valences[i].implicit_hydrogens;
            count += usize::from(h);
            // RDKit's ranking weight, in tenths (distinct from molecular mass).
            weight +=
                1000 * i64::from(z) + 10 * i64::from(atom.isotope.unwrap_or(0)) + 10 * i64::from(h)
                    - i64::from(atom.formal_charge);
        }
        let score = (options.prefer_organic && organic, count, weight);
        match Some(score).cmp(&best_score) {
            Ordering::Less => continue,
            Ordering::Greater => {
                best_score = Some(score);
                candidates.clear();
            }
            Ordering::Equal => {}
        }
        candidates.push(component.atoms);
    }
    if let [indices] = candidates.as_slice() {
        return extract_atoms_subset(molecule, indices);
    }
    let mut best = None;
    for indices in candidates {
        let fragment = extract_atoms_subset(molecule, &indices)?;
        let smiles = fragment.to_canonical_smiles()?;
        if best
            .as_ref()
            .is_none_or(|(previous, _)| smiles <= *previous)
        {
            best = Some((smiles, fragment));
        }
    }
    Ok(best.map_or_else(|| molecule.clone(), |(_, fragment)| fragment))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scores_hydrogens_then_atomic_number_isotope_and_charge() -> ChemResult<()> {
        for (input, expected) in [
            ("CC.OO", "CC"),
            ("[13CH4].C", "[13CH4]"),
            ("[Cl-].[Cl]", "[Cl-]"),
            ("CCCC.CC(C)C", "CC(C)C"),
        ] {
            assert_eq!(
                Molecule::from_smiles(input)?
                    .largest_fragment()?
                    .to_canonical_smiles()?,
                Molecule::from_smiles(expected)?.to_canonical_smiles()?
            );
        }
        let mixed = Molecule::from_smiles("C#N.Cl[Pt](Cl)(Cl)Cl")?;
        assert_eq!(mixed.largest_fragment()?.atom_count(), 5);
        assert_eq!(
            mixed
                .largest_fragment_with(&LargestFragmentOptions {
                    prefer_organic: true
                })?
                .atom_count(),
            2
        );
        Ok(())
    }
}
