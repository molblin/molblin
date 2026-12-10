//! Exercise the public stateless entry points across format boundaries (FR-6.2).

use molblin::{ChemResult, MdlVersion, MolExportOptions, Molecule, Reaction};

#[test]
fn mapped_isotope_crosses_smiles_molblock_and_layout() -> ChemResult<()> {
    let molecule = Molecule::from_smiles("[13C:4294967295]")?;
    let laid_out = molecule
        .generate_2d_coords()?
        .clean_up_2d(&Default::default())?;
    assert!(laid_out.has_2d_coords());
    let block = laid_out.to_molblock()?;
    assert!(block.contains("V3000"));
    let recovered = Molecule::from_molblock(&block)?;
    assert_eq!(recovered.atoms()[0].atom_map, Some(u32::MAX));
    assert_eq!(recovered.atoms()[0].isotope, Some(13));
    assert_eq!(
        molecule.to_canonical_smiles()?,
        recovered.to_smiles(&Default::default())?
    );
    Ok(())
}

#[test]
fn public_query_and_reaction_methods_round_trip() -> ChemResult<()> {
    let query = Molecule::from_smarts("[#6,#7]~O")?;
    let restored = Molecule::from_smarts(&query.to_smarts()?)?;
    assert_eq!(query.atoms()[0].kind, restored.atoms()[0].kind);
    assert_eq!(query.bonds()[0].query, restored.bonds()[0].query);

    let reaction = Reaction::from_smiles("C.O>N>CO")?;
    let restored = Reaction::from_rxn(&reaction.to_rxn()?)?;
    assert_eq!(restored.reactants().len(), 2);
    assert_eq!(restored.agents().len(), 1);
    assert_eq!(restored.products().len(), 1);
    assert_eq!(restored.to_smiles()?, reaction.to_smiles()?);
    assert!(
        restored.products()[0]
            .to_molblock_with(&MolExportOptions {
                version: MdlVersion::V3000,
                ..Default::default()
            })?
            .contains("V3000")
    );
    Ok(())
}
