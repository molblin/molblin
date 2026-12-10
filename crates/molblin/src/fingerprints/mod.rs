//! Circular fingerprints and MACCS structural keys (M3-05).
mod isotopes;
mod maccs;
mod morgan;
mod types;
pub use maccs::maccs_keys;
pub use morgan::{
    MorganOptions, morgan_count_fingerprint, morgan_count_fingerprint_with_info,
    morgan_fingerprint, morgan_fingerprint_with_info,
};
pub use types::{BitVector, CountVector, MorganBitInfo};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{ChemResult, Molecule};
    #[test]
    fn molecule_api_preserves_counts_and_environment_origins() -> ChemResult<()> {
        let mol = Molecule::from_smiles("CCO")?;
        for options in [
            MorganOptions::ecfp4(),
            MorganOptions::fcfp6(),
            MorganOptions {
                num_bits: 1,
                ..MorganOptions::ecfp6()
            },
            MorganOptions {
                num_bits: 0,
                ..MorganOptions::fcfp4()
            },
        ] {
            let (bits, info) = morgan_fingerprint_with_info(&mol, &options);
            let (counts, sparse_info) = morgan_count_fingerprint_with_info(&mol, &options);
            assert_eq!(bits, mol.morgan_fingerprint(&options));
            assert_eq!(counts, mol.morgan_count_fingerprint(&options));
            assert_eq!(counts.to_bit_vector(options.num_bits), bits);
            assert_eq!(counts.total_count(), 6);
            for (id, origins) in sparse_info {
                assert_eq!(counts.get(id) as usize, origins.len());
                if options.num_bits != 0 {
                    let folded = &info[&(id % options.num_bits as u64)];
                    assert!(origins.iter().all(|p| folded.binary_search(p).is_ok()));
                }
            }
        }
        assert_eq!(
            mol.maccs_keys().on_bits(),
            [82, 109, 114, 139, 153, 155, 157, 160, 164]
        );
        Ok(())
    }
}
