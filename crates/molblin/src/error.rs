//! Typed failures for chemical data, graph construction, and format conversion.

#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum ChemError {
    #[error("invalid element symbol '{symbol}'")]
    InvalidElement { symbol: String },
    #[error("invalid atomic number {atomic_number}")]
    InvalidAtomicNumber { atomic_number: u8 },
    #[error("invalid isotope with atomic number {atomic_number} and mass number {mass_number}")]
    InvalidIsotope { atomic_number: u8, mass_number: u16 },
    #[error("invalid formal charge {charge}")]
    InvalidCharge { charge: i8 },
    #[error("atom index {index} is out of bounds for {atom_count} atoms")]
    InvalidAtomIndex { index: usize, atom_count: usize },
    #[error("bond index {index} is out of bounds for {bond_count} bonds")]
    InvalidBondIndex { index: usize, bond_count: usize },
    #[error("self-loop bond at atom {atom}")]
    SelfLoopBond { atom: usize },
    #[error("duplicate covalent bond between atoms {from} and {to}")]
    DuplicateCovalentBond { from: usize, to: usize },
    #[error("validation failed: {message}")]
    ValidationFailed { message: String },
    #[error("error in embedded dataset '{dataset}': {message}")]
    EmbeddedDataError { dataset: String, message: String },
    #[error("failed to parse {format}: {message}")]
    ParseError { format: String, message: String },
    #[error("failed to format {format}: {message}")]
    FormatError { format: String, message: String },
}

/// The result of a fallible chemistry operation.
pub type ChemResult<T> = Result<T, ChemError>;

#[cfg(test)]
mod tests {
    use super::ChemError::*;

    #[test]
    fn errors_display_the_offending_values() {
        let cases = [
            (
                InvalidElement {
                    symbol: "Xx".into(),
                },
                "invalid element symbol 'Xx'",
            ),
            (
                InvalidAtomicNumber { atomic_number: 119 },
                "invalid atomic number 119",
            ),
            (
                InvalidIsotope {
                    atomic_number: 8,
                    mass_number: 7,
                },
                "invalid isotope with atomic number 8 and mass number 7",
            ),
            (InvalidCharge { charge: -16 }, "invalid formal charge -16"),
            (
                InvalidAtomIndex {
                    index: 9,
                    atom_count: 4,
                },
                "atom index 9 is out of bounds for 4 atoms",
            ),
            (
                InvalidBondIndex {
                    index: 4,
                    bond_count: 2,
                },
                "bond index 4 is out of bounds for 2 bonds",
            ),
            (SelfLoopBond { atom: 5 }, "self-loop bond at atom 5"),
            (
                DuplicateCovalentBond { from: 0, to: 2 },
                "duplicate covalent bond between atoms 0 and 2",
            ),
            (
                ValidationFailed {
                    message: "missing endpoint".into(),
                },
                "validation failed: missing endpoint",
            ),
            (
                EmbeddedDataError {
                    dataset: "elements".into(),
                    message: "missing symbol".into(),
                },
                "error in embedded dataset 'elements': missing symbol",
            ),
            (
                ParseError {
                    format: "SMILES".into(),
                    message: "unclosed ring".into(),
                },
                "failed to parse SMILES: unclosed ring",
            ),
            (
                FormatError {
                    format: "MOL".into(),
                    message: "too many atoms".into(),
                },
                "failed to format MOL: too many atoms",
            ),
        ];
        for (error, expected) in cases {
            assert_eq!(error.to_string(), expected);
        }
    }
}
