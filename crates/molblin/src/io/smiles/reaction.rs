//! Single-record Reaction SMILES and SMIRKS (FR-6.2.2.1).
use super::{SmilesExportOptions, SmilesImportOptions, export_smiles, import_smiles};
use crate::io::{
    IoWarning, IoWarningCode, SmartsExportOptions, SmartsImportOptions, export_smarts,
    import_smarts,
};
use crate::{ChemError, ChemResult, Molecule, Reaction, ReactionBuilder};

#[derive(Clone, Debug, Default)]
pub struct ReactionSmilesImportOptions {
    pub smiles: SmilesImportOptions,
    /// Interpret each participant as a SMARTS query.
    pub allow_smarts: bool,
}

#[derive(Debug)]
pub struct ReactionSmilesImportResult {
    pub reaction: Reaction,
    pub warnings: Vec<IoWarning>,
}

#[derive(Clone, Debug, Default)]
pub struct ReactionSmilesExportOptions {
    pub smiles: SmilesExportOptions,
}

#[derive(Debug)]
pub struct ReactionSmilesExportResult {
    pub smiles: String,
    pub warnings: Vec<IoWarning>,
}

fn invalid(message: &str) -> ChemError {
    ChemError::ParseError {
        format: "Reaction SMILES".into(),
        message: message.into(),
    }
}

fn participants(section: &str) -> ChemResult<Vec<&str>> {
    let mut result = Vec::new();
    if section.is_empty() {
        return Ok(result);
    }
    let mut brackets = 0usize;
    let mut parens = 0usize;
    let mut start = 0;
    let mut group_end = None;
    for (i, byte) in section.bytes().chain(std::iter::once(b'.')).enumerate() {
        match byte {
            b'[' => brackets += 1,
            b']' => {
                brackets = brackets
                    .checked_sub(1)
                    .ok_or_else(|| invalid("unmatched closing bracket"))?
            }
            _ if brackets != 0 => (),
            b'(' => parens += 1,
            b')' => {
                parens = parens
                    .checked_sub(1)
                    .ok_or_else(|| invalid("unmatched closing parenthesis"))?;
                if parens == 0 && group_end.is_none() {
                    group_end = Some(i);
                }
            }
            b'.' if parens == 0 => {
                let mut token = &section[start..i];
                if token.starts_with('(') && group_end == i.checked_sub(1) {
                    token = &token[1..token.len() - 1];
                }
                if token.is_empty() {
                    return Err(invalid("empty participant"));
                }
                result.push(token);
                start = i + 1;
                group_end = None;
            }
            _ => (),
        }
    }
    if brackets != 0 || parens != 0 {
        return Err(invalid("unclosed bracket or parenthesis in participant"));
    }
    Ok(result)
}

fn read_record(
    input: &str,
    mut parse: impl FnMut(&str) -> ChemResult<(Molecule, Vec<IoWarning>)>,
) -> ChemResult<ReactionSmilesImportResult> {
    let line = input.trim();
    if line.contains(['\r', '\n']) {
        return Err(invalid("expected a single reaction record"));
    }
    let (token, metadata) = line.split_once(char::is_whitespace).unwrap_or((line, ""));
    let mut warnings = Vec::new();
    let mut title = metadata.trim_start();
    if let Some(cx) = title.strip_prefix('|') {
        let (_, rest) = cx
            .split_once('|')
            .ok_or_else(|| invalid("unclosed CXSMILES block"))?;
        title = rest.trim_start();
        warnings.push(IoWarning {
            code: IoWarningCode::FeatureOmitted,
            message: "CXSMILES extension block omitted".into(),
        });
    }
    let mut roles = token.split('>');
    let (Some(lhs), Some(agents), Some(rhs), None) =
        (roles.next(), roles.next(), roles.next(), roles.next())
    else {
        return Err(invalid("expected exactly two > separators"));
    };
    if lhs.is_empty() && agents.is_empty() && rhs.is_empty() {
        return Err(invalid("empty reaction"));
    }
    let mut read = |section| -> ChemResult<Vec<Molecule>> {
        participants(section)?
            .into_iter()
            .map(|token| {
                let (molecule, notes) = parse(token)?;
                warnings.extend(notes);
                Ok(molecule)
            })
            .collect()
    };
    let mut builder = ReactionBuilder::new();
    if !title.is_empty() {
        builder = builder.with_title(title);
    }
    for mol in read(lhs)? {
        builder.add_reactant(mol);
    }
    for mol in read(agents)? {
        builder.add_agent(mol);
    }
    for mol in read(rhs)? {
        builder.add_product(mol);
    }
    Ok(ReactionSmilesImportResult {
        reaction: builder.build(),
        warnings,
    })
}

/// Read one reaction, preserving participant groups and the optional record title.
pub fn import_reaction_smiles(
    input: &str,
    options: &ReactionSmilesImportOptions,
) -> ChemResult<ReactionSmilesImportResult> {
    if options.allow_smarts {
        return import_smirks(
            input,
            &SmartsImportOptions {
                metrics: options.smiles.metrics,
                generate_2d: options.smiles.generate_2d,
            },
        );
    }
    read_record(input, |token| {
        let result = import_smiles(token, &options.smiles)?;
        Ok((result.molecule, result.warnings))
    })
}

/// Read reaction templates using SMARTS query semantics in each role.
pub fn import_smirks(
    input: &str,
    options: &SmartsImportOptions,
) -> ChemResult<ReactionSmilesImportResult> {
    read_record(input, |token| {
        let result = import_smarts(token, options)?;
        Ok((result.molecule, result.warnings))
    })
}

fn write_record(
    record: &Reaction,
    canonical: bool,
    write: impl Fn(&Molecule) -> ChemResult<(String, Vec<IoWarning>)>,
) -> ChemResult<ReactionSmilesExportResult> {
    if record.reactants().is_empty() && record.agents().is_empty() && record.products().is_empty() {
        return Err(ChemError::FormatError {
            format: "Reaction SMILES".into(),
            message: "empty reaction".into(),
        });
    }
    let mut roles = Vec::with_capacity(3);
    let mut warnings = Vec::new();
    for docs in [record.reactants(), record.agents(), record.products()] {
        let mut participants = Vec::with_capacity(docs.len());
        for molecule in docs {
            if molecule.atoms().is_empty() {
                return Err(ChemError::FormatError {
                    format: "Reaction SMILES".into(),
                    message: "participant has no atoms".into(),
                });
            }
            let (token, notes) = write(molecule)?;
            warnings.extend(notes);
            // Keep disconnected fragments belonging to one participant together.
            participants.push(if token.contains('.') {
                format!("({token})")
            } else {
                token
            });
        }
        if canonical {
            participants.sort();
        }
        roles.push(participants.join("."));
    }
    Ok(ReactionSmilesExportResult {
        smiles: roles.join(">"),
        warnings,
    })
}

/// Write the reaction token, optionally sorting each role by participant spelling.
pub fn export_reaction_smiles(
    record: &Reaction,
    options: &ReactionSmilesExportOptions,
) -> ChemResult<ReactionSmilesExportResult> {
    write_record(record, options.smiles.canonical, |molecule| {
        let result = export_smiles(molecule, &options.smiles)?;
        Ok((result.smiles, result.warnings))
    })
}

/// Write the query transform in the authored participant order.
pub fn export_smirks(
    record: &Reaction,
    options: &SmartsExportOptions,
) -> ChemResult<ReactionSmilesExportResult> {
    write_record(record, false, |molecule| {
        let result = export_smarts(molecule, options)?;
        Ok((result.smarts, result.warnings))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grouped_participant_survives_export_and_reimport() {
        let imported = import_reaction_smiles(
            " (CC(=O)O.[Na+]).O>>C |foo| salt test ",
            &Default::default(),
        )
        .unwrap();
        assert_eq!(imported.reaction.title(), Some("salt test"));
        assert_eq!(imported.reaction.reactants().len(), 2);
        assert_eq!(imported.warnings[0].code, IoWarningCode::FeatureOmitted);
        let exported = export_reaction_smiles(&imported.reaction, &Default::default()).unwrap();
        let again = import_reaction_smiles(&exported.smiles, &Default::default()).unwrap();
        assert_eq!(again.reaction.reactants().len(), 2);
        assert_eq!(again.reaction.reactants()[0].atoms().len(), 5);
    }

    #[test]
    fn participants_use_layout_metrics_in_all_roles() {
        for allow_smarts in [true, false] {
            let mut options = ReactionSmilesImportOptions {
                allow_smarts,
                ..Default::default()
            };
            options.smiles.metrics.bond_length_pt = 27.0;
            let record = import_reaction_smiles("CC>CO>CN", &options)
                .unwrap()
                .reaction;
            for docs in [record.reactants(), record.agents(), record.products()] {
                let molecule = &docs[0];
                let bond = molecule.bonds().iter().next().unwrap();
                let length = molecule.atoms()[bond.from]
                    .position
                    .unwrap()
                    .distance_to(molecule.atoms()[bond.to].position.unwrap());
                assert!((length - 27.).abs() < 1e-6);
            }
        }
    }

    #[test]
    fn reject_malformed_records() {
        for input in [
            "",
            ">>",
            "C>C",
            "C>>>O",
            "C>>O\nN>>C",
            "C>>O |x",
            ".C>>N",
            "C.>>N",
            "C..O>>N",
            "(C.O>>N",
            "C)>>O",
            "[C>N]>O",
            "()>>C",
        ] {
            assert!(
                matches!(
                    import_reaction_smiles(input, &Default::default()),
                    Err(ChemError::ParseError { .. })
                ),
                "{input}"
            );
        }
        assert!(matches!(
            export_reaction_smiles(&Default::default(), &Default::default()),
            Err(ChemError::FormatError { .. })
        ));
    }
}
