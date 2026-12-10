//! Ordered reactants, products and agents in MDL reaction files (FR-6.2.1.1).
use super::{
    IoWarning, IoWarningCode, MdlVersion, MolExportOptions, MolImportOptions, MolImportResult,
    import_mol, requires_v3000, v2000, v3000,
};
use crate::{ChemError, ChemResult, Reaction, ReactionBuilder};

#[derive(Clone, Debug, Default)]
pub struct RxnImportOptions {
    pub mol: MolImportOptions,
}
#[derive(Clone, Debug, Default)]
pub struct RxnExportOptions {
    pub mol: MolExportOptions,
}

#[derive(Debug)]
pub struct RxnImportResult {
    pub reaction: Reaction,
    pub warnings: Vec<IoWarning>,
    pub detected_version: MdlVersion,
    pub perceived_3d: bool,
}

#[derive(Debug)]
pub struct RxnExportResult {
    pub content: String,
    pub warnings: Vec<IoWarning>,
    pub written_version: MdlVersion,
}

fn malformed(message: impl Into<String>) -> ChemError {
    ChemError::ParseError {
        format: "MDL RXN".into(),
        message: message.into(),
    }
}

fn serialization(message: &str) -> ChemError {
    ChemError::FormatError {
        format: "MDL RXN".into(),
        message: message.into(),
    }
}

fn counts(line: &str, version: MdlVersion) -> ChemResult<[usize; 3]> {
    let mut counts = [0; 3];
    let number = |field: &str| {
        field
            .trim()
            .parse::<usize>()
            .map_err(|_| malformed("invalid participant count"))
    };
    if version == MdlVersion::V3000 {
        let mut fields = line
            .strip_prefix("M  V30 COUNTS ")
            .ok_or_else(|| malformed("missing V3000 reaction counts"))?
            .split_whitespace();
        counts[0] = number(fields.next().unwrap_or(""))?;
        counts[1] = number(fields.next().unwrap_or(""))?;
        if let Some(field) = fields.next() {
            counts[2] = number(field)?;
        }
        if fields.next().is_some() {
            return Err(malformed("extra reaction counts"));
        }
    } else {
        for (index, count) in counts.iter_mut().enumerate() {
            if index == 2 && line.get(6..).unwrap_or("").trim().is_empty() {
                break;
            }
            *count = number(
                line.get(3 * index..3 * index + 3)
                    .ok_or_else(|| malformed("truncated reaction counts"))?,
            )?;
        }
        if line.get(9..).is_some_and(|tail| !tail.trim().is_empty()) {
            return Err(malformed("extra reaction counts"));
        }
    }
    Ok(counts)
}

type Lines<'a> = std::iter::Peekable<std::str::Lines<'a>>;

fn expect_line(lines: &mut Lines<'_>, expected: &str) -> ChemResult<()> {
    if lines.next().map(str::trim_end) == Some(expected) {
        Ok(())
    } else {
        Err(malformed(format!("expected {expected}")))
    }
}

fn participant(
    lines: &mut Lines<'_>,
    version: MdlVersion,
    options: &MolImportOptions,
    is_3d: bool,
) -> ChemResult<MolImportResult> {
    let (start, end) = if version == MdlVersion::V3000 {
        ("M  V30 BEGIN CTAB", "M  V30 END CTAB")
    } else {
        ("$MOL", "M  END")
    };
    expect_line(lines, start)?;
    let mut block = String::new();
    if version == MdlVersion::V3000 {
        block.push_str(start);
        block.push('\n');
    }
    for (i, line) in lines.enumerate() {
        block.push_str(line);
        block.push('\n');
        if line.trim_end() == end && (version == MdlVersion::V3000 || i >= 4) {
            return if version == MdlVersion::V3000 {
                v3000::import_ctab_v3000(&block, options, is_3d)
            } else {
                import_mol(&block, options)
            };
        }
    }
    Err(malformed(format!(
        "unterminated participant, expected {end}"
    )))
}

pub fn import_rxn(input: &str, options: &RxnImportOptions) -> ChemResult<RxnImportResult> {
    import_rxn_with_groups(input, options, |_| {})
}

/// Report each participant's SUP groups in CTAB order (reactants, products, agents).
pub fn import_rxn_with_groups(
    input: &str,
    options: &RxnImportOptions,
    mut groups: impl FnMut(Vec<super::MdlSupSgroup>),
) -> ChemResult<RxnImportResult> {
    let mut lines = input.lines().peekable();
    let version = match lines.next().map(str::trim_end) {
        Some("$RXN V3000") => MdlVersion::V3000,
        Some("$RXN")
            if lines.peek().is_some_and(|line| line.trim_end() == "V3000")
                && lines
                    .clone()
                    .nth(4)
                    .is_some_and(|line| line.starts_with("M  V30 COUNTS ")) =>
        {
            lines.next();
            MdlVersion::V3000
        }
        Some("$RXN") => MdlVersion::V2000,
        _ => return Err(malformed("missing $RXN header")),
    };
    let mut header_line = || {
        lines
            .next()
            .ok_or_else(|| malformed("truncated RXN header"))
    };
    let title = header_line()?;
    let is_3d = header_line()?.trim_end().ends_with("3D");
    let comment = header_line()?;
    let counts = counts(header_line()?, version)?;
    let mut builder = ReactionBuilder::new()
        .with_title(title)
        .with_comment(comment);
    super::validate_scale(options.mol.bond_length_pt)?;
    let mut warnings = Vec::new();
    let mut perceived_3d = false;
    for (role, count) in ["REACTANT", "PRODUCT", "AGENT"].into_iter().zip(counts) {
        if version == MdlVersion::V3000 {
            let start = format!("M  V30 BEGIN {role}");
            if count == 0 && !lines.peek().is_some_and(|line| line.trim_end() == start) {
                continue;
            }
            expect_line(&mut lines, &start)?;
        }
        for _ in 0..count {
            let mol = participant(&mut lines, version, &options.mol, is_3d)?;
            groups(mol.sup_sgroups);
            match role {
                "REACTANT" => builder.add_reactant(mol.molecule),
                "PRODUCT" => builder.add_product(mol.molecule),
                _ => builder.add_agent(mol.molecule),
            }
            warnings.extend(mol.warnings);
            perceived_3d |= mol.perceived_3d;
        }
        if version == MdlVersion::V3000 {
            expect_line(&mut lines, &format!("M  V30 END {role}"))?;
        }
    }
    if version == MdlVersion::V3000 {
        expect_line(&mut lines, "M  END")?;
    }
    if lines.any(|line| !line.trim().is_empty()) {
        return Err(malformed("unexpected data after reaction participants"));
    }
    Ok(RxnImportResult {
        reaction: builder.build(),
        warnings,
        detected_version: version,
        perceived_3d,
    })
}

pub fn export_rxn(record: &Reaction, options: &RxnExportOptions) -> ChemResult<RxnExportResult> {
    export_rxn_with_participants(record, options, None)
}

/// Use one MOL export configuration per CTAB, in reactant, product, agent order.
pub fn export_rxn_with_participants(
    record: &Reaction,
    options: &RxnExportOptions,
    participants: Option<&[MolExportOptions]>,
) -> ChemResult<RxnExportResult> {
    super::validate_scale(options.mol.bond_length_pt)?;
    let roles = [
        ("REACTANT", record.reactants()),
        ("PRODUCT", record.products()),
        ("AGENT", record.agents()),
    ];
    let count: usize = roles.iter().map(|(_, docs)| docs.len()).sum();
    if participants.is_some_and(|opts| opts.len() != count) {
        return Err(serialization("participant options count mismatch"));
    }
    let settings = |i: usize| participants.map_or(&options.mol, |opts| &opts[i]);
    let overflow = roles.iter().any(|(_, docs)| docs.len() > 999);
    let mut warnings = Vec::new();
    let version = match options.mol.version {
        MdlVersion::Auto => {
            if overflow
                || !record.agents().is_empty()
                || roles
                    .iter()
                    .flat_map(|(_, docs)| docs.iter())
                    .enumerate()
                    .any(|(i, doc)| requires_v3000(doc, settings(i)))
            {
                MdlVersion::V3000
            } else {
                MdlVersion::V2000
            }
        }
        MdlVersion::V2000 if overflow => {
            return Err(serialization(
                "participant count exceeds the V2000 limit of 999",
            ));
        }
        version => version,
    };
    if [
        record.title().unwrap_or_default(),
        record.comment().unwrap_or_default(),
        &options.mol.program_name,
    ]
    .iter()
    .any(|s| s.contains(['\n', '\r', '\0']))
    {
        return Err(serialization("invalid newline or NUL in RXN header"));
    }
    let v3 = version == MdlVersion::V3000;
    let marker = if v3 { "$RXN V3000" } else { "$RXN" };
    let mut content = format!(
        "{marker}\n{}\n{}\n{}\n",
        record.title().unwrap_or_default(),
        options.mol.program_name,
        record.comment().unwrap_or_default()
    );
    let [r, p, a] = roles.map(|(_, docs)| docs.len());
    if v3 {
        content.push_str(&format!("M  V30 COUNTS {r} {p}"));
        if a > 0 {
            content.push_str(&format!(" {a}"));
        }
    } else {
        content.push_str(&format!("{r:3}{p:3}"));
        if a > 0 {
            content.push_str(&format!("{a:3}"));
            warnings.push(IoWarning {
                code: IoWarningCode::V2000FallbackForced,
                message: "Wrote agents using the third V2000 reaction count".into(),
            });
        }
    }
    content.push('\n');
    let mut index = 0;
    for (role, docs) in roles {
        if role == "AGENT" && docs.is_empty() {
            continue;
        }
        if v3 {
            content.push_str(&format!("M  V30 BEGIN {role}\n"));
        }
        for doc in docs {
            let opts = settings(index);
            index += 1;
            super::validate_scale(opts.bond_length_pt)?;
            for group in &opts.sup_sgroups {
                group.validate(doc)?;
            }
            let mol = if v3 {
                v3000::export_ctab_v3000(doc, opts)?
            } else {
                content.push_str("$MOL\n");
                v2000::export_mol_v2000(doc, opts)?
            };
            content.push_str(&mol.content);
            warnings.extend(mol.warnings);
        }
        if v3 {
            content.push_str(&format!("M  V30 END {role}\n"));
        }
    }
    if v3 {
        content.push_str("M  END\n");
    }
    Ok(RxnExportResult {
        content,
        written_version: version,
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rejects_inconsistent_counts_and_role_blocks() {
        for input in [
            "$RXN\nt\np\nc\n  1  0\n",
            "$RXN\nt\np\nc\n  0  0\n$MOL\n",
            "$RXN V3000\nt\np\nc\nM  V30 COUNTS 1 0\nM  V30 BEGIN PRODUCT\nM  END\n",
        ] {
            assert!(import_rxn(input, &Default::default()).is_err());
        }
    }

    #[test]
    fn v2000_title_can_equal_version_marker() {
        let reaction = ReactionBuilder::new().with_title("V3000").build();
        let export = export_rxn(&reaction, &Default::default()).unwrap();
        let result = import_rxn(&export.content, &Default::default()).unwrap();
        assert_eq!(result.detected_version, MdlVersion::V2000);
        assert_eq!(result.reaction.title(), Some("V3000"));
    }

    #[test]
    fn forced_v2000_enforces_role_capacity() {
        let molecule = crate::MolBuilder::new().build().unwrap();
        let reaction = Reaction::new(vec![molecule; 1000], vec![], vec![]);
        let options = RxnExportOptions {
            mol: MolExportOptions {
                version: MdlVersion::V2000,
                ..Default::default()
            },
        };
        assert!(matches!(
            export_rxn(&reaction, &options),
            Err(ChemError::FormatError { .. })
        ));
    }

    #[test]
    fn mapped_product_alone_promotes_reaction_and_alternate_header_roundtrips() {
        let mut builder = crate::MolBuilder::new();
        builder.add_atom(crate::Atom::new(6).unwrap().with_atom_map(u32::MAX));
        let reaction = Reaction::new(vec![], vec![], vec![builder.build().unwrap()]);
        let export = export_rxn(&reaction, &Default::default()).unwrap();
        assert_eq!(export.written_version, MdlVersion::V3000);
        let input = export
            .content
            .replace("$RXN V3000", "$RXN\nV3000")
            .replace('\n', "\r\n");
        let result = import_rxn(&input, &Default::default()).unwrap();
        assert_eq!(
            result.reaction.products()[0].atoms()[0].atom_map,
            Some(u32::MAX)
        );
    }
}
