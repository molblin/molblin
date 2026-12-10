//! Reactions with ordered molecules in each participant role.

use serde::{Deserialize, Serialize};

use crate::molecule::Molecule;

/// Reactants, agents, and products together with optional reaction metadata.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Reaction {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    title: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    comment: Option<String>,
    reactants: Vec<Molecule>,
    agents: Vec<Molecule>,
    products: Vec<Molecule>,
}

impl Reaction {
    /// Build a headless vector scene in typographic points.
    pub fn to_scene(
        &self,
        options: &crate::DepictOptions,
    ) -> crate::ChemResult<crate::VectorScene> {
        crate::render_reaction_scene(self, options)
    }

    /// Depict this reaction using the default publication style.
    pub fn to_svg(&self) -> crate::ChemResult<String> {
        self.to_svg_with(&Default::default())
    }

    /// Depict this reaction as a standalone SVG.
    pub fn to_svg_with(&self, options: &crate::DepictOptions) -> crate::ChemResult<String> {
        crate::render_reaction_svg(self, options)
    }

    #[cfg(feature = "png")]
    pub fn to_png(&self) -> crate::ChemResult<Vec<u8>> {
        self.to_png_with(&Default::default(), &Default::default())
    }

    #[cfg(feature = "png")]
    pub fn to_png_with(
        &self,
        depict: &crate::DepictOptions,
        png: &crate::PngOptions,
    ) -> crate::ChemResult<Vec<u8>> {
        crate::render_reaction_png(self, depict, png)
    }

    /// Read a reaction SMILES record with ordered reactants, agents, and products.
    pub fn from_smiles(input: &str) -> crate::ChemResult<Self> {
        Ok(crate::io::import_reaction_smiles(input, &Default::default())?.reaction)
    }

    /// Write reaction SMILES using canonical isomeric participant SMILES.
    pub fn to_smiles(&self) -> crate::ChemResult<String> {
        Ok(crate::io::export_reaction_smiles(self, &Default::default())?.smiles)
    }

    /// Read a V2000 or V3000 RXN block.
    pub fn from_rxn(input: &str) -> crate::ChemResult<Self> {
        Ok(crate::io::import_rxn(input, &Default::default())?.reaction)
    }

    /// Write an RXN block, automatically selecting its version.
    pub fn to_rxn(&self) -> crate::ChemResult<String> {
        Ok(crate::io::export_rxn(self, &Default::default())?.content)
    }

    pub fn new(reactants: Vec<Molecule>, agents: Vec<Molecule>, products: Vec<Molecule>) -> Self {
        Self {
            reactants,
            agents,
            products,
            ..Self::default()
        }
    }

    pub fn title(&self) -> Option<&str> {
        self.title.as_deref()
    }

    pub fn comment(&self) -> Option<&str> {
        self.comment.as_deref()
    }

    pub fn reactants(&self) -> &[Molecule] {
        &self.reactants
    }

    pub fn agents(&self) -> &[Molecule] {
        &self.agents
    }

    pub fn products(&self) -> &[Molecule] {
        &self.products
    }

    pub fn is_empty(&self) -> bool {
        self.reactants.is_empty() && self.agents.is_empty() && self.products.is_empty()
    }
}

/// Accumulates validated molecules in insertion order.
#[derive(Debug, Default)]
pub struct ReactionBuilder {
    reaction: Reaction,
}

impl ReactionBuilder {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_title(mut self, title: impl Into<String>) -> Self {
        self.reaction.title = Some(title.into());
        self
    }

    pub fn with_comment(mut self, comment: impl Into<String>) -> Self {
        self.reaction.comment = Some(comment.into());
        self
    }

    pub fn add_reactant(&mut self, molecule: Molecule) {
        self.reaction.reactants.push(molecule);
    }

    pub fn add_agent(&mut self, molecule: Molecule) {
        self.reaction.agents.push(molecule);
    }

    pub fn add_product(&mut self, molecule: Molecule) {
        self.reaction.products.push(molecule);
    }

    pub fn build(self) -> Reaction {
        self.reaction
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{ChemResult, MolBuilder};

    fn participant(symbol: &str) -> ChemResult<Molecule> {
        let mut builder = MolBuilder::new();
        builder.add_symbol(symbol)?;
        builder.build()
    }

    #[test]
    fn reaction_preserves_roles_order_and_metadata() -> ChemResult<()> {
        let carbon = participant("C")?;
        let oxygen = participant("O")?;
        let deuterium = participant("D")?;
        let mut builder = ReactionBuilder::new()
            .with_title("sample")
            .with_comment("run 1");
        builder.add_reactant(carbon.clone());
        builder.add_reactant(oxygen.clone());
        builder.add_agent(deuterium.clone());
        builder.add_product(oxygen.clone());
        let reaction = builder.build();

        assert_eq!(reaction.title(), Some("sample"));
        assert_eq!(reaction.comment(), Some("run 1"));
        assert_eq!(reaction.reactants(), &[carbon, oxygen.clone()]);
        assert_eq!(reaction.agents(), &[deuterium]);
        assert_eq!(reaction.products(), &[oxygen]);
        assert!(!reaction.is_empty());
        let json = serde_json::to_string(&reaction).unwrap();
        assert_eq!(serde_json::from_str::<Reaction>(&json).unwrap(), reaction);
        Ok(())
    }

    #[test]
    fn invalid_molecule_is_rejected_in_each_role() {
        for role in ["reactants", "agents", "products"] {
            let mut json = serde_json::to_value(Reaction::default()).unwrap();
            json[role] = serde_json::json!([{
                "atoms": [],
                "bonds": [{"from": 0, "to": 1, "order": "Single"}]
            }]);
            assert!(serde_json::from_value::<Reaction>(json).is_err());
        }
    }

    #[test]
    fn each_participant_role_counts_towards_emptiness() -> ChemResult<()> {
        let molecule = participant("H")?;
        for reaction in [
            Reaction::new(vec![molecule.clone()], vec![], vec![]),
            Reaction::new(vec![], vec![molecule.clone()], vec![]),
            Reaction::new(vec![], vec![], vec![molecule]),
        ] {
            assert!(!reaction.is_empty());
            assert_eq!(reaction.title(), None);
            assert_eq!(reaction.comment(), None);
        }
        assert!(
            ReactionBuilder::new()
                .with_title("empty")
                .build()
                .is_empty()
        );
        Ok(())
    }
}
