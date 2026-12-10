//! Embedded RDKit FilterCatalog definitions and compiled custom catalogs.
use std::sync::OnceLock;

use serde::{Deserialize, Serialize};

use crate::{ChemResult, SmartsPattern};

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum AlertCatalogKind {
    PainsA,
    PainsB,
    PainsC,
    Pains,
    Brenk,
    Nih,
    All,
}

impl AlertCatalogKind {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::PainsA => "PAINS_A",
            Self::PainsB => "PAINS_B",
            Self::PainsC => "PAINS_C",
            Self::Pains => "PAINS",
            Self::Brenk => "BRENK",
            Self::Nih => "NIH",
            Self::All => "ALL",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct AlertRule {
    pub catalog: String,
    pub name: String,
    pub description: String,
    pub reference: Option<String>,
    pub smarts: String,
}

#[derive(Debug, Clone)]
pub struct AlertCatalog {
    name: String,
    rules: Vec<AlertRule>,
    patterns: Vec<SmartsPattern>,
}

impl AlertCatalog {
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            rules: Vec::new(),
            patterns: Vec::new(),
        }
    }

    pub fn add_rule(&mut self, rule: AlertRule) -> ChemResult<&mut Self> {
        self.patterns.push(SmartsPattern::parse(&rule.smarts)?);
        self.rules.push(rule);
        Ok(self)
    }

    pub fn with_rule(mut self, rule: AlertRule) -> ChemResult<Self> {
        self.add_rule(rule)?;
        Ok(self)
    }

    pub fn from_rules(
        name: impl Into<String>,
        rules: impl IntoIterator<Item = AlertRule>,
    ) -> ChemResult<Self> {
        let mut catalog = Self::new(name);
        for rule in rules {
            catalog.add_rule(rule)?;
        }
        Ok(catalog)
    }

    pub fn name(&self) -> &str {
        &self.name
    }
    pub fn rules(&self) -> &[AlertRule] {
        &self.rules
    }
    pub fn len(&self) -> usize {
        self.rules.len()
    }
    pub fn is_empty(&self) -> bool {
        self.rules.is_empty()
    }

    pub(super) fn compiled(&self) -> impl Iterator<Item = (&AlertRule, &SmartsPattern)> {
        self.rules.iter().zip(&self.patterns)
    }
}

pub(super) struct Leaf {
    pub(super) kind: AlertCatalogKind,
    data: &'static str,
    compiled: OnceLock<AlertCatalog>,
}

impl Leaf {
    const fn new(kind: AlertCatalogKind, data: &'static str) -> Self {
        Self {
            kind,
            data,
            compiled: OnceLock::new(),
        }
    }

    pub(super) fn catalog(&self) -> &AlertCatalog {
        self.compiled.get_or_init(|| {
            let rules: Vec<AlertRule> =
                serde_json::from_str(self.data).expect("embedded alert catalog JSON");
            AlertCatalog::from_rules(self.kind.as_str(), rules)
                .expect("embedded alert catalog SMARTS")
        })
    }
}

use AlertCatalogKind::*;
static LEAVES: [Leaf; 5] = [
    Leaf::new(PainsA, include_str!("../../data/alerts/pains_a.json")),
    Leaf::new(PainsB, include_str!("../../data/alerts/pains_b.json")),
    Leaf::new(PainsC, include_str!("../../data/alerts/pains_c.json")),
    Leaf::new(Brenk, include_str!("../../data/alerts/brenk.json")),
    Leaf::new(Nih, include_str!("../../data/alerts/nih.json")),
];

pub(super) fn selected(kinds: &[AlertCatalogKind]) -> impl Iterator<Item = &'static Leaf> {
    LEAVES.iter().filter(move |leaf| {
        kinds.contains(&All)
            || kinds.contains(&leaf.kind)
            || (matches!(leaf.kind, PainsA | PainsB | PainsC) && kinds.contains(&Pains))
    })
}

pub fn builtin_alert_rules(kind: AlertCatalogKind) -> Vec<&'static AlertRule> {
    selected(&[kind])
        .flat_map(|leaf| leaf.catalog().rules())
        .collect()
}
