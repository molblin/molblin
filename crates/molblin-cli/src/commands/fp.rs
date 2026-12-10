use clap::{Args, ValueEnum};
use molblin::{BitVector, Molecule, MorganOptions};
use serde_json::{Value, json};
#[derive(Clone, Copy, ValueEnum)]
pub enum Kind {
    Morgan,
    Ecfp4,
    Ecfp6,
    Fcfp4,
    Fcfp6,
    Maccs,
}
#[derive(Clone, Copy, ValueEnum)]
pub enum Encoding {
    Hex,
    Base64,
    Bits,
    Counts,
}
#[derive(Args)]
pub struct FingerprintOptions {
    #[arg(long)]
    pub radius: Option<u32>,
    #[arg(long,default_value="2048",value_parser=positive_bits)]
    pub bits: usize,
    #[arg(long)]
    pub features: bool,
    #[arg(long)]
    pub chirality: bool,
}
fn positive_bits(s: &str) -> Result<usize, String> {
    s.parse::<usize>()
        .ok()
        .filter(|&n| n > 0)
        .ok_or_else(|| "bits must be a positive integer".into())
}
impl FingerprintOptions {
    fn options(&self, kind: Kind) -> MorganOptions {
        MorganOptions {
            radius: self
                .radius
                .unwrap_or(if matches!(kind, Kind::Ecfp6 | Kind::Fcfp6) {
                    3
                } else {
                    2
                }),
            num_bits: self.bits,
            use_features: self.features || matches!(kind, Kind::Fcfp4 | Kind::Fcfp6),
            use_chirality: self.chirality,
            ..Default::default()
        }
    }
    pub fn fingerprint(&self, kind: Kind, m: &Molecule) -> BitVector {
        if matches!(kind, Kind::Maccs) {
            m.maccs_keys()
        } else {
            molblin::morgan_fingerprint(m, &self.options(kind))
        }
    }
    pub fn encode(&self, m: &Molecule, kind: Kind, encoding: Encoding) -> Value {
        let bits = self.fingerprint(kind, m);
        let value = match encoding {
            Encoding::Hex => json!(bits.to_hex()),
            Encoding::Base64 => json!(bits.to_base64()),
            Encoding::Bits => json!(bits.on_bits()),
            Encoding::Counts if matches!(kind, Kind::Maccs) => json!(
                bits.on_bits()
                    .into_iter()
                    .map(|i| (i, 1))
                    .collect::<std::collections::BTreeMap<_, _>>()
            ),
            Encoding::Counts => {
                json!(molblin::morgan_count_fingerprint(m, &self.options(kind)).nonzero_elements())
            }
        };
        json!({"num_bits":bits.num_bits(),"fingerprint":value})
    }
}
