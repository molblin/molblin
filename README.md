# molblin

**Pure-Rust cheminformatics library and streaming CLI.**

[![CI](https://github.com/molblin/molblin/actions/workflows/ci.yml/badge.svg)](https://github.com/molblin/molblin/actions/workflows/ci.yml)
[![Crates.io](https://img.shields.io/crates/v/molblin.svg)](https://crates.io/crates/molblin)
[![docs.rs](https://img.shields.io/docsrs/molblin)](https://docs.rs/molblin)
[![License: MIT OR Apache-2.0](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue.svg)](#license)
[![Rust 1.100+](https://img.shields.io/badge/rust-1.100%2B-orange.svg)](https://www.rust-lang.org/)
[![WASM Ready](https://img.shields.io/badge/target-wasm32--unknown--unknown-purple.svg)](#development)

`molblin` is a stateless, 100% pure-Rust cheminformatics engine with zero C/C++ dependencies. Embed the core library in native Rust or WebAssembly (`wasm32-unknown-unknown`) or pipe compound libraries through the single-binary `molblin` CLI.

---

## Highlights

- **Zero C/C++ FFI:** Pure Rust from graph perception to 2D layout and depiction — fast builds, static binaries, and trivial cross-compilation.
- **WASM-Portable Core:** With `default-features = false`, `molblin` has zero filesystem or OS dependencies and compiles cleanly to `wasm32-unknown-unknown` (for JS/TS and browser targets).
- **Unix-Native Streaming CLI:** Read SMILES, SDF, MOL, or JSONL from `stdin` or files; emit JSONL, CSV, SMILES, SDF, SVG, or PNG.

## Capabilities

| Domain | Included Features |
| --- | --- |
| **Interchange** | SMILES, Reaction SMILES, SMARTS, MDL V2000 & V3000 MOL/SDF/RXN |
| **Perception & Stereo** | Ring perception (SSSR/MCB), valence, aromaticity, kekulization, canonicalization, IUPAC 2013 CIP stereochemistry (`R`/`S`, `E`/`Z`, axial/atropisomerism) |
| **Search & Standardization** | SMARTS compiler & VF2 substructure matcher; salt stripping, neutralization, normalization, metal disconnection, tautomer canonicalization |
| **MedChem & Alerts** | Formula/mass, constitutional & topological descriptors, Wildman-Crippen $\log P$/MR, Ertl TPSA, Lipinski/Veber/Egan/Ghose/Muegge/QED, PAINS (A/B/C), Brenk & NIH alert catalogs |
| **Fingerprints & Clustering** | Morgan (ECFP/FCFP bit & count vectors), MACCS 166 keys, Tanimoto/Dice/Tversky similarity search, Butina clustering |
| **2D Layout & Depiction** | 2D coordinate generation & clean-up, publication style presets (ACS, RSC, Wiley, Nature), grids, substructure highlights, SVG 1.1 & pure-Rust PNG (`png` feature) |

## Workspace Crates

| Crate | Description |
| --- | --- |
| [`molblin`](crates/molblin) | Pure-Rust, WASM-portable cheminformatics library |
| [`molblin-cli`](crates/molblin-cli) | Streaming `molblin` CLI binary |

---

## Quickstart

### 1. Rust Library

Add `molblin` to your `Cargo.toml` (pure-Rust PNG rendering is enabled by default; set `default-features = false` for `wasm32` / JS-TS targets):

```toml
[dependencies]
molblin = "0.2.0"
```

```rust
use molblin::{AlertCatalogKind, ChemResult, Molecule, MorganOptions};

fn main() -> ChemResult<()> {
    let aspirin = Molecule::from_smiles("CC(=O)Oc1ccccc1C(=O)O")?;
    let parent = aspirin.standardize()?.molecule;
    let profile = parent.medchem_profile();
    let alerts = parent.screen_alerts(&[AlertCatalogKind::Pains]);
    let fp = parent.morgan_fingerprint(&MorganOptions::default());

    println!("QED {:.3} | PAINS hits: {} | FP bits: {}",
        profile.qed, alerts.matches.len(), fp.num_on_bits());

    let svg = parent.to_svg()?;
    assert!(svg.contains("<svg"));
    Ok(())
}
```

### 2. Streaming CLI

Install the `molblin` binary from crates.io (or from a local checkout with `cargo install --path crates/molblin-cli`):

```sh
cargo install molblin-cli
```

Filter compounds containing a carboxylic acid, standardize to fragment parent, and compute descriptors as CSV:

```sh
printf '%s\n' 'CCO' 'CC(=O)[O-].[Na+]' 'CC(=O)Oc1ccccc1C(=O)O' |
  molblin standardize --preset fragment-parent --format smi |
  molblin match 'C(=O)[OH]' --format smi |
  molblin props --format csv
```

Render a publication-styled structure grid to PNG:

```sh
printf '%s\n' 'CCO' 'c1ccccc1' 'CC(=O)Oc1ccccc1C(=O)O' |
  molblin depict --grid --output grid.png
```

See [`crates/molblin-cli/README.md`](crates/molblin-cli/README.md) for the full command reference (`info`, `validate`, `convert`, `standardize`, `props`, `match`, `alerts`, `fp`, `sim`, `cluster`, `depict`).

---

## Development

Requires Rust `1.100` or later (`edition = 2024`).

```sh
# Format & lint
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
cargo clippy -p molblin --no-default-features --all-targets -- -D warnings

# Run test suites
cargo test --workspace
cargo test -p molblin --no-default-features

# Verify WASM portability (excluding png)
rustup target add wasm32-unknown-unknown
cargo check -p molblin --target wasm32-unknown-unknown --no-default-features
```

## License

`molblin` is dual-licensed under either of:

- [MIT License](LICENSE-MIT)
- [Apache License, Version 2.0](LICENSE-APACHE)

at your option.

Embedded chemical catalogs in `crates/molblin/data/` include reference tables derived from [RDKit](https://github.com/rdkit/rdkit/blob/master/license.txt) under the BSD-3-Clause license. Element and isotope tables draw on CIAAW atomic weights and Atomic Mass Evaluation (AME) masses.
