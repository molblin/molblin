# molblin

`molblin` is a pure-Rust cheminformatics library. It reads SMILES and MDL MOL/SDF/RXN, searches structures with SMARTS, assigns CIP stereochemistry, and generates 2D coordinates and SVG depictions. For compound libraries it provides standardization, descriptors, structural alerts, Morgan and MACCS fingerprints, similarity search, and Butina clustering. The default build has zero C or OS dependencies and supports `wasm32-unknown-unknown`.

## Installation

Add the dependency to your Rust project's `Cargo.toml` (Rust 1.100 or later).

```toml
[dependencies]
molblin = "0.1.0"
```

To enable PNG rendering, use this dependency declaration instead.

```toml
[dependencies]
molblin = { version = "0.1.0", features = ["png"] }
```

## Quickstart

```rust
use molblin::{AlertCatalogKind, ChemResult, Molecule, MorganOptions};

fn main() -> ChemResult<()> {
    let aspirin = Molecule::from_smiles("CC(=O)Oc1ccccc1C(=O)O")?;
    let parent = aspirin.standardize()?.molecule;
    let profile = parent.medchem_profile();
    let alerts = parent.screen_alerts(&[AlertCatalogKind::Pains]);
    let fp = parent.morgan_fingerprint(&MorganOptions::default());

    println!("QED {:.3}, {} PAINS hits", profile.qed, alerts.matches.len());
    println!("{} fingerprint bits set", fp.num_on_bits());
    assert!(parent.to_svg()?.contains("<svg"));
    Ok(())
}
```

| Cargo feature | Effect |
| --- | --- |
| `default` | Empty feature set. Includes SVG rendering. |
| `png` | Adds pure-Rust PNG rasterization via resvg and tiny-skia. Use `parent.to_png()?` to get the encoded bytes. |

To check the portable build from the workspace, install the target with `rustup target add wasm32-unknown-unknown`, then run `cargo check -p molblin --target wasm32-unknown-unknown`.

## License and data

molblin is dual-licensed under MIT OR Apache-2.0. Embedded catalogs in `data/` include tables derived from RDKit under BSD-3-Clause. The element and isotope tables draw on CIAAW atomic weights and Atomic Mass Evaluation (AME) masses. [RDKit license](https://github.com/rdkit/rdkit/blob/master/license.txt)
