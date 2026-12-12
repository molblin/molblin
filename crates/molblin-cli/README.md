# molblin CLI

## Quickstart

Install from crates.io with `cargo install molblin-cli` or from the repository root with `cargo install --path crates/molblin-cli`.

## Upgrading from 0.1.0

Version 0.2.0 removes the `molblin mcp` subcommand. If your MCP client launches that command, keep the 0.1.0 binary in place until you have configured a separate server.

## Working with records

Omit input paths to read stdin. Most analysis commands emit one JSON object per line by default. Use `--format csv` for a table or `--output PATH` to write a file.

| Command | Example arguments | Result |
| --- | --- | --- |
| `info` | | Formula, mass, ring and stereocenter information |
| `validate` | `--profile strict` | Validation diagnostics per record |
| `convert` | `--to sdf` | SDF records |
| `standardize` | `--preset fragment-parent --audit` | Parent structure and a record of the transformations |
| `props` | `--format csv` | Medicinal chemistry descriptors and drug-likeness measures |
| `match` | `'C(=O)O' --count` | SMARTS match counts |
| `alerts` | `--catalog pains,brenk --only-flagged` | Structures with matching catalog alerts |
| `fp` | `--kind ecfp4 --encoding hex` | Hex-encoded fingerprints |
| `sim` | `--query CCO --top-k 5` | Top fingerprint similarity hits |
| `cluster` | `--cutoff 0.35` | Butina clusters at the given distance cutoff |
| `depict` | `--grid --output grid.png` | A PNG grid of the input structures |

Select molecules with a carboxylic acid group and calculate their properties.

```sh
printf '%s\n' 'CCO' 'CC(=O)O' 'CC(=O)Oc1ccccc1C(=O)O' |
  molblin match 'C(=O)[OH]' --format smi |
  molblin props --format csv
```

Standardize a salt, then render the fragment parent as SVG.

```sh
printf '%s\n' 'CC(=O)[O-].[Na+]' |
  molblin standardize --preset fragment-parent --format smi |
  molblin depict --output parent.svg
```

## License

MIT OR Apache-2.0.
