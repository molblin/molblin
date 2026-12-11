# molblin CLI and MCP server

Install the `molblin` binary from crates.io (or from a local workspace checkout with `cargo install --path crates/molblin-cli`):

```sh
cargo install molblin-cli
printf '%s\n' 'CCO' | molblin info
```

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

## Model Context Protocol

A client can launch `molblin mcp` over stdio. For Streamable HTTP, start the server separately and connect to `http://127.0.0.1:8787/mcp`.

```sh
molblin mcp --transport http --bind 127.0.0.1:8787
```

| Task | MCP tools |
| --- | --- |
| Inspect and validate | `molblin_parse_and_info`, `molblin_validate` |
| Prepare and profile | `molblin_standardize`, `molblin_properties` |
| Search and screen | `molblin_substructure_match`, `molblin_screen_alerts` |
| Compare compounds | `molblin_similarity_search`, `molblin_cluster_butina` |
| Export structures | `molblin_convert`, `molblin_depict` |

### Client setup

**Claude Desktop** uses `claude_desktop_config.json`. **Cursor** uses `.cursor/mcp.json` in the project root. Paste this stdio configuration into either file, merging the `molblin` entry if you already have servers. If the client cannot find Cargo-installed binaries, replace `molblin` in `command` with the absolute path from `command -v molblin`. Restart Claude Desktop after saving. [Claude Desktop setup](https://py.sdk.modelcontextprotocol.io/get-started/real-host/) · [Cursor setup](https://cursor.com/guides/coding-agent-mcp)

```json
{
  "mcpServers": {
    "molblin": { "command": "molblin", "args": ["mcp"] }
  }
}
```

**Antigravity IDE** can connect to the HTTP server started above. Under MCP Servers, select Manage MCP Servers → View raw config and add this entry to `mcp_config.json`. [Antigravity MCP setup](https://antigravity.google/docs/mcp/)

```json
{
  "mcpServers": {
    "molblin": { "serverUrl": "http://127.0.0.1:8787/mcp" }
  }
}
```

## License

MIT OR Apache-2.0.
