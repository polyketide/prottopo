# prottopo

[![ci](https://github.com/polyketide/prottopo/actions/workflows/ci.yml/badge.svg)](https://github.com/polyketide/prottopo/actions/workflows/ci.yml) [![webapp](https://img.shields.io/badge/Web_App-Live_(Zero--Install_·_EN%2F日本語)-2563eb)](https://polyketide.github.io/prottopo/)

Zero-dependency **declarative protein secondary-structure topology diagrams** (with Dijkstra orthogonal
connector routing) and **ESPript/ENDscript-style annotated multiple-sequence-alignment SVGs** in pure
Python stdlib.

Web servers like Pro-origami have gone offline, PDBsum offers no layout control, and coordinate-free
aligned FASTAs routinely lose their secondary-structure track when a crystal structure has disordered
loops or self-cleaving chains. `prottopo` separates **measurement** (reading fixed-width PDB
`HELIX`/`SHEET` records and subsequence-matching resolved `CA` coordinates) from **declarative grid
placement**, rendering live-text editable SVGs locally with zero required third-party dependencies.

## Quick Demo (Input → Command → Output)

| Step | Clickable sample file(s) | Format & contents |
| :--- | :--- | :--- |
| **Input** | [`examples/demo/rossmann_core.pdb`](examples/demo/rossmann_core.pdb) · [`examples/demo/mdh_family.fasta`](examples/demo/mdh_family.fasta) | Fixed-width PDB (`HELIX`/`SHEET` + disordered loop `60–62` + `NAD` cofactor) and aligned homolog FASTA |
| **Runner** | [`examples/demo/run_demo.sh`](examples/demo/run_demo.sh) | Reproducible CLI draft → topology → MSA pipeline |
| **Output** | [`examples/demo/rossmann_spec.json`](examples/demo/rossmann_spec.json) · [`rossmann_demo.svg`](examples/demo/rossmann_demo.svg) · [`mdh_msa_demo.svg`](examples/demo/mdh_msa_demo.svg) | Validated grid layout spec JSON, orthogonal-routed topology SVG, and ESPript-style MSA SVG |

```bash
prottopo draft examples/demo/rossmann_core.pdb --chain A -o examples/demo/rossmann_spec.json
prottopo figure examples/demo/rossmann_spec.json -o examples/demo/rossmann_demo.svg
prottopo msa examples/demo/mdh_family.fasta --pdb examples/demo/rossmann_core.pdb --ref-id EcMdh_ref --ref-chain A --legend -o examples/demo/mdh_msa_demo.svg
```

![prottopo CLI terminal run screenshot](examples/demo/terminal_demo.png)


### Interactive HTML: Choose Mode A (Browser) or Mode B (CLI `--html`)

- **Mode A (Zero-Install Browser App)**: **[▶ Open Live Web App (`https://polyketide.github.io/prottopo/`)](https://polyketide.github.io/prottopo/)** — runs the unmodified Python stdlib package locally in your browser via WebAssembly (`EN / 日本語` toggle, `0` bytes uploaded to any server, one-click offline `.html` export).
- **Mode B (Offline Single-File HTML from CLI)**: generate a zero-CDN standalone interactive file ([`examples/demo/rossmann_report.html`](examples/demo/rossmann_report.html)) for local review or automated pipelines:

```bash
prottopo figure examples/demo/rossmann_spec.json -o examples/demo/rossmann_demo.svg --html examples/demo/rossmann_report.html
```

![prottopo interactive browser web app preview](examples/demo/webapp_preview.png)

## 1. Declarative topology figure (`topology_figure`)

![Rossmann-like alpha/beta fold topology with orthogonal connector routing](examples/rossmann_topology.svg)

*Generated offline by `prottopo.topology_figure()` — solid shaded α-helix cylinders, sense-directed β-sheet arrows, subdomain boxes, active-site callouts, and turn-penalised Dijkstra orthogonal connectors that route around elements.*

## 2. ESPript-style annotated alignment (`msa_ss_figure`)

![ESPript-style enzyme family MSA with secondary-structure track](examples/msa_espript.svg)

*Generated offline by `prottopo.msa_ss_figure()` — helical spring coils (`3.6` res/turn pitch) and β-arrows mapped onto alignment columns by subsequence coverage (`SequenceMatcher`), surviving disordered loop gaps and multi-chain enzymes (`ref_chain="A,B"`).*

## Honesty guardrails (`flag, never fabricate`)

- **Fixed-width PDB `HELIX`/`SHEET` parsing (`parse_ss`)**: slices columns by PDB specification rather than `str.split()`, accumulating relative parallel/antiparallel strand sense (`+1`/`-1`). Bare coordinate models with no `HELIX`/`SHEET` records are explicitly flagged rather than inventing a fold.
- **Strict spec validation (`validate_spec`)**: refuses unplaced elements, colliding `(row, col)` grid cells, or annotations pointing to non-existent elements before drawing anything; reports any connector that cannot be routed clear of obstacles (`unrouted`).
- **Coordinate-grounded ligand tethering (`ligand_contacts`)**: ranks secondary-structure elements by minimum heavy-atom distance to each `HETATM` ligand so inset panels attach to measured binding-site elements.
- **Subsequence coverage gate (`msa_ss_figure`)**: requires ≥80% resolved-chain match to the reference row and leaves disordered residues blank instead of shifting or dropping the entire secondary-structure track.

## Install & verify

```bash
pip install git+https://github.com/polyketide/prottopo
prottopo --selftest
```

Optional extras: `pip install "prottopo[yaml,smiles]"` adds YAML spec loading (`pyyaml`) and RDKit 2D ligand-inset depiction (`rdkit`).

## CLI & Python usage

```bash
# 1. Draft a spec from a crystal PDB, edit row/col placement, and render orthogonal SVG
prottopo draft structure.pdb --chain A -o spec.json
prottopo figure spec.json -o topology.svg

# 2. Render an ESPript-style family alignment with PDB secondary-structure track
prottopo msa family_aligned.fasta --pdb structure.pdb --ref-chain A --legend -o msa.svg
```

```python
from prottopo import draft_spec, msa_ss_figure, topology_figure

draft = draft_spec("structure.pdb", chain="A")
topology_figure(draft["spec"], out_svg="topology.svg")
msa_ss_figure("family_aligned.fasta", "msa.svg", pdb_path="structure.pdb", ref_chain="A")
```

## License

MIT. See [LICENSE](LICENSE).
