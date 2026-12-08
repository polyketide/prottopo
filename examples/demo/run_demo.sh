#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
prottopo draft examples/demo/rossmann_core.pdb --chain A -o examples/demo/rossmann_spec.json
prottopo figure examples/demo/rossmann_spec.json -o examples/demo/rossmann_demo.svg
prottopo msa examples/demo/mdh_family.fasta --pdb examples/demo/rossmann_core.pdb \
  --ref-id EcMdh_ref --ref-chain A --legend -o examples/demo/mdh_msa_demo.svg
