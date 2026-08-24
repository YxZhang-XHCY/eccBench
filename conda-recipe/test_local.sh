#!/usr/bin/env bash
# Local conda-build helper for the eccbench recipe.
#
# Run from the recipe directory (the one containing meta.yaml). The recipe uses
# `source: path: ../`, so the repository root must be the parent of this dir:
#
#   eccBench/                  <- repo root (setup.py / pyproject.toml here)
#   └── conda-recipe/          <- this recipe dir (meta.yaml, test_local.sh)
#
# Adjust the layout / move the recipe if your tree differs.
set -euo pipefail

RECIPE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$RECIPE_DIR"

# bioconda + conda-forge are needed for minimap2 / samtools / art and the
# python runtime deps.
conda build . \
  -c conda-forge \
  -c bioconda \
  --no-anaconda-upload \
  "$@"

echo
echo "Build finished. Install the built package into a fresh env with e.g.:"
echo "  conda create -n eccbench-test -c conda-forge -c bioconda \\"
echo "    --use-local eccbench"
