#!/usr/bin/env bash
# =============================================================================
# tests/run_tests.sh — simulation tests for the reference implementations.
# Requires R with data.table, optparse, GenomicRanges.   Usage: bash tests/run_tests.sh
# =============================================================================
set -euo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
export CAD_REPO=${REPO}
T=$(mktemp -d); trap 'rm -rf "${T}"' EXIT
cd "${T}"
pass() { echo "PASS  $1"; }
fail() { echo "FAIL  $1"; exit 1; }

# 1. CTCF circular-permutation enrichment detects planted enrichment
Rscript "${REPO}/tests/sim_ctcf.R"
Rscript "${REPO}/04_hic/06_ctcf/ctcf_cad_enrichment.reference.R" --variants cad_vars.tsv --peaks ctcf.bed \
  --chrom-sizes chrom.sizes --n-perm 200 --out ctcf/enrich.tsv >/dev/null 2>&1
Rscript -e 'x <- data.table::fread("ctcf/enrich.tsv"); stopifnot(x$fold_enrichment > 1.3, x$p_empirical < 0.01)' \
  && pass "CTCF enrichment" || fail "CTCF enrichment"

echo "All tests passed."
