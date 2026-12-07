#!/bin/bash
# Run the end-to-end test test/test_process_image.py with pytest, using the
# bdsf package in <package dir> (e.g. an overlay package built by
# setup_overlays.sh), and keep its outputs.
#
# Usage: run_test_process_image.sh <package dir> <output dir> [pytest options]
#
# The output dir is created if needed. Afterwards it holds the pytest output
# (run.log) and the PyBDSF outputs of the test (test_process_image_pybdsf and
# test_process_image.fits.pybdsf.log); outputs of an earlier run are removed
# first, other files in the output dir are left alone. Extra options are
# passed to pytest, e.g. --rtol 0.03. The exit status is that of pytest.
set -e
PKG=${1:?usage: $0 <package dir> <output dir> [pytest options]}
OUT=${2:?usage: $0 <package dir> <output dir> [pytest options]}
shift 2
REPO=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)
PYTEST=$REPO/venv/bin/pytest
PKG=$(cd "$PKG" && pwd)
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)

# Remove only the outputs of an earlier run
rm -rf "$OUT/run.log" "$OUT/test_process_image_pybdsf" "$OUT/test_process_image.fits.pybdsf.log"

# No cache, so that nothing is written in the repository
PYTHONPATH="$PKG" "$PYTEST" -p no:cacheprovider --outdir="$OUT" "$@" \
    "$REPO/test/test_process_image.py" > "$OUT/run.log" 2>&1
