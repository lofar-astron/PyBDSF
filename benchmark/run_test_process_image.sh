#!/bin/bash
# Run the end-to-end test test/test_process_image.py with pytest, using the
# bdsf package in <package dir> (e.g. an overlay package built by
# rmsimage-optimization/setup_overlays.sh), and keep its outputs.
#
# Usage: run_test_process_image.sh <package dir> <output dir> [pytest options]
#
# The output dir is recreated. Afterwards it holds the pytest output (run.log)
# and the PyBDSF outputs of the test (tbdsf_process_image.in_fits_pybdsf and
# tbdsf_process_image.in_fits.pybdsf.log). Extra options are passed to pytest,
# e.g. --rtol 0.03. The exit status is that of pytest.
set -e
PKG=${1:?usage: $0 <package dir> <output dir> [pytest options]}
OUT=${2:?usage: $0 <package dir> <output dir> [pytest options]}
shift 2
REPO=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)
PY=$REPO/venv/bin/python
# The subshell below changes directory, so the paths must be absolute
PKG=$(cd "$PKG" && pwd)
rm -rf "$OUT"
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)

# `python -m pytest` puts the current directory first on sys.path, so run it
# in the output dir: in the repository, its bdsf/ would be imported instead of
# the one in $PKG. No cache, so that nothing is written in the repository.
status=0
(cd "$OUT" && PYTHONPATH="$PKG" $PY -m pytest -p no:cacheprovider --basetemp="$OUT/tmp" \
    "$@" "$REPO/test/test_process_image.py" > run.log 2>&1) || status=$?

# The test runs in its own tmp_path, $OUT/tmp/<test name>0
for f in "$OUT"/tmp/test_process_image0/tbdsf_process_image.in_fits{_pybdsf,.pybdsf.log}; do
    [ -e "$f" ] && mv "$f" "$OUT/"
done
rm -rf "$OUT/tmp"
exit $status
