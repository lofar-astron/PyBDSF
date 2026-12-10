#!/bin/bash
# Compare the Python tessellation (working tree) with the Fortran extension
# `_pytesselate` (baseline revision, default: master).
#
# Usage: run_comparison.sh <work dir> [baseline git revision]
#
# Steps:
#   1. Build overlay packages: pkg_orig (baseline) and pkg_new (working tree),
#      using ../setup_overlays.sh. The installed
#      package in venv must still contain `_pytesselate`.
#   2. Run test/test_tessellate.py with the new version
#   3. Run test/test_process_image.py with both versions, and check that all
#      FITS outputs are identical
#   4. Run run_psf_vary.py on NGC6048 with both versions, for the simple
#      (psf_itess_method=0) and the roundness (1) tessellation, and check
#      that all FITS outputs are identical
#
# Exit status 0 only if all tests and runs succeed and all outputs are
# identical.
set -e
WORK=${1:?usage: $0 <work dir> [baseline git revision]}
# The subshells below change directory, so PYTHONPATH must be absolute
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REV=${2:-master}
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(git -C "$HERE" rev-parse --show-toplevel)
PY=$REPO/venv/bin/python
PYTEST=$REPO/venv/bin/pytest
FITS=$REPO/benchmark/NGC6048_9-MFS-image.fits

"$HERE/../setup_overlays.sh" "$WORK" "$REV"

# Names of the steps that failed
FAILED=()

echo "=== test/test_tessellate.py (new)"
PYTHONPATH="$WORK/pkg_new" "$PYTEST" -p no:cacheprovider "$REPO/test/test_tessellate.py" \
    || FAILED+=("test_tessellate.py")

echo "=== test/test_process_image.py"
for v in orig new; do
    if "$HERE/../run_test_process_image.sh" "$WORK/pkg_$v" "$WORK/test_$v"; then
        echo "$v: test passed"
    else
        echo "$v: test FAILED (see $WORK/test_$v/run.log)"
        FAILED+=("test_process_image.py ($v)")
    fi
done
PYTHONPATH="$WORK/pkg_new" $PY "$HERE/compare_fits.py" \
    "$WORK/test_orig/test_process_image_pybdsf" "$WORK/test_new/test_process_image_pybdsf" \
    || FAILED+=("test image outputs")

echo "=== run_psf_vary.py (NGC6048)"
for method in 0 1; do
    for v in orig new; do
        D="$WORK/run_${v}_m$method"
        rm -rf "$D"
        mkdir "$D"
        ln -s "$FITS" "$D/"
        if (cd "$D" && PYTHONPATH="$WORK/pkg_$v" $PY "$HERE/run_psf_vary.py" "$(basename "$FITS")" $method > out.log 2>&1); then
            echo "method $method, $v: $(grep 'running time' "$D/out.log")"
        else
            echo "method $method, $v: run FAILED (see $D/out.log)"
            FAILED+=("run_psf_vary.py (method $method, $v)")
        fi
    done
    PYTHONPATH="$WORK/pkg_new" $PY "$HERE/compare_fits.py" "$WORK/run_orig_m$method" "$WORK/run_new_m$method" \
        || FAILED+=("NGC6048 outputs (method $method)")
done

if [ ${#FAILED[@]} -gt 0 ]; then
    echo "=== FAILED:"
    printf '    %s\n' "${FAILED[@]}"
    exit 1
fi
echo "=== All tests passed, and all outputs are identical"
