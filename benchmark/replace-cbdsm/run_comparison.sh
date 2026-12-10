#!/bin/bash
# Compare the pure-Python MGFunction (working tree) with the C++ `_cbdsm` of
# a baseline revision (default: master).
#
# Usage: run_comparison.sh <work dir> [baseline git revision] [repeats]
#
# Steps:
#   1. Build overlay packages: pkg_orig (baseline) and pkg_new (working tree,
#      with `_cbdsm` removed), using ../setup_overlays.sh
#   2. Run test/test_mgfunction.py and test/test_multi_proc.py with the new version
#   3. Run test/test_process_image.py with both versions (timed), and check
#      that all their FITS outputs (images and catalogs) are identical
#   4. Time benchmark/run_pybdsf.py with both versions (with print_timing),
#      and check that their outputs are identical
set -e
WORK=${1:?usage: $0 <work dir> [baseline git revision] [repeats]}
# The subshells below change directory, so PYTHONPATH must be absolute
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REV=${2:-master}
REPS=${3:-3}
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(git -C "$HERE" rev-parse --show-toplevel)
PY=$REPO/venv/bin/python
PYTEST=$REPO/venv/bin/pytest
FITS=$REPO/benchmark/NGC6048_9-MFS-image.fits

"$HERE/../setup_overlays.sh" "$WORK" "$REV"
rm -f "$WORK"/pkg_new/bdsf/_cbdsm*.so

failed=0  # set to 1 by any failing step; the script exits with this status

compare() {  # compare <dir orig> <dir new>: both must hold identical FITS files
    $PY -I -c "
import pathlib, sys
from astropy.io.fits import FITSDiff
orig, new = pathlib.Path('$1'), pathlib.Path('$2')
def fits_files(d):
    return {p.relative_to(d) for p in d.rglob('*') if p.suffix.lower() == '.fits'}
files_orig, files_new = fits_files(orig), fits_files(new)
if not files_orig:
    sys.exit('    no FITS files found in %s' % orig)
missing = sorted(str(f) for f in files_orig - files_new)
extra = sorted(str(f) for f in files_new - files_orig)
common = sorted(files_orig & files_new)
differ = [str(f) for f in common
          if not FITSDiff(str(orig / f), str(new / f), rtol=0, ignore_keywords=['*']).identical]
print('    %d FITS files compared, %d differ %s' % (len(common), len(differ), differ or ''))
if missing:
    print('    missing in new: %s' % missing)
if extra:
    print('    extra in new: %s' % extra)
sys.exit(1 if differ or missing or extra else 0)" || failed=1
}

echo "=== unit tests (new)"
for t in test_mgfunction.py test_multi_proc.py; do
    PYTHONPATH="$WORK/pkg_new" "$PYTEST" -p no:cacheprovider "$REPO/test/$t" > "$WORK/$t.log" 2>&1 \
        && echo "$t: passed" || { echo "$t: FAILED (see $WORK/$t.log)"; failed=1; }
done

echo "=== test/test_process_image.py"
for i in $(seq "$REPS"); do
    for v in orig new; do
        start=$(date +%s.%N)
        "$HERE/../run_test_process_image.sh" "$WORK/pkg_$v" "$WORK/test_$v" \
            && status=passed || { status="FAILED (see $WORK/test_$v/run.log)"; failed=1; }
        echo "$v run $i: $status, $(echo "$(date +%s.%N) - $start" | bc) s"
    done
done
compare "$WORK/test_orig/test_process_image_pybdsf" "$WORK/test_new/test_process_image_pybdsf"

echo "=== run_pybdsf.py"
for i in $(seq "$REPS"); do
    for v in orig new; do
        rm -rf "$WORK/run_$v"
        mkdir "$WORK/run_$v"
        ln -s "$FITS" "$WORK/run_$v/"
        sed 's/clobber = True)/clobber = True, print_timing = True)/' \
            "$REPO/benchmark/run_pybdsf.py" > "$WORK/run_$v/run_pybdsf.py"
        (cd "$WORK/run_$v" && PYTHONPATH="$WORK/pkg_$v" $PY run_pybdsf.py > out.log 2>&1)
        echo "$v run $i: $(grep -E '^ +(Op_gausfit|Op_wavelet_atrous|Total) :' "$WORK/run_$v/out.log" | tr -s ' ' | tr '\n' ' ')"
    done
done
compare "$WORK/run_orig/NGC6048_9-MFS-image_pybdsf" "$WORK/run_new/NGC6048_9-MFS-image_pybdsf"

[ "$failed" = 0 ] && echo "=== all checks passed" || echo "=== some checks FAILED"
exit "$failed"
