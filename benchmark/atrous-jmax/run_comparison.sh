#!/bin/bash
# Compare the automatic jmax selection in wavelet_atrous.py of two revisions,
# on images with and without a thin artificial streak (PR #524).
#
# Usage: run_comparison.sh <work dir> [base rev] [new rev] [repeats] [images]
#
# Only wavelet_atrous.py is taken from the new revision; everything else comes
# from the base revision. Defaults: the revisions used for PR #524, 3 repeats,
# all images. A full run takes about 40 minutes.
set -e
OUT=$(realpath -m "${1:?usage: $0 <work dir> [base rev] [new rev] [repeats] [images]}")
BASE=${2:-830e2affc67c3b9221d1a37f82126285ed4895af}
NEW=${3:-cd6777009556b2c80d50f1251d985a579ac8d298}
REPEATS=${4:-3}
IMAGES=${5:-cut_none cut_150 full_none full_300 full_600}
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(git -C "$HERE" rev-parse --show-toplevel)
PY="$REPO/venv/bin/python -I"
FITS="$REPO/benchmark/NGC6048_9-MFS-image.fits"

git -C "$REPO" cat-file -e "$NEW:bdsf/wavelet_atrous.py" || {
    echo "Revision $NEW not found. For PR #524: git fetch origin pull/524/head" >&2; exit 1; }
"$HERE/../setup_overlays.sh" "$OUT" "$BASE"
# Replace the working-tree sources in pkg_new
cp "$OUT"/src_orig/bdsf/*.py "$OUT/pkg_new/bdsf/"
git -C "$REPO" show "$NEW:bdsf/wavelet_atrous.py" > "$OUT/pkg_new/bdsf/wavelet_atrous.py"
echo "pkg_new now has the sources of $BASE, with wavelet_atrous.py of $NEW"

run() {  # <pkg> <image> <out dir> [options]
    local pkg=$1 image=$2 out=$3; shift 3
    mkdir -p "$out"
    $PY "$HERE/run_atrous.py" "$pkg" "$image" "$out" "$@" > "$out/stdout" 2>&1 ||
        { echo "FAILED: $out" >&2; tail "$out/stdout" >&2; exit 1; }
}

echo "Making the test images"
rm -rf "$OUT/out"
run "$OUT/pkg_orig" "$FITS" "$OUT/probe" --probe
$PY "$HERE/make_images.py" "$FITS" "$OUT/probe" "$OUT/images"

for rep in $(seq "$REPEATS"); do
    for image in $IMAGES; do
        for v in orig new; do
            echo "Run $rep: $image, $v"
            run "$OUT/pkg_$v" "$OUT/images/$image.fits" "$OUT/out/$rep/$image.$v"
        done
    done
done

# Control: are extra Gaussians caused by the streak, or by using more scales?
for image in cut_none cut_150; do
    echo "Control: $image, jmax = 8"
    run "$OUT/pkg_orig" "$OUT/images/$image.fits" "$OUT/out/control/$image" --jmax 8
done

$PY "$HERE/summarize.py" "$OUT"
