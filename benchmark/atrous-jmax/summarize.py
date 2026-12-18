#!/usr/bin/env python
"""Summarize the results of run_comparison.sh

Prints, for every image and version: jmax, the median (and range) of the total
time and of the wavelet time, the number of sources and Gaussians, the total
flux, and the Gaussians per wavelet scale (scale 0: the original image).

Usage: python summarize.py <work dir>
"""
import glob
import json
import os
import statistics
import sys


def load(pattern):
    results = []
    for name in sorted(glob.glob(os.path.join(sys.argv[1], 'out', pattern, 'info.json'))):
        with open(name) as f:
            results.append(json.load(f))
    return results


def times(runs, key):
    t = [r[key] for r in runs]
    return f'{statistics.median(t):.1f} s [{min(t):.1f}-{max(t):.1f}]'


def show(label, runs):
    if not runs:
        return
    r = runs[0]
    counts = {(i['jmax'], i['nsrc'], len(i['gaus'])) for i in runs}
    scales = {}
    for g in r['gaus']:
        n, flux = scales.get(g[0], (0, 0.0))
        scales[g[0]] = (n + 1, flux + g[1])
    print(f"{label}: jmax={r['jmax']} total={times(runs, 't_total')} wavelet={times(runs, 't_wavelet')} "
          f"runs={len(runs)} sources={r['nsrc']} gaussians={len(r['gaus'])} "
          f"flux={sum(g[1] for g in r['gaus']):.4f} Jy")
    if len(counts) > 1:
        print('    WARNING: jmax or the number of sources or Gaussians differs between runs')
    print('    longest island: %d x %d, %d pixels' % tuple(r['islands'][0][:3]))
    print('    per scale: ' + ', '.join(f'#{j}: {n} ({flux:.3g} Jy)' for j, (n, flux) in sorted(scales.items())))


for image in ('cut_none', 'cut_150', 'full_none', 'full_300', 'full_600'):
    for version in ('orig', 'new'):
        show(f'{image} {version}', load(f'[0-9]*/{image}.{version}'))
for image in ('cut_none', 'cut_150'):
    runs = load(f'control/{image}')
    show(f'{image} control (fixed jmax)', runs)
    for g in runs[0]['gaus'] if runs else []:
        if g[0] >= 4:
            print('      #%d: %.3g Jy at (%.0f, %.0f), size %.0f x %.0f pixels, PA %.0f' % tuple(g[:7]))
