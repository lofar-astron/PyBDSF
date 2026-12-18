#!/usr/bin/env python
"""Make the test images: with and without a thin artificial streak

  full_none, full_300, full_600 : whole image; streak of 0, 300 or 600 pixels
  cut_none, cut_150             : 1500x1500 cutout with only compact islands;
                                  streak of 0 or 150 pixels

A streak is horizontal, with a Gaussian cross-section (FWHM 3 pixels) and a
peak of 10 times the local rms. It is put in an island-free strip near the
centre of the image where the rms is fairly constant.

Usage:
  python -I make_images.py <fits file> <probe dir> <out dir>

<probe dir> is the output of "run_atrous.py --probe" on the same image.
"""
import json
import os
import sys

import numpy as np
from astropy.io import fits

PEAK_SNR = 10
SIGMA = 3.0 / 2.3548    # FWHM of 3 pixels
CUT = 1500              # size of the cutout
MIN_ISLANDS = 40        # minimum number of islands in the cutout

fitsname, probe, out = sys.argv[1:4]
with fits.open(fitsname) as hdus:
    header = hdus[0].header.copy()
    data = hdus[0].data[0, 0].astype('f4')
# PyBDSF arrays are [x, y]; transpose them to the [y, x] of the FITS data
rms = np.load(os.path.join(probe, 'rms.npy')).T
rank = np.load(os.path.join(probe, 'pyrank.npy')).T
with open(os.path.join(probe, 'info.json')) as f:
    islands = json.load(f)['islands']


def find_strip(x0, y0, size, length):
    """Find an island-free strip in the square at (x0, y0)"""
    best = None
    for y in range(y0 + 60, y0 + size - 60, 10):
        for x in range(x0 + 60, x0 + size - 60 - length, 50):
            if (rank[y - 12:y + 13, x - 20:x + length + 20] >= 0).any():
                continue
            r = rms[y, x:x + length]
            score = (r.max() / r.min() + abs(y - (y0 + size / 2)) / size
                     + abs(x + length / 2 - (x0 + size / 2)) / size)
            if best is None or score < best[0]:
                best = (score, x, y)
    if best is None:
        sys.exit(f'No island-free strip of {length} pixels found')
    return best[1:]


def add_streak(x0, y0, size, length):
    """Return a copy of the data with a streak in the square at (x0, y0)"""
    x, y = find_strip(x0, y0, size, length)
    peak = PEAK_SNR * float(np.median(rms[y, x:x + length]))
    result = data.copy()
    for k in range(-8, 9):
        result[y + k, x:x + length] += peak * np.exp(-k * k / 2 / SIGMA**2)
    print(f'{length} px streak at x, y = {x}, {y}; peak {peak:.3g} Jy/beam')
    return result


def write(name, array, hdr):
    fits.writeto(os.path.join(out, name + '.fits'), array[None, None].astype('f4'), hdr, overwrite=True)


os.makedirs(out, exist_ok=True)
npix = data.shape[0]
write('full_none', data, header)
for length in (300, 600):
    write(f'full_{length}', add_streak(0, 0, npix, length), header)

# Cutout whose longest island is as short as possible
best = None
for x0 in range(300, npix - CUT - 300, 100):
    for y0 in range(300, npix - CUT - 300, 100):
        inside = [i for i in islands if x0 <= i[3] < x0 + CUT and y0 <= i[4] < y0 + CUT]
        if len(inside) < MIN_ISLANDS:
            continue
        key = (max(max(i[:2]) for i in inside), -len(inside))
        if best is None or key < best[0]:
            best = (key, x0, y0)
if best is None:
    sys.exit('No suitable cutout found')
(longest, n), x0, y0 = best
print(f'Cutout at x, y = {x0}, {y0}: {-n} islands, longest {longest} pixels')
cut_header = header.copy()
cut_header['CRPIX1'] -= x0
cut_header['CRPIX2'] -= y0
cutout = np.s_[y0:y0 + CUT, x0:x0 + CUT]
write('cut_none', data[cutout], cut_header)
write('cut_150', add_streak(x0, y0, CUT, 150)[cutout], cut_header)
