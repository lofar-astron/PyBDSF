#!/usr/bin/env python
"""Run PyBDSF with a-trous wavelets and save jmax, timings and Gaussians

The parameters are those of ../run_pybdsf.py, except for atrous_jmax (default
0: automatic) and that no output files are written.

Usage:
  python -I run_atrous.py <pkg dir> <fits file> <out dir> [--jmax N] [--probe]

<pkg dir> is a directory containing a bdsf package (see ../setup_overlays.sh).
Results are written to <out dir>/info.json. With --probe the run stops before
the wavelet step and also saves the rms map and the island rank image, which
make_images.py needs.
"""
import argparse
import json
import os
import sys
import time

parser = argparse.ArgumentParser()
parser.add_argument('pkg')
parser.add_argument('image')
parser.add_argument('out')
parser.add_argument('--jmax', type=int, default=0)
parser.add_argument('--probe', action='store_true')
args = parser.parse_args()
pkg, image = os.path.abspath(args.pkg), os.path.abspath(args.image)
sys.path.insert(0, pkg)

import numpy as np
import bdsf
from bdsf import wavelet_atrous as wa

assert bdsf.__file__.startswith(pkg), bdsf.__file__

# PyBDSF writes its log file next to the image, so link the image into <out dir>
os.makedirs(args.out, exist_ok=True)
os.chdir(args.out)
if not os.path.lexists('img.fits'):
    os.symlink(image, 'img.fits')

info = {'numpy': np.__version__, 'bdsf': bdsf.__file__}
orig_call = wa.Op_wavelet_atrous.__call__


class Stop(Exception):
    pass


def timed_call(self, img):
    """Record the islands that jmax is based on, and time the wavelet step"""
    # Per island: shape (x, y), number of pixels, origin (x, y); longest first
    info['islands'] = sorted(
        ([int(x) for x in i.image.shape] + [int((~i.mask_active).sum())] + [int(x) for x in i.origin]
         for i in img.islands), key=lambda s: -max(s[:2]))
    if args.probe:
        np.save('rms.npy', np.asarray(img.rms_arr))
        np.save('pyrank.npy', img.pyrank)
        raise Stop
    start = time.perf_counter()
    result = orig_call(self, img)
    info['t_wavelet'] = time.perf_counter() - start
    return result


wa.Op_wavelet_atrous.__call__ = timed_call
start = time.perf_counter()
try:
    img = bdsf.process_image('img.fits', thresh_isl=4.0, thresh_pix=5.0,
                             rms_box=(150, 15), rms_map=True, mean_map='zero',
                             ini_method='intensity', adaptive_rms_box=True,
                             adaptive_thresh=150, rms_box_bright=(60, 15),
                             group_by_isl=False, group_tol=10.0,
                             atrous_do=True, atrous_jmax=args.jmax,
                             flagging_opts=True, flag_maxsize_fwhm=0.5,
                             advanced_opts=True, blank_limit=None,
                             frequency=143.65e6, quiet=True)
    info['t_total'] = time.perf_counter() - start
    info['jmax'] = int(img.wavelet_jmax)
    info['nsrc'] = len(img.sources)
    # Per Gaussian: wavelet scale, total flux, centre (x, y), size (major, minor, PA)
    info['gaus'] = [[int(g.jlevel), float(g.total_flux)] + [float(x) for x in g.centre_pix]
                    + [float(x) for x in g.size_pix] for g in img.gaussians]
    info['resid_std'] = float(np.nanstd(img.resid_gaus_arr))
except Stop:
    pass
with open('info.json', 'w') as f:
    json.dump(info, f)
