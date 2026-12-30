"""Unit tests for bdsf/gausfit.py."""
from types import SimpleNamespace

import numpy as N
import pytest
from astropy.io import fits

import bdsf
from bdsf._cbdsm import MGFunction
from bdsf.gausfit import Op_gausfit, _can_fit_gaussian_shape, _fit_beam


def mask_from_active(shape, pixels):
    """Return a mask (True = masked) with only `pixels` active."""
    mask = N.ones(shape, dtype=bool)
    for x, y in pixels:
        mask[x, y] = False
    return mask


def test_rank_check():
    shape = (12, 12)

    # A full block constrains every quadratic term.
    block = N.ones(shape, dtype=bool)
    block[2:6, 3:8] = False
    assert _can_fit_gaussian_shape(block)

    # Too few pixels.
    assert not _can_fit_gaussian_shape(mask_from_active(shape, [(1, 1), (2, 2), (3, 3)]))

    # A single row or a two-row strip cannot constrain the x curvature.
    assert not _can_fit_gaussian_shape(mask_from_active(shape, [(4, j) for j in range(10)]))
    assert not _can_fit_gaussian_shape(mask_from_active(shape, [(i, j) for i in (4, 5) for j in range(10)]))

    # A diagonal line has enough extent in x and y but is still degenerate.
    assert not _can_fit_gaussian_shape(mask_from_active(shape, [(i, i) for i in range(10)]))

    # A plus-shaped island: all points lie on the conic x*y = 0 (relative
    # to the centre), so the cross term is unconstrained.
    plus = [(5, j) for j in range(2, 9)] + [(i, 5) for i in range(2, 9)]
    assert not _can_fit_gaussian_shape(mask_from_active(shape, plus))

    # A 3x3 block is the smallest square that works.
    assert _can_fit_gaussian_shape(mask_from_active(shape, [(i, j) for i in range(3) for j in range(3)]))

    # Large islands are handled and well-conditioned.
    big = N.zeros((400, 400), dtype=bool)
    assert _can_fit_gaussian_shape(big)


def test_fit_beam():
    beam = (2.2, 2.0, 90.0)       # widened initial guess
    true_beam = (2.0, 2.0, 90.0)
    line = mask_from_active((10, 10), [(4, j) for j in range(10)])
    block = N.zeros((10, 10), dtype=bool)

    # Rank-deficient island: fit like fix_to_beam, with the true beam.
    assert _fit_beam(line, beam, true_beam, fix_to_beam=False) == (true_beam, True)
    # Shape can be fitted: free fit from the widened initial guess.
    assert _fit_beam(block, beam, true_beam, fix_to_beam=False) == (beam, False)
    # With fix_to_beam the existing behaviour is unchanged.
    assert _fit_beam(line, beam, true_beam, fix_to_beam=True) == (beam, True)


def test_inigaus_nobeam_small_watershed_region():
    """A watershed region with fewer than 6 pixels keeps its unfitted initial
    guess, which must be plain numbers so that the C++ fitter accepts it."""
    x, y = N.indices((12, 12))
    image = (10.0 * N.exp(-((x - 6)**2 + (y - 6)**2) / (2 * 2.0**2))).astype(N.float32)
    image[0, 11] += 3.0  # second peak in a corner: a tiny watershed region
    mask = N.zeros(image.shape, dtype=bool)
    isl = SimpleNamespace(image=image, islmean=0.0, mask_active=mask, shape=image.shape)
    img = SimpleNamespace(opts=SimpleNamespace(ini_method='intensity'))
    beam = (2.0, 2.0, 0.0)

    op = Op_gausfit()
    gaul = op.inigaus_nobeam(isl, 0.0, beam, img)
    assert len(gaul) == 2
    for g in gaul:
        assert all(isinstance(v, (int, float)) for v in g), [type(v) for v in g]

    # The initial Gaussians must be accepted by the C++ fitter.
    fcn = MGFunction(image, mask, 1)
    op.fit_iter(gaul, len(gaul), fcn, mask.size, beam, 1.0, 1, 'nobeam', 10, verbose=0)
    assert len(fcn.parameters) >= 2


def test_add_gaussian_numpy_scalars():
    """add_gaussian accepts numpy integer and float32 scalars."""
    image = N.ones((8, 8), dtype=N.float32)
    fcn = MGFunction(image, N.zeros(image.shape, dtype=bool), 1)
    params = [N.float32(1.0), N.int64(3), N.int32(4), N.float32(1.5), 1.5, 0.0]
    assert Op_gausfit().add_gaussian(fcn, params, image.size)
    assert len(fcn.parameters) == 1


def test_background_of_large_islands(tmp_path):
    """An island above splitisl_maxsize that is not split needs its background subtracted."""
    shape = (200, 200)
    fwhm_scale = N.sqrt(8 * N.log(2))
    x, y = N.mgrid[:shape[0], :shape[1]]
    src = 0.02 * N.exp(-0.5 * fwhm_scale**2 * ((x - 100)**2 + (y - 100)**2) / 22.0**2)
    im = N.random.default_rng(0).normal(scale=1e-3, size=shape) + 0.003 + src
    hdr = fits.Header()
    cdelt = 0.001
    for i, (ctype, crval, step, crpix) in enumerate((
            ("RA---SIN", 180.0, -cdelt, shape[0] / 2 + 1),
            ("DEC--SIN", 45.0, cdelt, shape[1] / 2 + 1),
            ("FREQ", 150e6, 1e6, 1),
            ("STOKES", 1, 1, 1)), 1):
        hdr[f"CTYPE{i}"], hdr[f"CRVAL{i}"] = ctype, crval
        hdr[f"CDELT{i}"], hdr[f"CRPIX{i}"] = step, crpix
    hdr["BMAJ"] = hdr["BMIN"] = 5.0 * cdelt
    hdr["BPA"], hdr["EQUINOX"] = 0.0, 2000.0
    fn = str(tmp_path / "large_island.fits")
    fits.writeto(fn, im.astype(N.float32)[None, None].swapaxes(2, 3), hdr)

    img = bdsf.process_image(
        fn, quiet=True, ncores=1, thresh="hard", rms_map=False, mean_map="const")
    isl = max(img.islands, key=lambda i: i.size_active)
    assert sum(g.total_flux for g in isl.gaul) == pytest.approx(0.02 * 22**2 / 25, rel=0.03)
