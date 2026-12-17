"""Unit tests for bdsf/gausfit.py."""
from types import SimpleNamespace

import numpy as N
import pytest

from bdsf.gausfit import Op_gausfit, _can_fit_gaussian_shape, _fit_beam
from bdsf.opts import Opts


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


@pytest.mark.parametrize("ini_gausfit", ["simple", "default"])
def test_fit_island_early_stop_repeats(ini_gausfit):
    """fit_island stops a flag loop once an iteration starts from an empty list
    and returns no Gaussians. That is only safe if every later iteration would
    repeat the same fit, so check that here: repeat each fit that started from
    an empty list at every later iteration, on the same MGFunction, and compare."""
    image = N.random.default_rng(0).normal(0.0, 1.0, (20, 20)).astype(N.float32)
    mask = N.zeros(image.shape, dtype=bool)
    isl = SimpleNamespace(image=image, islmean=0.0, mask_active=mask, rms=1.0,
                          size_active=mask.size, shape=image.shape, island_id=0,
                          origin=(0, 0))
    img = SimpleNamespace(beam=(3.0, 3.0, 0.0), beam2pix=lambda b: b, thresh_pix=5.0,
                          minpix_isl=6, pixel_beamarea=lambda: 10.0, opts=Opts())

    op = Op_gausfit()
    fit_iter = op.fit_iter
    calls = []

    def checked_fit_iter(gaul, ng1, fcn, dof, beam, thr, iter, *args):
        fitok = fit_iter(gaul, ng1, fcn, dof, beam, thr, iter, *args)
        calls.append(len(gaul) == 0)
        if len(gaul) == 0:
            params = [list(p) for p in fcn.parameters]
            for later in range(iter + 1, 16):
                assert fit_iter(gaul, ng1, fcn, dof, beam, thr, later, *args) == fitok
                assert [list(p) for p in fcn.parameters] == params
        return fitok

    op.fit_iter = checked_fit_iter
    op.fit_island(isl, img.opts, img, ini_gausfit=ini_gausfit)
    # The noise-only island fails every fit and falls through to moment
    # analysis. Without the early stops, each flag loop would run 15 times.
    assert any(calls)
    assert len(calls) < 15
