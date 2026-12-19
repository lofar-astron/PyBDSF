"""Unit tests for bdsf/rmsimage.py."""
import logging

import numpy as N
import pytest

from bdsf.rmsimage import Op_rmsimage


def fill(themap):
    return Op_rmsimage().fill_masked_regions(themap, map_name='test')


def nearest_valid_median(themap):
    """Brute-force reference: each invalid cell gets the median of the
    originally valid cells at the smallest Chebyshev distance."""
    valid = N.isfinite(themap)
    vx, vy = N.nonzero(valid)
    out = themap.copy()
    for x, y in zip(*N.nonzero(~valid)):
        dist = N.maximum(abs(vx - x), abs(vy - y))
        nearest = dist == dist.min()
        out[x, y] = N.median(themap[vx[nearest], vy[nearest]])
    return out


def test_fill_all_valid():
    # A map without invalid cells is returned unchanged.
    themap = N.arange(12, dtype=N.float32).reshape(3, 4)
    filled = fill(themap)
    assert filled.dtype == N.float32
    N.testing.assert_array_equal(filled, themap)


def test_fill_all_invalid(caplog):
    # Without any valid cell there is nothing to fill from: use 1.0
    # everywhere, keep the dtype and warn.
    themap = N.full((3, 4), N.inf, dtype=N.float32)
    with caplog.at_level(logging.WARNING):
        filled = fill(themap)
    assert filled.dtype == N.float32
    N.testing.assert_array_equal(filled, N.ones((3, 4)))
    assert [r.levelname for r in caplog.records] == ["WARNING"]
    assert "No finite estimates in test map" in caplog.text


def test_fill_uses_only_original_values():
    # Cell 2 must take the value of its nearest original neighbour (10.0),
    # not the median of 10.0 and the value just filled into cell 1.
    themap = N.array([[1.0, N.inf, N.inf, 10.0]], dtype=N.float32)
    N.testing.assert_array_equal(fill(themap), [[1.0, 1.0, 10.0, 10.0]])


def test_fill_even_number_of_neighbours():
    # With an even number of nearest valid cells the median is the mean of
    # the middle two values.
    themap = N.array([[1.0, 2.0, 4.0],
                      [8.0, N.nan, 16.0],
                      [32.0, 64.0, 128.0]], dtype=N.float32)
    assert fill(themap)[1, 1] == pytest.approx((8.0 + 16.0) / 2)


def test_fill_treats_nan_and_inf_as_invalid():
    themap = N.array([[N.nan, 3.0, N.inf, -N.inf, 5.0]])
    N.testing.assert_array_equal(fill(themap), [[3.0, 3.0, 3.0, 5.0, 5.0]])


def test_fill_does_not_modify_input():
    themap = N.array([[1.0, N.inf], [N.nan, 4.0]], dtype=N.float32)
    original = themap.copy()
    fill(themap)
    N.testing.assert_array_equal(themap, original)


@pytest.mark.parametrize("shape, kind", [
    ((40, 40), "half"),       # large masked area along one side
    ((40, 40), "block"),      # masked block in the middle
    ((30, 50), "corner"),     # non-square map, masked corner
    ((40, 40), "random"),     # scattered invalid cells, many at the edges
    ((1, 25), "random"),      # single row
])
def test_fill_matches_reference(shape, kind):
    rng = N.random.default_rng(494)
    themap = (1.0 + 0.1 * rng.standard_normal(shape)).astype(N.float32)
    nx, ny = shape
    if kind == "half":
        themap[:, ny // 2:] = N.inf
    elif kind == "block":
        themap[nx // 4:3 * nx // 4, ny // 4:3 * ny // 4] = N.inf
    elif kind == "corner":
        themap[nx // 3:, ny // 2:] = N.nan
    else:
        themap[rng.random(shape) < 0.6] = N.inf
    assert not N.isfinite(themap).all()

    expected = nearest_valid_median(themap)
    filled = fill(themap)
    assert filled.dtype == N.float32
    assert N.isfinite(filled).all()
    N.testing.assert_allclose(filled, expected, rtol=1e-6)


@pytest.mark.parametrize("use_mask", [False, True])
def test_for_masked_mp_flags_skewed_box(use_mask):
    """suspect is True only for the box where bstat used the median."""
    rng = N.random.default_rng(3)
    arr = N.hstack([rng.normal(0.0, 1.0, (50, 50)),
                    rng.exponential(1.0, (50, 50))**2])
    mask = N.zeros(arr.shape, dtype=bool) if use_mask else None
    op = Op_rmsimage()
    *_, method, suspect = op.for_masked_mp(mask, arr, (0, 50, 0, 50), 3.0)
    assert method == 0 and suspect is False
    *_, method, suspect = op.for_masked_mp(mask, arr, (0, 50, 50, 100), 3.0)
    assert method == 0 and suspect is True
