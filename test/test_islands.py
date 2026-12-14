"""Unit tests for bdsf/islands.py."""
import logging
from types import SimpleNamespace

import numpy as N
import pytest

from bdsf.islands import Op_islands


@pytest.fixture
def isl_image(fake_image):
    """Factory for a FakeImage with what coords_to_isl needs, for one source
    at posn."""
    def make(shape, posn, minpix_isl=6):
        img = fake_image(shape)
        img.log = ""
        img.masked = False
        img.mask_arr = None
        img.minpix_isl = minpix_isl
        img.maxpix_isl = N.inf
        img.sky2pix = lambda coord: posn
        return img
    return make


def test_coords_to_isl_empty_aperture(isl_image, caplog):
    # With minpix_isl = 0 an empty aperture passes the size check; it must
    # still be skipped instead of raising an IndexError, with a warning.
    img = isl_image((50, 60), (-20.3, 30.0), minpix_isl=0)
    opts = SimpleNamespace(src_ra_dec=[(0.0, 0.0)], src_radius_pix=5.0)
    with caplog.at_level(logging.WARNING):
        assert Op_islands().coords_to_isl(img, opts) == []
    assert "1 position(s) were skipped" in caplog.text
    assert "within 5 pixels of the position" in caplog.text
    assert "minpix_isl = 0 to maxpix_isl = inf pixels" in caplog.text


def test_coords_to_isl_bbox(isl_image):
    # Fractional source position: the island bounding box must be the integer
    # bounding box of the aperture pixels, expanded by one pixel in Island.
    shape, posn, radius = (50, 60), (20.4, 30.7), 5.0
    img = isl_image(shape, posn)
    opts = SimpleNamespace(src_ra_dec=[(0.0, 0.0)], src_radius_pix=radius)

    isls = Op_islands().coords_to_isl(img, opts)
    assert len(isls) == 1
    isl = isls[0]

    x, y = N.mgrid[0:shape[0], 0:shape[1]]
    expected = (x - posn[0])**2 + (y - posn[1])**2 <= radius**2
    xs, ys = N.nonzero(expected)
    tight = [slice(xs.min(), xs.max() + 1), slice(ys.min(), ys.max() + 1)]
    assert isl.oldbbox == tight
    assert isl.bbox == [slice(s.start - 1, s.stop + 1) for s in tight]
    assert all(isinstance(v, int) for s in isl.bbox for v in (s.start, s.stop))
    assert isl.size_active == expected.sum()
    assert N.array_equal(~isl.mask_active, expected[tuple(isl.bbox)])


@pytest.mark.parametrize("idx", [1, 2])
def test_coords_to_isl_bbox_masked(isl_image, idx):
    # Masked pixels at the low x side of the aperture are not part of the
    # island, so the bounding box must leave them out. Check this for the
    # first and the second position, since the mask from make_src_mask has
    # value 1, which is also the label of the first island.
    shape, posn, radius = (50, 60), (20.4, 30.7), 5.0
    img = isl_image(shape, posn)
    img.masked = True
    img.mask_arr = N.zeros(shape, dtype=bool)
    img.mask_arr[:18, :] = True
    opts = SimpleNamespace(src_ra_dec=[(0.0, 0.0)] * idx, src_radius_pix=radius)

    isls = Op_islands().coords_to_isl(img, opts)
    assert len(isls) == idx
    isl = isls[-1]

    x, y = N.mgrid[0:shape[0], 0:shape[1]]
    aperture = (x - posn[0])**2 + (y - posn[1])**2 <= radius**2
    expected = aperture & ~img.mask_arr
    assert aperture[:18].any()    # the mask does cut into the aperture
    xs, ys = N.nonzero(expected)
    tight = [slice(xs.min(), xs.max() + 1), slice(ys.min(), ys.max() + 1)]
    assert isl.oldbbox == tight
    assert isl.size_active == expected.sum()
    assert N.array_equal(~isl.mask_active, expected[tuple(isl.bbox)])
