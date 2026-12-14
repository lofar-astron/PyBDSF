"""Unit checks for aperture masks and fluxes near and beyond the image edges."""
from types import SimpleNamespace

import numpy as N
import pytest

import bdsf.functions
from bdsf.functions import ch0_aperture_flux, make_src_mask
from bdsf.islands import Op_islands


class FakeImage:
    """Minimal stand-in for an Image, with only what ch0_aperture_flux uses."""

    def __init__(self, shape=(50, 60)):
        self.ch0_arr = N.ones(shape, dtype=N.float32)
        self.mean_arr = N.zeros(shape, dtype=N.float32)
        self.rms_arr = N.ones(shape, dtype=N.float32)

    def pixel_beamarea(self):
        return 1.0


# Positions whose aperture (radius 5) lies entirely outside a 50 x 60 image,
# beyond each of the four edges.
OUTSIDE = [(-20.3, 30.0), (70.0, 30.0), (25.0, -20.3), (25.0, 80.0)]


@pytest.mark.parametrize("posn", OUTSIDE)
def test_make_src_mask_outside(posn):
    mask = make_src_mask((50, 60), posn, 5.0)
    assert mask.shape == (50, 60)
    assert not mask.any()


@pytest.mark.parametrize("posn", OUTSIDE)
def test_ch0_aperture_flux_outside(posn, monkeypatch):
    # aperture_flux would also return zero for an empty aperture, so make it
    # fail to check that ch0_aperture_flux returns before calling it.
    def fail(*args, **kwargs):
        raise AssertionError("aperture_flux called for an off-image aperture")
    monkeypatch.setattr(bdsf.functions, "aperture_flux", fail)
    assert ch0_aperture_flux(FakeImage(), posn, 5.0) == [0.0, 0.0]


def test_partially_outside():
    # Centre just outside the low x edge: part of the aperture is in the image.
    posn, radius = (-2.0, 30.0), 5.0
    mask = make_src_mask((50, 60), posn, radius)
    x, y = N.mgrid[0:50, 0:60]
    expected = (x - posn[0])**2 + (y - posn[1])**2 <= radius**2
    assert N.array_equal(mask.astype(bool), expected)

    flux, _ = ch0_aperture_flux(FakeImage(), posn, radius)
    assert flux == pytest.approx(expected.sum())


@pytest.mark.parametrize("posn, radius", [
    ((20.4, 30.4), 5.9),   # fractional radius, inside the image
    ((-5.5, 30.0), 5.9),   # centre off-image, aperture just reaching pixel 0
    ((54.5, 30.0), 5.9),   # centre off-image, aperture just reaching the high x edge
])
def test_make_src_mask_fractional_radius(posn, radius):
    # The mask must hold every pixel within the radius, also when the radius
    # is not an integer.
    mask = make_src_mask((50, 60), posn, radius)
    x, y = N.mgrid[0:50, 0:60]
    expected = (x - posn[0])**2 + (y - posn[1])**2 <= radius**2
    assert expected.any()
    assert N.array_equal(mask.astype(bool), expected)


def make_isl_image(shape, posn, minpix_isl=6):
    """FakeImage with what coords_to_isl needs, for one source at posn."""
    img = FakeImage(shape)
    img.log = ""
    img.masked = False
    img.mask_arr = None
    img.minpix_isl = minpix_isl
    img.maxpix_isl = N.inf
    img.sky2pix = lambda coord: posn
    return img


def test_coords_to_isl_empty_aperture():
    # With minpix_isl = 0 an empty aperture passes the size check; it must
    # still be skipped instead of raising an IndexError.
    img = make_isl_image((50, 60), (-20.3, 30.0), minpix_isl=0)
    opts = SimpleNamespace(src_ra_dec=[(0.0, 0.0)], src_radius_pix=5.0)
    assert Op_islands().coords_to_isl(img, opts) == []


def test_coords_to_isl_bbox():
    # Fractional source position: the island bounding box must be the integer
    # bounding box of the aperture pixels, expanded by one pixel in Island.
    shape, posn, radius = (50, 60), (20.4, 30.7), 5.0
    img = make_isl_image(shape, posn)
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
