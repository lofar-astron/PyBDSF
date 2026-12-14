"""Unit tests for bdsf/functions.py."""
import numpy as N
import pytest

import bdsf.functions
from bdsf.functions import ch0_aperture_flux, make_src_mask


# Positions whose aperture (radius 5) lies entirely outside a 50 x 60 image,
# beyond each of the four edges.
OUTSIDE = [(-20.3, 30.0), (70.0, 30.0), (25.0, -20.3), (25.0, 80.0)]


@pytest.mark.parametrize("posn", OUTSIDE)
def test_make_src_mask_outside(posn):
    mask = make_src_mask((50, 60), posn, 5.0)
    assert mask.shape == (50, 60)
    assert not mask.any()


@pytest.mark.parametrize("posn", OUTSIDE)
def test_ch0_aperture_flux_outside(posn, monkeypatch, fake_image):
    # aperture_flux would also return zero for an empty aperture, so make it
    # fail to check that ch0_aperture_flux returns before calling it.
    def fail(*args, **kwargs):
        raise AssertionError("aperture_flux called for an off-image aperture")
    monkeypatch.setattr(bdsf.functions, "aperture_flux", fail)
    assert ch0_aperture_flux(fake_image(), posn, 5.0) == [0.0, 0.0]


def test_aperture_partially_outside(fake_image):
    # Centre just outside the low x edge: part of the aperture is in the image.
    posn, radius = (-2.0, 30.0), 5.0
    mask = make_src_mask((50, 60), posn, radius)
    x, y = N.mgrid[0:50, 0:60]
    expected = (x - posn[0])**2 + (y - posn[1])**2 <= radius**2
    assert N.array_equal(mask.astype(bool), expected)

    flux, _ = ch0_aperture_flux(fake_image(), posn, radius)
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
