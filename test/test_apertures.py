"""Unit checks for aperture masks and fluxes near and beyond the image edges."""
import numpy as N
import pytest

from bdsf.functions import ch0_aperture_flux, make_src_mask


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
def test_ch0_aperture_flux_outside(posn):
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
