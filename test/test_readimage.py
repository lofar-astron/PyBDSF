"""Regression tests for bdsf/readimage.py."""
import numpy as np
import pytest
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

import bdsf


def _write_sin_image(path, shape=(400, 400), cdelt=0.1, rot_deg=0.0):
    rng = np.random.default_rng(0)
    data = rng.normal(scale=1e-3, size=(1, 1, shape[0], shape[1])).astype(np.float32)
    hdr = fits.Header()
    for i, (ctype, crval, step, crpix) in enumerate((
            ("RA---SIN", 180.0, -cdelt, shape[0] / 2 + 1),
            ("DEC--SIN", 45.0, cdelt, shape[1] / 2 + 1),
            ("FREQ", 150e6, 1e6, 1),
            ("STOKES", 1, 1, 1)), 1):
        hdr[f"CTYPE{i}"], hdr[f"CRVAL{i}"], hdr[f"CDELT{i}"], hdr[f"CRPIX{i}"] = (
            ctype, crval, step, crpix
        )
    if rot_deg != 0.0:
        a = np.radians(rot_deg)
        hdr["PC1_1"], hdr["PC1_2"] = np.cos(a), -np.sin(a)
        hdr["PC2_1"], hdr["PC2_2"] = np.sin(a), np.cos(a)
    hdr["BMAJ"] = hdr["BMIN"] = 5.0 * cdelt
    hdr["BPA"], hdr["EQUINOX"] = 0.0, 2000.0
    fits.writeto(path, data.swapaxes(2, 3), hdr)
    return str(path)


@pytest.mark.parametrize("pa", [45.0, 135.0])
def test_sky_size_away_from_the_image_centre(tmp_path, pa):
    """pix2gaus and gaus2pix must measure pixel scale along PA CCW from +y."""
    fn = _write_sin_image(tmp_path / "im.fits", shape=(400, 400), cdelt=0.1)
    img = bdsf.process_image(fn, stop_at="read", quiet=True)
    x0, y0, length = 320.0, 320.0, 10.0
    dx = -np.sin(np.radians(pa)) * length / 2
    dy = np.cos(np.radians(pa)) * length / 2
    w = WCS(img.header).celestial
    ends = [SkyCoord(*w.wcs_pix2world(x0 + s * dx, y0 + s * dy, 0), unit="deg")
            for s in (-1, 1)]
    maj, _, _ = img.pix2gaus([length, 1e-3, pa], [x0, y0])
    assert maj == pytest.approx(ends[0].separation(ends[1]).deg, rel=1e-3)
    size = img.gaus2pix(img.pix2gaus([10.0, 5.0, pa], [x0, y0]), [x0, y0])
    np.testing.assert_allclose(size, [10.0, 5.0, pa], rtol=1e-2)


def test_pix2coord_rotated_off_centre(tmp_path):
    """pix2coord must measure RA/Dec scales along the true East/North directions."""
    fn = _write_sin_image(tmp_path / "rot.fits", shape=(400, 400), cdelt=0.1, rot_deg=30.0)
    img = bdsf.process_image(fn, stop_at="read", quiet=True)
    x0, y0 = 320.0, 320.0
    ra0, dec0 = img.pix2sky([x0, y0])
    w = WCS(img.header).celestial
    ra_step, dec_step = 0.05, 0.05
    p_e = np.array(w.wcs_world2pix(ra0 + ra_step / np.cos(np.radians(dec0)), dec0, 0))
    p_n = np.array(w.wcs_world2pix(ra0, dec0 + dec_step, 0))
    scale_e = ra_step / np.hypot(*(p_e - np.array([x0, y0])))
    scale_n = dec_step / np.hypot(*(p_n - np.array([x0, y0])))
    s_ra, s_dec = img.pix2coord([1.0, 1.0], [x0, y0])
    assert s_ra == pytest.approx(scale_e, rel=1e-2)
    assert s_dec == pytest.approx(scale_n, rel=1e-2)
