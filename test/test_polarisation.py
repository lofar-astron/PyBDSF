"""Unit tests for bdsf/polarisation.py and single-channel Stokes collapse."""
import numpy as np
import pytest
from astropy.io import fits

import bdsf

FWHM = np.sqrt(8 * np.log(2))
KW = dict(quiet=True, ncores=1, thresh="hard", rms_map=False, mean_map="zero")
SHAPE = (120, 120)
STOKES = (1.0, 0.2, -0.1, 0.05)


def gaussian(shape, amp, x0, y0, fwhm):
    x, y = np.mgrid[:shape[0], :shape[1]]
    return amp * np.exp(-0.5 * FWHM**2 * ((x - x0)**2 + (y - y0)**2) / fwhm**2)


def write_image(path, data, fwhm=5.0, freqs=(150e6,), cdelt=0.001):
    """Write data[pol, chan, x, y] to a FITS file."""
    data = np.asarray(data, dtype=np.float32)
    hdr = fits.Header()
    dfreq = freqs[1] - freqs[0] if len(freqs) > 1 else 1e6
    for i, (ctype, crval, step, crpix) in enumerate((
            ("RA---SIN", 180.0, -cdelt, data.shape[2] / 2 + 1),
            ("DEC--SIN", 45.0, cdelt, data.shape[3] / 2 + 1),
            ("FREQ", freqs[0], dfreq, 1),
            ("STOKES", 1, 1, 1)), 1):
        hdr[f"CTYPE{i}"], hdr[f"CRVAL{i}"] = ctype, crval
        hdr[f"CDELT{i}"], hdr[f"CRPIX{i}"] = step, crpix
    hdr["BMAJ"] = hdr["BMIN"] = fwhm * cdelt
    hdr["BPA"], hdr["EQUINOX"] = 0.0, 2000.0
    fits.writeto(path, data.swapaxes(2, 3), hdr)
    return str(path)


def noise(shape, seed=0):
    return np.random.default_rng(seed).normal(scale=1e-3, size=shape)


def test_single_channel_mode(tmp_path):
    d = [[a * gaussian(SHAPE, 1.0, 60, 60, 5.0) + noise(SHAPE, 3 * k + c)
          for c in range(3)] for k, a in enumerate(STOKES)]
    fn = write_image(tmp_path / "im.fits", d, freqs=(140e6, 150e6, 160e6))
    src = bdsf.process_image(
        fn, polarisation_do=True, pi_fit=False, collapse_mode="single", **KW
    ).sources[0]
    np.testing.assert_allclose(
        [src.total_flux, src.total_flux_Q, src.total_flux_U, src.total_flux_V],
        STOKES, atol=0.02)


def test_error_of_each_gaussian(tmp_path):
    d = [[a * (gaussian(SHAPE, 1.0, 60, 60, 5.0)
               + gaussian(SHAPE, 0.2, 66, 60, 15.0)) + noise(SHAPE, k)]
         for k, a in enumerate(STOKES)]
    img = bdsf.process_image(
        write_image(tmp_path / "im.fits", d),
        polarisation_do=True, pi_fit=False, group_by_isl=True, **KW)
    assert len(img.gaussians) >= 2
    for g in img.gaussians:
        assert g.total_fluxE_Q == pytest.approx(g.total_fluxE, rel=0.2)


def test_errors_next_to_blanked_pixels(tmp_path):
    d = np.array([[a * gaussian(SHAPE, 0.1, 60, 60, 5.0) + noise(SHAPE, k)]
                  for k, a in enumerate(STOKES)])
    d[:, :, :56] = np.nan
    kw = dict(KW, rms_map=True, rms_box=(30, 10))
    src = bdsf.process_image(
        write_image(tmp_path / "im.fits", d),
        polarisation_do=True, pi_fit=False, **kw).sources[0]
    assert np.isfinite(src.total_fluxE_Q) and src.lpol_fraction > 0.1


def test_island_ids_of_pi_sources(tmp_path):
    d = np.array([[noise(SHAPE, k)] for k in range(4)])
    x, y = np.mgrid[:SHAPE[0], :SHAPE[1]]
    u = ((x - 45) + (y - 45)) / np.sqrt(2)
    v = (-(x - 45) + (y - 45)) / np.sqrt(2)
    d[0, 0] += 0.1 * np.exp(-0.5 * FWHM**2 * ((u / 30.0)**2 + (v / 5.0)**2))
    d[0, 0] += gaussian(SHAPE, 0.1, 35, 55, 5.0)
    d[1, 0] += gaussian(SHAPE, 0.1, 95, 95, 5.0)
    kw = dict(KW, mean_map="default")
    img = bdsf.process_image(
        write_image(tmp_path / "im.fits", d), polarisation_do=True, **kw)
    assert len(img.sources) == 3
    for src in img.sources:
        assert src in img.islands[src.island_id].sources
        assert src.gaussians[0].island_id == src.island_id
    mask = np.zeros(SHAPE, dtype=bool)
    for isl in img.islands:
        mask[tuple(isl.bbox)] |= ~isl.mask_active
    assert (img.pyrank > -1).sum() == mask.sum()
