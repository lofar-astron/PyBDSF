"""Unit tests for bdsf/spectralindex.py."""
import numpy as np
import pytest
from astropy.io import fits

import bdsf
from bdsf.spectralindex import Op_spectralindex

FWHM = np.sqrt(8 * np.log(2))
KW = dict(quiet=True, ncores=1, thresh="hard", rms_map=False, mean_map="zero")
FREQS = np.linspace(120e6, 180e6, 4)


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


def noise(shape, seed=0, scale=1e-3):
    return np.random.default_rng(seed).normal(scale=scale, size=shape)


def cube(beams, size=0.0, seed=0, shape=(60, 60)):
    """Source with spectral index -0.8 and intrinsic FWHM size."""
    return np.array([[
        noise(shape, seed + k) + gaussian(
            shape, (f / 150e6)**-0.8 * b**2 / (b**2 + size**2), 30, 30,
            np.hypot(b, size))
        for k, (f, b) in enumerate(zip(FREQS, beams))
    ]])


def test_window_average_uses_all_channels():
    freqs = np.arange(12.0)
    rms = np.ones(12)
    op = Op_spectralindex()
    _, _, freq_av, rms_av = op.windowaverage_cube(
        np.zeros((12, 3, 3), np.float32), 0.45, rms, "unity",
        [(1.0, 1.0, 0.0)] * 12, freqs, nmax_to_avg=12)
    np.testing.assert_allclose(freq_av, [2.0, 5.0, 6.0, 9.0])
    np.testing.assert_allclose(rms_av, [5**-0.5, 1, 1, 5**-0.5])

    # When two averaged groups cannot both reach rms_desired, they must not overlap.
    _, _, freq_av, rms_av = op.windowaverage_cube(
        np.zeros((12, 3, 3), np.float32), 0.38, rms, "unity",
        [(1.0, 1.0, 0.0)] * 12, freqs, nmax_to_avg=12)
    np.testing.assert_allclose(freq_av, [3.0, 9.0])
    np.testing.assert_allclose(rms_av, [7**-0.5, 5**-0.5])


def test_averaging_faint_channels(tmp_path):
    freqs = np.linspace(100e6, 210e6, 12)
    shape = (80, 80)
    data = np.array([[
        noise(shape, seed=k, scale=2e-3) + gaussian(
            shape, 18e-3 * (f / 150e6)**-0.5, 40, 40, 5.0)
        for k, f in enumerate(freqs)
    ]])
    fn = write_image(tmp_path / "faint.fits", data, fwhm=5.0, freqs=freqs)
    img = bdsf.process_image(
        fn, spectralindex_do=True, beam_sp_derive=False, specind_snr=8.0, **KW)
    assert np.isfinite(img.sources[0].spec_indx)
    assert img.sources[0].spec_indx == pytest.approx(-0.5, abs=0.35)


def test_flagged_channel(tmp_path):
    beams = [12.0, 5.0, 5.0, 5.0]
    fn = write_image(tmp_path / "cube.fits", cube(beams), freqs=FREQS)
    img = bdsf.process_image(
        fn, spectralindex_do=True, flagchan_list=[0], collapse_av=[1, 2, 3],
        fix_to_beam=True,
        beam_spectrum=[(b * 0.001, b * 0.001, 0.0) for b in beams], **KW)
    assert img.sources[0].spec_indx == pytest.approx(-0.8, abs=0.03)


def test_beam_scales_from_lowest_frequency(tmp_path):
    fn = write_image(tmp_path / "cube.fits", cube([5.0] * 4), freqs=FREQS[::-1])
    img = bdsf.process_image(fn, spectralindex_do=True, **KW)
    assert max(b[0] for b in img.beam_spectrum) == pytest.approx(0.005)


def test_error_of_each_gaussian_per_channel(tmp_path):
    shape = (120, 120)
    data = np.array([[
        noise(shape, seed=k)
        + gaussian(shape, 1.0, 60, 60, 5.0)
        + gaussian(shape, 0.2, 66, 60, 15.0)
        for k in range(4)
    ]])
    fn = write_image(tmp_path / "multi.fits", data, freqs=FREQS)
    img = bdsf.process_image(
        fn, spectralindex_do=True, beam_sp_derive=False, group_by_isl=True, **KW)
    assert len(img.gaussians) >= 2
    for g in img.gaussians:
        assert np.mean(g.specin_fluxE) == pytest.approx(g.total_fluxE * 2.0, rel=0.2)


def test_all_channels_flagged(tmp_path):
    fn = write_image(tmp_path / "allflag.fits", cube([5.0] * 4), freqs=FREQS)
    img = bdsf.process_image(
        fn, spectralindex_do=True, flagchan_list=[0, 1, 2, 3],
        flagchan_rms=False, **KW)
    assert len(img.sources) == 1
    assert np.isnan(img.sources[0].spec_indx)
    assert np.isnan(img.gaussians[0].spec_indx)
