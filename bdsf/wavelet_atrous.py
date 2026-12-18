"""Compute a-trous wavelet transform of the gaussian residual image.

Do source extraction on this if asked.
"""
import numpy as N
from .image import *
from . import mylogger
import os
from astropy.convolution import convolve_fft
from math import log, floor, sqrt, exp
from scipy.optimize import brentq
from .const import fwsig
from copy import deepcopy as cp
from . import functions as func
import scipy.signal
from .preprocess import Op_preprocess
from .rmsimage import Op_rmsimage
from .threshold import Op_threshold
from .islands import Op_islands
from .gausfit import Op_gausfit, Gaussian
from .gaul2srl import Op_gaul2srl
from .make_residimage import Op_make_residimage
from .interface import raw_input_no_history
from . import statusbar


def _dog_halfmax_sigma(v_prev, v_curr, a_prev, a_curr):
    """Sigma of a Gaussian with the same FWHM as the central lobe of
    a_prev*G(v_prev) - a_curr*G(v_curr) (along one principal axis)."""
    f = lambda r: a_prev * exp(-r * r / (2 * v_prev)) - a_curr * exp(-r * r / (2 * v_curr))
    r_zero = sqrt(2 * log(a_prev / a_curr) * v_prev * v_curr / (v_curr - v_prev))
    rh = brentq(lambda r: f(r) - 0.5 * f(0.0), 0.0, r_zero)
    return rh / sqrt(2 * log(2))

class Op_wavelet_atrous(Op):
    """Compute a-trous wavelet transform of the gaussian residual image."""

    def __call__(self, img):
        mylog = mylogger.logging.getLogger("PyBDSF." + img.log + "Wavelet")

        if img.opts.atrous_do:
            if img.nisl == 0:
                mylog.warning("No islands found. Skipping wavelet decomposition.")
                img.completed_Ops.append('wavelet_atrous')
                return

            mylog.info("Decomposing gaussian residual image into a-trous wavelets")
            bdir = img.basedir + '/wavelet/'
            if img.opts.output_all:
                os.makedirs(bdir, exist_ok=True)
                os.makedirs(bdir + '/residual/', exist_ok=True)
                os.makedirs(bdir + '/model/', exist_ok=True)
            dobdsm = img.opts.atrous_bdsm_do
            if not dobdsm and not img.opts.output_all:
                mylog.warning("atrous_bdsm_do=False and output_all=False: wavelet decomposition "
                              "neither fits sources nor saves any image, so it has no effect on the results.")
            filter = {'tr': {'size': 3, 'vec': [1. / 4, 1. / 2, 1. / 4], 'name': 'Triangle'},
                      'b3': {'size': 5, 'vec': [1. / 16, 1. / 4, 3. / 8, 1. / 4, 1. / 16], 'name': 'B3 spline'}}

            if dobdsm:
                wchain, wopts = self.setpara_bdsm(img)

            n, m = img.ch0_arr.shape

            # Calculate residual image that results from normal (non-wavelet) Gaussian fitting
            Op_make_residimage()(img)
            resid = img.resid_gaus_arr
            if img.opts.resid_sigma_stats_do:
                rms_before = getattr(img, '_resid_gaus_rms_sigma', None)
                if rms_before is None:
                    rms_before = func.residual_rms_in_sigma(resid, img.mean_arr, img.rms_arr)
            img.model_gaus_arr = None  # To save RAM. Not used in this module; recreated at the end by Op_make_residimage

            lpf = img.opts.atrous_lpf
            if lpf not in ['b3', 'tr']:
                mylog.warning("Invalid atrous_lpf=%s. Expected 'b3' or 'tr'. Using 'b3' instead.", lpf)
                lpf = 'b3'
            jmax = img.opts.atrous_jmax
            l = len(filter[lpf]['vec'])             # length of the low-pass filter kernel

            filter_vec = N.asarray(filter[lpf]['vec'], dtype=float)
            filter_x = N.arange(len(filter_vec)) - (len(filter_vec) - 1) / 2.0
            filter_var = float(N.sum(filter_vec * filter_x**2) / N.sum(filter_vec))

            if jmax < 0 or jmax > 15:
                mylog.warning(
                    'Invalid atrous_jmax=%s. Expected 0 (automatic) or a value between 1 and 15. Determining the number of scales automatically.', jmax
                )

            if jmax < 1 or jmax > 15:                   # determine jmax
                # Use the longest side of the bounding box over all islands (not the
                # shortest one), so that elongated islands are not underestimated.
                # If it is smaller than 1/3 of the image size, use it to determine
                # jmax. Otherwise, use the image size.
                max_isl_dim = 0
                max_isl_shape = (0, 0)
                max_isl_npix = 0
                for isl in img.islands:
                    isl_dim = max(isl.image.shape)
                    if isl_dim > max_isl_dim:
                        max_isl_dim = isl_dim
                        max_isl_shape = isl.image.shape
                        max_isl_npix = int((~isl.mask_active).sum())  # pixels actually in the island
                min_size = min(max_isl_dim * 4.0, min(resid.shape))
                if min_size <= l:
                    # Too small for the formula below (it would give jmax < 1 or a
                    # math domain error); use a single scale.
                    jmax = 1
                else:
                    jmax = floor(log((min_size - l) / (l - 1) + 1) / log(2.0) + 1.0) + 1
                    if min_size * 0.55 <= (l + (l - 1) * (2 ** (jmax) - 1)):
                        jmax = jmax - 1
                if min_size < min(resid.shape):
                    mylog.info("Automatic j_max = %d is limited by the longest island (bounding box %d x %d pixels, "
                            "%d pixels in the island), not by the image size. Larger scales are not decomposed.",
                            jmax, max_isl_shape[0], max_isl_shape[1], max_isl_npix)
            img.wavelet_lpf = lpf
            img.wavelet_jmax = jmax
            mylog.info("Using " + filter[lpf]['name'] + ' filter with J_max = ' + str(jmax))

            img.atrous_gaussians = []
            img.atrous_sources = []
            img.atrous_opts = []
            img.resid_wavelets_arr = cp(img.resid_gaus_arr)

            im_old = img.resid_wavelets_arr
            total_flux = 0.0
            stop_wav = False
            # Statistics collected for each wavelet scale.
            n_gaus_per_scale = {}
            flux_per_scale = {}
            rejections_per_scale = {}

            # Treat NaN and +/-inf as masked pixels.
            pix_masked = N.where(~N.isfinite(resid))
            n_masked = pix_masked[0].size
            has_nonfinite = n_masked > 0

            if has_nonfinite:
                mylog.info(
                    "%.1f%% of pixels are non-finite (NaN or infinity). "
                    "Wavelet convolution will interpolate around these pixels; "
                    "their original locations will remain masked.",
                    100.0 * n_masked / resid.size
                )
            jmin = 1
            if img.opts.ncores is None:
                numcores = 1
            else:
                numcores = img.opts.ncores

            for j in range(jmin, jmax + 1):  # extra +1 is so we can do bdsm on cJ as well
                scale_rej = {
                    'flags': {},
                    'centre_n': 0,
                    'island_n': 0,
                }
                mylogger.userinfo(mylog, "\nWavelet scale #" + str(j))
                # Clear the largest not needed variables, since FFT needs a lot of RAM
                w = None          # wavelet image from previous scale
                wimg = None       # whole image from previous scale
                im_new = self.atrous(
                    im_old, filter[lpf]['vec'], lpf, j,
                    numcores=numcores, has_nonfinite=has_nonfinite
                )
                if has_nonfinite:
                    im_new[pix_masked] = N.nan  # Preserve the original invalid pixels.
                if img.opts.atrous_sum:
                    w = im_new
                else:
                    w = im_old - im_new
                im_old = im_new
                suffix = ('remaining' if img.opts.atrous_sum else 'w') + repr(j)
                filename = img.imagename + '.atrous.' + suffix + '.fits'
                if img.opts.output_all:
                    func.write_image_to_file('fits', filename, w, img, bdir)
                    mylog.info('%s %s' % ('Wrote ', img.imagename + '.atrous.' + suffix + '.fits'))

                # now do bdsm on each wavelet image.
                if dobdsm:
                    wopts['filename'] = filename
                    wopts['basedir'] = bdir

                    # Get the original beam in pixel coordinates.
                    # pixel_beam() returns Gaussian sigma values.
                    b1, b2, bpa = img.pixel_beam()

                    # Total variance of the a-trous filters up to scale j.
                    # Variances of successive convolutions add up:
                    # sum_{k=1..j} 4**(k-1) = (4**j - 1) / 3.
                    filter_var_total = filter_var * (4.0**j - 1.0) / 3.0
                    filter_var_prev = filter_var * (4.0**(j - 1) - 1.0) / 3.0

                    # Calculate the effective beam variance.
                    if img.opts.atrous_sum:
                        # Fitting the smoothed image c_j.
                        var1 = b1**2 + filter_var_total
                        var2 = b2**2 + filter_var_total
                    else:
                        # Fitting the band-pass image c_(j-1) - c_j, which for a point
                        # source is a difference of two Gaussians (DoG), not a Gaussian.
                        # Use the half-maximum width of the DoG central lobe.
                        var1_prev = b1**2 + filter_var_prev
                        var2_prev = b2**2 + filter_var_prev

                        var1_curr = b1**2 + filter_var_total
                        var2_curr = b2**2 + filter_var_total

                        # Peak amplitudes of unit-flux 2D Gaussians
                        a_prev = 1.0 / sqrt(var1_prev * var2_prev)
                        a_curr = 1.0 / sqrt(var1_curr * var2_curr)

                        var1 = _dog_halfmax_sigma(var1_prev, var1_curr, a_prev, a_curr) ** 2
                        var2 = _dog_halfmax_sigma(var2_prev, var2_curr, a_prev, a_curr) ** 2

                    # Effective Gaussian beam (FWHM) in pixel coordinates.
                    beam_pix = (
                        fwsig * sqrt(var1),
                        fwsig * sqrt(var2),
                        bpa
                    )

                    # Use the full support of the a-trous kernel at scale j to set
                    # the RMS box size: the noise is correlated over about this scale.
                    # The effective beam is used only for wimg.beam.
                    y1 = l + (l - 1) * (2 ** (j - 1) - 1)

                    # Determine RMS box size.
                    box = img.rms_box[0]
                    bs = max(5 * y1, box)

                    if bs > min(n, m) / 2:
                        mylog.info("Wavelet scale #%d: rms box (%d px) exceeds half of the image; "
                                      "using constant rms and mean over the whole image.", j, bs)
                        wopts['rms_map'] = False
                        wopts['mean_map'] = 'const'
                        wopts['rms_box'] = None
                    else:
                        wopts['rms_box'] = (bs, bs//3)
                        if hasattr(img, '_adapt_rms_isl_pos'):
                            bs_bright = max(5 * y1, img.rms_box_bright[0])
                            if bs_bright < bs/1.5:
                                wopts['adaptive_rms_box'] = True
                                wopts['rms_box_bright'] = (bs_bright, bs_bright//3)
                            else:
                                wopts['adaptive_rms_box'] = False
                                mylog.info("Wavelet scale #%d: adaptive_rms_box disabled "
                                           "(bright-source box %d px is not < rms box %d px / 1.5).", j, bs_bright, bs)

                    if j <= 3:
                        wopts['ini_gausfit'] = 'default'
                    else:
                        wopts['ini_gausfit'] = 'nobeam'

                    wimg = Image(wopts)
                    wimg.beam = tuple(img.pix2beam(beam_pix))
                    wimg.orig_beam = img.beam
                    wimg.pixel_beam = img.pixel_beam
                    wimg.pixel_beamarea = img.pixel_beamarea
                    wimg.log = 'Wavelet.'
                    wimg.basedir = img.basedir
                    wimg.extraparams['bbsprefix'] = suffix
                    wimg.extraparams['bbsname'] = img.imagename + '.wavelet'
                    wimg.extraparams['bbsappend'] = True
                    wimg.bbspatchnum = img.bbspatchnum
                    wimg.waveletimage = True
                    wimg.j = j
                    wimg.indir = img.indir
                    if hasattr(img, '_adapt_rms_isl_pos'):
                        wimg._adapt_rms_isl_pos = img._adapt_rms_isl_pos

                    self.init_image_simple(wimg, img, w, '.atrous.' + suffix)
                    for op in wchain:
                        op(wimg)
                        if isinstance(op, Op_islands) and img.opts.atrous_orig_isl:
                            if wimg.nisl > 0:

                                # Find islands that do not share any pixels with
                                # islands in original ch0 image.
                                good_isl = []

                                # Make original rank image boolean; rank counts from 0, with -1 being
                                # outside any island
                                orig_rankim_bool = N.array(img.pyrank + 1, dtype=bool)

                                # Multiply rank images
                                old_islands = orig_rankim_bool * (wimg.pyrank + 1) - 1
                                del orig_rankim_bool

                                # Exclude islands that don't overlap with a ch0 island.
                                valid_ids = set(old_islands.flatten())
                                del old_islands
                                for idx, wvisl in enumerate(wimg.islands):
                                    if idx in valid_ids:
                                        wvisl.valid = True
                                        good_isl.append(wvisl)
                                    else:
                                        wvisl.valid = False
                                        scale_rej['island_n'] += 1
                                del valid_ids

                                n_total_isl = len(wimg.islands)
                                wimg.islands = good_isl
                                n_rej_isl = n_total_isl - len(good_isl)
                                if n_rej_isl > 0:
                                    mylogger.userinfo(
                                        mylog,
                                        "Wavelet islands rejected",
                                        "%d of %d wavelet islands do not overlap any original island. "
                                        "These islands are excluded before Gaussian fitting because atrous_orig_isl=True, so their emission is not modelled."
                                        % (n_rej_isl, n_total_isl)
                                    )
                                wimg.nisl = len(good_isl)
                                mylogger.userinfo(mylog, "Number of islands found", '%i' % wimg.nisl)

                                # Renumber islands:
                                for wvindx, wvisl in enumerate(wimg.islands):
                                    wvisl.island_id = wvindx

                        if isinstance(op, Op_gausfit):
                            # If opts.atrous_orig_isl then exclude Gaussians outside of
                            # the original ch0 islands
                            nwvgaus = 0
                            # Collect Gaussians rejected by fitting flags.
                            # Each Gaussian is counted only once, by its exact flag value.
                            for isl in wimg.islands:
                                for g in getattr(isl, 'fgaul', []):
                                    flag = int(g.flag)
                                    scale_rej['flags'][flag] = (
                                        scale_rej['flags'].get(flag, 0) + 1
                                    )
                            if img.opts.atrous_orig_isl:
                                gaul = wimg.gaussians
                                tot_flux = 0.0

                                gaus_id = max((g.gaus_num for g in img.gaussians), default=-1)
                                for g in gaul:
                                    if not hasattr(g, 'valid'):
                                        g.valid = False
                                    if not g.valid:
                                        x = round(g.centre_pix[0])
                                        y = round(g.centre_pix[1])
                                        if 0 <= x < img.pyrank.shape[0] and 0 <= y < img.pyrank.shape[1]:
                                            isl_id = img.pyrank[x, y]
                                        else:
                                            isl_id = -1
                                        if isl_id >= 0:
                                            isl = img.islands[isl_id]
                                            gcenter = (x - isl.origin[0], y - isl.origin[1])
                                            if not isl.mask_active[gcenter]:
                                                gaus_id += 1
                                                gcp = Gaussian(img, g.parameters[:], isl.island_id, gaus_id, isl_mod=getattr(g, 'isl_mod', ''))
                                                gcp.gaus_num = gaus_id
                                                gcp.wisland_id = g.island_id
                                                gcp.jlevel = j
                                                gcp.wave_rms = g.rms
                                                gcp.wave_mean = g.mean
                                                g.valid = True
                                                isl.gaul.append(gcp)
                                                isl.ngaus += 1
                                                img.gaussians.append(gcp)
                                                img.ngaus += 1
                                                nwvgaus += 1
                                                tot_flux += gcp.total_flux
                                            else:
                                                g.valid = False
                                                g.jlevel = 0
                                        else:
                                            g.valid = False
                                            g.jlevel = 0

                                # Report wavelet Gaussians rejected by the centre filter
                                n_rej_gaus = 0
                                rej_flux = 0.0
                                for g in gaul:
                                    if not g.valid:
                                        n_rej_gaus += 1
                                        rej_flux += g.total_flux
                                scale_rej['centre_n'] = n_rej_gaus
                                if n_rej_gaus > 0:
                                    rej_msg = ("Scale #%d: %d wavelet Gaussian(s) with total flux %.3g Jy rejected "
                                               "because their centres lie outside the original islands "
                                               "(atrous_orig_isl=True). This emission is not modelled.")
                                    if abs(rej_flux) > 0.1 * abs(tot_flux):
                                        mylog.warning(rej_msg, j, n_rej_gaus, rej_flux)
                                    else:
                                        mylog.info(rej_msg, j, n_rej_gaus, rej_flux)

                                vg = []
                                for g in wimg.gaussians:
                                    if g.valid:
                                        vg.append(g)
                                wimg.gaussians = vg
                                wimg.ngaus = len(vg)
                                mylogger.userinfo(mylog, "Number of valid wavelet Gaussians", str(nwvgaus))
                            else:
                                # Keep all Gaussians and merge islands that overlap
                                tot_flux = check_islands_for_overlap(img, wimg)

                                # Now renumber the islands and adjust the rank image before going to next wavelet image
                                renumber_islands(img)

                    rejections_per_scale[j] = scale_rej
                    total_flux += tot_flux
                    flux_per_scale[j] = tot_flux
                    if img.opts.interactive and has_pl:
                        dc = '\033[34;1m'
                        nc = '\033[0m'
                        print(dc + '--> Displaying islands and rms image...' + nc)
                        if max(wimg.ch0_arr.shape) > 4096:
                            print(dc + '--> Image is large. Showing islands only.' + nc)
                            wimg.show_fit(rms_image=False, mean_image=False, ch0_image=False,
                                          ch0_islands=True, gresid_image=False, sresid_image=False,
                                          gmodel_image=False, smodel_image=False, pyramid_srcs=False)
                        else:
                            wimg.show_fit()
                        prompt = dc + "Press enter to continue or 'q' stop fitting wavelet images : " + nc
                        answ = raw_input_no_history(prompt)
                        while answ != '':
                            if answ == 'q':
                                img.wavelet_jmax = j
                                stop_wav = True
                                break
                            answ = raw_input_no_history(prompt)
                    n_gaus_per_scale[j] = len(wimg.gaussians)
                    if len(wimg.gaussians) > 0:
                        img.resid_wavelets_arr = self.subtract_wvgaus(img.opts, img.resid_wavelets_arr, wimg.gaussians, wimg.islands)
                        if img.opts.atrous_sum:
                            im_old = self.subtract_wvgaus(img.opts, im_old, wimg.gaussians, wimg.islands)
                    if stop_wav:
                        break
            if img.opts.resid_sigma_stats_do:
                rms_after = func.residual_rms_in_sigma(img.resid_wavelets_arr, img.mean_arr, img.rms_arr)
                mylogger.userinfo(mylog, "Residual RMS before / after wavelet fitting", "%.3f / %.3f σ" % (rms_before, rms_after))
                if N.isfinite(rms_before) and rms_before > 0 and N.isfinite(rms_after):
                    change = 100.0 * (rms_after / rms_before - 1.0)
                    mylogger.userinfo(mylog, "Residual RMS change after wavelet fitting  ", "%+.2f%%" % change)

            if dobdsm:
                report_wavelet_rejections(rejections_per_scale, mylog)
            pyrank = N.zeros(img.pyrank.shape, dtype=N.int32)
            for i, isl in enumerate(img.islands):
                isl.island_id = i
                for g in isl.gaul:
                    g.island_id = i
                for dg in isl.dgaul:
                    dg.island_id = i
                pyrank[tuple(isl.bbox)] += N.invert(isl.mask_active) * (i + 1)
            pyrank -= 1  # align pyrank values with island ids and set regions outside of islands to -1
            img.pyrank = pyrank

            img.total_flux_gaus += total_flux
            mylogger.userinfo(mylog, "Total flux density in model on all scales", '%.3f Jy' % img.total_flux_gaus)
            if dobdsm:
                n_wav = sum(n_gaus_per_scale.values())
                n_done = img.wavelet_jmax  # scales actually processed (smaller if stopped interactively)
                if n_wav == 0:
                    mylog.warning("Wavelet decomposition (%d scale(s)) added no Gaussians to the model, so atrous_do "
                                  "has no effect on the result. Either no significant structures were found in "
                                  "the wavelet images, or all wavelet Gaussians were rejected.", n_done)
                else:
                    scales = ', '.join('#%d: %d (%.3g Jy)' % (jj, n_gaus_per_scale[jj], flux_per_scale.get(jj, 0.0))
                                       for jj in sorted(n_gaus_per_scale))
                    mylogger.userinfo(mylog, "Gaussians added by wavelet fitting",
                                      '%d (%.3g Jy); per scale -> %s' % (n_wav, total_flux, scales))

            if img.opts.output_all:
                # Save the final low-pass (cJ) image.
                func.write_image_to_file('fits', img.imagename + '.atrous.cJ.fits',
                                        im_new, img, bdir)
                mylog.info('%s %s' % ('Wrote ', img.imagename + '.atrous.cJ.fits'))

                # Save the final residual after both standard and wavelet Gaussian fitting.
                func.write_image_to_file('fits', img.imagename + '.resid_wavelets.fits',
                                        img.resid_wavelets_arr, img, bdir + '/residual/')
                mylog.info('%s %s' % ('Wrote ', img.imagename + '.resid_wavelets.fits'))

                # Save the complete model: standard Gaussian model + wavelet Gaussian model.
                func.write_image_to_file('fits', img.imagename + '.model_wavelets.fits',
                                        (img.ch0_arr - img.resid_wavelets_arr), img, bdir + '/model/')
                mylog.info('%s %s' % ('Wrote ', img.imagename + '.model_wavelets.fits'))

                # Save the additional model contributed by wavelet Gaussian fitting only.
                func.write_image_to_file('fits', img.imagename + '.model_wavelets_component.fits',
                                        (img.resid_gaus_arr - img.resid_wavelets_arr), img, bdir + '/model/')
                mylog.info('%s %s' % ('Wrote ', img.imagename + '.model_wavelets_component.fits'))
            img.completed_Ops.append('wavelet_atrous')

    def atrous(self, image, filtvec, lpf, j, numcores=1, has_nonfinite=True):

        ff = filtvec[:]
        for i in range(1, len(filtvec)):
            ii = 1 + (2 ** (j - 1)) * (i - 1)
            ff[ii:ii] = [0] * (2 ** (j - 1) - 1)

        kern = N.outer(ff, ff)

        # Fast path: no NaNs or infinities in the original image.
        if not has_nonfinite:
            return scipy.signal.fftconvolve(image, kern, mode='same')

        # Slow path: normalized convolution with Astropy-compatible padding.
        invalid = ~N.isfinite(image)

        # Handle images containing no invalid pixels.
        if not invalid.any():
            return scipy.signal.fftconvolve(image, kern, mode='same')

        # Handle images containing no valid pixels.
        if invalid.all():
            return N.full(image.shape, N.nan, dtype=float)

        num = scipy.signal.fftconvolve(N.where(invalid, 0.0, image), kern, mode='same')
        wt = 1.0 - scipy.signal.fftconvolve(invalid.astype(image.dtype), kern, mode='same')

        with N.errstate(divide='ignore', invalid='ignore'):
            im_new = num / wt

        return im_new

    def setpara_bdsm(self, img):
        chain = [Op_preprocess, Op_rmsimage(), Op_threshold(), Op_islands(),
                 Op_gausfit(), Op_gaul2srl(), Op_make_residimage()]

        opts = {'thresh': 'hard'}
        opts['thresh_pix'] = img.thresh_pix
        opts['kappa_clip'] = 3.0
        opts['rms_map'] = img.opts.rms_map
        opts['mean_map'] = img.opts.mean_map
        opts['thresh_isl'] = img.opts.thresh_isl
        opts['minpix_isl'] = 6
        opts['savefits_rmsim'] = False
        opts['savefits_meanim'] = False
        opts['savefits_rankim'] = False
        opts['savefits_normim'] = False
        opts['polarisation_do'] = False
        opts['aperture'] = None
        opts['group_by_isl'] = img.opts.group_by_isl
        opts['quiet'] = img.opts.quiet
        opts['ncores'] = img.opts.ncores

        opts['flag_smallsrc'] = False
        opts['flag_minsnr'] = 0.2
        opts['flag_maxsnr'] = 1.2
        opts['flag_maxsize_isl'] = 2.5
        opts['flag_bordersize'] = 0
        opts['flag_maxsize_bm'] = 50.0
        opts['flag_minsize_bm'] = 0.2
        opts['flag_maxsize_fwhm'] = 0.5
        opts['bbs_patches'] = img.opts.bbs_patches
        opts['filename'] = ''
        opts['output_all'] = img.opts.output_all
        opts['verbose_fitting'] = img.opts.verbose_fitting
        opts['split_isl'] = False
        opts['peak_fit'] = True
        opts['peak_maxsize'] = 30.0
        opts['detection_image'] = ''

        ops = []
        for op in chain:
            if isinstance(op, type):
                ops.append(op())
            else:
                ops.append(op)

        return ops, opts

    def init_image_simple(self, wimg, img, w, name):
        wimg.ch0_arr = w
        wimg.ch0_Q_arr = None
        wimg.ch0_U_arr = None
        wimg.ch0_V_arr = None
        wimg.wcs_obj = img.wcs_obj
        wimg.parentname = img.filename
        wimg.filename = img.filename + name
        wimg.imagename = img.imagename + name + '.pybdsf'
        wimg.pix2sky = img.pix2sky
        wimg.sky2pix = img.sky2pix
        wimg.pix2beam = img.pix2beam
        wimg.beam2pix = img.beam2pix
        wimg.pix2gaus = img.pix2gaus
        wimg.gaus2pix = img.gaus2pix
        wimg.pix2coord = img.pix2coord
        wimg.masked = img.masked
        wimg.mask_arr = img.mask_arr
        wimg.do_cache = img.do_cache
        wimg.tempdir = img.tempdir
        wimg.shape = img.shape
        wimg.header = img.header
        wimg.frequency = img.frequency
        wimg.equinox = img.equinox
        wimg.use_io = 'fits'

    def subtract_wvgaus(self, opts, residim, gaussians, islands):

        dummy = Op_make_residimage()
        shape = residim.shape
        thresh = opts.fittedimage_clip

        for g in gaussians:
            if g.valid:
                C1, C2 = g.centre_pix
                if hasattr(g, 'wisland_id'):
                    isl = islands[g.wisland_id]
                else:
                    isl = islands[g.island_id]
                b = Op_make_residimage.find_bbox(dummy, thresh * isl.rms, g)
                bbox = N.s_[max(0, int(C1 - b)):min(shape[0], int(C1 + b + 1)),
                            max(0, int(C2 - b)):min(shape[1], int(C2 + b + 1))]
                x_ax, y_ax = N.mgrid[bbox]
                ffimg = func.gaussian_fcn(g, x_ax, y_ax)
                residim[bbox] = residim[bbox] - ffimg

        return residim


def report_wavelet_rejections(rejections_per_scale, mylog):
    """Report wavelet Gaussians and islands rejected at each scale."""

    lines = []
    totals = {
        'fit_n': 0,
        'centre_n': 0,
        'island_n': 0,
    }
    for j, r in sorted(rejections_per_scale.items()):
        parts = []

        # Gaussians rejected by fitting flags
        flag_counts = r['flags']
        n_fit = sum(flag_counts.values())
        invalid_count = flag_counts.get(-1, 0)
        normal_flags = ', '.join(
            '%d:%d' % (flag, count)
            for flag, count in sorted(flag_counts.items())
            if flag != -1
        )

        flag_parts = []
        if invalid_count:
            flag_parts.append('invalid: %d' % invalid_count)

        if normal_flags:
            flag_parts.append('flags: %s' % normal_flags)

        parts.append('fit flags: %d G [%s]' % (n_fit, '; '.join(flag_parts)))

        # Gaussians rejected by atrous_orig_isl centre filter
        if r['centre_n']:
            parts.append('orig_isl: %d G' % r['centre_n'])

        # Islands rejected before Gaussian fitting
        if r['island_n']:
            parts.append('rejected islands: %d' % r['island_n'])

        if parts:
            lines.append('  Scale #%d: %s' % (j, '; '.join(parts)))

        totals['fit_n'] += n_fit
        totals['centre_n'] += r['centre_n']
        totals['island_n'] += r['island_n']

    # Do not print an empty summary
    if not lines:
        return

    lines.append(
        '  Total: fit flags: %d G; orig_isl: %d G; rejected islands: %d'
        % (
            totals['fit_n'],
            totals['centre_n'],
            totals['island_n']
        )
    )

    mylogger.userinfo(mylog, 'Wavelet rejection summary', '\n' + '\n'.join(lines))

def rebase_bbox(box, minv):
    # return a new bounding box tuple where minv is subtracted from
    # all the co-ordinate values
    nbox = []
    for i, sl in enumerate(box):
        nbox.append(slice(sl.start-minv[i], sl.stop-minv[i], None))
    return tuple(nbox)


def merge_bbox(box1, box2):
    # For two bounding box tuples find the minimal n-dimensional space
    # that encompasses both structures and make new bounding boxes in
    # this co-ordinate system
    minv = []
    maxv = []
    for sl1, sl2 in zip(box1, box2):
        minv.append(min(sl1.start, sl2.start))
        maxv.append(max(sl1.stop, sl2.stop))
    nbox1 = rebase_bbox(box1, minv)
    nbox2 = rebase_bbox(box2, minv)
    dims = [y-x for x, y in zip(minv, maxv)]
    fullbox = [slice(x, y, None) for x, y in zip(minv, maxv)]
    return dims, nbox1, nbox2, N.array(minv), fullbox


def merge_islands(img, isl1, isl2):
    """Merge two islands into one

    Final island has island_id of isl1. The Gaussians from isl2 are appended
    those in the isl1 list, with numbering starting from the last number in
    img.gaussians (which is also updated with the isl2 Gaussians).

    The merged island replaces isl1 in img.
    """
    from .islands import Island
    import scipy.ndimage as nd

    shape, nbox1, nbox2, origin, fullbox = merge_bbox(isl1.bbox, isl2.bbox)
    mask1 = N.zeros(shape, dtype=bool)
    mask1[nbox1] = ~isl1.mask_active
    mask2 = N.zeros(shape, dtype=bool)
    mask2[nbox2] = ~isl2.mask_active
    overlap_mask = N.logical_and(mask1, mask2)
    if N.any(overlap_mask):
        full_mask = N.logical_or(mask1, mask2)
        image = img.ch0_arr
        mask = img.mask_arr
        rms = img.rms_arr
        mean = img.mean_arr
        rank = len(image.shape)
        connectivity = nd.generate_binary_structure(rank, rank)
        labels, count = nd.label(full_mask, connectivity)
        slices = nd.find_objects(labels)
        bbox = slices[0]
        new_bbox = rebase_bbox(bbox, -origin)
        idx = isl1.island_id
        # labels array passed to Island must be capable of being
        # indexed by new bounding box, so convert. Do the subtraction
        # first to avoid an expensive operation over the whole array
        labels = labels-1+idx
        new_labels = N.zeros(image.shape)
        new_labels[tuple(fullbox)] = labels
        beamarea = img.pixel_beamarea()
        merged_isl = Island(image, mask, mean, rms, new_labels, new_bbox, idx, beamarea)

        # Add all the Gaussians to the merged island
        merged_isl.gaul = isl1.gaul
        merged_isl.dgaul = isl1.dgaul
        copy_gaussians(img, merged_isl, isl2)
        img.islands[idx] = merged_isl


def copy_gaussians(img, isl1, isl2):
    """Copies Gaussians from isl2 to isl1

    img.gaussians is also updated
    """
    gaus_id = max((g.gaus_num for g in img.gaussians), default=-1)
    for g in isl2.gaul:
        gaus_id += 1
        gcp = Gaussian(img, g.parameters[:], isl1.island_id, gaus_id, isl_mod=getattr(g, 'isl_mod', ''))
        gcp.gaus_num = gaus_id
        gcp.jlevel = g.jlevel
        if g.jlevel > 0:
            # Preserve the original wavelet rms and mean values.
            # A Gaussian may have already been copied to the original image,
            # where g.rms and g.mean refer to the original image statistics.
            gcp.wave_rms = getattr(g, 'wave_rms', g.rms)
            gcp.wave_mean = getattr(g, 'wave_mean', g.mean)
        else:
            gcp.wave_rms = 0.0
            gcp.wave_mean = 0.0

        isl1.gaul.append(gcp)
        img.ngaus += 1
        img.gaussians.append(gcp)


def renumber_islands(img):
    """Renumbers island_ids (after, e.g., removing one)

    Also renumbers the pyrank image.
    """
    pyrank = N.zeros(img.pyrank.shape, dtype=N.int32)
    for i, isl in enumerate(img.islands):
        isl.island_id = i
        for g in isl.gaul:
            g.island_id = i
        for dg in isl.dgaul:
            dg.island_id = i
        pyrank[tuple(isl.bbox)] += N.invert(isl.mask_active) * (i + 1)
    pyrank -= 1  # align pyrank values with island ids and set regions outside of islands to -1
    img.pyrank = pyrank
    gaussian_list = [g for isl in img.islands for g in isl.gaul]
    img.gaussians = gaussian_list
    img.ngaus = len(gaussian_list)


def check_islands_for_overlap(img, wimg):
    """Checks for overlaps between img and wimg islands"""

    # Removed check and import of numexpr
    
    tot_flux = 0.0
    bar = statusbar.StatusBar('Checking islands for overlap ............ : ', 0, len(wimg.islands))

    # Make masks for regions that have islands
    wpp = wimg.pyrank+1  # does not change, store for later
    wav_rankim_bool = wpp > 0  # boolean
    orig_rankim_bool = img.pyrank > -1

    # Make "images" of island ids for overlaping regions
    # Removed pre-allocation of global orig_islands matrix
    # The original code initialized a global array: orig_islands = wav_rankim_bool * (img.pyrank + 1) - 1
    # covering the entire sky. The sub-matrix is now computed dynamically on demand only for the active bbox

    if not img.opts.quiet:
        bar.start()
        
    for idx, wvisl in enumerate(wimg.islands):
        if len(wvisl.gaul) > 0:
            
            # Cached bounding box tuple
            # Casting tuple(wvisl.bbox) repeatedly within the loop introduced call overhead
            # Now we store it in a local variable
            bbox = tuple(wvisl.bbox)

            # Get unique island IDs. If an island overlaps with one
            # in the original ch0 image, merge them together. If not,
            # add the island as a new one.
            wav_islands = orig_rankim_bool[bbox] * wpp[bbox] - 1
            wav_ids = N.unique(wav_islands)  # saves conversion to set and back
            
            for wvg in wvisl.gaul:
                tot_flux += wvg.total_flux
                wvg.valid = True

            if idx in wav_ids:
                # Localized generation of orig_islands
                # Instead of indexing a pre-allocated global array, generate the same data subset
                # dynamically using localized bounding box slices bbox (keeps operations inside CPU cache)
                orig_islands_local = wav_rankim_bool[bbox] * (img.pyrank[bbox] + 1) - 1
                orig_idx = N.unique(orig_islands_local[wav_islands == idx])
                
                if len(orig_idx) == 1:
                    merge_islands(img, img.islands[orig_idx[0]], wvisl)
                    # Update pyrank and orig_rankim_bool slices for the expanded island
                    m_isl = img.islands[orig_idx[0]]
                    img.pyrank[tuple(m_isl.bbox)][~m_isl.mask_active] = m_isl.island_id
                    orig_rankim_bool[tuple(m_isl.bbox)][~m_isl.mask_active] = True
                else:
                    merge_islands(img, img.islands[orig_idx[0]], wvisl)
                    for oidx in orig_idx[1:]:
                        merge_islands(img, img.islands[orig_idx[0]], img.islands[oidx])
                    
                    img.islands = [x for x in img.islands if x.island_id not in orig_idx[1:]]
                    img.nisl = len(img.islands)
                    
                    # Inlining of renumber_islands
                    # Replaced the renumber_islands(img) call. The original function initialized a global matrix
                    # of zeros and iteratively processed inverted mask additions. Now we pre-fill a matrix
                    # with -1 using N.full and utilize NumPy mask indexing (~isl.mask_active) to overwrite 
                    # the state
                    pyrank = N.full(img.pyrank.shape, -1, dtype=N.int32)
                    for i, isl in enumerate(img.islands):
                        isl.island_id = i
                        for g in isl.gaul:
                            g.island_id = i
                        for dg in isl.dgaul:
                            dg.island_id = i
                        pyrank[tuple(isl.bbox)][~isl.mask_active] = i
                    img.pyrank = pyrank
                    
                    # Refresh boolean map after full pyrank rebuild
                    orig_rankim_bool = img.pyrank > -1
                    
                    # Regenerate the global gaussian list to keep gaus_num and island_id properly synchronized
                    img.gaussians = [g for isl in img.islands for g in isl.gaul]
                    img.ngaus = len(img.gaussians)
                    
                # Recalculate the overlap images, since the islands have changed
                # Removed global array recalculation block
                # Originally, the code recalculated the global array from scratch
                # The current approach relies on local slices img.pyrank[bbox]
                
            else:
                isl_id = img.islands[-1].island_id + 1
                # Applied cached bbox tuple to attribute slices
                # Utilizing the cached bbox variable when pulling slices for: image, mean, and rms arrays
                # avoids calling tuple() multiple times
                new_isl = wvisl.copy(img.pixel_beamarea(), image=img.ch0_arr[bbox],
                                     mean=img.mean_arr[bbox],
                                     rms=img.rms_arr[bbox])
                new_isl.gaul = []
                new_isl.dgaul = []
                new_isl.island_id = isl_id
                img.islands.append(new_isl)
                img.nisl = len(img.islands)
                copy_gaussians(img, new_isl, wvisl)

                # Update pyrank and orig_rankim_bool for the newly added island
                img.pyrank[bbox][~new_isl.mask_active] = isl_id
                orig_rankim_bool[bbox][~new_isl.mask_active] = True

        if not img.opts.quiet:
            bar.increment()
            
    if not img.opts.quiet:
        bar.stop()

    return tot_flux
