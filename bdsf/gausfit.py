"""Module gausfit.

This module does multi-gaussian fits for all detected islands.
At the moment fitting algorithm is quite simple -- we just add
gaussians one-by-one as long as there are pixels with emission
in the image, and do post-fitting flagging of the extracted
gaussians.

The fitting itself is implemented by the means of MGFunction
class and a number of fitter routines in _cbdsm module.
MGFunction class implements multi-gaussian function and
provides all functionality required by the specific fitters.
"""

from .image import *
from . import mylogger
from . import statusbar
import scipy.ndimage as nd
from . import multi_proc as mp
import itertools
from . import functions as func
from .const import fwsig


def _update_subisland_fit_stats(island, active_pixels, mean_map, rms_map):
    """Refresh fit statistics after assigning a split island mask."""

    valid = active_pixels & N.isfinite(mean_map) & N.isfinite(rms_map)

    island.mask_active = ~active_pixels
    island.mask_noisy = island.mask_active.copy()
    island.size_active = int(N.count_nonzero(active_pixels))
    island.max_value = float(N.nanmax(island.image[active_pixels]))
    island.mean = float(N.mean(mean_map[valid]))
    island.rms = float(N.mean(rms_map[valid]))
    island.islmean = island.mean


def _can_fit_gaussian_shape(mask):
    """Check whether the active pixels of `mask` can constrain a Gaussian shape.

    The logarithm of an elliptical Gaussian is a quadratic in the pixel
    coordinates,

        ln I = a + b*x + c*y + d*x**2 + e*x*y + f*y**2,

    whose six coefficients fix the peak, position and shape. They can only
    be determined if the six terms [1, x, y, x**2, x*y, y**2], evaluated on
    the active pixels, are linearly independent (rank 6). Otherwise some
    combination of the terms is zero on every active pixel: adding any
    amount of it changes the model only outside the island, so the data
    cannot constrain it and the fitter stops at an arbitrary, often
    platform-dependent, shape.

    This happens whenever all active pixels lie on a conic, for example:
      - a strip only 1 or 2 pixels wide: x takes at most two values, so
        x**2 = p + q*x on those pixels and the width across the strip is
        free, however long the strip is;
      - a diagonal line: x**2, x*y and y**2 are the same column;
      - a plus or L shape: (x - x0)*(y - y0) = 0 on every pixel, so the x*y
        term is free.

    The number of active pixels alone is therefore not a sufficient test:
    islands with many pixels can be degenerate, while 6 well-placed pixels
    (e.g. a staircase over three rows) are not.

    Parameters:
    mask : 2D boolean array, True for masked (inactive) pixels

    Returns True if all six Gaussian parameters can be fitted.
    """
    x, y = N.nonzero(~mask)

    # Cheap early exits for the most common degenerate islands: fewer pixels
    # than parameters, or fewer than three distinct rows or columns, in which
    # case the curvature along that axis cannot be measured. This also
    # guarantees that ptp(x) and ptp(y) are non-zero below.
    if x.size < 6 or N.ptp(x) < 2 or N.ptp(y) < 2:
        return False

    # Rescale the coordinates to [0, 1], so that the relative tolerance below
    # does not depend on the island size or position.
    x = (x - x.min()) / N.ptp(x)
    y = (y - y.min()) / N.ptp(y)
    terms = N.column_stack((N.ones_like(x), x, y, x*x, x*y, y*y))

    # The (npix x 6) matrix `terms` has rank 6 if and only if the 6x6 matrix
    # terms.T @ terms is non-singular. Testing its smallest eigenvalue is much
    # cheaper than an SVD of `terms` for large islands.
    gram = terms.T @ terms
    eig = N.linalg.eigvalsh(gram)  # ascending order
    return eig[0] > 1e-10 * eig[-1]


def _fit_beam(mask, beam, true_beam, fix_to_beam):
    """Return the (beam, g3_only) pair to fit with on `mask`.

    Islands whose active pixels cannot constrain a Gaussian shape are fitted
    as with fix_to_beam, but with the true beam rather than the widened
    initial guess `beam`.
    """
    if fix_to_beam or _can_fit_gaussian_shape(mask):
        return beam, fix_to_beam
    return true_beam, True


class Op_gausfit(Op):
    """Fit a number of 2D gaussians to each island.

    The results of the fitting are stored in the Island
    structure itself as a list of Gaussian objects (gaul) and a
    list of flagged gaussians (fgaul).

    Prerequisites: module islands should be run first.
    """
    def _estimate_island_dispatch_cost(self, isl, img, opts, peak_size, maxsize):
        """Estimate a stable, cheap dispatch weight for one island.

        Keep this model intentionally conservative: prefer low-cost,
        cross-dataset features that are already available before fitting.
        """
        size_active = float(max(1, getattr(isl, 'size_active', 1)))
        beamarea = img.pixel_beamarea()
        size_beams = size_active/beamarea*2.0 if beamarea else size_active

        shape = tuple(getattr(isl, 'shape', (0, 0)))
        if len(shape) < 2:
            shape = (0, 0)
        bbox_area = int(shape[0] * shape[1]) if shape[0] > 0 and shape[1] > 0 else int(size_active)
        short_axis = float(min(shape)) if min(shape) > 0 else 1.0
        aspect_ratio = float(max(shape))/short_axis if max(shape) > 0 else 1.0

        isl_rms = float(getattr(isl, 'rms', 0.0) or 0.0)
        isl_mean = float(getattr(isl, 'islmean', 0.0) or 0.0)
        max_value = float(getattr(isl, 'max_value', 0.0) or 0.0)
        snr_proxy = 0.0 if isl_rms <= 0.0 else max(0.0, (max_value - isl_mean)/isl_rms)

        predict_iterative = bool(opts.peak_fit and size_beams > peak_size)
        predict_split = bool(opts.split_isl and size_beams > maxsize)

        weight = size_active

        # Sparse islands with a large bounding box tend to be costlier than
        # compact ones with the same number of active pixels.
        weight += max(0.0, bbox_area - size_active) * 0.15

        # Large-island branches dominate the long tail, so bias the scheduler
        # toward spreading them out without trying to model the exact cost.
        if predict_iterative:
            weight *= 4.0
        if predict_split:
            weight *= 3.0
        if predict_iterative and size_beams > 4.0*peak_size:
            weight *= 1.5
        if predict_split and size_beams > 2.0*maxsize:
            weight *= 1.5

        # Mild shape/signal penalties help separate obviously pathological
        # islands without overfitting the model to a single dataset.
        if aspect_ratio > 4.0:
            weight *= 1.1
        if snr_proxy > 50.0:
            weight *= 1.1

        return int(max(1.0, round(weight)))

    def __call__(self, img):

        mylog = mylogger.logging.getLogger("PyBDSF."+img.log+"Gausfit")
        if len(img.islands) == 0:
            img.gaussians = []
            img.ngaus = 0
            img.total_flux_gaus = 0.0
            img.completed_Ops.append('gausfit')
            return img

        large_npix = 2000
        large = [(isl.island_id, isl.size_active) for isl in img.islands
                 if isl.size_active > large_npix]
        if large:
            large.sort(key=lambda t: -t[1])
            mylog.warning('%i of %i islands have more than %i pixels; fitting them '
                          'may take a while (largest: island %s, %i pixels).'
                          % (len(large), len(img.islands), large_npix,
                             large[0][0], large[0][1]))

        bar = statusbar.StatusBar('Fitting islands with Gaussians .......... : ',
                                  0, img.nisl)
        opts = img.opts
        if not opts.quiet and not opts.verbose_fitting:
            bar.start()
        min_maxsize = 50.0
        maxsize = opts.splitisl_maxsize
        min_peak_size = 30.0
        peak_size = opts.peak_maxsize
        if maxsize < min_maxsize:
            maxsize = min_maxsize
            opts.splitisl_maxsize = min_maxsize
        if peak_size < min_peak_size:
            peak_size = min_peak_size
            opts.peak_maxsize = min_peak_size

        # Set up multiproccessing. First create a simple copy of the Image
        # object that contains the minimal data needed.
        opts_dict = opts.to_dict()
        img_simple = Image(opts_dict)
        img_simple.pixel_beamarea = img.pixel_beamarea
        img_simple.pixel_beam = img.pixel_beam
        img_simple.thresh_pix = img.thresh_pix
        img_simple.minpix_isl = img.minpix_isl
        img_simple.clipped_mean = img.clipped_mean
        img_simple.beam2pix = img.beam2pix
        img_simple.beam = img.beam
        # Workers use fork, so these map references are shared read only while
        # allowing split islands to calculate their own local fit statistics.
        img_simple.mean_arr = img.mean_arr
        img_simple.rms_arr = img.rms_arr

        # Use a cheap heuristic weight so heavy islands are spread more evenly
        # across workers without needing a precise runtime model.
        weights = []
        for isl in img.islands:
            weight = self._estimate_island_dispatch_cost(isl, img, opts, peak_size,
                                                         maxsize)
            weights.append(weight)

        # Now call the parallel mapping function. Returns a list of
        # [gaul, fgaul] for each island.  If ncores is 1, use the
        # standard Python map function -- this helps with debugging in
        # some circumstances
        if opts.ncores == 1:
            gaus_list = map(func.eval_func_tuple,
                            zip(itertools.repeat(self.process_island),
                                img.islands, itertools.repeat(img_simple),
                                itertools.repeat(opts)))
        else:
            gaus_list = mp.parallel_map(func.eval_func_tuple,
                                        zip(itertools.repeat(self.process_island),
                                            img.islands, itertools.repeat(img_simple),
                                            itertools.repeat(opts)),
                                        numcores=opts.ncores, bar=bar, weights=weights)
        gaus_list = list(gaus_list)

        for isl in img.islands:
            # Now convert gaussians into Gaussian objects and store
            idx = isl.island_id
            gaul = gaus_list[idx][0]
            fgaul = gaus_list[idx][1]
            gaul_mod = gaus_list[idx][2]
            dgaul = []
            gaul = [Gaussian(img, par, idx, gidx, isl_mod=mod)
                    for (gidx, (par, mod)) in enumerate(zip(gaul, gaul_mod))]

            if len(gaul) == 0:
                # No good Gaussians were fit. In this case, make a dummy
                # Gaussian located at the island center so
                # that the source may still be included in output catalogs.
                # These dummy Gaussians all have an ID of -1. They do not
                # appear in any of the source or island Gaussian lists except
                # the island dgaul list.
                if opts.src_ra_dec is not None:
                    # Center the dummy Gaussian on the user-specified source position
                    posn_isl = (int(isl.shape[0]/2.0), int(isl.shape[1]/2.0))
                    posn_img = (int(isl.shape[0]/2.0 + isl.origin[0]), int(isl.shape[1]/2.0 + isl.origin[1]))
                    par = [isl.image[posn_isl], posn_img[0], posn_img[1], 0.0, 0.0, 0.0]
                else:
                    # Center the dummy Gaussian on the maximum pixel
                    posn = N.unravel_index(N.argmax(isl.image*~isl.mask_active), isl.shape) + N.array(isl.origin)
                    par = [isl.max_value, posn[0], posn[1], 0.0, 0.0, 0.0]
                dgaul = [Gaussian(img, par, idx, -1)]

            # Now make the list of flagged Gaussians, if any
            start_fgidx = len(gaul)
            fgaul = [Gaussian(img, par, idx, start_fgidx + gidx2, flag)
                     for (gidx2, (flag, par)) in enumerate(fgaul)]

            isl.gaul = gaul
            isl.fgaul = fgaul
            isl.dgaul = dgaul

        gaussian_list = [g for isl in img.islands for g in isl.gaul]
        img.gaussians = gaussian_list

        if any(g.isl_mod for g in img.gaussians):
            mylogger.userinfo(
                mylog,
                "One or more islands were resized before Gaussian fitting succeeded. ",
                "The effective sigma threshold may differ from the requested "
                 f"{opts.thresh_isl:g} sigma; see column 'Isl_mod' in the output catalog"
            )

        # Put in the serial number of the gaussians for the whole image
        n = 0
        nn = 0
        tot_flux = 0.0
        for isl in img.islands:
            m = 0
            for g in isl.gaul:
                n += 1
                m += 1
                g.gaus_num = n - 1
                tot_flux += g.total_flux
            for dg in isl.dgaul:
                nn -= 1
                dg.gaus_num = nn

            isl.ngaus = m
        img.ngaus = n
        img.total_flux_gaus = tot_flux

        mylogger.userinfo(mylog, "Total number of Gaussians fit to image",
                          str(n))
        if not img._pi and not img.waveletimage:
            mylogger.userinfo(mylog, "Total flux density in model", '%.3f Jy' %
                              tot_flux)

        # Check if model flux is very different from sum of flux in image
        if img.ch0_sum_jy > 0 and not img._pi:
            if img.total_flux_gaus/img.ch0_sum_jy < 0.5 or \
                    img.total_flux_gaus/img.ch0_sum_jy > 2.0:
                mylog.warn('Total flux density in model is %0.2f times sum of pixels '
                           'in input image. Large residuals may remain.' %
                           (img.total_flux_gaus/img.ch0_sum_jy,))

        # Check if there are many Gaussians with deconvolved size of 0 in one
        # axis but not in the other. Don't bother to do this for wavelet images.
        fraction_1d = self.check_for_1d_gaussians(img)
        if fraction_1d > 0.5 and img.beam is not None and not img.waveletimage:
            mylog.warn("After deconvolution, more than 50% of Gaussians are "
                       "1-D. Unless you're fitting an extended source, "
                       "beam may be incorrect.")

        img.completed_Ops.append('gausfit')
        return img

    def process_island(self, isl, img, opts=None):
        """Processes a single island.

        Returns a list of the best-fit Gaussians and flagged Gaussians.
        """

        if opts is None:
            opts = img.opts
        iter_ngmax = 10
        maxsize = opts.splitisl_maxsize
        min_peak_size = 30.0
        min_maxsize = 50.0
        peak_size = opts.peak_maxsize
        if maxsize < min_maxsize:
            maxsize = min_maxsize
            opts.splitisl_maxsize = min_maxsize
        if peak_size < min_peak_size:
            peak_size = min_peak_size
            opts.peak_maxsize = min_peak_size

        size = isl.size_active/img.pixel_beamarea()*2.0   # 2.0 roughly corrects for thresh_isl
        if opts.verbose_fitting:
            print("Fitting isl #", isl.island_id, '; # pix = ', N.sum(~isl.mask_active), '; size = ', size)

        if size > maxsize:
            tosplit = func.isl_tosplit(isl, opts) if opts.split_isl else None
            if tosplit is not None and tosplit[0] > 0:
                n_subisl, sub_labels = tosplit[1], tosplit[2]
                gaul = []
                fgaul = []
                gaul_mod = []
                if opts.verbose_fitting:
                    print('SPLITTING ISLAND INTO ', n_subisl, ' PARTS FOR ISLAND ', isl.island_id)
                for i_sub in range(n_subisl):
                    islcp = isl.copy(img.pixel_beamarea())
                    active_pixels = sub_labels == i_sub+1
                    mean_map = img.mean_arr[tuple(islcp.bbox)]
                    rms_map = img.rms_arr[tuple(islcp.bbox)]
                    _update_subisland_fit_stats(islcp, active_pixels, mean_map, rms_map)
                    size_subisl = islcp.size_active/img.pixel_beamarea()*2.0
                    if opts.peak_fit and size_subisl > peak_size:
                        sgaul, sfgaul, sgaul_mod = self.fit_island_iteratively(img, islcp, iter_ngmax=iter_ngmax, opts=opts)
                    else:
                        sgaul, sfgaul, sgaul_mod = self.fit_island(islcp, opts, img)
                    gaul = gaul + sgaul
                    fgaul = fgaul + sfgaul
                    gaul_mod = gaul_mod + sgaul_mod
            else:
                isl.islmean = 0.0
                if opts.peak_fit and size > peak_size:
                    gaul, fgaul, gaul_mod = self.fit_island_iteratively(img, isl, iter_ngmax=iter_ngmax, opts=opts)
                else:
                    gaul, fgaul, gaul_mod = self.fit_island(isl, opts, img)

        else:
            if opts.peak_fit and size > peak_size:
                gaul, fgaul, gaul_mod = self.fit_island_iteratively(img, isl, iter_ngmax=iter_ngmax, opts=opts)
            else:
                gaul, fgaul, gaul_mod = self.fit_island(isl, opts, img)

        # Return list of Gaussians
        return [gaul, fgaul, gaul_mod]

    def fit_island(self, isl, opts, img, ngmax=None, ffimg=None, ini_gausfit=None):
        """Fit island with a set of 2D gaussians.

        Parameters:
        isl: island
        opts: Opts structure of the image
        beam: beam parameters which are used as an initial guess for
              gaussian shape

        Returns:
        Function returns 2 lists with parameters of good and flagged
        gaussians. Gaussian parameters are updated to be image-relative.

        Note: "fitok" indicates whether fit converged
               and one or more flagged Gaussians indicate
               that significant residuals remain (peak > thr).
        """
        from ._cbdsm import MGFunction

        verbose = opts.verbose_fitting
        if verbose:
            print('Entering fit_island in verbose mode')

        if ffimg is None:
            fit_image = isl.image-isl.islmean
        else:
            fit_image = isl.image-isl.islmean-ffimg

        fcn = MGFunction(fit_image, isl.mask_active, 1)
        # For fitting, use img.beam instead of img.pixel_beam, as we want
        # to pick up the wavelet beam (img.pixel_beam is not changed for
        # wavelet images, but img.beam is)
        beam = N.array(img.beam2pix(img.beam))
        beam = (beam[0]/fwsig, beam[1]/fwsig, beam[2]+90.0)  # change angle from +y-axis to +x-axis and FWHM to sigma
        # Keep the true beam for shapes held fixed below: the widening that
        # follows only gives free fits a non-circular starting point.
        true_beam = beam

        # Avoid distorting the beam for fixed-shape fits, as this biases
        # the fitted amplitude ( https://github.com/lofar-astron/PyBDSF/pull/570 )
        if abs(beam[0]/beam[1]) < 1.1 and not opts.fix_to_beam:
            beam = (1.1*beam[0], beam[1], beam[2])

        # fit_image has isl.islmean subtracted, so fitting thresholds must
        # be expressed in residual-image units as well.
        thr_fit = opts.thresh_isl * isl.rms
        # flag_minsnr is defined relative to thresh_pix and the island RMS.
        thr_flag = opts.flag_minsnr * img.thresh_pix * isl.rms
        # Hold the shape fixed to the beam when the active pixels cannot
        # constrain all six Gaussian parameters.
        free_beam = beam
        beam, g3_only = _fit_beam(isl.mask_active, free_beam, true_beam, opts.fix_to_beam)
        isl_beam = beam
        shape_fixed = g3_only and not opts.fix_to_beam
        if verbose and shape_fixed:
            print('Island %s cannot constrain a Gaussian shape; fixing shape to the beam'
                  % (isl.island_id,))
        peak = fcn.find_peak()[0]
        dof = isl.size_active
        shape = isl.shape
        gaul = []
        iter = 0
        ng1 = 0
        if ini_gausfit is None:
            ini_gausfit = opts.ini_gausfit

        if ini_gausfit not in ['default', 'simple', 'nobeam']:
            ini_gausfit = 'default'
        if ini_gausfit == 'simple' and ngmax is None:
            ngmax = 25
        if ini_gausfit == 'default' or g3_only:
            gaul, ng1, ngmax = self.inigaus_fbdsm(isl, thr_fit, beam, img)
            if len(gaul) > 25:
                ini_gausfit = 'simple'
                gaul = []
                ng1 = 0
                ngmax = 25
        if ini_gausfit == 'nobeam' and not g3_only:
            gaul = self.inigaus_nobeam(isl, thr_fit, beam, img)
            ng1 = len(gaul)
            ngmax = ng1+2
        if verbose:
            print('Initializing, ini_gausfit is', ini_gausfit, 'gaul =', gaul, 'ngmax =', ngmax)
        while iter < 15:
            iter += 1
            if verbose:
                print('In Gaussian flag loop, iter =', iter)
            gaul_in_empty = len(gaul) == 0
            fitok = self.fit_iter(gaul, ng1, fcn, dof, beam, thr_fit, iter, ini_gausfit, ngmax, verbose, g3_only)
            if verbose:
                print('Calling flag_gaussians')
            gaul, fgaul = self.flag_gaussians(fcn.parameters, opts,
                                              beam, thr_flag, peak, shape, isl.mask_active,
                                              fit_image, fitok)
            if verbose:
                print('Leaving flag_gaussians')
            ng1 = len(gaul)
            if fitok and len(fgaul) == 0:
                break
            # fit_iter uses gaul even when ng1 == 0 (it fits whenever gaul is
            # non-empty, and in default mode it seeds from gaul[ng1:] on iteration 1).
            # So only an empty gaul is an empty input. An empty input followed by an
            # empty output means that the next iteration would repeat the same fit.
            if gaul_in_empty and ng1 == 0:
                if verbose:
                    print('No valid Gaussians found after %i iterations, aborting flag loop.' % iter)
                break
        if (not fitok or len(gaul) == 0) and ini_gausfit != 'simple':
            if verbose:
                print('Using simple method instead')
            # If fits using default or nobeam methods did not work,
            # try using simple instead
            gaul = []
            iter = 0
            ng1 = 0
            ngmax = 25
            # TODO: Protection against overflagging (removing too many components) should be added here.
            # The threshold should be adaptive, not fixed. Possibly based on Akaike Information Criterion
            # or the control of the reduced chi^2 (if the residuals did not increase significantly).
            # Also protection against oscilation of the results. If the results oscilation is detected, the best
            # result should be returned.
            while iter < 15:
                iter += 1
                gaul_in_empty = len(gaul) == 0
                fitok = self.fit_iter(gaul, ng1, fcn, dof, beam, thr_fit, iter, 'simple', ngmax, verbose, g3_only)
                gaul, fgaul = self.flag_gaussians(fcn.parameters, opts,
                                                  beam, thr_flag, peak, shape, isl.mask_active,
                                                  fit_image, fitok)
                ng1 = len(gaul)
                if fitok and len(fgaul) == 0:
                    break
                # An empty input followed by an empty output means that the next iteration would repeat the same fit.
                if gaul_in_empty and ng1 == 0:
                    if verbose:
                        print('No valid Gaussians found after %i iterations, aborting simple-method loop.' % iter)
                    break

        island_modified = None
        island_modified_npix = None
        if (not fitok or len(gaul) == 0):
            sm_isl = nd.binary_dilation(isl.mask_active)
            if N.sum(~sm_isl) >= img.minpix_isl:
                if verbose:
                    print('Fit still not OK, shrinking')
                # If fitting still fails, shrink the island a little and try again
                fcn = MGFunction(fit_image, sm_isl, 1)
                dof = N.sum(~sm_isl)
                beam, g3_only = _fit_beam(sm_isl, free_beam, true_beam, opts.fix_to_beam)
                island_modified = 'shrunk'
                island_modified_npix = dof
                gaul = []
                iter = 0
                ng1 = 0
                ngmax = 25
                while iter < 15:
                    iter += 1
                    gaul_in_empty = len(gaul) == 0
                    fitok = self.fit_iter(gaul, ng1, fcn, dof, beam, thr_fit, iter, 'simple', ngmax, verbose, g3_only)
                    gaul, fgaul = self.flag_gaussians(fcn.parameters, opts,
                                                      beam, thr_flag, peak, shape, sm_isl,
                                                      fit_image, fitok)
                    ng1 = len(gaul)
                    if fitok and len(fgaul) == 0:
                        break
                    # An empty input followed by an empty output means that the next iteration would repeat the same fit.
                    if gaul_in_empty and ng1 == 0:
                        if verbose:
                            print('No valid Gaussians found after %i iterations, aborting shrunk-island loop.' % iter)
                        break

        if (not fitok or len(gaul) == 0):
            lg_isl = nd.binary_erosion(isl.mask_active, border_value=1)
            if N.sum(~lg_isl) >= img.minpix_isl:
                if verbose:
                    print('Fit still not OK, expanding')
                # If fitting still fails, expand the island a little and try again
                fcn = MGFunction(fit_image, lg_isl, 1)
                dof = N.sum(~lg_isl)
                beam, g3_only = _fit_beam(lg_isl, free_beam, true_beam, opts.fix_to_beam)
                island_modified = 'expanded'
                island_modified_npix = dof
                gaul = []
                iter = 0
                ng1 = 0
                ngmax = 25
                while iter < 15:
                    iter += 1
                    gaul_in_empty = len(gaul) == 0
                    fitok = self.fit_iter(gaul, ng1, fcn, dof, beam, thr_fit, iter, 'simple', ngmax, verbose, g3_only)
                    gaul, fgaul = self.flag_gaussians(fcn.parameters, opts,
                                                      beam, thr_flag, peak, shape, lg_isl,
                                                      fit_image, fitok)
                    ng1 = len(gaul)
                    if fitok and len(fgaul) == 0:
                        break
                    # An empty input followed by an empty output means that the next iteration would repeat the same fit.
                    if gaul_in_empty and ng1 == 0:
                        if verbose:
                            print('No valid Gaussians found after %i iterations, aborting expanded-island loop.' % iter)
                        break

        if verbose and island_modified is not None and fitok and len(gaul) > 0:
            print('WARNING: island %s was fit successfully only after the island was %s '
                  'by a binary operation (active pixels: %i -> %i); the fit may be '
                  'less reliable' % (isl.island_id, island_modified,
                                     isl.size_active, island_modified_npix))
        if not fitok or len(gaul) == 0:
            # Moment analysis uses the original island mask, so any resize
            # attempted above does not describe the returned Gaussian.
            island_modified = None
            island_modified_npix = None
            # If all else fails, try to use moment analysis
            if verbose:
                print('All else has failed, trying moment analysis')
            mask_id = N.zeros(isl.image.shape, dtype=N.int32) - 1
            mask_id[~isl.mask_active] = isl.island_id
            try:
                pixel_beamarea = img.pixel_beamarea()
                mompara = func.momanalmask_gaus(fit_image, mask_id, isl.island_id, pixel_beamarea, True)
                mompara[5] += 90.0
                if not N.isnan(mompara[1]) and not N.isnan(mompara[2]):
                    s_peak = float(nd.map_coordinates(fit_image, [[mompara[1]], [mompara[2]]], order=1, mode='nearest')[0])
                    mompara[0] = s_peak
                    par = mompara.tolist()
                    par[3] /= fwsig
                    par[4] /= fwsig
                    if shape_fixed:
                        # Moments of a rank-deficient mask give a degenerate
                        # shape; use the beam, as in the fits above.
                        par[3:6] = true_beam
                    gaul, fgaul = self.flag_gaussians([par], opts,
                                                      isl_beam, thr_flag, peak, shape, isl.mask_active,
                                                      fit_image, fitok)
            except ValueError:
                pass

        # Return whatever we got
        if verbose:
            print('Preparing to return')
        isl.mg_fcn = fcn
        gaul = [self.fixup_gaussian(isl, g) for g in gaul]
        fgaul = [(flag, self.fixup_gaussian(isl, g)) for flag, g in fgaul]

        if verbose:
            print('Number of good Gaussians: %i' % (len(gaul),))
            print('Number of flagged Gaussians: %i' % (len(fgaul),))
        if island_modified is not None and fitok and len(gaul) > 0:
            isl_mod = '%s: %i -> %i pix' % (island_modified, isl.size_active, island_modified_npix)
        else:
            isl_mod = ''
        gaul_mod = [isl_mod] * len(gaul)
        return gaul, fgaul, gaul_mod

    def fit_island_iteratively(self, img, isl, iter_ngmax=5, opts=None):
        """Fits an island iteratively.

        For large islands, which can require many Gaussians to fit well,
        it is much faster to fit a small number of Gaussians simultaneously
        and iterate. However, this does usually result in larger residuals.
        """

        if opts is None:
            opts = img.opts
        thresh_isl = opts.thresh_isl
        thresh = opts.fittedimage_clip
        # Residual peak_val is measured after subtracting isl.islmean.
        thr = thresh_isl * isl.rms

        if opts.verbose_fitting:
            print('Iteratively fitting island ', isl.island_id)
        gaul = []
        fgaul = []
        gaul_mod = []
        ffimg_tot = N.zeros(isl.shape, dtype=N.float32)
        resid = isl.image - isl.islmean
        peak_val = N.max(resid[~isl.mask_active])
        count = 0
        while peak_val >= thr:
            count += 1
            if opts.verbose_fitting:
                print('Iteration %i' % count)
            sgaul, sfgaul, sgaul_mod = self.fit_island(isl, opts, img, ffimg=ffimg_tot, ngmax=iter_ngmax, ini_gausfit='simple')
            gaul = gaul + sgaul
            fgaul = fgaul + sfgaul
            gaul_mod = gaul_mod + sgaul_mod

            # Calculate residual image
            if len(sgaul) > 0:
                for g in sgaul:
                    gcopy = g[:]
                    gcopy[1] -= isl.origin[0]
                    gcopy[2] -= isl.origin[1]
                    S1, S2, Th = func.corrected_size(gcopy[3:6])
                    gcopy[3] = S1 # division by fwsig was already done in func.gaussian_fcn()
                    gcopy[4] = S2 # division by fwsig was already done in func.gaussian_fcn()
                    gcopy[5] = Th
                    _, C1, C2, S1, S2, Th = gcopy
                    shape = isl.shape
                    b = find_bbox(thresh*isl.rms, gcopy)
                    bbox = N.s_[max(0, int(C1-b)):min(shape[0], int(C1+b+1)),
                                max(0, int(C2-b)):min(shape[1], int(C2+b+1))]
                    x_ax, y_ax = N.mgrid[bbox]
                    ffimg = func.gaussian_fcn(gcopy, x_ax, y_ax)
                    ffimg_tot[bbox] += ffimg
                peak_val_prev = peak_val
                resid = isl.image - isl.islmean - ffimg_tot
                peak_val = N.max(resid[~isl.mask_active])
                if func.approx_equal(peak_val, peak_val_prev):
                    break
            else:
                break

        if len(gaul) == 0:
            if opts.verbose_fitting:
                # Fitting iteratively did not work -- try normal fit
                print('Iterative fitting failed for', isl.island_id)
            gaul, fgaul, gaul_mod = self.fit_island(isl, opts, img, ini_gausfit='default')
        else:
            if opts.verbose_fitting:
                print('Iterative fitting succeeded for', isl.island_id)

        return gaul, fgaul, gaul_mod

    def inigaus_fbdsm(self, isl, thr, beam, img):
        """ initial guess for gaussians like in fbdsm """
        from math import sqrt

        im = isl.image-isl.islmean
        if img.opts.ini_method == 'curvature':
            im_pos = -1.0 * func.make_curvature_map(im)
            thr_pos = 0.0
        else:
            im_pos = im
            thr_pos = thr
        mask = isl.mask_active
        beam_clean = (beam[0], beam[1], beam[2] - 90.0)   # mclean() adds 90°
        inipeak, iniposn, im1 = func.get_maxima(im, mask, thr_pos, isl.shape, beam_clean, im_pos=im_pos)
        if len(inipeak) == 0:
            _, stdnew, maxv, maxp, _, _ = func.arrstatmask(im, mask)
            inipeak = [maxv]
            iniposn = [maxp]
        nmulsrc1 = len(iniposn)

        domore = True
        while domore:
            domore = False
            # fit_island() discards the whole result when more than 25 maxima are found (it falls back to the 'simple' method),
            # and iniposn never shrinks, so there is no point in looking for more of them.
            # So limit the total number of initial Gaussians, including those added during the CLEAN-like iterations.
            if len(inipeak) >= 25:
                break

            _, stdnew, maxv, maxp, _, _ = func.arrstatmask(im1, mask)
            if stdnew > isl.rms and maxv >= thr and maxv >= 2.0*isl.rms:
                domore = True
                x1, y1 = N.array(iniposn).transpose()
                dumr = N.sqrt((maxp[0]-x1)*(maxp[0]-x1)+(maxp[1]-y1)*(maxp[1]-y1))
                distbm = dumr/sqrt(beam[0]*beam[1]*fwsig*fwsig)
                if N.any((distbm < 0.5) + (dumr < 2.2)):
                    domore = False
                if domore:
                    iniposn.append(N.array(maxp))
                    inipeak.append(maxv)
                    im1 = func.mclean(im1, maxp, beam_clean)

        inipeak = N.array(inipeak)
        iniposn = N.array(iniposn)
        ind = list(N.argsort(inipeak))
        ind.reverse()
        inipeak = inipeak[ind]
        iniposn = iniposn[ind]
        gaul = []
        for i in range(len(inipeak)):
            g = (float(inipeak[i]), int(iniposn[i][0]), int(iniposn[i][1])) + beam
            gaul.append(g)

        return gaul, nmulsrc1, len(inipeak)

    def inigaus_nobeam(self, isl, thr, beam, img):
        """ To get initial guesses when the source sizes are very different
        from the beam, and can also be elongated. Mainly in the context of
        a-trous transform images. Need to arrive at a good guess of the sizes
        and hence need to partition the image around the maxima first. Tried the
        IFT watershed algo but with markers, it segments the island only around
        the minima and not the whole island. Cant find a good weighting scheme
        for tesselation either. Hence will try this :

        Calculate number of maxima. If one, then take moment as initial
        guess. If more than one, then moment of whole island is one of the
        guesses if mom1 is within n pixels of one of the maxima. Else dont take
        whole island moment. Instead, find minima on lines connecting all maxima
        and use geometric mean of all minima of a peak as the size of that peak.
        """
        from math import sqrt

        im = isl.image-isl.islmean
        if img.opts.ini_method == 'curvature':
            im_pos = -1.0 * func.make_curvature_map(im)
            thr_pos = 0.0
        else:
            im_pos = im
            thr_pos = -1e9
        mask = isl.mask_active
        _, iniposn, _ = func.get_maxima(im, mask, thr_pos, isl.shape, beam, im_pos=im_pos)
        npeak = len(iniposn)
        gaul = []

        _, _, maxv, _, _, _ = func.arrstatmask(im, mask)
        if npeak <= 1:
            mom = func.momanalmask_gaus(isl.image-isl.islmean, isl.mask_active, 0, 1.0, True)
            g = (float(maxv), int(round(mom[1])), int(round(mom[2])), mom[3]/fwsig,
                 mom[4]/fwsig, mom[5])
            gaul.append(g)

        if npeak > 1:  # markers start from 1=background, watershed starts from 1=background
            watershed, markers = func.watershed(im, mask=isl.mask_active)
            nshed = N.max(markers)-1  # excluding background
            xm, ym = N.transpose([N.where(markers == i) for i in range(1, nshed+2)])[0]
            coords = [c for c in N.transpose([xm, ym])[1:]]
            alldists = [func.dist_2pt(c1, c2) for c1 in coords for c2 in coords if N.any(c1 != c2)]  # has double
            meandist = N.mean(alldists)  # mean dist between all pairs of markers
            # Find at least some 'compact' sources
            cscale = 3.0
            while True:
                compact = []
                invmask = []
                for ished in range(nshed):
                    shedmask = (watershed != ished+2) | isl.mask_active  # good unmasked pixels = False
                    imm = nd.binary_dilation(~shedmask, N.ones((3, 3), int))
                    xbad, ybad = N.where((imm == 1)*(im > im[xm[ished+1], ym[ished+1]]))
                    imm[xbad, ybad] = 0
                    invmask.append(imm)
                    x, y = N.where(imm)
                    xcen, ycen = N.mean(x), N.mean(y)  # good pixels are now = 1
                    dist = func.dist_2pt([xcen, ycen], [xm[ished+1], ym[ished+1]])
                    if dist < max(cscale, meandist/4.0):
                        compact.append(True)  # if not compact, break source + diffuse
                    else:
                        compact.append(False)
                if N.any(compact):
                    break
                else:
                    # Rescale to search for more compact sources
                    cscale *= 1.5

            if not N.all(compact):
                o_avsize = []
                ind = N.where(compact)[0]
                for i in ind:
                    o_avsize.append(N.sum(invmask[i]))
                avsize = sqrt(N.mean(N.array(o_avsize)))
                for i in range(len(compact)):
                    if not compact[i]:  # make them all compact
                        newmask = N.zeros(imm.shape, bool)
                        newmask[max(0, int(xm[i+1]-avsize/2)):min(im.shape[0], int(xm[i+1]+avsize/2)),
                                max(0, int(ym[i+1]-avsize/2)):min(im.shape[1], int(ym[i+1]+avsize/2))] = True
                        invmask[i] = invmask[i]*newmask
            resid = N.zeros(im.shape, dtype=N.float32)  # approx fit all compact ones
            x, y = N.indices(im.shape)
            for i in range(nshed):
                sum_invmask = N.sum(invmask[i])
                npix = int(sum_invmask)
                size = sqrt(sum_invmask)/fwsig
                xf, yf = coords[i][0], coords[i][1]
                p_ini = [im[xf, yf], xf, yf, size, size, 0.0]
                if npix >= 6:  # 6 parameters of Gauss requires at least 6 pixels to fit
                    p, _ = func.fit_gaus2d(im, p_ini, x, y, mask=~invmask[i])
                else:
                    p = p_ini  # not enough pixels for fit, keep initial approximation
                resid = resid + func.gaus_2d(p, x, y)
                gaul.append(p)
            resid = im - resid
            if not N.all(compact):  # just add one gaussian to fit whole unmasked island
                maxv = N.max(resid)  # assuming resid has only diffuse emission. can be false
                x, y = N.where(~isl.mask_active)
                xcen = N.mean(x)
                ycen = N.mean(y)
                invm = ~isl.mask_active
                mom = func.momanalmask_gaus(invm, N.zeros(invm.shape, dtype=N.int16), 0, 1.0, True)
                g = (maxv, xcen, ycen, mom[3]/fwsig, mom[4]/fwsig, mom[5]-90.)
                gaul.append(g)
                coords.append([xcen, ycen])

        return gaul

    def fit_iter(self, gaul, ng1, fcn, dof, beam, thr, iter, inifit, ngmax, verbose=1, g3_only=False):
        """One round of fitting

        Parameters:
        gaul : list of initial gaussians
        fcn  : MGFunction object
        dof  : maximal number of fitted parameters
        beam : initial shape for newly added gaussians
               [bmaj, bmin, bpa] in pixels
        thr  : peak threshold for adding more gaussians
        verbose: whether to print fitting progress information
        """
        from ._cbdsm import lmder_fit

        if verbose:
            print('Greetings from fit_iter')
        fit = lmder_fit
        beam = list(beam)

        # First drop-in initial gaussians
        # No error-checking here, they MUST fit
        fcn.reset()
        for ig in range(ng1):
            g = gaul[ig]
            self.add_gaussian(fcn, g, dof, g3_only)

        # Do a round of fitting if any initials were provided
        if verbose:
            print('About to call C++ wrapper')
        fitok = True
        if len(gaul) != 0:
            fitok = fit(fcn, final=0, verbose=verbose)

        if verbose:
            print('Returned from the fit')
        # Iteratively add gaussians while there are high peaks
        # in the image and fitting converges
        while fitok:
            peak, coords = fcn.find_peak()
            if peak < thr:  # no good peaks left
                break
            if len(fcn.parameters) < ngmax and iter == 1 and inifit == 'default' and len(gaul) >= ng1+1:
                ng1 = ng1 + 1
                g = gaul[ng1-1]
            else:
                if len(fcn.parameters) < ngmax:
                    g = [peak, coords[0], coords[1]] + beam
                else:
                    break
            fitok &= self.add_gaussian(fcn, g, dof, g3_only)

            if fitok:
                fitok = fit(fcn, final=0, verbose=verbose)

        # Last fit with higher precision, if the previous fits succeeded and there are parameters to fit.
        if fitok and len(fcn.parameters) > 0:
            fitok = fit(fcn, final=1, verbose=verbose)
        else:
            fitok = False

        return fitok

    def add_gaussian(self, fcn, parameters, dof, g3_only=False):
        """Try adding one more gaussian to fcn object.
        It's trying to reduce number of fitted parameters if
        there is not enough DoF left.

        Note: g1 fits amplitude only
              g3 fits amplitude and position
              g6 fits all parameters

        Parameters:
        fcn: MGFunction object
        parameters: initial values for gaussian parameters
        dof: total possible number of fitted parameters
        """
        from ._cbdsm import Gtype

        if g3_only:
            gtype = (Gtype.g3 if fcn.fitted_parameters() + 3 <= dof else None)
        else:
            gtype = (Gtype.g3 if fcn.fitted_parameters() + 3 <= dof else None)
            gtype = (Gtype.g6 if fcn.fitted_parameters() + 6 <= dof else gtype)

        if gtype:
            fcn.add_gaussian(gtype, parameters)
            return True
        else:
            return False

    def flag_gaussians(self, gaul, opts, beam, thr, peak, shape, isl_mask, isl_image, fitok):
        """Flag gaussians according to some rules.
        Splits list of gaussian parameters in 2, where the first
        one is a list of parameters for accepted gaussians, and
        the second one is a list of pairs (flag, parameters) for
        flagged gaussians.

        Parameters:
        gaul: input list of gaussians
        opts: Opts object to extract flagging parameters from
        beam: beam shape
        thr: absolute peak-amplitude cutoff for flag_minsnr
        peak: peak data value in the current island
        shape: shape of the current island
        isl_mask: island mask
        fitok: True if normal fitting succeeded, False if not
        """
        good = []
        bad = []
        for g in gaul:

            flag = self._flag_gaussian(g, beam, thr, peak, shape, opts, isl_mask, isl_image, fitok)
            if flag:
                bad.append((flag, g))
            else:
                good.append(g)

        return good, bad

    def _flag_gaussian(self, g, beam, thr, peak, shape, opts, mask, image, fitok):
        """The actual flagging routine. See above for description.
        """
        from math import sqrt, sin, cos, pi

        A, x1, x2, s1, s2, th = g
        s1, s2 = map(abs, [s1, s2])
        flag = 0
        # Chceck for NaN and Inf
        if not N.all(N.isfinite(g)) or s1 == 0.0 or s2 == 0.0:
            return -1

        # Reject unphysical amplitudes, larger than float32 (~3.4e38)
        if abs(A) > 1e38:
            return -1

        if s1 < s2:   # s1 etc are sigma
            ss1 = s2
            ss2 = s1
            th1 = divmod(th+90.0, 180)[1]
        else:
            ss1 = s1
            ss2 = s2
            th1 = divmod(th, 180)[1]
        th1 = th1/180.0*pi
        if ss1 > 1e4 and ss2 > 1e4:
            xbox = 1e9
            ybox = 1e9
        else:
            xbox = 2.0 * (abs(ss1 * cos(th1) * cos(th1)) + abs(ss2 * ss2 / ss1 * sin(th1) * sin(th1))) / \
                   sqrt(cos(th1) * cos(th1) + ss2 * ss2 / ss1 / ss1 * sin(th1) * sin(th1))
            ybox = 2.0 * (abs(ss1 * sin(th1) * sin(th1)) + abs(ss2 * ss2 / ss1 * cos(th1) * cos(th1))) / \
                   sqrt(sin(th1) * sin(th1) + ss2 * ss2 / ss1 / ss1 * cos(th1) * cos(th1))

        # Now check all conditions
        border = opts.flag_bordersize
        x1ok = True
        x2ok = True
        flagmax = False
        if A < thr:
            flag += 1
        if A > opts.flag_maxsnr*peak:
            flag += 2
            flagmax = True
        if x1 - border < 0 or x1 + border + 1 > shape[0]:
            flag += 4
            x1ok = False
        if x2 - border < 0 or x2 + border + 1 > shape[1]:
            flag += 8
            x2ok = False
        if x1ok and x2ok:
            if not flagmax:
                # Check image value at Gaussian center
                im_val_at_cen = nd.map_coordinates(image, [N.array([x1]), N.array([x2])])
                if A > opts.flag_maxsnr*im_val_at_cen:
                    flag += 2
            borx1_1 = x1 - border
            if borx1_1 < 0:
                borx1_1 = 0
            borx1_2 = x1 + border + 1
            if borx1_2 > shape[0]:
                borx1_2 = shape[0]
            if N.any(mask[int(borx1_1):int(borx1_2), int(x2)]):
                flag += 4
            borx2_1 = x2 - border
            if borx2_1 < 0:
                borx2_1 = 0
            borx2_2 = x2 + border + 1
            if borx2_2 > shape[1]:
                borx2_2 = shape[1]
            if N.any(mask[int(x1), int(borx2_1):int(borx2_2)]):
                flag += 8
        if xbox > opts.flag_maxsize_isl*shape[0]:
            flag += 16
        if ybox > opts.flag_maxsize_isl*shape[1]:
            flag += 32
        if s1*s2 > opts.flag_maxsize_bm*beam[0]*beam[1]:
            flag += 64
        if opts.flag_smallsrc:
            if s1*s2 < opts.flag_minsize_bm*beam[0]*beam[1]:
                flag += 128

        if ss1/ss2 > 2.0:
            # Only check for fairly elliptical Gaussians, as this condition
            # is unreliable for more circular ones.
            ellx, elly = func.drawellipse([A, x1, x2, s1*opts.flag_maxsize_fwhm,
                                           s2*opts.flag_maxsize_fwhm, th])
            pt1 = [N.min(ellx), elly[N.argmin(ellx)]]
            pt2 = [ellx[N.argmax(elly)], N.max(elly)]
            pt3 = [N.max(ellx), elly[N.argmax(ellx)]]
            pt4 = [ellx[N.argmin(elly)], N.min(elly)]
            extremes = [pt1, pt2, pt3, pt4]
            for pt in extremes:
                if N.any(N.isnan(pt)):
                    flag += 256
                    break
                elif pt[0] < 0 or pt[0] >= shape[0] or pt[1] < 0 or pt[1] >= shape[1]:
                    flag += 256
                    break
                elif mask[int(pt[0]), int(pt[1])]:
                    flag += 256
                    break

        if not fitok and opts.flag_nofit:
            flag += 512

        return flag

    def fixup_gaussian(self, isl, gaussian):
        """Normalize parameters by adjusting them to the
        proper image coordinates and ensuring that all of
        the implicit conventions (such as bmaj >= bmin) are met.
        """
        np = list(gaussian)

        # Update to the image coordinates
        np[1] += isl.origin[0]
        np[2] += isl.origin[1]

        # Shape values should be positive
        np[3] = abs(np[3])
        np[4] = abs(np[4])

        # First extent is major
        if np[3] < np[4]:
            np[3:5] = np[4:2:-1]
            np[5] += 90

        # Clip position angle
        np[5] = divmod(np[5], 180)[1]

        return np

    def check_for_1d_gaussians(self, img):
        """Check for Gaussians with deconvolved sizes of 0 for one axis only."""
        n1d = 0
        ng = 0
        for g in img.gaussians:
            ng += 1
            dsize = g.deconv_size_sky
            if (dsize[0] == 0 and dsize[1] > 0) or (dsize[0] > 0 and dsize[1] == 0):
                n1d += 1
        if ng > 0:
            return float(n1d)/float(ng)
        else:
            return 0.0


def find_bbox(thresh, g):
    """Calculate bounding box for gaussian.

    This function calculates size of the box for evaluating
    gaussian, so that value of gaussian is smaller than threshold
    outside of the box.

    Parameters:
    thres: threshold
    g: Gaussian object or list of paramters
    """

    from math import ceil, sqrt, log
    if isinstance(g, list):
        A = g[0]
        S = g[3]
    else:
        A = g.peak_flux
        S = g.size_pix[0]
    if A == 0.0:
        return ceil(S*1.5)
    if thresh/A >= 1.0 or thresh/A <= 0.0:
        return ceil(S*1.5)
    return ceil(S*sqrt(-2*log(thresh/A)))


class Gaussian(object):
    """Instances of this class are used to store information about
    extracted gaussians in a structured way.
    """

    _definitions_initialized = False

    @classmethod
    def _initialize_definitions(cls):
        if cls._definitions_initialized:
            return

        cls.source_id_def = Int(doc="Source index", colname='Source_id')
        cls.code_def = String(doc='Source code S, C, or M', colname='S_Code')
        cls.gaus_num_def = Int(doc="Serial number of the gaussian for the image", colname='Gaus_id')
        cls.island_id_def = Int(doc="Serial number of the island", colname='Isl_id')
        cls.flag_def = Int(doc="Flag associated with gaussian", colname='Flag')
        cls.isl_mod_def = String(doc="Island resize info if fit succeeded after shrinking/expanding", colname='Isl_mod')
        cls.total_flux_def = Float(doc="Total flux density, Jy", colname='Total_flux', units='Jy')
        cls.total_fluxE_def = Float(doc="Total flux density error, Jy", colname='E_Total_flux',
                                    units='Jy')
        cls.peak_flux_def = Float(doc="Peak flux density/beam, Jy/beam", colname='Peak_flux',
                                  units='Jy/beam')
        cls.peak_fluxE_def = Float(doc="Peak flux density/beam error, Jy/beam",
                                   colname='E_Peak_flux', units='Jy/beam')
        cls.centre_sky_def = List(Float(), doc="Sky coordinates of gaussian centre",
                                  colname=['RA', 'DEC'], units=['deg', 'deg'])
        cls.centre_skyE_def = List(Float(), doc="Error on sky coordinates of gaussian centre",
                                   colname=['E_RA', 'E_DEC'], units=['deg', 'deg'])
        cls.centre_pix_def = List(Float(), doc="Pixel coordinates of gaussian centre",
                                  colname=['Xposn', 'Yposn'], units=['pix', 'pix'])
        cls.centre_pixE_def = List(Float(), doc="Error on pixel coordinates of gaussian centre",
                                   colname=['E_Xposn', 'E_Yposn'], units=['pix', 'pix'])
        cls.size_sky_def = List(Float(), doc="Shape of the gaussian FWHM, PA, deg",
                                colname=['Maj', 'Min', 'PA'], units=['deg', 'deg', 'deg'])
        cls.size_skyE_def = List(Float(), doc="Error on shape of the gaussian FWHM, PA, deg",
                                 colname=['E_Maj', 'E_Min', 'E_PA'], units=['deg', 'deg', 'deg'])
        cls.deconv_size_sky_def = List(Float(), doc="Deconvolved shape of the gaussian FWHM, PA, deg",
                                       colname=['DC_Maj', 'DC_Min', 'DC_PA'], units=['deg', 'deg', 'deg'])
        cls.deconv_size_skyE_def = List(Float(), doc="Error on deconvolved shape of the gaussian FWHM, PA, deg",
                                        colname=['E_DC_Maj', 'E_DC_Min', 'E_DC_PA'], units=['deg', 'deg', 'deg'])
        cls.size_sky_uncorr_def = List(Float(), doc="Shape in image plane of the gaussian FWHM, PA, deg",
                                       colname=['Maj_img_plane', 'Min_img_plane', 'PA_img_plane'],
                                       units=['deg', 'deg', 'deg'])
        cls.size_skyE_uncorr_def = List(Float(), doc="Error on shape in image plane of the gaussian FWHM, PA, deg",
                                        colname=['E_Maj_img_plane', 'E_Min_img_plane', 'E_PA_img_plane'],
                                        units=['deg', 'deg', 'deg'])
        cls.deconv_size_sky_uncorr_def = List(Float(), doc="Deconvolved shape in image plane of the gaussian FWHM, PA, deg",
                                              colname=['DC_Maj_img_plane', 'DC_Min_img_plane', 'DC_PA_img_plane'],
                                              units=['deg', 'deg', 'deg'])
        cls.deconv_size_skyE_uncorr_def = List(Float(), doc="Error on deconvolved shape in image plane of the gaussian FWHM, PA, deg",
                                               colname=['E_DC_Maj_img_plane', 'E_DC_Min_img_plane', 'E_DC_PA_img_plane'],
                                               units=['deg', 'deg', 'deg'])
        cls.rms_def = Float(doc="Island rms, Jy/beam", colname='Isl_rms', units='Jy/beam')
        cls.mean_def = Float(doc="Island mean, Jy/beam", colname='Isl_mean', units='Jy/beam')
        cls.total_flux_isl_def = Float(doc="Island total flux from sum of pixels", colname='Isl_Total_flux', units='Jy')
        cls.total_flux_islE_def = Float(doc="Error on island total flux from sum of pixels", colname='E_Isl_Total_flux', units='Jy')
        cls.gresid_rms_def = Float(doc="Island rms in Gaussian residual image", colname='Resid_Isl_rms', units='Jy/beam')
        cls.gresid_mean_def = Float(doc="Island mean in Gaussian residual image", colname='Resid_Isl_mean', units='Jy/beam')
        cls.sresid_rms_def = Float(doc="Island rms in Shapelet residual image", colname='Resid_Isl_rms', units='Jy/beam')
        cls.sresid_mean_def = Float(doc="Island mean in Shapelet residual image", colname='Resid_Isl_mean', units='Jy/beam')
        cls.wave_rms_def = Float(doc="Island rms in wavelet image, Jy/beam", colname='Wave_Isl_rms', units='Jy/beam')
        cls.wave_mean_def = Float(doc="Island mean in wavelet image, Jy/beam", colname='Wave_Isl_mean', units='Jy/beam')
        cls.jlevel_def = Int(doc="Wavelet number to which Gaussian belongs", colname='Wave_id')
        cls.spec_indx_def = Float(doc="Spectral index", colname='Spec_Indx', units=None)
        cls.e_spec_indx_def = Float(doc="Error in spectral index", colname='E_Spec_Indx', units=None)
        cls.specin_flux_def = List(Float(), doc="Total flux density per channel, Jy", colname=['Total_flux'], units=['Jy'])
        cls.specin_fluxE_def = List(Float(), doc="Error in total flux density per channel, Jy", colname=['E_Total_flux'], units=['Jy'])
        cls.specin_freq_def = List(Float(), doc="Frequency per channel, Hz", colname=['Freq'], units=['Hz'])
        cls._definitions_initialized = True

    def __init__(self, img, gaussian, isl_idx, g_idx, flg=0, isl_mod=''):
        """Initialize Gaussian object from fitting data

        Parameters:
        img: PyBDSF image object
        gaussian: 6-tuple of fitted numbers
        isl_idx: island serial number
        g_idx: gaussian serial number
        flg: flagging (if any)
        """
        import numpy as N

        cls = type(self)
        if not cls._definitions_initialized:
            cls._initialize_definitions()

        use_wcs = True
        self.gaussian_idx = g_idx
        self.gaus_num = 0  # stored later
        self.island_id = isl_idx
        self.jlevel = img.j
        self.flag = flg
        self.isl_mod = isl_mod
        self.parameters = gaussian

        p = gaussian
        isl = img.islands[isl_idx]
        self.peak_flux = p[0]
        self.centre_pix = p[1:3]
        size = p[3:6]
        pixel_beam = img.pixel_beam()
        expected_pa = (pixel_beam[2] + 90.0) % 180.0
        pa_diff = (size[2] - expected_pa + 90.0) % 180.0 - 90.0

        distorted_beam = (
            func.approx_equal(size[0], pixel_beam[0]*1.1) and
            func.approx_equal(size[1], pixel_beam[1]) and
            abs(pa_diff) < 1e-5
        )

        if distorted_beam or img.opts.fix_to_beam:
            # Check whether fitted Gaussian is just the distorted pixel beam given as an
            # initial guess (always set to [bm_maj*1.1, bm_min, bm_pa+90]) or if size was
            # fixed to the beam. If so, reset the size to the undistorted beam. Note:
            # these are sigma sizes, not FWHM sizes.
            size = img.pixel_beam()
            size = (size[0], size[1], size[2]+90.0)  # adjust angle so that corrected_size() works correctly
        size = func.corrected_size(size)  # gives fwhm and P.A.
        self.size_pix = size  # FWHM in pixels and P.A. CCW from +y axis

        # Use img.orig_beam for flux calculation and deconvolution on wavelet
        # images, as img.beam has been altered to match the wavelet scale.
        # Note: these are all FWHM sizes.
        if img.waveletimage:
            bm_pix = N.array(img.beam2pix(img.orig_beam))
        else:
            bm_pix = N.array(img.beam2pix(img.beam))

        # Calculate fluxes, sky sizes, etc. All sizes are FWHM.
        tot = p[0]*size[0]*size[1]/(bm_pix[0]*bm_pix[1])
        if flg == 0:
            # These are good Gaussians
            errors = func.get_errors(img, p+[tot], isl.rms, fixed_to_beam=img.opts.fix_to_beam)
            self.centre_sky = img.pix2sky(p[1:3])
            self.centre_skyE = img.pix2coord(errors[1:3], self.centre_pix, use_wcs=use_wcs)
            self.size_sky = img.pix2gaus(size, self.centre_pix, use_wcs=use_wcs)  # FWHM in degrees and P.A. east from north
            self.size_sky_uncorr = img.pix2gaus(size, self.centre_pix, use_wcs=False)  # FWHM in degrees and P.A. east from +y axis
            self.size_skyE = img.pix2gaus(errors[3:6], self.centre_pix, use_wcs=use_wcs, is_error=True)
            self.size_skyE_uncorr = img.pix2gaus(errors[3:6], self.centre_pix, use_wcs=False, is_error=True)
            gaus_dc, deconv_status = func.deconv2(bm_pix, size)

            # Keep the deconvolved sizes returned by deconv2, including degenerate results for unresolved or invalid sources
            self.deconv_size_sky = img.pix2gaus(gaus_dc, self.centre_pix, use_wcs=use_wcs)
            self.deconv_size_sky_uncorr = img.pix2gaus(gaus_dc, self.centre_pix, use_wcs=False)

            # Propagate observed-size errors to deconvolved-size errors. For invalid deconvolution, use observed errors as a fallback.
            if deconv_status == 2:
                self.deconv_size_skyE = list(self.size_skyE)
                self.deconv_size_skyE_uncorr = list(self.size_skyE_uncorr)
            else:
                # Work in pixels, where the axis order is known, and pair each deconvolved axis with the
                # observed axis closest in orientation. Cap the error at sqrt(2 * obs * e_obs), the
                # deconvolved size of an unresolved axis observed 1-sigma larger, as e_obs * obs / dc
                # diverges for dc -> 0.
                dpa = abs((gaus_dc[2] - size[2] + 90.0) % 180.0 - 90.0)
                dc_err = []
                for dc, i in zip(gaus_dc[:2], (1, 0) if gaus_dc[0] > 0.0 and dpa > 45.0 else (0, 1)):
                    cap = N.sqrt(2.0 * size[i] * errors[3+i])
                    dc_err.append(min(errors[3+i] * size[i] / dc, cap) if dc > 0.0 else cap)
                dc_err.append(errors[5])
                self.deconv_size_skyE =        img.pix2gaus(dc_err, self.centre_pix, use_wcs=use_wcs, is_error=True)
                self.deconv_size_skyE_uncorr = img.pix2gaus(dc_err, self.centre_pix, use_wcs=False,   is_error=True)
        else:
            # These are flagged Gaussians, so set to NaN
            errors = [N.nan] * 7
            nan_sky2 = [N.nan, N.nan]
            nan_sky3 = [N.nan, N.nan, N.nan]
            
            self.centre_sky = nan_sky2
            self.centre_skyE = nan_sky2
            self.size_sky = nan_sky3
            self.size_sky_uncorr = nan_sky3
            self.size_skyE = nan_sky3
            self.size_skyE_uncorr = nan_sky3
            self.deconv_size_sky = nan_sky3
            self.deconv_size_sky_uncorr = nan_sky3
            self.deconv_size_skyE = nan_sky3
            self.deconv_size_skyE_uncorr = nan_sky3

        self.total_flux = tot
        self.total_fluxE = errors[6]
        self.peak_fluxE = errors[0]
        self.centre_pixE = errors[1:3]
        self.size_pixE = errors[3:6]
        self.rms = isl.rms
        self.mean = isl.mean
        self.wave_rms = 0.0  # set if needed in the wavelet operation
        self.wave_mean = 0.0  # set if needed in the wavelet operation
        self.total_flux_isl = isl.total_flux
        self.total_flux_islE = isl.total_fluxE
