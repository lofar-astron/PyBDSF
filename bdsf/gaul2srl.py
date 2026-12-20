
"""Module gaul2srl

This will group gaussians in an island into sources. Will code callgaul2srl.f here, though
it could probably be made more efficient.

img.sources is a list of source objects, which are instances of the class Source
(with attributes the same as in .srl of fbdsm).
img.sources[n] is a source.
source.gaussians is the list of component gaussian objects.
source.island_id is the island id of that source.
source.source_id is the source id of that source, the index of source in img.sources.
Each gaussian object gaus has gaus.source_id, the source id.

Also, each island object of img.islands list has the source object island.source
"""

from .image import *
from .islands import *
from . import mylogger
import numpy as N
from . import functions as func
from scipy.stats import circstd
N.seterr(divide='raise')


def robust_mc_std(values):
    """Robust 1-sigma estimate of the scatter of Monte Carlo draws.

    Returns half the width of the central 68.27% interval,
    (q84.135 - q15.865) / 2, which equals the standard deviation for
    Gaussian scatter but is insensitive to outliers in the tails.
    Non-finite draws (failed MC realisations) are ignored. If fewer than
    2 finite draws remain, 0.0 is returned so that the caller falls back
    to the analytic Condon (1997) error.
    """
    values = values[N.isfinite(values)]
    if len(values) < 2:
        return 0.0

    q16, q84 = N.percentile(values, [15.865, 84.135])
    return 0.5 * (q84 - q16)


class Op_gaul2srl(Op):
    """
    Slightly modified from fortran.
    """

    def __call__(self, img):
        #  for each island, get the gaussians into a list and then send them to process
        #  src_index is source number, starting from 0
        mylog = mylogger.logging.getLogger("PyBDSF."+img.log+"Gaul2Srl")
        mylogger.userinfo(mylog, 'Grouping Gaussians into sources')
        img.aperture = img.opts.aperture
        if img.aperture is not None and img.aperture <= 0.0:
            mylog.warning('Specified aperture is <= 0. Skipping aperture fluxes.')
            img.aperture = None

        src_index = -1
        dsrc_index = 0
        sources = []
        dsources = []
        no_gaus_islands = []
        no_gaus_islands_flag_values = []

        # Statistics for flagged Gaussian components
        n_good_gaussians = 0
        n_flagged_gaussians = 0
        n_islands_with_flagged_gaussians = 0
        flag_counts = {}
        flagged_flux_pos = 0.0
        flagged_flux_neg = 0.0
        n_flagged_flux_nonfinite = 0

        for isl in img.islands:
            isl_sources = []
            isl_dsources = []
            g_list = []
            flagged_here = isl.fgaul
            n_flagged_gaussians += len(flagged_here)

            if flagged_here:
                n_islands_with_flagged_gaussians += 1

                for fg in flagged_here:
                    flag_counts[fg.flag] = flag_counts.get(fg.flag, 0) + 1

                    if N.isfinite(fg.total_flux):
                        if fg.total_flux >= 0:
                            flagged_flux_pos += fg.total_flux
                        else:
                            flagged_flux_neg += fg.total_flux
                    else:
                        n_flagged_flux_nonfinite += 1

            for g in isl.gaul:
                if g.flag == 0:
                    g_list.append(g)
                    if g.jlevel == 0:
                        n_good_gaussians += 1

            if len(g_list) > 0:
                if len(g_list) == 1:
                    src_index, source = self.process_single_gaussian(img, g_list, src_index, code = 'S')
                    sources.append(source)
                    isl_sources.append(source)
                else:
                    src_index, source = self.process_CM(img, g_list, isl, src_index)
                    sources.extend(source)
                    isl_sources.extend(source)
            else:
                if not img.waveletimage:
                    dg = isl.dgaul[0]
                    no_gaus_islands.append((isl.island_id, dg.centre_pix[0], dg.centre_pix[1]))
                    flag_values = []
                    for fg in isl.fgaul:
                        flag_values.append(fg.flag)
                    no_gaus_islands_flag_values.append(flag_values)
                    # Put in the dummy Source as the source and use negative IDs
                    g_list = isl.dgaul
                    dsrc_index, dsource = self.process_single_gaussian(img, g_list, dsrc_index, code = 'S')
                    dsources.append(dsource)
                    isl_dsources.append(dsource)

            isl.sources = isl_sources
            isl.dsources = isl_dsources

        if n_flagged_gaussians > 0 and not img.waveletimage and not img._pi:
            invalid_count = flag_counts.get(-1, 0)

            normal_flags = ', '.join(
                f'{flag}: {count}'
                for flag, count in sorted(flag_counts.items())
                if flag != -1
            )

            flag_parts = []

            if invalid_count:
                flag_parts.append(f'invalid: {invalid_count}')

            if normal_flags:
                flag_parts.append(f'flags: {normal_flags}')

            flag_summary = '; '.join(flag_parts)

            flux_summary = (
                f'Summed integrated flux of flagged components: '
                f'{flagged_flux_pos:.3g} Jy positive, '
                f'{flagged_flux_neg:.3g} Jy negative.'
            )

            if n_flagged_flux_nonfinite > 0:
                flux_summary += (
                    f' Flux unavailable for {n_flagged_flux_nonfinite} '
                    f'flagged components with non-finite values.'
                )

            mylogger.userinfo(
                mylog,
                'Flagged Gaussian components excluded from source catalogues',
                (
                    f'{n_flagged_gaussians} of '
                    f'{n_good_gaussians + n_flagged_gaussians} fitted components '
                    f'in {n_islands_with_flagged_gaussians} islands. '
                    f'Flag values: {flag_summary}. '
                    f'For flag definitions, see help "flagging_opts". '
                    f'{flux_summary}'
                )
            )

        img.sources = sources
        img.dsources = dsources
        img.nsrc = src_index + 1
        mylogger.userinfo(mylog, "Number of sources formed from Gaussians",
                          str(img.nsrc))
        if not img.waveletimage and not img._pi and len(no_gaus_islands) > 0 and not img.opts.quiet:
            message = 'All Gaussians were flagged for the following island'
            if len(no_gaus_islands) == 1:
                message += ':\n'
            else:
                message += 's:\n'
            for isl_id, flag_list in zip(no_gaus_islands, no_gaus_islands_flag_values):
                message += '    Island #%i (x=%i, y=%i): ' % isl_id
                if len(flag_list) > 0:
                    flags_str = '{}'.format(', '.join([str(f) for f in flag_list]))
                    if len(flag_list) == 1:
                        pl_str = ''
                    else:
                        pl_str = 's'
                    message += 'fit with {0} Gaussian{1} with flag{1} = {2}\n'.format(len(flag_list), pl_str, flags_str)
                else:
                    message += '\n'
            if len(no_gaus_islands) == 1:
                message += 'Please check this island. If it is a valid island and\n'
            else:
                message += 'Please check these islands. If they are valid islands and\n'
            if img.opts.atrous_do:
                message += 'should be fit, try adjusting the flagging options (use\n'\
                           'show_fit with "ch0_flagged=True" to see the flagged Gaussians\n'\
                           'and "help \'flagging_opts\'" to see the meaning of the flags).'
            else:
                message += 'should be fit, try adjusting the flagging options (use\n'\
                           'show_fit with "ch0_flagged=True" to see the flagged Gaussians\n'\
                           'and "help \'flagging_opts\'" to see the meaning of the flags)\n'\
                           'or enabling the wavelet module (with "atrous_do=True").'
            message += '\nTo include empty islands in output source catalogs, set\n'\
                        'incl_empty=True in the write_catalog task.'
            mylog.warning(message)

        img.completed_Ops.append('gaul2srl')

#################################################################################################

    def process_single_gaussian(self, img, g_list, src_index, code):
        """ Process single gaussian into a source, for both S and C type sources. g is just one
            Gaussian object (not a list)."""

        g = g_list[0]

        total_flux = [g.total_flux, g.total_fluxE]
        peak_flux_centroid = peak_flux_max = [g.peak_flux, g.peak_fluxE]
        posn_sky_centroid = posn_sky_max = [g.centre_sky, g.centre_skyE]
        size_sky = [g.size_sky, g.size_skyE]
        size_sky_uncorr = [g.size_sky_uncorr, g.size_skyE_uncorr]
        deconv_size_sky = [g.deconv_size_sky, g.deconv_size_skyE]
        deconv_size_sky_uncorr = [g.deconv_size_sky_uncorr, g.deconv_size_skyE_uncorr]
        bbox = img.islands[g.island_id].bbox
        ngaus = 1
        island_id = g.island_id
        aper_flux = func.ch0_aperture_flux(img, g.centre_pix, img.aperture)
        if g.gaussian_idx == -1:
            src_index -= 1
        else:
            src_index += 1
        g.source_id = src_index
        g.code = code
        if g.gaus_num < 0:
            gaussians = []
        else:
            gaussians = [g]

        source_prop = list([code, total_flux, peak_flux_centroid, peak_flux_max, aper_flux, posn_sky_centroid,
             posn_sky_max, size_sky, size_sky_uncorr, deconv_size_sky, deconv_size_sky_uncorr, bbox, ngaus, island_id, gaussians])
        source = Source(img, source_prop)
        source.source_id = src_index

        return src_index, source

##################################################################################################

    def process_CM(self, img, g_list, isl, src_index):
        """
        Bundle errors with the quantities.
        ngau = number of gaussians in island
        src_id = the source index array for every gaussian in island
        nsrc = final number of distinct sources in the island
        """

        ngau = len(g_list)  # same as cisl in callgaul2srl.f
        nsrc = ngau         # same as islct; initially make each gaussian as a source
        src_id = N.arange(nsrc)  # same as islnum in callgaul2srl.f

        boxx, boxy = isl.bbox
        subn = boxx.stop-boxx.start; subm = boxy.stop-boxy.start
        delc = [boxx.start, boxy.start]
        subim = self.make_subim(subn, subm, g_list, delc)

        subim_group = subim
        if not img.opts.group_by_isl and img.opts.group_method == 'curvature':
            subim_group = -1.0 * func.make_curvature_map(subim)

        index = [(i,j) for i in range(ngau) for j in range(ngau) if j > i]
        for pair in index:
            same_island = self.in_same_island(pair, img, g_list, isl, subim_group, subn, subm, delc)
            if same_island:
                nsrc -= 1
                mmax, mmin = max(src_id[pair[0]],src_id[pair[1]]), min(src_id[pair[0]],src_id[pair[1]])
                arr = N.where(src_id == mmax)[0]; src_id[arr] = mmin
                              # now reorder src_id so that it is contiguous
        for i in range(ngau):
            ind1 = N.where(src_id==i)[0]
            if len(ind1) == 0:
                arr = N.where(src_id > i)[0]
                if len(arr) > 0:
                    decr =  N.min(src_id[arr])-i
                    for j in arr: src_id[j] -= decr
        nsrc = N.max(src_id)+1
        # now do whats in sub_calc_para_source

        source_list = []
        for isrc in range(nsrc):
            posn = N.where(src_id == isrc)[0]
            g_sublist=[]
            for i in posn:
                g_sublist.append(g_list[i])
            ngau_insrc = len(posn)
                                  # Do source type C
            if ngau_insrc == 1:
                src_index, source = self.process_single_gaussian(img, g_sublist, src_index, code = 'C')
            else:
                # make mask and subim. Invalid mask value is -1 since 0 is valid srcid
                mask = self.make_mask(isl, subn, subm, 1, isrc, g_sublist, delc)
                src_index, source = self.process_Multiple(img, g_sublist, mask, src_index, isrc, subim, \
                                    isl, delc, subn, subm)
            source_list.append(source)

        return src_index, source_list

##################################################################################################

    def in_same_island(self, pair, img, g_list, isl, subim, subn, subm, delc):
        """ Whether two gaussians belong to the same source or not. """

        def same_island_min(pair, g_list, subim, delc, tol=0.5):
            """ If the difference between the lower peak and the minimum of the reconstructed fluxes along the line joining the peak positions
                is greater than thresh_isl times the rms_clip, they belong to different islands. """

            g1 = g_list[pair[0]]
            g2 = g_list[pair[1]]
            pix1 = N.array(g1.centre_pix)
            pix2 = N.array(g2.centre_pix)

            x1, y1 = map(int, N.floor(pix1)-delc); x2, y2 = map(int, N.floor(pix2)-delc)
            blk1 = subim[x1:x1+2, y1:y1+2]
            blk2 = subim[x2:x2+2, y2:y2+2]
            pix1 = N.array(N.unravel_index(N.argmax(blk1), blk1.shape)) + [x1, y1]
            pix2 = N.array(N.unravel_index(N.argmax(blk2), blk2.shape)) + [x2, y2]
            pix1 = pix1.astype(float) # N.array(map(float, pix1))
            pix2 = pix2.astype(float) # N.array(map(float, pix2))

            maxline = round(N.max(N.abs(pix1-pix2)+1))
            if img.opts.group_method == 'curvature':
                flux1 = subim[int(pix1[0]), int(pix1[1])]
                flux2 = subim[int(pix2[0]), int(pix2[1])]
            else:
                flux1 = g1.peak_flux
                flux2 = g2.peak_flux
                                                # get pix values of the line
            pixdif = pix2 - pix1
            same_island_min = False
            same_island_cont = False
            if maxline == 1:
                same_island_min = True
                same_island_cont = True
            else:
                if abs(pixdif[0]) > abs(pixdif[1]):
                    xline = N.round(min(pix1[0],pix2[0])+N.arange(maxline))
                    yline = N.round((pix1[1]-pix2[1])/(pix1[0]-pix2[0])* \
                           (min(pix1[0],pix2[0])+N.arange(maxline)-pix1[0])+pix1[1])
                else:
                    yline = N.round(min(pix1[1],pix2[1])+N.arange(maxline))
                    xline = N.round((pix1[0]-pix2[0])/(pix1[1]-pix2[1])* \
                           (min(pix1[1],pix2[1])+N.arange(maxline)-pix1[1])+pix1[0])
                rpixval = N.zeros(maxline, dtype=N.float32)
                xline = N.clip(xline, 0, N.size(subim,0) - 1)
                yline = N.clip(yline, 0, N.size(subim,1) - 1)
                for i in range(maxline):
                    pixval = subim[int(xline[i]), int(yline[i])]
                    rpixval[i] = pixval
                min_pixval = N.min(rpixval)
                minind_p = N.argmin(rpixval)
                maxind_p = N.argmax(rpixval)

                if minind_p in (0, maxline-1) and maxind_p in (0, maxline-1):
                    same_island_cont = True
                if min_pixval >= min(flux1, flux2):
                    same_island_min = True
                elif abs(min_pixval-min(flux1,flux2)) <= tol*isl.rms*img.opts.thresh_isl:
                    same_island_min = True

            return same_island_min, same_island_cont

        def same_island_dist(pair, g_list, tol=0.5):
            """ If the centres are seperated by a distance less than half the sum of their
                fwhms along the PA of the line joining them, they belong to the same island. """
            from math import sqrt

            g1 = g_list[pair[0]]
            g2 = g_list[pair[1]]
            pix1 = N.array(g1.centre_pix)
            pix2 = N.array(g2.centre_pix)
            gsize1 = g1.size_pix
            gsize2 = g2.size_pix

            fwhm1 = func.gdist_pa(pix1, pix2, gsize1)
            fwhm2 = func.gdist_pa(pix1, pix2, gsize2)
            dx = pix2[0]-pix1[0]; dy = pix2[1]-pix1[1]
            dist = sqrt(dy*dy + dx*dx)

            if dist <= tol*(fwhm1+fwhm2):
                same_island = True
            else:
                same_island = False

            return same_island

        if img.opts.group_by_isl:
            same_isl1_min = True
            same_isl1_cont = True
            same_isl2 = True
        else:
            tol = img.opts.group_tol
            same_isl1_min, same_isl1_cont = same_island_min(pair, g_list, subim, delc, tol)
            same_isl2 = same_island_dist(pair, g_list, tol/2.0)

        same_island = (same_isl1_min and same_isl2) or same_isl1_cont

        return same_island

##################################################################################################

    def process_Multiple(self, img, g_sublist, mask, src_index, isrc, subim, isl, delc, subn, subm):
        """ Same as gaul_to_source.f. isrc is same as k in the fortran version. """
        from math import pi, sqrt
        from .const import fwsig

        mylog = mylogger.logging.getLogger("PyBDSF."+img.log+"Gaul2Srl  ")
        dum = img.beam[0]*img.beam[1]
        cdeltsq = img.wcs_obj.acdelt[0]*img.wcs_obj.acdelt[1]
        bmar_p = 2.0*pi*dum/(cdeltsq*fwsig*fwsig)

                                        # try
        subim_src = self.make_subim(subn, subm, g_sublist, delc)
        mompara = func.momanalmask_gaus(subim_src, mask, isrc, bmar_p, True)
                                        # initial peak posn and value
        maxv = N.max(subim_src)
        maxx, maxy = N.unravel_index(N.argmax(subim_src), subim_src.shape)
                                        # fit gaussian around this posn
        blc = N.zeros(2,dtype=int); trc = N.zeros(2,dtype=int)
        n, m = subim_src.shape[0:2]
        bm_pix = N.array([img.pixel_beam()[0]*fwsig, img.pixel_beam()[1]*fwsig, img.pixel_beam()[2]])
        ssubimsize = max(int(N.round(N.max(bm_pix[0:2])*2))+1, 5)
        blc[0] = max(0, maxx - (ssubimsize-1) // 2); blc[1] = max(0, maxy - (ssubimsize - 1) // 2)
        trc[0] = min(n - 1, maxx + (ssubimsize - 1) // 2); trc[1] = min(m - 1, maxy + (ssubimsize - 1) // 2)
        s_imsize = trc - blc + 1

        p_ini = [maxv, maxx-blc[0], maxy-blc[1], bm_pix[0]/fwsig*1.3, bm_pix[1]/fwsig*1.1, bm_pix[2]*2]
        data = subim_src[blc[0]:blc[0]+s_imsize[0], blc[1]:blc[1]+s_imsize[1]]
        smask = mask[blc[0]:blc[0]+s_imsize[0], blc[1]:blc[1]+s_imsize[1]]
        rmask = N.where(smask==isrc, False, True)
        x_ax, y_ax = N.indices(data.shape)

        if N.sum(~rmask) >=6:
            para, _ = func.fit_gaus2d(data, p_ini, x_ax, y_ax, rmask)
            if (0.0<=para[1]<s_imsize[0]) and (0.0<=para[2]<s_imsize[1]) and para[3]<s_imsize[0] and para[4]<s_imsize[1]:
                maxpeak = para[0]
                posn = para[1:3] + blc + delc
            else:
                # Fit rejected: take both the peak and its position from the
                # maximum of the model
                maxpeak = maxv
                posn = N.array([maxx, maxy]) + N.array(delc)
        else:
            maxpeak = maxv
            posn = N.unravel_index(N.argmax(data*~rmask), data.shape)+N.array(delc) +blc

        # calculate peak by bilinear interpolation around centroid
        # First check that moment analysis gave a valid position. If not, use
        # posn from gaussian fit instead.
        if N.isnan(mompara[1]):
            mompara[1] = posn[0] - delc[0]
        if N.isnan(mompara[2]):
            mompara[2] = posn[1] - delc[1]

        interp_x = float(mompara[1])
        interp_y = float(mompara[2])
        orig_interp_x = interp_x
        orig_interp_y = interp_y
        can_bilinear = subim_src.shape[0] >= 2 and subim_src.shape[1] >= 2
        if can_bilinear:
            interp_x = min(max(interp_x, 0.0), subim_src.shape[0] - 1.0)
            interp_y = min(max(interp_y, 0.0), subim_src.shape[1] - 1.0)
            x1 = int(N.floor(interp_x))
            y1 = int(N.floor(interp_y))
            x1 = min(max(x1, 0), subim_src.shape[0] - 2)
            y1 = min(max(y1, 0), subim_src.shape[1] - 2)
            xind = slice(x1, x1+2, 1)
            yind = slice(y1, y1+2, 1)
            mask_patch = mask[xind, yind]
            t = interp_x - x1
            u = interp_y - y1
        else:
            x1 = min(max(int(N.round(interp_x)), 0), subim_src.shape[0] - 1)
            y1 = min(max(int(N.round(interp_y)), 0), subim_src.shape[1] - 1)
            xind = slice(x1, x1+1, 1)
            yind = slice(y1, y1+1, 1)
            mask_patch = mask[xind, yind]
            t = 0.0
            u = 0.0

        if (orig_interp_x != interp_x) or (orig_interp_y != interp_y):
            mylog.debug('Clipped source centroid for interpolation from '
                        + repr((orig_interp_x, orig_interp_y)) + ' to '
                        + repr((interp_x, interp_y)) + ' in island '
                        + str(isl.island_id))

        patch_is_full = mask_patch.shape == (2, 2) and N.all(mask_patch == isrc)
        if img.opts.flag_smallsrc and (not patch_is_full):
            mylog.debug('Island = '+str(isl.island_id))
            mylog.debug('Mask = '+repr(mask_patch)+'xind, yind, x1, y1 = '
                        + repr(xind)+' '+repr(yind)+' '+repr(x1)+' '+repr(y1))
        if can_bilinear:
            try:
                s_peak=((1.0-t)*(1.0-u)*subim_src[x1,y1]+
                        t*(1.0-u)*subim_src[x1+1,y1]+
                        t*u*subim_src[x1+1,y1+1]+
                        (1.0-t)*u*subim_src[x1,y1+1])
            except IndexError:
                # Interpolation failed because source lies on the border after
                # clipping the centroid into the available image support.
                s_peak = subim_src[x1, y1]
        else:
            # Degenerate 1-pixel support cannot provide a 2x2 interpolation patch.
            s_peak = subim_src[x1, y1]
        if (not img.opts.flag_smallsrc) and (not patch_is_full):
            mylog.debug('Speak '+repr(s_peak)+'Mompara = '+repr(mompara))
            mylog.debug('x1, y1 : '+repr(x1)+', '+repr(y1))

        # Don't let s_peak fall too far below the normalized peak (this can
        # happen when, e.g., the centroid falls outside of the source)
        # Gaussian peak from pixel sum and FWHMs: sum / (2*pi*sigma_x*sigma_y), sigma = FWHM/fwsig
        norm_peak = mompara[0] * bmar_p * fwsig**2 / (2.0 * N.pi * mompara[3] * mompara[4])
        if s_peak < norm_peak/2.0:
            s_peak = norm_peak/2.0

        # convert pixels to coords
        try:
            sra, sdec = img.pix2sky([mompara[1]+delc[0], mompara[2]+delc[1]])
            mra, mdec = img.pix2sky(posn)
        except RuntimeError:
            # Invalid pixel wcs coordinate
            sra, sdec = 0.0, 0.0
            mra, mdec = 0.0, 0.0

        # "deconvolve" the sizes
        gaus_c = [mompara[3], mompara[4], mompara[5]]
        gaus_bm = [bm_pix[0], bm_pix[1], bm_pix[2]]
        gaus_dc, err = func.deconv2(gaus_bm, gaus_c)
        deconv_size_sky = img.pix2gaus(gaus_dc, [mompara[1]+delc[0], mompara[2]+delc[1]])
        deconv_size_sky_uncorr = img.pix2gaus(gaus_dc, [mompara[1]+delc[0], mompara[2]+delc[1]], use_wcs=False)

        # update all objects etc
        tot = 0.0
        totE = 0.0
        for g in g_sublist:
            tot += g.total_flux
            totE += g.total_fluxE
        size_pix = [mompara[3], mompara[4], mompara[5]]
        size_sky = img.pix2gaus(size_pix, [mompara[1]+delc[0], mompara[2]+delc[1]])
        size_sky_uncorr = img.pix2gaus(size_pix, [mompara[1]+delc[0], mompara[2]+delc[1]], use_wcs=False)

        # Estimate uncertainties in source size and position due to
        # errors in the constituent Gaussians using a Monte Carlo technique.
        # Sum with Condon (1997) errors in quadrature.
        plist = mompara.tolist() + [tot]
        plist[0] = s_peak
        plist[3] /= fwsig
        plist[4] /= fwsig
        # mompara[5] is a position angle (from +y), but get_errors expects the
        # fit-parameter convention (angle from the x axis) and converts it
        # with corrected_size(), which subtracts 90 deg. Convert back here.
        plist[5] += 90.0
        errors = func.get_errors(img, plist, isl.rms)

        if img.opts.do_mc_errors:
            nMC = 200
            mompara0_MC = N.zeros(nMC, dtype=N.float32)
            mompara1_MC = N.zeros(nMC, dtype=N.float32)
            mompara2_MC = N.zeros(nMC, dtype=N.float32)
            mompara3_MC = N.zeros(nMC, dtype=N.float32)
            mompara4_MC = N.zeros(nMC, dtype=N.float32)
            mompara5_MC = N.zeros(nMC, dtype=N.float32)
            for i in range(nMC):
                # Reconstruct source from component Gaussians. Draw the Gaussian
                # parameters from random distributions given by their errors.
                subim_src_MC = self.make_subim(subn, subm, g_sublist, delc, mc=True)

                try:
                    mompara_MC = func.momanalmask_gaus(subim_src_MC, mask, isrc, bmar_p, True)
                    mompara0_MC[i] = mompara_MC[0]
                    mompara1_MC[i] = mompara_MC[1]
                    mompara2_MC[i] = mompara_MC[2]
                    mompara3_MC[i] = mompara_MC[3]
                    mompara4_MC[i] = mompara_MC[4]
                    mompara5_MC[i] = mompara_MC[5]
                except:
                    mompara0_MC[i] = N.nan
                    mompara1_MC[i] = N.nan
                    mompara2_MC[i] = N.nan
                    mompara3_MC[i] = N.nan
                    mompara4_MC[i] = N.nan
                    mompara5_MC[i] = N.nan

            # Estimate positional errors robustly to avoid outliers.
            mompara1E = robust_mc_std(mompara1_MC)
            mompara2E = robust_mc_std(mompara2_MC)

            mompara3E = N.nanstd(mompara3_MC)
            mompara3E = min(mompara3E, 2.0*mompara[3]) # Don't let errors get too large

            mompara4E = N.nanstd(mompara4_MC)
            mompara4E = min(mompara4E, 2.0*mompara[4]) # Don't let errors get too large

            # Use circular statistics for Position Angle error.
            valid_mompara5_MC = mompara5_MC[N.isfinite(mompara5_MC)]
            if len(valid_mompara5_MC) > 0:
                mompara5E = circstd(valid_mompara5_MC, high=180.0, low=0.0)
                if not N.isfinite(mompara5E):
                    mompara5E = 90.0
                else:
                    mompara5E = min(mompara5E, 90.0)
            else:
                mompara5E = N.nan

        else:
            mompara1E = 0.0
            mompara2E = 0.0
            mompara3E = 0.0
            mompara4E = 0.0
            mompara5E = 0.0

        # Now add MC errors in quadrature with Condon (1997) errors
        size_skyE = [sqrt(mompara3E**2 + errors[3]**2) * sqrt(cdeltsq),
                     sqrt(mompara4E**2 + errors[4]**2) * sqrt(cdeltsq),
                     sqrt(mompara5E**2 + errors[5]**2)]

        sraE =  sqrt(mompara1E**2 + errors[1]**2) * img.wcs_obj.acdelt[0]
        sdecE = sqrt(mompara2E**2 + errors[2]**2) * img.wcs_obj.acdelt[1]

        # Calculate errors for the deconvolved axes using the standard law of error propagation.
        # Assuming theta_dec = sqrt(theta_obs^2 - theta_beam^2) and a negligible error in beam size,
        # propagating the uncertainty yields: delta_theta_dec = delta_theta_obs * (theta_obs / theta_dec).
        deconv_size_skyE = [0.0, 0.0, 0.0]

        # Major axis error
        if deconv_size_sky[0] > 0.0:
            deconv_size_skyE[0] = size_skyE[0] * (size_sky[0] / deconv_size_sky[0])
        else:
            # Fallback for a point-like source
            deconv_size_skyE[0] = size_skyE[0]  

        # Minor axis error
        if deconv_size_sky[1] > 0.0:
            deconv_size_skyE[1] = size_skyE[1] * (size_sky[1] / deconv_size_sky[1])
        else:
            # Fallback for a point-like source
            deconv_size_skyE[1] = size_skyE[1]

        # Position Angle error is unchanged as a reasonable approximation
        deconv_size_skyE[2] = size_skyE[2]

        # Find aperture flux
        if img.opts.aperture_posn == 'centroid':
            aper_pos = [mompara[1]+delc[0], mompara[2]+delc[1]]
        else:
            aper_pos = posn
        aper_flux, aper_fluxE = func.ch0_aperture_flux(img, aper_pos, img.aperture)

        isl_id = isl.island_id
        source_prop = list(['M', [tot, totE], [s_peak, isl.rms], [maxpeak, isl.rms],
                      [aper_flux, aper_fluxE], [[sra, sdec],
                      [sraE, sdecE]], [[mra, mdec], [sraE, sdecE]], [size_sky, size_skyE], [size_sky_uncorr, size_skyE],
                      [deconv_size_sky, deconv_size_skyE], [deconv_size_sky_uncorr, deconv_size_skyE], isl.bbox, len(g_sublist),
                      isl_id, g_sublist])
        source = Source(img, source_prop)

        src_index += 1
        for g in g_sublist:
            g.source_id = src_index
            g.code = 'M'
        source.source_id = src_index

        return src_index, source

##################################################################################################

    def make_subim(self, subn, subm, g_list, delc, mc=False):

        subim = N.zeros((subn, subm), dtype=N.float32)
        x, y = N.indices((subn, subm))
        for g in g_list:
            params = func.g2param(g)
            params[1] -= delc[0]; params[2] -= delc[1]
            if mc:
                # draw random variables from distributions given by errors
                params_err = func.g2param_err(g)
                for i in range(len(params)):
                    # A non-finite error (e.g. E_PA is NaN for a circular Gaussian, see get_errors) means "no scatter", not a NaN draw
                    scale = params_err[i] if N.isfinite(params_err[i]) else 0.0
                    mc_param = N.random.normal(loc=params[i], scale=scale)
                    params[i] = mc_param
            gau = func.gaus_2d(params, x, y)
            subim = subim + gau

        return subim

##################################################################################################

    def make_mask(self, isl, subn, subm, nsrc, src_id, g_list, delc):
                                        # define stuff for calculating gaussian
        boxx, boxy = isl.bbox
        subn = boxx.stop-boxx.start; subm = boxy.stop-boxy.start
        x, y = N.indices((subn, subm))
                                        # construct image of each source in the island
        src_image = N.zeros((subn, subm, nsrc), dtype=N.float32)
        for isrc in range(nsrc):
            if nsrc == 1:
                g_sublist = g_list
            else:
                posn = N.where(src_id == isrc)[0]
                g_sublist=[]
                for i in posn:
                    g_sublist.append(g_list[i])
            for g in g_sublist:
                params = func.g2param(g)
                params[1] -= delc[0]; params[2] -= delc[1]
                gau = func.gaus_2d(params, x, y)
                src_image[:,:,isrc] = src_image[:,:,isrc] + gau
                                        # mark each pixel as belonging to one source
                                        # just compare value, should compare with sigma later
        mask = N.argmax(src_image, axis=2) + src_id
        orig_mask = isl.mask_active
        mask[N.where(orig_mask)] = -1

        return mask


##################################################################################################
#  Define class Source
##################################################################################################

class Source(object):
    """ Instances of this class store sources made from grouped gaussians. """

    def __init__(self, img, sourceprop):
        # Add attribute definitions needed for output
        self.source_id_def           = Int(doc="Source index", colname='Source_id')
        self.code_def                = String(doc='Source code S, C, or M', colname='S_Code')
        self.isl_mod_def             = String(doc="Island resize info if fit succeeded after shrinking/expanding", colname='Isl_mod')
        self.total_flux_def          = Float(doc="Total flux density (Jy)", colname='Total_flux', units='Jy')
        self.total_fluxE_def         = Float(doc="Error in total flux density (Jy)", colname='E_Total_flux',
                                    units='Jy')
        self.peak_flux_centroid_def  = Float(doc="Peak flux density per beam at centroid of emission (Jy/beam)",
                                    colname='Peak_flux_cen', units='Jy/beam')
        self.peak_flux_centroidE_def = Float(doc="Error in peak flux density per beam at centroid of emission (Jy/beam)",
                                    colname='E_Peak_flux_cen', units='Jy/beam')
        self.peak_flux_max_def       = Float(doc="Peak flux density per beam at posn of maximum emission (Jy/beam)",
                                    colname='Peak_flux', units='Jy/beam')
        self.peak_flux_maxE_def      = Float(doc="Error in peak flux density per beam at posn of max emission (Jy/beam)",
                                    colname='E_Peak_flux', units='Jy/beam')
        self.aperture_flux_def       = Float(doc="Total aperture flux density (Jy)", colname='Aperture_flux',
                                    units='Jy')
        self.aperture_fluxE_def      = Float(doc="Error in total aperture flux density (Jy)", colname='E_Aperture_flux',
                                    units='Jy')
        self.posn_sky_centroid_def   = List(Float(), doc="Posn (RA, Dec in deg) of centroid of source",
                                   colname=['RA', 'DEC'], units=['deg', 'deg'])
        self.posn_sky_centroidE_def  = List(Float(), doc="Error in posn (RA, Dec in deg) of centroid of source",
                                   colname=['E_RA', 'E_DEC'], units=['deg', 'deg'])
        self.posn_sky_max_def        = List(Float(), doc="Posn (RA, Dec in deg) of maximum emission of source",
                                   colname=['RA_max', 'DEC_max'], units=['deg', 'deg'])
        self.posn_sky_maxE_def       = List(Float(), doc="Error in posn (deg) of maximum emission of source",
                                   colname=['E_RA_max', 'E_DEC_max'], units=['deg', 'deg'])
        self.posn_pix_centroid_def   = List(Float(), doc="Position (x, y in pixels) of centroid of source",
                                   colname=['Xposn', 'Yposn'], units=['pix', 'pix'])
        self.posn_pix_centroidE_def  = List(Float(), doc="Error in position (x, y in pixels) of centroid of source",
                                   colname=['E_Xposn', 'E_Yposn'], units=['pix', 'pix'])
        self.posn_pix_max_def        = List(Float(), doc="Position (x, y in pixels) of maximum emission of source",
                                   colname=['Xposn_max', 'Yposn_max'], units=['pix', 'pix'])
        self.posn_pix_maxE_def       = List(Float(), doc="Error in position (pixels) of maximum emission of source",
                                   colname=['E_Xposn_max', 'E_Yposn_max'], units=['pix', 'pix'])
        self.size_sky_def            = List(Float(), doc="Shape of the source FWHM, BPA, deg",
                                   colname=['Maj', 'Min', 'PA'], units=['deg', 'deg',
                                  'deg'])
        self.size_skyE_def           = List(Float(), doc="Error on shape of the source FWHM, BPA, deg",
                                   colname=['E_Maj', 'E_Min', 'E_PA'], units=['deg', 'deg',
                                   'deg'])
        self.deconv_size_sky_def     = List(Float(), doc="Deconvolved shape of the source FWHM, BPA, deg",
                                   colname=['DC_Maj', 'DC_Min', 'DC_PA'], units=['deg', 'deg',
                                  'deg'])
        self.deconv_size_skyE_def    = List(Float(), doc="Error on deconvolved shape of the source FWHM, BPA, deg",
                                   colname=['E_DC_Maj', 'E_DC_Min', 'E_DC_PA'], units=['deg', 'deg',
                                  'deg'])
        self.size_sky_uncorr_def   = List(Float(), doc="Shape in image plane of the gaussian FWHM, PA, deg",
                          colname=['Maj_img_plane', 'Min_img_plane', 'PA_img_plane'], units=['deg', 'deg',
                          'deg'])
        self.size_skyE_uncorr_def  = List(Float(), doc="Error on shape in image plane of the gaussian FWHM, PA, deg",
                          colname=['E_Maj_img_plane', 'E_Min_img_plane', 'E_PA_img_plane'], units=['deg', 'deg',
                          'deg'])
        self.deconv_size_sky_uncorr_def = List(Float(), doc="Deconvolved shape in image plane of the gaussian FWHM, PA, deg",
                          colname=['DC_Maj_img_plane', 'DC_Min_img_plane', 'DC_PA_img_plane'], units=['deg', 'deg',
                          'deg'])
        self.deconv_size_skyE_uncorr_def = List(Float(), doc="Error on deconvolved shape in image plane of the gaussian FWHM, PA, deg",
                          colname=['E_DC_Maj_img_plane', 'E_DC_Min_img_plane', 'E_DC_PA_img_plane'], units=['deg', 'deg',
                          'deg'])
        self.rms_isl_def             = Float(doc="Island rms Jy/beam", colname='Isl_rms', units='Jy/beam')
        self.mean_isl_def            = Float(doc="Island mean Jy/beam", colname='Isl_mean', units='Jy/beam')
        self.total_flux_isl_def      = Float(doc="Island total flux from sum of pixels", colname='Isl_Total_flux', units='Jy')
        self.total_flux_islE_def     = Float(doc="Error on island total flux from sum of pixels", colname='E_Isl_Total_flux', units='Jy')
        self.gresid_rms_def          = Float(doc="Island rms in Gaussian residual image Jy/beam",
                                    colname='Resid_Isl_rms', units='Jy/beam')
        self.gresid_mean_def         = Float(doc="Island mean in Gaussian residual image Jy/beam",
                                    colname='Resid_Isl_mean', units='Jy/beam')
        self.sresid_rms_def          = Float(doc="Island rms in Shapelet residual image Jy/beam",
                                    colname='Resid_Isl_rms', units='Jy/beam')
        self.sresid_mean_def         = Float(doc="Island mean in Shapelet residual image Jy/beam",
                                    colname='Resid_Isl_mean', units='Jy/beam')
        self.ngaus_def               = Int(doc='Number of gaussians in the source', colname='N_gaus')
        self.island_id_def           = Int(doc="Serial number of the island", colname='Isl_id')
        self.bbox_def                = List(Instance(slice(0), or_none=False), doc = "")
        self.spec_indx_def = Float(doc = "Spectral index", colname='Spec_Indx', units=None)
        self.e_spec_indx_def = Float(doc = "Error in spectral index", colname='E_Spec_Indx', units=None)
        self.specin_flux_def = List(Float(), doc = "Total flux density, Jy", colname=['Total_flux'], units=['Jy'])
        self.specin_fluxE_def = List(Float(), doc = "Error in total flux density per channel, Jy", colname=['E_Total_flux'], units=['Jy'])
        self.specin_freq_def = List(Float(), doc = "Frequency per channel, Hz", colname=['Freq'], units=['Hz'])

        code, total_flux, peak_flux_centroid, peak_flux_max, aper_flux, posn_sky_centroid, \
                     posn_sky_max, size_sky, size_sky_uncorr, deconv_size_sky, \
                     deconv_size_sky_uncorr, bbox, ngaus, island_id, gaussians = sourceprop
        self.code = code
        self.total_flux, self.total_fluxE = total_flux
        self.peak_flux_centroid, self.peak_flux_centroidE = peak_flux_centroid
        self.peak_flux_max, self.peak_flux_maxE = peak_flux_max
        self.posn_sky_centroid, self.posn_sky_centroidE = posn_sky_centroid
        self.posn_sky_max, self.posn_sky_maxE = posn_sky_max
        self.size_sky, self.size_skyE = size_sky
        self.size_sky_uncorr, self.size_skyE_uncorr = size_sky_uncorr
        self.deconv_size_sky, self.deconv_size_skyE = deconv_size_sky
        self.deconv_size_sky_uncorr, self.deconv_size_skyE_uncorr = deconv_size_sky_uncorr
        self.bbox = bbox
        self.ngaus = ngaus
        self.island_id = island_id
        self.gaussians = gaussians
        mods = []
        for g in gaussians:
            m = getattr(g, 'isl_mod', '')
            if m and m not in mods:
                mods.append(m)
        self.isl_mod = '; '.join(mods)
        self.rms_isl = img.islands[island_id].rms
        self.mean_isl = img.islands[island_id].mean
        self.total_flux_isl = img.islands[island_id].total_flux
        self.total_flux_islE = img.islands[island_id].total_fluxE
        self.jlevel = img.j
        self.aperture_flux, self.aperture_fluxE =  aper_flux
