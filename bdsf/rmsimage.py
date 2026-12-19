"""Module rmsimage.

Defines operation Op_rmsimage which calculates mean and
rms maps.

The current implementation will handle both 2D and 3D images,
where for 3D case it will calculate maps for each plane (=
Stokes images).
"""
import os
from math import sqrt, log, floor, ceil
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy import interpolate, ndimage

from .image import Op
from . import has_pl
from . import const
from . import mylogger
from . import functions as func
from .functions import read_image_from_file
from . import multi_proc as mp


def mapcoord_threaded(a, axs, *args, ncores=None, **kwargs):
    """Threaded map_coordinates on cartesian coordinate grid (meshgrid)

    :param a: Array to be regridded

    :param axs: List of axes onto which to regrid. Result is gridded
    to equivalent of meshgrid(*axs)

    """
    def tworker_fallback(i, cl1):
        cl = np.meshgrid(*([cl1]+axs[1:]))[-1::-1]
        start, end = indices[i], indices[i+1]
        out_slice = [slice(None)] * output.ndim
        out_slice[1] = slice(start, end)
        ndimage.map_coordinates(a, cl, prefilter=False, output=output[tuple(out_slice)], *args, **kwargs)

    def tworker_tiled(r0, r1):
        start0, end0 = r0
        start1, end1 = r1
        
        sub_ax0 = ax0[start0:end0]
        sub_ax1 = ax1[start1:end1]
        
        h = end1 - start1
        w = end0 - start0
        
        # Allocate a contiguous float64 array and use 
        # lossless numpy broadcasting
        coords = np.empty((2, h, w), dtype=np.float64)
        coords[0, :, :] = sub_ax1[:, None]  # Y-axis
        coords[1, :, :] = sub_ax0[None, :]  # X-axis
        
        out_slice = (slice(start1, end1), slice(start0, end0))
        
        ndimage.map_coordinates(
            a, coords, 
            prefilter=False, 
            output=output[out_slice], 
            *args, **kwargs
        )


    if ncores is None:
        ncores = mp.nproc()

    output = kwargs.pop("output", None)
    order = kwargs.get("order", 3)
    mode = kwargs.get("mode", "constant")
    
    # Filter the original image only once in the main thread
    if order > 1:
        a = ndimage.spline_filter(a, order, output=np.float64, mode=mode)

    # Fallback for 3D cases
    if len(axs) > 2:
        if output is None:
            shape = [len(axs[1]), len(axs[0])] + [len(ax) for ax in axs[2:]]
            out_dtype = np.float64 if order > 1 else a.dtype
            output = np.empty(shape, dtype=out_dtype)
        
        chunks = np.array_split(axs[0], ncores)
        chunk_sizes = [len(c) for c in chunks]
        indices = [0] + np.cumsum(chunk_sizes).tolist()

        with ThreadPoolExecutor(max_workers=ncores) as te:
            futures = [te.submit(tworker_fallback, i, chunk) for i, chunk in enumerate(chunks)]
            for f in futures:
                f.result() # Re-raise exceptions if any occurred in the threads
        return output

    # Cache blocking (tiling)
    ax0, ax1 = axs[0], axs[1]
    len0, len1 = len(ax0), len(ax1)
    
    if output is None:
        output = np.empty((len1, len0), dtype=np.float32)

    # Aim to split the image to generate enough tasks for all cores
    ideal_tile_size = int(max(len0, len1) / (np.sqrt(ncores) or 1))
    
    # Limit the tile size: 
    # max 1000: to avoid evicting data from the CPU L3 cache (~16 MB)
    # min 100:  so the Python array creation overhead doesn't exceed computation time
    tile_size = max(100, min(1000, ideal_tile_size))
    
    # Generate coordinate ranges for individual tiles
    ranges_0 = [(i, min(i + tile_size, len0)) for i in range(0, len0, tile_size)]
    ranges_1 = [(i, min(i + tile_size, len1)) for i in range(0, len1, tile_size)]
    
    # Prepare coordinate pairs to eliminate task assignment delays
    tasks = [(r0, r1) for r1 in ranges_1 for r0 in ranges_0]

    # If the image is very small, run it in the main thread, 
    # bypassing ThreadPoolExecutor
    if len(tasks) == 1:
        tworker_tiled(tasks[0][0], tasks[0][1])
    else:
        with ThreadPoolExecutor(max_workers=ncores) as te:
            futures = [te.submit(tworker_tiled, r0, r1) for r0, r1 in tasks]
            for f in futures:
                f.result() # Catches any potential exceptions raised in threads

    return output

class Op_rmsimage(Op):
    """Calculate rms & noise maps

    Prerequisites: Module preprocess should be run first.
    """
    def __call__(self, img):
        mylog = mylogger.logging.getLogger("PyBDSF."+img.log+"RMSimage")
        mylogger.userinfo(mylog, "Calculating background rms and mean images")
        if img.opts.polarisation_do:
            pols = ['I', 'Q', 'U', 'V']
            ch0_images = [img.ch0_arr, img.ch0_Q_arr, img.ch0_U_arr, img.ch0_V_arr]
            cmeans = [img.clipped_mean] + img.clipped_mean_QUV
            crmss = [img.clipped_rms] + img.clipped_rms_QUV
        else:
            pols = ['I'] # assume I is always present
            ch0_images = [img.ch0_arr]
            cmeans = [img.clipped_mean]
            crmss = [img.clipped_rms]

        mask = img.mask_arr
        opts = img.opts
        save_rms_box_plot = ((opts.save_rms_box_plot or opts.output_all) and not getattr(img, '_skip_rms_box_plot', False))
        rms_box_plot_skip_reason = None
        rms_box_plot_attempted = False
        cdelt = np.array(img.wcs_obj.acdelt[:2])

        # Determine box size for rms/mean map calculations.
        # If user specifies rms_box, use it. Otherwise, use either an
        # adaptive binning scheme that shrinks the box near
        # the brightest sources or estimate rms_box from bright sources.
        #
        # The adaptive scheme calculates the rms/mean map
        # at two different scales:
        #   1) using a large rms_box, set by size of largest source
        #   2) using a small rms_box, set by size of largest bright source
        # Then, the rms and mean values at a given point are determined
        # by a weighted average of the values in the maps at the two
        # scales.
        fwsig = const.fwsig
        min_adapt_threshold = 10.0
        if opts.adaptive_thresh is None:
            adapt_thresh = 50.0
            start_thresh = 500.0
        else:
            adapt_thresh = opts.adaptive_thresh
            if adapt_thresh < min_adapt_threshold:
                if opts.adaptive_rms_box and not img.waveletimage:
                    mylog.warning(f'adaptive_thresh = {adapt_thresh:g} is below the minimum allowed value '
                                  f'of {min_adapt_threshold:g}; using adaptive_thresh = {min_adapt_threshold:g} instead.')
                adapt_thresh = min_adapt_threshold
                opts.adaptive_thresh = min_adapt_threshold
            start_thresh = adapt_thresh
        brightsize = None
        isl_pos = []
        do_adapt = img.opts.adaptive_rms_box
        img.use_rms_map = None
        img.mean_map_type = None

        crms = crmss[0]
        # 'size' of brightest source
        kappa1 = 3.0
        # Calculate the full diameter of the brightest source in pixels.
        # Assume a 2D Gaussian beam profile: I_max * exp(-r^2 / (2*sigma^2))
        # The formula finds the diameter 2r where the brightness drops to 3x the noise level
        # (kappa1 * crms). Solving for 2r gives: 2 * sigma * sqrt(2 * ln(I_max / (3 * sigma_noise)))
        try:
            brightsize = round(2.*img.beam[0]/abs(cdelt[0])/fwsig*
                               sqrt(2.*log(img.max_value/(kappa1*crms))))
        # Fallback: 2-sigma beam
        # If the image contains no sources, `img.max_value` might be 
        # smaller than the noise threshold (kappa1 * crms). This would make the fraction < 1, 
        # causing `log()` to return a negative number, and `sqrt()` to raise a math domain error.
        except (ValueError, ZeroDivisionError):
            brightsize = round(2.*img.beam[0]/abs(cdelt[0])/fwsig)

        mylog.info('Estimated size of brightest source (pixels) = '+str(brightsize))

        # Using clipped mean and rms and a starting threshold of 500 sigma,
        # search for bright sources. If fewer than 5 are found, reduce
        # threshold until limit set by adapt_thresh is hit.
        cmean = cmeans[0]
        image = ch0_images[0]
        shape = image.shape
        isl_size_bright = []
        threshold = start_thresh
        rank = len(shape)
        connectivity = ndimage.generate_binary_structure(rank, rank)
        if do_adapt:
            while len(isl_size_bright) < 5 and threshold >= adapt_thresh:
                isl_size_bright=[]
                isl_maxposn = []
                isl_area_highthresh = []
                if img.masked:
                    act_pixels = ~mask
                    act_pixels[~mask] = (image[~mask]-cmean)/threshold >= crms
                else:
                    act_pixels = (image-cmean)/threshold >= crms
                threshold *= 0.8
                labels, count = ndimage.label(act_pixels, connectivity)
                slices = ndimage.find_objects(labels)
                for idx, s in enumerate(slices):
                    isl_size_bright.append(max([s[0].stop-s[0].start, s[1].stop-s[1].start]))
                    size_area = (labels[s] == idx+1).sum()/img.pixel_beamarea()*2.0
                    isl_area_highthresh.append(size_area)
                    isl_maxposn.append(tuple(np.array(np.unravel_index(np.nanargmax(np.where(labels[s] == idx+1, image[s], -np.inf)), image[s].shape))+
                                        np.array((s[0].start, s[1].start))))

        # Check islands found above at thresh_isl threshold to determine if
        # the bright source is embedded inside a large island or not. If it is,
        # exclude it from the bright-island list. Also find the size of the
        # largest island at this threshold to set the large-scale rms_box
        threshold = 10.0
        if img.masked:
            act_pixels = ~mask
            act_pixels[~mask] = (image[~mask]-cmean)/threshold >= crms
        else:
            act_pixels = (image-cmean)/threshold >= crms
        labels, _ = ndimage.label(act_pixels, connectivity)
        slices = ndimage.find_objects(labels)
        isl_size = []
        isl_size_highthresh = []
        for idx, s in enumerate(slices):
            isl_size += [s[0].stop-s[0].start, s[1].stop-s[1].start]
            if do_adapt and len(isl_maxposn) > 0:
                isl_maxposn_lowthresh = tuple(np.array(np.unravel_index(np.nanargmax(np.where(labels[s] == idx+1, image[s], -np.inf)), image[s].shape)) +
                                          np.array((s[0].start, s[1].start)))

                # Find high-threshold islands belonging to the current low-threshold island
                bright_candidates = [i for i, p in enumerate(isl_maxposn) if labels[p] == idx + 1]

                if bright_candidates:
                    # The peak of the low-threshold island is, by construction, the peak of
                    # one of the candidates, so that candidate is the one to use.
                    bright_indx = isl_maxposn.index(isl_maxposn_lowthresh)
                    isl_area_lowthresh = (labels[s] == idx+1).sum()/img.pixel_beamarea()*2.0

                    if (isl_area_lowthresh < 25.0 or
                            isl_area_lowthresh / isl_area_highthresh[bright_indx] < 8.0):
                        isl_pos.append(isl_maxposn_lowthresh)
                        isl_size_highthresh.append(isl_size_bright[bright_indx])

        if len(isl_size) == 0:
            max_isl_size = 0.0
        else:
            max_isl_size = max(isl_size)
        mylog.info('Maximum extent of largest 10-sigma island using clipped rms (pixels) = '+str(max_isl_size))
        if len(isl_size_highthresh) == 0:
            max_isl_size_highthresh = 0.0
        else:
            max_isl_size_highthresh = max(isl_size_highthresh)

        if hasattr(img, '_adapt_rms_isl_pos'):
            isl_pos = img._adapt_rms_isl_pos # set isl_pos to existing value (for wavelet analysis)
        if len(isl_pos) == 0:
            # No bright sources found
            if do_adapt and not img.waveletimage:
                if len(isl_maxposn) == 0:
                    reason = 'no peaks above %g sigma were found' % adapt_thresh
                else:
                    reason = ('%d peak(s) above %g sigma were found, but none qualified '
                              'as an isolated bright source' % (len(isl_maxposn), adapt_thresh))
                mylog.warning('adaptive_rms_box=True, but %s. Adaptive scaling of rms_box '
                              'is disabled; a single-scale rms_box is used.' % reason)
            do_adapt = False
        else:
            img._adapt_rms_isl_pos = isl_pos
        min_size_allowed = int(img.pixel_beam()[0]*9.0)

        if opts.rms_box is None or (opts.rms_box_bright is None and do_adapt):
            if do_adapt:
                bsize = int(max(brightsize, min_size_allowed, max_isl_size_highthresh*2.0))
            else:
                bsize = int(max(brightsize, min_size_allowed, max_isl_size*2.0))
            bsize2 = int(max(min(image.shape)/10.0, max_isl_size*5.0))
            if bsize % 10 == 0: bsize += 1
            if bsize2 < min_size_allowed:
                bsize2 = min_size_allowed
            if bsize2 % 10 == 0: bsize2 += 1
            bstep = round(min(bsize/3., min(shape)/10.))
            bstep2 = round(min(bsize2/3., min(shape)/10.))
            if opts.rms_box_bright is None:
                img.rms_box_bright = (bsize, bstep)
            else:
                img.rms_box_bright = opts.rms_box_bright
            if opts.rms_box is None:
                img.rms_box = (bsize2, bstep2)
            else:
                img.rms_box = opts.rms_box
        else:
            if do_adapt:
                img.rms_box_bright = opts.rms_box_bright
                img.rms_box = opts.rms_box
            else:
                img.rms_box_bright = opts.rms_box
                img.rms_box = opts.rms_box

        if opts.kappa_clip is None:
            kappa = -img.pixel_beamarea()
        else:
            kappa = img.opts.kappa_clip

        if do_adapt:
            map_opts = (kappa, img.rms_box_bright, opts.spline_rank)
        else:
            map_opts = (kappa, img.rms_box, opts.spline_rank)

        external_maps_supplied = (
            opts.rmsmean_map_filename is not None
            and len(opts.rmsmean_map_filename) != 0
        )
        for ipol, pol in enumerate(pols):
            data = ch0_images[ipol]
            mean = np.zeros(data.shape, dtype=np.float32)
            rms  = np.zeros(data.shape, dtype=np.float32)
            if len(pols) > 1:
                pol_txt = ' (' + pol + ')'
            else:
                pol_txt = ''

            ## calculate rms/mean maps if needed
            if (not external_maps_supplied
                    and ((opts.rms_map is not False) or
                        (opts.mean_map not in ['zero', 'const']))
                    and img.rms_box[0] > min(image.shape)/4.0):
            # rms box is too large - just use constant rms and mean
                if pol == 'I' and save_rms_box_plot:
                    rms_box_plot_skip_reason = ('rms_box is larger than 1/4 of the image size; constant background rms and mean are used')
                self.output_rmsbox_size(img)
                mylogger.userinfo(mylog, 'Size of rms_box larger than 1/4 of image size')
                mylogger.userinfo(mylog, 'Using constant background rms and mean')
                img.use_rms_map = False
                img.mean_map_type = 'const'
            else:
                if opts.rmsmean_map_filename is not None and len(opts.rmsmean_map_filename)!=0:
                    if pol == 'I' and save_rms_box_plot:
                        rms_box_plot_skip_reason = ('external rms/mean maps were supplied via rmsmean_map_filename; no RMS boxes were computed')

                # from astropy.io import fits as pyfits
                    def CheckShape(A):
                        if len(A.shape)!=4:
                            raise RuntimeError("Array shape should be len 4 (nch,npol,nx,ny)")
                        if A.shape[0]!=1:
                            raise RuntimeError("Array should be single channel")
                        if A.shape[1]!=1:
                            raise RuntimeError("Array should be single pol")

                    mean_fits_name,rms_fits_name=opts.rmsmean_map_filename

                    mylogger.userinfo(mylog, "Skipping mean and rms image computation as external images supplied")
                    mylogger.userinfo(mylog, "   Opening mean image: %s"%mean_fits_name)
                    # mean = pyfits.open(mean_fits_name, mode="readonly")[0].data
                    mean, hdr = read_image_from_file(mean_fits_name, img, img.indir)
                    CheckShape(mean); mean = mean[0,0]
                    mylogger.userinfo(mylog, "   Opening rms image: %s"%rms_fits_name)
                    # rms = pyfits.open(rms_fits_name, mode="readonly")[0].data
                    rms, hdr = read_image_from_file(rms_fits_name, img, img.indir)
                    CheckShape(rms); rms = rms[0,0]
                    # External maps are authoritative by default. Respect user options.
                    if pol == 'I':
                        if opts.rms_map is None:
                            img.use_rms_map = True

                        if opts.mean_map == 'default':
                            img.mean_map_type = 'map'

                elif (opts.rms_map is not False) or (opts.mean_map not in ['zero', 'const']):
                    if ipol == 0:
                        # Logged only here: this is the only branch that computes
                        # per-box clipped statistics, and only once (not per polarisation)
                        if kappa > 0:
                            mylog.info('Background statistics: noise assumed Gaussian and stationary within each '
                                       f'rms_box. Clipping threshold fixed at kappa_clip = {kappa}; correlation between '
                                       'pixels is not taken into account.')
                        else:
                            mylog.info('Background statistics: noise assumed Gaussian and stationary within each '
                                       'rms_box, correlated only on the scale of the restoring beam (one independent '
                                       f'sample per beam area, A_beam = {-kappa:.1f} pixels).')
                            mylog.info('Clipping threshold: recomputed at every clipping iteration as '
                                       'kappa = sqrt(2) * erfcinv(1 / (2 * N_eff)), with N_eff = N_pix / A_beam, '
                                       'where N_pix is the number of pixels still unclipped in that iteration '
                                       '(not the number of pixels in the rms_box), and with a minimum of 3.0.')
                        mylog.info('The clipped rms is corrected for the truncation of a Gaussian distribution at '
                                   '+/- kappa * sigma. The effect of pixel correlation on the rms estimate is not '
                                   'corrected, so it may be less accurate if the noise correlation differs from the '
                                   'restoring beam (e.g. resampled, smoothed or mosaicked images, strong sidelobes) or '
                                   'if rms_box contains only a few beams.')
                    if do_adapt and ipol == 0 and not img.waveletimage:
                        # Only report adaptive scaling once we know the
                        # rms/mean maps are actually computed with it
                        mylogger.userinfo(mylog, "Using adaptive scaling of rms_box")
                    if len(data.shape) == 2:   ## 2d case
                        mean, rms = self.calculate_maps(img, data, mean, rms, mask, map_opts, do_adapt=do_adapt,
                                        bright_pt_coords=isl_pos, rms_box2=img.rms_box,
                                        logname="PyBDSF."+img.log, ncores=img.opts.ncores)
                        if pol == 'I' and save_rms_box_plot:
                            if img.use_rms_map is False:
                                rms_box_plot_skip_reason = ('RMS-map calculation fell back to constant background values after increasing the rms box size')
                            else:
                                self.save_rms_box_plot(img, data, self._last_rms_box_plot_info)
                                rms_box_plot_attempted = True
                    elif len(data.shape) == 3: ## 3d case
                        if not isinstance(mask, np.ndarray):
                            mask = np.zeros(data.shape[0], dtype=bool)
                        for i in range(data.shape[0]):
                        ## iterate each plane
                            mean, rms = self.calculate_maps(img, data[i], mean[i], rms[i], mask[i], map_opts,
                                            do_adapt=do_adapt, bright_pt_coords=isl_pos,
                                            rms_box2=img.rms_box, logname="PyBDSF."+img.log,
                                            ncores=img.opts.ncores)
                            
                            if pol == 'I' and save_rms_box_plot:
                                if img.use_rms_map is False:
                                    rms_box_plot_skip_reason = ('RMS-map calculation fell back to constant background values after increasing the rms box size')
                                else:
                                    self.save_rms_box_plot(img, data[i], self._last_rms_box_plot_info, plane_index=i)
                                    rms_box_plot_attempted = True
                    else:
                        mylog.critical('Image shape not handleable' + pol_txt)
                        raise RuntimeError("Can't handle array of this shape" + pol_txt)
                    self.output_rmsbox_size(img)
                    if do_adapt:
                        mylogger.userinfo(mylog, 'Number of sources using small scale', str(len(isl_pos)))
                    mylog.info('Background rms and mean images computed' + pol_txt)

                elif pol == 'I' and save_rms_box_plot:
                    rms_box_plot_skip_reason = ("rms_map=False and mean_map is 'zero' or 'const'; no RMS/mean maps were computed")

                ## check if variation of rms/mean maps is significant enough:
                #       check_rmsmap() sets img.use_rms_map
                #       check_meanmap() sets img.mean_map_type
                if pol == 'I':
                    if opts.rms_map is None and img.use_rms_map is None:
                        if do_adapt and len(isl_pos) > 0:
                            # Always use 2d map if there is at least one bright
                            # source and adaptive scaling is desired
                            img.use_rms_map = True
                        else:
                            self.check_rmsmap(img, rms)
                    elif opts.rms_map is not None:
                        img.use_rms_map = opts.rms_map
                    if img.use_rms_map is False:
                        mylogger.userinfo(mylog, 'Using constant background rms')
                    else:
                        mylogger.userinfo(mylog, 'Using 2D map for background rms')

                    if opts.mean_map == 'default' and img.mean_map_type is None:
                        self.check_meanmap(img, mean)
                    elif opts.mean_map != 'default':
                        img.mean_map_type = opts.mean_map
                    if img.mean_map_type != 'map':
                        mylogger.userinfo(mylog, 'Using constant background mean')
                    else:
                        mylogger.userinfo(mylog, 'Using 2D map for background mean')

            ## if rms map is insignificant, or rms_map==False use const value
            if img.use_rms_map is False:
                if opts.rms_value is None:
                    rms[:]  = crmss[ipol]
                else:
                    rms[:]  = opts.rms_value
                mylogger.userinfo(mylog, 'Value of background rms' + pol_txt,
                                  '%.2e Jy/beam' % rms[0][0])
            else:
                rms_min = np.nanmin(rms)
                rms_max = np.nanmax(rms)
                mylogger.userinfo(mylog, 'Min/max values of background rms map' + pol_txt,
                                  '(%.2e, %.2e) Jy/beam' % (rms_min, rms_max))

            if img.mean_map_type != 'map':
                if opts.mean_map == 'zero' or img.mean_map_type == 'zero':
                    val = 0.0
                else:
                    val = cmeans[ipol]
                mean[:] = val
                mylogger.userinfo(mylog, 'Value of background mean' + pol_txt,
                                  str(round(val,5))+' Jy/beam')
            else:
                mean_min = np.nanmin(mean)
                mean_max = np.nanmax(mean)
                mylogger.userinfo(mylog, 'Min/max values of background mean map' + pol_txt,
                                  '(%.2e, %.2e) Jy/beam' % (mean_min, mean_max))

            if pol == 'I':
                # Apply mask to mean_map and rms_map by setting masked values to NaN
                if isinstance(mask, np.ndarray):
                    mean[mask] = np.nan
                    rms[mask] = np.nan

                img.mean_arr = mean
                img.rms_arr = rms

                if opts.savefits_rmsim or opts.output_all:
                    if img.waveletimage:
                        resdir = img.basedir + '/wavelet/background/'
                    else:
                        resdir = img.basedir + '/background/'
                    os.makedirs(resdir, exist_ok=True)
                    func.write_image_to_file(img.use_io, img.imagename + '.rmsd_I.fits', rms, img, resdir)
                    mylog.info('%s %s' % ('Writing ', resdir+img.imagename+'.rmsd_I.fits'))
                if opts.savefits_meanim or opts.output_all:
                    if img.waveletimage:
                        resdir = img.basedir + '/wavelet/background/'
                    else:
                        resdir = img.basedir + '/background/'
                    os.makedirs(resdir, exist_ok=True)
                    func.write_image_to_file(img.use_io, img.imagename + '.mean_I.fits', mean, img, resdir)
                    mylog.info('%s %s' % ('Writing ', resdir+img.imagename+'.mean_I.fits'))
                if opts.savefits_normim or opts.output_all:
                    if img.waveletimage:
                        resdir = img.basedir + '/wavelet/background/'
                    else:
                        resdir = img.basedir + '/background/'
                    os.makedirs(resdir, exist_ok=True)
                    rms_nonzero = rms.copy()
                    rms_nonzero[rms <= 0.0] = np.nan
                    func.write_image_to_file(img.use_io, img.imagename + '.norm_I.fits', (image-mean)/rms_nonzero, img, resdir)
                    mylog.info('%s %s' % ('Writing ', resdir+img.imagename+'.norm_I.fits'))
            else:
                img.__setattr__('mean_'+pol+'_arr', mean)
                img.__setattr__('rms_'+pol+'_arr', rms)

        if (save_rms_box_plot
                and not rms_box_plot_attempted
                and rms_box_plot_skip_reason is not None):
            mylog.warning('RMS-box PNG was requested but not generated: %s.', rms_box_plot_skip_reason)

        img.completed_Ops.append('rmsimage')
        return img

    def check_rmsmap(self, img, rms):
        """Calculates the statistics of the rms map and decides, when
        rms_map=None, whether to take the map (if variance
        is significant) or a constant value
        """

        mylog = mylogger.logging.getLogger("PyBDSF."+img.log+"Rmsimage.Checkrms  ")
        fw_pix = sqrt(img.pixel_beamarea())
        if img.masked:
            stdsub = np.std(rms[~img.mask_arr])
        else:
            stdsub = np.std(rms)

        rms_expect = img.clipped_rms/sqrt(2)/img.rms_box[0]*fw_pix
        mylog.debug('%s %10.6f %s' % ('Standard deviation of rms image = ', stdsub*1000.0, 'mJy'))
        mylog.debug('%s %10.6f %s' % ('Expected standard deviation = ', rms_expect*1000.0, 'mJy'))
        if stdsub > 1.1*rms_expect: # see https://github.com/lofar-astron/PyBDSF/pull/616
            img.use_rms_map = True
            mylogger.userinfo(mylog, 'Variation in rms image significant')
        else:
            img.use_rms_map = False
            mylogger.userinfo(mylog, 'Variation in rms image not significant')

        return img

    def check_meanmap(self, img, mean):
        """Calculates the statistics of the mean map and decides, when
        mean_map=None, whether to take the map (if variance
        is significant) or a constant value
        """

        mylog = mylogger.logging.getLogger("PyBDSF."+img.log+"Rmsimage.Checkmean ")
        fw_pix = sqrt(img.pixel_beamarea())
        if img.masked:
            stdsub = np.std(mean[~img.mask_arr])
        else:
            stdsub = np.std(mean)
        rms_expect = img.clipped_rms/img.rms_box[0]*fw_pix
        mylog.debug('%s %10.6f %s' % ('Standard deviation of mean image = ', stdsub*1000.0, 'mJy'))
        mylog.debug('%s %10.6f %s' % ('Expected standard deviation = ', rms_expect*1000.0, 'mJy'))

        # For mean map, use a higher threshold than for the rms map, as radio images
        # should rarely, if ever, have significant variations in the mean
        if stdsub > 5.0*rms_expect: # see https://github.com/lofar-astron/PyBDSF/pull/616
            img.mean_map_type = 'map'
            mylogger.userinfo(mylog, 'Variation in mean image significant')
        else:
            if img.confused and not img._pi:
                img.mean_map_type = 'zero'
            else:
                img.mean_map_type = 'const'
            mylogger.userinfo(mylog, 'Variation in mean image not significant')

        return img


    def calculate_maps(self, img, data, mean, rms, mask, map_opts, do_adapt,
                       bright_pt_coords=[], rms_box2=None,
                       logname=None, ncores=None):
        """Calls map_2d and checks for problems"""
        mylog = mylogger.logging.getLogger("PyBDSF."+img.log+"Rmsimage.Calcmaps ")
        rms_ok = False
        opts = img.opts
        kappa = map_opts[0]
        spline_rank = opts.spline_rank
        # Only the rms map falls back to linear interpolation to avoid negative
        # values; the mean map keeps the user's spline_rank
        mean_interp = spline_rank
        cache = {}
        while not rms_ok:
            self.map_2d(data, mean, rms, mask, *map_opts, do_adapt=do_adapt,
                        bright_pt_coords=bright_pt_coords, rms_box2=rms_box2,
                        logname=logname, ncores=ncores, cache=cache, mean_interp=mean_interp)
            # Only consider finite, unmasked pixels when checking the RMS map
            valid_pixels = np.isfinite(rms)
            if isinstance(mask, np.ndarray):
                valid_pixels &= ~mask

            n_valid = np.count_nonzero(valid_pixels)
            if n_valid == 0:
                # Nothing to check (e.g., a fully masked plane); accept the map as is, as was done before this check was added
                mylog.warning('No finite unmasked pixels in RMS map; skipping check for negative values')
                rms_ok = True
                break

            negative_pixels = valid_pixels & (rms < 0.0)
            if np.any(negative_pixels):
                rms_ok = False
                if (opts.rms_box_bright is None and do_adapt) or (opts.rms_box is None and not do_adapt):
                        # Increase box by 20%
                    if do_adapt:
                        new_width = int(img.rms_box_bright[0]*1.2)
                        if new_width == img.rms_box_bright[0]:
                            new_width = img.rms_box_bright[0] + 1
                        new_step = int(new_width/3.0)
                        img.rms_box_bright = (new_width, new_step)
                        if img.rms_box_bright[0] > min(img.ch0_arr.shape)/4.0:
                            mylogger.userinfo(mylog, 'Size of rms_box_bright larger than 1/4 of image size')
                            mylogger.userinfo(mylog, 'Using constant background rms and mean')
                            img.use_rms_map = False
                            img.rms_box = img.rms_box_bright
                            img.mean_map_type = 'const'
                            rms_ok = True
                        else:
                            map_opts = (kappa, img.rms_box_bright, spline_rank)
                    else:
                        new_width = int(img.rms_box[0]*1.2)
                        if new_width == img.rms_box[0]:
                            new_width = img.rms_box[0] + 1
                        new_step = int(new_width/3.0)
                        img.rms_box = (new_width, new_step)
                        if img.rms_box[0] > min(img.ch0_arr.shape)/4.0:
                            mylogger.userinfo(mylog, 'Size of rms_box larger than 1/4 of image size')
                            mylogger.userinfo(mylog, 'Using constant background rms and mean')
                            img.use_rms_map = False
                            img.mean_map_type = 'const'
                            rms_ok = True
                        else:
                            map_opts = (kappa, img.rms_box, spline_rank)

                else:
                    # User has specified box size, use order=1 to prevent negatives
                    if spline_rank > 1:
                        mylog.warning('Negative values found in rms map interpolated with spline_rank = %i' % spline_rank)
                        mylog.warning('Using spline_rank = 1 (bilinear interpolation) for the rms map instead; '
                                      'the mean map keeps spline_rank = %i' % mean_interp)
                        spline_rank = 1
                        if do_adapt:
                            map_opts = (kappa, img.rms_box_bright, spline_rank)
                        else:
                            map_opts = (kappa, img.rms_box, spline_rank)
                    else:
                        # We could be catastrophically wrong, or have a local problem with the
                        # interpolation. If the latter, we can rescue it by interpolating again
                        fraction = np.count_nonzero(negative_pixels) / n_valid
                        if fraction < 1e-3:
                            mylog.warning('Trying to interpolate for small fraction (%.2g) of negative rms values' % fraction)
                            ys,xs=rms.shape
                            xx, yy = np.meshgrid(np.arange(xs), np.arange(ys))
                            good = valid_pixels & ~negative_pixels
                            good_x = xx[good]
                            good_y = yy[good]
                            good_v = rms[good]
                            missing_x = xx[negative_pixels]
                            missing_y = yy[negative_pixels]
                            interp_values = interpolate.griddata((good_x, good_y), good_v, (missing_x, missing_y), method='nearest')
                            rms[missing_y, missing_x] = interp_values
                            rms_ok = True
                        else:
                            mylog.warning('Too many negative values in RMS map, baling out. Map will be found in %s/%s' % (img.basedir,img.imagename + '.rmsd_I_FAIL.fits'))
                            func.write_image_to_file(img.use_io, img.imagename + '.rmsd_I_FAIL.fits', rms, img, img.basedir)
                            raise RuntimeError('RMS map has negative values')
            else:
                rms_ok = True

        return mean, rms


    def map_2d(self, arr, out_mean, out_rms, mask=False,
               kappa=3, box=None, rms_interp=1, do_adapt=False,
               bright_pt_coords=None, rms_box2=None, logname='', ncores=None, cache=None, mean_interp=None):
        """Calculate mean&rms maps and store them into provided arrays

        Parameters:
        arr: 2D array with data
        out_mean, out_rms: 2D arrays where to store calculated maps
        mask: mask
        kappa: clipping value for rms/mean calculations
        box: tuple of (box_size, box_step) for calculating map
        rms_interp: order of interpolating spline used to interpolate
                the calculated rms map (and the mean map, unless
                mean_interp is given)
        do_adapt: use adaptive binning
        bright_pt_coords: coordinates of bright sources, used with do_adapt
                to weight the maps towards the small-scale values
        rms_box2: tuple of (box_size, box_step) for calculating the
                large-scale map, used with do_adapt
        logname: prefix of the logger name
        ncores: number of cores to use
        cache: optional dict passed to rms_mean_map() to reuse maps computed
                for the same (box, kappa); must only be shared between calls
                with the same arr and mask
        mean_interp: order of interpolating spline used to interpolate
                the calculated mean map. If None (default), the value of
                rms_interp is used
        """
        if mean_interp is None:
            mean_interp = rms_interp

        if box is None:
            box = (50, 25)
        else:
            box = tuple(box)

        if do_adapt:
            if rms_box2 is None:
                rms_box2 = (50, 25)
            else:
                rms_box2 = tuple(rms_box2)

        axes, mean_map1, rms_map1 = self.rms_mean_map(arr, mask, kappa, box, ncores, cache=cache, scale_label="small-scale" if do_adapt else "single-scale")
        ax = [self.remap_axis(ashp, axv) for (ashp, axv) in zip(arr.shape, axes)][-1::-1]
        if do_adapt:
            out_rms2 = np.zeros(rms_map1.shape, dtype=np.float32)
            out_mean2 = np.zeros(rms_map1.shape, dtype=np.float32)
            # Generate rms/mean maps on large scale
            box2 = rms_box2
            axes2, mean_map2, rms_map2 = self.rms_mean_map(arr, mask, kappa, box2, ncores, cache=cache, scale_label="large-scale")

            # Interpolate to get maps on small scale grid
            ax2 = [
                np.interp(a1, a2, np.arange(len(a2)))
                for a1, a2 in zip(axes, axes2)
            ][::-1]
            mapcoord_threaded(rms_map2,  ax2, order=rms_interp, output=out_rms2, ncores=ncores)
            mapcoord_threaded(mean_map2, ax2, order=mean_interp, output=out_mean2, ncores=ncores)

            # For each bright source, find nearest points and weight them towards
            # the small scale maps.
            size = 15

            # Weight of the small-scale maps. Overlapping sources are combined
            # with the maximum, so the result does not depend on source order.
            weights_map = np.zeros(out_rms2.shape, dtype=np.float32)

            for bright_pt in bright_pt_coords:
                bbox, src_center = self.make_bright_src_bbox(bright_pt, axes, size, out_rms2.shape)
                bbox_xsize = bbox[0].stop-bbox[0].start
                bbox_ysize = bbox[1].stop-bbox[1].start
                src_center[0] -= bbox[0].start
                src_center[1] -= bbox[1].start
                xx, yy = np.indices((bbox_xsize, bbox_ysize))
                dist = np.hypot(xx - src_center[0], yy - src_center[1])
                weights = np.ones((bbox_xsize, bbox_ysize))
                # Taper weights to 0 where small-scale value is within a factor of
                # 2 of the original large scale value. Use distance to the center of
                # the box to determine taper value. This tapering prevents the use of
                # the small scale box beyond the range of artifacts.
                low = rms_map1[tuple(bbox)] / out_rms2[tuple(bbox)] < 2.0
                if low.any():
                    d_min = dist[low].min()
                    taper = np.maximum(0.0, 1.0 - dist / np.hypot(bbox_xsize, bbox_ysize) * 2.0)
                    weights = np.where(dist >= d_min, taper, 1.0)

                weights_map[tuple(bbox)] = np.maximum(weights_map[tuple(bbox)], weights)

            # Blend once. Pixels outside every bbox keep the large-scale value,
            # so NaN/inf in the small-scale maps there cannot leak (0*NaN = NaN)
            blend = weights_map > 0
            rms_map = np.where(blend, rms_map1 * weights_map + out_rms2 * (1.0 - weights_map), out_rms2)
            mean_map = np.where(blend, mean_map1 * weights_map + out_mean2 * (1.0 - weights_map), out_mean2)
        else:
            rms_map = rms_map1
            mean_map = mean_map1

        # Interpolate to image coords
        mylog = mylogger.logging.getLogger(logname+"Rmsimage")
        mapcoord_threaded(rms_map,  ax, order=rms_interp, output=out_rms, ncores=ncores)
        mapcoord_threaded(mean_map, ax, order=mean_interp, output=out_mean, ncores=ncores)

        # Apply mask to mean_map and rms_map by setting masked values to NaN
        if isinstance(mask, np.ndarray):
            pix_masked = np.where(mask == True)
            out_mean[pix_masked] = np.nan
            out_rms[pix_masked] = np.nan

        if do_adapt:
            self._last_rms_box_plot_info = [
                ("small scale", box),
                ("large scale", rms_box2)
            ]
        else:
            self._last_rms_box_plot_info = [("RMS", box)]

    def rms_mean_map(self, arr, mask=False, kappa=3, box=None, ncores=None, cache=None, scale_label=None):
        """Calculate map of the mean/rms values

        Parameters:
        arr:  2D array with data
        mask: mask
        kappa: clipping for calculating rms/mean within each box
        box: box parameters (box_size, box_step); if None, (50, 25) is used
        ncores: number of cores to use
        cache: optional dict used to store and reuse results, keyed by
               (box, kappa). A given cache must only be shared between calls
               that use the same arr and mask. The returned arrays are
               shared with the cache and must not be modified in place.

        Returns:
        axes: list of 2 arrays with coordinates of boxes alongside each axis
        mean_map: map of mean values
        rms_map: map of rms values

        Description:
        This function calculates clipped mean and rms maps for the array.
        The algorithm is a moving-window algorithm, where mean&rms are
        calculated within a window of a size (box_size * box_size), and the
        window is stepped withing the image by steps of box_steps.

        Special care is taken for the borders of the image -- outer borders
        (where box doesn't fit properly) are given one extra round with a box
        applied to the border of the image. Additionally outer values are
        extrapolated to cover whole image size, to simplify further processing.

        See also routine 'remap_axes' for 'inverting' axes array

        Example:
        for an input image of 100x100 pixels calling rms_mean_map with default
        box parameters (50, 25) will result in the following:

        axes = [array([  0. ,  24.5,  49.5,  74.5,  99. ]),
                array([  0. ,  24.5,  49.5,  74.5,  99. ])]

        mean_map = <5x5 array>
        rms_map  = <5x5 array>

        rms_map[1,1] is calculated for  arr[0:50, 0:50]
        rms_map[2,1] is calculated for  arr[25:75, 0:50]
        ...etc...
        rms_map[0,0] is extrapolated as .5*(rms_map[0,1] + rms_map[1,0])
        rms_map[0,1] is extrapolated as rms_map[1,1]
        """
        if box is None:
            box = (50, 25)
        if cache is None:
            return self._calculate_rms_mean_map(arr, mask, kappa, box, ncores, scale_label=scale_label)
        key = (tuple(box), kappa)
        if key not in cache:
            cache[key] = self._calculate_rms_mean_map(arr, mask, kappa, box, ncores, scale_label=scale_label)
        return cache[key]


    def _calculate_rms_mean_map(self, arr, mask, kappa, box, ncores, scale_label=None):
        """Compute the mean/rms maps; see rms_mean_map() for details."""
        mylog = mylogger.logging.getLogger("PyBDSF.RmsMean")
        if box[0] < box[1]:
            raise RuntimeError('Box size is less than step size.')

        # Some math first: boxcount is number of boxes alongsize each axis,
        # bounds is non-zero for axes which have extra pixels beyond last box
        BS, SS = box
        imgshape = np.array(arr.shape)

        # If boxize is less than 10% of image, use simple extrapolation to
        # derive the edges of the mean and rms maps; otherwise, use padded
        # versions of arr and mask to derive the mean and rms maps
        if float(BS)/float(imgshape[0]) < 0.1 and \
                float(BS)/float(imgshape[1]) < 0.1:
            use_extrapolation = True
        else:
            use_extrapolation = False

        if use_extrapolation:
            boxcount = 1 + (imgshape - BS) // SS
            bounds   = np.asarray((boxcount-1)*SS + BS < imgshape, dtype=int)
            mapshape = 2 + boxcount + bounds
        else:
            boxcount = 1 + imgshape // SS
            bounds   = np.asarray((boxcount-1)*SS < imgshape, dtype=int)
            if int(BS) % 2 == 1:
                # Odd BS: regular box centres are at i*SS and the extra border box
                # is centred at N-1. Keep only regular boxes centred before N-1,
                # so that the axis stays increasing and inside the image
                # (otherwise remap_axis fails or divides by 0)
                boxcount = (imgshape + SS - 2) // SS
                bounds   = np.ones_like(boxcount)
            mapshape = boxcount + bounds
            pad_border_size = int(BS/2.0)
            arr_pad = np.pad(arr, pad_width=pad_border_size, mode='symmetric')
            if mask is None:
                mask_pad = None
            else:
                mask_pad = np.pad(mask, pad_width=pad_border_size, mode='symmetric')

        # Make arrays for calculated data
        mapshape = [int(ms) for ms in mapshape]
        boxcount = [int(bc) for bc in boxcount]
        mean_map = np.zeros(mapshape, dtype=np.float32)
        rms_map  = np.zeros(mapshape, dtype=np.float32)
        axes     = [np.zeros(len, dtype=np.float32) for len in mapshape]

        # Make arrays of all boxes, with their coordinates (rows of coords)
        # in the maps and their index ranges (rows of inds) in the (padded)
        # image
        if use_extrapolation:
            data, data_mask = arr, mask
            offset, border = 1, -2
        else:
            data, data_mask = arr_pad, mask_pad
            offset, border = 0, -1
        nrow, ncol = data.shape
        ii = np.arange(boxcount[0])
        jj = np.arange(boxcount[1])

        # Step 1: internal area of the image
        i, j = (g.ravel() for g in np.meshgrid(ii, jj, indexing='ij'))
        coords = [np.column_stack((i+offset, j+offset))]
        inds = [np.column_stack((i*SS, i*SS+BS, j*SS, j*SS+BS))]
        n_internal = len(i)

        # Step 2: borders of the image
        if bounds[0]:
            coords.append(np.column_stack((np.full_like(jj, border), jj+offset)))
            inds.append(np.column_stack((np.full_like(jj, -BS), np.full_like(jj, nrow),
                                         jj*SS, jj*SS+BS)))
        if bounds[1]:
            coords.append(np.column_stack((ii+offset, np.full_like(ii, border))))
            inds.append(np.column_stack((ii*SS, ii*SS+BS, np.full_like(ii, -BS),
                                         np.full_like(ii, ncol))))
        if bounds.all():
            coords.append(np.array([[border, border]]))
            inds.append(np.array([[-BS, nrow, -BS, ncol]]))
        coords = np.concatenate(coords)
        inds = np.concatenate(inds)

        # Calculate the mean and rms for all boxes in one go
        cm, cr, method, suspect = self.process_mean_rms_boxes(data, data_mask, inds, kappa, ncores)

        if mask is not None and not np.any(np.isfinite(cm)):
            raise RuntimeError(
                "No unmasked regions from which to determine mean and rms maps"
            )

        # Report boxes whose estimate is less reliable than the standard clipped one.
        # Fully masked boxes are counted separately: their pixels are set to NaN later anyway.
        n_mad = int(np.count_nonzero(method == 1))
        n_no_estimate = int(np.count_nonzero(method == 2))
        n_msk = int(np.count_nonzero(method == 3))
        n_std = int(np.count_nonzero(method == 4))

        n_valid_box = method.size - n_msk
        n_unreliable = n_mad + n_std + n_no_estimate

        scale_txt = f"{scale_label}, " if scale_label else ""
        # Warn about boxes with asymmetric pixel distributions.
        n_clipped = int(np.count_nonzero(method == 0))
        n_suspect = int(np.count_nonzero(suspect & (method == 0)))

        if n_suspect > 0 and n_clipped > 0:
            frac_suspect = n_suspect / n_clipped
            skew_log = mylog.warning if frac_suspect > 0.05 else mylog.info
            skew_log(
                'rms/mean map (%sbox %d, step %d): %d of %d boxes (%.1f%%) have an asymmetric pixel distribution (|mean - median| > %g sigma after clipping), '
                'so the median is used instead of the mode as the mean estimate in these boxes. This may indicate contamination by sources or non-Gaussian noise.',
                scale_txt, BS, SS, n_suspect, n_clipped, 100.0 * frac_suspect, func.SKEW_THRESHOLD
            )
        if n_unreliable > 0:
            frac = n_unreliable / n_valid_box
            log = mylog.warning if frac > 0.05 else mylog.info
            log('rms/mean map (%sbox %d, step %d): %d of %d boxes containing unmasked pixels (%.1f%%) '
                'have a less reliable estimate: %d with 6-20 unmasked pixels (median/MAD, '
                'no small-sample correction), %d with 6-20 unmasked pixels (np.nanstd fallback '
                'because MAD is zero), and %d with no estimate (at most 5 unmasked pixels or '
                'zero variance; filled from neighbouring boxes). %d fully masked boxes are not counted.',
                scale_txt, BS, SS, n_unreliable, n_valid_box, 100.0 * frac,
                n_mad, n_std, n_no_estimate, n_msk)
        elif n_valid_box > 0:
            mylog.info(
                'rms/mean map (%sbox %d, step %d): no fallback estimators were needed '
                'for any of the %d boxes containing unmasked pixels. '
                '%d fully masked boxes are not counted.',
                scale_txt, BS, SS, n_valid_box, n_msk)

        internal = tuple(coords[:n_internal].T)
        mean_map[internal] = cm[:n_internal]
        rms_map[internal] = cr[:n_internal]

        borders = tuple(coords[n_internal:].T)
        mean_map[borders] = cm[n_internal:]
        rms_map[borders] = cr[n_internal:]

        # Step 3: correct(extrapolate) borders of the image
        if use_extrapolation:
            mean_map[:] = np.pad(mean_map[1:-1, 1:-1], pad_width=1, mode='edge')
            rms_map[:] = np.pad(rms_map[1:-1, 1:-1], pad_width=1, mode='edge')

        # Step 4: fill in coordinate axes
        for i in range(2):
            if use_extrapolation:
                axes[i][1:boxcount[i]+1] = (np.arange(boxcount[i])*SS + BS/2. - .5)
                if bounds[i]:
                    axes[i][-2] = imgshape[i] - BS/2. - .5
                axes[i][-1] = imgshape[i] - 1
            else:
                axes[i][0:boxcount[i]] = np.arange(boxcount[i])*SS + (BS-1)/2.0 - pad_border_size
                if bounds[i]:
                    axes[i][-1] = imgshape[i] + pad_border_size - BS/2. - .5

        # Step 5: fill in boxes with too few unmasked pixels (set to inf).
        # Check the two maps independently: one can be invalid even when the
        # other is complete.
        if np.any(~np.isfinite(mean_map)):
            mean_map = self.fill_masked_regions(mean_map, map_name='mean')

        if np.any(~np.isfinite(rms_map)):
            rms_map = self.fill_masked_regions(rms_map, map_name='RMS')

        return axes, mean_map, rms_map

    def process_mean_rms_boxes(self, arr, mask, ind_list, kappa, ncores=None):
        """Finds mean and rms for all regions of an input arr

        The regions, given by the rows (a, b, c, d) of ind_list, are divided
        into chunks that are processed in parallel. Only the chunk numbers
        are passed to the worker processes (which inherit arr and mask), and
        each chunk returns arrays, to keep the multiprocessing overhead low.

        Returns:
            cm, cr: arrays with the clipped mean and rms of each region
            method: array with the estimator used for each region
                    (0 = clipped stats, 1 = median/MAD,
                    2 = no estimate, 3 = fully masked,
                    4 = standard deviation fallback when MAD == 0),
                    see for_masked_mp()
            suspect: boolean array indicating boxes where bstat used the median
                     as the mean estimate (see func.BStat.used_median)
        """
        nbox = len(ind_list)

        # parallel_map() hands the chunks out in batches to whichever process
        # is free. Fewer chunks (1, 4 or 16 per process instead of 100), or no
        # chunks at all, were not faster in benchmarks
        nchunks = min(nbox, 100 * (ncores or mp.nproc()))
        edges = np.linspace(0, nbox, nchunks + 1).astype(int)

        def process_chunk(k):
            chunk = ind_list[edges[k]:edges[k+1]]
            cm_cr = np.empty((len(chunk), 4))
            for i, ind in enumerate(chunk):
                cm_cr[i] = self.for_masked_mp(mask, arr, ind, kappa)
            return cm_cr

        cm_cr = np.concatenate(mp.parallel_map(process_chunk, range(nchunks), numcores=ncores))
        return (cm_cr[:, 0],
                cm_cr[:, 1],
                cm_cr[:, 2].astype(np.int8),
                cm_cr[:, 3].astype(bool))

    def fill_masked_regions(self, themap, map_name='map'):
        """Fill invalid regions using local medians from the original map."""

        source_map = np.asarray(themap)
        filled_map = source_map.copy()
        valid_mask = np.isfinite(source_map)
        # If the entire map is invalid, use 1.0 everywhere
        if not np.any(valid_mask):
            mylog = mylogger.logging.getLogger("PyBDSF.RmsMean")
            mylog.warning(
                "No finite estimates in %s map (shape %d x %d); "
                "using 1.0 everywhere.",
                map_name, *source_map.shape
            )
            return np.full_like(source_map, 1.0)

        if np.all(valid_mask):
            return filled_map

        nx, ny = source_map.shape
        # Pixels reached by the expanding wavefront
        reached = valid_mask.copy()
        structure = np.ones((3, 3), dtype=bool)
        # Expand the wavefront one ring at a time
        for radius in range(1, max(nx, ny)):
            expanded = ndimage.binary_dilation(reached, structure=structure)
            frontier = expanded & ~reached

            if not np.any(frontier):
                break

            coords = np.argwhere(frontier)
            # Coordinates of the square perimeter
            edge = np.arange(-radius, radius + 1)
            inner = np.arange(-radius + 1, radius)

            dx = np.concatenate((
                np.full(edge.size, -radius),
                np.full(edge.size, radius),
                inner,
                inner
            ))

            dy = np.concatenate((
                edge,
                edge,
                np.full(inner.size, -radius),
                np.full(inner.size, radius)
            ))

            # Limit temporary memory consumption
            chunk_size = max(1, 100_000 // dx.size)

            for start in range(0, len(coords), chunk_size):
                points = coords[start:start + chunk_size]
                xx = points[:, 0, None] + dx[None, :]
                yy = points[:, 1, None] + dy[None, :]

                # Exclude coordinates outside the image
                inside = (
                    (xx >= 0) & (xx < nx) &
                    (yy >= 0) & (yy < ny)
                )

                # Clip coordinates for safe indexing
                xx = np.clip(xx, 0, nx - 1)
                yy = np.clip(yy, 0, ny - 1)
                # Keep only originally valid pixels
                good = inside & valid_mask[xx, yy]
                values = source_map[xx, yy].copy()
                values[~good] = np.inf
                # Sort valid values; invalid values are placed at the end
                values.sort(axis=1)
                counts = good.sum(axis=1)
                rows = np.arange(len(points))
                lower = values[rows, (counts - 1) // 2]
                upper = values[rows, counts // 2]
                medians = (lower + upper) * 0.5
                filled_map[points[:, 0], points[:, 1]] = medians

            # Mark the current ring as reached
            reached |= frontier

            if reached.all():
                break

        return filled_map

    def for_masked_mp(self, mask, arr, ind, kappa):

        a, b, c, d = ind
        cnt = 0
        # Estimator used for this box:
        # 0 = clipped statistics (bstat)
        # 1 = median/MAD (6-20 unmasked pixels)
        # 2 = no estimate -> inf
        # 3 = no estimate -> inf (fully masked)
        # 4 = standard deviation fallback (MAD == 0)
        method = 0
        suspect = False
        if mask is None:
            stats = func.bstat(arr[a:b, c:d], mask, kappa)
            cm, cr, cnt, suspect = stats.mean, stats.rms, stats.niter, stats.used_median
        else:
            mask_win = mask[a:b, c:d]
            data_win = arr[a:b, c:d]
            # Count only finite, unmasked pixels.
            valid = (~mask_win) & np.isfinite(data_win)
            valid_pixels = data_win[valid]
            npix_unmasked = valid_pixels.size

            if npix_unmasked > 20: # find clipped mean/rms
                stats = func.bstat(data_win, ~valid, kappa)
                cm, cr, cnt, suspect = stats.mean, stats.rms, stats.niter, stats.used_median

            elif npix_unmasked > 5:
                method = 1
                cm = np.median(valid_pixels)

                # Calculate standard deviation estimated from Median Absolute
                # Deviation (MAD). The scale factor for a Gaussian distribution is 1.4826.
                cr = np.median(np.abs(valid_pixels - cm)) * 1.4826

                # Protection against zero noise (e.g. all pixels have the same value)
                if cr == 0.0:
                    cr = np.std(valid_pixels) # fallback
                    if cr == 0.0:
                        cr = np.inf           # final fallback
                        method = 2
                    else:
                        method = 4

            else: # too few finite, unmasked pixels --> set mean/rms to inf
                cm = np.inf
                cr = np.inf
                method = 3 if np.all(mask_win) else 2

        # Warn when sigma-clipping requires an unusually large number of iterations.
        # This does not necessarily indicate non-convergence.
        if cnt > 198:
            mylogger.logging.getLogger("PyBDSF.RmsMean").warning(
                f'Sigma clipping required {cnt} iterations in RMS window [{a}, {b}, {c}, {d}]. '
                'Keeping the clipped mean and rms.'
            )

        return cm, cr, method, suspect


    def remap_axis(self, size, arr):
        """Invert axis mapping done by rms_mean_map

        rms_mean_map 'compresses' axes by returning short arrays with
        coordinades of the boxes. This routine 'inverts' this compression
        by calculating coordinates of each pixel of the original array
        within compressed array.

        Parameters:
        size: size of the original (and resulting) array
        arr : 'compressed' axis array from rms_mean_map

        Example:
        the following 'compressed' axis (see example in rms_mean_map):

           ax = array([  0. ,  24.5,  49.5,  74.5,  99. ])

        will be remapped as:

        print remap_axis(100, ax)
        [ 0.          0.04081633  0.08163265  0.12244898 ....
           ...............................................
          3.91836735  3.95918367  4.        ]

        which means that pixel 0 in the original image corresponds to pixels
        0 in the rms/mean_map array (which is 5x5 array).
        pixel 1 of the original image has coordinate of 0.04081633 in the
        compressed image (e.g. it has no exact counterpart, and it's value
        should be obtained by interpolation)
        """
        res = np.zeros(size, dtype=np.float32)

        for i in range(len(arr) - 1):
            i1 = arr[i]
            i2 = arr[i+1]
            t = np.arange(ceil(i1), floor(i2)+1, dtype=float)
            res[int(ceil(i1)):int(floor(i2))+1] = i + (t-i1)/(i2-i1)

        return res

    def make_bright_src_bbox(self, coord, axes, size, shape):
        """Returns bbox given coordinates of center and axes"""
        xindx = int(np.rint(np.interp(
            coord[0], axes[0], np.arange(len(axes[0]))
        )))
        yindx = int(np.rint(np.interp(
            coord[1], axes[1], np.arange(len(axes[1]))
        )))

        xlow = xindx - int(size/2.0)
        if xlow < 0:
            xlow = 0
        xhigh = xindx + int(size/2.0) + 1
        if xhigh > shape[0]:
            xhigh = shape[0]
        ylow = yindx - int(size/2.0)
        if ylow < 0:
            ylow = 0
        yhigh = yindx + int(size/2.0) + 1
        if yhigh > shape[1]:
            yhigh = shape[1]

        src_center = [xindx, yindx]
        return [slice(xlow, xhigh, None), slice(ylow, yhigh, None)], src_center

    def save_rms_box_plot(self, img, image, box_info, plane_index=None):
        """Save a PNG showing the RMS-box grid used to calculate the maps."""
        mylog = mylogger.logging.getLogger("PyBDSF." + img.log + "RMSimage")

        if not has_pl:
            mylog.warning("Matplotlib is unavailable; skipping RMS-box PNG export.")
            return
        if not box_info:
            return

        plt = None
        fig = None
        try:
            import matplotlib.pyplot as plt
            from matplotlib.lines import Line2D

            image = np.asarray(image, dtype=np.float32)
            if image.ndim != 2:
                mylog.warning("RMS-box PNG export expects a 2D image plane; skipping plot.")
                return

            # Calculate robust display scaling using the image noise.
            finite = np.isfinite(image)
            if not np.any(finite):
                mylog.warning("Image contains no finite pixels; skipping RMS-box plot.")
                return

            center = float(img.clipped_mean)
            scale = float(img.clipped_rms)
            # Fallback if the clipped statistics are unavailable or invalid.
            if not np.isfinite(center):
                center = np.median(image[finite])

            if not np.isfinite(scale) or scale <= 0:
                scale = 1.4826 * np.median(np.abs(image[finite] - center))

            if not np.isfinite(scale) or scale <= 0:
                scale = np.std(image[finite])

            if not np.isfinite(scale) or scale <= 0:
                scale = 1.0

            # Apply an asinh stretch without clipping any finite pixels.
            display_image = np.full(image.shape, np.nan, dtype=np.float64)
            display_image[finite] = np.arcsinh((image[finite] - center) / scale)
            # Use symmetric limits around the background level.
            display_limit = np.max(np.abs(display_image[finite]))
            if display_limit == 0:
                display_limit = 1.0

            # Keep the image axes at least 600 px wide/high so that labels and
            # the legend remain readable for small images and cutouts.  The
            # extra figure area is reserved for decorations rather than taken
            # from the image axes, so the plotted image is not squeezed by them.
            height_px, width_px = image.T.shape
            dpi = 180
            plot_scale = max(1.0, 600.0 / min(height_px, width_px))
            plot_width_px = round(width_px * plot_scale)
            plot_height_px = round(height_px * plot_scale)
            left_px, bottom_px, top_px = 85, 100, 55
            legend_gap_px, legend_width_px, right_px = 30, 480, 40
            figure_width_px = (left_px + plot_width_px + legend_gap_px + legend_width_px + right_px)
            figure_height_px = bottom_px + plot_height_px + top_px
            fig = plt.figure(figsize=(figure_width_px / dpi, figure_height_px / dpi), dpi=dpi)
            ax = fig.add_axes([
                left_px / figure_width_px,
                bottom_px / figure_height_px,
                plot_width_px / figure_width_px,
                plot_height_px / figure_height_px,
            ])
            ax.imshow(display_image.T, origin="lower", interpolation="nearest", cmap="gray", vmin=-display_limit, vmax=display_limit)
            colors = {"RMS": "tab:red", "small scale": "tab:cyan", "large scale": "tab:orange",}
            styles = {"RMS": "dashed", "small scale": "dotted", "large scale": "dashed"}
            widths = {"RMS": 0.55, "small scale": 0.55, "large scale": 0.8}
            legend_handles = []

            for label, box in box_info:
                box_size, box_step = map(int, box)
                use_extrapolation = all(float(box[0]) / size < 0.1 for size in image.shape)
                grid_lines = []

                for axis_size in image.shape:
                    if use_extrapolation:
                        box_count = 1 + (axis_size - box_size) // box_step
                        bounds = ((box_count - 1) * box_step + box_size < axis_size)
                        starts = np.arange(max(box_count, 0)) * box_step
                        if bounds:
                            starts = np.append(starts, axis_size - box_size)

                    else:
                        if box_size % 2:
                            box_count = (axis_size + box_step - 2) // box_step
                            bounds = True
                        else:
                            box_count = 1 + axis_size // box_step
                            bounds = (box_count - 1) * box_step < axis_size

                        starts = (np.arange(max(box_count, 0)) * box_step - box_size // 2)
                        if bounds:
                            starts = np.append(starts, axis_size - (box_size + 1) // 2)

                    edges = np.concatenate(([0, axis_size], starts, starts + box_size))
                    grid_lines.append(np.unique(np.clip(edges, 0, axis_size)) - 0.5)

                x_lines, y_lines = grid_lines
                color = colors.get(label, "tab:red")
                linestyle = styles.get(label, "dashed")
                linewidth = widths.get(label, 0.55)
                ax.vlines(x_lines, -0.5, image.shape[1] - 0.5, color=color, linewidth=linewidth, alpha=0.4, linestyles=linestyle)
                ax.hlines(y_lines, -0.5, image.shape[0] - 0.5, color=color, linewidth=linewidth, alpha=0.4, linestyles=linestyle)
                legend_handles.append(Line2D([0], [0], color=color, linewidth=max(linewidth, 1.5), linestyle=linestyle, alpha=0.4,
                            label="%s: box %d px, step %d px" % (label, box_size, box_step)))

            ax.set_xlim(-0.5, image.shape[0] - 0.5)
            ax.set_ylim(-0.5, image.shape[1] - 0.5)
            ax.set_xlabel("x [pixels]", fontsize=9, labelpad=6)
            ax.set_ylabel("y [pixels]", fontsize=9, labelpad=6)
            ax.tick_params(axis="both", labelsize=8)
            ax.set_title("RMS-box grid", fontsize=10, pad=8)
            legend_x = (left_px + plot_width_px + legend_gap_px) / figure_width_px
            legend_y = (bottom_px + plot_height_px / 2.0) / figure_height_px
            fig.legend(handles=legend_handles, loc="center left", bbox_to_anchor=(legend_x, legend_y), bbox_transform=fig.transFigure, fontsize=8, framealpha=0.9,
                borderaxespad=0,)

            if img.waveletimage:
                resdir = os.path.join(img.basedir, "wavelet", "background")
            else:
                resdir = os.path.join(img.basedir, "background")

            os.makedirs(resdir, exist_ok=True)
            suffix = "" if plane_index is None else ".plane%04d" % plane_index
            outfile = os.path.join(resdir, img.imagename + suffix + ".rms_boxes.png")
            fig.savefig(outfile, dpi=dpi, bbox_inches="tight", pad_inches=0.1)
            mylog.info("Writing RMS-box grid PNG: %s", outfile)

        except Exception as exc:
            mylog.warning("Could not write RMS-box grid PNG: %s", exc)

        finally:
            if fig is not None and plt is not None:
                plt.close(fig)

    def output_rmsbox_size(self, img):
        """Prints rms/mean box size"""
        opts = img.opts
        do_adapt = opts.adaptive_rms_box
        mylog = mylogger.logging.getLogger("PyBDSF."+img.log+"RMSimage")
        if (opts.rms_map is not False) or (opts.mean_map not in ['zero', 'const']):
            if do_adapt:
                if opts.rms_box_bright is None:
                    mylogger.userinfo(mylog, 'Derived rms_box (box size, step size)',
                                      '(' + str(img.rms_box_bright[0]) + ', ' +
                                      str(img.rms_box_bright[1]) + ') pixels (small scale)')
                else:
                    mylogger.userinfo(mylog, 'Using user-specified rms_box',
                                      '(' + str(img.rms_box_bright[0]) + ', ' +
                                      str(img.rms_box_bright[1]) + ') pixels (small scale)')
                if opts.rms_box is None:
                    mylogger.userinfo(mylog, 'Derived rms_box (box size, step size)',
                                      '(' + str(img.rms_box[0]) + ', ' +
                                      str(img.rms_box[1]) + ') pixels (large scale)')
                else:
                    mylogger.userinfo(mylog, 'Using user-specified rms_box',
                                      '(' + str(img.rms_box[0]) + ', ' +
                                      str(img.rms_box[1]) + ') pixels (large scale)')
            else:
                if opts.rms_box is None:
                    mylogger.userinfo(mylog, 'Derived rms_box (box size, step size)',
                                  '(' + str(img.rms_box[0]) + ', ' +
                                  str(img.rms_box[1]) + ') pixels')
                else:
                    mylogger.userinfo(mylog, 'Using user-specified rms_box',
                                      '(' + str(img.rms_box[0]) + ', ' +
                                      str(img.rms_box[1]) + ') pixels')
