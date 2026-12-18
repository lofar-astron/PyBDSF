"""Module islands.

Defines operation Op_islands which does island detection.
Current implementation uses scipy.ndimage operations for island detection.
While it's implemented to work for images of arbitrary dimensionality,
the bug in the current version of scipy (0.6) often causes crashes
(or just wrong results) for 3D inputs.

If this (scipy.ndimage.label) isn't fixed by the time we need 3D source
extraction, one will have to adopt my old pixel-runs algorithm for 3D data.
Check out islands.py rev. 1362 from repository for it.
"""

import numpy as N
import scipy.ndimage as nd
from .image import *
from . import mylogger
from . import functions as func
from .output import write_islands
from .readimage import Op_readimage
from .preprocess import Op_preprocess
from .rmsimage import Op_rmsimage
from .threshold import Op_threshold
from .collapse import Op_collapse
import os


class Op_islands(Op):
    """Detect islands of emission in the image

    All detected islands are stored in the list img.islands,
    where each individual island is represented as an instance
    of class Island.

    The option to detect islands on a different "detection"
    image is also available. This option is useful for example
    when a primary beam correction is used -- it is generally
    better to detect sources on the uncorrected image, but
    to measure them on the corrected image.

    Prerequisites: module rmsimage should be run first.
    """
    def __call__(self, img):
        mylog = mylogger.logging.getLogger("PyBDSF."+img.log+"Islands")
        opts = img.opts

        minsize = opts.minpix_isl
        if minsize is None:
            minsize = int(img.pixel_beamarea()/3.0)  # 1/3 of beam area in pixels
            if minsize < 6:
                minsize = 6  # Need at least 6 pixels to obtain good fits
            mylogger.userinfo(mylog, "Minimum number of pixels per island", '%i' %
                              minsize)
        img.minpix_isl = minsize
        maxsize = opts.maxpix_isl
        if maxsize is None:
            maxsize = N.inf
        img.maxpix_isl = maxsize

        if opts.detection_image != '':
            # Use a different image for island detection. The detection
            # image and the measurement image must have the same shape
            # and be registered. Otherwise, one could reproject the
            # detection image using, e.g., the Kapteyn package.
            #
            # First, set up up an Image object and run a limited
            # op_chain.
            from . import _run_op_list
            mylogger.userinfo(mylog, "\nDetermining islands from detection image")

            det_chain, det_opts = self.setpara_bdsm(img, opts.detection_image)
            det_img = Image(det_opts)
            det_img.log = 'Detection image'
            success = _run_op_list(det_img, det_chain)
            if not success:
                return

            # Check that the ch0 images are the same size
            ch0_map = img.ch0_arr
            det_ch0_map = det_img.ch0_arr
            det_shape = det_ch0_map.shape
            ch0_shape = ch0_map.shape
            if det_shape != ch0_shape:
                raise RuntimeError("Detection image shape does not match that of input image.")

            # Save the rms and mean maps derived from the detection image
            img.detection_mean_arr = det_img.mean_arr
            img.detection_rms_arr = det_img.rms_arr

            # Reconstruct islands using measurement-image data and masks
            corr_islands = []
            mean_map = img.mean_arr
            rms_map = img.rms_arr
            primary_mask = img.mask_arr
            skipped = 0

            for isl in det_img.islands:

                bbox = tuple(isl.bbox)
                # Extract measurement-image data
                image_patch = ch0_map[bbox]
                mean_patch = mean_map[bbox]
                rms_patch = rms_map[bbox]
                # Identify invalid measurement pixels
                invalid = ~N.isfinite(image_patch)
                invalid |= ~N.isfinite(mean_patch)
                # Include the primary image mask
                if primary_mask is not None:
                    invalid |= primary_mask[bbox]

                # Combine detection and measurement masks
                active_mask = isl.mask_active.copy()
                active_mask |= invalid
                noisy_mask = isl.mask_noisy.copy()
                noisy_mask |= invalid

                # Skip islands without valid measurement pixels
                if not N.any(~active_mask):
                    skipped += 1
                    continue

                # Create corrected island
                islcp = isl.copy(img.pixel_beamarea(), image=image_patch, mean=mean_patch, rms=rms_patch, mask_active=active_mask, mask_noisy=noisy_mask)
                islcp.island_id = len(corr_islands)
                corr_islands.append(islcp)

            img.islands = corr_islands
            img.nisl = len(img.islands)

            if skipped:
                mylog.warning(
                    "%d detection islands have no valid pixels in the "
                    "measurement image and were discarded.",
                    skipped
                )

            # Rebuild pyrank using corrected measurement-image masks
            pyrank = N.full(ch0_shape, -1, dtype=N.int32)

            for isl in img.islands:
                region = pyrank[tuple(isl.bbox)]
                region[~isl.mask_active] = isl.island_id

            img.pyrank = pyrank
            img.minpix_isl = det_img.minpix_isl

            if opts.savefits_det_rmsim or opts.output_all:
                resdir = os.path.join(img.basedir, 'background')
                os.makedirs(resdir, exist_ok=True)
                func.write_image_to_file(img.use_io, img.imagename + '.detection_rmsd_I.fits',
                                         img.detection_rms_arr, img, resdir)
                mylog.info('%s %s' % ('Writing ', os.path.join(resdir, img.imagename+'.detection_rmsd_I.fits')))
            if opts.savefits_det_meanim or opts.output_all:
                resdir = os.path.join(img.basedir, 'background')
                os.makedirs(resdir, exist_ok=True)
                func.write_image_to_file(img.use_io, img.imagename + '.detection_mean_I.fits',
                                         img.detection_mean_arr, img, resdir)
                mylog.info('%s %s' % ('Writing ', os.path.join(resdir, img.imagename+'.detection_mean_I.fits')))

            mylogger.userinfo(mylog, "\nContinuing processing using primary image")
        else:
            if opts.src_ra_dec is not None:
                mylogger.userinfo(mylog, "Constructing islands at user-supplied source locations")
                img.islands = self.coords_to_isl(img, opts)
            else:
                img.islands = self.ndimage_alg(img, opts)
            img.nisl = len(img.islands)

            mylogger.userinfo(mylog, "Number of islands found", '%i' %
                              len(img.islands))

            ch0_map = img.ch0_arr
            ch0_shape = ch0_map.shape
            pyrank = N.zeros(ch0_shape, dtype=N.int32)
            for i, isl in enumerate(img.islands):
                isl.island_id = i
                
                # Get a boolean mask of the active pixels belonging to this specific island.
                # In 'mask_active', True = background/masked, False = active island.
                island_mask = N.invert(isl.mask_active)
                
                # Update the pyrank map slice
                # For pixels where 'island_mask' is True, assign the new island ID (i + 1).
                # For background pixels (False), preserve whatever values already exist in 'pyrank'
                # at those coordinates, preventing ID accumulation on overlapping regions.
                pyrank[tuple(isl.bbox)] = N.where(island_mask, i + 1, pyrank[tuple(isl.bbox)])
            pyrank -= 1  # align pyrank values with island ids and set regions outside of islands to -1

            img.pyrank = pyrank

        if opts.output_all:
            write_islands(img)
        if opts.savefits_rankim or opts.output_all:
            resdir = os.path.join(img.basedir, 'misc')
            os.makedirs(resdir, exist_ok=True)
            func.write_image_to_file(img.use_io, img.imagename + '_pyrank.fits', img.pyrank, img, resdir)
            mylog.info('%s %s' % ('Writing ', os.path.join(resdir, img.imagename+'_pyrank.fits')))

        img.completed_Ops.append('islands')
        return img

    def ndimage_alg(self, img, opts):
        """Island detection using scipy.ndimage

        Use scipy.ndimage.label to detect islands of emission in the image.
        Island is defined as group of tightly connected (8-connectivity
        for 2D images) pixels with emission.

        The following cuts are applied:
         - A pixel is considered to have emission ("active") if it is
           'thresh_isl' times higher than the local rms (above the local mean).
         - The island must have at least 'minpix_isl' and at most
           'maxpix_isl' active pixels.
         - At least one pixel in the island must exceed the local threshold
           mean + thresh_pix * rms (peak significance cut).

        Parameters:
        img: Image object. The following attributes are used:
            ch0_arr, mask_arr, mean_arr, rms_arr: image data, mask, and
                mean and rms maps
            thresh_pix: threshold (in sigma) for the peak significance cut
            minpix_isl, maxpix_isl: minimal and maximal acceptable island size
        opts: Opts object. The following option is used:
            thresh_isl: threshold (in sigma) for active pixels

        Function returns a list of Island objects.
        """
        # Islands detection
        image = img.ch0_arr
        mask = img.mask_arr
        rms = img.rms_arr
        mean = img.mean_arr
        thresh_isl = opts.thresh_isl
        thresh_pix = img.thresh_pix

        # Here act_pixels is true if significant emission
        if img.masked:
            act_pixels = ~(mask.copy())
            act_pixels[~mask] = (image[~mask]-mean[~mask])/thresh_isl >= rms[~mask]
        else:
            act_pixels = (image-mean)/thresh_isl >= rms

        # Find dimension of image
        rank = len(image.shape)
        # Generates matrix for connectivity, in this case, 8-conn
        connectivity = nd.generate_binary_structure(rank, rank)
        # Here labels = matrix with value = (initial) island number
        labels, count = nd.label(act_pixels, connectivity)
        # Here slices has limits of bounding box of each such island
        slices = nd.find_objects(labels)
        img.island_labels = labels

        # Calculate island sizes for all islands at once.
        index = N.arange(1, count + 1)
        isl_sizes = nd.sum(act_pixels, labels, index)

        # Check peak significance for all pixels at once.
        sig = (image - mean) > thresh_pix * rms
        sig_counts = nd.sum(sig, labels, index)

        too_small = isl_sizes < img.minpix_isl
        too_large = isl_sizes > img.maxpix_isl
        no_peak = sig_counts == 0

        rejected = too_small | too_large | no_peak
        valid_islands = ~rejected

        # Report the number of rejected island candidates.
        n_rejected = N.count_nonzero(rejected)

        if n_rejected > 0:
            n_small   = N.count_nonzero(too_small)
            n_large   = N.count_nonzero(too_large)
            n_no_peak = N.count_nonzero(no_peak)

            # Calculate integrated flux of rejected islands.
            beamarea = img.pixel_beamarea()
            rejected_idx = index[rejected]
            rejected_flux = (nd.sum(image, labels, rejected_idx) - nd.sum(mean, labels, rejected_idx)).sum() / beamarea
            image_type = ("detection image" if img.log == "Detection image" else "input image")

            bunit = img.header.get('BUNIT')
            if bunit:
                flux_unit = bunit.strip()
                # Convert brightness units to integrated flux units.
                if flux_unit.lower().endswith('/beam'):
                    flux_unit = flux_unit[:-5].strip()
                elif flux_unit.lower().endswith('beam-1'):
                    flux_unit = flux_unit[:-6].strip()
            else:
                flux_unit = 'image units'

            mylogger.userinfo(
                mylogger.logging.getLogger("PyBDSF."+img.log+"Islands"),
                f"Island candidates rejected by selection cuts ({image_type})",
                (f"{n_rejected} of {count} ({100.0*n_rejected/count:.1f}%): "
                f"below minpix_isl: {n_small}, "
                f"above maxpix_isl: {n_large}, "
                f"no pixel above thresh_pix: {n_no_peak}. "
                f"Total rejected flux: {rejected_flux:.3f} {flux_unit}. "
                "(Rejection reasons may overlap.)")
            )

        res = []
        for i, s in enumerate(slices):
            if s is None or not valid_islands[i]:
                continue

            idx = i + 1  # ndimage labels start from 1
            isl = Island(image, mask, mean, rms, labels, s, idx, img.pixel_beamarea())
            res.append(isl)

        return res

    def coords_to_isl(self, img, opts):
        """Construct islands around given coordinates with given size.

        Returns a list of island objects.
        """
        mylog = mylogger.logging.getLogger("PyBDSF."+img.log+"Islands")
        coords = opts.src_ra_dec  # list of RA and Dec tuples
        isl_radius_pix = opts.src_radius_pix
        if isl_radius_pix is None:
            isl_radius_pix = img.beam2pix(img.beam)[0]  # twice beam major axis radius at half max (= FWHM)

        res = []
        skipped = 0
        for idx, coord in enumerate(coords):
            idx += 1  # nd.labels indices are counted from 1
            isl_posn_pix = img.sky2pix(coord)
            image = img.ch0_arr
            mask = img.mask_arr
            rms = img.rms_arr
            mean = img.mean_arr
            labels = func.make_src_mask(image.shape, isl_posn_pix, isl_radius_pix)
            if img.masked:
                aper_mask = labels.astype(bool) & ~mask
            else:
                aper_mask = labels.astype(bool)
            if aper_mask.any() and img.minpix_isl <= aper_mask.sum() <= img.maxpix_isl:
                labels[aper_mask] = idx
                # Use the bounding box of the island pixels, as is done for
                # detected islands, so that the box matches the mask exactly
                s = list(nd.find_objects(aper_mask, max_label=1)[0])
                isl = Island(image, mask, mean, rms, labels, s, idx, img.pixel_beamarea())
                res.append(isl)
            else:
                skipped += 1
        if skipped:
            mylog.warning(
                f'While constructing islands from user-supplied source positions (src_ra_dec), {skipped} position(s) were skipped. '
                f'For each of these, the number of usable pixels in its aperture (pixels within {isl_radius_pix:g} pixels of the position '
                f'that lie inside the image and are not masked) was zero, or outside the allowed island size '
                f'(minpix_isl = {img.minpix_isl} to maxpix_isl = {img.maxpix_isl} pixels).')
        return res

    def setpara_bdsm(self, img, det_file):

        chain = [Op_readimage(), Op_collapse(), Op_preprocess, Op_rmsimage(),
                 Op_threshold(), Op_islands()]
        opts = img.opts.to_dict()
        opts['filename'] = det_file
        opts['detection_image'] = ''
        opts['polarisation_do'] = False
        opts['rmsmean_map_filename'] = opts['rmsmean_map_filename_det']
        opts['det_rmsmean_map_filename'] = None

        ops = []
        for op in chain:
            if isinstance(op, type):
                ops.append(op())
            else:
                ops.append(op)

        return ops, opts


class Island(object):
    """Instances of this class represent islands of emission in the image.

    Its primary use is a container for all kinds of data describing island.
    """
    def __init__(self, img, mask, mean, rms, labels, bbox, idx,
                 beamarea, origin=None, noise_mask=None, copy=False):
        """Create Island instance.

        Parameters:
        img, mask, mean, rms: arrays describing image
        labels: labels array from scipy.ndimage
        bbox: slices
        """
        # Add attribute definitions needed for output
        self.island_id_def = Int(doc="Island id, starting from 0", colname='Isl_id')
        self.shapelet_basis_def = String(doc="Coordinate system for shapelet decomposition (cartesian/polar)",
                                         colname='Basis', units=None)
        self.shapelet_beta_def = Float(doc="Value of shapelet scale beta", colname='Beta', units=None)
        self.shapelet_nmax_def = Int(doc="Maximum value of shapelet order", colname='NMax', units=None)
        self.shapelet_posn_sky_def = List(Float(), doc="Posn (RA, Dec in deg) of shapelet centre",
                                          colname=['RA', 'DEC'], units=['deg', 'deg'])
        self.shapelet_posn_skyE_def = List(Float(), doc="Error on sky coordinates of shapelet centre",
                                           colname=['E_RA', 'E_DEC'], units=['deg', 'deg'])
        self.shapelet_cf_def = NArray(doc="Coefficient matrix of the shapelet decomposition",
                                      colname='Coeff_matrix', units=None)

        if not copy:
            # We make bbox slightly bigger
            self.oldbbox = bbox
            self.oldidx = idx
            bbox = self.__expand_bbox(bbox, img.shape)
            origin = [b.start for b in bbox]   # easier in case ndim > 2
            data = img[tuple(bbox)]
            bbox_rms_im = rms[tuple(bbox)]
            bbox_mean_im = mean[tuple(bbox)]

            # Create (inverted) masks
            # Note that mask_active is the island mask; mask_noisy marks only
            # the noisy pixels in the island image. If you want to mask the
            # noisy pixels, set the final mask to:
            #     mask = mask_active + mask_noisy
            isl_mask = (labels[tuple(bbox)] == idx)
            noise_mask = (labels[tuple(bbox)] == 0)
            N.logical_or(noise_mask, isl_mask, noise_mask)

            # Invert masks
            N.logical_not(isl_mask, isl_mask) # after this:
                                              # True  for background (masked pixels)
                                              # False for island pixels (not masked)
            N.logical_not(noise_mask, noise_mask)
            if isinstance(mask, N.ndarray):
                noise_mask[mask[tuple(bbox)]] = True
                isl_mask[mask[tuple(bbox)]] = True
        else:
            if origin is None:
                origin = [b.start for b in bbox]
            isl_mask = mask
            if noise_mask is None:
                noise_mask = mask
            data = img
            bbox_rms_im = rms
            bbox_mean_im = mean
            self.oldbbox = bbox
            self.oldidx = idx

        # Finish initialization
        isl_size = N.sum(~isl_mask)
        self.island_id = idx
        self.bbox = bbox
        self.origin = origin
        self.image = data
        self.mask_active = isl_mask
        self.mask_noisy = noise_mask
        self.shape = data.shape
        self.size_active = isl_size
        self.max_value = N.max(self.image[~self.mask_active])
        # Create mask for calculation of the mean and RMS values
        valid_island_pixels = ~self.mask_active & ~N.isnan(bbox_rms_im) & ~N.isnan(bbox_mean_im)
        
        # Calculate mean values only on the island area
        self.rms = bbox_rms_im[valid_island_pixels].mean()
        self.mean = bbox_mean_im[valid_island_pixels].mean()
        self.islmean = self.mean
        
        # Create a mask for pixels that are:
        # a) within the island
        # b) not NaN in both the image and the background map
        valid_pixels = ~self.mask_active & ~N.isnan(self.image) & ~N.isnan(bbox_mean_im)
        
        # Calculate background-subtracted total flux
        # TODO:It was added in https://github.com/lofar-astron/PyBDSF/pull/350 and the span of the histogram
        # therein shows, that there are vary rare outliers way beyond the central part. Probably it is
        # due to imperfection in background estimation earlier in the code and this issue sould be
        # investigated further and fixed. If this fails, some treshold should be overimposed here.
        self.total_flux = N.nansum((self.image - bbox_mean_im)[valid_pixels]) / beamarea

        pixels_in_isl = N.sum(valid_pixels)
        self.total_fluxE = N.nanmean(bbox_rms_im[valid_pixels]) * N.sqrt(pixels_in_isl/beamarea)  # Jy
        self.border = self.get_border()
        self.gaul = []
        self.fgaul = []
        self.sources = []
        self.gresid_mean = 0.0
        self.gresid_rms = 0.0

    def __setstate__(self, state):
        """Needed for multiprocessing"""
        self.mean = state['mean']
        self.rms = state['rms']
        self.image = state['image']
        self.islmean = state['islmean']
        self.mask_active = state['mask_active']
        self.mask_noisy = state['mask_noisy']
        self.size_active = state['size_active']
        self.shape = state['shape']
        self.origin = state['origin']
        self.island_id = state['island_id']
        self.oldidx = state['oldidx']
        self.bbox = state['bbox']

    def __getstate__(self):
        """Needed for multiprocessing"""
        state = {}
        state['mean'] = self.mean
        state['rms'] = self.rms
        state['image'] = self.image
        state['islmean'] = self.islmean
        state['mask_active'] = self.mask_active
        state['mask_noisy'] = self.mask_noisy
        state['size_active'] = self.size_active
        state['shape'] = self.shape
        state['origin'] = self.origin
        state['island_id'] = self.island_id
        state['oldidx'] = self.oldidx
        state['bbox'] = self.bbox
        return state

    # Do map etc in case of ndim image
    def __expand_bbox(self, bbox, shape):
        """Expand bbox of the image by 1 pixel"""
        def __expand(bbox, shape):
            return slice(int(max(0, bbox.start - 1)), int(min(shape, bbox.stop + 1)))
        ebbox = [__expand(b, shape[i]) for i, b in enumerate(bbox)]
        return ebbox

    def copy(self, pixel_beamarea, image=None, mean=None, rms=None, mask_active=None, mask_noisy=None):

        if image is None:
            image = self.image

        if mean is None:
            mean = N.zeros(self.mask_active.shape, dtype=N.float32) + self.mean

        if rms is None:
            rms = N.zeros(self.mask_active.shape, dtype=N.float32) + self.rms

        if mask_active is None:
            mask_active = self.mask_active

        if mask_noisy is None:
            mask_noisy = self.mask_noisy

        return Island(image, mask_active, mean, rms, None, self.bbox, self.oldidx, pixel_beamarea, origin=self.origin, noise_mask=mask_noisy, copy=True)

    def get_border(self):
        """ From all valid island pixels, generate the border."""
        mask = ~self.mask_active
        border = N.transpose(N.asarray(N.where(mask ^ nd.binary_erosion(mask)))) + self.origin

        return N.transpose(N.array(border))
