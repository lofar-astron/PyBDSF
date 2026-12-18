"""Module preprocess

Calculates some basic statistics of the image and sets up processing
parameters for PyBDSF.
"""

import numpy as N
from .image import *
from math import pi, sqrt, log
from . import functions as func
from . import mylogger
from astropy.wcs import InvalidCoordinateError


class Op_preprocess(Op):
    """Preprocessing -- calculate some basic statistics and set
    processing parameters. Should assume that pixels outside the universe
    are blanked in QC ? """

    def __call__(self, img):
        mylog = mylogger.logging.getLogger("PyBDSF."+img.log+"Preprocess")
        bstat = func.bstat
        if img.opts.kappa_clip is None:
            kappa = -img.pixel_beamarea()
        else:
            kappa = img.opts.kappa_clip

        if img.opts.polarisation_do:
            pols = ['I', 'Q', 'U', 'V']
            ch0images = [img.ch0_arr, img.ch0_Q_arr, img.ch0_U_arr, img.ch0_V_arr]
            img.clipped_mean_QUV = []
            img.clipped_rms_QUV = []
        else:
            pols = ['I'] # assume I is always present
            ch0images = [img.ch0_arr]

        opts = img.opts

        # Identify outside universe pixels FIRST
        if opts.check_outsideuniv:
            mylogger.userinfo(mylog, "Checking for pixels outside the universe")
            noutside_univ = self.outside_univ(img)
            img.noutside_univ = noutside_univ
            # Use img.ch0_arr.shape instead of undefined 'image.shape'
            frac_blank = round(float(noutside_univ)/float(img.ch0_arr.shape[0]*img.ch0_arr.shape[1]),3)
            mylogger.userinfo(mylog, "Number of additional pixels blanked", str(noutside_univ)
                              +' ('+str(frac_blank*100.0)+'%)')
        else:
            noutside_univ = 0

        # Update existing masks using OR rather than overwriting
        if noutside_univ > 0:
            nan_mask = N.isnan(img.ch0_arr)
            img.masked = True
            
            # Combine newly blanked pixels with the main mask
            if hasattr(img, 'mask_arr') and img.mask_arr is not None:
                img.mask_arr |= nan_mask
            else:
                img.mask_arr = nan_mask
                
            # Combine newly blanked pixels with the rms_mask
            if hasattr(img, 'rms_mask') and img.rms_mask is not None:
                img.rms_mask |= nan_mask

        # Finally, assign the local 'mask' variable to be used by bstat
        if hasattr(img, 'rms_mask') and img.rms_mask is not None:
            mask = img.rms_mask
        else:
            mask = img.mask_arr

        for ipol, pol in enumerate(pols):
            image = ch0images[ipol]

            ### basic stats
            stats = bstat(image, mask, kappa)
            mean, rms, cmean, crms, cnt = (stats.raw_mean, stats.raw_rms,
                                           stats.mean, stats.rms, stats.niter)
            if cnt > 198:
                mylog.warning(
                    'Sigma clipping for Stokes %s required %d iterations. '
                    'Keeping the clipped mean and rms; estimates may be less reliable.',
                    pol, cnt
                )
            if pol == 'I':
                if func.approx_equal(crms, 0.0, rel=None):
                    raise RuntimeError('Clipped rms appears to be zero. Check for regions '\
                                           'with values of 0 and\nblank them (with NaNs) '\
                                           'or use trim_box to exclude them.')
                img.raw_mean    = mean
                img.raw_rms     = rms
                img.clipped_mean= cmean
                img.clipped_rms = crms
                mylog.info('%s %.4f %s %.4f %s ' % ("Raw mean (Stokes I) = ", mean*1000.0, \
                           'mJy and raw rms = ',rms*1000.0, 'mJy'))
                mylog.info('%s %.4f %s %s %.4f %s ' % ("sigma clipped mean (Stokes I) = ", cmean*1000.0, \
                           'mJy and ','sigma clipped rms = ',crms*1000.0, 'mJy'))
            else:
                img.clipped_mean_QUV.append(cmean)
                img.clipped_rms_QUV.append(crms)
                mylog.info('%s %s %s %.4f %s %s %.4f %s ' % ("sigma clipped mean (Stokes ", pol, ") = ", cmean*1000.0, \
                           'mJy and ','sigma clipped rms = ',crms*1000.0, 'mJy'))
        image = img.ch0_arr

        ### max/min pixel value & coordinates
        shape = image.shape[0:2]
        if hasattr(img, 'mask_arr') and img.mask_arr is not None:
            img.blankpix = N.sum(img.mask_arr)
        else:
            img.blankpix = 0
        if img.blankpix == 0:
            max_idx = image.argmax()
            min_idx = image.argmin()
        else:
            max_idx = N.nanargmax(image)
            min_idx = N.nanargmin(image)

        img.maxpix_coord = N.unravel_index(max_idx, shape)
        img.minpix_coord = N.unravel_index(min_idx, shape)
        img.max_value    = image.flat[max_idx]
        img.min_value    = image.flat[min_idx]

        ### Solid angle of the image
        cdelt = N.array(img.wcs_obj.acdelt[:2])
        img.omega = N.prod(shape)*abs(N.prod(cdelt))/(180.*180./pi/pi)

        ### Total flux in ch0 image
        if 'atrous' in img.filename or img._pi or img.log == 'Detection image':
            # Don't do this estimate for atrous wavelet images
            # or polarized intensity image,
            # as it doesn't give the correct flux. Also, ignore
            # the flux in the detection image, as it's likely
            # wrong (e.g., not corrected for the primary beam).
            img.ch0_sum_jy = 0
        else:
            im_flux = N.nansum(image)/img.pixel_beamarea() # Jy
            img.ch0_sum_jy = im_flux
            mylogger.userinfo(mylog, 'Flux from sum of (non-blank) pixels',
                              '%.3f Jy' % (im_flux,))

        ### if image seems confused, then take background mean as zero instead
        alpha_sourcecounts = 2.5  # approx diff src count slope. 2.2?
        if opts.bmpersrc_th is None:
            if mask is not None:
                unmasked = N.where(~img.mask_arr)
                n = (image[unmasked] >= 5.*crms).sum()
            else:
                n = (image >= 5.*crms).sum()
            if n <= 0:
                n = 1
                mylog.info('No pixels in image > 5-sigma.')
                mylog.info('Taking number of pixels above 5-sigma as 1.')
            img.bmpersrc_th = N.prod(shape)/((alpha_sourcecounts-1.)*n)
            mylog.info('%s %6.2f' % ('Estimated bmpersrc_th = ', img.bmpersrc_th))
        else:
            img.bmpersrc_th = opts.bmpersrc_th
            mylog.info('%s %6.2f' % ('Taking default bmpersrc_th = ', img.bmpersrc_th))

        confused = False
        if opts.mean_map == 'default':
            if img.bmpersrc_th <= 25. or cmean/crms >= 0.1:
                confused = True
        img.confused = confused
        mylog.info('Parameter confused is '+str(img.confused))

        img.completed_Ops.append('preprocess')
        return img


    def outside_univ(self, img):
        """ Checks if a pixel is outside the universe and is not blanked,
        and blanks it. (fits files written by CASA dont do this).  """

        noutside = 0
        ch0 = img.ch0_arr
        nx, ny = ch0.shape

        for i in range(nx):
            for j in range(ny):
                pix_xy = N.array([i, j], dtype=N.float64)
                out = False

                try:
                    skyc = N.asarray(
                        img.pix2sky(pix_xy), dtype=N.float64
                    ).reshape(-1)

                    if skyc.size != 2:
                        raise ValueError(
                            "pix2sky must return exactly two coordinates."
                        )

                    # WCS transformations may return NaN or Inf instead of
                    # raising an exception for coordinates outside the domain
                    if not N.all(N.isfinite(skyc)):
                        out = True
                    else:
                        pix2 = N.asarray(
                            img.sky2pix(skyc), dtype=N.float64
                        ).reshape(-1)

                        if pix2.size != 2:
                            raise ValueError(
                                "sky2pix must return exactly two coordinates."
                            )

                        if not N.all(N.isfinite(pix2)):
                            out = True
                        else:
                            # Check whether the round-trip transformation
                            # recovers the original coordinates within 0.5 pixel
                            out = bool(N.any(N.abs(pix_xy - pix2) > 0.5))

                except InvalidCoordinateError:
                    # Astropy explicitly reports an invalid WCS coordinate
                    out = True

                if out:
                    noutside += 1
                    ch0[i, j] = N.nan

        # Store the modified image array
        img.ch0_arr = ch0

        return noutside
