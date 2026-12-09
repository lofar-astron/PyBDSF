"""End-to-end test of bdsf.process_image(), comparing the outputs with reference outputs.

The outputs are compared within a relative tolerance, set with the pytest
option --rtol. The default (0.001) is suitable when the test runs with the
same build of PyBDSF (compiled extensions) on the same kind of system
(architecture, libraries) as the one that generated the reference outputs:
the release wheel for x86-64 Linux. Some fits in this test are
ill-conditioned, so that tiny differences in rounding can change their
results; therefore, the CI workflow, which compiles the extensions itself,
and the wheels built by the release workflow, which are also tested on
macOS, use a larger tolerance (--rtol 0.03).

The outputs are written to a temporary directory, or to the directory given
with the pytest option --outdir.
"""
import filecmp
import os

import bdsf
from compare_outputs import compare_results

HERE = os.path.dirname(os.path.abspath(__file__))

# Operations that must have been done on the image
OPERATIONS = [
    'readimage', 'collapse', 'preprocess', 'rmsimage', 'threshold',
    'islands', 'gausfit', 'gaul2srl', 'make_residimage', 'wavelet_atrous',
    'shapelets', 'spectralindex', 'polarisation', 'psf_vary', 'cleanup'
]


def test_process_image(rtol, outdir):
    # The options are read from test_process_image.in. The image is read from
    # this directory, and PyBDSF writes its outputs (in a subdirectory
    # test_process_image_pybdsf, named after the image) and log to `outdir`.
    img = bdsf.process_image(os.path.join(HERE, 'test_process_image.in'),
                             filename=os.path.join(HERE, 'test_process_image.fits'),
                             outdir=outdir, ncores=2, output_all=True)
    assert img
    missing = [oper for oper in OPERATIONS if oper not in img.completed_Ops]
    assert not missing, 'operations not completed: %s' % missing

    # Check if the outputs agree with the reference ones. Text files (such as
    # the text versions of the catalogs) are not compared, because they are
    # compared exactly, without a tolerance.
    assert compare_results(
        filecmp.dircmp(os.path.join(outdir, 'test_process_image_pybdsf'),
                       os.path.join(HERE, 'reference_outputs')),
        rtol=rtol,
        verbosity=1,  # also print what differs (shown only if the test fails)
        check_images=True,  # compare the rms values (within rtol) of images
        check_catalogs=True,  # compare entries (within rtol) in FITS catalogs
        check_other=False  # compare entries in text files
    ), 'outputs differ from the reference outputs (see the log above)'
