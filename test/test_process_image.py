"""End-to-end test of bdsf.process_image(), comparing the outputs with reference outputs.

The outputs are compared within a relative tolerance, set with the pytest
option --rtol. The default is suitable when the test runs on the same kind of
system (architecture, libraries) as the one that generated the reference
outputs (x86-64 Linux). Some fits in this test are ill-conditioned, so that
tiny differences in rounding can change their results; therefore, CI jobs,
which may run on other systems, use a larger tolerance (--rtol 0.03).
"""
import filecmp
import os
import shutil

import bdsf
from compare_outputs import compare_results

HERE = os.path.dirname(os.path.abspath(__file__))

# Operations that must have been done on the image
OPERATIONS = [
    'readimage', 'collapse', 'preprocess', 'rmsimage', 'threshold',
    'islands', 'gausfit', 'gaul2srl', 'make_residimage', 'wavelet_atrous',
    'shapelets', 'spectralindex', 'polarisation', 'psf_vary', 'cleanup'
]


def test_process_image(rtol, tmp_path, monkeypatch):
    # Run in a temporary directory, so that the outputs do not end up in the
    # source tree
    for name in ('tbdsf_process_image.in', 'tbdsf_process_image.in_fits'):
        shutil.copy(os.path.join(HERE, name), tmp_path)
    monkeypatch.chdir(tmp_path)

    img = bdsf.process_image('tbdsf_process_image.in', ncores=2, output_all=True)
    assert img
    missing = [oper for oper in OPERATIONS if oper not in img.completed_Ops]
    assert not missing, 'operations not completed: %s' % missing

    # Check if the outputs agree with the reference ones. Catalogs and other
    # text files are not compared, because small differences in a few fits can
    # change them considerably.
    assert compare_results(
        filecmp.dircmp("tbdsf_process_image.in_fits_pybdsf", os.path.join(HERE, "reference_outputs")),
        rtol=rtol,
        verbosity=0,  # only print warnings and errors
        check_images=True,  # compare the rms values (within rtol) of images
        check_catalogs=False,  # compare entries (within rtol) in FITS catalogs
        check_other=False  # compare entries in text files
    ), 'outputs differ from the reference outputs (see the log above)'
