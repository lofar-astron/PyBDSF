import numpy as N
import pytest


class FakeImage:
    """Minimal stand-in for an Image, for unit tests of functions that use only
    its ch0, mean and rms arrays and its beam area."""

    def __init__(self, shape=(50, 60)):
        self.ch0_arr = N.ones(shape, dtype=N.float32)
        self.mean_arr = N.zeros(shape, dtype=N.float32)
        self.rms_arr = N.ones(shape, dtype=N.float32)

    def pixel_beamarea(self):
        return 1.0


def pytest_addoption(parser):
    parser.addoption(
        "--rtol",
        type=float,
        default=0.001,
        help="Relative tolerance for comparing the outputs of test_process_image "
        "with the reference outputs (default: %(default)s)",
    )
    parser.addoption(
        "--outdir",
        default=None,
        help="Directory where test_process_image writes its outputs, so that "
        "they are kept after the test (default: a temporary directory)",
    )


@pytest.fixture
def rtol(request):
    return request.config.getoption("--rtol")


@pytest.fixture
def outdir(request, tmp_path):
    return request.config.getoption("--outdir") or str(tmp_path)


@pytest.fixture
def fake_image():
    """Factory for a FakeImage: call it with the image shape."""
    return FakeImage
