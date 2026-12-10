import pytest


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
