import pytest


def pytest_addoption(parser):
    parser.addoption(
        "--rtol",
        type=float,
        default=0.001,
        help="Relative tolerance for comparing the outputs of test_process_image "
        "with the reference outputs (default: %(default)s)",
    )


@pytest.fixture
def rtol(request):
    return request.config.getoption("--rtol")
