from pathlib import Path

import nibabel as nib
import numpy as np
import pytest
import yaml
from scipy.io import loadmat, savemat

from tests.test_rician_sh import protocol


def pytest_addoption(parser):
    parser.addoption(
        "--no-cleanup",
        action="store_true",
        default=False,
        help="Skip cleanup of DESIGNER's scratch (processing) directory and TMI's params directory.",
    )


@pytest.fixture(scope="session")
def tolerance_config() -> dict:
    with open("tests/tolerance_config.yaml") as f:
        config = yaml.safe_load(f)

    return config


@pytest.fixture
def inputs(tmp_path):
    """Small synthetic magnitude DWI, sigma, mask, bval/bvec and SMI prior for tmi CLI tests."""
    b, g = protocol()
    signal = 0.6 * np.exp(-b * 2 * g[:, 2] ** 2) + 0.4 * np.exp(-b * (0.5 + g[:, 2] ** 2))
    rng = np.random.default_rng(12)
    shape = (2, 2, 1)
    noisy = np.hypot(
        signal + 0.12 * rng.normal(size=shape + (b.size,)),
        0.12 * rng.normal(size=shape + (b.size,)),
    )
    for name, data in [("dwi", noisy), ("sigma", np.full(shape, 0.12)), ("mask", np.ones(shape))]:
        nib.save(nib.Nifti1Image(data, np.eye(4)), tmp_path / f"{name}.nii")
    np.savetxt(tmp_path / "dwi.bval", [b * 1000])
    np.savetxt(tmp_path / "dwi.bvec", g.T)
    priors = loadmat(Path(__file__).parents[1] / "constant/SMI_Gaussian_noFWPrior.mat")
    prior = next(v for k, v in priors.items() if not k.startswith("__"))
    savemat(tmp_path / "prior.mat", {"prior": prior[:3000]})
    return tmp_path
