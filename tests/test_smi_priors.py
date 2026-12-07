"""Physical constraints of the saved priors used by the TMI CLI."""

from pathlib import Path

import numpy as np
import pytest
from scipy.io import loadmat

from designer2.smi import SMI

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(params=["noFW", "wFW"])
def prior(request):
    return request.param, loadmat(ROOT / "constant" / f"SMI_Gaussian_{request.param}Prior.mat")[
        "prior"
    ]


def test_saved_prior_constraints(prior):
    kind, samples = prior
    assert samples.shape == (100_000, 9)
    assert samples.dtype == np.float64
    assert np.all(np.isfinite(samples))
    fractions = np.column_stack((samples[:, 0], 1 - samples[:, 0] - samples[:, 4], samples[:, 4]))
    assert np.all((fractions >= 0) & (fractions <= 1))
    np.testing.assert_allclose(fractions.sum(axis=1), 1, rtol=0, atol=1e-15)
    if kind == "noFW":
        assert np.all(samples[:, 4] == 0)
    else:
        # Rejection sampling should leave a continuous fraction prior.
        assert np.all(fractions > 0)
    assert np.all(samples[:, 1:4] > 0)
    assert np.all(samples[:, 2] >= samples[:, 3])
    assert np.all(samples[:, 5:7] > 0)
    assert np.all((samples[:, 7:9] >= 0) & (samples[:, 7:9] <= 1))


def test_relaxation_preserves_nonnegative_fractions(prior):
    _, samples = prior
    fractions = np.column_stack((samples[:, 0], 1 - samples[:, 0] - samples[:, 4], samples[:, 4]))
    t2 = np.column_stack((samples[:, 5:7], np.full(len(samples), 1500)))
    for te in (0, 60, 80, 100, 150):
        weights = fractions * np.exp(-te / t2)
        assert np.all(weights >= 0)
        normalized = weights / weights.sum(axis=1, keepdims=True)
        assert np.all((normalized >= 0) & (normalized <= 1))
        np.testing.assert_allclose(normalized.sum(axis=1), 1, rtol=0, atol=1e-15)


def test_saved_prior_in_forward_model(prior):
    kind, samples = prior
    # Include the samples closest to the fraction boundary and a broad subset.
    indices = np.unique(
        np.concatenate(
            (np.arange(0, len(samples), 100), np.argsort(1 - samples[:, 0] - samples[:, 4])[:100])
        )
    )
    kernel = samples[indices, :7]
    b = np.tile([0.0, 1.0, 2.0, 5.0], 3)
    te = np.repeat([0.0, 60.0, 100.0], 4)
    shells = np.vstack((b, np.ones_like(b), np.ones_like(b), te))
    compartments = ["IAS", "EAS"] + (["FW"] if kind == "wFW" else [])
    model = SMI(
        bval=b,
        bvec=np.tile([0.0, 0.0, 1.0], (len(b), 1)),
        echo_time=te,
        compartments=compartments,
        training_prior=samples,
    )
    signal = model.rotinv_kell_wfw_b_beta_te_numerical(0, shells, kernel)
    assert np.all(np.isfinite(signal))
    assert np.all(signal >= 0)
    # At b=0, TE=0 the compartment weights sum to one.
    np.testing.assert_allclose(signal[:, 0], 1, rtol=0, atol=1e-15)
    for start in (0, 4, 8):
        assert np.all(np.diff(signal[:, start : start + 4], axis=1) <= 1e-14)
    assert np.all(signal[:, 8:12] <= signal[:, 4:8] + 1e-14)
    assert np.all(signal[:, 4:8] <= signal[:, :4] + 1e-14)
