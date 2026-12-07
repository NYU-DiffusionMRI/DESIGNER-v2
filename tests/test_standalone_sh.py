"""Standalone SH fits: analytic invariants, shell bookkeeping, no SM training."""

import numpy as np
import pytest
from scipy.special import eval_legendre
from scipy.stats import rice

from designer2.sh import fit_rotational_invariants
from designer2.smi import SMI
from tests.test_rician_sh import protocol


@pytest.mark.parametrize("rician", [False, True])
def test_explicit_order_recovers_analytic_invariants_without_training(monkeypatch, rician):
    def forbidden(*args, **kwargs):
        raise AssertionError("Standalone SH must not estimate noise or fit the SM")

    for method in ["fit", "set_priors", "set_sigma", "standard_model_mlfit_rot_invs"]:
        monkeypatch.setattr(SMI, method, forbidden)
    _, directions = protocol()
    directions = directions[6:96]
    amplitudes = [0.6, 0.12, 0.08, 0.04]
    clean = sum(
        a * eval_legendre(l, directions[:, 2])
        for l, a in zip(range(0, 7, 2), amplitudes, strict=True)
    )
    measured = rice.mean(clean / 0.2) * 0.2 if rician else clean
    dwi = np.stack([measured, np.full_like(measured, np.nan)]).reshape(2, 1, 1, -1)
    mask = np.array([True, False]).reshape(2, 1, 1)
    images, shells = fit_rotational_invariants(
        dwi,
        np.ones(len(clean)),
        directions,
        lmax=6,
        mask=mask,
        sigma=np.full(mask.shape, 0.2) if rician else None,
        rician=rician,
    )
    assert list(images) == ["S0", "S2", "S4", "S6"]
    assert shells == [
        dict(
            volume=0,
            b_value_s_per_mm2=1000.0,
            b_shape=1.0,
            echo_time_ms=0.0,
            n_measurements=90,
            lmax=6,
        )
    ]
    for l, a in zip(range(0, 7, 2), amplitudes, strict=True):
        assert images[f"S{l}"].shape == (2, 1, 1, 1)
        np.testing.assert_allclose(images[f"S{l}"][0, 0, 0, 0], a / (2 * l + 1), atol=2e-7)
        assert images[f"S{l}"][1, 0, 0, 0] == 0


def test_zero_order_is_explicit_and_default_uses_all_fitted_orders():
    b, g = protocol()
    data = (1 + 0.2 * g[:, 2] ** 2).reshape(1, 1, 1, -1)
    images, shells = fit_rotational_invariants(data, b, g, lmax=0)
    assert list(images) == ["S0"]
    np.testing.assert_allclose(images["S0"].ravel(), [data[..., b == x].mean() for x in [0, 1, 2]])
    assert all(s["lmax"] == 0 for s in shells)
    images, shells = fit_rotational_invariants(data, b, g)
    assert list(images) == ["S0", "S2", "S4"]
    assert [s["lmax"] for s in shells] == [0, 2, 4]
    assert images["S4"][0, 0, 0, 1] == 0


def test_multiple_echo_times_and_shapes_keep_shell_mapping():
    _, g = protocol()
    g = g[6:96]
    b = np.ones(270)
    beta = np.repeat([1.0, 0.0, 1.0], 90)
    te = np.repeat([90.0, 60.0, 60.0], 90)
    data = np.repeat([0.4, 0.7, 0.8], 90).reshape(1, 1, 1, -1)
    images, shells = fit_rotational_invariants(
        data, b, np.tile(g, (3, 1)), beta=beta, echo_time=te, lmax=4
    )
    assert [(s["b_shape"], s["echo_time_ms"], s["lmax"]) for s in shells] == [
        (0.0, 60.0, 0),
        (1.0, 60.0, 4),
        (1.0, 90.0, 4),
    ]
    np.testing.assert_allclose(images["S0"].ravel(), [0.7, 0.8, 0.4], atol=1e-7)
    assert images["S2"][0, 0, 0, 0] == images["S4"][0, 0, 0, 0] == 0


def test_unidentifiable_order_fails_before_nonlinear_fit():
    _, g = protocol()
    g = g[6:16]
    with pytest.raises(ValueError, match="needs at least 28 directions"):
        fit_rotational_invariants(np.ones((1, 1, 1, 10)), np.ones(10), g, lmax=6)
    with pytest.raises(ValueError, match="rank-deficient"):
        fit_rotational_invariants(
            np.ones((1, 1, 1, 90)), np.ones(90), np.tile([0.0, 0.0, 1.0], (90, 1)), lmax=2
        )


@pytest.mark.parametrize("rician", [False, True])
def test_per_shell_orders_recover_analytic_invariants_in_sorted_order(rician):
    b, g = protocol()
    clean = np.ones(b.size)
    clean[b == 1] = 0.6 + 0.12 * eval_legendre(2, g[b == 1, 2])
    clean[b == 2] = (
        0.3 + 0.09 * eval_legendre(2, g[b == 2, 2]) + 0.06 * eval_legendre(4, g[b == 2, 2])
    )
    measured = clean.copy()
    if rician:
        measured = rice.mean(clean / 0.15) * 0.15
    permutation = np.random.default_rng(13).permutation(b.size)
    orders = np.array([0, 2, 4])
    images, shells = fit_rotational_invariants(
        measured[permutation].reshape(1, 1, 1, -1),
        b[permutation],
        g[permutation],
        lmax=orders,
        rician=rician,
        sigma=np.full((1, 1, 1), 0.15),
    )
    np.testing.assert_array_equal(orders, [0, 2, 4])
    assert [s["lmax"] for s in shells] == [0, 2, 4]
    np.testing.assert_allclose(images["S0"].ravel(), [1, 0.6, 0.3], atol=2e-7)
    np.testing.assert_allclose(images["S2"].ravel(), [0, 0.12 / 5, 0.09 / 5], atol=2e-7)
    np.testing.assert_allclose(images["S4"].ravel(), [0, 0, 0.06 / 9], atol=2e-7)


@pytest.mark.parametrize("orders", [[], [0, 3, 4], [0, -2, 4], [0.0, 2.0, 4.0], [[0, 2, 4]]])
def test_invalid_per_shell_orders_are_rejected(orders):
    b, g = protocol()
    with pytest.raises(ValueError, match="nonnegative even integer"):
        fit_rotational_invariants(np.ones((1, 1, 1, b.size)), b, g, lmax=orders)


def test_per_shell_list_must_include_every_shell():
    b, g = protocol()
    with pytest.raises(ValueError, match="expected 3, got 2"):
        fit_rotational_invariants(np.ones((1, 1, 1, b.size)), b, g, lmax=[2, 4])
