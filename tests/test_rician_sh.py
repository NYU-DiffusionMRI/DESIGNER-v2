"""Numerical and SMI integration checks; no external imaging data required."""

import numpy as np
import pytest
from scipy.linalg import lstsq
from scipy.optimize import least_squares
from scipy.stats import rice

from designer2.rician_sh import fit_rician_sh, nonnegative_directions, rician_mean_and_derivative
from designer2.smi import SMI


def protocol():
    rng = np.random.default_rng(7)
    dirs = rng.normal(size=(90, 3))
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    return np.repeat([0.0, 1.0, 2.0], [6, 90, 90]), np.vstack((np.zeros((6, 3)), dirs, dirs))


def model(rician=False, **kwargs):
    b, g = protocol()
    obj = SMI(b, g, rician_sh=rician, compartments=["IAS", "EAS"], **kwargs)
    obj.set_lmax_rotinv_smi()
    return obj


def test_mean_and_analytic_jacobian():
    value, derivative = rician_mean_and_derivative(1.0, 1.0)
    np.testing.assert_allclose(value, rice.mean(1.0), rtol=1e-14)
    assert 0 < derivative < 1
    s = np.r_[-30.0, -3.0, -0.1, 0.0, np.geomspace(0.001, 30, 50)]
    value, derivative = rician_mean_and_derivative(s, 1.0)
    np.testing.assert_allclose(value, rice.mean(np.abs(s)), rtol=1e-13)
    h = 1e-5
    numerical = (
        rician_mean_and_derivative(s + h, 1.0)[0] - rician_mean_and_derivative(s - h, 1.0)[0]
    ) / (2 * h)
    np.testing.assert_allclose(derivative, numerical, atol=1e-9)
    value, derivative = rician_mean_and_derivative(s, 1e-100)
    np.testing.assert_allclose(value, np.abs(s), atol=1e-99)
    np.testing.assert_allclose(derivative, np.sign(s), atol=1e-10)
    np.testing.assert_array_equal(rician_mean_and_derivative(s, 0)[0], np.abs(s))


@pytest.mark.parametrize("scale", [1e-6, 1.0, 1e6])
def test_fit_matches_independent_scipy_solver_and_rescaling(scale):
    rng = np.random.default_rng(17)
    obj = model()
    y = obj.get_even_sh(obj.dirs[6:96], 4)
    true = rng.normal(0, 0.03, (15, 7))
    true[0] = 2
    sigma = np.linspace(0.05, 0.3, 7)
    m = np.hypot(y @ true + rng.normal(size=(90, 7)) * sigma, rng.normal(size=(90, 7)) * sigma)
    initial = lstsq(y, np.sqrt(np.maximum(0, m * m - sigma * sigma)))[0]
    fitted = fit_rician_sh(y, m * scale, sigma * scale, chunk_size=3) / scale
    reference = np.column_stack(
        [
            least_squares(
                lambda c, *, i=i: rician_mean_and_derivative(y @ c, sigma[i])[0] - m[:, i],
                initial[:, i],
                method="lm",
                ftol=1e-12,
                xtol=1e-12,
                gtol=1e-12,
            ).x
            for i in range(7)
        ]
    )
    np.testing.assert_allclose(fitted, reference, atol=2e-5, rtol=2e-4)


def test_known_expectation_recovery_and_zero_noise():
    obj = model()
    y = obj.get_even_sh(obj.dirs[6:96], 4)
    coefficients = np.zeros((15, 4))
    coefficients[0] = 2
    coefficients[3] = 0.2
    m = rician_mean_and_derivative(y @ coefficients, 0.3)[0]
    initial = lstsq(y, m)[0]
    fitted = fit_rician_sh(y, m, np.full(4, 0.3))
    np.testing.assert_allclose(fitted, coefficients, atol=1e-7)
    assert np.linalg.norm(initial - coefficients) > 0.1
    np.testing.assert_array_equal(fit_rician_sh(y, m, np.zeros(4)), initial)
    np.testing.assert_allclose(fit_rician_sh(y, m, np.full(4, 1e-12)), initial, atol=1e-10)


def test_all_nonlinear_seeds_use_clipped_corrected_lls_with_raw_objective(monkeypatch):
    from types import SimpleNamespace

    import designer2.rician_sh as module

    basis = np.array([[1.0, -1.0], [1.0, 0.0], [1.0, 1.0]])
    grid = np.array([[1.0, -2.0], [1.0, 2.0]])
    measured = np.array([[0.2, 0.5], [0.5, 1.0], [2.0, 3.0]])
    sigma = np.array([1.0, 0.8])
    original = measured.copy()
    expected = lstsq(basis, np.sqrt(np.maximum(0, measured**2 - sigma**2)))[0]
    assert np.min(grid @ expected) < 0  # Corrected LLS need not be feasible.
    batch_calls = []

    def batch(y, raw, noise, initial):
        batch_calls.append(initial.copy())
        np.testing.assert_array_equal(raw, original.T)
        np.testing.assert_array_equal(noise, sigma)
        return initial, 0

    monkeypatch.setattr(module, "_fit_batch", batch)
    constrained_calls = []

    def constrained(fun, initial, **kwargs):
        voxel = len(constrained_calls)
        scale = measured[:, voxel].max()
        constrained_calls.append(initial.copy() * scale)
        probe = np.array([0.6, 0.1])
        residual = (
            rician_mean_and_derivative(basis @ probe, sigma[voxel] / scale)[0]
            - original[:, voxel] / scale
        )
        objective_scale = 2 / np.linalg.norm(basis, ord=2) ** 2
        np.testing.assert_allclose(fun(probe)[0], 0.5 * (residual @ residual) * objective_scale)
        return SimpleNamespace(x=np.array([1.0, 0.0]), success=True)

    monkeypatch.setattr(module, "minimize", constrained)
    module.fit_rician_sh(basis, measured, sigma, constraint_basis=grid)
    np.testing.assert_allclose(batch_calls[0], expected.T, atol=0)
    np.testing.assert_allclose(np.array(constrained_calls), expected.T, atol=1e-15)
    np.testing.assert_array_equal(measured, original)


def test_all_clipped_measurements_have_zero_start_and_finite_fit():
    basis = np.ones((4, 1))
    fitted = fit_rician_sh(basis, np.full((4, 2), 0.5), np.ones(2), constraint_basis=basis)
    np.testing.assert_array_equal(fitted, np.zeros((1, 2)))


@pytest.mark.parametrize("clipped", [False, True])
def test_parallel_blocks_preserve_coefficients_and_diagnostics(clipped):
    # More than 32 voxels exercises multiple process blocks, including an
    # uneven final block, and both noisy and exactly zero-noise data.
    rng = np.random.default_rng(331)
    dirs = nonnegative_directions(24)
    model = SMI(np.ones(24), dirs)
    basis = model.get_even_sh(dirs, 2)
    grid = model.get_even_sh(nonnegative_directions(512), 2)
    raw = np.hypot(0.1 + 0.4 * rng.normal(size=(24, 65)), 0.4 * rng.normal(size=(24, 65)))
    noise = np.full(65, 0.4)
    noise[:3] = 0
    serial_diagnostics, parallel_diagnostics = {}, {}
    serial = fit_rician_sh(
        basis,
        raw,
        noise,
        constraint_basis=grid,
        constrained_max_iter=300,
        diagnostics=serial_diagnostics,
        clipped=clipped,
    )
    parallel = fit_rician_sh(
        basis,
        raw,
        noise,
        constraint_basis=grid,
        constrained_max_iter=300,
        diagnostics=parallel_diagnostics,
        clipped=clipped,
        n_jobs=2,
    )
    np.testing.assert_allclose(parallel, serial, atol=1e-10, rtol=1e-10)
    for key in serial_diagnostics:
        np.testing.assert_array_equal(parallel_diagnostics[key], serial_diagnostics[key])
    assert np.min(grid @ parallel) >= -1e-12


@pytest.mark.parametrize("shape", [(2, 2, 2), (2, 2, 1)])
def test_smi_shell_invariants_mask_and_unchanged_zero_noise(shape):
    b, g = protocol()
    # l=0 + l=2 signal lies exactly within both shells' SH spaces.
    signal = np.r_[np.ones(6), 0.7 + 0.1 * g[6:96, 2] ** 2, 0.4 + 0.1 * g[96:, 2] ** 2]
    dwi = np.broadcast_to(signal, shape + (b.size,)).copy()
    mask = np.ones(shape, bool)
    mask[0, 0, 0] = False
    sigma = np.full(shape, 0.2)
    sigma[~mask] = np.nan
    measured = rician_mean_and_derivative(dwi, 0.2)[0]
    measured[~mask] = np.nan
    outputs = []
    for use_rician in (False, True):
        obj = model(use_rician)
        obj.mask = mask
        outputs.append(
            obj.fit2D4D_LLS_RealSphHarm_wSorting_norm_var(
                measured, mask, rank1sl=False, sigma=sigma
            )
        )
    clean = model()
    clean.mask = mask
    truth = clean.fit2D4D_LLS_RealSphHarm_wSorting_norm_var(dwi, mask, rank1sl=False)
    np.testing.assert_allclose(outputs[1][..., :3][mask], truth[..., :3][mask], atol=1e-7)
    assert np.all(outputs[1][~mask] == 0)
    obj = model(True)
    obj.mask = mask
    zero = obj.fit2D4D_LLS_RealSphHarm_wSorting_norm_var(
        measured, mask, rank1sl=False, sigma=np.zeros(shape)
    )
    np.testing.assert_allclose(zero, outputs[0], rtol=1e-12, atol=1e-15)


@pytest.mark.parametrize(
    "sigma, message",
    [
        (None, "explicit sigma"),
        (np.ones((3, 3, 3)), "shape"),
        (np.full((2, 2, 2), -1.0), "nonnegative"),
        (np.full((2, 2, 2), np.nan), "finite"),
        (np.full((2, 2, 2), np.inf), "finite"),
    ],
)
def test_invalid_sigma(sigma, message):
    obj = model(True)
    obj.mask = np.ones((2, 2, 2), bool)
    dwi = np.ones((2, 2, 2, 186))
    with pytest.raises(ValueError, match=message):
        obj.fit2D4D_LLS_RealSphHarm_wSorting_norm_var(dwi, obj.mask, sigma=sigma)


def test_no_implicit_sigma_or_double_correction():
    obj = model(True)
    with pytest.raises(ValueError, match="explicit sigma"):
        obj.fit(np.ones((2, 2, 2, 186)))
    with pytest.raises(ValueError, match="combined"):
        model(True, noise_bias="rician")


@pytest.mark.parametrize("value", [np.nan, np.inf])
def test_invalid_magnitude_data(value):
    obj = model(True)
    obj.mask = np.ones((2, 2, 2), bool)
    dwi = np.ones((2, 2, 2, 186))
    dwi[0, 0, 0, 8] = value
    with pytest.raises(ValueError, match="finite DWI"):
        obj.fit2D4D_LLS_RealSphHarm_wSorting_norm_var(dwi, obj.mask, sigma=np.ones((2, 2, 2)))


def test_clipped_sh_requires_magnitude_observations():
    b, g = protocol()
    obj = SMI(b, g, rician_sh_clip=True)
    obj.mask = np.ones((2, 2, 2), bool)
    dwi = np.ones((2, 2, 2, 186))
    dwi[0, 0, 0, 8] = -1
    with pytest.raises(ValueError, match="nonnegative magnitude DWI"):
        obj.fit2D4D_LLS_RealSphHarm_wSorting_norm_var(dwi, obj.mask, sigma=np.ones((2, 2, 2)))


def test_isotropic_shells_and_multiple_echo_times():
    b, g = protocol()
    b = np.tile(b, 2)
    g = np.tile(g, (2, 1))
    te = np.repeat([60.0, 90.0], 186)
    beta = np.ones_like(b)
    beta[96:186] = 0
    beta[282:] = 0
    clean = np.broadcast_to((np.exp(-b * 0.7 - te / 100))[None, None, None, :], (2, 2, 2, b.size))
    data = rician_mean_and_derivative(clean, 0.2)[0]
    outputs = []
    for use_rician in (False, True):
        obj = SMI(b, g, beta=beta.copy(), echo_time=te, rician_sh=use_rician)
        obj.set_lmax_rotinv_smi()
        obj.mask = np.ones((2, 2, 2), bool)
        outputs.append(
            obj.fit2D4D_LLS_RealSphHarm_wSorting_norm_var(
                data, obj.mask, rank1sl=False, sigma=np.full((2, 2, 2), 0.2)
            )
        )
    for shell in range(obj.table_4d.shape[1]):
        expected = np.exp(-obj.table_4d[0, shell] * 0.7 - obj.table_4d[3, shell] / 100)
        np.testing.assert_allclose(outputs[1][..., shell], expected, atol=1e-7)


def test_default_float32_data_keep_double_precision_shell_means():
    # Preserve the original vectorize() float64 accumulation, even when the
    # DWI loader supplies float32. Float32 means perturb the downstream fit.
    obj = model()
    obj.mask = np.ones((2, 2, 2), bool)
    rng = np.random.default_rng(29)
    dwi = rng.uniform(100, 1000, (2, 2, 2, 186)).astype(np.float32)
    actual = obj.fit2D4D_LLS_RealSphHarm_wSorting_norm_var(dwi, obj.mask)
    expected = dwi[..., :6].astype(float).mean(axis=-1)
    np.testing.assert_allclose(actual[..., 0], expected, rtol=1e-15)


@pytest.mark.parametrize("scale", [1e-6, 1.0, 1e6])
def test_nonnegative_zero_noise_has_known_constrained_linear_solution(scale):
    # Minimize 3*(c0-1)^2 + 2*(c1-1)^2 subject to c0 >= 2*abs(c1).
    # The solution is c0=8/7, c1=4/7; ordinary LLS is [1,1].
    basis = np.array([[1.0, -1.0], [1.0, 0.0], [1.0, 1.0]])
    constraints = np.array([[1.0, -2.0], [1.0, 2.0]])
    measured = np.array([[0.0], [1.0], [2.0]]) * scale
    initial = lstsq(basis, measured)[0]
    result = fit_rician_sh(basis, measured, np.zeros(1), constraint_basis=constraints) / scale
    np.testing.assert_allclose(result[:, 0], [8 / 7, 4 / 7], atol=1e-7)
    assert np.min(constraints @ result) >= -1e-12
    # Default unconstrained zero-noise behavior is preserved for diagnostics.
    np.testing.assert_array_equal(fit_rician_sh(basis, measured, np.zeros(1)), initial)


def test_nonnegative_low_snr_signal_on_acquired_and_dense_grid():
    rng = np.random.default_rng(20261120)
    obj = model()
    basis = obj.get_even_sh(obj.dirs[6:66], 4)
    grid = obj.get_even_sh(nonnegative_directions(4096), 4)
    sigma = np.full(12, 0.4)
    measured = np.hypot(0.3 + 0.4 * rng.normal(size=(60, 12)), 0.4 * rng.normal(size=(60, 12)))
    old = fit_rician_sh(basis, measured, sigma)
    assert (grid @ old).min() < -0.1
    result = fit_rician_sh(basis, measured, sigma, constraint_basis=grid, chunk_size=3)
    assert (grid @ result).min() >= -1e-10
    assert (basis @ result).min() >= -1e-10
    assert np.isfinite(result).all()


def test_nonnegative_constraint_does_not_change_feasible_fit():
    obj = model()
    basis = obj.get_even_sh(obj.dirs[6:96], 4)
    grid = obj.get_even_sh(nonnegative_directions(1024), 4)
    true = np.zeros((15, 2))
    true[0] = 3
    true[2] = 0.1
    measured = rician_mean_and_derivative(basis @ true, 0.1)[0]
    old = fit_rician_sh(basis, measured, np.full(2, 0.1))
    result = fit_rician_sh(basis, measured, np.full(2, 0.1), constraint_basis=grid)
    np.testing.assert_array_equal(result, old)
    np.testing.assert_allclose(result, true, atol=1e-7)


def test_nonnegative_failed_solver_returns_feasible_result_with_warning(monkeypatch):
    from types import SimpleNamespace

    import designer2.rician_sh as module

    basis = np.array([[1.0, -1.0], [1.0, 0.0], [1.0, 1.0]])
    grid = np.array([[1.0, -2.0], [1.0, 2.0]])
    monkeypatch.setattr(
        module,
        "minimize",
        lambda fun, x, **kwargs: SimpleNamespace(x=np.array([1.0, 1.0]), success=False),
    )
    with pytest.warns(RuntimeWarning, match="grid-feasible"):
        result = fit_rician_sh(
            basis, np.array([[0.0], [1.0], [2.0]]), np.zeros(1), constraint_basis=grid
        )
    assert (grid @ result).min() >= -1e-12


def test_constrained_iteration_budget_is_cumulative_and_returns_feasible_best(monkeypatch):
    from types import SimpleNamespace

    import designer2.rician_sh as module

    basis = np.array([[1.0, -1.0], [1.0, 0.0], [1.0, 1.0]])
    grid = np.array([[1.0, -2.0], [1.0, 2.0]])
    measured = np.array([[0.0], [1.0], [2.0]])
    initial = lstsq(basis, measured)[0]
    calls = []

    def slow(fun, x, **kwargs):
        calls.append((x.copy(), kwargs["options"]["maxiter"]))
        return SimpleNamespace(
            x=np.array([1.0, 0.5]), success=False, nit=min(2, kwargs["options"]["maxiter"])
        )

    monkeypatch.setattr(module, "minimize", slow)
    diagnostics = {}
    with pytest.warns(RuntimeWarning, match="constrained iteration limit"):
        fitted = fit_rician_sh(
            basis,
            measured,
            np.zeros(1),
            constraint_basis=grid,
            constrained_max_iter=3,
            diagnostics=diagnostics,
        )
    assert [c[1] for c in calls] == [3, 1]
    np.testing.assert_allclose(calls[0][0], initial[:, 0] / measured.max())
    assert np.min(np.vstack((basis, grid)) @ fitted) >= 0
    assert diagnostics["constrained_iterations"].tolist() == [3]
    assert diagnostics["early_stopped"].tolist() == [True]
    assert diagnostics["nonconverged"].tolist() == [True]


def test_smi_uses_nonnegative_signal_constraints_in_forward_projection():
    obj = model(True, rician_sh_nonnegative=True)
    obj.mask = np.ones((2, 2, 1), bool)
    obj.project_forward_SH = True
    rng = np.random.default_rng(31)
    data = np.hypot(
        0.3 + 0.4 * rng.normal(size=(2, 2, 1, 186)), 0.4 * rng.normal(size=(2, 2, 1, 186))
    )
    basis = obj.get_even_sh(obj.dirs[96:], 4)
    raw = data[..., 96:].reshape(-1, 90).T
    unconstrained = fit_rician_sh(basis, raw, np.full(4, 0.4))
    assert (basis @ unconstrained).min() < -0.01
    obj.fit2D4D_LLS_RealSphHarm_wSorting_norm_var(
        data, obj.mask, rank1sl=False, sigma=np.full(obj.mask.shape, 0.4)
    )
    assert np.isfinite(obj.signal_4d).all()
    assert obj.signal_4d[..., 6:].min() >= -1e-10


@pytest.mark.parametrize("amplitude", [0.4, 2.0])
def test_nonnegative_fit_restarts_spurious_zero_stationary_point(monkeypatch, amplitude):
    from types import SimpleNamespace

    import designer2.rician_sh as module

    original = module.minimize
    calls = []

    def stationary_first(fun, x, **kwargs):
        calls.append((x.copy(), kwargs["method"]))
        if len(calls) == 1:
            return SimpleNamespace(x=np.zeros_like(x), success=True)
        return original(fun, x, **kwargs)

    monkeypatch.setattr(module, "minimize", stationary_first)
    basis = np.array([[1.0, -1.0], [1.0, 0.0], [1.0, 1.0]])
    grid = np.array([[1.0, -2.0], [1.0, 2.0]])
    measured = np.full((3, 1), rician_mean_and_derivative(amplitude, 1.0)[0])
    corrected_initial = lstsq(basis, np.sqrt(np.maximum(0, measured**2 - 1)))[0]
    # At amplitude=2 the corrected-LLS backup costs less than zero. Checking
    # only the saved best coefficients would miss the solver's zero iterate.
    result = module._enforce_nonnegative(
        basis, measured, np.ones(1), corrected_initial, np.array([[1.0], [1.0]]), grid, 1
    )
    assert len(calls) >= 2
    np.testing.assert_allclose(calls[0][0], calls[1][0], atol=0)
    assert calls[1][1] == "trust-constr"
    np.testing.assert_allclose(result[:, 0], [amplitude, 0], atol=1e-5)
