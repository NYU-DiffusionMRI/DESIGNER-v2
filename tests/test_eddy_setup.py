"""Unit tests for the pure helpers behind run_eddy's setup section."""

import numpy as np
import pytest

from designer2.pipeline.steps import _eddy_options, _fakeb_grad, _has_variable


def test_eddy_options_without_seed():
    assert _eddy_options(False) == "--cnr_maps --repol --data_is_shelled"


def test_eddy_options_with_seed_appends_initrand():
    assert _eddy_options(True) == "--cnr_maps --repol --data_is_shelled --initrand"


@pytest.mark.parametrize(
    ("values", "expected"),
    [
        ([0.06], False),  # single series
        ([0.06, 0.06, 0.06], False),
        ([0.06, 0.078], True),  # variable TE
        ([1, 1, 0.6], True),  # variable b-shape, differing only in the last series
    ],
)
def test_has_variable(values, expected):
    assert _has_variable(values) is expected


def _write_series(tmp_path, name, bvals, bvecs):
    bval, bvec = tmp_path / f"{name}.bval", tmp_path / f"{name}.bvec"
    np.savetxt(bval, np.atleast_2d(bvals))
    np.savetxt(bvec, np.asarray(bvecs).T)  # FSL layout: 3 x N
    return str(bval), str(bvec)


def test_fakeb_grad_scales_each_series_and_concatenates(tmp_path):
    vecs1 = [[0, 0, 0], [1, 0, 0]]
    vecs2 = [[0, 0, 0], [0, 1, 0], [0, 0, 1]]
    bval1, bvec1 = _write_series(tmp_path, "s1", [0, 1000], vecs1)
    bval2, bvec2 = _write_series(tmp_path, "s2", [0, 1000, 2000], vecs2)

    grad = _fakeb_grad([bval1, bval2], [bvec1, bvec2], [0.85, 1.2])

    assert grad.shape == (5, 4)
    np.testing.assert_array_equal(grad[:, :3], vecs1 + vecs2)
    np.testing.assert_allclose(grad[:, 3], [0, 850, 0, 1200, 2400])


def test_fakeb_grad_single_volume_series(tmp_path):
    bval, bvec = _write_series(tmp_path, "b0", [0], [[0, 0, 0]])
    bval_dw, bvec_dw = _write_series(tmp_path, "dw", [1000, 1000], [[1, 0, 0], [0, 1, 0]])

    grad = _fakeb_grad([bval, bval_dw], [bvec, bvec_dw], [1.0, 0.5])

    np.testing.assert_allclose(grad[:, 3], [0, 500, 500])
