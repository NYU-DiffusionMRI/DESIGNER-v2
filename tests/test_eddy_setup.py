"""Unit tests for the pure helpers behind run_eddy's setup section."""

from collections.abc import Iterable, Sequence
from pathlib import Path

import numpy as np
import pytest

from designer2.pipeline.steps import (
    RpeMode,
    _eddy_options,
    _fakeb_grad,
    _has_variable,
    _resolve_rpe_mode,
)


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


def _fsl_row(values: Iterable[float]) -> str:
    """Format one row as FSL writes it: whole numbers without a decimal point (0, not 0.0)."""
    return " ".join(str(int(v)) if float(v).is_integer() else str(v) for v in values)


def _write_series(
    tmp_path: Path, name: str, bvals: Sequence[float], bvecs: Sequence[Sequence[float]]
) -> tuple[str, str]:
    """Write <name>.bval (one row) and <name>.bvec (3 rows: x, y, z) in FSL layout."""
    bval, bvec = tmp_path / f"{name}.bval", tmp_path / f"{name}.bvec"
    bval.write_text(_fsl_row(bvals) + "\n")
    bvec.write_text("\n".join(_fsl_row(axis) for axis in zip(*bvecs, strict=True)) + "\n")
    return str(bval), str(bvec)


def test_fakeb_grad_scales_each_series_and_concatenates(tmp_path):
    vecs1 = [[0, 0, 0], [0.6, 0.8, 0]]
    vecs2 = [[0, 0, 0], [0, -0.6, 0.8], [0, 0, 1]]
    bval1, bvec1 = _write_series(tmp_path, "s1", [0, 1000], vecs1)
    bval2, bvec2 = _write_series(tmp_path, "s2", [0, 1000, 2000], vecs2)

    grad = _fakeb_grad([bval1, bval2], [bvec1, bvec2], [0.85, 1.2])

    assert grad.shape == (5, 4)
    np.testing.assert_array_equal(grad[:, :3], vecs1 + vecs2)
    np.testing.assert_allclose(grad[:, 3], [0, 850, 0, 1200, 2400])


def test_fakeb_grad_single_volume_series(tmp_path):
    bval, bvec = _write_series(tmp_path, "b0", [0], [[0, 0, 0]])
    bval_dw, bvec_dw = _write_series(tmp_path, "dw", [1000, 1000], [[0.6, 0.8, 0], [0, 1, 0]])

    grad = _fakeb_grad([bval, bval_dw], [bvec, bvec_dw], [1.0, 0.5])

    np.testing.assert_allclose(grad[:, 3], [0, 500, 500])


@pytest.mark.parametrize(
    ("kwargs", "expected"),
    [
        ({"rpe_pair": "/data/pa.nii.gz"}, RpeMode.PAIR),
        ({"rpe_none": True}, RpeMode.NONE),
        ({"rpe_all": "/data/rpe_dwi.nii.gz"}, RpeMode.ALL),
        ({"rpe_header": True}, RpeMode.HEADER),
    ],
)
def test_resolve_rpe_mode(kwargs, expected):
    args = {"rpe_pair": None, "rpe_none": False, "rpe_all": None, "rpe_header": False} | kwargs
    assert _resolve_rpe_mode(**args) is expected


def test_resolve_rpe_mode_rejects_no_option():
    with pytest.raises(ValueError, match="needs one of"):
        _resolve_rpe_mode(rpe_pair=None, rpe_none=False, rpe_all=None, rpe_header=False)


def test_resolve_rpe_mode_rejects_several_options():
    with pytest.raises(ValueError, match="-rpe_pair, -rpe_none"):
        _resolve_rpe_mode(rpe_pair="/data/pa.nii.gz", rpe_none=True, rpe_all=None, rpe_header=False)


def test_rpe_mode_is_a_str():
    assert RpeMode.PAIR == "pair"
    assert f"-rpe_{RpeMode.ALL}" == "-rpe_all"
