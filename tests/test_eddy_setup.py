"""Unit tests for the pure helpers behind run_eddy's setup section."""

import pytest

from designer2.pipeline.steps import _eddy_options, _has_variable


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
