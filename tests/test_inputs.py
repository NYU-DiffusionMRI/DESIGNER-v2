"""Unit tests for the pure helpers of designer2.pipeline.inputs."""

import pytest

from designer2.pipeline.inputs import te_to_seconds


@pytest.mark.parametrize(("te", "expected"), [(0.06, 0.06), (60, 0.06), (78.5, 0.0785)])
def test_te_to_seconds(te, expected):
    assert te_to_seconds(te) == pytest.approx(expected)
