"""Unit tests for the pure helpers of designer2.pipeline.inputs."""

import json

import pytest

from designer2.pipeline.inputs import read_sidecar_echo_time, te_to_seconds


@pytest.mark.parametrize(("te", "expected"), [(0.06, 0.06), (60, 0.06), (78.5, 0.0785)])
def test_te_to_seconds(te, expected):
    assert te_to_seconds(te) == pytest.approx(expected)


def test_read_sidecar_echo_time(tmp_path):
    sidecar = tmp_path / "rpe.json"
    sidecar.write_text(json.dumps({"EchoTime": 0.078}))
    assert read_sidecar_echo_time(str(sidecar)) == 0.078


def test_read_sidecar_echo_time_without_echo_time(tmp_path):
    sidecar = tmp_path / "rpe.json"
    sidecar.write_text(json.dumps({"PhaseEncodingDirection": "j"}))
    assert read_sidecar_echo_time(str(sidecar)) is None


def test_read_sidecar_echo_time_missing_file(tmp_path):
    assert read_sidecar_echo_time(str(tmp_path / "missing.json")) is None
