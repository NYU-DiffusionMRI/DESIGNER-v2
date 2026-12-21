"""Unit tests for the pure helpers of the -rpe_pair eddy path."""

import pytest

from designer2.eddy.rpe_pair import matching_te_series, resolve_rpe_te


@pytest.mark.parametrize(
    ("cli_te", "sidecar_te", "expected"),
    [
        (60, None, 0.06),  # -rpe_te only, in ms
        (0.06, None, 0.06),  # -rpe_te only, in s
        (None, 0.06, 0.06),  # sidecar only
        (60, 0.06, 0.06),  # both agree (ms vs s)
        (60, 0.0602, 0.06),  # within 0.5 ms: -rpe_te wins
    ],
)
def test_resolve_rpe_te(cli_te, sidecar_te, expected):
    assert resolve_rpe_te(cli_te, sidecar_te) == pytest.approx(expected)


def test_resolve_rpe_te_rejects_missing_te():
    with pytest.raises(ValueError, match="echo time is unknown"):
        resolve_rpe_te(None, None)


def test_resolve_rpe_te_rejects_cli_sidecar_mismatch():
    with pytest.raises(ValueError, match="does not match EchoTime"):
        resolve_rpe_te(60, 0.078)


@pytest.mark.parametrize(
    ("te_per_series_s", "rpe_te_s", "expected"),
    [
        ([0.06, 0.078], 0.06, 0),
        ([0.06, 0.078], 0.078, 1),
        ([0.092, 0.092, 0.062], 0.092, 0),  # several series match: the first
        ([0.0601, 0.078], 0.06, 0),  # within 0.5 ms
    ],
)
def test_matching_te_series(te_per_series_s, rpe_te_s, expected):
    assert matching_te_series(te_per_series_s, rpe_te_s) == expected


def test_matching_te_series_rejects_no_match():
    with pytest.raises(ValueError, match=r"no input series matches .*\(62 ms\)"):
        matching_te_series([0.06, 0.078], 0.062)
