"""Unit tests for the pure helpers of the -rpe_pair eddy path."""

import pytest

from designer2.eddy.rpe_pair import (
    _b0pe_command,
    _b0pe_volumes,
    matching_te_series,
    resolve_b0pe_series,
    resolve_rpe_te,
    rpe_te_warnings,
)


@pytest.mark.parametrize(
    ("cli_te_s", "sidecar_te_s", "expected"),
    [
        (0.06, None, 0.06),  # -rpe_te only
        (None, 0.06, 0.06),  # sidecar only
        (0.06, 0.06, 0.06),  # both agree
        (0.06, 0.0602, 0.06),  # within 0.5 ms: -rpe_te wins
        (0.06, 0.078, 0.06),  # disagree: -rpe_te wins (rpe_te_warnings reports it)
        (None, None, None),  # neither: unknown
    ],
)
def test_resolve_rpe_te(cli_te_s, sidecar_te_s, expected):
    assert resolve_rpe_te(cli_te_s, sidecar_te_s) == expected


@pytest.mark.parametrize(
    ("te_per_series_s", "cli_te_s", "sidecar_te_s"),
    [
        ([0.06, 0.078], 0.06, 0.0602),  # -rpe_te and sidecar within 0.5 ms
        ([0.06, 0.078], 0.06, None),
        ([0.06, 0.078], None, 0.06),
        ([0.06, 0.06], 0.06, None),  # single TE, same as the RPE TE
        ([0.06, 0.06], None, None),  # single TE, RPE TE unknown
        ([0, 0], 0.078, None),  # single TE, input TE unknown
    ],
)
def test_rpe_te_warnings_none(te_per_series_s, cli_te_s, sidecar_te_s):
    assert rpe_te_warnings(te_per_series_s, cli_te_s, sidecar_te_s) == []


def test_rpe_te_warnings_cli_sidecar_mismatch():
    (msg,) = rpe_te_warnings([0.06, 0.078], 0.06, 0.078)
    assert "-rpe_te (60 ms) does not match" in msg
    assert "(78 ms). Using -rpe_te" in msg


def test_rpe_te_warnings_single_te_differs_from_rpe_te():
    (msg,) = rpe_te_warnings([0.06, 0.06], None, 0.078)
    assert "echo time (78 ms) differs from the input series' (60 ms)" in msg


def test_rpe_te_warnings_both():
    # -rpe_te wins, and it differs from the single input TE too
    msgs = rpe_te_warnings([0.06, 0.06], 0.078, 0.06)
    assert len(msgs) == 2
    assert "echo time (78 ms) differs from the input series' (60 ms)" in msgs[1]


@pytest.mark.parametrize(
    ("te_per_series_s", "rpe_te_s", "expected"),
    [
        ([0.06, 0.078], 0.06, [0]),
        ([0.06, 0.078], 0.078, [1]),
        ([0.092, 0.062, 0.092], 0.092, [0, 2]),  # several series match: all of them
        ([0.0601, 0.078], 0.06, [0]),  # within 0.5 ms
    ],
)
def test_matching_te_series(te_per_series_s, rpe_te_s, expected):
    assert matching_te_series(te_per_series_s, rpe_te_s) == expected


def test_matching_te_series_rejects_no_match():
    with pytest.raises(ValueError, match=r"no input series matches .*\(62 ms\)"):
        matching_te_series([0.06, 0.078], 0.062)


@pytest.mark.parametrize("rpe_te_s", [None, 0.06, 0.078])
def test_resolve_b0pe_series_single_te_is_every_series(rpe_te_s):
    # single TE: every series, whatever the RPE echo time (even unknown)
    assert resolve_b0pe_series([0.06, 0.06], rpe_te_s) == [0, 1]


def test_resolve_b0pe_series_variable_te():
    assert resolve_b0pe_series([0.06, 0.078, 0.078], 0.078) == [1, 2]


def test_resolve_b0pe_series_variable_te_needs_rpe_te():
    with pytest.raises(ValueError, match="different echo times"):
        resolve_b0pe_series([0.06, 0.078], None)


def test_b0pe_command_whole_input():
    assert (
        _b0pe_command("dwi.mif", None, "b0pe.mif")
        == "dwiextract -bzero dwi.mif - | mrconvert -coord 3 0 - b0pe.mif"
    )


def test_b0pe_command_selected_volumes():
    assert _b0pe_command("dwi.mif", "3,4,5", "b0pe.nii") == (
        "mrconvert -coord 3 3,4,5 dwi.mif - | dwiextract -bzero - - | "
        "mrconvert -coord 3 0 - b0pe.nii"
    )


def test_b0pe_volumes_all_series_is_none():
    assert _b0pe_volumes(["0,1", "2,3"], [0, 1]) is None


def test_b0pe_volumes_joins_selected_series():
    assert _b0pe_volumes(["0,1", "2,3", "4,5"], [0, 2]) == "0,1,4,5"
