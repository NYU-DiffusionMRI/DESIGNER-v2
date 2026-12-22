"""Unit tests for the argparse types in designer2.cli."""

import argparse

import pytest

from designer2.cli import echo_time_seconds


@pytest.mark.parametrize(("value", "expected"), [("0.06", 0.06), ("60", 0.06), ("78.5", 0.0785)])
def test_echo_time_seconds(value, expected):
    assert echo_time_seconds(value) == pytest.approx(expected)


@pytest.mark.parametrize("value", ["abc", "0", "-5", "1000", "5000"])
def test_echo_time_seconds_rejects_invalid(value):
    with pytest.raises(argparse.ArgumentTypeError, match="invalid echo time"):
        echo_time_seconds(value)
