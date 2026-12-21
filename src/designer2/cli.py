"""Command-line layer: argparse types that turn option strings into validated values."""

import argparse

from designer2.pipeline.inputs import te_to_seconds


def echo_time_seconds(value: str) -> float:
    """
    argparse type for an echo time given in seconds or milliseconds: return it in seconds.

    Raises:
        argparse.ArgumentTypeError: not a number, or not a plausible echo time (0-1000 ms)
    """
    try:
        te = float(value)
    except ValueError as err:
        raise argparse.ArgumentTypeError(f"invalid echo time: {value!r}") from err
    te_s = te_to_seconds(te)
    if not 0 < te_s < 1:
        raise argparse.ArgumentTypeError(
            f"invalid echo time: {value!r} (give it in s, e.g. 0.06, or ms, e.g. 60)"
        )
    return te_s
