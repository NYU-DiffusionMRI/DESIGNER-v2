"""Eddy current, EPI distortion and motion correction with FSL topup and eddy.

run_eddy() runs one of the paths below on working.mif, chosen by the -rpe_* option
(see RpeMode), and writes the result back to working.mif:

- rpe_pair: topup on PE / reverse-PE b0s, then eddy
- rpe_all: topup on a full reverse-PE DWI series, then eddy on both series
- rpe_none: eddy only
- rpe_header: frozen, see frozen.py

run_eddy_quad() runs eddy_quad on eddy's output.
"""

from designer2.eddy.rpe_pair import resolve_b0pe_series, resolve_rpe_te, rpe_te_warnings
from designer2.eddy.runner import RpeMode, resolve_rpe_mode, run_eddy, run_eddy_quad

__all__ = [
    "RpeMode",
    "resolve_b0pe_series",
    "resolve_rpe_mode",
    "resolve_rpe_te",
    "rpe_te_warnings",
    "run_eddy",
    "run_eddy_quad",
]
