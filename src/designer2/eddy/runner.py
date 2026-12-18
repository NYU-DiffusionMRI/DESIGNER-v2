"""run_eddy() and its setup: the RPE mode, eddy options, the -eddy_fakeb gradient table,
the -rpe_none path and eddy_quad."""

import shutil
import time
import warnings
from collections.abc import Sequence
from enum import StrEnum
from pathlib import Path

import numpy as np
from colorama import Fore

from designer2.eddy.context import EddyContext, finalize_gnc_single_interpolation
from designer2.eddy.frozen import (
    _frozen_eddy_groups,
    _frozen_eddy_rpe_header,
    _frozen_variable_te_rpe_b0s,
)
from designer2.eddy.fsl import resolve_eddy_executable, run_fsl_eddy
from designer2.eddy.rpe_all import _eddy_rpe_all
from designer2.eddy.rpe_pair import _eddy_rpe_pair
from designer2.utils import force_remove, run_skullstrip


class RpeMode(StrEnum):
    """How the reverse phase-encoding data for eddy is given: one per -rpe_* option."""

    NONE = "none"  # -rpe_none: no reverse PE data
    PAIR = "pair"  # -rpe_pair: reverse PE b0 image(s)
    ALL = "all"  # -rpe_all: a full reverse PE DWI series
    HEADER = "header"  # -rpe_header: PE scheme read from the image header


def resolve_rpe_mode(
    rpe_pair: str | None, rpe_none: bool, rpe_all: str | None, rpe_header: bool
) -> RpeMode:
    """
    Return the RPE mode from the -rpe_* options.

    Exactly one option must be set (designer also checks this when parsing its arguments).

    Args:
        rpe_pair: -rpe_pair image path (the GNC-corrected one, if GNC ran)
        rpe_none: -rpe_none flag
        rpe_all: -rpe_all image path
        rpe_header: -rpe_header flag

    Returns:
        The mode

    Raises:
        ValueError: if no option or more than one option is set
    """
    given = {
        RpeMode.PAIR: bool(rpe_pair),
        RpeMode.NONE: rpe_none,
        RpeMode.ALL: bool(rpe_all),
        RpeMode.HEADER: rpe_header,
    }
    modes = [mode for mode, is_set in given.items() if is_set]
    if not modes:
        raise ValueError(
            "-eddy needs one of -rpe_none, -rpe_pair, -rpe_all or -rpe_header "
            "to describe the phase-encoding design"
        )
    if len(modes) > 1:
        raise ValueError(
            "only one -rpe_* option may be given, got: " + ", ".join(f"-rpe_{m}" for m in modes)
        )
    return modes[0]


def _eddy_options(set_seed: bool) -> str:
    """
    Return the option string passed to every eddy run.

    Args:
        set_seed: Whether -set_seed is set (adds --initrand for reproducible runs)

    Returns:
        Space-separated eddy options
    """
    opts = ["--cnr_maps", "--repol", "--data_is_shelled"]
    if set_seed:
        opts.append("--initrand")
    return " ".join(opts)


def _has_variable(values: Sequence[float]) -> bool:
    """
    Return whether the per-series values (e.g. TE or b-shape) are not all equal.

    Args:
        values: One value per input series

    Returns:
        True if any value differs from the first
    """
    return values.count(values[0]) != len(values)


def _fakeb_grad(
    bval_paths: Sequence[str], bvec_paths: Sequence[str], fakeb: Sequence[float]
) -> np.ndarray:
    """
    Build eddy's -eddy_fakeb gradient table: every series' b-values scaled by its factor.

    Args:
        bval_paths: FSL .bval file per series
        bvec_paths: FSL .bvec file per series (3 x N each)
        fakeb: Scaling factor per series

    Returns:
        (N_total, 4) array: bvec x, y, z and the scaled b-value, series concatenated
    """
    fake_bvals = np.array([])
    for i, bval_path in enumerate(bval_paths):
        bvals = np.reshape(np.loadtxt(bval_path), (-1))
        scaled_bvals = bvals * fakeb[i]
        fake_bvals = np.concatenate((fake_bvals, scaled_bvals))

    all_concatenated_bvecs = np.empty((0, 3))
    for bvec_path in bvec_paths:
        bvecs = np.transpose(np.loadtxt(bvec_path))
        all_concatenated_bvecs = np.vstack((all_concatenated_bvecs, bvecs))

    return np.hstack((all_concatenated_bvecs, fake_bvals[:, np.newaxis]))


def _eddy_rpe_none(
    ctx: EddyContext,
) -> None:
    """
    Run eddy without reverse phase-encoding data (-rpe_none): motion and eddy-current correction only.
    """
    from mrtrix3 import app, run

    # Create brain mask from mean b0 for eddy
    run.command(
        f'dwiextract -bzero working.mif - | mrmath - mean "{ctx.eddy_proc_dir}/b0_mean.nii" -axis 3'
    )
    b0_brain_mask = run_skullstrip(
        f"{ctx.eddy_proc_dir}/b0_mean.nii",
        f"{ctx.eddy_proc_dir}/b0_brain",
        app.ARGS.skullstrip_backend,
    )

    # Call eddy
    run_fsl_eddy(
        "working.mif",
        "dwiec.mif",
        b0_brain_mask,
        ctx.eddy_proc_dir,
        eddy_exe=ctx.eddy_exe,
        eddy_opts=ctx.eddyopts,
        pe_dir=ctx.eddy_pe_dir,
        grad_file=ctx.fakeb_grad_file,
        readout_time=ctx.dwi_metadata.get("readout_time"),
        dfields=ctx.gnc_enabled,
    )

    if ctx.gnc_enabled:
        finalize_gnc_single_interpolation(ctx.eddy_proc_dir, ctx.dwi_metadata)


def run_eddy(
    dwi_metadata: dict, rpe_mode: RpeMode, rpe_pair: str | None = None, gnc_enabled: bool = False
) -> None:
    """
    Run topup (if there is reverse-PE data) and eddy on working.mif, writing the result
    back to working.mif.

    Args:
        dwi_metadata: DESIGNER's input metadata dict
        rpe_mode: the phase-encoding design, from resolve_rpe_mode()
        rpe_pair: the -rpe_pair image (the GNC-corrected copy if GNC ran), or None
        gnc_enabled: whether GNC ran, so eddy must write displacement fields
    """
    from mrtrix3 import MRtrixError, app, fsl, run

    # GNC (gradient nonlinearity correction) needs eddy's per-volume displacement
    # fields to compose a single-interpolation GNC+eddy warp afterwards; see
    # run_gnc_precorrection()/finalize_single_interpolation() in designer2/gnc/pipeline.py.
    # gnc_enabled and its scope (rpe_pair/rpe_none only) are resolved in
    # designer.py's execute().

    terminal_width = shutil.get_terminal_size().columns
    separator = "=" * terminal_width

    print("\n" + separator)
    print("... Eddy current, EPI, motion correction...")
    start_time = time.time()

    run.command(
        "mrconvert -force -export_grad_fsl working.bvec working.bval working.mif working.nii",
        show=False,
    )
    run.command(
        "mrconvert -force -fslgrad working.bvec working.bval -json_import working.json working.nii working.mif",
        show=False,
    )
    force_remove("working.nii")

    eddyopts = _eddy_options(app.ARGS.set_seed)
    eddy_exe = resolve_eddy_executable(app.ARGS.eddy_device)
    print(f"... Using eddy executable: {eddy_exe} (-eddy_device {app.ARGS.eddy_device})")

    fsl_suffix = fsl.suffix()

    stride = dwi_metadata["stride"]
    orient = dwi_metadata["orientation"]
    if orient != "axial":
        warnings.warn(
            Fore.RED
            + "[WARNING] Image orientation is not axial, so eddy will not work on this data!!"
        )

    pe_dir = dwi_metadata["pe_dir"]

    echo_times_per_series = dwi_metadata["TE"]
    bshape_per_series = dwi_metadata["bshape"]
    flag_variable_TE = _has_variable(echo_times_per_series)
    flag_variable_bshape = _has_variable(bshape_per_series)

    variable_te_or_bshape = flag_variable_TE or flag_variable_bshape
    if variable_te_or_bshape and app.ARGS.eddy_groups is None and app.ARGS.eddy_fakeb is None:
        raise MRtrixError(
            "for variable TE data, the user must supply the \
                            -eddy_groups or -eddy_fakeb command line argument"
        )

    # scale b-value by the fake_b scaling factors
    fakeb_grad_file = None
    if app.ARGS.eddy_fakeb is not None:
        eddy_fakeb = [float(i) for i in app.ARGS.eddy_fakeb.rsplit(",")]
        if len(dwi_metadata["bvals"]) != len(eddy_fakeb):
            raise ValueError(
                "The number of bval directories does not match the length of the eddy_fakeb array."
            )

        fakeb_grad = _fakeb_grad(dwi_metadata["bvals"], dwi_metadata["bvecs"], eddy_fakeb)
        fakeb_grad_file = "fakeb_grad.txt"
        np.savetxt(fakeb_grad_file, fakeb_grad, fmt="%0.8f")
        print(f"Scaled b-values and concatenated b-vectors have been saved to {fakeb_grad_file}")

    # get TE of the PA
    bidslist = rpe_bids_path = None  # read only by the frozen -eddy_groups path
    if variable_te_or_bshape and rpe_mode is RpeMode.PAIR:
        bidslist, rpe_bids_path = _frozen_variable_te_rpe_b0s(
            rpe_pair, echo_times_per_series, stride, dwi_metadata
        )

    if app.ARGS.eddy_groups:
        _frozen_eddy_groups(
            dwi_metadata=dwi_metadata,
            pe_dir=pe_dir,
            stride=stride,
            fsl_suffix=fsl_suffix,
            rpe_pair=rpe_pair,
            bidslist=bidslist,
            rpe_bids_path=rpe_bids_path,
            eddy_exe=eddy_exe,
            eddyopts=eddyopts,
        )

    # if not variable TE (not using eddy_groups - only run eddy once)
    else:
        # Set up eddy processing directory (used by all rpe_* cases)
        eddy_proc_dir = Path("eddy_processing")
        eddy_proc_dir.mkdir(parents=True, exist_ok=True)
        ctx = EddyContext(
            dwi_metadata=dwi_metadata,
            eddy_proc_dir=eddy_proc_dir,
            pe_dir=pe_dir,
            eddy_pe_dir=pe_dir if app.ARGS.pe_dir is not None else None,
            stride=stride,
            fsl_suffix=fsl_suffix,
            eddy_exe=eddy_exe,
            eddyopts=eddyopts,
            fakeb_grad_file=fakeb_grad_file,
            gnc_enabled=gnc_enabled,
        )

        if rpe_mode is RpeMode.PAIR:
            assert rpe_pair is not None
            _eddy_rpe_pair(ctx, rpe_pair=rpe_pair)

        elif rpe_mode is RpeMode.NONE:
            _eddy_rpe_none(ctx)

        elif rpe_mode is RpeMode.ALL:
            _eddy_rpe_all(ctx)

        elif rpe_mode is RpeMode.HEADER:
            _frozen_eddy_rpe_header(
                dwi_metadata=dwi_metadata,
                eddy_proc_dir=eddy_proc_dir,
                pe_dir=pe_dir,
                fsl_suffix=fsl_suffix,
                eddy_exe=eddy_exe,
                eddyopts=eddyopts,
                fakeb_grad_file=fakeb_grad_file,
            )

    run.command(
        "mrconvert -force -fslgrad working.bvec working.bval dwiec.mif working.mif", show=False
    )
    run.command("mrconvert -export_grad_fsl dwiec.bvec dwiec.bval dwiec.mif dwiec.nii", show=False)
    # dwiec.nii/.bvec/.bval are read by tests/e2e_runners.py's get_dwi_path()
    # ("eddy" -> "dwiec") for per-stage validation; keep them.
    # End timer
    end_time = time.time()
    elapsed_time = end_time - start_time

    # Convert elapsed time to hours and minutes
    hours, rem = divmod(elapsed_time, 3600)
    minutes, seconds = divmod(rem, 60)

    print(
        f"Eddy current, EPI, motion correction completed in {int(hours):02} hours, {int(minutes):02} minutes, {int(seconds):02} seconds."
    )
    print(separator + "\n")


def run_eddy_quad():
    from mrtrix3 import app, run

    if app.ARGS.eddy_quad_off:
        print("...Skipping eddy_quad...")
    else:
        print("...Run eddy_quad...")
        if app.ARGS.eddy_quad_output:
            run.command(
                'eddy_quad "%s" -idx "%s" -par "%s" -m "%s" -b "%s" -g "%s" -o "%s"'
                % (
                    "eddy_processing/dwi_post_eddy",
                    "eddy_processing/eddy_indices.txt",
                    "eddy_processing/eddy_config.txt",
                    "eddy_processing/eddy_mask.nii",
                    "eddy_processing/bvals",
                    "eddy_processing/bvecs",
                    app.ARGS.eddy_quad_output,
                )
            )
        else:
            run.command(
                'eddy_quad "%s" -idx "%s" -par "%s" -m "%s" -b "%s" -g "%s"'
                % (
                    "eddy_processing/dwi_post_eddy",
                    "eddy_processing/eddy_indices.txt",
                    "eddy_processing/eddy_config.txt",
                    "eddy_processing/eddy_mask.nii",
                    "eddy_processing/bvals",
                    "eddy_processing/bvecs",
                )
            )
