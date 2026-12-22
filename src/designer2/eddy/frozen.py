"""FROZEN eddy path: do not refactor or fix; kept unchanged until removed.

- -rpe_header: to be removed, see #186"""

from pathlib import Path

from designer2.eddy.fsl import run_fsl_eddy, run_topup_and_prepare_for_eddy
from designer2.utils import run_skullstrip


def frozen_eddy_rpe_header(
    dwi_metadata: dict,
    eddy_proc_dir: Path,
    pe_dir: str,
    fsl_suffix: str,
    eddy_exe: str,
    eddyopts: str,
    fakeb_grad_file: str | None,
) -> None:
    """
    FROZEN (-rpe_header is broken on main and slated for removal, see #186): do not refactor or fix; moved out of run_eddy unchanged.

    Run topup + eddy using the PE scheme from the image header (-rpe_header).
    """
    from mrtrix3 import app, run

    # Extract PE information from header and identify opposing PE volumes
    run.command(f'mrinfo -export_pe_table working.mif "{eddy_proc_dir}/pe_scheme.txt"')

    # Extract b0 volumes for topup (first volume of each unique PE direction)
    # This assumes the image has opposing PE directions in the header
    run.command(
        f'dwiextract -bzero working.mif - | mrconvert -coord 3 0,1 - "{eddy_proc_dir}/b0_pair_topup.nii"'
    )

    # Create brain mask from mean b0
    run.command(
        f'mrmath "{eddy_proc_dir}/b0_pair_topup.nii" mean "{eddy_proc_dir}/b0_mean.nii" -axis 3'
    )
    run_skullstrip(
        f"{eddy_proc_dir}/b0_mean.nii",
        f"{eddy_proc_dir}/b0_brain",
        app.ARGS.skullstrip_backend,
    )

    topupinputfile = "b0_pair_topup.nii"

    # Extract PE info for topup from the b0 volumes
    run.command(
        f'dwiextract -bzero working.mif - | mrinfo -export_pe_eddy "{eddy_proc_dir}/topup_config.txt" "{eddy_proc_dir}/topup_indices.txt" -'
    )

    # Run topup and prepare mask for eddy
    brain_mask, topup_prefix = run_topup_and_prepare_for_eddy(
        f"{eddy_proc_dir}/{topupinputfile}",
        pe_dir,
        "topup_results",
        fsl_suffix,
        eddy_proc_dir,
        app.ARGS.skullstrip_backend,
        acqp_file=f"{eddy_proc_dir}/topup_config.txt",
    )

    # Call eddy
    pe_dir_arg = pe_dir if app.ARGS.pe_dir is not None else None
    fakeb_grad_arg = fakeb_grad_file if app.ARGS.eddy_fakeb is not None else None
    run_fsl_eddy(
        "working.mif",
        "dwiec.mif",
        brain_mask,
        eddy_proc_dir,
        eddy_exe=eddy_exe,
        eddy_opts=eddyopts,
        pe_dir=pe_dir_arg,
        grad_file=fakeb_grad_arg,
        topup_prefix=topup_prefix,
        readout_time=dwi_metadata.get("readout_time"),
    )
