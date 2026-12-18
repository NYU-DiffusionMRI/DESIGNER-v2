"""FROZEN eddy paths: do not refactor or fix; they are kept unchanged until removed.

- -eddy_groups and the variable-TE -rpe_pair b0 prep: deprecation candidates, see #187
- -rpe_header: to be removed, see #186"""

import glob
import json
import os
from pathlib import Path

import numpy as np

from designer2.eddy.fsl import run_fsl_eddy, run_topup_and_prepare_for_eddy
from designer2.pipeline.inputs import splitext_
from designer2.pipeline.steps import group_alignment
from designer2.utils import run_skullstrip


def _frozen_variable_te_rpe_b0s(rpe_pair, echo_times_per_series, stride, dwi_metadata):
    """
    FROZEN (deprecation candidate, see #187): do not refactor or fix; moved out of run_eddy unchanged.

    Variable TE / b-shape data with -rpe_pair: average the DWI b0s whose TE matches the RPE
    image, and skull-strip both. Writes pe_original_meanb0.(nii|mif), rpe_b0.nii,
    pe_original_brain and rpe_b0_brain, which only the grouped (-eddy_groups) path reads.

    Known issues (kept as is):
    - also runs for -eddy_fakeb, where its outputs are never used
    - np.where(...)[0][0] raises IndexError before the "does not match" check can
    - rpe_bvals_path / rpe_bvec_path are unused (noqa F841)

    Returns:
        (bidslist, rpe_bids_path), which the grouped rpe_pair path reads
    """
    from mrtrix3 import MRtrixError, app, image, run

    if app.ARGS.rpe_te:
        te_pa = float(app.ARGS.rpe_te)
    else:
        pa_fpath = splitext_(rpe_pair)[0]
        pa_bids_path = pa_fpath + ".json"
        if not os.path.exists(pa_bids_path):
            raise MRtrixError(
                "for variable TE data the RPE \
                        image must be accompanies by a bids .json or use\
                        must use the -rpe_te argument to specify the PA echo time"
            )

        pa_bids = json.loads(Path(pa_bids_path).read_text())
        te_pa = float(pa_bids["echo_time"])

    if (te_pa > 1) and (min(echo_times_per_series) < 1):
        te_pa /= 1000
    elif (te_pa < 1) and (min(echo_times_per_series) > 1):
        te_pa *= 1000

    id_dwi_match_pa = np.where(te_pa == np.array(echo_times_per_series))[0][0]
    if id_dwi_match_pa.size == 0:
        raise MRtrixError(
            "echo time of reverse phase encoding image does not\
                                  match any of the input echo times, please check."
        )

    bidslist = dwi_metadata["bidslist"]
    rpe_fpath = splitext_(rpe_pair)[0]
    rpe_bids_path = rpe_fpath + ".json"
    rpe_bvals_path = rpe_fpath + ".bval"  # noqa: F841 (frozen)
    rpe_bvec_path = rpe_fpath + ".bvec"  # noqa: F841 (frozen)

    if os.path.exists(bidslist[0]) and os.path.exists(rpe_bids_path):
        # extract b0s of dwi matching te of PA image
        # mrmath removes phase encoding info
        run.command(
            "mrconvert -coord 3 %s working.mif - | dwiextract -bzero - - | mrconvert -json_export %s - - | mrmath - mean %s -axis 3"
            % (
                dwi_metadata["idxlist"][id_dwi_match_pa],
                "pe_original_meanb0.json",
                "pe_original_meanb0.mif",
            ),
            show=False,
        )

        rpe_size = [int(s) for s in image.Header(rpe_pair).size()]
        if len(rpe_size) == 4:
            run.command(
                'mrconvert -coord 3 0 -strides "%s" -json_import "%s" "%s" "%s"'
                % (stride, rpe_bids_path, rpe_pair, "rpe_b0.mif")
            )
        else:
            run.command(
                'mrconvert -strides "%s" -json_import "%s" "%s" "%s"'
                % (stride, rpe_bids_path, rpe_pair, "rpe_b0.mif")
            )

        # need to import pe_original_meanb0 bids with phase encoding info so we can run mrinfo -export_pe_eddy
        run.command("mrconvert pe_original_meanb0.mif pe_original_meanb0.nii")
        run.command("mrconvert rpe_b0.mif rpe_b0.nii")
        run.command(
            "mrconvert -force -json_import pe_original_meanb0.json pe_original_meanb0.nii pe_original_meanb0.mif",
            show=False,
        )
    else:
        # extract b0s of dwi matching te of PA image
        run.command(
            'mrconvert -coord 3 %s working.mif - | dwiextract -bzero - - | mrmath - mean "%s" -axis 3'
            % (dwi_metadata["idxlist"][id_dwi_match_pa], "pe_original_meanb0.nii"),
            show=False,
        )

        rpe_size = [int(s) for s in image.Header(rpe_pair).size()]
        if len(rpe_size) == 4:
            run.command(
                'mrconvert -coord 3 0 -strides "%s" "%s" "%s"' % (stride, rpe_pair, "rpe_b0.nii")
            )
        else:
            run.command('mrconvert -strides "%s" "%s" "%s"' % (stride, rpe_pair, "rpe_b0.nii"))

    # extract brain from mean b0
    run_skullstrip("pe_original_meanb0.nii", "pe_original_brain", app.ARGS.skullstrip_backend)

    run_skullstrip("rpe_b0.nii", "rpe_b0_brain", app.ARGS.skullstrip_backend)

    return bidslist, rpe_bids_path


def _frozen_eddy_rpe_header(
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


def _frozen_eddy_groups(
    dwi_metadata: dict,
    pe_dir: str,
    stride: str,
    fsl_suffix: str,
    rpe_pair: str | None,
    bidslist: list[str] | None,
    rpe_bids_path: str | None,
    eddy_exe: str,
    eddyopts: str,
) -> None:
    """
    FROZEN (-eddy_groups is broken on main and likely to be removed, see #187): one
    topup + eddy run per group of series, moved here unchanged from run_eddy.

    bidslist / rpe_bids_path come from _frozen_variable_te_rpe_b0s, and are None unless
    the data has variable TE or b-shape and -rpe_pair is used.
    """
    from mrtrix3 import app, path, run

    eddy_groups = [int(i) for i in app.ARGS.eddy_groups.rsplit(",")]
    ngroups = max(eddy_groups)
    group_ids = np.arange(1, ngroups + 1, 1)

    for i in iter(group_ids):
        group_idx = np.where(np.array(eddy_groups) == i)[0]
        volume_idx_list = [dwi_metadata["idxlist"][j] for j in group_idx]
        volume_idx = ",".join(volume_idx_list)

        # get the indices for each series in the group
        group_vol_inds = [list(map(int, j.split(","))) for j in volume_idx_list]
        start = 0
        ginds = []
        for j in range(len(group_vol_inds)):
            gindsi = np.arange(start, start + len(group_vol_inds[j]))
            gindsi_str = ",".join([str(k) for k in gindsi])
            ginds.append(gindsi_str)
            start += len(group_vol_inds[j])
        run.command(
            'mrconvert -coord 3 "%s" working.mif "%s"'
            % (volume_idx, "dwi_pre_eddy_" + str(i) + ".mif"),
            show=False,
        )

        eddy_proc_dir = Path(f"eddy_processing_{i}")
        eddy_proc_dir.mkdir(parents=True, exist_ok=True)

        if rpe_pair:
            run.command(
                f'dwiextract -bzero "dwi_pre_eddy_{i}.mif" - | mrmath - mean "{eddy_proc_dir}/b0_pre_eddy.nii" -axis 3'
            )
            run_skullstrip(
                f"{eddy_proc_dir}/b0_pre_eddy.nii",
                f"{eddy_proc_dir}/b0_pre_eddy_brain",
                app.ARGS.skullstrip_backend,
            )

            run.command(
                f'flirt -in "rpe_b0_brain" -ref "{eddy_proc_dir}/b0_pre_eddy_brain" -out "{eddy_proc_dir}/rpe_to_ref" -dof 6'
            )

            run.command(
                f'flirt -in "pe_original_brain{fsl_suffix}" -ref "{eddy_proc_dir}/b0_pre_eddy_brain" -out "{eddy_proc_dir}/pe_to_ref" -dof 6'
            )

            run.command(
                f'mrcat -force -axis 3 "{eddy_proc_dir}/pe_to_ref{fsl_suffix}" "{eddy_proc_dir}/rpe_to_ref{fsl_suffix}" "{eddy_proc_dir}/b0_pair_topup.nii"'
            )
            # Prepare topup acquisition parameters from BIDS if available
            topup_acqp_file = None
            if os.path.exists(bidslist[0]) and os.path.exists(rpe_bids_path):
                run.command(
                    f'mrinfo -force pe_original_meanb0.mif -export_pe_eddy "{eddy_proc_dir}/topup_config_1.txt" "{eddy_proc_dir}/topup_indicies_1.txt"'
                )
                run.command(
                    f'mrinfo -force rpe_b0.mif -export_pe_eddy "{eddy_proc_dir}/topup_config_2.txt" "{eddy_proc_dir}/topup_indicies_2.txt"'
                )
                filenames = [
                    f"{eddy_proc_dir}/topup_config_1.txt",
                    f"{eddy_proc_dir}/topup_config_2.txt",
                ]
                topup_acqp_file = f"{eddy_proc_dir}/topup_acqp.txt"
                with open(topup_acqp_file, "w") as outfile:
                    for fname in filenames:
                        with open(fname) as infile:
                            outfile.write(infile.read())

            topupinputfile = "b0_pair_topup.nii"
            # Run topup and prepare mask for eddy
            brain_mask, topup_prefix = run_topup_and_prepare_for_eddy(
                f'{eddy_proc_dir}/"{topupinputfile}"',
                pe_dir,
                f"topup_results_{i}",
                fsl_suffix,
                eddy_proc_dir,
                app.ARGS.skullstrip_backend,
                acqp_file=topup_acqp_file,
            )

            pe_dir_arg = pe_dir if app.ARGS.pe_dir is not None else None
            run_fsl_eddy(
                f"dwi_pre_eddy_{i}.mif",
                f"dwi_post_eddy_{i}.mif",
                brain_mask,
                eddy_proc_dir,
                eddy_exe=eddy_exe,
                eddy_opts=eddyopts,
                pe_dir=pe_dir_arg,
                topup_prefix=topup_prefix,
            )

        elif app.ARGS.rpe_none:
            # Create brain mask from mean b0 for eddy
            run.command(
                f'dwiextract -bzero "dwi_pre_eddy_{i}.mif" - | mrmath - mean "{eddy_proc_dir}/b0_mean.nii" -axis 3'
            )
            b0_brain_mask = run_skullstrip(
                f"{eddy_proc_dir}/b0_mean.nii",
                f"{eddy_proc_dir}/b0_brain",
                app.ARGS.skullstrip_backend,
            )

            pe_dir_arg = pe_dir if app.ARGS.pe_dir is not None else None
            run_fsl_eddy(
                f"dwi_pre_eddy_{i}.mif",
                f"dwi_post_eddy_{i}.mif",
                b0_brain_mask,
                eddy_proc_dir,
                eddy_exe=eddy_exe,
                eddy_opts=eddyopts,
                pe_dir=pe_dir_arg,
            )

        elif app.ARGS.rpe_all:
            ### this needs to be changed for realistic compatiblity to eddy_groups
            run.command("mrconvert -export_grad_mrtrix grad.txt working.mif tmp.mif", show=False)
            run.command(
                f"mrconvert -strides {stride} -grad grad.txt {app.ARGS.rpe_all} dwirpe.mif",
                show=False,
            )
            run.command("mrcat -axis 3 working.mif dwirpe.mif dwipe_rpe.mif")

            # Extract b0s from both forward and reverse PE data for topup
            run.command(
                f'dwiextract -bzero "dwi_pre_eddy_{i}.mif" - | mrmath - mean "{eddy_proc_dir}/b0_forward.nii" -axis 3'
            )
            run.command(
                f'dwiextract -bzero dwirpe.mif - | mrmath - mean "{eddy_proc_dir}/b0_reverse.nii" -axis 3'
            )

            # Create brain masks for registration
            run_skullstrip(
                f"{eddy_proc_dir}/b0_forward.nii",
                f"{eddy_proc_dir}/b0_forward_brain",
                app.ARGS.skullstrip_backend,
            )
            run_skullstrip(
                f"{eddy_proc_dir}/b0_reverse.nii",
                f"{eddy_proc_dir}/b0_reverse_brain",
                app.ARGS.skullstrip_backend,
            )

            # Register reverse to forward
            run.command(
                f'flirt -in "{eddy_proc_dir}/b0_reverse_brain.nii.gz" -ref "{eddy_proc_dir}/b0_forward_brain.nii.gz" -out "{eddy_proc_dir}/b0_reverse_to_forward" -dof 6'
            )

            # Concatenate for topup
            run.command(
                f'mrcat -axis 3 "{eddy_proc_dir}/b0_forward.nii" "{eddy_proc_dir}/b0_reverse_to_forward{fsl_suffix}" "{eddy_proc_dir}/b0_pair_topup.nii"'
            )

            topupinputfile = "b0_pair_topup.nii"
            # Run topup and prepare mask for eddy
            brain_mask, topup_prefix = run_topup_and_prepare_for_eddy(
                f"{eddy_proc_dir}/{topupinputfile}",
                pe_dir,
                f"topup_results_{i}",
                fsl_suffix,
                eddy_proc_dir,
                app.ARGS.skullstrip_backend,
            )

            pe_dir_arg = pe_dir if app.ARGS.pe_dir is not None else None
            run_fsl_eddy(
                f"dwi_pre_eddy_{i}.mif",
                f"dwi_post_eddy_{i}.mif",
                brain_mask,
                eddy_proc_dir,
                eddy_exe=eddy_exe,
                eddy_opts=eddyopts,
                pe_dir=pe_dir_arg,
                topup_prefix=topup_prefix,
            )

            run.function(os.remove, "tmp.mif")

        elif app.ARGS.rpe_header:
            # Extract PE information from header and identify opposing PE volumes
            run.command(
                f'mrinfo -export_pe_table "dwi_pre_eddy_{i}.mif" "{eddy_proc_dir}/pe_scheme.txt"'
            )

            # Extract b0 volumes for topup (first volume of each unique PE direction)
            # This assumes the image has opposing PE directions in the header
            run.command(
                f'dwiextract -bzero "dwi_pre_eddy_{i}.mif" - | mrconvert -coord 3 0,1 - "{eddy_proc_dir}/b0_pair_topup.nii"'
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

            # Extract PE info for topup from the b0 volumes
            run.command(
                f'dwiextract -bzero "dwi_pre_eddy_{i}.mif" - | mrinfo -export_pe_eddy "{eddy_proc_dir}/topup_config.txt" "{eddy_proc_dir}/topup_indices.txt" -'
            )

            topupinputfile = "b0_pair_topup.nii"
            # Run topup and prepare mask for eddy
            brain_mask, topup_prefix = run_topup_and_prepare_for_eddy(
                f"{eddy_proc_dir}/{topupinputfile}",
                pe_dir,
                f"topup_results_{i}",
                fsl_suffix,
                eddy_proc_dir,
                app.ARGS.skullstrip_backend,
                acqp_file=f"{eddy_proc_dir}/topup_config.txt",
            )

            pe_dir_arg = pe_dir if app.ARGS.pe_dir is not None else None
            run_fsl_eddy(
                f"dwi_pre_eddy_{i}.mif",
                f"dwi_post_eddy_{i}.mif",
                brain_mask,
                eddy_proc_dir,
                eddy_exe=eddy_exe,
                eddy_opts=eddyopts,
                pe_dir=pe_dir_arg,
                topup_prefix=topup_prefix,
            )

        run.command(
            'dwiextract -bzero "%s" - | mrmath - mean "%s" -axis 3'
            % ("dwi_post_eddy_" + str(i) + ".mif", "b0_post_eddy_" + str(i) + ".nii")
        )

        # undo grouping:
        for j in range(len(group_idx)):
            run.command(
                'mrconvert -coord 3 "%s" "%s" "%s"'
                % (
                    ginds[j],
                    "dwi_post_eddy_" + str(i) + ".mif",
                    "dwi_post_eddy_ungrouped_" + str(group_idx[j]) + ".mif",
                ),
                show=False,
            )

    registered_data = glob.glob(os.path.join(path.to_scratch(""), "dwi_post_eddy_ungrouped*.mif"))
    registered_data.sort()

    group_alignment(registered_data)
    run.command("mrconvert -force working.mif dwiec.mif", show=False)
