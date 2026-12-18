"""Single-run topup + eddy for -rpe_all (a full reverse phase-encoding DWI series)."""

import glob
import os
from pathlib import Path

import numpy as np

from designer2.eddy.context import EddyContext
from designer2.eddy.fsl import run_fsl_eddy, run_topup_and_prepare_for_eddy, write_rpe_all_pe_scheme
from designer2.pipeline.inputs import splitext_
from designer2.pipeline.steps import run_degibbs_flexible
from designer2.utils import force_remove, get_bids_total_readout_time


def _eddy_rpe_all(
    ctx: EddyContext,
) -> None:
    """
    Run topup + eddy with a full reverse-PE DWI series (-rpe_all), then recombine each volume pair.
    """
    from mrtrix3 import MRtrixError, app, image, run

    rpe_dir = app.ARGS.rpe_all

    # run an initial topup to create a brain mask
    run.command("mrconvert -export_grad_mrtrix grad.txt dwi.mif tmp.mif", show=False)

    # if user wants to denoise their data
    if app.ARGS.denoise:
        run.command("dwiextract -bzero dwidn.mif - | mrconvert -coord 3 0 - b0pe.mif")
    else:
        run.command("dwiextract -bzero dwi.mif - | mrconvert -coord 3 0 - b0pe.mif")

    bidslist = ctx.dwi_metadata["bidslist"]
    rpe_fpath = splitext_(app.ARGS.rpe_all)[0]
    rpe_bids_path = rpe_fpath + ".json"

    if os.path.exists(bidslist[0]) and os.path.exists(rpe_bids_path):
        run.command(
            'mrconvert -grad grad.txt -strides "%s" -json_import "%s" "%s" dwirpe.mif'
            % (ctx.stride, rpe_bids_path, app.ARGS.rpe_all)
        )
        run.command("dwiextract -bzero dwirpe.mif b0rpe.mif")
        run.command("mrconvert -coord 3 0 b0rpe.mif b0rpe_0.mif")
        run.command("mrinfo b0pe.mif -export_pe_eddy topup_config_1.txt topup_indicies_1.txt")
        run.command("mrinfo b0rpe_0.mif -export_pe_eddy topup_config_2.txt topup_indicies_2.txt")
        filenames = ["topup_config_1.txt", "topup_config_2.txt"]
        with open("topup_acqp.txt", "w") as outfile:
            for fname in filenames:
                with open(fname) as infile:
                    outfile.write(infile.read())
        # run.command('mrconvert b0rpe.mif b0rpe.nii')
    else:
        acqp = np.zeros((2, 3))
        if "i" in ctx.pe_dir:
            acqp[:, 0] = 1
        if "j" in ctx.pe_dir:
            acqp[:, 1] = 1
        if "k" in ctx.pe_dir:
            acqp[:, 2] = 1
        if "-" in ctx.pe_dir:
            acqp[0, :] = -acqp[0, :]
        else:
            acqp[1, :] = -acqp[1, :]

        acqp[acqp == -0] = 0
        acqp = np.hstack((acqp, np.array([0.1, 0.1])[..., None]))
        np.savetxt("topup_acqp.txt", acqp, fmt="%1.2f")

        run.command(
            'mrconvert -strides "%s" -grad grad.txt "%s" dwirpe.mif'
            % (ctx.stride, app.ARGS.rpe_all)
        )
        run.command("dwiextract -bzero dwirpe.mif b0rpe.mif")
        # run.command('dwiextract -bzero dwirpe.mif - | mrconvert -strides "%s" -coord 3 0 - b0rpe.nii' %
        #             (stride))

    rpe_size = [int(s) for s in image.Header("b0rpe.mif").size()]
    n = 1
    if len(rpe_size) == 4:
        n = rpe_size[-1]  # number of rpe b0s
        # we may dg or dn rpe b0 if there are multiple rpe b0
        if n > 1:
            # if degibbs
            if app.ARGS.degibbs:
                # degibbs individual rpe b0
                run_degibbs_flexible(
                    "b0rpe.mif",
                    ctx.dwi_metadata["pf"],
                    ctx.pe_dir,
                    ctx.dwi_metadata["stride"],
                    output_prefix=f"{ctx.eddy_proc_dir}/b0rpe",
                )
                rpe_dir = f"{ctx.eddy_proc_dir}/b0rpe_rpg.nii"

            # if denoise
            if app.ARGS.denoise:
                # extract each rpe b0 into individual volumes
                rpeb0s_dir = Path("eddy_processing/rpe_b0s")
                rpeb0s_dir.mkdir(parents=True, exist_ok=True)
                rpelist = ""
                for i in range(n):
                    run.command(
                        ' mrconvert "%s" -coord 3 %s "%s"/rpeb0_%s.nii '
                        % (rpe_dir, str(i), rpeb0s_dir, str(i))
                    )
                    if i != 0:
                        rpelist = rpelist + f" {rpeb0s_dir}/rpeb0_{str(i)}.nii"
                    else:
                        rpelist = f"{rpeb0s_dir}/rpeb0_{str(i)}.nii"
                # rigid register to unbiased population template
                run.command(
                    'population_template "%s" -type rigid -transformed_dir "%s"/transformed "%s"/template.nii '
                    % (rpeb0s_dir, rpeb0s_dir, rpeb0s_dir)
                )
                # merge to 4D rpe and average to denoise
                rpelist_new = glob.glob(os.path.join(rpeb0s_dir, "transformed/rpeb0*"))
                rpelist_transformed = " ".join(rpelist_new)
                run.command(
                    'mrcat -axis 3 %s - | mrmath - mean - -axis 3 | mrconvert - -strides "%s" "%s"/b0rpe_denoise.nii '
                    % (rpelist_transformed, ctx.stride, ctx.eddy_proc_dir)
                )
                rpe_dir = f"{ctx.eddy_proc_dir}/b0rpe_denoise.nii"
                # population_template pads its output grid with a fixed margin
                # (10 voxels/side) meant for inter-subject registration deviation;
                # since these are repeat b0 volumes of the same subject/session,
                # that margin has no source data and is left as NaN, which topup
                # cannot tolerate downstream. Reslice back onto the original
                # native grid to discard it.
                run.command(
                    'mrtransform "%s" -template "%s/rpeb0_0.nii" "%s/b0rpe_denoise_crop.nii"'
                    % (rpe_dir, rpeb0s_dir, ctx.eddy_proc_dir)
                )
                rpe_dir = f"{ctx.eddy_proc_dir}/b0rpe_denoise_crop.nii"
                # the rigid registration's own small rotation/translation can still
                # leave a thin NaN sliver at the FOV edges even after cropping back
                # to the native grid; zero it out since topup tolerates no NaN at all
                run.command(
                    'mrcalc "%s" -finite "%s" 0 -if "%s/b0rpe_denoise_clean.nii"'
                    % (rpe_dir, rpe_dir, ctx.eddy_proc_dir)
                )
                rpe_dir = f"{ctx.eddy_proc_dir}/b0rpe_denoise_clean.nii"
                run.command('mrconvert "%s" -strides "%s" b0rpe.nii' % (rpe_dir, ctx.stride))

            # take the first rpe b0
            rpe_size = [int(s) for s in image.Header(rpe_dir).size()]
            if len(rpe_size) == 4:
                run.command(
                    'mrconvert "%s" -coord 3 0 -strides "%s" b0rpe.nii' % (rpe_dir, ctx.stride)
                )

        else:
            run.command('mrconvert -strides "%s" "%s" b0rpe.nii' % (ctx.stride, "b0rpe.mif"))
            rpe_dir = "b0rpe.nii"

    else:
        run.command('mrconvert -strides "%s" "%s" b0rpe.nii' % (ctx.stride, "b0rpe.mif"))

    run.command("mrconvert b0pe.mif b0pe.nii")

    if app.ARGS.degibbs and (n == 1):
        # assuming the input data can be the same for forward and reversed phase encoding? ***
        # the degibbsed image will be called b0_pair_topup_rpg.nii
        run.command("flirt -in b0rpe.nii -ref b0pe.nii -dof 6 -out b0rpe2pe.nii.gz")
        run.command("mrcat -axis 3 b0pe.mif b0rpe2pe.nii.gz b0_pair_topup.nii")
        run_degibbs_flexible(
            "b0_pair_topup.nii",
            ctx.dwi_metadata["pf"],
            ctx.pe_dir,
            ctx.dwi_metadata["stride"],
            output_prefix=f"{ctx.eddy_proc_dir}/b0_pair_topup",
        )
    elif app.ARGS.degibbs and (n > 1):
        # degibbs pe only
        run.command("mrcat -axis 3 b0pe.nii b0pe.nii b0_pair_topup_temp.nii")
        run_degibbs_flexible(
            "b0_pair_topup_temp.nii",
            ctx.dwi_metadata["pf"],
            ctx.pe_dir,
            ctx.dwi_metadata["stride"],
            output_prefix="b0_pair_topup_temp",
        )
        run.command("mrconvert b0_pair_topup_temp_rpg.nii -coord 3 0 b0pe_rpg.nii")
        run.command("flirt -in b0rpe.nii -ref b0pe_rpg.nii -dof 6 -out b0rpe2pe.nii.gz")
        run.command(
            'mrcat -axis 3 b0pe_rpg.nii b0rpe2pe.nii.gz "%s"'
            % (f"{ctx.eddy_proc_dir}/b0_pair_topup_rpg.nii")
        )
        run.function(os.remove, "b0_pair_topup_temp.nii", show=False)
        run.function(os.remove, "b0_pair_topup_temp_rpg.nii", show=False)
    else:
        run.command("flirt -in b0rpe.nii -ref b0pe.nii -dof 6 -out b0rpe2pe.nii.gz")
        run.command("mrcat -axis 3 b0pe.mif b0rpe2pe.nii.gz b0_pair_topup.nii")

    run.command("mrcat -axis 3 working.mif dwirpe.mif dwipe_rpe.mif")

    if app.ARGS.degibbs:
        topupinputfile = "b0_pair_topup_rpg.nii"
    else:
        topupinputfile = "b0_pair_topup.nii"
        # Move intermediate files into scratch directory
        run.command("mv b0_pair_topup.nii eddy_processing/")
    run.command("mv topup_acqp.txt eddy_processing/")
    # Create manual PE scheme for concatenated data only when BIDS doesn't exist
    # (when BIDS exists, PE info is already in working.mif and dwirpe.mif headers)
    if not (os.path.exists(bidslist[0]) and os.path.exists(rpe_bids_path)):
        n_vols_fwd = int(image.Header("working.mif").size()[3])
        n_vols_rev = int(image.Header("dwirpe.mif").size()[3])
        pe_scheme_path = f"{ctx.eddy_proc_dir}/dwi_manual_pe_scheme.txt"
        write_rpe_all_pe_scheme(pe_scheme_path, ctx.pe_dir, n_vols_fwd, n_vols_rev)

        # Import PE scheme into concatenated image
        run.command(
            f"mrconvert dwipe_rpe.mif -import_pe_table {pe_scheme_path} dwipe_rpe_with_pe.mif"
        )
        run.command("mv dwipe_rpe_with_pe.mif dwipe_rpe.mif")

    # Run topup and prepare mask for eddy
    readout_time_arg = None
    if os.path.exists(bidslist[0]) and os.path.exists(rpe_bids_path):
        n_vols_rev = int(image.Header("dwirpe.mif").size()[3])
        readout_time_arg = (
            list(np.asarray(ctx.dwi_metadata.get("readout_time")).tolist())
            + [get_bids_total_readout_time(rpe_bids_path)] * n_vols_rev
        )
    brain_mask, topup_prefix = run_topup_and_prepare_for_eddy(
        f"{ctx.eddy_proc_dir}/{topupinputfile}",
        ctx.pe_dir,
        "topup_results",
        ctx.fsl_suffix,
        ctx.eddy_proc_dir,
        app.ARGS.skullstrip_backend,
        acqp_file=f"{ctx.eddy_proc_dir}/topup_acqp.txt",
        include_field_map=True,
    )

    # Call eddy (PE info now in dwipe_rpe.mif header)
    run_fsl_eddy(
        "dwipe_rpe.mif",
        "dwiec.mif",
        brain_mask,
        ctx.eddy_proc_dir,
        eddy_exe=ctx.eddy_exe,
        eddy_opts=ctx.eddyopts,
        grad_file=ctx.fakeb_grad_file,
        topup_prefix=topup_prefix,
        readout_time=readout_time_arg,
    )

    # Volume recombination with distortion-based weighting
    # Eddy outputs 2N volumes (N forward + N reverse PE), which we combine
    # into N volumes using Jacobian weights for optimal SNR (Skare & Bammer 2010)
    n_vols = int(image.Header("working.mif").size()[3])

    # Load phase encoding parameters and get field map from topup
    eddy_config = np.loadtxt(f"{ctx.eddy_proc_dir}/eddy_config.txt")
    if eddy_config.ndim == 1 or eddy_config.shape[0] != 2:
        raise MRtrixError(
            f"Expected 2 PE directions for -rpe_all, got {eddy_config.shape[0] if eddy_config.ndim > 1 else 1}"
        )

    field_map = f"{topup_prefix}_field_map.nii.gz"

    # Compute Jacobian-based weights for forward and reverse PE acquisitions
    compute_jacobian_weight_for_rpe_all(field_map, eddy_config[0], "fwd", ctx.eddy_proc_dir)
    compute_jacobian_weight_for_rpe_all(field_map, eddy_config[1], "rev", ctx.eddy_proc_dir)

    # Combine each volume pair using formula: (I_fwd*w_fwd + I_rev*w_rev) / (w_fwd + w_rev)
    app.console(f"Combining {n_vols} volume pairs with distortion-based weighting")
    weight_fwd = f"{ctx.eddy_proc_dir}/weight_fwd.mif"
    weight_rev = f"{ctx.eddy_proc_dir}/weight_rev.mif"
    combined_files = []
    for i in range(n_vols):
        run.command(f"mrconvert dwiec.mif vol_fwd.mif -coord 3 {i}", show=False)
        run.command(f"mrconvert dwiec.mif vol_rev.mif -coord 3 {i + n_vols}", show=False)
        combined_file = f"combined{i}.mif"
        run.command(
            f"mrcalc vol_fwd.mif {weight_fwd} -mult "
            f"vol_rev.mif {weight_rev} -mult -add "
            f"{weight_fwd} {weight_rev} -add -divide 0.0 -max {combined_file}",
            show=False,
        )
        combined_files.append(combined_file)
        run.function(os.remove, "vol_fwd.mif", show=False)
        run.function(os.remove, "vol_rev.mif", show=False)

    # Concatenate combined volumes and cleanup
    combined_list = " ".join(combined_files)
    run.command(f"mrcat {combined_list} dwiec_combined.mif -axis 3")
    for f in combined_files:
        run.function(os.remove, f, show=False)
    run.function(os.remove, weight_fwd)
    run.function(os.remove, weight_rev)
    run.command("mv dwiec_combined.mif dwiec.mif")
    run.function(os.remove, "tmp.mif")


def compute_jacobian_weight_for_rpe_all(
    field_map_path: str | Path,
    pe_config_row: np.ndarray,
    output_suffix: str,
    scratch_dir: str | Path = ".",
):
    """
    Compute Jacobian-based weight for -rpe_all volume recombination.

    Creates weight image based on distortion field Jacobian.
    Weight = J² where J = 1 + ∂(field)/∂(PE_direction)
    Higher weight indicates less distortion → higher contribution in recombination.

    Args:
        field_map_path: Path to topup field map image
        pe_config_row: Single row from eddy_config.txt [pe_x, pe_y, pe_z, readout_time]
        output_suffix: Suffix for output weight file (e.g., 'fwd', 'rev')
        scratch_dir: Directory for output file (default: current directory)
    """
    from mrtrix3 import app, run

    pe_axis = int(np.where(pe_config_row[:3] != 0)[0][0])  # 0=x,1=y,2=z
    pe_sign = float(pe_config_row[pe_axis])  # +1 or -1
    readout = float(pe_config_row[3])

    scratch_dir = Path(scratch_dir)
    jac = scratch_dir / f"jac_{output_suffix}.mif"
    wgt = scratch_dir / f"weight_{output_suffix}.mif"

    sign_mult = " -1.0 -mult" if pe_sign < 0 else ""

    app.console(f"Computing Jacobian-based weight for {output_suffix} PE direction")

    # J = max(0, 1 + d( field*readout*sign ) / dPE)
    run.command(
        f"mrcalc {field_map_path} {readout} -mult{sign_mult} - | "
        f"mrfilter - gradient - | "
        f"mrconvert - -coord 3 {pe_axis} -axes 0,1,2 - | "
        f"mrcalc 1.0 - -add 0.0 -max {jac}",
    )

    # weight = J^2
    run.command(f"mrcalc {jac} {jac} -mult {wgt}")
    force_remove(jac)
