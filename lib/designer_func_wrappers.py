"""
Functions to run designer preprocessing steps

Includes:
run_denoising:

run_degibbs:

run_eddy:

run_b1correct:

create_brainmask:

run_rice_bias_correct:

run_normalization:
"""

import time
import shutil
from pathlib import Path
from lib.utils import (
    run_fsl_eddy,
    resolve_eddy_executable,
    run_topup_and_prepare_for_eddy,
    write_rpe_all_pe_scheme,
    compute_jacobian_weight_for_rpe_all,
    force_remove,
    run_skullstrip,
)


def run_mppca(args_extent, args_phase, args_shrinkage, args_algorithm, dwi_metadata):
    """
    wrapper for complex or magnitude, adatpive or local mppca

    """
    from mrtrix3 import run, app
    from ants import image_read, image_write, from_numpy
    import numpy as np

    if app.ARGS.adaptive_patch:
        import lib.mpdenoise_adaptive as mp
    else:
        import lib.mpcomplex as mp

    if args_extent:
        extent = args_extent
        if type(extent) == str:
            extent = extent.split(",")
            extent = [int(i) for i in extent]
    else:
        extent = [5, 5, 5]

    run.command(
        "mrconvert -export_grad_fsl dwidn.bvec dwidn.bval dwi.mif dwidn.nii", show=False
    )  # for e2e testing
    nii = image_read("dwidn.nii")
    dwi = nii.numpy()

    # note adaptive patch does not include mpcomplex
    n_cores = app.ARGS.n_cores
    terminal_width = shutil.get_terminal_size().columns
    separator = "=" * terminal_width

    print("\n" + separator)
    print("...denoising...")
    start_time = time.time()

    if app.ARGS.adaptive_patch:
        if app.ARGS.adaptive_patch_length:
            adapt_length = int(app.ARGS.adaptive_patch_length)
        else:
            adapt_length = None

        Signal, Sigma, Nparameters = mp.denoise(
            dwi,
            phase=args_phase,
            kernel=extent,
            patchtype="nonlocal",
            patchsize=adapt_length,
            shrinkage=args_shrinkage,
            algorithm=args_algorithm,
            n_cores=n_cores,
        )
    else:
        Signal, Sigma, Nparameters = mp.denoise(
            dwi,
            phase=args_phase,
            kernel=extent,
            shrinkage=args_shrinkage,
            algorithm=args_algorithm,
            n_cores=n_cores,
        )
    Sigma[np.isnan(Sigma)] = 0

    out = from_numpy(Signal, origin=nii.origin, spacing=nii.spacing, direction=nii.direction)
    image_write(out, "dwidn.nii")
    out = from_numpy(
        Sigma, origin=nii.origin[:-1], spacing=nii.spacing[:-1], direction=nii.direction[:-1, :]
    )
    image_write(out, "sigma_fixed_strides.nii")
    out = from_numpy(
        Nparameters,
        origin=nii.origin[:-1],
        spacing=nii.spacing[:-1],
        direction=nii.direction[:-1, :],
    )
    image_write(out, "Npars_fixed_strides.nii")

    run.command(
        "mrconvert -fslgrad dwidn.bvec dwidn.bval -json_import working.json dwidn.nii dwidn.mif",
        show=False,
    )

    # Sigma and Nparameters are 3D maps, so their stride specification
    # must use 3D axis indices rather than the original 4D axis indices.
    stride_3dim = [int(s) for s in dwi_metadata["stride_3dim"].split(",")]

    # Renumber the original axes consecutively while preserving their order
    # and direction (positive/negative stride).
    original_axes = sorted(set(abs(s) for s in stride_3dim))
    axis_map = {old: new for new, old in enumerate(original_axes, start=1)}

    sigma_strides = ",".join(
        str(axis_map[abs(s)] if s > 0 else -axis_map[abs(s)]) for s in stride_3dim
    )

    print(f"Original 3D stride metadata: {dwi_metadata['stride_3dim']}")
    print(f"Stride for 3D denoising maps: {sigma_strides}")

    run.command(
        f"mrconvert -force -strides {sigma_strides} sigma_fixed_strides.nii sigma.nii", show=False
    )
    run.command(
        f"mrconvert -force -strides {sigma_strides} Npars_fixed_strides.nii Npars.nii", show=False
    )

    # stride=dwi_metadata['stride_3dim']
    # run.command('mrconvert -force -strides %s sigma_fixed_strides.nii sigma.nii' % (stride), show=False)
    # run.command('mrconvert -force -strides %s Npars_fixed_strides.nii Npars.nii' % (stride), show=False)

    run.command("mrconvert -strides -1,+2,+3,+4 sigma.nii noisemap.mif", show=False)
    app.cleanup("dwidn.nii")
    app.cleanup("dwidn.nii")
    app.cleanup("dwidn.bvec")
    app.cleanup("dwidn.bval")
    # run.command('dwidenoise -noise fullnoisemap.mif -estimator Exp2 working.mif dwidn.mif')
    run.command("mrconvert -force dwidn.mif working.mif", show=False)

    # End timer
    end_time = time.time()
    elapsed_time = end_time - start_time

    # Convert elapsed time to hours and minutes
    hours, rem = divmod(elapsed_time, 3600)
    minutes, seconds = divmod(rem, 60)

    print(
        f"Denoising completed in {int(hours):02} hours, {int(minutes):02} minutes, {int(seconds):02} seconds."
    )
    print(separator + "\n")


def run_patch2self():
    """
    wrapper for patch2self
    """
    from mrtrix3 import run, app
    from dipy.denoise.patch2self import patch2self
    from ants import image_read, image_write, from_numpy
    import numpy as np

    terminal_width = shutil.get_terminal_size().columns
    separator = "=" * terminal_width

    print("\n" + separator)
    print("...denoising...")
    start_time = time.time()

    run.command(
        "mrconvert -force -export_grad_fsl working.bvec working.bval working.mif working.nii",
        show=False,
    )
    nii = image_read("working.nii")
    dwi = nii.numpy()

    bvals = np.loadtxt("working.bval")
    dwi_dn = patch2self(dwi, bvals)
    out = from_numpy(dwi_dn, origin=nii.origin, spacing=nii.spacing, direction=nii.direction)
    image_write(out, "working_p2s.nii")
    run.command(
        "mrconvert -force -fslgrad working.bvec working.bval working_p2s.nii working.mif",
        show=False,
    )

    # End timer
    end_time = time.time()
    elapsed_time = end_time - start_time

    # Convert elapsed time to hours and minutes
    hours, rem = divmod(elapsed_time, 3600)
    minutes, seconds = divmod(rem, 60)

    print(
        f"Denoising completed in {int(hours):02} hours, {int(minutes):02} minutes, {int(seconds):02} seconds."
    )
    print(separator + "\n")


def run_degibbs(pf, pe_dir, orig_stride):
    """
    wrapper for rpg degibbs
    """

    import lib.rpg as rpg
    from mrtrix3 import run, app, MRtrixError, image
    from ants import image_read, image_write, from_numpy
    import os
    import numpy as np

    # rpg_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'rpg_cpp')

    # convert working.mif to nii
    run.command(
        "mrconvert -force -export_grad_fsl working_rpg.bvec working_rpg.bval working.mif working.nii",
        show=False,
    )
    nii = image_read("working.nii")
    dwi = nii.numpy()

    terminal_width = shutil.get_terminal_size().columns
    separator = "=" * terminal_width

    print("\n" + separator)
    print("...RPG degibbsing...")
    start_time = time.time()

    n_cores = app.ARGS.n_cores

    print("Gibbs correction with parameters:")
    # print('phase-encoding direction = %s' % (pe_dir))
    # print('partial-fourier factor   = %s' % (pf))

    # grab original strides
    # UserCpath = app.ARGS.input.rsplit(',')
    # dwi0 = [os.path.realpath(i) for i in UserCpath][0]
    # strides_orig = image.Header(dwi0).strides()
    # orient_orig = [abs(i) for i in strides_orig]

    strides_orig = [x for x in orig_stride.split(",")]
    orient_orig = [abs(int(i)) for i in strides_orig]

    if "i" in pe_dir:
        pe_dir = 0
    elif "j" in pe_dir:
        pe_dir = 1
    elif "k" in pe_dir:
        pe_dir = 2

    pe_dir_orig = (np.array(orient_orig) - 1)[pe_dir]
    if pe_dir_orig == 2:
        raise ValueError(
            "PE dir=k should not be possible. Phase encoding direction must be along the first or second axis of the image."
        )

    # we need to undo the -1,2,3,4 striding and use the original PE direction here
    # unring expects a transposed image along x,y (y along dim 0)
    transpose_order = np.argsort(orient_orig)
    dwi_t = np.ascontiguousarray(dwi.transpose(transpose_order).transpose(3, 2, 1, 0))

    dwi_dg_t = rpg.unring(
        dwi_t, minW=1, maxW=3, nsh=20, pfv=float(pf), pfdimf=pe_dir_orig, phase_flag=False
    )
    dwi_dg = dwi_dg_t[0].copy().transpose(3, 2, 1, 0).transpose(np.argsort(transpose_order))

    out = from_numpy(dwi_dg, origin=nii.origin, spacing=nii.spacing, direction=nii.direction)
    image_write(out, "working_rpg.nii")

    # convert gibbs corrected nii to .mif
    run.command(
        "mrconvert -force -fslgrad working_rpg.bvec working_rpg.bval working_rpg.nii working.mif",
        show=False,
    )

    # End timer
    end_time = time.time()
    elapsed_time = end_time - start_time

    # Convert elapsed time to hours and minutes
    hours, rem = divmod(elapsed_time, 3600)
    minutes, seconds = divmod(rem, 60)

    print(
        f"RPG gibbs correction completed in {int(hours):02} hours, {int(minutes):02} minutes, {int(seconds):02} seconds."
    )
    print(separator + "\n")


def run_degibbs_flexible(input_file, pf, pe_dir, orig_stride, output_prefix="working"):
    """
    wrapper for rpg degibbs flexible for running other files besides main dMRI image
    """

    import lib.rpg as rpg
    from mrtrix3 import run, app
    from ants import image_read, image_write, from_numpy
    import os, time, shutil
    import numpy as np

    # make optional if file name is the b0_pair_topup.nii -- dont need this
    if ".mif" in input_file:
        # if the file is a mif file then export the gradient information and convert to nifti
        run.command(
            f"mrconvert -force -export_grad_fsl {output_prefix}_rpg.bvec {output_prefix}_rpg.bval {input_file} {output_prefix}.nii",
            show=False,
        )
    else:
        # if the topup image is the b0 pair then don't make the bvec/bvals
        if f"{input_file}" != f"{output_prefix}.nii":
            run.command(f"mrconvert -force {input_file} {output_prefix}.nii", show=False)

    nii = image_read(f"{output_prefix}.nii")
    dwi = nii.numpy()

    terminal_width = shutil.get_terminal_size().columns
    separator = "=" * terminal_width

    print("\n" + separator)
    print(f"...RPG degibbsing {output_prefix}...")
    start_time = time.time()

    n_cores = app.ARGS.n_cores

    strides_orig = [x for x in orig_stride.split(",")]
    orient_orig = [abs(int(i)) for i in strides_orig]

    if "i" in pe_dir:
        pe_dir = 0
    elif "j" in pe_dir:
        pe_dir = 1
    elif "k" in pe_dir:
        pe_dir = 2

    pe_dir_orig = (np.array(orient_orig) - 1)[pe_dir]
    if pe_dir_orig == 2:
        raise ValueError(
            "PE dir=k should not be possible. Phase encoding direction must be along the first or second axis of the image."
        )

    transpose_order = np.argsort(orient_orig)

    # TESTING for 3D image transposing
    if dwi.ndim == 3:
        dwi_t = np.ascontiguousarray(dwi.transpose(transpose_order).transpose(2, 1, 0))
    elif dwi.ndim == 4:
        dwi_t = np.ascontiguousarray(dwi.transpose(transpose_order).transpose(3, 2, 1, 0))

    dwi_dg_t = rpg.unring(
        dwi_t, minW=1, maxW=3, nsh=20, pfv=float(pf), pfdimf=pe_dir_orig, phase_flag=False
    )

    if dwi.ndim == 3:
        dwi_dg = dwi_dg_t[0].copy().transpose(2, 1, 0).transpose(np.argsort(transpose_order))
    elif dwi.ndim == 4:
        dwi_dg = dwi_dg_t[0].copy().transpose(3, 2, 1, 0).transpose(np.argsort(transpose_order))

    out = from_numpy(dwi_dg, origin=nii.origin, spacing=nii.spacing, direction=nii.direction)
    image_write(out, f"{output_prefix}_rpg.nii")

    if ("b0_pair_topup" not in output_prefix) and ("b0rpe" not in output_prefix):
        # if the file is not the paired topup image then convert back to nifti
        run.command(
            f"mrconvert -force -fslgrad {output_prefix}_rpg.bvec {output_prefix}_rpg.bval {output_prefix}_rpg.nii {output_prefix}.mif",
            show=False,
        )

        # also saving out mif file with _rpg prefix name
        run.command(
            f"mrconvert -force -fslgrad {output_prefix}_rpg.bvec {output_prefix}_rpg.bval {output_prefix}_rpg.nii {output_prefix}_rpg.mif",
            show=False,
        )

    # Timer
    elapsed_time = time.time() - start_time
    hours, rem = divmod(elapsed_time, 3600)
    minutes, seconds = divmod(rem, 60)

    print(
        f"RPG gibbs correction on {output_prefix} completed in {int(hours):02}h {int(minutes):02}m {int(seconds):02}s."
    )
    print(separator + "\n")


def group_alignment(group_list):
    from mrtrix3 import app, run, path, image, fsl, MRtrixError
    import numpy as np

    fsl_suffix = fsl.suffix()

    terminal_width = shutil.get_terminal_size().columns
    separator = "=" * terminal_width

    print("\n" + separator)
    print("... Rigidly aligning groups...")
    start_time = time.time()

    # 1) find the longest series and extract the b0
    group_len = []
    for i in range(len(group_list)):
        std = run.command('mrinfo -size "%s"' % (group_list[i]), show=False)
        group_len.append([int(j) for j in std[0].strip().split(" ")][-1])
    longest_series = np.argmax(group_len)

    # idxlist = dwi_metadata['idxlist']
    # series_inds = [i.split(",") for i in idxlist]
    # series_lens = [len(i) for i in series_inds]
    # longest_series = np.argmax(series_lens)

    # For each group: Register b0 ref PE and b0 RPE to the b0 and run topup + eddy
    for i in range(len(group_list)):
        run.command(
            'dwiextract -force -bzero "%s" - | mrmath - mean "%s" -axis 3 -force'
            % (group_list[i], "b0_align_series_" + str(i) + ".nii"),
            show=False,
        )
        run_skullstrip(
            "b0_align_series_" + str(i) + ".nii",
            "b0_align_series_" + str(i) + "_brain",
            app.ARGS.skullstrip_backend,
        )

    # 2) extract b0 images from all other series
    for i in range(len(group_list)):
        if i == longest_series:
            continue
        else:
            # 3) rigidly register all b0 images to the b0 from the longest series
            run.command(
                'flirt -in "%s" -ref "%s" -omat "%s" -dof 6'
                % (
                    "b0_align_series_" + str(i) + "_brain",
                    "b0_align_series_" + str(longest_series) + "_brain",
                    "b0_align_series_to_longest_series_" + str(i) + ".mat",
                ),
                show=False,
            )
            run.command(
                'transformconvert -force "%s" "%s" "%s" flirt_import "%s"'
                % (
                    "b0_align_series_to_longest_series_" + str(i) + ".mat",
                    "b0_align_series_" + str(i) + "_brain" + fsl_suffix,
                    "b0_align_series_" + str(longest_series) + "_brain" + fsl_suffix,
                    "b0_align_series_scan" + str(i) + "to_longest_series_mrtrix.txt",
                ),
                show=False,
            )
            run.command(
                'mrtransform -force -linear "%s" -interp cubic "%s" "%s"'
                % (
                    "b0_align_series_scan" + str(i) + "to_longest_series_mrtrix.txt",
                    group_list[i],
                    "dwi_align_series_" + str(i) + "_to_ref.mif",
                ),
                show=False,
            )

    # concatenate data in correct order
    series_cat_all = []
    for i in range(len(group_list)):
        if i == longest_series:
            series_cat_all.append(group_list[i])
        else:
            series_to_cat = "dwi_align_series_" + str(i) + "_to_ref.mif"
            series_cat_all.append(series_to_cat)
    SList = " ".join(series_cat_all)
    run.command("mrcat -force %s %s" % (SList, "dwi_align_series_aligned.mif"), show=False)
    run.command("mrconvert -force dwi_align_series_aligned.mif working.mif", show=False)

    # End timer
    end_time = time.time()
    elapsed_time = end_time - start_time

    # Convert elapsed time to hours and minutes
    hours, rem = divmod(elapsed_time, 3600)
    minutes, seconds = divmod(rem, 60)

    print(
        f"rigid alignment completed in {int(hours):02} hours, {int(minutes):02} minutes, {int(seconds):02} seconds."
    )
    print(separator + "\n")


def convert_ants_xform(mat, i):
    import scipy.io as sio
    import numpy as np
    from mrtrix3 import app, run, path, image, fsl, MRtrixError

    ants_dict = sio.loadmat(mat)
    lps2ras = np.diag([-1, -1, 1])
    rot = ants_dict["AffineTransform_float_3_3"][0:9].reshape((3, 3))
    trans = ants_dict["AffineTransform_float_3_3"][9:12]
    offset = ants_dict["fixed"]
    r_trans = (np.dot(rot, offset) - offset - trans).T * [1, 1, -1]

    data = np.eye(4)
    data[0:3, 3] = r_trans
    data[:3, :3] = np.dot(np.dot(lps2ras, rot), lps2ras)

    # np.savetxt('ants_textfile_' + str(i) + '_np.txt', data, fmt='%10.10f', delimiter=' ')
    return data


def pre_eddy_ants_moco(dwi_metadata):
    import ants
    from mrtrix3 import app, run, path, image, fsl, MRtrixError
    import numpy as np

    terminal_width = shutil.get_terminal_size().columns
    separator = "=" * terminal_width

    print("\n" + separator)
    print("... ANTS motion correction...")
    start_time = time.time()

    run.command(
        "mrconvert -force -export_grad_fsl working.bvec working.bval working.mif working.nii",
        show=False,
    )
    nii = ants.image_read("working.nii")
    ants_moco_params = ants.motion_correction(nii, moreaccurate=2)
    ants.image_write(ants_moco_params["motion_corrected"], "working_antsmoco.nii")

    # ants_interp = ants.apply_transforms(fixed=nii, moving=nii,
    #                                     transformlist=ants_moco_params['motion_parameters'],
    #                                     interpolator='bSpline', imagetype=3)

    dirs = dwi_metadata["grad"][:, :3]
    dirs_rot = np.zeros_like(dirs)
    # rotate gradients
    # img_cat_all = ''
    for i in range(dwi_metadata["grad"].shape[0]):
        antsaffine = ants_moco_params["motion_parameters"][i][0]
        aff = convert_ants_xform(antsaffine, i)
        diri = np.hstack((dirs[i, :], 0))
        dirs_rot[i, :] = (aff @ diri.T)[:3]

    # run.command('mrconvert working.mif -coord 3 %s -axes 0,1,2 dwi_antsmoco_%s.mif' %
    #             (str(i), str(i)), show=False
    #             )
    #     run.command('mrtransform -linear %s %s %s' %
    #                 ('ants_textfile_' + str(i) + '_np.txt',
    #                 'dwi_antsmoco_' + str(i) + '.mif',
    #                 'dwi_antsmoco_' + str(i) + '_withgrad.mif'),
    #                 show=False)
    #     series_to_cat = path.to_scratch('dwi_antsmoco_' + str(i) + '_withgrad.mif')
    #     img_cat_all = img_cat_all + series_to_cat + ' '
    # run.command('mrcat %s %s' %
    #             (img_cat_all,
    #             path.to_scratch('dwi_pre_eddy_antsmoco.mif')))

    np.savetxt("working_antsmoco.bvec", dirs_rot.T, delimiter=" ", fmt="%4.10f")
    run.command(
        "mrconvert -force -fslgrad working_antsmoco.bvec working.bval working_antsmoco.nii working.mif",
        show=False,
    )

    # End timer
    end_time = time.time()
    elapsed_time = end_time - start_time

    # Convert elapsed time to hours and minutes
    hours, rem = divmod(elapsed_time, 3600)
    minutes, seconds = divmod(rem, 60)

    print(
        f"motion correction completed in {int(hours):02} hours, {int(minutes):02} minutes, {int(seconds):02} seconds."
    )
    print(separator + "\n")


def run_pre_align(dwi_metadata):
    from mrtrix3 import app, run, path, image, fsl, MRtrixError

    if len(dwi_metadata["dwi_list"]) == 1:
        print("Warning -pre_align option was used but only 1 input series was provided")
    else:
        series_list = []
        for i in range(len(dwi_metadata["dwi_list"])):
            run.command(
                'mrconvert -coord 3 "%s" working.mif "%s"'
                % (dwi_metadata["idxlist"][i], "dwi_align_series_" + str(i) + ".mif"),
                show=False,
            )
            series_list.append("dwi_align_series_" + str(i) + ".mif")

        group_alignment(series_list)


def run_ants_moco(dwi_metadata):
    from mrtrix3 import app, run, path, image, fsl, MRtrixError

    pre_eddy_ants_moco(dwi_metadata)


def finalize_gnc_single_interpolation(eddy_proc_dir: Path, dwi_metadata: dict) -> None:
    """
    Stash eddy's sequential (double-interpolation) output for comparison,
    then replace dwiec.mif with the single-interpolation GNC+eddy composite.

    Args:
        eddy_proc_dir: Eddy's scratch processing directory (holds
            dwi_post_eddy, its .eddy_displacement_fields.*, and bvals)
        dwi_metadata: DESIGNER's input metadata dict (used for 'stride')
    """
    from mrtrix3 import run, image
    from lib.gnc import finalize_single_interpolation

    run.command("mrconvert -force dwiec.mif dwiec_gnc_doubleinterp.mif")
    n_volumes = int(image.Header("dwiec.mif").size()[3])
    eddy_out_prefix = str(eddy_proc_dir / "dwi_post_eddy")
    eddy_bvals_file = str(eddy_proc_dir / "bvals")
    finalize_single_interpolation(
        eddy_out_prefix, eddy_bvals_file, n_volumes, dwi_metadata, "dwiec.mif"
    )


def run_eddy(shell_table, dwi_metadata, gnc_rpe_pair=None, gnc_enabled=False):
    from mrtrix3 import app, run, path, image, fsl, MRtrixError
    from lib.designer_input_utils import splitext_
    from lib.utils import get_bids_total_readout_time
    import numpy as np
    import json
    import os
    import glob
    import warnings
    from colorama import Fore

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

    eddyopts_list = ["--cnr_maps", "--repol", "--data_is_shelled"]
    if app.ARGS.set_seed:
        eddyopts_list.append("--initrand")
    eddyopts = " ".join(eddyopts_list)
    eddy_exe = resolve_eddy_executable(app.ARGS.eddy_device)
    print(f"... Using eddy executable: {eddy_exe} (-eddy_device {app.ARGS.eddy_device})")

    # GNC (gradient nonlinearity correction) needs eddy's per-volume displacement
    # fields to compose a single-interpolation GNC+eddy warp afterwards; see
    # run_gnc_precorrection()/finalize_single_interpolation() in lib/gnc/pipeline.py.
    # gnc_enabled and its scope (rpe_pair/rpe_none only) are resolved in
    # designer.py's execute().

    # Use the GNC-corrected rpe_pair (if GNC ran) throughout this function
    # instead of reading/mutating the global app.ARGS.rpe_pair.
    rpe_pair = gnc_rpe_pair if gnc_rpe_pair else app.ARGS.rpe_pair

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
    if echo_times_per_series.count(echo_times_per_series[0]) == len(echo_times_per_series):
        flag_variable_TE = False
    else:
        flag_variable_TE = True

    if bshape_per_series.count(bshape_per_series[0]) == len(bshape_per_series):
        flag_variable_bshape = False
    else:
        flag_variable_bshape = True

    readout_time_per_volume = (
        np.asarray(dwi_metadata.get("readout_time"))
        if dwi_metadata.get("readout_time") is not None
        else None
    )

    # BIDS-backed readout time is only threaded through the active rpe_pair / rpe_all paths.

    if flag_variable_TE or flag_variable_bshape:
        if app.ARGS.eddy_groups is None and app.ARGS.eddy_fakeb is None:
            raise MRtrixError(
                "for variable TE data, the user must supply the \
                            -eddy_groups or -eddy_fakeb command line argument"
            )

        # scale b-value by the fake_b scaling factors
        if app.ARGS.eddy_fakeb is not None:
            eddy_fakeb = [float(i) for i in app.ARGS.eddy_fakeb.rsplit(",")]
            if len(dwi_metadata["bvals"]) != len(eddy_fakeb):
                raise ValueError(
                    "The number of bval directories does not match the length of the eddy_fakeb array."
                )

            fake_bvals = np.array([])
            for i, bval_path in enumerate(dwi_metadata["bvals"]):
                bvals = np.reshape(np.loadtxt(bval_path), (-1))
                scaled_bvals = bvals * eddy_fakeb[i]
                fake_bvals = np.concatenate((fake_bvals, scaled_bvals))

            all_concatenated_bvecs = np.empty((0, 3))
            for bvec_path in dwi_metadata["bvecs"]:
                bvecs = np.transpose(np.loadtxt(bvec_path))
                all_concatenated_bvecs = np.vstack((all_concatenated_bvecs, bvecs))

            fakeb_grad = np.hstack((all_concatenated_bvecs, fake_bvals[:, np.newaxis]))
            fakeb_grad_file = "fakeb_grad.txt"
            np.savetxt(fakeb_grad_file, fakeb_grad, fmt="%0.8f")
            print(
                f"Scaled b-values and concatenated b-vectors have been saved to {fakeb_grad_file}"
            )

        # get TE of the PA
        if rpe_pair:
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

                pa_bids = json.load(open(pa_bids_path))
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
            rpe_bvals_path = rpe_fpath + ".bval"
            rpe_bvec_path = rpe_fpath + ".bvec"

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
                        'mrconvert -coord 3 0 -strides "%s" "%s" "%s"'
                        % (stride, rpe_pair, "rpe_b0.nii")
                    )
                else:
                    run.command(
                        'mrconvert -strides "%s" "%s" "%s"' % (stride, rpe_pair, "rpe_b0.nii")
                    )

            # extract brain from mean b0
            run_skullstrip(
                "pe_original_meanb0.nii", "pe_original_brain", app.ARGS.skullstrip_backend
            )

            run_skullstrip("rpe_b0.nii", "rpe_b0_brain", app.ARGS.skullstrip_backend)

    if app.ARGS.eddy_groups:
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
                run.command(
                    "mrconvert -export_grad_mrtrix grad.txt working.mif tmp.mif", show=False
                )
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

        registered_data = glob.glob(
            os.path.join(path.to_scratch(""), "dwi_post_eddy_ungrouped*.mif")
        )
        registered_data.sort()

        group_alignment(registered_data)
        run.command("mrconvert -force working.mif dwiec.mif", show=False)

    # if not variable TE (not using eddy_groups - only run eddy once)
    else:
        # Set up eddy processing directory (used by all rpe_* cases)
        eddy_proc_dir = Path("eddy_processing")
        eddy_proc_dir.mkdir(parents=True, exist_ok=True)

        if rpe_pair:
            bidslist = dwi_metadata["bidslist"]
            rpe_fpath = splitext_(rpe_pair)[0]
            rpe_bids_path = rpe_fpath + ".json"
            rpe_bvals_path = rpe_fpath + ".bval"
            rpe_bvec_path = rpe_fpath + ".bvec"

            rpe_dir = rpe_pair

            # if json for both rpe and pe data exists
            if os.path.exists(bidslist[0]) and os.path.exists(rpe_bids_path):
                # if user wants to denoise their data, take the denoised result. Otherwise, take the raw dmri
                if getattr(app.ARGS, "denoise", False):
                    run.command("dwiextract -bzero dwidn.mif - | mrconvert -coord 3 0 - b0pe.mif")
                else:
                    run.command("dwiextract -bzero dwi.mif - | mrconvert -coord 3 0 - b0pe.mif")

                rpe_size = [int(s) for s in image.Header(rpe_dir).size()]
                n = 1
                # if rpe data has more than one volumes
                if len(rpe_size) == 4:
                    # extract rpe b0 only
                    if os.path.exists(rpe_bvals_path) and os.path.exists(rpe_bvec_path):
                        # rpe_pair may contain non-b0 volumes; filter using its gradient table
                        run.command(
                            'dwiextract -fslgrad "%s" "%s" -bzero "%s" "%s"'
                            % (
                                rpe_bvec_path,
                                rpe_bvals_path,
                                rpe_dir,
                                f"{eddy_proc_dir}/b0rpe_raw.nii",
                            )
                        )
                    else:
                        # no gradient table available for the rpe_pair image; assume all
                        # volumes are already b=0 (per -rpe_pair's "reverse PE b=0 image" doc)
                        print(
                            "rpe_pair image has multiple volumes but no matching .bval/.bvec found; assuming all volumes are b=0"
                        )
                        run.command(
                            'mrconvert "%s" "%s"' % (rpe_dir, f"{eddy_proc_dir}/b0rpe_raw.nii")
                        )
                    rpe_dir = f"{eddy_proc_dir}/b0rpe_raw.nii"
                    rpe_size = [int(s) for s in image.Header(rpe_dir).size()]
                    n = rpe_size[-1]  # number of rpe b0s
                    # we may dg or dn rpe b0 if there are multiple rpe b0
                    if n > 1:
                        # if degibbs, degibbs each rpe b0
                        if getattr(app.ARGS, "degibbs", False):
                            # degibbs individual rpe b0
                            run_degibbs_flexible(
                                rpe_dir,
                                dwi_metadata["pf"],
                                dwi_metadata["pe_dir"],
                                dwi_metadata["stride"],
                                output_prefix=f"{eddy_proc_dir}/b0rpe",
                            )
                            rpe_dir = f"{eddy_proc_dir}/b0rpe_rpg.nii"

                        # if denoise
                        if getattr(app.ARGS, "denoise", False):
                            # extract each rpe b0 into individual volumes
                            rpeb0s_dir = Path("eddy_processing/rpe_b0s")
                            rpeb0s_dir.mkdir(parents=True, exist_ok=True)

                            rpelist = ""
                            for i in range(n):
                                run.command(
                                    ' mrconvert "%s" -coord 3 %s "%s"/rpeb0_%s.nii'
                                    % (rpe_dir, str(i), rpeb0s_dir, str(i))
                                )
                                if i != 0:
                                    rpelist = rpelist + " {}/rpeb0_{}.nii".format(
                                        rpeb0s_dir, str(i)
                                    )
                                else:
                                    rpelist = "{}/rpeb0_{}.nii".format(rpeb0s_dir, str(i))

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
                                % (rpelist_transformed, stride, eddy_proc_dir)
                            )
                            rpe_dir = f"{eddy_proc_dir}/b0rpe_denoise.nii"
                            # population_template pads its output grid with a fixed margin
                            # (10 voxels/side) meant for inter-subject registration deviation;
                            # since these are repeat b0 volumes of the same subject/session,
                            # that margin has no source data and is left as NaN, which topup
                            # cannot tolerate downstream. Reslice back onto the original
                            # native grid to discard it.
                            run.command(
                                'mrtransform "%s" -template "%s/rpeb0_0.nii" "%s/b0rpe_denoise_crop.nii"'
                                % (rpe_dir, rpeb0s_dir, eddy_proc_dir)
                            )
                            rpe_dir = f"{eddy_proc_dir}/b0rpe_denoise_crop.nii"
                            # the rigid registration's own small rotation/translation can still
                            # leave a thin NaN sliver at the FOV edges even after cropping back
                            # to the native grid; zero it out since topup tolerates no NaN at all
                            run.command(
                                'mrcalc "%s" -finite "%s" 0 -if "%s/b0rpe_denoise_clean.nii"'
                                % (rpe_dir, rpe_dir, eddy_proc_dir)
                            )
                            rpe_dir = f"{eddy_proc_dir}/b0rpe_denoise_clean.nii"

                    # take the first rpe b0
                    rpe_size = [int(s) for s in image.Header(rpe_dir).size()]
                    if len(rpe_size) == 4:
                        run.command(
                            'mrconvert "%s" -coord 3 0 -strides "%s" -json_import "%s" b0rpe.mif'
                            % (rpe_dir, stride, rpe_bids_path)
                        )
                    else:
                        run.command(
                            'mrconvert "%s" -strides "%s" -json_import "%s" b0rpe.mif'
                            % (rpe_dir, stride, rpe_bids_path)
                        )

                else:
                    # if just one single rpe b0, can't do denoising and don't do degibbsing on rpe b0 yet
                    run.command(
                        'mrconvert "%s" -strides "%s" -json_import "%s" b0rpe.mif'
                        % (rpe_dir, stride, rpe_bids_path)
                    )

                run.command(
                    "mrinfo b0pe.mif -export_pe_eddy topup_config_1.txt topup_indicies_1.txt"
                )
                run.command(
                    "mrinfo b0rpe.mif -export_pe_eddy topup_config_2.txt topup_indicies_2.txt"
                )
                filenames = ["topup_config_1.txt", "topup_config_2.txt"]
                with open("topup_acqp.txt", "w") as outfile:
                    for fname in filenames:
                        with open(fname) as infile:
                            outfile.write(infile.read())

                run.command("mrconvert b0rpe.mif b0rpe.nii")
                run.command("mrconvert b0pe.mif b0pe.nii")
            else:
                if getattr(app.ARGS, "denoise", False):
                    run.command("dwiextract -bzero dwidn.mif - | mrconvert -coord 3 0 - b0pe.nii")
                else:
                    run.command("dwiextract -bzero dwi.mif - | mrconvert -coord 3 0 - b0pe.nii")

                rpe_size = [int(s) for s in image.Header(rpe_dir).size()]
                n = 1
                if len(rpe_size) == 4:
                    # extract rpe b0 only
                    if os.path.exists(rpe_bvals_path) and os.path.exists(rpe_bvec_path):
                        # rpe_pair may contain non-b0 volumes; filter using its gradient table
                        run.command(
                            'dwiextract -fslgrad "%s" "%s" -bzero "%s" "%s"'
                            % (
                                rpe_bvec_path,
                                rpe_bvals_path,
                                rpe_dir,
                                f"{eddy_proc_dir}/b0rpe_raw.nii",
                            )
                        )
                    else:
                        # no gradient table available for the rpe_pair image; assume all
                        # volumes are already b=0 (per -rpe_pair's "reverse PE b=0 image" doc)
                        print(
                            "rpe_pair image has multiple volumes but no matching .bval/.bvec found; assuming all volumes are b=0"
                        )
                        run.command(
                            'mrconvert "%s" "%s"' % (rpe_dir, f"{eddy_proc_dir}/b0rpe_raw.nii")
                        )
                    rpe_dir = f"{eddy_proc_dir}/b0rpe_raw.nii"
                    rpe_size = [int(s) for s in image.Header(rpe_dir).size()]
                    n = rpe_size[-1]  # number of rpe b0s
                    # we may dg or dn rpe b0 if there are multiple rpe b0
                    if n > 1:
                        # if degibbs
                        if getattr(app.ARGS, "degibbs", False):
                            # degibbs individual rpe b0
                            run_degibbs_flexible(
                                rpe_pair,
                                dwi_metadata["pf"],
                                dwi_metadata["pe_dir"],
                                dwi_metadata["stride"],
                                output_prefix=f"{eddy_proc_dir}/b0rpe",
                            )
                            rpe_dir = f"{eddy_proc_dir}/b0rpe_rpg.nii"

                        # if denoise
                        if getattr(app.ARGS, "denoise", False):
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
                                    rpelist = rpelist + " {}/rpeb0_{}.nii".format(
                                        rpeb0s_dir, str(i)
                                    )
                                else:
                                    rpelist = "{}/rpeb0_{}.nii".format(rpeb0s_dir, str(i))
                            # rigid register to unbiased population template
                            run.command(
                                'population_template %s -type rigid -transformed_dir "%s"/transformed "%s"/template.nii '
                                % (rpeb0s_dir, rpeb0s_dir, rpeb0s_dir)
                            )
                            # merge to 4D rpe and average to denoise
                            rpelist_new = glob.glob(os.path.join(rpeb0s_dir, "transformed/rpeb0*"))
                            rpelist_transformed = " ".join(rpelist_new)
                            run.command(
                                'mrcat -axis 3 %s - | mrmath - mean - -axis 3 | mrconvert - -strides "%s" "%s"/b0rpe_denoise.nii '
                                % (rpelist_transformed, stride, eddy_proc_dir)
                            )
                            rpe_dir = f"{eddy_proc_dir}/b0rpe_denoise.nii"
                            # population_template pads its output grid with a fixed margin
                            # (10 voxels/side) meant for inter-subject registration deviation;
                            # since these are repeat b0 volumes of the same subject/session,
                            # that margin has no source data and is left as NaN, which topup
                            # cannot tolerate downstream. Reslice back onto the original
                            # native grid to discard it.
                            run.command(
                                'mrtransform "%s" -template "%s/rpeb0_0.nii" "%s/b0rpe_denoise_crop.nii"'
                                % (rpe_dir, rpeb0s_dir, eddy_proc_dir)
                            )
                            rpe_dir = f"{eddy_proc_dir}/b0rpe_denoise_crop.nii"
                            # the rigid registration's own small rotation/translation can still
                            # leave a thin NaN sliver at the FOV edges even after cropping back
                            # to the native grid; zero it out since topup tolerates no NaN at all
                            run.command(
                                'mrcalc "%s" -finite "%s" 0 -if "%s/b0rpe_denoise_clean.nii"'
                                % (rpe_dir, rpe_dir, eddy_proc_dir)
                            )
                            rpe_dir = f"{eddy_proc_dir}/b0rpe_denoise_clean.nii"
                            run.command(
                                'mrconvert "%s" -strides "%s" b0rpe.nii' % (rpe_dir, stride)
                            )

                    # take the first rpe b0
                    rpe_size = [int(s) for s in image.Header(rpe_dir).size()]
                    if len(rpe_size) == 4:
                        run.command(
                            'mrconvert "%s" -coord 3 0 -strides "%s" b0rpe.nii' % (rpe_dir, stride)
                        )
                    else:
                        run.command('mrconvert "%s" -strides "%s" b0rpe.mif' % (rpe_dir, stride))

                else:
                    run.command('mrconvert -strides "%s" "%s" b0rpe.nii' % (stride, rpe_pair))

                acqp = np.zeros((2, 3))
                if "i" in pe_dir:
                    acqp[:, 0] = 1
                if "j" in pe_dir:
                    acqp[:, 1] = 1
                if "k" in pe_dir:
                    acqp[:, 2] = 1
                if "-" in pe_dir:
                    acqp[0, :] = -acqp[0, :]
                else:
                    acqp[1, :] = -acqp[1, :]

                acqp[acqp == -0] = 0
                acqp = np.hstack((acqp, np.array([0.1, 0.1])[..., None]))
                np.savetxt("topup_acqp.txt", acqp, fmt="%1.2f")

            # if degibbs is on and there is only one rpe b0 volume (has not been corrected for gibbs)
            if getattr(app.ARGS, "degibbs", False) and (n == 1):
                # assuming the input data can be the same for forward and reversed phase encoding? ***
                # the degibbsed image will be called b0_pair_topup_rpg.nii
                run.command("flirt -in b0rpe.nii -ref b0pe.nii -dof 6 -out b0rpe2pe.nii.gz")
                run.command("mrcat -axis 3 b0pe.nii b0rpe2pe.nii.gz b0_pair_topup.nii")
                run_degibbs_flexible(
                    "b0_pair_topup.nii",
                    dwi_metadata["pf"],
                    dwi_metadata["pe_dir"],
                    dwi_metadata["stride"],
                    output_prefix=f"{eddy_proc_dir}/b0_pair_topup",
                )

            # if degibbs is on and there multiple rpe b0 volumes (has been corrected for gibbs)
            elif getattr(app.ARGS, "degibbs", False) and (n > 1):
                # degibbs pe only
                run.command("mrcat -axis 3 b0pe.nii b0pe.nii b0_pair_topup_temp.nii")
                run_degibbs_flexible(
                    "b0_pair_topup_temp.nii",
                    dwi_metadata["pf"],
                    dwi_metadata["pe_dir"],
                    dwi_metadata["stride"],
                    output_prefix="b0_pair_topup_temp",
                )
                run.command("mrconvert b0_pair_topup_temp_rpg.nii -coord 3 0 b0pe_rpg.nii")
                run.command("flirt -in b0rpe.nii -ref b0pe_rpg.nii -dof 6 -out b0rpe2pe.nii.gz")
                run.command(
                    'mrcat -axis 3 b0pe_rpg.nii b0rpe2pe.nii.gz "%s"'
                    % (f"{eddy_proc_dir}/b0_pair_topup_rpg.nii")
                )
                run.function(os.remove, "b0_pair_topup_temp.nii", show=False)
                run.function(os.remove, "b0_pair_topup_temp_rpg.nii", show=False)
            else:
                run.command("flirt -in b0rpe.nii -ref b0pe.nii -dof 6 -out b0rpe2pe.nii.gz")
                run.command("mrcat -axis 3 b0pe.nii b0rpe2pe.nii.gz b0_pair_topup.nii")

            if getattr(app.ARGS, "degibbs", False):
                topupinputfile = "b0_pair_topup_rpg.nii"
            else:
                topupinputfile = "b0_pair_topup.nii"
                # Move intermediate files into scratch directory
                run.command("mv b0_pair_topup.nii eddy_processing/")

            run.command("mv topup_acqp.txt eddy_processing/")

            # Run topup and prepare mask for eddy
            brain_mask, topup_prefix = run_topup_and_prepare_for_eddy(
                f"{eddy_proc_dir}/{topupinputfile}",
                pe_dir,
                "topup_results",
                fsl_suffix,
                eddy_proc_dir,
                app.ARGS.skullstrip_backend,
                acqp_file=f"{eddy_proc_dir}/topup_acqp.txt",
            )

            # Call eddy
            pe_dir_arg = pe_dir if app.ARGS.pe_dir is not None else None
            fakeb_grad_arg = fakeb_grad_file if app.ARGS.eddy_fakeb is not None else None
            run_fsl_eddy(
                f"working.mif",
                "dwiec.mif",
                brain_mask,
                eddy_proc_dir,
                eddy_exe=eddy_exe,
                eddy_opts=eddyopts,
                pe_dir=pe_dir_arg,
                grad_file=fakeb_grad_arg,
                topup_prefix=topup_prefix,
                readout_time=dwi_metadata.get("readout_time"),
                dfields=gnc_enabled,
            )

            if gnc_enabled:
                finalize_gnc_single_interpolation(eddy_proc_dir, dwi_metadata)

        elif app.ARGS.rpe_none:
            # Create brain mask from mean b0 for eddy
            run.command(
                f'dwiextract -bzero working.mif - | mrmath - mean "{eddy_proc_dir}/b0_mean.nii" -axis 3'
            )
            b0_brain_mask = run_skullstrip(
                f"{eddy_proc_dir}/b0_mean.nii",
                f"{eddy_proc_dir}/b0_brain",
                app.ARGS.skullstrip_backend,
            )

            # Call eddy
            pe_dir_arg = pe_dir if app.ARGS.pe_dir is not None else None
            fakeb_grad_arg = fakeb_grad_file if app.ARGS.eddy_fakeb is not None else None
            run_fsl_eddy(
                f"working.mif",
                "dwiec.mif",
                b0_brain_mask,
                eddy_proc_dir,
                eddy_exe=eddy_exe,
                eddy_opts=eddyopts,
                pe_dir=pe_dir_arg,
                grad_file=fakeb_grad_arg,
                readout_time=dwi_metadata.get("readout_time"),
                dfields=gnc_enabled,
            )

            if gnc_enabled:
                finalize_gnc_single_interpolation(eddy_proc_dir, dwi_metadata)

        elif app.ARGS.rpe_all:
            rpe_dir = app.ARGS.rpe_all

            # run an initial topup to create a brain mask
            run.command("mrconvert -export_grad_mrtrix grad.txt dwi.mif tmp.mif", show=False)

            # if user wants to denoise their data
            if getattr(app.ARGS, "denoise", False):
                run.command("dwiextract -bzero dwidn.mif - | mrconvert -coord 3 0 - b0pe.mif")
            else:
                run.command("dwiextract -bzero dwi.mif - | mrconvert -coord 3 0 - b0pe.mif")

            bidslist = dwi_metadata["bidslist"]
            rpe_fpath = splitext_(app.ARGS.rpe_all)[0]
            rpe_bids_path = rpe_fpath + ".json"

            if os.path.exists(bidslist[0]) and os.path.exists(rpe_bids_path):
                run.command(
                    'mrconvert -grad grad.txt -strides "%s" -json_import "%s" "%s" dwirpe.mif'
                    % (stride, rpe_bids_path, app.ARGS.rpe_all)
                )
                run.command("dwiextract -bzero dwirpe.mif b0rpe.mif")
                run.command("mrconvert -coord 3 0 b0rpe.mif b0rpe_0.mif")
                run.command(
                    "mrinfo b0pe.mif -export_pe_eddy topup_config_1.txt topup_indicies_1.txt"
                )
                run.command(
                    "mrinfo b0rpe_0.mif -export_pe_eddy topup_config_2.txt topup_indicies_2.txt"
                )
                filenames = ["topup_config_1.txt", "topup_config_2.txt"]
                with open("topup_acqp.txt", "w") as outfile:
                    for fname in filenames:
                        with open(fname) as infile:
                            outfile.write(infile.read())
                # run.command('mrconvert b0rpe.mif b0rpe.nii')
            else:
                acqp = np.zeros((2, 3))
                if "i" in pe_dir:
                    acqp[:, 0] = 1
                if "j" in pe_dir:
                    acqp[:, 1] = 1
                if "k" in pe_dir:
                    acqp[:, 2] = 1
                if "-" in pe_dir:
                    acqp[0, :] = -acqp[0, :]
                else:
                    acqp[1, :] = -acqp[1, :]

                acqp[acqp == -0] = 0
                acqp = np.hstack((acqp, np.array([0.1, 0.1])[..., None]))
                np.savetxt("topup_acqp.txt", acqp, fmt="%1.2f")

                run.command(
                    'mrconvert -strides "%s" -grad grad.txt "%s" dwirpe.mif'
                    % (stride, app.ARGS.rpe_all)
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
                    if getattr(app.ARGS, "degibbs", False):
                        # degibbs individual rpe b0
                        run_degibbs_flexible(
                            "b0rpe.mif",
                            dwi_metadata["pf"],
                            dwi_metadata["pe_dir"],
                            dwi_metadata["stride"],
                            output_prefix=f"{eddy_proc_dir}/b0rpe",
                        )
                        rpe_dir = f"{eddy_proc_dir}/b0rpe_rpg.nii"

                    # if denoise
                    if getattr(app.ARGS, "denoise", False):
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
                                rpelist = rpelist + " {}/rpeb0_{}.nii".format(rpeb0s_dir, str(i))
                            else:
                                rpelist = "{}/rpeb0_{}.nii".format(rpeb0s_dir, str(i))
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
                            % (rpelist_transformed, stride, eddy_proc_dir)
                        )
                        rpe_dir = f"{eddy_proc_dir}/b0rpe_denoise.nii"
                        # population_template pads its output grid with a fixed margin
                        # (10 voxels/side) meant for inter-subject registration deviation;
                        # since these are repeat b0 volumes of the same subject/session,
                        # that margin has no source data and is left as NaN, which topup
                        # cannot tolerate downstream. Reslice back onto the original
                        # native grid to discard it.
                        run.command(
                            'mrtransform "%s" -template "%s/rpeb0_0.nii" "%s/b0rpe_denoise_crop.nii"'
                            % (rpe_dir, rpeb0s_dir, eddy_proc_dir)
                        )
                        rpe_dir = f"{eddy_proc_dir}/b0rpe_denoise_crop.nii"
                        # the rigid registration's own small rotation/translation can still
                        # leave a thin NaN sliver at the FOV edges even after cropping back
                        # to the native grid; zero it out since topup tolerates no NaN at all
                        run.command(
                            'mrcalc "%s" -finite "%s" 0 -if "%s/b0rpe_denoise_clean.nii"'
                            % (rpe_dir, rpe_dir, eddy_proc_dir)
                        )
                        rpe_dir = f"{eddy_proc_dir}/b0rpe_denoise_clean.nii"
                        run.command('mrconvert "%s" -strides "%s" b0rpe.nii' % (rpe_dir, stride))

                    # take the first rpe b0
                    rpe_size = [int(s) for s in image.Header(rpe_dir).size()]
                    if len(rpe_size) == 4:
                        run.command(
                            'mrconvert "%s" -coord 3 0 -strides "%s" b0rpe.nii' % (rpe_dir, stride)
                        )

                else:
                    run.command('mrconvert -strides "%s" "%s" b0rpe.nii' % (stride, rpe_pair))
                    rpe_dir = "b0rpe.nii"

            else:
                run.command('mrconvert -strides "%s" "%s" b0rpe.nii' % (stride, rpe_pair))

            run.command("mrconvert b0pe.mif b0pe.nii")

            if getattr(app.ARGS, "degibbs", False) and (n == 0):
                # assuming the input data can be the same for forward and reversed phase encoding? ***
                # the degibbsed image will be called b0_pair_topup_rpg.nii
                run.command("flirt -in b0rpe.nii -ref b0pe.nii -dof 6 -out b0rpe2pe.nii.gz")
                run.command("mrcat -axis 3 b0pe.mif b0rpe2pe.nii.gz b0_pair_topup.nii")
                run_degibbs_flexible(
                    "b0_pair_topup.nii",
                    dwi_metadata["pf"],
                    dwi_metadata["pe_dir"],
                    dwi_metadata["stride"],
                    output_prefix=f"{eddy_proc_dir}/b0_pair_topup",
                )
            elif getattr(app.ARGS, "degibbs", False) and (n > 1):
                # degibbs pe only
                run.command("mrcat -axis 3 b0pe.nii b0pe.nii b0_pair_topup_temp.nii")
                run_degibbs_flexible(
                    "b0_pair_topup_temp.nii",
                    dwi_metadata["pf"],
                    dwi_metadata["pe_dir"],
                    dwi_metadata["stride"],
                    output_prefix="b0_pair_topup_temp",
                )
                run.command("mrconvert b0_pair_topup_temp_rpg.nii -coord 3 0 b0pe_rpg.nii")
                run.command("flirt -in b0rpe.nii -ref b0pe_rpg.nii -dof 6 -out b0rpe2pe.nii.gz")
                run.command(
                    'mrcat -axis 3 b0pe_rpg.nii b0rpe2pe.nii.gz "%s"'
                    % (f"{eddy_proc_dir}/b0_pair_topup_rpg.nii")
                )
                run.function(os.remove, "b0_pair_topup_temp.nii", show=False)
                run.function(os.remove, "b0_pair_topup_temp_rpg.nii", show=False)
            else:
                run.command("flirt -in b0rpe.nii -ref b0pe.nii -dof 6 -out b0rpe2pe.nii.gz")
                run.command("mrcat -axis 3 b0pe.mif b0rpe2pe.nii.gz b0_pair_topup.nii")

            run.command("mrcat -axis 3 working.mif dwirpe.mif dwipe_rpe.mif")

            if getattr(app.ARGS, "degibbs", False):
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
                pe_scheme_path = f"{eddy_proc_dir}/dwi_manual_pe_scheme.txt"
                write_rpe_all_pe_scheme(pe_scheme_path, pe_dir, n_vols_fwd, n_vols_rev)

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
                    list(np.asarray(dwi_metadata.get("readout_time")).tolist())
                    + [get_bids_total_readout_time(rpe_bids_path)] * n_vols_rev
                )
            brain_mask, topup_prefix = run_topup_and_prepare_for_eddy(
                f"{eddy_proc_dir}/{topupinputfile}",
                pe_dir,
                "topup_results",
                fsl_suffix,
                eddy_proc_dir,
                app.ARGS.skullstrip_backend,
                acqp_file=f"{eddy_proc_dir}/topup_acqp.txt",
                include_field_map=True,
            )

            # Call eddy (PE info now in dwipe_rpe.mif header)
            fakeb_grad_arg = fakeb_grad_file if app.ARGS.eddy_fakeb is not None else None
            run_fsl_eddy(
                f"dwipe_rpe.mif",
                "dwiec.mif",
                brain_mask,
                eddy_proc_dir,
                eddy_exe=eddy_exe,
                eddy_opts=eddyopts,
                grad_file=fakeb_grad_arg,
                topup_prefix=topup_prefix,
                readout_time=readout_time_arg,
            )

            # Volume recombination with distortion-based weighting
            # Eddy outputs 2N volumes (N forward + N reverse PE), which we combine
            # into N volumes using Jacobian weights for optimal SNR (Skare & Bammer 2010)
            n_vols = int(image.Header("working.mif").size()[3])

            # Load phase encoding parameters and get field map from topup
            eddy_config = np.loadtxt(f"{eddy_proc_dir}/eddy_config.txt")
            if eddy_config.ndim == 1 or eddy_config.shape[0] != 2:
                raise MRtrixError(
                    f"Expected 2 PE directions for -rpe_all, got {eddy_config.shape[0] if eddy_config.ndim > 1 else 1}"
                )

            field_map = f"{topup_prefix}_field_map.nii.gz"

            # Compute Jacobian-based weights for forward and reverse PE acquisitions
            compute_jacobian_weight_for_rpe_all(field_map, eddy_config[0], "fwd", eddy_proc_dir)
            compute_jacobian_weight_for_rpe_all(field_map, eddy_config[1], "rev", eddy_proc_dir)

            # Combine each volume pair using formula: (I_fwd*w_fwd + I_rev*w_rev) / (w_fwd + w_rev)
            app.console(f"Combining {n_vols} volume pairs with distortion-based weighting")
            weight_fwd = f"{eddy_proc_dir}/weight_fwd.mif"
            weight_rev = f"{eddy_proc_dir}/weight_rev.mif"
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

        elif app.ARGS.rpe_header:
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
                f"working.mif",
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

        elif not app.ARGS.rpe_header and not app.ARGS.rpe_all and not rpe_pair:
            raise MRtrixError(
                "the eddy option must run alongside -rpe_header, -rpe_all, or -rpe_pair option"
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


def run_b1correct(dwi_metadata):
    from mrtrix3 import run

    DWInlist = dwi_metadata["dwi_list"]
    idxlist = dwi_metadata["idxlist"]

    terminal_width = shutil.get_terminal_size().columns
    separator = "=" * terminal_width

    print("\n" + separator)
    print("... B1 correction...")
    start_time = time.time()

    # b1 bias field correction
    if len(DWInlist) == 1:
        run.command("dwibiascorrect ants -bias biasfield.mif working.mif dwibc.mif")
        run.command(
            "mrcalc -force sigma.nii biasfield.mif -div sigma_b1corr.nii "
        )  # added by omnia
    else:
        # b1 correction may still need to be done individually for each diffusion series ...
        miflist = []
        for idx, i in enumerate(DWInlist):
            cmd = 'mrconvert -coord 3 "%s" working.mif dwiprebc%s.mif' % (idxlist[idx], str(idx))
            run.command(cmd)
            cmd = "dwibiascorrect ants -bias biasfield%s.mif dwiprebc%s.mif dwibc%s.mif" % (
                str(idx),
                str(idx),
                str(idx),
            )
            run.command(cmd)
            run.command(
                "mrcalc -force sigma.nii biasfield%s.mif -div sigma_b1corr%s.mif "
                % (str(idx), str(idx))
            )  # added by omnia
            miflist.append("dwibc" + str(idx) + ".mif")

        DWImif = " ".join(miflist)
        run.command("mrcat -axis 3 " + DWImif + " dwibc.mif")

    run.command("mrconvert -force dwibc.mif working.mif", show=False)
    run.command(
        "mrconvert -export_grad_fsl dwibc.bvec dwibc.bval dwibc.mif dwibc.nii", show=False
    )  # for e2e testing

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


def create_brainmask(fsl_suffix, dwi_metadata, skullstrip_backend):
    import os, gzip, shutil
    from mrtrix3 import run

    print("...Computing brain mask...")
    run.command("dwiextract -bzero working.mif - | mrmath -axis 3 - mean b0bc.nii")
    # run.command('dwi2mask dwibc.mif - | maskfilter - dilate brain_mask.nii')
    # run.command('fslmaths b0bc.nii -mas brain_mask.nii brain')
    run_skullstrip("b0bc.nii", "brain", skullstrip_backend, frac=0.25)
    stride = dwi_metadata["stride_3dim"]
    if os.path.isfile("brain_mask.nii.gz"):
        with (
            gzip.open("brain_mask" + fsl_suffix, "rb") as f_in,
            open("brain_mask.nii", "wb") as f_out,
        ):
            shutil.copyfileobj(f_in, f_out)
        run.function(os.remove, "brain_mask" + fsl_suffix, show=False)
    run.command(
        "mrconvert -force -strides %s brain_mask.nii brain_mask_orig_strides.nii" % (stride),
        show=False,
    )
    run.function(os.remove, "brain_mask.nii", show=False)
    os.rename("brain_mask_orig_strides.nii", "brain_mask.nii")


def run_rice_bias_correct(dwi_metadata):
    from mrtrix3 import run, app

    print("...Rician Bias correction...")

    if app.ARGS.denoise and not app.ARGS.b1correct:  # edited by omnia
        run.command("mrcalc noisemap.mif -finite noisemap.mif 0 -if lowbnoisemap.mif", show=False)
        run.command(
            "mrcalc working.mif 2 -pow lowbnoisemap.mif 2 -pow -sub 0 -max -sqrt - | mrcalc - -finite - 0 -if dwirc.mif"
        )  # updated rician bias correction
        run.command(
            "mrconvert -export_grad_fsl dwirc.bvec dwirc.bval dwirc.mif dwirc.nii", show=False
        )  # for e2e testing

    elif app.ARGS.denoise and app.ARGS.b1correct:  # added by omnia
        DWInlist = dwi_metadata["dwi_list"]
        idxlist = dwi_metadata["idxlist"]
        run.command("mrcalc noisemap.mif -finite noisemap.mif 0 -if lowbnoisemap.mif", show=False)

        if len(DWInlist) == 1:
            # normalize sigma by B1 field
            run.command(
                "mrcalc -force lowbnoisemap.mif biasfield.mif -div lowbnoisemap_b1corr.mif "
            )
            # rician correction
            run.command(
                "mrcalc working.mif 2 -pow lowbnoisemap_b1corr.mif 2 -pow -sub 0 -max -sqrt - | mrcalc - -finite - 0 -if dwirc.mif"
            )  # updated rician bias correction
            run.command(
                "mrconvert -export_grad_fsl dwirc.bvec dwirc.bval dwirc.mif dwirc.nii", show=False
            )  # for e2e testing
        else:
            # handle multiple DWI series individually, then concatenate
            miflist = []
            for idx, i in enumerate(DWInlist):
                run.command(
                    'mrconvert -coord 3 "%s" working.mif dwiprerc%s.mif' % (idxlist[idx], str(idx))
                )

                run.command(
                    "mrcalc -force lowbnoisemap.mif biasfield%s.mif -div lowbnoisemap_b1corr%s.mif "
                    % (str(idx), str(idx))
                )

                run.command(
                    "mrcalc dwiprerc%s.mif 2 -pow lowbnoisemap_b1corr%s.mif 2 -pow -sub 0 -max -sqrt - | mrcalc - -finite - 0 -if dwirc%s.mif"
                    % (str(idx), str(idx), str(idx))
                )  # updated rician bias correction

                miflist.append("dwirc" + str(idx) + ".mif")

            DWImif = " ".join(miflist)
            run.command("mrcat -axis 3 " + DWImif + " dwirc.mif")
            run.command(
                "mrconvert -export_grad_fsl dwirc.bvec dwirc.bval dwirc.mif dwirc.nii", show=False
            )  # for e2e testing
    else:
        if app.ARGS.noisemap:
            stride = dwi_metadata["designer_stride_3dim"]
            run.command(
                'mrconvert -force -strides "%s" "%s" lowbnoisemap.mif'
                % (stride, app.ARGS.noisemap),
                show=False,
            )
        else:
            run.command(
                "dwidenoise -noise lowbnoisemap.mif -estimator Exp2 dwi.mif dwitmp.mif", show=False
            )
            force_remove("dwitmp.mif")
        run.command(
            "mrcalc working.mif 2 -pow lowbnoisemap.mif 2 -pow -sub 0 -max -sqrt - | mrcalc - -finite - 0 -if dwirc.mif"
        )  # updated rician bias correction
        run.command(
            "mrconvert -export_grad_fsl dwirc.bvec dwirc.bval dwirc.mif dwirc.nii", show=False
        )  # for e2e testing
        # dwirc.nii/.bvec/.bval are read by tests/e2e_runners.py's get_dwi_path()
        # ("rician" -> "dwirc") for per-stage validation; keep them.

    # dwirc.mif inherits working.mif's header (incl. gradient table) from mrcalc
    run.command("mrconvert -force dwirc.mif working.mif", show=False)


def run_normalization(dwi_metadata):
    from mrtrix3 import app, run

    DWInlist = dwi_metadata["dwi_list"]
    idxlist = dwi_metadata["idxlist"]

    print("...B0 Normalization...")
    if app.ARGS.normalize and not app.ARGS.b1correct:
        if not len(DWInlist) == 1:
            miflist = []
            for idx, i in enumerate(DWInlist):
                run.command(
                    "mrconvert -coord 3 "
                    + idxlist[idx]
                    + " working.mif dwiprenm"
                    + str(idx)
                    + ".mif"
                )
                run.command(
                    "dwiextract dwiprenm"
                    + str(idx)
                    + ".mif - -bzero | mrmath - mean mean_bzero_prenm"
                    + str(idx)
                    + ".mif -axis 3"
                )
                run.command(
                    "mrfilter -stdev 3 mean_bzero_prenm"
                    + str(idx)
                    + ".mif smooth mean_bzero_sm"
                    + str(idx)
                    + ".mif"
                )
                miflist.append("mean_bzero_sm" + str(idx) + ".mif")
            nmlist = []
            nmlist.append("dwiprenm0.mif")
            for idx, i in enumerate(miflist[1:]):
                run.command(
                    "mrcalc " + miflist[0] + " " + i + " -div ratio0to" + str(idx + 1) + ".mif"
                )
                run.command(
                    "mrcalc dwiprenm"
                    + str(idx + 1)
                    + ".mif ratio0to"
                    + str(idx + 1)
                    + ".mif -mult dwinm"
                    + str(idx + 1)
                    + ".mif"
                )
                nmlist.append("dwinm" + str(idx + 1) + ".mif")
                DWImif = " ".join(nmlist)
            run.command("mrcat -axis 3 " + DWImif + " dwinm.mif")
            run.command("mrconvert -force dwinm.mif working.mif")
    elif app.ARGS.normalize and app.ARGS.b1correct:
        if not len(DWInlist) == 1:
            for idx, i in enumerate(DWInlist):
                run.command(
                    "mrconvert -force -coord 3 "
                    + idxlist[idx]
                    + " working.mif dwiprenm"
                    + str(idx)
                    + ".mif"
                )
            nmlist = []
            nmlist.append("dwiprenm0.mif")
            for idx, i in enumerate(DWInlist[1:]):
                run.command(
                    "mrcalc -force biasfield0.mif biasfield"
                    + str(idx + 1)
                    + ".mif"
                    + " -div ratio0to"
                    + str(idx + 1)
                    + ".mif"
                )
                run.command(
                    "mrcalc -force dwiprenm"
                    + str(idx + 1)
                    + ".mif ratio0to"
                    + str(idx + 1)
                    + ".mif -mult dwinm"
                    + str(idx + 1)
                    + ".mif"
                )
                nmlist.append("dwinm" + str(idx + 1) + ".mif")
                DWImif = " ".join(nmlist)
            run.command("mrcat -axis 3 " + DWImif + " dwinm.mif")
            run.command("mrconvert -force dwinm.mif working.mif")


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
