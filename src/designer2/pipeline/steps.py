"""Wrappers that run the designer preprocessing steps (denoising, degibbs, alignment, eddy, B1 correction, masking, normalization)."""

import shutil
import time

from designer2.utils import (
    run_skullstrip,
)


def run_mppca(args_extent, args_phase, args_shrinkage, args_algorithm, dwi_metadata):
    """
    wrapper for complex or magnitude, adatpive or local mppca

    """
    import numpy as np
    from ants import from_numpy, image_read, image_write
    from mrtrix3 import app, run

    if app.ARGS.adaptive_patch:
        import designer2.mpdenoise_adaptive as mp
    else:
        import designer2.mpcomplex as mp

    if args_extent:
        extent = args_extent
        if isinstance(extent, str):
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
    import numpy as np
    from ants import from_numpy, image_read, image_write
    from dipy.denoise.patch2self import patch2self
    from mrtrix3 import run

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


def run_degibbs_flexible(input_file, pf, pe_dir, orig_stride, output_prefix="working"):
    """
    wrapper for rpg degibbs flexible for running other files besides main dMRI image
    """

    import shutil
    import time

    import numpy as np
    from ants import from_numpy, image_read, image_write
    from mrtrix3 import app, run

    import designer2.rpg as rpg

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

    n_cores = app.ARGS.n_cores  # noqa: F841  # see #165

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
    import numpy as np
    from mrtrix3 import app, fsl, run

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
    import numpy as np
    import scipy.io as sio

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
    import numpy as np
    from mrtrix3 import run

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
    from mrtrix3 import run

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

    pre_eddy_ants_moco(dwi_metadata)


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
        for idx, _ in enumerate(DWInlist):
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
    import gzip
    import os
    import shutil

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


def run_normalization(dwi_metadata):
    from mrtrix3 import app, run

    DWInlist = dwi_metadata["dwi_list"]
    idxlist = dwi_metadata["idxlist"]

    print("...B0 Normalization...")
    if app.ARGS.normalize and not app.ARGS.b1correct:
        if len(DWInlist) != 1:
            miflist = []
            for idx, _ in enumerate(DWInlist):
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
    elif app.ARGS.normalize and app.ARGS.b1correct and len(DWInlist) != 1:
        for idx, _ in enumerate(DWInlist):
            run.command(
                "mrconvert -force -coord 3 "
                + idxlist[idx]
                + " working.mif dwiprenm"
                + str(idx)
                + ".mif"
            )
        nmlist = []
        nmlist.append("dwiprenm0.mif")
        for idx, _ in enumerate(DWInlist[1:]):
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
