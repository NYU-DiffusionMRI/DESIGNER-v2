#!/usr/bin/env python3

from designer2.cli import echo_time_seconds
from designer2.eddy import (
    RpeMode,
    resolve_b0pe_series,
    resolve_rpe_mode,
    resolve_rpe_te,
    rpe_te_warnings,
    run_eddy,
    run_eddy_quad,
)
from designer2.gnc import resolve_gnc_request, run_gnc_precorrection, strip_coeff_header
from designer2.pipeline.inputs import (
    convert_input_data,
    create_shell_table,
    get_input_info,
    read_sidecar_echo_time,
    te_to_seconds,
)
from designer2.pipeline.steps import (
    create_brainmask,
    run_ants_moco,
    run_b1correct,
    run_degibbs_flexible,
    run_mppca,
    run_normalization,
    run_patch2self,
    run_pre_align,
)


def usage(cmdline):  # pylint: disable=unused-variable

    cmdline.set_copyright("""Copyright (c) 2016 New York University.\n\n
                    
                        
                    Permission is hereby granted, free of charge, to any non-commercial entity (\'Recipient\') obtaining a copy of this software and associated documentation files (the \'Software\'), to the Software solely for non-commercial research, including the rights to use, copy and modify the Software, subject to the following conditions\n
                    
                    1. The above copyright notice and this permission notice shall be included by Recipient in all copies or substantial portions of the Software.\n

                    2. THE SOFTWARE IS PROVIDED \'AS IS\', WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIESvOF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM,DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF ORIN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.\n
                    
                    3. In no event shall NYU be liable for direct, indirect, special, incidental or consequential damages in connection with the Software. Recipient will defend, indemnify and hold NYU harmless from any claims or liability resulting from the use of the Software by recipient.\n
                    
                    4. Neither anything contained herein nor the delivery of the Software to recipient shall be deemed to grant the Recipient any right or licenses under any patents or patent application owned by NYU.\n
                                            
                    5. The Software may only be used for non-commercial research and may not be used for clinical care.\n
                    
                    6. Any publication by Recipient of research involving the Software shall cite the references listed below.\n
                                                                
                    """)

    cmdline.set_author("Benjamin Ades-Aron (benjamin.ades-aron@nyulangone.org)")
    cmdline.set_synopsis("""Designer by default, with no optional arguments used:\n
                         
                        "designer <input> <output>" will not perform any preprocessing. Each preprocessing step must be chosen using the appropriate option. For example usage please see the Designer documentation at https://nyu-diffusionmri.github.io/docs/designer/examples/\n
                        
                        1. pre-check: concatenate all dwi series and make sure the all diffusion AP images and PA image have the same matrix dimensions/orientations. Ensure input parameters are reasonable, perform a check on diffusion gradient scheme.\n
 						
                        2. Denoising\n
						
                        3. Gibbs ringing correction\n
 						 						
                        4. EPI distortion and Motion Correction\n
 						
                        5. Normalization\n
                         						 						
                        """)

    cmdline.add_citation(
        "Veraart, J.; Novikov, D.S.; Christiaens, D.; Ades-aron, B.; Sijbers, J. & Fieremans, E. Denoising of diffusion MRI using random matrix theory. NeuroImage, 2016, 142, 394-406, doi: 10.1016/j.neuroimage.2016.08.016",
        is_external=True,
    )
    cmdline.add_citation(
        "Veraart, J.; Fieremans, E. & Novikov, D.S. Diffusion MRI noise mapping using random matrix theory. Magn. Res. Med., 2016, 76(5), 1582-1593, doi:10.1002/mrm.26059",
        is_external=True,
    )
    cmdline.add_citation(
        "Kellner, E., et al., Gibbs-Ringing Artifact Removal Based on Local Subvoxel-Shifts. Magnetic Resonance in Medicine, 2016. 76(5): p. 1574-1581.",
        is_external=True,
    )
    cmdline.add_citation(
        "Koay, C.G. and P.J. Basser, Analytically exact correction scheme for signal extraction from noisy magnitude MR signals. Journal of Magnetic Resonance, 2006. 179(2): p. 317-322.",
        is_external=True,
    )
    cmdline.add_citation(
        "Andersson, J. L. & Sotiropoulos, S. N. An integrated approach to correction for off-resonance effects and subject movement in diffusion MR imaging. NeuroImage, 2015, 125, 1063-1078",
        is_external=True,
    )
    cmdline.add_citation(
        "Smith, S. M.; Jenkinson, M.; Woolrich, M. W.; Beckmann, C. F.; Behrens, T. E.; Johansen-Berg, H.; Bannister, P. R.; De Luca, M.; Drobnjak, I.; Flitney, D. E.; Niazy, R. K.; Saunders, J.; Vickers, J.; Zhang, Y.; De Stefano, N.; Brady, J. M. & Matthews, P. M. Advances in functional and structural MR image analysis and implementation as FSL. NeuroImage, 2004, 23, S208-S219",
        is_external=True,
    )
    cmdline.add_citation(
        "Skare, S. & Bammer, R. Jacobian weighting of distortion corrected EPI data. Proceedings of the International Society for Magnetic Resonance in Medicine, 2010, 5063",
        is_external=True,
    )
    cmdline.add_citation(
        "Andersson, J. L.; Skare, S. & Ashburner, J. How to correct susceptibility distortions in spin-echo echo-planar images: application to diffusion tensor imaging. NeuroImage, 2003, 20, 870-888",
        is_external=True,
    )
    cmdline.add_citation(
        "Zhang, Y.; Brady, M. & Smith, S. Segmentation of brain MR images through a hidden Markov random field model and the expectation-maximization algorithm. IEEE Transactions on Medical Imaging, 2001, 20, 45-57",
        is_external=True,
    )
    cmdline.add_citation(
        "Smith, S. M.; Jenkinson, M.; Woolrich, M. W.; Beckmann, C. F.; Behrens, T. E.; Johansen-Berg, H.; Bannister P. R.; De Luca, M.; Drobnjak, I.; Flitney, D. E.; Niazy, R. K.; Saunders, J.; Vickers, J.; Zhang, Y.; DeStefano, N.; Brady, J. M. & Matthews, P. M. Advances in functional and structural MR image analysis and implementation as FSL. NeuroImage, 2004,23, S208-S219",
        is_external=True,
    )

    cmdline.add_argument(
        "input",
        help="The input DWI series. For multiple input series, separate file names with commas (i.e. dwi1.nii,dwi2.nii,...)",
    )
    cmdline.add_argument("output", help="The output basename")

    options = cmdline.add_argument_group("Other options for the DESIGNER script")
    options.add_argument(
        "-degibbs",
        action="store_true",
        help="Perform (RPG) Gibbs artifact correction. Must include PF factor with -pf (e.g. 6/8, 7/8) and PF dimension -dim (1, 2 or 3 for i, j  or k respectively).",
    )
    options.add_argument(
        "-b1correct",
        action="store_true",
        help="Include a bias correction step in dwi preprocessing",
        default=False,
    )
    options.add_argument(
        "-normalize",
        action="store_true",
        help="normalize the dwi volume to median b0 CSF intensity of 1000 (useful for multiple dwi acquisitions)",
        default=False,
    )
    options.add_argument(
        "-mask",
        action="store_true",
        help="compute a brain mask prior to tensor fitting to strip skull and improve efficiency",
    )
    options.add_argument(
        "-skullstrip_backend",
        choices=["bet", "synthstrip"],
        default="bet",
        help="Backend used for every brain extraction step in the pipeline (both internal "
        "eddy/topup masks and, if -mask is set, the final output mask) - applies "
        'regardless of whether -mask is passed. "bet" (default) uses FSL\'s bet; '
        '"synthstrip" uses FreeSurfer\'s mri_synthstrip.',
    )
    options.add_argument(
        "-echo_time",
        metavar=("<TE1,TE2,...>"),
        help="specify the echo time used in the acquisition (comma separated list the same length as number of inputs)",
    )
    options.add_argument(
        "-bshape",
        metavar=("<beta1,beta2,...>"),
        help="specify the b-shape used in the acquisition (comma separated list the same length as number of inputs)",
    )
    options.add_argument(
        "-pre_align",
        action="store_true",
        help="rigidly align each input series to correct for large motion between series",
    )
    options.add_argument(
        "-ants_motion_correction",
        action="store_true",
        help="perform rigid motion correction using ANTs (useful for cases where eddy breaks down)",
    )
    options.add_argument(
        "-pe_dir",
        metavar=("<phase encoding direction>"),
        help="Specify the phase encoding direction of the input series (required if using the eddy option). Can be a signed axis number (e.g. -0, 1, +2), an axis designator (e.g. RL, PA, IS), or NIfTI axis codes (e.g. i-, j, k)",
    )
    options.add_argument(
        "-pf", metavar=("<PF factor>"), help="Specify the partial fourier factor (e.g. 7/8, 6/8)"
    )
    options.add_argument(
        "-datatype",
        metavar=("<spec>"),
        help='If using the "-processing_only" option, you can specify the output datatype. Valid options are float32, float32le, float32be, float64, float64le, float64be, int64, uint64, int64le, uint64le, int64be, uint64be, int32, uint32, int32le, uint32le, int32be, uint32be, int16, uint16, int16le, uint16le, int16be, uint16be, cfloat32, cfloat32le, cfloat32be, cfloat64, cfloat64le, cfloat64be, int8, uint8, bit',
    )
    options.add_argument(
        "-fslbvec",
        metavar=("<bvecs>"),
        help="specify bvec path if path is different from the path to the dwi or the file has an unusual extension",
    )
    options.add_argument(
        "-fslbval",
        metavar=("<bvals>"),
        help="specify bval path if path is different from the path to the dwi or the file has an unusual extension",
    )
    options.add_argument(
        "-bids",
        metavar=("<bids1,bids2,...>"),
        help="specify bids.json path if path is different from the path to the dwi or the file has an unusual extension",
    )
    options.add_argument(
        "-n_cores",
        type=int,
        metavar=("<ncores>"),
        help="specify the number of cores to use in parallel tasks, by default designer will use available cores - 2",
        default=-3,
    )
    options.add_argument(
        "-bzero_threshold",
        type=float,
        metavar=("<threshold>"),
        help='b-value (s/mm^2) at or below which a volume is treated as b=0 when extracting b=0 reference volumes for eddy/topup. Useful for scanners that use a small nonzero nominal "b=0" (e.g. 10 or 15) instead of exactly 0. Default matches MRtrix3\'s own default of 10.0.',
        default=10.0,
    )

    mp_options = cmdline.add_argument_group("Options for specifying denoising parameters")
    mp_options.add_argument("-patch2self", action="store_true", help="Perform patch2self")
    mp_options.add_argument("-denoise", action="store_true", help="Perform MPPCA")
    mp_options.add_argument(
        "-shrinkage",
        metavar=("<shrink>"),
        help='specify shrinkage type for MPPCA. Options are "threshold" or "frob"',
        default="threshold",
    )
    mp_options.add_argument(
        "-algorithm",
        metavar=("<alg>"),
        help='specify MP algorithm. Options are "veraart","(cordero-grande)","jespersen"',
        default="cordero-grande",
    )
    mp_options.add_argument(
        "-extent", metavar=("<size>"), help="MPPCA Denoising extent. Default is 5,5,5"
    )
    mp_options.add_argument(
        "-phase",
        metavar=("<image>"),
        help="Diffusion phases - for performing denoising on complex data. This option should not be used alongside rician bias correction since denoising complex data reduces the noise floor.",
        default=None,
    )
    mp_options.add_argument(
        "-adaptive_patch", action="store_true", help="Run MPPCA with adaptive patching"
    )
    mp_options.add_argument(
        "-adaptive_patch_length",
        metavar=("<len>"),
        help="Size of the adaptive patch for MPPCA denoising. Default is 80% of the kernel size",
    )

    rpe_options = cmdline.add_argument_group(
        "Options for eddy and to specify the acquisition phase-encoding design"
    )
    rpe_options.add_argument(
        "-eddy",
        action="store_true",
        help="run fsl eddy (note that if you choose this command you must also choose a phase encoding option",
    )
    rpe_options.add_argument(
        "-eddy_device",
        choices=["auto", "cpu", "cuda"],
        default="auto",
        help='device used to run fsl eddy. "auto" (default) calls FSL\'s eddy wrapper, which uses '
        "eddy_cuda when a compatible GPU is detected and falls back to eddy_cpu otherwise. "
        '"cpu" forces eddy_cpu. "cuda" forces eddy_cuda and fails if no usable CUDA build/GPU is found '
        '(an "eddy_cuda" soft-link in PATH takes precedence over the binaries in $FSLDIR/bin).',
    )
    rpe_options.add_argument(
        "-eddy_fakeb",
        metavar=("<factor1,factor2,..."),
        help="specify how b-values of the input series should be scaled, for use with variable TE or b-shape data. Supported with -rpe_pair or -rpe_none (not -rpe_all).",
        default=None,
    )
    rpe_options.add_argument(
        "-rpe_none",
        action="store_true",
        help="Specify that no reversed phase-encoding image data is being provided; eddy will perform eddy current and motion correction only",
    )
    rpe_options.add_argument(
        "-rpe_pair",
        metavar=("<reverse PE b=0 image>"),
        help="Specify the reverse phase encoding image",
    )
    rpe_options.add_argument(
        "-rpe_all",
        metavar=("<reverse PE dwi volume>"),
        help="Specify that ALL DWIs have been acquired with opposing phase-encoding; this information will be used to perform a recombination of image volumes (each pair of volumes with the same b-vector but different phase encoding directions will be combined together into a single volume). The argument to this option is the set of volumes with reverse phase encoding but the same b-vectors as the input image",
    )
    rpe_options.add_argument(
        "-rpe_header",
        action="store_true",
        help="Specify that the phase-encoding information can be found in the image header(s), and that this is the information that the script should use",
    )
    rpe_options.add_argument(
        "-rpe_te",
        type=echo_time_seconds,
        metavar=("<echo time (s or ms)>"),
        help="Echo time of the -rpe_pair image, in s (e.g. 0.062) or ms (e.g. 62). Only needed when "
        "the input series have different echo times and the -rpe_pair image has no .json sidecar "
        "with EchoTime; takes priority over the sidecar if both are given. topup pairs the reverse-PE "
        "b0 with a b0 from an input series at this echo time.",
    )
    rpe_options.add_argument(
        "-eddy_quad_output",
        metavar=("<path>"),
        help="path to a not yet existing directory you want to save eddy_quad output to",
    )
    rpe_options.add_argument("-eddy_quad_off", action="store_true", help="skip eddy_quad")
    cmdline.flag_mutually_exclusive_options(["rpe_none", "rpe_pair", "rpe_all", "rpe_header"])

    gnc_options = cmdline.add_argument_group("Options for gradient nonlinearity correction")
    gnc_options.add_argument(
        "-gnc_grad_coeff",
        metavar=("<coeff file>"),
        help="Path to scanner gradient coefficient file for gradient nonlinearity "
        "correction (spatial unwarping, backend chosen via -gnc_backend). Providing "
        "this enables the step and also produces a native gradient Jacobian "
        "tagged with its backend, written to the scratch directory as gnc_graddev.nii.gz "
        "(use -nocleanup to keep it), for use with designer2/tmi.py's -gnc option. "
        "Currently only supported with -eddy combined with -rpe_pair or -rpe_none "
        "(not -rpe_all, -rpe_header, -pre_align, or "
        "-ants_motion_correction). Skipped if the BIDS sidecar(s) report "
        "NonlinearGradientCorrection=true; errors if the DWI and RPE sidecars disagree.",
    )
    gnc_options.add_argument(
        "-gnc_backend",
        choices=["gradunwarp", "tortoise"],
        default="tortoise",
        help="Backend used to compute the gradient nonlinearity correction warp and L "
        'tensor. "tortoise" (default) uses TORTOISE\'s '
        'CreateGradientNonlinearityBMatrix; "gradunwarp" uses gradient_unwarp.py '
        "plus FSL's calc_grad_perc_dev. Both produce an equivalent corrected "
        "warp and L tensor.",
    )
    gnc_options.add_argument(
        "-gnc_scanner",
        choices=["siemens", "ge"],
        default="siemens",
        help="Scanner vendor. Passed through to gradient_unwarp for -gnc_backend "
        "gradunwarp; mapped to TORTOISE's GE/non-GE --isGE flag for -gnc_backend "
        "tortoise.",
    )

    etc_options = cmdline.add_argument_group("Other options")
    etc_options.add_argument(
        "-set_seed",
        action="store_true",
        help="set random seed and make eddy deterministic",
        default=False,
    )


def execute():  # pylint: disable=unused-variable
    import os
    import random
    from pathlib import Path

    import numpy as np
    import pandas as pd
    from mrtrix3 import MRtrixError, app, fsl, image, run  # pylint: disable=no-name-in-module, import-outside-toplevel

    rpe_mode = None
    if app.ARGS.eddy:
        try:
            rpe_mode = resolve_rpe_mode(
                app.ARGS.rpe_pair, app.ARGS.rpe_none, app.ARGS.rpe_all, app.ARGS.rpe_header
            )
        except ValueError as err:
            raise MRtrixError(str(err)) from err
        if rpe_mode is RpeMode.ALL and app.ARGS.eddy_fakeb is not None:
            raise MRtrixError(
                "-eddy_fakeb is not supported with -rpe_all; use -rpe_pair or -rpe_none"
            )

    if app.ARGS.set_seed:
        seed = 42
        np.random.seed(seed)
        random.seed(seed)

    # create a temporary directory to store processing files
    app.make_scratch_dir()

    # if a non-default b=0 threshold was requested, point every MRtrix3
    # subprocess at a config file that overrides BZeroThreshold (the
    # standard -config option only applies to the process it's passed to,
    # not to subprocesses spawned via run.command()). run.command() reads
    # the subprocess environment from run.shared.env, a dict snapshotted
    # from os.environ when mrtrix3.run was first imported (well before this
    # point) - mutating os.environ here would have no effect on it, so the
    # dict itself must be updated directly.
    if app.ARGS.bzero_threshold != 10.0:
        bzero_config_path = os.path.join(app.SCRATCH_DIR, "designer_mrtrix.conf")
        with open(bzero_config_path, "w") as bzero_config_file:
            bzero_config_file.write(f"BZeroThreshold: {app.ARGS.bzero_threshold}\n")
        run.shared.env["MRTRIX_CONFIGFILE"] = bzero_config_path

    # grab the fsl suffix stored in $FSLOUTPUTTYPLE
    fsl_suffix = fsl.suffix()

    # create dict containing metadata from either user input args or bids .json sidecars
    dwi_metadata = get_input_info(app.ARGS.input, app.ARGS.fslbval, app.ARGS.fslbvec, app.ARGS.bids)

    # if rpe_pair is selected then get metadata for the rpe_data
    rpe_json = None
    if getattr(app.ARGS, "rpe_pair", None):
        # resolve to absolute now - run_gnc_precorrection() re-reads
        # app.ARGS.rpe_pair later, after app.goto_scratch_dir() has already
        # changed the cwd.
        app.ARGS.rpe_pair = str(Path(app.ARGS.rpe_pair).resolve())
        rpe_path = app.ARGS.rpe_pair
        # Strip off .gz if present, then .nii
        if rpe_path.endswith(".nii.gz"):
            base = rpe_path[:-7]  # remove .nii.gz
        elif rpe_path.endswith(".nii"):
            base = rpe_path[:-4]  # remove .nii
        else:
            base, _ = os.path.splitext(rpe_path)

        rpe_bval = base + ".bval"
        rpe_bvec = base + ".bvec"
        rpe_json = base + ".json"

        get_input_info(rpe_path, rpe_bval, rpe_bvec, rpe_json)

        # -rpe_pair takes b=0 volumes only; a same-name .bval, if present, must agree
        if os.path.exists(rpe_bval):
            rpe_bvals = np.loadtxt(rpe_bval, ndmin=1)
            if np.any(rpe_bvals > app.ARGS.bzero_threshold):
                raise MRtrixError(
                    f"-rpe_pair takes b=0 volumes only, but {rpe_bval} has b-values above "
                    f"{app.ARGS.bzero_threshold:g}; extract the b=0 volumes first (e.g. dwiextract -bzero)"
                )
        else:
            rpe_size = image.Header(rpe_path).size()
            if len(rpe_size) == 4 and rpe_size[3] > 1:
                app.console(
                    f"-rpe_pair image has {rpe_size[3]} volumes and no {rpe_bval}; treating all as b=0"
                )

    # skip a requested gradient nonlinearity correction if the BIDS sidecars of
    # the inputs it would warp report it was already applied on the scanner
    gnc_enabled = False
    gnc_grad_coeff = None
    if app.ARGS.gnc_grad_coeff:
        # resolve to absolute and strip any scanner header now, before
        # app.goto_scratch_dir() changes the cwd - run_gnc_precorrection() is
        # only called later, well after that cwd change. Kept in a local
        # rather than written back to app.ARGS.gnc_grad_coeff, since that
        # should keep reflecting what the user actually passed in.
        gnc_grad_coeff = str(Path(app.ARGS.gnc_grad_coeff).resolve())
        # accept either the raw scanner export (with its '#' header comments)
        # or an already-stripped file - the GNC backends only understand the latter
        gnc_grad_coeff = strip_coeff_header(gnc_grad_coeff, app.SCRATCH_DIR)
        gnc_sidecars = list(dwi_metadata["bidslist"])
        if app.ARGS.eddy and rpe_json:
            gnc_sidecars.append(rpe_json)
        gnc_enabled = resolve_gnc_request(gnc_sidecars)

    if gnc_enabled and app.ARGS.eddy:
        gnc_unsupported = (
            app.ARGS.rpe_all
            or app.ARGS.rpe_header
            or app.ARGS.pre_align
            or app.ARGS.ants_motion_correction
        )
        if gnc_unsupported or not (app.ARGS.rpe_pair or app.ARGS.rpe_none):
            raise MRtrixError(
                "-gnc_grad_coeff currently only supports -eddy combined "
                "with -rpe_pair or -rpe_none (no -rpe_all, -rpe_header, "
                "-pre_align, or -ants_motion_correction)."
            )

    # convert input data to .mif format and concatenate
    convert_input_data(dwi_metadata)

    # topup's forward b0 must come from a series at the -rpe_pair echo time (any series
    # with a single TE). dwi_metadata["TE"] is set by convert_input_data(); resolved
    # here, before any processing, so a bad -rpe_te fails early
    b0pe_series = None
    if rpe_mode is RpeMode.PAIR:
        te_per_series_s = [te_to_seconds(te) for te in dwi_metadata["TE"]]
        # -rpe_te is already in seconds (echo_time_seconds)
        cli_te_s, sidecar_te_s = app.ARGS.rpe_te, read_sidecar_echo_time(rpe_json)
        for msg in rpe_te_warnings(te_per_series_s, cli_te_s, sidecar_te_s):
            app.warn(msg)
        rpe_te_s = resolve_rpe_te(cli_te_s, sidecar_te_s)
        try:
            b0pe_series = resolve_b0pe_series(te_per_series_s, rpe_te_s)
        except ValueError as err:
            raise MRtrixError(str(err)) from err

    # get a table of b-shells, echo times, and b-shapes
    shell_table = create_shell_table(dwi_metadata)
    shell_rows = ["b-value", "b-shape", "n volumes", "echo time"]
    shell_df = pd.DataFrame(data=shell_table, index=shell_rows)
    print("input DWI data has properties:")
    print(shell_df)

    outpath = Path(app.ARGS.output)
    abs_outpath = outpath.resolve()
    abs_outpath.parent.mkdir(parents=True, exist_ok=True)
    if abs_outpath.suffix == "":
        abs_outpath = abs_outpath.with_suffix(".nii")

    app.goto_scratch_dir()

    # begin pipeline

    # denoising
    if app.ARGS.denoise:
        phasepath = "phase.nii" if app.ARGS.phase else None

        # by default perform mppca denoising with optional phase denoising for complex data
        run_mppca(app.ARGS.extent, phasepath, app.ARGS.shrinkage, app.ARGS.algorithm, dwi_metadata)

    # patch2self can be run either in addition or alternatively to mppca
    if app.ARGS.patch2self:
        run_patch2self()

    # Always run degibbs on main input if --degibbs is set
    if getattr(app.ARGS, "degibbs", False):
        run_degibbs_flexible(
            "working.mif",
            dwi_metadata["pf"],
            dwi_metadata["pe_dir"],
            dwi_metadata["stride"],
            output_prefix="working",
        )

    # gradient nonlinearity correction (spatial unwarping) - must run before any
    # other spatial transform (pre_align/ants_motion_correction/eddy) so its warp
    # can later be composed with eddy's per-volume displacement field
    gnc_rpe_pair = None
    if gnc_enabled:
        assert (
            gnc_grad_coeff is not None
        )  # gnc_enabled can only be set inside the -gnc_grad_coeff branch above
        gnc_rpe_pair = run_gnc_precorrection(dwi_metadata, gnc_grad_coeff)

    # rigid alignment of b0s from separate input series
    if app.ARGS.pre_align:
        run_pre_align(dwi_metadata)

    # rigid alignment of each dwi volume to the prior volume
    if app.ARGS.ants_motion_correction:
        run_ants_moco(dwi_metadata)

    # eddy current, succeptibility, motion correction
    if app.ARGS.eddy:
        assert rpe_mode is not None  # resolved at the top of execute() whenever -eddy is given
        # the GNC-corrected rpe_pair if GNC ran; app.ARGS.rpe_pair itself is never modified
        run_eddy(
            dwi_metadata,
            rpe_mode,
            rpe_pair=gnc_rpe_pair or app.ARGS.rpe_pair,
            b0pe_series=b0pe_series,
            gnc_enabled=gnc_enabled,
        )

    # if app.ARGS.denoise_after_eddy:
    #     run_sigma_denoiser(dwi_metadata)

    # b1 bias correction and b0 normalization - added by omnia (enable)
    if app.ARGS.b1correct:
        run_b1correct(dwi_metadata)

    # generate a final brainmask
    if app.ARGS.mask or app.ARGS.normalize:
        create_brainmask(fsl_suffix, dwi_metadata, app.ARGS.skullstrip_backend)

    # Forced after b1 correction - added by omnia (enable)
    # normalize separate input series (voxelwise) such that b0 images are properly scaled
    if app.ARGS.normalize or app.ARGS.b1correct:
        if app.ARGS.b1correct:
            print("running b0 normalization because -b1correct was requested.")
        run_normalization(dwi_metadata)

    run.command(
        "mrinfo -export_grad_fsl dwi_designer.bvec dwi_designer.bval working.mif", show=False
    )

    orig_stride = dwi_metadata["stride"]
    run.command(
        "mrconvert -force -stride %s -datatype float32le working.mif dwi_designer.nii"
        % (orig_stride),
        show=False,
    )

    dir_path = abs_outpath.parent
    out_name = abs_outpath.stem

    if app.ARGS.datatype:
        run.command(
            'mrconvert -force -stride %s -datatype %s -export_grad_fsl "%s" "%s" %s "%s"'
            % (
                orig_stride,
                app.ARGS.datatype,
                dir_path / f"{out_name}.bvec",
                dir_path / f"{out_name}.bval",
                "working.mif",
                abs_outpath,
            )
        )
    else:
        run.command(
            'mrconvert -force -stride %s -export_grad_fsl "%s" "%s" %s "%s"'
            % (
                orig_stride,
                dir_path / f"{out_name}.bvec",
                dir_path / f"{out_name}.bval",
                "working.mif",
                abs_outpath,
            )
        )

    bshapes = dwi_metadata["bshape_per_volume"]
    tes = dwi_metadata["echo_time_per_volume"]
    if len(set(bshapes)) > 1:
        np.savetxt(dir_path / f"{out_name}.bshape", bshapes, fmt="%s", delimiter=" ", newline=" ")

    if len(set(tes)) > 1:
        np.savetxt(dir_path / f"{out_name}.echotime", tes, fmt="%s", delimiter=" ", newline=" ")

    # eddy_quad
    if app.ARGS.eddy:
        run_eddy_quad()


def main():
    import mrtrix3

    mrtrix3.execute()  # pylint: disable=no-member


if __name__ == "__main__":
    main()
