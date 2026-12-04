#!/usr/bin/env python3
import os
import logging
import json
import numpy as np
from logging import StreamHandler, FileHandler

from lib.designer_input_utils import (
    get_input_info,
    convert_input_data,
    create_shell_table,
    assert_inputs,
)
from lib.designer_fit_wrappers import (
    refit_or_smooth,
    save_params,
    db0restore_slope,
    akc_out,
    replace_outlier_tensors,
)
from lib.io import load_mrtrix
from mrtrix3 import run, path

# List of keys to exclude from logs
EXCLUDED_KEYS = {
    "msg",
    "levelname",
    "levelno",
    "exc_info",
    "exc_text",
    "stack_info",
    "created",
    "msecs",
    "relativeCreated",
    "thread",
    "threadName",
    "processName",
    "process",
    "args",
}


def _propagate_restored_b0(smi_dwi, restored_dwi, restored_bvals, source_volume_indices):
    """Copy restored b=0 volumes into the full DWI array used by SMI.

    Parameters
    ----------
    smi_dwi : ndarray
        Full DWI array that will be passed to SMI (modified in place).
    restored_dwi : ndarray
        DWI subset after b=0 restoration.
    restored_bvals : ndarray
        b-values corresponding to the last axis of ``restored_dwi``.
    source_volume_indices : ndarray
        Indices mapping each volume in ``restored_dwi`` to ``smi_dwi``.

    Only b=0 volumes are copied; all non-b=0 SMI input volumes are preserved.
    """
    source_volume_indices = np.asarray(source_volume_indices, dtype=int)
    restored_bvals = np.asarray(restored_bvals)
    if restored_dwi.shape[-1] != source_volume_indices.size:
        raise ValueError(
            "Cannot propagate restored b=0 data to SMI: restored DWI has "
            f"{restored_dwi.shape[-1]} volumes but source index map has "
            f"{source_volume_indices.size}."
        )
    b0_local_indices = np.flatnonzero(restored_bvals < 0.01)
    if b0_local_indices.size:
        target_indices = source_volume_indices[b0_local_indices]
        smi_dwi[..., target_indices] = restored_dwi[..., b0_local_indices]
    return smi_dwi


def _apply_db0restore(method, outlier_locations, dwi, bval, kernel, percentile, fa, md, n_cores):
    """Dispatch to the selected b=0 restoration method"""
    if method == "slope":
        return db0restore_slope(
            outlier_locations,
            dwi,
            bval,
            kernel,
            percentile,
            fa,
            md,
            mask=None,
            n_cores=n_cores,
            return_slope_maps=False,
        )

    raise ValueError(f"Unknown db0 restoration method: {method!r}")


def _ensure_spatial_map_3d(data, spatial_shape, name="map"):
    """
    Ensure a spatial map has the same 3D shape as the DWI spatial dimensions.

    Preserves singleton spatial dimensions, e.g. converts (128, 128)
    to (128, 128, 1) when the DWI shape is (128, 128, 1, N).
    """
    data = np.asarray(data)

    if data.shape == spatial_shape:
        return data

    singleton_axes = [axis for axis, size in enumerate(spatial_shape) if size == 1]

    expected_shape = tuple(size for size in spatial_shape if size != 1)

    if data.ndim == len(spatial_shape) - len(singleton_axes) and data.shape == expected_shape:
        for axis in singleton_axes:
            data = np.expand_dims(data, axis=axis)

    if data.shape != spatial_shape:
        raise ValueError(
            f"{name} shape {data.shape} does not match DWI spatial shape {spatial_shape}"
        )

    return data


def ensure_spatial_3d(arr, spatial_shape, name):
    arr = np.asarray(arr)

    if arr.shape == spatial_shape:
        return arr

    # Restore the singleton Z dimension for single-slice data.
    if (
        arr.ndim == 2
        and len(spatial_shape) == 3
        and spatial_shape[2] == 1
        and arr.shape == spatial_shape[:2]
    ):
        arr = arr[:, :, np.newaxis]

    if arr.shape != spatial_shape:
        raise ValueError(
            f"{name} shape {arr.shape} does not match expected spatial shape {spatial_shape}"
        )
    return arr


# Set up logging in JSON format
class JsonFormatter(logging.Formatter):
    def format(self, record):
        log_record = {
            "level": record.levelname,
            "time": self.formatTime(record, self.datefmt),
            "message": record.getMessage(),
            "name": record.name,
            "pathname": record.pathname,
            "lineno": record.lineno,
        }
        log_record.update(
            {
                key: value
                for key, value in record.__dict__.items()
                if key not in EXCLUDED_KEYS and key not in log_record
            }
        )
        return json.dumps(log_record)


# Simple Formatter for StreamHandler (console output)
class SimpleFormatter(logging.Formatter):
    def format(self, record):
        if (
            (record.levelname == "WARNING")
            or (record.levelname == "ERROR")
            or (record.levelname == "CRITICAL")
        ):
            log_message = f"{record.levelname} - {record.getMessage()}"
        else:
            log_message = f"... {record.getMessage()}"
        extra_info = {
            key: value
            for key, value in record.__dict__.items()
            if key not in EXCLUDED_KEYS
            and key
            not in [
                "levelname",
                "message",
                "name",
                "pathname",
                "lineno",
                "levelno",
                "exc_info",
                "exc_text",
                "args",
                "msg",
                "filename",
                "module",
                "funcName",
            ]
        }
        if extra_info:
            log_message += f" | {extra_info}"
        return log_message


def setup_logging(output_dir):
    stream_handler = StreamHandler()
    stream_handler.setFormatter(SimpleFormatter())

    # FileHandler to write logs to a JSON file
    file_handler = FileHandler(f"{output_dir}/execution_log.json")
    file_handler.setFormatter(JsonFormatter())

    logger = logging.getLogger(__name__)
    logger.setLevel(logging.INFO)
    logger.addHandler(stream_handler)
    logger.addHandler(file_handler)

    return logger


def shell_counts(b):
    # {b-value (ms/um^2, rounded to 3 decimals): number of volumes}, JSON-serializable
    import numpy as np

    shells, counts = np.unique(np.round(b, 3), return_counts=True)
    return dict(zip(shells.tolist(), counts.tolist()))


def usage(cmdline):  # pylint: disable=unused-variable
    from mrtrix3 import app  # pylint: disable=no-name-in-module, import-outside-toplevel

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
    cmdline.set_synopsis("""1. pre-check: concatenate all dwi series and make sure the all diffusion AP images and PA image have the same matrix dimensions/orientations \n 
 						
                        2. Run fitting: Available options include DTI (TMI will look for b0 and b1000 images by default.\n
                            DKI (constrained fitting is available using the -fit_constraints option).\n
                            W-DKI (DKI parameters using the W definition instead of K).\n
                            WMTI (using dipy implimentation from Rafael Henriques).\n
                            SMI (From Santiago Coelho).\n
                        
                        """)

    cmdline.add_citation(
        "Veraart, J.; Novikov, D.S.; Christiaens, D.; Ades-aron, B.; Sijbers, J. & Fieremans, E. Denoising of diffusion MRI using random matrix theory. NeuroImage, 2016, 142, 394-406, doi: 10.1016/j.neuroimage.2016.08.016",
        is_external=True,
    )

    cmdline.add_argument(
        "input",
        help="The input DWI series. For multiple input series, separate file names with commas (i.e. dwi1.nii,dwi2.nii,...)",
    )
    cmdline.add_argument(
        "output",
        help="The output directory (includes diffusion parameters, kurtosis parameters and processed dwi) unless option -processing_only is used, in which case this is the output basename",
    )

    options = cmdline.add_argument_group("Other options for the TMI script")
    options.add_argument(
        "-mask", metavar=("<path>"), help="path to mask previously computed by designer script"
    )
    options.add_argument(
        "-datatype",
        metavar=("<spec>"),
        help="Valid options are float32, float32le, float32be, float64, float64le, float64be, int64, uint64, int64le, uint64le, int64be, uint64be, int32, uint32, int32le, uint32le, int32be, uint32be, int16, uint16, int16le, uint16le, int16be, uint16be, cfloat32, cfloat32le, cfloat32be, cfloat64, cfloat64le, cfloat64be, int8, uint8, bit",
    )
    options.add_argument(
        "-fslbvec",
        metavar=("<bvecs>"),
        help="specify bvec path if path is different from the path to the dwi or the file has an unusual extention",
    )
    options.add_argument(
        "-fslbval",
        metavar=("<bvals>"),
        help="specify bval path if path is different from the path to the dwi or the file has an unusual extention",
    )
    options.add_argument(
        "-bids",
        metavar=("<bids>"),
        help="specify bids.json path if path is different from the path to the dwi or the file has an unusual extention",
    )
    options.add_argument(
        "-n_cores",
        type=int,
        metavar=("<ncores>"),
        help="specify the number of cores to use in parallel tasts, by default designer will use available cores - 2",
        default=-3,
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
        "-dt",
        metavar=("<dt>"),
        help="specify your own dt to fit (JC added for fitting RobustDKI dt output)",
    )

    dki_options = cmdline.add_argument_group("tensor options for the TMI script")
    dki_options.add_argument(
        "-DKI", action="store_true", help="Include DKI parameters in output folder (mk,ak,rk)"
    )
    dki_options.add_argument(
        "-DTI",
        action="store_true",
        help="Include DTI parameters in output folder (md,ad,rd,fa,eigenvalues, eigenvectors",
    )
    dki_options.add_argument(
        "-WDKI",
        action="store_true",
        help="output the kurtosis tensor with W cumulant rather than K",
    )
    dki_options.add_argument(
        "-akc_outliers", action="store_true", help="brute force K tensor outlier rejection"
    )
    dki_options.add_argument(
        "-fit_constraints",
        metavar=("<string>"),
        help="constrain the WLLS fit (default 0,0,0); ignored by -RicianExp",
    )
    dki_options.add_argument(
        "-fit_smoothing", metavar=("<percentile>"), help="NLM smoothing on wlls fit"
    )
    dki_options.add_argument(
        "-polyreg", action="store_true", help="polynomial regression based DKI estimation"
    )
    dki_options.add_argument(
        "-maxb", metavar=("<bmax>"), help="maximum b-value for DKI fitting, default=3."
    )
    dki_options.add_argument(
        "-maxb_dti", metavar=("<bmax>"), help="maximum b-value for DTI fitting, default=1.5."
    )

    # =======================================tmi d-b0restore======================================
    dki_options.add_argument(
        "-akc_lowerlim", metavar=("<akc_lowerlim>"), help="akc lower threshold, default=0"
    )
    dki_options.add_argument(
        "-akc_lowerlim_conservative",
        metavar=("<onservative_akc_lowerlim>"),
        help="akc lower threshold after first iteration, default=-2",
    )
    dki_options.add_argument(
        "-akc_upperlim", metavar=("<akc_upperlim>"), help="akc upper threshold, default=10"
    )
    dki_options.add_argument(
        "-db0restore", action="store_true", help="d-b0restore dki outlier correction"
    )
    dki_options.add_argument(
        "-kernel",
        metavar=("<kernel_size>"),
        help="kernel/patch size for d-b0restore correction (patch for neighboring voxels), default=5",
    )
    dki_options.add_argument(
        "-percentile", metavar=("<percentile>"), help="percentile of patch to include, default=10"
    )
    dki_options.add_argument(
        "-thresh_criteria",
        metavar=("<criteria>"),
        help="outlier percent improvement iteration threshold, default: 0.05",
    )
    # =======================================tmi d-b0restore======================================

    smi_options = cmdline.add_argument_group("spherical harmonic and SMI options")
    smi_options.add_argument(
        "-SH",
        action="store_true",
        help="Fit spherical harmonics and save S0.nii, S2.nii, ..., through -lmaxSH, without SMI model fitting. Each file contains one volume per shell; SH_shells.json identifies the volumes. Default estimator: LLS.",
    )
    smi_options.add_argument(
        "-SMI",
        action="store_true",
        help="Perform estimation of SMI (standard model of Diffusion in White Matter). Please use in conjunction with the -bshape, -echo_time, -sigma, and -compartments options.",
    )
    smi_options.add_argument(
        "-compartments",
        metavar=("<compartments>"),
        help="SMI compartments (IAS, EAS, and FW), default=IAS,EAS",
    )
    options.add_argument(
        "-RicianExp",
        action="store_true",
        help="Fit the expected Rician magnitude for DTI/DKI/WDKI/SH/SMI, initialized from absolute-value corrected LLS for tensors and max-zero corrected LLS for SH/SMI. Fits are unconstrained by default; -nonNeg optionally constrains SH/SMI signals. Tensor fits ignore -fit_constraints and AKC replacement. Requires -sigma. Overrides either clipping flag. Tensor b0 restoration, smoothing, polyreg and external -dt are not yet supported.",
    )
    options.add_argument(
        "-RicianClipMax",
        action="store_true",
        help="Correct DTI/DKI/WDKI/SH/SMI using sqrt(max(0, M^2-sigma^2)). Tensor fitting settings are retained; SH/SMI use ordinary corrected LLS. Requires -sigma. Choose either -RicianClipMax or -RicianClipAbs; -RicianExp takes precedence.",
    )
    options.add_argument(
        "-RicianClipAbs",
        action="store_true",
        help="Correct DTI/DKI/WDKI/SH/SMI using sqrt(abs(M^2-sigma^2)). Tensor fitting settings are retained; SH/SMI use ordinary corrected LLS. Requires -sigma. Choose either -RicianClipMax or -RicianClipAbs; -RicianExp takes precedence.",
    )
    smi_options.add_argument(
        "-nonNeg",
        action="store_true",
        help="Constrain the fitted SH signal to be nonnegative at acquired directions and on a dense sphere grid. Requires -RicianExp with -SH or -SMI; does not constrain tensors. Default: no SH signal constraint.",
    )
    smi_options.add_argument(
        "-RicianSH_maxiter",
        type=int,
        metavar="N",
        help="Optional cumulative constrained-refinement iteration limit per voxel and shell. Requires -RicianExp -nonNeg with -SH or -SMI. Returns the best grid-feasible fit at the limit and saves diagnostic maps. Default: standard solver limits.",
    )
    options.add_argument(
        "-sigma",
        metavar=("<noisemap>"),
        help="path to noise map; required with -RicianExp, -RicianClipMax or -RicianClipAbs, optional for SMI parameter estimation",
    )
    smi_options.add_argument(
        "-lmaxSH",
        metavar="<orders>",
        help="With -SH: a common even SH fitting/output order (0,2,4,...) or comma-separated orders for every shell, sorted by b-value, b-shape, then echo time, including b=0. Default: automatic per shell. Applies to all SH estimators.",
    )
    smi_options.add_argument(
        "-lmax",
        metavar=("<lmax>"),
        help="With -SMI: one invariant order for polynomial regression (0,2,4,6), retaining automatic SH fitting orders. For standalone SH fitting orders use -SH -lmaxSH instead.",
    )
    smi_options.add_argument(
        "-load_prior", metavar=("<prior>"), help="user input training prior for SMI fit"
    )
    smi_options.add_argument(
        "-select_prior",
        metavar=("<prior>"),
        help="user wants to specified a training prior for SMI fit (options: SMI_Gaussian_noFWPrior.mat, SMI_Gaussian_wFWPrior.mat, SMI_Uniform_noFWPrior.mat, SMI_Uniform_wFWPrior.mat)",
    )
    smi_options.add_argument(
        "-smi_fw_thres",
        metavar=(""),
        type=float,
        default=0.2,
        help="Free-water threshold used by the SMI two-step free-water fit. Only used when FW is included in -compartments. Default=0.2.",
    )

    # enabling the use of bmat - this only supports LTE
    options.add_argument(
        "-bmat",
        metavar=("<bmat>"),
        help="Path to .bmat text file (6xN): rows/entries are [Bxx,Bxy,Bxz,Byy,Byz,Bzz] per DWI column. "
        "Use scanner-frame components. If provided, overrides bval/bvec in the input header.",
    )

    # GNC correction for linear tensor encoding
    options.add_argument(
        "-gnc",
        metavar="<field>",
        help="Gradient nonlinearity field on the DWI grid. Supply a TORTOISE or gradunwarp/FSL "
        "graddev NIfTI (9 entries per voxel or 3x3). TMI computes Bcorr = L B L^T in scanner axes.",
    )
    options.add_argument(
        "-gnc_format",
        choices=["tortoise", "gradunwarp", "scanner"],
        help="Convention of the -gnc input. For an untagged NIfTI, choose a format on positive-determinant grids. Negative-determinant grids default to gradunwarp. "
        "Use tortoise for a TORTOISE graddev, gradunwarp for a full Jacobian in FSL axes, or scanner "
        "for a preconverted coil tensor. An explicit choice overrides the header tag. MIF defaults to scanner.",
    )

    # wmti_options = cmdline.add_argument_group('tensor options for the TMI script')
    # wmti_options.add_argument('-WMTI', action='store_true', help='Include WMTI parameters in output folder (awf,ias_params,eas_params)')


logger = None


def _load_sigma_map(filename, reference, spatial_shape, rician=False):
    """Load the shared SH/SMI noise input and check Rician image geometry."""
    from mrtrix3 import MRtrixError

    if not filename:
        return None
    filename = path.from_user(filename)
    if not filename.endswith(".mif"):
        run.command("mrconvert %s sigma.mif -force" % filename, show=False)
        filename = "sigma.mif"
    sigma_image = load_mrtrix(filename)
    sigma = sigma_image.data
    if rician:
        if not np.allclose(
            sigma_image.vox[:3], reference.vox[:3], rtol=1e-5, atol=1e-5
        ) or not np.allclose(sigma_image.transform, reference.transform, rtol=1e-5, atol=1e-4):
            raise MRtrixError("Rician correction sigma map must be aligned to the DWI grid")
        sigma = _ensure_spatial_map_3d(sigma, spatial_shape, name="sigma")
    return sigma


def _save_rician_diagnostics(images, reference, outdir, maxiter, shells):
    """Save optional solver diagnostics using the same geometry as the maps."""
    from lib.designer_fit_wrappers import save_params

    save_params(images, reference, model=None, outdir=outdir)
    summary = dict(
        constrained_maxiter=maxiter, shells=shells, counts_are_before_rank_one_processing=True
    )
    for name in ("RicianSH_early_stop", "RicianSH_nonconverged"):
        summary[name] = np.count_nonzero(images[name], axis=(0, 1, 2)).tolist()
    summary["maximum_constrained_iterations"] = np.max(
        images["RicianSH_iterations"], axis=(0, 1, 2)
    ).tolist()
    with open(os.path.join(outdir, "RicianSH_diagnostics.json"), "w") as stream:
        json.dump(summary, stream, indent=2)


def _save_tensor_rician_diagnostics(fitter, mask, reference, outdir, model, fit_logger):
    """Preserve solver status rather than silently replacing unconverged fits."""
    diagnostics = fitter.rician_diagnostics
    images = {}
    for key in (
        "status",
        "nfev",
        "cost",
        "initial_cost",
        "retried",
        "nonconverged",
        "nonpositive_D",
        "signal_underflow",
    ):
        volume = np.zeros(mask.shape, dtype=float)
        volume[mask] = diagnostics[key]
        images["RicianExp_" + key] = volume
    save_params(images, reference, model=model, outdir=outdir)
    summary = dict(
        estimator="RicianExp",
        constraints="none",
        initialization="ordinary LLS on sqrt(max(0, M^2-sigma^2))",
        original_sigma_used_for_mean=True,
        initial_max_nfev=200,
        retry_max_nfev=1000,
        nfev_includes_retries=True,
        voxels=int(mask.sum()),
        nonconverged=int(diagnostics["nonconverged"].sum()),
        retried=int(diagnostics["retried"].sum()),
        nonpositive_D=int(diagnostics["nonpositive_D"].sum()),
        status_codes={
            0: "evaluation limit",
            1: "gradient tolerance",
            2: "cost tolerance",
            3: "step tolerance",
            4: "cost and step tolerances",
        },
    )
    with open(os.path.join(outdir, f"RicianExp_diagnostics_{model}.json"), "w") as stream:
        json.dump(summary, stream, indent=2)
    if summary["nonconverged"]:
        fit_logger.warning(
            "RicianExp %s: %d fits did not converge; retained and flagged in diagnostic maps.",
            model,
            summary["nonconverged"],
        )


def execute():  # pylint: disable=unused-variable
    from mrtrix3 import app, path, run, MRtrixError  # pylint: disable=no-name-in-module, import-outside-toplevel
    import lib.tensor as tensor
    import numpy as np
    import pandas as pd
    from lib.mpunits import vectorize

    if app.ARGS.SH and app.ARGS.SMI:
        raise MRtrixError("Select either -SH for invariants only or -SMI for model fitting")
    if app.ARGS.SH and app.ARGS.lmax is not None:
        raise MRtrixError("-lmax is reserved for SMI regression; use -lmaxSH for SH fitting orders")
    if app.ARGS.lmaxSH is not None and not app.ARGS.SH:
        raise MRtrixError(
            "-lmaxSH requires -SH; -SMI uses -lmax for its "
            "regression order and retains automatic SH fitting orders"
        )
    sh_lmax = None
    if app.ARGS.lmaxSH is not None:
        try:
            orders = [int(value) for value in app.ARGS.lmaxSH.split(",")]
        except ValueError:
            raise MRtrixError(
                "-lmaxSH must be a nonnegative even integer or "
                "comma-separated nonnegative even integers"
            )
        if any(order < 0 or order % 2 for order in orders):
            raise MRtrixError(
                "-lmaxSH must be a nonnegative even integer or "
                "comma-separated nonnegative even integers"
            )
        sh_lmax = orders[0] if len(orders) == 1 else orders
    if app.ARGS.SMI and app.ARGS.lmax is not None and "," in app.ARGS.lmax:
        raise MRtrixError(
            "-SMI -lmax accepts one invariant order and retains "
            "automatic SH fitting orders; per-shell orders use "
            "-SH -lmaxSH"
        )
    tensor_requested = app.ARGS.DTI or app.ARGS.DKI or app.ARGS.WDKI
    sh_requested = app.ARGS.SH or app.ARGS.SMI
    if app.ARGS.RicianClipMax and app.ARGS.RicianClipAbs:
        raise MRtrixError("Choose either -RicianClipMax or -RicianClipAbs, not both")
    clip_requested = app.ARGS.RicianClipMax or app.ARGS.RicianClipAbs
    clip_mode = "abs" if app.ARGS.RicianClipAbs else "maxzero"
    if app.ARGS.RicianExp and tensor_requested:
        for option in ("db0restore", "fit_smoothing", "polyreg", "dt"):
            if getattr(app.ARGS, option):
                raise MRtrixError(
                    f"-RicianExp tensor fitting does not yet support -{option}; "
                    "use -RicianClipMax or -RicianClipAbs with the existing tensor pipeline or omit that option"
                )
    rician_correction = app.ARGS.RicianExp or clip_requested
    sh_estimator = (
        "RicianExp"
        if app.ARGS.RicianExp
        else "RicianClipAbs"
        if app.ARGS.RicianClipAbs
        else "RicianClipMax"
        if app.ARGS.RicianClipMax
        else "LLS"
    )
    sh_description = (
        "Rician expectation NLS"
        if app.ARGS.RicianExp
        else f"clipped corrected LLS ({clip_mode})"
        if clip_requested
        else "linear least squares"
    )
    if app.ARGS.nonNeg:
        if not app.ARGS.RicianExp or not sh_requested:
            raise MRtrixError("-nonNeg requires -RicianExp with -SH or -SMI")
        sh_description += " with nonnegative signal constraints"
    if rician_correction and not (tensor_requested or sh_requested):
        raise MRtrixError(f"-{sh_estimator} requires -DTI, -DKI, -WDKI, -SH or -SMI")
    if rician_correction:
        if not app.ARGS.sigma:
            raise MRtrixError(f"-{sh_estimator} requires an explicit noise map via -sigma")
    if app.ARGS.RicianSH_maxiter is not None:
        if not app.ARGS.nonNeg or not sh_requested or app.ARGS.RicianSH_maxiter < 1:
            raise MRtrixError(
                "-RicianSH_maxiter requires -RicianExp -nonNeg with -SH/-SMI and a positive integer"
            )
    if app.ARGS.gnc_format and not app.ARGS.gnc:
        raise MRtrixError("-gnc_format requires -gnc <field>")

    outdir = path.from_user(app.ARGS.output, True)
    if outdir[0] == "'" and outdir[-1] == "'":
        outdir = outdir.replace("'", "")
    if not os.path.exists(outdir):
        os.makedirs(outdir)

    logger = setup_logging(outdir)
    logger.info(f"Output directory created: {outdir}")

    logger.info("Starting execution...")
    if app.ARGS.RicianExp and clip_requested:
        logger.info(
            "-RicianExp overrides the clipping flag for every selected model; initialization uses absolute-value corrected LLS for tensors and max-zero corrected LLS for SH/SMI."
        )
    if app.ARGS.RicianExp and tensor_requested:
        if app.ARGS.fit_constraints or app.ARGS.akc_outliers:
            logger.warning(
                "-RicianExp tensor fitting is unconstrained: ignoring -fit_constraints and -akc_outliers."
            )
        app.ARGS.fit_constraints = None
        app.ARGS.akc_outliers = False

    app.make_scratch_dir()

    dwi_metadata = get_input_info(app.ARGS.input, app.ARGS.fslbval, app.ARGS.fslbvec, app.ARGS.bids)
    logger.info("Input information obtained.", extra={"dwi_metadata": dwi_metadata})

    # assert_inputs(dwi_metadata, None, None)
    convert_input_data(dwi_metadata)
    logger.info("Input data converted successfully.")

    shell_table = create_shell_table(dwi_metadata)
    shell_rows = ["b-value", "b-shape", "n volumes", "echo time"]
    shell_df = pd.DataFrame(data=shell_table, index=shell_rows)

    print("input DWI data has properties:")
    print(shell_df)

    app.goto_scratch_dir()

    mif = load_mrtrix("dwi.mif")
    # Image.load mutates its transform array; keep the DWI geometry independent
    # of subsequently loaded spatial maps (including sigma).
    mif.transform = mif.transform.copy()
    dwi = mif.data
    # Denoising can leave signed residuals around the retained Rician mean.
    # Folding them changes that mean; expectation fitting uses observations as supplied.
    if not app.ARGS.RicianExp:
        dwi = abs(dwi)
    # grad_mif = mif.grad
    # bval = grad_mif[:,3]
    # bvec = grad_mif[:,:3].T

    L_field = None
    if app.ARGS.gnc:
        from lib.gnc.graddev import load_gnc_field

        L_field = load_gnc_field(path.from_user(app.ARGS.gnc, False), mif, app.ARGS.gnc_format)

    if app.ARGS.bmat:
        grad = None  # will be filled from bmat
        app.console(
            f"Using B-matrix from {app.ARGS.bmat} (ignoring header bval/bvec) - bmat must use the same scanner axes as the .mif gradient table"
        )
    else:
        grad_mif = mif.grad
        bval = grad_mif[:, 3]
        bvec = grad_mif[:, :3].T
        app.console("Using gradient table from DWI header")
        logger.info(
            "Loaded bvec and bval data.", extra={"bvec_shape": bvec.shape, "bval_shape": bval.shape}
        )

    # grad = np.column_stack((bvec, bval))

    # Optional override from -bmat
    if app.ARGS.bmat:
        bmat = np.loadtxt(path.from_user(app.ARGS.bmat), dtype=float)

        # Accept either (6,N) or (N,6)
        if bmat.shape[0] == 6:
            B6 = bmat
        elif bmat.shape[1] == 6:
            B6 = bmat.T
        else:
            raise MRtrixError(f"-bmat must be 6xN or Nx6, got {bmat.shape}")

        N = dwi.shape[-1]
        if B6.shape[1] != N:
            raise MRtrixError(f"-bmat has {B6.shape[1]} volumes but DWI has {N}")

        # Convert B6 -> (bvec,bval) via principal eigenpair of B (LTE assumption)
        bvec = np.zeros((3, N), dtype=float)
        bval = np.zeros((N,), dtype=float)

        for i in range(N):
            Bxx, Bxy, Bxz, Byy, Byz, Bzz = B6[:, i]
            B = np.array([[Bxx, Bxy, Bxz], [Bxy, Byy, Byz], [Bxz, Byz, Bzz]], dtype=float)

            # b0: all ~0
            if np.allclose(B, 0, atol=0, rtol=0):
                continue

            w, v = np.linalg.eigh(B)
            idx = np.argmax(w)
            lam = w[idx]
            if lam < 0:
                # if numerical noise causes slightly negative, clamp
                lam = 0.0
            g = v[:, idx]
            ng = np.linalg.norm(g)
            if ng > 0:
                g = g / ng
            else:
                g[:] = 0

            bval[i] = lam
            bvec[:, i] = g

    order = np.floor(np.log(abs(np.max(bval) + 1)) / np.log(10))
    if order >= 2:
        bval = bval / 1000
        logger.info(
            "bval converted normalized to ms/um^2.", extra={"bval": list(set(np.round(bval, 2)))}
        )

    if bvec is None or bval is None:
        raise MRtrixError("Gradient components were not initialized")

    # Rebuild grad table used downstream (N,4)
    # NOTE: your tensor.py will re-normalize bvec rows anyway, but keep consistent.
    grad = np.column_stack([bvec.T, bval])

    logger.info("Gradient table created.", extra={"grad_shape": grad.shape})

    if app.ARGS.mask:
        if not path.from_user(app.ARGS.mask).endswith(".mif"):
            run.command("mrconvert %s mask.mif -force" % path.from_user(app.ARGS.mask), show=False)
            mask = load_mrtrix("mask.mif").data
        else:
            mask = load_mrtrix(path.from_user(app.ARGS.mask)).data

    else:
        mask = np.ones(dwi.shape[:-1])
        logger.info(
            "No mask provided. Using default mask with all ones.", extra={"mask_shape": mask.shape}
        )
    mask = mask.astype(bool)

    # Ensure mask has exactly the same 3D spatial dimensions as DWI.
    spatial_shape = dwi.shape[:-1]

    if mask.shape != spatial_shape:
        missing_dims = len(spatial_shape) - mask.ndim

        if missing_dims > 0:
            singleton_axes = [axis for axis, size in enumerate(spatial_shape) if size == 1]

            if len(singleton_axes) == missing_dims:
                for axis in singleton_axes:
                    mask = np.expand_dims(mask, axis=axis)

    if mask.shape != spatial_shape:
        raise ValueError(
            f"Mask shape {mask.shape} does not match DWI spatial shape {spatial_shape}"
        )

    mask = mask.astype(bool)

    logger.info(
        "Spatial dimensions validated.", extra={"dwi_shape": dwi.shape, "mask_shape": mask.shape}
    )

    clip_sigma = None
    if rician_correction:
        from lib.rician_sh import clipped_magnitude

        clip_sigma = _load_sigma_map(app.ARGS.sigma, mif, mask.shape, rician=True)
        if not np.all(np.isfinite(clip_sigma[mask])) or np.any(clip_sigma[mask] < 0):
            raise MRtrixError(
                f"-{sh_estimator} sigma must be finite and nonnegative inside the mask"
            )
        if not np.all(np.isfinite(dwi[mask])):
            raise MRtrixError(f"-{sh_estimator} requires finite magnitude DWI inside the mask")
        if tensor_requested and not app.ARGS.RicianExp:
            formula = (
                "sqrt(abs(M^2-sigma^2))" if clip_mode == "abs" else "sqrt(max(0, M^2-sigma^2))"
            )
            logger.info(
                "DTI/DKI input correction: %s, including b0; existing tensor fit constraints are unchanged.",
                formula,
            )
        elif tensor_requested:
            logger.info(
                "DTI/DKI estimator: unconstrained Rician expectation NLS on original magnitudes, initialized from absolute-value corrected ordinary LLS."
            )

    # Tensor b0 restoration acts on already corrected measurements. Keep the
    # original acquisition for a separate corrected SH/SMI fit, avoiding a
    # second correction of restored b0 values. Uncorrected SMI keeps the
    # existing restored-b0 propagation below.
    sh_b0_indices = np.flatnonzero(bval < 0.01)
    sh_original_b0 = (
        dwi[..., sh_b0_indices].copy()
        if sh_requested and rician_correction and tensor_requested and app.ARGS.db0restore
        else None
    )
    if sh_original_b0 is not None:
        logger.info(
            "Corrected SH/SMI uses original DWI; b0 restoration applies to tensor fits only."
        )

    tensor_sigma = clip_sigma if app.ARGS.RicianExp else None
    clip_tensor = clip_sigma is not None and not app.ARGS.RicianExp

    if app.ARGS.fit_constraints:
        constraints = app.ARGS.fit_constraints
        if type(constraints) == str:
            constraints = constraints.split(",")
            constraints = [int(i) for i in constraints]
        else:
            raise MRtrixError("Constraints must be a 3 element comma separated string (i.e. 0,1,0)")
        logger.info("Fit constraints provided.", extra={"constraints": constraints})
    else:
        constraints = [0, 0, 0]
        logger.info(
            "No fit constraints provided. Using default constraints.",
            extra={"constraints": constraints},
        )

    if (len(set(dwi_metadata["bshape_per_volume"])) > 1) or (
        len(set(dwi_metadata["echo_time_per_volume"])) > 1
    ):
        multi_te_beta = True
        dwi_orig = dwi.copy()
        bval_orig = bval.copy()
        bvec_orig = bvec.copy()
        logger.info("Multi-TE or Multi-beta detected.", extra={"multi_te_beta": multi_te_beta})
    else:
        multi_te_beta = False

    if len(set(dwi_metadata["bshape_per_volume"])) > 1:
        if (app.ARGS.DTI) or (app.ARGS.DKI) or (app.ARGS.WDKI):
            logger.info("Variable b-shape detected, filtering for LTE volumes.")
            lte_idx = dwi_metadata["bshape_per_volume"] == 1
            if np.sum(lte_idx) < 6:
                logger.error(
                    "Not enough LTE measurements for DTI/DKI.", extra={"lte_count": np.sum(lte_idx)}
                )
                raise MRtrixError("Not enough LTE measurements for DTI/DKI")
            dwi = dwi_orig[:, :, :, lte_idx]
            bval = bval_orig[lte_idx]
            bvec = bvec_orig[:, lte_idx]
            logger.info(
                "Filtered DWI, bval, and bvec for LTE volumes.", extra={"dwi_shape": dwi.shape}
            )

    # moved outside DTI loop, to work with multi-TE max b as well
    if app.ARGS.maxb_dti:
        maxb_dti = float(app.ARGS.maxb_dti)
    else:
        maxb_dti = 1.5

    if len(set(dwi_metadata["echo_time_per_volume"])) == 1:
        logger.info("Single echo time detected.")

        if app.ARGS.DTI:
            from lib.mpunits import vectorize

            logger.info("Starting DTI fit...")
            logger.info("Setting b max for DTI...", extra={"max b": maxb_dti})

            dtishell = (bval <= 0.15) | ((bval > 0.5) & (bval <= maxb_dti))
            dwi_dti = dwi[:, :, :, dtishell]
            if clip_tensor:
                dwi_dti = clipped_magnitude(dwi_dti, clip_sigma[..., None], mode=clip_mode)
            bval_dti = bval[dtishell]
            logger.info(
                "DTI shells selected [shell: number of volumes].",
                extra={"dti_shells": shell_counts(bval_dti)},
            )
            bvec_dti = bvec[:, dtishell]
            grad_dti = np.hstack((bvec_dti.T, bval_dti[None, ...].T))
            dti = tensor.TensorFitting(grad_dti, int(app.ARGS.n_cores))
            # dt_dti, s0_dti, b_dti = dti.dti_fit(dwi_dti, mask)
            dt_dti, s0_dti, b_dti = dti.dti_fit(dwi_dti, mask, L=L_field, sigma=tensor_sigma)
            if tensor_sigma is not None:
                _save_tensor_rician_diagnostics(dti, mask, mif, outdir, "dti", logger)
            logger.info("DTI fit completed.", extra={"dt_dti_shape": dt_dti.shape})

            dt_ = {}
            dt_dti_ = vectorize(dt_dti, mask)

            # Ensure spatial dimensions are preserved for single-slice data
            if dt_dti_.ndim == 3:
                dt_dti_ = np.expand_dims(dt_dti_, axis=2)

            # convert to mrtrix convention
            dt_dti_ = dt_dti_[:, :, :, [0, 3, 5, 1, 2, 4]] / 1000

            dt_["dt"] = dt_dti_
            save_params(dt_, mif, model="dti", outdir=outdir)
            logger.info("DT saved.")

        if app.ARGS.DKI or app.ARGS.WDKI:
            from lib.mpunits import vectorize

            logger.info("Starting DKI fit...")

            if app.ARGS.maxb:
                maxb = float(app.ARGS.maxb)
                logger.info("Maximum b-value set.", extra={"maxb": maxb})
            else:
                maxb = 3.01

            dwi_dki = dwi[:, :, :, bval < maxb]
            if clip_tensor:
                dwi_dki = clipped_magnitude(dwi_dki, clip_sigma[..., None], mode=clip_mode)
            bvec_dki = bvec[:, bval < maxb]
            bval_dki = bval[bval < maxb]
            logger.info("DKI shells selected.", extra={"dki_shells": shell_counts(bval_dki)})
            bvec_dki_temp = bvec_dki[:, bval_dki > 0.1]
            ndir = np.shape(np.unique(bvec_dki_temp, axis=1))[1]

            if len(set(np.round(bval_dki, 2))) <= 2:
                logger.warning(
                    f"Fewer than 2 nonzero shells found for DKI fitting. Skipping DKI/WDKI.",
                    extra={"bval_dki": bval_dki.tolist()},
                )
                app.ARGS.DKI = False
                app.ARGS.WDKI = False
                app.ARGS.akc_outliers = False
            elif ndir < 21:
                logger.warning(
                    "Fewer than 21 unique directions detected for DKI fitting. Skipping DKI/WDKI."
                )
                app.ARGS.DKI = False
                app.ARGS.WDKI = False
                app.ARGS.akc_outliers = False
            else:
                if np.max(bval_dki) < 2:
                    logger.warning("Max b-value is <2 for DKI fitting.")

                grad_dki = np.hstack((bvec_dki.T, bval_dki[None, ...].T))
                dki = tensor.TensorFitting(grad_dki, int(app.ARGS.n_cores))
                # dt_dki, s0_dki, b_dki = dki.dki_fit(dwi_dki, mask, constraints=constraints)
                dt_dki, s0_dki, b_dki = dki.dki_fit(
                    dwi_dki, mask, constraints=constraints, L=L_field, sigma=tensor_sigma
                )
                if tensor_sigma is not None:
                    _save_tensor_rician_diagnostics(dki, mask, mif, outdir, "dki", logger)
                logger.info("DKI fit completed.", extra={"dt_dki_shape": dt_dki.shape})

                dt_ = {}
                dt_dki_ = vectorize(dt_dki, mask)

                # Ensure spatial dimensions are preserved for single-slice data
                if dt_dki_.ndim == 3:
                    dt_dki_ = np.expand_dims(dt_dki_, axis=2)

                # Convert tensor coefficients to MRtrix convention
                dt_dki_ = dt_dki_[..., [0, 3, 5, 1, 2, 4]] / 1000

                dt_["dt"] = dt_dki_
                save_params(dt_, mif, model="dki", outdir=outdir)
                logger.info("DKT saved.")

        if app.ARGS.polyreg:
            if app.ARGS.WDKI:
                dt_poly_dki = dki.train_rotated_bayes_fit(dwi_dki, dt_dki, s0_dki, b_dki, mask)
                logger.info(
                    "Polyreg WDKI fit completed.", extra={"dt_poly_dki_shape": dt_poly_dki.shape}
                )
            if app.ARGS.DTI:
                dt_poly_dti = dti.train_rotated_bayes_fit(
                    dwi_dti, dt_dti, s0_dti, b_dti, mask, True
                )
                logger.info(
                    "Polyreg DTI fit completed.", extra={"dt_poly_dti_shape": dt_poly_dti.shape}
                )

        # =======================================tmi d-b0restore======================================
        if app.ARGS.db0restore:
            from lib.mpunits import vectorize
            import scipy.io as sio

            # DETECTING OUTLIERS
            logger.info("Starting AKC outlier detection...")
            dwd = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
            mat = sio.loadmat(os.path.join(dwd, "constant", "dirs256.mat"))
            dir = mat["dirs"]
            # mat = sio.loadmat(os.path.join(dwd,'constant','dirs10000.mat'))
            # dir = mat['dir']

            if not app.ARGS.akc_lowerlim:
                akc_lowerlim = 0
            else:
                akc_lowerlim = int(app.ARGS.akc_lowerlim)

            if not app.ARGS.akc_upperlim:
                akc_upperlim = 10
            else:
                akc_upperlim = int(app.ARGS.akc_upperlim)

            if not (app.ARGS.DKI or app.ARGS.WDKI):
                logger.error("AKC Outlier detection must be accompanied by DKI option")
                raise MRtrixError("AKC Outlier detection must be accompanied by DKI option")
            else:
                akc_mask, akc_d = dki.outlierdetection(
                    dt_dki, mask, dir, akc_lowerlim, akc_upperlim
                )
                akc_mask_copy = akc_mask.copy()

            logger.info(
                "Outlier detection completed.", extra={"num_outliers": str(np.sum(akc_mask))}
            )

            outlier_mask = {}
            akc_mask_tmp = vectorize(akc_mask, mask)
            akc_mask_tmp = ensure_spatial_3d(akc_mask_tmp, mask.shape, "AKC mask")
            outlier_mask["akc"] = akc_mask_tmp
            save_params(outlier_mask, mif, model="dki", outdir=outdir)

            x = np.shape(mask)[0]
            y = np.shape(mask)[1]
            z = np.shape(mask)[2]
            akc_dirs = np.zeros((x, y, z, np.shape(akc_d)[0]))
            # print(np.shape(akc_d))
            for i in range(np.shape(akc_d)[0]):
                akc_dirs[:, :, :, i] = vectorize(akc_d[i, :], mask).reshape(
                    akc_dirs[:, :, :, i].shape
                )
                # akc_dirs[:,:,:,i]=vectorize(akc_d[i,:],mask)

            # ====================================================================================
            params_dki = dki.extract_parameters(
                dt_dki, b_dki, mask, extract_dti=True, extract_dki=True, fit_w=True
            )
            spatial_shape = dwi.shape[:3]
            rk = _ensure_spatial_map_3d(params_dki["rk"], spatial_shape, "RK")
            md = _ensure_spatial_map_3d(params_dki["md"], spatial_shape, "MD")
            fa = _ensure_spatial_map_3d(params_dki["fa"], spatial_shape, "FA")
            mk = _ensure_spatial_map_3d(params_dki["mk"], spatial_shape, "MK")

            rk_ = {}
            rk_["rk_0"] = rk
            save_params(rk_, mif, model="wdki", outdir=outdir)

            md_ = {}
            md_["md_0"] = md
            save_params(md_, mif, model="wdki", outdir=outdir)

            mk_ = {}
            mk_["mk_0"] = mk
            save_params(mk_, mif, model="wdki", outdir=outdir)

            # first akc outlier mask
            # print("============AKC mask============")
            outlier_inds = np.array(np.where(mask > 0))
            # n=np.shape(outlier_inds)[-1]
            dwi_norm = abs(dwi_dki) / np.amax(dwi_dki, axis=(0, 1, 2))
            akc_mask_new = akc_out(outlier_inds, akc_mask_tmp, akc_dirs, rk, md, fa, n_cores=-3)

            outlier_mask = {}
            akc_mask[akc_mask != 0] = 1
            akc_mask = vectorize(akc_mask, mask)
            akc_mask = ensure_spatial_3d(akc_mask, mask.shape, "AKC mask")
            akc_mask[akc_mask_new == 1] = 1
            outlier_mask["outlier_mask"] = akc_mask
            save_params(outlier_mask, mif, model="dki", outdir=outdir)
            akc_mask = akc_mask.astype(bool)
            noutlier0 = np.sum(akc_mask)

            # =======================================d-b0restore=======================================
            print("==============d-b0restore==============")
            if not app.ARGS.percentile:
                percentile = 10
            else:
                percentile = int(app.ARGS.percentile)

            if not app.ARGS.kernel:
                kernel = 5
            else:
                kernel = int(app.ARGS.kernel)

            # Restore b=0 using the current fitted diffusion tensor.
            restore_result = _apply_db0restore(
                "slope", akc_mask, dwi_dki, bval_dki, kernel, percentile, fa, md, app.ARGS.n_cores
            )
            dwi_new = restore_result

            dt_new, s0_new, b_dki = dki.dki_fit(dwi_new, akc_mask, L=L_field)
            dtishell = (bval_dki <= 0.1) | ((bval_dki > 0.5) & (bval_dki <= 1.5))

            x, y, z = np.where(akc_mask == 1)
            DT = vectorize(dt_dki, mask)
            # Ensure spatial dimensions are preserved for single-slice data
            if DT.ndim == 3:
                DT = np.expand_dims(DT, axis=2)
            DT[x, y, z, :] = dt_new.T
            dt_dki = vectorize(DT, mask)

            # Detect Outlier after first iteration of b0-restore
            print(
                "============Detect Outlier now with conservative outlier detection (AKC < -2)============"
            )
            if app.ARGS.akc_lowerlim_conservative:
                akc_lowerlim = int(app.ARGS.akc_lowerlim_conservative)
            else:
                akc_lowerlim = -2
            # akc-based outlier detection
            akc_mask, akc_d = dki.outlierdetection(dt_dki, mask, dir, akc_lowerlim, akc_upperlim)
            akc_mask_copy = akc_mask.copy()
            akc_mask = vectorize(akc_mask, mask)
            akc_mask = ensure_spatial_3d(akc_mask, mask.shape, "AKC mask")
            akc_mask_tmp = akc_mask

            # extract new rk, md, fa, mk
            params_dki = dki.extract_parameters(
                dt_dki, b_dki, mask, extract_dti=True, extract_dki=True, fit_w=True
            )
            spatial_shape = dwi.shape[:3]
            rk = _ensure_spatial_map_3d(params_dki["rk"], spatial_shape, "RK")
            md = _ensure_spatial_map_3d(params_dki["md"], spatial_shape, "MD")
            fa = _ensure_spatial_map_3d(params_dki["fa"], spatial_shape, "FA")
            mk = _ensure_spatial_map_3d(params_dki["mk"], spatial_shape, "MK")

            # rk_ = {}
            # rk_['rk_1'] = rk
            # save_params(rk_, mif, model='wdki', outdir=outdir)

            # md_ = {}
            # md_['md_1'] = md
            # save_params(md_, mif, model='wdki', outdir=outdir)

            # mk_ = {}
            # mk_['mk_1'] = mk
            # save_params(mk_, mif, model='wdki', outdir=outdir)

            # new akc outlier mask based on rk and md
            xx = np.shape(mask)[0]
            yy = np.shape(mask)[1]
            zz = np.shape(mask)[2]
            dwi_norm = abs(dwi_new) / np.amax(dwi_new, axis=(0, 1, 2))
            akc_dirs = np.zeros((xx, yy, zz, np.shape(akc_d)[0]))
            for i in range(np.shape(akc_d)[0]):
                akc_dirs[:, :, :, i] = vectorize(akc_d[i, :], mask).reshape(
                    akc_dirs[:, :, :, i].shape
                )
                # akc_dirs[:,:,:,i]=vectorize(akc_d[i,:],mask)
            akc_mask_new = akc_out(outlier_inds, akc_mask_tmp, akc_dirs, rk, md, fa, n_cores=-3)
            akc_mask[akc_mask != 0] = 1
            akc_mask[akc_mask_new == 1] = 1
            # akc_dirs_mask= np.repeat(np.reshape(akc_mask,(xx,yy,zz,1)),np.shape(akc_d)[0],axis=3)
            akc_mask = akc_mask.astype(bool)

            # # print('dir shape: {}'.format(np.shape(dir)))
            # # print('dir type: {}'.format(type(dir)))
            # # print('bvec shape: {}'.format(np.shape(np.reshape(bvec_dki,(-1,3)))))
            # _,akc_d_temp = dki.outlierdetection(dt_dki, mask, dir, akc_lowerlim,akc_upperlim)
            # akc_dirs_temp=np.zeros((xx,yy,zz,np.shape(akc_d_temp)[0]))
            # for i in range(np.shape(akc_d_temp)[0]):
            #     akc_dirs_temp[:,:,:,i]=vectorize(akc_d_temp[i,:],mask)
            # akc_dirs_mask[np.where(akc_dirs_mask>0) and np.where(akc_dirs_temp>1)]=0

            noutlier = np.sum(akc_mask)
            c = np.sum(akc_mask) + 1
            count = 0
            improve = np.round((noutlier0 - noutlier) / noutlier0, 3) if noutlier0 else 0.0
            print("Number of outliers: {}".format(np.sum(mask)))

            # ==========================iteration===========================
            if app.ARGS.thresh_criteria:
                thresh = float(app.ARGS.thresh_criteria)
            else:
                thresh = 0.05

            if improve > thresh:
                print(f"{improve} > {thresh}")

            while np.any(akc_mask):
                count = count + 1
                print("iteration {}".format(count))
                noutlier0 = np.sum(akc_mask)

                # iterate b0-restore
                print("Start correction {}".format(count))
                dwi_new = _apply_db0restore(
                    "slope",
                    akc_mask,
                    dwi_new,
                    bval_dki,
                    kernel,
                    percentile,
                    fa,
                    md,
                    app.ARGS.n_cores,
                )

                # detect new outliers
                dt_new, s0_new, b_dki = dki.dki_fit(dwi_new, akc_mask, L=L_field)
                x, y, z = np.where(akc_mask == 1)
                # DT = vectorize(dt_dki, mask)
                if DT.shape[:3] != mask.shape:
                    raise ValueError(
                        f"Tensor image shape {DT.shape} does not match mask "
                        f"spatial shape {mask.shape}"
                    )

                DT[x, y, z, :] = dt_new.T
                dt_dki = vectorize(DT, mask)

                print("detecting AKC outliers")
                akc_mask, akc_d = dki.outlierdetection(
                    dt_dki, mask, dir, akc_lowerlim, akc_upperlim
                )
                akc_mask_copy = akc_mask.copy()

                # akc mask
                dwi_norm = abs(dwi_new) / np.amax(dwi_new, axis=(0, 1, 2))
                akc_dirs = np.zeros((xx, yy, zz, np.shape(akc_d)[0]))
                for i in range(np.shape(akc_d)[0]):
                    akc_dirs[:, :, :, i] = vectorize(akc_d[i, :], mask).reshape(
                        akc_dirs[:, :, :, i].shape
                    )
                    # akc_dirs[:,:,:,i]=vectorize(akc_d[i,:],mask)
                akc_mask = vectorize(akc_mask, mask).astype(bool)
                akc_mask = ensure_spatial_3d(akc_mask, mask.shape, "AKC mask")
                akc_mask_tmp = akc_mask

                params_dki = dki.extract_parameters(
                    dt_dki, b_dki, mask, extract_dti=True, extract_dki=True, fit_w=True
                )
                spatial_shape = dwi.shape[:3]
                rk = _ensure_spatial_map_3d(params_dki["rk"], spatial_shape, "RK")
                md = _ensure_spatial_map_3d(params_dki["md"], spatial_shape, "MD")
                fa = _ensure_spatial_map_3d(params_dki["fa"], spatial_shape, "FA")
                mk = _ensure_spatial_map_3d(params_dki["mk"], spatial_shape, "MK")

                # rk_ = {}
                # rk_['rk_{}'.format(count+1)] = rk
                # save_params(rk_, mif, model='wdki', outdir=outdir)

                # md_ = {}
                # md_['md_{}'.format(count+1)] = md
                # save_params(md_, mif, model='wdki', outdir=outdir)

                # mk_ = {}
                # mk_['mk_{}'.format(count+1)] = mk
                # save_params(mk_, mif, model='wdki', outdir=outdir)

                print("detecting RK outliers")
                akc_mask_new = akc_out(outlier_inds, akc_mask_tmp, akc_dirs, rk, md, fa, n_cores=-3)
                akc_mask[akc_mask != 0] = 1
                akc_mask[akc_mask_new == 1] = 1
                akc_mask = akc_mask.astype(bool)
                noutlier = np.sum(akc_mask)
                improve = (noutlier0 - noutlier) / noutlier0
                print("nOutlier {}".format(np.sum(akc_mask)))
                # print('{} > {}'.format(improve, thresh))

                logger.info(
                    "Outlier correction iteration {}".format(count),
                    extra={"num_outliers": str(np.sum(akc_mask))},
                )
                if improve < thresh:
                    break
            # ==========================iteration===========================

            # Propagate corrected b=0 volumes into the full DWI array used by SMI.
            # In variable-b-shape data, DKI was fit only to LTE volumes, so map
            # those volumes back to their indices in the original acquisition.
            if multi_te_beta:
                smi_source = dwi_orig
                if len(set(dwi_metadata["bshape_per_volume"])) > 1:
                    source_dki_indices = np.flatnonzero(
                        (dwi_metadata["bshape_per_volume"] == 1) & (bval_orig < maxb)
                    )
                else:
                    source_dki_indices = np.flatnonzero(bval_orig < maxb)
            else:
                smi_source = dwi
                source_dki_indices = np.flatnonzero(bval < maxb)
            _propagate_restored_b0(smi_source, dwi_new, bval_dki, source_dki_indices)
            logger.info("Propagated restored b=0 volumes to the SMI input data (single-TE branch).")

            # save new b0
            newdwi = {}
            b0_idx = np.where(bval_dki < 0.01)[0]
            np.savetxt("{}/b0_indices.txt".format(outdir), b0_idx, fmt="%d")
            newdwi["b0"] = dwi_new[:, :, :, b0_idx]
            save_params(newdwi, mif, model="dki", outdir=outdir)

            # save new dt
            dt_ = {}
            # Convert tensor coefficients to MRtrix convention
            DT = DT[..., [0, 3, 5, 1, 2, 4]] / 1000
            dt_["dt"] = DT
            save_params(dt_, mif, model="dki_db0restore", outdir=outdir)
            logger.info("DKT with d-b0restore saved.")

            # save new outlier mask
            outlier_mask = {}
            akc_mask_copy[akc_mask_copy != 0] = 1
            akc_mask_copy = vectorize(akc_mask_copy, mask)

            # Preserve the singleton Z dimension
            akc_mask_copy = ensure_spatial_3d(akc_mask_copy, mask.shape, "AKC mask copy")
            akc_mask_new = ensure_spatial_3d(akc_mask_new, mask.shape, "New AKC mask")

            # Combine masks
            akc_mask_copy[akc_mask_new == 1] = 1

            outlier_mask["outliermask_final"] = akc_mask_copy
            save_params(outlier_mask, mif, model="dki", outdir=outdir)

            logger.info(
                "AKC outlier post-processing completed.",
                extra={"num_outliers": str(np.sum(akc_mask))},
            )
        else:
            akc_mask = np.zeros_like(mask)

        # =======================================tmi d-b0restore======================================

        if app.ARGS.akc_outliers:
            from lib.mpunits import vectorize
            import scipy.io as sio

            logger.info("Starting AKC outlier detection...")
            dwd = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
            # mat = sio.loadmat(os.path.join(dwd,'constant','dirs10000.mat'))
            mat = sio.loadmat(os.path.join(dwd, "constant", "dirs256.mat"))
            dir = mat["dirs"]

            if not (app.ARGS.DKI or app.ARGS.WDKI):
                logger.error("AKC Outlier detection must be accompanied by DKI option")
                raise MRtrixError("AKC Outlier detection must be accompanied by DKI option")
            else:
                if not app.ARGS.akc_lowerlim:
                    akc_lowerlim = 0
                else:
                    akc_lowerlim = int(app.ARGS.akc_lowerlim)

                if not app.ARGS.akc_upperlim:
                    akc_upperlim = 10
                else:
                    akc_upperlim = int(app.ARGS.akc_upperlim)
                akc_mask, akc_d = dki.outlierdetection(
                    dt_dki, mask, dir, akc_lowerlim, akc_upperlim
                )

            akc_mask = vectorize(akc_mask, mask).astype(bool)
            akc_mask = ensure_spatial_3d(akc_mask, mask.shape, "AKC mask")
            logger.info(
                "Outlier detection completed.", extra={"num_outliers": str(np.sum(akc_mask))}
            )

            if not app.ARGS.db0restore:
                dwi_new = dwi_dki.copy()

            dwi_new, dt_dki = replace_outlier_tensors(
                dki, dwi_new, dt_dki, mask, akc_mask, L=L_field
            )
            DT = vectorize(dt_dki, mask)
            # Ensure spatial dimensions are preserved for single-slice data
            if DT.ndim == 3:
                DT = np.expand_dims(DT, axis=2)

            if DT.shape[:3] != mask.shape:
                raise ValueError(
                    f"Tensor image shape {DT.shape} does not match mask spatial shape {mask.shape}"
                )
            dt_ = {}
            # Convert tensor coefficients to MRtrix convention
            DT = DT[..., [0, 3, 5, 1, 2, 4]] / 1000
            dt_["dt"] = DT
            save_params(dt_, mif, model="dki_akc", outdir=outdir)
            logger.info("DKT with AKC saved.")

            #             dt_dki = vectorize(DT, mask)
            akc_mask, akc_d = dki.outlierdetection(dt_dki, mask, dir, akc_lowerlim, akc_upperlim)
            akc_mask = vectorize(akc_mask, mask).astype(bool)
            akc_mask = ensure_spatial_3d(akc_mask, mask.shape, "AKC mask")
            logger.info(
                "AKC outlier post-processing completed.",
                extra={"num_outliers": str(np.sum(akc_mask))},
            )
        else:
            akc_mask = np.zeros_like(mask)

        if app.ARGS.fit_smoothing and app.ARGS.db0restore:
            logger.info("Starting AKC outlier detection...")
            dwd = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
            # mat = sio.loadmat(os.path.join(dwd,'constant','dirs10000.mat'))
            mat = sio.loadmat(os.path.join(dwd, "constant", "dirs256.mat"))
            dir = mat["dirs"]

            if not (app.ARGS.DKI or app.ARGS.WDKI):
                logger.error("AKC Outlier detection must be accompanied by DKI option")
                raise MRtrixError("AKC Outlier detection must be accompanied by DKI option")
            else:
                if not app.ARGS.akc_lowerlim:
                    akc_lowerlim = 0
                else:
                    akc_lowerlim = int(app.ARGS.akc_lowerlim)

                if not app.ARGS.akc_upperlim:
                    akc_upperlim = 10
                else:
                    akc_upperlim = int(app.ARGS.akc_upperlim)
                akc_mask, akc_d = dki.outlierdetection(
                    dt_dki, mask, dir, akc_lowerlim, akc_upperlim
                )
                akc_mask = vectorize(akc_mask, mask).astype(bool)
                akc_mask = ensure_spatial_3d(akc_mask, mask.shape, "AKC mask")

        if app.ARGS.fit_smoothing:
            logger.info("Starting tensor based smoothing...")
            if app.ARGS.DTI:
                dwi_new_dti = refit_or_smooth(
                    akc_mask, dwi_dti, mask=mask, smoothlevel=int(app.ARGS.fit_smoothing)
                )

                dt_dti, _, _ = dti.dti_fit(dwi_new_dti, mask, L=L_field)

                DT = vectorize(dt_dti, mask)
                # Ensure spatial dimensions are preserved for single-slice data
                if DT.ndim == 3:
                    DT = np.expand_dims(DT, axis=2)
                dt_ = {}
                # Convert tensor coefficients to MRtrix convention
                DT = DT[..., [0, 3, 5, 1, 2, 4]] / 1000
                dt_["dt"] = DT
                save_params(dt_, mif, model="dti_fitsmooth", outdir=outdir)
                logger.info("DT with fit smooth saved.")

                logger.info(
                    "DTI fit after smoothing completed.", extra={"dt_dti_shape": dt_dti.shape}
                )
            if app.ARGS.DKI or app.ARGS.WDKI:
                if app.ARGS.db0restore or app.ARGS.akc_outliers:
                    dwi_new = refit_or_smooth(
                        akc_mask, dwi_new, mask=mask, smoothlevel=int(app.ARGS.fit_smoothing)
                    )
                else:
                    dwi_new = refit_or_smooth(
                        akc_mask, dwi_dki, mask=mask, smoothlevel=int(app.ARGS.fit_smoothing)
                    )
                dt_dki, _, _ = dki.dki_fit(dwi_new, mask, L=L_field)

                DT = vectorize(dt_dki, mask)
                # Ensure spatial dimensions are preserved for single-slice data
                if DT.ndim == 3:
                    DT = np.expand_dims(DT, axis=2)

                if DT.shape[:3] != mask.shape:
                    raise ValueError(
                        f"Tensor image shape {DT.shape} does not match mask "
                        f"spatial shape {mask.shape}"
                    )
                dt_ = {}
                # Convert tensor coefficients to MRtrix convention
                DT = DT[..., [0, 3, 5, 1, 2, 4]] / 1000
                dt_["dt"] = DT
                save_params(dt_, mif, model="dki_fitsmooth", outdir=outdir)
                logger.info("DKT with fit smooth saved.")

                logger.info(
                    "DKI fit after smoothing completed.", extra={"dt_dki_shape": dt_dki.shape}
                )

        if app.ARGS.DTI or app.ARGS.DKI or app.ARGS.polyreg or app.ARGS.WDKI:
            rdwi = tensor.vectorize(dwi, mask)
            if clip_tensor:
                corrected_trace = clipped_magnitude(
                    rdwi, tensor.vectorize(clip_sigma, mask).reshape(1, -1), mode=clip_mode
                )
                if app.ARGS.db0restore and not multi_te_beta:
                    # Restoration has already copied b0 from the corrected
                    # tensor input into dwi. Do not correct those samples twice.
                    corrected_trace[bval < 0.01] = rdwi[bval < 0.01]
                rdwi = corrected_trace
            rdwi[~np.isfinite(rdwi)] = np.finfo(float).eps
            rdwi[rdwi <= 0] = np.finfo(float).eps
            B = np.round(grad[:, -1] * 1000)
            uB = np.unique(B)
            trace = np.zeros((rdwi.shape[1], uB.shape[0]))
            for ib in range(0, uB.shape[0]):
                t = np.where(B == uB[ib])[0]
                indices = np.where(t < rdwi.shape[0])
                t = t[indices]
                masked_data = np.ma.masked_where(rdwi[t, :] <= 0.1, rdwi[t, :])
                trace[:, ib] = np.exp(np.ma.mean(np.ma.log(masked_data), axis=0))
            trace = tensor.vectorize(trace.T, mask)
            params_trace = {"trace": trace}
            save_params(params_trace, mif, model="allshells", outdir=outdir)
            logger.info(
                "Trace parameters saved for all shells.", extra={"trace_shape": trace.shape}
            )

        if app.ARGS.DTI:
            logger.info("Extracting and saving DTI maps...")
            params_dti = dti.extract_parameters(
                dt_dti, b_dti, mask, extract_dti=True, extract_dki=False, fit_w=False
            )
            save_params(params_dti, mif, model="dti", outdir=outdir)
            logger.info("DTI maps saved.")

        if app.ARGS.DKI:
            if app.ARGS.dt:
                run.command("mrconvert %s dt.mif -force" % path.from_user(app.ARGS.dt), show=False)
                dt_dki = load_mrtrix("dt.mif").data
                dt_dki = vectorize(dt_dki, mask)

            logger.info("Extracting and saving DKI maps...")
            dt_dki = np.nan_to_num(dt_dki, nan=0.0, posinf=0, neginf=0)
            params_dki = dki.extract_parameters(
                dt_dki, b_dki, mask, extract_dti=True, extract_dki=True, fit_w=False
            )
            save_params(params_dki, mif, model="dki", outdir=outdir)
            logger.info("DKI maps saved.")

        if app.ARGS.polyreg:
            if app.ARGS.WDKI:
                logger.info("Extracting and saving polyreg WDKI maps...")
                params_dki_poly = dki.extract_parameters(
                    dt_poly_dki, b_dki, mask, extract_dti=True, extract_dki=True, fit_w=True
                )
                save_params(params_dki_poly, mif, model="wdki_poly", outdir=outdir)
                logger.info("Polyreg WDKI maps saved.")
            if app.ARGS.DTI:
                logger.info("Extracting and saving polyreg DTI maps...")
                params_dti_poly = dti.extract_parameters(
                    dt_poly_dti, b_dti, mask, extract_dti=True, extract_dki=False, fit_w=False
                )
                save_params(params_dti_poly, mif, model="dti_poly", outdir=outdir)
                logger.info("Polyreg DTI maps saved.")

        if app.ARGS.WDKI:
            logger.info("Extracting and saving WDKI maps...")
            params_dwi = dki.extract_parameters(
                dt_dki, b_dki, mask, extract_dti=True, extract_dki=True, fit_w=True
            )
            save_params(params_dwi, mif, model="wdki", outdir=outdir)
            logger.info("WDKI maps saved.")
    else:
        for te in set(dwi_metadata["echo_time_per_volume"]):
            logger.info(f"Processing echo time {te}...")

            te_idx = (dwi_metadata["echo_time_per_volume"] == te) & (
                dwi_metadata["bshape_per_volume"] == 1
            )
            dwi = dwi_orig[:, :, :, te_idx]
            bval_te = bval_orig[te_idx]
            bvec_te = bvec_orig[:, te_idx]

            if app.ARGS.DTI:
                if np.sum(te_idx) < 6:
                    logger.warning(
                        f"Fewer than 6 measurements found for TE={te}. Skipping DTI fit."
                    )
                    continue

                logger.info(f"Starting DTI fit for TE={te}...")
                logger.info(f"Setting b max for DTI for TE={te}...", extra={"max b": maxb_dti})
                dtishell = (bval_te <= 0.15) | ((bval_te > 0.5) & (bval_te <= maxb_dti))
                dwi_dti = dwi[:, :, :, dtishell]
                if clip_tensor:
                    dwi_dti = clipped_magnitude(dwi_dti, clip_sigma[..., None], mode=clip_mode)
                bval_dti = bval_te[dtishell]
                logger.info(
                    f"DTI shells selected for TE={te}.",
                    extra={"dti_shells": shell_counts(bval_dti)},
                )
                bvec_dti = bvec_te[:, dtishell]
                grad_dti = np.hstack((bvec_dti.T, bval_dti[None, ...].T))
                dti = tensor.TensorFitting(grad_dti, int(app.ARGS.n_cores))
                # dt_dti, s0_dti, b_dti = dti.dti_fit(dwi_dti, mask)
                dt_dti, s0_dti, b_dti = dti.dti_fit(dwi_dti, mask, L=L_field, sigma=tensor_sigma)
                if tensor_sigma is not None:
                    _save_tensor_rician_diagnostics(
                        dti, mask, mif, outdir, "dti_te" + str(te), logger
                    )
                logger.info(f"DTI fit completed for TE={te}.", extra={"dt_dti_shape": dt_dti.shape})

            if app.ARGS.DKI or app.ARGS.WDKI:
                if np.sum(te_idx) < 21:
                    logger.warning(
                        f"Fewer than 21 measurements found for TE={te}. Skipping DKI fit."
                    )
                    continue

                logger.info(f"Starting DKI fit for TE={te} with constraints = {constraints}...")

                if app.ARGS.maxb:
                    maxb = float(app.ARGS.maxb)
                    logger.info(f"Maximum b-value set to {maxb} for TE={te}.")
                else:
                    maxb = 3.01

                dwi_dki = dwi[:, :, :, bval_te < maxb]
                if clip_tensor:
                    dwi_dki = clipped_magnitude(dwi_dki, clip_sigma[..., None], mode=clip_mode)
                bvec_dki = bvec_te[:, bval_te < maxb]
                bval_dki = bval_te[bval_te < maxb]
                logger.info(
                    f"DKI shells selected for TE={te}.",
                    extra={"dki_shells": shell_counts(bval_dki)},
                )

                bvec_dki_temp = bvec_dki[:, bval_dki > 0.1]
                ndir = np.shape(np.unique(bvec_dki_temp, axis=1))[1]

                if len(set(np.round(bval_dki, 2))) <= 2:
                    logger.warning(
                        f"Fewer than 2 nonzero shells found for DKI fitting at TE={te}. Skipping DKI/WDKI.",
                        extra={"bval_dki": bval_dki.tolist()},
                    )
                    app.ARGS.DKI = False
                    app.ARGS.WDKI = False
                    app.ARGS.akc_outliers = False
                elif ndir < 21:
                    logger.warning(
                        "Fewer than 21 unique directions detected for DKI fitting. Skipping DKI/WDKI."
                    )
                    app.ARGS.DKI = False
                    app.ARGS.WDKI = False
                    app.ARGS.akc_outliers = False
                else:
                    if np.max(bval_dki) < 2:
                        logger.warning("Max b-value is <2 for DKI fitting.")

                    grad = np.hstack((bvec_dki.T, bval_dki[None, ...].T))
                    dki = tensor.TensorFitting(grad, int(app.ARGS.n_cores))
                    # dt_dki, s0_dki, b_dki = dki.dki_fit(dwi_dki, mask, constraints=constraints)
                    dt_dki, s0_dki, b_dki = dki.dki_fit(
                        dwi_dki, mask, constraints=constraints, L=L_field, sigma=tensor_sigma
                    )
                    if tensor_sigma is not None:
                        _save_tensor_rician_diagnostics(
                            dki, mask, mif, outdir, "dki_te" + str(te), logger
                        )
                    logger.info(
                        f"DKI fit completed for TE={te}.", extra={"dt_dki_shape": dt_dki.shape}
                    )

                if app.ARGS.polyreg:
                    if app.ARGS.WDKI:
                        dt_poly_dki = dki.train_rotated_bayes_fit(
                            dwi_dki, dt_dki, s0_dki, b_dki, mask
                        )
                        logger.info(
                            f"Polyreg WDKI fit completed for TE={te}.",
                            extra={"dt_poly_dki_shape": dt_poly_dki.shape},
                        )
                    if app.ARGS.DTI:
                        dt_poly_dti = dti.train_rotated_bayes_fit(
                            dwi_dti, dt_dti, s0_dti, b_dti, mask, True
                        )
                        logger.info(
                            f"Polyreg DTI fit completed for TE={te}.",
                            extra={"dt_poly_dti_shape": dt_poly_dti.shape},
                        )

                # =======================================tmi db0restore======================================
                if app.ARGS.db0restore:
                    from lib.mpunits import vectorize
                    import scipy.io as sio

                    # DETECTING OUTLIERS
                    logger.info("Starting AKC outlier detection...")
                    dwd = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
                    mat = sio.loadmat(os.path.join(dwd, "constant", "dirs256.mat"))
                    dir = mat["dirs"]
                    # mat = sio.loadmat(os.path.join(dwd,'constant','dirs10000.mat'))
                    # dir = mat['dir']

                    if not app.ARGS.akc_lowerlim:
                        akc_lowerlim = 0
                    else:
                        akc_lowerlim = int(app.ARGS.akc_lowerlim)

                    if not app.ARGS.akc_upperlim:
                        akc_upperlim = 10
                    else:
                        akc_upperlim = int(app.ARGS.akc_upperlim)

                    if not (app.ARGS.DKI or app.ARGS.WDKI):
                        logger.error("AKC Outlier detection must be accompanied by DKI option")
                        raise MRtrixError("AKC Outlier detection must be accompanied by DKI option")
                    else:
                        akc_mask, akc_d = dki.outlierdetection(
                            dt_dki, mask, dir, akc_lowerlim, akc_upperlim
                        )
                        akc_mask_copy = akc_mask.copy()

                    logger.info(
                        "Outlier detection completed.",
                        extra={"num_outliers": str(np.sum(akc_mask))},
                    )

                    outlier_mask = {}
                    akc_mask_tmp = vectorize(akc_mask, mask)
                    akc_mask_tmp = ensure_spatial_3d(akc_mask_tmp, mask.shape, "AKC mask")

                    outlier_mask["akc"] = akc_mask_tmp
                    save_params(outlier_mask, mif, model="dki", outdir=outdir)

                    x = np.shape(mask)[0]
                    y = np.shape(mask)[1]
                    z = np.shape(mask)[2]
                    akc_dirs = np.zeros((x, y, z, np.shape(akc_d)[0]))
                    # print(np.shape(akc_d))
                    for i in range(np.shape(akc_d)[0]):
                        akc_dirs[:, :, :, i] = vectorize(akc_d[i, :], mask).reshape(
                            akc_dirs[:, :, :, i].shape
                        )
                        # akc_dirs[:,:,:,i]=vectorize(akc_d[i,:],mask)

                    # ====================================================================================
                    params_dki = dki.extract_parameters(
                        dt_dki, b_dki, mask, extract_dti=True, extract_dki=True, fit_w=False
                    )
                    rk = _ensure_spatial_map_3d(params_dki["rk"], mask.shape, "RK")
                    md = _ensure_spatial_map_3d(params_dki["md"], mask.shape, "MD")
                    fa = _ensure_spatial_map_3d(params_dki["fa"], mask.shape, "FA")
                    mk = _ensure_spatial_map_3d(params_dki["mk"], mask.shape, "MK")
                    # first akc outlier mask
                    # print("============AKC mask============")
                    outlier_inds = np.array(np.where(mask > 0))
                    # n=np.shape(outlier_inds)[-1]
                    dwi_norm = abs(dwi_dki) / np.amax(dwi_dki, axis=(0, 1, 2))
                    akc_mask_new = akc_out(
                        outlier_inds, akc_mask_tmp, akc_dirs, rk, md, fa, n_cores=-3
                    )

                    outlier_mask = {}
                    akc_mask[akc_mask != 0] = 1
                    akc_mask = vectorize(akc_mask, mask)
                    akc_mask = ensure_spatial_3d(akc_mask, mask.shape, "AKC mask")
                    akc_mask[akc_mask_new == 1] = 1
                    outlier_mask["outlier_mask"] = akc_mask
                    save_params(outlier_mask, mif, model="dki", outdir=outdir)
                    akc_mask = akc_mask.astype(bool)
                    noutlier0 = np.sum(akc_mask)

                    # =======================================d-b0restore=======================================
                    print("==============d-b0restore==============")
                    if not app.ARGS.percentile:
                        percentile = 10
                    else:
                        percentile = int(app.ARGS.percentile)

                    if not app.ARGS.kernel:
                        kernel = 5
                    else:
                        kernel = int(app.ARGS.kernel)

                    # Restore b=0 for this echo time.
                    dwi_new = _apply_db0restore(
                        "slope",
                        akc_mask,
                        dwi_dki,
                        bval_dki,
                        kernel,
                        percentile,
                        fa,
                        md,
                        app.ARGS.n_cores,
                    )

                    dt_new, s0_new, b_dki = dki.dki_fit(dwi_new, akc_mask, L=L_field)
                    dtishell = (bval_dki <= 0.1) | ((bval_dki > 0.5) & (bval_dki <= 1.5))

                    x, y, z = np.where(akc_mask == 1)
                    DT = vectorize(dt_dki, mask)
                    # Ensure spatial dimensions are preserved for single-slice data
                    if DT.ndim == 3:
                        DT = np.expand_dims(DT, axis=2)

                    if DT.shape[:3] != mask.shape:
                        raise ValueError(
                            f"Tensor image shape {DT.shape} does not match mask "
                            f"spatial shape {mask.shape}"
                        )

                    DT[x, y, z, :] = dt_new.T
                    dt_dki = vectorize(DT, mask)

                    # Detect Outlier
                    print(
                        "============Detect Outlier now with conservative AKC outlier detection (AKC < -2)============"
                    )
                    akc_lowerlim = -2
                    akc_mask, akc_d = dki.outlierdetection(
                        dt_dki, mask, dir, akc_lowerlim, akc_upperlim
                    )
                    akc_mask_copy = akc_mask.copy()
                    akc_mask = vectorize(akc_mask, mask)
                    akc_mask = ensure_spatial_3d(akc_mask, mask.shape, "AKC mask")
                    akc_mask_tmp = akc_mask

                    # extract new rk, md, fa
                    params_dki = dki.extract_parameters(
                        dt_dki, b_dki, mask, extract_dti=True, extract_dki=True, fit_w=False
                    )
                    rk = _ensure_spatial_map_3d(params_dki["rk"], mask.shape, "RK")
                    md = _ensure_spatial_map_3d(params_dki["md"], mask.shape, "MD")
                    fa = _ensure_spatial_map_3d(params_dki["fa"], mask.shape, "FA")

                    # new akc outlier mask based on rk and md
                    xx = np.shape(mask)[0]
                    yy = np.shape(mask)[1]
                    zz = np.shape(mask)[2]
                    dwi_norm = abs(dwi_new) / np.amax(dwi_new, axis=(0, 1, 2))
                    akc_dirs = np.zeros((xx, yy, zz, np.shape(akc_d)[0]))
                    for i in range(np.shape(akc_d)[0]):
                        akc_dirs[:, :, :, i] = vectorize(akc_d[i, :], mask).reshape(
                            akc_dirs[:, :, :, i].shape
                        )
                        # akc_dirs[:,:,:,i]=vectorize(akc_d[i,:],mask)
                    akc_mask_new = akc_out(
                        outlier_inds, akc_mask_tmp, akc_dirs, rk, md, fa, n_cores=-3
                    )
                    akc_mask[akc_mask != 0] = 1
                    akc_mask[akc_mask_new == 1] = 1
                    akc_mask = akc_mask.astype(bool)

                    noutlier = np.sum(akc_mask)
                    c = np.sum(akc_mask) + 1
                    count = 0
                    improve = np.round((noutlier0 - noutlier) / noutlier0, 3) if noutlier0 else 0.0
                    print("Number of outliers: {}".format(np.sum(mask)))

                    # # ====================================iteration===================================
                    # iteration
                    if app.ARGS.thresh_criteria:
                        thresh = float(app.ARGS.thresh_criteria)
                    else:
                        thresh = 0.05

                    if improve > thresh:
                        print("{} > {}".format(improve, thresh))

                    while np.any(akc_mask):
                        count = count + 1
                        print("iteration {}".format(count))
                        noutlier0 = np.sum(akc_mask)

                        # iterate b0-restore
                        print("Start correction {}".format(count))
                        dwi_new = _apply_db0restore(
                            "slope",
                            akc_mask,
                            dwi_new,
                            bval_dki,
                            kernel,
                            percentile,
                            fa,
                            md,
                            app.ARGS.n_cores,
                        )

                        # detect new outliers
                        dt_new, s0_new, b_dki = dki.dki_fit(dwi_new, akc_mask, L=L_field)
                        x, y, z = np.where(akc_mask == 1)
                        # DT = vectorize(dt_dki, mask)
                        if DT.shape[:3] != mask.shape:
                            raise ValueError(
                                f"Tensor image shape {DT.shape} does not match mask "
                                f"spatial shape {mask.shape}"
                            )
                        DT[x, y, z, :] = dt_new.T
                        dt_dki = vectorize(DT, mask)
                        print("detecting outliers")
                        akc_mask, akc_d = dki.outlierdetection(
                            dt_dki, mask, dir, akc_lowerlim, akc_upperlim
                        )
                        akc_mask_copy = akc_mask.copy()

                        # akc mask
                        dwi_norm = abs(dwi_new) / np.amax(dwi_new, axis=(0, 1, 2))
                        akc_dirs = np.zeros((xx, yy, zz, np.shape(akc_d)[0]))
                        for i in range(np.shape(akc_d)[0]):
                            akc_dirs[:, :, :, i] = vectorize(akc_d[i, :], mask).reshape(
                                akc_dirs[:, :, :, i].shape
                            )
                            # akc_dirs[:,:,:,i]=vectorize(akc_d[i,:],mask)
                        akc_mask = vectorize(akc_mask, mask).astype(bool)
                        akc_mask = ensure_spatial_3d(akc_mask, mask.shape, "AKC mask")
                        akc_mask_tmp = akc_mask
                        params_dki = dki.extract_parameters(
                            dt_dki, b_dki, mask, extract_dti=True, extract_dki=True, fit_w=False
                        )
                        rk = _ensure_spatial_map_3d(params_dki["rk"], mask.shape, "RK")
                        md = _ensure_spatial_map_3d(params_dki["md"], mask.shape, "MD")
                        fa = _ensure_spatial_map_3d(params_dki["fa"], mask.shape, "FA")
                        print("detecting outliers")
                        akc_mask_new = akc_out(
                            outlier_inds, akc_mask_tmp, akc_dirs, rk, md, fa, n_cores=-3
                        )
                        akc_mask[akc_mask != 0] = 1
                        akc_mask[akc_mask_new == 1] = 1
                        akc_mask = akc_mask.astype(bool)
                        noutlier = np.sum(akc_mask)
                        improve = (noutlier0 - noutlier) / noutlier0
                        print("nOutlier {}".format(np.sum(akc_mask)))
                        # print('{} > {}'.format(improve, thresh))

                        logger.info(
                            "Outlier correction iteration {} for TE={}".format(count, te),
                            extra={"num_outliers": str(np.sum(akc_mask))},
                        )
                        if improve < thresh:
                            break
                        # ====================================iteration===================================

                    # Propagate this TE's restored b=0 volumes into the full SMI
                    # input array. The local DKI subset contains LTE volumes below
                    # maxb, and source indices map them back to the original data.
                    source_dki_indices = np.flatnonzero(
                        (dwi_metadata["echo_time_per_volume"] == te)
                        & (dwi_metadata["bshape_per_volume"] == 1)
                        & (bval_orig < maxb)
                    )
                    _propagate_restored_b0(dwi_orig, dwi_new, bval_dki, source_dki_indices)
                    logger.info(
                        "Propagated restored b=0 volumes to the SMI input data for TE=%s.", te
                    )

                    # save new b0
                    newdwi = {}
                    b0_idx = np.where(bval_dki < 0.01)[0]
                    np.savetxt("{}/b0_indices.txt".format(outdir), b0_idx, fmt="%d")
                    newdwi["b0"] = dwi_new[:, :, :, b0_idx]
                    save_params(newdwi, mif, model="dki", outdir=outdir)

                    # save new dt
                    dt_ = {}
                    # Convert tensor coefficients to MRtrix convention
                    DT = DT[..., [0, 3, 5, 1, 2, 4]] / 1000
                    dt_["dt"] = DT
                    save_params(dt_, mif, model="dki_db0restore", outdir=outdir)
                    logger.info("DKT with b0-restore saved.")

                    # save new outlier mask
                    outlier_mask = {}
                    akc_mask_copy[akc_mask_copy != 0] = 1
                    akc_mask_copy = vectorize(akc_mask_copy, mask)

                    # Preserve the singleton Z dimension
                    akc_mask_copy = ensure_spatial_3d(akc_mask_copy, mask.shape, "AKC mask copy")
                    akc_mask_new = ensure_spatial_3d(akc_mask_new, mask.shape, "New AKC mask")

                    # Combine masks
                    akc_mask_copy[akc_mask_new == 1] = 1

                    outlier_mask["outliermask_final"] = akc_mask_copy
                    save_params(outlier_mask, mif, model="dki", outdir=outdir)

                    logger.info(
                        "b0-restore AKC outlier post-processing completed for TE={}.".format(te),
                        extra={"num_outliers": str(np.sum(akc_mask))},
                    )
                else:
                    akc_mask = np.zeros_like(mask)

                # =======================================tmi d-b0restore======================================

            if app.ARGS.akc_outliers:
                from lib.mpunits import vectorize
                import scipy.io as sio

                logger.info(f"Starting AKC outlier detection for TE={te}...")
                dwd = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
                # mat = sio.loadmat(os.path.join(dwd,'constant','dirs10000.mat'))
                mat = sio.loadmat(os.path.join(dwd, "constant", "dirs256.mat"))
                dir = mat["dirs"]

                if not app.ARGS.akc_lowerlim:
                    akc_lowerlim = 0
                else:
                    akc_lowerlim = int(app.ARGS.akc_lowerlim)

                if not app.ARGS.akc_upperlim:
                    akc_upperlim = 10
                else:
                    akc_upperlim = int(app.ARGS.akc_upperlim)

                if not (app.ARGS.DKI or app.ARGS.WDKI):
                    logger.error(
                        f"AKC Outlier detection for TE={te} must be accompanied by DKI option."
                    )
                    raise MRtrixError("AKC Outlier detection must be accompanied by DKI option")
                else:
                    akc_mask, akc_d = dki.outlierdetection(
                        dt_dki, mask, dir, akc_lowerlim, akc_upperlim
                    )

                akc_mask = vectorize(akc_mask, mask).astype(bool)
                akc_mask = ensure_spatial_3d(akc_mask, mask.shape, "AKC mask")
                logger.info(
                    f"Outlier detection completed for TE={te}.",
                    extra={"num_outliers": str(np.sum(akc_mask))},
                )

                dwi_new = refit_or_smooth(akc_mask, dwi_dki, n_cores=int(app.ARGS.n_cores))
                if not app.ARGS.db0restore:
                    dwi_new = dwi_dki.copy()
                dwi_new, dt_dki = replace_outlier_tensors(
                    dki, dwi_new, dt_dki, mask, akc_mask, L=L_field
                )

                DT = vectorize(dt_dki, mask)
                # Ensure spatial dimensions are preserved for single-slice data
                if DT.ndim == 3:
                    DT = np.expand_dims(DT, axis=2)

                if DT.shape[:3] != mask.shape:
                    raise ValueError(
                        f"Tensor image shape {DT.shape} does not match mask "
                        f"spatial shape {mask.shape}"
                    )
                dt_ = {}
                # Convert tensor coefficients to MRtrix convention
                DT = DT[..., [0, 3, 5, 1, 2, 4]] / 1000
                dt_["dt"] = DT
                save_params(dt_, mif, model="dki_akc", outdir=outdir)
                logger.info(f"DKT with AKC saved for TE={te}.")

                akc_mask, akc_d = dki.outlierdetection(
                    dt_dki, mask, dir, akc_lowerlim, akc_upperlim
                )
                akc_mask = vectorize(akc_mask, mask).astype(bool)
                akc_mask = ensure_spatial_3d(akc_mask, mask.shape, "AKC mask")
                logger.info(
                    f"AKC outlier post-processing completed for TE={te}.",
                    extra={"num_outliers": str(np.sum(akc_mask))},
                )
            else:
                akc_mask = np.zeros_like(mask)

            if app.ARGS.fit_smoothing and app.ARGS.db0restore:
                logger.info("Starting AKC outlier detection...")
                dwd = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
                # mat = sio.loadmat(os.path.join(dwd,'constant','dirs10000.mat'))
                mat = sio.loadmat(os.path.join(dwd, "constant", "dirs256.mat"))
                dir = mat["dirs"]

                if not (app.ARGS.DKI or app.ARGS.WDKI):
                    logger.error("AKC Outlier detection must be accompanied by DKI option")
                    raise MRtrixError("AKC Outlier detection must be accompanied by DKI option")
                else:
                    if not app.ARGS.akc_lowerlim:
                        akc_lowerlim = 0
                    else:
                        akc_lowerlim = int(app.ARGS.akc_lowerlim)

                    if not app.ARGS.akc_upperlim:
                        akc_upperlim = 10
                    else:
                        akc_upperlim = int(app.ARGS.akc_upperlim)
                    akc_mask, akc_d = dki.outlierdetection(
                        dt_dki, mask, dir, akc_lowerlim, akc_upperlim
                    )
                    akc_mask = vectorize(akc_mask, mask).astype(bool)
                    akc_mask = ensure_spatial_3d(akc_mask, mask.shape, "AKC mask")

            if app.ARGS.fit_smoothing:
                logger.info(f"Starting tensor based smoothing for TE={te}...")
                if app.ARGS.DTI:
                    dwi_new_dti = refit_or_smooth(
                        akc_mask, dwi_dti, mask=mask, smoothlevel=int(app.ARGS.fit_smoothing)
                    )
                    dt_dti, _, _ = dti.dti_fit(dwi_new_dti, mask, L=L_field)
                    logger.info(
                        f"DTI fit after smoothing completed for TE={te}.",
                        extra={"dt_dti_shape": dt_dti.shape},
                    )

                    DT = vectorize(dt_dti, mask)
                    # Ensure spatial dimensions are preserved for single-slice data
                    if DT.ndim == 3:
                        DT = np.expand_dims(DT, axis=2)
                    dt_ = {}
                    # Convert tensor coefficients to MRtrix convention
                    DT = DT[..., [0, 3, 5, 1, 2, 4]] / 1000
                    dt_["dt"] = DT
                    save_params(dt_, mif, model="dti_fitsmooth", outdir=outdir)
                    logger.info(f"DT with fit smooth saved for TE={te}.")

                if app.ARGS.DKI or app.ARGS.WDKI:
                    if app.ARGS.db0restore or app.ARGS.akc_outliers:
                        dwi_new = refit_or_smooth(
                            akc_mask, dwi_new, mask=mask, smoothlevel=int(app.ARGS.fit_smoothing)
                        )
                    else:
                        dwi_new = refit_or_smooth(
                            akc_mask, dwi_dki, mask=mask, smoothlevel=int(app.ARGS.fit_smoothing)
                        )
                    dt_dki, _, _ = dki.dki_fit(dwi_new, mask, L=L_field)
                    logger.info(
                        f"DKI fit after smoothing completed for TE={te}.",
                        extra={"dt_dki_shape": dt_dki.shape},
                    )

                    DT = vectorize(dt_dki, mask)
                    # Ensure spatial dimensions are preserved for single-slice data
                    if DT.ndim == 3:
                        DT = np.expand_dims(DT, axis=2)

                    if DT.shape[:3] != mask.shape:
                        raise ValueError(
                            f"Tensor image shape {DT.shape} does not match mask "
                            f"spatial shape {mask.shape}"
                        )
                    dt_ = {}
                    # Convert tensor coefficients to MRtrix convention
                    DT = DT[..., [0, 3, 5, 1, 2, 4]] / 1000
                    dt_["dt"] = DT
                    save_params(dt_, mif, model="dki_fitsmooth", outdir=outdir)
                    logger.info(f"DKT with fit smooth saved for TE={te}.")

            if app.ARGS.DTI or app.ARGS.DKI or app.ARGS.polyreg or app.ARGS.WDKI:
                rdwi = tensor.vectorize(dwi, mask)
                if clip_tensor:
                    rdwi = clipped_magnitude(
                        rdwi, tensor.vectorize(clip_sigma, mask).reshape(1, -1), mode=clip_mode
                    )
                B = np.round(grad[:, -1] * 1000)
                uB = np.unique(B)
                trace = np.zeros((rdwi.shape[1], uB.shape[0]))
                rdwi[~np.isfinite(rdwi)] = np.finfo(float).eps
                rdwi[rdwi <= 0] = np.finfo(float).eps
                for ib in range(0, uB.shape[0]):
                    t = np.where(B == uB[ib])[0]
                    indices = np.where(t < rdwi.shape[0])
                    t = t[indices]
                    masked_data = np.ma.masked_where(rdwi[t, :] <= 0.1, rdwi[t, :])
                    trace[:, ib] = np.exp(np.ma.mean(np.ma.log(masked_data), axis=0))
                trace = tensor.vectorize(trace.T, mask)
                params_trace = {"trace": trace}
                save_params(params_trace, mif, model="te" + str(te) + "_shells", outdir=outdir)
                logger.info(f"Trace parameters saved for TE={te}.")

            if app.ARGS.DTI:
                logger.info(f"Extracting and saving DTI maps for TE={te}...")
                params_dti = dti.extract_parameters(
                    dt_dti, b_dti, mask, extract_dti=True, extract_dki=False, fit_w=False
                )
                save_params(params_dti, mif, model="dti_te" + str(te), outdir=outdir)
                logger.info(f"DTI maps saved for TE={te}.")

            if app.ARGS.DKI:
                if app.ARGS.dt:
                    run.command(
                        "mrconvert %s dt.mif -force" % path.from_user(app.ARGS.dt), show=False
                    )
                    dt_dki = load_mrtrix("dt.mif").data
                    dt_dki = vectorize(dt_dki, mask)

                logger.info(f"Extracting and saving DKI maps for TE={te}...")
                dt_dki = np.nan_to_num(dt_dki, nan=0.0, posinf=0, neginf=0)
                params_dki = dki.extract_parameters(
                    dt_dki, b_dki, mask, extract_dti=True, extract_dki=True, fit_w=False
                )
                save_params(params_dki, mif, model="dki_te" + str(te), outdir=outdir)
                logger.info(f"DKI maps saved for TE={te}.")

            if app.ARGS.polyreg:
                if app.ARGS.WDKI:
                    logger.info(f"Extracting and saving polyreg WDKI maps for TE={te}...")
                    params_dki_poly = dki.extract_parameters(
                        dt_poly_dki, b_dki, mask, extract_dti=True, extract_dki=True, fit_w=True
                    )
                    save_params(params_dki_poly, mif, model="wdki_poly_te" + str(te), outdir=outdir)
                    logger.info(f"Polyreg WDKI maps saved for TE={te}.")
                if app.ARGS.DTI:
                    logger.info(f"Extracting and saving polyreg DTI maps for TE={te}...")
                    params_dti_poly = dti.extract_parameters(
                        dt_poly_dti, b_dti, mask, extract_dti=True, extract_dki=False, fit_w=False
                    )
                    save_params(params_dti_poly, mif, model="dti_poly_te" + str(te), outdir=outdir)
                    logger.info(f"Polyreg DTI maps saved for TE={te}.")

            if app.ARGS.WDKI:
                logger.info(f"Extracting and saving WDKI maps for TE={te}...")
                params_dwi = dki.extract_parameters(
                    dt_dki, b_dki, mask, extract_dti=True, extract_dki=True, fit_w=True
                )
                save_params(params_dwi, mif, model="wdki_te" + str(te), outdir=outdir)
                logger.info(f"WDKI maps saved for TE={te}.")

    # if app.ARGS.WMTI:
    #     import dipy.reconst.dki as dki
    #     import dipy.reconst.dki_micro as dki_micro
    #     from dipy.core.gradients import gradient_table

    #     print('...WMTI fit...')
    #     gtab = gradient_table(bval*1000, bvec)
    #     dki_micro_model = dki_micro.KurtosisMicrostructureModel(gtab)
    #     dki_micro_fit = dki_micro_model.fit(dwi, mask=mask)

    #     params_wmti = {}
    #     params_wmti['awf'] = dki_micro_fit.awf
    #     params_wmti['tort'] = dki_micro_fit.tortuosity
    #     params_wmti['had'] = dki_micro_fit.hindered_ad
    #     params_wmti['hrd'] = dki_micro_fit.hindered_rd
    #     params_wmti['axd'] = dki_micro_fit.axonal_diffusivity
    #     save_params(params_wmti, nii, model='wmti', outdir=outdir)

    if sh_original_b0 is not None:
        sh_input = dwi_orig if multi_te_beta else dwi
        sh_input[..., sh_b0_indices] = sh_original_b0

    if app.ARGS.SH:
        from lib.sh import fit_rotational_invariants

        logger.info("SH estimator: %s", sh_description)
        sigma = (
            clip_sigma
            if clip_sigma is not None
            else _load_sigma_map(app.ARGS.sigma, mif, mask.shape, rician_correction)
        )
        echo_times = np.array(dwi_metadata["echo_time_per_volume"], dtype=float, copy=True)
        if 0 < np.min(echo_times) < 1:
            echo_times *= 1000
        diagnostics = {} if app.ARGS.RicianSH_maxiter is not None else None
        images, shells = fit_rotational_invariants(
            dwi_orig if multi_te_beta else dwi,
            bval_orig if multi_te_beta else bval,
            bvec_orig if multi_te_beta else bvec,
            mask=mask,
            sigma=sigma,
            lmax=sh_lmax,
            beta=dwi_metadata["bshape_per_volume"],
            echo_time=echo_times,
            rician=app.ARGS.RicianExp,
            rician_maxiter=app.ARGS.RicianSH_maxiter,
            diagnostics=diagnostics,
            rician_clip=clip_requested,
            rician_clip_mode=clip_mode,
            nonnegative=app.ARGS.nonNeg,
            n_jobs=app.ARGS.n_cores,
        )
        save_params(images, mif, model=None, outdir=outdir)
        if diagnostics is not None:
            _save_rician_diagnostics(diagnostics, mif, outdir, app.ARGS.RicianSH_maxiter, shells)
        with open(os.path.join(outdir, "SH_shells.json"), "w") as stream:
            json.dump(
                dict(
                    estimator=sh_estimator,
                    nonnegative=app.ARGS.nonNeg,
                    normalization="Sl = norm(c_lm) / sqrt((2*l+1)*4*pi); "
                    "orthonormal SH, original signal units",
                    rank_one_processing=True,
                    shells=shells,
                ),
                stream,
                indent=2,
            )
        logger.info(
            "SH rotational invariants saved; no SMI model fit requested.",
            extra={"outputs": list(images), "shells": shells},
        )

    if app.ARGS.SMI:
        from lib.smi import SMI
        import warnings
        import scipy.io as sio
        from mrtrix3 import path

        warnings.simplefilter("always", UserWarning)

        logger.info("Starting SMI fitting process...")
        bvec_temp = bvec[:, bval > 0.1]
        ndir = np.shape(np.unique(bvec_temp, axis=1))[1]

        if len(set(np.round(bval, 2))) <= 2:
            logger.warning(f"Fewer than 2 nonzero shells found for SMI fitting. Skipping SMI.")
            app.ARGS.SMI = False
        elif ndir < 21:
            logger.warning(
                "Fewer than 21 unique directions detected for SMI fitting. Skipping SMI."
            )
            app.ARGS.SMI = False
        else:
            if np.max(bval) < 2:
                logger.warning("Max b-value is <2 for SMI fitting.")

            if not app.ARGS.sigma:
                logger.warning("No sigma map provided. SMI may be poorly conditioned.")
            sigma = (
                clip_sigma
                if clip_sigma is not None
                else _load_sigma_map(app.ARGS.sigma, mif, mask.shape, rician_correction)
            )
            logger.info("SMI SH estimator: %s", sh_description)

            if app.ARGS.compartments:
                compartments = app.ARGS.compartments
                if type(compartments) == str:
                    compartments = compartments.split(",")
                    compartments = [str(i) for i in compartments]
                else:
                    raise MRtrixError(
                        " Compartments must be a comma sepearated string (i.e. IAS,EAS)"
                    )
                logger.info("SMI compartments specified.", extra={"compartments": compartments})
            else:
                compartments = ["IAS", "EAS"]
                logger.info("Using default SMI compartments.", extra={"compartments": compartments})

            if "FW" in compartments:
                logger.info(
                    "SMI free-water two-step threshold.",
                    extra={"smi_fw_thres": float(app.ARGS.smi_fw_thres)},
                )

            if app.ARGS.lmax:
                if int(app.ARGS.lmax) not in {0, 2, 4, 6}:
                    raise ValueError("lmax value must be 0, 2, 4, or 6.")
                else:
                    lmax = int(app.ARGS.lmax)
                logger.info("lmax for SMI specified.", extra={"lmax": lmax})
            else:
                lmax = None
                logger.info("No lmax specified for SMI. Using default.")

            logger.info("Initializing SMI fitting...")
            echo_times = dwi_metadata["echo_time_per_volume"]
            if (np.min(echo_times) < 1.0) and (np.min(echo_times) > 0):
                logger.info("Echo times in s, converting to ms.")
                echo_times *= 1000

            if multi_te_beta:
                # if user is providing their own prior
                if app.ARGS.load_prior:
                    logger.info("SMI loading user input training prior.")
                    prior_file = path.from_user(app.ARGS.load_prior)

                # if user specifies a prior
                elif app.ARGS.select_prior:
                    logger.info(
                        "SMI loading user specified training prior.",
                        extra={"prior": app.ARGS.select_prior},
                    )
                    dwd = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
                    prior_file = os.path.join(dwd, "constant", app.ARGS.select_prior)

                # Use default priors if not specified
                else:
                    if "FW" in compartments:
                        logger.info(
                            "SMI loading training prior.",
                            extra={"prior": "SMI_Gaussian_wFWPrior.mat"},
                        )
                        dwd = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
                        prior_file = os.path.join(dwd, "constant", "SMI_Gaussian_wFWPrior.mat")
                    else:
                        logger.info(
                            "SMI loading training prior.",
                            extra={"prior": "SMI_Gaussian_noFWPrior.mat"},
                        )
                        dwd = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
                        prior_file = os.path.join(dwd, "constant", "SMI_Gaussian_noFWPrior.mat")

                mat = sio.loadmat(prior_file)
                array_name = list(mat.keys())
                prior = mat[array_name[-1]]
                smi = SMI(
                    bval=bval_orig,
                    bvec=bvec_orig,
                    rotinv_lmax=lmax,
                    compartments=compartments,
                    echo_time=echo_times,
                    beta=dwi_metadata["bshape_per_volume"],
                    training_prior=prior,
                    smi_fw_thres=float(app.ARGS.smi_fw_thres),
                    rician_sh=app.ARGS.RicianExp,
                    rician_sh_clip=clip_requested,
                    rician_sh_nonnegative=app.ARGS.nonNeg,
                    rician_clip_mode=clip_mode,
                    sh_n_jobs=app.ARGS.n_cores,
                    rician_sh_maxiter=app.ARGS.RicianSH_maxiter,
                )

                logger.info("SMI model initialized for multi-TE/beta data.")
                logger.info("SMI shells selected.", extra={"smi_shells": shell_counts(bval_orig)})

                params_smi = smi.fit(dwi_orig, mask=mask, sigma=sigma)
                logger.info(
                    "SMI fitting completed for multi-TE/beta data.",
                    extra={
                        "params_smi_shape": {key: value.shape for key, value in params_smi.items()}
                    },
                )

                save_params(params_smi, mif, model="smi", outdir=outdir)
                logger.info(
                    "SMI parameters saved for multi-TE/beta data.", extra={"outdir": outdir}
                )
            else:
                # if user is providing their own prior
                if app.ARGS.load_prior:
                    logger.info("SMI loading user input training prior.")
                    prior_file = path.from_user(app.ARGS.load_prior)

                # if user specifies a prior
                elif app.ARGS.select_prior:
                    logger.info(
                        "SMI loading user specified training prior.",
                        extra={"prior": app.ARGS.select_prior},
                    )
                    dwd = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
                    prior_file = os.path.join(dwd, "constant", app.ARGS.select_prior)

                # Use default priors if not specified
                else:
                    if "FW" in compartments:
                        logger.info(
                            "SMI loading training prior.",
                            extra={"prior": "SMI_Gaussian_wFWPrior.mat"},
                        )
                        dwd = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
                        prior_file = os.path.join(dwd, "constant", "SMI_Gaussian_wFWPrior.mat")
                    else:
                        logger.info(
                            "SMI loading training prior.",
                            extra={"prior": "SMI_Gaussian_noFWPrior.mat"},
                        )
                        dwd = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
                        prior_file = os.path.join(dwd, "constant", "SMI_Gaussian_noFWPrior.mat")

                mat = sio.loadmat(prior_file)
                array_name = list(mat.keys())
                prior = mat[array_name[-1]]

                smi = SMI(
                    bval=bval,
                    bvec=bvec,
                    rotinv_lmax=lmax,
                    compartments=compartments,
                    echo_time=echo_times,
                    beta=dwi_metadata["bshape_per_volume"],
                    training_prior=prior,
                    smi_fw_thres=float(app.ARGS.smi_fw_thres),
                    rician_sh=app.ARGS.RicianExp,
                    rician_sh_clip=clip_requested,
                    rician_sh_nonnegative=app.ARGS.nonNeg,
                    rician_clip_mode=clip_mode,
                    sh_n_jobs=app.ARGS.n_cores,
                    rician_sh_maxiter=app.ARGS.RicianSH_maxiter,
                )

                # else:
                #     smi = SMI(bval=bval, bvec=bvec, rotinv_lmax=lmax,
                #             compartments=compartments, echo_time=echo_times,
                #             beta=dwi_metadata['bshape_per_volume'])

                logger.info("SMI model initialized for single-TE/beta data.")
                logger.info("SMI shells selected.", extra={"smi_shells": shell_counts(bval)})

                params_smi = smi.fit(dwi, mask=mask, sigma=sigma)
                logger.info(
                    "SMI fitting completed for single-TE/beta data.",
                    extra={
                        "params_smi_shape": {key: value.shape for key, value in params_smi.items()}
                    },
                )

                save_params(params_smi, mif, model="smi", outdir=outdir)
                logger.info(
                    "SMI parameters saved for single-TE/beta data.", extra={"outdir": outdir}
                )

        if app.ARGS.SMI and app.ARGS.RicianSH_maxiter is not None:
            from lib.rician_sh import diagnostics_to_images

            diagnostics = diagnostics_to_images(smi.rician_sh_diagnostics, mask)
            shells = [
                dict(
                    volume=i,
                    b_value_s_per_mm2=float(row[0] * 1000),
                    b_shape=float(row[1]),
                    echo_time_ms=float(row[3]),
                )
                for i, row in enumerate(smi.table_4d.T)
            ]
            _save_rician_diagnostics(diagnostics, mif, outdir, app.ARGS.RicianSH_maxiter, shells)

    logger.info("Execution completed successfully.")


def main():
    import sys

    if "-RicianClip" in sys.argv:
        raise SystemExit(
            "-RicianClip has been replaced by two explicit choices: "
            "-RicianClipMax for sqrt(max(0,M^2-sigma^2)) or "
            "-RicianClipAbs for sqrt(abs(M^2-sigma^2))."
        )
    if "-RicianSH" in sys.argv:
        raise SystemExit(
            "-RicianSH has been renamed to -RicianExp; this now selects "
            "expectation fitting for DTI/DKI as well as SH/SMI."
        )
    import mrtrix3

    mrtrix3.execute()  # pylint: disable=no-member


if __name__ == "__main__":
    main()
