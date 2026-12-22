"""Single-run topup + eddy for -rpe_pair (reverse phase-encoding b0 images)."""

import glob
import math
import os
from collections.abc import Sequence
from pathlib import Path

import numpy as np

from designer2.eddy.context import EddyContext, finalize_gnc_single_interpolation
from designer2.eddy.fsl import run_fsl_eddy, run_topup_and_prepare_for_eddy
from designer2.pipeline.inputs import splitext_
from designer2.pipeline.steps import run_degibbs_flexible

# Echo times (in s) that differ by less than this are the same: inputs are rounded to 1 ms or finer.
_TE_TOLERANCE_S = 5e-4


def _same_te(te1_s: float, te2_s: float) -> bool:
    return math.isclose(te1_s, te2_s, abs_tol=_TE_TOLERANCE_S)


def resolve_rpe_te(cli_te_s: float | None, sidecar_te_s: float | None) -> float | None:
    """
    Return the -rpe_pair image's echo time, from -rpe_te and/or its .json sidecar.

    -rpe_te takes priority over the sidecar, as -echo_time, -pe_dir and -pf do over
    the input series' sidecars (rpe_te_warnings() reports a disagreement).

    Args:
        cli_te_s: -rpe_te in seconds, or None if not given
        sidecar_te_s: EchoTime from the -rpe_pair image's sidecar in seconds, or None

    Returns:
        The echo time in seconds (-rpe_te if given), or None if neither is
    """
    return cli_te_s if cli_te_s is not None else sidecar_te_s


def rpe_te_warnings(
    te_per_series_s: Sequence[float], cli_te_s: float | None, sidecar_te_s: float | None
) -> list[str]:
    """
    Return warnings about the -rpe_pair image's echo time, for the caller to show.

    - -rpe_te and the sidecar's EchoTime disagree (-rpe_te is used).
    - Single-TE input whose echo time differs from the RPE echo time: every series is
      still used (the only choice), but topup pairs b0s of different TE.

    Args:
        te_per_series_s: Echo time of each input series, in seconds (0: unknown)
        cli_te_s: -rpe_te in seconds, or None if not given
        sidecar_te_s: EchoTime from the -rpe_pair image's sidecar in seconds, or None

    Returns:
        The warning messages; empty if there is nothing to warn about
    """
    msgs = []
    if cli_te_s is not None and sidecar_te_s is not None and not _same_te(cli_te_s, sidecar_te_s):
        msgs.append(
            f"-rpe_te ({cli_te_s * 1000:g} ms) does not match EchoTime in the -rpe_pair "
            f"image's sidecar ({sidecar_te_s * 1000:g} ms). Using -rpe_te"
        )
    rpe_te_s = resolve_rpe_te(cli_te_s, sidecar_te_s)
    if len(set(te_per_series_s)) == 1 and rpe_te_s is not None:
        te_s = te_per_series_s[0]
        if te_s > 0 and not _same_te(te_s, rpe_te_s):
            msgs.append(
                f"the -rpe_pair image's echo time ({rpe_te_s * 1000:g} ms) differs from the "
                f"input series' ({te_s * 1000:g} ms): topup pairs b0s of different TE"
            )
    return msgs


def matching_te_series(te_per_series_s: Sequence[float], rpe_te_s: float) -> list[int]:
    """
    Return the indices of the input series acquired at the -rpe_pair image's echo time.

    Their b0s are the ones to pair with the reverse-PE b0 for topup: b0s at another
    TE differ in contrast, which topup would take for distortion.

    Args:
        te_per_series_s: Echo time of each input series, in seconds
        rpe_te_s: Echo time of the -rpe_pair image, in seconds

    Returns:
        Indices of the matching series, in input order

    Raises:
        ValueError: no series matches
    """
    matches = [idx for idx, te in enumerate(te_per_series_s) if _same_te(te, rpe_te_s)]
    if not matches:
        raise ValueError(
            f"no input series matches the -rpe_pair image's echo time ({rpe_te_s * 1000:g} ms); "
            f"series echo times: {', '.join(f'{te * 1000:g} ms' for te in te_per_series_s)}"
        )
    return matches


def resolve_b0pe_series(te_per_series_s: Sequence[float], rpe_te_s: float | None) -> list[int]:
    """
    Return the input series to take topup's forward b0 from, for -rpe_pair.

    These are the series at the -rpe_pair image's echo time. With a single TE they are
    every series, whatever the RPE echo time: it is not needed (single-TE input often
    has no TE information at all).

    Args:
        te_per_series_s: Echo time of each input series, in seconds
        rpe_te_s: Echo time of the -rpe_pair image in seconds (resolve_rpe_te()),
            or None if unknown

    Returns:
        Indices of the series, in input order

    Raises:
        ValueError: variable-TE input and the RPE echo time is unknown, or no
            series matches it
    """
    if len(set(te_per_series_s)) == 1:
        return list(range(len(te_per_series_s)))
    if rpe_te_s is None:
        raise ValueError(
            "the input series have different echo times, but the -rpe_pair image's is "
            "unknown: give -rpe_te or a .json sidecar with EchoTime next to the image"
        )
    return matching_te_series(te_per_series_s, rpe_te_s)


def _b0pe_command(b0pe_src: str, volumes: str | None, out: str) -> str:
    """
    Return the command writing topup's forward b0: the first b0 of b0pe_src, or of
    the given volumes of it (comma-separated indices; None for all volumes).
    """
    if volumes is None:
        return f"dwiextract -bzero {b0pe_src} - | mrconvert -coord 3 0 - {out}"
    return (
        f"mrconvert -coord 3 {volumes} {b0pe_src} - | dwiextract -bzero - - | "
        f"mrconvert -coord 3 0 - {out}"
    )


def _b0pe_volumes(idxlist: Sequence[str], series: Sequence[int]) -> str | None:
    """
    Return the volumes of the given input series (comma-separated, from
    dwi_metadata["idxlist"]), or None if they are all the series: no selection needed.
    """
    if len(series) == len(idxlist):
        return None
    return ",".join(idxlist[i] for i in series)


def _topup_pe_b0_source(gnc_enabled: bool, denoise: bool) -> str:
    """
    Return the image to take topup's PE b0 from.

    With GNC, the rpe b0 is GNC-corrected, so the PE b0 must be too: use
    working.mif. dwi.mif/dwidn.mif are pre-GNC, and a mixed pair makes topup
    absorb the GNC warp into its field.

    Args:
        gnc_enabled: Whether GNC ran before eddy
        denoise: Whether -denoise is set

    Returns:
        "working.mif" with GNC, else "dwidn.mif" (if denoised) or "dwi.mif"
    """
    if gnc_enabled:
        return "working.mif"
    if denoise:
        return "dwidn.mif"
    return "dwi.mif"


def _degibbs_single_volume(stem: str, dwi_metadata: dict) -> str:
    """
    Degibbs the single volume <stem>.nii into <stem>_rpg.nii.

    The volume is duplicated into a 2-volume image for degibbsing, then the
    first volume is kept.

    Args:
        stem: File name without ".nii"
        dwi_metadata: DESIGNER's input metadata (uses 'pf', 'pe_dir', 'stride')

    Returns:
        "<stem>_rpg.nii"
    """
    from mrtrix3 import run

    pair_temp = f"{stem}_pair_temp"
    run.command(f"mrcat -axis 3 {stem}.nii {stem}.nii {pair_temp}.nii")
    run_degibbs_flexible(
        f"{pair_temp}.nii",
        dwi_metadata["pf"],
        dwi_metadata["pe_dir"],
        dwi_metadata["stride"],
        output_prefix=pair_temp,
    )
    run.command(f"mrconvert {pair_temp}_rpg.nii -coord 3 0 {stem}_rpg.nii")
    run.function(os.remove, f"{pair_temp}.nii", show=False)
    run.function(os.remove, f"{pair_temp}_rpg.nii", show=False)
    return f"{stem}_rpg.nii"


def _rpe_pair_b0s_bids(
    ctx: EddyContext,
    rpe_pair: str,
    rpe_bids_path: str,
    b0pe_src: str,
    b0pe_volumes: str | None,
) -> int:
    """
    With BIDS sidecars for the DWI and the RPE image: write b0pe.nii, b0rpe.nii and
    topup_acqp.txt (PE scheme from the sidecars). Returns the number of RPE b0s.
    """
    from mrtrix3 import app, image, run

    rpe_dir = rpe_pair

    run.command(_b0pe_command(b0pe_src, b0pe_volumes, "b0pe.mif"))

    rpe_size = [int(s) for s in image.Header(rpe_dir).size()]
    n = 1
    # if rpe data has more than one volumes
    if len(rpe_size) == 4:
        # -rpe_pair holds b=0 volumes only (checked in designer.execute)
        run.command('mrconvert "%s" "%s"' % (rpe_dir, f"{ctx.eddy_proc_dir}/b0rpe_raw.nii"))
        rpe_dir = f"{ctx.eddy_proc_dir}/b0rpe_raw.nii"
        rpe_size = [int(s) for s in image.Header(rpe_dir).size()]
        n = rpe_size[-1]  # number of rpe b0s
        # we may dg or dn rpe b0 if there are multiple rpe b0
        if n > 1:
            # if degibbs, degibbs each rpe b0
            if app.ARGS.degibbs:
                # degibbs individual rpe b0
                run_degibbs_flexible(
                    rpe_dir,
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
                        ' mrconvert "%s" -coord 3 %s "%s"/rpeb0_%s.nii'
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

        # take the first rpe b0
        rpe_size = [int(s) for s in image.Header(rpe_dir).size()]
        if len(rpe_size) == 4:
            run.command(
                'mrconvert "%s" -coord 3 0 -strides "%s" -json_import "%s" b0rpe.mif'
                % (rpe_dir, ctx.stride, rpe_bids_path)
            )
        else:
            run.command(
                'mrconvert "%s" -strides "%s" -json_import "%s" b0rpe.mif'
                % (rpe_dir, ctx.stride, rpe_bids_path)
            )

    else:
        # if just one single rpe b0, can't do denoising and don't do degibbsing on rpe b0 yet
        run.command(
            'mrconvert "%s" -strides "%s" -json_import "%s" b0rpe.mif'
            % (rpe_dir, ctx.stride, rpe_bids_path)
        )

    run.command("mrinfo b0pe.mif -export_pe_eddy topup_config_1.txt topup_indicies_1.txt")
    run.command("mrinfo b0rpe.mif -export_pe_eddy topup_config_2.txt topup_indicies_2.txt")
    filenames = ["topup_config_1.txt", "topup_config_2.txt"]
    with open("topup_acqp.txt", "w") as outfile:
        for fname in filenames:
            with open(fname) as infile:
                outfile.write(infile.read())

    run.command("mrconvert b0rpe.mif b0rpe.nii")
    run.command("mrconvert b0pe.mif b0pe.nii")

    return n


def _rpe_pair_b0s_no_bids(
    ctx: EddyContext,
    rpe_pair: str,
    b0pe_src: str,
    b0pe_volumes: str | None,
) -> int:
    """
    Without BIDS sidecars: write b0pe.nii, b0rpe.nii and topup_acqp.txt (PE scheme: the
    reverse of the input's PE direction, readout time 0.1). Returns the number of RPE b0s.
    """
    from mrtrix3 import app, image, run

    rpe_dir = rpe_pair

    run.command(_b0pe_command(b0pe_src, b0pe_volumes, "b0pe.nii"))

    rpe_size = [int(s) for s in image.Header(rpe_dir).size()]
    n = 1
    if len(rpe_size) == 4:
        # -rpe_pair holds b=0 volumes only (checked in designer.execute)
        run.command('mrconvert "%s" "%s"' % (rpe_dir, f"{ctx.eddy_proc_dir}/b0rpe_raw.nii"))
        rpe_dir = f"{ctx.eddy_proc_dir}/b0rpe_raw.nii"
        rpe_size = [int(s) for s in image.Header(rpe_dir).size()]
        n = rpe_size[-1]  # number of rpe b0s
        # we may dg or dn rpe b0 if there are multiple rpe b0
        if n > 1:
            # if degibbs
            if app.ARGS.degibbs:
                # degibbs individual rpe b0
                run_degibbs_flexible(
                    rpe_pair,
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
                    'population_template %s -type rigid -transformed_dir "%s"/transformed "%s"/template.nii '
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
            run.command('mrconvert "%s" -coord 3 0 -strides "%s" b0rpe.nii' % (rpe_dir, ctx.stride))
        else:
            run.command('mrconvert "%s" -strides "%s" b0rpe.mif' % (rpe_dir, ctx.stride))

    else:
        run.command('mrconvert -strides "%s" "%s" b0rpe.nii' % (ctx.stride, rpe_pair))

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

    return n


def _rpe_pair_topup_input(
    ctx: EddyContext,
    n: int,
    b0pe_already_degibbsed: bool,
) -> str:
    """
    Build topup's b0 pair from b0pe.nii and b0rpe.nii (rigidly aligned), degibbsing it
    as needed. Returns the pair's file name in eddy_proc_dir.
    """
    from mrtrix3 import app, run

    if b0pe_already_degibbsed:
        # degibbs the rpe b0 only; with n > 1 it was already degibbsed per volume above
        b0rpe_nii = _degibbs_single_volume("b0rpe", ctx.dwi_metadata) if n == 1 else "b0rpe.nii"
        run.command(f"flirt -in {b0rpe_nii} -ref b0pe.nii -dof 6 -out b0rpe2pe.nii.gz")
        run.command(
            f'mrcat -axis 3 b0pe.nii b0rpe2pe.nii.gz "{ctx.eddy_proc_dir}/b0_pair_topup_rpg.nii"'
        )

    # if degibbs is on and there is only one rpe b0 volume (has not been corrected for gibbs)
    elif app.ARGS.degibbs and (n == 1):
        # assuming the input data can be the same for forward and reversed phase encoding? ***
        # the degibbsed image will be called b0_pair_topup_rpg.nii
        run.command("flirt -in b0rpe.nii -ref b0pe.nii -dof 6 -out b0rpe2pe.nii.gz")
        run.command("mrcat -axis 3 b0pe.nii b0rpe2pe.nii.gz b0_pair_topup.nii")
        run_degibbs_flexible(
            "b0_pair_topup.nii",
            ctx.dwi_metadata["pf"],
            ctx.pe_dir,
            ctx.dwi_metadata["stride"],
            output_prefix=f"{ctx.eddy_proc_dir}/b0_pair_topup",
        )

    # if degibbs is on and there multiple rpe b0 volumes (has been corrected for gibbs)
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
        run.command("mrcat -axis 3 b0pe.nii b0rpe2pe.nii.gz b0_pair_topup.nii")

    if app.ARGS.degibbs:
        topupinputfile = "b0_pair_topup_rpg.nii"
    else:
        topupinputfile = "b0_pair_topup.nii"
        # Move intermediate files into scratch directory
        run.command("mv b0_pair_topup.nii eddy_processing/")

    return topupinputfile


def run_rpe_pair(
    ctx: EddyContext,
    rpe_pair: str,
    b0pe_series: Sequence[int],
) -> None:
    """
    Run topup + eddy with a reverse phase-encoding b0 image (-rpe_pair).

    rpe_pair is the GNC-corrected copy if GNC ran, else the -rpe_pair image.
    b0pe_series are the input series to take topup's forward b0 from (from
    resolve_b0pe_series()): the first b0 among them is used.
    """
    from mrtrix3 import app, run

    bidslist = ctx.dwi_metadata["bidslist"]
    rpe_fpath = splitext_(rpe_pair)[0]
    rpe_bids_path = rpe_fpath + ".json"
    b0pe_src = _topup_pe_b0_source(ctx.gnc_enabled, app.ARGS.denoise)
    # With GNC, b0pe_src is working.mif, which -degibbs has already corrected,
    # so the PE b0 must not be degibbsed again when building the topup pair
    b0pe_already_degibbsed = ctx.gnc_enabled and app.ARGS.degibbs
    b0pe_volumes = _b0pe_volumes(ctx.dwi_metadata["idxlist"], b0pe_series)

    # if json for both rpe and pe data exists
    if os.path.exists(bidslist[0]) and os.path.exists(rpe_bids_path):
        n = _rpe_pair_b0s_bids(
            ctx,
            rpe_pair=rpe_pair,
            rpe_bids_path=rpe_bids_path,
            b0pe_src=b0pe_src,
            b0pe_volumes=b0pe_volumes,
        )
    else:
        n = _rpe_pair_b0s_no_bids(
            ctx, rpe_pair=rpe_pair, b0pe_src=b0pe_src, b0pe_volumes=b0pe_volumes
        )

    topupinputfile = _rpe_pair_topup_input(ctx, n=n, b0pe_already_degibbsed=b0pe_already_degibbsed)

    run.command("mv topup_acqp.txt eddy_processing/")

    # Run topup and prepare mask for eddy
    brain_mask, topup_prefix = run_topup_and_prepare_for_eddy(
        f"{ctx.eddy_proc_dir}/{topupinputfile}",
        ctx.pe_dir,
        "topup_results",
        ctx.fsl_suffix,
        ctx.eddy_proc_dir,
        app.ARGS.skullstrip_backend,
        acqp_file=f"{ctx.eddy_proc_dir}/topup_acqp.txt",
    )

    # Call eddy
    run_fsl_eddy(
        "working.mif",
        "dwiec.mif",
        brain_mask,
        ctx.eddy_proc_dir,
        eddy_exe=ctx.eddy_exe,
        eddy_opts=ctx.eddyopts,
        pe_dir=ctx.eddy_pe_dir,
        grad_file=ctx.fakeb_grad_file,
        topup_prefix=topup_prefix,
        readout_time=ctx.dwi_metadata.get("readout_time"),
        dfields=ctx.gnc_enabled,
    )

    if ctx.gnc_enabled:
        finalize_gnc_single_interpolation(ctx.eddy_proc_dir, ctx.dwi_metadata)
