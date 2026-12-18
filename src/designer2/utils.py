import json
import os
from pathlib import Path


def force_remove(*paths: str | Path) -> None:
    """Delete scratch files regardless of -nocleanup.

    Unlike mrtrix3's app.cleanup() (which retains everything when the script
    was told to keep intermediates), this always runs - for files that are
    either fully redundant with something already kept, or trivially cheap
    to reconstruct, so there's nothing to debug by keeping them around.
    """
    from mrtrix3 import run

    for path in paths:
        run.function(os.remove, str(path), show=False)


def get_bids_total_readout_time(bids_json: str | Path | dict, default: float = 0.1) -> float:
    """Return the BIDS total readout time if available.

    Prefers ``TotalReadoutTime`` and falls back to the standard BIDS
    ``EffectiveEchoSpacing * (ReconMatrixPE - 1)`` derivation when needed.
    """
    if isinstance(bids_json, (str, Path)):
        with open(bids_json) as f:
            keyval = json.load(f)
    else:
        keyval = bids_json

    if "TotalReadoutTime" in keyval:
        return float(keyval["TotalReadoutTime"])

    if "EffectiveEchoSpacing" in keyval:
        matrix_pe = keyval.get("ReconMatrixPE", keyval.get("AcquisitionMatrixPE"))
        if matrix_pe is not None:
            return float(keyval["EffectiveEchoSpacing"]) * (int(matrix_pe) - 1)

    return default


def run_skullstrip(
    input_nii: str | Path,
    out_prefix: str,
    backend: str,
    frac: float = 0.2,
    border: int = 1,
) -> str:
    """
    Strip the skull from input_nii, writing the extracted brain and its mask.

    Args:
        input_nii: Path to the input volume to skull-strip.
        out_prefix: Basename prefix (no extension) to write the skull-stripped
            brain volume to, e.g. 'brain' (not 'brain.nii.gz').
        backend: 'bet' (FSL) or 'synthstrip' (FreeSurfer's mri_synthstrip). Pass
            app.ARGS.skullstrip_backend through from the caller.
        frac: BET's fractional intensity threshold. Only used when backend='bet'.
        border: synthstrip's border-exclusion distance. Only used when backend='synthstrip'.

    Returns:
        Path to the brain mask.
    """
    from mrtrix3 import fsl, run

    nifti_ext = fsl.suffix()
    mask_nii = f"{out_prefix}_mask{nifti_ext}"

    if backend == "bet":
        run.command(f'bet "{input_nii}" "{out_prefix}" -f {frac} -m')
    elif backend == "synthstrip":
        run.command(
            f'mri_synthstrip -i "{input_nii}" -o "{out_prefix}{nifti_ext}" -m "{mask_nii}" -b {border}'
        )

    return mask_nii
