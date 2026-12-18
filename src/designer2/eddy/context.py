"""What the eddy paths share: the single-run context and the GNC+eddy finalisation."""

from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class EddyContext:
    """Values shared by the single-run eddy helpers, set up once in run_eddy()."""

    dwi_metadata: dict
    eddy_proc_dir: Path
    pe_dir: str  # dwi_metadata["pe_dir"], from -pe_dir or the input's .json sidecar
    eddy_pe_dir: str | None  # pe_dir for eddy itself: only when given with -pe_dir
    stride: str
    fsl_suffix: str
    eddy_exe: str
    eddyopts: str
    fakeb_grad_file: str | None  # set only with -eddy_fakeb
    gnc_enabled: bool


def finalize_gnc_single_interpolation(eddy_proc_dir: Path, dwi_metadata: dict) -> None:
    """
    Stash eddy's sequential (double-interpolation) output for comparison,
    then replace dwiec.mif with the single-interpolation GNC+eddy composite.

    Args:
        eddy_proc_dir: Eddy's scratch processing directory (holds
            dwi_post_eddy, its .eddy_displacement_fields.*, and bvals)
        dwi_metadata: DESIGNER's input metadata dict (used for 'stride')
    """
    from mrtrix3 import image, run

    from designer2.gnc import finalize_single_interpolation

    run.command("mrconvert -force dwiec.mif dwiec_gnc_doubleinterp.mif")
    n_volumes = int(image.Header("dwiec.mif").size()[3])
    eddy_out_prefix = str(eddy_proc_dir / "dwi_post_eddy")
    eddy_bvals_file = str(eddy_proc_dir / "bvals")
    finalize_single_interpolation(
        eddy_out_prefix, eddy_bvals_file, n_volumes, dwi_metadata, "dwiec.mif"
    )
