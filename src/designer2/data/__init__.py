"""Data files bundled with designer2: direction sets, constants, and SMI training priors."""

from importlib.resources import files
from pathlib import Path


def data_path(name: str) -> Path:
    """Return the path to a bundled data file, e.g. ``data_path("dirs256.mat")``."""
    return Path(str(files(__name__).joinpath(name)))
