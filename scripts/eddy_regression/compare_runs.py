"""Compare two designer runs made with scripts/eddy_regression/designer.

A run dir is the folder holding commands.jsonl (the command log), the
designer outputs and the scratch dir. This checks:

  1. the command logs (via compare_logs.py), and
  2. every file under both run dirs: missing, extra, or different.

A file passes when it is byte-identical, or when the only differences are
known run-specific noise:
  - location-dependent absolute paths (run dir, input dirs, launch dir,
    checkout, venv; see compare_logs.py) in text files, .json, and the text
    header of .mif images, whose command_history holds paths
  - gzip container bytes (the decompressed content is compared)
  - the creation date / ID of PDFs (eddy_quad's qc.pdf)
Everything else must match exactly: there are no numeric tolerances. Two
runs of the same case on the same commit (CPU eddy, -set_seed) are
byte-identical apart from the noise above.

Usage (with a venv that has numpy + nibabel, for image diagnostics):
    python scripts/eddy_regression/compare_runs.py <ref_run_dir> <new_run_dir> [-v] [--ignore GLOB ...]

Exit code 0 when everything matches, 1 otherwise.
"""

import argparse
import fnmatch
import gzip
import json
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare_logs  # noqa: E402

LOG_NAME = "commands.jsonl"

# Run bookkeeping that differs between any two runs (timings, absolute paths,
# the cwd the run was started from). The command log is compared separately.
DEFAULT_IGNORE = [
    LOG_NAME,
    "stdout.txt",
    "*/log.txt",  # mrtrix scratch log
    "*/command.txt",  # mrtrix: full command line
    "*/cwd.txt",  # mrtrix: cwd of the run
]

PDF_VOLATILE = re.compile(
    rb"/(CreationDate|ModDate) \(D:[^)]*\)|/ID \[<[0-9a-fA-F]+> ?<[0-9a-fA-F]+>\]"
)


@dataclass
class Run:
    root: Path
    replacements: list[tuple[str, str]] = field(default_factory=list)

    def normalise(self, text: str) -> str:
        for old, new in self.replacements:
            text = text.replace(old, new)
        return text


def load_run(root: Path) -> Run:
    root = root.resolve()
    log = root / LOG_NAME
    if not log.is_file():
        sys.exit(f"{log} not found: not a run dir made by scripts/eddy_regression/designer")
    records = [json.loads(line) for line in log.read_text().splitlines() if line.strip()]
    header = next((r for r in records if r["kind"] == "header"), {})
    return Run(root, compare_logs.replacements_for(root, header, records))


def list_files(root: Path, ignore: list[str]) -> tuple[set[str], set[str]]:
    files, ignored = set(), set()
    for p in root.rglob("*"):
        if p.is_dir():
            continue
        rel = p.relative_to(root).as_posix()
        if any(fnmatch.fnmatch(rel, g) or fnmatch.fnmatch(p.name, g) for g in ignore):
            ignored.add(rel)
        else:
            files.add(rel)
    return files, ignored


def _decode_text(data: bytes) -> str | None:
    if b"\0" in data:
        return None
    try:
        return data.decode("utf-8")
    except UnicodeDecodeError:
        return None


def _split_mif(data: bytes) -> tuple[list[str], bytes]:
    """Split a .mif into (header lines without 'file:', voxel bytes)."""
    end = data.index(b"\nEND\n") + len(b"\nEND\n")
    lines = data[:end].decode("utf-8").splitlines()
    offset = None
    kept = []
    for line in lines:
        if line.startswith("file:"):
            parts = line.split()
            if parts[1] != ".":
                raise ValueError(f"external data file not supported: {line}")
            offset = int(parts[2])
        else:
            kept.append(line)
    if offset is None:
        raise ValueError("no 'file:' line in mif header")
    return kept, data[offset:]


def _text_diff(a: str, b: str, limit: int = 12) -> str:
    import difflib

    diff = list(
        difflib.unified_diff(a.splitlines(), b.splitlines(), "ref", "new", lineterm="", n=0)
    )
    shown = [d[:200] for d in diff[2 : 2 + limit]]
    more = len(diff) - 2 - limit
    return "\n".join(shown + ([f"... {more} more diff lines"] if more > 0 else []))


def _image_diagnostics(ref_path: Path, new_path: Path) -> str:
    """Best-effort description of how two images differ (for reporting only)."""
    try:
        import nibabel as nib
        import numpy as np
    except ImportError:
        return "(install numpy + nibabel for image diagnostics)"
    try:
        a, b = nib.load(ref_path), nib.load(new_path)
        notes = []
        if a.shape != b.shape:
            return f"shape {a.shape} vs {b.shape}"
        if not np.array_equal(a.affine, b.affine):
            notes.append(f"affine differs (max abs {np.abs(a.affine - b.affine).max():.3g})")
        if a.get_data_dtype() != b.get_data_dtype():
            notes.append(f"dtype {a.get_data_dtype()} vs {b.get_data_dtype()}")
        da, db = np.asarray(a.dataobj), np.asarray(b.dataobj)
        if np.array_equal(da, db, equal_nan=True):
            notes.append("voxels identical")
            ha, hb = a.header, b.header
            keys = [k for k in ha if k in hb and not np.array_equal(ha[k], hb[k])]
            if keys:
                notes.append(f"header fields differ: {', '.join(keys)}")
        else:
            diff = np.abs(da.astype(np.float64) - db.astype(np.float64))
            n = int(np.count_nonzero(diff > 0))
            notes.append(
                f"voxels differ: {n}/{diff.size} ({100 * n / diff.size:.2g}%), max abs {np.nanmax(diff):.3g}"
            )
        return "; ".join(notes)
    except Exception as exc:  # diagnostics must never break the comparison
        return f"(could not load as image: {exc})"


def compare_file(rel: str, ref: Run, new: Run) -> tuple[str, str]:
    """Return (status, detail). status: same | normalised | different."""
    pa, pb = ref.root / rel, new.root / rel
    a, b = pa.read_bytes(), pb.read_bytes()
    if a == b:
        return "same", ""

    kind = ""
    if rel.endswith(".gz"):
        try:
            a, b = gzip.decompress(a), gzip.decompress(b)
        except (OSError, EOFError) as exc:
            return "different", f"gzip: {exc}"
        if a == b:
            return "normalised", "gzip container only"
        kind = "gz "

    name = rel[:-3] if rel.endswith(".gz") else rel

    if name.endswith(".mif"):
        try:
            ha, da = _split_mif(a)
            hb, db = _split_mif(b)
        except (ValueError, UnicodeDecodeError) as exc:
            return "different", f"could not parse mif: {exc}"
        na = [ref.normalise(line) for line in ha]
        nb = [new.normalise(line) for line in hb]
        problems = []
        if na != nb:
            problems.append("header differs:\n" + _text_diff("\n".join(na), "\n".join(nb)))
        if da != db:
            problems.append(f"voxel data differs ({len(da)} vs {len(db)} bytes)")
        if problems:
            return "different", "\n".join(problems)
        return "normalised", "mif header paths only"

    if name.endswith(".pdf"):
        if PDF_VOLATILE.sub(b"", a) == PDF_VOLATILE.sub(b"", b):
            return "normalised", "pdf creation date only"
        return "different", "pdf content differs"

    ta, tb = _decode_text(a), _decode_text(b)
    if ta is not None and tb is not None:
        na, nb = ref.normalise(ta), new.normalise(tb)
        if na == nb:
            return "normalised", f"{kind}paths only"
        return "different", _text_diff(na, nb)

    if name.endswith(".nii"):
        return "different", _image_diagnostics(pa, pb)
    return "different", f"{kind}binary content differs ({len(a)} vs {len(b)} bytes)"


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("ref", type=Path, help="reference run dir (e.g. from main)")
    parser.add_argument("new", type=Path, help="run dir to check")
    parser.add_argument(
        "--ignore", action="append", default=[], help="extra glob of paths to skip (repeatable)"
    )
    parser.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="also list files that matched after normalising",
    )
    ns = parser.parse_args()

    ref, new = load_run(ns.ref), load_run(ns.new)
    ignore = DEFAULT_IGNORE + ns.ignore
    failed = False

    print("== command log")
    if compare_logs.main_compare(ref.root / LOG_NAME, new.root / LOG_NAME) != 0:
        failed = True

    print("\n== files")
    files_a, ign_a = list_files(ref.root, ignore)
    files_b, ign_b = list_files(new.root, ignore)
    missing = sorted(files_a - files_b)
    extra = sorted(files_b - files_a)
    counts = {"same": 0, "normalised": 0, "different": 0}
    for rel in sorted(files_a & files_b):
        status, detail = compare_file(rel, ref, new)
        counts[status] += 1
        if status == "different":
            failed = True
            print(f"DIFFERENT  {rel}")
            for line in detail.splitlines():
                print(f"    {line}")
        elif status == "normalised" and ns.verbose:
            print(f"ok*        {rel}  ({detail})")
    for rel in missing:
        print(f"MISSING    {rel}  (in ref only)")
    for rel in extra:
        print(f"EXTRA      {rel}  (in new only)")
    failed = failed or bool(missing or extra)

    print(
        f"\nfiles: {counts['same']} identical, {counts['normalised']} identical after normalising"
        f"{'' if ns.verbose else ' (-v to list)'}, {counts['different']} different, "
        f"{len(missing)} missing, {len(extra)} extra, {len(ign_a | ign_b)} ignored"
    )
    print("RESULT: MATCH" if not failed else "RESULT: MISMATCH")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
