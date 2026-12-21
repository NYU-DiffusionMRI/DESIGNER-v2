"""Compare two command logs written by scripts/eddy_regression/designer.

Location-dependent paths are normalised before diffing, so a run of main
from the main checkout and a run of a branch from a worktree, started from
different dirs and reading inputs from different copies, still compare:
  <RUN>       the run dir: where it is now and where it was when the run was
              made (parent of -scratch), so archived/moved runs still compare
  <IN0>, ...  each distinct dir of input files named in the designer arguments,
              numbered in order of appearance (same arguments -> same numbers)
  <CWD>       the dir the run was started from
  <CHECKOUT>  the checkout designer2 was imported from
  <VENV>      the Python environment
  <HARNESS>   the dir of the harness runner (from run_case.json, if present)

Usage:
    python scripts/eddy_regression/compare_logs.py <ref/commands.jsonl> <new/commands.jsonl>

Exit code 0 when the normalised logs are identical, 1 otherwise.
"""

import argparse
import difflib
import json
import os
import sys
from pathlib import Path


def _launch_cwd(header: dict, records: list[dict]) -> str | None:
    if header.get("launch_cwd"):
        return header["launch_cwd"]
    # Logs from before launch_cwd was recorded: designer only changes into
    # the scratch dir after loading its inputs, so the first entry ran in the
    # launch dir.
    first = next((r for r in records if r["kind"] in ("command", "function")), None)
    return first["cwd"] if first else None


def _harness_dir(run_dir: Path) -> str | None:
    """Dir of the runner script recorded in run_case.json (cmd[1]), if any."""
    meta = run_dir / "run_case.json"
    if not meta.is_file():
        return None
    cmd = json.loads(meta.read_text()).get("cmd", [])
    return os.path.dirname(cmd[1]) if len(cmd) > 1 else None


def recorded_run_root(argv: list[str], launch_cwd: str | None = None) -> str | None:
    """Where the run dir was when the run was made: the parent of -scratch.

    Paths baked into the outputs point there, even after the run dir has been
    moved or copied (e.g. a baseline archived elsewhere).
    """
    for flag, value in zip(argv, argv[1:], strict=False):
        if flag == "-scratch":
            if launch_cwd and not os.path.isabs(value):
                value = os.path.join(launch_cwd, value)
            return os.path.dirname(os.path.normpath(value))
    return None


def _input_dirs(argv: list[str], run_root: str | None, launch_cwd: str | None) -> list[str]:
    """Distinct dirs of the files named in the arguments, outside the run dir, in order."""
    dirs: list[str] = []
    for arg in argv:
        for part in arg.split(","):
            if "/" not in part or part.startswith("-"):
                continue
            if launch_cwd and not os.path.isabs(part):
                part = os.path.join(launch_cwd, part)
            d = os.path.dirname(os.path.normpath(part))
            if run_root and (d == run_root or d.startswith(run_root + os.sep)):
                continue  # -scratch / output paths: covered by <RUN>
            if d not in dirs:
                dirs.append(d)
    return dirs


def replacements_for(
    run_dir: Path, header: dict, records: list[dict] | None = None
) -> list[tuple[str, str]]:
    """Path -> placeholder pairs for one run, longest path first.

    When two placeholders name the same path, the later assignment below
    wins: <RUN> > <INn> > <CWD> > <CHECKOUT> > <VENV> > <HARNESS>.
    """
    argv = header.get("argv", [])
    launch_cwd = _launch_cwd(header, records or [])
    recorded = recorded_run_root(argv, launch_cwd)
    pairs: dict[str, str] = {}

    def put(path: str | None, placeholder: str) -> None:
        if path:
            for p in {os.path.normpath(path), os.path.realpath(path)}:
                if p != os.sep:
                    pairs[p] = placeholder

    put(_harness_dir(run_dir), "<HARNESS>")
    put(header.get("venv"), "<VENV>")
    put(header.get("checkout"), "<CHECKOUT>")
    put(launch_cwd, "<CWD>")
    for i, d in enumerate(_input_dirs(argv, recorded, launch_cwd)):
        put(d, f"<IN{i}>")
    put(recorded, "<RUN>")
    put(str(run_dir.resolve()), "<RUN>")
    # Longest first, so a path is never half-replaced by a shorter prefix.
    return sorted(pairs.items(), key=lambda kv: -len(kv[0]))


def load(log_path: Path) -> tuple[dict, list[str]]:
    records = [json.loads(line) for line in log_path.read_text().splitlines() if line.strip()]
    header = next((r for r in records if r["kind"] == "header"), {})
    replacements = replacements_for(log_path.parent, header, records)

    def norm(text: str) -> str:
        for old, new in replacements:
            text = text.replace(old, new)
        return text

    lines = []
    for r in records:
        if r["kind"] == "command":
            cmd = r["cmd"] if isinstance(r["cmd"], str) else " ".join(r["cmd"])
            lines.append(f"[cwd {norm(r['cwd'])}] {norm(cmd)}")
        elif r["kind"] == "function":
            args = ", ".join(r["args"] + [f"{k}={v}" for k, v in r["kwargs"].items()])
            lines.append(f"[cwd {norm(r['cwd'])}] FN {r['fn']}({norm(args)})")
        elif r["kind"] == "exit":
            lines.append(f"EXIT {r['code']}")
    return header, lines


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("ref", type=Path)
    parser.add_argument("new", type=Path)
    ns = parser.parse_args()
    return main_compare(ns.ref, ns.new)


def main_compare(ref_log: Path, new_log: Path) -> int:
    ref_header, ref_lines = load(ref_log)
    new_header, new_lines = load(new_log)

    for name, h in (("ref", ref_header), ("new", new_header)):
        dirty = " (uncommitted changes)" if h.get("designer2_dirty") else ""
        print(f"{name}: designer2={h.get('designer2')} git={h.get('git')}{dirty}")

    diff = list(difflib.unified_diff(ref_lines, new_lines, "ref", "new", lineterm="", n=2))
    if not diff:
        print(f"IDENTICAL: {len(ref_lines)} entries")
        return 0
    print("\n".join(diff))
    print(f"DIFFERENT: ref {len(ref_lines)} entries, new {len(new_lines)} entries")
    return 1


if __name__ == "__main__":
    sys.exit(main())
