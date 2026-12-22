"""Run named eddy regression cases against a given checkout of DESIGNER.

Each case is a fixed designer command line on test data, so a run of main and
a run of a refactor branch are made with exactly the same arguments. Runs go
through the logging `designer` runner next to this file; compare them with
compare_runs.py.

Usage:
    python scripts/eddy_regression/run_case.py --checkout <repo> --out <dir> CASE [CASE ...]
    python scripts/eddy_regression/run_case.py --list

  --checkout  the checkout to test: its .venv is used, and designer2 is imported
              from it. The run is started from this dir.
  --out       parent dir for the runs: each case goes to <out>/<CASE>/
  --data      dir holding the test datasets (D2, D5, ...). Default: tests/data
              of the checkout holding this script. Paths of the data are
              normalised by the comparison, so either checkout's copy is fine.
  --gnc-coeff gradient coefficient file for the *_gnc cases (default:
              data/coeff_AC506.grad of the checkout; its sha256 is saved
              in each run's run_case.json, which the comparison checks)
  -j N        run up to N cases at once (default 1)

Inputs the test data lacks (e.g. a reverse-PE DWI series for -rpe_all) are
generated into <out>/_inputs/ before any case runs, by byte copies and JSON
edits only (no MRtrix, so no command history or timestamps in them): they are
identical for every run. Their sha256 is saved in each run's run_case.json.

Example:
    python scripts/eddy_regression/run_case.py --checkout /workspaces/DESIGNER-v2 \\
        --out /path/to/eddy_baseline/main D2_pair D5_pair_fakeb
"""

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
RUNNER = HERE / "designer"
DEFAULT_DATA = HERE.parent.parent / "tests" / "data"
# Scanner gradient coefficient file for the GNC cases. Not in the repo: it lives
# in data/ (gitignored); its checksum is recorded with each run.
DEFAULT_GNC_COEFF = HERE.parent.parent / "data" / "coeff_AC506.grad"
GNC_COEFF = DEFAULT_GNC_COEFF  # set from --gnc-coeff
DERIVED = Path("/nonexistent")  # set in main(): <out>/_inputs, see build_derived()


def build_derived(data: Path, derived: Path) -> None:
    """Generate inputs that tests/data lacks, deterministically.

    D2_rpe_all/: a "reverse-PE" copy of the D2 meso series for -rpe_all.
    run_eddy's rpe_all branch loads it with the main data's gradient table
    (its own bval/bvec are never read), so it needs the same volume count as
    the main input: the cases use the meso series alone (23 vols, 3 b0s).
    The voxels are a byte copy of the forward series; only the sidecar's
    PhaseEncodingDirection is flipped (j- -> j). Physically meaningless (topup
    sees identical images, so the field is ~0), but it runs every step of
    the branch, which is all a regression baseline needs.
      meso_rpe.nii.gz + meso_rpe.json  BIDS route (both sidecars present)
      meso2_rpe.nii.gz (no sidecar)    no-sidecar route, paired with meso_ds2

    D2_rpe_pair/: a 4D -rpe_pair image for the no-sidecar route's multi-b0
    branches (pa_ds2 is a single 3D b0). -rpe_pair takes b0 volumes only (3D, or
    4D with one or more b0s), so this holds just the b0s of meso_ds2.
      meso2_rpe_b0s.nii  the 3 b0s of meso_ds2 (mrconvert -coord 3), with no
                         sidecar, .bval or .bvec: every volume is taken as b=0
      meso_rpe_b0s.nii   the 3 b0s of meso_ds, with a copy of pa_ds.json as its
      + .json            sidecar (PE j, the reverse of meso_ds): the BIDS route

    D5_rpe_pair/: rpe_ds_wo_bids.nii.gz, a copy of D5/rpe_ds without its sidecar,
    for the -rpe_pair no-sidecar route with variable-TE input.
    """
    out = derived / "D2_rpe_all"
    if out.exists():
        shutil.rmtree(out)  # never reuse stale or hand-edited files
    out.mkdir(parents=True)

    shutil.copyfile(data / "D2" / "meso_ds.nii.gz", out / "meso_rpe.nii.gz")
    sidecar = json.loads((data / "D2" / "meso_ds.json").read_text())
    if sidecar.get("PhaseEncodingDirection") != "j-":
        raise RuntimeError(
            f"expected PhaseEncodingDirection j- in D2/meso_ds.json, got {sidecar.get('PhaseEncodingDirection')!r}"
        )
    sidecar["PhaseEncodingDirection"] = "j"
    (out / "meso_rpe.json").write_text(json.dumps(sidecar, indent=4, sort_keys=True) + "\n")

    if (data / "D2" / "meso_ds2.json").exists():
        raise RuntimeError(
            "D2/meso_ds2 unexpectedly has a sidecar: the no-sidecar route would not be used"
        )
    shutil.copyfile(data / "D2" / "meso_ds2.nii.gz", out / "meso2_rpe.nii.gz")

    out = derived / "D2_rpe_pair"
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    bvals = (data / "D2" / "meso_ds2.bval").read_text().split()
    b0_idx = [str(i) for i, b in enumerate(bvals) if float(b) == 0]
    if len(b0_idx) < 2:
        raise RuntimeError(f"expected several b0s in D2/meso_ds2.bval, got {b0_idx}")
    subprocess.run(
        ["mrconvert", "-quiet", str(data / "D2" / "meso_ds2.nii.gz"),
         "-coord", "3", ",".join(b0_idx), str(out / "meso2_rpe_b0s.nii")],
        check=True,
    )  # fmt: skip

    bvals = (data / "D2" / "meso_ds.bval").read_text().split()
    b0_idx = [str(i) for i, b in enumerate(bvals) if float(b) == 0]
    if len(b0_idx) < 2:
        raise RuntimeError(f"expected several b0s in D2/meso_ds.bval, got {b0_idx}")
    subprocess.run(
        ["mrconvert", "-quiet", str(data / "D2" / "meso_ds.nii.gz"),
         "-coord", "3", ",".join(b0_idx), str(out / "meso_rpe_b0s.nii")],
        check=True,
    )  # fmt: skip
    shutil.copyfile(data / "D2" / "pa_ds.json", out / "meso_rpe_b0s.json")

    out = derived / "D5_rpe_pair"
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    shutil.copyfile(data / "D5" / "rpe_ds.nii.gz", out / "rpe_ds_wo_bids.nii.gz")


# Each case returns (options, comma-separated input DWIs).


def _d2_pair(d: Path) -> tuple[list[str], str]:
    # Same as tests/test_e2e_meso_eddy.py
    opts = [
        "-set_seed", "-eddy", "-eddy_device", "cpu",
        "-rpe_pair", f"{d}/D2/pa_ds.nii.gz",
    ]  # fmt: skip
    return opts, f"{d}/D2/meso_ds.nii.gz,{d}/D2/research_ds.nii.gz"


def _d2_none(d: Path) -> tuple[list[str], str]:
    # rpe_none: no topup; PE direction / readout time from the BIDS sidecars
    opts = ["-set_seed", "-eddy", "-eddy_device", "cpu", "-rpe_none"]
    return opts, f"{d}/D2/meso_ds.nii.gz,{d}/D2/research_ds.nii.gz"


def _d2_none_wo_bids(d: Path) -> tuple[list[str], str]:
    # rpe_none without sidecars (the *2 copies, as in tests/test_e2e_meso_eddy_wo_bids.py):
    # -pe_dir / -pf from the CLI, so run_eddy passes pe_dir to eddy itself
    opts = ["-set_seed", "-eddy", "-eddy_device", "cpu", "-rpe_none", "-pf", "6/8", "-pe_dir", "AP"]
    return opts, f"{d}/D2/meso_ds2.nii.gz,{d}/D2/research_ds2.nii.gz"


def _d2_pair_wo_bids(d: Path) -> tuple[list[str], str]:
    # rpe_pair, no-sidecar route with a single 3D RPE b0 (as in
    # tests/test_e2e_meso_eddy_wo_bids.py): hand-built topup_acqp.txt (readout 0.1)
    opts = [
        "-set_seed", "-eddy", "-eddy_device", "cpu",
        "-rpe_pair", f"{d}/D2/pa_ds2.nii.gz", "-pf", "6/8", "-pe_dir", "AP",
    ]  # fmt: skip
    return opts, f"{d}/D2/meso_ds2.nii.gz,{d}/D2/research_ds2.nii.gz"


def _d2_pair_wo_bids_dn_dg(d: Path) -> tuple[list[str], str]:
    # rpe_pair, no-sidecar route + -denoise -degibbs with a 4D RPE image of 3 b0s
    # and no gradient table: all volumes taken as b=0, per-b0 degibbs,
    # population_template rigid average, crop/clean, topup input for several b0s
    opts = [
        "-set_seed", "-denoise", "-degibbs", "-eddy", "-eddy_device", "cpu",
        "-rpe_pair", f"{DERIVED}/D2_rpe_pair/meso2_rpe_b0s.nii", "-pf", "6/8", "-pe_dir", "AP",
    ]  # fmt: skip
    return opts, f"{d}/D2/meso_ds2.nii.gz"


def _d2_pair_dn_dg(d: Path) -> tuple[list[str], str]:
    # rpe_pair, BIDS route + -denoise -degibbs with a 4D RPE image of 3 b0s and
    # its own sidecar (no gradient table): the BIDS half's multi-b0 branches
    opts = [
        "-set_seed", "-denoise", "-degibbs", "-eddy", "-eddy_device", "cpu",
        "-rpe_pair", f"{DERIVED}/D2_rpe_pair/meso_rpe_b0s.nii",
    ]  # fmt: skip
    return opts, f"{d}/D2/meso_ds.nii.gz"


def _d2_pair_dg(d: Path) -> tuple[list[str], str]:
    # rpe_pair + -degibbs with a single 3D RPE b0: topup input degibbsed as a pair
    opts, inputs = _d2_pair(d)
    return ["-degibbs", *opts], inputs


def _d2_pair_gnc_dg(d: Path) -> tuple[list[str], str]:
    # rpe_pair + GNC + -degibbs: the PE b0 is already degibbsed (working.mif),
    # so only the single RPE b0 is degibbsed before the pair is built
    opts, inputs = _d2_pair_gnc(d)
    return ["-degibbs", *opts], inputs


def _d2_pair_gnc(d: Path) -> tuple[list[str], str]:
    # GNC pre-correction (default tortoise backend) + rpe_pair: run_eddy gets the
    # GNC-corrected rpe_pair and composes the GNC warp with eddy's dfields
    opts = [*_d2_pair(d)[0], "-gnc_grad_coeff", str(GNC_COEFF)]
    return opts, _d2_pair(d)[1]


def _d2_none_gnc(d: Path) -> tuple[list[str], str]:
    # GNC pre-correction + rpe_none
    opts = [*_d2_none(d)[0], "-gnc_grad_coeff", str(GNC_COEFF)]
    return opts, _d2_none(d)[1]


def _d2_header(d: Path) -> tuple[list[str], str]:
    # rpe_header on plain D2. On main the branch fails at its first command (see
    # CASES notes), before the PE info is read, so a mixed-PE input would not run
    # any further. Once fixed, switch this to a generated single series whose
    # header pe_scheme has vol0 = AP b0 (j-) and vol1 = PA b0 (j).
    opts = [*_d2_none(d)[0][:-1], "-rpe_header"]
    return opts, _d2_none(d)[1]


def _d2_all(d: Path) -> tuple[list[str], str]:
    # rpe_all, BIDS route: PE scheme from both sidecars, per-volume readout times;
    # eddy on 2N volumes, then Jacobian-weighted recombination of each pair
    opts = [
        "-set_seed",
        "-eddy",
        "-eddy_device",
        "cpu",
        "-rpe_all",
        f"{DERIVED}/D2_rpe_all/meso_rpe.nii.gz",
    ]
    return opts, f"{d}/D2/meso_ds.nii.gz"


def _d2_all_wo_bids(d: Path) -> tuple[list[str], str]:
    # rpe_all, no-sidecar route: hand-built topup_acqp.txt (readout 0.1) and
    # write_rpe_all_pe_scheme(); -pe_dir/-pf from the CLI
    opts = [
        "-set_seed", "-eddy", "-eddy_device", "cpu",
        "-rpe_all", f"{DERIVED}/D2_rpe_all/meso2_rpe.nii.gz", "-pf", "6/8", "-pe_dir", "AP",
    ]  # fmt: skip
    return opts, f"{d}/D2/meso_ds2.nii.gz"


def _d2_all_dn_dg(d: Path) -> tuple[list[str], str]:
    # rpe_all (BIDS route) + -denoise -degibbs: with several RPE b0s this takes
    # the per-b0 degibbs and the population_template rigid-average branches
    opts, inputs = _d2_all(d)
    return ["-set_seed", "-denoise", "-degibbs", *opts[1:]], inputs


def _d5_pair_fakeb(d: Path) -> tuple[list[str], str]:
    # Same as tests/test_e2e_complex_data.py
    opts = [
        "-set_seed", "-denoise", "-shrinkage", "frob",
        "-phase", f"{d}/D5/phase1_ds.nii.gz,{d}/D5/phase2_ds.nii.gz",
        "-degibbs", "-eddy", "-eddy_device", "cpu",
        "-rpe_pair", f"{d}/D5/rpe_ds.nii.gz",
        "-eddy_fakeb", "0.85,1.2", "-rpe_te", "60", "-bshape", "1,0.6",
        "-echo_time", "0.06,0.078", "-normalize",
    ]  # fmt: skip
    return opts, f"{d}/D5/dwi1_ds.nii.gz,{d}/D5/dwi2_ds.nii.gz"


def _d5_pair_fakeb_swapped(d: Path) -> tuple[list[str], str]:
    # D5_pair_fakeb with the two series swapped, so the series at the RPE echo time
    # (dwi1, 60 ms) comes second. Before #190 topup paired the RPE b0 with the first
    # b0 of the whole input (dwi2, 78 ms); now with dwi1's first b0 (volume 37).
    opts = [
        "-set_seed", "-denoise", "-shrinkage", "frob",
        "-phase", f"{d}/D5/phase2_ds.nii.gz,{d}/D5/phase1_ds.nii.gz",
        "-degibbs", "-eddy", "-eddy_device", "cpu",
        "-rpe_pair", f"{d}/D5/rpe_ds.nii.gz",
        "-eddy_fakeb", "1.2,0.85", "-rpe_te", "60", "-bshape", "0.6,1",
        "-echo_time", "0.078,0.06", "-normalize",
    ]  # fmt: skip
    return opts, f"{d}/D5/dwi2_ds.nii.gz,{d}/D5/dwi1_ds.nii.gz"


def _d5_pair_fakeb_swapped_sidecar(d: Path) -> tuple[list[str], str]:
    # D5_pair_fakeb_swapped without -rpe_te: the RPE echo time comes from rpe_ds.json
    # (EchoTime 0.06). Same outputs as D5_pair_fakeb_swapped. On main (d2c9adf) it
    # exits 1: variable-TE input required -rpe_te.
    opts, inputs = _d5_pair_fakeb_swapped(d)
    i = opts.index("-rpe_te")
    return [*opts[:i], *opts[i + 2 :]], inputs


def _d5_pair_fakeb_swapped_wo_bids(d: Path) -> tuple[list[str], str]:
    # D5_pair_fakeb_swapped with an -rpe_pair image that has no sidecar: the
    # no-sidecar route, with the RPE echo time from -rpe_te (60 ms -> dwi1).
    opts, inputs = _d5_pair_fakeb_swapped(d)
    i = opts.index("-rpe_pair")
    opts[i + 1] = f"{DERIVED}/D5_rpe_pair/rpe_ds_wo_bids.nii.gz"
    return opts, inputs


# name -> (description, function building (options, inputs)[, expected exit code])
#
# Known failures on main (d2c9adf), kept as cases so the refactor preserves
# behaviour up to the failure point; the comparison also checks the exit code:
#   - rpe_header (D2_header): eddy/frozen.py runs `mrinfo -export_pe_table working.mif <file>`
#     (option before the image), so mrinfo tries to write to working.mif -> exit 1
#     at the branch's first command (since #81). Also, a real mixed-PE input
#     cannot load without -pe_dir, which then overrides the header PE for eddy.
# Extra environment per case, for tools that are not deterministic otherwise.
# Applied to main and branch runs alike (and recorded in run_case.json).
#   population_template (-denoise with several RPE b0s): its multi-threaded
#   rigid registration sums floats in a varying order, so the template differs
#   slightly between identical runs and the difference propagates through topup,
#   eddy and every output. MRTRIX_RNG_SEED does not help; one thread does.
CASE_ENV = {
    "D2_all_dn_dg": {"MRTRIX_NTHREADS": "1"},
    "D2_pair_wo_bids_dn_dg": {"MRTRIX_NTHREADS": "1"},
    "D2_pair_dn_dg": {"MRTRIX_NTHREADS": "1"},
}

CASES = {
    "D2_pair": ("rpe_pair, single eddy run (D2 meso)", _d2_pair),
    "D2_none": ("rpe_none, PE info from BIDS sidecars (D2 meso)", _d2_none),
    "D2_none_wo_bids": ("rpe_none, no sidecars: -pe_dir/-pf from CLI (D2 meso)", _d2_none_wo_bids),
    "D2_header": ("rpe_header (D2 meso)", _d2_header, 1),
    "D2_all": ("rpe_all, BIDS route (D2 meso + generated reverse-PE copy)", _d2_all),
    "D2_all_wo_bids": (
        "rpe_all, no-sidecar route: -pe_dir/-pf from CLI (D2 meso2 + generated copy)",
        _d2_all_wo_bids,
    ),
    "D2_all_dn_dg": (
        "rpe_all + denoise + degibbs: multi-RPE-b0 branches (D2 meso + generated copy)",
        _d2_all_dn_dg,
    ),
    "D2_pair_gnc": ("rpe_pair + GNC (tortoise backend, --gnc-coeff) (D2 meso)", _d2_pair_gnc),
    "D2_none_gnc": ("rpe_none + GNC (tortoise backend, --gnc-coeff) (D2 meso)", _d2_none_gnc),
    "D5_pair_fakeb": ("rpe_pair + eddy_fakeb, variable TE/b-shape (D5 complex)", _d5_pair_fakeb),
    "D5_pair_fakeb_swapped": (
        "D5_pair_fakeb with the series swapped: RPE TE matches the 2nd series (#190)",
        _d5_pair_fakeb_swapped,
    ),
    "D5_pair_fakeb_swapped_sidecar": (
        "D5_pair_fakeb_swapped, RPE echo time from the sidecar (no -rpe_te) (#190)",
        _d5_pair_fakeb_swapped_sidecar,
    ),
    "D5_pair_fakeb_swapped_wo_bids": (
        "D5_pair_fakeb_swapped, no-sidecar -rpe_pair image, TE from -rpe_te (#190)",
        _d5_pair_fakeb_swapped_wo_bids,
    ),
    "D2_pair_wo_bids": (
        "rpe_pair, no-sidecar route, single 3D RPE b0: -pe_dir/-pf from CLI (D2 meso2)",
        _d2_pair_wo_bids,
    ),
    "D2_pair_wo_bids_dn_dg": (
        "rpe_pair, no-sidecar route + denoise + degibbs, 4D RPE of 3 b0s (D2 meso2 + generated)",
        _d2_pair_wo_bids_dn_dg,
    ),
    "D2_pair_dn_dg": (
        "rpe_pair, BIDS route + denoise + degibbs, 4D RPE of 3 b0s (D2 meso + generated)",
        _d2_pair_dn_dg,
    ),
    "D2_pair_dg": ("rpe_pair + degibbs, single 3D RPE b0 (D2 meso)", _d2_pair_dg),
    "D2_pair_gnc_dg": ("rpe_pair + GNC + degibbs, single 3D RPE b0 (D2 meso)", _d2_pair_gnc_dg),
}


def run_case(name: str, checkout: Path, out_root: Path, data: Path) -> tuple[str, int, float]:
    python = checkout / ".venv" / "bin" / "python"
    run_dir = out_root / name
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True)

    opts, inputs = CASES[name][1](data)
    # Same order as tests/e2e_runners.py: options, -mask/-scratch/-nocleanup, input, output.
    args = [
        *opts,
        "-mask",
        "-scratch",
        str(run_dir / "proc"),
        "-nocleanup",
        inputs,
        str(run_dir / "dwi_designer.nii"),
    ]
    cmd = [str(python), str(RUNNER), *args]

    env = dict(
        os.environ, DESIGNER_CMD_LOG=str(run_dir / "commands.jsonl"), **CASE_ENV.get(name, {})
    )
    meta = {"case": name, "cmd": cmd, "cwd": str(checkout), "env": CASE_ENV.get(name, {})}
    if str(GNC_COEFF) in args:
        meta["gnc_coeff_sha256"] = hashlib.sha256(GNC_COEFF.read_bytes()).hexdigest()
    derived_used = sorted(
        f for part in args for p in part.split(",") if DERIVED in Path(p).parents
        for f in (Path(p), Path(p.removesuffix(".nii.gz") + ".json")) if f.is_file()
    )  # fmt: skip
    if derived_used:
        meta["generated_inputs_sha256"] = {
            str(f.relative_to(DERIVED)): hashlib.sha256(f.read_bytes()).hexdigest()
            for f in derived_used
        }
    (run_dir / "run_case.json").write_text(json.dumps(meta, indent=2))
    start = time.time()
    with open(run_dir / "stdout.txt", "w") as out:
        code = subprocess.run(
            cmd, cwd=checkout, env=env, stdout=out, stderr=subprocess.STDOUT
        ).returncode
    return name, code, time.time() - start


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("cases", nargs="*", metavar="CASE")
    parser.add_argument("--checkout", type=Path, help="checkout to test (uses its .venv)")
    parser.add_argument("--out", type=Path, help="parent dir for the runs")
    parser.add_argument("--data", type=Path, default=DEFAULT_DATA, help="dir holding D2, D5, ...")
    parser.add_argument(
        "--gnc-coeff",
        type=Path,
        default=DEFAULT_GNC_COEFF,
        help="gradient coefficient file for *_gnc cases",
    )
    parser.add_argument("-j", type=int, default=1, help="cases to run at once")
    parser.add_argument("--list", action="store_true", help="list the cases and exit")
    ns = parser.parse_args()

    if ns.list:
        for name, (desc, _, *rest) in CASES.items():
            note = f"  [expected exit {rest[0]}: known failure on main]" if rest and rest[0] else ""
            print(f"{name:20} {desc}{note}")
        return 0
    if not ns.cases or not ns.checkout or not ns.out:
        parser.error("give --checkout, --out and at least one CASE (or --list)")
    unknown = [c for c in ns.cases if c not in CASES]
    if unknown:
        parser.error(f"unknown case(s): {', '.join(unknown)}; see --list")

    checkout, out_root, data = ns.checkout.resolve(), ns.out.resolve(), ns.data.resolve()
    global GNC_COEFF
    GNC_COEFF = ns.gnc_coeff.resolve()
    if any(c.endswith("_gnc") for c in ns.cases) and not GNC_COEFF.is_file():
        parser.error(f"--gnc-coeff {GNC_COEFF} not found (needed by the *_gnc cases)")
    if not (checkout / ".venv" / "bin" / "python").is_file():
        parser.error(f"{checkout}/.venv/bin/python not found: run `uv sync` in the checkout")
    if not data.is_dir():
        parser.error(f"data dir {data} not found")

    global DERIVED
    DERIVED = out_root / "_inputs"
    build_derived(data, DERIVED)

    print(f"checkout {checkout}\ndata     {data}\nout      {out_root}")
    failed = False
    with ThreadPoolExecutor(max_workers=max(1, ns.j)) as pool:
        for name, code, secs in pool.map(lambda c: run_case(c, checkout, out_root, data), ns.cases):
            expected = CASES[name][2] if len(CASES[name]) > 2 else 0
            if code == expected:
                status = (
                    "ok" if code == 0 else f"ok (exit {code} as expected: known failure on main)"
                )
            else:
                status = f"FAILED (exit {code}, expected {expected}; see {out_root / name / 'stdout.txt'})"
                failed = True
            print(f"{name:20} {status}  [{secs / 60:.1f} min]")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
