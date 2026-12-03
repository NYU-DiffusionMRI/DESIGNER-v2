# End-to-End Testing Setup

This directory provides the end-to-end testing setup for DESIGNER-v2. It checks the full preprocessing pipeline on a variety of datasets and scenarios. These tests run automatically as part of the CI pipeline to help keep the pipeline stable and catch any bugs that might be introduced by future changes.

## Overview

The testing suite is designed to:
- Validate preprocessing steps. (denoising, degibbs, eddy correction, etc.)
- Test various input data configurations and scenarios.
- Ensure consistent results within the same platform. (e.g., Mac ARM64, and Windows x86_64)
- Ensure stable results across different platforms.
- Compare outputs against established benchmarks.
- Ease the process of updating benchmarks when app logic changes.

## Directory Structure

```
tests/
├── benchmark/               # Ground truth benchmark data
│   ├── D1_meso_nonsquare.json
│   ├── D1_meso_nonsquare_wo_bids.json
│   ├── D2_meso_eddy.json
│   └── ...
├── data/                   # Test datasets
│   ├── D1/                 # MESO non-square data
│   ├── D2/                 # MESO eddy data
│   └── ...
├── models/                 # ML models for testing
│   └── synthstrip_v7.3.2.pt
├── test_e2e_*.py           # Individual test modules for each benchmark
├── e2e_runners.py          # Base classes for test execution
├── e2e_runner_factory.py   # Factory functions for DESIGNER and TMI configurations
├── types.py                # Type definitions and validation
├── utils.py                # Common utility functions
└── tolerance_config.yaml   # Tolerance profiles for different datasets
```

## Test Datasets

The suite includes tests for multiple datasets with different characteristics:

1. **D1: MESO Non-Square**
   - Tests non-square matrix acquisition
   - Validates with and without BIDS metadata

2. **D2: MESO Eddy**
   - Focuses on eddy current correction
   - Tests both BIDS and non-BIDS workflows
   - Uses downsampled data (0.38 factor) for CI pipeline efficiency
   - Has specific tolerance profile due to downsampling effects

3. **D3: MESO Degibbs**
   - Validates Gibbs ringing correction
   - Tests partial Fourier acquisition

4. **D4: High Resolution**
   - Tests processing of high-resolution data
   - Validates memory management

5. **D5: Complex Data**
   - Tests multi-shell acquisitions
   - Validates multiple echo times
   - Uses downsampled data (0.38 factor) for CI pipeline efficiency
   - Has specific tolerance profile due to downsampling effects

6. **D6: HEAL Coronal**
   - Tests coronal acquisition
   - Uses downsampled data (0.5 factor)
   - Validates skull stripping using Freesurfer's synthstrip model

## Running Tests

### Prerequisites

Test dependencies are declared in the `dev` dependency group of `pyproject.toml` and are automatically installed in the Docker dev container. If not using the dev container, run the following command in the project root to install DESIGNER together with the test dependencies:
```bash
uv sync --locked
```

### Running Tests Locally

From the project root:
```bash
# Run all tests
uv run pytest -s -v [--no-cleanup] tests/

# Faster execution: run in parallel (recommended)
uv run pytest -s -v --dist loadscope -n $NUM_CORES [--no-cleanup] tests/

# Run a specific test module (e.g., D1 MESO non-square)
uv run pytest -s -v tests/test_e2e_D1_meso_nonsquare.py
```
- `--no-cleanup` option preserves temporary files (DESIGNER's `processing/` directory and TMI's `params/` directory) for debugging.
- `$NUM_CORES` is the number of cores to use for parallel execution. Can be set to `auto` to use all available cores.


## Benchmarks and Tolerances

### Benchmark Ground Truth

Benchmark data is stored as JSON files in `tests/benchmark/` and includes:
- **White matter ratio** measurements
- **B0 statistics** for different preprocessing steps (denoising, eddy correction, etc.)
- **FA statistics** for different models (DTI, DKI, WDKI)

cf.) B0 and FA statistics are computed from the same white matter ROI, two randomly drawn ROIs and one random voxel. Please refer to `tests/benchmark/D1_meso_nonsquare.json` for an example.

### Tolerance Configuration for Different Datasets

The `tolerance_config.yaml` file manages test tolerances counting benchmark variations across different platforms:
- Tolerances are constructed based on variations between Mac ARM64, Windows x86_64, and Linux x86_64.
- Higer tolerances are used for D2 and D5 datasets to account for platform variations due to downsampling effects.
- **Relative tolerances** are used for B0 statistics and **absolute tolerances** are used for FA statistics and white matter ratio.

### Updating Benchmarks

When DESIGNER or TMI app logic changes, **benchmarks for CI** may need to be updated. Since CircleCI uses Linux x86_64 platform, we need to generate benchmarks on the same platform. To do this, we will use Singularity on a HPC cluster.

1. Verify the code changes are correct and intended.
2. Build docker image including e2e test environment (`--target test`) and push to a personal Docker Hub:
   ```bash
   docker build \
      --platform=linux/amd64 \
      --build-context test-context=./tests \
      --target test \
      -t $PERSONAL_DOCKER_HUB_USERNAME/designer2:gen-benchmark \
      .

   docker push $PERSONAL_DOCKER_HUB_USERNAME/designer2:gen-benchmark
   ```
3. Run a Singularity container on the HPC (e.g. BigPurple):
   ```bash
   module load singularity/3.9.8

   # request a CPU node
   srun --partition=cpu_dev --cpus-per-task=4 --mem=64GB --time=4:00:00 --pty /bin/bash

   singularity pull designer2-e2e-test.sif docker://$PERSONAL_DOCKER_HUB_USERNAME/designer2:gen-benchmark

   mkdir benchmark_new

   # create 15GB overlay (writable layer)
   singularity overlay create --size 15360 e2e_overlay.img

   # run the container, mounting the benchmark_new directory. new bnechmark json files will be saved here.
   singularity shell --cleanenv --overlay e2e_overlay.img --bind ./benchmark_new:/app/tests/benchmark_new:rw designer2-e2e-test.sif
   ```

4. Now we are inside the container. Run the `generate_test_benchmark.py` script to generate new benchmark json files:
   ```bash
   cd /app

   # (optional) below is needed if `ModuleNotFoundError: No module named 'tests'` error occurs
   export PYTHONPATH=/app:$PYTHONPATH

   # e.g. $NUM_CORES = 8
   python tests/scripts/generate_test_benchmark.py --output-dir tests/benchmark_new --cores $NUM_CORES
   ```

5. Copy-paste (`scp` or `rsync`) the new benchmarks to the `tests/benchmark/` directory in the local machine's development environment.

Notes: `generate_test_benchmark.py` script usage:

```bash
# Generate all benchmarks
python tests/scripts/generate_test_benchmark.py --cores $NUM_CORES --output-dir tests/benchmark

# Generate benchmark for specific benchmarks (e.g., D1_wo_bids and D2)
python tests/scripts/generate_test_benchmark.py --benchmarks D1_wo_bids D2 --cores $NUM_CORES --output-dir tests/benchmark

# For more details
python tests/scripts/generate_test_benchmark.py --help
```

## Adding a New E2E Test Configuration

1. Create test data in `tests/data/` (DWI files, ROI masks, etc. in **.nii.gz** format).
2. Create factory function in `e2e_runner_factory.py` for the new test configuration.
3. Add benchmark saving logic in `tests/scripts/generate_test_benchmark.py`.
4. Generate benchmark data in `tests/benchmark/` following the [Updating Benchmarks](#updating-benchmarks) section.
5. Add test module following existing patterns (prefix with `test_e2e_`).
6. Update tolerance configuration as needed experimenting on different platforms.

## Scripts

Helper scripts in `scripts/` (in the project root):
- `generate_test_benchmark.py`: Generate/update benchmark data when app logic changes.
- `download_freesurfer_synthstrip.sh`: Download Freesurfer's deep learning based synthstrip model for D6 skull stripping.

## Notes

- Sythnstrip model (`tests/models/synthstrip_v7.3.2.pt`), which is used for D6 skull stripping, is downloaded by running `bash scripts/download_freesurfer_synthstrip.sh`


## Rician tensor and SH tests

Run the optional tensor mean-model tests and installed CLI checks in the development container:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 SMI_BLAS_THREADS=1 \
  python -m pytest -q tests/test_rician_tensor.py tests/test_tmi_rician_exp.py \
  tests/test_tmi_rician_clip.py tests/test_tmi_rician_sh.py tests/test_tmi_sh.py \
  tests/test_clipped_sh.py tests/test_rician_sh.py tests/test_sh_correction_options.py
```

The tensor tests use an independent hypergeometric Rician mean and a numerical
Jacobian fit, recover known unconstrained tensors (including negative eigenvalues
and kurtosis), exercise sigma=0 and voxel-specific gradients, and compare serial
and parallel voxel ordering. CLI tests cover DTI/DKI/WDKI, combined SH/SMI runs,
multi-TE and GNC, estimator selection, expectation precedence, ignored constraints/AKC,
and explicit rejection of deferred expectation-refinement combinations.
Clipped-input equivalence tests check both `-RicianClipMax` and `-RicianClipAbs`
against manually corrected input, including constraints, AKC replacement,
smoothing, and combined b0 restoration with AKC for single- and multi-echo data.
SH tests check optional grid constraints, unconstrained defaults, b0/STE
correction, scalar mean inversion, serial/parallel consistency, and max-zero
SH expectation initialization. Tensor expectation tests use absolute-value
initialization. The CLI tests cover `-nonNeg` routing and reject invalid combinations. CLI checks reject simultaneous clipping flags. The million-sample
polynomial-regression training is not run by these small CLI tests; clipping
continues to feed the existing polynomial-regression path without adding a restriction.

## Rician SH synthetic experiment

Run inside the dev container from `/workspace`:

```bash
OPENBLAS_NUM_THREADS=1 SMI_BLAS_THREADS=1 python -m pytest -q \
  tests/test_rician_sh.py tests/test_tmi_rician_sh.py
python tests/scripts/rician_sh_experiment.py /path/to/results
```

The tests generate their own images, exercise the installed `tmi` command for
single- and multi-echo data, check input errors, and compare the nonlinear fit
against an independent SciPy optimizer. The experiment directly integrates
three Standard Model tissues with Watson orientation distributions, generates
128 independent Rician noise realizations at each of four b0 SNRs, and runs
noiseless LLS, noisy LLS, clipped corrected noisy LLS ($\sqrt{\max(0,S^2-\sigma^2)}$),
and noisy RicianExp through `tmi`. RicianExp uses the linear fit to the clipped
corrected signal as its initialization, then fits the original magnitude data
without signal constraints. It saves all maps,
commands, logs, truth maps, per-map bias/RMSE/MAE tables, and figures. The normal
SMI training priors and seed are identical across runs. Errors relative to the
known SM parameters and to noiseless `tmi` are reported separately, since the
SH correction does not remove regression bias or finite-sample invariant bias.

To compare every map and channel from two real-data runs:

```bash
python tests/scripts/compare_rician_sh_maps.py lls_dir rician_dir mask.nii comparison_dir \
  --label "Clipped corrected LLS" --description "LLS input: sqrt(max(0, S**2 - sigma**2)); RicianExp input: original magnitude."
```

This saves differences as NIfTI, all-voxel metrics as CSV/JSON, axial and coronal
figures for all channels, and a local HTML report. Both runs and the mask must
have matching physical grids. A different mask voxel-axis order is aligned by
exact flips/permutations without interpolation. Test this with
`python -m pytest -q tests/test_rician_map_comparison.py`.
