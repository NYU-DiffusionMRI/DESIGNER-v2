# designer-v2

## Introduction
Designer is a python tool for diffusion MRI preprocessing. It includes:

* denoising using MPPCA (or optionally using patch2self through dipy)
* RPG Gibbs artifact correction
* Rician bias correction
* EPI distortion correction
* Eddy current and motion correction
* b0 normalization for multiple input series
* b1 inhomogeneity correction

For complete documentation on designer & tmi installation and usage please visit the [documentation](https://nyu-diffusionmri.github.io/DESIGNER-v2).

## Installation

designer-v2 is made available as a [docker image](https://hub.docker.com/r/nyudiffusionmri/designer2/) bundling all dependencies (recommended), and can also be installed from source with [uv](https://docs.astral.sh/uv/). It is no longer distributed on PyPI. See the [Installation](https://nyu-diffusionmri.github.io/DESIGNER-v2/docs/designer/installation/) documentation for detailed steps


## Example usage for "meso" data

An example script can be found in the examples folder. It is copied here as well. Preprocessing and fitting are now split into two separate functions: designer for preprocessing and tmi for fitting.

```
#!/bin/bash

datapath=/mnt/labspace/Projects/MESO_v2.0/ALLSUBJS_2.0/M9734
meso1=M9734_074YM_DIFF_meso.nii
meso2=M9734_074YM__DIFF_meso_research.nii
pa=M9734_074YM_DIFF_meso_PA.nii

cd $datapath

designer \
-denoise -algorithm jespersen -extent 7,7,7 \
-degibbs \
-mask \
-scratch designer2_processing_test -nocleanup \
$meso1,$meso2 designer2_test.mif

tmi \
-DTI -DKI -WDKI -SMI \
-mask designer2_processing_test/brain_mask.nii \
-sigma designer2_processing_test/sigma.nii \
-nocleanup \
designer2_test.mif designer2_params_test
```

For data with a retained Rician noise floor, choose `-RicianClipMax`,
`-RicianClipAbs` or `-RicianExp`, with an aligned `-sigma` map. These options
apply to DTI/DKI/WDKI and SH/SMI.

**Recommended:** `-RicianClipAbs` for DTI/DKI/WDKI. For SH/SMI, use
`-RicianExp` when the data include $b\geq3000\,\mathrm{s/mm^2}$; use
`-RicianClipAbs` when all shells are below this threshold. One estimator
applies to all shells in a call. Use separate calls when choosing different
corrections for tensors and SH/SMI.
Rician expectation fitting is slower; for typical SH/SMI datasets below
$3000\,\mathrm{s/mm^2}$, its additional benefit generally does not justify
the extra runtime.

- `-RicianClipMax` corrects measurements with $\sqrt{\max(0,M^2-\sigma^2)}$.
- `-RicianClipAbs` uses $\sqrt{\lvert M^2-\sigma^2\rvert}$.
- `-RicianExp` fits the expected Rician magnitude, starting from absolute-value corrected LLS for tensors and max-zero corrected LLS for SH/SMI.

Both clipping choices support existing tensor settings, including b0 restoration
and AKC together. Tensor expectation fitting is unconstrained; AKC,
b0 restoration and spatial refinements are not yet supported. SH/SMI fits are
unconstrained by default; add `-nonNeg` with `-RicianExp` to constrain the fitted
SH signal. The clipping options use WLLS for tensors and ordinary LLS for SH/SMI
on corrected measurements. Without a correction flag, tensors use WLLS and
SH/SMI use ordinary LLS on the original measurements.

Use the original noise level responsible for the bias, even after denoising
reduces residual variance. See the [Rician bias guide](docs/docs/TMI/Rician-bias.md)
for equations, compatibility and examples.

To estimate only signal rotational invariants, without SMI model fitting:

```bash
tmi dwi.nii sh_output -SH -RicianExp -sigma sigma.nii -mask brain_mask.nii -lmaxSH 6
```

This saves `S0.nii`, `S2.nii`, `S4.nii`, and `S6.nii`, with one volume per shell
in each file. `SH_shells.json` identifies each volume's b-value, b-shape, echo
time, and fitted order. For `-SH`, `-lmaxSH` sets the SH fitting order; omitting it
uses automatic per-shell orders. Omit all correction flags for LLS, which needs no noise
map. `-SH` and `-SMI` are alternative output modes.

## Development Setup

### Using Dev Container

DESIGNER-v2 provides a dev container setup with the following benefits:
- **Consistent development environment**: Ensures all developers use the same setup, avoiding “it works on my machine” issues.
- **Fast and accurate testing**: The dev container mirrors the production Docker environment, enabling DESIGNER commands to be tested without rebuilding the production image each time.

This setup is ideal for contributors who want a reliable and reproducible development workflow.

#### Prerequisites

1. Install [Docker Desktop](https://www.docker.com/products/docker-desktop/)
2. Install [Visual Studio Code](https://code.visualstudio.com/) (or any other IDEs that support dev containers)
3. Install the [Dev Containers extension](https://marketplace.visualstudio.com/items?itemName=ms-vscode-remote.remote-containers) in VS Code

#### Getting Started

1. Open the project in VS Code. When it detects the Dev Container configuration, it will show a notification. Click "Reopen in Container" or:
   - Press `Cmd/Ctrl + Shift + P` (or click "View" -> "Command Palette" in a top menu bar)
   - Type "Dev Containers: Reopen in Container" and select it

2. Wait for the container to build (this may take 10-15 minutes only for the first time). The container includes:
   - Python 3.12 and [uv](https://docs.astral.sh/uv/)
   - FSL, MRtrix3, and ANTs pre-installed
   - All necessary DESIGNER dependencies

3. Once inside the container, `uv sync --locked` (the `postCreateCommand` in devcontainer.json) creates a project-local virtual environment in `.venv` with all dependencies pinned in `uv.lock`, including the test dependencies, and installs DESIGNER in editable mode. You can:
   - Make code changes and test them immediately
   - Use all DESIGNER commands from the VS Code integrated terminal (Press ``Ctrl + ` `` or click "View" -> "Terminal"). All changes will be reflected immediately.
     ```bash
     # Try DESIGNER commands
     uv run designer -help

     # or activate the environment once per terminal
     source .venv/bin/activate
     designer -help
     ```
   - Run `designer`/`tmi` through `uv run` or an activated `.venv`. Otherwise `designer` resolves to FSL's command of the same name.

#### Managing Dependencies

Python dependencies are declared in `pyproject.toml` (test dependencies in the `dev` dependency group) and pinned in `uv.lock`. Commit both files together.
- Add or change a dependency: `uv add <package>==<version>` (or `uv add --dev ...` for development-only and test dependencies). This updates `pyproject.toml` and `uv.lock` and syncs `.venv`.
- After pulling changes that touch `pyproject.toml` or `uv.lock`, run `uv sync` to update `.venv`.
- After editing the C++ extension (`rpg_cpp/`), rebuild it with `uv sync --reinstall-package designer2`. Editable mode only picks up Python changes automatically.

#### Git Worktrees

All worktrees share the one dev container started from the main project folder. Because the container only mounts the project folder, a worktree next to the repo (e.g. `../my-feature`) is not visible inside it, so keep worktrees under the project's `.worktrees/` directory (ignored by git and Docker builds).

1. **Open a shell in the running container.** Use the VS Code integrated terminal, or from a host terminal (find the container name with `docker ps`):
   ```bash
   docker exec -it -u vscode <CONTAINER_NAME> /bin/bash
   cd /workspaces/DESIGNER-v2
   ```

2. **Create the worktree and its environment.** Create worktrees inside the container: worktree links store absolute paths, so ones created on the host may not resolve there. Each worktree has its own `.venv`, and `postCreateCommand` only runs when the container is created, so run `uv sync` once in every new worktree:
   ```bash
   # cwd: PROJECT ROOT, inside the dev container
   git worktree add .worktrees/my-feature -b my-feature
   cd .worktrees/my-feature
   uv sync
   ```

3. **Open the worktree in VS Code.** Command Palette → "Dev Containers: Attach to Running Container..." → select the container, then "File" → "Open Folder..." → `/workspaces/DESIGNER-v2/.worktrees/my-feature`. Don't use "Reopen in Container" from the worktree folder: it builds a separate container that mounts only the worktree, where git and the shared setup don't resolve. If VS Code doesn't pick the worktree's `.venv` automatically, select `.worktrees/my-feature/.venv/bin/python` via "Python: Select Interpreter".

4. **Remove the worktree** when done: `git worktree remove .worktrees/my-feature` (from the project root).

#### Troubleshooting

- If the container fails to build, try:
  ```bash
  docker system prune -a
  ```
  Then rebuild the container using VS Code.

- If you need to rebuild the container (e.g., when the dev container Dockerfile, devcontainer.json or external system dependencies, including FSL or MRtrix3, are modified; for Python dependency changes, `uv sync` is enough):
  - Press `Cmd/Ctrl + Shift + P` (or click "View" -> "Command Palette")
  - Type "Dev Containers: Rebuild Container" and select it

- If using SSH-configured repositories, `git push` from the dev container's terminal will fail (container cannot access local SSH config). Workarounds:
  - Use VS Code's Source Control panel, or
  - Use your local machine's terminal, or
  - Follow instructions in [VS Code Dev Container Git Credentials](https://code.visualstudio.com/remote/advancedcontainers/sharing-git-credentials)

#### Notes

- **VS Code Extensions**:
  - Default extensions are automatically installed based on devcontainer.json
  - You can install additional extensions for your personal use (Manually installed extensions will be reset when rebuilding the container)

#### Further References

For more details about the development environment:
- Container build configuration: [.devcontainer/Dockerfile](.devcontainer/Dockerfile)
- Dev container settings: [.devcontainer/devcontainer.json](.devcontainer/devcontainer.json)
- Official VS Code Dev Containers documentation: [Developing inside a Container](https://code.visualstudio.com/docs/devcontainers/containers)


## Running End-to-End Tests Locally

Run below command in the project root. It automatically finds all test files (prefixed with `test_`) in the `tests/` directory and runs them in parallel. `--no-cleanup` option skips the cleanup of the scratch directories, which is useful for debugging. Note that **some e2e tests may fail** if running on platform other than Linux since the ground truth benchmarks are generated on Linux x86_64. 
```bash
uv run pytest -s -v --dist loadscope -n auto [--no-cleanup] tests/
```

To run a specific test module (e.g., D1: MESO non-square), run the following command:
```bash
uv run pytest -s -v [--no-cleanup] tests/test_e2e_D1_meso_nonsquare.py
```


# References
1. Ades-Aron, B., Veraart, J., Kochunov, P., McGuire, S., Sherman, P., Kellner, E., … & Fieremans, E. (2018). Evaluation of the accuracy and precision of the diffusion parameter EStImation with Gibbs and NoisE removal pipeline. *Neuroimage*, 183, 532-543.

2. Chen, J., Ades-Aron, B., Lee, H.H., Mehrin, S., Pang, M., Novikov, D. S., Veraart, J., & Fieremans, E. (2024). Optimization and validation of the DESIGNER preprocessing pipeline for clinical diffusion MRI in white matter aging. *Imaging Neuroscience*, 2, 1–17.

3. Tournier, J.-D., Smith, R. E., Raffelt, D., Tabbara, R., Dhollander, T., Pietsch, M., Christiaens, D., Jeurissen, B., Yeh, C.-H., & Connelly, A. (2019). MRtrix3: A fast, flexible and open software framework for medical image processing and visualisation. *NeuroImage*, 202, 116137.

