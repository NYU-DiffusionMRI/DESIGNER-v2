# Saved Gaussian training priors

MATLAB SMI and the Python TMI command-line tool use identical copies of these
files. Each contains a double-precision `prior` array with 100,000 rows and
nine columns: `[f, Da, Depar, Deperp, fw, T2a, T2e, p2, p4]`.
Diffusivities are in µm²/ms, T2 values in ms, and fractions and ODF invariants
are dimensionless. There is no `p6` column.

## Sampling definition

The Gaussian parameters below are the mean and **standard deviation before
truncation**, following Santiago Coelho's original
`code_2025_03_27_generating_SMI_priors.m`. Sample means and standard deviations
after the constraints can differ from these values.

| Parameter | Gaussian mean | Gaussian SD | Lower bound | Upper bound |
| --- | ---: | ---: | ---: | ---: |
| `f` | 0.50 | 0.25 | 0 | 1 |
| `Da` | 2 | 1 | 1 | 3 |
| `Depar` | 2 | 1 | 1 | 3 |
| `Deperp` | 0.70 | 0.30 | 0 | 1 |
| `fw` (FW enabled) | 0.05 | 0.05 | 0 | 1 |
| `T2a` | 90 | 10 | 50 | 150 |
| `T2e` | 60 | 10 | 50 | 120 |
| `p2` | 0.45 | 0.25 | 0 | 1 |

The noFW prior sets `fw = 0`. For the FW prior, fraction pairs are sampled
jointly subject to `f + fw <= 1`, so the extra-axonal fraction is `1 - f - fw`.
Rejection sampling redraws both fractions when this constraint is not met.
The resulting fraction marginals are conditioned on this joint constraint.
The remaining parameters are sampled independently, except
`p4 = U * 0.9 * p2`, with `U` uniform on `[0, 1]`.

## Reproduction and provenance

[generate_smi_priors.m](../scripts/generate_smi_priors.m) contains the full sampling
definition and uses only base MATLAB. To generate a fresh realization:

```matlab
addpath('scripts')
generate_smi_priors('new_priors', [], 20261130);
```

The distributed realization preserves the existing parameter samples from
[DESIGNER-v2 commit bd0268fc48e79472187cd171df2c502a53777943](https://github.com/NYU-DiffusionMRI/DESIGNER-v2/tree/bd0268fc48e79472187cd171df2c502a53777943/constant),
applying the joint fraction constraint with seed `20261130` and MATLAB's
`twister` generator. To reproduce these exact numerical arrays, obtain the two
Gaussian files from that revision in `original_priors`, then run:

```matlab
generate_smi_priors('reproduced_priors', 'original_priors', 20261130);
```

This mode keeps valid fraction pairs and all other parameter columns, and
copies the noFW file unchanged. Both modes save only the `prior` variable in
each `.mat` file, plus a separate [generation report](generation_report.json).
MAT-file headers contain a save timestamp, so rerunning the generator can
change a file checksum even when the arrays match exactly. Copy the generated
files between repositories to keep the distributed files byte-identical.

The [distribution plot](../docs/assets/images/smi_gaussian_priors.png) shows the saved samples;
an [SVG version](../docs/assets/images/smi_gaussian_priors.svg) is also available. The plotting script
is maintained in [scripts/plot_smi_priors.py](../scripts/plot_smi_priors.py).

SHA-256 checksums of the distributed files:

| File | SHA-256 |
| --- | --- |
| `SMI_Gaussian_noFWPrior.mat` | `0112b9b7ec541142ed4498a9d606ba957323fddba55229a1fc2be94faec4ab16` |
| `SMI_Gaussian_wFWPrior.mat` | `828a7eacdef208c56e4ba4b58391197681fb0d931772c983b99e647a1703e75f` |

To regenerate the documentation figure from these files (NumPy, SciPy and Matplotlib required):

```bash
python scripts/plot_smi_priors.py
```
