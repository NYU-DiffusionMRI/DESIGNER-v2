# Saved Gaussian training priors

MATLAB SMI and the Python TMI command-line tool use identical copies of these
files. Each contains a double-precision `prior` array with 100,000 rows and
nine columns: `[f, Da, Depar, Deperp, fw, T2a, T2e, p2, p4]`.
Diffusivities are in µm²/ms, T2 values in ms, and fractions and ODF invariants
are dimensionless. There is no `p6` column.

Available priors:

- [SMI_Gaussian_noFWPrior.mat](SMI_Gaussian_noFWPrior.mat): IAS + EAS, with `fw = 0`.
- [SMI_Gaussian_wFWPrior.mat](SMI_Gaussian_wFWPrior.mat): IAS + EAS + FW.

The [distribution plot](../../docs/assets/images/smi_gaussian_priors.png) shows the saved samples;
an [SVG version](../../docs/assets/images/smi_gaussian_priors.svg) is also available.
