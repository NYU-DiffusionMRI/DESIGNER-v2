#!/usr/bin/env python3
"""Plot the saved SMI training samples (requires NumPy, SciPy, Matplotlib)."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon
from scipy.io import loadmat


def plot_priors(prior_dir, output):
    samples = [
        loadmat(prior_dir / f"SMI_Gaussian_{kind}Prior.mat")["prior"] for kind in ("noFW", "wFW")
    ]
    for prior in samples:
        if (
            prior.ndim != 2
            or prior.shape[1] != 9
            or len(prior) == 0
            or not np.all(np.isfinite(prior))
        ):
            raise ValueError("Each prior must be a finite, nonempty N-by-9 array")
        fractions = np.column_stack((prior[:, 0], 1 - prior[:, 0] - prior[:, 4], prior[:, 4]))
        if np.any(fractions < 0) or np.any(fractions > 1):
            raise ValueError("All compartment fractions must be in [0, 1]")
    colors = ["#2366a0", "#c76820"]
    labels = ["IAS + EAS", "IAS + EAS + FW"]
    titles = [
        r"Axonal fraction $f$",
        r"Intra-axonal diffusivity $D_a$",
        r"Extra-axonal axial diffusivity $D_e^{\parallel}$",
        r"Extra-axonal radial diffusivity $D_e^{\perp}$",
        r"Free-water fraction $f_w$",
        r"Intra-axonal $T_{2a}$",
        r"Extra-axonal $T_{2e}$",
        r"fODF anisotropy $p_2$",
        r"fODF invariant $p_4$",
    ]
    units = [
        "Fraction",
        "µm²/ms",
        "µm²/ms",
        "µm²/ms",
        "Fraction",
        "ms",
        "ms",
        "Dimensionless",
        "Dimensionless",
    ]
    ranges = [(0, 1), (1, 3), (1, 3), (0, 1), (0, 0.3), (40, 150), (40, 120), (0, 1), (0, 0.9)]
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "svg.hashsalt": "smi-gaussian-priors-v1",
        }
    )
    fig, axes = plt.subplots(4, 3, figsize=(12, 13.5))
    fig.subplots_adjust(top=0.88, bottom=0.06, left=0.08, right=0.97, hspace=0.65, wspace=0.32)
    fig.suptitle(
        "SMI default training priors", x=0.08, y=0.978, ha="left", fontsize=22, weight="bold"
    )
    fig.text(
        0.08,
        0.938,
        f"{len(samples[0]):,} samples per file · Marginal densities after sampling constraints",
        color="#525b65",
        fontsize=11,
    )
    fig.legend(
        [Line2D([], [], color=c, lw=2) for c in colors],
        labels,
        loc="upper right",
        bbox_to_anchor=(0.98, 0.928),
        frameon=False,
        ncol=2,
    )
    for i, ax in enumerate(axes.flat[:9]):
        bins = np.linspace(*ranges[i], 46)
        for j, prior in enumerate(samples):
            if i == 4 and j == 0:
                ax.axvline(0, color=colors[j], lw=2, ls="--")
                ax.text(
                    0.37,
                    0.84,
                    r"IAS + EAS: $f_w = 0$",
                    transform=ax.transAxes,
                    color=colors[j],
                    fontsize=9,
                )
            else:
                # Counts / (all samples * bin width), including any tails
                # outside the displayed range in the denominator.
                density, edges = np.histogram(prior[:, i], bins=bins)
                density = density / (len(prior) * np.diff(edges))
                ax.stairs(density, edges, color=colors[j], lw=1.7)
        ax.set(title=titles[i], xlabel=units[i], ylabel="Density", xlim=ranges[i])
        ax.set_ylim(bottom=0)
        ax.grid(axis="y", color="#e4e8ed", lw=0.65)
        ax.set_axisbelow(True)

    ax = axes[3, 0]
    for prior, color in zip(samples, colors, strict=True):
        ax.hist(
            1 - prior[:, 0] - prior[:, 4],
            bins=np.linspace(0, 1, 46),
            density=True,
            histtype="step",
            lw=1.7,
            color=color,
        )
    ax.set(
        title=r"Extra-axonal fraction $1-f-f_w$", xlabel="Fraction", ylabel="Density", xlim=(0, 1)
    )
    ax.grid(axis="y", color="#e4e8ed", lw=0.65)
    ax.set_axisbelow(True)

    prior = samples[1]
    ax = axes[3, 1]
    cells = ax.hexbin(
        prior[:, 0],
        prior[:, 4],
        gridsize=40,
        extent=(0, 1, 0, 1),
        bins="log",
        mincnt=1,
        cmap="Blues",
        linewidths=0,
        rasterized=True,
    )
    cells.set_clip_path(Polygon([(0, 0), (1, 0), (0, 1)], transform=ax.transData))
    ax.plot([0, 1], [1, 0], color=colors[1], lw=1.7, ls="--")
    ax.text(0.12, 0.81, r"$f + f_w = 1$", color=colors[1], fontsize=11)
    ax.set(
        title="Joint fractions · FW prior", xlabel=r"$f$", ylabel=r"$f_w$", xlim=(0, 1), ylim=(0, 1)
    )

    ax = axes[3, 2]
    cells = ax.hexbin(
        prior[:, 7],
        prior[:, 8],
        gridsize=40,
        extent=(0, 1, 0, 1),
        bins="log",
        mincnt=1,
        cmap="Blues",
        linewidths=0,
        rasterized=True,
    )
    cells.set_clip_path(Polygon([(0, 0), (1, 0), (1, 0.9)], transform=ax.transData))
    ax.plot([0, 1], [0, 0.9], color=colors[1], lw=1.7, ls="--")
    ax.text(0.06, 0.81, r"$p_4 = 0.9\,p_2$", color=colors[1], fontsize=11)
    ax.set(
        title="Joint ODF invariants · FW prior",
        xlabel=r"$p_2$",
        ylabel=r"$p_4$",
        xlim=(0, 1),
        ylim=(0, 1),
    )
    fig.text(
        0.08,
        0.015,
        "Joint panels: darker shading indicates more samples (logarithmic counts).",
        color="#525b65",
        fontsize=9,
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output.with_suffix(".png"), dpi=180, facecolor="white")
    fig.savefig(output.with_suffix(".svg"), metadata={"Date": None}, facecolor="white")
    svg = output.with_suffix(".svg")
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    plt.close(fig)


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prior-dir", type=Path, default=root / "src" / "designer2" / "data")
    parser.add_argument(
        "--output", type=Path, default=root / "docs/assets/images/smi_gaussian_priors"
    )
    args = parser.parse_args()
    plot_priors(args.prior_dir, args.output)
