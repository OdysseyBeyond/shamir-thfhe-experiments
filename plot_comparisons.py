"""Plot the Section 6.2 comparisons from revised_comparisons.py.

Run python plot_comparisons.py to write comparison_heatmaps and
comparison_n512 in PDF and PNG format under output/.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

from revised_comparisons import comparison_bits


OUTPUT = Path(__file__).resolve().parent / "output"
PANELS = ("Integer points", "[BFM+25]", "[CLW25]", "Monomial points")
BITS = r"$\log_2(B_2 B_3)$ upper bound (bits)"


def save(fig, stem):
    OUTPUT.mkdir(exist_ok=True)
    for extension in ("pdf", "png"):
        path = OUTPUT / f"{stem}.{extension}"
        fig.savefig(path, dpi=220, bbox_inches="tight")
        print(f"Saved {path.name} in {OUTPUT.name}/")
    plt.close(fig)


def heatmaps():
    # Keep each grid value at its own pixel, including jumps at powers of two.
    ns = range(4, 1025, 2)
    ts = range(2, 1024, 2)
    data = np.full((len(ts), len(ns), len(PANELS)), np.nan)
    for j, n in enumerate(ns):
        for i, t in enumerate(range(2, n, 2)):
            data[i, j] = comparison_bits(n, t)

    norm = LogNorm(vmin=np.nanmin(data), vmax=np.nanmax(data))
    fig, axes = plt.subplots(2, 2, figsize=(9, 8), sharex=True, sharey=True,
                             layout="constrained")
    ticks = [0, 256, 512, 768, 1024]
    for ax, title, values in zip(axes.flat, PANELS, data.transpose(2, 0, 1)):
        image = ax.imshow(
            values, origin="lower", interpolation="nearest", cmap="viridis",
            extent=(ns[0] - 1, ns[-1] + 1, ts[0] - 1, ts[-1] + 1), norm=norm,
        )
        ax.plot([0, 1024], [0, 1024], color="0.42", lw=0.8, linestyle="--")
        ax.text(0.06, 0.91, title, transform=ax.transAxes, fontsize=13, weight="bold")
        ax.text(0.06, 0.81, r"$2 \leq t < n$", transform=ax.transAxes, color="0.35")
        ax.set(xticks=ticks, yticks=ticks, xlim=(0, 1025), ylim=(0, 1025))
        ax.tick_params(length=3)
    for ax in axes[-1]:
        ax.set_xlabel(r"Number of parties $n$")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"Threshold $t$")
    colorbar = fig.colorbar(image, ax=axes, shrink=0.88, aspect=32, pad=0.04)
    colorbar.set_ticks([4, 16, 64, 256, 1024, 4096, 16384],
                       labels=["4", "16", "64", "256", "1,024", "4,096", "16,384"])
    colorbar.set_label(BITS, labelpad=10)
    save(fig, "comparison_heatmaps")


def threshold_comparison():
    n = 512
    thresholds = range(2, n)
    # comparison_bits rounds the number of points for BFM+25 up to 516.
    values = np.array([comparison_bits(n, t) for t in thresholds])
    fig, ax = plt.subplots(figsize=(8.6, 4.6), layout="constrained")
    ax.plot(thresholds, values[:, 1], lw=2.2, color="#bb2d32", linestyle="--",
            label="[BFM+25] (516 points)")
    ax.plot(thresholds, values[:, 3], lw=2.2, color="#1557a4",
            label="Our monomial bound (512 points)")
    ax.set(xlabel=r"Threshold $t$", ylabel=BITS, xlim=(0, n), ylim=(0, 1000),
           xticks=range(0, n + 1, 64), yticks=range(0, 1001, 200))
    ax.set_title(r"Interpolation bounds for $n = 512$", pad=10)
    ax.grid(axis="y", color="0.88", linewidth=0.8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="upper left", frameon=False)
    save(fig, "comparison_n512")


if __name__ == "__main__":
    heatmaps()
    threshold_comparison()
