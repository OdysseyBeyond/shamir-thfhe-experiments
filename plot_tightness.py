"""Reproduce the integer and monomial plots in Section 6.1.

Run python plot_tightness.py to write six PNGs to output/ and print
the trigonometric gaps. All reported differences use unrounded values.
"""

from math import log2
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from bounds import clausen_bound, integer_bound, quadratic_bound, trig_bound
from instances import integer_B2, integer_B3, monomial_coefficients
from ring import l1_norm

OUT = Path(__file__).resolve().parent / "output"


def save(name, n, ts, curves):
    """Plot log2 of the attained product L and its upper bounds."""
    fig, ax = plt.subplots(figsize=(7.2, 5.1), layout="constrained")
    for label, values, color, style in curves:
        ax.plot(ts, values, label=label, color=color, linestyle=style, linewidth=1.8)
    ax.set(xlabel=r"Threshold $t$", ylabel=r"$\log_2$ of the product (bits)",
           title=rf"$n={n}$", xlim=(0, n))
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.2)
    ax.legend(loc="best", ncol=2, frameon=False, fontsize=10)
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / f"{name}_{n}.png", dpi=180)
    plt.close(fig)


def integer_plot(n):
    ts = range(2, n)
    attained = [integer_B2(n, t) + integer_B3(n, t) for t in ts]
    upper = [integer_bound(n, t) for t in ts]
    save("int_B2B3", n, ts, [
        (r"Attained $L$", attained, "red", "-"),
        (r"Upper bound $U$", upper, "blue", "--"),
    ])


def monomial_plot(n):
    N = n // 2
    ts = range(2, n + 1)
    attained = [log2(l1_norm(r) * l1_norm(s)) for _, r, s in monomial_coefficients(N)]
    trig = [trig_bound(t, n) for t in ts]
    save("mono_B2B3", n, ts, [
        ("Quadratic", [quadratic_bound(N, t) for t in ts], "#ef8100", "-."),
        ("Clausen", [clausen_bound(N, t) for t in ts], "blue", ":"),
        ("Trigonometric", trig, "green", "--"),
        (r"Attained $L$", attained, "black", "-"),
    ])
    gaps = [u - l for u, l in zip(trig, attained)]
    print(f"n = {n}, trigonometric gap in bits: {min(gaps):.2f} to {max(gaps):.2f}")
    if n == 512:
        for t in (256, 500):
            j = ts.index(t)
            print(f"  t = {t}, log2 L = {attained[j]:.2f}, log2 U = {trig[j]:.2f}, "
                  f"gap = {gaps[j]:.2f} bits")


if __name__ == "__main__":
    for parties in (128, 256, 512):
        integer_plot(parties)
        monomial_plot(parties)
