"""Compare the virtual-point choices c=0 and c=48 with 2N=512."""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from bounds import trig_bound

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output")
N, C, T_EXAMPLE = 256, 48, 360


def main():
    n = 2 * N
    ts = range(2, n + 1)
    shifted = [t for t in ts if t + C <= n]

    fig, ax = plt.subplots(figsize=(7.1, 4.9))
    ax.plot([t / n for t in ts], [trig_bound(t, n) for t in ts],
            color="tab:blue", linewidth=2.5, label="No virtual points")
    ax.plot([t / n for t in shifted], [trig_bound(t + C, n) for t in shifted],
            color="crimson", linewidth=2.5, label=r"Virtual points ($t \mapsto t+%d$)" % C)
    ax.axvline((n - C) / n, color="gray", linestyle=":", linewidth=1)

    x, y0, y1 = T_EXAMPLE / n, trig_bound(T_EXAMPLE, n), trig_bound(T_EXAMPLE + C, n)
    ax.plot([x, x], [y0, y1], color="gray", linestyle="--", linewidth=1)
    ax.plot(x, y0, "o", color="tab:blue")
    ax.plot(x, y1, "o", color="crimson")
    print("t = %d: %.1f bits without and %.1f bits with c = %d virtual parties" % (T_EXAMPLE, y0, y1, C))

    ax.set_xlim(0, 1)
    ax.set_xlabel(r"$x = t/(2N)$", fontsize=12)
    ax.set_ylabel("Trigonometric upper bound (bits)")
    ax.set_title(r"Effect of virtual points at $2N=512$")
    print(f"t = 452: {trig_bound(452,n):.2f} bits without and {trig_bound(452+C,n):.2f} bits with c = {C}")
    ax.legend(loc="lower center", frameon=False, fontsize=9)
    fig.tight_layout()

    os.makedirs(OUT, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT, "virtual_points_monomial_bound_v2." + ext), dpi=150)
    plt.close(fig)
    print("saved output/virtual_points_monomial_bound_v2.{pdf,png}")


if __name__ == "__main__":
    main()
