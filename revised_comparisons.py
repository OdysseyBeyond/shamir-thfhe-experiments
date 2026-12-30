"""Reproduce the numerical comparisons in Section 6 with Python 3.9+.

Print Table 2 and the packed sizes in bytes for t = n/2 as two CSV
blocks. The n = 16 row reproduces the storage example in Section 6.3.
Use --heatmap grid.csv or --slice slice.csv for the Section 6.2 data.
Use --table1 for the five comparison rows in the introduction.
Only the Python standard library is required.
"""

import argparse
import csv
import sys
from functools import lru_cache
from math import ceil, cos, lgamma, log, log2, pi, sin

N, P, LAMBDA, EVAL = 2**14, 257, 128, 2**40


def ceil_log2(x):
    """Return the ceiling of log2(x) for a positive integer x."""
    if x <= 0:
        raise ValueError("x must be positive")
    return (x - 1).bit_length()


@lru_cache(maxsize=None)
def log_psi_values(n0):
    """Compute log2(Psi_m) for 0 <= m <= n0/2, using symmetry."""
    values = [0.0]
    for m in range(1, n0 // 4 + 1):
        ratio_log = 2 * (log2(cos(pi * (m - 1) / n0)) - log2(sin(pi * m / n0)))
        values.append(values[-1] + ratio_log)
    return tuple(values[min(m, n0 // 2 - m)] for m in range(n0 // 2 + 1))


def bfm_formula(points, t):
    """Logarithm of the BFM+25 expression. The lemma requires 6 | points."""
    return 2 * log2(points) - log2(3) + 3 * points / 4 + t


def comparison_bits(n, t):
    """Return log2 of the four bounds in the order used by the CSV export."""
    if not 2 <= t < n:
        raise ValueError("expected 2 <= t < n")
    n0 = 1 << ceil_log2(n)
    padded_n = 6 * ((n + 5) // 6)
    psi = log_psi_values(n0)
    upper_t = t + n0 - n
    mono = log2(n0 / 2) + min(
        ceil_log2(t) + psi[t // 2],
        ceil_log2(upper_t) + psi[upper_t // 2],
    )
    integer = (
        4 * lgamma(n + 1) - 2 * lgamma(n - t + 1)
        - lgamma(t + 1) - 2 * lgamma(t // 2 + 1)
    ) / log(2)
    bfm = bfm_formula(padded_n, t)
    clw = (
        ceil_log2(t) + 2 * log2(t) + log2(n0 / 2) + log2(n) / 2
        + (2 * t - 2) * (log2(n0 / 2) - 0.5)
    )
    return integer, bfm, clw, mono


def log_sum(*logs):
    """Return log2(sum(2**x for x in logs)) without overflowing."""
    top = max(logs)
    return top + log2(sum(2**(value - top) for value in logs))


def modulus_width(n, t):
    """Return the ceiling of log2 of the common threshold in Section 6.3."""
    if n != 1 << ceil_log2(n):
        raise ValueError("Table 2 requires n to be a power of two")
    # Here n0 = n and C_dec = C_sim = 2**ceil_log2(t).
    coeff = comparison_bits(n, t)[-1]
    bound = log_sum(
        log2(EVAL + P / 4) + ceil_log2(t),
        log2(t * N * EVAL) + LAMBDA + coeff,
    )
    return ceil(log2(2 * P) + bound)


TABLE1_THRESHOLDS = (12, 128, 256, 384, 500)


def table1_rows():
    """Ceilings of base-2 logarithms, including the illustrative 512-point row."""
    cols = [comparison_bits(512, t) for t in TABLE1_THRESHOLDS]
    labels = ("Integer", "BFM+25 (516 points)", "CLW25", "Monomial")
    for i, label in enumerate(labels):
        if i == 1:
            # The 512-point expression is outside the lemma's hypotheses.
            yield ("BFM+25 (512 points, formula only)",
                   *(ceil(bfm_formula(512, t)) for t in TABLE1_THRESHOLDS))
        yield (label, *(ceil(col[i]) for col in cols))


def table1():
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["method", *[f"t={t}" for t in TABLE1_THRESHOLDS]])
    writer.writerows(table1_rows())


def tables():
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["n", "bits_n/4", "bits_n/2", "bits_3n/4"])
    for power in range(3, 11):
        n = 2**power
        thresholds = (n // 4, n // 2, 3 * n // 4)
        writer.writerow([n, *(modulus_width(n, t) for t in thresholds)])

    writer.writerow([])
    writer.writerow([
        "n", "t", "common_bits", "first_key_bytes", "second_key_bytes",
        "decryption_share_bytes",
    ])
    for power in range(3, 11):
        n = 2**power
        bits = modulus_width(n, n // 2)
        element = N * bits // 8
        writer.writerow([n, n // 2, bits, element, 2 * element, element])


def export(path, pairs):
    with open(path, "w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["n", "t", "integer_bits", "BFM_bits", "CLW_bits", "monomial_bits"])
        for n, t in pairs:
            writer.writerow([n, t, *(format(v, ".12g") for v in comparison_bits(n, t))])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--heatmap", metavar="CSV", help="write the grid of even n and t")
    parser.add_argument("--slice", metavar="CSV", help="write the n = 512 slice")
    parser.add_argument("--table1", action="store_true", help="print Table 1 instead")
    args = parser.parse_args()
    if args.table1:
        table1()
    else:
        tables()
    if args.heatmap:
        export(args.heatmap, ((n, t) for n in range(4, 1025, 2) for t in range(2, n, 2)))
    if args.slice:
        export(args.slice, ((512, t) for t in range(2, 512)))
