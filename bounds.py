"""Base-2 logarithms of the interpolation bounds for Section 6.1."""

from math import lgamma, log, log2, pi

import mpmath

from revised_comparisons import ceil_log2, log_psi_values

LN2 = log(2)
CATALAN = float(mpmath.catalan)


def integer_bound(n, t):
    """Integer points, upper bound (n!)^4 / ((n-t)!^2 floor(t/2)!^2 t!)."""
    return (
        4 * lgamma(n + 1) - 2 * lgamma(n - t + 1)
        - 2 * lgamma(t // 2 + 1) - lgamma(t + 1)
    ) / LN2


def trig_bound(tprime, nprime):
    """Monomial bound with t' = t + c and power-of-two spacing n'."""
    if nprime < 2 or nprime & (nprime - 1) or not 2 <= tprime <= nprime:
        raise ValueError("expected a power of two nprime and 2 <= tprime <= nprime")
    return ceil_log2(tprime) + log2(nprime / 2) + log_psi_values(nprime)[tprime // 2]


def clausen_bound(N, t):
    """Clausen upper bound with n = 2N."""
    tau = t // 2
    cl = float(mpmath.clsin(2, pi * tau / N) + mpmath.clsin(2, pi * (N - tau + 1) / N))
    return ceil_log2(t) + 2 + log2(N) + (2 * N / pi) * cl / LN2


def quadratic_bound(N, t):
    """Quadratic upper bound with n = 2N."""
    tau = t // 2
    exponent = (4 * CATALAN * N / pi
                - (pi / N) * (1 - pi / (2 * N)) * (tau - (N + 1) / 2) ** 2)
    return ceil_log2(t) + 1 + log2(N) + exponent / LN2
