"""Exact arithmetic in R = Z[x]/(x^N + 1), N a power of two.

A ring element is a numpy array of N Python integers (dtype=object), so every
operation is exact. Only what the constructed instances of Section 6.1 need is
implemented: multiplication by x^s, by (1 - x^s) and by 2/(1 - x^k).
"""
import numpy as np


def one(N):
    if N < 1 or N & (N - 1):
        raise ValueError("N must be a positive power of two")
    a = np.zeros(N, dtype=object)
    a[0] = 1
    return a


def times_monomial(a, s):
    """x^s * a, using x^N = -1."""
    N = len(a)
    s %= 2 * N
    sign = 1
    if s >= N:
        s, sign = s - N, -1
    return sign * np.concatenate((-a[N - s:], a[:N - s]))


def times_1_minus_x(a, s):
    """(1 - x^s) * a."""
    return a - times_monomial(a, s)


def times_2_over_1_minus_x(a, k):
    """2 * a / (1 - x^k), computed exactly.

    Write k = 2^e * k' with k' odd and N = 2^b, and let y = x^k. Then
    y^(2^(b-e)) = x^(N k') = -1, so
        (1 - y) * prod_{i < b-e} (1 + y^(2^i)) = 1 - y^(2^(b-e)) = 2.
    """
    N = len(a)
    k %= 2 * N
    if not k:
        raise ZeroDivisionError("1 - x^k is zero for k divisible by 2N")
    e = (k & -k).bit_length() - 1              # 2-adic valuation of k
    for i in range(N.bit_length() - 1 - e):
        a = a + times_monomial(a, k << i)
    return a


def divide_by_pow2(a, e):
    """a / 2^e, exactly (a negative e multiplies)."""
    if e <= 0:
        return a * 2 ** (-e)
    if any(int(c) % 2 ** e for c in a):
        raise ArithmeticError(f"coefficient not divisible by 2^{e}")
    return np.array([int(c) >> e for c in a], dtype=object)


def l1_norm(a):
    return sum(abs(int(c)) for c in a)
