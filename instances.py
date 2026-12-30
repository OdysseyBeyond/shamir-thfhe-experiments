"""The two coefficient choices of Section 6.1, before modular reduction.

The integer routines return log2 of each absolute value. The monomial
routines return the actual coefficients in Z[x]/(x^N+1) as integer arrays.
The subscripts B2 and B3 identify which maximum each choice lower-bounds.
"""

from math import comb, factorial, log2

from revised_comparisons import ceil_log2
from ring import divide_by_pow2, one, times_1_minus_x, times_2_over_1_minus_x


def integer_B2(n, t):
    """Reconstruction at zero with the last t integer points."""
    if not 2 <= t <= n:
        raise ValueError("expected 2 <= t <= n")
    left, right = t // 2 - 1, (t + 1) // 2
    i = n - right
    denominator = factorial(n - t) * i * factorial(left) * factorial(right)
    value, remainder = divmod(factorial(n) ** 2, denominator)
    if remainder:
        raise ArithmeticError("nonintegral scaled reconstruction coefficient")
    return log2(value)


def integer_B3(n, t):
    """Simulation at n with points 0, ..., t-1."""
    if not 2 <= t <= n:
        raise ValueError("expected 2 <= t <= n")
    return log2(factorial(n) * comb(n - 1, t - 1))


def monomial_coefficients(N):
    """Yield (t, reconstruction, simulation) for 2 <= t <= 2N.

    With a = -floor((t-1)/2), b = floor(t/2), the products are
        2^ceil(log2 t) * prod_{a <= k <= b, k != 0} (1 - x^(-k))^(-1)
    and prod_{a <= k < b} (1 - x^(N-k)). Each range gains just one
    term at each step, starting with the empty products for t = 1.
    """
    reconstruction, simulation = one(N), one(N)
    for t in range(2, 2 * N + 1):
        a, b = -((t - 1) // 2), t // 2
        k = a if t % 2 else b
        reconstruction = times_2_over_1_minus_x(reconstruction, -k)
        # The new factor contributed 2. Keep it only when the scale doubles.
        excess = 1 + ceil_log2(t - 1) - ceil_log2(t)
        reconstruction = divide_by_pow2(reconstruction, excess)
        k = a if t % 2 else b - 1
        simulation = times_1_minus_x(simulation, N - k)
        yield t, reconstruction, simulation


def _coefficients_at(N, t):
    if not 2 <= t <= 2 * N:
        raise ValueError("expected 2 <= t <= 2N")
    return next((r, s) for u, r, s in monomial_coefficients(N) if u == t)


def monomial_B2(N, t):
    """Scaled reconstruction coefficient for the point 1."""
    return _coefficients_at(N, t)[0]


def monomial_B3(N, t):
    """Simulation coefficient for the point 0, evaluated at x^N."""
    return _coefficients_at(N, t)[1]
