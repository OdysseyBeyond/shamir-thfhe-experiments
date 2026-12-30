"""Regression checks for Tables 1 and 2 and the examples of Section 6.

Run python -m unittest -v from the repository root.
"""

import csv
import io
import unittest
from contextlib import redirect_stdout
from math import log2

from numpy.testing import assert_array_equal

from bounds import integer_bound, trig_bound
from instances import integer_B2, integer_B3, monomial_coefficients
from revised_comparisons import TABLE1_THRESHOLDS, comparison_bits, table1_rows, tables
from ring import (divide_by_pow2, l1_norm, one, times_1_minus_x,
                  times_2_over_1_minus_x, times_monomial)


class Experiments(unittest.TestCase):
    def test_table1(self):
        self.assertEqual(tuple(TABLE1_THRESHOLDS), (12, 128, 256, 384, 500))
        # The 512-point BFM expression is illustrative. The lemma uses 516 points.
        self.assertEqual([list(row[1:]) for row in table1_rows()], [
            [7919, 8697, 9017, 8952, 8404],
            [413, 529, 657, 785, 901],
            [416, 532, 660, 788, 904],
            [189, 1939, 3862, 5784, 7525],
            [82, 361, 438, 363, 87],
        ])

    def test_table2_and_storage(self):
        out = io.StringIO()
        with redirect_stdout(out):
            tables()
        rows = list(csv.reader(io.StringIO(out.getvalue())))
        split = rows.index([])
        self.assertEqual([list(map(int, row)) for row in rows[1:split]], [
            [8, 198, 201, 202], [16, 206, 210, 210],
            [32, 219, 225, 223], [64, 243, 254, 247],
            [128, 289, 310, 293], [256, 380, 420, 384],
            [512, 559, 637, 563], [1024, 915, 1070, 919],
        ])
        storage = [list(map(int, row)) for row in rows[split + 2:]]
        self.assertIn([16, 8, 210, 430080, 860160, 430080], storage)

    def test_integer_gap_at_two(self):
        for n in (128, 256, 512):
            gap = integer_bound(n, 2) - integer_B2(n, 2) - integer_B3(n, 2)
            self.assertAlmostEqual(gap, log2(n * (n - 1) // 2))

    def test_monomial_gaps(self):
        samples = {256: (429.92, 437.73, 7.80), 500: (78.55, 86.20, 7.65)}
        for n, low, high in [(128, 5.39, 10.70), (256, 6.36, 12.70), (512, 7.34, 14.70)]:
            gaps = []
            for t, r, s in monomial_coefficients(n // 2):
                lower = log2(l1_norm(r) * l1_norm(s))
                upper = trig_bound(t, n)
                gaps.append(upper - lower)
                if n == 512 and t in samples:
                    values = (lower, upper, upper - lower)
                    self.assertEqual(tuple(round(x, 2) for x in values), samples[t])
            self.assertEqual(len(gaps), n - 1)
            self.assertEqual((round(min(gaps), 2), round(max(gaps), 2)), (low, high))

    def test_virtual_points(self):
        # 464 real points, 48 virtual points, threshold 452.
        self.assertEqual(round(trig_bound(452, 512), 2), 242.20)
        self.assertEqual(round(trig_bound(500, 512), 2), 86.20)
        self.assertAlmostEqual(comparison_bits(464, 452)[-1], trig_bound(500, 512))

    def test_ring_identities(self):
        a = one(8)
        assert_array_equal(times_monomial(a, 8), -a)
        assert_array_equal(times_monomial(a, 16), a)
        for k in range(-15, 16):
            if k:
                scaled = times_2_over_1_minus_x(a, k)
                assert_array_equal(times_1_minus_x(scaled, k), 2 * a)
        with self.assertRaises(ZeroDivisionError):
            times_2_over_1_minus_x(a, 16)
        with self.assertRaises(ArithmeticError):
            divide_by_pow2(a, 1)


if __name__ == "__main__":
    unittest.main()
