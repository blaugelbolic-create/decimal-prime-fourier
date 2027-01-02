import math
import unittest

from carry_gram import centered, interval, proxy
from carry_gram_blocks import audit, direct_sign, mobius_cutoff


class CarryGramBlocksTest(unittest.TestCase):
    def test_coefficients(self):
        self.assertEqual([mobius_cutoff(d, 5) for d in (1, 7, 14, 25, 49, 77)],
                         [1, 1, 0, 0, 1, 1])

    def test_structural_identities(self):
        v = proxy(1000, 2000)
        for d, e, lo, hi in ((7, 11, 0, 104), (21, 33, 95, 250),
                             (19, 23, 1000, 1137)):
            units = [k for k in range(lo, hi) if math.gcd(k, 10) == 1]
            diagonal = interval(d, d, lo, hi)[0]
            self.assertEqual(sum(diagonal), len(units))
            self.assertEqual(interval(d, e, lo, hi)[0], interval(e, d, lo, hi)[0])
            self.assertEqual(interval(d, e, lo, hi)[0],
                             [a+b for a, b in zip(interval(d, e, lo, (lo+hi)//2)[0],
                                                  interval(d, e, (lo+hi)//2, hi)[0])])
            self.assertEqual(centered(d, e, lo, hi, v)[0],
                             centered(100*d, 100*e, lo, hi, v)[0])
            self.assertEqual(sum(interval(3*d, 3*e, lo, hi)[0]),
                             sum(direct_sign(d*t)*direct_sign(e*t)
                                 for t in range(3*lo, 3*hi)
                                 if t % 3 == 0 and math.gcd(t//3, 10) == 1))
            for k in units:
                n = d*k
                a, r = divmod(n, 100)
                b, t = divmod((e-d)*k, 100)
                if e >= d:
                    carry, low = divmod(r+t, 100)
                    self.assertEqual(direct_sign(e*k),
                                     direct_sign(a+b+carry)*direct_sign(low))

    def test_complementary_rows(self):
        for h, d in ((2, 37), (2, 47), (3, 379)):
            base = 10**h
            for k in range(1, 200):
                if math.gcd(d*k, 10) != 1:
                    continue
                a, r = divmod(d*k, base)
                self.assertNotEqual(r, 0)
                self.assertEqual(direct_sign(d*k)*direct_sign((base-d)*k),
                                 (-1)**(h+1)*direct_sign(a)*direct_sign(k-a-1))

    def test_exact_block_and_bad_input(self):
        result = audit(10000, 11, 20, 3, 2)
        self.assertEqual(result["independent_direct_gram_checks"], 10)
        self.assertEqual(result["raw_prime_sum"], 10)
        self.assertEqual(result["wheel_prime_sum"], [-10241, 2000])
        self.assertEqual(result["centered_prime_sum"], [30241, 2000])
        self.assertEqual(sum(g["ordered_pairs"] for g in result["groups"].values()),
                         result["rows"]**2)
        with self.assertRaises(ValueError):
            audit(10000, 10, 20, 3, 2)


if __name__ == "__main__":
    unittest.main()
