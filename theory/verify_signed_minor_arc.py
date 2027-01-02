"""Exact rational exponent checks for SIGNED_PRIME_MINOR_ARC_OBSTRUCTION.md."""
from fractions import Fraction as Q


def main():
    def atan_bounds(q):
        partial = sum(
            (Q((-1) ** j, (2 * j + 1) * q ** (2 * j + 1)) for j in range(16)),
            Q(0),
        )
        return partial, partial + Q(1, 33 * q**33)

    atan5_lower, atan5_upper = atan_bounds(5)
    atan239_lower, atan239_upper = atan_bounds(239)
    pi_lower = 16 * atan5_lower - 4 * atan239_upper
    pi_upper = Q(31415926545, 10**10)
    assert pi_lower > 3
    assert 16 * atan5_upper - 4 * atan239_lower < pi_upper

    x = pi_upper / 22
    cot_lower = (1 - x * x / 2) / (x - x**3 / 6 + x**5 / 120)
    ratio_lower = cot_lower / Q(2198, 1000)

    assert ratio_lower**100000 > 10**50027
    sigma_lower = Q(27, 100000)
    wing_saving = Q(1, 4000) - sigma_lower
    assert wing_saving == -Q(1, 50000)

    gamma_base = Q(2198, 1000)
    assert gamma_base**4 > 10
    beta_lower = Q(50027, 100000) + Q(1, 4)
    assert beta_lower == Q(75027, 100000)
    assert beta_lower - Q(7501, 10000) == Q(17, 100000)
    weak_spectrum_margin = Q(50027, 100000) - Q(5002, 10000)
    assert weak_spectrum_margin == Q(7, 100000)

    # beta < 0.9 and gamma > 0.3 imply sigma < 0.1, so the
    # D=B0=X^(1/5) far-wing exponent is strictly greater than 1/25.
    assert Q(22, 3) ** 10 < 10**9
    assert gamma_base**10 > 1000
    failed_extension_lower = (Q(1, 2) - 3 * Q(1, 10)) / 5
    assert failed_extension_lower == Q(1, 25) > 0

    print("PASS: beta-gamma > 50027/100000 by exact integer comparison")
    print("PASS: D<=B0^(1/2000) gives far-wing factor <= B0^(-1/50000)")
    print("PASS: weak-prime-spectrum reserve > 7/100000")
    print("PASS: sparse progression fluctuation exponent 0.7501 is below beta by > 17/100000")
    print("EXPECTED NEGATIVE CONTROL: D=B0=X^(1/5) has exponent > 1/25; no saving follows")


if __name__ == "__main__":
    main()
