#!/usr/bin/env python3
"""Exact finite checks for the cofactor-filter obstruction; standard library only."""

from fractions import Fraction
from math import gcd, isclose, log, log10, pi, tan


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def mobius(n):
    factors = 0
    for p in range(2, n + 1):
        if n % p == 0:
            n //= p
            factors += 1
            if n % p == 0:
                return 0
    assert n == 1
    return (-1) ** factors


def prime_factors(n):
    factors = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            n //= p
            factors[p] = factors.get(p, 0) + 1
        p += 1
    if n > 1:
        factors[n] = factors.get(n, 0) + 1
    return factors


def functional(coefficients, c):
    return sum(value for q, value in coefficients.items() if c % q == 0)


def model_vectors(coefficients):
    # The formal coordinates are T0, MR*T1 and (log p)*T1 for each prime p.
    vector = {}

    def add(key, value):
        vector[key] = vector.get(key, Fraction(0)) + value

    for q, value in coefficients.items():
        if q % 11:
            add("log11", Fraction(11 * value, 10 * q))
        else:
            add("T0", Fraction(-11 * value, q))
            add("MR", Fraction(11 * value, q))
            for p, exponent in prime_factors(q).items():
                add(f"log{p}", Fraction(11 * value * exponent, q))
    return {key: value for key, value in vector.items() if value}


def grouped_model(coefficients):
    A = sum((Fraction(value, q) for q, value in coefficients.items() if q % 11), Fraction())
    B = sum((Fraction(value, q) for q, value in coefficients.items() if q % 11 == 0), Fraction())
    logs = {}
    for q, value in coefficients.items():
        if q % 11 == 0:
            for p, exponent in prime_factors(q).items():
                logs[p] = logs.get(p, Fraction()) + Fraction(value * exponent, q)
    result = {"T0": -11 * B, "MR": 11 * B}
    for p, value in logs.items():
        result[f"log{p}"] = 11 * value
    result["log11"] = result.get("log11", Fraction()) + Fraction(11, 10) * A
    return {key: value for key, value in result.items() if value}


def check(D):
    units = [q for q in range(1, D + 1) if gcd(q, 30) == 1]
    forced = {}
    for c in units:
        target = int(c == 1)
        forced[c] = target - sum(v for q, v in forced.items() if c % q == 0)
    ordinary = {q: mobius(q) for q in units}
    assert forced == ordinary

    # Invert an independently chosen arbitrary short-cofactor profile.
    profile = {c: (c % 5) - 2 for c in units}
    reconstructed = {
        q: sum(mobius(q // d) * profile[d] for d in divisors(q))
        for q in units
    }
    assert all(functional(reconstructed, c) == profile[c] for c in units)

    # Directly enumerate subsets of distinct prime factors, including powers.
    comparisons = 0
    for c in range(1, D * D + 1):
        if gcd(c, 30) != 1:
            continue
        primes = list(prime_factors(c))
        direct = 0
        for mask in range(1 << len(primes)):
            q, sign = 1, 1
            for i, p in enumerate(primes):
                if mask & (1 << i):
                    q *= p
                    sign = -sign
            if q <= D:
                direct += sign
        assert functional(forced, c) == direct
        comparisons += 1

    assert model_vectors(forced) == grouped_model(forced)
    assert model_vectors(reconstructed) == grouped_model(reconstructed)
    return len(units), comparisons


def finite_contributions():
    X, R = 1000, 101
    cofactors = (1, 7, 11, 13)
    ordinary = {1: 1, 7: -1, 11: -1}
    changed = {1: 1, 7: 4, 11: 2}
    scale = X ** log10(1 / tan(pi / 22)) / log(X)

    def weight(n):
        return 1 if sum(map(int, str(n))) % 2 else -1

    def prime(n):
        return n > 1 and all(n % d for d in range(2, int(n ** 0.5) + 1))

    for c in cofactors:
        products = [c * p for p in range(R + 1, 2 * X)
                    if X <= c * p < 2 * X and prime(p)]
        independent = [n for n in range(X, 2 * X)
                       if max(prime_factors(n)) > R
                       and n // max(prime_factors(n)) == c]
        assert products == independent
        values = [weight(n) * log(n // c) / log(n) for n in products]
        signed, absolute = sum(values), sum(map(abs, values))
        normal = functional(ordinary, c)
        control = functional(changed, c)
        assert isclose(sum(v * normal for v in values), signed * normal, abs_tol=1e-12)
        print(f"c={c} count={len(values)} raw_signed={signed:.9f} "
              f"raw_absolute={absolute:.9f} "
              f"mobius_signed={signed * normal:.9f} "
              f"mobius_absolute={absolute * abs(normal):.9f} "
              f"control_signed={signed * control:.9f} "
              f"control_absolute={absolute * abs(control):.9f} "
              f"mobius_normalized={signed * normal / scale:.9f}")
    print(f"finite scale X^beta/log(X)={scale:.9f}")


def main():
    rows = {D: check(D) for D in (1, 7, 11, 32, 64, 128)}
    assert functional({1: 1}, 7) == 1
    assert functional({1: 1, 7: -1}, 11) == 1
    original = {1: 1, 7: -1, 11: -1}
    assert functional(original, 1) == 1
    assert functional(original, 7) == functional(original, 11) == 0
    assert functional(original, 13) == 1
    assert model_vectors(original) == grouped_model(original)

    # Even freely changing the other coefficients cannot distinguish 1 and 13.
    changed = {1: 1, 7: 4, 11: 2}
    assert functional(changed, 1) == functional(changed, 13) == 1
    assert functional(changed, 7) != 0 and functional(changed, 11) != 0
    assert model_vectors(changed) != model_vectors(original)
    powers = {1: 3, 77: 1, 121: 1}
    assert model_vectors(powers) == grouped_model(powers) == {
        "T0": -Fraction(1, 7) - Fraction(1, 11),
        "MR": Fraction(1, 7) + Fraction(1, 11),
        "log7": Fraction(1, 7),
        "log11": Fraction(33, 10) + Fraction(1, 7) + Fraction(2, 11),
    }
    print("D: (unit coefficients, independent cofactor comparisons)")
    for D, result in rows.items():
        print(f"{D}: {result}")
    print("D=11 witness: F(1)=F(13)=1; F(7)=F(11)=0")
    print("negative control: changed coefficients break short cancellation and model")
    print("exact symbolic J0 and arbitrary-profile inversion checks: passed")
    finite_contributions()


if __name__ == "__main__":
    main()
