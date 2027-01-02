"""Exact rectangular carry-Gram audit with an independent direct calculation."""
import argparse
from fractions import Fraction
import json
import math
import os

from carry_gram import interval, proxy


def direct_sign(n):
    return 1-2*(sum(int(c) for c in str(n)) % 2)


def fraction(x):
    return [x.numerator, x.denominator]


def primes(n):
    sieve = bytearray(b"\1") * (n + 1)
    sieve[:2] = b"\0\0"
    for p in range(2, math.isqrt(n) + 1):
        if sieve[p]:
            sieve[p*p:n+1:p] = b"\0" * ((n-p*p)//p+1)
    return sieve


def mobius_cutoff(d, cutoff):
    total = 0
    for q in range(1, min(d, cutoff) + 1):
        if d % q:
            continue
        n, mu, p = q, 1, 2
        while p*p <= n:
            if n % p == 0:
                n //= p
                mu = -mu
                if n % p == 0:
                    mu = 0
                    break
                while n % p == 0:
                    n //= p
            p += 1
        if mu and n > 1:
            mu = -mu
        total += mu
    return total


def audit(x, d0, d1, cutoff, near):
    if not (x > 1 and 1 < d0 < d1 < 2*d0 and cutoff >= 1 and near >= 0):
        raise ValueError("require x>1, 1<d0<d1<2*d0, cutoff>=1, near>=0")
    ds = [d for d in range(d0, d1) if math.gcd(d, 30) == 1]
    if not ds:
        raise ValueError("empty row set")
    lo = (x + min(ds)-1)//min(ds)
    hi = (2*x + max(ds)-1)//max(ds)
    if hi <= lo:
        raise ValueError("empty common interval")
    ks = [k for k in range(lo, hi) if math.gcd(k, 10) == 1]
    if not ks:
        raise ValueError("no eligible columns")
    v = proxy(x, 2*x)
    counts, _ = interval(0, 0, lo, hi)
    singles = {d: interval(d, 0, lo, hi)[0] for d in ds}
    values = {d: [-direct_sign(d*k)-v[d*k % 11] for k in ks] for d in ds}
    groups = {name: {"pairs": 0, "signed": Fraction(0),
                     "absolute": Fraction(0), "squares": Fraction(0)}
              for name in ("diagonal", "near", "shared_gcd", "remaining")}
    gram = {}
    for i, d in enumerate(ds):
        for e in ds[i:]:
            raw, _ = interval(d, e, lo, hi)
            entry = sum(Fraction(raw[r]) + singles[d][r]*v[e*r % 11]
                        + singles[e][r]*v[d*r % 11]
                        + counts[r]*v[d*r % 11]*v[e*r % 11]
                        for r in range(11))
            direct = sum((a*b for a, b in zip(values[d], values[e])), Fraction(0))
            assert entry == direct, (d, e, entry, direct)
            gram[d, e] = gram[e, d] = entry
            group = ("diagonal" if d == e else "near" if e-d <= near else
                     "shared_gcd" if math.gcd(d, e) > 1 else "remaining")
            multiplicity = 1 if d == e else 2
            g = groups[group]
            g["pairs"] += multiplicity
            g["signed"] += multiplicity*entry
            g["absolute"] += multiplicity*abs(entry)
            g["squares"] += multiplicity*entry*entry

    coeff = {d: mobius_cutoff(d, cutoff) for d in ds}
    sieve = primes(hi)
    prime_ks = [k for k in ks if sieve[k]]
    raw = raw_abs = 0
    wheel = wheel_abs = centered_abs = Fraction(0)
    weighted = weighted_abs = 0.0
    for d in ds:
        for k in prime_ks:
            a = coeff[d]
            raw_term = -a*direct_sign(d*k)
            wheel_term = a*v[d*k % 11]
            centered_term = raw_term-wheel_term
            log_term = float(centered_term)*math.log(k)/math.log(d*k)
            raw += raw_term
            raw_abs += abs(raw_term)
            wheel += wheel_term
            wheel_abs += abs(wheel_term)
            centered_abs += abs(centered_term)
            weighted += log_term
            weighted_abs += abs(log_term)
    energy = sum((coeff[d]*coeff[e]*gram[d, e]
                  for d in ds for e in ds), Fraction(0))
    direct_energy = sum((sum((coeff[d]*values[d][j] for d in ds), Fraction(0))**2
                         for j in range(len(ks))), Fraction(0))
    assert energy == direct_energy and energy >= 0
    beta = math.log10(1/math.tan(math.pi/22))
    scale = x**beta/math.log(x)
    return {
        "commit": os.getenv("GITHUB_SHA", "local"),
        "x": x, "d_range": [d0, d1], "k_range": [lo, hi],
        "rows": len(ds), "columns_coprime_10": len(ks),
        "prime_columns": len(prime_ks), "cutoff": cutoff, "near": near,
        "coefficient_l2_squared": sum(a*a for a in coeff.values()),
        "prime_l2_squared": len(prime_ks),
        "weighted_energy": fraction(energy),
        "raw_prime_sum": raw, "raw_prime_absolute": raw_abs,
        "wheel_prime_sum": fraction(wheel), "wheel_prime_absolute": fraction(wheel_abs),
        "centered_prime_sum": fraction(raw-wheel),
        "centered_prime_absolute": fraction(centered_abs),
        "log_weighted_centered_sum": weighted,
        "log_weighted_centered_absolute": weighted_abs,
        "unweighted_cs_bound": math.sqrt(float(energy)*len(prime_ks)),
        "target_scale": scale, "normalized_log_weighted": weighted/scale,
        "groups": {name: {"ordered_pairs": g["pairs"],
                          "signed": fraction(g["signed"]),
                          "absolute": fraction(g["absolute"]),
                          "frobenius_squared": fraction(g["squares"])}
                   for name, g in groups.items()},
        "independent_direct_gram_checks": len(ds)*(len(ds)+1)//2,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--x", type=int, required=True)
    parser.add_argument("--d0", type=int, required=True)
    parser.add_argument("--d1", type=int, required=True)
    parser.add_argument("--cutoff", type=int, default=3)
    parser.add_argument("--near", type=int, default=2)
    args = parser.parse_args()
    print(json.dumps(audit(args.x, args.d0, args.d1, args.cutoff, args.near), indent=2))
