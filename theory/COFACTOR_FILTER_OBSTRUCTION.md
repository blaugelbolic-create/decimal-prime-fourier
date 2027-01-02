# Exact obstruction to redesigning the short cofactor filter

Inputs: `COFACTOR_MOBIUS_TRANSFER.md`, especially (1)–(3);
`VALUATION_PATTERN_TRANSFER.md`, section 2; and `LARGE_FACTOR_TRANSFER.md`.
The existing diagnostic is `verify_cofactor_mobius.mjs`. The checkout used for
this analysis was commit `47cbaec381063878f3bf210aaff9d8a66b93d394`.
The results below depend on the previously stated centered divisor estimate;
they do not prove the conjectured prime asymptotic.

## Filter and signed model

Use the notation and hypotheses of `COFACTOR_MOBIUS_TRANSFER.md`: in
particular fixed alpha > 1/2, delta > 0, alpha+delta < beta-gamma,
R=(10X)^alpha, D=floor(X^delta), and q coprime to 30. For real coefficients
a_q, set

    F(c) = sum_{q<=D, q|c} a_q.

All relevant cofactors are coprime to 30. An actual prime has c=1 and is
preserved exactly when a_1=1. Write E_q=J(q)-J0(q) and

    A = sum_{q<=D, 11∤q} a_q/q,
    B = sum_{q<=D, 11|q} a_q/q,
    C = sum_{q<=D, 11|q} a_q log(q)/q,
    H = (11/10) log(11) A + 11 M_R B + 11 C.

All sums here also require (q,30)=1. Substitution of both branches of J0
gives the exact signed model identity

    sum_q a_q J0(q) = -11 B T0 + H T1.                 (1)

In particular the desired target W11=(33/8)T1 has **positive** sign. The
exact condition on the model for this target at the requested scale is

    -11 B T0 + (H-33/8) T1 = o(X^beta/log X).          (2)

It is sufficient, separately, that B=o(1/log X) and H=33/8+o(1), using
the archived bounds for T0,T1. These separate conditions are not asserted
necessary: T0 and T1 are related, so cancellation between the two terms in
(2) is possible. Exact matching for formally independent T0 and T1 instead
requires B=0 and H=33/8. In particular one must retain both the M_R B and
the log(q) contribution C; setting only an ordinary sieve density is not
enough.

The archived simultaneous bound implies

    |sum_q a_q E_q| <= max_q |a_q| sum_q |E_q|.

Thus coefficients bounded by any fixed power of log X retain arbitrary
logarithmic savings. This is a sufficient norm condition, not a claim about
all possible growing coefficients. It uses no divisor past D and therefore
does not enlarge the supported alpha+delta budget.

## Theorem: the short conditions fix every coefficient

Suppose F(1)=1 and F(c)=0 for every integer 1<c<=D coprime to 30.
Then necessarily

    a_q = mu(q)  for every q<=D with (q,30)=1.          (3)

Conversely these coefficients satisfy all those conditions. Indeed, the
equations are triangular under increasing c:

    a_c = F(c) - sum_{q|c, q<c} a_q.

Equivalently, Möbius inversion gives
`a_q = sum_{d|q} mu(q/d) F(d)`. Every divisor of a unit is a unit.
The prescribed values hence give (3), including a_q=0 at nonsquarefree q.
The converse is the elementary identity `sum_{q|c} mu(q)=[c=1]`.
Consequently, at the same D there is **no** different filter in this class
that preserves primes, keeps *all* short cancellations, and additionally
cancels a pattern where the ordinary truncated Möbius filter is nonzero.
It may already cancel some long patterns, for example whenever rad(c)<=D.

More generally, if the short values are instead an arbitrary profile g(c),
the same inversion recovers every a_q uniquely. If only some of the short
equations are imposed, the unconstrained short values are exactly the free
coordinates; a long value is the corresponding linear combination of
them. The model equation (2) supplies further aggregate information, but
does not individually measure the long cofactor values or establish their
signed correlation with the digit weight.

## Explicit witness and absolute obstruction

For any prime ell>D, coprime to 30, the only allowed divisor of ell is 1.
Hence F(ell)=F(1)=a_1, for **every** coefficient choice, not merely the
Möbius choice. Exact prime preservation and cancellation of all such prime
cofactors are incompatible, even if all other short conditions are dropped.
The smallest unit witness is D=1, c=7. The smallest cutoff with a
nonvacuous short composite-cofactor condition is D=7: a_1=1, a_7=-1
cancel c=7, but F(11)=1. At D=11 the exact same-cutoff comparison is
a_1=1, a_7=a_11=-1, with F(7)=F(11)=0 and F(13)=1; no smaller unit c>11
exists. Altering a_7 or a_11 cannot change F(13).

For D=11, (1) also makes the finite-model distinction explicit:

    sum_q mu(q) J0(q)
      = T0 - (M_R + (2/35) log 11) T1.

This is not identically W11 at finite D. The archived Möbius theorem obtains
W11 asymptotically as D=X^delta grows, using its restricted Möbius estimates;
it does not assert exact finite-D equality.

The obstruction is not just a finite example. For sufficiently large X,
take prime ell in (D,2D] and prime p with ell*p in I. The prime number theorem
gives, uniformly over these ell, a positive constant times X/(ell log X)
choices of p, and there are a positive constant times D/log X choices of
ell. Because alpha+delta<beta-gamma<1, p>R and p>ell for sufficiently large
X; the representation is unique. For a_1=1 each such composite has F(ell)=1,
and log(p)/log(ell*p) is bounded below by a positive constant. Its absolute
weighted contribution is therefore at least a constant times X/log^2 X in
total, far larger than X^beta/log X. This reproduces the type of obstruction
recorded in `RETROSPECTIVE_AUDIT_2026_12_11.md`, now for **every** exactly
prime-preserving divisor filter at the same D. It does not rule out signed
cancellation; that remains the missing analytic input.

## Certificate and negative controls

Run, with the Python standard library:

    python theory/verify_cofactor_filter_obstruction.py

At the input commit and with the new checker, this produced:

    D: (unit coefficients, independent cofactor comparisons)
    1: (1, 1)
    7: (2, 14)
    11: (3, 33)
    32: (9, 273)
    64: (17, 1092)
    128: (34, 4369)
    D=11 witness: F(1)=F(13)=1; F(7)=F(11)=0
    negative control: changed coefficients break short cancellation and model
    exact symbolic J0 and arbitrary-profile inversion checks: passed

The checker constructs the coefficients recursively, compares them with an
independently calculated Möbius function, inverts an arbitrary profile, and
compares F(c) through D^2 against a separate subset-of-prime-factors
enumeration. Rational arithmetic checks (1) symbolically, including q=77
and q=121, without treating logarithms as floating-point approximations.
The deliberately changed coefficients fail both short cancellation and the
original model, while still giving F(13)=F(1). These checks establish finite
identities only.

The same command enumerates p*c in [1000,2000), with p>R=101, D=11 and
the four displayed cofactors, and independently reconstructs the same
integers by factoring each n in the interval. Below are the raw signed and
absolute sums of `w(n) log(p)/log(n)`, and their filtered counterparts.
The control uses a_1=1, a_7=4, a_11=2. These log-weighted values are
floating point, unlike the exact coefficient checks.

| c | count | raw signed | raw absolute | Möbius signed | Möbius absolute | control signed | control absolute |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 135 | 7.000000000 | 135.000000000 | 7.000000000 | 135.000000000 | 7.000000000 | 135.000000000 |
| 7 | 27 | 0.702823899 | 19.802423828 | 0 | 0 | 3.514119496 | 99.012119142 |
| 11 | 16 | -1.278281238 | 10.772139127 | 0 | 0 | -3.834843713 | 32.316417381 |
| 13 | 10 | 0.017897318 | 6.531348601 | 0.017897318 | 6.531348601 | 0.017897318 | 6.531348601 |

Here X^beta/log X=48.706068819, so the Möbius signed rows normalize to
0.143719257, 0, 0, and 0.000367456 respectively. These are selected
cofactor rows, not the full composite remainder.

The diagnostic D values are not claimed to lie in the
asymptotic divisor-budget regime. They do not prove (2), a signed composite
estimate, or the prime conjecture.

The attempted stronger improvement—exactly retaining all short zeroes and
also zeroing a previously surviving pattern—fails by (3). No relaxed or
multiscale construction is claimed here; any such construction must state
which short equations it gives up, control its coefficient norm and prove
the remaining signed composite estimate. No novelty or priority claim is
made for Möbius inversion or the prime number theorem.
