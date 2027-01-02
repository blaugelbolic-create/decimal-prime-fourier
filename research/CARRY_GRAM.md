# Exact multiplication-carry correlations

For nonnegative integers d,e and decimal digits z_j of k processed least significant first, multiplication carries evolve as

 c'_d=floor((d z_j+c_d)/10), u_d=(d z_j+c_d) mod 10,

and similarly for e. The sign of the emitted digit pair is (-1)^(u_d+u_e). After all digits of k, multiply by (-1)^(s(c_d)+s(c_e)) to include the remaining digits. Track k mod 11 by adding (-1)^j z_j, and enforce gcd(k,10)=1 on the first digit. To count k<N, keep a comparison flag for the processed low digits: a higher unequal digit overrides the old comparison, and equality preserves it. At the end keep only '<'. Prefix subtraction gives any interval.

For the first j low digits with common value t in [0,10^j), the two carries are floor(dt/10^j), floor(et/10^j). As t increases, the pair can change at no more than d+e-2 internal breakpoints when d,e are positive. Thus at most d+e-1 possible pairs (use max(1,d+e) including zero). Including the 11 residues and three comparison states, at most 33 max(1,d+e) states occur per layer. Exact integer arithmetic gives the row correlation by residue in O((d+e) log N) state transitions up to absolute constants, not O(N). This is an algorithmic bound in terms of the multipliers, not in their bit lengths.

Let the raw signed weight be w(n)=-(-1)^s(n), and the raw periodic proxy v_r=110/(4|J|) sum_{n in J,(n,10)=1,n mod 11=r} w(n). On the intersection of the k-ranges with dk,ek in J, the exact centered Gram entry is sum_k [w(dk)-v_{dk mod 11}][w(ek)-v_{ek mod 11}]. Obtain it from the two-factor signed count, two single-factor counts, and the unsigned residue counts using the same automaton (a zero multiplier gives sign +1). All corrections are rational, no numerical quadrature. The implementation uses exact Fraction for them and checks against enumeration. This is the raw, not log-weighted version of the centered kernel; partial summation with smooth weights can use the exact raw correlation prefixes, but the high-order uniform bound remains open. Large common divisors and nearby multipliers are included deliberately as adversarial tests. Novelty of the carry technique has not been established.

## Rectangular blocks: identities and a norm obstruction

The following is an additional analysis, not a prime theorem. Put
`f(n)=(-1)^s(n)`, `w=-f`, and `E(n)=w(n)-v[n mod 11]`. Take
`J=[X,2X)`, `X=10^m`. On a common rectangle of rows `d` and columns `k`
with `dk in J`, define `A[d,k]=E(dk)` for `(k,10)=1` and
`G=A A^T`. Its ordered entries are the centered correlations above.
The periodic contribution `v` is a fixed residue-11 wheel proxy, not a
statement about primes and not the centered kernel.

Several exact reductions help interpret an entry; none discards an error term:

* If `d=ga, e=gb`, substituting `t=gk` changes the interval to
  `gL<=t<gU`, with `g|t` and `(t/g,10)=1`. When `(g,10)=1` the last
  condition is `(t,10)=1`. This is a divisibility-restricted correlation
  of `at,bt`, **not** an unrestricted one. If `11|g`, the residue map
  collapses, so the 11 residue counts must still be retained.
* `f(10^h n)=f(n)` and `10^h r=(-1)^h r (mod 11)`. Thus a decimal shift
  preserves raw correlations, while the centered term uses
  `v[(-1)^h r]`; an even shift preserves it exactly. Decimal-shifted rows
  are generally inadmissible together in the same `[X,2X)` product block.
* Coincident rows satisfy `sum f(dk)^2=N`, the number of eligible columns.
  Their centered entry is `sum (w(dk)-v[dk mod 11])^2`, not `N` or a
  formula with a single constant `v[d mod 11]`.
* For `e=d+q`, write `dk=10^h A+r` and `qk=10^h B+t`, with
  `0<=r,t<10^h`. Then exactly
  `f(ek)=f(A+B+floor((r+t)/10^h))*f((r+t) mod 10^h)`.
  This displays the carry for a near pair, but does not imply
  independence or small correlation.
* For a complementary pair `d+e=10^h`, with `(dk,10)=1`, write
  `dk=10^h A+r`. Since `r>0`,
  `f(dk)f(ek)=(-1)^(h+1) f(A)f(k-A-1)`. This follows from
  `ek=10^h(k-A-1)+(10^h-r)` and the digit complement identity.
  It removes the low digits exactly, but the remaining quotient
  correlation is not automatically small.
* For half-open `J` and a proposed `[L,U)`, the actual common endpoints are
  `max(L,ceil(X/d),ceil(X/e))` and
  `min(U,ceil(2X/d),ceil(2X/e))`. Prefix subtraction is exact, including
  endpoint residues. A common rectangle is only a portion of the hyperbola.

### A proved limitation of coefficient-blind Gram bounds

Let `D=X^theta`, `K=X/D`, with fixed `0<theta<1/2`, and take, for example,
rows `d` in `[D,1.1D]` coprime to 30 and columns
`k` in `[1.1K,1.2K]` coprime to 10. For large X all their products lie
in J. The prior digit Fourier estimate gives `max_r |v_r| << X^(beta-1)`,
where `beta=log10(cot(pi/22))=.8423066738...`. Consequently every diagonal
entry is `(2/5+o(1)) times the column interval length`, uniformly in d.
This follows directly from `|w|=1`, not from a cancellation hypothesis.
In particular `||G||op >= cK` and `||A||op >= c sqrt(K)`.

Let the short Möbius cutoff be `H=X^delta`, with `delta<theta`, and
`a_d=m_H(d)` from `COFACTOR_MOBIUS_TRANSFER.md`; let `b_k` be the prime
indicator. The prime number theorem in these fixed proportional intervals
gives `||a||_2 >= c sqrt(D/log D)` because every prime `d>H` has
`m_H(d)=1`, and `||b||_2 >= c sqrt(K/log K)`. If also
`theta<1-alpha`, all these prime columns exceed the cofactor cutoff
`R=(10X)^alpha` for sufficiently large X. For the full-column matrix,
the right side of the uniform estimate

`|a^T A b| <= ||a||_2 ||A||op ||b||_2`

is therefore **at least** `c X/(sqrt(D) log X)`. Thus, for any fixed
`delta<theta<min(2-2 beta,1-alpha)`, this certificate alone cannot
establish `o(X^beta/log X)`, even if all off-diagonal entries were removed
perfectly. Here `2-2 beta=.3153866523...`. The statement is about the
size of a *bound*, not a lower bound for the signed bilinear sum.
Restricting the operator itself to prime columns weakens the row lower
bound by a logarithm but leaves the same strict power-range obstruction.
The actual factor `log k/log(dk)` is bounded above and below by positive
constants on these rectangles; its row square norm has the same power
lower bound. It cannot remove this obstruction.

Conversely, an off-diagonal estimate could still help a nonempty range.
If, uniformly over the needed common rectangles and endpoint cuts,
the sum of absolute off-diagonal entries in every row is `O(K)`, then
Gershgorin and the diagonal give `||G||op=O(K)`. It would suffice, for
example, to prove this after explicitly bounding **all** removed
resonances and their interactions; alternatively an `O(K)` Frobenius
norm for the off-diagonal matrix would suffice. These are unproved
assumptions, not consequences of the experiments. The elementary
`sum_{d~D} |m_H(d)|^2 <= sum tau(d)^2 << D log^C X` and the prime
count give the unweighted rectangle estimate

`|a^T A b| << X D^(-1/2) log^C X`.

It is `o(X^beta/log X)` for `D>=X^(2-2 beta+epsilon)`. This gives a
conditional nonempty slice below `X^(1-alpha)` for the allowed alpha.
To use it in the actual remainder one would additionally need uniform
endpoint/weight control, a justified decomposition of the hyperbolic
region, and summation over all blocks, including the smaller D range.
For the logarithmic factor a uniform rectangle bound can be combined with
two-variable partial summation; one cannot simply assume it is separable.
No such aggregate estimate or complete transfer is proved here.

## Reproducible finite block checks

The following runs used commit `0d0465824c326186dfafde9365599288171856d0`.
Set `GITHUB_SHA` to that revision when reproducing. The independent direct
check calculates decimal digit sums from strings, while the other path
uses the multiplication-carry automaton. Every upper-triangular centered
entry and the full coefficient-weighted energy agree exactly as fractions.
The Möbius coefficients were also compared independently with a prime-factor
sieve for all `d<=250, H<80` (19,750 cases).

```
GITHUB_SHA=$(git rev-parse HEAD) python research/carry_gram_blocks.py --x 10000 --d0 11 --d1 20 --cutoff 3 --near 2
GITHUB_SHA=$(git rev-parse HEAD) python research/carry_gram_blocks.py --x 100000 --d0 21 --d1 40 --cutoff 5 --near 4
GITHUB_SHA=$(git rev-parse HEAD) python research/carry_gram_blocks.py --x 1000000 --d0 41 --d1 80 --cutoff 7 --near 6
GITHUB_SHA=$(git rev-parse HEAD) python research/carry_gram_blocks.py --x 10000000 --d0 81 --d1 140 --cutoff 11 --near 8
python -m unittest discover -s research -p 'test_carry_gram_blocks.py' -v
```

Each run restricts columns to the exact common product interval, and
uses `a_d=m_H(d)` and prime columns. In all four runs the prime columns
exceed `sqrt(2X)`; consequently each `dk` has that column as its unique
largest prime factor. The cutoffs are finite diagnostics, not the tiny
asymptotic cutoff claimed in the transfer theorem.

| X | rows, unit columns, prime columns | `sum a_d^2` | raw signed / absolute | wheel signed / absolute | centered signed / absolute |
|---:|---:|---:|---:|---:|---:|
| 10^4 | 4, 57, 22 | 4 | 10 / 88 | -5.1205 / 25.432 | 15.1205 / 81.6365 |
| 10^5 | 4, 423, 119 | 4 | 34 / 476 | 2.472525 / 92.725875 | 31.527475 / 451.876175 |
| 10^6 | 12, 370, 85 | 10 | -32 / 850 | 15.8272125 / 104.9841375 | -47.8272125 / 837.2274875 |
| 10^7 | 16, 9361, 1997 | 12 | -262 / 23964 | 140.64940725 / 2252.97257075 | -402.64940725 / 23679.47099975 |

These table values are decimal displays of exact rational outputs. The
log-weighted centered signed / absolute values are respectively
`11.055509 / 58.831740`, `22.488129 / 323.045379`,
`-34.303270 / 597.616696`, and `-287.330386 / 16932.388509`.
The original target scales `X^beta/log X` are approximately `254.069`,
`1413.669`, `8193.569`, and `48846.448`. Logarithms and these normalizations
are floating-point diagnostics. The direct prime-column sum is *not*
replaced by the wheel sum.

For the unclassified ordered off-diagonal entries, after excluding
diagonal, `|d-e|<=near`, and then shared-gcd pairs in that order, the
counts and centered signed / absolute masses were
`8, -34.209 / 34.209`; `10, -114.004 / 234.613`;
`96, 195.170 / 2411.525`; `178, 4316.701 / 17991.732`.
These categories are diagnostic choices, not a complete classification
of resonances. Their absolute masses are not bounds on the signed
cofactor remainder; neither these finite results nor removing the chosen
categories proves the needed uniform row, Frobenius, or operator bound.
The run outputs retain exact squared Frobenius masses, coefficient norms,
unweighted Cauchy--Schwarz bounds and signed/absolute contributions.
No claim of novelty or resolution of the original prime asymptotic is made.
