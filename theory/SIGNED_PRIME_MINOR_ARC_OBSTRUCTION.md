# Signed prime minor-arc obstruction: region audit and falsification

Audit of public checkout `09aefe9e1203fc371e7463249087bfd9cf54f95f`, whose requested starting point is `80182fcff97e5a35ba56ffcd4cc586b3c352f093`. No files or statements from the fixed-wheel recurrence audit are reused as prime evidence. No network or external input was used. The unconditional prime asymptotic remains open.

## Target, normalization, and established region union

Let `X=10^m`, `L=log X`, `I=[aX,(a+1)X)`, `w(n)=(-1)^(s_10(n)+1)`, and

`F(alpha)=sum_(n in I) w(n)e(n alpha)/log n`,
`G(alpha)=sum_n Lambda(n)psi(n/X)e(n alpha)`.

Here `psi` is the fixed smooth cutoff in JOINT_MINOR_ARC_TRANSFER.md. The integral `int_0^1 F(alpha) conjugate(G(alpha)) d alpha` is a **signed** smoothed Mangoldt sum. Removing prime powers changes it by `O(sqrt(X) log X)`, negligible after normalization by `X^beta/L`, where `beta=log_10(cot(pi/22))`. The target is

`P(I) - W_11(I) = o(X^beta/L)`,
where `P(I)=sum_(p in I) w(p)` and `W_11(I)=(33/8)sum_(n in I,(n,330)=1) w(n)/log n`.

The following is the union of controlled *continuous* sets, with the simultaneous constraints retained. If `C` is any listed set, the signed integral on it is bounded by its displayed absolute mass; no signed cancellation is inferred from a discrete FFT.

| Set / assumptions | Denominators and widths | Contribution and status |
|---|---|---|
| Existing unconditional major arcs | `q<=Q0=exp(kappa sqrt(L))`, radius `U0/X`, `U0=exp(kappa sqrt(L))`, with sufficiently small fixed `kappa` | Signed integral equals `W_11(I)+O_A(X^beta/L^A)` by the prior major-arc evaluation; see JOINT_MINOR_ARC_TRANSFER.md §5. |
| Rational-shell narrow arcs, unconditional | `Q0<q<=R=X^beta/L^6`, `|alpha-r/q|<=2L^2/(qX)` | `int_C |FG| << X^beta/L^3` (take `A=3,B=2` in §2). This is the sum over shells/arcs, so overlaps do not invalidate the upper bound. It is not all frequencies with a good Dirichlet approximation. |
| Stronger narrow shell widths, unconditional | `Q0<=D<=sqrt(X)`, `D<=q<2D`, half-width `h1=D^(eta/2)/(D V(D))`, `V(D)=X/sqrt(D)+X^(4/5)+sqrt(XD)` | Per shell `int |FG| << X^beta D^(-eta/2)L^3`. Separately, for any `D<=X`, half-width `h2=X^(beta-1)/((X+D^2)L^(A+2))` gives total `O(X^beta/L^(A+3/2))`. The width hypotheses are part of these results. |
| Rational-shell far wings, unconditional | Dyadic `D<=q<2D`, `B0/(2X)<=|t|<=B0/X`, `alpha=r/q+t`; require `DB0<=X^(2/5)`. For the stated stretched-exponential saving also require `B0>=exp(kappa' sqrt(L))` and `D<=B0^(1/2000)`. | `int_C |FG| << X^beta L^3 D^(1/2-eta)B0^(-sigma)`, `sigma=beta-gamma-1/2>27/100000`, `eta=2sigma`. Under the extra relation this saves `exp(-c sqrt(L))`, even summed over `O(L^2)` pairs. The unrestricted part of the same `DB0` domain is not thereby controlled. |
| GRH major arcs | `q<=X^(1/3)`, common half-width `L^2/X`; disjointness requires `2L^2 X^(-1/3)<1` | Conditional on GRH for all Dirichlet `L`-functions, the prime-approximation error is power-saving over these arcs and the signed sum of their rational main terms is `W_11(I)+O_A(X^beta/L^A)`. This says nothing about the complement, even under GRH. |
| Near-maximal Fourier band, unconditional | `|F|>=X^beta exp(-epsilon sqrt(m)/log(m+2))/L`; this is a frequency-value condition, not an arc-width condition | Outside radius `2exp(kappa sqrt(m))/X` about reduced fractions with `q in {11,22,55,110}`, `int |FG| << (X^beta/L)exp(-c sqrt(m))`. It does not classify fixed-power large values or control the complement of the band. |

The exponent inputs and proofs are in JOINT_MINOR_ARC_TRANSFER.md §§2–5, RATIONAL_TAIL.md §§1–3, and NEAR_MAXIMAL_ARITHMETIC_CLASSIFICATION.md §§3–5. Their hypotheses are not interchangeable: in particular `q<=X^(1/3)` GRH arcs, unconditional narrow arcs of width `L^2/(qX)`, far wings with `DB0<=X^(2/5)`, and the near-maximal value band are distinct sets. The balanced reduction and cofactor/Möbius transfer are algebraic/Type-I reductions, not further continuous arc coverage; the balanced Type-II condition and the composite cofactor remainder remain open.

Separately, the unconditional ordinary-PNT rational model has an absolute tail bound for `L0=(log X)^B`, `L0<=q<=R<=X^0.5002`:

`sum_q |mu(q)|/phi(q) sum_(r mod q)* int_0^1 |F(r/q+t)V(t)| dt <<_A X^beta/L^A`,

for suitable `B=B(A)`, with `V(t)=sum_n psi(n/X)e(nt)`. This is not a bound for the actual prime transform `G`: its approximation error in this power-sized denominator range is not controlled unconditionally. It therefore cannot be added to the actual-prime arc union above.

## Exact residual and the failed joint-bound route

For Dirichlet parameter `Q=floor(X/L^2)`, select an approximant `r/q` with `q<=Q` and `|alpha-r/q|<=2L^2/(qX)`. After removing the major arcs, the narrow arcs above, the controlled far-wing boxes, and the near-maximal band, the residual still includes frequencies for which this selected approximant has `q>R`, `|G|>X^0.5002`, and

`X^(beta-1)|G|/L^4 < |F| < X^beta exp(-epsilon sqrt(m)/log(m+2))/L`.

It also includes uncovered denominator/offset pairs such as `D=B0=X^(1/5)`. At that pair the far-wing estimate has exponent

`(1/2-eta)/5 - sigma/5 = (1/2-3sigma)/5 > 1/25`,

so the absolute estimate grows relative to `X^beta`; it cannot be extrapolated to a saving. The exact exponent checker verifies this as an intentional negative control.

A plausible coupled sufficient condition on this residual `Omega` is the restricted cross-energy estimate

`(int_Omega |F|^2)^(1/2) (int_Omega |G|^2)^(1/2) = o(X^beta/L)`.

Cauchy would then give the required signed integral there. Existing global Parseval/Chebyshev energies do not give this: the residual's small measure does not provide a sufficiently small restricted `G` energy. The public sparse-set model in ALTERNATIVE_JOINT_OBSTRUCTION.md falsifies deriving a pointwise `h=0` bound from the available unsigned progression tests plus a cyclic-shift mean-square bound. Its two rough Bernoulli sets have signed residual `+(1+o(1))X^beta/L` and `-(1+o(1))X^beta/L`, while both satisfy the stated progression and cyclic-average controls. They are **not primes**. Thus this is a counterexample to that information-only implication, not to the prime asymptotic. A new bound must exploit prime-specific arithmetic, for example a signed multiplicative-character/coupled digital-block estimate; none is proved here.

One nontrivial restricted estimate does follow from existing public inputs. On `|G|<=X^0.5002`,

`|int F conjugate(G)| <= X^0.5002 int|F| << X^(gamma+0.5002)/L = o(X^beta/L)`,

using the digital `L1` bound and the exact reserve `beta-gamma>0.50027`. On `|F|<=X^(beta-1)|G|/L^4`, Parseval gives `|int F conjugate(G)|<=X^(beta-1)L^(-4)int|G|^2 << X^beta/L^3`. Both are absolute bounds on restricted regions; neither supplies cancellation on `Omega`.

## Evidence, independent checks, and status

The finite continuous-shell diagnostic is not a theorem. `research/joint_transfer_audit.py --mode continuous --digits 2` reports raw `signed` shell integrals and `cauchy_upper` (an upper bound for absolute mass), normalized by `X^beta/L`; its independent small-arc Gauss–Legendre checks are separate from the Ramanujan-kernel/FFT computation. `--mode integer` independently checks Dirichlet approximation, the transference determinant inequalities, Ramanujan sums, and the exact exponent reserve. The compact exact checker added alongside this note certifies the stated rational exponent inequalities and deliberately detects the failed `D=B0=X^(1/5)` extension. Finite FFT/quadrature outputs are diagnostics only.

As a bounded independent check, standard-library Simpson quadrature was applied directly to `F conjugate(G)` at `X=100`, `I=[100,200)`, with the two reduced centers `0/1,1/2`, half-width `1/X`, and the same smooth cutoff. The normalization was `X^beta/L=10.504313223`. The full signed integral was `1.80952380952` (direct prime signed count `3`, prime-power correction `-1.19047619048`); the wheel value was `2.21565537799`, so the finite signed difference was `0.78434462201`. For `q=1`, raw signed and absolute arc masses were `-0.00584906503166` and `0.0206283765207` (normalized `-0.000556825078` and `0.00196380059`). For `q=2`, they were `-0.0582122120283` and `1.77776484011` (normalized `-0.00554174374` and `0.169241416`). Combined, the signed/absolute arc masses were `-0.06406127706` / `1.79839321663` (normalized `-0.00609856882` / `0.171205216`). Independent direct Ramanujan-sinc kernel sums differed from the Simpson values by `4.87e-12` and `1.32e-10`; doubling Simpson resolution changed them by `7.32e-11` and `1.98e-9`. These small-`X` values are numerical diagnostics, not evidence for an asymptotic. The repository's NumPy-based `joint_transfer_audit.py` commands were unavailable in this environment (`ModuleNotFoundError: numpy`); no dependency was installed.

Source audit at the requested baseline: unconditional narrow shells and far wings are `theory/JOINT_MINOR_ARC_TRANSFER.md:24-67`, and the exact residual is `theory/JOINT_MINOR_ARC_TRANSFER.md:69-78`. The ordinary-model tail and conditional GRH region are `theory/RATIONAL_TAIL.md:9-38`; the near-maximal band and its fixed-power counterexample are `theory/NEAR_MAXIMAL_ARITHMETIC_CLASSIFICATION.md:3-44`. The sparse progression/cyclic obstruction is `theory/ALTERNATIVE_JOINT_OBSTRUCTION.md:7-18`. The old balanced spectral criterion is explicitly superseded in `theory/BALANCED_PRIME_REDUCTION.md:1-3`; the corrected open condition and remaining issue are `theory/MULTISCALE_PRIME_REDUCTION.md:66-75`. The cofactor/Möbius reduction still ends in an unproved composite-only remainder (`theory/COFACTOR_MOBIUS_TRANSFER.md:44-57`). These are separate analytic and algebraic reductions, not an assumption that wheel behavior equals prime behavior.

No new continuous region or prime asymptotic is claimed. The tight blocker is the signed prime-specific cross-energy on the residual above; the strongest current conclusions are the unconditional/conditional region union and restricted estimates just stated. No priority claim is made.
