# Retrospective integrity audit — 2026-12-11

## Scope and verdict

The canonical research target is the unshifted prime block formula
 D_P(I) = W + o(X^beta/log X),
 W=(33/8) sum_{n in I,(n,330)=1} (-1)^(s_10(n)+1)/log n.
It is OPEN. No claim of publication readiness or worldwide priority. The subsequent statements concern precisely specified related weights; they must not be added together as independent progress toward the missing prime cancellation. This audit is by the same assistant with independent computational methods, NOT independent external peer review. It does not certify every line of every archived note.

## Reproduced evidence in this audit

The original v0.2 ZIP passed 13 SHA256 checks. Its verify.py returned 297 passed comparisons; transfer_checks.py returned 1,000,001 pointwise numerical comparisons, 168,731 rational 64-factor products, and 2,750 exact Ramanujan identities. The earlier L1 certificate was rerun: grid upper margin .00051864, lower .00033946099, continuous margin .00010946099; PASS 2.197 f <= Lf <= 2.198 f. Exact rational exponent comparison (beta-gamma)>.5002 passed again. The trigonometric floating-point tests are not exact inequality certificates; the transfer operator certificate is integer-assisted with an analytic interpolation/error argument, not a proof-assistant artifact.

The original C++ sieve was recompiled and rerun through 10^9, producing a byte-identical primes.csv: 50,847,534 primes, signed count 62,582, prime digit sums 18,661,619. This is a reproduction of the SAME implementation. A separately implemented Boolean sieve and decimal lookup independently reproduced the cumulative prime counts, signed counts and prime-valued digit-sum counts through 10^7, including all original six descriptive observations at 10^4:
 1229 primes; 652 odd,577 even; 590 prime digit sums; 267 absolute digit-sum changes of 6; 34 S(n)=11 times final digit.
 Gap breakdown for those 267 cases: 218 gaps of 6, 42 of 12, 3 of 24, 4 of 30.
The carry identity itself is elementary and does not establish a distribution theorem for prime gaps. In particular neither the 267 frequency nor its asymptotic predominance follows from it.

A separate left-to-right digit DP using ordinary n mod 11 (rather than the archived right-to-left alternating-sum recursion) checked 32 lengths 2..33, 96 explicit raw moment identities, 17 parity recurrence instances, and the unfiltered symmetry. All passed. Exact recurrence initial values agree. The symmetry must be stated for D_m(s) BEFORE multiplying by 1_{3∤s}; the notation in prior user-facing text conflated these. At m=3, 10D_3(2)=10D_3(27)=1, but the filtered coefficient at 27 is zero. The odd-length growth rho pertains to the normalized UNWEIGHTED wheel difference, NOT to the log-weighted prime count or the actual primes.

Reran the near-maximal archive: 304,192 reduced rational starts, 12,167,680 orbit steps, matching prior outputs. The modular good-run bound and grid defect inequality are genuine finite diagnostics; the derived bad-position bound 600(L+1) is vacuous for the plotted m=3..6 at L>=1. Reporting many orbit steps does not demonstrate a nontrivial asymptotic threshold.

Rechecked GitHub workflow status: 48585920789, 48579461042, 48579460725, 48570255083, 48564521100, 48544344463 all completed success. These are finite reproducibility checks, not mathematical proof of asymptotic error estimates. Historical failures: incorrect Mobius square-multiple stride (48523733490); too-coarse rational Taylor lower bound (48579297941). Both were corrected. The original coarse Type-II proxy was falsified and superseded; no corrected Type-II estimate has been proved.

## Latest cofactor proof audit

Reconstructed the signed cofactor progression identity J(q)=S_q(raw)-sum_{p<=R,j>=1} log p S_lcm(q,p^j)(weighted). The centered divisor bound and the prime-power tail estimate suffice when alpha+delta<beta-gamma. The formula for J0(q) in COFACTOR_MOBIUS_TRANSFER.md follows by splitting the geometric sums at v_p(q). In the Mobius sum, squarefree q=11k contributes [T0-T1(M_R+log 11)] A(D/11)-T1 B(D/11). The restricted Dirichlet series has derivative 33/8 at s=1, so B tends to -33/8 and the predicted main term is +W. No fatal algebraic error located in these steps. Corrected the typographical c<n/p to c=n/p in 5ee731701628bf6e41f27e4089a57524cad9c9ef. The proof still depends on the earlier centered divisor lemma and classical analytic estimates; no external formal verification.

A distinct local enumeration by products c*p (not the archived largest-prime-factor sieve) at X=10^5, R=1001, D=64 independently recovered exactly 65,948 composites with zero truncated Mobius weight; prime weights unchanged. The log-weighted sums are floating point. The prior 11,109,992 factor identities are checks of numerical logarithms, not exact real-number identity certification.

### Quantified finite/asymptotic mismatch

In the declared safe example alpha=.50005, delta=.0001, r=.5002, the sufficient inequality (10X)^alpha X^delta<=X^r requires m>=10001 for X=10^m. The earlier large-factor example alpha=.5001 requires m>=5001 to put R below X^.5002. For delta=.0001, D=floor(10^(m delta)) is 1 at all tested m=3..6; D>=11 only for m>=10414. Diagnostic D=11,32,64 is deliberately outside that scaling. These tests check algebra and actual finite data but cannot establish the asymptotic error of the filtered theorem. The filtered model may even fit the primes worse at finite scales (m=5,D=64 max normalized error .152601145 versus actual prime error .089503661 in earlier logs).

Likewise the narrow-arc residual proof used R=X^beta/(log X)^6; for m=3..6 this R is .0030967,.0038333,.0069891,.0162794, respectively, all below 1. The continuous shell experiments deliberately used other cutoffs. The analytic shell bound may be valid, but the experiment does not test its nonempty asymptotic regime.

### Absolute-size obstruction for the filtered remainder

The unshifted conjecture is equivalent to signed cancellation in the remaining composite-only sum, not its absolute smallness. For any fixed admissible positive delta, take d prime with D<d<=2D and p prime with dp in I. For sufficiently large X, both primes exceed 5, p>R since alpha+delta<1, and the representation is unique. The truncated Mobius weight m_D(d)=1. Also log p/log(dp) is bounded below by a positive constant. By the ordinary PNT there are >>D/log X choices of d, and uniformly >>X/(D log X) choices of p for each such d (fixed leading-digit interval). Thus the absolute sum of the remaining composite terms is at least
  >> X/(log X)^2,
which exceeds X^beta/log X by a factor tending to infinity. This is not a counterexample to signed cancellation. It proves that removing short cofactors alone does not make the residue negligible. The previous presentation overemphasized the number of excluded terms and understated the remaining signed-correlation requirement.

## Dependency and priority audit

Uniform digital bound + L1 certificate + rational sampling -> centered divisor estimate -> power-free, valuation, logarithmic factor and cofactor transfer statements. These are related consequences of shared input, not independent confirmations of the prime conjecture. Additive/multiplicative shift averages are separate; sparse countermodels show why they do not prove the identity shift. The multiplicative character theorem is not used to close the cofactor remainder. Ordinary moments and prime-valued digit-sum profiles describe modular control sets, not the actual-prime secondary profile. The 94% finite closure ratio for eight-digit prime-valued digit sums is descriptive, not a causal or universal fraction.

Rechecked primary literature: Drmota–Stoll, Newman's phenomenon, published 2008 (author PDF pp. 9,11, Lemmas 5.1,5.3) explicitly has the cotangent eigenvalue and maximizing indices. Maynard (2019), Lemmas 10.5–10.7, includes the digital/rational large sieve and three-factor hybrid method. Mauduit–Moreira (2015) treats the binary power-free Newman phenomenon. Gorodetsky (2026), A Kubilius model for sieve-theoretic sequences, addresses total variation for sieve sequences. These methods are not novel here. Exact specialized secondary statements require a full theorem-level prior-art comparison; the complete Gorodetsky article was not accessible in this audit. No priority claim.

Research process correction: stop accumulating derivative statements or interpreting successful CI as progress on the unproved prime remainder. Preserve the valid wheel and conditional/averaged results and label them by their exact target. Prioritize falsifiable estimates of the original signed composite remainder or centered Type II sum, comparing against known digital prime-sum bounds. No consolidated new preprint before complete dependency audit, literature comparison and clear statement of the open central problem.
