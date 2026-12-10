# Valuation transfer verification and related work (2026-12-10)

Proof: VALUATION_PATTERN_TRANSFER.md, commit 1ac9933476b5b5e1e70ca5952da516fe467079cf.
Verifier: research/valuation_transfer.py, corrected commit daa26b514ce6f8bb787dc7ea06cee10e3735c42d.
First run 48579297941 failed at the final exponent check: the lower Taylor bound 1-x^2/2 on cosine was too coarse to certify cot(pi/22)>6.95515. The corrected alternating Taylor lower bound 1-x^2/2+x^4/24-x^6/720 proves it. This is a certificate correction, not a change to the analytic argument. Exact safe exponent a=317/100, r=2501/5000, t=1577/5000, rt-(1-.8423)=1577/25000000>0, at=499909/500000<1; also beta-gamma>r.

Corrected workflow https://github.com/blaugelbolic-create/decimal-prime-fourier/actions/runs/48579461042 : all four jobs passed. The existing Fourier regression run 48579460725 also passed.

| m | Omega/prime checks | direct divisors | exact inversions | valuation checks | rational model comparisons |
|---|---:|---:|---:|---:|---:|
|3|9998|1577|2057|20304|36|
|4|99998|2181|7730|4608|36|
|5|999998|2704|25900|4608|0|
|6|9999998|3944|81381|4608|0|

144 combinations of m, leading digit a=1..9, and y=11,23,47,97. Maximum signed l1 error divided by X^beta, across all nine blocks for each m and y:

|m|y=11|23|47|97|
|---|---:|---:|---:|---:|
|3|.0424894706|.1171661222|.1789006281|.2619120361|
|4|.0163393924|.0761844545|.1334006103|.1948581497|
|5|.0056727112|.03590706696|.07166039078|.12499817798|
|6|.00172033289|.01889686439|.03971510367|.07387137665|

The model and inversion comparison uses rational arithmetic at m=3,4, floating arithmetic at m=5,6. All digit, valuation, divisor and inversion checks use exact integers. The finite errors are not an asymptotic proof, and increasing y at fixed m increases the tested total-variation error.

For m=6, the maximum absolute log-weighted normalized rough-model error for y=11,23,47,97 is respectively .00082486295,.01356463533,.01464961221,.02390894314. The maximum absolute actual-prime error relative to W11 remains .04644249923 independent of y. Max prime-minus-normalized-rough errors respectively .04683048207,.05948454875,.04629541630,.04157984313; these maxima need not occur at the same leading block. No monotonic convergence in y to primes is asserted. The data are a diagnostic of the remaining rough-composite correlation, not evidence that the full prime transfer follows.

## Close prior art
O. Gorodetsky, A Kubilius model for sieve-theoretic sequences, Analysis Mathematica 52 (2026), 999–1022, DOI 10.1007/s10476-026-00178-w, published 14 August 2026, https://link.springer.com/article/10.1007/s10476-026-00178-w . The published abstract explicitly establishes total variation estimates in a Kubilius model for sequences with positive level of distribution. This is directly relevant prior art, not just a generic sieve reference. The classical geometric model and total-variation approach cannot be claimed new. Our comparison measure has signed total mass zero, a distinguished signed 11-factor, and a secondary scale X^beta rather than the ordinary counting scale X. A full theorem-level comparison with Gorodetsky's paper is still required: only the abstract, bibliographic record and references were inspected in this turn. Likewise G. Tenenbaum, Crible d'Eratosthene et modele de Kubilius (1999), is classical antecedent for large smooth-part tail bounds. Fouvry-Mauduit's digit-sum sieves (Acta Arith. 77, 1996) and Mauduit-Moreira's nonlinear Moser-Newman theorem (BSMF 143, 2015) are relevant. No priority claim or external proof review.

## Remaining proof task
The transfer holds for every bounded function of valuations up to y in the specified logarithmic range, so no additional selection within this information class can separate actual primes from the rough composites with the same zero vector. This is a statement about the observable class, not an impossibility theorem for all sieve methods. A prime-specific Type II bound or cancellation of the remaining signed rough composite contribution is still necessary. The previous multiplicative character estimate by itself only controls averages and is not used as a pointwise estimate.
