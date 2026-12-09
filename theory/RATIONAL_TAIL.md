# Absolute tails of the rational PNT model and conditional enlarged arcs

This extends research/DIVISOR_TRANSFER.md; no bound for the full prime minor arcs is claimed. All definitions are those of v0.2, with smooth compactly supported psi equal to one on I/X. Write V(t)=sum_n psi(n/X)e(nt), G(t)=sum_n Lambda(n)psi(n/X)e(nt).

## Exact positivity of the exponent

The previous integer certificate encloses pi below p=3.1415926545. With x=p/22, a rational lower bound on lambda=cot(pi/22) is L=(1-x^2/2)/(x-x^3/6+x^5/120)>0. Taylor bounds for sine and cosine and monotonicity on [0,x] justify it. The exact integer comparison (L/(2198/1000))^5000>10^2501 proves beta-gamma>0.5002, not merely a floating-point estimate. See verify_exponent.py.

## Unconditional absolute tails of the ordinary arithmetic model

The rational-shell lemma holds uniformly for the shifted points r/q+t (the separation and the proof by prefix factorization are unchanged). Smoothness gives integral |V(t)| dt=O_psi(1). Since 1/phi(q) <= O(log(2q)/q), for every fixed A there is B such that L0=(log X)^B and R<=X^0.5002 imply

 sum_{L0<=q<=R} |mu(q)|/phi(q) sum_{r mod q, (r,q)=1} integral_0^1 |F(r/q+t) V(t)| dt
 = O_A,psi(X^beta/log^A X).

Indeed apply the shifted rational-shell lemma at each t, sum the dyadic shells, then integrate against |V|. The ranges D<=sqrt X and D>sqrt X give respectively a factor L0^(-eta) times logarithmic factors and O(X^(0.5002+gamma-beta)) times logarithmic factors. This estimate is absolute, holds even when translated kernels overlap, and does not rely on cancellation between rational modes. It removes the ordinary PNT-model contribution of larger denominators; it does not bound G there unless its approximation error is also controlled.

## Conditional result for actual prime Fourier arcs

Assume GRH for all Dirichlet L-functions. Set Q=floor(X^(1/3)), U=(log X)^2, and take disjoint arcs |t|<=U/X about all reduced fractions r/q with q<=Q. The arcs are disjoint for all sufficiently large X since 2UQ^2<X.

By GRH and the explicit formula for Dirichlet characters, the unsmoothed progression-character errors are O(sqrt X log^2(qX)) uniformly for summation endpoints in the fixed X-range. Expand the additive character on the units modulo q using Gauss sums; Parseval over the characters and Cauchy-Schwarz bound the sum of absolute expansion coefficients by sqrt(phi(q))<=sqrt(q). Prime powers with prime dividing q contribute O(log q log X), which is absorbed. Smooth partial summation therefore yields

 G(r/q+t) = mu(q)/phi(q) V(t) + O_psi(sqrt(q X) log^2(qX)(1+X|t|)).

The same estimate follows for the discrete V by replacing the continuous main integral by its Riemann sum, at additional O(1+X|t|), absorbed in the error. This uses GRH, unlike the earlier subexponential-denominator major-arc theorem.

For a dyadic shell D<=Q, the integrated approximation error in absolute value is, by the shifted shell bound,

 O_psi( X^(beta-1/2) log X U^2 D^(3/2-eta)).

Sum the shells up to Q=X^(1/3). The error is O_psi(X^(beta-eta/3) log X U^2), smaller than X^beta/log^A X for every fixed A. This saves a power at the endpoint rather than requiring Q=X^(1/3-delta). The exact positivity of eta is important.

The ordinary main terms with q>=L0 are negligible in absolute value by the first result. For q<L0, extend the t-integrals to the whole circle: V decays like X(1+X||t||)^(-N) for all fixed N, so the extension error, bounded with the uniform sup bound on F, is O_A(X^beta/log^A X) by choosing N sufficiently large. Orthogonality then yields the ordinary Ramanujan model, which reduces to the 330-wheel by the earlier rational gap.

Thus, conditional on GRH, the signed major-arc integral over all q<=X^(1/3), with common half-width (log X)^2/X, equals the same wheel term W_11(X) + O_A,psi(X^beta/log^A X).

The complement remains open even on GRH. This argument does not assert that GRH is sufficient for the full prime asymptotic. The improvement is a larger controlled region and an unconditional bound for ordinary rational-model tails. The classical prime estimate is not asserted unconditionally in the power-sized denominator range.

## Dependencies and review status

Depends on the earlier digital uniform bound, rational spectral gap and integer-assisted L1 certificate. Uses the classical GRH explicit-formula prime number theorem in characters and elementary Gauss-sum Parseval. The new deductions need independent review; priority not established. No numerical experiment can prove the conditional GRH assumption or the remaining complement estimate.
