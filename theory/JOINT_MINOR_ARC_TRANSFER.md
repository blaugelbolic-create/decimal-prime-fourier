# Joint minor-arc transfer: rational shells and far wings (2026-12-10)

Status: new analytic deductions from the archived digital Fourier bounds and classical prime exponential-sum estimates; no RH/GRH. The original signed prime asymptotic is NOT established. Widths of arcs are essential. This note preserves, rather than replaces, the earlier divisor, multiscale, and near-maximal results.

## 1. Definitions and audited inputs

Let X=10^m, I=[aX,(a+1)X), 1<=a<=9, w(n)=(-1)^(s_10(n)+1), e(t)=exp(2 pi i t), L=log X. Set

 F(alpha)=sum_{n in I} w(n)e(n alpha)/log n,
 G(alpha)=sum_n Lambda(n) psi(n/X)e(n alpha),

where psi is real, fixed, smooth and compactly supported in [1/2,11], equal to one on [1,10]. Then integral F conjugate(G) equals the actual signed prime count plus O(sqrt X log X), negligible at scale X^beta/L. Set lambda=cot(pi/22), beta=log10(lambda), gamma=log10(2.198), sigma=beta-gamma-1/2, eta=2sigma. Prior inputs: H_j<=C lambda^j and integral H_j<=C 10^(gamma*j), where H_j is the modulus of the j-digit parity polynomial. See research/DIVISOR_TRANSFER.md, research/fourier_l1_certificate.py and theory/NEAR_MAXIMAL_ARITHMETIC_CLASSIFICATION.md. Exact rational comparison in theory/verify_exponent.py can be strengthened to sigma>27/100000=.00027 (see new verifier). No independence of F and G is assumed.

For dyadic denominator shell D<=q<2D, sum over all reduced r/q on the circle, each once. They are 1/(4D^2)-separated. Uniformly under a common shift t, the previous L1 shell estimate gives

 sum |F(r/q+t)| << (1/L) { X^beta D^(1-eta) for D<=sqrt X; D^2 X^gamma for D>=sqrt X }.

This follows from the Fejer reproducing kernel and digit prefix decomposition; not from prime information. The same kernel applied to |P|^2, a trigonometric polynomial of degree at most the frequency span of P, gives the standard L2 large sieve for all such shifted rational points: sum |P|^2 << (N+D^2) integral |P|^2 for degree/span N. Since integral |F|^2 << X/L^2 and integral |G|^2 << X L (Chebyshev suffices), Cauchy-Schwarz proves

 sum |F(r/q+t) G(r/q+t)| << (X+D^2) X/sqrt(L).                 (1)

This holds for every real t, irrespective of how large either Fourier value is.

## 2. Unconditional narrow-arc extension to exponent beta

Fix A,B>0, U=L^B, and choose Q0=exp(kappa sqrt(L)) with fixed sufficiently small kappa>0. Define R=X^beta/L^(A+B+1). For Q0<q<=R take circular arcs |alpha-r/q|<=2U/(qX). Then

 integral over their union |F G| <<_{A,B,kappa,psi} X^beta/L^A.  (2)

Proof: bound the union by the sum of integrals, so overlapping arcs cause no problem. For D<=sqrt X, |t|<=2U/(DX) gives X|t|=o(1). Classical Vinogradov-Vaughan at the exact rational, followed by smooth partial summation, gives |G(r/q+t)| << V(D)L^4 where V(D)=X/sqrt(D)+X^(4/5)+sqrt(X D). Thus that shell costs at most

 X^beta/L * O(U L^4 D^(-eta)(D^(-1/2)+X^(-1/5)+sqrt(D/X))).

For D>=Q0 this is smaller than every prescribed logarithmic multiple of X^beta/L, even summed over O(L) shells. For D>=sqrt X use (1) and the width O(U/(DX)); each shell costs O(U D/sqrt L). Their geometric sum is O(U R/sqrt L)=O(X^beta/L^(A+3/2)). Constants absorb a shell crossing sqrt X. This proves (2). In particular all these narrow arcs are controlled without GRH, including denominators larger than X^(2/3). The width is proportional to 1/q; this is NOT the earlier fixed-width GRH statement for q<=X^(1/3).

A useful stronger width statement for Q0<=D<=sqrt X: the full shell with half-width h1=D^(eta/2)/(D V(D)) costs O(X^beta D^(-eta/2) L^3), hence all such shells have arbitrarily large logarithmic saving. Here X h1<=D^(-1/2+eta/2)=o(1). For any D<=X the L2 bound (1) permits the half-width h2=X^(beta-1)/((X+D^2)L^(A+2)); all such shells together cost O(X^beta/L^(A+3/2)). Both are absolute bounds. For q<=R the total measure of the narrow arcs in (2) is O(U R/X)=o(1); this is a genuine but restricted region, not almost all of the circle.

## 3. New three-block hybrid integral bound

For D,B0>=1 and D^2 B0<=X, put h=B0/X. Then

 sum_{D<=q<2D} sum_{(r,q)=1} integral_{-h}^h |F(r/q+t)| dt
 << X^(beta-1)/L * D^(1-eta) B0^(1+gamma-beta).                (3)

Proof: the Fejer reproducing kernel bound also gives a local supremum estimate: for a trigonometric polynomial P of degree <=N and hN<=1, sum sup_{|t|<=h}|P(r/q+t)| << (N+D^2) integral |P|. Indeed moving the argument by <=1/N changes the decaying kernel envelope N/(1+N^2||u||^2) by at most a constant factor. Apply this to digit polynomials, whose modulus is H_j.

By partial summation and decimal prefix decomposition, |F(alpha)| <= C/L sum_{j=0}^m H_j(alpha). Fix j, Y=10^j. If Y>=D^2 choose k=floor(log10 D^2), ell=floor(log10(max(1,hY))). Then k+ell<=j since D^2 h<=1. Split H_j into the first k factors, a middle block of j-k-ell factors, and the final ell factors. The rational local supremum sum of the first factor is O(D^(2+2gamma)) by the preceding estimate and its L1 bound, because h10^k<=1. The middle block is at most C lambda^(j-k-ell), uniformly in its phase. On any interval of width 2h, the last block H_ell(10^(j-ell) alpha) integrates to O(h 10^(gamma ell)): if ell=0 it is constant, otherwise its argument ranges over a bounded number of full periods plus a remainder and the L1 bound applies. Multiplying gives

 O(h D^(1-eta) Y^beta max(1,hY)^(gamma-beta)).

If Y<D^2, the unsplit local supremum sum is O(D^2 Y^gamma), giving O(h D^2 Y^gamma). Sum the geometric scales in the two regimes Y>=D^2 with hY>=1 or hY<1. They are bounded by O(h D^(1-eta) X^beta B0^(gamma-beta)). The shorter regime Y<D^2 contributes O(h D^(2+2gamma)), no larger since X>=D^2 B0. Divide by L to obtain (3). All arguments work at real frequencies and for the log-weighted F. This is the continuous signed-parity specialization of the general hybrid splitting technique in Maynard (2019), Lemmas 10.5-10.6; that general technique is not claimed new.

## 4. Far-wing control using the small positive exponent reserve

Let r/q be reduced, alpha=r/q+t, and H=q(1+X|t|). For H<=C X^(2/5), the classical prime bound implies

 |G(alpha)| <<_psi X H^(-1/2) L^4.                            (4)

Here is a derivation avoiding an unverified transference formula. If |t|<=1/X, use the rational q and partial summation (cost <=2), with H comparable to q. Otherwise H>2q. Use Dirichlet with Q'=floor(4X/H), giving a reduced a'/q' with q'<=Q' and |alpha-a'/q'|<=1/(q'Q'). This rational cannot equal r/q because |t|>H/(2qX)>1/(qQ') for large X. The nonzero determinant then gives 1<=q q' |t|+q/Q' <=q'H/X+o(1), so q' is between X/(2H) and 4X/H. Apply classical Vaughan at a'/q' (its error <=1/q'^2), followed by smooth partial summation. The three terms are O(sqrt(XH)+X^(4/5)+X/sqrt H), dominated by X/sqrt H in the specified range. Circular distance is handled by choosing integer translates of fractions. This proves (4).

For dyadic D,B0 with B0>=1, consider the two-sided annuli D<=q<2D and B0/(2X)<=|t|<=B0/X. If D B0<=X^(2/5), then H is comparable to D B0 and satisfies the previous hypotheses. By (3)-(4), their absolute joint contribution is

 << X^beta L^3 D^(1/2-eta) B0^(-sigma).                       (5)

The exponent sigma>0 is crucial. In particular whenever D<=B0^(1/2000), B0>=exp(kappa' sqrt L), and D B0<=X^(2/5), (5) saves exp(-c sqrt L) relative to X^beta, even after summing O(L^2) dyadic pairs: D^(1/2-eta) B0^(-sigma)<=B0^(-.00002) using sigma>.00027.

Consequently, using the earlier fixed/subexponential major arcs with common radius U0/X and denominators q<=U0, U0=exp(kappa sqrt L), the additional outer wings U0/X<|alpha-r/q|<=c X^(-3/5)/q for all q<=exp(kappa sqrt L/4000) are negligible to every logarithmic order (choose c small to fit dyadic endpoints). This extends control to much wider arcs around all fixed and polylogarithmic denominators. It also covers some growing power-sized denominators if the offset is sufficiently large relative to q. For decimal parity it does not cover all q,B0: at D=B0=X^(1/5) the factor in (5) has a positive power, not a saving. This is a genuine limitation of the estimate, not evidence against the prime conjecture.

## 5. Precisely stated residual for the actual prime asymptotic

Take the previous major-arc union M from the unconditional evaluation, Q0=U0=exp(kappa sqrt L), half-width U0/X (kappa sufficiently small). Its integral equals W11=(33/8) sum_{n in I,(n,330)=1} w(n)/log n up to arbitrary logarithmic saving by the prior major-arc theorem. In this note take A=3,B=2 in section 2, i.e. R=X^beta/L^6 and U=L^2. Dirichlet with Q=floor(X/U) produces some reduced q<=Q, with error <=2U/(qX). Outside M and the narrow arcs in (2), every approximant satisfying this last bound and q<=Q must have q>R. Additionally remove all the far-wing annuli from section 4.

Remove also:
* the low-prime-spectrum set |G|<=X^.5002, whose absolute integral is O(X^(gamma+.5002)/L)=o(X^beta/L) by the earlier L1 certificate;
* the set |F|<=X^(beta-1)|G|/L^4, whose absolute integral is O(X^beta/L^3) by Parseval;
* the entire near-maximal band V from NEAR_MAXIMAL_ARITHMETIC_CLASSIFICATION.md, outside M, with threshold |F|>=X^beta exp(-epsilon sqrt(m)/log(m+2))/L.

Thus the original actual-prime statement is equivalent to showing a signed o(X^beta/L) integral on the residual set after these removals. All removed sets outside M have absolutely negligible joint integral. In particular on the residual one must have simultaneously a large denominator for the specified high-accuracy Dirichlet approximation, |G|>X^.5002, and X^(beta-1)|G|/L^4<|F|<the near-maximal threshold. Parseval bounds its measure by O(X^(-.0004)L); the F L1 bound plus the ratio condition improves this to O(X^(gamma-beta+.4998)L^3). Small measure alone DOES NOT bound the residual signed or absolute integral sufficiently. The full prime transfer remains open. This reduction neither assumes a random model nor substitutes an unproved bound for the desired theorem.

## 6. Audit and literature

The kernel for finite continuous narrow-arc energies is K_D(d)=sum_{D<=q<2D,q<=R} 2h_q sinc(2h_q d)c_q(d), h_q=U/(qX), with exact integer Ramanujan sums. For the cross-polynomial F conjugate(G), or |F|^2 and |G|^2, summing its Fourier coefficients against K_D computes the corresponding continuous shell integral. Finite tests require 2UR<X for disjointness. Use FFT convolution for coefficients and floating trig for the kernel; compare full integral with direct counts, independent Gauss-Legendre quadrature on small arcs, and energy positivity/Cauchy-Schwarz. This is a diagnostic, not numerical certification of asymptotic constants.

Classical tools: Vaughan, The Hardy-Littlewood Method (2nd ed.), Thm 3.1; Montgomery-Vaughan additive large sieve; Maynard, Primes with restricted digits (Invent. Math. 2019), Lemmas 10.5-10.7, https://doi.org/10.1007/s00222-019-00865-6. See PRIORITY_AUDIT_2026_12_10.md for the explicit prior-art boundary. No novelty claim for the general L2 sieve, three-block splitting, or transference. The specific new joint bounds and decimal exponent ranges require further independent review.
