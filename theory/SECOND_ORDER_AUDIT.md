# Second-order audit of the actual prime reduction (2026-12-10)

Status: deductions using the earlier uniform digital, rational gap and L1 bounds. The prime asymptotic remains open. This note strengthens the sufficient reduction in MULTISCALE_PRIME_REDUCTION.md; it also gives a new obstruction to any uniform Fourier-supremum approach, not to the matrix criterion. No claim of independent peer review or priority.

Notation as in that note: X=10^m, beta=log10(lambda), lambda=cot(pi/22), gamma=log10(2.198), eta=2beta-2gamma-1>0, I=[aX,(a+1)X), and E=(w*1_units-v0)*log X/log n with the two-sided proxy T=10^h, Y=X/T, Z=X/T^2, L=11T, h proportional to sqrt(log X) with small constant. Here w(n)=(-1)^(s(n)+1).

## 1. Extend the global centered Type I lemma

For each fixed positive integer K and A>0 the centered Type I conclusion in MULTISCALE_PRIME_REDUCTION.md holds for all R<=X^.5002, not just X^.34:

 sum_{d<=R,(d,10)=1} tau_K(d) max_{J subset I,b mod d} |sum_{n in J,n=b mod d} E(n)| <<_{K,A} X^beta/log^A X.

Details of the extension: the previous common interval envelope for the raw digital sign, with the restricted final digit polynomial P_A, satisfies the rational-shell bounds of DIVISOR_TRANSFER.md also beyond sqrt X: S(D)<<X^beta D^(-eta) for D<=sqrt X, and S(D)<<D X^gamma for D>=sqrt X. These follow from the same Fejer reproducing-kernel proof and prefix decomposition; for the latter, use the whole polynomial for every suffix block and sum its L1 norm geometrically. The single modified last digit costs a constant; the other factors and their L1 estimates are unchanged, since integration under multiplication by 10 preserves Haar measure. Partial summation costs a constant for log X/log n. For q<=polylog X the nonexceptional gap and for q=1,11 the centering are exactly as in the earlier proof. The weighted harmonic divisor sum costs tau_K(q) log^O_K X /q. On large shells bound tau_K(q)<<_{K,epsilon}q^epsilon, with epsilon<eta/2 and .5002*(1+epsilon)+gamma<beta (possible by the exact earlier exponent comparison). For the shells above sqrt X the total is O(X^(.5002*(1+epsilon)+gamma) log^O_K X), a power smaller than X^beta. For the periodic proxy the earlier estimate is O(X^(beta-1) R T^(2-beta) L^2 log^O_K X); this is still polynomially small. Thus all errors have arbitrary logarithmic saving. The same holds for a factor log k on the inner variable, by partial summation and increasing A. This proof concerns Type I only; it does not replace the remaining Type II problem.

## 2. Order two suffices, with a much smaller logarithmic requirement

Let z=ceil(sqrt(10X)), mu_z(n)=mu(n) for n<=z, zero otherwise. Write * for Dirichlet convolution, 1 for the constant-one function, delta for its convolution unit and log(n) for natural logarithm. The function delta-mu_z*1 is supported on n>z. Its convolution square is zero on n<=10X. Convolve with Lambda and use 1*Lambda=log:

 Lambda = 2 mu_z*log - mu_z*mu_z*1*log  (n<=10X).

This is classical Heath-Brown of order two, not a new identity. Restrict factors to units modulo 10, since E vanishes on the other products. Split the at most four factors into dyadic boxes. In a nonempty box the product P of lower endpoints is comparable to X (between X/16 and 10X). There are O(log^3 X) boxes, because after choosing all but the last dyadic scale, its exponent has only O(1) choices.

If a lower endpoint exceeds P^(2/3), it cannot belong to a mu_z factor for all sufficiently large X: z=O(X^1/2). The remaining product is O(X^1/3), so this is Type I. Otherwise some subset of the endpoints has product in [P^(1/3), P^(2/3)]: if no individual endpoint does, multiply endpoints below P^(1/3) until first reaching it. The complementary product is in the same interval. Group the factors on each side, splitting their supports into a bounded number of dyadic rectangles if desired. Thus only D,K between constant multiples of X^(1/3) and X^(2/3), DK comparable to X, remain. These rectangles lie within the earlier [X^.33,X^.67] range for large X.

If the groups have r and s factors, r+s<=4, r,s>=1, their coefficients are bounded by tau_r and tau_s times the single log factor (not one log per group). The elementary divisor mean-square estimate sum_{n<=N}tau_r(n)^2<<_r N log^(r^2-1)(2N) follows from tau_r(n)^2<=tau_(r^2)(n). Their L2 norm product is O(sqrt X log^((r^2+s^2)/2) X) <= O(sqrt X log^5 X). Summing at most O(log^3 X) boxes costs at most log^8 X.

Therefore the following OPEN uniform matrix estimate suffices for the actual prime asymptotic:

 || 1_{dk in I} E(dk) ||_{2->2} << X^(beta-1/2)/log^9 X,

on the preceding balanced rectangles. The total weighted Mangoldt residual would be O(X^beta/log X); dividing by log X gives O(X^beta/log^2 X) for the original prime problem. This reduces the previous sufficient logarithmic exponent 40 to 9, with no change in the prime target and no RH/GRH. The exponent 9 is sufficient, not claimed optimal. At fixed small sizes its numerical scale is not a useful test of an unknown implied constant. No numerical experiment verifies this estimate.

## 3. Growing resonant denominators survive the two-sided proxy

For integers max(2,h+1)<=j<=floor(m/2), set alpha_j=5/11+(-1)^j/(11*10^j). Its denominator in lowest terms is 11*10^j (numerator is prime to 2,5 and 11). Multiplication by 10^j sends it to the other member of the maximizing orbit relative to 10^j*(5/11). For 0<=i<j the circular deviation from 10^i*(5/11) is exactly 10^(i-j)/11. Its sum is <1/99. All perturbed distances from 1/2 lie in [2/55,3/55]. On this interval the derivative of g(x)=log(sin(10*pi*x)/sin(pi*x)) has absolute value <60: |cot(10*pi*x)|<=1 and pi*cot(pi*x)<=1/x<=27.5. Hence the product of all complete digit factors from i=1 onward has magnitude at least lambda^(m-1)*exp(-60/99). The restricted last-digit factor P_A(e(alpha))=-e(alpha)(1+e(2alpha))(1+e(6alpha)) has modulus bounded below by a positive constant on this neighborhood (j>=2). The leading digit contributes a phase of modulus one. Thus the raw signed unit-restricted Fourier sum at every alpha_j has magnitude >=c X^beta with c>0 independent of m,j,a.

The proxy is periodic modulo L inside each Y-block, with Fourier coefficients O(Z^(beta-1)). No alpha_j equals a frequency r/L; in fact the distance from each r/L is at least 1/(11*10^j*L). A geometric sum over any interval within a Y-block is O(11*10^j*L). Summing over L frequencies and T leading blocks gives a bound O(T Z^(beta-1) 10^j L^2) = X^(beta-1/2+o(1)) for j<=m/2, uniformly for all interval prefixes. Thus the proxy is negligible compared with X^beta on these frequencies.

On I, log X/log n differs from 1 by O(1/log X), with total variation O(1/log X); the uniform digital prefix bound makes the change in the raw sum O(X^beta/log X), and partial summation gives the same negligible proxy bound. We conclude

 |sum_{n in I} E(n)e(alpha_j n)| >= c' X^beta

uniformly over that entire growing family, for sufficiently large X. In particular ||Fourier(E)||_infty cannot have even an arbitrary fixed logarithmic saving over X^beta. There are floor(m/2)-max(2,h+1)+1 such distinct frequencies. This rules out a proof based solely on a stronger uniform digital supremum after the two-sided centering. It does NOT disprove the multiplicative matrix criterion or the prime asymptotic. These moduli are nonsquarefree, hence the ordinary Ramanujan prime main coefficient mu(q)/phi(q) vanishes. A joint digital/arithmetic estimate is still required. Small Fourier values at fixed tested moduli are not evidence of uniform smallness.

## 4. Literature and scope

Fan, Schmeling and Shen, L-infinity-estimation of generalized Thue-Morse trigonometric polynomials and ergodic maximization (2021), DOI 10.3934/dcds.2020363, gives the general extremal exponent framework. Maynard, Primes with restricted digits (2019), DOI 10.1007/s00222-019-00865-6, is directly relevant for hybrid digital/diophantine estimates; Mauduit-Rivat (2010), DOI 10.4007/annals.2010.171.1591, proves equidistribution but not the signed secondary main term sought here. Shevelev (2008), DOI 10.1155/2008/908045, is a prior Newman/prime connection. The growing-resonance statement and its implication for this specific proxy need a fuller priority audit. No priority claim is made. The complete prime asymptotic and the norm criterion remain unproved.

## 5. The exhibited growing resonances are arithmetically harmless in narrow arcs

This is an unconditional joint bound, not a bound for the entire complement. Let G(alpha)=sum Lambda(n) psi(n/X)e(alpha n), with psi a fixed smooth function supported in a fixed positive multiple range of X. Let F_E(alpha)=sum_{n in I} E(n)e(alpha n). We only need a uniform digital bound on these particular narrow arcs, as follows.

For alpha=alpha_j+t with |t|<=U/X, U=log^B X, j<=m/2, the distance to every r/L remains >=1/(2qL) for sufficiently large X, since qL U=o(X). Thus the same geometric bound as section 3 gives negligible proxy contribution uniformly on these arcs, and |F_E(alpha)|<<X^beta there. The classical Vinogradov-Vaughan estimate at the exact reduced a/q is
 |sum_{n<=x} Lambda(n)e(an/q)| << (x/sqrt q+x^(4/5)+sqrt(xq)) log^4(2x).
It applies uniformly for x comparable to X; partial summation handles the smooth cutoff and e(tn), at cost O(1+U). Since q=11*10^j is between 10T and 11 sqrt X, it follows that |G(alpha_j+t)| << (1+U) X exp(-c sqrt(log X)) log^4 X for some c>0. The number of these arcs is O(log X), with total length O(U log X/X). Integrating the absolute joint product on their union yields
 integral |F_E G| <<_A,B X^beta/log^A X
for every fixed A,B. Dividing by log X gives the corresponding prime-scale estimate. The same applies to conjugate frequencies. Thus the counterexamples to a digital-only uniform bound do not themselves obstruct the joint approach: their rational arithmetic location is enough to neutralize these particular peaks. This does not classify all large digital frequencies or all simultaneous large values. Source for the classical bound: Vaughan, The Hardy-Littlewood Method, 2nd ed., Ch. 3; see also https://jordanbell.info/LaTeX/mathematics/vinogradov-estimate/ .

## 6. Audit trail

First CI run 48523733490: grouping and resonance passed; identity script failed because its Mobius square-multiple slice used step p rather than p*p. The algebraic proof in section 2 is independent of that test. The next revision fixes the slice and reruns the tests. Resonance calculations use exact rational residues and integer DP, but ordinary floating point trigonometry; they are not interval-certified. The analytic lower bound in section 3 is separate.
