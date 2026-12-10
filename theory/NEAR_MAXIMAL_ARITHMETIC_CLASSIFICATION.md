# Near-maximal digital Fourier values: orbit stability and joint prime-arc control

Status: elementary analytic derivation plus independent local tests (not interval arithmetic for trig). The full prime asymptotic remains open. This note classifies all frequencies in a specified near-maximal band, not all power-sized large values. No priority claim.

Write X=10^m, e(t)=exp(2 pi i t), P(z)=sum_{d=0}^9 (-1)^d z^d, H_j(alpha)=prod_{i<j}|P(e(10^i alpha))|, lambda=cot(pi/22), beta=log_10(lambda). Let d_i=|{10^i alpha}-1/2|, d*=1/22. Set f(d)=|sin(10 pi d)|/sin(pi d), with f(0)=10. Then H_j=prod f(d_i). Always 10d_i+d_(i+1)>=1/2 (equality if d_i<=1/20).

## 1. A calibrated inequality with a quantitative defect

On [0,1/10), g(d)=log f(d) is strictly concave, with g''<=-9 pi^2 by the sine product formula f(d)=2^9 prod_{k=1}^9 sin(pi(d+k/10)). Since g'(0)=0, put v=-g'(d*)/11>0; v<2 follows from pi cot(pi/22)<22 and cot(5pi/11)>0. Also g(d*)=log lambda. Taylor's inequality yields
 Delta_i := log lambda+v(d_(i+1)-d_i)-log f(d_i)
 >= (9 pi^2/2)(d_i-d*)^2+v(10d_i+d_(i+1)-1/2)
for d_i<1/10. At zeros take Delta_i=infinity. For d_i>=1/10, log f(d_i)<=-log sin(pi d_i). The convex function -log sin(pi d)+2d has maximum on [1/10,1/2] at an endpoint, less than max(log(10/3)+.2,1) < log 6-1/600 < log lambda-1/600. Hence Delta_i>=1/600 there. In particular Delta_i>=0 everywhere, and Delta_i>=1/600 whenever |d_i-d*|>1/150, using 9 pi^2/(2*150^2)>1/600.

Telescoping proves H_j<=exp(v/2)lambda^j, and if H_j>=lambda^j exp(-L) then the number of bad positions is <=600(L+1). This is an independent elementary proof of a uniform bound with a constant (not the sharp finite-m prefactor).

A good position is within 1/150 of either 5/11 or 6/11, so its first decimal digit is 4 or 5. Two consecutive good positions must alternate between these two neighborhoods: the distance between their centers is 1/11 and 11/150<1/11. Within a consecutive good run the signed displacement from the appropriate orbit center is multiplied by 10 exactly (using local representatives on the circle).

## 2. Counting all high frequencies, also for the weighted prime integrand

Let I=[aX,(a+1)X), 1<=a<=9, w(n)=(-1)^(s_10(n)+1), F(alpha)=sum_{n in I} w(n)e(n alpha)/log n. Define V_L={alpha: |F(alpha)|>=X^beta exp(-L)/log X}, L>=0.

Any initial interval inside I decomposes into at most nine aligned suffix blocks of length 10^j for each j<=m. Its raw Fourier sum is bounded by 9 sum_{j=0}^m H_j(alpha); partial summation shows |F|<=C/log X sum H_j. The uniform bound and the geometric sum show that j<m-C'(L+log(m+2)+1) contribute less than half the threshold, with a large fixed C'. Thus every alpha in V_L has some j>=m-O(L+log(m+2)) with H_j>=lambda^j exp(-L-O(log(m+2))). Its first j digit positions have O(L+log(m+2)) bad positions. Treat the remaining m-j positions as bad too.

For each choice of b bad positions among m, allow 10 choices per bad digit and 2 choices per new run of good digits; the good digits alternate. Hence V_L is contained in at most M=exp(C (L+log(m+2)) log(m+2)) decimal cylinders of length 1/X (for large m and L=o(m)). In particular |V_L|<=M/X. This covers the actual weighted F and all real frequencies, not just a grid. Ambiguous terminating decimals may be assigned the expansion with trailing zeros; endpoints of the cylinder cover have measure zero.

## 3. Arithmetic classification of all low-denominator approximants in this band

Take U=exp(kappa sqrt(m)), Q=floor(X/U), and L=epsilon sqrt(m)/log(m+2), with small positive absolute kappa,epsilon as specified below. For any alpha in V_L, Dirichlet provides a reduced r/q with q<=Q and circular error <=2U/(qX), also <=1/q^2 by using the exact 1/(qQ) inequality. Suppose q<=U.

For the first m-O(log U) iterates, the distance between 10^i alpha and 10^i r/q is <=1/125-1/150. Intersect these positions with the good positions of section 2. There remains a consecutive good run of length >>m/(L+log m+1), since there are only O(L+log m) bad positions and the discarded tail is O(sqrt(m)). For the rational orbit this run is within radius 1/125 of the same centers. Consecutive centers alternate, and errors multiply by ten since 11/125<1/11. At the start of the run the error is <=(1/125)10^(-(run length-1)). This is <1/(11q) for large m: the run length is of order at least sqrt(m) log m, whereas log q<=kappa sqrt(m). A nonzero rational distance to 5/11 or 6/11 is >=1/(11q). Hence the rational iterate is exactly 5/11 or 6/11. Reduction of its denominator gives q=11*2^u*5^v, u,v>=0. This class includes nonsquarefree growing moduli, not only the fixed four squarefree cases.

## 4. All high Fourier values off four major-arc denominator families are negligible

Let G(alpha)=sum Lambda(n) psi(n/X)e(n alpha) with fixed smooth compactly supported psi in a fixed positive multiple range, equal to one on I/X. Define M_* as the union of arcs of circular radius 2U/X about reduced r/q for q in {11,22,55,110}. There exist sufficiently small fixed kappa,epsilon,c>0 for which
 integral_(V_L outside M_*) |F(alpha) G(alpha)| d alpha
 << X^beta/log X * exp(-c sqrt(m)).

Proof: For any Dirichlet approximant q>U, q<=X/U, the standard Vinogradov-Vaughan bound gives |G|<< (X/sqrt U+X^(4/5)) log^4 X, by smooth partial summation with alpha unchanged. The support measure from section 2 and |F|<<X^beta/log X give the asserted bound on this class when C epsilon<kappa/4, after absorbing exp(O(log^2 m)). No need to count all rational approximants individually.

For q<=U, section 3 shows q=11*2^u*5^v. Outside M_* it must be nonsquarefree. All primitive real character conductors dividing such moduli divide 440, so their potential exceptional zeros belong to a fixed finite set and are bounded away from 1. The classical uniform prime number theorem in arithmetic progressions with the exceptional term removed for this family yields a per-residue error O(X exp(-c0 sqrt(m))) for q<=U if kappa is sufficiently small. Summing over residues and applying partial summation for the phase shift costs at most O(q(1+X|alpha-r/q|))=O(U). The ordinary additive main coefficient mu(q)/phi(q) vanishes. Contributions of nonunit prime powers are negligible. Thus |G|<<X exp(-c1 sqrt(m)), with c1>0, by choosing kappa small enough. Combine with the same support count and choose C epsilon<min(kappa/4,c1/2). This proves the claimed absolute integral bound. It controls ALL frequencies above the stated stretched-exponential relative threshold outside the four named arc families, including irrational frequencies. It does NOT prove that the total contribution on M_* equals the wheel merely by restricting to V_L. Nor does it control the complement of V_L; in particular a fixed positive power loss in the digital factor is a much lower threshold. The prior major-arc evaluations and rational-shell/Type-I results are separate.

## 5. Adversarial boundary: the denominator classification cannot be extended to every fixed power threshold

For even p>=2, let alpha_p=5/11+1/(10^p-1). This is periodic under multiplication by ten, with reduced denominator coprime to ten and not equal to 11 (alpha_p is strictly between 5/11 and 6/11). For i<p-1 its orbit differs from the optimal alternating orbit by 10^i/(10^p-1)<=.010102, so d_i stays in a compact subinterval of (0,.1). The total displacement is bounded independently of p, and g is Lipschitz there. At i=p-1 the distance is in a compact interval near .14545, away from zeros of f, so this last logarithmic loss is bounded as well. Hence H_p(alpha_p)>=lambda^p exp(-C0) for a fixed C0, and H_(kp)(alpha_p)>=lambda^(kp) exp(-C0*k). For any fixed delta>0 choose even p large enough: this non-11-core rational has H_m>=X^(beta-delta) for all m divisible by p. Thus the near-maximal classification is not a classification of all fixed-power high frequencies. Its proof cannot be extrapolated to that regime.

## 6. Literature and reproducibility

Fan, Schmeling, Shen, L-infinity-estimation of generalized Thue-Morse trigonometric polynomials and ergodic maximization (2021), https://doi.org/10.3934/dcds.2020363, supplies general extremal-spectrum methods. Maynard, Primes with restricted digits (2019), https://doi.org/10.1007/s00222-019-00865-6, combines digital large-value conditions and Diophantine prime estimates. Mauduit-Rivat (2010), https://doi.org/10.4007/annals.2010.171.1591, is about equidistribution, not this signed secondary main term. Standard prime exponential sum bound: https://encyclopediaofmath.org/wiki/Vaughan_identity ; uniform PNT with exceptional term: https://doi.org/10.1112/tlm3.12030 . The explicit defect, band classification and arithmetic exclusion above are deductions for this specific product; priority has not been established.

Local audit: 1,000,001 pointwise grid evaluations (minimum defect 5.37e-11, minimum bad-point defect .01101068); 304,192 reduced rational frequencies with q<=1000, 40 steps each =12,167,680 steps; exact modular tests of good-run denominator obstruction (longest run for core!=11 was 2); complete FFT-frequency grid product tests for m=3,4,5,6. Counts for threshold L=1 were 12,20,44,84; L=2: 32,88,234,536; L=4: 74,366,1454,5178. Trig uses floating point, rational orbits exact. None of these tests is a proof of the analytic inequalities. For p=2,4,8,16,32,64,128 the periodic-defect exponents were .62874160,.73392063,.78810552,.81520609,.82875638,.83553153,.83891910. This note has not been independently peer reviewed.