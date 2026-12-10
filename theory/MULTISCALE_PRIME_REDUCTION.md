# Corrected prime reduction: two-sided decimal centering

Status: analytical deductions from the prior digital bounds; independent review pending. This supersedes the proposed spectral criterion in BALANCED_PRIME_REDUCTION.md. The original signed prime asymptotic is NOT established. Two genuine obstructions were found in adversarial review, and a corrected sufficient condition is given below.

Notation: X=10^m, I=[aX,(a+1)X), 1<=a<=9, w(n)=(-1)^(s_10(n)+1), beta=log10(cot(pi/22)), gamma=log10(2.198), eta=2beta-2gamma-1>0. Write e(t)=exp(2 pi i t), t(n)=(-1)^s(n), so w=-t. The target is D_P(I)=(33/8) sum_{n in I,(n,330)=1} w(n)/log n + o(X^beta/log X). We use the uniform digital bound, strengthened rational gap and L1 bound from earlier notes, as inputs.

## 1. Falsification of the coarse centered matrix

The old proxy, periodic modulo 110 within aligned decimal blocks J of length Y=X/log^C X up to a constant, is insufficient for arbitrary-coefficient Type II.

First, even the local spatial averaging leaves a deterministic residual. At alpha=5/11, the raw unit-restricted digital Fourier sum on J has magnitude |P_A(e(alpha))| lambda^(l-1), where Y=10^l and P_A(z)=-z(1+z^2)(1+z^6) is the restricted last-digit factor. P_A is nonzero at the primitive 11th roots. Each child decimal block J' of length Y/10 has magnitude |P_A| lambda^(l-2). Its difference from one tenth of the J sum is at least (1/lambda-1/10)|P_A|lambda^(l-1). Thus for some residue r mod 11 the child residue sum differs from one tenth of the parent by >>Y^beta. The same holds for the slowly weighted f=w log X/log n on units, by partial summation. The coarse periodic proxy contributes one tenth of its parent sum, up to O(Y^(beta-1)).

Choose d in a fixed dyadic interval near X^(1/3), d=1 mod 110, and k=r mod 11 with dk in J'. CRT and the rational shell estimate give a sum of the residual >>Y^beta, since sum_d 1/d is bounded below. For the CRT expansion use denominator 11d; the exceptional reduced denominators 1,11 yield exactly d^-1 times the residual residue sum in J'. Other frequencies have arbitrarily large logarithmic savings by the weighted Type I argument in the previous note (which did NOT assert cancellation of the exceptional term on a partial block). The contribution of the periodic proxy has only O(||v||_infty) counting error per d. A further product mask 1_{dk in J'} costs at most O(log X) in operator norm: for each row, decompose its column interval into dyadic column intervals; at each level group rows by interval, with disjoint column blocks and at most two intervals per row. Cauchy-Schwarz proves a constant norm multiplier per level. Thus the original uniform power-saving matrix bound is impossible.

Second, there is a stronger fixed residue obstruction, even for the global coarse proxy. Take alpha=501/1100, so 100 alpha = 6/11 mod 1. The first two digital factors are nonzero and the remaining factors have modulus lambda. Consequently the raw unit-restricted Fourier sum on I has modulus c X^beta with c>0 independent of m and a. The log weight changes this by relative O(1/log X), by the uniform partial-sum bound and partial summation. A proxy periodic modulo 110 in each block has Fourier sum O(X^beta/Y) at alpha: the fixed nonresonant geometric sum on each lower block is bounded, its coefficient is O(Y^(beta-1)), and the sum over upper prefixes is O((X/Y)^beta). This applies to the actual old weighted proxy up to an O(X^beta/log X) error: replace its log weight on each block by the value at the left endpoint, using digital prefix sums and partial summation; the aggregate replacement error is O(Y^beta/log X), and the slowly varying prefix weight is handled by partial summation. It also applies directly to the raw separable version of that proxy. Therefore some residue r mod 1100 has residual signed sum >>X^beta.

Take d=1 mod 1100 near X^(1/3), k=r mod 1100, and a fixed k interval containing all products in I for these d. By CRT, for each such d the exceptional denominators dividing 1100 contribute exactly d^-1 times that residual residue sum. Summed nonexceptional errors are o(X^beta): all their 2,5 parts divide the fixed modulus 1100, and their coprime-to-10 core is neither 1 nor 11 (since d is coprime to 1100). Remove the bounded number of initial digital factors for the rational gap; the shell proof works unchanged. Group denominators q|1100d; the weight is O(1/q) up to a fixed factor because q/gcd(q,1100)|d. For the raw proxy, nonexceptional frequencies are bounded by the fixed-period geometric estimate below, with the same envelope. For the weighted proxy, its difference from the raw separable proxy times the smooth log weight is O(Y^(beta-1)*Y/(X log X)) pointwise from partial summation within each block; total contribution to the rectangle is O(Y^beta/log X), using the trivial O(X log^O(1) X) bound or the elementary count O(X) for d in a single dyadic shell. Hence the bilinear sum is >>X^beta. This disproves even uniform logarithmic saving for the single coarse residue proxy, not the desired prime asymptotic. The coefficients in this counterexample are bounded congruence selectors, not the actual Heath-Brown weights.

## 2. Corrected two-sided proxy

Choose a sufficiently small fixed kappa>0, let h=floor(kappa sqrt(log X)/log 10), T=10^h, Y=X/T, Z=Y/T=X/T^2 (for large X, h>=1 and 2h<m). Define L=11T. For n=bY+Tu+r, 0<=u<Z, 0<=r<T, put

 c_j = (11/Z) sum_{0<=u<Z,u mod 11=j} t(u),
 v0(n) = -t(b)t(r)c_{u mod 11} 1_{(r,10)=1}.
 E0(n)=w(n)1_{(n,10)=1}-v0(n),
 E(n)=E0(n) log X/log n.

This is not a fitted model: it matches the digit weight in each leading block and each full residue class mod L, up to the O(1) endpoint discrepancy of the class count. The middle signed sums are O(Z^beta) by Fourier orthogonality and the uniform digital bound. Therefore ||v0||_infty=O(Z^(beta-1))=o(1).

For any interval K within I and any rational alpha with denominator dividing L, the residual Fourier sum of E0 over K is O(X Z^(beta-2) + Y Z^(beta-1) + Y^beta). Indeed each whole Y-block has class error O(Z^(beta-1)) in at most L classes, and there are X/Y blocks. At most two partial blocks cost O(Y^beta) from the digital bound and O(Y ||v0||_infty) from the proxy. This is O(X^beta exp(-c_kappa sqrt(log X))) since beta>1/2, in particular Y Z^(beta-1)=X^beta T^(1-2beta). Partial summation gives the same bound for E. Thus every fixed rational of exceptional core (1 or 11) is eventually included. Other fixed rationals are suppressed by the digital gap and the nonresonance bound in section 4. We do not claim that this excludes every possible nonperiodic or growing-modulus obstruction.

## 3. Unconditional evaluation of this proxy on actual primes

The modulus L=11*10^h has only finitely many possible primitive real character conductors: each divides 440, by the fundamental-discriminant characterization. Hence in the classical uniform PNT in progressions for q<=exp(c0 sqrt(log X)), the possible exceptional zero term for L has exponent bounded away from 1. It is absorbed in an error O(X exp(-c sqrt(log X))) per unit residue, uniformly for endpoints in [X,10X]. See Montgomery-Vaughan, Multiplicative Number Theory I, Theorem 11.16 and Corollary 11.17. Choose kappa small enough that L is in this range and 2 kappa(2-beta)<c (with constants reduced if necessary).

Apply this PNT in each block and residue, with the smooth weight log X/log n. There are at most (X/Y)L=11X/Z residue-block pairs, each coefficient bounded by O(Z^(beta-1)). The total error is O(X^2 Z^(beta-2) exp(-c sqrt(log X))) = o(X^beta/log^A X) for every fixed A. Nonunit prime powers for 2,5,11 contribute negligibly. The main term is the discrete sum of v0(n) log X/log n over (n,L)=1 times L/phi(L)=11/4; replacing the integrals by discrete residue sums costs O((X/Z) Z^(beta-1)), also negligible. By the matching bound of section 2 and partial summation, replace v0 by w on this wheel (the indicator of coprimality to 110 has a fixed Fourier expansion with denominators dividing L). The 110 wheel can be replaced by 330 at arbitrarily large logarithmic savings as in the earlier notes, because the additional nonexceptional factor 3 has a fixed digital gap and the common Fourier coefficients agree.

It follows that, unconditionally,

 sum_{n in I} Lambda(n) v0(n) log X/log n
 = (33/8) sum_{n in I,(n,330)=1} w(n) log X/log n + O_A(X^beta/log^A X).

This evaluates a larger, two-sided structured component of the original prime sum, not a prime surrogate. In particular no RH or GRH assumption is introduced. The prime power correction to the original unweighted prime sum is O(sqrt X log X) at the weighted-Mangoldt scale.

## 4. Global centered Type I bound (no summation over local blocks)

For any fixed K0,A>0, R<=X^0.34 and d coprime to 10,

 sum_{d<=R,(d,10)=1} tau_K0(d) max_{K subset I, b mod d}
       |sum_{n in K,n=b mod d} E(n)| = O_A,K0(X^beta/log^A X),

where K is an integer interval. Take K0 a positive integer in the divisor notation. Proof: expand in reduced rational frequencies with q|d. The exceptional q=1,11 terms are controlled by section 2, after the harmonic divisor sum. The nonexceptional part of the raw unit-restricted w has the same common interval envelope and rational shell estimate as in the preceding note. Sum with weights tau_K0(q)/q log^O_K0 X, using tau_K0(q)<<q^epsilon with epsilon<eta/2 on large shells and the strengthened rational gap on polylogarithmic small denominators.

For v0, on a full Y-block its lower factor is periodic in the lower digits mod L, with Fourier coefficients O(Z^(beta-1)). For an arbitrary interval K, the full upper prefixes have signed Fourier sum O((X/Y)^beta) at frequency Y alpha by digital prefix decomposition; there are at most two partial lower blocks, whose geometric estimates are no larger. Therefore the following common envelope is valid:
 |sum_{n in K} v0(n)e(alpha n)| <= C (X/Y)^beta Z^(beta-1) sum_{j mod L} min(Y, ||alpha-j/L||^-1).
The same bound for the weighted proxy follows by partial summation. At a reduced r/q with (q,10)=1, q!=1,11, there is no equality alpha=j/L. For each j, the q-grid separation and the distance >=1/(qL) give
 sum_{r mod q,(r,q)=1} min(Y,||r/q-j/L||^-1) <= C q(L+log(2q)).
Thus sum over j costs O(q L^2 log(2q)). After the weighted divisor sum and summing q<=R, the proxy contribution is
 O((X/Y)^beta Z^(beta-1) L^2 R log^O_K0 X)
 = O(X^beta * (R/Y) T^(1-beta) L^2 log^O_K0 X),
which is polynomially small relative to X^beta. This proves the claimed Type I estimate. It is stronger than summing the earlier separate block estimates. Any inner interval and a factor log k are allowed by the common interval bound and partial summation, at a logarithmic cost.

## 5. Corrected balanced sufficient condition

The order-four Heath-Brown grouping of the earlier note remains valid. Type I handles every tuple with one unrestricted/log factor above X^0.668, the short product being <=X^0.34. All other tuples can be grouped into d~D,k~K with DK comparable to X and D,K in [X^0.33,X^0.67], up to fixed endpoint constants. Use the SINGLE GLOBAL kernel

 A(d,k) = 1_{dk in I} E(dk),   (dk,10)=1,

not one kernel per local decimal block. A sufficient open bound is

 ||A||_{2->2} << X^(beta-1/2) / (log X)^40

uniformly over those rectangles. This is only a logarithmic saving, not the earlier false power claim. To justify the exponent 40, each grouped coefficient is bounded by tau_r(d) log X, tau_s(k) log X with positive integers r+s<=8. The elementary mean-square bound follows from tau_r(n)^2<=tau_(r^2)(n): for each prime exponent, two compositions can be injected into nonnegative integer r by r matrices by choosing a canonical matrix with given row/column sums. Summing tau_(r^2) gives O(D log^(r^2-1) X), and similarly for K. The product of L2 norms is O(sqrt X log^26 X) using r^2+s^2<=50. There are O(log^8 X) tuples of intervals. The proposed estimate thus gives O(X^beta/log^6 X), sufficient for the actual prime residual. The proof does not assume random signs, and the criterion is not verified. All fixed decimal residue modes and the local subblock counterexamples of section 1 are now removed at a scale smaller than every inverse logarithmic power. A power-saving criterion remains inappropriate with this subexponential centering.

The exact carry automaton and matrix diagnostics are a way to look for further obstructions, not evidence that the estimate holds. Tests at small X are not in the true asymptotic T-range. No full solution or publication-priority claim is made.
