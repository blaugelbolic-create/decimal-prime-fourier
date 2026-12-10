# Alternative routes: cyclic shift transfer and a sparse Type-I countermodel

Status: analytic deductions conditional on the previously derived digital uniform, rational shell, orbit stability and near-maximal denominator classification lemmas in this repository. No RH/GRH. The original unshifted prime asymptotic remains open. This note distinguishes an actual-prime averaged theorem from a countermodel showing the limitation of a particular information class.

## 1. Actual-prime transfer for almost all cyclic digit shifts

Let X=10^m, I=[aX,(a+1)X), 1<=a<=9. For x in {0,...,X-1} define f(x)=(-1)^(a+1+s_10(x)), p(x)=1_{aX+x prime}, b(x)=(33/8)1_{gcd(aX+x,330)=1}/log(aX+x), r=p-b. Write e(t)=exp(2 pi i t). For h mod X set
 C(h)=sum_x f((x+h) mod X) r(x), M(h)=sum_x f((x+h) mod X)b(x).
The original conjecture asks C(0)=o(X^beta/log X); beta=log10(cot(pi/22)). These cyclic shifts are on the m suffix digits only, with the original leading digit kept fixed. No primality claim is made for shifted integers.

Claim: there is c>0 such that
 (1/X)sum_h |C(h)|^2 << X^(2 beta)/(log X)^2 exp(-c sqrt(m)/log(m+2)).                 (1)

Proof. Use unnormalized discrete Fourier transforms on Z/XZ, W(k)=sum f(x)e(kx/X), R(k)=sum r(x)e(kx/X). The exact cyclic convolution identity gives
 (1/X)sum_h |C(h)|^2 = X^(-2) sum_k |W(k)|^2 |R(k)|^2.
The digital product gives |W(k)|=H_m(k/X) and the uniform bound O(X^beta). Let L=epsilon sqrt(m)/log(m+2) with epsilon small. For |W(k)|<X^beta exp(-L), Parseval and the classical bound pi(I)<<X/log X give
 X^(-2)sum_low |W|^2|R|^2 << X^(2 beta) exp(-2L)/log X,
 since sum_x |r(x)|^2<<X/log X.

For the other k, use the quantitative defect in NEAR_MAXIMAL_ARITHMETIC_CLASSIFICATION.md directly for H_m, without weighted prefix truncation. There are O(L+1) bad digit positions; each good run alternates 4 and 5. Thus at most exp(C(L+1)log(m+2)) grid frequencies have |W|>=X^beta exp(-L). The endpoint grid k/X uses the terminating expansion (or half-open cylinders); at most one grid point belongs to each m-digit cylinder. Choose U=exp(kappa sqrt(m)), Q=floor(X/U), with kappa sufficiently small. A Dirichlet approximant r0/q of k/X satisfies q<=Q and |t|<=1/(qQ) for alpha=r0/q+t. If q<=U, the preceding rational orbit argument applies unchanged (indeed here no prefix truncation): a good run of length >>m/(L+1) forces a rational iterate to equal 5/11 or 6/11, so q=11*2^u*5^v. In this argument discard the final O(log U) iterates to keep |10^i t| below 1/125-1/150. A nonzero rational displacement has magnitude >=1/(11q); alternation forces it to be at most (1/125)10^(-(run length-1)), impossible for q<=U and sufficiently large m.

We need a bound for the actual prime Fourier residual R, including the squarefree distinguished arcs. The overall phase from shifting x to n=aX+x does not affect its modulus.

If q>U, apply classical Vinogradov-Vaughan to alpha, then partial summation to remove log n and restrict to I. The prime indicator sum is O(X exp(-c1 sqrt(m))) since q<=X/U and the approximation error is <=1/q^2. The wheel b has a finite Fourier expansion over denominators dividing 330. For every such fixed rational a0/d, the reduced approximant with q>U is distinct for large X; the determinant and |t|<=1/(qQ) give ||alpha-a0/d||>=1/(2dq). Summation of a geometric progression and partial summation with 1/log n bound the wheel Fourier sum by O(q/log X)=O(X/U), with the fixed number of wheel frequencies absorbed.

If q<=U, its core is 11 as above. All primitive real character conductors dividing q divide 440; hence the finite set of exceptional zeros has a fixed gap from one. The standard uniform PNT in progressions with the possible exceptional term removed for this family gives O(X exp(-c0 sqrt(m))) per residue for endpoints comparable with X. Additive phase partial summation and removal of log n cost O(q(1+X|t|))=O(U), with the exponential saving retained by choosing kappa small. Consequently the prime indicator sum equals
 (mu(q)/phi(q)) integral_I e(tu) du/log u + O(X exp(-c2 sqrt(m))).
The wheel has exactly the same rational coefficient if q is squarefree: then q is one of 11,22,55,110, all divide 330. If q is nonsquarefree, both coefficients are zero because 330 is squarefree. The other fixed wheel frequencies are at distance >=1/(2dq) from alpha, so their sums are O(q/log X). For the matching mode the sum-integral discrepancy is O((1+X|t|)/log X), by elementary partial summation. Thus the same exponential error bounds the residual. Prime powers of the finitely many prime divisors of q, if one derives the PNT via Lambda, contribute a negligible logarithmic amount.

We have proved |R(k)|<<X exp(-c3 sqrt(m)) throughout the high W band, for c3 independent of epsilon once epsilon is sufficiently small. Its contribution to (1) is bounded by X^(2 beta) exp(C(L+1)log(m+2)-2c3 sqrt(m)), hence O(X^(2 beta)exp(-c3 sqrt(m))) on choosing epsilon small. Combine both bands; log X is absorbed by exp(L/2), since L/log m tends to infinity. This proves (1).

In particular, for a suitable c'>0, the proportion of shifts failing
 |C(h)|<=X^beta/log X * exp(-c' sqrt(m)/log(m+2))
 is at most O(exp(-c' sqrt(m)/log(m+2))), by Markov. This is a true-prime result for a family of digital observables, not a bound at h=0.

## 2. Nonvanishing of the shifted secondary effect

The averaged result is not vacuous: a positive fraction of shifts have |M(h)|>=c X^beta/log X. First, uniformly in h, |M(h)|<<X^beta/log X by splitting the cyclic wrap into two intervals, using the finite wheel expansion and the digital prefix bound with partial summation. Second, let k be the nearest integer to 5X/11. Because 10^m=(-1)^m mod 11, k/X-5/11=+-5/(11X), and the last orbit iterate is exactly 1/2. All preceding iterates have displacement <=5/1100 from the maximizing orbit; their total displacement is bounded independently of m. The logarithm of the digital factor has bounded derivative in these fixed neighborhoods and the last factor is 10. Therefore |W(k)|>=c X^beta. For the wheel Fourier coefficient B(k), the 5/11 term has nonzero coefficient mu(11)/phi(11)=-1/10; the shift from 5/11 is +-5/(11X). The Riemann sum integral is asymptotic to X/log X times a phase times sin(5 pi/11)/(5 pi/11), nonzero. All other fixed wheel frequencies contribute O(1/log X). Thus |B(k)|>=c X/log X. Parseval for M gives mean square >=c X^(2 beta)/log^2 X. The uniform upper bound then implies a fixed positive proportion of shifts with nonvanishing secondary size. Intersecting with the good shifts of (1) leaves a positive fraction for which the actual prime bias has that size and matches the shifted wheel. The statement says nothing about whether h=0 is exceptional. In particular cyclic averaging cannot be silently inverted to get the original conjecture.

## 3. Sparse countermodel for progression information through the square-root range

Let z=max(11,floor(log log X)), P_z the product of primes <=z. Chebyshev gives P_z<=log^C X for an absolute C. Let b_z(n)=(P_z/phi(P_z))1_{gcd(n,P_z)=1}/log n on I, and delta=X^(beta-1). For sufficiently large X, both probabilities b_z(n)(1+-delta w(n)) are in [0,1], where w(n)=(-1)^(s_10(n)+1): indeed P_z/phi(P_z)<=z, up to a constant (use the telescoping product over all integers from 2 through z), and z=o(log X). Independently sample two 0/1 sets S_plus,S_minus with these inclusion probabilities.

For every fixed integer K>=1 and real A>0 there exist such sets for all sufficiently large X with
 sum_{d<=X^.5002} tau_K(d) max_{J subset I,b mod d}
 |#(S_plus intersect J intersect {n=b mod d})-#(S_minus intersect J intersect {n=b mod d})|
 =O_{K,A}(X^beta/log^A X).                                                        (2)
In fact each set separately has the same bound relative to the common mean b_z(n) on each progression. Nevertheless
 sum_{n in S_+-} w(n) = W_11 +- (1+o(1)) X^beta/log X,
 W_11=sum_{n in I} (33/8)1_{(n,330)=1} w(n)/log n.                               (3)
Each has cardinality (1+o(1)) X/log X and contains no number with a prime divisor <=z.

Proof of (2). The absolute progression envelope from DIVISOR_TRANSFER.md (before excluding exceptional q) gives, uniformly for Y<=X^.5002 log^C X and fixed K,
 sum_{d<=Y}tau_K(d) max_{J,b} |sum_{n in J,n=b mod d} w(n)/log n|
 << X^beta log^C_K X.
For clarity: expand the progression by additive characters, group reduced q|d, and use the harmonic divisor sum sum_{d<=Y,q|d}tau_K(d)/d<=tau_K(q) log^K(2Y)/q. The common interval Fourier envelope from decimal prefix decomposition has the same shell estimate as F, with the interval supremum inside the rational sum. For q<=sqrt X the shells are summable after tau_K(q)<<q^epsilon with epsilon<eta/2. Beyond sqrt X the bound is O(Y^(1+epsilon)X^gamma/log X) times logarithmic factors; choose epsilon so .5002(1+epsilon)+gamma<beta, possible by the certified reserve. This proves the envelope. Impose coprimality to P_z by inclusion-exclusion over t|P_z; each intersection of the progression mod d and 0 mod t is either empty or a single progression mod lcm(d,t)<=P_z d. For fixed t and l there are at most tau(t) possible d, and tau_K(d)<=tau_K(l); summing all t|P_z costs at most P_z^2, only a log power. Multiply by P_z/phi(P_z), also a log power. The deterministic bias of each expected progression count relative to b_z is therefore O(delta X^beta log^C_K X)=O(X^(2 beta-1) log^C_K X), negligible at the target X^beta/log^A X since beta<1.

For the random fluctuations, each progression restricted to a subinterval has at most X/d+1 independent Bernoulli variables. Hoeffding gives a simultaneous bound O(sqrt((X/d+1)log X)) for the deviation from its own expectation, with probability tending to one: choose the constant large and union bound over O(X^4) triples (d,b,J) and both sets. This also covers global counts; signed global sums separately obey Hoeffding (range length one per term) with error O(sqrt(X log X)). Summing the progression bound with tau_K weights costs O(sqrt(XY)log^C_K X+Y log^C_K X) with Y=X^.5002, by the elementary divisor summatory bound and partial summation. The exponent .7501 is strictly below beta. Both estimates hold for each fixed K,A on the same good sampling event, which does not depend on K,A. This proves (2) and the separate mean bounds.

For (3), the expectation is sum w b_z +-delta sum b_z, because w^2=1. Inclusion-exclusion or counting periods of P_z gives sum b_z~X/log X. The signed sum sum w b_z equals W_11+O_A(X^beta/log^A X) by the earlier rational gap: the exact Fourier expansion of the normalized squarefree wheel is sum_{q|P_z} mu(q)c_q(n)/phi(q). Its exceptional denominators are precisely 11,22,55,110, with coefficients identical to those in the 330-wheel. All remaining q are <=log^C X and after removing the first digit factor their core is not 11; use exp(-c m/log(q+2)) in the common prefix envelope. The core 1 vanishes for long suffixes. The number of terms is polynomial in log X; the gap beats every log power. The global fluctuations are O(sqrt(X log X)), negligible. Cardinality follows from concentration and delta=o(1). The models are rough sparse subsets, not actual primes, and are not asserted to match actual prime progression counts at this precision. The theorem is an information-limitation result for the specified common progression data, not a general impossibility theorem for all sieve or Type-I/II methods.

## 4. Alternative strategy and prior art

The cyclic shift average controls the true prime residual without the full Type II condition, but lacks pointwise specialization. The countermodel proves that even a large family of precise unsigned progression tests together with roughness, sparsity, and the same dominant wheel cannot by itself determine the secondary signed count. These two results suggest seeking a pointwise desymmetrization that uses actual prime multiplicative structure, for example signed bilinear identities of Heath-Brown or parity-sensitive asymptotic sieves, rather than more unsigned progression tests alone. The Friedlander-Iwaniec asymptotic sieve (Annals 148, 1998, https://arxiv.org/abs/math/9811186) and Ford, On Bombieri's asymptotic sieve (https://www.ford126.web.illinois.edu/wwwpapers/asymsieve.pdf) are classical antecedents of information obstructions in sieve theory; their parity concerns the number of prime factors, not decimal digit-sum parity. Martin-Mauduit-Rivat (Acta Arith. 165, 2014, https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/en/165/1/83070/theoreme-des-nombres-premiers-pour-les-fonctions-digitales) supplies a prime-specific route through digital twists. The present particular averaged and countermodel statements need independent review and a fuller priority check. No claim of solving the unshifted prime transfer.

Finite numerical checks use the actual sieve of Eratosthenes, exact counts, FFT for cyclic sums and independent direct integer/weighted sums. The finite countermodel sampler is reproducible and is not the analytic proof of asymptotic existence. See research/alternative_transfer.py.
