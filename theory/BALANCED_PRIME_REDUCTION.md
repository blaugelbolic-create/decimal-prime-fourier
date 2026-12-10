# SUPERSEDED spectral criterion: see MULTISCALE_PRIME_REDUCTION.md

The centered Type I lemma, Heath-Brown grouping, and unbalanced obstruction below remain useful. However, the proposed uniform power-saving spectral criterion in sections 4–5 is false for this coarse proxy. In fact fixed higher decimal residue modes obstruct even logarithmic savings. The new note proves these obstructions and replaces this proxy and criterion. Numerical tests in the original workflow do not verify the false criterion.

# Centered Type I and a balanced reduction of the original prime problem

Status: new deduction conditional only on the previously derived digital uniform, rational-gap and L1 bounds (see DIVISOR_TRANSFER.md and the minor-arc archive). The final centered Type II estimate is an open sufficient condition, not an established prime theorem. This note does not assume RH or GRH.

Write X=10^m, I=[aX,(a+1)X), 1<=a<=9, w(n)=(-1)^(s_10(n)+1), beta=log10(cot(pi/22)), gamma=log10(2.198), eta=2beta-2gamma-1>0. Our target is D_P(I) = (33/8) sum_{n in I,(n,330)=1} w(n)/log n + o(X^beta/log X).

## 1. Center the digital weight, not the primes

Put f(n)=w(n) log X/log n on integers coprime to 10, and zero otherwise. Divide I into aligned decimal blocks J of length Y=10^l comparable to X/(log X)^C, with C fixed and sufficiently large. Define S_r(J)=sum_{n in J, n mod 11=r} f(n), and

 v_J(n) = 1_{(n,10)=1} (110/(4Y)) S_{n mod 11}(J),
 E(n)=f(n)-v_J(n) on J.

The normalization uses # of units modulo 10 in each residue modulo 11 = 4Y/110 + O(1). Uniform digital Fourier bounds and partial summation give |S_r(J)|=O(Y^beta), hence ||v_J||_infty=O(Y^(beta-1)). This proxy is independent of primes. For q=1,11, sum_J (f-v_J)c_q(n-b)=O(Y^(beta-1)), uniformly in b, since the finite class counts agree up to O(1). On a partial interval J' of J the same expression is O(Y^beta), by decimal prefix decomposition and the uniform digital bound.

By the prime number theorem in the fixed residue classes modulo 110 (or 11 for the primes), uniformly in these blocks,

 sum_{n in J} Lambda(n) v_J(n) = (11/4) sum_{n in J,(n,110)=1} f(n) + O(||v_J||_infty X exp(-c sqrt(log X))).

Powers of 2 or 5 do not contribute. The wheel modulo 330 can replace the 110-wheel in the sum over all J with error O(X^beta/log^A X) for every fixed A: the extra squarefree rational denominators with factor 3 have a strict digital spectral gap after removing the 10-part, while all exceptional coefficients coincide. This also follows from the fixed-wheel identities already in v0.2. Summing the PNT errors over O(log^C X) blocks is negligible. Prime powers contribute O(sqrt X log X) at the weighted-Mangoldt scale, so it remains to bound sum_{n in I} Lambda(n) E(n) = o(X^beta).

## 2. Weighted centered Type I lemma

For fixed K, arbitrary A, R<=X^0.34 and d coprime to 10, let |a_d|<=tau_K(d)(log X)^K. We claim, for any fixed interval of k (including all k>=1),

 sum_{d<=R,(d,10)=1} a_d sum_{k in that interval, dk in I} E(dk) W(k)
 = O_A,K(X^beta/log^A X),

where W(k)=1 or log k. Constants can depend on C chosen sufficiently large in terms of A,K. The result also allows extra restrictions on d in a_d; E is zero if k is not coprime to 10.

Proof of the underlying uniform estimate: for any partial J' of a decimal block, expand the progression modulo d by additive orthogonality. Separate q=1,11 among the reduced divisors q|d. Their contribution is d^-1 sum_{q|d,q=1 or 11} sum_{n in J'} f(n)c_q(n-b). Subtracting the periodic proxy gives the same formula with E in place of f, with an additional O(Y^(beta-1)) per d from CRT counting. Other denominators contribute an error whose weighted sum over d<=R is O_B,K(Y^beta/log^B X), for any fixed B, uniformly even if J' and b are chosen separately for every d.

Here are details of this uniform error assertion. The envelope of the absolute Fourier transforms of all partial intervals of J is bounded by a constant times a sum over suffix lengths j<=l of |P_A(e(t))| product_{i=1}^{j-1}|P(e(10^i t))|, plus a constant for one-digit fragments, where P_A(z)=-sum_{u in {1,3,7,9}} z^u. Decimal prefix decomposition has at most 18 aligned blocks per suffix length; their leading-prefix sign and phase have modulus one. Partial summation handles log X/log n by its bounded supremum and total variation. The prefix/suffix product argument of the rational sampling lemma applies with this one modified factor, because |P_A|<=4 and removing it gives the same uniform and L1 exponent bounds up to constants. Thus the shell estimate for this common envelope is O(Y^beta D^(-eta)) for D<=sqrt Y. For d<=R we are in this range asymptotically. By tau_K(qh)<=tau_K(q)tau_K(h) and the harmonic divisor sum, sum_{d<=R,q|d} tau_K(d)/d <= tau_K(q) log^O_K X / q. For q>=log^B0 X, use tau_K(q)<<_{K,epsilon}q^epsilon with epsilon<eta/2 and sum shells. For q below this logarithmic cutoff other than 1,11, the strengthened rational gap applies uniformly after the modified last digit; short suffixes are exponentially negligible. The exp(-c log Y/loglog X) gap beats any fixed logarithmic loss. The error from CRT counts for v_J is O(Y^(beta-1) R log^O_K X), also negligible. This proves the assertion.

For full J, the exceptional E sums have size O(Y^(beta-1)), so their weighted d-sum is negligible. For fixed d, the restriction on k cuts at most two J partially; for these use O(Y^beta/d) for the exceptional contribution, then sum over d with the harmonic divisor bound. For W=log k, use log k=log(n/d); on a full J, partial summation has derivative 1/n=O(1/X), so the extra exceptional contribution is O((Y/X)Y^beta/d), besides the full-block endpoint. Sum over X/Y blocks. The partially cut blocks cost O(Y^beta/d log X) at most. Thus all exceptional boundary/variation errors combined are O(Y^beta log^O_K X). Choose C large; Y^beta <= O(X^beta/log^(C beta) X). The nonexceptional errors can absorb the block count and the logarithmic weights by choosing B large. This proves the centered Type I lemma.

## 3. Why an unbalanced arbitrary-coefficient Type II bound is false

Take d~D=X^theta, k~K=X^(1-theta), with both coprime to 10 and a subrectangle of fixed fractional widths whose products lie in [X,2X). For a single centered macro block, widths may be decreased by polylogarithmic factors without altering exponents. The entries E(dk) have absolute value bounded below by an absolute positive constant for large X, since f is near +/-1 and the proxy is o(1).

Choose independent random signs u_d, then choose v_k to be the sign of sum_d u_d E(dk). By the elementary Khintchine lower bound (also follows from second and fourth moments and Paley-Zygmund), the expectation of the resulting bilinear sum is >= c K sqrt(D), up to polylogarithmic factors if using a smaller block. Hence some bounded coefficient sequences have a sum >= X^(1-theta/2)/log^O(1) X.

If theta<2(1-beta)=0.3153866523..., this is larger than X^beta. This is an obstruction to an arbitrary-coefficient theorem, not to the prime-specific Mobius correlation. A Vaughan decomposition with UV<=X^0.5002 cannot force both lower cutoffs above this threshold. A spectral-norm argument also encounters the row-norm lower bound sqrt(K).

## 4. Heath-Brown's identity removes the obstructed range

Use the order-four identity with z=ceil((10X)^(1/4)):
 Lambda = sum_{j=1}^4 (-1)^(j-1) binom(4,j) mu_{<=z}^{*j} * 1^{*(j-1)} * log
on n<=10X. Proof: (delta-mu_{<=z}*1)^{*4} is supported on n>z^4, and convolving with Lambda and expanding proves the formula using Lambda*1=log. This is the classical Heath-Brown identity, not a novelty claim.

Restrict all variables to be coprime to 10, valid since E is zero otherwise. Split each factor into dyadic intervals (O(log^8 X) tuples of intervals). For every nonempty tuple, write the exponents of its dyadic lower endpoints as log_X t_i. They are nonnegative, with sum 1+O(1/log X). A mu-variable has exponent <=1/4+o(1).

If any factor has exponent >0.668, it is unrestricted or carries log; the product of all remaining factors is <=X^0.34 for large X. Group them into a_d bounded by a fixed divisor function times a logarithm. The contribution is covered by section 2, including the dyadic restriction on the long variable.

Otherwise, either a factor has exponent >=0.332, or greedily group factors until the sum of their exponents reaches 0.332; in the latter case the sum is <0.664. The group exponent is in [0.332,0.668], and its complement in [0.332-o(1),0.668+o(1)]. Thus for sufficiently large X, both grouped variables range within [X^0.33,X^0.67]. Their dyadic-box endpoints have product comparable to X with absolute constants. The coefficients are bounded by a fixed divisor function times log X, with L2 norm O(X^epsilon sqrt(D)) and O(X^epsilon sqrt(K)) for every epsilon>0. The grouped supports are in intervals of length O(D), O(K) (constant factor from the at most eight variables), or can be split into O(1) dyadic intervals.

This leaves only balanced bilinear kernels
 A_J(d,k)=1_{dk in J} E(dk),  d~D,k~K, (dk,10)=1,
 DK comparable to X, min(D,K)>=X^0.33, max(D,K)<=X^0.67,
for the decimal blocks J in section 1.

A sufficient open theorem is a uniform spectral estimate
 ||A_J||_{2->2} << X^(beta-1/2-delta)
for some absolute delta>0. Indeed the bilinear sum is then O(X^(beta-delta+2epsilon)), by Cauchy-Schwarz, and absorbs the polylogarithmic number of boxes and J. This proves the original prime asymptotic if established. No GRH assumption is required for this implication.

## 5. More concrete sufficient conditions and remaining barriers

A sufficient high-moment bound is, for every epsilon>0,
 tr((A_J A_J^*)^32) <<_epsilon X^epsilon min(D,K) max(D,K)^32,
where the matrix can be transposed if needed. Since DK comparable to X and the larger exponent <=0.67, the operator-norm exponent obtained is <=0.67/2+0.33/64=0.34015625 (plus epsilon), below beta-1/2=0.3423066738. Thus there is a positive reserve about 0.00215042. This is an open high-order multiplicative digit-correlation bound, not a claimed random matrix law.

A pairwise Gram-row bound can suffice near the edges: for D<=K and theta=log_X D, suppose each off-diagonal entry is O(X^epsilon sqrt(K)). Gershgorin yields norm squared O(X^epsilon(K+D sqrt(K))). This would suffice for 0.33<=theta<4beta-3=0.3692266953..., but not for the balanced central range. One must exploit higher-order cancellation there (or another genuinely stronger theorem). Square-root pairwise correlations are not established uniformly.

The numerical matrix tests in research/balanced.py use full I blocks as a diagnostic, not the smaller J required by this theorem, and not an asymptotic certificate. research/carry_gram.py computes exact unweighted row-pair correlations and exact rational centered Gram entries using the carry automaton. It can probe large scales without enumerating all products. Smooth log weights and the full high-moment bound remain to be controlled. No primeness is inferred from numerical matrices.

## 6. Literature and scope

Heath-Brown, Prime Numbers in Short Intervals and a Generalized Vaughan Identity (1982), DOI 10.4153/cjm-1982-095-9. Mauduit-Rivat (2010), DOI 10.4007/annals.2010.171.1591, proves equidistribution, not the secondary signed main term. Martin-Mauduit-Rivat (2014), Acta Arith. 165, 11-45, estimates digital twists of prime sums. Maynard (2019), DOI 10.1007/s00222-019-00865-6, uses hybrid digital/diophantine estimates and Type II/Harman sieve; his target is different. Shevelev (2008), Generalized Newman Phenomena and Digit Conjectures on Primes, DOI 10.1155/2008/908045, already relates the binary Newman phenomenon to primes. The specific centered decimal reduction needs independent review and a full priority audit. This note does not claim that any named classical identity or the general Type I/II method is new.
