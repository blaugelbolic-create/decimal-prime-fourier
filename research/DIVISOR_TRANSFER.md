# Rational L1 sampling and truncated Mobius transfer

Status: analytic deduction from the previously proved uniform Fourier bound and the integer-assisted L1 certificate; independent review and literature priority open. This is not a prime asymptotic.

Write X=10^m, I=[aX,(a+1)X), w(n)=(-1)^(s_10(n)+1), F(t)=sum_{n in I} w(n)e(nt)/log n. Define P(z)=sum_{d=0}^9 (-1)^d z^d and H_j(t)=product_{i<j}|P(e(10^i t))|. Use lambda=cot(pi/22), beta=log10(lambda), gamma=log10(2.198), eta=2beta-2gamma-1>0 (0.000557971477...). The source inputs are v0.2 Theorem 4 and the minor-arc audit L1 certificate, reproduced by research/fourier_l1_certificate.py. The necessary inequalities are H_j<=C lambda^j and integral H_j<=C 10^(gamma*j). The earlier rational gap for reduced q coprime to ten, outside 5/11 and 6/11, is H_j(r/q)<=C lambda^j exp(-(j-1)/(22q)); its strengthened exp(-c j/log(q+2)) version is in the minor-arc audit. Only the strengthened gap is needed for polylogarithmic cutoffs of arbitrary degree below.

## 1. Rational sampling lemma

For a trigonometric polynomial T of degree at most N and a delta-separated set of points t_i modulo one,

 sum_i |T(t_i)| <= C (N+delta^(-1)) integral |T|.

Proof: convolve T with the reproducing kernel 2K_(2N)-K_N, where K_L is the Fejer kernel with Fourier coefficients (1-|k|/L)_+. Its absolute value is <= C N/(1+N^2||t||^2). At any t, its translates over the separated points have sum O(N+delta^(-1)), by grouping distances into intervals of size delta. Integrate against |T|. The constant case can be treated separately.

Reduced fractions with D<=q<2D have separation >=1/(4D^2). Put k=ceil(log_10 D^2), so 10^k is comparable to D^2. For k<=j, use H_j(t)=H_k(t) H_(j-k)(10^k t) and the uniform bound on the second factor. Applying the lemma to the polynomial with absolute value H_k gives

 sum_{D<=q<2D} (1/q) sum_{r mod q, (r,q)=1} H_j(r/q)
 <= C lambda^j D^(1+2gamma-2beta) = C lambda^j D^(-eta).

For j<k, use the whole polynomial and obtain C D 10^(gamma*j). Decompose any initial subinterval of I into at most nine decimal suffix blocks of each length 10^j. For D<=sqrt X, summing j>=k gives O(X^beta D^(-eta)); summing j<k gives O(D^(1+2gamma)), which is <= O(X^beta D^(-eta)). The same result for D>=sqrt X is O(D X^gamma), directly by sampling each whole suffix polynomial. Partial summation with 1/log n (supremum plus total variation O(1/log X)) now yields

 S(D):=sum_{D<=q<2D} (1/q) sum_{r mod q, (r,q)=1}|F(r/q)|
 <= C/log X * { X^beta D^(-eta), D<=sqrt X; D X^gamma, D>=sqrt X }.

This is an absolute rational-shell estimate. It is not a continuous minor-arc estimate for G; the weight 1/q is crucial. Uniform translations of the sampling points are also permitted by separation and the same polynomial argument.

## 2. Transfer for growing divisor cutoff

Let Lambda_R(n)=sum_{d|n,d<=R} mu(d) log(R/d). Then for any fixed A>0 and fixed 0<epsilon<beta-gamma-1/2, uniformly for exp(sqrt(log X))<=R<=X^(beta-gamma-epsilon),

 sum_{n in I} w(n) Lambda_R(n)/log n
 = (33/8) sum_{n in I,(n,330)=1} w(n)/log n + O_A,epsilon(X^beta/log^A X).

This includes R=X^0.5002 (asymptotically). The proof does not assume anything about primes with digit restrictions.

Proof: expand the divisor indicator by additive orthogonality and group equal reduced frequencies. The coefficient is C_q(R)=sum_{d<=R,q|d} mu(d) log(R/d)/d, so the exact signed weighted sum is sum_{q<=R} C_q(R) sum_{(r,q)=1} F(r/q). (The sign of the Fourier phase is immaterial because all reduced r occur.) C_q vanishes for nonsquarefree q and |C_q(R)| <= O(log^2(2R)/q).

Choose B sufficiently large depending on A, eta and let L=(log X)^B. Sum over dyadic D>=L with D<=sqrt X by section 1: the error is O(X^beta/log X * log^2 X * L^(-eta)). For D>=sqrt X up to R the geometric sum is O(R X^gamma log X)=O(X^(beta-epsilon) log X). A shell crossing L or sqrt X is covered by the same bounds with absolute constants. Both errors have the required order.

For squarefree q<=L, remove the first decimal factor if 2 or 5 divides q. If the remaining denominator is not 11, the strengthened rational gap gives exp(-c m/log(L+2)) on suffix blocks of length >=m/2; shorter blocks are negligible by the uniform bound. Prefix decomposition and partial summation transfer this to F. Summing the coefficients over O(L^2) frequencies costs only a fixed logarithmic power, which the gap beats. The denominator 1 case has H_j(0)=0 for j>=1. The exceptional squarefree denominators are exactly q=11,22,55,110.

For each fixed squarefree q, the classical zero-free-region bound for the summatory Mobius function restricted to (n,q)=1 implies C_q(R)=mu(q)/phi(q)+O_q(exp(-c_q sqrt(log R)) times a fixed logarithmic power). For clarity: the restricted Dirichlet series is zeta(s)^(-1) product_{p|q}(1-p^(-s))^(-1). Partial summation using the zero-free-region bound gives convergent sums of mu(n)/n and mu(n)log n/n under this restriction; their values are 0 and -q/phi(q) from the value and derivative at s=1. The tails after R/q have the stated exponential decay up to logarithmic powers. This gives the coefficient formula upon substituting d=qk. The lower bound on R makes the error negligible to every logarithmic order.

Finally (330/phi(330))1_{(n,330)=1}=sum_{q|330} mu(q)c_q(n)/phi(q) by CRT, with c_q the Ramanujan sum. All nonexceptional terms of this finite expansion are exponentially small by the same rational gap. The exceptional coefficients agree. This proves the theorem.

## 3. Exact remaining arithmetic problem

For n>1, Lambda(n)-Lambda_R(n)=sum_{d|n,d>R} mu(d) log(R/d), using sum_{d|n}mu(d)=0 and Lambda=mu*log. Thus a sufficient and equivalent (up to prime powers O(sqrt X log X), negligible here) remaining condition for the proposed prime block asymptotic is

 sum_{d>R} mu(d) log(R/d) sum_{k:dk in I} w(dk)/log(dk) = o(X^beta/log X).

For R=X^0.5002, k<=10X/R. This is an exact complementary divisor expression, not a proof of cancellation. The residual includes actual primes: Lambda_R(p)=log R on primes p>R, so it cannot be interpreted as only a composite-number error. Merely applying the same small-divisor theorem to k fails because mu(d) varies with the long variable d. A weighted Type II estimate or an alternative cancellation theorem is still needed. The square-root crossing is an analytic improvement for this divisor approximation, not a resolution of the parity problem.

## 4. Literature and checks

The separation and block-product ideas are related to Maynard, Primes with restricted digits (Invent. Math. 2019, arXiv:1604.01041), and Primes and polynomials with restricted digits (IMRN 2022, arXiv:1510.07711), which use hybrid digital/diophantine large sieve estimates. The specific signed-decimal application and quantitative threshold require a fuller priority audit. No novelty claim for the classical sampling inequality, Ramanujan expansion or Mobius smoothing. The first-moment divisor transfer does not supply the prime Type II estimate.

research/divisor.py compares exact divisor identities, direct signed sums, exceptional Ramanujan modes and prime/composite contributions with the wheel. Floating-point log weights are cross-checked, not interval-certified. Finite R values need not exhibit the asymptotic rate; the tiny positive eta can entail extremely large scales.
