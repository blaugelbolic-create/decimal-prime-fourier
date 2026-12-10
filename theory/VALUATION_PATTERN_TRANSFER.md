# Uniform signed transfer for complete small-prime valuation patterns

Status: new deduction from the previously archived uniform digital bound, rational spectral gap and integer-assisted L1 estimate. It is an actual pointwise theorem for all small-prime valuation tests, not a prime-counting theorem. No RH/GRH or probabilistic independence assumption. Independent peer review and priority are open.

## 1. Statement

Let X=10^m, I=[aX,(a+1)X), 1<=a<=9, w(n)=(-1)^(s_10(n)+1). Choose l(n)=1 or 1/log n, and let L0=1 or log X respectively. Put
 T=sum_{n in I,(n,330)=1} w(n)l(n),
 beta=log10(cot(pi/22)), gamma=log10(2.198).
The earlier certified bounds give eta=2(beta-gamma)-1>0. Fix any constant A0 with
 0<A0<(beta-gamma)/(1-beta)=3.17248039519...
and a real y satisfying 11<=y<=(log X)^A0 (for sufficiently large X). Let P be the primes p<=y not dividing 30; P includes 11. For each vector of nonnegative integer valuations e=(e_p)_(p in P), define the signed measure
 M(e)=sum_{n in I,(n,30)=1, v_p(n)=e_p for every p in P} w(n)l(n).
Define the explicit comparison measure N(e) by
 N(e)=T b_11(e_11) prod_{p in P,p!=11} (1-1/p)p^(-e_p),
 b_11(0)=1, b_11(j)=-10/11^j for j>=1.
Equivalently, if d=prod p^e_p and C=prod_{p in P,p!=11}(1-1/p), then N(e)=T C/d times (1 if 11 does not divide d, -10 otherwise).

For every fixed B>0 we prove the uniform total-variation (l1, no factor 1/2) estimate
 sum_e |M(e)-N(e)| <<_{A0,B} X^beta/(L0 log^B X).                     (1)

Consequently, for EVERY function V of all those valuations with |V|<=1 (possibly depending on X, y, a), the difference between its signed sum on the actual integers and its integral against N is bounded by the same RHS. The bound is absolute, also when T is small. This is stronger than proving a transfer separately for a predetermined sieve or product weight. N is a signed measure, with total mass zero and sum_e |N(e)|=2|T|. It does NOT assert independence of ordinary valuations on primes.

## 2. Divisor sums at the secondary scale

Let S_d=sum_{n in I,(n,30)=1,d|n} w(n)l(n) for d coprime to30. Define the model cumulative sum
 Q_d= -11 T/d if 11|d, and 0 otherwise.
The exact cumulative sum of N over e_p>=v_p(d) for all p is Q_d, for every P-smooth d. Indeed at primes other than 11 a geometric tail has mass p^-v; at 11 the whole signed mass is zero and the tail from j>=1 is -11^(1-j).

We first prove, for any fixed R exponent r<beta-gamma and any B>0,
 sum_{d<=X^r,(d,30)=1} tau_2(d)|S_d-Q_d|
 <<_{r,B} X^beta/(L0 log^B X).                                     (2)
In applications choose r>1/2; it exists by eta>0. This is a centered divisor bound, not a prime estimate.

Let F30(t)=sum_{n in I,(n,30)=1} w(n)l(n)e(nt). By additive orthogonality,
 d S_d=F30(0)+sum_{q|d,q>1} sum_{b mod q,(b,q)=1} F30(b/q).
The exceptional reduced denominator is q=11, with sum_{b=1}^{10}F30(b/11)=10F30(0)-11T. Thus d(S_d-Q_d) is a sum over nonexceptional q>1 plus either F30(0) or 11F30(0). The q=1 term is negligible at every logarithmic order: expand 1_(n,30)=1 into its fixed additive Fourier series, then apply the rational spectral gap (core 1 has zero digit factors on long aligned blocks; core 3 has a fixed gap). For q>1, q!=11, q coprime to30, adding fixed modulo-30 frequencies cannot give core 11 after removing the initial factor for 2,5. The earlier uniform bound and rational gap give F30(b/q)<<X^beta/L0 times exp(-c log X/log(q+2)) for q<=polylog X, with short prefix blocks contributing smaller powers. For large q use the earlier rational-shell L1 estimate, valid for F30 by the finite modulo-30 expansion and common-shift invariance:
 sum_{D<=q<2D} (1/q) sum_{(b,q)=1}|F30(b/q)|
 << (1/L0) [ X^beta D^-eta if D<=sqrt X; D X^gamma if D>=sqrt X ].
The harmonic divisor sum sum_{d<=R,q|d} tau_2(d)/d << tau_2(q) log^2(2R)/q. Take tau_2(q)<<_eps q^eps, with eps<eta/2 and r(1+eps)+gamma<beta. Summing dyadic shells above log^C X (C sufficiently large in terms of B) gives arbitrary logarithmic saving; below that cutoff the rational gap beats every log power. This proves (2). All constants are independent of P and y. The same derivation for unweighted l=1 uses the exact digital polynomial bound with no partial summation loss.

## 3. Large smooth divisors are absolutely summable at the needed scale

Choose r with max(1/2,A0(1-beta))<r<beta-gamma, and choose a real t with (1-beta)/r<t<min(1,1/A0); this is possible by the hypothesis. Let R=X^r. On I we have |S_d|<=11 X/(d L0) for d<=10X and S_d=0 for d>10X, since an interval of length X has at most X/d+1 multiples and d<=10X. Also |Q_d|<<X^beta/(d L0) by the earlier digital bound. Therefore
 sum_{d P-smooth,d>R} 2^omega(d)|S_d-Q_d|
 << (X/L0) sum_{d P-smooth,d>R} 2^omega(d)/d
 <= (X/L0) R^-t prod_{p in P}(1+2/(p^(1-t)-1)).
The logarithm of the last product is O_t(sum_{n<=y,n>=2} n^(t-1))=O_t(y^t)=o(log X), uniformly in y<=log^A0 X. Thus the tail is O(X^(1-rt+o(1))/L0), a strict power smaller than X^beta/L0. This bound is absolute and includes prime powers of arbitrary exponent. No smooth-number asymptotic is needed.

## 4. Invert all valuations at once

For each e, apply the exact finite inclusion-exclusion over p in P to the cumulative divisor sums, both S and Q. In terms of d_e=prod p^e_p,
 M(e)-N(e)=sum_{epsilon in {0,1}^P} (-1)^sum epsilon (S_(d_e prod p^epsilon_p)-Q_(d_e prod p^epsilon_p)).
On summing the absolute values over all e, each d occurs exactly 2^omega(d) times, since for p|d its exponent can have come from either epsilon_p=0 or 1. The absolute series converges: section 3 bounds the tail and finitely many d are below R. Since 2^omega(d)<=tau_2(d), combine (2) with section 3 to get (1). This explains why the full joint information is controlled without paying a factor exponential in pi(y) on the final error.

## 5. Consequences and the original prime problem

(a) The actual signed count of integers with no prime factor <=y equals
 T prod_{p<=y,p not dividing 330}(1-1/p) + O_B(X^beta/(L0 log^B X)).
With l=1/log n and the density normalization rho_y^-1, rho_y=prod_{p<=y}(1-1/p), the resulting signed count is
 W11=(33/8) T + O_B(X^beta/log^B X).
Here y<=log^A0 X, rho_y^-1<=y (the product over all integers from 2 through floor y telescopes to floor y), so choose the earlier B larger to absorb normalization. This extends the fixed-wheel transfer to a growing nonlinear family of actual rough integers. No claim for y=X^c. Formula (1) also gives the signed count with specified smallest prime divisor p<=y, or with any prescribed multiplicities among the small primes, uniformly and simultaneously.

(b) It recovers finite versions of the power-free coefficients: for the test v_p<k at every p<=y, the 11 local factor is 11^(1-k) and other factors are 1-p^-k. On dividing by its ordinary arithmetic density, the ratio to W11 is 10/(11^k-1). The previously established infinite power-free result still needs its separate large-prime tail proof (POWER_FREE_TRANSFER.md).

(c) For y in this range, all primes in I are y-rough, but there are also rough composites. Set U_y(n)=1_(n has no prime divisor <=y), and use the exact identity
 D_prime(I)-W11 = sum_{n in I} w(n)[1_prime(n)-rho_y^-1 U_y(n)/log n] + O_B(X^beta/log^B X).
This is a calibrated alternative to the earlier divisor remainder, not a solution. The small-prime valuation vector cannot distinguish primes from rough composites; all share the zero vector. Ordinary density is likewise insufficient. The two-sided centering and the original Type II or prime-specific bilinear estimates remain unresolved. The exponent 3.17248 is a sufficient boundary of this proof using an absolute Rankin tail and the current digital L1 certificate, not an optimality theorem or a barrier for every other method. Numerically convenient finite y need not yield small errors at finite X; the constants in (1) may be large.

## 6. Literature and reproducibility

Classical ingredients: divisor-lattice inversion, Rankin's trick, independent geometric prime-valuation model (Kubilius), Fourier/large-sieve methods for digit sums (Fouvry-Mauduit; Maynard). Mauduit-Moreira, Phenomenon de Moser-Newman pour les nombres sans facteur carre, BSMF 143 (2015), 599-617, DOI 10.24033/bsmf.2699, gives prior art for nonlinear power-free Newman effects. Martin-Mauduit-Rivat, Acta Arith. 165 (2014), 11-45, estimates digital twists of prime exponential sums. The particular growing-prime-range total-variation statement at the signed decimal secondary scale, with a distinguished signed 11-factor, needs a fuller theorem-by-theorem priority search. No claim that the underlying inversion, Rankin estimate or geometric model is new.

Finite audit: research/valuation_transfer.py computes actual signed counts by the full valuation vector (encoded as its smooth part), directly checks cumulative divisor sums and the inversion bound, and records the actual-prime versus rough-composite contributions. It reports all tested y including cases with substantial finite errors. Exact integer checks distinguish the numerical diagnostic from (1); the analytic proof depends on the earlier digital certificate. No external referee or proof-assistant verification.
