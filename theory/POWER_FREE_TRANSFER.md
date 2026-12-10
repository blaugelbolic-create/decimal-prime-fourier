# Pointwise transfer for power-free integers and the divisor-tail boundary

Scope: an alternative, actual multiplicative set (not a randomized model). Mauduit and Moreira already proved a Moser-Newman asymptotic for binary square-free and more generally power-free integers (BSMF 143, 2015, DOI 10.24033/bsmf.2699). No novelty for a nonlinear Newman phenomenon or the use of power-free sets. The specific decimal, coprime-to-30, normalized coefficient below is a deduction from our earlier digital bounds; priority relative to all generalizations is open. It does NOT prove the prime transfer.

Let X=10^m, I=[aX,(a+1)X), w(n)=(-1)^(s_10(n)+1), and choose l(n)=1 or 1/log n. Define T(I)=sum_{n in I,(n,330)=1} w(n)l(n), F30(t)=sum_{n in I,(n,30)=1} w(n)l(n)e(nt). Put L0=1 for l=1 and L0=log X otherwise. Let beta=.84230667..., gamma=log10(2.198), eta=2beta-2gamma-1>0, as certified earlier.

## 1. General sufficient divisor-transfer criterion

Suppose a fixed arithmetic function f=1*g (Dirichlet convolution), with g possibly signed or complex, satisfies
 (a) sum_{d>=1}|g(d)|/d^theta < infinity for some 0<=theta<2beta-1;
 (b) for every epsilon>0, sum_{q|d}|g(d)|/d <<_epsilon q^(-1+epsilon) for all q.
Define A(q)=sum_{q|d,(d,30)=1}g(d)/d (absolutely convergent). Then for every fixed B>0,
 sum_{n in I,(n,30)=1} w(n)l(n) f(n)
 = -11 A(11) T(I) + O_{B,f}(X^beta/(L0 log^B X)).
If (11|d) in A(11) and (d,30)=1, its denominator is the original d, not a prime progression coefficient.

Proof. Truncate d<=sqrt X. On I, the error is bounded by O(X/L0 sum_{d>sqrt X}|g(d)|/d), since d<=10X for a nonzero divisor occurrence and the count of multiples is <=X/d+1<=11X/d. By (a) this is O(X^((1+theta)/2)/L0), a power smaller than X^beta/L0. Expand each divisor condition by additive orthogonality and group reduced q|d. The truncated coefficients satisfy (b). The digital rational shell bound (DIVISOR_TRANSFER.md) holds also for F30: expand 1_(n,30)=1 as a finite additive Fourier series, apply the uniform common-shift estimate, and use the same interval prefix decomposition for l=1 (or partial summation for l=1/log n). Thus for q in a shell [D,2D) up to sqrt X the absolute sum weighted by q^-1 is O(X^beta D^-eta/L0). Taking epsilon<eta/2 and summing shells with D>(log X)^C gives arbitrary logarithmic saving for sufficiently large C. For q<=polylog X the reduced denominators are coprime to30; adding the finite modulo-30 shifts yields coprime-to-10 core different from 11 unless q=11. Remove at most one initial digit factor, then use the earlier strengthened rational gap exp(-c m/log(q+2)) for long suffixes; shorter suffixes have smaller power by the uniform bound. Core 1 gives zero for every positive remaining product length. This proves negligible contribution of all q<=polylog X except q=11, including q=1. For q=11 replace the truncated coefficient by A(11) with error O(X^(-(1-theta)/2)); the uniform digital bound suffices. Finally sum_{r=1}^{10}F30(r/11)=11 sum_{n in I,(n,30)=1,11|n}w(n)l(n)-F30(0)=10 F30(0)-11 T(I), and F30(0) is negligible by the same gap. This proves the claimed formula. The criterion requires BOTH (a) and (b); absolute convergence alone would not justify the shell estimate.

## 2. Power-free numbers

For integer k>=2, let f_k(n)=1 if n has no prime kth-power divisor and 0 otherwise. Its convolution coefficient is g(d)=mu(r) if d=r^k, zero otherwise. Choose theta between 1/k and 2beta-1; then (a) holds since sum_r r^(-k theta)<infinity. If q contains a prime to exponent greater than k, its multiples have no nonzero g. Otherwise every nonzero g multiple has rad(q)|r; hence
 sum_{q|d}|g(d)|/d <= zeta(k)/rad(q)^k <= zeta(k)/q.
Thus (b) holds even with epsilon=0. Let C_k=prod_{p not dividing 30}(1-p^-k). Then
 A(11)= - C_k/(11^k-1).
Euler factors give the exact main term
 sum_{n in I,(n,30)=1} w(n)l(n) f_k(n)
 = 11 C_k/(11^k-1) T(I) + O_{k,B}(X^beta/(L0 log^B X)).
In particular, on arithmetic-density normalizing the power-free weight by (30/phi(30))/C_k, the entire leading signed contribution equals
 10/(11^k-1) * (33/8) T(I)
 up to the stated error. For k=2 the ratio to the normalized prime wheel is EXACTLY 1/12 in this asymptotic main term; for k=3 it is 1/133, for k=4 1/1464. This is not a ratio to the actual primes unless their separate conjecture is proved. The pointwise transfer applies uniformly across the nine leading blocks, not merely to a full-length averaged distribution. It remains meaningful even where the particular wheel value is small: the error is absolute on scale X^beta/L0.

The denominator mechanism is explicit: the normalized local Fourier coefficient at a nonzero reduced frequency with denominator 11 is -1/(11^k-1), whereas excluding all multiples of 11 gives -1/10. Other primes in the infinite product affect only the overall density, not this dominant normalized coefficient. Thus multiplicative nonlinear restrictions admit a full secondary term in this class, in contrast to the actual prime weight.

## 3. Why the criterion cannot be applied to primes

For the prime indicator p(n), the unique convolution coefficient g=mu*p satisfies g(p)=1 at every prime p (since p(1)=0). For Lambda, g=mu*Lambda has g(p)=log p. Consequently sum |g(d)|/d^theta diverges for every theta<=1, already over primes, by the divergence of sum_p 1/p. This falsifies condition (a), not merely a technical estimate. The prime weight requires cancellation in a non-absolutely-convergent divisor tail, or genuine joint signed information not captured by this class. Power-free transfer is an exact calibration and an alternative method with a demonstrable boundary, not a substitute for the original prime problem.

## 4. Audit

Finite independent tests enumerate actual power-free integers via prime power exclusion, compare with the Möbius divisor expansion and a direct independent factorization, and compare the normalized signed sum against its analytically predicted wheel coefficient for k=2,3,4. The finite errors are not used in the theorem. The Euler products are computed using a finite prime cutoff and an explicit tail bound. The existing additive near-maximal, rational-shell, and Type-I/II results are preserved. No independent peer review or formal kernel verification is claimed.