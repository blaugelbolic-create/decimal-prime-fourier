# Cofactor Möbius filter: remove short composite cofactors exactly

This strengthens LARGE_FACTOR_TRANSFER.md. It is an unconditional theorem (using the previous centered digital divisor estimates and classical Mertens estimates) for a prime-specific filtered weight. It does NOT prove the full prime conjecture.

Let X=10^m, I=[aX,(a+1)X), w(n)=(-1)^(s_10(n)+1), T0=sum_{n in I,(n,330)=1}w(n), T1=sum_{n in I,(n,330)=1}w(n)/log n, W=(33/8)T1. Write beta=log10(cot(pi/22)), gamma=log10(2.198), beta-gamma>.5002. Choose fixed alpha>1/2, delta>0 with alpha+delta<beta-gamma, and R=(10X)^alpha, D=floor(X^delta). In the explicit safe example alpha=.50005 and delta=.0001, choose r=.5002, so RD<=X^r asymptotically. All such R are eventually smaller than X. Every n<=10X with P+(n)>R has a unique factorization n=p c with p=P+(n)>R prime and c<n/p<R. Define
 J(q)=sum_{n in I,(n,30)=1,P+(n)>R,q|c} w(n) log p/log n,
 M_R=sum_{p<=R,p not dividing 30} log p/(p-1).
Here q is a positive integer coprime to30; q<=D<R implies q|c iff q|n.

## 1. Simultaneous signed cofactor progression theorem

For every A>0,
 sum_{q<=D,(q,30)=1} |J(q)-J0(q)| <<_A X^beta/log^A X,          (1)
 where
 J0(q) = (11/10) log(11) T1/q,                              if 11 does not divide q,
 J0(q) = (11/q) [T1(log q+M_R)-T0],                        if 11 divides q.

Proof. Use the centered divisor estimate from VALUATION_PATTERN_TRANSFER.md, section 2. That proof works with tau_K for every fixed K, not just tau_2: the harmonic sum over d divisible by t is bounded by tau_K(t) (log(2X))^K/t, and tau_K(t)<<_epsilon t^epsilon. Select r with alpha+delta<r<beta-gamma and epsilon>0 sufficiently small. The rational-shell argument and arbitrary logarithmic saving are unchanged. In the proof below K=4 suffices.

With S_q(raw), S_q(weighted) the earlier signed sums over n divisible by q and coprime to30, the exact prime-factor identity gives
 J(q)=S_q(raw)-sum_{p<=R,p not dividing 30} sum_{j>=1} log p S_lcm(q,p^j)(weighted).
Since R^2>10X, all large factors are unique and have exponent one. Terms with p^j>10X vanish. For p^j<=R, lcm(q,p^j)<=DR<=X^r. For a fixed lcm l the number of ordered pairs (q,p^j) is at most tau_2(l)^2<=tau_4(l); this follows by assigning two exponent decompositions to a nonnegative 2x2 integer table with given row/column sums, or by the elementary prime-power inequality. The log p factor costs at most log(10X). Thus the weighted divisor error summed over q and prime powers is negligible to every logarithmic order. The raw S_q errors are covered by the same input.

For the actual omitted p^j>R, p<=R, hence j>=2, the sum of absolute contributions over q<=D is bounded by
 O(D X/log X * sum_{p^j>R,j>=2} log p/p^j)
 =O(D X R^-1/2 log X).
This is a power smaller than X^beta: 1+delta-alpha/2<beta, since delta<beta-gamma-alpha and gamma>.34, alpha>.5. The infinite model tail is bounded similarly, replacing X/log X by O(X^beta/log X); lcm(q,p^j)>=p^j. We may therefore replace every S by Q_l=-11T/l if 11|l and zero otherwise, with T=T0 or T1 according to its weight, and use the infinite j sum in the model.

If 11 does not divide q, Q_q(raw)=0 and only p=11 contributes, with lcm(q,11^j)=q 11^j. This yields the first formula. If 11 divides q, then every lcm contributes and
 sum_{j>=1} 1/lcm(q,p^j) = (v_p(q)+1/(p-1))/q,
 obtained by splitting j at v_p(q). Sum log p over p<=R (all divisors of q have primes<=R) to get (log q+M_R)/q. This proves the second formula and (1). The q=1 case is the previous large-factor aggregate. This is a signed theorem, not a positive distribution.

## 2. Pointwise transfer for a prime-specific Möbius filter

For c>=1 define m_D(c)=sum_{q|c,q<=D} mu(q).
Then for every fixed A>0,
 sum_{n in I,(n,30)=1,P+(n)>R} w(n) log(P+(n))/log n * m_D(n/P+(n))
 = W+O_A(X^beta/log^A X).                                    (2)

Proof: expand m_D and use (1), since |mu(q)|<=1 and all q|n are coprime to30. Put
 A(Z)=sum_{k<=Z,(k,330)=1} mu(k)/k,
 B(Z)=sum_{k<=Z,(k,330)=1} mu(k)log k/k.
The classical zero-free-region estimate for restricted Möbius sums implies A(Z)=O(exp(-c sqrt(log Z)) log^C Z), B(Z)=-(33/8)+O(exp(-c sqrt(log Z)) log^C Z), as already used in DIVISOR_TRANSFER.md. Since D=X^delta with fixed positive delta, all these errors beat every fixed inverse power of log X. In the 11-free branch of (1) the main sum is (11/10) log 11 T1 A(D), negligible. In the branch q divisible by 11, squarefree q=11k with (k,330)=1 and mu(11k)=-mu(k). Its sum is exactly
 [T0 - T1(M_R+log 11)] A(D/11) - T1 B(D/11).
The A term is negligible because M_R=O(log X), T0=O(X^beta), T1=O(X^beta/log X). The B term equals W up to arbitrary logarithmic saving. This proves (2). The sign of the log q term is important: it gives +W, not the earlier .6394 W aggregate.

## 3. What is actually removed from the prime conjecture

Every prime in I has c=1 and therefore m_D(c)=1 and log p/log n=1. For a composite with 1<c<=D, m_D(c)=sum_{q|c}mu(q)=0 exactly. More generally m_D(c)=0 if 1<rad(c)<=D. Thus the original prime conjecture is equivalent to the following *composite-only* signed remainder:
 sum_{R<p prime, dp in I, (d,30)=1, rad(d)>D}
   w(dp) log p/log(dp) * sum_{q|d,q<=D} mu(q)
 = o(X^beta/log X).                                          (3)
Here p is unique, d<=10X/R, and d>D. In particular p<10X/D, and no fixed cofactor contributes asymptotically. All short cofactors are canceled algebraically, not estimated by a numerical fit. The range is smaller than the unfiltered composite-only sum, but the coefficients are signed and no cancellation of (3) has been proved. A naive absolute-value bound is far too large. This is a genuine transfer for the filtered weight and an exact new reduction of the open prime problem, not a proof of (3), a solution of a parity problem, or a claim that the residual is easier in every respect.

The allowed exponent is any delta<beta-gamma-1/2=.0002789857... by choosing alpha>1/2 sufficiently close to 1/2. The safe numerical example delta=.0001 is tiny; this theorem does not remove a macroscopic fraction of the full exponent range. At finite scales one should use a deliberately larger diagnostic D to see the algebraic removal, and should not claim a finite test is in the asymptotic range.

Prior art: the exact Möbius identity and truncated sieve weights are classical; the zero-free-region sums are classical. This derivation uses the specific signed cofactor model (1), whose log q term reconstructs the earlier prime-wheel coefficient. No novelty for Möbius inversion or asymptotic sieves in general. Specific priority and independent review remain open; the whole prime problem remains open.
