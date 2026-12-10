# Logarithmic large-prime-factor transfer and composite compensation

Status: deduction from the certified digital L1 bound and the centered divisor estimate in VALUATION_PATTERN_TRANSFER.md, section 2. This theorem concerns actual prime factors, including actual primes and actual composites. It is not the conjectured unshifted prime transfer. No RH or GRH. Independent review and priority are open.

## 1. Definitions

Let X=10^m, I=[aX,(a+1)X), 1<=a<=9, w(n)=(-1)^(s_10(n)+1), beta=log10(cot(pi/22)), gamma=log10(2.198), beta-gamma>.5002. Write
 T0=sum_{n in I,(n,330)=1} w(n),
 T1=sum_{n in I,(n,330)=1} w(n)/log n,
 W=(33/8)T1.
For the following proofs take r=.5002, alpha=.5001 and R=(10X)^alpha. Asymptotically R< X^r, R^2>10X, and every n in I has at most one prime p>R, of multiplicity one. More generally any fixed 1/2<alpha<beta-gamma is admissible with alpha<r<beta-gamma. The choice of 10X in R removes finite ambiguity near the square-root boundary. P+(n) denotes the largest prime divisor. Define
 L_R(n)=1_{P+(n)>R} log(P+(n))/log n.
For all sufficiently large X, R<X, so L_R(p)=1 on every prime in I.

The input, for l=1 or 1/log n, is
 sum_{d<=X^r,(d,30)=1} tau_2(d) |S_d-Q_d| <<_{r,B} X^beta/(L0 log^B X),
 where S_d=sum_{n in I,(n,30)=1,d|n} w(n) l(n), Q_d=-11 T/d if 11|d, zero otherwise, T=T0 or T1, L0=1 or log X. In particular S_1 is negligible. The previously proved uniform digital bound gives |T0|<<X^beta, |T1|<<X^beta/log X.

## 2. Unconditional large-prime-factor theorem

For every fixed B>0,
 J_R := sum_{n in I,(n,30)=1} w(n) L_R(n)
      = (11/10) log(11) T1 + O_B(X^beta/log^B X).                (1)

Proof. From log n=sum_{p^j|n}log p,
 J_R=S_1(raw)-sum_{p<=R,p not dividing 30} sum_{j>=1} log p S_(p^j)(weighted),
 where the powers with n in I are counted and the weighted S is for l=1/log n. All p>R occur to exponent one and at most one such p occurs. Truncate the inner sum at p^j<=R. By the input, replacing all these S by Q costs at most log(10X) times the centered divisor error for weighted l, hence saves every log power. Only p=11 contributes, and sum_{j>=1}11^-j=1/10.

For the omitted prime powers with p<=R,p^j>R we necessarily have j>=2. For t>=2 the number of powers p^j<=t with j>=2 counted with multiplicity is O(sqrt(t) log(2t)); weighting by log p costs O(log t). Partial summation yields
 sum_{p^j>R,j>=2} log p/p^j << R^-1/2 log^2(2R).
The count of multiples d in I is <=11X/d for d<=10X, zero otherwise; dividing by log n costs O(1/log X). Thus their total absolute contribution is O(X R^-1/2 log X)=O(X^(1-alpha/2) log X), a power smaller than X^beta since beta>.84 and alpha>1/2. The corresponding omitted model tail at p=11 is also negligible. This proves (1).

In terms of the conjectured prime wheel W,
 J_R = c_* W + O_B(X^beta/log^B X),
 c_*=(4/15) log(11)=.6394387394... .

Separate actual primes and composites exactly:
 J_R = D_prime + K_R,
 D_prime=sum_{p in I} w(p),
 K_R=sum_{n in I composite,(n,30)=1,P+(n)>R} w(n) log(P+(n))/log n.
Equivalently, writing n=d p, p>R prime, 2<=d<=10X/R, (d,30)=1,
 K_R=sum_{d} sum_{p>R,dp in I} w(dp) log p/log(dp).
This parametrization is unique because R^2>10X. Hence the original prime conjecture D_prime=W+o(X^beta/log X) is equivalent to
 K_R=(c_*-1)W+o(X^beta/log X).                                  (2)
In particular the weighted composite term is not predicted to be zero: it must carry -0.3605612606... times the signed wheel main term. This is an exact equivalence given (1), not a proof of (2). The explicit aggregate theorem (1) is the new result, not the mere reformulation of the open problem. For a block in which W is small the relation is an absolute error statement, not a relative ratio.

## 3. Joint measure on small prime factors and the large-factor aggregate

For y>=11 let U_y(n)=1_{p does not divide n for all p<=y}, P_y=product of p<=y with p not dividing 30, and C_y=product_{p<=y,p not dividing 330}(1-1/p). Allow y to grow subject to P_y R<=X^r. This is true uniformly for 11<=y<=c log X with sufficiently small fixed c>0, by the elementary Chebyshev bound log P_y<<y and the strict gap r-alpha; it includes every fixed y for sufficiently large X. It is NOT the larger range y<=log^3.17 X of the previous valuation theorem.

Define a signed measure on the actual prime factors by
 M_y(p)=sum_{n in I} w(n) U_y(n) v_p(n) log p/log n.
For p<=y it vanishes exactly. For every fixed B,
 sum_{y<p<=R} |M_y(p)-C_y T1 log p/(p-1)|
 <<_B X^beta/log^B X.                                          (3)
Indeed expand U_y within (n,30)=1 by inclusion-exclusion over d|P_y. For p>y and p^j<=R, the condition d p^j|n has d p^j<=X^r and uniquely determines d, p, j, since d is squarefree with all primes<=y and p>y. Thus all weighted centered divisor errors can be summed once, with factor <=log(10X). On the model side,
 sum_{d|P_y} mu(d) Q_(d p^j)
 = (-11 T1/p^j) sum_{d|P_y,11|d} mu(d)/d = C_y T1/p^j.
The omitted prime powers contribute at most the same absolute tail as section 2, using U_y<=1 and no inclusion-exclusion expansion for that tail. The model tail is smaller as well. This proves (3). It controls simultaneously all bounded tests of the factor p in this range, not just its number.

The aggregate above R is then
 J_(y,R):=sum_n w(n) U_y(n) L_R(n)
 = C_y [T0 - T1 sum_{y<p<=R} log p/(p-1)] + O_B(X^beta/log^B X). (4)
Here the exact total mass sum_p M_y(p)=sum_n w(n)U_y(n) equals C_y T0 up to arbitrary logarithmic saving by the centered divisor theorem and the inclusion-exclusion over d|P_y (or prior valuation transfer). The same log-weighted relation gives the predicted coefficient for individual prime factors. By classical Mertens estimates, sum_{y<p<=R}log p/(p-1)=log R-log y+O(1) uniformly in y>=11, and by partial summation using the uniform digital prefix bound T1=T0/log X+O(X^beta/log^2 X). Thus (4) also gives
 J_(y,R) = C_y(1-alpha)T0+O(C_y X^beta(1+log y)/log X)+O_B(X^beta/log^B X).
The signed large-factor aggregate after excluding 11 can therefore be much larger than the unconditioned aggregate (1). The small-prime conditioning removes the compensating mass of multiples of 11. This distinction must be respected: one cannot use the unconditioned constant c_* for the rough set.

For primes, U_y(p)=1 for p in I for large X. Therefore the rough composite term K_(y,R)=J_(y,R)-D_prime has predicted main term (4) minus W if the prime conjecture is true. Formula (3) and (4) alone do not control the atom at cofactor d=1. The underlying use of log n=1*Lambda is classical; the specific signed pointwise estimates follow from our earlier digital input. No claim that log-size-biased factor sampling or Buchstab decompositions are new.

## 4. Audit design and prior art

Finite checks in research/large_factor_transfer.py use an independent sieve for largest prime factors and multiplicity Omega, and reconstruct the log-factor sums by enumerating actual prime powers. Each n is checked for the identity sum_{p^j|n}log p=log n and for the relation between the large factor and its cofactor. All primes, semiprimes and higher-Omega composites are reported separately, including the sign of their contributions. Finite R is ceil((10X)^alpha); for feasible X the strict asymptotic condition P_y R<=X^r is not satisfied for the tested y. These are diagnostics of the exact identities and main-term predictions, not verification of the asymptotic constants at those finite cutoffs. The original prime conjecture and the sharper composite statement (2) remain open.

Relevant prior art: Fouvry and Mauduit, Sommes des chiffres et nombres presque premiers (1996); Mauduit and Rivat, Sur un problème de Gelfond (Annals 171, 2010), https://annals.math.princeton.edu/2010/171-3/p04; Florian Luca, Arithmetic properties of positive integers with fixed digit sum (Rev. Mat. Iberoam., 2006), https://ems.press/journals/rmi/articles/4852, addresses ordinary prime-factor properties of fixed digit sums; Shevelev, Generalized Newman Phenomena and Digit Conjectures on Primes (2008), DOI 10.1155/2008/908045. Amri, Mkaouar and Wannes, Digital functions and sums involving the largest prime factor of an integer (Acta Math. Hungar. 149, 2016, 396–412), DOI 10.1007/s10474-016-0580-7, treats digital constraints on P+(n) itself rather than the signed digit function of n used here (abstract checked; full text not obtained). The exact coefficient c_* and signed log-factor measure have not been compared exhaustively with all earlier literature. No priority claim, external referee or proof-assistant verification.
