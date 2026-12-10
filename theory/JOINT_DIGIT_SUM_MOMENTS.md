# Exact moment cancellation under the modulo-11 wheel

Companion to JOINT_DIGIT_SUM_PROFILE.md (09f96c85b899a5644070466f906bbacdfe253630). This is an exact fixed-wheel result, not a prime-distribution theorem.

Let C_m(s), B_m(s), D_m(s)=(C_m(s)-11 B_m(s))/10 be as defined there. For each nonnegative integer k, let M_k(m)=sum_{3 does not divide s} s^k D_m(s). Then on each parity of m>=2, M_k(m) is a polynomial in m of degree at most k.

Proof: use the same root-of-unity product, with nonzero r mod 11, and pair the internal digits. The pair is Q(z omega^r)Q(z omega^(-r)), where Q(z)=sum_{d=0}^9 z^d and omega=e(1/11). At any z^3=1, neither denominator below vanishes, and
 Q(z omega^r) = (1-z omega^(-r))/(1-z omega^r),
 Q(z omega^(-r)) = (1-z omega^r)/(1-z omega^(-r)).
The pair product is EXACTLY 1. This follows from 10=1 mod 3 and 10=-1 mod 11. The number of paired internal digits is (m-2)/2 for even m and (m-3)/2 for odd m. The remaining endpoint and extra digit factors are fixed polynomials on each parity. Applying the operator (z d/dz)^k and evaluating at z^3=1 therefore produces a polynomial in the number of pairs of degree at most k (Taylor-expand the pair around its value 1 and use the binomial theorem). The filter 1_{3 does not divide s} equals 1-(1+e(s/3)+e(2s/3))/3. Taking the corresponding linear combination proves the claim without estimating any exponentially large terms. The coefficients are rational since M_k(m) is rational at integer m and polynomial interpolation is rational.

In particular, evaluating the k=0 and k=1 polynomials by the elementary digit recurrence (two values per parity suffice for k=1) gives
 M_0(m)=(-1)^m/5,
 M_1(m)=(9m+40)/10 for even m, (113-9m)/10 for odd m.
For k=2 the exact formulas are
 M_2(m)=-(6075m^2-37998m+49816)/40 for even m,
 M_2(m)=(6075m^2-58572m+133561)/40 for odd m.
The second moment here is a signed difference of counts, not a positive variance.

Thus every fixed ordinary digit-sum moment is changed by at most a polynomial in the digit length, despite an exponential signed parity effect for even lengths of order lambda^m and the local Gaussian secondary coefficient profile. For probability distributions normalized by the actual sizes of the two wheels, the change in each ordinary raw moment is O_k(m^k/10^m): arithmetic-density normalization changes the counts by only O(1), and the underlying individual moments are O(m^k). The conclusion uses no information about primes beyond the wheel definition. This directly links the original observations on mean, parity and prime-valued digit sums, and gives a falsification test for treating ordinary moments as a proxy for the parity anomaly.

The independent moment verifier uses a signed initial measure on residues (S mod 3,A mod 11) and updates raw moments by the integer binomial expansion, rather than storing a histogram of digit sums. A finite difference test checks the degree bound. This verifies the explicit moments at finite lengths; the root-of-unity proof establishes them for all lengths. Priority remains to be checked against the literature cited in JOINT_DIGIT_SUM_PROFILE.md.
