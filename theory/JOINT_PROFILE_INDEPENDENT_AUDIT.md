# Independent audit of the joint coefficient and moment theorems

Scope: fixed modular wheels, not primes. This note audits JOINT_DIGIT_SUM_PROFILE.md and JOINT_DIGIT_SUM_MOMENTS.md. The earlier conditional route to the actual prime secondary term remains open.

Define J_m(z)=sum_s D_m(s) z^s, with D_m=(C_m-11B_m)/10 before the mod-3 filter, exactly as in the profile note. Set T_m=sum_{3∤s} (-1)^(s+1) D_m(s), P_m=sum_{s prime, 3∤s} D_m(s). The raw count difference is density-normalized, not the difference of two probability measures.

## 1. Audit of the local profiles and moments

The root-of-unity product, central-lobe maximum and saddle expansion were reconstructed. At z=-exp(ix), the two dominant pairs are r=5,6. The even endpoint combination is 2A+O(x^2); the odd endpoint combination is -2i B1 x+O(x^3). With the extraction phase exp(-i(s-mu)x), multiplication by -1/10 gives the signs in the original formulas. Independent double-precision recomputation: A=16.945030532568413, B1=371.64286013740815, V0=13.17326742592557. The log-pair expansion error O(m x^4) integrated against the Gaussian gives the claimed absolute errors O(lambda^(m-2)m^(-3/2)) and O(lambda^(m-3)m^(-2)); uniform in s because the coefficient extraction phase has modulus one. These are not relative estimates in the tails. The moment argument at z^3=1 is exact: each internal pair equals one, hence every fixed derivative gives a polynomial in the number of pairs. Independent residue DP checked all three explicit moment formulas, including the formerly untested explicit second moment, at 105 lengths up to 513. Direct enumeration independently checked lengths 2 through 5.

## 2. Exact symmetry and sharp parity scales

Map the first and last digits d to 10-d (these preserve the permitted endpoint sets) and internal digits to 9-d. This involution maps S to 9m+2-S and A to -A for even m or 11-A for odd m. Thus D_m(s)=D_m(9m+2-s). For odd m the unrestricted signed parity difference is exactly zero: J_m(-1)=0. The filter 3∤s breaks this cancellation in general; it must not be dropped.

Let z=exp(i pi/3), omega=exp(2 pi i/11), c_r=cos(2 pi r/11). The filter gives exactly
 T_m=-(2/3)J_m(-1)+(2/3) Re J_m(z).
For z^3=-1, z^10=-z and
 Q(z omega^r)Q(z omega^(-r))=(z+z^(-1)+2 c_r)/(z+z^(-1)-2 c_r).
At z=-1 this equals a_r=(1-c_r)/(1+c_r)=tan^2(pi r/11).
At z=exp(i pi/3) it equals b_r=(1+2c_r)/(1-2c_r).
The r and 11-r terms pair. The five b_r have distinct real values; |b_r| is maximized at r=2. Indeed c_1>4/5, 2/5<c_2<1/2, c_3,c_4,c_5<0, so |b_1|<13/3, b_2>9, and the remaining magnitudes are <=1. These elementary cosine inequalities follow from monotonicity and Taylor bounds, e.g. alternating cosine series on [0,pi/2]. Define rho=sqrt(b_2)=3.289746032988543... . Among the a_r except a_5 the maximum is a_4=tan^2(4 pi/11)<9 (since 4pi/11<arctan 3; alternatively use cos(3pi/22)>0 and sin(3pi/22)>1/sqrt(10) from elementary Taylor bounds). Thus their square-root growth is smaller than rho.

For even m, the r=5,6 term of J_m(-1) is exactly -(A/5)lambda^(m-2). All other terms have growth at most rho^m, giving
 T_m=(2A/15)lambda^(m-2)+O(rho^m).
For odd m, the first term of T_m vanishes exactly. The second is a sum of five exponentials:
 T_m=sum_{r=1}^5 b_r^((m-3)/2) B_r,
 B_r=-(1/15) Re[L(z omega^r)U(z omega^r)Q(z omega^(-r))+
                      L(z omega^(-r))U(z omega^(-r))Q(z omega^r)].
The B_r are Galois conjugate under automorphisms fixing z and permuting omega. In particular B_2 cannot be zero unless all vanish; T_3=-18/10 by direct enumeration. Consequently T_m~B_2 rho^(m-3) on odd lengths, with B_2 approximately -1.5856874611 (floating-point value, not used to prove nonvanishing). More precisely the error is O((sqrt(13/3))^(m-3)). The odd case therefore has an exponentially smaller scale than the even case despite its nonzero local derivative profile.

An exact recurrence is another independent way to audit the sharp scale. The numbers x_r=2cos(2pi r/11) are roots of p(x)=x^5+x^4-4x^3-3x^2+3x+1, from the cyclotomic identity. Substituting x=(y-1)/(y+1) gives the characteristic polynomial
 B(y)=y^5-7y^4-42y^3+6y^2+9y+1
for the b_r. Substituting x=2(1-y)/(1+y) gives
 A(y)=y^5-55y^4+330y^3-462y^2+165y-11
for the a_r. Thus the odd sequence T_(2k+1), k>=1, is annihilated by B in the forward shift k->k+1, and the even sequence T_(2k), k>=1, by A*B. The initial 10T_m for odd m=3,5,7,9,11,13 are -18,-166,-1878,-20018,-217850,-2352926. The initial even values for m=2,4,6,8,10,12 are 18,1038,52150,2549066,123623898,5983736390. The independent residue DP verified 44 odd and 40 even recurrence instances.

## 3. Stronger consequence for prime-valued digit sums (integer wheels only)

Use the already proved even local profile with mu=4.5m+1, V=(m-2)V0. For even m,
 P_m/lambda^(m-2)=(A/5) sum_{s prime,s>3} g_V(s-mu)+O(m^(-1/2)).
By Brun-Titchmarsh at modulus 1, each interval of length comparable to sqrt(m) contains O(sqrt(m)/log m) primes. Partition the real line into such intervals to either side of mu. The Gaussian weights decay by exp(-c j^2) at interval distance j. Therefore P_m=O(lambda^m/log m) uniformly along even m. This improves the previously proved little-o bound, but does not assert a positive lower bound at every length.

There is also an unconditional averaged asymptotic, requiring only the ordinary prime number theorem for the small numbers s:
 (1/K) sum_{k=K}^{2K} P_(2k)/lambda^(2k-2) ~ A/(5 log K).
To prove it, interchange the finite/absolutely convergent nonnegative Gaussian and prime sums. For s in [9K+1+K^(3/5),18K+1-K^(3/5)], let k0=(s-1)/9. Terms with |k-k0|>K^(3/5)/10 are exponentially small. Within this window V=(2k-2)V0 can be replaced by (2k0-2)V0 with relative o(1) error uniformly: the relative variance change is O(K^(-2/5)), and the exponent changes by O(K^(-1/5)). The full sum over the integer k lattice is (1+o(1))/9 by Gaussian Riemann summation (mesh 9/sqrt(V)). Each boundary strip of width O(K^(3/5)) contributes O(K^(3/5)) in aggregate because each individual Gaussian sum is bounded, and the remaining exterior tails are negligible by summing Gaussian tails. The prime number theorem counts (9+o(1))K/log K primes in the interior. Divide by K and add the averaged O(K^(-1/2)) local error. This gives the stated result. No prime theorem for individual intervals of width sqrt(m) is assumed. The primes in this proof are the candidate digit sums s, not the original m-digit primes. This averaging theorem does not prove a signed secondary term for actual primes.

## 4. Literature, status and reproduction

Mauduit-Sarkozy (1997) DOI 10.4064/aa-81-2-145-173, section 4, already uses generating polynomials and residue-character coefficient extraction. Mauduit-Pomerance-Sarkozy (2005), On the distribution in residue classes of integers with a fixed sum of digits, extends fixed-sum residue distribution; Fouvry-Mauduit (2005) and Drmota-Mauduit-Rivat (2009), DOI 10.1112/S0010437X08003898, treat average digit sums. Shevelev (2007), arXiv:0710.3177, and generalized Newman phenomena are direct prior art for the integrated parity effect; Harman's Counting Primes whose Sum of Digits is Prime (JIS 15, 2012, Article 12.2.2) is distinct from his metric-number-theory paper and explicitly identifies short-interval prime distribution as an obstruction to pointwise counting. This audit establishes no priority claim for the new specialized formulas.

Independent local audit of 105 lengths (2..100,128,129,256,257,512,513): 315 explicit moment checks, 52 odd zero checks, 44 odd recurrence checks, 40 even recurrence checks, and 4 full direct-enumeration cross-checks, all passed. See research/verify_profile_audit.py. The new analytic consequences are not formally verified or externally reviewed. The earlier full prime transfer remains open; earlier numerical enumeration is not repeated in this audit.
