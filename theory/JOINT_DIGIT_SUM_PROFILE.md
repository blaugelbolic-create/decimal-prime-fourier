# Joint digit-sum distribution under the modulo-11 wheel

Scope: all six original decimal prime observations, with a new coefficient-level theorem for the wheel. The primary prime secondary-term conjecture remains open. This theorem concerns counts of integers, not counts of primes. No claim of priority before review of the literature on fixed digit sums.

## 1. Unified exact identities

Write S(n)=sum of decimal digits, A(n)=alternating sum starting with a plus on the units digit. Then n=S(n) mod 9, n=A(n) mod 11, S=A mod 2. Thus gcd(n,30)=1 iff the final digit is in {1,3,7,9} and 3 does not divide S. In particular S itself is prime iff it is an odd prime other than 3, apart from the isolated possibility S=2 (for primes 3 itself is an exception to the gcd condition). For primes p>3 the six digital roots are precisely the allowed residues, not necessarily exactly equally frequent. The fixed-wheel model and the actual prime counts are distinct.

For addition n+g, write each column relation x_i+y_i+c_i=z_i+10c_(i+1), with c_0=0 and append a sufficient leading zero. Summing gives S(n+g)-S(n)=S(g)-9 sum_i c_(i+1). This is exact for every g>=0, not just small gaps. The original observation of absolute difference 6 is an event in the joint distribution of gap sizes and carry counts, not a prime gap of size 6 in all cases. For S(n)=11 times the units digit d, the other digits must sum to 10d; hence 10d<=9(m-1). This explains why all 34 original cases under 10^4 end in 1. The endpoint-restricted independent-digit mean is mu_m=4.5m+1 (first digit mean 5, final unit mean 5); this is a control mean, not an exact prime mean.

## 2. Exact joint polynomial

Let m>=2, C_m(s) count m-digit integers with final digit coprime to 10 and digit sum s. B_m(s) counts the subset divisible by 11. Define the *normalized count difference*
 D_m(s) = (11/10)(C_m(s)-B_m(s))-C_m(s)=(C_m(s)-11 B_m(s))/10.
To obtain the corresponding 330-versus-30 wheel difference multiply by 1_{3 does not divide s}. The factor 11/10 normalizes the arithmetic density, not the empirical count; the latter differs by O(1) total counts from this normalization since the wheel is periodic modulo 330.

Set omega=e^(2 pi i/11), Q(z)=sum_{d=0}^9 z^d, L(z)=sum_{d=1}^9 z^d, U(z)=z+z^3+z^7+z^9. By decimal place value modulo 11 and root-of-unity orthogonality,
 10 D_m(s) = -[z^s] sum_{r=1}^{10} L(z omega^((-1)^(m-1) r)) U(z omega^r) prod_{j=1}^{m-2} Q(z omega^((-1)^j r)).
This is exact at every s, with no asymptotic approximation.

## 3. Global maximum of the pair product

On the unit circle, put R(x)=sin(5x)/sin(x/2), continuously at zero. Then Q(e^(ix))=e^(4.5ix)R(x). For d=||x/(2pi)||<=1/10, log|R(2pi d)| is strictly concave where nonzero: use the sine product formula or its logarithmic second derivative. If one of the two arguments of a pair Q(z omega^r)Q(z omega^(-r)) has circular distance >=1/10 from zero, its modulus is <=1/sin(pi/10), hence the product is <=10/sin(pi/10)<lambda^2. If both are in the central lobe, the shorter circular separation is ||2r/11||. Only separations 1/11 or 2/11 can occur there. By strict concavity and evenness, the largest product at fixed separation is attained at its midpoint. For separation 2/11 the upper bound is |Q(e(1/11))|^2=1. For separation 1/11 it is lambda^2, lambda=cot(pi/22), attained exactly at z=-1 and r=5,6. The midpoint is unique on the circle. All other r have a uniform strict spectral gap. Compactness gives a gap outside any fixed neighborhood of z=-1 for the two exceptional r as well.

## 4. Local coefficient theorem, including odd lengths

Let delta=pi/11, lambda=R(delta), and
 V0 = 25 csc^2(5 delta) - (1/4)csc^2(delta/2) = 13.1732674259... >0.
Define centered endpoint factors
 l(x)=sum_{d=1}^9 cos((d-5)x), u(x)=2 cos(2x)+2 cos(4x).
Set A=l(delta)u(delta)=16.9450305326...,
 B(x)=l(x-delta)u(x-delta)R(x+delta), B1=B'(0)=371.6428601374...,
 mu=4.5m+1, k=s-mu, and g_V(k)=(2pi V)^(-1/2) exp(-k^2/(2V)).

For even m, V=(m-2)V0,
 D_m(s)=(-1)^(s+1) (A/5) lambda^(m-2) g_V(k) + O(lambda^(m-2) m^(-3/2)).
For odd m, V=(m-3)V0,
 D_m(s)=(-1)^s (B1/5) lambda^(m-3) (k/V) g_V(k) + O(lambda^(m-3) m^(-2)).
The error bounds are uniform over integer s as m tends to infinity along the indicated parity. No relative error is asserted in the tails or at the zero of the odd profile.

Proof: extract the coefficient by Cauchy's formula on the unit circle and discard all nonmaximizing neighborhoods using section 3; endpoint factors are bounded. In the remaining arc write z=-exp(ix). The common central phase is exp(i mu x), the extraction phase is (-1)^s exp(-i s x). Each full pair has centered amplitude R(x-delta)R(x+delta), equal to lambda^2 at x=0. Its log is even analytic locally with second derivative -2 V0, so the pair product to the power (m-2)/2 (even) or (m-3)/2 (odd) is lambda^(m-2 or m-3) exp(-V x^2/2 + O(m x^4)). In the even case the sum of endpoint factors for r=5,6 is l(x+delta)u(x-delta)+l(x-delta)u(x+delta)=2A+O(x^2). In the odd case both endpoints occur at the same sign and one extra full digit at the opposite sign. The residual phases are exp(+-i 5.5 delta)=+-i, so the sum of factors is i(B(-x)-B(x))=-2i B1 x+O(x^3). Integrate after multiplying by -1/10. The integral of i x exp(-i kx) times the centered Gaussian is (k/V)g_V(k). For the error, restrict to |x|<=m^(-2/5); outside it local strict curvature or the fixed spectral gap gives an exponentially small relative contribution. On the restricted arc the error in replacing the pair by its Gaussian is bounded by O(m x^4) exp(-c m x^2). Integrating it against the even bounded amplitude costs O(m^(-3/2)); integrating against the odd O(|x|) amplitude costs O(m^(-2)). The respective amplitude Taylor errors have the same orders. These estimates are independent of k since the extraction phase has modulus one. Extending Gaussian integrals to the whole real axis is harmless. This proves both formulas.

The normal variance of an unrestricted independent decimal digit is 8.25, whereas this signed secondary profile has V0=13.173... per internal digit. It is not the ordinary central-limit distribution of prime digit sums. For odd lengths the zero leading term of the summed parity is a cancellation; individual digit sums still have a derivative-shaped correction. This is a more refined result than simply comparing the total odd/even proportions.

## 5. Consequences for two original statistics

For even m, let T_m be the change in signed odd-minus-even count on the arithmetic-density-normalized wheels. Summing the formula with weight (-1)^(s+1) and 3 not dividing s gives
 T_m=(2A/15) lambda^(m-2) + O(lambda^m / sqrt(m)),
since the Gaussian mass on 3 not dividing s tends to 2/3 (indeed with exponentially small lattice error); the O(m) uniform coefficient errors sum to O(lambda^m/sqrt(m)). For the change P_m in the count of integers with prime digit sum on the same wheels,
 P_m=(A/5)lambda^(m-2) sum_{s prime,s>3} g_V(s-mu) + O(lambda^m/sqrt(m)).
The possible s=2 term in the leading expression is exponentially small, absorbed in the error. This gives a precise common secondary profile for parity and prime-valued digit sums. It does NOT replace the Gaussian-weighted prime count by 1/log(mu): its window width is only order sqrt(m) and a pointwise short-interval prime asymptotic of that strength is not an available general theorem. In fact P_m=o(lambda^m): for each fixed product of small primes, all s prime except finitely many lie in its unit residues, whose Gaussian mass tends to phi(M)/M; send M to infinity after m. For odd m the sum of absolute individual changes is O(lambda^m/sqrt(m)), since sum_k |k|g_V(k)/V=O(1/sqrt(m)), and the accumulated error is O(lambda^m/m). This rigorously distinguishes the two length parities for the whole digit-sum profile.

## 6. Literature and remaining prime transfer

The exact roots-of-unity and Gaussian saddle method have classical antecedents. Mauduit--Sarkozy, On the arithmetic structure of the integers whose sum of digits is fixed (Acta Arith. 81, 1997), https://doi.org/10.4064/aa-81-2-145-173, and their fixed digit-sum residue-class asymptotics are especially relevant for priority. Drmota--Mauduit--Rivat, Primes with an average sum of digits (Compositio Math. 145, 2009), https://doi.org/10.1112/S0010437X08003898, gives asymptotic expansions for prime counts near the mean, but those ordinary distribution results do not directly resolve our exponentially smaller secondary signed profile. Harman, Primes whose sum of digits is prime and metric number theory (2012), https://doi.org/10.1112/blms/bds034, addresses prime-valued sums. Drmota--Stoll, Newman's phenomenon for generalized Thue-Morse sequences (Discrete Math. 2008), and Shevelev (2008), https://doi.org/10.1155/2008/908045, are relevant for the integrated parity effect. Gupta--Sridhar (2018), https://arxiv.org/abs/1812.11841, is the empirical prime-parity anomaly; Munim (2026), https://github.com/munimtechnologies/prime-digit-parity/blob/main/THEORY.md, studies even-base controls. The exact even/odd secondary coefficient formulas require independent comparison with the full earlier works before novelty is claimed.

The wheel theorem unifies the original observations but is not a prime-distribution theorem. Neither the old near-maximal-frequency theorem nor the current coefficient calculation estimates the entire prime minor-arc complement. No priority claim or publication-readiness claim.
