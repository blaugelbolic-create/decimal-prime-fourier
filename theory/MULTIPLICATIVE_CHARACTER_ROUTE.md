# Multiplicative character route and its exact limitation

This note is an independent alternative to additive arc control. Let X=10^m, m>=2, G=(Z/XZ)^*, t(x)=(-1)^s10(x) on representatives 0<=x<X. All transforms on G are unnormalized. We prove a uniform character bound with exponent kappa_M=1/2+(log_10 20)/4=.8252574989... < beta=log_10 cot(pi/22). The sole computer-assisted ingredient is an elementary two-step trigonometric inequality verified with rational fixed-point bounds in research/multiplicative_audit.py. It is not a claim about the full unshifted prime asymptotic.

## 1. Exact character support

The subgroup u_j=1+j X/10 (j mod 10) is additive in j under multiplication, since (X/10)^2 is divisible by X. For x in G, multiplication by u_j changes only the leading suffix digit, by j*x modulo 10; its parity changes by j since x is odd. Hence t(u_j x)=(-1)^j t(x). If W(chi)=sum_{x in G} t(x) conjugate(chi(x)) is nonzero, chi(u_j)=(-1)^j. In particular chi(1+X/2)=-1 and chi(1+X/5)=1. Under CRT the first element generates the kernel of reduction modulo 2^(m-1) on the 2-part, and the second generates the kernel of reduction modulo 5^(m-1) on the 5-part. Thus its primitive conductor must be 2^m 5^v with 0<=v<=m-1. This is a necessary, not sufficient, condition for nonzero coefficients.

## 2. Two-step inverse branch bound

Write H(t)=|sum_{d=0}^9 (-1)^d e(dt)|, e(t)=exp(2 pi i t), H_k(t)=prod_{i=0}^{k-1} H(10^i t). For y in [0,1] and b=0,...,4 define z_b=(y+b)/10 and the two-branch average B_b F(y)=(H(z_b)F(z_b)+H(z_b+1/2)F(z_b+1/2))/2. Let M(y)=max_b B_b 1(y). The verifier proves
 max_{y in [0,1], b} B_b M(y) <=20.
Details: H<=10 and H is 50 pi-Lipschitz by the centered expression H(t)=2|sum_{j=0}^4 cos((2j+1)pi(t-1/2))|. Thus M is 5 pi-Lipschitz, B_b M is 55 pi-Lipschitz. On the mesh i/10000 the script computes outward integer upper bounds for H at all required rational arguments; cosine is reduced by periodicity and reflection to [0,pi/2]. The degree-16 Taylor polynomial, coefficient rounding, rational pi enclosure (Machin identity), and fixed-point Horner evaluation give absolute cosine error <20000/10^9: scaled angle error <2, squared-angle error <8, every integer Horner intermediate <=2*10^9 (checked), and the accumulated recurrence error is bounded by 17.5 sum_{j=0}^7 2.468^j <16400 plus negligible Taylor remainder. Consequently H upper error is covered by adding 200000 in scale 10^9 before rounding upward to scale 10^6. All products used in the two-step bound fit signed int64. The grid maximum plus 55pi/(2*10000)<20 is checked with exact integers. The finite rational certificate, not the floating-point exploratory grid, supplies the continuum inequality.

For Q=2^k 5^v, 0<=v<=k, consider uniform grid average of H_k over a/Q, 0<=a<Q. Each of the first v iterations of t->10t on the grid loses a factor 10 and each target point has all ten inverse branches. Their H^2 average is exactly 10 by digit orthogonality, so averaging H costs at most sqrt(10) per step (or iterate positive operators). The remaining k-v iterations lose a factor 2 each. Every target has two inverse branches separated by 1/2, of the form z_b,z_b+1/2 for some b. Each two-step conditional average costs at most 20 by the inequality; an unpaired step costs at most 10. Consequently
 Q^(-1) sum_{a mod Q} H_k(a/Q) <= C (sqrt(10))^v (sqrt(20))^(k-v) <= C (sqrt(20))^k.
This argument includes all grid residues, not just units, and does not need the prior L1 certificate.

## 3. Character estimate by exact linearization

Set l=ceil(m/2), k=floor(m/2), X=10^l*10^k. Write x=r+10^l u, with r a unit modulo 10^l and 0<=u<10^k. Digit factorization gives t(x)=t(r)t(u). The subgroup 1+10^l u is additive in u because 2l>=m. For each character there is c mod 10^k such that chi(1+10^l u)=e(cu/10^k). This is the elementary linear case of the Postnikov character formula. A supported character has c odd from chi(1+X/2)=-1. Then
 |W(chi)| <= sum_{r units mod 10^l} H_k(c r^(-1)/10^k).
The frequencies are uniformly distributed among reduced residues modulo Q=10^k/gcd(c,10^k)=2^k5^v (inversion and reduction of units are surjective homomorphisms or bijections as appropriate; each fiber has equal size). Since Q/phi(Q)<=5/2, the preceding grid bound gives
 |W(chi)| <= C 10^l (sqrt(20))^k << X^kappa_M,
 kappa_M=1/2+(log_10 20)/4=.8252574989...
Odd m only changes the constant. Unsupported characters are zero. The exponent gap to beta is .0170491749...; even the exact inequalities kappa_M<.826 and beta>.84 suffice for a fixed positive saving. The former follows from 20^250<10^326; the latter from cot(pi/22)>139/20 and (139/20)^25>10^21, checked rationally by the Taylor bounds for sine and cosine at the rational upper bound for pi/22.

## 4. Consequences for actual prime data and limits

For a fixed leading digit a, p(x)=1_{aX+x prime}, b(x)=(33/8)1_{gcd(aX+x,330)=1}/log(aX+x), r=p-b, on G. For u in G define C(u)=sum_{x in G} t(ux mod X)r(x). Orthogonality on G and the character bound give
 (1/|G|) sum_u |C(u)|^2 = |G|^(-2) sum_chi |W(chi)|^2 |R(chi)|^2
 <= C X^(2 kappa_M) / |G| * sum_x |r(x)|^2
 << X^(2 kappa_M)/log X.
Here only the classical upper bound on the number of primes is used. It is a genuine power saving relative to X^(2 beta)/log^2 X. The same applies to p alone and b alone. Hence almost all multiplicative shifts have negligible digit parity at the secondary scale, unlike the additive shifts in ALTERNATIVE_TRANSFER_ROUTES.md, whose wheel retains a nonzero signal for a positive fraction. The unshifted u=1 is not controlled by an average; indeed the bound holds for every sparse subset with O(X/log X) elements and therefore also for the previous sparse countermodels. It cannot provide the missing pointwise prime-specific input.

The exact character identity for the unshifted correlation is C(1)=|G|^(-1) sum_chi W(chi) conjugate(R(chi)), with conjugation convention applied consistently. All summands outside the conductor family in section 1 vanish. This replaces additive frequency analysis by Dirichlet character sums over primes at high smooth conductors. The uniform digital character bound alone does not bound this signed sum; even a square-root bound for each prime character sum and Cauchy-Schwarz for W's L1 norm gives only order X up to logarithms. A weighted joint estimate remains open. This is not a resolution of the original transfer.

## 5. Prior art

Postnikov's linearization of characters to power-full moduli is classical (e.g. Computing Dirichlet character sums to a power-full modulus, J. Number Theory, https://www.sciencedirect.com/science/article/pii/S0022314X14000201). Mauduit-Rivat and Martin-Mauduit-Rivat use digital Fourier analysis in prime sums. Neither the general character transform nor the linearization is claimed new. The specialized conductor restriction and two-step exponent require a fuller priority review. The certificate is computer-assisted, not a Lean formalization; numerical character FFTs are independent finite diagnostics, not the proof.