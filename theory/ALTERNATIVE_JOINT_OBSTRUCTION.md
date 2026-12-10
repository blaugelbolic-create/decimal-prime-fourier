# Joint information obstruction: progression tests plus cyclic averages

This strengthens ALTERNATIVE_TRANSFER_ROUTES.md. It is not a counterexample to the actual-prime conjecture. The specific statement is a consequence of the earlier rational shell and uniform digital Fourier estimates, with no RH/GRH. Independent peer review and priority remain open.

Use the same two independent Bernoulli sets S_+, S_- in I, with means b_z(n)(1+-delta w(n)), delta=X^(beta-1), z=max(11,floor(log log X)). Their cardinality, roughness, signed count discrepancy (3), and progression property (2) are unchanged.

Claim: the same sets can simultaneously satisfy a stronger cyclic shift mean-square bound than the true-prime averaged estimate:
  X^(-1) sum_h |sum_n w_h(n) (1_{S_+-}(n)-b_z(n))|^2
  << X^(2 beta)/(log X)^2 [ X^(2 beta-2) z^2 + X^(1-2 beta) (log X)^3 ].
Both bracketed terms decay polynomially (up to logarithmic factors). Yet at h=0 the normalized residual tends to +1 or -1, respectively.

Proof. Write r_+=delta w b_z+xi_+, r_-=-delta w b_z+xi_-, with independent mean-zero bounded random variables xi. For either sign, use the unnormalized DFT on the length X suffix block. The deterministic bias sequence v=delta w b_z obeys sum |v|^2<=delta^2 X z^2/(log X)^2, because b_z<=z/log X. The digital Fourier bound ||W||_infty<<X^beta gives by Parseval
 X^(-2) sum_k |W(k)|^2 |hat v(k)|^2
 <= C X^(2 beta-1) sum |v|^2
 <= C X^(2 beta)/(log X)^2 *delta^2 z^2.
For the noise, Hoeffding for real and imaginary parts and a union bound over the X grid frequencies show ||hat xi||_infty<<sqrt(X log X), with probability tending to one. This event can be intersected with the simultaneous progression event of the first note (their intersection still has probability tending to one). Since sum_k|W(k)|^2=X^2, the noise contribution to the cyclic mean square is O(X log X). Combining proves the bound, and the original signed discrepancy survives. It is possible to replace b_z by b_330 in this mean-square statement with an additional O_A(X^(2 beta)/log^A X) error for any fixed A: their difference is a finite rational wheel expansion with q<=P_z=log^O(1) X and no exceptional q. Every cyclic shift splits into two ordinary intervals, and the earlier strengthened rational gap applies uniformly to each interval after translating the phase and the slowly varying log weight. Thus even the shifted wheel comparison cannot distinguish the sets at the exceptional shift.

This precisely explains why averaging cannot be used to settle the pointwise prime conjecture without genuinely new input. The combined data include unsigned progression tests with arbitrary interval cuts up to X^.5002, roughness, prime-like cardinality, and the density-one cyclic transfer. Neither these data nor their combination forces the pointwise digit-sign secondary term for general sparse sets. The model does NOT reproduce the exact arithmetic progressions of actual primes at this scale. It does NOT rule out stronger prime-specific bilinear or signed progression estimates.

Local finite diagnostics (see verify_alternative_joint.py) sampled six pairs at X=10^4,10^5,10^6 and z=11,19. For z=19 and X=10^6, normalized residual at h=0 was +1.002604 and -0.949049; normalized cyclic RMS was .078258 and .071257. The seed was fixed before each test; no tuning. FFT computations are floating-point diagnostics. The probabilistic proof, not the finite sampling, proves asymptotic existence. Prior art: the classical sieve information obstruction in Friedlander-Iwaniec, Annals 148 (1998), arXiv:math/9811186, and Ford, On Bombieri's asymptotic sieve. No claim that the general methodology is new.
