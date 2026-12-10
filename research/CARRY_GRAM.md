# Exact multiplication-carry correlations

For nonnegative integers d,e and decimal digits z_j of k processed least significant first, multiplication carries evolve as

 c'_d=floor((d z_j+c_d)/10), u_d=(d z_j+c_d) mod 10,

and similarly for e. The sign of the emitted digit pair is (-1)^(u_d+u_e). After all digits of k, multiply by (-1)^(s(c_d)+s(c_e)) to include the remaining digits. Track k mod 11 by adding (-1)^j z_j, and enforce gcd(k,10)=1 on the first digit. To count k<N, keep a comparison flag for the processed low digits: a higher unequal digit overrides the old comparison, and equality preserves it. At the end keep only '<'. Prefix subtraction gives any interval.

For the first j low digits with common value t in [0,10^j), the two carries are floor(dt/10^j), floor(et/10^j). As t increases, the pair can change at no more than d+e-2 internal breakpoints when d,e are positive. Thus at most d+e-1 possible pairs (use max(1,d+e) including zero). Including the 11 residues and three comparison states, at most 33 max(1,d+e) states occur per layer. Exact integer arithmetic gives the row correlation by residue in O((d+e) log N) state transitions up to absolute constants, not O(N). This is an algorithmic bound in terms of the multipliers, not in their bit lengths.

Let the raw signed weight be w(n)=-(-1)^s(n), and the raw periodic proxy v_r=110/(4|J|) sum_{n in J,(n,10)=1,n mod 11=r} w(n). On the intersection of the k-ranges with dk,ek in J, the exact centered Gram entry is sum_k [w(dk)-v_{dk mod 11}][w(ek)-v_{ek mod 11}]. Obtain it from the two-factor signed count, two single-factor counts, and the unsigned residue counts using the same automaton (a zero multiplier gives sign +1). All corrections are rational, no numerical quadrature. The implementation uses exact Fraction for them and checks against enumeration. This is the raw, not log-weighted version of the centered kernel; partial summation with smooth weights can use the exact raw correlation prefixes, but the high-order uniform bound remains open. Large common divisors and nearby multipliers are included deliberately as adversarial tests. Novelty of the carry technique has not been established.
