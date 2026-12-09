# Continuous arc integration (finite diagnostic)

Let f_n = w(n)/log n on I and zero elsewhere, g_n = Lambda(n) psi(n/X), where psi is smooth, compactly supported in [1/2,11], and equals one on [1,10]. Define c_d = sum_{n-j=d} f_n g_j. Then F conjugate(G) = sum_d c_d e(d alpha).

For disjoint arcs of common half-width h centered on all reduced fractions with denominator q<=Q, the exact identity is

 integral_major F conjugate(G) = sum_d c_d 2h sinc(2hd) sum_{q<=Q} c_q(d),

where sinc(t)=sin(pi t)/(pi t), and c_q(d) is the Ramanujan sum. The integer kernel is computed by
sum_{q<=Q} c_q(d) = sum_{k<=Q,k|d} k M(floor(Q/k)),
with M the summatory Moebius function. The full integral is c_0. Subtraction gives the continuous minor-arc integral, with no error from discretizing the arc boundaries.

The computation uses FFT convolution for c_d and floating point for the analytic kernel, so this is not interval arithmetic certification. It tests many feasible finite Q,U, h=U/X without fitting to primes, and does not claim that these finite parameters realize the asymptotic major arcs. The precise asymptotic theorem and the joint large-value bound remain open. The earlier FFT of prime indicators is a different diagnostic.
