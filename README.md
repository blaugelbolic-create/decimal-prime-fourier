# Decimal prime digit-sum Fourier analysis

Research by Oliver Tuma. Objective: prove or falsify a leading modulo-11 asymptotic for the signed decimal digit sum over primes.

The numerical model is not a theorem about primes. A bound for the full minor-arc integral is open. Do not equate finite tests, conditional bounds or fixed-wheel identities with that theorem.

## Research pipeline
* Exact wheel counts and CRT Fourier invariance, independent of prime data.
* Joint FFT diagnostics on nine leading-digit blocks; compare prime and wheel residuals with X^beta/log X.
* Record signed cancellation and absolute mass, dyadic frequency strata, nearest low-denominator rationals and top residual frequencies.
* Independently verify all direct and Fourier sums, Parseval and exact wheel counts at small lengths.

Run `python research/wheel.py` and `python research/joint.py --digits 5 --leading 1` with NumPy 2.2.6. CI runs a bounded matrix and stores JSON evidence. FFT diagnostics use an exact discrete identity up to floating point error; they are **not** continuous minor-arc estimates. The previous v0.2 and minor-arc archives remain separate upstream evidence until imported and audited.
