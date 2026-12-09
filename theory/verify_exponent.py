from fractions import Fraction as Q
# The pi enclosure is independently proved by the Machin identity check in
# research/fourier_l1_certificate.py. Use only its rational upper endpoint here.
x=Q(31415926545,10**10)/22
lower=(1-x*x/2)/(x-x**3/6+x**5/120)
ratio=lower/Q(2198,1000)
assert ratio**5000>10**2501
print("PASS: beta-gamma > 2501/5000 = 0.5002 by exact integer comparison")
