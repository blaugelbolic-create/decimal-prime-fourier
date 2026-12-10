"""Verify the finite order-four identity symbolically in the formal log primes."""
import numpy as np, math, json
N=1000
primes=[p for p in range(2,N+1) if all(p%d for d in range(2,math.isqrt(p)+1))]
L=np.zeros((N+1,len(primes)),dtype=np.int64)
target=np.zeros_like(L);mu=np.ones(N+1,dtype=np.int64);mu[0]=0
for j,p in enumerate(primes):
    q=p
    while q<=N:
        L[q::q,j]+=1;target[q,j]=1;q*=p
    mu[p::p]*=-1
    if p*p<=N:mu[p*p::p*p]=0
z=1
while z**4<N:z+=1
mu[z+1:]=0
one=np.ones(N+1,dtype=np.int64);one[0]=0
def conv(a,b):
    out=np.zeros_like(b)
    for d in np.flatnonzero(a):
        if d:out[d::d]+=a[d]*b[1:N//d+1]
    return out
out=np.zeros_like(L)
for j in range(1,5):
    u=L.copy()
    for _ in range(j):u=conv(mu,u)
    for _ in range(j-1):u=conv(one,u)
    out+=(-1)**(j-1)*math.comb(4,j)*u
assert np.array_equal(out,target)
print(json.dumps(dict(N=N,formal_log_primes=len(primes),integer_coefficients=N*len(primes),z=z,result='PASS')))
