"""Exact identity/grouping audits and floating-point growing-resonance diagnostics."""
import itertools, json, math, os, argparse
import numpy as np
from fractions import Fraction

def identity(N):
    primes=[p for p in range(2,N+1) if all(p%d for d in range(2,math.isqrt(p)+1))]
    L=np.zeros((N+1,len(primes)),dtype=np.int64)
    target=np.zeros_like(L);mu=np.ones(N+1,dtype=np.int64);mu[0]=0
    for j,p in enumerate(primes):
        q=p
        while q<=N:
            L[q::q,j]+=1;target[q,j]=1;q*=p
        mu[p::p]*=-1
        if p*p<=N:mu[p*p::p*p]=0
    z=math.isqrt(N-1)+1;mu[z+1:]=0
    one=np.ones(N+1,dtype=np.int64);one[0]=0
    def conv(a,b):
        out=np.zeros_like(b)
        for d in np.flatnonzero(a):
            if d:out[d::d]+=a[d]*b[1:N//d+1]
        return out
    a=conv(mu,L);b=conv(mu,conv(mu,conv(one,L)))
    assert np.array_equal(2*a-b,target)
    return dict(N=N,formal_log_primes=len(primes),integer_coefficients=N*len(primes),z=z)

def grouping(S):
    count=typeI=balanced=0
    for a in range(S//2+1):
        for b in range(S//2+1):
            if a+b>S:continue
            for c in range(S-a-b+1):
                d=S-a-b-c;v=(a,b,c,d);count+=1
                if 3*max(v)>2*S:
                    assert max(v)==max(c,d)
                    assert 3*(S-max(v))<S
                    typeI+=1
                else:
                    assert any(S<=3*sum(v[i] for i in range(4) if mask>>i&1)<=2*S for mask in range(1,15))
                    balanced+=1
    assert count==typeI+balanced
    return dict(S=S,tuples=count,typeI=typeI,balanced=balanced)

def counts(l):
    a=[1]+[0]*10
    for _ in range(l):
        b=[0]*11
        for r,v in enumerate(a):
            for d in range(10):b[(10*r+d)%11]+=(-1)**d*v
        a=b
    return a

def resonance(m):
    # m up to 192: exact rational phases, floating-point trig, no giant arrays.
    h=max(1,math.isqrt(m)//2);T=10**h;Z=10**(m-2*h);Y=T*Z;L=11*T
    lam=1/math.tan(math.pi/22);beta=math.log10(lam)
    c=counts(m-2*h);cmax=max(map(abs,c))*11/Z
    # exact signed residue counts, independent of prime data
    assert sum(c)==0
    def phase(num,q):
        return complex(math.cos(2*math.pi*((num%q)/q)),math.sin(2*math.pi*((num%q)/q)))
    def poly(num,q,unit=False):
        z=phase(num,q)
        return abs(sum((-1)**d*z**d for d in ((1,3,7,9) if unit else range(10))))
    rows=[]
    for j in range(max(2,h+1),m//2+1):
        q=11*10**j;p=5*10**j+(-1)**j
        assert math.gcd(p,q)==1 and q%L==0 and L<q and q%100==0
        assert (p*10**j)%q in ((q//11)*5,(q//11)*6)
        num=p;raw=poly(num,q,True)/lam
        for i in range(1,m):
            num=num*10%q
            raw*=poly(num,q)/lam
        # normalized crude rigorous-order geometric bound (up to trig-independent constant)
        # |sum e(alpha n)| <= 1/(2||alpha||) <= q L, so no floating trig needed for proxy upper.
        proxy=T*cmax*q*L*L/(lam**m)
        assert raw>.1
        rows.append(dict(j=j,q=str(q),normalized_raw=raw,normalized_proxy_upper=proxy))
    return dict(m=m,h=h,frequencies=len(rows),min_raw=min(r["normalized_raw"] for r in rows),
                max_proxy_upper=max(r["normalized_proxy_upper"] for r in rows),rows=rows)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mode",choices=("identity","grouping","resonance"),required=True);a=p.parse_args()
    if a.mode=="identity":v=[identity(n) for n in (100,997,3000)]
    elif a.mode=="grouping":v=[grouping(n) for n in (29,60,120)]
    else:v=[resonance(n) for n in (12,24,48,96,192)]
    print(json.dumps(dict(mode=a.mode,commit=os.getenv("GITHUB_SHA","local"),results=v),indent=2))
