"""Exact carry automaton for products and rational centered Gram entries."""
from collections import defaultdict
from fractions import Fraction
from math import gcd
import random,json,os,argparse

def sign(n):
    p=0
    while n: p^=n%10%2;n//=10
    return 1-2*p

def prefix(d,e,N):
    if N<=0:return [0]*11,0
    ds=list(map(int,str(N)[::-1])); st={(0,0,0,0):1}; peak=1
    for j,b in enumerate(ds):
        nxt=defaultdict(int); zrange=(1,3,7,9) if j==0 else range(10); sgn=1 if j%2==0 else -1
        for (c1,c2,r,cmp),v in st.items():
            if not v: continue
            for z in zrange:
                c1n,u=divmod(d*z+c1,10);c2n,t=divmod(e*z+c2,10)
                cmpn=(z>b)-(z<b) if z!=b else cmp
                nxt[c1n,c2n,(r+sgn*z)%11,cmpn]+=v*(1-2*((u+t)%2))
        st={k:v for k,v in nxt.items() if v};peak=max(peak,len(st))
        # Carries are floor(d*t/10^j), floor(e*t/10^j) for a common t.
        assert len({(c1,c2) for c1,c2,r,cmp in st})<=max(1,d+e)
    a=[0]*11
    for (c1,c2,r,cmp),v in st.items():
        if cmp<0:a[r]+=v*sign(c1)*sign(c2)
    return a,peak

def interval(d,e,L,U):
    a,p=prefix(d,e,U);b,q=prefix(d,e,L)
    return [u-v for u,v in zip(a,b)],max(p,q)

def brute(d,e,L,U):
    out=[0]*11
    for k in range(L,U):
        if gcd(k,10)==1:out[k%11]+=sign(d*k)*sign(e*k)
    return out

def proxy(lo,hi):
    s,_=interval(1,0,lo,hi)
    return [-Fraction(110*x,4*(hi-lo)) for x in s]

def centered(d,e,L,U,v):
    c,p=interval(d,e,L,U); a,p1=interval(d,0,L,U); b,p2=interval(e,0,L,U); n,p3=interval(0,0,L,U)
    z=sum(Fraction(c[r])+a[r]*v[e*r%11]+b[r]*v[d*r%11]+n[r]*v[d*r%11]*v[e*r%11] for r in range(11))
    return z,sum(c),sum(n),max(p,p1,p2,p3)

def check():
    rng=random.Random(31011); peak=0
    for i in range(120):
        d=rng.randrange(1,60);e=rng.randrange(0,60);L=rng.randrange(0,1500);U=L+rng.randrange(1,1500)
        z,p=interval(d,e,L,U); assert z==brute(d,e,L,U);peak=max(peak,p)
    for i in range(24):
        d=rng.choice([x for x in range(11,60) if gcd(x,10)==1])
        e=rng.choice([x for x in range(11,60) if gcd(x,10)==1])
        lo=1000;hi=10000;L=max((lo+d-1)//d,(lo+e-1)//e);U=min((hi+d-1)//d,(hi+e-1)//e)
        if U<=L:continue
        v=proxy(lo,hi); z,_,_,_=centered(d,e,L,U,v)
        b=sum((-sign(d*k)-v[d*k%11])*(-sign(e*k)-v[e*k%11]) for k in range(L,U) if gcd(k,10)==1)
        assert z==b
    return peak

def run(m):
    X=10**m;D=round(X**.33);v=proxy(X,2*X);rows=[]
    # Also test highly non-generic proportional rows with a large gcd.
    g=max(1,D//7)
    while gcd(g,10)>1:g+=1
    for d,e in [(D+1,D+3),(D+1,D+11),(D+1,D+21),(7*g,9*g),(3*g,7*g)]:
        while gcd(d,10)>1:d+=1
        while gcd(e,10)>1 or d==e:e+=1
        L=max((X+d-1)//d,(X+e-1)//e);U=min((2*X+d-1)//d,(2*X+e-1)//e)
        if U<=L:continue
        z,c,n,p=centered(d,e,L,U,v)
        rows.append(dict(m=m,d=d,e=e,gcd=gcd(d,e),L=L,U=U,correlation=c,
                         centered_numerator=z.numerator,centered_denominator=z.denominator,
                         count=n,raw_rate=c/n,centered_rate=float(z/n),peak=p))
    return rows
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--digits',type=int,required=True,choices=(5,7,9,10))
    a=p.parse_args();peak=check()
    print(json.dumps(dict(commit=os.getenv('GITHUB_SHA','local'),raw_checks=120,centered_checks_attempted=24,peak_small=peak,rows=run(a.digits)),indent=2))
