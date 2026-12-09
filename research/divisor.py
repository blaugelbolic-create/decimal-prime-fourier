"""Finite diagnostics for the truncated Moebius divisor transfer."""
import argparse, json, math, os, platform
import numpy as np

def mobius(R):
    mu=np.ones(R+1,dtype=np.int64);mu[0]=0
    prime=np.ones(R+1,dtype=bool);prime[:2]=False
    for p in range(2,R+1):
        if prime[p]:
            mu[p::p]*=-1
            if p*p<=R:
                mu[p*p::p*p]=0;prime[p*p::p]=False
    return mu

def prime_mask(N):
    p=np.ones(N,dtype=bool);p[:2]=False
    for k in range(2,math.isqrt(N-1)+1):
        if p[k]:p[k*k::k]=False
    return p

def digits(X):
    w=np.ones(1,dtype=np.int8)
    while len(w)<X:
        w=(np.where(np.arange(10)%2==0,1,-1)[:,None]*w[None,:]).reshape(-1).astype(np.int8)
    return w

def coeff(R,mu):
    C=np.zeros(R+1)
    for q in range(1,R+1):
        d=np.arange(q,R+1,q)
        C[q]=np.sum(mu[d]*np.log(R/d)/d)
    return C

def verify_identity(R):
    mu=mobius(R);C=coeff(R,mu)
    n=np.arange(1,1001);v=np.zeros(len(n))
    for d in range(1,R+1):v[d-1::d]+=mu[d]*math.log(R/d)
    b=np.zeros(len(n))
    for k in range(1,R+1):
        q=np.arange(k,R+1,k)
        b[k-1::k]+=k*np.sum(C[q]*mu[q//k])
    assert np.max(abs(v-b))<1e-10
    return float(np.max(abs(v-b)))

def run(m):
    X=10**m;N=10*X;prime=prime_mask(N);w0=digits(X)
    beta=math.log10(1/math.tan(math.pi/22));gamma=math.log10(2.198);eta=2*beta-2*gamma-1
    assert eta>0
    Rlist=sorted(set([max(2,int(X**theta)) for theta in (.2,.3,.4,.5,.5002)]))
    rows=[]
    for R in Rlist:
        mu=mobius(R);C=coeff(R,mu);tr=np.zeros(N)
        for d in range(1,R+1):tr[d::d]+=mu[d]*math.log(R/d)
        assert np.max(abs(tr[X:][prime[X:]]-math.log(R)))<1e-10
        for a in range(1,10):
            lo=a*X;hi=lo+X;n=np.arange(lo,hi);w=w0*(1 if a%2 else -1);f=w/np.log(n)
            pred=float(f@((np.gcd(n,330)==1)*(33/8)))
            value=float(f@tr[lo:hi]);pr=float(f@(tr[lo:hi]*prime[lo:hi]));co=value-pr
            scale=X**beta/math.log(X)
            by_divisor=sum(mu[d]*math.log(R/d)*float(f[(-lo)%d::d].sum()) for d in range(1,R+1))
            assert abs(by_divisor-value)<1e-8*X
            exceptional=0.
            for q in (11,22,55,110):
                if q>R:continue
                rs=np.bincount(n%q,weights=f,minlength=q)
                rsum=np.zeros(q,dtype=np.int64)
                for d in range(1,q+1):
                    if q%d==0:rsum[::d]+=d*mu[q//d]
                exceptional+=C[q]*float(rs@rsum)
            rows.append(dict(R=R,a=a,model=pred,truncated=value,prime_component=pr,composite_component=co,
                             actual_prime=int(w@prime[lo:hi].astype(np.int64)),
                             normalized_error=(value-pred)/scale,exceptional=exceptional,
                             normalized_nonexceptional=(value-exceptional)/scale,
                             independent_error=by_divisor-value))
    return dict(m=m,X=X,eta=eta,identity_error=verify_identity(100),rows=rows,
                environment=dict(commit=os.getenv('GITHUB_SHA','local'),python=platform.python_version(),numpy=np.__version__))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--digits',type=int,required=True,choices=(3,4,5,6));a=p.parse_args()
    print(json.dumps(run(a.digits),indent=2))
