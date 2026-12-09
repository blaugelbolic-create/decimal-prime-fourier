"""Numerical continuous arc integrals for the precise v0.2 F,G.
Integrate the finite trigonometric polynomial analytically via sinc kernels.
FFT is used only to compute coefficients; no sampled-arc approximation.
Floating point, not interval-certified. Full integral independently checked.
"""
import argparse, json, math, os, platform
import numpy as np

def smooth_step(t):
    out=np.zeros_like(t,dtype=float); out[t>=1]=1.
    z=(t>0)&(t<1); y=t[z]
    out[z]=1/(1+np.exp(np.clip(1/y-1/(1-y),-700,700)))
    return out

def mangoldt(N):
    p=np.ones(N,dtype=bool); p[:2]=False
    for k in range(2,math.isqrt(N-1)+1):
        if p[k]: p[k*k::k]=False
    g=np.zeros(N); pr=np.flatnonzero(p)
    g[pr]=np.log(pr)
    for k in pr[pr<=math.isqrt(N-1)]:
        k=int(k); t=k*k
        while t<N:
            g[t]=math.log(k);t*=k
    return p,g

def digital(X):
    w=np.ones(1,dtype=np.int8)
    while len(w)<X:
        w=(np.where(np.arange(10)%2==0,1,-1)[:,None]*w[None,:]).reshape(-1).astype(np.int8)
    return w

def mobius(Q):
    mu=[1]*(Q+1)
    for p in range(2,Q+1):
        if all(p%d for d in range(2,math.isqrt(p)+1)):
            for k in range(p,Q+1,p): mu[k]*=-1
            for k in range(p*p,Q+1,p*p):mu[k]=0
    return mu

def ramanujan_prefix(Q,D):
    # sum_{q<=Q} c_q(d), integer, including d=0
    mu=mobius(Q)
    M=np.cumsum([0]+mu[1:])
    out=np.zeros(D+1,dtype=np.int64)
    for k in range(1,Q+1):
        out[::k]+=k*int(M[Q//k])
    return out

def kernel(d,h,R):
    return 2*h*np.sinc(2*h*d)*R[np.abs(d)]

def verify_kernel():
    # Compare against direct integration of exponentials, and explicit fractions.
    for Q in (1,3,7,11,22):
        d=np.arange(-30,31);h=.4/Q**2;R=ramanujan_prefix(Q,30)
        refs=np.array([r/q for q in range(1,Q+1) for r in range(q) if math.gcd(r,q)==1])
        direct=2*h*np.sinc(2*h*d)*np.sum(np.exp(2j*np.pi*d[:,None]*refs),axis=1)
        assert np.max(abs(kernel(d,h,R)-direct))<1e-10
    # Polynomial with a known continuous integral on an arc:
    # f(theta)=2+3cos(2pi theta); integral on [-h,h]=4h+3sin(2pi h)/pi.
    h=.137; d=np.arange(-1,2)
    assert abs(np.array([1.5,2.,1.5])@kernel(d,h,ramanujan_prefix(1,1))-(4*h+3*math.sin(2*math.pi*h)/math.pi))<1e-12

def run(m):
    verify_kernel()
    X=10**m;N=11*X
    prime,lam=mangoldt(N)
    t=np.arange(N)/X
    psi=smooth_step(2*t-1)*smooth_step(11-t)
    g=lam*psi
    L=X+N-1; size=1<<(L-1).bit_length()
    rev=np.fft.rfft(g[::-1],n=size)
    w0=digital(X); beta=math.log10(1/math.tan(math.pi/22)); scale=X**beta/math.log(X)
    configs=[]
    for Q in (1,5,11,22,33,66,110,330):
        for U in (1,2,4,8,16):
            h=U/X
            if 2*h*Q*Q>=1:continue # strict sufficient disjointness
            R=ramanujan_prefix(Q,N)
            configs.append((Q,U,h,R))
    blocks=[]
    for a in range(1,10):
        lo=a*X;hi=lo+X;n=np.arange(lo,hi)
        w=w0*(1 if a%2 else -1); f=w/np.log(n)
        coeff=np.fft.irfft(np.fft.rfft(f,n=size)*rev,n=size)[:L]
        d=np.arange(L,dtype=np.int64)+lo-(N-1)
        direct=float(f@g[lo:hi]); c0=float(coeff[N-1-lo])
        assert abs(c0-direct)<1e-8*X
        actual=int(w@prime[lo:hi].astype(np.int64))
        wheel=float(f@((np.gcd(n,330)==1)*(33/8)))
        rows=[]
        for Q,U,h,R in configs:
            major=float(coeff@kernel(d,h,R))
            rows.append(dict(Q=Q,U=U,half_width=h,major=major,minor=direct-major,
                             major_minus_wheel=major-wheel,normalized_minor=(direct-major)/scale,
                             normalized_major_error=(major-wheel)/scale))
        blocks.append(dict(a=a,prime_signed=actual,prime_power_signed=direct-actual,full=direct,
                           wheel=wheel,scale=scale,coefficient_error=c0-direct,arcs=rows))
    return dict(m=m,X=X,method="continuous symmetric disjoint arcs via coefficient integration",
                caution="floating-point coefficient arithmetic; finite parameter arcs, not asymptotic theorem",
                environment=dict(python=platform.python_version(),numpy=np.__version__,commit=os.getenv("GITHUB_SHA","local")),blocks=blocks)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--digits",type=int,required=True,choices=(3,4,5))
    args=p.parse_args()
    print(json.dumps(run(args.digits),indent=2))
