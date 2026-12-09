"""Discrete joint spectrum and cancellation audit, not a circle-method proof."""
import argparse, json, math, os, platform
from fractions import Fraction
import numpy as np
from wheel import counts

def parity_array(N):
    w=np.ones(N,dtype=np.int8)
    for k in range(1,N):
        w[k]=w[k//10]*(1-2*(k%2))
    return w

def primes(N):
    p=np.ones(N,dtype=bool); p[:2]=False
    for k in range(2,math.isqrt(N-1)+1):
        if p[k]: p[k*k::k]=False
    return p

def run(m,a):
    X=10**m; lo=a*X; hi=lo+X
    n=np.arange(lo,hi,dtype=np.int64)
    w=parity_array(X)*(-1 if a%2==0 else 1)
    p=primes(hi)[lo:hi]
    wheel=(np.gcd(n,330)==1)
    exact=counts(m,a,330)
    assert int(np.count_nonzero(wheel&(w==-1)))==exact[0]
    assert int(np.count_nonzero(wheel&(w==1)))==exact[1]
    model=wheel.astype(float)*(33/8)/np.log(n)
    residual=p.astype(float)-model
    F=np.fft.rfft(w.astype(float))
    G=np.fft.rfft(p.astype(float))
    R=np.fft.rfft(residual)
    H=np.fft.rfft(model)
    # conjugate pairs and endpoints: rfft scalar products
    mult=np.full(F.size,2.); mult[0]=1
    if X%2==0: mult[-1]=1
    def spectral(Z): return mult*F*np.conj(Z)/X
    C=spectral(R); CP=spectral(G); CW=spectral(H)
    direct=float(w@residual); actual=int(w@p.astype(np.int64)); pred=float(w@model)
    tol=1e-8*X
    assert abs(C.real.sum()-direct)<tol
    assert abs(CP.real.sum()-actual)<tol
    assert abs(CW.real.sum()-pred)<tol
    assert abs(np.sum(mult*abs(F)**2)/X-X)<tol
    assert abs(np.sum(mult*abs(R)**2)/X-residual@residual)<tol
    assert abs(actual-pred-direct)<tol
    # Raw frequency grid k/X. No claim about full arcs between samples.
    k=np.arange(F.size)
    distance=np.abs(k/X-5/11)
    def row(mask):
        return dict(bins=int(mask.sum()),signed=float(C.real[mask].sum()),
                    absolute=float(abs(C[mask]).sum()),
                    prime_signed=float(CP.real[mask].sum()),
                    wheel_signed=float(CW.real[mask].sum()))
    strata=[]
    for exponent in (0.50,0.55,0.60,0.65,0.70,0.75,0.80,0.85,0.90):
        mask=abs(G)>X**exponent
        strata.append(dict(exponent=exponent,all=row(mask),outside_11_window=row(mask&(distance>20/X))))
    # leading nearest rational diagnostics, not Dirichlet arc certification
    top=[]
    for i in np.argsort(abs(C))[-30:][::-1]:
        i=int(i); q=Fraction(i,X).limit_denominator(max(2,math.isqrt(X)))
        top.append(dict(k=i,frequency=i/X,rational=str(q),distance=abs(i/X-float(q)),
                        digital=float(abs(F[i])),prime=float(abs(G[i])),residual=float(abs(R[i])),
                        signed=float(C[i].real),absolute=float(abs(C[i]))))
    beta=math.log10(1/math.tan(math.pi/22))
    scale=X**beta/math.log(X)
    return dict(m=m,a=a,X=X,prime_count=int(p.sum()),actual=actual,prediction=pred,
                discrepancy=direct,scale=scale,normalized_discrepancy=direct/scale,
                fft_error=float(C.real.sum()-direct),total=row(k>=0),strata=strata,top=top,
                environment=dict(python=platform.python_version(),numpy=np.__version__,commit=os.getenv("GITHUB_SHA","local")))
if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--digits",type=int,required=True,choices=range(2,7))
    parser.add_argument("--leading",type=int,required=True,choices=range(1,10))
    args=parser.parse_args()
    print(json.dumps(run(args.digits,args.leading),indent=2))
