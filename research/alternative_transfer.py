"""Cyclic prime residual and sparse progression-countermodel diagnostics."""
import argparse, json, math, os, platform
import numpy as np

def digits(X):
    w=np.ones(1,dtype=np.int8)
    while w.size<X:
        w=(np.array([1,-1]*5,dtype=np.int8)[:,None]*w[None,:]).ravel()
    return w

def primes(N):
    p=np.ones(N,dtype=bool);p[:2]=False
    for d in range(2,math.isqrt(N-1)+1):
        if p[d]:p[d*d::d]=False
    return p

def wheel(n,ps):
    ok=np.ones(len(n),dtype=bool)
    for p in ps:ok &= n%p!=0
    return ok*(math.prod(p/(p-1) for p in ps)/np.log(n))

def cyclic(m):
    X=10**m;beta=math.log10(1/math.tan(math.pi/22));scale=X**beta/math.log(X)
    p=primes(10*X);w0=digits(X);W0=np.fft.fft(w0);rows=[]
    rng=np.random.default_rng(1100330+m)
    for a in range(1,10):
        n=np.arange(a*X,(a+1)*X);w=w0*(1 if a%2 else -1);W=W0*(1 if a%2 else -1)
        b=wheel(n,(2,3,5,11));actual=p[n].astype(np.int64);r=actual-b
        R=np.fft.fft(r);B=np.fft.fft(b)
        C=np.fft.ifft(W*np.conj(R)).real;M=np.fft.ifft(W*np.conj(B)).real
        var=float(C@C/X);four=float(np.sum(abs(W*R)**2)/X**2)
        assert abs(var-four)<1e-8*max(1,var)
        assert abs(float(M@M/X)-float(np.sum(abs(W*B)**2)/X**2))<1e-8*max(1,float(M@M/X))
        shifts=sorted(set([0,X//2,X-1,1]+rng.integers(0,X,16).tolist()))
        for h in shifts:
            wh=np.roll(w,-h)
            assert abs(float(wh@r)-C[h])<1e-8*X
            assert abs(float(wh@b)-M[h])<1e-8*X
        assert abs(C[0]+C[X//2])<1e-8*X
        k=round(5*X/11)
        bands=[]
        for loss in (0.5,1,2,4,8):
            hi=abs(W)>=X**beta*math.exp(-loss)
            en=abs(W[hi]*R[hi])**2/X**2
            bands.append(dict(loss=loss,count=int(hi.sum()),normalized_energy=float(en.sum()/scale**2),
                              max_prime_residual=float(abs(R[hi]).max()/X) if hi.any() else 0))
        rows.append(dict(a=a,m=m,prime_count=int(actual.sum()),direct_checks=2*len(shifts),
                         normalized_unshifted=float(C[0]/scale),normalized_rms=float(math.sqrt(var)/scale),
                         normalized_wheel_rms=float(np.sqrt(M@M/X)/scale),
                         proportion_within_0_1=float(np.mean(abs(C)<=.1*scale)),
                         proportion_wheel_above_0_05=float(np.mean(abs(M)>=.05*scale)),
                         normalized_near_mode=float(abs(W[k])/X**beta),normalized_wheel_mode=float(abs(B[k])*math.log(X)/X),bands=bands))
    return rows

def max_interval_progression(v,d):
    # Every residue and every subinterval: prefix range per residue.
    N=len(v);pad=(-N)%d
    ar=np.pad(v,(0,pad)).reshape(-1,d)
    cum=np.cumsum(ar,axis=0,dtype=np.int32 if np.issubdtype(v.dtype,np.integer) else np.float64)
    return float(np.max(np.maximum(0,cum.max(axis=0))-np.minimum(0,cum.min(axis=0))))

def sparse(m,z):
    X=10**m;beta=math.log10(1/math.tan(math.pi/22));delta=X**(beta-1);scale=X**beta/math.log(X)
    rng=np.random.default_rng(20261210+m+z);w=digits(X);n=np.arange(X,2*X)
    ps=[p for p in range(2,z+1) if all(p%d for d in range(2,math.isqrt(p)+1))]
    b=wheel(n,ps);qplus=b*(1+delta*w);qminus=b*(1-delta*w)
    assert np.min(qminus)>=0 and np.max(qplus)<=1 and np.max(qminus)<=1
    splus=(rng.random(X)<qplus).astype(np.int8);sminus=(rng.random(X)<qminus).astype(np.int8)
    for p in ps:
        assert not np.any((splus|sminus)[n%p==0])
    R=int(X**.5002);ds=list(range(1,R+1)) if m<=5 else sorted(set([1,2,3,5,7,11,330,R]+rng.integers(1,R+1,64).tolist()))
    v=splus-sminus;expected=2*delta*b*w
    results=[]
    for d in ds:
        mx=max_interval_progression(v,d);ex=max_interval_progression(expected,d)
        if d<=3:
            direct=0
            for j in range(d):
                c=np.concatenate(([0],np.cumsum(v[j::d],dtype=np.int64)))
                direct=max(direct,int(c.max()-c.min()))
            assert mx==direct
        results.append(dict(d=d,observed_max=mx,mean_max=ex))
    signed_plus=int(w.astype(np.int64)@splus.astype(np.int64));signed_minus=int(w.astype(np.int64)@sminus.astype(np.int64))
    common=float(w@b);expected_diff=2*delta*float(b.sum());observed_diff=signed_plus-signed_minus
    return dict(m=m,z=z,scale=scale,delta=delta,R=R,moduli_checked=len(ds),all_moduli=m<=5,
                cardinalities=[int(splus.sum()),int(sminus.sum())],expected_common_signed=common,
                signed_plus=signed_plus,signed_minus=signed_minus,
                normalized_expected_difference=expected_diff/scale,normalized_observed_difference=observed_diff/scale,
                normalized_sum_observed_progression_max=sum(r["observed_max"] for r in results)/scale,
                normalized_sum_mean_progression_max=sum(r["mean_max"] for r in results)/scale,progressions=results)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mode",choices=("cyclic","sparse"),required=True)
    p.add_argument("--digits",type=int,choices=(4,5,6),required=True);a=p.parse_args()
    v=cyclic(a.digits) if a.mode=="cyclic" else [sparse(a.digits,z) for z in (11,19)]
    print(json.dumps(dict(mode=a.mode,commit=os.getenv("GITHUB_SHA","local"),python=platform.python_version(),numpy=np.__version__,result=v),indent=2))
