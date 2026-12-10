"""Exact valuation-pattern and divisor-lattice checks; finite signed transfer diagnostics."""
import argparse, json, math, os, platform
from fractions import Fraction
from functools import lru_cache
import numpy as np
from multiplicative_audit import digits,sieve

def exponent_check():
    # Machin's identity supplies rational upper pi bound.
    def atan(q):
        a=sum((Fraction((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(16)),Fraction(0))
        return a,a+Fraction(1,33*q**33)
    a,b=atan(5);c,d=atan(239)
    upper=Fraction(31415926545,10**10)
    assert 16*b-4*c<upper
    x=upper/22
    lam=(1-x*x/2+x**4/24-x**6/720)/(x-x**3/6+x**5/120)
    low=Fraction(695515,100000)
    assert lam>low
    assert low**10000>10**8423
    assert (low/Fraction(2198,1000))**5000>10**2501
    r=Fraction(2501,5000);t=Fraction(1577,5000);a=Fraction(317,100)
    assert r*t>1-Fraction(8423,10000) and a*t<1
    return dict(a=str(a),r=str(r),t=str(t),strict_tail_saving=str(r*t-(1-Fraction(8423,10000))),at=str(a*t))

def build_divisors(ps):
    @lru_cache(maxsize=None)
    def fact(n):
        d=n;out=[1];omega=0
        for p in ps:
            if d==1:break
            if d%p:continue
            omega+=1
            prev=out[:];q=1
            while d%p==0:
                d//=p;q*=p;out.extend(q*v for v in prev)
        assert d==1
        return tuple(out),omega
    return fact

def smooth_parts(n,ps):
    lo=int(n[0]);N=len(n);hi=int(n[-1])+1
    s=np.ones(N,dtype=np.int64)
    for p in ps:
        q=p
        while q<hi:
            s[(-lo)%q::q]*=p
            q*=p
    assert np.all(n%s==0)
    return s

def signed_hist(s,w,mask):
    keys,idx=np.unique(s[mask],return_inverse=True)
    pos=np.bincount(idx[w[mask]>0],minlength=len(keys))
    neg=np.bincount(idx[w[mask]<0],minlength=len(keys))
    return {int(d):int(c) for d,c in zip(keys,pos-neg)}

def model_metrics(H,S,T,ps,fact,exact=False):
    C=math.prod(Fraction(p-1,p) for p in ps if p!=11)
    E=math.prod(1+Fraction(2,p-1) for p in ps if p!=11)
    if not exact:C=float(C);E=float(E)
    div=lambda a,d: Fraction(a,d) if exact else a/d
    N=lambda d: div(T*C*(1 if d%11 else -10),d) if not exact else T*C*(1 if d%11 else -10)/d
    Q=lambda d: 0 if d%11 else div(-11*T,d)
    tv=2*abs(T)
    for d,v in H.items():
        e=N(d);tv+=abs(v-e)-abs(e)
    upper=Fraction(11,5)*abs(T)*E if exact else 2.2*abs(T)*E
    for d,v in S.items():
        q=Q(d);upper+=2**fact(d)[1]*(abs(v-q)-abs(q))
    if exact:
        assert 0<=tv<=upper
    else:
        tol=1e-8*max(1,abs(T),sum(abs(v) for v in H.values()))
        assert tv>=-tol and upper>=tv-tol
    return float(tv),float(upper),float(C)

def omega_sieve(N,pr):
    Om=np.zeros(N,dtype=np.uint8)
    for p in pr:
        p=int(p);q=p
        while q<N:
            Om[q::q]+=1;q*=p
    return Om

def run(m):
    X=10**m;N=10*X;W=digits(X);prime=sieve(N);pr=np.flatnonzero(prime)
    Om=omega_sieve(N,pr)
    assert np.array_equal(Om[2:]==1,prime[2:])
    scale=X**math.log10(1/math.tan(math.pi/22));logX=math.log(X)
    rng=np.random.default_rng(20261210+m)
    rows=[];direct_checks=0;inversion_checks=0;fact_checks=0;exact_model_checks=0
    for y in (11,23,47,97):
        ps=[int(p) for p in pr if 5<p<=y]
        fact=build_divisors(ps)
        for a in range(1,10):
            lo=a*X;hi=lo+X;n=np.arange(lo,hi,dtype=np.int64)
            w=W.astype(np.int64)*(1 if a%2 else -1)
            mask=np.gcd(n,30)==1;v=w*mask;sm=smooth_parts(n,ps)
            # Direct independent valuation check on all small blocks, fixed sample on others.
            sample=range(X) if m==3 and y in (11,97) else rng.integers(0,X,128)
            for i in sample:
                t=int(n[i]);d=1
                for p in ps:
                    while t%p==0:t//=p;d*=p
                assert d==sm[i]
                fact_checks+=1
            H=signed_hist(sm,w,mask);S={}
            for d,c in H.items():
                for q in fact(d)[0]:S[q]=S.get(q,0)+c
            # Reconstruct each observed pattern by inclusion-exclusion over divisibility
            # among observed smooth divisors, using a downward prime-step difference.
            inv=S.copy()
            keys=sorted(S)
            for p in ps:
                inv={d:inv[d]-inv.get(d*p,0) for d in keys}
            assert all(inv[d]==H.get(d,0) for d in keys)
            inversion_checks+=len(keys)
            R=int(X**.5002)
            probes=[d for d in keys if d<=R]
            probes+= [int(d) for d in rng.choice(keys,size=min(64,len(keys)),replace=False)]
            # Include small smooth divisors with no observed members too.
            probes+= [d for d in range(1,R+1) if all(p in ps for p in prime_factors(d,pr))]
            for d in set(probes):
                assert int(v[(-lo)%d::d].sum())==S.get(d,0)
                direct_checks+=1
            T=int(w@(mask&(n%11!=0)).astype(np.int64))
            tv,ub,C=model_metrics(H,S,T,ps,fact,exact=(m<=4))
            if m<=4:exact_model_checks+=1
            # Actual rough integers vs prime and rough composite decomposition.
            rough=mask&(sm==1);p=prime[lo:hi]
            assert np.all(rough[p])
            assert int(v[rough].sum())==H.get(1,0)
            density=(8/33)*C
            weight=w/np.log(n)
            Tlog=float(weight@(mask&(n%11!=0)))
            target=(33/8)*Tlog
            rough_weighted=float(weight@rough)/density
            actual=int(w@p.astype(np.int64))
            om=Om[lo:hi]
            signed_by_Omega=np.bincount(om[rough],weights=w[rough])
            count_by_Omega=np.bincount(om[rough])
            weighted_by_Omega=np.bincount(om[rough],weights=weight[rough])
            assert int(signed_by_Omega.sum())==H.get(1,0)
            assert int(signed_by_Omega[1])==actual
            assert int(count_by_Omega[1])==int(p.sum())
            assert abs(float(weighted_by_Omega.sum())/density-rough_weighted)<1e-8*X
            rows.append(dict(m=m,a=a,y=y,primes=len(ps),patterns=len(H),divisors=len(S),T=T,
                 TV=tv,normalized_TV=tv/scale,weighted_inversion_upper=ub/scale,
                 rough_signed=H.get(1,0),rough_prediction=T*C,rough_error=(H.get(1,0)-T*C)/scale,
                 prime_signed=actual,prime_count=int(p.sum()),rough_count=int(rough.sum()),
                 normalized_rough_log_error=(rough_weighted-target)/(scale/logX),
                 normalized_prime_log_error=(actual-target)/(scale/logX),
                 normalized_prime_rough_error=(actual-rough_weighted)/(scale/logX),
                 count_by_Omega=count_by_Omega.tolist(),signed_by_Omega=signed_by_Omega.tolist()))
        fact.cache_clear()
    return dict(m=m,exact_exponent=exponent_check(),omega_prime_checks=N-2,
        direct_divisor_checks=direct_checks,inversion_checks=inversion_checks,
        valuation_factor_checks=fact_checks,exact_model_checks=exact_model_checks,rows=rows)

def prime_factors(d,pr):
    out=[]
    for p in pr:
        p=int(p)
        if p*p>d:break
        if d%p==0:
            out.append(p)
            while d%p==0:d//=p
    if d>1:out.append(d)
    return out

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--digits",type=int,choices=(3,4,5,6),required=True);a=p.parse_args()
    print(json.dumps(dict(commit=os.getenv("GITHUB_SHA","local"),python=platform.python_version(),numpy=np.__version__,result=run(a.digits)),indent=2))
