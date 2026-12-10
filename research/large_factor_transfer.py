"""Independent actual prime-factor and cofactor checks for large-factor transfer."""
import argparse, json, math, os
import numpy as np
from multiplicative_audit import digits,sieve

def factor_data(N,pr):
    largest=np.ones(N,dtype=np.int32); om=np.zeros(N,dtype=np.uint8)
    logs=np.zeros(N,dtype=np.float64)
    for p0 in pr:
        p=int(p0); largest[p::p]=p
        q=p; lp=math.log(p)
        while q<N:
            om[q::q]+=1; logs[q::q]+=lp; q*=p
    return largest,om,logs

def test(m):
    X=10**m;N=10*X;R=math.ceil(N**.5001)
    assert R*R>N and R<X
    p=sieve(N);pr=np.flatnonzero(p)
    largest,om,logs=factor_data(N,pr)
    n0=np.arange(2,N)
    maxlogerr=float(np.max(abs(logs[2:]-np.log(n0))))
    assert maxlogerr<1e-10
    assert np.array_equal(om[2:]==1,p[2:])
    assert np.all(n0%largest[2:]==0)
    big=largest[2:]>R
    assert np.all((n0[big]//largest[2:][big])<largest[2:][big])
    del logs,n0,big
    powers=[(int(q),math.log(int(q))) for q in pr if q<=R]
    terms=[]
    for q,lp in powers:
        pp=q
        while pp<N:
            terms.append((q,pp,lp));pp*=q
    W0=digits(X);beta=math.log10(1/math.tan(math.pi/22));scale=X**beta/math.log(X)
    rng=np.random.default_rng(20261210+m)
    rows=[];factor_checks=0;direct_checks=0;decomp_checks=0
    for a in range(1,10):
        lo=a*X;hi=lo+X;n=np.arange(lo,hi);w=W0.astype(np.int64)*(1 if a%2 else -1)
        logn=np.log(n);wl=w/logn
        L=largest[lo:hi];O=om[lo:hi];prime=p[lo:hi]
        co=n//L
        samples=np.arange(X) if m==3 else rng.integers(0,X,256)
        for i in samples:
            t=int(n[i]);o=0;l=1
            for pp in pr:
                pp=int(pp)
                if pp*pp>t:break
                while t%pp==0:t//=pp;o+=1;l=pp
            if t>1:o+=1;l=t
            assert l==L[i] and o==O[i]
            factor_checks+=1
        mask30=np.gcd(n,30)==1
        wheel=mask30&(n%11!=0)
        T0=int(w@wheel);T1=float(wl@wheel)
        target=33/8*T1
        D=int(w@prime)
        for y in (0,11,23,47,97):
            rough=mask30.copy()
            if y:
                for q in pr[(pr>5)&(pr<=y)]:rough&=n%q!=0
            assert np.all(rough[prime])
            rw=wl*rough
            raw=int(w@rough)
            big=(L>R)&rough
            v=rw*np.log(L)*big
            J=float(v.sum())
            K=float(v[~prime].sum())
            # Direct check every prime-power divisor progression, not just largest factor.
            sub={}
            for q,d,lp in terms:
                if y and q<=y:continue
                if q in (2,3,5):continue
                val=lp*float(rw[(-lo)%d::d].sum())
                sub[q]=sub.get(q,0.)+val
                direct_checks+=1
            reconstructed=raw-sum(sub.values())
            assert abs(J-reconstructed)<2e-8*X
            assert abs(J-D-K)<2e-8*X
            # Decompose the contribution into actual primes, semiprimes and higher orders.
            semi=float(v[O==2].sum()); higher=float(v[O>=3].sum())
            assert abs(K-semi-higher)<2e-8*X
            assert int(np.sum(big&(O==1)))==int(prime.sum())
            assert np.all(co[big]<=N//R)
            decomp_checks+=5
            if y:
                C=math.prod(1-1/int(q) for q in pr[(pr>5)&(pr<=y)&(pr!=11)])
                expected=C*(T0-T1*sum(math.log(int(q))/(int(q)-1) for q in pr[(pr>y)&(pr<=R)]))
                suberr=sum(abs(val-C*T1*math.log(q)/(q-1)) for q,val in sub.items())
            else:
                C=1.
                expected=11/10*math.log(11)*T1
                suberr=sum(abs(val-(-11/10*math.log(11)*T1 if q==11 else 0.)) for q,val in sub.items())
            rows.append(dict(m=m,a=a,y=y,R=R,scale=scale,prime_signed=D,prime_count=int(prime.sum()),wheel=target,
                J=J,composite=K,semiprime=semi,higher=higher,expected=expected,normalized_error=(J-expected)/scale,
                normalized_prime_error=(D-target)/scale,normalized_composite=K/scale,normalized_semiprime=semi/scale,
                normalized_higher=higher/scale,normalized_sub_l1=suberr/scale,rough_count=int(rough.sum()),
                large_count=int(big.sum()),large_semiprimes=int(np.sum(big&(O==2))),large_higher=int(np.sum(big&(O>=3)))))
    return dict(m=m,N=N,R=R,maxlogerror=maxlogerr,exact_factor_identity_checks=N-2,
        independent_factorizations=factor_checks,direct_prime_power_checks=direct_checks,
        decomposition_checks=decomp_checks,rows=rows)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--digits",type=int,choices=(3,4,5,6),required=True);a=p.parse_args()
    print(json.dumps(dict(commit=os.getenv("GITHUB_SHA","local"),result=test(a.digits)),indent=2))
