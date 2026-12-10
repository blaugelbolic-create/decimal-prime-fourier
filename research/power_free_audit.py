"""Actual power-free integer enumeration and independent Mobius expansion."""
import argparse, json, math, os
import numpy as np
from multiplicative_audit import digits,sieve

def run(m):
    X=10**m;N=10*X; w0=digits(X)
    p=sieve(max(N,1000001));pr=np.flatnonzero(p)
    beta=math.log10(1/math.tan(math.pi/22)); scale=X**beta
    rows=[]; checks=0; brute_checks=0
    for k in (2,3,4):
        R=int((N-1)**(1/k))+2
        while R**k>=N:R-=1
        mu=np.ones(R+1,dtype=np.int8);mu[0]=0
        for q in pr[pr<=R]:
            q=int(q);mu[q::q]*=-1
            if q*q<=R:mu[q*q::q*q]=0
        direct=np.ones(N,dtype=bool);direct[0]=False
        for q in pr[pr<=R]:direct[int(q)**k::int(q)**k]=False
        div=np.zeros(N,dtype=np.int16)
        for d in range(1,R+1):
            if mu[d]:div[d**k::d**k]+=int(mu[d])
        assert np.array_equal(div[1:],direct[1:]);checks+=N-1
        if m==4:
            for n in range(1,N):
                t=n;ok=True
                for q in pr:
                    q=int(q)
                    if q*q>t:break
                    e=0
                    while t%q==0:t//=q;e+=1
                    if e>=k:ok=False;break
                assert ok==direct[n];brute_checks+=1
        P=pr[(pr<=1000000)&(pr>5)].astype(float)
        C=math.exp(float(np.log1p(-P**(-k)).sum()))
        tail=1000000.**(1-k)/(k-1)
        assert tail<1e-5
        for a in range(1,10):
            lo=a*X;hi=lo+X;n=np.arange(lo,hi);w=w0.astype(np.int64)*(1 if a%2 else -1)
            mask=np.gcd(n,30)==1;wheel=mask&(n%11!=0)
            obs=int(w@(mask&direct[lo:hi]).astype(np.int64))
            T=int(w@wheel.astype(np.int64));pred=11*C/(11**k-1)*T
            obslog=float((w/np.log(n))@(mask&direct[lo:hi]));Tlog=float((w/np.log(n))@wheel)
            predlog=11*C/(11**k-1)*Tlog
            rows.append(dict(m=m,k=k,a=a,C=C,C_tail_upper=tail,actual=obs,prediction=pred,
                             normalized_error=(obs-pred)/scale,weighted_error=(obslog-predlog)/(scale/math.log(X))))
    return dict(m=m,N=N,exact_divisor_checks=checks,brute_checks=brute_checks,rows=rows)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--digits",type=int,choices=(4,5,6),required=True);a=p.parse_args()
    print(json.dumps(dict(commit=os.getenv("GITHUB_SHA","local"),result=run(a.digits)),indent=2))
