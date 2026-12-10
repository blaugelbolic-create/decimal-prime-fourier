"""Numerical audit of two-sided projection, fixed-residue obstruction, actual primes.
Finite h,T,Y are deliberate diagnostics, not the asymptotic choice of kappa.
"""
import numpy as np, math, json, os, argparse
BETA=math.log10(1/math.tan(math.pi/22))
def digit(n):
    w=np.ones(1,dtype=np.int8)
    while w.size<n:w=(np.array([1,-1]*5,dtype=np.int8)[:,None]*w[None,:]).ravel()
    return w
def primes(N):
    p=np.ones(N,dtype=bool);p[:2]=False
    for d in range(2,math.isqrt(N-1)+1):
        if p[d]:p[d*d::d]=False
    return p
def run(m):
    X=10**m;w=digit(10*X);p=primes(10*X)
    rows=[]
    for a in (1,5,9):
        n=np.arange(a*X,(a+1)*X);unit=(np.gcd(n,10)==1)
        raw=-w[n];weight=math.log(X)/np.log(n);f=raw*unit*weight
        prime=p[n];actual=int(raw@prime.astype(np.int64))
        model=float((raw/np.log(n))@((np.gcd(n,330)==1)*(33/8)))
        for h in range(1,min(3,(m-1)//2)+1):
            T=10**h;Y=X//T;Z=Y//T;L=11*T
            u0=np.arange(Z)
            c=11/Z*np.bincount(u0%11,weights=w[u0],minlength=11)
            b=n//Y;u=(n%Y)//T;r=n%T
            v0=-w[b]*w[r]*c[u%11]*unit
            v=v0*weight;E=f-v
            # Verify class-projection formula using raw signed residue sums in each Y-block.
            raw_error=0.
            for lo in range(0,X,Y):
                nn=n[lo:lo+Y]; mask=unit[lo:lo+Y]
                diff=np.bincount(nn[mask]%L,weights=(raw[lo:lo+Y]-v0[lo:lo+Y])[mask],minlength=L)
                raw_error=max(raw_error,float(abs(diff).max()))
                assert abs(diff).max()<=abs(c).max()+1e-8
            freqs=[]
            for j in (1,2,3,4):
                den=11*10**j;num=5*10**j+(-1)**j
                ph=np.exp(2j*np.pi*((n*num)%den)/den)
                freqs.append(dict(j=j,q=den,contained=L%den==0,raw=float(abs(f@ph)/X**BETA),
                                  residual=float(abs(E@ph)/X**BETA)))
            # Type I diagnostic over all coprime-to-10 d up to X^.34
            R=round(X**.34);typ=0.;largest=0.
            for d in range(1,R+1):
                if math.gcd(d,10)>1:continue
                z=np.bincount(n%d,weights=E,minlength=d)
                t=float(abs(z).max());typ+=t;largest=max(largest,t)
            # actual prime projection, not fitted to prime observations
            proxy_on_primes=float(v0@prime.astype(np.int64))
            # calculate global centered matrix norm for three dyadic ranges
            matrices=[]
            for theta in (.33,.4,.5):
                D=round(X**theta);d=np.arange(D,2*D);d=d[np.gcd(d,10)==1]
                k=np.arange(max(1,a*X//(2*D)),(a+1)*X//D+1);k=k[np.gcd(k,10)==1]
                M=d[:,None]*k[None,:];mask=(M>=a*X)&(M<(a+1)*X)
                A=np.zeros(M.shape);A[mask]=E[M[mask]-a*X]
                G=A@A.T if len(d)<=len(k) else A.T@A
                norm=float(np.sqrt(max(0,np.linalg.eigvalsh(G)[-1])))
                matrices.append(dict(theta=theta,norm=norm,normalized=norm/X**(BETA-.5)))
            rows.append(dict(m=m,a=a,h=h,T=T,Y=Y,Z=Z,L=L,raw_class_error=raw_error,
                proxy_max=float(abs(v0).max()),actual=actual,wheel=model,proxy_on_primes=proxy_on_primes,
                normalized_prime_residual=(actual-proxy_on_primes)/(X**BETA/math.log(X)),
                normalized_proxy_error=(proxy_on_primes-model)/(X**BETA/math.log(X)),
                normalized_typeI=typ/X**BETA,normalized_typeI_max=largest/X**BETA,
                frequencies=freqs,matrices=matrices))
    return dict(commit=os.getenv('GITHUB_SHA','local'),rows=rows)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--digits',type=int,required=True,choices=(4,5,6))
    a=p.parse_args();print(json.dumps(run(a.digits),indent=2))
