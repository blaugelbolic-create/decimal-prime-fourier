"""Continuous rational-shell energies; exact rational audits; hybrid quadrature.
Floating FFT/quadrature results are diagnostics, not interval certificates."""
import argparse, json, math, os, platform
from fractions import Fraction
import numpy as np

def verify_sigma():
    def atan_bounds(q):
        z=sum((Fraction((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(16)),Fraction(0))
        return z,z+Fraction(1,33*q**33)
    a,b=atan_bounds(5);c,d=atan_bounds(239)
    upper=Fraction(31415926545,10**10)
    assert 16*b-4*c<upper
    x=upper/22
    lower=(1-x*x/2)/(x-x**3/6+x**5/120)
    assert (lower/Fraction(2198,1000))**100000>10**50027
    return "PASS: sigma > 27/100000 by exact integer comparison"

def approx(n,d,Q):
    p0,p1,q0,q1=0,1,1,0
    while d:
        a,n,d=n//d,d,n%d
        p2,q2=a*p1+p0,a*q1+q0
        if q2>Q:return p1,q1
        p0,p1,q0,q1=p1,p2,q1,q2
    return p1,q1

def integer_audit():
    import random
    rng=random.Random(1011330);N=10**12
    for _ in range(50000):
        n=rng.randrange(N);Q=rng.randrange(1,N+1)
        p,q=approx(n,N,Q)
        assert 1<=q<=Q and math.gcd(p,q)==1
        assert abs(n*q-p*N)*Q<=N
    for _ in range(50000):
        q=rng.randrange(1,1001);a=rng.randrange(q)
        while math.gcd(a,q)!=1:a=rng.randrange(q)
        j=rng.randrange(q+1,60000)
        if rng.randrange(2):j=-j
        H=q+abs(j);n=a*N+j;d=q*N;Q=4*N//H
        b,r=approx(n,d,Q)
        assert a*r!=b*q and 2*r*H>=N and r*H<=4*N
        assert abs(n*r-b*d)*Q<=d and math.gcd(b,r)==1
    mu,phi=mobius_phi(1000)
    checks=0
    for q in range(1,1001):
        cs=ramanujan(q,mu)
        for d,c in enumerate(cs):
            k=q//math.gcd(q,d)
            assert int(c)==int(mu[k])*int(phi[q])//int(phi[k])
            checks+=1
    return dict(exponent=verify_sigma(),dirichlet_checks=50000,transference_checks=50000,ramanujan_checks=checks)

def mobius_phi(R):
    mu=np.ones(R+1,dtype=np.int64);mu[0]=0
    phi=np.arange(R+1,dtype=np.int64)
    for p in range(2,R+1):
        if phi[p]==p:
            phi[p::p]-=phi[p::p]//p;mu[p::p]*=-1
            if p*p<=R:mu[p*p::p*p]=0
    return mu,phi

def ramanujan(q,mu):
    c=np.zeros(q,dtype=np.int64)
    for k in range(1,math.isqrt(q)+1):
        if q%k:continue
        c[::k]+=k*mu[q//k]
        l=q//k
        if l!=k:c[::l]+=l*mu[k]
    return c

def smooth_step(t):
    out=np.zeros_like(t,dtype=float);out[t>=1]=1.
    z=(t>0)&(t<1); y=t[z]
    out[z]=1/(1+np.exp(np.clip(1/y-1/(1-y),-700,700)))
    return out

def mangoldt(N):
    p=np.ones(N,dtype=bool);p[:2]=False
    for k in range(2,math.isqrt(N-1)+1):
        if p[k]:p[k*k::k]=False
    g=np.zeros(N);pr=np.flatnonzero(p);g[pr]=np.log(pr)
    for k in pr[pr<=math.isqrt(N-1)]:
        k=int(k);t=k*k
        while t<N:g[t]=math.log(k);t*=k
    return p,g

def digital(X):
    w=np.ones(1,dtype=np.int8)
    while len(w)<X:w=(np.array([1,-1]*5,dtype=np.int8)[:,None]*w[None,:]).ravel()
    return w

def corr(z1,z2,L,N):
    c=np.fft.irfft(z1*np.conj(z2),n=L)
    a=c[:N].copy();a[1:]+=c[-1:-N:-1]
    return a

def kernel(q,X,N,U,mu,d):
    h=U/(q*X)
    c=np.tile(ramanujan(q,mu),(N+q-1)//q)[:N]
    return 2*h*np.sinc(2*h*d)*c

def direct_quad(f,g,X,q,U):
    # Independent quadrature for one q; no Ramanujan or FFT used.
    z,w=np.polynomial.legendre.leggauss(128)
    n=np.arange(len(f));h=U/(q*X);res=np.zeros(3)
    for r in range(q):
        if math.gcd(r,q)!=1:continue
        t=r/q+h*z
        e=np.exp(2j*np.pi*t[:,None]*n[None,:])
        F=e@f;G=e@g
        res+=h*np.array([w@abs(F)**2,w@abs(G)**2,w@(F*np.conj(G)).real])
    return res

def continuous(m):
    X=10**m;N=11*X;U=1
    beta=math.log10(1/math.tan(math.pi/22));R=min(int(X**beta),(X-1)//(2*U))
    # Larger test is deliberately bounded, not full exponent range.
    if m==5:R=min(R,1024)
    assert 2*U*R<X
    p,g=mangoldt(N); t=np.arange(N)/X;g*=smooth_step(2*t-1)*smooth_step(11-t)
    L=1<<(2*N-2).bit_length();Zg=np.fft.rfft(g,n=L);gg=corr(Zg,Zg,L,N)
    d=np.arange(N,dtype=np.int64);mu,phi=mobius_phi(R)
    shells=[];D=1
    while D<=R:
        Q=min(2*D-1,R);K=np.zeros(N)
        for q in range(D,Q+1):K+=kernel(q,X,N,U,mu,d)
        shells.append((D,Q,K,sum(int(phi[q]) for q in range(D,Q+1))))
        D*=2
    g2=float(g@g);tolg=1e-8*max(1,g2);w0=digital(X);rows=[];quad_checks=0
    for a in ((1,5,9) if m==5 else range(1,10)):
        lo=a*X;hi=lo+X;n=np.arange(lo,hi);w=w0*(1 if a%2 else -1)
        f=np.zeros(N);f[lo:hi]=w/np.log(n)
        Zf=np.fft.rfft(f,n=L);ff=corr(Zf,Zf,L,N);fg=corr(Zf,Zg,L,N)
        f2=float(f@f);direct=float(f@g);tol=1e-8*max(1,math.sqrt(f2*g2));tolf=1e-8*max(1,f2)
        assert abs(ff[0]-f2)<tolf and abs(gg[0]-g2)<tolg and abs(fg[0]-direct)<tol
        actual=int(w@p[lo:hi].astype(np.int64));scale=X**beta/math.log(X)
        s=[]
        for D,Q,K,count in shells:
            x,y,z=float(ff@K),float(gg@K),float(fg@K)
            assert x>=-tolf and y>=-tolg
            upper=math.sqrt(max(0,x)*max(0,y))
            assert abs(z)<=upper+tol
            s.append(dict(D=D,Q=Q,fractions=count,F2=x,G2=y,signed=z,cauchy_upper=upper,
                          norm_signed=z/scale,norm_cauchy=upper/scale,measure=2*U/X*sum(float(phi[q])/q for q in range(D,Q+1))))
        assert sum(r["F2"] for r in s)<=f2+tolf
        assert sum(r["G2"] for r in s)<=g2+tolg
        if m==2 and a in (1,5,9):
            for q in (1,3,11):
                K=kernel(q,X,N,U,mu,d);lhs=np.array([ff@K,gg@K,fg@K])
                rhs=direct_quad(f,g,X,q,U)
                assert np.max(abs(lhs-rhs)/np.maximum(1,abs(lhs)))<2e-8
                quad_checks+=3
        rows.append(dict(a=a,actual_prime=actual,full_weighted=direct,prime_power_term=direct-actual,
                         F2=f2,G2=g2,scale=scale,shells=s,remaining_signed=direct-sum(r["signed"] for r in s)))
    return dict(m=m,R=R,U=U,quadrature_checks=quad_checks,ramanujan_fractions=sum(c for _,_,_,c in shells),rows=rows)

def H(m,t):
    t=np.remainder(t,1.);v=np.ones_like(t)
    for _ in range(m):
        d=t-.5
        v*=10*np.abs(np.sinc(10*d)/np.sinc(d));t=np.remainder(10*t,1.)
    return v

def hybrid(m):
    X=10**m;beta=math.log10(1/math.tan(math.pi/22));gamma=math.log10(2.198);eta=2*(beta-gamma-.5)
    rows=[]
    for D in (1,2,4,8,16,32):
        r=np.array([a/q for q in range(D,2*D) for a in range(q) if math.gcd(a,q)==1])
        for B in (1,4,16,64,256):
            if D*D*B>X:continue
            def integrate(mult):
                M=max(256,mult*B);t=(np.arange(M)+.5)/M*2*B/X-B/X
                val=0.
                for i in range(0,len(r),32):val+=float(H(m,r[i:i+32,None]+t).sum())
                return val*2*B/(X*M)
            lo=integrate(32);hi=integrate(64)
            envelope=X**(beta-1)*D**(1-eta)*B**(1+gamma-beta)
            rows.append(dict(D=D,B=B,integral=hi,normalized=hi/envelope,quadrature_difference=abs(hi-lo)/max(1e-300,hi)))
    return dict(m=m,rows=rows)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mode",choices=("integer","continuous","hybrid"),required=True)
    p.add_argument("--digits",type=int,choices=(2,3,4,5,6),default=3);a=p.parse_args()
    v=integer_audit() if a.mode=="integer" else continuous(a.digits) if a.mode=="continuous" else hybrid(a.digits)
    print(json.dumps(dict(mode=a.mode,commit=os.getenv("GITHUB_SHA","local"),python=platform.python_version(),numpy=np.__version__,result=v),indent=2))
