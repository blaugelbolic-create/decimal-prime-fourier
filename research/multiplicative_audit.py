"""Integer two-step certificate and independent multiplicative CRT Fourier audit."""
import argparse, json, math, os
from fractions import Fraction as Q
import numpy as np

def certificate():
    C=10**9; S=10**6; N=10000; PI=3141592654
    def atan_bounds(q):
        z=sum((Q((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(16)),Q(0))
        return z,z+Q(1,33*q**33)
    a,b=atan_bounds(5);c,d=atan_bounds(239)
    assert Q(2*PI-1,2*C)<16*a-4*d<16*b-4*c<Q(2*PI+1,2*C)
    coeff=[round(Q((-1)**k*C,math.factorial(2*k))) for k in range(9)]
    assert Q(35,2)*sum(Q(2468,1000)**j for j in range(8))<16400
    assert Q(11,7)**18/Q(math.factorial(18))<Q(1,C)
    def cos_scaled(u,den):
        v=np.abs((u+den)%(2*den)-den)
        sign=np.where(2*v>den,-1,1);v=np.minimum(v,den-v)
        z=v*PI//den; zz=z*z//C
        p=np.full_like(v,coeff[-1])
        for a in coeff[-2::-1]:
            assert np.max(abs(p))<=2*C and np.max(zz)<=2468000000
            p=p*zz//C+a
        return sign*p
    def Hupper(t,den):
        cs=sum(cos_scaled((2*j+1)*(2*t-den),2*den) for j in range(5))
        return (2*abs(cs)+200000+999)//1000
    def M2(t,den):
        # twice M(t/den), scaled by S, rounded upwards
        return np.maximum.reduce([Hupper(t+b*den,10*den)+Hupper(t+(b+5)*den,10*den) for b in range(5)])
    i=np.arange(N+1,dtype=np.int64)
    vals=[]
    for b in range(5):
        t=i+b*N;u=t+5*N
        vals.append(Hupper(t,10*N)*M2(t,10*N)+Hupper(u,10*N)*M2(u,10*N))
    mx=int(np.max(vals))
    # B_b M <= mx/(4 S^2), Lipschitz 55*pi <= 55*22/7
    upper=Q(mx,4*S*S)+Q(55*22,7*2*N)
    assert upper<20
    x=Q(2*PI+1,2*C*22)
    lam=(1-x*x/2)/(x-x**3/6+x**5/120)
    assert lam>Q(139,20) and 139**25>20**25*10**21 and 20**250<10**326
    return dict(grid=N+1,branches=5,grid_upper=float(Q(mx,4*S*S)),continuous_upper=float(upper),
                certified_gap=float(20-upper),exponent_bound="kappa_M<.826<.84<beta")

def grid_checks():
    rows=[]
    for k in range(1,7):
        for v in range(k+1):
            q=2**k*5**v
            t=np.arange(q,dtype=np.float64)/q
            H=np.ones(q)
            for _ in range(k):
                d=t-.5
                H*=10*np.abs(np.sinc(10*d)/np.sinc(d))
                t=np.remainder(10*t,1.)
            val=float(H.mean());bound=10**(v/2)*20**((k-v)//2)*(10 if (k-v)%2 else 1)
            assert val<=bound+1e-8
            rows.append(dict(k=k,v=v,q=q,mean=val,bound=bound))
    return rows

def powers(g,q,n):
    out=np.empty(n,dtype=np.int64);x=1
    for i in range(n):
        out[i]=x;x=x*g%q
    assert x==1 and len(np.unique(out))==n
    return out

def digits(X):
    w=np.ones(1,dtype=np.int8)
    while w.size<X:w=(np.array([1,-1]*5,dtype=np.int8)[:,None]*w[None,:]).ravel()
    return w

def sieve(N):
    p=np.ones(N,dtype=bool);p[:2]=False
    for k in range(2,math.isqrt(N-1)+1):
        if p[k]:p[k*k::k]=False
    return p

def group(m):
    X=10**m;q2=2**m;q5=5**m
    a=powers(5,q2,q2//4)
    a=np.stack([a,(-a)%q2]); b=powers(2,q5,4*q5//5)
    inv=pow(q2,-1,q5)
    n=a[:,:,None]+q2*((b[None,None,:]-a[:,:,None])*inv%q5)
    size=n.size
    assert size==4*X//10 and len(np.unique(n))==size
    assert np.all(np.gcd(n,10)==1)
    w0=digits(X);w=w0[n];W=np.fft.fftn(w);mx=float(abs(W).max())
    mask=(np.arange(q2//4)[None,:,None]%2==1)&(np.arange(len(b))[None,None,:]%5==0)
    forbidden=float(np.max(np.where(mask,0,abs(W))))
    assert forbidden<1e-7*size
    assert abs(float(np.sum(abs(W)**2))-size**2)<1e-8*size**2
    for j in range(10):
        assert np.all(w0[((1+j*X//10)*n)%X]==(-1)**j*w)
    # Exact support is also checked via cyclotomic subgroup action above.
    p=sieve(10*X);beta=math.log10(1/math.tan(math.pi/22));kap=.5+.25*math.log10(20);scale=X**beta/math.log(X)
    rng=np.random.default_rng(20261210+m);rows=[]
    for leading in (1,5,9):
        z=leading*X+n;actual=p[z].astype(float)
        wheel=(33/8)*(np.gcd(z,330)==1)/np.log(z);r=actual-wheel
        # The same mean-square test on actual primes, wheel, and residual.
        for name,v in [('prime',actual),('wheel',wheel),('residual',r)]:
            R=np.fft.fftn(v);corr=np.fft.ifftn(W*np.conj(R)).real
            ms=float(np.mean(corr*corr))
            exact=float(np.sum(abs(W*R)**2)/size**2)
            cap=mx**2*float(np.sum(v*v))/size
            assert abs(ms-exact)<1e-8*max(1,ms) and ms<=cap+1e-8*max(1,cap)
            checks=0
            for ix in [(0,0,0)]+[tuple(int(rng.integers(s)) for s in n.shape) for _ in range(5)]:
                # independently multiply residue representatives; no FFT.
                u=int(n[ix]);direct=float(np.sum(w0[(u*n)%X]*v))
                assert abs(direct-corr[ix])<1e-8*X
                checks+=1
            rows.append(dict(leading=leading,kind=name,rms=math.sqrt(ms)/scale,
                             identity_shift=float(corr[0,0,0]/scale),bound=math.sqrt(cap)/scale,checks=checks))
    return dict(m=m,X=X,characters=size,supported_slots=int(mask.sum()*2),forbidden_max=forbidden,
                max_character=mx,normalized_character=mx/X**kap,relative_to_beta=mx/X**beta,rows=rows)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mode",choices=("certificate","group"),required=True)
    p.add_argument("--digits",type=int,choices=(3,4,5,6),default=3);a=p.parse_args()
    v=dict(certificate=certificate(),grids=grid_checks()) if a.mode=="certificate" else group(a.digits)
    print(json.dumps(dict(commit=os.getenv("GITHUB_SHA","local"),result=v),indent=2))
