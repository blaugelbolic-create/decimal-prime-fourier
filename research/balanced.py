"""Numerical matrix diagnostics for centered multiplicative digit kernels."""
import numpy as np, math, json, os, argparse
BETA=math.log10(1/math.tan(math.pi/22))
def digits(X):
    w=np.ones(1,dtype=np.int8)
    while w.size<X:
        w=(np.array([1,-1]*5,dtype=np.int8)[:,None]*w[None,:]).ravel()
    return w
def run(m,sub=0):
    X=10**m; w=digits(10*X); rows=[]
    for a in (1,5,9):
        # Full block, or the second aligned block of length X/10 (diagnostic).
        Y=X//10 if sub else X
        lo=a*X+(Y if sub else 0);hi=lo+Y
        n=np.arange(lo,hi); ok=np.gcd(n,10)==1
        f=-w[n]*math.log(X)/np.log(n)
        v=110/(4*Y)*np.bincount(n[ok]%11,weights=f[ok],minlength=11)
        assert np.max(abs(v))<=2
        for theta in (.25,.33,.40,.50):
            D=max(2,round(X**theta)); d=np.arange(D,2*D); d=d[np.gcd(d,10)==1]
            k=np.arange(max(1,lo//(2*D)),hi//D+1);k=k[np.gcd(k,10)==1]
            M=d[:,None]*k[None,:]; mask=(M>=lo)&(M<hi)
            A=np.zeros(M.shape); z=M[mask]; A[mask]=-w[z]*math.log(X)/np.log(z)-v[z%11]
            gram=A@A.T if len(d)<=len(k) else A.T@A
            eig=np.maximum(np.linalg.eigvalsh(gram),0)
            s=float(np.sqrt(eig[-1]))
            row_lower=float(np.sqrt((A*A).sum(axis=1).max()))
            assert s+1e-8>=row_lower
            assert abs(float(eig.sum())-float((A*A).sum()))<1e-7*X
            rng=np.random.default_rng(20261210+m+a+int(theta*100)+sub)
            best=0
            for _ in range(32):
                u=rng.choice([-1.,1.],size=len(d)); best=max(best,float(abs(u@A).sum()))
            moment=float(np.sum((eig/max(1,len(k),len(d)))**32)/min(len(d),len(k)))
            rows.append(dict(m=m,a=a,theta=theta,D=D,rows=len(d),cols=len(k),norm=s,
                             normalized=s/X**(BETA-.5),cut_lower=best,normalized_cut=best/X**BETA,
                             row_lower=row_lower,scaled_trace32=moment,proxy_max=float(abs(v).max()),
                             block_length=Y))
    return rows
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--digits',type=int,required=True,choices=(4,5,6))
    p.add_argument('--sub',type=int,choices=(0,1),default=0);a=p.parse_args()
    print(json.dumps(dict(commit=os.getenv('GITHUB_SHA','local'),rows=run(a.digits,a.sub)),indent=2))
