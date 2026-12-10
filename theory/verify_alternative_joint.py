"""Reproduce the combined-obstruction local finite diagnostics."""
import numpy as np, math
beta=math.log10(1/math.tan(math.pi/22))
for m in (4,5,6):
    X=10**m; n=np.arange(X,2*X); w=np.ones(1,dtype=np.int8)
    for _ in range(m):w=(np.array([1,-1]*5,dtype=np.int8)[:,None]*w[None,:]).ravel()
    W=np.fft.fft(w);scale=X**beta/math.log(X);d=X**(beta-1)
    for z in (11,19):
        ps=[p for p in range(2,z+1) if all(p%i for i in range(2,math.isqrt(p)+1))]
        ok=np.ones(X,dtype=bool)
        for p in ps:ok&=n%p!=0
        b=ok*(math.prod(p/(p-1) for p in ps)/np.log(n))
        rng=np.random.default_rng(20261210+m+z)
        a=(rng.random(X)<b*(1+d*w)).astype(np.int8)
        c=(rng.random(X)<b*(1-d*w)).astype(np.int8)
        for name,r in [('plus',a-b),('minus',c-b),('difference',a-c)]:
            C=np.fft.ifft(W*np.conj(np.fft.fft(r))).real
            assert abs(C[0]-float(w.astype(float)@r))<1e-8*X
            print(m,z,name,'shift0',round(C[0]/scale,6),'RMS',round(np.sqrt(np.mean(C**2))/scale,6),'p<=.1',round(np.mean(abs(C)<=.1*scale),6))
