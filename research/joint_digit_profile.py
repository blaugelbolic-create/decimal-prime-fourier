"""Independent prime enumeration and exact digit DP for the six original observations."""
import argparse, json, math, os, platform
from collections import Counter
import numpy as np

def hist(m):
    # Right-to-left digit DP: exact integer joint counts by S and A mod 11.
    c=np.zeros((11,9*m+1),dtype=object); c[0,0]=1
    for j in range(m):
        b=np.zeros_like(c)
        for d in ((1,3,7,9) if j==0 else range(1,10) if j==m-1 else range(10)):
            b[:,d:]+=np.roll(c[:,:9*m+1-d],(-1)**j*d,axis=0)
        c=b
    assert sum(c.sum(axis=0))==36*10**(m-2)
    return c

def profile(m):
    c=hist(m); base=c.sum(axis=0); delta=base-11*c[0]
    D=math.pi/11; lam=1/math.tan(math.pi/22)
    var=25/math.sin(5*D)**2-1/(4*math.sin(D/2)**2)
    def f(ds,center,x): return sum(math.cos((d-center)*x) for d in ds)
    def df(ds,center,x):return -sum((d-center)*math.sin((d-center)*x) for d in ds)
    L=range(1,10); U=(1,3,7,9); Q=range(10)
    l,u,q=f(L,5,D),f(U,5,D),f(Q,4.5,D)
    A=l*u; B=-df(L,5,D)*u*q-l*df(U,5,D)*q+A*df(Q,4.5,D)
    V=(m-2 if m%2==0 else m-3)*var; mu=4.5*m+1
    errors=[]; sig=[]; allerrors=[]; raw=[]
    for s in range(9*m+1):
        k=s-mu; ga=math.exp(-k*k/(2*V))/math.sqrt(2*math.pi*V)
        expected=(-1)**(s+1)*A/5*ga if m%2==0 else (-1)**s*B/5*k/V*ga
        scale=lam**(m-2 if m%2==0 else m-3)
        v=int(delta[s])/10/scale
        factor=math.sqrt(m) if m%2==0 else m
        if s%3: 
            allerrors.append(abs(v-expected)*factor)
            if abs(k)<=2*math.sqrt(V):
                errors.append(abs(v-expected)*factor);sig.append(abs(v)*factor)
        raw.append(dict(s=s,base=str(base[s]),div11=str(c[0,s]),delta_times10=str(delta[s])))
    return dict(m=m,variance=var,A=A,B1=B,mu=mu,scaled_max_error=max(allerrors),
                central_relative_max_error=max(errors)/max(sig),histogram=raw)

def enumerate_primes(mmax):
    N=10**mmax; p=np.ones(N,dtype=bool);p[:2]=False
    for d in range(2,math.isqrt(N-1)+1):
        if p[d]:p[d*d::d]=False
    lookup=np.array([sum(map(int,str(i))) for i in range(10000)],dtype=np.int16)
    def S(n): return lookup[n%10000]+lookup[(n//10000)%10000]+lookup[n//100000000]
    # Last expression is zero for this bounded enumeration.
    rows=[]; previous=None; original=Counter(); gap6=Counter(); sumdiff=Counter()
    for m in range(1,mmax+1):
        lo=10**(m-1);hi=10**m
        mods={"30":30,"330":330,"210":210,"390":390,"510":510,"570":570,
              "other":30*7*13*17*19,"all":330*7*13*17*19}
        H={name:np.zeros(9*m+1,dtype=np.int64) for name in (*mods,"div11","primes")}
        roots=np.zeros(10,dtype=np.int64); ends=Counter(); gaps=Counter(); carry_hist=Counter()
        checked=0; prime_count=0; sumtotal=0
        for start in range(lo,hi,1000000):
            stop=min(hi,start+1000000);n=np.arange(start,stop,dtype=np.int64)
            ss=S(n);base=(np.gcd(n,30)==1)
            for name,M in mods.items():H[name]+=np.bincount(ss[np.gcd(n,M)==1],minlength=9*m+1)
            H["div11"]+=np.bincount(ss[base&(n%11==0)],minlength=9*m+1)
            mask=p[start:stop]; pn=n[mask]; ps=ss[mask]
            H["primes"]+=np.bincount(ps,minlength=9*m+1)
            roots+=np.bincount(1+(ps-1)%9,minlength=10)
            prime_count+=len(pn);sumtotal+=int(ps.sum())
            for d,c in Counter(map(int,(pn[ps==11*(pn%10)]%10))).items():ends[d]+=c
            if len(pn)==0:continue
            pp=np.concatenate(([previous],pn)) if previous is not None else pn
            previous=int(pn[-1])
            u=pp[:-1].copy();g=np.diff(pp);sdelta=S(pp[1:])-S(pp[:-1])
            v=g.copy(); carry=np.zeros(len(g),dtype=np.int16);c=np.zeros_like(carry)
            for i in range(mmax+1):
                c=((u%10+v%10+c)>=10).astype(np.int16);carry+=c;u//=10;v//=10
            assert np.all(sdelta==S(g)-9*carry)
            checked+=len(g)
            for z,count in zip(*np.unique(carry,return_counts=True)):carry_hist[int(z)]+=int(count)
            for z,count in zip(*np.unique(g[abs(sdelta)==6],return_counts=True)):gaps[int(z)]+=int(count)
            if m<=4:
                for z,count in zip(*np.unique(abs(sdelta),return_counts=True)):sumdiff[int(z)]+=int(count)
                for z,count in zip(*np.unique(g[abs(sdelta)==6],return_counts=True)):gap6[int(z)]+=int(count)
        assert np.array_equal(H["30"],H["330"]+H["div11"])
        if m>=2:
            c=hist(m); allowed=np.arange(9*m+1)%3!=0
            assert np.array_equal(H["30"],np.asarray(c.sum(axis=0)*allowed,dtype=np.int64))
            assert np.array_equal(H["div11"],np.asarray(c[0]*allowed,dtype=np.int64))
        stats={}
        s=np.arange(9*m+1); psieve=p[s]
        for name,h in H.items():
            total=int(h.sum()); odd=int(h[s%2==1].sum())
            primeS=int(h[psieve].sum()); oddprime=int(h[psieve&(s%2==1)].sum()); evenprime=primeS-oddprime
            stats[name]=dict(total=total,odd=odd,prime_sum=primeS,odd_prime_sum=oddprime,even_prime_sum=evenprime,hist=h.tolist())
        a,b=stats["30"],stats["330"]
        o0=a["odd"]/a["total"] if a["total"] else 0;o1=b["odd"]/b["total"] if b["total"] else 0
        r0=a["odd_prime_sum"]/a["odd"] if a["odd"] else 0;r1=b["odd_prime_sum"]/b["odd"] if b["odd"] else 0
        if a["total"] and b["total"]:
            parity=(o1-o0)*(r1+r0)/2; within=(r1-r0)*(o1+o0)/2
            even=b["even_prime_sum"]/b["total"]-a["even_prime_sum"]/a["total"]
            delta=b["prime_sum"]/b["total"]-a["prime_sum"]/a["total"]
            assert abs(delta-parity-within-even)<1e-12
            decomposition=dict(delta=delta,parity=parity,within_odd=within,even_exception=even)
        else: decomposition=None
        if m<=4:
            for k in ("total","odd","prime_sum"):original[k]+=stats["primes"][k]
            original["11_times_end"]+=sum(ends.values())
        rows.append(dict(m=m,stats=stats,mean=sumtotal/prime_count,roots=roots.tolist(),
                         last_digit_matches=dict(ends),carry_checks=checked,carry_hist=dict(carry_hist),
                         gaps_when_abs_sumdiff_6=dict(gaps),decomposition=decomposition))
    assert dict(original)==dict(total=1229,odd=652,prime_sum=590,**{"11_times_end":34})
    assert sumdiff[6]==267 and dict(gap6)=={6:218,12:42,24:3,30:4}
    known={7:664579,8:5761455}
    assert sum(x["stats"]["primes"]["total"] for x in rows)==known[mmax]
    assert sum(x["carry_checks"] for x in rows)==known[mmax]-1
    return dict(mmax=mmax,original=dict(original),original_gap6=dict(gap6),original_sumdiff=dict(sumdiff),rows=rows)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--mode",choices=("profile","enumerate"),required=True)
    p.add_argument("--digits",type=int,choices=(7,8),default=7);a=p.parse_args()
    x=[profile(m) for m in (8,9,16,17,32,33,64,65,128,129,256,257)] if a.mode=="profile" else enumerate_primes(a.digits)
    print(json.dumps(dict(mode=a.mode,commit=os.getenv("GITHUB_SHA","local"),python=platform.python_version(),numpy=np.__version__,result=x),indent=2))
