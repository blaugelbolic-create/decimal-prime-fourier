"""Floating-point falsification scan, not an interval certificate."""
import json, math
import numpy as np
def main():
    lam=1/math.tan(math.pi/22)
    # Test all reduced frequencies with denominators <=400 coprime to ten.
    rows=[]; worst=0.; cases=0
    for q in range(1,401):
        if math.gcd(q,10)!=1: continue
        r=np.array([r for r in range(q) if math.gcd(r,q)==1],dtype=np.int64)
        if q==1: continue
        x=r.copy(); logprod=np.zeros(len(r)); best=-1e100
        for m in range(1,65):
            phase=2j*np.pi*x/q
            h=np.abs(sum((-1)**d*np.exp(d*phase) for d in range(10)))
            logprod+=np.log(np.maximum(h,1e-300))
            excess=logprod-m*math.log(lam)
            worst=max(worst,float(excess.max()))
            assert excess.max()<=math.log(10/lam)+1e-8
            cases+=len(r)
            x=(10*x)%q
        keep=(q!=11)|( (r!=5)&(r!=6) )
        if np.any(keep):
            ix=np.where(keep)[0][np.argmax(logprod[keep])]
            rows.append(dict(q=q,r=int(r[ix]),geometric_mean=float(np.exp(logprod[ix]/64))))
    print(json.dumps(dict(cases=cases,worst_log_excess=worst,top=sorted(rows,key=lambda x:x["geometric_mean"],reverse=True)[:30]),indent=2))
if __name__=="__main__": main()
