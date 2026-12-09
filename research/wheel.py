"""Exact integer digit DP; no floating point enters the counts."""
import json
from math import gcd, prod
from collections import defaultdict

def counts(m, a, M):
    d = {(a % M, a % 2): 1}
    for _ in range(m):
        nxt = defaultdict(int)
        for (r, s), v in d.items():
            for z in range(10):
                nxt[( (10*r+z)%M, (s+z)%2 )] += v
        d = nxt
    return tuple(sum(v for (r,s),v in d.items() if s==p and gcd(r,M)==1) for p in (0,1))

def brute(m,a,M):
    out=[0,0]
    for n in range(a*10**m,(a+1)*10**m):
        if gcd(n,M)==1:
            out[sum(map(int,str(n)))%2]+=1
    return tuple(out)

def ramanujan_check(M):
    # For q=11, units modulo M map equally onto the ten units mod 11.
    # This proves c_M(5M/11)/phi(M)=-1/10 by root orthogonality.
    c=[0]*11
    for r in range(M):
        if gcd(r,M)==1: c[(5*r)%11]+=1
    assert c[0]==0 and len(set(c[1:]))==1 and c[1]>0
    return c[1]

def main():
    rows=[]; checks=0
    for M in (30,330,2310,4290,30030):
        if M%11==0: ramanujan_check(M); checks+=1
        for m in range(1,4):
            for a in range(1,10):
                assert counts(m,a,M)==brute(m,a,M)
                checks+=1
        # exact large-scale counts for modest moduli
        if M>4290: continue
        for m in range(1,13):
            for a in range(1,10):
                even,odd=counts(m,a,M)
                rows.append(dict(M=M,m=m,a=a,even=even,odd=odd,excess=odd-even))
    print(json.dumps(dict(exact_checks=checks,rows=rows),indent=2))
if __name__=="__main__": main()
