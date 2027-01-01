from math import gcd, comb

# Independent residue DP with exact integer moments (no full histograms).
def stats(m,K=2):
    a={(0,0):[1]+[0]*K}
    for j in range(m):
        b={}
        for (s,r),v in a.items():
            for d in ((1,3,7,9) if j==0 else range(1,10) if j==m-1 else range(10)):
                z=b.setdefault(((s+d)%6,(r+(-1)**j*d)%11),[0]*(K+1))
                for k in range(K+1):
                    z[k]+=sum(comb(k,i)*v[i]*d**(k-i) for i in range(k+1))
        a=b
    T=sum((-1)**(s+1)*(1-11*(r==0))*v[0] for (s,r),v in a.items() if s%3)
    U=sum((-1)**(s+1)*(1-11*(r==0))*v[0] for (s,r),v in a.items())
    M=[sum((1-11*(r==0))*v[k] for (s,r),v in a.items() if s%3) for k in range(K+1)]
    return T,U,M

p=[1,9,6,-42,-7,1]
q=[-11,165,-462,330,-55,1]
pq=[sum(p[i]*q[j] for i in range(6) for j in range(6) if i+j==k) for k in range(11)]
rows={m:stats(m) for m in list(range(2,101))+[128,129,256,257,512,513]}
# Independent streaming check. Keep all possible leading digits in the
# prefix state, subtract leading zero only when reading out a length.
# For each parity the two-digit transition is fixed and linear over Q
# on 6*11*3 coordinates. Leading-zero removal and residue weights are
# fixed linear readouts of that parity's prefix. Adding 1,m,m^2 costs
# three coordinates. Cayley-Hamilton therefore propagates 201 initial
# zeros of each discrepancy, including fixed linear combinations of
# shifted readouts. This argument concerns the fixed wheel only.
def stream(limit):
    state = {(0, 0): (1, 0, 0)}
    for j in range(limit):
        nxt = {}
        for (s, r), (a, b, c) in state.items():
            for d in ((1, 3, 7, 9) if j == 0 else range(10)):
                key = ((s + d) % 6, (r + (-1)**j * d) % 11)
                x, y, z = nxt.get(key, (0, 0, 0))
                nxt[key] = (x + a, y + b + d*a, z + c + 2*d*b + d*d*a)
        if j:
            t = u = 0
            moments = [0]*3
            for (s, r), vector in nxt.items():
                prev = state.get((s, r), (0, 0, 0))
                weight = -10 if r == 0 else 1
                signed = (1 if s % 2 else -1)*weight*(vector[0]-prev[0])
                u += signed
                if s % 3:
                    t += signed
                    for k in range(3):
                        moments[k] += weight*(vector[k]-prev[k])
            yield j+1, (t, u, moments)
        state = nxt


if not __debug__:
    raise RuntimeError("Run with assertions enabled")
dimension = 6*11*3 + 3
last = 3 + 2*(dimension - 1 + len(pq) - 1)
streamed = dict(stream(last))
for m in rows.keys() & streamed.keys():
    assert rows[m] == streamed[m], m
rows.update(streamed)
for m,(t,u,v) in rows.items():
    assert v[0]==(-1)**m*2
    assert v[1]==(9*m+40 if m%2==0 else 113-9*m)
    assert 4*v[2]==(-(6075*m*m-37998*m+49816) if m%2==0 else (6075*m*m-58572*m+133561))
    if m%2:assert u==0
for m in range(3,3+2*dimension,2):assert sum(p[i]*rows[m+2*i][0] for i in range(6))==0
for m in range(2,2+2*dimension,2):assert sum(pq[i]*rows[m+2*i][0] for i in range(11))==0
for m in range(2,6):
    t=u=0;v=[0]*3
    for n in range(10**(m-1),10**m):
        if gcd(n,10)!=1:continue
        s=sum(map(int,str(n)));c=1-11*(n%11==0)
        u+=(-1)**(s+1)*c
        if s%3:
            t+=(-1)**(s+1)*c
            for k in range(3):v[k]+=c*s**k
    assert (t,u,v)==rows[m]
print('lengths',len(rows),'moment checks',3*len(rows),'odd zero checks',sum(m%2 for m in rows),'odd recurrence',len(range(3,3+2*dimension,2)),'even recurrence',len(range(2,2+2*dimension,2)),'enumeration',4)
print('odd first terms',[rows[m][0] for m in range(3,14,2)])
print('even first terms',[rows[m][0] for m in range(2,13,2)])
print('polynomial product',pq)
