"""Integer certificate of 2.197 f <= Lf <= 2.198 f for decimal digit parity.
NumPy needed. Floating point initialization proposes a candidate only.
"""
import numpy as np
from fractions import Fraction
from math import factorial
S=10**8
n=1000
N=100000
x=np.linspace(0,1,n+1)
y=(x[None,:]+np.arange(10)[:,None])/10
h=10*np.abs(np.sinc(10*(y-.5))/np.sinc(y-.5))
f=np.ones(n+1)
for _ in range(10):
    g=(h*np.interp(y,x,f)).mean(axis=0)
    f=g/g[0]
a=np.rint(S*f).astype(np.int64)
assert a[0]==a[-1]
assert a.min()>=S and a.max()<=22*S//10
assert n*np.abs(np.diff(a)).max()<=42*S//10
def interp_num(t,den):
    idx, rem=np.divmod(t*n,den)
    j=np.minimum(idx,n-1)
    rem=np.where(idx==n,den,rem)
    return a[j]*(den-rem)+a[j+1]*rem
C=10**9
PI=3141592654
def atan_bounds(q):
    z=sum((Fraction((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(16)),Fraction(0))
    return z,z+Fraction(1,33*q**33)
l5,u5=atan_bounds(5); l239,u239=atan_bounds(239)
assert Fraction(PI,C)-Fraction(1,2*C) < 16*l5-4*u239
assert 16*u5-4*l239 < Fraction(PI,C)+Fraction(1,2*C)
coef=[int(round(Fraction((-1)**k*C,factorial(2*k)))) for k in range(9)]
def cos_scaled(u,den):
    v=np.abs((u+den)%(2*den)-den)
    sign=np.where(2*v>den,-1,1)
    v=np.minimum(v,den-v)
    z=(v*PI)//den
    zz=(z*z)//C
    p=np.full_like(v,coef[-1])
    for c in coef[-2::-1]:
        assert np.abs(p).max()<=2*C and zz.max()<=2468000000
        p=(p*zz)//C+c
    return sign*p
i=np.arange(N+1,dtype=np.int64)
D=10*N
Fnum=interp_num(i,N)
Ffloor=Fnum//N
rhs=2198*Ffloor
Floceil=(Fnum+N-1)//N
lhs=2197*Floceil
acc=np.zeros_like(i)
acc_lo=np.zeros_like(i)
for j in range(10):
    t=i+j*N
    cs=np.zeros_like(i)
    for k in range(5): cs+=cos_scaled((2*k+1)*(2*t-D),2*D)
    Hupper=2*np.abs(cs)+40000
    Hlower=np.maximum(2*np.abs(cs)-40000,0)
    Fupper=(interp_num(t,D)+D-1)//D
    Flower=interp_num(t,D)//D
    assert Hupper.max()<11*C and Fupper.max()<=3*S
    term=Hupper*Fupper
    assert term.min()>=0 and np.all(acc<=np.iinfo(np.int64).max-term)
    acc+=term
    acc_lo+=Hlower*Flower
assert np.all(acc<=np.iinfo(np.int64).max-(10*C-1))
Tfceil=(acc+10*C-1)//(10*C)
margin=rhs-1000*Tfceil
margin_lo=1000*(acc_lo//(10*C))-lhs
assert min(margin.min(),margin_lo.min())>23000000
print('candidate range:',a.min()/S,a.max()/S)
print('candidate Lipschitz:',n*np.abs(np.diff(a)).max()/S)
print('grid points:',len(i))
print('certified minimum grid margin:',margin.min()/(1000*S))
print('certified lower grid margin:',margin_lo.min()/(1000*S))
print('certified continuous margin >=',min(margin.min(),margin_lo.min())/(1000*S)-46/(2*N))
print('PASS: 2.197 f <= Lf <= 2.198 f on [0,1]')
