"""Exact reflection verification. The numeric angle only selects a root bracket."""
import math,json,sys,hashlib,itertools
from pathlib import Path
import numpy as np
from math import gcd,isqrt
assert __debug__
out=Path(__file__).resolve().parent
root=out.parent/'mirror'
n=61006;hub=30494;D=15552
S=10**20;Q=10**45;G=10**8
R=(1,3,11,33);roots=[isqrt(r*Q**2) for r in R]
meta=json.loads((root/'geometry.json').read_text())
for f,d in meta['hashes'].items():assert hashlib.sha256((root/f).read_bytes()).hexdigest()==d
P=np.loadtxt(root/'side.txt',dtype=np.int64).tolist()
E=np.load(root/'edges.npy')
colour=np.loadtxt(root/'five.colours',dtype=int)[:n]
assert np.all(colour[E[:,0]]!=colour[E[:,1]])
report=json.loads((out/'geometry.json').read_text())
sign=report['mode']
theta=report['theta_hint']
bridges=np.loadtxt(out/'cross.txt',dtype=int).tolist()
assert len(bridges)==84
assert sign==-1
def mul(f,g):
    p=[0]*4
    for i,x in enumerate(f):
        for j,y in enumerate(g):p[i^j]+=x*y*gcd(R[i],R[j])
    return p
def add(*args):return [sum(t) for t in zip(*args)]
def neg(f):return [-x for x in f]
def vec(i):
    a,b,c,d=P[i]
    return [a,0,0,b],[0,c,d,0]
def eq(i,j):
    x,y=vec(i);u,v=vec(j)
    # 2 p dot R(theta) conjugate(q) = |p|^2+|q|^2-D^2
    a=add(mul(x,u),neg(mul(y,v)))
    b=add(mul(y,u),mul(x,v))
    c=add(mul(x,x),mul(y,y),mul(u,u),mul(v,v),[-D*D,0,0,0])
    return add(a,a,neg(c)),add(b,b,b,b),neg(add(a,a,c))
def interval(f):
    z=sum(x*y for x,y in zip(f,roots))
    return z+sum(min(0,t) for t in f),z+sum(max(0,t) for t in f)
A,B,C=eq(*bridges[0])
def side(t):
    f=[a*S*S+b*S*t+c*t*t for a,b,c in zip(A,B,C)]
    l,h=interval(f)
    assert h<0 or l>0
    return 1 if l>0 else -1
u=round(math.tan(math.radians(theta/2))*S)
l=u-10**13;h=u+10**13
assert 0<l<h<S and side(l)!=side(h)
while l+1<h:
    m=(l+h)//2
    if side(m)==side(l):l=m
    else:h=m
assert side(l)!=side(h) and any(A)
for i,j in bridges:
    d,e,f=eq(i,j)
    assert mul(A,e)==mul(B,d) and mul(A,f)==mul(C,d)
    assert colour[i]==colour[j]==colour[hub]==0
co=(S*S-l*l)*S//(S*S+l*l)
si=2*l*S*S//(S*S+l*l)
# Both trig functions have derivative bounded by 2 on [0,1].
def scaled(f):
    lo,hi=interval(f)
    a=lo*S//(D*Q)
    assert hi*S<=(a+2)*D*Q
    return a
base=[];other=[]
for i in range(n):
    x,y=map(scaled,vec(i));assert max(abs(x),abs(y))<=S+2
    base.append((x,y));other.append(((x*co+y*si)//S,(x*si-y*co)//S))
# Each coordinate error is < 20/S, including roots, trig and flooring.
center=(co+S,si)
cx,cy=[a//20000 for a in center]
rad=max((abs(x-cx)+20)**2+(abs(y-cy)+20)**2 for x,y in base+other)
assert rad<S*S
def grid(z):
    return np.array([((x*G+S//2)//S,(y*G+S//2)//S) for x,y in z],np.int64)
X=grid(base);Y=grid(other)
assert len(set(map(tuple,np.concatenate((X,Y)).tolist())))==2*n-1
assert P[hub]==[0,0,0,0]
print('certified radial bound',rad,'/',S*S,'declared bridges',len(bridges),flush=True)
# Exhaustive integer scan. Rounding error < one grid unit per coordinate.
x,y=Y.T.copy()
assert max(abs(int(t)) for t in np.concatenate([X,Y]).ravel().tolist())<2*G
candidates=set()
for i,(a,b) in enumerate(X.tolist()):
    if i==hub:continue
    ds=(x-a)**2+(y-b)**2
    for j in np.flatnonzero((ds>=(G-3)**2)&(ds<=(G+3)**2)).tolist():
        if j!=hub:candidates.add((i,j))
assert set(map(tuple,bridges))<=candidates
extra=[]
for i,j in sorted(candidates-set(map(tuple,bridges))):
    x,y=base[i];u,v=other[j]
    near=(max(0,abs(x-u)-40)**2+max(0,abs(y-v)-40)**2<=S*S<=(abs(x-u)+40)**2+(abs(y-v)+40)**2)
    if near:
        d,e,f=eq(i,j)
        assert mul(A,e)==mul(B,d) and mul(A,f)==mul(C,d),(i,j)
        extra.append([i,j])
L=bridges+extra
assert not extra
assert len({i for i,j in L})==len(L)==len({j for i,j in L})
assert sorted(L)==sorted([j,i] for i,j in L)
assert all(colour[i]==colour[j]==0 for i,j in L)
# Recolour one independent set of ports with a fifth label.
col=colour.copy()
for i,j in L:col[j]=4
assert np.all(col[E[:,0]]!=col[E[:,1]]) and all(colour[i]!=col[j] for i,j in L)
assert np.concatenate([colour,np.delete(col,hub)]).astype(np.uint8).tobytes()==(out/'five.bin').read_bytes()
result=dict(mode=sign,theta_hint=theta,polynomial=[A,B,C],tan_half_numerator=[l,h],scale=S,
    centre_numerator=[cx,cy],radius_squared_upper_numerator=rad,radius_squared_denominator=S*S,
    vertices=2*n-1,edges=2*len(E)+len(L),cross=len(L),candidates=len(candidates),extra=len(extra))
assert result==report
print('PASS geometry, 84 bridges and full colour assignment')
