import os
# generic multiquadratic field Q(sqrt p for p in PR) ; element = tuple of ints over basis subsets (bitmask), implicit common denominator handled outside
import math, sys
from decimal import Decimal, getcontext
getcontext().prec = 40
PR = [int(x) for x in os.environ.get("MQPR","3,5,11").split(",")]
NB = 1<<len(PR)
def prodmask(m):
    r=1
    for i,p in enumerate(PR):
        if m>>i&1: r*=p
    return r
COEF = [[prodmask(a&b) for b in range(NB)] for a in range(NB)]
SQ = [Decimal(prodmask(m)).sqrt() for m in range(NB)]
SQf = [math.sqrt(prodmask(m)) for m in range(NB)]
def el(**kw):
    v=[0]*NB
    for k,c in kw.items():
        # k like 'one','r3','r15'
        if k=='one': v[0]+=c
        else:
            n=int(k[1:]); m=0
            for i,p in enumerate(PR):
                if n%p==0: m|=1<<i; n//=p
            assert n==1
            v[m]+=c
    return tuple(v)
Z = tuple([0]*NB)
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def sub(x,y): return tuple(a-b for a,b in zip(x,y))
def smul(x,k): return tuple(a*k for a in x)
def mul(x,y):
    v=[0]*NB
    for a in range(NB):
        xa=x[a]
        if not xa: continue
        for b in range(NB):
            yb=y[b]
            if yb: v[a^b]+=xa*yb*COEF[a][b]
    return tuple(v)
def fv(x): return sum(c*SQf[m] for m,c in enumerate(x) if c)
def dv(x): return sum(Decimal(c)*SQ[m] for m,c in enumerate(x) if c)
def cmul(z,w):
    (a,b),(c,d)=z,w
    return (sub(mul(a,c),mul(b,d)), add(mul(a,d),mul(b,c)))
def cadd(z,w): return (add(z[0],w[0]), add(z[1],w[1]))
def cscale(z,k): return (smul(z[0],k), smul(z[1],k))
def sign(x):
    # exact sign: zero check exact, else float/decimal
    if all(c==0 for c in x): return 0
    v=dv(x)
    return 1 if v>0 else -1
def inside(z, den, R2):
    # |z/den|^2 <= R2 (Fraction)
    n = add(mul(z[0],z[0]), mul(z[1],z[1]))
    p,q = R2.numerator, R2.denominator
    diff = sub(el(one=p*den*den), smul(n,q))
    return sign(diff) >= 0
