import sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from mq import *
# hexagon vertices numerators over 2
HEX=[(el(one=2),Z),(el(one=1),el(r3=1)),(el(one=-1),el(r3=1)),(el(one=-2),Z),(el(one=-1),el(r3=-1)),(el(one=1),el(r3=-1))]
ROTH=(el(r33=1),el(r3=1))     # half arccos(5/6), over 6
ROTHi=(el(r33=1),el(r3=-1))
ROTD=(el(one=7),el(r15=1))     # arccos(7/8), over 8
def base(G):
    # returns list of vertex numerators and denominator
    if G=='H': return [(Z,Z)]+[v for v in HEX], 2
    if G=='D':
        pts=[(Z,Z)]+[cscale(v,8) for v in HEX]+[cmul(v,ROTD) for v in HEX]
        return pts, 16
def Gm(G,m):
    pts,den=base(G)
    M=6**m
    out=set()
    for v in pts:
        for j in range(-m,m+1):
            z=v; r=ROTH if j>0 else ROTHi
            for _ in range(abs(j)): z=cmul(z,r)
            z=cscale(z,6**(m-abs(j)))
            out.add(z)
    return out, den*M
def nGm(n,G,m,R2=None,mode='end'):
    B,den=Gm(G,m)
    S=set(B)
    for k in range(1,n):
        T=set()
        for a in S:
            for b in B:
                z=cadd(a,b)
                if mode=='step' and R2 is not None and not inside(z,den,R2): continue
                T.add(z)
        S=T
        print(' step',k+1,len(S),file=sys.stderr)
    if R2 is not None: S={z for z in S if inside(z,den,R2)}
    return S,den
if __name__=='__main__':
    n=int(sys.argv[1]); G=sys.argv[2]; m=int(sys.argv[3]); R2=Fraction(sys.argv[4]); mode=sys.argv[5]; out=sys.argv[6]
    S,den=nGm(n,G,m,R2,mode)
    print('final',len(S),'den',den,file=sys.stderr)
    with open(out,'w') as f:
        f.write('%d\n'%den)
        for z in S: f.write(' '.join(map(str,z[0]+z[1]))+'\n')
