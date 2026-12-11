"""Independent verification in Q(sqrt(3),sqrt(11),sqrt(7)) of the full placement."""
import hashlib
import json
from math import gcd, isqrt
from fractions import Fraction
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
RAD = [1,3,11,33,7,21,77,231]
SCALE = 2**52
ROOTS = [isqrt(r*SCALE**2) for r in RAD]
GRID = 2**23
DEN = 15552*128


def verify_coordinates():
    # Expand both copies in the full field, keeping exactly one origin.
    side = np.loadtxt(HERE/"side.txt",dtype=np.int64)
    n = len(side)
    points = np.zeros((2*n,16),dtype=np.int64)
    points[:n,[0,3,9,10]] = 128*side
    points[n:,[0,3,9,10]] = side*np.array([47,47,-47,-47])
    points[n:,[12,15,5,6]] = 45*side
    origin, = np.flatnonzero((side==0).all(axis=1))
    points = np.delete(points,n+origin,axis=0)
    assert len({row.tobytes() for row in points}) == len(points) == 122011
    assert 16*max(RAD)*(2*int(abs(points).max()))**2 < 2**63
    coords=[]
    largest=0
    for point in points.tolist():
        integer=[]
        distance=0
        for i in (0,8):
            coeff=point[i:i+8]
            # Subtract the centre before squaring, in the exact radical basis.
            shifted=[a*160000 for a in coeff]
            shifted[4 if not i else 0]-=DEN*(5 if not i else 9)
            low=sum(a*r+min(a,0) for a,r in zip(shifted,ROOTS))
            high=sum(a*r+max(a,0) for a,r in zip(shifted,ROOTS))
            distance+=max(abs(low),abs(high))**2
            q=round(Fraction((low+high)*GRID,2*SCALE*160000*DEN))
            assert (q-1)*SCALE*160000*DEN<=low*GRID<=high*GRID<=(q+1)*SCALE*160000*DEN
            integer.append(q)
        coords.append(integer)
        largest=max(largest,distance)
    upper=Fraction(largest,(SCALE*160000*DEN)**2)
    assert upper<1
    return points, np.asarray(coords,dtype=np.int64), upper


def verify_edges(points,coords):
    # The two grid errors per endpoint give displacement error < 3.
    x,y=coords.T.copy()
    assert max(abs(x).max(),abs(y).max())<2**27
    actual=set()
    for start in range(0,len(points),2048):
        pairs=[]
        for i in range(start,min(start+2048,len(points))):
            q=(x[i+1:]-x[i])**2+(y[i+1:]-y[i])**2
            pairs.extend((i,int(j)) for j in np.flatnonzero((q>=(GRID-3)**2)&(q<=(GRID+3)**2))+i+1)
        if not pairs:continue
        pairs=np.array(pairs)
        diff=points[pairs[:,0]]-points[pairs[:,1]]
        sq=np.zeros((len(diff),8),dtype=np.int64)
        for i,a in enumerate(RAD):
            for j,b in enumerate(RAD):
                sq[:,i^j]+=gcd(a,b)*(diff[:,i]*diff[:,j]+diff[:,i+8]*diff[:,j+8])
        ok=(sq[:,0]==DEN*DEN)&(sq[:,1:]==0).all(axis=1)
        actual.update(map(tuple,pairs[ok].tolist()))
    return actual


def main():
    if not __debug__: raise RuntimeError("Assertions required")
    meta=json.loads((HERE/"geometry.json").read_text())
    n=meta["side_vertices"]
    hub=meta["hub"]
    pts,grid,radius=verify_coordinates()
    assert n==61006 and hub==30494 and not pts[hub].any()
    print("All points enclosed",flush=True)
    actual=verify_edges(pts,grid)
    def other(v):
        return hub if v==hub else n+v-int(v>hub)
    side=np.load(HERE/"edges.npy").tolist()
    link=np.loadtxt(HERE/"cross.txt",dtype=np.int64).tolist()
    expected={tuple(pair) for pair in side}
    expected.update(tuple(sorted((other(a),other(b)))) for a,b in side)
    expected.update((a,other(b)) for a,b in link)
    assert actual==expected and len(actual)==704036
    tips=meta["tips"]
    assert all((tips[i],other(tips[2-i])) in actual for i in range(3))
    assert len(link)==len({a for a,b in link})==18 and all(a!=hub for a,b in link)
    assert sorted(link)==sorted([b,a] for a,b in link)
    cs=list(map(int,(HERE/"five.colours").read_text().split()))
    assert len(cs)==len(pts) and set(cs)==set(range(5))
    assert all(cs[u]!=cs[v] for u,v in actual)
    report=dict(vertices=len(pts),unit_edges=len(actual),independent_geometry="PASS",
                five_colour_conflicts=0,classes=[cs.count(c) for c in range(5)],
                squared_radius_upper_bound=str(radius),reflection_cross_edges=len(link),
                witness_sha256=hashlib.sha256((HERE/"five.colours").read_bytes()).hexdigest())
    assert report == json.loads((HERE/"independent-audit.json").read_text())
    print(report,flush=True)

if __name__=="__main__":
    main()
