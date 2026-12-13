"""Independent combinatorial verifier. Requires the geometry report from geometry.py."""
from pathlib import Path
from pysat.solvers import Minisat22
import sys,gzip,numpy as np,itertools,json
from hashlib import sha256
assert __debug__
D=Path(__file__).resolve().parent
R=D.parent/'mirror'
H=30494;N=61006
read=lambda p:list(map(int,p.read_text().split()))
C=read(R/'five.colours')[:N]
E=np.load(R/'edges.npy').tolist()
L=np.loadtxt(D/'cross.txt',dtype=int).tolist()
T=sorted(set(read(D/'cross.txt')))
assert len(L)==len(T)==84 and len(E)==352009
assert sorted(L)==sorted([j,i] for i,j in L)
assert len(set(C))==4 and C[H]==0 and all(C[i]!=C[j] for i,j in E)
# Independently replay the 5-colouring on the full reconstructed list.
F=list((D/'five.bin').read_bytes())
assert len(F)==2*N-1 and set(F)==set(range(5))
other=lambda i:H if i==H else N+i-int(i>H)
assert all(F[i]!=F[j] and F[other(i)]!=F[other(j)] for i,j in E)
assert all(F[i]!=F[other(j)] for i,j in L)
# Spindle on the original half
sp=[13,633,3004,8326,12644,4779,871]
es=[(sp.index(i),sp.index(j)) for i,j in E if i in sp and j in sp]
assert not any(all(a[i]!=a[j] for i,j in es) for a in itertools.product(range(3),repeat=7))
for k in range(1,4):
    parent=list(range(N))
    def find(i):
        while i!=parent[i]:
            parent[i]=parent[parent[i]]
            i=parent[i]
        return i
    for i,j in E:
        if (C[i] in (0,k))==(C[j] in (0,k)):
            x,y=find(i),find(j)
            parent[max(x,y)]=min(x,y)
    roots=[find(i) for i in range(N)]
    ids={v:i+1 for i,v in enumerate(sorted(set(roots)))}
    assert len(ids)==584
    b=[ids[v] if C[v]==C[i] else -ids[v] for i,v in enumerate(roots)]
    assert all(b[i]==b[H] for i in T)
    with Minisat22() as check:
        check.add_clause([b[H]]);check.add_clause([585+H])
        check.add_clause([-585-i for i in T])
        for i,j in E:
            if b[i]==-b[j]:continue
            for s,t in itertools.product((1,-1),repeat=2):
                check.add_clause(list(set((s*b[i],s*b[j],t*(585+i),t*(585+j)))))
        name=D/f'pair-{k}.rup.gz'
        n=0;end=False
        with gzip.open(name,'rt') as proof:
            for line in proof:
                row=list(map(int,line.split()))
                assert row.pop()==0 and all(0<abs(x)<=N+584 for x in row)
                ok,_=check.propagate(assumptions=[-v for v in row])
                assert not ok,(k,n,row)
                n+=1
                if not row:
                    end=True;break
                check.add_clause(row)
        assert end
        print(k,n,sha256(name.read_bytes()).hexdigest(),flush=True)
print('PASS spindle, all 704102 edge constraints, three two-round proofs')
