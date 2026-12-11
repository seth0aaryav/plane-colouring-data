"""Independently interpret the compact cores and check their RUP refutations."""
from pathlib import Path
from itertools import combinations,product
from hashlib import sha256
import gzip, json
import numpy as np
from pysat.solvers import Solver
here=Path(__file__).resolve().parent
base=here.parent
n=61006
h=30494
if not __debug__: raise RuntimeError("Assertions required")
read=lambda p:list(map(int,(base/p).read_text().split()))
def contents(p):
    data=p.read_bytes()
    return gzip.decompress(data) if p.suffix==".gz" else data
def digest(p):return sha256(contents(p)).hexdigest()
meta=json.loads((base/'geometry.json').read_text())
for p,expected in meta['hashes'].items():assert digest(base/p)==expected
assert digest(base/'five.colours')==json.loads((base/'independent-audit.json').read_text())['witness_sha256']
seed=read('five.colours')[:n]
assert set(seed)==set(range(4))
terminals=sorted(set(read('cross.txt')))
assert len(terminals)==18
E={tuple(sorted(edge)) for edge in np.load(base/'edges.npy').tolist()}
assert len(E)==352009 and all(seed[x]!=seed[y] for x,y in E)
# Exhibit a spindle. Both diamonds force equal tips in every 3-colouring.
spindle=[13,633,3004,8326,12644,4779,871]
a,b,c,d,e,f,g=spindle
for x,y in [(a,b),(a,c),(b,c),(b,d),(c,d),(a,f),(a,g),(f,g),(f,e),(g,e),(d,e)]:
    assert tuple(sorted([x,y])) in E
assert not any(all(cs[i]!=cs[j] for i,j in combinations(range(7),2)
                   if tuple(sorted([spindle[i],spindle[j]])) in E)
               for cs in product(range(3),repeat=7))
def partition(k):
    parent=list(range(n))
    def find(x):
        while parent[x]!=x:
            parent[x]=parent[parent[x]]
            x=parent[x]
        return x
    pairs=[{0,k},set(range(4))-{0,k}]
    for x,y in E:
        if {seed[x],seed[y]} in pairs:
            a,b=find(x),find(y)
            parent[max(a,b)]=min(a,b)
    roots=[find(x) for x in range(n)]
    names={x:i+1 for i,x in enumerate(sorted(set(roots)))}
    assert len(names)==584
    lit=[names[z]*(1 if seed[z]==seed[i] else -1) for i,z in enumerate(roots)]
    assert all(lit[t]==lit[h] for t in terminals)
    return lit
def verify(k,depth):
    folder=here/f'd{depth}-p{k}'
    first=partition(k)
    def label(r,i):
        return first[i] if r==1 else 585+(r-2)*n+i
    fixed={label(r,h) for r in range(1,depth+1)}
    bad={-label(depth,x) for x in terminals}
    core=folder/'core.cnf.gz'
    lines=contents(core).decode("ascii").splitlines()
    assert lines[0].split()==['p','cnf',str(584+n*(depth-1)),str(len(lines)-1)]
    clauses=[]
    for line in lines[1:]:
        row=list(map(int,line.split()))
        assert row.pop()==0
        clauses.append(row)
        if len(row)==1:
            assert row[0] in fixed
        elif len(row)==18:
            assert set(row)==bad
        else:
            assert len(row)==4
            # The two largest variables refer to a single actual edge at round r.
            p,q,u,v=sorted(row,key=abs)
            r,x=divmod(abs(u)-585,n);s,y=divmod(abs(v)-585,n)
            assert r==s and 0<=r<=depth-2 and (x,y) in E and u*v>0
            allowed={label(r+1,x),label(r+1,y)}
            assert {p,q}==allowed or {-p,-q}==allowed
    # Check each proof step with a different solver from the producer.
    # Ignore deletion lines. Each lemma must follow by unit propagation.
    proof=folder/'lemmas.drat.gz'
    checked=0
    with Solver(name='g3',bootstrap_with=clauses) as checker:
        for line in contents(proof).decode("ascii").splitlines():
            if line.startswith('d '):continue
            ls=list(map(int,line.split()))
            assert ls.pop()==0
            consistent,_=checker.propagate(assumptions=[-x for x in ls])
            assert not consistent, (checked,ls)
            checker.add_clause(ls)
            checked+=1
            if not ls:break
        assert checked and not ls
    return dict(rounds=depth,split=k,core_clauses=len(clauses),rup_steps=checked,
                core_sha256=digest(core),proof_sha256=digest(proof))
if __name__=='__main__':
    reports=[]
    for d in (2,3):
        for k in (1,2,3):
            report=verify(k,d)
            reports.append(report)
            print(d,k,report['core_clauses'],report['rup_steps'],flush=True)
    result=dict(spindle=spindle,components_per_split=584,
                connector_count=len(terminals),verified_rounds=d,checks=reports)
    assert result==json.loads((here/'audit.json').read_text())
    print("Spindle and six recolouring proofs verified")
