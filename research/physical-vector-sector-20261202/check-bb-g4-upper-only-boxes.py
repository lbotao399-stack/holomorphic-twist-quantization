#!/usr/bin/env python3
"""Same-color lower-sewing exclusions and the six upper-only g4 box coefficients."""
from collections import defaultdict,Counter
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import permutations
from math import prod
from pathlib import Path
import argparse,json
import sympy as S
d=Path(__file__).resolve().parent
F=SourceFileLoader("five_reduction",str(d/"bmhv-five-route-master-probe.py")).load_module()
P=((1,0,0,0),(0,1,0,0),(0,0,1,0),(1,2,3,0))
Z=(0,0,0,0)
PROBE=(1,1,2,2)
A=("source-minus","bulk-plus","bulk-minus","vector")

def add(p,q):
    return tuple(x+y for x,y in zip(p,q))

def route_of(mom):
    rt=[Z]
    for p in mom:rt.append(add(rt[-1],p))
    return tuple(rt)

def classes():
    full=F.sq(route_of(P)[-1],Z)
    assert full==29
    assert max(F.sq(route_of(order[:-1])[-1],Z) for order in permutations(P))==26
    interior=defaultdict(set)
    endpoints=set()
    for prm in permutations(range(4)):
        p=route_of([P[j] for j in prm])
        for k in range(5):
            r=p[:k]+p[k+1:]
            key=F.scalar_symbol(r)
            if k in (0,4):endpoints.add(key)
            else:interior[key].add(tuple(sorted(prm[k-1:k+1])))
    assert len(interior)==18 and len(endpoints)==10 and not (endpoints & interior.keys())
    assert all(len(x)==1 for x in interior.values())
    pairs=Counter(next(iter(v)) for v in interior.values())
    assert len(pairs)==6 and set(pairs.values())=={3}
    assert all("29" in z.name.split("_")[1:] for z in interior)
    assert not any("29" in z.name.split("_")[1:] for z in endpoints)
    ratios=[]
    for z in sorted(interior.keys()|endpoints,key=str):
        a,b,c,d0,e,f=map(int,z.name.split("_")[1:])
        p=sorted([a*f,b*e,c*d0])
        ratios.append((S.Rational(p[1],p[0]),S.Rational(p[2],p[0])))
    assert len(ratios)==len(set(ratios))==28
    result={str(z):next(iter(x)) for z,x in sorted(interior.items(),key=lambda v:str(v[0]))}
    selected={z:pair for z,pair in result.items() if PROBE[pair[0]]==PROBE[pair[1]]}
    assert len(selected)==6
    return result,selected

@lru_cache(None)
def coefficients(r):
    assert len(r)==4 and all(p[3]==0 for p in r)
    p0=S.Matrix(r[0])
    d=[S.Matrix(t)-p0 for t in r[1:]]
    eye=S.Matrix([[v[j] for j in range(3)] for v in d])
    b=S.Matrix([(p0.dot(p0)-S.Matrix(t).dot(S.Matrix(t)))/2 for t in r[1:]])
    ell=eye.inv()*b
    rho=-sum((ell[j]+p0[j])**2 for j in range(3))
    assert rho
    return tuple(ell),rho

def unit_cut(r,row):
    ell,rho=coefficients(r)
    return S.expand(sum(z*prod(x**e for x,e in zip(ell,k[:3]))*rho**(k[3]//2)
                        for k,z in row if k[3]%2==0))

def top(raw,keys):
    out=defaultdict(lambda:S.Integer(0))
    for r,poly in raw:
        r=tuple(map(tuple,r))
        assert len(set(r))==len(r)
        if len(r)==5:
            weights=F.affine_pinches(r)
            assert weights
            pinches=[(r[:i]+r[i+1:],x) for i,x in enumerate(weights)]
        elif len(r)==4:pinches=[(r,S.Integer(1))]
        else:continue
        for p,weight in pinches:
            name=F.scalar_symbol(p)
            if str(name) in keys:
                out[name]+=weight*unit_cut(p,[(tuple(k),S.sympify(z)) for k,z in poly])
    return out

def master_keys():
    _,k=classes()
    keys=tuple(map(S.Symbol,k))
    # These two computed families are the nonzero partial sum to be cancelled.
    a=json.loads((d/"out/bb-g4-ordinary-gluino-pair-combined-0.json").read_text())
    b=json.loads((d/"out/bb-g4-transverse-anti-combined-0.json").read_text())
    residue=S.expand(S.sympify(a["finite"])+S.sympify(b["finite"]))
    tgt={z:residue.coeff(z) for z in keys}
    assert all(tgt.values())
    return keys,tgt

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--targets",action="store_true")
    p.add_argument("--chains",action="store_true")
    p.add_argument("--all-interior",action="store_true")
    p.add_argument("--endpoints",action="store_true")
    a=p.parse_args()
    classes_all,k=classes()
    keys,partial=master_keys()
    ans={"full_transfer_classes":classes_all,
         "upper_only_partial_coefficients":{str(z):[k[str(z)],str(partial[z])] for z in keys}}
    # Compare the fast maximal box cut to complete tensor reduction on real numerators.
    for i in (1,2,3):
        base=d/"out"/f"bb-g4-gluino-pair-{i}-0"
        raw=json.loads(base.with_suffix(".raw.json").read_text())
        old=S.sympify(json.loads(base.with_suffix(".json").read_text())["finite"])
        observed=top(raw,k)
        assert all(S.expand(observed[z]-old.coeff(z))==0 for z in keys),i
    print("18 exact checks of actual gluino numerators versus full tensor reduction.",flush=True)
    if not a.targets:
        sums=partial.copy()
        if a.all_interior or a.endpoints:
            assert not (a.endpoints and a.chains)
            if a.endpoints:
                k=defaultdict(set)
                for prm in permutations(range(4)):
                    r=route_of([P[j] for j in prm])
                    k[str(F.scalar_symbol(r[1:]))].add(prm[0])
                    k[str(F.scalar_symbol(r[:-1]))].add(prm[-1])
                assert len(k)==10 and not set(classes_all)&k.keys()
                ans["endpoint_possible_source_spectators"]={z:sorted(j) for z,j in sorted(k.items())}
            else:k=classes_all
            keys=tuple(map(S.Symbol,sorted(k)))
            x=[json.loads((d/"out"/n).read_text())["finite"] for n in (
                "bb-g4-ordinary-gluino-pair-combined-0.json","bb-g4-transverse-anti-combined-0.json")]
            residue=S.expand(sum(map(S.sympify,x)))
            sums={z:residue.coeff(z) for z in keys}
        ans["remaining_upper"]={}
        for fam in A:
            base=d/"out"/f"bb-g4-upper-{fam}-0.raw.json"
            if a.chains and fam in ("vector","bulk-plus"):
                base=d/"out"/f"bb-g4-upper-{fam}-0-chain.raw.json"
            if not base.exists():
                base=d/"out"/f"bb-g4-upper-{fam}-0-interior.raw.json"
            nums=top(json.loads(base.read_text()),k)
            ans["remaining_upper"][fam]={str(z):str(nums[z]) for z in keys}
            for z in keys:sums[z]+=nums[z]
        ans["full_upper_residual"]={str(z):str(S.expand(sums[z])) for z in keys}
        only=tuple(map(S.Symbol,ans["upper_only_partial_coefficients"]))
        if not a.endpoints:ans["all_six_cancel"]=all(S.expand(sums[z])==0 for z in only)
        if a.endpoints:ans["bulk_cancellation_targets"]={str(z):str(-S.expand(sums[z])) for z in keys}
        if a.all_interior:
            ans["lower_source_cancellation_targets"]={str(z):str(-S.expand(sums[z]))
                                                      for z in keys if z not in only}
    name=("bb-g4-upper-only-box-targets.json" if a.targets else
          "bb-g4-upper-endpoint-targets.json" if a.endpoints else
          "bb-g4-upper-full-transfer-targets.json" if a.all_interior else
          "bb-g4-upper-only-box-chains.json" if a.chains else "bb-g4-upper-only-box-closure.json")
    (d/"out"/name).write_text(json.dumps(ans,indent=1)+"\n")
    print(json.dumps(ans["upper_only_partial_coefficients"],indent=1),flush=True)
    if not a.targets:
        print("Remaining upper coefficients:",ans["remaining_upper"],flush=True)
        print("Full upper residual:",ans["full_upper_residual"],flush=True)
        if not a.endpoints:assert ans["all_six_cancel"],ans["full_upper_residual"]

if __name__=="__main__":main()
