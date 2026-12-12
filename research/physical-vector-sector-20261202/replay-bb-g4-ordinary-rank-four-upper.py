#!/usr/bin/env python3
"""Replay one ordinary upper family at a nondegenerate, channel-separated point."""
import argparse
from collections import defaultdict
import hashlib
from importlib.machinery import SourceFileLoader
from itertools import combinations, permutations
import json
from pathlib import Path

import numpy as np
import sympy as S

HERE = Path(__file__).resolve().parent
U = SourceFileLoader("upper_rank_four", str(HERE / "check-bb-g4-ordinary-remaining-upper.py")).load_module()
F = U.F
MOM = ((1,0,2,0), (0,1,0,0), (1,-1,1,0), (0,1,0,4))
POL = ((0,0,1,0), (1,0,0,1), (0,1,1,-1), (0,0,1,1))
ZERO = (0,)*4

def add(a,b):
    return tuple(x+y for x,y in zip(a,b))

def geometry(mom=MOM):
    scal = {}
    for mask in range(1,16):
        total = ZERO
        for j,p in enumerate(mom):
            if mask >> j & 1:
                total = add(total,p)
        scal[mask] = sum(t*t for t in total)
    triangle_support = defaultdict(set)
    endpoint = set()
    interior = set()
    for perm in permutations(range(4)):
        paths = [ZERO]
        masks = [0]
        for j in perm:
            paths.append(add(paths[-1],mom[j]))
            masks.append(masks[-1] | (1 << j))
        for indices in combinations(range(5),3):
            a,b,c = indices
            label = tuple(sorted((masks[a]^masks[b],masks[b]^masks[c])))
            key = tuple(sorted(F.sq(paths[i],paths[j]) for i,j in combinations(indices,2)))
            assert key == tuple(sorted([scal[label[0]],scal[label[1]],scal[label[0]|label[1]]]))
            triangle_support[key].add(label)
        for drop in range(5):
            key = F.scalar_symbol(paths[:drop]+paths[drop+1:]).name
            (endpoint if drop in (0,4) else interior).add(key)
    assert not endpoint & interior
    collisions = {key: sorted(labels) for key,labels in triangle_support.items() if len(labels)>1}
    ratios=set()
    for k in sorted(endpoint|interior):
        a,b,c,d,e,f = map(int,k.split("_")[1:])
        x,y,z = sorted((a*f,b*e,c*d))
        ratios.add((S.Rational(y,x),S.Rational(z,x)))
    return {"determinant": int(S.Matrix(mom).det()), "subset_virtualities": list(scal.values()),
            "triangle_keys": len(triangle_support), "interior_box_keys": len(interior),
            "endpoint_box_keys": len(endpoint), "box_cross_ratio_keys": len(ratios),
            "triangle_collisions":[[k,v] for k,v in sorted(collisions.items())]}

def run(args):
    out = HERE / "out" / "rank-four-separated"
    out.mkdir(exist_ok=True)
    geo=geometry()
    assert geo=={"determinant":-4,"subset_virtualities":[5,1,6,3,14,2,13,17,22,20,25,18,29,19,30],
                 "triangle_keys":25,"interior_box_keys":18,"endpoint_box_keys":12,"box_cross_ratio_keys":30,
                 "triangle_collisions":[]},geo
    old=geometry((MOM[0],(0,1,0,1),MOM[2],(0,1,0,2)))
    assert old["triangle_collisions"]==[[(3,5,14),[(1,4),(1,6)]]],old
    if args.family is None:
        print(json.dumps({"separated":geo,"prior":old},indent=1))
        return
    stem=out/f"upper-{args.family}-{args.probe}"
    spectra={"momenta":MOM,"polarizations":POL,"family":args.family,"probe":args.probe,
             "colors":U.C.PROBES[4][args.probe]}
    for stage in (("raw","hat","reduce") if args.stage=="all" else (args.stage,)):
        path=stem.with_suffix(f".{stage}.json")
        if stage in ("raw","hat"):
            row,receipt=U.raw_for(args.family,np.array(MOM),np.array(POL),args.probe,stage=="hat")
            if stage=="raw":
                data=json.dumps(U.G.exact_raw(row),indent=1)+"\n"
                path.write_text(data)
                receipt.update({"sha256":hashlib.sha256(data.encode()).hexdigest(),
                                "routed_numerators":len(row)})
                path=stem.with_suffix(".wick.json")
            path.write_text(json.dumps(spectra|receipt,indent=1)+"\n")
            print(stage,args.family,receipt,flush=True)
            continue
        raw=stem.with_suffix(".raw.json").read_bytes()
        header=json.loads(stem.with_suffix(".wick.json").read_text())
        assert all(header[k]==json.loads(json.dumps(v)) for k,v in spectra.items())
        assert hashlib.sha256(raw).hexdigest()==header["sha256"]
        data=json.loads(raw)
        journal=stem.with_suffix(".routes.jsonl")
        if not journal.exists(): journal.write_text(json.dumps(header)+"\n")
        cache=list(map(json.loads,journal.read_text().splitlines()))
        assert cache[0]==header and len(cache)<=len(data)+1
        pole=finite=S.Integer(0)
        with journal.open("a",buffering=1) as fp:
            for i,(rt,num) in enumerate(data):
                if i+1<len(cache):
                    r,p,q=cache[i+1]
                    assert r==rt
                    p,q=map(S.sympify,(p,q))
                else:
                    p,q=F.reduce(tuple(map(tuple,rt)),[(tuple(k),z) for k,z in num])
                    fp.write(json.dumps([rt,str(p),str(q)])+"\n")
                    print("route",args.family,i+1,len(data),p,flush=True)
                pole+=p
                finite+=q
        pole,finite=map(S.expand,(pole,finite))
        assert pole==finite.coeff(F.LOG)
        result=spectra|{"pole":str(pole),"barred_finite":str(finite),
                        "boxes":sum(z.name.startswith("box_") for z in finite.free_symbols),
                        "triangles":sum(z.name.startswith("triangle_") for z in finite.free_symbols)}
        path.write_text(json.dumps(result,indent=1)+"\n")
        print(stage,args.family,{k:v for k,v in result.items() if k!="barred_finite"},flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--family",choices=U.NAMES)
    p.add_argument("--stage",choices=("all","raw","hat","reduce"),default="all")
    p.add_argument("--probe",type=int,choices=range(3),default=0)
    run(p.parse_args())
