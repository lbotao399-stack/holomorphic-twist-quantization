#!/usr/bin/env python3
"""Checkpointed local BMHV pure-vector upper-source pole and explicit-hat replay."""
from importlib.machinery import SourceFileLoader
from itertools import permutations
from pathlib import Path
import argparse,json,hashlib
import sympy as S
d=Path(__file__).resolve().parent
U=SourceFileLoader("ordinary_upper",str(d/"check-bb-g4-ordinary-remaining-upper.py")).load_module()
H=SourceFileLoader("primitive_vector_hats",str(d/"check-bb-g4-vector-pentagon-hats.py")).load_module()
T,C,L,G,O=U.T,U.C,U.L,U.G,U.O

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--fresh",action="store_true")
    a=p.parse_args()
    pol,_=U.sewn("vector",T.MOM,T.POL)
    cfg=[(x,y,z) for f,x,y,z in C.census(4) if f=="vector"]
    audit=[([t.name for t in s.terms],[q.name for q in seq]) for s,seq,_ in cfg]
    code_hash=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    head=json.loads(json.dumps({"probe":0,"source":"ordinary contracted bb","config":audit,"code_sha256":code_hash,
                                "momenta":T.MOM.tolist(),"polarizations":T.POL.tolist()}))
    path=d/"out/bb-g4-upper-vector-0-hat.routes.jsonl"
    if a.fresh or not path.exists():path.write_text(json.dumps(head)+"\n")
    rows=[json.loads(x) for x in path.read_text().splitlines()]
    assert rows[0]==head and len(rows)-1<=len(cfg)
    pole=hat=S.Integer(0)
    total=checks=chains=0
    with path.open("a",buffering=1) as fh:
        for i,(src,seq,ext) in enumerate(cfg):
            names=[q.name for q in seq]
            if i+1<len(rows):
                record=rows[i+1]
                assert record["sequence"]==names and record["i"]==i
            else:
                if len(seq)==4 and names==["3g"]*4:
                    p=h=S.Integer(0)
                    color=C.PROBES[4][0]
                    n=0
                    for pp in permutations(range(4)):
                        w=O.color(tuple(color[j] for j in pp))
                        if not w:continue
                        ppole,hhat=H.averages(H.numerator(pol,pp))
                        p+=w*ppole; h+=w*hhat; n+=1
                    record={"i":i,"sequence":names,"pole":str(S.expand(p)),"hat":str(S.expand(h)),
                            "wick":0,"checks":0,"ordered_chains":n}
                else:
                    r=G.Two(T.MOM,pol,ext,0,True)
                    r.run(src,seq,ext,order=4)
                    record={"i":i,"sequence":names,"pole":str(L.num(r.pole)),"hat":str(L.num(r.hatfin)),
                            "wick":r.sites,"checks":r.check,"ordered_chains":0}
                fh.write(json.dumps(record)+"\n")
                print(record,flush=True)
            pole+=S.sympify(record["pole"])
            hat+=S.sympify(record["hat"])
            total+=record["wick"]
            checks+=record["checks"]
            chains+=record["ordered_chains"]
    result={"wick_assignments":total,"full_tensor_replays":checks,"ordered_vector_chains":chains,
            "pole":str(S.expand(pole)),"explicit_hat_finite":str(S.expand(hat))}
    (d/"out/bb-g4-upper-vector-0.hat.json").write_text(json.dumps(result,indent=1)+"\n")
    print("Total vector local UV",result,flush=True)

if __name__=="__main__":main()
