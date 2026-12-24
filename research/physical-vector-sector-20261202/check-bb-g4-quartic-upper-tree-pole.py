#!/usr/bin/env python3
"""Independently contract the projected quartic tree and compare the upper pole."""
from importlib.machinery import SourceFileLoader
from itertools import permutations,product
from math import prod
from pathlib import Path
import json
import numpy as np
import sympy as S
d=Path(__file__).resolve().parent
U=SourceFileLoader("remaining_upper",str(d/"check-bb-g4-ordinary-remaining-upper.py")).load_module()
C,T,M,L=U.C,U.T,U.M,U.L
src=C.A.contract_source(M.product(M.f_part("A"),M.f_part("B"),"ff"))
pol,_=U.sewn("vector",T.MOM,T.POL)
colors=C.PROBES[4][0]
tree=0j
attachments=0
for t in src.terms:
    if t.order!=2 or len(t.slots)!=4:continue
    assert all(s.f=="V" and not s.hat for s in t.slots)
    assert not t.mom_slots and not t.hat_mom
    for p in permutations(range(4)):
        color={s.col:colors[i] for s,i in zip(t.slots,p)}
        names=set(x for row in t.colour for x in (row[1:] if row[0]=="d" else row))-color.keys()
        tot=0
        for a in product((1,2,3),repeat=len(names)):
            q=color|dict(zip(sorted(names),a))
            tot+=prod(int(q[r[1]]==q[r[2]]) if r[0]=="d" else C.structure(*(q[k] for k in r)) for r in t.colour)
        if not tot:continue
        k=t.tensor
        for j in p:k=np.tensordot(k,pol[j],axes=(0,0))
        tree+=tot*k
        attachments+=1
tree=L.num(tree)
q=json.loads((d/"out/bb-g4-upper-vector-0.json").read_text())
p=S.sympify(q["pole"])
expect=-4*tree
assert tree!=0 and p==expect
ans={"accepted_tree_attachments":attachments,"tree_normalization":str(tree),
     "barred_pole":str(p),"minus_two_times_cadj_times_tree":str(expect)}
print(json.dumps(ans,indent=1))
(d/"out/bb-g4-quartic-upper-tree-pole.json").write_text(json.dumps(ans,indent=1)+"\n")
