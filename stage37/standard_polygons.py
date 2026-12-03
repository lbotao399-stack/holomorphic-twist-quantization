"""Exact two-site, one-inner-colour-face amplitudes at zero external momentum.

p1,p2 are the two projected output letters; p3,p4 are distinguished gluons.
The six boundary placements keep the order of both pairs. Interchanging the
names of the gluons gives the other six. Every propagator is cut in turn.
"""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import argparse
import json
import sys

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "stage36/ch6_2_4_5"))
import ch64_gauge3 as old
from wick import Wick

def groupings(legs):
    if not legs:
        yield ()
    for size in (1, 2):
        if size <= len(legs):
            for suffix in groupings(legs[size:]):
                yield (legs[:size],) + suffix

def incidences(letters, boundary):
    for left in range(1 + int(letters[0]=="b" and boundary[0] in ("p3","p4"))):
        for right in range(1 + int(letters[1]=="b" and boundary[-1] in ("p3","p4"))):
            for groups in groupings(boundary[left:len(boundary)-right]):
                yield groups, boundary[0] if left else None, boundary[-1] if right else None

@lru_cache(None)
def moment(edges, powers):
    # At zero momenta the finite local part has exactly E-3 Gaussian pairs.
    if sum(powers) != 2*(edges-3) or any(p%2 for p in powers):
        return sp.S.Zero
    count = sp.prod(sp.factorial2(n-1) for n in powers if n)
    # T^(-(E-1)) integrated on the upper-minus-contact cut face.
    return -count * old.LOG[edges-1]/(2**(edges-3)*sp.factorial(edges-2))

def compute(letters, destination, first=None, reverse=False):
    destination.mkdir(parents=True,exist_ok=True)
    momenta = {f"p{i}":[0]*4 for i in range(1,5)}
    rep = {i:k for k,i in old.QP.LETTER_REP.items()}
    for chosen in combinations(range(4),2):
        order=iter(("p1","p2")); gauge=iter(("p4","p3") if reverse else ("p3","p4"))
        boundary=tuple(next(order) if i in chosen else next(gauge) for i in range(4))
        for num,(grps,left,right) in enumerate(incidences(letters,boundary)):
            path=destination/("".join(letters)+"_"+"".join(p[-1] for p in boundary)+f"_{num}.json")
            if path.exists():
                continue
            kinds="".join("c" if len(group)==1 else "q" for group in grps)
            graph=old.PGraph(grps,momenta,kinds,"G0",xextra=left,yextra=right,
                             colours=[0,4,5,6,2],letters=letters)
            md=graph.md
            rows={}
            kernels={e:{"P":lambda f,e=e:old.MC.physical_propagator(md,graph.E[e],graph.DG[e],f),
                        "K":lambda f,e=e:md.S.scale(-1,graph.E[e].laplacian(1)(f))}
                     for e in graph.edges}
            wick=Wick(md,kernels,old.Exact,old.NP)
            steps=[([(m,v.sym()) for m,v in V.items()], [graph.edges[j]] +
                    (graph.edges[-1:] if j==len(graph.V)-1 else []))
                   for j,V in enumerate(graph.V)]
            for lab in graph.edges:
                pol=wick.evaluate(graph.O,steps,{e:"K" if e==lab else "P" for e in graph.edges})
                raw={}
                for mono,coef in pol.items():
                    ids={md.modes[g//old.NP]:g%old.NP for g in mono if g!=md.eta}
                    key=" ".join([rep[ids["p1"]],rep[ids["p2"]],str(ids["p3"]),str(ids["p4"])])
                    # Put the external output fields in p1,p2 order, keeping the odd source first.
                    seq=[g for g in mono if md.S.par[g]]
                    ordered=sorted(seq,key=lambda g:-1 if g==md.eta else int(md.modes[g//old.NP][1:]))
                    sign=(-1)**sum(ordered.index(a)>ordered.index(b) for i,a in enumerate(seq) for b in seq[i+1:])
                    raw[key]=[str(sp.expand(sign*coef)),str(sp.expand(sign*sum(
                        c*moment(len(graph.edges),q) for q,c in sp.Poly(coef,*old.CP.QSYM).terms())))]
                rows[lab]=raw
            doc=dict(input=letters,boundary=boundary,groups=grps,left_curvature=left,
                     right_curvature=right,edges=graph.edges,cut=rows)
            path.write_text(json.dumps(doc,separators=(",",":"))+"\n")
            print(path.name, sum(len(v) for v in rows.values()),flush=True)
            if first:
                return

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("directory",type=Path)
    p.add_argument("--pairs",nargs="+",default=["b,b","c,b","g,b","g,be"])
    p.add_argument("--reverse",action="store_true",help="Reverse the distinguished gluon labels")
    p.add_argument("--first",action="store_true")
    args=p.parse_args()
    for pair in args.pairs:
        compute(tuple(pair.split(",")),args.directory,args.first,args.reverse)
