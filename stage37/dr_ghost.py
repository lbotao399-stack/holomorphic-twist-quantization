"""Two-loop BMHV Wick graphs for one ghost and two curvature letters.

The physical output has two external barred gauginos and one mixing insertion.
Record each Wick graph with its ordered external slots and counterterm forest.
Graph kinematics and pole subtractions use stage26/twoloop/eng2.py.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import factorial, prod
from pathlib import Path
import argparse
import gzip
import json
import os
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "stage26/twoloop"))
import eng2
import model as M
import model2


def connection_ghost(col):
    # Gauge-field term in nabla_{+dot1} c: g F^A_{BC} V^B_{+dot1} c^C.
    T=np.array([M.g*M.SIG[mu][0,0] for mu in range(4)])
    return [M.Term([M.Slot("V","x"),M.Slot("c","z")],T,
                   colour=[(col,"x","z")],name="Vdc0",order=1)]

def operator(word):
    labels = "ABE"
    def vertex(factors):
        return M.product(M.product(factors[0],factors[1],"pair").terms,factors[2],"word")
    factors_by_letter = {"c":M.ghost_c, "f":M.f_part, "l":lambda k:M.spinor_component(2,k),
                         "d":lambda k:M.ghost_dc(0,k), "v":connection_ghost}
    ordinary = [factors_by_letter[letter](k) for k,letter in zip(labels,word)]
    evanescent = []
    for i,letter in enumerate(word):
        if letter!="f":
            continue
        factors = list(ordinary)
        factors[i] = M.E_f(labels[i])
        sign = (-1)**sum(ch!="f" for ch in word[:i])
        evanescent += M.scaled(vertex(factors),sign).terms
    return M.Vertex("E",evanescent,0),vertex(ordinary)


@lru_cache(None)
def operators(word):
    return operator(word.partition(":")[0])


@lru_cache(None)
def vertices():
    return (M.gaugino_gluon(),M.three_gluon(),M.ghost_gluon(),model2.four_gluon(),
            M.mixing(),M.delta0())


EXT = (("L",0,"C"),("L",1,"D"))


def external(word):
    fields=word.partition(":")[2] or "LL"
    return tuple((field,i,col) for i,(field,col) in enumerate(zip(fields,"CD")))


def jobs(word):
    vs = vertices()
    for part,src in enumerate(operators(word)):
        mix = word.partition(":")[0].count("f") == 2 and "l" not in word and all(f=="L" for f,_,_ in external(word))
        fixed = ((4,) if mix else ()) + (() if part==0 else (5,))
        for nv in range(4):
            for idx in combinations_with_replacement(range(4),nv):
                ids = fixed+idx
                order = sum(vs[i].order for i in ids)
                for si,term in enumerate(src.terms):
                    if term.order+order!=3:
                        continue
                    for ti in product(*(range(len(vs[i].terms)) for i in ids)):
                        yield (word,part,si,ids,ti)


def contractions(job):
    word,part,si,ids,ti = job
    vs=vertices()
    terms=[operators(word)[part].terms[si]]+[vs[i].terms[j] for i,j in zip(ids,ti)]
    # A three-letter odd source has the extra reordering sign in [Delta0 tensor O].
    weight = (-1 if part else 1)/prod(factorial(n) for n in Counter(ids).values())
    for edges, ext in eng2.contractions(terms,external(word),2):
        yield terms,edges,ext,weight


def json_graph(terms,edges,ext):
    return {"vertices":[term.name for term in terms], "edges":edges,
            "external":[[list(half),int(e)] for half,e in ext.items()]}


def tensor_rows(acc):
    for group,by_colour in acc.items():
        for colour,by_degree in by_colour.items():
            for degree,ser in by_degree.items():
                for (order,monomial),arr in ser.items():
                    if np.any(arr):
                        yield [group,colour,degree,order,monomial,
                               np.asarray(arr).real.tolist(), np.asarray(arr).imag.tolist()]


@lru_cache(None)
def integrator(word):
    # Integral coordinates bp=(1,0), cp=(0,1). No auxiliary mass survives in a local result.
    basis=(np.array([1,0]),np.array([0,1]))
    degree=2 + int(any(l in word.partition(":")[0] for l in ("l","d","v"))) + sum(f=="c" for f,_,_ in external(word))
    tl=eng2.TwoLoop(NE=2,emax=degree,maxt=4,P0=[eng2.MH@p for p in basis])
    tl.project=True
    return tl


def run_chunk(arg):
    joblist,directory,chunk=arg
    path=directory/f"{chunk:04d}.jsonl.gz"
    if path.exists():
        return
    temp=path.with_suffix(".tmp")
    with gzip.open(temp,"wt") as out:
        for job in joblist:
            for terms,edges,ext,weight in contractions(job):
                row=json_graph(terms,edges,ext)
                results={}
                tl=integrator(job[0])
                eng2.evaluate(tl,terms,edges,ext,external(job[0]),weight,results)
                if len(tl.dcache)>300:
                    tl.dcache.clear()
                row.update(part=("E","Delta0")[job[1]],tensor=list(tensor_rows(results)))
                out.write(json.dumps(row,separators=(",",":"))+"\n")
    os.replace(temp,path)


def main():
    from multiprocessing import Pool
    parser=argparse.ArgumentParser()
    parser.add_argument("word",choices=["cff","fcf","ffc","lff","dff","cff:cL","cff:Lc","dff:cL","dff:Lc","vff","vff:cL","vff:Lc"])
    parser.add_argument("--save",type=Path)
    parser.add_argument("--workers",type=int,default=2)
    args=parser.parse_args()
    all_jobs=list(jobs(args.word))
    if args.save is None:
        counts=Counter()
        for job in all_jobs:
            for terms,edges,ext,_ in contractions(job):
                counts[(("E","Delta0")[job[1]],terms[-1].name.split("*")[0])]+=1
        print(sum(counts.values()),sorted(counts.items()))
        return
    args.save.mkdir(parents=True,exist_ok=True)
    chunks=[(all_jobs[i:i+16],args.save,i//16) for i in range(0,len(all_jobs),16)]
    print(len(chunks),"chunks",flush=True)
    with Pool(args.workers,maxtasksperchild=2) as pool:
        for _ in pool.imap_unordered(run_chunk,chunks,chunksize=1):
            pass


if __name__=="__main__":
    main()
