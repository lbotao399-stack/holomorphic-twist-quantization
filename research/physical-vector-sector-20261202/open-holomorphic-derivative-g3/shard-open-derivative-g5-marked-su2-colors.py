#!/usr/bin/env python3
"""Make all color-vector Wick progress restartable at exterior-order granularity."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from multiprocessing import Pool
from pathlib import Path
import json
import sympy as S

H=Path(__file__).resolve().parent
V=SourceFileLoader('vectorized',str(H/'replay-open-derivative-g5-marked-all-su2-colors.py')).load_module()
P=V.P

def main():
    p=ArgumentParser()
    for n in ("basis","archive","census","full_journal","fragment_journal"):p.add_argument(n,type=Path)
    p.add_argument("--workers",type=int,default=6)
    p.add_argument("--minimum",type=int,default=0)
    p.add_argument("--parts",type=int,choices=(2,3,4,6,8,12,24),default=8)
    p.add_argument("--fragment-only",action="store_true",help="Do not append finished word rows to the full journal")
    a=p.parse_args()
    basis=json.loads(a.basis.read_text())["7"]
    reference=json.loads(a.archive.read_text())["ordered_rows"]
    census=json.loads(a.census.read_text())["families"]
    points=tuple(map(tuple,basis["probes"]))
    idx=points.index(P.settings(5)[2])
    selected=list(P.rows_for(5))
    names={P.key(w):w for w in selected}
    typedsha=sha256(a.census.read_bytes()).hexdigest()
    mode="rank7-leading-v1-network-leading-census-typed-"+typedsha
    sig=sha256(repr((points,selected,"taylor",mode)).encode()+a.archive.read_bytes()).hexdigest()
    fsig=sha256((sig+f"-exterior-order-fragments-{a.parts}-v1").encode()).hexdigest()
    bank={}
    if a.full_journal.exists():
        for s,row in map(json.loads,a.full_journal.read_text().splitlines()):
            assert s==sig and row[0] in names and row[0] not in bank
            bank[row[0]]=row
    todo={k for k in names if k not in bank and census[k] and census[k]>=a.minimum}
    frags={}
    if a.fragment_journal.exists():
        for s,row in map(json.loads,a.fragment_journal.read_text().splitlines()):
            k,i,n=row[0],*row[1]
            assert s==fsig and k in names and n==a.parts and 0<=i<n and (k,i) not in frags
            frags[k,i]=row

    def try_finish(k):
        if k not in todo or not all((k,i) in frags for i in range(a.parts)):return
        rows=[frags[k,i] for i in range(a.parts)]
        bars=[S.expand(sum(S.sympify(row[2][j]) for row in rows)) for j in range(len(points))]
        assert not any(bars),(k,bars)
        vals=[S.expand(sum(S.sympify(row[3][j]) for row in rows)) for j in range(len(points))]
        assert vals[idx]==S.sympify(reference[k]["finite"]),(k,vals[idx],reference[k])
        counts=[sum(row[4][j] for row in rows) for j in range(len(points))]
        assert counts[idx]<=reference[k]["assignments"]
        if not a.fragment_only:
            whole=[k,list(map(str,vals)),counts]
            with a.full_journal.open("a",buffering=1) as f:
                f.write(json.dumps([sig,whole],separators=(",",":"))+"\n")
        todo.remove(k)
        print("Word closed",k,vals[idx],len(todo),flush=True)

    for k in list(todo):try_finish(k)
    jobs=[(names[k],points,"taylor",idx,reference[k],True,True,(i,a.parts))
          for k in sorted(todo,key=lambda k:(census[k],k)) for i in range(a.parts) if (k,i) not in frags]
    with Pool(a.workers) as pool,a.fragment_journal.open("a",buffering=1) as f:
        for row in pool.imap_unordered(V.work,jobs,chunksize=1):
            k,i=row[0],row[1][0]
            assert (k,i) not in frags
            frags[k,i]=row
            f.write(json.dumps([fsig,row],separators=(",",":"))+"\n")
            print("Fragment",k,i,len(frags),flush=True)
            try_finish(k)
    assert not todo
if __name__=="__main__":main()
