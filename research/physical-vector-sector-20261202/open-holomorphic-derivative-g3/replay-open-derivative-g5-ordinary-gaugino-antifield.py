#!/usr/bin/env python3
"""Ordinary rigid and explicit source gaugino-antifield rings at order five."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
from multiprocessing import Pool
import argparse
import hashlib
import json
import numpy as np

H = Path(__file__).resolve().parent
def load(name):
    return SourceFileLoader(name, str(H/(name+'.py'))).load_module()

G = load('replay-open-derivative-g4-ordinary-gaugino-antifield-lower')
V = G.V

class Barred(G.Ring):
    def propagator(self, *args):
        return [p for p in super().propagator(*args) if not p[1]]

def jobs(order, top):
    return [j for j in G.jobs(order, top) if j[4] == 'raw']

def assemble(j):
    order, family, power, word, mode = j
    assert mode == 'raw'
    channel, kind = family.split('/')
    mom, physical, colors = V.R.settings(order)
    spin = 0 if channel == 'rigid-plus' else 1
    factor = G.A.euler(mom, physical[0])[spin]
    ext = tuple(('D' if i == 0 else 'V', i, 'CDEFG'[i]) for i in range(order))
    src = V.W.G.P.F.relative_sources(channel == 'source-minus')[kind]
    src = G.B.Vertex(src.name, [t for t in src.terms
                      if t.order == power and len(t.slots) == power+2], 0)
    m = V.W.G.P.F.R.R
    vs = {'c':m.g3, 'q':m.g4, 'r':G.A.U.jrigid(spin)}
    ring = Barred(mom, physical, colors, False, factor)
    ring.run(src, tuple(vs[ch] for ch in word), ext, order)
    exact = V.R.M.R.dyadic
    rows = [[rt, [[e,h,k,str(exact(z))] for (e,h,k),z in sorted(row.items()) if z]]
            for rt,row in sorted(ring.rows.items()) if any(row.values())]
    ring.color_key.cache_clear()
    return [*j, ring.counts, rows]

def main():
    p = argparse.ArgumentParser()
    p.add_argument('out',type=Path)
    p.add_argument('--journal',type=Path,required=True)
    p.add_argument('--order',type=int,choices=(4,5),default=5)
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--top',action='store_true')
    p.add_argument('--control',type=Path)
    a = p.parse_args()
    todo = jobs(a.order,a.top)
    sig=hashlib.sha256(repr(todo).encode()).hexdigest()
    assert len(todo)==len(set(todo))
    if a.control:
        assert a.order==4
        control = [r for r in json.loads(a.control.read_text()) if r[4]=='raw']
        by_key={tuple(r[:5]):r for r in control}
        assert set(todo)==set(by_key)
    done={}
    if a.journal.exists():
        for line in a.journal.read_text().splitlines():
            s,r=json.loads(line)
            k=tuple(r[:5])
            assert s==sig and k in todo and k not in done
            done[k]=r
    # Scheduling does not change the signed job list or journal identity.
    work=sorted((j for j in todo if j not in done),key=lambda j:(len(j[3]),j))
    if work:
        with Pool(a.workers) as pool,a.journal.open('a',buffering=1) as fh:
            for r in pool.imap_unordered(assemble,work):
                fh.write(json.dumps([sig,r],separators=(',',':'))+'\n')
                done[tuple(r[:5])]=r
                print(*r[:6],len(r[6]),flush=True)
    if a.control:
        def barred(r):
            return {tuple(map(tuple,q)):{tuple(e):s for e,h,k,s in ts if h==k==0}
                    for q,ts in r[6] if any(h==k==0 for e,h,k,s in ts)}
        for j in todo:
            assert barred(done[j])==barred(by_key[j]),j
        print('Barred control:',len(todo),'jobs;',sum(len(barred(x)) for x in done.values()),'nonzero routes',flush=True)
    for r in done.values():
        for route,ts in r[6]:
            assert len(set(map(tuple,route)))==len(route)
            assert all((h==k==0 or (k>=1 and h%2==0)) and sum(e)+h<=2*len(route)-(5 if a.order==5 else 4)
                       for e,h,k,_ in ts),r[:5]
    a.out.write_text(json.dumps([done[j] for j in sorted(todo)],separators=(',',':'))+'\n')

if __name__=='__main__':
    main()
