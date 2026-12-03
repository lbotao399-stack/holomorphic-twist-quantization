"""Cut polygons with one spectator letter and both vector legs of the other curvature on the loop."""
from collections import Counter
from functools import lru_cache
from itertools import permutations, product
import gzip
import json
import sympy as s
from standard_polygons import HERE, groupings, old, moment, Wick
from polygon_degrees import degree, propagators


def curvature(md,left,right):
    def vector(n,mode):
        return {(md.idx[mode]*old.NP+i,):old.Exact.const(v) for i,v in enumerate(old.SPLUS[n]) if v}
    S=md.S
    comm=S.sub(S.mul(vector(0,left),vector(1,right)),S.mul(vector(1,left),vector(0,right)))
    return S.scale(old.Exact.const(s.I/2)*old.MC.GAUGE,comm)


def run():
    bounds=propagators()
    histogram=Counter()
    moments=dict.fromkeys(("p1","p2","p3","p4"),[0]*4)
    rep={v:k for k,v in old.QP.LETTER_REP.items()}
    output=HERE/"data/standard_spectators.jsonl.gz"
    with gzip.GzipFile(str(output)+".tmp","wb",mtime=0) as file:
        for bd in permutations(moments):
            if bd.index("p1")>bd.index("p2"):continue
            for side,n in product(("left","right"),(1,2)):
                outer=bd[:n] if side=="left" else bd[-n:]
                other=bd[n:] if side=="left" else bd[:-n]
                src=(outer,()) if side=="left" else ((),outer)
                for gs in groupings(other):
                    if n==2 and any(k in ("p1","p2") for k in outer):
                        # The two positive-helicity vectors in the spectator
                        # commutator each have zero holomorphic-letter projection.
                        continue
                    g=old.PGraph(gs,moments,"".join("c" if len(z)==1 else "q" for z in gs),
                                 "G0",colours=[0,4,5,6,2],letters=("b","b"),source_boundary=src)
                    md=g.md;S=md.S
                    active=curvature(md,"k1","-"+g.edges[-1])
                    rule=old.QP.projector(md)
                    ker={e:{"P":lambda f,e=e:old.MC.physical_propagator(md,g.E[e],g.DG[e],f),
                            "K":lambda f,e=e:S.scale(-1,g.E[e].laplacian(1)(f))} for e in g.edges}
                    wick=Wick(md,ker,old.Exact,old.NP)
                    steps=[([(m,v.sym()) for m,v in V.items()],[g.edges[j]]+
                             (g.edges[-1:] if j==len(g.V)-1 else [])) for j,V in enumerate(g.V)]
                    bounds_row={"groups":gs,"input":("b","b"),"left_curvature":1,"right_curvature":1}
                    degrees=[degree(bounds_row,j,bounds) for j in range(len(g.edges))]
                    degrees=[d-2*(len(g.edges)-3) if d is not None else None for d in degrees]
                    assert all(d is None or d<=0 for d in degrees)
                    for X in (("b",) if n==2 else tuple(rep.values())):
                        word=(X,"b") if side=="left" else ("b",X)
                        spectator=curvature(md,*outer) if n==2 else md.letter(X,outer[0],"")
                        spectator=S.clean(rule(spectator))
                        O=S.mul(spectator,active) if side=="left" else S.mul(active,spectator)
                        if S.parity(O):O=S.mul({(md.eta,):old.Exact.const(1)},O)
                        cuts={}
                        for j,e in enumerate(g.edges):
                            raw=wick.evaluate(O,steps,{k:"K" if k==e else "P" for k in g.edges})
                            entries={}
                            for m,pol in raw.items():
                                fields={md.modes[k//old.NP]:k%old.NP for k in m if k!=md.eta}
                                if any(fields[k] not in rep for k in ("p1","p2")) or any(fields[k]>=4 for k in ("p3","p4")):continue
                                seq=[k for k in m if S.par[k]]
                                order=sorted(seq,key=lambda k:-1 if k==md.eta else int(md.modes[k//old.NP][1:]))
                                sign=(-1)**sum(order.index(k)>order.index(l) for i,k in enumerate(seq) for l in seq[i+1:])
                                key=" ".join([rep[fields["p1"]],rep[fields["p2"]],str(fields["p3"]),str(fields["p4"])])
                                value=s.expand(sign*sum(a*moment(len(g.edges),p) for p,a in s.Poly(pol,*old.CP.QSYM).terms()))
                                entries[key]=[str(sign*pol),str(value)]
                                if value:assert degrees[j]==0
                            cuts[e]=entries
                        row=dict(input=word,boundary=bd,groups=gs,spectator_side=side,spectator=outer,edges=g.edges,
                                 active_degree=degrees,cut=cuts)
                        histogram["incidences"]+=1;histogram["cuts"]+=len(g.edges)
                        histogram["nonzero_fields"]+=sum(v!="0" for mon in cuts.values() for _,v in mon.values())
                        file.write((json.dumps(row,separators=(",",":"))+"\n").encode())
            print("boundary","".join(p[1:] for p in bd),dict(histogram),flush=True)
    from pathlib import Path
    Path(str(output)+".tmp").replace(output)
    print(dict(histogram))


if __name__=="__main__":run()
