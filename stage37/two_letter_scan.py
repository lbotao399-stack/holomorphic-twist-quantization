"""Wick coefficients of all projected pairs, before proper-time integration.

Outputs are ordered as the source parity marker, the two active outputs, and
the inert scalar spectator. Raw coordinate coefficients are retained alongside
the output-letter conversion in the source engine.
"""
import argparse
from itertools import combinations,product
from pathlib import Path
import json
import sympy as s
import two_letter as tl
import marked_fan as fan
from wick import Wick

def run(dest, seg, indices):
    sm,ml,gr=fan.SM,fan.ML,fan.GR
    p1,p2,loops=sm.point_data("planeD")
    loops=[tuple(s.sympify(v).subs(sm.DELTA,s.Rational(2,5)) for v in line) for line in loops]
    keys=ml.install(seg,s.Rational(3,11),"twosite_complete_")
    outputs={v:k for k,v in gr.QP.LETTER_REP.items()}
    diags=list(tl.diagrams())
    dest.mkdir(exist_ok=True,parents=True)
    for i in indices:
        path=dest/f"pairs_{seg}_{i:02d}.json"
        if path.exists():continue
        G,emb=diags[i]
        vertices=["O"]+G["inter"]
        es=[(u[0],v[0]) for u,v in G["matching"]]
        pair=next(c for c in combinations(range(len(es)),2) if tl.TP.connected(vertices,[e for j,e in enumerate(es) if j not in c]))
        graph=gr.Graph(G,emb,dict(zip(pair,loops)),p1,p2,keys=())
        md=graph.md
        kernels={}
        for lab in graph.labels:
            E=graph.E[lab]
            d,r,m=[ml.derivation(md,k,lab,par) for k,par in zip(keys,(1,1,0))]
            kernels[lab]={"P":ml.op_P(md,E,d),"R":ml.op_P(md,E,r),"Pp":ml.op_Pprime(md,E,m),"K":ml.op_cut(md,E)}
        wick=Wick(md,kernels,gr.Exact,gr.MC.NP)
        steps=[([(m,c.sym()) for m,c in graph.V[v].items()],graph.after[v]) for v in graph.order]
        seq=sm.application_order(graph)
        rows={}
        for word in product(gr.LET,repeat=2):
            op,_=graph.operator(word,dots=("",""))
            marks={}
            for c,m in product(graph.labels,repeat=2):
                choice={e:"P" for e in seq}
                if c==m: choice[c]="R";sign=-1
                else:
                    choice[c]="K";choice[m]="Pp"
                    sign=(-1)**(seq.index(m)<seq.index(c))
                f=wick.evaluate(op,steps,choice)
                vals={}
                for mon,val in f.items():
                    modes={md.modes[g//gr.MC.NP]:g for g in mon if g!=md.eta}
                    ext=[outputs[modes[p]%gr.MC.NP] for p in ("p1","p2")]
                    canonical=([md.eta] if md.eta in mon else [])+[modes[p] for p in ("p1","p2","p0")]
                    inv=sum(md.S.par[a]*md.S.par[b] for j,a in enumerate(mon) for b in mon[j+1:] if canonical.index(a)>canonical.index(b))
                    vals[" ".join(ext)]=str(s.factor((-1)**inv*sign*graph.sign*val))
                marks[c+'/'+('R' if m==c else m)]=vals
            rows[' '.join(word)]=marks
        path.write_text(json.dumps(dict(index=i,chords=pair,segment=seg,t='3/11',delta='2/5',
              external=[list(map(str,p)) for p in (p1,p2)],loop=[list(map(str,p)) for p in loops],values=rows),separators=(',',':'))+'\n')
        print(i,sum(len(v) for w in rows.values() for v in w.values()),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('dest',type=Path);p.add_argument('seg',type=int)
    p.add_argument('--indices',nargs='+',type=int,default=range(20));a=p.parse_args()
    run(a.dest,a.seg,a.indices)
