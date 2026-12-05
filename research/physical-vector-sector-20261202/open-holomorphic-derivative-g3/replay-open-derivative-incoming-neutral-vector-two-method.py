#!/usr/bin/env python3
"""Direct field-only incoming pole on the neutral gluino-EOM longitudinal test."""
import argparse
from functools import lru_cache
import importlib.util
import json
from pathlib import Path
import numpy as np
import probe_ff_derivative as Q
from run_ff_derivative import enable_scaled_angular

d=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("incoming",d/"replay-open-derivative-antifield-incoming.py")
P=importlib.util.module_from_spec(spec)
spec.loader.exec_module(P)
L,B,S=P.L,P.B,Q.S
cols=dict(zip("ABCDE",(0,1,2,2,2)))
ext=[("V",(1,0,0),"C"),("V",(0,0,0),"D"),("V",(0,0,1),"E")]
weights=(1,0,0,0,0,0,0,0,1,0,0,0)
polar=Q.v_dir
cv=P.MD.CV
qv=np.array([complex(S.I*sum(cv.XI4[i]*(cv.C4*cv.GAMMA[m])[i,2] for i in range(4))) for m in range(4)])
assert np.array_equal(qv,-2*polar)

@lru_cache(None)
def neutral_color(key):
    return Q.su2(key,cols)

class ColourFiltered(L.P.PDRing):
    def evaluate(self,t,legs,lines,assign,exterior,out):
        ck=self.colour(t,lines,assign,exterior)
        if ck is not None and neutral_color(ck[1]):
            super().evaluate(t,legs,lines,assign,exterior,out)

class ShiftedNull(Q.Probe):
    def inv_sq(self,mom):
        return B.PT([], {(1,self.zero_k,self.zero_e):np.array(1.)})

    def momvec(self,mom,axis):
        a,c=mom
        return super().momvec((a,np.array(c)-a*self.shift),axis)

class ShiftedColour(ColourFiltered):
    def evaluate(self,t,legs,lines,assign,exterior,out):
        ck=self.colour(t,lines,assign,exterior)
        if ck is None or not neutral_color(ck[1]):
            return
        routes=np.zeros((len(t),3))
        for (v,_),i in assign.items():
            if v:
                routes[v:]+=exterior[i][1]
        acc=self.store
        for x,w in P.P.QUADRATURE[len(t)]:
            self.E.shift=np.array(x,dtype=float)@routes
            self.store={}
            L.P.PDRing.evaluate(self,t,legs,lines,assign,exterior,out)
            for k,rows in self.store.items():
                dest=acc.setdefault(k,{})
                for c,by_ext in rows.items():
                    de=dest.setdefault(c,{})
                    for e,by_hat in by_ext.items():
                        dh=de.setdefault(e,{})
                        for h,val in by_hat.items():
                            dh[h]=dh.get(h,0)+float(w)*val
        self.store=acc

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("export",type=Path)
    ap.add_argument("--method",choices=["taylor","simplex"],default="taylor")
    ap.add_argument("--part", choices=["partial","connection"])
    ap.add_argument("--sequence",action="append")
    ap.add_argument("--checkpoint",type=Path)
    args=ap.parse_args()
    if args.checkpoint:
        args.checkpoint.mkdir(parents=True,exist_ok=True)
    enable_scaled_angular()
    L.num=lambda z:L.q(z)/P.R.ANGULAR_SCALE
    Q.Probe.uv=P.R.uv_scaled
    ordinary=tuple(map(P.barred,(P.R.R.g3,P.R.R.g4)))
    rows={}
    for mode,src in P.relative_sources(False).items():
        if args.part and mode!=args.part:
            continue
        by_graph={}
        for seq in L.sequences(ordinary,3):
            if sum(v.order for v in seq)>3:
                continue
            seq_name="|".join(v.name for v in seq)
            if args.sequence and seq_name not in args.sequence:
                continue
            saved=(args.checkpoint/(args.method+"-"+mode+"-"+(seq_name.replace("|","_") or "empty")+".json")
                   if args.checkpoint else None)
            if saved and saved.exists():
                by_graph.update(json.loads(saved.read_text()))
                continue
            one_seq={}
            ring=(ColourFiltered(P.MD.Model,Q.Probe(3,2)) if args.method=="taylor"
                  else ShiftedColour(P.MD.Model,ShiftedNull(3,2)))
            ring.run(src,seq,ext,order=3)
            for (terms,placement),data in ring.store.items():
                value=S.S.Zero
                for ck,e in data.items():
                    if 0 not in e.get(weights,{}):
                        continue
                    m=e[weights][0]
                    value+=neutral_color(ck)*L.num(np.einsum("ijk,i,j,k->",m,qv,polar,polar))
                if value:
                    k="|".join(v.name for v in seq)+" :: "+",".join(terms)+" :: "+repr(placement)
                    one_seq[k]=str(value)
            if saved:
                saved.with_suffix(".tmp").write_text(json.dumps(one_seq,indent=0)+"\n")
                saved.with_suffix(".tmp").replace(saved)
            by_graph.update(one_seq)
            if one_seq:
                print(mode,seq_name,len(one_seq),flush=True)
        rows[mode]=by_graph
        print(mode,len(by_graph),sum(S.sympify(v) for v in by_graph.values()),flush=True)
    args.export.write_text(json.dumps(rows,indent=0)+"\n")

if __name__=="__main__":
    main()
