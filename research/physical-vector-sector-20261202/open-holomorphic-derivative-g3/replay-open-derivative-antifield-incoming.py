#!/usr/bin/env python3
"""Direct ordinary incoming pole with one exterior minus gaugino antifield."""
import argparse
from itertools import product
import importlib.util
import json
from pathlib import Path
import numpy as np
import run_ff_derivative as R

DIR=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("relative_jets",DIR/"reintegrate-relative-general-jets.py")
P=importlib.util.module_from_spec(spec)
spec.loader.exec_module(P)
L,B,MD=R.L,R.B,R.MD
ext=[("D",0,"C"),("V",1,"D"),("V",2,"E")]
P.EXT=ext
assert MD.KS==1

def minus_antifield(color):
    # Inert scalar exterior-slot bookkeeping. This is not the auxiliary field.
    return [B.Term([B.Slot("D","x")],np.array(MD.KS),colour=[("d","x",color)],
                   name="minus_gaugino_antifield")]

def relative_sources(with_antifield):
    factors=((minus_antifield,MD.f_part),(MD.f_part,minus_antifield)) if with_antifield else ((MD.f_part,MD.f_part),)
    buckets={"partial":[],"connection":[]}
    for t1,t2 in factors:
        for A,Bb,sign in [("A","B",1),("B","A",-1)]:
            for kind in buckets:
                differentiated=(R.derivative(t1(A),0) if kind=="partial"
                                else R.connection(t1,A,0))
                source=MD.product(differentiated,t2(Bb),"src-"+kind)
                for t in source.terms:
                    buckets[kind].append(B.Term(t.slots,sign*t.tensor,t.mom_slots,t.hat_mom,
                                                 t.bilinears,t.colour,name=t.name,order=t.order))
    return {k:B.Vertex(k,v,0) for k,v in buckets.items()}

def rigid_vertex():
    cv=MD.CV
    w=np.array([[-1j*complex(((cv.GAMMA[m]*cv.GAMMA[n]-cv.GAMMA[n]*cv.GAMMA[m])*cv.XI4/4)[cv.L_MINUS])*MD.g
                 for n in range(4)] for m in range(4)])
    assert np.array_equal(w,-w.T)
    u=B.Term([B.Slot("D","a"),B.Slot("V","b"),B.Slot("V","c")],w,
              colour=[("a","b","c")],name="minus_gaugino_antifield_rigid_curvature")
    return B.Vertex("rigid_minus_antifield",[u],1)

class TaylorPole(B.Engine):
    def uv(self,tensor,hats):
        assert hats==0
        return R.uv_scaled(self,tensor,hats)

def barred(vertex):
    return B.Vertex(vertex.name,[t for t in vertex.terms
                                 if not t.hat_mom and not any(s.hat for s in t.slots)],vertex.order)

def run(method, dest, checkpoint, hat_local=False, only=()):
    R.enable_scaled_angular() if method=="taylor" else None
    ordinary=(R.R.g3,R.R.g4) if hat_local else tuple(map(barred,(R.R.g3,R.R.g4)))
    data={}
    for place in ("source","bulk"):
        src=relative_sources(place=="source")
        poses=L.sequences(ordinary,2,extra=None if place=="source" else rigid_vertex())
        for seq in poses:
            if sum(v.order for v in seq)>3:
                continue
            seqname="|".join(v.name for v in seq)
            for typ,vertex in src.items():
                key=place+"_"+typ+"_"+(seqname.replace("|","_") or "empty")
                if only and key not in only:
                    continue
                tag = "hat-" if hat_local else ""
                saved=checkpoint/f"{tag}{method}-{key}.json" if checkpoint else None
                if saved and saved.exists():
                    lines=json.loads(saved.read_text())
                else:
                    eng=(L.P.PDRing(MD.Model,(B.Engine if hat_local else TaylorPole)(3,1)) if method=="taylor"
                         else P.Ring(MD.Model,P.Shifted(3,1)))
                    eng.run(vertex,seq,ext,order=3)
                    item = "fin" if hat_local else "pole"
                    lines={graph:{ck:entry[item] for ck,entry in row.items() if entry[item]!="0"}
                           for graph,row in L.store_to_polys(eng.store,ext).items()}
                    lines={k:v for k,v in lines.items() if v}
                    if saved:
                        saved.with_suffix(".tmp").write_text(json.dumps(lines,indent=0)+"\n")
                        saved.with_suffix(".tmp").replace(saved)
                if lines:
                    print(key,len(lines),sum(map(len,lines.values())),flush=True)
                data.update({place+" "+typ+" "+seqname+" :: "+graph:row for graph,row in lines.items()})
    dest.with_suffix(".tmp").write_text(json.dumps(data,indent=0)+"\n")
    dest.with_suffix(".tmp").replace(dest)
    print("total",len(data),sum(map(len,data.values())),flush=True)

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("method",choices=["taylor","simplex"])
    ap.add_argument("output",type=Path)
    ap.add_argument("--checkpoint",type=Path)
    ap.add_argument("--hat-local",action="store_true")
    ap.add_argument("--key",action="append",help="Select an ordered placement/part/sequence")
    a=ap.parse_args()
    if a.checkpoint:
        a.checkpoint.mkdir(parents=True,exist_ok=True)
    run(a.method,a.output,a.checkpoint,a.hat_local,a.key)
