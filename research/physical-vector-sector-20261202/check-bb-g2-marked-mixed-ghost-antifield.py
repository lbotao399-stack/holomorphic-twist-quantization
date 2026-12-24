#!/usr/bin/env python3
"""Primitive marked g2 bb packet with one exterior gauge ghost and gluino antifield."""
from importlib.machinery import SourceFileLoader
from itertools import permutations
from pathlib import Path
import json,runpy,sys
import numpy as np
import sympy as S
H=Path(__file__).resolve().parent
W=SourceFileLoader("source_marked_minus",str(H/"check-bb-g2-marked-minus-antifield-ward.py")).load_module()
Q,B,C,L,M=W.Q,W.B,W.C,W.L,W.M
p,q=W.p,W.q
def check():
    import run_ff as R
    orig=sys.argv
    try:
        sys.argv=[orig[0],str(H.parents[1]/"stage25")]
        Z=runpy.run_path(str(H/"replay-bmhv-xi2-minus-antifield.py"))
    finally:
        sys.argv=orig
    E=Z["Parameters"]; Ring=Z["ParamRing"]; rat=Z["rational"]
    extern=[("c",0,"C"),("D",1,"D")]
    src=C.A.contract_source(R.RS.operators()["ff"]["E"])
    ordinary=C.A.contract_source(R.RS.operators()["ff"]["O"])
    bulk=M.delta0()
    results=[]
    for j in range(4):
        jf=C.A.U.jgauge(j)
        rows=[]
        for label,source,seqs in [
            ("marked_source",src,list(permutations((jf,M.ghost_gluon())))),
            ("marked_gauge_boson_cubic_control",src,list(permutations((jf,R.g3)))),
            ("marked_gluino_vertex_control",src,list(permutations((jf,R.gg)))),
            ("marked_bulk_defect",ordinary,list(permutations((jf,bulk))))]:
            total=[S.Integer(0),S.Integer(0)]; count=0
            for seq in seqs:
                r=Q.Symbolic(extern,True)
                r.E=B.Engine(2,2)  # The mixed row has external derivative degree two.
                r.run(source,seq,extern,order=2)
                count+=r.count
                for rt,nd in r.values.items():
                    for (hh,ix),v in nd.items():
                        assert v.shape==(),(hh,ix,v.shape)
                        total[hh]+=L.num(v.item())*S.prod(a**k for a,k in zip(p+q,ix))
                a=Ring(M.Model,E(2,2))
                b=Ring(M.Model,B.Engine(2,2))
                def attachment(*args):
                    a.store={}; b.store={}
                    Ring.evaluate(a,*args)
                    Z["attach"](b,*args)
                    def entries(R):
                        return {(name,w,k,int(h),i):rat(z)
                                for name,cs in R.store.items() for w,mom in cs.items()
                                for k,nh in mom.items() for h,t in nh.items()
                                for i,z in np.ndenumerate(t) if abs(z)>1e-11}
                    assert entries(a)==entries(b),(label,j,entries(a),entries(b))
                a.evaluate=attachment
                a.run(source,seq,extern,order=2)
            pol,fin=(S.expand(total[0]),S.expand(-2*total[1]))
            assert pol==0,(j,label,pol)
            rows.append(dict(family=label,attachments=count,pole=str(pol),signed_engine_finite=str(fin)))
        print(j,rows,flush=True)
        results.append({"engine_antifield_component":j,"packets":rows})
    (H/"out/bb-g2-marked-mixed-ghost-antifield.json").write_text(json.dumps({
        "angular_and_shifted_parameter_equal_per_attachment":True,
        "ordinary_Ward_comparison":False,"results":results},indent=2)+"\n")
if __name__=="__main__":check()
