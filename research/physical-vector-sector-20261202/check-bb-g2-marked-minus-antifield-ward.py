#!/usr/bin/env python3
"""Independent literal local-cut check for a gluino and a minus antifield."""
from importlib.machinery import SourceFileLoader
from itertools import permutations
from pathlib import Path
import json
import sys
import runpy
import numpy as np
import sympy as S
H=Path(__file__).resolve().parent
W=SourceFileLoader("ordinary_minus",str(H/"check-bb-g2-ordinary-minus-antifield-ward.py")).load_module()
Q,B,C,L,M=W.Q,W.B,W.C,W.L,W.M
p,q=W.p,W.q

def obtain():
    import run_ff as R
    args=sys.argv
    try:
        sys.argv=[args[0],str(H.parents[1]/"stage25")]
        independent=runpy.run_path(str(H/"replay-bmhv-xi2-minus-antifield.py"))
    finally:
        sys.argv=args
    Parameter,ParamRing=independent["Parameters"],independent["ParamRing"]
    rational=independent["rational"]
    ff=R.RS.operators()["ff"]
    ms=B.Term([B.Slot("D","r")],np.array(2*M.KS),colour=[("d","r","B")],name="source_minus_antifield")
    src=C.A.contract_source(M.product(M.E_f("A"),[ms],"marked_curvature_times_antifield"))
    bulk_src=C.A.contract_source(M.product(M.f_part("A"),[ms],"curvature_times_antifield"))
    mk=C.A.contract_source(ff["E"])
    ordinary=C.A.contract_source(ff["O"])
    rigid=C.A.U.jrigid(1)
    mix=M.mixing()
    gauge=C.A.U.jgauge(1)
    defect=M.delta0()
    ext=[("L",0,"C"),("D",1,"D")]
    def cycles(required):
        k=2-sum(t.order for t in required)
        allseq=set()
        for seq in L.sequences(R.ORD,k):
            if sum(t.order for t in seq)<=k:
                allseq.update(permutations(tuple(seq)+tuple(required)))
        return sorted(allseq,key=lambda x:tuple(v.name for v in x))
    checks=[("marked_source_minus",src,()),
            ("marked_rigid_antifield",mk,(rigid,)),
            ("marked_gauge_antifield",mk,(gauge,mix)),
            ("bulk_mark_source_minus",bulk_src,(defect,)),
            ("bulk_mark_rigid",ordinary,(defect,rigid)),
            ("bulk_mark_gauge",ordinary,(defect,gauge,mix))]
    data={}
    for label,source,vertices in checks:
        val=[[0]*4 for _ in range(2)]
        count=0
        sequences=[]
        for seq in cycles(vertices):
            r=Q.Symbolic(ext,True)
            r.run(source,seq,ext,order=2)
            count+=r.count
            a=ParamRing(M.Model,Parameter(2,1))
            b=ParamRing(M.Model,B.Engine(2,1))
            to_b=independent["attach"]
            def check_attachment(*args):
                a.store={}
                b.store={}
                ParamRing.evaluate(a,*args)
                to_b(b,*args)
                def entries(R):
                    return {(label,w,k,int(n),i):rational(z)
                         for label,colours in R.store.items() for w,mom in colours.items()
                         for k,nh in mom.items() for n,T in nh.items()
                         for i,z in np.ndenumerate(T) if abs(z)>1e-11}
                assert entries(a)==entries(b),(label,[v.name for v in seq],entries(a),entries(b))
            a.evaluate=check_attachment
            a.run(source,seq,ext,order=2)
            if r.count:
                sequences.append({"vertices":[v.name for v in seq],"attachments":r.count})
            for rt,ns in r.values.items():
                for (h,ix),v in ns.items():
                    for spin in range(4):
                        val[h][spin]+=L.num(v[spin])*S.prod(a**k for a,k in zip(p+q,ix))
        data[label]={"attachments":count,"cyclic_sequences":sequences,"pole":list(map(S.expand,val[0])),
                     "finite":list(map(lambda x:S.expand(-2*x),val[1]))}
    return data

def main():
    data=obtain()
    print(data,flush=True)
    assert all(not any(v["pole"]) for v in data.values())
    marked=[S.expand(sum(r["finite"][s] for r in data.values())) for s in range(4)]
    f=M.f_part()[0].tensor
    curvature=[S.expand(sum(L.num(f[m,j])*L.num(W.vvar[m,s])*p[j] for m in range(4) for j in range(4))) for s in range(4)]
    k=L.num(M.KS)
    assert all(S.expand(curvature[s]+k*W.euler[1,s])==0 for s in range(4))
    tree=[S.expand(2*k*z) for z in curvature]
    # Source-minus spectator remains. The rigid vector antifield and
    # ordinary gluino Euler are evaluated at the same momentum p and
    # carry equal relative pole, with opposite tree amplitudes.
    bulk=[2*z for z in tree]
    ordinary_expected=[S.expand(a-b) for a,b in zip(marked,bulk)]
    print("KS",k,"tree",tree,"bulk",bulk,"marked",marked,"ordinary expected",ordinary_expected,flush=True)
    # f_engine = i f_phys/2 + t times the engine minus exterior coefficient,
    # so the physical minus antifield is the negative of that coefficient.
    # The two-curvature normalization is -1/4, and the combined conversion
    # on this one-antifield projection is consequently +1/4.
    physical=[S.expand(z/4) for z in marked]
    sig=M.CV.SIG
    ep=M.CV.EPS_UP
    def dotted_derivative(mm,s):
        return 0 if s<2 else S.I*sum(mm[mu]*sig[mu][0,j]*ep[j,s-2] for mu in range(4) for j in range(2))
    old=[S.expand(S.I*(20*dotted_derivative(q,s)-8*dotted_derivative(p,s))/24) for s in range(4)]
    assert physical==old
    d=json.loads((H/"out/bb-g2-ordinary-minus-antifield-ward.json").read_text())
    for case in d["projections"]:
        sub=dict(zip(p+q,sum(map(tuple,case["momenta"]),())))
        s=case["spin"]
        a,f,h=map(S.sympify,case["sum_pole_barred_finite_hat"])
        am,bm=(z[s].subs(sub) for z in (marked,bulk))
        print(case["momenta"],s,"ordinary",f,"bulk",bm,"marked",am,"difference",S.expand(f+bm-am),flush=True)
        assert a==h==0 and S.expand(f+bm-am)==0
    (H/"out/bb-g2-marked-minus-antifield-ward.json").write_text(json.dumps(
      {"parameter_shift_and_taylor_equal_per_attachment":True,"mark_packets":{k:{i:j if i in ("attachments","cyclic_sequences") else list(map(str,j)) for i,j in v.items()} for k,v in data.items()},
       "ordinary_bulk_finite":list(map(str,bulk)),"marked_sum_signed_source_engine":list(map(str,marked)),
       "literal_bb_physical_antifield_marked_sum":list(map(str,physical)),
       "ordinary_source_expected":list(map(str,ordinary_expected))},indent=1)+"\n")
if __name__=="__main__":main()
