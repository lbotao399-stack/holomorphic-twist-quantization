#!/usr/bin/env python3
"""Check the projected marked plus-antifield tensor, including the bulk defect."""
from collections import Counter,defaultdict
from importlib.machinery import SourceFileLoader
from itertools import permutations
from pathlib import Path
import json,runpy,sys
import sympy as S

H=Path(__file__).resolve().parent
K=SourceFileLoader("g3_plus_ordinary",str(H/"check-bb-g3-ordinary-plus-antifield.py")).load_module()
U,B,M=K.U,K.B,K.M
args=sys.argv
try:
    sys.argv=[args[0],str(H.parents[1]/"stage25")]
    HAT=runpy.run_path(str(H/"replay-bmhv-xi2-plus-antifield.py"))
finally:
    sys.argv=args
R=HAT["R"]
def edges(r):
    for label,colors in r.store.items():
        for c,byjet in colors.items():
            for p,h in byjet.items():
                for n,v in h.items():
                    import numpy as np
                    for i,x in np.ndenumerate(v):
                        if abs(x)>1e-11:yield (label,c,p,n,i),R["rational"](x)

def cases(ext):
    for kind in ("operator","bulk"):
        for lab,src,seq in U.assignments(ext,(("D",0),),3,mark=kind):
            yield kind+str(lab),src,seq
    vertex=HAT["direct_vertex"]()
    # Both terms use the full physical/hat model. Keep the linear
    # one as a zero-candidate test instead of assuming its valence.
    for a in vertex.terms:
        z=B.Term(a.slots,a.tensor,a.mom_slots,a.hat_mom,a.bilinears,a.colour,name=a.name)
        b=B.Vertex(vertex.name,[z],a.order)
        k=3-a.order
        for extra in U.L.sequences((U.gg,U.gh,U.g3,U.g4),k):
            if sum(v.order for v in extra)>k:continue
            for seq in sorted(set(permutations((b,*extra))),key=lambda x:tuple(v.name for v in x)):
                src=[t for t in U.ff.terms if t.order+sum(v.order for v in seq)==3
                     and len(t.slots)-2+sum(len(w.terms[0].slots)-2 for w in seq)==3]
                if src:yield "direct_degree_two_bulk_"+a.name,B.Vertex("bb",src,0),seq

def main():
    ext=[(f,j,"CDE"[j]) for j,f in enumerate(("L","D","V"))]
    count=Counter(); nonzero=Counter()
    rows=defaultdict(lambda:S.zeros(4))
    for kind,src,seq in cases(ext):
        a=R["ParamRing"](M.Model,R["Parameters"](3,0))
        b=R["ParamRing"](M.Model,B.Engine(3,0))
        def replay(*args):
            a.store={};b.store={}
            R["ParamRing"].evaluate(a,*args)
            R["attach"](b,*args)
            z=dict(edges(a))
            assert z==dict(edges(b))
            count[kind]+=1
            for (label,color,ex,h,i),x in z.items():
                assert ex==(0,)*12 and h>0
                if h==1:
                    nonzero[kind]+=1
                    rows[kind][i]+=-2*U.C.weights(color,3)[0]*x
        a.evaluate=replay
        a.run(src,seq,ext,order=3)
    for name,n in sorted(count.items()):
        print(name,n,nonzero[name],rows[name],flush=True)
    ans=sum(rows.values(),S.zeros(4))
    assert ans==S.zeros(4),ans
    (H/"out/bb-g3-marked-plus-antifield-tensor.json").write_text(json.dumps(
        {"total_marked_tensor":list(map(str,ans)),"graphwise_parameter_and_taylor_agree":True,
         "attachments":dict(count),"nonzero_hat_residue_tensor_entries":dict(nonzero),
         "per_family":{k:list(map(str,v)) for k,v in rows.items()}},indent=1)+"\n")
if __name__=="__main__":main()
