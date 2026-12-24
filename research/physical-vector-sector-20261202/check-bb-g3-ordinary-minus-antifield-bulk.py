#!/usr/bin/env python3
"""Ordinary bulk sewing into the gluino, minus antifield, vector Ward packet."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import argparse,json
from collections import defaultdict
from itertools import permutations
import numpy as np
import sympy as S
H=Path(__file__).resolve().parent
U=SourceFileLoader("ordinary_minus_upper",str(H/"check-bb-g3-ordinary-minus-antifield-upper.py")).load_module()
B=SourceFileLoader("ordinary_bulk_cubic",str(H/"check-bb-g3-ordinary-bulk-sewing.py")).load_module()

def other_spectator(p,q,r,l,v):
    """The bulk loop carries the minus antifield, while V is a tree spectator."""
    mom=np.array((-p-q,p,q))
    f=U.L.num(v@U.M.f_part()[0].tensor@r)
    answer={}
    for mode in ("Euler","rigid"):
        fields=("L" if mode=="Euler" else "Vd","L","D")
        ext=[(x,j,"CDE"[j]) for j,x in enumerate(fields)]
        fp=np.array((0,1,0,0)) if mode=="Euler" else U.M.f_part()[0].tensor@(-mom[0])
        for selection,j in (("rigid",U.J(1)),("gauge",U.G(1))):
            anchor=j if mode=="Euler" else U.vdd
            if mode=="Euler":
                tail=(U.gg,U.gg)+((U.mix,) if selection=="gauge" else ())
            else:
                tail=(U.gg,j,U.mix)+((U.mix,) if selection=="gauge" else ())
            assert all(t.order==0 for t in anchor.terms)
            raw=defaultdict(lambda:defaultdict(complex))
            p0=h=0j
            for seq in sorted(set(permutations(tail)),key=lambda x:tuple(v.name for v in x)):
                k=sum(v.order for v in seq)
                a=U.Raw(ext,mom,(fp,l),1)
                a.run(anchor,seq,ext,order=k)
                lc=U.Local(mom,(fp,l),1)
                lc.run(anchor,seq,ext,order=k)
                p0+=lc.pole
                h+=lc.hat_finite
                for rt,poly in a.rows.items():
                    rr=tuple(sorted(tuple(map(int,x)) for x in np.array(rt)@mom))
                    for k,x in poly.items():raw[rr][k]+=x
            aa=bb=S.Integer(0)
            for rt,poly in raw.items():
                coeff=[(k,U.L.num(x)) for k,x in poly.items() if x]
                if not coeff:continue
                a,b=U.F.reduce(rt,coeff)
                aa+=a
                bb+=b
            assert S.expand(aa-U.L.num(p0))==0
            phase=2*f*(1 if mode=="Euler" else -1)
            answer["vector_spectator_"+mode+"_"+selection]=[S.expand(phase*x)
                                                           for x in (aa,bb,U.L.num(h))]
    return answer

def main():
    arg=argparse.ArgumentParser()
    arg.add_argument("--spin",type=int,default=2,choices=(2,3))
    arg.add_argument("--sample",type=int,default=0,choices=(0,1))
    args=arg.parse_args()
    spin=args.spin
    mm,vv=U.geometry(args.sample)
    p,q,r=np.array(mm)
    v=np.array(vv)
    l=np.eye(4,dtype=int)[spin]
    s0v=U.M.QV_bar_spinor()@l
    tree=B.tree_insert(U.s_minus("D"),(p,q,r),(s0v,1,v),("V","D","V"))
    common=B.K.LOG-S.log(int(p@p))
    out={"quadratic_rigid":(2*tree,2*tree*(2+common),0)}
    # Joined color is 2, gluino color 1, vector color 3. Relative to the
    # ordered cubic bulk benchmark (1,2,3) this is one odd permutation.
    for which, rows in B.ordinary(np.array((-p-r,p,r)),(l,v)).items():
        phase=(-2 if which=="Euler" else 2)*U.L.num(U.M.KS)
        for name,(pole,fin,hat) in rows.items():
            out[which+"_"+name]=tuple(S.expand(phase*t) for t in (pole,fin,hat))
    out.update(other_spectator(p,q,r,l,v))
    ans=[S.expand(sum(v[j] for v in out.values())) for j in range(3)]
    print("varied nonlinear tree source",tree,flush=True)
    print("bulk",ans,flush=True)
    (H/f"out/bb-g3-ordinary-minus-antifield-bulk-{spin}{U.suffix(args.sample)}.json").write_text(json.dumps(
        {"nonlinear_tree_rigid":str(tree),"groups":{k:list(map(str,v)) for k,v in out.items()},
         "total":list(map(str,ans))},indent=1)+"\n")
if __name__=="__main__":
    main()
