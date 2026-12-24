#!/usr/bin/env python3
"""Ordinary cubic bb Ward sum with an exterior plus gaugino antifield."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import permutations
from pathlib import Path
import argparse,json
import numpy as np
import sympy as S
H=Path(__file__).resolve().parent
U=SourceFileLoader("g3_minus_basis",str(H/"check-bb-g3-ordinary-minus-antifield-upper.py")).load_module()
B=U.B
M=U.M
L=U.L
J=U.J
W=U.W
base=U.assignments
aux=W.Q.A.rigid
assert aux.name=="auxiliary_rigid_interaction" and B.PARITY["Da"]==1

def assignments(ext,af,order,two=None,mark=None):
    if not any(f=="Da" for f,_,_ in ext):
        yield from base(ext,af,order,two,mark)
        return
    assert not af and not two and mark is None
    # One exterior physical gluino requires gg; the auxiliary rigid
    # vertex contributes the sole rigid ghost of the incoming packet.
    room=order-2
    for bs in L.sequences((U.gg,U.gh,U.g3,U.g4),room):
        if sum(z.order for z in bs)>room:continue
        for seq in sorted(set(permutations((aux,U.gg,*bs))),key=lambda q:tuple(x.name for x in q)):
            n=order-sum(x.order for x in seq)
            extcount=sum(len(x.terms[0].slots)-2 for x in seq)
            tt=[t for t in U.ff.terms if t.order==n and len(t.slots)-2+extcount==len(ext)]
            if tt:yield (None,()),B.Vertex(U.ff.name,tt,0),seq

U.assignments=assignments

def sew(spin,sample,section):
    mm,vv=U.geometry(sample)
    p,q,r=np.array(mm)
    v=np.array(vv)
    l=np.eye(4,dtype=int)[spin]
    cg=np.array([M.C4@g for g in M.GAM])
    if section=="upper":
        s0v=M.QV_bar_spinor()@l
        curv=np.array([complex(z) for z in W.Q.V.curvature_row(q,0)])
        ey=1j*np.einsum("m,mij->ij",p,cg)@l
        z=np.zeros(4,complex)
        for j in (0,1):z[j]=-2j*r@J(j).terms[0].tensor@v
        for name,fields,pol,tags,sign in (
            ("vary_auxiliary_antifield_to_plus",("L","Da","V"),(l,v),(),-1),
            ("vary_vector_to_gluino",("V","D","V"),(s0v,v),(("D",0),),1),
            ("vary_vector_antifield_to_plus",("L","Vd","V"),(l,curv,v),(),1),
            ("vary_vector_antifield_to_vector",("L","D","Vd"),(l,v),(("D",0),),-int(r@r)),
            ("vary_antighost_to_vector",("L","D","cb"),(l,),(("D",0),),-1j*(r@v)),
            ("vary_gluino_to_vector",("L","D","L"),(l,z),(("D",0),),1),
            ("vary_plus_antifield_to_gluino",("S","D","V"),(v,),(("S",0),("D",0)),ey[0]),
            ("vary_minus_antifield_to_gluino",("S","D","V"),(v,),(("S",1),("D",0)),ey[1]),
        ):
            yield name,[(f,j,"CDE"[j]) for j,f in enumerate(fields)],np.array((p,q,r)),pol,tags,complex(sign)
    else:
        h=-2*J(0).terms[0].tensor@v
        ec=np.einsum("m,mij->ij",v,cg)@l
        for name,fields,mom,pol,tags,sign in (
            ("vary_vector_antifield_nonlinear",("L","Vd"),(p,q+r),(l,h),(),1),
            ("vary_plus_antifield_nonlinear",("S","D"),(p+r,q),(),(("S",0),("D",0)),ec[0]),
            ("vary_minus_antifield_nonlinear",("S","D"),(p+r,q),(),(("S",1),("D",0)),ec[1]),
        ):
            yield name,[(f,j,"CD"[j]) for j,f in enumerate(fields)],np.array(mom),pol,tags,complex(sign)

def bulk(spin,sample):
    from collections import defaultdict
    F=SourceFileLoader("raised_three_route",str(H/"bmhv-raised-three-route-masters.py")).load_module()
    F.install(U.F)
    mm,vv=U.geometry(sample)
    p,q,r=np.array(mm);v=np.array(vv);l=np.eye(4,dtype=int)[spin]
    mom=np.array((-p-q,p,q))
    f=L.num(v@M.f_part()[0].tensor@r)
    answer={}
    # The tree cannot carry plus as a spectator: the only case is
    # the vector spectator, with the plus antifield on the bulk loop.
    # Anchoring one unique antifield vertex fixes the cyclic expansion
    # weight, including when the two gg vertices coincide.
    for mode in ("Euler","rigid"):
        fields=("L" if mode=="Euler" else "Vd","L","D")
        ext=[(x,j,"CDE"[j]) for j,x in enumerate(fields)]
        fp=np.array((0,1,0,0)) if mode=="Euler" else M.f_part()[0].tensor@(-mom[0])
        for selection,j in (("rigid",J(0)),("gauge",U.G(0))):
            anchor=j if mode=="Euler" else U.vdd
            tail=((U.gg,U.gg) if mode=="Euler" else (U.gg,j,U.mix)) + ((U.mix,) if selection=="gauge" else ())
            assert all(t.order==0 for t in anchor.terms)
            raw=defaultdict(lambda:defaultdict(complex))
            pole=hat=0j
            for seq in sorted(set(permutations(tail)),key=lambda x:tuple(k.name for k in x)):
                order=sum(z.order for z in seq)
                a=U.Raw(ext,mom,(fp,l),1)
                a.run(anchor,seq,ext,order=order)
                b=U.Local(mom,(fp,l),1)
                b.run(anchor,seq,ext,order=order)
                pole+=b.pole;hat+=b.hat_finite
                for rt,poly in a.rows.items():
                    rr=tuple(sorted(tuple(map(int,w)) for w in np.array(rt)@mom))
                    for k,x in poly.items():raw[rr][k]+=x
            bare=finite=S.Integer(0)
            for rt,poly in raw.items():
                coeff=[(k,L.num(x)) for k,x in poly.items() if x]
                if not coeff:continue
                pp,ff=U.F.reduce(rt,coeff)
                bare+=pp;finite+=ff
            assert S.expand(bare-L.num(pole))==0
            phase=2*f*(1 if mode=="Euler" else -1)
            answer[mode+"_"+selection]={"sum":list(map(str,(S.expand(phase*bare),S.expand(phase*finite),phase*L.num(hat))))}
    return answer

def main():
    pr=argparse.ArgumentParser()
    pr.add_argument("--spin",type=int,default=2,choices=(2,3))
    pr.add_argument("--sample",type=int,default=0,choices=(0,1))
    pr.add_argument("--only",default=None)
    pr.add_argument("--section",choices=("upper","lower","bulk"),default="upper")
    args=pr.parse_args()
    if args.section!="bulk":
        F=SourceFileLoader("massless_raised_masters",str(H/"bmhv-raised-three-route-masters.py")).load_module()
        F.install(U.F)
    if args.section=="bulk":
        groups=bulk(args.spin,args.sample)
    else:
        groups={}
        for name,ext,p,pol,tags,sign in sew(args.spin,args.sample,args.section):
            if args.only is not None and name!=args.only:continue
            a,b=U.all_amplitudes(ext,p,pol,tags,3 if args.section=="upper" else 2,sign)
            print(name,[str(S.expand(x))[:130] for x in a],flush=True)
            groups[name]={"sum":list(map(str,a)),"details":b}
    sums=[S.expand(sum(S.sympify(g["sum"][j]) for g in groups.values())) for j in range(3)]
    f=H/f"out/bb-g3-ordinary-plus-antifield-{args.section}-{args.spin}{U.suffix(args.sample)}{('-'+args.only) if args.only else ''}.json"
    f.write_text(json.dumps({"groups":groups,"total":list(map(str,sums))},indent=1)+"\n")
    print(args.section,sums,flush=True)
if __name__=="__main__":main()
