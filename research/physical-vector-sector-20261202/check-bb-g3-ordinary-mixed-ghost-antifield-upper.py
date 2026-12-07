#!/usr/bin/env python3
"""Independently compute ordinary bb source graphs for the mixed g^3 Ward row."""
import argparse
from collections import Counter, defaultdict
from importlib.machinery import SourceFileLoader
from itertools import permutations, product
import json
from pathlib import Path

import numpy as np
import sympy as S

H = Path(__file__).resolve().parent
U = SourceFileLoader("g3_ordinary_source", str(H/"check-bb-g3-ordinary-minus-antifield-upper.py")).load_module()
B,L,M,F = U.B,U.L,U.M,U.F
GG,GH,V3,V4 = U.gg,U.gh,U.g3,U.g4
P = ((0,1,2,0),(0,1,0,1),(2,-1,1,2))
V = (1,1,1,1)
PROBES=((P,V),(((1,2,0,-1),(0,1,3,1),(2,-1,1,2)),(2,-1,3,0)))


def output(part, sample):
    suffix="" if sample==0 else f"-sample{sample}"
    return H/f"out/bb-g3-ordinary-mixed-ghost-antifield-{part}{suffix}.json"


def enumerate_packets(kind,order):
    """Generate all coupling-admissible anchored words, retaining actual term valences."""
    # Minus antifield can come from the source, a rigid vertex, or
    # a gauge vertex. For the latter, a rigid mixing is needed
    # only if the source must already carry one rigid ghost.
    ff,fa=U.ff,U.s_minus("D")
    gauge,rigid=U.G(1),U.J(1)
    if kind=="cVdV":
        bases=[("two_curvature",ff,(U.vdd,))]
    elif kind=="cDL":
        bases=[("gauge",ff,(gauge,))]
    else:
        special=(U.vdd,) if kind=="cDVd" else ()
        bases=[("source_minus",fa,special),("rigid",ff,(*special,rigid)),
               ("gauge_mixing",ff,(*special,gauge,U.mix))]
    for mode,src,required in bases:
        room=order-sum(v.order for v in required)
        if room<0:continue
        seqs=set()
        for l in range(room+1):
            for extra in product((GG,GH,V3,V4),repeat=l):
                if sum(v.order for v in extra)<=room:
                    seqs.update(permutations((*required,*extra)))
        for seq in sorted(seqs,key=lambda x:tuple(v.name for v in x)):
            want=order-sum(v.order for v in seq)
            selected=[t for t in src.terms if t.order==want]
            if selected:
                yield mode,B.Vertex(src.name,selected,0),seq


def barred(vert):
    return B.Vertex(vert.name,[t for t in vert.terms if not any(s.hat for s in t.slots)
                                 and not t.hat_mom and all(not c[2] for c in t.bilinears)],vert.order)


class Count(B.Ring):
    def __init__(self):
        super().__init__(M.Model,B.Engine(3,0))
        self.n=0
    def evaluate(self,*args):
        self.n+=1


def project(mom,polarization):
    p,q,r=map(np.array,mom)
    v=np.array(polarization)
    a=np.array(list(map(complex,U.W.Q.V.curvature_row(q,1))))
    z=np.zeros(4,complex)
    for j in (0,1):z[j]=-2j*r@U.J(j).terms[0].tensor@v
    # The ordered ghost supplies the sign in the third-slot
    # variation of the odd gluino, vector antifield, and antighost.
    return (
        ("longitudinal_vector","VDV",("V","D","V"),(1j*p,v),1),
        ("rigid_vector_antifield","cVdV",("c","Vd","V"),(a,v),1),
        ("rigid_gluino","cDL",("c","D","L"),(z,),1),
        ("euler_vector_antifield","cDVd",("c","D","Vd"),(v,),-r@r),
        ("antighost","cDcb",("c","D","cb"),(),-1j*r@v),
    )


def run(names=(),sample=0):
    data={}
    mm,v=PROBES[sample]
    mom=np.array(mm)
    for label,kind,fields,pol,sgn in project(mm,v):
        if names and label not in names:continue
        ext=[(f,j,"CDE"[j]) for j,f in enumerate(fields)]
        raw=defaultdict(lambda:defaultdict(lambda:defaultdict(complex)))
        loc=defaultdict(lambda:[0j,0j])
        tally=defaultdict(Counter)
        for mode,src,seq in enumerate_packets(kind,3):
            # Explicit species/term-order census, not a first-term-valence filter.
            stat=Count()
            stat.run(src,seq,ext,order=3)
            if not stat.n:continue
            tally[mode]["wick"]+=stat.n
            tally[mode]["words"]+=1
            u=U.Local(mom,pol,complex(sgn))
            u.run(src,seq,ext,order=3)
            loc[mode][0]+=u.pole
            loc[mode][1]+=u.hat_finite
            z=U.Raw(ext,mom,pol,complex(sgn))
            sv,vs=barred(src),tuple(map(barred,seq))
            if sv.terms and all(v.terms for v in vs):
                z.run(sv,vs,ext,order=3)
            for rt,mon in z.rows.items():
                route=tuple(sorted(tuple(map(int,x)) for x in np.array(rt)@mom))
                for k,w in mon.items():
                    raw[mode][route][k]+=w
        data[label]={}
        for mode in sorted(tally):
            pole=bar=S.S.Zero
            shapes=Counter()
            for route,poly in sorted(raw[mode].items()):
                coeff=[(k,L.num(w)) for k,w in sorted(poly.items()) if w]
                if not coeff:continue
                shapes[len(set(route))]+=1
                a,b=F.reduce(route,coeff)
                pole+=a
                bar+=b
            pole,bar=S.expand(pole),S.expand(bar)
            assert pole==L.num(loc[mode][0]), (label,mode,pole,loc[mode][0])
            data[label][mode]={"pole_barred_finite_hat":list(map(str,(pole,bar,L.num(loc[mode][1])))),
                               "cycle_routes_by_distinct_denominators":dict(shapes), **tally[mode]}
        print(label,data[label],flush=True)
    return data


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--only",nargs="+",default=())
    cli.add_argument("--sample",type=int,choices=range(len(PROBES)),default=0)
    args=cli.parse_args()
    mm,v=PROBES[args.sample]
    packets=run(args.only,args.sample)
    if not args.only:
        total=[S.expand(sum(S.sympify(v["pole_barred_finite_hat"][i])
                            for a in packets.values() for v in a.values())) for i in range(3)]
        before=sum(S.sympify(v["pole_barred_finite_hat"][1])
                   for a in packets.values() for v in a.values())
        boxes=sorted({x for a in packets.values() for v in a.values()
                      for x in S.sympify(v["pole_barred_finite_hat"][1]).free_symbols
                      if str(x).startswith("box_")},key=str)
        assert len(boxes)==3
        assert all(S.expand(before).coeff(x)==0 for x in boxes)
        if args.sample==0:
            assert total[0]==-6-18*S.I and total[2]==-S.Rational(1,2)-3*S.I/2
        print("ordinary upper sum",total,flush=True)
        output("upper",args.sample).write_text(json.dumps({
            "momenta":mm,"vector_polarization":v,"exterior_colors":[1,2,3],
            "marked_used_as_input":False,"packets":packets,
            "cancelled_box_tags":list(map(str,boxes)),
            "upper_pole_barred_finite_hat":list(map(str,total))},indent=2)+"\n")
