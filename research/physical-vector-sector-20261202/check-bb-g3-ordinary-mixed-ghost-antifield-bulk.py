#!/usr/bin/env python3
"""Direct ordinary bulk brackets for the g^3 mixed gauge-ghost Ward probe."""
import argparse
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import permutations, product
import json
from pathlib import Path

import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
T=SourceFileLoader("mixed_upper_bulk",str(H/"check-bb-g3-ordinary-mixed-ghost-antifield-upper.py")).load_module()
W=SourceFileLoader("bulk_tree",str(H/"check-bb-g3-ordinary-bulk-sewing.py")).load_module()
U,B,L,F=T.U,T.B,T.L,T.F
G,J,Vd=U.G(1),U.J(1),U.vdd
ORD=(U.gg,U.gh,U.g3,U.g4)


def tails(rest,budget):
    if budget<0:return
    words=set()
    for n in range(budget+1):
        for pre in product(ORD,repeat=n):
            if sum(v.order for v in pre)==budget:
                words.update(permutations((*rest,*pre)))
    yield from sorted(words,key=lambda x:tuple(v.name for v in x))


def setups(mom,polarization):
    p,q,r=map(np.array,mom)
    v=np.array(polarization)
    f=U.M.f_part()[0].tensor
    a=U.L.num(v@f@r)
    ks=U.L.num(U.M.KS)
    # The joined antifield is first. The ordered colors here are
    # (2,1,3) in the first group and (3,1,2) in the two vector-spectator groups.
    # The bulk vector-antifield derivative comes with the negative
    # action/BV sign; the joined gluino derivative comes with the positive sign.
    yield "minus_spectator_gauge_cubic",("Vd","c","V"),(-p-r,p,r),(f@(p+r),v),2*ks,Vd,(),3
    yield "vector_spectator_gluino_cubic",("L","c","D"),(-p-q,p,q),(np.eye(4)[1],),2*a,G,(),3
    yield "vector_spectator_rigid_cubic",("Vd","c","D"),(-p-q,p,q),(f@(p+q),),-2*a,Vd,(J,),3
    yield "vector_spectator_gauge_mixing_cubic",("Vd","c","D"),(-p-q,p,q),(f@(p+q),),-2*a,Vd,(G,U.mix),3
    grad=np.array([complex(W.tree_insert(U.s_minus("D"),(p,q,r),(u,1,v),("V","D","V")))
                   for u in np.eye(4,dtype=int)])
    yield "minus_spectator_gauge_quadratic",("Vd","c"),(-p,p),(grad,),-1,Vd,(),2


def amplitude(fs,mom,pol,phase,anchor,rest,order):
    e=[(f,j,"CDE"[j]) for j,f in enumerate(fs)]
    mom=np.array(mom)
    p0=h=0j
    raw=defaultdict(lambda:defaultdict(complex))
    records=[]
    # The anchor is a designated term of the bulk action, not a
    # composite insertion. Its order moves to the outer vertex.
    src=B.Vertex(anchor.name,[B.Term(t.slots,t.tensor,t.mom_slots,t.hat_mom,t.bilinears,
                                  t.colour,t.name,t.order+anchor.order) for t in anchor.terms],0)
    for seq in tails(rest,order-anchor.order-sum(v.order for v in rest)):
        count=T.Count()
        count.run(src,seq,e,order=order)
        n=count.n
        if not n:continue
        z=U.Raw(e,mom,pol,1)
        vs=tuple(map(T.barred,seq))
        z.run(T.barred(src),vs,e,order=order)
        loc=U.Local(mom,pol,1)
        loc.run(src,seq,e,order=order)
        p0+=loc.pole;h+=loc.hat_finite
        for rt,a in z.rows.items():
            route=tuple(sorted(tuple(map(int,x)) for x in np.array(rt)@mom))
            for mon,w in a.items():raw[route][mon]+=w
        records.append({"anchor":anchor.name,"vertices":[v.name for v in seq],
                        "wick":n,"pole":str(L.num(loc.pole)),"hat":str(L.num(loc.hat_finite))})
    p=b=S.S.Zero
    for rt,a in sorted(raw.items()):
        poly=[(k,L.num(z)) for k,z in sorted(a.items()) if z]
        if not poly:continue
        alpha,beta=F.reduce(rt,poly)
        p+=alpha;b+=beta
    assert S.expand(p-L.num(p0))==0,(fs,p,p0)
    return [S.expand(phase*z) for z in (p,b,L.num(h))],records


def run(sample):
    mm,vv=T.PROBES[sample]
    rows={}
    total=[S.S.Zero]*3
    for name,*inputs in setups(mm,vv):
        vals,records=amplitude(*inputs)
        print(name,vals,records,flush=True)
        rows[name]={"pole_barred_finite_hat":list(map(str,vals)),"cycles":records}
        total=[S.expand(x+y) for x,y in zip(total,vals)]
    print("independent bulk sum",total,flush=True)
    ordinary_source=json.loads(T.output("lower",sample).read_text())
    assert tuple(map(tuple,ordinary_source["momenta"]))==mm and tuple(ordinary_source["vector_polarization"])==vv
    result=[S.expand(a+S.sympify(b)) for a,b in zip(total,ordinary_source["source_subtotal_pole_barred_finite_hat"])]
    assert result[0]==result[2]==0
    assert not result[1].free_symbols and not result[1].has(S.log)
    # Only now read the independently calculated marked row. Its
    # general-color receipt strips C_adj f_CDE, which is 2 here.
    marked=json.loads((H/"out/bb-g3-marked-mixed-ghost-antifield.json").read_text())
    vet=next(a for a in marked["results"] if a["engine_antifield_component"]==1)
    sub={S.Symbol(f"{x}{j}"):n for x,m in zip("pqr",mm) for j,n in enumerate(m)}
    marked_engine=S.expand(2*sum(v*S.sympify(t).subs(sub) for v,t in zip(vv,vet["signed_engine_finite_per_Cadj_f"])))
    assert S.expand(result[1]-marked_engine)==0
    print("ordinary source plus bulk",result,flush=True)
    T.output("bulk",sample).write_text(json.dumps({
        "momenta":mm,"polarization":vv,"marked_used_as_input":False,
        "bulk":rows,"bulk_total":list(map(str,total)),
        "ordinary_source_plus_bulk":list(map(str,result)),
        "marked_compared_only_after_assembly":str(marked_engine),
        "literal_result_stripping_t_g3_over_4pi_squared":str(S.expand(result[1]/4))},indent=2)+"\n")

if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--sample",type=int,choices=range(len(T.PROBES)),default=0)
    run(cli.parse_args().sample)
