#!/usr/bin/env python3
"""Direct Ward triangle coefficients for the contracted bb two-field packet."""
from collections import defaultdict
from itertools import product, permutations
from importlib.machinery import SourceFileLoader
from pathlib import Path
from math import prod
import argparse
import numpy as np
import sympy as S
d=Path(__file__).resolve().parent
N=SourceFileLoader("bb_audit_integrand",str(d/"audit-bb-plus-barred-integrands.py")).load_module()
R=SourceFileLoader("bb_audit_master",str(d/"reduce-open-derivative-scalar-masters.py")).load_module()
A,B,L,M=N.A,N.B,N.A.L,N.A.M
g3,g4=A.U.G.A.R.R.g3,A.U.G.A.R.R.g4

def census():
    ff=A.contract_source(M.product(M.f_part("A"),M.f_part("B"),"curvature_squared"))
    # Equal factors: include both placements of the source minus antifield.
    minus=B.Term([B.Slot("D","r")],np.array(2*M.KS),colour=[("d","r","B")],name="source_minus_antifield")
    mix=A.contract_source(M.product(M.f_part("A"),[minus],"curvature_times_antifield"))
    ve=[("V",0,"C"),("V",1,"D")]
    ae=[("D",0,"C"),("V",1,"D")]
    for seq in [(),(g3,),(g4,),(g3,g3)]:
        yield "vector",ff,seq,ve
        yield "source-minus",mix,seq,ae
    gg=M.gaugino_gluon()
    yield "gluino-pair",ff,(gg,gg),[("L",0,"C"),("L",1,"D")]
    gh=M.ghost_gluon()
    for seq in permutations((gg,L.v_dd_vertex(),M.mixing())):
        yield "vector-antifield",ff,seq,[("L",0,"C"),("Vd",1,"D")]
    for seq in permutations((gg,gh,M.mixing())):
        yield "antighost",ff,seq,[("L",0,"C"),("cb",1,"D")]
    for j in (0,1):
        v=A.U.jrigid(j)
        for seq in [(v,),(v,g3),(g3,v)]:
            yield "bulk-plus" if j==0 else "bulk-minus",ff,seq,ae

def raw():
    totals=defaultdict(lambda:defaultdict(dict))
    local=defaultdict(lambda:[S.Integer(0),S.Integer(0)])
    for name,src,seq,ext in census():
        ring=N.Check(ext)
        ring.run(src,seq,ext,order=2)
        for q,poly in ring.data.items():
            for ix,v in poly.items():
                dst=totals[name][q]
                dst[ix]=dst.get(ix,0)+v
        ring=A.Ring(ext,2)
        ring.run(src,seq,ext,order=2)
        for data in L.store_to_polys(ring.store,ext).values():
            for k,v in data.items():
                wt=ring.weights[L.ck_load(k)]
                for j,channel in enumerate(("pole","fin")):
                    local[name][j]+=wt*S.sympify(v[channel])
    # On a primitive source ring the external antighost cannot sit
    # at the quadratic mixing, so its only vertex is the shifted
    # vector-antifield vertex with i*q contracted into its last slot.
    anti,gh=totals["vector-antifield"],totals["antighost"]
    for routes in anti.keys() | gh.keys():
        projected={}
        for (k,e),a in anti.get(routes,{}).items():
            if not np.any(a): continue
            for mu in range(4):
                ee=list(e)
                ee[4+mu]+=1
                ix=k,tuple(ee)
                projected[ix]=projected.get(ix,0)+1j*a[:,mu]
        actual=gh.get(routes,{})
        for ix in projected.keys() | actual.keys():
            assert not np.any(projected.get(ix,0)-actual.get(ix,0)),(routes,ix)
    print("Exact shifted vector-antifield/antighost numerator identity",flush=True)
    return totals,local

def reduce(totals,local,p,q,barlam,extV,check_integrals=False):
    moms=p,q
    ri=tuple(sum(L.num(x)*y for x,y in zip(M.QV_bar_spinor()[j,2:4],barlam)) for j in range(4))
    eplus,eminus=(S.I*sum(p[m]*L.num((M.C4@M.GAM[m])[j,k+2])*barlam[k]
                          for m in range(4) for k in range(2)) for j in (0,1))
    gv=[S.Integer(0)]*4
    for j in (0,1):
        w=A.U.jrigid(j).terms[0].tensor
        gv[j]=2*S.I*sum(L.num(w[m,n])*q[m]*extV[n] for m,n in product(range(4),repeat=2))
    pols={"vector-antifield":((0,0,*barlam),extV),"antighost":((0,0,*barlam),),"gluino-pair":((0,0,*barlam),gv),"vector":(ri,extV),"source-minus":(extV,),"bulk-minus":(extV,),"bulk-plus":(extV,)}
    # Order odd exterior gluino before vector antifield, antighost,
    # or second gluino. Moving the odd derivation through it supplies
    # a minus. In exp(S), s0 V^dd = -delta_R S/delta V = +q^2 V,
    # s0 cbar = +div V; the left Euler on the Majorana slots has
    # opposite sign between right/left derivatives of the even action.
    phases=dict(zip(pols,(-sum(a*a for a in q),-S.I*sum(a*b for a,b in zip(q,extV)),-1,1,eminus,eminus,eplus)))
    # Tree check in the same convention and normalization.
    t=M.f_part()[0].tensor
    v=sum(L.num(t[m,n])*extV[m]*q[n] for m,n in product(range(4),repeat=2))
    tree_curvature_on_gluino=sum(L.num(t[m,n])*ri[m]*p[n] for m,n in product(range(4),repeat=2))
    assert S.expand(tree_curvature_on_gluino+L.num(M.KS)*eminus)==0,(tree_curvature_on_gluino,eminus)
    assembled={}
    for name,paths in totals.items():
        poles,finite,cut=0,0,0
        duffy=0j
        for rt,poly in paths.items():
            shift=rt[0]
            routes=tuple(tuple(S.expand(sum((r[j]-shift[j])*moms[j][mu] for j in range(2)))
                               for mu in range(4)) for r in rt)
            terms=defaultdict(lambda:S.Integer(0))
            for (k,e),a in poly.items():
                if not np.any(a):continue
                c=sum(L.num(a[ix])*prod(v[i] for i,v in zip(ix,pols[name]))
                      for ix in np.ndindex(a.shape) if a[ix])
                if c:
                    terms[k]+=c*prod(v**w for v,w in zip(sum(moms,()),e))
            shift_mom=tuple(sum(shift[j]*moms[j][mu] for j in range(2)) for mu in range(4))
            moved=defaultdict(lambda:S.Integer(0))
            for exp,c in terms.items():
                for u in product(*(range(k+1) for k in exp)):
                    moved[u]+=c*prod(S.binomial(k,j)*(-x)**(k-j) for x,k,j in zip(shift_mom,exp,u))
            kept=[(k,S.expand(v)) for k,v in moved.items() if S.expand(v)]
            if not kept:continue
            # Every genuine triangle has legs p, q, -p-q. Its scalar integral is common.
            if len(set(routes))==3:
                uq=list(dict.fromkeys(routes))
                expected=sorted([sum(w*w for w in p),sum(w*w for w in q),
                                 sum((u+w)**2 for u,w in zip(p,q))],key=str)
                assert sorted([R.sq(uq[a],uq[b]) for a,b in ((0,1),(1,2),(2,0))],key=str)==expected
            u,vv=R.reduce_row(routes,kept)
            poles+=u
            finite+=vv
            if check_integrals:
                raw_terms=[(k,str(v)) for k,v in kept]
                raw_moments=R.I.moments(raw_terms,len(routes))
                assert R.I.exact_pole(routes,raw_moments)==u,(name,u,routes)
                direct=sum(R.I.duffy(tuple(tuple(map(int,r)) for r in routes),raw_moments,120,1).values())
                tri=0j
                if vv.coeff(R.TRI):
                    unique=tuple(dict.fromkeys(routes))
                    triangle=R.I.moments([((0,0,0,0),"1")],3)
                    tri=complex(vv.coeff(R.TRI))*sum(R.I.duffy(tuple(tuple(map(int,r)) for r in unique),triangle,120,1).values())
                target=complex(vv.subs({R.TRI:0,R.LOG:0,R.L2:S.log(2),R.L5:S.log(5)}))+tri
                assert abs(direct-target)<2e-5,(name,routes,direct,target)
                duffy+=direct
        subs={}
        for j,mom in enumerate(moms):
            subs.update(zip(L.LEGS[j]["p"],[sum(L.num(a)*x for a,x in zip(r,mom)) for r in L.A4]))
            if name=="vector-antifield":
                if j==0: subs.update(zip(L.LEGS[0]["L"],pols[name][0]))
                else: subs.update(zip(L.LEGS[1]["Vd"],[sum(L.num(a)*x for a,x in zip(r,extV)) for r in L.A4]))
            elif name=="antighost":
                if j==0: subs.update(zip(L.LEGS[0]["L"],pols[name][0]))
                else: subs[L.LEGS[1]["cb"]]=1
            elif name=="gluino-pair":
                subs.update(zip(L.LEGS[j]["L"],pols[name][j]))
            elif j!=0 or name=="vector":
                vpol=ri if j==0 else extV
                subs.update(zip(L.LEGS[j]["V"],[sum(L.num(a)*x for a,x in zip(r,vpol)) for r in L.A4]))
            elif name!="vector":
                subs[L.LEGS[j]["D"]]=1
        for c0,c1 in zip(local[name],(poles,None)):
            if c1 is not None:
                assert S.cancel(c0.xreplace(subs)-c1)==0,(name,c0.xreplace(subs),c1)
        hat=S.expand(local[name][1].xreplace(subs))
        if check_integrals:
            print("Independent Duffy",name,complex(phases[name])*duffy,flush=True)
        assembled[name]=tuple(S.expand(phases[name]*x) for x in (poles,finite,hat))
    # At this field degree the only one-loop bulk terms are the two ordinary
    # two-point dressings of the oppositely-signed tree branches.
    # The gluino Euler factor has finite constant 1; V-antifield has 2.
    # In real epsilon_{abc} convention the signed relative residue is +C_adj.
    tree=2*v*tree_curvature_on_gluino
    bulk=2*tree # C_adj=2 for the real SU(2) basis used in A.contraction.
    return assembled,bulk

def marked():
    import run_ff as F
    e=A.contract_source(F.RS.operators()["ff"]["E"])
    ext=[("L",0,"C"),("V",1,"D")]
    total=S.Integer(0)
    for seq in L.sequences(F.ORD,2):
        if sum(v.order for v in seq)>2:continue
        r=A.Ring(ext,2)
        r.run(e,seq,ext,order=2)
        for data in L.store_to_polys(r.store,ext).values():
            for ck,vals in data.items():
                assert vals["pole"]=="0",vals
                total+=r.weights[L.ck_load(ck)]*S.sympify(vals["fin"])
    return S.expand(total)

def project_marked(expr,p,q,barlam,vec):
    sub=dict(zip(L.LEGS[0]["L"],(0,0,*barlam)))
    for j,m in enumerate((p,q)):
        sub.update(zip(L.LEGS[j]["p"],[sum(L.num(a)*x for a,x in zip(r,m)) for r in L.A4]))
    sub.update(zip(L.LEGS[1]["V"],[sum(L.num(a)*x for a,x in zip(r,vec)) for r in L.A4]))
    return S.expand(expr.xreplace(sub))

def main():
    parser=argparse.ArgumentParser()
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument("--duffy",action="store_true")
    mode.add_argument("--continuum",action="store_true")
    args=parser.parse_args()
    totals,local=raw()
    mark=marked()
    print("marked polynomial",mark,flush=True)
    points=[((1,1,0,0),(-1,0,1,0)),((1,0,2,0),(0,1,0,2)),((1,2,0,1),(-1,1,2,0))]
    if args.duffy:
        points=points[:1]
    if args.continuum:
        s=S.Symbol("s",real=True)
        p,q=(1,s,0,0),(0,0,1,0)
        R.logs=lambda x:{S.Integer(1):0,1+s*s:S.Symbol("log_1_plus_s2"),2+s*s:S.Symbol("log_2_plus_s2")}[S.expand(x)]
        points=[(p,q)]
    v=(0,0,0,1) if args.duffy else (1,0,0,1)
    for p,q in points:
        for barlam in ((1,0),(0,1)):
            res,bulk=reduce(totals,local,p,q,barlam,v,check_integrals=args.duffy)
            print(p,q,barlam,"individual",res,"bulk",bulk,flush=True)
            ordinary=tuple(S.cancel(sum(v[j] for v in res.values())) for j in range(3))
            answer=S.cancel(sum(ordinary[1:])+bulk)
            expected=project_marked(mark,p,q,barlam,v)
            assert ordinary[0]==0 and S.cancel(answer-expected)==0,(ordinary,answer,expected)
            print("source",ordinary,"with sewn bulk",answer,"marked",expected,flush=True)

if __name__=="__main__":
    main()
