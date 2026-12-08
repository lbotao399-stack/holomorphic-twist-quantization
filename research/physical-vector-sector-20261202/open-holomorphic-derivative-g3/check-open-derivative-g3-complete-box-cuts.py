#!/usr/bin/env python3
"""Census and independent maximal residues for all ordinary open-source Ward boxes."""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import permutations
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(name):
    return SourceFileLoader(name,str(H/(name+".py"))).load_module()
X=load("check-bb-g3-ordinary-box-cut")
G=load("replay-open-derivative-g3-incoming-generic-probe")
B,L,M=X.B,X.L,X.M
OUT,MASTER=G.R,G.M
ZERO=S.Integer(0)

def census(nonderivative=False, box_only=True, order=3, barred=True):
    ff=G.P.F.relative_sources(False)
    fa=G.P.F.relative_sources(True)
    if nonderivative:
        ff={"plain":M.product(M.f_part("A"),M.f_part("B"),"undifferentiated")}
        # This source-antifield branch never has a four-distinct-route cut.
        fa={}
    gg,gh,mix=M.gaugino_gluon(),M.ghost_gluon(),M.mixing()
    plus,minus=(X.U.jrigid(j) for j in (0,1))
    assert np.array_equal(minus.terms[0].tensor,G.P.F.rigid_vertex().terms[0].tensor)
    gs=G.P.F.R.R.g3,G.P.F.R.R.g4
    if barred:
        gs=tuple(map(G.P.F.barred,gs))
    vdd=L.v_dd_vertex()
    candidates=(
        ("vector",ff,(),gs,("V","V","V")),
        ("gluino-pair",ff,(gg,gg),(gg,*gs),("L","L","V")),
        ("source-minus",fa,(),gs,("D","V","V")),
        ("bulk-plus",ff,(plus,),gs,("D","V","V")),
        ("bulk-minus",ff,(minus,),gs,("D","V","V")),
        ("gauge-plus",ff,(X.U.jgauge(0),mix),(gg,gh,*gs),("D","V","V")),
        ("gauge-minus",ff,(X.U.jgauge(1),mix),(gg,gh,*gs),("D","V","V")),
        ("vector-antifield",ff,(vdd,gg,mix),(gg,gh,*gs),("L","Vd","V")),
        ("antighost",ff,(gh,gg,mix),(gg,gh,*gs),("L","cb","V")),
    )
    for name,sources,base,verts,kinds in candidates:
        kinds=kinds[:order]
        ext=[(f,i,"CDE"[i]) for i,f in enumerate(kinds)]
        budget=order-sum(v.order for v in base)
        combos=set()
        for extra in L.sequences(verts,budget):
            if sum(v.order for v in extra)<=budget:
                combos.update(permutations(base+tuple(extra)))
        for seq in sorted(combos,key=lambda x:tuple(t.name for t in x)):
            if box_only and len(seq)<3:
                continue
            s0=order-sum(t.order for t in seq)
            n=order-sum(len(t.terms[0].slots)-2 for t in seq)
            assert all(len(u.slots)==len(t.terms[0].slots) for t in seq for u in t.terms)
            for source in sources.values():
                terms=[t for t in source.terms if t.order==s0 and len(t.slots)==n+2]
                if terms:
                    yield name,B.Vertex(source.name,terms,0),seq,ext

@lru_cache(None)
def weight(ck,c):
    if c[:2]==(0,0):
        return sum(int(OUT.O.contract(ck,dict(zip("ABCDE",(a,a,*c[2:]))))) for a in (1,2,3))
    return int(OUT.O.contract(ck,dict(zip("ABCDE",c))))

class CutRing(X.CutRing):
    def __init__(self,ext,mom,pol,sgn,colors,box_only=True):
        super().__init__(ext,mom,pol,sgn)
        self.colors=colors
        self.box_only=box_only

    def evaluate(self,terms,legs,lines,assign,exts,results):
        route=np.zeros((len(terms),len(self.mom)),dtype=int)
        for (v,_),j in assign.items():
            if v:
                route[v:,j]+=1
        route=tuple(tuple(map(int,r)) for r in route)
        self.count[len(set(route))]+=1
        if len(set(route))<2 or self.box_only and len(set(route))!=4:
            return
        item=self.colour(terms,lines,assign,exts)
        if item is None:
            return
        kcol=item[1]
        w=self.sign*weight(kcol,self.colors)
        if not w:
            return
        out=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,terms,legs,lines,assign,exts,out)
        for (length,key),vals in out.get(kcol,{}).items():
            assert length==len(route)
            if 0 not in vals:
                continue
            v=vals[0]
            for p in self.pol:
                v=np.tensordot(v,p,axes=(0,0))
            self.rows[route][key]+=v*w

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("dest",type=Path)
    ap.add_argument("--families",nargs="+")
    ap.add_argument("--exchange-vectors",action="store_true")
    ap.add_argument("--check-reduction",action="store_true")
    ap.add_argument("--undifferentiated-control",action="store_true")
    ap.add_argument("--trace-control",action="store_true")
    args=ap.parse_args()
    dest=args.dest
    X.regression()
    mom=np.array(G.MOM)
    pol=tuple(map(np.array,G.POL))
    ext_colors=(0,0,1,2,3) if args.trace_control else G.COLOR
    if args.exchange_vectors:
        mom=mom[[0,2,1]]
        pol=pol[0],pol[2],pol[1]
        ext_colors=(*ext_colors[:3],ext_colors[4],ext_colors[3])
    assert np.array_equal(M.QV_bar_spinor()@pol[0],G.RIGID_CARTESIAN)
    sums=defaultdict(lambda:defaultdict(lambda:ZERO))
    tally=Counter()
    crosschecks=Counter()
    for name,src,seq,ext in census(args.undifferentiated_control or args.trace_control):
        if args.families and name not in args.families:
            continue
        partner_name=name.replace("gauge-","bulk-")
        for j,(mm,pp,sgn) in enumerate(X.partners(partner_name,mom,pol[1:],pol[0])):
            colors=ext_colors if not j else (*ext_colors[:3],ext_colors[4],ext_colors[3])
            # The contracted driver multiplies the exchanged vector by -1
            # *instead of* permuting its fixed antisymmetric trace colors.
            # Physical color labels are exchanged explicitly here. The
            # Grassmann sign in each Euler map remains in pp / sgn.
            ring=CutRing(ext,mm,pp,sgn*(-1)**j,colors)
            ring.run(src,seq,ext,order=3)
            tally[name]+=ring.count[4]
            for rr,q in sorted(ring.rows.items()):
                actuals=tuple(tuple(map(int,x)) for x in np.array(rr)@mm)
                key=MASTER.scalar_symbol(tuple(dict.fromkeys(actuals)))
                poly=tuple((k,str(L.num(z))) for k,z in sorted(q.items()) if z!=0)
                val=X.cut(actuals,poly)
                if args.check_reduction and poly and not crosschecks[name]:
                    _,reduced=MASTER.reduce(actuals,poly)
                    other=reduced.coeff(key)
                    assert S.expand(other-val)==0,(name,actuals,val,other)
                    crosschecks[name]+=1
                if val:
                    sums[key][name]+=val
    result={}
    for key,items in sorted(sums.items(),key=lambda row:str(row[0])):
        res={k:str(S.expand(v)) for k,v in sorted(items.items()) if v}
        total=S.expand(sum(items.values()))
        result[str(key)]={"rows":res,"total":str(total)}
        print(key,res,"sum",total,flush=True)
    print("four-route Wick candidates",dict(tally),flush=True)
    print("independent scalar reductions",dict(crosschecks),flush=True)
    dest.write_text(json.dumps({"masters":result,"counts":dict(tally),
                                "independent_scalar_reductions":dict(crosschecks)},indent=2)+"\n")
if __name__=="__main__":
    main()
