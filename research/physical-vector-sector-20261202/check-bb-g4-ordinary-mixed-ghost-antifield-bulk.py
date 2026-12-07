#!/usr/bin/env python3
"""Ordinary mixed ghost–antifield bulk diagrams with explicit tree-source sewing."""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import permutations, product
from math import prod
import json
from pathlib import Path

import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
from importlib.machinery import SourceFileLoader

def load(name):
    return SourceFileLoader(name,str(H/(name+".py"))).load_module()

W=load("check-bb-g3-ordinary-mixed-ghost-antifield-bulk")
U=load("check-bb-g4-ordinary-mixed-ghost-antifield-upper")
B,L,F=U.B,U.L,U.F
C=U.G.C
zero=S.S.Zero
BASE=U.BASE
Vd,G,J=W.Vd,W.G,W.J
BASIS=np.eye(4,dtype=int)

@lru_cache(None)
def weight(key,colors):
    if colors in C.PROBES[len(colors)]:
        return C.weights(key,len(colors))[C.PROBES[len(colors)].index(colors)]
    fs,ds=key
    names=C.incidences(key,len(colors))
    ans=0
    for trial in product((1,2,3),repeat=len(names)):
        val=dict(zip(C.SYMBOLS,colors))|dict(zip(names,trial))
        if all(val[a]==val[b] for a,b in ds):
            w=1
            for row in fs:w*=C.structure(*(val[z] for z in row))
            ans+=w
    return ans

class Ring(U.MixedRing):
    def __init__(self,mom,pol,ext,colors,local):
        super().__init__(mom,pol,ext,0,local)
        self.color_tuple=colors
        if local and len(ext)<4:self.E=W.U.K.TaylorAtPoint(mom)

    def evaluate(self,terms,legs,lines,assign,ext,res):
        ck=self.colour(terms,lines,assign,ext)
        if ck is None:return
        key=ck[1]
        w=weight(key,self.color_tuple)
        if not w:return
        array=np.zeros((len(terms),self.n),dtype=int)
        for (i,_),j in assign.items():
            if i:array[i:,ext[j][1]]+=1
        route=tuple(sorted(tuple(map(int,r)) for r in array@self.mom))
        if len(set(route))<2:return
        proj=self.projected(terms,assign)
        ee=[("X" if f=="V" else "Xd" if f=="Vd" else f,j,c) for f,j,c in ext]
        x=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,proj,legs,lines,assign,ee,x)
        x=x.get(key,{})
        if self.check<4:
            y=defaultdict(lambda:defaultdict(dict))
            B.Ring.evaluate(self,terms,legs,lines,assign,ext,y)
            y=y.get(key,{})
            for k in x.keys()|y.keys():
                for n in x.get(k,{}).keys()|y.get(k,{}).keys():
                    a=self.spin(x.get(k,{}).get(n,0),ext,True)
                    b=self.spin(y.get(k,{}).get(n,0),ext,False)
                    assert L.num(a)==L.num(b),(k,n,a,b)
            self.check+=1
        self.sites+=1
        for k,vals in x.items():
            if self.local:
                assert k in (self.E.zero_e,getattr(self.E,"degree_one",None))
                self.pole+=w*self.spin(vals.get(0,0),ext,True)
                self.hatfin-=2*w*self.spin(vals.get(1,0),ext,True)
            else:
                length,p=k
                assert length==len(route)
                self.rows[route][p]+=w*self.spin(vals.get(0,0),ext,True)


def tree(src,slots,mom,pol,col,order):
    z=0j
    for t in src.terms:
        if t.order!=order or len(t.slots)!=len(slots):continue
        assert not t.hat_mom and not any(x.hat for x in t.slots)
        for p in permutations(range(len(slots))):
            if any(s.f!=slots[j] for s,j in zip(t.slots,p)):continue
            cs={s.col:col[j] for s,j in zip(t.slots,p)}
            labels=sorted({x for r in t.colour for x in (r[1:] if r[0]=="d" else r)}-cs.keys())
            w=0
            for a in product((1,2,3),repeat=len(labels)):
                c=cs|dict(zip(labels,a))
                w+=prod(int(c[r[1]]==c[r[2]]) if r[0]=="d" else C.structure(*(c[x] for x in r))
                        for r in t.colour)
            if not w:continue
            k=t.tensor
            for s,j in zip(t.slots,p):
                if s.axis():k=np.tensordot(k,pol[j],axes=(0,0))
            for j in t.mom_slots:k=np.tensordot(k,mom[p[j]],axes=(0,0))
            z+=w*k
    return L.num(z)

def tree_setups(mom,vec,colors):
    P=np.array(mom)
    n=len(P)
    ex=("c","D")+("V",)*(n-2)
    pol=(np.zeros(4),np.zeros(4),*vec)
    vector_slots=tuple(range(2,n))
    # The anchor must be the unique exterior vector antifield or unique
    # exterior gluino antifield in the respective sectors.
    groups=[("D-spectator-linear",(1,),W.U.s_minus("D"),"V","Vd",Vd,())]
    for j in vector_slots:
        groups.extend(((f"V{j}-spectator-gluino-linear",(j,),W.U.s_minus("D"),"D","L",G,()),
                       (f"V{j}-spectator-rigid-linear",(j,),W.U.ff,"V","Vd",Vd,(J,)),
                       (f"V{j}-spectator-mixing-linear",(j,),W.U.ff,"V","Vd",Vd,(G,W.U.mix)),
                       (f"DV{j}-spectator-nonlinear",(1,j),W.U.s_minus("D"),"V","Vd",Vd,())))
    if n==4:
        groups.extend((("VV-spectator-gluino-nonlinear",vector_slots,W.U.s_minus("D"),"D","L",G,()),
                       ("VV-spectator-rigid-nonlinear",vector_slots,W.U.ff,"V","Vd",Vd,(J,)),
                       ("VV-spectator-mixing-nonlinear",vector_slots,W.U.ff,"V","Vd",Vd,(G,W.U.mix))))
    for name,spect,src,tree_join,field,anchor,extra in groups:
        active=tuple(j for j in range(n) if j not in spect)
        order=n+1-len(spect)
        Q=sum(P[j] for j in active)
        tp=(Q,*[P[j] for j in spect])
        tree_species=(tree_join,*[ex[j] for j in spect])
        bulk_species=(field,*[ex[j] for j in active])
        bp=np.array((-Q,*[P[j] for j in active]))
        assert not bp.sum(axis=0).any()
        for adj in (1,2,3):
            tc=(adj,*[colors[j] for j in spect])
            bc=(adj,*[colors[j] for j in active])
            tail=tuple(pol[j] for j in spect)
            if field=="L":
                grad=tree(src,tree_species,tp,(np.zeros(4),*tail),tc,len(spect)-1)
                if not grad:continue
                unit=BASIS[1]
            else:
                unit=tuple(-tree(src,tree_species,tp,(e,*tail),tc,len(spect)-1) for e in BASIS)
                if not any(unit):continue
                grad=S.Integer(1)
            yield f"{name}-{adj}",bulk_species,bp,(unit,*[pol[j] for j in active]),bc,grad,anchor,extra,order

def wick(setup):
    name,fs,mom,pol,colors,grad,anchor,extra,order=setup
    e=[(f,j,C.SYMBOLS[j]) for j,f in enumerate(fs)]
    raw=defaultdict(lambda:defaultdict(lambda:zero))
    local=[zero,zero]
    records=[]
    src=B.Vertex(anchor.name,[B.Term(t.slots,t.tensor,t.mom_slots,t.hat_mom,t.bilinears,
                                     t.colour,t.name,t.order+anchor.order) for t in anchor.terms],0)
    for seq in W.tails(extra,order-anchor.order-sum(v.order for v in extra)):
        pole=hatf=zero
        counts=[]
        for loc in (True,False):
            sv,vs=(src,seq) if loc else (W.T.barred(src),tuple(map(W.T.barred,seq)))
            if not sv.terms or not all(x.terms for x in vs):
                counts.append((0,0))
                continue
            ring=Ring(mom,np.array(pol,complex),e,colors,loc)
            ring.run(sv,vs,e,order=order)
            counts.append((ring.sites,ring.check))
            if loc:
                pole,hatf=(S.expand(grad*L.num(x)) for x in (ring.pole,ring.hatfin))
                local[0]+=pole
                local[1]+=hatf
            else:
                for r,row in ring.rows.items():
                    for k,z in row.items():raw[r][k]+=grad*L.num(z)
        if any(x[0] for x in counts):
            records.append({"vertices":(anchor.name,*[v.name for v in seq]),"local_and_barred_wick":counts,
                            "pole_and_explicit_hat":list(map(str,(pole,hatf)))})
    data={"bulk_species":fs,"bulk_colors":colors,"bulk_momenta":mom.tolist(),
          "bulk_polarizations":[[str(L.num(z)) for z in v] for v in pol],
          "source_factor":str(grad),"bulk_order":order,"cycles":records,
          "pole_and_explicit_hat":list(map(str,map(S.expand,local))),
          "routes":[(r,a) for r,row in sorted(raw.items()) if
                    (a:=[(k,str(s)) for k,z in sorted(row.items()) if (s:=S.expand(z))])]}
    print(name,"Wick",sum(sum(x[0] for x in r["local_and_barred_wick"]) for r in records),
          "routes",len(data["routes"]),"pole/hat",*data["pole_and_explicit_hat"],flush=True)
    BASE.mkdir(parents=True,exist_ok=True)
    (BASE/f"bulk-{name}.wick.json").write_text(json.dumps(data,separators=(",",":"))+"\n")

def integrate(name):
    body=(BASE/f"bulk-{name}.wick.json").read_bytes()
    digest=sha256(body).hexdigest()
    data=json.loads(body)
    routes=data.pop("routes")
    dest=BASE/f"bulk-{name}.routes.jsonl"
    prior=list(map(json.loads,dest.read_text().splitlines())) if dest.exists() else []
    if prior:assert prior.pop(0)==digest
    else:dest.write_text(json.dumps(digest)+"\n")
    assert len(prior)<=len(routes)
    p=f=zero
    repeated=0
    with dest.open("a",buffering=1) as journal:
        for i,(rt,terms) in enumerate(routes):
            key=tuple(map(tuple,rt))
            for v,k in Counter(key).items():
                if k<2:continue
                assert sum(S.sympify(c)*S.prod((-x)**e for x,e in zip(v,m)) for m,c in terms)==0,(name,v)
                repeated+=1
            if i<len(prior):
                r,a,b=prior[i]
                assert r==rt
                a,b=S.sympify(a),S.sympify(b)
            else:
                a,b=F.reduce(key,[(tuple(k),z) for k,z in terms])
                journal.write(json.dumps([rt,str(a),str(b)])+"\n")
            p+=a
            f+=b
    p,f=map(S.expand,(p,f))
    pl,h=map(S.sympify,data.pop("pole_and_explicit_hat"))
    assert p==pl==f.coeff(F.LOG),(name,p,pl,f.coeff(F.LOG))
    data.update({"pole_barred_finite_hat":list(map(str,(p,f,h))),"routes":len(routes),
                 "soft_repeated_routes_checked":repeated,"wick_sha256":digest})
    (BASE/f"bulk-{name}.result.json").write_text(json.dumps(data,indent=2)+"\n")
    print(name,"integrated",len(routes),"pole/hat",p,h,flush=True)
    return data

def assemble(names,calibrate):
    rows={n:json.loads((BASE/f"bulk-{n}.result.json").read_text()) for n in names}
    bulk=[S.expand(sum(S.sympify(r["pole_barred_finite_hat"][j]) for r in rows.values())) for j in range(3)]
    out={"bulk_marked_used_as_input":False,"bulk_total":list(map(str,bulk)),"sewings":rows}
    if calibrate:
        old=json.loads(W.T.output("bulk",0).read_text())
        assert bulk==list(map(S.sympify,old["bulk_total"])),(bulk,old["bulk_total"])
        fn="bulk-calibration-g3.json"
    else:
        old=json.loads((U.BASE/"complete-lower.json").read_text())
        assert tuple(map(tuple,old["momenta"]))==U.P
        assert tuple(map(tuple,old["vector_polarizations"]))==U.V and tuple(old["colors"])==U.COL
        total=[S.expand(x+S.sympify(y)) for x,y in zip(bulk,old["source_subtotal_pole_barred_finite_hat"])]
        out["ordinary_source_plus_bulk"]=list(map(str,total))
        assert total[0]==0
        if U.COL==(1,2,1,2): assert total[2]==0
        # Inspect the independently computed marked result only after the
        # unmarked sum, using exactly the same color and polarizations.
        mark=(H/"out/bb-g4-marked-mixed-ghost-antifield.json").read_bytes()
        mark_data=json.loads(mark)
        vet=next(a for a in mark_data["results"] if a["engine_antifield_component"]==1)
        traces=[C.trace(U.COL,w) for w in C.WORDS[4]]
        marked=S.expand(sum(a*b*c*S.sympify(row[4*i+j])
                            for row,b in zip(vet["signed_engine_trace_tensors"],traces)
                            for i,a in enumerate(U.V[0]) for j,c in enumerate(U.V[1]) if a and c))
        final=S.expand(total[1]+total[2])
        assert final==marked==0,(total,marked)
        out["marked_compared_only_after_assembly"]=str(marked)
        out["independent_marked_sha256"]=sha256(mark).hexdigest()
        out["literal_result_stripping_t_g4_over_4pi_squared"]=str(final/4)
        fn="complete-bulk.json"
    (BASE/fn).write_text(json.dumps(out,indent=2)+"\n")
    print(fn,"bulk pole and hat",bulk[0],bulk[2],"full subtotal",out.get("ordinary_source_plus_bulk"),flush=True)

def main():
    global BASE
    p=argparse.ArgumentParser()
    p.add_argument("--stage",choices=("wick","reduce","both","assemble"),default="both")
    p.add_argument("--calibrate",action="store_true")
    p.add_argument("--name",nargs="+")
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    if a.output is not None:BASE=a.output
    else:
        if a.calibrate:BASE=BASE/"calibration-g3"
    cfg=(W.T.P,(W.T.V,),(1,2,3)) if a.calibrate else (U.P,U.V,U.COL)
    setups=list(tree_setups(*cfg))
    for x in setups:
        name=x[0]
        if a.name and name not in a.name:continue
        if a.stage in ("wick","both"):wick(x)
        if a.stage in ("reduce","both"):integrate(name)
    if a.stage in ("both","assemble") and not a.name:
        assemble([x[0] for x in setups],a.calibrate)

if __name__=="__main__": main()
