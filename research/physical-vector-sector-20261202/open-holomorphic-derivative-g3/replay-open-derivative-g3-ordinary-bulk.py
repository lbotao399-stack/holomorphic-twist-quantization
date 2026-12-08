#!/usr/bin/env python3
"""Ordinary one-loop bulk sewn into the two open-color tree sources."""
import json
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import permutations, product
from math import prod
from pathlib import Path
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(n): return SourceFileLoader(n,str(H/f"{n}.py")).load_module()
B=load("check-bb-g3-ordinary-bulk-sewing")
N=load("replay-open-derivative-g3-nonlinear-lower")
I=N.I
M,L,K=B.M,B.L,B.K

def tree(anti,mom,pol,col,kinds,order,ab,source=None):
    vals={}
    eps=N.C.OUT.O.eps
    for label,op in (source or N.G.P.F.relative_sources(anti)).items():
        total=0j
        for t in op.terms:
            if len(t.slots)!=len(kinds) or t.order!=order:
                continue
            for perm in permutations(range(len(kinds))):
                if any(slot.f!=kinds[perm[i]] for i,slot in enumerate(t.slots)):
                    continue
                fixed={"A":ab[0],"B":ab[1]}|{slot.col:col[perm[i]] for i,slot in enumerate(t.slots)}
                letters=sorted({i for x in t.colour for i in (x[1:] if x[0]=="d" else x)}-fixed.keys())
                cw=0
                for c in product((1,2,3),repeat=len(letters)):
                    z=fixed|dict(zip(letters,c))
                    cw+=prod(int(z[x[1]]==z[x[2]]) if x[0]=="d" else eps(tuple(z[u] for u in x))
                             for x in t.colour)
                if not cw:continue
                a=t.tensor
                for i,slot in enumerate(t.slots):
                    e=pol[perm[i]]
                    a=np.tensordot(a,e,axes=(0,0)) if slot.axis() else a*e
                for n in t.mom_slots:
                    a=np.tensordot(a,mom[perm[n]],axes=(0,0))
                total+=a*cw
        vals[label]=L.num(total)
    return vals

def raw_bulk(mom,lam,w):
    rows={}
    for which in ("Euler","rigid"):
        fp=np.array((0,1,0,0)) if which=="Euler" else M.f_part()[0].tensor@(-mom[0])
        pol=(fp,lam,w)
        ext=[(x,j,"CDE"[j]) for j,x in enumerate(("L" if which=="Euler" else "Vd","L","V"))]
        for family,variants,coeff in B.D.configs(which):
            route_data=defaultdict(lambda:defaultdict(complex))
            pole,hat=0j,0j
            for src,seq in variants:
                order=sum(v.order for v in seq)
                r=B.Raw(ext,mom,pol)
                r.run(src,seq,ext,order=order)
                t=B.H.Check(mom,pol,1)
                t.run(src,seq,ext,order=order)
                pole+=t.pole
                hat+=t.hat_finite
                for rt,row in r.data.items():
                    for k,v in row.items(): route_data[rt][k]+=v
            out=[]
            res=[S.S.Zero,S.S.Zero]
            for rt,row in sorted(route_data.items()):
                numerator=[(k,str(L.num(v))) for k,v in sorted(row.items()) if v]
                if not numerator:continue
                a,b=K.reduce(rt,numerator)
                params=I.moments(numerator,len(rt))
                assert a==I.exact_pole(rt,params)
                masters={k:sum(I.integrate(K.MASTER[k],I.moments([((0,0,0,0),"1")],len(K.MASTER[k])),40,1)[1].values())
                         for k in b.free_symbols if k in K.MASTER}
                err=abs(sum(I.integrate(rt,params,40,1)[1].values())-complex(b.subs(K.LOG,0).xreplace(masters)))
                assert err<2e-8,(which,family,rt,err)
                out.append(dict(routes=rt,numerator=numerator,pole=str(a),barred_finite=str(b),error=float(err)))
                res[0]+=a
                res[1]+=b
            assert S.expand(res[0])==L.num(pole)
            rows[(which,family)]=[coeff*S.expand(v) for v in (*res,L.num(hat))],out
    return rows

def main():
    A,Bc,P,Q,R=N.G.COLOR
    p,q,r=map(np.array,N.G.MOM)
    lam,v,w=map(np.array,N.G.POL)
    mom=(p,q,r)
    e=(1j*np.einsum("m,mab->ab",p,np.array([M.C4@t for t in M.GAM]))@lam)[1]
    rigid=M.QV_bar_spinor()@lam
    tv=tree(False,mom,(rigid,v,w),(P,Q,R),("V","V","V"),1,(A,Bc))
    td=tree(True,mom,(e,v,w),(P,Q,R),("D","V","V"),1,(A,Bc))
    # The normalized physical ordered rigid coefficient carries the V‡ minus.
    z=p+r
    ep=N.C.OUT.O.eps
    # Factor multiplying the canonical curvature row, before the BV sign.
    probe=M.f_part()[0].tensor@z
    j=next(i for i,x in enumerate(probe) if x)
    basis=np.eye(4)[j]
    color=(Bc,P,R)
    sew_r=S.expand(tree(False,(z,q),(basis,v),(Bc,Q),("V","V"),0,(A,Bc))["partial"]/L.num(probe[j]))
    for k,vec in enumerate(np.eye(4)):
        entry=tree(False,(z,q),(vec,v),(Bc,Q),("V","V"),0,(A,Bc))
        assert entry["partial"]==S.expand(sew_r*L.num(probe[k]))
        assert entry["connection"]==0
    assert ep(color)==-ep((1,2,3))
    sew_e=tree(True,(z,q),(1,v),(Bc,Q),("D","V"),0,(A,Bc))["partial"]
    assert all(x==0 for x in tree(False,(p+q,r),(basis,w),(Bc,R),("V","V"),0,(A,Bc)).values())
    assert all(x==0 for x in tree(True,(p+q,r),(1,w),(Bc,R),("D","V"),0,(A,Bc)).values())
    print("cubic tree V, D and quadratic sewings:",tv,td,sew_r,sew_e,ep(color),flush=True)
    rows={}
    piece={}
    for (which,fam),(abc,graph) in raw_bulk(np.array((-z,p,r)),lam,w).items():
        factor=ep(color)*(sew_e if which=="Euler" else -sew_r)
        key=f"{which}/{fam}"
        piece[key]=[S.expand(factor*t) for t in abc]
        rows[key]={"factor":str(factor),"groups":graph,
                   "canonical_bulk":list(map(str,abc)),"sewn_bulk":list(map(str,piece[key]))}
    V,D=sum(tv.values()),sum(td.values())
    ss=int(p@p)
    piece["two-point"]=(
       2*(V+D),2*(V*(2+K.LOG-S.log(ss))+D*(1+K.LOG-S.log(ss))),S.S.Zero)
    total=[S.expand(sum(x[j] for x in piece.values())) for j in range(3)]
    assert total[1].coeff(K.LOG)==total[0]
    lower=json.loads((H/"out/open-relative-g3-nonlinear-lower.json").read_text())["subtotals"]
    ordinary=[S.expand(S.sympify(lower[k][1])+t) for k,t in zip(("pole","barred_finite"),total)]
    assert ordinary==[0,S.Rational(6407,480)-S.Rational(4277,480)*S.I]
    assert total[2]==-22+6*S.I
    for a,b,c,kinds in ((False,rigid,tv,("V","V","V")),(True,e,td,("D","V","V"))):
        assert tree(a,(p,r,q),(b,w,v),(P,R,Q),kinds,1,(A,Bc))==c
    for k,v in piece.items():print(k,*v,flush=True)
    print("Bulk subtotal:",*total,flush=True)
    print("Barred full ordinary:",*ordinary,flush=True)
    (H/"out/open-relative-g3-ordinary-bulk.json").write_text(json.dumps(
        {"tree":dict(V={k:str(v) for k,v in tv.items()},D={k:str(v) for k,v in td.items()},
                     sews=dict(rigid=str(sew_r),Euler=str(sew_e))),
         "three_point":rows,"two_point":list(map(str,piece["two-point"])),
         "bulk":list(map(str,total)),"source_plus_bulk_barred":list(map(str,ordinary))},indent=2)+"\n")

if __name__=="__main__":main()
