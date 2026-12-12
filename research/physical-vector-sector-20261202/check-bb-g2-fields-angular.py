#!/usr/bin/env python3
"""Unrestricted two-field Ward comparison for the contracted physical bb."""
from collections import defaultdict
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import product
from math import prod
from pathlib import Path
import json
import sympy as S
from sympy.polys.rings import ring
import numpy as np
H=Path(__file__).resolve().parent
def load(name):
    return SourceFileLoader(name,str(H/(name+".py"))).load_module()
G=load("check-bb-g2-minus-antifield-angular")
W=load("check-bb-g2-ordinary-two-field-ward")
u,v,b,c=G.u,G.v,G.b,G.c
p,q=S.symbols("p:4"),S.symbols("q:4")
x=G.x
def pols(spin,mu):
    M,L=W.M,W.L
    barlam=tuple(int(k==spin) for k in range(2))
    extV=tuple(int(k==mu) for k in range(4))
    ri=tuple(L.num(z) for z in M.QV_bar_spinor()[:,spin+2])
    eplus,eminus=(S.I*sum(p[m]*L.num((M.C4@M.GAM[m])[j,spin+2]) for m in range(4)) for j in (0,1))
    gv=tuple(2*S.I*sum(L.num(W.A.U.jrigid(j).terms[0].tensor[m,mu])*q[m] for m in range(4)) for j in (0,1))+(0,0)
    pp={"vector-antifield":((0,0,*barlam),extV),"antighost":((0,0,*barlam),),"gluino-pair":((0,0,*barlam),gv),"vector":(ri,extV),"source-minus":(extV,),"bulk-minus":(extV,),"bulk-plus":(extV,)}
    phases=dict(zip(pp,(-sum(a*a for a in q),-S.I*q[mu],-1,1,eminus,eminus,eplus)))
    t=M.f_part()[0].tensor
    tr=sum(L.num(t[m,n])*ri[m]*p[n] for m,n in product(range(4),repeat=2))
    assert S.expand(tr+L.num(M.KS)*eminus)==0
    bulk=4*tr*sum(L.num(t[mu,n])*q[n] for n in range(4))
    subs={}
    for j,mom in enumerate((p,q)):
        subs.update(zip(L.LEGS[j]["p"],[sum(L.num(a)*y for a,y in zip(row,mom)) for row in L.A4]))
    return pp,phases,bulk,subs

def sew(totals,local,spin,mu):
    pp,phases,bulk,subs=pols(spin,mu)
    L=W.L
    paths=defaultdict(lambda:0)
    pole_local=0
    zhat=0
    for name,rs in totals.items():
        st=dict(subs)
        if name=="vector-antifield":
            st.update(zip(L.LEGS[0]["L"],pp[name][0]))
            st.update(zip(L.LEGS[1]["Vd"],[L.num(r[mu]) for r in L.A4]))
        elif name=="antighost":
            st.update(zip(L.LEGS[0]["L"],pp[name][0]))
            st[L.LEGS[1]["cb"]]=1
        elif name=="gluino-pair":
            for j in range(2): st.update(zip(L.LEGS[j]["L"],pp[name][j]))
        else:
            st.update(zip(L.LEGS[1]["V"],[L.num(r[mu]) for r in L.A4]))
            if name=="vector":
                st.update(zip(L.LEGS[0]["V"],[sum(L.num(a)*z for a,z in zip(r,pp[name][0])) for r in L.A4]))
            else: st[L.LEGS[0]["D"]]=1
        pole_local+=phases[name]*local[name][0].xreplace(st)
        zhat+=phases[name]*local[name][1].xreplace(st)
        for rt,poly in rs.items():
            shift=rt[0]
            rts=tuple(tuple(a-z for a,z in zip(row,shift)) for row in rt)
            shift_mom=tuple(a*shift[0]+d*shift[1] for a,d in zip(p,q))
            terms=defaultdict(lambda:0)
            for (k,e),a in poly.items():
                if not np.any(a):continue
                z=sum(L.num(a[ix])*prod(t[j] for j,t in zip(ix,pp[name])) for ix in np.ndindex(a.shape) if a[ix])
                if z:terms[k]+=z*prod(t**j for t,j in zip(p+q,e))
            expr=sum(S.expand(z)*prod((a-d)**j for a,d,j in zip(x,shift_mom,k)) for k,z in terms.items())
            paths[rts]+=phases[name]*expr
    assert S.expand(pole_local)==0, (spin,mu,pole_local)
    return {rt:S.expand(z) for rt,z in paths.items()},S.expand(zhat),bulk

def main():
    totals,local=W.raw(); mark=W.marked()
    G.W.Q.variables=x+p+q
    rules=[sum(z*z for z in u)-1,sum(z*z for z in v)-1,sum(a*d for a,d in zip(u,v))]
    scalar=S.QQ.frac_field(b,c)
    complex_mom,*_=ring((b,c),S.QQ_I)
    frame,*_=ring(u+v+(b,c),S.QQ_I,order="grevlex")
    gb=[frame.from_expr(g) for g in S.groebner(rules,*u,*v,b,c,order="grevlex",domain=S.QQ_I)]
    sub=dict(zip(p+q,u+tuple(b*a+c*d for a,d in zip(u,v))))
    @lru_cache(None)
    def reduced(co):
        rem=frame.from_expr(S.expand(co)).rem(gb)
        out=defaultdict(lambda:complex_mom.zero)
        for ex,a in rem.items():
            out[ex[:8]]+=complex_mom.term_new(ex[8:],a)
        return out
    @lru_cache(None)
    def get_integral(rt,ex):
        return tuple(scalar.from_sympy(y) for y in G.integral(rt,ex))
    rows=[]
    bulk_nonzero=False
    for spin,mu in product(range(2),range(4)):
        paths,hat,bulk=sew(totals,local,spin,mu)
        bulk_nonzero |= bool(S.expand(bulk))
        marked=W.project_marked(mark,p,q,tuple(int(k==spin) for k in range(2)),tuple(int(k==mu) for k in range(4)))
        pairs=[]
        denom=scalar.field.ring.one
        for rt,z in sorted(paths.items()):
            zz=G.project(z)
            if not zz:continue
            distances=[S.expand((x0-x1+b*(y0-y1))**2+c**2*(y0-y1)**2)
                       for j,(x0,y0) in enumerate(sorted(set(rt)))
                       for x1,y1 in sorted(set(rt))[j+1:]]
            assert all(s in G.scales for s in distances),(rt,distances)
            if len(set(rt))==3: assert sorted(distances,key=str)==sorted(G.scales,key=str)
            print(spin,mu,rt,len(zz),flush=True)
            for ix,co in sorted(zz.items()):
                val=get_integral(rt,ix)
                for a in val:
                    if a: denom=denom.lcm(a.denom)
                pairs.append((rt,ix,co,val))
        sums=defaultdict(lambda:complex_mom.zero)
        for rt,ix,co,val in pairs:
            scaled=[(j,complex_mom.from_dict((a.numer*denom.exquo(a.denom)),orig_domain=S.QQ))
                    for j,a in enumerate(val) if a]
            for k,d in reduced(co.as_expr()).items():
                for j,w in scaled:
                    sums[j,k]+=d*w
        factor=complex_mom.from_dict(denom,orig_domain=S.QQ)
        for k,d in reduced(S.expand((hat+bulk-marked).xreplace(sub))).items():
            sums[1,k]+=d*factor
        assert not any(sums.values()),(spin,mu,[(k,y.as_expr()) for k,y in sums.items() if y])
        print("Exact zero remainder:",spin,mu,flush=True)
        rows.append(dict(dotted_spin=spin+1,vector_cartesian_component=mu,marked_engine=str(marked),hat_finite_engine=str(hat),bulk_finite_engine=str(S.expand(bulk)),master_remainders=["0"]*6))
    assert bulk_nonzero, "Dropping the ordinary two-point bulk correction must fail."
    (H/"out/bb-g2-fields-generic.json").write_text(json.dumps({"comparison_rows":rows,"external_basis":"p=u, q=b*u+c*v; orthonormal u,v; restore scale by homogeneity", "masters":[str(t) for t in G.masters]},indent=2)+"\n")
if __name__=="__main__":main()
