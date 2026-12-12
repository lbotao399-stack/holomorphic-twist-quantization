#!/usr/bin/env python3
"""Independent ordinary Ward assembly of the contracted mixed ghost/antifield row."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import permutations
from pathlib import Path
import json
import numpy as np
import sympy as S
H=Path(__file__).resolve().parent
def load(name):
    return SourceFileLoader(name,str(H/(name+".py"))).load_module()
W=load("check-bb-g2-ordinary-minus-antifield-ward")
Q,B,C,L,M,F=W.Q,W.B,W.C,W.L,W.M,W.F
x,p,q=W.x,W.p,W.q
def packets(j):
    src=C.A.contract_source(M.product(M.f_part("A"),M.f_part("B"),"curvature_squared"))
    gh=M.ghost_gluon()
    afd=L.v_dd_vertex()
    for seq in permutations((gh,afd)):
        yield "varied_vector_antifield",src,seq,[("c",0,"C"),("Vd",1,"D")]
    V=[("V",0,"C"),("D",1,"D")]
    if j<2:
        name="bulk-plus" if j==0 else "bulk-minus"
        for part,s,v,e in C.W.census():
            if part==name:yield "varied_vector_on_rigid",s,v,V
    if j==1:
        for part,s,v,e in C.W.census():
            if part=="source-minus":yield "varied_vector_with_source_minus",s,v,V
    gauge=C.A.U.jgauge(j)
    mix=M.mixing()
    yield "varied_vector_on_gauge",src,(gauge,mix),V
    for extra in (C.W.g3,gh,M.gaugino_gluon()):
        for seq in permutations((gauge,mix,extra)):
            yield "varied_vector_on_gauge",src,seq,V

def calc(j,islocal):
    ret=defaultdict(lambda:defaultdict(lambda:0))
    count=defaultdict(int)
    curv=[S.expand(-sum(q[a]*((Q.gamma[a]*Q.gamma[b]-Q.gamma[b]*Q.gamma[a])*Q.xi)[j]
                             for a in range(4))/2) for b in range(4)]
    assert S.expand(sum(a*b for a,b in zip(curv,q)))==0
    for name,src,seq,ext in packets(j):
        z=Q.Symbolic(ext,islocal)
        if islocal:z.E=B.Engine(2,2)
        z.run(src if islocal else Q.A.T.select(src),seq if islocal else tuple(map(Q.A.T.select,seq)),ext,order=2)
        count[name]+=z.count
        pol=curv if name=="varied_vector_antifield" else [S.I*t for t in p]
        for rt,ns in z.values.items():
            for (degree,ix),val in ns.items():
                if not np.any(val):continue
                amp=sum(L.num(v)*t for v,t in zip(val,pol))
                mon=S.prod(t**n for t,n in zip(p+q if islocal else x+p+q,ix if islocal else degree+ix))
                ret[name][(rt,degree) if islocal else rt]+=amp*mon
    return {name:{rt:t for rt,z in vals.items() if (t:=S.expand(z))}
            for name,vals in ret.items()},dict(count)

def fixed(raw,local,pair):
    sub=dict(zip(p+q,sum(pair,())))
    out={}
    for name in sorted(raw.keys() | local.keys()):
        dp=fin=S.Integer(0)
        for rt,pol in raw.get(name,{}).items():
            routed=tuple(sorted(tuple(a*u+b*v for u,v in zip(*pair)) for a,b in rt))
            terms=S.Poly(pol.xreplace(sub),*x)
            if not terms.is_zero:
                i,j=F.reduce(routed,terms.terms());dp+=i;fin+=j
        lp=sum(z.xreplace(sub) for (_,h),z in local.get(name,{}).items() if h==0)
        hat=-2*sum(z.xreplace(sub) for (_,h),z in local.get(name,{}).items() if h==1)
        assert S.expand(dp-lp)==0,(name,dp,lp)
        out[name]=list(map(S.expand,(dp,fin,hat)))
    return out
def general(raw,local,target,spin):
    from functools import lru_cache
    from sympy.polys.rings import ring
    A=load("check-bb-g2-minus-antifield-angular")
    u,v,b,c=A.u,A.v,A.b,A.c
    A.W.Q.variables=x+p+q
    sub=dict(zip(p+q,u+tuple(b*z+c*w for z,w in zip(u,v))))
    scalar=S.QQ.frac_field(b,c)
    cm,*_=ring((b,c),S.QQ_I)
    frame,*_=ring(u+v+(b,c),S.QQ_I,order="grevlex")
    rules=[sum(z*z for z in u)-1,sum(z*z for z in v)-1,sum(z*w for z,w in zip(u,v))]
    gb=[frame.from_expr(z) for z in S.groebner(rules,*u,*v,b,c,order="grevlex",domain=S.QQ_I)]
    @lru_cache(None)
    def reduced(co):
        out=defaultdict(lambda:cm.zero)
        for ex,a in frame.from_expr(S.expand(co)).rem(gb).items():
            out[ex[:8]]+=cm.term_new(ex[8:],a)
        return out
    @lru_cache(None)
    def integral(rt,ex):
        return tuple(scalar.from_sympy(y) for y in A.integral(rt,ex))
    pole=S.expand(sum(z for d in local.values() for (_,h),z in d.items() if h==0))
    hat=S.expand(-2*sum(z for d in local.values() for (_,h),z in d.items() if h==1))
    assert pole==hat==0,(spin,pole,hat)
    routes=defaultdict(lambda:0)
    for d in raw.values():
        for rt,z in d.items():routes[rt]+=z
    terms=[]
    denom=scalar.field.ring.one
    for rt,z in sorted(routes.items()):
        zz=A.project(S.expand(z))
        if not zz:continue
        r=sorted(set(rt))
        scales=sorted([S.expand((a0-a1+b*(b0-b1))**2+c*c*(b0-b1)**2)
                       for i,(a0,b0) in enumerate(r) for a1,b1 in r[i+1:]],key=str)
        assert all(t in A.scales for t in scales) and (len(r)!=3 or scales==sorted(A.scales,key=str)),(rt,scales)
        print("symbolic",spin,rt,len(zz),flush=True)
        for ex,a in zz.items():
            val=integral(rt,ex)
            for t in val:
                if t:denom=denom.lcm(t.denom)
            terms.append((a,val))
    summed=defaultdict(lambda:cm.zero)
    for a,vals in terms:
        scaled=[(j,cm.from_dict(t.numer*denom.exquo(t.denom),orig_domain=S.QQ))
                for j,t in enumerate(vals) if t]
        for i,z in reduced(a.as_expr()).items():
            for j,t in scaled:
                summed[j,i]+=z*t
    fac=cm.from_dict(denom,orig_domain=S.QQ)
    for i,z in reduced((hat-target).xreplace(sub)).items():
        summed[1,i]+=z*fac
    assert not any(summed.values()),(spin,[(k,z.as_expr()) for k,z in summed.items() if z])
    print("Exact symbolic zero remainder",spin,flush=True)
    return {"spin":spin,"remainders":["0"]*6}

if __name__=="__main__":
    cases=[]
    full=[]
    marked=json.loads((H/"out/bb-g2-marked-mixed-ghost-antifield.json").read_text())["results"]
    for j in range(4):
        b,cb=calc(j,False)
        h,ch=calc(j,True)
        print(j,cb,ch,flush=True)
        target=sum(S.sympify(w["signed_engine_finite"]) for w in marked[j]["packets"])
        full.append(general(b,h,target,j))
        for pp in (((1,0,2,0),(0,1,0,1)),((2,0,1,-1),(1,2,-1,1))):
            modes=fixed(b,h,pp)
            sums=[S.expand(sum(z[i] for z in modes.values())) for i in range(3)]
            projected=S.expand(target.xreplace(dict(zip(p+q,sum(pp,())))))
            print(j,pp,modes,sums,"marked",projected,flush=True)
            assert sums[0]==0 and S.expand(sum(sums[1:])-projected)==0
            cases.append({"spin":j,"momenta":pp,"ordinary":{k:list(map(str,z)) for k,z in modes.items()},
                          "sums":list(map(str,sums)),"marked":str(projected),
                          "difference":str(S.expand(sum(sums[1:])-projected))})
    (H/"out/bb-g2-ordinary-mixed-ghost-antifield.json").write_text(json.dumps({"fixed_projections":cases,"general_kinematics":full},indent=2)+"\n")
