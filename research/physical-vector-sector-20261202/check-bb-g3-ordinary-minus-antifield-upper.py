#!/usr/bin/env python3
"""Ordinary upper source packets for bb with one gluino, one minus antifield and one vector."""
from collections import Counter, defaultdict
from importlib.machinery import SourceFileLoader
from itertools import permutations,product
from pathlib import Path
import argparse,json
import numpy as np
import sympy as S
H=Path(__file__).resolve().parent
W=SourceFileLoader("minus_lower_control",str(H/"check-bb-g2-ordinary-minus-antifield-ward.py")).load_module()
K=SourceFileLoader("g3_local_point",str(H/"check-bb-g3-ordinary-upper-hats.py")).load_module()
R=SourceFileLoader("g3_bare_projector",str(H/"check-bb-g3-ordinary-upper-finite.py")).load_module()
C,B,L,M=K.C.C,K.B,K.L,K.M
A=C.A
F=R.F
B.PARITY["D"]=B.PARITY["S"]=0
B.HAS_AXIS["D"]=B.HAS_AXIS["S"]=False
J=A.U.jrigid
G=A.U.jgauge
gg,gh=M.gaugino_gluon(),M.ghost_gluon()
g3,g4=C.W.g3,C.W.g4
mix=M.mixing()
vdd=L.v_dd_vertex()
ff=A.contract_source(M.product(M.f_part("A"),M.f_part("B"),"curvature_squared"))
def s_minus(tag):
    spectator=B.Term([B.Slot(tag,"r")],np.array(2*M.KS),colour=[("d","r","B")],name="source_minus_antifield")
    return A.contract_source(M.product(M.f_part("A"),[spectator],"curvature_times_antifield"))

def alt(v,tag):
    return B.Vertex(v.name+"_"+tag,[
        B.Term([B.Slot(tag,s.col,s.hat,s.label) if s.f=="D" else s for s in t.slots],t.tensor,
               t.mom_slots,t.hat_mom,t.bilinears,t.colour,name=t.name,order=t.order) for t in v.terms],v.order)

def assignments(ext,af,ordinary_order,two=None,mark=None):
    # 'af' lists the scalar tagged antifields together with their fixed spin indices.
    slots=tuple(af)
    if two:
        assert len(slots)==2 and len(set(k for k,j in slots))==2
    wanted=sum(f in ("D","S","Vd","cb") for f,_,_ in ext)
    sources=[(None,ff)]+[(k,s_minus(k)) for k,j in slots if j==1]
    if mark=="operator":
        from run_ff import RS
        E=A.contract_source(RS.operators()["ff"]["E"])
        def marked_spectator(tag):
            spectator=B.Term([B.Slot(tag,"r")],np.array(2*M.KS),colour=[("d","r","B")],name="source_minus_antifield")
            return A.contract_source(M.product(M.E_f("A"),[spectator],"marked_curvature_times_antifield"))
        sources=[(None,E)]+[(k,marked_spectator(k)) for k,j in slots if j==1]
    for spectator,src in sources:
        live=[(k,j) for k,j in slots if k!=spectator]
        for choose in product((0,1),repeat=len(live)):
            mandatory=[alt((G,J)[x](j),tag) for x,(tag,j) in zip(choose,live)]
            if mark=="bulk":mandatory.append(M.delta0())
            if any(f=="Vd" for f,_,_ in ext):mandatory.append(vdd)
            count=wanted-sum(choose)-int(spectator is not None)
            assert count>=0
            mandatory.extend([mix]*count)
            room=ordinary_order-sum(t.order for t in mandatory)
            if room<0:continue
            available=(gg,gh,g3,g4)
            groups=set()
            for vv in L.sequences(available,room):
                if sum(v.order for v in vv)<=room:
                    groups.update(permutations((*mandatory,*vv)))
            for seq in sorted(groups,key=lambda r:tuple(x.name for x in r)):
                # Every primitive cycle uses two legs at every insertion.
                want_src_order=ordinary_order-sum(x.order for x in seq)
                selected=[t for t in src.terms if t.order==want_src_order and
                          len(t.slots)-2+sum(len(x.terms[0].slots)-2 for x in seq)==len(ext)]
                if selected:yield (spectator,choose),B.Vertex(src.name,selected,0),seq

def auxiliary():
    z=W.Q.A.rigid
    return alt(z )

class Raw(B.Ring):
    def __init__(self,ext,mom,pol,sign):
        super().__init__(M.Model,A.U.G.Numerator(mom))
        self.mom,self.pol,self.sign=mom,pol,sign
        self.count=Counter()
        self.rows=defaultdict(lambda:defaultdict(complex))
    def evaluate(self,terms,legs,lines,assign,ext,results):
        rt=np.zeros((len(terms),len(ext)),dtype=int)
        for (v,_),j in assign.items():
            if v:rt[v:,ext[j][1]]+=1
        rt=tuple(tuple(map(int,z)) for z in rt)
        self.count[len(set(rt))]+=1
        if len(set(rt))<2:return
        c=self.colour(terms,lines,assign,ext)
        if c is None:return
        w=C.weights(c[1],len(ext))[0]*self.sign
        if not w:return
        zz=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,terms,legs,lines,assign,ext,zz)
        for (n,k),hs in zz.get(c[1],{}).items():
            if 0 not in hs:continue
            t=hs[0]
            for v in self.pol:t=np.tensordot(t,v,axes=(0,0))
            self.rows[rt][k]+=w*t

class Local(K.Check):
    def evaluate(self,terms,legs,lines,assign,ext,results):
        c=self.colour(terms,lines,assign,ext)
        if c is None:return
        w=C.weights(c[1],len(ext))[0]*self.sgn
        if not w:return
        zz=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,terms,legs,lines,assign,ext,zz)
        for h in zz.get(c[1],{}).values():
            for n,x in h.items():
                if n>1:continue
                for p in self.pol:x=np.tensordot(x,p,axes=(0,0))
                if n==0:self.pole+=w*x
                else:self.hat_finite-=2*w*x

def all_amplitudes(ext,mom,pol,af,order,chirality_sign=1):
    assert len(pol)==sum(B.HAS_AXIS[f] for f,_,_ in ext)
    data=defaultdict(lambda:defaultdict(lambda:defaultdict(complex)))
    checks=defaultdict(lambda:[0j,0j,0,0])
    # Reuse the audited g=3 rank-three integration but construct all of the
    # incoming antifield vertices and their momentum assignments independently.
    def barred_vertex(v):
        return B.Vertex(v.name,[t for t in v.terms if not any(x.hat for x in t.slots)
                                and not t.hat_mom and all(not c[2] for c in t.bilinears)],v.order)
    for k,src,seq in assignments(ext,af,order,len(af)==2):
        target=(k[0] or "two_curvature",tuple(k[1]))
        raw=Raw(ext,mom,pol,chirality_sign)
        sv=barred_vertex(src); vs=tuple(map(barred_vertex,seq))
        if sv.terms and all(x.terms for x in vs):raw.run(sv,vs,ext,order=order)
        loc=Local(mom,pol,chirality_sign)
        loc.run(src,seq,ext,order=order)
        for rt,row in raw.rows.items():
            rr=tuple(sorted(tuple(map(int,x)) for x in np.array(rt)@mom))
            for exp,z in row.items():data[target][rr][exp]+=z
        checks[target][0]+=loc.pole; checks[target][1]+=loc.hat_finite
        checks[target][2]+=sum(raw.count.values()); checks[target][3]+=1
    sums=[S.Integer(0)]*3
    out={}
    for tg,row in checks.items():
        pole=fin=S.Integer(0)
        routes=0
        for rt,coeff in data[tg].items():
            mon=[(k,L.num(v)) for k,v in sorted(coeff.items()) if v]
            if not mon:continue
            routes+=1
            p,f=F.reduce(rt,mon)
            pole+=p;fin+=f
        assert S.expand(pole-L.num(row[0]))==0,(ext,tg,pole,L.num(row[0]))
        delta=(S.expand(pole),S.expand(fin),L.num(row[1]))
        sums=[a+b for a,b in zip(sums,delta)]
        out[str(tg)]={"pole_barred_finite_hat":list(map(str,delta)),"nonzero_routes":routes,"sequences":row[3]}
    return list(map(S.expand,sums)),out

P=((1,0,2,0),(0,1,0,1),(1,-1,1,0))
V=(0,1,1,-1)
def geometry(sample):
    if sample==0:return P,V
    assert sample==1
    return (P[0],P[1],(2,-1,1,2)),(1,1,1,1)

def cases(spin,sample=0):
    mm,vv=geometry(sample)
    p,q,r=np.array(mm)
    v=np.array(vv)
    l=np.eye(4,dtype=int)[spin]
    # Ext slot order in each unsewn source determines the graded sign.
    pve=M.QV_bar_spinor()@l
    sV=np.array([complex(z) for z in W.Q.V.curvature_row(q,1)])
    y=1j*np.einsum("m,mij->ij",p,np.array([M.C4@g for g in M.GAM]))@l
    z=np.zeros(4,complex)
    for j in (0,1):z[j]=-2j*r@J(j).terms[0].tensor@v
    for name,fields,pol,tags,sign in (
        ("vary_vector_to_gluino",("V","D","V"),(pve,v),(("D",1),),1),
        ("vary_vector_antifield_to_minus",("L","Vd","V"),(l,sV,v),(),1),
        ("vary_vector_antifield_to_vector",("L","D","Vd"),(l,v),(("D",1),),-(r@r)),
        ("vary_antighost_to_vector",("L","D","cb"),(l,),(("D",1),),-1j*(r@v)),
        ("vary_gluino_to_vector",("L","D","L"),(l,z),(("D",1),),1),
        ("vary_plus_antifield_to_gluino",("S","D","V"),(v,),(("S",0),("D",1)),y[0]),
        ("vary_minus_antifield_to_gluino",("S","D","V"),(v,),(("S",1),("D",1)),y[1]),
    ):
        ext=[(f,j,"CDE"[j]) for j,f in enumerate(fields)]
        yield name,ext,np.array((p,q,r)),pol,tags,complex(sign)

def lower(spin,sample=0):
    mm,vv=geometry(sample)
    p,q,r=np.array(mm)
    v=np.array(vv)
    l=np.eye(4,dtype=int)[spin]
    ec=np.einsum("m,mij->ij",v,np.array([M.C4@g for g in M.GAM]))@l
    h=-2*J(1).terms[0].tensor@v
    candidates=[
      ("vary_vector_antifield_nonlinear",("L","Vd"),(p,q+r),(l,h),(),1),
      ("vary_plus_antifield_nonlinear",("S","D"),(p+r,q),(),(("S",0),("D",1)),ec[0]),
      ("vary_minus_antifield_nonlinear",("S","D"),(p+r,q),(),(("S",1),("D",1)),ec[1])]
    for name,fs,m,pol,t,sgn in candidates:
        yield name,[(f,j,"CD"[j]) for j,f in enumerate(fs)],np.array(m),pol,t,complex(sgn)

def suffix(sample):return f"-sample{sample}" if sample else ""

def save_marked(spin,sample=0):
    mm,vv=geometry(sample)
    p=np.array(mm)
    ext=[(f,j,"CDE"[j]) for j,f in enumerate(("L","D","V"))]
    pol=(np.eye(4,dtype=int)[spin],np.array(vv))
    out={}
    for kind in ("operator","bulk"):
        got=defaultdict(lambda:[0j,0j,0])
        for k,src,seq in assignments(ext,(("D",1),),3,mark=kind):
            z=Local(p,pol,1)
            z.run(src,seq,ext,order=3)
            v=got[str(k)]
            v[0]+=z.pole;v[1]+=z.hat_finite;v[2]+=1
        out[kind]={k:[str(L.num(a)),str(L.num(b)),n] for k,(a,b,n) in got.items()}
    print(out,flush=True)
    (H/f"out/bb-g3-marked-minus-antifield-{spin}{suffix(sample)}.json").write_text(json.dumps(out,indent=1)+"\n")

def main():
    pr=argparse.ArgumentParser()
    pr.add_argument("--spin",type=int,default=2,choices=(2,3))
    pr.add_argument("--only")
    pr.add_argument("--sample",type=int,default=0,choices=(0,1))
    pr.add_argument("--section",choices=("upper","lower","marked"),default="upper")
    args=pr.parse_args()
    if args.section=="marked":
        return save_marked(args.spin,args.sample)
    groups={}
    sums=[0,0,0]
    for name,ext,p,pol,tags,sign in (cases(args.spin,args.sample) if args.section=="upper" else lower(args.spin,args.sample)):
        if args.only and args.only not in name:continue
        a,b=all_amplitudes(ext,p,pol,tags,3 if args.section=="upper" else 2,sign)
        print(name,[str(S.expand(t))[:320] for t in a],len(b),flush=True)
        groups[name]={"sum":list(map(str,a)),"details":b}
        sums=[u+v for u,v in zip(sums,a)]
    (H/f"out/bb-g3-ordinary-minus-antifield-{args.section}-{args.spin}{suffix(args.sample)}{('-'+args.only) if args.only else ''}.json").write_text(json.dumps(
        {"momenta":geometry(args.sample)[0],"vector_polarization":geometry(args.sample)[1],"spin":args.spin,"groups":groups,"total":list(map(str,map(S.expand,sums)))},indent=1)+"\n")

if __name__=="__main__":
    main()
