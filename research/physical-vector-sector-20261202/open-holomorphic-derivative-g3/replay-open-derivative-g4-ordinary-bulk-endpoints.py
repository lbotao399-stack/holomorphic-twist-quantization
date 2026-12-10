#!/usr/bin/env python3
"""Direct bulk endpoints sewn into the open relative two-curvature tree source."""
import argparse,json,hashlib
from collections import Counter, defaultdict
from importlib.machinery import SourceFileLoader
from multiprocessing import Pool
from pathlib import Path
from math import prod
import numpy as np
import sympy as S
H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
E=load("check-bb-g4-ordinary-bulk-endpoints")
Q=load("check-bb-g4-ordinary-bulk-four-field-finite")
A=load("replay-open-derivative-g3-ordinary-bulk")
R=load("replay-open-derivative-g4-ordinary-outgoing-rigid")
J=R.J
F=J.F
B=J.B
ZERO=S.S.Zero

def native_setup(g,which,j):
    mom,pol,colors=R.settings(g)
    if g==3:mom,pol,colors=np.array(A.N.G.MOM),np.array(A.N.G.POL),A.N.G.COLOR
    ab=colors[:2]
    c=colors[2:]
    active=[k for k in range(g) if k!=j]
    transfer=sum(mom[k] for k in active)
    bulk=np.array((-transfer,*mom[active]))
    tmom=(transfer,mom[j])
    for adj in (1,2,3):
        cs=(adj,c[j])
        tail=pol[j]
        # Direct two-letter product derivative, independent of source term sorting.
        swap=int(cs==ab)-int(cs==ab[::-1])
        differential=np.array([1j*x[0,0] for x in A.M.SIG])@(tmom[0]-tmom[1])
        spectator=tail@A.M.f_part()[0].tensor@tmom[1]
        linear=swap*differential*spectator
        if which=="Euler":
            w=A.tree(True,tmom,(1,tail),cs,("D","V"),0,ab)["partial"]
            assert w==J.dyadic(linear*complex(A.M.KS)),(w,linear,cs,ab)
            if not w:continue
            pp=(np.eye(4,dtype=int)[1],*pol[active])
        else:
            grad=[-A.tree(False,tmom,(e,tail),cs,("V","V"),0,ab)["partial"]
                  for e in np.eye(4,dtype=int)]
            assert grad==[-J.dyadic(linear*x) for x in A.M.f_part()[0].tensor@tmom[0]],(grad,linear)
            if not any(grad):continue
            w=S.S.One
            pp=(tuple(map(complex,grad)),*pol[active])
        ext=tuple((f,k,z) for k,(f,z) in enumerate(zip(
            ("L" if which=="Euler" else "Vd","L")+("V",)*(g-2),"CDEF")))
        yield bulk,np.array(pp,dtype=complex),ext,(1,1,adj,*(c[k] for k in active)),w

class Bulk(E.Bulk):
    def __init__(self,mom,pol,ext,cols,uv):
        super().__init__(mom,pol,ext,0,False)
        self.cols=cols
        self.uv=uv
        self.E=J.M.P.UV(mom,5-len(mom)) if uv else J.M.P.Numerator(mom)
    def evaluate(self,terms,legs,lines,assign,ext,res):
        ck=self.colour(terms,lines,assign,ext)
        if ck is None:return
        key=ck[1]
        if key not in self.colors:self.colors[key]=J.C.weight(key,self.cols)
        w=self.colors[key]
        if not w:return
        rt=np.zeros((len(terms),len(ext)),dtype=int)
        for (i,_),j in assign.items():
            if i:rt[i:,ext[j][1]]+=1
        r=J.canonical(tuple(map(tuple,(rt@self.mom).tolist())))
        if len(set(r))<2:return
        ts=self.projected(terms,assign)
        ee=[("X" if f=="V" else "Xd" if f=="Vd" else f,j,c) for f,j,c in ext]
        x=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,ts,legs,lines,assign,ee,x)
        found=x.get(key,{})
        if self.check<2 and found:
            y=defaultdict(lambda:defaultdict(dict))
            B.Ring.evaluate(self,terms,legs,lines,assign,ext,y)
            other=y.get(key,{})
            for k in other.keys()|found.keys():
                rx,ry=found.get(k,{}),other.get(k,{})
                for tag in rx.keys()|ry.keys():
                    a=self.projected_value(rx.get(tag,0),ext)
                    b=self.projected_value(ry.get(tag,0),ext,True)
                    assert a==b,(r,k,tag,a,b)
            self.check+=1
        self.sites+=1
        for k,vs in found.items():
            for tag,z in vs.items():
                if tag>1:continue
                v=w*self.projected_value(z,ext)
                if self.uv:self.rows[r][tag]+=v
                else:
                    m,p,hr=k
                    assert m==len(r)
                    self.rows[r][p,hr,tag]+=v

def configs(g,which):
    if g==3:
        # Independent calibration uses the historical cubic/quartic decomposition.
        for label,vs,w in A.B.D.configs(which):
            for a,b in vs:yield label,a,b,S.sympify(w)
        return
    for a,b,w in E.configurations(which,g):yield "cubic",a,b,w
    if g==4:
        for a,b,w in Q.quartic(which):yield "quartic",a,b,w

def compute(job):
    g,which,j,item=job
    mom,pol,ext,cs,w=item
    arows=defaultdict(lambda:defaultdict(lambda:ZERO))
    lrows=defaultdict(lambda:[ZERO,ZERO])
    records=[]
    for family,src,seq,rot in configs(g,which):
        order=sum(x.order for x in seq)
        if len(mom)==4 and which=="Euler" and family=="quartic":
            # The quartic anchor's order lives on Vertex, not its terms.
            assert order+src.order==4
        uv,raw=Bulk(mom,pol,ext,cs,True),Bulk(mom,pol,ext,cs,False)
        for e in (raw,uv):e.run(src,seq,ext,order=order)
        if not raw.sites and not uv.sites:continue
        factor=w*rot
        stats=[raw.sites,uv.sites,raw.check+uv.check]
        records.append([family,src.name,[x.name for x in seq],stats])
        for r,row in raw.rows.items():
            for key,z in row.items():arows[r][key]+=factor*J.dyadic(z)
        for r,row in uv.rows.items():
            for t,z in row.items():lrows[r][t]+=factor*J.dyadic(z)*(1 if t==0 else -2)/J.M.P.D.ANGULAR_SCALE
    return reduce_bulk_rows(job,arows,lrows,records)

def reduce_bulk_rows(job,arows,lrows,records):
    g,which,j,item=job
    mom,pol,ext,cs,w=item
    out=[]
    tot=[ZERO,ZERO,ZERO]
    for r in sorted(arows.keys()|lrows.keys()):
        c={k:S.expand(z) for k,z in arows[r].items() if S.expand(z)}
        p,h=J.simplex_local(r,c)
        assert [p,h]==list(map(S.expand,lrows[r])),(g,which,j,r,p,h,lrows[r])
        for d,n in Counter(r).items():
            if n==1:continue
            assert n==2
            for tag in (0,1):
                soft=S.expand(sum(z*prod((-a)**b for a,b in zip(d,e)) for (e,hr,t),z in c.items() if hr==0 and t==tag))
                assert soft==0,(g,which,j,r,tag,soft)
        barr=tuple((e,str(z)) for (e,hr,t),z in sorted(c.items()) if t==0)
        if not barr and not h:continue
        q,f=F.reduce(r,barr)
        assert p==q==f.coeff(F.LOG)
        u=tuple(dict.fromkeys(r))
        cut=None
        if len(u)==3:cut=J.M.triple_cut(r,barr) if len(r)==4 else J.triangle(r,barr)
        if len(u)==4:cut=J.M.G.cut(r,barr)
        if cut is not None:
            name=F.scalar_symbol(u)
            assert S.expand(f.coeff(name)-cut)==0
        for i,x in enumerate((p,f,h)):tot[i]+=x
        out.append([r,str(p),str(f),str(h),None if cut is None else str(cut),barr])
    return dict(spectator=j,which=which,colors=cs[2:],momentum=mom.tolist(),
                polarizations=[[str(J.dyadic(z)) for z in v] for v in pol],
                source_factor=str(w),records=records,routes=out,total=list(map(str,map(S.expand,tot))))

def main():
    p=argparse.ArgumentParser()
    p.add_argument("g",type=int,choices=(3,4))
    p.add_argument("dest",type=Path)
    p.add_argument("--calibrate",type=Path)
    p.add_argument("--workers",type=int,default=5)
    a=p.parse_args()
    todo=[(a.g,w,j,item) for j in range(1,a.g) for w in ("Euler","rigid") for item in native_setup(a.g,w,j)]
    print("Tree endpoints",[(j,w,t[3][2:],str(t[-1])) for _,w,j,t in todo],flush=True)
    rows=[]
    with Pool(a.workers) as pool,a.dest.with_suffix(".jsonl").open("w",buffering=1) as journal:
        for row in pool.imap_unordered(compute,todo):
            rows.append(row)
            journal.write(json.dumps(row)+"\n")
            print(row["spectator"],row["which"],row["colors"],len(row["routes"]),row["total"][0],row["total"][2],flush=True)
    rows.sort(key=lambda r:(r["spectator"],r["which"],r["colors"]))
    sums=[S.expand(sum(S.sympify(r["total"][i]) for r in rows)) for i in range(3)]
    if a.calibrate:
        ref=json.loads(a.calibrate.read_text())
        totals=[S.expand(S.sympify(x)-S.sympify(y)) for x,y in zip(ref["bulk"],ref["two_point"])]
        # The cubic Ward reference uses its own kinematics, so compare only
        # when these are explicitly selected for calibration below.
        assert sums==totals,(sums,totals)
        print("Earlier cubic endpoint amplitudes reproduced",flush=True)
    a.dest.write_text(json.dumps(dict(order=a.g,rows=rows,sum=list(map(str,sums))),indent=1)+"\n")
    print("Endpoint pole/hat",sums[0],sums[2],"masters",Counter(z.name.split("_")[0] for z in sums[1].free_symbols),flush=True)

if __name__=="__main__":main()
