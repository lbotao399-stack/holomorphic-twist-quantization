#!/usr/bin/env python3
"""Full symbolic ordinary upper source partners for one BMHV g^3 projection."""
from collections import Counter,defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import combinations, permutations, product
from pathlib import Path
import argparse,json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(name):
    return SourceFileLoader(name,str(H/(name+".py"))).load_module()
M=load("check-bb-g3-variable-shape-boxes")
Q=load("check-bb-g3-variable-shape-moving-bulk")
A=load("bmhv-variable-shape-angular-gram")
U,B,F,z,pt=M.U,M.B,M.F,M.z,M.pt
Q.pt=pt
Q.pt0=np.array(pt.subs(z,0)).astype(int)
Q.pt1=np.array(pt.diff(z)).astype(int)
p,q,r=[S.Matrix(list(pt[i,:])) for i in range(3)]
route_vec={sum(bit*2**j for j,bit in enumerate(v)):tuple(pt.T*S.Matrix(v))
           for v in product((0,1),repeat=3) if any(v)}
scale_names={1:"p",2:"q",3:"pq",4:"r",5:"pr",6:"qr",7:"pqr"}
scales={S.expand(sum(a*a for a in v)):scale_names[k] for k,v in route_vec.items()}
log={k:S.Symbol("log_"+s) for k,s in scales.items()}
zdomain=S.QQ_I.frac_field(z)
ZERO=zdomain.zero
ONE=zdomain.one
LOG="log_mu2"

@lru_cache(None)
def rational(x):
    return zdomain.from_sympy(S.sympify(x))

def insert(dst,src,scalar=ONE):
    if scalar:
        for k,c in src.items():
            dst[k]=dst.get(k,ZERO)+c*scalar

def pair_sum(dst,src,scalar=ONE):
    insert(dst[0],src[0],scalar)
    insert(dst[1],src[1],scalar)

def squared(a,b):
    return S.expand(F.sq(a,b))

def label(routes):
    ixs=tuple(combinations(range(len(routes)),2))
    edges={frozenset((a,b)):scales[squared(a,b)] for a,b in ixs
           for a,b in [(routes[a],routes[b])]}
    words=min(tuple(edges[frozenset((word[i],word[j]))] for i,j in ixs)
              for word in permutations(routes))
    return ("triangle_" if len(routes)==3 else "box_")+"_".join(words)

@lru_cache(None)
def inv_dist(routes):
    n=len(routes)
    Y=S.Matrix(n,n,lambda a,b:squared(routes[a],routes[b]))
    return tuple(tuple(rational(x) for x in row) for row in Y.inv().tolist())

@lru_cache(None)
def scalar(routes,powers):
    n=len(routes)
    assert n in (2,3,4) and min(powers)>0
    if max(powers)==1:
        if n==2:return {"1":ONE},{"1":2*ONE,LOG:ONE,str(log[squared(*routes)]):-ONE}
        return {},{label(routes):ONE}
    # d-dimensional integration by parts in powers, through epsilon^0.
    i=next(j for j,a in enumerate(powers) if a>1)
    w=tuple(a-int(j==i) for j,a in enumerate(powers))
    Y=inv_dist(routes)
    po,fi=scalar(routes,w)
    out=({}, {})
    for j,a in enumerate(w):
        c=Y[i][j]/w[i]
        pair_sum(out,(po,fi),c*(sum(w)+a-4))
        insert(out[1],po,2*c)
        for k,b in enumerate(w):
            if k==j:continue
            v=tuple(q+int(m==k)-int(m==j) for m,q in enumerate(w))
            keep=[(s,t) for s,t in zip(routes,v) if t]
            if len(keep)>=2:
                ss,vv=map(tuple,zip(*keep))
                pair_sum(out,scalar(ss,vv),c*b)
    return out

F.setup=Q.setup
angular=A.install(F,z)

def reduce_polys(routes,powers,polys):
    ans=({}, {})
    for e,poly in enumerate(polys):
        for mon,a in poly.terms():
            if not a:continue
            PP=tuple(p-n for p,n in zip(powers,mon))
            x,y=finish(routes,PP)
            q=rational(a)
            if e==0:pair_sum(ans,(x,y),q)
            else:insert(ans[1],x,q)
    return ans

@lru_cache(None)
def finish(routes,powers):
    live=tuple(i for i,n in enumerate(powers) if n>0)
    if len(live)<2:return {},{}
    if len(live)==len(routes):return scalar(routes,powers)
    active=tuple(routes[i] for i in live)
    a=tuple(powers[i] for i in live)
    num=tuple(i for i,n in enumerate(powers) if n<0)
    if not num:return scalar(active,a)
    d,org,mu,T,_=F.setup(active)
    shifts=S.Matrix.hstack(*(S.Matrix(routes[i])-org for i in num))
    lin=[S.cancel(d[0]+v.dot(v)+2*mu.dot(v)) for v in (shifts[:,j] for j in range(shifts.cols))]
    dot=(4*shifts.T*T*shifts).applyfunc(S.cancel)
    return reduce_polys(active,a,angular(active,[(tuple(-powers[j] for j in num),S.S.One)],lin,dot))

def route_reduce(shifts,data):
    nums=Counter(shifts)
    unique=tuple(nums)
    if len(unique)<2:return {},{}
    _,org,mu,T,_=F.setup(unique)
    lin=(mu-org).applyfunc(S.cancel)
    return reduce_polys(unique,tuple(nums.values()),angular(unique,list(data.items()),lin,T))

class Upper(M.Raw):
    def evaluate(self,terms,legs,lines,assign,ext,results):
        rt=np.zeros((len(terms),3),dtype=int)
        for (v,_),j in assign.items():
            if v:rt[v:,ext[j][1]]+=1
        rt=tuple(sorted(tuple(map(int,x)) for x in rt))
        if len(set(rt))<2:return
        key=self.colour(terms,lines,assign,ext)
        if key is None:return
        w=U.C.weights(key[1],3)[0]
        if not w:return
        store=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,terms,legs,lines,assign,ext,store)
        for (n,k,e),hs in store.get(key[1],{}).items():
            assert n==len(rt)
            if 0 not in hs:continue
            assert not any(e[1:])
            for arrays in product(*self.pol):
                t=hs[0]
                degree=e[0]
                for m,v in arrays:
                    degree+=m
                    t=np.tensordot(t,v,axes=(0,0))
                if t:
                    for d,c in self.sign:self.rows[rt][k,degree+d]+=w*t*c

class Local(B.Ring):
    def __init__(self,pol,sign):
        super().__init__(U.M.Model,Q.Engine(True))
        self.pol,self.sign=pol,sign
        self.packets=defaultdict(complex)
    def evaluate(self,terms,legs,lines,assign,ext,results):
        cc=self.colour(terms,lines,assign,ext)
        if cc is None:return
        w=U.C.weights(cc[1],3)[0]
        if not w:return
        raw=defaultdict(lambda:defaultdict(dict))
        B.Ring.evaluate(self,terms,legs,lines,assign,ext,raw)
        for e,hh in raw.get(cc[1],{}).items():
            assert e in (self.E.c0,self.E.c1,self.E.zero_e)
            for h,a in hh.items():
                if h>1:continue
                for boxes in product(*self.pol):
                    v=a
                    d=int(e==self.E.c1)
                    for m,p in boxes:
                        v=np.tensordot(v,p,axes=(0,0))
                        d+=m
                    if v:
                        for k,c in self.sign:self.packets[h,d+k]+=w*v*c

base=H/"out/variable-shape-full-upper"
base.mkdir(exist_ok=True)
def save(path,data):
    dest=path.with_suffix(".tmp")
    dest.write_text(json.dumps(data,sort_keys=True,indent=1)+"\n")
    dest.replace(path)

def wick_packet(name,ext,pol,tags,sign):
    rows=defaultdict(lambda:defaultdict(complex))
    local=defaultdict(complex)
    for _,src,seq in U.assignments(ext,tags,3,len(tags)==2):
        a=Q.barred(src);b=tuple(map(Q.barred,seq))
        if a.terms and all(v.terms for v in b):
            ring=Upper(ext,pol,sign)
            ring.run(a,b,ext,order=3)
            for r,data in ring.rows.items():
                for k,v in data.items():rows[r][k]+=v
        L=Local(pol,sign);L.run(src,seq,ext,order=3)
        for k,v in L.packets.items():local[k]+=v
    loc=[S.expand(sum(U.L.num(v)*z**d for (w,d),v in local.items() if w==j)) for j in (0,1)]
    return {"local":list(map(str,loc)),
            "routes":[[rt,[[k,d,str(U.L.num(x))] for (k,d),x in sorted(data.items()) if x]]
                      for rt,data in sorted(rows.items()) if any(data.values())]}

def packet(job):
    name,*data=job
    dest=base/(name+".json")
    rawfile=base/(name+"-wick.json")
    if dest.is_file():return name
    if rawfile.is_file():
        raw=json.loads(rawfile.read_text())
    else:
        raw=wick_packet(name,*data)
        save(rawfile,raw)
        print("Wick checkpoint",name,len(raw["routes"]),flush=True)
    def expr(val):
        return S.sympify(val,locals={"z":z})
    totals=({}, {})
    for rs,coefficients in raw["routes"]:
        shifts=tuple(tuple(v) for v in (S.Matrix(rs)*pt).tolist())
        terms=defaultdict(lambda:S.S.Zero)
        for k,d,x in coefficients:terms[tuple(k)]+=expr(x)*z**d
        row=route_reduce(shifts,terms)
        pair_sum(totals,row)
    po,fi=({k:str(zdomain.to_sympy(v)) for k,v in t.items() if v} for t in totals)
    assert not (set(po)-{"1"})
    pole=expr(po.get("1","0"))
    assert S.cancel(pole-expr(raw["local"][0]))==0,(name,po,raw["local"])
    out={"pole":str(pole),"barred":fi,"hat_finite":str(-2*expr(raw["local"][1])),
         "nonzero_routed_numerators":len(raw["routes"])}
    compare(name,out)
    save(dest,out)
    print("Verified",name,len(fi),flush=True)
    return name

def compare(name,out):
    # Existing fixed graph data are checked only after the symbolic integral.
    rec=json.loads((H/"out/bb-g3-ordinary-minus-antifield-polarization-basis-geometry0.json").read_text())
    row=next(x for x in rec["rows"] if x["gluino_spin"]==2 and x["vector_unit_component"]==1)
    prior=list(map(S.sympify,row["full_groups"]["upper/"+name]))
    def ev(e):return S.sympify(e,locals={"z":z}).subs(z,2)
    assert ev(out["pole"])==prior[0] and ev(out["hat_finite"])==prior[2],(name,out,prior)
    vals={v:s.subs(z,2) for s,v in scales.items()}
    terms=[]
    for k,x in out["barred"].items():
        if k=="1":q=S.S.One
        elif k==LOG:q=S.Symbol(LOG)
        elif k.startswith("log_"):q=S.log(vals[k[4:]])
        else:
            n,ed=k.split("_",1)
            dim=3 if n=="triangle" else 4
            ii=tuple(combinations(range(dim),2))
            Y={frozenset(ab):vals[v] for ab,v in zip(ii,ed.split("_"))}
            sc=min(tuple(Y[frozenset((ts[i],ts[j]))] for i,j in ii) for ts in permutations(range(dim)))
            q=S.Symbol(n+"_"+"_".join(map(str,sc)))
        terms.append(ev(x)*q)
    assert S.expand(sum(terms)-prior[1])==0,(name,S.expand(sum(terms)-prior[1]))

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--parallel",type=int,default=6)
    ap.add_argument("--only")
    opt=ap.parse_args()
    jobs=[j for j in M.packets() if not opt.only or opt.only in j[0]]
    assert jobs
    with ProcessPoolExecutor(opt.parallel) as pool:
        for task in as_completed([pool.submit(packet,j) for j in jobs]):task.result()
    results={j[0]:json.loads((base/(j[0]+".json")).read_text()) for j in jobs}
    for n,v in results.items():compare(n,v)
    if not opt.only:save(H/"out/bb-g3-variable-shape-upper-full.json",results)

if __name__=="__main__":
    main()
