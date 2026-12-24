#!/usr/bin/env python3
"""Fixed-projection ordinary vector-antifield and shifted-antighost upper cycles."""
import argparse
from collections import Counter
from hashlib import sha256
from functools import lru_cache
from importlib.machinery import SourceFileLoader
from itertools import product,permutations
import json
from multiprocessing import Pool
from pathlib import Path
import numpy as np
H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+".py"))).load_module()
U=load("replay-open-derivative-g4-ordinary-mixed-pentagons")
X=load("replay-open-derivative-g5-ordinary-vector-hexagons")
V,Q,B,D=U.V,U.Q,U.B,U.D
channels=("vector-antifield","antighost")

def choices(order,channel):
    base="dfm" if channel==channels[0] else "cfm"
    return sorted({''.join(w) for extra in product("fcv",repeat=order-2)
                   for w in permutations(base+''.join(extra))})

def job_keys(order,every):
    p,v,_=X.P.R.settings(order)
    for ch in channels:
        words=choices(order,ch)
        for j in range(1,order):
            if ch==channels[1] and not every and p[j]@v[j]==0:
                continue
            for w in words:
                for hat in (False,True):
                    yield order,ch,j,hat,w

def raw(order,channel,slot,hat,word):
    mm,physical,colors=X.P.R.settings(order)
    pol=list(physical)
    scalar=1
    m=mm[slot]
    if channel==channels[0]:
        pol[slot]=-(m@m)*pol[slot]
    else:
        scalar=-1j*(m@pol[slot])
    active=[0,slot,*[j for j in range(1,order) if j!=slot]]
    fields=["L",("Vd" if channel==channels[0] else "cb"),*(["V"]*(order-2))]
    ext=[(f,j,"CDEFG"[j]) for f,j in zip(fields,active)]
    ff=V.W.G.P.F.relative_sources(False)["partial"]
    src=B.Vertex(ff.name,[t for t in ff.terms if t.order==0 and len(t.slots)==2],0)
    M=V.W.M
    vertices={"d":V.W.L.v_dd_vertex(),"f":M.gaugino_gluon(),"c":M.ghost_gluon(),
              "v":V.W.G.P.F.R.R.g3,"m":M.mixing()}
    seq=tuple(vertices[n] for n in word)
    if not hat:
        src=Q.T.select(src)
        seq=tuple(map(Q.T.select,seq))
    class Weighted(U.Pair):
        def propagator(self,*args):
            xs=super().propagator(*args)
            # On the barred-only pass, hatted open numerators or Clifford
            # traces cannot contribute to the zeroth-order barred tensor.
            return xs if hat else [x for x in xs if not x[1]]
        def spin(self,v,ext,projected):
            return scalar*super().spin(v,ext,projected)
    pair=Weighted(mm,pol,ext,colors,hat)
    pair.run(src,seq,ext,order=order)
    if hat:
        rows=[[r,*[str(V.R.M.R.dyadic(z)/D.ANGULAR_SCALE) for z in h]] for r,h in sorted(pair.uvrows.items()) if any(h)]
    else:
        rows=[[r,[[k,str(V.R.M.R.dyadic(z))] for k,z in sorted(m.items()) if z]] for r,m in sorted(pair.rows.items()) if any(m.values())]
    return [channel,slot,word,"hat" if hat else "barred",pair.sites,rows]


SPECIES={"d":("V","c","Vd"),"f":("L","V","L"),"c":("cb","V","c"),
         "v":("V","V","V"),"m":("cb","L")}
PARTNER={"V":"V","L":"L","c":"cb","cb":"c"}

@lru_cache(None)
def admissible(channel,word):
    # Relax only the barred/hatted distinction. The two source ends are
    # vector slots. Each open field is counted and every oriented connection
    # has compatible propagator species. A typed zero here cannot be restored
    # by a different Lorentz tensor or hatted assignment.
    exterior=Counter(["L","Vd" if channel==channels[0] else "cb",
                      *(["V"]*(len(word)-3))])
    def walk(i,previous,remaining):
        if i==len(word):
            return previous=="V" and not any(remaining.values())
        f=SPECIES[word[i]]
        needed=PARTNER.get(previous)
        for a,b in permutations(range(len(f)),2):
            if f[a]!=needed or f[b] not in PARTNER:
                continue
            spare=next((f[j] for j in range(len(f)) if j not in (a,b)),None)
            if spare is None:
                if walk(i+1,f[b],remaining):
                    return True
            elif remaining[spare]:
                r=remaining.copy();r[spare]-=1
                if walk(i+1,f[b],r):
                    return True
        return False
    return walk(0,"V",exterior)

def job(t):
    order,ch,j,hat,w=t
    if not admissible(ch,w):
        return [ch,j,w,"hat" if hat else "barred",0,[]]
    if order==5 and hat:
        # 3 source momenta, at most word.count("f") Majorana propagator
        # momenta (one exterior L, one mixing L), and one derivative
        # on each ghost/YM vertex and on the valence-two mixing.
        n=1+len(w)
        degree=3+sum(w.count(f) for f in "fcvm")
        assert n==7 and degree<=9<2*n-4
        # Every repeated shift arises solely from the mixing, which has
        # a derivative at that shift. Hence the IR soft pole also cannot
        # multiply an explicit evanescent factor. -1 marks a degree proof,
        # not a numerically contracted zero.
        return [ch,j,w,"hat",-1,[]]
    return raw(*t)

def key(r):
    return r[0],r[1],r[2],r[3]

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("order",type=int,choices=(4,5));ap.add_argument("out",type=Path)
    ap.add_argument("--journal",required=True,type=Path)
    ap.add_argument("--workers",default=6,type=int);ap.add_argument("--control",type=Path)
    ap.add_argument("--control-size",default=30,type=int)
    ap.add_argument("--limit",type=int)
    a=ap.parse_args()
    if a.control:
        assert a.order==4
        controls={}
        rejected=0
        for r in json.loads(a.control.read_text()):
            ch,j,w,h,sites,n=r
            if not admissible(ch,w):
                assert not sites and not n,(ch,j,w,h)
                rejected+=1
            if n and sites:
                controls.setdefault((ch,j,h),[]).append((r,len(n),sites))
        data=[]
        for (ch,j,h),rows in sorted(controls.items()):
            for r,_,_ in sorted(rows,key=lambda x:(-x[1],-x[2],x[0][2]))[:a.control_size]:
                rr=raw(4,ch,j,h=="hat",r[2])
                assert json.loads(json.dumps(rr))==r,(ch,j,h,r[2],r[4],rr[4])
                data.append([ch,j,h,r[2],len(r[5]),r[4]])
        a.out.write_text(json.dumps(data,indent=1)+"\n")
        print("exact g4 archived nonzero rows",len(data),"certified word exclusions",rejected,flush=True)
        return
    todo=list(job_keys(a.order,False))
    sig=sha256(repr(todo).encode()).hexdigest()
    done={}
    if a.journal.exists():
        for l in a.journal.read_text().splitlines():
            h,r=json.loads(l)
            assert h==sig and key(r) not in done
            done[key(r)]=r
    wait=[k for k in todo if (k[1],k[2],k[4],"hat" if k[3] else "barred") not in done]
    for ch,j,w,h,sites,rows in done.values():
        if not admissible(ch,w):
            assert not sites and not rows,(ch,j,w,h)
        if a.order==5 and h=="hat":
            assert not rows,(ch,j,w,h)
    print("jobs",len(todo),"done",len(done),"remaining",len(wait),
          "remaining species allowed",sum(admissible(ch,w) for _,ch,j,h,w in wait),flush=True)
    if wait:
        with Pool(a.workers) as p,a.journal.open("a",buffering=1) as f:
            for r in p.imap_unordered(job,wait[:a.limit],chunksize=3):
                f.write(json.dumps([sig,r],separators=(",",":"))+"\n")
                done[key(r)]=r
                if r[5]:print(len(done),*r[:5],len(r[5]),flush=True)
    if len(done)==len(todo):
        a.out.write_text(json.dumps([r for _,r in sorted(done.items())],separators=(",",":"))+"\n")
        print("nonzero",Counter((r[0],r[1],r[3]) for r in done.values() if r[5]),flush=True)
if __name__=="__main__":
    main()
