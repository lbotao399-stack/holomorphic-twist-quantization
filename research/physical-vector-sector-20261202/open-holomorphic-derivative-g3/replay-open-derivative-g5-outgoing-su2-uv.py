#!/usr/bin/env python3
"""Direct vectorized angular BMHV residues of both ordinary outgoing partners."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from multiprocessing import Pool
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n.replace('-','_'),str(H/(n+'.py'))).load_module()
V=load('replay-open-derivative-g5-marked-all-su2-colors')
W=V.C.W
C,J=W.C,W.J
PREFIX=load('shard-open-derivative-g5-gaugino-antifield').PrefixBarred.run

class Angular(C.R.R):
    def __init__(self,mom,pol,colors,points,oriented):
        super().__init__(mom,pol,colors,True)
        self.points=points
        self.oriented=oriented
        self.active=None
        self.a=np.zeros((2,2,len(points)),dtype=np.int64)
        self.bound=0
    def colour(self,terms,lines,assign,ext):
        if self.active is not None:return self.active
        if self.oriented:return V.ordered_color_network(terms,lines,assign,ext)
        return super().colour(terms,lines,assign,ext)
    def evaluate(self,terms,legs,lines,assign,ext,res):
        assert len(terms)>=2 and len(lines)==len(terms)
        degree=sum(terms[i].slots[j].f=='L' for (i,j),_ in lines)
        degree+=sum((i,j) not in assign for i,t in enumerate(terms)
                    for j in (*t.mom_slots,*(q[0] for q in t.hat_mom)))
        if degree<2*len(lines)-4:return
        # A UV pole is local. At the chosen nonexceptional momenta every
        # nonempty exterior subset has nonzero transfer, checked by census.
        routed=[0]*len(terms)
        for i,j in assign:
            if i:routed[i]+=1
        if not any(routed):return
        color=self.color_key(tuple(terms),tuple(lines),tuple(assign.items()),tuple(ext))
        if color is None:return
        key=color[1]
        w=V.weights(key,self.points)
        weight_bound=int(np.max(np.abs(w)))
        if not weight_bound:return
        packed=tuple(self.packed(t,tuple(sorted((j,k) for (i,j),k in assign.items() if h==i and k)))
                     for h,t in enumerate(terms))
        ee=tuple(('L' if j==0 else 'X',j,c) for _,j,c in ext)
        tmp=defaultdict(lambda:defaultdict(dict))
        self.active=color
        try:J.B.Ring.evaluate(self,packed,legs,lines,assign,ee,tmp)
        finally:self.active=None
        for tags in tmp.get(key,{}).values():
            for tag,z in tags.items():
                if tag>1:continue
                z=complex(np.tensordot(z,self.pol[0],axes=(0,0)) if np.ndim(z) else z)
                if not z:continue
                rr,ii=z.real*V.SCALE,z.imag*V.SCALE
                assert rr.is_integer() and ii.is_integer(),(z,tag)
                self.bound+=weight_bound*int(max(abs(rr),abs(ii)))
                assert self.bound<2**62
                self.a[tag,0]+=int(rr)*w
                self.a[tag,1]+=int(ii)*w
    def normalized(self):
        d=V.SCALE*J.M.P.D.ANGULAR_SCALE
        return [[str(S.expand(c*(S.Rational(int(r),d)+S.I*S.Rational(int(i),d))))
                 for r,i in zip(*self.a[h])] for h,c in ((0,1),(1,-2))]

def run(job):
    fam,word,p,n,k,m,points,oriented=job
    vs,t=C.vertices_and_source(fam)
    src=J.B.Vertex(t.name,[x for x in t.terms if x.order==p and len(x.slots)==n],0)
    mom,pol,col=C.settings(5,False)
    ext=tuple(('L' if i==0 else 'V',i,l) for i,l in enumerate('CDEFG'))
    e=Angular(mom,pol,col,points,oriented)
    e.exterior_partition=(m,k)
    PREFIX(e,src,tuple(vs[z] for z in word),ext,5)
    result=e.normalized()
    e.color_key.cache_clear()
    V.weights.cache_clear()
    V.C.all_colors.cache_clear()
    return [fam,list(word),p,n],k,result

def normalized(z):
    return S.expand(z)

def wordkey(q):
    return q[0],tuple(q[1]),q[2],q[3]

def archive(folder):
    ref={}
    for f in ('rigid','gauge'):
        for mode in ('low','high'):
            for w,p,n,*_,rs in json.loads((folder/f'g5-color-fixed-{f}-{mode}.json').read_text())['rows']:
                k=f,tuple(w),p,n
                assert k not in ref
                ref[k]=[normalized(sum(S.sympify(r[i]) for r in rs)) for i in (2,3)]
    assert len(ref)==83
    return ref

def main():
    a=ArgumentParser()
    for n in ('basis','reference','output'):a.add_argument(n,type=Path)
    a.add_argument('--journal',type=Path,required=True)
    a.add_argument('--workers',type=int,default=1)
    a.add_argument('--count',type=int,action='append')
    a.add_argument('--seed',type=Path,help='Reuse completed words of the same angular calculation')
    a.add_argument('--canonical',action='store_true')
    a.add_argument('--parts',type=int,choices=(1,2,4),default=4)
    b=a.parse_args()
    mom,_,fixed=C.settings(5,False)
    assert len({tuple(sum(int(mom[j,k]) for j in range(5) if i>>j&1) for k in range(4))
                for i in range(32)})==32
    data=json.loads(b.basis.read_text())
    points=tuple(map(tuple,data['physical_rank7_probes']))
    idx=points.index(fixed)
    ref=archive(b.reference)
    selected=[]
    for f in ('rigid','gauge'):
        vs,src=C.vertices_and_source(f)
        selected +=[(f,w,p,n) for w,p,n in C.jobs(5,f) if C.species_paths(vs,src,w,p,n,5,int(f=='gauge'))]
    assert set(selected)==set(ref)
    selected=sorted((q for q in selected if not b.count or len(q[1])+1 in b.count),key=lambda q:(len(q[1]),q))
    spec=sha256(repr(('angular-vector-v1',points,selected,b.parts,b.canonical)).encode()).hexdigest()
    got={}
    if b.journal.exists():
        for h,q,k,r in map(json.loads,b.journal.read_text().splitlines()):
            j=wordkey(q),k
            assert h==spec and j[0] in selected and 0<=k<b.parts and j not in got
            got[j]=r
    seeded={}
    if b.seed:
        prior=json.loads(b.seed.read_text())
        assert tuple(map(tuple,prior['probes']))==points
        for q,*vals in prior['rows']:
            q=wordkey(q)
            assert q in selected and q not in seeded
            assert [S.sympify(r[idx]) for r in vals]==ref[q],(q,vals,ref[q])
            seeded[q]=vals
    todo=[(*q,k,b.parts,points,not b.canonical) for q in selected if q not in seeded
          for k in range(b.parts) if (q,k) not in got]
    if todo:
        with Pool(b.workers) as pool,b.journal.open('a',buffering=1) as out:
            for q,k,r in pool.imap_unordered(run,todo,chunksize=1):
                got[wordkey(q),k]=r
                out.write(json.dumps([spec,q,k,r],separators=(',',':'))+'\n')
                print(len(got),len(selected)*b.parts,q,k,flush=True)
    answers=[]
    for q in selected:
        if q in seeded:
            answers.append([q,*seeded[q]])
            continue
        vals=[[normalized(sum(S.sympify(got[q,k][h][j]) for k in range(b.parts)))
              for j in range(len(points))] for h in range(2)]
        assert [r[idx] for r in vals]==ref[q],(q,[r[idx] for r in vals],ref[q])
        answers.append([q,*[list(map(str,row)) for row in vals]])
    families={}
    for f in ('rigid','gauge'):
        families[f]=[[str(normalized(-sum(S.sympify(row[h][j]) for row in answers if row[0][0]==f)/4))
                      for j in range(len(points))] for h in (1,2)]
    b.output.write_text(json.dumps({'scope':'Fixed kinematics and fixed harmonized physical external polarizations; ordinary outgoing pole and explicit evanescent finite part only.',
            'row_units':'signed curvature source coefficients; literal outgoing source equals minus one quarter of each row',
            'literal_family_units':'g^5/(4 pi)^2','rows':answers,'probes':points,'fixed_probe_checks':len(answers)*2,'literal_pole_then_hat':families,
            'seed_sha256':sha256(b.seed.read_bytes()).hexdigest() if b.seed else None},indent=1)+'\n')
    print('verified',len(answers),[(f,r[0][idx],r[1][idx]) for f,r in families.items()],flush=True)
if __name__=='__main__':main()
