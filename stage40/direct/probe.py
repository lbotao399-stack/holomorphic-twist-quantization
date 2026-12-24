"""One differentiated ff insertion in SU(2), two-site operator cut with one lbar and three gluons.
Specialize the Wick contraction to the order-g^4 coefficient of Q in the text.
"""
from pathlib import Path
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import product
from fractions import Fraction
import sys, json, time, math
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'stage38'/'deriv_g3'))
import lib38 as T
B,L=T.B,T.L

def eps(a,b,c):
    return (a-b)*(b-c)*(c-a)//2

@lru_cache(None)
def colour(ck,vals):
    triples,pairs=ck
    fixed=dict(zip('ABCDEG',vals))
    parts=[set(t) for t in triples+pairs]
    connected={'A'}
    for _ in parts:
        for p in parts:
            if p&connected:
                connected |= p
    if 'B' not in connected:
        return 0
    empty=sorted(set.union(*parts)-fixed.keys())
    value=0
    for indices in product((1,2,3),repeat=len(empty)):
        fixed.update(zip(empty,indices))
        if all(fixed[x]==fixed[y] for x,y in pairs):
            value+=math.prod(eps(fixed[x],fixed[y],fixed[z]) for x,y,z in triples)
    return value

# Direction chosen so i p_{+1} = -1, all other bispinor components zero.
P=1j*L.MINV[:,1]
scale=4*6*8*10
class Probe(B.Engine):
    def __init__(self):
        super().__init__(1,1)
        self.zero_e=(0,)
    def momvec(self,mom,axis):
        k,(p,)=mom
        t={}
        if k:
            for a in range(4):
                t[0,tuple(int(i==a) for i in range(4)),(0,)]=np.eye(4)[a]*k
        if p:
            t[0,self.zero_k,(1,)]=p*P
        return B.PT([axis],t)
    def inv_sq(self,mom):
        k,(p,)=mom
        terms={(1,self.zero_k,(0,)):np.array(1.+0j)}
        if p:
            for a in range(4):
                if P[a]:
                    terms[2,tuple(int(i==a) for i in range(4)),(1,)]=np.array(-2*k*p*P[a])
        return B.PT([],terms)
    def uv(self,A,r):
        out={}
        for (m,ke,ee),v in A.t.items():
            if ee!=(1,) or sum(ke)+r+4!=2*m or any(i%2 for i in ke):
                continue
            den=math.prod(4+2*i for i in range(m-2))
            assert scale%den==0
            out[ee]=out.get(ee,0)+v*(scale//den*math.prod(B.dfact(n-1) for n in ke))
        return out

class Ring(B.Ring):
    def evaluate(self,terms,legs,lines,assign,externals,results):
        info=self.colour(terms,lines,assign,externals)
        if not info or not any(colour(info[1],s) for s in choices):
            return
        key=','.join(t.name for t in terms)
        sub=results.setdefault(key,defaultdict(lambda:defaultdict(dict)))
        super().evaluate(terms,legs,lines,assign,externals,sub)

choices=[(1,2,1,2,3,3),(1,2,2,1,3,3)]
vec=[np.eye(4)[2:][i] for i in range(2)]
def run():
    ext=[('L',(0,),'C'),('V',(0,),'D'),('V',(0,),'E'),('V',(1,),'G')]
    ring=Ring(T.MD.Model,Probe())
    X=T.E_ff((0,),())
    # Only two-site graphs. An internal ghost line would require a closed ghost
    # loop, and neither of the two slots can be a ghost. Bulk cut excluded
    # separately by fermion incidence.
    seqs=[s for s in L.sequences([T.gg,T.g3,T.g4],4) if 2<=sum(t.order for t in s)<=4
          and (not s or s[0]==T.gg or s[-1]==T.gg or all(t!=T.gg for t in s))]
    t0=time.time()
    data={}
    for i,seq in enumerate(seqs):
        if i%10==0: print(i,len(seqs),round(time.time()-t0,1),flush=True)
        tab=ring.run(X,seq,ext,order=4)
        for names,entries in tab.items():
            out=Counter()
            for ck,lines in entries.items():
                for ee,dd in lines.items():
                    for power,a in dd.items():
                        if power>1: continue
                        for r,cols in enumerate(choices):
                            c=colour(ck,cols)
                            if not c: continue
                            # -4 for the two curvature insertions, -2 R_1 for
                            # the hat residue. Q hits the second polarized leg,
                            # with the sign of the odd lambda on its left.
                            val=np.einsum('abcd,a,b,c,d',a,vec[r],L.MINV[:,1-r],L.MINV[:,0],L.MINV[:,0])
                            val*=c*(-4)*(-2 if power==1 else 1)*(2 if r==0 else -2)
                            assert val.imag==0 and 256*val.real==round(256*val.real)
                            out[(r,power)]+=Fraction(round(256*val.real),256*scale)
            assert not any(y for (r,power),y in out.items() if power==0)
            if any(out.values()):
                assert names not in data
                data[names]=[str(out[r,1]) for r in (0,1)]
    print('two-site g4',sum(Fraction(v) for a in data.values() for v in a),len(data))
    dst=HERE/'probe.json'
    if '--write' in sys.argv:dst.write_text(json.dumps(data,sort_keys=True,indent=1)+'\n')
    else:assert data==json.loads(dst.read_text())
if __name__=='__main__':run()
