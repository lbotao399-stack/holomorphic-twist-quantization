"""Stage 25 pure-gauge BMHV rules. Enumerate once, then permute input colours."""
import sys
from pathlib import Path
from itertools import product, combinations_with_replacement
from math import factorial, prod
from collections import Counter

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'stage26'/'twoloop'))
import eng2 as E, model2
from eng2 import MD, B
import numpy as np

# A is the uncontracted antifield lambda_-^ddagger. It has even parity.
B.PARITY['A']=0
B.HAS_AXIS['A']=False

def anti_root(col):
    return B.Term([B.Slot('A','z')],np.array(MD.KS),colour=[('d','z',col)],name="lambda_dual")

def antifield():
    # The order, signs and colour tensors follow stage23/manuscript_cubic.py.
    t=np.zeros(4,dtype=complex)
    t[1]=-1
    q=B.Term([B.Slot('c','y'),B.Slot('L','z'),B.Slot('A','x')],t,
             bilinears=[("c",1,[])],colour=[('x','y','z')],name='A_ghost')
    s=np.zeros((4,4),dtype=complex)
    for i,j in product(range(4),repeat=2):
        s[i,j]=-1j*((MD.GAM[i]@MD.GAM[j]-MD.GAM[j]@MD.GAM[i])@MD.XI)[1]/4
    r=B.Term([B.Slot('V','y'),B.Slot('V','z'),B.Slot('A','x')],s,
             colour=[('x','y','z')],name='A_curve')
    return B.Vertex("ghost_dual",[q],1),B.Vertex("curvature_dual",[r],1)

def operators(word,dual=False):
    def make(k):
        groups=[]
        for i,(letter,col) in enumerate(zip(word,'ABE')):
            if letter in '01':
                terms=MD.spinor_component(2+int(letter),col)
            else:
                terms=(MD.E_f if i==k else MD.f_part if letter=='f' else MD.ghost_c)(col)
            if dual and letter=='f' and i!=k:
                terms.append(anti_root(col))
            groups.append(B.Vertex('factor',terms,0))
        X=groups[0]
        for Y in groups[1:]:
            X=MD.product(X.terms,Y.terms,'root')
        if k>=0 and sum(t!='f' for t in word[:k])%2:
            X=MD.scaled(X,-1)
        return X.terms
    return {'E':[t for i,l in enumerate(word) if l=='f' for t in make(i)],
            'D':make(-1)}

def graphs(word,channel,loops=2,extra=()):
    assert len(word)==loops+1
    order=loops+1
    ext=[(f,i,"CD"[i]) for i,f in enumerate(channel)]
    pool=[MD.gaugino_gluon(),MD.three_gluon(),MD.ghost_gluon(),model2.four_gluon()]
    if 'A' in channel:
        pool+=list(antifield())
    for part,terms in operators(word,dual='A' in channel).items():
        for i,d in enumerate(extra):
            # Arbitrary connection insertion. Only spin and graph incidence are needed.
            V=B.Term([B.Slot('V','x')],np.array([g[0,d] for g in MD.SIG]),name='plus',order=1)
            terms=MD.product(terms,[V],"extra").terms
        pinned=([MD.delta0()] if part=='D' else [])
        for m in range(0,order+1):
            for ms in combinations_with_replacement(range(len(pool)),m):
                verts=pinned+[pool[i] for i in ms]
                if 'A' in channel:
                    if ms.count(4)+ms.count(5)>1:
                        continue
                    if channel=='cA' and 4 not in ms:
                        continue
                if (channel=='LL' and 'c' in word) or (channel=='LA' and 4 in ms):
                    verts=[MD.mixing()]+verts
                vo=sum(v.order for v in verts)
                denom=prod(factorial(ms.count(i)) for i in set(ms))
                if part=='D' and sum(t!='f' for t in word)%2:
                    denom=-denom
                for xt in terms:
                    if 'A' in channel and sum(s.f=='A' for s in xt.slots)+ms.count(4)+ms.count(5)!=1:
                        continue
                    if xt.order+vo!=order:
                        continue
                    for vt in product(*(v.terms for v in verts)):
                        ts=(xt,)+vt
                        for lines,assign in E.contractions(ts,ext,loops):
                            yield ts,lines,assign,ext,denom,part

if __name__=='__main__':
    for word,channels in [('cf',['Lc','LL']),('cff',['Lc','LL']),('fff',['LV'])]:
        for channel in channels:
            result=Counter()
            for ts,lines,assign,ext,den,part in graphs(word,channel,len(word)-1):
                mom,L=E.route(ts,lines,assign,2)
                try:
                    mom,classes,kind=E.theta_basis(lines,mom,2,L)
                except AssertionError as err:
                    assert str(err).startswith("('massless path with several lines'"),err
                    kind='multiple'
                result[part,kind]+=1
            print(word,channel,result.total(),result,flush=True)
