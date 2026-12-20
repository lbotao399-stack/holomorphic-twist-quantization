"""Exact sparse contraction of the Stage 25 vertices in a spinor frame.

The complex arrays contain only small dyadic entries. Conversion to fractions
is done before the Wick product. Contractions below are integer or rational.
"""
from functools import lru_cache
from itertools import product
from collections import Counter
from fractions import Fraction as Fr
import numpy as np
from graphs import E, MD, B, graphs

A=E.AN.Minv
U=np.array(
      [[MD.SIG[mu][a,d] for mu in range(4)] for a in range(2) for d in range(2)])
COV=U@U.T
assert np.array_equal(U@A,np.eye(4)) and np.array_equal(COV,np.diag([-2,2,2,-2])[:,::-1])
PG=np.einsum('mxy,md->dxy',MD.GCI,A)*(-1j)
PH=MD.G5CI*(-1j)
CL=-1j*MD.XI
engine=E.TwoLoop(2,4)

def test_mixing():
    # p(cbar)=-p(lambda) at the vertex. Include the hat Clifford square
    # (Gamma.p_hat)^2=-p_hat^2. The two mixed bar-hat terms cancel.
    for i,j in product(range(4),repeat=2):
        q=1j*MD.XI@MD.C4@(MD.GAM[i]@MD.GAM[j]+MD.GAM[j]@MD.GAM[i])@MD.CI
        assert np.array_equal(q,(2 if i==j else 0)*CL)
    for gamma in MD.GAM:
        assert not np.any(MD.XI@MD.C4@(gamma@MD.G5+MD.G5@gamma)@MD.CI)
    assert np.array_equal(-1j*MD.XI@MD.C4@MD.G5@MD.G5@MD.CI,CL)

def reduce_graph(ts,lines,assign,ext):
    mix=[v for v,t in enumerate(ts) if t.name.startswith('mix_')]
    if not mix:
        return ts,lines,assign,None
    assert len(mix)==1
    v=mix[0]
    other={}
    pairs=[]
    def rem(a):
        return (a[0]-(a[0]>v),a[1])
    for x,y in lines:
        if x[0]==v or y[0]==v:
            if x[0]!=v:
                x,y=y,x
            assert y[0]!=v
            other[x[1]]=rem(y)
        else:
            pairs.append((rem(x),rem(y)))
    assert len(other)==2
    ll=other[0],other[1]
    ts=ts[:v]+ts[v+1:]
    assert [ts[i].slots[j].f for i,j in ll]==['c','L']
    return ts,pairs+[ll],{rem(a):i for a,i in assign.items()},len(pairs)

def integer_mom(m):
    q=(m[0],m[1])+tuple(m[2])
    assert all(x==int(x) for x in q)
    return tuple(map(int,q))

def route(ts,lines,assign):
    m,L=E.route(ts,lines,assign,2)
    mom,cls,kind=E.theta_basis(lines,m,2,L)
    return {key:integer_mom(v) for key,v in mom.items()},cls,kind

def phase(z):
    # Every elementary tensor has a common real or imaginary phase.
    assert z.real==0 or z.imag==0
    q=Fr(float(z.imag if z.imag else z.real))
    assert q.denominator<=256 and abs(q)<=16
    return int(bool(z.imag)),q

@lru_cache(None)
def entries(t):
    T=t.tensor
    active=[s.f for s in t.slots if s.axis()]
    for k,a in enumerate(active+['V']*len(t.mom_slots)):
        if a=='V':
            T=np.moveaxis(np.tensordot(T,A,(k,0)),-1,k)
    out=[]
    for idx in np.ndindex(T.shape):
        if T[idx]:
            r,n=phase(T[idx])
            values=iter(idx)
            labels=tuple(next(values) if s.axis() else None for s in t.slots)
            out.append((labels,tuple(values),r,n))
    return out

@lru_cache(None)
def line(f,g,i,j):
    # phase, coefficient, momentum component or 4 for the hat word
    if f=='V':
        if i is None:
            return 0,1,None
        return 0,int(COV[i,j].real),None
    if f=='L':
        if PH[i,j]:
            return *phase(PH[i,j]),4
        for d in range(4):
            if PG[d,i,j]:
                return *phase(PG[d,i,j]),d
        return 0,0,None
    if (f,g)==('c','L'):
        return *phase(CL[j]),None
    assert (f,g) in [('c','cb'),('cb','c')]
    return 0,1 if f=='c' else -1,None

def sign(ts,lines,assign):
    order=[a for pair in lines for a in pair]+sorted(assign,key=assign.get)
    odd=[a for a in order if B.PARITY[ts[a[0]].slots[a[1]].f]]
    return (-1)**sum(x>y for i,x in enumerate(odd) for y in odd[i+1:])

def spin_sum(ts,lines,assign,ext,mom,polarization):
    # b=(1,0), c=(0,1) is the determinant frame. External gaugini
    # contribute i/2 to convert to the ghost alphabet, applied afterwards.
    projected={a:(2+j if ext[j][0]=='L' else polarization if ext[j][0]=='V' else None)
               for a,j in assign.items()}
    gv=2 if any(f=='V' for f,_,_ in ext) and polarization==0 else 1
    choices=[]
    for v,t in enumerate(ts):
        at=[(a[1],proj) for a,proj in projected.items() if a[0]==v]
        ls=[]
        for labels,axes,r,n in entries(t):
            if any(labels[j]!=proj for j,proj in at):
                continue
            mon=tuple((d,mom[v,j]) for d,j in zip(axes,t.mom_slots))
            if any(not (p[0] or p[1] or (d<2 and p[d+2])) for d,p in mon):
                continue
            ls.append((labels,mon,r,n))
        if not ls:
            return {}
        choices.append(ls)
    adj=[[] for _ in ts]
    for j,((v,i),(w,k)) in enumerate(lines):
        adj[max(v,w)].append((j,v,i,w,k,ts[v].slots[i].f,ts[w].slots[k].f,mom[v,i]))
    out=Counter()
    slots=[]
    def go(v,imag,x,poly,hats):
        if v==len(ts):
            key=imag%2,tuple(sorted(poly)),tuple(sorted(hats))
            out[key]+=(-1)**(imag//2)*x*gv
            return
        for labels,mon,r,n in choices[v]:
            slots.append(labels)
            y,im,terms,ws=n,r,mon,()
            for j,s,i,t,k,f,g,p in adj[v]:
                rr,c,d=line(f,g,slots[s][i],slots[t][k])
                if not c:
                    break
                y*=c
                im+=rr
                if d==4:
                    ws+=(j,)
                elif d is not None:
                    terms+=((d,p),)
            else:
                go(v+1,imag+im,x*y,poly+terms,hats+ws)
            slots.pop()
    go(0,0,1,(),())
    return {k:v for k,v in out.items() if v}

def hat_data(ts,lines,assign,mom,cl,hats):
    hassign=dict(assign)
    if cl is not None:
        hassign[lines[cl][1]]=2
    words={j:[mom[lines[j][0]][:2]] for j in hats}
    labs={}
    def lab(i,k):
        return labs.setdefault((i,k),len(labs))
    nodes=[]
    links={}
    for v,t in enumerate(ts):
        for s,k in t.hat_mom:
            node=('Khat',v,s,k)
            nodes.append((node,mom[v,s][:2],('v',v)))
            links[node]=lab(v,k)
    merges=[]
    for li,((v,j),(w,k)) in enumerate(lines):
        a,b=ts[v].slots[j],ts[w].slots[k]
        if a.f=='V' and a.hat:
            merges.append((lab(v,a.label),lab(w,b.label),li))
    return engine.hat_struct(ts,lines,words,hassign,nodes,links,merges,lab)

def amplitudes(word,channel,polarization=0,stats=None):
    loops=len(word)-1
    if stats is None:
        stats=Counter()
    for ts,lines,assign,ext,den,part in graphs(word,channel,loops):
        stats[part,'all']+=1
        if any(t.name=='mix_hat' for t in ts):
            continue  # combined with mix_bar, see test_mixing
        ts,lines,assign,cl=reduce_graph(ts,lines,assign,ext)
        mom,cls,kind=route(ts,lines,assign)
        stats[part,kind]+=1
        col=engine.ring.colour(ts,lines,assign,ext)
        if col is None:
            continue
        csign,ck=col
        wick=sign(ts,lines,assign)
        ss=spin_sum(ts,lines,assign,ext,mom,polarization)
        if not ss:
            continue
        stats[part,'spin']+=1
        for (im,mon,hats),x in ss.items():
            hs=hat_data(ts,lines,assign,mom,cl,hats)
            # Two independent antisymmetric bilinears would need at least six hats.
            assert sum(len(a)>=3 for a in hs['words'])<=1,hs['words']
            if any(len(a)%2 for a in hs['words']):
                continue
            stats[part,'survives']+=1
            yield ts,lines,assign,mom,cls,kind,ck,hs,mon,im,x*Fr(csign*wick,den),part

if __name__=="__main__":
    test_mixing()
    for word,channel in [('cf','Lc'),('cf','LL'),('cff','Lc'),('cff','LL'),('fff','LV')]:
        stats=Counter()
        structures=Counter()
        for ts,lines,assign,mom,cls,kind,ck,hs,mon,im,x,part in amplitudes(word,channel,stats=stats):
            nminus=sum(1 for d,p in mon if d>=2)
            structures[part,len(lines),len(hs['K']),nminus,im]+=1
        print(word,channel,stats,structures,flush=True)
