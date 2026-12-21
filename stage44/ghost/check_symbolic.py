"""Raw open three-to-two numerators before any proper-time integration."""
from calculate import planar,add,Fr,amplitudes
from itertools import permutations
from moments import counter_hats
from functools import lru_cache
from sympy import symbols, cancel, expand
from moments import numerator
from contractions import E,test_mixing
from collections import Counter, defaultdict
from itertools import product
from math import prod

def coord(roots,swap):
    p,q=roots[:2]
    det=p[0]*q[1]-p[1]*q[0]
    assert abs(det)==1,(p,q)
    def change(r):
        a=det*(r[0]*q[1]-r[1]*q[0])
        c=det*(r[1]*p[0]-r[0]*p[1])
        x=r[2]-a*p[2]-c*q[2]
        y=r[3]-a*p[3]-c*q[3]
        return (a,c,y,x) if swap else (a,c,x,y)
    return change

def sh(q):
    if next(x for x in q if x)<0:
        return tuple(-x for x in q)
    return q

def hat_power(hs):
    words=hs['K']
    if words:
        assert len(words)==2
    pairs=[(words[0][0],words[1][0],False)] if words else []
    hv=E.hat_value2(hs['words'],hs['label_edges'],pairs,lambda n:False)
    return [(p+len(hs['empty']),x*hs['sign']) for (a,p),x in hv.items() if x]


ORDERS=tuple(''.join(s) for s in permutations('ABE'))

@lru_cache(None)
def check_tree(ck):
    # The three structure tensors joined by two internal adjoint lines
    # are in the six-dimensional five-point colour tree space.
    fs,ds=ck
    assert not ds and len(fs)==3
    deg=[sum(t.startswith("x") for t in f) for f in fs]
    assert sorted(deg)==[1,1,2]
    # Every forward planar contraction picks one free Lie coefficient.
    for inp in ORDERS:
        row=dict(planar(ck,inp))
        rev=dict(planar(ck,inp[::-1]))
        assert row.get('DC',0)==-rev.get('CD',0)

def double_bubble(lines,assign,mom,mon):
    # Independent bubble means are multiples of their single external leg.
    edges=[(v,w) for (v,j),(w,k) in lines]
    assert sorted(edges)==[(0,1),(0,1),(0,2),(0,2)]
    axes={}
    for a,b in lines:
        k,l,x,y=mom[a]
        assert k*l==0
        j=next(j for (v,i),j in assign.items() if v==b[0])
        h=int(not k)
        assert h not in axes or axes[h]==j
        axes[h]=j
        assert not (x,y)[1-j]
    assert all(d<2 for d,p in mon)
    return any(not p[2+d] and all(not p[h] or axes[h]!=d for h in range(2)) for d,p in mon)

def calc(word,channel,allpolys,polarization=0,*,separate_cuts=False):
    stats=Counter()
    classes=Counter()
    for ts,lines,assign,mom,cls,kind,ck,hs,mon,im,x,part in amplitudes(word,channel,polarization,stats):
        assert sum(len(w)>=4 for w in hs['words'])<=1
        if any(v==0 for v,i in assign):
            # Whole linear letter remains at the root. Its momentum is separate.
            assert len(ts[0].slots)==3 or 'Ef_nl' in ts[0].name
            for (v,j),ext in assign.items():
                if v==0:
                    assert ts[0].slots[j].f in ('c','A','V','L')
                    assert not ts[0].slots[j].hat
            classes["spectator"]+=1
            continue
        if len(lines)==4:
            assert 'Ef_nl' in ts[0].name and kind=='eight'
            assert double_bubble(lines,assign,mom,mon)
            classes['two bubbles']+=1
            continue
        assert len(lines)==5 and len(ts[0].slots)==3 and kind=='theta'
        check_tree(ck)
        # All potentially divergent proper cycles, also the cycle omitted by IR rearrangement.
        for omit in (0,1,2):
            il={i for i,j in cls.items() if j!=omit}
            if len(il)>3:
                continue
            iv={v for i in il for v,k in lines[i]}
            assert 0 in iv
            for inside in (True,False):
                for ni,no,b in counter_hats(hs,il,iv,inside):
                    assert ni<=1
                    if part=='D' and not any(ts[v].name.startswith('D0') for v in iv):
                        assert ni==0,(ts[0].name,[t.name for t in ts],iv,il,ni,no,b)
        classes['five lines']+=1
        nm=channel.count('L')
        lam=word[0] in '01'
        assert (im+nm)%2==int(lam)
        x*=Fr((-1)**((im+nm)//2),2**nm)
        if channel=='LL':
            x/=2
        roots=tuple(mom[0,j] for j in range(3))
        assert tuple(map(sum,zip(*roots)))==(0,0,1,1)
        for inputs in ORDERS:
            for order,col in planar(ck,inputs):
                swap=order=='DC'
                r=tuple(roots['ABE'.index(c)] for c in inputs)
                sc=coord(r,swap)
                rails=tuple(sorted(sh(sc(mom[a])) for a,b in lines if a[0]!=0 and b[0]!=0))
                identical=channel in ('Lc','LL')
                extra='cc' if identical else order
                if lam:
                    extra=str(int(word[0])^int(swap))
                pol=numerator([(i^int(swap),sc(p)) for i,p in mon])
                for nt,u in hat_power(hs):
                    for lab in product(range(2),repeat=len(hs['K'])):
                        coeff=prod(sc((*v,0,0))[j] for (_,v,o),j in zip(hs['K'],lab))
                        key=(inputs,extra,rails)
                        aa=allpolys[(*key,part) if separate_cuts else key]
                        sign=(-1)**(int(swap)*(int(identical)+sum(i>=2 for i,p in mon)))
                        for w,n in pol.items():
                            add(aa,(nt,tuple(sorted(lab)),w),coeff*x*u*col*sign*n)
    print(word,channel,polarization,"summands after spin projection",dict(sorted(classes.items())),flush=True)

def expected():
    # Single expansion of the proposed expression. Compare all variables including
    # every minus component, every hat power and all coefficients in the polynomial.
    x,y,z,w,H,J,K=symbols("x y z w H J K")
    r=1-x-z
    left=((1,0,-1,-1),(1,0,-1,0))
    fan=((1,0,-1,0),(1,1,-1,0))
    right=((1,1,-1,0),(1,1,0,0))
    table={left:H*((1-y)*z-(1-x)*w), right:(H+2*J+K)*(x*w-y*z),
           fan:-(H*w*r+K*y*r+(H+2*J+K)*y*z)}
    result={}
    from sympy import Poly
    for label,f in table.items():
        p=Counter()
        for (a,b,c,d,h,j,k),n in Poly(expand(f),x,y,z,w,H,J,K).terms():
            hat=(0,0)*h+(0,1)*j+(1,1)*k
            q=(0,)*a+(1,)*b+(4,)*c+(5,)*d
            p[1,hat,q]=int(n)
        result[label]=p
    return result

def scalar():
    x,y,z,w=symbols('x y z w')
    a,b=1-x-z,1-y-w
    m=(1-x)*w+y*z
    t0,t1,t2=1/y,1/m,1/a
    u1,u2=(x*w-z*y)/(y*m),(z*b-w*a)/(m*a)
    U=(t0+t1+u1)*(t1+t2+u2)-t1**2
    assert cancel(U-1/(y*m*a))==0
    h0,h1,h2=t1+t2+u2,t0+u1+t2+u2,t0+t1+u1
    terms=[w*a*h0,y*a*h1,y*z*h2]
    assert cancel(sum(terms)-2)==0
    assert all(cancel(sum(terms)-c-2)!=0 for c in terms)
    print("stationary hat contraction times U: 2; all three omitted-spoke controls fail")

def main():
    test_mixing()
    result=expected()
    for word,channels,labels in [('cff',('Lc','LL'),('cc',)),('fff',('LV',),('CD','DC')),
                                 ('fff',('cA','LA'),('CD','DC')),('fff',('LV',),())]:
        out=defaultdict(Counter)
        for channel in channels:
            calc(word,channel,out,int(not labels))
        actual={k:v for k,v in out.items() if v}
        model={(r,label,t):Counter({k:(-x if label=='DC' else x) for k,x in p.items()})
               for label in labels for r in ORDERS for t,p in result.items()}
        for k in set(actual)|set(model):
            assert actual.get(k)==model.get(k),(k,actual.get(k),model.get(k))
        print("verified all six colour coefficients;",len(actual),"nonzero denominator groups",flush=True)
    out=defaultdict(Counter)
    for d in '01':
        calc(d+'ff','LL',out)
    expected_physical={}
    for inputs in ORDERS:
        for d in (0,1):
            slot=inputs.index('A')
            factors=({(d,):1},{(d+4,):1},{():1,(d,):-1,(d+4,):-1})[slot]
            for rails,p in result.items():
                row=Counter()
                for (nt,h,w),x in p.items():
                    for q,v in factors.items():
                        add(row,(nt,h,tuple(sorted(w+q))),Fr(x*v,2))
                expected_physical[inputs,str(d),rails]=row
    for k in set(out)|set(expected_physical):
        assert out[k]==expected_physical.get(k,Counter()),(k,out[k],expected_physical.get(k))
    print("both physical gaugino components times two curvatures = i q_+ / 2 times the ghost numerator")
    scalar()

if __name__=='__main__':
    main()
