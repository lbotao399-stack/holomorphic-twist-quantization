"""Exact central contractions with a ghost or a physical dotted gaugino."""
import sys
from pathlib import Path
from itertools import permutations
from functools import lru_cache
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage62'))
from vertices import (MD, entries, H, G, external, gg, mix, xi, slash, prop, L, cut, uncut,
                      fermion, conversion, det, dot, pair, bar, parameters, assert_zero,
                      Matrix,I,eye,zeros,tensor)


def source(kind,p):
    if kind=='c':
        return 1,mix
    assert kind in (0,1)
    return 0,tensor(eye(4)[2+kind,:],external)*prop(p)


def effective(w,x):
    return (w-I*(x*xi.T)[0])/2


def outgoing(p,q,w,x,v):
    """Inputs W and vector in that order. Keep both outgoing species."""
    ghost=I*dot(p,v)*w
    return ghost,x*fermion(v)*prop(p+q)+ghost*mix


def operator(q,j,t,w,x):
    """Before the common prefix phase. Two possibilities at the joint."""
    return I*dot(q,j)*w,(x*fermion(j)*(I*L(t)/2).T)[0]


@lru_cache(None)
def defect_components():
    """Every Stage 25 tensor component, with hatted labels expanded."""
    parts={}
    for term in MD.delta0().terms:
        rows=[]
        for (a,b,c),axes,phase,s in entries(term):
            assert not axes
            if term.name=='D0_hat':
                # The first bilinear is (a,c); the other is (test,b).
                assert term.bilinears==[(0,2,['m']),('c',1,['m'])]
                for h in H:
                    for k in range(4):
                        if not h[0,k]:
                            continue
                        for j in range(4):
                            for l in range(4):
                                if h[j,l]:
                                    rows.append((4*a+j,4*b+k,4*c+l,
                                                 s*I**phase*h[j,l]*h[0,k]))
            else:
                assert term.name=='D0_bar'
                for j in range(4):
                    rows.append((4*a+j,4*b,4*c+j,s*I**phase))
        parts[term.name]=rows
    return parts


def literal(x,y,z):
    """Full odd and colour symmetrization, with the 1/2 inside delta0."""
    out=[]
    for part,rows in defect_components().items():
        terms=[]
        for a,b,c in permutations((x,y,z)):
            terms.append(sum(t*a[i]*b[j]*c[k] for i,j,k,t in rows if a[i] and b[j] and c[k]))
        out.append(terms)
    return out


def defect(x,y,z):
    """Three choices of the field in the variation of V."""
    return [I*(r*fermion(conversion(xi,s))*t.T)[0] for r,s,t in ((x,y,z),(y,z,x),(z,x,y))]


def data():
    r,s=parameters('r'),parameters('s')
    A,W=sp.symbols('A W')
    B=Matrix([sp.symbols('B0:4')])
    x,y=[parameters(t) for t in 'xy']
    X=Matrix.hstack(A*external,B,external*slash(x),external*slash(y))
    j=Matrix(sp.symbols('j0:2'))
    k=Matrix(sp.symbols('k0:2'))
    return r,s,A,W,X,x,y,bar(j,-r[4:,0]/2),bar(k,-s[4:,0]/2)


def check():
    r,s,A,W,X,x,y,J,K=data()
    q=r+s
    j,k=J[2:4,0],K[2:4,0]
    for kind in ('c',0,1):
        w,spin=source(kind,q)
        assert not sp.expand(effective(w,spin)-(1 if kind=='c' else I*q[kind]/2))
    w,spin=outgoing(r,s,W,X,uncut(s))
    assert not sp.expand(w-I*det(r,s)*W/2)
    assert_zero(spin[:,:4]-(I*det(r,s)*A-det(r,s)*W/2)*external)
    assert not sp.expand(effective(w,spin)-I*det(r,s)*effective(W,X))
    assert_zero(spin[:,[8,11,12,15]])
    print('ghost, both dotted sources and ordinary off-path merging verified')
    # The marked branch may enter after many mergers. Its hat insertion
    # comes from a selected leaf and is independent of the total momentum.
    marked=tensor(eye(4)[0,:],I*external*slash(r))*prop(-s)
    assert_zero(conversion(X,marked)[:2,:])
    assert not (L(r)*fermion(J)*L(s).T)[0].expand()
    assert not (L(r)*fermion(bar((1,0),(0,0)))*L(s).T)[0].expand()
    print('mark on the input arm has zero plus polarization and zero projection')
    a,c=I*L(r)/2,I*L(s)/2
    df=defect(a,X,c)
    raw=literal(a,X,c)
    assert all(len(p)==6 for p in raw)
    assert not sp.expand(sum(df)-sum(sum(p) for p in raw))
    # Remove the lambda_- slot. The two placements containing it
    # cancel before averaging and before any power subtraction.
    proj=Matrix.hstack(X[:,:4],zeros(1,4),X[:,8:])
    for full,small in zip(raw,literal(a,proj,c)):
        assert not sp.expand(sum(full)-sum(small))
    for label,values in zip(defect_components(),raw):
        print(label,len(defect_components()[label]),'terms, six permutations, surviving',
              len(sp.Add.make_args(sp.expand(sum(values)))) if sp.expand(sum(values)) else 0)
    left=-I*sum(operator(q,J,s,W,X))
    right=-I*sum(operator(q,K,r,W,X))
    val=effective(W,X)*(det(j,s)+det(k,r)-2*pair(r,s))
    residual=sp.expand(left+right+sum(df)-val)
    assert not sp.expand(residual+W*(det(r,j)+pair(r,r)+det(s,k)+pair(s,s))/2)
    print('joint identity before imposing transversality',residual)
    # Ghost specialization is sensitive to a lost sign in the hatted vertex.
    dg=literal(a,mix,c)
    assert not sp.expand(sum(sum(z) for z in dg)+pair(r,s)/2)
    assert sp.expand(sum(sum(z) for z in dg))!=0
    print('pure ghost D0 bar/hat',*(sp.expand(sum(z)) for z in dg))
    for idx in (0,1):
        w,phys=source(idx,q)
        dphys=literal(a,phys,c)
        assert sp.expand(sum(sum(z) for z in dphys))!=0
        print('physical gaugino',idx,'bar and hat sizes',
              *(len(sp.expand(sum(z)).as_ordered_terms()) for z in dphys))


if __name__=='__main__':
    check()
