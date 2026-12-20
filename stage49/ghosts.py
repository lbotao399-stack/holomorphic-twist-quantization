"""Differentiate the actual ghost substitution with a graded Leibniz rule."""
import itertools
import sympy as sp
from supergravity import L, T, Gp, H, E, h, hs, ad, Matrix, I, R, comm, q

# Odd variables use increasing order (L0,L-,L1,T). The filtration uses u-1,v.
u,v=sp.symbols('u v')
def add(a,b):
    r=dict(a)
    for k,w in b.items(): r[k]=r.get(k,0)+w
    return {k:sp.cancel(w) for k,w in r.items() if sp.cancel(w)!=0}
def scale(c,a):return add({}, {k:c*w for k,w in a.items()})
def mul(a,b):
    r={}
    for i,ci in a.items():
        for j,cj in b.items():
            if i&j:continue
            parity=sum((i>>k&1)*(j&((1<<k)-1)).bit_count() for k in range(4))
            r=add(r,{i|j:(-1)**parity*ci*cj})
    return r
def product(rows):
    r={0:1}
    for a in rows:r=mul(r,a)
    return r
odd=[{1<<i:sp.Integer(1)} for i in range(4)]
def matrices():
    b=[L(0),L(-1),L(1),T]
    C=Matrix.hstack(*b,Gp(-1),Gp(1))
    R0=Matrix.hstack(h,hs).inv()
    dr=[]
    for k in range(4):
        c={}
        for i,j in itertools.combinations(range(4),2):
            w=R0*comm(b[i],b[j])
            # h is ordered L-,L0,L1,T.
            c=add(c,scale(-w[[1,0,2,3][k]],mul(odd[i],odd[j])))
        dr.append(c)
    x=u*q+v*Gp(1)
    ds=[{},{}]
    for i in range(4):
        w=R0*comm(b[i],x)
        ds=[add(ds[j],scale(-w[4+j],odd[i])) for j in range(2)]
    return ds,dr

def diff(r,dx,dc):
    w={}
    for mask,coef in r.items():
        for x,c in zip([u,v],dx):
            w=add(w,mul(c,{mask:sp.diff(coef,x)}))
        slots=[i for i in range(4) if mask>>i&1]
        for j,i in enumerate(slots):
            row=product([dc[k] if k==i else odd[k] for k in slots])
            w=add(w,scale((-1)**j*coef,row))
    return w

def exterior():
    # Ordered residual generators H,E,M1,Z.
    a,b,c,d=odd
    dc=[{},scale(-1,mul(a,b)),mul(a,c),scale(4*I,mul(b,c))]
    ranks=[]
    dims=[]
    for i in range(5):
        src=[j for j in range(16) if j.bit_count()==i]
        tgt=[j for j in range(16) if j.bit_count()==i+1]
        out=sp.zeros(len(tgt),len(src))
        for col,m in enumerate(src):
            w=diff({m:sp.Integer(1)},[{},{}],dc)
            assert not diff(w,[{},{}],dc)
            for j,t in w.items():out[tgt.index(j),col]=t
        rank=out.rank()
        dims.append(len(src)-rank-(ranks[-1] if ranks else 0))
        ranks.append(rank)
    assert dims==[1,1,0,1,1]
    print("residual exterior differential ranks",ranks,"cohomology",dims)
    for m in (0,1,14,15):
        assert not diff({m:sp.Integer(1)},[{},{}],dc)

def main():
    ds,dc=matrices()
    D=lambda a:diff(a,ds,dc)
    for x in ds+dc:assert not D(x)
    hh=scale(-2*I,odd[3])
    ee=scale(1/u**2,odd[1])
    assert D(hh)=={} and D(ee)==scale(-1,mul(hh,ee))
    J=Matrix([[r.get(1<<j,0) for j in range(4)] for r in [hh,ee]+ds])
    assert J.det() in (I,-I)
    # Direct formula for g inverse C g + g inverse (Dg), coefficient by coefficient.
    g=Matrix([[u,0],[v,1/u]])
    A=(Matrix.diag(R(1,2),R(-1,2)),Matrix([[0,-1],[0,0]]),Matrix([[0,0],[1,0]]),I*sp.eye(2))
    for i,mat in enumerate(A):
        change=g.diff(u)*J[2,i]+g.diff(v)*J[3,i]
        rem=g.inv()*(mat*g+change)-J[0,i]*Matrix.diag(0,-1)-J[1,i]*A[1]
        assert sp.simplify(rem)==sp.zeros(2)
    print("four odd ghost Jacobian",J.det(),"stabilizer and two pairs verified")
    # Polarized coefficients of the formal inverse, including derivatives of 1/u^2.
    r=sp.Symbol("r")
    series=sp.series((1+r)**-2,r,0,21).removeO()
    assert all(series.coeff(r,j)==(-1)**j*(j+1) for j in range(21))
    assert sp.series((1+r)**2*series,r,0,21).removeO()==1
    print("ghost Taylor product checks through degree twenty")
    exterior()
if __name__=="__main__":main()
