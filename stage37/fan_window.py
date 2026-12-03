"""Edgewise heat-window constants and the factorized one-loop faces.

For a long pair of uncut lines put s=u_i+u_j and z=u_i/s.  The upper
edge bound is T/max(z,1-z).  At the lower end it is s>=1/min(z,1-z).
These two bounds fix both finite terms of the logarithmic outer graph.
"""
import json
from pathlib import Path
import sympy as sp
from scipy.integrate import quad, dblquad
from fan_integrals import u, A, B, C
from fan_periods import x, y, h

HERE=Path(__file__).resolve().parent
z=sp.Symbol("z",positive=True)
def leading(f, s):
    n,d=map(lambda a:sp.Poly(a,s),sp.fraction(sp.cancel(f)))
    if n.is_zero or n.degree()<d.degree():
        return 0
    assert n.degree()==d.degree()
    return sp.factor(n.LC()/d.LC())

def integrate_rat(f,v,lo,hi):
    if f==0:
        return sp.S.Zero
    prim=sp.integrate(sp.apart(f,v),v,risch=True)
    assert not prim.has(sp.Integral)
    ans=(sp.limit(prim,v,sp.oo) if hi==sp.oo else prim.subs(v,hi))-prim.subs(v,lo)
    return sp.factor(sp.expand_log(ans,force=True))

def long_face(G,c,m,left,right):
    if c in (left,right):
        return sp.S.Zero
    other=(2,4) if left==0 else (0,3)
    long,short=(A,B) if left==0 else (B,A)
    a,b=other
    W=G if m=="R" else G*u[int(m[1])]
    grouped={}
    for face in ((1,) if m=="R" else (1,0)):
        f=W.subs(u[c],face)
        f=leading(long**2*f.subs({u[left]:z*long,u[right]:(1-z)*long}),long)
        if not f: continue
        if c in other:
            f=f.subs(u[b if c==a else a],short-face)
            lower=1+face
        else:
            f=f.subs(u[b],short-u[a])
            f=integrate_rat(f,u[a],1,short-1)
            lower=2
        if c!=1:
            f=integrate_rat(f,u[1],1,sp.oo)
        grouped[lower]=grouped.get(lower,0)+(1 if face else -1)*f
    ans=sum(integrate_rat(sp.factor(f),short,l,sp.oo) for l,f in grouped.items())
    return sp.expand_log(sp.expand(ans),force=True).expand()

def angular(p,which):
    # Fold the two orderings of the edge times into 0 < z < 1/2.
    p=sp.expand(p+p.subs(z,1-z))
    out=0
    for (k,),a in sp.Poly(p,z).terms():
        v=z**(k+1)/(k+1)
        if which=='max':
            # integral -z^k log(1-z)
            I=-h**(k+1)*sp.log(1-h)/(k+1)-integrate_rat(v/(1-z),z,0,h)
        else:
            # integral z^k log z
            I=h**(k+1)*(sp.log(h)/(k+1)-sp.Rational(1,(k+1)**2))
        out+=a*I
    return sp.expand(out)

def numerical(f):
    # Split into two sectors at the diagonal. x=r, y=r*v and its transpose.
    v=sp.Symbol("v",positive=True)
    reg=sp.lambdify((x,v),sp.factor(x*(f+f.xreplace({x:y,y:x})).subs(y,x*v)),"numpy")
    return dblquad(lambda v,r:reg(r,v),0,0.5,lambda r:0,lambda r:1,epsabs=2e-12,epsrel=2e-12)[0]

def main():
    faces=json.loads((HERE/"fan_faces.json").read_text())
    old=json.loads((HERE/"fan_periods.json").read_text())
    rep={}
    for lab,row in faces.items():
        c,m=lab.split('/');c=int(c[1])
        G=sp.sympify(row['gaussian_density'],locals={str(v):v for v in u})
        F=sp.sympify(row["inverse_series_times"],locals={'x':x,'y':y})
        a=sp.cancel(x*F).subs(x,0)
        b=sp.cancel(y*F).subs(y,0)
        fixed=sp.factor(F-a/x-b/y)
        # For the middle cut the upper and contact faces separately have a
        # double log. Their joint scale term cancels before this finite limit.
        s=sp.Symbol("s",positive=True); v=sp.Symbol("v",positive=True)
        assert sp.limit(s**2*F.subs({x:s,y:s*v}),s,0)==0
        p=[long_face(G,c,m,i,j) for i,j in ((0,3),(2,4))]
        totals=[sp.expand_log(sp.integrate(f,(z,0,1)),force=True).expand() for f in p]
        orig=[sp.expand_log(sp.sympify(old[lab][k]),force=True).expand() for k in ('log_x','log_y')]
        assert all(sp.simplify(a-b)==0 for a,b in zip(totals,orig)),(lab,p,orig)
        L=sum(totals)
        const=sp.sympify(old[lab]['constant'])
        check=abs(numerical(fixed)+float(L*sp.log(h))-float(const))
        assert check<5e-11,(lab,check)
        upper=angular(sum(p),'max')
        lower=angular(sum(p),'min')
        edge=sp.expand(const+upper)
        # The outer one-loop bubble, with the same heat window, from its
        # LOCAL log-homogeneous graph numerator. No finite choice for a
        # different composite or for a bulk action is made here.
        dress=sp.expand(lower+upper)
        rem=sp.expand(edge-dress)
        rep[lab]=dict(long_pair_03=str(p[0]),long_pair_24=str(p[1]),
            log_T=str(L),edge_constant=str(edge),homogeneous_outer_constant=str(dress),
            after_outer_face=str(rem),square_quad_error=check)
        print(lab,p,'edge',edge,'after outer',rem,flush=True)
    (HERE/'fan_window.json').write_text(json.dumps(rep,indent=2)+'\n')
if __name__=='__main__':
    main()
