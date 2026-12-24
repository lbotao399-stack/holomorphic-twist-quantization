"""Finite parts and logarithmic residues with square cutoff x,y >= d.

These are bare graph integrals with the specified cutoff on inverse series
times. The forest terms of the manuscript are separate graphs.
"""
from pathlib import Path
import json
import sympy as s

HERE = Path(__file__).resolve().parent
x,y = s.symbols("x y",positive=True)
h=s.Rational(1,2)

def terms(R,v):
    for term in s.Add.make_args(s.apart(R,v)):
        num,den=s.fraction(term)
        p=s.Poly(den,v)
        n=p.degree()
        if n:
            b=s.factor(p.nth(n-1)/(n*p.LC()))
            assert s.expand(den-p.LC()*(v+b)**n)==0
            yield s.factor(num/p.LC()),b,n
        else:
            for (k,),coef in s.Poly(term,v).terms():
                yield coef,0,-k

def rational_primitive(R,v):
    ans=0
    for coeff,b,n in terms(R,v):
        if n==1:
            ans+=coeff*s.log(v+b)
        else:
            ans+=coeff*(v+b)**(1-n)/(1-n)
    return ans

def first_face(R):
    ans={}
    def add(a,cf):
        ans[a]=ans.get(a,0)+cf
    for coeff,b,n in terms(R,x):
        if n!=1:
            add(None,coeff*((h+b)**(1-n)-(b**(1-n) if b!=0 else 0))/(1-n))
        else:
            for sign,z in ((1,h+b),(-1,b)):
                if z==0:
                    continue
                if s.sympify(z).has(y):
                    assert s.diff(z,y)==1
                    add(s.factor(z-y),sign*coeff)
                else:
                    add(None,sign*coeff*s.log(z))
    return {k:s.cancel(v) for k,v in ans.items()}

def log_primitive(coeff,a):
    ans=0
    for cf,b,n in terms(coeff,y):
        if n!=1:
            Q=cf*(y+b)**(1-n)/(1-n)
            ans+=Q*s.log(y+a)-rational_primitive(Q/(y+a),y)
        elif a==b:
            ans+=cf*s.log(y+a)**2/2
        elif a>b:
            ans+=cf*(s.log(a-b)*s.log(y+b)-s.polylog(2,-(y+b)/(a-b)))
        else:
            ans+=cf*(s.log(y+b)**2/2+s.polylog(2,(b-a)/(y+b)))
    return ans

def endpoint(F,b):
    # At y=0 the only undamped singularity of the primitive is log(y).
    # Its constant term is obtained by replacing that log with zero.
    if b==0:
        F=F.xreplace({s.log(y):s.Integer(0)})
        # Rational terms and terms multiplying log(a+y) may have removable poles.
        if not F.subs(y,0).is_finite:
            return s.limit(F,y,0,dir='+')
    return F.subs(y,b)

def simple_face(R,v):
    F=rational_primitive(R,v)
    return s.expand_log(F.subs(v,h)-F.subs(v,0),force=True).expand()

def main():
    source=json.loads((HERE/"fan_faces.json").read_text())
    results={}
    for lab,row in source.items():
        F=s.sympify(row["inverse_series_times"],locals={"x":x,"y":y})
        rx=s.cancel(x*F).subs(x,0)
        ry=s.cancel(y*F).subs(y,0)
        logx=s.simplify(simple_face(rx,y))
        logy=s.simplify(simple_face(ry,x))
        parts=first_face(F)
        H=rational_primitive(parts.pop(None,0),y)+sum(log_primitive(c,a) for a,c in parts.items())
        # Also compare the single-integrated face with its antiderivative at a rational point.
        Y=s.Rational(1,5)
        deriv=s.diff(H,y).subs(y,Y)
        check=sum(c*s.log(y+a) for a,c in parts.items())+first_face(F).get(None,0)
        assert abs(complex((deriv-check.subs(y,Y)).evalf(35)))<1e-27
        value=s.expand_log(endpoint(H,h)-endpoint(H,0),force=True)
        value=s.expand(value)
        assert value.is_finite is not False
        results[lab]=dict(x_face=str(rx),y_face=str(ry),log_x=str(logx),log_y=str(logy),
                          constant=str(value))
        print(lab,logx,logy,value,flush=True)
    (HERE/"fan_periods.json").write_text(json.dumps(results,indent=2)+"\n")

if __name__=="__main__":
    main()
