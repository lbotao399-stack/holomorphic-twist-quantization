"""Single Gaussian pairing and proper-time faces of the marked three-spoke fan."""
from pathlib import Path
import json
import sympy as s

HERE = Path(__file__).resolve().parent
u = s.symbols("u0:5", nonnegative=True)
A, B, C = s.symbols("A B C", positive=True)
g, t = s.symbols("g unused")
q = [s.symbols("q0:4"), s.symbols("b0:4")]
# L0=k, L1=l, L2=p1+p2-k-l, L3=k-p1, L4=p1-k-l.
route = s.Matrix([[1,0],[0,1],[-1,-1],[1,0],[-1,-1]])
offset = s.Matrix([[0,0],[0,0],[1,1],[-1,0],[1,0]])
T = s.diag(*u)
K = route.T*T*route
U = s.factor(K.det())
adj = K.adjugate()
shift = -adj*route.T*T*offset
# Euclidean dot products of the four rows sigma_(+1,+2,-1,-2).
spin_metric = s.Matrix([[0,0,0,-2],[0,0,2,0],[0,2,0,0],[-2,0,0,0]])


def gaussian(polynomial):
    sub = {q[i][mu]: shift[i,mu]/U if mu < 2 else 0 for i in range(2) for mu in range(4)}
    terms = []
    for i in range(2):
        for j in range(2):
            for mu, nu, metric in ((0,3,-2),(1,2,2)):
                terms.append(adj[i,j]*metric*s.diff(polynomial,q[i][mu],q[j][nu]).subs(sub, simultaneous=True))
    # 1/4 Laplacian, with two orders of the plus/minus pair
    return s.factor(sum(terms)/(2*U**3))


def merge_integrand(expr, cut, face):
    """Merge u0,u3 into A and u2,u4 into B, retaining their unit lower bounds."""
    expr = s.factor(expr.subs({u[3]: A-u[0],u[4]: B-u[2],u[1]: C},simultaneous=True))
    for left,right,total in ((0,3,A),(2,4,B)):
        if cut == left:
            expr = expr.subs(u[left],face)
        elif cut == right:
            expr = expr.subs(u[left],total-face)
        else:
            num,den = s.fraction(s.cancel(expr))
            assert not den.has(u[left])
            poly = s.Poly(num,u[left])
            expr = sum(c*((total-1)**(n+1)-1)/(n+1) for (n,),c in poly.terms())/den
        expr = s.factor(expr)
    if cut == 1:
        expr = expr.subs(C,face)
    return s.factor(expr)


def main():
    expressions = json.loads((HERE/"fan_numerators.json").read_text())
    data = {}
    for label, txt in expressions.items():
        c,m = label.split("/")
        c = int(c[1])
        pol = s.cancel(s.sympify(txt)/(s.I*g**3*(t-1)))
        assert not pol.has(g,t)
        G = gaussian(pol)
        W = G if m=="R" else G*u[int(m[1])]
        faces = (1,) if m=="R" else (1,0)
        data[label] = {"gaussian_density":str(G), "faces":{}}
        for face in faces:
            f = merge_integrand(W,c,face)
            bounds = [1+face if c in (0,3) else 2,1+face if c in (2,4) else 2]
            data[label]["faces"][str(face)] = {"integrand":str(f), "AB_min":bounds, "C_min":None if c==1 else 1}
        AB = 0
        for face in faces:
            f = merge_integrand(W,c,face)
            if f == 0:
                continue
            if c != 1:
                # The C numerator is at most linear.  Integrate it by v=AB+(A+B)C.
                v = s.Symbol('v',positive=True)
                f = s.cancel(f.subs(C,(v-A*B)/(A+B))/(A+B))
                lower = A*B+A+B
                numerator, denominator = s.fraction(f)
                degree = s.degree(denominator,v)
                const = s.cancel(denominator/v**degree)
                assert not const.has(v)
                f = sum(a*lower**(i-degree+1)/(degree-i-1)/const
                        for (i,),a in s.Poly(numerator,v).terms())
            AB += (1 if face else -1)*f
        x,y = s.symbols('x y',positive=True)
        unit = s.factor(AB.subs({A:1/x,B:1/y},simultaneous=True)/(x*y)**2)
        data[label]['inverse_series_times'] = str(unit)
        print(label, unit, flush=True)
    (HERE/"fan_faces.json").write_text(json.dumps(data,indent=2)+"\n")


if __name__=="__main__":
    main()
