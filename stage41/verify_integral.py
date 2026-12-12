"""Rational projective Jacobian, stationarity, every cut and the external hat term."""
from itertools import combinations
from math import factorial
from sympy import (Matrix, Rational, diag, zeros, symbols, diff, log, pi,
                   gamma, expand_func, simplify, eye)


def pole_insertion():
    s, h = symbols("s h")
    p, other = symbols("p other", positive=True)
    # s = epsilon. h = external hat momentum squared divided by p^2.
    def beta(a,b):
        return gamma(a)*gamma(b)/gamma(a+b)
    scalar = beta(2-s,1-s)-h*beta(1-s,2-s)
    vector = -beta(2-s,2-s)+h*beta(1-s,3-s)
    assert simplify(scalar-(1-h)*beta(1-s,1-s)/2)==0
    pref = gamma(1+s)/(4*pi)**(2-s)
    assert (pref*scalar).subs({s:0,h:0})==1/(32*pi**2)
    assert (pref*vector).subs({s:0,h:0})==-1/(96*pi**2)
    delta = (pref*scalar*(p**(-s)-other**(-s))).subs(h,0)
    assert simplify(diff(delta,s).subs(s,0)-log(other/p)/(32*pi**2))==0
    print("Squared matter line: two residues and finite momentum difference OK")


def jacobian(n):
    # Independent simplex coordinates and a free projective scale.
    x = symbols("x1:" + str(n+1))
    y = symbols("y0:" + str(n))
    tau = symbols("tau")
    alpha = (1-sum(x),)+x
    beta = y+(1-sum(y),)
    a = [sum(alpha[j:]) for j in range(n+2)]
    b = [sum(beta[:j]) for j in range(n+2)]
    nu = [a[j]*b[j+1]-a[j+1]*b[j] for j in range(n+1)]
    t = [tau/h for h in nu]
    u = [tau*(alpha[j-1]*beta[j]-alpha[j]*beta[j-1])/(nu[j-1]*nu[j])
         for j in range(1, n+1)]
    # Differentiate the explicit inverse, independent of the block proof.
    variables = (tau,)+x+y
    param = Matrix(t+u)
    derivative = param.jacobian(variables)
    for seed in (1, 3):
        v = [((n+1-j)**2 + seed) for j in range(n+1)]
        w = [(j+1+seed) for j in range(n+1)]
        sub = {tau: Rational(7+seed, 5)}
        sub.update({x[j-1]: Rational(v[j],sum(v)) for j in range(1,n+1)})
        sub.update({y[j]: Rational(w[j],sum(w)) for j in range(n)})
        z = list(param.xreplace(sub))
        T = sub[tau]
        jac = abs(derivative.xreplace(sub).det())
        prodnu = (Matrix.diag(*nu).xreplace(sub)).det()
        assert jac == T**(2*n)/prodnu**3
        assert min(z)>0
        # Write edge currents as offset + cycle currents. Two physical directions
        # and two independent formal external hat components.
        p = Matrix([[2, 3, 1, 7], [-5, 4, -1, 2]])
        offset = zeros(2*n+1,4)
        offset[0,:],offset[n,:] = p[0,:],p[1,:]
        cycle = zeros(2*n+1,n)
        for j in range(n):
            cycle[j,j]=1
            cycle[j+1,j]=-1
            cycle[n+1+j,j]=1
        A = cycle.T*diag(*z)*cycle
        inv = A.inv()
        U = A.det()
        assert U == T**n/prodnu
        assert U**(-2)*jac*prodnu/T == 1/T
        q = offset-cycle*inv*cycle.T*diag(*z)*offset
        assert q[:n+1,:] == Matrix.hstack(Matrix(alpha), Matrix(beta)).xreplace(sub)*p
        assert q[n+1:,:] == Matrix.hstack(-Matrix(a[1:-1]),Matrix(b[1:-1])).xreplace(sub)*p
        order = [0]+[item for j in range(1,n+1) for item in (j,n+j)]
        ends = [(-1,j) for j in range(n+1)]+[(j-1,j) for j in range(1,n+1)]
        # The rows are the vertex one-forms in unreduced component order.
        def diff(j):
            i,k = ends[j]
            rows = zeros(2,2*n+2)
            rows[:,2*k:2*k+2]=eye(2)
            if i>=0:
                rows[:,2*i:2*i+2]=-eye(2)
            return rows
        ordinary = [q[j,:2]*diff(j) for j in range(2*n+1)]
        assert Matrix.vstack(*ordinary).rank()==2*n+1
        weight = hat = wrong = 0
        delta = sum(z[j]*q[j,:].dot(q[j,:]) for j in order)
        for pos,j in enumerate(order):
            top = Matrix.vstack(*(diff(k) if k==j else ordinary[k] for k in order)).det()
            stripped = (-1)**pos*top/(prodnu*p[:,:2].det()**n/T)
            assert stripped==z[j]
            slope = (cycle[j,:]*inv*cycle[j,:].T)[0]
            # Finite differences of the determinant are exact (rank-one update).
            assert (A+cycle[j,:].T*cycle[j,:]).det()-U==U*slope
            assert 0 < stripped*slope < 1
            weight += stripped*slope
            wrong += (-1)**pos*stripped*slope
            hat += stripped*q[j,2:].dot(q[j,2:])
        assert weight==n and wrong != n
        assert 0 < hat < delta
        assert 1-hat/delta == sum(z[j]*q[j,:2].dot(q[j,:2]) for j in order)/delta
    print(f"n={n}  cuts={2*n+1}  Jacobian, currents, top forms, hat shift, Euler sum, sign control OK"
          f"  volume={Rational(1,factorial(n)**2*factorial(n+1))}")


def topology(n):
    """Enumerate simple saturated rooted graphs including subcubic vertices.
    Compute all determinants for all placements of the remaining external legs.
    """
    v=n+1
    edges=list(combinations(range(-1,v),2))
    count=good=0
    for subset in combinations(edges,2*n+1):
        deg=[sum(i in e for e in subset) for i in range(v)]
        if max(deg)>3 or min(deg)<1:
            continue
        B=zeros(len(subset),v)
        for j,(x,y) in enumerate(subset):
            if x>=0:
                B[j,x]=-1
            B[j,y]=1
        Y=diag(*(Rational(1,j+2) for j in range(len(subset))))
        M=B.T*Y*B
        if M.det()==0:
            continue
        leaves=[i for i,d in enumerate(deg) for _ in range(3-d)]
        # With fewer than two outputs all holomorphic currents have rank <=1.
        for k in range(len(leaves)+1):
            for slots in combinations(range(len(leaves)),k):
                count+=1
                rhs=zeros(v,2)
                for j,h in enumerate(slots):
                    rhs[leaves[h],j]+=1
                q=Y*B*M.inv()*rhs
                def rows(j):
                    return Matrix([[x for b in B[j,:] for x in (b,0)],
                                   [x for b in B[j,:] for x in (0,b)]])
                ordinary=[q[j,:]*rows(j) for j in range(len(subset))]
                nonzero=[bool(Matrix.vstack(*(rows(j) if c==j else ordinary[j]
                                               for j in range(len(subset)))).det())
                         for c in range(len(subset))]
                path = all((-1,j) in subset for j in range(v)) and k==2
                seen={0}
                for _ in range(v):
                    seen.update(y for x,y in subset if x in seen)
                    seen.update(x for x,y in subset if y in seen and x>=0)
                path &= len(seen)==v
                assert all(x==path for x in nonzero)
                good+=int(path)
    assert good==factorial(v)//2
    print(f"n={n}  labelled graph/output tests={count}  surviving paths={good}")


if __name__ == "__main__":
    pole_insertion()
    s=symbols("s")
    assert simplify(expand_func(gamma(1+s))-s*gamma(s))==0
    for n in range(1,6):
        jacobian(n)
    for n in range(1,4):
        topology(n)
