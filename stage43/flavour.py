"""Full formal orbit test on marginal potential coefficients through any finite order.

Use SymPy exact matrices. Supply the infinitesimal representation on the
coefficient space. Columns act on the left. A failed test returns a separating
functional in the stacked jet space. A fresh solve at the next precision may
change lower generators in the stabilizer.
"""
import sympy as sp


def generated_operator(generator,vector,order):
    """Coefficient of X(h) vector(h). X has no constant term."""
    z=sp.zeros(vector[0].rows,1)
    return [sum((generator[k-1]*vector[d-k] for k in range(1,d+1)),z)
            for d in range(order+1)]


def exponential_action(generator,vector):
    n=len(vector)-1
    out=vector[:]
    v=vector
    for j in range(1,n+1):
        v=generated_operator(generator,v,n)
        v=[x/j for x in v]
        out=[a+b for a,b in zip(out,v)]
    return out


def match(A,B,maps):
    """A and B are lists of coefficient columns, starting at power zero."""
    if not A or len(A)!=len(B) or A[0]!=B[0]:
        raise ValueError("use equal order and a common tree tensor")
    dim=A[0].rows
    n=len(A)-1
    current=A[:]
    transformations=[]
    for degree in range(1,n+1):
        columns=[]
        for k in range(1,degree+1):
            for T in maps:
                columns.append(sp.Matrix.vstack(*[
                    (T*current[j-k] if j>=k else sp.zeros(dim,1))
                    for j in range(1,degree+1)]))
        M=sp.Matrix.hstack(*columns) if columns else sp.zeros(degree*dim,0)
        residual=sp.Matrix.vstack(*(B[j]-current[j] for j in range(1,degree+1)))
        if M.row_join(residual).rank()>M.rank():
            y=next(u for u in M.T.nullspace() if (u.T*residual)[0])
            assert y.T*M==sp.zeros(1,M.cols)
            return {'ok':False,'degree':degree,'annihilator':y,
                    'pairing':(y.T*residual)[0],'current':current,'factors':transformations}
        if residual.is_zero_matrix:
            continue
        values,params=M.gauss_jordan_solve(residual)
        values=values.subs({p:0 for p in params})
        X=[sp.zeros(dim) for _ in range(n)]
        for k in range(degree):
            for j,T in enumerate(maps):
                X[k]+=values[k*len(maps)+j]*T
        current=exponential_action(X,current)
        assert current[:degree+1]==B[:degree+1]
        transformations.append(X)
    assert current==B
    return {'ok':True,'degree':n,'current':current,'factors':transformations}


def cubics(variables,matrices):
    """Linear action gamma -> gamma m on degree-three scalar monomials."""
    from itertools import combinations_with_replacement
    monomials=[sp.prod(z) for z in combinations_with_replacement(variables,3)]
    def column(poly):
        p=sp.Poly(poly,*variables)
        if not p.is_zero and (not p.is_homogeneous or p.total_degree()!=3):
            raise ValueError("expected a homogeneous cubic")
        return sp.Matrix([p.coeff_monomial(m) for m in monomials])
    maps=[]
    for m in matrices:
        v=sp.Matrix([variables])*m
        cols=[column(sum(v[j]*sp.diff(t,z) for j,z in enumerate(variables))) for t in monomials]
        maps.append(sp.Matrix.hstack(*cols))
    return monomials,column,maps
