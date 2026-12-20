"""All k. Polynomial identities in the power, with no generic-rank specialization."""
import sympy as sp
from pages import basis,hd,pull,linear,lift,target
k=sp.Symbol("k")

def strip(w):
    return tuple(x for x in w if x!=("F",0,0))
def compress(T):
    out={strip(key):v for key,v in T.items()}
    assert len(out)==len(T)
    return out
def count(w):
    return sum(z[0]!="H" for z in w)
def col(w,t):
    return compress(hd({tuple(sorted(w+(("F",0,0),)*(t-count(w)))):1}))

def solve(D,q):
    reduced,piv=D.row_join(q).rref()
    assert not piv or piv[-1]<D.cols
    x=sp.zeros(D.cols,1)
    for j,i in enumerate(piv):x[i]=sp.factor(reduced[j,-1])
    assert (D*x-q).applyfunc(sp.expand).is_zero_matrix
    return x

def display(z):
    return " ".join("".join(map(str,u)) for u in z)

def calculation():
    # A term in degree three has total derivative labels 6. There can be
    # at most 4 positive scalar jets and one n, so t=6 suffices.
    src=[strip(w) for w in basis(6,3)]
    assert len(set(src))==len(src)==86 and max(map(count,src))<=5
    # The differential is first order in undifferentiated scalar factors.
    cols=[]
    for w in src:
        a=col(w,6)
        b=col(w,7)
        cols.append({z:a.get(z,0)+(k-6)*(b.get(z,0)-a.get(z,0)) for z in a.keys()|b.keys()})
    # s1 has order at most two in input slots. The field-dependent k terms
    # of the lifted representative use at least one selected slot themselves.
    # This bounds the compressed answer by a polynomial of degree at most two.
    p=[compress(pull(linear(1,lift(j)))) for j in range(3)]
    V={u:sp.expand(p[0].get(u,0)+k*(p[1].get(u,0)-p[0].get(u,0))
           +k*(k-1)*(p[2].get(u,0)-2*p[1].get(u,0)+p[0].get(u,0))/2)
       for u in set().union(*map(set,p))}
    T=compress(target(0))
    dest=sorted(set().union(set(V),set(T),*(set(w) for w in cols)))
    D=sp.Matrix([[col.get(z,0) for col in cols] for z in dest])
    t=sp.Matrix([T.get(z,0) for z in dest])
    v=sp.Matrix([V.get(z,0) for z in dest])
    # Construct a degree-one functional killing every column for every k.
    Z=sp.zeros(D.cols,D.rows)
    d0=D.subs(k,0).T
    d1=D.diff(k).T
    assert (D-d0.T-k*d1.T).applyfunc(sp.expand).is_zero_matrix
    mat=d0.row_join(Z).col_join(d1.row_join(d0)).col_join(Z.row_join(d1))
    zero=sp.zeros(1,D.rows)
    mat=mat.col_join(t.T.row_join(zero)).col_join(zero.row_join(t.T))
    rhs=sp.zeros(mat.rows,1)
    rhs[-1,0]=1
    x=solve(mat,rhs)
    f=x[:D.rows,:].T+k*x[D.rows:,:].T
    assert (f*D).applyfunc(sp.expand).is_zero_matrix
    assert (f*t)[0]==k
    value=sp.cancel((f*v)[0]/k)
    assert sp.expand(value-(k-7)/8)==0
    # A right-hand certificate for every coefficient of the difference.
    a=solve(D,v-t*value)
    for w,z in zip(src,a):
        assert sp.Poly(z,k).degree()<=3
        assert all(z.subs(k,i)==0 for i in range(count(w)))
    assert (D*a+t*value-v).applyfunc(sp.expand).is_zero_matrix
    print("matrix",D.shape,"k polynomial, normalized target evaluated by functional",k)
    print("exact quotient coefficient at positive integer k",value)
    print("functional (unlisted entries zero)")
    for w,y in zip(dest,f):
        if y:print(display(w),"=",y)
    print("primitive of discrepancy (unlisted entries zero)")
    for w,y in zip(src,a):
        if y:print(display(w),"=",y)
    print("all polynomial identities passed, including low-power divisibility")
if __name__=="__main__":calculation()
