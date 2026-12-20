"""Direct electrical solve, line cuts and exact period tests. Python 3 standard library."""
from collections import Counter
from fractions import Fraction as F
from math import factorial as fac, prod
from itertools import permutations, product
from random import Random
from period import kernel, evaluate, moment, det, fan_moment, zero


def determinant(rows):
    rows = [list(map(F,row)) for row in rows]
    ans = F(1)
    for i in range(len(rows)):
        pivot = next((j for j in range(i,len(rows)) if rows[j][i]),None)
        if pivot is None:
            return F()
        if pivot != i:
            rows[i],rows[pivot] = rows[pivot],rows[i]
            ans = -ans
        x = rows[i][i]
        ans *= x
        for j in range(i+1,len(rows)):
            y = rows[j][i]/x
            if y:
                for k in range(i+1,len(rows)):
                    rows[j][k] -= y*rows[i][k]
    return ans


def linear(A, v):
    rows = [list(map(F,row))+[F(p)] for row,p in zip(A,v)]
    for i in range(len(A)):
        a = rows[i][i]
        rows[i] = [x/a for x in rows[i]]
        for j in range(len(A)):
            if i != j:
                y = rows[j][i]
                rows[j] = [r-y*s for r,s in zip(rows[j],rows[i])]
    return [row[-1] for row in rows]


class Dual:
    """Forward differentiation, including variation in the scale."""
    def __init__(self, x, grad):
        self.x, self.g = F(x), tuple(map(F,grad))
    def other(self, y):
        return y if isinstance(y, Dual) else Dual(y,[0]*len(self.g))
    def __add__(self, y):
        y = self.other(y)
        return Dual(self.x+y.x,[a+b for a,b in zip(self.g,y.g)])
    __radd__ = __add__
    def __neg__(self):
        return Dual(-self.x,[-a for a in self.g])
    def __sub__(self, y):
        return self+(-y)
    def __rsub__(self, y):
        return y+(-self)
    def __mul__(self, y):
        y = self.other(y)
        return Dual(self.x*y.x,[a*y.x+b*self.x for a,b in zip(self.g,y.g)])
    __rmul__ = __mul__
    def __truediv__(self, y):
        y = self.other(y)
        return Dual(self.x/y.x,[(a*y.x-b*self.x)/y.x**2 for a,b in zip(self.g,y.g)])


def one_graph(lengths, seed):
    rng = Random(seed)
    n = sum(lengths)
    size = 2*n+1
    # Interior rational cell. The first variable is the common scale.
    base = [rng.randrange(1,10) for _ in range(n+1)]
    vals = [F(11,7)] + [F(x,sum(base)) for x in base[1:]]
    u = 1
    for m in lengths:
        b = [base[u+j]*(10*j+rng.randrange(1,10)) for j in range(m)]
        vals += [F(x,sum(b)+rng.randrange(1,100)) for x in b]
        u += m
    z = [Dual(x,[int(i==j) for i in range(size)]) for j,x in enumerate(vals)]
    tau, a, b = z[0],z[1:n+1],z[1+n:]
    a0 = 1-sum(a)
    tip = [(F(i+1), F((i+2)**3)) for i in range(len(lengths))]
    base_mom = (F(2),F(-17))
    P = list(base_mom)
    h = 0
    for i,m in enumerate(lengths):
        for d in range(2):
            P[d] += (1-sum(b[h:h+m])).x*tip[i][d]
        h += m
    # Independently supply loads on the tip and at the central vertex.
    loads = [base_mom]+[(F(),F())]*n
    edges = [(-1,0,tau/a0)]
    predicted = [[a0.x*p for p in P]]
    nums, centers = [], []
    h = 0
    for i,m in enumerate(lengths):
        loads[h+m] = tip[i]
        x = 1-sum(b[h:h+m])
        centers.append(x.x)
        for j in range(h,h+m):
            A = sum(a[j:h+m])
            B = 1-sum(b[j:h+m])
            nu = a[j]*B + b[j]*A
            t = tau*x/nu
            if j==h:
                u = tau*b[j]/nu
                parent = 0
            else:
                u = tau*x*(a[j-1]*b[j]-a[j]*b[j-1])/(nu*prev)
                parent = j
            prev = nu
            nums.append(nu.x)
            edges.extend([(-1,j+1,t),(parent,j+1,u)])
            predicted.extend([[a[j].x*p+b[j].x*q for p,q in zip(P,tip[i])],
                              [-A.x*p+B.x*q for p,q in zip(P,tip[i])]])
        h += m
    t = [t.x for _,_,t in edges]
    assert min(t)>0
    incidence = [[int(k==j)-int(k==i) for k in range(n+1)] for i,j,_ in edges]
    def kirchhoff(t):
        return [[sum(F(row[j]*row[k],l) for row,l in zip(incidence,t))
                 for j in range(n+1)] for k in range(n+1)]
    L = kirchhoff(t)
    U = prod(t)*determinant(L)
    assert U == t[0]*prod(t[1::2])/(tau.x*prod(centers))
    jac = abs(determinant([v.g for _,_,v in edges]))
    assert jac == U**2/prod(nums)
    solutions = [linear(L,v) for v in zip(*loads)]
    q = [[sum(h*y for h,y in zip(row,sol))/l for sol in solutions]
         for row,l in zip(incidence,t)]
    assert q==predicted
    # Construct the whole exterior top determinant for each cut, not a quotient of U.
    expected = prod(nums)*prod(det(P,p)**m for p,m in zip(tip,lengths))/t[0]
    assert expected
    check, parts = F(), []
    for c in range(size):
        mat = []
        for j,row in enumerate(incidence):
            factors = ((1,0),(0,1)) if c==j else (q[j],)
            mat.extend([[x*y for x in row for y in f] for f in factors])
        cut = (-1)**c*determinant(mat)
        assert cut == t[c]*expected
        # U is multilinear, so a finite difference gives its exact derivative.
        newer = list(t)
        newer[c] += 1
        derivative = prod(newer)*determinant(kirchhoff(newer))-U
        parts.append(t[c]*derivative/U)
        check += jac*cut*derivative/(n*U**3)
    assert sum(parts)==n and all(0<=x<=1 for x in parts)
    assert check == a0.x/tau.x*prod(det(P,p)**m for p,m in zip(tip,lengths))
    return size


def ordered_path_test(lengths, exponent, jets):
    """Independent two-simplex integral for the whole path, no central variables."""
    p, q = (3,1),(-2,4)
    left, right = lengths
    assert len(jets)==left+right+1
    arms = (jets[1:left+1],jets[left+1:]) if left else (jets[1:],)
    x = evaluate(kernel(jets[0],arms,int(left==0)),(p,q))
    rows = jets[left:0:-1] + (jets[0],) + jets[left+1:]
    def aux(k, pq, coef):
        if k==len(rows):
            return fan_moment(pq)*coef
        a,b = rows[k]
        total = 0
        from math import comb
        for i,j in product(range(a+1),range(b+1)):
            scale = comb(a,i)*comb(b,j)*p[0]**i*p[1]**j*q[0]**(a-i)*q[1]**(b-j)
            total += aux(k+1, pq+((i+j,a+b-i-j),), coef*scale)
        return total
    assert x == (-1)**left*det(p,q)**exponent*aux(0,(),F(1))


def run():
    cases = [(1,), (2,), (1,1), (2,1), (1,1,1), (2,1,1),
             (1,1,1,1), (3,1,1), (2,2,1), (4,2), (2,2,1,1), (3,2,2)]
    count = sum(one_graph(a,s) for s in (12,55,173) for a in cases)
    print("Kirchhoff currents, U, Jacobian, exterior cuts, hat trace:",len(cases)*3,
          "points,",count,"signed line tests")
    pc = 0
    for n in range(1,7):
        for left in range(n):
            for d in [zero(n+1), ((1,0),)+zero(n-1)+((0,1),),
                      ((0,0),(2,0))+zero(n-1)]:
                ordered_path_test((left,n-left),n,d)
                pc += 1
    print("Two-simplex path vs independent arms (including derivatives):",pc)
    for a in cases:
        assert moment(0,tuple((0,zero(m)) for m in a)) == F(1,fac(sum(a)+1)*prod(fac(m)**2 for m in a))
    poly = kernel((0,0),(zero(1),)*3,0)
    assert len(poly)==36
    for p,q,r in permutations([(1,2),(2,0),(3,1),(2,-1),(0,1)],3):
        x,y,z = det(q,r),det(r,p),det(p,q)
        assert evaluate(poly,(p,q,r)) == F((x-y)*(y-z)*(z-x),144)
    # Polynomial coefficient test independent of the integration procedure.
    def bracket(i,j):
        return [(bump2(i,j),1),(bump2(j,i),-1)]
    def bump2(i,j):
        return tuple((int(k==i),int(k==j)) for k in range(3))
    x,y,z = bracket(1,2),bracket(2,0),bracket(0,1)
    def diff(u,v):
        return u+[(k,-c) for k,c in v]
    direct = Counter()
    for trip in product(diff(x,y),diff(y,z),diff(z,x)):
        u,v = zip(*trip)
        jets = tuple(tuple(map(sum,zip(*t))) for t in zip(*u))
        direct[jets] += F(prod(v),144)
    assert dict(poly) == {k:v for k,v in direct.items() if v}
    print("Quartic, three arms: 36 terms = (x-y)(y-z)(z-x)/144")
    assert evaluate(poly,((1,2),(2,0),(3,1)))==F(9,8)
    print("Ordered external momenta (1,2), (2,0), (3,1): 9/8")


if __name__=="__main__":
    run()
