"""Exact coefficient, statistics and composition checks. Run in this directory."""
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, factorial as fac
from charge import Charge, physical_row


def beta(i,a=0,b=0):
    return 'beta',i,a,b


def c(i,a=0,b=0):
    return 'c',i,a,b


def b(i,a=0,k=0):
    return 'b',i,a,k


def gamma(i,a=0,b=0):
    return 'gamma',i,a,b


def abelian(charges, potential):
    return Charge({},{(0,i,i):q for i,q in enumerate(charges)},potential)


def torus(r):
    # 0 = neutral, 1...r = independent charges, r+1 = their negative sum,
    # r+2 = its conjugate, and r+3...2r+2 = conjugates of 1...r.
    rho = {}
    for i in range(1,r+1):
        rho[i,i,i] = 1
        rho[i,r+1,r+1] = -1
        rho[i,r+2,r+2] = 1
        rho[i,r+2+i,r+2+i] = -1
    return Charge({},rho,{tuple(range(r+2)):1})


def torus_example(r,n):
    word = tuple(beta(i) for i in range(r+1)) + (b(1),)*(n-r) + (gamma(r+2),)
    target = (c(1,0,n-r+1),)+tuple(c(i,0,1) for i in range(2,r+1))
    target += (gamma(r+1,n),gamma(r+2))
    return word,target


def closed_form(r,n):
    return F((-1)**(n+1)*fac(n-r)*fac(r-1)*(comb(n+1,r)-1),fac(n+1)*fac(n)*fac(n-r+1))


def check_torus():
    for r in (2,3,4):
        t = torus(r)
        for n in range(r, min(5,r+2)+1):
            word,out = torus_example(r,n)
            all_rows = t.act(n,word)
            first = t.act(n,word,r).get(out,0)
            more = t.act(n,word,r+1).get(out,0)
            assert all_rows[out] == first+more == closed_form(r,n)
            assert first==F((-1)**(n+1)*fac(n-r),fac(n+1)*fac(n-r+1)**2)
            assert bool(more)==(r<n)
            print("torus rank",r,"n",n,"coefficient",all_rows[out],
                  "arms",first,more,"support",len(all_rows))
        if r==2:
            # Two beta slots already see the quartic on an open word.
            assert t.act(1,(beta(0),beta(1))) != {}
    for r in range(2,26):
        for n in range(r,41):
            m = n-r+1
            total = sum(F(fac(n-j),fac(m-j)) for j in range(m))
            total *= F((-1)**(n+1)*fac(n-r),fac(n+1)*fac(n)*fac(m))
            assert total == closed_form(r,n) != 0
    print("finite-binomial identity: 2 <= r <= 25, r <= n <= 40")


def check_quartic():
    word = (beta(0,1),beta(1,0,1),beta(2),beta(3))
    q = (1,2,-1,-2)
    T = abelian(q,{(0,1,2,3):1})
    final = (c(0,0,1),c(0,0,3),c(0,4))
    assert T.act(3,word) == T.act(3,word,3)
    assert len(T.act(3,word))==8
    assert T.act(3,word)[final]==F(-1,864)
    assert not T.act(3,tuple(beta(i) for i in range(4)))
    assert not T.act(3,(beta(0,1),beta(1),beta(2),beta(3)))
    print("quartic, two derivatives:", sorted(str(x) for x in T.act(3,word).values()))
    for charges in ((1,2,-1,-2),(1,1,1,-3),(1,1,-2),(1,2,3,-6)):
        U = abelian(charges,{})
        row = U.square(1,(b(0),))[1]
        anomaly = sum(x**3 for x in charges)
        assert row==({(c(0,0,1),c(0,1)):F(anomaly)} if anomaly else {})
        print("U(1) cubic trace", charges, "Q^2 on b:",anomaly)
    # Neutral words. Test a five-letter example covering all three arms,
    # both orders of the mixed gauge/W compositions and repeated exposures.
    word += (b(0),)
    for n in range(4):
        terms,res = T.square(n,word)
        assert not res
        print("quartic gauge invariant, Q^2 order",n, "supports",list(map(len,terms)))
    out = (beta(2),c(0,0,1),c(0,0,3),c(0,4),gamma(2))
    row = [t[out] for t in terms]
    assert row == [F(-37,1440),F(-91,1440),F(3,40),F(1,72)]
    assert sum(row)==0 and all(row)
    print("quartic order-three composition witness:", [str(x) for x in row])


def check_nonabelian():
    C = {(i,j,k):(j-i)*(k-i)*(k-j)//2 for i,j,k in permutations(range(3))}
    rho = {(i,j,k):-C[j,i,k] for i,j,k in C}
    # SU(2) adjoint, sum over every ordered pair of scalar components.
    quartic = {(i,i,j,j):1 for i,j in product(range(3),repeat=2)}
    T = Charge(C,rho,quartic)
    word = (beta(0,1),beta(0),beta(2),b(0))
    for n in range(4):
        terms,res=T.square(n,word)
        assert not res
        print("SU(2) quartic open word, Q^2 order",n,"supports",list(map(len,terms)))
    out = (c(0,0,1),c(2,0,2),c(2,4),gamma(2))
    assert [t[out] for t in terms]==[F(-29,360), F(1,40), F(-1,72), F(5,72)]
    # W = gamma_3 sum_i gamma_i^2 / 2 with a neutral field.
    cubic = {(i,i,3):F(1,2) for i in range(3)}
    A,B = [Charge(C,rho,cubic,mode) for mode in (False,True)]
    words = [(beta(3),beta(0,1),b(1),b(2,0,1)),
             (beta(3,0,1),beta(0),beta(1),b(2)),
             (gamma(0,0,1),beta(1,1),c(2,1),b(0)),
             (beta(1,1),b(1,0,1),b(0),b(2))]
    found = set()
    for w in words:
        for n in range(4):
            x = A.act(n,w)
            assert x == B.act(n,w)
            if any(A.act(n,w,r) for r in range(3)):
                found.add(n)
    assert found==set(range(4))
    print("cubic via independent chain and potential contractions: 16 rows, W visible at orders 0..3")
    assert not T.act(0,(c(0,1),c(0,1)))  # equal odd factors
    assert not T.act(3,word[:3])  # order bound


def check_quintic():
    T = abelian((1,2,-1,-2,0),{(0,1,2,3,4):1})
    w = (beta(0,1),beta(1,0,1),beta(2,2),beta(3),beta(4))
    target = (c(0,0,1),c(0,0,2),c(0,1,2),c(0,6))
    row = T.act(4,w)
    assert row==T.act(4,w,4)
    assert len(row)==69 and row[target]==F(1,21600)
    print("quintic U(1), four arms: support",len(row),"coefficient",row[target])


def check_basis():
    from sympy import I,sqrt,pi,symbols,simplify
    g,y = symbols('g y')
    t=Charge({},{(0,0,0):I*g,(0,1,1):-I*g},{})
    row=physical_row(t,1,(gamma(0),beta(0)))
    assert row=={(c(0,0,1),c(0,1)):-sqrt(2)*I*g**2/(32*pi**2)}
    t=Charge({},{(0,i,i):I*g*q for i,q in enumerate((1,2,-1,-2))},{(0,1,2,3):y})
    row=physical_row(t,3,(beta(0,1),beta(1,0,1),beta(2),beta(3)))
    coeff=row[c(0,0,1),c(0,0,3),c(0,4)]*(-2)**3
    assert simplify(coeff+I*y*g**3/(27*(32*pi**2)**3))==0
    print("physical basis: Konishi and quartic signs checked")


if __name__=='__main__':
    check_torus()
    check_quartic()
    check_nonabelian()
    check_quintic()
    check_basis()
