"""Chain identity before taking cohomology. Exact dropped-term and sign controls."""
from itertools import product, permutations
from collections import Counter
from fractions import Fraction as F
from product import Product, Charge, derivative, M, ODD, plus, times, permutation_sign
from cocycles import adjoint, gauge
from check_charge import b,c,beta,gamma,torus,abelian


def generators(q, L):
    tested, nonzero = 0, 0
    h = Product(q)
    for x,y in product(L, repeat=2):
        vr = h.vertex(x,y)
        k,m = M[y[0]]
        dual = (k,y[1],0,0)
        row = derivative(q.act(0,(x,)),dual,'right')
        assert not plus((1,vr),((-1)**(x[0] in ODD)*(-m),row))
        contraction = {}
        for u in L:
            z,sign = M[u[0]]
            v = (z,u[1],0,0)
            left = derivative(q.act(0,(x,)),u,'right')
            right = derivative(q.act(0,(y,)),v,'left')
            contraction = plus((1,contraction),(sign,times(left,right)))
        assert not plus((1,q.linear(0,vr)),(1,contraction))
        tested += 1
        nonzero += bool(contraction)
    return tested, nonzero


def check(name, q, L, rows):
    h = Product(q)
    t,z = generators(q,L)
    count = Counter()
    wrong = Product(q,shift=False)
    for a,d in rows:
        terms, rem = h.ward(a,d)
        assert not rem, (name,a,d,rem)
        count['words'] += 1
        for j,(_,result) in enumerate(terms):
            if result:
                count[j] += 1
        if all(p for _,p in terms):
            count['all'] += 1
        if any(sum(x[2:]) for x in a+d) and count['bad'] < 5:
            r = wrong.ward(a,d)[1]
            if r:
                count['bad'] += 1
                if count['bad']==1:
                    w = min(r)
                    print('no A shift',a,d,w,r[w])
    print(name,'generator pairs',t,'nonzero contractions',z,'words',count['words'],
          'four supports',*[count[i] for i in range(4)],'all four',count['all'],
          'no A shift failures (stop at 5)',count['bad'],flush=True)
    assert all(count[i] for i in range(4)) and count['all'] and count['bad']


def positional():
    q = adjoint()[0]
    base = (b(0),c(0),beta(1))
    expected = q.act(1,base)
    assert expected[(beta(1),c(2,0,1),c(2,1))] == 1
    tests = 0
    for n in range(3):
        for order in permutations(range(3)):
            a = tuple(base[k] for k in order)
            assert not plus((1,q.act(n,a)),(-permutation_sign(base,order),q.act(n,base)))
            tests += 1
    # Duplicate odd arguments kill the whole word, including cross terms.
    for i in (1,2):
        for n in range(4):
            assert not q.act(n,base+(base[i],))
    print('mixed c beta input permutations',tests,'duplicate odd tests 8',
          'b0 c0 beta1 -> beta1 d2c2 d1c2',expected[(beta(1),c(2,0,1),c(2,1))])


def inputs(L):
    for i,j in product(range(len(L)),repeat=2):
        x,y = L[i],L[j]
        yield (x,),(y,)
        yield (x,L[(i+2*j+1)%len(L)]),(y,L[(i+3*j+2)%len(L)])
    for i in range(18):
        x,y = L[i%len(L)],L[(3*i+5)%len(L)]
        yield (x[:2]+(i%2,1),L[(i+4)%len(L)]),(y[:2]+(1,0),)
    yield (b(0,1,0),c(0,0,1),beta(0)),(beta(1,0,1),gamma(1))
    yield (beta(0,0,1),gamma(0),beta(1)),(b(0),beta(0,1,0))


def letters(dg,dr):
    return [f(i) for f,d in ((b,dg),(c,dg),(beta,dr),(gamma,dr)) for i in range(d)]


def main():
    positional()
    for name, data in (('adjoint',adjoint()),('cubic',adjoint(trace=True)),
                       ('doublets',gauge(2,'two'))):
        q,dg,dr = data
        L = letters(dg,dr)
        check(name,q,L,inputs(L))
    q=abelian((1,-1,0),{(2,):F(4,7),(0,1):2,(0,1,2,2):3,(0,0,1,1,2):5})
    L=letters(1,3)
    check('linear mass quartic quintic',q,L,inputs(L))
    q=torus(3)
    a=(beta(0,1,1),b(1,1),beta(3))
    d=(beta(1,2),gamma(2))
    t,r=Product(q).ward(a,d)
    assert not r and all(p for s,p in t)
    print('quintic five letters five input derivatives',*[len(p) for s,p in t])


if __name__=='__main__':
    main()
