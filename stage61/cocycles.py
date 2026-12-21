"""Exact rational kernels, every pair, with a constructed primitive."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations, product
from product import Charge, Product, add, tidy, parity, plus, times


def gauge(n, rep):
    # Complexified sl_n matrix units and adjacent diagonal differences.
    # C is the commutator after stripping -ig. rho is minus the representation.
    off = [(i,j) for i in range(n) for j in range(n) if i != j]
    e = [{(i,j):1} for i,j in off]
    e.extend({(k,k):1,(k+1,k+1):-1} for k in range(n-1))
    C, rho = {}, {}
    for j,k in permutations(range(len(e)),2):
        z = defaultdict(int)
        for (p,q),v in e[j].items():
            for (u,w),s in e[k].items():
                if q == u:
                    z[p,w] += v*s
                if p == w:
                    z[u,q] -= v*s
        co = [z[p,q] for p,q in off]+[sum(z[p,p] for p in range(r+1)) for r in range(n-1)]
        for i,d in enumerate(co):
            if d:
                C[i,j,k] = d
        for p,q in product(range(n),repeat=2):
            assert z[p,q] == sum(d*t.get((p,q),0) for d,t in zip(co,e))
    for i,gen in enumerate(e):
        for (p,q),v in gen.items():
            rho[i,p,q] = -v
            if rep == 'two':
                rho[i,p+n,q+n] = -v
            else:
                assert rep == 'dual'
                rho[i,q+n,p+n] = v
    return Charge(C,rho,{}),len(e),2*n


def adjoint(matter=True, trace=False):
    # Pauli matrices divided by sqrt(2). Remove the common g sqrt(2).
    C = {(i,j,k):(j-i)*(k-i)*(k-j)//2 for i,j,k in permutations(range(3))}
    rho = {(i,j,k):-C[j,i,k] for i,j,k in C} if matter else {}
    W = {}
    if trace:
        # g=4/5, ybar=7/10, Wbar=(ybar/3) tr(phibar**3).
        W = {(3,3,3):F(7,48)}
        W.update({(i,i,3):F(7,16) for i in range(3)})
    return Charge(C,rho,W), 3+int(trace), (3+int(trace))*int(matter)


def kernel(q, dg, dr, pq):
    # Sparse column elimination, retaining the exact column operations.
    p,r = pq
    letters = [(x,i) for x,d in (('b',dg),('beta',dr),('c',dg),('gamma',dr))
               for i in range(d)]
    words = defaultdict(int)
    for x,y in product(letters,repeat=2):
        for j,k in product(range(p+1),range(r+1)):
            w = (x+(j,k),y+(p-j,r-k))
            if w[0] <= w[1]:
                add(words,w,1)
    pivots, cycles = {}, []
    for w in sorted(words):
        source = {w:F(1)}
        img = q.act(0,w)
        while img:
            key = min(img)
            if key not in pivots:
                pivots[key] = img,source
                break
            column,old = pivots[key]
            c = -F(img[key])/column[key]
            img = plus((1,img),(c,column))
            source = plus((1,source),(c,old))
        if not img:
            assert source and not q.linear(0,source)
            assert len({parity(word) for word in source}) == 1
            cycles.append(source)
    assert len(words) == len(pivots)+len(cycles)
    return (len(words),len(pivots),len(cycles)), cycles


def run(name,model,jets):
    q,dg,dr = model
    h = Product(q)
    cycles = []
    for pq in jets:
        data, entries = kernel(q,dg,dr,pq)
        print(name,pq,'dimension rank nullity',*data,flush=True)
        cycles.extend(entries)
    one = [q.linear(1,x) for x in cycles]
    seen, nz, marked, both = 0,0,0,0
    witness = False
    for i,j in combinations_with_replacement(range(len(cycles)),2):
        a, b = cycles[i], cycles[j]
        cross = plus((1,q.linear(1,times(a,b))), (-1,times(one[i],b)),
                     (-(-1)**parity(next(iter(a))),times(a,one[j])))
        primitive = h.linear(a,b)
        derivative = q.linear(0,primitive)
        assert not plus((1,cross),(1,derivative)), (name,i,j)
        if cross and not witness:
            w = min(cross)
            print('first nonzero',i,j,'monomial',w,'coefficients',cross[w],derivative[w],flush=True)
            witness = True
        # Independent order of the mark, including self-pairs.
        reverse = h.linear(b,a)
        delta = q.linear(0,reverse)
        sign = (-1)**(parity(next(iter(a)))*parity(next(iter(b))))
        assert not plus((sign,cross),(1,delta)), (name,i,j,'reverse')
        both += (primitive != plus((sign,reverse)))
        nz += bool(cross)
        marked += bool(primitive)
        seen += 1
    assert nz and seen == len(cycles)*(len(cycles)+1)//2
    print(name,'unordered incl diagonal',seen,'cross nonzero',nz,'marked nonzero',marked,
          'asymmetric primitives',both,'failed 0 skipped 0',flush=True)


if __name__ == '__main__':
    j = [(0,0),(1,0),(1,1)]
    run('su2 pure', adjoint(False),j)
    run('su2 adjoint', adjoint(),j[:2])
    run('su2 2+2',gauge(2,'two'),j[:1])
    run('gl2 adjoint cubic',adjoint(trace=True),j[:1])
    run('su3 3+dual',gauge(3,'dual'),j[:1])
