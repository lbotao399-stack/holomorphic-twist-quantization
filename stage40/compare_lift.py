"""Compare the first derivative lift to the Ward source in connection jets."""
from check_open import tree, add, eps, q, h, ward, R, Counter, clean, product, mixed

def lift(b):
    result=Counter()
    # Units 1/(16 pi^2). w1=1/3 and w2=1/6. sym and the
    # two gaugino derivatives are unaveraged, with 1/2 in row().
    def index(i):
        return 'd' if i==b else 'e'
    def expand(i, word, z):
        # covariant differentiation of a Lie polynomial
        for pos,leaf in enumerate(word):
            yield z,word[:pos]+(leaf+index(i),)+word[pos+1:]
        yield z,(f'V{i}',)+word
        yield -z,word+(f'V{i}',)
    def derivative(i,p):
        return [pair for z,w in p for pair in expand(i,w,z)]
    def sym(i,j,p):
        return derivative(i,derivative(j,p))+derivative(j,derivative(i,p))
    def row(col,x,y,k):
        for w,c in col.items():
            for (u,wx),(v,wy) in product(x,y):
                z=()
                for t in w:
                    z+= {'X':wx,'Y':wy,'Z':(f'V{b}',)}.get(t,(t,))
                result[z]+=c*k*u*v
    f = [(1,('F',))]
    def lb(a): return [(1,(f'L{a}',))]
    for i,j,s in eps:
        for rot,a,r in [(('AXi','iBY'),2,1),(('AYi','iBX'),1,2)]:
            col = tree(rot,dict(X='X',Y='Y'))
            row(col,sym(b,i,f),lb(j),R(a*s,3))
            row(col,derivative(i,f),derivative(b,lb(j))+derivative(j,lb(b)),R(r*s,3))
            conn = tree(('AZU',)+tuple(t.replace('A','U') for t in rot),dict(X='X',Y='Y',Z='Z'))
            row(conn,derivative(i,f),lb(j),-2*s)
    return clean(result)

def reduce(p,b):
    out=Counter()
    # g is suppressed, restored by counting fields. Eliminate curl jets.
    for w,c in p.items():
        pieces=[]
        for t in w:
            if t in ('V1'+('d' if b==0 else 'e'), 'L1'+('d' if b==0 else 'e')):
                y=t[0]
                terms=[(1,(y+'0'+('e' if b==0 else 'd'),))]
                if y=='V':
                    terms += [(1,('F',)),(-1,('V0','V1')),(1,('V1','V0'))]
                else:
                    terms += [(-1,('V0','L1')),(1,('L1','V0')),(1,('V1','L0')),(-1,('L0','V1'))]
                pieces.append(terms)
            else:
                pieces.append([(1,(t,))])
        for terms in product(*pieces):
            z=()
            coeff=c
            for i,j in terms:
                z+=j
                coeff*=i
            out[z]+=coeff
    return clean(out)


def ghost(j,b):
    return add(*[(c,tree([t.replace('U','A').replace('X','B') for t in v],fields))
                 for c,v,fields in mixed(j,b)])

def covariant_cubic(b):
    # Replace the derivative by its connection in each quadratic term.
    # Subtract the rotation on B on the undifferentiated answer.
    out=Counter()
    for w,c in ghost(2,b).items():
        for i,t in enumerate(w):
            if t[-1] in ('d','e'):
                v='V'+str(b if t[-1]=='d' else 1-b)
                x=t[:-1]
                out[w[:i]+(v,x)+w[i+1:]]+=c
                out[w[:i]+(x,v)+w[i+1:]]-=c
    for w,c in ghost(2,None).items():
        i=w.index('B')
        out[w[:i]+('B',f'V{b}')+w[i+1:]]-=c
        out[w[:i]+(f'V{b}','B')+w[i+1:]]+=c
    return clean(out)

def transpose(p):
    # Change the root from A to B under the invariant pairing.
    out=Counter()
    for w,c in p.items():
        i=w.index('B')
        sign=(-1)**(sum(t.startswith('L') for t in w[:i])*sum(t.startswith('L') for t in w[i+1:]))
        out[w[i+1:]+('B',)+w[:i]]+=sign*c
    return clean(out)

def insert(t):
    # C_AUW T_UB f^W - C_BUW T_UA f^W, before f expansion.
    out=Counter()
    for w,c in t.items():
        out[w+('F',)]+=c
        out[('F',)+w]-=c
    return add((1,out),(-1,transpose(out)))

def check(b):
    raw=ghost(3,b)
    new=covariant_cubic(b)
    assert insert(raw)==ward(3,b,'A')
    assert not q(new) and not q(raw)
    change=h(add((1,new),(-1,raw)))
    assert change and add((1,raw),(1,q(change)))==new
    diff=reduce(add((1,q(lift(b))),(-1,ward(2,b,'A')),(-1,insert(raw))),b)
    assert diff==insert(q(change))
    assert diff and not q(diff)
    assert add((1,diff),(1,transpose(diff)))=={}
    assert all(sorted(t[0] for t in w)==list('BFLLV') and all(len(t)<=2 for t in w) for w in diff)
    assert q(h(diff))==diff
    assert not reduce(add((1,q(lift(b))),(-1,ward(2,b,'A')),(-1,insert(new))),b)
    # The same ghost counterterm changes the ff row by +insert(change).
    assert insert(change)==h(diff)
    print('PASS dotted',b,'residual words',len(diff),'correction words',len(h(diff)))
    return diff

if __name__=='__main__':
    for b in range(2):
        check(b)
