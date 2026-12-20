"""Physical ABJM trace columns from the degree-three odd derivative."""
from fractions import Fraction
from itertools import permutations,product
from functools import lru_cache
from jets import X,P,slot,term,Quiver,add,jet,sort_sign,differentiate

def odd_sign(xs): return (-1)**sum(y>x for i,x in enumerate(xs) for y in xs[:i])

def sign_test():
    # Hold vertices 0,1,2 = matter, W, matter. Move full pairs to the front.
    # slots 0,1,2 and 7,8,9 are psi,c,phi. 3..6 are W. 10..12 root.
    odd={0,1,7,8,10,11,12}
    for perm in permutations(range(3)):
        i,j,k=perm
        order=[0,3,2,10+i,4,7,5,10+j,9,10+k,1,6,8]
        assert sorted(order)==list(range(13))
        assert odd_sign([a for a in order if a in odd])==odd_sign(perm)
    return -Fraction(3,6*3)

class Trace:
    def __init__(self,n,m):
        self.t=Quiver(n,m)
        self.act={i:[] for i in self.t.f}
        self.mu={j:P() for j in self.t.g}
        for a,i,j,r in self.t.action:
            self.act[j].append((a,i,r))
            self.mu[a]+=r*X('s',i)*X('p',j)
        self.dghost={jet(slot('c',i),2):s*self.mu[j] for i,j,s in self.t.level}
        self.charge=differentiate(self.t.table())
        self.coeff=sign_test()
    def op(self,letters):
        # left-handed forward arrows 'pA'/'sB' and backward 'pB'/'sA'.
        out=P()
        shape=[]
        for k,i in letters:
            disp=int(i>=2)^int(k=='s')
            shape.append(disp)
        assert all(x!=y for x,y in zip(shape,shape[1:]+shape[:1]))
        for coords in product(*(range(self.t.ranks[r]) for r in shape)):
            word=[]
            for (k,i),u,v in zip(letters,coords,coords[1:]+coords[:1]):
                if k=='s': u,v=v,u
                word.append(slot(k,self.t.matter.index((i,u,v))))
            out+=term(tuple(word))
        return out
    @lru_cache(None)
    def triple(self,i,j,k):
        out=P()
        for x,y,z in permutations(range(3)):
            a,b,c=[(i,j,k)[l] for l in (x,y,z)]
            sign=odd_sign((x,y,z))
            for u,r,f in self.act[a]:
                for v,t,h in self.act[c]:
                    if u==v: continue
                    W=self.W3(*sorted((r,b,t)))
                    if W:
                        out+=sign*f*h*W*X('c',u).D(2)*X('c',v).D(2)
        return out*self.coeff
    @lru_cache(None)
    def W3(self,i,j,k):
        p=self.t.W
        for u in (i,j,k): p=p.partial(slot('p',u))
        return p
    def q2(self,expr):
        from itertools import combinations
        out=P()
        for M,r in expr.items():
            for Pts in combinations([j for j,x in enumerate(M) if x[0]=='s'],3):
                a,b,c=[M[j][1] for j in Pts]
                sign=(-1)**sum(sum(M[j][0]=='s' for j in range(i)) for i in Pts)
                out+=self.triple(a,b,c)*term(tuple(x for j,x in enumerate(M) if j not in Pts),-sign*r)
        return out
    def project(self,expr):
        out=P()
        for M,r in expr.items():
            a=term((),r)
            for x in M:
                a=a*self.dghost.get(x,term((x,)))
                if not a: break
            for m,c in a.items(): add(out,m,c)
        return out
    def names(self,M):
        result=[]
        for x in M:
            k,i,_,_,d=x
            if k in ('W','K'): result.append(k)
            elif k=='c':
                r,a,b=self.t.gauge[i]
                result.append('dc%d[%d%d]'%(r,a,b))
            else:
                r,a,b=self.t.matter[i]
                result.append('%s%d[%d%d]'%(k,r,a,b))
        return ' '.join(result)
    def report(self,expr):
        return (len(expr),sum(abs(x) for x in expr.values()))


def verify():
    import traces
    assert sign_test()==-Fraction(1,6)
    print('ordered three-psi tensor per permutation',sign_test())
    for (words,n,m),c in sorted(traces.calculate().items()):
        print('trace',words,'free index powers',n,m,'coefficient',c)
    for n,m in ((1,1),(1,2),(2,2),(2,3),(3,3)):
        t=Trace(n,m)
        O=t.op([('s',0),('s',2),('s',1),('p',0)])
        D=t.charge(O)
        assert all(all(x[0]!='c' for x in M) for M in D)
        A=t.q2(O)
        assert not t.charge(A) and not t.q2(D)
        counts=traces.polys(t)
        assert sum((r*(n**a*m**b) for (a,b),r in counts.items()),P())==A
        B=t.project(A)
        assert not B if n==m==1 else B
        print('ranks',n,m,'input terms',len(O),'tree',len(D),
              'cut',len(A),'projected',len(B),'component-trace comparison: pass')
        if m>=2:
            def witness(v):
                return sum(c for x,c in v.items()
                           if t.names(x)=='W p0[00] p0[00] p1[01] p3[00] s0[01] s1[00]')
            assert witness(B)==1
            if n==m==2:
                assert not t.charge(B)
                for (words,i,j),k in sorted(traces.calculate().items()):
                    A0=k*X('W')
                    for w in words: A0*=traces.trace(t,w)
                    assert witness(t.project(A0))==int(words==('ARRB',))
                print('  projected column Q0-closed, one source for witness: -tr(ARRB)')
            print('  W p0[00]^2 p1[01] p3[00] s0[01] s1[00] coefficient',witness(B))
        t.triple.cache_clear()
        t.W3.cache_clear()
    print('all projected witness coefficients before coupling factors are 1 when the indicated indices exist')

if __name__=='__main__': verify()
