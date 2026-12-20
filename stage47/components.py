"""Direct checks on noncommuting ABJM matrices. Exterior products have forms on the left."""
from jets import Quiver,slot,jet,P,X,term,differentiate
from fractions import Fraction

def multiply(A,B,oddA):
    a,b,c,d=A
    e,f,g,h=B
    s=-1 if oddA else 1
    return a*e, b*e+s*a*f, c*e+s*a*g, d*e+a*h-s*(b*g-c*f)
def diff_form(A,Q):
    a,b,c,d=A
    return Q(a),-Q(b)+a.D(0),-Q(c)+a.D(1),Q(d)+c.D(0)-b.D(1)
def sum_form(terms):
    v=[P() for _ in range(4)]
    for x,k in terms:
        for j in range(4): v[j]+=k*x[j]
    return tuple(v)
def D(A): return tuple(x.D(2) for x in A)
def generator(t,i):
    return tuple(X(j,i) for j in (('c','ct','cr','T') if t=='c' else ('p','pt','pr','F')))
def check(n,m):
    A=Quiver(n,m)
    z=A.table()
    Q=differentiate(z)
    assert all(not Q(v) for v in z.values())
    assert all(not Q(v.D(2)) for v in z.values())
    I=A.interaction()
    for i in A.g:
        c=slot('c',i)
        assert I.partial(c)-I.partial(jet(c,2)).D(2)==z['B',i]
        assert I.partial(slot('B',i))==z['c',i]
    for i in A.f:
        assert I.partial(slot('s',i))==z['p',i]
        assert I.partial(slot('p',i))==z['s',i]
    c=[generator('c',a) for a in A.g]
    p=[generator('p',i) for i in A.f]
    for a in A.g:
        assert diff_form(c[a],Q)==sum_form((multiply(c[b],c[j],1),Fraction(s,2))
                                          for b,j,h,s in A.bracket if h==a)
    for i in A.f:
        assert diff_form(p[i],Q)==sum_form((multiply(c[a],p[j],1),s)
                                          for a,h,j,s in A.action if h==i)
    def lifted(M):
        out=term(()),P(),P(),P()
        for x in M:
            B=p[x[1]] if x[0]=='p' else (term((x,)),P(),P(),P())
            out=multiply(out,B,0)
        return out
    W=sum_form((lifted(t),k) for t,k in A.W.items())
    assert not any(diff_form(W,Q))
    h=P()
    for i in A.f:
        a=A.W.partial(slot('p',i))
        h+=a*X('F',i)
        for j in A.f:
            h-=a.partial(slot('p',j))*X('pt',i)*X('pr',j)
    assert W[3]==h
    CS=sum_form((multiply(c[a],D(c[b]),1),Fraction(k,2)) for a,b,k in A.level)
    # tr(c^3) = tr(c [c,c])/2.
    cubic=sum_form((multiply(c[a],multiply(c[i],c[j],1),1),Fraction(k*s,2))
                   for a,b,k in A.level for i,j,h,s in A.bracket if h==b)
    assert not any(x+y/6 for x,y in zip(diff_form(CS,Q),D(cubic)))
    top=P()
    for a,b,k in A.level:
        top+=k*(X('ct',a)*X('cr',b).D(2)+X('T',a)*X('c',b).D(2))
        top+=k*(X('c',a)*X('T',b)-X('ct',a)*X('cr',b)).D(2)/2
    assert top==CS[3]
    bad=A.table(1)
    dq=differentiate(bad)
    assert all(dq(bad['F',i]) for i in A.f)
    assert A.table(2)['B',0]!=z['B',0]
    print('rank',n,m,'generators',len(z),'first z jets',len(z),'W words',len(A.W),
          'W top terms',len(W[3]),'CS top terms',len(CS[3]))
    print('  Q^2, component lift, variational derivatives, W descent, CS descent: pass')
    print('  reverse T term: fails on',len(A.f),'F slots; reverse moment map: Hamiltonian mismatch')

if __name__=='__main__':
    for dims in [(1,1),(2,2),(2,3)]:
        check(*dims)
