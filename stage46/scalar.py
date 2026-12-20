"""Separated transverse spin-two norm. Exact Laurent coefficients and heat minus DRED."""
import sympy as s

e=s.Symbol('epsilon')
h=2-e
x,y,t,b=s.symbols("x y t b", positive=True)
ga=s.EulerGamma
U=s.Symbol('U')
R=s.Rational
# Divide gamma(z0+e*z1) by its leading power of e and give its first two coefficients.
def gamma(z):
    n=int(z.subs(e,0) if hasattr(z,'subs') else z)
    d=s.diff(z,e)
    assert s.expand(z-n-e*d)==0
    if n>0: return 0,s.factorial(n-1), d*(s.harmonic(n-1)-ga)
    assert d!=0
    return -1,s.S.NegativeOne**(-n)/d/s.factorial(-n),d*(s.harmonic(-n)-ga)

def prod(a,b):
    return a[0]+b[0],a[1]*b[1],a[2]+b[2]
def inv(a):
    return -a[0],1/a[1],-a[2]
def poch(num,den):
    r=0,s.S.One,0
    for z in num: r=prod(r,gamma(z))
    for z in den: r=prod(r,inv(gamma(z)))
    return r
def G(j,a,b):
    return poch([a+b-h-j,h+j-a,h+j-b],[a,b,2*h+2*j-a-b])
def F(a):
    # pi^h 2^(2h-2a) Gamma(h-a)/Gamma(a) (a-1)/(a+1)
    g=poch([h-a],[a])
    f=(a-1)/(a+1)
    return prod(g,(0,f.subs(e,0), (s.diff(f,e)/f).subs(e,0)
                   -s.log(s.pi)+s.diff(2*h-2*a,e)*s.log(2)))

def simp(x):
    return s.expand(s.expand_log(x,force=True))
def main():
    # Proper reductions and all distinct contributions.
    r=(2-e)/(2*(3-2*e))
    assert s.simplify(-4 + 4*r - 4*(2+r))==-12
    V=(x+y)/2-((y+1)*x*x+(x+1)*y*y)/3/(x*y+x+y)-x*y/2/(x*y+x+y)
    assert s.simplify(V-(x+y+x*y/(x*y+x+y))/6)==0
    def beta(i,j,k):
        return s.factorial(i)*s.factorial(j)*s.factorial(k-i-j-3)/s.factorial(k-1)
    A=(2*beta(1,0,4)+beta(1,1,5))/6
    assert A==R(1,16)
    print('five-line projective integral',A,'residue',-A/2)
    T=G(2,1,1)
    D=prod(G(0,1,1),G(2,1,1+e))
    S=prod(G(0,1,1),G(1,1,e))
    assert (T[0],D[0],S[0])==(-1,-2,-1)
    print('tree',T,'nested bubble',D,'sunset',S)
    assert 3*S[1]==A
    B=-2*(-A/2)+3*S[1]
    # Relative to the tree in position space. Overall (4 pi)^e retained.
    H=prod(prod(inv(T),F(4-2*e)),inv(F(4-3*e)))
    assert H[0]==1 and -12*H[1]*D[1]==-12
    ms=simp(H[1]*(-12*D[1]*(D[2]+H[2]+s.log(4*s.pi))+B))
    print('DRED MS spin 2 finite in U',ms,'log(|x|^2) coefficient -12')
    # Moments of log min on an E-simplex. Condition on all a_i>=t.
    def moment(E,var,poly):
        z=s.Symbol('z')
        raw=s.Poly(s.expand(poly.subs(var,t+(1-E*t)*z)),z)
        tail=s.expand((1-E*t)**(E-1)*sum(c*s.factorial(j)/s.factorial(E-1+j) for (j,),c in raw.terms()))
        h=s.Poly(-s.diff(tail,t),t)
        return simp(sum(c*(1/s.Integer(E))**(j+1)*(-s.log(E)-R(1,j+1))/(j+1) for (j,),c in h.terms()))
    line=-R(11,8)+2*s.log(2)
    exch=moment(3,b,4*b*b+2*b)+R(1,12)
    conn=moment(2,b,-2*(1+b)**2)
    c0=moment(2,b,s.S.One)
    c3=moment(3,b,s.S(2))+R(1,2)
    protected=simp(-2*(2*line+2*c0+2*c3))
    assert simp(protected-R(27,2)-4*s.log(R(3,2)))==0
    heat=simp(-2*(ms+2*(line+exch+conn)+12*s.log(4*s.pi)))
    assert not heat.has(s.pi)
    print('line, exchange, connection per copy in U',line,exch,conn)
    print('mV0 heat units u',protected)
    print('mV2 heat units u',heat)
    return protected,heat
if __name__=='__main__': main()
