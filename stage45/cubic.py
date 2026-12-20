"""Two different polarized cubic potentials. Three input slots, one output."""
from lines import s,t

x,y,u,v=s.symbols('x y u v',positive=True)
half=s.Rational(1,2)
c=s.Rational(3,8)
a=1-t
b=1-2*t/3

def integral(f,z,lo,hi):
    return s.factor(s.integrate(s.cancel(f),(z,lo,hi)))
def outer(r,spin,tail,d=0):
    # Strip powers of eps. y is the last edge. r is the power of p^2.
    # spin = 1 extracts the coefficient of p from the q moment.
    f=(-x*y)**r*y**spin/s.factorial(r)/(x+y)**(r+spin+2)
    f*=(x/(x+y))**d
    if tail:
        # z=y/(x+y)
        m=r+spin
        return (-x)**r/(s.factorial(r)*x)*sum(
            (-1)**k*s.binomial(d,k)*(1-(1/(1+x))**(m+k+1))/(m+k+1) for k in range(d+1))
    return f.subs(y,1)

def L(f):
    # L=-3 q^2/8, a multiplication by eps q^2 is -d/dx.
    return c*s.diff(f,x).subs(x,1)
def g(f):
    return integral(f.subs(x,1+u)-f.subs(x,1),u,half,1)
def J(f):
    return g(f)-L(f)
def gD(f):
    r=integral(f.subs(x,1+v),v,0,u)
    return -integral(r,u,half,1)
def JD(f):
    return gD(f)+c*f.subs(x,1)
def Q(f):
    return -s.diff(f,x)

def values(d=0):
    print("derivatives on the fourth flavour",d)
    scalar=outer(2,0,True,d)
    fixed=outer(2,0,False,d)
    vector=outer(1,1,True,d)
    vfix=outer(1,1,False,d)
    A=J(scalar)
    V0=JD(vector)
    V1=L(vector)
    V2=gD(vfix)
    S1=L(Q(scalar))
    S2=g(fixed)
    S2L=L(fixed)
    S3=A+J(fixed)
    assert A==s.factor(JD(Q(scalar)))
    assert S2==s.factor(gD(Q(fixed)))
    print("scalar outer with a propagator",s.factor(scalar))
    print("ordinary graph",g(scalar)+half*scalar.subs(x,1),"pole-insertion graph",-half*scalar.subs(x,1),
          "lower s1 graph",-L(scalar))
    for name,val in zip("A V0 V1 V2 S1 S2 S2L S3".split(),[A,V0,V1,V2,S1,S2,S2L,S3]):
        print(name,s.simplify(val))
    h=2*a**2/3
    ordinary=-a**2*b*A
    V=-(a*b+h)*V0+h*V1+a*b*V2
    # q_+ wedge l_- = q^2 + q_+ wedge p_-.
    Vp=-(a*b+h)*(A-V0)+h*(S1-V1)+a*b*(S2-V2)-a*b*S3
    lower=h*S1+a*b*S2L
    for tag,f in (('s2 / (i sqrt2)',ordinary),('u2',V),('u2 on its partner',Vp),
                  ('[s1,u1] / (i sqrt2)',lower),('[M,u2] / (i sqrt2)',-V-Vp)):
        print(tag,s.factor(f),"integral",s.factor(s.integrate(f,(t,0,1))))
    assert s.expand(ordinary.diff(t)+V+Vp-lower)==0
    print("two-loop path equation residual 0")
    assert ordinary.subs(t,0)!=0 and ordinary.subs(t,1)==0
    assert s.expand(-V-Vp)!=0 and (s.expand(lower)!=0)==(d>0)
    assert s.expand(a*b*S3)!=0
    return ordinary,V,Vp,lower
if __name__=='__main__':
    for d in range(4):
        values(d)
